//! Cross-vendor WGPU (Vulkan / Metal / DX12) GPU backend for GECKO.

mod gpu;
mod index;

use gecko_core::error::{GeckoError, Result};
use gecko_core::extend::CoverageMatrix;
use gecko_core::formats::frags::Fragment;
use gecko_core::pipeline::{CompareConfig, CompareResult, CompareStats};
use gecko_core::seq::Genome;
use gecko_core::stream::dedup_fragments;
use rayon::prelude::*;

use self::gpu::{FragOut, PreparedWgpuRef, WgpuContext};
use self::index::WgpuRefIndex;

#[inline]
fn convert_wgpu_frag(
    gf: &FragOut,
    query: &Genome,
    reference: &Genome,
    ref_rc: Option<&Genome>,
    n_seqs_y: u64,
    match_sc: f64,
) -> (bool, Fragment) {
    let is_rev = gf.strand != 0;
    let seq_x = query.seq_index_for_data_pos(gf.x_start as u64) as u64;
    let seq_y_buf = if is_rev {
        ref_rc.map_or(0, |rc| rc.seq_index_for_data_pos(gf.y_start as u64) as u64)
    } else {
        reference.seq_index_for_data_pos(gf.y_start as u64) as u64
    };
    let length = (gf.x_end - gf.x_start + 1) as u64;
    let sim = ((gf.score as f64) * 100.0 / ((length as f64) * match_sc)) as f32;

    let frag = Fragment {
        diag: (gf.x_start as i64) - (gf.y_start as i64),
        x_start: (gf.x_start as u64) - seq_x,
        y_start: (gf.y_start as u64) - seq_y_buf,
        x_end: (gf.x_end as u64) - seq_x,
        y_end: (gf.y_end as u64) - seq_y_buf,
        length,
        ident: gf.ident as u64,
        score: gf.score as u64,
        similarity: sim,
        seq_x,
        seq_y: if is_rev {
            n_seqs_y - seq_y_buf - 1
        } else {
            seq_y_buf
        },
        block: 0,
        strand: if is_rev { 'r' } else { 'f' },
    };
    (is_rev, frag)
}

/// Summary of an available WGPU adapter.
#[derive(Debug, Clone)]
pub struct WgpuAdapterInfo {
    pub name: String,
    pub backend: String,
    pub is_software: bool,
}

/// Probe whether a WGPU GPU adapter is available.
pub fn probe_wgpu(allow_software: bool) -> std::result::Result<WgpuAdapterInfo, String> {
    let ctx = WgpuContext::init(allow_software)?;
    Ok(WgpuAdapterInfo {
        name: ctx.adapter_name,
        backend: ctx.adapter_backend,
        is_software: ctx.is_software,
    })
}

/// GPU-resident prepared reference index and compiled WGPU pipelines reusable across queries.
pub struct WgpuPreparedRef<'a> {
    ctx: WgpuContext,
    prep: PreparedWgpuRef,
    reference: &'a Genome,
    ref_rc: Option<Genome>,
}

impl<'a> WgpuPreparedRef<'a> {
    pub fn build(
        reference: &'a Genome,
        config: &CompareConfig,
        allow_software: bool,
    ) -> Result<(Self, WgpuAdapterInfo)> {
        config.validate()?;
        if !(8..=32).contains(&config.word_length) {
            return Err(GeckoError::InvalidParameter(format!(
                "WGPU backend requires word_length in 8..=32 (got {})",
                config.word_length
            )));
        }
        if reference.seq.len >= (1usize << 31) {
            return Err(GeckoError::InvalidParameter(
                "WGPU backend requires reference < 2.14 Gb".into(),
            ));
        }

        let ctx = WgpuContext::init(allow_software).map_err(GeckoError::InvalidParameter)?;
        let info = WgpuAdapterInfo {
            name: ctx.adapter_name.clone(),
            backend: ctx.adapter_backend.clone(),
            is_software: ctx.is_software,
        };

        let spaced_mask = config.spaced_mask_2bit();
        let (idx, ref_rc) = if config.compare_reverse {
            rayon::join(
                || {
                    WgpuRefIndex::build(
                        reference,
                        config.word_length,
                        spaced_mask,
                        config.freq_limit as u32,
                        config.soft_mask,
                    )
                },
                || Some(reference.reverse_complement()),
            )
        } else {
            (
                WgpuRefIndex::build(
                    reference,
                    config.word_length,
                    spaced_mask,
                    config.freq_limit as u32,
                    config.soft_mask,
                ),
                None,
            )
        };

        let prep = ctx
            .prepare_ref(
                reference,
                ref_rc.as_ref(),
                &idx,
                config.word_length as u32,
                spaced_mask,
                config.soft_mask,
                config.compare_reverse,
            )
            .map_err(GeckoError::InvalidParameter)?;

        Ok((
            Self {
                ctx,
                prep,
                reference,
                ref_rc,
            },
            info,
        ))
    }

    pub fn query(&self, query: &Genome, config: &CompareConfig) -> Result<CompareResult> {
        config.validate()?;
        if query.seq.len >= (1usize << 31) {
            return Err(GeckoError::InvalidParameter(
                "WGPU backend requires query < 2.14 Gb".into(),
            ));
        }

        let min_len = if config.fixed_length {
            config.min_length
        } else {
            let shorter = query.total_bases.min(self.reference.total_bases);
            ((shorter as f64) * (config.min_length as f64 / 100.0)) as u64
        };

        let gpu_stats = self
            .ctx
            .run_prepared_query(
                &self.prep,
                query,
                min_len as u32,
                config.min_similarity,
                config.scoring,
            )
            .map_err(GeckoError::InvalidParameter)?;

        let n_seqs_y = self.reference.num_records() as u64;
        let match_sc = config.scoring.match_score as f64;
        let raw_slice = &gpu_stats.raw_frags;
        let ref_rc = self.ref_rc.as_ref();

        let (mut frags_f, mut frags_r) = if raw_slice.len() >= 8192 {
            let n_threads = rayon::current_num_threads().max(1);
            let chunk_size = raw_slice.len().div_ceil(n_threads).max(4096);
            let mut parts: Vec<(Vec<Fragment>, Vec<Fragment>)> = raw_slice
                .par_chunks(chunk_size)
                .map(|chunk| {
                    let mut local_f = Vec::with_capacity(chunk.len() / 2);
                    let mut local_r = Vec::with_capacity(chunk.len() / 2);
                    for gf in chunk {
                        let (is_rev, frag) = convert_wgpu_frag(
                            gf,
                            query,
                            self.reference,
                            ref_rc,
                            n_seqs_y,
                            match_sc,
                        );
                        if is_rev {
                            local_r.push(frag);
                        } else {
                            local_f.push(frag);
                        }
                    }
                    (local_f, local_r)
                })
                .collect();
            let (mut ff, mut fr) = parts.remove(0);
            for (bf, br) in parts {
                ff.extend(bf);
                fr.extend(br);
            }
            (ff, fr)
        } else {
            let mut frags_f = Vec::with_capacity(raw_slice.len() / 2);
            let mut frags_r = Vec::with_capacity(raw_slice.len() / 2);
            for gf in raw_slice {
                let (is_rev, frag) =
                    convert_wgpu_frag(gf, query, self.reference, ref_rc, n_seqs_y, match_sc);
                if is_rev {
                    frags_r.push(frag);
                } else {
                    frags_f.push(frag);
                }
            }
            (frags_f, frags_r)
        };

        rayon::join(
            || dedup_fragments(&mut frags_f),
            || dedup_fragments(&mut frags_r),
        );

        let forward_fragments = frags_f.len() as u64;
        let reverse_fragments = frags_r.len() as u64;
        let mut fragments = frags_f;
        fragments.extend(frags_r);

        let mut coverage = CoverageMatrix::new();
        if config.collect_coverage {
            for f in &fragments {
                coverage.record(f.length, f.similarity);
            }
        }

        let stats = CompareStats {
            word_matches: gpu_stats.leftmax_hits,
            raw_hits: gpu_stats.leftmax_hits,
            filtered_hits: gpu_stats.leftmax_hits,
            hits_used: gpu_stats.extended_hits,
            forward_fragments,
            reverse_fragments,
            spilled_runs: 0,
        };

        Ok(CompareResult {
            fragments,
            coverage,
            stats,
        })
    }
}

/// Run a full pairwise genome comparison on the WGPU compute backend.
pub fn compare_wgpu(
    query: &Genome,
    reference: &Genome,
    config: &CompareConfig,
    allow_software: bool,
) -> Result<(CompareResult, WgpuAdapterInfo)> {
    let (prepared, info) = WgpuPreparedRef::build(reference, config, allow_software)?;
    let res = prepared.query(query, config)?;
    Ok((res, info))
}

#[cfg(test)]
mod tests {
    use super::*;
    use gecko_core::pipeline::compare_genomes;
    use gecko_core::seq::complement_base;

    #[test]
    fn freq_bounded_interior_seeds_match_cpu_both_strands() {
        // Construct a 120 bp block: 55 bp left flank + 10 bp unique core + 55 bp right flank.
        // Repeat the left and right flanks 4 times in the reference (> freq_limit = 2) so all
        // boundary k-mers of the exact match are dropped by freq_limit, leaving ONLY interior
        // k-mers whose left & right flanking bases still match.
        let left_flank = "ACGTCCGGTTAAACGTTTGGCCAAAACCCGGGTTTACGTACGGTTAACCGGAATT";
        let right_flank = "GCTAGCTAGGCCTTAAACCGGTTTGGCCAATTCCGGATGCTAGCTAGGCCTTAAA";
        let unique_fwd = "TGCATGCAAT";
        let unique_rev = "CGATCGATCG";

        let rc_str = |s: &str| -> String {
            s.bytes()
                .rev()
                .map(complement_base)
                .map(|b| b as char)
                .collect()
        };
        let left_flank_rc = rc_str(left_flank);
        let right_flank_rc = rc_str(right_flank);
        let hsp_fwd = format!("{left_flank}{unique_fwd}{right_flank}");
        let hsp_rev = format!("{left_flank}{unique_rev}{right_flank}");
        let hsp_rev_rc = rc_str(&hsp_rev);

        let query = Genome::from_records(
            "q",
            [(
                "q0",
                format!("NNNNNNNNNN{hsp_fwd}NNNNNNNNNN{hsp_rev}NNNNNNNNNN"),
            )],
        );
        let reference = Genome::from_records(
            "r",
            [(
                "r0",
                format!(
                    "NNNN{left_flank}NNNN{left_flank}NNNN{left_flank}NNNN\
                     {right_flank}NNNN{right_flank}NNNN{right_flank}NNNN\
                     {left_flank_rc}NNNN{left_flank_rc}NNNN{left_flank_rc}NNNN\
                     {right_flank_rc}NNNN{right_flank_rc}NNNN{right_flank_rc}NNNN\
                     {hsp_fwd}NNNN{hsp_rev_rc}NNNN"
                ),
            )],
        );

        let cfg = CompareConfig {
            min_length: 80,
            min_similarity: 75.0,
            word_length: 16,
            freq_limit: 2,
            ..Default::default()
        };

        let cpu_res = compare_genomes(&query, &reference, &cfg, None).unwrap();
        assert_eq!(cpu_res.stats.forward_fragments, 1);
        assert_eq!(cpu_res.stats.reverse_fragments, 1);

        // Run WGPU if any adapter (including software Lavapipe) is present on this host.
        if probe_wgpu(true).is_ok() {
            let (gpu_res, _) = compare_wgpu(&query, &reference, &cfg, true).unwrap();
            assert_eq!(gpu_res.fragments, cpu_res.fragments);
        }
    }

    #[test]
    fn multi_fasta_softmask_n_and_iupac_match_cpu() {
        let block_a = "acgtacgtacgtACGTCCGGTTAAACGTTTGGCCAAAACCCGGGTTTACGTACGGTTAACCGGAATTNNNNTTGGCCAACCGGTTAAccggttaa";
        let block_b =
            "GCTAGCTAGGCCTTAAACCGGTTTGGCCAATTCCGGATRYGCTAGCTAGGCCTTAAACCGGTTTGGCCAATTCCGGAT";
        let block_b_rc: String = block_b
            .bytes()
            .rev()
            .map(complement_base)
            .map(|b| b as char)
            .collect();

        let query = Genome::from_records(
            "q",
            [
                ("q0", format!("TTTTTTTTTT{block_a}GGGGGGGGGG")),
                ("q1", format!("CCCCCCCCCC{block_b}AAAAAAAAAA")),
            ],
        );
        let reference = Genome::from_records(
            "r",
            [
                ("r0", format!("AAAAAAAAAA{block_b_rc}TTTTTTTTTT")),
                ("r1", format!("GGGGGGGGGG{block_a}CCCCCCCCCC")),
            ],
        );

        for soft_mask in [true, false] {
            let cfg = CompareConfig {
                min_length: 40,
                min_similarity: 60.0,
                word_length: 12,
                soft_mask,
                ..Default::default()
            };
            let cpu_res = compare_genomes(&query, &reference, &cfg, None).unwrap();
            assert_eq!(cpu_res.stats.forward_fragments, 1);
            assert_eq!(cpu_res.stats.reverse_fragments, 1);

            if probe_wgpu(true).is_ok() {
                let (gpu_res, _) = compare_wgpu(&query, &reference, &cfg, true).unwrap();
                let mut f_cpu = cpu_res.fragments.clone();
                let mut f_gpu = gpu_res.fragments.clone();
                let key = |f: &Fragment| (f.strand, f.seq_x, f.seq_y, f.diag, f.x_start, f.x_end);
                f_cpu.sort_by_key(key);
                f_gpu.sort_by_key(key);
                assert_eq!(
                    f_gpu, f_cpu,
                    "2-bit WGPU mismatch for soft_mask={soft_mask}"
                );
            }
        }
    }

    #[test]
    fn spaced_seed_matches_cpu_both_strands() {
        let mut rng = 0xCAFE_BABE_1337_5678u64;
        let bases = *b"ACGT";
        let mut next_dna = |len: usize| -> String {
            let mut s = Vec::with_capacity(len);
            for _ in 0..len {
                rng = rng
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                s.push(bases[((rng >> 33) & 3) as usize]);
            }
            String::from_utf8(s).unwrap()
        };
        let mutate_every_8 = |src: &str| -> String {
            src.bytes()
                .enumerate()
                .map(|(i, b)| {
                    if i % 8 == 3 {
                        match b {
                            b'A' => b'C',
                            b'C' => b'G',
                            b'G' => b'T',
                            _ => b'A',
                        }
                    } else {
                        b
                    }
                })
                .map(|b| b as char)
                .collect()
        };
        let revcomp = |src: &str| -> String {
            src.bytes()
                .rev()
                .map(complement_base)
                .map(|b| b as char)
                .collect()
        };

        let fwd = next_dna(180);
        let rev = next_dna(180);
        let query = Genome::from_records(
            "q",
            [(
                "q0",
                format!(
                    "{}{}{}{}{}",
                    next_dna(150),
                    fwd,
                    next_dna(150),
                    rev,
                    next_dna(150)
                ),
            )],
        );
        let reference = Genome::from_records(
            "r",
            [(
                "r0",
                format!(
                    "{}{}{}{}{}",
                    next_dna(150),
                    mutate_every_8(&fwd),
                    next_dna(150),
                    revcomp(&mutate_every_8(&rev)),
                    next_dna(150)
                ),
            )],
        );

        let sp = gecko_core::SpacedSeed::parse("111011111110111").unwrap();
        let cfg = CompareConfig {
            min_length: 100,
            min_similarity: 70.0,
            word_length: sp.span,
            spaced_seed: Some(sp),
            ..Default::default()
        };

        let cpu_res = compare_genomes(&query, &reference, &cfg, None).unwrap();
        assert_eq!(cpu_res.fragments.len(), 2);

        if probe_wgpu(true).is_ok() {
            let (gpu_res, _) = compare_wgpu(&query, &reference, &cfg, true).unwrap();
            let key = |f: &Fragment| (f.strand, f.seq_x, f.seq_y, f.diag, f.x_start, f.x_end);
            let mut f_cpu = cpu_res.fragments.clone();
            let mut f_gpu = gpu_res.fragments.clone();
            f_cpu.sort_by_key(key);
            f_gpu.sort_by_key(key);
            assert_eq!(
                f_gpu, f_cpu,
                "WGPU spaced-seed fragments must match CPU bit-for-bit"
            );
        }
    }
}
