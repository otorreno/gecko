//! Shared MetaGECKO CLI arguments and execution pipeline (used by both `gecko meta` and
//! the standalone `metagecko` binary).

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{Context, Result, bail};
use clap::{Parser, ValueEnum};
use gecko_core::Scoring;
use gecko_core::formats::csv::{
    ComparisonMetadata, write_csv_path, write_inf_path, write_mat_path,
};
use gecko_core::formats::frags::write_frags_path;
use gecko_core::meta::{
    MetaConfig, MetaReference, MetaSampleAccumulator, MetaSampleResult, MultiMappingMode,
    collect_sequence_files, write_abundance_json, write_abundance_matrix_tsv, write_abundance_tsv,
    write_read_assignments_tsv,
};
use gecko_core::pipeline::{CompareConfig, SeedingMode};
use gecko_core::seq::{ReadBatchReader, file_stem_name};
use gecko_core::spaced::SpacedSeed;

use crate::backend::{BackendArg, PreparedRefSession};

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum MetaSeedingArg {
    /// Stride-1 exact canonical RefIndex seeding (Direct-CSR / Hash-CSR).
    Exact,
    /// Shift-invariant canonical minimizer super-seeding for contiguous k >= 18.
    Minimizer,
    /// Auto-select minimizer super-seeding for contiguous k >= 18 and exact seeding otherwise.
    Auto,
}

impl From<MetaSeedingArg> for SeedingMode {
    fn from(v: MetaSeedingArg) -> Self {
        match v {
            MetaSeedingArg::Exact => SeedingMode::Exact,
            MetaSeedingArg::Minimizer => SeedingMode::Minimizer,
            MetaSeedingArg::Auto => SeedingMode::Auto,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum MultiMapArg {
    /// Split read weight 1/N across tied best-scoring genomes while tracking unique reads.
    Fractional,
    /// Keep only the single highest-scoring alignment per read.
    Best,
    /// Retain all alignments passing thresholds (exhaustive fine-grained MetaGECKO mode).
    All,
}

impl From<MultiMapArg> for MultiMappingMode {
    fn from(v: MultiMapArg) -> Self {
        match v {
            MultiMapArg::Fractional => MultiMappingMode::Fractional,
            MultiMapArg::Best => MultiMappingMode::Best,
            MultiMapArg::All => MultiMappingMode::All,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, ValueEnum)]
pub enum MetaOutputFormat {
    /// Per-genome taxonomic abundance, breadth/depth, RPKM & Lander-Waterman evenness (.abundance.tsv)
    Abundance,
    /// Machine-readable JSON sample summary + genome profiles (.abundance.json)
    Json,
    /// Per-read alignment assignment table (.reads.tsv)
    Reads,
    /// GECKO-MGV compatible CSV fragments (.csv)
    Csv,
    /// Legacy GECKO 93-byte binary fragments (.frags + .INF + .MAT)
    Frags,
    /// Preset: abundance + json
    Default,
    /// Preset: all MetaGECKO and legacy GECKO-MGV outputs
    All,
}

impl std::fmt::Display for MetaOutputFormat {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let s = match self {
            Self::Abundance => "abundance",
            Self::Json => "json",
            Self::Reads => "reads",
            Self::Csv => "csv",
            Self::Frags => "frags",
            Self::Default => "default",
            Self::All => "all",
        };
        f.write_str(s)
    }
}

impl MetaOutputFormat {
    fn expand(formats: &[Self]) -> BTreeSet<Self> {
        let mut set = BTreeSet::new();
        for &f in formats {
            match f {
                Self::Default => {
                    set.insert(Self::Abundance);
                    set.insert(Self::Json);
                }
                Self::All => {
                    set.insert(Self::Abundance);
                    set.insert(Self::Json);
                    set.insert(Self::Reads);
                    set.insert(Self::Csv);
                    set.insert(Self::Frags);
                }
                other => {
                    set.insert(other);
                }
            }
        }
        set
    }
}

#[derive(Parser, Debug)]
pub struct MetaArgs {
    /// Metagenomic read sample file(s) or directory(ies) (FASTA, FASTQ, or .gz).
    #[arg(required = true)]
    pub reads: Vec<PathBuf>,

    /// Reference genome FASTA file(s) or directory(ies) to profile against.
    #[arg(short = 'r', long = "refs", required = true, num_args = 1..)]
    pub refs: Vec<PathBuf>,

    /// Treat each FASTA record inside a single reference file as a distinct genome/taxon.
    #[arg(long)]
    pub split_records: bool,

    /// Minimum HSP length in bp.
    #[arg(short = 'l', long, default_value_t = 40)]
    pub min_length: u64,

    /// Minimum HSP similarity percentage threshold (0..=100).
    #[arg(short = 's', long, default_value_t = 70.0)]
    pub min_similarity: f32,

    /// Minimum fraction of the read length covered by the HSP (0..=100, filters spurious short hits).
    #[arg(long, default_value_t = 0.0)]
    pub min_read_cov: f32,

    /// Minimum exact base identity percentage (0..=100).
    #[arg(long, default_value_t = 0.0)]
    pub min_identity: f32,

    /// Skip input reads shorter than this length in bp.
    #[arg(long, default_value_t = 0)]
    pub min_read_len: u64,

    /// Seed k-mer word length (4..=32; GPU backends require 8..=32).
    #[arg(short = 'k', long, default_value_t = 16)]
    pub word_length: usize,

    /// Palindromic spaced-seed pattern (e.g. '111010110011010111') or preset
    /// (w12s18, w14s20, w16s22, w18s26, w20s28). Overrides --word-length with the mask span.
    #[arg(long)]
    pub spaced_seed: Option<String>,

    /// Seeding mechanism (`auto` [default], `exact`, or `minimizer` for contiguous k >= 18).
    #[arg(long, value_enum, default_value_t = MetaSeedingArg::Auto)]
    pub seeding: MetaSeedingArg,

    /// Require two non-overlapping seed hits on the same diagonal within WINDOW bp before extension
    /// (opt-in BLAST/LASTZ noise filter; default window 40 bp when passed without a value).
    #[arg(long, num_args = 0..=1, default_missing_value = "40", value_name = "WINDOW")]
    pub two_hit: Option<u32>,

    /// Maximum transitions (A<->G, C<->T) tolerated inside a seed hit (0 = exact [default, zero
    /// overhead]; 1 = LASTZ/KegAlign T=1 transition-tolerant seed probing for divergent strains).
    #[arg(long, default_value_t = 0, value_parser = clap::value_parser!(u8).range(0..=1))]
    pub transitions: u8,

    /// Skip reference k-mers occurring more than this many times per strand.
    #[arg(long, default_value_t = 1000)]
    pub freq_limit: u64,

    /// Enable soft-masking (skip lowercase seeds in reference/reads). Off by default for metagenomes.
    #[arg(long)]
    pub soft_mask: bool,

    /// Compare only the forward strand (skip reverse complement of reference).
    #[arg(long)]
    pub forward_only: bool,

    /// Multi-mapping read resolution mode.
    #[arg(long, value_enum, default_value_t = MultiMapArg::Fractional)]
    pub multi_map: MultiMapArg,

    /// Score margin below a read's best score still considered tied in fractional mode.
    #[arg(long, default_value_t = 0)]
    pub tie_margin: u64,

    /// Maximum base pairs per streaming read batch (e.g. 4M, 8M, 32M, 64M).
    #[arg(long, default_value = "8M", value_parser = parse_meta_byte_size)]
    pub batch_size: usize,

    /// Memory budget for CPU reference indexing before slab-streaming fallback (e.g. 2G, 8G).
    #[arg(short = 'm', long, default_value = "4G", value_parser = parse_meta_byte_size)]
    pub memory: usize,

    /// Output directory.
    #[arg(short = 'o', long, default_value = "metagecko_results")]
    pub outdir: PathBuf,

    /// Output formats (comma-separated or repeated).
    #[arg(
        short = 'f',
        long = "format",
        value_delimiter = ',',
        default_values_t = [MetaOutputFormat::Default]
    )]
    pub formats: Vec<MetaOutputFormat>,

    /// Match score for ungapped extension.
    #[arg(long, default_value_t = 4)]
    pub match_score: i64,

    /// Mismatch / transversion penalty (positive integer subtracted on mismatch).
    #[arg(long, default_value_t = 4)]
    pub mismatch_penalty: i64,

    /// Optional purine/pyrimidine transition (A<->G, C<->T) penalty (defaults to --mismatch-penalty).
    #[arg(long)]
    pub transition_penalty: Option<i64>,

    /// Penalty for aligning an 'N' or ambiguous base.
    #[arg(long, default_value_t = 1)]
    pub n_penalty: i64,

    /// Compute backend (`auto` prefers CUDA -> WGPU -> AVX2 CPU).
    #[arg(short = 'b', long, value_enum, default_value_t = BackendArg::Auto)]
    pub backend: BackendArg,

    /// Allow software WGPU adapters (e.g. Mesa Lavapipe) when using `--backend wgpu|auto`.
    #[arg(long)]
    pub allow_software_gpu: bool,
}

pub fn run_meta(args: MetaArgs) -> Result<()> {
    let t_total = Instant::now();

    // 1. Resolve metagenome read sample files
    let mut read_files: Vec<PathBuf> = Vec::new();
    for p in &args.reads {
        if p.is_dir() {
            collect_sequence_files(p, &mut read_files)?;
        } else {
            read_files.push(p.clone());
        }
    }
    read_files.sort();
    if read_files.is_empty() {
        bail!("no metagenome read files found");
    }

    let formats = MetaOutputFormat::expand(&args.formats);
    let collect_assignments = formats.contains(&MetaOutputFormat::Reads);
    let collect_fragments =
        formats.contains(&MetaOutputFormat::Csv) || formats.contains(&MetaOutputFormat::Frags);
    let collect_coverage = formats.contains(&MetaOutputFormat::Frags);

    let spaced_seed = match args.spaced_seed.as_deref() {
        Some(spec) => Some(SpacedSeed::parse(spec)?),
        None => None,
    };
    let word_length = spaced_seed.as_ref().map_or(args.word_length, |s| s.span);

    let meta_cfg = MetaConfig {
        compare: CompareConfig {
            min_length: args.min_length,
            min_similarity: args.min_similarity,
            word_length,
            spaced_seed,
            freq_limit: args.freq_limit,
            max_rep: 10_000,
            fixed_length: true,
            soft_mask: args.soft_mask,
            memory_budget: args.memory,
            compare_reverse: !args.forward_only,
            scoring: Scoring {
                match_score: args.match_score,
                mismatch_penalty: args.mismatch_penalty,
                transition_penalty: args.transition_penalty.unwrap_or(args.mismatch_penalty),
                n_penalty: args.n_penalty,
            },
            seeding_mode: args.seeding.into(),
            two_hit_window: args.two_hit,
            max_transitions: args.transitions,
            collect_coverage,
        },
        min_read_coverage: args.min_read_cov,
        min_identity: args.min_identity,
        min_read_len: args.min_read_len,
        multi_mapping: args.multi_map.into(),
        tie_score_margin: args.tie_margin,
        batch_bases: args.batch_size,
        collect_assignments,
        collect_fragments,
    };
    meta_cfg.compare.validate()?;

    // 2. Load unified reference database & prepare reusable CPU/CUDA/WGPU index ONCE
    let t_ref = Instant::now();
    let meta_ref = MetaReference::load_from_paths(&args.refs, args.split_records)
        .context("failed to load reference genome database")?;
    let ref_load_s = t_ref.elapsed().as_secs_f64();

    let t_prep = Instant::now();
    let mut session = PreparedRefSession::prepare(
        &meta_ref.genome,
        &meta_cfg.compare,
        args.backend,
        args.allow_software_gpu,
    )?;
    let prep_s = t_prep.elapsed().as_secs_f64();

    eprintln!(
        "[metagecko] Reference DB: {} genomes ({} contigs, {} bp) loaded in {:.3}s, indexed on [{}] in {:.3}s",
        meta_ref.num_genomes(),
        meta_ref.genome.num_records(),
        meta_ref.genome.total_bases,
        ref_load_s,
        session.backend_label(),
        prep_s
    );

    std::fs::create_dir_all(&args.outdir)?;
    let mut sample_results: Vec<MetaSampleResult> = Vec::with_capacity(read_files.len());

    // 3. Stream ALL metagenome samples in bounded batches through the prepared reference session.
    //    - Producer thread continuously decompresses and 2-bit-packs batches across sample
    //      boundaries into a bounded `sync_channel(1)`.
    //    - On CUDA, a dedicated 3-stage pipeline overlaps Reader || GPU `query_raw` || Host
    //      `finalize` + `ingest_batch` + output writing so the GPU never stalls waiting on
    //      host fragment dedup or abundance aggregation.
    //    - On CPU/WGPU, a 2-stage pipeline overlaps Reader || Main thread without extra worker
    //      thread contention.
    enum StreamEvent {
        Batch {
            sample_idx: usize,
            batch: Box<gecko_core::seq::ReadBatch>,
        },
        SampleEnd {
            sample_idx: usize,
        },
    }

    let finish_sample = |sample_idx: usize,
                         active: &mut Option<(usize, Instant, MetaSampleAccumulator, f64)>,
                         next_sample_start: &mut Instant,
                         sample_results: &mut Vec<MetaSampleResult>|
     -> Result<()> {
        let read_path = &read_files[sample_idx];
        let (_, t_sample, acc, query_secs) = active.take().unwrap_or_else(|| {
            let sample_name = file_stem_name(read_path);
            (
                sample_idx,
                *next_sample_start,
                MetaSampleAccumulator::new(&sample_name, &meta_ref),
                0.0f64,
            )
        });

        let res = acc.finish(&meta_ref);
        let sample_s = t_sample.elapsed().as_secs_f64();
        let reads_per_s = if sample_s > 0.0 {
            (res.reads_analyzed as f64) / sample_s
        } else {
            0.0
        };
        let mapped_pct = if res.reads_analyzed > 0 {
            (res.mapped_reads as f64) * 100.0 / (res.reads_analyzed as f64)
        } else {
            0.0
        };
        let detected_taxa = res
            .profiles
            .iter()
            .filter(|p| p.assigned_reads > 0.0)
            .count();

        eprintln!(
            "[metagecko] Sample '{}': {}/{} reads mapped ({:.2}%, unique={}, multi={}), {} taxa detected, {} batches | {:.3}s ({:.0} reads/s, compute={:.3}s)",
            res.sample_name,
            res.mapped_reads,
            res.reads_analyzed,
            mapped_pct,
            res.unique_mapped_reads,
            res.multi_mapped_reads,
            detected_taxa,
            res.batches_processed,
            sample_s,
            reads_per_s,
            query_secs
        );

        write_sample_outputs(
            &args.outdir,
            read_path,
            &meta_ref,
            &res,
            &meta_cfg,
            &formats,
        )?;
        sample_results.push(res);
        *next_sample_start = Instant::now();
        Ok(())
    };

    std::thread::scope(|scope| -> Result<()> {
        let (tx, rx) = std::sync::mpsc::sync_channel::<Result<StreamEvent>>(1);
        let read_files_ref = &read_files;
        let batch_bases = meta_cfg.batch_bases;
        let min_read_len = meta_cfg.min_read_len;
        let keep_ids = meta_cfg.collect_assignments;

        let reader_handle = scope.spawn(move || {
            for (sample_idx, read_path) in read_files_ref.iter().enumerate() {
                let mut batch_reader = match ReadBatchReader::open_with_options(
                    read_path,
                    batch_bases,
                    min_read_len,
                    keep_ids,
                )
                .with_context(|| format!("failed to open reads '{}'", read_path.display()))
                {
                    Ok(r) => r,
                    Err(e) => {
                        let _ = tx.send(Err(e));
                        return;
                    }
                };
                loop {
                    match batch_reader.next_batch() {
                        Ok(Some(batch)) => {
                            if tx
                                .send(Ok(StreamEvent::Batch {
                                    sample_idx,
                                    batch: Box::new(batch),
                                }))
                                .is_err()
                            {
                                return;
                            }
                        }
                        Ok(None) => break,
                        Err(e) => {
                            let _ = tx.send(Err(e.into()));
                            return;
                        }
                    }
                }
                if tx.send(Ok(StreamEvent::SampleEnd { sample_idx })).is_err() {
                    return;
                }
            }
        });

        let mut active: Option<(usize, Instant, MetaSampleAccumulator, f64)> = None;
        let mut next_sample_start = Instant::now();

        let run_2stage = |rx: std::sync::mpsc::Receiver<Result<StreamEvent>>,
                          session: &mut PreparedRefSession<'_>,
                          active: &mut Option<(usize, Instant, MetaSampleAccumulator, f64)>,
                          next_sample_start: &mut Instant,
                          sample_results: &mut Vec<MetaSampleResult>|
         -> Result<()> {
            for event_res in rx {
                match event_res? {
                    StreamEvent::Batch { sample_idx, batch } => {
                        let (_, _, acc, query_secs) = active.get_or_insert_with(|| {
                            let sample_name = file_stem_name(&read_files[sample_idx]);
                            (
                                sample_idx,
                                *next_sample_start,
                                MetaSampleAccumulator::new(&sample_name, &meta_ref),
                                0.0f64,
                            )
                        });
                        let t_q = Instant::now();
                        let cmp = session.query_batch(&batch.genome, &meta_cfg.compare)?;
                        *query_secs += t_q.elapsed().as_secs_f64();
                        acc.ingest_batch(&batch, &meta_ref, cmp, &meta_cfg);
                    }
                    StreamEvent::SampleEnd { sample_idx } => {
                        finish_sample(sample_idx, active, next_sample_start, sample_results)?;
                    }
                }
            }
            Ok(())
        };

        #[cfg(feature = "cuda")]
        match &mut session {
            PreparedRefSession::Cuda {
                session: cuda_ref, ..
            } => {
                enum GpuEvent {
                    Batch {
                        sample_idx: usize,
                        batch: Box<gecko_core::seq::ReadBatch>,
                        raw: gecko_cuda::RawCudaResult,
                        gpu_secs: f64,
                    },
                    SampleEnd {
                        sample_idx: usize,
                    },
                }

                let cuda_ref = cuda_ref.as_mut();
                let (tx_gpu, rx_gpu) = std::sync::mpsc::sync_channel::<Result<GpuEvent>>(1);
                let cmp_cfg = &meta_cfg.compare;
                let gpu_handle = scope.spawn(move || {
                    for event_res in rx {
                        match event_res {
                            Ok(StreamEvent::Batch { sample_idx, batch }) => {
                                let t_q = Instant::now();
                                match cuda_ref.query_raw(&batch.genome, cmp_cfg) {
                                    Ok(raw) => {
                                        let gpu_secs = t_q.elapsed().as_secs_f64();
                                        if tx_gpu
                                            .send(Ok(GpuEvent::Batch {
                                                sample_idx,
                                                batch,
                                                raw,
                                                gpu_secs,
                                            }))
                                            .is_err()
                                        {
                                            return;
                                        }
                                    }
                                    Err(e) => {
                                        let _ = tx_gpu.send(Err(e.into()));
                                        return;
                                    }
                                }
                            }
                            Ok(StreamEvent::SampleEnd { sample_idx }) => {
                                if tx_gpu.send(Ok(GpuEvent::SampleEnd { sample_idx })).is_err() {
                                    return;
                                }
                            }
                            Err(e) => {
                                let _ = tx_gpu.send(Err(e));
                                return;
                            }
                        }
                    }
                });

                for event_res in rx_gpu {
                    match event_res? {
                        GpuEvent::Batch {
                            sample_idx,
                            batch,
                            raw,
                            gpu_secs,
                        } => {
                            let (_, _, acc, query_secs) = active.get_or_insert_with(|| {
                                let sample_name = file_stem_name(&read_files[sample_idx]);
                                (
                                    sample_idx,
                                    next_sample_start,
                                    MetaSampleAccumulator::new(&sample_name, &meta_ref),
                                    0.0f64,
                                )
                            });
                            let cmp =
                                raw.finalize(&batch.genome, &meta_ref.genome, &meta_cfg.compare);
                            *query_secs += gpu_secs;
                            acc.ingest_batch(&batch, &meta_ref, cmp, &meta_cfg);
                        }
                        GpuEvent::SampleEnd { sample_idx } => {
                            finish_sample(
                                sample_idx,
                                &mut active,
                                &mut next_sample_start,
                                &mut sample_results,
                            )?;
                        }
                    }
                }

                gpu_handle
                    .join()
                    .map_err(|_| anyhow::anyhow!("CUDA batch query thread panicked"))?;
            }
            other => {
                run_2stage(
                    rx,
                    other,
                    &mut active,
                    &mut next_sample_start,
                    &mut sample_results,
                )?;
            }
        }

        #[cfg(not(feature = "cuda"))]
        run_2stage(
            rx,
            &mut session,
            &mut active,
            &mut next_sample_start,
            &mut sample_results,
        )?;

        reader_handle
            .join()
            .map_err(|_| anyhow::anyhow!("read batch loader thread panicked"))?;
        Ok(())
    })?;

    // 4. Multi-sample comparative abundance matrices (G x M) when >= 2 samples
    if sample_results.len() >= 2 {
        let rel_path = args.outdir.join("abundance_matrix.rel.tsv");
        let cnt_path = args.outdir.join("abundance_matrix.reads.tsv");
        write_abundance_matrix_tsv(&rel_path, &meta_ref, &sample_results, true)?;
        write_abundance_matrix_tsv(&cnt_path, &meta_ref, &sample_results, false)?;
        eprintln!(
            "[metagecko] Wrote multi-sample abundance matrices -> {}, {}",
            rel_path.display(),
            cnt_path.display()
        );
    }

    eprintln!(
        "[metagecko] Done ({} sample(s) x {} genome(s)) in {:.3}s -> {}",
        sample_results.len(),
        meta_ref.num_genomes(),
        t_total.elapsed().as_secs_f64(),
        args.outdir.display()
    );

    Ok(())
}

fn write_sample_outputs(
    outdir: &Path,
    read_path: &Path,
    meta_ref: &MetaReference,
    res: &MetaSampleResult,
    cfg: &MetaConfig,
    formats: &BTreeSet<MetaOutputFormat>,
) -> Result<()> {
    let prefix = &res.sample_name;
    if formats.contains(&MetaOutputFormat::Abundance) {
        write_abundance_tsv(outdir.join(format!("{prefix}.abundance.tsv")), res)?;
    }
    if formats.contains(&MetaOutputFormat::Json) {
        write_abundance_json(outdir.join(format!("{prefix}.abundance.json")), res)?;
    }
    if formats.contains(&MetaOutputFormat::Reads) {
        write_read_assignments_tsv(outdir.join(format!("{prefix}.reads.tsv")), res)?;
    }
    if formats.contains(&MetaOutputFormat::Csv) || formats.contains(&MetaOutputFormat::Frags) {
        let meta = ComparisonMetadata {
            seq_x_filename: read_path.display().to_string(),
            seq_y_filename: meta_ref.genome.name.clone(),
            seq_x_name: res.sample_name.clone(),
            seq_y_name: meta_ref.genome.primary_id().to_string(),
            seq_x_len: res.total_read_bases,
            seq_y_len: meta_ref.genome.total_bases,
            min_length: cfg.compare.min_length,
            min_similarity: cfg.compare.min_similarity.round() as u64,
            total_hits: res.total_hits,
            total_hits_used: res.hits_used,
            total_fragments: res.fragments.len() as u64,
        };
        if formats.contains(&MetaOutputFormat::Csv) {
            write_csv_path(outdir.join(format!("{prefix}.csv")), &meta, &res.fragments)?;
        }
        if formats.contains(&MetaOutputFormat::Frags) {
            write_frags_path(
                outdir.join(format!("{prefix}.frags")),
                res.total_read_bases,
                meta_ref.genome.total_bases,
                &res.fragments,
            )?;
            write_inf_path(outdir.join(format!("{prefix}.frags.INF")), &meta)?;
            write_mat_path(outdir.join(format!("{prefix}.frags.MAT")), &res.coverage)?;
        }
    }
    Ok(())
}

fn parse_meta_byte_size(s: &str) -> std::result::Result<usize, String> {
    let trimmed = s.trim();
    if trimmed.is_empty() {
        return Err("empty memory size".into());
    }
    let idx = trimmed
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(trimmed.len());
    let num: usize = trimmed[..idx]
        .parse()
        .map_err(|_| format!("invalid memory size '{s}'"))?;
    let unit = trimmed[idx..].trim().to_ascii_uppercase();
    let mult: usize = match unit.as_str() {
        "" | "B" => 1,
        "K" | "KB" | "KIB" => 1024,
        "M" | "MB" | "MIB" => 1024 * 1024,
        "G" | "GB" | "GIB" => 1024 * 1024 * 1024,
        _ => return Err(format!("unknown memory unit '{unit}' in '{s}'")),
    };
    num.checked_mul(mult)
        .ok_or_else(|| format!("memory size overflow: '{s}'"))
}
