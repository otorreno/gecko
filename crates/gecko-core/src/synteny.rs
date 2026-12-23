//! Fast collinear HSP chaining into Conserved Synteny Blocks (CSBs), structural variant (SV)
//! classification, 1 Mb breakpoint window extraction, and piecewise coordinate-transfer warping
//! for 1D genomic tracks and 2D chromatin contact maps (e.g., AlphaGenome `CONTACT_MAPS`).

use std::collections::HashMap;

use serde::{Deserialize, Serialize};

use crate::formats::frags::Fragment;
use crate::formats::modern::{LocalCoords, resolve_local_coords};
use crate::seq::Genome;

/// Default AlphaGenome sequence context window length ($2^{20} = 1{,}048{,}576$ bp).
pub const DEFAULT_BREAKPOINT_WINDOW_BP: u64 = 1_048_576;

/// Configuration controlling collinear HSP chaining and structural variant classification.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SyntenyConfig {
    /// Maximum query gap (bp) between consecutive HSPs chained into the same synteny block.
    pub max_gap_x: u64,
    /// Maximum target gap (bp) between consecutive HSPs chained into the same synteny block.
    pub max_gap_y: u64,
    /// Maximum diagonal / anti-diagonal drift `|dq - dt|` (bp) tolerated between chained HSPs.
    pub max_diag_drift: u64,
    /// Maximum overlap (bp) tolerated between consecutive HSPs in a collinear chain.
    pub overlap_tolerance: u64,
    /// Maximum number of recent predecessor candidates evaluated per HSP during chaining.
    pub max_lookback: usize,
    /// Minimum cumulative raw score for a synteny block to be retained.
    pub min_chain_score: u64,
    /// Minimum cumulative aligned bases for a synteny block to be retained.
    pub min_chain_bases: u64,
    /// Minimum aligned bases of an intervening opposite-strand/other-chrom block required to
    /// split an enclosing collinear chain across an internal gap (prevents tiny stray inverted
    /// repeats inside masked TE insertions from shattering megabase synteny blocks).
    pub min_split_bases: u64,
    /// Minimum number of HSPs per synteny block.
    pub min_chain_frags: usize,
    /// Minimum query overlap fraction with higher-scoring primary blocks to flag a secondary
    /// block as a duplication (`0.0..=1.0`, default `0.5`).
    pub duplication_overlap_frac: f32,
    /// Minimum net indel size (`|delta_q - delta_t|`, bp) to classify a collinear gap as a
    /// `Deletion` or `Insertion` event.
    pub min_indel_bp: u64,
    /// Maximum target separation (bp) between a primary block and an overlapping secondary block
    /// on the same chromosome to label the secondary copy a `TandemDuplication` (vs dispersed).
    pub max_tandem_dist: u64,
    /// Maximum forward target jump (bp) on the same chromosome & strand still classified as a
    /// `Deletion` before treating it as an `IntraChromTranslocation` (default `10_000_000` bp).
    pub max_collinear_jump: u64,
    /// Genomic window length (bp) emitted around each detected breakpoint (default `1_048_576`).
    pub breakpoint_window_size: u64,
}

impl Default for SyntenyConfig {
    fn default() -> Self {
        Self {
            max_gap_x: 50_000,
            max_gap_y: 50_000,
            max_diag_drift: 25_000,
            overlap_tolerance: 250,
            max_lookback: 256,
            min_chain_score: 200,
            min_chain_bases: 80,
            min_split_bases: 500,
            min_chain_frags: 1,
            duplication_overlap_frac: 0.5,
            min_indel_bp: 500,
            max_tandem_dist: 50_000,
            max_collinear_jump: 10_000_000,
            breakpoint_window_size: DEFAULT_BREAKPOINT_WINDOW_BP,
        }
    }
}

/// A single Conserved Synteny Block (CSB) formed by chaining collinear HSPs.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SyntenyBlock {
    /// 1-based deterministic block identifier (written back to `Fragment::block`).
    pub id: u32,
    /// Query sequence index in `query.records`.
    pub seq_x: u64,
    /// Target/reference sequence index in `reference.records`.
    pub seq_y: u64,
    /// Query sequence name (`query.records[seq_x].id`).
    pub query_id: String,
    /// Target sequence name (`reference.records[seq_y].id`).
    pub target_id: String,
    /// 0-based half-open start coordinate on `query_id`.
    pub q_start: u64,
    /// 0-based half-open end coordinate on `query_id`.
    pub q_end: u64,
    /// 0-based half-open forward-strand start coordinate on `target_id`.
    pub t_start: u64,
    /// 0-based half-open forward-strand end coordinate on `target_id`.
    pub t_end: u64,
    /// Relative orientation (`'+'` forward collinear, `'-'` inverted collinear).
    pub strand: char,
    /// Original indices into the input `fragments` slice, ordered along `query`.
    pub frag_indices: Vec<usize>,
    /// Sum of aligned HSP lengths in this block (bp).
    pub total_bases: u64,
    /// Sum of identical matching bases across chained HSPs.
    pub total_ident: u64,
    /// Sum of raw HSP scores across chained HSPs.
    pub total_score: u64,
    /// Weighted percent identity across chained HSPs (`0.0..=100.0`).
    pub mean_identity: f32,
    /// `true` for primary orthologous tiling blocks; `false` for secondary duplicated copies.
    pub is_primary: bool,
}

impl SyntenyBlock {
    /// Span of this block in query coordinates (`q_end - q_start`).
    #[inline]
    pub fn q_span(&self) -> u64 {
        self.q_end.saturating_sub(self.q_start)
    }

    /// Span of this block in target coordinates (`t_end - t_start`).
    #[inline]
    pub fn t_span(&self) -> u64 {
        self.t_end.saturating_sub(self.t_start)
    }
}

/// Classification of a structural rearrangement or evolutionary event between synteny blocks.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum EventKind {
    /// Large collinear gap with small net length difference.
    CollinearGap,
    /// Query sequence is shorter than target between adjacent collinear blocks (`delta_q < delta_t`).
    Deletion,
    /// Query sequence is longer than target between adjacent collinear blocks (`delta_q > delta_t`).
    Insertion,
    /// Strand flip (`+` <-> `-`) between adjacent primary blocks on the same chromosome pair.
    Inversion,
    /// Non-monotonic target order jump or large relocation on the same target chromosome.
    IntraChromTranslocation,
    /// Adjacent primary query blocks map to different target chromosomes.
    InterChromTranslocation,
    /// Secondary block overlapping a primary block and located nearby on the same target chromosome.
    TandemDuplication,
    /// Secondary block overlapping a primary block and located distantly on the same target chromosome.
    DispersedDuplication,
    /// Secondary block overlapping a primary block and mapping to a different target chromosome.
    InterChromDuplication,
}

impl EventKind {
    pub const fn as_str(self) -> &'static str {
        match self {
            EventKind::CollinearGap => "collinear_gap",
            EventKind::Deletion => "deletion",
            EventKind::Insertion => "insertion",
            EventKind::Inversion => "inversion",
            EventKind::IntraChromTranslocation => "intra_chrom_translocation",
            EventKind::InterChromTranslocation => "inter_chrom_translocation",
            EventKind::TandemDuplication => "tandem_duplication",
            EventKind::DispersedDuplication => "dispersed_duplication",
            EventKind::InterChromDuplication => "inter_chrom_duplication",
        }
    }
}

/// A detected structural rearrangement, breakpoint, or duplication event with a ready-to-score
/// AlphaGenome 1 Mb query window.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StructuralEvent {
    /// 1-based event identifier.
    pub id: u32,
    pub kind: EventKind,
    pub seq_x: u64,
    pub query_id: String,
    /// 0-based half-open breakpoint/event interval on `query_id`.
    pub q_start: u64,
    pub q_end: u64,
    pub left_block: Option<u32>,
    pub right_block: Option<u32>,
    pub left_target_id: Option<String>,
    pub left_t_pos: Option<u64>,
    pub left_strand: Option<char>,
    pub right_target_id: Option<String>,
    pub right_t_pos: Option<u64>,
    pub right_strand: Option<char>,
    /// Query coordinate gap between left and right blocks (or span for duplication events).
    pub delta_q: i64,
    /// Target coordinate gap along block orientation (0 for inter-chromosomal events).
    pub delta_t: i64,
    /// Net indel length `delta_q - delta_t` (positive = insertion in query, negative = deletion).
    pub net_indel: i64,
    /// Clamped 0-based half-open start of a `breakpoint_window_size` window centered on the event.
    pub window_q_start: u64,
    /// Clamped 0-based half-open end of a `breakpoint_window_size` window centered on the event.
    pub window_q_end: u64,
}

/// Complete output of collinear synteny chaining and structural variant classification.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SyntenyResult {
    pub blocks: Vec<SyntenyBlock>,
    pub events: Vec<StructuralEvent>,
    /// 1-based `SyntenyBlock::id` for each input fragment (`0` if unchained/filtered out).
    pub frag_blocks: Vec<i64>,
}

impl SyntenyResult {
    /// Write assigned 1-based block IDs directly into `fragments[i].block`.
    pub fn apply_blocks_to_fragments(&self, fragments: &mut [Fragment]) {
        for (frag, &blk) in fragments.iter_mut().zip(&self.frag_blocks) {
            frag.block = blk;
        }
    }
}

#[derive(Debug, Clone, Copy)]
struct NormFrag {
    orig_idx: usize,
    seq_x: u64,
    seq_y: u64,
    q_start: u64,
    q_end: u64,
    t_start: u64,
    t_end: u64,
    length: u64,
    ident: u64,
    score: u64,
    strand: char, // '+' or '-'
}

#[derive(Debug, Clone)]
struct RawChain {
    seq_x: u64,
    seq_y: u64,
    strand: char,
    frag_indices: Vec<usize>,
    q_start: u64,
    q_end: u64,
    t_start: u64,
    t_end: u64,
    total_bases: u64,
    total_ident: u64,
    total_score: u64,
    is_primary: bool,
}

/// Chain raw GECKO HSP fragments into Conserved Synteny Blocks (CSBs), classify primary vs.
/// duplicated blocks, and call structural rearrangement breakpoints with clamped 1 Mb windows.
pub fn chain_synteny(
    fragments: &[Fragment],
    query: &Genome,
    reference: &Genome,
    config: &SyntenyConfig,
) -> SyntenyResult {
    if fragments.is_empty() {
        return SyntenyResult {
            blocks: Vec::new(),
            events: Vec::new(),
            frag_blocks: Vec::new(),
        };
    }

    // 1. Normalize all fragments into local 0-based half-open forward coordinates and group by
    //    (seq_x, seq_y, strand).
    let mut groups: HashMap<(u64, u64, char), Vec<NormFrag>> = HashMap::new();
    for (idx, f) in fragments.iter().enumerate() {
        if (f.seq_x as usize) >= query.records.len()
            || (f.seq_y as usize) >= reference.records.len()
        {
            continue;
        }
        let lc: LocalCoords<'_> = resolve_local_coords(f, query, reference);
        if lc.query_end <= lc.query_start || lc.target_end <= lc.target_start {
            continue;
        }
        let nf = NormFrag {
            orig_idx: idx,
            seq_x: f.seq_x,
            seq_y: f.seq_y,
            q_start: lc.query_start,
            q_end: lc.query_end,
            t_start: lc.target_start,
            t_end: lc.target_end,
            length: f.length.max(lc.query_end - lc.query_start),
            ident: f.ident,
            score: f.score,
            strand: lc.strand,
        };
        groups
            .entry((nf.seq_x, nf.seq_y, nf.strand))
            .or_default()
            .push(nf);
    }

    // Deterministic key order across hash map.
    let mut keys: Vec<(u64, u64, char)> = groups.keys().copied().collect();
    keys.sort_unstable();

    let mut raw_chains: Vec<RawChain> = Vec::new();
    for key in keys {
        let mut group = groups.remove(&key).unwrap();
        chain_group(&mut group, config, &mut raw_chains);
    }

    // 1b. Prevent collinear chains from bridging across (and swallowing) an intervening
    //     micro-inversion, inter-chromosomal insertion, or local transposition that fills an
    //     unaligned internal gap between two consecutive HSPs of the chain.
    raw_chains =
        split_chains_on_intervening_blocks(raw_chains, fragments, query, reference, config);

    // 2. Partition into primary orthologous tiling vs. secondary duplicated blocks per query seq.
    let mut by_seq_x: HashMap<u64, Vec<usize>> = HashMap::new();
    for (ci, c) in raw_chains.iter().enumerate() {
        by_seq_x.entry(c.seq_x).or_default().push(ci);
    }

    for indices in by_seq_x.values_mut() {
        indices.sort_by(|&a, &b| {
            let ca = &raw_chains[a];
            let cb = &raw_chains[b];
            cb.total_score
                .cmp(&ca.total_score)
                .then_with(|| cb.total_bases.cmp(&ca.total_bases))
                .then_with(|| ca.q_start.cmp(&cb.q_start))
                .then_with(|| ca.t_start.cmp(&cb.t_start))
        });

        let mut primary_intervals: Vec<(u64, u64)> = Vec::new();
        for &ci in indices.iter() {
            let qs = raw_chains[ci].q_start;
            let qe = raw_chains[ci].q_end;
            let span = qe.saturating_sub(qs).max(1);
            let cov = covered_bases(&primary_intervals, qs, qe);
            let frac = cov as f32 / span as f32;
            if frac < config.duplication_overlap_frac {
                raw_chains[ci].is_primary = true;
                insert_interval(&mut primary_intervals, qs, qe);
            } else {
                raw_chains[ci].is_primary = false;
            }
        }
    }

    // 3. Deterministically order blocks and assign 1-based IDs.
    raw_chains.sort_by(|a, b| {
        a.seq_x
            .cmp(&b.seq_x)
            .then_with(|| b.is_primary.cmp(&a.is_primary))
            .then_with(|| a.q_start.cmp(&b.q_start))
            .then_with(|| a.t_start.cmp(&b.t_start))
            .then_with(|| a.seq_y.cmp(&b.seq_y))
            .then_with(|| a.strand.cmp(&b.strand))
    });

    let mut frag_blocks = vec![0i64; fragments.len()];
    let mut blocks = Vec::with_capacity(raw_chains.len());
    for (bi, rc) in raw_chains.into_iter().enumerate() {
        let id = (bi + 1) as u32;
        for &fi in &rc.frag_indices {
            frag_blocks[fi] = id as i64;
        }
        let mean_identity = if rc.total_bases == 0 {
            0.0
        } else {
            (100.0 * rc.total_ident as f64 / rc.total_bases as f64) as f32
        };
        let query_id = query.records[rc.seq_x as usize].id.clone();
        let target_id = reference.records[rc.seq_y as usize].id.clone();
        blocks.push(SyntenyBlock {
            id,
            seq_x: rc.seq_x,
            seq_y: rc.seq_y,
            query_id,
            target_id,
            q_start: rc.q_start,
            q_end: rc.q_end,
            t_start: rc.t_start,
            t_end: rc.t_end,
            strand: rc.strand,
            frag_indices: rc.frag_indices,
            total_bases: rc.total_bases,
            total_ident: rc.total_ident,
            total_score: rc.total_score,
            mean_identity,
            is_primary: rc.is_primary,
        });
    }

    // 4. Detect structural events & breakpoints per query sequence.
    let events = detect_events(&blocks, query, config);

    SyntenyResult {
        blocks,
        events,
        frag_blocks,
    }
}

/// Collinear DP chaining inside a single `(seq_x, seq_y, strand)` group.
fn chain_group(group: &mut [NormFrag], config: &SyntenyConfig, out: &mut Vec<RawChain>) {
    let n = group.len();
    if n == 0 {
        return;
    }

    group.sort_unstable_by(|a, b| {
        a.q_start
            .cmp(&b.q_start)
            .then_with(|| a.q_end.cmp(&b.q_end))
            .then_with(|| a.t_start.cmp(&b.t_start))
            .then_with(|| a.orig_idx.cmp(&b.orig_idx))
    });

    // Prefix maximum of `q_end` lets the inner lookback break as soon as no earlier fragment
    // can possibly be within `max_gap_x` of `group[j].q_start`.
    let mut prefix_max_q_end = vec![0u64; n];
    let mut cur_max = 0u64;
    for i in 0..n {
        if group[i].q_end > cur_max {
            cur_max = group[i].q_end;
        }
        prefix_max_q_end[i] = cur_max;
    }

    let mut dp_score = vec![0.0f64; n];
    let mut prev: Vec<Option<usize>> = vec![None; n];
    let ov_tol = config.overlap_tolerance as i64;
    let max_gx = config.max_gap_x as i64;
    let max_gy = config.max_gap_y as i64;
    let max_drift = config.max_diag_drift as i64;

    for j in 0..n {
        let fj = group[j];
        let base_score = fj.score as f64;
        let mut best = base_score;
        let mut best_prev = None;

        let mut checked = 0usize;
        let mut i = j;
        while i > 0 {
            i -= 1;
            if prefix_max_q_end[i].saturating_add(config.max_gap_x) < fj.q_start {
                break;
            }
            let fi = group[i];
            let dq = fj.q_start as i64 - fi.q_end as i64;
            if dq > max_gx {
                continue;
            }
            if dq < -ov_tol || fj.q_end <= fi.q_end {
                continue;
            }

            let dt = if fj.strand == '+' {
                if fj.t_start < fi.t_start || fj.t_end <= fi.t_end {
                    continue;
                }
                fj.t_start as i64 - fi.t_end as i64
            } else {
                if fj.t_end > fi.t_end || fj.t_start >= fi.t_start {
                    continue;
                }
                fi.t_start as i64 - fj.t_end as i64
            };

            if dt < -ov_tol || dt > max_gy {
                continue;
            }
            let drift = (dq - dt).abs();
            if drift > max_drift {
                continue;
            }

            checked += 1;
            let overlap = (-dq).max(0).max((-dt).max(0)) as u64;
            let eff_frac = if fj.length > 0 {
                fj.length.saturating_sub(overlap) as f64 / fj.length as f64
            } else {
                0.0
            };
            let gap_cost = 0.005 * (dq.max(0) + dt.max(0)) as f64 + 0.02 * drift as f64;
            let cand = dp_score[i] + base_score * eff_frac - gap_cost;
            if cand > best {
                best = cand;
                best_prev = Some(i);
            }
            if checked >= config.max_lookback {
                break;
            }
        }

        dp_score[j] = best;
        prev[j] = best_prev;
    }

    // Greedy chain extraction from highest DP endpoint score downwards, guaranteeing disjoint
    // fragment ownership across chains.
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_unstable_by(|&a, &b| {
        dp_score[b]
            .total_cmp(&dp_score[a])
            .then_with(|| group[b].score.cmp(&group[a].score))
            .then_with(|| group[a].q_start.cmp(&group[b].q_start))
    });

    let mut used = vec![false; n];
    for end_idx in order {
        if used[end_idx] {
            continue;
        }
        let mut chain_local = Vec::new();
        let mut cur = Some(end_idx);
        while let Some(u) = cur {
            if used[u] {
                break;
            }
            used[u] = true;
            chain_local.push(u);
            cur = prev[u];
        }
        chain_local.reverse();

        if chain_local.len() < config.min_chain_frags {
            continue;
        }

        let mut q_start = u64::MAX;
        let mut q_end = 0u64;
        let mut t_start = u64::MAX;
        let mut t_end = 0u64;
        let mut total_bases = 0u64;
        let mut total_ident = 0u64;
        let mut total_score = 0u64;
        let mut frag_indices = Vec::with_capacity(chain_local.len());

        for &u in &chain_local {
            let f = group[u];
            q_start = q_start.min(f.q_start);
            q_end = q_end.max(f.q_end);
            t_start = t_start.min(f.t_start);
            t_end = t_end.max(f.t_end);
            total_bases += f.length;
            total_ident += f.ident;
            total_score += f.score;
            frag_indices.push(f.orig_idx);
        }

        if total_score < config.min_chain_score || total_bases < config.min_chain_bases {
            continue;
        }

        out.push(RawChain {
            seq_x: group[chain_local[0]].seq_x,
            seq_y: group[chain_local[0]].seq_y,
            strand: group[chain_local[0]].strand,
            frag_indices,
            q_start,
            q_end,
            t_start,
            t_end,
            total_bases,
            total_ident,
            total_score,
            is_primary: false,
        });
    }
}

/// Split any multi-fragment chain at internal query gaps `[f_k.q_end, f_{k+1}.q_start)` that are
/// occupied by a distinct candidate block (e.g., an intervening micro-inversion on the opposite
/// strand, an inter-chromosomal insertion, or a non-collinear transposition).
fn split_chains_on_intervening_blocks(
    chains: Vec<RawChain>,
    fragments: &[Fragment],
    query: &Genome,
    reference: &Genome,
    config: &SyntenyConfig,
) -> Vec<RawChain> {
    #[derive(Clone, Copy)]
    struct ChainSpanInfo {
        ci: usize,
        q_start: u64,
        q_end: u64,
        seq_y: u64,
        strand: char,
        total_bases: u64,
    }
    #[derive(Clone, Copy)]
    struct ChainFragNorm {
        fi: usize,
        q_start: u64,
        q_end: u64,
        t_start: u64,
        t_end: u64,
        len: u64,
        ident: u64,
        score: u64,
    }

    // Index all chain query spans by `seq_x` for fast overlap queries.
    let mut spans_by_x: HashMap<u64, Vec<ChainSpanInfo>> = HashMap::new();
    for (ci, c) in chains.iter().enumerate() {
        spans_by_x.entry(c.seq_x).or_default().push(ChainSpanInfo {
            ci,
            q_start: c.q_start,
            q_end: c.q_end,
            seq_y: c.seq_y,
            strand: c.strand,
            total_bases: c.total_bases,
        });
    }

    let ov_tol = config.overlap_tolerance;
    let mut result = Vec::with_capacity(chains.len());

    for (ci, c) in chains.iter().enumerate() {
        if c.frag_indices.len() <= 1 {
            result.push(c.clone());
            continue;
        }
        let Some(peers) = spans_by_x.get(&c.seq_x) else {
            result.push(c.clone());
            continue;
        };

        // Resolve local coordinates of each fragment in this chain (ordered by query start).
        let mut norm_frags: Vec<ChainFragNorm> = Vec::with_capacity(c.frag_indices.len());
        for &fi in &c.frag_indices {
            let f = &fragments[fi];
            let lc = resolve_local_coords(f, query, reference);
            norm_frags.push(ChainFragNorm {
                fi,
                q_start: lc.query_start,
                q_end: lc.query_end,
                t_start: lc.target_start,
                t_end: lc.target_end,
                len: f.length.max(lc.query_end.saturating_sub(lc.query_start)),
                ident: f.ident,
                score: f.score,
            });
        }
        norm_frags.sort_unstable_by_key(|x| (x.q_start, x.q_end));

        let min_split = config.min_split_bases.max(config.min_chain_bases);
        let mut split_points: Vec<usize> = Vec::new();
        for k in 0..norm_frags.len() - 1 {
            let gap_start = norm_frags[k].q_end;
            let gap_end = norm_frags[k + 1].q_start;
            let gap_len = gap_end.saturating_sub(gap_start);
            if gap_len < min_split {
                continue;
            }
            // Check whether a substantial genuine rearrangement (different strand or chromosome,
            // meeting `min_split_bases` and filling >=20% of the gap or >=2.5 kb aligned bases)
            // occupies `[gap_start, gap_end)`. Tiny stray repeat hits inside masked TE gaps will
            // not shatter an enclosing synteny block.
            let has_intervening = peers.iter().any(|p| {
                if p.ci == ci || p.total_bases < min_split {
                    return false;
                }
                let inside_gap =
                    p.q_start + ov_tol >= gap_start && p.q_end <= gap_end.saturating_add(ov_tol);
                let in_gap_cov = p
                    .q_end
                    .min(gap_end)
                    .saturating_sub(p.q_start.max(gap_start));
                let distinct_origin = p.strand != c.strand || p.seq_y != c.seq_y;
                let substantial_fill =
                    in_gap_cov >= 2_500 || in_gap_cov.saturating_mul(5) >= gap_len;
                inside_gap
                    && in_gap_cov >= min_split
                    && ((distinct_origin && substantial_fill)
                        || in_gap_cov.saturating_mul(2) >= gap_len)
            });
            if has_intervening {
                split_points.push(k + 1);
            }
        }

        if split_points.is_empty() {
            result.push(c.clone());
            continue;
        }

        let mut start_idx = 0usize;
        split_points.push(norm_frags.len());
        for end_idx in split_points {
            let slice = &norm_frags[start_idx..end_idx];
            start_idx = end_idx;
            if slice.len() < config.min_chain_frags {
                continue;
            }
            let mut q_start = u64::MAX;
            let mut q_end = 0u64;
            let mut t_start = u64::MAX;
            let mut t_end = 0u64;
            let mut total_bases = 0u64;
            let mut total_ident = 0u64;
            let mut total_score = 0u64;
            let mut frag_indices = Vec::with_capacity(slice.len());
            for nf in slice {
                q_start = q_start.min(nf.q_start);
                q_end = q_end.max(nf.q_end);
                t_start = t_start.min(nf.t_start);
                t_end = t_end.max(nf.t_end);
                total_bases += nf.len;
                total_ident += nf.ident;
                total_score += nf.score;
                frag_indices.push(nf.fi);
            }
            if total_score >= config.min_chain_score && total_bases >= config.min_chain_bases {
                result.push(RawChain {
                    seq_x: c.seq_x,
                    seq_y: c.seq_y,
                    strand: c.strand,
                    frag_indices,
                    q_start,
                    q_end,
                    t_start,
                    t_end,
                    total_bases,
                    total_ident,
                    total_score,
                    is_primary: false,
                });
            }
        }
    }

    result
}

/// Compute union coverage of sorted disjoint intervals `intervals` over `[qs, qe)`.
fn covered_bases(intervals: &[(u64, u64)], qs: u64, qe: u64) -> u64 {
    let mut cov = 0u64;
    for &(s, e) in intervals {
        if e <= qs {
            continue;
        }
        if s >= qe {
            break;
        }
        cov += e.min(qe).saturating_sub(s.max(qs));
    }
    cov
}

/// Insert `[qs, qe)` into a sorted, coalesced list of disjoint intervals.
fn insert_interval(intervals: &mut Vec<(u64, u64)>, qs: u64, qe: u64) {
    intervals.push((qs, qe));
    intervals.sort_unstable_by_key(|&(s, _)| s);
    let mut merged: Vec<(u64, u64)> = Vec::with_capacity(intervals.len());
    for (s, e) in intervals.drain(..) {
        if let Some(last) = merged.last_mut()
            && s <= last.1
        {
            if e > last.1 {
                last.1 = e;
            }
            continue;
        }
        merged.push((s, e));
    }
    *intervals = merged;
}

/// Clamp a window of width `win_size` centered at `center` within `[0, chrom_len]`.
#[inline]
pub fn centered_window(center: u64, win_size: u64, chrom_len: u64) -> (u64, u64) {
    if chrom_len <= win_size {
        return (0, chrom_len);
    }
    let half = win_size / 2;
    let start = center.saturating_sub(half).min(chrom_len - win_size);
    (start, start + win_size)
}

fn detect_events(
    blocks: &[SyntenyBlock],
    query: &Genome,
    config: &SyntenyConfig,
) -> Vec<StructuralEvent> {
    let mut primary_by_x: HashMap<u64, Vec<&SyntenyBlock>> = HashMap::new();
    let mut secondary_by_x: HashMap<u64, Vec<&SyntenyBlock>> = HashMap::new();

    for b in blocks {
        if b.is_primary {
            primary_by_x.entry(b.seq_x).or_default().push(b);
        } else {
            secondary_by_x.entry(b.seq_x).or_default().push(b);
        }
    }

    let mut seq_xs: Vec<u64> = primary_by_x
        .keys()
        .chain(secondary_by_x.keys())
        .copied()
        .collect();
    seq_xs.sort_unstable();
    seq_xs.dedup();

    let mut events = Vec::new();
    let mut next_id = 1u32;

    for seq_x in seq_xs {
        let chrom_len = query.records[seq_x as usize].len;
        let primaries = primary_by_x.entry(seq_x).or_default();
        primaries.sort_unstable_by_key(|b| (b.q_start, b.q_end));

        // 1. Walk consecutive primary blocks along query to detect breakpoints and rearrangements.
        for pair in primaries.windows(2) {
            let left = pair[0];
            let right = pair[1];
            let bp_start = left.q_end.min(right.q_start);
            let bp_end = left.q_end.max(right.q_start);
            let center = bp_start + (bp_end - bp_start) / 2;
            let (win_s, win_e) = centered_window(center, config.breakpoint_window_size, chrom_len);

            let delta_q = right.q_start as i64 - left.q_end as i64;
            let left_t_anchor = if left.strand == '+' {
                left.t_end
            } else {
                left.t_start
            };
            let right_t_anchor = if right.strand == '+' {
                right.t_start
            } else {
                right.t_end
            };

            let (kind, delta_t, net_indel) = if left.seq_y != right.seq_y {
                (EventKind::InterChromTranslocation, 0i64, delta_q)
            } else if left.strand != right.strand {
                let dt = right_t_anchor as i64 - left_t_anchor as i64;
                (EventKind::Inversion, dt, delta_q - dt.abs())
            } else {
                let dt = if left.strand == '+' {
                    right.t_start as i64 - left.t_end as i64
                } else {
                    left.t_start as i64 - right.t_end as i64
                };
                let indel = delta_q - dt;
                if dt < -(config.overlap_tolerance as i64) {
                    let ov_t = left
                        .t_end
                        .min(right.t_end)
                        .saturating_sub(left.t_start.max(right.t_start));
                    let backtrack = (-dt) as u64;
                    if delta_q.unsigned_abs() <= config.max_gap_x && ov_t >= config.min_indel_bp {
                        let sep_between_copies = backtrack.saturating_sub(ov_t);
                        if sep_between_copies <= config.max_tandem_dist {
                            (EventKind::TandemDuplication, dt, ov_t as i64)
                        } else {
                            (EventKind::DispersedDuplication, dt, ov_t as i64)
                        }
                    } else {
                        (EventKind::IntraChromTranslocation, dt, indel)
                    }
                } else if dt > config.max_collinear_jump as i64 {
                    (EventKind::IntraChromTranslocation, dt, indel)
                } else if indel <= -(config.min_indel_bp as i64) {
                    (EventKind::Deletion, dt, indel)
                } else if indel >= config.min_indel_bp as i64 {
                    (EventKind::Insertion, dt, indel)
                } else if delta_q.unsigned_abs() >= config.min_indel_bp
                    || dt.unsigned_abs() >= config.min_indel_bp
                {
                    (EventKind::CollinearGap, dt, indel)
                } else {
                    continue;
                }
            };

            events.push(StructuralEvent {
                id: next_id,
                kind,
                seq_x,
                query_id: left.query_id.clone(),
                q_start: bp_start,
                q_end: bp_end,
                left_block: Some(left.id),
                right_block: Some(right.id),
                left_target_id: Some(left.target_id.clone()),
                left_t_pos: Some(left_t_anchor),
                left_strand: Some(left.strand),
                right_target_id: Some(right.target_id.clone()),
                right_t_pos: Some(right_t_anchor),
                right_strand: Some(right.strand),
                delta_q,
                delta_t,
                net_indel,
                window_q_start: win_s,
                window_q_end: win_e,
            });
            next_id += 1;
        }

        // 2. Classify secondary blocks as tandem, dispersed, or inter-chromosomal duplications,
        //    suppressing endogenous repeat/paralog hits whose target interval is already tiled by
        //    primary orthologous blocks on the same target sequence.
        if let Some(secondaries) = secondary_by_x.get(&seq_x) {
            let mut primary_target_intervals: HashMap<u64, Vec<(u64, u64)>> = HashMap::new();
            for &p in primaries.iter() {
                let ivs = primary_target_intervals.entry(p.seq_y).or_default();
                insert_interval(ivs, p.t_start, p.t_end);
            }

            for &sec in secondaries {
                let t_span = sec.t_end.saturating_sub(sec.t_start).max(1);
                let t_cov = primary_target_intervals
                    .get(&sec.seq_y)
                    .map_or(0, |ivs| covered_bases(ivs, sec.t_start, sec.t_end));
                if (t_cov as f32 / t_span as f32) >= config.duplication_overlap_frac {
                    continue;
                }

                let best_prim = primaries.iter().copied().max_by_key(|p| {
                    let ov = p
                        .q_end
                        .min(sec.q_end)
                        .saturating_sub(p.q_start.max(sec.q_start));
                    (ov, p.total_score)
                });

                let (kind, prim_id, prim_tid, prim_tpos, prim_strand, dt) = match best_prim {
                    Some(prim) if prim.seq_y != sec.seq_y => (
                        EventKind::InterChromDuplication,
                        Some(prim.id),
                        Some(prim.target_id.clone()),
                        Some(prim.t_start),
                        Some(prim.strand),
                        0i64,
                    ),
                    Some(prim) => {
                        let sep = if sec.t_start >= prim.t_end {
                            sec.t_start - prim.t_end
                        } else {
                            prim.t_start.saturating_sub(sec.t_end)
                        };
                        let k = if sep <= config.max_tandem_dist {
                            EventKind::TandemDuplication
                        } else {
                            EventKind::DispersedDuplication
                        };
                        (
                            k,
                            Some(prim.id),
                            Some(prim.target_id.clone()),
                            Some(prim.t_start),
                            Some(prim.strand),
                            sec.t_start as i64 - prim.t_start as i64,
                        )
                    }
                    None => (EventKind::DispersedDuplication, None, None, None, None, 0),
                };

                let center = sec.q_start + sec.q_span() / 2;
                let (win_s, win_e) =
                    centered_window(center, config.breakpoint_window_size, chrom_len);
                events.push(StructuralEvent {
                    id: next_id,
                    kind,
                    seq_x,
                    query_id: sec.query_id.clone(),
                    q_start: sec.q_start,
                    q_end: sec.q_end,
                    left_block: prim_id,
                    right_block: Some(sec.id),
                    left_target_id: prim_tid,
                    left_t_pos: prim_tpos,
                    left_strand: prim_strand,
                    right_target_id: Some(sec.target_id.clone()),
                    right_t_pos: Some(sec.t_start),
                    right_strand: Some(sec.strand),
                    delta_q: sec.q_span() as i64,
                    delta_t: dt,
                    net_indel: sec.q_span() as i64,
                    window_q_start: win_s,
                    window_q_end: win_e,
                });
                next_id += 1;
            }
        }
    }

    events
}

// ============================================================================
// Piecewise Coordinate-Transfer & AlphaGenome 1D / 2D Track Warping
// ============================================================================

/// Result of projecting a single query coordinate onto target genome coordinates.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct MappedPoint {
    pub seq_y: u64,
    pub t_pos: u64,
    pub strand: char,
    pub block_id: u32,
}

/// Reduction operator applied when multiple query bins project onto the same target bin
/// (e.g., tandem/dispersed duplications or sub-bin indels).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum WarpAggregation {
    /// Arithmetic mean across colliding query bins (legacy default; suitable for ratios/intensities).
    #[default]
    Mean,
    /// Sum across colliding query bins (preserves total read counts / copy dosage / contact mass).
    Sum,
    /// Maximum across colliding query bins (preserves peak signal / strongest chromatin contact).
    Max,
}

/// Specification of one target genomic window in a multi-window/multi-chromosome projection.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct TargetWindowSpec {
    /// Reference sequence index (`seq_y`).
    pub seq_y: u64,
    /// 0-based start coordinate of this target window on `seq_y`.
    pub t_win_start: u64,
    /// Number of fixed-size bins in this target window.
    pub t_num_bins: usize,
}

/// Result of projecting a single query bin across multiple target chromosomes/windows.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct MultiMappedBin {
    /// Index into the caller's `windows` slice, or `-1` if unmapped.
    pub window_idx: i32,
    /// Local bin index inside `windows[window_idx]`, or `-1` if unmapped.
    pub local_bin: i32,
    /// Global concatenated bin index across all target windows, or `-1` if unmapped.
    pub global_bin: i32,
    /// Alignment strand (`'+'`, `'-'`, or `'.'` when unmapped).
    pub strand: char,
}

#[inline(always)]
fn accumulate_bin(acc: &mut [f64], cnt: &mut [u32], dst: usize, val: f64, agg: WarpAggregation) {
    let c = cnt[dst];
    match agg {
        WarpAggregation::Mean | WarpAggregation::Sum => {
            acc[dst] += val;
        }
        WarpAggregation::Max => {
            if c == 0 || val > acc[dst] {
                acc[dst] = val;
            }
        }
    }
    cnt[dst] = c + 1;
}

fn finalize_bins(acc: &[f64], cnt: &[u32], agg: WarpAggregation) -> (Vec<f32>, Vec<u8>) {
    let n = cnt.len();
    let mut warped = vec![0.0f32; n];
    let mut mask = vec![0u8; n];
    for i in 0..n {
        if cnt[i] > 0 {
            warped[i] = match agg {
                WarpAggregation::Mean => (acc[i] / cnt[i] as f64) as f32,
                WarpAggregation::Sum | WarpAggregation::Max => acc[i] as f32,
            };
            mask[i] = 1;
        }
    }
    (warped, mask)
}

#[derive(Debug, Clone, Copy)]
struct MapSegment {
    q_start: u64,
    q_end: u64,
    seq_y: u64,
    t_start: u64,
    t_end: u64,
    strand: char,
    block_id: u32,
}

/// Piecewise linear coordinate transfer map from one query chromosome/window into target
/// reference coordinates, built from primary chained HSPs and intra-block collinear gaps.
#[derive(Debug, Clone)]
pub struct CoordinateMap {
    pub seq_x: u64,
    segments: Vec<MapSegment>,
}

impl CoordinateMap {
    /// Build a [`CoordinateMap`] for `seq_x` from primary synteny blocks and their constituent
    /// ungapped HSPs (interpolating cleanly across small intra-block gaps while leaving
    /// inter-block rearrangement gaps unmapped).
    pub fn from_synteny(
        seq_x: u64,
        synteny: &SyntenyResult,
        fragments: &[Fragment],
        query: &Genome,
        reference: &Genome,
    ) -> Self {
        let mut raw_segs: Vec<MapSegment> = Vec::new();

        for blk in &synteny.blocks {
            if !blk.is_primary || blk.seq_x != seq_x {
                continue;
            }
            let mut hsp_segs: Vec<MapSegment> = Vec::with_capacity(blk.frag_indices.len());
            for &fi in &blk.frag_indices {
                let lc = resolve_local_coords(&fragments[fi], query, reference);
                if lc.query_end > lc.query_start && lc.target_end > lc.target_start {
                    hsp_segs.push(MapSegment {
                        q_start: lc.query_start,
                        q_end: lc.query_end,
                        seq_y: blk.seq_y,
                        t_start: lc.target_start,
                        t_end: lc.target_end,
                        strand: blk.strand,
                        block_id: blk.id,
                    });
                }
            }
            hsp_segs.sort_unstable_by_key(|s| (s.q_start, s.q_end));

            // Emit exact HSP segments plus collinear interpolation bridges between consecutive
            // non-overlapping HSPs within the same synteny block.
            for idx in 0..hsp_segs.len() {
                let cur = hsp_segs[idx];
                raw_segs.push(cur);
                if idx + 1 < hsp_segs.len() {
                    let nxt = hsp_segs[idx + 1];
                    if nxt.q_start > cur.q_end {
                        if blk.strand == '+' && nxt.t_start > cur.t_end {
                            raw_segs.push(MapSegment {
                                q_start: cur.q_end,
                                q_end: nxt.q_start,
                                seq_y: blk.seq_y,
                                t_start: cur.t_end,
                                t_end: nxt.t_start,
                                strand: '+',
                                block_id: blk.id,
                            });
                        } else if blk.strand == '-' && cur.t_start > nxt.t_end {
                            raw_segs.push(MapSegment {
                                q_start: cur.q_end,
                                q_end: nxt.q_start,
                                seq_y: blk.seq_y,
                                t_start: nxt.t_end,
                                t_end: cur.t_start,
                                strand: '-',
                                block_id: blk.id,
                            });
                        }
                    }
                }
            }
        }

        // Resolve minor overlaps between adjacent segments deterministically by sorting on
        // `(q_start, -len)` and trimming overlapping prefixes so binary search is exact.
        raw_segs.sort_unstable_by(|a, b| {
            a.q_start
                .cmp(&b.q_start)
                .then_with(|| (b.q_end - b.q_start).cmp(&(a.q_end - a.q_start)))
        });

        let mut segments: Vec<MapSegment> = Vec::with_capacity(raw_segs.len());
        let mut cursor = 0u64;
        for seg in raw_segs {
            if seg.q_end <= cursor {
                continue;
            }
            if seg.q_start < cursor {
                let trim = cursor - seg.q_start;
                let q_len = (seg.q_end - seg.q_start) as f64;
                let t_len = (seg.t_end - seg.t_start) as f64;
                let t_trim = ((trim as f64 / q_len) * t_len).round() as u64;
                let (ts, te) = if seg.strand == '+' {
                    ((seg.t_start + t_trim).min(seg.t_end), seg.t_end)
                } else {
                    (
                        seg.t_start,
                        seg.t_end.saturating_sub(t_trim).max(seg.t_start),
                    )
                };
                if te > ts {
                    segments.push(MapSegment {
                        q_start: cursor,
                        q_end: seg.q_end,
                        seq_y: seg.seq_y,
                        t_start: ts,
                        t_end: te,
                        strand: seg.strand,
                        block_id: seg.block_id,
                    });
                    cursor = seg.q_end;
                }
            } else {
                segments.push(seg);
                cursor = seg.q_end;
            }
        }

        Self { seq_x, segments }
    }

    /// Number of non-overlapping piecewise mapping segments.
    #[inline]
    pub fn num_segments(&self) -> usize {
        self.segments.len()
    }

    /// Project a 0-based query coordinate `q_pos` into target coordinates in $O(\log S)$.
    #[inline]
    pub fn map_point(&self, q_pos: u64) -> Option<MappedPoint> {
        let idx = self.segments.partition_point(|s| s.q_end <= q_pos);
        let seg = self.segments.get(idx)?;
        if q_pos < seg.q_start || q_pos >= seg.q_end {
            return None;
        }
        let q_len = seg.q_end - seg.q_start;
        let t_len = seg.t_end - seg.t_start;
        let offset_q = q_pos - seg.q_start;
        let offset_t = if q_len == t_len {
            offset_q
        } else {
            ((offset_q as u128 * t_len as u128) / q_len as u128) as u64
        };
        let t_pos = if seg.strand == '+' {
            (seg.t_start + offset_t).min(seg.t_end - 1)
        } else {
            seg.t_end.saturating_sub(1 + offset_t).max(seg.t_start)
        };
        Some(MappedPoint {
            seq_y: seg.seq_y,
            t_pos,
            strand: seg.strand,
            block_id: seg.block_id,
        })
    }

    /// Map each query bin center `[q_win_start + i*bin_size + bin_size/2]` to a target bin index
    /// inside `[t_win_start, t_win_start + t_num_bins * bin_size)` on `t_seq`, returning `-1` for
    /// unmapped or out-of-window/other-chromosome bins.
    pub fn map_bins(
        &self,
        q_num_bins: usize,
        q_win_start: u64,
        bin_size: u64,
        t_seq: u64,
        t_win_start: u64,
        t_num_bins: usize,
    ) -> Vec<i32> {
        if bin_size == 0 {
            return vec![-1i32; q_num_bins];
        }
        let t_win_end = t_win_start.saturating_add((t_num_bins as u64).saturating_mul(bin_size));
        let half = bin_size / 2;
        let mut out = vec![-1i32; q_num_bins];
        for (qi, slot) in out.iter_mut().enumerate() {
            let q_center = q_win_start + (qi as u64) * bin_size + half;
            if let Some(mp) = self.map_point(q_center)
                && mp.seq_y == t_seq
                && mp.t_pos >= t_win_start
                && mp.t_pos < t_win_end
            {
                let ti = ((mp.t_pos - t_win_start) / bin_size) as usize;
                if ti < t_num_bins {
                    *slot = ti as i32;
                }
            }
        }
        out
    }

    /// Map each query bin center across multiple target chromosomes/windows (`windows`), preserving
    /// partner chromosomes across inter-chromosomal translocations (`seq_y_A` and `seq_y_B`) and
    /// recording per-bin alignment strand (`'+'` / `'-'`).
    pub fn map_bins_multi(
        &self,
        q_num_bins: usize,
        q_win_start: u64,
        bin_size: u64,
        windows: &[TargetWindowSpec],
    ) -> Vec<MultiMappedBin> {
        let unmapped = MultiMappedBin {
            window_idx: -1,
            local_bin: -1,
            global_bin: -1,
            strand: '.',
        };
        if bin_size == 0 || windows.is_empty() {
            return vec![unmapped; q_num_bins];
        }

        let mut win_offsets = Vec::with_capacity(windows.len());
        let mut win_ends = Vec::with_capacity(windows.len());
        let mut acc = 0usize;
        for w in windows {
            win_offsets.push(acc);
            acc = acc.saturating_add(w.t_num_bins);
            win_ends.push(
                w.t_win_start
                    .saturating_add((w.t_num_bins as u64).saturating_mul(bin_size)),
            );
        }

        let half = bin_size / 2;
        let mut out = vec![unmapped; q_num_bins];
        for (qi, slot) in out.iter_mut().enumerate() {
            let q_center = q_win_start + (qi as u64) * bin_size + half;
            if let Some(mp) = self.map_point(q_center) {
                for (wi, w) in windows.iter().enumerate() {
                    if mp.seq_y == w.seq_y && mp.t_pos >= w.t_win_start && mp.t_pos < win_ends[wi] {
                        let local = ((mp.t_pos - w.t_win_start) / bin_size) as usize;
                        if local < w.t_num_bins {
                            *slot = MultiMappedBin {
                                window_idx: wi as i32,
                                local_bin: local as i32,
                                global_bin: (win_offsets[wi] + local) as i32,
                                strand: mp.strand,
                            };
                            break;
                        }
                    }
                }
            }
        }
        out
    }

    /// Warp a 1D signal track from rearranged query coordinates into target window coordinates
    /// with configurable duplicate-bin aggregation (`Mean`, `Sum`, `Max`), returning
    /// `(warped_values, mapped_mask, copy_multiplicity)`.
    #[allow(clippy::too_many_arguments)]
    pub fn warp_1d_track_with_agg(
        &self,
        q_track: &[f32],
        q_win_start: u64,
        bin_size: u64,
        t_seq: u64,
        t_win_start: u64,
        t_num_bins: usize,
        agg: WarpAggregation,
    ) -> (Vec<f32>, Vec<u8>, Vec<u32>) {
        let bin_map = self.map_bins(
            q_track.len(),
            q_win_start,
            bin_size,
            t_seq,
            t_win_start,
            t_num_bins,
        );
        let mut acc = vec![0.0f64; t_num_bins];
        let mut cnt = vec![0u32; t_num_bins];
        for (qi, &ti) in bin_map.iter().enumerate() {
            if ti >= 0 {
                accumulate_bin(&mut acc, &mut cnt, ti as usize, q_track[qi] as f64, agg);
            }
        }
        let (warped, mask) = finalize_bins(&acc, &cnt, agg);
        (warped, mask, cnt)
    }

    /// Warp a 1D signal track (e.g., RNA-seq, ATAC-seq, CAGE, splicing, methylation) from
    /// rearranged query window coordinates into target window coordinates.
    ///
    /// Returns `(warped_values, mapped_mask)` where `mapped_mask[t] == 1` iff at least one query
    /// bin projected onto target bin `t`.
    pub fn warp_1d_track(
        &self,
        q_track: &[f32],
        q_win_start: u64,
        bin_size: u64,
        t_seq: u64,
        t_win_start: u64,
        t_num_bins: usize,
    ) -> (Vec<f32>, Vec<u8>) {
        let (warped, mask, _) = self.warp_1d_track_with_agg(
            q_track,
            q_win_start,
            bin_size,
            t_seq,
            t_win_start,
            t_num_bins,
            WarpAggregation::Mean,
        );
        (warped, mask)
    }

    /// Warp a paired stranded (`+` / `-`) 1D signal track (e.g., RNA-seq, CAGE, PRO-cap,
    /// `SPLICE_SITES`, `DNASE`) from query coordinates into target coordinates, automatically
    /// swapping `+ <-> -` across inverted (`'-'`) synteny blocks and reporting per-bin copy
    /// multiplicity.
    ///
    /// When `minus_bp_roll` is `true` and `bin_size == 1`, reverse-strand hits apply a `+1 bp`
    /// coordinate roll matching 1-bp staggered cleavage assays (e.g., AlphaGenome `DNASE`).
    ///
    /// Returns `(t_plus, t_minus, mapped_mask, copy_multiplicity)`.
    #[allow(clippy::too_many_arguments, clippy::type_complexity)]
    pub fn warp_stranded_1d_tracks(
        &self,
        q_plus: &[f32],
        q_minus: &[f32],
        q_win_start: u64,
        bin_size: u64,
        t_seq: u64,
        t_win_start: u64,
        t_num_bins: usize,
        agg: WarpAggregation,
        minus_bp_roll: bool,
    ) -> (Vec<f32>, Vec<f32>, Vec<u8>, Vec<u32>) {
        assert_eq!(
            q_plus.len(),
            q_minus.len(),
            "q_plus and q_minus must have identical lengths"
        );
        if bin_size == 0 || t_num_bins == 0 {
            return (
                vec![0.0f32; t_num_bins],
                vec![0.0f32; t_num_bins],
                vec![0u8; t_num_bins],
                vec![0u32; t_num_bins],
            );
        }

        let t_win_end = t_win_start.saturating_add((t_num_bins as u64).saturating_mul(bin_size));
        let half = bin_size / 2;
        let mut acc_p = vec![0.0f64; t_num_bins];
        let mut acc_m = vec![0.0f64; t_num_bins];
        let mut cnt_p = vec![0u32; t_num_bins];
        let mut cnt_m = vec![0u32; t_num_bins];

        for qi in 0..q_plus.len() {
            let q_center = q_win_start + (qi as u64) * bin_size + half;
            if let Some(mp) = self.map_point(q_center)
                && mp.seq_y == t_seq
            {
                let t_pos = if mp.strand == '-' && minus_bp_roll && bin_size == 1 {
                    mp.t_pos.saturating_add(1)
                } else {
                    mp.t_pos
                };
                if t_pos < t_win_start || t_pos >= t_win_end {
                    continue;
                }
                let ti = ((t_pos - t_win_start) / bin_size) as usize;
                if ti >= t_num_bins {
                    continue;
                }
                let (vp, vm) = if mp.strand == '-' {
                    (q_minus[qi] as f64, q_plus[qi] as f64)
                } else {
                    (q_plus[qi] as f64, q_minus[qi] as f64)
                };
                accumulate_bin(&mut acc_p, &mut cnt_p, ti, vp, agg);
                accumulate_bin(&mut acc_m, &mut cnt_m, ti, vm, agg);
            }
        }

        let (t_plus, mask) = finalize_bins(&acc_p, &cnt_p, agg);
        let (t_minus, _) = finalize_bins(&acc_m, &cnt_m, agg);
        (t_plus, t_minus, mask, cnt_p)
    }

    /// Warp a flat row-major `q_n x q_n` 2D contact map into a single target window `(t_n x t_n)`
    /// with configurable duplicate-bin aggregation (`Mean`, `Sum`, `Max`), returning
    /// `(warped_2d, mapped_mask_2d, multiplicity_2d, q_to_t_bin)`.
    #[allow(clippy::too_many_arguments, clippy::type_complexity)]
    pub fn warp_2d_contact_map_with_agg(
        &self,
        q_contact: &[f32],
        q_n: usize,
        q_win_start: u64,
        bin_size: u64,
        t_seq: u64,
        t_win_start: u64,
        t_n: usize,
        agg: WarpAggregation,
    ) -> (Vec<f32>, Vec<u8>, Vec<u32>, Vec<i32>) {
        assert_eq!(
            q_contact.len(),
            q_n * q_n,
            "q_contact length must equal q_n * q_n"
        );
        let bin_map = self.map_bins(q_n, q_win_start, bin_size, t_seq, t_win_start, t_n);
        let total = t_n * t_n;
        let mut acc = vec![0.0f64; total];
        let mut cnt = vec![0u32; total];

        for qi in 0..q_n {
            let ti = bin_map[qi];
            if ti < 0 {
                continue;
            }
            let ti_row = (ti as usize) * t_n;
            let qi_row = qi * q_n;
            for qj in 0..q_n {
                let tj = bin_map[qj];
                if tj < 0 {
                    continue;
                }
                let dst = ti_row + (tj as usize);
                accumulate_bin(&mut acc, &mut cnt, dst, q_contact[qi_row + qj] as f64, agg);
            }
        }

        let (warped, mask) = finalize_bins(&acc, &cnt, agg);
        (warped, mask, cnt, bin_map)
    }

    /// Warp a flat row-major `q_n x q_n` 2D contact map (e.g., AlphaGenome `CONTACT_MAPS` at
    /// 2,048 bp resolution) from rearranged query coordinates into target coordinates.
    ///
    /// Returns `(warped_2d, mapped_mask_2d, q_to_t_bin)`.
    #[allow(clippy::too_many_arguments)]
    pub fn warp_2d_contact_map(
        &self,
        q_contact: &[f32],
        q_n: usize,
        q_win_start: u64,
        bin_size: u64,
        t_seq: u64,
        t_win_start: u64,
        t_n: usize,
    ) -> (Vec<f32>, Vec<u8>, Vec<i32>) {
        let (warped, mask, _, bin_map) = self.warp_2d_contact_map_with_agg(
            q_contact,
            q_n,
            q_win_start,
            bin_size,
            t_seq,
            t_win_start,
            t_n,
            WarpAggregation::Mean,
        );
        (warped, mask, bin_map)
    }

    /// Warp a flat row-major `q_n x q_n` 2D contact map across multiple target chromosomes/windows
    /// (`windows`), preserving both intra-chromosomal (`cis`) and inter-chromosomal (`trans`)
    /// neo-contacts across translocation breakpoints in a concatenated `(total_t x total_t)` canvas.
    ///
    /// Returns `(warped_2d, mapped_mask_2d, multiplicity_2d, mapped_bins)`.
    #[allow(clippy::too_many_arguments, clippy::type_complexity)]
    pub fn warp_2d_contact_map_multi(
        &self,
        q_contact: &[f32],
        q_n: usize,
        q_win_start: u64,
        bin_size: u64,
        windows: &[TargetWindowSpec],
        agg: WarpAggregation,
    ) -> (Vec<f32>, Vec<u8>, Vec<u32>, Vec<MultiMappedBin>) {
        assert_eq!(
            q_contact.len(),
            q_n * q_n,
            "q_contact length must equal q_n * q_n"
        );
        let mapped = self.map_bins_multi(q_n, q_win_start, bin_size, windows);
        let total_t: usize = windows.iter().map(|w| w.t_num_bins).sum();
        let total = total_t * total_t;
        let mut acc = vec![0.0f64; total];
        let mut cnt = vec![0u32; total];

        for qi in 0..q_n {
            let ti = mapped[qi].global_bin;
            if ti < 0 {
                continue;
            }
            let ti_row = (ti as usize) * total_t;
            let qi_row = qi * q_n;
            for qj in 0..q_n {
                let tj = mapped[qj].global_bin;
                if tj < 0 {
                    continue;
                }
                let dst = ti_row + (tj as usize);
                accumulate_bin(&mut acc, &mut cnt, dst, q_contact[qi_row + qj] as f64, agg);
            }
        }

        let (warped, mask) = finalize_bins(&acc, &cnt, agg);
        (warped, mask, cnt, mapped)
    }
}

/// Quantitative summary of 3D contact / co-synteny disruption caused by a structural rearrangement.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ContactRuptureSummary {
    /// Fraction of upper-triangular target pixel pairs cleanly mapped across the rearrangement.
    pub mapped_fraction: f32,
    /// Mean absolute contact difference `|warped_alt - ref|` across mapped off-diagonal pairs.
    pub mean_abs_delta: f32,
    /// Cumulative contact loss (`max(0, ref - warped_alt)`) on mapped pairs (enhancer disconnection).
    pub lost_contact_mass: f64,
    /// Cumulative ectopic contact gain (`max(0, warped_alt - ref)`) on mapped pairs (neo-TAD / hijacking).
    pub gained_contact_mass: f64,
    /// Total contact mass lost inside deleted / unmapped pixels (`mask == 0`).
    pub unmapped_ref_mass: f64,
    /// Per-bin signed contact change `(gained - lost) / n_bins`.
    pub per_bin_net_delta: Vec<f32>,
}

/// Compare a reference `n x n` 2D contact (or co-synteny) matrix against a coordinate-warped
/// alternate-allele `n x n` matrix.
pub fn summarize_contact_rupture(
    ref_contact: &[f32],
    warped_alt: &[f32],
    mapped_mask: &[u8],
    n: usize,
) -> ContactRuptureSummary {
    assert_eq!(ref_contact.len(), n * n);
    assert_eq!(warped_alt.len(), n * n);
    assert_eq!(mapped_mask.len(), n * n);

    let mut total_pairs = 0u64;
    let mut mapped_pairs = 0u64;
    let mut abs_delta_sum = 0.0f64;
    let mut lost_mass = 0.0f64;
    let mut gained_mass = 0.0f64;
    let mut unmapped_ref_mass = 0.0f64;
    let mut bin_delta = vec![0.0f64; n];

    for i in 0..n {
        let row = i * n;
        for j in (i + 1)..n {
            total_pairs += 1;
            let idx = row + j;
            let r = ref_contact[idx] as f64;
            if mapped_mask[idx] != 0 {
                mapped_pairs += 1;
                let a = warped_alt[idx] as f64;
                let d = a - r;
                abs_delta_sum += d.abs();
                if d < 0.0 {
                    lost_mass += -d;
                } else {
                    gained_mass += d;
                }
                bin_delta[i] += d;
                bin_delta[j] += d;
            } else {
                unmapped_ref_mass += r.max(0.0);
                bin_delta[i] -= r;
                bin_delta[j] -= r;
            }
        }
    }

    let denom = n.max(1) as f64;
    ContactRuptureSummary {
        mapped_fraction: if total_pairs == 0 {
            0.0
        } else {
            mapped_pairs as f32 / total_pairs as f32
        },
        mean_abs_delta: if mapped_pairs == 0 {
            0.0
        } else {
            (abs_delta_sum / mapped_pairs as f64) as f32
        },
        lost_contact_mass: lost_mass,
        gained_contact_mass: gained_mass,
        unmapped_ref_mass,
        per_bin_net_delta: bin_delta.into_iter().map(|v| (v / denom) as f32).collect(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pipeline::{CompareConfig, compare_genomes};
    use crate::seq::complement_base;

    fn pseudo_dna(seed: u64, len: usize) -> Vec<u8> {
        const BASES: [u8; 4] = *b"ACGT";
        let mut x = seed | 1;
        let mut out = Vec::with_capacity(len);
        for _ in 0..len {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            out.push(BASES[(x as usize) & 3]);
        }
        out
    }

    fn revcomp(seq: &[u8]) -> Vec<u8> {
        seq.iter().rev().map(|&b| complement_base(b)).collect()
    }

    #[test]
    fn detects_flanked_inversion_and_warps_1d_and_2d_tracks() {
        // Construct a 13 kb reference chromosome: A (3 kb) + B (7 kb) + C (3 kb).
        // With drop-to-zero (+4/-4) scoring, A (+12,000) decays to 0 inside the 7 kb inverted B,
        // leaving A(+) and C(+) on the exact same diagonal 0 so chain-splitting across B(-) is
        // directly exercised.
        let a = pseudo_dna(101, 3_000);
        let b = pseudo_dna(202, 7_000);
        let c = pseudo_dna(303, 3_000);

        let mut ref_seq = Vec::with_capacity(13_000);
        ref_seq.extend_from_slice(&a);
        ref_seq.extend_from_slice(&b);
        ref_seq.extend_from_slice(&c);

        // Query has B inverted cleanly: A + revcomp(B) + C.
        let mut qry_seq = Vec::with_capacity(13_000);
        qry_seq.extend_from_slice(&a);
        qry_seq.extend_from_slice(&revcomp(&b));
        qry_seq.extend_from_slice(&c);

        let reference = Genome::from_records("ref", [("chr1", ref_seq.as_slice())]);
        let query = Genome::from_records("qry", [("chr1_inv", qry_seq.as_slice())]);

        let cfg = CompareConfig {
            min_length: 200,
            min_similarity: 80.0,
            word_length: 16,
            ..CompareConfig::default()
        };
        let res = compare_genomes(&query, &reference, &cfg, None).unwrap();
        let syn = chain_synteny(
            &res.fragments,
            &query,
            &reference,
            &SyntenyConfig::default(),
        );

        let primaries: Vec<&SyntenyBlock> = syn.blocks.iter().filter(|b| b.is_primary).collect();
        assert_eq!(
            primaries.len(),
            3,
            "expected A(+), B(-), C(+) blocks; frags={:?}; blocks={:?}",
            res.fragments,
            syn.blocks
        );
        assert_eq!(primaries[0].strand, '+');
        assert_eq!(primaries[1].strand, '-');
        assert_eq!(primaries[2].strand, '+');

        // Both inversion breakpoints must be classified as EventKind::Inversion.
        let inv_events: Vec<&StructuralEvent> = syn
            .events
            .iter()
            .filter(|e| e.kind == EventKind::Inversion)
            .collect();
        assert_eq!(inv_events.len(), 2, "expected 2 inversion breakpoints");
        assert!(inv_events[0].q_start <= 3_050 && inv_events[0].q_end >= 2_950);
        assert!(inv_events[1].q_start <= 10_050 && inv_events[1].q_end >= 9_950);

        // Verify 1D track warping reverses the inverted middle block back to reference orientation!
        let cmap = CoordinateMap::from_synteny(0, &syn, &res.fragments, &query, &reference);
        let n_bins = 13usize;
        let bin_size = 1_000u64;
        // Put a peak in query bin 3 (start of inverted B -> maps to end of B in ref: bin 9!).
        let mut q_track = vec![0.0f32; n_bins];
        q_track[3] = 10.0;
        q_track[1] = 7.0;
        let (warped_1d, mask_1d) = cmap.warp_1d_track(&q_track, 0, bin_size, 0, 0, n_bins);
        assert_eq!(mask_1d.iter().filter(|&&m| m == 1).count(), n_bins);
        assert!((warped_1d[1] - 7.0).abs() < 1e-5);
        assert!(
            (warped_1d[9] - 10.0).abs() < 1e-5,
            "inverted query bin 3 should warp to ref bin 9, got {:?}",
            warped_1d
        );

        // Verify 2D contact map warping: contact between query bin 1 and query bin 3 warps to (1, 9).
        let mut q_contact = vec![0.0f32; n_bins * n_bins];
        q_contact[n_bins + 3] = 4.5;
        q_contact[3 * n_bins + 1] = 4.5;
        let (warped_2d, mask_2d, _) =
            cmap.warp_2d_contact_map(&q_contact, n_bins, 0, bin_size, 0, 0, n_bins);
        assert!((warped_2d[n_bins + 9] - 4.5).abs() < 1e-5);
        assert_eq!(mask_2d[n_bins + 9], 1);

        // Reference had contact at (1, 3), alt moved that contact to (1, 9): rupture summary detects
        // both lost contact at (1, 3) and gained neo-contact at (1, 9).
        let mut ref_contact = vec![0.0f32; n_bins * n_bins];
        ref_contact[n_bins + 3] = 4.5;
        ref_contact[3 * n_bins + 1] = 4.5;
        let summary = summarize_contact_rupture(&ref_contact, &warped_2d, &mask_2d, n_bins);
        assert!((summary.lost_contact_mass - 4.5).abs() < 1e-5);
        assert!((summary.gained_contact_mass - 4.5).abs() < 1e-5);
    }

    #[test]
    fn detects_deletion_insertion_interchrom_translocation_and_duplication() {
        let a = pseudo_dna(11, 3_000);
        let del_seg = pseudo_dna(22, 2_000);
        let b = pseudo_dna(33, 3_000);
        let c_chr2 = pseudo_dna(44, 3_000);

        let mut ref_chr1 = Vec::new();
        ref_chr1.extend_from_slice(&a);
        ref_chr1.extend_from_slice(&del_seg);
        ref_chr1.extend_from_slice(&b);

        // Query chr1 deletes `del_seg`, then translocates `c_chr2` from chr2, then duplicates `a`.
        let mut qry = Vec::new();
        qry.extend_from_slice(&a);
        qry.extend_from_slice(&b);
        qry.extend_from_slice(&c_chr2);

        let reference = Genome::from_records(
            "ref",
            [("chr1", ref_chr1.as_slice()), ("chr2", c_chr2.as_slice())],
        );
        let query = Genome::from_records("qry", [("q1", qry.as_slice())]);

        let cfg = CompareConfig {
            min_length: 200,
            min_similarity: 85.0,
            word_length: 16,
            ..CompareConfig::default()
        };
        let res = compare_genomes(&query, &reference, &cfg, None).unwrap();
        let syn = chain_synteny(
            &res.fragments,
            &query,
            &reference,
            &SyntenyConfig {
                max_gap_x: 500,
                max_gap_y: 500,
                max_diag_drift: 500,
                ..SyntenyConfig::default()
            },
        );

        let kinds: Vec<EventKind> = syn.events.iter().map(|e| e.kind).collect();
        assert!(
            kinds.contains(&EventKind::Deletion),
            "expected Deletion event, got {:?}",
            kinds
        );
        assert!(
            kinds.contains(&EventKind::InterChromTranslocation),
            "expected InterChromTranslocation event, got {:?}",
            kinds
        );
    }

    #[test]
    fn classifies_large_monotonic_deletion_and_backward_translocation() {
        // Construct a reference chromosome with A (3 kb) + deleted gap (300 kb) + B (3 kb).
        // Because 300 kb exceeds `max_gap_y` (50 kb) yet stays below `max_collinear_jump` (10 Mb),
        // a monotonic deletion A + B must classify as `EventKind::Deletion`, whereas reordering
        // B + A (negative `delta_t`) must classify as `EventKind::IntraChromTranslocation`.
        let a = pseudo_dna(501, 3_000);
        let gap = pseudo_dna(602, 300_000);
        let b = pseudo_dna(703, 3_000);

        let mut ref_seq = Vec::with_capacity(a.len() + gap.len() + b.len());
        ref_seq.extend_from_slice(&a);
        ref_seq.extend_from_slice(&gap);
        ref_seq.extend_from_slice(&b);

        let mut del_qry = Vec::with_capacity(a.len() + b.len());
        del_qry.extend_from_slice(&a);
        del_qry.extend_from_slice(&b);

        let mut trans_qry = Vec::with_capacity(a.len() + b.len());
        trans_qry.extend_from_slice(&b);
        trans_qry.extend_from_slice(&a);

        let reference = Genome::from_records("ref", [("chr1", ref_seq.as_slice())]);
        let cfg = CompareConfig {
            min_length: 200,
            min_similarity: 85.0,
            word_length: 16,
            ..CompareConfig::default()
        };

        let q_del = Genome::from_records("del", [("q_del", del_qry.as_slice())]);
        let res_del = compare_genomes(&q_del, &reference, &cfg, None).unwrap();
        let syn_del = chain_synteny(
            &res_del.fragments,
            &q_del,
            &reference,
            &SyntenyConfig::default(),
        );
        let del_ev = syn_del
            .events
            .iter()
            .find(|e| e.kind == EventKind::Deletion)
            .unwrap_or_else(|| {
                panic!(
                    "expected large monotonic deletion to be EventKind::Deletion, got {:?}",
                    syn_del.events
                )
            });
        assert!(
            (del_ev.net_indel + 300_000).abs() <= 20,
            "expected net_indel ~ -300,000, got {}",
            del_ev.net_indel
        );

        let q_trans = Genome::from_records("trans", [("q_trans", trans_qry.as_slice())]);
        let res_trans = compare_genomes(&q_trans, &reference, &cfg, None).unwrap();
        let syn_trans = chain_synteny(
            &res_trans.fragments,
            &q_trans,
            &reference,
            &SyntenyConfig::default(),
        );
        assert!(
            syn_trans
                .events
                .iter()
                .any(|e| e.kind == EventKind::IntraChromTranslocation),
            "expected backward block reorder B+A to classify as IntraChromTranslocation, got {:?}",
            syn_trans.events
        );
    }

    #[test]
    fn bug2_classifies_patient_tandem_duplication_and_suppresses_endogenous_repeats() {
        let a = pseudo_dna(1001, 4_000);
        let b = pseudo_dna(2002, 5_000);
        let c = pseudo_dna(3003, 4_000);

        // 1. Patient tandem duplication A + B + B + C vs reference A + B + C:
        let mut ref_seq = Vec::new();
        ref_seq.extend_from_slice(&a);
        ref_seq.extend_from_slice(&b);
        ref_seq.extend_from_slice(&c);

        let mut dup_qry = Vec::new();
        dup_qry.extend_from_slice(&a);
        dup_qry.extend_from_slice(&b);
        dup_qry.extend_from_slice(&b);
        dup_qry.extend_from_slice(&c);

        let g_ref = Genome::from_records("ref", [("chr1", ref_seq.as_slice())]);
        let g_dup = Genome::from_records("dup", [("chr1_dup", dup_qry.as_slice())]);
        let cfg = CompareConfig {
            min_length: 200,
            min_similarity: 85.0,
            word_length: 16,
            scoring: crate::extend::Scoring {
                xdrop: Some(400),
                ..crate::extend::Scoring::default()
            },
            ..CompareConfig::default()
        };
        let res = compare_genomes(&g_dup, &g_ref, &cfg, None).unwrap();
        let syn = chain_synteny(&res.fragments, &g_dup, &g_ref, &SyntenyConfig::default());
        let dup_ev = syn
            .events
            .iter()
            .find(|e| e.kind == EventKind::TandemDuplication)
            .unwrap_or_else(|| {
                panic!(
                    "expected A+B+B+C to emit TandemDuplication, got {:?}",
                    syn.events
                )
            });
        assert!(
            (dup_ev.net_indel - 5_000).abs() <= 20,
            "expected duplicated net_indel ~ +5000, got {}",
            dup_ev.net_indel
        );
        assert!(
            !syn.events
                .iter()
                .any(|e| e.kind == EventKind::IntraChromTranslocation),
            "tandem duplication must not be misclassified as IntraChromTranslocation: {:?}",
            syn.events
        );

        // Verify Sum / Max / Mean aggregation and copy_multiplicity on the duplicated B segment.
        let cmap = CoordinateMap::from_synteny(0, &syn, &res.fragments, &g_dup, &g_ref);
        let bin_size = 1_000u64;
        let q_bins = 18usize;
        let t_bins = 13usize;
        let mut q_track = vec![1.0f32; q_bins];
        q_track[5] = 2.0; // copy 1 of B bin 1 -> ref bin 5
        q_track[10] = 6.0; // copy 2 of B bin 1 -> ref bin 5
        let (w_mean, _, mult) =
            cmap.warp_1d_track_with_agg(&q_track, 0, bin_size, 0, 0, t_bins, WarpAggregation::Mean);
        let (w_sum, _, _) =
            cmap.warp_1d_track_with_agg(&q_track, 0, bin_size, 0, 0, t_bins, WarpAggregation::Sum);
        let (w_max, _, _) =
            cmap.warp_1d_track_with_agg(&q_track, 0, bin_size, 0, 0, t_bins, WarpAggregation::Max);
        assert_eq!(mult[5], 2);
        assert!((w_mean[5] - 4.0).abs() < 1e-5);
        assert!((w_sum[5] - 8.0).abs() < 1e-5);
        assert!((w_max[5] - 6.0).abs() < 1e-5);

        // 2. Identical sequence containing an endogenous 3 kb segmental repeat (R + mid + R):
        //    must emit ZERO false-positive duplication events.
        let r = pseudo_dna(4004, 3_000);
        let mid = pseudo_dna(5005, 6_000);
        let mut endog = Vec::new();
        endog.extend_from_slice(&a);
        endog.extend_from_slice(&r);
        endog.extend_from_slice(&mid);
        endog.extend_from_slice(&r);
        endog.extend_from_slice(&c);
        let g_endog = Genome::from_records("endog", [("chr1_endog", endog.as_slice())]);
        let res_self = compare_genomes(&g_endog, &g_endog, &cfg, None).unwrap();
        let syn_self = chain_synteny(
            &res_self.fragments,
            &g_endog,
            &g_endog,
            &SyntenyConfig::default(),
        );
        assert!(
            syn_self.events.is_empty(),
            "clean self-comparison with endogenous 3 kb repeat must emit 0 events, got {:?}",
            syn_self.events
        );
    }

    #[test]
    fn bug3_multi_window_warper_preserves_translocation_partner_arms_and_trans_contacts() {
        let chr1_arm = pseudo_dna(6006, 6_000);
        let chr2_arm = pseudo_dna(7007, 6_000);

        // Fusion derivative chromosome: chr1_arm + chr2_arm
        let mut der = Vec::with_capacity(12_000);
        der.extend_from_slice(&chr1_arm);
        der.extend_from_slice(&chr2_arm);

        let g_ref = Genome::from_records(
            "ref",
            [("chr1", chr1_arm.as_slice()), ("chr2", chr2_arm.as_slice())],
        );
        let g_der = Genome::from_records("der", [("der1_2", der.as_slice())]);
        let cfg = CompareConfig {
            min_length: 200,
            min_similarity: 85.0,
            word_length: 16,
            scoring: crate::extend::Scoring {
                xdrop: Some(400),
                ..crate::extend::Scoring::default()
            },
            ..CompareConfig::default()
        };
        let res = compare_genomes(&g_der, &g_ref, &cfg, None).unwrap();
        let syn = chain_synteny(&res.fragments, &g_der, &g_ref, &SyntenyConfig::default());
        let cmap = CoordinateMap::from_synteny(0, &syn, &res.fragments, &g_der, &g_ref);

        let bin_size = 1_000u64;
        let q_n = 12usize;
        let windows = [
            TargetWindowSpec {
                seq_y: 0,
                t_win_start: 0,
                t_num_bins: 6,
            },
            TargetWindowSpec {
                seq_y: 1,
                t_win_start: 0,
                t_num_bins: 6,
            },
        ];

        // Put a cis contact on chr1 (1, 3), cis contact on chr2 (8, 10), and trans neo-contact (2, 9).
        let mut q_contact = vec![0.0f32; q_n * q_n];
        q_contact[q_n + 3] = 3.0;
        q_contact[3 * q_n + 1] = 3.0;
        q_contact[8 * q_n + 10] = 5.0;
        q_contact[10 * q_n + 8] = 5.0;
        q_contact[2 * q_n + 9] = 9.5;
        q_contact[9 * q_n + 2] = 9.5;

        let (warped, mask, mult, mapped) = cmap.warp_2d_contact_map_multi(
            &q_contact,
            q_n,
            0,
            bin_size,
            &windows,
            WarpAggregation::Sum,
        );
        assert_eq!(mapped.len(), 12);
        assert!(mapped[..6].iter().all(|m| m.window_idx == 0 && m.strand == '+'));
        assert!(mapped[6..].iter().all(|m| m.window_idx == 1 && m.strand == '+'));

        let total_t = 12usize;
        assert!((warped[total_t + 3] - 3.0).abs() < 1e-5);
        assert!((warped[8 * total_t + 10] - 5.0).abs() < 1e-5);
        // Trans neo-contact between chr1 bin 2 (global 2) and chr2 bin 3 (global 9) MUST survive!
        assert!((warped[2 * total_t + 9] - 9.5).abs() < 1e-5);
        assert_eq!(mask[2 * total_t + 9], 1);
        assert_eq!(mult[2 * total_t + 9], 1);
    }

    #[test]
    fn bug4_stranded_1d_warper_swaps_inverted_strands_and_supports_1bp_roll() {
        let a = pseudo_dna(8008, 4_000);
        let b = pseudo_dna(9009, 4_000);
        let c = pseudo_dna(1010, 4_000);

        let mut ref_seq = Vec::new();
        ref_seq.extend_from_slice(&a);
        ref_seq.extend_from_slice(&b);
        ref_seq.extend_from_slice(&c);

        let mut qry_seq = Vec::new();
        qry_seq.extend_from_slice(&a);
        qry_seq.extend_from_slice(&revcomp(&b));
        qry_seq.extend_from_slice(&c);

        let g_ref = Genome::from_records("ref", [("chr1", ref_seq.as_slice())]);
        let g_qry = Genome::from_records("qry", [("chr1_inv", qry_seq.as_slice())]);
        let cfg = CompareConfig {
            min_length: 200,
            min_similarity: 85.0,
            word_length: 16,
            scoring: crate::extend::Scoring {
                xdrop: Some(400),
                ..crate::extend::Scoring::default()
            },
            ..CompareConfig::default()
        };
        let res = compare_genomes(&g_qry, &g_ref, &cfg, None).unwrap();
        let syn = chain_synteny(&res.fragments, &g_qry, &g_ref, &SyntenyConfig::default());
        let cmap = CoordinateMap::from_synteny(0, &syn, &res.fragments, &g_qry, &g_ref);

        let n_bins = 12usize;
        let bin_size = 1_000u64;
        let mut q_plus = vec![0.0f32; n_bins];
        let mut q_minus = vec![0.0f32; n_bins];
        // Forward flank A: bin 1 keeps + -> + and - -> -
        q_plus[1] = 11.0;
        q_minus[1] = 2.0;
        // Inverted block B: query bin 4 maps to ref bin 7 on '-' strand -> MUST swap + <-> -!
        q_plus[4] = 17.0;
        q_minus[4] = 3.0;
        // Forward flank C: bin 10 keeps + -> + and - -> -
        q_plus[10] = 5.0;
        q_minus[10] = 9.0;

        let (t_plus, t_minus, mask, mult) = cmap.warp_stranded_1d_tracks(
            &q_plus,
            &q_minus,
            0,
            bin_size,
            0,
            0,
            n_bins,
            WarpAggregation::Mean,
            false,
        );
        assert!(mask.iter().all(|&m| m == 1));
        assert!(mult.iter().all(|&c| c == 1));
        // Uninverted flanks preserved
        assert!((t_plus[1] - 11.0).abs() < 1e-5 && (t_minus[1] - 2.0).abs() < 1e-5);
        assert!((t_plus[10] - 5.0).abs() < 1e-5 && (t_minus[10] - 9.0).abs() < 1e-5);
        // Inverted block swapped: q_plus[4]=17 -> t_minus[7], q_minus[4]=3 -> t_plus[7]!
        assert!((t_plus[7] - 3.0).abs() < 1e-5 && (t_minus[7] - 17.0).abs() < 1e-5);

        // 1-bp resolution check with minus_bp_roll=true well inside inverted block B [5_000, 5_020):
        // query pos 5_005 (offset 1_005 inside B) maps on '-' strand to ref pos 7_999 - 1_005 = 6_994;
        // with +1 bp roll -> ref pos 6_995!
        let mp_5005 = cmap.map_point(5_005).expect("interior of B(-) must map");
        assert_eq!(mp_5005.strand, '-');
        assert_eq!(mp_5005.t_pos, 6_994);
        let mut qp1 = vec![0.0f32; 20];
        let qm1 = vec![0.0f32; 20];
        qp1[5] = 42.0;
        let (_, tm_noroll, _, _) = cmap.warp_stranded_1d_tracks(
            &qp1,
            &qm1,
            5_000,
            1,
            0,
            6_980,
            20,
            WarpAggregation::Sum,
            false,
        );
        let (_, tm_roll, _, _) = cmap.warp_stranded_1d_tracks(
            &qp1,
            &qm1,
            5_000,
            1,
            0,
            6_980,
            20,
            WarpAggregation::Sum,
            true,
        );
        // 6_994 - 6_980 = 14 (no roll), 6_995 - 6_980 = 15 (with +1 bp roll)
        assert!((tm_noroll[14] - 42.0).abs() < 1e-5);
        assert!((tm_roll[15] - 42.0).abs() < 1e-5);
    }
}
