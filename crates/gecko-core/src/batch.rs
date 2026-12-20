//! Persistent multi-genome reference indexing, zero-FASTA batch locus querying, per-species
//! synteny decomposition, and fast Evo-AlphaGenome 1D/2D evolutionary co-synteny tensor builders.

use std::collections::HashMap;
use std::path::Path;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::error::{GeckoError, Result};
use crate::formats::frags::Fragment;
use crate::formats::modern::resolve_local_coords;
use crate::minimizer::{MinimizerIndex, compare_minimizer_streaming_with_coverage};
use crate::pipeline::{
    CompareConfig, CompareResult, CompareStats, compare_genomes_with_coverage,
    compare_with_ref_index_with_coverage,
};
use crate::ref_index::RefIndex;
use crate::seq::Genome;
use crate::synteny::{
    CoordinateMap, EventKind, SyntenyBlock, SyntenyConfig, SyntenyResult, chain_synteny,
};

/// Metadata mapping every sequence record `seq_y` inside a concatenated multi-genome [`Genome`]
/// back to its source species/haplotype name and evolutionary weight.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SpeciesRegistry {
    /// Unique species / haplotype names indexed by `species_idx`.
    pub species_names: Vec<String>,
    /// Positive phylogenetic / evolutionary weight per species (default `1.0`).
    pub species_weights: Vec<f32>,
    /// `record_species[seq_y] == species_idx` for each record in `reference.records`.
    pub record_species: Vec<u32>,
}

impl SpeciesRegistry {
    /// Build a registry for a single-species reference genome.
    pub fn single(name: impl Into<String>, num_records: usize) -> Self {
        Self {
            species_names: vec![name.into()],
            species_weights: vec![1.0],
            record_species: vec![0; num_records],
        }
    }

    /// Infer species assignments from record IDs formatted as `"species:chrom"` (falling back to
    /// `default_species` when no `:` prefix is present).
    pub fn from_prefixed_genome(genome: &Genome, weights: Option<&HashMap<String, f32>>) -> Self {
        let mut name_to_idx: HashMap<String, u32> = HashMap::new();
        let mut species_names = Vec::new();
        let mut species_weights = Vec::new();
        let mut record_species = Vec::with_capacity(genome.records.len());

        for rec in &genome.records {
            let sp = match rec.id.split_once(':') {
                Some((prefix, _)) if !prefix.is_empty() => prefix.to_string(),
                _ => genome.name.clone(),
            };
            let idx = if let Some(&existing) = name_to_idx.get(&sp) {
                existing
            } else {
                let id = species_names.len() as u32;
                let w = weights
                    .and_then(|m| m.get(&sp).copied())
                    .unwrap_or(1.0)
                    .max(1e-6);
                name_to_idx.insert(sp.clone(), id);
                species_names.push(sp);
                species_weights.push(w);
                id
            };
            record_species.push(idx);
        }

        Self {
            species_names,
            species_weights,
            record_species,
        }
    }

    /// Number of distinct species/haplotypes registered.
    #[inline]
    pub fn num_species(&self) -> usize {
        self.species_names.len()
    }

    /// Species index for target sequence record `seq_y`.
    #[inline]
    pub fn species_of(&self, seq_y: u64) -> usize {
        self.record_species
            .get(seq_y as usize)
            .copied()
            .unwrap_or(0) as usize
    }

    /// Total sum of species weights across all registered species.
    #[inline]
    pub fn total_weight(&self) -> f64 {
        self.species_weights.iter().map(|&w| w as f64).sum()
    }
}

/// A resolved local-coordinate HSP hit for one query locus against a target species record.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LocusHit {
    pub locus_idx: u32,
    pub species_idx: u32,
    pub species_name: String,
    pub seq_y: u64,
    pub target_id: String,
    pub q_start: u64,
    pub q_end: u64,
    pub t_start: u64,
    pub t_end: u64,
    pub strand: char,
    pub length: u64,
    pub ident: u64,
    pub score: u64,
    pub similarity: f32,
}

/// Output of a zero-FASTA batch query against a persistent [`PreparedReference`].
#[derive(Debug, Clone)]
pub struct BatchQueryResult {
    /// Packed multi-record query `Genome` built in memory for the batch.
    pub query: Genome,
    /// All raw fragments across the batch (usable directly with [`chain_synteny_by_species`]).
    pub fragments: Vec<Fragment>,
    /// Resolved local-coordinate hits partitioned by query locus index `0..num_loci`.
    pub per_locus: Vec<Vec<LocusHit>>,
    /// Aggregate engine statistics across the batch.
    pub stats: CompareStats,
}

#[derive(Debug, Clone)]
enum PreparedIndexKind {
    Ref(RefIndex),
    Minimizer(MinimizerIndex),
    /// Reference exceeded `config.memory_budget`; falls back cleanly to zero-spill slab streaming.
    SlabFallback,
}

/// Persistent single- or multi-genome CPU reference index supporting zero-FASTA batch locus
/// queries without rebuilding k-mer dictionaries or reverse complements between calls.
#[derive(Debug, Clone)]
pub struct PreparedReference {
    pub reference: Genome,
    pub rev_ref: Option<Genome>,
    pub species: SpeciesRegistry,
    pub config: CompareConfig,
    index: PreparedIndexKind,
}

/// Build a concatenated multi-species [`Genome`] and [`SpeciesRegistry`] directly from in-memory
/// `(species_name, chrom_id, sequence_bytes, weight)` tuples with zero disk I/O.
pub fn build_multi_species_genome_from_records<S1, S2, B>(
    name: impl Into<String>,
    entries: impl IntoIterator<Item = (S1, S2, B, f32)>,
) -> Result<(Genome, SpeciesRegistry)>
where
    S1: Into<String>,
    S2: Into<String>,
    B: AsRef<[u8]>,
{
    let mut owned_records: Vec<(String, Vec<u8>)> = Vec::new();
    let mut name_to_idx: HashMap<String, u32> = HashMap::new();
    let mut species_names = Vec::new();
    let mut species_weights = Vec::new();
    let mut record_species = Vec::new();

    for (sp_raw, chrom_raw, seq_raw, weight) in entries {
        let sp = sp_raw.into();
        let chrom = chrom_raw.into();
        let full_id = if chrom.starts_with(&format!("{sp}:")) {
            chrom
        } else {
            format!("{sp}:{chrom}")
        };

        let sp_idx = if let Some(&existing) = name_to_idx.get(&sp) {
            existing
        } else {
            let id = species_names.len() as u32;
            name_to_idx.insert(sp.clone(), id);
            species_names.push(sp);
            species_weights.push(weight.max(1e-6));
            id
        };

        owned_records.push((full_id, seq_raw.as_ref().to_vec()));
        record_species.push(sp_idx);
    }

    if owned_records.is_empty() {
        return Err(GeckoError::InvalidParameter(
            "PreparedReference requires at least one non-empty sequence record".into(),
        ));
    }

    let genome = Genome::from_records(
        name,
        owned_records
            .iter()
            .map(|(id, seq)| (id.as_str(), seq.as_slice())),
    );
    let species = SpeciesRegistry {
        species_names,
        species_weights,
        record_species,
    };
    Ok((genome, species))
}

/// Load multiple FASTA / `.fa.gz` species files in parallel into a single concatenated
/// [`Genome`] and [`SpeciesRegistry`].
pub fn load_multi_species_genome_from_fastas<P: AsRef<Path> + Sync>(
    name: impl Into<String>,
    files: &[(String, P, f32)],
) -> Result<(Genome, SpeciesRegistry)> {
    if files.is_empty() {
        return Err(GeckoError::InvalidParameter(
            "from_species_fastas requires at least one species file".into(),
        ));
    }

    let loaded: Result<Vec<(String, f32, Genome)>> = files
        .par_iter()
        .map(|(sp, path, w)| {
            let g = Genome::from_fasta_path(path)?;
            Ok((sp.clone(), *w, g))
        })
        .collect();
    let loaded = loaded?;

    let mut owned_records: Vec<(String, Vec<u8>)> = Vec::new();
    let mut species_names = Vec::with_capacity(loaded.len());
    let mut species_weights = Vec::with_capacity(loaded.len());
    let mut record_species = Vec::new();

    for (sp_idx, (sp, weight, g)) in loaded.into_iter().enumerate() {
        species_names.push(sp.clone());
        species_weights.push(weight.max(1e-6));
        for (ri, rec) in g.records.iter().enumerate() {
            let seq_bytes = g.slice_bases(ri, rec.start_no_sep, rec.len);
            let id = format!("{sp}:{}", rec.id);
            owned_records.push((id, seq_bytes));
            record_species.push(sp_idx as u32);
        }
    }

    let genome = Genome::from_records(
        name,
        owned_records
            .iter()
            .map(|(id, seq)| (id.as_str(), seq.as_slice())),
    );
    let species = SpeciesRegistry {
        species_names,
        species_weights,
        record_species,
    };
    Ok((genome, species))
}

impl PreparedReference {
    /// Build a persistent reference index from an existing [`Genome`] and [`SpeciesRegistry`].
    pub fn build(
        reference: Genome,
        species: SpeciesRegistry,
        mut config: CompareConfig,
    ) -> Result<Self> {
        config.validate()?;
        config.collect_coverage = false;

        let forward_only = !config.compare_reverse
            && config.freq_limit.saturating_mul(2) <= config.max_rep.max(1) as u64;

        let (index, rev_ref) = if config.use_minimizer_seeding(None) {
            if MinimizerIndex::fits_in_budget_with_mask(
                &reference,
                config.word_length,
                config.soft_mask,
                config.compare_reverse,
                config.memory_budget,
            ) {
                let min_idx = MinimizerIndex::build(
                    &reference,
                    config.word_length,
                    config.freq_limit,
                    config.soft_mask,
                    forward_only,
                )?;
                let rev = config
                    .compare_reverse
                    .then(|| reference.reverse_complement());
                (PreparedIndexKind::Minimizer(min_idx), rev)
            } else {
                (PreparedIndexKind::SlabFallback, None)
            }
        } else {
            let spaced_mask = config.spaced_mask_2bit();
            if RefIndex::fits_in_budget_with_mask(
                &reference,
                config.word_length,
                spaced_mask,
                config.soft_mask,
                config.compare_reverse,
                config.memory_budget,
            ) {
                let ref_idx = RefIndex::build_with_mask_and_strand(
                    &reference,
                    config.word_length,
                    spaced_mask,
                    config.freq_limit,
                    config.soft_mask,
                    forward_only,
                )?;
                let rev = config
                    .compare_reverse
                    .then(|| reference.reverse_complement());
                (PreparedIndexKind::Ref(ref_idx), rev)
            } else {
                (PreparedIndexKind::SlabFallback, None)
            }
        };

        Ok(Self {
            reference,
            rev_ref,
            species,
            config,
            index,
        })
    }

    /// Build a persistent multi-species reference directly from in-memory
    /// `(species_name, chrom_id, sequence_bytes, weight)` tuples with zero disk I/O.
    pub fn from_species_records<S1, S2, B>(
        name: impl Into<String>,
        entries: impl IntoIterator<Item = (S1, S2, B, f32)>,
        config: CompareConfig,
    ) -> Result<Self>
    where
        S1: Into<String>,
        S2: Into<String>,
        B: AsRef<[u8]>,
    {
        let (genome, species) = build_multi_species_genome_from_records(name, entries)?;
        Self::build(genome, species, config)
    }

    /// Load multiple FASTA / `.fa.gz` species files in parallel into a single concatenated
    /// persistent reference index.
    pub fn from_species_fastas<P: AsRef<Path> + Sync>(
        name: impl Into<String>,
        files: &[(String, P, f32)],
        config: CompareConfig,
    ) -> Result<Self> {
        let (genome, species) = load_multi_species_genome_from_fastas(name, files)?;
        Self::build(genome, species, config)
    }

    /// Return a human-readable description of the resident index strategy.
    pub fn index_kind_name(&self) -> &'static str {
        match self.index {
            PreparedIndexKind::Ref(_) => "ref_index",
            PreparedIndexKind::Minimizer(_) => "minimizer",
            PreparedIndexKind::SlabFallback => "slab_fallback",
        }
    }

    /// Query a single pre-built [`Genome`] against this persistent reference without rebuilding
    /// the index.
    pub fn query_genome(
        &self,
        query: &Genome,
        config_override: Option<&CompareConfig>,
    ) -> Result<CompareResult> {
        let cfg = config_override.unwrap_or(&self.config);
        match &self.index {
            PreparedIndexKind::Ref(ref_idx) => compare_with_ref_index_with_coverage(
                query,
                &self.reference,
                ref_idx,
                self.rev_ref.as_ref(),
                cfg,
                false,
            ),
            PreparedIndexKind::Minimizer(min_idx) => compare_minimizer_streaming_with_coverage(
                query,
                &self.reference,
                min_idx,
                self.rev_ref.as_ref(),
                cfg,
                false,
            ),
            PreparedIndexKind::SlabFallback => {
                compare_genomes_with_coverage(query, &self.reference, cfg, None, false)
            }
        }
    }

    /// Query a batch of in-memory DNA windows `(locus_id, ascii_dna_bytes)` against this
    /// persistent reference in a single zero-FASTA engine pass.
    pub fn query_loci_batch<S, B>(&self, loci: &[(S, B)]) -> Result<BatchQueryResult>
    where
        S: AsRef<str>,
        B: AsRef<[u8]>,
    {
        self.query_loci_batch_with_thresholds(loci, None, None)
    }

    /// Query a batch of in-memory DNA windows with optional per-call `min_length` / `min_similarity`
    /// threshold overrides (reusing the same resident reference index).
    pub fn query_loci_batch_with_thresholds<S, B>(
        &self,
        loci: &[(S, B)],
        min_length: Option<u64>,
        min_similarity: Option<f32>,
    ) -> Result<BatchQueryResult>
    where
        S: AsRef<str>,
        B: AsRef<[u8]>,
    {
        if loci.is_empty() {
            return Ok(BatchQueryResult {
                query: Genome::from_records("empty", std::iter::empty::<(&str, &[u8])>()),
                fragments: Vec::new(),
                per_locus: Vec::new(),
                stats: CompareStats::default(),
            });
        }

        let query = Genome::from_records(
            "locus_batch",
            loci.iter().map(|(id, seq)| (id.as_ref(), seq.as_ref())),
        );
        let mut cfg = self.config.clone();
        if let Some(l) = min_length {
            cfg.min_length = l;
        }
        if let Some(s) = min_similarity {
            cfg.min_similarity = s;
        }
        cfg.collect_coverage = false;

        let res = self.query_genome(&query, Some(&cfg))?;
        Ok(partition_batch_result(
            query,
            res,
            &self.reference,
            &self.species,
            loci.len(),
        ))
    }
}

/// Partition raw [`CompareResult`] fragments from a multi-locus query [`Genome`] into per-locus
/// [`LocusHit`] lists tagged with species identity. Also reusable by CUDA/WGPU batch callers!
pub fn partition_batch_result(
    query: Genome,
    res: CompareResult,
    reference: &Genome,
    species: &SpeciesRegistry,
    num_loci: usize,
) -> BatchQueryResult {
    let mut per_locus: Vec<Vec<LocusHit>> = vec![Vec::new(); num_loci];

    for frag in &res.fragments {
        let li = frag.seq_x as usize;
        if li >= num_loci || (frag.seq_y as usize) >= reference.records.len() {
            continue;
        }
        let lc = resolve_local_coords(frag, &query, reference);
        let sp_idx = species.species_of(frag.seq_y);
        let sp_name = species
            .species_names
            .get(sp_idx)
            .cloned()
            .unwrap_or_else(|| reference.name.clone());
        per_locus[li].push(LocusHit {
            locus_idx: li as u32,
            species_idx: sp_idx as u32,
            species_name: sp_name,
            seq_y: frag.seq_y,
            target_id: lc.target_id.to_string(),
            q_start: lc.query_start,
            q_end: lc.query_end,
            t_start: lc.target_start,
            t_end: lc.target_end,
            strand: lc.strand,
            length: frag.length,
            ident: frag.ident,
            score: frag.score,
            similarity: frag.similarity,
        });
    }

    BatchQueryResult {
        query,
        fragments: res.fragments,
        per_locus,
        stats: res.stats,
    }
}

// ============================================================================
// Per-Species Synteny Decomposition & Evo-AlphaGenome Co-Synteny Tensors
// ============================================================================

/// Per-species chained synteny result for a query genome/locus.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SpeciesSynteny {
    pub species_idx: u32,
    pub species_name: String,
    pub species_weight: f32,
    pub synteny: SyntenyResult,
}

/// Independently chain fragments per target species so each species receives its own primary
/// orthologous synteny tiling and breakpoint calls (preventing cross-species hits from being
/// misclassified as duplications of one another).
pub fn chain_synteny_by_species(
    fragments: &[Fragment],
    query: &Genome,
    reference: &Genome,
    species: &SpeciesRegistry,
    config: &SyntenyConfig,
) -> Vec<SpeciesSynteny> {
    let n_sp = species.num_species();
    let mut frags_by_sp: Vec<Vec<Fragment>> = vec![Vec::new(); n_sp];
    for f in fragments {
        let sp = species.species_of(f.seq_y);
        if sp < n_sp {
            frags_by_sp[sp].push(f.clone());
        }
    }

    (0..n_sp)
        .into_par_iter()
        .map(|sp| {
            let syn = chain_synteny(&frags_by_sp[sp], query, reference, config);
            SpeciesSynteny {
                species_idx: sp as u32,
                species_name: species.species_names[sp].clone(),
                species_weight: species.species_weights[sp],
                synteny: syn,
            }
        })
        .collect()
}

/// Configuration for building Evo-AlphaGenome 1D/2D evolutionary co-synteny tensors over a
/// genomic locus (e.g., 1 Mb at `bin_size = 2048` bp → `512 × 512`, matching AlphaGenome
/// `CONTACT_MAPS` resolution).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CoSyntenyConfig {
    /// Bin width in base pairs (e.g. `2048` for AlphaGenome 3D contact resolution, or `128`).
    pub bin_size: u64,
    /// Maximum target genomic distance (bp) for two bins on the same chromosome and strand to
    /// count as `same_chrom_linked` even if split across adjacent synteny blocks.
    pub max_link_dist: u64,
    /// Half-width in bins for computing the diamond-window co-synteny insulation score
    /// (default `12`, i.e. ~24.5 kb per side at 2,048 bp bins).
    pub insulation_window_bins: usize,
    /// Chaining configuration applied independently to each target species.
    pub synteny: SyntenyConfig,
}

impl Default for CoSyntenyConfig {
    fn default() -> Self {
        Self {
            bin_size: 2_048,
            max_link_dist: 2_000_000,
            insulation_window_bins: 12,
            synteny: SyntenyConfig {
                max_gap_x: 150_000,
                max_gap_y: 250_000,
                max_diag_drift: 150_000,
                min_chain_score: 120,
                min_chain_bases: 45,
                min_split_bases: 1_500,
                min_chain_frags: 1,
                ..SyntenyConfig::default()
            },
        }
    }
}

/// 1D and 2D evolutionary co-synteny tensors over a single query locus, ready to stack directly
/// with AlphaGenome 1D tracks and 2D `CONTACT_MAPS` / pairwise transformer representations.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CoSyntenyTensors {
    pub query_id: String,
    pub query_len: u64,
    pub bin_size: u64,
    pub n_bins: usize,
    pub num_species: usize,

    // --- 1D Evolutionary Tracks (length = n_bins) ---
    /// Fraction of species with an actual ungapped HSP overlapping bin `b` (`0..=1`).
    pub direct_conservation: Vec<f32>,
    /// Phylogenetic-weight-normalized direct HSP conservation (`0..=1`).
    pub phylo_conservation: Vec<f32>,
    /// Mean HSP % identity across aligned species in bin `b` (`0..=100`).
    pub mean_identity: Vec<f32>,
    /// Mean HSP multiplicity per aligned species in bin `b` (paralogy / segmental dup signal).
    pub copy_number: Vec<f32>,
    /// Fraction of species with a primary Conserved Synteny Block spanning bin `b` (`0..=1`).
    pub synteny_coverage: Vec<f32>,
    /// Fraction of species with a rearrangement breakpoint falling inside bin `b` (`0..=1`).
    pub breakpoint_density: Vec<f32>,
    /// Mean `log10(primary_block_q_span)` across species covering bin `b` (GRB intactness track).
    pub mean_block_span_log10: Vec<f32>,
    /// Diamond-window insulation score computed on `co_synteny` (low valleys = evolutionary
    /// TAD/GRB boundaries).
    pub insulation_score: Vec<f32>,

    // --- 2D Pairwise Tensors (row-major flat length = n_bins * n_bins) ---
    /// Phylo-weighted fraction of species where bins `(i, j)` lie inside the **same unbroken
    /// primary Conserved Synteny Block** (`0..=1`).
    pub co_synteny: Vec<f32>,
    /// Phylo-weighted fraction of species where `(i, j)` map to the same chromosome, same strand,
    /// preserved linear order, and within `max_link_dist` (`0..=1`).
    pub same_chrom_linked: Vec<f32>,
    /// Phylo-weighted fraction of species (among those mapping both `i` and `j`) where a real
    /// rearrangement (different chromosome, inversion, or order jump) separates `i` from `j`.
    pub breakpoint_separation: Vec<f32>,
    /// Phylo-weighted `exp(-|ln((d_species + bin_size)/(d_query + bin_size))|)` over species
    /// mapping both `i` and `j` onto the same chromosome (`0..=1`).
    pub distance_stability: Vec<f32>,
    /// Phylo-weighted fraction of aligned species preserving relative strand & order of `(i, j)`.
    pub orientation_conserved: Vec<f32>,
    /// Number of species in which both bin `i` and bin `j` map to primary synteny blocks.
    pub pair_species_support: Vec<u16>,
}

#[derive(Debug, Clone, Copy)]
struct SpeciesBinState {
    mapped: bool,
    block_id: u32,
    seq_y: u64,
    t_pos: u64,
    strand: char,
}

impl Default for SpeciesBinState {
    fn default() -> Self {
        Self {
            mapped: false,
            block_id: 0,
            seq_y: 0,
            t_pos: 0,
            strand: '+',
        }
    }
}

/// Compute full 1D and 2D Evo-AlphaGenome evolutionary co-synteny tensors for query sequence
/// `seq_x` across all target species registered in `species`.
pub fn compute_co_synteny_tensors(
    seq_x: u64,
    fragments: &[Fragment],
    query: &Genome,
    reference: &Genome,
    species: &SpeciesRegistry,
    config: &CoSyntenyConfig,
) -> Result<CoSyntenyTensors> {
    let q_rec = query.records.get(seq_x as usize).ok_or_else(|| {
        GeckoError::InvalidParameter(format!(
            "seq_x {seq_x} out of range ({} records)",
            query.records.len()
        ))
    })?;
    if config.bin_size == 0 {
        return Err(GeckoError::InvalidParameter("bin_size must be >= 1".into()));
    }

    let query_len = q_rec.len;
    let bin_size = config.bin_size;
    let n_bins = (query_len.div_ceil(bin_size)) as usize;
    let n_sp = species.num_species();
    let total_weight = species.total_weight().max(1e-9);

    // Filter fragments belonging to `seq_x` and partition by target species.
    let mut frags_by_sp: Vec<Vec<Fragment>> = vec![Vec::new(); n_sp];
    for f in fragments {
        if f.seq_x != seq_x {
            continue;
        }
        let sp = species.species_of(f.seq_y);
        if sp < n_sp {
            frags_by_sp[sp].push(f.clone());
        }
    }

    // 1D accumulators.
    let mut direct_sp_cnt = vec![0u32; n_bins];
    let mut phylo_direct_sum = vec![0.0f64; n_bins];
    let mut ident_sum = vec![0.0f64; n_bins];
    let mut ident_cnt = vec![0u32; n_bins];
    let mut copy_sum = vec![0.0f64; n_bins];
    let mut synteny_sp_cnt = vec![0u32; n_bins];
    let mut bp_sp_cnt = vec![0u32; n_bins];
    let mut block_span_log_sum = vec![0.0f64; n_bins];
    let mut block_span_cnt = vec![0u32; n_bins];

    // Per-species primary bin states for fast 2D accumulation.
    let mut sp_states: Vec<Vec<SpeciesBinState>> = Vec::with_capacity(n_sp);

    // Chain each species in parallel.
    let chained_per_sp: Vec<SyntenyResult> = (0..n_sp)
        .into_par_iter()
        .map(|sp| chain_synteny(&frags_by_sp[sp], query, reference, &config.synteny))
        .collect();

    for sp in 0..n_sp {
        let sp_w = species.species_weights[sp] as f64;
        let sp_frags = &frags_by_sp[sp];
        let syn = &chained_per_sp[sp];

        // Direct HSP coverage, identity, and copy number for species `sp`.
        let mut hsp_hits_bin = vec![0u32; n_bins];
        let mut hsp_ident_sum = vec![0.0f64; n_bins];
        for f in sp_frags {
            if (f.seq_y as usize) >= reference.records.len() {
                continue;
            }
            let lc = resolve_local_coords(f, query, reference);
            if lc.query_end <= lc.query_start {
                continue;
            }
            let b0 = (lc.query_start / bin_size) as usize;
            let b1 = ((lc.query_end - 1) / bin_size).min(n_bins.saturating_sub(1) as u64) as usize;
            let pct_id = f.pct_identity();
            for b in b0..=b1 {
                hsp_hits_bin[b] += 1;
                hsp_ident_sum[b] += pct_id;
            }
        }
        for b in 0..n_bins {
            if hsp_hits_bin[b] > 0 {
                direct_sp_cnt[b] += 1;
                phylo_direct_sum[b] += sp_w;
                ident_sum[b] += hsp_ident_sum[b] / hsp_hits_bin[b] as f64;
                ident_cnt[b] += 1;
                copy_sum[b] += hsp_hits_bin[b] as f64;
            }
        }

        // Map block_id -> block span for fast lookup.
        let mut blk_span: HashMap<u32, u64> = HashMap::new();
        for blk in &syn.blocks {
            if blk.is_primary && blk.seq_x == seq_x {
                blk_span.insert(blk.id, blk.q_span().max(1));
            }
        }

        // Breakpoint density for real rearrangements (inversions, translocations, large gaps).
        let mut bp_hit = vec![false; n_bins];
        for ev in &syn.events {
            if ev.seq_x != seq_x {
                continue;
            }
            let is_rearrangement = matches!(
                ev.kind,
                EventKind::Inversion
                    | EventKind::IntraChromTranslocation
                    | EventKind::InterChromTranslocation
                    | EventKind::Deletion
                    | EventKind::Insertion
            );
            if !is_rearrangement {
                continue;
            }
            let b0 = (ev.q_start / bin_size).min(n_bins.saturating_sub(1) as u64) as usize;
            let b1 = (ev.q_end.saturating_sub(1) / bin_size).min(n_bins.saturating_sub(1) as u64)
                as usize;
            if b1.saturating_sub(b0) <= 4 {
                for slot in &mut bp_hit[b0..=b1] {
                    *slot = true;
                }
            } else {
                // Mark exact left & right breakpoint edges rather than smearing across a huge gap.
                bp_hit[b0] = true;
                bp_hit[b1] = true;
            }
        }
        for b in 0..n_bins {
            if bp_hit[b] {
                bp_sp_cnt[b] += 1;
            }
        }

        // Project every bin center through the primary-block CoordinateMap of species `sp`.
        let cmap = CoordinateMap::from_synteny(seq_x, syn, sp_frags, query, reference);
        let half = bin_size / 2;
        let mut states = vec![SpeciesBinState::default(); n_bins];
        for (b, st) in states.iter_mut().enumerate() {
            let q_center = ((b as u64) * bin_size + half).min(query_len.saturating_sub(1));
            if let Some(mp) = cmap.map_point(q_center) {
                st.mapped = true;
                st.block_id = mp.block_id;
                st.seq_y = mp.seq_y;
                st.t_pos = mp.t_pos;
                st.strand = mp.strand;
                synteny_sp_cnt[b] += 1;
                if let Some(&span) = blk_span.get(&mp.block_id) {
                    block_span_log_sum[b] += (span as f64).log10();
                    block_span_cnt[b] += 1;
                }
            }
        }
        sp_states.push(states);
    }

    // 2D pairwise accumulators (parallelized over rows `i` for multi-core speed on 512x512+).
    let total_cells = n_bins * n_bins;
    let mut co_synteny = vec![0.0f32; total_cells];
    let mut same_chrom_linked = vec![0.0f32; total_cells];
    let mut breakpoint_separation = vec![0.0f32; total_cells];
    let mut distance_stability = vec![0.0f32; total_cells];
    let mut orientation_conserved = vec![0.0f32; total_cells];
    let mut pair_species_support = vec![0u16; total_cells];

    #[derive(Clone, Copy)]
    struct PairCell {
        cs: f32,
        lk: f32,
        bp_sep: f32,
        d_stab: f32,
        ori: f32,
        sup: u16,
    }

    let row_results: Vec<(usize, Vec<PairCell>)> = (0..n_bins)
        .into_par_iter()
        .map(|i| {
            let mut row_vals = Vec::with_capacity(n_bins - i);
            let q_i = (i as u64) * bin_size;
            let bin_f = bin_size as f64;

            for j in i..n_bins {
                if i == j {
                    let mut mapped_w = 0.0f64;
                    let mut sup = 0u16;
                    for sp in 0..n_sp {
                        if sp_states[sp][i].mapped {
                            mapped_w += species.species_weights[sp] as f64;
                            sup = sup.saturating_add(1);
                        }
                    }
                    let frac = (mapped_w / total_weight) as f32;
                    row_vals.push(PairCell {
                        cs: frac,
                        lk: frac,
                        bp_sep: 0.0,
                        d_stab: if sup > 0 { 1.0 } else { 0.0 },
                        ori: if sup > 0 { 1.0 } else { 0.0 },
                        sup,
                    });
                    continue;
                }

                let dq = ((j as u64) * bin_size - q_i) as f64;
                let mut same_blk_w = 0.0f64;
                let mut linked_w = 0.0f64;
                let mut sep_w = 0.0f64;
                let mut both_w = 0.0f64;
                let mut same_chr_w = 0.0f64;
                let mut dist_stab_sum = 0.0f64;
                let mut orient_w = 0.0f64;
                let mut sup = 0u16;

                for sp in 0..n_sp {
                    let si = sp_states[sp][i];
                    let sj = sp_states[sp][j];
                    if !(si.mapped && sj.mapped) {
                        continue;
                    }
                    let w = species.species_weights[sp] as f64;
                    both_w += w;
                    sup = sup.saturating_add(1);

                    if si.block_id == sj.block_id {
                        same_blk_w += w;
                        linked_w += w;
                        same_chr_w += w;
                        orient_w += w;
                        let dt = si.t_pos.abs_diff(sj.t_pos) as f64;
                        let ratio = (dt + bin_f) / (dq + bin_f);
                        dist_stab_sum += w * (-ratio.ln().abs()).exp();
                    } else if si.seq_y != sj.seq_y {
                        // Different chromosome in species `sp`: hard inter-chromosomal break!
                        sep_w += w;
                    } else {
                        same_chr_w += w;
                        let dt = si.t_pos.abs_diff(sj.t_pos);
                        let dt_f = dt as f64;
                        let ratio = (dt_f + bin_f) / (dq + bin_f);
                        dist_stab_sum += w * (-ratio.ln().abs()).exp();

                        let order_ok = si.strand == sj.strand
                            && ((si.strand == '+' && sj.t_pos >= si.t_pos)
                                || (si.strand == '-' && sj.t_pos <= si.t_pos));
                        if order_ok {
                            orient_w += w;
                        }

                        if order_ok && dt <= config.max_link_dist {
                            linked_w += w;
                        } else {
                            // Inversion, order reversal, or distant intra-chromosomal relocation.
                            sep_w += w;
                        }
                    }
                }

                let cs = (same_blk_w / total_weight) as f32;
                let lk = (linked_w / total_weight) as f32;
                let bp_sep = if both_w > 0.0 {
                    (sep_w / both_w) as f32
                } else {
                    0.0
                };
                let d_stab = if same_chr_w > 0.0 {
                    (dist_stab_sum / same_chr_w) as f32
                } else {
                    0.0
                };
                let ori = if both_w > 0.0 {
                    (orient_w / both_w) as f32
                } else {
                    0.0
                };
                row_vals.push(PairCell {
                    cs,
                    lk,
                    bp_sep,
                    d_stab,
                    ori,
                    sup,
                });
            }
            (i, row_vals)
        })
        .collect();

    for (i, row_vals) in row_results {
        for (offset, cell) in row_vals.into_iter().enumerate() {
            let j = i + offset;
            let ij = i * n_bins + j;
            let ji = j * n_bins + i;
            co_synteny[ij] = cell.cs;
            co_synteny[ji] = cell.cs;
            same_chrom_linked[ij] = cell.lk;
            same_chrom_linked[ji] = cell.lk;
            breakpoint_separation[ij] = cell.bp_sep;
            breakpoint_separation[ji] = cell.bp_sep;
            distance_stability[ij] = cell.d_stab;
            distance_stability[ji] = cell.d_stab;
            orientation_conserved[ij] = cell.ori;
            orientation_conserved[ji] = cell.ori;
            pair_species_support[ij] = cell.sup;
            pair_species_support[ji] = cell.sup;
        }
    }

    // Compute diamond-window insulation score on `co_synteny` (exact analog of Hi-C insulation).
    let insulation_score =
        compute_diamond_insulation(&co_synteny, n_bins, config.insulation_window_bins);

    let inv_sp = if n_sp > 0 { 1.0 / n_sp as f32 } else { 0.0 };
    let direct_conservation: Vec<f32> = direct_sp_cnt.iter().map(|&c| c as f32 * inv_sp).collect();
    let phylo_conservation: Vec<f32> = phylo_direct_sum
        .iter()
        .map(|&s| (s / total_weight) as f32)
        .collect();
    let mean_identity: Vec<f32> = ident_sum
        .iter()
        .zip(&ident_cnt)
        .map(|(&s, &c)| if c > 0 { (s / c as f64) as f32 } else { 0.0 })
        .collect();
    let copy_number: Vec<f32> = copy_sum
        .iter()
        .zip(&direct_sp_cnt)
        .map(|(&s, &c)| if c > 0 { (s / c as f64) as f32 } else { 0.0 })
        .collect();
    let synteny_coverage: Vec<f32> = synteny_sp_cnt.iter().map(|&c| c as f32 * inv_sp).collect();
    let breakpoint_density: Vec<f32> = bp_sp_cnt.iter().map(|&c| c as f32 * inv_sp).collect();
    let mean_block_span_log10: Vec<f32> = block_span_log_sum
        .iter()
        .zip(&block_span_cnt)
        .map(|(&s, &c)| if c > 0 { (s / c as f64) as f32 } else { 0.0 })
        .collect();

    Ok(CoSyntenyTensors {
        query_id: q_rec.id.clone(),
        query_len,
        bin_size,
        n_bins,
        num_species: n_sp,
        direct_conservation,
        phylo_conservation,
        mean_identity,
        copy_number,
        synteny_coverage,
        breakpoint_density,
        mean_block_span_log10,
        insulation_score,
        co_synteny,
        same_chrom_linked,
        breakpoint_separation,
        distance_stability,
        orientation_conserved,
        pair_species_support,
    })
}

/// Diamond-window insulation score along the main diagonal of an `n x n` symmetric matrix.
/// For bin `b`, averages cross-boundary entries `matrix[i, j]` with `i in [b-w, b)` and
/// `j in [b, b+w)`. Low insulation valleys pinpoint evolutionary TAD / GRB boundaries!
pub fn compute_diamond_insulation(matrix: &[f32], n: usize, half_win: usize) -> Vec<f32> {
    if n == 0 {
        return Vec::new();
    }
    let w = half_win.max(1);
    let mut out = vec![0.0f32; n];
    for (b, slot) in out.iter_mut().enumerate() {
        let i0 = b.saturating_sub(w);
        let i1 = b;
        let j0 = b;
        let j1 = (b + w).min(n);
        if i0 >= i1 || j0 >= j1 {
            *slot = matrix[b * n + b];
            continue;
        }
        let mut sum = 0.0f64;
        let mut cnt = 0u64;
        for i in i0..i1 {
            let row = i * n;
            for j in j0..j1 {
                sum += matrix[row + j] as f64;
                cnt += 1;
            }
        }
        *slot = if cnt > 0 {
            (sum / cnt as f64) as f32
        } else {
            0.0
        };
    }
    out
}

/// Helper summarizing per-species synteny blocks for a given query sequence.
pub fn summarize_species_blocks(
    by_species: &[SpeciesSynteny],
    seq_x: u64,
) -> Vec<(String, usize, usize)> {
    by_species
        .iter()
        .map(|s| {
            let prim = s
                .synteny
                .blocks
                .iter()
                .filter(|b| b.seq_x == seq_x && b.is_primary)
                .count();
            let evs = s.synteny.events.iter().filter(|e| e.seq_x == seq_x).count();
            (s.species_name.clone(), prim, evs)
        })
        .collect()
}

/// Inspect the primary synteny blocks of a single species for `seq_x`.
pub fn primary_blocks_for_locus(sp: &SpeciesSynteny, seq_x: u64) -> Vec<&SyntenyBlock> {
    sp.synteny
        .blocks
        .iter()
        .filter(|b| b.seq_x == seq_x && b.is_primary)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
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
    fn batch_query_and_co_synteny_distinguish_intact_grb_from_broken_boundary() {
        // Query locus (20 kb): Left TAD/GRB = [0..10kb) (A + B), Right TAD = [10kb..20kb) (C + D).
        let a = pseudo_dna(1001, 5_000);
        let b = pseudo_dna(2002, 5_000);
        let c = pseudo_dna(3003, 5_000);
        let d = pseudo_dna(4004, 5_000);

        let mut human = Vec::with_capacity(20_000);
        human.extend_from_slice(&a);
        human.extend_from_slice(&b);
        human.extend_from_slice(&c);
        human.extend_from_slice(&d);

        // Species 1 (Chimp): completely intact A + B + C + D on chr1.
        let sp1_chr1 = human.clone();

        // Species 2 (Mouse): Left GRB (A + B) intact on chr1, Right TAD (C + D) translocated to chr2!
        let mut sp2_chr1 = Vec::new();
        sp2_chr1.extend_from_slice(&a);
        sp2_chr1.extend_from_slice(&b);
        let mut sp2_chr2 = Vec::new();
        sp2_chr2.extend_from_slice(&c);
        sp2_chr2.extend_from_slice(&d);

        // Species 3 (Dog): Left GRB (A + B) intact on chr1, Right TAD (C + D) inverted on chr1!
        let mut sp3_chr1 = Vec::new();
        sp3_chr1.extend_from_slice(&a);
        sp3_chr1.extend_from_slice(&b);
        let mut cd = Vec::new();
        cd.extend_from_slice(&c);
        cd.extend_from_slice(&d);
        sp3_chr1.extend_from_slice(&revcomp(&cd));

        let cfg = CompareConfig {
            min_length: 200,
            min_similarity: 80.0,
            word_length: 16,
            ..CompareConfig::default()
        };

        let prep = PreparedReference::from_species_records(
            "multi_mammal",
            [
                ("chimp", "chr1", sp1_chr1.as_slice(), 0.2f32),
                ("mouse", "chr1", sp2_chr1.as_slice(), 1.0f32),
                ("mouse", "chr2", sp2_chr2.as_slice(), 1.0f32),
                ("dog", "chr1", sp3_chr1.as_slice(), 1.0f32),
            ],
            cfg,
        )
        .unwrap();

        let batch = prep
            .query_loci_batch(&[
                ("locus_grb", human.as_slice()),
                ("locus_a_only", a.as_slice()),
            ])
            .unwrap();
        assert_eq!(batch.per_locus.len(), 2);
        assert!(!batch.per_locus[0].is_empty());
        assert!(!batch.per_locus[1].is_empty());

        let co_cfg = CoSyntenyConfig {
            bin_size: 2_000,
            max_link_dist: 100_000,
            insulation_window_bins: 2,
            ..CoSyntenyConfig::default()
        };
        let tensors = compute_co_synteny_tensors(
            0,
            &batch.fragments,
            &batch.query,
            &prep.reference,
            &prep.species,
            &co_cfg,
        )
        .unwrap();

        assert_eq!(tensors.n_bins, 10);
        // Intra-GRB pair (bin 1 inside A, bin 3 inside B): intact in ALL 3 species -> co_synteny == 1.0!
        let intra_grb = tensors.co_synteny[10 + 3];
        let intra_bp_sep = tensors.breakpoint_separation[10 + 3];
        assert!(
            (intra_grb - 1.0).abs() < 1e-4,
            "expected intra-GRB co_synteny ~ 1.0, got {intra_grb}"
        );
        assert!(
            intra_bp_sep < 1e-4,
            "expected intra-GRB breakpoint_separation ~ 0.0, got {intra_bp_sep}"
        );

        // Cross-boundary pair (bin 3 inside B, bin 6 inside C): broken in mouse (translocation)
        // AND dog (inversion), intact only in chimp (weight 0.2 / 2.2 = 0.0909)!
        let cross_grb = tensors.co_synteny[3 * 10 + 6];
        let cross_bp_sep = tensors.breakpoint_separation[3 * 10 + 6];
        assert!(
            cross_grb < 0.15,
            "expected cross-boundary co_synteny < 0.15, got {cross_grb}"
        );
        assert!(
            cross_bp_sep > 0.85,
            "expected cross-boundary breakpoint_separation > 0.85, got {cross_bp_sep}"
        );

        // Diamond insulation valley at bin 5 (exact boundary between left & right TAD) must be
        // strictly lower than interior bins 2 and 7!
        assert!(
            tensors.insulation_score[5] < tensors.insulation_score[2]
                && tensors.insulation_score[5] < tensors.insulation_score[7],
            "insulation valley expected at bin 5, got {:?}",
            tensors.insulation_score
        );
    }
}
