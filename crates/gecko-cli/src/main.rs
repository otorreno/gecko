mod backend;

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{Context, Result, bail};
use backend::{BackendArg, SelectedBackend};
use clap::{Parser, Subcommand, ValueEnum};
use gecko_core::formats::align::{write_alignments_path, write_borders_path};
use gecko_core::formats::csv::{
    ComparisonMetadata, read_csv_path, write_csv_path, write_inf_path, write_mat_path,
};
use gecko_core::formats::frags::{FragsFile, read_frags_path, write_frags_path};
use gecko_core::formats::modern::{
    write_bedpe_path, write_blast_tabular_path, write_jsonl_path, write_paf_path,
};
use gecko_core::formats::plot::{ColorMode, PlotOptions, PlotOrigin, write_dotplot_png_path};
use gecko_core::kmer::{DictOptions, INDEX_WORD_SIZE, KmerDict};
use gecko_core::minimizer::{MinimizerIndex, compare_minimizer_streaming_with_coverage};
use gecko_core::pipeline::{
    CompareConfig, SeedingMode, compare_genomes, compare_with_ref_index_with_coverage,
    profile_enabled,
};
use gecko_core::ref_index::RefIndex;
use gecko_core::seq::Genome;
use gecko_core::{Fragment, Scoring};
use rayon::prelude::*;

#[derive(Parser)]
#[command(
    name = "gecko",
    version,
    about = "GECKO v2: Fast pairwise genome comparison for High-scoring Segment Pair (HSP) detection",
    long_about = None
)]
struct Cli {
    /// Number of worker threads (defaults to available logical CPUs).
    #[arg(short = 't', long, global = true)]
    threads: Option<usize>,

    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// Compare a query FASTA (or .fa.gz) against a reference FASTA (or .fa.gz).
    Compare(CompareArgs),

    /// List available compute backends (CUDA, WGPU, AVX2 CPU).
    Backends(BackendsArgs),

    /// Precompute a reusable binary k-mer dictionary (.gidx) for a FASTA file.
    Index(IndexArgs),

    /// Extract human-readable pairwise alignments from a .frags or .csv file.
    Align(AlignArgs),

    /// Extract flanking border alignments (and optionally query FASTA) from .frags or .csv.
    Borders(BordersArgs),

    /// Filter a .frags or .csv file by minimum length and similarity thresholds.
    Filter(FilterArgs),

    /// Render a 2D synteny matrix dotplot PNG from a .frags or .csv file.
    Plot(PlotArgs),

    /// Compare all genome pairs in a directory (reusing dictionaries across pairs).
    AllVsAll(AllVsAllArgs),

    /// Print summary statistics for a .frags, .csv, or .gidx file.
    Stats(StatsArgs),

    /// Chain HSPs into Conserved Synteny Blocks (CSBs) and classify structural rearrangements.
    Synteny(SyntenyArgs),
}

#[derive(Parser)]
struct BackendsArgs {
    /// Include software WGPU adapters (e.g. Mesa Lavapipe) when probing.
    #[arg(long)]
    allow_software_gpu: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, ValueEnum)]
enum OutputFormat {
    /// Legacy GECKO 93-byte big-endian binary fragments (.frags)
    Frags,
    /// Legacy GECKO-MGV compatible CSV with metadata header (.csv)
    Csv,
    /// Legacy GECKO metadata info file (.frags.INF)
    Inf,
    /// Legacy GECKO 1000x100 length-by-similarity matrix (.frags.MAT)
    Mat,
    /// Minimap2 Pairwise mApping Format (.paf)
    Paf,
    /// BLAST tabular outfmt 6 (.tsv)
    Blast,
    /// Pairwise BEDPE synteny intervals (.bedpe)
    Bedpe,
    /// Newline-delimited JSON (.jsonl)
    Jsonl,
    /// 2D synteny matrix dotplot image (.png)
    Png,
    /// Preset: frags + csv + inf + mat (exact drop-in GECKO-MGV output set)
    Legacy,
    /// Preset: all legacy and modern output formats
    All,
}

impl std::fmt::Display for OutputFormat {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let s = match self {
            OutputFormat::Frags => "frags",
            OutputFormat::Csv => "csv",
            OutputFormat::Inf => "inf",
            OutputFormat::Mat => "mat",
            OutputFormat::Paf => "paf",
            OutputFormat::Blast => "blast",
            OutputFormat::Bedpe => "bedpe",
            OutputFormat::Jsonl => "jsonl",
            OutputFormat::Png => "png",
            OutputFormat::Legacy => "legacy",
            OutputFormat::All => "all",
        };
        f.write_str(s)
    }
}

impl OutputFormat {
    fn expand(formats: &[OutputFormat]) -> BTreeSet<OutputFormat> {
        let mut set = BTreeSet::new();
        for &f in formats {
            match f {
                OutputFormat::Legacy => {
                    set.insert(OutputFormat::Frags);
                    set.insert(OutputFormat::Csv);
                    set.insert(OutputFormat::Inf);
                    set.insert(OutputFormat::Mat);
                }
                OutputFormat::All => {
                    set.insert(OutputFormat::Frags);
                    set.insert(OutputFormat::Csv);
                    set.insert(OutputFormat::Inf);
                    set.insert(OutputFormat::Mat);
                    set.insert(OutputFormat::Paf);
                    set.insert(OutputFormat::Blast);
                    set.insert(OutputFormat::Bedpe);
                    set.insert(OutputFormat::Jsonl);
                    set.insert(OutputFormat::Png);
                }
                other => {
                    set.insert(other);
                }
            }
        }
        set
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
enum SeedingArg {
    /// Stride-1 exact canonical RefIndex seeding (Direct-CSR / Hash-CSR).
    Exact,
    /// Shift-invariant canonical minimizer super-seeding for contiguous k >= 18 (exact fallback for k < 18).
    Minimizer,
    /// Auto-select minimizer super-seeding for contiguous k >= 18 and exact seeding otherwise.
    Auto,
}

impl From<SeedingArg> for SeedingMode {
    fn from(arg: SeedingArg) -> Self {
        match arg {
            SeedingArg::Exact => SeedingMode::Exact,
            SeedingArg::Minimizer => SeedingMode::Minimizer,
            SeedingArg::Auto => SeedingMode::Auto,
        }
    }
}

#[derive(Parser)]
struct CompareArgs {
    /// Query genome in FASTA or gzipped FASTA (.gz) format.
    query: PathBuf,

    /// Reference genome in FASTA or gzipped FASTA (.gz) format.
    reference: PathBuf,

    /// Minimum HSP length in bp (or percentage of shorter sequence if --percent-length is set).
    #[arg(short = 'l', long, default_value_t = 40)]
    min_length: u64,

    /// Minimum similarity percentage threshold (0..=100).
    #[arg(short = 's', long, default_value_t = 60.0)]
    min_similarity: f32,

    /// Seed k-mer word length (4..=32; any integer supported, not limited to multiples of 4).
    #[arg(short = 'k', long, default_value_t = 12)]
    word_length: usize,

    /// Palindromic spaced-seed pattern (e.g. '111010110011010111') or preset
    /// (w12s18, w14s20, w16s22, w18s26, w20s28). Overrides --word-length with the mask span.
    #[arg(long)]
    spaced_seed: Option<String>,

    /// Seeding mechanism (`auto` [default], `exact`, or `minimizer` for contiguous k >= 18).
    #[arg(long, value_enum, default_value_t = SeedingArg::Auto)]
    seeding: SeedingArg,

    /// Require two non-overlapping seed hits on the same diagonal within WINDOW bp before extension
    /// (opt-in BLAST/LASTZ noise filter; default window 40 bp when passed without a value).
    #[arg(long, num_args = 0..=1, default_missing_value = "40", value_name = "WINDOW")]
    two_hit: Option<u32>,

    /// Maximum transitions (A<->G, C<->T) tolerated inside a seed hit (0 = exact [default, zero
    /// overhead]; 1 = LASTZ/KegAlign T=1 transition-tolerant seed probing for divergent genomes).
    #[arg(long, default_value_t = 0, value_parser = clap::value_parser!(u8).range(0..=1))]
    transitions: u8,

    /// Skip 32-mers occurring more than this many times in a genome.
    #[arg(long, default_value_t = 1000)]
    freq_limit: u64,

    /// Maximum sampled occurrences per word list.
    #[arg(long, default_value_t = 10_000)]
    max_rep: usize,

    /// Interpret --min-length as a percentage of the shorter sequence length (legacy fixedL=0).
    #[arg(long)]
    percent_length: bool,

    /// Include lowercase (soft-masked) bases when generating k-mer seeds.
    #[arg(long)]
    no_soft_mask: bool,

    /// Compare only the forward strand (skip reverse complement of reference).
    #[arg(long)]
    forward_only: bool,

    /// Output directory.
    #[arg(short = 'o', long, default_value = "results")]
    outdir: PathBuf,

    /// Output file prefix (defaults to `<query>-<reference>`).
    #[arg(long)]
    prefix: Option<String>,

    /// Output formats (comma-separated or repeated). Defaults to legacy GECKO set + PAF.
    #[arg(
        short = 'f',
        long = "format",
        value_delimiter = ',',
        default_values_t = [OutputFormat::Legacy, OutputFormat::Paf]
    )]
    formats: Vec<OutputFormat>,

    /// Optional directory to cache and reuse .gidx k-mer dictionaries across runs.
    #[arg(long)]
    cache_dir: Option<PathBuf>,

    /// Memory budget for in-memory sorting/buffering before spilling to disk (e.g. 512M, 2G, 8G).
    #[arg(short = 'm', long, default_value = "2G", value_parser = parse_byte_size)]
    memory: usize,

    /// Match score for ungapped extension.
    #[arg(long, default_value_t = 4)]
    match_score: i64,

    /// Mismatch / transversion penalty (positive value subtracted on mismatch).
    #[arg(long, default_value_t = 4)]
    mismatch_penalty: i64,

    /// Optional purine/pyrimidine transition (A<->G, C<->T) penalty (defaults to --mismatch-penalty;
    /// lower values such as 1 increase sensitivity on divergent genomes with zero default overhead).
    #[arg(long)]
    transition_penalty: Option<i64>,

    /// Ambiguous 'N' base penalty (positive value subtracted on 'N').
    #[arg(long, default_value_t = 1)]
    n_penalty: i64,

    /// Compute backend (`auto` prefers CUDA -> hardware WGPU -> fast AVX2 CPU).
    #[arg(long, env = "GECKO_BACKEND", default_value = "auto")]
    backend: BackendArg,

    /// Allow software WGPU adapters (e.g. Mesa Lavapipe) when using `--backend wgpu|auto`.
    #[arg(long)]
    allow_software_gpu: bool,

    /// Print run statistics as JSON to stdout.
    #[arg(long)]
    json_stats: bool,
}

#[derive(Parser)]
struct IndexArgs {
    /// Input FASTA (or .fa.gz) file.
    fasta: PathBuf,

    /// Output .gidx dictionary path.
    #[arg(short = 'o', long)]
    output: PathBuf,

    /// Indexed k-mer size (4..=32, default 32).
    #[arg(short = 'k', long, default_value_t = INDEX_WORD_SIZE)]
    word_length: usize,

    /// Include lowercase (soft-masked) bases in k-mer seeds.
    #[arg(long)]
    no_soft_mask: bool,

    /// Memory budget for sorting (e.g. 512M, 2G).
    #[arg(short = 'm', long, default_value = "2G", value_parser = parse_byte_size)]
    memory: usize,
}

#[derive(Parser)]
struct AlignArgs {
    /// Input .frags or .csv fragment file.
    frags: PathBuf,

    /// Original query FASTA (or .fa.gz).
    query: PathBuf,

    /// Original reference FASTA (or .fa.gz).
    reference: PathBuf,

    /// Output text alignment file.
    #[arg(short = 'o', long)]
    output: PathBuf,
}

#[derive(Parser)]
struct BordersArgs {
    /// Input .frags or .csv fragment file.
    frags: PathBuf,

    /// Original query FASTA (or .fa.gz).
    query: PathBuf,

    /// Original reference FASTA (or .fa.gz).
    reference: PathBuf,

    /// Output text alignment file with borders.
    #[arg(short = 'o', long)]
    output: PathBuf,

    /// Number of flanking bases to extend on each side of every HSP.
    #[arg(short = 'b', long)]
    border: u64,

    /// Optional output path to also emit extracted query border sequences as FASTA.
    #[arg(long)]
    emit_query: Option<PathBuf>,
}

#[derive(Parser)]
struct FilterArgs {
    /// Input .frags or .csv fragment file.
    input: PathBuf,

    /// Minimum fragment length in bp (inclusive >=).
    #[arg(short = 'l', long)]
    min_length: u64,

    /// Minimum similarity percentage (0..=100, inclusive >=).
    #[arg(short = 's', long)]
    min_similarity: f32,

    /// Output file path.
    #[arg(short = 'o', long)]
    output: PathBuf,

    /// Output format (csv, frags, paf, blast, bedpe, jsonl).
    #[arg(short = 'f', long, default_value = "csv")]
    format: OutputFormat,

    /// Query FASTA (required when exporting paf, blast, bedpe, or jsonl).
    #[arg(long)]
    query: Option<PathBuf>,

    /// Reference FASTA (required when exporting paf, blast, bedpe, or jsonl).
    #[arg(long)]
    reference: Option<PathBuf>,
}

#[derive(Parser)]
struct AllVsAllArgs {
    /// Directory containing genome FASTA files.
    dir: PathBuf,

    /// Minimum HSP length in bp.
    #[arg(short = 'l', long, default_value_t = 200)]
    min_length: u64,

    /// Minimum similarity percentage threshold.
    #[arg(short = 's', long, default_value_t = 40.0)]
    min_similarity: f32,

    /// Seed k-mer word length (4..=32).
    #[arg(short = 'k', long, default_value_t = 12)]
    word_length: usize,

    /// Palindromic spaced-seed pattern or preset (w12s18, w14s20, w16s22, w18s26, w20s28).
    #[arg(long)]
    spaced_seed: Option<String>,

    /// Seeding mechanism (`auto` [default], `exact`, or `minimizer` for contiguous k >= 18).
    #[arg(long, value_enum, default_value_t = SeedingArg::Auto)]
    seeding: SeedingArg,

    /// Require two non-overlapping seed hits on the same diagonal within WINDOW bp before extension.
    #[arg(long, num_args = 0..=1, default_missing_value = "40", value_name = "WINDOW")]
    two_hit: Option<u32>,

    /// Maximum transitions (A<->G, C<->T) tolerated inside a seed hit (0 = exact [default]; 1 = T=1).
    #[arg(long, default_value_t = 0, value_parser = clap::value_parser!(u8).range(0..=1))]
    transitions: u8,

    /// Optional purine/pyrimidine transition (A<->G, C<->T) penalty (defaults to mismatch penalty 4).
    #[arg(long)]
    transition_penalty: Option<i64>,

    /// Include lowercase (soft-masked) bases when generating k-mer seeds.
    #[arg(long)]
    no_soft_mask: bool,

    /// Compare only the forward strand (skip reverse complement of reference).
    #[arg(long)]
    forward_only: bool,

    /// File extensions to include (comma-separated).
    #[arg(long, value_delimiter = ',', default_values_t = ["fa".to_string(), "fasta".to_string(), "fna".to_string(), "gz".to_string()])]
    ext: Vec<String>,

    /// Output directory for all pairwise comparisons.
    #[arg(short = 'o', long, default_value = "results")]
    outdir: PathBuf,

    /// Output formats per pair.
    #[arg(
        short = 'f',
        long = "format",
        value_delimiter = ',',
        default_values_t = [OutputFormat::Legacy, OutputFormat::Paf]
    )]
    formats: Vec<OutputFormat>,

    /// Skip 32-mers occurring more than this many times.
    #[arg(long, default_value_t = 1000)]
    freq_limit: u64,

    /// Memory budget for sorting/buffering.
    #[arg(short = 'm', long, default_value = "2G", value_parser = parse_byte_size)]
    memory: usize,

    /// Skip pairs whose primary output file already exists.
    #[arg(long)]
    skip_existing: bool,

    /// Optional second directory of reference FASTA files for bipartite `dir x target-dir`
    /// comparisons (e.g. Genome A chromosomes vs Genome B chromosomes).
    #[arg(long)]
    target_dir: Option<PathBuf>,

    /// With `--target-dir`, compare only pairs sharing the same genome/chromosome name
    /// (e.g. `chr1.fa` vs `chr1.fa`).
    #[arg(long, requires = "target_dir")]
    match_names: bool,

    /// Concurrent CUDA streams for simultaneous GPU comparisons (default: auto-sized from
    /// available VRAM, typically 2-4; set to `1` for sequential single-stream execution).
    #[arg(long, value_name = "N")]
    gpu_streams: Option<usize>,

    /// Compute backend (`auto` prefers CUDA -> hardware WGPU -> fast CPU).
    #[arg(long, value_enum, default_value_t = BackendArg::Auto)]
    backend: BackendArg,

    /// Allow software-emulated WGPU adapters (e.g. Lavapipe/SwiftShader) when using `--backend wgpu`.
    #[arg(long)]
    allow_software_gpu: bool,
}

#[derive(Debug, Clone, Copy, ValueEnum)]
enum PlotColorArg {
    Strand,
    Similarity,
}

#[derive(Debug, Clone, Copy, ValueEnum)]
enum PlotOriginArg {
    TopLeft,
    BottomLeft,
}

#[derive(Parser)]
struct PlotArgs {
    /// Input .frags or .csv fragment file.
    input: PathBuf,

    /// Output PNG image path.
    #[arg(short = 'o', long)]
    output: PathBuf,

    /// Image width in pixels.
    #[arg(long, default_value_t = 1200)]
    width: u32,

    /// Image height in pixels.
    #[arg(long, default_value_t = 1200)]
    height: u32,

    /// Stroke thickness in pixels for each HSP segment.
    #[arg(long, default_value_t = 2)]
    line_width: u32,

    /// Color encoding (strand: blue fwd / red rev, or similarity heatmap).
    #[arg(long, default_value = "strand")]
    color: PlotColorArg,

    /// Matrix origin (top-left = matrix/GECKO-MGV style, bottom-left = Cartesian dotplot).
    #[arg(long, default_value = "top-left")]
    origin: PlotOriginArg,

    /// Render with a dark background theme.
    #[arg(long)]
    dark: bool,

    /// Optional minimum HSP length filter before plotting.
    #[arg(short = 'l', long)]
    min_length: Option<u64>,

    /// Optional minimum similarity filter (0..=100) before plotting.
    #[arg(short = 's', long)]
    min_similarity: Option<f32>,

    /// Optional custom plot title.
    #[arg(long)]
    title: Option<String>,

    /// Optional query FASTA (adds axis name and multi-FASTA contig boundary guides).
    #[arg(long)]
    query: Option<PathBuf>,

    /// Optional reference FASTA (adds axis name and multi-FASTA contig boundary guides).
    #[arg(long)]
    reference: Option<PathBuf>,
}

#[derive(Parser)]
struct StatsArgs {
    /// Path to a .frags, .csv, or .gidx file.
    input: PathBuf,

    /// Emit JSON instead of human-readable text.
    #[arg(long)]
    json: bool,
}

#[derive(Parser)]
struct SyntenyArgs {
    /// Input .frags or .csv file containing HSPs.
    input: PathBuf,

    /// Query FASTA (or .fa.gz) used to produce the fragments.
    query: PathBuf,

    /// Reference FASTA (or .fa.gz) used to produce the fragments.
    reference: PathBuf,

    /// Output JSON path for chained synteny blocks and classified structural events.
    #[arg(short = 'o', long)]
    output: PathBuf,

    /// Optional path to write block-annotated .frags output (populating `Fragment::block`).
    #[arg(long)]
    out_frags: Option<PathBuf>,

    /// Maximum query gap (bp) between chained HSPs in a synteny block.
    #[arg(long, default_value_t = 50_000)]
    max_gap_x: u64,

    /// Maximum target gap (bp) between chained HSPs in a synteny block.
    #[arg(long, default_value_t = 50_000)]
    max_gap_y: u64,

    /// Maximum diagonal drift |dq - dt| (bp) between chained HSPs.
    #[arg(long, default_value_t = 25_000)]
    max_diag_drift: u64,

    /// Minimum cumulative raw score per synteny block.
    #[arg(long, default_value_t = 200)]
    min_chain_score: u64,

    /// Minimum cumulative aligned bases per synteny block.
    #[arg(long, default_value_t = 80)]
    min_chain_bases: u64,

    /// Breakpoint window length in bp (defaults to AlphaGenome 1 Mb = 1,048,576 bp).
    #[arg(long, default_value_t = gecko_core::DEFAULT_BREAKPOINT_WINDOW_BP)]
    window_size: u64,
}

fn main() -> Result<()> {
    let cli = Cli::parse();

    if let Some(threads) = cli.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build_global()
            .context("failed to configure rayon thread pool")?;
    }

    match cli.command {
        Commands::Compare(args) => cmd_compare(args),
        Commands::Backends(args) => {
            backend::print_backends(args.allow_software_gpu);
            Ok(())
        }
        Commands::Index(args) => cmd_index(args),
        Commands::Align(args) => cmd_align(args),
        Commands::Borders(args) => cmd_borders(args),
        Commands::Filter(args) => cmd_filter(args),
        Commands::Plot(args) => cmd_plot(args),
        Commands::AllVsAll(args) => cmd_all_vs_all(args),
        Commands::Stats(args) => cmd_stats(args),
        Commands::Synteny(args) => cmd_synteny(args),
    }
}

fn cmd_compare(args: CompareArgs) -> Result<()> {
    let t0 = Instant::now();
    let formats = OutputFormat::expand(&args.formats);
    let spaced_seed = args
        .spaced_seed
        .as_deref()
        .map(gecko_core::SpacedSeed::parse)
        .transpose()?;
    let word_length = spaced_seed.as_ref().map_or(args.word_length, |sp| sp.span);
    let config = CompareConfig {
        min_length: args.min_length,
        min_similarity: args.min_similarity,
        word_length,
        spaced_seed,
        freq_limit: args.freq_limit,
        max_rep: args.max_rep,
        fixed_length: !args.percent_length,
        soft_mask: !args.no_soft_mask,
        memory_budget: args.memory,
        compare_reverse: !args.forward_only,
        scoring: Scoring {
            match_score: args.match_score,
            mismatch_penalty: args.mismatch_penalty,
            transition_penalty: args.transition_penalty.unwrap_or(args.mismatch_penalty),
            n_penalty: args.n_penalty,
            xdrop: None,
        },
        seeding_mode: args.seeding.into(),
        two_hit_window: args.two_hit,
        max_transitions: args.transitions,
        collect_coverage: formats.contains(&OutputFormat::Mat),
    };

    let run = backend::run_compare_from_paths(
        &args.query,
        &args.reference,
        &config,
        args.cache_dir.as_deref(),
        args.backend,
        args.allow_software_gpu,
    )?;
    let query = run.query;
    let reference = run.reference;
    let res = run.result;

    let t_write_start = Instant::now();
    let prefix = args
        .prefix
        .unwrap_or_else(|| format!("{}-{}", query.name, reference.name));

    std::fs::create_dir_all(&args.outdir)?;
    let q_fname = args
        .query
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or(&query.name);
    let r_fname = args
        .reference
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or(&reference.name);
    let meta = res.metadata(q_fname, r_fname, &query, &reference, &config);

    write_outputs(
        &args.outdir,
        &prefix,
        &formats,
        &query,
        &reference,
        &meta,
        &res.fragments,
        Some(&res.coverage),
    )?;
    let write_secs = t_write_start.elapsed().as_secs_f64();

    let elapsed = t0.elapsed().as_secs_f64();
    if args.json_stats {
        let summary = serde_json::json!({
            "backend": run.backend_label,
            "query": query.name,
            "reference": reference.name,
            "query_bases": query.total_bases,
            "reference_bases": reference.total_bases,
            "fragments": res.fragments.len(),
            "forward_fragments": res.stats.forward_fragments,
            "reverse_fragments": res.stats.reverse_fragments,
            "word_matches": res.stats.word_matches,
            "raw_hits": res.stats.raw_hits,
            "filtered_hits": res.stats.filtered_hits,
            "hits_used": res.stats.hits_used,
            "spilled_runs": res.stats.spilled_runs,
            "load_secs": run.load_secs,
            "compute_secs": run.compute_secs,
            "write_secs": write_secs,
            "elapsed_secs": elapsed,
        });
        println!("{}", serde_json::to_string_pretty(&summary)?);
    } else {
        eprintln!(
            "GECKO [{}] done in {:.3}s (load={:.3}s compute={:.3}s write={:.3}s) | frags={} (fwd={}, rev={}) | raw_hits={} filtered={} used={} spilled_runs={}",
            run.backend_label,
            elapsed,
            run.load_secs,
            run.compute_secs,
            write_secs,
            res.fragments.len(),
            res.stats.forward_fragments,
            res.stats.reverse_fragments,
            res.stats.raw_hits,
            res.stats.filtered_hits,
            res.stats.hits_used,
            res.stats.spilled_runs
        );
    }

    Ok(())
}

fn cmd_index(args: IndexArgs) -> Result<()> {
    let t0 = Instant::now();
    let genome = Genome::from_fasta_path(&args.fasta)?;
    let dict = KmerDict::build(
        &genome,
        DictOptions {
            soft_mask: !args.no_soft_mask,
            memory_budget: args.memory,
            index_k: args.word_length,
        },
    )?;
    if let Some(parent) = args.output.parent()
        && !parent.as_os_str().is_empty()
    {
        std::fs::create_dir_all(parent)?;
    }
    dict.save_to_path(&args.output)?;
    let st = dict.stats();
    eprintln!(
        "Indexed {} in {:.3}s | k={} unique_words={} total_occ={} max_freq={} -> {}",
        genome.name,
        t0.elapsed().as_secs_f64(),
        st.index_k,
        st.unique_words,
        st.total_occurrences,
        st.max_frequency,
        args.output.display()
    );
    Ok(())
}

fn cmd_align(args: AlignArgs) -> Result<()> {
    let ff = load_frags_or_csv(&args.frags)?;
    let query = Genome::from_fasta_path(&args.query)?;
    let reference = Genome::from_fasta_path(&args.reference)?;
    write_alignments_path(&args.output, &query, &reference, &ff.fragments)?;
    eprintln!(
        "Wrote {} alignments -> {}",
        ff.fragments.len(),
        args.output.display()
    );
    Ok(())
}

fn cmd_borders(args: BordersArgs) -> Result<()> {
    let ff = load_frags_or_csv(&args.frags)?;
    let query = Genome::from_fasta_path(&args.query)?;
    let reference = Genome::from_fasta_path(&args.reference)?;
    write_borders_path(
        &args.output,
        &query,
        &reference,
        &ff.fragments,
        args.border,
        args.emit_query.as_deref(),
    )?;
    eprintln!(
        "Wrote {} border alignments (+/-{} bp) -> {}",
        ff.fragments.len(),
        args.border,
        args.output.display()
    );
    Ok(())
}

fn cmd_filter(args: FilterArgs) -> Result<()> {
    let ff = load_frags_or_csv(&args.input)?;
    let filtered: Vec<Fragment> = ff
        .fragments
        .into_iter()
        .filter(|f| f.length >= args.min_length && f.similarity >= args.min_similarity)
        .collect();

    match args.format {
        OutputFormat::Frags => {
            write_frags_path(&args.output, ff.x_total, ff.y_total, &filtered)?;
        }
        OutputFormat::Csv => {
            let meta = ComparisonMetadata {
                seq_x_filename: "Unknown".into(),
                seq_y_filename: "Unknown".into(),
                seq_x_name: "Unknown".into(),
                seq_y_name: "Unknown".into(),
                seq_x_len: ff.x_total,
                seq_y_len: ff.y_total,
                min_length: args.min_length,
                min_similarity: args.min_similarity.round() as u64,
                total_hits: 0,
                total_hits_used: 0,
                total_fragments: filtered.len() as u64,
            };
            write_csv_path(&args.output, &meta, &filtered)?;
        }
        OutputFormat::Paf | OutputFormat::Blast | OutputFormat::Bedpe | OutputFormat::Jsonl => {
            let q_path = args
                .query
                .as_ref()
                .context("--query FASTA is required for PAF/BLAST/BEDPE/JSONL output")?;
            let r_path = args
                .reference
                .as_ref()
                .context("--reference FASTA is required for PAF/BLAST/BEDPE/JSONL output")?;
            let query = Genome::from_fasta_path(q_path)?;
            let reference = Genome::from_fasta_path(r_path)?;
            match args.format {
                OutputFormat::Paf => write_paf_path(&args.output, &query, &reference, &filtered)?,
                OutputFormat::Blast => {
                    write_blast_tabular_path(&args.output, &query, &reference, &filtered)?
                }
                OutputFormat::Bedpe => {
                    write_bedpe_path(&args.output, &query, &reference, &filtered)?
                }
                OutputFormat::Jsonl => {
                    write_jsonl_path(&args.output, &query, &reference, &filtered)?
                }
                _ => unreachable!(),
            }
        }
        other => bail!("unsupported output format {other:?} for `gecko filter`"),
    }

    eprintln!(
        "Filtered to {} fragments -> {}",
        filtered.len(),
        args.output.display()
    );
    Ok(())
}

fn list_fasta_files(dir: &Path, allowed_ext: &[String]) -> Result<Vec<PathBuf>> {
    let mut files: Vec<PathBuf> = std::fs::read_dir(dir)
        .with_context(|| format!("failed to read directory {}", dir.display()))?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| {
            p.is_file()
                && p.extension().and_then(|e| e.to_str()).is_some_and(|ext| {
                    allowed_ext
                        .iter()
                        .any(|allowed| allowed.eq_ignore_ascii_case(ext))
                })
        })
        .collect();
    files.sort();
    Ok(files)
}

#[cfg(feature = "cuda")]
fn choose_cuda_gpu_streams_from_len(
    requested: Option<usize>,
    max_q_len: u64,
    free_vram: u64,
    total_vram: u64,
) -> usize {
    if let Some(n) = requested {
        return n.clamp(1, 8);
    }
    // Per-stream tile scratch is <= 64 MiB for small genomes (<4 Mb) and <= 700 MiB for large genomes.
    let est_scratch: u64 = if max_q_len < (4 << 20) {
        64 << 20
    } else {
        700 << 20
    };
    let est_seq: u64 = max_q_len / 2;
    let per_stream = est_scratch.saturating_add(est_seq).max(64 << 20);
    // Keep a generous 2.5 GiB reserve for reference index + CUDA runtime overhead.
    let reserve: u64 = 2_560 << 20;
    let avail = free_vram.saturating_sub(reserve);
    // On <=18 GiB GPUs (e.g. T4 with 4 MiB L2), cap auto streams at 2 to prevent L2 hash thrashing
    // and host vCPU contention; allow up to 4 on >=20 GiB GPUs (L4/A100/RTX 4090/H100).
    let max_auto: u64 = if total_vram <= (18u64 << 30) { 2 } else { 4 };
    if avail < per_stream.saturating_mul(2) {
        1
    } else {
        (avail / per_stream).clamp(1, max_auto) as usize
    }
}

#[cfg(feature = "cuda")]
fn choose_cuda_gpu_streams(
    requested: Option<usize>,
    query_genomes: &[Genome],
    free_vram: u64,
    total_vram: u64,
) -> usize {
    let max_q_len = query_genomes
        .iter()
        .map(|g| g.seq.len as u64)
        .max()
        .unwrap_or(0);
    choose_cuda_gpu_streams_from_len(requested, max_q_len, free_vram, total_vram)
}

#[cfg(feature = "cuda")]
fn run_cuda_streaming_match_names(
    args: &AllVsAllArgs,
    query_files: &[PathBuf],
    target_files: &[PathBuf],
    formats: &BTreeSet<OutputFormat>,
    config: &CompareConfig,
    t0: Instant,
) -> Result<()> {
    use std::collections::HashMap;
    use std::sync::Mutex;
    use std::sync::atomic::{AtomicUsize, Ordering};

    let mut q_by_name: HashMap<String, Vec<usize>> = HashMap::with_capacity(query_files.len());
    for (qi, qp) in query_files.iter().enumerate() {
        q_by_name
            .entry(gecko_core::seq::file_stem_name(qp))
            .or_default()
            .push(qi);
    }

    let mut total_pairs = 0usize;
    let mut skipped_prefixes: Vec<String> = Vec::new();
    let mut needed_pairs: Vec<(usize, usize, u64)> = Vec::new();

    for (ri, rp) in target_files.iter().enumerate() {
        let r_name = gecko_core::seq::file_stem_name(rp);
        let Some(q_indices) = q_by_name.get(&r_name) else {
            continue;
        };
        let r_bytes = std::fs::metadata(rp).map(|m| m.len()).unwrap_or(0);
        for &qi in q_indices {
            total_pairs += 1;
            let q_name = gecko_core::seq::file_stem_name(&query_files[qi]);
            let prefix = format!("{q_name}-{r_name}");
            if args.skip_existing && args.outdir.join(format!("{prefix}.frags")).exists() {
                skipped_prefixes.push(prefix);
            } else {
                let q_bytes = std::fs::metadata(&query_files[qi])
                    .map(|m| m.len())
                    .unwrap_or(0);
                needed_pairs.push((qi, ri, q_bytes.saturating_add(r_bytes)));
            }
        }
    }

    if total_pairs == 0 {
        bail!(
            "no matching genome names found between {} and {} under --match-names",
            args.dir.display(),
            args.target_dir.as_ref().unwrap().display()
        );
    }

    let mut done = 0usize;
    for prefix in &skipped_prefixes {
        done += 1;
        eprintln!("[{done}/{total_pairs}] Skipping existing {prefix}");
    }

    if needed_pairs.is_empty() {
        eprintln!(
            "All-vs-all complete ({total_pairs} pairs) in {:.3}s (load 0.000s, compute 0.000s) -> {}",
            t0.elapsed().as_secs_f64(),
            args.outdir.display()
        );
        return Ok(());
    }

    let t_comp = Instant::now();
    let info = gecko_cuda::probe_cuda().map_err(|e| anyhow::anyhow!(e))?;
    let free_vram = gecko_cuda::cuda_mem_info()
        .map(|(free, _)| free)
        .unwrap_or(info.vram_bytes);
    let max_single_bytes = needed_pairs
        .iter()
        .map(|&(qi, ri, _)| {
            let qb = std::fs::metadata(&query_files[qi])
                .map(|m| m.len())
                .unwrap_or(0);
            let rb = std::fs::metadata(&target_files[ri])
                .map(|m| m.len())
                .unwrap_or(0);
            qb.max(rb)
        })
        .max()
        .unwrap_or(0);

    let gpu_streams = choose_cuda_gpu_streams_from_len(
        args.gpu_streams,
        max_single_bytes,
        free_vram,
        info.vram_bytes,
    );
    let n_workers = if gpu_streams > 1 && needed_pairs.len() > 1 {
        let use_min = config.use_minimizer_seeding(None);
        let est_ref_bytes = if use_min {
            max_single_bytes.saturating_mul(6)
        } else {
            max_single_bytes.saturating_mul(24)
        };
        let est_scratch = if max_single_bytes < (4 << 20) {
            64u64 << 20
        } else {
            700u64 << 20
        };
        let per_pair = est_ref_bytes.saturating_add(est_scratch).max(64 << 20);
        let vram_cap = ((free_vram.saturating_sub(1024 << 20)) / per_pair).max(1) as usize;
        gpu_streams.min(needed_pairs.len()).min(vram_cap)
    } else {
        1
    };
    gecko_cuda::CudaScratchPool::set_max_idle(n_workers.max(4));

    // Schedule: kick off the smallest `n_workers` pairs first (~50 ms FASTA load so the GPU starts
    // immediately), then process remaining pairs largest-first for balanced multi-stream tail latency.
    needed_pairs.sort_by_key(|&(_, _, sz)| sz);
    let warmup_n = n_workers.min(needed_pairs.len());
    needed_pairs[warmup_n..].sort_by_key(|&(_, _, sz)| std::cmp::Reverse(sz));

    eprintln!(
        "Backend: cuda ({}, SM {}.{}, {} stream{}, 3-stage streaming I/O + overlapped H2D + async finalize)",
        info.name,
        info.sm_major,
        info.sm_minor,
        n_workers,
        if n_workers == 1 { "" } else { "s" },
    );

    struct LoadedPair {
        q_idx: usize,
        r_idx: usize,
        qg: Genome,
        rg: Genome,
    }
    struct StreamWriteJob {
        q_idx: usize,
        r_idx: usize,
        qg: Genome,
        rg: Genome,
        raw: gecko_cuda::RawCudaResult,
    }

    let outdir = &args.outdir;
    let done_counter = AtomicUsize::new(done);
    let pairs_ref = &needed_pairs;

    std::thread::scope(|scope| -> Result<()> {
        // Bounded channels keep at most ~(n_workers + 3) pairs in host RAM (e.g. ~550 MiB RSS for 24 chrs).
        let (tx_load, rx_load) =
            std::sync::mpsc::sync_channel::<LoadedPair>((n_workers + 1).max(2));
        let (tx_write, rx_write) =
            std::sync::mpsc::sync_channel::<StreamWriteJob>((n_workers * 2).max(3));

        // Stage 1: Background parallel FASTA pair loader.
        let loader_handle = scope.spawn(move || -> Result<()> {
            for &(q_idx, r_idx, _) in pairs_ref {
                let (q_res, r_res) = rayon::join(
                    || Genome::from_fasta_path(&query_files[q_idx]),
                    || Genome::from_fasta_path(&target_files[r_idx]),
                );
                let qg = q_res?;
                let rg = r_res?;
                if tx_load
                    .send(LoadedPair {
                        q_idx,
                        r_idx,
                        qg,
                        rg,
                    })
                    .is_err()
                {
                    break;
                }
            }
            Ok(())
        });

        // Stage 3: Background CPU finalizer (coordinate map + parallel dedup) & output writer.
        let writer_handle = scope.spawn(move || -> Result<()> {
            while let Ok(job) = rx_write.recv() {
                let res = job.raw.finalize(&job.qg, &job.rg, config);
                let prefix = format!("{}-{}", job.qg.name, job.rg.name);
                let q_fname = query_files[job.q_idx]
                    .file_name()
                    .and_then(|s| s.to_str())
                    .unwrap_or("");
                let r_fname = target_files[job.r_idx]
                    .file_name()
                    .and_then(|s| s.to_str())
                    .unwrap_or("");
                let meta = res.metadata(q_fname, r_fname, &job.qg, &job.rg, config);
                write_outputs(
                    outdir,
                    &prefix,
                    formats,
                    &job.qg,
                    &job.rg,
                    &meta,
                    &res.fragments,
                    Some(&res.coverage),
                )?;
                let completed = done_counter.fetch_add(1, Ordering::Relaxed) + 1;
                eprintln!(
                    "[{completed}/{total_pairs}] {prefix}: {} fragments",
                    res.fragments.len()
                );
            }
            Ok(())
        });

        // Stage 2: GPU worker(s) overlapping async seqX H2D upload with ref index build.
        let rx_load_shared = Mutex::new(rx_load);
        let gpu_result: Result<()> = std::thread::scope(|gpu_scope| {
            let mut handles = Vec::with_capacity(n_workers);
            for _ in 0..n_workers {
                let rx_ref = &rx_load_shared;
                let tx_w = tx_write.clone();
                handles.push(gpu_scope.spawn(move || -> Result<()> {
                    loop {
                        let pair = {
                            let guard = rx_ref.lock().unwrap_or_else(|e| e.into_inner());
                            guard.recv()
                        };
                        let Ok(LoadedPair {
                            q_idx,
                            r_idx,
                            qg,
                            rg,
                        }) = pair
                        else {
                            break;
                        };
                        let mut uq =
                            gecko_cuda::CudaUploadedQuery::upload_async(&qg, config.soft_mask);
                        let (mut cuda_ref, _info) =
                            gecko_cuda::CudaPreparedRef::build(&rg, config)?;
                        let raw = if let Some(ref mut u) = uq {
                            cuda_ref.query_uploaded_raw(u, &qg, config)?
                        } else {
                            cuda_ref.query_raw(&qg, config)?
                        };
                        drop(uq);
                        drop(cuda_ref);
                        tx_w.send(StreamWriteJob {
                            q_idx,
                            r_idx,
                            qg,
                            rg,
                            raw,
                        })
                        .map_err(|_| anyhow::anyhow!("output writer thread terminated early"))?;
                    }
                    Ok(())
                }));
            }
            let mut first_err: Option<anyhow::Error> = None;
            for h in handles {
                match h.join() {
                    Ok(Ok(())) => {}
                    Ok(Err(e)) if first_err.is_none() => first_err = Some(e),
                    Ok(Err(_)) => {}
                    Err(_) if first_err.is_none() => {
                        first_err = Some(anyhow::anyhow!("CUDA worker thread panicked"))
                    }
                    Err(_) => {}
                }
            }
            if let Some(e) = first_err {
                Err(e)
            } else {
                Ok(())
            }
        });

        drop(rx_load_shared);
        drop(tx_write);
        let loader_res = loader_handle
            .join()
            .map_err(|_| anyhow::anyhow!("FASTA loader thread panicked"))?;
        let writer_res = writer_handle
            .join()
            .map_err(|_| anyhow::anyhow!("output writer thread panicked"))?;
        loader_res?;
        gpu_result?;
        writer_res?;
        Ok(())
    })?;

    eprintln!(
        "All-vs-all complete ({total_pairs} pairs) in {:.3}s (load 0.000s, compute {:.3}s) -> {}",
        t0.elapsed().as_secs_f64(),
        t_comp.elapsed().as_secs_f64(),
        args.outdir.display()
    );
    Ok(())
}

fn cmd_all_vs_all(args: AllVsAllArgs) -> Result<()> {
    let t0 = Instant::now();
    if let Some(0) = args.gpu_streams {
        bail!("--gpu-streams must be >= 1");
    }

    let query_files = list_fasta_files(&args.dir, &args.ext)?;
    let target_files_opt = match &args.target_dir {
        Some(tdir) => Some(list_fasta_files(tdir, &args.ext)?),
        None => None,
    };

    if let Some(ref tfiles) = target_files_opt {
        if query_files.is_empty() {
            bail!(
                "found 0 matching genome files in {} (need at least 1)",
                args.dir.display()
            );
        }
        if tfiles.is_empty() {
            bail!(
                "found 0 matching genome files in {} (need at least 1)",
                args.target_dir.as_ref().unwrap().display()
            );
        }
    } else if query_files.len() < 2 {
        bail!(
            "found {} matching genome files in {} (need at least 2)",
            query_files.len(),
            args.dir.display()
        );
    }

    std::fs::create_dir_all(&args.outdir)?;
    let formats = OutputFormat::expand(&args.formats);

    let spaced_seed = args
        .spaced_seed
        .as_deref()
        .map(gecko_core::SpacedSeed::parse)
        .transpose()?;
    let word_length = spaced_seed.as_ref().map_or(args.word_length, |sp| sp.span);
    let mut scoring = Scoring::default();
    if let Some(tp) = args.transition_penalty {
        scoring.transition_penalty = tp;
    }
    let config = CompareConfig {
        min_length: args.min_length,
        min_similarity: args.min_similarity,
        word_length,
        spaced_seed,
        freq_limit: args.freq_limit,
        soft_mask: !args.no_soft_mask,
        memory_budget: args.memory,
        compare_reverse: !args.forward_only,
        scoring,
        seeding_mode: args.seeding.into(),
        two_hit_window: args.two_hit,
        max_transitions: args.transitions,
        collect_coverage: formats.contains(&OutputFormat::Mat),
        ..Default::default()
    };
    config.validate()?;

    let selected = backend::resolve_backend(args.backend, args.allow_software_gpu, &config, None)?;

    // Fast 3-stage streaming path for CUDA `--target-dir --match-names`: hides multi-GB FASTA
    // loading and CPU finalization behind GPU execution while capping host RAM to a few pairs.
    #[cfg(feature = "cuda")]
    if selected == SelectedBackend::Cuda
        && args.match_names
        && let Some(ref tfiles) = target_files_opt
    {
        return run_cuda_streaming_match_names(&args, &query_files, tfiles, &formats, &config, t0);
    }

    // Load all 2-bit packed genomes once in parallel (0.25 B/bp -> ~550 MiB for 10 mammalian chr1s).
    let t_load = Instant::now();
    let (query_genomes, target_genomes_opt): (Vec<Genome>, Option<Vec<Genome>>) =
        if let Some(ref tfiles) = target_files_opt {
            let (q_res, r_res) = rayon::join(
                || {
                    query_files
                        .par_iter()
                        .map(Genome::from_fasta_path)
                        .collect::<Result<Vec<_>, _>>()
                },
                || {
                    tfiles
                        .par_iter()
                        .map(Genome::from_fasta_path)
                        .collect::<Result<Vec<_>, _>>()
                },
            );
            (q_res?, Some(r_res?))
        } else {
            let genomes = query_files
                .par_iter()
                .map(Genome::from_fasta_path)
                .collect::<Result<Vec<_>, _>>()?;
            (genomes, None)
        };
    let load_secs = t_load.elapsed().as_secs_f64();

    let ref_files: &[PathBuf] = target_files_opt.as_deref().unwrap_or(&query_files);
    let ref_genomes: &[Genome] = target_genomes_opt.as_deref().unwrap_or(&query_genomes);
    let loaded_genome_count = if target_genomes_opt.is_some() {
        query_genomes.len() + ref_genomes.len()
    } else {
        query_genomes.len()
    };

    struct RefGroup {
        ref_idx: usize,
        needed_queries: Vec<usize>,
        skipped_queries: Vec<usize>,
    }

    let mut ref_groups: Vec<RefGroup> = Vec::new();
    let mut total_pairs = 0usize;

    if target_genomes_opt.is_some() {
        for (r_idx, r_genome) in ref_genomes.iter().enumerate() {
            let candidate_queries: Vec<usize> = if args.match_names {
                query_genomes
                    .iter()
                    .enumerate()
                    .filter(|(_, qg)| qg.name == r_genome.name)
                    .map(|(q_idx, _)| q_idx)
                    .collect()
            } else {
                (0..query_genomes.len()).collect()
            };
            if candidate_queries.is_empty() {
                continue;
            }
            total_pairs += candidate_queries.len();
            let mut needed_queries = Vec::new();
            let mut skipped_queries = Vec::new();
            for q_idx in candidate_queries {
                let prefix = format!("{}-{}", query_genomes[q_idx].name, r_genome.name);
                if args.skip_existing && args.outdir.join(format!("{prefix}.frags")).exists() {
                    skipped_queries.push(q_idx);
                } else {
                    needed_queries.push(q_idx);
                }
            }
            // Query longer sequences first against the hot reference index for balanced multi-stream scheduling.
            needed_queries.sort_by_key(|&i| (std::cmp::Reverse(query_genomes[i].total_bases), i));
            ref_groups.push(RefGroup {
                ref_idx: r_idx,
                needed_queries,
                skipped_queries,
            });
        }
        if total_pairs == 0 {
            bail!(
                "no matching genome names found between {} and {} under --match-names",
                args.dir.display(),
                args.target_dir.as_ref().unwrap().display()
            );
        }
    } else {
        total_pairs = query_files.len() * (query_files.len() - 1) / 2;
        for (j, r_genome) in ref_genomes.iter().enumerate().skip(1) {
            let mut needed_queries = Vec::new();
            let mut skipped_queries = Vec::new();
            for (i, q_genome) in query_genomes.iter().enumerate().take(j) {
                let prefix = format!("{}-{}", q_genome.name, r_genome.name);
                if args.skip_existing && args.outdir.join(format!("{prefix}.frags")).exists() {
                    skipped_queries.push(i);
                } else {
                    needed_queries.push(i);
                }
            }
            needed_queries.sort_by_key(|&i| (std::cmp::Reverse(query_genomes[i].total_bases), i));
            ref_groups.push(RefGroup {
                ref_idx: j,
                needed_queries,
                skipped_queries,
            });
        }
    }

    // Length-aware reference scheduling (F11): process smaller references first to minimize peak
    // allocator fragmentation and surface fast pairs early, while preserving canonical `<q>-<r>` filenames.
    ref_groups.sort_by_key(|g| (ref_genomes[g.ref_idx].total_bases, g.ref_idx));

    let mut done = 0usize;
    let mut logged_backend = false;
    let t_comp = Instant::now();

    match selected {
        SelectedBackend::Cuda => {
            #[cfg(feature = "cuda")]
            {
                use std::sync::atomic::{AtomicUsize, Ordering};

                // Print skipped pairs up front before launching concurrent streams.
                for g in &ref_groups {
                    for &q_idx in &g.skipped_queries {
                        done += 1;
                        let prefix = format!(
                            "{}-{}",
                            query_genomes[q_idx].name, ref_genomes[g.ref_idx].name
                        );
                        eprintln!("[{done}/{total_pairs}] Skipping existing {prefix}");
                    }
                }

                let active_groups: Vec<&RefGroup> = ref_groups
                    .iter()
                    .filter(|g| !g.needed_queries.is_empty())
                    .collect();

                if !active_groups.is_empty() {
                    let info = gecko_cuda::probe_cuda().map_err(|e| anyhow::anyhow!(e))?;
                    let free_vram = gecko_cuda::cuda_mem_info()
                        .map(|(free, _)| free)
                        .unwrap_or(info.vram_bytes);
                    let gpu_streams = choose_cuda_gpu_streams(
                        args.gpu_streams,
                        &query_genomes,
                        free_vram,
                        info.vram_bytes,
                    );
                    gecko_cuda::CudaScratchPool::set_max_idle(gpu_streams.max(4));

                    eprintln!(
                        "Backend: cuda ({}, SM {}.{}, {} stream{}, VRAM-resident reuse + async finalize/I/O; loaded {} genomes in {:.2}s)",
                        info.name,
                        info.sm_major,
                        info.sm_minor,
                        gpu_streams,
                        if gpu_streams == 1 { "" } else { "s" },
                        loaded_genome_count,
                        load_secs,
                    );

                    // Partition active groups into:
                    //  - multi-query refs (build ref index once, fan out concurrent query streams)
                    //  - single-query refs (run independent pairs concurrently)
                    let mut multi_query_groups: Vec<&RefGroup> = Vec::new();
                    let mut single_query_pairs: Vec<(usize, usize)> = Vec::new();
                    for g in active_groups {
                        if g.needed_queries.len() > 1 {
                            multi_query_groups.push(g);
                        } else {
                            single_query_pairs.push((g.needed_queries[0], g.ref_idx));
                        }
                    }
                    // Longest single-query pairs first to minimize multi-stream tail latency.
                    single_query_pairs.sort_by_key(|&(q_idx, r_idx)| {
                        std::cmp::Reverse(
                            query_genomes[q_idx]
                                .total_bases
                                .max(ref_genomes[r_idx].total_bases),
                        )
                    });

                    struct WriteJob {
                        q_idx: usize,
                        r_idx: usize,
                        raw: gecko_cuda::RawCudaResult,
                    }

                    let outdir = &args.outdir;
                    let formats_ref = &formats;
                    let config_ref = &config;
                    let q_genomes_ref = &query_genomes;
                    let r_genomes_ref = ref_genomes;
                    let q_files_ref = &query_files;
                    let r_files_ref = ref_files;
                    let done_counter = AtomicUsize::new(done);

                    std::thread::scope(|outer| -> Result<()> {
                        let (tx, rx) =
                            std::sync::mpsc::sync_channel::<WriteJob>((gpu_streams * 2).max(4));
                        let writer_handle = outer.spawn(move || -> Result<()> {
                            while let Ok(job) = rx.recv() {
                                let qg = &q_genomes_ref[job.q_idx];
                                let rg = &r_genomes_ref[job.r_idx];
                                let res = job.raw.finalize(qg, rg, config_ref);
                                let prefix = format!("{}-{}", qg.name, rg.name);
                                let q_fname = q_files_ref[job.q_idx]
                                    .file_name()
                                    .and_then(|s| s.to_str())
                                    .unwrap_or("");
                                let r_fname = r_files_ref[job.r_idx]
                                    .file_name()
                                    .and_then(|s| s.to_str())
                                    .unwrap_or("");
                                let meta = res.metadata(q_fname, r_fname, qg, rg, config_ref);
                                write_outputs(
                                    outdir,
                                    &prefix,
                                    formats_ref,
                                    qg,
                                    rg,
                                    &meta,
                                    &res.fragments,
                                    Some(&res.coverage),
                                )?;
                                let completed = done_counter.fetch_add(1, Ordering::Relaxed) + 1;
                                eprintln!(
                                    "[{completed}/{total_pairs}] {prefix}: {} fragments",
                                    res.fragments.len()
                                );
                            }
                            Ok(())
                        });

                        let gpu_result: Result<()> = (|| {
                            // 1. Multi-query reference groups: build one VRAM-resident ref index,
                            //    then run up to `gpu_streams` concurrent non-blocking query streams.
                            for g in multi_query_groups {
                                let r_idx = g.ref_idx;
                                let (mut cuda_ref, _info) = gecko_cuda::CudaPreparedRef::build(
                                    &r_genomes_ref[r_idx],
                                    config_ref,
                                )?;

                                let mut n_workers =
                                    if cuda_ref.supports_concurrent_queries() && gpu_streams > 1 {
                                        // Dynamically clamp workers against live post-index free VRAM.
                                        let max_q = g
                                            .needed_queries
                                            .iter()
                                            .map(|&qi| q_genomes_ref[qi].seq.len as u64)
                                            .max()
                                            .unwrap_or(0);
                                        let per_worker = if max_q < (4 << 20) {
                                            64u64 << 20
                                        } else {
                                            (700u64 << 20) + max_q / 2
                                        };
                                        let live_free = gecko_cuda::cuda_mem_info()
                                            .map(|(f, _)| f)
                                            .unwrap_or(free_vram);
                                        let vram_cap = ((live_free.saturating_sub(512 << 20))
                                            / per_worker.max(1))
                                        .max(1)
                                            as usize;
                                        gpu_streams.min(g.needed_queries.len()).min(vram_cap)
                                    } else {
                                        1
                                    };
                                if n_workers < 1 {
                                    n_workers = 1;
                                }

                                if n_workers == 1 {
                                    // Double-buffered async H2D prefetch: upload query[k+1] on a
                                    // non-blocking stream while GPU queries & extends query[k].
                                    let queries_slice = g.needed_queries.as_slice();
                                    let mut cur_uq = queries_slice.first().and_then(|&qi| {
                                        gecko_cuda::CudaUploadedQuery::upload_async(
                                            &q_genomes_ref[qi],
                                            config_ref.soft_mask,
                                        )
                                    });
                                    for (pos, &q_idx) in queries_slice.iter().enumerate() {
                                        let next_uq = queries_slice.get(pos + 1).and_then(|&nqi| {
                                            gecko_cuda::CudaUploadedQuery::upload_async(
                                                &q_genomes_ref[nqi],
                                                config_ref.soft_mask,
                                            )
                                        });
                                        let raw = if let Some(ref mut uq) = cur_uq {
                                            cuda_ref.query_uploaded_raw(
                                                uq,
                                                &q_genomes_ref[q_idx],
                                                config_ref,
                                            )?
                                        } else {
                                            cuda_ref.query_raw(&q_genomes_ref[q_idx], config_ref)?
                                        };
                                        drop(cur_uq);
                                        cur_uq = next_uq;
                                        tx.send(WriteJob { q_idx, r_idx, raw }).map_err(|_| {
                                            anyhow::anyhow!("output writer thread terminated early")
                                        })?;
                                    }
                                } else {
                                    let cuda_ref_shared = &cuda_ref;
                                    let next_idx = AtomicUsize::new(0);
                                    let queries_slice = g.needed_queries.as_slice();
                                    let worker_res: Result<()> = std::thread::scope(|s| {
                                        let mut handles = Vec::with_capacity(n_workers);
                                        for _ in 0..n_workers {
                                            let tx_w = tx.clone();
                                            let next_ref = &next_idx;
                                            handles.push(s.spawn(move || -> Result<()> {
                                                let mut ctx = gecko_cuda::CudaQueryContext::new()?;
                                                loop {
                                                    let pos =
                                                        next_ref.fetch_add(1, Ordering::Relaxed);
                                                    if pos >= queries_slice.len() {
                                                        break;
                                                    }
                                                    let q_idx = queries_slice[pos];
                                                    let raw = cuda_ref_shared.query_with_ctx_raw(
                                                        &mut ctx,
                                                        &q_genomes_ref[q_idx],
                                                        config_ref,
                                                    )?;
                                                    tx_w.send(WriteJob { q_idx, r_idx, raw })
                                                        .map_err(|_| {
                                                            anyhow::anyhow!(
                                                                "output writer thread terminated early"
                                                            )
                                                        })?;
                                                }
                                                Ok(())
                                            }));
                                        }
                                        let mut first_err: Option<anyhow::Error> = None;
                                        for h in handles {
                                            match h.join() {
                                                Ok(Ok(())) => {}
                                                Ok(Err(e)) if first_err.is_none() => {
                                                    first_err = Some(e)
                                                }
                                                Ok(Err(_)) => {}
                                                Err(_) if first_err.is_none() => {
                                                    first_err = Some(anyhow::anyhow!(
                                                        "CUDA worker thread panicked"
                                                    ))
                                                }
                                                Err(_) => {}
                                            }
                                        }
                                        if let Some(e) = first_err {
                                            Err(e)
                                        } else {
                                            Ok(())
                                        }
                                    });
                                    worker_res?;
                                }
                            }

                            // 2. Single-query reference pairs: overlap async query H2D upload with
                            //    ref index build, running multiple pairs concurrently when VRAM allows.
                            if !single_query_pairs.is_empty() {
                                let n_workers = if gpu_streams > 1 && single_query_pairs.len() > 1 {
                                    let max_ref_len = single_query_pairs
                                        .iter()
                                        .map(|&(_, r_idx)| r_genomes_ref[r_idx].seq.len as u64)
                                        .max()
                                        .unwrap_or(0);
                                    let max_q_len = single_query_pairs
                                        .iter()
                                        .map(|&(q_idx, _)| q_genomes_ref[q_idx].seq.len as u64)
                                        .max()
                                        .unwrap_or(0);
                                    let use_min = config_ref.use_minimizer_seeding(None);
                                    let est_ref_bytes = if use_min {
                                        max_ref_len.saturating_mul(6)
                                    } else {
                                        max_ref_len.saturating_mul(24)
                                    };
                                    let est_scratch = if max_q_len < (4 << 20) {
                                        64u64 << 20
                                    } else {
                                        700u64 << 20
                                    };
                                    let per_pair =
                                        est_ref_bytes.saturating_add(est_scratch).max(64 << 20);
                                    let live_free = gecko_cuda::cuda_mem_info()
                                        .map(|(f, _)| f)
                                        .unwrap_or(free_vram);
                                    let vram_cap =
                                        ((live_free.saturating_sub(1024 << 20)) / per_pair).max(1)
                                            as usize;
                                    gpu_streams.min(single_query_pairs.len()).min(vram_cap)
                                } else {
                                    1
                                };

                                if n_workers == 1 {
                                    for &(q_idx, r_idx) in &single_query_pairs {
                                        let mut uq = gecko_cuda::CudaUploadedQuery::upload_async(
                                            &q_genomes_ref[q_idx],
                                            config_ref.soft_mask,
                                        );
                                        let (mut cuda_ref, _info) =
                                            gecko_cuda::CudaPreparedRef::build(
                                                &r_genomes_ref[r_idx],
                                                config_ref,
                                            )?;
                                        let raw = if let Some(ref mut u) = uq {
                                            cuda_ref.query_uploaded_raw(
                                                u,
                                                &q_genomes_ref[q_idx],
                                                config_ref,
                                            )?
                                        } else {
                                            cuda_ref.query_raw(&q_genomes_ref[q_idx], config_ref)?
                                        };
                                        drop(uq);
                                        drop(cuda_ref);
                                        tx.send(WriteJob { q_idx, r_idx, raw }).map_err(|_| {
                                            anyhow::anyhow!("output writer thread terminated early")
                                        })?;
                                    }
                                } else {
                                    let next_idx = AtomicUsize::new(0);
                                    let pairs_slice = single_query_pairs.as_slice();
                                    let worker_res: Result<()> = std::thread::scope(|s| {
                                        let mut handles = Vec::with_capacity(n_workers);
                                        for _ in 0..n_workers {
                                            let tx_w = tx.clone();
                                            let next_ref = &next_idx;
                                            handles.push(s.spawn(move || -> Result<()> {
                                                loop {
                                                    let pos =
                                                        next_ref.fetch_add(1, Ordering::Relaxed);
                                                    if pos >= pairs_slice.len() {
                                                        break;
                                                    }
                                                    let (q_idx, r_idx) = pairs_slice[pos];
                                                    let (raw, _info) =
                                                        gecko_cuda::compare_cuda_raw(
                                                            &q_genomes_ref[q_idx],
                                                            &r_genomes_ref[r_idx],
                                                            config_ref,
                                                        )?;
                                                    tx_w.send(WriteJob { q_idx, r_idx, raw })
                                                        .map_err(|_| {
                                                            anyhow::anyhow!(
                                                                "output writer thread terminated early"
                                                            )
                                                        })?;
                                                }
                                                Ok(())
                                            }));
                                        }
                                        let mut first_err: Option<anyhow::Error> = None;
                                        for h in handles {
                                            match h.join() {
                                                Ok(Ok(())) => {}
                                                Ok(Err(e)) if first_err.is_none() => {
                                                    first_err = Some(e)
                                                }
                                                Ok(Err(_)) => {}
                                                Err(_) if first_err.is_none() => {
                                                    first_err = Some(anyhow::anyhow!(
                                                        "CUDA worker thread panicked"
                                                    ))
                                                }
                                                Err(_) => {}
                                            }
                                        }
                                        if let Some(e) = first_err {
                                            Err(e)
                                        } else {
                                            Ok(())
                                        }
                                    });
                                    worker_res?;
                                }
                            }

                            Ok(())
                        })();

                        drop(tx);
                        let writer_res = writer_handle
                            .join()
                            .map_err(|_| anyhow::anyhow!("output writer thread panicked"))?;
                        gpu_result?;
                        writer_res?;
                        Ok(())
                    })?;
                }
            }
            #[cfg(not(feature = "cuda"))]
            {
                bail!("CUDA backend not compiled in (rebuild with `--features cuda`)");
            }
        }
        SelectedBackend::Wgpu => {
            #[cfg(feature = "wgpu")]
            {
                for g in &ref_groups {
                    for &q_idx in &g.skipped_queries {
                        done += 1;
                        let prefix = format!(
                            "{}-{}",
                            query_genomes[q_idx].name, ref_genomes[g.ref_idx].name
                        );
                        eprintln!("[{done}/{total_pairs}] Skipping existing {prefix}");
                    }
                    if g.needed_queries.is_empty() {
                        continue;
                    }
                    let r_idx = g.ref_idx;
                    let (wgpu_ref, info) = gecko_wgpu::WgpuPreparedRef::build(
                        &ref_genomes[r_idx],
                        &config,
                        args.allow_software_gpu,
                    )?;
                    if !logged_backend {
                        eprintln!(
                            "Backend: wgpu ({}, {}, GPU-resident reference reuse; loaded {} genomes in {:.2}s)",
                            info.name, info.backend, loaded_genome_count, load_secs,
                        );
                        logged_backend = true;
                    }
                    for &q_idx in &g.needed_queries {
                        done += 1;
                        let prefix =
                            format!("{}-{}", query_genomes[q_idx].name, ref_genomes[r_idx].name);
                        let res = wgpu_ref.query(&query_genomes[q_idx], &config)?;
                        let q_fname = query_files[q_idx]
                            .file_name()
                            .and_then(|s| s.to_str())
                            .unwrap_or("");
                        let r_fname = ref_files[r_idx]
                            .file_name()
                            .and_then(|s| s.to_str())
                            .unwrap_or("");
                        let meta = res.metadata(
                            q_fname,
                            r_fname,
                            &query_genomes[q_idx],
                            &ref_genomes[r_idx],
                            &config,
                        );
                        write_outputs(
                            &args.outdir,
                            &prefix,
                            &formats,
                            &query_genomes[q_idx],
                            &ref_genomes[r_idx],
                            &meta,
                            &res.fragments,
                            Some(&res.coverage),
                        )?;
                        eprintln!(
                            "[{done}/{total_pairs}] {prefix}: {} fragments",
                            res.fragments.len()
                        );
                    }
                }
            }
            #[cfg(not(feature = "wgpu"))]
            {
                bail!("WGPU backend not compiled in (rebuild with `--features wgpu`)");
            }
        }
        SelectedBackend::Cpu => {
            enum CachedCpuRef {
                Exact(RefIndex, Option<Genome>),
                Minimizer(MinimizerIndex, Option<Genome>),
                None,
            }

            let use_min = config.use_minimizer_seeding(None);
            for g in &ref_groups {
                for &q_idx in &g.skipped_queries {
                    done += 1;
                    let prefix = format!(
                        "{}-{}",
                        query_genomes[q_idx].name, ref_genomes[g.ref_idx].name
                    );
                    eprintln!("[{done}/{total_pairs}] Skipping existing {prefix}");
                }
                if g.needed_queries.is_empty() {
                    continue;
                }
                let r_idx = g.ref_idx;
                if !logged_backend {
                    eprintln!(
                        "Backend: cpu ({} threads, reusable {}; loaded {} genomes in {:.2}s)",
                        rayon::current_num_threads(),
                        if use_min {
                            "MinimizerIndex"
                        } else {
                            "RefIndex"
                        },
                        loaded_genome_count,
                        load_secs,
                    );
                    logged_backend = true;
                }

                let cached_ref = if use_min
                    && MinimizerIndex::fits_in_budget(
                        &ref_genomes[r_idx],
                        config.word_length,
                        config.compare_reverse,
                        config.memory_budget,
                    ) {
                    let t_idx = Instant::now();
                    let idx = MinimizerIndex::build(
                        &ref_genomes[r_idx],
                        config.word_length,
                        config.freq_limit,
                        config.soft_mask,
                        false,
                    )?;
                    let idx_ms = t_idx.elapsed().as_secs_f64() * 1e3;
                    let t_rev = Instant::now();
                    let rev = if config.compare_reverse {
                        Some(ref_genomes[r_idx].reverse_complement())
                    } else {
                        None
                    };
                    if profile_enabled() {
                        eprintln!(
                            "[GECKO_PROFILE] all_vs_all_index ref={} mode=minimizer kept_entries={} heap_mib={:.2} index_ms={:.2} rev_ms={:.2}",
                            ref_genomes[r_idx].name,
                            idx.kept_entries,
                            idx.heap_bytes() as f64 / (1024.0 * 1024.0),
                            idx_ms,
                            t_rev.elapsed().as_secs_f64() * 1e3,
                        );
                    }
                    CachedCpuRef::Minimizer(idx, rev)
                } else if !use_min {
                    let spaced_mask = config.spaced_mask_2bit();
                    if RefIndex::fits_in_budget_with_mask(
                        &ref_genomes[r_idx],
                        config.word_length,
                        spaced_mask,
                        config.soft_mask,
                        config.compare_reverse,
                        config.memory_budget,
                    ) {
                        let t_idx = Instant::now();
                        let idx = RefIndex::build_with_mask(
                            &ref_genomes[r_idx],
                            config.word_length,
                            spaced_mask,
                            config.freq_limit,
                            config.soft_mask,
                        )?;
                        let idx_ms = t_idx.elapsed().as_secs_f64() * 1e3;
                        let t_rev = Instant::now();
                        let rev = if config.compare_reverse {
                            Some(ref_genomes[r_idx].reverse_complement())
                        } else {
                            None
                        };
                        if profile_enabled() {
                            eprintln!(
                                "[GECKO_PROFILE] all_vs_all_index ref={} mode=exact kept_entries={} heap_mib={:.2} index_ms={:.2} rev_ms={:.2}",
                                ref_genomes[r_idx].name,
                                idx.kept_entries,
                                idx.heap_bytes() as f64 / (1024.0 * 1024.0),
                                idx_ms,
                                t_rev.elapsed().as_secs_f64() * 1e3,
                            );
                        }
                        CachedCpuRef::Exact(idx, rev)
                    } else {
                        CachedCpuRef::None
                    }
                } else {
                    CachedCpuRef::None
                };

                for &q_idx in &g.needed_queries {
                    done += 1;
                    let prefix =
                        format!("{}-{}", query_genomes[q_idx].name, ref_genomes[r_idx].name);
                    let res = match &cached_ref {
                        CachedCpuRef::Exact(idx, rev) => compare_with_ref_index_with_coverage(
                            &query_genomes[q_idx],
                            &ref_genomes[r_idx],
                            idx,
                            rev.as_ref(),
                            &config,
                            config.collect_coverage,
                        )?,
                        CachedCpuRef::Minimizer(idx, rev) => {
                            compare_minimizer_streaming_with_coverage(
                                &query_genomes[q_idx],
                                &ref_genomes[r_idx],
                                idx,
                                rev.as_ref(),
                                &config,
                                config.collect_coverage,
                            )?
                        }
                        CachedCpuRef::None => compare_genomes(
                            &query_genomes[q_idx],
                            &ref_genomes[r_idx],
                            &config,
                            None,
                        )?,
                    };
                    let q_fname = query_files[q_idx]
                        .file_name()
                        .and_then(|s| s.to_str())
                        .unwrap_or("");
                    let r_fname = ref_files[r_idx]
                        .file_name()
                        .and_then(|s| s.to_str())
                        .unwrap_or("");
                    let meta = res.metadata(
                        q_fname,
                        r_fname,
                        &query_genomes[q_idx],
                        &ref_genomes[r_idx],
                        &config,
                    );
                    write_outputs(
                        &args.outdir,
                        &prefix,
                        &formats,
                        &query_genomes[q_idx],
                        &ref_genomes[r_idx],
                        &meta,
                        &res.fragments,
                        Some(&res.coverage),
                    )?;
                    eprintln!(
                        "[{done}/{total_pairs}] {prefix}: {} fragments",
                        res.fragments.len()
                    );
                }
            }
        }
    }

    eprintln!(
        "All-vs-all complete ({total_pairs} pairs) in {:.3}s (load {:.3}s, compute {:.3}s) -> {}",
        t0.elapsed().as_secs_f64(),
        load_secs,
        t_comp.elapsed().as_secs_f64(),
        args.outdir.display()
    );
    Ok(())
}

fn cmd_stats(args: StatsArgs) -> Result<()> {
    let ext = args
        .input
        .extension()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();

    if ext == "gidx" {
        let dict = KmerDict::load_from_path(&args.input)?;
        let st = dict.stats();
        if args.json {
            println!("{}", serde_json::to_string_pretty(&st)?);
        } else {
            println!("Dictionary : {}", args.input.display());
            println!("Word size  : {}", st.index_k);
            println!("Unique k-m : {}", st.unique_words);
            println!("Occurrences: {}", st.total_occurrences);
            println!("Max freq   : {}", st.max_frequency);
        }
        return Ok(());
    }

    let ff = load_frags_or_csv(&args.input)?;
    let n = ff.fragments.len();
    let fwd = ff.fragments.iter().filter(|f| f.strand == 'f').count();
    let rev = n - fwd;
    let total_len: u64 = ff.fragments.iter().map(|f| f.length).sum();
    let max_len = ff.fragments.iter().map(|f| f.length).max().unwrap_or(0);
    let min_len = ff.fragments.iter().map(|f| f.length).min().unwrap_or(0);
    let mean_len = if n > 0 {
        total_len as f64 / n as f64
    } else {
        0.0
    };
    let mean_sim = if n > 0 {
        ff.fragments
            .iter()
            .map(|f| f.similarity as f64)
            .sum::<f64>()
            / n as f64
    } else {
        0.0
    };

    if args.json {
        let obj = serde_json::json!({
            "file": args.input,
            "x_total": ff.x_total,
            "y_total": ff.y_total,
            "fragments": n,
            "forward": fwd,
            "reverse": rev,
            "min_length": min_len,
            "max_length": max_len,
            "mean_length": mean_len,
            "mean_similarity": mean_sim,
        });
        println!("{}", serde_json::to_string_pretty(&obj)?);
    } else {
        println!("File            : {}", args.input.display());
        println!("SeqX length     : {}", ff.x_total);
        println!("SeqY length     : {}", ff.y_total);
        println!("Fragments       : {} (fwd={}, rev={})", n, fwd, rev);
        println!(
            "Length (min/avg/max): {} / {:.1} / {}",
            min_len, mean_len, max_len
        );
        println!("Mean similarity : {:.2}%", mean_sim);
    }

    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn write_outputs(
    outdir: &Path,
    prefix: &str,
    formats: &BTreeSet<OutputFormat>,
    query: &Genome,
    reference: &Genome,
    meta: &ComparisonMetadata,
    fragments: &[Fragment],
    coverage: Option<&gecko_core::CoverageMatrix>,
) -> Result<()> {
    if formats.contains(&OutputFormat::Frags) {
        write_frags_path(
            outdir.join(format!("{prefix}.frags")),
            query.total_bases,
            reference.total_bases,
            fragments,
        )?;
    }
    if formats.contains(&OutputFormat::Inf) {
        write_inf_path(outdir.join(format!("{prefix}.frags.INF")), meta)?;
    }
    if formats.contains(&OutputFormat::Mat)
        && let Some(cov) = coverage
    {
        write_mat_path(outdir.join(format!("{prefix}.frags.MAT")), cov)?;
    }
    if formats.contains(&OutputFormat::Csv) {
        write_csv_path(outdir.join(format!("{prefix}.csv")), meta, fragments)?;
    }
    if formats.contains(&OutputFormat::Paf) {
        write_paf_path(
            outdir.join(format!("{prefix}.paf")),
            query,
            reference,
            fragments,
        )?;
    }
    if formats.contains(&OutputFormat::Blast) {
        write_blast_tabular_path(
            outdir.join(format!("{prefix}.blast.tsv")),
            query,
            reference,
            fragments,
        )?;
    }
    if formats.contains(&OutputFormat::Bedpe) {
        write_bedpe_path(
            outdir.join(format!("{prefix}.bedpe")),
            query,
            reference,
            fragments,
        )?;
    }
    if formats.contains(&OutputFormat::Jsonl) {
        write_jsonl_path(
            outdir.join(format!("{prefix}.jsonl")),
            query,
            reference,
            fragments,
        )?;
    }
    if formats.contains(&OutputFormat::Png) {
        let plot_opts = PlotOptions::default().with_genomes(query, reference);
        write_dotplot_png_path(
            outdir.join(format!("{prefix}.png")),
            query.total_bases,
            reference.total_bases,
            fragments,
            &plot_opts,
        )?;
    }
    Ok(())
}

fn cmd_plot(args: PlotArgs) -> Result<()> {
    let t0 = Instant::now();
    let ff = load_frags_or_csv(&args.input)?;

    let fragments: Vec<Fragment> = ff
        .fragments
        .into_iter()
        .filter(|f| {
            args.min_length.is_none_or(|ml| f.length >= ml)
                && args.min_similarity.is_none_or(|ms| f.similarity >= ms)
        })
        .collect();

    let mut opts = PlotOptions {
        width: args.width,
        height: args.height,
        line_width: args.line_width,
        color_mode: match args.color {
            PlotColorArg::Strand => ColorMode::Strand,
            PlotColorArg::Similarity => ColorMode::Similarity,
        },
        origin: match args.origin {
            PlotOriginArg::TopLeft => PlotOrigin::TopLeft,
            PlotOriginArg::BottomLeft => PlotOrigin::BottomLeft,
        },
        dark: args.dark,
        title: args.title,
        ..Default::default()
    };

    if let (Some(qp), Some(rp)) = (args.query.as_ref(), args.reference.as_ref()) {
        let q = Genome::from_fasta_path(qp)?;
        let r = Genome::from_fasta_path(rp)?;
        opts = opts.with_genomes(&q, &r);
    } else if opts.title.is_none() {
        let stem = args
            .input
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("GECKO Dotplot");
        opts.title = Some(stem.to_string());
    }

    if let Some(parent) = args.output.parent()
        && !parent.as_os_str().is_empty()
    {
        std::fs::create_dir_all(parent)?;
    }

    write_dotplot_png_path(&args.output, ff.x_total, ff.y_total, &fragments, &opts)?;
    eprintln!(
        "Rendered {} fragments ({}x{}) in {:.3}s -> {}",
        fragments.len(),
        opts.width,
        opts.height,
        t0.elapsed().as_secs_f64(),
        args.output.display()
    );
    Ok(())
}

fn cmd_synteny(args: SyntenyArgs) -> Result<()> {
    let t0 = Instant::now();
    let mut ff = load_frags_or_csv(&args.input)?;
    let (query, reference) = Genome::load_pair_parallel(&args.query, &args.reference)?;
    let cfg = gecko_core::SyntenyConfig {
        max_gap_x: args.max_gap_x,
        max_gap_y: args.max_gap_y,
        max_diag_drift: args.max_diag_drift,
        min_chain_score: args.min_chain_score,
        min_chain_bases: args.min_chain_bases,
        breakpoint_window_size: args.window_size,
        ..Default::default()
    };
    let syn = gecko_core::chain_synteny(&ff.fragments, &query, &reference, &cfg);
    if let Some(parent) = args.output.parent()
        && !parent.as_os_str().is_empty()
    {
        std::fs::create_dir_all(parent)?;
    }
    let json = serde_json::to_string_pretty(&syn)?;
    std::fs::write(&args.output, json)?;
    if let Some(ref frags_out) = args.out_frags {
        syn.apply_blocks_to_fragments(&mut ff.fragments);
        if let Some(parent) = frags_out.parent()
            && !parent.as_os_str().is_empty()
        {
            std::fs::create_dir_all(parent)?;
        }
        write_frags_path(frags_out, ff.x_total, ff.y_total, &ff.fragments)?;
    }
    let primary_cnt = syn.blocks.iter().filter(|b| b.is_primary).count();
    eprintln!(
        "Chained {} fragments -> {} synteny blocks ({} primary, {} secondary) and {} structural events in {:.3}s -> {}",
        ff.fragments.len(),
        syn.blocks.len(),
        primary_cnt,
        syn.blocks.len() - primary_cnt,
        syn.events.len(),
        t0.elapsed().as_secs_f64(),
        args.output.display()
    );
    Ok(())
}

fn load_frags_or_csv(path: &Path) -> Result<FragsFile> {
    let is_csv = path
        .extension()
        .and_then(|s| s.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("csv"));
    if is_csv {
        Ok(read_csv_path(path)?)
    } else {
        Ok(read_frags_path(path)?)
    }
}

fn parse_byte_size(s: &str) -> std::result::Result<usize, String> {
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
