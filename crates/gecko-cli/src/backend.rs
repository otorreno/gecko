//! Unified compute backend probing and dispatch (`auto | cuda | wgpu | cpu`).

use std::path::Path;
use std::time::Instant;

use anyhow::{Context, Result, bail};
use clap::ValueEnum;
use gecko_core::pipeline::{CompareConfig, CompareResult, compare_genomes};
use gecko_core::seq::Genome;

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum BackendArg {
    /// Prefer NVIDIA CUDA, then hardware WGPU (Vulkan/Metal/DX12), else fast AVX2 CPU.
    Auto,
    /// Native NVIDIA CUDA + CUB GPU backend (requires build with `--features cuda`).
    Cuda,
    /// Cross-vendor WGPU compute shader backend (Vulkan / Metal / DX12).
    Wgpu,
    /// Multi-threaded fast CPU backend (canonical Hash-CSR/Direct-CSR + AVX2 SIMD).
    Cpu,
}

impl std::fmt::Display for BackendArg {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            BackendArg::Auto => f.write_str("auto"),
            BackendArg::Cuda => f.write_str("cuda"),
            BackendArg::Wgpu => f.write_str("wgpu"),
            BackendArg::Cpu => f.write_str("cpu"),
        }
    }
}

pub struct BackendRunOutput {
    pub query: Genome,
    pub reference: Genome,
    pub result: CompareResult,
    pub backend_label: String,
    pub load_secs: f64,
    pub compute_secs: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SelectedBackend {
    Cuda,
    Wgpu,
    Cpu,
}

fn probe_cuda_info() -> std::result::Result<String, String> {
    #[cfg(feature = "cuda")]
    {
        gecko_cuda::probe_cuda().map(|info| {
            format!(
                "cuda ({}, SM {}.{}, {:.1} GB VRAM)",
                info.name,
                info.sm_major,
                info.sm_minor,
                info.vram_bytes as f64 / (1024.0 * 1024.0 * 1024.0)
            )
        })
    }
    #[cfg(not(feature = "cuda"))]
    {
        Err("not compiled in (rebuild with `cargo build --release --features cuda`)".to_string())
    }
}

fn probe_wgpu_info(allow_software: bool) -> std::result::Result<String, String> {
    #[cfg(feature = "wgpu")]
    {
        gecko_wgpu::probe_wgpu(allow_software).map(|info| {
            format!(
                "wgpu ({}, {}, software={})",
                info.name, info.backend, info.is_software
            )
        })
    }
    #[cfg(not(feature = "wgpu"))]
    {
        let _ = allow_software;
        Err("not compiled in (rebuild with `--features wgpu`)".to_string())
    }
}

fn cpu_label() -> String {
    let threads = rayon::current_num_threads();
    #[cfg(target_arch = "x86_64")]
    let simd = if is_x86_feature_detected!("avx2") {
        "AVX2"
    } else {
        "scalar"
    };
    #[cfg(not(target_arch = "x86_64"))]
    let simd = "portable";
    format!("cpu ({simd}, {threads} threads)")
}

/// Print all compiled and detected GECKO compute backends.
pub fn print_backends(allow_software_gpu: bool) {
    println!("GECKO compute backends:");
    match probe_cuda_info() {
        Ok(desc) => println!("  cuda : AVAILABLE - {desc}"),
        Err(msg) => println!("  cuda : unavailable - {msg}"),
    }
    match probe_wgpu_info(allow_software_gpu) {
        Ok(desc) => println!("  wgpu : AVAILABLE - {desc}"),
        Err(msg) => println!("  wgpu : unavailable - {msg}"),
    }
    println!("  cpu  : AVAILABLE - {}", cpu_label());
}

pub fn resolve_backend(
    requested: BackendArg,
    allow_software_gpu: bool,
    config: &CompareConfig,
    cache_dir: Option<&Path>,
) -> Result<SelectedBackend> {
    let cuda_eligible = cache_dir.is_none() && (8..=32).contains(&config.word_length);
    let wgpu_eligible = cuda_eligible && config.two_hit_window.is_none();
    match requested {
        BackendArg::Cpu => Ok(SelectedBackend::Cpu),
        BackendArg::Cuda => {
            if let Err(e) = probe_cuda_info() {
                bail!("CUDA backend requested but unavailable: {e}");
            }
            if !(8..=32).contains(&config.word_length) {
                bail!(
                    "CUDA backend requires word_length in 8..=32 (got {}); use --backend cpu",
                    config.word_length
                );
            }
            Ok(SelectedBackend::Cuda)
        }
        BackendArg::Wgpu => {
            if let Err(e) = probe_wgpu_info(allow_software_gpu) {
                bail!("WGPU backend requested but unavailable: {e}");
            }
            if !(8..=32).contains(&config.word_length) {
                bail!(
                    "WGPU backend requires word_length in 8..=32 (got {}); use --backend cpu",
                    config.word_length
                );
            }
            if config.two_hit_window.is_some() {
                bail!("--two-hit is currently supported on `--backend cpu` and `--backend cuda`");
            }
            Ok(SelectedBackend::Wgpu)
        }
        BackendArg::Auto => {
            if cuda_eligible && probe_cuda_info().is_ok() {
                return Ok(SelectedBackend::Cuda);
            }
            if wgpu_eligible && probe_wgpu_info(allow_software_gpu).is_ok() {
                return Ok(SelectedBackend::Wgpu);
            }
            Ok(SelectedBackend::Cpu)
        }
    }
}

/// Load FASTAs and execute pairwise comparison on the resolved backend.
pub fn run_compare_from_paths(
    query_path: &Path,
    ref_path: &Path,
    config: &CompareConfig,
    cache_dir: Option<&Path>,
    requested: BackendArg,
    allow_software_gpu: bool,
) -> Result<BackendRunOutput> {
    let prof = gecko_core::profile_enabled();
    let t_res = prof.then(Instant::now);
    let selected = resolve_backend(requested, allow_software_gpu, config, cache_dir)?;
    let resolve_ms = t_res.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);

    match selected {
        SelectedBackend::Cuda => {
            #[cfg(feature = "cuda")]
            {
                let t0 = Instant::now();
                let (query, reference, result, info) =
                    gecko_cuda::compare_cuda_paths_overlapped(query_path, ref_path, config)?;
                let total_compute = t0.elapsed().as_secs_f64();
                if prof {
                    eprintln!(
                        "[gecko-cuda-profile] cli_dispatch resolve_ms={resolve_ms:.2} total_comp_ms={:.2}",
                        total_compute * 1000.0
                    );
                }
                let label = format!(
                    "cuda ({}, SM {}.{})",
                    info.name, info.sm_major, info.sm_minor
                );
                Ok(BackendRunOutput {
                    query,
                    reference,
                    result,
                    backend_label: label,
                    load_secs: 0.0,
                    compute_secs: total_compute,
                })
            }
            #[cfg(not(feature = "cuda"))]
            {
                let _ = (prof, resolve_ms);
                bail!("CUDA backend not compiled in (rebuild with `--features cuda`)");
            }
        }
        SelectedBackend::Wgpu => {
            #[cfg(feature = "wgpu")]
            {
                let t0 = Instant::now();
                let (query, reference) = Genome::load_pair_parallel(query_path, ref_path)
                    .with_context(|| {
                        format!(
                            "failed to load FASTA inputs {} / {}",
                            query_path.display(),
                            ref_path.display()
                        )
                    })?;
                let load_secs = t0.elapsed().as_secs_f64();
                let t1 = Instant::now();
                let (result, info) =
                    gecko_wgpu::compare_wgpu(&query, &reference, config, allow_software_gpu)?;
                let compute_secs = t1.elapsed().as_secs_f64();
                let label = format!("wgpu ({}, {})", info.name, info.backend);
                Ok(BackendRunOutput {
                    query,
                    reference,
                    result,
                    backend_label: label,
                    load_secs,
                    compute_secs,
                })
            }
            #[cfg(not(feature = "wgpu"))]
            {
                let _ = (query_path, ref_path, config, allow_software_gpu);
                bail!("WGPU backend not compiled in (rebuild with `--features wgpu`)");
            }
        }
        SelectedBackend::Cpu => {
            let t0 = Instant::now();
            let (query, reference) = Genome::load_pair_parallel(query_path, ref_path)
                .with_context(|| {
                    format!(
                        "failed to load FASTA inputs {} / {}",
                        query_path.display(),
                        ref_path.display()
                    )
                })?;
            let load_secs = t0.elapsed().as_secs_f64();
            let t1 = Instant::now();
            let result = compare_genomes(&query, &reference, config, cache_dir)?;
            let compute_secs = t1.elapsed().as_secs_f64();
            Ok(BackendRunOutput {
                query,
                reference,
                result,
                backend_label: cpu_label(),
                load_secs,
                compute_secs,
            })
        }
    }
}

/// Prepare-once, query-many reference session spanning CUDA, WGPU, and CPU backends.
///
/// Used by MetaGECKO so a multi-genome reference database is indexed **once** (on GPU or CPU)
/// and reused across every streaming read batch and every metagenomic sample.
pub enum PreparedRefSession<'a> {
    #[cfg(feature = "cuda")]
    Cuda {
        session: Box<gecko_cuda::CudaPreparedRef<'a>>,
        label: String,
    },
    #[cfg(feature = "wgpu")]
    Wgpu {
        session: Box<gecko_wgpu::WgpuPreparedRef<'a>>,
        label: String,
    },
    CpuMinimizer {
        reference: &'a Genome,
        min_index: Box<gecko_core::minimizer::MinimizerIndex>,
        rev_ref: Option<Box<Genome>>,
        label: String,
    },
    CpuInMem {
        reference: &'a Genome,
        ref_index: Box<gecko_core::ref_index::RefIndex>,
        rev_ref: Option<Box<Genome>>,
        label: String,
    },
    CpuSlabFallback {
        reference: &'a Genome,
        label: String,
    },
}

impl<'a> PreparedRefSession<'a> {
    /// Prepare and index `reference` once on the selected backend (`auto | cuda | wgpu | cpu`).
    pub fn prepare(
        reference: &'a Genome,
        config: &CompareConfig,
        requested: BackendArg,
        allow_software_gpu: bool,
    ) -> Result<Self> {
        let selected = resolve_backend(requested, allow_software_gpu, config, None)?;
        match selected {
            SelectedBackend::Cuda => {
                #[cfg(feature = "cuda")]
                {
                    let (session, info) = gecko_cuda::CudaPreparedRef::build(reference, config)?;
                    let label = format!(
                        "cuda ({}, SM {}.{})",
                        info.name, info.sm_major, info.sm_minor
                    );
                    Ok(Self::Cuda {
                        session: Box::new(session),
                        label,
                    })
                }
                #[cfg(not(feature = "cuda"))]
                {
                    bail!("CUDA backend not compiled in (rebuild with `--features cuda`)");
                }
            }
            SelectedBackend::Wgpu => {
                #[cfg(feature = "wgpu")]
                {
                    let (session, info) =
                        gecko_wgpu::WgpuPreparedRef::build(reference, config, allow_software_gpu)?;
                    let label = format!("wgpu ({}, {})", info.name, info.backend);
                    Ok(Self::Wgpu {
                        session: Box::new(session),
                        label,
                    })
                }
                #[cfg(not(feature = "wgpu"))]
                {
                    let _ = allow_software_gpu;
                    bail!("WGPU backend not compiled in (rebuild with `--features wgpu`)");
                }
            }
            SelectedBackend::Cpu => {
                let forward_only = !config.compare_reverse
                    && config.freq_limit.saturating_mul(2) <= config.max_rep.max(1) as u64;
                if config.use_minimizer_seeding(None)
                    && gecko_core::minimizer::MinimizerIndex::fits_in_budget_with_mask(
                        reference,
                        config.word_length,
                        config.soft_mask,
                        config.compare_reverse,
                        config.memory_budget,
                    )
                {
                    let (min_index, rev_ref) = if config.compare_reverse {
                        let (idx_res, rev) = rayon::join(
                            || {
                                gecko_core::minimizer::MinimizerIndex::build(
                                    reference,
                                    config.word_length,
                                    config.freq_limit,
                                    config.soft_mask,
                                    forward_only,
                                )
                            },
                            || Some(Box::new(reference.reverse_complement())),
                        );
                        (idx_res?, rev)
                    } else {
                        (
                            gecko_core::minimizer::MinimizerIndex::build(
                                reference,
                                config.word_length,
                                config.freq_limit,
                                config.soft_mask,
                                forward_only,
                            )?,
                            None,
                        )
                    };
                    return Ok(Self::CpuMinimizer {
                        reference,
                        min_index: Box::new(min_index),
                        rev_ref,
                        label: format!("{} [minimizer]", cpu_label()),
                    });
                }

                let spaced_mask = config.spaced_mask_2bit();
                if gecko_core::ref_index::RefIndex::fits_in_budget_with_mask(
                    reference,
                    config.word_length,
                    spaced_mask,
                    config.soft_mask,
                    config.compare_reverse,
                    config.memory_budget,
                ) {
                    let (ref_index, rev_ref) = if config.compare_reverse {
                        let (idx_res, rev) = rayon::join(
                            || {
                                gecko_core::ref_index::RefIndex::build_with_mask_and_strand(
                                    reference,
                                    config.word_length,
                                    spaced_mask,
                                    config.freq_limit,
                                    config.soft_mask,
                                    forward_only,
                                )
                            },
                            || Some(Box::new(reference.reverse_complement())),
                        );
                        (idx_res?, rev)
                    } else {
                        (
                            gecko_core::ref_index::RefIndex::build_with_mask_and_strand(
                                reference,
                                config.word_length,
                                spaced_mask,
                                config.freq_limit,
                                config.soft_mask,
                                forward_only,
                            )?,
                            None,
                        )
                    };
                    Ok(Self::CpuInMem {
                        reference,
                        ref_index: Box::new(ref_index),
                        rev_ref,
                        label: cpu_label(),
                    })
                } else {
                    Ok(Self::CpuSlabFallback {
                        reference,
                        label: format!("{} [slab-streaming]", cpu_label()),
                    })
                }
            }
        }
    }

    pub fn backend_label(&self) -> &str {
        match self {
            #[cfg(feature = "cuda")]
            Self::Cuda { label, .. } => label,
            #[cfg(feature = "wgpu")]
            Self::Wgpu { label, .. } => label,
            Self::CpuMinimizer { label, .. }
            | Self::CpuInMem { label, .. }
            | Self::CpuSlabFallback { label, .. } => label,
        }
    }

    /// Query a metagenomic read batch against the prepared reference session.
    pub fn query_batch(&mut self, batch: &Genome, config: &CompareConfig) -> Result<CompareResult> {
        match self {
            #[cfg(feature = "cuda")]
            Self::Cuda { session, .. } => Ok(session.query(batch, config)?),
            #[cfg(feature = "wgpu")]
            Self::Wgpu { session, .. } => Ok(session.query(batch, config)?),
            Self::CpuMinimizer {
                reference,
                min_index,
                rev_ref,
                ..
            } => Ok(
                gecko_core::minimizer::compare_minimizer_streaming_with_coverage(
                    batch,
                    reference,
                    min_index,
                    rev_ref.as_deref(),
                    config,
                    config.collect_coverage,
                )?,
            ),
            Self::CpuInMem {
                reference,
                ref_index,
                rev_ref,
                ..
            } => Ok(gecko_core::pipeline::compare_with_ref_index_with_coverage(
                batch,
                reference,
                ref_index,
                rev_ref.as_deref(),
                config,
                config.collect_coverage,
            )?),
            Self::CpuSlabFallback { reference, .. } => {
                Ok(gecko_core::pipeline::compare_genomes_with_coverage(
                    batch,
                    reference,
                    config,
                    None,
                    config.collect_coverage,
                )?)
            }
        }
    }
}
