//! Zero-copy PyO3 + NumPy bindings for GECKO 2 (`gecko-core` + optional `gecko-cuda` / `gecko-wgpu`).

use std::path::PathBuf;
#[cfg(any(feature = "cuda-stub", feature = "wgpu"))]
use std::sync::{Arc, Mutex};

use gecko_core::formats::modern::resolve_local_coords;
use gecko_core::{
    BatchQueryResult, CoSyntenyConfig, CoSyntenyTensors, CompareConfig, CompareResult,
    CoordinateMap, GeckoError, Genome, PreparedReference, Scoring, SeedingMode, SpacedSeed,
    SpeciesRegistry, StructuralEvent, SyntenyBlock, SyntenyConfig, TargetWindowSpec,
    WarpAggregation, build_multi_species_genome_from_records, chain_synteny,
    chain_synteny_by_species, compare_genomes_with_coverage, compute_co_synteny_tensors,
    compute_diamond_insulation, load_multi_species_genome_from_fastas, summarize_contact_rupture,
};
use numpy::{
    IntoPyArray, PyArray1, PyArray2, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2,
    PyUntypedArrayMethods,
};
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyDict, PyList};

fn to_py_err(e: impl std::fmt::Display) -> PyErr {
    PyRuntimeError::new_err(e.to_string())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum RequestedBackend {
    Auto,
    Cpu,
    Gpu,
    Cuda,
    Wgpu,
}

impl RequestedBackend {
    fn parse(s: &str) -> PyResult<Self> {
        match s.to_ascii_lowercase().as_str() {
            "auto" => Ok(Self::Auto),
            "cpu" => Ok(Self::Cpu),
            "gpu" => Ok(Self::Gpu),
            "cuda" => Ok(Self::Cuda),
            "wgpu" => Ok(Self::Wgpu),
            other => Err(PyValueError::new_err(format!(
                "invalid backend '{other}' (expected 'auto', 'cpu', 'gpu', 'cuda', or 'wgpu')"
            ))),
        }
    }
}

fn cpu_device_label() -> String {
    let threads = std::thread::available_parallelism()
        .map(std::num::NonZeroUsize::get)
        .unwrap_or(1);
    format!("CPU ({threads} threads)")
}

#[cfg(feature = "wgpu")]
fn wgpu_supports_config(cfg: &CompareConfig) -> bool {
    cfg.max_transitions == 0 && cfg.two_hit_window.is_none() && (8..=32).contains(&cfg.word_length)
}

fn compare_with_backend(
    query: &Genome,
    reference: &Genome,
    cfg: &CompareConfig,
    req: RequestedBackend,
    allow_software_gpu: bool,
) -> gecko_core::Result<(CompareResult, &'static str, String)> {
    #[cfg(not(feature = "wgpu"))]
    let _ = allow_software_gpu;

    match req {
        RequestedBackend::Cpu => {
            let res = compare_genomes_with_coverage(query, reference, cfg, None, false)?;
            Ok((res, "cpu", cpu_device_label()))
        }
        RequestedBackend::Cuda => {
            #[cfg(feature = "cuda-stub")]
            {
                let (res, info) = gecko_cuda::compare_cuda(query, reference, cfg)?;
                let dev = format!("{} (sm_{}.{})", info.name, info.sm_major, info.sm_minor);
                Ok((res, "cuda", dev))
            }
            #[cfg(not(feature = "cuda-stub"))]
            {
                Err(GeckoError::InvalidParameter(
                    "gecko_py was built without CUDA support (rebuild with `--features cuda`)"
                        .into(),
                ))
            }
        }
        RequestedBackend::Wgpu => {
            #[cfg(feature = "wgpu")]
            {
                if !wgpu_supports_config(cfg) {
                    return Err(GeckoError::InvalidParameter(
                        "WGPU backend requires word_length in 8..=32, transitions=0, and two_hit=None"
                            .into(),
                    ));
                }
                let (res, info) =
                    gecko_wgpu::compare_wgpu(query, reference, cfg, allow_software_gpu)?;
                let dev = format!("{} ({})", info.name, info.backend);
                Ok((res, "wgpu", dev))
            }
            #[cfg(not(feature = "wgpu"))]
            {
                Err(GeckoError::InvalidParameter(
                    "gecko_py was built without WGPU support (rebuild with `--features wgpu`)"
                        .into(),
                ))
            }
        }
        RequestedBackend::Gpu => {
            #[cfg(feature = "cuda-stub")]
            {
                if gecko_cuda::probe_cuda().is_ok() {
                    let (res, info) = gecko_cuda::compare_cuda(query, reference, cfg)?;
                    let dev = format!("{} (sm_{}.{})", info.name, info.sm_major, info.sm_minor);
                    return Ok((res, "cuda", dev));
                }
            }
            #[cfg(feature = "wgpu")]
            {
                if wgpu_supports_config(cfg) && gecko_wgpu::probe_wgpu(allow_software_gpu).is_ok() {
                    let (res, info) =
                        gecko_wgpu::compare_wgpu(query, reference, cfg, allow_software_gpu)?;
                    let dev = format!("{} ({})", info.name, info.backend);
                    return Ok((res, "wgpu", dev));
                }
            }
            Err(GeckoError::InvalidParameter(
                "no compatible GPU backend available (build gecko_py with `--features cuda` or `--features wgpu`)"
                    .into(),
            ))
        }
        RequestedBackend::Auto => {
            #[cfg(feature = "cuda-stub")]
            {
                if gecko_cuda::probe_cuda().is_ok()
                    && let Ok((res, info)) = gecko_cuda::compare_cuda(query, reference, cfg)
                {
                    let dev = format!("{} (sm_{}.{})", info.name, info.sm_major, info.sm_minor);
                    return Ok((res, "cuda", dev));
                }
            }
            #[cfg(feature = "wgpu")]
            {
                if wgpu_supports_config(cfg)
                    && gecko_wgpu::probe_wgpu(allow_software_gpu).is_ok()
                    && let Ok((res, info)) =
                        gecko_wgpu::compare_wgpu(query, reference, cfg, allow_software_gpu)
                {
                    let dev = format!("{} ({})", info.name, info.backend);
                    return Ok((res, "wgpu", dev));
                }
            }
            let res = compare_genomes_with_coverage(query, reference, cfg, None, false)?;
            Ok((res, "cpu", cpu_device_label()))
        }
    }
}

fn extract_seq_bytes(obj: &Bound<'_, PyAny>) -> PyResult<Vec<u8>> {
    if let Ok(b) = obj.downcast::<PyBytes>() {
        return Ok(b.as_bytes().to_vec());
    }
    if let Ok(s) = obj.extract::<&str>() {
        return Ok(s.as_bytes().to_vec());
    }
    if let Ok(v) = obj.extract::<Vec<u8>>() {
        return Ok(v);
    }
    Err(PyValueError::new_err(
        "DNA sequence must be bytes, str, or uint8 sequence",
    ))
}

#[allow(clippy::too_many_arguments)]
fn build_compare_config(
    word_length: usize,
    spaced_seed: Option<&str>,
    min_length: u64,
    min_similarity: f32,
    freq_limit: u64,
    max_rep: usize,
    soft_mask: bool,
    compare_reverse: bool,
    transitions: u8,
    transition_penalty: Option<i64>,
    two_hit: Option<u32>,
    memory_budget: usize,
    seeding: &str,
    xdrop: Option<i64>,
) -> PyResult<CompareConfig> {
    let sp = match spaced_seed {
        Some(spec) => Some(SpacedSeed::parse(spec).map_err(to_py_err)?),
        None => None,
    };
    let eff_wl = sp.as_ref().map_or(word_length, |s| s.span);
    let seeding_mode = match seeding.to_ascii_lowercase().as_str() {
        "auto" => SeedingMode::Auto,
        "exact" => SeedingMode::Exact,
        "minimizer" => SeedingMode::Minimizer,
        other => {
            return Err(PyValueError::new_err(format!(
                "invalid seeding mode '{other}' (expected 'auto', 'exact', or 'minimizer')"
            )));
        }
    };
    let mut scoring = Scoring::default();
    if let Some(tp) = transition_penalty {
        scoring.transition_penalty = tp;
    }
    scoring.xdrop = xdrop;
    let cfg = CompareConfig {
        min_length,
        min_similarity,
        word_length: eff_wl,
        spaced_seed: sp,
        freq_limit,
        max_rep,
        fixed_length: true,
        soft_mask,
        memory_budget,
        compare_reverse,
        scoring,
        seeding_mode,
        two_hit_window: two_hit,
        max_transitions: transitions,
        collect_coverage: false,
    };
    cfg.validate().map_err(to_py_err)?;
    Ok(cfg)
}

fn block_to_pydict<'py>(py: Python<'py>, b: &SyntenyBlock) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("id", b.id)?;
    d.set_item("seq_x", b.seq_x)?;
    d.set_item("seq_y", b.seq_y)?;
    d.set_item("query_id", &b.query_id)?;
    d.set_item("target_id", &b.target_id)?;
    d.set_item("q_start", b.q_start)?;
    d.set_item("q_end", b.q_end)?;
    d.set_item("t_start", b.t_start)?;
    d.set_item("t_end", b.t_end)?;
    d.set_item("strand", b.strand.to_string())?;
    d.set_item("num_frags", b.frag_indices.len())?;
    d.set_item("total_bases", b.total_bases)?;
    d.set_item("total_ident", b.total_ident)?;
    d.set_item("total_score", b.total_score)?;
    d.set_item("mean_identity", b.mean_identity)?;
    d.set_item("is_primary", b.is_primary)?;
    Ok(d)
}

fn event_to_pydict<'py>(py: Python<'py>, e: &StructuralEvent) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("id", e.id)?;
    d.set_item("kind", e.kind.as_str())?;
    d.set_item("seq_x", e.seq_x)?;
    d.set_item("query_id", &e.query_id)?;
    d.set_item("q_start", e.q_start)?;
    d.set_item("q_end", e.q_end)?;
    d.set_item("left_block", e.left_block)?;
    d.set_item("right_block", e.right_block)?;
    d.set_item("left_target_id", e.left_target_id.as_deref())?;
    d.set_item("left_t_pos", e.left_t_pos)?;
    d.set_item("left_strand", e.left_strand.map(|c| c.to_string()))?;
    d.set_item("right_target_id", e.right_target_id.as_deref())?;
    d.set_item("right_t_pos", e.right_t_pos)?;
    d.set_item("right_strand", e.right_strand.map(|c| c.to_string()))?;
    d.set_item("delta_q", e.delta_q)?;
    d.set_item("delta_t", e.delta_t)?;
    d.set_item("net_indel", e.net_indel)?;
    d.set_item("window_q_start", e.window_q_start)?;
    d.set_item("window_q_end", e.window_q_end)?;
    Ok(d)
}

fn tensors_to_pydict<'py>(py: Python<'py>, t: CoSyntenyTensors) -> PyResult<Bound<'py, PyDict>> {
    let n = t.n_bins;
    let d = PyDict::new(py);
    d.set_item("query_id", t.query_id)?;
    d.set_item("query_len", t.query_len)?;
    d.set_item("bin_size", t.bin_size)?;
    d.set_item("n_bins", n)?;
    d.set_item("num_species", t.num_species)?;

    // Zero-copy 1D NumPy arrays (Vec<T> ownership moved directly to NumPy).
    d.set_item(
        "direct_conservation",
        t.direct_conservation.into_pyarray(py),
    )?;
    d.set_item("phylo_conservation", t.phylo_conservation.into_pyarray(py))?;
    d.set_item("mean_identity", t.mean_identity.into_pyarray(py))?;
    d.set_item("copy_number", t.copy_number.into_pyarray(py))?;
    d.set_item("synteny_coverage", t.synteny_coverage.into_pyarray(py))?;
    d.set_item("breakpoint_density", t.breakpoint_density.into_pyarray(py))?;
    d.set_item(
        "mean_block_span_log10",
        t.mean_block_span_log10.into_pyarray(py),
    )?;
    d.set_item("insulation_score", t.insulation_score.into_pyarray(py))?;

    // Zero-copy 2D NumPy arrays reshaped to (n_bins, n_bins).
    d.set_item(
        "co_synteny",
        PyArray1::from_vec(py, t.co_synteny)
            .reshape([n, n])
            .map_err(to_py_err)?,
    )?;
    d.set_item(
        "same_chrom_linked",
        PyArray1::from_vec(py, t.same_chrom_linked)
            .reshape([n, n])
            .map_err(to_py_err)?,
    )?;
    d.set_item(
        "breakpoint_separation",
        PyArray1::from_vec(py, t.breakpoint_separation)
            .reshape([n, n])
            .map_err(to_py_err)?,
    )?;
    d.set_item(
        "distance_stability",
        PyArray1::from_vec(py, t.distance_stability)
            .reshape([n, n])
            .map_err(to_py_err)?,
    )?;
    d.set_item(
        "orientation_conserved",
        PyArray1::from_vec(py, t.orientation_conserved)
            .reshape([n, n])
            .map_err(to_py_err)?,
    )?;
    d.set_item(
        "pair_species_support",
        PyArray1::from_vec(py, t.pair_species_support)
            .reshape([n, n])
            .map_err(to_py_err)?,
    )?;
    Ok(d)
}

fn parse_warp_agg(s: &str) -> PyResult<WarpAggregation> {
    match s.to_ascii_lowercase().as_str() {
        "mean" => Ok(WarpAggregation::Mean),
        "sum" => Ok(WarpAggregation::Sum),
        "max" => Ok(WarpAggregation::Max),
        other => Err(PyValueError::new_err(format!(
            "invalid warp aggregation '{other}' (expected 'mean', 'sum', or 'max')"
        ))),
    }
}

fn parse_target_windows(windows: &Bound<'_, PyAny>) -> PyResult<Vec<TargetWindowSpec>> {
    let mut specs = Vec::new();
    for item in windows.try_iter()? {
        let item = item?;
        if item.len()? != 3 {
            return Err(PyValueError::new_err(
                "each target window must be a 3-tuple (seq_y, t_win_start, t_num_bins)",
            ));
        }
        specs.push(TargetWindowSpec {
            seq_y: item.get_item(0)?.extract()?,
            t_win_start: item.get_item(1)?.extract()?,
            t_num_bins: item.get_item(2)?.extract()?,
        });
    }
    Ok(specs)
}

/// Native piecewise linear coordinate warper for projecting 1D genomic tracks and 2D chromatin
/// contact maps across structural rearrangements.
#[pyclass(name = "CoordinateWarper")]
pub struct PyCoordinateWarper {
    inner: CoordinateMap,
}

#[pymethods]
impl PyCoordinateWarper {
    #[getter]
    fn seq_x(&self) -> u64 {
        self.inner.seq_x
    }

    #[getter]
    fn num_segments(&self) -> usize {
        self.inner.num_segments()
    }

    /// Map a single 0-based query coordinate -> `(seq_y, t_pos, strand, block_id)` or `None`.
    fn map_point(&self, q_pos: u64) -> Option<(u64, u64, String, u32)> {
        self.inner
            .map_point(q_pos)
            .map(|mp| (mp.seq_y, mp.t_pos, mp.strand.to_string(), mp.block_id))
    }

    /// Map `q_num_bins` bin centers to target bin indices (`-1` where unmapped).
    #[allow(clippy::too_many_arguments)]
    fn map_bins<'py>(
        &self,
        py: Python<'py>,
        q_num_bins: usize,
        q_win_start: u64,
        bin_size: u64,
        t_seq: u64,
        t_win_start: u64,
        t_num_bins: usize,
    ) -> Bound<'py, PyArray1<i32>> {
        let m = self.inner.map_bins(
            q_num_bins,
            q_win_start,
            bin_size,
            t_seq,
            t_win_start,
            t_num_bins,
        );
        m.into_pyarray(py)
    }

    /// Map `q_num_bins` bin centers across multiple target chromosomes/windows
    /// `[(seq_y, t_win_start, t_num_bins), ...]`, preserving translocation partner arms.
    /// Returns dict with `window_idx`, `local_bin`, `global_bin` (`i32`), and `strand` (`u8`).
    fn map_bins_multi<'py>(
        &self,
        py: Python<'py>,
        q_num_bins: usize,
        q_win_start: u64,
        bin_size: u64,
        windows: &Bound<'_, PyAny>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let specs = parse_target_windows(windows)?;
        let mapped = self
            .inner
            .map_bins_multi(q_num_bins, q_win_start, bin_size, &specs);
        let mut window_idx = Vec::with_capacity(mapped.len());
        let mut local_bin = Vec::with_capacity(mapped.len());
        let mut global_bin = Vec::with_capacity(mapped.len());
        let mut strand = Vec::with_capacity(mapped.len());
        for m in mapped {
            window_idx.push(m.window_idx);
            local_bin.push(m.local_bin);
            global_bin.push(m.global_bin);
            strand.push(m.strand as u8);
        }
        let d = PyDict::new(py);
        d.set_item("window_idx", window_idx.into_pyarray(py))?;
        d.set_item("local_bin", local_bin.into_pyarray(py))?;
        d.set_item("global_bin", global_bin.into_pyarray(py))?;
        d.set_item("strand", strand.into_pyarray(py))?;
        Ok(d)
    }

    /// Warp a 1D float32 track from query coordinates into target coordinates.
    /// Supports `agg` in `{"mean", "sum", "max"}`. Returns `(warped_1d, mapped_mask_u8)`.
    #[pyo3(signature = (q_track, q_win_start, bin_size, t_seq, t_win_start, t_num_bins, agg="mean"))]
    #[allow(clippy::too_many_arguments, clippy::type_complexity)]
    fn warp_1d_track<'py>(
        &self,
        py: Python<'py>,
        q_track: PyReadonlyArray1<'py, f32>,
        q_win_start: u64,
        bin_size: u64,
        t_seq: u64,
        t_win_start: u64,
        t_num_bins: usize,
        agg: &str,
    ) -> PyResult<(Bound<'py, PyArray1<f32>>, Bound<'py, PyArray1<u8>>)> {
        let agg_mode = parse_warp_agg(agg)?;
        let slice = q_track.as_slice().map_err(to_py_err)?;
        let (warped, mask, _) = self.inner.warp_1d_track_with_agg(
            slice,
            q_win_start,
            bin_size,
            t_seq,
            t_win_start,
            t_num_bins,
            agg_mode,
        );
        Ok((warped.into_pyarray(py), mask.into_pyarray(py)))
    }

    /// Warp paired stranded (`+` / `-`) 1D float32 tracks from query coordinates into target
    /// coordinates, automatically swapping `+ <-> -` across inverted (`'-'`) synteny blocks and
    /// returning `(t_plus, t_minus, mapped_mask_u8, copy_multiplicity_u32)`.
    #[pyo3(signature = (
        q_plus,
        q_minus,
        q_win_start,
        bin_size,
        t_seq,
        t_win_start,
        t_num_bins,
        agg="mean",
        minus_bp_roll=false
    ))]
    #[allow(clippy::too_many_arguments, clippy::type_complexity)]
    fn warp_stranded_1d_tracks<'py>(
        &self,
        py: Python<'py>,
        q_plus: PyReadonlyArray1<'py, f32>,
        q_minus: PyReadonlyArray1<'py, f32>,
        q_win_start: u64,
        bin_size: u64,
        t_seq: u64,
        t_win_start: u64,
        t_num_bins: usize,
        agg: &str,
        minus_bp_roll: bool,
    ) -> PyResult<(
        Bound<'py, PyArray1<f32>>,
        Bound<'py, PyArray1<f32>>,
        Bound<'py, PyArray1<u8>>,
        Bound<'py, PyArray1<u32>>,
    )> {
        let agg_mode = parse_warp_agg(agg)?;
        let p_slice = q_plus.as_slice().map_err(to_py_err)?;
        let m_slice = q_minus.as_slice().map_err(to_py_err)?;
        if p_slice.len() != m_slice.len() {
            return Err(PyValueError::new_err(
                "q_plus and q_minus must have identical lengths",
            ));
        }
        let (tp, tm, mask, mult) = self.inner.warp_stranded_1d_tracks(
            p_slice,
            m_slice,
            q_win_start,
            bin_size,
            t_seq,
            t_win_start,
            t_num_bins,
            agg_mode,
            minus_bp_roll,
        );
        Ok((
            tp.into_pyarray(py),
            tm.into_pyarray(py),
            mask.into_pyarray(py),
            mult.into_pyarray(py),
        ))
    }

    /// Warp a square 2D float32 contact map `(q_n, q_n)` from rearranged query coordinates into
    /// target coordinates `(t_n, t_n)`. Supports `agg` in `{"mean", "sum", "max"}`.
    /// Returns `(warped_2d, mapped_mask_2d, q_to_t_bin)`.
    #[pyo3(signature = (q_contact, q_win_start, bin_size, t_seq, t_win_start, t_n, agg="mean"))]
    #[allow(clippy::too_many_arguments, clippy::type_complexity)]
    fn warp_2d_contact_map<'py>(
        &self,
        py: Python<'py>,
        q_contact: PyReadonlyArray2<'py, f32>,
        q_win_start: u64,
        bin_size: u64,
        t_seq: u64,
        t_win_start: u64,
        t_n: usize,
        agg: &str,
    ) -> PyResult<(
        Bound<'py, PyArray2<f32>>,
        Bound<'py, PyArray2<u8>>,
        Bound<'py, PyArray1<i32>>,
    )> {
        let agg_mode = parse_warp_agg(agg)?;
        let shape = q_contact.shape();
        if shape.len() != 2 || shape[0] != shape[1] {
            return Err(PyValueError::new_err(
                "q_contact must be a square 2D float32 array (q_n, q_n)",
            ));
        }
        let q_n = shape[0];
        let slice = q_contact.as_slice().map_err(to_py_err)?;
        let (warped, mask, _, bin_map) = self.inner.warp_2d_contact_map_with_agg(
            slice,
            q_n,
            q_win_start,
            bin_size,
            t_seq,
            t_win_start,
            t_n,
            agg_mode,
        );
        let w2 = PyArray1::from_vec(py, warped)
            .reshape([t_n, t_n])
            .map_err(to_py_err)?;
        let m2 = PyArray1::from_vec(py, mask)
            .reshape([t_n, t_n])
            .map_err(to_py_err)?;
        Ok((w2, m2, bin_map.into_pyarray(py)))
    }

    /// Warp a square 2D float32 contact map `(q_n, q_n)` across multiple target chromosomes/windows
    /// `[(seq_y, t_win_start, t_num_bins), ...]`, preserving both cis and trans contacts.
    /// Returns dict with `warped`, `mapped_mask`, `multiplicity`, `window_idx`, `local_bin`,
    /// `global_bin`, and `strand`.
    #[pyo3(signature = (q_contact, q_win_start, bin_size, windows, agg="mean"))]
    fn warp_2d_contact_map_multi<'py>(
        &self,
        py: Python<'py>,
        q_contact: PyReadonlyArray2<'py, f32>,
        q_win_start: u64,
        bin_size: u64,
        windows: &Bound<'_, PyAny>,
        agg: &str,
    ) -> PyResult<Bound<'py, PyDict>> {
        let agg_mode = parse_warp_agg(agg)?;
        let specs = parse_target_windows(windows)?;
        let shape = q_contact.shape();
        if shape.len() != 2 || shape[0] != shape[1] {
            return Err(PyValueError::new_err(
                "q_contact must be a square 2D float32 array (q_n, q_n)",
            ));
        }
        let q_n = shape[0];
        let slice = q_contact.as_slice().map_err(to_py_err)?;
        let total_t: usize = specs.iter().map(|w| w.t_num_bins).sum();
        let (warped, mask, mult, mapped) = self.inner.warp_2d_contact_map_multi(
            slice,
            q_n,
            q_win_start,
            bin_size,
            &specs,
            agg_mode,
        );
        let mut window_idx = Vec::with_capacity(mapped.len());
        let mut local_bin = Vec::with_capacity(mapped.len());
        let mut global_bin = Vec::with_capacity(mapped.len());
        let mut strand = Vec::with_capacity(mapped.len());
        for m in mapped {
            window_idx.push(m.window_idx);
            local_bin.push(m.local_bin);
            global_bin.push(m.global_bin);
            strand.push(m.strand as u8);
        }
        let d = PyDict::new(py);
        d.set_item(
            "warped",
            PyArray1::from_vec(py, warped)
                .reshape([total_t, total_t])
                .map_err(to_py_err)?,
        )?;
        d.set_item(
            "mapped_mask",
            PyArray1::from_vec(py, mask)
                .reshape([total_t, total_t])
                .map_err(to_py_err)?,
        )?;
        d.set_item(
            "multiplicity",
            PyArray1::from_vec(py, mult)
                .reshape([total_t, total_t])
                .map_err(to_py_err)?,
        )?;
        d.set_item("window_idx", window_idx.into_pyarray(py))?;
        d.set_item("local_bin", local_bin.into_pyarray(py))?;
        d.set_item("global_bin", global_bin.into_pyarray(py))?;
        d.set_item("strand", strand.into_pyarray(py))?;
        Ok(d)
    }
}

#[allow(clippy::large_enum_variant)]
enum PyPreparedEngine {
    Cpu(Box<PreparedReference>),
    #[cfg(feature = "cuda-stub")]
    Cuda {
        prepared: Mutex<gecko_cuda::CudaOwnedPreparedRef>,
        reference: Arc<Genome>,
        species: SpeciesRegistry,
        config: CompareConfig,
    },
    #[cfg(feature = "wgpu")]
    Wgpu {
        prepared: Mutex<gecko_wgpu::WgpuOwnedPreparedRef>,
        reference: Arc<Genome>,
        species: SpeciesRegistry,
        config: CompareConfig,
    },
}

impl PyPreparedEngine {
    fn build(
        genome: Genome,
        species: SpeciesRegistry,
        mut config: CompareConfig,
        req: RequestedBackend,
        allow_software_gpu: bool,
    ) -> gecko_core::Result<(Self, &'static str, String)> {
        config.validate()?;
        config.collect_coverage = false;
        #[cfg(not(feature = "wgpu"))]
        let _ = allow_software_gpu;

        match req {
            RequestedBackend::Cpu => {
                let prep = PreparedReference::build(genome, species, config)?;
                Ok((Self::Cpu(Box::new(prep)), "cpu", cpu_device_label()))
            }
            RequestedBackend::Cuda => {
                #[cfg(feature = "cuda-stub")]
                {
                    let arc = Arc::new(genome);
                    let (cuda_ref, info) =
                        gecko_cuda::CudaOwnedPreparedRef::build(Arc::clone(&arc), &config)?;
                    let dev = format!("{} (sm_{}.{})", info.name, info.sm_major, info.sm_minor);
                    Ok((
                        Self::Cuda {
                            prepared: Mutex::new(cuda_ref),
                            reference: arc,
                            species,
                            config,
                        },
                        "cuda",
                        dev,
                    ))
                }
                #[cfg(not(feature = "cuda-stub"))]
                {
                    let _ = (genome, species, config);
                    Err(GeckoError::InvalidParameter(
                        "gecko_py was built without CUDA support (rebuild with `--features cuda`)"
                            .into(),
                    ))
                }
            }
            RequestedBackend::Wgpu => {
                #[cfg(feature = "wgpu")]
                {
                    if !wgpu_supports_config(&config) {
                        return Err(GeckoError::InvalidParameter(
                            "WGPU backend requires word_length in 8..=32, transitions=0, and two_hit=None"
                                .into(),
                        ));
                    }
                    let arc = Arc::new(genome);
                    let (wgpu_ref, info) = gecko_wgpu::WgpuOwnedPreparedRef::build(
                        Arc::clone(&arc),
                        &config,
                        allow_software_gpu,
                    )?;
                    let dev = format!("{} ({})", info.name, info.backend);
                    Ok((
                        Self::Wgpu {
                            prepared: Mutex::new(wgpu_ref),
                            reference: arc,
                            species,
                            config,
                        },
                        "wgpu",
                        dev,
                    ))
                }
                #[cfg(not(feature = "wgpu"))]
                {
                    let _ = (genome, species, config);
                    Err(GeckoError::InvalidParameter(
                        "gecko_py was built without WGPU support (rebuild with `--features wgpu`)"
                            .into(),
                    ))
                }
            }
            RequestedBackend::Gpu => {
                #[cfg(feature = "cuda-stub")]
                {
                    if gecko_cuda::probe_cuda().is_ok() {
                        let arc = Arc::new(genome);
                        let (cuda_ref, info) =
                            gecko_cuda::CudaOwnedPreparedRef::build(Arc::clone(&arc), &config)?;
                        let dev = format!("{} (sm_{}.{})", info.name, info.sm_major, info.sm_minor);
                        return Ok((
                            Self::Cuda {
                                prepared: Mutex::new(cuda_ref),
                                reference: arc,
                                species,
                                config,
                            },
                            "cuda",
                            dev,
                        ));
                    }
                }
                #[cfg(feature = "wgpu")]
                {
                    if wgpu_supports_config(&config)
                        && gecko_wgpu::probe_wgpu(allow_software_gpu).is_ok()
                    {
                        let arc = Arc::new(genome);
                        let (wgpu_ref, info) = gecko_wgpu::WgpuOwnedPreparedRef::build(
                            Arc::clone(&arc),
                            &config,
                            allow_software_gpu,
                        )?;
                        let dev = format!("{} ({})", info.name, info.backend);
                        return Ok((
                            Self::Wgpu {
                                prepared: Mutex::new(wgpu_ref),
                                reference: arc,
                                species,
                                config,
                            },
                            "wgpu",
                            dev,
                        ));
                    }
                }
                let _ = (genome, species, config);
                Err(GeckoError::InvalidParameter(
                    "no compatible GPU backend available (build gecko_py with `--features cuda` or `--features wgpu`)"
                        .into(),
                ))
            }
            RequestedBackend::Auto => {
                #[cfg(feature = "cuda-stub")]
                let genome = if gecko_cuda::probe_cuda().is_ok() {
                    let arc = Arc::new(genome);
                    match gecko_cuda::CudaOwnedPreparedRef::build(Arc::clone(&arc), &config) {
                        Ok((cuda_ref, info)) => {
                            let dev =
                                format!("{} (sm_{}.{})", info.name, info.sm_major, info.sm_minor);
                            return Ok((
                                Self::Cuda {
                                    prepared: Mutex::new(cuda_ref),
                                    reference: arc,
                                    species,
                                    config,
                                },
                                "cuda",
                                dev,
                            ));
                        }
                        Err(_) => Arc::try_unwrap(arc).unwrap_or_else(|a| (*a).clone()),
                    }
                } else {
                    genome
                };

                #[cfg(feature = "wgpu")]
                let genome = if wgpu_supports_config(&config)
                    && gecko_wgpu::probe_wgpu(allow_software_gpu).is_ok()
                {
                    let arc = Arc::new(genome);
                    match gecko_wgpu::WgpuOwnedPreparedRef::build(
                        Arc::clone(&arc),
                        &config,
                        allow_software_gpu,
                    ) {
                        Ok((wgpu_ref, info)) => {
                            let dev = format!("{} ({})", info.name, info.backend);
                            return Ok((
                                Self::Wgpu {
                                    prepared: Mutex::new(wgpu_ref),
                                    reference: arc,
                                    species,
                                    config,
                                },
                                "wgpu",
                                dev,
                            ));
                        }
                        Err(_) => Arc::try_unwrap(arc).unwrap_or_else(|a| (*a).clone()),
                    }
                } else {
                    genome
                };

                let prep = PreparedReference::build(genome, species, config)?;
                Ok((Self::Cpu(Box::new(prep)), "cpu", cpu_device_label()))
            }
        }
    }

    fn reference(&self) -> &Genome {
        match self {
            Self::Cpu(p) => &p.reference,
            #[cfg(feature = "cuda-stub")]
            Self::Cuda { reference, .. } => reference.as_ref(),
            #[cfg(feature = "wgpu")]
            Self::Wgpu { reference, .. } => reference.as_ref(),
        }
    }

    fn species(&self) -> &SpeciesRegistry {
        match self {
            Self::Cpu(p) => &p.species,
            #[cfg(feature = "cuda-stub")]
            Self::Cuda { species, .. } => species,
            #[cfg(feature = "wgpu")]
            Self::Wgpu { species, .. } => species,
        }
    }

    fn index_kind_name(&self) -> &'static str {
        match self {
            Self::Cpu(p) => p.index_kind_name(),
            #[cfg(feature = "cuda-stub")]
            Self::Cuda { .. } => "cuda_vram",
            #[cfg(feature = "wgpu")]
            Self::Wgpu { .. } => "wgpu_gpu",
        }
    }

    fn query_loci_batch_with_thresholds(
        &self,
        loci: &[(String, Vec<u8>)],
        min_length: Option<u64>,
        min_similarity: Option<f32>,
    ) -> gecko_core::Result<BatchQueryResult> {
        match self {
            Self::Cpu(p) => p.query_loci_batch_with_thresholds(loci, min_length, min_similarity),
            #[cfg(feature = "cuda-stub")]
            Self::Cuda {
                prepared,
                species,
                config,
                ..
            } => {
                let mut cfg = config.clone();
                if let Some(ml) = min_length {
                    cfg.min_length = ml;
                }
                if let Some(ms) = min_similarity {
                    cfg.min_similarity = ms;
                }
                let mut guard = prepared.lock().unwrap_or_else(|e| e.into_inner());
                guard.query_loci_batch(loci, species, &cfg)
            }
            #[cfg(feature = "wgpu")]
            Self::Wgpu {
                prepared,
                species,
                config,
                ..
            } => {
                let mut cfg = config.clone();
                if let Some(ml) = min_length {
                    cfg.min_length = ml;
                }
                if let Some(ms) = min_similarity {
                    cfg.min_similarity = ms;
                }
                let guard = prepared.lock().unwrap_or_else(|e| e.into_inner());
                guard.query_loci_batch(loci, species, &cfg)
            }
        }
    }
}

/// Persistent single- or multi-genome GECKO 2 reference index (CPU, NVIDIA CUDA VRAM, or WGPU)
/// supporting zero-FASTA batch locus querying and Evo-AlphaGenome 1D/2D co-synteny tensors.
#[pyclass(name = "PreparedReference")]
pub struct PyPreparedReference {
    engine: PyPreparedEngine,
    backend_name: &'static str,
    device_name: String,
}

#[pymethods]
impl PyPreparedReference {
    /// Build a persistent multi-species reference directly from in-memory Python records:
    /// iterable of `(species_name, chrom_id, seq_bytes_or_str)` or
    /// `(species_name, chrom_id, seq_bytes_or_str, weight)`.
    #[staticmethod]
    #[pyo3(signature = (
        records,
        name="multi_species",
        word_length=12,
        spaced_seed=None,
        min_length=40,
        min_similarity=60.0,
        freq_limit=1000,
        max_rep=10000,
        soft_mask=true,
        compare_reverse=true,
        transitions=0,
        transition_penalty=None,
        two_hit=None,
        memory_budget=2_147_483_648,
        seeding="auto",
        backend="auto",
        allow_software_gpu=false,
        xdrop=None
    ))]
    #[allow(clippy::too_many_arguments)]
    fn from_species_records(
        py: Python<'_>,
        records: &Bound<'_, PyAny>,
        name: &str,
        word_length: usize,
        spaced_seed: Option<&str>,
        min_length: u64,
        min_similarity: f32,
        freq_limit: u64,
        max_rep: usize,
        soft_mask: bool,
        compare_reverse: bool,
        transitions: u8,
        transition_penalty: Option<i64>,
        two_hit: Option<u32>,
        memory_budget: usize,
        seeding: &str,
        backend: &str,
        allow_software_gpu: bool,
        xdrop: Option<i64>,
    ) -> PyResult<Self> {
        let req = RequestedBackend::parse(backend)?;
        let cfg = build_compare_config(
            word_length,
            spaced_seed,
            min_length,
            min_similarity,
            freq_limit,
            max_rep,
            soft_mask,
            compare_reverse,
            transitions,
            transition_penalty,
            two_hit,
            memory_budget,
            seeding,
            xdrop,
        )?;

        let mut parsed: Vec<(String, String, Vec<u8>, f32)> = Vec::new();
        for item in records.try_iter()? {
            let item = item?;
            let len = item.len()?;
            if len != 3 && len != 4 {
                return Err(PyValueError::new_err(
                    "each record must be (species, chrom, seq) or (species, chrom, seq, weight)",
                ));
            }
            let sp: String = item.get_item(0)?.extract()?;
            let chrom: String = item.get_item(1)?.extract()?;
            let seq = extract_seq_bytes(&item.get_item(2)?)?;
            let weight: f32 = if len == 4 {
                item.get_item(3)?.extract()?
            } else {
                1.0
            };
            parsed.push((sp, chrom, seq, weight));
        }

        let name_owned = name.to_string();
        let (engine, backend_name, device_name) = py
            .allow_threads(move || {
                let (genome, species) =
                    build_multi_species_genome_from_records(name_owned, parsed)?;
                PyPreparedEngine::build(genome, species, cfg, req, allow_software_gpu)
            })
            .map_err(to_py_err)?;
        Ok(Self {
            engine,
            backend_name,
            device_name,
        })
    }

    /// Load multiple FASTA / `.fa.gz` species files in parallel into one persistent index.
    /// `files`: list of `(species_name, path)` or `(species_name, path, weight)`.
    #[staticmethod]
    #[pyo3(signature = (
        files,
        name="multi_species",
        word_length=12,
        spaced_seed=None,
        min_length=40,
        min_similarity=60.0,
        freq_limit=1000,
        max_rep=10000,
        soft_mask=true,
        compare_reverse=true,
        transitions=0,
        transition_penalty=None,
        two_hit=None,
        memory_budget=2_147_483_648,
        seeding="auto",
        backend="auto",
        allow_software_gpu=false,
        xdrop=None
    ))]
    #[allow(clippy::too_many_arguments)]
    fn from_species_fastas(
        py: Python<'_>,
        files: &Bound<'_, PyAny>,
        name: &str,
        word_length: usize,
        spaced_seed: Option<&str>,
        min_length: u64,
        min_similarity: f32,
        freq_limit: u64,
        max_rep: usize,
        soft_mask: bool,
        compare_reverse: bool,
        transitions: u8,
        transition_penalty: Option<i64>,
        two_hit: Option<u32>,
        memory_budget: usize,
        seeding: &str,
        backend: &str,
        allow_software_gpu: bool,
        xdrop: Option<i64>,
    ) -> PyResult<Self> {
        let req = RequestedBackend::parse(backend)?;
        let cfg = build_compare_config(
            word_length,
            spaced_seed,
            min_length,
            min_similarity,
            freq_limit,
            max_rep,
            soft_mask,
            compare_reverse,
            transitions,
            transition_penalty,
            two_hit,
            memory_budget,
            seeding,
            xdrop,
        )?;

        let mut parsed: Vec<(String, PathBuf, f32)> = Vec::new();
        for item in files.try_iter()? {
            let item = item?;
            let len = item.len()?;
            if len != 2 && len != 3 {
                return Err(PyValueError::new_err(
                    "each file entry must be (species, path) or (species, path, weight)",
                ));
            }
            let sp: String = item.get_item(0)?.extract()?;
            let path: String = item.get_item(1)?.extract()?;
            let weight: f32 = if len == 3 {
                item.get_item(2)?.extract()?
            } else {
                1.0
            };
            parsed.push((sp, PathBuf::from(path), weight));
        }

        let name_owned = name.to_string();
        let (engine, backend_name, device_name) = py
            .allow_threads(move || {
                let (genome, species) = load_multi_species_genome_from_fastas(name_owned, &parsed)?;
                PyPreparedEngine::build(genome, species, cfg, req, allow_software_gpu)
            })
            .map_err(to_py_err)?;
        Ok(Self {
            engine,
            backend_name,
            device_name,
        })
    }

    #[getter]
    fn backend(&self) -> &'static str {
        self.backend_name
    }

    #[getter]
    fn device_name(&self) -> &str {
        &self.device_name
    }

    #[getter]
    fn num_species(&self) -> usize {
        self.engine.species().num_species()
    }

    #[getter]
    fn species_names(&self) -> Vec<String> {
        self.engine.species().species_names.clone()
    }

    #[getter]
    fn species_weights(&self) -> Vec<f32> {
        self.engine.species().species_weights.clone()
    }

    #[getter]
    fn total_bases(&self) -> u64 {
        self.engine.reference().total_bases
    }

    #[getter]
    fn num_records(&self) -> usize {
        self.engine.reference().num_records()
    }

    #[getter]
    fn index_kind(&self) -> &'static str {
        self.engine.index_kind_name()
    }

    #[getter]
    fn record_ids(&self) -> Vec<String> {
        self.engine
            .reference()
            .records
            .iter()
            .map(|r| r.id.clone())
            .collect()
    }

    /// Query a batch of in-memory DNA windows `[(locus_id, seq_bytes_or_str), ...]` in a single
    /// zero-FASTA pass and return columnar zero-copy NumPy arrays ready for PyArrow / JAX / PyTorch.
    #[pyo3(signature = (loci, min_length=None, min_similarity=None))]
    fn query_batch<'py>(
        &self,
        py: Python<'py>,
        loci: &Bound<'_, PyAny>,
        min_length: Option<u64>,
        min_similarity: Option<f32>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let mut parsed_loci: Vec<(String, Vec<u8>)> = Vec::new();
        for item in loci.try_iter()? {
            let item = item?;
            let id: String = item.get_item(0)?.extract()?;
            let seq = extract_seq_bytes(&item.get_item(1)?)?;
            parsed_loci.push((id, seq));
        }

        let batch = py
            .allow_threads(|| {
                self.engine.query_loci_batch_with_thresholds(
                    &parsed_loci,
                    min_length,
                    min_similarity,
                )
            })
            .map_err(to_py_err)?;

        let total_hits: usize = batch.per_locus.iter().map(Vec::len).sum();
        let mut locus_idx = Vec::with_capacity(total_hits);
        let mut species_idx = Vec::with_capacity(total_hits);
        let mut seq_y = Vec::with_capacity(total_hits);
        let mut q_start = Vec::with_capacity(total_hits);
        let mut q_end = Vec::with_capacity(total_hits);
        let mut t_start = Vec::with_capacity(total_hits);
        let mut t_end = Vec::with_capacity(total_hits);
        let mut strand = Vec::with_capacity(total_hits);
        let mut length = Vec::with_capacity(total_hits);
        let mut ident = Vec::with_capacity(total_hits);
        let mut score = Vec::with_capacity(total_hits);
        let mut similarity = Vec::with_capacity(total_hits);

        for hits in &batch.per_locus {
            for h in hits {
                locus_idx.push(h.locus_idx);
                species_idx.push(h.species_idx);
                seq_y.push(h.seq_y);
                q_start.push(h.q_start);
                q_end.push(h.q_end);
                t_start.push(h.t_start);
                t_end.push(h.t_end);
                strand.push(h.strand as u8);
                length.push(h.length);
                ident.push(h.ident);
                score.push(h.score);
                similarity.push(h.similarity);
            }
        }

        let out = PyDict::new(py);
        out.set_item("locus_idx", locus_idx.into_pyarray(py))?;
        out.set_item("species_idx", species_idx.into_pyarray(py))?;
        out.set_item("seq_y", seq_y.into_pyarray(py))?;
        out.set_item("q_start", q_start.into_pyarray(py))?;
        out.set_item("q_end", q_end.into_pyarray(py))?;
        out.set_item("t_start", t_start.into_pyarray(py))?;
        out.set_item("t_end", t_end.into_pyarray(py))?;
        out.set_item("strand", strand.into_pyarray(py))?;
        out.set_item("length", length.into_pyarray(py))?;
        out.set_item("ident", ident.into_pyarray(py))?;
        out.set_item("score", score.into_pyarray(py))?;
        out.set_item("similarity", similarity.into_pyarray(py))?;

        out.set_item(
            "locus_ids",
            parsed_loci
                .iter()
                .map(|(id, _)| id.clone())
                .collect::<Vec<_>>(),
        )?;
        out.set_item("species_names", self.engine.species().species_names.clone())?;
        out.set_item(
            "target_ids",
            self.engine
                .reference()
                .records
                .iter()
                .map(|r| r.id.clone())
                .collect::<Vec<_>>(),
        )?;
        out.set_item("backend", self.backend_name)?;
        out.set_item("device_name", &self.device_name)?;

        let stats = PyDict::new(py);
        stats.set_item("word_matches", batch.stats.word_matches)?;
        stats.set_item("raw_hits", batch.stats.raw_hits)?;
        stats.set_item("filtered_hits", batch.stats.filtered_hits)?;
        stats.set_item("forward_fragments", batch.stats.forward_fragments)?;
        stats.set_item("reverse_fragments", batch.stats.reverse_fragments)?;
        out.set_item("stats", stats)?;
        Ok(out)
    }

    /// Run a zero-FASTA batch query across `loci` and compute full 1D & 2D Evo-AlphaGenome
    /// evolutionary co-synteny tensors for each locus in parallel.
    #[pyo3(signature = (
        loci,
        bin_size=2048,
        max_link_dist=2_000_000,
        insulation_window_bins=12,
        max_gap_x=150_000,
        max_gap_y=250_000,
        max_diag_drift=150_000,
        min_chain_score=120,
        min_chain_bases=45,
        min_length=None,
        min_similarity=None
    ))]
    #[allow(clippy::too_many_arguments)]
    fn co_synteny_tensors<'py>(
        &self,
        py: Python<'py>,
        loci: &Bound<'_, PyAny>,
        bin_size: u64,
        max_link_dist: u64,
        insulation_window_bins: usize,
        max_gap_x: u64,
        max_gap_y: u64,
        max_diag_drift: u64,
        min_chain_score: u64,
        min_chain_bases: u64,
        min_length: Option<u64>,
        min_similarity: Option<f32>,
    ) -> PyResult<Bound<'py, PyList>> {
        let mut parsed_loci: Vec<(String, Vec<u8>)> = Vec::new();
        for item in loci.try_iter()? {
            let item = item?;
            let id: String = item.get_item(0)?.extract()?;
            let seq = extract_seq_bytes(&item.get_item(1)?)?;
            parsed_loci.push((id, seq));
        }

        let co_cfg = CoSyntenyConfig {
            bin_size,
            max_link_dist,
            insulation_window_bins,
            synteny: SyntenyConfig {
                max_gap_x,
                max_gap_y,
                max_diag_drift,
                min_chain_score,
                min_chain_bases,
                min_split_bases: 1_500,
                ..SyntenyConfig::default()
            },
        };

        let all_tensors: Vec<CoSyntenyTensors> = py
            .allow_threads(|| -> gecko_core::Result<Vec<CoSyntenyTensors>> {
                let batch = self.engine.query_loci_batch_with_thresholds(
                    &parsed_loci,
                    min_length,
                    min_similarity,
                )?;
                let mut res = Vec::with_capacity(parsed_loci.len());
                for seq_x in 0..parsed_loci.len() as u64 {
                    let t = compute_co_synteny_tensors(
                        seq_x,
                        &batch.fragments,
                        &batch.query,
                        self.engine.reference(),
                        self.engine.species(),
                        &co_cfg,
                    )?;
                    res.push(t);
                }
                Ok(res)
            })
            .map_err(to_py_err)?;

        let py_list = PyList::empty(py);
        for t in all_tensors {
            py_list.append(tensors_to_pydict(py, t)?)?;
        }
        Ok(py_list)
    }

    /// Query `loci` and return per-species synteny blocks and structural events.
    #[pyo3(signature = (
        loci,
        max_gap_x=150_000,
        max_gap_y=250_000,
        max_diag_drift=150_000,
        min_chain_score=120,
        min_chain_bases=45,
        min_length=None,
        min_similarity=None
    ))]
    #[allow(clippy::too_many_arguments)]
    fn query_and_chain_by_species<'py>(
        &self,
        py: Python<'py>,
        loci: &Bound<'_, PyAny>,
        max_gap_x: u64,
        max_gap_y: u64,
        max_diag_drift: u64,
        min_chain_score: u64,
        min_chain_bases: u64,
        min_length: Option<u64>,
        min_similarity: Option<f32>,
    ) -> PyResult<Bound<'py, PyList>> {
        let mut parsed_loci: Vec<(String, Vec<u8>)> = Vec::new();
        for item in loci.try_iter()? {
            let item = item?;
            let id: String = item.get_item(0)?.extract()?;
            let seq = extract_seq_bytes(&item.get_item(1)?)?;
            parsed_loci.push((id, seq));
        }

        let syn_cfg = SyntenyConfig {
            max_gap_x,
            max_gap_y,
            max_diag_drift,
            min_chain_score,
            min_chain_bases,
            min_split_bases: 1_500,
            ..SyntenyConfig::default()
        };

        let by_sp = py
            .allow_threads(|| -> gecko_core::Result<_> {
                let batch = self.engine.query_loci_batch_with_thresholds(
                    &parsed_loci,
                    min_length,
                    min_similarity,
                )?;
                Ok(chain_synteny_by_species(
                    &batch.fragments,
                    &batch.query,
                    self.engine.reference(),
                    self.engine.species(),
                    &syn_cfg,
                ))
            })
            .map_err(to_py_err)?;

        let list = PyList::empty(py);
        for sp in &by_sp {
            let d = PyDict::new(py);
            d.set_item("species_idx", sp.species_idx)?;
            d.set_item("species_name", &sp.species_name)?;
            d.set_item("species_weight", sp.species_weight)?;
            let blks = PyList::empty(py);
            for b in &sp.synteny.blocks {
                blks.append(block_to_pydict(py, b)?)?;
            }
            let evs = PyList::empty(py);
            for e in &sp.synteny.events {
                evs.append(event_to_pydict(py, e)?)?;
            }
            d.set_item("blocks", blks)?;
            d.set_item("events", evs)?;
            list.append(d)?;
        }
        Ok(list)
    }
}

/// Pairwise in-memory GECKO 2 comparison + collinear synteny chaining + SV event classification +
/// native `CoordinateWarper` builders for 1D/2D AlphaGenome track warping.
#[pyfunction]
#[pyo3(signature = (
    query_records,
    ref_records,
    word_length=16,
    spaced_seed=None,
    min_length=100,
    min_similarity=70.0,
    freq_limit=1000,
    soft_mask=true,
    compare_reverse=true,
    transitions=0,
    transition_penalty=None,
    two_hit=None,
    max_gap_x=50_000,
    max_gap_y=50_000,
    max_diag_drift=25_000,
    min_chain_score=200,
    min_chain_bases=80,
    min_indel_bp=500,
    breakpoint_window_size=1_048_576,
    backend="auto",
    allow_software_gpu=false,
    xdrop=400
))]
#[allow(clippy::too_many_arguments)]
fn compare_and_chain<'py>(
    py: Python<'py>,
    query_records: &Bound<'_, PyAny>,
    ref_records: &Bound<'_, PyAny>,
    word_length: usize,
    spaced_seed: Option<&str>,
    min_length: u64,
    min_similarity: f32,
    freq_limit: u64,
    soft_mask: bool,
    compare_reverse: bool,
    transitions: u8,
    transition_penalty: Option<i64>,
    two_hit: Option<u32>,
    max_gap_x: u64,
    max_gap_y: u64,
    max_diag_drift: u64,
    min_chain_score: u64,
    min_chain_bases: u64,
    min_indel_bp: u64,
    breakpoint_window_size: u64,
    backend: &str,
    allow_software_gpu: bool,
    xdrop: Option<i64>,
) -> PyResult<Bound<'py, PyDict>> {
    let req = RequestedBackend::parse(backend)?;
    let cmp_cfg = build_compare_config(
        word_length,
        spaced_seed,
        min_length,
        min_similarity,
        freq_limit,
        10_000,
        soft_mask,
        compare_reverse,
        transitions,
        transition_penalty,
        two_hit,
        2 * 1024 * 1024 * 1024,
        "auto",
        xdrop,
    )?;
    let syn_cfg = SyntenyConfig {
        max_gap_x,
        max_gap_y,
        max_diag_drift,
        min_chain_score,
        min_chain_bases,
        min_indel_bp,
        breakpoint_window_size,
        ..SyntenyConfig::default()
    };

    let mut q_recs: Vec<(String, Vec<u8>)> = Vec::new();
    for item in query_records.try_iter()? {
        let item = item?;
        q_recs.push((
            item.get_item(0)?.extract()?,
            extract_seq_bytes(&item.get_item(1)?)?,
        ));
    }
    let mut r_recs: Vec<(String, Vec<u8>)> = Vec::new();
    for item in ref_records.try_iter()? {
        let item = item?;
        r_recs.push((
            item.get_item(0)?.extract()?,
            extract_seq_bytes(&item.get_item(1)?)?,
        ));
    }

    let (query, reference, mut res, syn, warpers, active_backend, device_name) = py
        .allow_threads(move || -> gecko_core::Result<_> {
            let query = Genome::from_records(
                "query",
                q_recs.iter().map(|(id, s)| (id.as_str(), s.as_slice())),
            );
            let reference = Genome::from_records(
                "reference",
                r_recs.iter().map(|(id, s)| (id.as_str(), s.as_slice())),
            );
            let (mut res, active_backend, device_name) =
                compare_with_backend(&query, &reference, &cmp_cfg, req, allow_software_gpu)?;
            let syn = chain_synteny(&res.fragments, &query, &reference, &syn_cfg);
            syn.apply_blocks_to_fragments(&mut res.fragments);
            let mut warpers = Vec::with_capacity(query.num_records());
            for seq_x in 0..query.num_records() as u64 {
                warpers.push(CoordinateMap::from_synteny(
                    seq_x,
                    &syn,
                    &res.fragments,
                    &query,
                    &reference,
                ));
            }
            Ok((
                query,
                reference,
                res,
                syn,
                warpers,
                active_backend,
                device_name,
            ))
        })
        .map_err(to_py_err)?;

    let nf = res.fragments.len();
    let mut seq_x = Vec::with_capacity(nf);
    let mut seq_y = Vec::with_capacity(nf);
    let mut q_start = Vec::with_capacity(nf);
    let mut q_end = Vec::with_capacity(nf);
    let mut t_start = Vec::with_capacity(nf);
    let mut t_end = Vec::with_capacity(nf);
    let mut strand = Vec::with_capacity(nf);
    let mut length = Vec::with_capacity(nf);
    let mut ident = Vec::with_capacity(nf);
    let mut score = Vec::with_capacity(nf);
    let mut similarity = Vec::with_capacity(nf);
    let mut block = Vec::with_capacity(nf);

    for f in res.fragments.drain(..) {
        let lc = resolve_local_coords(&f, &query, &reference);
        seq_x.push(f.seq_x);
        seq_y.push(f.seq_y);
        q_start.push(lc.query_start);
        q_end.push(lc.query_end);
        t_start.push(lc.target_start);
        t_end.push(lc.target_end);
        strand.push(lc.strand as u8);
        length.push(f.length);
        ident.push(f.ident);
        score.push(f.score);
        similarity.push(f.similarity);
        block.push(f.block);
    }

    let frags_dict = PyDict::new(py);
    frags_dict.set_item("seq_x", seq_x.into_pyarray(py))?;
    frags_dict.set_item("seq_y", seq_y.into_pyarray(py))?;
    frags_dict.set_item("q_start", q_start.into_pyarray(py))?;
    frags_dict.set_item("q_end", q_end.into_pyarray(py))?;
    frags_dict.set_item("t_start", t_start.into_pyarray(py))?;
    frags_dict.set_item("t_end", t_end.into_pyarray(py))?;
    frags_dict.set_item("strand", strand.into_pyarray(py))?;
    frags_dict.set_item("length", length.into_pyarray(py))?;
    frags_dict.set_item("ident", ident.into_pyarray(py))?;
    frags_dict.set_item("score", score.into_pyarray(py))?;
    frags_dict.set_item("similarity", similarity.into_pyarray(py))?;
    frags_dict.set_item("block", block.into_pyarray(py))?;

    let blks = PyList::empty(py);
    for b in &syn.blocks {
        blks.append(block_to_pydict(py, b)?)?;
    }
    let evs = PyList::empty(py);
    for e in &syn.events {
        evs.append(event_to_pydict(py, e)?)?;
    }
    let py_warpers = PyList::empty(py);
    for w in warpers {
        py_warpers.append(Py::new(py, PyCoordinateWarper { inner: w })?)?;
    }

    let out = PyDict::new(py);
    out.set_item("fragments", frags_dict)?;
    out.set_item("blocks", blks)?;
    out.set_item("events", evs)?;
    out.set_item("warpers", py_warpers)?;
    out.set_item("backend", active_backend)?;
    out.set_item("device_name", device_name)?;
    out.set_item(
        "query_ids",
        query
            .records
            .iter()
            .map(|r| r.id.clone())
            .collect::<Vec<_>>(),
    )?;
    out.set_item(
        "ref_ids",
        reference
            .records
            .iter()
            .map(|r| r.id.clone())
            .collect::<Vec<_>>(),
    )?;
    Ok(out)
}

/// Quantify 3D contact / co-synteny rupture between a reference 2D matrix and a warped alt matrix.
#[pyfunction]
fn py_summarize_contact_rupture<'py>(
    py: Python<'py>,
    ref_contact: PyReadonlyArray2<'py, f32>,
    warped_alt: PyReadonlyArray2<'py, f32>,
    mapped_mask: PyReadonlyArray2<'py, u8>,
) -> PyResult<Bound<'py, PyDict>> {
    let sh = ref_contact.shape();
    if sh.len() != 2 || sh[0] != sh[1] || warped_alt.shape() != sh || mapped_mask.shape() != sh {
        return Err(PyValueError::new_err(
            "all three inputs must be square 2D arrays with identical shape (n, n)",
        ));
    }
    let n = sh[0];
    let s = summarize_contact_rupture(
        ref_contact.as_slice().map_err(to_py_err)?,
        warped_alt.as_slice().map_err(to_py_err)?,
        mapped_mask.as_slice().map_err(to_py_err)?,
        n,
    );
    let d = PyDict::new(py);
    d.set_item("mapped_fraction", s.mapped_fraction)?;
    d.set_item("mean_abs_delta", s.mean_abs_delta)?;
    d.set_item("lost_contact_mass", s.lost_contact_mass)?;
    d.set_item("gained_contact_mass", s.gained_contact_mass)?;
    d.set_item("unmapped_ref_mass", s.unmapped_ref_mass)?;
    d.set_item("per_bin_net_delta", s.per_bin_net_delta.into_pyarray(py))?;
    Ok(d)
}

/// Compute a diamond-window insulation score along the diagonal of an `(n, n)` float32 matrix.
#[pyfunction]
#[pyo3(signature = (matrix, half_win=12))]
fn py_compute_diamond_insulation<'py>(
    py: Python<'py>,
    matrix: PyReadonlyArray2<'py, f32>,
    half_win: usize,
) -> PyResult<Bound<'py, PyArray1<f32>>> {
    let sh = matrix.shape();
    if sh.len() != 2 || sh[0] != sh[1] {
        return Err(PyValueError::new_err(
            "matrix must be a square 2D float32 array",
        ));
    }
    let out = compute_diamond_insulation(matrix.as_slice().map_err(to_py_err)?, sh[0], half_win);
    Ok(out.into_pyarray(py))
}

/// Return `true` when this wheel was compiled with native NVIDIA CUDA support and a GPU is usable.
#[pyfunction]
fn cuda_available() -> bool {
    #[cfg(feature = "cuda-stub")]
    {
        gecko_cuda::probe_cuda().is_ok()
    }
    #[cfg(not(feature = "cuda-stub"))]
    {
        false
    }
}

/// Return hardware metadata dict for CUDA device 0 (`name`, `sm_major`, `sm_minor`, `vram_bytes`),
/// or `None` when CUDA is unavailable.
#[pyfunction]
fn cuda_device_info<'py>(py: Python<'py>) -> PyResult<Option<Bound<'py, PyDict>>> {
    #[cfg(feature = "cuda-stub")]
    {
        if let Ok(info) = gecko_cuda::probe_cuda() {
            let d = PyDict::new(py);
            d.set_item("name", info.name)?;
            d.set_item("sm_major", info.sm_major)?;
            d.set_item("sm_minor", info.sm_minor)?;
            d.set_item("vram_bytes", info.vram_bytes)?;
            return Ok(Some(d));
        }
    }
    #[cfg(not(feature = "cuda-stub"))]
    let _ = py;
    Ok(None)
}

/// Return `true` when this wheel was compiled with WGPU support and a GPU adapter is usable.
#[pyfunction]
#[pyo3(signature = (allow_software=false))]
fn wgpu_available(allow_software: bool) -> bool {
    #[cfg(feature = "wgpu")]
    {
        gecko_wgpu::probe_wgpu(allow_software).is_ok()
    }
    #[cfg(not(feature = "wgpu"))]
    {
        let _ = allow_software;
        false
    }
}

/// Return adapter metadata dict for WGPU (`name`, `backend`, `is_software`), or `None`.
#[pyfunction]
#[pyo3(signature = (allow_software=false))]
fn wgpu_device_info<'py>(
    py: Python<'py>,
    allow_software: bool,
) -> PyResult<Option<Bound<'py, PyDict>>> {
    #[cfg(feature = "wgpu")]
    {
        if let Ok(info) = gecko_wgpu::probe_wgpu(allow_software) {
            let d = PyDict::new(py);
            d.set_item("name", info.name)?;
            d.set_item("backend", info.backend)?;
            d.set_item("is_software", info.is_software)?;
            return Ok(Some(d));
        }
    }
    #[cfg(not(feature = "wgpu"))]
    let _ = (py, allow_software);
    Ok(None)
}

/// List all runtime-usable compute backends in priority order (e.g. `["cuda", "wgpu", "cpu"]`).
#[pyfunction]
#[pyo3(signature = (allow_software_gpu=false))]
fn available_backends(allow_software_gpu: bool) -> Vec<&'static str> {
    let mut out = Vec::new();
    if cuda_available() {
        out.push("cuda");
    }
    if wgpu_available(allow_software_gpu) {
        out.push("wgpu");
    }
    out.push("cpu");
    out
}

#[pymodule]
fn _gecko_py(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyPreparedReference>()?;
    m.add_class::<PyCoordinateWarper>()?;
    m.add_function(wrap_pyfunction!(compare_and_chain, m)?)?;
    m.add_function(wrap_pyfunction!(py_summarize_contact_rupture, m)?)?;
    m.add_function(wrap_pyfunction!(py_compute_diamond_insulation, m)?)?;
    m.add_function(wrap_pyfunction!(cuda_available, m)?)?;
    m.add_function(wrap_pyfunction!(cuda_device_info, m)?)?;
    m.add_function(wrap_pyfunction!(wgpu_available, m)?)?;
    m.add_function(wrap_pyfunction!(wgpu_device_info, m)?)?;
    m.add_function(wrap_pyfunction!(available_backends, m)?)?;
    Ok(())
}
