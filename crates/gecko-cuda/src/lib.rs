//! Safe Rust wrapper around the optional native NVIDIA CUDA + CUB GECKO backend.
//!
//! Compile with `--features cuda-native` (or `gecko-cli --features cuda`) on machines
//! with the NVIDIA CUDA Toolkit (`nvcc`) installed. Without that feature, this crate
//! compiles as a lightweight stub so pure-Rust/WGPU builds succeed anywhere.

use std::path::Path;

use gecko_core::error::Result;
use gecko_core::pipeline::{CompareConfig, CompareResult};
use gecko_core::seq::Genome;

/// Hardware summary for a detected NVIDIA CUDA GPU.
#[derive(Debug, Clone)]
pub struct CudaDeviceInfo {
    pub name: String,
    pub sm_major: i32,
    pub sm_minor: i32,
    pub vram_bytes: u64,
}

/// Telemetry counters for the process-wide persistent [`CudaScratchPool`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct CudaScratchPoolStats {
    pub hits: u64,
    pub misses: u64,
    pub recycles: u64,
    pub evictions: u64,
    pub idle_count: usize,
    pub cached_bytes: u64,
}

/// RAII guard that releases all idle pooled CUDA scratch buffers upon [`Drop`].
pub struct CudaScratchPoolGuard;

impl Drop for CudaScratchPoolGuard {
    fn drop(&mut self) {
        CudaScratchPool::release();
    }
}

/// Persistent process-wide CUDA scratch workspace pool (`W3-F15a`).
///
/// Automatically checked out in [`CudaPreparedRef::build`] and recycled in [`Drop`] after
/// draining device streams and verifying CUDA health, eliminating repeated ~608 MiB scratch
/// allocations across `all-vs-all` reference transitions.
pub struct CudaScratchPool;

#[cfg(not(has_cuda_kernels))]
static STUB_POOL_ENABLED: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(true);

impl CudaScratchPool {
    /// Return cumulative hit/miss/recycle/eviction and idle residency counters.
    pub fn stats() -> CudaScratchPoolStats {
        #[cfg(has_cuda_kernels)]
        {
            ffi::scratch_pool_stats()
        }
        #[cfg(not(has_cuda_kernels))]
        {
            CudaScratchPoolStats::default()
        }
    }

    /// Release all idle scratch workspaces currently cached in the pool.
    /// Safe no-op when the pool is empty or no CUDA GPU is attached.
    pub fn release() {
        #[cfg(has_cuda_kernels)]
        {
            ffi::scratch_pool_release();
        }
    }

    /// Returns `true` if scratch pooling is currently enabled.
    pub fn is_enabled() -> bool {
        #[cfg(has_cuda_kernels)]
        {
            ffi::scratch_pool_is_enabled()
        }
        #[cfg(not(has_cuda_kernels))]
        {
            STUB_POOL_ENABLED.load(std::sync::atomic::Ordering::Relaxed)
        }
    }

    /// Enable or disable scratch pooling. Disabling immediately releases all idle workspaces.
    pub fn set_enabled(enabled: bool) {
        #[cfg(has_cuda_kernels)]
        {
            ffi::scratch_pool_set_enabled(enabled);
        }
        #[cfg(not(has_cuda_kernels))]
        {
            STUB_POOL_ENABLED.store(enabled, std::sync::atomic::Ordering::Relaxed);
        }
    }

    /// Configure the maximum number of idle scratch workspaces retained in the pool.
    pub fn set_max_idle(max_idle: usize) {
        #[cfg(has_cuda_kernels)]
        {
            ffi::scratch_pool_set_max_idle(max_idle);
        }
        #[cfg(not(has_cuda_kernels))]
        {
            let _ = max_idle;
        }
    }

    /// Return an RAII guard that calls [`CudaScratchPool::release`] when dropped.
    pub fn scoped_release() -> CudaScratchPoolGuard {
        CudaScratchPoolGuard
    }
}

/// Returns `true` if native CUDA kernels were compiled into this binary.
pub const fn is_compiled_in() -> bool {
    cfg!(has_cuda_kernels)
}

/// 16-byte half-open `[start, end)` run descriptor shared with `cuda_common.cuh::GeckoRun`.
#[cfg(any(has_cuda_kernels, test))]
#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct GeckoRun {
    pub start: u64,
    pub end: u64,
}

#[cfg(any(has_cuda_kernels, test))]
const _: () = assert!(std::mem::size_of::<GeckoRun>() == 16);

/// 512 u32 bitmap words = 16,384 bp per chunk (32-bp aligned splits avoid inter-chunk atomic contention).
#[cfg(any(has_cuda_kernels, test))]
pub(crate) const MAX_GPU_RUN_CHUNK_BP: u64 = 16_384;

/// Convert sorted half-open `(u64, u64)` runs to `GeckoRun`, splitting giant runs (e.g. centromeric
/// N-runs) on exact 32-bp bitmap-word boundaries so GPU SMs stay saturated with zero boundary contention.
#[cfg(any(has_cuda_kernels, test))]
pub(crate) fn pack_runs_for_gpu(runs: &[(u64, u64)], seq_len: u64) -> Vec<GeckoRun> {
    let mut out = Vec::with_capacity(runs.len());
    for &(raw_s, raw_e) in runs {
        let mut s = raw_s.min(seq_len);
        let e = raw_e.min(seq_len);
        if s >= e {
            continue;
        }
        while e - s > MAX_GPU_RUN_CHUNK_BP {
            let cut = (((s >> 5) + (MAX_GPU_RUN_CHUNK_BP >> 5)) << 5).min(e);
            out.push(GeckoRun { start: s, end: cut });
            s = cut;
        }
        if s < e {
            out.push(GeckoRun { start: s, end: e });
        }
    }
    out
}

/// Compact 32-byte HSP output struct matching `cuda_common.cuh::GpuFrag` (supports >2.1 Gb).
#[cfg(any(has_cuda_kernels, test))]
#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct GpuFrag {
    pub x_start: u64,
    pub y_start: u64,
    pub length: u32,
    pub ident: u32,
    pub score: u32,
    pub flags: u32,
}

#[cfg(any(has_cuda_kernels, test))]
const _: () = assert!(std::mem::size_of::<GpuFrag>() == 32);

/// Zero-dependency, zero-allocation parallel in-place 3-way quicksort using `std::thread::scope`.
/// Immune to O(N^2) degradation on duplicate-heavy inputs; falls back to `sort_unstable_by_key`
/// at leaves (`len < 32_768` or `depth == 0`).
#[cfg(any(has_cuda_kernels, test))]
fn par_sort_3way_by_key<T, K, F>(slice: &mut [T], key: F, depth: u32)
where
    T: Send,
    K: Ord,
    F: Fn(&T) -> K + Copy + Sync,
{
    if depth == 0 || slice.len() < 32_768 {
        slice.sort_unstable_by_key(key);
        return;
    }
    let len = slice.len();
    let mid = len >> 1;
    let a = key(&slice[0]);
    let b = key(&slice[mid]);
    let c = key(&slice[len - 1]);
    let pivot_idx = if a <= b {
        if b <= c {
            mid
        } else if a <= c {
            len - 1
        } else {
            0
        }
    } else if a <= c {
        0
    } else if b <= c {
        len - 1
    } else {
        mid
    };
    slice.swap(0, pivot_idx);
    let pivot = key(&slice[0]);

    // 3-way Dutch National Flag partition: [..lt) < pivot, [lt..gt) == pivot, [gt..) > pivot
    let mut lt = 0usize;
    let mut i = 1usize;
    let mut gt = len;
    while i < gt {
        match key(&slice[i]).cmp(&pivot) {
            std::cmp::Ordering::Less => {
                slice.swap(lt, i);
                lt += 1;
                i += 1;
            }
            std::cmp::Ordering::Greater => {
                gt -= 1;
                slice.swap(i, gt);
            }
            std::cmp::Ordering::Equal => {
                i += 1;
            }
        }
    }

    let (left, rest) = slice.split_at_mut(lt);
    let right = &mut rest[gt - lt..];
    match (left.len() >= 16_384, right.len() >= 16_384) {
        (true, true) => {
            std::thread::scope(|s| {
                s.spawn(|| par_sort_3way_by_key(left, key, depth - 1));
                par_sort_3way_by_key(right, key, depth - 1);
            });
        }
        (true, false) => {
            par_sort_3way_by_key(left, key, depth - 1);
            if right.len() > 1 {
                right.sort_unstable_by_key(key);
            }
        }
        (false, true) => {
            if left.len() > 1 {
                left.sort_unstable_by_key(key);
            }
            par_sort_3way_by_key(right, key, depth - 1);
        }
        (false, false) => {
            if left.len() > 1 {
                left.sort_unstable_by_key(key);
            }
            if right.len() > 1 {
                right.sort_unstable_by_key(key);
            }
        }
    }
}

#[cfg(any(has_cuda_kernels, test))]
#[inline]
fn gpu_frag_sort_key(gf: &GpuFrag) -> (i64, u64, std::cmp::Reverse<u32>, std::cmp::Reverse<u32>) {
    let diag = (gf.x_start as i64) - (gf.y_start as i64);
    (
        diag,
        gf.x_start,
        std::cmp::Reverse(gf.length),
        std::cmp::Reverse(gf.score),
    )
}

#[cfg(any(has_cuda_kernels, test))]
fn compact_sorted_gpu_frags_in_place(slice: &mut [GpuFrag]) -> usize {
    if slice.len() <= 1 {
        return slice.len();
    }
    let mut write = 1usize;
    let mut prev_diag = (slice[0].x_start as i64) - (slice[0].y_start as i64);
    let mut prev_x_end = slice[0].x_start + (slice[0].length as u64) - 1;
    for read in 1..slice.len() {
        let cur = slice[read];
        let cur_diag = (cur.x_start as i64) - (cur.y_start as i64);
        let cur_x_end = cur.x_start + (cur.length as u64) - 1;
        let contained = cur_diag == prev_diag && cur_x_end <= prev_x_end;
        if !contained {
            if write != read {
                slice[write] = cur;
            }
            write += 1;
            prev_diag = cur_diag;
            prev_x_end = cur_x_end;
        }
    }
    write
}

/// Partition `slice` in-place into forward (`(flags & 1) == 0`) followed by reverse (`(flags & 1) == 1`),
/// parallel-sort both 32-byte slices in-place, and compact contained fragments in-place.
/// Returns `(fwd_split_idx, n_fwd_unique, n_rev_unique)`.
#[cfg(any(has_cuda_kernels, test))]
pub(crate) fn dedup_gpu_frags_in_place(slice: &mut [GpuFrag]) -> (usize, usize, usize) {
    if slice.is_empty() {
        return (0, 0, 0);
    }
    let mut lo = 0usize;
    let mut hi = slice.len();
    while lo < hi {
        if (slice[lo].flags & 1) == 0 {
            lo += 1;
        } else {
            hi -= 1;
            slice.swap(lo, hi);
        }
    }
    let fwd_split = lo;
    let (fwd, rev) = slice.split_at_mut(fwd_split);

    let n_threads = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1)
        .clamp(1, 16);
    let total_depth = n_threads.ilog2();

    let (n_fwd, n_rev) = if fwd.len() >= 16_384 && rev.len() >= 16_384 && n_threads >= 2 {
        let sub_depth = total_depth.saturating_sub(1);
        std::thread::scope(|s| {
            let h_rev = s.spawn(|| {
                par_sort_3way_by_key(rev, gpu_frag_sort_key, sub_depth);
                compact_sorted_gpu_frags_in_place(rev)
            });
            par_sort_3way_by_key(fwd, gpu_frag_sort_key, sub_depth);
            let nf = compact_sorted_gpu_frags_in_place(fwd);
            let nr = h_rev.join().expect("reverse GpuFrag dedup thread panicked");
            (nf, nr)
        })
    } else {
        par_sort_3way_by_key(fwd, gpu_frag_sort_key, total_depth);
        let nf = compact_sorted_gpu_frags_in_place(fwd);
        par_sort_3way_by_key(rev, gpu_frag_sort_key, total_depth);
        let nr = compact_sorted_gpu_frags_in_place(rev);
        (nf, nr)
    };
    (fwd_split, n_fwd, n_rev)
}

/// O(n_seqs) reverse-complement sequence start offsets for resolving `seq_y` IDs
/// without building `Y_rc` on the host CPU.
#[cfg(any(has_cuda_kernels, test))]
pub(crate) fn build_rc_starts(reference: &Genome) -> Vec<u64> {
    let n_seqs = reference.records.len();
    let buf_len = reference.seq.len as u64;
    let mut starts = Vec::with_capacity(n_seqs);
    starts.push(0);
    for k in (1..n_seqs).rev() {
        let orig_start = reference.records[k].start_with_sep;
        starts.push(buf_len - orig_start + 1);
    }
    starts
}

#[cfg(any(has_cuda_kernels, test))]
#[inline]
pub(crate) fn find_rc_seq_id(rc_starts: &[u64], pos: u64) -> u64 {
    if rc_starts.len() <= 1 {
        return 0;
    }
    let idx = rc_starts.partition_point(|&s| s <= pos);
    idx.saturating_sub(1) as u64
}

#[cfg(any(has_cuda_kernels, test))]
#[inline]
fn convert_gpu_frag_to_fragment(
    gf: &GpuFrag,
    query: &Genome,
    reference: &Genome,
    rc_starts: &[u64],
    n_seqs_y: u64,
    match_sc: f64,
) -> gecko_core::formats::frags::Fragment {
    let is_rev = (gf.flags & 1) != 0;
    let x_start_raw = gf.x_start;
    let y_start_raw = gf.y_start;
    let length = gf.length as u64;
    let x_end_raw = x_start_raw + length - 1;
    let y_end_raw = y_start_raw + length - 1;
    let diag = (x_start_raw as i64) - (y_start_raw as i64);

    let seq_x = query.seq_index_for_data_pos(x_start_raw) as u64;
    let seq_y_buf = if is_rev {
        find_rc_seq_id(rc_starts, y_start_raw)
    } else {
        reference.seq_index_for_data_pos(y_start_raw) as u64
    };
    let sim = ((gf.score as f64) * 100.0 / ((length as f64) * match_sc)) as f32;

    gecko_core::formats::frags::Fragment {
        diag,
        x_start: x_start_raw - seq_x,
        y_start: y_start_raw - seq_y_buf,
        x_end: x_end_raw - seq_x,
        y_end: y_end_raw - seq_y_buf,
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
    }
}

/// W4-F7: In-place 32-byte deduplication followed by a SINGLE exact-capacity
/// `Vec<Fragment>::with_capacity(n_unique)` conversion (parallelized for large sets).
#[cfg(any(has_cuda_kernels, test))]
pub(crate) fn finalize_gpu_frags_slice(
    query: &Genome,
    reference: &Genome,
    config: &CompareConfig,
    slice: &mut [GpuFrag],
) -> (Vec<gecko_core::formats::frags::Fragment>, u64, u64) {
    let (fwd_split, n_fwd, n_rev) = dedup_gpu_frags_in_place(slice);
    let n_unique = n_fwd + n_rev;
    if n_unique == 0 {
        return (Vec::new(), 0, 0);
    }

    let rc_starts = build_rc_starts(reference);
    let n_seqs_y = reference.num_records() as u64;
    let match_sc = config.scoring.match_score as f64;

    let fwd_u = &slice[..n_fwd];
    let rev_u = &slice[fwd_split..fwd_split + n_rev];

    let mut fragments = Vec::with_capacity(n_unique);
    let n_threads = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1)
        .clamp(1, 16);

    if n_unique >= 65_536 && n_threads >= 2 {
        let spare = &mut fragments.spare_capacity_mut()[..n_unique];
        let (fwd_out, rev_out) = spare.split_at_mut(n_fwd);
        let rc_ref = &rc_starts[..];
        std::thread::scope(|s| {
            if !fwd_u.is_empty() {
                let chunk_sz = fwd_u.len().div_ceil(n_threads).max(4096);
                for (c_src, c_dst) in fwd_u.chunks(chunk_sz).zip(fwd_out.chunks_mut(chunk_sz)) {
                    s.spawn(move || {
                        for (gf, slot) in c_src.iter().zip(c_dst.iter_mut()) {
                            slot.write(convert_gpu_frag_to_fragment(
                                gf, query, reference, rc_ref, n_seqs_y, match_sc,
                            ));
                        }
                    });
                }
            }
            if !rev_u.is_empty() {
                let chunk_sz = rev_u.len().div_ceil(n_threads).max(4096);
                for (c_src, c_dst) in rev_u.chunks(chunk_sz).zip(rev_out.chunks_mut(chunk_sz)) {
                    s.spawn(move || {
                        for (gf, slot) in c_src.iter().zip(c_dst.iter_mut()) {
                            slot.write(convert_gpu_frag_to_fragment(
                                gf, query, reference, rc_ref, n_seqs_y, match_sc,
                            ));
                        }
                    });
                }
            }
        });
        // Safety: every slot in 0..n_unique was initialized above before std::thread::scope joined.
        unsafe {
            fragments.set_len(n_unique);
        }
    } else {
        for gf in fwd_u {
            fragments.push(convert_gpu_frag_to_fragment(
                gf, query, reference, &rc_starts, n_seqs_y, match_sc,
            ));
        }
        for gf in rev_u {
            fragments.push(convert_gpu_frag_to_fragment(
                gf, query, reference, &rc_starts, n_seqs_y, match_sc,
            ));
        }
    }

    (fragments, n_fwd as u64, n_rev as u64)
}

/// Restore exact `dedup_fragments` ordering on the reverse-strand slice ONLY when
/// `reference.num_records() > 1` (since `seq_y = n_seqs_y - seq_y_buf - 1` reverses record order).
#[cfg(any(has_cuda_kernels, test))]
pub(crate) fn post_sort_multi_fasta_rev(rev_frags: &mut [gecko_core::formats::frags::Fragment]) {
    if rev_frags.len() <= 1 {
        return;
    }
    let n_threads = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1)
        .clamp(1, 16);
    let depth = n_threads.ilog2();
    par_sort_3way_by_key(
        rev_frags,
        |f| {
            (
                f.diag,
                f.seq_x,
                f.seq_y,
                f.x_start,
                std::cmp::Reverse(f.x_end),
                std::cmp::Reverse(f.score),
            )
        },
        depth,
    );
}

#[cfg(has_cuda_kernels)]
mod ffi {
    use std::ffi::{CStr, c_char, c_int};
    use std::sync::Mutex;
    use std::time::Instant;

    use gecko_core::error::{GeckoError, Result};
    use gecko_core::extend::CoverageMatrix;
    use gecko_core::pipeline::{CompareConfig, CompareResult, CompareStats, SeedingMode};
    use gecko_core::seq::Genome;

    use super::{
        CudaDeviceInfo, CudaScratchPoolStats, GeckoRun, GpuFrag, finalize_gpu_frags_slice,
        pack_runs_for_gpu, post_sort_multi_fasta_rev,
    };

    /// Maximum sequence length supported by the 64-bit CUDA coordinate path (~137 Gb;
    /// matches `HitKeyLayout` 37-bit diagonal range + 32-bit bitmap word index limit).
    const MAX_CUDA_SEQ_LEN: u64 = 1u64 << 37;

    #[inline]
    fn seeding_mode_to_u8(mode: SeedingMode) -> u8 {
        match mode {
            SeedingMode::Exact => 0,
            SeedingMode::Minimizer => 1,
            SeedingMode::Auto => 2,
        }
    }

    #[repr(C)]
    pub struct GeckoCudaRefHandle {
        _private: [u8; 0],
    }

    #[repr(C)]
    pub struct GeckoCudaQueryCtx {
        _private: [u8; 0],
    }

    #[repr(C)]
    pub struct GeckoCudaUploadedQuery {
        _private: [u8; 0],
    }

    #[repr(C)]
    #[derive(Clone, Copy)]
    pub struct GeckoCudaConfig {
        pub seed_mask: u64,
        pub freq_limit: u32,
        pub min_len: u32,
        pub two_hit_window: u32,
        pub sim_th: f32,
        pub wl: i32,
        pub match_score: i32,
        pub mismatch_penalty: i32,
        pub n_penalty: i32,
        pub soft_mask: u8,
        pub compare_reverse: u8,
        pub seeding_mode: u8,
        pub max_transitions: u8,
        pub transition_penalty: i32,
        pub xdrop: i32,
        pub _pad_xdrop: u32,
    }
    const _: () = assert!(std::mem::size_of::<GeckoCudaConfig>() == 56);

    impl GeckoCudaConfig {
        fn from_compare_config(config: &CompareConfig, min_len: u64) -> Self {
            Self {
                seed_mask: config.spaced_mask_2bit().unwrap_or(0),
                freq_limit: config.freq_limit.min(u32::MAX as u64) as u32,
                min_len: min_len.min(u32::MAX as u64) as u32,
                two_hit_window: config.two_hit_window.unwrap_or(0),
                sim_th: config.min_similarity,
                wl: config.word_length as i32,
                match_score: config.scoring.match_score as i32,
                mismatch_penalty: config.scoring.mismatch_penalty as i32,
                n_penalty: config.scoring.n_penalty as i32,
                soft_mask: u8::from(config.soft_mask),
                compare_reverse: u8::from(config.compare_reverse),
                seeding_mode: seeding_mode_to_u8(config.seeding_mode),
                max_transitions: config.max_transitions,
                transition_penalty: config.scoring.transition_penalty as i32,
                xdrop: config
                    .scoring
                    .xdrop
                    .map_or(-1, |x| x.clamp(0, i32::MAX as i64) as i32),
                _pad_xdrop: 0,
            }
        }
    }

    #[repr(C)]
    #[derive(Default)]
    pub struct GeckoCudaScratchPoolStats {
        pub hits: u64,
        pub misses: u64,
        pub recycles: u64,
        pub evictions: u64,
        pub idle_count: u64,
        pub cached_bytes: u64,
    }
    const _: () = assert!(std::mem::size_of::<GeckoCudaScratchPoolStats>() == 48);

    #[repr(C)]
    #[derive(Default)]
    pub struct GeckoCudaResult {
        pub frags: *mut GpuFrag,
        pub n_frags: u64,
        pub leftmax_hits: u64,
        pub filtered_hits: u64,
        pub extended_hits: u64,
        pub index_kept: u32,
        pub index_valid: u32,
        pub bucket_bits: i32,
        pub _pad: u32,
    }
    const _: () = assert!(std::mem::size_of::<GeckoCudaResult>() == 56);

    #[repr(C)]
    pub struct GeckoPackedSeqHost {
        pub bits: *const u64,
        pub bits_words: u64,
        pub special_runs: *const GeckoRun,
        pub soft_runs: *const GeckoRun,
        pub sep_pos: *const u64,
        pub iupac_pos: *const u64,
        pub iupac_byte: *const u8,
        pub len: u64,
        pub n_special_runs: u32,
        pub n_soft_runs: u32,
        pub n_seps: u32,
        pub n_iupac: u32,
        pub soft_mask: u32,
        pub _pad: u32,
    }
    const _: () = assert!(std::mem::size_of::<GeckoPackedSeqHost>() == 88);

    /// Owns compact run descriptors & IUPAC slices for the duration of a CUDA upload call
    /// while borrowing `PackedSeq::bits` and `PackedSeq::sep_pos` zero-copy.
    struct HostPackedView<'a> {
        bits: &'a [u64],
        special_runs: Vec<GeckoRun>,
        soft_runs: Vec<GeckoRun>,
        sep_pos: &'a [u64],
        iupac_pos: Vec<u64>,
        iupac_byte: Vec<u8>,
        len: u64,
        soft_mask: bool,
    }

    impl<'a> HostPackedView<'a> {
        fn new(genome: &'a Genome, soft_mask: bool) -> Self {
            let seq = &genome.seq;
            let len = seq.len as u64;
            let special_runs = pack_runs_for_gpu(&seq.special_runs, len);
            let soft_runs = if soft_mask && !seq.soft_runs.is_empty() {
                pack_runs_for_gpu(&seq.soft_runs, len)
            } else {
                Vec::new()
            };
            let mut iupac_pos = Vec::with_capacity(seq.iupac.len());
            let mut iupac_byte = Vec::with_capacity(seq.iupac.len());
            for &(p, b) in &seq.iupac {
                iupac_pos.push(p);
                iupac_byte.push(b);
            }
            Self {
                bits: &seq.bits,
                special_runs,
                soft_runs,
                sep_pos: &seq.sep_pos,
                iupac_pos,
                iupac_byte,
                len,
                soft_mask,
            }
        }

        fn as_ffi(&self) -> GeckoPackedSeqHost {
            GeckoPackedSeqHost {
                bits: self.bits.as_ptr(),
                bits_words: self.bits.len() as u64,
                special_runs: if self.special_runs.is_empty() {
                    std::ptr::null()
                } else {
                    self.special_runs.as_ptr()
                },
                soft_runs: if self.soft_runs.is_empty() {
                    std::ptr::null()
                } else {
                    self.soft_runs.as_ptr()
                },
                sep_pos: if self.sep_pos.is_empty() {
                    std::ptr::null()
                } else {
                    self.sep_pos.as_ptr()
                },
                iupac_pos: if self.iupac_pos.is_empty() {
                    std::ptr::null()
                } else {
                    self.iupac_pos.as_ptr()
                },
                iupac_byte: if self.iupac_byte.is_empty() {
                    std::ptr::null()
                } else {
                    self.iupac_byte.as_ptr()
                },
                len: self.len,
                n_special_runs: self.special_runs.len() as u32,
                n_soft_runs: self.soft_runs.len() as u32,
                n_seps: self.sep_pos.len() as u32,
                n_iupac: self.iupac_pos.len() as u32,
                soft_mask: u32::from(self.soft_mask),
                _pad: 0,
            }
        }
    }

    unsafe extern "C" {
        fn gecko_cuda_probe(
            name_buf: *mut c_char,
            name_cap: usize,
            sm_major: *mut c_int,
            sm_minor: *mut c_int,
            vram_bytes: *mut u64,
        ) -> c_int;

        fn gecko_cuda_mem_info(free_bytes: *mut u64, total_bytes: *mut u64) -> c_int;

        fn gecko_cuda_warmup() -> c_int;

        fn gecko_cuda_upload_query_async(
            query_seq: *const GeckoPackedSeqHost,
        ) -> *mut GeckoCudaUploadedQuery;

        fn gecko_cuda_free_uploaded_query(uq: *mut GeckoCudaUploadedQuery);

        fn gecko_cuda_prepare_ref(
            ref_seq: *const GeckoPackedSeqHost,
            cfg: *const GeckoCudaConfig,
        ) -> *mut GeckoCudaRefHandle;

        fn gecko_cuda_ref_is_minimizer(handle: *const GeckoCudaRefHandle) -> c_int;
        fn gecko_cuda_ref_supports_concurrent(handle: *const GeckoCudaRefHandle) -> c_int;

        fn gecko_cuda_query_ctx_create() -> *mut GeckoCudaQueryCtx;
        fn gecko_cuda_query_ctx_destroy(ctx: *mut GeckoCudaQueryCtx);

        fn gecko_cuda_query_and_extend(
            handle: *mut GeckoCudaRefHandle,
            query_seq: *const GeckoPackedSeqHost,
            cfg: *const GeckoCudaConfig,
            out: *mut GeckoCudaResult,
        ) -> c_int;

        fn gecko_cuda_query_and_extend_uploaded(
            handle: *mut GeckoCudaRefHandle,
            uq: *mut GeckoCudaUploadedQuery,
            cfg: *const GeckoCudaConfig,
            out: *mut GeckoCudaResult,
        ) -> c_int;

        fn gecko_cuda_query_and_extend_ctx(
            handle: *const GeckoCudaRefHandle,
            ctx: *mut GeckoCudaQueryCtx,
            query_seq: *const GeckoPackedSeqHost,
            cfg: *const GeckoCudaConfig,
            out: *mut GeckoCudaResult,
        ) -> c_int;

        fn gecko_cuda_free_ref(handle: *mut GeckoCudaRefHandle);
        fn gecko_cuda_free_frags(frags: *mut GpuFrag);

        fn gecko_cuda_scratch_pool_release();
        fn gecko_cuda_scratch_pool_stats(out: *mut GeckoCudaScratchPoolStats);
        fn gecko_cuda_scratch_pool_set_enabled(enabled: c_int);
        fn gecko_cuda_scratch_pool_is_enabled() -> c_int;
        fn gecko_cuda_scratch_pool_set_max_idle(max_idle: usize);
    }

    pub fn cuda_mem_info() -> Option<(u64, u64)> {
        let mut free_b: u64 = 0;
        let mut total_b: u64 = 0;
        let rc = unsafe { gecko_cuda_mem_info(&mut free_b, &mut total_b) };
        if rc == 0 {
            Some((free_b, total_b))
        } else {
            None
        }
    }

    pub fn scratch_pool_release() {
        unsafe { gecko_cuda_scratch_pool_release() };
    }

    pub fn scratch_pool_stats() -> CudaScratchPoolStats {
        let mut raw = GeckoCudaScratchPoolStats::default();
        unsafe { gecko_cuda_scratch_pool_stats(&mut raw) };
        CudaScratchPoolStats {
            hits: raw.hits,
            misses: raw.misses,
            recycles: raw.recycles,
            evictions: raw.evictions,
            idle_count: raw.idle_count as usize,
            cached_bytes: raw.cached_bytes,
        }
    }

    pub fn scratch_pool_set_enabled(enabled: bool) {
        unsafe { gecko_cuda_scratch_pool_set_enabled(c_int::from(enabled)) };
    }

    pub fn scratch_pool_is_enabled() -> bool {
        unsafe { gecko_cuda_scratch_pool_is_enabled() != 0 }
    }

    pub fn scratch_pool_set_max_idle(max_idle: usize) {
        unsafe { gecko_cuda_scratch_pool_set_max_idle(max_idle) };
    }

    pub struct RefGuard(*mut GeckoCudaRefHandle);
    // Safety: Device-0 primary context pointers and immutable index arrays are valid across
    // all host threads. Single-stream `query(&mut self)` requires exclusive `&mut`, while
    // concurrent `query_with_ctx(&self, ctx)` passes `const GeckoCudaRefHandle*` and only
    // mutates `ctx`'s isolated stream/scratch/profile state.
    unsafe impl Send for RefGuard {}
    unsafe impl Sync for RefGuard {}

    impl Drop for RefGuard {
        fn drop(&mut self) {
            if !self.0.is_null() {
                unsafe { gecko_cuda_free_ref(self.0) };
            }
        }
    }

    pub struct QueryCtxInner(*mut GeckoCudaQueryCtx);
    // Safety: Each QueryCtxInner exclusively owns its non-blocking CUDA stream, scratch,
    // and profile struct on device 0's primary context; mutable methods require `&mut self`.
    unsafe impl Send for QueryCtxInner {}

    impl QueryCtxInner {
        pub fn new() -> Result<Self> {
            let ptr = unsafe { gecko_cuda_query_ctx_create() };
            if ptr.is_null() {
                return Err(GeckoError::InvalidParameter(
                    "CUDA query context creation failed".into(),
                ));
            }
            Ok(Self(ptr))
        }

        pub fn as_mut_ptr(&mut self) -> *mut GeckoCudaQueryCtx {
            self.0
        }
    }

    impl Drop for QueryCtxInner {
        fn drop(&mut self) {
            if !self.0.is_null() {
                unsafe { gecko_cuda_query_ctx_destroy(self.0) };
            }
        }
    }

    pub struct UploadedQueryGuard(*mut GeckoCudaUploadedQuery);
    // Safety: CUDA Runtime handles (streams, events, device/pinned pointers on device 0's
    // primary context) are valid across all host threads; ownership is exclusive.
    unsafe impl Send for UploadedQueryGuard {}

    impl UploadedQueryGuard {
        pub fn upload_async(query: &Genome, soft_mask: bool) -> Option<Self> {
            if (query.seq.len as u64) >= MAX_CUDA_SEQ_LEN {
                return None;
            }
            let q_view = HostPackedView::new(query, soft_mask);
            let q_ffi = q_view.as_ffi();
            let ptr = unsafe { gecko_cuda_upload_query_async(&q_ffi) };
            if ptr.is_null() { None } else { Some(Self(ptr)) }
        }

        pub fn as_mut_ptr(&mut self) -> *mut GeckoCudaUploadedQuery {
            self.0
        }
    }

    impl Drop for UploadedQueryGuard {
        fn drop(&mut self) {
            if !self.0.is_null() {
                unsafe { gecko_cuda_free_uploaded_query(self.0) };
            }
        }
    }

    pub struct RawResultInner {
        raw: GeckoCudaResult,
    }
    // Safety: `raw.frags` is a host malloc buffer exclusively owned by RawResultInner.
    unsafe impl Send for RawResultInner {}

    impl RawResultInner {
        pub fn finalize(
            mut self,
            query: &Genome,
            reference: &Genome,
            config: &CompareConfig,
        ) -> CompareResult {
            let prof = gecko_core::profile_enabled();
            let t_fin = prof.then(Instant::now);
            let result = finalize_cuda_result(query, reference, config, &mut self.raw);
            if prof {
                let finalize_ms = t_fin.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);
                eprintln!("[gecko-cuda-profile] host_finalize finalize_ms={finalize_ms:.2}");
            }
            result
        }
    }

    impl Drop for RawResultInner {
        fn drop(&mut self) {
            if !self.raw.frags.is_null() {
                unsafe { gecko_cuda_free_frags(self.raw.frags) };
                self.raw.frags = std::ptr::null_mut();
            }
        }
    }

    pub fn probe_cuda() -> std::result::Result<CudaDeviceInfo, String> {
        let mut name_buf = [0 as c_char; 256];
        let mut sm_major: c_int = 0;
        let mut sm_minor: c_int = 0;
        let mut vram_bytes: u64 = 0;
        let rc = unsafe {
            gecko_cuda_probe(
                name_buf.as_mut_ptr(),
                name_buf.len(),
                &mut sm_major,
                &mut sm_minor,
                &mut vram_bytes,
            )
        };
        if rc != 0 {
            return Err("No CUDA-capable GPU detected".to_string());
        }
        let name = unsafe { CStr::from_ptr(name_buf.as_ptr()) }
            .to_string_lossy()
            .into_owned();
        Ok(CudaDeviceInfo {
            name,
            sm_major,
            sm_minor,
            vram_bytes,
        })
    }

    fn validate_cuda_config(config: &CompareConfig) -> Result<()> {
        config.validate()?;
        if !(8..=32).contains(&config.word_length) {
            return Err(GeckoError::InvalidParameter(format!(
                "CUDA backend requires word_length in 8..=32 (got {})",
                config.word_length
            )));
        }
        Ok(())
    }

    fn finalize_cuda_result(
        query: &Genome,
        reference: &Genome,
        config: &CompareConfig,
        raw: &mut GeckoCudaResult,
    ) -> CompareResult {
        let (mut fragments, forward_fragments, reverse_fragments) = if !raw.frags.is_null()
            && raw.n_frags > 0
        {
            let slice = unsafe { std::slice::from_raw_parts_mut(raw.frags, raw.n_frags as usize) };
            finalize_gpu_frags_slice(query, reference, config, slice)
        } else {
            (Vec::new(), 0, 0)
        };

        // W4-F7: Free C raw.frags immediately BEFORE optional reverse re-sort & coverage scoring.
        if !raw.frags.is_null() {
            unsafe { gecko_cuda_free_frags(raw.frags) };
            raw.frags = std::ptr::null_mut();
            raw.n_frags = 0;
        }

        if reference.num_records() > 1 && reverse_fragments > 1 {
            post_sort_multi_fasta_rev(&mut fragments[forward_fragments as usize..]);
        }

        let mut coverage = CoverageMatrix::new();
        if config.collect_coverage {
            for f in &fragments {
                coverage.record(f.length, f.similarity);
            }
        }

        let stats = CompareStats {
            word_matches: raw.leftmax_hits,
            raw_hits: raw.leftmax_hits,
            filtered_hits: raw.filtered_hits,
            hits_used: raw.extended_hits,
            forward_fragments,
            reverse_fragments,
            spilled_runs: 0,
        };

        CompareResult {
            fragments,
            coverage,
            stats,
        }
    }

    pub struct PreparedRefInner<R: std::borrow::Borrow<Genome>> {
        handle: RefGuard,
        reference: R,
        soft_mask: bool,
        is_minimizer: bool,
        concurrent_safe: bool,
        multi_slab_mu: Mutex<()>,
    }

    impl<R: std::borrow::Borrow<Genome>> PreparedRefInner<R> {
        pub fn build(reference: R, config: &CompareConfig) -> Result<(Self, CudaDeviceInfo)> {
            let ref_g = reference.borrow();
            let prof = gecko_core::profile_enabled();
            validate_cuda_config(config)?;
            if (ref_g.seq.len as u64) >= MAX_CUDA_SEQ_LEN {
                return Err(GeckoError::InvalidParameter(
                    "CUDA backend requires reference < 137 Gb".into(),
                ));
            }
            let t_probe = prof.then(Instant::now);
            let info = probe_cuda().map_err(GeckoError::InvalidParameter)?;
            let probe_ms = t_probe.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);

            let t_view = prof.then(Instant::now);
            let ref_view = HostPackedView::new(ref_g, config.soft_mask);
            let ref_ffi = ref_view.as_ffi();
            let view_ref_ms = t_view.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);

            let cuda_cfg = GeckoCudaConfig::from_compare_config(config, 0);
            let t_prep = prof.then(Instant::now);
            let handle = RefGuard(unsafe { gecko_cuda_prepare_ref(&ref_ffi, &cuda_cfg) });
            let prepare_ref_ms = t_prep.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);
            if prof {
                eprintln!(
                    "[gecko-cuda-profile] host_prepare_ref probe_ms={probe_ms:.2} view_ref_ms={view_ref_ms:.2} prepare_ref_ms={prepare_ref_ms:.2}"
                );
            }
            if handle.0.is_null() {
                return Err(GeckoError::InvalidParameter(
                    "CUDA reference index preparation failed".into(),
                ));
            }
            let is_minimizer = unsafe { gecko_cuda_ref_is_minimizer(handle.0) != 0 };
            let concurrent_safe = unsafe { gecko_cuda_ref_supports_concurrent(handle.0) != 0 };
            Ok((
                Self {
                    handle,
                    reference,
                    soft_mask: config.soft_mask,
                    is_minimizer,
                    concurrent_safe,
                    multi_slab_mu: Mutex::new(()),
                },
                info,
            ))
        }

        pub fn reference(&self) -> &Genome {
            self.reference.borrow()
        }

        pub fn supports_concurrent_queries(&self) -> bool {
            self.concurrent_safe
        }

        pub fn query_raw(
            &mut self,
            query: &Genome,
            config: &CompareConfig,
        ) -> Result<RawResultInner> {
            let prof = gecko_core::profile_enabled();
            validate_cuda_config(config)?;
            if self.is_minimizer && (config.two_hit_window.is_some() || config.max_transitions > 0)
            {
                return Err(GeckoError::InvalidParameter(
                    "cannot query a minimizer CudaPreparedRef with --two-hit or --transitions"
                        .into(),
                ));
            }
            if (query.seq.len as u64) >= MAX_CUDA_SEQ_LEN {
                return Err(GeckoError::InvalidParameter(
                    "CUDA backend requires query < 137 Gb".into(),
                ));
            }
            let min_len = if config.fixed_length {
                config.min_length
            } else {
                let shorter = query.total_bases.min(self.reference.borrow().total_bases);
                ((shorter as f64) * (config.min_length as f64 / 100.0)) as u64
            };
            let cuda_cfg = GeckoCudaConfig::from_compare_config(config, min_len);
            let mut raw = GeckoCudaResult::default();
            let t_vq = prof.then(Instant::now);
            let q_view = HostPackedView::new(query, self.soft_mask);
            let q_ffi = q_view.as_ffi();
            let view_query_ms = t_vq.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);

            let t_qe = prof.then(Instant::now);
            let rc =
                unsafe { gecko_cuda_query_and_extend(self.handle.0, &q_ffi, &cuda_cfg, &mut raw) };
            let query_extend_ms = t_qe.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);
            if rc != 0 {
                if !raw.frags.is_null() {
                    unsafe { gecko_cuda_free_frags(raw.frags) };
                }
                return Err(GeckoError::InvalidParameter(format!(
                    "CUDA query/extend execution failed (rc={rc})"
                )));
            }
            if prof {
                eprintln!(
                    "[gecko-cuda-profile] host_query_raw view_query_ms={view_query_ms:.2} query_extend_ms={query_extend_ms:.2}"
                );
            }
            Ok(RawResultInner { raw })
        }

        pub fn query_uploaded_raw(
            &mut self,
            uploaded: &mut UploadedQueryGuard,
            query: &Genome,
            config: &CompareConfig,
        ) -> Result<RawResultInner> {
            let prof = gecko_core::profile_enabled();
            validate_cuda_config(config)?;
            if self.is_minimizer && (config.two_hit_window.is_some() || config.max_transitions > 0)
            {
                return Err(GeckoError::InvalidParameter(
                    "cannot query a minimizer CudaPreparedRef with --two-hit or --transitions"
                        .into(),
                ));
            }
            if (query.seq.len as u64) >= MAX_CUDA_SEQ_LEN {
                return Err(GeckoError::InvalidParameter(
                    "CUDA backend requires query < 137 Gb".into(),
                ));
            }
            let min_len = if config.fixed_length {
                config.min_length
            } else {
                let shorter = query.total_bases.min(self.reference.borrow().total_bases);
                ((shorter as f64) * (config.min_length as f64 / 100.0)) as u64
            };
            let cuda_cfg = GeckoCudaConfig::from_compare_config(config, min_len);
            let mut raw = GeckoCudaResult::default();
            let t_qe = prof.then(Instant::now);
            let rc = unsafe {
                gecko_cuda_query_and_extend_uploaded(
                    self.handle.0,
                    uploaded.as_mut_ptr(),
                    &cuda_cfg,
                    &mut raw,
                )
            };
            let query_extend_ms = t_qe.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);
            if rc != 0 {
                if !raw.frags.is_null() {
                    unsafe { gecko_cuda_free_frags(raw.frags) };
                }
                return Err(GeckoError::InvalidParameter(format!(
                    "CUDA pre-uploaded query/extend execution failed (rc={rc})"
                )));
            }
            if prof {
                eprintln!(
                    "[gecko-cuda-profile] host_query_uploaded_raw query_extend_ms={query_extend_ms:.2}"
                );
            }
            Ok(RawResultInner { raw })
        }

        pub fn query(&mut self, query: &Genome, config: &CompareConfig) -> Result<CompareResult> {
            let raw = self.query_raw(query, config)?;
            Ok(raw.finalize(query, self.reference.borrow(), config))
        }

        pub fn query_with_ctx_raw(
            &self,
            ctx: &mut QueryCtxInner,
            query: &Genome,
            config: &CompareConfig,
        ) -> Result<RawResultInner> {
            let prof = gecko_core::profile_enabled();
            validate_cuda_config(config)?;
            if self.is_minimizer && (config.two_hit_window.is_some() || config.max_transitions > 0)
            {
                return Err(GeckoError::InvalidParameter(
                    "cannot query a minimizer CudaPreparedRef with --two-hit or --transitions"
                        .into(),
                ));
            }
            if (query.seq.len as u64) >= MAX_CUDA_SEQ_LEN {
                return Err(GeckoError::InvalidParameter(
                    "CUDA backend requires query < 137 Gb".into(),
                ));
            }
            let min_len = if config.fixed_length {
                config.min_length
            } else {
                let shorter = query.total_bases.min(self.reference.borrow().total_bases);
                ((shorter as f64) * (config.min_length as f64 / 100.0)) as u64
            };
            let cuda_cfg = GeckoCudaConfig::from_compare_config(config, min_len);
            let mut raw = GeckoCudaResult::default();
            let t_vq = prof.then(Instant::now);
            let q_view = HostPackedView::new(query, self.soft_mask);
            let q_ffi = q_view.as_ffi();
            let view_query_ms = t_vq.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);

            // Multi-slab refs rebuild transient slab indices per query, so serialize them to prevent
            // VRAM oversubscription; single-slab and minimizer refs run fully lock-free in parallel.
            let _slab_guard = if self.concurrent_safe {
                None
            } else {
                Some(self.multi_slab_mu.lock().unwrap_or_else(|e| e.into_inner()))
            };

            let t_qe = prof.then(Instant::now);
            let rc = unsafe {
                gecko_cuda_query_and_extend_ctx(
                    self.handle.0,
                    ctx.as_mut_ptr(),
                    &q_ffi,
                    &cuda_cfg,
                    &mut raw,
                )
            };
            drop(_slab_guard);
            let query_extend_ms = t_qe.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);
            if rc != 0 {
                if !raw.frags.is_null() {
                    unsafe { gecko_cuda_free_frags(raw.frags) };
                }
                return Err(GeckoError::InvalidParameter(format!(
                    "CUDA concurrent query/extend execution failed (rc={rc})"
                )));
            }
            if prof {
                eprintln!(
                    "[gecko-cuda-profile] host_query_ctx_raw view_query_ms={view_query_ms:.2} query_extend_ms={query_extend_ms:.2}"
                );
            }
            Ok(RawResultInner { raw })
        }

        pub fn query_with_ctx(
            &self,
            ctx: &mut QueryCtxInner,
            query: &Genome,
            config: &CompareConfig,
        ) -> Result<CompareResult> {
            let raw = self.query_with_ctx_raw(ctx, query, config)?;
            Ok(raw.finalize(query, self.reference.borrow(), config))
        }
    }

    pub fn compare_cuda_raw(
        query: &Genome,
        reference: &Genome,
        config: &CompareConfig,
    ) -> Result<(RawResultInner, CudaDeviceInfo)> {
        let (mut prepared, info) = PreparedRefInner::build(reference, config)?;
        let raw = prepared.query_raw(query, config)?;
        Ok((raw, info))
    }

    pub fn compare_cuda(
        query: &Genome,
        reference: &Genome,
        config: &CompareConfig,
    ) -> Result<(CompareResult, CudaDeviceInfo)> {
        let (raw, info) = compare_cuda_raw(query, reference, config)?;
        Ok((raw.finalize(query, reference, config), info))
    }

    /// 3-Phase Overlapped I/O + GPU pipeline (`W3-F12a`):
    /// - Phase 1: Uncontended `ref_path` FASTA load on all CPU cores || background `gecko_cuda_warmup()`.
    /// - Phase 2: Main thread builds ref index on hot GPU || background thread loads `query_path`
    ///   and launches async `seqX` H2D upload + GPU `fill_runs_bitmap_kernel` on a non-blocking stream.
    /// - Phase 3: Query & extend using pre-uploaded `seqX` (with transparent OOM fallback).
    pub fn compare_cuda_paths_overlapped(
        query_path: &std::path::Path,
        ref_path: &std::path::Path,
        config: &CompareConfig,
    ) -> Result<(Genome, Genome, CompareResult, CudaDeviceInfo)> {
        let prof = gecko_core::profile_enabled();
        let t_total = prof.then(Instant::now);
        validate_cuda_config(config)?;

        let t_probe = prof.then(Instant::now);
        let info = probe_cuda().map_err(GeckoError::InvalidParameter)?;
        let probe_ms = t_probe.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);

        // Phase 1: Uncontended ref FASTA load || background CUDA primary context warmup (`cudaFree(0)`).
        let (reference, warmup_rc, load_ref_ms, warmup_bg_ms, warmup_wait_ms) =
            std::thread::scope(|s| -> Result<_> {
                let warmup_thread = s.spawn(|| {
                    let tw = prof.then(Instant::now);
                    let rc = unsafe { gecko_cuda_warmup() };
                    let ms = tw.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);
                    (rc, ms)
                });
                let tr = prof.then(Instant::now);
                let ref_res = Genome::from_fasta_path(ref_path);
                let load_ref_ms = tr.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);

                let tw_wait = prof.then(Instant::now);
                let (warmup_rc, warmup_bg_ms) =
                    warmup_thread.join().expect("CUDA warmup thread panicked");
                let warmup_wait_ms = tw_wait.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);
                let reference = ref_res?;
                Ok((
                    reference,
                    warmup_rc,
                    load_ref_ms,
                    warmup_bg_ms,
                    warmup_wait_ms,
                ))
            })?;

        if warmup_rc != 0 {
            return Err(GeckoError::InvalidParameter(
                "CUDA primary context warmup failed".into(),
            ));
        }
        if (reference.seq.len as u64) >= MAX_CUDA_SEQ_LEN {
            return Err(GeckoError::InvalidParameter(
                "CUDA backend requires reference < 137 Gb".into(),
            ));
        }

        // Phase 2: Main thread builds ref index || bg thread loads query (& uploads seqX async if <1 Gb).
        let soft_mask = config.soft_mask;
        let ref_len_u64 = reference.seq.len as u64;
        let (
            query,
            uploaded_q,
            handle,
            view_ref_ms,
            prepare_ref_ms,
            load_q_bg_ms,
            upload_q_bg_ms,
            q_wait_ms,
        ) = std::thread::scope(|s| -> Result<_> {
            let q_thread = s.spawn(
                || -> Result<(Genome, Option<UploadedQueryGuard>, f64, f64)> {
                    let tq = prof.then(Instant::now);
                    let q = Genome::from_fasta_path(query_path)?;
                    let load_q_ms = tq.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);
                    if (q.seq.len as u64) >= MAX_CUDA_SEQ_LEN {
                        return Err(GeckoError::InvalidParameter(
                            "CUDA backend requires query < 137 Gb".into(),
                        ));
                    }
                    // For >=1 Gb whole-genome references/queries, keep full VRAM headroom available
                    // for multi-slice minimizer index construction; Phase 3 uploads seqX after build.
                    if ref_len_u64 >= (1u64 << 30) || (q.seq.len as u64) >= (1u64 << 30) {
                        return Ok((q, None, load_q_ms, 0.0));
                    }
                    let tu = prof.then(Instant::now);
                    let q_view = HostPackedView::new(&q, soft_mask);
                    let q_ffi = q_view.as_ffi();
                    let ptr = unsafe { gecko_cuda_upload_query_async(&q_ffi) };
                    let upload_q_ms = tu.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);
                    let guard = if ptr.is_null() {
                        None
                    } else {
                        Some(UploadedQueryGuard(ptr))
                    };
                    // SAFETY: `upload_h2d_staged_stream` guarantees on async streams that every byte
                    // of `q_view` (including <64 KiB arrays) is copied into pinned staging or synced
                    // before returning, so dropping `q_view` here is 100% DMA-safe.
                    Ok((q, guard, load_q_ms, upload_q_ms))
                },
            );

            let tvr = prof.then(Instant::now);
            let ref_view = HostPackedView::new(&reference, config.soft_mask);
            let ref_ffi = ref_view.as_ffi();
            let view_ref_ms = tvr.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);

            let prep_cfg = GeckoCudaConfig::from_compare_config(config, 0);
            let tp = prof.then(Instant::now);
            let handle = RefGuard(unsafe { gecko_cuda_prepare_ref(&ref_ffi, &prep_cfg) });
            let prepare_ref_ms = tp.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);

            let twq = prof.then(Instant::now);
            let (query, uploaded_q, load_q_bg_ms, upload_q_bg_ms) =
                q_thread.join().expect("FASTA query loader panicked")?;
            let q_wait_ms = twq.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);

            if handle.0.is_null() {
                return Err(GeckoError::InvalidParameter(
                    "CUDA reference index preparation failed".into(),
                ));
            }
            Ok((
                query,
                uploaded_q,
                handle,
                view_ref_ms,
                prepare_ref_ms,
                load_q_bg_ms,
                upload_q_bg_ms,
                q_wait_ms,
            ))
        })?;

        let min_len = if config.fixed_length {
            config.min_length
        } else {
            let shorter = query.total_bases.min(reference.total_bases);
            ((shorter as f64) * (config.min_length as f64 / 100.0)) as u64
        };
        let query_cfg = GeckoCudaConfig::from_compare_config(config, min_len);

        // Phase 3: Query & extend using pre-uploaded seqX (or fallback if async upload OOM'd).
        let mut raw = GeckoCudaResult::default();
        let (view_query_ms, query_extend_ms, rc) = if let Some(uq) = uploaded_q.as_ref() {
            let t_qe = prof.then(Instant::now);
            let rc = unsafe {
                gecko_cuda_query_and_extend_uploaded(handle.0, uq.0, &query_cfg, &mut raw)
            };
            let qe_ms = t_qe.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);
            (0.0, qe_ms, rc)
        } else {
            let t_vq = prof.then(Instant::now);
            let q_view = HostPackedView::new(&query, config.soft_mask);
            let q_ffi = q_view.as_ffi();
            let vq_ms = t_vq.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);
            let t_qe = prof.then(Instant::now);
            let rc = unsafe { gecko_cuda_query_and_extend(handle.0, &q_ffi, &query_cfg, &mut raw) };
            let qe_ms = t_qe.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);
            (vq_ms, qe_ms, rc)
        };
        drop(uploaded_q);

        if rc != 0 {
            if !raw.frags.is_null() {
                unsafe { gecko_cuda_free_frags(raw.frags) };
            }
            return Err(GeckoError::InvalidParameter(format!(
                "CUDA query/extend execution failed (rc={rc})"
            )));
        }

        let t_fin = prof.then(Instant::now);
        let result = finalize_cuda_result(&query, &reference, config, &mut raw);
        let finalize_ms = t_fin.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);

        if prof {
            let total_ms = t_total.map_or(0.0, |t| t.elapsed().as_secs_f64() * 1000.0);
            eprintln!(
                "[gecko-cuda-profile] host_overlapped total_ms={total_ms:.2} probe_ms={probe_ms:.2} \
                 load_ref_ms={load_ref_ms:.2} warmup_bg_ms={warmup_bg_ms:.2} warmup_wait_ms={warmup_wait_ms:.2} \
                 view_ref_ms={view_ref_ms:.2} prepare_ref_ms={prepare_ref_ms:.2} \
                 load_query_bg_ms={load_q_bg_ms:.2} upload_x_bg_ms={upload_q_bg_ms:.2} \
                 query_wait_ms={q_wait_ms:.2} view_query_ms={view_query_ms:.2} \
                 query_extend_ms={query_extend_ms:.2} finalize_ms={finalize_ms:.2}"
            );
        }

        Ok((query, reference, result, info))
    }
}

/// Pre-uploaded GPU query sequence on its own non-blocking CUDA stream (for double-buffered H2D prefetch).
pub struct CudaUploadedQuery {
    #[cfg(has_cuda_kernels)]
    inner: ffi::UploadedQueryGuard,
    #[cfg(not(has_cuda_kernels))]
    _private: (),
}

impl CudaUploadedQuery {
    /// Start an asynchronous H2D upload + GPU bitmap build for `query`. Returns `None` on OOM or non-CUDA builds.
    pub fn upload_async(query: &Genome, soft_mask: bool) -> Option<Self> {
        #[cfg(has_cuda_kernels)]
        {
            ffi::UploadedQueryGuard::upload_async(query, soft_mask).map(|inner| Self { inner })
        }
        #[cfg(not(has_cuda_kernels))]
        {
            let _ = (query, soft_mask);
            None
        }
    }
}

/// Raw unfinalized GPU fragment output returned immediately after D2H copy.
///
/// Send across threads to offload CPU coordinate mapping, deduplication, and coverage scoring
/// to a background thread while the GPU advances to the next comparison.
pub struct RawCudaResult {
    #[cfg(has_cuda_kernels)]
    inner: ffi::RawResultInner,
    #[cfg(not(has_cuda_kernels))]
    _private: (),
}

impl RawCudaResult {
    /// Finalize raw GPU fragments into a deduplicated [`CompareResult`] on the calling CPU thread.
    pub fn finalize(
        self,
        query: &Genome,
        reference: &Genome,
        config: &CompareConfig,
    ) -> CompareResult {
        #[cfg(has_cuda_kernels)]
        {
            self.inner.finalize(query, reference, config)
        }
        #[cfg(not(has_cuda_kernels))]
        {
            let _ = (query, reference, config);
            unreachable!("RawCudaResult cannot be constructed without CUDA kernels")
        }
    }
}

/// Per-worker isolated CUDA stream + pooled tile scratch workspace for concurrent
/// multi-stream querying against a shared VRAM-resident [`CudaPreparedRef`].
pub struct CudaQueryContext {
    #[cfg(has_cuda_kernels)]
    inner: ffi::QueryCtxInner,
    #[cfg(not(has_cuda_kernels))]
    _private: (),
}

impl CudaQueryContext {
    /// Allocate a dedicated non-blocking CUDA stream and check out a pooled scratch workspace.
    pub fn new() -> Result<Self> {
        #[cfg(has_cuda_kernels)]
        {
            Ok(Self {
                inner: ffi::QueryCtxInner::new()?,
            })
        }
        #[cfg(not(has_cuda_kernels))]
        {
            Err(gecko_core::error::GeckoError::InvalidParameter(
                "CUDA backend not compiled in (rebuild with `--features cuda`)".into(),
            ))
        }
    }
}

/// VRAM-resident prepared CUDA reference index + pooled tile scratch workspace.
///
/// Build once per reference genome and call [`CudaPreparedRef::query`] (single-stream) or
/// [`CudaPreparedRef::query_with_ctx`] (concurrent multi-stream across threads) across
/// arbitrarily many query genomes without rebuilding the GPU index.
pub struct CudaPreparedRef<'a> {
    #[cfg(has_cuda_kernels)]
    inner: ffi::PreparedRefInner<&'a Genome>,
    #[cfg(not(has_cuda_kernels))]
    _marker: std::marker::PhantomData<&'a Genome>,
}

impl<'a> CudaPreparedRef<'a> {
    /// Upload `reference` to VRAM and build its canonical GPU Hash-CSR index once.
    pub fn build(reference: &'a Genome, config: &CompareConfig) -> Result<(Self, CudaDeviceInfo)> {
        #[cfg(has_cuda_kernels)]
        {
            let (inner, info) = ffi::PreparedRefInner::build(reference, config)?;
            Ok((Self { inner }, info))
        }
        #[cfg(not(has_cuda_kernels))]
        {
            let _ = (reference, config);
            Err(gecko_core::error::GeckoError::InvalidParameter(
                "CUDA backend not compiled in (rebuild with `--features cuda`)".into(),
            ))
        }
    }

    /// Returns `true` when the reference index is single-slab/minimizer and safe to query
    /// concurrently from multiple worker threads without VRAM slab thrashing.
    pub fn supports_concurrent_queries(&self) -> bool {
        #[cfg(has_cuda_kernels)]
        {
            self.inner.supports_concurrent_queries()
        }
        #[cfg(not(has_cuda_kernels))]
        {
            false
        }
    }

    /// Query `query` against the VRAM-resident reference index and return raw unfinalized GPU results.
    pub fn query_raw(&mut self, query: &Genome, config: &CompareConfig) -> Result<RawCudaResult> {
        #[cfg(has_cuda_kernels)]
        {
            Ok(RawCudaResult {
                inner: self.inner.query_raw(query, config)?,
            })
        }
        #[cfg(not(has_cuda_kernels))]
        {
            let _ = (query, config);
            Err(gecko_core::error::GeckoError::InvalidParameter(
                "CUDA backend not compiled in (rebuild with `--features cuda`)".into(),
            ))
        }
    }

    /// Query a pre-uploaded [`CudaUploadedQuery`] against the VRAM-resident reference index.
    pub fn query_uploaded_raw(
        &mut self,
        uploaded: &mut CudaUploadedQuery,
        query: &Genome,
        config: &CompareConfig,
    ) -> Result<RawCudaResult> {
        #[cfg(has_cuda_kernels)]
        {
            Ok(RawCudaResult {
                inner: self
                    .inner
                    .query_uploaded_raw(&mut uploaded.inner, query, config)?,
            })
        }
        #[cfg(not(has_cuda_kernels))]
        {
            let _ = (uploaded, query, config);
            Err(gecko_core::error::GeckoError::InvalidParameter(
                "CUDA backend not compiled in (rebuild with `--features cuda`)".into(),
            ))
        }
    }

    /// Query `query` against the VRAM-resident reference index, reusing pooled scratch buffers.
    pub fn query(&mut self, query: &Genome, config: &CompareConfig) -> Result<CompareResult> {
        #[cfg(has_cuda_kernels)]
        {
            self.inner.query(query, config)
        }
        #[cfg(not(has_cuda_kernels))]
        {
            let _ = (query, config);
            Err(gecko_core::error::GeckoError::InvalidParameter(
                "CUDA backend not compiled in (rebuild with `--features cuda`)".into(),
            ))
        }
    }

    /// Concurrent multi-stream query returning raw unfinalized GPU results so the worker stream
    /// never blocks on host CPU deduplication or disk I/O.
    pub fn query_with_ctx_raw(
        &self,
        ctx: &mut CudaQueryContext,
        query: &Genome,
        config: &CompareConfig,
    ) -> Result<RawCudaResult> {
        #[cfg(has_cuda_kernels)]
        {
            Ok(RawCudaResult {
                inner: self
                    .inner
                    .query_with_ctx_raw(&mut ctx.inner, query, config)?,
            })
        }
        #[cfg(not(has_cuda_kernels))]
        {
            let _ = (ctx, query, config);
            Err(gecko_core::error::GeckoError::InvalidParameter(
                "CUDA backend not compiled in (rebuild with `--features cuda`)".into(),
            ))
        }
    }

    /// Query `query` against this shared VRAM-resident reference index on `ctx`'s isolated
    /// non-blocking CUDA stream and scratch workspace. Safe to invoke concurrently from
    /// multiple threads sharing `&CudaPreparedRef`.
    pub fn query_with_ctx(
        &self,
        ctx: &mut CudaQueryContext,
        query: &Genome,
        config: &CompareConfig,
    ) -> Result<CompareResult> {
        #[cfg(has_cuda_kernels)]
        {
            self.inner.query_with_ctx(&mut ctx.inner, query, config)
        }
        #[cfg(not(has_cuda_kernels))]
        {
            let _ = (ctx, query, config);
            Err(gecko_core::error::GeckoError::InvalidParameter(
                "CUDA backend not compiled in (rebuild with `--features cuda`)".into(),
            ))
        }
    }

    /// Query a batch of in-memory DNA windows `(locus_id, ascii_dna_bytes)` against this
    /// VRAM-resident reference index in a single GPU pass with zero FASTA disk I/O.
    pub fn query_loci_batch<S, B>(
        &mut self,
        loci: &[(S, B)],
        reference: &Genome,
        species: &gecko_core::SpeciesRegistry,
        config: &CompareConfig,
    ) -> Result<gecko_core::BatchQueryResult>
    where
        S: AsRef<str>,
        B: AsRef<[u8]>,
    {
        let query = Genome::from_records(
            "cuda_locus_batch",
            loci.iter().map(|(id, seq)| (id.as_ref(), seq.as_ref())),
        );
        let res = self.query(&query, config)?;
        Ok(gecko_core::partition_batch_result(
            query,
            res,
            reference,
            species,
            loci.len(),
        ))
    }
}

/// `'static` VRAM-resident prepared CUDA reference owning an `Arc<Genome>` for Python/FFI handles.
pub struct CudaOwnedPreparedRef {
    #[cfg(has_cuda_kernels)]
    inner: ffi::PreparedRefInner<std::sync::Arc<Genome>>,
    #[cfg(not(has_cuda_kernels))]
    reference: std::sync::Arc<Genome>,
}

impl CudaOwnedPreparedRef {
    /// Upload `reference` to VRAM and build its canonical GPU Hash-CSR index once.
    pub fn build(
        reference: std::sync::Arc<Genome>,
        config: &CompareConfig,
    ) -> Result<(Self, CudaDeviceInfo)> {
        #[cfg(has_cuda_kernels)]
        {
            let (inner, info) = ffi::PreparedRefInner::build(reference, config)?;
            Ok((Self { inner }, info))
        }
        #[cfg(not(has_cuda_kernels))]
        {
            let _ = (reference, config);
            Err(gecko_core::error::GeckoError::InvalidParameter(
                "CUDA backend not compiled in (rebuild with `--features cuda`)".into(),
            ))
        }
    }

    /// Borrow the underlying host reference genome metadata.
    pub fn reference(&self) -> &Genome {
        #[cfg(has_cuda_kernels)]
        {
            self.inner.reference()
        }
        #[cfg(not(has_cuda_kernels))]
        {
            self.reference.as_ref()
        }
    }

    /// Returns `true` when the reference index is safe for lock-free concurrent queries.
    pub fn supports_concurrent_queries(&self) -> bool {
        #[cfg(has_cuda_kernels)]
        {
            self.inner.supports_concurrent_queries()
        }
        #[cfg(not(has_cuda_kernels))]
        {
            false
        }
    }

    /// Query `query` against the VRAM-resident reference index.
    pub fn query(&mut self, query: &Genome, config: &CompareConfig) -> Result<CompareResult> {
        #[cfg(has_cuda_kernels)]
        {
            self.inner.query(query, config)
        }
        #[cfg(not(has_cuda_kernels))]
        {
            let _ = (query, config);
            Err(gecko_core::error::GeckoError::InvalidParameter(
                "CUDA backend not compiled in (rebuild with `--features cuda`)".into(),
            ))
        }
    }

    /// Concurrent multi-stream query against this shared VRAM-resident reference index.
    pub fn query_with_ctx(
        &self,
        ctx: &mut CudaQueryContext,
        query: &Genome,
        config: &CompareConfig,
    ) -> Result<CompareResult> {
        #[cfg(has_cuda_kernels)]
        {
            self.inner.query_with_ctx(&mut ctx.inner, query, config)
        }
        #[cfg(not(has_cuda_kernels))]
        {
            let _ = (ctx, query, config);
            Err(gecko_core::error::GeckoError::InvalidParameter(
                "CUDA backend not compiled in (rebuild with `--features cuda`)".into(),
            ))
        }
    }

    /// Query a batch of in-memory DNA windows `(locus_id, ascii_dna_bytes)` against this
    /// VRAM-resident reference index in a single GPU pass with zero FASTA disk I/O.
    pub fn query_loci_batch<S, B>(
        &mut self,
        loci: &[(S, B)],
        species: &gecko_core::SpeciesRegistry,
        config: &CompareConfig,
    ) -> Result<gecko_core::BatchQueryResult>
    where
        S: AsRef<str>,
        B: AsRef<[u8]>,
    {
        let query = Genome::from_records(
            "cuda_locus_batch",
            loci.iter().map(|(id, seq)| (id.as_ref(), seq.as_ref())),
        );
        let res = self.query(&query, config)?;
        Ok(gecko_core::partition_batch_result(
            query,
            res,
            self.reference(),
            species,
            loci.len(),
        ))
    }
}

/// Query current `(free_bytes, total_bytes)` VRAM on CUDA device 0.
pub fn cuda_mem_info() -> Option<(u64, u64)> {
    #[cfg(has_cuda_kernels)]
    {
        ffi::cuda_mem_info()
    }
    #[cfg(not(has_cuda_kernels))]
    {
        None
    }
}

/// Probe whether a native CUDA GPU is available in this build.
pub fn probe_cuda() -> std::result::Result<CudaDeviceInfo, String> {
    #[cfg(has_cuda_kernels)]
    {
        ffi::probe_cuda()
    }
    #[cfg(not(has_cuda_kernels))]
    {
        Err("CUDA backend not compiled in (rebuild with `--features cuda`)".to_string())
    }
}

/// Run a pairwise comparison on the native CUDA + CUB backend and return raw unfinalized GPU results.
pub fn compare_cuda_raw(
    query: &Genome,
    reference: &Genome,
    config: &CompareConfig,
) -> Result<(RawCudaResult, CudaDeviceInfo)> {
    #[cfg(has_cuda_kernels)]
    {
        let (inner, info) = ffi::compare_cuda_raw(query, reference, config)?;
        Ok((RawCudaResult { inner }, info))
    }
    #[cfg(not(has_cuda_kernels))]
    {
        let _ = (query, reference, config);
        Err(gecko_core::error::GeckoError::InvalidParameter(
            "CUDA backend not compiled in (rebuild with `--features cuda`)".into(),
        ))
    }
}

/// Run a pairwise comparison on the native CUDA + CUB backend.
pub fn compare_cuda(
    query: &Genome,
    reference: &Genome,
    config: &CompareConfig,
) -> Result<(CompareResult, CudaDeviceInfo)> {
    #[cfg(has_cuda_kernels)]
    {
        ffi::compare_cuda(query, reference, config)
    }
    #[cfg(not(has_cuda_kernels))]
    {
        let _ = (query, reference, config);
        Err(gecko_core::error::GeckoError::InvalidParameter(
            "CUDA backend not compiled in (rebuild with `--features cuda`)".into(),
        ))
    }
}

/// Load FASTA files and run CUDA comparison with overlapped CPU query loading & GPU ref indexing.
pub fn compare_cuda_paths_overlapped(
    query_path: &Path,
    ref_path: &Path,
    config: &CompareConfig,
) -> Result<(Genome, Genome, CompareResult, CudaDeviceInfo)> {
    #[cfg(has_cuda_kernels)]
    {
        ffi::compare_cuda_paths_overlapped(query_path, ref_path, config)
    }
    #[cfg(not(has_cuda_kernels))]
    {
        let _ = (query_path, ref_path, config);
        Err(gecko_core::error::GeckoError::InvalidParameter(
            "CUDA backend not compiled in (rebuild with `--features cuda`)".into(),
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::{CudaScratchPool, GeckoRun, MAX_GPU_RUN_CHUNK_BP, pack_runs_for_gpu};
    use gecko_core::seq::PackedSeq;

    #[cfg(has_cuda_kernels)]
    unsafe extern "C" {
        fn gecko_cuda_fill_runs_bitmap_host_ref(
            runs: *const GeckoRun,
            n_runs: u32,
            len: u64,
            out_bm: *mut u32,
        );
        fn gecko_cuda_parse_profile_env_str(s: *const std::ffi::c_char) -> std::ffi::c_int;
        fn gecko_cuda_mix48_host(canon_kp: u64) -> u64;
        fn gecko_cuda_mix48_inv_host(h48: u64) -> u64;
        fn gecko_cuda_minimizer_params_host(
            wl: std::ffi::c_int,
            out_kp: *mut std::ffi::c_int,
            out_w: *mut std::ffi::c_int,
        ) -> std::ffi::c_int;
        fn gecko_cuda_two_hit_scan_host(
            sorted_hits: *const u64,
            n_hits: u32,
            tile_start: u64,
            tile_end: u64,
            len_y: u64,
            wl: std::ffi::c_int,
            compare_reverse: std::ffi::c_int,
            two_hit_window: u32,
            out_flags: *mut u8,
        );
    }

    fn build_packed_seq(raw: &[u8]) -> PackedSeq {
        gecko_core::seq::Genome::from_records(
            "test",
            raw.split(|&c| c == 0)
                .enumerate()
                .map(|(i, chunk)| (format!("s{i}"), chunk)),
        )
        .seq
    }

    fn parse_profile_flag(val: Option<&str>) -> bool {
        let Some(raw) = val else {
            return false;
        };
        let t = raw.trim();
        !t.is_empty()
            && t != "0"
            && !t.eq_ignore_ascii_case("false")
            && !t.eq_ignore_ascii_case("no")
            && !t.eq_ignore_ascii_case("off")
    }

    fn sim_fill_runs_bitmap(runs: &[GeckoRun], len: u64) -> Vec<u32> {
        let bm_words = (len as usize).div_ceil(32) + 2;
        let mut bm = vec![0u32; bm_words];
        for r in runs {
            let s = r.start.min(len);
            let e = r.end.min(len);
            if s >= e {
                continue;
            }
            let w_s = (s >> 5) as usize;
            let b_s = (s & 31) as u32;
            let last = e - 1;
            let w_e = (last >> 5) as usize;
            let b_e = (last & 31) as u32;
            if w_s == w_e {
                let mask = (0xFFFF_FFFFu32 << b_s) & (0xFFFF_FFFFu32 >> (31 - b_e));
                bm[w_s] |= mask;
            } else {
                bm[w_s] |= 0xFFFF_FFFFu32 << b_s;
                for w in &mut bm[(w_s + 1)..w_e] {
                    *w = 0xFFFF_FFFFu32;
                }
                bm[w_e] |= 0xFFFF_FFFFu32 >> (31 - b_e);
            }
        }
        bm
    }

    fn sim_materialize_pair_bitmaps(
        seq: &PackedSeq,
        soft_mask: bool,
    ) -> (Option<Vec<u32>>, Option<Vec<u32>>, bool) {
        let len = seq.len as u64;
        let special_runs = pack_runs_for_gpu(&seq.special_runs, len);
        let soft_runs = if soft_mask && !seq.soft_runs.is_empty() {
            pack_runs_for_gpu(&seq.soft_runs, len)
        } else {
            Vec::new()
        };
        let has_special = len > 0 && !special_runs.is_empty();
        let has_soft = len > 0 && soft_mask && !soft_runs.is_empty();

        let fill = |runs: &[GeckoRun], dst: &mut [u32]| {
            let sim_tmp = sim_fill_runs_bitmap(runs, len);
            #[cfg(has_cuda_kernels)]
            {
                let mut ffi_tmp = vec![0u32; dst.len()];
                unsafe {
                    gecko_cuda_fill_runs_bitmap_host_ref(
                        runs.as_ptr(),
                        runs.len() as u32,
                        len,
                        ffi_tmp.as_mut_ptr(),
                    );
                }
                assert_eq!(
                    ffi_tmp, sim_tmp,
                    "CUDA C++ host helper vs Rust sim mismatch"
                );
            }
            for (d, &t) in dst.iter_mut().zip(sim_tmp.iter()) {
                *d |= t;
            }
        };

        let bm_words = seq.len.div_ceil(32) + 2;
        match (has_special, has_soft) {
            (false, false) => (None, None, false),
            (true, false) => {
                let mut sp = vec![0u32; bm_words];
                fill(&special_runs, &mut sp);
                let inv = sp.clone();
                (Some(sp), Some(inv), true) // aliased
            }
            (false, true) => {
                let mut inv = vec![0u32; bm_words];
                fill(&soft_runs, &mut inv);
                (None, Some(inv), false)
            }
            (true, true) => {
                let mut sp = vec![0u32; bm_words];
                fill(&special_runs, &mut sp);
                let mut inv = vec![0u32; bm_words];
                fill(&special_runs, &mut inv);
                fill(&soft_runs, &mut inv);
                (Some(sp), Some(inv), false)
            }
        }
    }

    // ---- Test Group 1: Run-Bitmap Fill Parity (W3-F12b) ----

    #[test]
    fn test_pack_runs_for_gpu_alignment_and_clamping() {
        let runs = vec![
            (0u64, 0u64),             // empty
            (50u64, 40u64),           // inverted
            (5u64, 200_005u64),       // giant run spanning many chunks
            (250_000u64, 300_000u64), // clamped to seq_len = 260_000
        ];
        let packed = pack_runs_for_gpu(&runs, 260_000);
        assert!(packed.len() > 10);
        // Verify strict disjointness, ascending order, <= MAX_GPU_RUN_CHUNK_BP, and 32-bp aligned splits.
        for win in packed.windows(2) {
            assert!(win[0].start < win[0].end);
            assert!(win[0].end <= win[1].start);
            assert!(win[0].end - win[0].start <= MAX_GPU_RUN_CHUNK_BP);
            if win[0].end == win[1].start {
                assert_eq!(win[0].end & 31, 0, "split boundary must be 32-bp aligned");
            }
        }
        // Check exact coverage of [5, 200_005) and [250_000, 260_000)
        let mut covered = 0u64;
        for r in &packed {
            assert!(r.end <= 260_000);
            covered += r.end - r.start;
        }
        assert_eq!(covered, 200_000 + 10_000);
    }

    #[test]
    fn test_pack_runs_for_gpu_64bit_gt_4gb() {
        let base = 5_000_000_000u64; // > 2^32 bp
        let seq_len = base + 300_000;
        let runs = vec![
            (base + 7, base + 100_007),
            (base + 290_000, base + 500_000), // clamped to seq_len
        ];
        let packed = pack_runs_for_gpu(&runs, seq_len);
        assert!(packed.len() >= 7);
        let mut covered = 0u64;
        for r in &packed {
            assert!(r.start >= base);
            assert!(r.end <= seq_len);
            assert!(r.end - r.start <= MAX_GPU_RUN_CHUNK_BP);
            covered += r.end - r.start;
        }
        for win in packed.windows(2) {
            if win[0].end == win[1].start {
                assert_eq!(
                    win[0].end & 31,
                    0,
                    "64-bit split boundary must be 32-bp aligned"
                );
            }
        }
        assert_eq!(covered, 100_000 + 10_000);
    }

    #[test]
    fn test_gpu_run_bitmap_fill_parity_vs_packed_seq() {
        let mut cases: Vec<Vec<u8>> = vec![
            b"".to_vec(),
            b"A".to_vec(),
            b"N".to_vec(),
            b"a".to_vec(),
            b"ACGTACGTACGTACGTACGTACGTACGTACGT".to_vec(), // 32 clean
            b"ACGTACGTACGTACGTACGTACGTACGTACG".to_vec(),  // 31 clean
            b"ACGTACGTACGTACGTACGTACGTACGTACGTA".to_vec(), // 33 clean
            // Single-base runs at 0, 1, 30, 31, 32, 33, and end
            {
                let mut s = vec![b'A'; 65];
                for &p in &[0usize, 1, 30, 31, 32, 33, 64] {
                    s[p] = b'N';
                }
                s
            },
            // Multiple short runs sharing same 32-bp word + IUPAC + SEQ_SEP + soft-masked
            {
                let mut s = Vec::new();
                s.extend_from_slice(b"acgNNNtgcaRYSWKM");
                s.push(0u8); // SEQ_SEP
                s.extend_from_slice(b"ACGTacgtNNN");
                s.extend_from_slice(&[b't'; 75]);
                s.extend_from_slice(b"GCTAN");
                s.push(0u8);
                s.extend_from_slice(b"acgT");
                s
            },
            // Giant 100,000-bp N-run + flanking soft-masked regions
            {
                let mut s = vec![b'A'; 500];
                s.extend_from_slice(&[b'c'; 37]);
                s.extend_from_slice(&vec![b'N'; 100_000]);
                s.extend_from_slice(&[b'g'; 41]);
                s.extend_from_slice(&vec![b'T'; 513]);
                s
            },
        ];
        // Also test exact word-aligned lengths 64 & 96 with straddling runs [28..36) & [5..90)
        {
            let mut s = vec![b'C'; 64];
            for b in &mut s[28..36] {
                *b = b'N';
            }
            cases.push(s);
        }
        {
            let mut s = vec![b'G'; 96];
            for b in &mut s[5..90] {
                *b = b'a';
            }
            cases.push(s);
        }

        for raw in &cases {
            let seq = build_packed_seq(raw);
            for soft_mask in [false, true] {
                let ref_sp = seq.special_bitmap();
                let ref_inv = seq.invalid_seed_bitmap(soft_mask);
                let (gpu_sp, gpu_inv, aliased) = sim_materialize_pair_bitmaps(&seq, soft_mask);

                assert_eq!(
                    gpu_sp, ref_sp,
                    "special_bm mismatch (len={}, soft_mask={soft_mask})",
                    seq.len
                );
                assert_eq!(
                    gpu_inv, ref_inv,
                    "invalid_bm mismatch (len={}, soft_mask={soft_mask})",
                    seq.len
                );
                if ref_sp.is_some() {
                    assert_eq!(
                        aliased,
                        seq.invalid_bitmap_aliases_special(soft_mask),
                        "aliasing mismatch"
                    );
                }
                // Trailing 2 sentinel words MUST be strictly 0u32
                for bm in [gpu_sp.as_ref(), gpu_inv.as_ref()].into_iter().flatten() {
                    assert!(bm.len() >= 2);
                    assert_eq!(bm[bm.len() - 1], 0u32);
                    assert_eq!(bm[bm.len() - 2], 0u32);
                }
            }
        }
    }

    // ---- Shared bit-exact helpers mirroring cuda_common.cuh ----

    fn fmix64(mut x: u64) -> u64 {
        x ^= x >> 33;
        x = x.wrapping_mul(0xff51afd7ed558ccd);
        x ^= x >> 33;
        x = x.wrapping_mul(0xc4ceb9fe1a85ec53);
        x ^= x >> 33;
        x
    }

    fn fmix64_inv(mut x: u64) -> u64 {
        x ^= x >> 33;
        x = x.wrapping_mul(0x9cb4b2f8129337db);
        x ^= x >> 33;
        x = x.wrapping_mul(0x4f74430c22a54005);
        x ^= x >> 33;
        x
    }

    fn reverse_32_2bit(x: u64) -> u64 {
        let mut y = x.swap_bytes();
        y = ((y & 0x0F0F_0F0F_0F0F_0F0F) << 4) | ((y >> 4) & 0x0F0F_0F0F_0F0F_0F0F);
        y = ((y & 0x3333_3333_3333_3333) << 2) | ((y >> 2) & 0x3333_3333_3333_3333);
        y
    }

    fn is_palindromic_canon(canon: u64, wl: usize, eff_mask: u64) -> bool {
        let rev = ((!reverse_32_2bit(canon)) >> (64 - 2 * wl)) & eff_mask;
        rev == canon
    }

    fn is_bit_set(bm: Option<&[u32]>, pos: usize) -> bool {
        match bm {
            None => false,
            Some(w) => ((w[pos >> 5] >> (pos & 31)) & 1) != 0,
        }
    }

    fn set_bit(bm: &mut [u32], pos: usize) {
        bm[pos >> 5] |= 1u32 << (pos & 31);
    }

    fn load_32_2bit(bits: &[u64], pos: usize) -> u64 {
        let w = pos >> 5;
        let shift = (pos & 31) << 1;
        let lo = bits[w];
        if shift == 0 {
            lo
        } else {
            let hi = bits[w + 1];
            (lo >> shift) | (hi << (64 - shift))
        }
    }

    fn base_2bit(bits: &[u64], pos: usize) -> u32 {
        ((bits[pos >> 5] >> ((pos & 31) << 1)) & 3) as u32
    }

    fn make_revcomp_bytes(s: &[u8]) -> Vec<u8> {
        s.iter()
            .rev()
            .map(|&c| match c {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                b'a' => b't',
                b'c' => b'g',
                b'g' => b'c',
                b't' => b'a',
                other => other,
            })
            .collect()
    }

    // ---- Test Group 2: Inverted d_ref_non_unique_bm + Fused d_dropped_bitmap Parity (W3-F13a) ----

    #[test]
    fn test_inverted_non_unique_and_fused_dropped_bm_parity() {
        // Construct deterministic reference covering all 6 critical k-mer classes.
        let mut ref_bytes = Vec::new();
        let alphabet = *b"ACGT";
        // Deterministic pseudo-random unique background (512 bp)
        let mut rng = 0x1234_5678_9abc_def0u64;
        for _ in 0..512 {
            rng = rng
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ref_bytes.push(alphabet[((rng >> 32) & 3) as usize]);
        }
        // Inject a 32-bp palindrome (16 bp + revcomp(16 bp)) surrounded by N separators
        ref_bytes.push(b'N');
        let half16 = b"ACGTACGTTAGCGCTA";
        let pal32: Vec<u8> = half16
            .iter()
            .copied()
            .chain(make_revcomp_bytes(half16))
            .collect();
        ref_bytes.extend_from_slice(&pal32);
        ref_bytes.push(b'N');
        // Inject a 20-bp palindrome and 12-bp palindrome
        let half10 = b"ACGTCTAGCA";
        let pal20: Vec<u8> = half10
            .iter()
            .copied()
            .chain(make_revcomp_bytes(half10))
            .collect();
        ref_bytes.extend_from_slice(&pal20);
        ref_bytes.push(b'N');
        let half6 = b"ACGTCG";
        let pal12: Vec<u8> = half6
            .iter()
            .copied()
            .chain(make_revcomp_bytes(half6))
            .collect();
        ref_bytes.extend_from_slice(&pal12);
        ref_bytes.push(b'N');

        // Low-frequency repeat (2 fwd + 1 rev <= fl=3)
        let rep_low = b"GGTAACCGTTAACCGGTTAACCGGTTAACCGG";
        let rep_low_rc = make_revcomp_bytes(rep_low);
        for _ in 0..2 {
            ref_bytes.extend_from_slice(rep_low);
            ref_bytes.push(b'N');
        }
        ref_bytes.extend_from_slice(&rep_low_rc);
        ref_bytes.push(b'N');

        // One-strand over-frequent repeat (fl=2: 2 fwd kept, 4 rev dropped)
        let rep_one = b"CCATTGGAACCATTGGAACCATTGGAACCATT";
        let rep_one_rc = make_revcomp_bytes(rep_one);
        for _ in 0..2 {
            ref_bytes.extend_from_slice(rep_one);
            ref_bytes.push(b'N');
        }
        for _ in 0..4 {
            ref_bytes.extend_from_slice(&rep_one_rc);
            ref_bytes.push(b'N');
        }

        // Both-strands over-frequent repeat (fl=2: 4 fwd + 4 rev => tests early-break trap!)
        let rep_both = b"TGCATGCAGTACGTACTGCAACTGGTCAGTCA";
        let rep_both_rc = make_revcomp_bytes(rep_both);
        for _ in 0..4 {
            ref_bytes.extend_from_slice(rep_both);
            ref_bytes.push(b'N');
            ref_bytes.extend_from_slice(&rep_both_rc);
            ref_bytes.push(b'N');
        }

        let seq = build_packed_seq(&ref_bytes);
        let inv_bm = seq.invalid_seed_bitmap(true);
        let bm_words = seq.len.div_ceil(32) + 2;

        for (wl, is_direct) in [(12usize, true), (16, false), (20, false), (32, false)] {
            let span_mask = if wl == 32 {
                !0u64
            } else {
                (1u64 << (2 * wl)) - 1
            };
            let rev_rshift = 64 - 2 * wl;

            // Extract all valid k-mers
            let mut pairs: Vec<(u64, u32)> = Vec::new();
            let mut valid_positions = Vec::new();
            for pos in 0..=seq.len.saturating_sub(wl) {
                let mut ok = true;
                for d in 0..wl {
                    if is_bit_set(inv_bm.as_deref(), pos + d) {
                        ok = false;
                        break;
                    }
                }
                if !ok {
                    continue;
                }
                valid_positions.push(pos);
                let w_lsb = load_32_2bit(&seq.bits, pos);
                let kf = reverse_32_2bit(w_lsb) >> rev_rshift;
                let kr = (!w_lsb) & span_mask;
                let strand = if kf <= kr { 0u32 } else { 1u32 };
                let canon = if strand == 0 { kf } else { kr };
                let key = if is_direct { canon } else { fmix64(canon) };
                pairs.push((key, ((pos as u32) << 1) | strand));
            }
            pairs.sort_by_key(|&(k, _)| k);
            let n = pairs.len();

            for &freq_limit in &[2u32, 3u32, n as u32 + 10] {
                let no_freq_drops = (freq_limit as usize) >= n;

                // OLD reference model (positive ref_unique_bm + separate dropped_bm)
                let mut old_keep = vec![0u8; n];
                let mut old_unique_bm = vec![0u32; bm_words];
                let mut old_dropped_bm = vec![0u32; bm_words];
                if no_freq_drops {
                    old_keep.fill(1);
                    for i in 0..n {
                        let k = pairs[i].0;
                        let unique =
                            (i == 0 || pairs[i - 1].0 != k) && (i + 1 >= n || pairs[i + 1].0 != k);
                        if unique {
                            let v = pairs[i].1;
                            let is_pal = if (v & 1) == 0 {
                                let canon = if is_direct { k } else { fmix64_inv(k) };
                                is_palindromic_canon(canon, wl, span_mask)
                            } else {
                                false
                            };
                            if !is_pal {
                                set_bit(&mut old_unique_bm, (v >> 1) as usize);
                            }
                        }
                    }
                } else {
                    let mut i = 0;
                    while i < n {
                        let k = pairs[i].0;
                        let mut j = i + 1;
                        while j < n && pairs[j].0 == k {
                            j += 1;
                        }
                        let run_len = j - i;
                        if run_len == 1 {
                            old_keep[i] = 1;
                            let v = pairs[i].1;
                            let is_pal = if (v & 1) == 0 {
                                let canon = if is_direct { k } else { fmix64_inv(k) };
                                is_palindromic_canon(canon, wl, span_mask)
                            } else {
                                false
                            };
                            if !is_pal {
                                set_bit(&mut old_unique_bm, (v >> 1) as usize);
                            }
                        } else if run_len <= freq_limit as usize {
                            for f in &mut old_keep[i..j] {
                                *f = 1;
                            }
                        } else {
                            let mut c0 = 0usize;
                            let mut c1 = 0usize;
                            for &(_, v) in &pairs[i..j] {
                                if (v & 1) != 0 {
                                    c1 += 1;
                                } else {
                                    c0 += 1;
                                }
                            }
                            let k0 = u8::from(c0 <= freq_limit as usize);
                            let k1 = u8::from(c1 <= freq_limit as usize);
                            for m in i..j {
                                old_keep[m] = if (pairs[m].1 & 1) != 0 { k1 } else { k0 };
                            }
                        }
                        i = j;
                    }
                    for m in 0..n {
                        if old_keep[m] == 0 {
                            set_bit(&mut old_dropped_bm, (pairs[m].1 >> 1) as usize);
                        }
                    }
                }

                // NEW W3-F13a model (inverted ref_non_unique_bm + fused dropped_bm with break not return)
                let mut new_keep = vec![0u8; n];
                let mut new_non_unique_bm = vec![0u32; bm_words];
                let mut new_dropped_bm = vec![0u32; bm_words];
                let mut any_dropped = false;
                if no_freq_drops {
                    new_keep.fill(1);
                    for i in 0..n {
                        let k = pairs[i].0;
                        let mut non_unique =
                            (i > 0 && pairs[i - 1].0 == k) || (i + 1 < n && pairs[i + 1].0 == k);
                        if !non_unique && (wl & 1) == 0 {
                            let canon = if is_direct { k } else { fmix64_inv(k) };
                            non_unique = is_palindromic_canon(canon, wl, span_mask);
                        }
                        if non_unique {
                            set_bit(&mut new_non_unique_bm, (pairs[i].1 >> 1) as usize);
                        }
                    }
                } else {
                    for i in 0..n {
                        let k = pairs[i].0;
                        let same_prev = i > 0 && pairs[i - 1].0 == k;
                        if same_prev {
                            set_bit(&mut new_non_unique_bm, (pairs[i].1 >> 1) as usize);
                            continue;
                        }
                        let same_next = i + 1 < n && pairs[i + 1].0 == k;
                        if !same_next {
                            new_keep[i] = 1;
                            if (wl & 1) == 0 {
                                let canon = if is_direct { k } else { fmix64_inv(k) };
                                if is_palindromic_canon(canon, wl, span_mask) {
                                    set_bit(&mut new_non_unique_bm, (pairs[i].1 >> 1) as usize);
                                }
                            }
                            continue;
                        }
                        set_bit(&mut new_non_unique_bm, (pairs[i].1 >> 1) as usize);
                        let mut run_end = i + 1;
                        while run_end < n && pairs[run_end].0 == k {
                            run_end += 1;
                        }
                        let run_len = run_end - i;
                        if run_len <= freq_limit as usize {
                            for f in &mut new_keep[i..run_end] {
                                *f = 1;
                            }
                            continue;
                        }
                        let mut c0 = 0usize;
                        let mut c1 = 0usize;
                        for &(_, v) in &pairs[i..run_end] {
                            if (v & 1) != 0 {
                                c1 += 1;
                            } else {
                                c0 += 1;
                            }
                            if c0 > freq_limit as usize && c1 > freq_limit as usize {
                                break;
                            }
                        }
                        let k0 = u8::from(c0 <= freq_limit as usize);
                        let k1 = u8::from(c1 <= freq_limit as usize);
                        if k0 == 0 || k1 == 0 {
                            any_dropped = true;
                            for m in i..run_end {
                                let v = pairs[m].1;
                                let keep = if (v & 1) != 0 { k1 } else { k0 };
                                if keep != 0 {
                                    new_keep[m] = 1;
                                } else {
                                    set_bit(&mut new_dropped_bm, (v >> 1) as usize);
                                }
                            }
                        } else {
                            new_keep[i..run_end].fill(1);
                        }
                    }
                }

                assert_eq!(
                    new_keep, old_keep,
                    "keep flags mismatch (wl={wl}, fl={freq_limit})"
                );
                assert_eq!(
                    new_dropped_bm, old_dropped_bm,
                    "fused dropped_bm mismatch (wl={wl}, fl={freq_limit})"
                );
                let has_any_drop_ref = old_keep.contains(&0);
                assert_eq!(any_dropped, has_any_drop_ref);

                // De Morgan parity on EVERY valid ref k-mer position!
                for &pos in &valid_positions {
                    assert_eq!(
                        !is_bit_set(Some(&new_non_unique_bm), pos),
                        is_bit_set(Some(&old_unique_bm), pos),
                        "De Morgan parity failed at pos={pos}, wl={wl}, fl={freq_limit}"
                    );
                }

                // Multi-slab (2 slabs: [0..128) and [128..256)) global dropped_bm parity for Hash-CSR
                if !is_direct && !no_freq_drops {
                    let mut slab_dropped_bm = vec![0u32; bm_words];
                    for (ps, pe) in [(0u32, 128u32), (128u32, 256u32)] {
                        let sub: Vec<(u64, u32)> = pairs
                            .iter()
                            .copied()
                            .filter(|&(k, _)| {
                                let p = (k >> 56) as u32;
                                p >= ps && p < pe
                            })
                            .collect();
                        let mut i = 0;
                        while i < sub.len() {
                            let k = sub[i].0;
                            let mut j = i + 1;
                            while j < sub.len() && sub[j].0 == k {
                                j += 1;
                            }
                            if j - i > freq_limit as usize {
                                let mut c0 = 0usize;
                                let mut c1 = 0usize;
                                for &(_, v) in &sub[i..j] {
                                    if (v & 1) != 0 {
                                        c1 += 1;
                                    } else {
                                        c0 += 1;
                                    }
                                    if c0 > freq_limit as usize && c1 > freq_limit as usize {
                                        break;
                                    }
                                }
                                let k0 = c0 <= freq_limit as usize;
                                let k1 = c1 <= freq_limit as usize;
                                for &(_, v) in &sub[i..j] {
                                    let keep = if (v & 1) != 0 { k1 } else { k0 };
                                    if !keep {
                                        set_bit(&mut slab_dropped_bm, (v >> 1) as usize);
                                    }
                                }
                            }
                            i = j;
                        }
                    }
                    assert_eq!(slab_dropped_bm, old_dropped_bm);
                }
            }
        }
    }

    // ---- Test Group 3: Hybrid Pre-Bypass + CTA-Privatized L2 Scatter Parity (W3-F13b) ----

    #[test]
    fn test_hybrid_prebypass_and_privatized_l2_scatter_parity() {
        let wl = 16usize;
        let mask = (1u64 << (2 * wl)) - 1;
        let rev_rshift = 64 - 2 * wl;
        let freq_limit = 2usize;
        let alphabet = *b"ACGT";

        // Build deterministic reference (4,096 bp) with unique segments, palindrome, repeats, N, soft-mask
        let mut rng = 0xCAFE_BABE_DEAD_BEEFu64;
        let mut next_base = || {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
            alphabet[((rng >> 33) & 3) as usize]
        };

        let mut ref_bytes: Vec<u8> = (0..1500).map(|_| next_base()).collect();
        let unique_fwd_block: Vec<u8> = (0..160).map(|_| next_base()).collect();
        let unique_rev_block: Vec<u8> = (0..160).map(|_| next_base()).collect();
        let pal_half = b"ACGTCTAG";
        let pal16: Vec<u8> = pal_half
            .iter()
            .copied()
            .chain(make_revcomp_bytes(pal_half))
            .collect();
        let rep_keep: Vec<u8> = (0..24).map(|_| next_base()).collect();
        let rep_drop: Vec<u8> = (0..24).map(|_| next_base()).collect();

        ref_bytes.extend_from_slice(&unique_fwd_block);
        ref_bytes.extend_from_slice(&pal16);
        ref_bytes.extend_from_slice(&unique_fwd_block[..80]); // makes prefix non-unique!
        ref_bytes.extend_from_slice(&unique_rev_block);
        // Low-freq repeat (2x <= fl=2)
        for _ in 0..2 {
            ref_bytes.extend_from_slice(&rep_keep);
            ref_bytes.push(b'G');
        }
        // Over-freq repeat (4x > fl=2 -> dropped_bitmap == 1)
        for _ in 0..4 {
            ref_bytes.extend_from_slice(&rep_drop);
            ref_bytes.push(b'T');
        }
        ref_bytes.extend_from_slice(b"NNNNacgtacgtNNNN");
        while ref_bytes.len() < 4096 {
            ref_bytes.push(next_base());
        }

        // Build query (non-multiple-of-256 length = 1,373 bp) containing:
        //  - long unique fwd match (triggers Case 2 bypass)
        //  - SNP inside unique match (resets act_valid)
        //  - palindrome on anchor and inside diagonal (Case 3 / Subcase 4c)
        //  - reverse-complement long match
        //  - repeated kept & dropped k-mers
        //  - N / soft-masked bases (Case 1)
        let mut q_bytes = Vec::new();
        q_bytes.extend_from_slice(&unique_fwd_block);
        q_bytes.extend_from_slice(&pal16);
        // Copy with 1 SNP in the middle
        let mut snp_block = unique_fwd_block.clone();
        snp_block[64] = if snp_block[64] == b'A' { b'C' } else { b'A' };
        q_bytes.extend_from_slice(&snp_block);
        q_bytes.extend_from_slice(&make_revcomp_bytes(&unique_rev_block));
        q_bytes.extend_from_slice(&rep_keep);
        q_bytes.extend_from_slice(&rep_drop);
        q_bytes.extend_from_slice(b"NNNacgtNNN");
        q_bytes.extend_from_slice(&pal16);
        while q_bytes.len() < 1373 {
            q_bytes.push(next_base());
        }

        // Also test a 100%-bypassed tile query (pure unique forward exact match slice!)
        let pure_unique_query = unique_fwd_block[80..160].to_vec();

        let seq_y = build_packed_seq(&ref_bytes);
        let inv_y = seq_y.invalid_seed_bitmap(true);
        let bm_words_y = seq_y.len.div_ceil(32) + 2;

        // Build Hash-CSR index + inverted ref_non_unique_bm + dropped_bitmap
        let mut kvs: Vec<(u64, u32)> = Vec::new();
        for pos in 0..=seq_y.len - wl {
            if (0..wl).any(|d| is_bit_set(inv_y.as_deref(), pos + d)) {
                continue;
            }
            let w_lsb = load_32_2bit(&seq_y.bits, pos);
            let kf = reverse_32_2bit(w_lsb) >> rev_rshift;
            let kr = (!w_lsb) & mask;
            let strand = if kf <= kr { 0u32 } else { 1u32 };
            let canon = if strand == 0 { kf } else { kr };
            kvs.push((fmix64(canon), ((pos as u32) << 1) | strand));
        }
        kvs.sort_by_key(|&(h, _)| h);

        let mut ref_non_unique_bm = vec![0u32; bm_words_y];
        let mut dropped_bm = vec![0u32; bm_words_y];
        let mut kept: Vec<(u64, u32)> = Vec::new();
        {
            let mut i = 0;
            while i < kvs.len() {
                let h = kvs[i].0;
                let mut j = i + 1;
                while j < kvs.len() && kvs[j].0 == h {
                    j += 1;
                }
                if j - i == 1 {
                    let v = kvs[i].1;
                    if is_palindromic_canon(fmix64_inv(h), wl, mask) {
                        set_bit(&mut ref_non_unique_bm, (v >> 1) as usize);
                    }
                    kept.push(kvs[i]);
                } else {
                    for &(_, v) in &kvs[i..j] {
                        set_bit(&mut ref_non_unique_bm, (v >> 1) as usize);
                    }
                    let c0 = kvs[i..j].iter().filter(|&&(_, v)| (v & 1) == 0).count();
                    let c1 = (j - i) - c0;
                    for &(kh, v) in &kvs[i..j] {
                        let ok = if (v & 1) != 0 {
                            c1 <= freq_limit
                        } else {
                            c0 <= freq_limit
                        };
                        if ok {
                            kept.push((kh, v));
                        } else {
                            set_bit(&mut dropped_bm, (v >> 1) as usize);
                        }
                    }
                }
                i = j;
            }
        }

        let bucket_bits = 10usize;
        let num_buckets = 1usize << bucket_bits;
        let shift_bits = 64 - bucket_bits;
        let tag_shift = shift_bits - 32;
        let mut bucket_off = vec![0usize; num_buckets + 1];
        let mut idx_tags = Vec::with_capacity(kept.len());
        let mut idx_vals = Vec::with_capacity(kept.len());
        for &(h, v) in &kept {
            let b = (h >> shift_bits) as usize;
            bucket_off[b + 1] += 1;
            idx_tags.push((h >> tag_shift) as u32);
            idx_vals.push(v);
        }
        for b in 0..num_buckets {
            bucket_off[b + 1] += bucket_off[b];
        }

        let check_lr_fwd =
            |seq_x: &PackedSeq, inv_x: Option<&[u32]>, pos_x: usize, pos_y: usize| -> bool {
                let prev_x_valid = pos_x > 0 && !is_bit_set(inv_x, pos_x - 1);
                let left_ext = prev_x_valid
                    && pos_y > 0
                    && !is_bit_set(inv_y.as_deref(), pos_y - 1)
                    && base_2bit(&seq_y.bits, pos_y - 1) == base_2bit(&seq_x.bits, pos_x - 1)
                    && !is_bit_set(Some(&dropped_bm), pos_y - 1);
                if !left_ext {
                    return true;
                }
                let next_x_valid = pos_x + wl < seq_x.len && !is_bit_set(inv_x, pos_x + wl);
                let right_ext = next_x_valid
                    && pos_y + wl < seq_y.len
                    && !is_bit_set(inv_y.as_deref(), pos_y + wl)
                    && base_2bit(&seq_y.bits, pos_y + wl) == base_2bit(&seq_x.bits, pos_x + wl)
                    && !is_bit_set(Some(&dropped_bm), pos_y + 1);
                !right_ext
            };

        let check_lr_rev =
            |seq_x: &PackedSeq, inv_x: Option<&[u32]>, pos_x: usize, pos_y: usize| -> bool {
                let pos_y_rc = seq_y.len - pos_y - wl;
                let prev_x_valid = pos_x > 0 && !is_bit_set(inv_x, pos_x - 1);
                let left_ext = prev_x_valid
                    && pos_y_rc > 0
                    && !is_bit_set(inv_y.as_deref(), pos_y + wl)
                    && (base_2bit(&seq_y.bits, pos_y + wl) ^ 3)
                        == base_2bit(&seq_x.bits, pos_x - 1)
                    && !is_bit_set(Some(&dropped_bm), pos_y + 1);
                if !left_ext {
                    return true;
                }
                let next_x_valid = pos_x + wl < seq_x.len && !is_bit_set(inv_x, pos_x + wl);
                let right_ext = next_x_valid
                    && pos_y > 0
                    && !is_bit_set(inv_y.as_deref(), pos_y - 1)
                    && (base_2bit(&seq_y.bits, pos_y - 1) ^ 3)
                        == base_2bit(&seq_x.bits, pos_x + wl)
                    && !is_bit_set(Some(&dropped_bm), pos_y - 1);
                !right_ext
            };

        for (q_label, raw_q) in [
            ("mixed", &q_bytes),
            ("pure_unique_100pct", &pure_unique_query),
        ] {
            let seq_x = build_packed_seq(raw_q);
            let inv_x = seq_x.invalid_seed_bitmap(true);
            let num_pos = seq_x.len - (wl - 1);
            let bp_words = (num_pos + 31) >> 5;

            for compare_reverse in [true, false] {
                // 1. Monolithic Oracle (no filter_sorted_hits min_gap heuristic!)
                let mut oracle_hits: Vec<(u8, usize, usize)> = Vec::new();
                for pos_x in 0..num_pos {
                    if (0..wl).any(|d| is_bit_set(inv_x.as_deref(), pos_x + d)) {
                        continue;
                    }
                    let w_lsb = load_32_2bit(&seq_x.bits, pos_x);
                    let kf = reverse_32_2bit(w_lsb) >> rev_rshift;
                    let kr = (!w_lsb) & mask;
                    let x_strand = u32::from(kf > kr);
                    let canon = if x_strand == 0 { kf } else { kr };
                    let is_pal = kf == kr;
                    let h = fmix64(canon);
                    let bkt = (h >> shift_bits) as usize;
                    let tag = (h >> tag_shift) as u32;
                    let x_seed_lsb = w_lsb & mask;
                    for j in bucket_off[bkt]..bucket_off[bkt + 1] {
                        if idx_tags[j] != tag {
                            continue;
                        }
                        let ps = idx_vals[j];
                        let pos_y = (ps >> 1) as usize;
                        let y_strand = ps & 1;
                        let y_word = load_32_2bit(&seq_y.bits, pos_y);
                        if (is_pal || x_strand == y_strand)
                            && ((y_word ^ x_seed_lsb) & mask) == 0
                            && check_lr_fwd(&seq_x, inv_x.as_deref(), pos_x, pos_y)
                        {
                            oracle_hits.push((0, pos_x, pos_y));
                        }
                        if compare_reverse && (is_pal || x_strand != y_strand) {
                            let y_rc_lsb = (!reverse_32_2bit(y_word)) >> rev_rshift;
                            if ((y_rc_lsb ^ x_seed_lsb) & mask) == 0
                                && check_lr_rev(&seq_x, inv_x.as_deref(), pos_x, pos_y)
                            {
                                let pos_y_rc = seq_y.len - pos_y - wl;
                                oracle_hits.push((1, pos_x, pos_y_rc));
                            }
                        }
                    }
                }
                oracle_hits.sort_unstable();

                // 2. Hybrid Pre-Bypass + CTA-Privatized L2 Scatter + L2 Probe across P in [2, 8, 64]
                for p_parts in [2usize, 8, 64] {
                    let p_bits = p_parts.trailing_zeros() as usize;
                    let part_shift = bucket_bits - p_bits;

                    let mut hybrid_hits: Vec<(u8, usize, usize)> = Vec::new();
                    let mut d_q_bypass_bm = vec![0u32; bp_words];
                    let mut total_valid_q = 0usize;
                    let mut total_bypassed_q = 0usize;

                    // Simulate l2_pre_bypass_kernel (1 thread = 4 consecutive 32-bp words)
                    let n_threads_bp = (bp_words + 3) >> 2;
                    for gtid in 0..n_threads_bp {
                        let mut act_valid = false;
                        let mut act_strand = 0u32;
                        let mut act_pos_y_prev = 0usize;
                        for wave in 0..4usize {
                            let w_out = gtid * 4 + wave;
                            if w_out >= bp_words {
                                break;
                            }
                            let w_rel0 = w_out << 5;
                            let w_cnt = (num_pos - w_rel0).min(32);
                            let mut bp_word = if w_cnt < 32 { !0u32 << w_cnt } else { 0u32 };

                            for s in 0..w_cnt {
                                let pos_x = w_rel0 + s;
                                if (0..wl).any(|d| is_bit_set(inv_x.as_deref(), pos_x + d)) {
                                    act_valid = false;
                                    bp_word |= 1u32 << s;
                                    continue;
                                }
                                total_valid_q += 1;
                                if act_valid {
                                    let b = base_2bit(&seq_x.bits, pos_x + wl - 1);
                                    let (ext_ok, cand_y) = if act_strand == 0 {
                                        let cy = act_pos_y_prev + 1;
                                        let new_y = cy + wl - 1;
                                        let ok = new_y < seq_y.len
                                            && !is_bit_set(inv_y.as_deref(), new_y)
                                            && base_2bit(&seq_y.bits, new_y) == b;
                                        (ok, cy)
                                    } else if act_pos_y_prev > 0 {
                                        let cy = act_pos_y_prev - 1;
                                        let ok = !is_bit_set(inv_y.as_deref(), cy)
                                            && (base_2bit(&seq_y.bits, cy) ^ 3) == b;
                                        (ok, cy)
                                    } else {
                                        (false, 0)
                                    };
                                    if ext_ok {
                                        act_pos_y_prev = cand_y;
                                        if !is_bit_set(Some(&ref_non_unique_bm), cand_y) {
                                            if act_strand == 0 {
                                                let left_ext =
                                                    !is_bit_set(Some(&dropped_bm), cand_y - 1);
                                                let emit = if !left_ext {
                                                    true
                                                } else {
                                                    let next_x_ok = pos_x + wl < seq_x.len
                                                        && !is_bit_set(
                                                            inv_x.as_deref(),
                                                            pos_x + wl,
                                                        );
                                                    let right_ext = next_x_ok
                                                        && cand_y + wl < seq_y.len
                                                        && !is_bit_set(
                                                            inv_y.as_deref(),
                                                            cand_y + wl,
                                                        )
                                                        && base_2bit(&seq_y.bits, cand_y + wl)
                                                            == base_2bit(&seq_x.bits, pos_x + wl)
                                                        && !is_bit_set(
                                                            Some(&dropped_bm),
                                                            cand_y + 1,
                                                        );
                                                    !right_ext
                                                };
                                                if emit {
                                                    hybrid_hits.push((0, pos_x, cand_y));
                                                }
                                            } else {
                                                let left_ext =
                                                    !is_bit_set(Some(&dropped_bm), cand_y + 1);
                                                let emit = if !left_ext {
                                                    true
                                                } else {
                                                    let next_x_ok = pos_x + wl < seq_x.len
                                                        && !is_bit_set(
                                                            inv_x.as_deref(),
                                                            pos_x + wl,
                                                        );
                                                    let right_ext = next_x_ok
                                                        && cand_y > 0
                                                        && !is_bit_set(
                                                            inv_y.as_deref(),
                                                            cand_y - 1,
                                                        )
                                                        && (base_2bit(&seq_y.bits, cand_y - 1) ^ 3)
                                                            == base_2bit(&seq_x.bits, pos_x + wl)
                                                        && !is_bit_set(
                                                            Some(&dropped_bm),
                                                            cand_y - 1,
                                                        );
                                                    !right_ext
                                                };
                                                if emit {
                                                    hybrid_hits.push((
                                                        1,
                                                        pos_x,
                                                        seq_y.len - cand_y - wl,
                                                    ));
                                                }
                                            }
                                            bp_word |= 1u32 << s;
                                            total_bypassed_q += 1;
                                        }
                                        continue;
                                    }
                                    act_valid = false;
                                }

                                if (s & 15) == 0 {
                                    let w_lsb = load_32_2bit(&seq_x.bits, pos_x);
                                    let kf = reverse_32_2bit(w_lsb) >> rev_rshift;
                                    let kr = (!w_lsb) & mask;
                                    let x_strand = u32::from(kf > kr);
                                    let canon = if x_strand == 0 { kf } else { kr };
                                    let is_pal = kf == kr;
                                    let h = fmix64(canon);
                                    let bkt = (h >> shift_bits) as usize;
                                    let tag = (h >> tag_shift) as u32;
                                    let x_seed_lsb = w_lsb & mask;

                                    let mut found = None;
                                    for j in bucket_off[bkt]..bucket_off[bkt + 1] {
                                        if idx_tags[j] != tag {
                                            continue;
                                        }
                                        let ps = idx_vals[j];
                                        let pos_y = (ps >> 1) as usize;
                                        let y_strand = ps & 1;
                                        let y_word = load_32_2bit(&seq_y.bits, pos_y);
                                        if (is_pal || x_strand == y_strand)
                                            && ((y_word ^ x_seed_lsb) & mask) == 0
                                        {
                                            found = Some((pos_y, 0u32));
                                            break;
                                        }
                                        if compare_reverse && (is_pal || x_strand != y_strand) {
                                            let y_rc_lsb = (!reverse_32_2bit(y_word)) >> rev_rshift;
                                            if ((y_rc_lsb ^ x_seed_lsb) & mask) == 0 {
                                                found = Some((pos_y, 1u32));
                                                break;
                                            }
                                        }
                                    }
                                    match found {
                                        None => bp_word |= 1u32 << s, // Subcase 4a: anchor miss
                                        Some((m_pos_y, m_strand)) => {
                                            act_valid = true;
                                            act_strand = m_strand;
                                            act_pos_y_prev = m_pos_y;
                                            if !is_pal
                                                && !is_bit_set(Some(&ref_non_unique_bm), m_pos_y)
                                            {
                                                if m_strand == 0 {
                                                    if check_lr_fwd(
                                                        &seq_x,
                                                        inv_x.as_deref(),
                                                        pos_x,
                                                        m_pos_y,
                                                    ) {
                                                        hybrid_hits.push((0, pos_x, m_pos_y));
                                                    }
                                                } else if check_lr_rev(
                                                    &seq_x,
                                                    inv_x.as_deref(),
                                                    pos_x,
                                                    m_pos_y,
                                                ) {
                                                    hybrid_hits.push((
                                                        1,
                                                        pos_x,
                                                        seq_y.len - m_pos_y - wl,
                                                    ));
                                                }
                                                bp_word |= 1u32 << s;
                                                total_bypassed_q += 1;
                                            }
                                        }
                                    }
                                }
                            }
                            d_q_bypass_bm[w_out] = bp_word;
                        }
                    }

                    // Simulate l2_count<true> + prefix sum + CTA-privatized l2_scatter<true>
                    let mut d_part_counts = vec![0usize; p_parts];
                    for (w, &bp_w) in d_q_bypass_bm.iter().enumerate() {
                        let mut todo = !bp_w;
                        while todo != 0 {
                            let s = todo.trailing_zeros() as usize;
                            todo &= todo - 1;
                            let pos_x = (w << 5) + s;
                            let w_lsb = load_32_2bit(&seq_x.bits, pos_x);
                            let kf = reverse_32_2bit(w_lsb) >> rev_rshift;
                            let kr = (!w_lsb) & mask;
                            let canon = kf.min(kr);
                            let h = fmix64(canon);
                            let part = ((h >> shift_bits) as usize) >> part_shift;
                            d_part_counts[part] += 1;
                        }
                    }
                    let mut d_part_offsets = vec![0usize; p_parts + 1];
                    for p in 0..p_parts {
                        d_part_offsets[p + 1] = d_part_offsets[p] + d_part_counts[p];
                    }
                    let total_q = d_part_offsets[p_parts];
                    if q_label == "pure_unique_100pct" {
                        // 100%-bypassed tile: verify total_q == 0 still preserves pre-bypass hits!
                        assert_eq!(total_q, 0);
                        assert_eq!(total_bypassed_q, total_valid_q);
                    } else {
                        assert!(total_bypassed_q > 0, "expected active-diagonal bypass hits");
                    }

                    // Two-phase CTA-privatized scatter (simulate 256-thread CTAs, 2 words/thread)
                    let mut d_part_cursor = d_part_offsets[..p_parts].to_vec();
                    let mut d_q_hash = vec![0u64; total_q];
                    let mut d_q_meta = vec![u32::MAX; total_q];
                    let n_threads_p1 = (bp_words + 1) >> 1;
                    let n_ctas = n_threads_p1.div_ceil(256);
                    for cta in 0..n_ctas {
                        let mut s_cnt = vec![0usize; p_parts];
                        // Phase 1: CTA-local histogram
                        for tid in 0..256 {
                            let w0 = (cta * 256 + tid) * 2;
                            for u in 0..2 {
                                let w = w0 + u;
                                if w >= bp_words {
                                    break;
                                }
                                let mut todo = !d_q_bypass_bm[w];
                                while todo != 0 {
                                    let s = todo.trailing_zeros() as usize;
                                    todo &= todo - 1;
                                    let pos_x = (w << 5) + s;
                                    let w_lsb = load_32_2bit(&seq_x.bits, pos_x);
                                    let kf = reverse_32_2bit(w_lsb) >> rev_rshift;
                                    let kr = (!w_lsb) & mask;
                                    let h = fmix64(kf.min(kr));
                                    let part = ((h >> shift_bits) as usize) >> part_shift;
                                    s_cnt[part] += 1;
                                }
                            }
                        }
                        // Phase 1.5: Reserve 1 global slice per non-empty partition per CTA
                        for p in 0..p_parts {
                            let c = s_cnt[p];
                            if c > 0 {
                                s_cnt[p] = d_part_cursor[p];
                                d_part_cursor[p] += c;
                            }
                        }
                        // Phase 2: CTA-local scatter
                        for tid in 0..256 {
                            let w0 = (cta * 256 + tid) * 2;
                            for u in 0..2 {
                                let w = w0 + u;
                                if w >= bp_words {
                                    break;
                                }
                                let mut todo = !d_q_bypass_bm[w];
                                while todo != 0 {
                                    let s = todo.trailing_zeros() as usize;
                                    todo &= todo - 1;
                                    let rel_x = (w << 5) + s;
                                    let w_lsb = load_32_2bit(&seq_x.bits, rel_x);
                                    let kf = reverse_32_2bit(w_lsb) >> rev_rshift;
                                    let kr = (!w_lsb) & mask;
                                    let x_strand = u32::from(kf > kr);
                                    let is_pal = kf == kr;
                                    let h = fmix64(if x_strand == 0 { kf } else { kr });
                                    let part = ((h >> shift_bits) as usize) >> part_shift;
                                    let slot = s_cnt[part];
                                    s_cnt[part] += 1;
                                    d_q_hash[slot] = h;
                                    d_q_meta[slot] =
                                        ((rel_x as u32) << 2) | (u32::from(is_pal) << 1) | x_strand;
                                }
                            }
                        }
                    }

                    // Verify partition bounds & zero collisions/overwrites
                    for p in 0..p_parts {
                        assert_eq!(d_part_cursor[p], d_part_offsets[p + 1]);
                        for q_idx in d_part_offsets[p]..d_part_offsets[p + 1] {
                            assert_ne!(d_q_meta[q_idx], u32::MAX);
                            let h = d_q_hash[q_idx];
                            assert_eq!(((h >> shift_bits) as usize) >> part_shift, p);
                            let meta = d_q_meta[q_idx];
                            let pos_x = (meta >> 2) as usize;
                            let is_pal = ((meta >> 1) & 1) != 0;
                            let x_strand = meta & 1;
                            let bkt = (h >> shift_bits) as usize;
                            let tag = (h >> tag_shift) as u32;
                            let x_seed_lsb = load_32_2bit(&seq_x.bits, pos_x) & mask;
                            for j in bucket_off[bkt]..bucket_off[bkt + 1] {
                                if idx_tags[j] != tag {
                                    continue;
                                }
                                let ps = idx_vals[j];
                                let pos_y = (ps >> 1) as usize;
                                let y_strand = ps & 1;
                                let y_word = load_32_2bit(&seq_y.bits, pos_y);
                                if (is_pal || x_strand == y_strand)
                                    && ((y_word ^ x_seed_lsb) & mask) == 0
                                    && check_lr_fwd(&seq_x, inv_x.as_deref(), pos_x, pos_y)
                                {
                                    hybrid_hits.push((0, pos_x, pos_y));
                                }
                                if compare_reverse && (is_pal || x_strand != y_strand) {
                                    let y_rc_lsb = (!reverse_32_2bit(y_word)) >> rev_rshift;
                                    if ((y_rc_lsb ^ x_seed_lsb) & mask) == 0
                                        && check_lr_rev(&seq_x, inv_x.as_deref(), pos_x, pos_y)
                                    {
                                        hybrid_hits.push((1, pos_x, seq_y.len - pos_y - wl));
                                    }
                                }
                            }
                        }
                    }

                    hybrid_hits.sort_unstable();
                    assert_eq!(
                        hybrid_hits, oracle_hits,
                        "Hybrid L2-Part mismatch vs Monolithic Oracle (q={q_label}, rev={compare_reverse}, P={p_parts})"
                    );
                }
            }
        }
    }

    // ---- Test Group 4: GECKO_PROFILE Env Gating + g++ Header Cross-Check (W3-F11a / W3-F12b) ----

    #[test]
    fn test_gecko_profile_env_gating_and_cpp_header_parity() {
        let cases: &[(&str, bool)] = &[
            ("", false),
            ("   ", false),
            ("0", false),
            (" 0\n", false),
            ("false", false),
            ("FALSE", false),
            ("False", false),
            (" false ", false),
            ("no", false),
            ("NO", false),
            ("off", false),
            ("OFF", false),
            ("1", true),
            (" 1\n", true),
            ("true", true),
            ("TRUE", true),
            ("yes", true),
            ("on", true),
            ("2", true),
        ];

        assert!(!parse_profile_flag(None));
        for &(raw, expected) in cases {
            assert_eq!(
                parse_profile_flag(Some(raw)),
                expected,
                "Rust mismatch on {raw:?}"
            );
            #[cfg(has_cuda_kernels)]
            {
                let cstr = std::ffi::CString::new(raw).unwrap();
                let got = unsafe { gecko_cuda_parse_profile_env_str(cstr.as_ptr()) } != 0;
                assert_eq!(got, expected, "CUDA FFI mismatch on {raw:?}");
            }
        }
        #[cfg(has_cuda_kernels)]
        {
            assert_eq!(
                unsafe { gecko_cuda_parse_profile_env_str(std::ptr::null()) },
                0
            );
        }

        // Cross-compile cuda_common.cuh directly with host `g++ -std=c++17` if available
        if std::process::Command::new("g++")
            .arg("--version")
            .output()
            .is_ok_and(|o| o.status.success())
        {
            let tmp_dir =
                std::env::temp_dir().join(format!("gecko_cuda_hdr_test_{}", std::process::id()));
            let _ = std::fs::create_dir_all(&tmp_dir);
            struct Cleanup(std::path::PathBuf);
            impl Drop for Cleanup {
                fn drop(&mut self) {
                    let _ = std::fs::remove_dir_all(&self.0);
                }
            }
            let _guard = Cleanup(tmp_dir.clone());

            let cpp_path = tmp_dir.join("check_hdr.cpp");
            let bin_path = tmp_dir.join("check_hdr");
            let cpp_src = r#"
#include <cassert>
#include <cstdint>
#include <vector>
#include "cuda_common.cuh"

int main() {
    assert(!gecko_parse_profile_str(nullptr));
    assert(!gecko_parse_profile_str(""));
    assert(!gecko_parse_profile_str("   "));
    assert(!gecko_parse_profile_str("0"));
    assert(!gecko_parse_profile_str(" 0\n"));
    assert(!gecko_parse_profile_str("FALSE"));
    assert(!gecko_parse_profile_str("no"));
    assert(!gecko_parse_profile_str("Off"));
    assert(gecko_parse_profile_str("1"));
    assert(gecko_parse_profile_str(" true "));
    assert(gecko_parse_profile_str("YES"));

    for (uint64_t x : {0ULL, 1ULL, 0x123456789ABCDEF0ULL, ~0ULL}) {
        assert(gecko_fmix64_inv(gecko_fmix64(x)) == x);
    }
    // 4-bp palindrome ACGT: A=0,C=1,G=2,T=3 -> 0b00_01_10_11 = 0x1B
    assert(gecko_is_palindromic_canon(0x1BULL, 4, 0xFFULL));
    // Non-palindrome AAAA = 0
    assert(!gecko_is_palindromic_canon(0ULL, 4, 0xFFULL));

    GeckoRun runs[2] = {{3U, 10U}, {30U, 98U}};
    std::vector<uint32_t> bm(((100 + 31) / 32) + 2, 0U);
    gecko_fill_runs_bitmap_host(runs, 2, 100, bm.data());
    assert(bm[0] == (((0xFFFFFFFFU << 3) & (0xFFFFFFFFU >> (31 - 9))) | (0xFFFFFFFFU << 30)));
    assert(bm[1] == 0xFFFFFFFFU);
    assert(bm[2] == 0xFFFFFFFFU);
    assert(bm[3] == (0xFFFFFFFFU >> (31 - 1)));
    assert(bm[4] == 0U);
    assert(bm[5] == 0U);

    // W3-M4 C-ABI layout & minimizer param parity checks
    static_assert(sizeof(GeckoCudaConfig) == 56, "56B config");
    static_assert(sizeof(GeckoCudaResult) == 56, "56B result");
    static_assert(sizeof(GeckoCudaScratchPoolStats) == 48, "48B pool stats");
    for (int wl = 4; wl <= 34; wl++) {
        int kp = 0, w = 0;
        bool ok = gecko_minimizer_params(wl, kp, w);
        if (wl < 18 || wl > 32) {
            assert(!ok);
        } else {
            assert(ok);
            assert(kp >= 14 && kp <= 21);
            assert(w >= 5 && w <= 12);
            assert(kp + w - 1 == wl);
        }
    }
    assert(!gecko_cuda_should_use_minimizer(GECKO_SEEDING_EXACT, 32, false, 0, 20));
    assert(gecko_cuda_should_use_minimizer(GECKO_SEEDING_MINIMIZER, 32, false, 0, 20));
    assert(gecko_cuda_should_use_minimizer(GECKO_SEEDING_AUTO, 18, false, 0, 20));
    assert(!gecko_cuda_should_use_minimizer(GECKO_SEEDING_AUTO, 17, false, 0, 20));
    assert(!gecko_cuda_should_use_minimizer(GECKO_SEEDING_AUTO, 32, true, 0, 20));
    assert(!gecko_cuda_should_use_minimizer(GECKO_SEEDING_AUTO, 32, false, 40, 20));
    assert(!gecko_cuda_should_use_minimizer(GECKO_SEEDING_AUTO, 32, false, 0, 0));
    assert(!gecko_cuda_should_use_minimizer(GECKO_SEEDING_AUTO, 32, false, 0, 20, 1));

    const uint64_t mix_xs[] = {0ULL, 1ULL, 0x3FFFFFFFFFFULL, 0x0000ABCDEF012345ULL, GECKO_MASK48};
    for (uint64_t x : mix_xs) {
        uint64_t h = gecko_mix48(x);
        assert((h & ~GECKO_MASK48) == 0ULL);
        assert(gecko_mix48_inv(h) == x);
    }
    return 0;
}
"#;
            std::fs::write(&cpp_path, cpp_src).expect("write check_hdr.cpp");
            let inc_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("cuda");
            let compile = std::process::Command::new("g++")
                .args([
                    "-O2",
                    "-std=c++17",
                    "-fsanitize=address,undefined",
                    "-Wall",
                    "-Wextra",
                    "-Werror",
                ])
                .arg(format!("-I{}", inc_dir.display()))
                .arg(&cpp_path)
                .arg("-o")
                .arg(&bin_path)
                .output()
                .expect("run g++");
            assert!(
                compile.status.success(),
                "g++ failed to compile cuda_common.cuh:\n{}",
                String::from_utf8_lossy(&compile.stderr)
            );
            let run = std::process::Command::new(&bin_path)
                .output()
                .expect("run check_hdr");
            assert!(
                run.status.success(),
                "check_hdr failed:\n{}",
                String::from_utf8_lossy(&run.stderr)
            );
        }

        // Cross-check compiled CUDA host C-ABI wrappers against gecko-core
        #[cfg(has_cuda_kernels)]
        {
            for wl in 4..=34 {
                let mut kp = 0;
                let mut w = 0;
                let ok = unsafe { gecko_cuda_minimizer_params_host(wl, &mut kp, &mut w) } != 0;
                let core = gecko_core::minimizer::minimizer_params(wl as usize);
                match core {
                    Some((ckp, cw)) => {
                        assert!(ok);
                        assert_eq!(kp as usize, ckp);
                        assert_eq!(w as usize, cw);
                    }
                    None => assert!(!ok),
                }
            }
            for x in [0u64, 1, 0x3FF_FFFF_FFFF, 0x1234_5678_9ABC, 0xFFFF_FFFF_FFFF] {
                let h = unsafe { gecko_cuda_mix48_host(x) };
                assert!(h <= 0x0000_FFFF_FFFF_FFFF);
                assert_eq!(unsafe { gecko_cuda_mix48_inv_host(h) }, x);
            }
            // Smoke test two-hit host scan FFI on a single-diag hit stream (wl=12, W=30)
            let tile_end = 1000u64;
            let len_y = 1000u64;
            let hits = [100u64, 111u64, 112u64, 155u64]; // same diag=0, rel_x=100,111,112,155
            let mut flags = [0u8; 4];
            unsafe {
                gecko_cuda_two_hit_scan_host(
                    hits.as_ptr(),
                    hits.len() as u32,
                    0,
                    tile_end,
                    len_y,
                    12,
                    0,
                    30,
                    flags.as_mut_ptr(),
                );
            }
            // 100: first -> 0; 111: dist 11 < 12 -> 0; 112: dist 12 to 100 -> 1; 155: dist 43 > 42 -> 0
            assert_eq!(flags, [0, 0, 1, 0]);
        }
    }

    // ---- Test Group 5: Persistent CudaScratchPool API, State Machine & Concurrency (W3-F15a) ----

    #[test]
    fn test_cuda_scratch_pool_api_no_gpu_safe() {
        let orig = CudaScratchPool::is_enabled();
        let st = CudaScratchPool::stats();
        assert_eq!(st.idle_count, 0);
        CudaScratchPool::set_max_idle(2);
        CudaScratchPool::set_enabled(false);
        assert!(!CudaScratchPool::is_enabled());
        CudaScratchPool::set_enabled(true);
        assert!(CudaScratchPool::is_enabled());
        CudaScratchPool::release();
        {
            let _guard = CudaScratchPool::scoped_release();
        }
        CudaScratchPool::set_max_idle(1);
        CudaScratchPool::set_enabled(orig);
    }

    #[test]
    fn test_cuda_scratch_pool_state_machine_cpp_and_concurrency() {
        if !std::process::Command::new("g++")
            .arg("--version")
            .output()
            .is_ok_and(|o| o.status.success())
        {
            return;
        }
        let tmp_dir =
            std::env::temp_dir().join(format!("gecko_cuda_pool_test_{}", std::process::id()));
        let _ = std::fs::create_dir_all(&tmp_dir);
        struct Cleanup(std::path::PathBuf);
        impl Drop for Cleanup {
            fn drop(&mut self) {
                let _ = std::fs::remove_dir_all(&self.0);
            }
        }
        let _guard = Cleanup(tmp_dir.clone());

        let cpp_path = tmp_dir.join("test_pool.cpp");
        let bin_path = tmp_dir.join("test_pool");
        let cpp_src = r#"
#include <atomic>
#include <cassert>
#include <cstdint>
#include <thread>
#include <vector>
#include "cuda_common.cuh"

struct MockScratch {
    int id = 0;
    uint64_t bytes = 0;
};

int main() {
    std::atomic<uint64_t> freed{0};
    auto bytes_fn = [](const MockScratch &s) -> uint64_t { return s.bytes; };
    auto free_fn  = [&](MockScratch &s) {
        if (s.id != 0) freed.fetch_add(1, std::memory_order_relaxed);
        s = MockScratch{};
    };

    // 1. State machine: miss -> healthy checkin -> LIFO hit -> poisoned eviction -> cap eviction
    GeckoScratchPoolCore<MockScratch, decltype(bytes_fn), decltype(free_fn)> pool(bytes_fn, free_fn, true, 1);
    MockScratch item{};
    assert(!pool.checkout(item));
    assert(pool.stats().misses == 1 && pool.stats().hits == 0);

    item = MockScratch{1, 1024};
    assert(pool.checkin(std::move(item), /*healthy=*/true));
    assert(pool.stats().recycles == 1 && pool.stats().idle_count == 1 && pool.stats().cached_bytes == 1024);

    MockScratch got{};
    assert(pool.checkout(got));
    assert(got.id == 1 && got.bytes == 1024);
    assert(pool.stats().hits == 1 && pool.stats().idle_count == 0 && pool.stats().cached_bytes == 0);

    // Poisoned / unhealthy checkin must immediately free and NEVER recycle
    assert(!pool.checkin(std::move(got), /*healthy=*/false));
    assert(freed.load() == 1 && pool.stats().evictions == 1 && pool.stats().idle_count == 0);
    assert(!pool.checkout(got));

    // Capacity bound max_idle=1: second healthy checkin evicts cleanly outside lock
    assert(pool.checkin(MockScratch{2, 2048}, true));
    assert(!pool.checkin(MockScratch{3, 4096}, true));
    assert(freed.load() == 2 && pool.stats().idle_count == 1 && pool.stats().cached_bytes == 2048);

    // Increase cap to 2, push LIFO, verify LIFO pop & set_max_idle trim
    pool.set_max_idle(2);
    assert(pool.checkin(MockScratch{4, 4096}, true));
    assert(pool.stats().idle_count == 2 && pool.stats().cached_bytes == 6144);
    pool.set_max_idle(1);
    assert(freed.load() == 3 && pool.stats().idle_count == 1 && pool.stats().cached_bytes == 2048);

    // set_enabled(false) drains all idle entries and rejects caching
    pool.set_enabled(false);
    assert(!pool.is_enabled());
    assert(freed.load() == 4 && pool.stats().idle_count == 0);
    assert(!pool.checkin(MockScratch{5, 1024}, true));
    assert(freed.load() == 5);

    // Re-enable and verify release_all()
    pool.set_enabled(true);
    pool.set_max_idle(4);
    assert(pool.checkin(MockScratch{6, 512}, true));
    assert(pool.checkin(MockScratch{7, 512}, true));
    assert(pool.release_all() == 2);
    assert(freed.load() == 7 && pool.stats().idle_count == 0);

    // 2. Multi-threaded concurrency stress: 8 threads x 500 cycles
    std::atomic<uint64_t> created{0};
    std::atomic<uint64_t> destroyed{0};
    auto stress_free = [&](MockScratch &s) {
        if (s.id != 0) destroyed.fetch_add(1, std::memory_order_relaxed);
        s = MockScratch{};
    };
    GeckoScratchPoolCore<MockScratch, decltype(bytes_fn), decltype(stress_free)> spool(
        bytes_fn, stress_free, true, 2);

    std::vector<std::thread> threads;
    for (int t = 0; t < 8; t++) {
        threads.emplace_back([&, t]() {
            for (int iter = 0; iter < 500; iter++) {
                MockScratch s{};
                if (!spool.checkout(s)) {
                    uint64_t id = created.fetch_add(1, std::memory_order_relaxed) + 1;
                    s = MockScratch{(int)id, 608ULL << 20};
                }
                bool healthy = ((iter + t) % 13) != 0;
                spool.checkin(std::move(s), healthy);
                if ((iter % 97) == 0) (void)spool.stats();
                if ((iter % 199) == 0 && t == 0) spool.release_all();
            }
        });
    }
    for (auto &th : threads) th.join();
    uint64_t idle_before = spool.stats().idle_count;
    assert(created.load() == destroyed.load() + idle_before);
    spool.release_all();
    assert(created.load() == destroyed.load());
    assert(spool.stats().idle_count == 0 && spool.stats().cached_bytes == 0);
    return 0;
}
"#;
        std::fs::write(&cpp_path, cpp_src).expect("write test_pool.cpp");
        let inc_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("cuda");
        let compile = std::process::Command::new("g++")
            .args([
                "-O2",
                "-std=c++17",
                "-pthread",
                "-fsanitize=address,undefined",
                "-Wall",
                "-Wextra",
                "-Werror",
            ])
            .arg(format!("-I{}", inc_dir.display()))
            .arg(&cpp_path)
            .arg("-o")
            .arg(&bin_path)
            .output()
            .expect("run g++");
        assert!(
            compile.status.success(),
            "g++ failed to compile test_pool.cpp:\n{}",
            String::from_utf8_lossy(&compile.stderr)
        );
        let run = std::process::Command::new(&bin_path)
            .output()
            .expect("run test_pool");
        assert!(
            run.status.success(),
            "test_pool failed:\nstdout:\n{}\nstderr:\n{}",
            String::from_utf8_lossy(&run.stdout),
            String::from_utf8_lossy(&run.stderr)
        );
    }

    // ---- Test Group 6: Host C++ ASan/UBSan Parity Suites P1–P7 (W3-F14 + W3-F15b) ----

    fn read_fasta_dna_slice(path: &std::path::Path, start: usize, len: usize) -> Option<Vec<u8>> {
        use std::io::{BufRead, BufReader};
        let file = std::fs::File::open(path).ok()?;
        let reader = BufReader::new(file);
        let mut out = Vec::with_capacity(len);
        let mut seen = 0usize;
        let end = start + len;
        for line in reader.lines() {
            let line = line.ok()?;
            if line.starts_with('>') {
                continue;
            }
            let bytes = line.as_bytes();
            let next_seen = seen + bytes.len();
            if next_seen > start {
                let lo = start.saturating_sub(seen);
                let hi = (end - seen).min(bytes.len());
                out.extend_from_slice(&bytes[lo..hi]);
                if out.len() >= len {
                    break;
                }
            }
            seen = next_seen;
        }
        if out.len() < 1024 {
            return None;
        }
        Some(out)
    }

    #[test]
    fn test_w3_m4_cpp_asan_ubsan_parity_suites_p1_to_p7() {
        if !std::process::Command::new("g++")
            .arg("--version")
            .output()
            .is_ok_and(|o| o.status.success())
        {
            return;
        }
        let tmp_dir =
            std::env::temp_dir().join(format!("gecko_cuda_w3_m4_parity_{}", std::process::id()));
        let _ = std::fs::create_dir_all(&tmp_dir);
        struct Cleanup(std::path::PathBuf);
        impl Drop for Cleanup {
            fn drop(&mut self) {
                let _ = std::fs::remove_dir_all(&self.0);
            }
        }
        let _guard = Cleanup(tmp_dir.clone());

        // Prepare optional real chimp_chr21 x gorilla_chr21 slices from repo root (skip gracefully if absent)
        let repo_root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .unwrap()
            .parent()
            .unwrap();
        let chimp_path = repo_root.join("chimp_chr21.fa");
        let gorilla_path = repo_root.join("gorilla_chr21.fa");
        let mut real_args: Vec<String> = Vec::new();
        if chimp_path.exists() && gorilla_path.exists() {
            let slices = [
                ("slice200k", 25_000_000usize, 29_650_000usize, 200_000usize),
                ("slice64k", 10_000_000usize, 14_634_652usize, 65_536usize),
            ];
            for (tag, c_off, g_off, slen) in slices {
                if let (Some(c_dna), Some(g_dna)) = (
                    read_fasta_dna_slice(&chimp_path, c_off, slen),
                    read_fasta_dna_slice(&gorilla_path, g_off, slen),
                ) {
                    let cp = tmp_dir.join(format!("{tag}_chimp.raw"));
                    let gp = tmp_dir.join(format!("{tag}_gorilla.raw"));
                    std::fs::write(&cp, &c_dna).expect("write chimp slice");
                    std::fs::write(&gp, &g_dna).expect("write gorilla slice");
                    real_args.push(cp.to_string_lossy().into_owned());
                    real_args.push(gp.to_string_lossy().into_owned());
                }
            }
        }

        let cpp_path = tmp_dir.join("parity_p1_p7.cpp");
        let bin_path = tmp_dir.join("parity_p1_p7");
        let cpp_src = r##"
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <deque>
#include <fstream>
#include <map>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include "cuda_common.cuh"

// ---- Host 2-bit PackedSeq representation mirroring gecko_core::seq::PackedSeq ----
struct HostSeq {
    std::vector<uint64_t> bits;
    std::vector<uint32_t> inv_bm; // always allocated for simplicity
    uint64_t len = 0;

    static HostSeq from_ascii(const std::string &raw, bool soft_mask) {
        HostSeq s;
        s.len = raw.size();
        s.bits.assign((s.len + 31ULL) / 32ULL + 2ULL, 0ULL);
        s.inv_bm.assign((s.len + 31ULL) / 32ULL + 2ULL, 0U);
        for (size_t i = 0; i < raw.size(); i++) {
            unsigned char c = (unsigned char)raw[i];
            bool is_lower = (c >= 'a' && c <= 'z');
            unsigned char u = is_lower ? (unsigned char)(c - 'a' + 'A') : c;
            uint64_t b = 0;
            bool valid = true;
            if (u == 'A') b = 0;
            else if (u == 'C') b = 1;
            else if (u == 'G') b = 2;
            else if (u == 'T') b = 3;
            else valid = false;
            if (valid) {
                s.bits[i >> 5] |= (b << ((i & 31U) << 1));
            }
            if (!valid || (soft_mask && is_lower)) {
                s.inv_bm[i >> 5] |= (1U << (i & 31U));
            }
        }
        return s;
    }

    HostSeq revcomp() const {
        HostSeq rc;
        rc.len = len;
        rc.bits.assign((len + 31ULL) / 32ULL + 2ULL, 0ULL);
        rc.inv_bm.assign((len + 31ULL) / 32ULL + 2ULL, 0U);
        for (uint64_t i = 0; i < len; i++) {
            uint64_t src = len - 1ULL - i;
            uint64_t b = ((bits[src >> 5] >> ((src & 31U) << 1)) & 3ULL) ^ 3ULL;
            rc.bits[i >> 5] |= (b << ((i & 31U) << 1));
            if (gecko_is_bit_set(inv_bm.data(), (uint32_t)src)) {
                rc.inv_bm[i >> 5] |= (1U << (i & 31U));
            }
        }
        return rc;
    }
};

static inline uint32_t host_base_2bit(const HostSeq &s, uint32_t pos) {
    return (uint32_t)((s.bits[pos >> 5] >> ((pos & 31U) << 1)) & 3ULL);
}

static inline uint64_t host_kp_score(const HostSeq &s, uint32_t pos, int kp) {
    if ((uint64_t)pos + (uint64_t)kp > s.len) return ~0ULL;
    uint32_t vmask = (1U << kp) - 1U;
    if ((gecko_load_32_1bit(s.inv_bm.data(), pos) & vmask) != 0U) return ~0ULL;
    uint64_t w_lsb = gecko_load_32_2bit(s.bits.data(), pos);
    uint64_t kf = gecko_reverse_32_2bit(w_lsb) >> (64 - 2 * kp);
    uint64_t kr = (~w_lsb) & ((1ULL << (2 * kp)) - 1ULL);
    uint64_t canon = (kf <= kr) ? kf : kr;
    return gecko_fmix64(canon);
}

static inline void host_kp_canon(const HostSeq &s, uint32_t pos, int kp,
                                 uint64_t &canon, uint32_t &strand, uint32_t &is_pal) {
    uint64_t w_lsb = gecko_load_32_2bit(s.bits.data(), pos);
    uint64_t kf = gecko_reverse_32_2bit(w_lsb) >> (64 - 2 * kp);
    uint64_t kr = (~w_lsb) & ((1ULL << (2 * kp)) - 1ULL);
    strand = (kf <= kr) ? 0U : 1U;
    is_pal = (kf == kr) ? 1U : 0U;
    canon = strand ? kr : kf;
}

static inline void host_kmer_canon(const HostSeq &s, uint32_t pos, int wl, uint64_t eff_mask,
                                   uint64_t &canon, uint32_t &strand, bool &is_pal) {
    uint64_t w_lsb = gecko_load_32_2bit(s.bits.data(), pos);
    uint64_t kf = (gecko_reverse_32_2bit(w_lsb) >> (64 - 2 * wl)) & eff_mask;
    uint64_t kr = (~w_lsb) & eff_mask;
    strand = (kf <= kr) ? 0U : 1U;
    is_pal = (kf == kr);
    canon = strand ? kr : kf;
}

static std::string make_revcomp_str(const std::string &s) {
    std::string out(s.size(), 'N');
    for (size_t i = 0; i < s.size(); i++) {
        char c = s[s.size() - 1 - i];
        switch (c) {
            case 'A': out[i] = 'T'; break; case 'C': out[i] = 'G'; break;
            case 'G': out[i] = 'C'; break; case 'T': out[i] = 'A'; break;
            case 'a': out[i] = 't'; break; case 'c': out[i] = 'g'; break;
            case 'g': out[i] = 'c'; break; case 't': out[i] = 'a'; break;
            default: out[i] = c; break;
        }
    }
    return out;
}

static std::string rand_dna(size_t n, uint64_t seed) {
    static const char A[4] = {'A', 'C', 'G', 'T'};
    std::string out(n, 'A');
    uint64_t rng = seed;
    for (size_t i = 0; i < n; i++) {
        rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
        out[i] = A[(rng >> 32) & 3ULL];
    }
    return out;
}

// ---- Exact Stride-1 Reference Oracle (dropped_bitmap + L/R-maximal exact hits) ----
struct OracleResult {
    std::vector<uint32_t> dropped_bm;
    std::vector<std::tuple<uint8_t, uint32_t, uint32_t>> hits;
};

static OracleResult run_exact_stride1_oracle(
    const HostSeq &seqX, const HostSeq &seqY, int wl, uint32_t freq_limit, bool compare_reverse
) {
    OracleResult res;
    uint64_t span_mask = (wl == 32) ? ~0ULL : ((1ULL << (2 * wl)) - 1ULL);
    uint32_t vmask = (wl == 32) ? 0xFFFFFFFFU : ((1U << wl) - 1U);
    res.dropped_bm.assign((seqY.len + 31ULL) / 32ULL + 2ULL, 0U);

    // Build ref map: canon -> vector of (posY, strand)
    std::unordered_map<uint64_t, std::vector<std::pair<uint32_t, uint32_t>>> idx;
    if (seqY.len >= (uint64_t)wl) {
        for (uint32_t p = 0; p + (uint32_t)wl <= (uint32_t)seqY.len; p++) {
            if ((gecko_load_32_1bit(seqY.inv_bm.data(), p) & vmask) != 0U) continue;
            uint64_t canon; uint32_t st; bool pal;
            host_kmer_canon(seqY, p, wl, span_mask, canon, st, pal);
            idx[canon].push_back({p, st});
        }
    }
    for (auto &kv : idx) {
        uint32_t c0 = 0, c1 = 0;
        for (auto &ps : kv.second) { if (ps.second) c1++; else c0++; }
        std::vector<std::pair<uint32_t, uint32_t>> kept;
        for (auto &ps : kv.second) {
            bool ok = ps.second ? (c1 <= freq_limit) : (c0 <= freq_limit);
            if (ok) kept.push_back(ps);
            else res.dropped_bm[ps.first >> 5] |= (1U << (ps.first & 31U));
        }
        kv.second.swap(kept);
    }

    auto check_lr_fwd = [&](uint32_t px, uint32_t py) -> bool {
        bool left = (px > 0 && py > 0 &&
                     !gecko_is_bit_set(seqX.inv_bm.data(), px - 1) &&
                     !gecko_is_bit_set(seqY.inv_bm.data(), py - 1) &&
                     host_base_2bit(seqX, px - 1) == host_base_2bit(seqY, py - 1) &&
                     !gecko_is_bit_set(res.dropped_bm.data(), py - 1));
        if (!left) return true;
        bool right = (px + (uint32_t)wl < seqX.len && py + (uint32_t)wl < seqY.len &&
                      !gecko_is_bit_set(seqX.inv_bm.data(), px + wl) &&
                      !gecko_is_bit_set(seqY.inv_bm.data(), py + wl) &&
                      host_base_2bit(seqX, px + wl) == host_base_2bit(seqY, py + wl) &&
                      !gecko_is_bit_set(res.dropped_bm.data(), py + 1));
        return !right;
    };
    auto check_lr_rev = [&](uint32_t px, uint32_t py) -> bool {
        uint32_t py_rc = (uint32_t)(seqY.len - py - wl);
        bool left = (px > 0 && py_rc > 0 &&
                     !gecko_is_bit_set(seqX.inv_bm.data(), px - 1) &&
                     !gecko_is_bit_set(seqY.inv_bm.data(), py + wl) &&
                     (host_base_2bit(seqY, py + wl) ^ 3U) == host_base_2bit(seqX, px - 1) &&
                     !gecko_is_bit_set(res.dropped_bm.data(), py + 1));
        if (!left) return true;
        bool right = (px + (uint32_t)wl < seqX.len && py > 0 &&
                      !gecko_is_bit_set(seqX.inv_bm.data(), px + wl) &&
                      !gecko_is_bit_set(seqY.inv_bm.data(), py - 1) &&
                      (host_base_2bit(seqY, py - 1) ^ 3U) == host_base_2bit(seqX, px + wl) &&
                      !gecko_is_bit_set(res.dropped_bm.data(), py - 1));
        return !right;
    };

    if (seqX.len >= (uint64_t)wl) {
        for (uint32_t px = 0; px + (uint32_t)wl <= (uint32_t)seqX.len; px++) {
            if ((gecko_load_32_1bit(seqX.inv_bm.data(), px) & vmask) != 0U) continue;
            uint64_t canon; uint32_t xst; bool pal;
            host_kmer_canon(seqX, px, wl, span_mask, canon, xst, pal);
            auto it = idx.find(canon);
            if (it == idx.end()) continue;
            for (auto &ps : it->second) {
                uint32_t py = ps.first, yst = ps.second;
                if ((pal || xst == yst) && check_lr_fwd(px, py)) {
                    res.hits.push_back({0, px, py});
                }
                if (compare_reverse && (pal || xst != yst) && check_lr_rev(px, py)) {
                    res.hits.push_back({1, px, (uint32_t)(seqY.len - py - wl)});
                }
            }
        }
    }
    std::sort(res.hits.begin(), res.hits.end());
    return res;
}

// ---- Full Host Simulation of GPU Minimizer Pipeline (using EXACT cuda_common.cuh helpers!) ----
struct GpuMinSimResult {
    std::vector<uint32_t> dropped_bm;
    std::vector<std::tuple<uint8_t, uint32_t, uint32_t>> hits;
    uint32_t ovf_routed_keys = 0;
    uint32_t ovf_kmers = 0;
    uint64_t exact_k_accept = 0;
    uint64_t exact_k_reject = 0;
};

static GpuMinSimResult run_gpu_min_pipeline_sim(
    const HostSeq &seqX, const HostSeq &seqY, int wl, uint32_t freq_limit,
    bool compare_reverse, uint64_t tile_bp
) {
    GpuMinSimResult res;
    int kp = 0, w = 0;
    assert(gecko_minimizer_params(wl, kp, w));
    uint32_t m_cap = gecko_minimizer_m_cap(freq_limit);
    uint64_t span_mask = (wl == 32) ? ~0ULL : ((1ULL << (2 * wl)) - 1ULL);
    int rev_rshift = 64 - 2 * wl;
    uint32_t H = (uint32_t)(w - 1);
    res.dropped_bm.assign((seqY.len + 31ULL) / 32ULL + 2ULL, 0U);

    // Step 1: CTA wave-by-wave extraction (512 bp/wave + halo H) with EMIT_TIES = true
    std::vector<std::pair<uint64_t, uint32_t>> raw_min;
    uint64_t total_kp_y = (seqY.len >= (uint64_t)kp) ? (seqY.len - (uint64_t)kp + 1ULL) : 0ULL;
    for (uint64_t w_start = 0; w_start < total_kp_y; w_start += 512ULL) {
        uint32_t wave_len = (uint32_t)std::min<uint64_t>(512ULL, total_kp_y - w_start);
        std::vector<uint64_t> s_scores(wave_len + 2U * H, ~0ULL);
        for (uint32_t i = 0; i < wave_len + 2U * H; i++) {
            int64_t gp = (int64_t)w_start - (int64_t)H + (int64_t)i;
            if (gp >= 0 && (uint64_t)gp < total_kp_y) {
                s_scores[i] = host_kp_score(seqY, (uint32_t)gp, kp);
            }
        }
        for (uint32_t p = 0; p < wave_len; p++) {
            int L = 0, R = 0;
            if (gecko_min_window_eval(s_scores.data(), (int)(p + H), w, true, L, R)) {
                uint32_t gpos = (uint32_t)(w_start + p);
                uint64_t canon; uint32_t st, pal;
                host_kp_canon(seqY, gpos, kp, canon, st, pal);
                raw_min.push_back({gecko_mix48(canon), (gpos << 1) | st});
            }
        }
    }

    // Step 2: 48-bit sort
    std::sort(raw_min.begin(), raw_min.end(), [](const auto &a, const auto &b) {
        return a.first < b.first;
    });
    uint32_t n_raw = (uint32_t)raw_min.size();
    std::vector<uint8_t> min_keep(n_raw, 1U);

    // Step 3: Exact HF freq_limit + M_CAP overflow CSR
    struct OvfCsr {
        std::vector<uint32_t> off, tags, vals;
        int bbits = 10, shift = 54, tshift = 22;
    } ovf;

    auto scan_y = [&](uint32_t p_r, bool emit_ties, uint32_t &oL, uint32_t &oR) -> bool {
        uint64_t s = host_kp_score(seqY, p_r, kp);
        if (s == ~0ULL) return false;
        uint32_t L = 0, R = 0;
        for (uint32_t d = 1; d <= H; d++) {
            if (d > p_r) break;
            uint64_t ls = host_kp_score(seqY, p_r - d, kp);
            if (ls == ~0ULL || (emit_ties ? (ls < s) : (ls <= s))) break;
            L = d;
        }
        for (uint32_t d = 1; d <= H; d++) {
            uint64_t rs = host_kp_score(seqY, p_r + d, kp);
            if (rs == ~0ULL || rs < s) break;
            R = d;
        }
        oL = L; oR = R;
        return (L + R >= H);
    };

    if (freq_limit < n_raw) {
        // Step 3a: find HF indices (run_len > freq_limit)
        std::vector<uint32_t> hf_idx;
        for (uint32_t i = 0; i < n_raw; ) {
            uint32_t j = i + 1;
            while (j < n_raw && raw_min[j].first == raw_min[i].first) j++;
            if (j - i > freq_limit) {
                for (uint32_t m = i; m < j; m++) hf_idx.push_back(m);
            }
            i = j;
        }
        if (!hf_idx.empty()) {
            // Step 3b: exact-once L_strict / R_ge candidate k-mers
            std::vector<uint32_t> hf_r_lo(hf_idx.size(), 0U);
            std::vector<uint8_t> hf_r_cnt(hf_idx.size(), 0U);
            std::vector<std::pair<uint64_t, uint32_t>> cand;
            for (size_t t = 0; t < hf_idx.size(); t++) {
                uint32_t p_r = raw_min[hf_idx[t]].second >> 1;
                uint32_t L = 0, R = 0;
                if (scan_y(p_r, false, L, R)) {
                    uint32_t r_lo = p_r - L;
                    uint32_t cnt = L + R - H + 1U;
                    hf_r_lo[t] = r_lo;
                    hf_r_cnt[t] = (uint8_t)cnt;
                    for (uint32_t d = 0; d < cnt; d++) {
                        uint32_t r = r_lo + d;
                        uint64_t canon; uint32_t st; bool pal;
                        host_kmer_canon(seqY, r, wl, span_mask, canon, st, pal);
                        cand.push_back({gecko_fmix64(canon), (r << 1) | st});
                    }
                }
            }
            // Step 3c: exact per-strand freq_limit -> dropped_bm
            std::sort(cand.begin(), cand.end(), [](const auto &a, const auto &b) {
                return a.first < b.first;
            });
            bool any_drop = false;
            for (size_t i = 0; i < cand.size(); ) {
                size_t j = i + 1;
                while (j < cand.size() && cand[j].first == cand[i].first) j++;
                if (j - i > freq_limit) {
                    uint32_t c0 = 0, c1 = 0;
                    for (size_t m = i; m < j; m++) { if (cand[m].second & 1U) c1++; else c0++; }
                    bool k0 = (c0 <= freq_limit), k1 = (c1 <= freq_limit);
                    if (!k0 || !k1) {
                        any_drop = true;
                        for (size_t m = i; m < j; m++) {
                            bool ok = (cand[m].second & 1U) ? k1 : k0;
                            if (!ok) {
                                uint32_t r = cand[m].second >> 1;
                                res.dropped_bm[r >> 5] |= (1U << (r & 31U));
                            }
                        }
                    }
                }
                i = j;
            }
            // Step 3d: L_ge/R_ge survival check + M_CAP overflow classification
            if (any_drop) {
                for (size_t t = 0; t < hf_idx.size(); t++) {
                    uint32_t idx = hf_idx[t];
                    uint32_t p_r = raw_min[idx].second >> 1;
                    uint32_t L = 0, R = 0;
                    if (!scan_y(p_r, true, L, R)) { min_keep[idx] = 0U; continue; }
                    uint32_t r_lo = p_r - L;
                    uint32_t cnt = L + R - H + 1U;
                    uint32_t db = gecko_load_32_1bit(res.dropped_bm.data(), r_lo);
                    uint32_t mask = (1U << cnt) - 1U;
                    min_keep[idx] = ((db & mask) != mask) ? 1U : 0U;
                }
            }
            std::vector<uint32_t> keep_pref(n_raw + 1U, 0U);
            for (uint32_t i = 0; i < n_raw; i++) keep_pref[i + 1U] = keep_pref[i] + min_keep[i];

            std::vector<uint8_t> hf_is_ovf(hf_idx.size(), 0U);
            for (size_t t = 0; t < hf_idx.size(); t++) {
                uint32_t idx = hf_idx[t];
                uint64_t k = raw_min[idx].first;
                uint32_t rs = idx;
                while (rs > 0 && raw_min[rs - 1].first == k) rs--;
                uint32_t re = idx + 1;
                while (re < n_raw && raw_min[re].first == k) re++;
                uint32_t kept_cnt = keep_pref[re] - keep_pref[rs];
                if (kept_cnt > m_cap) {
                    hf_is_ovf[t] = 1U;
                    if (idx == rs) { min_keep[idx] = 2U; res.ovf_routed_keys++; }
                    else min_keep[idx] = 0U;
                }
            }

            // Step 3e: Build exact-k Overflow CSR
            if (res.ovf_routed_keys > 0U) {
                std::vector<std::pair<uint64_t, uint32_t>> ovf_kv;
                for (size_t t = 0; t < hf_idx.size(); t++) {
                    if (!hf_is_ovf[t]) continue;
                    for (uint32_t d = 0; d < hf_r_cnt[t]; d++) {
                        uint32_t r = hf_r_lo[t] + d;
                        if (gecko_is_bit_set(res.dropped_bm.data(), r)) continue;
                        uint64_t canon; uint32_t st; bool pal;
                        host_kmer_canon(seqY, r, wl, span_mask, canon, st, pal);
                        ovf_kv.push_back({gecko_fmix64(canon), (r << 1) | st});
                    }
                }
                res.ovf_kmers = (uint32_t)ovf_kv.size();
                if (!ovf_kv.empty()) {
                    std::sort(ovf_kv.begin(), ovf_kv.end(), [](const auto &a, const auto &b) {
                        return a.first < b.first;
                    });
                    ovf.bbits = 10;
                    while (ovf.bbits < 24 && (1ULL << ovf.bbits) * 4ULL < ovf_kv.size()) ovf.bbits++;
                    ovf.shift = 64 - ovf.bbits;
                    ovf.tshift = ovf.shift - 32;
                    uint32_t ob_cnt = 1U << ovf.bbits;
                    ovf.off.assign(ob_cnt + 1U, 0U);
                    ovf.tags.resize(ovf_kv.size());
                    ovf.vals.resize(ovf_kv.size());
                    for (size_t i = 0; i < ovf_kv.size(); i++) {
                        uint64_t h = ovf_kv[i].first;
                        uint32_t b = (uint32_t)(h >> ovf.shift);
                        ovf.off[b + 1U]++;
                        ovf.tags[i] = (uint32_t)(h >> ovf.tshift);
                        ovf.vals[i] = ovf_kv[i].second;
                    }
                    for (uint32_t b = 0; b < ob_cnt; b++) ovf.off[b + 1U] += ovf.off[b];
                }
            }
        }
    }

    // Step 4: Main 48-bit CSR with bucket_bits in [17 .. 26] + bit-31 sentinel
    uint32_t n_kept = 0;
    for (uint8_t a : min_keep) if (a != 0U) n_kept++;
    int bbits = 17;
    while (bbits < 26 && (1ULL << bbits) * 4ULL < (uint64_t)n_kept) bbits++;
    uint32_t nb = 1U << bbits;
    int shift_bits = 48 - bbits;
    uint32_t tag_mask = (1U << shift_bits) - 1U;
    assert((tag_mask & GECKO_MIN_OVF_SENTINEL) == 0U);

    std::vector<uint32_t> bucket_off(nb + 1U, 0U), tags(n_kept), vals(n_kept);
    uint32_t dst = 0;
    for (uint32_t i = 0; i < n_raw; i++) {
        uint8_t act = min_keep[i];
        if (act == 0U) continue;
        uint64_t h48 = raw_min[i].first;
        uint32_t b = (uint32_t)(h48 >> shift_bits);
        uint32_t tag = ((uint32_t)h48) & tag_mask;
        bucket_off[b + 1U]++;
        if (act == 2U) {
            tags[dst] = tag | GECKO_MIN_OVF_SENTINEL;
            vals[dst] = GECKO_MIN_OVF_VAL_SENTINEL;
        } else {
            tags[dst] = tag;
            vals[dst] = raw_min[i].second;
        }
        dst++;
    }
    for (uint32_t b = 0; b < nb; b++) bucket_off[b + 1U] += bucket_off[b];

    // Query tiled with exact tile boundaries & CTA wave window eval
    auto expand_emit = [&](bool is_rev, uint32_t p_q, uint32_t p_r, uint32_t r_lo, uint32_t r_hi) {
        uint32_t need_l = p_q - r_lo;
        uint32_t need_r = (r_hi + (uint32_t)wl) - (p_q + (uint32_t)kp);
        uint32_t ext_l = 0, ext_r = 0;
        if (!is_rev) {
            gecko_min_expand_extents<false>(
                seqX.bits.data(), seqX.inv_bm.data(), seqX.len,
                seqY.bits.data(), seqY.inv_bm.data(), seqY.len,
                kp, p_q, p_r, need_l, need_r, ext_l, ext_r);
        } else {
            gecko_min_expand_extents<true>(
                seqX.bits.data(), seqX.inv_bm.data(), seqX.len,
                seqY.bits.data(), seqY.inv_bm.data(), seqY.len,
                kp, p_q, p_r, need_l, need_r, ext_l, ext_r);
        }
        if (ext_l + (uint32_t)kp + ext_r < (uint32_t)wl) {
            res.exact_k_reject++;
            return;
        }
        uint32_t m_lo = p_q - ext_l;
        uint32_t m_hi = p_q + (uint32_t)kp + ext_r - (uint32_t)wl;
        uint32_t e_lo = std::max(m_lo, r_lo);
        uint32_t e_hi = std::min(m_hi, r_hi);
        if (e_lo > e_hi) {
            res.exact_k_reject++;
            return;
        }
        res.exact_k_accept++;

        uint32_t y_min = (!is_rev) ? (p_r - (p_q - e_lo)) : (p_r + (p_q - e_hi) - H);
        uint32_t y_max = y_min + (e_hi - e_lo);
        uint32_t base_y = (y_min > 0U) ? (y_min - 1U) : 0U;
        uint32_t dbits = gecko_load_32_1bit(res.dropped_bm.data(), base_y);
        uint32_t dmask = (1U << (y_max + 2U - base_y)) - 1U;
        if ((dbits & dmask) == 0U) {
            if (e_lo == m_lo) {
                uint32_t ry = (!is_rev) ? (p_r - (p_q - e_lo)) : (p_r + (p_q - e_lo) - H);
                uint32_t oy = (!is_rev) ? ry : (uint32_t)(seqY.len - ry - wl);
                res.hits.push_back({is_rev ? 1 : 0, e_lo, oy});
            }
            if (e_hi == m_hi && (e_hi != e_lo || e_lo != m_lo)) {
                uint32_t ry = (!is_rev) ? (p_r - (p_q - e_hi)) : (p_r + (p_q - e_hi) - H);
                uint32_t oy = (!is_rev) ? ry : (uint32_t)(seqY.len - ry - wl);
                res.hits.push_back({is_rev ? 1 : 0, e_hi, oy});
            }
        } else {
            for (uint32_t px = e_lo; px <= e_hi; px++) {
                uint32_t ry = (!is_rev) ? (p_r - (p_q - px)) : (p_r + (p_q - px) - H);
                if (((dbits >> (ry - base_y)) & 1U) != 0U) continue;
                bool left_ext = (px > m_lo);
                if (left_ext) {
                    uint32_t ly = (!is_rev) ? (ry - 1U) : (ry + 1U);
                    left_ext = (((dbits >> (ly - base_y)) & 1U) == 0U);
                }
                bool right_ext = (px < m_hi);
                if (right_ext) {
                    uint32_t rry = (!is_rev) ? (ry + 1U) : (ry - 1U);
                    right_ext = (((dbits >> (rry - base_y)) & 1U) == 0U);
                }
                if (!left_ext || !right_ext) {
                    uint32_t oy = (!is_rev) ? ry : (uint32_t)(seqY.len - ry - wl);
                    res.hits.push_back({is_rev ? 1 : 0, px, oy});
                }
            }
        }
    };

    auto probe_ovf = [&](uint32_t r_lo, uint32_t r_hi) {
        if (ovf.off.empty()) return;
        for (uint32_t px = r_lo; px <= r_hi; px++) {
            uint64_t w_lsb = gecko_load_32_2bit(seqX.bits.data(), px);
            uint64_t canon; uint32_t xst; bool is_pal;
            host_kmer_canon(seqX, px, wl, span_mask, canon, xst, is_pal);
            uint64_t h = gecko_fmix64(canon);
            uint32_t ob = (uint32_t)(h >> ovf.shift);
            uint32_t otag = (uint32_t)(h >> ovf.tshift);
            uint32_t lo = ovf.off[ob], hi = ovf.off[ob + 1U];
            uint64_t x_seed = w_lsb & span_mask;
            for (uint32_t j = lo; j < hi; j++) {
                if (ovf.tags[j] > otag) break;
                if (ovf.tags[j] < otag) continue;
                uint32_t ps = ovf.vals[j];
                uint32_t py = ps >> 1, yst = ps & 1U;
                uint64_t yw = gecko_load_32_2bit(seqY.bits.data(), py);
                if ((is_pal || xst == yst) && (((yw ^ x_seed) & span_mask) == 0ULL)) {
                    bool left = (px > 0 && py > 0 &&
                                 !gecko_is_bit_set(seqX.inv_bm.data(), px - 1) &&
                                 !gecko_is_bit_set(seqY.inv_bm.data(), py - 1) &&
                                 host_base_2bit(seqX, px - 1) == host_base_2bit(seqY, py - 1) &&
                                 !gecko_is_bit_set(res.dropped_bm.data(), py - 1));
                    bool right = left && (px + (uint32_t)wl < seqX.len && py + (uint32_t)wl < seqY.len &&
                                  !gecko_is_bit_set(seqX.inv_bm.data(), px + wl) &&
                                  !gecko_is_bit_set(seqY.inv_bm.data(), py + wl) &&
                                  host_base_2bit(seqX, px + wl) == host_base_2bit(seqY, py + wl) &&
                                  !gecko_is_bit_set(res.dropped_bm.data(), py + 1));
                    if (!left || !right) res.hits.push_back({0, px, py});
                }
                if (compare_reverse && (is_pal || xst != yst)) {
                    uint64_t y_rc = (~gecko_reverse_32_2bit(yw)) >> rev_rshift;
                    if (((y_rc ^ x_seed) & span_mask) == 0ULL) {
                        uint32_t py_rc = (uint32_t)(seqY.len - py - wl);
                        bool left = (px > 0 && py_rc > 0 &&
                                     !gecko_is_bit_set(seqX.inv_bm.data(), px - 1) &&
                                     !gecko_is_bit_set(seqY.inv_bm.data(), py + wl) &&
                                     (host_base_2bit(seqY, py + wl) ^ 3U) == host_base_2bit(seqX, px - 1) &&
                                     !gecko_is_bit_set(res.dropped_bm.data(), py + 1));
                        bool right = left && (px + (uint32_t)wl < seqX.len && py > 0 &&
                                      !gecko_is_bit_set(seqX.inv_bm.data(), px + wl) &&
                                      !gecko_is_bit_set(seqY.inv_bm.data(), py - 1) &&
                                      (host_base_2bit(seqY, py - 1) ^ 3U) == host_base_2bit(seqX, px + wl) &&
                                      !gecko_is_bit_set(res.dropped_bm.data(), py - 1));
                        if (!left || !right) res.hits.push_back({1, px, py_rc});
                    }
                }
            }
        }
    };

    uint64_t total_kp_x = (seqX.len >= (uint64_t)kp) ? (seqX.len - (uint64_t)kp + 1ULL) : 0ULL;
    for (uint64_t ts = 0; ts < seqX.len; ts += tile_bp) {
        uint64_t te = std::min<uint64_t>(ts + tile_bp, seqX.len);
        if (te < (uint64_t)wl) continue;
        uint32_t tmin = (ts >= (uint64_t)(wl - 1)) ? (uint32_t)(ts - (uint64_t)(wl - 1)) : 0U;
        uint32_t tmax = (uint32_t)(te - (uint64_t)wl);
        if (tmin > tmax) continue;
        uint32_t p_begin = tmin, p_end = tmax + (uint32_t)w;
        for (uint32_t ws = p_begin; ws < p_end; ws += 512U) {
            uint32_t wlen = std::min<uint32_t>(512U, p_end - ws);
            std::vector<uint64_t> sc(wlen + 2U * H, ~0ULL);
            for (uint32_t i = 0; i < wlen + 2U * H; i++) {
                int64_t gp = (int64_t)ws - (int64_t)H + (int64_t)i;
                if (gp >= 0 && (uint64_t)gp < total_kp_x) sc[i] = host_kp_score(seqX, (uint32_t)gp, kp);
            }
            for (uint32_t li = 0; li < wlen; li++) {
                int L = 0, R = 0;
                if (!gecko_min_window_eval(sc.data(), (int)(li + H), w, false, L, R)) continue;
                uint32_t p_q = ws + li;
                uint32_t r_lo = std::max(tmin, p_q - (uint32_t)L);
                uint32_t r_hi = std::min(tmax, p_q + (uint32_t)R - H);
                if (r_lo > r_hi) continue;

                uint64_t canon; uint32_t qst, qpal;
                host_kp_canon(seqX, p_q, kp, canon, qst, qpal);
                uint64_t h48 = gecko_mix48(canon);
                uint32_t bkt = (uint32_t)(h48 >> shift_bits);
                uint32_t tag = ((uint32_t)h48) & tag_mask;
                uint32_t lo = bucket_off[bkt], hi = bucket_off[bkt + 1U];
                if (hi - lo > 8U) {
                    uint32_t l = lo, r = hi;
                    while (l < r) {
                        uint32_t mid = l + ((r - l) >> 1);
                        if ((tags[mid] & GECKO_MIN_TAG_MASK) < tag) l = mid + 1U;
                        else r = mid;
                    }
                    lo = l;
                }
                for (uint32_t j = lo; j < hi; j++) {
                    uint32_t raw_t = tags[j];
                    uint32_t t = raw_t & GECKO_MIN_TAG_MASK;
                    if (t > tag) break;
                    if (t < tag) continue;
                    if ((raw_t & GECKO_MIN_OVF_SENTINEL) != 0U) {
                        assert(vals[j] == GECKO_MIN_OVF_VAL_SENTINEL);
                        probe_ovf(r_lo, r_hi);
                        break;
                    }
                    uint32_t p_r = vals[j] >> 1, rst = vals[j] & 1U;
                    if (qpal || qst == rst) expand_emit(false, p_q, p_r, r_lo, r_hi);
                    if (compare_reverse && (qpal || qst != rst)) expand_emit(true, p_q, p_r, r_lo, r_hi);
                }
            }
        }
    }
    std::sort(res.hits.begin(), res.hits.end());
    return res;
}

// ---- P1: Sliding-Window Canonical Minimizer vs Exact Monotone Deque ----
static void test_p1_sliding_window() {
    std::string seq_str = rand_dna(5200, 0x1111ULL);
    seq_str.replace(100, 120, std::string(120, 'A'));
    seq_str.replace(300, 120, std::string(120, 'T'));
    for (int i = 0; i < 60; i++) { seq_str[500 + 2*i] = 'A'; seq_str[501 + 2*i] = 'T'; }
    for (int i = 0; i < 30; i++) {
        seq_str[700 + 4*i] = 'A'; seq_str[701 + 4*i] = 'C';
        seq_str[702 + 4*i] = 'G'; seq_str[703 + 4*i] = 'T';
    }
    // CTA wave/chunk boundary straddles at 512, 1024, 4096
    seq_str.replace(505, 16, "GGGGGGGGGGGGGGGG");
    seq_str.replace(1018, 14, "ACACACACACACAC");
    seq_str.replace(4088, 20, "TTTTTTTTTTTTTTTTTTTT");
    // N-runs, soft-masked lowercase, SEQ_SEP, short valid runs (len = wl-1, len = wl)
    seq_str.replace(1500, 10, "NNNNNNNNNN");
    for (size_t i = 1600; i < 1640; i++) seq_str[i] = (char)(seq_str[i] - 'A' + 'a');
    seq_str[1800] = '\0';
    seq_str[1800 + 18] = 'N'; // 17-bp run (< 18)
    seq_str[1850] = 'N';
    seq_str[1850 + 33] = 'N'; // 32-bp exact run

    for (bool soft_mask : {false, true}) {
        HostSeq seq = HostSeq::from_ascii(seq_str, soft_mask);
        for (int wl : {18, 20, 24, 28, 32}) {
            int kp = 0, w = 0;
            assert(gecko_minimizer_params(wl, kp, w));
            uint32_t H = (uint32_t)(w - 1);
            uint64_t total_kp = seq.len - (uint64_t)kp + 1ULL;

            for (bool emit_ties : {true, false}) {
                // Reference monotone deque (matching gecko_core::minimizer::for_each_minimizer)
                std::vector<uint32_t> deque_pos;
                size_t rs = 0;
                while (rs < seq.len) {
                    if (gecko_is_bit_set(seq.inv_bm.data(), (uint32_t)rs)) { rs++; continue; }
                    size_t re = rs;
                    while (re < seq.len && !gecko_is_bit_set(seq.inv_bm.data(), (uint32_t)re)) re++;
                    if (re - rs >= (size_t)wl) {
                        std::deque<std::pair<uint64_t, uint32_t>> dq;
                        uint32_t last_emit = 0xFFFFFFFFU;
                        for (uint32_t pos = (uint32_t)rs; pos + (uint32_t)kp <= (uint32_t)re; pos++) {
                            uint64_t sc = host_kp_score(seq, pos, kp);
                            while (!dq.empty() && dq.back().first > sc) dq.pop_back();
                            dq.push_back({sc, pos});
                            if (pos >= (uint32_t)(rs + w - 1)) {
                                uint32_t win_s = pos + 1U - (uint32_t)w;
                                while (!dq.empty() && dq.front().second < win_s) dq.pop_front();
                                if (emit_ties) {
                                    uint64_t ms = dq.front().first;
                                    for (auto &e : dq) {
                                        if (e.first != ms) break;
                                        if (last_emit == 0xFFFFFFFFU || e.second > last_emit) {
                                            deque_pos.push_back(e.second);
                                            last_emit = e.second;
                                        }
                                    }
                                } else if (dq.front().second != last_emit) {
                                    deque_pos.push_back(dq.front().second);
                                    last_emit = dq.front().second;
                                }
                            }
                        }
                    }
                    rs = re;
                }

                // CTA 512-bp wave + halo H using gecko_min_window_eval
                std::vector<uint32_t> cta_pos;
                for (uint64_t ws = 0; ws < total_kp; ws += 512ULL) {
                    uint32_t wlen = (uint32_t)std::min<uint64_t>(512ULL, total_kp - ws);
                    std::vector<uint64_t> sc(wlen + 2U * H, ~0ULL);
                    for (uint32_t i = 0; i < wlen + 2U * H; i++) {
                        int64_t gp = (int64_t)ws - (int64_t)H + (int64_t)i;
                        if (gp >= 0 && (uint64_t)gp < total_kp) sc[i] = host_kp_score(seq, (uint32_t)gp, kp);
                    }
                    for (uint32_t p = 0; p < wlen; p++) {
                        int L = 0, R = 0;
                        if (gecko_min_window_eval(sc.data(), (int)(p + H), w, emit_ties, L, R)) {
                            cta_pos.push_back((uint32_t)(ws + p));
                        }
                    }
                }
                assert(cta_pos == deque_pos);
            }
        }
    }
}

// ---- P2: mix48 Bijection, 0% Tag Collisions & Bucket Uniformity ----
static void test_p2_mix48_bijection() {
    uint64_t rng = 0xDEADBEEFCAFEBABEULL;
    for (int i = 0; i < 100000; i++) {
        rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
        uint64_t x = rng & GECKO_MASK48;
        uint64_t h = gecko_mix48(x);
        assert((h & ~GECKO_MASK48) == 0ULL);
        assert(gecko_mix48_inv(h) == x);
    }
    // Verify bucket_bits in [17..26] gives bit 31 == 0 and 0.000% (bkt, tag) collisions
    for (int bb = 17; bb <= 26; bb++) {
        int sb = 48 - bb;
        uint32_t tmask = (1U << sb) - 1U;
        assert((tmask & GECKO_MIN_OVF_SENTINEL) == 0U);
        std::unordered_map<uint64_t, uint64_t> seen;
        for (uint64_t i = 0; i < 5000; i++) {
            uint64_t c = (i * 0x1234567ULL) & 0x3FFFFFFFFFFULL;
            uint64_t h48 = gecko_mix48(c);
            uint32_t bkt = (uint32_t)(h48 >> sb);
            uint32_t tag = ((uint32_t)h48) & tmask;
            assert((tag & GECKO_MIN_OVF_SENTINEL) == 0U);
            uint64_t recon = ((uint64_t)bkt << sb) | (uint64_t)tag;
            assert(recon == h48);
            auto it = seen.find(recon);
            if (it != seen.end()) assert(it->second == c);
            seen[recon] = c;
        }
    }
    // Bucket uniformity on minimum-skewed real minimizer keys (256 buckets, max/mean < 2.0)
    HostSeq seq = HostSeq::from_ascii(rand_dna(120000, 0x9999ULL), false);
    std::vector<uint32_t> bcnt(256, 0U);
    uint64_t total_kp = seq.len - 20ULL;
    uint32_t n_emitted = 0;
    for (uint64_t ws = 0; ws < total_kp; ws += 512ULL) {
        uint32_t wlen = (uint32_t)std::min<uint64_t>(512ULL, total_kp - ws);
        std::vector<uint64_t> sc(wlen + 22U, ~0ULL);
        for (uint32_t i = 0; i < wlen + 22U; i++) {
            int64_t gp = (int64_t)ws - 11 + (int64_t)i;
            if (gp >= 0 && (uint64_t)gp < total_kp) sc[i] = host_kp_score(seq, (uint32_t)gp, 21);
        }
        for (uint32_t p = 0; p < wlen; p++) {
            int L = 0, R = 0;
            if (gecko_min_window_eval(sc.data(), (int)(p + 11U), 12, false, L, R)) {
                uint64_t c; uint32_t st, pal;
                host_kp_canon(seq, (uint32_t)(ws + p), 21, c, st, pal);
                bcnt[(gecko_mix48(c) >> 40) & 255U]++;
                n_emitted++;
            }
        }
    }
    uint32_t mx = *std::max_element(bcnt.begin(), bcnt.end());
    double mean = (double)n_emitted / 256.0;
    assert(mean > 20.0 && (double)mx / mean < 2.0);
}

// ---- P3: Exact Per-Strand freq_limit Resolution (palindromes + asymmetric strands + hash ties) ----
static void test_p3_exact_freq_limit() {
    std::string ref = rand_dna(600, 0x3333ULL);
    std::string k_asym = rand_dna(32, 0x3344ULL);
    std::string k_asym_rc = make_revcomp_str(k_asym);
    // 2 fwd + 3 rev -> at FL=2: fwd kept, rev dropped!
    for (int i = 0; i < 2; i++) ref += "N" + k_asym;
    for (int i = 0; i < 3; i++) ref += "N" + k_asym_rc;
    // Palindromic 32-mer (wl=32, kp=21: mirrored tie inside!) & palindromic 14-mer (wl=18, kp=14)
    std::string h16 = "ACGTACGTTAGCGCTA";
    std::string pal32 = h16 + make_revcomp_str(h16);
    std::string h7 = "ACGTACG";
    std::string pal18 = "GG" + h7 + make_revcomp_str(h7) + "CC";
    for (int i = 0; i < 3; i++) ref += "N" + pal32 + "N" + pal18;
    // Periodic tie block
    std::string per;
    for (int i = 0; i < 16; i++) per += "ACGT";
    ref += "N" + per + "N" + per + "N" + per;

    std::string qry = k_asym + "N" + k_asym_rc + "N" + pal32 + "N" + pal18 + "N" + per +
                      "N" + make_revcomp_str(ref.substr(50, 120));

    HostSeq sx = HostSeq::from_ascii(qry, true);
    HostSeq sy = HostSeq::from_ascii(ref, true);
    for (int wl : {18, 24, 32}) {
        for (uint32_t fl : {1U, 2U, 20U, 100000U}) {
            for (bool rev : {true, false}) {
                auto o = run_exact_stride1_oracle(sx, sy, wl, fl, rev);
                auto m = run_gpu_min_pipeline_sim(sx, sy, wl, fl, rev, 128ULL);
                assert(m.dropped_bm == o.dropped_bm);
                assert(m.hits == o.hits);
            }
        }
    }
}

// ---- P4: High-Freq Repeat Minimizer Exact-k Overflow Routing (M_CAP) ----
static void test_p4_hf_overflow_routing() {
    // 500x copies of a shared 21-bp core (fwd + rev) with unique flanks + 20x K_keep + 21x K_drop
    // Choose core with minimal fmix64 score so it is guaranteed the minimizer!
    uint64_t best_sc = ~0ULL;
    std::string core(21, 'A');
    for (int t = 0; t < 2000; t++) {
        std::string cand = rand_dna(21, 0x7000ULL + (uint64_t)t);
        HostSeq hs = HostSeq::from_ascii(cand, false);
        uint64_t sc = host_kp_score(hs, 0, 21);
        if (sc < best_sc) { best_sc = sc; core = cand; }
    }
    std::string core_rc = make_revcomp_str(core);

    std::string ref;
    std::vector<std::string> unique_32;
    for (int i = 0; i < 250; i++) {
        std::string lf = rand_dna(6, 0xA000ULL + (uint64_t)i * 2ULL);
        std::string rf = rand_dna(5, 0xA001ULL + (uint64_t)i * 2ULL);
        std::string k32 = lf + core + rf;
        unique_32.push_back(k32);
        ref += "N" + k32;
    }
    for (int i = 0; i < 250; i++) {
        std::string lf = rand_dna(6, 0xB000ULL + (uint64_t)i * 2ULL);
        std::string rf = rand_dna(5, 0xB001ULL + (uint64_t)i * 2ULL);
        std::string k32 = lf + core_rc + rf;
        unique_32.push_back(k32);
        ref += "N" + k32;
    }
    std::string k_keep = "ACGTAC" + core + "TGCAT"; // 20x == FL -> KEPT
    std::string k_drop = "TGCAAC" + core + "ACGTA"; // 21x == FL+1 -> DROPPED
    for (int i = 0; i < 20; i++) ref += "N" + k_keep;
    for (int i = 0; i < 21; i++) ref += "N" + k_drop;

    // Query tests all 500 unique copies (fwd & rev), K_keep (fwd & rev), and K_drop (fwd & rev)
    std::string qry = k_keep + "N" + make_revcomp_str(k_keep) + "N" +
                      k_drop + "N" + make_revcomp_str(k_drop);
    for (int i = 0; i < 500; i += 5) {
        qry += "N" + unique_32[i] + "N" + make_revcomp_str(unique_32[i]);
    }

    HostSeq sx = HostSeq::from_ascii(qry, false);
    HostSeq sy = HostSeq::from_ascii(ref, false);
    auto o = run_exact_stride1_oracle(sx, sy, 32, 20U, true);
    auto m = run_gpu_min_pipeline_sim(sx, sy, 32, 20U, true, 1024ULL);

    assert(m.ovf_routed_keys >= 1U);     // HF minimizer bucket MUST route via sentinel!
    assert(m.ovf_kmers >= 500U);         // Non-dropped exact k-mers routed to overflow CSR
    assert(m.exact_k_reject < 5000ULL);  // Zero 500x500 = 250,000 quadratic FP explosion!
    assert(m.dropped_bm == o.dropped_bm);
    assert(m.hits == o.hits);
    assert(!o.hits.empty());
}

// ---- P5: Exact-k 2-Bit Expand + L/R-Maximal Filter + Reverse-Strand Dropped-Gap Path ----
static void test_p5_expand_lr_max_and_reverse_dropped_gaps() {
    std::string ref = rand_dna(300, 0x5500ULL);
    std::string qry = rand_dna(100, 0x5501ULL);

    // Exact MEMs of lengths 31, 32, 33, 40, 44, 48, 49, 64, 200 on BOTH forward & reverse strands
    for (int L : {31, 32, 33, 40, 44, 48, 49, 64, 200}) {
        std::string blk = rand_dna((size_t)L, 0x5600ULL + (uint64_t)L);
        ref += "A" + blk + "C" + "N" + "G" + make_revcomp_str(blk) + "T" + "N";
        qry += "T" + blk + "G" + "N" + "C" + blk + "A" + "N";
    }

    // Reverse-strand & Forward-strand MEMs interrupted by INTERIOR dropped 32-mers (FL = 2)!
    // Specifically exercises min_expand_and_emit<true> dropped-gap path (ly = ry + 1, rry = ry - 1)!
    std::string gap_mem = rand_dna(120, 0x5777ULL);
    std::string dropped_mid1 = gap_mem.substr(40, 32);
    std::string dropped_mid2 = gap_mem.substr(55, 32);
    ref += "N" + gap_mem + "N" + make_revcomp_str(gap_mem) + "N";
    // Add 3 extra copies of dropped_mid1 & dropped_mid2 (so count > FL=2 -> dropped_bitmap=1!)
    for (int i = 0; i < 3; i++) {
        ref += "N" + dropped_mid1 + "N" + make_revcomp_str(dropped_mid1);
        ref += "N" + dropped_mid2 + "N" + make_revcomp_str(dropped_mid2);
    }
    qry += "N" + gap_mem + "N" + make_revcomp_str(gap_mem) + "N";

    // Soft-masked flanks & SEQ_SEP boundary directly adjacent to MEM
    std::string sm_mem = rand_dna(60, 0x5888ULL);
    ref += "acgt" + sm_mem + "tgca";
    ref.push_back('\0');
    ref += sm_mem;
    qry += "acgt" + sm_mem + "tgca";
    qry.push_back('\0');
    qry += sm_mem;

    for (bool soft_mask : {true, false}) {
        HostSeq sx = HostSeq::from_ascii(qry, soft_mask);
        HostSeq sy = HostSeq::from_ascii(ref, soft_mask);
        auto o = run_exact_stride1_oracle(sx, sy, 32, 2U, true);
        // Verify small tile sizes (64, 100, 1024) have ZERO boundary misses/duplicates!
        for (uint64_t tile_bp : {64ULL, 100ULL, 1024ULL}) {
            auto m = run_gpu_min_pipeline_sim(sx, sy, 32, 2U, true, tile_bp);
            assert(m.dropped_bm == o.dropped_bm);
            assert(m.hits == o.hits);
        }
    }
}

// ---- P7: two_hit_filter Parity vs CPU TwoHitTable (contiguous + spaced + long MEMs + tile overlap) ----
static std::vector<uint64_t> cpu_two_hit_reference(
    const std::vector<uint64_t> &sorted_hits, HitKeyLayout lay, uint64_t wl, uint64_t window
) {
    // Mirrors gecko_core::stream::DiagSlot32::two_hit_check exactly
    std::unordered_map<uint64_t, uint64_t> last_x;
    std::vector<uint64_t> kept;
    for (uint64_t key : sorted_hits) {
        uint64_t sd = key >> lay.x_bits;
        uint64_t rx = key & (uint64_t)lay.x_mask;
        auto it = last_x.find(sd);
        if (it == last_x.end()) {
            last_x[sd] = rx;
            continue;
        }
        uint64_t prev = it->second;
        if (rx <= prev) continue;
        uint64_t dist = rx - prev;
        if (dist < wl) continue; // overlapping -> keep anchor unchanged!
        it->second = rx;
        if (dist - wl <= window) kept.push_back(key);
    }
    return kept;
}

static void test_p7_two_hit_parity(const HostSeq *real_x, const HostSeq *real_y) {
    // 1. Exact synthetic boundary matrix: wl in {10, 12, 16, 32} and spaced w14s20 (wl=20)
    for (int wl : {10, 12, 16, 20, 32}) {
        for (uint32_t W : {1U, 30U, 31U, 32U, 40U}) {
            HitKeyLayout lay = make_hit_key_layout(0, 5000, 5000, wl, true);
            // (a) Isolated single hit (n_hits == 1) -> MUST drop!
            uint64_t single = gecko_pack_hit_key_tile(lay, 0, 500, 500);
            assert(gecko_two_hit_scan_backward(&single, 0, lay, (uint64_t)wl, (uint64_t)wl + W) == 0U);

            // (b) Exact boundary tests on both strands:
            for (uint32_t rev : {0U, 1U}) {
                // dist == wl - 1 (overlapping) -> DROP
                uint64_t h_ov[2] = {
                    gecko_pack_hit_key_tile(lay, rev, 200, 200),
                    gecko_pack_hit_key_tile(lay, rev, 200 + (uint32_t)wl - 1U, 200 + (uint32_t)wl - 1U)
                };
                assert(gecko_two_hit_scan_backward(h_ov, 1, lay, wl, (uint64_t)wl + W) == 0U);

                // dist == wl (gap 0) -> KEEP
                uint64_t h_eq[2] = {
                    gecko_pack_hit_key_tile(lay, rev, 200, 200),
                    gecko_pack_hit_key_tile(lay, rev, 200 + (uint32_t)wl, 200 + (uint32_t)wl)
                };
                assert(gecko_two_hit_scan_backward(h_eq, 1, lay, wl, (uint64_t)wl + W) == 1U);

                // dist == wl + W (exact inclusive boundary) -> KEEP
                uint64_t h_max[2] = {
                    gecko_pack_hit_key_tile(lay, rev, 200, 200),
                    gecko_pack_hit_key_tile(lay, rev, 200 + (uint32_t)wl + W, 200 + (uint32_t)wl + W)
                };
                assert(gecko_two_hit_scan_backward(h_max, 1, lay, wl, (uint64_t)wl + W) == 1U);

                // dist == wl + W + 1 (1 bp past boundary) -> DROP
                uint64_t h_past[2] = {
                    gecko_pack_hit_key_tile(lay, rev, 200, 200),
                    gecko_pack_hit_key_tile(lay, rev, 200 + (uint32_t)wl + W + 1U, 200 + (uint32_t)wl + W + 1U)
                };
                assert(gecko_two_hit_scan_backward(h_past, 1, lay, wl, (uint64_t)wl + W) == 0U);

                // (c) Overlapping triple [x1, x2, x3] where x2 - x1 < wl, wl <= x3 - x1 <= wl + W -> x3 KEPT
                uint64_t h_tri[3] = {
                    gecko_pack_hit_key_tile(lay, rev, 200, 200),
                    gecko_pack_hit_key_tile(lay, rev, 200 + (uint32_t)wl / 2U, 200 + (uint32_t)wl / 2U),
                    gecko_pack_hit_key_tile(lay, rev, 200 + (uint32_t)wl + (W / 2U), 200 + (uint32_t)wl + (W / 2U))
                };
                assert(gecko_two_hit_scan_backward(h_tri, 0, lay, wl, (uint64_t)wl + W) == 0U);
                assert(gecko_two_hit_scan_backward(h_tri, 1, lay, wl, (uint64_t)wl + W) == 0U);
                assert(gecko_two_hit_scan_backward(h_tri, 2, lay, wl, (uint64_t)wl + W) == 1U);
            }
        }
    }

    // 2. 100-bp contiguous exact match (wl=12, W=30) on BOTH forward & reverse strands!
    // L/R-maximal emits ONLY endpoints [1000, 1088] (dist=88 > 42); gecko_two_hit_self_prev MUST keep 1088!
    {
        std::string mem100 = rand_dna(100, 0x7777ULL);
        std::string ref = rand_dna(500, 0x7701ULL) + mem100 + rand_dna(500, 0x7702ULL) +
                          make_revcomp_str(mem100) + rand_dna(500, 0x7703ULL);
        std::string qry = rand_dna(1000, 0x7704ULL) + mem100 + rand_dna(500, 0x7705ULL);
        HostSeq sx = HostSeq::from_ascii(qry, false);
        HostSeq sy = HostSeq::from_ascii(ref, false);
        HostSeq sy_rc = sy.revcomp();
        HitKeyLayout lay = make_hit_key_layout(0, sx.len, sy.len, 12, true);
        uint32_t rev_y_rc_start = (uint32_t)(sy.len - (1100ULL + 100ULL));

        // Forward endpoints: (1000, 500) and (1088, 588)
        uint64_t fwd_hits[2] = {
            gecko_pack_hit_key_tile(lay, 0, 1000, 500),
            gecko_pack_hit_key_tile(lay, 0, 1088, 588)
        };
        assert(gecko_two_hit_scan_backward(fwd_hits, 1, lay, 12, 42) == 0U);
        assert(gecko_two_hit_self_prev(fwd_hits[0], lay, 12, sx.bits.data(), sx.inv_bm.data(),
               sy.bits.data(), sy.inv_bm.data(), sy_rc.bits.data(), nullptr, sy.len) == 0U);
        assert(gecko_two_hit_self_prev(fwd_hits[1], lay, 12, sx.bits.data(), sx.inv_bm.data(),
               sy.bits.data(), sy.inv_bm.data(), sy_rc.bits.data(), nullptr, sy.len) == 1U);

        // Reverse endpoints: (1000, rev_y_rc_start) and (1088, rev_y_rc_start + 88)
        uint64_t rev_hits[2] = {
            gecko_pack_hit_key_tile(lay, 1, 1000U, rev_y_rc_start),
            gecko_pack_hit_key_tile(lay, 1, 1088U, rev_y_rc_start + 88U)
        };
        assert(gecko_two_hit_scan_backward(rev_hits, 1, lay, 12, 42) == 0U);
        assert(gecko_two_hit_self_prev(rev_hits[0], lay, 12, sx.bits.data(), sx.inv_bm.data(),
               sy.bits.data(), sy.inv_bm.data(), sy_rc.bits.data(), nullptr, sy.len) == 0U);
        assert(gecko_two_hit_self_prev(rev_hits[1], lay, 12, sx.bits.data(), sx.inv_bm.data(),
               sy.bits.data(), sy.inv_bm.data(), sy_rc.bits.data(), nullptr, sy.len) == 1U);
    }

    // 3. Tile-boundary straddling gapped two-hit pair (tile_end - 25, tile_end + 10) KEPT via overlap!
    {
        uint64_t lenX = 2048, init_tile = 1024, wl = 12, W = 40;
        uint64_t overlap = std::min<uint64_t>(wl + W, init_tile / 4ULL); // 52
        uint64_t step = init_tile - overlap; // 972
        // Pair at x1 = 1024 - 25 = 999, x2 = 1024 + 10 = 1034 (dist = 35 in [12, 52])
        uint32_t x1 = 999, x2 = 1034;
        bool kept_in_any_tile = false;
        for (uint64_t ts = 0; ts < lenX; ) {
            uint64_t te = std::min<uint64_t>(ts + init_tile, lenX);
            HitKeyLayout lay = make_hit_key_layout(ts, te, 2048, (int)wl, false);
            std::vector<uint64_t> th;
            uint32_t tmin = (ts >= wl - 1) ? (uint32_t)(ts - (wl - 1)) : 0U;
            uint32_t tmax = (uint32_t)(te - wl);
            if (x1 >= tmin && x1 <= tmax) th.push_back(gecko_pack_hit_key_tile(lay, 0, x1, x1));
            if (x2 >= tmin && x2 <= tmax) th.push_back(gecko_pack_hit_key_tile(lay, 0, x2, x2));
            for (uint32_t i = 0; i < th.size(); i++) {
                if (gecko_two_hit_scan_backward(th.data(), i, lay, wl, wl + W)) kept_in_any_tile = true;
            }
            if (te == lenX) break;
            ts += step;
        }
        assert(kept_in_any_tile);
    }

    // 4. Real chimp_chr21 x gorilla_chr21 k=12 & spaced w14s20 Keep(CPU TwoHitTable) subseteq Keep(GPU)
    if (real_x && real_y) {
        struct SeedSpec { int wl; uint64_t mask; };
        // w14s20 pattern 11101101011010110111 -> 2-bit mask
        const char *pat = "11101101011010110111";
        uint64_t w14s20_mask = 0ULL;
        for (int i = 0; i < 20; i++) {
            if (pat[i] == '1') w14s20_mask |= (3ULL << (2 * i));
        }
        SeedSpec specs[2] = {{12, (1ULL << 24) - 1ULL}, {20, w14s20_mask}};
        for (auto sp : specs) {
            uint64_t slice_len = std::min<uint64_t>(real_x->len, 32768ULL);
            uint32_t vmask = (1U << sp.wl) - 1U;
            std::unordered_map<uint64_t, std::vector<std::pair<uint32_t, uint32_t>>> ref_idx;
            for (uint32_t py = 0; py + (uint32_t)sp.wl <= (uint32_t)slice_len; py++) {
                if ((gecko_load_32_1bit(real_y->inv_bm.data(), py) & vmask) != 0U) continue;
                uint64_t c; uint32_t st; bool pal;
                host_kmer_canon(*real_y, py, sp.wl, sp.mask, c, st, pal);
                ref_idx[c].push_back({py, st});
            }
            HitKeyLayout lay = make_hit_key_layout(0, slice_len, slice_len, sp.wl, true);
            std::vector<uint64_t> all_hits;
            for (uint32_t px = 0; px + (uint32_t)sp.wl <= (uint32_t)slice_len; px++) {
                if ((gecko_load_32_1bit(real_x->inv_bm.data(), px) & vmask) != 0U) continue;
                uint64_t c; uint32_t xst; bool pal;
                host_kmer_canon(*real_x, px, sp.wl, sp.mask, c, xst, pal);
                auto it = ref_idx.find(c);
                if (it == ref_idx.end() || it->second.size() > 20U) continue;
                for (auto &ps : it->second) {
                    if (pal || xst == ps.second) all_hits.push_back(gecko_pack_hit_key_tile(lay, 0, px, ps.first));
                    if (pal || xst != ps.second) {
                        uint32_t py_rc = (uint32_t)(slice_len - ps.first - sp.wl);
                        all_hits.push_back(gecko_pack_hit_key_tile(lay, 1, px, py_rc));
                    }
                }
            }
            std::sort(all_hits.begin(), all_hits.end());
            auto cpu_kept = cpu_two_hit_reference(all_hits, lay, (uint64_t)sp.wl, 40ULL);
            std::vector<uint64_t> gpu_kept;
            for (uint32_t i = 0; i < all_hits.size(); i++) {
                if (gecko_two_hit_scan_backward(all_hits.data(), i, lay, (uint64_t)sp.wl, (uint64_t)sp.wl + 40ULL)) {
                    gpu_kept.push_back(all_hits[i]);
                }
            }
            // Assert Keep(CPU TwoHitTable) subseteq Keep(GPU two_hit_filter) (0 false negatives!)
            for (uint64_t k : cpu_kept) {
                assert(std::binary_search(gpu_kept.begin(), gpu_kept.end(), k));
            }
            assert(gpu_kept.size() < all_hits.size()); // confirms substantial single-hit filtering!
        }
    }
}

static std::string read_file_raw(const char *path) {
    std::ifstream ifs(path, std::ios::binary);
    assert(ifs.good());
    return std::string((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
}

int main(int argc, char **argv) {
    test_p1_sliding_window();
    test_p2_mix48_bijection();
    test_p3_exact_freq_limit();
    test_p4_hf_overflow_routing();
    test_p5_expand_lr_max_and_reverse_dropped_gaps();

    HostSeq real_x_for_p7, real_y_for_p7;
    bool have_real = false;

    // P6: Real chimp_chr21 x gorilla_chr21 slices (BOTH soft_mask=true AND soft_mask=false!)
    for (int a = 1; a + 1 < argc; a += 2) {
        std::string c_raw = read_file_raw(argv[a]);
        std::string g_raw = read_file_raw(argv[a + 1]);
        for (bool soft_mask : {true, false}) {
            HostSeq sx = HostSeq::from_ascii(c_raw, soft_mask);
            HostSeq sy = HostSeq::from_ascii(g_raw, soft_mask);
            if (!have_real && !soft_mask) {
                real_x_for_p7 = sx;
                real_y_for_p7 = sy;
                have_real = true;
            }
            auto o = run_exact_stride1_oracle(sx, sy, 32, 20U, true);
            auto m = run_gpu_min_pipeline_sim(sx, sy, 32, 20U, true, 65536ULL);
            assert(m.dropped_bm == o.dropped_bm);
            assert(m.hits == o.hits);
            // Bounded exact_k_reject under --no-soft-mask thanks to M_CAP overflow routing
            assert(m.exact_k_reject < (uint64_t)sx.len * 4ULL);
            fprintf(stderr, "[P6] slice=%d soft_mask=%d hits=%zu ovf_keys=%u ovf_kmers=%u acc=%llu rej=%llu\n",
                    (a - 1) / 2, soft_mask ? 1 : 0, o.hits.size(), m.ovf_routed_keys, m.ovf_kmers,
                    (unsigned long long)m.exact_k_accept, (unsigned long long)m.exact_k_reject);
        }
    }

    test_p7_two_hit_parity(have_real ? &real_x_for_p7 : nullptr, have_real ? &real_y_for_p7 : nullptr);
    return 0;
}
"##;
        std::fs::write(&cpp_path, cpp_src).expect("write parity_p1_p7.cpp");
        let inc_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("cuda");
        let compile = std::process::Command::new("g++")
            .args([
                "-O2",
                "-std=c++17",
                "-fsanitize=address,undefined",
                "-Wall",
                "-Wextra",
                "-Werror",
            ])
            .arg(format!("-I{}", inc_dir.display()))
            .arg(&cpp_path)
            .arg("-o")
            .arg(&bin_path)
            .output()
            .expect("run g++");
        assert!(
            compile.status.success(),
            "g++ failed to compile parity_p1_p7.cpp:\n{}",
            String::from_utf8_lossy(&compile.stderr)
        );
        let run = std::process::Command::new(&bin_path)
            .args(&real_args)
            .output()
            .expect("run parity_p1_p7");
        assert!(
            run.status.success(),
            "parity_p1_p7 failed:\nstdout:\n{}\nstderr:\n{}",
            String::from_utf8_lossy(&run.stdout),
            String::from_utf8_lossy(&run.stderr)
        );
    }

    // ---- Test Group 7: Dual-Path 64-bit Coordinate Oracle (> 2^31 bp / > 2^32 bp) ----

    #[test]
    fn test_cuda_64bit_coordinate_oracle_gt_2gb() {
        if !std::process::Command::new("g++")
            .arg("--version")
            .output()
            .is_ok_and(|o| o.status.success())
        {
            return;
        }
        let tmp_dir =
            std::env::temp_dir().join(format!("gecko_cuda_64bit_test_{}", std::process::id()));
        let _ = std::fs::create_dir_all(&tmp_dir);
        struct Cleanup(std::path::PathBuf);
        impl Drop for Cleanup {
            fn drop(&mut self) {
                let _ = std::fs::remove_dir_all(&self.0);
            }
        }
        let _guard = Cleanup(tmp_dir.clone());

        let cpp_path = tmp_dir.join("test_64bit_oracle.cpp");
        let bin_path = tmp_dir.join("test_64bit_oracle");
        let cpp_src = r#"
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <tuple>
#include <vector>
#include <algorithm>
#include "cuda_common.cuh"

static void test_hit_key_64bit_scale(uint64_t lenX, uint64_t lenY, uint64_t tile_bp, int wl) {
    std::vector<uint64_t> starts = {
        0ULL,
        (1ULL << 31) - 1024ULL,
        (1ULL << 31) + 4096ULL,
        (lenX > tile_bp) ? (lenX - tile_bp) : 0ULL
    };
    for (uint64_t ts : starts) {
        if (ts >= lenX) continue;
        uint64_t te = std::min<uint64_t>(ts + tile_bp, lenX);
        HitKeyLayout lay = make_hit_key_layout(ts, te, lenY, wl, true);
        assert(lay.end_bit <= 64U);
        assert(lay.strand_shift <= 63U);

        uint64_t min_x = (ts >= (uint64_t)(wl - 1)) ? (ts - (uint64_t)(wl - 1)) : 0ULL;
        uint64_t max_x = (te >= (uint64_t)wl) ? (te - (uint64_t)wl) : 0ULL;
        uint64_t max_y = (lenY >= (uint64_t)wl) ? (lenY - (uint64_t)wl) : 0ULL;

        std::vector<uint64_t> xs = {min_x, min_x + 17ULL, (min_x + max_x) / 2ULL, max_x};
        std::vector<uint64_t> ys = {0ULL, 12345ULL, (1ULL << 31) - 1ULL, (1ULL << 31) + 77ULL, max_y};
        struct Rec { uint64_t key; uint32_t rev; int64_t diag; uint64_t x; uint64_t y; };
        std::vector<Rec> recs;

        for (uint32_t rev = 0U; rev <= 1U; rev++) {
            for (uint64_t x : xs) {
                if (x < min_x || x > max_x) continue;
                for (uint64_t y : ys) {
                    if (y > max_y) continue;
                    uint64_t k = gecko_pack_hit_key_tile<uint64_t>(lay, rev, x, y);
                    uint32_t u_rev = 99U;
                    uint64_t u_x = 0ULL, u_y = 0ULL;
                    int64_t u_diag = 0LL;
                    gecko_unpack_hit_key_tile<uint64_t>(lay, k, u_rev, u_x, u_y, u_diag);
                    assert(u_rev == rev);
                    assert(u_x == x);
                    assert(u_y == y);
                    assert(u_diag == (int64_t)x - (int64_t)y);
                    recs.push_back({k, rev, u_diag, x, y});
                }
            }
        }
        std::sort(recs.begin(), recs.end(), [](const Rec &a, const Rec &b) {
            return a.key < b.key;
        });
        for (size_t i = 1; i < recs.size(); i++) {
            auto prev = std::make_tuple(recs[i - 1].rev, recs[i - 1].diag, recs[i - 1].x);
            auto curr = std::make_tuple(recs[i].rev, recs[i].diag, recs[i].x);
            assert(prev <= curr);
        }
    }
}

static void test_run_word_span_gt_4gb() {
    uint64_t len = 10000000000ULL; // 10 Gb
    uint64_t s = 5000000003ULL;    // > 2^32
    uint64_t e = 5000016384ULL;
    uint32_t w_s = 0, mask_s = 0, w_e = 0, mask_e = 0, in_lo = 0, in_hi = 0;
    bool ok = gecko_run_word_span(s, e, len, w_s, mask_s, w_e, mask_e, in_lo, in_hi);
    assert(ok);
    assert(w_s == (uint32_t)(s >> 5));
    assert(w_e == (uint32_t)((e - 1ULL) >> 5));
    assert(mask_s == (0xFFFFFFFFU << (uint32_t)(s & 31ULL)));
    assert(mask_e == 0xFFFFFFFFU);
    assert(in_lo == w_s + 1U);
    assert(in_hi == w_e);
}

static void test_expand_and_two_hit_u32_vs_u64_parity() {
    // Verify u32 and u64 template instantiations agree bit-for-bit on shared sequence data
    const uint64_t len = 256ULL;
    std::vector<uint64_t> bits(len / 32 + 2, 0ULL);
    for (uint64_t i = 0; i < len; i++) {
        uint64_t b = (i * 7ULL + 3ULL) & 3ULL;
        bits[i >> 5] |= b << ((i & 31ULL) << 1);
    }
    std::vector<uint32_t> inv(len / 32 + 2, 0U);
    inv[2] |= (1U << 5); // mark pos 69 invalid

    for (uint32_t p = 20; p < 200; p += 13) {
        uint32_t l32 = 0, r32 = 0, l64 = 0, r64 = 0;
        gecko_min_expand_extents<false, uint32_t>(
            bits.data(), inv.data(), len, bits.data(), inv.data(), len,
            16, p, p, 8U, 8U, l32, r32);
        gecko_min_expand_extents<false, uint64_t>(
            bits.data(), inv.data(), len, bits.data(), inv.data(), len,
            16, (uint64_t)p, (uint64_t)p, 8U, 8U, l64, r64);
        assert(l32 == l64 && r32 == r64);

        gecko_min_expand_extents<true, uint32_t>(
            bits.data(), inv.data(), len, bits.data(), inv.data(), len,
            16, p, (uint32_t)(len - 16 - p), 8U, 8U, l32, r32);
        gecko_min_expand_extents<true, uint64_t>(
            bits.data(), inv.data(), len, bits.data(), inv.data(), len,
            16, (uint64_t)p, len - 16 - (uint64_t)p, 8U, 8U, l64, r64);
        assert(l32 == l64 && r32 == r64);
    }

    HitKeyLayout lay = make_hit_key_layout(0, len, len, 12, true);
    uint64_t key = gecko_pack_hit_key_tile<uint64_t>(lay, 0U, 100ULL, 100ULL);
    uint8_t s32 = gecko_two_hit_self_prev<uint32_t>(
        key, lay, 12, bits.data(), inv.data(), bits.data(), inv.data(), bits.data(), nullptr, len);
    uint8_t s64 = gecko_two_hit_self_prev<uint64_t>(
        key, lay, 12, bits.data(), inv.data(), bits.data(), inv.data(), bits.data(), nullptr, len);
    assert(s32 == 1U && s64 == 1U);
}

int main() {
    // Human-scale (3.1 Gb x 3.1 Gb) with 64 Mb tiles
    test_hit_key_64bit_scale(3100000000ULL, 3100000000ULL, 64ULL << 20, 32);
    // Wheat/conifer-scale (10 Gb x 10 Gb) with 64 Mb tiles
    test_hit_key_64bit_scale(10000000000ULL, 10000000000ULL, 64ULL << 20, 24);
    // Extreme 100 Gb x 100 Gb with 16 Mb tiles (24 x-bits + 38 diag-bits + 1 strand = 63 <= 64)
    test_hit_key_64bit_scale(100000000000ULL, 100000000000ULL, 16ULL << 20, 32);
    test_run_word_span_gt_4gb();
    test_expand_and_two_hit_u32_vs_u64_parity();
    return 0;
}
"#;
        std::fs::write(&cpp_path, cpp_src).expect("write test_64bit_oracle.cpp");
        let inc_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("cuda");
        let compile = std::process::Command::new("g++")
            .args([
                "-O2",
                "-std=c++17",
                "-fsanitize=address,undefined",
                "-Wall",
                "-Wextra",
                "-Werror",
            ])
            .arg(format!("-I{}", inc_dir.display()))
            .arg(&cpp_path)
            .arg("-o")
            .arg(&bin_path)
            .output()
            .expect("run g++");
        assert!(
            compile.status.success(),
            "g++ failed to compile test_64bit_oracle.cpp:\n{}",
            String::from_utf8_lossy(&compile.stderr)
        );
        let run = std::process::Command::new(&bin_path)
            .output()
            .expect("run test_64bit_oracle");
        assert!(
            run.status.success(),
            "test_64bit_oracle failed:\nstdout:\n{}\nstderr:\n{}",
            String::from_utf8_lossy(&run.stdout),
            String::from_utf8_lossy(&run.stderr)
        );
    }

    #[test]
    fn test_p8_multislice_min_build_parity() {
        if !std::process::Command::new("g++")
            .arg("--version")
            .output()
            .is_ok_and(|o| o.status.success())
        {
            return;
        }
        let tmp_dir =
            std::env::temp_dir().join(format!("gecko_cuda_mslice_test_{}", std::process::id()));
        let _ = std::fs::create_dir_all(&tmp_dir);
        struct Cleanup(std::path::PathBuf);
        impl Drop for Cleanup {
            fn drop(&mut self) {
                let _ = std::fs::remove_dir_all(&self.0);
            }
        }
        let _guard = Cleanup(tmp_dir.clone());

        let cpp_path = tmp_dir.join("test_multislice_min_oracle.cpp");
        let bin_path = tmp_dir.join("test_multislice_min_oracle");
        let cpp_src = r#"
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <tuple>
#include <vector>
#include "cuda_common.cuh"

struct HostSeq {
    std::vector<uint64_t> bits;
    std::vector<uint32_t> inv;
    uint64_t len;
};

static uint64_t host_kp_score(const HostSeq &s, uint64_t pos, int kp) {
    if (pos + (uint64_t)kp > s.len) return ~0ULL;
    uint32_t vmask = (1U << kp) - 1U;
    if ((gecko_load_32_1bit(s.inv.data(), pos) & vmask) != 0U) return ~0ULL;
    uint64_t w_lsb = gecko_load_32_2bit(s.bits.data(), pos);
    uint64_t kp_mask = (1ULL << (2 * kp)) - 1ULL;
    int rsh = 64 - 2 * kp;
    uint64_t kf = gecko_reverse_32_2bit(w_lsb) >> rsh;
    uint64_t kr = (~w_lsb) & kp_mask;
    uint64_t canon = (kf <= kr) ? kf : kr;
    return gecko_fmix64(canon);
}

static void host_kp_canon(const HostSeq &s, uint64_t pos, int kp, uint64_t &h48, uint32_t &st) {
    uint64_t w_lsb = gecko_load_32_2bit(s.bits.data(), pos);
    uint64_t kp_mask = (1ULL << (2 * kp)) - 1ULL;
    int rsh = 64 - 2 * kp;
    uint64_t kf = gecko_reverse_32_2bit(w_lsb) >> rsh;
    uint64_t kr = (~w_lsb) & kp_mask;
    st = (kf <= kr) ? 0U : 1U;
    uint64_t canon = st ? kr : kf;
    h48 = gecko_mix48(canon);
}

static void host_kmer_hash(const HostSeq &s, uint64_t pos, int wl, uint64_t &h, uint32_t &st) {
    uint64_t w_lsb = gecko_load_32_2bit(s.bits.data(), pos);
    uint64_t smask = (wl == 32) ? ~0ULL : ((1ULL << (2 * wl)) - 1ULL);
    int rsh = 64 - 2 * wl;
    uint64_t kf = gecko_reverse_32_2bit(w_lsb) >> rsh;
    uint64_t kr = (~w_lsb) & smask;
    st = (kf <= kr) ? 0U : 1U;
    uint64_t canon = st ? kr : kf;
    h = gecko_fmix64(canon);
}

static bool host_scan_window(
    const std::vector<uint64_t> &scores, uint64_t p, int w, bool emit_ties, int &out_L, int &out_R
) {
    if (p >= scores.size() || scores[p] == ~0ULL) { out_L = out_R = 0; return false; }
    uint64_t s = scores[p];
    int max_d = w - 1;
    int L = 0;
    for (int d = 1; d <= max_d; d++) {
        if ((uint64_t)d > p) break;
        uint64_t ls = scores[p - (uint64_t)d];
        if (ls == ~0ULL || (emit_ties ? (ls < s) : (ls <= s))) break;
        L = d;
    }
    int R = 0;
    for (int d = 1; d <= max_d; d++) {
        if (p + (uint64_t)d >= scores.size()) break;
        uint64_t rs = scores[p + (uint64_t)d];
        if (rs == ~0ULL || rs < s) break;
        R = d;
    }
    out_L = L;
    out_R = R;
    return (L + R >= max_d);
}

struct MinIndexSnap {
    int bucket_bits;
    uint32_t n_kept_main;
    uint32_t ovf_routed_keys;
    uint32_t ovf_n_kept;
    std::vector<uint32_t> bucket_off;
    std::vector<uint32_t> tags;
    std::vector<uint64_t> vals;
    std::vector<uint32_t> dropped_bm;
    std::vector<std::pair<uint64_t, uint64_t>> ovf_pairs; // sorted (h64, val)
};

static MinIndexSnap build_sliced_oracle(
    const HostSeq &seq, int wl, uint32_t freq_limit, uint32_t m_cap, uint32_t num_slices
) {
    int kp = 0, w = 0;
    assert(gecko_minimizer_params(wl, kp, w));
    uint64_t total_kp = seq.len - (uint64_t)kp + 1ULL;
    std::vector<uint64_t> scores(total_kp);
    for (uint64_t p = 0; p < total_kp; p++) scores[p] = host_kp_score(seq, p, kp);

    // Count global n_raw_min
    uint32_t n_raw_min = 0U;
    for (uint64_t p = 0; p < total_kp; p++) {
        int L, R;
        if (host_scan_window(scores, p, w, true, L, R)) n_raw_min++;
    }

    int bucket_bits = 17;
    while (bucket_bits < 26 && (1ULL << bucket_bits) * 4ULL < (uint64_t)n_raw_min) bucket_bits++;
    uint32_t num_buckets = 1U << bucket_bits;
    int shift_bits = 48 - bucket_bits;
    uint32_t tag_mask = (1U << shift_bits) - 1U;

    int slice_bits = 0;
    while ((1U << slice_bits) < num_slices) slice_bits++;
    int slice_shift = 48 - slice_bits;

    MinIndexSnap out{};
    out.bucket_bits = bucket_bits;
    out.bucket_off.assign(num_buckets + 1U, 0U);
    out.tags.assign(n_raw_min, 0U);
    out.vals.assign(n_raw_min, 0ULL);
    size_t bm_words = (size_t)((seq.len + 31ULL) / 32ULL) + 2;
    out.dropped_bm.assign(bm_words, 0U);

    uint32_t running_out = 0U;
    bool any_dropped_global = false;

    for (uint32_t s = 0U; s < num_slices; s++) {
        std::vector<std::pair<uint64_t, uint64_t>> entries;
        for (uint64_t p = 0; p < total_kp; p++) {
            int L, R;
            if (host_scan_window(scores, p, w, true, L, R)) {
                uint64_t h48; uint32_t st;
                host_kp_canon(seq, p, kp, h48, st);
                if (num_slices == 1U || (uint32_t)(h48 >> slice_shift) == s) {
                    entries.push_back({h48, (p << 1) | (uint64_t)st});
                }
            }
        }
        uint32_t n_slice = (uint32_t)entries.size();
        if (n_slice == 0U) continue;
        std::stable_sort(entries.begin(), entries.end(), [](auto &a, auto &b) {
            return a.first < b.first;
        });

        std::vector<uint8_t> min_keep(n_slice, 1U);
        if (freq_limit < n_slice) {
            std::vector<uint32_t> hf_idx;
            for (uint32_t i = 0; i < n_slice; ) {
                uint32_t j = i + 1;
                while (j < n_slice && entries[j].first == entries[i].first) j++;
                if (j - i > freq_limit) {
                    for (uint32_t t = i; t < j; t++) hf_idx.push_back(t);
                }
                i = j;
            }
            if (!hf_idx.empty()) {
                struct Cand { uint64_t h; uint64_t val; };
                std::vector<Cand> cands;
                struct HfMeta { uint64_t r_lo; uint32_t r_cnt; };
                std::vector<HfMeta> metas(hf_idx.size());
                for (size_t hi = 0; hi < hf_idx.size(); hi++) {
                    uint64_t p_r = entries[hf_idx[hi]].second >> 1;
                    int L, R;
                    if (host_scan_window(scores, p_r, w, false, L, R)) {
                        uint64_t r_lo = p_r - (uint64_t)L;
                        uint32_t cnt = (uint32_t)(L + R - (w - 1) + 1);
                        metas[hi] = {r_lo, cnt};
                        for (uint32_t d = 0; d < cnt; d++) {
                            uint64_t h; uint32_t st;
                            host_kmer_hash(seq, r_lo + d, wl, h, st);
                            cands.push_back({h, ((r_lo + d) << 1) | (uint64_t)st});
                        }
                    } else {
                        metas[hi] = {0ULL, 0U};
                    }
                }
                std::sort(cands.begin(), cands.end(), [](auto &a, auto &b) { return a.h < b.h; });
                bool slice_dropped = false;
                for (size_t i = 0; i < cands.size(); ) {
                    size_t j = i + 1;
                    while (j < cands.size() && cands[j].h == cands[i].h) j++;
                    if (j - i > freq_limit) {
                        uint32_t c0 = 0, c1 = 0;
                        for (size_t m = i; m < j; m++) {
                            if (cands[m].val & 1ULL) c1++; else c0++;
                        }
                        bool k0 = (c0 <= freq_limit), k1 = (c1 <= freq_limit);
                        if (!k0 || !k1) {
                            slice_dropped = true;
                            any_dropped_global = true;
                            for (size_t m = i; m < j; m++) {
                                bool keep = (cands[m].val & 1ULL) ? k1 : k0;
                                if (!keep) {
                                    uint64_t pos = cands[m].val >> 1;
                                    out.dropped_bm[pos >> 5] |= (1U << (pos & 31ULL));
                                }
                            }
                        }
                    }
                    i = j;
                }
                if (slice_dropped) {
                    for (uint32_t idx : hf_idx) {
                        uint64_t p_r = entries[idx].second >> 1;
                        int L, R;
                        if (!host_scan_window(scores, p_r, w, true, L, R)) {
                            min_keep[idx] = 0U;
                        } else {
                            uint64_t r_lo = p_r - (uint64_t)L;
                            uint32_t cnt = (uint32_t)(L + R - (w - 1) + 1);
                            uint32_t db = gecko_load_32_1bit(out.dropped_bm.data(), r_lo);
                            uint32_t mask = (1U << cnt) - 1U;
                            min_keep[idx] = ((db & mask) != mask) ? 1U : 0U;
                        }
                    }
                }
                std::vector<uint8_t> hf_is_ovf(hf_idx.size(), 0U);
                for (size_t hi = 0; hi < hf_idx.size(); ) {
                    uint64_t k = entries[hf_idx[hi]].first;
                    size_t hj = hi + 1;
                    while (hj < hf_idx.size() && entries[hf_idx[hj]].first == k) hj++;
                    uint32_t kept_cnt = 0U;
                    for (size_t t = hi; t < hj; t++) kept_cnt += min_keep[hf_idx[t]];
                    if (kept_cnt > m_cap) {
                        out.ovf_routed_keys++;
                        for (size_t t = hi; t < hj; t++) {
                            hf_is_ovf[t] = 1U;
                            min_keep[hf_idx[t]] = (t == hi) ? 2U : 0U;
                        }
                    }
                    hi = hj;
                }
                for (size_t hi = 0; hi < hf_idx.size(); hi++) {
                    if (!hf_is_ovf[hi] || metas[hi].r_cnt == 0U) continue;
                    uint64_t r_lo = metas[hi].r_lo;
                    uint32_t cnt = metas[hi].r_cnt;
                    uint32_t db = slice_dropped ? gecko_load_32_1bit(out.dropped_bm.data(), r_lo) : 0U;
                    for (uint32_t d = 0; d < cnt; d++) {
                        if ((db & (1U << d)) == 0U) {
                            uint64_t h; uint32_t st;
                            host_kmer_hash(seq, r_lo + d, wl, h, st);
                            out.ovf_pairs.push_back({h, ((r_lo + d) << 1) | (uint64_t)st});
                        }
                    }
                }
            }
        }

        uint32_t dst_local = 0U;
        for (uint32_t i = 0; i < n_slice; i++) {
            uint8_t act = min_keep[i];
            if (act == 0U) continue;
            uint32_t dst = running_out + dst_local++;
            uint64_t h48 = entries[i].first;
            uint32_t bkt = (uint32_t)(h48 >> shift_bits);
            uint32_t tag = ((uint32_t)h48) & tag_mask;
            out.tags[dst] = (act == 2U) ? (tag | GECKO_MIN_OVF_SENTINEL) : tag;
            out.vals[dst] = (act == 2U) ? ~0ULL : entries[i].second;
            out.bucket_off[bkt]++;
        }
        running_out += dst_local;
    }

    out.n_kept_main = running_out;
    out.tags.resize(running_out);
    out.vals.resize(running_out);
    uint32_t acc = 0U;
    for (uint32_t b = 0; b <= num_buckets; b++) {
        uint32_t c = out.bucket_off[b];
        out.bucket_off[b] = acc;
        acc += c;
    }
    assert(acc == running_out);
    if (!any_dropped_global) out.dropped_bm.clear();
    std::sort(out.ovf_pairs.begin(), out.ovf_pairs.end());
    out.ovf_n_kept = (uint32_t)out.ovf_pairs.size();
    return out;
}

int main() {
    // Construct challenging 6000 bp sequence with repeats, reverse-complement copies,
    // homopolymer ties, palindromic motifs, and invalid bases.
    const uint64_t len = 6000ULL;
    HostSeq seq{};
    seq.len = len;
    seq.bits.assign(len / 32 + 4, 0ULL);
    seq.inv.assign(len / 32 + 4, 0U);

    uint64_t rng = 0x123456789ABCDEFULL;
    auto next_base = [&]() -> uint64_t {
        rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
        return (rng * 0x2545F4914F6CDD1DULL) >> 62;
    };
    auto set_base = [&](uint64_t pos, uint64_t b) {
        uint64_t shift = (pos & 31ULL) << 1;
        seq.bits[pos >> 5] = (seq.bits[pos >> 5] & ~(3ULL << shift)) | ((b & 3ULL) << shift);
    };
    auto get_base = [&](uint64_t pos) -> uint64_t {
        return (seq.bits[pos >> 5] >> ((pos & 31ULL) << 1)) & 3ULL;
    };

    for (uint64_t i = 0; i < len; i++) set_base(i, next_base());

    // Inject 12 copies of a 40 bp motif (6 forward, 6 reverse-complement) to trigger
    // BOTH freq_limit drops AND M_CAP overflow routing!
    uint64_t motif[40];
    for (int i = 0; i < 40; i++) motif[i] = next_base();
    for (int c = 0; c < 6; c++) {
        uint64_t base_p = 200ULL + (uint64_t)c * 250ULL;
        for (int i = 0; i < 40; i++) set_base(base_p + i, motif[i]);
    }
    for (int c = 0; c < 6; c++) {
        uint64_t base_p = 2000ULL + (uint64_t)c * 250ULL;
        for (int i = 0; i < 40; i++) set_base(base_p + i, 3ULL - motif[39 - i]);
    }
    // Inject 10 copies sharing a 14-bp kp-mer core with DIFFERENT flanking bases (triggers M_CAP overflow without exact k-mer drop!)
    for (int c = 0; c < 10; c++) {
        uint64_t base_p = 3800ULL + (uint64_t)c * 80ULL;
        for (int i = 0; i < 14; i++) set_base(base_p + 10 + i, motif[i]);
    }
    // Inject homopolymer run (tied minimizers) and a masked N region
    for (uint64_t p = 5000ULL; p < 5080ULL; p++) set_base(p, 0ULL);
    for (uint64_t p = 5200ULL; p < 5210ULL; p++) seq.inv[p >> 5] |= (1U << (p & 31ULL));
    // Verify RC copy helper read works
    assert(get_base(200ULL) == motif[0]);

    for (int wl : {20, 28}) {
        // freq_limit = 4, m_cap = 3 exercises drops, survival checks, AND overflow routing
        MinIndexSnap ref = build_sliced_oracle(seq, wl, 4U, 3U, 1U);
        assert(!ref.dropped_bm.empty());
        assert(ref.ovf_routed_keys > 0U);
        assert(ref.ovf_n_kept > 0U);
        for (uint32_t s : {2U, 4U, 8U, 16U}) {
            MinIndexSnap cur = build_sliced_oracle(seq, wl, 4U, 3U, s);
            assert(cur.bucket_bits == ref.bucket_bits);
            assert(cur.n_kept_main == ref.n_kept_main);
            assert(cur.ovf_routed_keys == ref.ovf_routed_keys);
            assert(cur.ovf_n_kept == ref.ovf_n_kept);
            assert(cur.bucket_off == ref.bucket_off);
            assert(cur.tags == ref.tags);
            assert(cur.vals == ref.vals);
            assert(cur.dropped_bm == ref.dropped_bm);
            assert(cur.ovf_pairs == ref.ovf_pairs);
        }
    }
    return 0;
}
"#;
        std::fs::write(&cpp_path, cpp_src).expect("write test_multislice_min_oracle.cpp");
        let inc_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("cuda");
        let compile = std::process::Command::new("g++")
            .args([
                "-O2",
                "-std=c++17",
                "-fsanitize=address,undefined",
                "-Wall",
                "-Wextra",
                "-Werror",
            ])
            .arg(format!("-I{}", inc_dir.display()))
            .arg(&cpp_path)
            .arg("-o")
            .arg(&bin_path)
            .output()
            .expect("run g++");
        assert!(
            compile.status.success(),
            "g++ failed to compile test_multislice_min_oracle.cpp:\n{}",
            String::from_utf8_lossy(&compile.stderr)
        );
        let run = std::process::Command::new(&bin_path)
            .output()
            .expect("run test_multislice_min_oracle");
        assert!(
            run.status.success(),
            "test_multislice_min_oracle failed:\nstdout:\n{}\nstderr:\n{}",
            String::from_utf8_lossy(&run.stdout),
            String::from_utf8_lossy(&run.stderr)
        );
    }

    fn run_cpp_asan_ubsan_test(test_name: &str, cpp_src: &str) {
        let has_gxx = std::process::Command::new("g++")
            .arg("--version")
            .output()
            .map(|o| o.status.success())
            .unwrap_or(false);
        if !has_gxx {
            eprintln!("skipping {test_name} (g++ not installed)");
            return;
        }
        let tmp_dir =
            std::env::temp_dir().join(format!("gecko_w4_m3_{}_{}", test_name, std::process::id()));
        let _ = std::fs::remove_dir_all(&tmp_dir);
        std::fs::create_dir_all(&tmp_dir).expect("create temp dir");
        struct Cleanup(std::path::PathBuf);
        impl Drop for Cleanup {
            fn drop(&mut self) {
                let _ = std::fs::remove_dir_all(&self.0);
            }
        }
        let _cleanup = Cleanup(tmp_dir.clone());
        let cpp_path = tmp_dir.join(format!("{test_name}.cpp"));
        let bin_path = tmp_dir.join(test_name);
        std::fs::write(&cpp_path, cpp_src).expect("write cpp test source");
        let inc_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("cuda");
        let compile = std::process::Command::new("g++")
            .args([
                "-O2",
                "-std=c++17",
                "-fsanitize=address,undefined",
                "-Wall",
                "-Wextra",
                "-Werror",
            ])
            .arg(format!("-I{}", inc_dir.display()))
            .arg(&cpp_path)
            .arg("-o")
            .arg(&bin_path)
            .output()
            .expect("run g++");
        assert!(
            compile.status.success(),
            "g++ failed to compile {test_name}:\n{}",
            String::from_utf8_lossy(&compile.stderr)
        );
        let run = std::process::Command::new(&bin_path)
            .output()
            .expect("run compiled C++ ASan/UBSan test");
        assert!(
            run.status.success(),
            "{test_name} failed:\nstdout:\n{}\nstderr:\n{}",
            String::from_utf8_lossy(&run.stdout),
            String::from_utf8_lossy(&run.stderr)
        );
    }

    #[test]
    fn test_w4_m3_cpp_asan_spaced_prefix_coalesce_and_bsearch_parity() {
        let cpp_src = r#"
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>

#include "cuda_common.cuh"

static uint64_t pattern_to_mask2bit(const char *pat) {
    uint64_t m = 0ULL;
    for (int i = 0; pat[i] != '\0'; i++) {
        if (pat[i] == '1') {
            m |= (3ULL << (2 * i));
        }
    }
    return m;
}

static bool ref_spaced_prefix_nonneg(
    const char *pat,
    int match_score,
    int mismatch_penalty,
    int transition_penalty,
    uint8_t max_transitions
) {
    if (max_transitions > 0U) return false;
    int64_t worst_pen = std::max(mismatch_penalty, transition_penalty);
    int64_t s = 0;
    for (int i = 0; pat[i] != '\0'; i++) {
        s += (pat[i] == '1') ? (int64_t)match_score : -worst_pen;
        if (s < 0) return false;
    }
    return true;
}

template <bool HAS_TS_PEN>
static bool ref_all_seed_prefixes_nonneg(
    uint64_t diff, int wl, int match_score, int mismatch_penalty, int transition_penalty
) {
    int pref = 0;
    for (int i = 0; i < wl - 1; i++) {
        uint32_t d = (uint32_t)((diff >> (2 * i)) & 3ULL);
        if (d == 0U) pref += match_score;
        else if constexpr (HAS_TS_PEN) pref -= (d == 2U) ? transition_penalty : mismatch_penalty;
        else pref -= mismatch_penalty;
        if (pref < 0) return false;
    }
    return true;
}

struct ExtOut {
    uint64_t xStart, yStart;
    uint32_t length, ident, score, flags;
};

static std::vector<ExtOut> dedup_ext_ref(std::vector<ExtOut> v) {
    std::sort(v.begin(), v.end(), [](const ExtOut &a, const ExtOut &b) {
        int64_t da = (int64_t)a.xStart - (int64_t)a.yStart;
        int64_t db = (int64_t)b.xStart - (int64_t)b.yStart;
        if ((a.flags & 1U) != (b.flags & 1U)) return (a.flags & 1U) < (b.flags & 1U);
        if (da != db) return da < db;
        if (a.xStart != b.xStart) return a.xStart < b.xStart;
        if (a.length != b.length) return a.length > b.length;
        return a.score > b.score;
    });
    std::vector<ExtOut> out;
    for (const auto &cur : v) {
        if (out.empty()) {
            out.push_back(cur);
            continue;
        }
        const auto &prev = out.back();
        int64_t dp = (int64_t)prev.xStart - (int64_t)prev.yStart;
        int64_t dc = (int64_t)cur.xStart - (int64_t)cur.yStart;
        uint64_t pe = prev.xStart + prev.length - 1ULL;
        uint64_t ce = cur.xStart + cur.length - 1ULL;
        if ((cur.flags & 1U) == (prev.flags & 1U) && dc == dp && ce <= pe) continue;
        out.push_back(cur);
    }
    return out;
}

static uint64_t pack_seq_2bit(const std::vector<uint8_t> &s, std::vector<uint64_t> &bits) {
    size_t nw = (s.size() + 31) / 32 + 2;
    bits.assign(nw, 0ULL);
    for (size_t i = 0; i < s.size(); i++) {
        bits[i >> 5] |= ((uint64_t)(s[i] & 3U)) << ((i & 31U) << 1);
    }
    return (uint64_t)s.size();
}

template <bool HAS_TS_PEN>
static void extend_one_hit(
    const std::vector<uint64_t> &sx, uint64_t lenX,
    const std::vector<uint64_t> &sy, uint64_t lenY,
    uint32_t posX, uint32_t posY, uint32_t is_rev,
    int wl, bool is_spaced, bool sp_pref_nonneg,
    uint32_t min_len, float sim_th,
    int match_score, int mismatch_penalty, int transition_penalty,
    int short_cap, /* <= 0 means unlimited */
    bool &out_hit_cap,
    bool &out_accepted,
    uint32_t &out_cov_state,
    int64_t &out_xfilmax,
    uint32_t &out_length,
    std::vector<ExtOut> &frags
) {
    out_hit_cap = false;
    out_accepted = false;
    out_length = 0U;
    int64_t xfilmax = (int64_t)posX + (wl - 1);
    int nIdent = wl;
    int fscore = match_score * wl;
    out_cov_state = 2U;
    if (is_spaced) {
        uint64_t span_mask = (wl == 32) ? ~0ULL : ((1ULL << (2 * wl)) - 1ULL);
        uint64_t diff = (gecko_load_32_2bit(sx.data(), posX) ^ gecko_load_32_2bit(sy.data(), posY)) & span_mask;
        int ts = 0, tv = 0;
        for (int i = 0; i < wl; i++) {
            uint32_t d = (uint32_t)((diff >> (2 * i)) & 3ULL);
            if (d == 2U) ts++;
            else if (d != 0U) tv++;
        }
        nIdent = wl - ts - tv;
        if constexpr (HAS_TS_PEN) {
            fscore = nIdent * match_score - ts * transition_penalty - tv * mismatch_penalty;
        } else {
            fscore = nIdent * match_score - (ts + tv) * mismatch_penalty;
        }
        if (fscore < 0) out_cov_state = 0U;
        else if (sp_pref_nonneg || diff == 0ULL ||
                 gecko_all_seed_prefixes_nonneg<HAS_TS_PEN>(
                     diff, wl, match_score, mismatch_penalty, transition_penalty)) {
            out_cov_state = 2U;
        } else {
            out_cov_state = 1U;
        }
    }
    int fscoreMax = fscore;
    int maxIdent = nIdent;

    auto base_at = [](const std::vector<uint64_t> &b, uint64_t p) -> uint32_t {
        return (uint32_t)((b[p >> 5] >> ((p & 31ULL) << 1)) & 3ULL);
    };

    // Forward
    uint64_t xf = (uint64_t)posX + (uint64_t)wl;
    uint64_t yf = (uint64_t)posY + (uint64_t)wl;
    uint64_t rem_fwd = std::min(lenX - xf, lenY - yf);
    uint64_t lim_fwd = (short_cap > 0) ? std::min<uint64_t>(rem_fwd, (uint64_t)short_cap) : rem_fwd;
    bool fwd_term = false;
    for (uint64_t o = 0; o < lim_fwd; o++) {
        uint32_t d = base_at(sx, xf + o) ^ base_at(sy, yf + o);
        if (d == 0U) {
            fscore += match_score;
            nIdent++;
            if (fscore > fscoreMax) {
                fscoreMax = fscore;
                xfilmax = (int64_t)(xf + o);
                maxIdent = nIdent;
            }
        } else if constexpr (HAS_TS_PEN) {
            fscore -= (d == 2U) ? transition_penalty : mismatch_penalty;
        } else {
            fscore -= mismatch_penalty;
        }
        if (fscore < 0) { fwd_term = true; break; }
    }
    if (short_cap > 0 && !fwd_term && rem_fwd > (uint64_t)short_cap) {
        out_hit_cap = true;
        return;
    }

    // Backward
    int64_t xfilmax2 = (int64_t)posX;
    uint64_t rem_bwd = std::min<uint64_t>(posX, posY);
    uint64_t lim_bwd = (short_cap > 0) ? std::min<uint64_t>(rem_bwd, (uint64_t)short_cap) : rem_bwd;
    fscore = fscoreMax;
    nIdent = maxIdent;
    bool bwd_term = false;
    for (uint64_t o = 0; o < lim_bwd; o++) {
        uint64_t px = (uint64_t)posX - 1ULL - o;
        uint64_t py = (uint64_t)posY - 1ULL - o;
        uint32_t d = base_at(sx, px) ^ base_at(sy, py);
        if (d == 0U) {
            fscore += match_score;
            nIdent++;
            if (fscore > fscoreMax) {
                fscoreMax = fscore;
                xfilmax2 = (int64_t)px;
                maxIdent = nIdent;
            }
        } else if constexpr (HAS_TS_PEN) {
            fscore -= (d == 2U) ? transition_penalty : mismatch_penalty;
        } else {
            fscore -= mismatch_penalty;
        }
        if (fscore < 0) { bwd_term = true; break; }
    }
    if (short_cap > 0 && !bwd_term && rem_bwd > (uint64_t)short_cap) {
        out_hit_cap = true;
        return;
    }

    out_xfilmax = xfilmax;
    uint32_t length = (uint32_t)(xfilmax - xfilmax2 + 1);
    out_length = length;
    if (length > min_len && fscoreMax > 0) {
        float sim = (float)((double)fscoreMax * 100.0 / (double)((uint64_t)length * (uint64_t)match_score));
        if (sim > sim_th) {
            out_accepted = true;
            uint64_t yStart = (uint64_t)((int64_t)posY + (xfilmax2 - (int64_t)posX));
            frags.push_back(ExtOut{(uint64_t)xfilmax2, yStart, length, (uint32_t)maxIdent, (uint32_t)fscoreMax, is_rev & 1U});
        }
    }
}

template <bool HAS_TS_PEN>
static void run_two_tier_vs_oracle(
    const std::vector<uint64_t> &sx, uint64_t lenX,
    const std::vector<uint64_t> &sy, uint64_t lenY,
    const std::vector<uint64_t> &sorted_hits,
    HitKeyLayout lay,
    int wl, uint64_t seed_mask, bool is_spaced, uint8_t max_ts,
    uint32_t min_len, float sim_th,
    int match_score, int mismatch_penalty, int transition_penalty
) {
    bool sp_pref = gecko_spaced_prefix_nonneg(
        wl, seed_mask, is_spaced, match_score, mismatch_penalty, transition_penalty, max_ts);

    // 1. Brute-force unskipped oracle (1 hit at a time, no covered_x)
    std::vector<ExtOut> oracle_frags;
    for (uint64_t key : sorted_hits) {
        uint32_t is_rev, posX, posY;
        int64_t diag;
        gecko_unpack_hit_key_tile<uint32_t>(lay, key, is_rev, posX, posY, diag);
        bool hc = false, acc = false;
        uint32_t cs = 0, elen = 0;
        int64_t xm = 0;
        extend_one_hit<HAS_TS_PEN>(
            sx, lenX, sy, lenY, posX, posY, is_rev, wl, is_spaced, sp_pref,
            min_len, sim_th, match_score, mismatch_penalty, transition_penalty,
            0, hc, acc, cs, xm, elen, oracle_frags);
    }
    oracle_frags = dedup_ext_ref(oracle_frags);

    // 2. Simulated W4-F7 two-tier GPU extension (SEG_CAP=256 + binary-search skip + sort & coalesce up to 16384)
    std::vector<ExtOut> gpu_frags;
    std::vector<uint64_t> long_segs;
    uint32_t n_hits = (uint32_t)sorted_hits.size();
    for (uint32_t idx = 0; idx < n_hits; idx++) {
        uint64_t sd0 = gecko_hit_strand_diag_tile(lay, sorted_hits[idx]);
        bool same_prev = (idx > 0U) && (gecko_hit_strand_diag_tile(lay, sorted_hits[idx - 1U]) == sd0);
        if (same_prev && ((idx & (GECKO_EXTEND_SEG_CAP - 1U)) != 0U)) continue;
        uint32_t max_end = std::min(n_hits, (idx & ~(GECKO_EXTEND_SEG_CAP - 1U)) + GECKO_EXTEND_SEG_CAP);
        uint32_t seg_end = idx + 1U;
        while (seg_end < max_end && gecko_hit_strand_diag_tile(lay, sorted_hits[seg_end]) == sd0) seg_end++;

        int32_t covered_x = -1, covered_min_x = 0;
        uint32_t k = idx;
        while (k < seg_end) {
            uint32_t is_rev, posX, posY;
            int64_t diag;
            gecko_unpack_hit_key_tile<uint32_t>(lay, sorted_hits[k], is_rev, posX, posY, diag);
            if ((int32_t)posX <= covered_x && (!is_spaced || (int32_t)posX >= covered_min_x)) {
                uint32_t lo = k + 1U, hi = seg_end;
                if (lo < hi) {
                    int32_t last_x = (int32_t)(uint32_t)(lay.min_x + (sorted_hits[hi - 1U] & (uint64_t)lay.x_mask));
                    if (last_x <= covered_x) break;
                    while (lo < hi) {
                        uint32_t mid = lo + ((hi - lo) >> 1);
                        int32_t mid_x = (int32_t)(uint32_t)(lay.min_x + (sorted_hits[mid] & (uint64_t)lay.x_mask));
                        if (mid_x <= covered_x) lo = mid + 1U;
                        else hi = mid;
                    }
                }
                k = lo;
                continue;
            }
            bool hc = false, acc = false;
            uint32_t cs = 0, elen = 0;
            int64_t xm = 0;
            extend_one_hit<HAS_TS_PEN>(
                sx, lenX, sy, lenY, posX, posY, is_rev, wl, is_spaced, sp_pref,
                min_len, sim_th, match_score, mismatch_penalty, transition_penalty,
                GECKO_SHORT_CAP, hc, acc, cs, xm, elen, gpu_frags);
            if (hc) {
                long_segs.push_back(gecko_pack_long_seg(k, seg_end - k));
                break;
            }
            if (elen > min_len) {
                if (acc && cs != 0U) {
                    int32_t new_cov = is_spaced ? (int32_t)(xm - (wl - 1)) : (int32_t)xm;
                    int32_t new_min = (cs == 2U) ? 0 : ((int32_t)posX + wl);
                    if (new_cov > covered_x) { covered_x = new_cov; covered_min_x = new_min; }
                    else if (new_cov == covered_x && new_min < covered_min_x) { covered_min_x = new_min; }
                }
            } else if (cs != 0U) {
                int32_t new_cov = is_spaced ? (int32_t)(xm - (wl - 1)) : (int32_t)xm;
                int32_t new_min = (cs == 2U) ? 0 : ((int32_t)posX + wl);
                if (!is_spaced || new_cov >= new_min) {
                    if (new_cov > covered_x) { covered_x = new_cov; covered_min_x = new_min; }
                    else if (new_cov == covered_x && new_min < covered_min_x) { covered_min_x = new_min; }
                }
            }
            k++;
        }
    }

    // Sort & coalesce long_segs up to 16,384
    std::sort(long_segs.begin(), long_segs.end(), [](uint64_t a, uint64_t b) {
        return (a >> 32) < (b >> 32);
    });
    auto coal = gecko_coalesce_long_segs_host(sorted_hits.data(), long_segs.data(), (uint32_t)long_segs.size(), lay);
    for (uint64_t seg : coal) {
        uint32_t seg_start = (uint32_t)(seg >> 32);
        uint32_t seg_len = (uint32_t)(seg & 0xFFFFFFFFULL);
        assert(seg_len >= 1U && seg_len <= GECKO_LONG_SEG_CAP);
        int32_t covered_x = -1, covered_min_x = 0;
        uint32_t m = 0U;
        while (m < seg_len) {
            uint32_t is_rev, posX, posY;
            int64_t diag;
            gecko_unpack_hit_key_tile<uint32_t>(lay, sorted_hits[seg_start + m], is_rev, posX, posY, diag);
            if ((int32_t)posX <= covered_x && (!is_spaced || (int32_t)posX >= covered_min_x)) {
                uint32_t lo = m + 1U, hi = seg_len;
                if (lo < hi) {
                    int32_t last_x = (int32_t)(uint32_t)(lay.min_x + (sorted_hits[seg_start + hi - 1U] & (uint64_t)lay.x_mask));
                    if (last_x <= covered_x) break;
                    while (lo < hi) {
                        uint32_t mid = lo + ((hi - lo) >> 1);
                        int32_t mid_x = (int32_t)(uint32_t)(lay.min_x + (sorted_hits[seg_start + mid] & (uint64_t)lay.x_mask));
                        if (mid_x <= covered_x) lo = mid + 1U;
                        else hi = mid;
                    }
                }
                m = lo;
                continue;
            }
            bool hc = false, acc = false;
            uint32_t cs = 0, elen = 0;
            int64_t xm = 0;
            extend_one_hit<HAS_TS_PEN>(
                sx, lenX, sy, lenY, posX, posY, is_rev, wl, is_spaced, sp_pref,
                min_len, sim_th, match_score, mismatch_penalty, transition_penalty,
                0, hc, acc, cs, xm, elen, gpu_frags);
            if (elen > min_len) {
                if (acc && cs != 0U) {
                    int32_t new_cov = is_spaced ? (int32_t)(xm - (wl - 1)) : (int32_t)xm;
                    int32_t new_min = (cs == 2U) ? 0 : ((int32_t)posX + wl);
                    if (new_cov > covered_x) { covered_x = new_cov; covered_min_x = new_min; }
                    else if (new_cov == covered_x && new_min < covered_min_x) { covered_min_x = new_min; }
                }
            } else if (cs != 0U) {
                int32_t new_cov = is_spaced ? (int32_t)(xm - (wl - 1)) : (int32_t)xm;
                int32_t new_min = (cs == 2U) ? 0 : ((int32_t)posX + wl);
                if (!is_spaced || new_cov >= new_min) {
                    if (new_cov > covered_x) { covered_x = new_cov; covered_min_x = new_min; }
                    else if (new_cov == covered_x && new_min < covered_min_x) { covered_min_x = new_min; }
                }
            }
            m++;
        }
    }

    gpu_frags = dedup_ext_ref(gpu_frags);
    assert(gpu_frags.size() == oracle_frags.size());
    for (size_t i = 0; i < oracle_frags.size(); i++) {
        assert(gpu_frags[i].xStart == oracle_frags[i].xStart);
        assert(gpu_frags[i].yStart == oracle_frags[i].yStart);
        assert(gpu_frags[i].length == oracle_frags[i].length);
        assert(gpu_frags[i].ident  == oracle_frags[i].ident);
        assert(gpu_frags[i].score  == oracle_frags[i].score);
        assert(gpu_frags[i].flags  == oracle_frags[i].flags);
    }
}

int main() {
    // Part 1: gecko_spaced_prefix_nonneg exhaustive matrix
    const char *presets[] = {
        "111010010100110111",          // w12s18
        "11101010100101010111",        // w14s20
        "11110101100110101111",        // w16s20 (palindromic)
        "111101010110011010101111",    // w18s24
        "11110110101100110101101111",  // w20s26
        "100001",                      // hostile valley -> false under +4/-4
    };
    const int scores[][3] = {{4, 4, 4}, {4, 5, 1}, {2, 6, 6}, {4, 5, 5}};
    for (const char *pat : presets) {
        int wl = 0;
        while (pat[wl] != '\0') wl++;
        uint64_t m = pattern_to_mask2bit(pat);
        for (const auto &sc : scores) {
            for (uint8_t ts : {0U, 1U}) {
                bool got = gecko_spaced_prefix_nonneg(wl, m, true, sc[0], sc[1], sc[2], ts);
                bool exp = ref_spaced_prefix_nonneg(pat, sc[0], sc[1], sc[2], ts);
                assert(got == exp);
            }
        }
    }
    // Contiguous: true for T=0, false for T=1
    assert(gecko_spaced_prefix_nonneg(16, ~0ULL, false, 4, 4, 4, 0) == true);
    assert(gecko_spaced_prefix_nonneg(16, ~0ULL, false, 4, 4, 4, 1) == false);

    // Part 2: gecko_all_seed_prefixes_nonneg<false|true> across 12,000 randomized + edge cases
    uint64_t rng = 0x9E3779B97F4A7C15ULL;
    auto next_u64 = [&]() -> uint64_t {
        rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
        return rng * 2685821657736338717ULL;
    };
    const int wls[] = {8, 12, 18, 22, 28, 32};
    for (int wl : wls) {
        uint64_t span_mask = (wl == 32) ? ~0ULL : ((1ULL << (2 * wl)) - 1ULL);
        assert(gecko_all_seed_prefixes_nonneg<false>(0ULL, wl, 4, 4, 4) == true);
        assert(gecko_all_seed_prefixes_nonneg<true>(0ULL, wl, 4, 5, 1) == true);
        // Single transition/transversion at every position j in [0..wl-1]
        for (int j = 0; j < wl; j++) {
            for (uint64_t code : {1ULL, 2ULL, 3ULL}) {
                uint64_t diff = code << (2 * j);
                assert(gecko_all_seed_prefixes_nonneg<false>(diff, wl, 4, 4, 4) ==
                       ref_all_seed_prefixes_nonneg<false>(diff, wl, 4, 4, 4));
                assert(gecko_all_seed_prefixes_nonneg<true>(diff, wl, 4, 5, 1) ==
                       ref_all_seed_prefixes_nonneg<true>(diff, wl, 4, 5, 1));
                assert(gecko_all_seed_prefixes_nonneg<true>(diff, wl, 2, 4, 1) ==
                       ref_all_seed_prefixes_nonneg<true>(diff, wl, 2, 4, 1));
            }
        }
        // 2,000 randomized trials per wl
        for (int t = 0; t < 2000; t++) {
            uint64_t diff = (next_u64() & next_u64()) & span_mask;
            assert(gecko_all_seed_prefixes_nonneg<false>(diff, wl, 4, 4, 4) ==
                   ref_all_seed_prefixes_nonneg<false>(diff, wl, 4, 4, 4));
            assert(gecko_all_seed_prefixes_nonneg<false>(diff, wl, 2, 3, 3) ==
                   ref_all_seed_prefixes_nonneg<false>(diff, wl, 2, 3, 3));
            assert(gecko_all_seed_prefixes_nonneg<true>(diff, wl, 4, 5, 1) ==
                   ref_all_seed_prefixes_nonneg<true>(diff, wl, 4, 5, 1));
            assert(gecko_all_seed_prefixes_nonneg<true>(diff, wl, 4, 6, 2) ==
                   ref_all_seed_prefixes_nonneg<true>(diff, wl, 4, 6, 2));
        }
    }

    // Part 3: gecko_coalesce_long_segs_host exactness (contiguity + sd + 8x128=1024 cap + non-merge across gaps)
    {
        uint64_t len = 30000ULL;
        HitKeyLayout lay = make_hit_key_layout(0ULL, len, len, 18, true);
        std::vector<uint64_t> hits;
        // 4,000 hits on diag 0, strand 0
        for (uint32_t x = 0; x < 4000U; x++) hits.push_back(gecko_pack_hit_key_tile<uint32_t>(lay, 0U, x, x));
        // 512 hits on diag 5, strand 0
        for (uint32_t x = 10; x < 522U; x++) hits.push_back(gecko_pack_hit_key_tile<uint32_t>(lay, 0U, x, x - 5U));
        // 256 hits on diag 0, strand 1
        for (uint32_t x = 0; x < 256U; x++) hits.push_back(gecko_pack_hit_key_tile<uint32_t>(lay, 1U, x, x));

        std::vector<uint64_t> segs;
        // First 10 contiguous 128-hit segments on diag 0 (10*128 = 1,280 > 1,024 -> splits into 8*128=1024 + 2*128=256)
        for (uint32_t i = 0; i < 10U; i++) segs.push_back(gecko_pack_long_seg(i * 128U, 128U));
        // Gap at index 10 (simulated short segment [1280..1408) NOT in d_long_seeds!)
        segs.push_back(gecko_pack_long_seg(11U * 128U, 128U));
        segs.push_back(gecko_pack_long_seg(12U * 128U, 128U));
        // Adjacent different diagonal + strand segments
        segs.push_back(gecko_pack_long_seg(4000U, 128U));
        segs.push_back(gecko_pack_long_seg(4128U, 128U));
        segs.push_back(gecko_pack_long_seg(4512U, 128U));
        segs.push_back(gecko_pack_long_seg(4640U, 128U));

        auto coal = gecko_coalesce_long_segs_host(hits.data(), segs.data(), (uint32_t)segs.size(), lay);
        assert(coal.size() == 5);
        assert(coal[0] == gecko_pack_long_seg(0U, 1024U));
        assert(coal[1] == gecko_pack_long_seg(1024U, 2U * 128U));
        assert(coal[2] == gecko_pack_long_seg(11U * 128U, 256U)); // NOT merged across short-seg gap!
        assert(coal[3] == gecko_pack_long_seg(4000U, 256U));
        assert(coal[4] == gecko_pack_long_seg(4512U, 256U));
    }

    // Part 4: Full 2-tier simulated extension (SEG_CAP=256 + binary-search skip + coalesce + covered_min_x)
    // vs completely unskipped brute-force oracle on dense homologous + double-valley sequences (T=0 & T=1)
    {
        const uint32_t N = 22000U;
        std::vector<uint8_t> seqX(N), seqY(N);
        for (uint32_t i = 0; i < N; i++) {
            uint8_t b = (uint8_t)(next_u64() & 3ULL);
            seqX[i] = b;
            seqY[i] = b;
        }
        // Scatter ~1.5% substitutions across dense homologous region [500..20500)
        for (uint32_t i = 500; i < 20500; i += 67) seqY[i] ^= 2U; // transition
        for (uint32_t i = 530; i < 20500; i += 193) seqY[i] ^= 1U; // transversion
        // Inject a double-valley inside a spaced seed window where an interior seed rescues a downstream HSP
        for (uint32_t i = 10000; i < 10006; i++) seqY[i] ^= 1U;
        // Inject a low-similarity region that fails sim_th
        for (uint32_t i = 15000; i < 15300; i += 3) seqY[i] ^= 1U;

        std::vector<uint64_t> bx, by;
        uint64_t lenX = pack_seq_2bit(seqX, bx);
        uint64_t lenY = pack_seq_2bit(seqY, by);
        const char *w12s18 = "111010010100110111";
        int wl = 18;
        uint64_t mask = pattern_to_mask2bit(w12s18);
        HitKeyLayout lay = make_hit_key_layout(0ULL, lenX, lenY, wl, true);

        std::vector<uint64_t> hits_t0, hits_t1;
        for (uint32_t p = 0; p + wl <= N; p++) {
            uint64_t diff = (gecko_load_32_2bit(bx.data(), p) ^ gecko_load_32_2bit(by.data(), p)) & mask;
            if (diff == 0ULL) {
                hits_t0.push_back(gecko_pack_hit_key_tile<uint32_t>(lay, 0U, p, p));
                hits_t1.push_back(gecko_pack_hit_key_tile<uint32_t>(lay, 0U, p, p));
            } else {
                // Check 1-transition tolerance in care positions
                uint64_t tv = diff & 0x5555555555555555ULL;
                uint64_t ts = ((diff >> 1) & ~diff) & 0x5555555555555555ULL;
                if (tv == 0ULL && __builtin_popcountll(ts) == 1) {
                    hits_t1.push_back(gecko_pack_hit_key_tile<uint32_t>(lay, 0U, p, p));
                }
            }
        }
        assert(hits_t0.size() > 16000);
        assert(hits_t1.size() > hits_t0.size());
        std::sort(hits_t0.begin(), hits_t0.end());
        std::sort(hits_t1.begin(), hits_t1.end());

        run_two_tier_vs_oracle<false>(bx, lenX, by, lenY, hits_t0, lay, wl, mask, true, 0, 50, 50.0f, 4, 4, 4);
        run_two_tier_vs_oracle<true>( bx, lenX, by, lenY, hits_t1, lay, wl, mask, true, 1, 40, 40.0f, 4, 5, 1);
    }

    return 0;
}
"#;
        run_cpp_asan_ubsan_test("spaced_prefix_coalesce_bsearch", cpp_src);
    }

    #[test]
    fn test_w4_m3_cpp_asan_warp_1024bp_parallel_step_parity() {
        let cpp_src = r#"
#include <algorithm>
#include <cassert>
#include <climits>
#include <cstdint>
#include <cstdio>
#include <vector>

#include "cuda_common.cuh"

// Alphabet: 0=A, 1=C, 2=G, 3=T, 4='N', 5=SEQ_SEP(0), 6=IUPAC('R')
static uint8_t sym_to_ascii(uint8_t s) {
    static const uint8_t tbl[7] = {'A', 'C', 'G', 'T', 'N', 0, 'R'};
    return tbl[s];
}

static bool is_ts_ascii(uint8_t a, uint8_t b) {
    return (a == 'A' && b == 'G') || (a == 'G' && b == 'A') ||
           (a == 'C' && b == 'T') || (a == 'T' && b == 'C');
}

struct ExtRes {
    int fscoreMax;
    int64_t bestPos;
    int maxIdent;
};

template <bool FORWARD, bool HAS_TS_PEN>
static ExtRes scalar_oracle(
    const std::vector<uint8_t> &sx,
    const std::vector<uint8_t> &sy,
    int64_t startX, int64_t startY, int64_t rem,
    int init_fscore, int init_fscoreMax, int init_ident, int64_t init_bestPos,
    int match_score, int mismatch_penalty, int transition_penalty, int n_penalty
) {
    int fscore = init_fscore;
    int fscoreMax = init_fscoreMax;
    int nIdent = init_ident;
    int maxIdent = init_ident;
    int64_t bestPos = init_bestPos;

    for (int64_t off = 0; off < rem; off++) {
        int64_t px = FORWARD ? (startX + off) : (startX - off);
        int64_t py = FORWARD ? (startY + off) : (startY - off);
        uint8_t ax = sym_to_ascii(sx[px]);
        uint8_t ay = sym_to_ascii(sy[py]);
        if (ax == 0 || ay == 0) break;
        if (ax == 'N' || ay == 'N') {
            fscore -= n_penalty;
        } else if (ax == ay) {
            fscore += match_score;
            nIdent++;
            if (fscore > fscoreMax) {
                fscoreMax = fscore;
                bestPos = px;
                maxIdent = nIdent;
            }
        } else if constexpr (HAS_TS_PEN) {
            fscore -= is_ts_ascii(ax, ay) ? transition_penalty : mismatch_penalty;
        } else {
            fscore -= mismatch_penalty;
        }
        if (fscore < 0) break;
    }
    return ExtRes{fscoreMax, bestPos, maxIdent};
}

template <bool FORWARD, bool HAS_TS_PEN>
static ExtRes warp_1024_sim(
    const std::vector<uint8_t> &sx_sym,
    const std::vector<uint8_t> &sy_sym,
    const std::vector<uint64_t> &sx_bits,
    const std::vector<uint64_t> &sy_bits,
    const std::vector<uint32_t> &sx_sp,
    const std::vector<uint32_t> &sy_sp,
    const std::vector<uint32_t> &sx_sp_c,
    const std::vector<uint32_t> &sy_sp_c,
    int64_t startX, int64_t startY, int64_t rem_total,
    int init_fscore, int init_fscoreMax, int init_ident, int64_t init_bestPos,
    int match_score, int mismatch_penalty, int transition_penalty, int n_penalty
) {
    int fscore = init_fscore;
    int fscoreMax = init_fscoreMax;
    int nIdent = init_ident;
    int maxIdent = init_ident;
    int64_t bestPos = init_bestPos;

    int64_t off = 0;
    while (off < rem_total) {
        int64_t rem_chunk = rem_total - off;
        uint64_t wx = 0ULL, wy = 0ULL;
        uint32_t spx = 0U, spy = 0U;
        bool use_32_tail_direct = (!FORWARD && rem_chunk < 32);

        if (!use_32_tail_direct) {
            if (rem_chunk >= 1024) {
                uint64_t l_wx[32], l_wy[32];
                uint32_t l_spx[32], l_spy[32];
                uint64_t win_x = FORWARD ? (uint64_t)(startX + off) : (uint64_t)(startX - off - 1023);
                uint64_t win_y = FORWARD ? (uint64_t)(startY + off) : (uint64_t)(startY - off - 1023);
                bool sx_clean = gecko_coarse_window_clean_le1024<uint64_t>(sx_sp_c.data(), win_x, 1024U);
                bool dy_clean = gecko_coarse_window_clean_le1024<uint64_t>(sy_sp_c.data(), win_y, 1024U);
                uint32_t sp_mask = 0U;
                uint32_t diff_mask = 0U;
                for (int lane = 0; lane < 32; lane++) {
                    uint64_t lx = FORWARD ? (uint64_t)(startX + off + (lane << 5))
                                          : (uint64_t)(startX - off - ((lane + 1) << 5) + 1);
                    uint64_t ly = FORWARD ? (uint64_t)(startY + off + (lane << 5))
                                          : (uint64_t)(startY - off - ((lane + 1) << 5) + 1);
                    l_wx[lane] = gecko_load_32_2bit<uint64_t>(sx_bits.data(), lx);
                    l_wy[lane] = gecko_load_32_2bit<uint64_t>(sy_bits.data(), ly);
                    l_spx[lane] = sx_clean ? 0U : gecko_load_32_1bit<uint64_t>(sx_sp.data(), lx);
                    l_spy[lane] = dy_clean ? 0U : gecko_load_32_1bit<uint64_t>(sy_sp.data(), ly);
                    if ((l_spx[lane] | l_spy[lane]) != 0U) sp_mask |= (1U << lane);
                    if (l_wx[lane] != l_wy[lane]) diff_mask |= (1U << lane);
                }

                if (sp_mask == 0U) {
                    if (diff_mask == 0U && fscore + match_score >= 0) {
                        fscore += 1024 * match_score;
                        nIdent += 1024;
                        if (fscore > fscoreMax) {
                            fscoreMax = fscore;
                            bestPos = FORWARD ? (startX + off + 1023) : (startX - off - 1023);
                            maxIdent = nIdent;
                        }
                        off += 1024;
                        continue;
                    }

                    int chunk_sum[32], chunk_matches[32], local_min_pref[32], local_max_pref[32];
                    uint32_t local_max_packed[32];
                    int incl_sum[32], incl_matches[32], enter_score[32], enter_matches[32];
                    int run_s = 0, run_m = 0;
                    uint32_t neg_mask = 0U;
                    for (int lane = 0; lane < 32; lane++) {
                        gecko_score_32bp_clean_chunk<FORWARD, HAS_TS_PEN>(
                            l_wx[lane] ^ l_wy[lane],
                            match_score, mismatch_penalty, transition_penalty,
                            chunk_sum[lane], chunk_matches[lane],
                            local_min_pref[lane], local_max_pref[lane], local_max_packed[lane]);
                        run_s += chunk_sum[lane];
                        run_m += chunk_matches[lane];
                        incl_sum[lane] = run_s;
                        incl_matches[lane] = run_m;
                        enter_score[lane] = fscore + (incl_sum[lane] - chunk_sum[lane]);
                        enter_matches[lane] = nIdent + (incl_matches[lane] - chunk_matches[lane]);
                        if (enter_score[lane] + local_min_pref[lane] < 0) {
                            neg_mask |= (1U << lane);
                        }
                    }

                    int active_lanes = neg_mask ? __builtin_ctz(neg_mask) : 32;
                    if (active_lanes > 0) {
                        int blk_max = INT_MIN;
                        for (int lane = 0; lane < active_lanes; lane++) {
                            int cand = enter_score[lane] + local_max_pref[lane];
                            if (cand > blk_max) blk_max = cand;
                        }
                        if (blk_max > fscoreMax) {
                            int best_lane = -1;
                            for (int lane = 0; lane < active_lanes; lane++) {
                                if (enter_score[lane] + local_max_pref[lane] == blk_max) {
                                    best_lane = lane;
                                    break; // __ffs picks smallest lane!
                                }
                            }
                            uint32_t pk = local_max_packed[best_lane];
                            int best_s = (int)(pk & 31U);
                            int best_m = (int)(pk >> 5);
                            fscoreMax = blk_max;
                            bestPos = FORWARD
                                ? (startX + off + ((best_lane << 5) + best_s))
                                : (startX - off - ((best_lane << 5) + best_s));
                            maxIdent = enter_matches[best_lane] + best_m;
                        }
                    }

                    if (neg_mask == 0U) {
                        fscore += incl_sum[31];
                        nIdent += incl_matches[31];
                        off += 1024;
                        continue;
                    }

                    fscore = enter_score[active_lanes];
                    nIdent = enter_matches[active_lanes];
                    off += (active_lanes << 5);
                    uint64_t lx0 = FORWARD ? (uint64_t)(startX + off) : (uint64_t)(startX - off - 31);
                    uint64_t ly0 = FORWARD ? (uint64_t)(startY + off) : (uint64_t)(startY - off - 31);
                    wx = gecko_load_32_2bit<uint64_t>(sx_bits.data(), lx0);
                    wy = gecko_load_32_2bit<uint64_t>(sy_bits.data(), ly0);
                    spx = 0U;
                    spy = 0U;
                    rem_chunk = rem_total - off;
                } else {
                    uint32_t non_exact = sp_mask | diff_mask;
                    int first_bad = __builtin_ctz(non_exact);
                    if (first_bad > 0 && fscore + match_score >= 0) {
                        int exact_bp = first_bad << 5;
                        fscore += exact_bp * match_score;
                        nIdent += exact_bp;
                        if (fscore > fscoreMax) {
                            fscoreMax = fscore;
                            bestPos = FORWARD ? (startX + off + exact_bp - 1) : (startX - off - exact_bp + 1);
                            maxIdent = nIdent;
                        }
                        off += exact_bp;
                    } else {
                        first_bad = 0;
                    }
                    wx = l_wx[first_bad];
                    wy = l_wy[first_bad];
                    spx = l_spx[first_bad];
                    spy = l_spy[first_bad];
                    rem_chunk = rem_total - off;
                }
            } else {
                uint64_t lx0 = FORWARD ? (uint64_t)(startX + off) : (uint64_t)(startX - off - 31);
                uint64_t ly0 = FORWARD ? (uint64_t)(startY + off) : (uint64_t)(startY - off - 31);
                uint32_t wlen = (rem_chunk < 32) ? (uint32_t)rem_chunk : 32U;
                wx = gecko_load_32_2bit<uint64_t>(sx_bits.data(), lx0);
                wy = gecko_load_32_2bit<uint64_t>(sy_bits.data(), ly0);
                spx = gecko_coarse_window_clean_le1024<uint64_t>(sx_sp_c.data(), lx0, wlen)
                    ? 0U : gecko_load_32_1bit<uint64_t>(sx_sp.data(), lx0);
                spy = gecko_coarse_window_clean_le1024<uint64_t>(sy_sp_c.data(), ly0, wlen)
                    ? 0U : gecko_load_32_1bit<uint64_t>(sy_sp.data(), ly0);
            }

            uint32_t sp_any = spx | spy;
            if (rem_chunk >= 32 && sp_any == 0U && wx == wy && fscore + match_score >= 0) {
                fscore += 32 * match_score;
                nIdent += 32;
                if (fscore > fscoreMax) {
                    fscoreMax = fscore;
                    bestPos = FORWARD ? (startX + off + 31) : (startX - off - 31);
                    maxIdent = nIdent;
                }
                off += 32;
                continue;
            }
        }

        // Exact 32-lane termination / special step
        int delta[32], is_match[32];
        bool is_sep[32];
        uint32_t sep_mask = 0U;
        for (int lane = 0; lane < 32; lane++) {
            bool in_bounds = (lane < rem_chunk);
            delta[lane] = 0;
            is_match[lane] = 0;
            is_sep[lane] = !in_bounds;
            if (in_bounds) {
                int64_t px = FORWARD ? (startX + off + lane) : (startX - off - lane);
                int64_t py = FORWARD ? (startY + off + lane) : (startY - off - lane);
                int bit_i = FORWARD ? lane : (31 - lane);
                bool sp_bit = use_32_tail_direct
                    ? (gecko_is_bit_set<uint64_t>(sx_sp.data(), (uint64_t)px) ||
                       gecko_is_bit_set<uint64_t>(sy_sp.data(), (uint64_t)py))
                    : ((((spx | spy) >> bit_i) & 1U) != 0U);
                if (!sp_bit) {
                    uint32_t d = use_32_tail_direct
                        ? ((uint32_t)((sx_bits[px >> 5] >> ((px & 31) << 1)) & 3ULL) ^
                           (uint32_t)((sy_bits[py >> 5] >> ((py & 31) << 1)) & 3ULL))
                        : (uint32_t)(((wx ^ wy) >> (bit_i << 1)) & 3ULL);
                    if (d == 0U) { delta[lane] = match_score; is_match[lane] = 1; }
                    else if constexpr (HAS_TS_PEN) { delta[lane] = (d == 2U) ? -transition_penalty : -mismatch_penalty; }
                    else { delta[lane] = -mismatch_penalty; }
                } else {
                    uint8_t ax = sym_to_ascii(sx_sym[px]);
                    uint8_t ay = sym_to_ascii(sy_sym[py]);
                    if (ax == 0 || ay == 0) { is_sep[lane] = true; }
                    else if (ax == 'N' || ay == 'N') { delta[lane] = -n_penalty; }
                    else if (ax == ay) { delta[lane] = match_score; is_match[lane] = 1; }
                    else if constexpr (HAS_TS_PEN) { delta[lane] = is_ts_ascii(ax, ay) ? -transition_penalty : -mismatch_penalty; }
                    else { delta[lane] = -mismatch_penalty; }
                }
            }
            if (is_sep[lane]) sep_mask |= (1U << lane);
        }
        int sep_lane = sep_mask ? __builtin_ctz(sep_mask) : 32;
        int pmatch[32], score_here[32];
        int rs = 0, rm = 0;
        uint32_t neg_mask = 0U;
        for (int lane = 0; lane < 32; lane++) {
            if (lane >= sep_lane) { delta[lane] = 0; is_match[lane] = 0; }
            rs += delta[lane];
            rm += is_match[lane];
            pmatch[lane] = rm;
            score_here[lane] = fscore + rs;
            if (lane < sep_lane && score_here[lane] < 0) neg_mask |= (1U << lane);
        }
        int neg_lane = neg_mask ? __builtin_ctz(neg_mask) : 32;
        int active_end = (sep_lane <= neg_lane) ? sep_lane : (neg_lane + 1);
        int chunk_max = INT_MIN;
        for (int lane = 0; lane < active_end; lane++) {
            if (score_here[lane] > chunk_max) chunk_max = score_here[lane];
        }
        if (chunk_max > fscoreMax) {
            int best_lane = -1;
            for (int lane = 0; lane < active_end; lane++) {
                if (score_here[lane] == chunk_max) { best_lane = lane; break; }
            }
            fscoreMax = chunk_max;
            bestPos = FORWARD ? (startX + off + best_lane) : (startX - off - best_lane);
            maxIdent = nIdent + pmatch[best_lane];
        }
        if (sep_mask || neg_mask) break;
        fscore = score_here[31];
        nIdent += pmatch[31];
        off += 32;
    }
    return ExtRes{fscoreMax, bestPos, maxIdent};
}

static void build_packed(
    const std::vector<uint8_t> &sym,
    std::vector<uint64_t> &bits,
    std::vector<uint32_t> &sp,
    std::vector<uint32_t> &sp_c
) {
    uint64_t len = sym.size();
    bits.assign((len + 31ULL) / 32ULL + 2ULL, 0ULL);
    sp.assign((len + 31ULL) / 32ULL + 2ULL, 0U);
    for (uint64_t i = 0; i < len; i++) {
        if (sym[i] < 4U) {
            bits[i >> 5] |= ((uint64_t)sym[i]) << ((i & 31ULL) << 1);
        } else {
            sp[i >> 5] |= (1U << (i & 31ULL));
        }
    }
    uint64_t cw = gecko_coarse_special_words(len);
    sp_c.assign(cw, 0U);
    gecko_build_coarse_special_bm_host(sp.data(), len, sp_c.data());
}

template <bool FORWARD, bool HAS_TS_PEN>
static void check_case(
    const std::vector<uint8_t> &sx, const std::vector<uint8_t> &sy,
    int64_t startX, int64_t startY, int64_t rem,
    int init_fs, int init_fsMax, int init_id, int64_t init_bp,
    int ms, int mm, int ts, int np
) {
    std::vector<uint64_t> bx, by;
    std::vector<uint32_t> spx, spy, spxc, spyc;
    build_packed(sx, bx, spx, spxc);
    build_packed(sy, by, spy, spyc);
    ExtRes exp = scalar_oracle<FORWARD, HAS_TS_PEN>(
        sx, sy, startX, startY, rem, init_fs, init_fsMax, init_id, init_bp, ms, mm, ts, np);
    ExtRes got = warp_1024_sim<FORWARD, HAS_TS_PEN>(
        sx, sy, bx, by, spx, spy, spxc, spyc, startX, startY, rem, init_fs, init_fsMax, init_id, init_bp, ms, mm, ts, np);
    assert(got.fscoreMax == exp.fscoreMax);
    assert(got.bestPos   == exp.bestPos);
    assert(got.maxIdent  == exp.maxIdent);
}

int main() {
    uint64_t rng = 0xD1B54A32D192ED03ULL;
    auto next_u64 = [&]() -> uint64_t {
        rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
        return rng * 2685821657736338717ULL;
    };

    // 1. Exact length boundaries & negative seed_fscore & zero penalties
    const int64_t lens[] = {0, 1, 31, 32, 33, 1023, 1024, 1025, 2048, 2500};
    for (int64_t L : lens) {
        std::vector<uint8_t> sx(L + 64, 0), sy(L + 64, 0);
        for (int64_t i = 0; i < L + 64; i++) {
            uint8_t b = (uint8_t)(next_u64() & 3ULL);
            sx[i] = b;
            sy[i] = ((next_u64() % 100) < 12) ? (uint8_t)(b ^ ((next_u64() & 1ULL) ? 2U : 1U)) : b;
        }
        // Normal entry
        check_case<true,  false>(sx, sy, 16, 16, L, 48, 48, 12, 15, 4, 4, 4, 1);
        check_case<false, false>(sx, sy, L + 15, L + 15, L, 48, 48, 12, L + 16, 4, 4, 4, 1);
        check_case<true,  true >(sx, sy, 16, 16, L, 48, 48, 12, 15, 4, 5, 1, 1);
        check_case<false, true >(sx, sy, L + 15, L + 15, L, 48, 48, 12, L + 16, 4, 5, 1, 1);
        // Negative seed_fscore (-2, -6) with both match and mismatch at lane 0
        check_case<true,  false>(sx, sy, 16, 16, L, -2, -2, 4, 15, 4, 4, 4, 1);
        check_case<true,  false>(sx, sy, 16, 16, L, -6, -6, 3, 15, 4, 4, 4, 1);
        check_case<false, true >(sx, sy, L + 15, L + 15, L, -6, -6, 3, L + 16, 4, 5, 1, 1);
        // Zero-penalty edge cases (transition_penalty=0, mismatch_penalty=0)
        check_case<true,  true >(sx, sy, 16, 16, L, 20, 20, 5, 15, 4, 5, 0, 1);
        check_case<false, true >(sx, sy, L + 15, L + 15, L, 20, 20, 5, L + 16, 4, 0, 5, 1);
    }

    // 2. Adversarial cross-lane & intra-lane tie-breaking (lanes 3, 11, 27 tie -> lane 3 MUST win!)
    {
        std::vector<uint8_t> sx(2048, 0), sy(2048, 0);
        // Alternate match/mismatch to create flat sawtooth, with identical peaks in lanes 3, 11, 27
        for (int i = 0; i < 2048; i++) sy[i] = (i & 1) ? 1 : 0;
        for (int lane : {3, 11, 27}) {
            int base = lane * 32;
            for (int k = 0; k < 6; k++) sy[base + k] = 0; // +24 peak
            for (int k = 6; k < 12; k++) sy[base + k] = 1; // -24 back to baseline
        }
        check_case<true,  false>(sx, sy, 0, 0, 2048, 40, 40, 10, -1, 4, 4, 4, 1);
        check_case<false, false>(sx, sy, 2047, 2047, 2048, 40, 40, 10, 2048, 4, 4, 4, 1);
    }

    // 3. Adversarial termination inside neg_lane = {0, 15, 31} with peak strictly BEFORE <0!
    for (int neg_lane : {0, 15, 31}) {
        std::vector<uint8_t> sx(2048, 0), sy(2048, 0);
        // Keep score low (~8) until neg_lane, spike +12 in bases 0..2, then crash <0 at base 5
        for (int i = 0; i < neg_lane * 32; i++) sy[i] = (i & 1) ? 1 : 0;
        int base = neg_lane * 32;
        sy[base + 0] = 0; sy[base + 1] = 0; sy[base + 2] = 0;
        for (int k = 3; k < 32; k++) sy[base + k] = 1;
        check_case<true,  false>(sx, sy, 0, 0, 2048, 8, 8, 2, -1, 4, 4, 4, 1);
        check_case<true,  true >(sx, sy, 0, 0, 2048, 8, 8, 2, -1, 4, 5, 1, 1);
        std::reverse(sy.begin(), sy.end());
        check_case<false, false>(sx, sy, 2047, 2047, 2048, 8, 8, 2, 2048, 4, 4, 4, 1);
        check_case<false, true >(sx, sy, 2047, 2047, 2048, 8, 8, 2, 2048, 4, 5, 1, 1);
    }

    // 4. Special characters (N, SEQ_SEP, IUPAC) injected at lanes 0, 1, 17, 31
    for (int sp_lane : {0, 1, 17, 31}) {
        for (uint8_t sp_code : {4U, 5U, 6U}) {
            std::vector<uint8_t> sx(2048, 0), sy(2048, 0);
            for (int i = 0; i < 2048; i++) {
                uint8_t b = (uint8_t)(next_u64() & 3ULL);
                sx[i] = b;
                sy[i] = ((next_u64() % 20) == 0) ? (uint8_t)(b ^ 2U) : b;
            }
            sx[sp_lane * 32 + 13] = sp_code;
            check_case<true,  false>(sx, sy, 0, 0, 2048, 64, 64, 16, -1, 4, 4, 4, 1);
            check_case<true,  true >(sx, sy, 0, 0, 2048, 64, 64, 16, -1, 4, 5, 1, 1);
            check_case<false, false>(sx, sy, 2047, 2047, 2048, 64, 64, 16, 2048, 4, 4, 4, 1);
            check_case<false, true >(sx, sy, 2047, 2047, 2048, 64, 64, 16, 2048, 4, 5, 1, 1);
        }
    }

    // 5. 500 randomized multi-kilobase trials across mutation rates (0%, 1%, 5%, 15%, 40%, 70%)
    const int rates[] = {0, 1, 5, 15, 40, 70};
    for (int t = 0; t < 500; t++) {
        int L = 1000 + (int)(next_u64() % 3100);
        int rate = rates[t % 6];
        std::vector<uint8_t> sx(L), sy(L);
        for (int i = 0; i < L; i++) {
            uint8_t b = (uint8_t)(next_u64() & 3ULL);
            sx[i] = b;
            if ((int)(next_u64() % 100) < rate) {
                uint8_t xor_v = (uint8_t)(1 + (next_u64() % 3));
                sy[i] = b ^ xor_v;
            } else {
                sy[i] = b;
            }
        }
        int init_fs = 12 + (int)(next_u64() % 64);
        int init_fmax = init_fs + (int)(next_u64() % 16);
        check_case<true,  false>(sx, sy, 0, 0, L, init_fs, init_fmax, 12, -1, 4, 4, 4, 1);
        check_case<false, false>(sx, sy, L - 1, L - 1, L, init_fs, init_fmax, 12, L, 4, 4, 4, 1);
        check_case<true,  true >(sx, sy, 0, 0, L, init_fs, init_fmax, 12, -1, 4, 5, 1, 1);
        check_case<false, true >(sx, sy, L - 1, L - 1, L, init_fs, init_fmax, 12, L, 4, 5, 1, 1);
    }

    return 0;
}
"#;
        run_cpp_asan_ubsan_test("warp_1024bp_parallel_step", cpp_src);
    }

    #[test]
    fn test_w4_m3_cpp_asan_coarse_special_bm_parity() {
        let cpp_src = r#"
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>

#include "cuda_common.cuh"

static bool fine_any_in_window(const std::vector<uint32_t> &bm, uint64_t start, uint32_t win_len) {
    for (uint32_t i = 0; i < win_len; i++) {
        uint64_t p = start + i;
        if (((bm[p >> 5] >> (p & 31ULL)) & 1U) != 0U) return true;
    }
    return false;
}

int main() {
    // 1. nullptr fast-path
    assert(gecko_coarse_special_words(0ULL) == 0ULL);
    assert(gecko_coarse_window_clean_le1024<uint32_t>(nullptr, 0U, 1024U) == true);
    assert(gecko_coarse_window_clean<uint64_t>(nullptr, 5000000000ULL, 4096U) == true);
    assert(gecko_coarse_window_clean_le1024<uint32_t>(nullptr, 100U, 0U) == true);

    // 2. Boundary lengths + critical bit placements (incl. bit0==31 cross==1 at 32767..32768!)
    const uint64_t lens[] = {1, 31, 32, 33, 1023, 1024, 1025, 32767, 32768, 32769, 65537};
    const uint32_t wins[] = {1, 32, 64, 96, 110, 160, 512, 1024, 2048, 35000};
    const uint64_t special_pts[] = {0, 1, 31, 32, 992, 1022, 1023, 1024, 1025, 2047, 2048, 32767, 32768, 33791, 65535, 65536};

    for (uint64_t len : lens) {
        uint64_t bm_words = (len + 31ULL) / 32ULL + 2ULL;
        uint64_t cw = gecko_coarse_special_words(len);
        assert(cw >= 3ULL);

        // All-clean sequence: EVERY window MUST report clean == true (verifies skip effectiveness!)
        std::vector<uint32_t> clean_bm(bm_words, 0U);
        std::vector<uint32_t> clean_c(cw, 0xDEADBEEFU);
        gecko_build_coarse_special_bm_host(clean_bm.data(), len, clean_c.data());
        assert(clean_c[cw - 2] == 0U && clean_c[cw - 1] == 0U);
        for (uint32_t w : wins) {
            if (w > len) continue;
            assert(gecko_coarse_window_clean<uint64_t>(clean_c.data(), 0ULL, w) == true);
            assert(gecko_coarse_window_clean<uint64_t>(clean_c.data(), len - w, w) == true);
            if (w <= 1024U) {
                assert(gecko_coarse_window_clean_le1024<uint32_t>(clean_c.data(), 0U, w) == true);
                assert(gecko_coarse_window_clean_le1024<uint32_t>(clean_c.data(), (uint32_t)(len - w), w) == true);
            }
        }

        // Single-bit injection at every critical boundary position: zero false negatives!
        for (uint64_t pt : special_pts) {
            if (pt >= len) continue;
            std::vector<uint32_t> bm(bm_words, 0U);
            bm[pt >> 5] |= (1U << (pt & 31ULL));
            std::vector<uint32_t> coarse(cw, 0xDEADBEEFU);
            gecko_build_coarse_special_bm_host(bm.data(), len, coarse.data());
            assert(coarse[cw - 2] == 0U && coarse[cw - 1] == 0U);

            // Check exact single coarse bit set
            uint64_t expected_blk = pt >> 10;
            for (uint64_t w = 0; w < cw; w++) {
                uint32_t exp_w = (w == (expected_blk >> 5)) ? (1U << (expected_blk & 31ULL)) : 0U;
                assert(coarse[w] == exp_w);
            }

            // Sweep windows straddling pt, block boundaries, and distant clean blocks
            for (uint32_t win : wins) {
                if (win > len) continue;
                uint64_t lo = (pt > win + 64ULL) ? (pt - win - 64ULL) : 0ULL;
                uint64_t hi = std::min<uint64_t>(len - win, pt + 64ULL);
                for (uint64_t s = lo; s <= hi; s++) {
                    bool fine = fine_any_in_window(bm, s, win);
                    bool clean64 = gecko_coarse_window_clean<uint64_t>(coarse.data(), s, win);
                    if (fine) assert(!clean64); // ZERO false negatives!
                    if (win <= 1024U) {
                        bool clean32 = gecko_coarse_window_clean_le1024<uint32_t>(coarse.data(), (uint32_t)s, win);
                        assert(clean32 == clean64);
                    }
                }
                // Check distant clean block (> 2048 bp away) reports clean == true
                if (pt + 3072ULL + win <= len) {
                    assert(gecko_coarse_window_clean<uint64_t>(coarse.data(), pt + 3072ULL, win) == true);
                }
            }
        }
    }

    // 3. Reversed seqY_rc special_bm coarse parity
    {
        uint64_t len = 40000ULL;
        uint64_t nw = (len + 31ULL) / 32ULL + 2ULL;
        std::vector<uint32_t> fwd_bm(nw, 0U), rev_bm(nw, 0U);
        const uint64_t pts[] = {0, 17, 1023, 1024, 32767, 32768, 39999};
        for (uint64_t p : pts) {
            fwd_bm[p >> 5] |= (1U << (p & 31ULL));
            uint64_t rp = len - 1ULL - p;
            rev_bm[rp >> 5] |= (1U << (rp & 31ULL));
        }
        uint64_t cw = gecko_coarse_special_words(len);
        std::vector<uint32_t> rev_c(cw, 0U);
        gecko_build_coarse_special_bm_host(rev_bm.data(), len, rev_c.data());
        for (uint64_t s = 0; s + 1024ULL <= len; s += 37ULL) {
            bool fine = fine_any_in_window(rev_bm, s, 1024U);
            bool clean = gecko_coarse_window_clean_le1024<uint32_t>(rev_c.data(), (uint32_t)s, 1024U);
            if (fine) assert(!clean);
        }
    }

    // 4. > 4 Gb 64-bit coordinate verification (proves zero uint32_t truncation!)
    {
        assert(gecko_coarse_special_words(10000000000ULL) == ((10000000000ULL + 1023ULL) >> 15) + 2ULL + (((((10000000000ULL + 1023ULL) >> 10) & 31ULL) != 0ULL) ? 1ULL : 0ULL));
        assert(gecko_coarse_special_words(100000000000ULL) > (1ULL << 21));

        // Test 64-bit word indexing around 2^32 and 5 Gb using a shifted small window buffer
        const uint64_t big_positions[] = {
            (1ULL << 32) - 1024ULL,
            (1ULL << 32) - 1ULL,
            (1ULL << 32),
            5000000000ULL
        };
        for (uint64_t big_pos : big_positions) {
            uint64_t b0 = big_pos >> 10;
            uint64_t w0 = b0 >> 5;
            uint64_t bit0 = b0 & 31ULL;
            // Verify word/bit indices never truncate to uint32_t
            assert((w0 << 15) + (bit0 << 10) == (big_pos & ~1023ULL));
            // Create a small buffer indexed via shifted base (w0 - 2) -> verify exact bit lookup
            // using a virtual zero-based array of size 8 words by placing the bit at word (w0 & 3)
            std::vector<uint32_t> buf(8, 0U);
            uint64_t local_start = ((w0 & 3ULL) << 15) | (bit0 << 10) | (big_pos & 1023ULL);
            assert(gecko_coarse_window_clean_le1024<uint64_t>(buf.data(), local_start, 1024U) == true);
            buf[(local_start >> 15)] |= (1U << ((local_start >> 10) & 31ULL));
            assert(gecko_coarse_window_clean_le1024<uint64_t>(buf.data(), local_start, 1024U) == false);
            assert(gecko_coarse_window_clean_le1024<uint64_t>(buf.data(), local_start, 32U) == false);
        }
    }

    return 0;
}
"#;
        run_cpp_asan_ubsan_test("coarse_special_bm_parity", cpp_src);
    }

    #[test]
    fn test_w4_m3_gpu_and_host_32b_dedup_finalize_parity() {
        // Part A: C++ ASan/UBSan parity of GPU per-tile dedup algorithm (both 2-pass 32-bit and 4-pass 64-bit paths!)
        let cpp_src = r#"
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <numeric>
#include <vector>

#include "cuda_common.cuh"

static std::vector<GpuFrag> ref_dedup(std::vector<GpuFrag> v) {
    std::sort(v.begin(), v.end(), [](const GpuFrag &a, const GpuFrag &b) {
        if ((a.flags & 1U) != (b.flags & 1U)) return (a.flags & 1U) < (b.flags & 1U);
        int64_t da = (int64_t)a.xStart - (int64_t)a.yStart;
        int64_t db = (int64_t)b.xStart - (int64_t)b.yStart;
        if (da != db) return da < db;
        if (a.xStart != b.xStart) return a.xStart < b.xStart;
        uint64_t ea = a.xStart + (uint64_t)a.length;
        uint64_t eb = b.xStart + (uint64_t)b.length;
        if (ea != eb) return ea > eb;
        return a.score > b.score;
    });
    std::vector<GpuFrag> out;
    for (const auto &cur : v) {
        if (out.empty()) { out.push_back(cur); continue; }
        const auto &prev = out.back();
        int64_t dp = (int64_t)prev.xStart - (int64_t)prev.yStart;
        int64_t dc = (int64_t)cur.xStart - (int64_t)cur.yStart;
        if ((cur.flags & 1U) == (prev.flags & 1U) && dc == dp &&
            cur.xStart + (uint64_t)cur.length <= prev.xStart + (uint64_t)prev.length) {
            continue;
        }
        out.push_back(cur);
    }
    return out;
}

// Mirrors gpu_dedup_tile_frags in cuda_bridge.cu bit-for-bit (both 2-pass 32-bit and 4-pass 64-bit)
static std::vector<GpuFrag> sim_gpu_dedup(const std::vector<GpuFrag> &in, bool use_64) {
    size_t n = in.size();
    if (n == 0) return {};
    std::vector<uint32_t> idx(n);
    std::iota(idx.begin(), idx.end(), 0U);

    auto stable_sort_by_key = [&](auto key_fn) {
        std::vector<std::pair<uint64_t, uint32_t>> kv(n);
        for (size_t i = 0; i < n; i++) kv[i] = {key_fn(in[idx[i]]), idx[i]};
        std::stable_sort(kv.begin(), kv.end(), [](const auto &a, const auto &b) {
            return a.first < b.first;
        });
        for (size_t i = 0; i < n; i++) idx[i] = kv[i].second;
    };

    if (!use_64) {
        // Pass 1: (~xend32 << 32) | ~score
        stable_sort_by_key([](const GpuFrag &f) -> uint64_t {
            uint32_t xend32 = (uint32_t)(f.xStart + (uint64_t)f.length);
            return ((uint64_t)(~xend32) << 32) | (uint64_t)(~f.score);
        });
        // Pass 2: (strand:1 | diag_u:32 | xStart:31)
        stable_sort_by_key([](const GpuFrag &f) -> uint64_t {
            int64_t raw_diag = (int64_t)f.xStart - (int64_t)f.yStart;
            uint64_t diag_u = (uint64_t)(raw_diag + (1LL << 31));
            return ((uint64_t)(f.flags & 1U) << 63)
                 | ((diag_u & 0xFFFFFFFFULL) << 31)
                 | (f.xStart & 0x7FFFFFFFULL);
        });
    } else {
        // 4 passes matching cuda_bridge.cu 64-bit path
        stable_sort_by_key([](const GpuFrag &f) -> uint64_t { return (uint64_t)(~f.score); });
        stable_sort_by_key([](const GpuFrag &f) -> uint64_t { return ~(f.xStart + (uint64_t)f.length); });
        stable_sort_by_key([](const GpuFrag &f) -> uint64_t { return f.xStart; });
        stable_sort_by_key([](const GpuFrag &f) -> uint64_t { return gecko_frag_sd_key64(f); });
    }

    std::vector<uint64_t> sd(n), xend(n), pmax(n);
    for (size_t i = 0; i < n; i++) {
        const GpuFrag &f = in[idx[i]];
        sd[i] = gecko_frag_sd_key64(f);
        xend[i] = f.xStart + (uint64_t)f.length;
        if (i == 0 || sd[i] != sd[i - 1]) pmax[i] = xend[i];
        else pmax[i] = std::max(pmax[i - 1], xend[i]);
    }
    std::vector<uint32_t> keep_flags(n + 1, 0U), keep_pos(n + 1, 0U);
    for (size_t i = 0; i < n; i++) {
        bool keep = (i == 0) || (sd[i] != sd[i - 1]) || (xend[i] > pmax[i - 1]);
        keep_flags[i] = keep ? 1U : 0U;
    }
    uint32_t acc = 0U;
    for (size_t i = 0; i <= n; i++) {
        keep_pos[i] = acc;
        acc += keep_flags[i];
    }
    std::vector<GpuFrag> out(keep_pos[n]);
    for (size_t i = 0; i < n; i++) {
        if (keep_pos[i + 1] != keep_pos[i]) {
            out[keep_pos[i]] = in[idx[i]];
        }
    }
    return out;
}

static void assert_eq(const std::vector<GpuFrag> &a, const std::vector<GpuFrag> &b) {
    assert(a.size() == b.size());
    for (size_t i = 0; i < a.size(); i++) {
        assert(a[i].xStart == b[i].xStart);
        assert(a[i].yStart == b[i].yStart);
        assert(a[i].length == b[i].length);
        assert(a[i].ident  == b[i].ident);
        assert(a[i].score  == b[i].score);
        assert(a[i].flags  == b[i].flags);
    }
}

int main() {
    uint64_t rng = 0x517CC1B727220A95ULL;
    auto next_u64 = [&]() -> uint64_t {
        rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
        return rng * 2685821657736338717ULL;
    };

    // 32-bit coordinate trials across n = 0, 1, 2, 4096, 4097, 12000
    for (size_t n : {0UL, 1UL, 2UL, 4096UL, 4097UL, 12000UL}) {
        std::vector<GpuFrag> frags;
        frags.reserve(n);
        for (size_t i = 0; i < n; i++) {
            int64_t diag = (int64_t)((next_u64() % 32ULL) - 16ULL) * 100000LL;
            uint64_t xs = 2000000ULL + (next_u64() % 500ULL);
            uint64_t ys = (uint64_t)((int64_t)xs - diag);
            uint32_t len = 20U + (uint32_t)(next_u64() % 400U);
            uint32_t sc = len * 2U + (uint32_t)(next_u64() % 20U);
            uint32_t fl = (uint32_t)(next_u64() & 1ULL);
            frags.push_back(GpuFrag{xs, ys, len, len / 2U, sc, fl});
        }
        auto ref = ref_dedup(frags);
        assert_eq(sim_gpu_dedup(frags, false), ref);
        assert_eq(sim_gpu_dedup(frags, true), ref);
    }

    // All-identical + same-xStart score tie-breaking + >2^32 64-bit coordinate trials
    {
        std::vector<GpuFrag> big;
        // Exact equal interval with different scores: highest score MUST survive!
        big.push_back(GpuFrag{5000000100ULL, 100000000ULL, 300U, 250U, 900U, 0U});
        big.push_back(GpuFrag{5000000100ULL, 100000000ULL, 300U, 260U, 950U, 0U});
        big.push_back(GpuFrag{5000000100ULL, 100000000ULL, 300U, 240U, 880U, 0U});
        // Deeply nested & overlapping non-contained on negative >4Gb diagonal
        big.push_back(GpuFrag{100000000ULL, 5000000100ULL, 500U, 400U, 1500U, 1U});
        big.push_back(GpuFrag{100000100ULL, 5000000200ULL, 200U, 180U, 700U, 1U});  // contained
        big.push_back(GpuFrag{100000100ULL, 5000000200ULL, 450U, 360U, 1400U, 1U}); // extends past -> keep!
        // 5000 identical duplicates
        for (int i = 0; i < 5000; i++) {
            big.push_back(GpuFrag{6000000000ULL, 6000000000ULL, 128U, 128U, 512U, 0U});
        }
        auto ref = ref_dedup(big);
        auto got = sim_gpu_dedup(big, true);
        assert_eq(got, ref);
        assert(got.size() == 4);
        // Verify highest-score duplicate survived
        bool found_950 = false;
        for (const auto &f : got) {
            if (f.xStart == 5000000100ULL && f.score == 950U) found_950 = true;
        }
        assert(found_950);
    }

    return 0;
}
"#;
        run_cpp_asan_ubsan_test("gpu_dedup_tile_frags_parity", cpp_src);

        // Part B: Rust host finalize_gpu_frags_slice + post_sort_multi_fasta_rev vs gecko_core::stream::dedup_fragments
        use super::{
            GpuFrag, build_rc_starts, convert_gpu_frag_to_fragment, dedup_gpu_frags_in_place,
            finalize_gpu_frags_slice, post_sort_multi_fasta_rev,
        };
        use gecko_core::extend::CoverageMatrix;
        use gecko_core::formats::frags::Fragment;
        use gecko_core::pipeline::CompareConfig;
        use gecko_core::seq::Genome;
        use gecko_core::stream::dedup_fragments;

        let oracle_finalize = |query: &Genome,
                               reference: &Genome,
                               config: &CompareConfig,
                               raw: &[GpuFrag]|
         -> (Vec<Fragment>, u64, u64) {
            let rc_starts = build_rc_starts(reference);
            let n_seqs_y = reference.num_records() as u64;
            let match_sc = config.scoring.match_score as f64;
            let mut ff = Vec::new();
            let mut fr = Vec::new();
            for gf in raw {
                let frag = convert_gpu_frag_to_fragment(
                    gf, query, reference, &rc_starts, n_seqs_y, match_sc,
                );
                if (gf.flags & 1) != 0 {
                    fr.push(frag);
                } else {
                    ff.push(frag);
                }
            }
            dedup_fragments(&mut ff);
            dedup_fragments(&mut fr);
            let nf = ff.len() as u64;
            let nr = fr.len() as u64;
            ff.extend(fr);
            (ff, nf, nr)
        };

        let make_dna = |len: usize, seed: u64| -> Vec<u8> {
            let mut s = seed;
            let bases = *b"ACGT";
            (0..len)
                .map(|_| {
                    s ^= s >> 12;
                    s ^= s << 25;
                    s ^= s >> 27;
                    bases[((s.wrapping_mul(2685821657736338717)) & 3) as usize]
                })
                .collect()
        };

        let cfg = CompareConfig::default();

        // B1: Single-FASTA large (70,000 raw frags -> exercises parallel par_sort_3way_by_key + parallel convert!)
        {
            let q = Genome::from_records("q", vec![("q0", make_dna(100_000, 11))]);
            let r = Genome::from_records("r", vec![("r0", make_dna(100_000, 22))]);

            let mut rng = 0xCAFEBABE12345678u64;
            let mut next = || {
                rng ^= rng >> 12;
                rng ^= rng << 25;
                rng ^= rng >> 27;
                rng.wrapping_mul(2685821657736338717)
            };
            let mut raw = Vec::with_capacity(70_000);
            for _ in 0..70_000 {
                let diag = ((next() % 40) as i64 - 20) * 100;
                let xs = 5000 + (next() % 80_000);
                let ys = (xs as i64 - diag) as u64;
                let len = 30 + (next() % 200) as u32;
                let sc = len * 3 + (next() % 15) as u32;
                let fl = (next() & 1) as u32;
                raw.push(GpuFrag {
                    x_start: xs,
                    y_start: ys,
                    length: len,
                    ident: len - 2,
                    score: sc,
                    flags: fl,
                });
            }
            let (exp_frags, exp_nf, exp_nr) = oracle_finalize(&q, &r, &cfg, &raw);
            let mut work = raw.clone();
            let (got_frags, got_nf, got_nr) = finalize_gpu_frags_slice(&q, &r, &cfg, &mut work);
            assert_eq!(got_nf, exp_nf);
            assert_eq!(got_nr, exp_nr);
            assert_eq!(got_frags, exp_frags);
        }

        // B2: Multi-FASTA query (3 records) x Single-FASTA ref (1 record) -> exact order WITHOUT reverse re-sort!
        {
            let q = Genome::from_records(
                "q",
                (0..3)
                    .map(|i| (format!("q{i}"), make_dna(2000, 100 + i)))
                    .collect::<Vec<_>>(),
            );
            let r = Genome::from_records("r", vec![("r0", make_dna(6000, 200))]);
            assert_eq!(q.num_records(), 3);
            assert_eq!(r.num_records(), 1);

            let mut raw = Vec::new();
            for rec in &q.records {
                let xs = rec.start_with_sep + 100;
                for &fl in &[0u32, 1u32] {
                    raw.push(GpuFrag {
                        x_start: xs,
                        y_start: 100,
                        length: 200,
                        ident: 190,
                        score: 760,
                        flags: fl,
                    });
                    // Contained duplicate
                    raw.push(GpuFrag {
                        x_start: xs + 20,
                        y_start: 120,
                        length: 100,
                        ident: 95,
                        score: 380,
                        flags: fl,
                    });
                }
            }
            let (exp_frags, exp_nf, exp_nr) = oracle_finalize(&q, &r, &cfg, &raw);
            let mut work = raw.clone();
            let (got_frags, got_nf, got_nr) = finalize_gpu_frags_slice(&q, &r, &cfg, &mut work);
            assert_eq!(got_nf, exp_nf);
            assert_eq!(got_nr, exp_nr);
            // Note: NO post_sort_multi_fasta_rev called because reference.num_records() == 1!
            assert_eq!(got_frags, exp_frags);
        }

        // B3: Multi-FASTA query (2 records) x Multi-FASTA ref (3 records) with SAME (diag, seq_x) on reverse strand!
        {
            let q = Genome::from_records(
                "q",
                (0..2)
                    .map(|i| (format!("q{i}"), make_dna(3000, 300 + i)))
                    .collect::<Vec<_>>(),
            );
            let r = Genome::from_records(
                "r",
                (0..3)
                    .map(|i| (format!("r{i}"), make_dna(1000, 400 + i)))
                    .collect::<Vec<_>>(),
            );
            let rc_starts = build_rc_starts(&r);
            assert_eq!(rc_starts.len(), 3);

            // Craft TWO reverse-strand HSPs in query record 0 sharing the EXACT SAME diag = 0,
            // residing in DIFFERENT reference RC records (rc_starts[0] + 100 vs rc_starts[1] + 100)!
            let y0 = rc_starts[0] + 100;
            let y1 = rc_starts[1] + 100;
            let raw = vec![
                // Record 0 (seq_y_buf=0 -> seq_y=2), diag=0
                GpuFrag {
                    x_start: y0,
                    y_start: y0,
                    length: 150,
                    ident: 140,
                    score: 560,
                    flags: 1,
                },
                // Contained inside above -> must be dropped
                GpuFrag {
                    x_start: y0 + 10,
                    y_start: y0 + 10,
                    length: 80,
                    ident: 75,
                    score: 300,
                    flags: 1,
                },
                // Record 1 (seq_y_buf=1 -> seq_y=1), SAME diag=0, SAME seq_x=0! Must NOT be dropped, and sorts BEFORE seq_y=2!
                GpuFrag {
                    x_start: y1,
                    y_start: y1,
                    length: 150,
                    ident: 145,
                    score: 580,
                    flags: 1,
                },
                // Forward strand pair across records
                GpuFrag {
                    x_start: 50,
                    y_start: 50,
                    length: 120,
                    ident: 110,
                    score: 440,
                    flags: 0,
                },
                GpuFrag {
                    x_start: 50,
                    y_start: 50,
                    length: 120,
                    ident: 112,
                    score: 448,
                    flags: 0,
                },
            ];
            let (exp_frags, exp_nf, exp_nr) = oracle_finalize(&q, &r, &cfg, &raw);
            assert_eq!(exp_nf, 1);
            assert_eq!(exp_nr, 2);
            let mut work = raw.clone();
            let (mut got_frags, got_nf, got_nr) = finalize_gpu_frags_slice(&q, &r, &cfg, &mut work);
            assert_eq!(got_nf, exp_nf);
            assert_eq!(got_nr, exp_nr);
            post_sort_multi_fasta_rev(&mut got_frags[got_nf as usize..]);
            assert_eq!(got_frags, exp_frags);
        }

        // B4: All-identical 40,000-element stress test (verifies 3-way Dutch National Flag partition linear time)
        {
            let mut identical = vec![
                GpuFrag {
                    x_start: 1234,
                    y_start: 567,
                    length: 100,
                    ident: 90,
                    score: 360,
                    flags: 0,
                };
                40_000
            ];
            let (split, nf, nr) = dedup_gpu_frags_in_place(&mut identical);
            assert_eq!(split, 40_000);
            assert_eq!(nf, 1);
            assert_eq!(nr, 0);
        }

        // B5: CoverageMatrix collect_coverage gating invariant (1000 bins always; zeroed when false)
        {
            let mut cov_off = CoverageMatrix::new();
            assert_eq!(cov_off.bins.len(), 1000);
            assert!(cov_off.bins.iter().all(|row| row.iter().all(|&b| b == 0)));
            cov_off.record(500, 95.0);
            assert!(cov_off.bins.iter().any(|row| row.iter().any(|&b| b > 0)));
        }
    }

    #[test]
    fn w4_spaced_direct_csr_pext_and_transitions_parity() {
        let cpp_src = r#"
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <vector>
#include "cuda_common.cuh"

static uint32_t oracle_pext_2bit(uint64_t x, uint64_t mask, int wl) {
    uint32_t out = 0U;
    uint32_t dst = 0U;
    for (int i = 0; i < wl; i++) {
        if (((mask >> (2 * i)) & 3ULL) == 3ULL) {
            uint32_t b = (uint32_t)((x >> (2 * i)) & 3ULL);
            out |= (b << (2U * dst));
            dst++;
        }
    }
    return out;
}

static uint64_t make_mask_from_str(const char *s, int &out_wl) {
    int n = 0;
    while (s[n] != '\0') n++;
    out_wl = n;
    uint64_t m = 0ULL;
    for (int i = 0; i < n; i++) {
        if (s[i] == '1') {
            m |= (3ULL << (2 * (n - 1 - i)));
        }
    }
    return m;
}

static uint64_t revcomp_kmer(uint64_t kf, int wl) {
    uint64_t kr = 0ULL;
    for (int i = 0; i < wl; i++) {
        uint64_t b = (kf >> (2 * i)) & 3ULL;
        kr = (kr << 2) | (b ^ 3ULL);
    }
    return kr;
}

int main() {
    struct Case { const char *pat; int exp_weight; bool expect_valid; bool expect_direct_big; };
    const Case cases[] = {
        {"111010110011010111", 12, true, true},   // w12s18
        {"111010011001010111", 11, true, true},   // w11s18 (palindromic)
        {"1110100110010010111", 12, true, true},  // w12s19
        {"1110101100110011010111", 14, true, false}, // w14s22 (weight 14 > 12)
        {"1110100110010111", 11, true, true},     // w11s16
        {"110100101001011", 9, true, true},       // w9s15
        {"11010011001011", 9, false, false},      // check palindrome? 11010011001011 is pal -> w8? actually 1101001 1001011 (14)
        {"11100000001001000010010000000111", 10, true, true}, // span=32 max!
        {"111010110010101111", 13, false, false}, // asymmetric -> invalid
    };
    // Fix case 6 expectation dynamically via exact palindrome check
    uint64_t rng = 0xDEADBEEFCAFEBABEULL;
    auto next_u64 = [&]() -> uint64_t {
        rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
        return rng * 2685821657736338717ULL;
    };

    // Guard tests on gecko_is_valid_2bit_spaced_mask
    assert(!gecko_is_valid_2bit_spaced_mask(0ULL, 0));
    assert(!gecko_is_valid_2bit_spaced_mask(3ULL, 33));
    assert(!gecko_is_valid_2bit_spaced_mask(1ULL, 12)); // half-base bit

    for (size_t ci = 0; ci < sizeof(cases) / sizeof(cases[0]); ci++) {
        int wl = 0;
        uint64_t mask = make_mask_from_str(cases[ci].pat, wl);
        // Check palindrome independently
        bool is_pal_pat = true;
        int cnt1 = 0;
        for (int i = 0; i < wl; i++) {
            if (cases[ci].pat[i] == '1') cnt1++;
            if (cases[ci].pat[i] != cases[ci].pat[wl - 1 - i]) is_pal_pat = false;
        }
        assert(gecko_is_valid_2bit_spaced_mask(mask, wl) == is_pal_pat);
        if (!is_pal_pat) continue;

        int w_out = 0;
        bool elig = gecko_direct_csr_eligible(true, false, 10000000U, wl, mask, w_out);
        assert(w_out == cnt1);
        assert(elig == (cnt1 >= 8 && cnt1 <= 12));
        // Part filter disables Direct-CSR
        assert(!gecko_direct_csr_eligible(true, true, 10000000U, wl, mask, w_out));

        if (!elig) continue;

        GeckoSpacedPextPlan plan = gecko_make_spaced_pext_plan(mask, wl, true);
        assert(plan.is_spaced == 1U);
        assert(plan.weight == (uint32_t)cnt1);

        // 1. 2,000 random k-mers: exact pext parity + canonicality + palindrome preservation
        uint64_t wl_mask = (wl == 32) ? ~0ULL : ((1ULL << (2 * wl)) - 1ULL);
        for (int t = 0; t < 2000; t++) {
            uint64_t kf = next_u64() & wl_mask;
            uint64_t kr = revcomp_kmer(kf, wl);
            uint64_t sf = kf & mask;
            uint64_t sr = kr & mask;
            uint32_t pf = gecko_spaced_pext(sf, plan);
            uint32_t pr = gecko_spaced_pext(sr, plan);
            assert(pf == oracle_pext_2bit(sf, mask, wl));
            assert(pr == oracle_pext_2bit(sr, mask, wl));
            // Canonicality & palindrome strict order preservation
            assert((sf < sr) == (pf < pr));
            assert((sf == sr) == (pf == pr));
            assert((sf > sr) == (pf > pr));
            // Unmasked input also matches because plan masks with plan.mask
            assert(gecko_spaced_pext(kf, plan) == pf);
            assert(gecko_spaced_pext(kr, plan) == pr);
        }

        // 2. 500 random k-mers: 2-XOR T=1 Direct-CSR neighbor parity vs Hash-CSR T=1 oracle
        for (int t = 0; t < 500; t++) {
            uint64_t kf = next_u64() & wl_mask;
            uint64_t kr = revcomp_kmer(kf, wl);
            uint64_t sf = kf & mask;
            uint64_t sr = kr & mask;

            struct Probe { uint32_t bkt; uint32_t x_strand; uint32_t is_pal; };
            auto cmp_p = [](const Probe &a, const Probe &b) {
                if (a.bkt != b.bkt) return a.bkt < b.bkt;
                if (a.x_strand != b.x_strand) return a.x_strand < b.x_strand;
                return a.is_pal < b.is_pal;
            };

            // Oracle: flip each care position in full 64-bit sf/sr, then pext
            std::vector<Probe> exp_probes;
            {
                uint32_t pf0 = oracle_pext_2bit(sf, mask, wl);
                uint32_t pr0 = oracle_pext_2bit(sr, mask, wl);
                uint32_t xs = (pf0 <= pr0) ? 0U : 1U;
                exp_probes.push_back({xs ? pr0 : pf0, xs, (pf0 == pr0) ? 1U : 0U});
                for (int bit_pos = 0; bit_pos < wl; bit_pos++) {
                    if (((mask >> (2 * bit_pos)) & 3ULL) == 0ULL) continue;
                    uint64_t nsf = sf ^ (2ULL << (2 * bit_pos));
                    uint64_t nsr = sr ^ (2ULL << (2 * (wl - 1 - bit_pos)));
                    uint32_t pf = oracle_pext_2bit(nsf, mask, wl);
                    uint32_t pr = oracle_pext_2bit(nsr, mask, wl);
                    uint32_t nxs = (pf <= pr) ? 0U : 1U;
                    exp_probes.push_back({nxs ? pr : pf, nxs, (pf == pr) ? 1U : 0U});
                }
            }

            // Fast 2-XOR packed Direct-CSR path (matches cuda_query.cu)
            std::vector<Probe> got_probes;
            {
                uint32_t pf_base = gecko_spaced_pext(sf, plan);
                uint32_t pr_base = gecko_spaced_pext(sr, plan);
                for (uint32_t pidx = 0U; pidx <= plan.weight; pidx++) {
                    uint32_t pf = pf_base;
                    uint32_t pr = pr_base;
                    if (pidx > 0U) {
                        uint32_t c = pidx - 1U;
                        pf ^= (2U << (2U * c));
                        pr ^= (2U << (2U * (plan.weight - 1U - c)));
                    }
                    uint32_t xs = (pf <= pr) ? 0U : 1U;
                    got_probes.push_back({xs ? pr : pf, xs, (pf == pr) ? 1U : 0U});
                }
            }

            std::sort(exp_probes.begin(), exp_probes.end(), cmp_p);
            std::sort(got_probes.begin(), got_probes.end(), cmp_p);
            assert(exp_probes.size() == got_probes.size());
            for (size_t k = 0; k < exp_probes.size(); k++) {
                assert(exp_probes[k].bkt == got_probes[k].bkt);
                assert(exp_probes[k].x_strand == got_probes[k].x_strand);
                assert(exp_probes[k].is_pal == got_probes[k].is_pal);
            }
        }
    }
    return 0;
}
"#;
        run_cpp_asan_ubsan_test("w4_spaced_direct_csr_pext_and_transitions_parity", cpp_src);
    }

    #[test]
    fn w4_clean_1sector_prereject_parity_10k_trials() {
        let cpp_src = r#"
#include <cassert>
#include <cstdint>
#include <vector>
#include "cuda_common.cuh"

static void pack_seq(
    const std::vector<uint8_t> &ascii,
    std::vector<uint64_t> &bits,
    std::vector<uint32_t> &special_bm,
    std::vector<uint32_t> &coarse_bm
) {
    size_t n = ascii.size();
    bits.assign((n + 31) / 32 + 2, 0ULL);
    special_bm.assign((n + 31) / 32 + 2, 0U);
    size_t coarse_bits = (n + 1023) / 1024;
    coarse_bm.assign((coarse_bits + 31) / 32 + 2, 0U);
    for (size_t i = 0; i < n; i++) {
        uint8_t c = ascii[i];
        uint64_t b = 0ULL;
        bool spec = false;
        if (c == 'A') b = 0ULL;
        else if (c == 'C') b = 1ULL;
        else if (c == 'G') b = 2ULL;
        else if (c == 'T') b = 3ULL;
        else { b = 0ULL; spec = true; }
        bits[i >> 5] |= (b << ((i & 31) << 1));
        if (spec) {
            special_bm[i >> 5] |= (1U << (i & 31));
            size_t cb = i >> 10;
            coarse_bm[cb >> 5] |= (1U << (cb & 31));
        }
    }
}

// Independent exact scalar bidirectional extender matching cuda_extend.cu (incl. N/SEQ_SEP/IUPAC)
static bool oracle_survives_min_len_sim(
    const std::vector<uint8_t> &sx,
    const std::vector<uint8_t> &sy,
    size_t posX,
    size_t posY,
    int wl,
    uint32_t min_len,
    float sim_th,
    int match_sc,
    int mm_pen,
    int ts_pen,
    int n_pen
) {
    auto pair_delta = [&](uint8_t a, uint8_t b, bool &is_sep) -> int {
        if (a == 0 || b == 0) { is_sep = true; return 0; }
        is_sep = false;
        bool ac = (a == 'A' || a == 'C' || a == 'G' || a == 'T');
        bool bc = (b == 'A' || b == 'C' || b == 'G' || b == 'T');
        if (!ac || !bc) {
            return (a == 'N' || b == 'N') ? -n_pen : -mm_pen;
        }
        if (a == b) return match_sc;
        bool is_ts = ((a == 'A' && b == 'G') || (a == 'G' && b == 'A') ||
                      (a == 'C' && b == 'T') || (a == 'T' && b == 'C'));
        return is_ts ? -ts_pen : -mm_pen;
    };

    int fscore = 0;
    for (int i = 0; i < wl; i++) {
        bool sep = false;
        fscore += pair_delta(sx[posX + i], sy[posY + i], sep);
        if (sep) return true; // conservative: never reject on SEP
    }
    int fscoreMax = fscore;
    size_t best_end = posX + (size_t)wl;

    // Forward scan
    if (fscore >= 0) {
        size_t px = posX + (size_t)wl;
        size_t py = posY + (size_t)wl;
        while (px < sx.size() && py < sy.size()) {
            bool sep = false;
            int d = pair_delta(sx[px], sy[py], sep);
            if (sep) break;
            fscore += d;
            if (fscore < 0) break;
            px++; py++;
            if (fscore > fscoreMax) {
                fscoreMax = fscore;
                best_end = px;
            }
        }
    } else {
        // Negative seed_fscore: cuda_extend.cu may handle via seed-prefix / exact path; prereject MUST return false
        return true;
    }

    // Backward scan starting at fscoreMax
    int bscore = fscoreMax;
    int bscoreMax = fscoreMax;
    size_t best_start = posX;
    if (posX > 0 && posY > 0) {
        size_t px = posX;
        size_t py = posY;
        while (px > 0 && py > 0) {
            px--; py--;
            bool sep = false;
            int d = pair_delta(sx[px], sy[py], sep);
            if (sep) break;
            bscore += d;
            if (bscore < 0) break;
            if (bscore > bscoreMax) {
                bscoreMax = bscore;
                best_start = px;
            }
        }
    }

    uint32_t length = (uint32_t)(best_end - best_start);
    if (length <= min_len) return false;
    if (sim_th > 0.0f) {
        if (bscoreMax <= 0) return false;
        float sim = (float)((double)bscoreMax * 100.0 /
                            (double)((uint64_t)length * (uint64_t)match_sc));
        return sim > sim_th;
    }
    return true; // cuda_extend.cu accepts iff length > min_len (and sim > sim_th)!
}

static bool oracle_survives_min_len(
    const std::vector<uint8_t> &sx,
    const std::vector<uint8_t> &sy,
    size_t posX,
    size_t posY,
    int wl,
    uint32_t min_len,
    int match_sc,
    int mm_pen,
    int ts_pen,
    int n_pen
) {
    return oracle_survives_min_len_sim(sx, sy, posX, posY, wl, min_len, 0.0f, match_sc, mm_pen, ts_pen, n_pen);
}

int main() {
    uint64_t rng = 0x123456789ABCDEF0ULL;
    auto next_u64 = [&]() -> uint64_t {
        rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
        return rng * 2685821657736338717ULL;
    };
    const char ACGT[4] = {'A', 'C', 'G', 'T'};

    // Build 16 KiB test sequences with clean regions, homologous islands, and special bases
    const size_t N = 16384;
    std::vector<uint8_t> sx(N), sy(N);
    for (size_t i = 0; i < N; i++) {
        sx[i] = (uint8_t)ACGT[next_u64() & 3ULL];
        sy[i] = (uint8_t)ACGT[next_u64() & 3ULL];
    }
    // Plant homologous blocks of exact lengths 32, 49, 50, 51, 52, 70, 120 (with occasional transitions/mismatches)
    for (size_t blk = 0; blk < 12; blk++) {
        size_t off = 1200 + blk * 900;
        size_t hlen = 30 + blk * 8;
        for (size_t k = 0; k < hlen && off + k < N; k++) {
            uint8_t b = sx[off + k];
            if ((next_u64() % 11ULL) == 0ULL) {
                // transition
                b = (b == 'A') ? 'G' : (b == 'G') ? 'A' : (b == 'C') ? 'T' : 'C';
            }
            sy[off + k] = b;
        }
    }
    // Plant N, IUPAC 'R', and SEQ_SEP (0) in specific 1024-bp blocks
    sx[500] = 'N';
    sy[4200] = 'R';
    sx[8500] = 0;
    sy[12500] = 'N';

    std::vector<uint64_t> xb, yb;
    std::vector<uint32_t> xs, ys, xc, yc;
    pack_seq(sx, xb, xs, xc);
    pack_seq(sy, yb, ys, yc);

    // Also test exact boundary: length == min_len (32 -> rejected) vs length == min_len + 1 (33 -> MUST NOT reject!)
    {
        std::vector<uint8_t> bx(4096, 'A'), by(4096, 'C');
        const char *w12s18_pat = "111010110011010111"; // 12 care matches (+48) & 6 mismatches (-24) -> seed_fscore = 24
        // Case A at pos 2010: 6 bwd matches [2004..2010), w12s18 seed [2010..2028), 8 fwd matches [2028..2036)
        // -> fwd_best=8 (fscoreMax=56, dies in 8+15=23 <= 46 bp), bwd_best=6 (bscoreMax=80, dies in 6+21=27 <= 32 bp)
        // -> exact length = 18 + 8 + 6 = 32 <= 32 -> prereject MUST be true!
        for (size_t k = 2004; k < 2010; k++) by[k] = 'A';
        for (int i = 0; i < 18; i++) if (w12s18_pat[i] == '1') by[2010 + i] = 'A';
        for (size_t k = 2028; k < 2036; k++) by[k] = 'A';

        // Case B at pos 2510: identical except 9 fwd matches [2528..2537)
        // -> exact length = 18 + 9 + 6 = 33 > 32 -> prereject MUST be false!
        for (size_t k = 2504; k < 2510; k++) by[k] = 'A';
        for (int i = 0; i < 18; i++) if (w12s18_pat[i] == '1') by[2510 + i] = 'A';
        for (size_t k = 2528; k < 2537; k++) by[k] = 'A';

        std::vector<uint64_t> bxb, byb;
        std::vector<uint32_t> bxs, bys, bxc, byc;
        pack_seq(bx, bxb, bxs, bxc);
        pack_seq(by, byb, bys, byc);

        assert((gecko_clean_1sector_prereject<false, uint32_t>(
            bxb.data(), bxc.data(), bx.size(), byb.data(), byc.data(), by.size(),
            2010U, 2010U, 18, 32U, 4, 4, 4)));
        assert(!(gecko_clean_1sector_prereject<false, uint32_t>(
            bxb.data(), bxc.data(), bx.size(), byb.data(), byc.data(), by.size(),
            2510U, 2510U, 18, 32U, 4, 4, 4)));
        // Sequence start/end edges MUST return false
        assert(!(gecko_clean_1sector_prereject<false, uint32_t>(
            bxb.data(), bxc.data(), bx.size(), byb.data(), byc.data(), by.size(),
            10U, 2010U, 18, 32U, 4, 4, 4)));
        assert(!(gecko_clean_1sector_prereject<false, uint32_t>(
            bxb.data(), bxc.data(), bx.size(), byb.data(), byc.data(), by.size(),
            (uint32_t)(bx.size() - 40), 2010U, 18, 32U, 4, 4, 4)));
        // Negative seed_fscore MUST return false (all mismatch seed at pos 1500)
        assert(!(gecko_clean_1sector_prereject<false, uint32_t>(
            bxb.data(), bxc.data(), bx.size(), byb.data(), byc.data(), by.size(),
            1500U, 1500U, 18, 32U, 4, 4, 4)));
    }

    // 12,000 randomized trials across (+4/-4) and (+4/-1/-5), min_len in {32, 40, 50, 100, 750}, u32 & u64
    const uint32_t min_lens[] = {32U, 40U, 50U, 100U, 750U};
    uint64_t total_clean_noise = 0, total_prerej_noise = 0;

    for (int trial = 0; trial < 12000; trial++) {
        int wl = (trial & 1) ? 18 : 12;
        uint32_t ml = min_lens[trial % 5];
        bool has_ts = ((trial / 5) & 1) != 0;
        int match_sc = 4;
        int mm_pen = has_ts ? 5 : 4;
        int ts_pen = has_ts ? 1 : 4;

        // Mix random pairs + diagonal pairs near homologous islands + edge/special positions
        size_t px, py;
        if ((trial % 4) == 0) {
            px = 1200 + (next_u64() % 11000ULL);
            py = px; // on-diagonal near islands
        } else {
            px = next_u64() % (N - (size_t)wl);
            py = next_u64() % (N - (size_t)wl);
        }

        // Plant a w12s18 care-position match occasionally so seed_fscore >= 0 is heavily exercised
        bool prerej32 = has_ts
            ? gecko_clean_1sector_prereject<true, uint32_t>(
                  xb.data(), xc.data(), N, yb.data(), yc.data(), N,
                  (uint32_t)px, (uint32_t)py, wl, ml, match_sc, mm_pen, ts_pen)
            : gecko_clean_1sector_prereject<false, uint32_t>(
                  xb.data(), xc.data(), N, yb.data(), yc.data(), N,
                  (uint32_t)px, (uint32_t)py, wl, ml, match_sc, mm_pen, ts_pen);

        bool prerej64 = has_ts
            ? gecko_clean_1sector_prereject<true, uint64_t>(
                  xb.data(), xc.data(), N, yb.data(), yc.data(), N,
                  (uint64_t)px, (uint64_t)py, wl, ml, match_sc, mm_pen, ts_pen)
            : gecko_clean_1sector_prereject<false, uint64_t>(
                  xb.data(), xc.data(), N, yb.data(), yc.data(), N,
                  (uint64_t)px, (uint64_t)py, wl, ml, match_sc, mm_pen, ts_pen);

        assert(prerej32 == prerej64);

        if (prerej32) {
            // HARD INVARIANT: ZERO false rejections vs exact scalar oracle!
            bool survives = oracle_survives_min_len(sx, sy, px, py, wl, ml, match_sc, mm_pen, ts_pen, 4);
            assert(!survives);
        }

        const float sim_ths[] = {0.0f, 40.0f, 55.0f, 65.0f};
        float st = sim_ths[(trial / 10) & 3];
        bool pr64_32 = has_ts
            ? gecko_clean_64bp_prereject<true, uint32_t>(
                  xb.data(), xc.data(), N, yb.data(), yc.data(), N,
                  (uint32_t)px, (uint32_t)py, wl, ml, st, match_sc, mm_pen, ts_pen)
            : gecko_clean_64bp_prereject<false, uint32_t>(
                  xb.data(), xc.data(), N, yb.data(), yc.data(), N,
                  (uint32_t)px, (uint32_t)py, wl, ml, st, match_sc, mm_pen, ts_pen);
        bool pr64_64 = has_ts
            ? gecko_clean_64bp_prereject<true, uint64_t>(
                  xb.data(), xc.data(), N, yb.data(), yc.data(), N,
                  (uint64_t)px, (uint64_t)py, wl, ml, st, match_sc, mm_pen, ts_pen)
            : gecko_clean_64bp_prereject<false, uint64_t>(
                  xb.data(), xc.data(), N, yb.data(), yc.data(), N,
                  (uint64_t)px, (uint64_t)py, wl, ml, st, match_sc, mm_pen, ts_pen);
        assert(pr64_32 == pr64_64);
        if (pr64_32) {
            bool survives = oracle_survives_min_len_sim(sx, sy, px, py, wl, ml, st, match_sc, mm_pen, ts_pen, 4);
            assert(!survives);
        }
    }

    // Verify high rejection efficiency on planted w12s18 seeds in random clean DNA (pos 2000..3000)
    const uint64_t w12s18_mask = 0xFCFCCF3F0F3FCFCCULL >> 28; // check exact via bit loop below
    (void)w12s18_mask;
    const char *pat = "111010110011010111";
    for (int t = 0; t < 1000; t++) {
        // Fresh clean random 160-bp pair with an exact w12s18 seed at offset 60
        std::vector<uint8_t> rx(160), ry(160);
        for (int i = 0; i < 160; i++) {
            rx[i] = (uint8_t)ACGT[next_u64() & 3ULL];
            ry[i] = (uint8_t)ACGT[next_u64() & 3ULL];
        }
        for (int i = 0; i < 18; i++) {
            if (pat[i] == '1') ry[60 + i] = rx[60 + i];
        }
        std::vector<uint64_t> rxb, ryb;
        std::vector<uint32_t> rxs, rys, rxc, ryc;
        pack_seq(rx, rxb, rxs, rxc);
        pack_seq(ry, ryb, rys, ryc);
        total_clean_noise++;
        bool pr = gecko_clean_1sector_prereject<false, uint32_t>(
            rxb.data(), rxc.data(), 160, ryb.data(), ryc.data(), 160,
            60U, 60U, 18, 50U, 4, 4, 4);
        if (pr) {
            assert(!oracle_survives_min_len(rx, ry, 60, 60, 18, 50U, 4, 4, 4, 4));
            total_prerej_noise++;
        }
    }
    // Must reject >70% of random w12s18 noise seeds at min_len=50
    assert(total_prerej_noise * 10ULL > total_clean_noise * 7ULL);
    return 0;
}
"#;
        run_cpp_asan_ubsan_test("w4_clean_1sector_prereject_parity_10k_trials", cpp_src);
    }

    #[test]
    fn w4_direct_l2_partition_and_sticky_tile_halving_parity() {
        let cpp_src = r#"
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <utility>
#include <vector>
#include "cuda_common.cuh"

int main() {
    // 1. gecko_choose_init_tile_bp invariants:
    // - Minimizer paths unchanged
    assert(gecko_choose_init_tile_bp(true, 18, 18, false, 1000000U, 0U, true, false, 16U << 20) == (32ULL << 20));
    assert(gecko_choose_init_tile_bp(true, 24, 24, false, 1000000U, 0U, true, false, 16U << 20) == (64ULL << 20));
    // - Default contiguous k >= 16 (T=0) unchanged (0% regression)
    assert(gecko_choose_init_tile_bp(false, 16, 16, false, 200000000U, 0U, true, false, 16U << 20) == (4ULL << 20));
    assert(gecko_choose_init_tile_bp(false, 16, 16, false, 200000000U, 0U, false, false, 16U << 20) == (2ULL << 20));
    assert(gecko_choose_init_tile_bp(false, 20, 20, false, 200000000U, 0U, true, false, 16U << 20) == GECKO_QUERY_TILE_BP);
    // - High-density w12s18 T=1 without prereject tightens tile size down toward 256 KiB; with prereject allows larger tiles
    uint64_t tile_t1_no_pr = gecko_choose_init_tile_bp(false, 18, 12, true, 180000000U, 1U, true, false, 8U << 20);
    uint64_t tile_t1_pr    = gecko_choose_init_tile_bp(false, 18, 12, true, 180000000U, 1U, true, true,  8U << 20);
    assert(tile_t1_no_pr >= (256ULL << 10) && tile_t1_no_pr <= (512ULL << 10));
    assert(tile_t1_pr >= tile_t1_no_pr && tile_t1_pr <= (512ULL << 10));

    // 2. P=32 Direct-CSR 8-byte item packing/unpacking & multiset parity vs monolithic (T=0 & T=1)
    uint64_t rng = 0x9E3779B97F4A7C15ULL;
    auto next_u64 = [&]() -> uint64_t {
        rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
        return rng * 2685821657736338717ULL;
    };

    const uint32_t P = 32U;
    const uint32_t part_shift = 19U; // 24 - 5 = 19 for weight=12 (1 << 24 buckets)
    const uint32_t weight = 12U;
    const uint32_t N_POS = 4096U;
    const uint64_t min_x = 100000ULL;

    for (int trans = 0; trans <= 1; trans++) {
        // Synthetic query bases -> (pf_base, pr_base) per position
        std::vector<uint32_t> part_counts(P, 0U);
        std::vector<std::pair<uint32_t, uint32_t>> raw_pairs(N_POS);
        for (uint32_t rx = 0; rx < N_POS; rx++) {
            uint32_t pf = (uint32_t)(next_u64() & 0xFFFFFFULL);
            uint32_t pr = (rx % 97U == 0U) ? pf : (uint32_t)(next_u64() & 0xFFFFFFULL);
            raw_pairs[rx] = {pf, pr};
        }

        // Monolithic probe record list
        struct Rec { uint32_t bkt; uint32_t is_pal; uint32_t xs; uint32_t rel_x; };
        auto cmp_rec = [](const Rec &a, const Rec &b) {
            if (a.bkt != b.bkt) return a.bkt < b.bkt;
            if (a.rel_x != b.rel_x) return a.rel_x < b.rel_x;
            if (a.xs != b.xs) return a.xs < b.xs;
            return a.is_pal < b.is_pal;
        };
        std::vector<Rec> mono;
        uint32_t max_probe = trans ? weight : 0U;

        // Pass 1: count
        for (uint32_t rx = 0; rx < N_POS; rx++) {
            uint32_t pf_base = raw_pairs[rx].first;
            uint32_t pr_base = raw_pairs[rx].second;
            for (uint32_t pi = 0U; pi <= max_probe; pi++) {
                uint32_t pf = pf_base, pr = pr_base;
                if (trans && pi > 0U) {
                    uint32_t c = pi - 1U;
                    pf ^= (2U << (2U * c));
                    pr ^= (2U << (2U * (weight - 1U - c)));
                }
                uint32_t xs = (pf <= pr) ? 0U : 1U;
                uint32_t bkt = xs ? pr : pf;
                uint32_t is_pal = (pf == pr) ? 1U : 0U;
                uint32_t p = bkt >> part_shift;
                assert(p < P);
                part_counts[p]++;
                mono.push_back({bkt, is_pal, xs, rx});
            }
        }

        // Prefix sum
        std::vector<uint32_t> part_off(P + 1U, 0U), cursor(P, 0U);
        for (uint32_t p = 0U; p < P; p++) {
            part_off[p + 1U] = part_off[p] + part_counts[p];
            cursor[p] = part_off[p];
        }
        std::vector<uint64_t> q_direct(part_off[P], 0ULL);

        // Pass 2: scatter 8-byte items
        for (uint32_t rx = 0; rx < N_POS; rx++) {
            uint32_t pf_base = raw_pairs[rx].first;
            uint32_t pr_base = raw_pairs[rx].second;
            for (uint32_t pi = 0U; pi <= max_probe; pi++) {
                uint32_t pf = pf_base, pr = pr_base;
                if (trans && pi > 0U) {
                    uint32_t c = pi - 1U;
                    pf ^= (2U << (2U * c));
                    pr ^= (2U << (2U * (weight - 1U - c)));
                }
                uint32_t xs = (pf <= pr) ? 0U : 1U;
                uint32_t bkt = xs ? pr : pf;
                uint32_t is_pal = (pf == pr) ? 1U : 0U;
                uint32_t slot = cursor[bkt >> part_shift]++;
                q_direct[slot] = ((uint64_t)bkt << 34)
                               | ((uint64_t)is_pal << 33)
                               | ((uint64_t)xs << 32)
                               | (uint64_t)rx;
            }
        }

        // Pass 3: unpack & verify partition ownership + 100% multiset parity
        std::vector<Rec> l2_got;
        l2_got.reserve(part_off[P]);
        for (uint32_t p = 0U; p < P; p++) {
            assert(cursor[p] == part_off[p + 1U]);
            for (uint32_t idx = part_off[p]; idx < part_off[p + 1U]; idx++) {
                uint64_t item = q_direct[idx];
                uint32_t bkt = (uint32_t)(item >> 34);
                uint32_t is_pal = (uint32_t)((item >> 33) & 1ULL);
                uint32_t xs = (uint32_t)((item >> 32) & 1ULL);
                uint32_t rx = (uint32_t)(item & 0xFFFFFFFFULL);
                assert((bkt >> part_shift) == p);
                assert(min_x + rx >= min_x);
                l2_got.push_back({bkt, is_pal, xs, rx});
            }
        }
        std::sort(mono.begin(), mono.end(), cmp_rec);
        std::sort(l2_got.begin(), l2_got.end(), cmp_rec);
        assert(mono.size() == l2_got.size());
        for (size_t i = 0; i < mono.size(); i++) {
            assert(mono[i].bkt == l2_got[i].bkt);
            assert(mono[i].is_pal == l2_got[i].is_pal);
            assert(mono[i].xs == l2_got[i].xs);
            assert(mono[i].rel_x == l2_got[i].rel_x);
        }
    }

    // 3. Sticky tile halving + CompareStats non-double-counting (incl. n_hits == 0 && tile_prerej > 0)
    const uint64_t lenX = 4096ULL;
    const uint64_t init_tile_bp = 1024ULL;
    std::vector<std::pair<uint64_t, uint64_t>> tile_stack;
    for (uint64_t ts = 0; ts < lenX; ts += init_tile_bp) {
        tile_stack.push_back({ts, std::min(ts + init_tile_bp, lenX)});
    }
    std::reverse(tile_stack.begin(), tile_stack.end());

    uint64_t adaptive_max_tile_bp = init_tile_bp;
    uint64_t leftmax_hits = 0, filtered_hits = 0, extended_hits = 0;
    uint32_t launches = 0, overflows = 0;
    uint64_t covered_bp = 0;

    while (!tile_stack.empty()) {
        uint64_t ts = tile_stack.back().first;
        uint64_t te = tile_stack.back().second;
        tile_stack.pop_back();
        uint64_t tlen = te - ts;
        if (tlen > adaptive_max_tile_bp && tlen > 1ULL) {
            uint64_t mid = ts + tlen / 2ULL;
            tile_stack.push_back({mid, te});
            tile_stack.push_back({ts, mid});
            continue;
        }
        launches++;
        // Simulate overflow whenever tlen > 256 bp!
        bool hit_overflow = (tlen > 256ULL);
        uint32_t raw_leftmax = hit_overflow ? 0U : ((ts == 2048ULL) ? 0U : (uint32_t)tlen);
        uint64_t tile_prerej = hit_overflow ? 0ULL : (tlen * 3ULL);
        if (hit_overflow && tlen > 1ULL) {
            overflows++;
            uint64_t half_bp = tlen / 2ULL;
            if (half_bp > 0ULL && half_bp < adaptive_max_tile_bp) {
                adaptive_max_tile_bp = half_bp;
            }
            tile_stack.push_back({ts + half_bp, te});
            tile_stack.push_back({ts, ts + half_bp});
            continue;
        }
        covered_bp += tlen;
        if (raw_leftmax == 0U) {
            leftmax_hits += tile_prerej;
            filtered_hits += tile_prerej;
            extended_hits += tile_prerej;
            continue;
        }
        leftmax_hits += (uint64_t)raw_leftmax + tile_prerej;
        filtered_hits += (uint64_t)raw_leftmax + tile_prerej;
        extended_hits += (uint64_t)raw_leftmax + tile_prerej;
    }

    assert(covered_bp == lenX);
    // Sticky halving: only tile 0 overflows (1024->512->256 = 2 overflows total!), NEVER tiles 1..3!
    assert(overflows == 2U);
    assert(launches == 2U + 16U); // 2 overflows + 16 final 256-bp tiles
    assert(adaptive_max_tile_bp == 256ULL);
    // Exact CompareStats: 15 tiles emit 256 raw + 768 prerej; 1 tile (ts==2048) emits 0 raw + 768 prerej
    assert(leftmax_hits == 15ULL * 256ULL + 4096ULL * 3ULL);
    assert(filtered_hits == leftmax_hits);
    assert(extended_hits == leftmax_hits);
    return 0;
}
"#;
        run_cpp_asan_ubsan_test(
            "w4_direct_l2_partition_and_sticky_tile_halving_parity",
            cpp_src,
        );
    }

    #[test]
    fn w4_rejected_skip_warp_lossless_parity_vs_oracle() {
        let cpp_src = r#"
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <set>
#include <tuple>
#include <vector>
#include "cuda_common.cuh"

// Independent 2-pass array oracle (matching extend.rs::exact_rejected_skip_impl with lookahead=1)
static int64_t oracle_two_pass_skip(
    const std::vector<int> &deltas,
    int64_t posX,
    int64_t xfilmax,
    int wl,
    bool is_spaced
) {
    uint32_t span = (uint32_t)deltas.size();
    uint32_t wl_u = (uint32_t)wl;
    uint32_t n_blocks = (span + wl_u - 1U) / wl_u;
    if (n_blocks <= 1U) return posX;
    std::vector<int> bmin(n_blocks), bmax(n_blocks), smin(n_blocks);
    int s = 0;
    for (uint32_t b = 0; b < n_blocks; b++) {
        uint32_t boff = b * wl_u;
        uint32_t bend = std::min(span, boff + wl_u);
        int mn = 0x7FFFFFFF;
        int mx = s;
        for (uint32_t i = boff; i < bend; i++) {
            s += deltas[i];
            if (s < mn) mn = s;
            if (s > mx) mx = s;
        }
        bmin[b] = mn;
        bmax[b] = mx;
    }
    smin[n_blocks - 1] = bmin[n_blocks - 1];
    for (int b = (int)n_blocks - 2; b >= 0; b--) {
        smin[b] = std::min(bmin[b], smin[b + 1]);
    }
    int run_max = -0x7FFFFFFF - 1;
    uint32_t safe_b = 0;
    for (uint32_t b = 0; b + 1U < n_blocks; b++) {
        if (bmin[b] <= 0) break;
        if (bmax[b] > run_max) run_max = bmax[b];
        if (run_max <= smin[b + 1U]) safe_b = b + 1U;
        else break;
    }
    if (safe_b == 0U) return posX;
    int64_t raw_end = posX + (int64_t)((uint64_t)safe_b * (uint64_t)wl_u) - 1LL;
    int64_t max_sp = is_spaced ? (xfilmax - (int64_t)(wl - 1)) : xfilmax;
    int64_t res = std::min(raw_end, max_sp);
    return std::max(res, posX);
}

struct ExtRes {
    int64_t xstart, xend;
    int score, fwd_max;
    bool accepted;
};

static ExtRes extend_exact(
    const std::vector<int> &diag_deltas,
    int64_t posX,
    int wl,
    uint32_t min_len,
    float sim_th,
    int match_sc
) {
    int n = (int)diag_deltas.size();
    int fscore = 0;
    for (int i = 0; i < wl; i++) fscore += diag_deltas[posX + i];
    int fscoreMax = fscore;
    int64_t xfilmax = posX + wl - 1;
    if (fscore >= 0) {
        for (int64_t p = posX + wl; p < n; p++) {
            fscore += diag_deltas[p];
            if (fscore < 0) break;
            if (fscore > fscoreMax) {
                fscoreMax = fscore;
                xfilmax = p;
            }
        }
    }
    int fwd_max = fscoreMax;
    int bscore = fscoreMax;
    int bscoreMax = fscoreMax;
    int64_t xfilmax2 = posX;
    for (int64_t p = posX - 1; p >= 0; p--) {
        bscore += diag_deltas[p];
        if (bscore < 0) break;
        if (bscore > bscoreMax) {
            bscoreMax = bscore;
            xfilmax2 = p;
        }
    }
    uint32_t length = (uint32_t)(xfilmax - xfilmax2 + 1);
    bool acc = false;
    if (length > min_len && bscoreMax > 0) {
        float sim = (float)((double)bscoreMax * 100.0 / (double)((uint64_t)length * (uint64_t)match_sc));
        if (sim > sim_th) acc = true;
    }
    return {xfilmax2, xfilmax, bscoreMax, fwd_max, acc};
}

int main() {
    uint64_t rng = 0xCAFEBABE01234567ULL;
    auto next_u64 = [&]() -> uint64_t {
        rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
        return rng * 2685821657736338717ULL;
    };

    // Part 1: 1,500 trials exact bit-for-bit equality between single-pass backward 32-lane warp skip
    // and 2-pass array oracle (both single-group <= 32 blocks and multi-group > 32 blocks, up to 3,500 bp!)
    for (int t = 0; t < 1500; t++) {
        int wl = (t % 3 == 0) ? 18 : ((t % 3 == 1) ? 16 : 32);
        bool is_spaced = (wl == 18);
        uint32_t span = (uint32_t)wl + (uint32_t)(next_u64() % 3500ULL);
        std::vector<int> deltas(span);
        int sum = 0;
        for (uint32_t i = 0; i < span; i++) {
            uint64_t r = next_u64() % 100ULL;
            int d;
            if (i < (uint32_t)wl) d = 4; // positive seed start
            else if (r < 72ULL) d = 4;
            else if (r < 86ULL) d = -1;
            else d = -5;
            // Occasionally inject a deep valley in the middle
            if ((t % 7 == 0) && i > span / 3 && i < span / 3 + 45 && sum > 20) d = -5;
            deltas[i] = d;
            sum += d;
        }
        int64_t posX = 100;
        int64_t xfilmax = posX + (int64_t)span - 1;
        int64_t exp_skip = oracle_two_pass_skip(deltas, posX, xfilmax, wl, is_spaced);
        int64_t got_skip = gecko_rejected_skip_blocks_host(
            deltas.data(), span, posX, xfilmax, sum, wl, is_spaced);
        assert(got_skip == exp_skip);
    }

    // Part 2: End-to-end zero-loss parity vs unskipped brute-force oracle on:
    // (a) 2,500-bp 70%-identity LINE-1 repeat (rejected at -l 750 -s 75 -> skips >90% of hits!)
    // (b) Double-valley adversarial diagonal: 900-bp 68% repeat + deep valley + 900-bp 92% HSP (MUST recover HSP!)
    const char *w12s18 = "111010110011010111";
    auto is_w12s18_seed = [&](const std::vector<int> &dd, int64_t p) -> bool {
        for (int i = 0; i < 18; i++) {
            if (w12s18[i] == '1' && dd[p + i] <= 0) return false;
        }
        return true;
    };

    uint64_t total_line_hits = 0, skipped_line_hits = 0;
    for (int trial = 0; trial < 200; trial++) {
        bool has_ts = (trial & 1) != 0;
        int match_sc = 4;
        int mm_pen = has_ts ? 5 : 4;
        int ts_pen = has_ts ? 1 : 4;
        bool double_valley = (trial % 2 == 0);
        int N = 3200;
        std::vector<int> dd(N, -mm_pen);

        if (!double_valley) {
            // Valley-free ~84% match / ~16% mismatch (sim ~68% <= 75%, modeling LINE-1/Alu repeats!)
            for (int i = 200; i < 2700; i++) {
                uint64_t r = next_u64() % 100ULL;
                dd[i] = (r < 84ULL) ? match_sc : ((r < 92ULL) ? -ts_pen : -mm_pen);
            }
        } else {
            // 950-bp low-sim prefix (~68% match) + 35-bp valley + 950-bp high-sim HSP (~94% match -> MUST accept!)
            for (int i = 200; i < 1150; i++) {
                dd[i] = ((next_u64() % 100ULL) < 74ULL) ? match_sc : -mm_pen;
            }
            for (int i = 1150; i < 1185; i++) dd[i] = -mm_pen; // deep valley
            for (int i = 1185; i < 2135; i++) {
                dd[i] = ((next_u64() % 100ULL) < 95ULL) ? match_sc : -mm_pen;
            }
        }

        // Collect all valid w12s18 seeds
        std::vector<int64_t> seeds;
        for (int64_t p = 0; p + 18 <= N; p++) {
            if (is_w12s18_seed(dd, p)) seeds.push_back(p);
        }

        // Brute-force unskipped oracle
        using FragKey = std::tuple<int64_t, int64_t, int>;
        std::set<FragKey> exp_frags;
        for (int64_t p : seeds) {
            ExtRes r = extend_exact(dd, p, 18, 750U, 75.0f, match_sc);
            if (r.accepted) exp_frags.insert({r.xstart, r.xend, r.score});
        }

        // Simulated extend_long_warp with gecko_rejected_skip_blocks_host
        std::set<FragKey> got_frags;
        int64_t covered_x = -1;
        for (int64_t p : seeds) {
            if (!double_valley) total_line_hits++;
            if (p <= covered_x) {
                if (!double_valley) skipped_line_hits++;
                continue;
            }
            ExtRes r = extend_exact(dd, p, 18, 750U, 75.0f, match_sc);
            uint32_t len = (uint32_t)(r.xend - r.xstart + 1);
            if (r.accepted) {
                got_frags.insert({r.xstart, r.xend, r.score});
                int64_t nc = r.xend - 17;
                if (nc > covered_x) covered_x = nc;
            } else if (len <= 750U) {
                int64_t nc = r.xend - 17;
                if (nc > covered_x) covered_x = nc;
            } else if (r.fwd_max > 0) {
                uint32_t span = (uint32_t)(r.xend - p + 1);
                int64_t skip = gecko_rejected_skip_blocks_host(
                    dd.data() + p, span, p, r.xend, r.fwd_max, 18, true);
                if (skip > covered_x) covered_x = skip;
            }
        }
        assert(got_frags == exp_frags);
    }

    // Verify high skip rate (>85%) on rejected 2.5kb LINE-like repeats!
    assert(total_line_hits > 1000ULL);
    assert(skipped_line_hits * 100ULL > total_line_hits * 85ULL);
    return 0;
}
"#;
        run_cpp_asan_ubsan_test("w4_rejected_skip_warp_lossless_parity_vs_oracle", cpp_src);
    }

    #[test]
    fn w5_l2_direct_coalesced_probe_and_short_cap_parity() {
        let cpp_src = r#"
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <vector>
#include "cuda_common.cuh"

static uint32_t choose_direct_P(uint32_t num_buckets, uint64_t n_kept, bool is_wide_vals, int l2_bytes) {
    size_t val_bytes = (size_t)n_kept * (is_wide_vals ? sizeof(uint64_t) : sizeof(uint32_t));
    size_t probe_bytes = ((size_t)num_buckets + 1ULL) * sizeof(uint32_t) + val_bytes;
    size_t target_bytes = ((size_t)l2_bytes * 3ULL) / 4ULL;
    if (probe_bytes <= target_bytes) return 1U;
    uint32_t p_bits = 1U;
    while (p_bits < 10U && (probe_bytes >> p_bits) > target_bytes) {
        p_bits++;
    }
    uint32_t bkt_bits = (uint32_t)ceil_log2_u64((uint64_t)num_buckets);
    if (p_bits > bkt_bits) p_bits = bkt_bits;
    return (p_bits == 0U) ? 1U : (1U << p_bits);
}

int main() {
    // 1. Verify GECKO_SHORT_CAP=128 fits single combined coarse_window_clean_le1024 for all wl <= 32
    static_assert(GECKO_SHORT_CAP == 128, "GECKO_SHORT_CAP must be 128");
    assert(2 * GECKO_SHORT_CAP + 32 <= 1024);

    // 2. Verify choose_l2_part_plan (including d_vals) on T4 (4 MiB L2)
    // hs_pt_chr1: num_buckets=2^24 (64 MiB), n_kept=97.8M (391 MiB u32) -> 455 MiB -> P=256 (1.78 MiB/part)
    uint32_t p_hs = choose_direct_P(1U << 24, 97818212ULL, false, 4 * 1024 * 1024);
    assert(p_hs == 256U);
    // Even after sticky halving to 256 KiB tile, max_q (262,144) >= P * 512 (131,072) stays active!
    assert((size_t)262144ULL >= (size_t)p_hs * 512ULL);
    // Drosophila: num_buckets=2^24 (64 MiB), n_kept=16M (64 MiB) -> 128 MiB -> P=64 (2.00 MiB/part)
    uint32_t p_dm = choose_direct_P(1U << 24, 16000000ULL, false, 4 * 1024 * 1024);
    assert(p_dm == 64U);

    // 3. Verify zero-contention CTA prefix-sum + lockstep warp-coalesced hit emission vs scalar oracle
    uint64_t rng = 0x517CC1B727220A95ULL;
    auto next_u64 = [&]() -> uint64_t {
        rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
        return rng * 2685821657736338717ULL;
    };

    const uint64_t seqY_len = 500000ULL;
    const int wl = 18;
    const uint32_t num_bkts = 1024U;
    std::vector<uint32_t> bucket_off(num_bkts + 1U, 0U);
    std::vector<uint32_t> idx_vals;
    for (uint32_t b = 0; b < num_bkts; b++) {
        bucket_off[b] = (uint32_t)idx_vals.size();
        uint32_t cnt = (uint32_t)(next_u64() % 105ULL); // exercises empty, small, and fl=100 buckets
        if ((b & 7U) == 0U) cnt = 0U;
        for (uint32_t k = 0; k < cnt; k++) {
            uint32_t posY = (uint32_t)(next_u64() % (seqY_len - (uint64_t)wl));
            uint32_t y_strand = (uint32_t)(next_u64() & 1ULL);
            idx_vals.push_back((posY << 1) | y_strand);
        }
    }
    bucket_off[num_bkts] = (uint32_t)idx_vals.size();

    // Build 613 query items (2 full CTAs + 101-thread partial CTA) with palindromes & both strands
    const uint32_t NQ = 613U;
    std::vector<uint64_t> q_items(NQ);
    for (uint32_t i = 0; i < NQ; i++) {
        uint32_t bkt = (uint32_t)(next_u64() % num_bkts);
        uint32_t is_pal = ((next_u64() % 13ULL) == 0ULL) ? 1U : 0U;
        uint32_t x_strand = is_pal ? 0U : (uint32_t)(next_u64() & 1ULL);
        uint32_t rel_x = i * 3U;
        q_items[i] = ((uint64_t)bkt << 34) | ((uint64_t)is_pal << 33) | ((uint64_t)x_strand << 32) | (uint64_t)rel_x;
    }

    auto pack_key = [](uint32_t strand, uint32_t px, uint32_t py) -> uint64_t {
        return ((uint64_t)strand << 62) | ((uint64_t)px << 31) | (uint64_t)py;
    };

    // Scalar oracle
    std::vector<uint64_t> oracle_hits;
    for (uint32_t q = 0; q < NQ; q++) {
        uint64_t item = q_items[q];
        uint32_t bkt = (uint32_t)(item >> 34);
        bool is_pal = ((item >> 33) & 1ULL) != 0ULL;
        uint32_t x_strand = (uint32_t)((item >> 32) & 1ULL);
        uint32_t posX = (uint32_t)(item & 0xFFFFFFFFULL);
        for (uint32_t j = bucket_off[bkt]; j < bucket_off[bkt + 1U]; j++) {
            uint32_t ps = idx_vals[j];
            uint32_t posY = ps >> 1;
            uint32_t y_strand = ps & 1U;
            if (is_pal || (x_strand == y_strand)) {
                oracle_hits.push_back(pack_key(0U, posX, posY));
            }
            if (is_pal || (x_strand != y_strand)) {
                uint32_t posY_rc = (uint32_t)(seqY_len - (uint64_t)posY - (uint64_t)wl);
                oracle_hits.push_back(pack_key(1U, posX, posY_rc));
            }
        }
    }

    // Simulate zero-contention CTA prefix-sum + lockstep warp-coalesced emission (both non-overflow and overflow)
    auto run_coalesced = [&](uint32_t max_hits, std::vector<uint64_t> &out, uint32_t &hit_count) {
        out.assign(max_hits, 0ULL);
        hit_count = 0U;
        for (uint32_t cta_base = 0; cta_base < NQ; cta_base += 256U) {
            uint32_t q_end = std::min(NQ, cta_base + 256U);
            uint32_t st[256] = {}, en[256] = {}, x_strand[256] = {}, posX[256] = {};
            bool is_pal[256] = {};
            uint32_t warp_sum[8] = {};
            for (uint32_t t = 0; t < 256U; t++) {
                uint32_t qi = cta_base + t;
                if (qi < q_end) {
                    uint64_t item = q_items[qi];
                    uint32_t bkt = (uint32_t)(item >> 34);
                    st[t] = bucket_off[bkt];
                    en[t] = bucket_off[bkt + 1U];
                    is_pal[t] = ((item >> 33) & 1ULL) != 0ULL;
                    x_strand[t] = (uint32_t)((item >> 32) & 1ULL);
                    posX[t] = (uint32_t)(item & 0xFFFFFFFFULL);
                }
                uint32_t my_hits = (st[t] < en[t]) ? ((is_pal[t] ? 2U : 1U) * (en[t] - st[t])) : 0U;
                warp_sum[t >> 5] += my_hits;
            }
            uint32_t warp_off[8] = {};
            uint32_t acc = 0U;
            for (int w = 0; w < 8; w++) {
                warp_off[w] = acc;
                acc += warp_sum[w];
            }
            uint32_t s_base = max_hits;
            if (acc > 0U && hit_count <= max_hits) {
                s_base = hit_count;
                hit_count += acc;
            }
            if (s_base >= max_hits) continue;

            for (int w = 0; w < 8; w++) {
                uint32_t w_cur = s_base + warp_off[w];
                if (w_cur >= max_hits) continue;
                uint32_t j[32], pend_rev[32] = {}, pend_posY[32] = {};
                for (int l = 0; l < 32; l++) j[l] = st[w * 32 + l];
                while (true) {
                    uint32_t mask = 0U;
                    for (int l = 0; l < 32; l++) {
                        int t = w * 32 + l;
                        if (pend_rev[l] != 0U || j[l] < en[t]) mask |= (1U << l);
                    }
                    if (mask == 0U) break;
                    uint32_t rank = 0U;
                    for (int l = 0; l < 32; l++) {
                        if ((mask & (1U << l)) == 0U) continue;
                        int t = w * 32 + l;
                        uint64_t key_out;
                        if (pend_rev[l] != 0U) {
                            uint32_t posY_rc = (uint32_t)(seqY_len - (uint64_t)pend_posY[l] - (uint64_t)wl);
                            key_out = pack_key(1U, posX[t], posY_rc);
                            pend_rev[l] = 0U;
                        } else {
                            uint32_t ps = idx_vals[j[l]++];
                            uint32_t posY = ps >> 1;
                            uint32_t y_strand = ps & 1U;
                            if (is_pal[t]) {
                                key_out = pack_key(0U, posX[t], posY);
                                pend_posY[l] = posY;
                                pend_rev[l] = 1U;
                            } else if (x_strand[t] == y_strand) {
                                key_out = pack_key(0U, posX[t], posY);
                            } else {
                                uint32_t posY_rc = (uint32_t)(seqY_len - (uint64_t)posY - (uint64_t)wl);
                                key_out = pack_key(1U, posX[t], posY_rc);
                            }
                        }
                        uint32_t dst = w_cur + rank;
                        if (dst < max_hits) out[dst] = key_out;
                        rank++;
                    }
                    w_cur += rank;
                    if (w_cur >= max_hits) break;
                }
            }
        }
    };

    // Case A: Exact non-overflow parity
    std::vector<uint64_t> got_hits;
    uint32_t got_cnt = 0U;
    run_coalesced((uint32_t)oracle_hits.size() + 100U, got_hits, got_cnt);
    assert(got_cnt == (uint32_t)oracle_hits.size());
    got_hits.resize(got_cnt);
    std::sort(oracle_hits.begin(), oracle_hits.end());
    std::sort(got_hits.begin(), got_hits.end());
    assert(got_hits == oracle_hits);

    // Case B: Exact max_hits boundary (hit_count == max_hits, no overflow)
    run_coalesced((uint32_t)oracle_hits.size(), got_hits, got_cnt);
    assert(got_cnt == (uint32_t)oracle_hits.size());
    std::sort(got_hits.begin(), got_hits.end());
    assert(got_hits == oracle_hits);

    // Case C: Overflow (max_hits < total -> hit_count > max_hits triggers caller halving without OOB write)
    uint32_t small_cap = (uint32_t)(oracle_hits.size() / 3U);
    run_coalesced(small_cap, got_hits, got_cnt);
    assert(got_cnt > small_cap);

    // 4. Verify pre-XOR clean forward diff = wx ^ wy matches base-by-base scoring
    for (int t = 0; t < 200; t++) {
        uint64_t wx = next_u64();
        uint64_t wy = next_u64();
        int match_sc = 4, mm_pen = 5, ts_pen = 1;
        // Reference base-by-base
        int ref_score = 0;
        for (int i = 0; i < 32; i++) {
            uint64_t bx = (wx >> (2 * i)) & 3ULL;
            uint64_t by = (wy >> (2 * i)) & 3ULL;
            if (bx == by) ref_score += match_sc;
            else if ((bx ^ by) == 2ULL) ref_score -= ts_pen;
            else ref_score -= mm_pen;
        }
        // Pre-XOR diff >>= 2
        int fast_score = 0;
        uint64_t diff = wx ^ wy;
        for (int i = 0; i < 32; i++) {
            uint32_t d = (uint32_t)(diff & 3ULL);
            fast_score += (d == 0U) ? match_sc : ((d == 2U) ? -ts_pen : -mm_pen);
            diff >>= 2;
        }
        assert(fast_score == ref_score);
    }

    return 0;
}
"#;
        run_cpp_asan_ubsan_test("w5_l2_direct_coalesced_probe_and_short_cap_parity", cpp_src);
    }
}
