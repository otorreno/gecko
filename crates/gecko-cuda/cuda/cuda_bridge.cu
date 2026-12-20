/*
 * cuda_bridge.cu
 *
 * Clean 2-phase C-ABI bridge between Rust (gecko-cuda) and 2-bit PackedSeq CUDA kernels:
 *   1. gecko_cuda_probe() / gecko_cuda_warmup()
 *   2. gecko_cuda_prepare_ref()  — zero-copy uploads PackedSeq Y + runs (GPU fill_runs_bitmap),
 *      queries L2 cache size, builds 2-bit Y_rc, single-pass chunk offsets, GPU index
 *      (or multi-slab global dropped_bitmap for F15).
 *   3. gecko_cuda_upload_query_async() / gecko_cuda_query_and_extend_uploaded() /
 *      gecko_cuda_free_uploaded_query() — overlapped non-blocking seqX H2D + run-bitmap fill.
 *   4. gecko_cuda_query_and_extend() — dynamically sizes aliased tile scratch (<= 608 MiB max /
 *      19 MiB small genomes), runs adaptive hybrid/L2-part/monolithic tiled query +
 *      DoubleBuffer SortKeys + zero-stack segmented warp extension + GECKO_PROFILE=1 events.
 *   5. gecko_cuda_free_ref() / gecko_cuda_free_frags()
 */

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <utility>
#include <vector>
#include <cub/cub.cuh>

#include "cuda_common.cuh"

/* ---- W4-F7: CUB long-segment sort & zero-extra-VRAM per-tile GPU fragment dedup ---- */

struct GeckoMaxU64Op {
    __host__ __device__ __forceinline__ uint64_t operator()(uint64_t a, uint64_t b) const {
        return (a > b) ? a : b;
    }
};

struct GeckoEqU64Op {
    __host__ __device__ __forceinline__ bool operator()(uint64_t a, uint64_t b) const {
        return a == b;
    }
};

uint64_t *gpu_sort_long_segs_cub(
    uint64_t *d_buf_a,
    uint64_t *d_buf_b,
    uint32_t n_long,
    uint32_t n_hits,
    void *&d_cub_temp,
    size_t &cub_temp_cap,
    cudaStream_t stream
) {
    int idx_bits = ceil_log2_u64((uint64_t)n_hits);
    if (idx_bits < 1) idx_bits = 1;
    if (idx_bits > 32) idx_bits = 32;
    int begin_bit = 32;
    int end_bit = 32 + idx_bits; /* in [33..64]; preserves lower 32-bit seg_len verbatim */
    cub::DoubleBuffer<uint64_t> db(d_buf_a, d_buf_b);
    size_t sort_bytes = 0;
    cub::DeviceRadixSort::SortKeys(nullptr, sort_bytes, db, (int)n_long, begin_bit, end_bit, stream);
    gpu_ensure_cub_temp(d_cub_temp, cub_temp_cap, sort_bytes);
    CUDA_CHECK_VOID(cub::DeviceRadixSort::SortKeys(
        d_cub_temp, sort_bytes, db, (int)n_long, begin_bit, end_bit, stream));
    return db.Current();
}

static __global__ void frag_dedup_init_keys_32_pass1_kernel(
    const GpuFrag * __restrict__ d_in_frags,
    uint32_t n_frags,
    uint64_t * __restrict__ d_keys,
    uint32_t * __restrict__ d_idx
) {
    uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_frags) return;
    GpuFrag f = d_in_frags[i];
    uint32_t xend32 = (uint32_t)(f.xStart + (uint64_t)f.length);
    d_keys[i] = ((uint64_t)(~xend32) << 32) | (uint64_t)(~f.score);
    d_idx[i] = i;
}

static __global__ void frag_dedup_keys_32_pass2_kernel(
    const GpuFrag * __restrict__ d_in_frags,
    const uint32_t * __restrict__ d_idx,
    uint32_t n_frags,
    uint64_t * __restrict__ d_keys
) {
    uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_frags) return;
    GpuFrag f = d_in_frags[d_idx[i]];
    int64_t raw_diag = (int64_t)f.xStart - (int64_t)f.yStart;
    uint64_t diag_u = (uint64_t)(raw_diag + (1LL << 31));
    d_keys[i] = ((uint64_t)(f.flags & 1U) << 63)
              | ((diag_u & 0xFFFFFFFFULL) << 31)
              | (f.xStart & 0x7FFFFFFFULL);
}

static __global__ void frag_dedup_init_keys_64_pass1_kernel(
    const GpuFrag * __restrict__ d_in_frags,
    uint32_t n_frags,
    uint64_t * __restrict__ d_keys,
    uint32_t * __restrict__ d_idx
) {
    uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_frags) return;
    d_keys[i] = (uint64_t)(~d_in_frags[i].score);
    d_idx[i] = i;
}

static __global__ void frag_dedup_keys_64_pass_kernel(
    const GpuFrag * __restrict__ d_in_frags,
    const uint32_t * __restrict__ d_idx,
    uint32_t n_frags,
    int pass_kind,
    uint64_t * __restrict__ d_keys
) {
    uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_frags) return;
    GpuFrag f = d_in_frags[d_idx[i]];
    uint64_t k;
    if (pass_kind == 2) {
        k = ~(f.xStart + (uint64_t)f.length);
    } else if (pass_kind == 3) {
        k = f.xStart;
    } else {
        k = gecko_frag_sd_key64(f);
    }
    d_keys[i] = k;
}

static __global__ void frag_dedup_extract_sd_xend_kernel(
    const GpuFrag * __restrict__ d_in_frags,
    const uint32_t * __restrict__ d_sorted_idx,
    uint32_t n_frags,
    uint64_t * __restrict__ d_sd_keys,
    uint64_t * __restrict__ d_xend_sorted
) {
    uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_frags) return;
    GpuFrag f = d_in_frags[d_sorted_idx[i]];
    d_sd_keys[i] = gecko_frag_sd_key64(f);
    d_xend_sorted[i] = f.xStart + (uint64_t)f.length;
}

static __global__ void frag_dedup_mark_keep_kernel(
    const uint64_t * __restrict__ d_sd_keys,
    const uint64_t * __restrict__ d_xend_sorted,
    const uint64_t * __restrict__ d_xend_pmax,
    uint32_t n_frags,
    uint32_t * __restrict__ d_keep_flags
) {
    uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i == n_frags) {
        d_keep_flags[i] = 0U;
        return;
    }
    if (i > n_frags) return;
    bool keep = (i == 0U)
             || (d_sd_keys[i] != d_sd_keys[i - 1U])
             || (d_xend_sorted[i] > d_xend_pmax[i - 1U]);
    d_keep_flags[i] = keep ? 1U : 0U;
}

static __global__ void frag_dedup_compact_kernel(
    const GpuFrag * __restrict__ d_in_frags,
    const uint32_t * __restrict__ d_sorted_idx,
    const uint32_t * __restrict__ d_keep_pos,
    uint32_t n_frags,
    GpuFrag * __restrict__ d_out_compacted
) {
    uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_frags) return;
    uint32_t pos = d_keep_pos[i];
    if (d_keep_pos[i + 1U] != pos) {
        d_out_compacted[pos] = d_in_frags[d_sorted_idx[i]];
    }
}

/* W4-F7: Zero-extra-VRAM per-tile GPU containment dedup reusing idle d_hits / d_hits_sorted.
 * Matches gecko-core/src/stream.rs::dedup_fragments bit-for-bit on both 32-bit (<2^31) and 64-bit coords. */
static uint32_t gpu_dedup_tile_frags(
    const GpuFrag *d_in_frags,
    uint32_t n_frags,
    bool use_64_dedup,
    uint64_t *d_hits,
    uint64_t *d_hits_sorted,
    uint32_t hits_cap,
    void *&d_cub_temp,
    size_t &cub_temp_cap,
    const GpuFrag *&out_frags_ptr,
    cudaStream_t stream
) {
    out_frags_ptr = d_in_frags;
    if (n_frags <= 4096U || n_frags > 0x3FFFFFFFU) return n_frags;

    auto align256 = [](size_t x) -> size_t {
        return (x + 255ULL) & ~255ULL;
    };
    const size_t n = (size_t)n_frags;
    const size_t buf_bytes = (size_t)hits_cap * sizeof(uint64_t);

    /* buf0 (d_hits): keys_a (8n) | idx_a (4n) | xend_sorted (8n) | xend_pmax (8n) | keep_flags (4n+4) | keep_pos (4n+4) */
    const size_t o0 = 0;
    const size_t o1 = align256(o0 + n * sizeof(uint64_t));
    const size_t o2 = align256(o1 + n * sizeof(uint32_t));
    const size_t o3 = align256(o2 + n * sizeof(uint64_t));
    const size_t o4 = align256(o3 + n * sizeof(uint64_t));
    const size_t o5 = align256(o4 + (n + 1) * sizeof(uint32_t));
    const size_t need_buf0 = align256(o5 + (n + 1) * sizeof(uint32_t));

    /* buf1 (d_hits_sorted): keys_b (8n) | idx_b (4n) | sd_keys (8n, later reused by d_compacted 32n) */
    const size_t b0 = 0;
    const size_t b1 = align256(b0 + n * sizeof(uint64_t));
    const size_t b2 = align256(b1 + n * sizeof(uint32_t));
    const size_t need_buf1 = align256(b2 + n * sizeof(GpuFrag));

    if (need_buf0 > buf_bytes || need_buf1 > buf_bytes) {
        return n_frags;
    }

    uint8_t *buf0 = reinterpret_cast<uint8_t *>(d_hits);
    uint8_t *buf1 = reinterpret_cast<uint8_t *>(d_hits_sorted);

    uint64_t *d_keys_a      = reinterpret_cast<uint64_t *>(buf0 + o0);
    uint32_t *d_idx_a       = reinterpret_cast<uint32_t *>(buf0 + o1);
    uint64_t *d_xend_sorted = reinterpret_cast<uint64_t *>(buf0 + o2);
    uint64_t *d_xend_pmax   = reinterpret_cast<uint64_t *>(buf0 + o3);
    uint32_t *d_keep_flags  = reinterpret_cast<uint32_t *>(buf0 + o4);
    uint32_t *d_keep_pos    = reinterpret_cast<uint32_t *>(buf0 + o5);

    uint64_t *d_keys_b    = reinterpret_cast<uint64_t *>(buf1 + b0);
    uint32_t *d_idx_b     = reinterpret_cast<uint32_t *>(buf1 + b1);
    uint64_t *d_sd_keys   = reinterpret_cast<uint64_t *>(buf1 + b2);
    GpuFrag  *d_compacted = reinterpret_cast<GpuFrag  *>(buf1 + b2);

    uint32_t grid = (n_frags + 255U) / 256U;
    cub::DoubleBuffer<uint64_t> db_keys(d_keys_a, d_keys_b);
    cub::DoubleBuffer<uint32_t> db_idx(d_idx_a, d_idx_b);

    size_t sort_bytes = 0;
    cub::DeviceRadixSort::SortPairs(nullptr, sort_bytes, db_keys, db_idx, (int)n_frags, 0, 64, stream);
    gpu_ensure_cub_temp(d_cub_temp, cub_temp_cap, sort_bytes);

    if (!use_64_dedup) {
        /* Fast 2-pass exact 32-bit coordinate sort: (xEnd DESC, score DESC) then (strand, diag, xStart) */
        frag_dedup_init_keys_32_pass1_kernel<<<grid, 256, 0, stream>>>(d_in_frags, n_frags, d_keys_a, d_idx_a);
        CUDA_CHECK_VOID(cudaGetLastError());
        CUDA_CHECK_VOID(cub::DeviceRadixSort::SortPairs(
            d_cub_temp, sort_bytes, db_keys, db_idx, (int)n_frags, 0, 64, stream));

        frag_dedup_keys_32_pass2_kernel<<<grid, 256, 0, stream>>>(
            d_in_frags, db_idx.Current(), n_frags, db_keys.Current());
        CUDA_CHECK_VOID(cudaGetLastError());
        CUDA_CHECK_VOID(cub::DeviceRadixSort::SortPairs(
            d_cub_temp, sort_bytes, db_keys, db_idx, (int)n_frags, 0, 64, stream));
    } else {
        /* Exact 4-pass 64-bit coordinate sort up to 2^62 bp */
        frag_dedup_init_keys_64_pass1_kernel<<<grid, 256, 0, stream>>>(d_in_frags, n_frags, d_keys_a, d_idx_a);
        CUDA_CHECK_VOID(cudaGetLastError());
        size_t sort32_bytes = 0;
        cub::DeviceRadixSort::SortPairs(nullptr, sort32_bytes, db_keys, db_idx, (int)n_frags, 0, 32, stream);
        gpu_ensure_cub_temp(d_cub_temp, cub_temp_cap, sort32_bytes);
        CUDA_CHECK_VOID(cub::DeviceRadixSort::SortPairs(
            d_cub_temp, sort32_bytes, db_keys, db_idx, (int)n_frags, 0, 32, stream));

        for (int pass = 2; pass <= 4; pass++) {
            frag_dedup_keys_64_pass_kernel<<<grid, 256, 0, stream>>>(
                d_in_frags, db_idx.Current(), n_frags, pass, db_keys.Current());
            CUDA_CHECK_VOID(cudaGetLastError());
            CUDA_CHECK_VOID(cub::DeviceRadixSort::SortPairs(
                d_cub_temp, sort_bytes, db_keys, db_idx, (int)n_frags, 0, 64, stream));
        }
    }

    const uint32_t *d_sorted_idx = db_idx.Current();
    frag_dedup_extract_sd_xend_kernel<<<grid, 256, 0, stream>>>(
        d_in_frags, d_sorted_idx, n_frags, d_sd_keys, d_xend_sorted);
    CUDA_CHECK_VOID(cudaGetLastError());

    size_t scan_bytes = 0;
    cub::DeviceScan::InclusiveScanByKey(
        nullptr, scan_bytes, d_sd_keys, d_xend_sorted, d_xend_pmax,
        GeckoMaxU64Op{}, (int)n_frags, GeckoEqU64Op{}, stream);
    gpu_ensure_cub_temp(d_cub_temp, cub_temp_cap, scan_bytes);
    CUDA_CHECK_VOID(cub::DeviceScan::InclusiveScanByKey(
        d_cub_temp, scan_bytes, d_sd_keys, d_xend_sorted, d_xend_pmax,
        GeckoMaxU64Op{}, (int)n_frags, GeckoEqU64Op{}, stream));

    uint32_t mark_grid = (n_frags + 256U) / 256U;
    frag_dedup_mark_keep_kernel<<<mark_grid, 256, 0, stream>>>(
        d_sd_keys, d_xend_sorted, d_xend_pmax, n_frags, d_keep_flags);
    CUDA_CHECK_VOID(cudaGetLastError());

    /* d_sd_keys is now dead; ExclusiveSum writes strictly non-aliased d_keep_flags -> d_keep_pos */
    size_t sum_bytes = 0;
    cub::DeviceScan::ExclusiveSum(
        nullptr, sum_bytes, d_keep_flags, d_keep_pos, (int)(n_frags + 1U), stream);
    gpu_ensure_cub_temp(d_cub_temp, cub_temp_cap, sum_bytes);
    CUDA_CHECK_VOID(cub::DeviceScan::ExclusiveSum(
        d_cub_temp, sum_bytes, d_keep_flags, d_keep_pos, (int)(n_frags + 1U), stream));

    /* Compact surviving fragments directly into buf1[b2..] (zero D2D copy back!) */
    frag_dedup_compact_kernel<<<grid, 256, 0, stream>>>(
        d_in_frags, d_sorted_idx, d_keep_pos, n_frags, d_compacted);
    CUDA_CHECK_VOID(cudaGetLastError());

    uint32_t h_n_unique = 0U;
    CUDA_CHECK_VOID(cudaMemcpyAsync(
        &h_n_unique, d_keep_pos + n_frags, sizeof(uint32_t), cudaMemcpyDeviceToHost, stream));
    CUDA_CHECK_VOID(cudaStreamSynchronize(stream));
    out_frags_ptr = d_compacted;
    return h_n_unique;
}

static uint8_t comp_iupac_host(uint8_t c) {
    switch (c) {
        case 'A': return 'T'; case 'C': return 'G'; case 'G': return 'C'; case 'T': return 'A'; case 'U': return 'A';
        case 'R': return 'Y'; case 'Y': return 'R'; case 'M': return 'K'; case 'K': return 'M';
        case 'S': return 'S'; case 'W': return 'W';
        case 'B': return 'V'; case 'V': return 'B'; case 'D': return 'H'; case 'H': return 'D';
        default: return c;
    }
}

static constexpr size_t PINNED_SLOT_BYTES = 8ULL << 20;      /* 8 MiB per ping-pong slot (16 MiB total) */
static constexpr size_t PINNED_MIN_BYTES  = 64ULL << 10;     /* stage stream-0 transfers >= 64 KiB */

/* Reusable ping-pong pinned host staging buffer shared by GeckoCudaScratch and GeckoCudaUploadedQuery */
struct PinnedStager {
    uint8_t *h_pinned = nullptr;
    size_t slot_cap = 0;
    cudaEvent_t slot_done[2] = {nullptr, nullptr};
    bool slot_in_use[2] = {false, false};
    int next_slot = 0;
    bool failed = false;

    int ensure(size_t needed) {
        if (failed) return -1;
        size_t want_slot = std::min<size_t>(std::max<size_t>(needed, 1ULL), PINNED_SLOT_BYTES);
        if (want_slot <= slot_cap && h_pinned) return 0;

        if (sync_all() != 0) {
            failed = true;
            return -1;
        }
        if (h_pinned) {
            cudaFreeHost(h_pinned);
            h_pinned = nullptr;
            slot_cap = 0;
        }
        size_t alloc_slot = (want_slot + (1ULL << 20) - 1ULL) & ~((1ULL << 20) - 1ULL);
        if (alloc_slot > PINNED_SLOT_BYTES) alloc_slot = PINNED_SLOT_BYTES;
        if (cudaHostAlloc(&h_pinned, alloc_slot * 2, cudaHostAllocDefault) == cudaSuccess) {
            if (!slot_done[0]) {
                if (cudaEventCreateWithFlags(&slot_done[0], cudaEventDisableTiming) != cudaSuccess ||
                    cudaEventCreateWithFlags(&slot_done[1], cudaEventDisableTiming) != cudaSuccess) {
                    if (slot_done[0]) { cudaEventDestroy(slot_done[0]); slot_done[0] = nullptr; }
                    if (slot_done[1]) { cudaEventDestroy(slot_done[1]); slot_done[1] = nullptr; }
                    cudaFreeHost(h_pinned);
                    h_pinned = nullptr;
                    (void)cudaGetLastError();
                    failed = true;
                    return -1;
                }
            }
            slot_cap = alloc_slot;
            return 0;
        }
        (void)cudaGetLastError();
        h_pinned = nullptr;
        slot_cap = 0;
        failed = true;
        return -1;
    }

    int sync_all() {
        for (int s = 0; s < 2; s++) {
            if (slot_in_use[s]) {
                CUDA_CHECK(cudaEventSynchronize(slot_done[s]));
                slot_in_use[s] = false;
            }
        }
        return 0;
    }

    void destroy() {
        if (h_pinned) { cudaFreeHost(h_pinned); h_pinned = nullptr; }
        if (slot_done[0]) { cudaEventDestroy(slot_done[0]); slot_done[0] = nullptr; }
        if (slot_done[1]) { cudaEventDestroy(slot_done[1]); slot_done[1] = nullptr; }
        slot_cap = 0;
        slot_in_use[0] = false;
        slot_in_use[1] = false;
        next_slot = 0;
        failed = false;
    }
};

struct GeckoCudaScratch {
    uint64_t *d_hits = nullptr;
    uint64_t *d_hits_sorted = nullptr;
    GpuFrag *d_out_frags = nullptr;
    uint32_t *d_hit_count = nullptr;
    uint32_t *d_long_count = nullptr;
    uint32_t *d_frag_count = nullptr;
    uint32_t *d_stats_buf = nullptr;  /* F16: 2 u32 telemetry counters (valid_q, bypassed_q) */
    uint32_t hits_cap = 0U;
    uint32_t frags_cap = 0U;
    void *d_cub_temp = nullptr;
    size_t cub_temp_cap = 0;
    PinnedStager stager;
    cudaStream_t h2d_stream = nullptr;
    cudaEvent_t seqx_ready_ev = nullptr;
    bool allocated = false;
};

struct GeckoCudaUploadedQuery {
    GpuSeqBuf seqX{};
    PinnedStager stager;
    cudaStream_t stream = nullptr;
    cudaEvent_t ready_ev = nullptr;
    /* Optional profiling events (NULL when GECKO_PROFILE is unset) */
    cudaEvent_t prof_start = nullptr;
    cudaEvent_t prof_stop = nullptr;
    cudaEvent_t prof_bm_start = nullptr;
    cudaEvent_t prof_bm_stop = nullptr;
    bool prof_recorded = false;
    bool prof_bm_recorded = false;
};

/* Stream-aware staged H2D upload.
 * CRITICAL HOST-LIFETIME GUARANTEE: On async stream != 0, ALWAYS copy even < 64 KiB
 * buffers through stager->h_pinned (or sync stream if stager failed) so caller may
 * safely free/drop host `src` immediately upon return! */
static int upload_h2d_staged_stream(
    void *dst,
    const void *src,
    size_t bytes,
    PinnedStager *stager,
    cudaStream_t stream
) {
    if (bytes == 0) return 0;

    bool must_stage = (stream != nullptr) || (bytes >= PINNED_MIN_BYTES);
    if (!must_stage || !stager || stager->ensure(bytes) != 0) {
        if (stream == nullptr) {
            CUDA_CHECK(cudaMemcpy(dst, src, bytes, cudaMemcpyHostToDevice));
        } else {
            CUDA_CHECK(cudaMemcpyAsync(dst, src, bytes, cudaMemcpyHostToDevice, stream));
            /* Sync so host pageable `src` is never read after caller frees it */
            CUDA_CHECK(cudaStreamSynchronize(stream));
        }
        return 0;
    }

    const uint8_t *s_ptr = static_cast<const uint8_t *>(src);
    uint8_t *d_ptr = static_cast<uint8_t *>(dst);
    size_t slot_cap = stager->slot_cap;
    size_t off = 0;
    while (off < bytes) {
        size_t n = std::min<size_t>(slot_cap, bytes - off);
        int s = stager->next_slot;
        stager->next_slot ^= 1;
        if (stager->slot_in_use[s]) {
            CUDA_CHECK(cudaEventSynchronize(stager->slot_done[s]));
            stager->slot_in_use[s] = false;
        }
        uint8_t *buf = stager->h_pinned + (size_t)s * slot_cap;
        memcpy(buf, s_ptr + off, n);
        CUDA_CHECK(cudaMemcpyAsync(d_ptr + off, buf, n, cudaMemcpyHostToDevice, stream));
        CUDA_CHECK(cudaEventRecord(stager->slot_done[s], stream));
        stager->slot_in_use[s] = true;
        off += n;
    }
    return 0;
}

static int download_d2h_staged(
    void *dst,
    const void *src,
    size_t bytes,
    PinnedStager *stager,
    cudaStream_t stream = 0
) {
    if (bytes == 0) return 0;
    if (bytes < PINNED_MIN_BYTES || !stager || stager->ensure(bytes) != 0) {
        if (stream == nullptr) {
            CUDA_CHECK(cudaMemcpy(dst, src, bytes, cudaMemcpyDeviceToHost));
        } else {
            CUDA_CHECK(cudaMemcpyAsync(dst, src, bytes, cudaMemcpyDeviceToHost, stream));
            CUDA_CHECK(cudaStreamSynchronize(stream));
        }
        return 0;
    }
    /* Ensure any previous async H2D using stager slots has finished before D2H reuses h_pinned */
    if (stager->sync_all() != 0) return -1;

    const uint8_t *s_ptr = static_cast<const uint8_t *>(src);
    uint8_t *d_ptr = static_cast<uint8_t *>(dst);
    size_t slot_cap = stager->slot_cap;

    size_t cur_off = 0;
    size_t cur_n = std::min<size_t>(slot_cap, bytes);
    int s = 0;
    CUDA_CHECK(cudaMemcpyAsync(stager->h_pinned, s_ptr, cur_n, cudaMemcpyDeviceToHost, stream));
    CUDA_CHECK(cudaEventRecord(stager->slot_done[0], stream));

    while (cur_off < bytes) {
        size_t next_off = cur_off + cur_n;
        size_t next_n = (next_off < bytes) ? std::min<size_t>(slot_cap, bytes - next_off) : 0;
        if (next_n > 0) {
            uint8_t *next_buf = stager->h_pinned + (size_t)(s ^ 1) * slot_cap;
            CUDA_CHECK(cudaMemcpyAsync(next_buf, s_ptr + next_off, next_n, cudaMemcpyDeviceToHost, stream));
            CUDA_CHECK(cudaEventRecord(stager->slot_done[s ^ 1], stream));
        }
        CUDA_CHECK(cudaEventSynchronize(stager->slot_done[s]));
        memcpy(d_ptr + cur_off, stager->h_pinned + (size_t)s * slot_cap, cur_n);
        cur_off = next_off;
        cur_n = next_n;
        s ^= 1;
    }
    return 0;
}

/* W3-F12a + W3-F12b: Stream-ordered PackedSeq upload + GPU fill_runs_bitmap materialization.
 * Uses ONLY cudaMemcpyAsync + cudaMemsetAsync + stream-ordered fill_runs_bitmap_kernel.
 * When use_async_pool is true, allocates all device buffers via stream-ordered cudaMallocAsync
 * (eliminating global driver-lock stalls across concurrent GPU streams). */
static int upload_packed_seq_stream(
    const GeckoPackedSeqHost *src,
    GpuSeqBuf &dst,
    PinnedStager *stager,
    cudaStream_t stream,
    bool wait_host_done,
    cudaEvent_t bm_ev_start = nullptr,
    cudaEvent_t bm_ev_stop = nullptr,
    bool *bm_recorded = nullptr,
    bool use_async_pool = false
) {
    memset(&dst, 0, sizeof(dst));
    dst.len = src->len;
    dst.n_seps = src->n_seps;
    dst.n_iupac = src->n_iupac;

    auto alloc_dev = [&](auto **ptr, size_t bytes) -> cudaError_t {
        if (use_async_pool) {
            return gecko_cuda_malloc_async(ptr, bytes, stream);
        }
        return gecko_cuda_malloc_persistent(ptr, bytes);
    };

    size_t bits_words = (size_t)((src->len + 31ULL) / 32ULL) + 2;
    size_t copy_words = (src->bits_words < bits_words) ? (size_t)src->bits_words : bits_words;
    CUDA_CHECK(alloc_dev(&dst.d_bits, bits_words * sizeof(uint64_t)));
    if (copy_words > 0 && src->bits) {
        if (upload_h2d_staged_stream(dst.d_bits, src->bits, copy_words * sizeof(uint64_t), stager, stream) != 0) {
            return -1;
        }
    }
    if (bits_words > copy_words) {
        CUDA_CHECK(cudaMemsetAsync(dst.d_bits + copy_words, 0, (bits_words - copy_words) * sizeof(uint64_t), stream));
    }

    /* W3-F12b: 4-case (has_special, has_soft) aliasing matrix materialized on GPU */
    bool has_special = (src->len > 0ULL && src->n_special_runs > 0U && src->special_runs != nullptr);
    bool has_soft    = (src->len > 0ULL && src->soft_mask != 0U && src->n_soft_runs > 0U && src->soft_runs != nullptr);
    size_t bm_words  = (size_t)((src->len + 31ULL) / 32ULL) + 2;

    if (has_special) {
        CUDA_CHECK(alloc_dev(&dst.d_special_runs, (size_t)src->n_special_runs * sizeof(GeckoRun)));
        if (upload_h2d_staged_stream(
                dst.d_special_runs, src->special_runs,
                (size_t)src->n_special_runs * sizeof(GeckoRun), stager, stream) != 0) {
            return -1;
        }
    }
    if (has_soft) {
        CUDA_CHECK(alloc_dev(&dst.d_soft_runs, (size_t)src->n_soft_runs * sizeof(GeckoRun)));
        if (upload_h2d_staged_stream(
                dst.d_soft_runs, src->soft_runs,
                (size_t)src->n_soft_runs * sizeof(GeckoRun), stager, stream) != 0) {
            return -1;
        }
    }

    if (has_special || has_soft) {
        if (bm_ev_start) (void)cudaEventRecord(bm_ev_start, stream);
        if (has_special && !has_soft) {
            /* Case (true, false): d_invalid_bm aliases d_special_bm */
            CUDA_CHECK(alloc_dev(&dst.d_special_bm, bm_words * sizeof(uint32_t)));
            CUDA_CHECK(cudaMemsetAsync(dst.d_special_bm, 0, bm_words * sizeof(uint32_t), stream));
            if (gpu_fill_runs_bitmap(dst.d_special_runs, src->n_special_runs, src->len, dst.d_special_bm, stream) != 0) {
                return -1;
            }
            dst.d_invalid_bm = dst.d_special_bm;
            dst.owns_invalid_bm = false;
        } else if (!has_special && has_soft) {
            /* Case (false, true): d_special_bm = nullptr; d_invalid_bm from soft_runs */
            CUDA_CHECK(alloc_dev(&dst.d_invalid_bm, bm_words * sizeof(uint32_t)));
            dst.owns_invalid_bm = true;
            CUDA_CHECK(cudaMemsetAsync(dst.d_invalid_bm, 0, bm_words * sizeof(uint32_t), stream));
            if (gpu_fill_runs_bitmap(dst.d_soft_runs, src->n_soft_runs, src->len, dst.d_invalid_bm, stream) != 0) {
                return -1;
            }
        } else {
            /* Case (true, true): separate d_special_bm and d_invalid_bm = special | soft */
            CUDA_CHECK(alloc_dev(&dst.d_special_bm, bm_words * sizeof(uint32_t)));
            CUDA_CHECK(cudaMemsetAsync(dst.d_special_bm, 0, bm_words * sizeof(uint32_t), stream));
            if (gpu_fill_runs_bitmap(dst.d_special_runs, src->n_special_runs, src->len, dst.d_special_bm, stream) != 0) {
                return -1;
            }

            CUDA_CHECK(alloc_dev(&dst.d_invalid_bm, bm_words * sizeof(uint32_t)));
            dst.owns_invalid_bm = true;
            CUDA_CHECK(cudaMemsetAsync(dst.d_invalid_bm, 0, bm_words * sizeof(uint32_t), stream));
            if (gpu_fill_runs_bitmap(dst.d_special_runs, src->n_special_runs, src->len, dst.d_invalid_bm, stream) != 0) {
                return -1;
            }
            if (gpu_fill_runs_bitmap(dst.d_soft_runs, src->n_soft_runs, src->len, dst.d_invalid_bm, stream) != 0) {
                return -1;
            }
        }
        if (dst.d_special_bm) {
            uint64_t cw = gecko_coarse_special_words(src->len);
            if (cw > 0ULL) {
                CUDA_CHECK(alloc_dev(&dst.d_special_bm_coarse, (size_t)cw * sizeof(uint32_t)));
                dst.special_bm_coarse_words = cw;
                CUDA_CHECK(cudaMemsetAsync(
                    dst.d_special_bm_coarse + (cw - 2ULL), 0, 2 * sizeof(uint32_t), stream));
                if (gpu_build_coarse_special_bm(
                        dst.d_special_bm, src->len, dst.d_special_bm_coarse, stream) != 0) {
                    return -1;
                }
            }
        }
        if (bm_ev_stop) {
            (void)cudaEventRecord(bm_ev_stop, stream);
            if (bm_recorded) *bm_recorded = true;
        }
    }

    if (src->n_seps > 0 && src->sep_pos) {
        CUDA_CHECK(alloc_dev(&dst.d_sep_pos, (size_t)src->n_seps * sizeof(uint64_t)));
        if (upload_h2d_staged_stream(
                dst.d_sep_pos, src->sep_pos,
                (size_t)src->n_seps * sizeof(uint64_t), stager, stream) != 0) {
            return -1;
        }
    }
    if (src->n_iupac > 0 && src->iupac_pos && src->iupac_byte) {
        CUDA_CHECK(alloc_dev(&dst.d_iupac_pos, (size_t)src->n_iupac * sizeof(uint64_t)));
        CUDA_CHECK(alloc_dev(&dst.d_iupac_byte, (size_t)src->n_iupac * sizeof(uint8_t)));
        if (upload_h2d_staged_stream(
                dst.d_iupac_pos, src->iupac_pos,
                (size_t)src->n_iupac * sizeof(uint64_t), stager, stream) != 0) {
            return -1;
        }
        if (upload_h2d_staged_stream(
                dst.d_iupac_byte, src->iupac_byte,
                (size_t)src->n_iupac * sizeof(uint8_t), stager, stream) != 0) {
            return -1;
        }
    }

    if (wait_host_done && stager) {
        if (stager->sync_all() != 0) return -1;
    }
    return 0;
}

static void free_gpu_seq(GpuSeqBuf &s) {
    if (s.d_bits) cudaFree(s.d_bits);
    if (s.d_special_bm) cudaFree(s.d_special_bm);
    if (s.d_special_bm_coarse) cudaFree(s.d_special_bm_coarse);
    if (s.owns_invalid_bm && s.d_invalid_bm) cudaFree(s.d_invalid_bm);
    if (s.d_special_runs) cudaFree(s.d_special_runs);
    if (s.d_soft_runs) cudaFree(s.d_soft_runs);
    if (s.d_sep_pos) cudaFree(s.d_sep_pos);
    if (s.d_iupac_pos) cudaFree(s.d_iupac_pos);
    if (s.d_iupac_byte) cudaFree(s.d_iupac_byte);
    memset(&s, 0, sizeof(s));
}

static void free_gpu_seq_async(GpuSeqBuf &s, cudaStream_t stream) {
    if (s.d_bits) (void)gecko_cuda_free_async(s.d_bits, stream);
    if (s.d_special_bm) (void)gecko_cuda_free_async(s.d_special_bm, stream);
    if (s.d_special_bm_coarse) (void)gecko_cuda_free_async(s.d_special_bm_coarse, stream);
    if (s.owns_invalid_bm && s.d_invalid_bm) (void)gecko_cuda_free_async(s.d_invalid_bm, stream);
    if (s.d_special_runs) (void)gecko_cuda_free_async(s.d_special_runs, stream);
    if (s.d_soft_runs) (void)gecko_cuda_free_async(s.d_soft_runs, stream);
    if (s.d_sep_pos) (void)gecko_cuda_free_async(s.d_sep_pos, stream);
    if (s.d_iupac_pos) (void)gecko_cuda_free_async(s.d_iupac_pos, stream);
    if (s.d_iupac_byte) (void)gecko_cuda_free_async(s.d_iupac_byte, stream);
    memset(&s, 0, sizeof(s));
}

/* F15 + W3-F11b: Dynamic small-genome scratch sizing (19 MiB for 4 kb TYLCV, <= 608 MiB max:
 * d_hits 256 + d_hits_sorted 256 + d_out_frags 96; d_hit_flags & d_filt_count eliminated!) */
static int ensure_scratch(GeckoCudaScratch &sc, uint64_t lenX) {
    uint32_t want_hits = (uint32_t)GECKO_MAX_TILE_HITS;   /* 32M */
    uint32_t want_frags = (uint32_t)GECKO_MAX_TILE_FRAGS; /* 4M */
    if (lenX < (4ULL << 20)) {
        uint64_t scaled = std::max<uint64_t>(1ULL << 20, lenX * 4ULL);
        uint32_t p2 = 1U << 20;
        while (p2 < scaled && p2 < (uint32_t)GECKO_MAX_TILE_HITS) p2 <<= 1;
        want_hits = p2;
        want_frags = std::max<uint32_t>(128U << 10, want_hits >> 3);
    }
    if (!sc.h2d_stream) {
        CUDA_CHECK(cudaStreamCreateWithFlags(&sc.h2d_stream, cudaStreamNonBlocking));
    }
    if (!sc.seqx_ready_ev) {
        CUDA_CHECK(cudaEventCreateWithFlags(&sc.seqx_ready_ev, cudaEventDisableTiming));
    }
    if (sc.allocated && sc.hits_cap >= want_hits && sc.frags_cap >= want_frags) return 0;

    if (sc.d_hits)        { cudaFree(sc.d_hits);        sc.d_hits = nullptr; }
    if (sc.d_hits_sorted) { cudaFree(sc.d_hits_sorted); sc.d_hits_sorted = nullptr; }
    if (sc.d_out_frags)   { cudaFree(sc.d_out_frags);   sc.d_out_frags = nullptr; }
    sc.hits_cap = 0U;
    sc.frags_cap = 0U;
    sc.allocated = false;

    CUDA_CHECK(gecko_cuda_malloc_persistent(&sc.d_hits, (size_t)want_hits * sizeof(uint64_t)));
    CUDA_CHECK(gecko_cuda_malloc_persistent(&sc.d_hits_sorted, (size_t)want_hits * sizeof(uint64_t)));
    CUDA_CHECK(gecko_cuda_malloc_persistent(&sc.d_out_frags, (size_t)want_frags * sizeof(GpuFrag)));
    if (!sc.d_hit_count)  CUDA_CHECK(gecko_cuda_malloc_persistent(&sc.d_hit_count, sizeof(uint32_t)));
    if (!sc.d_long_count) CUDA_CHECK(gecko_cuda_malloc_persistent(&sc.d_long_count, sizeof(uint32_t)));
    if (!sc.d_frag_count) CUDA_CHECK(gecko_cuda_malloc_persistent(&sc.d_frag_count, sizeof(uint32_t)));
    if (!sc.d_stats_buf)  CUDA_CHECK(gecko_cuda_malloc_persistent(&sc.d_stats_buf, 4 * sizeof(uint32_t))); /* [0..1]: bypass stats, [2..3]: u64 prerej_out */
    sc.hits_cap = want_hits;
    sc.frags_cap = want_frags;
    sc.allocated = true;
    return 0;
}

static void free_scratch(GeckoCudaScratch &sc) {
    if (sc.h2d_stream) {
        (void)cudaStreamSynchronize(sc.h2d_stream);
        (void)cudaStreamDestroy(sc.h2d_stream);
        sc.h2d_stream = nullptr;
    }
    if (sc.seqx_ready_ev) { (void)cudaEventDestroy(sc.seqx_ready_ev); sc.seqx_ready_ev = nullptr; }
    if (sc.d_hits) (void)cudaFree(sc.d_hits);
    if (sc.d_hits_sorted) (void)cudaFree(sc.d_hits_sorted);
    if (sc.d_out_frags) (void)cudaFree(sc.d_out_frags);
    if (sc.d_hit_count) (void)cudaFree(sc.d_hit_count);
    if (sc.d_long_count) (void)cudaFree(sc.d_long_count);
    if (sc.d_frag_count) (void)cudaFree(sc.d_frag_count);
    if (sc.d_stats_buf) (void)cudaFree(sc.d_stats_buf);
    if (sc.d_cub_temp) (void)cudaFree(sc.d_cub_temp);
    sc.stager.destroy();
    sc = GeckoCudaScratch{};
}

/* W3-F15a: Persistent CudaScratchPool (immortal construct-on-first-use singleton to avoid
 * C++ static destructor crashes after libcudart teardown at process exit). */
static inline uint64_t scratch_device_bytes(const GeckoCudaScratch &sc) {
    uint64_t bytes = (uint64_t)sc.cub_temp_cap;
    if (sc.allocated) {
        bytes += (uint64_t)sc.hits_cap * sizeof(uint64_t) * 2ULL;
        bytes += (uint64_t)sc.frags_cap * sizeof(GpuFrag);
    }
    return bytes;
}

static inline uint64_t scratch_total_cached_bytes(const GeckoCudaScratch &sc) {
    return scratch_device_bytes(sc) + (uint64_t)sc.stager.slot_cap * 2ULL;
}

static inline bool parse_scratch_pool_enabled_env() {
    const char *env = std::getenv("GECKO_CUDA_SCRATCH_POOL");
    if (!env) return true;
    return gecko_parse_profile_str(env);
}

using GpuScratchPool = GeckoScratchPoolCore<
    GeckoCudaScratch,
    uint64_t (*)(const GeckoCudaScratch &),
    void (*)(GeckoCudaScratch &)>;

static GpuScratchPool &get_scratch_pool() {
    static GpuScratchPool *pool = new GpuScratchPool(
        &scratch_total_cached_bytes,
        &free_scratch,
        parse_scratch_pool_enabled_env(),
        /*initial_max_idle=*/4);
    return *pool;
}

struct GeckoCudaRefHandle {
    GpuSeqBuf seqY;
    GpuSeqBuf seqY_rc;
    int wl;
    uint64_t seed_mask;
    uint32_t freq_limit;
    uint32_t num_slabs;
    int l2_cache_bytes;
    bool is_spaced;
    bool soft_mask;
    bool compare_reverse;
    bool is_minimizer;
    bool is_wide_vals;
    bool scratch_healthy;
    cudaStream_t stream;
    uint32_t *d_global_dropped_bm; /* F15: built once for multi-slab contiguous freq_limit > 0 */
    GpuRefIndex idx;
    GpuMinIndex min_idx;
    GeckoCudaScratch scratch;
    GeckoCudaProfile prof;
};

/* Per-worker non-blocking stream + pooled scratch workspace for concurrent multi-stream
 * querying against a shared read-only GeckoCudaRefHandle. */
struct GeckoCudaQueryCtx {
    cudaStream_t stream = nullptr;
    GeckoCudaScratch scratch;
    GeckoCudaProfile prof;
    bool scratch_healthy = true;
};

static int parse_query_mode_env() {
    const char *env = std::getenv("GECKO_CUDA_QUERY_MODE");
    if (!env || env[0] == '\0') return GECKO_QMODE_AUTO;
    if (strcmp(env, "monolithic") == 0) return GECKO_QMODE_MONOLITHIC;
    if (strcmp(env, "l2part") == 0) return GECKO_QMODE_L2_PART;
    if (strcmp(env, "hybrid") == 0) return GECKO_QMODE_HYBRID;
    return GECKO_QMODE_AUTO;
}

static const char *query_mode_name(int mode, bool is_direct) {
    if (is_direct) return "direct";
    switch (mode) {
        case GECKO_QMODE_MONOLITHIC: return "monolithic";
        case GECKO_QMODE_L2_PART:    return "l2part";
        case GECKO_QMODE_HYBRID:     return "hybrid";
        default:                     return "auto";
    }
}

static uint32_t choose_cuda_slab_count(
    uint64_t total_valid_kmers,
    uint64_t owned_scratch_bytes,
    bool is_wide_vals
) {
    if (total_valid_kmers == 0ULL) return 1U;

    uint64_t max_kmers_per_slab = 0ULL;
    if (const char *env = std::getenv("GECKO_CUDA_MAX_SLAB_KMERS")) {
        unsigned long long parsed = std::strtoull(env, nullptr, 10);
        if (parsed >= 100000ULL) {
            max_kmers_per_slab = (uint64_t)parsed;
        }
    }

    if (max_kmers_per_slab == 0ULL) {
        size_t free_vram = 0, total_vram = 0;
        if (gecko_cuda_vram_info(free_vram, total_vram)) {
            /* Reserve VRAM for query sequence, aliased tile scratch (<= 640 MiB max:
             * d_hits 256 + d_hits_sorted 256 + d_out_frags 128), CUB temp, and bitmaps,
             * avoiding double-counting already-owned pooled scratch bytes. */
            size_t base_reserve = std::max<size_t>(896ULL << 20, free_vram / 5ULL);
            size_t reserve = (base_reserve > owned_scratch_bytes + (256ULL << 20))
                ? (base_reserve - (size_t)owned_scratch_bytes)
                : (256ULL << 20);
            size_t avail = (free_vram > reserve) ? (free_vram - reserve) : (256ULL << 20);
            /* Peak GPU build footprint: d_keys_a/b (16 B) + d_vals_a/b (8 or 16 B) + CUB temp + keep (~6 B) */
            uint64_t bytes_per_kmer = is_wide_vals ? 38ULL : 30ULL;
            max_kmers_per_slab = (uint64_t)(avail / bytes_per_kmer);
            if (max_kmers_per_slab < 10000000ULL) max_kmers_per_slab = 10000000ULL;
            if (max_kmers_per_slab > 0x7FFFFFFFULL) max_kmers_per_slab = 0x7FFFFFFFULL;
        } else {
            return 1U;
        }
    }

    if (total_valid_kmers <= max_kmers_per_slab) return 1U;
    uint64_t slabs = (total_valid_kmers + max_kmers_per_slab - 1ULL) / max_kmers_per_slab;
    if (slabs < 2ULL) slabs = 2ULL;
    if (slabs > 256ULL) slabs = 256ULL;
    return (uint32_t)slabs;
}

extern "C" int gecko_cuda_probe(
    char *name_buf,
    size_t name_cap,
    int *sm_major,
    int *sm_minor,
    uint64_t *vram_bytes
) {
    int dev_count = 0;
    if (cudaGetDeviceCount(&dev_count) != cudaSuccess || dev_count == 0) {
        (void)cudaGetLastError();
        return -1;
    }
    cudaDeviceProp prop;
    if (cudaGetDeviceProperties(&prop, 0) != cudaSuccess) {
        (void)cudaGetLastError();
        return -1;
    }
    if (name_buf && name_cap > 0) {
        strncpy(name_buf, prop.name, name_cap - 1);
        name_buf[name_cap - 1] = '\0';
    }
    if (sm_major) *sm_major = prop.major;
    if (sm_minor) *sm_minor = prop.minor;
    if (vram_bytes) *vram_bytes = (uint64_t)prop.totalGlobalMem;
    return 0;
}

extern "C" int gecko_cuda_mem_info(uint64_t *free_bytes, uint64_t *total_bytes) {
    if (cudaSetDevice(0) != cudaSuccess) {
        (void)cudaGetLastError();
        return -1;
    }
    size_t f = 0, t = 0;
    if (!gecko_cuda_vram_info(f, t)) {
        return -1;
    }
    if (free_bytes) *free_bytes = (uint64_t)f;
    if (total_bytes) *total_bytes = (uint64_t)t;
    return 0;
}

/* W3-F12a: Warm up device 0 primary CUDA context on background thread during ref FASTA load */
extern "C" int gecko_cuda_warmup(void) {
    int dev_count = 0;
    if (cudaGetDeviceCount(&dev_count) != cudaSuccess || dev_count == 0) {
        (void)cudaGetLastError();
        return -1;
    }
    if (cudaSetDevice(0) != cudaSuccess) {
        (void)cudaGetLastError();
        return -1;
    }
    if (cudaFree(0) != cudaSuccess) {
        (void)cudaGetLastError();
        return -1;
    }
    return 0;
}

static void destroy_uploaded_query(GeckoCudaUploadedQuery *uq) {
    if (!uq) return;
    if (uq->stream) {
        free_gpu_seq_async(uq->seqX, uq->stream);
        (void)cudaStreamSynchronize(uq->stream);
    } else {
        free_gpu_seq(uq->seqX);
    }
    uq->stager.destroy();
    if (uq->ready_ev)      { cudaEventDestroy(uq->ready_ev);      uq->ready_ev = nullptr; }
    if (uq->prof_start)    { cudaEventDestroy(uq->prof_start);    uq->prof_start = nullptr; }
    if (uq->prof_stop)     { cudaEventDestroy(uq->prof_stop);     uq->prof_stop = nullptr; }
    if (uq->prof_bm_start) { cudaEventDestroy(uq->prof_bm_start); uq->prof_bm_start = nullptr; }
    if (uq->prof_bm_stop)  { cudaEventDestroy(uq->prof_bm_stop);  uq->prof_bm_stop = nullptr; }
    if (uq->stream)        { cudaStreamDestroy(uq->stream);       uq->stream = nullptr; }
    delete uq;
}

/* W3-F12a: Async seqX H2D upload + GPU fill_runs_bitmap on dedicated non-blocking stream.
 * Graceful OOM fallback: on any CUDA error, cleans up cleanly and returns nullptr so caller
 * falls back to uploading seqX after prepare_ref releases temporary SortPairs buffers. */
extern "C" GeckoCudaUploadedQuery *gecko_cuda_upload_query_async(
    const GeckoPackedSeqHost *query_seq
) {
    if (!query_seq) return nullptr;
    if (cudaSetDevice(0) != cudaSuccess) {
        (void)cudaGetLastError();
        return nullptr;
    }

    auto *uq = new GeckoCudaUploadedQuery{};
    if (cudaStreamCreateWithFlags(&uq->stream, cudaStreamNonBlocking) != cudaSuccess ||
        cudaEventCreateWithFlags(&uq->ready_ev, cudaEventDisableTiming) != cudaSuccess) {
        (void)cudaGetLastError();
        destroy_uploaded_query(uq);
        return nullptr;
    }

    if (gecko_cuda_profile_enabled()) {
        if (cudaEventCreate(&uq->prof_start) == cudaSuccess &&
            cudaEventCreate(&uq->prof_stop) == cudaSuccess &&
            cudaEventCreate(&uq->prof_bm_start) == cudaSuccess &&
            cudaEventCreate(&uq->prof_bm_stop) == cudaSuccess) {
            (void)cudaEventRecord(uq->prof_start, uq->stream);
        } else {
            (void)cudaGetLastError();
            if (uq->prof_start)    { cudaEventDestroy(uq->prof_start);    uq->prof_start = nullptr; }
            if (uq->prof_stop)     { cudaEventDestroy(uq->prof_stop);     uq->prof_stop = nullptr; }
            if (uq->prof_bm_start) { cudaEventDestroy(uq->prof_bm_start); uq->prof_bm_start = nullptr; }
            if (uq->prof_bm_stop)  { cudaEventDestroy(uq->prof_bm_stop);  uq->prof_bm_stop = nullptr; }
        }
    }

    if (upload_packed_seq_stream(
            query_seq, uq->seqX, &uq->stager, uq->stream,
            /*wait_host_done=*/false,
            uq->prof_bm_start, uq->prof_bm_stop, &uq->prof_bm_recorded,
            /*use_async_pool=*/true) != 0) {
        (void)cudaGetLastError();
        destroy_uploaded_query(uq);
        return nullptr;
    }

    if (uq->prof_stop) {
        if (cudaEventRecord(uq->prof_stop, uq->stream) == cudaSuccess) {
            uq->prof_recorded = true;
        }
    }
    if (cudaEventRecord(uq->ready_ev, uq->stream) != cudaSuccess) {
        (void)cudaGetLastError();
        destroy_uploaded_query(uq);
        return nullptr;
    }
    return uq;
}

extern "C" void gecko_cuda_free_uploaded_query(GeckoCudaUploadedQuery *uq) {
    destroy_uploaded_query(uq);
}

extern "C" GeckoCudaRefHandle *gecko_cuda_prepare_ref(
    const GeckoPackedSeqHost *ref_seq,
    const GeckoCudaConfig *cfg
) {
    if (!ref_seq || !cfg) return nullptr;
    int dev_count = 0;
    if (cudaGetDeviceCount(&dev_count) != cudaSuccess || dev_count == 0) {
        (void)cudaGetLastError();
        return nullptr;
    }
    if (cudaSetDevice(0) != cudaSuccess) {
        (void)cudaGetLastError();
        return nullptr;
    }

    int wl = cfg->wl;
    uint64_t seed_mask = cfg->seed_mask;
    uint32_t freq_limit = cfg->freq_limit;

    auto *h = new GeckoCudaRefHandle{};
    if (cudaStreamCreateWithFlags(&h->stream, cudaStreamNonBlocking) != cudaSuccess) {
        (void)cudaGetLastError();
        delete h;
        return nullptr;
    }
    h->prof.init(gecko_cuda_profile_enabled());
    std::chrono::steady_clock::time_point t_prep_start{};
    if (h->prof.enabled) {
        t_prep_start = std::chrono::steady_clock::now();
    }

    /* W3-F15a: Automatically check out persistent scratch workspace from CudaScratchPool */
    bool pool_hit = get_scratch_pool().checkout(h->scratch);
    h->scratch_healthy = true;
    h->prof.scratch_pool_hit = pool_hit;

    /* Evict any OTHER idle pool entries if free VRAM is below 2 GiB */
    if (get_scratch_pool().idle_count() > 0) {
        size_t free_vram = 0, total_vram = 0;
        if (gecko_cuda_vram_info(free_vram, total_vram) && free_vram < (2ULL << 30)) {
            get_scratch_pool().release_all();
        }
    }

    h->wl = wl;
    uint64_t span_mask = (wl == 32) ? ~0ULL : ((1ULL << (2 * wl)) - 1ULL);
    h->seed_mask = (seed_mask != 0ULL) ? seed_mask : span_mask;
    h->freq_limit = freq_limit;
    h->num_slabs = 1U;
    h->is_spaced = (h->seed_mask != span_mask);
    h->soft_mask = (cfg->soft_mask != 0U);
    h->compare_reverse = (cfg->compare_reverse != 0U);
    h->is_minimizer = false;
    h->is_wide_vals = (ref_seq->len >= (1ULL << 31)) || gecko_cuda_force_64bit();
    h->d_global_dropped_bm = nullptr;

    /* F16: Query hardware L2 cache size once for L2-resident partitioned probe auto-tuning */
    int dev = 0;
    cudaGetDevice(&dev);
    int l2_bytes = 0;
    h->l2_cache_bytes = 4 << 20;
    if (cudaDeviceGetAttribute(&l2_bytes, cudaDevAttrL2CacheSize, dev) == cudaSuccess && l2_bytes > 0) {
        h->l2_cache_bytes = l2_bytes;
    }

    bool y_bm_recorded = false;
    if (h->prof.enabled) {
        (void)cudaEventRecord(h->prof.h2d_start, h->stream);
    }
    if (upload_packed_seq_stream(
            ref_seq, h->seqY, &h->scratch.stager, h->stream,
            /*wait_host_done=*/true,
            h->prof.enabled ? h->prof.h2d_bm_start : nullptr,
            h->prof.enabled ? h->prof.h2d_bm_stop : nullptr,
            &y_bm_recorded) != 0) {
        /* W3-M3 Fix 3: Drain stream before freeing pinned stager & device buffers */
        (void)cudaStreamSynchronize(h->stream);
        h->scratch_healthy = false;
        h->prof.destroy();
        free_scratch(h->scratch);
        free_gpu_seq(h->seqY);
        (void)cudaStreamDestroy(h->stream);
        delete h;
        return nullptr;
    }
    if (h->prof.enabled) {
        float ms = 0.0f;
        if (cudaEventRecord(h->prof.h2d_stop, h->stream) == cudaSuccess &&
            cudaEventSynchronize(h->prof.h2d_stop) == cudaSuccess &&
            cudaEventElapsedTime(&ms, h->prof.h2d_start, h->prof.h2d_stop) == cudaSuccess) {
            h->prof.upload_y_ms = (double)ms;
        }
        if (y_bm_recorded &&
            cudaEventElapsedTime(&ms, h->prof.h2d_bm_start, h->prof.h2d_bm_stop) == cudaSuccess) {
            h->prof.fill_bm_y_ms = (double)ms;
        }
    }

    if (h->compare_reverse) {
        h->seqY_rc.len = ref_seq->len;
        h->seqY_rc.n_seps = ref_seq->n_seps;
        h->seqY_rc.n_iupac = ref_seq->n_iupac;

        size_t bits_words = (size_t)((ref_seq->len + 31ULL) / 32ULL) + 2;
        CUDA_CHECK_VOID(gecko_cuda_malloc_persistent(&h->seqY_rc.d_bits, bits_words * sizeof(uint64_t)));
        CUDA_CHECK_VOID(cudaMemsetAsync(h->seqY_rc.d_bits + (bits_words - 2), 0, 2 * sizeof(uint64_t), h->stream));

        if (h->seqY.d_special_bm) {
            size_t bm_words = (size_t)((ref_seq->len + 31ULL) / 32ULL) + 2;
            CUDA_CHECK_VOID(gecko_cuda_malloc_persistent(&h->seqY_rc.d_special_bm, bm_words * sizeof(uint32_t)));
            CUDA_CHECK_VOID(cudaMemsetAsync(h->seqY_rc.d_special_bm + (bm_words - 2), 0, 2 * sizeof(uint32_t), h->stream));
            uint64_t cw = gecko_coarse_special_words(ref_seq->len);
            if (cw > 0ULL) {
                CUDA_CHECK_VOID(gecko_cuda_malloc_persistent(&h->seqY_rc.d_special_bm_coarse, (size_t)cw * sizeof(uint32_t)));
                h->seqY_rc.special_bm_coarse_words = cw;
                CUDA_CHECK_VOID(cudaMemsetAsync(
                    h->seqY_rc.d_special_bm_coarse + (cw - 2ULL), 0, 2 * sizeof(uint32_t), h->stream));
            }
        }

        gpu_build_revcomp_2bit(
            h->seqY.d_bits,
            h->seqY_rc.d_bits,
            h->seqY.d_special_bm,
            h->seqY_rc.d_special_bm,
            ref_seq->len,
            &h->prof,
            h->stream,
            h->seqY_rc.d_special_bm_coarse);

        if (ref_seq->n_seps > 0 && ref_seq->sep_pos) {
            std::vector<uint64_t> rev_seps(ref_seq->n_seps);
            for (uint32_t k = 0; k < ref_seq->n_seps; k++) {
                rev_seps[k] = ref_seq->len - 1ULL - ref_seq->sep_pos[ref_seq->n_seps - 1U - k];
            }
            CUDA_CHECK_VOID(gecko_cuda_malloc_persistent(&h->seqY_rc.d_sep_pos, (size_t)ref_seq->n_seps * sizeof(uint64_t)));
            (void)upload_h2d_staged_stream(
                h->seqY_rc.d_sep_pos, rev_seps.data(),
                (size_t)ref_seq->n_seps * sizeof(uint64_t), &h->scratch.stager, h->stream);
            (void)h->scratch.stager.sync_all();
        }
        if (ref_seq->n_iupac > 0 && ref_seq->iupac_pos && ref_seq->iupac_byte) {
            std::vector<uint64_t> rev_pos(ref_seq->n_iupac);
            std::vector<uint8_t> rev_byte(ref_seq->n_iupac);
            for (uint32_t k = 0; k < ref_seq->n_iupac; k++) {
                uint32_t src_i = ref_seq->n_iupac - 1U - k;
                rev_pos[k] = ref_seq->len - 1ULL - ref_seq->iupac_pos[src_i];
                rev_byte[k] = comp_iupac_host(ref_seq->iupac_byte[src_i]);
            }
            CUDA_CHECK_VOID(gecko_cuda_malloc_persistent(&h->seqY_rc.d_iupac_pos, (size_t)ref_seq->n_iupac * sizeof(uint64_t)));
            CUDA_CHECK_VOID(gecko_cuda_malloc_persistent(&h->seqY_rc.d_iupac_byte, (size_t)ref_seq->n_iupac * sizeof(uint8_t)));
            (void)upload_h2d_staged_stream(
                h->seqY_rc.d_iupac_pos, rev_pos.data(),
                (size_t)ref_seq->n_iupac * sizeof(uint64_t), &h->scratch.stager, h->stream);
            (void)upload_h2d_staged_stream(
                h->seqY_rc.d_iupac_byte, rev_byte.data(),
                (size_t)ref_seq->n_iupac * sizeof(uint8_t), &h->scratch.stager, h->stream);
            (void)h->scratch.stager.sync_all();
        }
    }

    /* Extreme VRAM pressure guard: release large pooled tile buffers before index build if < 512 MiB free */
    if (h->scratch.allocated) {
        size_t free_vram = 0, total_vram = 0;
        if (gecko_cuda_vram_info(free_vram, total_vram) && free_vram < (512ULL << 20)) {
            if (h->scratch.d_hits)        { (void)cudaFree(h->scratch.d_hits);        h->scratch.d_hits = nullptr; }
            if (h->scratch.d_hits_sorted) { (void)cudaFree(h->scratch.d_hits_sorted); h->scratch.d_hits_sorted = nullptr; }
            if (h->scratch.d_out_frags)   { (void)cudaFree(h->scratch.d_out_frags);   h->scratch.d_out_frags = nullptr; }
            h->scratch.hits_cap = 0U;
            h->scratch.frags_cap = 0U;
            h->scratch.allocated = false;
        }
    }
    uint64_t owned_sc_bytes = scratch_device_bytes(h->scratch);

    /* W3-F14: Try 100% lossless GPU Canonical Minimizer Super-Seeding (w/ HF exact-k overflow CSR)
     * when eligible; cleanly fall back to exact/multi-slab if VRAM or GECKO_CUDA_MAX_SLAB_KMERS rejects it. */
    uint64_t total_valid = 0ULL;
    bool want_min = gecko_cuda_should_use_minimizer(
                        cfg->seeding_mode, wl, h->is_spaced, cfg->two_hit_window, freq_limit,
                        cfg->max_transitions)
                    && ref_seq->len >= (uint64_t)wl;
    if (want_min) {
        if (gpu_build_min_index(
                h->seqY.view(), wl, freq_limit, owned_sc_bytes,
                h->scratch.d_cub_temp, h->scratch.cub_temp_cap,
                h->min_idx, h->is_wide_vals, &h->prof, h->stream)) {
            h->is_minimizer = true;
            h->num_slabs = 1U;
            total_valid = h->min_idx.n_raw_min;
            h->prof.is_minimizer = true;
            h->prof.min_kp = h->min_idx.kp;
            h->prof.min_w = h->min_idx.w;
            h->prof.min_ref_occs = h->min_idx.n_raw_min;
            h->prof.min_ovf_buckets = h->min_idx.ovf_routed_keys;
            h->prof.min_ovf_kmers = h->min_idx.ovf_n_kept;
        }
    }

    if (!h->is_minimizer) {
        /* F15: Single count + ExclusiveSum pass reused directly in single-slab gpu_build_ref_index */
        uint64_t *d_chunk_offsets = nullptr;
        uint32_t num_chunks = 0U;
        total_valid = gpu_count_valid_kmers(
            h->seqY.view(), wl, h->scratch.d_cub_temp, h->scratch.cub_temp_cap,
            d_chunk_offsets, num_chunks, &h->prof, h->stream);

        h->num_slabs = choose_cuda_slab_count(total_valid, owned_sc_bytes, h->is_wide_vals);
        if (freq_limit == 0U && total_valid <= 0x7FFFFFFFULL) {
            h->num_slabs = 1U;
        }
        if (h->num_slabs == 1U) {
            h->idx = gpu_build_ref_index(
                h->seqY.view(), wl, h->seed_mask, freq_limit,
                h->scratch.d_cub_temp, h->scratch.cub_temp_cap,
                0U, 256U, d_chunk_offsets, (uint32_t)total_valid, true,
                h->is_wide_vals, &h->prof, h->stream);
            if (d_chunk_offsets) (void)cudaFree(d_chunk_offsets);
        } else {
            if (d_chunk_offsets) (void)cudaFree(d_chunk_offsets);
            /* F15: Build global 1-bit dropped bitmap once for multi-slab contiguous when drops are possible */
            if (!h->is_spaced && freq_limit > 0U && (uint64_t)freq_limit < total_valid) {
                h->d_global_dropped_bm = gpu_build_global_dropped_bitmap(
                    h->seqY.view(), wl, h->seed_mask, freq_limit, h->num_slabs,
                    h->scratch.d_cub_temp, h->scratch.cub_temp_cap,
                    h->is_wide_vals, &h->prof, h->stream);
            }
        }
    }

    /* Ensure all reference buffers and index tables are fully materialized before any concurrent
     * worker stream reads them, and before freeing transient seqY GPU run arrays. */
    (void)cudaStreamSynchronize(h->stream);
    if (h->seqY.d_special_runs) { (void)cudaFree(h->seqY.d_special_runs); h->seqY.d_special_runs = nullptr; }
    if (h->seqY.d_soft_runs)    { (void)cudaFree(h->seqY.d_soft_runs);    h->seqY.d_soft_runs = nullptr; }

    if (h->prof.enabled) {
        double total_ms = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - t_prep_start).count();
        uint64_t rep_valid = h->is_minimizer
            ? (uint64_t)h->min_idx.n_raw_min
            : ((h->num_slabs == 1U) ? (uint64_t)h->idx.n_valid : total_valid);
        uint32_t rep_kept = h->is_minimizer
            ? (h->min_idx.n_kept_main + h->min_idx.ovf_n_kept)
            : ((h->num_slabs == 1U) ? h->idx.n_kept : 0U);
        int rep_bbits = h->is_minimizer
            ? h->min_idx.bucket_bits
            : ((h->num_slabs == 1U) ? h->idx.bucket_bits : 0);
        int rep_direct = (!h->is_minimizer && h->num_slabs == 1U && h->idx.is_direct_csr) ? 1 : 0;
        fprintf(
            stderr,
            "[gecko-cuda-profile] prepare_gpu total_ms=%.2f upload_y_ms=%.2f fill_bm_y_ms=%.2f "
            "revcomp_ms=%.2f count_ms=%.2f extract_ms=%.2f sort_pairs_ms=%.2f freq_filter_ms=%.2f "
            "sel_vals_ms=%.2f sel_tags_ms=%.2f bucket_ms=%.2f global_drop_ms=%.2f "
            "slabs=%u valid=%llu kept=%u bucket_bits=%d direct=%d l2_kib=%d "
            "seeding=%s coords=%s min_kp=%d min_w=%d min_ref_occs=%u min_ovf_buckets=%u min_ovf_kmers=%u "
            "min_extract_ms=%.2f min_hf_ms=%.2f min_ovf_ms=%.2f scratch_pool=%s\n",
            total_ms, h->prof.upload_y_ms, h->prof.fill_bm_y_ms,
            h->prof.revcomp_ms, h->prof.count_valid_ms, h->prof.extract_kmers_ms,
            h->prof.sort_pairs_ms, h->prof.freq_filter_ms,
            h->prof.select_vals_ms, h->prof.select_tags_ms, h->prof.bucket_build_ms,
            h->prof.global_dropped_ms,
            h->num_slabs, (unsigned long long)rep_valid, rep_kept, rep_bbits, rep_direct,
            h->l2_cache_bytes / 1024,
            h->prof.is_minimizer ? "minimizer" : "exact",
            h->is_wide_vals ? "64bit" : "32bit",
            h->prof.min_kp, h->prof.min_w, h->prof.min_ref_occs,
            h->prof.min_ovf_buckets, h->prof.min_ovf_kmers,
            h->prof.min_extract_ms, h->prof.min_hf_ms, h->prof.min_ovf_ms,
            h->prof.scratch_pool_hit ? "hit" : "miss");
    }

    return h;
}

extern "C" int gecko_cuda_ref_is_minimizer(const GeckoCudaRefHandle *h) {
    return (h && h->is_minimizer) ? 1 : 0;
}

extern "C" int gecko_cuda_ref_supports_concurrent(const GeckoCudaRefHandle *h) {
    return (h && (h->is_minimizer || h->num_slabs == 1U)) ? 1 : 0;
}

extern "C" GeckoCudaQueryCtx *gecko_cuda_query_ctx_create(void) {
    if (cudaSetDevice(0) != cudaSuccess) {
        (void)cudaGetLastError();
        return nullptr;
    }
    auto *ctx = new GeckoCudaQueryCtx{};
    if (cudaStreamCreateWithFlags(&ctx->stream, cudaStreamNonBlocking) != cudaSuccess) {
        (void)cudaGetLastError();
        delete ctx;
        return nullptr;
    }
    ctx->prof.init(gecko_cuda_profile_enabled());
    bool pool_hit = get_scratch_pool().checkout(ctx->scratch);
    ctx->scratch_healthy = true;
    ctx->prof.scratch_pool_hit = pool_hit;
    return ctx;
}

extern "C" void gecko_cuda_query_ctx_destroy(GeckoCudaQueryCtx *ctx) {
    if (!ctx) return;
    ctx->prof.destroy();
    bool can_recycle = ctx->scratch_healthy && !ctx->scratch.stager.failed;
    if (can_recycle) {
        if (cudaPeekAtLastError() != cudaSuccess) {
            can_recycle = false;
        } else {
            cudaError_t e0 = ctx->stream ? cudaStreamSynchronize(ctx->stream) : cudaSuccess;
            cudaError_t e1 = ctx->scratch.h2d_stream
                ? cudaStreamSynchronize(ctx->scratch.h2d_stream)
                : cudaSuccess;
            if (e0 != cudaSuccess || e1 != cudaSuccess || cudaPeekAtLastError() != cudaSuccess) {
                can_recycle = false;
            } else {
                ctx->scratch.stager.slot_in_use[0] = false;
                ctx->scratch.stager.slot_in_use[1] = false;
                ctx->scratch.stager.next_slot = 0;
            }
        }
    } else if (ctx->stream) {
        (void)cudaStreamSynchronize(ctx->stream);
    }
    get_scratch_pool().checkin(std::move(ctx->scratch), can_recycle);
    ctx->scratch = GeckoCudaScratch{};
    if (ctx->stream) {
        (void)cudaStreamDestroy(ctx->stream);
        ctx->stream = nullptr;
    }
    delete ctx;
}

static int run_query_and_extend_impl(
    const GeckoCudaRefHandle *h,
    GeckoCudaScratch &scratch,
    GeckoCudaProfile &prof,
    bool &scratch_healthy,
    cudaStream_t stream,
    int l2_cache_budget,
    const GeckoPackedSeqHost *query_seq,
    GeckoCudaUploadedQuery *uq,
    const GeckoCudaConfig *cfg,
    GeckoCudaResult *out
) {
    if (!h || (!query_seq && !uq) || !cfg || !out) return -1;
    memset(out, 0, sizeof(*out));

    uint32_t min_len = cfg->min_len;
    float sim_th = cfg->sim_th;
    int match_score = cfg->match_score;
    int mismatch_penalty = cfg->mismatch_penalty;
    int transition_penalty = cfg->transition_penalty;
    int n_penalty = cfg->n_penalty;
    uint32_t two_hit_window = cfg->two_hit_window;
    uint8_t max_transitions = cfg->max_transitions;

    if (h->is_minimizer && (two_hit_window > 0U || max_transitions > 0U)) {
        return -1;
    }

    if (cudaSetDevice(0) != cudaSuccess) {
        scratch_healthy = false;
        return -1;
    }

    prof.reset_query_counters();
    prof.is_minimizer = h->is_minimizer;
    prof.two_hit_window = two_hit_window;
    std::chrono::steady_clock::time_point t_q_start{};
    if (prof.enabled) {
        t_q_start = std::chrono::steady_clock::now();
    }

    uint64_t lenX = uq ? uq->seqX.len : query_seq->len;
    bool use_wide_coords = h->is_wide_vals
        || (lenX >= (1ULL << 31))
        || (h->seqY.len >= (1ULL << 31))
        || gecko_cuda_force_64bit();

    {
        std::chrono::steady_clock::time_point t_sc{};
        if (prof.enabled) t_sc = std::chrono::steady_clock::now();
        if (ensure_scratch(scratch, lenX) != 0) {
            scratch_healthy = false;
            free_scratch(scratch);
            return -1;
        }
        if (prof.enabled) {
            prof.ensure_scratch_ms = std::chrono::duration<double, std::milli>(
                std::chrono::steady_clock::now() - t_sc).count();
        }
    }

    GpuSeqBuf local_seqX{};
    bool owns_local_seqX = (uq == nullptr);
    GpuRefIndex transient_idx{};
    bool has_transient_idx = false;
    cudaEvent_t seqx_ready_ev = nullptr;
    bool waited_seqx = false;
    GpuFrag *host_frags_buf = nullptr;
    size_t host_frags_len = 0;
    size_t host_frags_cap = 0;

    /* W3-M3 Fix 4 / W4-F7: Centralized error teardown freeing host_frags_buf, transient_idx & local_seqX */
    auto fail_cleanup = [&](const char *ctx_name, cudaError_t err, int rc = -1) -> int {
        if (err != cudaSuccess) {
            fprintf(stderr, "CUDA error in %s: %s\n", ctx_name, cudaGetErrorString(err));
        }
        scratch_healthy = false;
        (void)cudaStreamSynchronize(stream);
        if (scratch.h2d_stream) (void)cudaStreamSynchronize(scratch.h2d_stream);
        if (host_frags_buf) {
            free(host_frags_buf);
            host_frags_buf = nullptr;
            host_frags_len = 0;
            host_frags_cap = 0;
        }
        if (has_transient_idx) {
            gpu_free_ref_index(transient_idx);
            has_transient_idx = false;
        }
        if (owns_local_seqX) {
            free_gpu_seq_async(local_seqX, stream);
            (void)cudaStreamSynchronize(stream);
            owns_local_seqX = false;
        }
        return rc;
    };

    if (owns_local_seqX) {
        if (prof.enabled) {
            (void)cudaEventRecord(prof.h2d_start, scratch.h2d_stream);
        }
        if (upload_packed_seq_stream(
                query_seq, local_seqX, &scratch.stager, scratch.h2d_stream,
                /*wait_host_done=*/false,
                prof.enabled ? prof.h2d_bm_start : nullptr,
                prof.enabled ? prof.h2d_bm_stop : nullptr,
                &prof.h2d_bm_recorded,
                /*use_async_pool=*/true) != 0) {
            return fail_cleanup("upload_packed_seq_stream(seqX)", cudaSuccess);
        }
        if (prof.enabled) {
            if (cudaEventRecord(prof.h2d_stop, scratch.h2d_stream) == cudaSuccess) {
                prof.h2d_recorded = true;
            }
        }
        cudaError_t ev_err = cudaEventRecord(scratch.seqx_ready_ev, scratch.h2d_stream);
        if (ev_err != cudaSuccess) {
            return fail_cleanup("cudaEventRecord(seqx_ready_ev)", ev_err);
        }
        seqx_ready_ev = scratch.seqx_ready_ev;
    } else {
        seqx_ready_ev = uq->ready_ev;
        prof.upload_x_overlapped = true;
    }

    uint64_t *d_hits = scratch.d_hits;
    uint64_t *d_hits_sorted = scratch.d_hits_sorted;
    GpuFrag *d_out_frags = scratch.d_out_frags;
    uint32_t *d_hit_count = scratch.d_hit_count;
    uint32_t *d_long_count = scratch.d_long_count;
    uint32_t *d_frag_count = scratch.d_frag_count;
    uint32_t *d_stats_buf = scratch.d_stats_buf;
    uint32_t hits_cap = scratch.hits_cap;
    uint32_t frags_cap = scratch.frags_cap;

    GpuSeqView viewX = uq ? uq->seqX.view() : local_seqX.view();
    GpuSeqView viewY = h->seqY.view();
    GpuSeqView viewY_rc = h->compare_reverse ? h->seqY_rc.view() : viewY;

    /* W4-F7: Zero-double-copy realloc-backed fragment accumulation transferred directly to out->frags.
     * Exact-size allocation on first non-empty tile (0% slack for single-tile workloads) and
     * 1.5x geometric growth on subsequent tiles, with leak-free OOM fallback. */
    auto ensure_frags_cap = [&](size_t add_n) -> bool {
        if (add_n > SIZE_MAX - host_frags_len) return false;
        size_t need = host_frags_len + add_n;
        if (need <= host_frags_cap) return true;
        size_t new_cap = (host_frags_cap == 0)
            ? need
            : (host_frags_cap + (host_frags_cap >> 1) + 1024U);
        if (new_cap < need) new_cap = need;
        if (new_cap > SIZE_MAX / sizeof(GpuFrag)) {
            if (need > SIZE_MAX / sizeof(GpuFrag)) return false;
            new_cap = need;
        }
        GpuFrag *new_buf = (GpuFrag *)realloc(host_frags_buf, new_cap * sizeof(GpuFrag));
        if (!new_buf) {
            if (new_cap > need && need <= SIZE_MAX / sizeof(GpuFrag)) {
                new_buf = (GpuFrag *)realloc(host_frags_buf, need * sizeof(GpuFrag));
                if (new_buf) {
                    host_frags_buf = new_buf;
                    host_frags_cap = need;
                    return true;
                }
            }
            return false;
        }
        host_frags_buf = new_buf;
        host_frags_cap = new_cap;
        return true;
    };

    const bool use_64_dedup = (viewX.len >= (1ULL << 31))
                           || (viewY.len >= (1ULL << 31))
                           || use_wide_coords;

    /* W4-F10: Density-aware initial tile sizing + sticky adaptive tile halving so zero hits
     * and zero fragments are dropped while avoiding repeated tile-overflow retries. */
    uint32_t eff_seed_weight = (h->idx.seed_weight > 0U)
        ? h->idx.seed_weight
        : (h->is_spaced ? (gecko_popcount64(h->seed_mask) / 2U) : (uint32_t)h->wl);
    const char *env_pr = getenv("GECKO_CUDA_PREREJECT");
    bool prereject_active = (env_pr != nullptr && env_pr[0] == '1')
                         && (h->num_slabs == 1U)
                         && h->idx.is_direct_csr
                         && (h->is_spaced || max_transitions > 0U)
                         && (two_hit_window == 0U)
                         && (min_len >= 32U);
    uint64_t init_tile_bp = gecko_choose_init_tile_bp(
        h->is_minimizer, h->wl, eff_seed_weight, h->is_spaced,
        h->idx.n_kept, max_transitions, h->soft_mask, prereject_active, hits_cap);

    /* W3-F15b: Eliminate tile-boundary splits of gapped --two-hit pairs via minimal tile overlap */
    uint64_t th_overlap = 0ULL;
    if (two_hit_window > 0U) {
        th_overlap = std::min<uint64_t>((uint64_t)h->wl + (uint64_t)two_hit_window, init_tile_bp / 4ULL);
    }
    uint64_t tile_step = (init_tile_bp > th_overlap) ? (init_tile_bp - th_overlap) : init_tile_bp;

    std::vector<std::pair<uint64_t, uint64_t>> base_tiles;
    for (uint64_t ts = 0; ts < lenX; ) {
        uint64_t te = std::min<uint64_t>(ts + init_tile_bp, lenX);
        base_tiles.push_back({ts, te});
        if (te == lenX) break;
        ts += tile_step;
    }
    std::reverse(base_tiles.begin(), base_tiles.end());

    int env_query_mode = parse_query_mode_env();
    int last_mode_for_prof = env_query_mode;
    bool last_is_direct_for_prof = false;
    bool recorded_tile0_stats = false;

    if (h->is_minimizer) {
        out->index_kept = h->min_idx.n_kept_main + h->min_idx.ovf_n_kept;
        out->index_valid = h->min_idx.n_raw_min;
        out->bucket_bits = h->min_idx.bucket_bits;

        if (!waited_seqx && seqx_ready_ev) {
            cudaError_t w_err = cudaStreamWaitEvent(stream, seqx_ready_ev, 0);
            if (w_err != cudaSuccess) {
                return fail_cleanup("cudaStreamWaitEvent(seqx_ready_ev)", w_err);
            }
            waited_seqx = true;
        }

        last_mode_for_prof = (env_query_mode == GECKO_QMODE_MONOLITHIC)
            ? GECKO_QMODE_MONOLITHIC
            : GECKO_QMODE_L2_PART;

        uint64_t adaptive_max_tile_bp = init_tile_bp;
        std::vector<std::pair<uint64_t, uint64_t>> tile_stack = base_tiles;
        while (!tile_stack.empty()) {
            uint64_t tile_start = tile_stack.back().first;
            uint64_t tile_end = tile_stack.back().second;
            tile_stack.pop_back();
            uint64_t tlen = tile_end - tile_start;
            if (tlen > adaptive_max_tile_bp && tlen > 1ULL) {
                uint64_t mid = tile_start + tlen / 2ULL;
                tile_stack.push_back({mid, tile_end});
                tile_stack.push_back({tile_start, mid});
                continue;
            }
            if (prof.enabled) prof.num_tiles++;

            HitKeyLayout key_layout = make_hit_key_layout(
                tile_start, tile_end, viewY.len, h->wl, h->compare_reverse);

            uint32_t raw_leftmax = 0U;
            bool hit_overflow = false;
            uint64_t *tile_sorted_hits = d_hits;
            uint64_t *tile_long_seeds = d_hits_sorted;

            uint32_t n_hits = gpu_query_tile_minimizer(
                viewX, viewY, h->min_idx,
                h->wl, h->compare_reverse,
                tile_start, tile_end, key_layout,
                l2_cache_budget, env_query_mode,
                d_hits, d_hits_sorted, d_hit_count,
                scratch.d_cub_temp, scratch.cub_temp_cap,
                hits_cap, raw_leftmax, hit_overflow,
                tile_sorted_hits, tile_long_seeds,
                use_wide_coords, &prof, stream);

            if (hit_overflow && tlen > 1ULL) {
                uint64_t half_bp = tlen / 2ULL;
                if (half_bp > 0ULL && half_bp < adaptive_max_tile_bp) {
                    adaptive_max_tile_bp = half_bp;
                }
                uint64_t mid = tile_start + half_bp;
                tile_stack.push_back({mid, tile_end});
                tile_stack.push_back({tile_start, mid});
                continue;
            }
            if (n_hits == 0U) {
                out->leftmax_hits += raw_leftmax;
                continue;
            }

            bool frag_overflow = false;
            uint32_t n_frags = gpu_extend_tile_two_tier(
                tile_sorted_hits, n_hits, key_layout, viewX, viewY, viewY_rc,
                h->wl, /*seed_flags=*/2U, min_len, sim_th, match_score, mismatch_penalty, transition_penalty, n_penalty,
                tile_long_seeds, d_long_count, hits_cap, scratch.d_cub_temp, scratch.cub_temp_cap,
                d_out_frags, d_frag_count, frags_cap, frag_overflow, use_wide_coords, &prof, stream);
            if (frag_overflow && tlen > 1ULL) {
                uint64_t half_bp = tlen / 2ULL;
                if (half_bp > 0ULL && half_bp < adaptive_max_tile_bp) {
                    adaptive_max_tile_bp = half_bp;
                }
                uint64_t mid = tile_start + half_bp;
                tile_stack.push_back({mid, tile_end});
                tile_stack.push_back({tile_start, mid});
                continue;
            }

            out->leftmax_hits += raw_leftmax;
            out->filtered_hits += n_hits;
            out->extended_hits += n_hits;

            if (n_frags > 0U) {
                const GpuFrag *tile_frags_dev = d_out_frags;
                if (n_frags > 4096U) {
                    CudaEventScope ev_dd(&prof, &prof.dedup_frags_ms, stream);
                    n_frags = gpu_dedup_tile_frags(
                        d_out_frags, n_frags, use_64_dedup,
                        d_hits, d_hits_sorted, hits_cap,
                        scratch.d_cub_temp, scratch.cub_temp_cap,
                        tile_frags_dev, stream);
                }
                if (n_frags > 0U) {
                    if (!ensure_frags_cap((size_t)n_frags)) {
                        return fail_cleanup("realloc(host_frags_buf)", cudaSuccess, -2);
                    }
                    std::chrono::steady_clock::time_point t_d2h{};
                    if (prof.enabled) t_d2h = std::chrono::steady_clock::now();
                    if (download_d2h_staged(
                            host_frags_buf + host_frags_len,
                            tile_frags_dev,
                            (size_t)n_frags * sizeof(GpuFrag),
                            &scratch.stager,
                            stream) != 0) {
                        return fail_cleanup("download_d2h_staged", cudaSuccess);
                    }
                    host_frags_len += (size_t)n_frags;
                    if (prof.enabled) {
                        prof.d2h_frags_ms += std::chrono::duration<double, std::milli>(
                            std::chrono::steady_clock::now() - t_d2h).count();
                    }
                }
            }
        }
    } else {
        uint64_t adaptive_max_tile_bp = init_tile_bp;
        for (uint32_t slab = 0; slab < h->num_slabs; slab++) {
            const GpuRefIndex *active_idx = &h->idx;
            if (h->num_slabs > 1U) {
                uint32_t part_start = (slab * 256U) / h->num_slabs;
                uint32_t part_end = ((slab + 1U) * 256U) / h->num_slabs;
                if (part_start >= part_end) continue;
                std::chrono::steady_clock::time_point t_slab{};
                if (prof.enabled) t_slab = std::chrono::steady_clock::now();
                transient_idx = gpu_build_ref_index(
                    viewY, h->wl, h->seed_mask, h->freq_limit,
                    scratch.d_cub_temp, scratch.cub_temp_cap,
                    part_start, part_end, nullptr, 0U, false,
                    h->is_wide_vals, nullptr, stream);
                has_transient_idx = true;
                if (prof.enabled) {
                    prof.slab_rebuild_ms += std::chrono::duration<double, std::milli>(
                        std::chrono::steady_clock::now() - t_slab).count();
                }
                transient_idx.d_dropped_bitmap = h->d_global_dropped_bm;
                transient_idx.owns_dropped_bitmap = false;
                transient_idx.has_global_dropped_bm = !h->is_spaced;
                active_idx = &transient_idx;
            }

            out->index_kept += active_idx->n_kept;
            out->index_valid += active_idx->n_valid;
            out->bucket_bits = active_idx->bucket_bits;

            /* Ensure async seqX H2D + fill_runs_bitmap_kernel has completed on device before
             * the first query kernel reads viewX (placed AFTER slab-0 index build for overlap!). */
            if (!waited_seqx && seqx_ready_ev) {
                cudaError_t w_err = cudaStreamWaitEvent(stream, seqx_ready_ev, 0);
                if (w_err != cudaSuccess) {
                    return fail_cleanup("cudaStreamWaitEvent(seqx_ready_ev)", w_err);
                }
                waited_seqx = true;
            }

            /* F16 + W3-F13b + W4-F10: Regime-optimal adaptive query mode per slab.
             * Large Packed Direct-CSR (weight 12: 64 MiB d_bucket_off) uses P=32 L2-partitioning
             * for BOTH T=0 and T=1; small Direct-CSR (weight <= 10) naturally falls back to
             * monolithic inside gpu_query_tile_left_maximal when choose_l2_part_plan returns P=1. */
            int slab_query_mode = env_query_mode;
            if (active_idx->is_direct_csr) {
                if (slab_query_mode == GECKO_QMODE_AUTO) {
                    slab_query_mode = GECKO_QMODE_L2_PART;
                }
            } else if (max_transitions > 0U) {
                slab_query_mode = GECKO_QMODE_MONOLITHIC;
            } else if (slab_query_mode == GECKO_QMODE_AUTO) {
                if (!active_idx->d_tags) {
                    slab_query_mode = GECKO_QMODE_MONOLITHIC;
                } else if (!active_idx->d_ref_non_unique_bm) {
                    slab_query_mode = GECKO_QMODE_L2_PART;
                }
            }
            last_is_direct_for_prof = active_idx->is_direct_csr;

            std::vector<std::pair<uint64_t, uint64_t>> tile_stack = base_tiles;
            while (!tile_stack.empty()) {
                uint64_t tile_start = tile_stack.back().first;
                uint64_t tile_end = tile_stack.back().second;
                tile_stack.pop_back();
                uint64_t tlen = tile_end - tile_start;
                if (tlen > adaptive_max_tile_bp && tlen > 1ULL) {
                    uint64_t mid = tile_start + tlen / 2ULL;
                    uint64_t right_ts = (two_hit_window > 0U && tlen > 4ULL * th_overlap)
                        ? (mid - th_overlap)
                        : mid;
                    tile_stack.push_back({right_ts, tile_end});
                    tile_stack.push_back({tile_start, mid});
                    continue;
                }
                if (prof.enabled) prof.num_tiles++;

                HitKeyLayout key_layout = make_hit_key_layout(
                    tile_start, tile_end, viewY.len, h->wl, h->compare_reverse);

                uint32_t raw_leftmax = 0U;
                uint32_t tile_th_drop = 0U;
                uint64_t tile_prerej = 0ULL;
                bool hit_overflow = false;
                uint64_t tile_valid_q = 0ULL;
                uint64_t tile_bypassed_q = 0ULL;
                bool probe_auto_sample = (slab_query_mode == GECKO_QMODE_AUTO);
                int run_mode = probe_auto_sample ? GECKO_QMODE_HYBRID : slab_query_mode;
                bool want_stats = (max_transitions == 0U) &&
                                  (probe_auto_sample ||
                                   (prof.enabled && !recorded_tile0_stats && active_idx->d_ref_non_unique_bm != nullptr));

                uint64_t *tile_sorted_hits = d_hits;
                uint64_t *tile_long_seeds = d_hits_sorted;

                uint32_t n_hits = gpu_query_tile_left_maximal(
                    viewX, viewY, viewY_rc, *active_idx,
                    h->wl, h->seed_mask, h->compare_reverse, two_hit_window, max_transitions,
                    min_len, sim_th, match_score, mismatch_penalty, transition_penalty,
                    tile_start, tile_end, key_layout,
                    l2_cache_budget, run_mode,
                    d_stats_buf,
                    d_hits, d_hits_sorted, d_out_frags, d_hit_count,
                    scratch.d_cub_temp, scratch.cub_temp_cap,
                    hits_cap, raw_leftmax, hit_overflow,
                    tile_sorted_hits, tile_long_seeds,
                    use_wide_coords,
                    want_stats ? &tile_valid_q : nullptr,
                    want_stats ? &tile_bypassed_q : nullptr,
                    &tile_th_drop, &tile_prerej, &prof, stream);

                if (want_stats && !recorded_tile0_stats && tile_valid_q > 0ULL) {
                    prof.tile0_valid_q = tile_valid_q;
                    prof.tile0_bypassed_q = tile_bypassed_q;
                    recorded_tile0_stats = true;
                }

                if (probe_auto_sample && tile_valid_q >= 65536ULL) {
                    if (tile_bypassed_q * 10ULL < tile_valid_q) {
                        slab_query_mode = GECKO_QMODE_L2_PART; /* < 10% bypassed: skip anchor probes */
                    } else {
                        slab_query_mode = GECKO_QMODE_HYBRID;  /* >= 10% bypassed: keep Hybrid */
                    }
                }
                last_mode_for_prof = (slab_query_mode == GECKO_QMODE_AUTO) ? run_mode : slab_query_mode;

                if (hit_overflow && tlen > 1ULL) {
                    uint64_t half_bp = tlen / 2ULL;
                    if (half_bp > 0ULL && half_bp < adaptive_max_tile_bp) {
                        adaptive_max_tile_bp = half_bp;
                    }
                    uint64_t mid = tile_start + half_bp;
                    uint64_t right_ts = (two_hit_window > 0U && tlen > 4ULL * th_overlap)
                        ? (mid - th_overlap)
                        : mid;
                    tile_stack.push_back({right_ts, tile_end});
                    tile_stack.push_back({tile_start, mid});
                    continue;
                }
                if (n_hits == 0U) {
                    out->leftmax_hits += (uint64_t)raw_leftmax + tile_prerej;
                    out->filtered_hits += tile_prerej;
                    out->extended_hits += tile_prerej;
                    prof.two_hit_dropped += tile_th_drop;
                    continue;
                }

                bool frag_overflow = false;
                bool inexact_seed = h->is_spaced || (max_transitions > 0U);
                bool sp_pref_nonneg = gecko_spaced_prefix_nonneg(
                    h->wl, h->seed_mask, h->is_spaced,
                    match_score, mismatch_penalty, transition_penalty, max_transitions);
                uint32_t seed_flags = (inexact_seed ? 1U : 0U) | (sp_pref_nonneg ? 2U : 0U);
                uint32_t n_frags = gpu_extend_tile_two_tier(
                    tile_sorted_hits, n_hits, key_layout, viewX, viewY, viewY_rc,
                    h->wl, seed_flags, min_len, sim_th, match_score, mismatch_penalty, transition_penalty, n_penalty,
                    tile_long_seeds, d_long_count, hits_cap, scratch.d_cub_temp, scratch.cub_temp_cap,
                    d_out_frags, d_frag_count, frags_cap, frag_overflow, use_wide_coords, &prof, stream);
                if (frag_overflow && tlen > 1ULL) {
                    uint64_t half_bp = tlen / 2ULL;
                    if (half_bp > 0ULL && half_bp < adaptive_max_tile_bp) {
                        adaptive_max_tile_bp = half_bp;
                    }
                    uint64_t mid = tile_start + half_bp;
                    uint64_t right_ts = (two_hit_window > 0U && tlen > 4ULL * th_overlap)
                        ? (mid - th_overlap)
                        : mid;
                    tile_stack.push_back({right_ts, tile_end});
                    tile_stack.push_back({tile_start, mid});
                    continue;
                }

                out->leftmax_hits += (uint64_t)raw_leftmax + tile_prerej;
                out->filtered_hits += (uint64_t)n_hits + tile_prerej;
                out->extended_hits += (uint64_t)n_hits + tile_prerej;
                prof.two_hit_dropped += tile_th_drop;

                if (n_frags > 0U) {
                    const GpuFrag *tile_frags_dev = d_out_frags;
                    if (n_frags > 4096U) {
                        CudaEventScope ev_dd(&prof, &prof.dedup_frags_ms, stream);
                        n_frags = gpu_dedup_tile_frags(
                            d_out_frags, n_frags, use_64_dedup,
                            d_hits, d_hits_sorted, hits_cap,
                            scratch.d_cub_temp, scratch.cub_temp_cap,
                            tile_frags_dev, stream);
                    }
                    if (n_frags > 0U) {
                        if (!ensure_frags_cap((size_t)n_frags)) {
                            return fail_cleanup("realloc(host_frags_buf)", cudaSuccess, -2);
                        }
                        std::chrono::steady_clock::time_point t_d2h{};
                        if (prof.enabled) t_d2h = std::chrono::steady_clock::now();
                        if (download_d2h_staged(
                                host_frags_buf + host_frags_len,
                                tile_frags_dev,
                                (size_t)n_frags * sizeof(GpuFrag),
                                &scratch.stager,
                                stream) != 0) {
                            return fail_cleanup("download_d2h_staged", cudaSuccess);
                        }
                        host_frags_len += (size_t)n_frags;
                        if (prof.enabled) {
                            prof.d2h_frags_ms += std::chrono::duration<double, std::milli>(
                                std::chrono::steady_clock::now() - t_d2h).count();
                        }
                    }
                }
            }

            if (has_transient_idx) {
                gpu_free_ref_index(transient_idx);
                has_transient_idx = false;
            }
        }
    }

    /* Stream-local sync (never cudaDeviceSynchronize) so concurrent GPU streams run unblocked! */
    cudaError_t sync_err = cudaStreamSynchronize(stream);
    if (sync_err != cudaSuccess) {
        return fail_cleanup("cudaStreamSynchronize", sync_err);
    }

    if (prof.enabled) {
        float ms = 0.0f;
        if (uq) {
            if (uq->prof_recorded &&
                cudaEventElapsedTime(&ms, uq->prof_start, uq->prof_stop) == cudaSuccess) {
                prof.upload_x_ms = (double)ms;
            }
            if (uq->prof_bm_recorded &&
                cudaEventElapsedTime(&ms, uq->prof_bm_start, uq->prof_bm_stop) == cudaSuccess) {
                prof.fill_bm_x_ms = (double)ms;
            }
        } else {
            if (prof.h2d_recorded &&
                cudaEventElapsedTime(&ms, prof.h2d_start, prof.h2d_stop) == cudaSuccess) {
                prof.upload_x_ms = (double)ms;
            }
            if (prof.h2d_bm_recorded &&
                cudaEventElapsedTime(&ms, prof.h2d_bm_start, prof.h2d_bm_stop) == cudaSuccess) {
                prof.fill_bm_x_ms = (double)ms;
            }
        }
        double total_ms = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - t_q_start).count();
        double bypass_pct = (prof.tile0_valid_q > 0ULL)
            ? (100.0 * (double)prof.tile0_bypassed_q / (double)prof.tile0_valid_q)
            : 0.0;
        fprintf(
            stderr,
            "[gecko-cuda-profile] query_gpu total_ms=%.2f scratch_ms=%.2f upload_x_ms=%.2f "
            "fill_bm_x_ms=%.2f upload_x_ovl=%d slab_idx_ms=%.2f l2_pre_bypass_ms=%.2f "
            "l2_count_ms=%.2f l2_scatter_ms=%.2f l2_probe_ms=%.2f mono_probe_ms=%.2f "
            "prerej_ms=%.2f prerej_drop=%llu "
            "sort_hits_ms=%.2f extend_short_ms=%.2f extend_long_ms=%.2f dedup_ms=%.2f d2h_ms=%.2f "
            "mode=%s P=%u slabs=%u tiles=%u tile0_bypass_pct=%.2f valid_q0=%llu "
            "bypass_q0=%llu raw_hits=%llu ext_hits=%llu long_seeds=%llu frags=%llu "
            "seeding=%s coords=%s two_hit_ms=%.2f two_hit_w=%u two_hit_drop=%llu scratch_pool=%s\n",
            total_ms, prof.ensure_scratch_ms, prof.upload_x_ms,
            prof.fill_bm_x_ms, prof.upload_x_overlapped ? 1 : 0,
            prof.slab_rebuild_ms, prof.l2_pre_bypass_ms,
            prof.l2_count_ms, prof.l2_scatter_ms, prof.l2_probe_ms,
            prof.mono_probe_ms, prof.prerej_ms, (unsigned long long)prof.prerej_dropped,
            prof.sort_hits_ms,
            prof.extend_short_ms, prof.extend_long_ms, prof.dedup_frags_ms, prof.d2h_frags_ms,
            query_mode_name(last_mode_for_prof, last_is_direct_for_prof),
            prof.l2_part_P, h->num_slabs, prof.num_tiles, bypass_pct,
            (unsigned long long)prof.tile0_valid_q,
            (unsigned long long)prof.tile0_bypassed_q,
            (unsigned long long)out->leftmax_hits,
            (unsigned long long)out->extended_hits,
            (unsigned long long)prof.long_seeds,
            (unsigned long long)host_frags_len,
            prof.is_minimizer ? "minimizer" : "exact",
            use_wide_coords ? "64bit" : "32bit",
            prof.two_hit_ms, prof.two_hit_window,
            (unsigned long long)prof.two_hit_dropped,
            prof.scratch_pool_hit ? "hit" : "miss");
    }

    if (owns_local_seqX) {
        if (!waited_seqx && seqx_ready_ev) {
            (void)cudaStreamWaitEvent(stream, seqx_ready_ev, 0);
        }
        free_gpu_seq_async(local_seqX, stream);
    }

    if (host_frags_len > 0) {
        out->frags = host_frags_buf;
        out->n_frags = (uint64_t)host_frags_len;
        host_frags_buf = nullptr;
        host_frags_len = 0;
        host_frags_cap = 0;
    } else if (host_frags_buf) {
        free(host_frags_buf);
        host_frags_buf = nullptr;
        host_frags_cap = 0;
    }
    return 0;
}

extern "C" int gecko_cuda_query_and_extend(
    GeckoCudaRefHandle *h,
    const GeckoPackedSeqHost *query_seq,
    const GeckoCudaConfig *cfg,
    GeckoCudaResult *out
) {
    if (!h) return -1;
    return run_query_and_extend_impl(
        h, h->scratch, h->prof, h->scratch_healthy, h->stream,
        h->l2_cache_bytes, query_seq, nullptr, cfg, out);
}

extern "C" int gecko_cuda_query_and_extend_uploaded(
    GeckoCudaRefHandle *h,
    GeckoCudaUploadedQuery *uq,
    const GeckoCudaConfig *cfg,
    GeckoCudaResult *out
) {
    if (!h) return -1;
    return run_query_and_extend_impl(
        h, h->scratch, h->prof, h->scratch_healthy, h->stream,
        h->l2_cache_bytes, nullptr, uq, cfg, out);
}

extern "C" int gecko_cuda_query_and_extend_ctx(
    const GeckoCudaRefHandle *h,
    GeckoCudaQueryCtx *ctx,
    const GeckoPackedSeqHost *query_seq,
    const GeckoCudaConfig *cfg,
    GeckoCudaResult *out
) {
    if (!h || !ctx) return -1;
    /* Partition L2 cache budget across concurrent streams to prevent L2 hash thrashing on 4 MiB T4 */
    int shared_l2 = std::max(512 * 1024, h->l2_cache_bytes / 2);
    return run_query_and_extend_impl(
        h, ctx->scratch, ctx->prof, ctx->scratch_healthy, ctx->stream,
        shared_l2, query_seq, nullptr, cfg, out);
}

extern "C" void gecko_cuda_free_ref(GeckoCudaRefHandle *h) {
    if (!h) return;
    h->prof.destroy();
    gpu_free_min_index(h->min_idx);
    gpu_free_ref_index(h->idx);
    if (h->d_global_dropped_bm) (void)cudaFree(h->d_global_dropped_bm);
    free_gpu_seq(h->seqY);
    free_gpu_seq(h->seqY_rc);

    /* W3-F15a: Recycle scratch back to CudaScratchPool ONLY after stream drain & clean health check */
    bool can_recycle = h->scratch_healthy && !h->scratch.stager.failed;
    if (can_recycle) {
        if (cudaPeekAtLastError() != cudaSuccess) {
            can_recycle = false;
        } else {
            cudaError_t e0 = h->stream ? cudaStreamSynchronize(h->stream) : cudaSuccess;
            cudaError_t e1 = h->scratch.h2d_stream
                ? cudaStreamSynchronize(h->scratch.h2d_stream)
                : cudaSuccess;
            if (e0 != cudaSuccess || e1 != cudaSuccess || cudaPeekAtLastError() != cudaSuccess) {
                can_recycle = false;
            } else {
                h->scratch.stager.slot_in_use[0] = false;
                h->scratch.stager.slot_in_use[1] = false;
                h->scratch.stager.next_slot = 0;
            }
        }
    } else if (h->stream) {
        (void)cudaStreamSynchronize(h->stream);
    }
    get_scratch_pool().checkin(std::move(h->scratch), can_recycle);
    h->scratch = GeckoCudaScratch{};
    if (h->stream) {
        (void)cudaStreamDestroy(h->stream);
        h->stream = nullptr;
    }
    delete h;
}

extern "C" void gecko_cuda_free_frags(GpuFrag *frags) {
    free(frags);
}

/* ---- W3-F15a: Persistent CudaScratchPool Control & Telemetry FFI ---- */
extern "C" void gecko_cuda_scratch_pool_release(void) {
    get_scratch_pool().release_all();
    gecko_cuda_trim_mempool(0);
}

extern "C" void gecko_cuda_scratch_pool_stats(GeckoCudaScratchPoolStats *out) {
    if (!out) return;
    *out = get_scratch_pool().stats();
}

extern "C" void gecko_cuda_scratch_pool_set_enabled(int enabled) {
    get_scratch_pool().set_enabled(enabled != 0);
}

extern "C" int gecko_cuda_scratch_pool_is_enabled(void) {
    return get_scratch_pool().is_enabled() ? 1 : 0;
}

extern "C" void gecko_cuda_scratch_pool_set_max_idle(size_t max_idle) {
    get_scratch_pool().set_max_idle(max_idle);
}

/* ---- Host-only C-ABI parity test wrappers (zero GPU calls, execute exact header logic) ---- */
extern "C" void gecko_cuda_fill_runs_bitmap_host_ref(
    const GeckoRun *runs,
    uint32_t n_runs,
    uint64_t len,
    uint32_t *out_bm
) {
    gecko_fill_runs_bitmap_host(runs, n_runs, len, out_bm);
}

extern "C" int gecko_cuda_parse_profile_env_str(const char *s) {
    return gecko_parse_profile_str(s) ? 1 : 0;
}

extern "C" uint64_t gecko_cuda_mix48_host(uint64_t canon_kp) {
    return gecko_mix48(canon_kp);
}

extern "C" uint64_t gecko_cuda_mix48_inv_host(uint64_t h48) {
    return gecko_mix48_inv(h48);
}

extern "C" int gecko_cuda_minimizer_params_host(int wl, int *out_kp, int *out_w) {
    int kp = 0, w = 0;
    if (!gecko_minimizer_params(wl, kp, w)) return 0;
    if (out_kp) *out_kp = kp;
    if (out_w) *out_w = w;
    return 1;
}

extern "C" void gecko_cuda_two_hit_scan_host(
    const uint64_t *sorted_hits,
    uint32_t n_hits,
    uint64_t tile_start,
    uint64_t tile_end,
    uint64_t lenY,
    int wl,
    int compare_reverse,
    uint32_t two_hit_window,
    uint8_t *out_flags
) {
    if (!sorted_hits || !out_flags || n_hits == 0U) return;
    HitKeyLayout lay = make_hit_key_layout(tile_start, tile_end, lenY, wl, compare_reverse != 0);
    uint64_t wl_u64 = (uint64_t)wl;
    uint64_t max_dist = wl_u64 + (uint64_t)two_hit_window;
    for (uint32_t i = 0U; i < n_hits; i++) {
        out_flags[i] = gecko_two_hit_scan_backward(sorted_hits, i, lay, wl_u64, max_dist);
    }
}
