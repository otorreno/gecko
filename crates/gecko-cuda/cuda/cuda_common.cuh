/*
 * cuda_common.cuh
 *
 * Shared constants, 2-bit PackedSeq device helpers, tile-relative key layout,
 * and C-ABI types for the modular GECKO CUDA + CUB backend linked into
 * gecko-cuda (Rust).
 */

#ifndef GECKO_RUST_CUDA_COMMON_CUH
#define GECKO_RUST_CUDA_COMMON_CUH

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <mutex>
#include <utility>
#include <vector>

#ifdef __CUDACC__
#include <cuda_runtime.h>
#include "cuda_cub_ops.cuh"
#define GECKO_HD __host__ __device__ __forceinline__
#else
#define GECKO_HD static inline
#endif

#define GECKO_EXTRACT_CHUNK_BP 4096U
#define GECKO_QUERY_TILE_BP    (16ULL * 1024ULL * 1024ULL)
#define GECKO_MAX_TILE_HITS    (32ULL * 1024ULL * 1024ULL)
#define GECKO_MAX_TILE_FRAGS   (4ULL * 1024ULL * 1024ULL)
#define GECKO_SHORT_CAP        128
#define GECKO_HIT_STAGE_CAP    1024U
#define GECKO_EXTEND_SEG_CAP   128U
#define GECKO_LONG_SEG_CAP     1024U
#define GECKO_COALESCE_WIDTH   (GECKO_LONG_SEG_CAP / GECKO_EXTEND_SEG_CAP)

#ifdef __CUDACC__
#define CUDA_CHECK(call)                                                        \
    do {                                                                        \
        cudaError_t _err = (call);                                              \
        if (_err != cudaSuccess) {                                              \
            fprintf(stderr, "CUDA error at %s:%d: %s\n",                        \
                    __FILE__, __LINE__, cudaGetErrorString(_err));              \
            return -1;                                                          \
        }                                                                       \
    } while (0)

#define CUDA_CHECK_VOID(call)                                                   \
    do {                                                                        \
        cudaError_t _err = (call);                                              \
        if (_err != cudaSuccess) {                                              \
            fprintf(stderr, "CUDA error at %s:%d: %s\n",                        \
                    __FILE__, __LINE__, cudaGetErrorString(_err));              \
            exit(1);                                                            \
        }                                                                       \
    } while (0)
#endif /* __CUDACC__ */

enum GeckoCudaQueryMode : int {
    GECKO_QMODE_AUTO       = 0,
    GECKO_QMODE_MONOLITHIC = 1,
    GECKO_QMODE_L2_PART    = 2,
    GECKO_QMODE_HYBRID     = 3
};

/* 16-byte half-open [start, end) run descriptor for GPU bitmap materialization (supports >2.1 Gb) */
struct GeckoRun {
    uint64_t start; /* inclusive, half-open [start, end) */
    uint64_t end;   /* exclusive, <= len */
};
static_assert(sizeof(GeckoRun) == 16, "GeckoRun must be exactly 16 bytes");

/* Host-side zero-copy descriptor for Rust PackedSeq + run lists (replaces 60-120 MiB host bitmaps) */
struct GeckoPackedSeqHost {
    const uint64_t *bits;          /* (len + 31)/32 + 2 u64 words (LSB-first 2-bit/bp) */
    uint64_t bits_words;
    const GeckoRun *special_runs;  /* NULL or n_special_runs sorted disjoint [start, end) */
    const GeckoRun *soft_runs;     /* NULL or n_soft_runs sorted disjoint [start, end) */
    const uint64_t *sep_pos;       /* NULL or n_seps sorted SEQ_SEP positions */
    const uint64_t *iupac_pos;     /* NULL or n_iupac sorted IUPAC positions */
    const uint8_t  *iupac_byte;    /* NULL or n_iupac uppercase ASCII IUPAC bytes */
    uint64_t len;
    uint32_t n_special_runs;
    uint32_t n_soft_runs;
    uint32_t n_seps;
    uint32_t n_iupac;
    uint32_t soft_mask;            /* 1 if soft_runs apply to invalid_bm, else 0 */
    uint32_t _pad;
};
static_assert(sizeof(GeckoPackedSeqHost) == 88, "GeckoPackedSeqHost must be exactly 88 bytes");

/* Seeding mode values matching Rust gecko_core::pipeline::SeedingMode explicitly */
enum GeckoCudaSeedingMode : uint8_t {
    GECKO_SEEDING_EXACT     = 0U,
    GECKO_SEEDING_MINIMIZER = 1U,
    GECKO_SEEDING_AUTO      = 2U
};

/* Unified C-ABI config struct shared between Rust (lib.rs) and C++ (cuda_bridge.cu).
 * Strict 8-byte aligned 56-byte layout with zero implicit padding. */
struct GeckoCudaConfig {
    uint64_t seed_mask;          /* off  0: 0 for contiguous, else 2-bit spaced mask */
    uint32_t freq_limit;         /* off  8: max ref occs per strand (0 = drop all, UINT32_MAX = unlimited) */
    uint32_t min_len;            /* off 12: min HSP length in bp (used by query_and_extend) */
    uint32_t two_hit_window;     /* off 16: 0 = disabled, > 0 = inclusive two-hit window bp */
    float    sim_th;             /* off 20: min similarity % [0..100] */
    int32_t  wl;                 /* off 24: seed word length / span in [8..32] */
    int32_t  match_score;        /* off 28: > 0 */
    int32_t  mismatch_penalty;   /* off 32: >= 0 */
    int32_t  n_penalty;          /* off 36: >= 0 */
    uint8_t  soft_mask;          /* off 40: 0 or 1 */
    uint8_t  compare_reverse;    /* off 41: 0 or 1 */
    uint8_t  seeding_mode;       /* off 42: 0=Exact, 1=Minimizer, 2=Auto */
    uint8_t  max_transitions;    /* off 43: 0 = exact seed, 1 = 1-transition-tolerant seed */
    int32_t  transition_penalty; /* off 44: >= 0 (defaults to mismatch_penalty) */
    int32_t  xdrop;              /* off 48: < 0 = disabled (legacy fscore < 0), >= 0 = max drop from peak */
    uint32_t _pad_xdrop;         /* off 52: explicit tail pad to 8-byte alignment */
};
static_assert(sizeof(GeckoCudaConfig) == 56, "GeckoCudaConfig must be exactly 56 bytes");

/* Persistent CudaScratchPool telemetry counters (48 bytes, zero implicit padding) */
struct GeckoCudaScratchPoolStats {
    uint64_t hits;
    uint64_t misses;
    uint64_t recycles;
    uint64_t evictions;
    uint64_t idle_count;
    uint64_t cached_bytes;
};
static_assert(sizeof(GeckoCudaScratchPoolStats) == 48, "GeckoCudaScratchPoolStats must be exactly 48 bytes");

/* Device-side read-only view passed by value into CUDA kernels */
struct GpuSeqView {
    const uint64_t *bits;
    const uint32_t *special_bm;
    const uint32_t *special_bm_coarse; /* W4-F8: 1 bit per 1,024 bp (+2 zero pad words); nullptr iff special_bm == nullptr */
    const uint32_t *invalid_bm;
    const uint64_t *sep_pos;
    const uint64_t *iupac_pos;
    const uint8_t  *iupac_byte;
    uint64_t len;
    uint32_t n_seps;
    uint32_t n_iupac;
};

/* Device-side owning container for an uploaded or GPU-built 2-bit sequence */
struct GpuSeqBuf {
    uint64_t *d_bits;
    uint32_t *d_special_bm;
    uint32_t *d_special_bm_coarse;    /* W4-F8: nullable, freed in free_gpu_seq[_async] */
    uint64_t special_bm_coarse_words; /* W4-F8: 0 when d_special_bm_coarse == nullptr */
    uint32_t *d_invalid_bm;
    bool owns_invalid_bm;
    GeckoRun *d_special_runs; /* transient GPU run buffer freed in free_gpu_seq (or post-sync) */
    GeckoRun *d_soft_runs;    /* transient GPU run buffer freed in free_gpu_seq (or post-sync) */
    uint64_t *d_sep_pos;
    uint64_t *d_iupac_pos;
    uint8_t  *d_iupac_byte;
    uint64_t len;
    uint32_t n_seps;
    uint32_t n_iupac;

    GpuSeqView view() const {
        GpuSeqView v{};
        v.bits = d_bits;
        v.special_bm = d_special_bm;
        v.special_bm_coarse = d_special_bm_coarse;
        v.invalid_bm = d_invalid_bm;
        v.sep_pos = d_sep_pos;
        v.iupac_pos = d_iupac_pos;
        v.iupac_byte = d_iupac_byte;
        v.len = len;
        v.n_seps = n_seps;
        v.n_iupac = n_iupac;
        return v;
    }
};

/* W4-F9: Zero-memory-load 5-stage SWAR 2-bit bit-compress plan (cmem[0] value-passed, 0 B stack).
 * Order-preserving bijection packing 2*weight <= 24 care bits into [0 .. 2^(2*weight) - 1]
 * for any palindromic spaced seed of weight <= 12 and span <= 32. */
struct GeckoSpacedPextPlan {
    uint64_t mask;
    uint64_t mv[5];
    uint32_t weight;    /* care bases in 4..=12; wl when contiguous */
    uint32_t is_spaced; /* 1 if spaced, 0 if contiguous */
};
static_assert(sizeof(GeckoSpacedPextPlan) == 56, "GeckoSpacedPextPlan must be exactly 56 bytes");

struct GpuRefIndex {
    uint32_t *d_tags;              /* Hash-CSR: 32-bit hash tags sorted per bucket; Direct-CSR: nullptr */
    uint32_t *d_vals;              /* 32-bit fast path (< 2^31 bp): (posY << 1) | strand_bit */
    uint64_t *d_vals64;            /* 64-bit wide path (>= 2^31 bp): (posY << 1) | strand_bit */
    uint32_t *d_bucket_off;        /* num_buckets + 1 CSR offsets */
    uint32_t *d_dropped_bitmap;    /* 1-bit/bp dropped bitmap (owned iff owns_dropped_bitmap) */
    uint32_t *d_ref_non_unique_bm; /* W3-F13a: 1-bit/bp non-unique or palindromic ref k-mer bitmap (single-slab contiguous Hash-CSR only) */
    uint32_t n_valid;
    uint32_t n_kept;
    uint32_t num_buckets;          /* Exact bucket count */
    int bucket_bits;               /* 2*seed_weight for Direct-CSR; 14..26 for Hash-CSR */
    int shift_bits;                /* 0 for Direct-CSR; 64 - bucket_bits for Hash-CSR */
    int tag_shift;                 /* 0 for Direct-CSR; shift_bits - 32 for Hash-CSR */
    uint32_t part_start;           /* active coarse hash partition range [part_start .. part_end) in 0..256 */
    uint32_t part_end;
    uint32_t bucket_base;          /* 0 for Direct-CSR; part_start << (bucket_bits - 8) for Hash-CSR */
    uint32_t seed_weight;          /* W4-F9: effective care bases (wl for contiguous, popcount(eff_mask)/2 for spaced) */
    GeckoSpacedPextPlan pext_plan; /* W4-F9: 2-bit care-bit compression plan for Direct-CSR */
    bool is_direct_csr;            /* F14 + W4-F9: true iff contiguous or palindromic spaced weight <= 12 Direct-CSR */
    bool owns_dropped_bitmap;      /* F15: false when borrowing h->d_global_dropped_bm in multi-slab mode */
    bool has_global_dropped_bm;    /* F15: true iff dropped_bitmap reflects global drops across all slabs */
    bool is_wide_vals;             /* true iff d_vals64 is active instead of d_vals */
};

/* Compact 32-byte HSP output struct (matches Rust #[repr(C)] GpuFrag identically; supports >2.1 Gb) */
struct GpuFrag {
    uint64_t xStart;  /* raw data offset in seqX */
    uint64_t yStart;  /* raw data offset in seqY (f) or seqY_rc (r) */
    uint32_t length;  /* ungapped HSP length >= 1 */
    uint32_t ident;   /* exact identity count */
    uint32_t score;   /* peak HSP score */
    uint32_t flags;   /* bit 0 = strand (0 = 'f', 1 = 'r'); bits 1..31 = 0 */
};
static_assert(sizeof(GpuFrag) == 32, "GpuFrag must be exactly 32 bytes");

/* Unified C-ABI query/extend result struct (56 bytes, explicit filtered_hits for --two-hit) */
struct GeckoCudaResult {
    GpuFrag *frags;         /* off  0 */
    uint64_t n_frags;       /* off  8 */
    uint64_t leftmax_hits;  /* off 16: raw L/R-maximal hits prior to --two-hit */
    uint64_t filtered_hits; /* off 24: post-two-hit surviving hits (= leftmax_hits when disabled) */
    uint64_t extended_hits; /* off 32: hits handed to ungapped extension */
    uint32_t index_kept;    /* off 40 */
    uint32_t index_valid;   /* off 44 */
    int32_t  bucket_bits;   /* off 48 */
    uint32_t _pad;          /* off 52: explicit tail padding to 56 bytes */
};
static_assert(sizeof(GeckoCudaResult) == 56, "GeckoCudaResult must be exactly 56 bytes");

/* 32-byte value-passed tile-relative hit key descriptor (cmem[0], 0 bytes stack).
 * Supports lenX up to 2^63 and lenY up to ~137 Gb (37 diag bits + 26 x bits + 1 strand bit = 64). */
struct HitKeyLayout {
    int64_t  min_diag;     /* (int64_t)min_x - (int64_t)max_y */
    uint64_t min_x;        /* minimum possible posX in tile */
    uint64_t diag_mask;    /* (diag_bits >= 64) ? ~0ULL : ((1ULL << diag_bits) - 1ULL) */
    uint32_t x_mask;       /* (1U << x_bits) - 1U */
    uint8_t  x_bits;       /* in [1..31] */
    uint8_t  strand_shift; /* x_bits + diag_bits, in [2..63] */
    uint8_t  end_bit;      /* compare_reverse ? (strand_shift + 1) : strand_shift, in [2..64] */
    uint8_t  pad;
};
static_assert(sizeof(HitKeyLayout) == 32, "HitKeyLayout must be exactly 32 bytes");

static inline int ceil_log2_u64(uint64_t n) {
    if (n <= 1ULL) return 1;
    int bits = 0;
    uint64_t v = n - 1ULL;
    while (v > 0ULL) {
        v >>= 1;
        bits++;
    }
    return bits;
}

static inline HitKeyLayout make_hit_key_layout(
    uint64_t tile_start,
    uint64_t tile_end,
    uint64_t lenY,
    int wl,
    bool compare_reverse
) {
    HitKeyLayout lay{};
    /* cur_i in [max(tile_start, wl - 1), tile_end - 1], so posX = cur_i + 1 - wl
     * can precede tile_start by up to (wl - 1) bases. */
    uint64_t min_x = (tile_start >= (uint64_t)(wl - 1))
                         ? (tile_start - (uint64_t)(wl - 1))
                         : 0ULL;
    uint64_t max_x = (tile_end >= (uint64_t)wl) ? (tile_end - (uint64_t)wl) : 0ULL;
    uint64_t x_span = (max_x >= min_x) ? (max_x - min_x + 1ULL) : 1ULL;

    uint64_t max_y = (lenY >= (uint64_t)wl) ? (lenY - (uint64_t)wl) : 0ULL;
    int64_t min_diag = (int64_t)min_x - (int64_t)max_y;
    int64_t max_diag = (int64_t)max_x;
    uint64_t diag_span = (max_diag >= min_diag)
                             ? ((uint64_t)(max_diag - min_diag) + 1ULL)
                             : 1ULL;

    int x_bits = ceil_log2_u64(x_span);
    int diag_bits = ceil_log2_u64(diag_span);
    int strand_shift = x_bits + diag_bits;
    int total_bits = strand_shift + (compare_reverse ? 1 : 0);

    if (x_bits > 31 || diag_bits > 62 || strand_shift > 63 || total_bits > 64) {
        lay.min_diag = -(1LL << 31);
        lay.min_x = 0ULL;
        lay.diag_mask = 0xFFFFFFFFULL;
        lay.x_mask = 0x7FFFFFFFU;
        lay.x_bits = 31U;
        lay.strand_shift = 63U;
        lay.end_bit = compare_reverse ? 64U : 63U;
        lay.pad = 0U;
        return lay;
    }

    lay.min_diag = min_diag;
    lay.min_x = min_x;
    lay.diag_mask = (diag_bits >= 64) ? ~0ULL : ((1ULL << diag_bits) - 1ULL);
    lay.x_mask = (x_bits == 32) ? 0xFFFFFFFFU : ((1U << x_bits) - 1U);
    lay.x_bits = (uint8_t)x_bits;
    lay.strand_shift = (uint8_t)strand_shift;
    lay.end_bit = (uint8_t)total_bits;
    lay.pad = 0U;
    return lay;
}

/* ---- Pure host/device shared helpers (compilable under both nvcc and g++ -std=c++17) ---- */

/* W3-F11a: Matches gecko_core::profile_enabled() env parsing semantics verbatim */
static inline bool gecko_parse_profile_str(const char *val) {
    if (!val) return false;
    while (*val == ' ' || *val == '\t' || *val == '\r' || *val == '\n') val++;
    size_t len = 0;
    while (val[len] != '\0') len++;
    while (len > 0 && (val[len - 1] == ' ' || val[len - 1] == '\t' ||
                       val[len - 1] == '\r' || val[len - 1] == '\n')) {
        len--;
    }
    if (len == 0) return false;
    if (len == 1 && val[0] == '0') return false;
    auto eq_ci = [&](const char *lit, size_t n) -> bool {
        if (len != n) return false;
        for (size_t i = 0; i < n; i++) {
            char c = val[i];
            if (c >= 'A' && c <= 'Z') c = (char)(c - 'A' + 'a');
            if (c != lit[i]) return false;
        }
        return true;
    };
    if (eq_ci("false", 5) || eq_ci("no", 2) || eq_ci("off", 3)) return false;
    return true;
}

static inline bool gecko_cuda_profile_enabled() {
    static const bool enabled = gecko_parse_profile_str(std::getenv("GECKO_PROFILE"));
    return enabled;
}

/* Test / benchmark override to force the 64-bit GPU coordinate path on <2.1 Gb inputs */
static inline bool gecko_cuda_force_64bit() {
    return gecko_parse_profile_str(std::getenv("GECKO_CUDA_FORCE_64BIT"));
}

/* W3-F12b: Exact run-to-word span calculation shared by GPU fill_runs_bitmap_kernel & host tests.
 * Word indices are uint32_t (covers up to 2^32 * 32 = 137 Gb). */
GECKO_HD bool gecko_run_word_span(
    uint64_t start,
    uint64_t end,
    uint64_t len,
    uint32_t &w_s,
    uint32_t &mask_s,
    uint32_t &w_e,
    uint32_t &mask_e,
    uint32_t &inner_lo,
    uint32_t &inner_hi
) {
    uint64_t s = (start < len) ? start : len;
    uint64_t e = (end   < len) ? end   : len;
    if (s >= e) return false;
    w_s = (uint32_t)(s >> 5);
    uint32_t b_s = (uint32_t)(s & 31ULL);
    uint64_t last = e - 1ULL;
    w_e = (uint32_t)(last >> 5);
    uint32_t b_e = (uint32_t)(last & 31ULL);
    if (w_s == w_e) {
        mask_s = (0xFFFFFFFFU << b_s) & (0xFFFFFFFFU >> (31U - b_e));
        mask_e = 0U;
        inner_lo = 0U;
        inner_hi = 0U;
    } else {
        mask_s = 0xFFFFFFFFU << b_s;
        mask_e = 0xFFFFFFFFU >> (31U - b_e);
        inner_lo = w_s + 1U;
        inner_hi = w_e;
    }
    return true;
}

static inline void gecko_fill_runs_bitmap_host(
    const GeckoRun *runs,
    uint32_t n_runs,
    uint64_t len,
    uint32_t *bm
) {
    if (!runs || !bm || n_runs == 0U || len == 0ULL) return;
    for (uint32_t i = 0U; i < n_runs; i++) {
        uint32_t w_s, mask_s, w_e, mask_e, inner_lo, inner_hi;
        if (!gecko_run_word_span(runs[i].start, runs[i].end, len,
                                 w_s, mask_s, w_e, mask_e, inner_lo, inner_hi)) {
            continue;
        }
        bm[w_s] |= mask_s;
        if (w_s != w_e) {
            for (uint32_t w = inner_lo; w < inner_hi; w++) {
                bm[w] = 0xFFFFFFFFU;
            }
            bm[w_e] |= mask_e;
        }
    }
}

/* Invertible 64-bit bijection (MurmurHash3 fmix64) */
GECKO_HD uint64_t gecko_fmix64(uint64_t x) {
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33;
    return x;
}

/* Exact mathematical inverse of MurmurHash3 fmix64 (bijection on uint64_t) */
GECKO_HD uint64_t gecko_fmix64_inv(uint64_t x) {
    x ^= x >> 33;
    x *= 0x9cb4b2f8129337dbULL;
    x ^= x >> 33;
    x *= 0x4f74430c22a54005ULL;
    x ^= x >> 33;
    return x;
}

/* Reverse 32 packed 2-bit bases in a uint64_t */
GECKO_HD uint64_t gecko_reverse_32_2bit(uint64_t x) {
#ifdef __CUDA_ARCH__
    uint32_t lo = (uint32_t)x;
    uint32_t hi = (uint32_t)(x >> 32);
    uint32_t rhi = __byte_perm(lo, 0, 0x0123U);
    uint32_t rlo = __byte_perm(hi, 0, 0x0123U);
    uint64_t y = ((uint64_t)rhi << 32) | (uint64_t)rlo;
#else
    uint64_t y = __builtin_bswap64(x);
#endif
    y = ((y & 0x0F0F0F0F0F0F0F0FULL) << 4) | ((y >> 4) & 0x0F0F0F0F0F0F0F0FULL);
    y = ((y & 0x3333333333333333ULL) << 2) | ((y >> 2) & 0x3333333333333333ULL);
    return y;
}

/* Exact zero-memory-read palindrome test on a canonical masked k-mer (works for
 * all contiguous wl in 4..=32 AND all palindromic spaced seeds, even or odd span). */
GECKO_HD bool gecko_is_palindromic_canon(uint64_t canon, int wl, uint64_t eff_mask) {
    uint64_t rev = ((~gecko_reverse_32_2bit(canon)) >> (64 - 2 * wl)) & eff_mask;
    return rev == canon;
}

/* ---- W4-F7 / W4-F8: Dual-compiled prefix-nonneg, long-seg coalesce, dedup, warp-step & coarse special_bm ---- */

/* W4-F7: Exact static prefix-nonnegativity check matching gecko-core/src/stream.rs.
 * MUST return false whenever max_transitions > 0 (handled dynamically via gecko_all_seed_prefixes_nonneg). */
GECKO_HD bool gecko_spaced_prefix_nonneg(
    int wl,
    uint64_t seed_mask,
    bool is_spaced,
    int match_score,
    int mismatch_penalty,
    int transition_penalty,
    uint8_t max_transitions
) {
    if (max_transitions > 0U) return false;
    if (!is_spaced) return true;
    int64_t worst_pen = (mismatch_penalty >= transition_penalty)
        ? (int64_t)mismatch_penalty
        : (int64_t)transition_penalty;
    int64_t s = 0;
    for (int i = 0; i < wl; i++) {
        if (((seed_mask >> (2 * i)) & 3ULL) != 0ULL) {
            s += (int64_t)match_score;
        } else {
            s -= worst_pen;
        }
        if (s < 0) return false;
    }
    return true;
}

/* W4-F7: Exact dynamic register-only prefix-nonnegativity check over proper prefixes [0 .. wl - 2]
 * of a 2-bit LSB-first seed XOR diff. (Full seed prefix wl - 1 is checked via seed_fscore >= 0.) */
template <bool HAS_TS_PEN>
GECKO_HD bool gecko_all_seed_prefixes_nonneg(
    uint64_t diff,
    int wl,
    int match_score,
    int mismatch_penalty,
    int transition_penalty
) {
    if (diff == 0ULL) return true;
    int pref = 0;
    for (int i = 0; i < wl - 1; i++) {
        uint32_t d = (uint32_t)(diff & 3ULL);
        if (d == 0U) {
            pref += match_score;
        } else if constexpr (HAS_TS_PEN) {
            pref -= (d == 2U) ? transition_penalty : mismatch_penalty;
        } else {
            pref -= mismatch_penalty;
        }
        if (pref < 0) return false;
        diff >>= 2;
    }
    return true;
}

/* W4-F7: Collision-free 64-bit (strand, raw_diag) sort/scan key for GpuFrag (valid up to 2^62 bp). */
GECKO_HD uint64_t gecko_frag_sd_key64(const GpuFrag &f) {
    int64_t raw_diag = (int64_t)f.xStart - (int64_t)f.yStart;
    uint64_t diag_u = (uint64_t)(raw_diag + (1LL << 62)) & 0x7FFFFFFFFFFFFFFFULL;
    return ((uint64_t)(f.flags & 1U) << 63) | diag_u;
}

/* W4-F7: Pack (seg_start, seg_len) for d_long_seeds so bit-bounded SortKeys on [32..32+idx_bits) sorts by seg_start. */
GECKO_HD uint64_t gecko_pack_long_seg(uint32_t seg_start, uint32_t seg_len) {
    return ((uint64_t)seg_start << 32) | (uint64_t)seg_len;
}

GECKO_HD uint64_t gecko_hit_strand_diag_tile(HitKeyLayout lay, uint64_t key) {
    return key >> lay.x_bits;
}

/* W4-F7: Host reference implementation matching coalesce_long_segs_kernel (aligned block coalescing). */
static inline std::vector<uint64_t> gecko_coalesce_long_segs_host(
    const uint64_t *hits,
    const uint64_t *sorted_segs,
    uint32_t n_long,
    HitKeyLayout key_layout
) {
    constexpr uint32_t CW = GECKO_COALESCE_WIDTH;
    std::vector<uint64_t> out;
    out.reserve(n_long);
    for (uint32_t i = 0U; i < n_long; i++) {
        uint64_t seg_i = sorted_segs[i];
        uint32_t s_i = (uint32_t)(seg_i >> 32);
        uint32_t l_i = (uint32_t)(seg_i & 0xFFFFFFFFULL);
        uint64_t sd_i = gecko_hit_strand_diag_tile(key_layout, hits[s_i]);
        if (i > 0U && ((i & (CW - 1U)) != 0U)) {
            uint64_t prev = sorted_segs[i - 1U];
            uint32_t ps = (uint32_t)(prev >> 32);
            uint32_t pl = (uint32_t)(prev & 0xFFFFFFFFULL);
            if (ps + pl == s_i && gecko_hit_strand_diag_tile(key_layout, hits[ps]) == sd_i) {
                continue;
            }
        }
        uint32_t max_j = (i & ~(CW - 1U)) + CW;
        if (max_j > n_long) max_j = n_long;
        uint32_t cur_end = s_i + l_i;
        for (uint32_t j = i + 1U; j < max_j; j++) {
            uint64_t nxt = sorted_segs[j];
            uint32_t ns = (uint32_t)(nxt >> 32);
            uint32_t nl = (uint32_t)(nxt & 0xFFFFFFFFULL);
            if (ns != cur_end || gecko_hit_strand_diag_tile(key_layout, hits[ns]) != sd_i) {
                break;
            }
            cur_end += nl;
        }
        out.push_back(gecko_pack_long_seg(s_i, cur_end - s_i));
    }
    return out;
}

/* W4-F8b: Exact 100% lossless single-pass backward wl-block rejected-HSP skip (host mirror of
 * GPU gecko_rejected_skip_warp). Because suf_min[b] is monotonically non-decreasing in b,
 * (forall b < safe_b: blk_max[b] <= suf_min[b+1] && blk_min[b] > 0) is mathematically
 * equivalent to (forall b < safe_b: max_{j<=b} blk_max[j] <= suf_min[b+1] && blk_min[b] > 0)
 * (matching crates/gecko-core/src/extend.rs::exact_rejected_skip_impl with lookahead=1).
 * Processes 32 wl-bp blocks per warp group walking backward from xfilmax to posX with 0 arrays. */
static inline int64_t gecko_rejected_skip_blocks_host(
    const int *base_deltas,
    uint32_t span,
    int64_t posX,
    int64_t xfilmax,
    int fwd_fscoreMax,
    int wl,
    bool is_spaced
) {
    if (wl <= 0 || wl > 32) return posX;
    uint32_t wl_u = (uint32_t)wl;
    uint32_t n_blocks = (span + wl_u - 1U) / wl_u;
    if (n_blocks <= 1U) return posX;

    uint32_t n_groups = (n_blocks + 31U) >> 5;
    int running_end_s = fwd_fscoreMax;
    int running_suf_min = 0x7FFFFFFF;
    uint32_t safe_b = n_blocks - 1U;

    for (int g = (int)n_groups - 1; g >= 0; g--) {
        int c_sum[32], c_min_pref[32], c_max_pref[32];
        int incl_sum[32];
        int acc = 0;
        for (uint32_t lane = 0U; lane < 32U; lane++) {
            uint32_t b = ((uint32_t)g << 5) + lane;
            if (b < n_blocks) {
                uint32_t boff = b * wl_u;
                uint32_t blen = (span - boff < wl_u) ? (span - boff) : wl_u;
                int pref = 0;
                int mn = 0x7FFFFFFF;
                int mx = 0;
                for (uint32_t s = 0U; s < blen; s++) {
                    pref += base_deltas[boff + s];
                    if (pref < mn) mn = pref;
                    if (pref > mx) mx = pref;
                }
                c_sum[lane] = pref;
                c_min_pref[lane] = mn;
                c_max_pref[lane] = mx;
            } else {
                c_sum[lane] = 0;
                c_min_pref[lane] = 0x7FFFFFFF;
                c_max_pref[lane] = 0;
            }
            acc += c_sum[lane];
            incl_sum[lane] = acc;
        }
        int blk_total = incl_sum[31];
        int blk_start_s = running_end_s - blk_total;
        int c_min[32], c_max[32], suf_min[32];
        for (uint32_t lane = 0U; lane < 32U; lane++) {
            uint32_t b = ((uint32_t)g << 5) + lane;
            int enter_s = blk_start_s + (incl_sum[lane] - c_sum[lane]);
            c_min[lane] = (b < n_blocks) ? (enter_s + c_min_pref[lane]) : 0x7FFFFFFF;
            c_max[lane] = (b < n_blocks) ? (enter_s + c_max_pref[lane]) : (-0x7FFFFFFF - 1);
        }
        int cur_sm = running_suf_min;
        for (int lane = 31; lane >= 0; lane--) {
            if (c_min[lane] < cur_sm) cur_sm = c_min[lane];
            suf_min[lane] = cur_sm;
        }
        for (uint32_t lane = 0U; lane < 32U; lane++) {
            uint32_t b = ((uint32_t)g << 5) + lane;
            if (b + 1U < n_blocks) {
                int next_sm = (lane < 31U) ? suf_min[lane + 1U] : running_suf_min;
                if (!(c_min[lane] > 0 && c_max[lane] <= next_sm)) {
                    safe_b = b;
                    break; /* earliest failing lane in this group == __ffs(bad_mask) - 1 */
                }
            }
        }
        running_end_s = blk_start_s;
        running_suf_min = suf_min[0];
    }

    if (running_end_s != 0 || safe_b == 0U) return posX;
    int64_t raw_end = posX + (int64_t)((uint64_t)safe_b * (uint64_t)wl_u) - 1LL;
    int64_t max_sp = is_spaced ? (xfilmax - (int64_t)(wl - 1)) : xfilmax;
    int64_t res = (raw_end < max_sp) ? raw_end : max_sp;
    return (res > posX) ? res : posX;
}

/* W4-F8: Exact 32-bp clean chunk prefix summary for 1,024-bp parallel warp stepping.
 * - FORWARD=true:  d64 LSB = step s=0, MSB = step s=31 (scan right: d64 & 3, d64 >>= 2).
 * - FORWARD=false: d64 MSB = step s=0, LSB = step s=31 (scan left:  d64 >> 62, d64 <<= 2, zero rev!).
 * - out_min_pref   = min_{0 <= s < 32} P(s)  (exact earliest <0 detection, incl. negative enter_score).
 * - out_max_pref   = max(0, max_{0 <= s < 32, d_s==0} P(s)) in [0 .. 32*match_score] (0-overflow proof).
 * - out_max_packed = (best_s & 31U) | ((best_matches & 63U) << 5)  (11 bits in 1 uint32_t). */
template <bool FORWARD, bool HAS_TS_PEN>
GECKO_HD void gecko_score_32bp_clean_chunk(
    uint64_t d64,
    int match_score,
    int mismatch_penalty,
    int transition_penalty,
    int &out_sum,
    int &out_matches,
    int &out_min_pref,
    int &out_max_pref,
    uint32_t &out_max_packed
) {
    if (d64 == 0ULL) {
        int full = 32 * match_score;
        out_sum = full;
        out_matches = 32;
        out_min_pref = match_score;
        out_max_pref = full;
        out_max_packed = 31U | (32U << 5);
        return;
    }
    int pref = 0;
    int matches = 0;
    int min_p = 0x7FFFFFFF; /* INT_MAX; unconditionally overwritten at s == 0 */
    int max_p = 0;
    uint32_t max_pk = 0U;
#if defined(__CUDA_ARCH__)
    #pragma unroll 1
#endif
    for (int s = 0; s < 32; s++) {
        uint32_t d;
        if constexpr (FORWARD) {
            d = (uint32_t)(d64 & 3ULL);
            d64 >>= 2;
        } else {
            d = (uint32_t)(d64 >> 62);
            d64 <<= 2;
        }
        if (d == 0U) {
            pref += match_score;
            matches++;
            if (pref > max_p) {
                max_p = pref;
                max_pk = (uint32_t)s | ((uint32_t)matches << 5);
            }
        } else if constexpr (HAS_TS_PEN) {
            pref -= (d == 2U) ? transition_penalty : mismatch_penalty;
        } else {
            pref -= mismatch_penalty;
        }
        if (pref < min_p) min_p = pref;
    }
    out_sum = pref;
    out_matches = matches;
    out_min_pref = min_p;
    out_max_pref = max_p;
    out_max_packed = max_pk;
}

/* ---- W3-F14 / W3-F15: Dual-compiled Minimizer, mix48, 2-bit expand, two-hit & ScratchPool ---- */

static constexpr int      GECKO_MINIMIZER_MIN_K      = 18;
static constexpr uint64_t GECKO_MASK48               = 0x0000FFFFFFFFFFFFULL;
static constexpr uint64_t GECKO_MIN_SALT48           = 0x00009E3779B97F4AULL;
static constexpr uint32_t GECKO_MIN_OVF_SENTINEL     = 0x80000000U;
static constexpr uint32_t GECKO_MIN_TAG_MASK         = 0x7FFFFFFFU;
static constexpr uint32_t GECKO_MIN_OVF_VAL_SENTINEL = 0xFFFFFFFFU;

/* Matches crates/gecko-core/src/minimizer.rs::minimizer_params verbatim:
 * kp in [14..21], w = wl - kp + 1 in [5..12], 2*kp <= 42 <= 48. */
GECKO_HD bool gecko_minimizer_params(int wl, int &out_kp, int &out_w) {
    if (wl < GECKO_MINIMIZER_MIN_K || wl > 32) return false;
    int kp = ((wl + 1) / 2) + 5;
    if (kp > 21) kp = 21;
    out_kp = kp;
    out_w = wl - kp + 1;
    return true;
}

/* M_CAP = max(64, 2 * freq_limit) with uint32 saturation */
GECKO_HD uint32_t gecko_minimizer_m_cap(uint32_t freq_limit) {
    if (freq_limit >= 0x80000000U) return 0xFFFFFFFFU;
    uint32_t dbl = freq_limit * 2U;
    return (dbl > 64U) ? dbl : 64U;
}

/* Host/device activation predicate matching gecko_core::pipeline::CompareConfig::use_minimizer_seeding */
GECKO_HD bool gecko_cuda_should_use_minimizer(
    uint8_t seeding_mode,
    int wl,
    bool is_spaced,
    uint32_t two_hit_window,
    uint32_t freq_limit,
    uint8_t max_transitions = 0U
) {
    if (seeding_mode != GECKO_SEEDING_MINIMIZER && seeding_mode != GECKO_SEEDING_AUTO) {
        return false;
    }
    if (is_spaced || two_hit_window > 0U || freq_limit == 0U || max_transitions > 0U) return false;
    int kp = 0, w = 0;
    return gecko_minimizer_params(wl, kp, w);
}

/* 48-bit bijective secondary hash decorrelated from minimum-skewed fmix64(canon_kp).
 * Both multipliers are odd (gcd(C, 2^48) == 1) with verified modular inverses mod 2^48. */
GECKO_HD uint64_t gecko_mix48(uint64_t canon_kp) {
    uint64_t x = (canon_kp ^ GECKO_MIN_SALT48) & GECKO_MASK48;
    x ^= x >> 24;
    x = (x * 0x0000BF58476D1CE5ULL) & GECKO_MASK48;
    x ^= x >> 24;
    x = (x * 0x000094D049BB1331ULL) & GECKO_MASK48;
    x ^= x >> 24;
    return x;
}

GECKO_HD uint64_t gecko_mix48_inv(uint64_t h48) {
    uint64_t x = h48 & GECKO_MASK48;
    x ^= x >> 24;
    x = (x * 0x00008EC7602365D1ULL) & GECKO_MASK48;
    x ^= x >> 24;
    x = (x * 0x000030B52C8740EDULL) & GECKO_MASK48;
    x ^= x >> 24;
    return (x ^ GECKO_MIN_SALT48) & GECKO_MASK48;
}

/* O(w) zero-stack left/right minimizer window predicate.
 * Given scores[center - (w-1) .. center + (w-1)] with ~0ULL for invalid/OOB kp-mers,
 * computes maximal left/right extents L, R in [0 .. w-1].
 * Emit iff L + R >= w - 1; covered k-mer starts are [p - L .. p + R - (w - 1)]. */
GECKO_HD bool gecko_min_window_eval(
    const uint64_t *scores,
    int center,
    int w,
    bool emit_ties,
    int &out_L,
    int &out_R
) {
    uint64_t s = scores[center];
    if (s == ~0ULL) {
        out_L = 0;
        out_R = 0;
        return false;
    }
    int max_d = w - 1;
    int L = 0;
    for (int d = 1; d <= max_d; d++) {
        uint64_t ls = scores[center - d];
        if (ls == ~0ULL || (emit_ties ? (ls < s) : (ls <= s))) break;
        L = d;
    }
    int R = 0;
    for (int d = 1; d <= max_d; d++) {
        uint64_t rs = scores[center + d];
        if (rs == ~0ULL || rs < s) break;
        R = d;
    }
    out_L = L;
    out_R = R;
    return (L + R >= max_d);
}

/* UB-safe host/device bit-scan & 2-bit/1-bit load helpers */
GECKO_HD uint32_t gecko_clz64(uint64_t x) {
#ifdef __CUDA_ARCH__
    return (uint32_t)__clzll((long long)x);
#else
    return (x == 0ULL) ? 64U : (uint32_t)__builtin_clzll(x);
#endif
}

GECKO_HD uint32_t gecko_clz32(uint32_t x) {
#ifdef __CUDA_ARCH__
    return (uint32_t)__clz((int)x);
#else
    return (x == 0U) ? 32U : (uint32_t)__builtin_clz(x);
#endif
}

GECKO_HD uint32_t gecko_ctz64(uint64_t x) {
#ifdef __CUDA_ARCH__
    return (x == 0ULL) ? 64U : (uint32_t)(__ffsll((long long)x) - 1);
#else
    return (x == 0ULL) ? 64U : (uint32_t)__builtin_ctzll(x);
#endif
}

GECKO_HD uint32_t gecko_ctz32(uint32_t x) {
#ifdef __CUDA_ARCH__
    return (x == 0U) ? 32U : (uint32_t)(__ffs((int)x) - 1);
#else
    return (x == 0U) ? 32U : (uint32_t)__builtin_ctz(x);
#endif
}

GECKO_HD uint32_t gecko_brev32(uint32_t x) {
#ifdef __CUDA_ARCH__
    return __brev(x);
#else
    x = ((x & 0x55555555U) << 1) | ((x >> 1) & 0x55555555U);
    x = ((x & 0x33333333U) << 2) | ((x >> 2) & 0x33333333U);
    x = ((x & 0x0F0F0F0FU) << 4) | ((x >> 4) & 0x0F0F0F0FU);
    return __builtin_bswap32(x);
#endif
}

template <typename PosT>
GECKO_HD uint64_t gecko_load_32_2bit(const uint64_t *bits, PosT pos) {
    PosT w = pos >> 5;
    uint32_t shift = ((uint32_t)pos & 31U) << 1;
#ifdef __CUDA_ARCH__
    uint64_t lo = __ldg(&bits[w]);
    if (shift == 0U) return lo;
    uint64_t hi = __ldg(&bits[w + 1]);
#else
    uint64_t lo = bits[w];
    if (shift == 0U) return lo;
    uint64_t hi = bits[w + 1];
#endif
    return (lo >> shift) | (hi << (64U - shift));
}

template <typename PosT>
GECKO_HD uint32_t gecko_load_32_1bit(const uint32_t *bm, PosT pos) {
    if (!bm) return 0U;
    PosT w = pos >> 5;
    uint32_t shift = (uint32_t)pos & 31U;
#ifdef __CUDA_ARCH__
    uint32_t lo = __ldg(&bm[w]);
    if (shift == 0U) return lo;
    uint32_t hi = __ldg(&bm[w + 1]);
#else
    uint32_t lo = bm[w];
    if (shift == 0U) return lo;
    uint32_t hi = bm[w + 1];
#endif
    return (lo >> shift) | (hi << (32U - shift));
}

template <typename PosT>
GECKO_HD bool gecko_is_bit_set(const uint32_t *bm, PosT pos) {
    if (!bm) return false;
#ifdef __CUDA_ARCH__
    return ((__ldg(&bm[pos >> 5]) >> ((uint32_t)pos & 31U)) & 1U) != 0U;
#else
    return ((bm[pos >> 5] >> ((uint32_t)pos & 31U)) & 1U) != 0U;
#endif
}

/* W4-F8: Word count for 1-bit-per-1,024-bp coarse special_bm (+2 trailing zero padding words) */
static inline uint64_t gecko_coarse_special_words(uint64_t len) {
    if (len == 0ULL) return 0ULL;
    uint64_t n_coarse_bits = (len + 1023ULL) >> 10;
    return ((n_coarse_bits + 31ULL) >> 5) + 2ULL;
}

/* W4-F8: Host reference builder matching build_coarse_special_bm_kernel bit-for-bit */
static inline void gecko_build_coarse_special_bm_host(
    const uint32_t *special_bm,
    uint64_t len,
    uint32_t *out_coarse_bm
) {
    if (!special_bm || !out_coarse_bm || len == 0ULL) return;
    uint64_t n_bm_words = (len + 31ULL) >> 5;
    uint64_t n_coarse_bits = (len + 1023ULL) >> 10;
    uint64_t n_out_words = (n_coarse_bits + 31ULL) >> 5;
    for (uint64_t cw = 0ULL; cw < n_out_words; cw++) {
        uint32_t out_word = 0U;
        uint64_t base_w = cw << 10;
        for (uint32_t bit = 0U; bit < 32U; bit++) {
            uint64_t w_lo = base_w + ((uint64_t)bit << 5);
            uint64_t w_hi = w_lo + 32ULL;
            if (w_hi > n_bm_words) w_hi = n_bm_words;
            uint32_t acc = 0U;
            for (uint64_t w = w_lo; w < w_hi; w++) {
                acc |= special_bm[w];
            }
            if (acc != 0U) out_word |= (1U << bit);
        }
        out_coarse_bm[cw] = out_word;
    }
    out_coarse_bm[n_out_words] = 0U;
    out_coarse_bm[n_out_words + 1ULL] = 0U;
}

/* W4-F8: Fast branch-minimal conservative window-clean check for ANY window with
 * 1 <= win_len <= 1024 (32, 64, 96, 110, 160, 512, 1024 bp, arbitrary alignment, 32/64-bit coords).
 * Guaranteed: returns true => EVERY bit in special_bm[start .. start + win_len) is 0.
 * Relies on +2 trailing zero padding words on coarse_bm for safe w0 + 1 access. */
template <typename PosT>
GECKO_HD bool gecko_coarse_window_clean_le1024(
    const uint32_t *coarse_bm,
    PosT start,
    uint32_t win_len
) {
    if (!coarse_bm || win_len == 0U) return true;
    PosT b0 = start >> 10;
    PosT b1 = (start + (PosT)(win_len - 1U)) >> 10;
    PosT w0 = b0 >> 5;
    uint32_t bit0 = (uint32_t)b0 & 31U;
#ifdef __CUDA_ARCH__
    uint32_t word0 = __ldg(&coarse_bm[w0]);
#else
    uint32_t word0 = coarse_bm[w0];
#endif
    uint32_t cross = (uint32_t)(b1 != b0);          /* 0 or 1 (since win_len <= 1024 => b1 <= b0 + 1) */
    uint32_t mask0 = (1U + (cross << 1)) << bit0;   /* 1U<<bit0 if same block; 3U<<bit0 if crossing */
    if ((word0 & mask0) != 0U) return false;
    if (cross != 0U && bit0 == 31U) {
#ifdef __CUDA_ARCH__
        return (__ldg(&coarse_bm[w0 + (PosT)1]) & 1U) == 0U;
#else
        return (coarse_bm[w0 + (PosT)1] & 1U) == 0U;
#endif
    }
    return true;
}

/* W4-F8: General conservative window-clean check for ANY win_len >= 1 (incl. > 1024 bp) */
template <typename PosT>
GECKO_HD bool gecko_coarse_window_clean(
    const uint32_t *coarse_bm,
    PosT start,
    uint32_t win_len
) {
    if (!coarse_bm || win_len == 0U) return true;
    if (win_len <= 1024U) {
        return gecko_coarse_window_clean_le1024<PosT>(coarse_bm, start, win_len);
    }
    PosT b0 = start >> 10;
    PosT b1 = (start + (PosT)(win_len - 1U)) >> 10;
    PosT w0 = b0 >> 5;
    PosT w1 = b1 >> 5;
    uint32_t bit0 = (uint32_t)b0 & 31U;
    uint32_t bit1 = (uint32_t)b1 & 31U;
#ifdef __CUDA_ARCH__
    uint32_t word0 = __ldg(&coarse_bm[w0]);
#else
    uint32_t word0 = coarse_bm[w0];
#endif
    if (w0 == w1) {
        uint32_t mask = (0xFFFFFFFFU << bit0) & (0xFFFFFFFFU >> (31U - bit1));
        return (word0 & mask) == 0U;
    }
    if ((word0 & (0xFFFFFFFFU << bit0)) != 0U) return false;
    for (PosT w = w0 + (PosT)1; w < w1; w++) {
#ifdef __CUDA_ARCH__
        if (__ldg(&coarse_bm[w]) != 0U) return false;
#else
        if (coarse_bm[w] != 0U) return false;
#endif
    }
#ifdef __CUDA_ARCH__
    uint32_t word1 = __ldg(&coarse_bm[w1]);
#else
    uint32_t word1 = coarse_bm[w1];
#endif
    return (word1 & (0xFFFFFFFFU >> (31U - bit1))) == 0U;
}

/* ---- W4-F9 + W4-F10: Spaced Direct-CSR PEXT, Density-Aware Tiling & 1-Sector Exact Clean Pre-Reject ---- */

GECKO_HD uint32_t gecko_popcount64(uint64_t x) {
#ifdef __CUDA_ARCH__
    return (uint32_t)__popcll((unsigned long long)x);
#else
    return (uint32_t)__builtin_popcountll((unsigned long long)x);
#endif
}

/* Validate 2-bit-aligned, in-span, palindromic spaced-seed mask with weight >= 4 (mirrors ref_index.rs). */
GECKO_HD bool gecko_is_valid_2bit_spaced_mask(uint64_t sm, int wl) {
    if (wl <= 0 || wl > 32) return false;
    uint32_t bits = gecko_popcount64(sm);
    if ((bits & 1U) != 0U || bits < 8U) return false;
    if (((sm ^ (sm >> 1)) & 0x5555555555555555ULL) != 0ULL) return false;
    uint64_t span_mask = (wl == 32) ? ~0ULL : ((1ULL << (2 * wl)) - 1ULL);
    if ((sm & ~span_mask) != 0ULL) return false;
    uint64_t rev = gecko_reverse_32_2bit(sm) >> (64 - 2 * wl);
    return rev == sm;
}

/* Build 5-stage 2-bit-aligned Hacker's Delight compress_right plan (mirrors crates/gecko-core/src/spaced.rs). */
GECKO_HD GeckoSpacedPextPlan gecko_make_spaced_pext_plan(uint64_t eff_mask, int wl, bool is_spaced) {
    GeckoSpacedPextPlan plan{};
    plan.mask = eff_mask;
    plan.weight = is_spaced ? (gecko_popcount64(eff_mask) / 2U) : (uint32_t)wl;
    plan.is_spaced = is_spaced ? 1U : 0U;
    if (!is_spaced) {
        return plan;
    }
    uint64_t m = eff_mask;
    uint64_t mk = (~m) << 1;
    for (int i = 0; i < 6; i++) {
        uint64_t mp = mk ^ (mk << 1);
        mp ^= mp << 2;
        mp ^= mp << 4;
        mp ^= mp << 8;
        mp ^= mp << 16;
        mp ^= mp << 32;
        uint64_t mv = mp & m;
        if (i > 0) {
            plan.mv[i - 1] = mv;
        }
        uint32_t shift = 1U << i;
        m = (m ^ mv) | (mv >> shift);
        mk &= ~mp;
    }
    return plan;
}

/* Zero-memory-load, 0-stack order-preserving bit-compress packing 2*weight <= 24 care bits into [0..2^(2*weight)). */
GECKO_HD uint32_t gecko_spaced_pext(uint64_t x, const GeckoSpacedPextPlan &plan) {
    if (!plan.is_spaced) return (uint32_t)x;
    uint64_t v = x & plan.mask;
    uint64_t t;
    t = v & plan.mv[0]; v = (v ^ t) | (t >> 2);
    t = v & plan.mv[1]; v = (v ^ t) | (t >> 4);
    t = v & plan.mv[2]; v = (v ^ t) | (t >> 8);
    t = v & plan.mv[3]; v = (v ^ t) | (t >> 16);
    t = v & plan.mv[4]; v = (v ^ t) | (t >> 32);
    return (uint32_t)v;
}

/* W4-F9: Unified Direct-CSR eligibility for contiguous wl <= 12 AND palindromic spaced weight <= 12 (incl. w12s18). */
GECKO_HD bool gecko_direct_csr_eligible(
    bool is_spaced,
    bool part_filter,
    uint32_t n_valid,
    int wl,
    uint64_t eff_mask,
    int &out_weight
) {
    int weight = is_spaced ? (int)(gecko_popcount64(eff_mask) / 2U) : wl;
    out_weight = weight;
    if (part_filter || n_valid == 0U || weight < 8 || weight > 12) return false;
    if (is_spaced && !gecko_is_valid_2bit_spaced_mask(eff_mask, wl)) return false;
    return (weight <= 10) || ((1ULL << (2 * weight)) <= 4ULL * (uint64_t)n_valid);
}

/* W4-F10: Density-aware initial tile sizing targeting est_hits <= 0.65 * hits_cap while leaving
 * minimizer and default contiguous k >= 16 paths 100% unchanged. */
GECKO_HD uint64_t gecko_choose_init_tile_bp(
    bool is_minimizer,
    int wl,
    uint32_t seed_weight,
    bool is_spaced,
    uint32_t n_kept,
    uint8_t max_transitions,
    bool soft_mask,
    bool prereject_active,
    uint32_t hits_cap
) {
    if (is_minimizer) {
        return (wl >= 24) ? (64ULL << 20) : (32ULL << 20);
    }
    /* Default contiguous k >= 16 (T=0): preserve exact baseline tile size (0% regression). */
    if (!is_spaced && max_transitions == 0U && wl >= 16) {
        uint64_t tile = (wl <= 19) ? (4ULL << 20) : GECKO_QUERY_TILE_BP;
        if (!soft_mask && tile > (1ULL << 20)) tile >>= 1;
        return tile;
    }

    uint64_t tile = GECKO_QUERY_TILE_BP;
    uint32_t eff_w = (seed_weight > 0U) ? seed_weight : (uint32_t)wl;
    if (eff_w <= 11U) {
        tile = 1ULL << 20;
    } else if (eff_w <= 14U) {
        tile = (hits_cap >= (16U << 20)) ? (4ULL << 20) : (1ULL << 20);
    } else if (eff_w <= 19U) {
        tile = 4ULL << 20;
    }
    if (max_transitions > 0U) {
        uint64_t ts_cap = (eff_w <= 14U) ? (512ULL << 10) : (1ULL << 20);
        if (tile > ts_cap) tile = ts_cap;
    }
    if (!soft_mask && tile > (1ULL << 20)) {
        tile >>= 1;
    }

    /* Density-aware refinement for low-weight spaced/Direct-CSR or T=1 workloads */
    if (n_kept > 0U && hits_cap > 0U && eff_w <= 14U) {
        double canon_space = (double)(1ULL << (2U * eff_w - 1U));
        double mean_occ = (double)n_kept / canon_space;
        if (mean_occ < 1.0) mean_occ = 1.0;
        double skew = soft_mask ? 0.9 : 2.2;
        double probes = (max_transitions > 0U) ? (double)(1U + eff_w) : 1.0;
        double est_hits_per_bp = mean_occ * skew * probes;
        if (prereject_active) {
            /* Conservative 4x reduction (empirical pre-reject drops 80-92% of noise hits) */
            est_hits_per_bp *= 0.25;
        }
        double target_hits = 0.70 * (double)hits_cap;
        if (est_hits_per_bp > 0.0) {
            uint64_t max_bp = (uint64_t)(target_hits / est_hits_per_bp);
            /* Floor to power of 2 in [256 KiB .. tile] */
            uint64_t pow2 = 256ULL << 10;
            while ((pow2 << 1) <= tile && (pow2 << 1) <= max_bp) {
                pow2 <<= 1;
            }
            if (pow2 < tile) tile = pow2;
        }
    }
    return tile;
}

/* W6-F1: 100% lossless 64-bp bidirectional clean pre-reject helper (popcnt seed + 64-bp fwd +
 * 64-bp bwd + optional conservative FP32 similarity rejection).
 * Returns true IFF the hit provably cannot produce an accepted HSP:
 *  1) [posX - 64 .. posX + wl + 64) and [posY_s - 64 .. posY_s + wl + 64) are in-bounds AND
 *     100% special-free per the conservative coarse special_bm summary,
 *  2) exact seed_fscore >= 0 (computed via 1-cycle popcnt),
 *  3) forward clean extension strictly reaches fscore < 0 within <= 64 bp,
 *  4) backward clean extension (starting at fscoreMax) strictly reaches bscore < 0 within <= 64 bp,
 *  5) exact length <= min_len, OR (sim_th > 0 && exact score strictly below sim_th - 0.05%).
 * Zero stack, zero bit-reversal, zero FP64, dual host+device for ASan/UBSan parity testing. */
GECKO_HD int gecko_popcnt64(uint64_t x) {
#if defined(__CUDA_ARCH__)
    return __popcll(x);
#else
    return __builtin_popcountll(x);
#endif
}

template <bool HAS_TS_PEN, typename PosT>
GECKO_HD bool gecko_clean_64bp_prereject(
    const uint64_t *seqX_bits,
    const uint32_t *seqX_coarse,
    uint64_t seqX_len,
    const uint64_t *seqY_s_bits,
    const uint32_t *seqY_s_coarse,
    uint64_t seqY_s_len,
    PosT posX,
    PosT posY_s,
    int wl,
    uint32_t min_len,
    float sim_th,
    int match_score,
    int mismatch_penalty,
    int transition_penalty
) {
    if (min_len < 32U || wl <= 0 || wl > 32) return false;
    if ((uint64_t)posX < 32ULL || (uint64_t)posY_s < 32ULL) return false;
    if ((uint64_t)posX + (uint64_t)wl + 32ULL > seqX_len ||
        (uint64_t)posY_s + (uint64_t)wl + 32ULL > seqY_s_len) {
        return false;
    }

    uint32_t max_bwd_chunks = ((uint64_t)posX >= 64ULL && (uint64_t)posY_s >= 64ULL) ? 2U : 1U;
    uint32_t max_fwd_chunks = ((uint64_t)posX + (uint64_t)wl + 64ULL <= seqX_len &&
                               (uint64_t)posY_s + (uint64_t)wl + 64ULL <= seqY_s_len) ? 2U : 1U;
    uint32_t bwd_span = max_bwd_chunks << 5;
    uint32_t fwd_span = max_fwd_chunks << 5;
    uint32_t win_len = bwd_span + (uint32_t)wl + fwd_span; /* <= 160 <= 1024 */
    if (!gecko_coarse_window_clean_le1024<PosT>(seqX_coarse, (PosT)(posX - (PosT)bwd_span), win_len) ||
        !gecko_coarse_window_clean_le1024<PosT>(seqY_s_coarse, (PosT)(posY_s - (PosT)bwd_span), win_len)) {
        return false;
    }

    /* Step 1: O(1) popcnt exact seed score over wl bases */
    uint64_t span_mask = (wl == 32) ? ~0ULL : ((1ULL << (2 * wl)) - 1ULL);
    uint64_t d_seed = (gecko_load_32_2bit<PosT>(seqX_bits, posX)
                     ^ gecko_load_32_2bit<PosT>(seqY_s_bits, posY_s)) & span_mask;
    int seed_fscore;
    if constexpr (HAS_TS_PEN) {
        int ts = gecko_popcnt64(((d_seed >> 1) & ~d_seed) & 0x5555555555555555ULL);
        int tv = gecko_popcnt64(d_seed & 0x5555555555555555ULL);
        int ident = wl - ts - tv;
        seed_fscore = ident * match_score - ts * transition_penalty - tv * mismatch_penalty;
    } else {
        int mm = gecko_popcnt64((d_seed | (d_seed >> 1)) & 0x5555555555555555ULL);
        int ident = wl - mm;
        seed_fscore = ident * match_score - mm * mismatch_penalty;
    }
    if (seed_fscore < 0) return false;

    /* Step 2: Forward clean extension up to 64 bp (1-2 x 32 bp) */
    int fscore = seed_fscore;
    int fscoreMax = seed_fscore;
    uint32_t fwd_best = 0U;
    bool fwd_died = false;
    for (uint32_t chunk = 0U; chunk < max_fwd_chunks && !fwd_died; chunk++) {
        uint32_t base_off = chunk << 5;
        uint64_t df = gecko_load_32_2bit<PosT>(seqX_bits, (PosT)(posX + (PosT)(wl + (int)base_off)))
                    ^ gecko_load_32_2bit<PosT>(seqY_s_bits, (PosT)(posY_s + (PosT)(wl + (int)base_off)));
#if defined(__CUDA_ARCH__)
        #pragma unroll 1
#endif
        for (uint32_t s = 0U; s < 32U; s++) {
            uint32_t d = (uint32_t)(df & 3ULL);
            df >>= 2;
            if (d == 0U) {
                fscore += match_score;
                if (fscore > fscoreMax) {
                    fscoreMax = fscore;
                    fwd_best = base_off + s + 1U;
                }
            } else if constexpr (HAS_TS_PEN) {
                fscore -= (d == 2U) ? transition_penalty : mismatch_penalty;
                if (fscore < 0) { fwd_died = true; break; }
            } else {
                fscore -= mismatch_penalty;
                if (fscore < 0) { fwd_died = true; break; }
            }
        }
    }
    if (!fwd_died) return false;
    if (sim_th <= 0.0f && ((uint32_t)wl + fwd_best) > min_len) return false;

    /* Step 3: Backward clean extension up to 64 bp (1-2 x 32 bp, MSB-first, zero bit-reversal) */
    int bscore = fscoreMax;
    int bscoreMax = fscoreMax;
    uint32_t bwd_best = 0U;
    bool bwd_died = false;
    for (uint32_t chunk = 0U; chunk < max_bwd_chunks && !bwd_died; chunk++) {
        uint32_t base_off = chunk << 5;
        uint64_t db = gecko_load_32_2bit<PosT>(seqX_bits, (PosT)(posX - (PosT)(32U + base_off)))
                    ^ gecko_load_32_2bit<PosT>(seqY_s_bits, (PosT)(posY_s - (PosT)(32U + base_off)));
#if defined(__CUDA_ARCH__)
        #pragma unroll 1
#endif
        for (uint32_t s = 0U; s < 32U; s++) {
            uint32_t d = (uint32_t)(db >> 62);
            db <<= 2;
            if (d == 0U) {
                bscore += match_score;
                if (bscore > bscoreMax) {
                    bscoreMax = bscore;
                    bwd_best = base_off + s + 1U;
                }
            } else if constexpr (HAS_TS_PEN) {
                bscore -= (d == 2U) ? transition_penalty : mismatch_penalty;
                if (bscore < 0) { bwd_died = true; break; }
            } else {
                bscore -= mismatch_penalty;
                if (bscore < 0) { bwd_died = true; break; }
            }
        }
    }
    if (!bwd_died) return false;

    uint32_t length = (uint32_t)wl + fwd_best + bwd_best;
    if (length <= min_len) return true;
    if (sim_th > 0.0f) {
        if (bscoreMax <= 0) return true;
        float thresh = (sim_th > 0.05f) ? (sim_th - 0.05f) : 0.0f;
        if (((float)bscoreMax * 100.0f) < thresh * ((float)length * (float)match_score)) {
            return true;
        }
    }
    return false;
}

/* Backwards-compatible wrapper for legacy 1-sector probe callers & host unit tests. */
template <bool HAS_TS_PEN, typename PosT>
GECKO_HD bool gecko_clean_1sector_prereject(
    const uint64_t *seqX_bits,
    const uint32_t *seqX_coarse,
    uint64_t seqX_len,
    const uint64_t *seqY_s_bits,
    const uint32_t *seqY_s_coarse,
    uint64_t seqY_s_len,
    PosT posX,
    PosT posY_s,
    int wl,
    uint32_t min_len,
    int match_score,
    int mismatch_penalty,
    int transition_penalty
) {
    return gecko_clean_64bp_prereject<HAS_TS_PEN, PosT>(
        seqX_bits, seqX_coarse, seqX_len,
        seqY_s_bits, seqY_s_coarse, seqY_s_len,
        posX, posY_s, wl, min_len, 0.0f,
        match_score, mismatch_penalty, transition_penalty);
}

/* Pack / unpack tile-relative hit keys (dual-compiled for GPU kernels & host parity tests) */
template <typename PosT>
GECKO_HD uint64_t gecko_pack_hit_key_tile(
    HitKeyLayout lay, uint32_t is_rev, PosT posX, PosT posY
) {
    int64_t diag = (int64_t)posX - (int64_t)posY;
    uint64_t rel_diag = (uint64_t)(diag - lay.min_diag);
    uint64_t rel_x = (uint64_t)posX - lay.min_x;
    return ((uint64_t)(is_rev & 1U) << lay.strand_shift)
         | (rel_diag << lay.x_bits)
         | rel_x;
}

template <typename PosT>
GECKO_HD void gecko_unpack_hit_key_tile(
    HitKeyLayout lay, uint64_t key,
    uint32_t &is_rev, PosT &posX, PosT &posY, int64_t &diag
) {
    is_rev = (uint32_t)(key >> lay.strand_shift);
    uint64_t rel_x = key & (uint64_t)lay.x_mask;
    uint64_t x64 = lay.min_x + rel_x;
    uint64_t rel_diag = (key >> lay.x_bits) & lay.diag_mask;
    diag = (int64_t)rel_diag + lay.min_diag;
    posX = (PosT)x64;
    posY = (PosT)((int64_t)x64 - diag);
}

/* W3-F14: Dual-compiled 2-bit exact-k expansion around a matching canonical kp-mer (p_q, p_r).
 * Expands up to need_left + 1 <= w <= 12 left and need_right + 1 <= w <= 12 right so
 * left/right maximality at [r_lo .. r_hi] needs ZERO extra sequence loads. */
template <bool IS_REV, typename PosT = uint32_t>
GECKO_HD void gecko_min_expand_extents(
    const uint64_t *seqX_bits,
    const uint32_t *seqX_inv,
    uint64_t lenX,
    const uint64_t *seqY_bits,
    const uint32_t *seqY_inv,
    uint64_t lenY,
    int kp,
    PosT p_q,
    PosT p_r,
    uint32_t need_left,
    uint32_t need_right,
    uint32_t &out_ext_left,
    uint32_t &out_ext_right
) {
    uint32_t ext_left = 0U;
    uint32_t ext_right = 0U;
    uint32_t kp_u = (uint32_t)kp;
    uint32_t want_l = need_left + 1U;
    uint32_t want_r = need_right + 1U;

    if constexpr (!IS_REV) {
        uint64_t avail_l = ((uint64_t)p_q < (uint64_t)p_r) ? (uint64_t)p_q : (uint64_t)p_r;
        uint32_t max_l = ((uint64_t)want_l < avail_l) ? want_l : (uint32_t)avail_l;
        if (max_l > 0U) {
            uint64_t diff_l = (gecko_load_32_2bit(seqX_bits, (PosT)(p_q - (PosT)max_l)) ^
                               gecko_load_32_2bit(seqY_bits, (PosT)(p_r - (PosT)max_l))) << (64U - 2U * max_l);
            uint32_t inv_l = (gecko_load_32_1bit(seqX_inv, (PosT)(p_q - (PosT)max_l)) |
                              gecko_load_32_1bit(seqY_inv, (PosT)(p_r - (PosT)max_l))) << (32U - max_l);
            uint32_t ml = gecko_clz64(diff_l) >> 1;
            uint32_t vl = gecko_clz32(inv_l);
            uint32_t lim = (ml < vl) ? ml : vl;
            ext_left = (max_l < lim) ? max_l : lim;
        }

        uint64_t rem_x = lenX - (uint64_t)p_q - (uint64_t)kp_u;
        uint64_t rem_y = lenY - (uint64_t)p_r - (uint64_t)kp_u;
        uint64_t avail_r = (rem_x < rem_y) ? rem_x : rem_y;
        uint32_t max_r = ((uint64_t)want_r < avail_r) ? want_r : (uint32_t)avail_r;
        if (max_r > 0U) {
            uint64_t diff_r = gecko_load_32_2bit(seqX_bits, (PosT)(p_q + (PosT)kp_u)) ^
                              gecko_load_32_2bit(seqY_bits, (PosT)(p_r + (PosT)kp_u));
            uint32_t inv_r = gecko_load_32_1bit(seqX_inv, (PosT)(p_q + (PosT)kp_u)) |
                             gecko_load_32_1bit(seqY_inv, (PosT)(p_r + (PosT)kp_u));
            uint32_t mr = gecko_ctz64(diff_r) >> 1;
            uint32_t vr = gecko_ctz32(inv_r);
            uint32_t lim = (mr < vr) ? mr : vr;
            ext_right = (max_r < lim) ? max_r : lim;
        }
    } else {
        uint64_t rem_y = lenY - (uint64_t)p_r - (uint64_t)kp_u;
        uint64_t avail_l = ((uint64_t)p_q < rem_y) ? (uint64_t)p_q : rem_y;
        uint32_t max_l = ((uint64_t)want_l < avail_l) ? want_l : (uint32_t)avail_l;
        if (max_l > 0U) {
            uint64_t xw_l = gecko_load_32_2bit(seqX_bits, (PosT)(p_q - (PosT)max_l)) << (64U - 2U * max_l);
            uint64_t y_rc_l = ~gecko_reverse_32_2bit(gecko_load_32_2bit(seqY_bits, (PosT)(p_r + (PosT)kp_u)));
            uint64_t diff_l = xw_l ^ y_rc_l;
            uint32_t inv_l = (gecko_load_32_1bit(seqX_inv, (PosT)(p_q - (PosT)max_l)) << (32U - max_l)) |
                             gecko_brev32(gecko_load_32_1bit(seqY_inv, (PosT)(p_r + (PosT)kp_u)));
            uint32_t ml = gecko_clz64(diff_l) >> 1;
            uint32_t vl = gecko_clz32(inv_l);
            uint32_t lim = (ml < vl) ? ml : vl;
            ext_left = (max_l < lim) ? max_l : lim;
        }

        uint64_t rem_x = lenX - (uint64_t)p_q - (uint64_t)kp_u;
        uint64_t avail_r = (rem_x < (uint64_t)p_r) ? rem_x : (uint64_t)p_r;
        uint32_t max_r = ((uint64_t)want_r < avail_r) ? want_r : (uint32_t)avail_r;
        if (max_r > 0U) {
            uint64_t y_rc_r = (~gecko_reverse_32_2bit(gecko_load_32_2bit(seqY_bits, (PosT)(p_r - (PosT)max_r))))
                              >> (64U - 2U * max_r);
            uint64_t diff_r = gecko_load_32_2bit(seqX_bits, (PosT)(p_q + (PosT)kp_u)) ^ y_rc_r;
            uint32_t inv_r = gecko_load_32_1bit(seqX_inv, (PosT)(p_q + (PosT)kp_u)) |
                             (gecko_brev32(gecko_load_32_1bit(seqY_inv, (PosT)(p_r - (PosT)max_r))) >> (32U - max_r));
            uint32_t mr = gecko_ctz64(diff_r) >> 1;
            uint32_t vr = gecko_ctz32(inv_r);
            uint32_t lim = (mr < vr) ? mr : vr;
            ext_right = (max_r < lim) ? max_r : lim;
        }
    }
    out_ext_left = ext_left;
    out_ext_right = ext_right;
}

/* W3-F15b: Dual-compiled BLAST/LASTZ sorted-diagonal two-hit backward scan (0-stack).
 * Checks whether sorted hit `idx` has any prior non-overlapping hit `j < idx` on the same
 * (strand, diag) with wl <= cur_rx - prev_rx <= wl + two_hit_window. */
GECKO_HD uint8_t gecko_two_hit_scan_backward(
    const uint64_t *sorted_hits,
    uint32_t idx,
    HitKeyLayout lay,
    uint64_t wl_u64,
    uint64_t max_dist
) {
    uint64_t key = sorted_hits[idx];
    uint64_t sd = key >> lay.x_bits;
    uint32_t cur_rx = (uint32_t)(key & (uint64_t)lay.x_mask);
    uint32_t j = idx;
    while (j > 0U) {
        j--;
        uint64_t pkey = sorted_hits[j];
        if ((pkey >> lay.x_bits) != sd) break;
        uint32_t prev_rx = (uint32_t)(pkey & (uint64_t)lay.x_mask);
        uint64_t dist = (uint64_t)cur_rx - (uint64_t)prev_rx;
        if (dist > max_dist) break;
        if (dist >= wl_u64) return 1U;
    }
    return 0U;
}

/* W3-F15b: 4-instruction backward self-2hit check for contiguous L/R-maximal MEMs (L >= 2*wl).
 * Recovers interior-suppressed exact matches where only endpoints [a, b] were emitted. */
template <typename PosT = uint32_t>
GECKO_HD uint8_t gecko_two_hit_self_prev(
    uint64_t key,
    HitKeyLayout lay,
    int wl,
    const uint64_t *seqX_bits,
    const uint32_t *seqX_invalid_bm,
    const uint64_t *seqY_bits,
    const uint32_t *seqY_invalid_bm,
    const uint64_t *seqY_rc_bits,
    const uint32_t *dropped_bitmap,
    uint64_t lenY
) {
    uint32_t is_rev;
    PosT posX, posY_s;
    int64_t diag;
    gecko_unpack_hit_key_tile<PosT>(lay, key, is_rev, posX, posY_s, diag);
    PosT wl_u = (PosT)wl;
    if (posX < wl_u || posY_s < wl_u) return 0U;

    PosT prev_x = posX - wl_u;
    uint32_t valid_mask_wl = (wl == 32) ? 0xFFFFFFFFU : ((1U << wl) - 1U);
    if ((gecko_load_32_1bit(seqX_invalid_bm, prev_x) & valid_mask_wl) != 0U) return 0U;

    PosT prev_y_s = posY_s - wl_u;
    PosT prev_y_orig = (is_rev == 0U)
        ? prev_y_s
        : (PosT)(lenY - (uint64_t)posY_s); /* (lenY - posY_s - wl) + wl */
    if ((gecko_load_32_1bit(seqY_invalid_bm, prev_y_orig) & valid_mask_wl) != 0U) return 0U;
    if (gecko_is_bit_set(dropped_bitmap, prev_y_orig)) return 0U;

    uint64_t span_mask = (wl == 32) ? ~0ULL : ((1ULL << (2 * wl)) - 1ULL);
    const uint64_t *y_bits = (is_rev == 0U) ? seqY_bits : seqY_rc_bits;
    uint64_t xw = gecko_load_32_2bit(seqX_bits, prev_x);
    uint64_t yw = gecko_load_32_2bit(y_bits, prev_y_s);
    return (((xw ^ yw) & span_mask) == 0ULL) ? 1U : 0U;
}

/* W3-F15a: Thread-safe, lock-free-teardown generic scratch pool core (zero CUDA dependency so
 * host g++ unit & concurrency tests verify the exact same state machine as cuda_bridge.cu).
 * NEVER invokes free_fn while holding mu_. */
template <typename T, typename BytesFn, typename FreeFn>
class GeckoScratchPoolCore {
public:
    GeckoScratchPoolCore(BytesFn bytes_fn, FreeFn free_fn, bool initial_enabled = true, size_t initial_max_idle = 1)
        : bytes_fn_(bytes_fn), free_fn_(free_fn), max_idle_(initial_max_idle), enabled_(initial_enabled) {}

    bool checkout(T &out) {
        std::lock_guard<std::mutex> lk(mu_);
        if (enabled_ && !idle_.empty()) {
            out = std::move(idle_.back());
            idle_.pop_back();
            stats_.hits++;
            update_idle_stats_locked();
            return true;
        }
        stats_.misses++;
        out = T{};
        return false;
    }

    bool checkin(T &&item, bool healthy) {
        bool should_free = false;
        T to_free{};
        {
            std::lock_guard<std::mutex> lk(mu_);
            if (healthy && enabled_ && max_idle_ > 0 && idle_.size() < max_idle_) {
                idle_.push_back(std::move(item));
                stats_.recycles++;
                update_idle_stats_locked();
                return true;
            }
            stats_.evictions++;
            to_free = std::move(item);
            should_free = true;
        }
        if (should_free) {
            free_fn_(to_free);
        }
        return false;
    }

    size_t release_all() {
        std::vector<T> to_free;
        {
            std::lock_guard<std::mutex> lk(mu_);
            to_free.swap(idle_);
            stats_.evictions += (uint64_t)to_free.size();
            update_idle_stats_locked();
        }
        for (auto &e : to_free) {
            free_fn_(e);
        }
        return to_free.size();
    }

    void set_enabled(bool en) {
        std::vector<T> to_free;
        {
            std::lock_guard<std::mutex> lk(mu_);
            enabled_ = en;
            if (!enabled_ && !idle_.empty()) {
                to_free.swap(idle_);
                stats_.evictions += (uint64_t)to_free.size();
                update_idle_stats_locked();
            }
        }
        for (auto &e : to_free) {
            free_fn_(e);
        }
    }

    bool is_enabled() const {
        std::lock_guard<std::mutex> lk(mu_);
        return enabled_;
    }

    void set_max_idle(size_t cap) {
        std::vector<T> to_free;
        {
            std::lock_guard<std::mutex> lk(mu_);
            max_idle_ = cap;
            while (idle_.size() > max_idle_) {
                to_free.push_back(std::move(idle_.back()));
                idle_.pop_back();
            }
            stats_.evictions += (uint64_t)to_free.size();
            update_idle_stats_locked();
        }
        for (auto &e : to_free) {
            free_fn_(e);
        }
    }

    size_t idle_count() const {
        std::lock_guard<std::mutex> lk(mu_);
        return idle_.size();
    }

    GeckoCudaScratchPoolStats stats() const {
        std::lock_guard<std::mutex> lk(mu_);
        return stats_;
    }

private:
    void update_idle_stats_locked() {
        stats_.idle_count = (uint64_t)idle_.size();
        uint64_t total = 0ULL;
        for (const auto &e : idle_) {
            total += bytes_fn_(e);
        }
        stats_.cached_bytes = total;
    }

    mutable std::mutex mu_;
    std::vector<T> idle_;
    BytesFn bytes_fn_;
    FreeFn free_fn_;
    size_t max_idle_;
    bool enabled_;
    GeckoCudaScratchPoolStats stats_{};
};

#ifdef __CUDACC__

/* W3-F14: Dedicated GPU Canonical Minimizer Hash-CSR + High-Freq Exact-k Overflow CSR.
 * Main CSR uses 48-bit bijective mix48 with bucket_bits in [17..26], leaving bit 31 of d_tags
 * strictly 0 for normal tags (0.000% kp-mer tag collisions) and reserving bit 31 as
 * GECKO_MIN_OVF_SENTINEL for buckets routed to the tiny exact-k overflow CSR. */
struct GpuMinIndex {
    uint32_t *d_tags;             /* [n_kept_main], low (48 - bucket_bits) tag | (0x80000000U if ovf) */
    uint32_t *d_vals;             /* 32-bit fast path: (p_r << 1) | r_strand (0xFFFFFFFFU for sentinel) */
    uint64_t *d_vals64;           /* 64-bit wide path: (p_r << 1) | r_strand (~0ULL for sentinel) */
    uint32_t *d_bucket_off;       /* [num_buckets + 1] */
    uint32_t *d_dropped_bitmap;   /* 1-bit/bp exact k-mer freq_limit dropped bitmap (nullable) */
    uint32_t n_raw_min;
    uint32_t n_kept_main;
    uint32_t num_buckets;
    int bucket_bits;              /* in [17 .. 26], guarantees shift_bits = 48 - bucket_bits in [22 .. 31] */
    int shift_bits;               /* 48 - bucket_bits */
    uint32_t tag_mask;            /* (1U << shift_bits) - 1U */
    int kp;
    int w;
    uint32_t m_cap;               /* max(64, 2 * freq_limit) */

    /* Tiny exact-k Overflow Hash-CSR (64-bit fmix64 exact k-mer hashing; populated iff ovf_n_kept > 0) */
    uint32_t *d_ovf_tags;         /* [ovf_n_kept] */
    uint32_t *d_ovf_vals;         /* 32-bit fast path: (r_y << 1) | k_strand */
    uint64_t *d_ovf_vals64;       /* 64-bit wide path: (r_y << 1) | k_strand */
    uint32_t *d_ovf_bucket_off;   /* [ovf_num_buckets + 1] */
    uint32_t ovf_n_kept;
    uint32_t ovf_num_buckets;
    uint32_t ovf_routed_keys;     /* count of overflowed minimizer keys (GECKO_PROFILE) */
    int ovf_bucket_bits;          /* in [10 .. 24] */
    int ovf_shift_bits;           /* 64 - ovf_bucket_bits */
    int ovf_tag_shift;            /* ovf_shift_bits - 32 */
    bool is_wide_vals;            /* true iff d_vals64 / d_ovf_vals64 are active */
};

/* W3-F11a: Zero-overhead-when-unset CUDA Event stage-by-stage profiler (stderr only) */
struct GeckoCudaProfile {
    bool enabled = false;
    cudaEvent_t ev_start = nullptr;
    cudaEvent_t ev_stop = nullptr;
    /* Dedicated async-stream events so profiling never forces host sync on h2d_stream */
    cudaEvent_t h2d_start = nullptr;
    cudaEvent_t h2d_stop = nullptr;
    cudaEvent_t h2d_bm_start = nullptr;
    cudaEvent_t h2d_bm_stop = nullptr;
    bool h2d_recorded = false;
    bool h2d_bm_recorded = false;

    /* Prepare / Ref index GPU event ms */
    double upload_y_ms = 0.0;
    double fill_bm_y_ms = 0.0;
    double revcomp_ms = 0.0;
    double count_valid_ms = 0.0;
    double extract_kmers_ms = 0.0;
    double sort_pairs_ms = 0.0;
    double freq_filter_ms = 0.0;
    double select_vals_ms = 0.0;
    double select_tags_ms = 0.0;
    double bucket_build_ms = 0.0;
    double global_dropped_ms = 0.0;
    /* W3-F14: Minimizer prepare timers */
    double min_extract_ms = 0.0;
    double min_hf_ms = 0.0;
    double min_ovf_ms = 0.0;

    /* Query & Extend GPU event ms */
    double ensure_scratch_ms = 0.0;
    double upload_x_ms = 0.0;
    double fill_bm_x_ms = 0.0;
    double slab_rebuild_ms = 0.0;
    double l2_pre_bypass_ms = 0.0;
    double l2_count_ms = 0.0;
    double l2_scatter_ms = 0.0;
    double l2_probe_ms = 0.0;
    double mono_probe_ms = 0.0;
    double prerej_ms = 0.0;
    double sort_hits_ms = 0.0;
    double two_hit_ms = 0.0;
    double extend_short_ms = 0.0;
    double extend_long_ms = 0.0;
    double dedup_frags_ms = 0.0;
    double d2h_frags_ms = 0.0;

    /* Ref-level metadata (preserved across repeated CudaPreparedRef::query calls) */
    bool is_minimizer = false;
    int min_kp = 0;
    int min_w = 0;
    uint32_t min_ref_occs = 0U;
    uint32_t min_ovf_buckets = 0U;
    uint32_t min_ovf_kmers = 0U;
    bool scratch_pool_hit = false;

    /* Query metadata */
    uint32_t l2_part_P = 1U;
    uint32_t num_tiles = 0U;
    uint32_t two_hit_window = 0U;
    uint64_t two_hit_dropped = 0ULL;
    uint64_t prerej_dropped = 0ULL;
    uint64_t tile0_valid_q = 0ULL;
    uint64_t tile0_bypassed_q = 0ULL;
    uint64_t long_seeds = 0ULL;
    bool upload_x_overlapped = false;

    void init(bool enable) {
        enabled = enable;
        if (!enabled) return;
        if (cudaEventCreate(&ev_start) != cudaSuccess ||
            cudaEventCreate(&ev_stop) != cudaSuccess ||
            cudaEventCreate(&h2d_start) != cudaSuccess ||
            cudaEventCreate(&h2d_stop) != cudaSuccess ||
            cudaEventCreate(&h2d_bm_start) != cudaSuccess ||
            cudaEventCreate(&h2d_bm_stop) != cudaSuccess) {
            destroy();
        }
    }

    void destroy() {
        if (ev_start)     { cudaEventDestroy(ev_start);     ev_start = nullptr; }
        if (ev_stop)      { cudaEventDestroy(ev_stop);      ev_stop = nullptr; }
        if (h2d_start)    { cudaEventDestroy(h2d_start);    h2d_start = nullptr; }
        if (h2d_stop)     { cudaEventDestroy(h2d_stop);     h2d_stop = nullptr; }
        if (h2d_bm_start) { cudaEventDestroy(h2d_bm_start); h2d_bm_start = nullptr; }
        if (h2d_bm_stop)  { cudaEventDestroy(h2d_bm_stop);  h2d_bm_stop = nullptr; }
        enabled = false;
    }

    void reset_query_counters() {
        ensure_scratch_ms = 0.0;
        upload_x_ms = 0.0;
        fill_bm_x_ms = 0.0;
        slab_rebuild_ms = 0.0;
        l2_pre_bypass_ms = 0.0;
        l2_count_ms = 0.0;
        l2_scatter_ms = 0.0;
        l2_probe_ms = 0.0;
        mono_probe_ms = 0.0;
        prerej_ms = 0.0;
        sort_hits_ms = 0.0;
        two_hit_ms = 0.0;
        extend_short_ms = 0.0;
        extend_long_ms = 0.0;
        dedup_frags_ms = 0.0;
        d2h_frags_ms = 0.0;
        h2d_recorded = false;
        h2d_bm_recorded = false;
        l2_part_P = 1U;
        num_tiles = 0U;
        two_hit_window = 0U;
        two_hit_dropped = 0ULL;
        prerej_dropped = 0ULL;
        tile0_valid_q = 0ULL;
        tile0_bypassed_q = 0ULL;
        long_seeds = 0ULL;
        upload_x_overlapped = false;
    }
};

/* Non-nesting RAII CUDA Event scope timer (0 overhead when prof == nullptr or !enabled) */
struct CudaEventScope {
    GeckoCudaProfile *prof;
    double *accum_ms;
    cudaStream_t stream;

    CudaEventScope(GeckoCudaProfile *p, double *acc, cudaStream_t s = 0)
        : prof((p && p->enabled) ? p : nullptr), accum_ms(acc), stream(s) {
        if (prof) {
            (void)cudaEventRecord(prof->ev_start, stream);
        }
    }
    ~CudaEventScope() {
        if (prof) {
            float ms = 0.0f;
            if (cudaEventRecord(prof->ev_stop, stream) == cudaSuccess &&
                cudaEventSynchronize(prof->ev_stop) == cudaSuccess &&
                cudaEventElapsedTime(&ms, prof->ev_start, prof->ev_stop) == cudaSuccess) {
                *accum_ms += (double)ms;
            }
        }
    }
};

/* Stream-ordered CUDA memory pool helpers (CUDA 11.2+): eliminates global driver-lock
 * synchronization stalls from cudaMalloc/cudaFree during concurrent multi-stream and
 * per-tile transient allocations while keeping up to 1 GiB warm for sub-microsecond reuse. */
static inline bool gecko_cuda_mempool_supported() {
    static int cached = -1;
    if (cached < 0) {
        int dev = 0, sup = 0;
        if (cudaGetDevice(&dev) == cudaSuccess &&
            cudaDeviceGetAttribute(&sup, cudaDevAttrMemoryPoolsSupported, dev) == cudaSuccess &&
            sup != 0) {
            cudaMemPool_t pool = nullptr;
            if (cudaDeviceGetDefaultMemPool(&pool, dev) == cudaSuccess && pool) {
                uint64_t threshold = 1ULL << 30; /* 1 GiB warm pool */
                (void)cudaMemPoolSetAttribute(pool, cudaMemPoolAttrReleaseThreshold, &threshold);
            }
            cached = 1;
        } else {
            (void)cudaGetLastError();
            cached = 0;
        }
    }
    return cached == 1;
}

static inline void gecko_cuda_trim_mempool(size_t min_bytes_to_keep = 0) {
    if (!gecko_cuda_mempool_supported()) return;
    int dev = 0;
    cudaMemPool_t pool = nullptr;
    if (cudaGetDevice(&dev) == cudaSuccess &&
        cudaDeviceGetDefaultMemPool(&pool, dev) == cudaSuccess && pool) {
        (void)cudaMemPoolTrimTo(pool, min_bytes_to_keep);
    }
}

static inline bool gecko_cuda_vram_info(size_t &out_avail, size_t &out_total) {
    size_t free_b = 0, total_b = 0;
    if (cudaMemGetInfo(&free_b, &total_b) != cudaSuccess) {
        (void)cudaGetLastError();
        return false;
    }
    uint64_t avail = (uint64_t)free_b;
    if (gecko_cuda_mempool_supported()) {
        int dev = 0;
        cudaMemPool_t pool = nullptr;
        if (cudaGetDevice(&dev) == cudaSuccess &&
            cudaDeviceGetDefaultMemPool(&pool, dev) == cudaSuccess && pool) {
            uint64_t reserved = 0, used = 0;
            if (cudaMemPoolGetAttribute(pool, cudaMemPoolAttrReservedMemCurrent, &reserved) == cudaSuccess &&
                cudaMemPoolGetAttribute(pool, cudaMemPoolAttrUsedMemCurrent, &used) == cudaSuccess &&
                reserved > used) {
                avail += (reserved - used);
            }
        }
    }
    out_avail = (size_t)avail;
    out_total = total_b;
    return true;
}

template <typename T>
static inline cudaError_t gecko_cuda_malloc_async(T **ptr, size_t bytes, cudaStream_t stream) {
    if (gecko_cuda_mempool_supported()) {
        return cudaMallocAsync(reinterpret_cast<void **>(ptr), bytes, stream);
    }
    return cudaMalloc(reinterpret_cast<void **>(ptr), bytes);
}

static inline cudaError_t gecko_cuda_free_async(void *ptr, cudaStream_t stream) {
    if (!ptr) return cudaSuccess;
    if (gecko_cuda_mempool_supported()) {
        return cudaFreeAsync(ptr, stream);
    }
    return cudaFree(ptr);
}

template <typename T>
static inline cudaError_t gecko_cuda_malloc_persistent(T **ptr, size_t bytes) {
    cudaError_t err = cudaMalloc(reinterpret_cast<void **>(ptr), bytes);
    if (err != cudaSuccess && gecko_cuda_mempool_supported()) {
        (void)cudaGetLastError();
        gecko_cuda_trim_mempool(0);
        err = cudaMalloc(reinterpret_cast<void **>(ptr), bytes);
    }
    return err;
}

static inline void gpu_ensure_cub_temp(void *&d_temp, size_t &cap, size_t needed) {
    if (needed <= cap) return;
    if (d_temp) {
        CUDA_CHECK_VOID(cudaFree(d_temp));
        d_temp = nullptr;
        cap = 0;
    }
    size_t align = (needed < (1ULL << 20)) ? (64ULL << 10) : (4ULL << 20);
    size_t alloc_bytes = (needed + align - 1ULL) & ~(align - 1ULL);
    if (cudaMalloc(&d_temp, alloc_bytes) != cudaSuccess) {
        (void)cudaGetLastError();
        gecko_cuda_trim_mempool(0);
        CUDA_CHECK_VOID(cudaMalloc(&d_temp, alloc_bytes));
    }
    cap = alloc_bytes;
}

/* ---- Device inline helpers (2-bit PackedSeq & 1-bit bitmaps, templated on PosT = u32/u64) ---- */

template <typename PosT>
__device__ __forceinline__ uint32_t base_2bit_dev(const uint64_t * __restrict__ bits, PosT pos) {
    uint64_t w = __ldg(&bits[pos >> 5]);
    return (uint32_t)((w >> (((uint32_t)pos & 31U) << 1)) & 3ULL);
}

template <typename PosT>
__device__ __forceinline__ uint64_t load_32_2bit(const uint64_t * __restrict__ bits, PosT pos) {
    PosT w = pos >> 5;
    uint32_t shift = ((uint32_t)pos & 31U) << 1;
    uint64_t lo = __ldg(&bits[w]);
    if (shift == 0U) return lo;
    uint64_t hi = __ldg(&bits[w + 1]);
    return (lo >> shift) | (hi << (64U - shift));
}

__device__ __forceinline__ uint64_t reverse_32_2bit_dev(uint64_t x) {
    return gecko_reverse_32_2bit(x);
}

template <typename PosT>
__device__ __forceinline__ bool is_bit_set(const uint32_t * __restrict__ bm, PosT pos) {
    if (!bm) return false;
    return ((__ldg(&bm[pos >> 5]) >> ((uint32_t)pos & 31U)) & 1U) != 0U;
}

template <typename PosT>
__device__ __forceinline__ uint32_t load_32_1bit(const uint32_t * __restrict__ bm, PosT pos) {
    if (!bm) return 0U;
    PosT w = pos >> 5;
    uint32_t shift = (uint32_t)pos & 31U;
    uint32_t lo = __ldg(&bm[w]);
    if (shift == 0U) return lo;
    uint32_t hi = __ldg(&bm[w + 1]);
    return (lo >> shift) | (hi << (32U - shift));
}

template <typename PosT>
__device__ __forceinline__ bool coarse_window_clean_le1024(
    const uint32_t * __restrict__ coarse_bm, PosT start, uint32_t win_len
) {
    return gecko_coarse_window_clean_le1024<PosT>(coarse_bm, start, win_len);
}

template <typename PosT>
__device__ __forceinline__ bool coarse_window_clean(
    const uint32_t * __restrict__ coarse_bm, PosT start, uint32_t win_len
) {
    return gecko_coarse_window_clean<PosT>(coarse_bm, start, win_len);
}

__device__ __forceinline__ uint8_t base_2bit_to_ascii(uint32_t b) {
    return (b == 0U) ? (uint8_t)'A' : (b == 1U) ? (uint8_t)'C' : (b == 2U) ? (uint8_t)'G' : (uint8_t)'T';
}

/* Raw-pointer special-byte decoder (avoids passing GpuSeqView by reference in hot kernels) */
template <typename PosT>
__device__ __forceinline__ uint8_t decode_special_byte_raw(
    const uint64_t * __restrict__ sep_pos,
    uint32_t n_seps,
    const uint64_t * __restrict__ iupac_pos,
    const uint8_t  * __restrict__ iupac_byte,
    uint32_t n_iupac,
    PosT pos
) {
    uint64_t p64 = (uint64_t)pos;
    if (n_seps > 0U) {
        uint32_t lo = 0U, hi = n_seps;
        while (lo < hi) {
            uint32_t mid = lo + ((hi - lo) >> 1);
            if (__ldg(&sep_pos[mid]) < p64) lo = mid + 1U;
            else hi = mid;
        }
        if (lo < n_seps && __ldg(&sep_pos[lo]) == p64) return 0U;
    }
    if (n_iupac > 0U) {
        uint32_t lo = 0U, hi = n_iupac;
        while (lo < hi) {
            uint32_t mid = lo + ((hi - lo) >> 1);
            if (__ldg(&iupac_pos[mid]) < p64) lo = mid + 1U;
            else hi = mid;
        }
        if (lo < n_iupac && __ldg(&iupac_pos[lo]) == p64) return __ldg(&iupac_byte[lo]);
    }
    return (uint8_t)'N';
}

/* Called ONLY when is_bit_set(seq.special_bm, pos) is true. Returns 0 for SEQ_SEP,
 * uppercase IUPAC byte for rare ambiguity codes, or 'N' otherwise. */
template <typename PosT>
__device__ __forceinline__ uint8_t decode_special_byte(const GpuSeqView &seq, PosT pos) {
    return decode_special_byte_raw(
        seq.sep_pos, seq.n_seps, seq.iupac_pos, seq.iupac_byte, seq.n_iupac, pos);
}

__device__ __forceinline__ uint64_t fmix64(uint64_t x) {
    return gecko_fmix64(x);
}

__device__ __forceinline__ uint64_t fmix64_inv(uint64_t x) {
    return gecko_fmix64_inv(x);
}

__device__ __forceinline__ bool is_palindromic_canon(uint64_t canon, int wl, uint64_t eff_mask) {
    return gecko_is_palindromic_canon(canon, wl, eff_mask);
}

/* Pack (strand, tile-relative diag, tile-relative posX) into a bit-bounded sortable uint64_t */
template <typename PosT>
__device__ __forceinline__ uint64_t pack_hit_key_tile(
    HitKeyLayout lay, uint32_t is_rev, PosT posX, PosT posY
) {
    int64_t diag = (int64_t)posX - (int64_t)posY;
    uint64_t rel_diag = (uint64_t)(diag - lay.min_diag);
    uint64_t rel_x = (uint64_t)posX - lay.min_x;
    return ((uint64_t)(is_rev & 1U) << lay.strand_shift)
         | (rel_diag << lay.x_bits)
         | rel_x;
}

template <typename PosT>
__device__ __forceinline__ void unpack_hit_key_tile(
    HitKeyLayout lay, uint64_t key,
    uint32_t &is_rev, PosT &posX, PosT &posY, int64_t &diag
) {
    is_rev = (uint32_t)(key >> lay.strand_shift);
    uint64_t rel_x = key & (uint64_t)lay.x_mask;
    uint64_t x64 = lay.min_x + rel_x;
    uint64_t rel_diag = (key >> lay.x_bits) & lay.diag_mask;
    diag = (int64_t)rel_diag + lay.min_diag;
    posX = (PosT)x64;
    posY = (PosT)((int64_t)x64 - diag);
}

__device__ __forceinline__ uint64_t hit_strand_diag_tile(HitKeyLayout lay, uint64_t key) {
    return key >> lay.x_bits;
}

/* ---- Internal module declarations (all stream-aware + dual 32/64-bit coordinate capable) ---- */
int gpu_fill_runs_bitmap(
    const GeckoRun *d_runs,
    uint32_t n_runs,
    uint64_t len,
    uint32_t *d_bm,
    cudaStream_t stream = 0
);

int gpu_build_coarse_special_bm(
    const uint32_t *d_special_bm,
    uint64_t len,
    uint32_t *d_coarse_bm,
    cudaStream_t stream = 0
);

void gpu_build_revcomp_2bit(
    const uint64_t *d_src_bits,
    uint64_t *d_dst_bits,
    const uint32_t *d_src_special_bm,
    uint32_t *d_dst_special_bm,
    uint64_t len,
    GeckoCudaProfile *prof = nullptr,
    cudaStream_t stream = 0,
    uint32_t *d_dst_special_bm_coarse = nullptr
);

uint64_t gpu_count_valid_kmers(
    const GpuSeqView &seqY,
    int wl,
    void *&d_cub_temp,
    size_t &cub_temp_cap,
    uint64_t *&out_d_chunk_offsets,
    uint32_t &out_num_chunks,
    GeckoCudaProfile *prof = nullptr,
    cudaStream_t stream = 0
);

uint32_t *gpu_build_global_dropped_bitmap(
    const GpuSeqView &seqY,
    int wl,
    uint64_t seed_mask,
    uint32_t freq_limit,
    uint32_t num_slabs,
    void *&d_cub_temp,
    size_t &cub_temp_cap,
    bool is_wide_vals = false,
    GeckoCudaProfile *prof = nullptr,
    cudaStream_t stream = 0
);

GpuRefIndex gpu_build_ref_index(
    const GpuSeqView &seqY,
    int wl,
    uint64_t seed_mask,
    uint32_t freq_limit,
    void *&d_cub_temp,
    size_t &cub_temp_cap,
    uint32_t part_start = 0U,
    uint32_t part_end = 256U,
    const uint64_t *precomp_chunk_offsets = nullptr,
    uint32_t precomp_n_valid = 0U,
    bool build_dropped_bm = true,
    bool is_wide_vals = false,
    GeckoCudaProfile *prof = nullptr,
    cudaStream_t stream = 0
);

void gpu_free_ref_index(GpuRefIndex &idx);

uint32_t gpu_query_tile_left_maximal(
    const GpuSeqView &seqX,
    const GpuSeqView &seqY,
    const GpuSeqView &seqY_rc,
    const GpuRefIndex &idx,
    int wl,
    uint64_t seed_mask,
    bool compare_reverse,
    uint32_t two_hit_window,
    uint8_t max_transitions,
    uint32_t min_len,
    float sim_th,
    int match_score,
    int mismatch_penalty,
    int transition_penalty,
    int xdrop,
    uint64_t tile_start,
    uint64_t tile_end,
    HitKeyLayout key_layout,
    int l2_cache_bytes,
    int query_mode,
    uint32_t *d_stats_buf,
    uint64_t *d_hits,
    uint64_t *d_hits_sorted,
    GpuFrag *d_out_frags,
    uint32_t *d_hit_count,
    void *&d_cub_temp,
    size_t &cub_temp_cap,
    uint32_t max_hits,
    uint32_t &out_raw_leftmax,
    bool &out_overflowed,
    uint64_t *&out_sorted_hits,
    uint64_t *&out_alt_buf,
    bool use_wide_coords = false,
    uint64_t *out_valid_q = nullptr,
    uint64_t *out_bypassed_q = nullptr,
    uint32_t *out_two_hit_dropped = nullptr,
    uint64_t *out_prerejected_hits = nullptr,
    GeckoCudaProfile *prof = nullptr,
    cudaStream_t stream = 0
);

/* W3-F14: GPU Canonical Minimizer Super-Seeding (with HF Exact-k Overflow CSR) */
bool gpu_build_min_index(
    const GpuSeqView &seqY,
    int wl,
    uint32_t freq_limit,
    uint64_t owned_scratch_bytes,
    void *&d_cub_temp,
    size_t &cub_temp_cap,
    GpuMinIndex &out_idx,
    bool is_wide_vals = false,
    GeckoCudaProfile *prof = nullptr,
    cudaStream_t stream = 0
);

void gpu_free_min_index(GpuMinIndex &idx);

uint32_t gpu_query_tile_minimizer(
    const GpuSeqView &seqX,
    const GpuSeqView &seqY,
    const GpuMinIndex &idx,
    int wl,
    bool compare_reverse,
    uint64_t tile_start,
    uint64_t tile_end,
    HitKeyLayout key_layout,
    int l2_cache_bytes,
    int query_mode,
    uint64_t *d_hits,
    uint64_t *d_hits_sorted,
    uint32_t *d_hit_count,
    void *&d_cub_temp,
    size_t &cub_temp_cap,
    uint32_t max_hits,
    uint32_t &out_raw_leftmax,
    bool &out_overflowed,
    uint64_t *&out_sorted_hits,
    uint64_t *&out_alt_buf,
    bool use_wide_coords = false,
    GeckoCudaProfile *prof = nullptr,
    cudaStream_t stream = 0
);

/* W4-F7: CUB bit-bounded SortKeys on d_long_seeds (defined in cuda_bridge.cu so cuda_extend.cu stays 100% CUB-free) */
uint64_t *gpu_sort_long_segs_cub(
    uint64_t *d_buf_a,
    uint64_t *d_buf_b,
    uint32_t n_long,
    uint32_t n_hits,
    void *&d_cub_temp,
    size_t &cub_temp_cap,
    cudaStream_t stream = 0
);

uint32_t gpu_extend_tile_two_tier(
    const uint64_t *d_filtered_hits,
    uint32_t n_hits,
    HitKeyLayout key_layout,
    const GpuSeqView &seqX,
    const GpuSeqView &seqY,
    const GpuSeqView &seqY_rc,
    int wl,
    uint32_t seed_flags,
    uint32_t min_len,
    float sim_th,
    int match_score,
    int mismatch_penalty,
    int transition_penalty,
    int n_penalty,
    int xdrop,
    uint64_t *d_long_seeds,
    uint32_t *d_long_count,
    uint32_t hits_cap,
    void *&d_cub_temp,
    size_t &cub_temp_cap,
    GpuFrag *d_out_frags,
    uint32_t *d_frag_count,
    uint32_t max_frags,
    bool &out_overflowed,
    bool use_wide_coords = false,
    GeckoCudaProfile *prof = nullptr,
    cudaStream_t stream = 0
);

#endif /* __CUDACC__ */

#endif /* GECKO_RUST_CUDA_COMMON_CUH */
