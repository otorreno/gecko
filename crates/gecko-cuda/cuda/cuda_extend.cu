/*
 * cuda_extend.cu
 *
 * Stage 3: Zero-stack two-tier 2-bit GPU bidirectional ungapped extension
 * matching GECKO's exact scoring model (+match, -mismatch, -n_penalty,
 * SEQ_SEP, rare IUPAC):
 *  - F12: Zero local stack frame (0 B stack, 0 STL/LDL across sm_75/80/86/89)
 *    via explicit register pointers + deferred cold special metadata selects,
 *    and guarded FP64 similarity divide behind (length > min_len && fscoreMax > 0).
 *  - F13 / W4-F7: O(1) bounded diagonal segmentation (SEG_CAP=256) with provably lossless
 *    register covered_x skipping (covered_min_x=0 via static/dynamic prefix-nonneg),
 *    O(log seg) binary-search skip, sorted d_long_seeds coalescing (LONG_SEG_CAP=16384),
 *    and W4-F8 true 1,024-bp parallel warp stepping + 30 KiB coarse special_bm summary.
 *  - Dual-path 32/64-bit coordinates:
 *      * Fast path (< 2^31 bp): PosT = uint32_t, SPosT = int32_t with
 *        __launch_bounds__(256, 4) -> <= 64 regs (100% T4 occupancy), 0 B stack / 0 spills.
 *      * Wide path (>= 2^31 bp): PosT = uint64_t, SPosT = int64_t with
 *        __launch_bounds__(256, 2) -> <= 80 regs, 0 B stack / 0 spills up to ~137 Gb.
 *  - Stream-aware execution (cudaStream_t) for concurrent multi-stream all-vs-all.
 *
 * NOTE: NEVER #include <cub/cub.cuh> in this translation unit so standalone
 * static verification inspects strictly the extension kernels.
 */

#include <climits>
#include "cuda_common.cuh"

static __device__ __forceinline__ bool is_transition_ascii(uint8_t a, uint8_t b) {
    return (a == (uint8_t)'A' && b == (uint8_t)'G') ||
           (a == (uint8_t)'G' && b == (uint8_t)'A') ||
           (a == (uint8_t)'C' && b == (uint8_t)'T') ||
           (a == (uint8_t)'T' && b == (uint8_t)'C');
}

template <typename PosT, bool HAS_TS_PEN>
static __device__ __forceinline__ int score_special_pair(
    const uint64_t * __restrict__ sx_bits,
    const uint64_t * __restrict__ sx_sep,
    uint32_t sx_nsep,
    const uint64_t * __restrict__ sx_iupac_pos,
    const uint8_t  * __restrict__ sx_iupac_byte,
    uint32_t sx_niupac,
    PosT px,
    bool sp_x,
    const uint64_t * __restrict__ dy_bits,
    const uint64_t * __restrict__ dy_sep,
    uint32_t dy_nsep,
    const uint64_t * __restrict__ dy_iupac_pos,
    const uint8_t  * __restrict__ dy_iupac_byte,
    uint32_t dy_niupac,
    PosT py,
    bool sp_y,
    int match_score,
    int mismatch_penalty,
    int transition_penalty,
    int n_penalty,
    bool &is_sep,
    int &is_match
) {
    uint8_t cx = sp_x
                     ? decode_special_byte_raw(sx_sep, sx_nsep, sx_iupac_pos, sx_iupac_byte, sx_niupac, px)
                     : base_2bit_to_ascii(base_2bit_dev(sx_bits, px));
    uint8_t cy = sp_y
                     ? decode_special_byte_raw(dy_sep, dy_nsep, dy_iupac_pos, dy_iupac_byte, dy_niupac, py)
                     : base_2bit_to_ascii(base_2bit_dev(dy_bits, py));
    if (cx == 0U || cy == 0U) {
        is_sep = true;
        is_match = 0;
        return 0;
    }
    if (cx == (uint8_t)'N' || cy == (uint8_t)'N') {
        is_match = 0;
        return -n_penalty;
    }
    if (cx == cy) {
        is_match = 1;
        return match_score;
    }
    is_match = 0;
    if constexpr (HAS_TS_PEN) {
        if (is_transition_ascii(cx, cy)) return -transition_penalty;
    }
    return -mismatch_penalty;
}

static __device__ __forceinline__ int warp_inclusive_sum(int val, int lane) {
    #pragma unroll
    for (int off = 1; off < 32; off <<= 1) {
        int n = __shfl_up_sync(0xFFFFFFFFU, val, off);
        if (lane >= off) val += n;
    }
    return val;
}

static __device__ __forceinline__ int warp_inclusive_max(int val, int lane) {
    #pragma unroll
    for (int off = 1; off < 32; off <<= 1) {
        int n = __shfl_up_sync(0xFFFFFFFFU, val, off);
        if (lane >= off && n > val) val = n;
    }
    return val;
}

static __device__ __forceinline__ int warp_sum(int val) {
    #pragma unroll
    for (int off = 16; off > 0; off >>= 1) {
        val += __shfl_xor_sync(0xFFFFFFFFU, val, off);
    }
    return val;
}

static __device__ __forceinline__ int warp_max(int val) {
    #pragma unroll
    for (int off = 16; off > 0; off >>= 1) {
        int other = __shfl_xor_sync(0xFFFFFFFFU, val, off);
        if (other > val) val = other;
    }
    return val;
}

static __device__ __forceinline__ uint64_t pack_long_seg(uint32_t seg_start, uint32_t seg_len) {
    return gecko_pack_long_seg(seg_start, seg_len);
}

/* W4-F7: 1-pass O(1) parallel coalescing of sorted long segments (up to 8 x 128 = 1,024 hits).
 * Requires BOTH exact hit-index contiguity (prev_end == cur_start) AND identical (strand, diag).
 * Compiles to ~20 regs, 0 B stack, 0 spills, 0 STL/LDL on sm_75/80/86/89. */
static __global__ __launch_bounds__(256, 4) void coalesce_long_segs_kernel(
    const uint64_t * __restrict__ hits,
    const uint64_t * __restrict__ in_segs,
    uint32_t n_long,
    HitKeyLayout key_layout,
    uint64_t * __restrict__ out_segs,
    uint32_t * __restrict__ out_count
) {
    constexpr uint32_t CW = GECKO_COALESCE_WIDTH;
    static_assert((CW & (CW - 1U)) == 0U && CW >= 2U, "GECKO_COALESCE_WIDTH must be power of 2");
    uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n_long) return;

    uint64_t seg_i = in_segs[i];
    uint32_t s_i = (uint32_t)(seg_i >> 32);
    uint32_t l_i = (uint32_t)(seg_i & 0xFFFFFFFFULL);
    uint64_t sd_i = hit_strand_diag_tile(key_layout, hits[s_i]);

    /* Non-leader inside aligned CW-entry block: absorbed by earlier leader if contiguous + same sd */
    if (i > 0U && ((i & (CW - 1U)) != 0U)) {
        uint64_t prev = in_segs[i - 1U];
        uint32_t ps = (uint32_t)(prev >> 32);
        uint32_t pl = (uint32_t)(prev & 0xFFFFFFFFULL);
        if (ps + pl == s_i && hit_strand_diag_tile(key_layout, hits[ps]) == sd_i) {
            return;
        }
    }

    uint32_t max_j = (i & ~(CW - 1U)) + CW;
    if (max_j > n_long) max_j = n_long;
    uint32_t cur_end = s_i + l_i;
    for (uint32_t j = i + 1U; j < max_j; j++) {
        uint64_t nxt = in_segs[j];
        uint32_t ns = (uint32_t)(nxt >> 32);
        uint32_t nl = (uint32_t)(nxt & 0xFFFFFFFFULL);
        if (ns != cur_end || hit_strand_diag_tile(key_layout, hits[ns]) != sd_i) {
            break;
        }
        cur_end += nl;
    }
    uint32_t slot = atomicAdd(out_count, 1U);
    out_segs[slot] = pack_long_seg(s_i, cur_end - s_i);
}

template <typename PosT, typename SPosT, bool HAS_TS_PEN>
static __device__ __forceinline__ void extend_short_impl(
    const uint64_t * __restrict__ hits,
    uint32_t n_hits,
    HitKeyLayout key_layout,
    GpuSeqView seqX,
    GpuSeqView seqY,
    GpuSeqView seqY_rc,
    int wl,
    uint32_t seed_flags,
    uint32_t min_len,
    float sim_th,
    int match_score,
    int mismatch_penalty,
    int transition_penalty,
    int n_penalty,
    int xdrop,
    uint64_t * __restrict__ long_seeds,
    uint32_t * __restrict__ long_count,
    GpuFrag * __restrict__ out_frags,
    uint32_t * __restrict__ frag_count,
    uint32_t max_frags
) {
    uint32_t idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= n_hits) return;

    const bool is_spaced = (seed_flags & 1U) != 0U;
    const bool spaced_prefix_nonneg = (seed_flags & 2U) != 0U;

    /* F13 / W4-F7: O(1) fixed-alignment bounded diagonal segmentation (SEG_CAP = 256) */
    uint64_t key0 = hits[idx];
    uint64_t sd0 = hit_strand_diag_tile(key_layout, key0);
    bool same_prev = (idx > 0U) && (hit_strand_diag_tile(key_layout, hits[idx - 1U]) == sd0);
    if (same_prev && ((idx & (GECKO_EXTEND_SEG_CAP - 1U)) != 0U)) return;

    uint32_t max_end = (idx & ~(GECKO_EXTEND_SEG_CAP - 1U)) + GECKO_EXTEND_SEG_CAP;
    if (max_end > n_hits) max_end = n_hits;
    uint32_t seg_end = idx + 1U;
    if (seg_end < max_end && hit_strand_diag_tile(key_layout, hits[seg_end]) == sd0) {
        uint32_t lo = seg_end + 1U, hi = max_end;
        while (lo < hi) {
            uint32_t mid = lo + ((hi - lo) >> 1);
            if (hit_strand_diag_tile(key_layout, hits[mid]) == sd0) lo = mid + 1U;
            else hi = mid;
        }
        seg_end = lo;
    }

    /* F12 / W4-F8: Select ONLY hot sequence pointers into registers (special_bm fetched on cold !clean path) */
    uint32_t is_rev0 = (uint32_t)(key0 >> key_layout.strand_shift);
    const uint64_t * __restrict__ sx_bits = seqX.bits;
    const uint64_t * __restrict__ dy_bits = is_rev0 ? seqY_rc.bits              : seqY.bits;
    const uint32_t * __restrict__ dy_sp_c = is_rev0 ? seqY_rc.special_bm_coarse : seqY.special_bm_coarse;
    SPosT sx_len = (SPosT)seqX.len;
    SPosT dy_len = (SPosT)(is_rev0 ? seqY_rc.len : seqY.len);

    SPosT covered_x = (SPosT)-1;
    SPosT covered_min_x = (SPosT)0;

    uint32_t k = idx;
    while (k < seg_end) {
        uint64_t key = (k == idx) ? key0 : hits[k];
        uint32_t is_rev;
        PosT posX, posY;
        int64_t diag_unused;
        unpack_hit_key_tile<PosT>(key_layout, key, is_rev, posX, posY, diag_unused);

        if ((SPosT)posX <= covered_x && (!is_spaced || (SPosT)posX >= covered_min_x)) {
            uint32_t lo = k + 1U, hi = seg_end;
            if (lo < hi) {
                SPosT last_x = (SPosT)(PosT)(key_layout.min_x + (hits[hi - 1U] & (uint64_t)key_layout.x_mask));
                if (last_x <= covered_x) break;
                while (lo < hi) {
                    uint32_t mid = lo + ((hi - lo) >> 1);
                    SPosT mid_x = (SPosT)(PosT)(key_layout.min_x + (hits[mid] & (uint64_t)key_layout.x_mask));
                    if (mid_x <= covered_x) lo = mid + 1U;
                    else hi = mid;
                }
            }
            k = lo;
            continue;
        }

        SPosT xfilmax = (SPosT)posX + (SPosT)(wl - 1);
        int nIdent = wl;
        int fscore = match_score * wl;
        uint32_t seed_cov_state = 2U; /* 0: fscore<0; 1: >=0, min=posX+wl; 2: >=0, min=0 */
        if (is_spaced) {
            uint64_t span_mask = (wl == 32) ? ~0ULL : ((1ULL << (2 * wl)) - 1ULL);
            uint64_t diff = (load_32_2bit(sx_bits, posX) ^ load_32_2bit(dy_bits, posY)) & span_mask;
            if constexpr (HAS_TS_PEN) {
                int ts = __popcll(((diff >> 1) & ~diff) & 0x5555555555555555ULL);
                int tv = __popcll(diff & 0x5555555555555555ULL);
                nIdent = wl - ts - tv;
                fscore = nIdent * match_score - ts * transition_penalty - tv * mismatch_penalty;
            } else {
                int mm = __popcll((diff | (diff >> 1)) & 0x5555555555555555ULL);
                nIdent = wl - mm;
                fscore = nIdent * match_score - mm * mismatch_penalty;
            }
            if (fscore < 0) {
                seed_cov_state = 0U;
            } else if (spaced_prefix_nonneg || diff == 0ULL ||
                       gecko_all_seed_prefixes_nonneg<HAS_TS_PEN>(
                           diff, wl, match_score, mismatch_penalty, transition_penalty)) {
                seed_cov_state = 2U;
            } else {
                seed_cov_state = 1U;
            }
        }
        int fscoreMax = fscore;
        int maxIdent = nIdent;

        /* ---- Combined Coarse Clean Check over [pos - lim_bwd .. pos + wl + lim_fwd) (<= 288 bp <= 1024 bp) ---- */
        SPosT xfil = (SPosT)posX + (SPosT)wl;
        SPosT ycol = (SPosT)posY + (SPosT)wl;
        SPosT rem_x = sx_len - xfil;
        SPosT rem_y = dy_len - ycol;
        SPosT rem_fwd = (rem_x < rem_y) ? rem_x : rem_y;
        int32_t lim_fwd = (rem_fwd < (SPosT)GECKO_SHORT_CAP) ? (int32_t)rem_fwd : GECKO_SHORT_CAP;

        SPosT rem_bwd = (posX < posY) ? (SPosT)posX : (SPosT)posY;
        int32_t lim_bwd = (rem_bwd < (SPosT)GECKO_SHORT_CAP) ? (int32_t)rem_bwd : GECKO_SHORT_CAP;

        uint32_t win_len = (uint32_t)lim_bwd + (uint32_t)wl + (uint32_t)lim_fwd;
        bool sx_win_clean = (win_len == 0U) ||
            coarse_window_clean_le1024(seqX.special_bm_coarse, (PosT)((SPosT)posX - (SPosT)lim_bwd), win_len);
        bool dy_win_clean = (win_len == 0U) ||
            coarse_window_clean_le1024(dy_sp_c, (PosT)((SPosT)posY - (SPosT)lim_bwd), win_len);

        /* ---- Forward Extension (up to GECKO_SHORT_CAP) ---- */
        {
            bool fwd_terminated = false;
            for (int32_t off = 0; off < lim_fwd && !fwd_terminated; off += 32) {
                int chunk = (lim_fwd - off < 32) ? (int)(lim_fwd - off) : 32;
                PosT px0 = (PosT)(xfil + (SPosT)off);
                PosT py0 = (PosT)(ycol + (SPosT)off);
                uint64_t wx = load_32_2bit(sx_bits, px0);
                uint64_t wy = load_32_2bit(dy_bits, py0);
                uint32_t spx = sx_win_clean ? 0U : load_32_1bit(seqX.special_bm, px0);
                uint32_t spy = dy_win_clean ? 0U : load_32_1bit(is_rev0 ? seqY_rc.special_bm : seqY.special_bm, py0);
                uint32_t sp_any = spx | spy;

                /* Fast-path 1: 32-bp clean exact match */
                if (chunk == 32 && sp_any == 0U && wx == wy && fscore + match_score >= 0) {
                    fscore += 32 * match_score;
                    nIdent += 32;
                    if (fscoreMax < fscore) {
                        fscoreMax = fscore;
                        xfilmax = xfil + (SPosT)(off + 31);
                        maxIdent = nIdent;
                    }
                    continue;
                }

                /* F13 Fast-path 2: 32-bp clean popcnt decay shortcut */
                if (chunk == 32 && sp_any == 0U) {
                    uint64_t diff = wx ^ wy;
                    if constexpr (HAS_TS_PEN) {
                        int ts = __popcll(((diff >> 1) & ~diff) & 0x5555555555555555ULL);
                        int tv = __popcll(diff & 0x5555555555555555ULL);
                        int matches = 32 - ts - tv;
                        int64_t max_drop = (int64_t)ts * (int64_t)transition_penalty
                                         + (int64_t)tv * (int64_t)mismatch_penalty;
                        if ((int64_t)fscore >= max_drop &&
                            (int64_t)fscore <= (int64_t)fscoreMax - (int64_t)matches * (int64_t)match_score &&
                            (xdrop < 0 || ((int64_t)fscoreMax - (int64_t)fscore) <= (int64_t)xdrop - max_drop)) {
                            fscore += matches * match_score - (int)max_drop;
                            nIdent += matches;
                            continue;
                        }
                    } else {
                        int mm = __popcll((diff | (diff >> 1)) & 0x5555555555555555ULL);
                        int matches = 32 - mm;
                        int64_t max_drop = (int64_t)mm * (int64_t)mismatch_penalty;
                        if ((int64_t)fscore >= max_drop &&
                            (int64_t)fscore <= (int64_t)fscoreMax - (int64_t)matches * (int64_t)match_score &&
                            (xdrop < 0 || ((int64_t)fscoreMax - (int64_t)fscore) <= (int64_t)xdrop - max_drop)) {
                            fscore += matches * match_score - mm * mismatch_penalty;
                            nIdent += matches;
                            continue;
                        }
                    }
                }

                if (sp_any == 0U) {
                    uint64_t diff = wx ^ wy;
                    for (int s = 0; s < chunk; s++) {
                        uint32_t d = (uint32_t)(diff & 3ULL);
                        if (d == 0U) {
                            fscore += match_score;
                            nIdent++;
                            if (fscoreMax < fscore) {
                                fscoreMax = fscore;
                                xfilmax = xfil + (SPosT)(off + s);
                                maxIdent = nIdent;
                            }
                        } else if constexpr (HAS_TS_PEN) {
                            fscore -= (d == 2U) ? transition_penalty : mismatch_penalty;
                        } else {
                            fscore -= mismatch_penalty;
                        }
                        if (fscore < 0 || (xdrop >= 0 && ((int64_t)fscoreMax - (int64_t)fscore) > (int64_t)xdrop)) {
                            fwd_terminated = true;
                            break;
                        }
                        diff >>= 2;
                    }
                } else {
                    for (int s = 0; s < chunk; s++) {
                        if (((sp_any >> s) & 1U) == 0U) {
                            uint32_t d = (uint32_t)((wx ^ wy) & 3ULL);
                            if (d == 0U) {
                                fscore += match_score;
                                nIdent++;
                                if (fscoreMax < fscore) {
                                    fscoreMax = fscore;
                                    xfilmax = xfil + (SPosT)(off + s);
                                    maxIdent = nIdent;
                                }
                            } else if constexpr (HAS_TS_PEN) {
                                fscore -= (d == 2U) ? transition_penalty : mismatch_penalty;
                            } else {
                                fscore -= mismatch_penalty;
                            }
                        } else {
                            bool is_sep = false;
                            int is_match = 0;
                            int delta = score_special_pair<PosT, HAS_TS_PEN>(
                                sx_bits, seqX.sep_pos, seqX.n_seps, seqX.iupac_pos, seqX.iupac_byte, seqX.n_iupac,
                                px0 + (PosT)s, ((spx >> s) & 1U) != 0U,
                                dy_bits,
                                is_rev0 ? seqY_rc.sep_pos    : seqY.sep_pos,
                                is_rev0 ? seqY_rc.n_seps     : seqY.n_seps,
                                is_rev0 ? seqY_rc.iupac_pos  : seqY.iupac_pos,
                                is_rev0 ? seqY_rc.iupac_byte : seqY.iupac_byte,
                                is_rev0 ? seqY_rc.n_iupac    : seqY.n_iupac,
                                py0 + (PosT)s, ((spy >> s) & 1U) != 0U,
                                match_score, mismatch_penalty, transition_penalty, n_penalty, is_sep, is_match);
                            if (is_sep) {
                                fwd_terminated = true;
                                break;
                            }
                            fscore += delta;
                            if (is_match) {
                                nIdent++;
                                if (fscoreMax < fscore) {
                                    fscoreMax = fscore;
                                    xfilmax = xfil + (SPosT)(off + s);
                                    maxIdent = nIdent;
                                }
                            }
                        }
                        if (fscore < 0 || (xdrop >= 0 && ((int64_t)fscoreMax - (int64_t)fscore) > (int64_t)xdrop)) {
                            fwd_terminated = true;
                            break;
                        }
                        wx >>= 2;
                        wy >>= 2;
                    }
                }
            }
            if (!fwd_terminated && rem_fwd > (SPosT)GECKO_SHORT_CAP) {
                uint32_t slot = atomicAdd(long_count, 1U);
                long_seeds[slot] = pack_long_seg(k, seg_end - k);
                return;
            }
        }

        /* ---- Backward Extension (up to GECKO_SHORT_CAP) ---- */
        SPosT xfilmax2 = (SPosT)posX;
        {
            SPosT xfil2 = (SPosT)posX - (SPosT)1;
            SPosT ycol2 = (SPosT)posY - (SPosT)1;

            fscore = fscoreMax;
            nIdent = maxIdent;

            bool bwd_terminated = false;
            for (int32_t off = 0; off < lim_bwd && !bwd_terminated; off += 32) {
                int32_t rem_chunk = lim_bwd - off;
                if (rem_chunk >= 32) {
                    PosT bx0 = (PosT)(xfil2 - (SPosT)(off + 31));
                    PosT by0 = (PosT)(ycol2 - (SPosT)(off + 31));
                    uint64_t wx_raw = load_32_2bit(sx_bits, bx0);
                    uint64_t wy_raw = load_32_2bit(dy_bits, by0);
                    uint32_t spx_raw = sx_win_clean ? 0U : load_32_1bit(seqX.special_bm, bx0);
                    uint32_t spy_raw = dy_win_clean ? 0U : load_32_1bit(is_rev0 ? seqY_rc.special_bm : seqY.special_bm, by0);
                    uint32_t sp_any_raw = spx_raw | spy_raw;

                    /* Order-independent Fast-path 1 (zero reversals!) */
                    if (sp_any_raw == 0U && wx_raw == wy_raw && fscore + match_score >= 0) {
                        fscore += 32 * match_score;
                        nIdent += 32;
                        if (fscoreMax < fscore) {
                            fscoreMax = fscore;
                            xfilmax2 = xfil2 - (SPosT)(off + 31);
                            maxIdent = nIdent;
                        }
                        continue;
                    }

                    if (sp_any_raw == 0U) {
                        uint64_t diff_raw = wx_raw ^ wy_raw;
                        if constexpr (HAS_TS_PEN) {
                            int ts = __popcll(((diff_raw >> 1) & ~diff_raw) & 0x5555555555555555ULL);
                            int tv = __popcll(diff_raw & 0x5555555555555555ULL);
                            int matches = 32 - ts - tv;
                            int64_t max_drop = (int64_t)ts * (int64_t)transition_penalty
                                             + (int64_t)tv * (int64_t)mismatch_penalty;
                            if ((int64_t)fscore >= max_drop &&
                                (int64_t)fscore <= (int64_t)fscoreMax - (int64_t)matches * (int64_t)match_score &&
                                (xdrop < 0 || ((int64_t)fscoreMax - (int64_t)fscore) <= (int64_t)xdrop - max_drop)) {
                                fscore += matches * match_score - (int)max_drop;
                                nIdent += matches;
                                continue;
                            }
                            /* Zero-reversal MSB-first clean backward scan */
                            uint64_t d_scan = diff_raw;
                            for (int s = 0; s < 32; s++) {
                                uint32_t d = (uint32_t)(d_scan >> 62);
                                if (d == 0U) {
                                    fscore += match_score;
                                    nIdent++;
                                    if (fscoreMax < fscore) {
                                        fscoreMax = fscore;
                                        xfilmax2 = xfil2 - (SPosT)(off + s);
                                        maxIdent = nIdent;
                                    }
                                } else {
                                    fscore -= (d == 2U) ? transition_penalty : mismatch_penalty;
                                }
                                if (fscore < 0 || (xdrop >= 0 && ((int64_t)fscoreMax - (int64_t)fscore) > (int64_t)xdrop)) {
                                    bwd_terminated = true;
                                    break;
                                }
                                d_scan <<= 2;
                            }
                        } else {
                            uint64_t mm_raw = (diff_raw | (diff_raw >> 1)) & 0x5555555555555555ULL;
                            int mm = __popcll(mm_raw);
                            int matches = 32 - mm;
                            int64_t max_drop = (int64_t)mm * (int64_t)mismatch_penalty;
                            /* Order-independent Fast-path 2 popcnt decay (zero reversals!) */
                            if ((int64_t)fscore >= max_drop &&
                                (int64_t)fscore <= (int64_t)fscoreMax - (int64_t)matches * (int64_t)match_score &&
                                (xdrop < 0 || ((int64_t)fscoreMax - (int64_t)fscore) <= (int64_t)xdrop - max_drop)) {
                                fscore += matches * match_score - mm * mismatch_penalty;
                                nIdent += matches;
                                continue;
                            }
                            /* Zero-reversal MSB-first clean backward scan (odd bits of mm_raw are 0) */
                            uint64_t mm_scan = mm_raw;
                            for (int s = 0; s < 32; s++) {
                                if ((mm_scan >> 62) == 0ULL) {
                                    fscore += match_score;
                                    nIdent++;
                                    if (fscoreMax < fscore) {
                                        fscoreMax = fscore;
                                        xfilmax2 = xfil2 - (SPosT)(off + s);
                                        maxIdent = nIdent;
                                    }
                                } else {
                                    fscore -= mismatch_penalty;
                                }
                                if (fscore < 0 || (xdrop >= 0 && ((int64_t)fscoreMax - (int64_t)fscore) > (int64_t)xdrop)) {
                                    bwd_terminated = true;
                                    break;
                                }
                                mm_scan <<= 2;
                            }
                        }
                    } else {
                        uint64_t wx = reverse_32_2bit_dev(wx_raw);
                        uint64_t wy = reverse_32_2bit_dev(wy_raw);
                        uint32_t spx = __brev(spx_raw);
                        uint32_t spy = __brev(spy_raw);
                        uint32_t sp_any = spx | spy;
                        for (int s = 0; s < 32; s++) {
                            if (((sp_any >> s) & 1U) == 0U) {
                                uint32_t d = (uint32_t)((wx ^ wy) & 3ULL);
                                if (d == 0U) {
                                    fscore += match_score;
                                    nIdent++;
                                    if (fscoreMax < fscore) {
                                        fscoreMax = fscore;
                                        xfilmax2 = xfil2 - (SPosT)(off + s);
                                        maxIdent = nIdent;
                                    }
                                } else if constexpr (HAS_TS_PEN) {
                                    fscore -= (d == 2U) ? transition_penalty : mismatch_penalty;
                                } else {
                                    fscore -= mismatch_penalty;
                                }
                            } else {
                                bool is_sep = false;
                                int is_match = 0;
                                int delta = score_special_pair<PosT, HAS_TS_PEN>(
                                    sx_bits, seqX.sep_pos, seqX.n_seps, seqX.iupac_pos, seqX.iupac_byte, seqX.n_iupac,
                                    (PosT)(xfil2 - (SPosT)(off + s)), ((spx >> s) & 1U) != 0U,
                                    dy_bits,
                                    is_rev0 ? seqY_rc.sep_pos    : seqY.sep_pos,
                                    is_rev0 ? seqY_rc.n_seps     : seqY.n_seps,
                                    is_rev0 ? seqY_rc.iupac_pos  : seqY.iupac_pos,
                                    is_rev0 ? seqY_rc.iupac_byte : seqY.iupac_byte,
                                    is_rev0 ? seqY_rc.n_iupac    : seqY.n_iupac,
                                    (PosT)(ycol2 - (SPosT)(off + s)), ((spy >> s) & 1U) != 0U,
                                    match_score, mismatch_penalty, transition_penalty, n_penalty, is_sep, is_match);
                                if (is_sep) {
                                    bwd_terminated = true;
                                    break;
                                }
                                fscore += delta;
                                if (is_match) {
                                    nIdent++;
                                    if (fscoreMax < fscore) {
                                        fscoreMax = fscore;
                                        xfilmax2 = xfil2 - (SPosT)(off + s);
                                        maxIdent = nIdent;
                                    }
                                }
                            }
                            if (fscore < 0 || (xdrop >= 0 && ((int64_t)fscoreMax - (int64_t)fscore) > (int64_t)xdrop)) {
                                bwd_terminated = true;
                                break;
                            }
                            wx >>= 2;
                            wy >>= 2;
                        }
                    }
                } else {
                    int chunk = (int)rem_chunk;
                    for (int s = 0; s < chunk; s++) {
                        PosT px = (PosT)(xfil2 - (SPosT)(off + s));
                        PosT py = (PosT)(ycol2 - (SPosT)(off + s));
                        bool sp_x = sx_win_clean ? false : is_bit_set(seqX.special_bm, px);
                        bool sp_y = dy_win_clean ? false : is_bit_set(is_rev0 ? seqY_rc.special_bm : seqY.special_bm, py);
                        if (!sp_x && !sp_y) {
                            uint32_t d = base_2bit_dev(sx_bits, px) ^ base_2bit_dev(dy_bits, py);
                            if (d == 0U) {
                                fscore += match_score;
                                nIdent++;
                                if (fscoreMax < fscore) {
                                    fscoreMax = fscore;
                                    xfilmax2 = (SPosT)px;
                                    maxIdent = nIdent;
                                }
                            } else if constexpr (HAS_TS_PEN) {
                                fscore -= (d == 2U) ? transition_penalty : mismatch_penalty;
                            } else {
                                fscore -= mismatch_penalty;
                            }
                        } else {
                            bool is_sep = false;
                            int is_match = 0;
                            int delta = score_special_pair<PosT, HAS_TS_PEN>(
                                sx_bits, seqX.sep_pos, seqX.n_seps, seqX.iupac_pos, seqX.iupac_byte, seqX.n_iupac,
                                px, sp_x,
                                dy_bits,
                                is_rev0 ? seqY_rc.sep_pos    : seqY.sep_pos,
                                is_rev0 ? seqY_rc.n_seps     : seqY.n_seps,
                                is_rev0 ? seqY_rc.iupac_pos  : seqY.iupac_pos,
                                is_rev0 ? seqY_rc.iupac_byte : seqY.iupac_byte,
                                is_rev0 ? seqY_rc.n_iupac    : seqY.n_iupac,
                                py, sp_y,
                                match_score, mismatch_penalty, transition_penalty, n_penalty, is_sep, is_match);
                            if (is_sep) {
                                bwd_terminated = true;
                                break;
                            }
                            fscore += delta;
                            if (is_match) {
                                nIdent++;
                                if (fscoreMax < fscore) {
                                    fscoreMax = fscore;
                                    xfilmax2 = (SPosT)px;
                                    maxIdent = nIdent;
                                }
                            }
                        }
                        if (fscore < 0 || (xdrop >= 0 && ((int64_t)fscoreMax - (int64_t)fscore) > (int64_t)xdrop)) {
                            bwd_terminated = true;
                            break;
                        }
                    }
                }
            }
            if (!bwd_terminated && rem_bwd > (SPosT)GECKO_SHORT_CAP) {
                uint32_t slot = atomicAdd(long_count, 1U);
                long_seeds[slot] = pack_long_seg(k, seg_end - k);
                return;
            }
        }

        /* F12 + F13: Guarded FP64 divide + provably lossless covered_x update */
        uint32_t length = (uint32_t)(xfilmax - xfilmax2 + (SPosT)1);
        if (length > min_len) {
            bool accepted = false;
            if (fscoreMax > 0) {
                float sim = (float)((double)fscoreMax * 100.0 /
                                    (double)((uint64_t)length * (uint64_t)match_score));
                if (sim > sim_th) {
                    accepted = true;
                    uint32_t slot = atomicAdd(frag_count, 1U);
                    if (slot < max_frags) {
                        uint64_t yStart = (uint64_t)((int64_t)posY + ((int64_t)xfilmax2 - (int64_t)posX));
                        out_frags[slot].xStart = (uint64_t)xfilmax2;
                        out_frags[slot].yStart = yStart;
                        out_frags[slot].length = length;
                        out_frags[slot].ident  = (uint32_t)maxIdent;
                        out_frags[slot].score  = (uint32_t)fscoreMax;
                        out_frags[slot].flags  = is_rev0 & 1U;
                    }
                }
            }
            if (accepted && seed_cov_state != 0U) {
                SPosT new_cov = is_spaced ? (xfilmax - (SPosT)(wl - 1)) : xfilmax;
                SPosT new_min = (seed_cov_state == 2U) ? (SPosT)0 : ((SPosT)posX + (SPosT)wl);
                if (new_cov > covered_x) {
                    covered_x = new_cov;
                    covered_min_x = new_min;
                } else if (new_cov == covered_x && new_min < covered_min_x) {
                    covered_min_x = new_min;
                }
            }
        } else if (seed_cov_state != 0U) {
            SPosT new_cov = is_spaced ? (xfilmax - (SPosT)(wl - 1)) : xfilmax;
            SPosT new_min = (seed_cov_state == 2U) ? (SPosT)0 : ((SPosT)posX + (SPosT)wl);
            if (!is_spaced || new_cov >= new_min) {
                if (new_cov > covered_x) {
                    covered_x = new_cov;
                    covered_min_x = new_min;
                } else if (new_cov == covered_x && new_min < covered_min_x) {
                    covered_min_x = new_min;
                }
            }
        }
        k++;
    }
}

/* W4-F8b: Exact 100% lossless single-pass backward wl-block warp skip for rejected long HSPs
 * (length > min_len && sim <= sim_th). Eliminates O(L^2) re-extension on repetitive LINE/Alu/HERV
 * diagonals with 0 B stack and 0 B smem (exact GPU twin of gecko_rejected_skip_blocks_host). */
template <typename PosT, typename SPosT, bool HAS_TS_PEN>
static __device__ __forceinline__ SPosT gecko_rejected_skip_warp(
    GpuSeqView seqX,
    GpuSeqView seqY,
    GpuSeqView seqY_rc,
    const uint64_t * __restrict__ sx_bits,
    const uint64_t * __restrict__ dy_bits,
    uint32_t is_rev0,
    PosT posX,
    PosT posY,
    SPosT xfilmax,
    int fwd_fscoreMax,
    int wl,
    bool is_spaced,
    int match_score,
    int mismatch_penalty,
    int transition_penalty,
    int n_penalty,
    int lane
) {
    uint32_t span = (uint32_t)(xfilmax - (SPosT)posX + (SPosT)1);
    uint32_t wl_u = (uint32_t)wl;
    uint32_t n_blocks = (span + wl_u - 1U) / wl_u;
    if (n_blocks <= 1U) return (SPosT)posX;

    uint32_t n_groups = (n_blocks + 31U) >> 5;
    int running_end_s = fwd_fscoreMax;
    int running_suf_min = INT_MAX;
    uint32_t safe_b = n_blocks - 1U;

    for (int g = (int)n_groups - 1; g >= 0; g--) {
        uint32_t b = ((uint32_t)g << 5) + (uint32_t)lane;
        bool active = (b < n_blocks);
        int c_sum = 0;
        int c_min_pref = INT_MAX;
        int c_max_pref = 0;
        bool hit_sep = false;

        if (active) {
            uint32_t boff = b * wl_u;
            uint32_t blen = (span - boff < wl_u) ? (span - boff) : wl_u;
            PosT px0 = (PosT)((SPosT)posX + (SPosT)boff);
            PosT py0 = (PosT)((SPosT)posY + (SPosT)boff);
            bool sx_cl = coarse_window_clean_le1024(seqX.special_bm_coarse, px0, blen);
            bool dy_cl = coarse_window_clean_le1024(
                is_rev0 ? seqY_rc.special_bm_coarse : seqY.special_bm_coarse, py0, blen);
            uint64_t wx = load_32_2bit(sx_bits, px0);
            uint64_t wy = load_32_2bit(dy_bits, py0);
            uint32_t spx = sx_cl ? 0U : load_32_1bit(seqX.special_bm, px0);
            uint32_t spy = dy_cl ? 0U : load_32_1bit(is_rev0 ? seqY_rc.special_bm : seqY.special_bm, py0);
            uint32_t sp_any = spx | spy;

            if (sp_any == 0U) {
                uint64_t d64 = wx ^ wy;
                int pref = 0;
                #pragma unroll 1
                for (uint32_t s = 0U; s < blen; s++) {
                    uint32_t d = (uint32_t)(d64 & 3ULL);
                    d64 >>= 2;
                    if (d == 0U) {
                        pref += match_score;
                    } else if constexpr (HAS_TS_PEN) {
                        pref -= (d == 2U) ? transition_penalty : mismatch_penalty;
                    } else {
                        pref -= mismatch_penalty;
                    }
                    if (pref < c_min_pref) c_min_pref = pref;
                    if (pref > c_max_pref) c_max_pref = pref;
                }
                c_sum = pref;
            } else {
                int pref = 0;
                #pragma unroll 1
                for (uint32_t s = 0U; s < blen; s++) {
                    if (((sp_any >> s) & 1U) == 0U) {
                        uint32_t d = (uint32_t)(((wx ^ wy) >> (s << 1)) & 3ULL);
                        if (d == 0U) {
                            pref += match_score;
                        } else if constexpr (HAS_TS_PEN) {
                            pref -= (d == 2U) ? transition_penalty : mismatch_penalty;
                        } else {
                            pref -= mismatch_penalty;
                        }
                    } else {
                        bool is_sep = false;
                        int is_match = 0;
                        int delta = score_special_pair<PosT, HAS_TS_PEN>(
                            sx_bits, seqX.sep_pos, seqX.n_seps, seqX.iupac_pos, seqX.iupac_byte, seqX.n_iupac,
                            px0 + (PosT)s, ((spx >> s) & 1U) != 0U,
                            dy_bits,
                            is_rev0 ? seqY_rc.sep_pos    : seqY.sep_pos,
                            is_rev0 ? seqY_rc.n_seps     : seqY.n_seps,
                            is_rev0 ? seqY_rc.iupac_pos  : seqY.iupac_pos,
                            is_rev0 ? seqY_rc.iupac_byte : seqY.iupac_byte,
                            is_rev0 ? seqY_rc.n_iupac    : seqY.n_iupac,
                            py0 + (PosT)s, ((spy >> s) & 1U) != 0U,
                            match_score, mismatch_penalty, transition_penalty, n_penalty, is_sep, is_match);
                        if (is_sep) { hit_sep = true; break; }
                        pref += delta;
                    }
                    if (pref < c_min_pref) c_min_pref = pref;
                    if (pref > c_max_pref) c_max_pref = pref;
                }
                c_sum = pref;
            }
        }

        if (__ballot_sync(0xFFFFFFFFU, hit_sep) != 0U) return (SPosT)posX;

        int incl_sum = warp_inclusive_sum(c_sum, lane);
        int blk_total = __shfl_sync(0xFFFFFFFFU, incl_sum, 31);
        int blk_start_s = running_end_s - blk_total;
        int enter_s = blk_start_s + (incl_sum - c_sum);
        int c_min = active ? (enter_s + c_min_pref) : INT_MAX;
        int c_max = active ? (enter_s + c_max_pref) : INT_MIN;

        int suf_min = c_min;
        #pragma unroll
        for (int step = 1; step < 32; step <<= 1) {
            int other = __shfl_down_sync(0xFFFFFFFFU, suf_min, step);
            if (lane + step < 32 && other < suf_min) suf_min = other;
        }
        if (running_suf_min < suf_min) suf_min = running_suf_min;

        int next_sm_down = __shfl_down_sync(0xFFFFFFFFU, suf_min, 1);
        int next_sm = (lane < 31) ? next_sm_down : running_suf_min;
        bool bad = (b + 1U < n_blocks) && !(c_min > 0 && c_max <= next_sm);
        uint32_t bad_mask = __ballot_sync(0xFFFFFFFFU, bad);
        if (bad_mask != 0U) {
            safe_b = ((uint32_t)g << 5) + (uint32_t)(__ffs(bad_mask) - 1);
        }

        running_end_s = blk_start_s;
        running_suf_min = __shfl_sync(0xFFFFFFFFU, suf_min, 0);
    }

    if (running_end_s != 0 || safe_b == 0U) return (SPosT)posX;
    SPosT raw_end = (SPosT)posX + (SPosT)(safe_b * wl_u) - (SPosT)1;
    SPosT max_sp = is_spaced ? (xfilmax - (SPosT)(wl - 1)) : xfilmax;
    SPosT res = (raw_end < max_sp) ? raw_end : max_sp;
    return (res > (SPosT)posX) ? res : (SPosT)posX;
}

template <typename PosT, typename SPosT, bool HAS_TS_PEN>
static __device__ __forceinline__ void extend_long_warp_impl(
    const uint64_t * __restrict__ hits,
    const uint64_t * __restrict__ long_segs,
    uint32_t n_long,
    HitKeyLayout key_layout,
    GpuSeqView seqX,
    GpuSeqView seqY,
    GpuSeqView seqY_rc,
    int wl,
    uint32_t seed_flags,
    uint32_t min_len,
    float sim_th,
    int match_score,
    int mismatch_penalty,
    int transition_penalty,
    int n_penalty,
    int xdrop,
    GpuFrag * __restrict__ out_frags,
    uint32_t * __restrict__ frag_count,
    uint32_t max_frags
) {
    uint32_t warp_id = ((uint32_t)blockIdx.x * blockDim.x + threadIdx.x) >> 5;
    int lane = (int)(threadIdx.x & 31U);
    if (warp_id >= n_long) return;

    const bool is_spaced = (seed_flags & 1U) != 0U;
    const bool spaced_prefix_nonneg = (seed_flags & 2U) != 0U;

    uint64_t seg = long_segs[warp_id];
    uint32_t seg_start = (uint32_t)(seg >> 32);
    uint32_t seg_len   = (uint32_t)(seg & 0xFFFFFFFFULL);
    if (seg_len == 0U) return;

    uint64_t key0 = hits[seg_start];
    uint32_t is_rev0 = (uint32_t)(key0 >> key_layout.strand_shift);

    /* F12 / W4-F8: Explicit register pointers (special_bm, coarse, and len fetched from cmem[0] inline) */
    const uint64_t * __restrict__ sx_bits = seqX.bits;
    const uint64_t * __restrict__ dy_bits = is_rev0 ? seqY_rc.bits : seqY.bits;

    SPosT covered_x = (SPosT)-1;
    SPosT covered_min_x = (SPosT)0;

    uint32_t m = 0U;
    while (m < seg_len) {
        uint64_t key = (m == 0U) ? key0 : hits[seg_start + m];
        uint32_t is_rev;
        PosT posX, posY;
        int64_t diag_unused;
        unpack_hit_key_tile<PosT>(key_layout, key, is_rev, posX, posY, diag_unused);

        if ((SPosT)posX <= covered_x && (!is_spaced || (SPosT)posX >= covered_min_x)) {
            uint32_t lo = m + 1U, hi = seg_len;
            if (lo < hi) {
                SPosT last_x = (SPosT)(PosT)(key_layout.min_x + (hits[seg_start + hi - 1U] & (uint64_t)key_layout.x_mask));
                if (last_x <= covered_x) break;
                while (lo < hi) {
                    uint32_t mid = lo + ((hi - lo) >> 1);
                    SPosT mid_x = (SPosT)(PosT)(key_layout.min_x + (hits[seg_start + mid] & (uint64_t)key_layout.x_mask));
                    if (mid_x <= covered_x) lo = mid + 1U;
                    else hi = mid;
                }
            }
            m = lo;
            continue;
        }

        SPosT xfilmax = (SPosT)posX + (SPosT)(wl - 1);
        int nIdent = wl;
        int fscore = match_score * wl;
        uint32_t seed_cov_state = 2U; /* 0: fscore<0; 1: >=0, min=posX+wl; 2: >=0, min=0 */
        if (is_spaced) {
            uint64_t span_mask = (wl == 32) ? ~0ULL : ((1ULL << (2 * wl)) - 1ULL);
            uint64_t diff = (load_32_2bit(sx_bits, posX) ^ load_32_2bit(dy_bits, posY)) & span_mask;
            if constexpr (HAS_TS_PEN) {
                int ts = __popcll(((diff >> 1) & ~diff) & 0x5555555555555555ULL);
                int tv = __popcll(diff & 0x5555555555555555ULL);
                nIdent = wl - ts - tv;
                fscore = nIdent * match_score - ts * transition_penalty - tv * mismatch_penalty;
            } else {
                int mm = __popcll((diff | (diff >> 1)) & 0x5555555555555555ULL);
                nIdent = wl - mm;
                fscore = nIdent * match_score - mm * mismatch_penalty;
            }
            if (fscore < 0) {
                seed_cov_state = 0U;
            } else if (spaced_prefix_nonneg || diff == 0ULL ||
                       gecko_all_seed_prefixes_nonneg<HAS_TS_PEN>(
                           diff, wl, match_score, mismatch_penalty, transition_penalty)) {
                seed_cov_state = 2U;
            } else {
                seed_cov_state = 1U;
            }
        }
        int fscoreMax = fscore;
        int maxIdent = nIdent;

        /* ---- Forward Extension: W4-F8 True 1,024-bp Parallel Warp Stepping + 32-bp Tail ---- */
        {
            SPosT xfil = (SPosT)posX + (SPosT)wl;
            SPosT ycol = (SPosT)posY + (SPosT)wl;
            SPosT rem_x = (SPosT)seqX.len - xfil;
            SPosT rem_y = (SPosT)(is_rev0 ? seqY_rc.len : seqY.len) - ycol;
            SPosT rem_fwd = (rem_x < rem_y) ? rem_x : rem_y;

            SPosT off = (SPosT)0;
            while (off < rem_fwd) {
                SPosT rem_chunk = rem_fwd - off;
                uint64_t wx = 0ULL, wy = 0ULL;
                uint32_t spx = 0U, spy = 0U;

                if (rem_chunk >= (SPosT)1024) {
                    PosT l_px = (PosT)(xfil + off + (SPosT)(lane << 5));
                    PosT l_py = (PosT)(ycol + off + (SPosT)(lane << 5));
                    uint64_t l_wx = load_32_2bit(sx_bits, l_px);
                    uint64_t l_wy = load_32_2bit(dy_bits, l_py);
                    bool sx_clean = coarse_window_clean_le1024(seqX.special_bm_coarse, (PosT)(xfil + off), 1024U);
                    bool dy_clean = coarse_window_clean_le1024(
                        is_rev0 ? seqY_rc.special_bm_coarse : seqY.special_bm_coarse, (PosT)(ycol + off), 1024U);
                    uint32_t l_spx = sx_clean ? 0U : load_32_1bit(seqX.special_bm, l_px);
                    uint32_t l_spy = dy_clean ? 0U : load_32_1bit(is_rev0 ? seqY_rc.special_bm : seqY.special_bm, l_py);

                    uint32_t sp_mask = __ballot_sync(0xFFFFFFFFU, (l_spx | l_spy) != 0U);
                    if (sp_mask == 0U) {
                        uint64_t d64 = l_wx ^ l_wy;

                        /* Fast-path A: all 1,024 bp clean exact match */
                        if (__ballot_sync(0xFFFFFFFFU, d64 != 0ULL) == 0U && fscore + match_score >= 0) {
                            fscore += 1024 * match_score;
                            nIdent += 1024;
                            if (fscore > fscoreMax) {
                                fscoreMax = fscore;
                                xfilmax = xfil + off + (SPosT)1023;
                                maxIdent = nIdent;
                            }
                            off += (SPosT)1024;
                            continue;
                        }

                        /* Fast-path B: 1,024-bp clean coalesced popcnt decay tail (1 popcnt/lane, 0 loops) */
                        int max_pen = HAS_TS_PEN
                            ? ((transition_penalty > mismatch_penalty) ? transition_penalty : mismatch_penalty)
                            : mismatch_penalty;
                        if ((int64_t)fscore >= 1024LL * (int64_t)max_pen &&
                            (int64_t)fscore <= (int64_t)fscoreMax - 1024LL * (int64_t)match_score &&
                            (xdrop < 0 || ((int64_t)fscoreMax - (int64_t)fscore) <= (int64_t)xdrop - 1024LL * (int64_t)max_pen)) {
                            if constexpr (HAS_TS_PEN) {
                                int l_ts = __popcll(((d64 >> 1) & ~d64) & 0x5555555555555555ULL);
                                int l_tv = __popcll(d64 & 0x5555555555555555ULL);
                                int total_ts = warp_sum(l_ts);
                                int total_tv = warp_sum(l_tv);
                                int total_matches = 1024 - total_ts - total_tv;
                                fscore += total_matches * match_score
                                        - total_ts * transition_penalty
                                        - total_tv * mismatch_penalty;
                                nIdent += total_matches;
                            } else {
                                int l_mm = __popcll((d64 | (d64 >> 1)) & 0x5555555555555555ULL);
                                int total_mm = warp_sum(l_mm);
                                int total_matches = 1024 - total_mm;
                                fscore += total_matches * match_score - total_mm * mismatch_penalty;
                                nIdent += total_matches;
                            }
                            off += (SPosT)1024;
                            continue;
                        }

                        if (xdrop < 0) {
                            /* W4-F8: True 1,024-bp parallel warp stepping (32 lanes x 32 bp in parallel) */
                            int chunk_sum, chunk_matches, local_min_pref, local_max_pref;
                            uint32_t local_max_packed;
                            gecko_score_32bp_clean_chunk</*FORWARD=*/true, HAS_TS_PEN>(
                                d64, match_score, mismatch_penalty, transition_penalty,
                                chunk_sum, chunk_matches, local_min_pref, local_max_pref, local_max_packed);

                            int incl_sum     = warp_inclusive_sum(chunk_sum, lane);
                            int incl_matches = warp_inclusive_sum(chunk_matches, lane);
                            int enter_score   = fscore + (incl_sum - chunk_sum);
                            int enter_matches = nIdent + (incl_matches - chunk_matches);

                            uint32_t neg_mask = __ballot_sync(0xFFFFFFFFU, enter_score + local_min_pref < 0);
                            int active_lanes = neg_mask ? (__ffs(neg_mask) - 1) : 32;

                            if (active_lanes > 0) {
                                int cand_score = (lane < active_lanes) ? (enter_score + local_max_pref) : INT_MIN;
                                int blk_max = warp_max(cand_score);
                                if (blk_max > fscoreMax) {
                                    uint32_t max_mask = __ballot_sync(
                                        0xFFFFFFFFU, (lane < active_lanes) && (cand_score == blk_max));
                                    int best_lane = __ffs(max_mask) - 1;
                                    uint32_t pk = __shfl_sync(0xFFFFFFFFU, local_max_packed, best_lane);
                                    int best_s   = (int)(pk & 31U);
                                    int best_m   = (int)(pk >> 5);
                                    int best_ent = __shfl_sync(0xFFFFFFFFU, enter_matches, best_lane);
                                    fscoreMax = blk_max;
                                    xfilmax = xfil + off + (SPosT)((best_lane << 5) + best_s);
                                    maxIdent = best_ent + best_m;
                                }
                            }

                            if (neg_mask == 0U) {
                                fscore += __shfl_sync(0xFFFFFFFFU, incl_sum, 31);
                                nIdent += __shfl_sync(0xFFFFFFFFU, incl_matches, 31);
                                off += (SPosT)1024;
                                continue;
                            }

                            /* Termination inside active_lanes (= neg_lane): runs AT MOST ONCE per forward pass */
                            fscore = __shfl_sync(0xFFFFFFFFU, enter_score, active_lanes);
                            nIdent = __shfl_sync(0xFFFFFFFFU, enter_matches, active_lanes);
                            off += (SPosT)(active_lanes << 5);
                            if (lane == 0) {
                                wx = load_32_2bit(sx_bits, (PosT)(xfil + off));
                                wy = load_32_2bit(dy_bits, (PosT)(ycol + off));
                            }
                            wx = __shfl_sync(0xFFFFFFFFU, wx, 0);
                            wy = __shfl_sync(0xFFFFFFFFU, wy, 0);
                            spx = 0U;
                            spy = 0U;
                            rem_chunk = rem_fwd - off;
                        } else {
                            /* X-drop exact mode: fall through to 32-lane warp prefix-max step (0 extra loads) */
                            wx  = __shfl_sync(0xFFFFFFFFU, l_wx, 0);
                            wy  = __shfl_sync(0xFFFFFFFFU, l_wy, 0);
                            spx = 0U;
                            spy = 0U;
                        }
                    } else {
                        /* Rare special base(s) in 1,024-bp window: broadcast lane 0 to 32-lane exact step */
                        wx  = __shfl_sync(0xFFFFFFFFU, l_wx,  0);
                        wy  = __shfl_sync(0xFFFFFFFFU, l_wy,  0);
                        spx = __shfl_sync(0xFFFFFFFFU, l_spx, 0);
                        spy = __shfl_sync(0xFFFFFFFFU, l_spy, 0);
                    }
                } else {
                    if (lane == 0) {
                        PosT px0 = (PosT)(xfil + off);
                        PosT py0 = (PosT)(ycol + off);
                        uint32_t wlen = (rem_chunk < (SPosT)32) ? (uint32_t)rem_chunk : 32U;
                        wx = load_32_2bit(sx_bits, px0);
                        wy = load_32_2bit(dy_bits, py0);
                        spx = coarse_window_clean_le1024(seqX.special_bm_coarse, px0, wlen)
                            ? 0U : load_32_1bit(seqX.special_bm, px0);
                        spy = coarse_window_clean_le1024(
                            is_rev0 ? seqY_rc.special_bm_coarse : seqY.special_bm_coarse, py0, wlen)
                            ? 0U : load_32_1bit(is_rev0 ? seqY_rc.special_bm : seqY.special_bm, py0);
                    }
                    wx  = __shfl_sync(0xFFFFFFFFU, wx,  0);
                    wy  = __shfl_sync(0xFFFFFFFFU, wy,  0);
                    spx = __shfl_sync(0xFFFFFFFFU, spx, 0);
                    spy = __shfl_sync(0xFFFFFFFFU, spy, 0);
                }

                uint32_t sp_any = spx | spy;

                bool in_bounds = ((SPosT)lane < rem_chunk);
                int delta = 0, is_match = 0;
                bool is_sep = !in_bounds;

                if (in_bounds) {
                    if (((sp_any >> lane) & 1U) == 0U) {
                        uint32_t d = (uint32_t)(((wx ^ wy) >> (lane << 1)) & 3ULL);
                        if (d == 0U) { delta = match_score; is_match = 1; }
                        else if constexpr (HAS_TS_PEN) { delta = (d == 2U) ? -transition_penalty : -mismatch_penalty; }
                        else { delta = -mismatch_penalty; }
                    } else {
                        delta = score_special_pair<PosT, HAS_TS_PEN>(
                            sx_bits, seqX.sep_pos, seqX.n_seps, seqX.iupac_pos, seqX.iupac_byte, seqX.n_iupac,
                            (PosT)(xfil + off + (SPosT)lane), ((spx >> lane) & 1U) != 0U,
                            dy_bits,
                            is_rev0 ? seqY_rc.sep_pos    : seqY.sep_pos,
                            is_rev0 ? seqY_rc.n_seps     : seqY.n_seps,
                            is_rev0 ? seqY_rc.iupac_pos  : seqY.iupac_pos,
                            is_rev0 ? seqY_rc.iupac_byte : seqY.iupac_byte,
                            is_rev0 ? seqY_rc.n_iupac    : seqY.n_iupac,
                            (PosT)(ycol + off + (SPosT)lane), ((spy >> lane) & 1U) != 0U,
                            match_score, mismatch_penalty, transition_penalty, n_penalty, is_sep, is_match);
                    }
                }

                uint32_t sep_mask = __ballot_sync(0xFFFFFFFFU, is_sep);
                int sep_lane = sep_mask ? (__ffs(sep_mask) - 1) : 32;
                if (lane >= sep_lane) { delta = 0; is_match = 0; }

                int psum = warp_inclusive_sum(delta, lane);
                int pmatch = warp_inclusive_sum(is_match, lane);
                int score_here = fscore + psum;
                int pmax = warp_inclusive_max(score_here, lane);
                int running_max = (pmax > fscoreMax) ? pmax : fscoreMax;
                bool died_here = (lane < sep_lane) && (score_here < 0 ||
                    (xdrop >= 0 && ((int64_t)running_max - (int64_t)score_here) > (int64_t)xdrop));

                uint32_t neg_mask = __ballot_sync(0xFFFFFFFFU, died_here);
                int neg_lane = neg_mask ? (__ffs(neg_mask) - 1) : 32;
                int active_end = (sep_lane <= neg_lane) ? sep_lane : (neg_lane + 1);

                int cand_score = (lane < active_end) ? score_here : INT_MIN;
                int chunk_max = warp_max(cand_score);
                if (chunk_max > fscoreMax) {
                    uint32_t max_mask = __ballot_sync(0xFFFFFFFFU, (lane < active_end) && (score_here == chunk_max));
                    int best_lane = __ffs(max_mask) - 1;
                    int best_pmatch = __shfl_sync(0xFFFFFFFFU, pmatch, best_lane);
                    fscoreMax = chunk_max;
                    xfilmax = xfil + off + (SPosT)best_lane;
                    maxIdent = nIdent + best_pmatch;
                }

                if (sep_mask || neg_mask) break;

                fscore = __shfl_sync(0xFFFFFFFFU, score_here, 31);
                nIdent += __shfl_sync(0xFFFFFFFFU, pmatch, 31);
                off += (SPosT)32;
            }
        }

        /* ---- Backward Extension: Coalesced 1,024-bp + 32-bp Warp Stepping (rlane = 31 - lane) ---- */
        const int fwd_fscoreMax = fscoreMax;
        SPosT xfilmax2 = (SPosT)posX;
        {
            SPosT xfil2 = (SPosT)posX - (SPosT)1;
            SPosT ycol2 = (SPosT)posY - (SPosT)1;
            SPosT rem_bwd = (posX < posY) ? (SPosT)posX : (SPosT)posY;
            fscore = fscoreMax;
            nIdent = maxIdent;

            int rlane = 31 - lane;
            SPosT off = (SPosT)0;
            while (off < rem_bwd) {
                SPosT rem_chunk = rem_bwd - off;
                int delta = 0, is_match = 0;
                bool is_sep = false;

                if (rem_chunk >= (SPosT)32) {
                    uint64_t wx = 0ULL, wy = 0ULL;
                    uint32_t spx = 0U, spy = 0U;

                    if (rem_chunk >= (SPosT)1024) {
                        PosT bx_min = (PosT)(xfil2 - off - (SPosT)1023);
                        PosT by_min = (PosT)(ycol2 - off - (SPosT)1023);
                        PosT bx_l = (PosT)(xfil2 - off - (SPosT)((lane + 1) << 5) + (SPosT)1);
                        PosT by_l = (PosT)(ycol2 - off - (SPosT)((lane + 1) << 5) + (SPosT)1);
                        uint64_t l_wx = load_32_2bit(sx_bits, bx_l);
                        uint64_t l_wy = load_32_2bit(dy_bits, by_l);
                        bool sx_clean = coarse_window_clean_le1024(seqX.special_bm_coarse, bx_min, 1024U);
                        bool dy_clean = coarse_window_clean_le1024(
                            is_rev0 ? seqY_rc.special_bm_coarse : seqY.special_bm_coarse, by_min, 1024U);
                        uint32_t l_spx = sx_clean ? 0U : load_32_1bit(seqX.special_bm, bx_l);
                        uint32_t l_spy = dy_clean ? 0U : load_32_1bit(is_rev0 ? seqY_rc.special_bm : seqY.special_bm, by_l);

                        uint32_t sp_mask = __ballot_sync(0xFFFFFFFFU, (l_spx | l_spy) != 0U);
                        if (sp_mask == 0U) {
                            uint64_t d64 = l_wx ^ l_wy;

                            /* Fast-path A: all 1,024 bp clean exact match */
                            if (__ballot_sync(0xFFFFFFFFU, d64 != 0ULL) == 0U && fscore + match_score >= 0) {
                                fscore += 1024 * match_score;
                                nIdent += 1024;
                                if (fscore > fscoreMax) {
                                    fscoreMax = fscore;
                                    xfilmax2 = xfil2 - off - (SPosT)1023;
                                    maxIdent = nIdent;
                                }
                                off += (SPosT)1024;
                                continue;
                            }

                            /* Fast-path B: 1,024-bp clean coalesced popcnt decay tail (order-independent!) */
                            int max_pen = HAS_TS_PEN
                                ? ((transition_penalty > mismatch_penalty) ? transition_penalty : mismatch_penalty)
                                : mismatch_penalty;
                            if ((int64_t)fscore >= 1024LL * (int64_t)max_pen &&
                                (int64_t)fscore <= (int64_t)fscoreMax - 1024LL * (int64_t)match_score &&
                                (xdrop < 0 || ((int64_t)fscoreMax - (int64_t)fscore) <= (int64_t)xdrop - 1024LL * (int64_t)max_pen)) {
                                if constexpr (HAS_TS_PEN) {
                                    int l_ts = __popcll(((d64 >> 1) & ~d64) & 0x5555555555555555ULL);
                                    int l_tv = __popcll(d64 & 0x5555555555555555ULL);
                                    int total_ts = warp_sum(l_ts);
                                    int total_tv = warp_sum(l_tv);
                                    int total_matches = 1024 - total_ts - total_tv;
                                    fscore += total_matches * match_score
                                            - total_ts * transition_penalty
                                            - total_tv * mismatch_penalty;
                                    nIdent += total_matches;
                                } else {
                                    int l_mm = __popcll((d64 | (d64 >> 1)) & 0x5555555555555555ULL);
                                    int total_mm = warp_sum(l_mm);
                                    int total_matches = 1024 - total_mm;
                                    fscore += total_matches * match_score - total_mm * mismatch_penalty;
                                    nIdent += total_matches;
                                }
                                off += (SPosT)1024;
                                continue;
                            }

                            if (xdrop < 0) {
                                /* W4-F8: True 1,024-bp parallel backward warp stepping (MSB-first, zero reversal!) */
                                int chunk_sum, chunk_matches, local_min_pref, local_max_pref;
                                uint32_t local_max_packed;
                                gecko_score_32bp_clean_chunk</*FORWARD=*/false, HAS_TS_PEN>(
                                    d64, match_score, mismatch_penalty, transition_penalty,
                                    chunk_sum, chunk_matches, local_min_pref, local_max_pref, local_max_packed);

                                int incl_sum     = warp_inclusive_sum(chunk_sum, lane);
                                int incl_matches = warp_inclusive_sum(chunk_matches, lane);
                                int enter_score   = fscore + (incl_sum - chunk_sum);
                                int enter_matches = nIdent + (incl_matches - chunk_matches);

                                uint32_t neg_mask = __ballot_sync(0xFFFFFFFFU, enter_score + local_min_pref < 0);
                                int active_lanes = neg_mask ? (__ffs(neg_mask) - 1) : 32;

                                if (active_lanes > 0) {
                                    int cand_score = (lane < active_lanes) ? (enter_score + local_max_pref) : INT_MIN;
                                    int blk_max = warp_max(cand_score);
                                    if (blk_max > fscoreMax) {
                                        uint32_t max_mask = __ballot_sync(
                                            0xFFFFFFFFU, (lane < active_lanes) && (cand_score == blk_max));
                                        int best_lane = __ffs(max_mask) - 1;
                                        uint32_t pk = __shfl_sync(0xFFFFFFFFU, local_max_packed, best_lane);
                                        int best_s   = (int)(pk & 31U);
                                        int best_m   = (int)(pk >> 5);
                                        int best_ent = __shfl_sync(0xFFFFFFFFU, enter_matches, best_lane);
                                        fscoreMax = blk_max;
                                        xfilmax2 = xfil2 - off - (SPosT)((best_lane << 5) + best_s);
                                        maxIdent = best_ent + best_m;
                                    }
                                }

                                if (neg_mask == 0U) {
                                    fscore += __shfl_sync(0xFFFFFFFFU, incl_sum, 31);
                                    nIdent += __shfl_sync(0xFFFFFFFFU, incl_matches, 31);
                                    off += (SPosT)1024;
                                    continue;
                                }

                                /* Termination inside active_lanes (= neg_lane): runs AT MOST ONCE per backward pass */
                                fscore = __shfl_sync(0xFFFFFFFFU, enter_score, active_lanes);
                                nIdent = __shfl_sync(0xFFFFFFFFU, enter_matches, active_lanes);
                                off += (SPosT)(active_lanes << 5);
                                if (lane == 0) {
                                    PosT bx0 = (PosT)(xfil2 - off - (SPosT)31);
                                    PosT by0 = (PosT)(ycol2 - off - (SPosT)31);
                                    wx = load_32_2bit(sx_bits, bx0);
                                    wy = load_32_2bit(dy_bits, by0);
                                }
                                wx = __shfl_sync(0xFFFFFFFFU, wx, 0);
                                wy = __shfl_sync(0xFFFFFFFFU, wy, 0);
                                spx = 0U;
                                spy = 0U;
                                rem_chunk = rem_bwd - off;
                            } else {
                                /* X-drop exact mode: fall through to 32-lane warp prefix-max step (0 extra loads) */
                                wx  = __shfl_sync(0xFFFFFFFFU, l_wx, 0);
                                wy  = __shfl_sync(0xFFFFFFFFU, l_wy, 0);
                                spx = 0U;
                                spy = 0U;
                            }
                        } else {
                            /* Rare special base(s) in 1,024-bp window: broadcast lane 0 to 32-lane exact step */
                            wx  = __shfl_sync(0xFFFFFFFFU, l_wx,  0);
                            wy  = __shfl_sync(0xFFFFFFFFU, l_wy,  0);
                            spx = __shfl_sync(0xFFFFFFFFU, l_spx, 0);
                            spy = __shfl_sync(0xFFFFFFFFU, l_spy, 0);
                        }
                    } else {
                        if (lane == 0) {
                            PosT bx0 = (PosT)(xfil2 - off - (SPosT)31);
                            PosT by0 = (PosT)(ycol2 - off - (SPosT)31);
                            wx = load_32_2bit(sx_bits, bx0);
                            wy = load_32_2bit(dy_bits, by0);
                            spx = coarse_window_clean_le1024(seqX.special_bm_coarse, bx0, 32U)
                                ? 0U : load_32_1bit(seqX.special_bm, bx0);
                            spy = coarse_window_clean_le1024(
                                is_rev0 ? seqY_rc.special_bm_coarse : seqY.special_bm_coarse, by0, 32U)
                                ? 0U : load_32_1bit(is_rev0 ? seqY_rc.special_bm : seqY.special_bm, by0);
                        }
                        wx  = __shfl_sync(0xFFFFFFFFU, wx,  0);
                        wy  = __shfl_sync(0xFFFFFFFFU, wy,  0);
                        spx = __shfl_sync(0xFFFFFFFFU, spx, 0);
                        spy = __shfl_sync(0xFFFFFFFFU, spy, 0);
                    }

                    uint32_t sp_any = spx | spy;

                    /* Zero bit-reversal trick: forward-order words indexed via rlane = 31 - lane */
                    if (((sp_any >> rlane) & 1U) == 0U) {
                        uint32_t d = (uint32_t)(((wx ^ wy) >> (rlane << 1)) & 3ULL);
                        if (d == 0U) { delta = match_score; is_match = 1; }
                        else if constexpr (HAS_TS_PEN) { delta = (d == 2U) ? -transition_penalty : -mismatch_penalty; }
                        else { delta = -mismatch_penalty; }
                    } else {
                        delta = score_special_pair<PosT, HAS_TS_PEN>(
                            sx_bits, seqX.sep_pos, seqX.n_seps, seqX.iupac_pos, seqX.iupac_byte, seqX.n_iupac,
                            (PosT)(xfil2 - off - (SPosT)lane), ((spx >> rlane) & 1U) != 0U,
                            dy_bits,
                            is_rev0 ? seqY_rc.sep_pos    : seqY.sep_pos,
                            is_rev0 ? seqY_rc.n_seps     : seqY.n_seps,
                            is_rev0 ? seqY_rc.iupac_pos  : seqY.iupac_pos,
                            is_rev0 ? seqY_rc.iupac_byte : seqY.iupac_byte,
                            is_rev0 ? seqY_rc.n_iupac    : seqY.n_iupac,
                            (PosT)(ycol2 - off - (SPosT)lane), ((spy >> rlane) & 1U) != 0U,
                            match_score, mismatch_penalty, transition_penalty, n_penalty, is_sep, is_match);
                    }
                } else {
                    bool in_bounds = ((SPosT)lane < rem_chunk);
                    is_sep = !in_bounds;
                    if (in_bounds) {
                        PosT px = (PosT)(xfil2 - off - (SPosT)lane);
                        PosT py = (PosT)(ycol2 - off - (SPosT)lane);
                        PosT bx_lo = (PosT)(xfil2 - off - (rem_chunk - (SPosT)1));
                        PosT by_lo = (PosT)(ycol2 - off - (rem_chunk - (SPosT)1));
                        bool sp_x = coarse_window_clean_le1024(seqX.special_bm_coarse, bx_lo, (uint32_t)rem_chunk)
                            ? false : is_bit_set(seqX.special_bm, px);
                        bool sp_y = coarse_window_clean_le1024(
                            is_rev0 ? seqY_rc.special_bm_coarse : seqY.special_bm_coarse, by_lo, (uint32_t)rem_chunk)
                            ? false : is_bit_set(is_rev0 ? seqY_rc.special_bm : seqY.special_bm, py);
                        if (!sp_x && !sp_y) {
                            uint32_t d = base_2bit_dev(sx_bits, px) ^ base_2bit_dev(dy_bits, py);
                            if (d == 0U) {
                                delta = match_score;
                                is_match = 1;
                            } else if constexpr (HAS_TS_PEN) {
                                delta = (d == 2U) ? -transition_penalty : -mismatch_penalty;
                            } else {
                                delta = -mismatch_penalty;
                            }
                        } else {
                            delta = score_special_pair<PosT, HAS_TS_PEN>(
                                sx_bits, seqX.sep_pos, seqX.n_seps, seqX.iupac_pos, seqX.iupac_byte, seqX.n_iupac,
                                px, sp_x,
                                dy_bits,
                                is_rev0 ? seqY_rc.sep_pos    : seqY.sep_pos,
                                is_rev0 ? seqY_rc.n_seps     : seqY.n_seps,
                                is_rev0 ? seqY_rc.iupac_pos  : seqY.iupac_pos,
                                is_rev0 ? seqY_rc.iupac_byte : seqY.iupac_byte,
                                is_rev0 ? seqY_rc.n_iupac    : seqY.n_iupac,
                                py, sp_y,
                                match_score, mismatch_penalty, transition_penalty, n_penalty, is_sep, is_match);
                        }
                    }
                }

                uint32_t sep_mask = __ballot_sync(0xFFFFFFFFU, is_sep);
                int sep_lane = sep_mask ? (__ffs(sep_mask) - 1) : 32;
                if (lane >= sep_lane) { delta = 0; is_match = 0; }

                int psum = warp_inclusive_sum(delta, lane);
                int pmatch = warp_inclusive_sum(is_match, lane);
                int score_here = fscore + psum;
                int pmax = warp_inclusive_max(score_here, lane);
                int running_max = (pmax > fscoreMax) ? pmax : fscoreMax;
                bool died_here = (lane < sep_lane) && (score_here < 0 ||
                    (xdrop >= 0 && ((int64_t)running_max - (int64_t)score_here) > (int64_t)xdrop));

                uint32_t neg_mask = __ballot_sync(0xFFFFFFFFU, died_here);
                int neg_lane = neg_mask ? (__ffs(neg_mask) - 1) : 32;
                int active_end = (sep_lane <= neg_lane) ? sep_lane : (neg_lane + 1);

                int cand_score = (lane < active_end) ? score_here : INT_MIN;
                int chunk_max = warp_max(cand_score);
                if (chunk_max > fscoreMax) {
                    uint32_t max_mask = __ballot_sync(0xFFFFFFFFU, (lane < active_end) && (score_here == chunk_max));
                    int best_lane = __ffs(max_mask) - 1;
                    int best_pmatch = __shfl_sync(0xFFFFFFFFU, pmatch, best_lane);
                    fscoreMax = chunk_max;
                    xfilmax2 = xfil2 - off - (SPosT)best_lane;
                    maxIdent = nIdent + best_pmatch;
                }

                if (sep_mask || neg_mask) break;

                fscore = __shfl_sync(0xFFFFFFFFU, score_here, 31);
                nIdent += __shfl_sync(0xFFFFFFFFU, pmatch, 31);
                off += (SPosT)32;
            }
        }

        /* F12 + F13: Lane-0-only guarded FP64 divide + broadcast accepted + lossless covered_x */
        uint32_t length = (uint32_t)(xfilmax - xfilmax2 + (SPosT)1);
        if (length > min_len) {
            int accepted_i = 0;
            if (lane == 0 && fscoreMax > 0) {
                float sim = (float)((double)fscoreMax * 100.0 /
                                    (double)((uint64_t)length * (uint64_t)match_score));
                if (sim > sim_th) {
                    accepted_i = 1;
                    uint32_t slot = atomicAdd(frag_count, 1U);
                    if (slot < max_frags) {
                        uint64_t yStart = (uint64_t)((int64_t)posY + ((int64_t)xfilmax2 - (int64_t)posX));
                        out_frags[slot].xStart = (uint64_t)xfilmax2;
                        out_frags[slot].yStart = yStart;
                        out_frags[slot].length = length;
                        out_frags[slot].ident  = (uint32_t)maxIdent;
                        out_frags[slot].score  = (uint32_t)fscoreMax;
                        out_frags[slot].flags  = is_rev0 & 1U;
                    }
                }
            }
            accepted_i = __shfl_sync(0xFFFFFFFFU, accepted_i, 0);
            if (accepted_i && seed_cov_state != 0U) {
                SPosT new_cov = is_spaced ? (xfilmax - (SPosT)(wl - 1)) : xfilmax;
                SPosT new_min = (seed_cov_state == 2U) ? (SPosT)0 : ((SPosT)posX + (SPosT)wl);
                if (new_cov > covered_x) {
                    covered_x = new_cov;
                    covered_min_x = new_min;
                } else if (new_cov == covered_x && new_min < covered_min_x) {
                    covered_min_x = new_min;
                }
            } else if (!accepted_i && xdrop < 0 && seed_cov_state == 2U && (!is_spaced || spaced_prefix_nonneg) &&
                       fwd_fscoreMax > 0 && (m + 1U < seg_len)) {
                SPosT max_sp = is_spaced ? (xfilmax - (SPosT)(wl - 1)) : xfilmax;
                SPosT next_x = (SPosT)(PosT)(key_layout.min_x + (hits[seg_start + m + 1U] & (uint64_t)key_layout.x_mask));
                if (next_x <= max_sp && max_sp > (SPosT)posX) {
                    SPosT skip_x = gecko_rejected_skip_warp<PosT, SPosT, HAS_TS_PEN>(
                        seqX, seqY, seqY_rc, sx_bits, dy_bits, is_rev0,
                        posX, posY, xfilmax, fwd_fscoreMax, wl, is_spaced,
                        match_score, mismatch_penalty, transition_penalty, n_penalty, lane);
                    if (skip_x > covered_x) {
                        covered_x = skip_x;
                        covered_min_x = (SPosT)0;
                    } else if (skip_x == covered_x) {
                        covered_min_x = (SPosT)0;
                    }
                }
            }
        } else if (seed_cov_state != 0U) {
            SPosT new_cov = is_spaced ? (xfilmax - (SPosT)(wl - 1)) : xfilmax;
            SPosT new_min = (seed_cov_state == 2U) ? (SPosT)0 : ((SPosT)posX + (SPosT)wl);
            if (!is_spaced || new_cov >= new_min) {
                if (new_cov > covered_x) {
                    covered_x = new_cov;
                    covered_min_x = new_min;
                } else if (new_cov == covered_x && new_min < covered_min_x) {
                    covered_min_x = new_min;
                }
            }
        }
        m++;
    }
}

/* Fast 32-bit coordinate kernels (< 2^31 bp): __launch_bounds__(256, 4) -> 100% T4 occupancy */
static __global__ __launch_bounds__(256, 4) void extend_short_kernel(
    const uint64_t * __restrict__ hits, uint32_t n_hits, HitKeyLayout key_layout,
    GpuSeqView seqX, GpuSeqView seqY, GpuSeqView seqY_rc,
    int wl, uint32_t seed_flags, uint32_t min_len, float sim_th,
    int match_score, int mismatch_penalty, int n_penalty, int xdrop,
    uint64_t * __restrict__ long_seeds, uint32_t * __restrict__ long_count,
    GpuFrag * __restrict__ out_frags, uint32_t * __restrict__ frag_count, uint32_t max_frags
) {
    extend_short_impl<uint32_t, int32_t, false>(
        hits, n_hits, key_layout, seqX, seqY, seqY_rc,
        wl, seed_flags, min_len, sim_th, match_score, mismatch_penalty, mismatch_penalty, n_penalty, xdrop,
        long_seeds, long_count, out_frags, frag_count, max_frags);
}

static __global__ __launch_bounds__(256, 4) void extend_short_kernel_ts(
    const uint64_t * __restrict__ hits, uint32_t n_hits, HitKeyLayout key_layout,
    GpuSeqView seqX, GpuSeqView seqY, GpuSeqView seqY_rc,
    int wl, uint32_t seed_flags, uint32_t min_len, float sim_th,
    int match_score, int mismatch_penalty, int transition_penalty, int n_penalty, int xdrop,
    uint64_t * __restrict__ long_seeds, uint32_t * __restrict__ long_count,
    GpuFrag * __restrict__ out_frags, uint32_t * __restrict__ frag_count, uint32_t max_frags
) {
    extend_short_impl<uint32_t, int32_t, true>(
        hits, n_hits, key_layout, seqX, seqY, seqY_rc,
        wl, seed_flags, min_len, sim_th, match_score, mismatch_penalty, transition_penalty, n_penalty, xdrop,
        long_seeds, long_count, out_frags, frag_count, max_frags);
}

static __global__ __launch_bounds__(256, 4) void extend_long_warp_kernel(
    const uint64_t * __restrict__ hits, const uint64_t * __restrict__ long_segs, uint32_t n_long,
    HitKeyLayout key_layout, GpuSeqView seqX, GpuSeqView seqY, GpuSeqView seqY_rc,
    int wl, uint32_t seed_flags, uint32_t min_len, float sim_th,
    int match_score, int mismatch_penalty, int n_penalty, int xdrop,
    GpuFrag * __restrict__ out_frags, uint32_t * __restrict__ frag_count, uint32_t max_frags
) {
    extend_long_warp_impl<uint32_t, int32_t, false>(
        hits, long_segs, n_long, key_layout, seqX, seqY, seqY_rc,
        wl, seed_flags, min_len, sim_th, match_score, mismatch_penalty, mismatch_penalty, n_penalty, xdrop,
        out_frags, frag_count, max_frags);
}

static __global__ __launch_bounds__(256, 4) void extend_long_warp_kernel_ts(
    const uint64_t * __restrict__ hits, const uint64_t * __restrict__ long_segs, uint32_t n_long,
    HitKeyLayout key_layout, GpuSeqView seqX, GpuSeqView seqY, GpuSeqView seqY_rc,
    int wl, uint32_t seed_flags, uint32_t min_len, float sim_th,
    int match_score, int mismatch_penalty, int transition_penalty, int n_penalty, int xdrop,
    GpuFrag * __restrict__ out_frags, uint32_t * __restrict__ frag_count, uint32_t max_frags
) {
    extend_long_warp_impl<uint32_t, int32_t, true>(
        hits, long_segs, n_long, key_layout, seqX, seqY, seqY_rc,
        wl, seed_flags, min_len, sim_th, match_score, mismatch_penalty, transition_penalty, n_penalty, xdrop,
        out_frags, frag_count, max_frags);
}

/* Wide 64-bit coordinate kernels (>= 2^31 bp): __launch_bounds__(256, 2) -> 0 B stack / 0 spills */
static __global__ __launch_bounds__(256, 2) void extend_short_kernel_u64(
    const uint64_t * __restrict__ hits, uint32_t n_hits, HitKeyLayout key_layout,
    GpuSeqView seqX, GpuSeqView seqY, GpuSeqView seqY_rc,
    int wl, uint32_t seed_flags, uint32_t min_len, float sim_th,
    int match_score, int mismatch_penalty, int n_penalty, int xdrop,
    uint64_t * __restrict__ long_seeds, uint32_t * __restrict__ long_count,
    GpuFrag * __restrict__ out_frags, uint32_t * __restrict__ frag_count, uint32_t max_frags
) {
    extend_short_impl<uint64_t, int64_t, false>(
        hits, n_hits, key_layout, seqX, seqY, seqY_rc,
        wl, seed_flags, min_len, sim_th, match_score, mismatch_penalty, mismatch_penalty, n_penalty, xdrop,
        long_seeds, long_count, out_frags, frag_count, max_frags);
}

static __global__ __launch_bounds__(256, 2) void extend_short_kernel_u64_ts(
    const uint64_t * __restrict__ hits, uint32_t n_hits, HitKeyLayout key_layout,
    GpuSeqView seqX, GpuSeqView seqY, GpuSeqView seqY_rc,
    int wl, uint32_t seed_flags, uint32_t min_len, float sim_th,
    int match_score, int mismatch_penalty, int transition_penalty, int n_penalty, int xdrop,
    uint64_t * __restrict__ long_seeds, uint32_t * __restrict__ long_count,
    GpuFrag * __restrict__ out_frags, uint32_t * __restrict__ frag_count, uint32_t max_frags
) {
    extend_short_impl<uint64_t, int64_t, true>(
        hits, n_hits, key_layout, seqX, seqY, seqY_rc,
        wl, seed_flags, min_len, sim_th, match_score, mismatch_penalty, transition_penalty, n_penalty, xdrop,
        long_seeds, long_count, out_frags, frag_count, max_frags);
}

static __global__ __launch_bounds__(256, 3) void extend_long_warp_kernel_u64(
    const uint64_t * __restrict__ hits, const uint64_t * __restrict__ long_segs, uint32_t n_long,
    HitKeyLayout key_layout, GpuSeqView seqX, GpuSeqView seqY, GpuSeqView seqY_rc,
    int wl, uint32_t seed_flags, uint32_t min_len, float sim_th,
    int match_score, int mismatch_penalty, int n_penalty, int xdrop,
    GpuFrag * __restrict__ out_frags, uint32_t * __restrict__ frag_count, uint32_t max_frags
) {
    extend_long_warp_impl<uint64_t, int64_t, false>(
        hits, long_segs, n_long, key_layout, seqX, seqY, seqY_rc,
        wl, seed_flags, min_len, sim_th, match_score, mismatch_penalty, mismatch_penalty, n_penalty, xdrop,
        out_frags, frag_count, max_frags);
}

static __global__ __launch_bounds__(256, 3) void extend_long_warp_kernel_u64_ts(
    const uint64_t * __restrict__ hits, const uint64_t * __restrict__ long_segs, uint32_t n_long,
    HitKeyLayout key_layout, GpuSeqView seqX, GpuSeqView seqY, GpuSeqView seqY_rc,
    int wl, uint32_t seed_flags, uint32_t min_len, float sim_th,
    int match_score, int mismatch_penalty, int transition_penalty, int n_penalty, int xdrop,
    GpuFrag * __restrict__ out_frags, uint32_t * __restrict__ frag_count, uint32_t max_frags
) {
    extend_long_warp_impl<uint64_t, int64_t, true>(
        hits, long_segs, n_long, key_layout, seqX, seqY, seqY_rc,
        wl, seed_flags, min_len, sim_th, match_score, mismatch_penalty, transition_penalty, n_penalty, xdrop,
        out_frags, frag_count, max_frags);
}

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
    bool use_wide_coords,
    GeckoCudaProfile *prof,
    cudaStream_t stream
) {
    out_overflowed = false;
    CUDA_CHECK_VOID(cudaMemsetAsync(d_long_count, 0, sizeof(uint32_t), stream));
    CUDA_CHECK_VOID(cudaMemsetAsync(d_frag_count, 0, sizeof(uint32_t), stream));
    if (n_hits == 0U) return 0U;

    const bool has_ts = (transition_penalty != mismatch_penalty);

    {
        CudaEventScope ev(prof, prof ? &prof->extend_short_ms : nullptr, stream);
        uint32_t grid = (n_hits + 255U) / 256U;
        if (!use_wide_coords) {
            if (!has_ts) {
                extend_short_kernel<<<grid, 256, 0, stream>>>(
                    d_filtered_hits, n_hits, key_layout, seqX, seqY, seqY_rc,
                    wl, seed_flags, min_len, sim_th, match_score, mismatch_penalty, n_penalty, xdrop,
                    d_long_seeds, d_long_count, d_out_frags, d_frag_count, max_frags);
            } else {
                extend_short_kernel_ts<<<grid, 256, 0, stream>>>(
                    d_filtered_hits, n_hits, key_layout, seqX, seqY, seqY_rc,
                    wl, seed_flags, min_len, sim_th, match_score, mismatch_penalty, transition_penalty, n_penalty, xdrop,
                    d_long_seeds, d_long_count, d_out_frags, d_frag_count, max_frags);
            }
        } else {
            if (!has_ts) {
                extend_short_kernel_u64<<<grid, 256, 0, stream>>>(
                    d_filtered_hits, n_hits, key_layout, seqX, seqY, seqY_rc,
                    wl, seed_flags, min_len, sim_th, match_score, mismatch_penalty, n_penalty, xdrop,
                    d_long_seeds, d_long_count, d_out_frags, d_frag_count, max_frags);
            } else {
                extend_short_kernel_u64_ts<<<grid, 256, 0, stream>>>(
                    d_filtered_hits, n_hits, key_layout, seqX, seqY, seqY_rc,
                    wl, seed_flags, min_len, sim_th, match_score, mismatch_penalty, transition_penalty, n_penalty, xdrop,
                    d_long_seeds, d_long_count, d_out_frags, d_frag_count, max_frags);
            }
        }
        CUDA_CHECK_VOID(cudaGetLastError());
    }

    uint32_t h_nlong = 0U;
    CUDA_CHECK_VOID(cudaMemcpyAsync(&h_nlong, d_long_count, sizeof(uint32_t), cudaMemcpyDeviceToHost, stream));
    CUDA_CHECK_VOID(cudaStreamSynchronize(stream));

    /* W4-F7: Sort & coalesce consecutive same-(strand,diag) long segments up to LONG_SEG_CAP=16384
     * in-place inside d_long_seeds (0 extra VRAM) when 2 * h_nlong <= hits_cap. */
    const uint64_t *active_long_segs = d_long_seeds;
    uint32_t active_nlong = h_nlong;
    if (h_nlong > 1U && 2ULL * (uint64_t)h_nlong <= (uint64_t)hits_cap) {
        CudaEventScope ev_coal(prof, prof ? &prof->extend_long_ms : nullptr, stream);
        uint64_t *d_sorted = gpu_sort_long_segs_cub(
            d_long_seeds, d_long_seeds + h_nlong, h_nlong, n_hits,
            d_cub_temp, cub_temp_cap, stream);
        uint64_t *d_coal = (d_sorted == d_long_seeds) ? (d_long_seeds + h_nlong) : d_long_seeds;
        CUDA_CHECK_VOID(cudaMemsetAsync(d_long_count, 0, sizeof(uint32_t), stream));
        uint32_t coal_grid = (h_nlong + 255U) / 256U;
        coalesce_long_segs_kernel<<<coal_grid, 256, 0, stream>>>(
            d_filtered_hits, d_sorted, h_nlong, key_layout, d_coal, d_long_count);
        CUDA_CHECK_VOID(cudaGetLastError());
        CUDA_CHECK_VOID(cudaMemcpyAsync(&active_nlong, d_long_count, sizeof(uint32_t), cudaMemcpyDeviceToHost, stream));
        CUDA_CHECK_VOID(cudaStreamSynchronize(stream));
        active_long_segs = d_coal;
    }

    if (prof && prof->enabled) {
        prof->long_seeds += active_nlong;
    }
    if (active_nlong > 0U) {
        const uint32_t warps_per_block = 8U;
        uint32_t grid = (active_nlong + warps_per_block - 1U) / warps_per_block;
        CudaEventScope ev(prof, prof ? &prof->extend_long_ms : nullptr, stream);
        if (!use_wide_coords) {
            if (!has_ts) {
                extend_long_warp_kernel<<<grid, warps_per_block * 32U, 0, stream>>>(
                    d_filtered_hits, active_long_segs, active_nlong, key_layout, seqX, seqY, seqY_rc,
                    wl, seed_flags, min_len, sim_th, match_score, mismatch_penalty, n_penalty, xdrop,
                    d_out_frags, d_frag_count, max_frags);
            } else {
                extend_long_warp_kernel_ts<<<grid, warps_per_block * 32U, 0, stream>>>(
                    d_filtered_hits, active_long_segs, active_nlong, key_layout, seqX, seqY, seqY_rc,
                    wl, seed_flags, min_len, sim_th, match_score, mismatch_penalty, transition_penalty, n_penalty, xdrop,
                    d_out_frags, d_frag_count, max_frags);
            }
        } else {
            if (!has_ts) {
                extend_long_warp_kernel_u64<<<grid, warps_per_block * 32U, 0, stream>>>(
                    d_filtered_hits, active_long_segs, active_nlong, key_layout, seqX, seqY, seqY_rc,
                    wl, seed_flags, min_len, sim_th, match_score, mismatch_penalty, n_penalty, xdrop,
                    d_out_frags, d_frag_count, max_frags);
            } else {
                extend_long_warp_kernel_u64_ts<<<grid, warps_per_block * 32U, 0, stream>>>(
                    d_filtered_hits, active_long_segs, active_nlong, key_layout, seqX, seqY, seqY_rc,
                    wl, seed_flags, min_len, sim_th, match_score, mismatch_penalty, transition_penalty, n_penalty, xdrop,
                    d_out_frags, d_frag_count, max_frags);
            }
        }
        CUDA_CHECK_VOID(cudaGetLastError());
    }

    uint32_t h_nfrags = 0U;
    CUDA_CHECK_VOID(cudaMemcpyAsync(&h_nfrags, d_frag_count, sizeof(uint32_t), cudaMemcpyDeviceToHost, stream));
    CUDA_CHECK_VOID(cudaStreamSynchronize(stream));
    if (h_nfrags > max_frags) {
        out_overflowed = true;
        return 0U;
    }
    return h_nfrags;
}
