/*
 * cuda_bridge.cu
 *
 * Clean 2-phase C-ABI bridge between Rust (gecko-cuda) and 2-bit PackedSeq CUDA kernels:
 *   1. gecko_cuda_probe()
 *   2. gecko_cuda_prepare_ref()  — zero-copy uploads PackedSeq Y, builds 2-bit Y_rc & GPU index
 *   3. gecko_cuda_query_and_extend() — zero-copy uploads PackedSeq X, runs adaptive tiled query + warp extension
 *   4. gecko_cuda_free_ref() / gecko_cuda_free_frags()
 */

#include <algorithm>
#include <cstring>
#include <utility>
#include <vector>

#include "cuda_common.cuh"

static uint8_t comp_iupac_host(uint8_t c) {
    switch (c) {
        case 'A': return 'T'; case 'C': return 'G'; case 'G': return 'C'; case 'T': return 'A'; case 'U': return 'A';
        case 'R': return 'Y'; case 'Y': return 'R'; case 'M': return 'K'; case 'K': return 'M';
        case 'S': return 'S'; case 'W': return 'W';
        case 'B': return 'V'; case 'V': return 'B'; case 'D': return 'H'; case 'H': return 'D';
        default: return c;
    }
}

static int upload_packed_seq(const GeckoPackedSeqHost *src, GpuSeqBuf &dst) {
    memset(&dst, 0, sizeof(dst));
    dst.len = src->len;
    dst.n_seps = src->n_seps;
    dst.n_iupac = src->n_iupac;

    size_t bits_words = (size_t)((src->len + 31ULL) / 32ULL) + 2;
    size_t copy_words = (src->bits_words < bits_words) ? (size_t)src->bits_words : bits_words;
    CUDA_CHECK(cudaMalloc(&dst.d_bits, bits_words * sizeof(uint64_t)));
    if (copy_words > 0 && src->bits) {
        CUDA_CHECK(cudaMemcpy(dst.d_bits, src->bits, copy_words * sizeof(uint64_t), cudaMemcpyHostToDevice));
    }
    if (bits_words > copy_words) {
        CUDA_CHECK(cudaMemset(dst.d_bits + copy_words, 0, (bits_words - copy_words) * sizeof(uint64_t)));
    }

    size_t bm_words = (size_t)((src->len + 31ULL) / 32ULL) + 2;
    size_t bm_copy = (src->bm_words < bm_words) ? (size_t)src->bm_words : bm_words;
    if (src->special_bm) {
        CUDA_CHECK(cudaMalloc(&dst.d_special_bm, bm_words * sizeof(uint32_t)));
        if (bm_copy > 0) {
            CUDA_CHECK(cudaMemcpy(dst.d_special_bm, src->special_bm, bm_copy * sizeof(uint32_t), cudaMemcpyHostToDevice));
        }
        if (bm_words > bm_copy) {
            CUDA_CHECK(cudaMemset(dst.d_special_bm + bm_copy, 0, (bm_words - bm_copy) * sizeof(uint32_t)));
        }
    }
    if (src->invalid_bm) {
        if (src->invalid_bm == src->special_bm && dst.d_special_bm) {
            dst.d_invalid_bm = dst.d_special_bm;
            dst.owns_invalid_bm = false;
        } else {
            CUDA_CHECK(cudaMalloc(&dst.d_invalid_bm, bm_words * sizeof(uint32_t)));
            if (bm_copy > 0) {
                CUDA_CHECK(cudaMemcpy(dst.d_invalid_bm, src->invalid_bm, bm_copy * sizeof(uint32_t), cudaMemcpyHostToDevice));
            }
            if (bm_words > bm_copy) {
                CUDA_CHECK(cudaMemset(dst.d_invalid_bm + bm_copy, 0, (bm_words - bm_copy) * sizeof(uint32_t)));
            }
            dst.owns_invalid_bm = true;
        }
    }

    if (src->n_seps != GECKO_SPECIALS_ONLY_SEPS && src->n_seps > 0 && src->sep_pos) {
        CUDA_CHECK(cudaMalloc(&dst.d_sep_pos, (size_t)src->n_seps * sizeof(uint32_t)));
        CUDA_CHECK(cudaMemcpy(dst.d_sep_pos, src->sep_pos, (size_t)src->n_seps * sizeof(uint32_t), cudaMemcpyHostToDevice));
    }
    if (src->n_iupac > 0 && src->iupac_pos && src->iupac_byte) {
        CUDA_CHECK(cudaMalloc(&dst.d_iupac_pos, (size_t)src->n_iupac * sizeof(uint32_t)));
        CUDA_CHECK(cudaMalloc(&dst.d_iupac_byte, (size_t)src->n_iupac * sizeof(uint8_t)));
        CUDA_CHECK(cudaMemcpy(dst.d_iupac_pos, src->iupac_pos, (size_t)src->n_iupac * sizeof(uint32_t), cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMemcpy(dst.d_iupac_byte, src->iupac_byte, (size_t)src->n_iupac * sizeof(uint8_t), cudaMemcpyHostToDevice));
    }
    return 0;
}

static void free_gpu_seq(GpuSeqBuf &s) {
    if (s.d_bits) cudaFree(s.d_bits);
    if (s.d_special_bm) cudaFree(s.d_special_bm);
    if (s.owns_invalid_bm && s.d_invalid_bm) cudaFree(s.d_invalid_bm);
    if (s.d_sep_pos) cudaFree(s.d_sep_pos);
    if (s.d_iupac_pos) cudaFree(s.d_iupac_pos);
    if (s.d_iupac_byte) cudaFree(s.d_iupac_byte);
    memset(&s, 0, sizeof(s));
}

/* Grow-only reusable GPU buffers for streaming query batches (zero per-batch cudaMalloc/cudaFree). */
struct GpuSeqScratch {
    uint64_t *d_bits;
    size_t cap_bits_words;
    uint32_t *d_special_bm;
    size_t cap_special_words;
    uint32_t *d_invalid_bm;
    size_t cap_invalid_words;
    uint32_t *d_sep_pos;
    size_t cap_seps;
    uint32_t *d_iupac_pos;
    uint8_t  *d_iupac_byte;
    size_t cap_iupac;
};

static void free_gpu_seq_scratch(GpuSeqScratch &sc) {
    if (sc.d_bits) cudaFree(sc.d_bits);
    if (sc.d_special_bm) cudaFree(sc.d_special_bm);
    if (sc.d_invalid_bm) cudaFree(sc.d_invalid_bm);
    if (sc.d_sep_pos) cudaFree(sc.d_sep_pos);
    if (sc.d_iupac_pos) cudaFree(sc.d_iupac_pos);
    if (sc.d_iupac_byte) cudaFree(sc.d_iupac_byte);
    memset(&sc, 0, sizeof(sc));
}

static int upload_packed_seq_reusable(
    const GeckoPackedSeqHost *src,
    GpuSeqScratch &sc,
    GpuSeqView &out_view
) {
    memset(&out_view, 0, sizeof(out_view));
    out_view.len = src->len;
    out_view.n_seps = src->n_seps;
    out_view.n_iupac = src->n_iupac;

    size_t bits_words = (size_t)((src->len + 31ULL) / 32ULL) + 2;
    size_t copy_words = (src->bits_words < bits_words) ? (size_t)src->bits_words : bits_words;
    if (bits_words > sc.cap_bits_words) {
        if (sc.d_bits) {
            cudaFree(sc.d_bits);
            sc.d_bits = nullptr;
            sc.cap_bits_words = 0;
        }
        CUDA_CHECK(cudaMalloc(&sc.d_bits, bits_words * sizeof(uint64_t)));
        sc.cap_bits_words = bits_words;
    }
    if (copy_words > 0 && src->bits) {
        CUDA_CHECK(cudaMemcpy(sc.d_bits, src->bits, copy_words * sizeof(uint64_t), cudaMemcpyHostToDevice));
    }
    if (bits_words > copy_words) {
        CUDA_CHECK(cudaMemset(sc.d_bits + copy_words, 0, (bits_words - copy_words) * sizeof(uint64_t)));
    }
    out_view.bits = sc.d_bits;

    size_t bm_words = (size_t)((src->len + 31ULL) / 32ULL) + 2;
    size_t bm_copy = (src->bm_words < bm_words) ? (size_t)src->bm_words : bm_words;
    if (src->special_bm) {
        if (bm_words > sc.cap_special_words) {
            if (sc.d_special_bm) {
                cudaFree(sc.d_special_bm);
                sc.d_special_bm = nullptr;
                sc.cap_special_words = 0;
            }
            CUDA_CHECK(cudaMalloc(&sc.d_special_bm, bm_words * sizeof(uint32_t)));
            sc.cap_special_words = bm_words;
        }
        if (bm_copy > 0) {
            CUDA_CHECK(cudaMemcpy(sc.d_special_bm, src->special_bm, bm_copy * sizeof(uint32_t), cudaMemcpyHostToDevice));
        }
        if (bm_words > bm_copy) {
            CUDA_CHECK(cudaMemset(sc.d_special_bm + bm_copy, 0, (bm_words - bm_copy) * sizeof(uint32_t)));
        }
        out_view.special_bm = sc.d_special_bm;
    }

    if (src->invalid_bm) {
        if (src->invalid_bm == src->special_bm && out_view.special_bm) {
            out_view.invalid_bm = out_view.special_bm;
        } else {
            if (bm_words > sc.cap_invalid_words) {
                if (sc.d_invalid_bm) {
                    cudaFree(sc.d_invalid_bm);
                    sc.d_invalid_bm = nullptr;
                    sc.cap_invalid_words = 0;
                }
                CUDA_CHECK(cudaMalloc(&sc.d_invalid_bm, bm_words * sizeof(uint32_t)));
                sc.cap_invalid_words = bm_words;
            }
            if (bm_copy > 0) {
                CUDA_CHECK(cudaMemcpy(sc.d_invalid_bm, src->invalid_bm, bm_copy * sizeof(uint32_t), cudaMemcpyHostToDevice));
            }
            if (bm_words > bm_copy) {
                CUDA_CHECK(cudaMemset(sc.d_invalid_bm + bm_copy, 0, (bm_words - bm_copy) * sizeof(uint32_t)));
            }
            out_view.invalid_bm = sc.d_invalid_bm;
        }
    }

    if (src->n_seps != GECKO_SPECIALS_ONLY_SEPS && src->n_seps > 0 && src->sep_pos) {
        size_t need_seps = (size_t)src->n_seps;
        if (need_seps > sc.cap_seps) {
            if (sc.d_sep_pos) {
                cudaFree(sc.d_sep_pos);
                sc.d_sep_pos = nullptr;
                sc.cap_seps = 0;
            }
            CUDA_CHECK(cudaMalloc(&sc.d_sep_pos, need_seps * sizeof(uint32_t)));
            sc.cap_seps = need_seps;
        }
        CUDA_CHECK(cudaMemcpy(sc.d_sep_pos, src->sep_pos, need_seps * sizeof(uint32_t), cudaMemcpyHostToDevice));
        out_view.sep_pos = sc.d_sep_pos;
    }

    if (src->n_iupac > 0 && src->iupac_pos && src->iupac_byte) {
        size_t need_iupac = (size_t)src->n_iupac;
        if (need_iupac > sc.cap_iupac) {
            if (sc.d_iupac_pos) {
                cudaFree(sc.d_iupac_pos);
                sc.d_iupac_pos = nullptr;
            }
            if (sc.d_iupac_byte) {
                cudaFree(sc.d_iupac_byte);
                sc.d_iupac_byte = nullptr;
            }
            sc.cap_iupac = 0;
            CUDA_CHECK(cudaMalloc(&sc.d_iupac_pos, need_iupac * sizeof(uint32_t)));
            CUDA_CHECK(cudaMalloc(&sc.d_iupac_byte, need_iupac * sizeof(uint8_t)));
            sc.cap_iupac = need_iupac;
        }
        CUDA_CHECK(cudaMemcpy(sc.d_iupac_pos, src->iupac_pos, need_iupac * sizeof(uint32_t), cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMemcpy(sc.d_iupac_byte, src->iupac_byte, need_iupac * sizeof(uint8_t), cudaMemcpyHostToDevice));
        out_view.iupac_pos = sc.d_iupac_pos;
        out_view.iupac_byte = sc.d_iupac_byte;
    }
    return 0;
}

struct GeckoCudaRefHandle {
    GpuSeqBuf seqY;
    GpuSeqBuf seqY_rc;
    int wl;
    bool soft_mask;
    bool compare_reverse;
    GpuRefIndex idx;

    /* Persistent per-session tile scratch & reusable seqX buffers (allocated once). */
    GpuSeqScratch seqX_scratch;
    uint64_t *d_hits;
    uint64_t *d_hits_sorted;
    uint64_t *d_long_seeds;
    uint8_t  *d_hit_flags;
    GpuFrag  *d_out_frags;
    uint32_t *d_hit_count;
    uint32_t *d_filt_count;
    uint32_t *d_long_count;
    uint32_t *d_frag_count;
};

static void free_tile_scratch(GeckoCudaRefHandle *h) {
    if (h->d_hits) { cudaFree(h->d_hits); h->d_hits = nullptr; }
    if (h->d_hits_sorted) { cudaFree(h->d_hits_sorted); h->d_hits_sorted = nullptr; }
    if (h->d_long_seeds) { cudaFree(h->d_long_seeds); h->d_long_seeds = nullptr; }
    if (h->d_hit_flags) { cudaFree(h->d_hit_flags); h->d_hit_flags = nullptr; }
    if (h->d_out_frags) { cudaFree(h->d_out_frags); h->d_out_frags = nullptr; }
    if (h->d_hit_count) { cudaFree(h->d_hit_count); h->d_hit_count = nullptr; }
    if (h->d_filt_count) { cudaFree(h->d_filt_count); h->d_filt_count = nullptr; }
    if (h->d_long_count) { cudaFree(h->d_long_count); h->d_long_count = nullptr; }
    if (h->d_frag_count) { cudaFree(h->d_frag_count); h->d_frag_count = nullptr; }
}

static int alloc_tile_scratch(GeckoCudaRefHandle *h) {
    CUDA_CHECK(cudaMalloc(&h->d_hits, GECKO_MAX_TILE_HITS * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&h->d_hits_sorted, GECKO_MAX_TILE_HITS * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&h->d_long_seeds, GECKO_MAX_TILE_HITS * sizeof(uint64_t)));
    CUDA_CHECK(cudaMalloc(&h->d_hit_flags, GECKO_MAX_TILE_HITS * sizeof(uint8_t)));
    CUDA_CHECK(cudaMalloc(&h->d_out_frags, GECKO_MAX_TILE_FRAGS * sizeof(GpuFrag)));
    CUDA_CHECK(cudaMalloc(&h->d_hit_count, sizeof(uint32_t)));
    CUDA_CHECK(cudaMalloc(&h->d_filt_count, sizeof(uint32_t)));
    CUDA_CHECK(cudaMalloc(&h->d_long_count, sizeof(uint32_t)));
    CUDA_CHECK(cudaMalloc(&h->d_frag_count, sizeof(uint32_t)));
    return 0;
}

struct GeckoCudaResult {
    GpuFrag *frags;
    uint64_t n_frags;
    uint64_t leftmax_hits;
    uint64_t extended_hits;
    uint32_t index_kept;
    uint32_t index_valid;
    int32_t bucket_bits;
};

extern "C" int gecko_cuda_probe(
    char *name_buf,
    size_t name_cap,
    int *sm_major,
    int *sm_minor,
    uint64_t *vram_bytes
) {
    int dev_count = 0;
    if (cudaGetDeviceCount(&dev_count) != cudaSuccess || dev_count == 0) {
        return -1;
    }
    cudaDeviceProp prop;
    if (cudaGetDeviceProperties(&prop, 0) != cudaSuccess) {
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

extern "C" GeckoCudaRefHandle *gecko_cuda_prepare_ref(
    const GeckoPackedSeqHost *ref_seq,
    int wl,
    uint32_t freq_limit,
    int soft_mask,
    int compare_reverse
) {
    if (!ref_seq) return nullptr;
    int dev_count = 0;
    if (cudaGetDeviceCount(&dev_count) != cudaSuccess || dev_count == 0) {
        return nullptr;
    }

    auto *h = new GeckoCudaRefHandle{};
    h->wl = wl;
    h->soft_mask = (soft_mask != 0);
    h->compare_reverse = (compare_reverse != 0);

    if (upload_packed_seq(ref_seq, h->seqY) != 0) {
        free_gpu_seq(h->seqY);
        delete h;
        return nullptr;
    }

    if (h->compare_reverse) {
        h->seqY_rc.len = ref_seq->len;
        h->seqY_rc.n_seps = ref_seq->n_seps;
        h->seqY_rc.n_iupac = ref_seq->n_iupac;

        size_t bits_words = (size_t)((ref_seq->len + 31ULL) / 32ULL) + 2;
        CUDA_CHECK_VOID(cudaMalloc(&h->seqY_rc.d_bits, bits_words * sizeof(uint64_t)));
        CUDA_CHECK_VOID(cudaMemset(h->seqY_rc.d_bits + (bits_words - 2), 0, 2 * sizeof(uint64_t)));

        if (h->seqY.d_special_bm) {
            size_t bm_words = (size_t)((ref_seq->len + 31ULL) / 32ULL) + 2;
            CUDA_CHECK_VOID(cudaMalloc(&h->seqY_rc.d_special_bm, bm_words * sizeof(uint32_t)));
            CUDA_CHECK_VOID(cudaMemset(h->seqY_rc.d_special_bm + (bm_words - 2), 0, 2 * sizeof(uint32_t)));
        }

        gpu_build_revcomp_2bit(
            h->seqY.d_bits,
            h->seqY_rc.d_bits,
            h->seqY.d_special_bm,
            h->seqY_rc.d_special_bm,
            ref_seq->len);

        if (ref_seq->n_seps != GECKO_SPECIALS_ONLY_SEPS && ref_seq->n_seps > 0 && ref_seq->sep_pos) {
            std::vector<uint32_t> rev_seps(ref_seq->n_seps);
            for (uint32_t k = 0; k < ref_seq->n_seps; k++) {
                rev_seps[k] = (uint32_t)(ref_seq->len - 1ULL - ref_seq->sep_pos[ref_seq->n_seps - 1U - k]);
            }
            CUDA_CHECK_VOID(cudaMalloc(&h->seqY_rc.d_sep_pos, (size_t)ref_seq->n_seps * sizeof(uint32_t)));
            CUDA_CHECK_VOID(cudaMemcpy(h->seqY_rc.d_sep_pos, rev_seps.data(), (size_t)ref_seq->n_seps * sizeof(uint32_t), cudaMemcpyHostToDevice));
        }
        if (ref_seq->n_iupac > 0 && ref_seq->iupac_pos && ref_seq->iupac_byte) {
            std::vector<uint32_t> rev_pos(ref_seq->n_iupac);
            std::vector<uint8_t> rev_byte(ref_seq->n_iupac);
            for (uint32_t k = 0; k < ref_seq->n_iupac; k++) {
                uint32_t src_i = ref_seq->n_iupac - 1U - k;
                rev_pos[k] = (uint32_t)(ref_seq->len - 1ULL - ref_seq->iupac_pos[src_i]);
                rev_byte[k] = comp_iupac_host(ref_seq->iupac_byte[src_i]);
            }
            CUDA_CHECK_VOID(cudaMalloc(&h->seqY_rc.d_iupac_pos, (size_t)ref_seq->n_iupac * sizeof(uint32_t)));
            CUDA_CHECK_VOID(cudaMalloc(&h->seqY_rc.d_iupac_byte, (size_t)ref_seq->n_iupac * sizeof(uint8_t)));
            CUDA_CHECK_VOID(cudaMemcpy(h->seqY_rc.d_iupac_pos, rev_pos.data(), (size_t)ref_seq->n_iupac * sizeof(uint32_t), cudaMemcpyHostToDevice));
            CUDA_CHECK_VOID(cudaMemcpy(h->seqY_rc.d_iupac_byte, rev_byte.data(), (size_t)ref_seq->n_iupac * sizeof(uint8_t), cudaMemcpyHostToDevice));
        }
    }

    h->idx = gpu_build_ref_index(h->seqY.view(), wl, freq_limit);
    if (alloc_tile_scratch(h) != 0) {
        free_tile_scratch(h);
        gpu_free_ref_index(h->idx);
        free_gpu_seq(h->seqY);
        free_gpu_seq(h->seqY_rc);
        delete h;
        return nullptr;
    }
    return h;
}

extern "C" int gecko_cuda_query_and_extend(
    GeckoCudaRefHandle *h,
    const GeckoPackedSeqHost *query_seq,
    uint32_t min_len,
    float sim_th,
    int match_score,
    int mismatch_penalty,
    int n_penalty,
    GeckoCudaResult *out
) {
    if (!h || !query_seq || !out) return -1;
    memset(out, 0, sizeof(*out));
    out->index_kept = h->idx.n_kept;
    out->index_valid = h->idx.n_valid;
    out->bucket_bits = h->idx.bucket_bits;

    GpuSeqView viewX{};
    if (upload_packed_seq_reusable(query_seq, h->seqX_scratch, viewX) != 0) {
        return -1;
    }

    GpuSeqView viewY = h->seqY.view();
    GpuSeqView viewY_rc = h->compare_reverse ? h->seqY_rc.view() : viewY;

    std::vector<GpuFrag> all_frags;
    std::vector<GpuFrag> tile_frags;

    /* Choose an initial tile size tuned to k-mer density, and adaptively halve
     * any tile that overflows GECKO_MAX_TILE_HITS or GECKO_MAX_TILE_FRAGS so
     * zero hits and zero fragments are ever dropped. */
    uint64_t init_tile_bp = GECKO_QUERY_TILE_BP;
    if (h->wl <= 14) {
        init_tile_bp = 1ULL * 1024ULL * 1024ULL;
    } else if (h->wl <= 19) {
        init_tile_bp = 4ULL * 1024ULL * 1024ULL;
    }
    if (!h->soft_mask && init_tile_bp > 1ULL * 1024ULL * 1024ULL) {
        init_tile_bp >>= 1;
    }

    uint64_t lenX = query_seq->len;
    std::vector<std::pair<uint64_t, uint64_t>> tile_stack;
    for (uint64_t ts = 0; ts < lenX; ts += init_tile_bp) {
        uint64_t te = std::min<uint64_t>(ts + init_tile_bp, lenX);
        tile_stack.push_back({ts, te});
    }
    std::reverse(tile_stack.begin(), tile_stack.end());

    while (!tile_stack.empty()) {
        uint64_t tile_start = tile_stack.back().first;
        uint64_t tile_end = tile_stack.back().second;
        tile_stack.pop_back();

        uint32_t raw_leftmax = 0;
        bool hit_overflow = false;
        uint32_t n_filt = gpu_query_tile_left_maximal(
            viewX, viewY, h->idx,
            h->wl, h->compare_reverse,
            tile_start, tile_end,
            h->d_hits, h->d_hits_sorted, h->d_hit_flags, h->d_hit_count, h->d_filt_count,
            (uint32_t)GECKO_MAX_TILE_HITS, raw_leftmax, hit_overflow);
        if (hit_overflow && (tile_end - tile_start) > 1) {
            uint64_t mid = tile_start + (tile_end - tile_start) / 2;
            tile_stack.push_back({mid, tile_end});
            tile_stack.push_back({tile_start, mid});
            continue;
        }
        if (n_filt == 0) {
            out->leftmax_hits += raw_leftmax;
            continue;
        }

        bool frag_overflow = false;
        uint32_t n_frags = gpu_extend_tile_two_tier(
            h->d_hits, n_filt, viewX, viewY, viewY_rc,
            h->wl, min_len, sim_th, match_score, mismatch_penalty, n_penalty,
            h->d_long_seeds, h->d_long_count, h->d_out_frags, h->d_frag_count,
            (uint32_t)GECKO_MAX_TILE_FRAGS, frag_overflow);
        if (frag_overflow && (tile_end - tile_start) > 1) {
            uint64_t mid = tile_start + (tile_end - tile_start) / 2;
            tile_stack.push_back({mid, tile_end});
            tile_stack.push_back({tile_start, mid});
            continue;
        }

        out->leftmax_hits += raw_leftmax;
        out->extended_hits += n_filt;

        if (n_frags > 0) {
            tile_frags.resize(n_frags);
            CUDA_CHECK(cudaMemcpy(tile_frags.data(), h->d_out_frags, (size_t)n_frags * sizeof(GpuFrag), cudaMemcpyDeviceToHost));
            all_frags.insert(all_frags.end(), tile_frags.begin(), tile_frags.end());
        }
    }
    CUDA_CHECK(cudaDeviceSynchronize());

    if (!all_frags.empty()) {
        out->frags = (GpuFrag *)malloc(all_frags.size() * sizeof(GpuFrag));
        if (!out->frags) return -2;
        memcpy(out->frags, all_frags.data(), all_frags.size() * sizeof(GpuFrag));
        out->n_frags = all_frags.size();
    }
    return 0;
}

extern "C" void gecko_cuda_free_ref(GeckoCudaRefHandle *h) {
    if (!h) return;
    free_tile_scratch(h);
    free_gpu_seq_scratch(h->seqX_scratch);
    gpu_free_ref_index(h->idx);
    free_gpu_seq(h->seqY);
    free_gpu_seq(h->seqY_rc);
    delete h;
}

extern "C" void gecko_cuda_free_frags(GpuFrag *frags) {
    free(frags);
}
