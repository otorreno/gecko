/*
 * cuda_cub_ops.cuh
 *
 * Thin C++ declarations for all CUB Device* primitives used across the GECKO
 * CUDA backend, compiled ONCE inside cuda_cub_ops.cu so cuda_index.cu,
 * cuda_minimizer.cu, cuda_query.cu, and cuda_bridge.cu never duplicate
 * heavy CUB/CCCL template instantiations.
 */

#ifndef GECKO_RUST_CUDA_CUB_OPS_CUH
#define GECKO_RUST_CUDA_CUB_OPS_CUH

#include <cstddef>
#include <cstdint>
#include <cuda_runtime.h>

/* ---- DeviceRadixSort::SortKeys (DoubleBuffer) ---- */

cudaError_t gecko_cub_sort_keys_u64(
    void *d_temp,
    size_t &temp_bytes,
    uint64_t *&d_cur,
    uint64_t *&d_alt,
    int n,
    int begin_bit,
    int end_bit,
    cudaStream_t stream
);

/* ---- DeviceRadixSort::SortPairs (DoubleBuffer) ---- */

cudaError_t gecko_cub_sort_pairs_u64_u32(
    void *d_temp,
    size_t &temp_bytes,
    uint64_t *&d_keys_cur,
    uint64_t *&d_keys_alt,
    uint32_t *&d_vals_cur,
    uint32_t *&d_vals_alt,
    int n,
    int begin_bit,
    int end_bit,
    cudaStream_t stream
);

cudaError_t gecko_cub_sort_pairs_u64_u64(
    void *d_temp,
    size_t &temp_bytes,
    uint64_t *&d_keys_cur,
    uint64_t *&d_keys_alt,
    uint64_t *&d_vals_cur,
    uint64_t *&d_vals_alt,
    int n,
    int begin_bit,
    int end_bit,
    cudaStream_t stream
);

cudaError_t gecko_cub_sort_pairs_u32_u32(
    void *d_temp,
    size_t &temp_bytes,
    uint32_t *&d_keys_cur,
    uint32_t *&d_keys_alt,
    uint32_t *&d_vals_cur,
    uint32_t *&d_vals_alt,
    int n,
    int begin_bit,
    int end_bit,
    cudaStream_t stream
);

cudaError_t gecko_cub_sort_pairs_u32_u64(
    void *d_temp,
    size_t &temp_bytes,
    uint32_t *&d_keys_cur,
    uint32_t *&d_keys_alt,
    uint64_t *&d_vals_cur,
    uint64_t *&d_vals_alt,
    int n,
    int begin_bit,
    int end_bit,
    cudaStream_t stream
);

static inline cudaError_t gecko_cub_sort_pairs(
    void *d_temp, size_t &temp_bytes,
    uint64_t *&d_kc, uint64_t *&d_ka, uint32_t *&d_vc, uint32_t *&d_va,
    int n, int begin_bit, int end_bit, cudaStream_t stream
) {
    return gecko_cub_sort_pairs_u64_u32(
        d_temp, temp_bytes, d_kc, d_ka, d_vc, d_va, n, begin_bit, end_bit, stream);
}

static inline cudaError_t gecko_cub_sort_pairs(
    void *d_temp, size_t &temp_bytes,
    uint64_t *&d_kc, uint64_t *&d_ka, uint64_t *&d_vc, uint64_t *&d_va,
    int n, int begin_bit, int end_bit, cudaStream_t stream
) {
    return gecko_cub_sort_pairs_u64_u64(
        d_temp, temp_bytes, d_kc, d_ka, d_vc, d_va, n, begin_bit, end_bit, stream);
}

static inline cudaError_t gecko_cub_sort_pairs(
    void *d_temp, size_t &temp_bytes,
    uint32_t *&d_kc, uint32_t *&d_ka, uint32_t *&d_vc, uint32_t *&d_va,
    int n, int begin_bit, int end_bit, cudaStream_t stream
) {
    return gecko_cub_sort_pairs_u32_u32(
        d_temp, temp_bytes, d_kc, d_ka, d_vc, d_va, n, begin_bit, end_bit, stream);
}

static inline cudaError_t gecko_cub_sort_pairs(
    void *d_temp, size_t &temp_bytes,
    uint32_t *&d_kc, uint32_t *&d_ka, uint64_t *&d_vc, uint64_t *&d_va,
    int n, int begin_bit, int end_bit, cudaStream_t stream
) {
    return gecko_cub_sort_pairs_u32_u64(
        d_temp, temp_bytes, d_kc, d_ka, d_vc, d_va, n, begin_bit, end_bit, stream);
}

/* ---- DeviceScan::ExclusiveSum ---- */

cudaError_t gecko_cub_exclusive_sum_u32(
    void *d_temp,
    size_t &temp_bytes,
    const uint32_t *d_in,
    uint32_t *d_out,
    int n,
    cudaStream_t stream
);

cudaError_t gecko_cub_exclusive_sum_u64(
    void *d_temp,
    size_t &temp_bytes,
    const uint64_t *d_in,
    uint64_t *d_out,
    int n,
    cudaStream_t stream
);

cudaError_t gecko_cub_exclusive_sum_u8_to_u32(
    void *d_temp,
    size_t &temp_bytes,
    const uint8_t *d_in,
    uint32_t *d_out,
    int n,
    cudaStream_t stream
);

cudaError_t gecko_cub_exclusive_sum_u8_nz_to_u32(
    void *d_temp,
    size_t &temp_bytes,
    const uint8_t *d_in,
    uint32_t *d_out,
    int n,
    cudaStream_t stream
);

/* ---- DeviceScan::InclusiveScanByKey (max u64 by eq u64) ---- */

cudaError_t gecko_cub_inclusive_max_by_key_u64(
    void *d_temp,
    size_t &temp_bytes,
    const uint64_t *d_keys,
    const uint64_t *d_vals_in,
    uint64_t *d_vals_out,
    int n,
    cudaStream_t stream
);

/* ---- DeviceSelect::Flagged ---- */

cudaError_t gecko_cub_select_flagged_u32(
    void *d_temp,
    size_t &temp_bytes,
    const uint32_t *d_in,
    const uint8_t *d_flags,
    uint32_t *d_out,
    uint32_t *d_num_out,
    int n,
    cudaStream_t stream
);

cudaError_t gecko_cub_select_flagged_u64(
    void *d_temp,
    size_t &temp_bytes,
    const uint64_t *d_in,
    const uint8_t *d_flags,
    uint64_t *d_out,
    uint32_t *d_num_out,
    int n,
    cudaStream_t stream
);

static inline cudaError_t gecko_cub_select_flagged(
    void *d_temp, size_t &temp_bytes,
    const uint32_t *d_in, const uint8_t *d_flags,
    uint32_t *d_out, uint32_t *d_num_out, int n, cudaStream_t stream
) {
    return gecko_cub_select_flagged_u32(
        d_temp, temp_bytes, d_in, d_flags, d_out, d_num_out, n, stream);
}

static inline cudaError_t gecko_cub_select_flagged(
    void *d_temp, size_t &temp_bytes,
    const uint64_t *d_in, const uint8_t *d_flags,
    uint64_t *d_out, uint32_t *d_num_out, int n, cudaStream_t stream
) {
    return gecko_cub_select_flagged_u64(
        d_temp, temp_bytes, d_in, d_flags, d_out, d_num_out, n, stream);
}

cudaError_t gecko_cub_select_flagged_tag_u64(
    void *d_temp,
    size_t &temp_bytes,
    const uint64_t *d_keys,
    int tag_shift,
    const uint8_t *d_flags,
    uint32_t *d_out,
    uint32_t *d_num_out,
    int n,
    cudaStream_t stream
);

cudaError_t gecko_cub_select_flagged_counting_u32(
    void *d_temp,
    size_t &temp_bytes,
    const uint8_t *d_flags,
    uint32_t *d_out,
    uint32_t *d_num_out,
    int n,
    cudaStream_t stream
);

#endif /* GECKO_RUST_CUDA_CUB_OPS_CUH */
