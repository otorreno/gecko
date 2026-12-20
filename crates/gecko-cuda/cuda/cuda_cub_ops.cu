/*
 * cuda_cub_ops.cu
 *
 * Single translation unit owning ALL CUB Device* instantiations used by GECKO.
 * Uses narrow <cub/device/...> headers (not umbrella <cub/cub.cuh>) and has no
 * dependency on cuda_common.cuh, so:
 *   1. Each CUB RadixSort / Scan / Select algorithm compiles ONCE instead of 3-4x.
 *   2. Kernel/header edits in cuda_common.cuh or cuda_*.cu never recompile CUB.
 */

#include "cuda_cub_ops.cuh"

#include <cub/device/device_radix_sort.cuh>
#include <cub/device/device_scan.cuh>
#include <cub/device/device_select.cuh>
#include <cub/util_type.cuh>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/iterator/transform_iterator.h>

namespace {

struct CastU8ToU32Op {
    __host__ __device__ __forceinline__ uint32_t operator()(uint8_t x) const {
        return (uint32_t)x;
    }
};

struct IsNonZeroU8ToU32Op {
    __host__ __device__ __forceinline__ uint32_t operator()(uint8_t x) const {
        return (x != 0U) ? 1U : 0U;
    }
};

struct ExtractTagOp {
    int tag_shift;
    __host__ __device__ __forceinline__ uint32_t operator()(uint64_t k) const {
        return (uint32_t)(k >> tag_shift);
    }
};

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

template <typename KeyT, typename ValT>
static inline cudaError_t sort_pairs_impl(
    void *d_temp,
    size_t &temp_bytes,
    KeyT *&d_keys_cur,
    KeyT *&d_keys_alt,
    ValT *&d_vals_cur,
    ValT *&d_vals_alt,
    int n,
    int begin_bit,
    int end_bit,
    cudaStream_t stream
) {
    cub::DoubleBuffer<KeyT> db_keys(d_keys_cur, d_keys_alt);
    cub::DoubleBuffer<ValT> db_vals(d_vals_cur, d_vals_alt);
    cudaError_t err = cub::DeviceRadixSort::SortPairs(
        d_temp, temp_bytes, db_keys, db_vals, n, begin_bit, end_bit, stream);
    if (d_temp != nullptr) {
        d_keys_cur = db_keys.Current();
        d_keys_alt = db_keys.Alternate();
        d_vals_cur = db_vals.Current();
        d_vals_alt = db_vals.Alternate();
    }
    return err;
}

} /* anonymous namespace */

cudaError_t gecko_cub_sort_keys_u64(
    void *d_temp,
    size_t &temp_bytes,
    uint64_t *&d_cur,
    uint64_t *&d_alt,
    int n,
    int begin_bit,
    int end_bit,
    cudaStream_t stream
) {
    cub::DoubleBuffer<uint64_t> db(d_cur, d_alt);
    cudaError_t err = cub::DeviceRadixSort::SortKeys(
        d_temp, temp_bytes, db, n, begin_bit, end_bit, stream);
    if (d_temp != nullptr) {
        d_cur = db.Current();
        d_alt = db.Alternate();
    }
    return err;
}

cudaError_t gecko_cub_sort_pairs_u64_u32(
    void *d_temp, size_t &temp_bytes,
    uint64_t *&d_keys_cur, uint64_t *&d_keys_alt,
    uint32_t *&d_vals_cur, uint32_t *&d_vals_alt,
    int n, int begin_bit, int end_bit, cudaStream_t stream
) {
    return sort_pairs_impl(
        d_temp, temp_bytes, d_keys_cur, d_keys_alt, d_vals_cur, d_vals_alt,
        n, begin_bit, end_bit, stream);
}

cudaError_t gecko_cub_sort_pairs_u64_u64(
    void *d_temp, size_t &temp_bytes,
    uint64_t *&d_keys_cur, uint64_t *&d_keys_alt,
    uint64_t *&d_vals_cur, uint64_t *&d_vals_alt,
    int n, int begin_bit, int end_bit, cudaStream_t stream
) {
    return sort_pairs_impl(
        d_temp, temp_bytes, d_keys_cur, d_keys_alt, d_vals_cur, d_vals_alt,
        n, begin_bit, end_bit, stream);
}

cudaError_t gecko_cub_sort_pairs_u32_u32(
    void *d_temp, size_t &temp_bytes,
    uint32_t *&d_keys_cur, uint32_t *&d_keys_alt,
    uint32_t *&d_vals_cur, uint32_t *&d_vals_alt,
    int n, int begin_bit, int end_bit, cudaStream_t stream
) {
    return sort_pairs_impl(
        d_temp, temp_bytes, d_keys_cur, d_keys_alt, d_vals_cur, d_vals_alt,
        n, begin_bit, end_bit, stream);
}

cudaError_t gecko_cub_sort_pairs_u32_u64(
    void *d_temp, size_t &temp_bytes,
    uint32_t *&d_keys_cur, uint32_t *&d_keys_alt,
    uint64_t *&d_vals_cur, uint64_t *&d_vals_alt,
    int n, int begin_bit, int end_bit, cudaStream_t stream
) {
    return sort_pairs_impl(
        d_temp, temp_bytes, d_keys_cur, d_keys_alt, d_vals_cur, d_vals_alt,
        n, begin_bit, end_bit, stream);
}

cudaError_t gecko_cub_exclusive_sum_u32(
    void *d_temp, size_t &temp_bytes,
    const uint32_t *d_in, uint32_t *d_out, int n, cudaStream_t stream
) {
    return cub::DeviceScan::ExclusiveSum(d_temp, temp_bytes, d_in, d_out, n, stream);
}

cudaError_t gecko_cub_exclusive_sum_u64(
    void *d_temp, size_t &temp_bytes,
    const uint64_t *d_in, uint64_t *d_out, int n, cudaStream_t stream
) {
    return cub::DeviceScan::ExclusiveSum(d_temp, temp_bytes, d_in, d_out, n, stream);
}

cudaError_t gecko_cub_exclusive_sum_u8_to_u32(
    void *d_temp, size_t &temp_bytes,
    const uint8_t *d_in, uint32_t *d_out, int n, cudaStream_t stream
) {
    auto it = thrust::make_transform_iterator(d_in, CastU8ToU32Op{});
    return cub::DeviceScan::ExclusiveSum(d_temp, temp_bytes, it, d_out, n, stream);
}

cudaError_t gecko_cub_exclusive_sum_u8_nz_to_u32(
    void *d_temp, size_t &temp_bytes,
    const uint8_t *d_in, uint32_t *d_out, int n, cudaStream_t stream
) {
    auto it = thrust::make_transform_iterator(d_in, IsNonZeroU8ToU32Op{});
    return cub::DeviceScan::ExclusiveSum(d_temp, temp_bytes, it, d_out, n, stream);
}

cudaError_t gecko_cub_inclusive_max_by_key_u64(
    void *d_temp, size_t &temp_bytes,
    const uint64_t *d_keys, const uint64_t *d_vals_in, uint64_t *d_vals_out,
    int n, cudaStream_t stream
) {
    return cub::DeviceScan::InclusiveScanByKey(
        d_temp, temp_bytes, d_keys, d_vals_in, d_vals_out,
        GeckoMaxU64Op{}, n, GeckoEqU64Op{}, stream);
}

cudaError_t gecko_cub_select_flagged_u32(
    void *d_temp, size_t &temp_bytes,
    const uint32_t *d_in, const uint8_t *d_flags,
    uint32_t *d_out, uint32_t *d_num_out, int n, cudaStream_t stream
) {
    return cub::DeviceSelect::Flagged(d_temp, temp_bytes, d_in, d_flags, d_out, d_num_out, n, stream);
}

cudaError_t gecko_cub_select_flagged_u64(
    void *d_temp, size_t &temp_bytes,
    const uint64_t *d_in, const uint8_t *d_flags,
    uint64_t *d_out, uint32_t *d_num_out, int n, cudaStream_t stream
) {
    return cub::DeviceSelect::Flagged(d_temp, temp_bytes, d_in, d_flags, d_out, d_num_out, n, stream);
}

cudaError_t gecko_cub_select_flagged_tag_u64(
    void *d_temp, size_t &temp_bytes,
    const uint64_t *d_keys, int tag_shift, const uint8_t *d_flags,
    uint32_t *d_out, uint32_t *d_num_out, int n, cudaStream_t stream
) {
    auto it = thrust::make_transform_iterator(d_keys, ExtractTagOp{tag_shift});
    return cub::DeviceSelect::Flagged(d_temp, temp_bytes, it, d_flags, d_out, d_num_out, n, stream);
}

cudaError_t gecko_cub_select_flagged_counting_u32(
    void *d_temp, size_t &temp_bytes,
    const uint8_t *d_flags, uint32_t *d_out, uint32_t *d_num_out,
    int n, cudaStream_t stream
) {
    thrust::counting_iterator<uint32_t> count_it(0U);
    return cub::DeviceSelect::Flagged(d_temp, temp_bytes, count_it, d_flags, d_out, d_num_out, n, stream);
}
