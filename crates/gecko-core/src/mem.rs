//! Low-level memory allocation hints (Linux transparent hugepages).
//!
//! Large random-access tables (`PackedSeq::bits`, `HashCsr` / `DirectCsr` offsets & values,
//! blocked Bloom filters, and `MinimizerIndex` buckets) routinely span 100 MiB–2 GiB on
//! mammalian chromosomes, overflowing x86_64/ARM 4 KiB STLB caches (~1,536 entries = 6 MiB).
//! Issuing `madvise(..., MADV_HUGEPAGE)` on buffers >= 32 MiB lets the Linux kernel back them
//! with 2 MiB pages (covering 3+ GiB inside the TLB), cutting random-probe page-walk stalls
//! with zero code-path changes and zero external crate dependencies.

/// Minimum slice size in bytes before advising transparent hugepages (32 MiB).
const HUGEPAGE_MIN_BYTES: usize = 32 * 1024 * 1024;

/// Advise the OS kernel to back a large read-heavy slice with transparent hugepages (Linux).
///
/// No-op on slices smaller than 32 MiB or on non-Linux platforms; kernel errors (e.g. if THP
/// is disabled by sysctl) are ignored safely.
#[inline]
pub(crate) fn advise_hugepage<T>(slice: &[T]) {
    #[cfg(target_os = "linux")]
    {
        const PAGE_SIZE: usize = 4096;
        const MADV_HUGEPAGE: i32 = 14;
        let byte_len = core::mem::size_of_val(slice);
        if byte_len < HUGEPAGE_MIN_BYTES {
            return;
        }
        let raw_start = slice.as_ptr() as usize;
        let raw_end = raw_start.saturating_add(byte_len);
        let aligned_start = (raw_start + (PAGE_SIZE - 1)) & !(PAGE_SIZE - 1);
        let aligned_end = raw_end & !(PAGE_SIZE - 1);
        if aligned_end > aligned_start && (aligned_end - aligned_start) >= 2 * 1024 * 1024 {
            unsafe extern "C" {
                fn madvise(addr: *mut core::ffi::c_void, length: usize, advice: i32) -> i32;
            }
            // Safety: `[aligned_start, aligned_end)` is page-aligned and strictly contained
            // within the live allocation `slice`. `MADV_HUGEPAGE` is purely a non-destructive
            // VM backing hint.
            unsafe {
                let _ = madvise(
                    aligned_start as *mut core::ffi::c_void,
                    aligned_end - aligned_start,
                    MADV_HUGEPAGE,
                );
            }
        }
    }
    #[cfg(not(target_os = "linux"))]
    {
        let _ = slice;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn advise_hugepage_handles_small_and_large_slices_safely() {
        let small = vec![0u64; 16];
        advise_hugepage(&small);
        let large = vec![42u64; 600_000]; // ~4.8 MiB
        advise_hugepage(&large);
        assert_eq!(large[0], 42);
        assert_eq!(large[large.len() - 1], 42);
    }
}
