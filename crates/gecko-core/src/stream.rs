use std::cmp::Reverse;
use std::mem::MaybeUninit;
use std::time::Instant;

use rayon::prelude::*;

use crate::error::{GeckoError, Result};
use crate::extend::{
    BYTE_STEP_LUT_FWD, BYTE_STEP_LUT_REV, CoverageMatrix, ExtendOptions, Scoring, SkipScratch,
    WeightedByteStep, WeightedByteStepLut, exact_rejected_skip_checked_spaced,
    extend_single_hit_with_seed_portable, has_avx2, has_bmi2, has_popcnt, pack_even_bits_swar,
    seed_init_stats_from_diff,
};
#[cfg(target_arch = "x86_64")]
use crate::extend::{extend_single_hit_with_seed_avx2_bmi2, extend_single_hit_with_seed_avx2_swar};
use crate::formats::frags::Fragment;
use crate::hits::Hit;
use crate::pipeline::{CompareConfig, CompareResult, CompareStats, profile_enabled};
use crate::ref_index::{
    BlockedBloom, PosStrandVec, RefIndex, RefIndexKind, fmix64, prefetch_t0, prefetch_t1,
    prefetch_t2, probe_bucket_binary_u32, probe_sorted_tags_scalar,
};
use crate::seq::{Genome, PackedSeq};
#[cfg(target_arch = "x86_64")]
use crate::spaced::compact_spaced_key_bmi2;
use crate::spaced::SpacedPextPlan;

const QUERY_CHUNK_BYTES: usize = 1 << 20; // ~1 Mb dynamic Rayon chunks
const BATCH_SIZE: usize = 64;
const MISS_BUF_CAP: usize = 32; // 32 * 16 B = 512 B L1d ring; rolling prefetch_t0 at +8 keeps LFBs full
const MISS_PREFETCH_DIST: usize = 8; // 8 * ~1.5 lines = ~12 LFBs (exact Xeon/Skylake LFB sweet spot)
const CAND_BUF_CAP: usize = 16; // 16 * 16 B = 256 B L1d ring; matches Haswell/Skylake LFB depth
const MIN_NOISE_SKIP_BP: u32 = 8; // Avoid thrashing 2 MiB diag caches on tiny 1-7 bp random noise peaks

const DIAG_CACHE_BITS: u32 = 16;
const DIAG_CACHE_LEN: usize = 1 << DIAG_CACHE_BITS; // 65,536 pairs (1.0 MiB @ 16 B, 2.0 MiB @ 32 B)
const TRANS_DIAG_CACHE_BITS: u32 = 15;
const TRANS_DIAG_CACHE_LEN: usize = 1 << TRANS_DIAG_CACHE_BITS; // 32,768 2-tier pairs (1.0 MiB @ 32 B)
const TWO_HIT_BITS: u32 = 16;
const TWO_HIT_LEN: usize = 1 << TWO_HIT_BITS; // 65,536 slots (512 KiB @ 8 B, 1.0 MiB @ 16 B)
const FIB_MULT: u64 = 0x9E37_79B9_7F4A_7C15;

/// Upper sequence length bound for compact 16-byte `DiagPair32` (128+ headroom from `i32::MIN/MAX`).
pub(crate) const COMPACT_DIAG_MAX_LEN: usize = (i32::MAX as usize) - 128;

const ACTIVE_RING_LEN: usize = 8;
const STRAND_BIT_MASK: u64 = 1u64 << 63;
const TRANS_FLIP_NONE: u8 = 63; // Odd sentinel: never collides with valid even `rc_shift - bit2 in 0..=62`
const TRANS_POS_Y_MASK: u64 = (1u64 << 56) - 1;
const TRANS_FLIP_SHIFT_POS: u32 = 56;

// ---------------------------------------------------------------------------
// Interleaved 16-byte (`DiagPair32`) and 32-byte (`DiagPair64`) 2-tier diagonal cache
// + 8/16-byte `--two-hit` anchor table (W3-F4)
// ---------------------------------------------------------------------------

pub(crate) trait TwoHitSlotOps: Copy + Send {
    const EMPTY: Self;
    /// BLAST/LASTZ non-overlapping two-hit check on `diag`:
    /// - If `diag` has no prior anchor, records `pos_x` and returns `false`.
    /// - If `pos_x - last_x < wl` (overlapping seed), keeps `last_x` unchanged and returns `false`.
    /// - If `wl <= pos_x - last_x <= wl + window`, updates anchor to `pos_x` and returns `true`.
    /// - Otherwise (`pos_x - last_x > wl + window`), updates anchor to `pos_x` and returns `false`.
    fn two_hit_check(&mut self, diag: i64, pos_x: u64, wl: u64, window: u64) -> bool;
}

#[derive(Clone, Copy)]
#[repr(C, align(8))]
pub(crate) struct DiagSlot32 {
    diag: i32,
    max_x: u32,
}
const _: () = assert!(std::mem::size_of::<DiagSlot32>() == 8);

impl TwoHitSlotOps for DiagSlot32 {
    const EMPTY: Self = Self {
        diag: i32::MIN,
        max_x: 0,
    };

    #[inline(always)]
    fn two_hit_check(&mut self, diag: i64, pos_x: u64, wl: u64, window: u64) -> bool {
        let d = diag as i32;
        let px = pos_x as u32;
        if self.diag == d {
            let last_x = self.max_x as u64;
            if pos_x <= last_x {
                return false;
            }
            let dist = pos_x - last_x;
            if dist < wl {
                return false;
            }
            self.max_x = px;
            dist - wl <= window
        } else {
            *self = Self { diag: d, max_x: px };
            false
        }
    }
}

#[derive(Clone, Copy)]
#[repr(C, align(16))]
pub(crate) struct DiagSlot64 {
    diag: i64,
    max_x: u64,
}
const _: () = assert!(std::mem::size_of::<DiagSlot64>() == 16);

impl TwoHitSlotOps for DiagSlot64 {
    const EMPTY: Self = Self {
        diag: i64::MIN,
        max_x: 0,
    };

    #[inline(always)]
    fn two_hit_check(&mut self, diag: i64, pos_x: u64, wl: u64, window: u64) -> bool {
        if self.diag == diag {
            if pos_x <= self.max_x {
                return false;
            }
            let dist = pos_x - self.max_x;
            if dist < wl {
                return false;
            }
            self.max_x = pos_x;
            dist - wl <= window
        } else {
            *self = Self { diag, max_x: pos_x };
            false
        }
    }
}

pub(crate) trait TransDiagPairOps: Copy + Send {
    const EMPTY: Self;
    fn covers(self, diag: i64, pos_x: u64) -> bool;
    fn update_hsp(&mut self, diag: i64, min_x: u64, max_x: u64);
    fn update_noise(&mut self, diag: i64, min_x: u64, max_x: u64);
}

#[derive(Clone, Copy)]
#[repr(C, align(32))]
pub(crate) struct TransDiagPair32 {
    hsp_diag: i32,
    hsp_min_x: u32,
    hsp_max_x: u32,
    noise_diag: i32,
    noise_min_x: u32,
    noise_max_x: u32,
    _pad: [u32; 2],
}
const _: () = assert!(std::mem::size_of::<TransDiagPair32>() == 32);

impl TransDiagPairOps for TransDiagPair32 {
    const EMPTY: Self = Self {
        hsp_diag: i32::MIN,
        hsp_min_x: 1,
        hsp_max_x: 0,
        noise_diag: i32::MIN,
        noise_min_x: 1,
        noise_max_x: 0,
        _pad: [0; 2],
    };

    #[inline(always)]
    fn covers(self, diag: i64, pos_x: u64) -> bool {
        let d = diag as i32;
        let px = pos_x as u32;
        (self.hsp_diag == d && px >= self.hsp_min_x && px <= self.hsp_max_x)
            | (self.noise_diag == d && px >= self.noise_min_x && px <= self.noise_max_x)
    }

    #[inline(always)]
    fn update_hsp(&mut self, diag: i64, min_x: u64, max_x: u64) {
        if max_x < min_x {
            return;
        }
        let d = diag as i32;
        let mn = min_x as u32;
        let mx = max_x as u32;
        if self.hsp_diag == d {
            if mn <= self.hsp_max_x.saturating_add(1) && mx >= self.hsp_min_x.saturating_sub(1) {
                self.hsp_min_x = self.hsp_min_x.min(mn);
                self.hsp_max_x = self.hsp_max_x.max(mx);
            } else if mx > self.hsp_max_x {
                self.hsp_min_x = mn;
                self.hsp_max_x = mx;
            }
        } else {
            self.hsp_diag = d;
            self.hsp_min_x = mn;
            self.hsp_max_x = mx;
        }
    }

    #[inline(always)]
    fn update_noise(&mut self, diag: i64, min_x: u64, max_x: u64) {
        if max_x < min_x {
            return;
        }
        let d = diag as i32;
        let mn = min_x as u32;
        let mx = max_x as u32;
        if self.noise_diag == d {
            if mn <= self.noise_max_x.saturating_add(1) && mx >= self.noise_min_x.saturating_sub(1)
            {
                self.noise_min_x = self.noise_min_x.min(mn);
                self.noise_max_x = self.noise_max_x.max(mx);
            } else if mx > self.noise_max_x {
                self.noise_min_x = mn;
                self.noise_max_x = mx;
            }
        } else {
            self.noise_diag = d;
            self.noise_min_x = mn;
            self.noise_max_x = mx;
        }
    }
}

#[derive(Clone, Copy)]
#[repr(C, align(64))]
pub(crate) struct TransDiagPair64 {
    hsp_diag: i64,
    hsp_min_x: u64,
    hsp_max_x: u64,
    noise_diag: i64,
    noise_min_x: u64,
    noise_max_x: u64,
    _pad: [u64; 2],
}
const _: () = assert!(std::mem::size_of::<TransDiagPair64>() == 64);

impl TransDiagPairOps for TransDiagPair64 {
    const EMPTY: Self = Self {
        hsp_diag: i64::MIN,
        hsp_min_x: 1,
        hsp_max_x: 0,
        noise_diag: i64::MIN,
        noise_min_x: 1,
        noise_max_x: 0,
        _pad: [0; 2],
    };

    #[inline(always)]
    fn covers(self, diag: i64, pos_x: u64) -> bool {
        (self.hsp_diag == diag && pos_x >= self.hsp_min_x && pos_x <= self.hsp_max_x)
            | (self.noise_diag == diag && pos_x >= self.noise_min_x && pos_x <= self.noise_max_x)
    }

    #[inline(always)]
    fn update_hsp(&mut self, diag: i64, min_x: u64, max_x: u64) {
        if max_x < min_x {
            return;
        }
        if self.hsp_diag == diag {
            if min_x <= self.hsp_max_x.saturating_add(1)
                && max_x >= self.hsp_min_x.saturating_sub(1)
            {
                self.hsp_min_x = self.hsp_min_x.min(min_x);
                self.hsp_max_x = self.hsp_max_x.max(max_x);
            } else if max_x > self.hsp_max_x {
                self.hsp_min_x = min_x;
                self.hsp_max_x = max_x;
            }
        } else {
            self.hsp_diag = diag;
            self.hsp_min_x = min_x;
            self.hsp_max_x = max_x;
        }
    }

    #[inline(always)]
    fn update_noise(&mut self, diag: i64, min_x: u64, max_x: u64) {
        if max_x < min_x {
            return;
        }
        if self.noise_diag == diag {
            if min_x <= self.noise_max_x.saturating_add(1)
                && max_x >= self.noise_min_x.saturating_sub(1)
            {
                self.noise_min_x = self.noise_min_x.min(min_x);
                self.noise_max_x = self.noise_max_x.max(max_x);
            } else if max_x > self.noise_max_x {
                self.noise_min_x = min_x;
                self.noise_max_x = max_x;
            }
        } else {
            self.noise_diag = diag;
            self.noise_min_x = min_x;
            self.noise_max_x = max_x;
        }
    }
}

pub(crate) trait DiagPairOps: Copy + Send {
    type TwoHitSlot: TwoHitSlotOps;
    type TransPair: TransDiagPairOps;
    const EMPTY: Self;
    fn covers(self, diag: i64, pos_x: u64) -> bool;
    fn update_hsp(&mut self, diag: i64, max_x: u64);
    fn update_noise(&mut self, diag: i64, max_x: u64);
}

#[derive(Clone, Copy)]
#[repr(C, align(16))]
pub(crate) struct DiagPair32 {
    hsp_diag: i32,
    hsp_max_x: u32,
    noise_diag: i32,
    noise_max_x: u32,
}
const _: () = assert!(std::mem::size_of::<DiagPair32>() == 16);
const _: () = assert!(std::mem::align_of::<DiagPair32>() == 16);

impl DiagPairOps for DiagPair32 {
    type TwoHitSlot = DiagSlot32;
    type TransPair = TransDiagPair32;
    const EMPTY: Self = Self {
        hsp_diag: i32::MIN,
        hsp_max_x: 0,
        noise_diag: i32::MIN,
        noise_max_x: 0,
    };

    #[inline(always)]
    fn covers(self, diag: i64, pos_x: u64) -> bool {
        let d = diag as i32;
        let px = pos_x as u32;
        (self.hsp_diag == d && px <= self.hsp_max_x)
            | (self.noise_diag == d && px <= self.noise_max_x)
    }

    #[inline(always)]
    fn update_hsp(&mut self, diag: i64, max_x: u64) {
        let d = diag as i32;
        let mx = max_x as u32;
        if self.hsp_diag == d {
            if mx > self.hsp_max_x {
                self.hsp_max_x = mx;
            }
        } else {
            self.hsp_diag = d;
            self.hsp_max_x = mx;
        }
    }

    #[inline(always)]
    fn update_noise(&mut self, diag: i64, max_x: u64) {
        let d = diag as i32;
        let mx = max_x as u32;
        if self.noise_diag == d {
            if mx > self.noise_max_x {
                self.noise_max_x = mx;
            }
        } else {
            self.noise_diag = d;
            self.noise_max_x = mx;
        }
    }
}

#[derive(Clone, Copy)]
#[repr(C, align(32))]
pub(crate) struct DiagPair64 {
    hsp_diag: i64,
    hsp_max_x: u64,
    noise_diag: i64,
    noise_max_x: u64,
}
const _: () = assert!(std::mem::size_of::<DiagPair64>() == 32);
const _: () = assert!(std::mem::align_of::<DiagPair64>() == 32);

impl DiagPairOps for DiagPair64 {
    type TwoHitSlot = DiagSlot64;
    type TransPair = TransDiagPair64;
    const EMPTY: Self = Self {
        hsp_diag: i64::MIN,
        hsp_max_x: 0,
        noise_diag: i64::MIN,
        noise_max_x: 0,
    };

    #[inline(always)]
    fn covers(self, diag: i64, pos_x: u64) -> bool {
        (self.hsp_diag == diag && pos_x <= self.hsp_max_x)
            | (self.noise_diag == diag && pos_x <= self.noise_max_x)
    }

    #[inline(always)]
    fn update_hsp(&mut self, diag: i64, max_x: u64) {
        if self.hsp_diag == diag {
            if max_x > self.hsp_max_x {
                self.hsp_max_x = max_x;
            }
        } else {
            self.hsp_diag = diag;
            self.hsp_max_x = max_x;
        }
    }

    #[inline(always)]
    fn update_noise(&mut self, diag: i64, max_x: u64) {
        if self.noise_diag == diag {
            if max_x > self.noise_max_x {
                self.noise_max_x = max_x;
            }
        } else {
            self.noise_diag = diag;
            self.noise_max_x = max_x;
        }
    }
}

/// Lock-free 2-tier interleaved per-thread, per-strand Fibonacci-hashed diagonal cache.
///
/// Packs independent `hsp` and `noise` slots into a single cache-line-aligned `DiagPair32` (16 B,
/// 1.0 MiB/strand) or `DiagPair64` (32 B, 2.0 MiB/strand), cutting random L3 cache-line reads on
/// `is_covered` in half while preserving 2-tier isolation so short noise never evicts accepted HSPs.
pub(crate) struct StrandDiagCache<P: DiagPairOps> {
    pairs: Vec<P>,
}

#[allow(dead_code)]
pub(crate) type DiagCache32 = StrandDiagCache<DiagPair32>;
#[allow(dead_code)]
pub(crate) type DiagCache64 = StrandDiagCache<DiagPair64>;

impl<P: DiagPairOps> StrandDiagCache<P> {
    pub(crate) fn new() -> Self {
        Self {
            pairs: vec![P::EMPTY; DIAG_CACHE_LEN],
        }
    }

    pub(crate) fn empty() -> Self {
        Self { pairs: Vec::new() }
    }

    pub(crate) fn clear(&mut self) {
        self.pairs.fill(P::EMPTY);
    }

    #[inline(always)]
    pub(crate) fn prefetch(&self, diag: i64) {
        debug_assert_eq!(self.pairs.len(), DIAG_CACHE_LEN);
        let h = (diag as u64).wrapping_mul(FIB_MULT);
        let idx = (h >> (64 - DIAG_CACHE_BITS)) as usize;
        prefetch_t1(unsafe { self.pairs.as_ptr().add(idx) });
    }

    #[inline(always)]
    pub(crate) fn is_covered(&self, diag: i64, pos_x: u64) -> bool {
        debug_assert_eq!(self.pairs.len(), DIAG_CACHE_LEN);
        let h = (diag as u64).wrapping_mul(FIB_MULT);
        let idx = (h >> (64 - DIAG_CACHE_BITS)) as usize;
        // Safety: `idx < DIAG_CACHE_LEN` by right-shift of 64-bit value.
        unsafe { *self.pairs.get_unchecked(idx) }.covers(diag, pos_x)
    }

    #[inline(always)]
    pub(crate) fn update_hsp(&mut self, diag: i64, max_x: u64) {
        debug_assert_eq!(self.pairs.len(), DIAG_CACHE_LEN);
        let h = (diag as u64).wrapping_mul(FIB_MULT);
        let idx = (h >> (64 - DIAG_CACHE_BITS)) as usize;
        // Safety: `idx < DIAG_CACHE_LEN`.
        unsafe { self.pairs.get_unchecked_mut(idx) }.update_hsp(diag, max_x);
    }

    #[inline(always)]
    pub(crate) fn update_noise(&mut self, diag: i64, max_x: u64) {
        debug_assert_eq!(self.pairs.len(), DIAG_CACHE_LEN);
        let h = (diag as u64).wrapping_mul(FIB_MULT);
        let idx = (h >> (64 - DIAG_CACHE_BITS)) as usize;
        // Safety: `idx < DIAG_CACHE_LEN`.
        unsafe { self.pairs.get_unchecked_mut(idx) }.update_noise(diag, max_x);
    }
}

/// Persistent 2-tier 32,768-slot `[min_x ..= max_x]` diagonal skip cache for `--transitions 1` (W4-F2).
struct TransDiagCache<T: TransDiagPairOps> {
    pairs: Vec<T>,
}

impl<T: TransDiagPairOps> TransDiagCache<T> {
    fn new() -> Self {
        Self {
            pairs: vec![T::EMPTY; TRANS_DIAG_CACHE_LEN],
        }
    }

    fn empty() -> Self {
        Self { pairs: Vec::new() }
    }

    fn clear(&mut self) {
        self.pairs.fill(T::EMPTY);
    }

    #[inline(always)]
    fn prefetch(&self, diag: i64) {
        debug_assert_eq!(self.pairs.len(), TRANS_DIAG_CACHE_LEN);
        let h = (diag as u64).wrapping_mul(FIB_MULT);
        let idx = (h >> (64 - TRANS_DIAG_CACHE_BITS)) as usize;
        prefetch_t1(unsafe { self.pairs.as_ptr().add(idx) });
    }

    #[inline(always)]
    fn is_covered(&self, diag: i64, pos_x: u64) -> bool {
        debug_assert_eq!(self.pairs.len(), TRANS_DIAG_CACHE_LEN);
        let h = (diag as u64).wrapping_mul(FIB_MULT);
        let idx = (h >> (64 - TRANS_DIAG_CACHE_BITS)) as usize;
        unsafe { *self.pairs.get_unchecked(idx) }.covers(diag, pos_x)
    }

    #[inline(always)]
    fn update_hsp(&mut self, diag: i64, min_x: u64, max_x: u64) {
        debug_assert_eq!(self.pairs.len(), TRANS_DIAG_CACHE_LEN);
        let h = (diag as u64).wrapping_mul(FIB_MULT);
        let idx = (h >> (64 - TRANS_DIAG_CACHE_BITS)) as usize;
        unsafe { self.pairs.get_unchecked_mut(idx) }.update_hsp(diag, min_x, max_x);
    }

    #[inline(always)]
    fn update_noise(&mut self, diag: i64, min_x: u64, max_x: u64) {
        debug_assert_eq!(self.pairs.len(), TRANS_DIAG_CACHE_LEN);
        let h = (diag as u64).wrapping_mul(FIB_MULT);
        let idx = (h >> (64 - TRANS_DIAG_CACHE_BITS)) as usize;
        unsafe { self.pairs.get_unchecked_mut(idx) }.update_noise(diag, min_x, max_x);
    }
}

/// Opt-in per-thread, per-strand Fibonacci-hashed diagonal anchor table for `--two-hit` (`F10`).
/// Only allocated when `CompareConfig::two_hit_window.is_some()`.
struct TwoHitTable<S: TwoHitSlotOps> {
    slots: Vec<S>,
}

impl<S: TwoHitSlotOps> TwoHitTable<S> {
    fn new() -> Self {
        Self {
            slots: vec![S::EMPTY; TWO_HIT_LEN],
        }
    }

    fn clear(&mut self) {
        self.slots.fill(S::EMPTY);
    }

    #[inline(always)]
    fn prefetch(&self, diag: i64) {
        let h = (diag as u64).wrapping_mul(FIB_MULT);
        let idx = (h >> (64 - TWO_HIT_BITS)) as usize;
        prefetch_t1(unsafe { self.slots.as_ptr().add(idx) });
    }

    #[inline(always)]
    fn accept(&mut self, diag: i64, pos_x: u64, wl: u64, window: u64) -> bool {
        let h = (diag as u64).wrapping_mul(FIB_MULT);
        let idx = (h >> (64 - TWO_HIT_BITS)) as usize;
        // Safety: `idx < TWO_HIT_LEN` by right-shift of 64-bit value.
        unsafe { self.slots.get_unchecked_mut(idx) }.two_hit_check(diag, pos_x, wl, window)
    }
}

// ---------------------------------------------------------------------------
// 128 B L1d Active-Diagonal Ring for 1-bit `unique_bm` exact-probe bypass (F4)
// ---------------------------------------------------------------------------

/// 16-byte active-diagonal slot (8 slots = 128 B = 2 L1d cache lines).
#[derive(Clone, Copy, Default)]
#[repr(C)]
struct ActiveDiag {
    diag: i64,
    /// Bits `[62..0]`: exclusive upper bound `max_x + 1` (`0` = empty slot).
    /// Bit `63`: strand (`0` = forward, `1` = reverse).
    end_x_strand: u64,
}
const _: () = assert!(std::mem::size_of::<ActiveDiag>() == 16);

#[repr(C, align(64))]
pub(crate) struct ActiveDiagRing {
    entries: [ActiveDiag; ACTIVE_RING_LEN],
    /// Tight max of `end_x` across all 8 entries -> 1-cycle fast reject `pos_x >= max_end_x`
    /// when outside all active HSP / `exact_rejected_skip` spans.
    max_end_x: u64,
}

impl ActiveDiagRing {
    pub(crate) fn new() -> Self {
        Self {
            entries: [ActiveDiag::default(); ACTIVE_RING_LEN],
            max_end_x: 0,
        }
    }

    pub(crate) fn clear(&mut self) {
        self.entries = [ActiveDiag::default(); ACTIVE_RING_LEN];
        self.max_end_x = 0;
    }

    #[inline(always)]
    #[allow(dead_code)]
    pub(crate) fn max_end_x(&self) -> u64 {
        self.max_end_x
    }

    /// L1d fast-skip check before touching the 1 MiB L3 `StrandDiagCache`.
    #[inline(always)]
    #[allow(dead_code)]
    pub(crate) fn covers(&self, diag: i64, pos_x: u64, strand: u8) -> bool {
        if pos_x >= self.max_end_x {
            return false;
        }
        for e in &self.entries {
            let end_x = e.end_x_strand & !STRAND_BIT_MASK;
            if pos_x < end_x && e.diag == diag && ((e.end_x_strand >> 63) as u8) == strand {
                return true;
            }
        }
        false
    }

    /// Record an accepted HSP (`outcome.xfil_max`) or `exact_rejected_skip` (`skip_end`) span.
    /// Never call for short `update_noise` bounds.
    #[inline(always)]
    pub(crate) fn record(&mut self, diag: i64, max_x: u64, strand: u8) {
        let end_x = max_x.saturating_add(1) & !STRAND_BIT_MASK;
        let packed = end_x | ((strand as u64) << 63);
        for i in 0..ACTIVE_RING_LEN {
            let e = self.entries[i];
            let e_end = e.end_x_strand & !STRAND_BIT_MASK;
            if e_end > 0 && e.diag == diag && ((e.end_x_strand >> 63) as u8) == strand {
                let new_packed = if end_x > e_end {
                    packed
                } else {
                    e.end_x_strand
                };
                if i > 0 {
                    self.entries.copy_within(0..i, 1);
                }
                self.entries[0] = ActiveDiag {
                    diag,
                    end_x_strand: new_packed,
                };
                if end_x > self.max_end_x {
                    self.max_end_x = end_x;
                }
                return;
            }
        }
        self.entries.copy_within(0..ACTIVE_RING_LEN - 1, 1);
        self.entries[0] = ActiveDiag {
            diag,
            end_x_strand: packed,
        };
        let mut m = 0u64;
        for e in &self.entries {
            m = m.max(e.end_x_strand & !STRAND_BIT_MASK);
        }
        self.max_end_x = m;
    }
}

/// Check if `pos_x` hits a unique, non-palindromic, in-slab reference k-mer on an already-covered
/// active diagonal. If so, increments `word_matches` and `raw_hits` by 1 and returns `true`,
/// bypassing `fmix64` + Bloom + CSR DRAM lookups completely with 100% bit-exactness.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
unsafe fn try_active_diag_bypass<const INVERT_UNIQUE: bool, C: DiagPairOps>(
    pos_x: u64,
    seq_x: &PackedSeq,
    seq_y: &PackedSeq,
    rev_seq_y: Option<&PackedSeq>,
    unique_bm: &[u64],
    max_y_start: u64,
    seed_mask: u64,
    state: &mut WorkerState<'_, C>,
) -> bool {
    if pos_x >= state.active_ring.max_end_x {
        return false;
    }
    if unique_bm.is_empty() {
        return false;
    }
    let q_word = seq_x.load_32(pos_x as usize);
    for i in 0..ACTIVE_RING_LEN {
        let e = unsafe { *state.active_ring.entries.get_unchecked(i) };
        let end_x = e.end_x_strand & !STRAND_BIT_MASK;
        if pos_x >= end_x {
            continue;
        }
        let target_y = (pos_x as i64).wrapping_sub(e.diag) as u64;
        if target_y > max_y_start {
            continue;
        }
        let is_rev = (e.end_x_strand & STRAND_BIT_MASK) != 0;
        let fwd_pos_y = if !is_rev {
            target_y as usize
        } else {
            (max_y_start - target_y) as usize
        };
        // Check `unique_bm` BEFORE loading `seq_y.bits` so non-unique positions never touch `bits`.
        let raw_w = unsafe { *unique_bm.get_unchecked(fwd_pos_y >> 6) };
        let w = if INVERT_UNIQUE { !raw_w } else { raw_w };
        if ((w >> (fwd_pos_y & 63)) & 1) == 0 {
            continue;
        }
        let ref_word = if !is_rev {
            seq_y.load_32(target_y as usize)
        } else if let Some(rs) = rev_seq_y {
            rs.load_32(target_y as usize)
        } else {
            continue;
        };
        if ((q_word ^ ref_word) & seed_mask) == 0 {
            if i > 0 {
                state.active_ring.entries.swap(0, i);
            }
            state.word_matches += 1;
            state.raw_hits += 1;
            state.bypass_hits += 1;
            return true;
        }
    }
    false
}

// ---------------------------------------------------------------------------
// Pure-scalar 8-base default LUT & 4-base weighted LUT short-death fast-reject engines
// (zero AVX2 / zero `vzeroupper`; `BYTE_STEP_LUT_{FWD,REV}` & `WeightedByteStepLut` live in `extend.rs`)
// ---------------------------------------------------------------------------

/// Result of a pure-scalar bidirectional short-death fast reject (`W3-F2`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct FastRejectOutcome {
    pub length: usize,
    pub u_max: u32,
    pub fwd_best: u32,
}

/// Pure-scalar 32-bp death-only step (used in backward pass when `COLLECT_COV == false` and
/// `wl + fwd_best + max_bwd <= min_len`): 4 parallel L1d LUT loads, 7 adds, 3 ORs, 1 branch!
#[inline(always)]
fn step32_lut_death_only<const REV: bool>(mm32: u32, u: &mut i32) -> bool {
    let lut = if REV {
        &BYTE_STEP_LUT_REV
    } else {
        &BYTE_STEP_LUT_FWD
    };
    let (b0, b1, b2, b3) = if REV {
        (
            ((mm32 >> 24) & 0xFF) as usize,
            ((mm32 >> 16) & 0xFF) as usize,
            ((mm32 >> 8) & 0xFF) as usize,
            (mm32 & 0xFF) as usize,
        )
    } else {
        (
            (mm32 & 0xFF) as usize,
            ((mm32 >> 8) & 0xFF) as usize,
            ((mm32 >> 16) & 0xFF) as usize,
            ((mm32 >> 24) & 0xFF) as usize,
        )
    };
    let e0 = unsafe { *lut.get_unchecked(b0) };
    let e1 = unsafe { *lut.get_unchecked(b1) };
    let e2 = unsafe { *lut.get_unchecked(b2) };
    let e3 = unsafe { *lut.get_unchecked(b3) };

    let c0 = *u;
    let c1 = c0 + e0.delta as i32;
    let c2 = c1 + e1.delta as i32;
    let c3 = c2 + e2.delta as i32;
    let m0 = c0 + e0.min_pre as i32;
    let m1 = c1 + e1.min_pre as i32;
    let m2 = c2 + e2.min_pre as i32;
    let m3 = c3 + e3.min_pre as i32;
    if (m0 | m1 | m2 | m3) < 0 {
        return true;
    }
    *u = c3 + e3.delta as i32;
    false
}

/// Branchless-update 32-bp LUT step tracking exact `(u_max, best_off)` with strict `>` tie-break.
#[inline(always)]
fn step32_lut<const REV: bool>(
    mm32: u32,
    u: &mut i32,
    u_max: &mut i32,
    best_off: &mut u32,
    base_off: u32,
) -> bool {
    let lut = if REV {
        &BYTE_STEP_LUT_REV
    } else {
        &BYTE_STEP_LUT_FWD
    };
    let (b0, b1, b2, b3) = if REV {
        (
            ((mm32 >> 24) & 0xFF) as usize,
            ((mm32 >> 16) & 0xFF) as usize,
            ((mm32 >> 8) & 0xFF) as usize,
            (mm32 & 0xFF) as usize,
        )
    } else {
        (
            (mm32 & 0xFF) as usize,
            ((mm32 >> 8) & 0xFF) as usize,
            ((mm32 >> 16) & 0xFF) as usize,
            ((mm32 >> 24) & 0xFF) as usize,
        )
    };
    let e0 = unsafe { *lut.get_unchecked(b0) };
    let e1 = unsafe { *lut.get_unchecked(b1) };
    let e2 = unsafe { *lut.get_unchecked(b2) };
    let e3 = unsafe { *lut.get_unchecked(b3) };

    let c0 = *u;
    let c1 = c0 + e0.delta as i32;
    let c2 = c1 + e1.delta as i32;
    let c3 = c2 + e2.delta as i32;
    let m0 = c0 + e0.min_pre as i32;
    let m1 = c1 + e1.min_pre as i32;
    let m2 = c2 + e2.min_pre as i32;
    let m3 = c3 + e3.min_pre as i32;

    let x0 = c0 + e0.max_pre as i32;
    let x1 = c1 + e1.max_pre as i32;
    let x2 = c2 + e2.max_pre as i32;
    let x3 = c3 + e3.max_pre as i32;

    let mut max_u = *u_max;
    let mut best = *best_off;

    if (m0 | m1 | m2 | m3) >= 0 {
        // Survived all 32 bp: 4 branchless `cmov` updates, 0 inner branches!
        let o0 = base_off + e0.max_idx as u32 + 1;
        let b0_gt = x0 > max_u;
        max_u = if b0_gt { x0 } else { max_u };
        best = if b0_gt { o0 } else { best };

        let o1 = base_off + 8 + e1.max_idx as u32 + 1;
        let b1_gt = x1 > max_u;
        max_u = if b1_gt { x1 } else { max_u };
        best = if b1_gt { o1 } else { best };

        let o2 = base_off + 16 + e2.max_idx as u32 + 1;
        let b2_gt = x2 > max_u;
        max_u = if b2_gt { x2 } else { max_u };
        best = if b2_gt { o2 } else { best };

        let o3 = base_off + 24 + e3.max_idx as u32 + 1;
        let b3_gt = x3 > max_u;
        max_u = if b3_gt { x3 } else { max_u };
        best = if b3_gt { o3 } else { best };

        *u = c3 + e3.delta as i32;
        *u_max = max_u;
        *best_off = best;
        return false;
    }

    // Chunk died (`m_k < 0` for some k): >90% of dying chunks never beat `max_u` anywhere!
    let all_max = x0.max(x1).max(x2).max(x3);
    if all_max <= max_u {
        return true;
    }

    // Cold exact pre-death peak scan (~5-10% of dying chunks).
    let bytes = [b0, b1, b2, b3];
    let es = [e0, e1, e2, e3];
    let cs = [c0, c1, c2, c3];
    let ms = [m0, m1, m2, m3];
    let xs = [x0, x1, x2, x3];
    for k in 0..4usize {
        if ms[k] < 0 {
            if xs[k] > max_u {
                let mut cur = cs[k];
                let b = bytes[k];
                for i in 0..8u32 {
                    let bit = if REV {
                        (b >> (7 - i)) & 1
                    } else {
                        (b >> i) & 1
                    };
                    cur += if bit != 0 { -1 } else { 1 };
                    if cur > max_u {
                        max_u = cur;
                        best = base_off + (8 * k as u32) + i + 1;
                    }
                    if cur < 0 {
                        break;
                    }
                }
            }
            break;
        }
        if xs[k] > max_u {
            max_u = xs[k];
            best = base_off + (8 * k as u32) + es[k].max_idx as u32 + 1;
        }
    }
    *u_max = max_u;
    *best_off = best;
    true
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "bmi2")]
#[inline]
pub(crate) unsafe fn pack_mm32_bmi2(mm_even: u64) -> u32 {
    core::arch::x86_64::_pext_u64(mm_even, 0x5555_5555_5555_5555) as u32
}

#[inline(always)]
pub(crate) fn pack_mm32_swar(mm_even: u64) -> u32 {
    pack_even_bits_swar(mm_even)
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
unsafe fn try_fast_short_reject_chunks<
    const CHUNKS: usize,
    const COLLECT_COV: bool,
    F: FnMut(u64) -> u32,
>(
    seq_x: &PackedSeq,
    seq_y: &PackedSeq,
    pos_x: u64,
    pos_y: u64,
    wl: u64,
    seed_score: i64,
    min_len: u64,
    mut pack_mm32: F,
) -> Option<FastRejectOutcome> {
    let mut u = (seed_score >> 2) as i32;
    let mut u_max = u;
    let mut fwd_best = 0u32;

    let fx1 = (pos_x + wl) as usize;
    let fy1 = (pos_y + wl) as usize;
    let mut fwd_died = false;
    for c in 0..CHUNKS {
        let d = seq_x.load_32(fx1 + 32 * c) ^ seq_y.load_32(fy1 + 32 * c);
        let mm = pack_mm32((d | (d >> 1)) & 0x5555_5555_5555_5555);
        if step32_lut::<false>(mm, &mut u, &mut u_max, &mut fwd_best, (32 * c) as u32) {
            fwd_died = true;
            break;
        }
    }
    if !fwd_died {
        return None;
    }

    let bx1 = (pos_x - 32) as usize;
    let by1 = (pos_y - 32) as usize;
    let max_bwd = (32 * CHUNKS) as u64;

    // `COLLECT_COV == false` dead-code-pruned backward fast path:
    // Whenever `wl + fwd_best + max_bwd <= min_len` (100% of hits for `min_len >= 288`),
    // death within `max_bwd` bp guarantees `length <= min_len` without tracking `u_max`/`bwd_best`!
    let budget_bwd = min_len.saturating_sub(wl + fwd_best as u64);
    if !COLLECT_COV && budget_bwd >= max_bwd {
        let mut u_bwd = u_max;
        for c in 0..CHUNKS {
            let d = seq_x.load_32(bx1 - 32 * c) ^ seq_y.load_32(by1 - 32 * c);
            let mm = pack_mm32((d | (d >> 1)) & 0x5555_5555_5555_5555);
            if step32_lut_death_only::<true>(mm, &mut u_bwd) {
                return Some(FastRejectOutcome {
                    length: 0,
                    u_max: 0,
                    fwd_best,
                });
            }
        }
        return None;
    }

    let d0 = seq_x.load_32(bx1) ^ seq_y.load_32(by1);
    let mm0 = pack_mm32((d0 | (d0 >> 1)) & 0x5555_5555_5555_5555);
    if !COLLECT_COV && budget_bwd >= 32 {
        let mut u_bwd = u_max;
        if step32_lut_death_only::<true>(mm0, &mut u_bwd) {
            return Some(FastRejectOutcome {
                length: 0,
                u_max: 0,
                fwd_best,
            });
        }
    }

    u = u_max;
    let mut bwd_best = 0u32;
    let mut bwd_died = false;
    if step32_lut::<true>(mm0, &mut u, &mut u_max, &mut bwd_best, 0) {
        bwd_died = true;
    } else {
        for c in 1..CHUNKS {
            let d = seq_x.load_32(bx1 - 32 * c) ^ seq_y.load_32(by1 - 32 * c);
            let mm = pack_mm32((d | (d >> 1)) & 0x5555_5555_5555_5555);
            if step32_lut::<true>(mm, &mut u, &mut u_max, &mut bwd_best, (32 * c) as u32) {
                bwd_died = true;
                break;
            }
        }
    }
    if !bwd_died {
        return None;
    }

    let length = wl + fwd_best as u64 + bwd_best as u64;
    if length > min_len {
        return None;
    }
    Some(FastRejectOutcome {
        length: length as usize,
        u_max: u_max as u32,
        fwd_best,
    })
}

/// Pure-scalar 64-bp (2x32-bp) bidirectional drop-to-zero short-death fast-reject helper.
///
/// Returns `Some(FastRejectOutcome)` iff BOTH forward and backward passes strictly terminate
/// (`score < 0`) within 64 bp of the seed AND `length <= min_len`, guaranteeing 100% bit-exact
/// rejection without touching AVX2, `special_runs` binary search, `seq_index_for_data_pos`,
/// FP64 division, or `$miss_slow`.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub(crate) unsafe fn try_fast_short_reject_64<const COLLECT_COV: bool, F: FnMut(u64) -> u32>(
    seq_x: &PackedSeq,
    seq_y: &PackedSeq,
    pos_x: u64,
    pos_y: u64,
    wl: u64,
    seed_score: i64,
    min_len: u64,
    pack_mm32: F,
) -> Option<FastRejectOutcome> {
    unsafe {
        try_fast_short_reject_chunks::<2, COLLECT_COV, _>(
            seq_x, seq_y, pos_x, pos_y, wl, seed_score, min_len, pack_mm32,
        )
    }
}

/// Pure-scalar 128-bp (4x32-bp) bidirectional drop-to-zero short-death fast-reject helper.
///
/// Unlocks ~99.8% fast rejection on `k = 32` (`seed_score = 128`) and slow-dying seeds while
/// keeping exact `length <= 288` (`RECIP_100` coverage parity) and zero special-base crossing.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub(crate) unsafe fn try_fast_short_reject_128<const COLLECT_COV: bool, F: FnMut(u64) -> u32>(
    seq_x: &PackedSeq,
    seq_y: &PackedSeq,
    pos_x: u64,
    pos_y: u64,
    wl: u64,
    seed_score: i64,
    min_len: u64,
    pack_mm32: F,
) -> Option<FastRejectOutcome> {
    unsafe {
        try_fast_short_reject_chunks::<4, COLLECT_COV, _>(
            seq_x, seq_y, pos_x, pos_y, wl, seed_score, min_len, pack_mm32,
        )
    }
}

/// One-call guarded dispatcher used by both `stream.rs::$drain_misses` and `minimizer.rs`:
/// checks `(0..=128).contains(&seed_score)`, selects 128-bp when `min_len >= 160` else 64-bp,
/// validates sequence bounds + `has_special_in_short_range`, and invokes `_128` / `_64`.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub(crate) unsafe fn try_fast_short_reject_auto<const COLLECT_COV: bool, F: FnMut(u64) -> u32>(
    seq_x: &PackedSeq,
    seq_y: &PackedSeq,
    pos_x: u64,
    pos_y: u64,
    wl: u64,
    seed_score: i64,
    min_len: u64,
    pack_mm32: F,
) -> Option<FastRejectOutcome> {
    if !(0..=128).contains(&seed_score) {
        return None;
    }
    let nx = seq_x.len as u64;
    let ny = seq_y.len as u64;
    if min_len >= 160 {
        if pos_x >= 128
            && pos_y >= 128
            && pos_x + wl + 128 <= nx
            && pos_y + wl + 128 <= ny
            && !seq_x
                .has_special_in_short_range((pos_x - 128) as usize, (pos_x + wl + 128) as usize)
            && !seq_y
                .has_special_in_short_range((pos_y - 128) as usize, (pos_y + wl + 128) as usize)
        {
            return unsafe {
                try_fast_short_reject_128::<COLLECT_COV, _>(
                    seq_x, seq_y, pos_x, pos_y, wl, seed_score, min_len, pack_mm32,
                )
            };
        }
        return None;
    }
    if pos_x >= 64
        && pos_y >= 64
        && pos_x + wl + 64 <= nx
        && pos_y + wl + 64 <= ny
        && !seq_x.has_special_in_short_range((pos_x - 64) as usize, (pos_x + wl + 64) as usize)
        && !seq_y.has_special_in_short_range((pos_y - 64) as usize, (pos_y + wl + 64) as usize)
    {
        return unsafe {
            try_fast_short_reject_64::<COLLECT_COV, _>(
                seq_x, seq_y, pos_x, pos_y, wl, seed_score, min_len, pack_mm32,
            )
        };
    }
    None
}

/// Result of a pure-scalar bidirectional weighted short-death fast reject (`W4-F1`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct WeightedFastRejectOutcome {
    pub length: usize,
    pub score: u32,
    pub fwd_best: u32,
    /// True iff `length <= min_len`, meaning `fwd_best` is a provably valley-safe noise skip.
    /// False when rejected via `length > min_len && similarity <= min_sim` (caller must not update noise cache).
    pub skip_safe: bool,
}

#[inline(always)]
fn step16_weighted_death_only<const REV: bool>(
    diff32: u32,
    lut: &[WeightedByteStep; 256],
    s: &mut i32,
) -> bool {
    let (b0, b1, b2, b3) = if REV {
        (
            ((diff32 >> 24) & 0xFF) as usize,
            ((diff32 >> 16) & 0xFF) as usize,
            ((diff32 >> 8) & 0xFF) as usize,
            (diff32 & 0xFF) as usize,
        )
    } else {
        (
            (diff32 & 0xFF) as usize,
            ((diff32 >> 8) & 0xFF) as usize,
            ((diff32 >> 16) & 0xFF) as usize,
            ((diff32 >> 24) & 0xFF) as usize,
        )
    };
    let e0 = unsafe { *lut.get_unchecked(b0) };
    let e1 = unsafe { *lut.get_unchecked(b1) };
    let e2 = unsafe { *lut.get_unchecked(b2) };
    let e3 = unsafe { *lut.get_unchecked(b3) };

    let c0 = *s;
    let c1 = c0 + e0.delta as i32;
    let c2 = c1 + e1.delta as i32;
    let c3 = c2 + e2.delta as i32;
    let m0 = c0 + e0.min_pre as i32;
    let m1 = c1 + e1.min_pre as i32;
    let m2 = c2 + e2.min_pre as i32;
    let m3 = c3 + e3.min_pre as i32;
    if (m0 | m1 | m2 | m3) < 0 {
        return true;
    }
    *s = c3 + e3.delta as i32;
    false
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn step16_weighted<const REV: bool>(
    diff32: u32,
    lut: &[WeightedByteStep; 256],
    s: &mut i32,
    s_max: &mut i32,
    best_off: &mut u32,
    base_off: u32,
    wlut: &WeightedByteStepLut,
) -> bool {
    let (b0, b1, b2, b3) = if REV {
        (
            ((diff32 >> 24) & 0xFF) as usize,
            ((diff32 >> 16) & 0xFF) as usize,
            ((diff32 >> 8) & 0xFF) as usize,
            (diff32 & 0xFF) as usize,
        )
    } else {
        (
            (diff32 & 0xFF) as usize,
            ((diff32 >> 8) & 0xFF) as usize,
            ((diff32 >> 16) & 0xFF) as usize,
            ((diff32 >> 24) & 0xFF) as usize,
        )
    };
    let e0 = unsafe { *lut.get_unchecked(b0) };
    let e1 = unsafe { *lut.get_unchecked(b1) };
    let e2 = unsafe { *lut.get_unchecked(b2) };
    let e3 = unsafe { *lut.get_unchecked(b3) };

    let c0 = *s;
    let c1 = c0 + e0.delta as i32;
    let c2 = c1 + e1.delta as i32;
    let c3 = c2 + e2.delta as i32;
    let m0 = c0 + e0.min_pre as i32;
    let m1 = c1 + e1.min_pre as i32;
    let m2 = c2 + e2.min_pre as i32;
    let m3 = c3 + e3.min_pre as i32;

    let x0 = c0 + e0.max_pre as i32;
    let x1 = c1 + e1.max_pre as i32;
    let x2 = c2 + e2.max_pre as i32;
    let x3 = c3 + e3.max_pre as i32;

    let mut max_s = *s_max;
    let mut best = *best_off;

    if (m0 | m1 | m2 | m3) >= 0 {
        let o0 = base_off + e0.max_idx as u32 + 1;
        let g0 = x0 > max_s;
        max_s = if g0 { x0 } else { max_s };
        best = if g0 { o0 } else { best };

        let o1 = base_off + 4 + e1.max_idx as u32 + 1;
        let g1 = x1 > max_s;
        max_s = if g1 { x1 } else { max_s };
        best = if g1 { o1 } else { best };

        let o2 = base_off + 8 + e2.max_idx as u32 + 1;
        let g2 = x2 > max_s;
        max_s = if g2 { x2 } else { max_s };
        best = if g2 { o2 } else { best };

        let o3 = base_off + 12 + e3.max_idx as u32 + 1;
        let g3 = x3 > max_s;
        max_s = if g3 { x3 } else { max_s };
        best = if g3 { o3 } else { best };

        *s = c3 + e3.delta as i32;
        *s_max = max_s;
        *best_off = best;
        return false;
    }

    if x0.max(x1).max(x2).max(x3) <= max_s {
        return true;
    }

    let bytes = [b0, b1, b2, b3];
    let es = [e0, e1, e2, e3];
    let cs = [c0, c1, c2, c3];
    let ms = [m0, m1, m2, m3];
    let xs = [x0, x1, x2, x3];
    let pt = wlut.point;
    let ts = wlut.trans_pen;
    let tv = wlut.mismatch;
    for k in 0..4usize {
        if ms[k] < 0 {
            if xs[k] > max_s {
                let mut cur = cs[k];
                let b = bytes[k];
                for i in 0..4u32 {
                    let d2 = if REV {
                        (b >> (6 - 2 * i)) & 3
                    } else {
                        (b >> (2 * i)) & 3
                    };
                    cur += match d2 {
                        0 => pt,
                        2 => -ts,
                        _ => -tv,
                    };
                    if cur > max_s {
                        max_s = cur;
                        best = base_off + (4 * k as u32) + i + 1;
                    }
                    if cur < 0 {
                        break;
                    }
                }
            }
            break;
        }
        if xs[k] > max_s {
            max_s = xs[k];
            best = base_off + (4 * k as u32) + es[k].max_idx as u32 + 1;
        }
    }
    *s_max = max_s;
    *best_off = best;
    true
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub(crate) fn try_fast_short_reject_weighted_auto<const COLLECT_COV: bool>(
    seq_x: &PackedSeq,
    seq_y: &PackedSeq,
    pos_x: u64,
    pos_y: u64,
    wl: u64,
    seed_score: i64,
    min_len: u64,
    min_sim: f32,
    wlut: &WeightedByteStepLut,
) -> Option<WeightedFastRejectOutcome> {
    if wlut.max_pen <= 0 || seed_score < 0 {
        return None;
    }
    let nx = seq_x.len as u64;
    let ny = seq_y.len as u64;
    if seed_score >= 128 * wlut.max_pen
        || pos_x < 64
        || pos_y < 64
        || pos_x + wl + 64 > nx
        || pos_y + wl + 64 > ny
        || seq_x.has_special_in_short_range((pos_x - 64) as usize, (pos_x + wl + 64) as usize)
        || seq_y.has_special_in_short_range((pos_y - 64) as usize, (pos_y + wl + 64) as usize)
    {
        return None;
    }

    let mut s = seed_score as i32;
    let mut s_max = s;
    let mut fwd_best = 0u32;
    let fx1 = (pos_x + wl) as usize;
    let fy1 = (pos_y + wl) as usize;

    // Stage 1 forward: fast 64-bp window (2 words).
    let mut fwd_died = false;
    for c in 0..2usize {
        let diff = seq_x.load_32(fx1 + 32 * c) ^ seq_y.load_32(fy1 + 32 * c);
        let base = (32 * c) as u32;
        if step16_weighted::<false>(diff as u32, &wlut.fwd, &mut s, &mut s_max, &mut fwd_best, base, wlut)
            || step16_weighted::<false>(
                (diff >> 32) as u32,
                &wlut.fwd,
                &mut s,
                &mut s_max,
                &mut fwd_best,
                base + 16,
                wlut,
            )
        {
            fwd_died = true;
            break;
        }
    }

    // Track whether the wider [-128, +wl+128) special-free guard has been verified.
    let mut checked_128 = false;
    let mut can_128 = false;

    if !fwd_died {
        checked_128 = true;
        can_128 = pos_x >= 128
            && pos_y >= 128
            && pos_x + wl + 128 <= nx
            && pos_y + wl + 128 <= ny
            && !seq_x
                .has_special_in_short_range((pos_x - 128) as usize, (pos_x + wl + 128) as usize)
            && !seq_y
                .has_special_in_short_range((pos_y - 128) as usize, (pos_y + wl + 128) as usize);
        if !can_128 {
            return None;
        }
        // Stage 2 forward: lazily continue 64 -> 128 bp (chunks 2..4).
        for c in 2..4usize {
            let diff = seq_x.load_32(fx1 + 32 * c) ^ seq_y.load_32(fy1 + 32 * c);
            let base = (32 * c) as u32;
            if step16_weighted::<false>(diff as u32, &wlut.fwd, &mut s, &mut s_max, &mut fwd_best, base, wlut)
                || step16_weighted::<false>(
                    (diff >> 32) as u32,
                    &wlut.fwd,
                    &mut s,
                    &mut s_max,
                    &mut fwd_best,
                    base + 16,
                    wlut,
                )
            {
                fwd_died = true;
                break;
            }
        }
        if !fwd_died {
            return None;
        }
    }

    let bx1 = (pos_x - 32) as usize;
    let by1 = (pos_y - 32) as usize;
    let budget_bwd = min_len.saturating_sub(wl + fwd_best as u64);

    // Fast death-only backward check when dying within 64 bp guarantees `length <= min_len`.
    if !COLLECT_COV && budget_bwd >= 64 {
        let mut s_bwd = s_max;
        for c in 0..2usize {
            let diff = seq_x.load_32(bx1 - 32 * c) ^ seq_y.load_32(by1 - 32 * c);
            if step16_weighted_death_only::<true>((diff >> 32) as u32, &wlut.rev, &mut s_bwd)
                || step16_weighted_death_only::<true>(diff as u32, &wlut.rev, &mut s_bwd)
            {
                return Some(WeightedFastRejectOutcome {
                    length: 0,
                    score: 0,
                    fwd_best,
                    skip_safe: true,
                });
            }
        }
        if budget_bwd >= 128 {
            if !checked_128 {
                can_128 = pos_x >= 128
                    && pos_y >= 128
                    && pos_x + wl + 128 <= nx
                    && pos_y + wl + 128 <= ny
                    && !seq_x.has_special_in_short_range(
                        (pos_x - 128) as usize,
                        (pos_x + wl + 128) as usize,
                    )
                    && !seq_y.has_special_in_short_range(
                        (pos_y - 128) as usize,
                        (pos_y + wl + 128) as usize,
                    );
            }
            if !can_128 {
                return None;
            }
            for c in 2..4usize {
                let diff = seq_x.load_32(bx1 - 32 * c) ^ seq_y.load_32(by1 - 32 * c);
                if step16_weighted_death_only::<true>((diff >> 32) as u32, &wlut.rev, &mut s_bwd)
                    || step16_weighted_death_only::<true>(diff as u32, &wlut.rev, &mut s_bwd)
                {
                    return Some(WeightedFastRejectOutcome {
                        length: 0,
                        score: 0,
                        fwd_best,
                        skip_safe: true,
                    });
                }
            }
            return None;
        }
    }

    let diff0 = seq_x.load_32(bx1) ^ seq_y.load_32(by1);
    let hi0 = (diff0 >> 32) as u32;
    let lo0 = diff0 as u32;
    if !COLLECT_COV && (16..64).contains(&budget_bwd) {
        let mut s_bwd = s_max;
        let died_hi = step16_weighted_death_only::<true>(hi0, &wlut.rev, &mut s_bwd);
        if died_hi
            || (budget_bwd >= 32 && step16_weighted_death_only::<true>(lo0, &wlut.rev, &mut s_bwd))
        {
            return Some(WeightedFastRejectOutcome {
                length: 0,
                score: 0,
                fwd_best,
                skip_safe: true,
            });
        }
    }

    s = s_max;
    let mut bwd_best = 0u32;
    let mut bwd_died = false;
    if step16_weighted::<true>(hi0, &wlut.rev, &mut s, &mut s_max, &mut bwd_best, 0, wlut)
        || step16_weighted::<true>(lo0, &wlut.rev, &mut s, &mut s_max, &mut bwd_best, 16, wlut)
    {
        bwd_died = true;
    } else {
        let diff1 = seq_x.load_32(bx1 - 32) ^ seq_y.load_32(by1 - 32);
        if step16_weighted::<true>(
            (diff1 >> 32) as u32,
            &wlut.rev,
            &mut s,
            &mut s_max,
            &mut bwd_best,
            32,
            wlut,
        ) || step16_weighted::<true>(
            diff1 as u32,
            &wlut.rev,
            &mut s,
            &mut s_max,
            &mut bwd_best,
            48,
            wlut,
        ) {
            bwd_died = true;
        }
    }

    if !bwd_died {
        if !checked_128 {
            can_128 = pos_x >= 128
                && pos_y >= 128
                && pos_x + wl + 128 <= nx
                && pos_y + wl + 128 <= ny
                && !seq_x.has_special_in_short_range(
                    (pos_x - 128) as usize,
                    (pos_x + wl + 128) as usize,
                )
                && !seq_y.has_special_in_short_range(
                    (pos_y - 128) as usize,
                    (pos_y + wl + 128) as usize,
                );
        }
        if !can_128 {
            return None;
        }
        for c in 2..4usize {
            let diff = seq_x.load_32(bx1 - 32 * c) ^ seq_y.load_32(by1 - 32 * c);
            let base = (32 * c) as u32;
            if step16_weighted::<true>(
                (diff >> 32) as u32,
                &wlut.rev,
                &mut s,
                &mut s_max,
                &mut bwd_best,
                base,
                wlut,
            ) || step16_weighted::<true>(
                diff as u32,
                &wlut.rev,
                &mut s,
                &mut s_max,
                &mut bwd_best,
                base + 16,
                wlut,
            ) {
                bwd_died = true;
                break;
            }
        }
        if !bwd_died {
            return None;
        }
    }

    let length = wl + fwd_best as u64 + bwd_best as u64;
    if length > min_len {
        let max_possible = (length as f64) * (wlut.point as f64);
        let similarity = ((s_max as f64) * 100.0 / max_possible) as f32;
        if similarity > min_sim {
            return None;
        }
        return Some(WeightedFastRejectOutcome {
            length: length as usize,
            score: s_max as u32,
            fwd_best: 0,
            skip_safe: false,
        });
    }
    Some(WeightedFastRejectOutcome {
        length: length as usize,
        score: s_max as u32,
        fwd_best,
        skip_safe: true,
    })
}

/// UB-free dual-direction ±64-bp `seq_y.bits` L1/L2 (`_MM_HINT_T0`) cache-line prefetch.
/// Used with rolling `i + MISS_PREFETCH_DIST` lookahead inside miss drainers so Xeon's
/// 10–12 LFBs stay continuously saturated without dropping prefetches.
#[inline(always)]
unsafe fn prefetch_seq_y_window(ptr: *const u64, pos_y: u64, ny: u64, wl: u64) {
    let py = pos_y as usize;
    prefetch_t0(unsafe { ptr.add(py >> 5) });
    let rem = pos_y & 255;
    if rem < 64 && pos_y >= 64 {
        prefetch_t0(unsafe { ptr.add((py - 64) >> 5) });
    } else if rem + wl >= 192 && pos_y + wl + 64 <= ny {
        prefetch_t0(unsafe { ptr.add((py + wl as usize + 63) >> 5) });
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "bmi2")]
#[inline]
unsafe fn compact_spaced_bmi2(key: u64, seed_mask: u64, _plan: SpacedPextPlan) -> u32 {
    unsafe { compact_spaced_key_bmi2(key, seed_mask) }
}

#[inline(always)]
fn compact_spaced_swar(key: u64, _seed_mask: u64, plan: SpacedPextPlan) -> u32 {
    plan.compress(key)
}

/// Proof-1 check for `--transitions 1`: returns `true` iff every inclusive prefix sum
/// `P(pos_x, pos_x + j)` for `j in 0..wl` is `>= 0` (so `min_x = 0` skip is 100% lossless).
#[inline(always)]
fn all_seed_prefixes_nonneg(seed_diff: u64, wl: u64, scoring: Scoring) -> bool {
    let span_mask = if wl >= 32 {
        u64::MAX
    } else {
        (1u64 << (2 * wl)) - 1
    };
    let mut diff = seed_diff & span_mask;
    if diff == 0 {
        return true;
    }
    let pt = scoring.match_score;
    let ts = scoring.transition_penalty;
    let tv = scoring.mismatch_penalty;
    let mut s = 0i64;
    for _ in 0..wl {
        let d2 = diff & 3;
        diff >>= 2;
        s += if d2 == 0 {
            pt
        } else if d2 == 2 {
            -ts
        } else {
            -tv
        };
        if s < 0 {
            return false;
        }
    }
    true
}

// ---------------------------------------------------------------------------
// Typed `pos_strand` readers, batch items, Stage-3c miss items, and worker state
// ---------------------------------------------------------------------------

const PART_BATCH_CAP: usize = 131_072; // 131K probes -> ~4.5 MiB L3-resident scratch per worker
const PART_GATHER_MAX_HITS: u64 = 4 << 20; // 4M hits (16 MiB u32) OOM guard

#[derive(Clone, Copy, PartialEq, Eq)]
enum DirectGatherStatus {
    Empty,
    Gathered,
    FallbackDirect,
}

/// Reusable per-worker scratch buffers for L2/L3-partitioned `DirectCsr` probing (Pillar 3b).
/// Lazily allocated only when `use_cpu_l2_part` triggers (zero memory overhead on small indices).
struct DirectPartScratch {
    /// Packed probe entries in original query scan order:
    /// `bits 0..2 = q_kind`, `bits 2..20 = orig_idx`, `bits 20..46 = b_idx`, `bits 46..54 = part`.
    raw_probes: Vec<u64>,
    part_probes: Vec<u64>,
    pos_x: Vec<u64>,
    ranges: Vec<u64>,
    dst_off: Vec<u32>,
    gathered_u32: Vec<u32>,
    gathered_u64: Vec<u64>,
    counts: [u32; 256],
}

impl Default for DirectPartScratch {
    fn default() -> Self {
        Self {
            raw_probes: Vec::new(),
            part_probes: Vec::new(),
            pos_x: Vec::new(),
            ranges: Vec::new(),
            dst_off: Vec::new(),
            gathered_u32: Vec::new(),
            gathered_u64: Vec::new(),
            counts: [0u32; 256],
        }
    }
}

impl DirectPartScratch {
    #[inline]
    fn clear_batch(&mut self) {
        self.raw_probes.clear();
        self.pos_x.clear();
        self.counts = [0u32; 256];
    }

    #[inline(always)]
    fn push(&mut self, pos_x: u64, b_idx: u32, part: usize, q_kind: u8) {
        let orig_idx = self.raw_probes.len();
        debug_assert!(orig_idx < PART_BATCH_CAP);
        debug_assert!(part < 256);
        let packed = (q_kind as u64)
            | ((orig_idx as u64) << 2)
            | ((b_idx as u64) << 20)
            | ((part as u64) << 46);
        self.raw_probes.push(packed);
        self.pos_x.push(pos_x);
        unsafe {
            *self.counts.get_unchecked_mut(part) += 1;
        }
    }

    #[inline(always)]
    fn len(&self) -> usize {
        self.raw_probes.len()
    }

    #[inline(always)]
    fn is_empty(&self) -> bool {
        self.raw_probes.is_empty()
    }

    /// 3-pass L2/L3-partitioned `offsets` + `ps` gather into sequential `orig_idx` order.
    /// Guarantees 100.000% identical hit ordering to unpartitioned streaming.
    #[inline(never)]
    unsafe fn gather<P: PsRead>(
        &mut self,
        offsets: &[u32],
        ps_ptr: P,
        max_rep: usize,
    ) -> DirectGatherStatus {
        let n = self.raw_probes.len();
        if n == 0 {
            return DirectGatherStatus::Empty;
        }

        // Step 1: 256-way radix scatter into `part_probes[0..n]`
        let mut part_off = [0usize; 257];
        let mut cursor = [0usize; 256];
        let mut acc = 0usize;
        for p in 0..256 {
            part_off[p] = acc;
            cursor[p] = acc;
            acc += self.counts[p] as usize;
        }
        part_off[256] = acc;

        self.part_probes.clear();
        self.part_probes.reserve(n);
        let raw_ptr = self.raw_probes.as_ptr();
        let part_ptr = self.part_probes.as_mut_ptr();
        for i in 0..n {
            let entry = unsafe { *raw_ptr.add(i) };
            let p = ((entry >> 46) & 0xFF) as usize;
            let dst = unsafe {
                let c = cursor.get_unchecked_mut(p);
                let d = *c;
                *c = d + 1;
                d
            };
            unsafe { *part_ptr.add(dst) = entry };
        }
        // Safety: radix scatter wrote every index in `0..n` exactly once.
        unsafe { self.part_probes.set_len(n) };

        // Step 2: Partition-local `offsets` lookup (each partition <= 256 KiB -> L2-resident!)
        self.ranges.clear();
        self.ranges.reserve(n);
        let off_ptr = offsets.as_ptr();
        let ranges_ptr = self.ranges.as_mut_ptr();
        const PF_DIST: usize = 16;

        for p in 0..256 {
            let p_lo = part_off[p];
            let p_hi = part_off[p + 1];
            if p_lo == p_hi {
                continue;
            }
            let pf_init = (p_lo + PF_DIST).min(p_hi);
            for i in p_lo..pf_init {
                let b_idx = ((unsafe { *part_ptr.add(i) } >> 20) & 0x3FF_FFFF) as usize;
                prefetch_t2(unsafe { off_ptr.add(b_idx) });
            }
            for i in p_lo..p_hi {
                if i + PF_DIST < p_hi {
                    let nb = ((unsafe { *part_ptr.add(i + PF_DIST) } >> 20) & 0x3FF_FFFF) as usize;
                    prefetch_t2(unsafe { off_ptr.add(nb) });
                }
                let entry = unsafe { *part_ptr.add(i) };
                let orig_idx = ((entry >> 2) & 0x3_FFFF) as usize;
                let b_idx = ((entry >> 20) & 0x3FF_FFFF) as usize;
                let lo = unsafe { *off_ptr.add(b_idx) };
                let hi = unsafe { *off_ptr.add(b_idx + 1) };
                unsafe {
                    *ranges_ptr.add(orig_idx) = (lo as u64) | ((hi as u64) << 32);
                }
            }
        }
        // Safety: every `orig_idx` in `0..n` appeared exactly once across all partitions.
        unsafe { self.ranges.set_len(n) };

        // Step 3a: Prefix sum of exact output offsets in strictly original `orig_idx` order
        self.dst_off.clear();
        self.dst_off.reserve(n + 1);
        let dst_off_ptr = self.dst_off.as_mut_ptr();
        let mut total_hits = 0u64;
        for orig_idx in 0..n {
            unsafe { *dst_off_ptr.add(orig_idx) = total_hits as u32 };
            let r = unsafe { *ranges_ptr.add(orig_idx) };
            let lo = r as u32 as usize;
            let hi = (r >> 32) as u32 as usize;
            if lo < hi {
                let total = hi - lo;
                let cnt = if total <= max_rep {
                    total
                } else {
                    let step = (total / max_rep).max(1);
                    (total - 1) / step + 1
                };
                total_hits += cnt as u64;
            }
        }
        unsafe { *dst_off_ptr.add(n) = total_hits as u32 };
        // Safety: all `n + 1` slots were written above.
        unsafe { self.dst_off.set_len(n + 1) };

        if total_hits == 0 {
            return DirectGatherStatus::Empty;
        }
        if total_hits > PART_GATHER_MAX_HITS {
            return DirectGatherStatus::FallbackDirect;
        }

        // Step 3b: Partition-local `ps` gather (each partition <= 1-2 MiB -> L3-resident!)
        let part_ptr = self.part_probes.as_ptr();
        let ranges_ptr = self.ranges.as_ptr();
        let dst_off_ptr = self.dst_off.as_ptr();
        let g_vec = P::gather_vec(self);
        g_vec.clear();
        g_vec.reserve(total_hits as usize);
        let g_ptr = g_vec.as_mut_ptr();

        for p in 0..256 {
            let p_lo = part_off[p];
            let p_hi = part_off[p + 1];
            if p_lo == p_hi {
                continue;
            }
            let pf_init = (p_lo + PF_DIST).min(p_hi);
            for i in p_lo..pf_init {
                let orig = ((unsafe { *part_ptr.add(i) } >> 2) & 0x3_FFFF) as usize;
                let r = unsafe { *ranges_ptr.add(orig) };
                let lo = r as u32 as usize;
                let hi = (r >> 32) as u32 as usize;
                if lo < hi {
                    unsafe { ps_ptr.prefetch_at(lo) };
                }
            }
            for i in p_lo..p_hi {
                if i + PF_DIST < p_hi {
                    let norig = ((unsafe { *part_ptr.add(i + PF_DIST) } >> 2) & 0x3_FFFF) as usize;
                    let nr = unsafe { *ranges_ptr.add(norig) };
                    let nlo = nr as u32 as usize;
                    let nhi = (nr >> 32) as u32 as usize;
                    if nlo < nhi {
                        unsafe { ps_ptr.prefetch_at(nlo) };
                    }
                }
                let orig = ((unsafe { *part_ptr.add(i) } >> 2) & 0x3_FFFF) as usize;
                let r = unsafe { *ranges_ptr.add(orig) };
                let lo = r as u32 as usize;
                let hi = (r >> 32) as u32 as usize;
                if lo == hi {
                    continue;
                }
                let total = hi - lo;
                let mut dst = unsafe { *dst_off_ptr.add(orig) } as usize;
                if total <= max_rep {
                    for idx in lo..hi {
                        unsafe { *g_ptr.add(dst) = ps_ptr.raw_at(idx) };
                        dst += 1;
                    }
                } else {
                    let step = (total / max_rep).max(1);
                    let mut idx = lo;
                    while idx < hi {
                        unsafe { *g_ptr.add(dst) = ps_ptr.raw_at(idx) };
                        dst += 1;
                        idx += step;
                    }
                }
            }
        }
        // Safety: every disjoint destination slice `[dst_off[orig]..dst_off[orig+1])` covering
        // `0..total_hits` was written above.
        unsafe { g_vec.set_len(total_hits as usize) };

        DirectGatherStatus::Gathered
    }
}

#[inline]
fn use_cpu_l2_part(offsets_len: usize, has_unique_bm: bool, is_transitions: bool) -> bool {
    if has_unique_bm {
        return false;
    }
    if let Ok(v) = std::env::var("GECKO_CPU_L2_PART") {
        let s = v.trim();
        if s == "0" || s.eq_ignore_ascii_case("false") || s.eq_ignore_ascii_case("off") {
            return false;
        }
        if s == "1" || s.eq_ignore_ascii_case("true") || s.eq_ignore_ascii_case("on") {
            return true;
        }
    }
    // Activate by default on high-density T=1 DirectCsr probing (13x probes/bp -> strong L2/L3
    // cache-line reuse across 256 partitions) when `offsets` >= 16 MiB (e.g. w12s18 = 64 MiB).
    // Low-density T=0 (1 probe/bp) stays on direct 64-wide prefetched streaming (override via
    // `GECKO_CPU_L2_PART=1`).
    is_transitions && offsets_len * std::mem::size_of::<u32>() >= 16 * 1024 * 1024
}

/// Typed `pos_strand` slice abstraction so `flush_hash` / `flush_direct` monomorphize once over
/// `u32` vs `u64` instead of matching on [`PosStrandVec`] per raw hit.
trait PsRead: Copy {
    type Raw: Copy + Default;
    unsafe fn raw_at(self, idx: usize) -> Self::Raw;
    unsafe fn unpack_at(self, idx: usize) -> (u64, u8);
    unsafe fn prefetch_at(self, idx: usize);
    fn gather_vec(scratch: &mut DirectPartScratch) -> &mut Vec<Self::Raw>;
    fn slice_as_ptr(scratch: &DirectPartScratch) -> Self;
}

impl PsRead for *const u32 {
    type Raw = u32;

    #[inline(always)]
    unsafe fn raw_at(self, idx: usize) -> u32 {
        unsafe { *self.add(idx) }
    }

    #[inline(always)]
    unsafe fn unpack_at(self, idx: usize) -> (u64, u8) {
        let raw = unsafe { *self.add(idx) };
        ((raw >> 1) as u64, (raw & 1) as u8)
    }

    #[inline(always)]
    unsafe fn prefetch_at(self, idx: usize) {
        prefetch_t2(unsafe { self.add(idx) });
    }

    #[inline(always)]
    fn gather_vec(scratch: &mut DirectPartScratch) -> &mut Vec<u32> {
        &mut scratch.gathered_u32
    }

    #[inline(always)]
    fn slice_as_ptr(scratch: &DirectPartScratch) -> *const u32 {
        scratch.gathered_u32.as_ptr()
    }
}

impl PsRead for *const u64 {
    type Raw = u64;

    #[inline(always)]
    unsafe fn raw_at(self, idx: usize) -> u64 {
        unsafe { *self.add(idx) }
    }

    #[inline(always)]
    unsafe fn unpack_at(self, idx: usize) -> (u64, u8) {
        let raw = unsafe { *self.add(idx) };
        (raw >> 1, (raw & 1) as u8)
    }

    #[inline(always)]
    unsafe fn prefetch_at(self, idx: usize) {
        prefetch_t2(unsafe { self.add(idx) });
    }

    #[inline(always)]
    fn gather_vec(scratch: &mut DirectPartScratch) -> &mut Vec<u64> {
        &mut scratch.gathered_u64
    }

    #[inline(always)]
    fn slice_as_ptr(scratch: &DirectPartScratch) -> *const u64 {
        scratch.gathered_u64.as_ptr()
    }
}

trait PsSlice: Copy + Send + Sync {
    type Ptr: PsRead;
    fn as_ps_ptr(self) -> Self::Ptr;
}

impl PsSlice for &[u32] {
    type Ptr = *const u32;
    #[inline(always)]
    fn as_ps_ptr(self) -> *const u32 {
        self.as_ptr()
    }
}

impl PsSlice for &[u64] {
    type Ptr = *const u64;
    #[inline(always)]
    fn as_ps_ptr(self) -> *const u64 {
        self.as_ptr()
    }
}

/// Compact 32-byte batch item storing query metadata, 32-bit hash tag, Bloom block index, and
/// in-place bucket / hit range `[start, end)` across all prefetch stages.
#[derive(Clone, Copy, Default)]
#[repr(C)]
struct QueryItem {
    pos_x: u64,
    b_idx: u32,
    tag: u32,
    start: u32,
    end: u32,
    bloom_blk: u32,
    /// `0` = forward canonical (`kf < kr`), `1` = revcomp canonical (`kr < kf`), `2` = palindrome (`kf == kr`).
    q_kind: u8,
}
const _: () = assert!(std::mem::size_of::<QueryItem>() == 32);

/// Compact 16-byte uncovered miss queued in Stage 3b and drained in Stage 3c.
/// Bit 63 of `pos_y_rev` encodes `is_rev` (`0` = forward `reference`, `1` = `rev_ref`).
#[derive(Clone, Copy, Default)]
#[repr(C)]
struct MissItem {
    pos_x: u64,
    pos_y_rev: u64,
}
const _: () = assert!(std::mem::size_of::<MissItem>() == 16);

struct WorkerState<'a, C: DiagPairOps> {
    fwd_cache: StrandDiagCache<C>,
    rev_cache: Option<StrandDiagCache<C>>,
    fwd_trans_cache: TransDiagCache<C::TransPair>,
    rev_trans_cache: Option<TransDiagCache<C::TransPair>>,
    fwd_two_hit: Option<TwoHitTable<C::TwoHitSlot>>,
    rev_two_hit: Option<TwoHitTable<C::TwoHitSlot>>,
    two_hit_window: u32,
    active_ring: ActiveDiagRing,
    has_unique_bm: bool,
    spaced_prefix_nonneg: bool,
    weighted_lut: Option<&'a WeightedByteStepLut>,
    skip_scratch: SkipScratch,
    part_scratch: DirectPartScratch,
    last_chunk_end: usize,
    sp_x_cursor: usize,
    fragments: Vec<Fragment>,
    coverage: Option<CoverageMatrix>,
    word_matches: u64,
    raw_hits: u64,
    hits_used: u64,
    bypass_hits: u64,
    bloom_rejected: u64,
    fast_rejects: u64,
    two_hit_dropped: u64,
    prof_enabled: bool,
    chunk_ns: u64,
    drain_ns: u64,
    slow_ext_ns: u64,
    slow_hits: u64,
}

impl<'a, C: DiagPairOps> WorkerState<'a, C> {
    #[allow(clippy::too_many_arguments)]
    fn new(
        compare_reverse: bool,
        collect_coverage: bool,
        has_unique_bm: bool,
        spaced_prefix_nonneg: bool,
        two_hit_window: Option<u32>,
        max_transitions: u8,
        weighted_lut: Option<&'a WeightedByteStepLut>,
    ) -> Self {
        let th_win = two_hit_window.unwrap_or(0);
        let (fwd_cache, rev_cache, fwd_trans_cache, rev_trans_cache) = if max_transitions == 0 {
            (
                StrandDiagCache::new(),
                compare_reverse.then(StrandDiagCache::new),
                TransDiagCache::empty(),
                None,
            )
        } else {
            (
                StrandDiagCache::empty(),
                None,
                TransDiagCache::new(),
                compare_reverse.then(TransDiagCache::new),
            )
        };
        Self {
            fwd_cache,
            rev_cache,
            fwd_trans_cache,
            rev_trans_cache,
            fwd_two_hit: if th_win > 0 {
                Some(TwoHitTable::new())
            } else {
                None
            },
            rev_two_hit: if th_win > 0 && compare_reverse {
                Some(TwoHitTable::new())
            } else {
                None
            },
            two_hit_window: th_win,
            active_ring: ActiveDiagRing::new(),
            has_unique_bm,
            spaced_prefix_nonneg,
            weighted_lut,
            skip_scratch: SkipScratch::default(),
            part_scratch: DirectPartScratch::default(),
            last_chunk_end: 0,
            sp_x_cursor: 0,
            fragments: Vec::new(),
            coverage: if collect_coverage {
                Some(CoverageMatrix::new())
            } else {
                None
            },
            word_matches: 0,
            raw_hits: 0,
            hits_used: 0,
            bypass_hits: 0,
            bloom_rejected: 0,
            fast_rejects: 0,
            two_hit_dropped: 0,
            prof_enabled: profile_enabled(),
            chunk_ns: 0,
            drain_ns: 0,
            slow_ext_ns: 0,
            slow_hits: 0,
        }
    }

    /// Advance the monotonic `query.seq.special_runs` cursor so `sp_x[..cursor].end <= pos_x`.
    #[inline(always)]
    fn sp_x_cursor_for(&mut self, sp_x: &[(u64, u64)], pos_x: u64) -> usize {
        let mut c = self.sp_x_cursor;
        while c < sp_x.len() && unsafe { sp_x.get_unchecked(c).1 } <= pos_x {
            c += 1;
        }
        self.sp_x_cursor = c;
        c
    }
}

/// Runtime ISA tier selected once per comparison.
#[derive(Clone, Copy)]
enum IsaTier {
    #[cfg(target_arch = "x86_64")]
    Avx2Bmi2Popcnt,
    #[cfg(target_arch = "x86_64")]
    Avx2Popcnt,
    Portable,
}

/// Execute the streaming canonical-index comparison over `query` against a pre-built [`RefIndex`],
/// populating the `.MAT` [`CoverageMatrix`].
pub fn compare_streaming(
    query: &Genome,
    reference: &Genome,
    ref_index: &RefIndex,
    rev_ref: Option<&Genome>,
    config: &CompareConfig,
) -> Result<CompareResult> {
    compare_streaming_with_coverage(query, reference, ref_index, rev_ref, config, true)
}

/// Execute the streaming comparison over `query` against a pre-built [`RefIndex`] with optional
/// `.MAT` [`CoverageMatrix`] collection (`collect_coverage = false` skips per-worker 800 KiB
/// matrix allocations and rejected-hit FP64 similarity divisions while keeping fragments and
/// stats 100% bit-identical).
pub fn compare_streaming_with_coverage(
    query: &Genome,
    reference: &Genome,
    ref_index: &RefIndex,
    rev_ref: Option<&Genome>,
    config: &CompareConfig,
    collect_coverage: bool,
) -> Result<CompareResult> {
    config.validate()?;

    let compare_reverse = config.compare_reverse && rev_ref.is_some();
    if ref_index.forward_only && compare_reverse {
        return Err(GeckoError::InvalidParameter(
            "forward-only RefIndex cannot be queried with compare_reverse=true".into(),
        ));
    }

    let wl = config.word_length;
    if query.seq.len < wl || ref_index.kept_entries == 0 {
        return Ok(CompareResult {
            fragments: Vec::new(),
            coverage: CoverageMatrix::new(),
            stats: CompareStats::default(),
        });
    }

    let use_compact_diag =
        query.seq.len <= COMPACT_DIAG_MAX_LEN && reference.seq.len <= COMPACT_DIAG_MAX_LEN;

    match (ref_index.pos_strand_vec(), use_compact_diag) {
        (PosStrandVec::U32(v), true) => compare_streaming_typed::<&[u32], DiagPair32>(
            query,
            reference,
            ref_index,
            v.as_slice(),
            rev_ref,
            config,
            compare_reverse,
            collect_coverage,
        ),
        (PosStrandVec::U32(v), false) => compare_streaming_typed::<&[u32], DiagPair64>(
            query,
            reference,
            ref_index,
            v.as_slice(),
            rev_ref,
            config,
            compare_reverse,
            collect_coverage,
        ),
        (PosStrandVec::U64(v), _) => compare_streaming_typed::<&[u64], DiagPair64>(
            query,
            reference,
            ref_index,
            v.as_slice(),
            rev_ref,
            config,
            compare_reverse,
            collect_coverage,
        ),
    }
}

#[allow(clippy::too_many_arguments)]
fn compare_streaming_typed<PS: PsSlice, C: DiagPairOps>(
    query: &Genome,
    reference: &Genome,
    ref_index: &RefIndex,
    ps_slice: PS,
    rev_ref: Option<&Genome>,
    config: &CompareConfig,
    compare_reverse: bool,
    collect_coverage: bool,
) -> Result<CompareResult> {
    let wl = config.word_length;
    let isa = {
        #[cfg(target_arch = "x86_64")]
        {
            if has_avx2() && has_popcnt() {
                if has_bmi2() {
                    IsaTier::Avx2Bmi2Popcnt
                } else {
                    IsaTier::Avx2Popcnt
                }
            } else {
                IsaTier::Portable
            }
        }
        #[cfg(not(target_arch = "x86_64"))]
        {
            let _ = (has_avx2(), has_bmi2(), has_popcnt());
            IsaTier::Portable
        }
    };

    let mask = if wl == 32 {
        u64::MAX
    } else {
        (1u64 << (2 * wl)) - 1
    };
    let rc_shift = (2 * (wl - 1)) as u32;
    let ny = reference.seq.len as u64;

    let max_transitions = config.max_transitions;
    let inexact_seed = ref_index.spaced_mask.is_some() || max_transitions > 0;
    let fwd_opts = ExtendOptions {
        min_length: config.min_length,
        min_similarity: config.min_similarity,
        word_length: wl,
        fixed_length: config.fixed_length,
        strand: 'f',
        scoring: config.scoring,
        spaced_seed: inexact_seed,
    };
    let rev_opts = ExtendOptions {
        strand: 'r',
        ..fwd_opts
    };

    let max_starts = query.seq.len - wl + 1;
    let mut chunks = Vec::with_capacity(max_starts.div_ceil(QUERY_CHUNK_BYTES));
    let mut s = 0usize;
    while s < max_starts {
        let e = (s + QUERY_CHUNK_BYTES).min(max_starts);
        chunks.push((s, e));
        s = e;
    }

    let has_unique_bm = !ref_index.unique_bm.is_empty() && max_transitions == 0;
    let spaced_prefix_nonneg = if max_transitions > 0 {
        false
    } else if let Some(seed_mask) = ref_index.spaced_mask {
        let worst_pen = config
            .scoring
            .mismatch_penalty
            .max(config.scoring.transition_penalty);
        let mut s = 0i64;
        let mut ok = true;
        for i in 0..wl {
            if ((seed_mask >> (2 * i)) & 3) != 0 {
                s += config.scoring.match_score;
            } else {
                s -= worst_pen;
            }
            if s < 0 {
                ok = false;
                break;
            }
        }
        ok
    } else {
        true
    };
    let two_hit_window = config.two_hit_window;
    let weighted_lut = WeightedByteStepLut::for_weighted(config.scoring);
    let weighted_lut_ref = weighted_lut.as_ref();
    let t_query = Instant::now();
    let worker_results: Vec<WorkerState<'_, C>> = chunks
        .into_par_iter()
        .fold(
            || {
                WorkerState::<C>::new(
                    compare_reverse,
                    collect_coverage,
                    has_unique_bm,
                    spaced_prefix_nonneg,
                    two_hit_window,
                    max_transitions,
                    weighted_lut_ref,
                )
            },
            |mut state, (chunk_start, chunk_end)| {
                if chunk_start < state.last_chunk_end {
                    if !state.fwd_cache.pairs.is_empty() {
                        state.fwd_cache.clear();
                    }
                    if let Some(rc) = state.rev_cache.as_mut() {
                        rc.clear();
                    }
                    if !state.fwd_trans_cache.pairs.is_empty() {
                        state.fwd_trans_cache.clear();
                    }
                    if let Some(rtc) = state.rev_trans_cache.as_mut() {
                        rtc.clear();
                    }
                    if let Some(ft) = state.fwd_two_hit.as_mut() {
                        ft.clear();
                    }
                    if let Some(rt) = state.rev_two_hit.as_mut() {
                        rt.clear();
                    }
                    state.active_ring.clear();
                    state.sp_x_cursor = if query.seq.special_runs.is_empty() {
                        0
                    } else {
                        query
                            .seq
                            .special_runs
                            .partition_point(|&(_, e)| e <= chunk_start as u64)
                    };
                } else if state.last_chunk_end == 0 && chunk_start > 0 {
                    state.sp_x_cursor = if query.seq.special_runs.is_empty() {
                        0
                    } else {
                        query
                            .seq
                            .special_runs
                            .partition_point(|&(_, e)| e <= chunk_start as u64)
                    };
                }

                let t_chunk = state.prof_enabled.then(Instant::now);
                if max_transitions == 0 {
                    scan_query_chunk(
                        query,
                        reference,
                        rev_ref,
                        ref_index,
                        ps_slice,
                        chunk_start,
                        chunk_end,
                        wl,
                        ny,
                        mask,
                        rc_shift,
                        config.soft_mask,
                        config.max_rep.max(1),
                        fwd_opts,
                        rev_opts,
                        isa,
                        &mut state,
                    );
                } else {
                    scan_query_chunk_transitions(
                        query,
                        reference,
                        rev_ref,
                        ref_index,
                        ps_slice,
                        chunk_start,
                        chunk_end,
                        wl,
                        ny,
                        mask,
                        rc_shift,
                        config.soft_mask,
                        config.max_rep.max(1),
                        fwd_opts,
                        rev_opts,
                        isa,
                        &mut state,
                    );
                }
                if let Some(tc) = t_chunk {
                    state.chunk_ns += tc.elapsed().as_nanos() as u64;
                }

                state.last_chunk_end = chunk_end;
                state
            },
        )
        .collect();
    let query_secs = t_query.elapsed().as_secs_f64();
    let t_dedup = Instant::now();

    let total_frags: usize = worker_results.iter().map(|w| w.fragments.len()).sum();
    let mut fragments = Vec::with_capacity(total_frags);
    let mut coverage = CoverageMatrix::new();
    let mut stats = CompareStats::default();
    let mut bypass_hits = 0u64;
    let mut bloom_rejected = 0u64;
    let mut fast_rejects = 0u64;
    let mut two_hit_dropped = 0u64;
    let mut chunk_ns = 0u64;
    let mut drain_ns = 0u64;
    let mut slow_ext_ns = 0u64;
    let mut slow_hits = 0u64;

    for mut w in worker_results {
        stats.word_matches += w.word_matches;
        stats.raw_hits += w.raw_hits;
        stats.hits_used += w.hits_used;
        bypass_hits += w.bypass_hits;
        bloom_rejected += w.bloom_rejected;
        fast_rejects += w.fast_rejects;
        two_hit_dropped += w.two_hit_dropped;
        chunk_ns += w.chunk_ns;
        drain_ns += w.drain_ns;
        slow_ext_ns += w.slow_ext_ns;
        slow_hits += w.slow_hits;
        if let Some(cov) = w.coverage.as_ref() {
            coverage.merge_from(cov);
        }
        fragments.append(&mut w.fragments);
    }
    stats.filtered_hits = stats.hits_used;

    dedup_fragments(&mut fragments);

    for f in &fragments {
        if f.strand == 'f' {
            stats.forward_fragments += 1;
        } else {
            stats.reverse_fragments += 1;
        }
    }
    let dedup_secs = t_dedup.elapsed().as_secs_f64();

    if profile_enabled() {
        let kind_label = match &ref_index.kind {
            RefIndexKind::DirectCsr { .. } => "DirectCsr",
            RefIndexKind::HashCsr { .. } => "HashCsr",
        };
        let query_ms = query_secs * 1e3;
        let probe_ns = chunk_ns.saturating_sub(drain_ns);
        let fast_rej_ns = drain_ns.saturating_sub(slow_ext_ns);
        let scale = if chunk_ns > 0 {
            query_ms / (chunk_ns as f64 * 1e-6)
        } else {
            1.0
        };
        let probe_ms = (probe_ns as f64 * 1e-6) * scale;
        let fast_rej_ms = (fast_rej_ns as f64 * 1e-6) * scale;
        let slow_ext_ms = (slow_ext_ns as f64 * 1e-6) * scale;
        eprintln!(
            "[GECKO_PROFILE] stream_query kind={} k={} parts=[{}..{}) kept_entries={} word_matches={} raw_hits={} hits_used={} slow_hits={} frags={} bypass={} bloom_reject={} fast_reject={} two_hit_drop={} query_ms={:.2} (probe_ms={:.2} fast_rej_ms={:.2} slow_ext_ms={:.2}) dedup_ms={:.2}",
            kind_label,
            wl,
            ref_index.part_start,
            ref_index.part_end,
            ref_index.kept_entries,
            stats.word_matches,
            stats.raw_hits,
            stats.hits_used,
            slow_hits,
            fragments.len(),
            bypass_hits,
            bloom_rejected,
            fast_rejects,
            two_hit_dropped,
            query_ms,
            probe_ms,
            fast_rej_ms,
            slow_ext_ms,
            dedup_secs * 1e3,
        );
    }

    Ok(CompareResult {
        fragments,
        coverage,
        stats,
    })
}

/// Inline AVX2 8-wide sorted `u32` tag probe expanded directly inside `flush_hash`'s Stage 3a
/// loop. For `len <= 8` (~98% of all buckets), executes a single branchless 256-bit load +
/// `vpcmpeqd` + `vmovmskps` + length mask with ZERO `vzeroupper` transitions.
#[cfg(target_arch = "x86_64")]
macro_rules! probe_bucket_avx2_inline {
    ($tags:expr, $tags_ptr:expr, $start:expr, $end:expr, $tag:expr) => {{
        use core::arch::x86_64::*;

        let start = $start;
        let end = $end;
        let tag = $tag;
        let len = end - start;
        let ptr = $tags_ptr;
        'probe: {
            if len <= 8 {
                let vtag = _mm256_set1_epi32(tag as i32);
                let vcand = unsafe { _mm256_loadu_si256(ptr.add(start) as *const __m256i) };
                let cmp = _mm256_cmpeq_epi32(vcand, vtag);
                let valid_mask = (1u32 << len) - 1;
                let mask = (_mm256_movemask_ps(_mm256_castsi256_ps(cmp)) as u32) & valid_mask;
                if mask == 0 {
                    break 'probe (start, start);
                }
                let lo = start + mask.trailing_zeros() as usize;
                let hi = start + (32 - mask.leading_zeros()) as usize;
                break 'probe (lo, hi);
            }
            if len <= 32 {
                let vtag = _mm256_set1_epi32(tag as i32);
                let mut j = start;
                while j + 8 <= end {
                    let vcand = unsafe { _mm256_loadu_si256(ptr.add(j) as *const __m256i) };
                    let cmp = _mm256_cmpeq_epi32(vcand, vtag);
                    let mask = _mm256_movemask_ps(_mm256_castsi256_ps(cmp)) as u32;
                    if mask != 0 {
                        let lo = j + mask.trailing_zeros() as usize;
                        if (mask & 0x80) == 0 {
                            let hi = j + (32 - mask.leading_zeros()) as usize;
                            break 'probe (lo, hi);
                        }
                        let mut hi = j + 8;
                        while hi < end && unsafe { *ptr.add(hi) } == tag {
                            hi += 1;
                        }
                        break 'probe (lo, hi);
                    }
                    if unsafe { *ptr.add(j + 7) } > tag {
                        break 'probe (start, start);
                    }
                    j += 8;
                }
                let rem = end - j;
                if rem > 0 {
                    let vcand = unsafe { _mm256_loadu_si256(ptr.add(j) as *const __m256i) };
                    let cmp = _mm256_cmpeq_epi32(vcand, vtag);
                    let valid_mask = (1u32 << rem) - 1;
                    let mask = (_mm256_movemask_ps(_mm256_castsi256_ps(cmp)) as u32) & valid_mask;
                    if mask != 0 {
                        let lo = j + mask.trailing_zeros() as usize;
                        let hi = j + (32 - mask.leading_zeros()) as usize;
                        break 'probe (lo, hi);
                    }
                }
                break 'probe (start, start);
            }
            probe_bucket_binary_u32($tags, start, end, tag)
        }
    }};
}

macro_rules! probe_bucket_scalar_inline {
    ($tags:expr, $_tags_ptr:expr, $start:expr, $end:expr, $tag:expr) => {
        probe_sorted_tags_scalar($tags, $start, $end, $tag)
    };
}

/// Const-specialized Stage-1 Blocked Bloom batch filter (W3-F5).
#[inline(always)]
unsafe fn filter_bloom_batch_const<const K_H: usize>(
    bloom: &BlockedBloom,
    batch: &[QueryItem],
    off_ptr: *const u32,
    survivors: &mut [u8; BATCH_SIZE],
) -> usize {
    let mut ns = 0usize;
    for (i, item) in batch.iter().enumerate() {
        if unsafe { bloom.contains_unchecked_const::<K_H>(item.bloom_blk as usize, item.tag) } {
            prefetch_t2(unsafe { off_ptr.add(item.b_idx as usize) });
            unsafe { *survivors.get_unchecked_mut(ns) = i as u8 };
            ns += 1;
        }
    }
    ns
}

#[cold]
#[inline(never)]
unsafe fn filter_bloom_batch_rare(
    bloom: &BlockedBloom,
    batch: &[QueryItem],
    off_ptr: *const u32,
    survivors: &mut [u8; BATCH_SIZE],
) -> usize {
    match bloom.k_h {
        3 => unsafe { filter_bloom_batch_const::<3>(bloom, batch, off_ptr, survivors) },
        2 => unsafe { filter_bloom_batch_const::<2>(bloom, batch, off_ptr, survivors) },
        1 => unsafe { filter_bloom_batch_const::<1>(bloom, batch, off_ptr, survivors) },
        7 => unsafe { filter_bloom_batch_const::<7>(bloom, batch, off_ptr, survivors) },
        _ => unsafe { filter_bloom_batch_const::<8>(bloom, batch, off_ptr, survivors) },
    }
}

/// Dispatch `bloom.k_h` ONCE per 64-item batch: common `k_h in {4, 6, 5}` run inline with
/// direct branches (`0 Bi` — zero indirect jumps!) and straight-line unrolled `contains_unchecked_const`.
#[inline(always)]
unsafe fn filter_bloom_batch(
    bloom: &BlockedBloom,
    batch: &[QueryItem],
    off_ptr: *const u32,
    survivors: &mut [u8; BATCH_SIZE],
) -> usize {
    let kh = bloom.k_h;
    if kh == 4 {
        unsafe { filter_bloom_batch_const::<4>(bloom, batch, off_ptr, survivors) }
    } else if kh == 6 {
        unsafe { filter_bloom_batch_const::<6>(bloom, batch, off_ptr, survivors) }
    } else if kh == 5 {
        unsafe { filter_bloom_batch_const::<5>(bloom, batch, off_ptr, survivors) }
    } else {
        unsafe { filter_bloom_batch_rare(bloom, batch, off_ptr, survivors) }
    }
}

/// Generate a complete chunk scanner + 5-stage Bloom/CSR prefetched batch flusher + zero-`vzeroupper`
/// pure-scalar Stage-3c miss drainer + cold AVX2 slow extension handler.
macro_rules! impl_stream_tier {
    (
        $scan_hash:ident,
        $scan_direct:ident,
        $flush_hash:ident,
        $flush_direct:ident,
        $drain_misses:ident,
        $miss_slow:ident,
        [$($hash_attr:meta),*],
        [$($scalar_attr:meta),*],
        $probe_macro:ident,
        $pack_mm32:ident,
        $compact_spaced:ident,
        $extend_call:expr
    ) => {
        $(#[$hash_attr])*
        #[allow(clippy::too_many_arguments)]
        unsafe fn $scan_hash<
            const WL32: bool,
            const PART_FILTER: bool,
            const SPACED: bool,
            const FWD_ONLY: bool,
            P: PsRead,
            C: DiagPairOps,
        >(
            query: &Genome,
            reference: &Genome,
            rev_ref: Option<&Genome>,
            offsets: &[u32],
            tags: &[u32],
            ps_ptr: P,
            bloom: Option<&BlockedBloom>,
            unique_bm: &[u64],
            sub_bits: u32,
            hash_shift: u32,
            part_start: u32,
            part_end: u32,
            chunk_start: usize,
            chunk_end: usize,
            wl: usize,
            ny: u64,
            mask: u64,
            seed_mask: u64,
            rc_shift: u32,
            soft_mask: bool,
            max_rep: usize,
            fwd_opts: ExtendOptions,
            rev_opts: ExtendOptions,
            state: &mut WorkerState<'_, C>,
        ) {
            let seq_x = &query.seq;
            let seq_y = &reference.seq;
            let rev_seq_y = rev_ref.map(|r| &r.seq);
            let max_y_start = ny - wl as u64;
            let scan_end = (chunk_end + wl - 1).min(seq_x.len);
            let part_bucket_base = part_start << (56 - hash_shift);
            let bloom_shift = bloom.map_or(56u32, |b| b.block_shift);
            let bloom_base = bloom.map_or(0u32, |b| part_start << b.sub_bits);
            let mut batch = [QueryItem::default(); BATCH_SIZE];
            let mut batch_len = 0usize;

            seq_x.for_each_valid_run(chunk_start, scan_end, soft_mask, |rs, re| {
                if re - rs < wl {
                    return;
                }
                let mut kf = 0u64;
                let mut kr = 0u64;
                let mut idx = rs;
                let prime_end = rs + wl - 1;
                while idx < prime_end {
                    let w_idx = idx >> 5;
                    let lane = idx & 31;
                    let avail = (32 - lane).min(prime_end - idx);
                    let mut word = unsafe { *seq_x.bits.get_unchecked(w_idx) } >> (lane << 1);
                    for _ in 0..avail {
                        let b = word & 3;
                        word >>= 2;
                        kf = if WL32 { (kf << 2) | b } else { ((kf << 2) | b) & mask };
                        if !FWD_ONLY {
                            kr = (kr >> 2) | ((b ^ 3) << if WL32 { 62 } else { rc_shift });
                        }
                    }
                    idx += avail;
                }

                while idx < re {
                    let w_idx = idx >> 5;
                    let lane = idx & 31;
                    let avail = (32 - lane).min(re - idx);
                    let mut word = unsafe { *seq_x.bits.get_unchecked(w_idx) } >> (lane << 1);
                    let start_pos = (idx + 1 - wl) as u64;
                    for pos_x in start_pos..start_pos + avail as u64 {
                        let b = word & 3;
                        word >>= 2;
                        kf = if WL32 { (kf << 2) | b } else { ((kf << 2) | b) & mask };
                        if !FWD_ONLY {
                            kr = (kr >> 2) | ((b ^ 3) << if WL32 { 62 } else { rc_shift });
                        }
                        if unsafe {
                            try_active_diag_bypass::<true, C>(
                                pos_x,
                                seq_x,
                                seq_y,
                                rev_seq_y,
                                unique_bm,
                                max_y_start,
                                seed_mask,
                                state,
                            )
                        } {
                            continue;
                        }
                        let (canon, q_kind) = if FWD_ONLY {
                            let sf = if SPACED { kf & seed_mask } else { kf };
                            (sf, 0u8)
                        } else {
                            let (sf, sr) = if SPACED {
                                (kf & seed_mask, kr & seed_mask)
                            } else {
                                (kf, kr)
                            };
                            if sf < sr {
                                (sf, 0u8)
                            } else if sr < sf {
                                (sr, 1u8)
                            } else {
                                (sf, 2u8)
                            }
                        };
                        let h = fmix64(canon);
                        if PART_FILTER {
                            let p = (h >> 56) as u32;
                            if p < part_start || p >= part_end {
                                continue;
                            }
                        }
                        let b_global = (h >> hash_shift) as u32;
                        let b_bucket = if PART_FILTER {
                            b_global - part_bucket_base
                        } else {
                            b_global
                        };
                        let b_idx = b_bucket + (b_bucket >> sub_bits);
                        let bloom_blk = if PART_FILTER {
                            ((h >> bloom_shift) as u32) - bloom_base
                        } else {
                            (h >> bloom_shift) as u32
                        };
                        unsafe {
                            *batch.get_unchecked_mut(batch_len) = QueryItem {
                                pos_x,
                                b_idx,
                                tag: h as u32,
                                start: 0,
                                end: 0,
                                bloom_blk,
                                q_kind,
                            };
                        }
                        batch_len += 1;
                        if batch_len == BATCH_SIZE {
                            unsafe {
                                $flush_hash::<FWD_ONLY, P, C>(
                                    &mut batch[..BATCH_SIZE],
                                    query,
                                    reference,
                                    rev_ref,
                                    offsets,
                                    tags,
                                    ps_ptr,
                                    bloom,
                                    wl as u64,
                                    seed_mask,
                                    ny,
                                    max_rep,
                                    fwd_opts,
                                    rev_opts,
                                    state,
                                );
                            }
                            batch_len = 0;
                        }
                    }
                    idx += avail;
                }
            });

            if batch_len > 0 {
                unsafe {
                    $flush_hash::<FWD_ONLY, P, C>(
                        &mut batch[..batch_len],
                        query,
                        reference,
                        rev_ref,
                        offsets,
                        tags,
                        ps_ptr,
                        bloom,
                        wl as u64,
                        seed_mask,
                        ny,
                        max_rep,
                        fwd_opts,
                        rev_opts,
                        state,
                    );
                }
            }
        }

        $(#[$scalar_attr])*
        #[allow(clippy::too_many_arguments)]
        unsafe fn $scan_direct<
            const PART_FILTER: bool,
            const SPACED: bool,
            const FWD_ONLY: bool,
            P: PsRead,
            C: DiagPairOps,
        >(
            query: &Genome,
            reference: &Genome,
            rev_ref: Option<&Genome>,
            offsets: &[u32],
            ps_ptr: P,
            unique_bm: &[u64],
            sub_bits: u32,
            part_start: u32,
            part_end: u32,
            chunk_start: usize,
            chunk_end: usize,
            wl: usize,
            ny: u64,
            mask: u64,
            seed_mask: u64,
            pext_plan: SpacedPextPlan,
            rc_shift: u32,
            soft_mask: bool,
            max_rep: usize,
            fwd_opts: ExtendOptions,
            rev_opts: ExtendOptions,
            state: &mut WorkerState<'_, C>,
        ) {
            let seq_x = &query.seq;
            let seq_y = &reference.seq;
            let rev_seq_y = rev_ref.map(|r| &r.seq);
            let max_y_start = ny - wl as u64;
            let scan_end = (chunk_end + wl - 1).min(seq_x.len);
            let part_bucket_base = part_start << sub_bits;
            let mut batch = [QueryItem::default(); BATCH_SIZE];
            let mut batch_len = 0usize;
            let use_l2_part = use_cpu_l2_part(offsets.len(), !unique_bm.is_empty(), false);
            if use_l2_part {
                state.part_scratch.clear_batch();
            }

            macro_rules! flush_part_direct_t0 {
                () => {{
                    let mut scratch = std::mem::take(&mut state.part_scratch);
                    let n = scratch.len();
                    let status = unsafe { scratch.gather(offsets, ps_ptr, max_rep) };
                    match status {
                        DirectGatherStatus::Empty => {}
                        DirectGatherStatus::Gathered => {
                            let g_ps = P::slice_as_ptr(&scratch);
                            let dst_off = &scratch.dst_off;
                            let mut i = 0usize;
                            while i < n {
                                let k = (n - i).min(BATCH_SIZE);
                                for j in 0..k {
                                    let idx = i + j;
                                    let entry = unsafe { *scratch.raw_probes.get_unchecked(idx) };
                                    unsafe {
                                        *batch.get_unchecked_mut(j) = QueryItem {
                                            pos_x: *scratch.pos_x.get_unchecked(idx),
                                            b_idx: idx as u32,
                                            tag: 0,
                                            start: 0,
                                            end: 0,
                                            bloom_blk: 0,
                                            q_kind: (entry & 3) as u8,
                                        };
                                    }
                                }
                                if state.two_hit_window == 0 {
                                    unsafe {
                                        $flush_direct::<FWD_ONLY, false, P, C>(
                                            &mut batch[..k],
                                            query,
                                            reference,
                                            rev_ref,
                                            dst_off,
                                            g_ps,
                                            wl as u64,
                                            seed_mask,
                                            ny,
                                            usize::MAX,
                                            fwd_opts,
                                            rev_opts,
                                            state,
                                        );
                                    }
                                } else {
                                    unsafe {
                                        $flush_direct::<FWD_ONLY, true, P, C>(
                                            &mut batch[..k],
                                            query,
                                            reference,
                                            rev_ref,
                                            dst_off,
                                            g_ps,
                                            wl as u64,
                                            seed_mask,
                                            ny,
                                            usize::MAX,
                                            fwd_opts,
                                            rev_opts,
                                            state,
                                        );
                                    }
                                }
                                i += k;
                            }
                        }
                        DirectGatherStatus::FallbackDirect => {
                            let mut i = 0usize;
                            while i < n {
                                let k = (n - i).min(BATCH_SIZE);
                                for j in 0..k {
                                    let idx = i + j;
                                    let entry = unsafe { *scratch.raw_probes.get_unchecked(idx) };
                                    unsafe {
                                        *batch.get_unchecked_mut(j) = QueryItem {
                                            pos_x: *scratch.pos_x.get_unchecked(idx),
                                            b_idx: ((entry >> 20) & 0x3FF_FFFF) as u32,
                                            tag: 0,
                                            start: 0,
                                            end: 0,
                                            bloom_blk: 0,
                                            q_kind: (entry & 3) as u8,
                                        };
                                    }
                                }
                                if state.two_hit_window == 0 {
                                    unsafe {
                                        $flush_direct::<FWD_ONLY, false, P, C>(
                                            &mut batch[..k],
                                            query,
                                            reference,
                                            rev_ref,
                                            offsets,
                                            ps_ptr,
                                            wl as u64,
                                            seed_mask,
                                            ny,
                                            max_rep,
                                            fwd_opts,
                                            rev_opts,
                                            state,
                                        );
                                    }
                                } else {
                                    unsafe {
                                        $flush_direct::<FWD_ONLY, true, P, C>(
                                            &mut batch[..k],
                                            query,
                                            reference,
                                            rev_ref,
                                            offsets,
                                            ps_ptr,
                                            wl as u64,
                                            seed_mask,
                                            ny,
                                            max_rep,
                                            fwd_opts,
                                            rev_opts,
                                            state,
                                        );
                                    }
                                }
                                i += k;
                            }
                        }
                    }
                    scratch.clear_batch();
                    state.part_scratch = scratch;
                }};
            }

            seq_x.for_each_valid_run(chunk_start, scan_end, soft_mask, |rs, re| {
                if re - rs < wl {
                    return;
                }
                let mut kf = 0u64;
                let mut kr = 0u64;
                let mut idx = rs;
                let prime_end = rs + wl - 1;
                while idx < prime_end {
                    let w_idx = idx >> 5;
                    let lane = idx & 31;
                    let avail = (32 - lane).min(prime_end - idx);
                    let mut word = unsafe { *seq_x.bits.get_unchecked(w_idx) } >> (lane << 1);
                    for _ in 0..avail {
                        let b = word & 3;
                        word >>= 2;
                        kf = ((kf << 2) | b) & mask;
                        if !FWD_ONLY {
                            kr = (kr >> 2) | ((b ^ 3) << rc_shift);
                        }
                    }
                    idx += avail;
                }

                while idx < re {
                    let w_idx = idx >> 5;
                    let lane = idx & 31;
                    let avail = (32 - lane).min(re - idx);
                    let mut word = unsafe { *seq_x.bits.get_unchecked(w_idx) } >> (lane << 1);
                    let start_pos = (idx + 1 - wl) as u64;
                    for pos_x in start_pos..start_pos + avail as u64 {
                        let b = word & 3;
                        word >>= 2;
                        kf = ((kf << 2) | b) & mask;
                        if !FWD_ONLY {
                            kr = (kr >> 2) | ((b ^ 3) << rc_shift);
                        }
                        if unsafe {
                            try_active_diag_bypass::<false, C>(
                                pos_x,
                                seq_x,
                                seq_y,
                                rev_seq_y,
                                unique_bm,
                                max_y_start,
                                seed_mask,
                                state,
                            )
                        } {
                            continue;
                        }
                        let (canon, q_kind) = if FWD_ONLY {
                            let sf = if SPACED { kf & seed_mask } else { kf };
                            (sf, 0u8)
                        } else {
                            let (sf, sr) = if SPACED {
                                (kf & seed_mask, kr & seed_mask)
                            } else {
                                (kf, kr)
                            };
                            if sf < sr {
                                (sf, 0u8)
                            } else if sr < sf {
                                (sr, 1u8)
                            } else {
                                (sf, 2u8)
                            }
                        };
                        let b_global = if SPACED {
                            #[allow(unused_unsafe)]
                            unsafe {
                                $compact_spaced(canon, seed_mask, pext_plan)
                            }
                        } else {
                            canon as u32
                        };
                        if PART_FILTER {
                            let p = b_global >> sub_bits;
                            if p < part_start || p >= part_end {
                                continue;
                            }
                        }
                        let b_bucket = if PART_FILTER {
                            b_global - part_bucket_base
                        } else {
                            b_global
                        };
                        let b_part = (b_bucket >> sub_bits) as usize;
                        let b_idx = b_bucket + (b_bucket >> sub_bits);
                        if use_l2_part {
                            state.part_scratch.push(pos_x, b_idx, b_part, q_kind);
                            if state.part_scratch.len() == PART_BATCH_CAP {
                                flush_part_direct_t0!();
                            }
                        } else {
                            unsafe {
                                *batch.get_unchecked_mut(batch_len) = QueryItem {
                                    pos_x,
                                    b_idx,
                                    tag: 0,
                                    start: 0,
                                    end: 0,
                                    bloom_blk: 0,
                                    q_kind,
                                };
                            }
                            batch_len += 1;
                            if batch_len == BATCH_SIZE {
                                if state.two_hit_window == 0 {
                                    unsafe {
                                        $flush_direct::<FWD_ONLY, false, P, C>(
                                            &mut batch[..BATCH_SIZE],
                                            query,
                                            reference,
                                            rev_ref,
                                            offsets,
                                            ps_ptr,
                                            wl as u64,
                                            seed_mask,
                                            ny,
                                            max_rep,
                                            fwd_opts,
                                            rev_opts,
                                            state,
                                        );
                                    }
                                } else {
                                    unsafe {
                                        $flush_direct::<FWD_ONLY, true, P, C>(
                                            &mut batch[..BATCH_SIZE],
                                            query,
                                            reference,
                                            rev_ref,
                                            offsets,
                                            ps_ptr,
                                            wl as u64,
                                            seed_mask,
                                            ny,
                                            max_rep,
                                            fwd_opts,
                                            rev_opts,
                                            state,
                                        );
                                    }
                                }
                                batch_len = 0;
                            }
                        }
                    }
                    idx += avail;
                }
            });

            if use_l2_part {
                if !state.part_scratch.is_empty() {
                    flush_part_direct_t0!();
                }
            } else if batch_len > 0 {
                if state.two_hit_window == 0 {
                    unsafe {
                        $flush_direct::<FWD_ONLY, false, P, C>(
                            &mut batch[..batch_len],
                            query,
                            reference,
                            rev_ref,
                            offsets,
                            ps_ptr,
                            wl as u64,
                            seed_mask,
                            ny,
                            max_rep,
                            fwd_opts,
                            rev_opts,
                            state,
                        );
                    }
                } else {
                    unsafe {
                        $flush_direct::<FWD_ONLY, true, P, C>(
                            &mut batch[..batch_len],
                            query,
                            reference,
                            rev_ref,
                            offsets,
                            ps_ptr,
                            wl as u64,
                            seed_mask,
                            ny,
                            max_rep,
                            fwd_opts,
                            rev_opts,
                            state,
                        );
                    }
                }
            }
        }

        $(#[$hash_attr])*
        #[inline(never)]
        #[allow(clippy::too_many_arguments)]
        unsafe fn $flush_hash<const FWD_ONLY: bool, P: PsRead, C: DiagPairOps>(
            batch: &mut [QueryItem],
            query: &Genome,
            reference: &Genome,
            rev_ref: Option<&Genome>,
            offsets: &[u32],
            tags: &[u32],
            ps_ptr: P,
            bloom: Option<&BlockedBloom>,
            wl: u64,
            seed_mask: u64,
            ny: u64,
            max_rep: usize,
            fwd_opts: ExtendOptions,
            rev_opts: ExtendOptions,
            state: &mut WorkerState<'_, C>,
        ) {
            let off_ptr = offsets.as_ptr();
            let tags_ptr = tags.as_ptr();
            let mut survivors = [0u8; BATCH_SIZE];
            let n_surv: usize;

            if let Some(bloom) = bloom {
                let bloom_ptr = bloom.blocks.as_ptr();
                // Stage 0: Prefetch 64 L3-resident Bloom cache lines into L2 in parallel.
                for item in batch.iter() {
                    prefetch_t1(unsafe { bloom_ptr.add(item.bloom_blk as usize) });
                }
                // Stage 1: Hoisted const-specialized Bloom test (0 indirect jumps on k_h in {4, 6, 5});
                // only survivors prefetch `offsets[b_idx]`.
                let ns = unsafe { filter_bloom_batch(bloom, batch, off_ptr, &mut survivors) };
                state.bloom_rejected += (batch.len() - ns) as u64;
                if ns == 0 {
                    return;
                }
                n_surv = ns;
            } else {
                for (i, item) in batch.iter().enumerate() {
                    prefetch_t2(unsafe { off_ptr.add(item.b_idx as usize) });
                    unsafe { *survivors.get_unchecked_mut(i) = i as u8 };
                }
                n_surv = batch.len();
            }

            // Stage 2: Load `[start, end)` and prefetch `tags[start]` ONLY for Bloom survivors.
            for &idx in &survivors[..n_surv] {
                let item = unsafe { batch.get_unchecked_mut(idx as usize) };
                let b_idx = item.b_idx as usize;
                let s = unsafe { *off_ptr.add(b_idx) };
                let e = unsafe { *off_ptr.add(b_idx + 1) };
                item.start = s;
                item.end = e;
                if s < e {
                    prefetch_t2(unsafe { tags_ptr.add(s as usize) });
                }
            }

            // Stage 3a: Probe 32-bit tag buckets ONLY for survivors, compacting hitting items.
            let mut hits = [0u8; BATCH_SIZE];
            let mut n_hits = 0usize;
            for &idx in &survivors[..n_surv] {
                let item = unsafe { batch.get_unchecked_mut(idx as usize) };
                let s = item.start as usize;
                let e = item.end as usize;
                if s == e {
                    continue;
                }
                let (lo, hi) = $probe_macro!(tags, tags_ptr, s, e, item.tag);
                item.start = lo as u32;
                item.end = hi as u32;
                if lo < hi {
                    unsafe {
                        ps_ptr.prefetch_at(lo);
                        *hits.get_unchecked_mut(n_hits) = idx;
                    }
                    n_hits += 1;
                }
            }
            if n_hits == 0 {
                return;
            }

            // Stage 3b + 3c (W4-F5): Unpack prefetched `pos_strand` into 16-slot `MaybeUninit`
            // `cand_buf` issuing `StrandDiagCache::prefetch`, filter via `is_covered`, prefetch
            // `seq_y.bits` (±64-bp boundaries) into 32-slot `MaybeUninit` `miss_buf`, and drain.
            let y_fwd_ptr = reference.seq.bits.as_ptr();
            let y_rev_ptr = rev_ref.map_or(core::ptr::null(), |r| r.seq.bits.as_ptr());
            let mut cand_buf = [MaybeUninit::<MissItem>::uninit(); CAND_BUF_CAP];
            let mut cand_len = 0usize;
            let mut miss_buf = [MaybeUninit::<MissItem>::uninit(); MISS_BUF_CAP];
            let mut miss_len = 0usize;
            let collect_cov = state.coverage.is_some();
            let check_two_hit = state.two_hit_window > 0;

            macro_rules! flush_misses_hash {
                ($len:expr) => {{
                    let slice = unsafe {
                        std::slice::from_raw_parts(miss_buf.as_ptr() as *const MissItem, $len)
                    };
                    match (collect_cov, check_two_hit) {
                        (false, false) => unsafe {
                            $drain_misses::<true, false, false, C>(
                                slice,
                                query,
                                reference,
                                rev_ref,
                                wl,
                                seed_mask,
                                fwd_opts,
                                rev_opts,
                                state,
                            );
                        },
                        (true, false) => unsafe {
                            $drain_misses::<true, true, false, C>(
                                slice,
                                query,
                                reference,
                                rev_ref,
                                wl,
                                seed_mask,
                                fwd_opts,
                                rev_opts,
                                state,
                            );
                        },
                        (false, true) => unsafe {
                            $drain_misses::<true, false, true, C>(
                                slice,
                                query,
                                reference,
                                rev_ref,
                                wl,
                                seed_mask,
                                fwd_opts,
                                rev_opts,
                                state,
                            );
                        },
                        (true, true) => unsafe {
                            $drain_misses::<true, true, true, C>(
                                slice,
                                query,
                                reference,
                                rev_ref,
                                wl,
                                seed_mask,
                                fwd_opts,
                                rev_opts,
                                state,
                            );
                        },
                    }
                }};
            }

            macro_rules! drain_cands_hash {
                ($clen:expr) => {{
                    for ci in 0..$clen {
                        let c = unsafe { cand_buf.get_unchecked(ci).assume_init() };
                        let c_pos_x = c.pos_x;
                        let c_is_rev = (c.pos_y_rev & STRAND_BIT_MASK) != 0;
                        let c_pos_y = c.pos_y_rev & !STRAND_BIT_MASK;
                        let diag = c_pos_x as i64 - c_pos_y as i64;
                        let covered = if !c_is_rev {
                            state.fwd_cache.is_covered(diag, c_pos_x)
                        } else {
                            state.rev_cache.as_ref().unwrap().is_covered(diag, c_pos_x)
                        };
                        if !covered {
                            if miss_len < MISS_PREFETCH_DIST {
                                let ptr = if !c_is_rev { y_fwd_ptr } else { y_rev_ptr };
                                unsafe { prefetch_seq_y_window(ptr, c_pos_y, ny, wl) };
                            }
                            if check_two_hit {
                                if !c_is_rev {
                                    state.fwd_two_hit.as_ref().unwrap().prefetch(diag);
                                } else {
                                    state.rev_two_hit.as_ref().unwrap().prefetch(diag);
                                }
                            }
                            unsafe {
                                miss_buf.get_unchecked_mut(miss_len).write(c);
                            }
                            miss_len += 1;
                            if miss_len == MISS_BUF_CAP {
                                flush_misses_hash!(MISS_BUF_CAP);
                                miss_len = 0;
                            }
                        }
                    }
                }};
            }

            macro_rules! push_hash_cand {
                ($is_rev:expr, $pos_x:expr, $pos_y:expr) => {{
                    let diag = $pos_x as i64 - $pos_y as i64;
                    if !$is_rev {
                        state.fwd_cache.prefetch(diag);
                    } else {
                        state.rev_cache.as_ref().unwrap().prefetch(diag);
                    }
                    let pos_y_rev = if !$is_rev {
                        $pos_y
                    } else {
                        $pos_y | STRAND_BIT_MASK
                    };
                    unsafe {
                        cand_buf.get_unchecked_mut(cand_len).write(MissItem {
                            pos_x: $pos_x,
                            pos_y_rev,
                        });
                    }
                    cand_len += 1;
                    if cand_len == CAND_BUF_CAP {
                        drain_cands_hash!(CAND_BUF_CAP);
                        cand_len = 0;
                    }
                }};
            }

            for &hit_idx in &hits[..n_hits] {
                let item = unsafe { *batch.get_unchecked(hit_idx as usize) };
                let lo = item.start as usize;
                let hi = item.end as usize;
                let total = hi - lo;
                let step = if total > max_rep {
                    (total / max_rep).max(1)
                } else {
                    1
                };
                if lo + 16 < hi {
                    unsafe { ps_ptr.prefetch_at(lo + 16) };
                }
                let mut pf_next = lo + 32;
                let pos_x = item.pos_x;
                let mut idx = lo;

                if FWD_ONLY {
                    state.word_matches += 1;
                    state.raw_hits += ((total - 1) / step + 1) as u64;
                    while idx < hi {
                        if idx + 16 >= pf_next && pf_next < hi {
                            unsafe { ps_ptr.prefetch_at(pf_next) };
                            pf_next += 16;
                        }
                        let (pos_y, _) = unsafe { ps_ptr.unpack_at(idx) };
                        idx += step;
                        push_hash_cand!(false, pos_x, pos_y);
                    }
                } else {
                    let q_kind = item.q_kind;
                    let mut matched_any = false;
                    while idx < hi {
                        if idx + 16 >= pf_next && pf_next < hi {
                            unsafe { ps_ptr.prefetch_at(pf_next) };
                            pf_next += 16;
                        }
                        let (pos_y, r_strand) = unsafe { ps_ptr.unpack_at(idx) };
                        idx += step;

                        if q_kind == 2 {
                            matched_any = true;
                            state.raw_hits += 1;
                            push_hash_cand!(false, pos_x, pos_y);
                            if rev_ref.is_some() {
                                state.raw_hits += 1;
                                let rev_pos_y = ny - pos_y - wl;
                                push_hash_cand!(true, pos_x, rev_pos_y);
                            }
                        } else if r_strand == q_kind {
                            matched_any = true;
                            state.raw_hits += 1;
                            push_hash_cand!(false, pos_x, pos_y);
                        } else if rev_ref.is_some() {
                            matched_any = true;
                            state.raw_hits += 1;
                            let rev_pos_y = ny - pos_y - wl;
                            push_hash_cand!(true, pos_x, rev_pos_y);
                        }
                    }

                    if matched_any {
                        state.word_matches += 1;
                    }
                }
            }

            if cand_len > 0 {
                drain_cands_hash!(cand_len);
            }
            if miss_len > 0 {
                flush_misses_hash!(miss_len);
            }
        }

        $(#[$scalar_attr])*
        #[inline(never)]
        #[allow(clippy::too_many_arguments)]
        unsafe fn $flush_direct<
            const FWD_ONLY: bool,
            const TWO_HIT: bool,
            P: PsRead,
            C: DiagPairOps,
        >(
            batch: &mut [QueryItem],
            query: &Genome,
            reference: &Genome,
            rev_ref: Option<&Genome>,
            offsets: &[u32],
            ps_ptr: P,
            wl: u64,
            seed_mask: u64,
            ny: u64,
            max_rep: usize,
            fwd_opts: ExtendOptions,
            rev_opts: ExtendOptions,
            state: &mut WorkerState<'_, C>,
        ) {
            let off_ptr = offsets.as_ptr();

            for item in batch.iter() {
                prefetch_t2(unsafe { off_ptr.add(item.b_idx as usize) });
            }

            for item in batch.iter_mut() {
                let b_idx = item.b_idx as usize;
                let s = unsafe { *off_ptr.add(b_idx) };
                let e = unsafe { *off_ptr.add(b_idx + 1) };
                item.start = s;
                item.end = e;
                if s < e {
                    unsafe { ps_ptr.prefetch_at(s as usize) };
                }
            }

            let y_fwd_ptr = reference.seq.bits.as_ptr();
            let y_rev_ptr = rev_ref.map_or(core::ptr::null(), |r| r.seq.bits.as_ptr());
            let mut cand_buf = [MaybeUninit::<MissItem>::uninit(); CAND_BUF_CAP];
            let mut cand_len = 0usize;
            let mut miss_buf = [MaybeUninit::<MissItem>::uninit(); MISS_BUF_CAP];
            let mut miss_len = 0usize;
            let mut pending_diag_mask = 0u64;
            let collect_cov = state.coverage.is_some();
            let th_win = state.two_hit_window as u64;

            macro_rules! flush_misses_direct {
                ($len:expr) => {{
                    let slice = unsafe {
                        std::slice::from_raw_parts(miss_buf.as_ptr() as *const MissItem, $len)
                    };
                    if collect_cov {
                        unsafe {
                            $drain_misses::<false, true, false, C>(
                                slice,
                                query,
                                reference,
                                rev_ref,
                                wl,
                                seed_mask,
                                fwd_opts,
                                rev_opts,
                                state,
                            );
                        }
                    } else {
                        unsafe {
                            $drain_misses::<false, false, false, C>(
                                slice,
                                query,
                                reference,
                                rev_ref,
                                wl,
                                seed_mask,
                                fwd_opts,
                                rev_opts,
                                state,
                            );
                        }
                    }
                }};
            }

            macro_rules! drain_cands_direct {
                ($clen:expr) => {{
                    for ci in 0..$clen {
                        let c = unsafe { cand_buf.get_unchecked(ci).assume_init() };
                        let c_pos_x = c.pos_x;
                        let c_is_rev = (c.pos_y_rev & STRAND_BIT_MASK) != 0;
                        let c_pos_y = c.pos_y_rev & !STRAND_BIT_MASK;
                        let diag = c_pos_x as i64 - c_pos_y as i64;
                        let covered = if !c_is_rev {
                            state.fwd_cache.is_covered(diag, c_pos_x)
                        } else {
                            state.rev_cache.as_ref().unwrap().is_covered(diag, c_pos_x)
                        };
                        if !covered {
                            let pass = if TWO_HIT {
                                let covered_now = if miss_len > 0 {
                                    let dbit =
                                        1u64 << (((diag as u64).wrapping_mul(FIB_MULT)) >> 58);
                                    if (pending_diag_mask & dbit) != 0 {
                                        flush_misses_direct!(miss_len);
                                        miss_len = 0;
                                        pending_diag_mask = 0;
                                        if !c_is_rev {
                                            state.fwd_cache.is_covered(diag, c_pos_x)
                                        } else {
                                            state
                                                .rev_cache
                                                .as_ref()
                                                .unwrap()
                                                .is_covered(diag, c_pos_x)
                                        }
                                    } else {
                                        false
                                    }
                                } else {
                                    false
                                };
                                if covered_now {
                                    false
                                } else {
                                    let ok = if !c_is_rev {
                                        state
                                            .fwd_two_hit
                                            .as_mut()
                                            .unwrap()
                                            .accept(diag, c_pos_x, wl, th_win)
                                    } else {
                                        state
                                            .rev_two_hit
                                            .as_mut()
                                            .unwrap()
                                            .accept(diag, c_pos_x, wl, th_win)
                                    };
                                    if !ok {
                                        state.two_hit_dropped += 1;
                                    }
                                    ok
                                }
                            } else {
                                true
                            };
                            if pass {
                                if miss_len < MISS_PREFETCH_DIST {
                                    let ptr = if !c_is_rev { y_fwd_ptr } else { y_rev_ptr };
                                    unsafe { prefetch_seq_y_window(ptr, c_pos_y, ny, wl) };
                                }
                                unsafe {
                                    miss_buf.get_unchecked_mut(miss_len).write(c);
                                }
                                miss_len += 1;
                                if TWO_HIT {
                                    pending_diag_mask |=
                                        1u64 << (((diag as u64).wrapping_mul(FIB_MULT)) >> 58);
                                }
                                if miss_len == MISS_BUF_CAP {
                                    flush_misses_direct!(MISS_BUF_CAP);
                                    miss_len = 0;
                                    if TWO_HIT {
                                        pending_diag_mask = 0;
                                    }
                                }
                            }
                        }
                    }
                }};
            }

            macro_rules! push_direct_cand {
                ($is_rev:expr, $pos_x:expr, $pos_y:expr) => {{
                    let diag = $pos_x as i64 - $pos_y as i64;
                    if !$is_rev {
                        state.fwd_cache.prefetch(diag);
                    } else {
                        state.rev_cache.as_ref().unwrap().prefetch(diag);
                    }
                    let pos_y_rev = if !$is_rev {
                        $pos_y
                    } else {
                        $pos_y | STRAND_BIT_MASK
                    };
                    unsafe {
                        cand_buf.get_unchecked_mut(cand_len).write(MissItem {
                            pos_x: $pos_x,
                            pos_y_rev,
                        });
                    }
                    cand_len += 1;
                    if cand_len == CAND_BUF_CAP {
                        drain_cands_direct!(CAND_BUF_CAP);
                        cand_len = 0;
                    }
                }};
            }

            for item in batch.iter() {
                let lo = item.start as usize;
                let hi = item.end as usize;
                if lo == hi {
                    continue;
                }
                let total = hi - lo;
                let step = if total > max_rep {
                    (total / max_rep).max(1)
                } else {
                    1
                };
                if lo + 16 < hi {
                    unsafe { ps_ptr.prefetch_at(lo + 16) };
                }
                let mut pf_next = lo + 32;
                let pos_x = item.pos_x;
                let mut idx = lo;

                if FWD_ONLY {
                    state.word_matches += 1;
                    state.raw_hits += ((total - 1) / step + 1) as u64;
                    while idx < hi {
                        if idx + 16 >= pf_next && pf_next < hi {
                            unsafe { ps_ptr.prefetch_at(pf_next) };
                            pf_next += 16;
                        }
                        let (pos_y, _) = unsafe { ps_ptr.unpack_at(idx) };
                        idx += step;
                        push_direct_cand!(false, pos_x, pos_y);
                    }
                } else {
                    let q_kind = item.q_kind;
                    let mut matched_any = false;
                    while idx < hi {
                        if idx + 16 >= pf_next && pf_next < hi {
                            unsafe { ps_ptr.prefetch_at(pf_next) };
                            pf_next += 16;
                        }
                        let (pos_y, r_strand) = unsafe { ps_ptr.unpack_at(idx) };
                        idx += step;

                        if q_kind == 2 {
                            matched_any = true;
                            state.raw_hits += 1;
                            push_direct_cand!(false, pos_x, pos_y);
                            if rev_ref.is_some() {
                                state.raw_hits += 1;
                                let rev_pos_y = ny - pos_y - wl;
                                push_direct_cand!(true, pos_x, rev_pos_y);
                            }
                        } else if r_strand == q_kind {
                            matched_any = true;
                            state.raw_hits += 1;
                            push_direct_cand!(false, pos_x, pos_y);
                        } else if rev_ref.is_some() {
                            matched_any = true;
                            state.raw_hits += 1;
                            let rev_pos_y = ny - pos_y - wl;
                            push_direct_cand!(true, pos_x, rev_pos_y);
                        }
                    }

                    if matched_any {
                        state.word_matches += 1;
                    }
                }
            }

            if cand_len > 0 {
                drain_cands_direct!(cand_len);
            }
            if miss_len > 0 {
                flush_misses_direct!(miss_len);
            }
        }

        /// Pure-scalar (NO AVX2, 0 `%ymm`, 0 `vzeroupper`) Stage-3c miss drainer.
        $(#[$scalar_attr])*
        #[inline(never)]
        #[allow(clippy::too_many_arguments)]
        unsafe fn $drain_misses<
            const VERIFY_SEED: bool,
            const COLLECT_COV: bool,
            const CHECK_TWO_HIT: bool,
            C: DiagPairOps,
        >(
            miss_buf: &[MissItem],
            query: &Genome,
            reference: &Genome,
            rev_ref: Option<&Genome>,
            wl: u64,
            seed_mask: u64,
            fwd_opts: ExtendOptions,
            rev_opts: ExtendOptions,
            state: &mut WorkerState<'_, C>,
        ) {
            let t_drain = state.prof_enabled.then(Instant::now);
            let seq_x = &query.seq;
            let y_fwd_ptr = reference.seq.bits.as_ptr();
            let y_rev_ptr = rev_ref.map_or(core::ptr::null(), |r| r.seq.bits.as_ptr());
            let ny = reference.seq.len as u64;
            let default_fixed = fwd_opts.fixed_length && fwd_opts.scoring.is_default_gecko();
            let weighted_lut = if fwd_opts.fixed_length && !default_fixed {
                state.weighted_lut
            } else {
                None
            };
            let min_len = fwd_opts.min_length;
            let contig_seed_score = wl as i64 * fwd_opts.scoring.match_score;
            let mut updated_diag_mask = 0u64;

            for (mi, &m) in miss_buf.iter().enumerate() {
                if mi + MISS_PREFETCH_DIST < miss_buf.len() {
                    let pm = unsafe { *miss_buf.get_unchecked(mi + MISS_PREFETCH_DIST) };
                    let p_rev = (pm.pos_y_rev & STRAND_BIT_MASK) != 0;
                    let p_pos_y = pm.pos_y_rev & !STRAND_BIT_MASK;
                    let ptr = if !p_rev { y_fwd_ptr } else { y_rev_ptr };
                    unsafe { prefetch_seq_y_window(ptr, p_pos_y, ny, wl) };
                }

                let pos_x = m.pos_x;
                let is_rev = (m.pos_y_rev & STRAND_BIT_MASK) != 0;
                let pos_y = m.pos_y_rev & !STRAND_BIT_MASK;
                let diag = pos_x as i64 - pos_y as i64;
                let diag_bit = 1u64 << (((diag as u64).wrapping_mul(FIB_MULT)) >> 58);

                // Mandatory re-check ONLY if an earlier miss in `miss_buf` updated a diagonal in
                // this 64-bit Bloom bucket (0 false negatives; eliminates ~95% of 2nd L3 probes).
                if (updated_diag_mask & diag_bit) != 0 {
                    if !is_rev {
                        if state.fwd_cache.is_covered(diag, pos_x) {
                            continue;
                        }
                    } else if state.rev_cache.as_ref().unwrap().is_covered(diag, pos_x) {
                        continue;
                    }
                }

                let (target, opts) = if !is_rev {
                    (reference, fwd_opts)
                } else {
                    (rev_ref.unwrap(), rev_opts)
                };
                let seq_y = &target.seq;

                let (seed_ident, seed_score) = if VERIFY_SEED {
                    let seed_diff = seq_x.load_32(pos_x as usize) ^ seq_y.load_32(pos_y as usize);
                    if (seed_diff & seed_mask) != 0 {
                        continue;
                    }
                    seed_init_stats_from_diff(seed_diff, wl, opts.scoring, opts.spaced_seed)
                } else if opts.spaced_seed {
                    // Spaced DirectCsr (W4-F3): care bases are guaranteed exact (0 collisions),
                    // but don't-care bases may mismatch so compute exact seed stats from `seed_diff`.
                    let seed_diff = seq_x.load_32(pos_x as usize) ^ seq_y.load_32(pos_y as usize);
                    debug_assert_eq!(seed_diff & seed_mask, 0);
                    seed_init_stats_from_diff(seed_diff, wl, opts.scoring, true)
                } else {
                    (wl, contig_seed_score)
                };

                if CHECK_TWO_HIT {
                    let th_ok = if !is_rev {
                        state
                            .fwd_two_hit
                            .as_mut()
                            .unwrap()
                            .accept(diag, pos_x, wl, state.two_hit_window as u64)
                    } else {
                        state
                            .rev_two_hit
                            .as_mut()
                            .unwrap()
                            .accept(diag, pos_x, wl, state.two_hit_window as u64)
                    };
                    if !th_ok {
                        state.two_hit_dropped += 1;
                        continue;
                    }
                }

                state.hits_used += 1;

                if default_fixed {
                    if let Some(rej) = unsafe {
                        try_fast_short_reject_auto::<COLLECT_COV, _>(
                            seq_x,
                            seq_y,
                            pos_x,
                            pos_y,
                            wl,
                            seed_score,
                            min_len,
                            |mm_even| $pack_mm32(mm_even),
                        )
                    } {
                        if COLLECT_COV && let Some(cov) = state.coverage.as_mut() {
                            cov.record_unit_exact(rej.length, rej.u_max);
                        }
                        state.fast_rejects += 1;
                        let skip = if opts.spaced_seed {
                            if state.spaced_prefix_nonneg
                                && (COLLECT_COV || rej.fwd_best >= MIN_NOISE_SKIP_BP)
                            {
                                pos_x + rej.fwd_best as u64
                            } else {
                                pos_x
                            }
                        } else {
                            pos_x + wl - 1 + rej.fwd_best as u64
                        };
                        if skip > pos_x {
                            if !is_rev {
                                state.fwd_cache.update_noise(diag, skip);
                            } else {
                                state.rev_cache.as_mut().unwrap().update_noise(diag, skip);
                            }
                            updated_diag_mask |= diag_bit;
                        }
                        continue;
                    }
                } else if let Some(wlut) = weighted_lut
                    && let Some(rej) = try_fast_short_reject_weighted_auto::<COLLECT_COV>(
                        seq_x,
                        seq_y,
                        pos_x,
                        pos_y,
                        wl,
                        seed_score,
                        min_len,
                        opts.min_similarity,
                        wlut,
                    )
                {
                    if COLLECT_COV && let Some(cov) = state.coverage.as_mut() {
                        let max_possible = (rej.length as f64) * (opts.scoring.match_score as f64);
                        let sim = ((rej.score as f64) * 100.0 / max_possible) as f32;
                        cov.record(rej.length as u64, sim);
                    }
                    state.fast_rejects += 1;
                    if rej.skip_safe {
                        let skip = if opts.spaced_seed {
                            if state.spaced_prefix_nonneg
                                && (COLLECT_COV || rej.fwd_best >= MIN_NOISE_SKIP_BP)
                            {
                                pos_x + rej.fwd_best as u64
                            } else {
                                pos_x
                            }
                        } else {
                            pos_x + wl - 1 + rej.fwd_best as u64
                        };
                        if skip > pos_x {
                            if !is_rev {
                                state.fwd_cache.update_noise(diag, skip);
                            } else {
                                state.rev_cache.as_mut().unwrap().update_noise(diag, skip);
                            }
                            updated_diag_mask |= diag_bit;
                        }
                    }
                    continue;
                }

                let t_slow = state.prof_enabled.then(Instant::now);
                state.slow_hits += 1;
                unsafe {
                    $miss_slow::<COLLECT_COV, C>(
                        is_rev,
                        diag,
                        pos_x,
                        pos_y,
                        seed_ident,
                        seed_score,
                        query,
                        target,
                        opts,
                        state,
                    );
                }
                updated_diag_mask |= diag_bit;
                if let Some(ts) = t_slow {
                    state.slow_ext_ns += ts.elapsed().as_nanos() as u64;
                }
            }
            if let Some(td) = t_drain {
                state.drain_ns += td.elapsed().as_nanos() as u64;
            }
        }

        $(#[$hash_attr])*
        #[cold]
        #[inline(never)]
        #[allow(clippy::too_many_arguments)]
        unsafe fn $miss_slow<const COLLECT_COV: bool, C: DiagPairOps>(
            is_rev: bool,
            diag: i64,
            pos_x: u64,
            pos_y: u64,
            seed_ident: u64,
            seed_score: i64,
            query: &Genome,
            target: &Genome,
            opts: ExtendOptions,
            state: &mut WorkerState<'_, C>,
        ) {
            let cx_x = state.sp_x_cursor_for(&query.seq.special_runs, pos_x);
            let cov_opt = if COLLECT_COV {
                state.coverage.as_mut()
            } else {
                None
            };
            let outcome = ($extend_call)(
                Hit { diag, pos_x },
                query,
                target,
                opts,
                seed_ident,
                seed_score,
                cx_x,
                cov_opt,
            );
            let strand = is_rev as u8;
            if let Some(frag) = outcome.fragment {
                let cov_end = if opts.spaced_seed {
                    if state.spaced_prefix_nonneg && seed_score >= 0 {
                        outcome.xfil_max.saturating_sub(opts.word_length as u64 - 1)
                    } else {
                        pos_x
                    }
                } else {
                    outcome.xfil_max
                };
                if cov_end > pos_x {
                    if !is_rev {
                        state.fwd_cache.update_hsp(diag, cov_end);
                    } else {
                        state
                            .rev_cache
                            .as_mut()
                            .unwrap()
                            .update_hsp(diag, cov_end);
                    }
                    if state.has_unique_bm {
                        state.active_ring.record(diag, cov_end, strand);
                    }
                }
                state.fragments.push(frag);
            } else if outcome.exceeded_min_len || outcome.xfil_max > pos_x + 256 {
                let skip_end = exact_rejected_skip_checked_spaced(
                    &query.seq,
                    &target.seq,
                    pos_x,
                    pos_y,
                    outcome.xfil_max,
                    opts.word_length,
                    opts.scoring,
                    opts.spaced_seed,
                    state.spaced_prefix_nonneg && seed_score >= 0,
                    state.weighted_lut,
                    &mut state.skip_scratch,
                );
                if skip_end > pos_x {
                    if !is_rev {
                        state.fwd_cache.update_hsp(diag, skip_end);
                    } else {
                        state
                            .rev_cache
                            .as_mut()
                            .unwrap()
                            .update_hsp(diag, skip_end);
                    }
                    if state.has_unique_bm {
                        state.active_ring.record(diag, skip_end, strand);
                    }
                }
            } else {
                // Rejected with `length <= min_length` and `xfil_max <= pos_x + 256`:
                // Provably lossless noise bound (never crosses SEQ_SEP).
                let skip = if opts.spaced_seed {
                    if state.spaced_prefix_nonneg && seed_score >= 0 {
                        outcome.xfil_max.saturating_sub(opts.word_length as u64 - 1)
                    } else {
                        pos_x
                    }
                } else {
                    outcome.xfil_max
                };
                if skip > pos_x {
                    if !is_rev {
                        state.fwd_cache.update_noise(diag, skip);
                    } else {
                        state.rev_cache.as_mut().unwrap().update_noise(diag, skip);
                    }
                }
            }
        }
    };
}

#[cfg(target_arch = "x86_64")]
impl_stream_tier!(
    scan_hash_avx2_bmi2,
    scan_direct_bmi2_popcnt,
    flush_hash_avx2_bmi2,
    flush_direct_bmi2_popcnt,
    drain_misses_bmi2_popcnt,
    miss_slow_avx2_bmi2,
    [target_feature(enable = "avx2,bmi2,popcnt")],
    [target_feature(enable = "bmi2,popcnt")],
    probe_bucket_avx2_inline,
    pack_mm32_bmi2,
    compact_spaced_bmi2,
    |h, gx, gy, opts, si, ss, cx_x, cov| unsafe {
        extend_single_hit_with_seed_avx2_bmi2(h, gx, gy, opts, si, ss, cx_x, cov)
    }
);

#[cfg(target_arch = "x86_64")]
impl_stream_tier!(
    scan_hash_avx2_swar,
    scan_direct_popcnt,
    flush_hash_avx2_swar,
    flush_direct_popcnt,
    drain_misses_popcnt,
    miss_slow_avx2_swar,
    [target_feature(enable = "avx2,popcnt")],
    [target_feature(enable = "popcnt")],
    probe_bucket_avx2_inline,
    pack_mm32_swar,
    compact_spaced_swar,
    |h, gx, gy, opts, si, ss, cx_x, cov| unsafe {
        extend_single_hit_with_seed_avx2_swar(h, gx, gy, opts, si, ss, cx_x, cov)
    }
);

impl_stream_tier!(
    scan_hash_portable,
    scan_direct_portable,
    flush_hash_portable,
    flush_direct_portable,
    drain_misses_portable,
    miss_slow_portable,
    [],
    [],
    probe_bucket_scalar_inline,
    pack_mm32_swar,
    compact_spaced_swar,
    |h, gx, gy, opts, si, ss, _cx_x, cov| {
        extend_single_hit_with_seed_portable(h, gx, gy, opts, si, ss, cov)
    }
);

macro_rules! dispatch_hash_tier_inner {
    (
        $fn_name:ident, $wl32:expr, $part_filter:expr, $spaced_const:expr, $fwd_const:expr,
        $ps_ptr:expr, $bloom:expr, $unique_bm:expr,
        $query:expr, $reference:expr, $rev_ref:expr, $offsets:expr, $tags:expr,
        $sub_bits:expr, $hash_shift:expr, $p_start:expr, $p_end:expr,
        $chunk_start:expr, $chunk_end:expr, $wl:expr, $ny:expr, $mask:expr, $seed_mask:expr,
        $rc_shift:expr, $soft_mask:expr, $max_rep:expr, $fwd_opts:expr, $rev_opts:expr, $state:expr
    ) => {
        match ($wl32, $part_filter) {
            (true, false) => unsafe {
                $fn_name::<true, false, $spaced_const, $fwd_const, _, _>(
                    $query,
                    $reference,
                    $rev_ref,
                    $offsets,
                    $tags,
                    $ps_ptr,
                    $bloom,
                    $unique_bm,
                    $sub_bits,
                    $hash_shift,
                    $p_start,
                    $p_end,
                    $chunk_start,
                    $chunk_end,
                    32,
                    $ny,
                    $mask,
                    $seed_mask,
                    $rc_shift,
                    $soft_mask,
                    $max_rep,
                    $fwd_opts,
                    $rev_opts,
                    $state,
                );
            },
            (true, true) => unsafe {
                $fn_name::<true, true, $spaced_const, $fwd_const, _, _>(
                    $query,
                    $reference,
                    $rev_ref,
                    $offsets,
                    $tags,
                    $ps_ptr,
                    $bloom,
                    $unique_bm,
                    $sub_bits,
                    $hash_shift,
                    $p_start,
                    $p_end,
                    $chunk_start,
                    $chunk_end,
                    32,
                    $ny,
                    $mask,
                    $seed_mask,
                    $rc_shift,
                    $soft_mask,
                    $max_rep,
                    $fwd_opts,
                    $rev_opts,
                    $state,
                );
            },
            (false, false) => unsafe {
                $fn_name::<false, false, $spaced_const, $fwd_const, _, _>(
                    $query,
                    $reference,
                    $rev_ref,
                    $offsets,
                    $tags,
                    $ps_ptr,
                    $bloom,
                    $unique_bm,
                    $sub_bits,
                    $hash_shift,
                    $p_start,
                    $p_end,
                    $chunk_start,
                    $chunk_end,
                    $wl,
                    $ny,
                    $mask,
                    $seed_mask,
                    $rc_shift,
                    $soft_mask,
                    $max_rep,
                    $fwd_opts,
                    $rev_opts,
                    $state,
                );
            },
            (false, true) => unsafe {
                $fn_name::<false, true, $spaced_const, $fwd_const, _, _>(
                    $query,
                    $reference,
                    $rev_ref,
                    $offsets,
                    $tags,
                    $ps_ptr,
                    $bloom,
                    $unique_bm,
                    $sub_bits,
                    $hash_shift,
                    $p_start,
                    $p_end,
                    $chunk_start,
                    $chunk_end,
                    $wl,
                    $ny,
                    $mask,
                    $seed_mask,
                    $rc_shift,
                    $soft_mask,
                    $max_rep,
                    $fwd_opts,
                    $rev_opts,
                    $state,
                );
            },
        }
    };
}

macro_rules! dispatch_hash_tier {
    (
        $fn_name:ident, $wl32:expr, $part_filter:expr, $is_spaced:expr, $fwd_only:expr,
        $ps_ptr:expr, $bloom:expr, $unique_bm:expr,
        $query:expr, $reference:expr, $rev_ref:expr, $offsets:expr, $tags:expr,
        $sub_bits:expr, $hash_shift:expr, $p_start:expr, $p_end:expr,
        $chunk_start:expr, $chunk_end:expr, $wl:expr, $ny:expr, $mask:expr, $seed_mask:expr,
        $rc_shift:expr, $soft_mask:expr, $max_rep:expr, $fwd_opts:expr, $rev_opts:expr, $state:expr
    ) => {
        match ($is_spaced, $fwd_only) {
            (false, false) => dispatch_hash_tier_inner!(
                $fn_name,
                $wl32,
                $part_filter,
                false,
                false,
                $ps_ptr,
                $bloom,
                $unique_bm,
                $query,
                $reference,
                $rev_ref,
                $offsets,
                $tags,
                $sub_bits,
                $hash_shift,
                $p_start,
                $p_end,
                $chunk_start,
                $chunk_end,
                $wl,
                $ny,
                $mask,
                $seed_mask,
                $rc_shift,
                $soft_mask,
                $max_rep,
                $fwd_opts,
                $rev_opts,
                $state
            ),
            (true, false) => dispatch_hash_tier_inner!(
                $fn_name,
                $wl32,
                $part_filter,
                true,
                false,
                $ps_ptr,
                $bloom,
                $unique_bm,
                $query,
                $reference,
                $rev_ref,
                $offsets,
                $tags,
                $sub_bits,
                $hash_shift,
                $p_start,
                $p_end,
                $chunk_start,
                $chunk_end,
                $wl,
                $ny,
                $mask,
                $seed_mask,
                $rc_shift,
                $soft_mask,
                $max_rep,
                $fwd_opts,
                $rev_opts,
                $state
            ),
            (false, true) => dispatch_hash_tier_inner!(
                $fn_name,
                $wl32,
                $part_filter,
                false,
                true,
                $ps_ptr,
                $bloom,
                $unique_bm,
                $query,
                $reference,
                $rev_ref,
                $offsets,
                $tags,
                $sub_bits,
                $hash_shift,
                $p_start,
                $p_end,
                $chunk_start,
                $chunk_end,
                $wl,
                $ny,
                $mask,
                $seed_mask,
                $rc_shift,
                $soft_mask,
                $max_rep,
                $fwd_opts,
                $rev_opts,
                $state
            ),
            (true, true) => dispatch_hash_tier_inner!(
                $fn_name,
                $wl32,
                $part_filter,
                true,
                true,
                $ps_ptr,
                $bloom,
                $unique_bm,
                $query,
                $reference,
                $rev_ref,
                $offsets,
                $tags,
                $sub_bits,
                $hash_shift,
                $p_start,
                $p_end,
                $chunk_start,
                $chunk_end,
                $wl,
                $ny,
                $mask,
                $seed_mask,
                $rc_shift,
                $soft_mask,
                $max_rep,
                $fwd_opts,
                $rev_opts,
                $state
            ),
        }
    };
}

macro_rules! dispatch_direct_tier_inner {
    (
        $fn_name:ident, $part_filter:expr, $spaced_const:expr, $fwd_const:expr,
        $ps_ptr:expr, $unique_bm:expr,
        $query:expr, $reference:expr, $rev_ref:expr, $offsets:expr,
        $sub_bits:expr, $p_start:expr, $p_end:expr,
        $chunk_start:expr, $chunk_end:expr, $wl:expr, $ny:expr, $mask:expr, $seed_mask:expr,
        $pext_plan:expr, $rc_shift:expr, $soft_mask:expr, $max_rep:expr,
        $fwd_opts:expr, $rev_opts:expr, $state:expr
    ) => {
        if !$part_filter {
            unsafe {
                $fn_name::<false, $spaced_const, $fwd_const, _, _>(
                    $query,
                    $reference,
                    $rev_ref,
                    $offsets,
                    $ps_ptr,
                    $unique_bm,
                    $sub_bits,
                    $p_start,
                    $p_end,
                    $chunk_start,
                    $chunk_end,
                    $wl,
                    $ny,
                    $mask,
                    $seed_mask,
                    $pext_plan,
                    $rc_shift,
                    $soft_mask,
                    $max_rep,
                    $fwd_opts,
                    $rev_opts,
                    $state,
                );
            }
        } else {
            unsafe {
                $fn_name::<true, $spaced_const, $fwd_const, _, _>(
                    $query,
                    $reference,
                    $rev_ref,
                    $offsets,
                    $ps_ptr,
                    $unique_bm,
                    $sub_bits,
                    $p_start,
                    $p_end,
                    $chunk_start,
                    $chunk_end,
                    $wl,
                    $ny,
                    $mask,
                    $seed_mask,
                    $pext_plan,
                    $rc_shift,
                    $soft_mask,
                    $max_rep,
                    $fwd_opts,
                    $rev_opts,
                    $state,
                );
            }
        }
    };
}

macro_rules! dispatch_direct_tier {
    (
        $fn_name:ident, $part_filter:expr, $is_spaced:expr, $fwd_only:expr,
        $ps_ptr:expr, $unique_bm:expr,
        $query:expr, $reference:expr, $rev_ref:expr, $offsets:expr,
        $sub_bits:expr, $p_start:expr, $p_end:expr,
        $chunk_start:expr, $chunk_end:expr, $wl:expr, $ny:expr, $mask:expr, $seed_mask:expr,
        $pext_plan:expr, $rc_shift:expr, $soft_mask:expr, $max_rep:expr,
        $fwd_opts:expr, $rev_opts:expr, $state:expr
    ) => {
        match ($is_spaced, $fwd_only) {
            (false, false) => dispatch_direct_tier_inner!(
                $fn_name, $part_filter, false, false, $ps_ptr, $unique_bm,
                $query, $reference, $rev_ref, $offsets, $sub_bits, $p_start, $p_end,
                $chunk_start, $chunk_end, $wl, $ny, $mask, $seed_mask, $pext_plan,
                $rc_shift, $soft_mask, $max_rep, $fwd_opts, $rev_opts, $state
            ),
            (true, false) => dispatch_direct_tier_inner!(
                $fn_name, $part_filter, true, false, $ps_ptr, $unique_bm,
                $query, $reference, $rev_ref, $offsets, $sub_bits, $p_start, $p_end,
                $chunk_start, $chunk_end, $wl, $ny, $mask, $seed_mask, $pext_plan,
                $rc_shift, $soft_mask, $max_rep, $fwd_opts, $rev_opts, $state
            ),
            (false, true) => dispatch_direct_tier_inner!(
                $fn_name, $part_filter, false, true, $ps_ptr, $unique_bm,
                $query, $reference, $rev_ref, $offsets, $sub_bits, $p_start, $p_end,
                $chunk_start, $chunk_end, $wl, $ny, $mask, $seed_mask, $pext_plan,
                $rc_shift, $soft_mask, $max_rep, $fwd_opts, $rev_opts, $state
            ),
            (true, true) => dispatch_direct_tier_inner!(
                $fn_name, $part_filter, true, true, $ps_ptr, $unique_bm,
                $query, $reference, $rev_ref, $offsets, $sub_bits, $p_start, $p_end,
                $chunk_start, $chunk_end, $wl, $ny, $mask, $seed_mask, $pext_plan,
                $rc_shift, $soft_mask, $max_rep, $fwd_opts, $rev_opts, $state
            ),
        }
    };
}

#[allow(clippy::too_many_arguments)]
fn scan_query_chunk<PS: PsSlice, C: DiagPairOps>(
    query: &Genome,
    reference: &Genome,
    rev_ref: Option<&Genome>,
    ref_index: &RefIndex,
    ps_slice: PS,
    chunk_start: usize,
    chunk_end: usize,
    wl: usize,
    ny: u64,
    mask: u64,
    rc_shift: u32,
    soft_mask: bool,
    max_rep: usize,
    fwd_opts: ExtendOptions,
    rev_opts: ExtendOptions,
    isa: IsaTier,
    state: &mut WorkerState<'_, C>,
) {
    let p_start = ref_index.part_start as u32;
    let p_end = ref_index.part_end as u32;
    let part_filter = p_start != 0 || p_end != 256;
    let is_spaced = ref_index.spaced_mask.is_some();
    let seed_mask = ref_index.spaced_mask.unwrap_or(mask);
    let fwd_only = ref_index.forward_only;
    let unique_bm = &ref_index.unique_bm;
    let ps_ptr = ps_slice.as_ps_ptr();
    let dummy_plan = SpacedPextPlan { mask: 0, mv: [0; 5] };
    debug_assert_eq!(
        ref_index.unique_bm_xor,
        if ref_index.is_direct() { 0 } else { u64::MAX }
    );

    match (&ref_index.kind, isa) {
        #[cfg(target_arch = "x86_64")]
        (
            RefIndexKind::HashCsr {
                sub_bits,
                hash_shift,
                offsets,
                tags,
                bloom,
                ..
            },
            IsaTier::Avx2Bmi2Popcnt,
        ) => dispatch_hash_tier!(
            scan_hash_avx2_bmi2,
            wl == 32,
            part_filter,
            is_spaced,
            fwd_only,
            ps_ptr,
            bloom.as_ref(),
            unique_bm,
            query,
            reference,
            rev_ref,
            offsets,
            tags,
            *sub_bits,
            *hash_shift,
            p_start,
            p_end,
            chunk_start,
            chunk_end,
            wl,
            ny,
            mask,
            seed_mask,
            rc_shift,
            soft_mask,
            max_rep,
            fwd_opts,
            rev_opts,
            state
        ),
        #[cfg(target_arch = "x86_64")]
        (
            RefIndexKind::HashCsr {
                sub_bits,
                hash_shift,
                offsets,
                tags,
                bloom,
                ..
            },
            IsaTier::Avx2Popcnt,
        ) => dispatch_hash_tier!(
            scan_hash_avx2_swar,
            wl == 32,
            part_filter,
            is_spaced,
            fwd_only,
            ps_ptr,
            bloom.as_ref(),
            unique_bm,
            query,
            reference,
            rev_ref,
            offsets,
            tags,
            *sub_bits,
            *hash_shift,
            p_start,
            p_end,
            chunk_start,
            chunk_end,
            wl,
            ny,
            mask,
            seed_mask,
            rc_shift,
            soft_mask,
            max_rep,
            fwd_opts,
            rev_opts,
            state
        ),
        (
            RefIndexKind::HashCsr {
                sub_bits,
                hash_shift,
                offsets,
                tags,
                bloom,
                ..
            },
            IsaTier::Portable,
        ) => dispatch_hash_tier!(
            scan_hash_portable,
            wl == 32,
            part_filter,
            is_spaced,
            fwd_only,
            ps_ptr,
            bloom.as_ref(),
            unique_bm,
            query,
            reference,
            rev_ref,
            offsets,
            tags,
            *sub_bits,
            *hash_shift,
            p_start,
            p_end,
            chunk_start,
            chunk_end,
            wl,
            ny,
            mask,
            seed_mask,
            rc_shift,
            soft_mask,
            max_rep,
            fwd_opts,
            rev_opts,
            state
        ),
        #[cfg(target_arch = "x86_64")]
        (
            RefIndexKind::DirectCsr {
                sub_bits,
                pext_plan,
                offsets,
                ..
            },
            IsaTier::Avx2Bmi2Popcnt,
        ) => dispatch_direct_tier!(
            scan_direct_bmi2_popcnt,
            part_filter,
            is_spaced,
            fwd_only,
            ps_ptr,
            unique_bm,
            query,
            reference,
            rev_ref,
            offsets,
            *sub_bits,
            p_start,
            p_end,
            chunk_start,
            chunk_end,
            wl,
            ny,
            mask,
            seed_mask,
            pext_plan.unwrap_or(dummy_plan),
            rc_shift,
            soft_mask,
            max_rep,
            fwd_opts,
            rev_opts,
            state
        ),
        #[cfg(target_arch = "x86_64")]
        (
            RefIndexKind::DirectCsr {
                sub_bits,
                pext_plan,
                offsets,
                ..
            },
            IsaTier::Avx2Popcnt,
        ) => dispatch_direct_tier!(
            scan_direct_popcnt,
            part_filter,
            is_spaced,
            fwd_only,
            ps_ptr,
            unique_bm,
            query,
            reference,
            rev_ref,
            offsets,
            *sub_bits,
            p_start,
            p_end,
            chunk_start,
            chunk_end,
            wl,
            ny,
            mask,
            seed_mask,
            pext_plan.unwrap_or(dummy_plan),
            rc_shift,
            soft_mask,
            max_rep,
            fwd_opts,
            rev_opts,
            state
        ),
        (
            RefIndexKind::DirectCsr {
                sub_bits,
                pext_plan,
                offsets,
                ..
            },
            IsaTier::Portable,
        ) => dispatch_direct_tier!(
            scan_direct_portable,
            part_filter,
            is_spaced,
            fwd_only,
            ps_ptr,
            unique_bm,
            query,
            reference,
            rev_ref,
            offsets,
            *sub_bits,
            p_start,
            p_end,
            chunk_start,
            chunk_end,
            wl,
            ny,
            mask,
            seed_mask,
            pext_plan.unwrap_or(dummy_plan),
            rc_shift,
            soft_mask,
            max_rep,
            fwd_opts,
            rev_opts,
            state
        ),
    }
}

/// Compact 32-byte batched probe item for `--transitions 1` (packs `flip_shift: u8` into padding).
#[derive(Clone, Copy, Default)]
#[repr(C)]
struct TransQueryItem {
    pos_x: u64,
    b_idx: u32,
    tag: u32,
    start: u32,
    end: u32,
    bloom_blk: u32,
    q_kind: u8,
    /// `TRANS_FLIP_NONE` (63) => exact probe (`flip_r = 0`);
    /// else even `0..=62` => `flip_r = 2u64 << flip_shift`.
    flip_shift: u8,
}
const _: () = assert!(std::mem::size_of::<TransQueryItem>() == 32);

#[inline(always)]
unsafe fn filter_bloom_batch_trans_const<const K_H: usize>(
    bloom: &BlockedBloom,
    batch: &[TransQueryItem],
    off_ptr: *const u32,
    survivors: &mut [u8; BATCH_SIZE],
) -> usize {
    let mut ns = 0usize;
    for (i, item) in batch.iter().enumerate() {
        if unsafe { bloom.contains_unchecked_const::<K_H>(item.bloom_blk as usize, item.tag) } {
            prefetch_t2(unsafe { off_ptr.add(item.b_idx as usize) });
            unsafe { *survivors.get_unchecked_mut(ns) = i as u8 };
            ns += 1;
        }
    }
    ns
}

#[cold]
#[inline(never)]
unsafe fn filter_bloom_batch_trans_rare(
    bloom: &BlockedBloom,
    batch: &[TransQueryItem],
    off_ptr: *const u32,
    survivors: &mut [u8; BATCH_SIZE],
) -> usize {
    match bloom.k_h {
        3 => unsafe { filter_bloom_batch_trans_const::<3>(bloom, batch, off_ptr, survivors) },
        2 => unsafe { filter_bloom_batch_trans_const::<2>(bloom, batch, off_ptr, survivors) },
        1 => unsafe { filter_bloom_batch_trans_const::<1>(bloom, batch, off_ptr, survivors) },
        7 => unsafe { filter_bloom_batch_trans_const::<7>(bloom, batch, off_ptr, survivors) },
        _ => unsafe { filter_bloom_batch_trans_const::<8>(bloom, batch, off_ptr, survivors) },
    }
}

#[inline(always)]
unsafe fn filter_bloom_batch_trans(
    bloom: &BlockedBloom,
    batch: &[TransQueryItem],
    off_ptr: *const u32,
    survivors: &mut [u8; BATCH_SIZE],
) -> usize {
    let kh = bloom.k_h;
    if kh == 4 {
        unsafe { filter_bloom_batch_trans_const::<4>(bloom, batch, off_ptr, survivors) }
    } else if kh == 6 {
        unsafe { filter_bloom_batch_trans_const::<6>(bloom, batch, off_ptr, survivors) }
    } else if kh == 5 {
        unsafe { filter_bloom_batch_trans_const::<5>(bloom, batch, off_ptr, survivors) }
    } else {
        unsafe { filter_bloom_batch_trans_rare(bloom, batch, off_ptr, survivors) }
    }
}

/// Generate a complete batched 5-stage prefetched `--transitions 1` scanner + pure-scalar
/// fast-short-reject drainer + cold AVX2 slow extension handler (`W4-F2`).
macro_rules! impl_trans_tier {
    (
        $scan_trans_hash:ident,
        $scan_trans_direct:ident,
        $flush_trans_hash:ident,
        $flush_trans_direct:ident,
        $drain_trans_misses:ident,
        $miss_slow_trans:ident,
        [$($hash_attr:meta),*],
        [$($scalar_attr:meta),*],
        $probe_macro:ident,
        $pack_mm32:ident,
        $compact_spaced:ident,
        $extend_call:expr
    ) => {
        $(#[$hash_attr])*
        #[allow(clippy::too_many_arguments)]
        unsafe fn $scan_trans_hash<const FWD_ONLY: bool, P: PsRead, C: DiagPairOps>(
            query: &Genome,
            reference: &Genome,
            rev_ref: Option<&Genome>,
            offsets: &[u32],
            tags: &[u32],
            ps_ptr: P,
            bloom: Option<&BlockedBloom>,
            sub_bits: u32,
            hash_shift: u32,
            part_filter: bool,
            part_start: u32,
            part_end: u32,
            chunk_start: usize,
            chunk_end: usize,
            wl: usize,
            ny: u64,
            mask: u64,
            seed_mask: u64,
            rc_shift: u32,
            soft_mask: bool,
            max_rep: usize,
            fwd_opts: ExtendOptions,
            rev_opts: ExtendOptions,
            state: &mut WorkerState<'_, C>,
        ) {
            let seq_x = &query.seq;
            let scan_end = (chunk_end + wl - 1).min(seq_x.len);
            let part_bucket_base = part_start << (56 - hash_shift);
            let bloom_shift = bloom.map_or(56u32, |b| b.block_shift);
            let bloom_base = bloom.map_or(0u32, |b| part_start << b.sub_bits);
            let care_even_mask = seed_mask & 0x5555_5555_5555_5555;
            let mut batch = [TransQueryItem::default(); BATCH_SIZE];
            let mut batch_len = 0usize;
            let mut cand_buf = [MaybeUninit::<MissItem>::uninit(); CAND_BUF_CAP];
            let mut cand_len = 0usize;
            let mut miss_buf = [MaybeUninit::<MissItem>::uninit(); MISS_BUF_CAP];
            let mut miss_len = 0usize;

            seq_x.for_each_valid_run(chunk_start, scan_end, soft_mask, |rs, re| {
                if re - rs < wl {
                    return;
                }
                let mut kf = 0u64;
                let mut kr = 0u64;
                let mut idx = rs;
                let prime_end = rs + wl - 1;
                while idx < prime_end {
                    let w_idx = idx >> 5;
                    let lane = idx & 31;
                    let avail = (32 - lane).min(prime_end - idx);
                    let mut word = unsafe { *seq_x.bits.get_unchecked(w_idx) } >> (lane << 1);
                    for _ in 0..avail {
                        let b = word & 3;
                        word >>= 2;
                        kf = ((kf << 2) | b) & mask;
                        if !FWD_ONLY {
                            kr = (kr >> 2) | ((b ^ 3) << rc_shift);
                        }
                    }
                    idx += avail;
                }

                while idx < re {
                    let w_idx = idx >> 5;
                    let lane = idx & 31;
                    let avail = (32 - lane).min(re - idx);
                    let mut word = unsafe { *seq_x.bits.get_unchecked(w_idx) } >> (lane << 1);
                    let start_pos = (idx + 1 - wl) as u64;
                    for pos_x in start_pos..start_pos + avail as u64 {
                        let b = word & 3;
                        word >>= 2;
                        kf = ((kf << 2) | b) & mask;
                        if !FWD_ONLY {
                            kr = (kr >> 2) | ((b ^ 3) << rc_shift);
                        }
                        let sf_base = kf & seed_mask;
                        let sr_base = if FWD_ONLY { 0 } else { kr & seed_mask };

                        let mut rem_mask = care_even_mask;
                        let mut first = true;
                        loop {
                            let (flip_f, flip_r, flip_shift) = if first {
                                first = false;
                                (0u64, 0u64, TRANS_FLIP_NONE)
                            } else {
                                if rem_mask == 0 {
                                    break;
                                }
                                let bit2 = rem_mask.trailing_zeros();
                                rem_mask &= rem_mask - 1;
                                let fshift = rc_shift - bit2;
                                (2u64 << bit2, 2u64 << fshift, fshift as u8)
                            };
                            let sf = sf_base ^ flip_f;
                            let (canon, q_kind) = if FWD_ONLY {
                                (sf, 0u8)
                            } else {
                                let sr = sr_base ^ flip_r;
                                if sf < sr {
                                    (sf, 0u8)
                                } else if sr < sf {
                                    (sr, 1u8)
                                } else {
                                    (sf, 2u8)
                                }
                            };
                            let h = fmix64(canon);
                            if part_filter {
                                let p = (h >> 56) as u32;
                                if p < part_start || p >= part_end {
                                    continue;
                                }
                            }
                            let b_global = (h >> hash_shift) as u32;
                            let b_bucket = if part_filter {
                                b_global - part_bucket_base
                            } else {
                                b_global
                            };
                            let b_idx = b_bucket + (b_bucket >> sub_bits);
                            let bloom_blk = if part_filter {
                                ((h >> bloom_shift) as u32) - bloom_base
                            } else {
                                (h >> bloom_shift) as u32
                            };
                            unsafe {
                                *batch.get_unchecked_mut(batch_len) = TransQueryItem {
                                    pos_x,
                                    b_idx,
                                    tag: h as u32,
                                    start: 0,
                                    end: 0,
                                    bloom_blk,
                                    q_kind,
                                    flip_shift,
                                };
                            }
                            batch_len += 1;
                            if batch_len == BATCH_SIZE {
                                unsafe {
                                    $flush_trans_hash::<FWD_ONLY, P, C>(
                                        &mut batch[..BATCH_SIZE],
                                        false,
                                        &mut cand_buf,
                                        &mut cand_len,
                                        &mut miss_buf,
                                        &mut miss_len,
                                        query,
                                        reference,
                                        rev_ref,
                                        offsets,
                                        tags,
                                        ps_ptr,
                                        bloom,
                                        wl as u64,
                                        seed_mask,
                                        ny,
                                        max_rep,
                                        fwd_opts,
                                        rev_opts,
                                        state,
                                    );
                                }
                                batch_len = 0;
                            }
                        }
                    }
                    idx += avail;
                }
            });

            if batch_len > 0 || cand_len > 0 || miss_len > 0 {
                unsafe {
                    $flush_trans_hash::<FWD_ONLY, P, C>(
                        &mut batch[..batch_len],
                        true,
                        &mut cand_buf,
                        &mut cand_len,
                        &mut miss_buf,
                        &mut miss_len,
                        query,
                        reference,
                        rev_ref,
                        offsets,
                        tags,
                        ps_ptr,
                        bloom,
                        wl as u64,
                        seed_mask,
                        ny,
                        max_rep,
                        fwd_opts,
                        rev_opts,
                        state,
                    );
                }
            }
        }

        $(#[$scalar_attr])*
        #[allow(clippy::too_many_arguments)]
        unsafe fn $scan_trans_direct<
            const SPACED: bool,
            const FWD_ONLY: bool,
            P: PsRead,
            C: DiagPairOps,
        >(
            query: &Genome,
            reference: &Genome,
            rev_ref: Option<&Genome>,
            offsets: &[u32],
            ps_ptr: P,
            sub_bits: u32,
            part_filter: bool,
            part_start: u32,
            part_end: u32,
            chunk_start: usize,
            chunk_end: usize,
            wl: usize,
            ny: u64,
            mask: u64,
            seed_mask: u64,
            pext_plan: SpacedPextPlan,
            rc_shift: u32,
            soft_mask: bool,
            max_rep: usize,
            fwd_opts: ExtendOptions,
            rev_opts: ExtendOptions,
            state: &mut WorkerState<'_, C>,
        ) {
            let seq_x = &query.seq;
            let scan_end = (chunk_end + wl - 1).min(seq_x.len);
            let part_bucket_base = part_start << sub_bits;
            let weight = if SPACED {
                (seed_mask.count_ones() / 2) as usize
            } else {
                wl
            };
            let mut batch = [TransQueryItem::default(); BATCH_SIZE];
            let mut batch_len = 0usize;
            let mut cand_buf = [MaybeUninit::<MissItem>::uninit(); CAND_BUF_CAP];
            let mut cand_len = 0usize;
            let mut miss_buf = [MaybeUninit::<MissItem>::uninit(); MISS_BUF_CAP];
            let mut miss_len = 0usize;
            let use_l2_part = use_cpu_l2_part(offsets.len(), false, true);
            if use_l2_part {
                state.part_scratch.clear_batch();
            }

            macro_rules! flush_part_direct_t1 {
                () => {{
                    let mut scratch = std::mem::take(&mut state.part_scratch);
                    let n = scratch.len();
                    let status = unsafe { scratch.gather(offsets, ps_ptr, max_rep) };
                    match status {
                        DirectGatherStatus::Empty => {}
                        DirectGatherStatus::Gathered => {
                            let g_ps = P::slice_as_ptr(&scratch);
                            let dst_off = &scratch.dst_off;
                            let mut i = 0usize;
                            while i < n {
                                let k = (n - i).min(BATCH_SIZE);
                                for j in 0..k {
                                    let idx = i + j;
                                    let entry = unsafe { *scratch.raw_probes.get_unchecked(idx) };
                                    unsafe {
                                        *batch.get_unchecked_mut(j) = TransQueryItem {
                                            pos_x: *scratch.pos_x.get_unchecked(idx),
                                            b_idx: idx as u32,
                                            tag: 0,
                                            start: 0,
                                            end: 0,
                                            bloom_blk: 0,
                                            q_kind: (entry & 3) as u8,
                                            flip_shift: TRANS_FLIP_NONE,
                                        };
                                    }
                                }
                                unsafe {
                                    $flush_trans_direct::<FWD_ONLY, P, C>(
                                        &mut batch[..k],
                                        false,
                                        &mut cand_buf,
                                        &mut cand_len,
                                        &mut miss_buf,
                                        &mut miss_len,
                                        query,
                                        reference,
                                        rev_ref,
                                        dst_off,
                                        g_ps,
                                        wl as u64,
                                        seed_mask,
                                        ny,
                                        usize::MAX,
                                        fwd_opts,
                                        rev_opts,
                                        state,
                                    );
                                }
                                i += k;
                            }
                        }
                        DirectGatherStatus::FallbackDirect => {
                            let mut i = 0usize;
                            while i < n {
                                let k = (n - i).min(BATCH_SIZE);
                                for j in 0..k {
                                    let idx = i + j;
                                    let entry = unsafe { *scratch.raw_probes.get_unchecked(idx) };
                                    unsafe {
                                        *batch.get_unchecked_mut(j) = TransQueryItem {
                                            pos_x: *scratch.pos_x.get_unchecked(idx),
                                            b_idx: ((entry >> 20) & 0x3FF_FFFF) as u32,
                                            tag: 0,
                                            start: 0,
                                            end: 0,
                                            bloom_blk: 0,
                                            q_kind: (entry & 3) as u8,
                                            flip_shift: TRANS_FLIP_NONE,
                                        };
                                    }
                                }
                                unsafe {
                                    $flush_trans_direct::<FWD_ONLY, P, C>(
                                        &mut batch[..k],
                                        false,
                                        &mut cand_buf,
                                        &mut cand_len,
                                        &mut miss_buf,
                                        &mut miss_len,
                                        query,
                                        reference,
                                        rev_ref,
                                        offsets,
                                        ps_ptr,
                                        wl as u64,
                                        seed_mask,
                                        ny,
                                        max_rep,
                                        fwd_opts,
                                        rev_opts,
                                        state,
                                    );
                                }
                                i += k;
                            }
                        }
                    }
                    scratch.clear_batch();
                    state.part_scratch = scratch;
                }};
            }

            seq_x.for_each_valid_run(chunk_start, scan_end, soft_mask, |rs, re| {
                if re - rs < wl {
                    return;
                }
                let mut kf = 0u64;
                let mut kr = 0u64;
                let mut idx = rs;
                let prime_end = rs + wl - 1;
                while idx < prime_end {
                    let w_idx = idx >> 5;
                    let lane = idx & 31;
                    let avail = (32 - lane).min(prime_end - idx);
                    let mut word = unsafe { *seq_x.bits.get_unchecked(w_idx) } >> (lane << 1);
                    for _ in 0..avail {
                        let b = word & 3;
                        word >>= 2;
                        kf = ((kf << 2) | b) & mask;
                        if !FWD_ONLY {
                            kr = (kr >> 2) | ((b ^ 3) << rc_shift);
                        }
                    }
                    idx += avail;
                }

                while idx < re {
                    let w_idx = idx >> 5;
                    let lane = idx & 31;
                    let avail = (32 - lane).min(re - idx);
                    let mut word = unsafe { *seq_x.bits.get_unchecked(w_idx) } >> (lane << 1);
                    let start_pos = (idx + 1 - wl) as u64;
                    for pos_x in start_pos..start_pos + avail as u64 {
                        let b = word & 3;
                        word >>= 2;
                        kf = ((kf << 2) | b) & mask;
                        if !FWD_ONLY {
                            kr = (kr >> 2) | ((b ^ 3) << rc_shift);
                        }
                        // Pack ONCE per query position; all `weight` T=1 neighbors are 2 XORs!
                        let pf_base = if SPACED {
                            #[allow(unused_unsafe)]
                            unsafe {
                                $compact_spaced(kf, seed_mask, pext_plan)
                            }
                        } else {
                            kf as u32
                        };
                        let pr_base = if FWD_ONLY {
                            0u32
                        } else if SPACED {
                            #[allow(unused_unsafe)]
                            unsafe {
                                $compact_spaced(kr, seed_mask, pext_plan)
                            }
                        } else {
                            kr as u32
                        };

                        for probe_idx in 0..=weight {
                            let (pf, pr) = if probe_idx == 0 {
                                (pf_base, pr_base)
                            } else {
                                let c = (probe_idx - 1) as u32;
                                (
                                    pf_base ^ (2u32 << (2 * c)),
                                    if FWD_ONLY {
                                        0
                                    } else {
                                        pr_base ^ (2u32 << (2 * (weight as u32 - 1 - c)))
                                    },
                                )
                            };
                            let (b_global, q_kind) = if FWD_ONLY {
                                (pf, 0u8)
                            } else if pf < pr {
                                (pf, 0u8)
                            } else if pr < pf {
                                (pr, 1u8)
                            } else {
                                (pf, 2u8)
                            };
                            if part_filter {
                                let p = b_global >> sub_bits;
                                if p < part_start || p >= part_end {
                                    continue;
                                }
                            }
                            let b_bucket = if part_filter {
                                b_global - part_bucket_base
                            } else {
                                b_global
                            };
                            let b_part = (b_bucket >> sub_bits) as usize;
                            let b_idx = b_bucket + (b_bucket >> sub_bits);
                            if use_l2_part {
                                state.part_scratch.push(pos_x, b_idx, b_part, q_kind);
                                if state.part_scratch.len() == PART_BATCH_CAP {
                                    flush_part_direct_t1!();
                                }
                            } else {
                                unsafe {
                                    *batch.get_unchecked_mut(batch_len) = TransQueryItem {
                                        pos_x,
                                        b_idx,
                                        tag: 0,
                                        start: 0,
                                        end: 0,
                                        bloom_blk: 0,
                                        q_kind,
                                        flip_shift: TRANS_FLIP_NONE,
                                    };
                                }
                                batch_len += 1;
                                if batch_len == BATCH_SIZE {
                                    unsafe {
                                        $flush_trans_direct::<FWD_ONLY, P, C>(
                                            &mut batch[..BATCH_SIZE],
                                            false,
                                            &mut cand_buf,
                                            &mut cand_len,
                                            &mut miss_buf,
                                            &mut miss_len,
                                            query,
                                            reference,
                                            rev_ref,
                                            offsets,
                                            ps_ptr,
                                            wl as u64,
                                            seed_mask,
                                            ny,
                                            max_rep,
                                            fwd_opts,
                                            rev_opts,
                                            state,
                                        );
                                    }
                                    batch_len = 0;
                                }
                            }
                        }
                    }
                    idx += avail;
                }
            });

            if use_l2_part && !state.part_scratch.is_empty() {
                flush_part_direct_t1!();
            }
            if batch_len > 0 || cand_len > 0 || miss_len > 0 {
                unsafe {
                    $flush_trans_direct::<FWD_ONLY, P, C>(
                        &mut batch[..batch_len],
                        true,
                        &mut cand_buf,
                        &mut cand_len,
                        &mut miss_buf,
                        &mut miss_len,
                        query,
                        reference,
                        rev_ref,
                        offsets,
                        ps_ptr,
                        wl as u64,
                        seed_mask,
                        ny,
                        max_rep,
                        fwd_opts,
                        rev_opts,
                        state,
                    );
                }
            }
        }

        $(#[$hash_attr])*
        #[inline(never)]
        #[allow(clippy::too_many_arguments)]
        unsafe fn $flush_trans_hash<const FWD_ONLY: bool, P: PsRead, C: DiagPairOps>(
            batch: &mut [TransQueryItem],
            final_flush: bool,
            cand_buf: &mut [MaybeUninit<MissItem>; CAND_BUF_CAP],
            cand_len: &mut usize,
            miss_buf: &mut [MaybeUninit<MissItem>; MISS_BUF_CAP],
            miss_len: &mut usize,
            query: &Genome,
            reference: &Genome,
            rev_ref: Option<&Genome>,
            offsets: &[u32],
            tags: &[u32],
            ps_ptr: P,
            bloom: Option<&BlockedBloom>,
            wl: u64,
            seed_mask: u64,
            ny: u64,
            max_rep: usize,
            fwd_opts: ExtendOptions,
            rev_opts: ExtendOptions,
            state: &mut WorkerState<'_, C>,
        ) {
            let y_fwd_ptr = reference.seq.bits.as_ptr();
            let y_rev_ptr = rev_ref.map_or(core::ptr::null(), |r| r.seq.bits.as_ptr());
            let collect_cov = state.coverage.is_some();
            let check_two_hit = state.two_hit_window > 0;

            macro_rules! flush_misses_trans_hash {
                ($len:expr) => {{
                    let slice = unsafe {
                        std::slice::from_raw_parts(miss_buf.as_ptr() as *const MissItem, $len)
                    };
                    match (collect_cov, check_two_hit) {
                        (false, false) => unsafe {
                            $drain_trans_misses::<true, false, false, C>(
                                slice, query, reference, rev_ref, wl, seed_mask, fwd_opts,
                                rev_opts, state,
                            );
                        },
                        (true, false) => unsafe {
                            $drain_trans_misses::<true, true, false, C>(
                                slice, query, reference, rev_ref, wl, seed_mask, fwd_opts,
                                rev_opts, state,
                            );
                        },
                        (false, true) => unsafe {
                            $drain_trans_misses::<true, false, true, C>(
                                slice, query, reference, rev_ref, wl, seed_mask, fwd_opts,
                                rev_opts, state,
                            );
                        },
                        (true, true) => unsafe {
                            $drain_trans_misses::<true, true, true, C>(
                                slice, query, reference, rev_ref, wl, seed_mask, fwd_opts,
                                rev_opts, state,
                            );
                        },
                    }
                }};
            }

            macro_rules! drain_cands_trans_hash {
                ($clen:expr) => {{
                    for ci in 0..$clen {
                        let c = unsafe { cand_buf.get_unchecked(ci).assume_init() };
                        let c_pos_x = c.pos_x;
                        let c_is_rev = (c.pos_y_rev & STRAND_BIT_MASK) != 0;
                        let c_pos_y = c.pos_y_rev & TRANS_POS_Y_MASK;
                        let diag = c_pos_x as i64 - c_pos_y as i64;
                        let covered = if !c_is_rev {
                            state.fwd_trans_cache.is_covered(diag, c_pos_x)
                        } else {
                            state
                                .rev_trans_cache
                                .as_ref()
                                .unwrap()
                                .is_covered(diag, c_pos_x)
                        };
                        if !covered {
                            if *miss_len < MISS_PREFETCH_DIST {
                                let ptr = if !c_is_rev { y_fwd_ptr } else { y_rev_ptr };
                                unsafe { prefetch_seq_y_window(ptr, c_pos_y, ny, wl) };
                            }
                            if check_two_hit {
                                if !c_is_rev {
                                    state.fwd_two_hit.as_ref().unwrap().prefetch(diag);
                                } else {
                                    state.rev_two_hit.as_ref().unwrap().prefetch(diag);
                                }
                            }
                            unsafe {
                                miss_buf.get_unchecked_mut(*miss_len).write(c);
                            }
                            *miss_len += 1;
                            if *miss_len == MISS_BUF_CAP {
                                flush_misses_trans_hash!(MISS_BUF_CAP);
                                *miss_len = 0;
                            }
                        }
                    }
                }};
            }

            macro_rules! push_trans_hash_cand {
                ($is_rev:expr, $pos_x:expr, $pos_y:expr, $flip_shift:expr) => {{
                    let diag = $pos_x as i64 - $pos_y as i64;
                    if !$is_rev {
                        state.fwd_trans_cache.prefetch(diag);
                    } else {
                        state.rev_trans_cache.as_ref().unwrap().prefetch(diag);
                    }
                    let mut packed = ($pos_y & TRANS_POS_Y_MASK)
                        | (($flip_shift as u64) << TRANS_FLIP_SHIFT_POS);
                    if $is_rev {
                        packed |= STRAND_BIT_MASK;
                    }
                    unsafe {
                        cand_buf.get_unchecked_mut(*cand_len).write(MissItem {
                            pos_x: $pos_x,
                            pos_y_rev: packed,
                        });
                    }
                    *cand_len += 1;
                    if *cand_len == CAND_BUF_CAP {
                        drain_cands_trans_hash!(CAND_BUF_CAP);
                        *cand_len = 0;
                    }
                }};
            }

            if !batch.is_empty() {
                let off_ptr = offsets.as_ptr();
                let tags_ptr = tags.as_ptr();
                let mut survivors = [0u8; BATCH_SIZE];
                let n_surv: usize;

                if let Some(bloom) = bloom {
                    let bloom_ptr = bloom.blocks.as_ptr();
                    for item in batch.iter() {
                        prefetch_t1(unsafe { bloom_ptr.add(item.bloom_blk as usize) });
                    }
                    let ns =
                        unsafe { filter_bloom_batch_trans(bloom, batch, off_ptr, &mut survivors) };
                    state.bloom_rejected += (batch.len() - ns) as u64;
                    n_surv = ns;
                } else {
                    for (i, item) in batch.iter().enumerate() {
                        prefetch_t2(unsafe { off_ptr.add(item.b_idx as usize) });
                        unsafe { *survivors.get_unchecked_mut(i) = i as u8 };
                    }
                    n_surv = batch.len();
                }

                if n_surv > 0 {
                    for &idx in &survivors[..n_surv] {
                        let item = unsafe { batch.get_unchecked_mut(idx as usize) };
                        let b_idx = item.b_idx as usize;
                        let s = unsafe { *off_ptr.add(b_idx) };
                        let e = unsafe { *off_ptr.add(b_idx + 1) };
                        item.start = s;
                        item.end = e;
                        if s < e {
                            prefetch_t2(unsafe { tags_ptr.add(s as usize) });
                        }
                    }

                    let mut hits = [0u8; BATCH_SIZE];
                    let mut n_hits = 0usize;
                    for &idx in &survivors[..n_surv] {
                        let item = unsafe { batch.get_unchecked_mut(idx as usize) };
                        let s = item.start as usize;
                        let e = item.end as usize;
                        if s == e {
                            continue;
                        }
                        let (lo, hi) = $probe_macro!(tags, tags_ptr, s, e, item.tag);
                        item.start = lo as u32;
                        item.end = hi as u32;
                        if lo < hi {
                            unsafe {
                                ps_ptr.prefetch_at(lo);
                                *hits.get_unchecked_mut(n_hits) = idx;
                            }
                            n_hits += 1;
                        }
                    }

                    for &hit_idx in &hits[..n_hits] {
                        let item = unsafe { *batch.get_unchecked(hit_idx as usize) };
                        let lo = item.start as usize;
                        let hi = item.end as usize;
                        let total = hi - lo;
                        let step = if total > max_rep {
                            (total / max_rep).max(1)
                        } else {
                            1
                        };
                        if lo + 16 < hi {
                            unsafe { ps_ptr.prefetch_at(lo + 16) };
                        }
                        let mut pf_next = lo + 32;
                        let pos_x = item.pos_x;
                        let flip_shift = item.flip_shift;
                        let mut idx = lo;

                        if FWD_ONLY {
                            state.word_matches += 1;
                            state.raw_hits += ((total - 1) / step + 1) as u64;
                            while idx < hi {
                                if idx + 16 >= pf_next && pf_next < hi {
                                    unsafe { ps_ptr.prefetch_at(pf_next) };
                                    pf_next += 16;
                                }
                                let (pos_y, _) = unsafe { ps_ptr.unpack_at(idx) };
                                idx += step;
                                push_trans_hash_cand!(false, pos_x, pos_y, flip_shift);
                            }
                        } else {
                            let q_kind = item.q_kind;
                            let mut matched_any = false;
                            while idx < hi {
                                if idx + 16 >= pf_next && pf_next < hi {
                                    unsafe { ps_ptr.prefetch_at(pf_next) };
                                    pf_next += 16;
                                }
                                let (pos_y, r_strand) = unsafe { ps_ptr.unpack_at(idx) };
                                idx += step;
                                if q_kind == 2 {
                                    matched_any = true;
                                    state.raw_hits += 1;
                                    push_trans_hash_cand!(false, pos_x, pos_y, flip_shift);
                                    if rev_ref.is_some() {
                                        state.raw_hits += 1;
                                        let rev_pos_y = ny - pos_y - wl;
                                        push_trans_hash_cand!(true, pos_x, rev_pos_y, flip_shift);
                                    }
                                } else if r_strand == q_kind {
                                    matched_any = true;
                                    state.raw_hits += 1;
                                    push_trans_hash_cand!(false, pos_x, pos_y, flip_shift);
                                } else if rev_ref.is_some() {
                                    matched_any = true;
                                    state.raw_hits += 1;
                                    let rev_pos_y = ny - pos_y - wl;
                                    push_trans_hash_cand!(true, pos_x, rev_pos_y, flip_shift);
                                }
                            }
                            if matched_any {
                                state.word_matches += 1;
                            }
                        }
                    }
                }
            }

            if final_flush {
                if *cand_len > 0 {
                    drain_cands_trans_hash!(*cand_len);
                    *cand_len = 0;
                }
                if *miss_len > 0 {
                    flush_misses_trans_hash!(*miss_len);
                    *miss_len = 0;
                }
            }
        }

        $(#[$scalar_attr])*
        #[inline(never)]
        #[allow(clippy::too_many_arguments)]
        unsafe fn $flush_trans_direct<const FWD_ONLY: bool, P: PsRead, C: DiagPairOps>(
            batch: &mut [TransQueryItem],
            final_flush: bool,
            cand_buf: &mut [MaybeUninit<MissItem>; CAND_BUF_CAP],
            cand_len: &mut usize,
            miss_buf: &mut [MaybeUninit<MissItem>; MISS_BUF_CAP],
            miss_len: &mut usize,
            query: &Genome,
            reference: &Genome,
            rev_ref: Option<&Genome>,
            offsets: &[u32],
            ps_ptr: P,
            wl: u64,
            seed_mask: u64,
            ny: u64,
            max_rep: usize,
            fwd_opts: ExtendOptions,
            rev_opts: ExtendOptions,
            state: &mut WorkerState<'_, C>,
        ) {
            let y_fwd_ptr = reference.seq.bits.as_ptr();
            let y_rev_ptr = rev_ref.map_or(core::ptr::null(), |r| r.seq.bits.as_ptr());
            let collect_cov = state.coverage.is_some();
            let check_two_hit = state.two_hit_window > 0;

            macro_rules! flush_misses_trans_direct {
                ($len:expr) => {{
                    let slice = unsafe {
                        std::slice::from_raw_parts(miss_buf.as_ptr() as *const MissItem, $len)
                    };
                    match (collect_cov, check_two_hit) {
                        (false, false) => unsafe {
                            $drain_trans_misses::<false, false, false, C>(
                                slice, query, reference, rev_ref, wl, seed_mask, fwd_opts,
                                rev_opts, state,
                            );
                        },
                        (true, false) => unsafe {
                            $drain_trans_misses::<false, true, false, C>(
                                slice, query, reference, rev_ref, wl, seed_mask, fwd_opts,
                                rev_opts, state,
                            );
                        },
                        (false, true) => unsafe {
                            $drain_trans_misses::<false, false, true, C>(
                                slice, query, reference, rev_ref, wl, seed_mask, fwd_opts,
                                rev_opts, state,
                            );
                        },
                        (true, true) => unsafe {
                            $drain_trans_misses::<false, true, true, C>(
                                slice, query, reference, rev_ref, wl, seed_mask, fwd_opts,
                                rev_opts, state,
                            );
                        },
                    }
                }};
            }

            macro_rules! drain_cands_trans_direct {
                ($clen:expr) => {{
                    for ci in 0..$clen {
                        let c = unsafe { cand_buf.get_unchecked(ci).assume_init() };
                        let c_pos_x = c.pos_x;
                        let c_is_rev = (c.pos_y_rev & STRAND_BIT_MASK) != 0;
                        let c_pos_y = c.pos_y_rev & TRANS_POS_Y_MASK;
                        let diag = c_pos_x as i64 - c_pos_y as i64;
                        let covered = if !c_is_rev {
                            state.fwd_trans_cache.is_covered(diag, c_pos_x)
                        } else {
                            state
                                .rev_trans_cache
                                .as_ref()
                                .unwrap()
                                .is_covered(diag, c_pos_x)
                        };
                        if !covered {
                            if *miss_len < MISS_PREFETCH_DIST {
                                let ptr = if !c_is_rev { y_fwd_ptr } else { y_rev_ptr };
                                unsafe { prefetch_seq_y_window(ptr, c_pos_y, ny, wl) };
                            }
                            if check_two_hit {
                                if !c_is_rev {
                                    state.fwd_two_hit.as_ref().unwrap().prefetch(diag);
                                } else {
                                    state.rev_two_hit.as_ref().unwrap().prefetch(diag);
                                }
                            }
                            unsafe {
                                miss_buf.get_unchecked_mut(*miss_len).write(c);
                            }
                            *miss_len += 1;
                            if *miss_len == MISS_BUF_CAP {
                                flush_misses_trans_direct!(MISS_BUF_CAP);
                                *miss_len = 0;
                            }
                        }
                    }
                }};
            }

            macro_rules! push_trans_direct_cand {
                ($is_rev:expr, $pos_x:expr, $pos_y:expr) => {{
                    let diag = $pos_x as i64 - $pos_y as i64;
                    if !$is_rev {
                        state.fwd_trans_cache.prefetch(diag);
                    } else {
                        state.rev_trans_cache.as_ref().unwrap().prefetch(diag);
                    }
                    let mut packed = ($pos_y & TRANS_POS_Y_MASK)
                        | ((TRANS_FLIP_NONE as u64) << TRANS_FLIP_SHIFT_POS);
                    if $is_rev {
                        packed |= STRAND_BIT_MASK;
                    }
                    unsafe {
                        cand_buf.get_unchecked_mut(*cand_len).write(MissItem {
                            pos_x: $pos_x,
                            pos_y_rev: packed,
                        });
                    }
                    *cand_len += 1;
                    if *cand_len == CAND_BUF_CAP {
                        drain_cands_trans_direct!(CAND_BUF_CAP);
                        *cand_len = 0;
                    }
                }};
            }

            if !batch.is_empty() {
                let off_ptr = offsets.as_ptr();
                for item in batch.iter() {
                    prefetch_t2(unsafe { off_ptr.add(item.b_idx as usize) });
                }
                for item in batch.iter_mut() {
                    let b_idx = item.b_idx as usize;
                    let s = unsafe { *off_ptr.add(b_idx) };
                    let e = unsafe { *off_ptr.add(b_idx + 1) };
                    item.start = s;
                    item.end = e;
                    if s < e {
                        unsafe { ps_ptr.prefetch_at(s as usize) };
                    }
                }

                for item in batch.iter() {
                    let lo = item.start as usize;
                    let hi = item.end as usize;
                    if lo == hi {
                        continue;
                    }
                    let total = hi - lo;
                    let step = if total > max_rep {
                        (total / max_rep).max(1)
                    } else {
                        1
                    };
                    if lo + 16 < hi {
                        unsafe { ps_ptr.prefetch_at(lo + 16) };
                    }
                    let mut pf_next = lo + 32;
                    let pos_x = item.pos_x;
                    let mut idx = lo;

                    if FWD_ONLY {
                        state.word_matches += 1;
                        state.raw_hits += ((total - 1) / step + 1) as u64;
                        while idx < hi {
                            if idx + 16 >= pf_next && pf_next < hi {
                                unsafe { ps_ptr.prefetch_at(pf_next) };
                                pf_next += 16;
                            }
                            let (pos_y, _) = unsafe { ps_ptr.unpack_at(idx) };
                            idx += step;
                            push_trans_direct_cand!(false, pos_x, pos_y);
                        }
                    } else {
                        let q_kind = item.q_kind;
                        let mut matched_any = false;
                        while idx < hi {
                            if idx + 16 >= pf_next && pf_next < hi {
                                unsafe { ps_ptr.prefetch_at(pf_next) };
                                pf_next += 16;
                            }
                            let (pos_y, r_strand) = unsafe { ps_ptr.unpack_at(idx) };
                            idx += step;
                            if q_kind == 2 {
                                matched_any = true;
                                state.raw_hits += 1;
                                push_trans_direct_cand!(false, pos_x, pos_y);
                                if rev_ref.is_some() {
                                    state.raw_hits += 1;
                                    let rev_pos_y = ny - pos_y - wl;
                                    push_trans_direct_cand!(true, pos_x, rev_pos_y);
                                }
                            } else if r_strand == q_kind {
                                matched_any = true;
                                state.raw_hits += 1;
                                push_trans_direct_cand!(false, pos_x, pos_y);
                            } else if rev_ref.is_some() {
                                matched_any = true;
                                state.raw_hits += 1;
                                let rev_pos_y = ny - pos_y - wl;
                                push_trans_direct_cand!(true, pos_x, rev_pos_y);
                            }
                        }
                        if matched_any {
                            state.word_matches += 1;
                        }
                    }
                }
            }

            if final_flush {
                if *cand_len > 0 {
                    drain_cands_trans_direct!(*cand_len);
                    *cand_len = 0;
                }
                if *miss_len > 0 {
                    flush_misses_trans_direct!(*miss_len);
                    *miss_len = 0;
                }
            }
        }

        /// Pure-scalar (zero AVX2 / zero `vzeroupper`) `--transitions 1` Stage-3c miss drainer.
        $(#[$scalar_attr])*
        #[inline(never)]
        #[allow(clippy::too_many_arguments)]
        unsafe fn $drain_trans_misses<
            const VERIFY_SEED: bool,
            const COLLECT_COV: bool,
            const CHECK_TWO_HIT: bool,
            C: DiagPairOps,
        >(
            miss_buf: &[MissItem],
            query: &Genome,
            reference: &Genome,
            rev_ref: Option<&Genome>,
            wl: u64,
            seed_mask: u64,
            fwd_opts: ExtendOptions,
            rev_opts: ExtendOptions,
            state: &mut WorkerState<'_, C>,
        ) {
            let t_drain = state.prof_enabled.then(Instant::now);
            let seq_x = &query.seq;
            let y_fwd_ptr = reference.seq.bits.as_ptr();
            let y_rev_ptr = rev_ref.map_or(core::ptr::null(), |r| r.seq.bits.as_ptr());
            let ny = reference.seq.len as u64;
            let default_fixed = fwd_opts.fixed_length && fwd_opts.scoring.is_default_gecko();
            let weighted_lut = if fwd_opts.fixed_length && !default_fixed {
                state.weighted_lut
            } else {
                None
            };
            let min_len = fwd_opts.min_length;
            let mut updated_diag_mask = 0u64;

            for (mi, &m) in miss_buf.iter().enumerate() {
                if mi + MISS_PREFETCH_DIST < miss_buf.len() {
                    let pm = unsafe { *miss_buf.get_unchecked(mi + MISS_PREFETCH_DIST) };
                    let p_rev = (pm.pos_y_rev & STRAND_BIT_MASK) != 0;
                    let p_pos_y = pm.pos_y_rev & TRANS_POS_Y_MASK;
                    let ptr = if !p_rev { y_fwd_ptr } else { y_rev_ptr };
                    unsafe { prefetch_seq_y_window(ptr, p_pos_y, ny, wl) };
                }

                let pos_x = m.pos_x;
                let is_rev = (m.pos_y_rev & STRAND_BIT_MASK) != 0;
                let pos_y = m.pos_y_rev & TRANS_POS_Y_MASK;
                let flip_shift = ((m.pos_y_rev >> TRANS_FLIP_SHIFT_POS) & 63) as u8;
                let diag = pos_x as i64 - pos_y as i64;
                let diag_bit = 1u64 << (((diag as u64).wrapping_mul(FIB_MULT)) >> 58);

                if (updated_diag_mask & diag_bit) != 0 {
                    if !is_rev {
                        if state.fwd_trans_cache.is_covered(diag, pos_x) {
                            continue;
                        }
                    } else if state
                        .rev_trans_cache
                        .as_ref()
                        .unwrap()
                        .is_covered(diag, pos_x)
                    {
                        continue;
                    }
                }

                let (target, opts) = if !is_rev {
                    (reference, fwd_opts)
                } else {
                    (rev_ref.unwrap(), rev_opts)
                };
                let seq_y = &target.seq;

                let seed_diff = seq_x.load_32(pos_x as usize) ^ seq_y.load_32(pos_y as usize);
                if VERIFY_SEED {
                    let flip_r = if flip_shift == TRANS_FLIP_NONE {
                        0u64
                    } else {
                        2u64 << flip_shift
                    };
                    if ((seed_diff ^ flip_r) & seed_mask) != 0 {
                        continue;
                    }
                }

                if CHECK_TWO_HIT {
                    let th_ok = if !is_rev {
                        state
                            .fwd_two_hit
                            .as_mut()
                            .unwrap()
                            .accept(diag, pos_x, wl, state.two_hit_window as u64)
                    } else {
                        state
                            .rev_two_hit
                            .as_mut()
                            .unwrap()
                            .accept(diag, pos_x, wl, state.two_hit_window as u64)
                    };
                    if !th_ok {
                        state.two_hit_dropped += 1;
                        continue;
                    }
                }

                let (seed_ident, seed_score) =
                    seed_init_stats_from_diff(seed_diff, wl, opts.scoring, true);
                state.hits_used += 1;

                if default_fixed {
                    if let Some(rej) = unsafe {
                        try_fast_short_reject_auto::<COLLECT_COV, _>(
                            seq_x,
                            seq_y,
                            pos_x,
                            pos_y,
                            wl,
                            seed_score,
                            min_len,
                            |mm_even| $pack_mm32(mm_even),
                        )
                    } {
                        if COLLECT_COV && let Some(cov) = state.coverage.as_mut() {
                            cov.record_unit_exact(rej.length, rej.u_max);
                        }
                        state.fast_rejects += 1;
                        if if COLLECT_COV {
                            rej.fwd_best > 0
                        } else {
                            rej.fwd_best >= MIN_NOISE_SKIP_BP
                        } {
                            let prefix_nonneg = seed_score >= 0
                                && all_seed_prefixes_nonneg(seed_diff, wl, opts.scoring);
                            let max_x = pos_x + rej.fwd_best as u64;
                            let min_x = if prefix_nonneg { 0 } else { pos_x + wl };
                            if prefix_nonneg || max_x >= min_x {
                                if !is_rev {
                                    state.fwd_trans_cache.update_noise(diag, min_x, max_x);
                                } else {
                                    state
                                        .rev_trans_cache
                                        .as_mut()
                                        .unwrap()
                                        .update_noise(diag, min_x, max_x);
                                }
                                updated_diag_mask |= diag_bit;
                            }
                        }
                        continue;
                    }
                } else if let Some(wlut) = weighted_lut
                    && let Some(rej) = try_fast_short_reject_weighted_auto::<COLLECT_COV>(
                        seq_x,
                        seq_y,
                        pos_x,
                        pos_y,
                        wl,
                        seed_score,
                        min_len,
                        opts.min_similarity,
                        wlut,
                    )
                {
                    if COLLECT_COV && let Some(cov) = state.coverage.as_mut() {
                        let max_possible = (rej.length as f64) * (opts.scoring.match_score as f64);
                        let sim = ((rej.score as f64) * 100.0 / max_possible) as f32;
                        cov.record(rej.length as u64, sim);
                    }
                    state.fast_rejects += 1;
                    if rej.skip_safe
                        && if COLLECT_COV {
                            rej.fwd_best > 0
                        } else {
                            rej.fwd_best >= MIN_NOISE_SKIP_BP
                        }
                    {
                        let prefix_nonneg = seed_score >= 0
                            && all_seed_prefixes_nonneg(seed_diff, wl, opts.scoring);
                        let max_x = pos_x + rej.fwd_best as u64;
                        let min_x = if prefix_nonneg { 0 } else { pos_x + wl };
                        if prefix_nonneg || max_x >= min_x {
                            if !is_rev {
                                state.fwd_trans_cache.update_noise(diag, min_x, max_x);
                            } else {
                                state
                                    .rev_trans_cache
                                    .as_mut()
                                    .unwrap()
                                    .update_noise(diag, min_x, max_x);
                            }
                            updated_diag_mask |= diag_bit;
                        }
                    }
                    continue;
                }

                let t_slow = state.prof_enabled.then(Instant::now);
                state.slow_hits += 1;
                let prefix_nonneg =
                    seed_score >= 0 && all_seed_prefixes_nonneg(seed_diff, wl, opts.scoring);
                unsafe {
                    $miss_slow_trans::<COLLECT_COV, C>(
                        is_rev,
                        diag,
                        pos_x,
                        pos_y,
                        seed_ident,
                        seed_score,
                        prefix_nonneg,
                        query,
                        target,
                        opts,
                        state,
                    );
                }
                updated_diag_mask |= diag_bit;
                if let Some(ts) = t_slow {
                    state.slow_ext_ns += ts.elapsed().as_nanos() as u64;
                }
            }
            if let Some(td) = t_drain {
                state.drain_ns += td.elapsed().as_nanos() as u64;
            }
        }

        $(#[$hash_attr])*
        #[cold]
        #[inline(never)]
        #[allow(clippy::too_many_arguments)]
        unsafe fn $miss_slow_trans<const COLLECT_COV: bool, C: DiagPairOps>(
            is_rev: bool,
            diag: i64,
            pos_x: u64,
            pos_y: u64,
            seed_ident: u64,
            seed_score: i64,
            prefix_nonneg: bool,
            query: &Genome,
            target: &Genome,
            opts: ExtendOptions,
            state: &mut WorkerState<'_, C>,
        ) {
            let cx_x = state.sp_x_cursor_for(&query.seq.special_runs, pos_x);
            let cov_opt = if COLLECT_COV {
                state.coverage.as_mut()
            } else {
                None
            };
            let outcome = ($extend_call)(
                Hit { diag, pos_x },
                query,
                target,
                opts,
                seed_ident,
                seed_score,
                cx_x,
                cov_opt,
            );
            let wl_u64 = opts.word_length as u64;
            if let Some(frag) = outcome.fragment {
                if seed_score >= 0 {
                    let max_x = outcome.xfil_max.saturating_sub(wl_u64 - 1);
                    let min_x = if prefix_nonneg { 0 } else { pos_x + wl_u64 };
                    if (prefix_nonneg && max_x > pos_x) || (!prefix_nonneg && max_x >= min_x) {
                        if !is_rev {
                            state.fwd_trans_cache.update_hsp(diag, min_x, max_x);
                        } else {
                            state
                                .rev_trans_cache
                                .as_mut()
                                .unwrap()
                                .update_hsp(diag, min_x, max_x);
                        }
                    }
                }
                state.fragments.push(frag);
            } else if outcome.exceeded_min_len || outcome.xfil_max > pos_x + 256 {
                if prefix_nonneg {
                    // Soundness invariant (even under T=1 if a skipped hit `q` at `d = b * wl` has
                    // `seed_score(q) < 0`): `run_max[b] <= suf_min[b + 1]` guarantees
                    // `S(d + wl + 1) - S(d) >= 0`, so `q` either recovers on step 1 into the
                    // identical `S(k) - S(d)` trajectory to `xfil_max` (with `S(d) > 0` from
                    // `blk_min[0..safe_b] > 0`) or cannot beat `pos_x`.
                    let skip_end = exact_rejected_skip_checked_spaced(
                        &query.seq,
                        &target.seq,
                        pos_x,
                        pos_y,
                        outcome.xfil_max,
                        opts.word_length,
                        opts.scoring,
                        true,
                        true,
                        state.weighted_lut,
                        &mut state.skip_scratch,
                    );
                    if skip_end > pos_x {
                        if !is_rev {
                            state.fwd_trans_cache.update_hsp(diag, 0, skip_end);
                        } else {
                            state
                                .rev_trans_cache
                                .as_mut()
                                .unwrap()
                                .update_hsp(diag, 0, skip_end);
                        }
                    }
                }
            } else if seed_score >= 0 {
                let max_x = outcome.xfil_max.saturating_sub(wl_u64 - 1);
                let min_x = if prefix_nonneg { 0 } else { pos_x + wl_u64 };
                if (prefix_nonneg && max_x > pos_x) || (!prefix_nonneg && max_x >= min_x) {
                    if !is_rev {
                        state.fwd_trans_cache.update_noise(diag, min_x, max_x);
                    } else {
                        state
                            .rev_trans_cache
                            .as_mut()
                            .unwrap()
                            .update_noise(diag, min_x, max_x);
                    }
                }
            }
        }
    };
}

#[cfg(target_arch = "x86_64")]
impl_trans_tier!(
    scan_trans_hash_avx2_bmi2,
    scan_trans_direct_bmi2_popcnt,
    flush_trans_hash_avx2_bmi2,
    flush_trans_direct_bmi2_popcnt,
    drain_trans_misses_bmi2_popcnt,
    miss_slow_trans_avx2_bmi2,
    [target_feature(enable = "avx2,bmi2,popcnt")],
    [target_feature(enable = "bmi2,popcnt")],
    probe_bucket_avx2_inline,
    pack_mm32_bmi2,
    compact_spaced_bmi2,
    |h, gx, gy, opts, si, ss, cx_x, cov| unsafe {
        extend_single_hit_with_seed_avx2_bmi2(h, gx, gy, opts, si, ss, cx_x, cov)
    }
);

#[cfg(target_arch = "x86_64")]
impl_trans_tier!(
    scan_trans_hash_avx2_swar,
    scan_trans_direct_popcnt,
    flush_trans_hash_avx2_swar,
    flush_trans_direct_popcnt,
    drain_trans_misses_popcnt,
    miss_slow_trans_avx2_swar,
    [target_feature(enable = "avx2,popcnt")],
    [target_feature(enable = "popcnt")],
    probe_bucket_avx2_inline,
    pack_mm32_swar,
    compact_spaced_swar,
    |h, gx, gy, opts, si, ss, cx_x, cov| unsafe {
        extend_single_hit_with_seed_avx2_swar(h, gx, gy, opts, si, ss, cx_x, cov)
    }
);

impl_trans_tier!(
    scan_trans_hash_portable,
    scan_trans_direct_portable,
    flush_trans_hash_portable,
    flush_trans_direct_portable,
    drain_trans_misses_portable,
    miss_slow_trans_portable,
    [],
    [],
    probe_bucket_scalar_inline,
    pack_mm32_swar,
    compact_spaced_swar,
    |h, gx, gy, opts, si, ss, _cx_x, cov| {
        extend_single_hit_with_seed_portable(h, gx, gy, opts, si, ss, cov)
    }
);

macro_rules! dispatch_trans_hash_tier {
    (
        $fn_name:ident, $part_filter:expr, $fwd_only:expr,
        $ps_ptr:expr, $bloom:expr,
        $query:expr, $reference:expr, $rev_ref:expr, $offsets:expr, $tags:expr,
        $sub_bits:expr, $hash_shift:expr, $p_start:expr, $p_end:expr,
        $chunk_start:expr, $chunk_end:expr, $wl:expr, $ny:expr, $mask:expr, $seed_mask:expr,
        $rc_shift:expr, $soft_mask:expr, $max_rep:expr, $fwd_opts:expr, $rev_opts:expr, $state:expr
    ) => {
        if $fwd_only {
            unsafe {
                $fn_name::<true, _, _>(
                    $query, $reference, $rev_ref, $offsets, $tags, $ps_ptr, $bloom,
                    $sub_bits, $hash_shift, $part_filter, $p_start, $p_end, $chunk_start,
                    $chunk_end, $wl, $ny, $mask, $seed_mask, $rc_shift, $soft_mask, $max_rep,
                    $fwd_opts, $rev_opts, $state,
                );
            }
        } else {
            unsafe {
                $fn_name::<false, _, _>(
                    $query, $reference, $rev_ref, $offsets, $tags, $ps_ptr, $bloom,
                    $sub_bits, $hash_shift, $part_filter, $p_start, $p_end, $chunk_start,
                    $chunk_end, $wl, $ny, $mask, $seed_mask, $rc_shift, $soft_mask, $max_rep,
                    $fwd_opts, $rev_opts, $state,
                );
            }
        }
    };
}

macro_rules! dispatch_trans_direct_tier {
    (
        $fn_name:ident, $part_filter:expr, $is_spaced:expr, $fwd_only:expr,
        $ps_ptr:expr,
        $query:expr, $reference:expr, $rev_ref:expr, $offsets:expr,
        $sub_bits:expr, $p_start:expr, $p_end:expr,
        $chunk_start:expr, $chunk_end:expr, $wl:expr, $ny:expr, $mask:expr, $seed_mask:expr,
        $pext_plan:expr, $rc_shift:expr, $soft_mask:expr, $max_rep:expr,
        $fwd_opts:expr, $rev_opts:expr, $state:expr
    ) => {
        match ($is_spaced, $fwd_only) {
            (false, false) => unsafe {
                $fn_name::<false, false, _, _>(
                    $query, $reference, $rev_ref, $offsets, $ps_ptr, $sub_bits, $part_filter,
                    $p_start, $p_end, $chunk_start, $chunk_end, $wl, $ny, $mask, $seed_mask,
                    $pext_plan, $rc_shift, $soft_mask, $max_rep, $fwd_opts, $rev_opts, $state,
                );
            },
            (true, false) => unsafe {
                $fn_name::<true, false, _, _>(
                    $query, $reference, $rev_ref, $offsets, $ps_ptr, $sub_bits, $part_filter,
                    $p_start, $p_end, $chunk_start, $chunk_end, $wl, $ny, $mask, $seed_mask,
                    $pext_plan, $rc_shift, $soft_mask, $max_rep, $fwd_opts, $rev_opts, $state,
                );
            },
            (false, true) => unsafe {
                $fn_name::<false, true, _, _>(
                    $query, $reference, $rev_ref, $offsets, $ps_ptr, $sub_bits, $part_filter,
                    $p_start, $p_end, $chunk_start, $chunk_end, $wl, $ny, $mask, $seed_mask,
                    $pext_plan, $rc_shift, $soft_mask, $max_rep, $fwd_opts, $rev_opts, $state,
                );
            },
            (true, true) => unsafe {
                $fn_name::<true, true, _, _>(
                    $query, $reference, $rev_ref, $offsets, $ps_ptr, $sub_bits, $part_filter,
                    $p_start, $p_end, $chunk_start, $chunk_end, $wl, $ny, $mask, $seed_mask,
                    $pext_plan, $rc_shift, $soft_mask, $max_rep, $fwd_opts, $rev_opts, $state,
                );
            },
        }
    };
}

/// Opt-in 1-transition-tolerant seed scanner (`--transitions 1`, LASTZ/KegAlign `T=1` semantics),
/// using 64-item batched prefetching, hoisted `cand_buf`/`miss_buf`, AVX2 tag probing, pure-scalar
/// fast-short-reject, Proof-1 `min_x = 0`, and persistent 2-tier 32,768-slot `TransDiagCache` (`W4-F2`).
#[allow(clippy::too_many_arguments)]
fn scan_query_chunk_transitions<PS: PsSlice, C: DiagPairOps>(
    query: &Genome,
    reference: &Genome,
    rev_ref: Option<&Genome>,
    ref_index: &RefIndex,
    ps_slice: PS,
    chunk_start: usize,
    chunk_end: usize,
    wl: usize,
    ny: u64,
    mask: u64,
    rc_shift: u32,
    soft_mask: bool,
    max_rep: usize,
    fwd_opts: ExtendOptions,
    rev_opts: ExtendOptions,
    isa: IsaTier,
    state: &mut WorkerState<'_, C>,
) {
    let p_start = ref_index.part_start as u32;
    let p_end = ref_index.part_end as u32;
    let part_filter = p_start != 0 || p_end != 256;
    let is_spaced = ref_index.spaced_mask.is_some();
    let seed_mask = ref_index.spaced_mask.unwrap_or(mask);
    let fwd_only = ref_index.forward_only;
    let ps_ptr = ps_slice.as_ps_ptr();
    let dummy_plan = SpacedPextPlan { mask: 0, mv: [0; 5] };

    match (&ref_index.kind, isa) {
        #[cfg(target_arch = "x86_64")]
        (
            RefIndexKind::HashCsr {
                sub_bits,
                hash_shift,
                offsets,
                tags,
                bloom,
                ..
            },
            IsaTier::Avx2Bmi2Popcnt,
        ) => dispatch_trans_hash_tier!(
            scan_trans_hash_avx2_bmi2,
            part_filter,
            fwd_only,
            ps_ptr,
            bloom.as_ref(),
            query,
            reference,
            rev_ref,
            offsets,
            tags,
            *sub_bits,
            *hash_shift,
            p_start,
            p_end,
            chunk_start,
            chunk_end,
            wl,
            ny,
            mask,
            seed_mask,
            rc_shift,
            soft_mask,
            max_rep,
            fwd_opts,
            rev_opts,
            state
        ),
        #[cfg(target_arch = "x86_64")]
        (
            RefIndexKind::HashCsr {
                sub_bits,
                hash_shift,
                offsets,
                tags,
                bloom,
                ..
            },
            IsaTier::Avx2Popcnt,
        ) => dispatch_trans_hash_tier!(
            scan_trans_hash_avx2_swar,
            part_filter,
            fwd_only,
            ps_ptr,
            bloom.as_ref(),
            query,
            reference,
            rev_ref,
            offsets,
            tags,
            *sub_bits,
            *hash_shift,
            p_start,
            p_end,
            chunk_start,
            chunk_end,
            wl,
            ny,
            mask,
            seed_mask,
            rc_shift,
            soft_mask,
            max_rep,
            fwd_opts,
            rev_opts,
            state
        ),
        (
            RefIndexKind::HashCsr {
                sub_bits,
                hash_shift,
                offsets,
                tags,
                bloom,
                ..
            },
            IsaTier::Portable,
        ) => dispatch_trans_hash_tier!(
            scan_trans_hash_portable,
            part_filter,
            fwd_only,
            ps_ptr,
            bloom.as_ref(),
            query,
            reference,
            rev_ref,
            offsets,
            tags,
            *sub_bits,
            *hash_shift,
            p_start,
            p_end,
            chunk_start,
            chunk_end,
            wl,
            ny,
            mask,
            seed_mask,
            rc_shift,
            soft_mask,
            max_rep,
            fwd_opts,
            rev_opts,
            state
        ),
        #[cfg(target_arch = "x86_64")]
        (
            RefIndexKind::DirectCsr {
                sub_bits,
                pext_plan,
                offsets,
                ..
            },
            IsaTier::Avx2Bmi2Popcnt,
        ) => dispatch_trans_direct_tier!(
            scan_trans_direct_bmi2_popcnt,
            part_filter,
            is_spaced,
            fwd_only,
            ps_ptr,
            query,
            reference,
            rev_ref,
            offsets,
            *sub_bits,
            p_start,
            p_end,
            chunk_start,
            chunk_end,
            wl,
            ny,
            mask,
            seed_mask,
            pext_plan.unwrap_or(dummy_plan),
            rc_shift,
            soft_mask,
            max_rep,
            fwd_opts,
            rev_opts,
            state
        ),
        #[cfg(target_arch = "x86_64")]
        (
            RefIndexKind::DirectCsr {
                sub_bits,
                pext_plan,
                offsets,
                ..
            },
            IsaTier::Avx2Popcnt,
        ) => dispatch_trans_direct_tier!(
            scan_trans_direct_popcnt,
            part_filter,
            is_spaced,
            fwd_only,
            ps_ptr,
            query,
            reference,
            rev_ref,
            offsets,
            *sub_bits,
            p_start,
            p_end,
            chunk_start,
            chunk_end,
            wl,
            ny,
            mask,
            seed_mask,
            pext_plan.unwrap_or(dummy_plan),
            rc_shift,
            soft_mask,
            max_rep,
            fwd_opts,
            rev_opts,
            state
        ),
        (
            RefIndexKind::DirectCsr {
                sub_bits,
                pext_plan,
                offsets,
                ..
            },
            IsaTier::Portable,
        ) => dispatch_trans_direct_tier!(
            scan_trans_direct_portable,
            part_filter,
            is_spaced,
            fwd_only,
            ps_ptr,
            query,
            reference,
            rev_ref,
            offsets,
            *sub_bits,
            p_start,
            p_end,
            chunk_start,
            chunk_end,
            wl,
            ny,
            mask,
            seed_mask,
            pext_plan.unwrap_or(dummy_plan),
            rc_shift,
            soft_mask,
            max_rep,
            fwd_opts,
            rev_opts,
            state
        ),
    }
}

/// Sort merged fragments and remove any fragment fully contained within a preceding fragment
/// on the same `(strand, diag, seq_x, seq_y)`.
pub fn dedup_fragments(fragments: &mut Vec<Fragment>) {
    if fragments.len() <= 1 {
        return;
    }
    let sort_key = |f: &Fragment| {
        (
            f.strand,
            f.diag,
            f.seq_x,
            f.seq_y,
            f.x_start,
            Reverse(f.x_end),
            Reverse(f.score),
        )
    };
    if fragments.len() >= 32_768 {
        fragments.par_sort_unstable_by_key(sort_key);
    } else {
        fragments.sort_unstable_by_key(sort_key);
    }

    let mut write = 1usize;
    for read in 1..fragments.len() {
        let prev = &fragments[write - 1];
        let cur = &fragments[read];
        let contained = cur.strand == prev.strand
            && cur.diag == prev.diag
            && cur.seq_x == prev.seq_x
            && cur.seq_y == prev.seq_y
            && cur.x_end <= prev.x_end;
        if !contained {
            if write != read {
                fragments[write] = fragments[read].clone();
            }
            write += 1;
        }
    }
    fragments.truncate(write);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::extend::{Scoring, extend_single_hit_outcome};
    use crate::spaced::SpacedSeed;

    #[test]
    fn dedup_removes_identical_and_contained_fragments_only() {
        let mk = |strand, diag, seq_x, seq_y, x_start, x_end, score| Fragment {
            diag,
            x_start,
            y_start: x_start,
            x_end,
            y_end: x_end,
            length: x_end - x_start + 1,
            ident: x_end - x_start + 1,
            score,
            similarity: 100.0,
            seq_x,
            seq_y,
            block: 0,
            strand,
        };

        let mut frags = vec![
            mk('f', 10, 0, 0, 100, 200, 400),
            mk('f', 10, 0, 0, 100, 200, 400), // exact duplicate
            mk('f', 10, 0, 0, 120, 180, 240), // strictly contained
            mk('f', 10, 0, 0, 150, 250, 400), // overlapping but extends further -> keep
            mk('f', 10, 1, 0, 120, 180, 240), // different seq_x -> keep
            mk('r', 10, 0, 0, 100, 200, 400), // different strand -> keep
        ];

        dedup_fragments(&mut frags);
        assert_eq!(frags.len(), 4);
    }

    #[test]
    fn fast_short_reject_64_fuzz_10k_bit_exact_against_scalar_oracle() {
        let mut rng = 0x5EED_CAFE_1234_5678u64;
        let mut next_u64 = || {
            rng = rng
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            rng
        };

        let alphabet = *b"ACGT";
        let wls = [4usize, 8, 12, 16, 20, 24, 28, 32];
        let mut fast_hits = 0usize;
        let mut fast_hits_k32 = 0usize;
        let mut cov_fast = CoverageMatrix::new();
        let mut cov_oracle = CoverageMatrix::new();

        for trial in 0..10_000usize {
            let wl = wls[trial % wls.len()];
            let spaced = (trial % 3) == 0 && wl >= 8;
            let len = 260 + (next_u64() as usize % 80);
            let mut sx = vec![0u8; len];
            let mut sy = vec![0u8; len];
            let mismatch_pct = [15, 35, 55, 70, 75, 85][trial % 6];

            for i in 0..len {
                let r = next_u64();
                let bx = alphabet[((r >> 16) & 3) as usize];
                sx[i] = bx;
                let r2 = next_u64();
                sy[i] = if (r2 % 100) < mismatch_pct {
                    alphabet[(((r >> 16) + 1 + (r2 % 3)) & 3) as usize]
                } else {
                    bx
                };
            }

            let pos_x = 64 + (next_u64() as usize % 32);
            let pos_y = 64 + (next_u64() as usize % 32);
            for k in 0..wl {
                if !spaced || (k % 3) != 1 {
                    sy[pos_y + k] = sx[pos_x + k];
                }
            }

            // Inject special bases at exact +/- 64 boundaries and inside/outside window on subset.
            if trial % 11 == 0 {
                let target_pos = match trial % 4 {
                    0 => pos_x - 64,
                    1 => pos_x + wl + 63,
                    2 => pos_x - 65,
                    _ => pos_x + wl + 64,
                };
                if target_pos < len {
                    sx[target_pos] = b'N';
                }
            }

            let gx = Genome::from_records("x", [("x0", sx.as_slice())]);
            let gy = Genome::from_records("y", [("y0", sy.as_slice())]);
            let min_len = (wl as u64) + (next_u64() % 120);
            let opts = ExtendOptions {
                min_length: min_len,
                min_similarity: 60.0,
                word_length: wl,
                fixed_length: true,
                strand: 'f',
                scoring: Scoring::default(),
                spaced_seed: spaced,
            };

            let seed_diff = gx.seq.load_32(pos_x) ^ gy.seq.load_32(pos_y);
            let (_si, ss) = seed_init_stats_from_diff(seed_diff, wl as u64, opts.scoring, spaced);
            let diag = pos_x as i64 - pos_y as i64;
            let hit = Hit {
                diag,
                pos_x: pos_x as u64,
            };

            let oracle =
                extend_single_hit_outcome(hit, &gx, &gy, opts, false, false, &mut cov_oracle);

            let can_fast = (0..=128).contains(&ss)
                && !gx
                    .seq
                    .has_special_in_short_range(pos_x - 64, pos_x + wl + 64)
                && !gy
                    .seq
                    .has_special_in_short_range(pos_y - 64, pos_y + wl + 64);

            let (fast_cov, fast_nocov) = if can_fast {
                unsafe {
                    (
                        try_fast_short_reject_64::<true, _>(
                            &gx.seq,
                            &gy.seq,
                            pos_x as u64,
                            pos_y as u64,
                            wl as u64,
                            ss,
                            min_len,
                            pack_mm32_swar,
                        ),
                        try_fast_short_reject_64::<false, _>(
                            &gx.seq,
                            &gy.seq,
                            pos_x as u64,
                            pos_y as u64,
                            wl as u64,
                            ss,
                            min_len,
                            pack_mm32_swar,
                        ),
                    )
                }
            } else {
                (None, None)
            };

            assert_eq!(
                fast_cov.is_some(),
                fast_nocov.is_some(),
                "COLLECT_COV=true/false acceptance diverged on trial {trial}"
            );

            if let Some(rej) = fast_cov {
                fast_hits += 1;
                if wl == 32 && !spaced {
                    fast_hits_k32 += 1;
                }
                assert_eq!(
                    rej.fwd_best,
                    fast_nocov.unwrap().fwd_best,
                    "fwd_best diverged between COLLECT_COV true/false on trial {trial}"
                );
                assert_eq!(
                    pos_x as u64 + wl as u64 - 1 + rej.fwd_best as u64,
                    oracle.xfil_max,
                    "fwd_best != oracle.xfil_max on trial {trial}"
                );
                assert!(
                    oracle.fragment.is_none(),
                    "fast path rejected an accepted fragment on trial {trial}"
                );
                assert!(
                    !oracle.exceeded_min_len,
                    "fast path rejected length > min_len on trial {trial}"
                );
                assert!(
                    oracle.xfil_max <= pos_x as u64 + 256,
                    "fast path rejected a >256 bp span on trial {trial}"
                );
                cov_fast.record_unit_exact(rej.length, rej.u_max);
            } else {
                // Slow path falls through to exact extension.
                let _ = extend_single_hit_outcome(hit, &gx, &gy, opts, false, false, &mut cov_fast);
            }
        }

        assert!(
            fast_hits > 3_000,
            "expected substantial fast-reject rate, got {fast_hits}"
        );
        assert!(
            fast_hits_k32 > 0,
            "expected k=32 (seed_score=128) fast rejects > 0, got {fast_hits_k32}"
        );
        assert_eq!(
            cov_fast.bins, cov_oracle.bins,
            "CoverageMatrix diverged between fast and oracle"
        );
    }

    #[test]
    fn fast_short_reject_128_fuzz_10k_bit_exact_against_scalar_oracle() {
        let mut rng = 0xCAFE_BABE_8765_4321u64;
        let mut next_u64 = || {
            rng = rng
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            rng
        };

        let alphabet = *b"ACGT";
        let wls = [4usize, 8, 12, 16, 20, 24, 28, 32];
        let mut fast_hits = 0usize;
        let mut fast_hits_k32 = 0usize;
        let mut cov_fast = CoverageMatrix::new();
        let mut cov_oracle = CoverageMatrix::new();

        for trial in 0..10_000usize {
            let wl = wls[trial % wls.len()];
            let spaced = (trial % 4) == 0 && wl >= 8;
            let len = 420 + (next_u64() as usize % 80);
            let mut sx = vec![0u8; len];
            let mut sy = vec![0u8; len];
            let mismatch_pct = [25, 50, 70, 75, 80, 90][trial % 6];

            for i in 0..len {
                let r = next_u64();
                let bx = alphabet[((r >> 16) & 3) as usize];
                sx[i] = bx;
                let r2 = next_u64();
                sy[i] = if (r2 % 100) < mismatch_pct {
                    alphabet[(((r >> 16) + 1 + (r2 % 3)) & 3) as usize]
                } else {
                    bx
                };
            }

            let pos_x = 128 + (next_u64() as usize % 32);
            let pos_y = 128 + (next_u64() as usize % 32);
            for k in 0..wl {
                if !spaced || (k % 3) != 1 {
                    sy[pos_y + k] = sx[pos_x + k];
                }
            }

            // Inject special bases at exact +/- 128 boundaries.
            if trial % 13 == 0 {
                let target_pos = match trial % 4 {
                    0 => pos_x - 128,
                    1 => pos_x + wl + 127,
                    2 => pos_x - 129,
                    _ => pos_x + wl + 128,
                };
                if target_pos < len {
                    sx[target_pos] = b'N';
                }
            }

            let gx = Genome::from_records("x", [("x0", sx.as_slice())]);
            let gy = Genome::from_records("y", [("y0", sy.as_slice())]);
            // Cover min_len == 160 (exact dispatch threshold), Branch B (< 288), and Branch A (>= 288).
            let min_len = match trial % 5 {
                0 => 160u64,
                1 => 200u64,
                2 => 300u64,
                3 => 1000u64,
                _ => (wl as u64) + 10 + (next_u64() % 300),
            };
            let opts = ExtendOptions {
                min_length: min_len,
                min_similarity: 60.0,
                word_length: wl,
                fixed_length: true,
                strand: 'f',
                scoring: Scoring::default(),
                spaced_seed: spaced,
            };

            let seed_diff = gx.seq.load_32(pos_x) ^ gy.seq.load_32(pos_y);
            let (_si, ss) = seed_init_stats_from_diff(seed_diff, wl as u64, opts.scoring, spaced);
            let diag = pos_x as i64 - pos_y as i64;
            let hit = Hit {
                diag,
                pos_x: pos_x as u64,
            };

            let oracle =
                extend_single_hit_outcome(hit, &gx, &gy, opts, false, false, &mut cov_oracle);

            let (fast_cov, fast_nocov) = unsafe {
                (
                    try_fast_short_reject_auto::<true, _>(
                        &gx.seq,
                        &gy.seq,
                        pos_x as u64,
                        pos_y as u64,
                        wl as u64,
                        ss,
                        min_len,
                        pack_mm32_swar,
                    ),
                    try_fast_short_reject_auto::<false, _>(
                        &gx.seq,
                        &gy.seq,
                        pos_x as u64,
                        pos_y as u64,
                        wl as u64,
                        ss,
                        min_len,
                        pack_mm32_swar,
                    ),
                )
            };

            assert_eq!(
                fast_cov.is_some(),
                fast_nocov.is_some(),
                "128-bp COLLECT_COV true/false diverged on trial {trial}"
            );

            if let Some(rej) = fast_cov {
                fast_hits += 1;
                if wl == 32 && !spaced && ss == 128 {
                    fast_hits_k32 += 1;
                }
                assert_eq!(rej.fwd_best, fast_nocov.unwrap().fwd_best);
                assert_eq!(
                    pos_x as u64 + wl as u64 - 1 + rej.fwd_best as u64,
                    oracle.xfil_max,
                    "128-bp fwd_best != oracle.xfil_max on trial {trial}"
                );
                assert!(oracle.fragment.is_none());
                assert!(!oracle.exceeded_min_len);
                assert!(rej.length <= 288);
                cov_fast.record_unit_exact(rej.length, rej.u_max);
            } else {
                let _ = extend_single_hit_outcome(hit, &gx, &gy, opts, false, false, &mut cov_fast);
            }
        }

        assert!(
            fast_hits > 5_000,
            "expected high 128-bp fast-reject rate, got {fast_hits}"
        );
        assert!(
            fast_hits_k32 > 400,
            "expected high k=32 (seed_score=128) 128-bp reject rate, got {fast_hits_k32}"
        );
        assert_eq!(
            cov_fast.bins, cov_oracle.bins,
            "128-bp CoverageMatrix diverged from oracle"
        );
    }

    #[test]
    fn diag_pair_32_and_64_are_bit_exact_contiguous_and_spaced() {
        let alphabet = *b"ACGT";
        let mut rng = 0x1122_3344_5566_7788u64;
        let mut make_dna = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
                    alphabet[((rng >> 32) & 3) as usize]
                })
                .collect()
        };
        let mut sx = make_dna(8_000);
        let mut sy = make_dna(8_000);
        // Embed homologous forward and reverse-complement blocks.
        sy[1_200..1_500].copy_from_slice(&sx[500..800]);
        let rc_blk: Vec<u8> = sx[2_000..2_300]
            .iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect();
        sy[4_000..4_300].copy_from_slice(&rc_blk);
        sx[600] = b'C'; // single SNP inside forward block

        let gx = Genome::from_records("x", [("x0", sx.as_slice())]);
        let gy = Genome::from_records("y", [("y0", sy.as_slice())]);
        let rev_y = gy.reverse_complement();

        for spaced in [None, Some(SpacedSeed::parse("w12s18").unwrap())] {
            let wl = spaced.as_ref().map_or(12, |s| s.span);
            let cfg = CompareConfig {
                word_length: wl,
                spaced_seed: spaced,
                min_length: 40,
                min_similarity: 60.0,
                freq_limit: 50,
                ..Default::default()
            };
            let idx = RefIndex::build_with_mask(
                &gy,
                wl,
                cfg.spaced_mask_2bit(),
                cfg.freq_limit,
                cfg.soft_mask,
            )
            .unwrap();
            let PosStrandVec::U32(ref v) = *idx.pos_strand_vec() else {
                panic!("expected U32 pos_strand");
            };
            let r32 = compare_streaming_typed::<&[u32], DiagPair32>(
                &gx,
                &gy,
                &idx,
                v.as_slice(),
                Some(&rev_y),
                &cfg,
                true,
                true,
            )
            .unwrap();
            let r64 = compare_streaming_typed::<&[u32], DiagPair64>(
                &gx,
                &gy,
                &idx,
                v.as_slice(),
                Some(&rev_y),
                &cfg,
                true,
                true,
            )
            .unwrap();

            assert_eq!(r32.fragments, r64.fragments);
            assert_eq!(r32.coverage.bins, r64.coverage.bins);
            assert_eq!(r32.stats.word_matches, r64.stats.word_matches);
            assert_eq!(r32.stats.raw_hits, r64.stats.raw_hits);
            assert_eq!(r32.stats.hits_used, r64.stats.hits_used);
            assert!(r32.fragments.len() >= 2);
        }
    }

    #[test]
    fn direct_and_hash_early_two_hit_filter_exact_semantics() {
        let alphabet = *b"ACGT";
        let mut rng = 0x7777_8888_9999_AAAAu64;
        let mut make_dna = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
                    alphabet[((rng >> 32) & 3) as usize]
                })
                .collect()
        };
        let alt = |b: u8| match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };

        // Test both DirectCsr (wl=10) and HashCsr (wl=16) with --two-hit 30 on forward & reverse strands.
        for &wl in &[10usize, 16] {
            let sx = make_dna(4_000);
            let mut sy = make_dna(4_000);

            // Region 1 (forward, isolated single seed only — every wl-th base mismatched outside 1 seed):
            // Embed 80 bp of 75% identity with ONLY ONE exact `wl`-mer at [200..200+wl),
            // and 1 mismatch every (wl-1) bases elsewhere -> MUST be suppressed by two-hit!
            sy[500..580].copy_from_slice(&sx[200..280]);
            for i in (wl + 2..80).step_by(wl - 1) {
                sy[500 + i] = alt(sx[200 + i]);
            }

            // Region 2 (forward, two non-overlapping exact `wl`-mers separated by 10 bp <= window=30):
            // MUST be kept by two-hit!
            sy[1_500..1_600].copy_from_slice(&sx[1_000..1_100]);
            // Put 1 mismatch between the two seeds so they are distinct non-overlapping seeds:
            sy[1_500 + wl + 3] = alt(sx[1_000 + wl + 3]);

            // Region 3 (reverse-complement dual-seed HSP): MUST be kept by two-hit!
            let rc_blk: Vec<u8> = sx[2_200..2_300]
                .iter()
                .rev()
                .map(|&b| match b {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    _ => b'A',
                })
                .collect();
            sy[2_600..2_700].copy_from_slice(&rc_blk);

            let gx = Genome::from_records("x", [("x0", sx.as_slice())]);
            let gy = Genome::from_records("y", [("y0", sy.as_slice())]);
            let rev_y = gy.reverse_complement();

            let cfg_1hit = CompareConfig {
                word_length: wl,
                min_length: 50,
                min_similarity: 65.0,
                freq_limit: 50,
                two_hit_window: None,
                ..Default::default()
            };
            let cfg_2hit = CompareConfig {
                two_hit_window: Some(30),
                ..cfg_1hit.clone()
            };
            let idx = RefIndex::build(&gy, wl, 50, true).unwrap();
            let r1 = compare_streaming(&gx, &gy, &idx, Some(&rev_y), &cfg_1hit).unwrap();
            let r2 = compare_streaming(&gx, &gy, &idx, Some(&rev_y), &cfg_2hit).unwrap();

            // Region 1 found in 1-hit, suppressed in 2-hit; Regions 2 & 3 found in both!
            assert!(
                r1.fragments
                    .iter()
                    .any(|f| f.strand == 'f' && f.x_start <= 210 && f.x_end >= 250),
                "expected 1-hit to find isolated-seed Region 1 (wl={wl})"
            );
            assert!(
                !r2.fragments
                    .iter()
                    .any(|f| f.strand == 'f' && f.x_start <= 210 && f.x_end >= 250),
                "expected 2-hit to suppress isolated-seed Region 1 (wl={wl})"
            );
            assert!(
                r2.fragments
                    .iter()
                    .any(|f| f.strand == 'f' && f.x_start <= 1_010 && f.x_end >= 1_090),
                "expected 2-hit to keep dual-seed forward Region 2 (wl={wl})"
            );
            assert!(
                r2.fragments
                    .iter()
                    .any(|f| f.strand == 'r' && f.x_start <= 2_210 && f.x_end >= 2_290),
                "expected 2-hit to keep dual-seed reverse Region 3 (wl={wl})"
            );
        }
    }

    #[test]
    fn seq_sep_short_reject_does_not_skip_next_record() {
        // Multi-FASTA where record 0 ends with an exact 16-mer (short rejected, length=16 <= 40)
        // followed immediately by SEQ_SEP and record 1 containing a valid 60-bp HSP on the SAME
        // global diagonal (`diag = 0`). Old `update_noise(pos_x + 2*wl - 1)` crossed SEQ_SEP and
        // suppressed record 1's leading seeds!
        let rec0 = "ACGTACGTCCGGTTAA"; // 16 bp exact match -> short rejected
        let rec1 = "TTGGCCAAGGTTCCAAACGTTGCAAACCTTGGCCAAGGTTCCAAACGTTGCAAACCTTGG"; // 60 bp HSP
        let gx = Genome::from_records("x", [("x0", rec0), ("x1", rec1)]);
        let gy = Genome::from_records("y", [("y0", rec0), ("y1", rec1)]);

        let cfg = CompareConfig {
            word_length: 16,
            min_length: 40,
            min_similarity: 80.0,
            freq_limit: 50,
            compare_reverse: false,
            ..Default::default()
        };
        let idx = RefIndex::build_with_mask_and_strand(&gy, 16, None, 50, true, true).unwrap();
        let res = compare_streaming(&gx, &gy, &idx, None, &cfg).unwrap();
        assert_eq!(res.fragments.len(), 1);
        assert_eq!(res.fragments[0].seq_x, 1);
        assert_eq!(res.fragments[0].seq_y, 1);
        assert_eq!(res.fragments[0].length, 60);
    }

    #[test]
    fn spaced_seed_negative_prefix_does_not_drop_hsp() {
        // Custom spaced seed `10001000100010001` (`span=17`, weight=5, 12 don't-cares).
        // Seed at `pos_x = 0` matches cares {0, 4, 8, 12, 16} + don't-cares {13, 14, 15} (8 matches)
        // and mismatches {1,2,3,5,6,7,9,10,11} (9 mismatches) -> `seed_score = -4 < 0` (dies immediately!).
        // A 20-bp exact HSP sits at `[12..32)`, so ALL of its seeds (`12..=15`) lie inside
        // `[pos_x + 1 ..= pos_x + wl - 1]` (`[1..=16]`). Old `update_noise(pos_x + wl - 1)` skipped
        // every one of them and returned 0 fragments; lossless W3-F1 recovers `[12..=31]`.
        let seed = SpacedSeed::parse("10001000100010001").unwrap();
        let mut sx = vec![b'A'; 64];
        let mut sy = vec![b'C'; 64]; // default all-mismatch background
        // Cares 0, 4, 8 match
        for &c in &[0usize, 4, 8] {
            sx[c] = b'G';
            sy[c] = b'G';
        }
        // 20-bp exact HSP at [12..32)
        let hsp = b"ACGTACGTCCGGTTAAACGT";
        sx[12..32].copy_from_slice(hsp);
        sy[12..32].copy_from_slice(hsp);

        let gx = Genome::from_records("x", [("x0", sx.as_slice())]);
        let gy = Genome::from_records("y", [("y0", sy.as_slice())]);
        let cfg = CompareConfig {
            word_length: seed.span,
            spaced_seed: Some(seed.clone()),
            min_length: 18,
            min_similarity: 90.0,
            freq_limit: 50,
            compare_reverse: false,
            ..Default::default()
        };
        let idx = RefIndex::build_with_mask_and_strand(
            &gy,
            seed.span,
            seed.gapped_mask_2bit(),
            50,
            true,
            true,
        )
        .unwrap();
        let res = compare_streaming(&gx, &gy, &idx, None, &cfg).unwrap();
        assert_eq!(
            res.fragments.len(),
            1,
            "spaced seed with negative prefix must not suppress HSP at [12..32), got {:?}",
            res.fragments
        );
        assert_eq!(res.fragments[0].x_start, 12);
        assert_eq!(res.fragments[0].x_end, 31);
        assert_eq!(res.fragments[0].length, 20);
    }

    #[test]
    fn direct_and_hash_two_hit_stale_miss_buf_parity() {
        // Reproduces the DirectCsr stale-miss_buf --two-hit bug on diagonal 0 at k=12, window=30:
        // - Hit 1 at [10..22): sets TwoHitTable[0] anchor = 10.
        // - Hit 2 + Seed 3 at [30..67): Hit 2 (pos_x=30, dist=20 <= 42) passes two-hit, updates
        //   anchor = 30, enters miss_buf, and covers [30..66] when drained. Seed 3 (pos_x=42,54)
        //   lies in the same 64-bp batch and MUST see is_covered == true instead of mutating
        //   TwoHitTable[0] to 54.
        // - Hit 4 at [85..217): 132-bp HSP with ONLY ONE exact 12-mer at pos_x=85 (1 mismatch
        //   every 11 bp afterwards). Distance from Hit 2 is 85 - 30 = 55 > 42 (must be dropped!),
        //   whereas stale anchor 54 gave 85 - 54 = 31 <= 42 (falsely emitting 1 fragment).
        let alphabet = *b"ACGT";
        let mut rng = 0x1234_5678_9ABC_DEF1u64;
        let sx: Vec<u8> = (0..300)
            .map(|_| {
                rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
                alphabet[((rng >> 32) & 3) as usize]
            })
            .collect();
        let alt = |b: u8| match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let mut sy: Vec<u8> = sx.iter().map(|&b| alt(b)).collect();
        // Hit 1: [10..22)
        sy[10..22].copy_from_slice(&sx[10..22]);
        // Hit 2 + covered follow-up seeds in the same 64-bp batch: [30..67)
        sy[30..67].copy_from_slice(&sx[30..67]);
        // Hit 4: isolated-seed 132-bp HSP at [85..217)
        sy[85..217].copy_from_slice(&sx[85..217]);
        for pos in (97..217).step_by(11) {
            sy[pos] = alt(sx[pos]);
        }

        let gx = Genome::from_records("x", [("x0", sx.as_slice())]);
        let gy_hash = Genome::from_records("y_hash", [("y0", sy.as_slice())]);
        // Contig 1 of 8.4 Mb 'N's forces RefIndex to choose DirectCsr at wl=12 without adding any
        // extra valid k-mers to the index.
        let pad_n = vec![b'N'; 8_400_000];
        let gy_direct = Genome::from_records(
            "y_direct",
            [("y0", sy.as_slice()), ("pad", pad_n.as_slice())],
        );

        let cfg = CompareConfig {
            word_length: 12,
            min_length: 100,
            min_similarity: 75.0,
            freq_limit: 50,
            compare_reverse: false,
            two_hit_window: Some(30),
            ..Default::default()
        };

        let idx_hash =
            RefIndex::build_with_mask_and_strand(&gy_hash, 12, None, 50, true, false).unwrap();
        let idx_direct =
            RefIndex::build_with_mask_and_strand(&gy_direct, 12, None, 50, true, false).unwrap();
        assert!(!idx_hash.is_direct(), "expected HashCsr for short k=12 ref");
        assert!(
            idx_direct.is_direct(),
            "expected DirectCsr for >=8.4 Mb k=12 ref"
        );

        let res_hash = compare_streaming(&gx, &gy_hash, &idx_hash, None, &cfg).unwrap();
        let res_direct = compare_streaming(&gx, &gy_direct, &idx_direct, None, &cfg).unwrap();

        assert!(
            res_hash.fragments.is_empty(),
            "HashCsr must drop Hit 4 (55 > 42 from Hit 2), got {:?}",
            res_hash.fragments
        );
        assert_eq!(
            res_direct.fragments, res_hash.fragments,
            "DirectCsr and HashCsr must produce identical --two-hit results on contig 0 (fwd)"
        );

        // Also verify reverse-strand parity (`rev_cache` + `rev_two_hit` inside `push_direct_miss!`).
        let sy_rc: Vec<u8> = sy
            .iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect();
        let gy_hash_rc = Genome::from_records("y_hash_rc", [("y0", sy_rc.as_slice())]);
        let gy_direct_rc = Genome::from_records(
            "y_direct_rc",
            [("y0", sy_rc.as_slice()), ("pad", pad_n.as_slice())],
        );
        let rev_hash = gy_hash_rc.reverse_complement();
        let rev_direct = gy_direct_rc.reverse_complement();
        let cfg_rev = CompareConfig {
            compare_reverse: true,
            ..cfg
        };
        let idx_hash_rc =
            RefIndex::build_with_mask_and_strand(&gy_hash_rc, 12, None, 50, true, false).unwrap();
        let idx_direct_rc =
            RefIndex::build_with_mask_and_strand(&gy_direct_rc, 12, None, 50, true, false).unwrap();
        assert!(!idx_hash_rc.is_direct());
        assert!(idx_direct_rc.is_direct());
        let res_hash_rc =
            compare_streaming(&gx, &gy_hash_rc, &idx_hash_rc, Some(&rev_hash), &cfg_rev).unwrap();
        let res_direct_rc = compare_streaming(
            &gx,
            &gy_direct_rc,
            &idx_direct_rc,
            Some(&rev_direct),
            &cfg_rev,
        )
        .unwrap();
        assert!(
            res_hash_rc.fragments.is_empty(),
            "HashCsr must drop reverse Hit 4, got {:?}",
            res_hash_rc.fragments
        );
        assert_eq!(
            res_direct_rc.fragments, res_hash_rc.fragments,
            "DirectCsr and HashCsr must produce identical --two-hit results on reverse strand"
        );
    }

    #[test]
    fn direct_two_hit_independent_of_miss_buf_flush_schedule() {
        // Reproduces DirectCsr internal MISS_BUF_CAP flush-schedule dependence at k=10, window=30:
        // Adding 80 distant unrelated dummy hits (>3,000 bp away, never touching diagonal 0) forces
        // miss_buf to flush between Hit 2 and covered Seed 3; diagonal 0 output MUST be identical.
        let alphabet = *b"ACGT";
        let mut rng = 0xCAFE_BABE_1357_2468u64;
        let sx: Vec<u8> = (0..300)
            .map(|_| {
                rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
                alphabet[((rng >> 32) & 3) as usize]
            })
            .collect();
        let alt = |b: u8| match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let mut sy0: Vec<u8> = sx.iter().map(|&b| alt(b)).collect();
        // Hit 1: [10..20), Hit 2 + covered Seed 3: [30..62), Hit 4 (isolated-seed 130-bp HSP): [80..210)
        sy0[10..20].copy_from_slice(&sx[10..20]);
        sy0[30..62].copy_from_slice(&sx[30..62]);
        sy0[80..210].copy_from_slice(&sx[80..210]);
        for pos in (90..210).step_by(9) {
            sy0[pos] = alt(sx[pos]);
        }

        // Build distant contig 1 with 80 unrelated two-hit pairs (anchors at query pos 11, second
        // hits at query pos 31 -> dist=20 <= 40, flushing miss_buf multiple times before pos 40).
        let mut sy1: Vec<u8> = (0..12_000)
            .map(|_| {
                rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
                alphabet[((rng >> 32) & 3) as usize]
            })
            .collect();
        for i in 0..80 {
            let base = 3_500 + i * 100;
            // Same diagonal offset (base - 11): query[11..21] at base, query[31..41] at base + 20.
            sy1[base..base + 10].copy_from_slice(&sx[11..21]);
            sy1[base + 20..base + 30].copy_from_slice(&sx[31..41]);
        }

        let gx = Genome::from_records("x", [("x0", sx.as_slice())]);
        let gy_noflush = Genome::from_records("y_noflush", [("y0", sy0.as_slice())]);
        let gy_with_flush = Genome::from_records(
            "y_with_flush",
            [("y0", sy0.as_slice()), ("y1", sy1.as_slice())],
        );

        let cfg = CompareConfig {
            word_length: 10,
            min_length: 100,
            min_similarity: 75.0,
            freq_limit: 500,
            compare_reverse: false,
            two_hit_window: Some(30),
            ..Default::default()
        };

        let idx_noflush =
            RefIndex::build_with_mask_and_strand(&gy_noflush, 10, None, 500, true, false).unwrap();
        let idx_with_flush =
            RefIndex::build_with_mask_and_strand(&gy_with_flush, 10, None, 500, true, false)
                .unwrap();
        assert!(idx_noflush.is_direct());
        assert!(idx_with_flush.is_direct());

        let r_noflush = compare_streaming(&gx, &gy_noflush, &idx_noflush, None, &cfg).unwrap();
        let r_with_flush =
            compare_streaming(&gx, &gy_with_flush, &idx_with_flush, None, &cfg).unwrap();

        let d0_noflush: Vec<_> = r_noflush
            .fragments
            .iter()
            .filter(|f| f.seq_y == 0)
            .cloned()
            .collect();
        let d0_with_flush: Vec<_> = r_with_flush
            .fragments
            .iter()
            .filter(|f| f.seq_y == 0)
            .cloned()
            .collect();

        assert!(
            d0_noflush.is_empty(),
            "diagonal 0 must drop Hit 4 (50 > 40 from Hit 2), got {d0_noflush:?}"
        );
        assert_eq!(
            d0_noflush, d0_with_flush,
            "DirectCsr --two-hit must be independent of MISS_BUF_CAP flush schedule"
        );
    }

    #[test]
    fn transition_weighted_scoring_and_one_transition_seeds_discover_divergent_homologs() {
        use crate::pipeline::{CompareConfig, compare_genomes, compare_genomes_slab_streaming};
        use crate::spaced::SpacedSeed;

        let ts_mutate = |b: u8| match b {
            b'A' => b'G',
            b'G' => b'A',
            b'C' => b'T',
            b'T' => b'C',
            other => other,
        };
        let tv_mutate = |b: u8| match b {
            b'A' => b'C',
            b'C' => b'A',
            b'G' => b'T',
            b'T' => b'G',
            other => other,
        };

        let bases = *b"ACGT";
        let mut rng = 0x517C_C1B7_2722_0A95u64;
        let mut gen_dna = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    rng = rng
                        .wrapping_mul(6364136223846793005)
                        .wrapping_add(1442695040888963407);
                    bases[((rng >> 32) & 3) as usize]
                })
                .collect()
        };

        // Construct a 140 bp homolog with 1 transition every 7 bp (20 transitions, 0 exact 12-mers
        // and 0 exact w12s18 seeds, since every 18-bp window contains >= 2 transitions at care sites?
        // Wait: 1 transition every 10 bp guarantees 0 exact 12-mers while every 12-mer has <= 1 ts,
        // and for w12s18 (span 18), 1 transition every 12 bp guarantees 0 exact w12s18 hits while
        // every window has at most 1 transition on care positions!).
        let fwd_hom = gen_dna(144);
        let mut fwd_mut = fwd_hom.clone();
        for i in (5..144).step_by(12) {
            fwd_mut[i] = ts_mutate(fwd_mut[i]);
        }

        // Reverse-strand homolog with 1 transition every 12 bp
        let rev_hom = gen_dna(144);
        let mut rev_mut = rev_hom.clone();
        for i in (6..144).step_by(12) {
            rev_mut[i] = ts_mutate(rev_mut[i]);
        }
        let rev_mut_rc: Vec<u8> = rev_mut
            .iter()
            .rev()
            .map(|&b| crate::seq::complement_base(b))
            .collect();

        // Transversion-mutated decoy (1 transversion every 6 bp -> should NOT be seeded by T=1!)
        let tv_hom = gen_dna(144);
        let mut tv_mut = tv_hom.clone();
        for i in (3..144).step_by(6) {
            tv_mut[i] = tv_mutate(tv_mut[i]);
        }

        let mut sx = gen_dna(200);
        sx.extend_from_slice(&fwd_hom);
        sx.extend_from_slice(&gen_dna(200));
        sx.extend_from_slice(&rev_hom);
        sx.extend_from_slice(&gen_dna(200));
        sx.extend_from_slice(&tv_hom);
        sx.extend_from_slice(&gen_dna(200));

        let mut sy = gen_dna(180);
        sy.extend_from_slice(&fwd_mut);
        sy.extend_from_slice(&gen_dna(220));
        sy.extend_from_slice(&rev_mut_rc);
        sy.extend_from_slice(&gen_dna(190));
        sy.extend_from_slice(&tv_mut);
        sy.extend_from_slice(&gen_dna(200));

        let gx = Genome::from_records("q", [("q0", sx.as_slice())]);
        let gy = Genome::from_records("r", [("r0", sy.as_slice())]);

        // 1) DirectCsr contiguous k=12: exact (transitions=0) misses both transition-mutated blocks;
        //    transitions=1 + transition_penalty=1 recovers BOTH forward & reverse blocks with exact score!
        let cfg_exact_k12 = CompareConfig {
            word_length: 12,
            min_length: 100,
            min_similarity: 70.0,
            freq_limit: 100,
            compare_reverse: true,
            soft_mask: false,
            scoring: crate::extend::Scoring {
                match_score: 4,
                mismatch_penalty: 5,
                transition_penalty: 1,
                n_penalty: 1,
                xdrop: None,
            },
            max_transitions: 0,
            ..Default::default()
        };
        let res_exact_k12 = compare_genomes(&gx, &gy, &cfg_exact_k12, None).unwrap();
        assert_eq!(
            res_exact_k12.fragments.len(),
            0,
            "exact k=12 must miss blocks with 1 transition every 12 bp"
        );

        let cfg_ts1_k12 = CompareConfig {
            max_transitions: 1,
            ..cfg_exact_k12.clone()
        };
        let res_ts1_k12 = compare_genomes(&gx, &gy, &cfg_ts1_k12, None).unwrap();
        assert_eq!(res_ts1_k12.stats.forward_fragments, 1);
        assert_eq!(res_ts1_k12.stats.reverse_fragments, 1);
        // 144 bp with 12 transitions -> 132 matches * 4 - 12 * 1 = 516 score (or >= if flanking matches)
        for f in &res_ts1_k12.fragments {
            assert!(f.length >= 144);
            assert!(f.score >= 132 * 4 - 12);
        }

        // 2) HashCsr spaced seed w12s18 with transitions=1 + transition_penalty=1:
        //    also recovers both strands AND matches multi-slab streaming 100% bit-for-bit!
        let sp = SpacedSeed::parse("w12s18").unwrap();
        let cfg_ts1_sp = CompareConfig {
            word_length: sp.span,
            spaced_seed: Some(sp),
            min_length: 100,
            min_similarity: 70.0,
            freq_limit: 100,
            compare_reverse: true,
            soft_mask: false,
            scoring: crate::extend::Scoring {
                match_score: 4,
                mismatch_penalty: 5,
                transition_penalty: 1,
                n_penalty: 1,
                xdrop: None,
            },
            max_transitions: 1,
            ..Default::default()
        };
        let res_sp_single = compare_genomes(&gx, &gy, &cfg_ts1_sp, None).unwrap();
        assert_eq!(res_sp_single.stats.forward_fragments, 1);
        assert_eq!(res_sp_single.stats.reverse_fragments, 1);

        let res_sp_multi = compare_genomes_slab_streaming(&gx, &gy, &cfg_ts1_sp, 300).unwrap();
        assert_eq!(
            res_sp_single.fragments, res_sp_multi.fragments,
            "multi-slab --transitions 1 must be 100% bit-identical to single-slab"
        );
    }

    #[test]
    fn fast_short_reject_weighted_fuzz_10k_bit_exact_against_scalar_oracle() {
        use crate::extend::{extend_single_hit_outcome, has_avx2, has_bmi2};
        use crate::seq::SEQ_SEP;

        let scorings = [
            Scoring { match_score: 4, mismatch_penalty: 5, transition_penalty: 1, n_penalty: 1, xdrop: None },
            Scoring { match_score: 4, mismatch_penalty: 4, transition_penalty: 0, n_penalty: 1, xdrop: None },
            Scoring { match_score: 1, mismatch_penalty: 3, transition_penalty: 1, n_penalty: 0, xdrop: None },
            Scoring { match_score: 10, mismatch_penalty: 15, transition_penalty: 5, n_penalty: 2, xdrop: None },
            Scoring { match_score: 1023, mismatch_penalty: 1023, transition_penalty: 500, n_penalty: 100, xdrop: None },
        ];
        let wls = [4usize, 8, 12, 16, 18, 24, 32];
        let min_lens = [30u64, 80, 159, 160, 161, 200, 288, 400];
        let alphabet = *b"ACGT";
        let mut rng = 0x7711_8822_9933_AA44u64;
        let mut next = || {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            rng >> 32
        };

        let mut fast_rejected = 0usize;
        for trial in 0..10_000usize {
            let scoring = scorings[trial % scorings.len()];
            let wl = wls[(next() as usize) % wls.len()];
            let min_len = min_lens[(next() as usize) % min_lens.len()];
            let wlut = WeightedByteStepLut::new(scoring);

            let len = 360usize;
            let mut sx = vec![b'A'; len];
            let mut sy = vec![b'A'; len];
            let mm_pct = 30 + (next() as usize) % 60;
            for i in 0..len {
                let b = alphabet[(next() as usize) % 4];
                sx[i] = b;
                sy[i] = if (next() as usize) % 100 < mm_pct {
                    alphabet[(next() as usize) % 4]
                } else {
                    b
                };
            }
            let pos_x = 130 + (next() as usize) % 32;
            let pos_y = 130 + (next() as usize) % 32;
            // Inject occasional special bases near ±64 / ±128 boundaries.
            if (next() & 7) == 0 {
                let ch = match next() % 3 {
                    0 => b'N',
                    1 => b'R',
                    _ => SEQ_SEP,
                };
                match next() % 4 {
                    0 => sx[pos_x - 64] = ch,
                    1 => sy[pos_y + wl + 63] = ch,
                    2 => sx[pos_x - 128] = ch,
                    _ => sy[pos_y + wl + 127] = ch,
                }
            }
            // Force spaced or exact seed in [pos_x..pos_x+wl).
            let spaced = (next() & 1) != 0;
            if !spaced {
                sy[pos_y..(pos_y + wl)].copy_from_slice(&sx[pos_x..(pos_x + wl)]);
            }

            let gx = Genome::from_records("x", [("x0", sx.as_slice())]);
            let gy = Genome::from_records("y", [("y0", sy.as_slice())]);
            let px = pos_x as u64;
            let py = pos_y as u64;
            let wl_u = wl as u64;
            let seed_diff = gx.seq.load_32(pos_x) ^ gy.seq.load_32(pos_y);
            let (_seed_ident, seed_score) = if spaced {
                seed_init_stats_from_diff(seed_diff, wl_u, scoring, true)
            } else {
                (wl_u, wl_u as i64 * scoring.match_score)
            };

            let min_sim = 50.0f32;
            let r_cov = try_fast_short_reject_weighted_auto::<true>(
                &gx.seq, &gy.seq, px, py, wl_u, seed_score, min_len, min_sim, &wlut,
            );
            let r_nocov = try_fast_short_reject_weighted_auto::<false>(
                &gx.seq, &gy.seq, px, py, wl_u, seed_score, min_len, min_sim, &wlut,
            );
            assert_eq!(
                r_cov.is_some(),
                r_nocov.is_some(),
                "COLLECT_COV decision mismatch trial={trial}"
            );
            if let (Some(rc), Some(rn)) = (r_cov, r_nocov) {
                fast_rejected += 1;
                assert_eq!(rc.fwd_best, rn.fwd_best);
                assert_eq!(rc.skip_safe, rn.skip_safe);
                let hit = Hit {
                    diag: px as i64 - py as i64,
                    pos_x: px,
                };
                let opts = ExtendOptions {
                    min_length: min_len,
                    min_similarity: min_sim,
                    word_length: wl,
                    fixed_length: true,
                    strand: 'f',
                    scoring,
                    spaced_seed: spaced,
                };
                let mut cov_oracle = CoverageMatrix::new();
                let oracle = extend_single_hit_outcome(
                    hit,
                    &gx,
                    &gy,
                    opts,
                    has_avx2(),
                    has_bmi2(),
                    &mut cov_oracle,
                );
                assert!(oracle.fragment.is_none(), "fast-reject dropped accepted HSP trial={trial}");
                assert_eq!(
                    !oracle.exceeded_min_len, rc.skip_safe,
                    "skip_safe must match !exceeded_min_len trial={trial}"
                );
                if rc.skip_safe {
                    assert_eq!(
                        px + wl_u - 1 + rc.fwd_best as u64,
                        oracle.xfil_max,
                        "fwd_best xfil_max mismatch trial={trial}"
                    );
                } else {
                    assert_eq!(rc.fwd_best, 0, "unsafe skip must zero fwd_best trial={trial}");
                }
                let mut cov_fast = CoverageMatrix::new();
                let max_possible = (rc.length as f64) * (scoring.match_score as f64);
                let sim = ((rc.score as f64) * 100.0 / max_possible) as f32;
                cov_fast.record(rc.length as u64, sim);
                assert_eq!(
                    cov_fast.bins, cov_oracle.bins,
                    "CoverageMatrix mismatch trial={trial} scoring={scoring:?}"
                );
            }
        }
        assert!(
            fast_rejected > 2_000,
            "expected >2,000 weighted fast rejects across 10k trials, got {fast_rejected}"
        );
    }

    #[test]
    fn trans_diag_cache_disjoint_interval_does_not_bridge_gap() {
        let mut p32 = TransDiagPair32::EMPTY;
        p32.update_hsp(42, 100, 500);
        p32.update_hsp(42, 0, 95);
        for x in 96..=99u64 {
            assert!(!p32.covers(42, x), "TransDiagPair32 must not bridge gap at x={x}");
        }
        assert!(p32.covers(42, 100));
        assert!(p32.covers(42, 500));

        // Adjacent interval [0, 99] MUST merge cleanly with [100, 500] into [0, 500].
        p32.update_hsp(42, 0, 99);
        assert!(p32.covers(42, 0));
        assert!(p32.covers(42, 99));
        assert!(p32.covers(42, 500));

        let mut p64 = TransDiagPair64::EMPTY;
        p64.update_noise(-7, 100, 500);
        p64.update_noise(-7, 0, 95);
        for x in 96..=99u64 {
            assert!(!p64.covers(-7, x), "TransDiagPair64 must not bridge gap at x={x}");
        }
        assert!(p64.covers(-7, 100));
        assert!(p64.covers(-7, 500));
    }

    #[test]
    fn spaced_direct_csr_vs_hash_csr_bit_exact_t0_and_t1_single_and_multislab() {
        use crate::pipeline::compare_genomes_slab_streaming;
        use crate::spaced::SpacedSeed;

        let alphabet = *b"ACGT";
        let mut rng = 0x2468_ACE0_1357_9BDFu64;
        let mut next = || {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            rng >> 32
        };
        let revcomp = |s: &[u8]| -> Vec<u8> {
            s.iter()
                .rev()
                .map(|&b| match b {
                    b'A' => b'T',
                    b'T' => b'A',
                    b'C' => b'G',
                    b'G' => b'C',
                    o => o,
                })
                .collect()
        };
        let transition = |b: u8| match b {
            b'A' => b'G',
            b'G' => b'A',
            b'C' => b'T',
            _ => b'C',
        };

        let mut sx0: Vec<u8> = (0..5_000).map(|_| alphabet[(next() as usize) & 3]).collect();
        let mut sy0: Vec<u8> = (0..5_000).map(|_| alphabet[(next() as usize) & 3]).collect();
        let sx1: Vec<u8> = (0..1_200).map(|_| alphabet[(next() as usize) & 3]).collect();
        let mut sy1: Vec<u8> = (0..1_200).map(|_| alphabet[(next() as usize) & 3]).collect();

        // Plant forward homologs with transitions & transversions, RC homologs, N-runs, soft-mask.
        for &(x_off, y_off, len, ts_stride) in &[
            (200usize, 300usize, 180usize, 10usize),
            (1_200, 1_500, 240, 14),
            (2_800, 2_200, 160, 8),
        ] {
            for k in 0..len {
                let b = sx0[x_off + k];
                sy0[y_off + k] = if k % ts_stride == 4 { transition(b) } else { b };
            }
        }
        let rc_blk = revcomp(&sx0[3_500..3_720]);
        sy0[3_800..4_020].copy_from_slice(&rc_blk);
        for k in (3_805..4_015).step_by(12) {
            sy0[k] = transition(sy0[k]);
        }
        sy1[100..280].copy_from_slice(&sx1[100..280]);
        sx0[900..930].fill(b'N');
        for b in &mut sy0[4_200..4_260] {
            *b = b.to_ascii_lowercase();
        }

        let gx = Genome::from_records("x", [("x0", sx0.as_slice()), ("x1", sx1.as_slice())]);
        let gy_hash = Genome::from_records("yh", [("y0", sy0.as_slice()), ("y1", sy1.as_slice())]);
        let rev_hash = gy_hash.reverse_complement();
        // 8.4 Mb 'N' padding contig forces w12s18 onto DirectCsr without adding valid k-mers!
        let pad_n = vec![b'N'; 8_400_000];
        let gy_dir = Genome::from_records(
            "yd",
            [
                ("y0", sy0.as_slice()),
                ("y1", sy1.as_slice()),
                ("pad", pad_n.as_slice()),
            ],
        );
        let rev_dir = gy_dir.reverse_complement();

        let seed = SpacedSeed::parse("w12s18").unwrap();
        let wt_scoring = Scoring {
            match_score: 4,
            mismatch_penalty: 5,
            transition_penalty: 1,
            n_penalty: 1,
            xdrop: None,
        };

        let cases: &[(u8, Scoring, bool, Option<u32>)] = &[
            (0, Scoring::default(), true, None),
            (0, wt_scoring, true, None),
            (1, Scoring::default(), true, None),
            (1, wt_scoring, true, None),
            (0, Scoring::default(), false, None),
            (1, wt_scoring, false, None),
            (0, Scoring::default(), true, Some(30)),
            (1, wt_scoring, true, Some(30)),
        ];

        for &(max_ts, scoring, cmp_rev, two_hit) in cases {
            let cfg = CompareConfig {
                word_length: seed.span,
                spaced_seed: Some(seed.clone()),
                min_length: 40,
                min_similarity: 55.0,
                freq_limit: 20,
                compare_reverse: cmp_rev,
                soft_mask: true,
                scoring,
                max_transitions: max_ts,
                two_hit_window: two_hit,
                ..Default::default()
            };
            let fwd_only = !cmp_rev;
            let idx_h = RefIndex::build_with_mask_and_strand(
                &gy_hash,
                seed.span,
                seed.gapped_mask_2bit(),
                20,
                true,
                fwd_only,
            )
            .unwrap();
            let idx_d = RefIndex::build_with_mask_and_strand(
                &gy_dir,
                seed.span,
                seed.gapped_mask_2bit(),
                20,
                true,
                fwd_only,
            )
            .unwrap();
            assert!(!idx_h.is_direct());
            assert!(idx_d.is_direct());

            let res_h = compare_streaming(
                &gx,
                &gy_hash,
                &idx_h,
                cmp_rev.then_some(&rev_hash),
                &cfg,
            )
            .unwrap();
            let res_d = compare_streaming(
                &gx,
                &gy_dir,
                &idx_d,
                cmp_rev.then_some(&rev_dir),
                &cfg,
            )
            .unwrap();
            // Compare fragments up to genomic coords (excluding `pad` contig which has 0 hits).
            assert_eq!(
                res_d.fragments.len(),
                res_h.fragments.len(),
                "frag count mismatch ts={max_ts} rev={cmp_rev} th={two_hit:?}"
            );
            for (fd, fh) in res_d.fragments.iter().zip(res_h.fragments.iter()) {
                assert_eq!(fd.strand, fh.strand);
                assert_eq!(fd.seq_x, fh.seq_x);
                assert_eq!(fd.seq_y, fh.seq_y);
                assert_eq!(fd.x_start, fh.x_start);
                assert_eq!(fd.x_end, fh.x_end);
                assert_eq!(fd.length, fh.length);
                assert_eq!(fd.ident, fh.ident);
                assert_eq!(fd.score, fh.score);
                if fd.strand == 'f' {
                    assert_eq!(fd.y_start, fh.y_start);
                    assert_eq!(fd.y_end, fh.y_end);
                }
            }
            assert_eq!(
                res_d.coverage.bins, res_h.coverage.bins,
                "coverage mismatch ts={max_ts} rev={cmp_rev} th={two_hit:?}"
            );
        }

        // Multi-slab parity for Spaced DirectCsr (both T=0 and T=1)!
        for &max_ts in &[0u8, 1u8] {
            let cfg = CompareConfig {
                word_length: seed.span,
                spaced_seed: Some(seed.clone()),
                min_length: 40,
                min_similarity: 55.0,
                freq_limit: 20,
                compare_reverse: true,
                soft_mask: true,
                scoring: wt_scoring,
                max_transitions: max_ts,
                ..Default::default()
            };
            let idx_d = RefIndex::build_with_mask_and_strand(
                &gy_dir,
                seed.span,
                seed.gapped_mask_2bit(),
                20,
                true,
                false,
            )
            .unwrap();
            let single = compare_streaming(&gx, &gy_dir, &idx_d, Some(&rev_dir), &cfg).unwrap();
            let multi = compare_genomes_slab_streaming(&gx, &gy_dir, &cfg, 400).unwrap();
            assert_eq!(
                single.fragments, multi.fragments,
                "Spaced DirectCsr multi-slab mismatch ts={max_ts}"
            );
        }
    }

    #[test]
    fn transitions_batched_scanner_proof1_and_2tier_cache_parity_against_no_skip_oracle() {
        use crate::extend::{extend_single_hit_outcome, has_avx2, has_bmi2};
        use crate::spaced::SpacedSeed;

        // Brute-force no-skip oracle for `--transitions 1`: probes every valid (pos_x, pos_y)
        // matching all care bases with <= 1 transition and extends unconditionally.
        fn oracle_t1(
            gx: &Genome,
            gy: &Genome,
            rev_y: &Genome,
            seed_mask: u64,
            wl: usize,
            cfg: &CompareConfig,
        ) -> Vec<Fragment> {
            let mut frags = Vec::new();
            let mut cov = CoverageMatrix::new();
            let fwd_opts = ExtendOptions {
                min_length: cfg.min_length,
                min_similarity: cfg.min_similarity,
                word_length: wl,
                fixed_length: cfg.fixed_length,
                strand: 'f',
                scoring: cfg.scoring,
                spaced_seed: true,
            };
            let rev_opts = ExtendOptions {
                strand: 'r',
                ..fwd_opts
            };
            let is_clean = |seq: &PackedSeq, pos: usize| {
                (pos..pos + wl).all(|p| matches!(seq.byte_upper_at(p), b'A' | b'C' | b'G' | b'T'))
            };
            let matches_t1 = |diff: u64| {
                let masked = diff & seed_mask;
                let tv = masked & 0x5555_5555_5555_5555;
                if tv != 0 {
                    return false;
                }
                let ts = ((masked >> 1) & 0x5555_5555_5555_5555).count_ones();
                ts <= 1
            };
            for px in 0..=gx.seq.len.saturating_sub(wl) {
                if !is_clean(&gx.seq, px) {
                    continue;
                }
                let xw = gx.seq.load_32(px);
                for py in 0..=gy.seq.len.saturating_sub(wl) {
                    if is_clean(&gy.seq, py) && matches_t1(xw ^ gy.seq.load_32(py)) {
                        let out = extend_single_hit_outcome(
                            Hit {
                                diag: px as i64 - py as i64,
                                pos_x: px as u64,
                            },
                            gx,
                            gy,
                            fwd_opts,
                            has_avx2(),
                            has_bmi2(),
                            &mut cov,
                        );
                        if let Some(f) = out.fragment {
                            frags.push(f);
                        }
                    }
                    if cfg.compare_reverse
                        && is_clean(&rev_y.seq, py)
                        && matches_t1(xw ^ rev_y.seq.load_32(py))
                    {
                        let out = extend_single_hit_outcome(
                            Hit {
                                diag: px as i64 - py as i64,
                                pos_x: px as u64,
                            },
                            gx,
                            rev_y,
                            rev_opts,
                            has_avx2(),
                            has_bmi2(),
                            &mut cov,
                        );
                        if let Some(f) = out.fragment {
                            frags.push(f);
                        }
                    }
                }
            }
            dedup_fragments(&mut frags);
            frags
        }

        let seeds: &[Option<&str>] = &[
            Some("w12s18"),
            Some("101101"),
            Some("10001000100010001"),
            None, // contiguous k=10 (DirectCsr!)
        ];
        let scorings = [
            Scoring::default(),
            Scoring { match_score: 4, mismatch_penalty: 5, transition_penalty: 1, n_penalty: 1, xdrop: None },
        ];
        let alphabet = *b"ACGT";
        let mut rng = 0xBEEF_CAFE_0123_4567u64;
        let mut next = || {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            rng >> 32
        };

        for trial in 0..60usize {
            let spec = seeds[trial % seeds.len()];
            let scoring = scorings[(trial / seeds.len()) % scorings.len()];
            let (wl, spaced_seed, seed_mask) = match spec {
                Some(s) => {
                    let sp = SpacedSeed::parse(s).unwrap();
                    let m = sp.mask_2bit;
                    let span = sp.span;
                    (span, Some(sp), m)
                }
                None => (10usize, None, (1u64 << 20) - 1),
            };
            let len = 180usize;
            let mut sx0: Vec<u8> = (0..len).map(|_| alphabet[(next() as usize) & 3]).collect();
            let mut sy0: Vec<u8> = sx0
                .iter()
                .map(|&b| {
                    let r = next() % 10;
                    if r < 2 {
                        match b {
                            b'A' => b'G',
                            b'G' => b'A',
                            b'C' => b'T',
                            _ => b'C',
                        }
                    } else if r == 2 {
                        alphabet[(next() as usize) & 3]
                    } else {
                        b
                    }
                })
                .collect();
            // Inject occasional valley + N run + multi-record SEQ_SEP.
            if (trial & 1) == 0 {
                sy0[60..70].fill(b'C');
                sx0[60..70].fill(b'A');
            }
            if (trial % 3) == 0 {
                sx0[110..114].fill(b'N');
            }
            let sx1: Vec<u8> = (0..80).map(|_| alphabet[(next() as usize) & 3]).collect();
            let sy1 = sx1.clone();
            let gx = Genome::from_records("x", [("x0", sx0.as_slice()), ("x1", sx1.as_slice())]);
            let gy = Genome::from_records("y", [("y0", sy0.as_slice()), ("y1", sy1.as_slice())]);
            let rev_y = gy.reverse_complement();

            let cfg = CompareConfig {
                word_length: wl,
                spaced_seed,
                min_length: 25,
                min_similarity: 55.0,
                freq_limit: 500,
                compare_reverse: (trial % 4) != 0,
                soft_mask: false,
                scoring,
                max_transitions: 1,
                ..Default::default()
            };
            let idx = RefIndex::build_with_mask_and_strand(
                &gy,
                wl,
                cfg.spaced_seed.as_ref().and_then(|s| s.gapped_mask_2bit()),
                cfg.freq_limit,
                false,
                !cfg.compare_reverse,
            )
            .unwrap();
            let got = compare_streaming(
                &gx,
                &gy,
                &idx,
                cfg.compare_reverse.then_some(&rev_y),
                &cfg,
            )
            .unwrap();
            let exp = oracle_t1(&gx, &gy, &rev_y, seed_mask, wl, &cfg);
            assert_eq!(
                got.fragments, exp,
                "T=1 batched scanner mismatch trial={trial} spec={spec:?} scoring={scoring:?} direct={}",
                idx.is_direct()
            );
        }
    }

    #[test]
    fn spaced_exact_rejected_skip_zero_prefix_counterexample_and_valley_fuzz() {
        use crate::spaced::SpacedSeed;

        // Counterexample: palindromic spaced seed "101101" under +4/-4 has S(0,1) == 0.
        // [0..82) has +4, -4, 80x+4 => score=320, len=82, sim=97.56% <= 98% (rejected),
        // while [2..82) has 80x+4 => score=320, len=80, sim=100% > 98% (MUST be accepted!).
        let seed = SpacedSeed::parse("101101").unwrap();
        let alphabet = *b"ACGT";
        let mut rng = 0x5555_AAAA_1111_2222u64;
        let mut sx = Vec::with_capacity(82);
        for _ in 0..82 {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            sx.push(alphabet[((rng >> 32) & 3) as usize]);
        }
        let mut sy = sx.clone();
        sy[1] = if sx[1] == b'A' { b'C' } else { b'A' };

        let gx = Genome::from_records("x", [("x0", sx.as_slice())]);
        let gy = Genome::from_records("y", [("y0", sy.as_slice())]);
        let cfg = CompareConfig {
            word_length: seed.span,
            spaced_seed: Some(seed.clone()),
            min_length: 60,
            min_similarity: 98.0,
            freq_limit: 100,
            compare_reverse: false,
            soft_mask: false,
            ..Default::default()
        };
        let idx = RefIndex::build_with_mask_and_strand(
            &gy,
            seed.span,
            seed.gapped_mask_2bit(),
            100,
            false,
            true,
        )
        .unwrap();
        let res = compare_streaming(&gx, &gy, &idx, None, &cfg).unwrap();
        assert!(
            res.fragments
                .iter()
                .any(|f| f.x_start == 2 && f.x_end == 81 && f.length == 80),
            "101101 zero-prefix counterexample must recover [2..=81] 80-bp HSP, got {:?}",
            res.fragments
        );
    }

    #[test]
    fn miss_buf_32_and_cand_buf_16_boundary_prefetch_short_seq_safety() {
        use crate::spaced::SpacedSeed;

        let alphabet = *b"ACGT";
        let mut rng = 0x3141_5926_5358_9793u64;
        let mut next = || {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            rng >> 32
        };

        // Test exact boundary lengths (18, 31, 32, 33, 63, 64, 65, 255, 256, 257, 300) across
        // both HashCsr and DirectCsr, T=0 and T=1, forward and reverse strands.
        for &len in &[18usize, 31, 32, 33, 63, 64, 65, 255, 256, 257, 300] {
            let sx: Vec<u8> = (0..len).map(|_| alphabet[(next() as usize) & 3]).collect();
            let gx = Genome::from_records("x", [("x0", sx.as_slice())]);
            let gy = Genome::from_records("y", [("y0", sx.as_slice())]);
            let rev_y = gy.reverse_complement();

            for &(wl, spec) in &[(8usize, None), (18, Some("w12s18"))] {
                let sp = spec.map(|s| SpacedSeed::parse(s).unwrap());
                for &max_ts in &[0u8, 1u8] {
                    let cfg = CompareConfig {
                        word_length: wl,
                        spaced_seed: sp.clone(),
                        min_length: (wl - 1) as u64,
                        min_similarity: 50.0,
                        freq_limit: 50,
                        compare_reverse: true,
                        soft_mask: false,
                        max_transitions: max_ts,
                        ..Default::default()
                    };
                    let idx = RefIndex::build_with_mask_and_strand(
                        &gy,
                        wl,
                        sp.as_ref().and_then(|s| s.gapped_mask_2bit()),
                        50,
                        false,
                        false,
                    )
                    .unwrap();
                    let res = compare_streaming(&gx, &gy, &idx, Some(&rev_y), &cfg).unwrap();
                    assert!(
                        res.fragments
                            .iter()
                            .any(|f| f.strand == 'f' && f.length == len as u64),
                        "expected full-length match len={len} wl={wl} ts={max_ts}, got {:?}",
                        res.fragments
                    );
                }
            }
        }
    }
}
