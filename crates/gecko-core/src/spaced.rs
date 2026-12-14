use std::fmt;
use std::str::FromStr;

use crate::error::{GeckoError, Result};

/// Symmetric (palindromic) spaced-seed pattern for high-sensitivity divergent genome comparison.
///
/// Care positions are marked with `'1'` (or `'#'`) and don't-care positions with `'0'` (or `'_'`).
/// Requiring palindrome symmetry (`pattern[i] == pattern[span - 1 - i]`) guarantees that the
/// forward-strand MSB-first mask, reverse-complement MSB-first mask, and LSB-first `load_32`
/// verification mask are all identical (`mask_2bit`), enabling single-instruction `kf & mask_2bit`
/// canonical spaced-seed hashing on both CPU and GPU with zero extra memory.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SpacedSeed {
    /// Canonical `'1'`/`'0'` pattern string (length = `span`).
    pub pattern: String,
    /// Total window width in bp (`4..=32`).
    pub span: usize,
    /// Number of care (`'1'`) bases (`4..=span`).
    pub weight: usize,
    /// 2-bit per base care mask (`0b11` at every `'1'` position, `0b00` at every `'0'` position).
    /// Because `pattern` is symmetric, this mask applies identically to MSB-first rolling k-mers
    /// (`kf`, `kr`) and LSB-first `PackedSeq::load_32` words.
    pub mask_2bit: u64,
}

impl SpacedSeed {
    /// Named presets tuned for divergent genomic comparisons (all strictly palindromic).
    pub const PRESETS: &'static [(&'static str, &'static str)] = &[
        ("w12s18", "111010110011010111"),
        ("w14s20", "11110101100110101111"),
        ("w16s22", "1111011010110101101111"),
        ("w18s26", "11110110101100110101101111"),
        ("w20s28", "1111011011011001101101101111"),
    ];

    /// Parse a named preset (e.g. `"w14s20"`, `"w18s26"`) or an explicit `'1'`/`'0'` (`'#'`/`'_'`)
    /// palindromic spaced-seed mask.
    pub fn parse(spec: &str) -> Result<Self> {
        let trimmed = spec.trim();
        let raw = Self::PRESETS
            .iter()
            .find(|(name, _)| name.eq_ignore_ascii_case(trimmed))
            .map(|&(_, pat)| pat)
            .unwrap_or(trimmed);

        let mut canonical = String::with_capacity(raw.len());
        for ch in raw.chars() {
            match ch {
                '1' | '#' => canonical.push('1'),
                '0' | '_' | '-' => canonical.push('0'),
                _ => {
                    return Err(GeckoError::InvalidParameter(format!(
                        "invalid character '{ch}' in spaced seed '{spec}' (use '1'/'0', '#'/'_', or preset: w12s18, w14s20, w16s22, w18s26, w20s28)"
                    )));
                }
            }
        }

        let span = canonical.len();
        if !(4..=32).contains(&span) {
            return Err(GeckoError::InvalidParameter(format!(
                "spaced seed span must be between 4 and 32 bp, got {span} ('{spec}')"
            )));
        }
        let bytes = canonical.as_bytes();
        if bytes[0] != b'1' || bytes[span - 1] != b'1' {
            return Err(GeckoError::InvalidParameter(format!(
                "spaced seed must start and end with a care ('1') position: '{canonical}'"
            )));
        }
        for i in 0..span / 2 {
            if bytes[i] != bytes[span - 1 - i] {
                return Err(GeckoError::InvalidParameter(format!(
                    "spaced seed must be palindromic (symmetric) for canonical dual-strand indexing: '{canonical}' differs at positions {i} and {}",
                    span - 1 - i
                )));
            }
        }

        let mut weight = 0usize;
        let mut mask_2bit = 0u64;
        for (i, &b) in bytes.iter().enumerate() {
            if b == b'1' {
                weight += 1;
                mask_2bit |= 3u64 << (2 * i);
            }
        }
        if weight < 4 {
            return Err(GeckoError::InvalidParameter(format!(
                "spaced seed weight (number of '1' care positions) must be at least 4, got {weight}"
            )));
        }

        Ok(Self {
            pattern: canonical,
            span,
            weight,
            mask_2bit,
        })
    }

    /// Returns `true` if the pattern contains at least one `'0'` don't-care position.
    #[inline]
    pub fn is_gapped(&self) -> bool {
        self.weight < self.span
    }

    /// Returns `Some(mask_2bit)` when gapped, or `None` if all positions are `'1'` (contiguous).
    #[inline]
    pub fn gapped_mask_2bit(&self) -> Option<u64> {
        if self.is_gapped() {
            Some(self.mask_2bit)
        } else {
            None
        }
    }
}

impl FromStr for SpacedSeed {
    type Err = GeckoError;

    fn from_str(s: &str) -> Result<Self> {
        Self::parse(s)
    }
}

impl fmt::Display for SpacedSeed {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} (w={}/s={})", self.pattern, self.weight, self.span)
    }
}

/// Precomputed 5-step Hacker's Delight `compress_right` schedule for any 2-bit-aligned mask
/// (`0b11` per care base, `0b00` per don't-care base), bit-for-bit identical to x86_64 BMI2
/// `_pext_u64(key, mask) as u32` across all 64-bit inputs (including `span == 32`).
///
/// Because every care unit is an aligned 2-bit pair, every set bit has an even right-shift
/// distance, so the shift-1 stage is identically 0 and only shifts `{2, 4, 8, 16, 32}` run
/// (15 ALU ops, 0 branches, 0 memory loads).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct SpacedPextPlan {
    pub mask: u64,
    pub mv: [u64; 5],
}

impl SpacedPextPlan {
    pub(crate) const fn new(mask: u64) -> Self {
        debug_assert!(((mask ^ (mask >> 1)) & 0x5555_5555_5555_5555) == 0);
        let mut m = mask;
        let mut mk = (!m) << 1;
        let mut mv = [0u64; 5];
        let mut i = 0usize;
        while i < 6 {
            let mut mp = mk ^ (mk << 1);
            mp ^= mp << 2;
            mp ^= mp << 4;
            mp ^= mp << 8;
            mp ^= mp << 16;
            mp ^= mp << 32;
            let move_bits = mp & m;
            if i == 0 {
                debug_assert!(move_bits == 0);
            } else {
                mv[i - 1] = move_bits;
            }
            m = (m ^ move_bits) | (move_bits >> (1u32 << i));
            mk &= !mp;
            i += 1;
        }
        Self { mask, mv }
    }

    #[inline(always)]
    pub(crate) fn compress(&self, key: u64) -> u32 {
        let mut x = key & self.mask;
        let t = x & self.mv[0];
        x = (x ^ t) | (t >> 2);
        let t = x & self.mv[1];
        x = (x ^ t) | (t >> 4);
        let t = x & self.mv[2];
        x = (x ^ t) | (t >> 8);
        let t = x & self.mv[3];
        x = (x ^ t) | (t >> 16);
        let t = x & self.mv[4];
        x = (x ^ t) | (t >> 32);
        x as u32
    }
}

/// Hardware single-instruction BMI2 spaced-key compaction (`_pext_u64`).
///
/// # Safety
/// Caller must run on x86_64 with BMI2 enabled.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "bmi2")]
#[inline]
pub(crate) unsafe fn compact_spaced_key_bmi2(key: u64, mask: u64) -> u32 {
    core::arch::x86_64::_pext_u64(key, mask) as u32
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pext_oracle(key: u64, mask: u64) -> u32 {
        let mut out = 0u64;
        let mut out_bit = 0u32;
        for bit in 0..64u32 {
            if ((mask >> bit) & 1) != 0 {
                if ((key >> bit) & 1) != 0 {
                    out |= 1u64 << out_bit;
                }
                out_bit += 1;
            }
        }
        out as u32
    }

    #[test]
    fn all_presets_parse_and_are_symmetric() {
        for &(name, pat) in SpacedSeed::PRESETS {
            let s = SpacedSeed::parse(name).expect(name);
            assert_eq!(s.pattern, pat);
            assert!(s.is_gapped());
            assert!(s.weight >= 12 && s.span <= 32);
            // Verify MSB-first and LSB-first 2-bit masks are identical.
            let mut msb_mask = 0u64;
            for (i, b) in s.pattern.bytes().enumerate() {
                if b == b'1' {
                    msb_mask |= 3u64 << (2 * (s.span - 1 - i));
                }
            }
            assert_eq!(s.mask_2bit, msb_mask, "preset {name} symmetry mismatch");
        }
    }

    #[test]
    fn rejects_asymmetric_or_invalid_masks() {
        assert!(SpacedSeed::parse("111011").is_err());
        assert!(SpacedSeed::parse("011110").is_err());
        assert!(SpacedSeed::parse("111").is_err());
        assert!(SpacedSeed::parse("100001").is_err());
        let contig = SpacedSeed::parse("11111111").unwrap();
        assert!(!contig.is_gapped());
        assert_eq!(contig.gapped_mask_2bit(), None);
        let alt = SpacedSeed::parse("##_##").unwrap();
        assert_eq!(alt.pattern, "11011");
        assert_eq!(alt.weight, 4);
        assert_eq!(alt.span, 5);
    }

    #[test]
    fn spaced_pext_plan_matches_bmi2_and_bit_oracle_exhaustive() {
        let specs = [
            "w12s18",
            "w14s20",
            "w16s22",
            "11011",
            "10001000100010001",
            "110110011011",
            "1101101001011011",
            "11101000000110000001100000010111", // w12s32 (exercises bit 63!)
        ];
        #[cfg(target_arch = "x86_64")]
        let has_bmi2 = std::arch::is_x86_feature_detected!("bmi2");

        let mut rng = 0x1234_5678_9ABC_DEF0u64;
        let mut next_u64 = || {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let mut z = rng;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        };

        for spec in specs {
            let seed = SpacedSeed::parse(spec).expect(spec);
            let sm = seed.mask_2bit;
            let plan = SpacedPextPlan::new(sm);
            let w = seed.weight;
            let rc_shift = (2 * (seed.span - 1)) as u32;

            // Edge keys
            let mut edge_keys = vec![
                0u64,
                u64::MAX,
                sm,
                !sm,
                0x5555_5555_5555_5555,
                0xAAAA_AAAA_AAAA_AAAA,
            ];
            for b in 0..64 {
                edge_keys.push(1u64 << b);
            }
            for &k in &edge_keys {
                let got = plan.compress(k);
                let exp = pext_oracle(k, sm);
                assert_eq!(got, exp, "edge mismatch spec={spec} key={k:#x}");
                #[cfg(target_arch = "x86_64")]
                if has_bmi2 {
                    let bmi2 = unsafe { compact_spaced_key_bmi2(k, sm) };
                    assert_eq!(bmi2, exp, "bmi2 mismatch spec={spec} key={k:#x}");
                }
            }

            // 10,000 random 64-bit keys per mask
            for _ in 0..10_000 {
                let k = next_u64();
                let got = plan.compress(k);
                let exp = pext_oracle(k, sm);
                assert_eq!(got, exp, "rand mismatch spec={spec} key={k:#x}");
                #[cfg(target_arch = "x86_64")]
                if has_bmi2 {
                    let bmi2 = unsafe { compact_spaced_key_bmi2(k, sm) };
                    assert_eq!(bmi2, exp, "bmi2 rand mismatch spec={spec} key={k:#x}");
                }
            }

            // Strict order preservation + canonical/palindrome equivalence
            for _ in 0..1_000 {
                let kf = next_u64();
                let kr = next_u64();
                assert_eq!(
                    plan.compress(kf & sm).cmp(&plan.compress(kr & sm)),
                    (kf & sm).cmp(&(kr & sm)),
                    "order mismatch spec={spec}"
                );
            }

            // T=1 transition neighbor identity across every care index
            let mut care_bit2 = Vec::with_capacity(w);
            let mut rem = sm & 0x5555_5555_5555_5555;
            while rem != 0 {
                let b2 = rem.trailing_zeros();
                care_bit2.push(b2);
                rem &= rem - 1;
            }
            assert_eq!(care_bit2.len(), w);
            for _ in 0..500 {
                let kf = next_u64();
                let kr = next_u64();
                let pf_base = plan.compress(kf);
                let pr_base = plan.compress(kr);
                for (c, &b2) in care_bit2.iter().enumerate() {
                    let pf_flip = plan.compress((kf & sm) ^ (2u64 << b2));
                    let pr_flip = plan.compress((kr & sm) ^ (2u64 << (rc_shift - b2)));
                    assert_eq!(pf_flip, pf_base ^ (2u32 << (2 * c)));
                    assert_eq!(pr_flip, pr_base ^ (2u32 << (2 * (w - 1 - c))));
                }
            }
        }
    }
}
