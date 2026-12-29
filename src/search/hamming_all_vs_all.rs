//! 48-byte Hamming fingerprint comparison, written once over the SIMD
//! levels of `util::simd::level`.
//!
//! The tile kernel translates `search/hamming/kernel.h::all_vs_all`,
//! including its four-query unroll and target-load reuse. The
//! `#[inline(always)]` helpers ([`load`], [`equal_count_loaded`]) are shared
//! by the other stage-1 kernels (`hamming.rs`, `hamming_filter.rs`), which
//! run their loops inside one level dispatch.

use crate::util::simd::level::{self, SimdKernel, SimdLevel};

/// Fingerprint length: 16 letters before the seed and 32 from it onward.
pub(crate) const FP_LEN: usize = 48;

/// A DIAMOND Hamming fingerprint with the alignment of upstream's container.
/// Only the first 48 bytes participate in comparisons.
#[repr(C, align(16))]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AlignedFingerprint48 {
    pub bytes: [i8; 48],
}

impl AlignedFingerprint48 {
    #[inline]
    pub const fn new(bytes: [i8; 48]) -> Self {
        Self { bytes }
    }
}

/// A fingerprint in vectors: vector `k < chunks::<L>()` holds the bytes from
/// `chunk_offset::<L>(k)`. When `I8_LANES` does not divide 48 the last vector
/// overlaps its predecessor (AVX2: bytes 0..32 and 16..48); the comparison
/// counts the overlapping lanes once. Unused vectors are zero.
pub(crate) type Loaded<L> = [<L as SimdLevel>::I8; 3];

#[inline(always)]
fn chunks<L: SimdLevel>() -> usize {
    assert!((16..=FP_LEN).contains(&L::I8_LANES));
    FP_LEN.div_ceil(L::I8_LANES)
}

#[inline(always)]
fn chunk_offset<L: SimdLevel>(k: usize) -> usize {
    (k * L::I8_LANES).min(FP_LEN - L::I8_LANES)
}

/// `KEEP_FROM[FP_LEN - n..]` loads as a vector whose first `n` lanes are zero
/// and the others all ones.
const KEEP_FROM: [i8; 2 * FP_LEN] = {
    let mut keep = [0; 2 * FP_LEN];
    let mut i = FP_LEN;
    while i < 2 * FP_LEN {
        keep[i] = -1;
        i += 1;
    }
    keep
};

/// Load the first 48 bytes of `bytes` (panics if shorter).
#[inline(always)]
pub(crate) fn load<L: SimdLevel>(level: L, bytes: &[i8]) -> Loaded<L> {
    let bytes = &bytes[..FP_LEN];
    let zero = level.splat_i8(0);
    std::array::from_fn(|k| {
        if k < chunks::<L>() {
            level.load_i8(&bytes[chunk_offset::<L>(k)..])
        } else {
            zero
        }
    })
}

/// Number of equal bytes of two loaded fingerprints.
#[inline(always)]
pub(crate) fn equal_count_loaded<L: SimdLevel>(level: L, a: &Loaded<L>, b: &Loaded<L>) -> u32 {
    // Each equal lane subtracts -1; a lane counts at most three matches.
    let mut count = level.splat_i8(0);
    for k in 0..chunks::<L>() {
        let mut equal = level.eq_i8(a[k], b[k]);
        let overlap = k * L::I8_LANES - chunk_offset::<L>(k);
        if overlap > 0 {
            equal = level.and_i8(equal, level.load_i8(&KEEP_FROM[FP_LEN - overlap..]));
        }
        count = level.sub_i8(count, equal);
    }
    level.sum_u8(count)
}

struct EqualCount<'a> {
    a: &'a [i8; FP_LEN],
    b: &'a [i8; FP_LEN],
}

impl SimdKernel for EqualCount<'_> {
    type Output = u32;

    #[inline(always)]
    fn run<L: SimdLevel>(self, level: L) -> u32 {
        equal_count_loaded(level, &load(level, self.a), &load(level, self.b))
    }
}

/// Number of equal bytes of two fingerprints, at the best SIMD level.
#[inline]
pub(crate) fn equal_count(a: &[i8; FP_LEN], b: &[i8; FP_LEN]) -> u32 {
    level::dispatch(EqualCount { a, b })
}

/// Compare one query tile with one target tile of at most 64 entries.
///
/// `pass_masks[q]` receives one bit per target fingerprint: bit `t` is set
/// exactly when query `q` and target `t` have at least `threshold` equal
/// bytes. Existing mask contents are replaced, not appended.
pub(crate) fn all_vs_all_pass_masks(
    query: &[AlignedFingerprint48],
    target: &[AlignedFingerprint48],
    threshold: u32,
    pass_masks: &mut [u64],
) {
    assert!(target.len() <= 64, "Hamming target tile exceeds 64 entries");
    assert!(
        pass_masks.len() >= query.len(),
        "Hamming output is shorter than the query tile"
    );
    let pass_masks = &mut pass_masks[..query.len()];
    pass_masks.fill(0);
    if query.is_empty() || target.is_empty() || threshold > FP_LEN as u32 {
        return;
    }
    level::dispatch(PassMasks {
        query,
        target,
        threshold,
        pass_masks,
    });
}

struct PassMasks<'a> {
    query: &'a [AlignedFingerprint48],
    target: &'a [AlignedFingerprint48],
    threshold: u32,
    pass_masks: &'a mut [u64],
}

impl SimdKernel for PassMasks<'_> {
    type Output = ();

    #[inline(always)]
    fn run<L: SimdLevel>(self, level: L) {
        let PassMasks {
            query,
            target,
            threshold,
            pass_masks,
        } = self;
        let pass = |q: &Loaded<L>, t: &Loaded<L>, bit: usize| {
            u64::from(equal_count_loaded(level, q, t) >= threshold) << bit
        };
        // Upstream's four-query unroll: the query fingerprints stay in
        // registers and each target fingerprint is loaded once for four
        // comparisons.
        let mut query_groups = query.chunks_exact(4);
        let mut mask_groups = pass_masks.chunks_exact_mut(4);
        for (queries, masks) in (&mut query_groups).zip(&mut mask_groups) {
            let q0 = load(level, &queries[0].bytes);
            let q1 = load(level, &queries[1].bytes);
            let q2 = load(level, &queries[2].bytes);
            let q3 = load(level, &queries[3].bytes);
            let (mut m0, mut m1, mut m2, mut m3) = (0, 0, 0, 0);
            for (bit, target_fp) in target.iter().enumerate() {
                let t = load(level, &target_fp.bytes);
                m0 |= pass(&q0, &t, bit);
                m1 |= pass(&q1, &t, bit);
                m2 |= pass(&q2, &t, bit);
                m3 |= pass(&q3, &t, bit);
            }
            masks.copy_from_slice(&[m0, m1, m2, m3]);
        }
        for (query_fp, mask) in query_groups
            .remainder()
            .iter()
            .zip(mask_groups.into_remainder())
        {
            let q = load(level, &query_fp.bytes);
            *mask = target
                .iter()
                .enumerate()
                .fold(0, |m, (bit, t)| m | pass(&q, &load(level, &t.bytes), bit));
        }
    }
}

/// AVX-512BW fingerprint comparison, or `None` without AVX-512BW.
///
/// Kept as an explicit path outside `SimdLevel`: a 64-lane level would have
/// to implement every vector operation of the trait for this one masked
/// 48-byte compare, and `level::dispatch` would then pick it for every
/// kernel family. Upstream's default build has no AVX-512 code, and the
/// production stage-1 paths use the AVX2 level on AVX-512 CPUs (upstream
/// dispatches `ARCH_AVX2::stage1` there); only the materialized filter
/// (`hamming_filter::retain_hamming_filter_sequence_set`) uses this.
#[cfg(target_arch = "x86_64")]
#[inline]
pub(crate) fn equal_count_avx512bw(query: &[i8; FP_LEN], target: &[i8; FP_LEN]) -> Option<u32> {
    if !crate::util::simd::avx512bw() {
        return None;
    }
    let valid = (1u64 << FP_LEN) - 1;
    let bits: u64;
    // SAFETY: AVX-512BW was detected; the masked loads read exactly the 48
    // bytes of each array.
    unsafe {
        std::arch::asm!(
            "kmovq k1, {valid}",
            "vmovdqu8 zmm0 {{k1}}{{z}}, [{query}]",
            "vmovdqu8 zmm1 {{k1}}{{z}}, [{target}]",
            "vpcmpeqb k2 {{k1}}, zmm0, zmm1",
            "kmovq {bits}, k2",
            valid = in(reg) valid,
            query = in(reg) query.as_ptr(),
            target = in(reg) target.as_ptr(),
            bits = lateout(reg) bits,
            out("zmm0") _,
            out("zmm1") _,
            out("k1") _,
            out("k2") _,
            options(readonly, nostack, preserves_flags),
        );
    }
    Some(bits.count_ones())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::util::simd::level::Portable;

    fn random_fingerprint(state: &mut u64) -> AlignedFingerprint48 {
        let mut bytes = [0i8; 48];
        for byte in &mut bytes {
            *state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            *byte = (*state >> 56) as i8;
        }
        AlignedFingerprint48::new(bytes)
    }

    fn scalar_equal_count(a: &[i8; FP_LEN], b: &[i8; FP_LEN]) -> u32 {
        a.iter().zip(b).map(|(&x, &y)| u32::from(x == y)).sum()
    }

    fn scalar_pass_masks(
        query: &[AlignedFingerprint48],
        target: &[AlignedFingerprint48],
        threshold: u32,
    ) -> Vec<u64> {
        query
            .iter()
            .map(|q| {
                target.iter().enumerate().fold(0, |m, (bit, t)| {
                    m | (u64::from(scalar_equal_count(&q.bytes, &t.bytes) >= threshold) << bit)
                })
            })
            .collect()
    }

    #[test]
    fn exact_threshold_edges() {
        let same = AlignedFingerprint48::new([7; 48]);
        let mut one_different = same;
        one_different.bytes[31] = 8;
        let query = [same];
        let target = [same, one_different];
        let mut masks = [u64::MAX];
        all_vs_all_pass_masks(&query, &target, 48, &mut masks);
        assert_eq!(masks, [0b01]);
        all_vs_all_pass_masks(&query, &target, 47, &mut masks);
        assert_eq!(masks, [0b11]);
        all_vs_all_pass_masks(&query, &target, 49, &mut masks);
        assert_eq!(masks, [0]);
        all_vs_all_pass_masks(&query, &target, 0, &mut masks);
        assert_eq!(masks, [0b11]);
    }

    /// Fingerprint pairs with every equal-byte count 0..=48, placed at every
    /// byte position (including the AVX2 overlap 16..32), plus random pairs.
    fn pairs() -> Vec<(AlignedFingerprint48, AlignedFingerprint48)> {
        let mut state = 0x5eed_0f48_0000_0001;
        let mut pairs = Vec::new();
        for equal in 0..=FP_LEN {
            for rotate in [0, 7, 16, 31, 40] {
                let a = random_fingerprint(&mut state);
                let mut b = a;
                for i in equal..FP_LEN {
                    let p = (i + rotate) % FP_LEN;
                    b.bytes[p] = a.bytes[p].wrapping_add(1 + (i as i8 & 3));
                }
                pairs.push((a, b));
            }
        }
        for _ in 0..200 {
            pairs.push((random_fingerprint(&mut state), random_fingerprint(&mut state)));
        }
        pairs
    }

    struct Counts<'a>(&'a [(AlignedFingerprint48, AlignedFingerprint48)]);

    impl SimdKernel for Counts<'_> {
        type Output = Vec<u32>;

        #[inline(always)]
        fn run<L: SimdLevel>(self, level: L) -> Vec<u32> {
            self.0
                .iter()
                .map(|(a, b)| {
                    equal_count_loaded(level, &load(level, &a.bytes), &load(level, &b.bytes))
                })
                .collect()
        }
    }

    fn check_level<L: SimdLevel>(level: L) {
        let pairs = pairs();
        let expected: Vec<u32> = pairs
            .iter()
            .map(|(a, b)| scalar_equal_count(&a.bytes, &b.bytes))
            .collect();
        assert_eq!(level.vectorize(Counts(&pairs)), expected);

        let mut state = 0xd1a0_0d5e_ed12_3456;
        for query_count in 0..=17 {
            for target_count in [0, 1, 2, 3, 7, 31, 32, 33, 63, 64] {
                let query: Vec<_> = (0..query_count)
                    .map(|_| random_fingerprint(&mut state))
                    .collect();
                let mut target: Vec<_> = (0..target_count)
                    .map(|_| random_fingerprint(&mut state))
                    .collect();
                // Exact and near-exact pairs so masks are not almost always
                // zero for realistic thresholds.
                if !query.is_empty() && !target.is_empty() {
                    target[0] = query[0];
                    if target.len() > 1 {
                        target[1] = query[query.len() - 1];
                        target[1].bytes[47] ^= 1;
                    }
                }
                for threshold in [0, 1, 12, 24, 47, 48] {
                    let expected = scalar_pass_masks(&query, &target, threshold);
                    let mut masks = vec![u64::MAX; query_count];
                    level.vectorize(PassMasks {
                        query: &query,
                        target: &target,
                        threshold,
                        pass_masks: &mut masks,
                    });
                    assert_eq!(masks, expected, "{query_count}x{target_count} t={threshold}");
                }
            }
        }
    }

    #[test]
    fn every_level_matches_scalar() {
        check_level(Portable::<16>);
        check_level(Portable::<32>);
        #[cfg(target_arch = "aarch64")]
        if let Some(neon) = level::Neon::detect() {
            check_level(neon);
        }
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        {
            if let Some(sse41) = level::Sse41::detect() {
                check_level(sse41);
            }
            if let Some(avx2) = level::Avx2::detect() {
                check_level(avx2);
            }
        }
    }

    #[test]
    fn dispatched_entry_points_match_scalar() {
        for (a, b) in pairs() {
            let expected = scalar_equal_count(&a.bytes, &b.bytes);
            assert_eq!(equal_count(&a.bytes, &b.bytes), expected);
            #[cfg(target_arch = "x86_64")]
            if let Some(count) = equal_count_avx512bw(&a.bytes, &b.bytes) {
                assert_eq!(count, expected);
            }
        }
        let mut state = 7;
        let query: Vec<_> = (0..9).map(|_| random_fingerprint(&mut state)).collect();
        let mut target: Vec<_> = (0..64).map(|_| random_fingerprint(&mut state)).collect();
        target[5] = query[8];
        for threshold in [0, 3, 48, 49] {
            let mut masks = vec![u64::MAX; 10];
            all_vs_all_pass_masks(&query, &target, threshold, &mut masks);
            let mut expected = scalar_pass_masks(&query, &target, threshold);
            expected.push(u64::MAX);
            assert_eq!(masks, expected);
        }
    }

    #[test]
    fn masks_are_query_major_and_cover_bit_63() {
        let q0 = AlignedFingerprint48::new([1; 48]);
        let q1 = AlignedFingerprint48::new([2; 48]);
        let mut target = vec![AlignedFingerprint48::new([0; 48]); 64];
        target[3] = q1;
        target[63] = q0;
        let mut masks = [0; 2];
        all_vs_all_pass_masks(&[q0, q1], &target, 48, &mut masks);
        assert_eq!(masks[0], 1u64 << 63);
        assert_eq!(masks[1], 1u64 << 3);
    }

    #[test]
    fn fingerprint_layout_matches_upstream_container_stride() {
        assert_eq!(std::mem::size_of::<AlignedFingerprint48>(), 48);
        assert_eq!(std::mem::align_of::<AlignedFingerprint48>(), 16);
    }
}
