//! Reduced-alphabet match masks and seed masks of the left-most filter
//! (upstream `search/sse_dist.h`), written once over the SIMD levels of
//! `util::simd::level`.
//!
//! Upstream works in 16-byte blocks; the masks are defined lane by lane, so
//! the kernels use the level's native width (32 bytes on AVX2) and cover a
//! final partial block with an overlapping load when the readable span allows
//! it, otherwise lane by lane.

use crate::basic::reduction::Reduction;
use crate::basic::value::{letter_mask, Letter};
use crate::util::simd::level::{self, SimdKernel, SimdLevel};

/// Matches C++ `reduce_seq_generic(const Letter*, const Letter*)`.
pub fn reduce_seq_generic(seq: &[Letter], map: &[Letter]) -> [Letter; 16] {
    let mut d = [0; 16];
    for i in 0..16 {
        d[i] = map[letter_mask(seq[i]) as usize];
    }
    d
}

/// Matches C++ `reduce_seq(const Letter*, const Letter*)`: the SIMD builds
/// look `map[letter & 31]` up for each of the 16 letters, as the generic one.
pub fn reduce_seq(seq: &[Letter], map: &[Letter]) -> [Letter; 16] {
    assert!(seq.len() >= 16);
    assert!(map.len() >= 32);
    reduce_seq_generic(seq, map)
}

/// The first 32 entries of a reduction table (letters are below 32 once the
/// soft-mask bits are stripped).
#[inline(always)]
fn table32(map: &[Letter; 256]) -> &[Letter; 32] {
    map[..32].try_into().unwrap()
}

/// Bits `0..len` of a lane mask over at most 64 positions. `block(offset)`
/// returns the bits of the `L::I8_LANES` positions from `offset` (it may read
/// up to `avail` positions), `lane(i)` the bit of position `i`.
#[inline(always)]
fn lane_bits<L: SimdLevel>(
    len: usize,
    avail: usize,
    mut block: impl FnMut(usize) -> u32,
    lane: impl Fn(usize) -> bool,
) -> u64 {
    debug_assert!(len <= 64 && len <= avail);
    let lanes = L::I8_LANES;
    let mut bits = 0u64;
    if avail < lanes {
        for i in 0..len {
            bits |= u64::from(lane(i)) << i;
        }
        return bits;
    }
    let mut offset = 0;
    while offset < len && offset + lanes <= avail {
        bits |= u64::from(block(offset)) << offset;
        offset += lanes;
    }
    if offset < len {
        // The last `lanes` readable positions; drop those already covered.
        let start = avail - lanes;
        bits |= (u64::from(block(start)) >> (offset - start)) << offset;
    }
    if len < 64 {
        bits & ((1u64 << len) - 1)
    } else {
        bits
    }
}

/// Bit `i` of the reduced match mask: the letters at `i` reduce to the same
/// class, through `map8` for the query and `map8b` for the subject, which
/// differ for MASK, STOP and the delimiter, so those never match (upstream's
/// SIMD `match_block_reduced`).
struct ReducedMatch<'a> {
    q: &'a [Letter],
    s: &'a [Letter],
    len: usize,
    avail: usize,
    reduction: &'a Reduction,
}

impl SimdKernel for ReducedMatch<'_> {
    type Output = u64;

    #[inline(always)]
    fn run<L: SimdLevel>(self, level: L) -> u64 {
        let ReducedMatch {
            q,
            s,
            len,
            avail,
            reduction,
        } = self;
        let map_q = table32(reduction.map8());
        let map_s = table32(reduction.map8b());
        lane_bits::<L>(
            len,
            avail,
            |offset| {
                let q = level.lookup32_i8(map_q, level.load_i8(&q[offset..]));
                let s = level.lookup32_i8(map_s, level.load_i8(&s[offset..]));
                level.negative_lanes_i8(level.eq_i8(q, s))
            },
            |i| map_q[(q[i] & 31) as usize] == map_s[(s[i] & 31) as usize],
        )
    }
}

/// Bit `i` set iff letter `i` carries the seed-mask bit (its sign bit).
struct SeedMask<'a> {
    s: &'a [Letter],
    len: usize,
    avail: usize,
}

impl SimdKernel for SeedMask<'_> {
    type Output = u64;

    #[inline(always)]
    fn run<L: SimdLevel>(self, level: L) -> u64 {
        let SeedMask { s, len, avail } = self;
        lane_bits::<L>(
            len,
            avail,
            |offset| level.negative_lanes_i8(level.load_i8(&s[offset..])),
            |i| s[i] < 0,
        )
    }
}

/// Matches C++ `match_block_reduced(const Letter*, const Letter*, const Reduction&)`.
pub fn match_block_reduced(x: &[Letter], y: &[Letter], reduction: &Reduction) -> u32 {
    assert!(x.len() >= 16 && y.len() >= 16);
    reduced_match(x, y, 16, reduction) as u32
}

/// Upstream's generic-build `match_block_reduced` over the first `n`
/// letters: amino acids of the same reduced class. Equal lane by lane to the
/// `map8`/`map8b` comparison of the SIMD builds.
#[cfg(test)]
fn match_block_reduced_partial(x: &[Letter], y: &[Letter], n: usize, reduction: &Reduction) -> u32 {
    let mut r = 0u32;
    for i in (0..n).rev() {
        r <<= 1;
        let lx = letter_mask(x[i]);
        let ly = letter_mask(y[i]);
        if !crate::basic::value::is_amino_acid(lx) || !crate::basic::value::is_amino_acid(ly) {
            continue;
        }
        if reduction.reduce(lx) == reduction.reduce(ly) {
            r |= 1;
        }
    }
    r
}

/// Matches C++ `reduced_match32(const Letter*, const Letter*, unsigned, const Reduction&)`.
pub fn reduced_match32(q: &[Letter], s: &[Letter], len: u32, reduction: &Reduction) -> u64 {
    reduced_match(q, s, len.min(32) as i32, reduction)
}

/// Matches C++ `reduced_match(const Letter*, const Letter*, int, const Reduction&)`.
#[inline(always)]
pub fn reduced_match(q: &[Letter], s: &[Letter], len: i32, reduction: &Reduction) -> u64 {
    assert!((0..=64).contains(&len));
    let len = len as usize;
    assert!(q.len() >= len && s.len() >= len);
    level::dispatch(ReducedMatch {
        q,
        s,
        len,
        avail: len,
        reduction,
    })
}

/// Pointer-backed variant of C++ `reduced_match`.
///
/// Upstream loads a complete 16-byte vector for the final partial block and
/// masks the unused lanes afterwards. Callers using `SequenceSet` backing
/// storage have the same delimiter/perimeter bytes available beyond the
/// logical window, so the kernel may read up to the next multiple of 16.
#[inline(always)]
pub fn reduced_match_padded(q: &[Letter], s: &[Letter], len: i32, reduction: &Reduction) -> u64 {
    assert!((0..=64).contains(&len));
    let len = len as usize;
    if len == 0 {
        return 0;
    }
    let padded_len = len.div_ceil(16) * 16;
    assert!(q.len() >= padded_len && s.len() >= padded_len);
    level::dispatch(ReducedMatch {
        q,
        s,
        len,
        avail: padded_len,
        reduction,
    })
}

/// Matches C++ `seed_mask(const Letter*, int)`.
#[inline(always)]
pub fn seed_mask(s: &[Letter], len: i32) -> u64 {
    assert!(len <= 64);
    assert!(len >= 0 && s.len() >= len as usize);
    let len = len as usize;
    level::dispatch(SeedMask { s, len, avail: len })
}

/// Pointer-backed variant of C++ `seed_mask` that may read up to the next
/// multiple of 16 before masking the unused lanes.
#[inline(always)]
pub fn seed_mask_padded(s: &[Letter], len: i32) -> u64 {
    assert!((0..=64).contains(&len));
    let len = len as usize;
    if len == 0 {
        return 0;
    }
    let padded_len = len.div_ceil(16) * 16;
    assert!(s.len() >= padded_len);
    level::dispatch(SeedMask {
        s,
        len,
        avail: padded_len,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::basic::value::{MASK_LETTER, SEED_MASK, STOP_LETTER};

    #[test]
    fn test_match_block_reduced() {
        let reduction = Reduction::default_reduction();
        let x = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15];
        let mut y = x;
        let reduced = reduce_seq(&x, reduction.map8());
        for i in 0..16 {
            assert_eq!(reduced[i], reduction.map8()[x[i] as usize]);
        }
        assert_eq!(match_block_reduced(&x, &y, &reduction), 0xffff);
        y[0] = 1;
        y[1] = 11;
        y[2] = STOP_LETTER;
        let mask = match_block_reduced(&x, &y, &reduction);
        assert_eq!(mask & 1, 0);
        assert_eq!(mask & 2, 2);
        assert_eq!(mask & 4, 0);
    }

    #[test]
    fn test_reduced_match_and_seed_mask() {
        let reduction = Reduction::default_reduction();
        let q: Vec<Letter> = (0..64).map(|i| (i % 20) as Letter).collect();
        let mut s = q.clone();
        s[3] = MASK_LETTER;
        let m = reduced_match(&q, &s, 20, &reduction);
        assert_eq!(m & (1 << 0), 1);
        assert_eq!(m & (1 << 3), 0);
        assert_eq!(m >> 20, 0);
        assert_eq!(reduced_match32(&q, &s, 20, &reduction), m);

        let mut masked = vec![0i8; 64];
        masked[2] = SEED_MASK;
        masked[9] = SEED_MASK | 1;
        assert_eq!(seed_mask(&masked, 12), (1 << 2) | (1 << 9));
    }

    #[test]
    fn reduced_match_all_lengths_matches_scalar_with_masked_and_ambiguous_letters() {
        let reduction = Reduction::default_reduction();
        let q: Vec<Letter> = (0..64)
            .map(|i| {
                let letter = match i % 9 {
                    0 => STOP_LETTER,
                    1 => MASK_LETTER,
                    _ => ((i * 7 + 3) % 20) as Letter,
                };
                letter | if i % 5 == 0 { SEED_MASK } else { 0 }
            })
            .collect();
        let s: Vec<Letter> = (0..64)
            .map(|i| {
                let letter = match i % 11 {
                    0 => STOP_LETTER,
                    1 => MASK_LETTER,
                    _ => ((i * 13 + 1) % 20) as Letter,
                };
                letter | if i % 7 == 0 { SEED_MASK } else { 0 }
            })
            .collect();

        for len in 0..=64usize {
            let mut expected = 0u64;
            for offset in (0..len).step_by(16) {
                let width = (len - offset).min(16);
                expected |= u64::from(match_block_reduced_partial(
                    &q[offset..],
                    &s[offset..],
                    width,
                    &reduction,
                )) << offset;
            }
            assert_eq!(reduced_match(&q, &s, len as i32, &reduction), expected);
            assert_eq!(
                reduced_match_padded(&q, &s, len as i32, &reduction),
                expected
            );
            let expected_seed_mask = q[..len]
                .iter()
                .enumerate()
                .fold(0u64, |mask, (i, &letter)| {
                    mask | (u64::from(letter & SEED_MASK != 0) << i)
                });
            assert_eq!(seed_mask_padded(&q, len as i32), expected_seed_mask);
            if len <= 32 {
                assert_eq!(reduced_match32(&q, &s, len as u32, &reduction), expected);
            }
        }
    }

    #[test]
    fn simd_lane_rule_equals_generic_rule_for_every_byte_pair() {
        let custom = Reduction::new("KREDQN C G H ILV M F Y W P STA", crate::basic::value::AMINO_ACID_ALPHABET);
        for reduction in [Reduction::default_reduction(), custom] {
            for x in i8::MIN..=i8::MAX {
                for y in i8::MIN..=i8::MAX {
                    let simd = reduction.map8()[(x & 31) as usize]
                        == reduction.map8b()[(y & 31) as usize];
                    let generic = match_block_reduced_partial(&[x], &[y], 1, &reduction) == 1;
                    assert_eq!(simd, generic, "{x} {y}");
                }
            }
        }
    }

    struct Masks<'a> {
        q: &'a [Letter],
        s: &'a [Letter],
        reduction: &'a Reduction,
    }

    impl SimdKernel for Masks<'_> {
        /// Per `(len, avail)`: reduced match mask and seed mask.
        type Output = Vec<(usize, usize, u64, u64)>;

        #[inline(always)]
        fn run<L: SimdLevel>(self, level: L) -> Self::Output {
            let mut out = Vec::new();
            for len in 0..=64usize {
                let padded = len.div_ceil(16) * 16;
                for avail in [len, padded, (len + 5).min(self.q.len()), self.q.len()] {
                    let avail = avail.max(len);
                    let reduced = ReducedMatch {
                        q: self.q,
                        s: self.s,
                        len,
                        avail,
                        reduction: self.reduction,
                    }
                    .run(level);
                    let seed = SeedMask {
                        s: self.q,
                        len,
                        avail,
                    }
                    .run(level);
                    out.push((len, avail, reduced, seed));
                }
            }
            out
        }
    }

    fn check_level<L: SimdLevel>(level: L) {
        let reduction = Reduction::default_reduction();
        for shift in 0..40usize {
            // Every letter code with and without the seed-mask bit.
            let q: Vec<Letter> = (0..80)
                .map(|i| ((i * 5 + shift) % 32) as Letter | if (i + shift) % 3 == 0 { SEED_MASK } else { 0 })
                .collect();
            let mut s: Vec<Letter> = (0..80)
                .map(|i| ((i * 7 + shift * 3) % 32) as Letter | if i % 5 == 0 { SEED_MASK } else { 0 })
                .collect();
            for i in (shift % 4..80).step_by(4) {
                s[i] = q[i] ^ SEED_MASK;
            }
            for (len, avail, reduced, seed) in level.vectorize(Masks {
                q: &q,
                s: &s,
                reduction: &reduction,
            }) {
                let expected = (0..len).fold(0u64, |m, i| {
                    m | (u64::from(match_block_reduced_partial(&q[i..], &s[i..], 1, &reduction)) << i)
                });
                assert_eq!(reduced, expected, "shift {shift} len {len} avail {avail}");
                let expected = (0..len).fold(0u64, |m, i| m | (u64::from(q[i] & SEED_MASK != 0) << i));
                assert_eq!(seed, expected, "shift {shift} len {len} avail {avail}");
            }
        }
    }

    #[test]
    fn every_level_matches_scalar() {
        check_level(level::Portable::<16>);
        check_level(level::Portable::<32>);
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
}
