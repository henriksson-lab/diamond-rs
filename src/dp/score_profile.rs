//! Long score profiles.
//!
//! Rust counterpart of `diamond/src/dp/score_profile.{h,cpp}`. Standard
//! matrix profiles are built by one kernel for every SIMD level.

use crate::basic::value::{letter_mask, Letter, AMINO_ACID_COUNT, TRUE_AA};
use crate::stats::cbs::TargetMatrix;
use crate::stats::score_matrix::ScoreMatrix;
use crate::util::simd::level::{self, SimdKernel, SimdLevel};
use crate::util::simd::Arch;

pub const DEFAULT_PADDING: usize = 128;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LongScoreProfile<Score: Copy + Default> {
    pub data: Vec<Vec<Score>>,
    pub padding: usize,
}

impl<Score: Copy + Default> LongScoreProfile<Score> {
    pub const DEFAULT_PADDING: usize = DEFAULT_PADDING;

    /// Matches C++ `LongScoreProfile::LongScoreProfile`.
    pub fn new<P>(padding: P) -> Self
    where
        P: TryInto<i64>,
    {
        let padding = match padding.try_into() {
            Ok(padding) => padding,
            Err(_) => panic!("score-profile padding does not fit int64"),
        };
        LongScoreProfile {
            data: vec![Vec::new(); AMINO_ACID_COUNT],
            padding: padding.max(Self::DEFAULT_PADDING as i64) as usize,
        }
    }

    /// Matches C++ `LongScoreProfile::length`.
    pub fn length(&self) -> usize {
        self.data
            .first()
            .map(|row| row.len().saturating_sub(2 * self.padding))
            .unwrap_or(0)
    }

    /// Compatibility accessor using an unsigned profile offset.
    pub fn get(&self, letter: Letter, i: usize) -> &[Score] {
        self.get_signed(letter, i as i64)
    }

    /// Matches C++ `LongScoreProfile::get(Letter, int)`, including access to
    /// left-padding cells through a negative offset.
    pub fn get_signed(&self, letter: Letter, i: i64) -> &[Score] {
        let row = &self.data[letter as usize];
        let pos = i + self.padding as i64;
        assert!(pos >= 0, "score-profile offset precedes left padding");
        &row[pos as usize..]
    }

    /// Matches C++ `LongScoreProfile::pointers`.
    pub fn pointers(&self, offset: usize) -> Vec<&[Score]> {
        self.pointers_signed(offset as i64)
    }

    /// Signed-offset counterpart of C++ `pointers(int)`.
    pub fn pointers_signed(&self, offset: i64) -> Vec<&[Score]> {
        let mut v = Vec::with_capacity(AMINO_ACID_COUNT);
        for letter in 0..AMINO_ACID_COUNT {
            v.push(self.get_signed(letter as Letter, offset));
        }
        v
    }

    /// Matches C++ `LongScoreProfile::reverse` (including both padding areas).
    pub fn reverse(&self) -> Self {
        let mut r = self.clone();
        for row in &mut r.data {
            row.reverse();
        }
        r
    }
}

/// Rust counterpart of C++'s templated score-matrix `make_profile` overload.
///
/// C++ has an AVX2-only specialization inside this function: its byte-vector
/// `operator+=` saturates and skips CBS for ambiguous-letter rows. All other
/// dispatched architectures use the scalar loop, whose `int8_t +=` narrows by
/// wrapping on DIAMOND's supported compilers and applies CBS to every row.
/// Here CBS saturates on every path (UPSTREAM_BUGS.md), and whether the
/// ambiguous rows skip it follows the upstream build tier of the host
/// (`arch()`), not the SIMD level computing the profile: every level builds
/// the same profile for the same choice.
fn make_profile<Score: ProfileScore>(
    seq: &[Letter],
    cbs: Option<&[i8]>,
    padding: usize,
    matrix: &ScoreMatrix,
) -> LongScoreProfile<Score> {
    // Standard C++ builds leave WITH_AVX512 disabled, so an AVX-512-capable
    // host is reported as AVX2 and takes this specialization. Rust's global
    // detector reports the hardware capability independently of build flags,
    // hence both Rust variants map to the C++ AVX2 path here.
    let skip_ambiguous_cbs = matches!(crate::util::simd::arch(), Arch::Avx2 | Arch::Avx512);
    let mut profile = initialized_profile(seq.len(), padding);
    level::dispatch(ProfileRows::new(
        seq,
        cbs,
        matrix,
        skip_ambiguous_cbs,
        &mut profile,
    ));
    profile
}

fn initialized_profile<Score>(seq_len: usize, padding: usize) -> LongScoreProfile<Score>
where
    Score: Copy + Default + From<i8>,
{
    let mut profile = LongScoreProfile::new(padding);
    let len = seq_len + 2 * profile.padding;
    for row in &mut profile.data {
        row.resize(len, Score::from(-1));
    }
    profile
}

/// Profile cells: `i8`, or `i16` sign-extended from the byte scores (C++
/// `store_expanded`).
trait ProfileScore: Copy + Default + From<i8> {
    fn store<L: SimdLevel>(level: L, dst: &mut [Self], scores: L::I8);
}

impl ProfileScore for i8 {
    #[inline(always)]
    fn store<L: SimdLevel>(level: L, dst: &mut [i8], scores: L::I8) {
        level.store_i8(dst, scores);
    }
}

impl ProfileScore for i16 {
    #[inline(always)]
    fn store<L: SimdLevel>(level: L, dst: &mut [i16], scores: L::I8) {
        level.store_i8_as_i16(dst, scores);
    }
}

/// Fills the unpadded part of every profile row:
/// `row[letter][i] = matrix8[letter][seq[i] & LETTER_MASK]`, plus `cbs[i]`
/// (saturating) unless `skip_ambiguous_cbs` and `letter >= TRUE_AA`.
struct ProfileRows<'a, Score: Copy + Default> {
    seq: &'a [Letter],
    cbs: Option<&'a [i8]>,
    matrix8: &'a [i8],
    skip_ambiguous_cbs: bool,
    profile: &'a mut LongScoreProfile<Score>,
}

impl<'a, Score: Copy + Default> ProfileRows<'a, Score> {
    fn new(
        seq: &'a [Letter],
        cbs: Option<&'a [i8]>,
        matrix: &'a ScoreMatrix,
        skip_ambiguous_cbs: bool,
        profile: &'a mut LongScoreProfile<Score>,
    ) -> Self {
        if let Some(cbs) = cbs {
            assert!(
                cbs.len() >= seq.len(),
                "CBS vector must cover the complete sequence"
            );
        }
        ProfileRows {
            seq,
            cbs,
            matrix8: matrix.matrix8(),
            skip_ambiguous_cbs,
            profile,
        }
    }
}

impl<Score: ProfileScore> SimdKernel for ProfileRows<'_, Score> {
    type Output = ();

    #[inline(always)]
    fn run<L: SimdLevel>(self, level: L) {
        let lanes = L::I8_LANES;
        let len = self.seq.len();
        let body = len - len % lanes;
        let (seq, seq_tail) = self.seq.split_at(body);
        let padding = self.profile.padding;
        for (letter, row) in self.profile.data.iter_mut().enumerate() {
            // `lookup32_i8` masks the index to five bits, i.e. `letter_mask`.
            let table: &[i8; 32] = self.matrix8[letter << 5..][..32].try_into().unwrap();
            let cbs = self
                .cbs
                .filter(|_| !self.skip_ambiguous_cbs || letter < TRUE_AA as usize)
                .map(|cbs| cbs[..len].split_at(body));
            let (row, row_tail) = row[padding..padding + len].split_at_mut(body);
            let rows = row.chunks_exact_mut(lanes).zip(seq.chunks_exact(lanes));
            match cbs {
                Some((cbs, _)) => {
                    for ((dst, letters), bias) in rows.zip(cbs.chunks_exact(lanes)) {
                        let scores = level.lookup32_i8(table, level.load_i8(letters));
                        Score::store(level, dst, level.adds_i8(scores, level.load_i8(bias)));
                    }
                }
                None => {
                    for (dst, letters) in rows {
                        Score::store(level, dst, level.lookup32_i8(table, level.load_i8(letters)));
                    }
                }
            }
            if seq_tail.is_empty() {
                continue;
            }
            // The final partial vector, from zero-padded copies.
            let tail = seq_tail.len();
            let mut letters = [0i8; level::MAX_I8_LANES];
            letters[..tail].copy_from_slice(seq_tail);
            let mut scores = level.lookup32_i8(table, level.load_i8(&letters));
            if let Some((_, cbs_tail)) = cbs {
                let mut bias = [0i8; level::MAX_I8_LANES];
                bias[..tail].copy_from_slice(cbs_tail);
                scores = level.adds_i8(scores, level.load_i8(&bias));
            }
            let mut block = [Score::default(); level::MAX_I8_LANES];
            Score::store(level, &mut block, scores);
            row_tail.copy_from_slice(&block[..tail]);
        }
    }
}

pub fn make_profile8(
    seq: &[Letter],
    cbs: Option<&[i8]>,
    padding: usize,
    matrix: &ScoreMatrix,
) -> LongScoreProfile<i8> {
    make_profile(seq, cbs, padding, matrix)
}

pub fn make_profile16(
    seq: &[Letter],
    cbs: Option<&[i8]>,
    padding: usize,
    matrix: &ScoreMatrix,
) -> LongScoreProfile<i16> {
    make_profile(seq, cbs, padding, matrix)
}

/// Compatibility name retained for existing Rust callers.
pub fn make_profile16_target_matrix(
    seq: &[Letter],
    matrix: &TargetMatrix,
    padding: usize,
) -> LongScoreProfile<i16> {
    make_profile16_from_target_matrix(seq, matrix, padding)
}

/// Rust mapping of the `Stats::TargetMatrix` overload of C++ `make_profile16`.
pub fn make_profile16_from_target_matrix(
    seq: &[Letter],
    matrix: &TargetMatrix,
    padding: usize,
) -> LongScoreProfile<i16> {
    make_profile_from_target_matrix(seq, matrix, padding)
}

/// Rust counterpart of C++'s templated target-matrix `make_profile` overload.
fn make_profile_from_target_matrix<Score>(
    seq: &[Letter],
    matrix: &TargetMatrix,
    padding: usize,
) -> LongScoreProfile<Score>
where
    Score: Copy + Default + From<i8>,
{
    let mut profile = LongScoreProfile::new(padding);
    let len = seq.len() + 2 * profile.padding;
    for row in &mut profile.data {
        row.resize(len, Score::from(-1));
    }
    for letter in 0..AMINO_ACID_COUNT {
        let row = &matrix.scores[letter << 5..(letter + 1) << 5];
        for (i, &subject) in seq.iter().enumerate() {
            profile.data[letter][i + profile.padding] =
                Score::from(row[letter_mask(subject) as usize]);
        }
    }
    profile
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::basic::value::SEED_MASK;

    #[test]
    fn test_long_score_profile_length_and_get() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let seq: Vec<Letter> = vec![0, 1, 2, 3];
        let profile = make_profile16(&seq, None, 4, &sm);
        assert_eq!(profile.padding, DEFAULT_PADDING);
        assert_eq!(profile.length(), seq.len());
        assert_eq!(profile.get(0, 0)[0], sm.score(0, seq[0]) as i16);
        assert_eq!(profile.get_signed(0, -1)[0], -1);
        assert_eq!(profile.get_signed(0, seq.len() as i64)[0], -1);
        let pointers = profile.pointers_signed(-1);
        assert_eq!(pointers.len(), AMINO_ACID_COUNT);
        assert!(pointers.iter().all(|row| row[0] == -1));

        let negative_padding = LongScoreProfile::<i8>::new(-50_i64);
        assert_eq!(
            negative_padding.padding,
            LongScoreProfile::<i8>::DEFAULT_PADDING
        );
    }

    #[test]
    fn test_long_score_profile_cbs_and_reverse() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let seq: Vec<Letter> = vec![0, 1, 2];
        let cbs = vec![1, -2, 3];
        let profile = make_profile8(&seq, Some(&cbs), 128, &sm);
        assert_eq!(profile.get(0, 0)[0], (sm.score(0, seq[0]) + 1) as i8);
        let rev = profile.reverse();
        assert_eq!(rev.data[0].first(), profile.data[0].last());
        assert_eq!(rev.get(0, 0)[0], profile.get(0, seq.len() - 1)[0]);
    }

    #[test]
    fn test_cbs_byte_arithmetic_matches_both_cpp_dispatch_paths() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let seq = vec![SEED_MASK]; // masked A; C++ Sequence/ScoreVector strips the bit
        let cbs = vec![127];

        for avx2 in [false, true] {
            let p8 = make_profile_for_dispatch::<i8>(&seq, Some(&cbs), 0, &sm, avx2);
            let p16 = make_profile_for_dispatch::<i16>(&seq, Some(&cbs), 0, &sm, avx2);
            for letter in 0..AMINO_ACID_COUNT {
                let base = sm.matrix8()[letter << 5];
                let expected = if avx2 && letter >= TRUE_AA as usize {
                    base
                } else {
                    base.saturating_add(cbs[0])
                };
                assert_eq!(p8.get(letter as Letter, 0)[0], expected, "row {letter}");
                // C++ performs byte arithmetic before `store_expanded` converts
                // the AVX2 result to int16_t.
                assert_eq!(
                    p16.get(letter as Letter, 0)[0],
                    expected as i16,
                    "row {letter}"
                );
            }
        }

        let runtime = make_profile16(&seq, Some(&cbs), 0, &sm);
        let uses_avx2 = matches!(crate::util::simd::arch(), Arch::Avx2 | Arch::Avx512);
        let forced = make_profile_for_dispatch::<i16>(&seq, Some(&cbs), 0, &sm, uses_avx2);
        assert_eq!(runtime, forced);
    }

    #[test]
    fn test_empty_profile_has_cpp_padding_and_zero_logical_length() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let profile = make_profile8(&[], None, 0, &sm);
        assert_eq!(profile.length(), 0);
        assert_eq!(profile.data.len(), AMINO_ACID_COUNT);
        assert!(profile
            .data
            .iter()
            .all(|row| row.len() == 2 * DEFAULT_PADDING && row.iter().all(|&x| x == -1)));
    }

    #[test]
    fn test_make_profile16_target_matrix() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let q = crate::stats::cbs::compute_composition(&[0, 1, 2, 3, 4]);
        let t = crate::stats::cbs::compute_composition(&[0, 1, 1, 2, 3]);
        let matrix = TargetMatrix::from_hauser_global(&q, &t, &sm);
        let seq: Vec<Letter> = vec![0, 1, 2];
        let profile = make_profile16_target_matrix(&seq, &matrix, 4);
        let canonical = make_profile16_from_target_matrix(&seq, &matrix, 4);
        assert_eq!(profile.length(), seq.len());
        assert_eq!(profile.get(0, 0)[0], matrix.scores[0] as i16);
        assert_eq!(profile, canonical);

        let masked = vec![seq[0] | SEED_MASK];
        let masked_profile = make_profile16_from_target_matrix(&masked, &matrix, 4);
        assert_eq!(
            masked_profile.get(0, 0)[0],
            matrix.scores[seq[0] as usize] as i16
        );
    }

    /// Profile built by `level` with an explicit ambiguous-row CBS choice.
    fn profile_at<Score: ProfileScore, L: SimdLevel>(
        level: L,
        seq: &[Letter],
        cbs: Option<&[i8]>,
        padding: usize,
        matrix: &ScoreMatrix,
        skip_ambiguous_cbs: bool,
    ) -> LongScoreProfile<Score> {
        let mut profile = initialized_profile(seq.len(), padding);
        level.vectorize(ProfileRows::new(seq, cbs, matrix, skip_ambiguous_cbs, &mut profile));
        profile
    }

    fn check_level<L: SimdLevel>(level: L) {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let mut state = 0x8d26_15a9_d3c4_b7e1u64;
        for len in [0, 1, 7, 15, 16, 17, 31, 32, 33, 63, 64, 97, 257] {
            let mut seq = Vec::with_capacity(len);
            let mut cbs = Vec::with_capacity(len);
            for _ in 0..len {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                // Every letter code, with and without the seed mask bit.
                seq.push((((state >> 32) % 32) as i8) | if state & 1 == 0 { 0 } else { SEED_MASK });
                cbs.push((state >> 40) as i8);
            }
            for skip in [false, true] {
                for cbs in [None, Some(cbs.as_slice())] {
                    let expected8 = make_profile_for_dispatch::<i8>(&seq, cbs, 3, &sm, skip);
                    let expected16 = make_profile_for_dispatch::<i16>(&seq, cbs, 3, &sm, skip);
                    let actual8 = profile_at::<i8, L>(level, &seq, cbs, 3, &sm, skip);
                    let actual16 = profile_at::<i16, L>(level, &seq, cbs, 3, &sm, skip);
                    let what = format!("length {len} skip {skip} cbs {}", cbs.is_some());
                    assert_eq!(actual8, expected8, "i8 {what}");
                    assert_eq!(actual16, expected16, "i16 {what}");
                }
            }
        }
    }

    #[test]
    fn every_level_matches_scalar_reference() {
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

    /// Scalar reference: the C++ scalar loop (`avx2_specialization` false)
    /// or the C++ AVX2 specialization, both with saturating CBS.
    fn make_profile_for_dispatch<Score>(
        seq: &[Letter],
        cbs: Option<&[i8]>,
        padding: usize,
        matrix: &ScoreMatrix,
        avx2_specialization: bool,
    ) -> LongScoreProfile<Score>
    where
        Score: Copy + Default + From<i8>,
    {
        let mut profile = initialized_profile(seq.len(), padding);
        for letter in 0..AMINO_ACID_COUNT {
            let scores = &matrix.matrix8()[letter << 5..(letter + 1) << 5];
            for (i, &subject) in seq.iter().enumerate() {
                let mut score = scores[letter_mask(subject) as usize];
                if let Some(cbs) = cbs {
                    if !avx2_specialization || letter < TRUE_AA as usize {
                        score = score.saturating_add(cbs[i]);
                    }
                }
                profile.data[letter][i + profile.padding] = Score::from(score);
            }
        }
        profile
    }
}
