//! Score-only banded SWIPE in signed 16-bit lanes: upstream
//! `dp/swipe/banded_swipe.h` in its score-only `int16_t` configuration.
//!
//! One target per lane (16 with AVX2, 8 with SSE4.1 or NEON, and 8 on the
//! scalar `Portable` level, same arithmetic; SWIPE scores with the scalar
//! `i32` kernel instead when no vector level is detected). The lanes share a
//! query but may have different lengths and diagonal bands: every lane is
//! expanded to a common moving band, so each row addresses one query letter
//! for all lanes and the substitution profile stays in vector form, and the
//! cells of a lane outside its own band are masked before their gap state can
//! reach a cell of the band. A lane whose score reaches `i16::MAX` is
//! reported in `overflow_mask` and must be recomputed in a wider tier. The
//! kernel is written once over [`SimdLevel`]; the byte tier
//! ([`super::simd_score8`]) shares the band geometry.

use crate::basic::value::{Letter, AMINO_ACID_COUNT, LETTER_MASK};
use crate::stats::score_matrix::ScoreMatrix;
use crate::util::simd::level::{self, SimdKernel, SimdLevel, MAX_I16_LANES, MAX_I8_LANES};

/// One target lane of a batch.
#[derive(Clone, Copy, Debug)]
pub(crate) struct ScoreTarget<'a> {
    pub subject: &'a [Letter],
    pub d_begin: i32,
    pub d_end: i32,
}

/// Scores of one batch, lane `k` for target `k` (both tiers): only the lanes
/// of the batch's targets are meaningful. Bit `k` of `overflow_mask` is set
/// when lane `k` saturated.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct LaneScores {
    pub scores: [i32; MAX_I8_LANES],
    pub overflow_mask: u32,
}

impl LaneScores {
    pub(crate) fn empty() -> Self {
        Self {
            scores: [0; MAX_I8_LANES],
            overflow_mask: 0,
        }
    }
}

/// One DP row of all lanes, aligned for whole-vector loads at every level.
#[derive(Clone, Copy)]
#[repr(C, align(32))]
struct Row([i16; MAX_I16_LANES]);

/// DP rows reused across batches (score row, horizontal-gap row, and the
/// composition-based bias of every query position in all lanes).
#[derive(Default)]
pub(crate) struct ScoreScratch {
    h: Vec<Row>,
    e: Vec<Row>,
    cbs: Vec<Row>,
}

/// Number of target lanes [`score_batch_i16`] accepts on this machine.
pub(crate) fn lanes() -> usize {
    level::best_i16_lanes()
}

/// Score at most [`lanes`] targets in `i16` lanes.
///
/// `None` when the batch is empty or too large, `cbs` is shorter than the
/// query, the query has a letter outside the amino-acid profile, or the
/// penalties are outside the kernel's range; the caller then uses the scalar
/// `i32` kernel. `semi_global` selects upstream's `DELTA = 0`
/// specialization, local alignment the `SHRT_MIN`-biased one. Adjusted
/// target matrices use other score scaling and stay on the scalar path.
pub(crate) fn score_batch_i16(
    query: &[Letter],
    targets: &[ScoreTarget<'_>],
    score_matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    scratch: &mut ScoreScratch,
) -> Option<LaneScores> {
    let kernel = Banded16::new(query, targets, score_matrix, cbs, semi_global, scratch, lanes())?;
    Some(level::dispatch(kernel))
}

/// The common moving band of a batch (upstream `banded_swipe.h`): every
/// lane's band is widened to the batch's widest, aligned at its end, and the
/// rows of a column are query positions `i0 + column ..= i1 + column`.
pub(super) struct BandGeometry {
    pub band: usize,
    pub i0: i32,
    pub i1: i32,
    /// Subject position of lane `k` in column 0 (negative: starts later).
    pub subject_start: [i32; MAX_I8_LANES],
    /// First row of lane `k`'s own band.
    pub band_offset: [usize; MAX_I8_LANES],
    pub columns: usize,
}

impl BandGeometry {
    /// `None` if no target has a non-empty band.
    #[inline(always)]
    pub fn new(query_len: usize, targets: &[ScoreTarget<'_>]) -> Option<Self> {
        let band = targets
            .iter()
            .map(|target| (target.d_end - target.d_begin).max(0) as usize)
            .max()
            .unwrap_or(0);
        if band == 0 {
            return None;
        }
        let i1 = targets
            .iter()
            .map(|target| (target.d_end - 1).max(0))
            .min()
            .unwrap_or(0);
        let i0 = i1 + 1 - band as i32;
        let mut subject_start = [0i32; MAX_I8_LANES];
        let mut band_offset = [0usize; MAX_I8_LANES];
        let mut columns = 0usize;
        for (lane, target) in targets.iter().enumerate() {
            let expanded_begin = target.d_end - band as i32;
            subject_start[lane] = i1 - (target.d_end - 1);
            band_offset[lane] = (target.d_begin - expanded_begin).max(0) as usize;
            let subject_end = ((query_len as i32 - 1 - expanded_begin)
                .min(target.subject.len() as i32 - 1)
                + 1)
            .max(0);
            columns = columns.max((subject_end - subject_start[lane]).max(0) as usize);
        }
        Some(Self {
            band,
            i0,
            i1,
            subject_start,
            band_offset,
            columns,
        })
    }

    /// Rows of `column` inside the query.
    #[inline(always)]
    pub fn query_rows(&self, column: usize, query_len: usize) -> (i32, usize, usize) {
        let moving_i0 = self.i0 + column as i32;
        let query_begin = moving_i0.max(0);
        let query_end = (self.i1 + column as i32).min(query_len as i32 - 1) + 1;
        (
            moving_i0,
            (query_begin - moving_i0) as usize,
            (query_end - moving_i0).max(0) as usize,
        )
    }
}

/// Row `letter` of a 32-column score table.
#[inline(always)]
pub(super) fn table_row(matrix: &[i8; 32 * 32], letter: usize) -> &[i8; 32] {
    matrix[letter * 32..letter * 32 + 32].try_into().unwrap()
}

struct Banded16<'a> {
    query: &'a [Letter],
    targets: &'a [ScoreTarget<'a>],
    matrix: &'a [i8; 32 * 32],
    cbs: &'a [i8],
    semi_global: bool,
    gap_open: i16,
    gap_extend: i16,
    scratch: &'a mut ScoreScratch,
}

impl<'a> Banded16<'a> {
    fn new(
        query: &'a [Letter],
        targets: &'a [ScoreTarget<'a>],
        score_matrix: &'a ScoreMatrix,
        cbs: &'a [i8],
        semi_global: bool,
        scratch: &'a mut ScoreScratch,
        lanes: usize,
    ) -> Option<Self> {
        if targets.is_empty()
            || targets.len() > lanes
            || (!cbs.is_empty() && cbs.len() < query.len())
        {
            return None;
        }
        // The profile holds the amino-acid rows only.
        if query
            .iter()
            .any(|&letter| (letter & LETTER_MASK) as usize >= AMINO_ACID_COUNT)
        {
            return None;
        }
        let gap_open = score_matrix
            .gap_open()
            .checked_add(score_matrix.gap_extend())?;
        let gap_extend = score_matrix.gap_extend();
        // Unreachable states sit near `i16::MIN`; penalties up to this
        // bound keep their saturating subtraction exact where it matters.
        if !(0..=16_000).contains(&gap_open) || !(0..=16_000).contains(&gap_extend) {
            return None;
        }
        Some(Self {
            query,
            targets,
            // The `i8` table (equal to the 16-bit scores for the 26 letters,
            // `score_matrix::tests`), looked up per subject vector as
            // upstream's AVX2 `ScoreVector<int16_t>` does.
            matrix: score_matrix.matrix8(),
            cbs,
            semi_global,
            gap_open: gap_open as i16,
            gap_extend: gap_extend as i16,
            scratch,
        })
    }

    #[inline(always)]
    fn run_at<L: SimdLevel, const SEMI_GLOBAL: bool, const HAS_CBS: bool>(
        self,
        level: L,
    ) -> LaneScores {
        let Self {
            query,
            targets,
            matrix,
            cbs,
            gap_open,
            gap_extend,
            scratch,
            ..
        } = self;
        let Some(geometry) = BandGeometry::new(query.len(), targets) else {
            return LaneScores::empty();
        };
        let band = geometry.band;
        let lane_count = targets.len();
        let delta = if SEMI_GLOBAL { 0 } else { i16::MIN };
        let zero = level.splat_i16(0);
        let dp_zero = level.splat_i16(delta);
        let lane_off = level.splat_i16(i16::MIN);
        let go = level.splat_i16(gap_open);
        let ge = level.splat_i16(gap_extend);
        scratch.h.clear();
        scratch.h.resize(band, Row([delta; MAX_I16_LANES]));
        scratch.e.clear();
        scratch.e.resize(band + 1, Row([delta; MAX_I16_LANES]));
        if HAS_CBS {
            scratch.cbs.clear();
            scratch
                .cbs
                .extend(cbs[..query.len()].iter().map(|&bias| Row([i16::from(bias); MAX_I16_LANES])));
        }

        // Upstream `RangePartition`: each segment of rows has a constant
        // lane mask, 0 for lanes whose own band has begun and `i16::MIN`
        // otherwise.
        let mut ordered_offsets = [(0usize, 0usize); MAX_I16_LANES];
        for lane in 0..lane_count {
            ordered_offsets[lane] = (geometry.band_offset[lane], lane);
        }
        ordered_offsets[..lane_count].sort_unstable();
        let mut segment_begin = [0usize; MAX_I16_LANES];
        let mut segment_end = [0usize; MAX_I16_LANES];
        let mut segment_masks = [lane_off; MAX_I16_LANES];
        let mut segment_count = 0usize;
        let mut lanes = [i16::MIN; MAX_I16_LANES];
        let mut cursor = 0usize;
        while cursor < lane_count {
            let begin = ordered_offsets[cursor].0;
            while cursor < lane_count && ordered_offsets[cursor].0 == begin {
                lanes[ordered_offsets[cursor].1] = 0;
                cursor += 1;
            }
            segment_begin[segment_count] = begin;
            segment_masks[segment_count] = level.load_i16(&lanes);
            segment_count += 1;
        }
        for segment in 0..segment_count {
            segment_end[segment] = if segment + 1 < segment_count {
                segment_begin[segment + 1]
            } else {
                band
            };
        }
        // Semi-global: all ones in the lanes inside their own band.
        let mut segment_in_band = [zero; MAX_I16_LANES];
        if SEMI_GLOBAL {
            for segment in 0..segment_count {
                let mut lanes = [0i16; MAX_I16_LANES];
                for lane in 0..lane_count {
                    if segment_begin[segment] >= geometry.band_offset[lane] {
                        lanes[lane] = -1;
                    }
                }
                segment_in_band[segment] = level.load_i16(&lanes);
            }
        }

        let mut best = dp_zero;
        for column in 0..geometry.columns {
            // Semi-global mode holds every cell of a lane outside its subject
            // or its own band at zero, the boundary of a lone target, so a
            // score does not depend on the other targets of the batch (round
            // 9; see `simd_endpoint_pair::banded_impl`).
            let mut subject = [0i8; MAX_I8_LANES];
            let mut inactive = [i16::MIN; MAX_I16_LANES];
            let mut started = [0i16; MAX_I16_LANES];
            for (lane, target) in targets.iter().enumerate() {
                let pos = geometry.subject_start[lane] + column as i32;
                if pos >= 0 && pos < target.subject.len() as i32 {
                    subject[lane] = target.subject[pos as usize] & LETTER_MASK;
                    inactive[lane] = 0;
                    started[lane] = -1;
                }
            }
            let inactive = level.load_i16(&inactive);
            let started = level.load_i16(&started);
            // Upstream's AVX2 `ScoreVector<int16_t>(letter, subject)`: one
            // table lookup per query letter for all lanes.
            let subject = level.load_i8(&subject);
            let mut profile = [zero; 32];
            for (letter, slot) in profile[..AMINO_ACID_COUNT].iter_mut().enumerate() {
                *slot = level.widen_low_i8(level.lookup32_i8(table_row(matrix, letter), subject));
            }

            let (moving_i0, query_row_begin, query_row_end) =
                geometry.query_rows(column, query.len());
            let mut vertical = dp_zero;
            let mut col_best = dp_zero;
            for segment in 0..segment_count {
                let row_begin = segment_begin[segment].max(query_row_begin);
                let row_end = segment_end[segment].min(query_row_end);
                if row_begin >= row_end {
                    continue;
                }
                let target_mask = level.or_i16(segment_masks[segment], inactive);
                let keep = level.and_i16(segment_in_band[segment], started);
                vertical = level.adds_i16(vertical, target_mask);
                if SEMI_GLOBAL {
                    vertical = level.and_i16(vertical, keep);
                }
                let rows = row_end - row_begin;
                let q_start = (moving_i0 + row_begin as i32) as usize;
                let letters = &query[q_start..q_start + rows];
                let biases = if HAS_CBS {
                    &scratch.cbs[q_start..q_start + rows]
                } else {
                    &[][..]
                };
                let h = &mut scratch.h[row_begin..row_end];
                let e = &mut scratch.e[row_begin..row_end + 1];
                for row in 0..rows {
                    let mut substitution = profile[(letters[row] & LETTER_MASK) as usize];
                    if HAS_CBS {
                        substitution = level.adds_i16(substitution, level.load_i16(&biases[row].0));
                    }
                    let substitution = level.adds_i16(substitution, target_mask);
                    let diagonal = level.adds_i16(level.load_i16(&h[row].0), substitution);
                    let horizontal = level.adds_i16(level.load_i16(&e[row + 1].0), target_mask);
                    let mut score = level.max_i16(diagonal, horizontal);
                    score = level.max_i16(score, vertical);
                    if SEMI_GLOBAL {
                        score = level.and_i16(score, keep);
                    }
                    let open = level.subs_i16(score, go);
                    let mut next_horizontal = level.max_i16(level.subs_i16(horizontal, ge), open);
                    vertical = level.max_i16(level.subs_i16(vertical, ge), open);
                    if SEMI_GLOBAL {
                        next_horizontal = level.and_i16(next_horizontal, keep);
                        vertical = level.and_i16(vertical, keep);
                    }
                    level.store_i16(&mut h[row].0, score);
                    level.store_i16(&mut e[row].0, next_horizontal);
                    col_best = level.max_i16(col_best, score);
                }
            }
            best = level.max_i16(best, col_best);
        }

        let mut raw = [0i16; MAX_I16_LANES];
        level.store_i16(&mut raw, best);
        let saturated =
            level.negative_lanes_i16(level.eq_i16(best, level.splat_i16(i16::MAX)));
        let mut result = LaneScores::empty();
        for lane in 0..lane_count {
            result.scores[lane] = i32::from(raw[lane]) - i32::from(delta);
        }
        result.overflow_mask = saturated & lane_mask(lane_count);
        result
    }
}

/// The low `lanes` bits.
pub(super) fn lane_mask(lanes: usize) -> u32 {
    if lanes >= 32 {
        u32::MAX
    } else {
        (1 << lanes) - 1
    }
}

impl SimdKernel for Banded16<'_> {
    type Output = LaneScores;

    #[inline(always)]
    fn run<L: SimdLevel>(self, level: L) -> LaneScores {
        match (self.semi_global, !self.cbs.is_empty()) {
            (true, true) => self.run_at::<L, true, true>(level),
            (true, false) => self.run_at::<L, true, false>(level),
            (false, true) => self.run_at::<L, false, true>(level),
            (false, false) => self.run_at::<L, false, false>(level),
        }
    }
}

#[cfg(test)]
pub(super) fn score_batch_i16_at<L: SimdLevel>(
    level: L,
    query: &[Letter],
    targets: &[ScoreTarget<'_>],
    score_matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    scratch: &mut ScoreScratch,
) -> Option<LaneScores> {
    let kernel =
        Banded16::new(query, targets, score_matrix, cbs, semi_global, scratch, L::I16_LANES)?;
    Some(level.vectorize(kernel))
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;
    use crate::basic::value::{SEED_MASK, SUPER_HARD_MASK};

    /// Exact local strict-band Smith-Waterman score in `i32`.
    pub(in crate::dp::swipe) fn scalar_local(
        query: &[Letter],
        target: ScoreTarget<'_>,
        matrix: &ScoreMatrix,
        cbs: &[i8],
    ) -> i32 {
        let neg = i32::MIN / 4;
        let open = matrix.gap_open() + matrix.gap_extend();
        let extend = matrix.gap_extend();
        let mut prev_h = vec![0; query.len() + 1];
        let mut prev_e = vec![neg; query.len() + 1];
        let mut best = 0;
        for (j, &subject_letter) in target.subject.iter().enumerate() {
            let mut h = vec![0; query.len() + 1];
            let mut e = vec![neg; query.len() + 1];
            let mut vertical = neg;
            for i in 1..=query.len() {
                let q = i - 1;
                if (q as i32) < target.d_begin + j as i32 || q as i32 >= target.d_end + j as i32 {
                    continue;
                }
                let substitution = matrix.score(query[q] & LETTER_MASK, subject_letter & LETTER_MASK)
                    + cbs.get(q).copied().map_or(0, i32::from);
                let score = (prev_h[i - 1] + substitution).max(prev_e[i]).max(vertical).max(0);
                h[i] = score;
                e[i] = (prev_e[i] - extend).max(score - open);
                vertical = (vertical - extend).max(score - open);
                best = best.max(score);
            }
            prev_h = h;
            prev_e = e;
        }
        best
    }

    pub(in crate::dp::swipe) struct Rng(pub u64);

    impl Rng {
        pub fn next(&mut self) -> u32 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (self.0 >> 33) as u32
        }

        /// Mostly the 20 amino acids; also X, `*`, the hard mask and
        /// seed-marked letters.
        pub fn letter(&mut self) -> Letter {
            match self.next() % 40 {
                0 => SUPER_HARD_MASK,
                1 => 23,
                2 => 24,
                3 => (self.next() % 20) as Letter | SEED_MASK,
                v => (v % 20) as Letter,
            }
        }
    }

    /// A random batch: subjects (some homologous to the query) and bands
    /// inside, overhanging and outside the matrix, empty ones included.
    pub(in crate::dp::swipe) fn random_batch(
        rng: &mut Rng,
        lanes: usize,
        max_qlen: usize,
    ) -> (Vec<Letter>, Vec<Vec<Letter>>, Vec<(i32, i32)>, Vec<i8>) {
        let qlen = 1 + rng.next() as usize % max_qlen;
        let query: Vec<Letter> = (0..qlen).map(|_| rng.letter()).collect();
        let count = 1 + rng.next() as usize % lanes;
        let mut subjects = Vec::with_capacity(count);
        let mut bands = Vec::with_capacity(count);
        for _ in 0..count {
            let mut diagonal = None;
            let subject: Vec<Letter> = if rng.next() % 3 == 0 {
                let start = rng.next() as usize % qlen;
                diagonal = Some(start as i32);
                let mut s = query[start..].repeat(1 + rng.next() as usize % 3);
                for letter in s.iter_mut() {
                    if rng.next() % 8 == 0 {
                        *letter = rng.letter();
                    }
                }
                s.truncate(1 + rng.next() as usize % s.len());
                s
            } else {
                (0..1 + rng.next() as usize % (max_qlen + 20)).map(|_| rng.letter()).collect()
            };
            let lo = 1 - subject.len() as i32;
            let hi = qlen as i32;
            let width = match rng.next() % 8 {
                0 => -(rng.next() as i32 % 3),
                1 => 1 + rng.next() as i32 % (2 * max_qlen as i32),
                _ => 1 + rng.next() as i32 % 40,
            };
            let d_begin = match diagonal {
                // Around the homologous diagonal (high scores).
                Some(diagonal) if rng.next() % 2 == 0 => diagonal - rng.next() as i32 % 8,
                _ => (rng.next() as i32).rem_euclid(hi - lo + 40) + lo - 20,
            };
            subjects.push(subject);
            bands.push((d_begin, d_begin + width));
        }
        let cbs = if rng.next() % 3 == 0 {
            Vec::new()
        } else {
            (0..qlen).map(|_| (rng.next() % 9) as i8 - 4).collect()
        };
        (query, subjects, bands, cbs)
    }

    pub(in crate::dp::swipe) fn targets<'a>(
        subjects: &'a [Vec<Letter>],
        bands: &[(i32, i32)],
    ) -> Vec<ScoreTarget<'a>> {
        subjects
            .iter()
            .zip(bands)
            .map(|(subject, &(d_begin, d_end))| ScoreTarget {
                subject,
                d_begin,
                d_end,
            })
            .collect()
    }

    fn portable_reference(
        lanes: usize,
        query: &[Letter],
        targets: &[ScoreTarget<'_>],
        matrix: &ScoreMatrix,
        cbs: &[i8],
        semi_global: bool,
    ) -> Option<LaneScores> {
        let mut scratch = ScoreScratch::default();
        match lanes {
            8 => score_batch_i16_at(level::Portable::<16>, query, targets, matrix, cbs, semi_global, &mut scratch),
            16 => score_batch_i16_at(level::Portable::<32>, query, targets, matrix, cbs, semi_global, &mut scratch),
            other => panic!("no portable reference for {other} lanes"),
        }
    }

    fn check_level<L: SimdLevel>(level: L) {
        let matrices = [
            ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 0).unwrap(),
            ScoreMatrix::new("BLOSUM45", 14, 2, 0, 1, 0).unwrap(),
        ];
        let mut rng = Rng(0x5eed_cafe_1616);
        // One scratch across batches of every shape.
        let mut scratch = ScoreScratch::default();
        let mut compared = 0;
        for case in 0..400 {
            let matrix = &matrices[case % 2];
            let (query, subjects, bands, cbs) =
                random_batch(&mut rng, L::I16_LANES, if case % 10 == 0 { 400 } else { 90 });
            let targets = targets(&subjects, &bands);
            for semi_global in [false, true] {
                let got = score_batch_i16_at(level, &query, &targets, matrix, &cbs, semi_global, &mut scratch)
                    .unwrap();
                let context = format!("case {case} semi {semi_global} bands {bands:?}");
                assert_eq!(
                    Some(got),
                    portable_reference(L::I16_LANES, &query, &targets, matrix, &cbs, semi_global),
                    "{context}"
                );
                assert_eq!(got.overflow_mask, 0, "{context}");
                for (lane, &target) in targets.iter().enumerate() {
                    if semi_global {
                        // A lane scores as if alone in its batch.
                        let alone = score_batch_i16_at(
                            level,
                            &query,
                            &[target],
                            matrix,
                            &cbs,
                            true,
                            &mut ScoreScratch::default(),
                        )
                        .unwrap();
                        assert_eq!(got.scores[lane], alone.scores[0], "{context} lane {lane}");
                    } else {
                        assert_eq!(
                            got.scores[lane],
                            scalar_local(&query, target, matrix, &cbs),
                            "{context} lane {lane}"
                        );
                    }
                    compared += 1;
                }
                assert!(got.scores[targets.len()..].iter().all(|&score| score == 0));
            }
        }
        assert!(compared > 2000, "{compared}");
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

    #[test]
    fn dispatch_matches_portable_and_reports_overflow_per_lane() {
        // The local kernel is `SHRT_MIN`-biased: W/W scores of 11 accumulate
        // through 65,535 before the lane saturates.
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 0).unwrap();
        let query = vec![17; 7_000];
        let long = vec![17; 7_000];
        let short = vec![17; 20];
        let mut targets = vec![
            ScoreTarget {
                subject: &long,
                d_begin: 0,
                d_end: 1,
            },
            ScoreTarget {
                subject: &short,
                d_begin: 0,
                d_end: 1,
            },
        ];
        targets.resize(lanes(), targets[1]);
        targets[lanes() - 1] = targets[0];
        let overflow = 1 | 1 << (lanes() - 1);
        for semi_global in [false, true] {
            let got = score_batch_i16(&query, &targets, &matrix, &[], semi_global, &mut ScoreScratch::default())
                .unwrap();
            assert_eq!(got.overflow_mask, overflow);
            assert_eq!(got.scores[1], 220);
            assert_eq!(
                Some(got),
                portable_reference(lanes(), &query, &targets, &matrix, &[], semi_global)
            );
        }
        // Semi-global lanes saturate at `i16::MAX`.
        let medium = vec![17; 3_000];
        let got = score_batch_i16(
            &query,
            &[ScoreTarget {
                subject: &medium,
                d_begin: 0,
                d_end: 1,
            }],
            &matrix,
            &[],
            true,
            &mut ScoreScratch::default(),
        )
        .unwrap();
        assert_eq!((got.scores[0], got.overflow_mask), (i16::MAX as i32, 1));
        let got = score_batch_i16(
            &query,
            &[ScoreTarget {
                subject: &medium,
                d_begin: 0,
                d_end: 1,
            }],
            &matrix,
            &[],
            false,
            &mut ScoreScratch::default(),
        )
        .unwrap();
        assert_eq!((got.scores[0], got.overflow_mask), (33_000, 0));
    }

    #[test]
    fn seed_mask_is_lookup_only_metadata() {
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 0).unwrap();
        let query = vec![17; 12];
        let plain = vec![17; 12];
        let marked: Vec<_> = plain.iter().map(|&letter| letter | SEED_MASK).collect();
        let marked_query: Vec<_> = query.iter().map(|&letter| letter | SEED_MASK).collect();
        let targets = [
            ScoreTarget {
                subject: &plain,
                d_begin: 0,
                d_end: 1,
            },
            ScoreTarget {
                subject: &marked,
                d_begin: 0,
                d_end: 1,
            },
        ];
        let mut scratch = ScoreScratch::default();
        let got = score_batch_i16(&query, &targets, &matrix, &[], false, &mut scratch).unwrap();
        assert_eq!(got.scores[..2], [132, 132]);
        let got = score_batch_i16(&marked_query, &targets, &matrix, &[], false, &mut scratch).unwrap();
        assert_eq!(got.scores[..2], [132, 132]);
    }

    #[test]
    fn semi_global_does_not_clamp_each_cell_to_zero() {
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 0).unwrap();
        let query: Vec<Letter> = b"011000010110111010111100000101"
            .iter()
            .map(|&x| (x - b'0') as Letter)
            .collect();
        let subject: Vec<Letter> = b"11010110011001100101010101"
            .iter()
            .map(|&x| (x - b'0') as Letter)
            .collect();
        let targets = [ScoreTarget {
            subject: &subject,
            d_begin: -3,
            d_end: 13,
        }];
        let got = score_batch_i16(&query, &targets, &matrix, &[], true, &mut ScoreScratch::default())
            .unwrap();
        assert_eq!((got.scores[0], got.overflow_mask), (69, 0));
    }

    #[test]
    fn rejects_inputs_outside_the_kernel_contract() {
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 0).unwrap();
        let query = [0, 1, 2];
        let target = ScoreTarget {
            subject: &query,
            d_begin: 0,
            d_end: 1,
        };
        let mut scratch = ScoreScratch::default();
        let mut run = |query: &[Letter], targets: &[ScoreTarget<'_>], cbs: &[i8]| {
            score_batch_i16(query, targets, &matrix, cbs, false, &mut scratch).is_some()
        };
        assert!(run(&query, &[target], &[]));
        assert!(run(&query, &vec![target; lanes()], &[1, 2, 3]));
        assert!(!run(&query, &[], &[]));
        assert!(!run(&query, &vec![target; lanes() + 1], &[]));
        assert!(!run(&query, &[target], &[1, 2]));
        // Letter codes past the amino acids have no profile row.
        assert!(!run(&[0, AMINO_ACID_COUNT as Letter], &[target], &[]));
        assert!(run(&[0, SUPER_HARD_MASK | SEED_MASK], &[target], &[]));
        // An empty band scores zero.
        let empty = ScoreTarget {
            subject: &query,
            d_begin: 2,
            d_end: 2,
        };
        let got = score_batch_i16(&query, &[empty], &matrix, &[], false, &mut ScoreScratch::default());
        assert_eq!(got, Some(LaneScores::empty()));
    }

    /// The kernel reads the `i8` table: equal to the 16-bit scores, and to
    /// the biased split tables upstream's AVX2 `int16_t` profile reads, for
    /// every letter pair of the alphabet.
    #[test]
    fn byte_table_holds_the_word_scores() {
        for (name, go, ge, stop) in [("BLOSUM62", 11, 1, 1), ("BLOSUM45", 14, 2, 1), ("PAM30", 9, 1, 1), ("BLOSUM62", 11, 1, 10)] {
            let matrix = ScoreMatrix::new(name, go, ge, 0, stop, 0).unwrap();
            for i in 0..AMINO_ACID_COUNT {
                for j in 0..AMINO_ACID_COUNT {
                    let byte = i32::from(matrix.matrix8()[i * 32 + j]);
                    assert_eq!(byte, i32::from(matrix.matrix16()[i * 32 + j]), "{name} {i} {j}");
                    let split = if j < 16 { matrix.matrix8u_low() } else { matrix.matrix8u_high() };
                    let biased = i32::from(split[i * 32 + j % 16] as u8) - i32::from(matrix.bias());
                    assert_eq!(byte, biased, "{name} {i} {j}");
                }
            }
        }
    }
}
