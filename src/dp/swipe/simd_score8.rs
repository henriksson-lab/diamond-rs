//! Score-only banded SWIPE in signed byte lanes, the first score tier of
//! upstream `dp/swipe/banded_swipe.h` (`int8_t`).
//!
//! One target per lane (32 with AVX2, 16 with SSE4.1 or NEON, and 16 on the
//! scalar `Portable` level, same arithmetic; SWIPE uses the scalar `i32`
//! kernel without a vector level) in the common moving band of [`super::simd_score::BandGeometry`]. A lane whose score reaches
//! `i8::MAX` is reported in `overflow_mask` and promoted to the `i16` tier.
//! The kernel is written once over [`SimdLevel`].

use super::simd_score::{lane_mask, table_row, BandGeometry, LaneScores, ScoreTarget};
use crate::basic::value::{Letter, AMINO_ACID_COUNT, LETTER_MASK, SUPER_HARD_MASK};
use crate::stats::score_matrix::ScoreMatrix;
use crate::util::simd::level::{self, SimdKernel, SimdLevel, MAX_I8_LANES};

/// Partitions of the band: one per distinct lane band start, plus one.
const MAX_PARTS: usize = MAX_I8_LANES + 1;

/// One DP row of all lanes, aligned for whole-vector loads at every level.
#[derive(Clone, Copy)]
#[repr(C, align(32))]
struct Row([i8; MAX_I8_LANES]);

/// DP rows reused across batches (score row, horizontal-gap row, and the
/// composition-based bias of every query position in all lanes).
#[derive(Default)]
pub(crate) struct Scratch8 {
    h: Vec<Row>,
    e: Vec<Row>,
    cbs: Vec<Row>,
}

/// Number of target lanes [`score_batch_i8`] accepts on this machine.
pub(crate) fn lanes() -> usize {
    level::best_i8_lanes()
}

/// Score at most [`lanes`] targets in byte lanes.
///
/// `None` when the batch is empty or too large, `cbs` is shorter than the
/// query, or the penalties are outside `0..=63`. `semi_global` selects
/// upstream's `DELTA = 0` specialization, local alignment the
/// `SCHAR_MIN`-biased one.
pub(crate) fn score_batch_i8(
    query: &[Letter],
    targets: &[ScoreTarget<'_>],
    score_matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    scratch: &mut Scratch8,
) -> Option<LaneScores> {
    let kernel = Banded8::new(query, targets, score_matrix, cbs, semi_global, scratch, lanes())?;
    Some(level::dispatch(kernel))
}

struct Banded8<'a> {
    query: &'a [Letter],
    targets: &'a [ScoreTarget<'a>],
    matrix: &'a [i8; 32 * 32],
    cbs: &'a [i8],
    semi_global: bool,
    gap_open: i8,
    gap_extend: i8,
    scratch: &'a mut Scratch8,
}

impl<'a> Banded8<'a> {
    fn new(
        query: &'a [Letter],
        targets: &'a [ScoreTarget<'a>],
        score_matrix: &'a ScoreMatrix,
        cbs: &'a [i8],
        semi_global: bool,
        scratch: &'a mut Scratch8,
        lanes: usize,
    ) -> Option<Self> {
        if targets.is_empty()
            || targets.len() > lanes
            || (!cbs.is_empty() && cbs.len() < query.len())
        {
            return None;
        }
        let gap_open = score_matrix
            .gap_open()
            .checked_add(score_matrix.gap_extend())?;
        let gap_extend = score_matrix.gap_extend();
        if !(0..=63).contains(&gap_open) || !(0..=63).contains(&gap_extend) {
            return None;
        }
        Some(Self {
            query,
            targets,
            matrix: score_matrix.matrix8(),
            cbs,
            semi_global,
            gap_open: gap_open as i8,
            gap_extend: gap_extend as i8,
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
        let delta = if SEMI_GLOBAL { 0 } else { i8::MIN };
        let zero = level.splat_i8(0);
        let dp_zero = level.splat_i8(delta);
        let go = level.splat_i8(gap_open);
        let ge = level.splat_i8(gap_extend);
        scratch.h.clear();
        scratch.h.resize(band, Row([delta; MAX_I8_LANES]));
        scratch.e.clear();
        scratch.e.resize(band + 1, Row([delta; MAX_I8_LANES]));
        if HAS_CBS {
            // Upstream `CBSBuffer`: one broadcast per query position.
            scratch.cbs.clear();
            scratch
                .cbs
                .extend(cbs[..query.len()].iter().map(|&bias| Row([bias; MAX_I8_LANES])));
        }

        // Upstream STRICT_BAND: partition the rows where lanes enter their
        // own bands and hold one mask (0 inside, `i8::MIN` before) in each.
        let mut offsets = geometry.band_offset;
        offsets[..lane_count].sort_unstable();
        let mut part_bounds = [0usize; MAX_PARTS + 1];
        let mut part_masks = [zero; MAX_PARTS];
        let mut part_count = 0usize;
        let mut part_begin = 0usize;
        for &offset in &offsets[..lane_count] {
            let offset = offset.min(band);
            if offset <= part_begin || offset == band {
                continue;
            }
            part_bounds[part_count] = part_begin;
            part_masks[part_count] = entered(level, &geometry.band_offset[..lane_count], part_begin);
            part_count += 1;
            part_begin = offset;
        }
        part_bounds[part_count] = part_begin;
        part_masks[part_count] = entered(level, &geometry.band_offset[..lane_count], part_begin);
        part_count += 1;
        part_bounds[part_count] = band;
        // Semi-global: all ones in the lanes inside their own band.
        let mut part_in_band = [zero; MAX_PARTS];
        if SEMI_GLOBAL {
            for part in 0..part_count {
                let mut lanes = [0i8; MAX_I8_LANES];
                for lane in 0..lane_count {
                    if part_bounds[part] >= geometry.band_offset[lane] {
                        lanes[lane] = -1;
                    }
                }
                part_in_band[part] = level.load_i8(&lanes);
            }
        }

        let mut best = dp_zero;
        for column in 0..geometry.columns {
            // Semi-global mode holds every cell of a lane outside its subject
            // or its own band at zero, the boundary of a lone target, so a
            // score does not depend on the other targets of the batch (round
            // 9; see `simd_endpoint_pair::banded_impl`). Local mode is
            // upstream's: a lane without a subject letter in this column
            // scores the hard-mask letter (`TargetIterator`) plus the query
            // bias, so those cells stay at zero while the bias is below the
            // hard-mask penalty (12 in BLOSUM62; composition corrections
            // stay below it).
            let mut subject = [SUPER_HARD_MASK; MAX_I8_LANES];
            let mut started = [0i8; MAX_I8_LANES];
            for (lane, target) in targets.iter().enumerate() {
                let pos = geometry.subject_start[lane] + column as i32;
                if pos >= 0 && pos < target.subject.len() as i32 {
                    subject[lane] = target.subject[pos as usize] & LETTER_MASK;
                    started[lane] = -1;
                }
            }
            let started = level.load_i8(&started);
            // Upstream's `SwipeProfile<int8_t>`: one table lookup per query
            // letter for all lanes (rows past the amino acids stay zero).
            // Seed-masked letters keep their score: the mask is cleared above.
            let subject = level.load_i8(&subject);
            let mut profile = [zero; 32];
            for (letter, slot) in profile[..AMINO_ACID_COUNT].iter_mut().enumerate() {
                *slot = level.lookup32_i8(table_row(matrix, letter), subject);
            }

            let (moving_i0, active_row_begin, active_row_end) =
                geometry.query_rows(column, query.len());
            let mut vertical = dp_zero;
            let mut col_best = dp_zero;
            for part in 0..part_count {
                let row_begin = part_bounds[part].max(active_row_begin);
                let row_end = part_bounds[part + 1].min(active_row_end);
                if row_begin >= row_end {
                    continue;
                }
                let band_mask = part_masks[part];
                let keep = level.and_i8(part_in_band[part], started);
                if SEMI_GLOBAL {
                    vertical = level.and_i8(vertical, keep);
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
                    let mut substitution =
                        level.adds_i8(profile[(letters[row] & LETTER_MASK) as usize], band_mask);
                    if HAS_CBS {
                        substitution = level.adds_i8(substitution, level.load_i8(&biases[row].0));
                    }
                    let diagonal = level.adds_i8(level.load_i8(&h[row].0), substitution);
                    let horizontal = level.adds_i8(level.load_i8(&e[row + 1].0), band_mask);
                    let mut score = level.max_i8(diagonal, horizontal);
                    score = level.max_i8(score, vertical);
                    if SEMI_GLOBAL {
                        score = level.and_i8(score, keep);
                    }
                    let open = level.subs_i8(score, go);
                    let mut next_horizontal = level.max_i8(level.subs_i8(horizontal, ge), open);
                    vertical = level.max_i8(level.subs_i8(vertical, ge), open);
                    if SEMI_GLOBAL {
                        next_horizontal = level.and_i8(next_horizontal, keep);
                        vertical = level.and_i8(vertical, keep);
                    }
                    level.store_i8(&mut h[row].0, score);
                    level.store_i8(&mut e[row].0, next_horizontal);
                    col_best = level.max_i8(col_best, score);
                }
            }
            best = level.max_i8(best, col_best);
        }

        // Upstream promotes a lane exactly when its retained maximum reaches
        // `SCHAR_MAX`; `best` is monotonic, so one test at the end suffices.
        let mut raw = [0i8; MAX_I8_LANES];
        level.store_i8(&mut raw, best);
        let saturated = level.negative_lanes_i8(level.eq_i8(best, level.splat_i8(i8::MAX)));
        let mut result = LaneScores::empty();
        for lane in 0..lane_count {
            result.scores[lane] = i32::from(raw[lane]) - i32::from(delta);
        }
        result.overflow_mask = saturated & lane_mask(lane_count);
        result
    }
}

/// The band mask of the rows from `begin`: 0 in the lanes whose own band
/// has begun there, `i8::MIN` in the others.
#[inline(always)]
fn entered<L: SimdLevel>(level: L, band_offset: &[usize], begin: usize) -> L::I8 {
    let mut lanes = [i8::MIN; MAX_I8_LANES];
    for (lane, &offset) in lanes.iter_mut().zip(band_offset) {
        if begin >= offset {
            *lane = 0;
        }
    }
    level.load_i8(&lanes)
}

impl SimdKernel for Banded8<'_> {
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
pub(super) fn score_batch_i8_at<L: SimdLevel>(
    level: L,
    query: &[Letter],
    targets: &[ScoreTarget<'_>],
    score_matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    scratch: &mut Scratch8,
) -> Option<LaneScores> {
    let kernel = Banded8::new(query, targets, score_matrix, cbs, semi_global, scratch, L::I8_LANES)?;
    Some(level.vectorize(kernel))
}

#[cfg(test)]
mod tests {
    use super::super::simd_score::tests::{random_batch, scalar_local, targets, Rng};
    use super::*;
    use crate::basic::value::SEED_MASK;

    /// Semi-global byte recurrence (`DELTA = 0`) with the kernel's
    /// saturation at the `i8` limits.
    fn scalar_semi_global(query: &[Letter], target: ScoreTarget<'_>, matrix: &ScoreMatrix) -> i32 {
        let clamp = |value: i32| value.clamp(i8::MIN.into(), i8::MAX.into());
        let open = matrix.gap_open() + matrix.gap_extend();
        let extend = matrix.gap_extend();
        let mut prev_h = vec![0; query.len() + 1];
        let mut prev_e = vec![0; query.len() + 1];
        let mut best = 0;
        for (j, &subject_letter) in target.subject.iter().enumerate() {
            let mut h = vec![0; query.len() + 1];
            let mut e = vec![0; query.len() + 1];
            let mut vertical = 0;
            for i in 1..=query.len() {
                let q = i - 1;
                if (q as i32) < target.d_begin + j as i32 || q as i32 >= target.d_end + j as i32 {
                    continue;
                }
                let substitution = matrix.score(query[q] & LETTER_MASK, subject_letter & LETTER_MASK);
                let score = clamp(prev_h[i - 1] + substitution).max(prev_e[i]).max(vertical);
                h[i] = score;
                e[i] = clamp(prev_e[i] - extend).max(clamp(score - open));
                vertical = clamp(vertical - extend).max(clamp(score - open));
                best = best.max(score);
            }
            prev_h = h;
            prev_e = e;
        }
        best
    }

    fn portable_reference(
        lanes: usize,
        query: &[Letter],
        targets: &[ScoreTarget<'_>],
        matrix: &ScoreMatrix,
        cbs: &[i8],
        semi_global: bool,
    ) -> Option<LaneScores> {
        let mut scratch = Scratch8::default();
        match lanes {
            16 => score_batch_i8_at(level::Portable::<16>, query, targets, matrix, cbs, semi_global, &mut scratch),
            32 => score_batch_i8_at(level::Portable::<32>, query, targets, matrix, cbs, semi_global, &mut scratch),
            other => panic!("no portable reference for {other} lanes"),
        }
    }

    fn check_level<L: SimdLevel>(level: L) {
        let matrices = [
            ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 0).unwrap(),
            ScoreMatrix::new("BLOSUM45", 14, 2, 0, 1, 0).unwrap(),
        ];
        let mut rng = Rng(0x5eed_cafe_0808);
        let mut scratch = Scratch8::default();
        let (mut exact, mut saturated, mut semi_exact) = (0, 0, 0);
        for case in 0..400 {
            let matrix = &matrices[case % 2];
            let (query, subjects, bands, cbs) =
                random_batch(&mut rng, L::I8_LANES, if case % 4 == 0 { 300 } else { 70 });
            let targets = targets(&subjects, &bands);
            for semi_global in [false, true] {
                let got =
                    score_batch_i8_at(level, &query, &targets, matrix, &cbs, semi_global, &mut scratch).unwrap();
                let context = format!("case {case} semi {semi_global} bands {bands:?}");
                assert_eq!(
                    Some(got),
                    portable_reference(L::I8_LANES, &query, &targets, matrix, &cbs, semi_global),
                    "{context}"
                );
                for (lane, &target) in targets.iter().enumerate() {
                    let overflow = got.overflow_mask & (1 << lane) != 0;
                    if semi_global {
                        let alone = score_batch_i8_at(
                            level,
                            &query,
                            &[target],
                            matrix,
                            &cbs,
                            true,
                            &mut Scratch8::default(),
                        )
                        .unwrap();
                        assert_eq!(
                            (got.scores[lane], overflow),
                            (alone.scores[0], alone.overflow_mask != 0),
                            "{context} lane {lane}"
                        );
                        assert_eq!(overflow, got.scores[lane] == i8::MAX as i32, "{context} lane {lane}");
                        if cbs.is_empty() {
                            assert_eq!(
                                got.scores[lane],
                                scalar_semi_global(&query, target, matrix),
                                "{context} lane {lane}"
                            );
                            semi_exact += 1;
                        }
                    } else {
                        // Exact below the byte range, promoted at or above it.
                        let expected = scalar_local(&query, target, matrix, &cbs);
                        assert_eq!(overflow, expected >= u8::MAX as i32, "{context} lane {lane}");
                        if overflow {
                            saturated += 1;
                        } else {
                            assert_eq!(got.scores[lane], expected, "{context} lane {lane}");
                            exact += 1;
                        }
                    }
                }
            }
        }
        assert!(exact > 2000 && saturated > 30 && semi_exact > 500, "{exact} {saturated} {semi_exact}");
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
    fn dispatch_matches_portable() {
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 0).unwrap();
        let mut rng = Rng(0xd15_9a7c);
        for _ in 0..50 {
            let (query, subjects, bands, cbs) = random_batch(&mut rng, lanes(), 120);
            let targets = targets(&subjects, &bands);
            for semi_global in [false, true] {
                assert_eq!(
                    score_batch_i8(&query, &targets, &matrix, &cbs, semi_global, &mut Scratch8::default()),
                    portable_reference(lanes(), &query, &targets, &matrix, &cbs, semi_global)
                );
            }
        }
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
        let got = score_batch_i8(&query, &targets, &matrix, &[], true, &mut Scratch8::default()).unwrap();
        assert_eq!((got.scores[0], got.overflow_mask), (69, 0));
        assert_eq!(scalar_semi_global(&query, targets[0], &matrix), 69);
    }

    /// Every subject letter (seed-marked or not) looks up its matrix score.
    #[test]
    fn profile_matches_the_matrix_for_every_letter() {
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 0).unwrap();
        for query_letter in 0..AMINO_ACID_COUNT as Letter {
            for subject_letter in 0..AMINO_ACID_COUNT as Letter {
                for mark in [0, SEED_MASK] {
                    let subject = [subject_letter | mark];
                    let targets = [ScoreTarget {
                        subject: &subject,
                        d_begin: 0,
                        d_end: 1,
                    }];
                    let got = score_batch_i8(&[query_letter], &targets, &matrix, &[], true, &mut Scratch8::default())
                        .unwrap();
                    let expected = matrix.score(query_letter, subject_letter).max(0);
                    assert_eq!(got.scores[0], expected, "{query_letter} {subject_letter} {mark}");
                }
            }
        }
    }

    #[test]
    fn rejects_inputs_outside_the_kernel_contract() {
        let query = [0, 1, 2];
        let target = ScoreTarget {
            subject: &query,
            d_begin: 0,
            d_end: 1,
        };
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 0).unwrap();
        let mut scratch = Scratch8::default();
        assert!(score_batch_i8(&query, &vec![target; lanes()], &matrix, &[], false, &mut scratch).is_some());
        assert!(score_batch_i8(&query, &[], &matrix, &[], false, &mut scratch).is_none());
        assert!(score_batch_i8(&query, &vec![target; lanes() + 1], &matrix, &[], false, &mut scratch).is_none());
        assert!(score_batch_i8(&query, &[target], &matrix, &[1], false, &mut scratch).is_none());
        // Penalties beyond the byte range.
        let wide = ScoreMatrix::new("BLOSUM62", 63, 1, 0, 1, 0);
        if let Ok(wide) = wide {
            assert!(score_batch_i8(&query, &[target], &wide, &[], false, &mut scratch).is_none());
        }
    }
}
