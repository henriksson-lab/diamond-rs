//! Anchored SWIPE scoring.
//!
//! This ports the score-only recurrence from `dp/swipe/anchored.h`: a scalar
//! recurrence per target, and one target per SIMD lane (written once for
//! every level, used with eight or more lanes). The C++ version consumes
//! subject sequence in blocks; this version keeps the same anchored band
//! semantics per target.

use crate::basic::value::{Letter, LETTER_MASK};
use crate::dp::score_profile::LongScoreProfile;
use crate::stats::cbs::TargetMatrix;
use crate::stats::score_matrix::ScoreMatrix;
use crate::util::simd::level::{self, SimdKernel, SimdLevel};
use std::sync::Arc;

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Stats {
    pub gross_cells: i64,
    pub net_cells: i64,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Target {
    pub seq: Vec<Letter>,
    pub d_begin: i32,
    pub d_end: i32,
    pub query_start: i32,
    pub query_length: i32,
    pub target_idx: i64,
    pub reverse: bool,
    pub score: i32,
    pub query_end: i32,
    pub target_end: i32,
    /// Target-specific composition-adjusted scores (`DpTarget::prof` in C++).
    pub matrix: Option<Arc<TargetMatrix>>,
    pub matrix_scale: i32,
}

impl Target {
    pub fn new(
        seq: Vec<Letter>,
        d_begin: i32,
        d_end: i32,
        query_start: i32,
        query_length: i32,
        target_idx: i64,
        reverse: bool,
    ) -> Self {
        Target {
            seq,
            d_begin,
            d_end,
            query_start,
            query_length,
            target_idx,
            reverse,
            score: 0,
            query_end: 0,
            target_end: 0,
            matrix: None,
            matrix_scale: 1,
        }
    }

    pub fn with_matrix(mut self, matrix: Arc<TargetMatrix>, matrix_scale: i32) -> Self {
        self.matrix = Some(matrix);
        self.matrix_scale = matrix_scale.max(1);
        self
    }

    pub fn blank(&self) -> bool {
        self.seq.is_empty()
    }

    pub fn reset(&mut self) {
        self.seq.clear();
    }

    pub fn band(&self) -> i32 {
        self.d_end - self.d_begin
    }

    pub fn cells(&self) -> (i64, i64) {
        let mut net = 0i64;
        let mut gross = 0i64;
        for j in 0..self.seq.len() as i32 {
            let i0 = (self.d_begin + j).max(0);
            let i1 = (self.d_end + j).min(self.query_length);
            net += (i1 - i0).max(0) as i64;
            gross += self.band() as i64;
        }
        (gross, net)
    }

    pub fn gross_cells(&self) -> i64 {
        self.band() as i64 * self.seq.len() as i64
    }
}

pub fn limits(targets: &[Target]) -> (i32, i32) {
    let mut band = 0;
    let mut target_len = 0;
    for target in targets {
        band = band.max(target.band());
        target_len = target_len.max(target.seq.len() as i32);
    }
    (band, target_len)
}

fn padded_subject_letter(target: &Target, column: usize) -> Letter {
    if column == 0 || column > target.seq.len() {
        return crate::basic::value::MASK_LETTER;
    }
    let position = if target.reverse {
        target.seq.len() - column
    } else {
        column - 1
    };
    target.seq[position] & LETTER_MASK
}
fn padded_substitution(
    query: &[Letter],
    target: &Target,
    subject: Letter,
    position: i32,
    matrix: &ScoreMatrix,
    profile: Option<&LongScoreProfile<i16>>,
    reverse_profile: Option<&LongScoreProfile<i16>>,
) -> i32 {
    if target.matrix.is_none() {
        if let Some(profile) = if target.reverse {
            reverse_profile
        } else {
            profile
        } {
            let offset = position as i64 + profile.padding as i64;
            return usize::try_from(offset)
                .ok()
                .and_then(|offset| profile.data[subject as usize].get(offset))
                .copied()
                .map_or(-1, i32::from);
        }
    }
    if position < 0 || position as usize >= query.len() {
        return -1;
    }
    let q = query[if target.reverse {
        query.len() - 1 - position as usize
    } else {
        position as usize
    }] & LETTER_MASK;
    target.matrix.as_ref().map_or_else(
        || matrix.score(q, subject),
        |matrix| matrix.scores[subject as usize * 32 + q as usize] as i32,
    )
}

pub fn smith_waterman(
    query: &[Letter],
    targets: &mut [Target],
    score_matrix: &ScoreMatrix,
) -> Stats {
    smith_waterman_profiled(query, targets, score_matrix, None, None)
}

pub(crate) fn smith_waterman_profiled(
    query: &[Letter],
    targets: &mut [Target],
    score_matrix: &ScoreMatrix,
    profile: Option<&LongScoreProfile<i16>>,
    profile_reverse: Option<&LongScoreProfile<i16>>,
) -> Stats {
    let mut stats = Stats::default();
    let neg_inf = i32::MIN / 4;

    for target in targets {
        let (gross, net) = target.cells();
        stats.gross_cells += gross;
        stats.net_cells += net;

        if target.blank() || target.band() <= 0 {
            continue;
        }

        let scale = target.matrix_scale.max(1);
        let gap_open = (score_matrix.gap_open() + score_matrix.gap_extend()) * scale;
        let gap_extend = score_matrix.gap_extend() * scale;

        // C++ TargetIterator prepends MASK_LETTER and scans complete
        // thirteen-column blocks, using score-profile padding outside the
        // true query. Those cells permit leading gaps at the anchor.
        let band = target.band() as usize;
        let mut h = vec![neg_inf; band];
        let mut gap = vec![neg_inf; band + 1];
        let origin = -target.d_begin;
        if origin >= 0 && (origin as usize) < band {
            h[origin as usize] = 0;
        }
        let mut best_score = -1;
        let mut best_i = 0i32;
        let mut best_j = 0i32;
        let columns = (target.seq.len() + 1).div_ceil(13) * 13;
        for j in 0..columns {
            let mut vertical = neg_inf;
            let mut next_h = vec![neg_inf; band];
            let mut next_gap = vec![neg_inf; band + 1];
            let letter = padded_subject_letter(target, j);
            for r in 0..band {
                let qrel = target.d_begin + j as i32 + r as i32 - 1;
                let substitution = padded_substitution(
                    query,
                    target,
                    letter,
                    target.query_start + qrel,
                    score_matrix,
                    profile,
                    profile_reverse,
                );
                let score = (h[r] + substitution).max(gap[r + 1]).max(vertical);
                let open = score - gap_open;
                next_h[r] = score;
                next_gap[r] = (gap[r + 1] - gap_extend).max(open);
                vertical = (vertical - gap_extend).max(open);
                if score > best_score {
                    best_score = score;
                    best_i = qrel + 1;
                    best_j = j as i32;
                }
            }
            h = next_h;
            gap = next_gap;
        }

        if best_score >= 0 {
            target.score = best_score + 1;
            target.query_end = best_i as i32;
            target.target_end = best_j as i32;
        }
    }

    stats
}

/// Score anchored extensions in SIMD lanes, one target per `i32` lane, using
/// the moving diagonal band from C++ `dp/swipe/anchored.h`. Levels with
/// fewer than eight `i32` lanes use the scalar recurrence.
///
/// `i32` lanes intentionally replace DIAMOND's `i16` lanes here.  This keeps
/// the same recurrence while avoiding a second overflow/recompute path.  Each
/// lane computes exactly [`smith_waterman_profiled`] for its target, so the
/// result does not depend on the lane count.
pub fn smith_waterman_simd(
    query: &[Letter],
    targets: &mut [Target],
    score_matrix: &ScoreMatrix,
) -> Stats {
    smith_waterman_simd_profiled(query, targets, score_matrix, None, None)
}

pub(crate) fn smith_waterman_simd_profiled(
    query: &[Letter],
    targets: &mut [Target],
    score_matrix: &ScoreMatrix,
    profile: Option<&LongScoreProfile<i16>>,
    profile_reverse: Option<&LongScoreProfile<i16>>,
) -> Stats {
    // With four `i32` lanes (NEON, SSE4.1, generic) the per-lane substitution
    // gather costs more than the vector recurrence saves (11% slower than the
    // scalar recurrence on NEON), so those levels keep the scalar recurrence.
    if level::best_i32_lanes() < 8 {
        return smith_waterman_profiled(query, targets, score_matrix, profile, profile_reverse);
    }
    let mut stats = Stats::default();
    for target in targets.iter() {
        let (gross, net) = target.cells();
        stats.gross_cells += gross;
        stats.net_cells += net;
    }
    level::dispatch(AnchoredLanes {
        query,
        targets,
        score_matrix,
        profile,
        profile_reverse,
    });
    stats
}

/// The lane kernel of [`smith_waterman_simd_profiled`].
struct AnchoredLanes<'a> {
    query: &'a [Letter],
    targets: &'a mut [Target],
    score_matrix: &'a ScoreMatrix,
    profile: Option<&'a LongScoreProfile<i16>>,
    profile_reverse: Option<&'a LongScoreProfile<i16>>,
}

impl SimdKernel for AnchoredLanes<'_> {
    type Output = ();

    #[inline(always)]
    fn run<L: SimdLevel>(self, level: L) {
        const LANES: usize = level::MAX_I32_LANES;
        // Low enough that subtracting ordinary protein gap penalties stays well
        // away from i32 underflow, but lower than every reachable score.
        const NEG: i32 = i32::MIN / 4;

        let neg = level.splat_i32(NEG);
        let mut prev_h = Vec::new();
        let mut curr_h = Vec::new();
        let mut prev_gap = Vec::new();
        let mut curr_gap = Vec::new();
        for chunk in self.targets.chunks_mut(L::I32_LANES) {
            let band = chunk
                .iter()
                .filter(|target| !target.blank())
                .map(Target::band)
                .max()
                .unwrap_or(0)
                .max(0) as usize;
            if band == 0 {
                continue;
            }
            let max_subject_len = chunk
                .iter()
                .map(|target| target.seq.len())
                .max()
                .unwrap_or(0);

            // Per-lane geometry and gap penalties. A blank target has no
            // columns, so its lane is never in the band.
            let mut columns = [0usize; LANES];
            let mut bands = [0usize; LANES];
            let mut gap_open = [0i32; LANES];
            let mut gap_extend = [0i32; LANES];
            for (lane, target) in chunk.iter().enumerate() {
                if target.blank() {
                    continue;
                }
                columns[lane] = (target.seq.len() + 1).div_ceil(13) * 13;
                bands[lane] = target.band().max(0) as usize;
                let scale = target.matrix_scale.max(1);
                gap_open[lane] =
                    (self.score_matrix.gap_open() + self.score_matrix.gap_extend()) * scale;
                gap_extend[lane] = self.score_matrix.gap_extend() * scale;
            }
            let go = level.load_i32(&gap_open);
            let ge = level.load_i32(&gap_extend);

            prev_h.clear();
            prev_h.resize(band, neg);
            curr_h.clear();
            curr_h.resize(band, neg);
            prev_gap.clear();
            prev_gap.resize(band + 1, neg);
            curr_gap.clear();
            curr_gap.resize(band + 1, neg);

            // C++ Matrix::init_channel_nw places the sole reachable origin at
            // -d_begin in the moving band and leaves all gap states unreachable.
            for (lane, target) in chunk.iter().enumerate() {
                if target.blank() || target.band() <= 0 {
                    continue;
                }
                let origin = -target.d_begin;
                if origin >= 0 && (origin as usize) < band {
                    let mut values = [NEG; LANES];
                    level.store_i32(&mut values, prev_h[origin as usize]);
                    values[lane] = 0;
                    prev_h[origin as usize] = level.load_i32(&values);
                }
            }

            let mut best = [-1i32; LANES];
            let mut best_i = [0i32; LANES];
            let mut best_j = [0i32; LANES];

            for j in 0..(max_subject_len + 1).div_ceil(13) * 13 {
                let mut letters = [0 as Letter; LANES];
                for (lane, target) in chunk.iter().enumerate() {
                    if j < columns[lane] {
                        letters[lane] = padded_subject_letter(target, j);
                    }
                }
                // Every row of `curr_h` and `curr_gap` below `band` is
                // written; row `band` of the gap states stays unreachable.
                let mut vertical = neg;
                for r in 0..band {
                    let mut subst = [0i32; LANES];
                    let mut valid = [0i32; LANES];
                    let mut q_positions = [0i32; LANES];
                    for (lane, target) in chunk.iter().enumerate() {
                        if j >= columns[lane] || r >= bands[lane] {
                            continue;
                        }
                        let qrel = target.d_begin + j as i32 + r as i32 - 1;
                        valid[lane] = -1;
                        q_positions[lane] = qrel;
                        subst[lane] = padded_substitution(
                            self.query,
                            target,
                            letters[lane],
                            target.query_start + qrel,
                            self.score_matrix,
                            self.profile,
                            self.profile_reverse,
                        );
                    }

                    let mask = level.load_i32(&valid);
                    let diag = level.add_i32(prev_h[r], level.load_i32(&subst));
                    // The horizontal gap state moves one row up when the
                    // diagonal band advances to the next subject column.
                    // Vertical is the running state within this column.
                    let horizontal = prev_gap[r + 1];
                    let score = level.max_i32(diag, level.max_i32(horizontal, vertical));
                    let score = level.select_i32(mask, score, neg);
                    curr_h[r] = score;
                    let open = level.sub_i32(score, go);
                    let next_horizontal = level.max_i32(level.sub_i32(horizontal, ge), open);
                    vertical = level.max_i32(level.sub_i32(vertical, ge), open);
                    curr_gap[r] = level.select_i32(mask, next_horizontal, neg);
                    vertical = level.select_i32(mask, vertical, neg);

                    let mut values = [NEG; LANES];
                    level.store_i32(&mut values, score);
                    for lane in 0..chunk.len() {
                        if valid[lane] != 0 && values[lane] > best[lane] {
                            best[lane] = values[lane];
                            best_i[lane] = q_positions[lane] + 1;
                            best_j[lane] = j as i32;
                        }
                    }
                }
                std::mem::swap(&mut prev_h, &mut curr_h);
                std::mem::swap(&mut prev_gap, &mut curr_gap);
            }

            for (lane, target) in chunk.iter_mut().enumerate() {
                if best[lane] >= 0 {
                    target.score = best[lane] + 1;
                    target.query_end = best_i[lane];
                    target.target_end = best_j[lane];
                }
            }
        }
    }
}

pub fn anchored_swipe_score(
    query: &[Letter],
    targets: &mut [Target],
    score_matrix: &ScoreMatrix,
) -> Stats {
    targets.sort_by_key(|target| target.band());
    smith_waterman_simd(query, targets, score_matrix)
}

/* The C++ wrapper lives in swipe/anchored_wrapper.cpp. */
pub use crate::dp::swipe::anchored_wrapper::{
    add_target, align_left, align_right, anchored_swipe, get_band, select_matrix, swipe_threads,
    AnchoredSwipeConfig, Profiles, TargetVector, WrapperConfig,
};

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dp::score_profile::make_profile16;

    #[test]
    fn target_cells_match_banded_geometry() {
        let target = Target::new(vec![0; 5], -1, 2, 0, 4, 7, false);
        assert_eq!(target.band(), 3);
        assert_eq!(target.gross_cells(), 15);
        assert_eq!(target.cells(), (15, 11));
    }

    #[test]
    fn anchored_swipe_score_matches_self_band() {
        let matrix = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query: Vec<Letter> = vec![0, 1, 2, 3, 4, 5];
        let mut targets = vec![Target::new(
            query.clone(),
            -1,
            2,
            0,
            query.len() as i32,
            0,
            false,
        )];
        let stats = anchored_swipe_score(&query, &mut targets, &matrix);
        assert!(stats.net_cells > 0);
        assert!(targets[0].score > 0);
        assert_eq!(targets[0].query_end, query.len() as i32);
        assert_eq!(targets[0].target_end, query.len() as i32);
    }

    /// Random batches (blank targets, empty and negative bands, reverse
    /// targets, with and without query profiles) through `level` against
    /// the scalar recurrence.
    fn check_level<L: SimdLevel>(level: L) {
        let matrix = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let mut state = 0x9e37_79b9u32;
        let mut next = move || {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            state >> 16
        };
        for count in 1..=19 {
            let query: Vec<Letter> = (0..73).map(|_| (next() % 20) as Letter).collect();
            let cbs: Vec<i8> = (0..query.len()).map(|_| (next() % 7) as i8 - 3).collect();
            let profile = make_profile16(&query, Some(&cbs), 0, &matrix);
            let profile_reverse = profile.reverse();
            let mut expected = Vec::new();
            for lane in 0..count {
                let len = if lane % 7 == 5 { 0 } else { 9 + lane * 3 % 31 };
                let seq = (0..len).map(|_| (next() % 25) as Letter).collect();
                let query_start = (lane * 2 % 13) as i32;
                let query_length = (query.len() as i32 - query_start).min(17 + lane as i32);
                let d_begin = -((lane * 3 % 7) as i32);
                let width = if lane % 11 == 4 { -1 } else { 2 + (lane * 5 % 15) as i32 };
                expected.push(Target::new(
                    seq,
                    d_begin,
                    d_begin + width,
                    query_start,
                    query_length,
                    lane as i64,
                    lane % 3 == 0,
                ));
            }
            for profiled in [false, true] {
                let (profile, profile_reverse) = if profiled {
                    (Some(&profile), Some(&profile_reverse))
                } else {
                    (None, None)
                };
                let mut expected = expected.clone();
                let mut actual = expected.clone();
                smith_waterman_profiled(&query, &mut expected, &matrix, profile, profile_reverse);
                level.vectorize(AnchoredLanes {
                    query: &query,
                    targets: &mut actual,
                    score_matrix: &matrix,
                    profile,
                    profile_reverse,
                });
                assert_eq!(actual, expected, "count={count} profiled={profiled}");
            }
        }
    }

    #[test]
    fn every_level_matches_scalar_across_batches_and_bands() {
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

        let matrix = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query: Vec<Letter> = (0..40).map(|i| (i * 7 % 20) as Letter).collect();
        let mut expected: Vec<Target> = (0..9)
            .map(|k| Target::new(query[k..].to_vec(), -2, 3 + k as i32, 0, 40, k as i64, false))
            .collect();
        let mut actual = expected.clone();
        let expected_stats = smith_waterman(&query, &mut expected, &matrix);
        let actual_stats = smith_waterman_simd(&query, &mut actual, &matrix);
        assert_eq!((actual_stats, actual), (expected_stats, expected));
    }

    #[test]
    fn anchored_kernels_use_forward_and_reverse_query_profiles() {
        let matrix = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query = vec![0, 0, 0];
        let profile = make_profile16(&query, Some(&[-2, -2, -2]), query.len() + 32, &matrix);
        let profile_reverse = profile.reverse();
        for reverse in [false, true] {
            let target = Target::new(vec![0, 0, 0], 0, 1, 0, 3, 0, reverse);
            let mut raw = vec![target.clone()];
            let mut scalar = vec![target.clone()];
            let mut simd = vec![target];
            smith_waterman(&query, &mut raw, &matrix);
            smith_waterman_profiled(
                &query,
                &mut scalar,
                &matrix,
                Some(&profile),
                Some(&profile_reverse),
            );
            smith_waterman_simd_profiled(
                &query,
                &mut simd,
                &matrix,
                Some(&profile),
                Some(&profile_reverse),
            );
            assert_ne!(scalar[0].score, raw[0].score);
            assert_eq!(simd, scalar);
        }
    }
}
