//! The `i32` SWIPE tier for traceback and adjusted-matrix scores, written
//! once over [`SimdLevel`].
//!
//! Up to eight banded (or full-band) targets of any score range: each lane
//! has its own substitution table (the query matrix plus query bias, or a
//! composition-adjusted target matrix without bias) and gap scale, so cells
//! gather their substitution scores lane by lane. A batch runs in groups of
//! the level's `I32_LANES` lanes; lanes are independent, so every lane gets
//! the scalar recurrence's score, end cell and traceback whatever the group
//! width. Without a vector level (`DIAMOND_SIMD=generic`) the caller keeps
//! its scalar path.

use super::simd_trace::TraceTarget;
use super::simd_trace_narrow::{clear_rows, trace_rows};
use crate::basic::packed_transcript::EditOperation;
use crate::basic::value::{Letter, LETTER_MASK};
use crate::dp::smith_waterman::SwResult;
use crate::stats::score_matrix::ScoreMatrix;
use crate::util::simd::level::{self, SimdKernel, SimdLevel, MAX_I32_LANES};

/// The most targets of one batch.
const MAX_TARGETS: usize = 8;

const NEG: i32 = i32::MIN / 4;
const ACTIVE: u8 = 1;
const GAP_V: u8 = 2;
const GAP_H: u8 = 4;
const OPEN_V: u8 = 8;
const OPEN_H: u8 = 16;

fn valid(query: &[Letter], targets: &[TraceTarget<'_>], cbs: &[i8]) -> bool {
    !targets.is_empty()
        && targets.len() <= MAX_TARGETS
        && (cbs.is_empty() || cbs.len() >= query.len())
        && targets
            .iter()
            .all(|t| t.d_end > t.d_begin && (0..=i32::MAX / 8).contains(&t.matrix_scale))
}

/// Trace up to eight banded (or full-band) targets; `None` for invalid
/// input or without a vector level.
pub(super) fn trace_batch(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
) -> Option<Vec<SwResult>> {
    (valid(query, targets, cbs) && level::has_vector_level())
        .then(|| level::dispatch(Kernel::<true> { query, targets, matrix, cbs }))
}

/// Scores of up to eight lanes with per-target adjusted matrices and gap
/// scales (the scores of [`trace_batch`], without the traceback).
pub(super) fn score_adjusted_batch(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
) -> Option<Vec<i32>> {
    (valid(query, targets, cbs) && level::has_vector_level()).then(|| {
        level::dispatch(Kernel::<false> { query, targets, matrix, cbs })
            .into_iter()
            .map(|result| result.score)
            .collect()
    })
}

/// One batch; `TRACE` selects traceback, else only the scores are set.
#[derive(Clone, Copy)]
struct Kernel<'a, 'q, const TRACE: bool> {
    query: &'q [Letter],
    targets: &'q [TraceTarget<'a>],
    matrix: &'q ScoreMatrix,
    cbs: &'q [i8],
}

impl<const TRACE: bool> SimdKernel for Kernel<'_, '_, TRACE> {
    type Output = Vec<SwResult>;

    #[inline(always)]
    fn run<L: SimdLevel>(self, l: L) -> Vec<SwResult> {
        let mut out = Vec::with_capacity(self.targets.len());
        for group in self.targets.chunks(L::I32_LANES) {
            group_impl::<L, TRACE>(l, self.query, group, self.matrix, self.cbs, &mut out);
        }
        out
    }
}

/// Run one group of at most `I32_LANES` targets and append its results.
#[inline(always)]
fn group_impl<L: SimdLevel, const TRACE: bool>(
    l: L,
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    out: &mut Vec<SwResult>,
) {
    let n = targets.len();
    let band = targets.iter().map(|t| (t.d_end - t.d_begin) as usize).max().unwrap();
    let max_len = targets.iter().map(|t| t.subject.len()).max().unwrap_or(0);
    let zero = l.splat_i32(0);
    let neg = l.splat_i32(NEG);
    let mut ph = vec![zero; band];
    let mut ch = vec![zero; band];
    let mut pe = vec![neg; band + 1];
    let mut ce = vec![neg; band + 1];
    let rows: [usize; MAX_I32_LANES] =
        std::array::from_fn(|lane| targets.get(lane).map_or(0, |t| trace_rows(t, query.len())));
    let mut trace: Vec<Vec<u8>> = if TRACE {
        targets.iter().zip(rows).map(|(t, rows)| vec![0; (t.subject.len() + 1) * rows]).collect()
    } else {
        Vec::new()
    };
    let mut go = [0i32; MAX_I32_LANES];
    let mut ge = [0i32; MAX_I32_LANES];
    for (lane, t) in targets.iter().enumerate() {
        let scale = t.matrix_scale.max(1);
        go[lane] = (matrix.gap_open() + matrix.gap_extend()) * scale;
        ge[lane] = matrix.gap_extend() * scale;
    }
    let (go_v, ge_v) = (l.load_i32(&go), l.load_i32(&ge));
    let mut best_v = zero;
    let mut best = [0i32; MAX_I32_LANES];
    let mut best_i = [0usize; MAX_I32_LANES];
    let mut best_j = [0usize; MAX_I32_LANES];
    for j0 in 0..max_len {
        // Union over live lanes of the rows whose query position is inside
        // the query; other rows are masked for every lane (FULL_MATRIX bands
        // of qlen + tlen diagonals then cost O(qlen) per column).
        let mut r_lo = band;
        let mut r_hi = 0;
        for t in targets.iter().filter(|t| j0 < t.subject.len()) {
            let width = i64::from(t.d_end - t.d_begin);
            let base = i64::from(t.d_begin) + j0 as i64;
            let lo = (-base).clamp(0, width);
            let hi = (query.len() as i64 - base).clamp(lo, width);
            if lo < hi {
                r_lo = r_lo.min(lo as usize);
                r_hi = r_hi.max(hi as usize);
            }
        }
        r_lo = r_lo.min(r_hi);
        clear_rows(&mut ch, &mut ce, r_lo, r_hi, zero, neg);
        let mut vertical = neg;
        for r in r_lo..r_hi {
            let mut mask = [0i32; MAX_I32_LANES];
            let mut subst = [0i32; MAX_I32_LANES];
            let mut qposes = [0usize; MAX_I32_LANES];
            let mut indices = [0usize; MAX_I32_LANES];
            for (lane, t) in targets.iter().enumerate() {
                let width = (t.d_end - t.d_begin) as usize;
                let q = t.d_begin + j0 as i32 + r as i32;
                if j0 >= t.subject.len() || r >= width || q < 0 || q >= query.len() as i32 {
                    continue;
                }
                mask[lane] = -1;
                let q = q as usize;
                qposes[lane] = q;
                if TRACE {
                    let lower = (t.d_begin + j0 as i32).max(0) as usize;
                    indices[lane] = (j0 + 1) * rows[lane] + q - lower;
                }
                let (ql, sl) = (query[q] & LETTER_MASK, t.subject[j0] & LETTER_MASK);
                subst[lane] = match t.matrix {
                    Some(m) => i32::from(m.scores[sl as usize * 32 + ql as usize]),
                    None => matrix.score(ql, sl) + cbs.get(q).map_or(0, |&c| i32::from(c)),
                };
            }
            let maskv = l.load_i32(&mask);
            let diag = l.add_i32(ph[r], l.load_i32(&subst));
            let horizontal = pe[r + 1];
            let score = l.max_i32(l.max_i32(diag, horizontal), vertical);
            let score = l.select_i32(maskv, l.max_i32(score, zero), zero);
            let open = l.sub_i32(score, go_v);
            let next_h = l.max_i32(l.sub_i32(horizontal, ge_v), open);
            let next_v = l.max_i32(l.sub_i32(vertical, ge_v), open);
            ch[r] = score;
            ce[r] = l.select_i32(maskv, next_h, neg);
            if TRACE {
                let mut scores = [0i32; MAX_I32_LANES];
                let mut flags = [[0i32; MAX_I32_LANES]; 5];
                l.store_i32(&mut scores, score);
                l.store_i32(&mut flags[0], l.gt_i32(score, zero));
                l.store_i32(&mut flags[1], l.eq_i32(score, vertical));
                l.store_i32(&mut flags[2], l.eq_i32(score, horizontal));
                l.store_i32(&mut flags[3], l.eq_i32(next_v, open));
                l.store_i32(&mut flags[4], l.eq_i32(next_h, open));
                for lane in (0..n).filter(|&lane| mask[lane] != 0) {
                    trace[lane][indices[lane]] = [ACTIVE, GAP_V, GAP_H, OPEN_V, OPEN_H]
                        .iter()
                        .zip(&flags)
                        .fold(0, |acc, (&bit, f)| acc | if f[lane] != 0 { bit } else { 0 });
                    let j = j0 + 1;
                    let s = scores[lane];
                    if s > best[lane] || (s == best[lane] && j == best_j[lane]) {
                        best[lane] = s;
                        best_i[lane] = qposes[lane] + 1;
                        best_j[lane] = j;
                    }
                }
            } else {
                best_v = l.max_i32(best_v, score);
            }
            vertical = l.select_i32(maskv, next_v, neg);
        }
        std::mem::swap(&mut ph, &mut ch);
        std::mem::swap(&mut pe, &mut ce);
    }
    if !TRACE {
        l.store_i32(&mut best, best_v);
        out.extend(best[..n].iter().map(|&score| SwResult { score, ..Default::default() }));
        return;
    }
    for (lane, t) in targets.iter().enumerate() {
        out.push(if best[lane] == 0 {
            SwResult::default()
        } else {
            walk(query, t, &trace[lane], rows[lane], best[lane], best_i[lane], best_j[lane])
        });
    }
}

/// The traceback of one lane from its best cell `(i, j)`.
fn walk(
    query: &[Letter],
    t: &TraceTarget<'_>,
    trace: &[u8],
    rows: usize,
    score: i32,
    mut i: usize,
    mut j: usize,
) -> SwResult {
    let at = |i: usize, j: usize| {
        if j == 0 || j > t.subject.len() || i == 0 {
            return 0;
        }
        let lower = (t.d_begin + j as i32 - 1).max(0) as usize + 1;
        if i < lower || i - lower >= rows {
            0
        } else {
            trace[j * rows + i - lower]
        }
    };
    let mut out = SwResult {
        score,
        query_end: i as i32,
        subject_end: j as i32,
        ..Default::default()
    };
    let mut ops = Vec::new();
    while i > 0 && j > 0 && at(i, j) & ACTIVE != 0 {
        let flags = at(i, j);
        if flags & (GAP_V | GAP_H) != 0 {
            let vertical = flags & GAP_V != 0;
            let mut n = 0;
            loop {
                n += 1;
                if vertical {
                    i -= 1;
                } else {
                    j -= 1;
                }
                let open = if vertical { OPEN_V } else { OPEN_H };
                if (if vertical { i } else { j }) == 0 || at(i, j) & open != 0 {
                    break;
                }
            }
            let op = if vertical { EditOperation::Insertion } else { EditOperation::Deletion };
            ops.push((op, n));
            out.gap_openings += 1;
            out.gaps += n;
            out.length += n;
        } else {
            if query[i - 1] & LETTER_MASK == t.subject[j - 1] & LETTER_MASK {
                ops.push((EditOperation::Match, 1));
                out.identities += 1;
            } else {
                ops.push((EditOperation::Substitution, 1));
                out.mismatches += 1;
            }
            out.length += 1;
            i -= 1;
            j -= 1;
        }
    }
    out.query_begin = i as i32;
    out.subject_begin = j as i32;
    ops.reverse();
    out.operations = ops;
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dp::swipe::{banded_sw_cbs_range, TracebackScratch};
    use crate::stats::cbs::TargetMatrix;
    use crate::util::simd::level::testing::test_levels;

    /// Every level (`Portable<16>`, `Portable<32>` and the detected ones)
    /// gives each lane exactly the scalar recurrence (score, end and start
    /// cells, transcript, statistics) for banded and full-band batches of
    /// one to eight targets, with query bias, adjusted matrices, gap scales
    /// and scores past the 16-bit range; the score-only kernel gives the
    /// same scores.
    #[test]
    fn every_level_matches_scalar() {
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap();
        let mut state = 0x51ee_1285_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as u32
        };
        let adjusted: Vec<TargetMatrix> = (0..3)
            .map(|k| {
                let mut scores = vec![-3i8; 1024];
                for x in 0..32 {
                    scores[x * 32 + x] = if k == 0 { 127 } else { 4 + k as i8 * 3 };
                }
                TargetMatrix { scores, score_min: -3, score_max: 127 }
            })
            .collect();
        let levels = test_levels();
        for case in 0..96 {
            let full = case % 2 == 1;
            let long = case % 8 == 7;
            let qlen = if long { 700 + next() as usize % 300 } else { 4 + next() as usize % 53 };
            let query: Vec<Letter> = (0..qlen).map(|_| (next() % 20) as Letter).collect();
            let cbs: Vec<i8> = if case % 3 == 0 {
                Vec::new()
            } else {
                (0..qlen).map(|_| (next() % 5) as i8 - 2).collect()
            };
            let count = 1 + next() as usize % MAX_TARGETS;
            let subjects: Vec<Vec<Letter>> = (0..count)
                .map(|lane| {
                    if long && lane % 2 == 0 {
                        query.clone()
                    } else {
                        let n = 3 + next() as usize % 57;
                        (0..n).map(|_| (next() % 20) as Letter).collect()
                    }
                })
                .collect();
            let targets: Vec<TraceTarget<'_>> = subjects
                .iter()
                .enumerate()
                .map(|(lane, s)| {
                    if long && lane == 0 {
                        // A self hit with the +127 diagonal: past the 16-bit range.
                        return TraceTarget {
                            subject: s,
                            d_begin: -(s.len() as i32 - 1),
                            d_end: qlen as i32,
                            matrix: Some(&adjusted[0]),
                            matrix_scale: 1,
                        };
                    }
                    let (d_begin, d_end) = if full {
                        (-(s.len() as i32 - 1), qlen as i32)
                    } else {
                        let b = (next() % 19) as i32 - 9;
                        (b, b + 1 + (next() % 25) as i32)
                    };
                    let pick = next() % 5;
                    TraceTarget {
                        subject: s,
                        d_begin,
                        d_end,
                        matrix: adjusted.get(pick as usize),
                        matrix_scale: 1 + (next() % 3) as i32,
                    }
                })
                .collect();
            let expected: Vec<SwResult> = targets
                .iter()
                .map(|t| {
                    banded_sw_cbs_range(
                        &query,
                        t.subject,
                        t.d_begin,
                        t.d_end,
                        &matrix,
                        &cbs,
                        t.matrix,
                        t.matrix_scale,
                        &mut TracebackScratch::default(),
                    )
                })
                .collect();
            if long {
                assert!(expected.iter().any(|r| r.score > 65_535), "case {case}");
            }
            for &level in &levels {
                let traced =
                    level.run(Kernel::<true> { query: &query, targets: &targets, matrix: &matrix, cbs: &cbs });
                let scored =
                    level.run(Kernel::<false> { query: &query, targets: &targets, matrix: &matrix, cbs: &cbs });
                for (lane, want) in expected.iter().enumerate() {
                    let got = &traced[lane];
                    let context = format!("case {case} lane {lane} {level:?}");
                    assert_eq!(scored[lane].score, want.score, "{context}");
                    assert_eq!(got.score, want.score, "{context}");
                    assert_eq!(
                        (got.query_begin, got.query_end, got.subject_begin, got.subject_end),
                        (want.query_begin, want.query_end, want.subject_begin, want.subject_end),
                        "{context}"
                    );
                    assert_eq!(got.operations, want.operations, "{context}");
                    assert_eq!(
                        (got.identities, got.mismatches, got.gap_openings, got.gaps, got.length),
                        (want.identities, want.mismatches, want.gap_openings, want.gaps, want.length),
                        "{context}"
                    );
                }
            }
        }
    }

    #[test]
    fn dispatched_batches_and_invalid_input() {
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap();
        let query: Vec<Letter> = (0..8).collect();
        let subject = query.clone();
        let mut scores = vec![-3i8; 1024];
        for x in 0..32 {
            scores[x * 32 + x] = 7;
        }
        let adjusted = TargetMatrix { scores, score_min: -3, score_max: 7 };
        let target = TraceTarget { subject: &subject, d_begin: 0, d_end: 1, matrix: Some(&adjusted), matrix_scale: 2 };
        // Adjusted lanes ignore the query bias.
        let cbs = vec![50; query.len()];
        let expected = banded_sw_cbs_range(
            &query,
            &subject,
            0,
            1,
            &matrix,
            &cbs,
            Some(&adjusted),
            2,
            &mut TracebackScratch::default(),
        );
        assert_eq!(expected.score, 56);
        let traced = trace_batch(&query, &[target], &matrix, &cbs);
        let scored = score_adjusted_batch(&query, &[target], &matrix, &cbs);
        if level::has_vector_level() {
            assert_eq!(traced.unwrap()[0].operations, expected.operations);
            assert_eq!(scored, Some(vec![56]));
        } else {
            assert!(traced.is_none() && scored.is_none());
        }
        let empty = TraceTarget { d_end: 0, ..target };
        assert!(trace_batch(&query, &[empty], &matrix, &cbs).is_none());
        assert!(trace_batch(&query, &[target; MAX_TARGETS + 1], &matrix, &cbs).is_none());
        assert!(score_adjusted_batch(&query, &[target], &matrix, &cbs[..4]).is_none());
        assert!(trace_batch(&query, &[], &matrix, &cbs).is_none());
    }
}
