//! Score-only banded three-frame SWIPE: the target-parallel `i16`
//! specialization of DIAMOND's `banded_3frame_swipe.cpp`.
//!
//! One subject per `i16` lane (16 with AVX2, 8 with SSE4.1 or NEON, and 8 on
//! the scalar `Portable` level elsewhere, same arithmetic); the three
//! translated query frames are visited in interleaved order. The kernel is
//! written once over [`SimdLevel`]. Traceback stays on the scalar `i32` path,
//! as in the original implementation.

use crate::basic::value::{Letter, LETTER_MASK};
use crate::dp::swipe::DpTarget;
use crate::stats::score_matrix::ScoreMatrix;
use crate::util::simd::level::{self, SimdKernel, SimdLevel, MAX_I16_LANES};

/// Lanes of the widest level; per-lane arrays are sized by it.
const LANES: usize = MAX_I16_LANES;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct LaneScore {
    pub score: i32,
    pub query_end: i32,
    pub subject_end: i32,
    pub frame_end: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct BatchScores {
    pub lanes: [LaneScore; LANES],
    pub overflow_mask: u16,
    pub len: usize,
}

impl Default for BatchScores {
    fn default() -> Self {
        Self {
            lanes: [LaneScore::default(); LANES],
            overflow_mask: 0,
            len: 0,
        }
    }
}

/// Buffers reused across batches: the two DP columns and the query letters.
#[derive(Default)]
pub(crate) struct Scratch {
    columns: Vec<i16>,
    letters: Vec<[u8; 3]>,
}

/// Number of target lanes accepted by [`score_batch`] on this machine.
pub(crate) fn native_lane_count() -> usize {
    level::best_i16_lanes()
}

/// Score at most [`native_lane_count`] targets in parallel.
///
/// `None` means the batch is empty or too large, or the penalties are out of
/// the `i16` kernel's range; the caller then uses the scalar `i32` kernel. A
/// set bit in `overflow_mask` means that lane reached `i16::MAX` and must be
/// recomputed with the scalar `i32` kernel.
pub(crate) fn score_batch(
    query: [&[Letter]; 3],
    targets: &[DpTarget],
    score_matrix: &ScoreMatrix,
    scratch: &mut Scratch,
) -> Option<BatchScores> {
    let kernel = ThreeFrameLanes::new(query, targets, score_matrix, scratch, native_lane_count())?;
    Some(level::dispatch(kernel))
}

/// Values of the out-of-band cells (H = 0, E = `NEG`).
const NEG: i16 = -16_384;

/// Profile code of a query position past the end of its frame.
const NO_LETTER: u8 = 32;

/// Two columns of `len` values each from `buffer`, starting on a 32-byte
/// boundary when the allocation allows it (whole-vector loads at every
/// level). One allocation keeps the kernel's pointer and length registers
/// few (x86 has 16 general-purpose registers).
fn columns(buffer: &mut Vec<i16>, len: usize) -> (&mut [i16], &mut [i16]) {
    const PAD: usize = 32 / std::mem::size_of::<i16>();
    buffer.clear();
    buffer.resize(2 * len + PAD, 0);
    let start = buffer.as_ptr().align_offset(32).min(PAD);
    buffer[start..start + 2 * len].split_at_mut(len)
}

/// Set every row of `column` (cells of `6 * w` values: H of frames 0-2, then
/// E of frames 0-2) to the out-of-band values.
#[inline(always)]
fn reset_rows(column: &mut [i16], w: usize) {
    for row in column.chunks_exact_mut(6 * w) {
        let (h, e) = row.split_at_mut(3 * w);
        h.fill(0);
        e.fill(NEG);
    }
}

struct ThreeFrameLanes<'a> {
    query: [&'a [Letter]; 3],
    targets: &'a [DpTarget],
    matrix: &'a [i16; 32 * 32],
    gap_open: i16,
    gap_extend: i16,
    frame_shift: i16,
    scratch: &'a mut Scratch,
}

impl<'a> ThreeFrameLanes<'a> {
    fn new(
        query: [&'a [Letter]; 3],
        targets: &'a [DpTarget],
        score_matrix: &'a ScoreMatrix,
        scratch: &'a mut Scratch,
        lanes: usize,
    ) -> Option<Self> {
        if targets.is_empty() || targets.len() > lanes {
            return None;
        }
        let gap_open = score_matrix
            .gap_open()
            .checked_add(score_matrix.gap_extend())?;
        let gap_extend = score_matrix.gap_extend();
        let frame_shift = score_matrix.frame_shift();
        let in_range = |penalty: i32| (0..=16_000).contains(&penalty);
        if !in_range(gap_open) || !in_range(gap_extend) || !in_range(frame_shift) {
            return None;
        }
        Some(Self {
            query,
            targets,
            matrix: score_matrix.matrix16(),
            gap_open: gap_open as i16,
            gap_extend: gap_extend as i16,
            frame_shift: frame_shift as i16,
            scratch,
        })
    }
}

impl SimdKernel for ThreeFrameLanes<'_> {
    type Output = BatchScores;

    #[inline(always)]
    fn run<L: SimdLevel>(self, level: L) -> BatchScores {
        let w = L::I16_LANES;
        let Self { query, targets, matrix, gap_open, gap_extend, frame_shift, scratch } = self;
        debug_assert!(targets.len() <= w);
        let qlen = query[0].len() as isize;
        let layout = BatchBand::new(targets, qlen);
        // Row k of a column holds `6 * w` values: H of frames 0-2, then E of
        // frames 0-2, `w` lanes each.
        let row_len = 6 * w;
        let Scratch { columns: buffer, letters } = scratch;
        // Query row i (1-based) is `letters[i - 1]`: each frame's profile
        // code, `NO_LETTER` past the end of a shorter frame.
        letters.clear();
        letters.extend((0..query[0].len()).map(|i| {
            [0, 1, 2].map(|frame| query[frame].get(i).map_or(NO_LETTER, |&q| (q & LETTER_MASK) as u8))
        }));
        let letters = &letters[..];
        // The initial previous column is the virtual column -1: all out of
        // band.
        let (mut prev, mut curr) = columns(buffer, layout.rows * row_len);
        reset_rows(prev, w);
        reset_rows(curr, w);

        let zero = level.splat_i16(0);
        let neg = level.splat_i16(NEG);
        let go = level.splat_i16(gap_open);
        let ge = level.splat_i16(gap_extend);
        let fs = level.splat_i16(frame_shift);
        let max_i16 = level.splat_i16(i16::MAX);
        let mut best = zero;
        let mut overflow = zero;
        let mut result = BatchScores {
            len: targets.len(),
            ..Default::default()
        };
        let mut profile_scalar = [[0i16; LANES]; 32];
        let mut profile = [zero; 32];
        let mut column_active = [false; LANES];
        let mut active_mask = [0i16; LANES];

        for (t, reset) in layout.steps() {
            if reset {
                reset_rows(prev, w);
            }
            let (base, i_lo, i_hi) = layout.window(t, qlen);
            for k in layout.boundary_rows(base, i_lo, i_hi, qlen) {
                reset_rows(&mut curr[k * row_len..][..row_len], w);
            }
            if i_lo <= i_hi {
                column_profile(targets, t, &layout.offset, matrix, &mut profile_scalar, &mut column_active);
                for (vector, row) in profile.iter_mut().zip(&profile_scalar) {
                    *vector = level.load_i16(row);
                }
                for (mask, &active) in active_mask.iter_mut().zip(&column_active) {
                    *mask = if active { -1 } else { 0 };
                }
                let active = level.load_i16(&active_mask);
                let mut vgap = [neg; 3];
                let mut own_mask = [0i16; LANES];
                let mut own_change = layout.own_rows(targets.len(), i_lo - base, &mut own_mask);
                let mut row_valid = level.and_i16(active, level.load_i16(&own_mask));
                for i in i_lo..=i_hi {
                    // `i_lo >= base + 2` and `i_hi <= base + rows - 2`.
                    let k = (i - base) as usize;
                    if k as isize >= own_change {
                        own_change = layout.own_rows(targets.len(), k as isize, &mut own_mask);
                        row_valid = level.and_i16(active, level.load_i16(&own_mask));
                    }
                    let codes = letters[i as usize - 1];
                    // Rows k - 1, k, k + 1 of the previous column and row k
                    // of the current one.
                    let p = &prev[(k - 1) * row_len..][..3 * row_len];
                    let c = &mut curr[k * row_len..][..row_len];
                    for frame in 0..3 {
                        let code = codes[frame] as usize;
                        let (valid, subst) = if code < 32 { (row_valid, profile[code]) } else { (zero, zero) };
                        let diag = level.load_i16(&p[(6 + frame) * w..]);
                        // Frame f - 1 of row k (frame 2 of row k - 1 for
                        // frame 0, none at the first row).
                        let fwd = match frame {
                            0 if i < 2 => zero,
                            0 => level.load_i16(&p[2 * w..]),
                            _ => level.load_i16(&p[(5 + frame) * w..]),
                        };
                        // Frame f + 1 of row k (frame 0 of row k + 1 for
                        // frame 2).
                        let rev = level.load_i16(&p[if frame == 2 { 12 * w } else { (7 + frame) * w }..]);
                        let prev_e = level.load_i16(&p[(15 + frame) * w..]);
                        let mut current = level.adds_i16(diag, subst);
                        let shifted = level.subs_i16(subst, fs);
                        current = level.max_i16(current, level.adds_i16(fwd, shifted));
                        current = level.max_i16(current, level.adds_i16(rev, shifted));
                        current = level.max_i16(current, prev_e);
                        current = level.max_i16(current, vgap[frame]);
                        current = level.max_i16(current, zero);
                        current = level.and_i16(current, valid);
                        let opened = level.subs_i16(current, go);
                        let hgap = level.max_i16(level.subs_i16(prev_e, ge), opened);
                        let next_vgap = level.max_i16(level.subs_i16(vgap[frame], ge), opened);
                        level.store_i16(&mut c[frame * w..], current);
                        level.store_i16(&mut c[(3 + frame) * w..], level.select_i16(valid, hgap, neg));
                        vgap[frame] = level.select_i16(valid, next_vgap, neg);
                        let improves = level.gt_i16(current, best);
                        if level.any_negative_i16(improves) {
                            // A loop over the set bits, not over the lanes:
                            // unrolled per lane, the end points were kept in
                            // registers across the kernel loop, which then
                            // spilled its vectors (Rosetta SSE4.1 +20%).
                            let mut lanes = level.negative_lanes_i16(improves);
                            while lanes != 0 {
                                let lane = lanes.trailing_zeros() as usize;
                                lanes &= lanes - 1;
                                let score = &mut result.lanes[lane];
                                score.query_end = i as i32;
                                score.subject_end = (t - layout.offset[lane]) as i32 + 1;
                                score.frame_end = frame;
                            }
                            best = level.max_i16(best, current);
                        }
                        overflow = level.or_i16(overflow, level.eq_i16(current, max_i16));
                    }
                }
            }
            std::mem::swap(&mut prev, &mut curr);
        }

        let mut best_lanes = [0i16; LANES];
        let mut overflow_lanes = [0i16; LANES];
        level.store_i16(&mut best_lanes, best);
        level.store_i16(&mut overflow_lanes, overflow);
        for (lane, score) in result.lanes[..targets.len()].iter_mut().enumerate() {
            score.score = i32::from(best_lanes[lane]);
            if overflow_lanes[lane] != 0 {
                result.overflow_mask |= 1 << lane;
            }
        }
        result
    }
}

/// Per-lane diagonal offsets of one batch (upstream `banded_3frame_swipe`
/// layout: `d_begin[c] = d_end - band`, `TargetIterator::pos`).
///
/// The window spans the widest band of the batch. Lane `l` is valid at
/// 1-based query row `i` of its subject position `s` only inside its own band,
/// when `i - 1` lies in `[d_begin_l + s, d_end_l + s)`; its cells in the rows
/// above (the widest band minus its own) hold the out-of-band values H = 0,
/// E = NEG, so a lane scores as if it were alone in its batch (round 26
/// SWP-2; upstream widens every lane to the batch's band). Lane `l` enters
/// the batch at step `off_l = d_end_l - min_d`, so at step `t` it scores
/// subject position `s = t - off_l` and every lane's band covers the same
/// query rows `min_d - band + t .. min_d + t` (0-based). The column buffer
/// holds those `band` rows plus the boundary rows (row 0 is
/// `base(t) = min_d - band + t - 1`), so a step costs O(band) whatever the
/// spread of the lanes' diagonals. Each lane visits its own cells in the same
/// order as a per-target kernel (subject position, then row, then frame),
/// so scores and end points are those of the per-lane band.
///
/// A step at which no lane has a subject letter (or whose row window is
/// empty) leaves every row the next step reads at H = 0, E = NEG, the
/// state of the virtual column -1. Such steps are skipped and the previous
/// column is reset instead (`steps`).
struct BatchBand {
    min_d: isize,
    band: isize,
    /// Rows per column buffer.
    rows: usize,
    /// Step at which each lane's subject position 0 is scored.
    offset: [isize; 16],
    /// First column-buffer row `k` (`k = i - base`) inside each lane's own
    /// band: `2 + band - band_l`. Rows `k < own_row[l]` are masked for `l`.
    own_row: [isize; 16],
    /// Merged, sorted half-open step ranges at which some lane is live and
    /// the row window is not empty.
    steps: [(isize, isize); 16],
    n_steps: usize,
}

impl BatchBand {
    fn new(targets: &[DpTarget], qlen: isize) -> Self {
        let band = targets.iter().map(DpTarget::band).max().unwrap_or(0).max(0) as isize;
        let min_d = targets.iter().map(|t| t.d_end).min().unwrap_or(0) as isize;
        let rows = (band + 3) as usize;
        let mut out = Self {
            min_d,
            band,
            rows,
            offset: [0; 16],
            own_row: [0; 16],
            steps: [(0, 0); 16],
            n_steps: 0,
        };
        // The window of step t is not empty iff t >= 1 - min_d and
        // t <= qlen - 1 - min_d + band (and band >= 1, qlen >= 1).
        let t_lo = (1 - min_d).max(0);
        let t_end = qlen - min_d + band;
        let mut ranges = [(0isize, 0isize); 16];
        let mut n = 0;
        for (lane, target) in targets.iter().enumerate() {
            let off = target.d_end as isize - min_d;
            out.offset[lane] = off;
            out.own_row[lane] = 2 + band - target.band().max(0) as isize;
            let a = off.max(t_lo);
            let b = (off + target.seq.len() as isize).min(t_end);
            if band >= 1 && qlen >= 1 && a < b {
                ranges[n] = (a, b);
                n += 1;
            }
        }
        ranges[..n].sort_unstable();
        for &(a, b) in &ranges[..n] {
            if out.n_steps > 0 && a <= out.steps[out.n_steps - 1].1 {
                let last = &mut out.steps[out.n_steps - 1].1;
                *last = (*last).max(b);
            } else {
                out.steps[out.n_steps] = (a, b);
                out.n_steps += 1;
            }
        }
        out
    }

    /// Productive steps in increasing order, each with a flag that is set
    /// when the previous column must be reset (the step before it was
    /// skipped).
    #[inline]
    fn steps(&self) -> impl Iterator<Item = (isize, bool)> + '_ {
        self.steps[..self.n_steps]
            .iter()
            .enumerate()
            .flat_map(|(n, &(a, b))| (a..b).map(move |t| (t, n > 0 && t == a)))
    }

    /// `(base, first row, last row)` of step `t` (rows are 1-based query
    /// positions).
    #[inline]
    fn window(&self, t: isize, qlen: isize) -> (isize, isize, isize) {
        let base = self.min_d - self.band + t - 1;
        (base, (base + 2).max(1), (self.min_d + t).min(qlen))
    }

    /// Lanes whose own band contains buffer row `k` (all ones) in `mask`;
    /// returns the next row at which the mask changes (`isize::MAX` if none).
    #[inline]
    fn own_rows(&self, lanes: usize, k: isize, mask: &mut [i16; 16]) -> isize {
        let mut next = isize::MAX;
        for lane in 0..lanes {
            let from = self.own_row[lane];
            mask[lane] = if k >= from { -1 } else { 0 };
            if from > k {
                next = next.min(from);
            }
        }
        next
    }

    /// Rows outside the computed window that the next column may read:
    /// they must hold the out-of-band values (H = 0, E = NEG).
    #[inline]
    fn boundary_rows(&self, base: isize, i_lo: isize, i_hi: isize, qlen: isize) -> impl Iterator<Item = usize> {
        let rows = self.rows as isize;
        [i_lo - 2, i_lo - 1, i_hi + 1]
            .into_iter()
            .filter(move |&r| r >= 0 && r <= qlen && r - base >= 0 && r - base < rows)
            .map(move |r| (r - base) as usize)
    }
}

/// Per-step substitution profile: `profile[q][lane]` is the score of query
/// letter `q` against the lane's subject letter at step `t` (subject
/// position `t - offset[lane]`).
#[inline]
fn column_profile(
    targets: &[DpTarget],
    t: isize,
    offset: &[isize; 16],
    matrix: &[i16; 32 * 32],
    profile: &mut [[i16; 16]; 32],
    column_active: &mut [bool; 16],
) {
    for (lane, target) in targets.iter().enumerate() {
        let pos = t - offset[lane];
        if pos >= 0 && (pos as usize) < target.seq.len() {
            column_active[lane] = true;
            let s = (target.seq[pos as usize] & LETTER_MASK) as usize;
            for (q, row) in profile.iter_mut().enumerate() {
                row[lane] = matrix[q * 32 + s];
            }
        } else {
            column_active[lane] = false;
            // Inactive lanes are masked; keep the profile deterministic.
            for row in profile.iter_mut() {
                row[lane] = 0;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dp::banded_3frame::banded_3frame_swipe_range;
    use crate::dp::swipe::{Anchor, CarryOver};

    fn next(seed: &mut u64) -> u32 {
        *seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (*seed >> 32) as u32
    }

    fn check_against_scalar(
        query: [&[Letter]; 3],
        targets: &[DpTarget],
        scores: &BatchScores,
        matrix: &ScoreMatrix,
        context: &str,
    ) -> usize {
        assert_eq!(scores.overflow_mask, 0, "{context}");
        let shared_band = targets.iter().map(DpTarget::band).max().unwrap();
        let mut widened_differs = 0;
        // Each lane scores its own band, as if it were alone in the batch
        // (round 26 SWP-2), not the batch's widest band.
        for (lane, target) in targets.iter().enumerate() {
            let scalar = banded_3frame_swipe_range(
                query,
                &target.seq,
                target.d_begin,
                target.d_end,
                matrix,
            );
            assert_eq!(
                scores.lanes[lane],
                LaneScore {
                    score: scalar.sw.score,
                    query_end: scalar.sw.query_end,
                    subject_end: scalar.sw.subject_end,
                    frame_end: scalar.frame_end,
                },
                "{context}, lane {lane}, band {}..{}",
                target.d_begin,
                target.d_end,
            );
            let widened =
                banded_3frame_swipe_range(query, &target.seq, target.d_end - shared_band, target.d_end, matrix);
            widened_differs += (widened.sw.score != scalar.sw.score) as usize;
        }
        widened_differs
    }

    fn random_case(
        seed: &mut u64,
        max_qlen: u32,
        max_slen: u32,
        max_offset: u32,
        max_width: u32,
    ) -> ([Vec<Letter>; 3], Vec<DpTarget>) {
        let qlen = 3 + (next(seed) % max_qlen) as usize;
        let mut frames = [Vec::new(), Vec::new(), Vec::new()];
        for (frame, sequence) in frames.iter_mut().enumerate() {
            let len = qlen.saturating_sub((frame + (next(seed) as usize & 1)) / 2);
            sequence.extend((0..len).map(|_| (next(seed) % 20) as Letter));
        }
        let lane_count = 1 + (next(seed) % 16) as usize;
        let mut targets = Vec::with_capacity(lane_count);
        for lane in 0..lane_count {
            let len = 1 + (next(seed) % max_slen) as usize;
            let subject: Vec<Letter> = (0..len)
                .map(|_| {
                    let letter = (next(seed) % 20) as Letter;
                    if next(seed) & 7 == 0 {
                        letter | crate::basic::value::SEED_MASK
                    } else {
                        letter
                    }
                })
                .collect();
            let d_begin = (next(seed) % (2 * max_offset + 1)) as i32 - max_offset as i32;
            let width = 1 + (next(seed) % max_width) as i32;
            targets.push(DpTarget::new(
                subject,
                len as i32,
                d_begin,
                d_begin + width,
                lane as i64,
                qlen as i32,
                CarryOver::default(),
                Anchor::default(),
            ));
        }
        (frames, targets)
    }

    /// Run the kernel at `level` (as [`score_batch`] does at the best level).
    fn score_at<L: SimdLevel>(
        level: L,
        query: [&[Letter]; 3],
        targets: &[DpTarget],
        matrix: &ScoreMatrix,
        scratch: &mut Scratch,
    ) -> Option<BatchScores> {
        let kernel = ThreeFrameLanes::new(query, targets, matrix, scratch, L::I16_LANES)?;
        Some(level.vectorize(kernel))
    }

    /// Randomized batches against the per-lane scalar kernel, and a band of
    /// more than `i16::MAX` rows (the buffer holds band + 3 rows).
    fn check_level<L: SimdLevel>(level: L) {
        let matrix = ScoreMatrix::new("blosum62", 11, 1, 7, 1, 0).unwrap();
        let lanes = L::I16_LANES;
        let mut seed = 0x3f84_d5b5_b547_0917;
        // One scratch for every batch: buffers of earlier (wider or other
        // level) batches must not leak into later ones.
        let mut scratch = Scratch::default();
        let mut widened_differs = 0;
        // (max qlen, max subject len, max |d_begin|, max band width): short
        // queries where the band covers the query, and long queries where it
        // covers a small part of it with diverse per-lane diagonals. The last
        // shape spreads short subjects over a long query, so most batches
        // have steps at which no lane is live (skipped, previous column reset).
        let shapes = [
            (29, 27, 8, 15),
            (400, 120, 300, 24),
            (200, 60, 40, 90),
            (3000, 40, 2900, 20),
        ];
        for (shape, &(max_qlen, max_slen, max_offset, max_width)) in shapes.iter().enumerate() {
            for case in 0..100 {
                let (frames, mut targets) =
                    random_case(&mut seed, max_qlen, max_slen, max_offset, max_width);
                targets.truncate(lanes);
                let query = [&frames[0][..], &frames[1][..], &frames[2][..]];
                let scores = score_at(level, query, &targets, &matrix, &mut scratch).unwrap();
                let context = format!("{lanes} lanes, shape {shape}, case {case}");
                widened_differs += check_against_scalar(query, &targets, &scores, &matrix, &context);
            }
        }
        // The batch's widest band would often give a lane another score.
        assert!(widened_differs > 50, "{widened_differs}");

        let mut seed = 0x9e37_79b9_7f4a_7c15;
        let (frames, mut targets) = random_case(&mut seed, 60, 50, 10, 10);
        targets.truncate(4);
        assert!(targets.len() >= 2);
        let qlen = frames[0].len() as i32;
        targets[0] = DpTarget::new(
            targets[0].seq.to_vec(),
            targets[0].seq.len() as i32,
            -40_000,
            3,
            0,
            qlen,
            CarryOver::default(),
            Anchor::default(),
        );
        let query = [&frames[0][..], &frames[1][..], &frames[2][..]];
        let scores = score_at(level, query, &targets, &matrix, &mut scratch).unwrap();
        check_against_scalar(query, &targets, &scores, &matrix, "wide band");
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
    fn dispatch_matches_portable_and_saturates() {
        // Identical sequences long enough to pass i16::MAX: every lane
        // overflows and is flagged; the dispatched level agrees with the
        // portable level of the same width on scores and end points.
        let matrix = ScoreMatrix::new("blosum62", 11, 1, 7, 1, 0).unwrap();
        let frame: Vec<Letter> = (0..7000).map(|k| [18, 4, 12, 17][k % 4]).collect();
        let query = [&frame[..], &frame[..6999], &frame[..6999]];
        let lanes = native_lane_count();
        let targets: Vec<DpTarget> = (0..lanes)
            .map(|lane| {
                DpTarget::new(
                    frame[..6000 + lane].to_vec(),
                    (6000 + lane) as i32,
                    -3 - lane as i32,
                    4 + lane as i32,
                    lane as i64,
                    7000,
                    CarryOver::default(),
                    Anchor::default(),
                )
            })
            .collect();
        let mut scratch = Scratch::default();
        let scores = score_batch(query, &targets, &matrix, &mut scratch).unwrap();
        assert_eq!(scores.overflow_mask, (1u32 << lanes).wrapping_sub(1) as u16);
        let portable = match lanes {
            8 => score_at(level::Portable::<16>, query, &targets, &matrix, &mut scratch),
            16 => score_at(level::Portable::<32>, query, &targets, &matrix, &mut scratch),
            other => panic!("{other} lanes"),
        };
        assert_eq!(Some(scores), portable);
        assert!(scores.lanes[..lanes].iter().all(|lane| lane.score == i16::MAX as i32));
    }

    #[test]
    fn rejects_batches_wider_than_the_level() {
        let matrix = ScoreMatrix::new("blosum62", 11, 1, 7, 1, 0).unwrap();
        let query = [vec![0; 3], vec![1; 3], vec![2; 3]];
        let query = [&query[0][..], &query[1][..], &query[2][..]];
        let targets = (0..17)
            .map(|lane| {
                DpTarget::new(
                    vec![lane as Letter % 20; 2],
                    2,
                    -1,
                    2,
                    lane,
                    3,
                    CarryOver::default(),
                    Anchor::default(),
                )
            })
            .collect::<Vec<_>>();
        let mut scratch = Scratch::default();
        let lanes = native_lane_count();
        assert!(score_batch(query, &targets[..lanes + 1], &matrix, &mut scratch).is_none());
        assert!(score_batch(query, &targets[..0], &matrix, &mut scratch).is_none());
        assert!(score_batch(query, &targets[..lanes], &matrix, &mut scratch).is_some());
        assert!(score_at(level::Portable::<16>, query, &targets[..9], &matrix, &mut scratch).is_none());
        assert!(score_at(level::Portable::<32>, query, &targets, &matrix, &mut scratch).is_none());
        assert!(score_at(level::Portable::<32>, query, &targets[..16], &matrix, &mut scratch).is_some());
    }
}
