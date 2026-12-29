//! AVX2 score-only banded three-frame SWIPE.
//!
//! This is the target-parallel `i16` specialization of DIAMOND's
//! `banded_3frame_swipe.cpp`: up to sixteen subjects occupy the AVX2 lanes,
//! while the three translated query frames are visited in interleaved order.
//! Traceback intentionally remains on the scalar `i32` path, as it does in
//! the original implementation.

use crate::basic::value::Letter;
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
use crate::basic::value::LETTER_MASK;
use crate::dp::swipe::DpTarget;
use crate::stats::score_matrix::ScoreMatrix;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct LaneScore {
    pub score: i32,
    pub query_end: i32,
    pub subject_end: i32,
    pub frame_end: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BatchScores {
    pub lanes: [LaneScore; 16],
    pub overflow_mask: u16,
    pub len: usize,
}

impl Default for BatchScores {
    fn default() -> Self {
        Self {
            lanes: [LaneScore::default(); 16],
            overflow_mask: 0,
            len: 0,
        }
    }
}

#[derive(Default)]
pub struct Scratch {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    prev_h256: Vec<Vector256>,
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    curr_h256: Vec<Vector256>,
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    prev_e256: Vec<Vector256>,
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    curr_e256: Vec<Vector256>,
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    prev_h128: Vec<Vector128>,
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    curr_h128: Vec<Vector128>,
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    prev_e128: Vec<Vector128>,
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    curr_e128: Vec<Vector128>,
    #[cfg(target_arch = "aarch64")]
    prev_h_neon: Vec<NeonVector>,
    #[cfg(target_arch = "aarch64")]
    curr_h_neon: Vec<NeonVector>,
    #[cfg(target_arch = "aarch64")]
    prev_e_neon: Vec<NeonVector>,
    #[cfg(target_arch = "aarch64")]
    curr_e_neon: Vec<NeonVector>,
}

#[cfg(target_arch = "x86")]
use std::arch::x86 as arch;
#[cfg(target_arch = "x86_64")]
use std::arch::x86_64 as arch;
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
type Vector256 = arch::__m256i;
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
type Vector128 = arch::__m128i;
#[cfg(target_arch = "aarch64")]
use std::arch::aarch64 as neon;
#[cfg(target_arch = "aarch64")]
type NeonVector = neon::int16x8_t;

/// Score at most sixteen targets in parallel.
///
/// `None` selects the architecture-neutral scalar fallback. A set bit in
/// `overflow_mask` means that lane reached `i16::MAX` and must be recomputed
/// with the scalar `i32` kernel.
pub fn score_batch_avx2(
    query: [&[Letter]; 3],
    targets: &[DpTarget],
    score_matrix: &ScoreMatrix,
    scratch: &mut Scratch,
) -> Option<BatchScores> {
    if targets.is_empty() || targets.len() > 16 {
        return None;
    }
    let gap_open = score_matrix
        .gap_open()
        .checked_add(score_matrix.gap_extend())?;
    let gap_extend = score_matrix.gap_extend();
    let frame_shift = score_matrix.frame_shift();
    if !(0..=16_000).contains(&gap_open)
        || !(0..=16_000).contains(&gap_extend)
        || !(0..=16_000).contains(&frame_shift)
    {
        return None;
    }

    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if !crate::util::simd::avx2() {
            return None;
        }
        // SAFETY: runtime AVX2 detection above guards the implementation.
        return Some(unsafe {
            score_batch_avx2_impl(
                query,
                targets,
                score_matrix.matrix16(),
                gap_open as i16,
                gap_extend as i16,
                frame_shift as i16,
                scratch,
            )
        });
    }

    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
    {
        let _ = (query, targets, score_matrix, scratch);
        None
    }
}

/// Best native implementation for the current CPU.
pub fn score_batch_simd(
    query: [&[Letter]; 3],
    targets: &[DpTarget],
    score_matrix: &ScoreMatrix,
    scratch: &mut Scratch,
) -> Option<BatchScores> {
    if let Some(scores) = score_batch_avx2(query, targets, score_matrix, scratch) {
        return Some(scores);
    }
    if let Some(scores) = score_batch_sse2(query, targets, score_matrix, scratch) {
        return Some(scores);
    }
    score_batch_neon(query, targets, score_matrix, scratch)
}

/// Number of target lanes accepted by [`score_batch_simd`] on this machine.
pub fn native_lane_count() -> usize {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if crate::util::simd::avx2() {
            return 16;
        }
        if crate::util::simd::sse2() {
            return 8;
        }
        return 1;
    }
    #[cfg(target_arch = "aarch64")]
    {
        if crate::util::simd::neon() {
            8
        } else {
            1
        }
    }
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
    {
        1
    }
}

pub fn score_batch_sse2(
    query: [&[Letter]; 3],
    targets: &[DpTarget],
    score_matrix: &ScoreMatrix,
    scratch: &mut Scratch,
) -> Option<BatchScores> {
    if targets.is_empty() || targets.len() > 8 {
        return None;
    }
    let gap_open = score_matrix
        .gap_open()
        .checked_add(score_matrix.gap_extend())?;
    let gap_extend = score_matrix.gap_extend();
    let frame_shift = score_matrix.frame_shift();
    if !(0..=16_000).contains(&gap_open)
        || !(0..=16_000).contains(&gap_extend)
        || !(0..=16_000).contains(&frame_shift)
    {
        return None;
    }
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if !crate::util::simd::sse2() {
            return None;
        }
        // SAFETY: runtime SSE2 detection above guards the implementation.
        return Some(unsafe {
            score_batch_sse2_impl(
                query,
                targets,
                score_matrix.matrix16(),
                gap_open as i16,
                gap_extend as i16,
                frame_shift as i16,
                scratch,
            )
        });
    }
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
    {
        let _ = (query, targets, score_matrix, scratch);
        None
    }
}

/// Eight-lane AArch64 NEON implementation corresponding to the upstream
/// `ScoreVector<int16_t, SHRT_MIN>` specialization.
pub fn score_batch_neon(
    query: [&[Letter]; 3],
    targets: &[DpTarget],
    score_matrix: &ScoreMatrix,
    scratch: &mut Scratch,
) -> Option<BatchScores> {
    if targets.is_empty() || targets.len() > 8 {
        return None;
    }
    let gap_open = score_matrix
        .gap_open()
        .checked_add(score_matrix.gap_extend())?;
    let gap_extend = score_matrix.gap_extend();
    let frame_shift = score_matrix.frame_shift();
    if !(0..=16_000).contains(&gap_open)
        || !(0..=16_000).contains(&gap_extend)
        || !(0..=16_000).contains(&frame_shift)
    {
        return None;
    }
    #[cfg(target_arch = "aarch64")]
    {
        if !crate::util::simd::neon() {
            return None;
        }
        // SAFETY: NEON was detected.
        return Some(unsafe {
            score_batch_neon_impl(
                query,
                targets,
                score_matrix.matrix16(),
                gap_open as i16,
                gap_extend as i16,
                frame_shift as i16,
                scratch,
            )
        });
    }
    #[cfg(not(target_arch = "aarch64"))]
    {
        let _ = (query, targets, score_matrix, scratch);
        None
    }
}

#[cfg(target_arch = "aarch64")]
#[inline]
unsafe fn blend_neon(a: NeonVector, b: NeonVector, mask: neon::uint16x8_t) -> NeonVector {
    neon::vbslq_s16(mask, b, a)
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
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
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

#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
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
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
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

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn score_batch_neon_impl(
    query: [&[Letter]; 3],
    targets: &[DpTarget],
    matrix: &[i16; 32 * 32],
    gap_open: i16,
    gap_extend: i16,
    frame_shift: i16,
    scratch: &mut Scratch,
) -> BatchScores {
    const NEG: i16 = -16_384;
    let qlen = query[0].len() as isize;
    let frame_len = [query[0].len() as isize, query[1].len() as isize, query[2].len() as isize];
    let layout = BatchBand::new(targets, qlen);
    let cells = layout.rows * 3;
    let zero = neon::vdupq_n_s16(0);
    let neg = neon::vdupq_n_s16(NEG);
    // The initial previous column is the virtual column -1: all out of band.
    scratch.prev_h_neon.clear();
    scratch.prev_h_neon.resize(cells, zero);
    scratch.prev_e_neon.clear();
    scratch.prev_e_neon.resize(cells, neg);
    scratch.curr_h_neon.resize(cells, zero);
    scratch.curr_e_neon.resize(cells, neg);
    let go = neon::vdupq_n_s16(gap_open);
    let ge = neon::vdupq_n_s16(gap_extend);
    let fs = neon::vdupq_n_s16(frame_shift);
    let max_i16 = neon::vdupq_n_s16(i16::MAX);
    let no_lanes = neon::vdupq_n_u16(0);
    let mut best = zero;
    let mut overflow = neon::vdupq_n_u16(0);
    let mut result = BatchScores {
        len: targets.len(),
        ..Default::default()
    };
    let mut profile_scalar = [[0i16; 16]; 32];
    let mut profile = [zero; 32];
    let mut column_active = [false; 16];
    let mut active_mask = [0i16; 16];

    for (t, reset) in layout.steps() {
        if reset {
            scratch.prev_h_neon.fill(zero);
            scratch.prev_e_neon.fill(neg);
        }
        let (base, i_lo, i_hi) = layout.window(t, qlen);
        {
            let ch = scratch.curr_h_neon.as_mut_ptr();
            let ce = scratch.curr_e_neon.as_mut_ptr();
            for k in layout.boundary_rows(base, i_lo, i_hi, qlen) {
                for frame in 0..3 {
                    *ch.add(k * 3 + frame) = zero;
                    *ce.add(k * 3 + frame) = neg;
                }
            }
        }
        if i_lo <= i_hi {
            column_profile(
                targets,
                t,
                &layout.offset,
                matrix,
                &mut profile_scalar,
                &mut column_active,
            );
            for (q, row) in profile_scalar.iter().enumerate() {
                profile[q] = neon::vld1q_s16(row.as_ptr());
            }
            for lane in 0..8 {
                active_mask[lane] = if column_active[lane] { -1 } else { 0 };
            }
            let active = neon::vreinterpretq_u16_s16(neon::vld1q_s16(active_mask.as_ptr()));
            let ph = scratch.prev_h_neon.as_ptr();
            let pe = scratch.prev_e_neon.as_ptr();
            let ch = scratch.curr_h_neon.as_mut_ptr();
            let ce = scratch.curr_e_neon.as_mut_ptr();
            let mut vgap = [neg; 3];
            let mut own_mask = [0i16; 16];
            let mut own_change = layout.own_rows(targets.len(), i_lo - base, &mut own_mask);
            let mut row_valid = neon::vandq_u16(active, neon::vreinterpretq_u16_s16(neon::vld1q_s16(own_mask.as_ptr())));
            for i in i_lo..=i_hi {
                let k = (i - base) as usize;
                if k as isize >= own_change {
                    own_change = layout.own_rows(targets.len(), k as isize, &mut own_mask);
                    row_valid = neon::vandq_u16(active, neon::vreinterpretq_u16_s16(neon::vld1q_s16(own_mask.as_ptr())));
                }
                let iu = i as usize;
                for frame in 0..3 {
                    let cell = k * 3 + frame;
                    let (valid, subst) = if i <= frame_len[frame] {
                        let q = (*query[frame].get_unchecked(iu - 1) & LETTER_MASK) as usize;
                        (row_valid, profile[q])
                    } else {
                        (no_lanes, zero)
                    };
                    let diag = *ph.add(k * 3 + frame);
                    let fwd = if frame == 0 {
                        if iu >= 2 {
                            *ph.add((k - 1) * 3 + 2)
                        } else {
                            zero
                        }
                    } else {
                        *ph.add(k * 3 + frame - 1)
                    };
                    let rev = if frame == 2 {
                        *ph.add((k + 1) * 3)
                    } else {
                        *ph.add(k * 3 + frame + 1)
                    };
                    let prev_e = *pe.add((k + 1) * 3 + frame);
                    let mut current = neon::vqaddq_s16(diag, subst);
                    let shifted = neon::vqsubq_s16(subst, fs);
                    current = neon::vmaxq_s16(current, neon::vqaddq_s16(fwd, shifted));
                    current = neon::vmaxq_s16(current, neon::vqaddq_s16(rev, shifted));
                    current = neon::vmaxq_s16(current, prev_e);
                    current = neon::vmaxq_s16(current, vgap[frame]);
                    current = neon::vmaxq_s16(current, zero);
                    current = blend_neon(zero, current, valid);
                    let mut hgap = neon::vqsubq_s16(prev_e, ge);
                    let mut next_vgap = neon::vqsubq_s16(vgap[frame], ge);
                    let opened = neon::vqsubq_s16(current, go);
                    hgap = neon::vmaxq_s16(hgap, opened);
                    next_vgap = neon::vmaxq_s16(next_vgap, opened);
                    *ce.add(cell) = blend_neon(neg, hgap, valid);
                    vgap[frame] = blend_neon(neg, next_vgap, valid);
                    *ch.add(cell) = current;
                    let improves = neon::vcgtq_s16(current, best);
                    if neon::vmaxvq_u16(improves) != 0 {
                        let mut improved_lanes = [0u16; 8];
                        neon::vst1q_u16(improved_lanes.as_mut_ptr(), improves);
                        for lane in 0..targets.len() {
                            if improved_lanes[lane] != 0 {
                                result.lanes[lane].query_end = i as i32;
                                result.lanes[lane].subject_end = (t - layout.offset[lane]) as i32 + 1;
                                result.lanes[lane].frame_end = frame;
                            }
                        }
                        best = neon::vmaxq_s16(best, current);
                    }
                    overflow = neon::vorrq_u16(overflow, neon::vceqq_s16(current, max_i16));
                }
            }
        }
        std::mem::swap(&mut scratch.prev_h_neon, &mut scratch.curr_h_neon);
        std::mem::swap(&mut scratch.prev_e_neon, &mut scratch.curr_e_neon);
    }
    let mut best_lanes = [0i16; 8];
    let mut overflow_lanes = [0u16; 8];
    neon::vst1q_s16(best_lanes.as_mut_ptr(), best);
    neon::vst1q_u16(overflow_lanes.as_mut_ptr(), overflow);
    for lane in 0..targets.len() {
        result.lanes[lane].score = best_lanes[lane] as i32;
        if overflow_lanes[lane] != 0 {
            result.overflow_mask |= 1 << lane;
        }
    }
    result
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[inline]
unsafe fn blend128(a: Vector128, b: Vector128, mask: Vector128) -> Vector128 {
    arch::_mm_or_si128(
        arch::_mm_and_si128(mask, b),
        arch::_mm_andnot_si128(mask, a),
    )
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn score_batch_sse2_impl(
    query: [&[Letter]; 3],
    targets: &[DpTarget],
    matrix: &[i16; 32 * 32],
    gap_open: i16,
    gap_extend: i16,
    frame_shift: i16,
    scratch: &mut Scratch,
) -> BatchScores {
    const NEG: i16 = -16_384;
    const LANES: usize = 8;
    let qlen = query[0].len() as isize;
    let frame_len = [query[0].len() as isize, query[1].len() as isize, query[2].len() as isize];
    let layout = BatchBand::new(targets, qlen);
    let cells = layout.rows * 3;
    let zero = arch::_mm_setzero_si128();
    let neg = arch::_mm_set1_epi16(NEG);
    // The initial previous column is the virtual column -1: all out of band.
    scratch.prev_h128.clear();
    scratch.prev_h128.resize(cells, zero);
    scratch.prev_e128.clear();
    scratch.prev_e128.resize(cells, neg);
    scratch.curr_h128.resize(cells, zero);
    scratch.curr_e128.resize(cells, neg);
    let go = arch::_mm_set1_epi16(gap_open);
    let ge = arch::_mm_set1_epi16(gap_extend);
    let fs = arch::_mm_set1_epi16(frame_shift);
    let max_i16 = arch::_mm_set1_epi16(i16::MAX);
    let mut best = zero;
    let mut overflow = zero;
    let mut result = BatchScores {
        len: targets.len(),
        ..Default::default()
    };
    let mut profile_scalar = [[0i16; 16]; 32];
    let mut profile = [zero; 32];
    let mut column_active = [false; 16];
    let mut active_mask = [0i16; 16];

    for (t, reset) in layout.steps() {
        if reset {
            scratch.prev_h128.fill(zero);
            scratch.prev_e128.fill(neg);
        }
        let (base, i_lo, i_hi) = layout.window(t, qlen);
        {
            let ch = scratch.curr_h128.as_mut_ptr();
            let ce = scratch.curr_e128.as_mut_ptr();
            for k in layout.boundary_rows(base, i_lo, i_hi, qlen) {
                for frame in 0..3 {
                    *ch.add(k * 3 + frame) = zero;
                    *ce.add(k * 3 + frame) = neg;
                }
            }
        }
        if i_lo <= i_hi {
            column_profile(
                targets,
                t,
                &layout.offset,
                matrix,
                &mut profile_scalar,
                &mut column_active,
            );
            for (q, row) in profile_scalar.iter().enumerate() {
                profile[q] = arch::_mm_loadu_si128(row.as_ptr().cast());
            }
            for lane in 0..LANES {
                active_mask[lane] = if column_active[lane] { -1 } else { 0 };
            }
            let active = arch::_mm_loadu_si128(active_mask.as_ptr().cast());
            let ph = scratch.prev_h128.as_ptr();
            let pe = scratch.prev_e128.as_ptr();
            let ch = scratch.curr_h128.as_mut_ptr();
            let ce = scratch.curr_e128.as_mut_ptr();
            let mut vgap = [neg; 3];
            let mut own_mask = [0i16; 16];
            let mut own_change = layout.own_rows(targets.len(), i_lo - base, &mut own_mask);
            let mut row_valid = arch::_mm_and_si128(active, arch::_mm_loadu_si128(own_mask.as_ptr().cast()));
            for i in i_lo..=i_hi {
                let k = (i - base) as usize;
                if k as isize >= own_change {
                    own_change = layout.own_rows(targets.len(), k as isize, &mut own_mask);
                    row_valid = arch::_mm_and_si128(active, arch::_mm_loadu_si128(own_mask.as_ptr().cast()));
                }
                let iu = i as usize;
                for frame in 0..3 {
                    let cell = k * 3 + frame;
                    let (valid, subst) = if i <= frame_len[frame] {
                        let q = (*query[frame].get_unchecked(iu - 1) & LETTER_MASK) as usize;
                        (row_valid, profile[q])
                    } else {
                        (zero, zero)
                    };
                    let diag = *ph.add(k * 3 + frame);
                    let fwd = if frame == 0 {
                        if iu >= 2 {
                            *ph.add((k - 1) * 3 + 2)
                        } else {
                            zero
                        }
                    } else {
                        *ph.add(k * 3 + frame - 1)
                    };
                    let rev = if frame == 2 {
                        *ph.add((k + 1) * 3)
                    } else {
                        *ph.add(k * 3 + frame + 1)
                    };
                    let prev_e = *pe.add((k + 1) * 3 + frame);
                    let mut current = arch::_mm_adds_epi16(diag, subst);
                    let shifted = arch::_mm_subs_epi16(subst, fs);
                    current = arch::_mm_max_epi16(current, arch::_mm_adds_epi16(fwd, shifted));
                    current = arch::_mm_max_epi16(current, arch::_mm_adds_epi16(rev, shifted));
                    current = arch::_mm_max_epi16(current, prev_e);
                    current = arch::_mm_max_epi16(current, vgap[frame]);
                    current = arch::_mm_max_epi16(current, zero);
                    current = blend128(zero, current, valid);
                    let mut hgap = arch::_mm_subs_epi16(prev_e, ge);
                    let mut next_vgap = arch::_mm_subs_epi16(vgap[frame], ge);
                    let opened = arch::_mm_subs_epi16(current, go);
                    hgap = arch::_mm_max_epi16(hgap, opened);
                    next_vgap = arch::_mm_max_epi16(next_vgap, opened);
                    *ce.add(cell) = blend128(neg, hgap, valid);
                    vgap[frame] = blend128(neg, next_vgap, valid);
                    *ch.add(cell) = current;
                    let improves = arch::_mm_cmpgt_epi16(current, best);
                    if arch::_mm_movemask_epi8(improves) != 0 {
                        let mut improved_lanes = [0i16; LANES];
                        arch::_mm_storeu_si128(improved_lanes.as_mut_ptr().cast(), improves);
                        for lane in 0..targets.len() {
                            if improved_lanes[lane] != 0 {
                                result.lanes[lane].query_end = i as i32;
                                result.lanes[lane].subject_end = (t - layout.offset[lane]) as i32 + 1;
                                result.lanes[lane].frame_end = frame;
                            }
                        }
                        best = arch::_mm_max_epi16(best, current);
                    }
                    overflow = arch::_mm_or_si128(overflow, arch::_mm_cmpeq_epi16(current, max_i16));
                }
            }
        }
        std::mem::swap(&mut scratch.prev_h128, &mut scratch.curr_h128);
        std::mem::swap(&mut scratch.prev_e128, &mut scratch.curr_e128);
    }

    let mut best_lanes = [0i16; LANES];
    let mut overflow_lanes = [0i16; LANES];
    arch::_mm_storeu_si128(best_lanes.as_mut_ptr().cast(), best);
    arch::_mm_storeu_si128(overflow_lanes.as_mut_ptr().cast(), overflow);
    for lane in 0..targets.len() {
        result.lanes[lane].score = best_lanes[lane] as i32;
        if overflow_lanes[lane] != 0 {
            result.overflow_mask |= 1 << lane;
        }
    }
    result
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn score_batch_avx2_impl(
    query: [&[Letter]; 3],
    targets: &[DpTarget],
    matrix: &[i16; 32 * 32],
    gap_open: i16,
    gap_extend: i16,
    frame_shift: i16,
    scratch: &mut Scratch,
) -> BatchScores {
    const NEG: i16 = -16_384;
    const LANES: usize = 16;
    let qlen = query[0].len() as isize;
    let frame_len = [query[0].len() as isize, query[1].len() as isize, query[2].len() as isize];
    let layout = BatchBand::new(targets, qlen);
    let cells = layout.rows * 3;
    let zero = arch::_mm256_setzero_si256();
    let neg = arch::_mm256_set1_epi16(NEG);
    // The initial previous column is the virtual column -1: all out of band.
    scratch.prev_h256.clear();
    scratch.prev_h256.resize(cells, zero);
    scratch.prev_e256.clear();
    scratch.prev_e256.resize(cells, neg);
    scratch.curr_h256.resize(cells, zero);
    scratch.curr_e256.resize(cells, neg);
    let go = arch::_mm256_set1_epi16(gap_open);
    let ge = arch::_mm256_set1_epi16(gap_extend);
    let fs = arch::_mm256_set1_epi16(frame_shift);
    let max_i16 = arch::_mm256_set1_epi16(i16::MAX);
    let mut best = zero;
    let mut overflow = zero;
    let mut result = BatchScores {
        len: targets.len(),
        ..Default::default()
    };
    let mut profile_scalar = [[0i16; 16]; 32];
    let mut profile = [zero; 32];
    let mut column_active = [false; 16];
    let mut active_mask = [0i16; 16];

    for (t, reset) in layout.steps() {
        if reset {
            scratch.prev_h256.fill(zero);
            scratch.prev_e256.fill(neg);
        }
        let (base, i_lo, i_hi) = layout.window(t, qlen);
        {
            let ch = scratch.curr_h256.as_mut_ptr();
            let ce = scratch.curr_e256.as_mut_ptr();
            for k in layout.boundary_rows(base, i_lo, i_hi, qlen) {
                for frame in 0..3 {
                    *ch.add(k * 3 + frame) = zero;
                    *ce.add(k * 3 + frame) = neg;
                }
            }
        }
        if i_lo <= i_hi {
            column_profile(
                targets,
                t,
                &layout.offset,
                matrix,
                &mut profile_scalar,
                &mut column_active,
            );
            for (q, row) in profile_scalar.iter().enumerate() {
                profile[q] = arch::_mm256_loadu_si256(row.as_ptr().cast());
            }
            for lane in 0..LANES {
                active_mask[lane] = if column_active[lane] { -1 } else { 0 };
            }
            let active = arch::_mm256_loadu_si256(active_mask.as_ptr().cast());
            let ph = scratch.prev_h256.as_ptr();
            let pe = scratch.prev_e256.as_ptr();
            let ch = scratch.curr_h256.as_mut_ptr();
            let ce = scratch.curr_e256.as_mut_ptr();
            let mut vgap = [neg; 3];
            let mut own_mask = [0i16; 16];
            let mut own_change = layout.own_rows(targets.len(), i_lo - base, &mut own_mask);
            let mut row_valid = arch::_mm256_and_si256(active, arch::_mm256_loadu_si256(own_mask.as_ptr().cast()));
            for i in i_lo..=i_hi {
                let k = (i - base) as usize;
                if k as isize >= own_change {
                    own_change = layout.own_rows(targets.len(), k as isize, &mut own_mask);
                    row_valid = arch::_mm256_and_si256(active, arch::_mm256_loadu_si256(own_mask.as_ptr().cast()));
                }
                let iu = i as usize;
                for frame in 0..3 {
                    let cell = k * 3 + frame;
                    let (valid, subst) = if i <= frame_len[frame] {
                        let q = (*query[frame].get_unchecked(iu - 1) & LETTER_MASK) as usize;
                        (row_valid, profile[q])
                    } else {
                        (zero, zero)
                    };
                    let diag = *ph.add(k * 3 + frame);
                    let fwd = if frame == 0 {
                        if iu >= 2 {
                            *ph.add((k - 1) * 3 + 2)
                        } else {
                            zero
                        }
                    } else {
                        *ph.add(k * 3 + frame - 1)
                    };
                    let rev = if frame == 2 {
                        *ph.add((k + 1) * 3)
                    } else {
                        *ph.add(k * 3 + frame + 1)
                    };
                    let prev_e = *pe.add((k + 1) * 3 + frame);
                    let mut current = arch::_mm256_adds_epi16(diag, subst);
                    let shifted = arch::_mm256_subs_epi16(subst, fs);
                    current = arch::_mm256_max_epi16(current, arch::_mm256_adds_epi16(fwd, shifted));
                    current = arch::_mm256_max_epi16(current, arch::_mm256_adds_epi16(rev, shifted));
                    current = arch::_mm256_max_epi16(current, prev_e);
                    current = arch::_mm256_max_epi16(current, vgap[frame]);
                    current = arch::_mm256_max_epi16(current, zero);
                    current = arch::_mm256_blendv_epi8(zero, current, valid);
                    let mut hgap = arch::_mm256_subs_epi16(prev_e, ge);
                    let mut next_vgap = arch::_mm256_subs_epi16(vgap[frame], ge);
                    let opened = arch::_mm256_subs_epi16(current, go);
                    hgap = arch::_mm256_max_epi16(hgap, opened);
                    next_vgap = arch::_mm256_max_epi16(next_vgap, opened);
                    *ce.add(cell) = arch::_mm256_blendv_epi8(neg, hgap, valid);
                    vgap[frame] = arch::_mm256_blendv_epi8(neg, next_vgap, valid);
                    *ch.add(cell) = current;
                    let improves = arch::_mm256_cmpgt_epi16(current, best);
                    if arch::_mm256_movemask_epi8(improves) != 0 {
                        let mut improved_lanes = [0i16; LANES];
                        arch::_mm256_storeu_si256(improved_lanes.as_mut_ptr().cast(), improves);
                        for lane in 0..targets.len() {
                            if improved_lanes[lane] != 0 {
                                result.lanes[lane].query_end = i as i32;
                                result.lanes[lane].subject_end = (t - layout.offset[lane]) as i32 + 1;
                                result.lanes[lane].frame_end = frame;
                            }
                        }
                        best = arch::_mm256_max_epi16(best, current);
                    }
                    overflow = arch::_mm256_or_si256(overflow, arch::_mm256_cmpeq_epi16(current, max_i16));
                }
            }
        }
        std::mem::swap(&mut scratch.prev_h256, &mut scratch.curr_h256);
        std::mem::swap(&mut scratch.prev_e256, &mut scratch.curr_e256);
    }

    let mut best_lanes = [0i16; LANES];
    let mut overflow_lanes = [0i16; LANES];
    arch::_mm256_storeu_si256(best_lanes.as_mut_ptr().cast(), best);
    arch::_mm256_storeu_si256(overflow_lanes.as_mut_ptr().cast(), overflow);
    for lane in 0..targets.len() {
        result.lanes[lane].score = best_lanes[lane] as i32;
        if overflow_lanes[lane] != 0 {
            result.overflow_mask |= 1 << lane;
        }
    }
    result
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

    #[test]
    fn randomized_simd_scores_and_endpoints_match_scalar() {
        let matrix = ScoreMatrix::new("blosum62", 11, 1, 7, 1, 0).unwrap();
        let lanes = native_lane_count();
        if lanes == 1 {
            return;
        }
        let mut seed = 0x3f84_d5b5_b547_0917;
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
                let scores = score_batch_simd(query, &targets, &matrix, &mut scratch).unwrap();
                let context = format!("shape {shape}, case {case}");
                widened_differs += check_against_scalar(query, &targets, &scores, &matrix, &context);

                // The original SSE2 dispatcher uses eight i16 lanes. Exercise
                // it explicitly even on AVX2 hosts so it cannot silently rot.
                #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
                {
                    let sse_targets = &targets[..targets.len().min(8)];
                    let sse = score_batch_sse2(query, sse_targets, &matrix, &mut scratch).unwrap();
                    check_against_scalar(query, sse_targets, &sse, &matrix, &context);
                }
            }
        }
        // The batch's widest band would often give a lane another score.
        assert!(widened_differs > 50, "{widened_differs}");
    }

    #[test]
    fn wide_band_matches_scalar() {
        // A band of more than i16::MAX rows (the buffer holds band + 3 rows).
        let matrix = ScoreMatrix::new("blosum62", 11, 1, 7, 1, 0).unwrap();
        let mut seed = 0x9e37_79b9_7f4a_7c15;
        let (frames, mut targets) = random_case(&mut seed, 60, 50, 10, 10);
        targets.truncate(native_lane_count().min(4));
        if targets.len() < 2 || native_lane_count() == 1 {
            return;
        }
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
        let mut scratch = Scratch::default();
        let scores = score_batch_simd(query, &targets, &matrix, &mut scratch).unwrap();
        check_against_scalar(query, &targets, &scores, &matrix, "wide band");
    }

    #[test]
    fn rejects_more_than_sixteen_lanes() {
        let matrix = ScoreMatrix::new("blosum62", 11, 1, 7, 1, 0).unwrap();
        let query = [vec![0; 3], vec![1; 3], vec![2; 3]];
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
        assert!(score_batch_avx2(
            [&query[0], &query[1], &query[2]],
            &targets,
            &matrix,
            &mut Scratch::default(),
        )
        .is_none());
    }
}
