//! Narrow traceback tiers for 128-bit SIMD targets.
//!
//! SSE4.1/SSSE3 and AArch64 NEON process sixteen signed-byte lanes.  The
//! promoted signed-word tier processes eight lanes and only requires SSE2 on
//! x86 (substitution scores are gathered before the vector recurrence).

use super::simd_trace::TraceTarget;
use crate::basic::value::Letter;
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
use crate::basic::{packed_transcript::EditOperation, value::LETTER_MASK};
use crate::dp::smith_waterman::SwResult;
use crate::stats::score_matrix::ScoreMatrix;

#[cfg(target_arch = "aarch64")]
use std::arch::aarch64 as arch;
#[cfg(target_arch = "x86")]
use std::arch::x86 as arch;
#[cfg(target_arch = "x86_64")]
use std::arch::x86_64 as arch;

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
type V8 = arch::__m128i;
#[cfg(target_arch = "aarch64")]
type V8 = arch::int8x16_t;
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
type V16 = arch::__m128i;
#[cfg(target_arch = "aarch64")]
type V16 = arch::int16x8_t;

pub struct NarrowTraceBatch {
    pub results: Vec<SwResult>,
    pub overflow_mask: u32,
    /// Local tiers: per lane, the 1-based subject column in which a cell
    /// first reached the lane maximum (0: never). A lane saturates exactly
    /// there, so this is the column `full_matrix_output_order` needs.
    pub saturation_columns: [u32; 16],
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NarrowScores {
    pub scores: Vec<i32>,
    pub overflow_mask: u32,
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
const ACTIVE: u8 = 1;
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
const GAP_V: u8 = 1 << 1;
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
const GAP_H: u8 = 1 << 2;
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
const OPEN_V: u8 = 1 << 3;
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
const OPEN_H: u8 = 1 << 4;

pub fn lane_width(score_bin: usize) -> usize {
    if !available() {
        return 0;
    }
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    if score_bin == 0
        && !(std::arch::is_x86_feature_detected!("sse4.1")
            && std::arch::is_x86_feature_detected!("ssse3"))
    {
        // The byte tier is unavailable, but an eight-lane chunk still fits
        // the exact SSE2 i32 fallback later in the dispatch chain.
        return 8;
    }
    match score_bin {
        0 => 16,
        1 => 8,
        _ => 8,
    }
}

pub fn available() -> bool {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        return std::arch::is_x86_feature_detected!("sse2");
    }
    #[cfg(target_arch = "aarch64")]
    {
        return std::arch::is_aarch64_feature_detected!("neon");
    }
    #[allow(unreachable_code)]
    false
}

fn valid(query: &[Letter], targets: &[TraceTarget<'_>], cbs: &[i8], lanes: usize) -> bool {
    !targets.is_empty()
        && targets.len() <= lanes
        && (cbs.is_empty() || cbs.len() >= query.len())
        && targets.iter().all(|t| t.d_end > t.d_begin)
}

#[cfg_attr(
    not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")),
    allow(unused_variables)
)]
pub fn trace_batch_i8(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
) -> Option<NarrowTraceBatch> {
    if !valid(query, targets, cbs, 16) {
        return None;
    }
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    if std::arch::is_x86_feature_detected!("sse4.1") && std::arch::is_x86_feature_detected!("ssse3")
    {
        return Some(unsafe {
            if semi_global {
                trace_i8_core::<true>(query, targets, matrix, cbs)
            } else {
                trace_i8_core::<false>(query, targets, matrix, cbs)
            }
        });
    }
    #[cfg(target_arch = "aarch64")]
    if std::arch::is_aarch64_feature_detected!("neon") {
        return Some(unsafe {
            if semi_global {
                trace_i8_core::<true>(query, targets, matrix, cbs)
            } else {
                trace_i8_core::<false>(query, targets, matrix, cbs)
            }
        });
    }
    None
}

#[cfg_attr(
    not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")),
    allow(unused_variables)
)]
pub fn trace_batch_i16(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
) -> Option<NarrowTraceBatch> {
    if !valid(query, targets, cbs, 8) {
        return None;
    }
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    if std::arch::is_x86_feature_detected!("sse2") {
        return Some(unsafe {
            if semi_global {
                trace_i16_core::<true>(query, targets, matrix, cbs)
            } else {
                trace_i16_core::<false>(query, targets, matrix, cbs)
            }
        });
    }
    #[cfg(target_arch = "aarch64")]
    if std::arch::is_aarch64_feature_detected!("neon") {
        return Some(unsafe {
            if semi_global {
                trace_i16_core::<true>(query, targets, matrix, cbs)
            } else {
                trace_i16_core::<false>(query, targets, matrix, cbs)
            }
        });
    }
    None
}

/// Score-only adjusted/mixed byte tier for SSE4.1+SSSE3 and AArch64 NEON.
#[cfg_attr(
    not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")),
    allow(unused_variables)
)]
pub fn score_batch_i8(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
) -> Option<NarrowScores> {
    if !valid(query, targets, cbs, 16) {
        return None;
    }
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    if std::arch::is_x86_feature_detected!("sse4.1") && std::arch::is_x86_feature_detected!("ssse3")
    {
        return Some(unsafe {
            if semi_global {
                score_i8_core::<true>(query, targets, matrix, cbs)
            } else {
                score_i8_core::<false>(query, targets, matrix, cbs)
            }
        });
    }
    #[cfg(target_arch = "aarch64")]
    if std::arch::is_aarch64_feature_detected!("neon") {
        return Some(unsafe {
            if semi_global {
                score_i8_core::<true>(query, targets, matrix, cbs)
            } else {
                score_i8_core::<false>(query, targets, matrix, cbs)
            }
        });
    }
    None
}

/// Score-only adjusted/mixed word tier for SSE2 and AArch64 NEON.
#[cfg_attr(
    not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")),
    allow(unused_variables)
)]
pub fn score_batch_i16(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
) -> Option<NarrowScores> {
    if !valid(query, targets, cbs, 8) {
        return None;
    }
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    if std::arch::is_x86_feature_detected!("sse2") {
        return Some(unsafe {
            if semi_global {
                score_i16_core::<true>(query, targets, matrix, cbs)
            } else {
                score_i16_core::<false>(query, targets, matrix, cbs)
            }
        });
    }
    #[cfg(target_arch = "aarch64")]
    if std::arch::is_aarch64_feature_detected!("neon") {
        return Some(unsafe {
            if semi_global {
                score_i16_core::<true>(query, targets, matrix, cbs)
            } else {
                score_i16_core::<false>(query, targets, matrix, cbs)
            }
        });
    }
    None
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
fn geometry<const LANES: usize>(
    query_len: usize,
    targets: &[TraceTarget<'_>],
) -> (usize, i32, [i32; LANES], [usize; LANES], usize) {
    let band = targets
        .iter()
        .map(|t| (t.d_end - t.d_begin) as usize)
        .max()
        .unwrap_or(0);
    let i1 = targets
        .iter()
        .map(|t| (t.d_end - 1).max(0))
        .min()
        .unwrap_or(0);
    let i0 = i1 + 1 - band as i32;
    let mut subject_start = [0; LANES];
    let mut band_offset = [0; LANES];
    let mut cols = 0;
    for (lane, target) in targets.iter().enumerate() {
        let expanded_begin = target.d_end - band as i32;
        subject_start[lane] = i1 - (target.d_end - 1);
        band_offset[lane] = (target.d_begin - expanded_begin).max(0) as usize;
        let subject_end =
            ((query_len as i32 - 1 - expanded_begin).min(target.subject.len() as i32 - 1) + 1)
                .max(0);
        cols = cols.max((subject_end - subject_start[lane]).max(0) as usize);
    }
    (band, i0, subject_start, band_offset, cols)
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
#[cfg_attr(
    any(target_arch = "x86", target_arch = "x86_64"),
    target_feature(enable = "sse4.1,ssse3")
)]
#[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
unsafe fn score_i8_core<const SEMI_GLOBAL: bool>(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
) -> NarrowScores {
    const LANES: usize = 16;
    let (band, i0, starts, offsets, cols) = geometry::<LANES>(query.len(), targets);
    let delta = if SEMI_GLOBAL { 0 } else { i8::MIN };
    let zero = v8_splat(delta);
    let mut ph = vec![zero; band];
    let mut ch = vec![zero; band];
    let mut pe = vec![zero; band + 1];
    let mut ce = vec![zero; band + 1];
    let mut best = zero;
    let mut overflow = 0u32;
    let mut go = [0i8; LANES];
    let mut ge = [0i8; LANES];
    for lane in 0..targets.len() {
        let scale = targets[lane].matrix_scale.max(1);
        let xgo = (matrix.gap_open() + matrix.gap_extend()).saturating_mul(scale);
        let xge = matrix.gap_extend().saturating_mul(scale);
        if !(0..=63).contains(&xgo) || !(0..=63).contains(&xge) {
            overflow |= 1 << lane;
        }
        go[lane] = xgo.clamp(0, 63) as i8;
        ge[lane] = xge.clamp(0, 63) as i8;
    }
    let go = v8_load(go);
    let ge = v8_load(ge);
    let lanes = targets.len();
    let mut cbs_lanes = [0i8; LANES];
    for lane in 0..lanes {
        if targets[lane].matrix.is_none() {
            cbs_lanes[lane] = -1;
        }
    }
    let cbs_mask = v8_load(cbs_lanes);
    let offset_masks = band_offset_masks::<i8, LANES>(band, lanes, &offsets, -1);
    let saturated = v8_splat(i8::MAX);
    let mut overflow_v = v8_splat(0);
    for col in 0..cols {
        // Only rows whose query position is inside the query are computed
        // (at most qlen per column, even for FULL_MATRIX bands of
        // qlen + tlen diagonals); see `live_rows`.
        let (r_lo, r_hi) = live_rows(i0, col, query.len(), band);
        clear_live_boundary(&mut ch, &mut ce, r_lo, r_hi, zero, zero);
        let mut vertical = zero;
        let mut live = [0i8; LANES];
        let mut profile = [[0i8; LANES]; 32];
        for lane in 0..lanes {
            let p = starts[lane] + col as i32;
            if p < 0 || p >= targets[lane].subject.len() as i32 {
                continue;
            }
            live[lane] = -1;
            let sl = (targets[lane].subject[p as usize] & LETTER_MASK) as usize;
            if let Some(adjusted) = targets[lane].matrix {
                for (ql, entry) in profile.iter_mut().enumerate() {
                    entry[lane] = adjusted.scores[sl * 32 + ql];
                }
            } else {
                for (ql, entry) in profile.iter_mut().enumerate() {
                    entry[lane] = matrix.matrix8()[ql * 32 + sl];
                }
            }
        }
        let live_v = v8_load(live);
        for r in r_lo..r_hi {
            let q = i0 + col as i32 + r as i32;
            if q < 0 || q >= query.len() as i32 {
                vertical = zero;
                continue;
            }
            let qpos = q as usize;
            let maskv = v8_and(live_v, v8_load(offset_masks[r]));
            let raw = v8_load(profile[(query[qpos] & LETTER_MASK) as usize]);
            // Standard lanes add the query bias; a sum outside the i8 range
            // saturates and promotes the lane, as the scalar clamp did.
            let subst = if cbs.is_empty() {
                raw
            } else {
                let bias = v8_and(v8_splat(cbs[qpos]), cbs_mask);
                let sum = v8_adds(raw, bias);
                overflow_v = v8_or(
                    overflow_v,
                    v8_andnot(v8_cmpeq(sum, v8_add(raw, bias)), maskv),
                );
                sum
            };
            let diag = v8_adds(ph[r], subst);
            let horizontal = pe[r + 1];
            let mut h = v8_max(v8_max(diag, horizontal), vertical);
            if !SEMI_GLOBAL {
                h = v8_max(h, zero);
            }
            let h = v8_select(maskv, h, zero);
            let open = v8_subs(h, go);
            let nh = v8_max(v8_subs(horizontal, ge), open);
            let nv = v8_max(v8_subs(vertical, ge), open);
            ch[r] = h;
            ce[r] = v8_select(maskv, nh, zero);
            vertical = v8_select(maskv, nv, zero);
            best = v8_max(best, h);
            overflow_v = v8_or(overflow_v, v8_cmpeq(h, saturated));
        }
        std::mem::swap(&mut ph, &mut ch);
        std::mem::swap(&mut pe, &mut ce);
    }
    for (lane, &x) in v8_store(overflow_v)[..lanes].iter().enumerate() {
        if x != 0 {
            overflow |= 1 << lane;
        }
    }
    NarrowScores {
        scores: v8_store(best)[..targets.len()]
            .iter()
            .map(|&x| i32::from(x) - i32::from(delta))
            .collect(),
        overflow_mask: overflow,
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
#[cfg_attr(
    any(target_arch = "x86", target_arch = "x86_64"),
    target_feature(enable = "sse2")
)]
#[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
unsafe fn score_i16_core<const SEMI_GLOBAL: bool>(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
) -> NarrowScores {
    const LANES: usize = 8;
    let (band, i0, starts, offsets, cols) = geometry::<LANES>(query.len(), targets);
    let delta = if SEMI_GLOBAL { 0 } else { i16::MIN };
    let zero = v16_splat(delta);
    let mut ph = vec![zero; band];
    let mut ch = vec![zero; band];
    let mut pe = vec![zero; band + 1];
    let mut ce = vec![zero; band + 1];
    let mut best = zero;
    let mut overflow = 0u32;
    let mut go = [0i16; LANES];
    let mut ge = [0i16; LANES];
    for lane in 0..targets.len() {
        let scale = targets[lane].matrix_scale.max(1);
        let xgo = (matrix.gap_open() + matrix.gap_extend()).saturating_mul(scale);
        let xge = matrix.gap_extend().saturating_mul(scale);
        if !(0..=16_000).contains(&xgo) || !(0..=16_000).contains(&xge) {
            overflow |= 1 << lane;
        }
        go[lane] = xgo.clamp(0, 16_000) as i16;
        ge[lane] = xge.clamp(0, 16_000) as i16;
    }
    let go = v16_load(go);
    let ge = v16_load(ge);
    let lanes = targets.len();
    let mut cbs_lanes = [0i16; LANES];
    for lane in 0..lanes {
        if targets[lane].matrix.is_none() {
            cbs_lanes[lane] = -1;
        }
    }
    let cbs_mask = v16_load(cbs_lanes);
    let offset_masks = band_offset_masks::<i16, LANES>(band, lanes, &offsets, -1);
    let saturated = v16_splat(i16::MAX);
    let mut overflow_v = v16_splat(0);
    for col in 0..cols {
        // Only rows whose query position is inside the query are computed
        // (at most qlen per column, even for FULL_MATRIX bands of
        // qlen + tlen diagonals); see `live_rows`.
        let (r_lo, r_hi) = live_rows(i0, col, query.len(), band);
        clear_live_boundary(&mut ch, &mut ce, r_lo, r_hi, zero, zero);
        let mut vertical = zero;
        let mut live = [0i16; LANES];
        let mut profile = [[0i16; LANES]; 32];
        for lane in 0..lanes {
            let p = starts[lane] + col as i32;
            if p < 0 || p >= targets[lane].subject.len() as i32 {
                continue;
            }
            live[lane] = -1;
            let sl = (targets[lane].subject[p as usize] & LETTER_MASK) as usize;
            if let Some(adjusted) = targets[lane].matrix {
                for (ql, entry) in profile.iter_mut().enumerate() {
                    entry[lane] = i16::from(adjusted.scores[sl * 32 + ql]);
                }
            } else {
                for (ql, entry) in profile.iter_mut().enumerate() {
                    entry[lane] = i16::from(matrix.matrix8()[ql * 32 + sl]);
                }
            }
        }
        let live_v = v16_load(live);
        for r in r_lo..r_hi {
            let q = i0 + col as i32 + r as i32;
            if q < 0 || q >= query.len() as i32 {
                vertical = zero;
                continue;
            }
            let qpos = q as usize;
            let maskv = v16_and(live_v, v16_load(offset_masks[r]));
            let raw = v16_load(profile[(query[qpos] & LETTER_MASK) as usize]);
            // An i8 score plus an i8 bias cannot leave the i16 range.
            let subst = if cbs.is_empty() {
                raw
            } else {
                v16_adds(raw, v16_and(v16_splat(i16::from(cbs[qpos])), cbs_mask))
            };
            let diag = v16_adds(ph[r], subst);
            let horizontal = pe[r + 1];
            let mut h = v16_max(v16_max(diag, horizontal), vertical);
            if !SEMI_GLOBAL {
                h = v16_max(h, zero);
            }
            let h = v16_select(maskv, h, zero);
            let open = v16_subs(h, go);
            let nh = v16_max(v16_subs(horizontal, ge), open);
            let nv = v16_max(v16_subs(vertical, ge), open);
            ch[r] = h;
            ce[r] = v16_select(maskv, nh, zero);
            vertical = v16_select(maskv, nv, zero);
            best = v16_max(best, h);
            overflow_v = v16_or(overflow_v, v16_cmpeq(h, saturated));
        }
        std::mem::swap(&mut ph, &mut ch);
        std::mem::swap(&mut pe, &mut ce);
    }
    for (lane, &x) in v16_store(overflow_v)[..lanes].iter().enumerate() {
        if x != 0 {
            overflow |= 1 << lane;
        }
    }
    NarrowScores {
        scores: v16_store(best)[..targets.len()]
            .iter()
            .map(|&x| i32::from(x) - i32::from(delta))
            .collect(),
        overflow_mask: overflow,
    }
}

/// Traceback flags stored as one byte per lane for every computed cell of the
/// common band, like upstream's `TracebackVectorMatrix`. Each row's flag
/// vector is written with a single vector store, instead of scattering one
/// byte per lane into per-target matrices.
///
/// Cells are laid out column by column, holding only each column's live rows
/// `live_rows(i0, column, ..)`. A cell takes `stride` (= lane count) bytes.
/// Full-width stores may spill bytes of lanes beyond `stride` (which hold no
/// target) into the next cell, which is written after it, or into the
/// trailing padding.
///
/// Every cell the walk reads (`at`: live rows of computed columns) is
/// written by the kernel, so the buffer is recycled between batches of a
/// thread without clearing (round 27: a fresh zeroed allocation per batch
/// cost page faults and a memset of the whole matrix).
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
struct LaneTrace<const LANES: usize> {
    data: Vec<u8>,
    stride: usize,
    col_off: Vec<usize>,
    i0: i32,
    band: usize,
    query_len: usize,
    subject_start: [i32; LANES],
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
thread_local! {
    /// The trace bytes of the thread's last `LaneTrace` (see there).
    static TRACE_BUFFER: std::cell::Cell<Vec<u8>> = const { std::cell::Cell::new(Vec::new()) };
}

/// Larger trace buffers are freed rather than kept for the next batch, so
/// a thread holds at most this much between batches (a typical full-matrix
/// batch of eight 400-residue targets needs 1.3 MB).
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
const TRACE_BUFFER_KEEP: usize = 4 << 20;

#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
impl<const LANES: usize> Drop for LaneTrace<LANES> {
    fn drop(&mut self) {
        let data = std::mem::take(&mut self.data);
        if data.capacity() <= TRACE_BUFFER_KEEP {
            // `try_with`: the thread-local may already be gone at thread exit.
            let _ = TRACE_BUFFER.try_with(|buffer| buffer.set(data));
        }
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
impl<const LANES: usize> LaneTrace<LANES> {
    fn new(
        i0: i32,
        band: usize,
        cols: usize,
        query_len: usize,
        subject_start: [i32; LANES],
        stride: usize,
    ) -> Self {
        let mut col_off = Vec::with_capacity(cols + 1);
        let mut total = 0usize;
        for column in 0..cols {
            col_off.push(total);
            let (lo, hi) = live_rows(i0, column, query_len, band);
            total += hi - lo;
        }
        col_off.push(total);
        let mut data = TRACE_BUFFER.with(std::cell::Cell::take);
        let len = total * stride + LANES;
        if data.len() < len {
            data = vec![0; len];
        }
        Self {
            data,
            stride,
            col_off,
            i0,
            band,
            query_len,
            subject_start,
        }
    }

    /// Writable bytes of all cells of `column` (band row `r` at
    /// `(r - r_lo) * stride`), plus the spill-over room for one full-width
    /// vector store after the last cell.
    #[inline(always)]
    fn column_mut(&mut self, column: usize) -> (&mut [u8], usize) {
        let begin = self.col_off[column] * self.stride;
        let end = self.col_off[column + 1] * self.stride + LANES;
        (&mut self.data[begin..end], self.stride)
    }

    /// Flags of 1-based cell (i, j) of `lane`; zero for every cell the
    /// recurrence did not compute for that lane.
    fn at(&self, lane: usize, subject_len: usize, i: usize, j: usize) -> u8 {
        if i == 0 || j == 0 || j > subject_len {
            return 0;
        }
        let column = j as i64 - 1 - i64::from(self.subject_start[lane]);
        if column < 0 || column as usize + 1 >= self.col_off.len() {
            return 0;
        }
        let column = column as usize;
        let r = i as i64 - 1 - i64::from(self.i0) - column as i64;
        let (lo, hi) = live_rows(self.i0, column, self.query_len, self.band);
        if r < lo as i64 || r >= hi as i64 {
            return 0;
        }
        self.data[(self.col_off[column] + r as usize - lo) * self.stride + lane]
    }
}

/// Source of the trace flags the walk (`finish_results`) reads: the full
/// per-cell trace of the narrow tiers (`LaneTrace`) or the checkpointed trace
/// of the 32-bit semi-global tier (`CheckpointTrace`).
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
trait TraceFlags {
    /// Flags of 1-based cell (i, j) of `lane`; zero for every cell the
    /// recurrence did not compute for that lane.
    fn flags(&self, lane: usize, subject_len: usize, i: usize, j: usize) -> u8;
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
impl<const LANES: usize> TraceFlags for LaneTrace<LANES> {
    #[inline]
    fn flags(&self, lane: usize, subject_len: usize, i: usize, j: usize) -> u8 {
        self.at(lane, subject_len, i, j)
    }
}

/// Lane masks `r >= band_offset[lane]` for every row of the common band.
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
fn band_offset_masks<T: Copy + Default, const LANES: usize>(
    band: usize,
    lanes: usize,
    band_offset: &[usize; LANES],
    on: T,
) -> Vec<[T; LANES]> {
    (0..band)
        .map(|r| {
            let mut m = [T::default(); LANES];
            for lane in 0..lanes {
                if r >= band_offset[lane] {
                    m[lane] = on;
                }
            }
            m
        })
        .collect()
}

/// Raw substitution score of query letter `ql` against `lane`'s subject
/// letter `sl` (both already masked with LETTER_MASK).
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
#[inline(always)]
fn raw_score(target: &TraceTarget<'_>, matrix: &ScoreMatrix, sl: usize, ql: usize) -> i8 {
    if let Some(adjusted) = target.matrix {
        adjusted.scores[sl * 32 + ql]
    } else {
        matrix.matrix8()[ql * 32 + sl]
    }
}

/// Column profile of standard-matrix lanes: entry `ql` holds
/// `matrix8[ql][subject[lane]]` for each lane whose index byte is a letter
/// (< 32) and zero for index bytes >= 32 (dead or unused lanes), the same
/// values the per-lane `raw_score` build produces, via one two-register table
/// lookup per query letter (as the pair kernels' `standard_profile`).
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn standard_profile_neon(matrix8: &[i8; 32 * 32], index: &[u8; 16]) -> [V8; 32] {
    let index = arch::vld1q_u8(index.as_ptr());
    let mut profile = [arch::vdupq_n_s8(0); 32];
    for (ql, entry) in profile.iter_mut().enumerate() {
        let table = arch::int8x16x2_t(
            arch::vld1q_s8(matrix8.as_ptr().add(ql * 32)),
            arch::vld1q_s8(matrix8.as_ptr().add(ql * 32 + 16)),
        );
        *entry = arch::vqtbl2q_s8(table, index);
    }
    profile
}

/// Below this many live rows in a column, gathering substitution scores per
/// row is cheaper than building the 32-letter column profile.
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
const PROFILE_MIN_ROWS: usize = 32;
/// The same threshold for the NEON table-lookup profile of standard lanes.
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
const TABLE_PROFILE_MIN_ROWS: usize = 4;

#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
#[cfg_attr(
    any(target_arch = "x86", target_arch = "x86_64"),
    target_feature(enable = "sse4.1,ssse3")
)]
#[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
unsafe fn trace_i8_core<const SEMI_GLOBAL: bool>(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
) -> NarrowTraceBatch {
    const LANES: usize = 16;
    let lanes = targets.len();
    let (band, i0, subject_start, band_offset, cols) = geometry::<LANES>(query.len(), targets);
    let delta = if SEMI_GLOBAL { 0 } else { i8::MIN };
    let zero = v8_splat(delta);
    let none = v8_splat(0);
    let mut go_lanes = [0i8; LANES];
    let mut ge_lanes = [0i8; LANES];
    let mut cbs_lanes = [0i8; LANES];
    let mut overflow_mask = 0u32;
    for lane in 0..lanes {
        let scale = targets[lane].matrix_scale.max(1);
        let go = (matrix.gap_open() + matrix.gap_extend()).saturating_mul(scale);
        let ge = matrix.gap_extend().saturating_mul(scale);
        if !(0..=63).contains(&go) || !(0..=63).contains(&ge) {
            overflow_mask |= 1 << lane;
        }
        go_lanes[lane] = go.clamp(0, 63) as i8;
        ge_lanes[lane] = ge.clamp(0, 63) as i8;
        if targets[lane].matrix.is_none() {
            cbs_lanes[lane] = -1;
        }
    }
    let go = v8_load(go_lanes);
    let ge = v8_load(ge_lanes);
    let cbs_mask = v8_load(cbs_lanes);
    let offset_masks = band_offset_masks::<i8, LANES>(band, lanes, &band_offset, -1);
    let max_band_offset = band_offset[..lanes].iter().copied().max().unwrap_or(0);
    let used_v = v8_load(std::array::from_fn(|lane| if lane < lanes { -1 } else { 0 }));
    // Row indices of the column maximum are kept in word lanes.
    let row_counter = band < i16::MAX as usize;
    let one_row = v16_splat(1);
    let active_bit = v8_splat(ACTIVE as i8);
    let gap_v_bit = v8_splat(GAP_V as i8);
    let gap_h_bit = v8_splat(GAP_H as i8);
    let open_v_bit = v8_splat(OPEN_V as i8);
    let open_h_bit = v8_splat(OPEN_H as i8);
    let saturated = v8_splat(i8::MAX);
    let mut ph = vec![zero; band];
    let mut ch = vec![zero; band];
    let mut pe = vec![zero; band + 1];
    let mut ce = vec![zero; band + 1];
    let mut trace = LaneTrace::<LANES>::new(i0, band, cols, query.len(), subject_start, lanes);
    let mut best = zero;
    let mut best_i = [0; LANES];
    let mut best_j = [0; LANES];
    let mut overflow = none;
    let mut saturation = none;
    let mut saturation_columns = [0u32; 16];
    let mut profile = [none; 32];
    let all_standard = targets.iter().all(|target| target.matrix.is_none());

    for column in 0..cols {
        // Only rows whose query position is inside the query are computed
        // (at most qlen per column, even for FULL_MATRIX bands of
        // qlen + tlen diagonals); see `live_rows`.
        let (r_lo, r_hi) = live_rows(i0, column, query.len(), band);
        clear_live_boundary(&mut ch, &mut ce, r_lo, r_hi, zero, zero);
        let mut vertical = zero;
        let mut live = [0i8; LANES];
        let mut subject_pos = [0; LANES];
        let mut subject_letter = [0usize; LANES];
        for lane in 0..lanes {
            let pos = subject_start[lane] + column as i32;
            if pos >= 0 && pos < targets[lane].subject.len() as i32 {
                live[lane] = -1;
                subject_pos[lane] = pos as usize;
                subject_letter[lane] = (targets[lane].subject[pos as usize] & LETTER_MASK) as usize;
            }
        }
        let live_v = v8_load(live);
        // The table-lookup profile of standard lanes costs about as much as
        // gathering a few cells, so it pays from a handful of rows.
        let use_profile = r_hi - r_lo >= PROFILE_MIN_ROWS
            || (cfg!(target_arch = "aarch64")
                && all_standard
                && r_hi - r_lo >= TABLE_PROFILE_MIN_ROWS);
        #[cfg(target_arch = "aarch64")]
        if use_profile && all_standard {
            let mut index = [u8::MAX; 16];
            for lane in 0..lanes {
                if live[lane] != 0 {
                    index[lane] = subject_letter[lane] as u8;
                }
            }
            profile = standard_profile_neon(matrix.matrix8(), &index);
        }
        if use_profile && !(cfg!(target_arch = "aarch64") && all_standard) {
            for (ql, entry) in profile.iter_mut().enumerate() {
                let mut row = [0i8; LANES];
                for lane in 0..lanes {
                    if live[lane] != 0 {
                        row[lane] = raw_score(&targets[lane], matrix, subject_letter[lane], ql);
                    }
                }
                *entry = v8_load(row);
            }
        }
        // Lanes that improved their best score in this column; an equal
        // score later in the same column moves the end cell down.
        let mut improved = none;
        let (trace_column, trace_stride) = trace.column_mut(column);
        let mut col_best = zero;
        let mut col_row_lo = v16_splat(0);
        let mut col_row_hi = v16_splat(0);
        let mut row_v = v16_splat(r_lo as i16);
        // As in `trace_i16_core`: no lane masks where every target lane is
        // live and inside its own band on all live rows (round 27).
        let unmasked = max_band_offset <= r_lo && live[..lanes].iter().all(|&l| l != 0);
        // One row of the recurrence; see `trace_i16_core`.
        macro_rules! rows {
            ($masked:expr) => {
                for r in r_lo..r_hi {
                    let q = i0 + column as i32 + r as i32;
                    debug_assert!(q >= 0 && (q as usize) < query.len());
                    let qpos = q as usize;
                    let qletter = (query[qpos] & LETTER_MASK) as usize;
                    let mask = if $masked {
                        v8_and(live_v, v8_load(offset_masks[r]))
                    } else {
                        used_v
                    };
                    let raw = if use_profile {
                        profile[qletter]
                    } else {
                        let mut row = [0i8; LANES];
                        for lane in 0..lanes {
                            if live[lane] != 0 {
                                row[lane] =
                                    raw_score(&targets[lane], matrix, subject_letter[lane], qletter);
                            }
                        }
                        v8_load(row)
                    };
                    let subst = if cbs.is_empty() {
                        raw
                    } else {
                        // Source adds the query bias in i16 and flags lanes
                        // whose sum leaves the signed-byte range; saturating
                        // and wrapping sums differ exactly then.
                        let bias = v8_and(v8_splat(cbs[qpos]), cbs_mask);
                        let sum = v8_adds(raw, bias);
                        overflow = v8_or(
                            overflow,
                            v8_andnot(v8_cmpeq(sum, v8_add(raw, bias)), mask),
                        );
                        sum
                    };
                    let diag = v8_adds(ph[r], subst);
                    let horizontal = pe[r + 1];
                    let mut score = v8_max(v8_max(diag, horizontal), vertical);
                    if !SEMI_GLOBAL {
                        score = v8_max(score, zero);
                    }
                    if $masked {
                        score = v8_select(mask, score, zero);
                    }
                    let open = v8_subs(score, go);
                    let next_h = v8_max(v8_subs(horizontal, ge), open);
                    let next_v = v8_max(v8_subs(vertical, ge), open);
                    ch[r] = score;
                    ce[r] = if $masked { v8_select(mask, next_h, zero) } else { next_h };
                    let previous_vertical = vertical;
                    vertical = if $masked { v8_select(mask, next_v, zero) } else { next_v };
                    let mut flags = if SEMI_GLOBAL {
                        active_bit
                    } else {
                        v8_and(v8_cmpgt(score, zero), active_bit)
                    };
                    flags = v8_set_bits(flags, v8_cmpeq(score, previous_vertical), gap_v_bit);
                    flags = v8_set_bits(flags, v8_cmpeq(score, horizontal), gap_h_bit);
                    flags = v8_set_bits(flags, v8_cmpeq(next_v, open), open_v_bit);
                    flags = v8_set_bits(flags, v8_cmpeq(next_h, open), open_h_bit);
                    if $masked {
                        flags = v8_and(flags, mask);
                    }
                    v8_store_bytes(&mut trace_column[(r - r_lo) * trace_stride..], flags);
                    // Cells outside `mask` hold `zero`.
                    col_best = v8_max(col_best, score);
                    if row_counter {
                        // Last row with the column maximum, in two word
                        // vectors (a row index does not fit a byte lane);
                        // merged into `best` once per column as in
                        // `trace_i16_core` (round 27).
                        let (eq_lo, eq_hi) = v8_widen_masks(v8_cmpeq(col_best, score));
                        col_row_lo = v16_select(eq_lo, row_v, col_row_lo);
                        col_row_hi = v16_select(eq_hi, row_v, col_row_hi);
                        row_v = v16_adds(row_v, one_row);
                    } else {
                        let better = v8_and(
                            v8_or(
                                v8_cmpgt(score, best),
                                v8_and(v8_cmpeq(score, best), improved),
                            ),
                            mask,
                        );
                        if v8_any(better) {
                            best = v8_select(better, score, best);
                            improved = v8_or(improved, better);
                            let better = v8_store(better);
                            for lane in 0..lanes {
                                if better[lane] != 0 {
                                    best_i[lane] = qpos + 1;
                                    best_j[lane] = subject_pos[lane] + 1;
                                }
                            }
                        }
                    }
                }
            };
        }
        if unmasked {
            rows!(false);
        } else {
            rows!(true);
        }
        // A cell inside the masks reached the lane maximum iff the column
        // maximum did (the other cells hold `zero`).
        saturation = v8_or(saturation, v8_and(v8_cmpeq(col_best, saturated), used_v));
        if row_counter {
            let better = v8_cmpgt(col_best, best);
            if v8_any(better) {
                best = v8_select(better, col_best, best);
                let better = v8_store(better);
                let (lo, hi) = (v16_store(col_row_lo), v16_store(col_row_hi));
                for lane in 0..lanes {
                    if better[lane] != 0 {
                        let row = if lane < 8 { lo[lane] } else { hi[lane - 8] };
                        let qpos = i0 + column as i32 + i32::from(row);
                        best_i[lane] = qpos as usize + 1;
                        best_j[lane] = subject_pos[lane] + 1;
                    }
                }
            }
        }
        if !SEMI_GLOBAL && v8_any(saturation) {
            let saturated = v8_store(saturation);
            for lane in 0..lanes {
                if saturated[lane] != 0 && saturation_columns[lane] == 0 {
                    saturation_columns[lane] = subject_pos[lane] as u32 + 1;
                }
            }
        }
        std::mem::swap(&mut ph, &mut ch);
        std::mem::swap(&mut pe, &mut ce);
    }
    let overflow = v8_store(v8_or(overflow, saturation));
    for lane in 0..lanes {
        if overflow[lane] != 0 {
            overflow_mask |= 1 << lane;
        }
    }
    let best = v8_store(best);
    let scores: Vec<i32> = best[..lanes]
        .iter()
        .map(|&x| i32::from(x) - i32::from(delta))
        .collect();
    let (results, promote) = finish_results::<SEMI_GLOBAL, LANES>(
        query,
        targets,
        matrix,
        cbs,
        &trace,
        &scores,
        &best_i,
        &best_j,
        overflow_mask,
    );
    NarrowTraceBatch {
        results,
        overflow_mask: overflow_mask | promote,
        saturation_columns,
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
#[cfg_attr(
    any(target_arch = "x86", target_arch = "x86_64"),
    target_feature(enable = "sse2")
)]
#[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
unsafe fn trace_i16_core<const SEMI_GLOBAL: bool>(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
) -> NarrowTraceBatch {
    const LANES: usize = 8;
    let lanes = targets.len();
    let (band, i0, subject_start, band_offset, cols) = geometry::<LANES>(query.len(), targets);
    let delta = if SEMI_GLOBAL { 0 } else { i16::MIN };
    let zero = v16_splat(delta);
    let none = v16_splat(0);
    let mut go_lanes = [0i16; LANES];
    let mut ge_lanes = [0i16; LANES];
    let mut cbs_lanes = [0i16; LANES];
    let mut overflow_mask = 0u32;
    for lane in 0..lanes {
        let scale = targets[lane].matrix_scale.max(1);
        let go = (matrix.gap_open() + matrix.gap_extend()).saturating_mul(scale);
        let ge = matrix.gap_extend().saturating_mul(scale);
        if !(0..=16_000).contains(&go) || !(0..=16_000).contains(&ge) {
            overflow_mask |= 1 << lane;
        }
        go_lanes[lane] = go.clamp(0, 16_000) as i16;
        ge_lanes[lane] = ge.clamp(0, 16_000) as i16;
        if targets[lane].matrix.is_none() {
            cbs_lanes[lane] = -1;
        }
    }
    let go = v16_load(go_lanes);
    let ge = v16_load(ge_lanes);
    let cbs_mask = v16_load(cbs_lanes);
    let offset_masks = band_offset_masks::<i16, LANES>(band, lanes, &band_offset, -1);
    let max_band_offset = band_offset[..lanes].iter().copied().max().unwrap_or(0);
    let used_v = v16_load(std::array::from_fn(|lane| if lane < lanes { -1 } else { 0 }));
    let active_bit = v16_splat(i16::from(ACTIVE));
    let gap_v_bit = v16_splat(i16::from(GAP_V));
    let gap_h_bit = v16_splat(i16::from(GAP_H));
    let open_v_bit = v16_splat(i16::from(OPEN_V));
    let open_h_bit = v16_splat(i16::from(OPEN_H));
    let saturated = v16_splat(i16::MAX);
    let row_counter = band < i16::MAX as usize;
    let one_row = v16_splat(1);
    let consts = I16Consts {
        zero,
        go,
        ge,
        cbs_mask,
        active_bit,
        gap_v_bit,
        gap_h_bit,
        open_v_bit,
        open_h_bit,
        one_row,
    };
    let mut ph = vec![zero; band];
    let mut ch = vec![zero; band];
    let mut pe = vec![zero; band + 1];
    let mut ce = vec![zero; band + 1];
    let mut trace = LaneTrace::<LANES>::new(i0, band, cols, query.len(), subject_start, lanes);
    let mut best = zero;
    let mut best_i = [0; LANES];
    let mut best_j = [0; LANES];
    let overflow = none;
    let mut saturation = none;
    let mut saturation_columns = [0u32; 16];
    let mut profile = [none; 32];
    let all_standard = targets.iter().all(|target| target.matrix.is_none());

    for column in 0..cols {
        // Only rows whose query position is inside the query are computed
        // (at most qlen per column, even for FULL_MATRIX bands of
        // qlen + tlen diagonals); see `live_rows`.
        let (r_lo, r_hi) = live_rows(i0, column, query.len(), band);
        clear_live_boundary(&mut ch, &mut ce, r_lo, r_hi, zero, zero);
        let mut vertical = zero;
        let mut live = [0i16; LANES];
        let mut subject_pos = [0; LANES];
        let mut subject_letter = [0usize; LANES];
        for lane in 0..lanes {
            let pos = subject_start[lane] + column as i32;
            if pos >= 0 && pos < targets[lane].subject.len() as i32 {
                live[lane] = -1;
                subject_pos[lane] = pos as usize;
                subject_letter[lane] = (targets[lane].subject[pos as usize] & LETTER_MASK) as usize;
            }
        }
        let live_v = v16_load(live);
        // The table-lookup profile of standard lanes costs about as much as
        // gathering a few cells, so it pays from a handful of rows.
        let use_profile = r_hi - r_lo >= PROFILE_MIN_ROWS
            || (cfg!(target_arch = "aarch64")
                && all_standard
                && r_hi - r_lo >= TABLE_PROFILE_MIN_ROWS);
        #[cfg(target_arch = "aarch64")]
        if use_profile && all_standard {
            let mut index = [u8::MAX; 16];
            for lane in 0..lanes {
                if live[lane] != 0 {
                    index[lane] = subject_letter[lane] as u8;
                }
            }
            let bytes = standard_profile_neon(matrix.matrix8(), &index);
            for (entry, row) in profile.iter_mut().zip(bytes) {
                *entry = arch::vmovl_s8(arch::vget_low_s8(row));
            }
        }
        if use_profile && !(cfg!(target_arch = "aarch64") && all_standard) {
            for (ql, entry) in profile.iter_mut().enumerate() {
                let mut row = [0i16; LANES];
                for lane in 0..lanes {
                    if live[lane] != 0 {
                        row[lane] = i16::from(raw_score(
                            &targets[lane],
                            matrix,
                            subject_letter[lane],
                            ql,
                        ));
                    }
                }
                *entry = v16_load(row);
            }
        }
        let mut improved = none;
        let (trace_column, trace_stride) = trace.column_mut(column);
        // Column maximum and its last row (`VectorRowCounter`), merged into
        // `best` once per column: the same end cell as the per-cell rule
        // (strictly better, or tied in the column that improved), without
        // a branch per cell (round 25, PM-4). Row indices must fit a lane.
        let mut col_best = zero;
        let mut col_row = none;
        let mut row_v = v16_splat(r_lo as i16);
        // Every target lane is live in this column and inside its own band
        // on all live rows: the lane masks are all ones there, so the rows
        // run without them (round 27). Lanes without a target compute values
        // that are never read (their results, saturation and trace flags are
        // ignored, and any later masked column holds them at `zero` again).
        let unmasked =
            row_counter && max_band_offset <= r_lo && live[..lanes].iter().all(|&l| l != 0);
        // One row of the recurrence. `$masked`: hold the cells of lanes
        // outside `mask` at `zero`. Every row in `[r_lo, r_hi)` has its
        // query position inside the query (`live_rows`).
        macro_rules! rows {
            ($masked:expr) => {
                for r in r_lo..r_hi {
                    let q = i0 + column as i32 + r as i32;
                    debug_assert!(q >= 0 && (q as usize) < query.len());
                    let qpos = q as usize;
                    let qletter = (query[qpos] & LETTER_MASK) as usize;
                    let mask = if $masked {
                        v16_and(live_v, v16_load(offset_masks[r]))
                    } else {
                        none
                    };
                    let raw = if use_profile {
                        profile[qletter]
                    } else {
                        let mut row = [0i16; LANES];
                        for lane in 0..lanes {
                            if live[lane] != 0 {
                                row[lane] = i16::from(raw_score(
                                    &targets[lane],
                                    matrix,
                                    subject_letter[lane],
                                    qletter,
                                ));
                            }
                        }
                        v16_load(row)
                    };
                    // An i8 score plus an i8 bias cannot leave the i16 range.
                    let subst = if cbs.is_empty() {
                        raw
                    } else {
                        v16_adds(raw, v16_and(v16_splat(i16::from(cbs[qpos])), cbs_mask))
                    };
                    let diag = v16_adds(ph[r], subst);
                    let horizontal = pe[r + 1];
                    let mut score = v16_max(v16_max(diag, horizontal), vertical);
                    if !SEMI_GLOBAL {
                        score = v16_max(score, zero);
                    }
                    if $masked {
                        score = v16_select(mask, score, zero);
                    }
                    let open = v16_subs(score, go);
                    let next_h = v16_max(v16_subs(horizontal, ge), open);
                    let next_v = v16_max(v16_subs(vertical, ge), open);
                    ch[r] = score;
                    ce[r] = if $masked { v16_select(mask, next_h, zero) } else { next_h };
                    let mut flags = if SEMI_GLOBAL {
                        active_bit
                    } else {
                        v16_and(v16_cmpgt(score, zero), active_bit)
                    };
                    flags = v16_set_bits(flags, v16_cmpeq(score, vertical), gap_v_bit);
                    flags = v16_set_bits(flags, v16_cmpeq(score, horizontal), gap_h_bit);
                    flags = v16_set_bits(flags, v16_cmpeq(next_v, open), open_v_bit);
                    flags = v16_set_bits(flags, v16_cmpeq(next_h, open), open_h_bit);
                    if $masked {
                        flags = v16_and(flags, mask);
                    }
                    v16_store_bytes(&mut trace_column[(r - r_lo) * trace_stride..], flags);
                    if row_counter {
                        // Cells outside `mask` hold `zero`, which never
                        // exceeds `best`.
                        col_best = v16_max(col_best, score);
                        col_row = v16_select(v16_cmpeq(col_best, score), row_v, col_row);
                        row_v = v16_adds(row_v, one_row);
                    } else {
                        saturation =
                            v16_or(saturation, v16_and(v16_cmpeq(score, saturated), mask));
                        let better = v16_and(
                            v16_or(
                                v16_cmpgt(score, best),
                                v16_and(v16_cmpeq(score, best), improved),
                            ),
                            mask,
                        );
                        if v16_any(better) {
                            best = v16_select(better, score, best);
                            improved = v16_or(improved, better);
                            let better = v16_store(better);
                            for lane in 0..lanes {
                                if better[lane] != 0 {
                                    best_i[lane] = qpos + 1;
                                    best_j[lane] = subject_pos[lane] + 1;
                                }
                            }
                        }
                    }
                    vertical = if $masked { v16_select(mask, next_v, zero) } else { next_v };
                }
            };
        }
        if unmasked && use_profile {
            // The common case as a separate small loop: everything it needs
            // stays in registers.
            let q0 = (i0 + column as i32 + r_lo as i32) as usize;
            let q1 = q0 + (r_hi - r_lo);
            let column_cbs = if cbs.is_empty() { &[][..] } else { &cbs[q0..q1] };
            let rows = UnmaskedRows {
                query: &query[q0..q1],
                cbs: column_cbs,
                ph: &ph[r_lo..r_hi],
                pe: &pe[r_lo + 1..r_hi + 1],
                trace: trace_column,
                stride: trace_stride,
                first_row: r_lo as i16,
            };
            let (ch, ce) = (&mut ch[r_lo..r_hi], &mut ce[r_lo..r_hi]);
            (col_best, col_row) = if cbs.is_empty() {
                rows_i16_unmasked::<SEMI_GLOBAL, false>(&consts, &profile, rows, ch, ce)
            } else {
                rows_i16_unmasked::<SEMI_GLOBAL, true>(&consts, &profile, rows, ch, ce)
            };
        } else if unmasked {
            rows!(false);
        } else {
            rows!(true);
        }
        if row_counter {
            // A cell inside the masks reached the lane maximum iff the
            // column maximum did (the other cells hold `zero`).
            saturation = v16_or(saturation, v16_and(v16_cmpeq(col_best, saturated), used_v));
        }
        if row_counter {
            let better = v16_cmpgt(col_best, best);
            if v16_any(better) {
                best = v16_select(better, col_best, best);
                let better = v16_store(better);
                let rows = v16_store(col_row);
                for lane in 0..lanes {
                    if better[lane] != 0 {
                        let qpos = i0 + column as i32 + i32::from(rows[lane]);
                        best_i[lane] = qpos as usize + 1;
                        best_j[lane] = subject_pos[lane] + 1;
                    }
                }
            }
        }
        if !SEMI_GLOBAL && v16_any(saturation) {
            let saturated = v16_store(saturation);
            for lane in 0..lanes {
                if saturated[lane] != 0 && saturation_columns[lane] == 0 {
                    saturation_columns[lane] = subject_pos[lane] as u32 + 1;
                }
            }
        }
        std::mem::swap(&mut ph, &mut ch);
        std::mem::swap(&mut pe, &mut ce);
    }
    let overflow = v16_store(v16_or(overflow, saturation));
    for lane in 0..lanes {
        if overflow[lane] != 0 {
            overflow_mask |= 1 << lane;
        }
    }
    let best = v16_store(best);
    let scores: Vec<i32> = best[..lanes]
        .iter()
        .map(|&x| i32::from(x) - i32::from(delta))
        .collect();
    let (results, promote) = finish_results::<SEMI_GLOBAL, LANES>(
        query,
        targets,
        matrix,
        cbs,
        &trace,
        &scores,
        &best_i,
        &best_j,
        overflow_mask,
    );
    NarrowTraceBatch {
        results,
        overflow_mask: overflow_mask | promote,
        saturation_columns,
    }
}

/// Loop-invariant vectors of [`trace_i16_core`].
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
#[derive(Clone, Copy)]
struct I16Consts {
    zero: V16,
    go: V16,
    ge: V16,
    cbs_mask: V16,
    active_bit: V16,
    gap_v_bit: V16,
    gap_h_bit: V16,
    open_v_bit: V16,
    open_h_bit: V16,
    one_row: V16,
}

/// The rows `[r_lo, r_hi)` of one column of [`trace_i16_core`], all inside
/// the query: their query letters and biases, the previous column's score
/// cells `ph[r]` and horizontal gap cells `pe[r + 1]`, and the column's trace
/// bytes (row `k` at `k * stride`).
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
struct UnmaskedRows<'a> {
    query: &'a [Letter],
    cbs: &'a [i8],
    ph: &'a [V16],
    pe: &'a [V16],
    trace: &'a mut [u8],
    stride: usize,
    first_row: i16,
}

/// The rows of a column of [`trace_i16_core`] in which every lane mask is all
/// ones (see `unmasked` there), with the profile: the same cells, trace flags
/// and row-counter column maximum as its masked row loop with an all-ones
/// mask. Returns the column maximum and its last row (band row index).
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
#[cfg_attr(
    any(target_arch = "x86", target_arch = "x86_64"),
    target_feature(enable = "sse2")
)]
#[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
unsafe fn rows_i16_unmasked<const SEMI_GLOBAL: bool, const CBS: bool>(
    k: &I16Consts,
    profile: &[V16; 32],
    rows: UnmaskedRows<'_>,
    ch: &mut [V16],
    ce: &mut [V16],
) -> (V16, V16) {
    let k = *k;
    let n = rows.query.len();
    let (ph, pe) = (&rows.ph[..n], &rows.pe[..n]);
    let (ch, ce) = (&mut ch[..n], &mut ce[..n]);
    let cbs = if CBS { &rows.cbs[..n] } else { &[][..] };
    let (trace, stride) = (rows.trace, rows.stride);
    let mut vertical = k.zero;
    let mut col_best = k.zero;
    let mut col_row = v16_splat(0);
    let mut row_v = v16_splat(rows.first_row);
    for i in 0..n {
        let raw = profile[(rows.query[i] & LETTER_MASK) as usize];
        // An i8 score plus an i8 bias cannot leave the i16 range.
        let subst = if CBS {
            v16_adds(raw, v16_and(v16_splat(i16::from(cbs[i])), k.cbs_mask))
        } else {
            raw
        };
        let diag = v16_adds(ph[i], subst);
        let horizontal = pe[i];
        let mut score = v16_max(v16_max(diag, horizontal), vertical);
        if !SEMI_GLOBAL {
            score = v16_max(score, k.zero);
        }
        let open = v16_subs(score, k.go);
        let next_h = v16_max(v16_subs(horizontal, k.ge), open);
        let next_v = v16_max(v16_subs(vertical, k.ge), open);
        ch[i] = score;
        ce[i] = next_h;
        let mut flags = if SEMI_GLOBAL {
            k.active_bit
        } else {
            v16_and(v16_cmpgt(score, k.zero), k.active_bit)
        };
        flags = v16_set_bits(flags, v16_cmpeq(score, vertical), k.gap_v_bit);
        flags = v16_set_bits(flags, v16_cmpeq(score, horizontal), k.gap_h_bit);
        flags = v16_set_bits(flags, v16_cmpeq(next_v, open), k.open_v_bit);
        flags = v16_set_bits(flags, v16_cmpeq(next_h, open), k.open_h_bit);
        v16_store_bytes(&mut trace[i * stride..], flags);
        col_best = v16_max(col_best, score);
        col_row = v16_select(v16_cmpeq(col_best, score), row_v, col_row);
        row_v = v16_adds(row_v, k.one_row);
        vertical = next_v;
    }
    (col_best, col_row)
}

/// Trace column stride. A column holds at most `min(band, qlen)` live cells
/// (indexed from the column's first live query position), so FULL_MATRIX
/// bands of qlen + tlen diagonals need only qlen rows per column, as upstream.
pub(crate) fn trace_rows(t: &TraceTarget<'_>, query_len: usize) -> usize {
    ((t.d_end - t.d_begin).max(0) as usize).min(query_len) + 2
}

/// Rows `r` of the common band whose query position `i0 + col + r` lies in
/// `[0, query_len)`. Other rows are masked out and never written.
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
pub(crate) fn live_rows(i0: i32, col: usize, query_len: usize, band: usize) -> (usize, usize) {
    let base = i64::from(i0) + col as i64;
    let lo = (-base).clamp(0, band as i64);
    let hi = (query_len as i64 - base).clamp(lo, band as i64);
    (lo as usize, hi as usize)
}

/// Clear what `clear_rows` clears that the next column can read, for a
/// column that writes every H/E row of `[lo, hi)` with `[lo, hi) =
/// live_rows(..)`: the next column's live rows lie in `[lo - 1, hi)`, so it
/// reads H rows `[lo - 1, hi)` and E rows `[lo, hi]`; outside the written
/// range those are H row `lo - 1` and E row `hi`. The boundary cells `lo - 1`
/// and `hi` of both columns are cleared, as `clear_rows` leaves them; the
/// rows in between are overwritten anyway (round 25, PM-4: the full fill was
/// a sixth of recluster's time).
#[inline(always)]
pub(crate) fn clear_live_boundary<T: Copy>(
    h: &mut [T],
    e: &mut [T],
    lo: usize,
    hi: usize,
    hz: T,
    ez: T,
) {
    if lo > 0 {
        if let Some(x) = h.get_mut(lo - 1) {
            *x = hz;
        }
        if let Some(x) = e.get_mut(lo - 1) {
            *x = ez;
        }
    }
    if let Some(x) = h.get_mut(hi) {
        *x = hz;
    }
    if let Some(x) = e.get_mut(hi) {
        *x = ez;
    }
}

/// Equivalent of clearing the whole H/E columns before computing rows
/// `[lo, hi)`: the next column only reads H rows `[lo - 1, hi)` and E rows
/// `[lo, hi]`, so clearing the two boundary cells around the computed range is
/// enough (older entries outside it are never read again).
pub(crate) fn clear_rows<T: Copy>(h: &mut [T], e: &mut [T], lo: usize, hi: usize, hz: T, ez: T) {
    let from = lo.saturating_sub(1);
    let h_to = (hi + 1).min(h.len());
    if from < h_to {
        h[from..h_to].fill(hz);
    }
    let e_to = (hi + 1).min(e.len());
    if from < e_to {
        e[from..e_to].fill(ez);
    }
}

/// Traceback stopping rule and its failure handling, shared by the narrow
/// SWIPE traceback kernels (portable and AVX2).
///
/// Upstream walks back while `score < end_score` and throws "Traceback
/// error." when it stops at any other score. That rule is only exact for local
/// alignment. Semi-global (`--ext global`) cells are not clamped at 0:
/// - the path can have a prefix with a negative total, so the suffix sum
///   overshoots the end score before the path origin. The walks here stop at
///   the first point where the sum equals the end score instead, which is the
///   same point whenever upstream succeeds, and otherwise continue towards the
///   origin;
/// - the narrow tiers saturate at their minimum, so a path through very
///   negative cells is scored too high and no point of the walk reproduces the
///   end score. Such a lane is promoted to the next score width (like a lane
///   that saturates at the maximum) instead of failing the whole run.
///
/// Returns whether the lane must be promoted. For local alignment a mismatch
/// is an internal inconsistency and is reported as upstream reports it.
pub(crate) fn traceback_needs_promotion<const SEMI_GLOBAL: bool>(
    traceback_score: i32,
    end_score: i32,
) -> bool {
    if traceback_score == end_score {
        return false;
    }
    if SEMI_GLOBAL {
        return true;
    }
    panic!("Traceback error.");
}

/// Semi-global leading gap (round 9). The DP gives the cells on the edges of
/// the computed region a zero gap boundary: the first row of every column
/// and the first row of a lane's own band start with a zero vertical gap,
/// the top row of the band and the first column with a zero horizontal gap.
/// A path can therefore begin with a gap that runs out of the region without
/// ever being opened: its `n` letters cost `(n - 1) * gap_extend` and no
/// opening. The traceback walk recognises it when the gap reaches a cell
/// outside the region (`flags_after == 0`: matrix edge, outside the band,
/// below the lane's band or before its subject) and the score walked so far
/// matches that cost; the alignment then starts after the gap (it is not
/// part of the transcript). Upstream counts the gap as opened and stops with
/// "Traceback error."; before round 9 the port promoted such lanes to the
/// 32-bit tier, which is always local and so reported a local alignment with
/// a different score. Round 9 kept the end score, which is `(n - 1) *
/// gap_extend` lower than the printed alignment's; since round 10 the walk
/// reports the printed alignment's score (`traceback_score`), and
/// semi-global score-only requests run the traceback tiers so every output
/// field set reports that score (`swipe`, AUDIT_DECISIONS.md round 10).
#[inline]
pub(crate) fn semi_global_boundary_gap<const SEMI_GLOBAL: bool>(
    flags_after: u8,
    n: i32,
    gap_extend: i32,
    traceback_score: i32,
    end_score: i32,
) -> bool {
    SEMI_GLOBAL && flags_after == 0 && traceback_score == end_score + (n - 1) * gap_extend
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
fn finish_results<const SEMI_GLOBAL: bool, const LANES: usize>(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    trace: &impl TraceFlags,
    scores: &[i32],
    best_i: &[usize; LANES],
    best_j: &[usize; LANES],
    overflow_mask: u32,
) -> (Vec<SwResult>, u32) {
    let mut promote = 0u32;
    let results = targets
        .iter()
        .enumerate()
        .map(|(lane, target)| {
            // Upstream never traceback-decodes a saturated narrow lane. The
            // lane is promoted and recomputed at the next score width.
            if scores[lane] == 0 || overflow_mask & (1 << lane) != 0 {
                return SwResult::default();
            }
            let at = |i: usize, j: usize| trace.flags(lane, target.subject.len(), i, j);
            let (mut i, mut j) = (best_i[lane], best_j[lane]);
            let mut out = SwResult {
                score: scores[lane],
                query_end: i as i32,
                subject_end: j as i32,
                ..Default::default()
            };
            let mut operations = Vec::new();
            let scale = target.matrix_scale.max(1);
            let gap_open = matrix.gap_open() * scale;
            let gap_extend = matrix.gap_extend() * scale;
            let mut traceback_score = 0i32;
            let mut boundary_gap = false;
            while i > 0 && j > 0 && (!SEMI_GLOBAL || traceback_score != scores[lane]) {
                let flags = at(i, j);
                if !SEMI_GLOBAL && flags & ACTIVE == 0 {
                    break;
                }
                if flags & GAP_V != 0 {
                    let mut n = 0;
                    loop {
                        n += 1;
                        i -= 1;
                        if i == 0
                            || at(i, j) & OPEN_V != 0
                            || (SEMI_GLOBAL && at(i, j) == 0)
                        {
                            break;
                        }
                    }
                    if semi_global_boundary_gap::<SEMI_GLOBAL>(
                        at(i, j),
                        n,
                        gap_extend,
                        traceback_score,
                        scores[lane],
                    ) {
                        i += n as usize;
                        boundary_gap = true;
                        break;
                    }
                    operations.push((EditOperation::Insertion, n));
                    out.gap_openings += 1;
                    out.gaps += n;
                    out.length += n;
                    traceback_score -= gap_open + n * gap_extend;
                } else if flags & GAP_H != 0 {
                    let mut n = 0;
                    loop {
                        n += 1;
                        j -= 1;
                        if j == 0
                            || at(i, j) & OPEN_H != 0
                            || (SEMI_GLOBAL && at(i, j) == 0)
                        {
                            break;
                        }
                    }
                    if semi_global_boundary_gap::<SEMI_GLOBAL>(
                        at(i, j),
                        n,
                        gap_extend,
                        traceback_score,
                        scores[lane],
                    ) {
                        j += n as usize;
                        boundary_gap = true;
                        break;
                    }
                    operations.push((EditOperation::Deletion, n));
                    out.gap_openings += 1;
                    out.gaps += n;
                    out.length += n;
                    traceback_score -= gap_open + n * gap_extend;
                } else {
                    let qpos = i - 1;
                    let spos = j - 1;
                    let ql = query[qpos];
                    let sl = target.subject[spos];
                    traceback_score += if let Some(adjusted) = target.matrix {
                        adjusted.scores
                            [(sl & LETTER_MASK) as usize * 32 + (ql & LETTER_MASK) as usize]
                            as i32
                    } else {
                        matrix.score(ql & LETTER_MASK, sl & LETTER_MASK)
                            + cbs.get(qpos).copied().unwrap_or(0) as i32
                    };
                    if query[i - 1] & LETTER_MASK == target.subject[j - 1] & LETTER_MASK {
                        operations.push((EditOperation::Match, 1));
                        out.identities += 1;
                    } else {
                        operations.push((EditOperation::Substitution, 1));
                        out.mismatches += 1;
                    }
                    out.length += 1;
                    i -= 1;
                    j -= 1;
                }
            }
            if !boundary_gap
                && traceback_needs_promotion::<SEMI_GLOBAL>(traceback_score, scores[lane])
            {
                promote |= 1 << lane;
                return SwResult::default();
            }
            if boundary_gap {
                // Report the score of the printed alignment (round 10
                // R10-RR-2); see semi_global_boundary_gap.
                out.score = traceback_score;
            }
            out.query_begin = i as i32;
            out.subject_begin = j as i32;
            operations.reverse();
            out.operations = operations;
            out
        })
        .collect();
    (results, promote)
}

/// Byte budget of the full trace of the 32-bit semi-global tier (one byte
/// per computed cell, so about 32 MiB per worker thread). Larger traces take
/// the checkpointed trace (`CheckpointTrace`), which gives the same result in
/// O(min(qlen, band) * sqrt(columns)) memory for one more pass over the DP
/// (round 12, R12-RV-5), unless the full trace is not larger than the
/// checkpointed one (round 13, R13-RV-1).
pub const SEMI_GLOBAL_I32_TRACE_CELLS: usize = 1 << 25;

/// Semi-global (`--ext global`) traceback of one target in 32-bit cells
/// (round 11, R11-RV-1). The recurrence, the boundary handling, the best-cell
/// tie rule, the trace flags and the walk (`finish_results`) are those of the
/// narrow semi-global tiers (`trace_i16_core::<true>` run on the target
/// alone), without their saturation: wherever the 16-bit tier does not
/// saturate, this gives its result exactly, and otherwise the value the 16-bit
/// tier would give with wider cells. Upstream's 32-bit tier (and the port's
/// `banded_sw_table_range`) is always local (`saturate(int32)` floors at 0),
/// so a semi-global target that reached it (DP above `max_swipe_dp` with
/// traceback fields, or a promoted narrow lane) was aligned locally and its
/// score depended on the output fields.
///
/// Memory: up to `SEMI_GLOBAL_I32_TRACE_CELLS` computed cells, one trace byte
/// per cell plus O(band) cell vectors. Above that the trace is checkpointed
/// (round 12, R12-RV-5): the forward pass keeps the H/E column vectors at
/// the start of every block of about `sqrt(8 * columns)` columns (only the
/// rows the block's first column reads), and the walk recomputes the trace
/// of one block at a time from its checkpoint. The flags, hence the result,
/// are identical; memory is O(min(qlen, band) * sqrt(columns)) plus the
/// O(band) cell vectors, and the time about one more DP pass.
///
/// Returns `None` when the walk cannot reproduce the end score (the narrow
/// tiers promote such a lane; there is no wider tier, so the caller falls
/// back to the local recurrence, as before round 11).
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
pub fn trace_semi_global_i32(
    query: &[Letter],
    target: &TraceTarget<'_>,
    matrix: &ScoreMatrix,
    cbs: &[i8],
) -> Option<SwResult> {
    trace_semi_global_i32_budget(query, target, matrix, cbs, SEMI_GLOBAL_I32_TRACE_CELLS)
}

/// `trace_semi_global_i32` with an explicit full-trace budget in bytes. The
/// full trace is kept when it fits the budget or when it is not larger than
/// the checkpointed trace would be (round 13, R13-RV-1).
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
pub(crate) fn trace_semi_global_i32_budget(
    query: &[Letter],
    target: &TraceTarget<'_>,
    matrix: &ScoreMatrix,
    cbs: &[i8],
    cell_budget: usize,
) -> Option<SwResult> {
    trace_semi_global_i32_impl(query, target, matrix, cbs, cell_budget, false)
}

/// `trace_semi_global_i32` always taking the checkpointed trace (tests).
#[cfg(all(test, any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
pub(crate) fn trace_semi_global_i32_checkpointed(
    query: &[Letter],
    target: &TraceTarget<'_>,
    matrix: &ScoreMatrix,
    cbs: &[i8],
) -> Option<SwResult> {
    trace_semi_global_i32_impl(query, target, matrix, cbs, 0, true)
}

/// Block length of the checkpointed trace: about `sqrt(8 * cols)` columns,
/// which balances the checkpoints (8 bytes per live row, one per block)
/// against the trace of one block (1 byte per live cell).
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
fn checkpoint_block_cols(cols: usize) -> usize {
    ((8.0 * cols as f64).sqrt().ceil() as usize).clamp(1, cols.max(1))
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
fn trace_semi_global_i32_impl(
    query: &[Letter],
    target: &TraceTarget<'_>,
    matrix: &ScoreMatrix,
    cbs: &[i8],
    cell_budget: usize,
    force_checkpoint: bool,
) -> Option<SwResult> {
    const LANES: usize = 1;
    let targets = std::slice::from_ref(target);
    if !valid(query, targets, cbs, LANES) {
        return None;
    }
    let (band, i0, subject_start, _band_offset, cols) = geometry::<LANES>(query.len(), targets);
    let scale = target.matrix_scale.max(1);
    let dp = SemiGlobalI32 {
        query,
        target,
        matrix,
        cbs,
        use_cbs: !cbs.is_empty() && target.matrix.is_none(),
        go: (matrix.gap_open() + matrix.gap_extend()).saturating_mul(scale),
        ge: matrix.gap_extend().saturating_mul(scale),
        i0,
        band,
        subject_start: subject_start[0],
    };
    // Actual bytes of both traces (the four O(band) cell vectors are common
    // to both). Full: one flag byte per live cell plus a column offset per
    // column. Checkpointed: per block, the H and E entries its first column
    // reads (`CheckpointTrace::save`, 8 bytes per live row), plus the trace
    // and column offsets of one block.
    let block_cols = checkpoint_block_cols(cols);
    let usize_bytes = std::mem::size_of::<usize>();
    let mut cells = 0usize;
    let mut checkpoint_bytes = 0usize;
    let mut block_cells = 0usize;
    let mut max_block_cells = 0usize;
    for column in 0..cols {
        let (lo, hi) = live_rows(i0, column, query.len(), band);
        if column % block_cols == 0 {
            checkpoint_bytes += 2 * std::mem::size_of::<i32>() * (hi - lo) + 3 * usize_bytes;
            block_cells = 0;
        }
        cells += hi - lo;
        block_cells += hi - lo;
        max_block_cells = max_block_cells.max(block_cells);
    }
    let full_bytes = cells + usize_bytes * (cols + 1);
    checkpoint_bytes += max_block_cells + usize_bytes * (block_cols + 1);
    let use_full = !force_checkpoint && (full_bytes <= cell_budget || full_bytes <= checkpoint_bytes);
    let mut ph = vec![0i32; band];
    let mut ch = vec![0i32; band];
    let mut pe = vec![0i32; band + 1];
    let mut ce = vec![0i32; band + 1];
    let mut best = SemiGlobalBest::default();
    let (mut results, promote) = if use_full {
        let mut trace =
            LaneTrace::<LANES>::new(i0, band, cols, query.len(), subject_start, LANES);
        for column in 0..cols {
            let flags = &mut trace.data[trace.col_off[column]..trace.col_off[column + 1]];
            dp.column(column, &ph, &pe, &mut ch, &mut ce, Some(flags), Some(&mut best));
            std::mem::swap(&mut ph, &mut ch);
            std::mem::swap(&mut pe, &mut ce);
        }
        finish_results::<true, LANES>(
            query, targets, matrix, cbs, &trace, &[best.score], &[best.i], &[best.j], 0,
        )
    } else {
        let mut checkpoints = Checkpoints {
            data: Vec::new(),
            index: Vec::with_capacity(cols.div_ceil(block_cols)),
        };
        for column in 0..cols {
            if column % block_cols == 0 {
                checkpoints.save(&dp, column, &ph, &pe);
            }
            dp.column(column, &ph, &pe, &mut ch, &mut ce, None, Some(&mut best));
            std::mem::swap(&mut ph, &mut ch);
            std::mem::swap(&mut pe, &mut ce);
        }
        drop((ph, ch, pe, ce));
        let trace = CheckpointTrace {
            dp: &dp,
            cols,
            block_cols,
            checkpoints,
            block: std::cell::RefCell::new(CheckpointBlock {
                block: usize::MAX,
                data: Vec::new(),
                col_off: Vec::with_capacity(block_cols + 1),
                h: [vec![0i32; band], vec![0i32; band]],
                e: [vec![0i32; band + 1], vec![0i32; band + 1]],
            }),
        };
        finish_results::<true, LANES>(
            query, targets, matrix, cbs, &trace, &[best.score], &[best.i], &[best.j], 0,
        )
    };
    (promote == 0).then(|| results.pop().unwrap_or_default())
}

/// Best cell of the 32-bit semi-global recurrence (1-based end coordinates).
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
#[derive(Default)]
struct SemiGlobalBest {
    score: i32,
    i: usize,
    j: usize,
}

/// One target's 32-bit semi-global recurrence (`trace_semi_global_i32`).
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
struct SemiGlobalI32<'a, 't> {
    query: &'a [Letter],
    target: &'a TraceTarget<'t>,
    matrix: &'a ScoreMatrix,
    cbs: &'a [i8],
    use_cbs: bool,
    go: i32,
    ge: i32,
    i0: i32,
    band: usize,
    subject_start: i32,
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
impl SemiGlobalI32<'_, '_> {
    /// Computes `column` from the previous column's H (`ph`) and horizontal
    /// gap (`pe`) vectors into `ch`/`ce`. `flags`, when given, receives the
    /// trace flags of the column's live rows; `best`, when given, is updated
    /// with the narrow tiers' tie rule (a later row of the same column wins a
    /// tie once the column has improved the best score).
    #[inline]
    fn column(
        &self,
        column: usize,
        ph: &[i32],
        pe: &[i32],
        ch: &mut [i32],
        ce: &mut [i32],
        mut flags: Option<&mut [u8]>,
        mut best: Option<&mut SemiGlobalBest>,
    ) {
        let qlen = self.query.len() as i32;
        let (r_lo, r_hi) = live_rows(self.i0, column, self.query.len(), self.band);
        clear_live_boundary(ch, ce, r_lo, r_hi, 0, 0);
        let pos = self.subject_start + column as i32;
        if pos < 0 || pos >= self.target.subject.len() as i32 {
            // Dead lane: every cell is held at zero and stores no flags.
            for r in r_lo..r_hi {
                ch[r] = 0;
                ce[r] = 0;
            }
            if let Some(flags) = flags {
                flags.fill(0);
            }
            return;
        }
        let sl = (self.target.subject[pos as usize] & LETTER_MASK) as usize;
        let mut vertical = 0i32;
        let mut improved = false;
        for r in r_lo..r_hi {
            let q = self.i0 + column as i32 + r as i32;
            if q < 0 || q >= qlen {
                vertical = 0;
                if let Some(flags) = flags.as_deref_mut() {
                    flags[r - r_lo] = 0;
                }
                continue;
            }
            let qpos = q as usize;
            let ql = (self.query[qpos] & LETTER_MASK) as usize;
            let mut subst = i32::from(raw_score(self.target, self.matrix, sl, ql));
            if self.use_cbs {
                subst += i32::from(self.cbs[qpos]);
            }
            let diag = ph[r].saturating_add(subst);
            let horizontal = pe[r + 1];
            let score = diag.max(horizontal).max(vertical);
            let open = score.saturating_sub(self.go);
            let next_h = horizontal.saturating_sub(self.ge).max(open);
            let next_v = vertical.saturating_sub(self.ge).max(open);
            ch[r] = score;
            ce[r] = next_h;
            if let Some(flags) = flags.as_deref_mut() {
                flags[r - r_lo] = ACTIVE
                    | u8::from(score == vertical) * GAP_V
                    | u8::from(score == horizontal) * GAP_H
                    | u8::from(next_v == open) * OPEN_V
                    | u8::from(next_h == open) * OPEN_H;
            }
            if let Some(best) = best.as_deref_mut() {
                if score > best.score || (score == best.score && improved) {
                    best.score = score;
                    improved = true;
                    best.i = qpos + 1;
                    best.j = pos as usize + 1;
                }
            }
            vertical = next_v;
        }
    }
}

/// Checkpointed trace of the 32-bit semi-global tier (round 12, R12-RV-5):
/// the H/E vectors entering every `block_cols`-th column, and the trace of
/// one block of columns, recomputed from its checkpoint when the walk reads
/// a cell of another block. The walk moves towards lower columns, so each
/// block is normally recomputed once.
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
struct CheckpointTrace<'d, 'a, 't> {
    dp: &'d SemiGlobalI32<'a, 't>,
    cols: usize,
    block_cols: usize,
    checkpoints: Checkpoints,
    block: std::cell::RefCell<CheckpointBlock>,
}

/// The H/E state entering each block's first column, restricted to the
/// entries that column reads (round 13, R13-RV-1): `column` reads `ph[r]`
/// and `pe[r + 1]` for its live rows `r` in `[lo, hi)` only, so a checkpoint
/// stores `ph[lo..hi]` and `pe[lo + 1..hi + 1]` (8 bytes per live row instead
/// of 8 bytes per band row). The other entries of the restored vectors keep
/// stale values that are never read, the argument `clear_rows` relies on.
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
struct Checkpoints {
    data: Vec<i32>,
    /// (offset into `data`, first live row `lo`, live row count)
    index: Vec<(usize, usize, usize)>,
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
impl Checkpoints {
    fn save(&mut self, dp: &SemiGlobalI32<'_, '_>, column: usize, ph: &[i32], pe: &[i32]) {
        let (lo, hi) = live_rows(dp.i0, column, dp.query.len(), dp.band);
        self.index.push((self.data.len(), lo, hi - lo));
        self.data.extend_from_slice(&ph[lo..hi]);
        self.data.extend_from_slice(&pe[lo + 1..hi + 1]);
    }

    fn restore(&self, block: usize, ph: &mut [i32], pe: &mut [i32]) {
        let (offset, lo, n) = self.index[block];
        ph[lo..lo + n].copy_from_slice(&self.data[offset..offset + n]);
        pe[lo + 1..lo + 1 + n].copy_from_slice(&self.data[offset + n..offset + 2 * n]);
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
struct CheckpointBlock {
    block: usize,
    data: Vec<u8>,
    col_off: Vec<usize>,
    h: [Vec<i32>; 2],
    e: [Vec<i32>; 2],
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
impl CheckpointTrace<'_, '_, '_> {
    fn load(&self, state: &mut CheckpointBlock, block: usize) {
        let dp = self.dp;
        let first = block * self.block_cols;
        let last = (first + self.block_cols).min(self.cols);
        state.col_off.clear();
        let mut total = 0usize;
        for column in first..last {
            state.col_off.push(total);
            let (lo, hi) = live_rows(dp.i0, column, dp.query.len(), dp.band);
            total += hi - lo;
        }
        state.col_off.push(total);
        state.data.clear();
        state.data.resize(total, 0);
        let [ph, ch] = &mut state.h;
        let [pe, ce] = &mut state.e;
        self.checkpoints.restore(block, ph, pe);
        for column in first..last {
            let k = column - first;
            let flags = &mut state.data[state.col_off[k]..state.col_off[k + 1]];
            dp.column(column, ph, pe, ch, ce, Some(flags), None);
            std::mem::swap(ph, ch);
            std::mem::swap(pe, ce);
        }
        state.block = block;
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
impl TraceFlags for CheckpointTrace<'_, '_, '_> {
    fn flags(&self, _lane: usize, subject_len: usize, i: usize, j: usize) -> u8 {
        if i == 0 || j == 0 || j > subject_len {
            return 0;
        }
        let dp = self.dp;
        let column = j as i64 - 1 - i64::from(dp.subject_start);
        if column < 0 || column as usize >= self.cols {
            return 0;
        }
        let column = column as usize;
        let r = i as i64 - 1 - i64::from(dp.i0) - column as i64;
        let (lo, hi) = live_rows(dp.i0, column, dp.query.len(), dp.band);
        if r < lo as i64 || r >= hi as i64 {
            return 0;
        }
        let block = column / self.block_cols;
        let mut state = self.block.borrow_mut();
        if state.block != block {
            self.load(&mut state, block);
        }
        let k = column - block * self.block_cols;
        state.data[state.col_off[k] + r as usize - lo]
    }
}

#[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
pub fn trace_semi_global_i32(
    _query: &[Letter],
    _target: &TraceTarget<'_>,
    _matrix: &ScoreMatrix,
    _cbs: &[i8],
) -> Option<SwResult> {
    None
}

#[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
#[allow(dead_code)]
pub(crate) fn trace_semi_global_i32_budget(
    _query: &[Letter],
    _target: &TraceTarget<'_>,
    _matrix: &ScoreMatrix,
    _cbs: &[i8],
    _cell_budget: usize,
) -> Option<SwResult> {
    None
}

// The small wrappers below keep the recurrence shared while letting each
// architecture compile it under the exact runtime-checked feature set.
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse4.1")]
unsafe fn v8_splat(x: i8) -> V8 {
    arch::_mm_set1_epi8(x)
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v8_splat(x: i8) -> V8 {
    arch::vdupq_n_s8(x)
}
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse4.1")]
unsafe fn v8_load(x: [i8; 16]) -> V8 {
    arch::_mm_loadu_si128(x.as_ptr().cast())
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v8_load(x: [i8; 16]) -> V8 {
    arch::vld1q_s8(x.as_ptr())
}
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse4.1")]
unsafe fn v8_store(v: V8) -> [i8; 16] {
    let mut x = [0; 16];
    arch::_mm_storeu_si128(x.as_mut_ptr().cast(), v);
    x
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v8_store(v: V8) -> [i8; 16] {
    let mut x = [0; 16];
    arch::vst1q_s8(x.as_mut_ptr(), v);
    x
}

macro_rules! x86_v8 {
    ($name:ident,$op:ident) => {
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        #[target_feature(enable = "sse4.1")]
        unsafe fn $name(a: V8, b: V8) -> V8 {
            arch::$op(a, b)
        }
    };
}
x86_v8!(v8_adds, _mm_adds_epi8);
x86_v8!(v8_subs, _mm_subs_epi8);
x86_v8!(v8_max, _mm_max_epi8);
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse4.1")]
unsafe fn v8_select(m: V8, y: V8, n: V8) -> V8 {
    arch::_mm_blendv_epi8(n, y, m)
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v8_adds(a: V8, b: V8) -> V8 {
    arch::vqaddq_s8(a, b)
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v8_subs(a: V8, b: V8) -> V8 {
    arch::vqsubq_s8(a, b)
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v8_max(a: V8, b: V8) -> V8 {
    arch::vmaxq_s8(a, b)
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v8_select(m: V8, y: V8, n: V8) -> V8 {
    arch::vbslq_s8(arch::vreinterpretq_u8_s8(m), y, n)
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse4.1")]
unsafe fn v8_add(a: V8, b: V8) -> V8 {
    arch::_mm_add_epi8(a, b)
}
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse4.1")]
unsafe fn v8_cmpeq(a: V8, b: V8) -> V8 {
    arch::_mm_cmpeq_epi8(a, b)
}
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse4.1")]
unsafe fn v8_cmpgt(a: V8, b: V8) -> V8 {
    arch::_mm_cmpgt_epi8(a, b)
}
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse4.1")]
unsafe fn v8_and(a: V8, b: V8) -> V8 {
    arch::_mm_and_si128(a, b)
}
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse4.1")]
unsafe fn v8_or(a: V8, b: V8) -> V8 {
    arch::_mm_or_si128(a, b)
}
/// `!a & b`.
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse4.1")]
unsafe fn v8_andnot(a: V8, b: V8) -> V8 {
    arch::_mm_andnot_si128(a, b)
}
/// The byte lane masks of `m` widened to word masks: lanes 0..8, 8..16.
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse4.1")]
unsafe fn v8_widen_masks(m: V8) -> (V16, V16) {
    (arch::_mm_cvtepi8_epi16(m), arch::_mm_cvtepi8_epi16(arch::_mm_srli_si128(m, 8)))
}
/// `acc` with the bits of `bit` taken from the lane mask `cmp` (all ones or
/// zero per lane); `acc` must have those bits clear.
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse4.1")]
unsafe fn v8_set_bits(acc: V8, cmp: V8, bit: V8) -> V8 {
    arch::_mm_or_si128(acc, arch::_mm_and_si128(cmp, bit))
}
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse4.1")]
unsafe fn v8_any(m: V8) -> bool {
    arch::_mm_movemask_epi8(m) != 0
}
/// Stores all sixteen bytes at the start of `dst` (at least 16 bytes long).
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse4.1")]
unsafe fn v8_store_bytes(dst: &mut [u8], v: V8) {
    assert!(dst.len() >= 16);
    arch::_mm_storeu_si128(dst.as_mut_ptr().cast(), v);
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v8_add(a: V8, b: V8) -> V8 {
    arch::vaddq_s8(a, b)
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v8_cmpeq(a: V8, b: V8) -> V8 {
    arch::vreinterpretq_s8_u8(arch::vceqq_s8(a, b))
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v8_cmpgt(a: V8, b: V8) -> V8 {
    arch::vreinterpretq_s8_u8(arch::vcgtq_s8(a, b))
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v8_and(a: V8, b: V8) -> V8 {
    arch::vandq_s8(a, b)
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v8_or(a: V8, b: V8) -> V8 {
    arch::vorrq_s8(a, b)
}
/// `!a & b`.
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v8_andnot(a: V8, b: V8) -> V8 {
    arch::vbicq_s8(b, a)
}
/// The byte lane masks of `m` widened to word masks: lanes 0..8, 8..16.
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v8_widen_masks(m: V8) -> (V16, V16) {
    (arch::vmovl_s8(arch::vget_low_s8(m)), arch::vmovl_high_s8(m))
}
/// `acc` with the bits of `bit` taken from the lane mask `cmp` (all ones or
/// zero per lane); `acc` must have those bits clear.
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v8_set_bits(acc: V8, cmp: V8, bit: V8) -> V8 {
    arch::vbslq_s8(arch::vreinterpretq_u8_s8(bit), cmp, acc)
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v8_any(m: V8) -> bool {
    arch::vmaxvq_u8(arch::vreinterpretq_u8_s8(m)) != 0
}
/// Stores all sixteen bytes at the start of `dst` (at least 16 bytes long).
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v8_store_bytes(dst: &mut [u8], v: V8) {
    assert!(dst.len() >= 16);
    arch::vst1q_s8(dst.as_mut_ptr().cast(), v);
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn v16_splat(x: i16) -> V16 {
    arch::_mm_set1_epi16(x)
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v16_splat(x: i16) -> V16 {
    arch::vdupq_n_s16(x)
}
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn v16_load(x: [i16; 8]) -> V16 {
    arch::_mm_loadu_si128(x.as_ptr().cast())
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v16_load(x: [i16; 8]) -> V16 {
    arch::vld1q_s16(x.as_ptr())
}
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn v16_store(v: V16) -> [i16; 8] {
    let mut x = [0; 8];
    arch::_mm_storeu_si128(x.as_mut_ptr().cast(), v);
    x
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v16_store(v: V16) -> [i16; 8] {
    let mut x = [0; 8];
    arch::vst1q_s16(x.as_mut_ptr(), v);
    x
}
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn v16_adds(a: V16, b: V16) -> V16 {
    arch::_mm_adds_epi16(a, b)
}
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn v16_subs(a: V16, b: V16) -> V16 {
    arch::_mm_subs_epi16(a, b)
}
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn v16_max(a: V16, b: V16) -> V16 {
    let m = arch::_mm_cmpgt_epi16(a, b);
    arch::_mm_or_si128(arch::_mm_and_si128(m, a), arch::_mm_andnot_si128(m, b))
}
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn v16_select(m: V16, y: V16, n: V16) -> V16 {
    arch::_mm_or_si128(arch::_mm_and_si128(m, y), arch::_mm_andnot_si128(m, n))
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v16_adds(a: V16, b: V16) -> V16 {
    arch::vqaddq_s16(a, b)
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v16_subs(a: V16, b: V16) -> V16 {
    arch::vqsubq_s16(a, b)
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v16_max(a: V16, b: V16) -> V16 {
    arch::vmaxq_s16(a, b)
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v16_select(m: V16, y: V16, n: V16) -> V16 {
    arch::vbslq_s16(arch::vreinterpretq_u16_s16(m), y, n)
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn v16_cmpeq(a: V16, b: V16) -> V16 {
    arch::_mm_cmpeq_epi16(a, b)
}
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn v16_cmpgt(a: V16, b: V16) -> V16 {
    arch::_mm_cmpgt_epi16(a, b)
}
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn v16_and(a: V16, b: V16) -> V16 {
    arch::_mm_and_si128(a, b)
}
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn v16_or(a: V16, b: V16) -> V16 {
    arch::_mm_or_si128(a, b)
}
/// `acc` with the bits of `bit` taken from the lane mask `cmp` (all ones or
/// zero per lane); `acc` must have those bits clear.
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn v16_set_bits(acc: V16, cmp: V16, bit: V16) -> V16 {
    arch::_mm_or_si128(acc, arch::_mm_and_si128(cmp, bit))
}
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn v16_any(m: V16) -> bool {
    arch::_mm_movemask_epi8(m) != 0
}
/// Narrows the eight lanes (each within -128..=127) to bytes and stores them
/// at the start of `dst` (at least 8 bytes long).
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "sse2")]
unsafe fn v16_store_bytes(dst: &mut [u8], v: V16) {
    assert!(dst.len() >= 8);
    arch::_mm_storel_epi64(dst.as_mut_ptr().cast(), arch::_mm_packs_epi16(v, v));
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v16_cmpeq(a: V16, b: V16) -> V16 {
    arch::vreinterpretq_s16_u16(arch::vceqq_s16(a, b))
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v16_cmpgt(a: V16, b: V16) -> V16 {
    arch::vreinterpretq_s16_u16(arch::vcgtq_s16(a, b))
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v16_and(a: V16, b: V16) -> V16 {
    arch::vandq_s16(a, b)
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v16_or(a: V16, b: V16) -> V16 {
    arch::vorrq_s16(a, b)
}
/// `acc` with the bits of `bit` taken from the lane mask `cmp` (all ones or
/// zero per lane); `acc` must have those bits clear.
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v16_set_bits(acc: V16, cmp: V16, bit: V16) -> V16 {
    arch::vbslq_s16(arch::vreinterpretq_u16_s16(bit), cmp, acc)
}
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v16_any(m: V16) -> bool {
    arch::vmaxvq_u16(arch::vreinterpretq_u16_s16(m)) != 0
}
/// Narrows the eight lanes (each within -128..=127) to bytes and stores them
/// at the start of `dst` (at least 8 bytes long).
#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn v16_store_bytes(dst: &mut [u8], v: V16) {
    assert!(dst.len() >= 8);
    arch::vst1_s8(dst.as_mut_ptr().cast(), arch::vmovn_s16(v));
}

#[cfg(all(
    test,
    any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")
))]
mod tests {
    use super::*;

    fn byte_tier_available() -> bool {
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        {
            std::arch::is_x86_feature_detected!("sse4.1")
                && std::arch::is_x86_feature_detected!("ssse3")
        }
        #[cfg(target_arch = "aarch64")]
        {
            std::arch::is_aarch64_feature_detected!("neon")
        }
    }
    use crate::dp::swipe::{banded_sw_cbs_range, TracebackScratch};

    fn assert_same(a: &SwResult, b: &SwResult) {
        assert_eq!(a.score, b.score);
        assert_eq!(
            (a.query_begin, a.query_end, a.subject_begin, a.subject_end),
            (b.query_begin, b.query_end, b.subject_begin, b.subject_end)
        );
        assert_eq!(a.operations, b.operations);
        assert_eq!(
            (a.identities, a.mismatches, a.gap_openings, a.gaps, a.length),
            (b.identities, b.mismatches, b.gap_openings, b.gaps, b.length)
        );
    }

    #[test]
    fn forced_sse_narrow_randomized_matches_scalar() {
        if !byte_tier_available() {
            return;
        }
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap();
        let mut state = 0x1280_16ee_5eed_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as u32
        };
        for bin in [0, 1] {
            for case in 0..48 {
                let qlen = 8 + next() as usize % 45;
                let query: Vec<Letter> = (0..qlen)
                    .map(|i| (next() % 20) as i8 | if (i + case) % 11 == 0 { i8::MIN } else { 0 })
                    .collect();
                let cbs: Vec<i8> = (0..qlen).map(|_| (next() % 5) as i8 - 2).collect();
                let count = 3 + next() as usize % if bin == 0 { 14 } else { 6 };
                let subjects: Vec<Vec<Letter>> = (0..count)
                    .map(|lane| {
                        let n = 4 + next() as usize % 43;
                        (0..n)
                            .map(|i| {
                                (next() % 20) as i8
                                    | if (i + lane + case) % 13 == 0 {
                                        i8::MIN
                                    } else {
                                        0
                                    }
                            })
                            .collect()
                    })
                    .collect();
                let bands: Vec<_> = subjects
                    .iter()
                    .map(|s| {
                        if case % 4 == 0 {
                            (-(s.len() as i32 - 1), qlen as i32)
                        } else {
                            let b = (next() % 15) as i32 - 7;
                            (b, b + 1 + (next() % 19) as i32)
                        }
                    })
                    .collect();
                let targets: Vec<_> = subjects
                    .iter()
                    .zip(&bands)
                    .map(|(s, &(b, e))| TraceTarget {
                        subject: s,
                        d_begin: b,
                        d_end: e,
                        matrix: None,
                        matrix_scale: 1,
                    })
                    .collect();
                let got = if bin == 0 {
                    trace_batch_i8(&query, &targets, &matrix, &cbs, false)
                } else {
                    trace_batch_i16(&query, &targets, &matrix, &cbs, false)
                }
                .unwrap();
                for lane in 0..count {
                    if got.overflow_mask & (1 << lane) != 0 {
                        continue;
                    }
                    let expected = banded_sw_cbs_range(
                        &query,
                        &subjects[lane],
                        bands[lane].0,
                        bands[lane].1,
                        &matrix,
                        &cbs,
                        None,
                        1,
                        &mut TracebackScratch::default(),
                    );
                    assert_same(&got.results[lane], &expected);
                }
            }
        }
    }

    /// Round 27: longer batches, where most columns run without lane masks
    /// (every target lane live and inside its band) and the byte tier merges
    /// its best cell once per column: every lane that does not saturate
    /// equals the scalar traceback recurrence, including repeats with many
    /// tied cells, partial batches and lanes ending at different columns.
    #[test]
    fn unmasked_columns_and_column_best_match_scalar() {
        if !byte_tier_available() {
            return;
        }
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap();
        let mut state = 0x2700_ca11_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as u32
        };
        for bin in [0, 1] {
            for case in 0..40 {
                let qlen = 20 + next() as usize % 180;
                // Low-complexity queries give many equal scores per column.
                let alphabet = if case % 3 == 0 { 3 } else { 20 };
                let query: Vec<Letter> = (0..qlen).map(|_| (next() % alphabet) as Letter).collect();
                let cbs: Vec<i8> = if case % 2 == 0 {
                    Vec::new()
                } else {
                    (0..qlen).map(|_| (next() % 5) as i8 - 2).collect()
                };
                let lanes = if bin == 0 { 16 } else { 8 };
                let count = 1 + next() as usize % lanes;
                let subjects: Vec<Vec<Letter>> = (0..count)
                    .map(|lane| {
                        if lane % 3 == 0 {
                            // A mutated copy of a query stretch.
                            let from = next() as usize % qlen;
                            query[from..]
                                .iter()
                                .map(|&x| if next() % 5 == 0 { (next() % alphabet) as Letter } else { x })
                                .collect()
                        } else {
                            let n = 10 + next() as usize % 200;
                            (0..n).map(|_| (next() % alphabet) as Letter).collect()
                        }
                    })
                    .collect();
                let bands: Vec<_> = subjects
                    .iter()
                    .map(|s| {
                        if case % 2 == 0 {
                            (-(s.len() as i32 - 1), qlen as i32)
                        } else {
                            let b = (next() % 31) as i32 - 15;
                            (b, b + 1 + (next() % 60) as i32)
                        }
                    })
                    .collect();
                let targets: Vec<_> = subjects
                    .iter()
                    .zip(&bands)
                    .map(|(s, &(b, e))| TraceTarget {
                        subject: s,
                        d_begin: b,
                        d_end: e,
                        matrix: None,
                        matrix_scale: 1,
                    })
                    .collect();
                let got = if bin == 0 {
                    trace_batch_i8(&query, &targets, &matrix, &cbs, false)
                } else {
                    trace_batch_i16(&query, &targets, &matrix, &cbs, false)
                }
                .unwrap();
                for lane in 0..count {
                    if got.overflow_mask & (1 << lane) != 0 {
                        continue;
                    }
                    let expected = banded_sw_cbs_range(
                        &query,
                        &subjects[lane],
                        bands[lane].0,
                        bands[lane].1,
                        &matrix,
                        &cbs,
                        None,
                        1,
                        &mut TracebackScratch::default(),
                    );
                    assert_same(&got.results[lane], &expected);
                }
            }
        }
    }

    #[test]
    fn forced_sse_overflow_and_ties() {
        if !byte_tier_available() {
            return;
        }
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap();
        let (letter, score) = (0i8..20)
            .map(|x| (x, matrix.score(x, x)))
            .max_by_key(|x| x.1)
            .unwrap();
        let n = 255usize.div_ceil(score as usize) + 2;
        let query = vec![letter; n];
        let subject = query.clone();
        let target = TraceTarget {
            subject: &subject,
            d_begin: 0,
            d_end: 1,
            matrix: None,
            matrix_scale: 1,
        };
        let byte = trace_batch_i8(&query, &[target], &matrix, &[], false).unwrap();
        assert_eq!(byte.overflow_mask, 1);
        assert_eq!(byte.results[0].score, 0);
        assert!(byte.results[0].operations.is_empty());
        let word = trace_batch_i16(&query, &[target], &matrix, &[], false).unwrap();
        assert_eq!(word.overflow_mask, 0);
        let expected = banded_sw_cbs_range(
            &query,
            &subject,
            0,
            1,
            &matrix,
            &[],
            None,
            1,
            &mut TracebackScratch::default(),
        );
        assert_same(&word.results[0], &expected);

        let n = 65_535usize.div_ceil(score as usize) + 2;
        let query = vec![letter; n];
        let subject = query.clone();
        let target = TraceTarget {
            subject: &subject,
            d_begin: 0,
            d_end: 1,
            matrix: None,
            matrix_scale: 1,
        };
        let word = trace_batch_i16(&query, &[target], &matrix, &[], false).unwrap();
        assert_eq!(word.overflow_mask, 1);
        assert_eq!(word.results[0].score, 0);
        assert!(word.results[0].operations.is_empty());
    }

    /// The Round 9 score kernels before row vectorization (scalar per-row
    /// masks, bias and overflow scan): the vectorized kernels must return
    /// exactly the same scores and overflow masks.
    mod reference {
        use super::super::*;
        #[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
        #[cfg_attr(
            any(target_arch = "x86", target_arch = "x86_64"),
            target_feature(enable = "sse4.1,ssse3")
        )]
        #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
        pub(super) unsafe fn score_i8_core<const SEMI_GLOBAL: bool>(
            query: &[Letter],
            targets: &[TraceTarget<'_>],
            matrix: &ScoreMatrix,
            cbs: &[i8],
        ) -> NarrowScores {
            const LANES: usize = 16;
            let (band, i0, starts, offsets, cols) = geometry::<LANES>(query.len(), targets);
            let delta = if SEMI_GLOBAL { 0 } else { i8::MIN };
            let zero = v8_splat(delta);
            let mut ph = vec![zero; band];
            let mut ch = vec![zero; band];
            let mut pe = vec![zero; band + 1];
            let mut ce = vec![zero; band + 1];
            let mut best = zero;
            let mut overflow = 0u32;
            let mut go = [0i8; LANES];
            let mut ge = [0i8; LANES];
            for lane in 0..targets.len() {
                let scale = targets[lane].matrix_scale.max(1);
                let xgo = (matrix.gap_open() + matrix.gap_extend()).saturating_mul(scale);
                let xge = matrix.gap_extend().saturating_mul(scale);
                if !(0..=63).contains(&xgo) || !(0..=63).contains(&xge) {
                    overflow |= 1 << lane;
                }
                go[lane] = xgo.clamp(0, 63) as i8;
                ge[lane] = xge.clamp(0, 63) as i8;
            }
            let go = v8_load(go);
            let ge = v8_load(ge);
            for col in 0..cols {
                // Only rows whose query position is inside the query are computed
                // (at most qlen per column, even for FULL_MATRIX bands of
                // qlen + tlen diagonals); see `live_rows`.
                let (r_lo, r_hi) = live_rows(i0, col, query.len(), band);
                clear_rows(&mut ch, &mut ce, r_lo, r_hi, zero, zero);
                let mut vertical = zero;
                let mut live = [false; LANES];
                let mut profile = [[0i8; LANES]; 32];
                for lane in 0..targets.len() {
                    let p = starts[lane] + col as i32;
                    if p < 0 || p >= targets[lane].subject.len() as i32 {
                        continue;
                    }
                    live[lane] = true;
                    let sl = targets[lane].subject[p as usize];
                    for ql in 0..32 {
                        profile[ql][lane] = if let Some(adjusted) = targets[lane].matrix {
                            adjusted.scores[(sl & LETTER_MASK) as usize * 32 + ql]
                        } else {
                            matrix.matrix8()[ql * 32 + (sl & LETTER_MASK) as usize]
                        };
                    }
                }
                for r in r_lo..r_hi {
                    let q = i0 + col as i32 + r as i32;
                    if q < 0 || q >= query.len() as i32 {
                        vertical = zero;
                        continue;
                    }
                    let qpos = q as usize;
                    let mut mask = [0i8; LANES];
                    let mut subst = profile[(query[qpos] & LETTER_MASK) as usize];
                    for lane in 0..targets.len() {
                        if live[lane] && r >= offsets[lane] {
                            mask[lane] = -1;
                            if targets[lane].matrix.is_none() {
                                let value =
                                    i16::from(subst[lane]) + i16::from(cbs.get(qpos).copied().unwrap_or(0));
                                if !(i8::MIN as i16..=i8::MAX as i16).contains(&value) {
                                    overflow |= 1 << lane;
                                }
                                subst[lane] = value.clamp(i8::MIN as i16, i8::MAX as i16) as i8;
                            }
                        }
                    }
                    let maskv = v8_load(mask);
                    let diag = v8_adds(ph[r], v8_load(subst));
                    let horizontal = pe[r + 1];
                    let mut h = v8_max(v8_max(diag, horizontal), vertical);
                    if !SEMI_GLOBAL {
                        h = v8_max(h, zero);
                    }
                    let h = v8_select(maskv, h, zero);
                    let open = v8_subs(h, go);
                    let nh = v8_max(v8_subs(horizontal, ge), open);
                    let nv = v8_max(v8_subs(vertical, ge), open);
                    ch[r] = h;
                    ce[r] = v8_select(maskv, nh, zero);
                    vertical = v8_select(maskv, nv, zero);
                    best = v8_max(best, h);
                    for (lane, &x) in v8_store(h)[..targets.len()].iter().enumerate() {
                        if x == i8::MAX {
                            overflow |= 1 << lane;
                        }
                    }
                }
                std::mem::swap(&mut ph, &mut ch);
                std::mem::swap(&mut pe, &mut ce);
            }
            NarrowScores {
                scores: v8_store(best)[..targets.len()]
                    .iter()
                    .map(|&x| i32::from(x) - i32::from(delta))
                    .collect(),
                overflow_mask: overflow,
            }
        }

        #[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
        #[cfg_attr(
            any(target_arch = "x86", target_arch = "x86_64"),
            target_feature(enable = "sse2")
        )]
        #[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
        pub(super) unsafe fn score_i16_core<const SEMI_GLOBAL: bool>(
            query: &[Letter],
            targets: &[TraceTarget<'_>],
            matrix: &ScoreMatrix,
            cbs: &[i8],
        ) -> NarrowScores {
            const LANES: usize = 8;
            let (band, i0, starts, offsets, cols) = geometry::<LANES>(query.len(), targets);
            let delta = if SEMI_GLOBAL { 0 } else { i16::MIN };
            let zero = v16_splat(delta);
            let mut ph = vec![zero; band];
            let mut ch = vec![zero; band];
            let mut pe = vec![zero; band + 1];
            let mut ce = vec![zero; band + 1];
            let mut best = zero;
            let mut overflow = 0u32;
            let mut go = [0i16; LANES];
            let mut ge = [0i16; LANES];
            for lane in 0..targets.len() {
                let scale = targets[lane].matrix_scale.max(1);
                let xgo = (matrix.gap_open() + matrix.gap_extend()).saturating_mul(scale);
                let xge = matrix.gap_extend().saturating_mul(scale);
                if !(0..=16_000).contains(&xgo) || !(0..=16_000).contains(&xge) {
                    overflow |= 1 << lane;
                }
                go[lane] = xgo.clamp(0, 16_000) as i16;
                ge[lane] = xge.clamp(0, 16_000) as i16;
            }
            let go = v16_load(go);
            let ge = v16_load(ge);
            for col in 0..cols {
                // Only rows whose query position is inside the query are computed
                // (at most qlen per column, even for FULL_MATRIX bands of
                // qlen + tlen diagonals); see `live_rows`.
                let (r_lo, r_hi) = live_rows(i0, col, query.len(), band);
                clear_rows(&mut ch, &mut ce, r_lo, r_hi, zero, zero);
                let mut vertical = zero;
                let mut live = [false; LANES];
                let mut profile = [[0i16; LANES]; 32];
                for lane in 0..targets.len() {
                    let p = starts[lane] + col as i32;
                    if p < 0 || p >= targets[lane].subject.len() as i32 {
                        continue;
                    }
                    live[lane] = true;
                    let sl = targets[lane].subject[p as usize];
                    for ql in 0..32 {
                        profile[ql][lane] = if let Some(adjusted) = targets[lane].matrix {
                            i16::from(adjusted.scores[(sl & LETTER_MASK) as usize * 32 + ql])
                        } else {
                            i16::from(matrix.matrix8()[ql * 32 + (sl & LETTER_MASK) as usize])
                        };
                    }
                }
                for r in r_lo..r_hi {
                    let q = i0 + col as i32 + r as i32;
                    if q < 0 || q >= query.len() as i32 {
                        vertical = zero;
                        continue;
                    }
                    let qpos = q as usize;
                    let mut mask = [0i16; LANES];
                    let mut subst = profile[(query[qpos] & LETTER_MASK) as usize];
                    for lane in 0..targets.len() {
                        if live[lane] && r >= offsets[lane] {
                            mask[lane] = -1;
                            if targets[lane].matrix.is_none() {
                                subst[lane] += i16::from(cbs.get(qpos).copied().unwrap_or(0));
                            }
                        }
                    }
                    let maskv = v16_load(mask);
                    let diag = v16_adds(ph[r], v16_load(subst));
                    let horizontal = pe[r + 1];
                    let mut h = v16_max(v16_max(diag, horizontal), vertical);
                    if !SEMI_GLOBAL {
                        h = v16_max(h, zero);
                    }
                    let h = v16_select(maskv, h, zero);
                    let open = v16_subs(h, go);
                    let nh = v16_max(v16_subs(horizontal, ge), open);
                    let nv = v16_max(v16_subs(vertical, ge), open);
                    ch[r] = h;
                    ce[r] = v16_select(maskv, nh, zero);
                    vertical = v16_select(maskv, nv, zero);
                    best = v16_max(best, h);
                    for (lane, &x) in v16_store(h)[..targets.len()].iter().enumerate() {
                        if x == i16::MAX {
                            overflow |= 1 << lane;
                        }
                    }
                }
                std::mem::swap(&mut ph, &mut ch);
                std::mem::swap(&mut pe, &mut ce);
            }
            NarrowScores {
                scores: v16_store(best)[..targets.len()]
                    .iter()
                    .map(|&x| i32::from(x) - i32::from(delta))
                    .collect(),
                overflow_mask: overflow,
            }
        }
    }

    #[test]
    fn vectorized_score_tiers_match_scalar_row_reference() {
        use crate::stats::cbs::TargetMatrix;
        if !byte_tier_available() {
            return;
        }
        let mut seed = 0x2545_f491_4f6c_dd1du64;
        let mut next = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for case in 0..400 {
            // Default and near-saturating (strong) gap/score ranges.
            let matrix = if case % 3 == 0 {
                ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 0).unwrap()
            } else {
                ScoreMatrix::new("BLOSUM62", 6 + (next() % 6) as i32, 1 + (next() % 2) as i32, 0, 1, 0)
                    .unwrap_or_else(|_| ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 0).unwrap())
            };
            let qlen = 1 + (next() % 300) as usize;
            let query: Vec<Letter> = (0..qlen)
                .map(|_| {
                    let l = (next() % 24) as Letter;
                    if next() % 9 == 0 { l | crate::basic::value::SEED_MASK } else { l }
                })
                .collect();
            let cbs: Vec<i8> = if case % 2 == 0 {
                Vec::new()
            } else {
                let span = 1 + (next() % 128) as i32;
                (0..qlen).map(|_| ((next() % (2 * span as u64 + 1)) as i32 - span) as i8).collect()
            };
            let matrices: Vec<TargetMatrix> = (0..4)
                .map(|_| {
                    let hi = 1 + (next() % 127) as i32;
                    TargetMatrix::new(
                        (0..1024).map(|_| ((next() % (hi as u64 + 9)) as i32 - 8) as i8).collect(),
                        -8,
                        hi,
                    )
                })
                .collect();
            let subjects: Vec<Vec<Letter>> = (0..16)
                .map(|_| {
                    let len = 1 + (next() % 300) as usize;
                    (0..len).map(|_| (next() % 24) as Letter).collect()
                })
                .collect();
            let targets: Vec<TraceTarget<'_>> = subjects
                .iter()
                .map(|subject| {
                    let d_begin = (next() % 200) as i32 - 120;
                    let width = 1 + (next() % 60) as i32;
                    let pick = next() % 6;
                    TraceTarget {
                        subject,
                        d_begin,
                        d_end: d_begin + width,
                        matrix: (pick < 4).then(|| &matrices[pick as usize]),
                        matrix_scale: 1 + (next() % 2) as i32,
                    }
                })
                .collect();
            for semi in [false, true] {
                for lanes in [1usize, 5, 8, 16] {
                    let t = &targets[..lanes];
                    let got = score_batch_i8(&query, t, &matrix, &cbs, semi).unwrap();
                    let want = unsafe {
                        if semi {
                            reference::score_i8_core::<true>(&query, t, &matrix, &cbs)
                        } else {
                            reference::score_i8_core::<false>(&query, t, &matrix, &cbs)
                        }
                    };
                    assert_eq!(got, want, "i8 case {case} semi {semi} lanes {lanes}");
                    if lanes <= 8 {
                        let got = score_batch_i16(&query, t, &matrix, &cbs, semi).unwrap();
                        let want = unsafe {
                            if semi {
                                reference::score_i16_core::<true>(&query, t, &matrix, &cbs)
                            } else {
                                reference::score_i16_core::<false>(&query, t, &matrix, &cbs)
                            }
                        };
                        assert_eq!(got, want, "i16 case {case} semi {semi} lanes {lanes}");
                    }
                }
            }
        }
    }
}
