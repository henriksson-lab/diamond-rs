//! Traceback-free full-matrix SWIPE with statistics cells, mirroring
//! upstream `dp/swipe/full_swipe.h` instantiated with `Matrix<Cell>` and the
//! cell types of `dp/swipe/stat_cell.h` (`ForwardCell`, `BackwardCell`) or a
//! plain score cell.
//!
//! Upstream routes a target to these configurations when its DP size exceeds
//! `--max-swipe-dp` and the requested HSP values need no transcript (bins
//! `SCORE_BINS..BINS`). The forward pass carries identities and length along
//! the DP, the reversed pass mismatches and gap openings; neither stores a
//! traceback matrix, so memory is O(query length) per target. The port used
//! to run a traceback kernel here instead, which needs one byte per cell and
//! lane (gigabytes for long sequences) and can break statistics ties along a
//! different path.
//!
//! This is the scalar i32 recurrence. For the narrow (8/16-bit) tiers it is
//! exact as long as the vector lane would not saturate: zero-valued cells,
//! where unsigned saturation and the i32 floor can pick different ties, always
//! get zeroed statistics (`update_open`), and gap cells at zero only feed
//! zero-valued cells. Saturation is reported through `StatResult` so that the
//! caller can promote the target exactly like the vector tier does: the score
//! saturates iff some cell, hence the best, reaches the tier limit, and the
//! statistics saturate iff those of the best cell reach it (they grow
//! monotonically along a path).

use crate::basic::value::{Letter, LETTER_MASK};
use crate::stats::cbs::TargetMatrix;

/// Statistics carried by the cells.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum StatKind {
    /// Plain score cell (`Sv`): end coordinates only.
    None,
    /// `ForwardCell`: `a` = identities, `b` = length.
    Forward,
    /// `BackwardCell`: `a` = mismatches, `b` = gap openings.
    Backward,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct StatResult {
    pub score: i32,
    /// 0-based query row of the best cell (`VectorRowCounter`).
    pub max_i: i32,
    /// 0-based subject column of the best cell.
    pub max_j: i32,
    pub a: i32,
    pub b: i32,
}

#[cfg_attr(not(test), allow(dead_code))]
#[derive(Default)]
pub(crate) struct StatScratch {
    s_v: Vec<i32>,
    s_a: Vec<i32>,
    s_b: Vec<i32>,
    h_v: Vec<i32>,
    h_a: Vec<i32>,
    h_b: Vec<i32>,
    bias: Vec<i32>,
}

#[cfg_attr(not(test), allow(dead_code))]
#[derive(Clone, Copy)]
struct Cell {
    v: i32,
    a: i32,
    b: i32,
}

impl Cell {
    const ZERO: Cell = Cell { v: 0, a: 0, b: 0 };

    /// Upstream `set_max(v, x)`: the maximum, taking `x`'s statistics on ties.
    #[inline(always)]
    fn set_max(&mut self, x: Cell) {
        if x.v >= self.v {
            *self = x;
        }
    }
}

/// Run the full-matrix recurrence of `query` against `subject` (already in the
/// orientation the DP visits it). `table` is indexed `[query * 32 + subject]`;
/// `target_matrix`, if given, replaces it (indexed `[subject * 32 + query]`)
/// and disables the query composition bias, as in the traceback kernels.
///
/// Production runs every target through [`stat_full_sw_lane_jobs`]; this
/// single-target recurrence is its reference in the tests.
#[cfg_attr(not(test), allow(dead_code))]
#[allow(clippy::too_many_arguments)]
pub(crate) fn stat_full_sw(
    query: &[Letter],
    subject: &[Letter],
    table: &[i32; 32 * 32],
    gap_open: i32,
    gap_extend: i32,
    query_cbs: &[i8],
    target_matrix: Option<&TargetMatrix>,
    kind: StatKind,
    scratch: &mut StatScratch,
) -> StatResult {
    let qlen = query.len();
    let use_cbs = target_matrix.is_none() && !query_cbs.is_empty();
    let StatScratch {
        s_v,
        s_a,
        s_b,
        h_v,
        h_a,
        h_b,
        bias,
    } = scratch;
    for v in [&mut *s_v, &mut *s_a, &mut *s_b] {
        v.clear();
        v.resize(qlen + 1, 0);
    }
    for v in [&mut *h_v, &mut *h_a, &mut *h_b] {
        v.clear();
        v.resize(qlen, 0);
    }
    bias.clear();
    bias.extend((0..qlen).map(|i| if use_cbs { i32::from(query_cbs[i]) } else { 0 }));

    let mut best = 0i32;
    let mut result = StatResult::default();
    let mut column_scores = [0i32; 32];
    for (j, &s) in subject.iter().enumerate() {
        let sl = (s & LETTER_MASK) as usize;
        for (ql, entry) in column_scores.iter_mut().enumerate() {
            *entry = match target_matrix {
                Some(matrix) => i32::from(matrix.scores[sl * 32 + ql]),
                None => table[ql * 32 + sl],
            };
        }
        let mut vgap = Cell::ZERO;
        let mut last = Cell::ZERO;
        let mut col_best = 0i32;
        let mut i_max = 0usize;
        for i in 0..qlen {
            let q = query[i];
            let mut hgap = Cell {
                v: h_v[i],
                a: h_a[i],
                b: h_b[i],
            };
            let mut current = Cell {
                v: s_v[i] + column_scores[(q & LETTER_MASK) as usize] + bias[i],
                a: s_a[i],
                b: s_b[i],
            };
            // update_stats; `VectorIdMask` compares the raw letters.
            let id = i32::from(q == s);
            match kind {
                StatKind::None => {}
                StatKind::Forward => {
                    current.a += id;
                    current.b += 1;
                    hgap.b += 1;
                    vgap.b += 1;
                }
                StatKind::Backward => current.a += 1 - id,
            }
            current.set_max(hgap);
            current.set_max(vgap);
            current.v = current.v.max(0);
            col_best = col_best.max(current.v);
            if col_best == current.v {
                i_max = i;
            }
            vgap.v -= gap_extend;
            hgap.v -= gap_extend;
            let mut open = current;
            open.v -= gap_open;
            // update_open
            if kind == StatKind::Backward {
                open.b += 1;
            }
            if current.v == 0 {
                current.a = 0;
                current.b = 0;
            }
            hgap.set_max(open);
            vgap.set_max(open);
            h_v[i] = hgap.v;
            h_a[i] = hgap.a;
            h_b[i] = hgap.b;
            s_v[i] = last.v;
            s_a[i] = last.a;
            s_b[i] = last.b;
            last = current;
        }
        s_v[qlen] = last.v;
        s_a[qlen] = last.a;
        s_b[qlen] = last.b;
        if col_best > best {
            best = col_best;
            result = StatResult {
                score: col_best,
                max_i: i_max as i32,
                max_j: j as i32,
                a: s_a[i_max + 1],
                b: s_b[i_max + 1],
            };
        }
    }
    result
}

/// Lanes of `stat_full_sw_lanes` (one 128-bit vector of i32), refilled
/// asynchronously as in upstream's `AsyncTargetBuffer`.
const LANES: usize = 4;
type V = [i32; LANES];

/// Four i32 lanes: NEON on AArch64, SSE2 on x86, plain arrays elsewhere.
mod lane {
    #[cfg(target_arch = "aarch64")]
    mod imp {
        use std::arch::aarch64::*;
        #[derive(Clone, Copy)]
        pub struct I4(int32x4_t);
        impl I4 {
            #[inline(always)]
            pub fn splat(x: i32) -> Self {
                unsafe { I4(vdupq_n_s32(x)) }
            }
            #[inline(always)]
            pub fn load(a: &[i32; 4]) -> Self {
                unsafe { I4(vld1q_s32(a.as_ptr())) }
            }
            #[inline(always)]
            pub fn store(self, a: &mut [i32; 4]) {
                unsafe { vst1q_s32(a.as_mut_ptr(), self.0) }
            }
            #[inline(always)]
            pub fn add(self, o: Self) -> Self {
                unsafe { I4(vaddq_s32(self.0, o.0)) }
            }
            #[inline(always)]
            pub fn sub(self, o: Self) -> Self {
                unsafe { I4(vsubq_s32(self.0, o.0)) }
            }
            #[inline(always)]
            pub fn max(self, o: Self) -> Self {
                unsafe { I4(vmaxq_s32(self.0, o.0)) }
            }
            /// All-ones where `self >= o`.
            #[inline(always)]
            pub fn ge(self, o: Self) -> Self {
                unsafe { I4(vreinterpretq_s32_u32(vcgeq_s32(self.0, o.0))) }
            }
            #[inline(always)]
            pub fn eq(self, o: Self) -> Self {
                unsafe { I4(vreinterpretq_s32_u32(vceqq_s32(self.0, o.0))) }
            }
            /// `mask ? a : b` per lane (`mask` all-ones or zero).
            #[inline(always)]
            pub fn select(mask: Self, a: Self, b: Self) -> Self {
                unsafe { I4(vbslq_s32(vreinterpretq_u32_s32(mask.0), a.0, b.0)) }
            }
            /// 1 where `mask` is set (all-ones mask is -1).
            #[inline(always)]
            pub fn mask_to_one(mask: Self) -> Self {
                unsafe { I4(vnegq_s32(mask.0)) }
            }
            #[inline(always)]
            pub fn and(self, o: Self) -> Self {
                unsafe { I4(vandq_s32(self.0, o.0)) }
            }
            /// `[fill[3], self[0], self[1], self[2]]`: every lane takes the
            /// value of the lane below it.
            #[inline(always)]
            pub fn shift_up(self, fill: Self) -> Self {
                unsafe { I4(vextq_s32(fill.0, self.0, 3)) }
            }
            /// `[self[1], self[2], self[3], fill[0]]`: every lane takes the
            /// value of the lane above it.
            #[inline(always)]
            pub fn shift_down(self, fill: Self) -> Self {
                unsafe { I4(vextq_s32(self.0, fill.0, 1)) }
            }
            /// Arithmetic shift right by one.
            #[inline(always)]
            pub fn sra1(self) -> Self {
                unsafe { I4(vshrq_n_s32::<1>(self.0)) }
            }
        }
    }
    /// SSE2 (baseline on x86_64): `max` and `>=` are built from `cmpgt`
    /// since `pmaxsd` needs SSE4.1. Same wrapping lane arithmetic.
    #[cfg(all(any(target_arch = "x86", target_arch = "x86_64"), target_feature = "sse2"))]
    mod imp {
        #[cfg(target_arch = "x86")]
        use std::arch::x86::*;
        #[cfg(target_arch = "x86_64")]
        use std::arch::x86_64::*;
        // SAFETY (all intrinsic calls): SSE2 is enabled at compile time;
        // loads/stores use the fixed-size arrays they are taken from.
        #[derive(Clone, Copy)]
        pub struct I4(__m128i);
        impl I4 {
            #[inline(always)]
            pub fn splat(x: i32) -> Self {
                unsafe { I4(_mm_set1_epi32(x)) }
            }
            #[inline(always)]
            pub fn load(a: &[i32; 4]) -> Self {
                unsafe { I4(_mm_loadu_si128(a.as_ptr().cast())) }
            }
            #[inline(always)]
            pub fn store(self, a: &mut [i32; 4]) {
                unsafe { _mm_storeu_si128(a.as_mut_ptr().cast(), self.0) }
            }
            #[inline(always)]
            pub fn add(self, o: Self) -> Self {
                unsafe { I4(_mm_add_epi32(self.0, o.0)) }
            }
            #[inline(always)]
            pub fn sub(self, o: Self) -> Self {
                unsafe { I4(_mm_sub_epi32(self.0, o.0)) }
            }
            #[inline(always)]
            pub fn max(self, o: Self) -> Self {
                Self::select(I4(unsafe { _mm_cmpgt_epi32(o.0, self.0) }), o, self)
            }
            /// All-ones where `self >= o`.
            #[inline(always)]
            pub fn ge(self, o: Self) -> Self {
                unsafe { I4(_mm_xor_si128(_mm_cmpgt_epi32(o.0, self.0), _mm_set1_epi32(-1))) }
            }
            #[inline(always)]
            pub fn eq(self, o: Self) -> Self {
                unsafe { I4(_mm_cmpeq_epi32(self.0, o.0)) }
            }
            /// `mask ? a : b` per lane (`mask` all-ones or zero).
            #[inline(always)]
            pub fn select(mask: Self, a: Self, b: Self) -> Self {
                unsafe {
                    I4(_mm_or_si128(
                        _mm_and_si128(mask.0, a.0),
                        _mm_andnot_si128(mask.0, b.0),
                    ))
                }
            }
            /// 1 where `mask` is set (all-ones mask is -1).
            #[inline(always)]
            pub fn mask_to_one(mask: Self) -> Self {
                unsafe { I4(_mm_sub_epi32(_mm_setzero_si128(), mask.0)) }
            }
            #[inline(always)]
            pub fn and(self, o: Self) -> Self {
                unsafe { I4(_mm_and_si128(self.0, o.0)) }
            }
            /// `[fill[3], self[0], self[1], self[2]]`: every lane takes the
            /// value of the lane below it.
            #[inline(always)]
            pub fn shift_up(self, fill: Self) -> Self {
                unsafe { I4(_mm_or_si128(_mm_slli_si128(self.0, 4), _mm_srli_si128(fill.0, 12))) }
            }
            /// `[self[1], self[2], self[3], fill[0]]`: every lane takes the
            /// value of the lane above it.
            #[inline(always)]
            pub fn shift_down(self, fill: Self) -> Self {
                unsafe { I4(_mm_or_si128(_mm_srli_si128(self.0, 4), _mm_slli_si128(fill.0, 12))) }
            }
            /// Arithmetic shift right by one.
            #[inline(always)]
            pub fn sra1(self) -> Self {
                unsafe { I4(_mm_srai_epi32(self.0, 1)) }
            }
        }
    }
    #[cfg(not(any(
        target_arch = "aarch64",
        all(any(target_arch = "x86", target_arch = "x86_64"), target_feature = "sse2")
    )))]
    mod imp {
        #[derive(Clone, Copy)]
        pub struct I4([i32; 4]);
        impl I4 {
            #[inline(always)]
            pub fn splat(x: i32) -> Self {
                I4([x; 4])
            }
            #[inline(always)]
            pub fn load(a: &[i32; 4]) -> Self {
                I4(*a)
            }
            #[inline(always)]
            pub fn store(self, a: &mut [i32; 4]) {
                *a = self.0;
            }
            #[inline(always)]
            pub fn add(self, o: Self) -> Self {
                I4(std::array::from_fn(|l| self.0[l].wrapping_add(o.0[l])))
            }
            #[inline(always)]
            pub fn sub(self, o: Self) -> Self {
                I4(std::array::from_fn(|l| self.0[l].wrapping_sub(o.0[l])))
            }
            #[inline(always)]
            pub fn max(self, o: Self) -> Self {
                I4(std::array::from_fn(|l| self.0[l].max(o.0[l])))
            }
            #[inline(always)]
            pub fn ge(self, o: Self) -> Self {
                I4(std::array::from_fn(|l| -i32::from(self.0[l] >= o.0[l])))
            }
            #[inline(always)]
            pub fn eq(self, o: Self) -> Self {
                I4(std::array::from_fn(|l| -i32::from(self.0[l] == o.0[l])))
            }
            #[inline(always)]
            pub fn select(mask: Self, a: Self, b: Self) -> Self {
                I4(std::array::from_fn(|l| (a.0[l] & mask.0[l]) | (b.0[l] & !mask.0[l])))
            }
            #[inline(always)]
            pub fn mask_to_one(mask: Self) -> Self {
                I4(std::array::from_fn(|l| mask.0[l].wrapping_neg()))
            }
            #[inline(always)]
            pub fn and(self, o: Self) -> Self {
                I4(std::array::from_fn(|l| self.0[l] & o.0[l]))
            }
            #[inline(always)]
            pub fn shift_up(self, fill: Self) -> Self {
                I4([fill.0[3], self.0[0], self.0[1], self.0[2]])
            }
            #[inline(always)]
            pub fn shift_down(self, fill: Self) -> Self {
                I4([self.0[1], self.0[2], self.0[3], fill.0[0]])
            }
            #[inline(always)]
            pub fn sra1(self) -> Self {
                I4(std::array::from_fn(|l| self.0[l] >> 1))
            }
        }
    }
    pub use imp::I4;
}
use lane::I4;

/// Per-row state of the lane kernel: the previous column's cell (`s`) and the
/// horizontal gap cell (`h`), with their statistics.
#[derive(Clone, Copy, Default)]
struct Row {
    sv: V,
    sa: V,
    sb: V,
    hv: V,
    ha: V,
    hb: V,
}

#[derive(Default)]
pub(crate) struct LaneScratch {
    rows: Vec<Row>,
    profile: Vec<V>,
}

/// Substitution score of an idle lane: drives every cell to zero.
const IDLE_SCORE: i32 = -(1 << 20);

/// One subject of [`stat_full_sw_lane_jobs`] with the arguments
/// `stat_full_sw` would get for it.
#[derive(Clone, Copy)]
pub(crate) struct LaneJob<'a> {
    pub subject: &'a [Letter],
    /// Replaces the shared table and disables the query bias for this
    /// subject, as `stat_full_sw`'s `target_matrix`.
    pub matrix: Option<&'a TargetMatrix>,
    pub gap_open: i32,
    pub gap_extend: i32,
}

/// `stat_full_sw` for many subjects sharing one substitution table and gap
/// penalties (no target matrices). Subjects are streamed through `LANES`
/// vector lanes; a lane is refilled with the next subject as soon as its
/// current one ends. The arithmetic is the per-lane `stat_full_sw`
/// recurrence, so each result equals `stat_full_sw` on that subject.
#[cfg_attr(not(test), allow(dead_code))]
#[allow(clippy::too_many_arguments)]
pub(crate) fn stat_full_sw_lanes(
    query: &[Letter],
    subjects: &[&[Letter]],
    table: &[i32; 32 * 32],
    gap_open: i32,
    gap_extend: i32,
    query_cbs: &[i8],
    kind: StatKind,
    scratch: &mut LaneScratch,
) -> Vec<StatResult> {
    let jobs: Vec<LaneJob<'_>> = subjects
        .iter()
        .map(|&subject| LaneJob {
            subject,
            matrix: None,
            gap_open,
            gap_extend,
        })
        .collect();
    stat_full_sw_lane_jobs(query, &jobs, table, query_cbs, kind, scratch)
}

/// [`stat_full_sw_lanes`] where each subject may carry its own
/// (composition-adjusted) matrix and gap penalties; each result equals
/// `stat_full_sw` on that subject with those arguments. `table` is used for
/// subjects without a matrix.
pub(crate) fn stat_full_sw_lane_jobs(
    query: &[Letter],
    jobs: &[LaneJob<'_>],
    table: &[i32; 32 * 32],
    query_cbs: &[i8],
    kind: StatKind,
    scratch: &mut LaneScratch,
) -> Vec<StatResult> {
    // Round 25 (PM-3): with one or two subjects most lanes would idle; run
    // each subject through all lanes as row blocks instead (`wave_impl`).
    let live = jobs.iter().filter(|job| !job.subject.is_empty()).count();
    if query.len() >= WAVE_MIN_ROWS && (1..=2).contains(&live) {
        let mut results = vec![StatResult::default(); jobs.len()];
        for (job, result) in jobs.iter().zip(results.iter_mut()) {
            if job.subject.is_empty() {
                continue;
            }
            *result = match kind {
                StatKind::None => wave_impl::<0>(query, job, table, query_cbs, scratch),
                StatKind::Forward => wave_impl::<1>(query, job, table, query_cbs, scratch),
                StatKind::Backward => wave_impl::<2>(query, job, table, query_cbs, scratch),
            };
        }
        return results;
    }
    match kind {
        StatKind::None => lanes_impl::<0>(query, jobs, table, query_cbs, scratch),
        StatKind::Forward => lanes_impl::<1>(query, jobs, table, query_cbs, scratch),
        StatKind::Backward => lanes_impl::<2>(query, jobs, table, query_cbs, scratch),
    }
}

/// Shortest query for which `wave_impl` replaces idle lanes (every row block
/// then has rows).
const WAVE_MIN_ROWS: usize = 64;

/// `stat_full_sw` of one subject on all `LANES` lanes: the query is split
/// into `LANES` row blocks and lane `k` computes block `k` of column `t - k`
/// at step `t` (a wavefront). Block `k` needs, from block `k - 1`, the bottom
/// cell and vertical gap of the same column (one step earlier: passed on by
/// a lane shift) and the bottom cell of the previous column (the diagonal of
/// its top row, kept in its row state from the step before). The column
/// maxima of the blocks are merged in block order (the last row with the
/// maximum, as `VectorRowCounter`), and the columns are scanned in order
/// (the first column with a strictly higher maximum). Every cell is the
/// cell of `stat_full_sw`, so is the result.
fn wave_impl<const K: u8>(
    query: &[Letter],
    job: &LaneJob<'_>,
    table: &[i32; 32 * 32],
    query_cbs: &[i8],
    scratch: &mut LaneScratch,
) -> StatResult {
    let qlen = query.len();
    let subject = job.subject;
    let slen = subject.len();
    let block = qlen.div_ceil(LANES);
    // Rows of the last block; the others have `block` rows.
    let last_rows = qlen - (LANES - 1) * block;
    debug_assert!(last_rows >= 1 && last_rows <= block);
    let LaneScratch { rows, profile } = scratch;
    rows.clear();
    rows.resize(block + 1, Row::default());
    // Per block row: the query letter index, raw letter and bias of each
    // lane's row (padding rows of the last block: letter 0, no bias).
    profile.clear();
    let use_cbs = job.matrix.is_none() && !query_cbs.is_empty();
    let lane_row = |r: usize, k: usize| k * block + r;
    let mut qidx: Vec<[usize; LANES]> = Vec::with_capacity(block);
    let mut qraw: Vec<V> = Vec::with_capacity(block);
    let mut bias: Vec<V> = Vec::with_capacity(block);
    for r in 0..block {
        let mut idx = [0usize; LANES];
        // Never equal to a subject letter (nor to an idle lane's `i32::MIN`).
        let mut raw = [i32::MIN + 1; LANES];
        let mut b = [0i32; LANES];
        for k in 0..LANES {
            let i = lane_row(r, k);
            if i < qlen {
                idx[k] = (query[i] & LETTER_MASK) as usize;
                raw[k] = i32::from(query[i]);
                if use_cbs {
                    b[k] = i32::from(query_cbs[i]);
                }
            }
        }
        qidx.push(idx);
        qraw.push(raw);
        bias.push(b);
    }
    let zero = I4::splat(0);
    let one = I4::splat(1);
    let go = I4::splat(job.gap_open);
    let ge = I4::splat(job.gap_extend);
    // Lanes whose row `r` is a query row: all but the last lane's padding.
    let all = I4::splat(-1);
    let mut pad = [-1i32; LANES];
    pad[LANES - 1] = 0;
    let pad = I4::load(&pad);
    // Bottom cell and vertical gap of each block after the last step.
    let (mut out_lv, mut out_la, mut out_lb) = (zero, zero, zero);
    let (mut out_vv, mut out_va, mut out_vb) = (zero, zero, zero);
    // Partial column maxima (value, query row, statistics) of the last
    // `LANES` columns, merged block by block.
    let mut pending = [(0i32, 0usize, 0i32, 0i32); LANES];
    let mut best = 0i32;
    let mut result = StatResult::default();
    let mut columns = [[0i32; 32]; LANES];
    for t in 0..slen + LANES - 1 {
        // A lane starts its first column on zero state.
        if (1..LANES).contains(&t) {
            for row in rows.iter_mut() {
                row.sv[t] = 0;
                row.sa[t] = 0;
                row.sb[t] = 0;
                row.hv[t] = 0;
                row.ha[t] = 0;
                row.hb[t] = 0;
            }
        }
        let mut letter = [i32::MIN; LANES];
        for k in 0..LANES {
            let Some(c) = t.checked_sub(k).filter(|&c| c < slen) else {
                continue;
            };
            let s = subject[c];
            letter[k] = i32::from(s);
            let sl = (s & LETTER_MASK) as usize;
            for (ql, entry) in columns[k].iter_mut().enumerate() {
                *entry = match job.matrix {
                    Some(matrix) => i32::from(matrix.scores[sl * 32 + ql]),
                    None => table[ql * 32 + sl],
                };
            }
        }
        let letter = I4::load(&letter);
        // Block k starts below block k - 1 (lane 0 below the matrix edge).
        let mut lv = out_lv.shift_up(zero);
        let mut la = out_la.shift_up(zero);
        let mut lb = out_lb.shift_up(zero);
        let mut vv = out_vv.shift_up(zero);
        let mut va = out_va.shift_up(zero);
        let mut vb = out_vb.shift_up(zero);
        let mut col_best = zero;
        let mut i_max = zero;
        for r in 0..block {
            let row = &mut rows[r];
            let idx = &qidx[r];
            let prof = I4::load(&[
                columns[0][idx[0]],
                columns[1][idx[1]],
                columns[2][idx[2]],
                columns[3][idx[3]],
            ]);
            let mut cv = I4::load(&row.sv).add(prof).add(I4::load(&bias[r]));
            let mut ca = I4::load(&row.sa);
            let mut cb = I4::load(&row.sb);
            let mut hv = I4::load(&row.hv);
            let mut ha = I4::load(&row.ha);
            let mut hb = I4::load(&row.hb);
            if K == 1 {
                let id = I4::mask_to_one(letter.eq(I4::load(&qraw[r])));
                ca = ca.add(id);
                cb = cb.add(one);
                hb = hb.add(one);
                vb = vb.add(one);
            } else if K == 2 {
                let id = I4::mask_to_one(letter.eq(I4::load(&qraw[r])));
                ca = ca.add(one.sub(id));
            }
            let t1 = hv.ge(cv);
            cv = cv.max(hv);
            if K != 0 {
                ca = I4::select(t1, ha, ca);
                cb = I4::select(t1, hb, cb);
            }
            let t2 = vv.ge(cv);
            cv = cv.max(vv).max(zero);
            if K != 0 {
                ca = I4::select(t2, va, ca);
                cb = I4::select(t2, vb, cb);
            }
            // VectorRowCounter over the block's query rows.
            let counted = cv.and(if r < last_rows { all } else { pad });
            col_best = col_best.max(counted);
            i_max = I4::select(col_best.eq(counted), I4::splat(r as i32), i_max);
            vv = vv.sub(ge);
            hv = hv.sub(ge);
            let ov = cv.sub(go);
            let oa = ca;
            let ob = if K == 2 { cb.add(one) } else { cb };
            if K != 0 {
                let z = cv.eq(zero);
                ca = I4::select(z, zero, ca);
                cb = I4::select(z, zero, cb);
            }
            let t3 = ov.ge(hv);
            hv = hv.max(ov);
            if K != 0 {
                ha = I4::select(t3, oa, ha);
                hb = I4::select(t3, ob, hb);
            }
            let t4 = ov.ge(vv);
            vv = vv.max(ov);
            if K != 0 {
                va = I4::select(t4, oa, va);
                vb = I4::select(t4, ob, vb);
            }
            hv.store(&mut row.hv);
            lv.store(&mut row.sv);
            lv = cv;
            if K != 0 {
                ha.store(&mut row.ha);
                hb.store(&mut row.hb);
                la.store(&mut row.sa);
                lb.store(&mut row.sb);
                la = ca;
                lb = cb;
            }
        }
        {
            let row = &mut rows[block];
            lv.store(&mut row.sv);
            la.store(&mut row.sa);
            lb.store(&mut row.sb);
        }
        (out_lv, out_la, out_lb) = (lv, la, lb);
        (out_vv, out_va, out_vb) = (vv, va, vb);
        let mut cb_arr = [0; LANES];
        let mut im_arr = [0; LANES];
        col_best.store(&mut cb_arr);
        i_max.store(&mut im_arr);
        for k in 0..LANES {
            let Some(c) = t.checked_sub(k).filter(|&c| c < slen) else {
                continue;
            };
            let r = im_arr[k] as usize;
            let cell = (cb_arr[k], lane_row(r, k), rows[r + 1].sa[k], rows[r + 1].sb[k]);
            let slot = &mut pending[c % LANES];
            if k == 0 || cell.0 >= slot.0 {
                *slot = cell;
            }
            if k == LANES - 1 {
                // Column `c` is complete.
                let (v, i, a, b) = *slot;
                if v > best {
                    best = v;
                    result = StatResult {
                        score: v,
                        max_i: i as i32,
                        max_j: c as i32,
                        a: if K == 0 { 0 } else { a },
                        b: if K == 0 { 0 } else { b },
                    };
                }
            }
        }
    }
    result
}

fn lanes_impl<const K: u8>(
    query: &[Letter],
    jobs: &[LaneJob<'_>],
    table: &[i32; 32 * 32],
    query_cbs: &[i8],
    scratch: &mut LaneScratch,
) -> Vec<StatResult> {
    let qlen = query.len();
    let mut results = vec![StatResult::default(); jobs.len()];
    if qlen == 0 || jobs.is_empty() {
        return results;
    }
    let all_standard = jobs.iter().all(|job| job.matrix.is_none());
    let LaneScratch { rows, profile } = scratch;
    rows.clear();
    rows.resize(qlen + 1, Row::default());
    profile.clear();
    profile.resize(32, [0; LANES]);
    // Per row: substitution profile index, query bias and raw query letter.
    let qidx: Vec<u8> = query.iter().map(|&q| (q & LETTER_MASK) as u8).collect();
    let bias: Vec<i32> = (0..qlen)
        .map(|i| if query_cbs.is_empty() { 0 } else { i32::from(query_cbs[i]) })
        .collect();
    let qraw: Vec<i32> = query.iter().map(|&q| i32::from(q)).collect();

    let mut lane_job = [usize::MAX; LANES];
    let mut lane_pos = [0usize; LANES];
    let mut best = [0i32; LANES];
    let mut next = 0usize;
    let take_next = |next: &mut usize| -> usize {
        while *next < jobs.len() && jobs[*next].subject.is_empty() {
            *next += 1;
        }
        if *next < jobs.len() {
            *next += 1;
            *next - 1
        } else {
            usize::MAX
        }
    };
    for job in lane_job.iter_mut() {
        *job = take_next(&mut next);
    }
    let zero = I4::splat(0);
    let one = I4::splat(1);
    while lane_job.iter().any(|&j| j != usize::MAX) {
        let mut letter = [i32::MIN; LANES];
        let mut lane_go = [0i32; LANES];
        let mut lane_ge = [0i32; LANES];
        let mut lane_cbs = [-1i32; LANES];
        for l in 0..LANES {
            if lane_job[l] == usize::MAX {
                for p in profile.iter_mut() {
                    p[l] = IDLE_SCORE;
                }
            } else {
                let job = &jobs[lane_job[l]];
                let s = job.subject[lane_pos[l]];
                letter[l] = i32::from(s);
                lane_go[l] = job.gap_open;
                lane_ge[l] = job.gap_extend;
                let sl = (s & LETTER_MASK) as usize;
                if let Some(matrix) = job.matrix {
                    lane_cbs[l] = 0;
                    for (ql, p) in profile.iter_mut().enumerate() {
                        p[l] = i32::from(matrix.scores[sl * 32 + ql]);
                    }
                } else {
                    for (ql, p) in profile.iter_mut().enumerate() {
                        p[l] = table[ql * 32 + sl];
                    }
                }
            }
        }
        let go = I4::load(&lane_go);
        let ge = I4::load(&lane_ge);
        let cbs_lanes = I4::load(&lane_cbs);
        let letter = I4::load(&letter);
        let (mut vv, mut va, mut vb) = (zero, zero, zero);
        let (mut lv, mut la, mut lb) = (zero, zero, zero);
        let mut col_best = zero;
        let mut i_max = zero;
        let mut row_index = zero;
        for i in 0..qlen {
            let row = &mut rows[i];
            let prof = I4::load(&profile[qidx[i] as usize & 31]);
            let row_bias = if all_standard {
                I4::splat(bias[i])
            } else {
                I4::select(cbs_lanes, I4::splat(bias[i]), zero)
            };
            let mut cv = I4::load(&row.sv).add(prof).add(row_bias);
            let mut ca = I4::load(&row.sa);
            let mut cb = I4::load(&row.sb);
            let mut hv = I4::load(&row.hv);
            let mut ha = I4::load(&row.ha);
            let mut hb = I4::load(&row.hb);
            if K == 1 {
                let id = I4::mask_to_one(letter.eq(I4::splat(qraw[i])));
                ca = ca.add(id);
                cb = cb.add(one);
                hb = hb.add(one);
                vb = vb.add(one);
            } else if K == 2 {
                let id = I4::mask_to_one(letter.eq(I4::splat(qraw[i])));
                ca = ca.add(one.sub(id));
            }
            // set_max(current, hgap); set_max(current, vgap); saturate
            let t = hv.ge(cv);
            cv = cv.max(hv);
            if K != 0 {
                ca = I4::select(t, ha, ca);
                cb = I4::select(t, hb, cb);
            }
            let t = vv.ge(cv);
            cv = cv.max(vv).max(zero);
            if K != 0 {
                ca = I4::select(t, va, ca);
                cb = I4::select(t, vb, cb);
            }
            // VectorRowCounter
            col_best = col_best.max(cv);
            i_max = I4::select(col_best.eq(cv), row_index, i_max);
            row_index = row_index.add(one);
            vv = vv.sub(ge);
            hv = hv.sub(ge);
            let ov = cv.sub(go);
            let oa = ca;
            let ob = if K == 2 { cb.add(one) } else { cb };
            if K != 0 {
                let z = cv.eq(zero);
                ca = I4::select(z, zero, ca);
                cb = I4::select(z, zero, cb);
            }
            let t = ov.ge(hv);
            hv = hv.max(ov);
            if K != 0 {
                ha = I4::select(t, oa, ha);
                hb = I4::select(t, ob, hb);
            }
            let t = ov.ge(vv);
            vv = vv.max(ov);
            if K != 0 {
                va = I4::select(t, oa, va);
                vb = I4::select(t, ob, vb);
            }
            hv.store(&mut row.hv);
            lv.store(&mut row.sv);
            lv = cv;
            if K != 0 {
                ha.store(&mut row.ha);
                hb.store(&mut row.hb);
                la.store(&mut row.sa);
                lb.store(&mut row.sb);
                la = ca;
                lb = cb;
            }
        }
        {
            let row = &mut rows[qlen];
            lv.store(&mut row.sv);
            la.store(&mut row.sa);
            lb.store(&mut row.sb);
        }
        let mut cb_arr = [0; LANES];
        let mut im_arr = [0; LANES];
        col_best.store(&mut cb_arr);
        i_max.store(&mut im_arr);
        for l in 0..LANES {
            let job = lane_job[l];
            if job == usize::MAX {
                continue;
            }
            if cb_arr[l] > best[l] {
                best[l] = cb_arr[l];
                let im = im_arr[l] as usize;
                results[job] = StatResult {
                    score: cb_arr[l],
                    max_i: im_arr[l],
                    max_j: lane_pos[l] as i32,
                    a: rows[im + 1].sa[l],
                    b: rows[im + 1].sb[l],
                };
            }
            lane_pos[l] += 1;
            if lane_pos[l] == jobs[job].subject.len() {
                lane_job[l] = take_next(&mut next);
                lane_pos[l] = 0;
                best[l] = 0;
                for r in rows.iter_mut() {
                    r.sv[l] = 0;
                    r.sa[l] = 0;
                    r.sb[l] = 0;
                    r.hv[l] = 0;
                    r.ha[l] = 0;
                    r.hb[l] = 0;
                }
            }
        }
    }
    results
}

/// Cells of [`stat_banded_sw`], indexed by diagonal: the score cell and the
/// horizontal gap cell of one band diagonal, with their statistics.
#[derive(Clone, Copy)]
struct BandCell {
    hv: i32,
    ha: i32,
    hb: i32,
    ev: i32,
    ea: i32,
    eb: i32,
}

#[derive(Default)]
pub(crate) struct BandScratch {
    cells: Vec<BandCell>,
    score_cells: Vec<(i32, i32)>,
    qidx: Vec<u8>,
    bias: Vec<i32>,
    wave: Vec<WaveCell>,
    profile: WaveProfile,
    masked: Vec<V>,
}

/// Banded counterpart of [`stat_full_sw`]: upstream `BandedSwipe::swipe`
/// (`dp/swipe/banded_swipe.h`) with `Matrix<Cell>` and the cells of
/// `stat_cell.h`, which upstream runs for bins `SCORE_BINS..BINS` of a banded
/// extension (DP above `--max-swipe-dp`, no transcript requested). Memory is
/// O(band): no traceback matrix.
///
/// The band is the diagonals `d_begin..d_end` (diagonal = query row - subject
/// column), as in the banded traceback recurrence (`banded_sw_table_range`):
/// the same cells, scores, boundary values (cells outside the band or the
/// matrix are zero, gap cells entering from outside are -inf) and best-cell
/// rule (`VectorRowCounter`: the last row of a column with the column
/// maximum, the first column with a strictly higher maximum), so score and end
/// coordinates equal that recurrence's. The statistics follow the cells of
/// `stat_full_sw`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn stat_banded_sw(
    query: &[Letter],
    subject: &[Letter],
    d_begin: i32,
    d_end: i32,
    table: &[i32; 32 * 32],
    gap_open: i32,
    gap_extend: i32,
    query_cbs: &[i8],
    target_matrix: Option<&TargetMatrix>,
    kind: StatKind,
    scratch: &mut BandScratch,
) -> StatResult {
    let width = i64::from(d_end) - i64::from(d_begin);
    if width >= BAND_WAVE_MIN_WIDTH && width <= query.len() as i64 && !subject.is_empty() {
        let wave = match kind {
            StatKind::None => banded_wave_impl::<0>(
                query, subject, d_begin, d_end, table, gap_open, gap_extend, query_cbs,
                target_matrix, scratch,
            ),
            StatKind::Forward => banded_wave_impl::<1>(
                query, subject, d_begin, d_end, table, gap_open, gap_extend, query_cbs,
                target_matrix, scratch,
            ),
            StatKind::Backward => banded_wave_impl::<2>(
                query, subject, d_begin, d_end, table, gap_open, gap_extend, query_cbs,
                target_matrix, scratch,
            ),
        };
        if let Some(r) = wave {
            return r;
        }
    }
    match kind {
        StatKind::None => banded_score_impl(
            query, subject, d_begin, d_end, table, gap_open, gap_extend, query_cbs,
            target_matrix, scratch,
        ),
        StatKind::Forward => banded_impl::<1>(
            query, subject, d_begin, d_end, table, gap_open, gap_extend, query_cbs,
            target_matrix, scratch,
        ),
        StatKind::Backward => banded_impl::<2>(
            query, subject, d_begin, d_end, table, gap_open, gap_extend, query_cbs,
            target_matrix, scratch,
        ),
    }
}

#[allow(clippy::too_many_arguments)]
fn banded_impl<const K: u8>(
    query: &[Letter],
    subject: &[Letter],
    d_begin: i32,
    d_end: i32,
    table: &[i32; 32 * 32],
    gap_open: i32,
    gap_extend: i32,
    query_cbs: &[i8],
    target_matrix: Option<&TargetMatrix>,
    scratch: &mut BandScratch,
) -> StatResult {
    let mut result = StatResult::default();
    let qlen = query.len() as i64;
    if qlen == 0 || subject.is_empty() || d_end <= d_begin {
        return result;
    }
    // Far below any reachable score; one gap extension cannot wrap it, and
    // every gap cell is recomputed from a cell before it is extended again.
    let neg_inf = i32::MIN / 4;
    let width = (d_end - d_begin) as usize;
    let BandScratch {
        cells, qidx, bias, ..
    } = scratch;
    cells.clear();
    // Position `width` is the gap cell entering from the diagonal above the
    // band: never written, so it stays -inf.
    cells.resize(
        width + 1,
        BandCell {
            hv: 0,
            ha: 0,
            hb: 0,
            ev: neg_inf,
            ea: 0,
            eb: 0,
        },
    );
    let use_cbs = target_matrix.is_none() && !query_cbs.is_empty();
    qidx.clear();
    qidx.extend(query.iter().map(|&q| (q & LETTER_MASK) as u8));
    bias.clear();
    bias.extend((0..query.len()).map(|i| if use_cbs { i32::from(query_cbs[i]) } else { 0 }));
    let mut best = 0i32;
    let mut column_scores = [0i32; 32];
    for (jj, &s) in subject.iter().enumerate() {
        let j = jj as i64;
        let lo = (i64::from(d_begin) + j).max(0);
        let hi = (i64::from(d_end) - 1 + j).min(qlen - 1);
        if lo > hi {
            if lo >= qlen {
                // The band has left the matrix; no later column has cells.
                break;
            }
            continue;
        }
        let sl = (s & LETTER_MASK) as usize;
        for (ql, entry) in column_scores.iter_mut().enumerate() {
            *entry = match target_matrix {
                Some(matrix) => i32::from(matrix.scores[sl * 32 + ql]),
                None => table[ql * 32 + sl],
            };
        }
        let sraw = i32::from(s);
        // Diagonal index of row `lo`: k = row - column - d_begin.
        let k0 = (lo - j - i64::from(d_begin)) as usize;
        let rows = (hi - lo + 1) as usize;
        let lo = lo as usize;
        let qidx = &qidx[lo..lo + rows];
        let qraw = &query[lo..lo + rows];
        let bias = &bias[lo..lo + rows];
        let band = &mut cells[k0..k0 + rows + 1];
        let (mut vv, mut va, mut vb) = (neg_inf, 0i32, 0i32);
        let mut col_best = 0i32;
        let mut col_row = 0usize;
        // `band[r + 1]` is read once: as the left gap cell of row `r` and,
        // still unchanged, as the diagonal cell of row `r + 1`.
        let mut left = band[0];
        for r in 0..rows {
            let diag = left;
            left = band[r + 1];
            let mut cv = diag.hv + column_scores[qidx[r] as usize & 31] + bias[r];
            let (mut ca, mut cb) = (diag.ha, diag.hb);
            let (mut hv, mut ha, mut hb) = (left.ev, left.ea, left.eb);
            if K == 1 {
                ca += i32::from(i32::from(qraw[r]) == sraw);
                cb += 1;
                hb += 1;
                vb += 1;
            } else if K == 2 {
                ca += i32::from(i32::from(qraw[r]) != sraw);
            }
            // set_max(current, hgap); set_max(current, vgap); saturate.
            if hv >= cv {
                cv = hv;
                ca = ha;
                cb = hb;
            }
            if vv >= cv {
                cv = vv;
                ca = va;
                cb = vb;
            }
            cv = cv.max(0);
            // VectorRowCounter: the last row with the column maximum.
            if cv >= col_best {
                col_best = cv;
                col_row = r;
            }
            vv -= gap_extend;
            hv -= gap_extend;
            let ov = cv - gap_open;
            let ob = if K == 2 { cb + 1 } else { cb };
            if ov >= hv {
                hv = ov;
                ha = ca;
                hb = ob;
            }
            if ov >= vv {
                vv = ov;
                va = ca;
                vb = ob;
            }
            if cv == 0 {
                ca = 0;
                cb = 0;
            }
            band[r] = BandCell {
                hv: cv,
                ha: ca,
                hb: cb,
                ev: hv,
                ea: ha,
                eb: hb,
            };
        }
        if col_best > best {
            best = col_best;
            // The stored cell of that row (positive, so its statistics were
            // not zeroed), as upstream's `extract_stats(dp[max_band_row])`.
            let cell = band[col_row];
            result = StatResult {
                score: col_best,
                max_i: (lo + col_row) as i32,
                max_j: jj as i32,
                a: cell.ha,
                b: cell.hb,
            };
        }
    }
    result
}

/// Narrowest band (diagonals) for which [`banded_wave_impl`] replaces the
/// scalar banded recurrence: every lane block then has at least 16 rows.
const BAND_WAVE_MIN_WIDTH: i64 = 64;

/// Profile scores are stored doubled in `i16` with the identity bit below
/// them; a table or bias outside this range takes the scalar recurrence.
const BAND_WAVE_SCORE_LIMIT: i64 = 1 << 14;

/// Query profile of [`banded_wave_impl`]: per raw subject letter, the score
/// of each query row (with the query bias) doubled plus the identity bit
/// (raw letters, as the scalar kernel compares them). Rows are built on
/// demand and kept for the next target with the same query, table and bias
/// (compared by content); a target matrix gets its own profile.
#[derive(Default)]
struct WaveProfile {
    query: Vec<Letter>,
    bias: Vec<i8>,
    table: Vec<i32>,
    reusable: bool,
    /// Row index of each raw subject letter, `u16::MAX` if not built.
    slot: Vec<u16>,
    rows: Vec<i16>,
}

impl WaveProfile {
    /// Keep the rows if they were built for these arguments, else start
    /// over. `bias` is the query bias in use (empty if none).
    fn prepare(
        &mut self,
        query: &[Letter],
        table: &[i32; 32 * 32],
        bias: &[i8],
        target_matrix: Option<&TargetMatrix>,
    ) {
        let reusable = target_matrix.is_none();
        if reusable
            && self.reusable
            && self.query == query
            && self.bias == bias
            && self.table[..] == table[..]
        {
            return;
        }
        self.reusable = reusable;
        self.query.clear();
        self.bias.clear();
        self.table.clear();
        if reusable {
            self.query.extend_from_slice(query);
            self.bias.extend_from_slice(bias);
            self.table.extend_from_slice(table);
        }
        self.slot.clear();
        self.slot.resize(256, u16::MAX);
        self.rows.clear();
    }

    /// Offset of the row of raw subject letter `s` in `rows` (built if
    /// needed); `None` if a score is outside `BAND_WAVE_SCORE_LIMIT`.
    fn row(
        &mut self,
        s: Letter,
        query: &[Letter],
        table: &[i32; 32 * 32],
        bias: &[i8],
        target_matrix: Option<&TargetMatrix>,
    ) -> Option<usize> {
        let k = s as u8 as usize;
        if self.slot[k] != u16::MAX {
            return Some(usize::from(self.slot[k]) * query.len());
        }
        let sl = (s & LETTER_MASK) as usize;
        let column: [i64; 32] = std::array::from_fn(|ql| match target_matrix {
            Some(matrix) => i64::from(matrix.scores[sl * 32 + ql]),
            None => i64::from(table[ql * 32 + sl]),
        });
        let start = self.rows.len();
        self.rows.reserve(query.len());
        for (i, &q) in query.iter().enumerate() {
            let mut score = column[(q & LETTER_MASK) as usize];
            if !bias.is_empty() {
                score += i64::from(bias[i]);
            }
            if !(-BAND_WAVE_SCORE_LIMIT..BAND_WAVE_SCORE_LIMIT).contains(&score) {
                self.rows.truncate(start);
                return None;
            }
            self.rows.push(score as i16 * 2 + i16::from(q == s));
        }
        // At most 256 rows: one per raw letter value.
        self.slot[k] = (start / query.len()) as u16;
        Some(start)
    }
}

/// One block row of [`banded_wave_impl`]: lane `b` holds band diagonal
/// `b * m + r` (`m` rows per block), with the fields of [`BandCell`].
#[derive(Clone, Copy)]
struct WaveCell {
    hv: V,
    ha: V,
    hb: V,
    ev: V,
    ea: V,
    eb: V,
}

/// A [`WaveCell`] in registers (`K == 0` uses `hv` and `ev` only).
#[derive(Clone, Copy)]
struct Cell6 {
    hv: I4,
    ha: I4,
    hb: I4,
    ev: I4,
    ea: I4,
    eb: I4,
}

impl Cell6 {
    #[inline(always)]
    fn load<const K: u8>(c: &WaveCell, zero: I4) -> Self {
        if K == 0 {
            Cell6 {
                hv: I4::load(&c.hv),
                ha: zero,
                hb: zero,
                ev: I4::load(&c.ev),
                ea: zero,
                eb: zero,
            }
        } else {
            Cell6 {
                hv: I4::load(&c.hv),
                ha: I4::load(&c.ha),
                hb: I4::load(&c.hb),
                ev: I4::load(&c.ev),
                ea: I4::load(&c.ea),
                eb: I4::load(&c.eb),
            }
        }
    }

    #[inline(always)]
    fn store<const K: u8>(self, c: &mut WaveCell) {
        self.hv.store(&mut c.hv);
        self.ev.store(&mut c.ev);
        if K != 0 {
            self.ha.store(&mut c.ha);
            self.hb.store(&mut c.hb);
            self.ea.store(&mut c.ea);
            self.eb.store(&mut c.eb);
        }
    }

    #[inline(always)]
    fn select<const K: u8>(mask: I4, a: Self, b: Self) -> Self {
        Cell6 {
            hv: I4::select(mask, a.hv, b.hv),
            ev: I4::select(mask, a.ev, b.ev),
            ha: if K == 0 { a.ha } else { I4::select(mask, a.ha, b.ha) },
            hb: if K == 0 { a.hb } else { I4::select(mask, a.hb, b.hb) },
            ea: if K == 0 { a.ea } else { I4::select(mask, a.ea, b.ea) },
            eb: if K == 0 { a.eb } else { I4::select(mask, a.eb, b.eb) },
        }
    }

    /// Lane `b` takes lane `b + 1`'s cell; the last lane takes `fill`.
    #[inline(always)]
    fn shift_down(self, fill: Self) -> Self {
        Cell6 {
            hv: self.hv.shift_down(fill.hv),
            ha: self.ha.shift_down(fill.ha),
            hb: self.hb.shift_down(fill.hb),
            ev: self.ev.shift_down(fill.ev),
            ea: self.ea.shift_down(fill.ea),
            eb: self.eb.shift_down(fill.eb),
        }
    }
}

/// The per-column state a lane hands to the next lane (the next block of
/// the same column): the vertical gap cell with its statistics and the
/// column maximum so far (value, query row, statistics).
#[derive(Clone, Copy)]
struct WaveCarry {
    vv: I4,
    va: I4,
    vb: I4,
    best: I4,
    row: I4,
    a: I4,
    b: I4,
}

#[derive(Clone, Copy)]
struct WaveConsts {
    zero: I4,
    one: I4,
    neg_inf: I4,
    go: I4,
    ge: I4,
}

/// One cell row of [`banded_wave_impl`]: the cell of [`banded_impl`] (or
/// `banded_score_impl` for `K == 0`) in every lane. `p` is the profile
/// entry (score doubled, identity bit), `row` the query row of each lane's
/// cell. With `MASKED`, lanes outside `mask` keep their stored cell, do not
/// count towards the column maximum and pass on a fresh vertical gap cell
/// (cells outside the band or the matrix, which the scalar kernel never
/// visits). Returns the stored cell.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn wave_row<const K: u8, const MASKED: bool>(
    st: &mut WaveCarry,
    diag: Cell6,
    left: Cell6,
    p: I4,
    row: I4,
    mask: I4,
    c: WaveConsts,
    cell: &mut WaveCell,
) -> Cell6 {
    let WaveConsts { zero, one, neg_inf, go, ge } = c;
    let mut cv = diag.hv.add(p.sra1());
    let (mut ca, mut cb) = (diag.ha, diag.hb);
    let (mut hv, mut ha, mut hb) = (left.ev, left.ea, left.eb);
    if K == 1 {
        ca = ca.add(p.and(one));
        cb = cb.add(one);
        hb = hb.add(one);
        st.vb = st.vb.add(one);
    } else if K == 2 {
        ca = ca.add(one.sub(p.and(one)));
    }
    let t1 = hv.ge(cv);
    cv = cv.max(hv);
    if K != 0 {
        ca = I4::select(t1, ha, ca);
        cb = I4::select(t1, hb, cb);
    }
    let t2 = st.vv.ge(cv);
    cv = cv.max(st.vv).max(zero);
    if K != 0 {
        ca = I4::select(t2, st.va, ca);
        cb = I4::select(t2, st.vb, cb);
    }
    // VectorRowCounter: the last row with the column maximum.
    let counted = if MASKED { cv.and(mask) } else { cv };
    let up = counted.ge(st.best);
    st.best = st.best.max(counted);
    st.row = I4::select(up, row, st.row);
    if K != 0 {
        st.a = I4::select(up, ca, st.a);
        st.b = I4::select(up, cb, st.b);
    }
    st.vv = st.vv.sub(ge);
    hv = hv.sub(ge);
    let ov = cv.sub(go);
    let ob = if K == 2 { cb.add(one) } else { cb };
    let t3 = ov.ge(hv);
    hv = hv.max(ov);
    if K != 0 {
        ha = I4::select(t3, ca, ha);
        hb = I4::select(t3, ob, hb);
    }
    let t4 = ov.ge(st.vv);
    st.vv = st.vv.max(ov);
    if K != 0 {
        st.va = I4::select(t4, ca, st.va);
        st.vb = I4::select(t4, ob, st.vb);
        let z = cv.eq(zero);
        ca = I4::select(z, zero, ca);
        cb = I4::select(z, zero, cb);
    }
    let mut new = Cell6 {
        hv: cv,
        ha: ca,
        hb: cb,
        ev: hv,
        ea: ha,
        eb: hb,
    };
    if MASKED {
        new = Cell6::select::<K>(mask, new, Cell6::load::<K>(cell, zero));
        st.vv = I4::select(mask, st.vv, neg_inf);
        st.va = I4::select(mask, st.va, zero);
        st.vb = I4::select(mask, st.vb, zero);
    }
    new.store::<K>(cell);
    new
}

/// [`banded_impl`] (`K` 1/2) or `banded_score_impl` (`K` 0) of one subject
/// on all `LANES` lanes, for wide bands (round 28). The band diagonals are
/// split into `LANES` blocks of `m` diagonals and lane `b` computes block
/// `b` of column `t - b` at step `t` (a wavefront, as [`wave_impl`] for the
/// full matrix). In diagonal coordinates (`k` = row - column - `d_begin`) a
/// cell needs the diagonal cell (`k`, previous column: the lane's own block
/// from the step before), the vertical gap of `k - 1` in the same column
/// (the bottom of block `b - 1`, computed by lane `b - 1` one step earlier
/// and passed on by a lane shift with the column maximum so far) and the
/// horizontal gap of `k + 1` in the previous column. For the last row of a
/// block that is the first row of block `b + 1` in the previous column,
/// which lane `b + 1` computes in the same step, in its first row: it is
/// kept and passed down by a lane shift. Lanes outside the matrix, the band
/// or the subject are masked, so every lane block holds exactly the cells
/// the scalar kernel's band holds at that point, and every cell, column
/// maximum (merged block by block in row order) and the best cell (columns
/// completed in order by the last lane) equal the scalar kernel's.
///
/// `None` if a profile score is outside `BAND_WAVE_SCORE_LIMIT`.
#[allow(clippy::too_many_arguments)]
fn banded_wave_impl<const K: u8>(
    query: &[Letter],
    subject: &[Letter],
    d_begin: i32,
    d_end: i32,
    table: &[i32; 32 * 32],
    gap_open: i32,
    gap_extend: i32,
    query_cbs: &[i8],
    target_matrix: Option<&TargetMatrix>,
    scratch: &mut BandScratch,
) -> Option<StatResult> {
    let qlen = query.len();
    let slen = subject.len();
    let w = (i64::from(d_end) - i64::from(d_begin)) as usize;
    debug_assert!(w as i64 >= BAND_WAVE_MIN_WIDTH && qlen > 0 && slen > 0);
    let m = w.div_ceil(LANES);
    // Padding diagonals at the end of the last block.
    let pad = LANES * m - w;
    let neg_inf = i32::MIN / 4;
    let BandScratch {
        wave,
        profile,
        masked,
        ..
    } = scratch;

    // Profile rows of the subject letters.
    let use_cbs = target_matrix.is_none() && !query_cbs.is_empty();
    let bias = if use_cbs { &query_cbs[..qlen] } else { &[] };
    profile.prepare(query, table, bias, target_matrix);
    for &s in subject {
        profile.row(s, query, table, bias, target_matrix)?;
    }
    let slot = &profile.slot;
    let profile = &profile.rows;

    let fresh = WaveCell {
        hv: [0; LANES],
        ha: [0; LANES],
        hb: [0; LANES],
        ev: [neg_inf; LANES],
        ea: [0; LANES],
        eb: [0; LANES],
    };
    wave.clear();
    wave.resize(m, fresh);
    masked.clear();
    masked.resize(m, [0; LANES]);

    let c = WaveConsts {
        zero: I4::splat(0),
        one: I4::splat(1),
        neg_inf: I4::splat(neg_inf),
        go: I4::splat(gap_open),
        ge: I4::splat(gap_extend),
    };
    let zero = c.zero;
    let all = I4::splat(-1);
    let mut tail = [-1i32; LANES];
    tail[LANES - 1] = 0;
    let tail = I4::load(&tail);
    // The horizontal gap cell entering the last diagonal from above the band.
    let fill = Cell6::load::<K>(&fresh, zero);

    let (qlen_i, db) = (qlen as i64, i64::from(d_begin));
    // Columns with cells (the scalar kernel skips the others).
    let j0 = (1 - i64::from(d_end)).max(0);
    let j1 = (slen as i64).min(qlen_i - db);
    let mut result = StatResult::default();
    if j0 >= j1 {
        return Some(result);
    }
    let block_rows: [i64; LANES] =
        std::array::from_fn(|b| (m as i64).min(w as i64 - (b * m) as i64));
    let mut out = WaveCarry {
        vv: c.neg_inf,
        va: zero,
        vb: zero,
        best: zero,
        row: zero,
        a: zero,
        b: zero,
    };
    let mut best = 0i32;
    for t in j0..j1 + LANES as i64 - 1 {
        // Lane setup: valid rows `lo..=hi` of the lane's block, the query
        // row of its first block row, its profile row.
        let mut lo = [m as i32; LANES];
        let mut hi = [-1i32; LANES];
        let mut base = [0i64; LANES];
        let mut prow = [0usize; LANES];
        let mut full = true;
        for b in 0..LANES {
            let j = t - b as i64;
            let kb = (b * m) as i64;
            let first = kb + j + db;
            base[b] = first;
            if j < j0 || j >= j1 {
                full = false;
                continue;
            }
            let l = (-first).max(0);
            let h = (block_rows[b] - 1).min(qlen_i - 1 - first);
            if l > h {
                full = false;
                continue;
            }
            lo[b] = l as i32;
            hi[b] = h as i32;
            full &= l == 0 && h == block_rows[b] - 1;
            prow[b] = usize::from(slot[subject[j as usize] as u8 as usize]) * qlen;
        }
        if !full {
            // Profile entries of the valid rows (the masked rows' entries
            // are never used).
            for b in 0..LANES {
                for r in lo[b].max(0)..=hi[b] {
                    let i = (base[b] + i64::from(r)) as usize;
                    masked[r as usize][b] = i32::from(profile[prow[b] + i]);
                }
            }
        }
        let mut st = WaveCarry {
            vv: out.vv.shift_up(c.neg_inf),
            va: out.va.shift_up(zero),
            vb: out.vb.shift_up(zero),
            best: out.best.shift_up(zero),
            row: out.row.shift_up(zero),
            a: out.a.shift_up(zero),
            b: out.b.shift_up(zero),
        };
        // Rows of valid cells fit `i32` (they are query rows).
        let mut rowv = I4::load(&base.map(|x| x as i32));
        if full {
            // Every lane block is inside the matrix and the band (but the
            // last lane's padding rows).
            let p: [&[i16]; LANES] = std::array::from_fn(|b| {
                let o = prow[b] + base[b] as usize;
                &profile[o..o + block_rows[b] as usize]
            });
            let diag = Cell6::load::<K>(&wave[0], zero);
            let mut left = Cell6::load::<K>(&wave[1], zero);
            let pv = I4::load(&[0, 1, 2, 3].map(|b| i32::from(p[b][0])));
            let first = wave_row::<K, false>(&mut st, diag, left, pv, rowv, all, c, &mut wave[0]);
            let open_rows = (m - 1).min(m - pad);
            for r in 1..open_rows {
                rowv = rowv.add(c.one);
                let diag = left;
                left = Cell6::load::<K>(&wave[r + 1], zero);
                let pv = I4::load(&[0, 1, 2, 3].map(|b| i32::from(p[b][r])));
                wave_row::<K, false>(&mut st, diag, left, pv, rowv, all, c, &mut wave[r]);
            }
            for r in open_rows..m {
                rowv = rowv.add(c.one);
                let diag = left;
                left = if r + 1 < m {
                    Cell6::load::<K>(&wave[r + 1], zero)
                } else {
                    first.shift_down(fill)
                };
                let p3 = p[3].get(r).map_or(0, |&x| i32::from(x));
                let pv = I4::load(&[i32::from(p[0][r]), i32::from(p[1][r]), i32::from(p[2][r]), p3]);
                let mask = if r < m - pad { all } else { tail };
                wave_row::<K, true>(&mut st, diag, left, pv, rowv, mask, c, &mut wave[r]);
            }
        } else {
            let lov = I4::load(&lo);
            let hiv = I4::load(&hi);
            let row_mask = |r: usize| {
                let rv = I4::splat(r as i32);
                rv.ge(lov).and(hiv.ge(rv))
            };
            let diag = Cell6::load::<K>(&wave[0], zero);
            let mut left = Cell6::load::<K>(&wave[1], zero);
            let pv = I4::load(&masked[0]);
            let first =
                wave_row::<K, true>(&mut st, diag, left, pv, rowv, row_mask(0), c, &mut wave[0]);
            for r in 1..m {
                rowv = rowv.add(c.one);
                let diag = left;
                left = if r + 1 < m {
                    Cell6::load::<K>(&wave[r + 1], zero)
                } else {
                    first.shift_down(fill)
                };
                let pv = I4::load(&masked[r]);
                wave_row::<K, true>(&mut st, diag, left, pv, rowv, row_mask(r), c, &mut wave[r]);
            }
        }
        out = st;
        // The last lane has completed column `t - (LANES - 1)`.
        let col = t - (LANES as i64 - 1);
        if col >= j0 {
            let mut v = [0i32; LANES];
            out.best.store(&mut v);
            let col_best = v[LANES - 1];
            if col_best > best {
                best = col_best;
                out.row.store(&mut v);
                let max_i = v[LANES - 1];
                let (mut a, mut b) = (0, 0);
                if K != 0 {
                    out.a.store(&mut v);
                    a = v[LANES - 1];
                    out.b.store(&mut v);
                    b = v[LANES - 1];
                }
                result = StatResult {
                    score: col_best,
                    max_i,
                    max_j: col as i32,
                    a,
                    b,
                };
            }
        }
    }
    Some(result)
}

/// [`banded_impl`] without statistics: a score cell and a horizontal gap
/// value per diagonal.
#[allow(clippy::too_many_arguments)]
fn banded_score_impl(
    query: &[Letter],
    subject: &[Letter],
    d_begin: i32,
    d_end: i32,
    table: &[i32; 32 * 32],
    gap_open: i32,
    gap_extend: i32,
    query_cbs: &[i8],
    target_matrix: Option<&TargetMatrix>,
    scratch: &mut BandScratch,
) -> StatResult {
    let mut result = StatResult::default();
    let qlen = query.len() as i64;
    if qlen == 0 || subject.is_empty() || d_end <= d_begin {
        return result;
    }
    let neg_inf = i32::MIN / 4;
    let width = (d_end - d_begin) as usize;
    let BandScratch {
        score_cells: cells,
        qidx,
        bias,
        ..
    } = scratch;
    cells.clear();
    cells.resize(width + 1, (0, neg_inf));
    let use_cbs = target_matrix.is_none() && !query_cbs.is_empty();
    qidx.clear();
    qidx.extend(query.iter().map(|&q| (q & LETTER_MASK) as u8));
    bias.clear();
    bias.extend((0..query.len()).map(|i| if use_cbs { i32::from(query_cbs[i]) } else { 0 }));
    let mut best = 0i32;
    let mut column_scores = [0i32; 32];
    for (jj, &s) in subject.iter().enumerate() {
        let j = jj as i64;
        let lo = (i64::from(d_begin) + j).max(0);
        let hi = (i64::from(d_end) - 1 + j).min(qlen - 1);
        if lo > hi {
            if lo >= qlen {
                break;
            }
            continue;
        }
        let sl = (s & LETTER_MASK) as usize;
        for (ql, entry) in column_scores.iter_mut().enumerate() {
            *entry = match target_matrix {
                Some(matrix) => i32::from(matrix.scores[sl * 32 + ql]),
                None => table[ql * 32 + sl],
            };
        }
        let k0 = (lo - j - i64::from(d_begin)) as usize;
        let rows = (hi - lo + 1) as usize;
        let lo = lo as usize;
        let qidx = &qidx[lo..lo + rows];
        let bias = &bias[lo..lo + rows];
        let band = &mut cells[k0..k0 + rows + 1];
        let mut vv = neg_inf;
        let mut col_best = 0i32;
        let mut col_row = 0usize;
        let mut left = band[0];
        for r in 0..rows {
            let diag = left.0;
            left = band[r + 1];
            let mut hv = left.1;
            let cv = (diag + column_scores[qidx[r] as usize & 31] + bias[r])
                .max(hv)
                .max(vv)
                .max(0);
            if cv >= col_best {
                col_best = cv;
                col_row = r;
            }
            let ov = cv - gap_open;
            hv = (hv - gap_extend).max(ov);
            vv = (vv - gap_extend).max(ov);
            band[r] = (cv, hv);
        }
        if col_best > best {
            best = col_best;
            result = StatResult {
                score: col_best,
                max_i: (lo + col_row) as i32,
                max_j: jj as i32,
                a: 0,
                b: 0,
            };
        }
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stats::score_matrix::ScoreMatrix;

    fn run(q: &[Letter], s: &[Letter], kind: StatKind) -> StatResult {
        let m = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let go = m.gap_open() + m.gap_extend();
        stat_full_sw(
            q,
            s,
            m.matrix32(),
            go,
            m.gap_extend(),
            &[],
            None,
            kind,
            &mut StatScratch::default(),
        )
    }

    #[test]
    fn forward_and_backward_stats_of_an_ungapped_hit() {
        // A W W W A vs C W W W C: three identical W, flanks score negatively.
        let q = [0, 17, 17, 17, 0];
        let s = [4, 17, 17, 17, 4];
        let f = run(&q, &s, StatKind::Forward);
        assert_eq!((f.score, f.max_i, f.max_j, f.a, f.b), (33, 3, 3, 3, 3));
        let b = run(&q, &s, StatKind::Backward);
        assert_eq!((b.score, b.a, b.b), (33, 0, 0));
        let n = run(&q, &s, StatKind::None);
        assert_eq!((n.score, n.max_i, n.max_j, n.a, n.b), (33, 3, 3, 0, 0));
    }

    #[test]
    fn gapped_hit_counts_length_and_gap_openings() {
        // W x 8, then a 5-letter insertion in the query, then W x 8.
        let mut q = vec![17; 8];
        q.extend([0; 5]);
        q.extend(vec![17; 8]);
        let s = vec![17; 16];
        let f = run(&q, &s, StatKind::Forward);
        assert_eq!(f.score, 16 * 11 - 16);
        assert_eq!((f.a, f.b), (16, 21));
        let b = run(&q, &s, StatKind::Backward);
        assert_eq!((b.a, b.b), (0, 1));
    }
}

#[cfg(test)]
mod lane_tests {
    use super::*;
    use crate::stats::score_matrix::ScoreMatrix;

    #[test]
    fn lane_kernel_matches_scalar_kernel() {
        let m = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let go = m.gap_open() + m.gap_extend();
        let mut state = 12345u64;
        let mut rnd = |n: u64| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) % n
        };
        // Low-complexity alphabet so that ties and repeats are frequent.
        let query: Vec<Letter> = (0..157).map(|_| [0, 17, 4, 9][rnd(4) as usize]).collect();
        let cbs: Vec<i8> = (0..query.len()).map(|_| rnd(5) as i8 - 2).collect();
        let subjects: Vec<Vec<Letter>> = (0..21)
            .map(|k| {
                let len = if k == 5 { 0 } else { 1 + rnd(300) as usize };
                (0..len).map(|_| [0, 17, 4, 9, 13][rnd(5) as usize]).collect()
            })
            .collect();
        let refs: Vec<&[Letter]> = subjects.iter().map(|s| s.as_slice()).collect();
        for kind in [StatKind::None, StatKind::Forward, StatKind::Backward] {
            for bias in [&[][..], &cbs[..]] {
                let lanes = stat_full_sw_lanes(
                    &query,
                    &refs,
                    m.matrix32(),
                    go,
                    m.gap_extend(),
                    bias,
                    kind,
                    &mut LaneScratch::default(),
                );
                for (s, got) in subjects.iter().zip(lanes) {
                    let want = stat_full_sw(
                        &query,
                        s,
                        m.matrix32(),
                        go,
                        m.gap_extend(),
                        bias,
                        None,
                        kind,
                        &mut StatScratch::default(),
                    );
                    assert_eq!(got, want);
                }
            }
        }
    }

    #[test]
    fn lane_kernel_with_target_matrices_matches_scalar_kernel() {
        let m = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let go = m.gap_open() + m.gap_extend();
        let mut state = 987_654_321u64;
        let mut rnd = |n: u64| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) % n
        };
        let matrices: Vec<TargetMatrix> = (0..3)
            .map(|_| {
                TargetMatrix::new((0..1024).map(|_| rnd(17) as i8 - 8).collect(), -8, 8)
            })
            .collect();
        let query: Vec<Letter> = (0..211).map(|_| [0, 17, 4, 9, 13][rnd(5) as usize]).collect();
        let cbs: Vec<i8> = (0..query.len()).map(|_| rnd(5) as i8 - 2).collect();
        let subjects: Vec<Vec<Letter>> = (0..23)
            .map(|k| {
                let len = if k == 7 { 0 } else { 1 + rnd(250) as usize };
                (0..len).map(|_| [0, 17, 4, 9, 13, 2][rnd(6) as usize]).collect()
            })
            .collect();
        let jobs: Vec<LaneJob<'_>> = subjects
            .iter()
            .enumerate()
            .map(|(k, subject)| {
                let pick = rnd(5) as usize;
                let scale = 1 + rnd(2) as i32;
                if pick < 3 {
                    LaneJob {
                        subject,
                        matrix: Some(&matrices[pick]),
                        gap_open: go * scale,
                        gap_extend: m.gap_extend() * scale,
                    }
                } else {
                    let _ = k;
                    LaneJob {
                        subject,
                        matrix: None,
                        gap_open: go,
                        gap_extend: m.gap_extend(),
                    }
                }
            })
            .collect();
        for kind in [StatKind::None, StatKind::Forward, StatKind::Backward] {
            for bias in [&[][..], &cbs[..]] {
                let got = stat_full_sw_lane_jobs(
                    &query,
                    &jobs,
                    m.matrix32(),
                    bias,
                    kind,
                    &mut LaneScratch::default(),
                );
                for (job, got) in jobs.iter().zip(got) {
                    let want = stat_full_sw(
                        &query,
                        job.subject,
                        m.matrix32(),
                        job.gap_open,
                        job.gap_extend,
                        bias,
                        job.matrix,
                        kind,
                        &mut StatScratch::default(),
                    );
                    assert_eq!(got, want);
                }
            }
        }
    }
}

#[cfg(test)]
mod wave_tests {
    use super::*;
    use crate::stats::score_matrix::ScoreMatrix;

    /// Round 25 (PM-3): one or two subjects run through the wavefront kernel;
    /// it must give `stat_full_sw`'s result for every query length (row
    /// blocks of unequal size), subjects shorter than the lane count, target
    /// matrices, bias and all cell kinds.
    #[test]
    fn wavefront_kernel_matches_scalar_kernel() {
        let m = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let go = m.gap_open() + m.gap_extend();
        let mut state = 31337u64;
        let mut rnd = |n: u64| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) % n
        };
        let tm = TargetMatrix::new((0..1024).map(|_| rnd(17) as i8 - 8).collect(), -8, 8);
        let mut scratch = LaneScratch::default();
        let mut waved = 0;
        for case in 0..120 {
            let qlen = WAVE_MIN_ROWS - 2 + rnd(140) as usize;
            let letters: [Letter; 5] = [0, 17, 4, 9, (4u8 | 64) as Letter];
            let query: Vec<Letter> = (0..qlen).map(|_| letters[rnd(5) as usize]).collect();
            let cbs: Vec<i8> = (0..qlen).map(|_| rnd(5) as i8 - 2).collect();
            let count = 1 + rnd(3) as usize;
            let subjects: Vec<Vec<Letter>> = (0..count)
                .map(|k| {
                    let len = match (case + k) % 5 {
                        0 => rnd(4) as usize,
                        1 => query.len(),
                        _ => 1 + rnd(300) as usize,
                    };
                    if (case + k) % 5 == 1 {
                        query.clone()
                    } else {
                        (0..len).map(|_| letters[rnd(5) as usize]).collect()
                    }
                })
                .collect();
            let jobs: Vec<LaneJob<'_>> = subjects
                .iter()
                .enumerate()
                .map(|(k, subject)| {
                    if (case + k) % 3 == 2 {
                        LaneJob { subject, matrix: Some(&tm), gap_open: go * 2, gap_extend: 2 }
                    } else {
                        LaneJob { subject, matrix: None, gap_open: go, gap_extend: m.gap_extend() }
                    }
                })
                .collect();
            let live = jobs.iter().filter(|j| !j.subject.is_empty()).count();
            waved += usize::from(qlen >= WAVE_MIN_ROWS && (1..=2).contains(&live));
            for kind in [StatKind::None, StatKind::Forward, StatKind::Backward] {
                for bias in [&[][..], &cbs[..]] {
                    let got =
                        stat_full_sw_lane_jobs(&query, &jobs, m.matrix32(), bias, kind, &mut scratch);
                    for (job, got) in jobs.iter().zip(got) {
                        let want = stat_full_sw(
                            &query,
                            job.subject,
                            m.matrix32(),
                            job.gap_open,
                            job.gap_extend,
                            bias,
                            job.matrix,
                            kind,
                            &mut StatScratch::default(),
                        );
                        assert_eq!(got, want, "case {case} qlen {qlen} {kind:?}");
                    }
                }
            }
        }
        assert!(waved > 40, "{waved}");
    }
}

#[cfg(test)]
mod band_tests {
    use super::*;
    use crate::stats::score_matrix::ScoreMatrix;

    /// Straightforward 2-D banded recurrence with the cells of
    /// `stat_full_sw`: the reference of `stat_banded_sw`'s diagonal layout.
    #[allow(clippy::too_many_arguments)]
    fn reference(
        query: &[Letter],
        subject: &[Letter],
        d_begin: i32,
        d_end: i32,
        table: &[i32; 32 * 32],
        go: i32,
        ge: i32,
        cbs: &[i8],
        target_matrix: Option<&TargetMatrix>,
        kind: StatKind,
    ) -> StatResult {
        let (ql, sl) = (query.len(), subject.len());
        let neg = Cell { v: i32::MIN / 4, a: 0, b: 0 };
        let mut h = vec![vec![Cell::ZERO; sl + 1]; ql + 1];
        let mut e = vec![vec![neg; sl + 1]; ql + 1];
        let mut f = vec![vec![neg; sl + 1]; ql + 1];
        let in_band = |i: usize, j: usize| {
            i >= 1 && j >= 1 && {
                let d = i as i32 - j as i32;
                d >= d_begin && d < d_end
            }
        };
        let mut result = StatResult::default();
        let mut best = 0;
        for j in 1..=sl {
            let mut col_best = 0;
            let mut col = None;
            for i in 1..=ql {
                if !in_band(i, j) {
                    continue;
                }
                let (q, s) = (query[i - 1], subject[j - 1]);
                let m = match target_matrix {
                    Some(t) => {
                        i32::from(t.scores[(s & LETTER_MASK) as usize * 32 + (q & LETTER_MASK) as usize])
                    }
                    None => {
                        table[(q & LETTER_MASK) as usize * 32 + (s & LETTER_MASK) as usize]
                            + if cbs.is_empty() { 0 } else { i32::from(cbs[i - 1]) }
                    }
                };
                let diag = if in_band(i - 1, j - 1) { h[i - 1][j - 1] } else { Cell::ZERO };
                let mut hgap = if in_band(i, j - 1) { e[i][j - 1] } else { neg };
                let mut vgap = if in_band(i - 1, j) { f[i - 1][j] } else { neg };
                let mut cur = Cell { v: diag.v + m, a: diag.a, b: diag.b };
                let id = i32::from(q == s);
                match kind {
                    StatKind::None => {}
                    StatKind::Forward => {
                        cur.a += id;
                        cur.b += 1;
                        hgap.b += 1;
                        vgap.b += 1;
                    }
                    StatKind::Backward => cur.a += 1 - id,
                }
                cur.set_max(hgap);
                cur.set_max(vgap);
                cur.v = cur.v.max(0);
                if cur.v >= col_best {
                    col_best = cur.v;
                    col = Some((i, cur));
                }
                hgap.v -= ge;
                vgap.v -= ge;
                let mut open = cur;
                open.v -= go;
                if kind == StatKind::Backward {
                    open.b += 1;
                }
                if cur.v == 0 {
                    cur.a = 0;
                    cur.b = 0;
                }
                hgap.set_max(open);
                vgap.set_max(open);
                h[i][j] = cur;
                e[i][j] = hgap;
                f[i][j] = vgap;
            }
            if col_best > best {
                best = col_best;
                let (i, c) = col.unwrap();
                let stats = kind != StatKind::None;
                result = StatResult {
                    score: col_best,
                    max_i: i as i32 - 1,
                    max_j: j as i32 - 1,
                    a: if stats { c.a } else { 0 },
                    b: if stats { c.b } else { 0 },
                };
            }
        }
        result
    }

    /// Round 28: the wavefront kernel of wide bands equals the scalar
    /// banded kernels (and the 2-D reference) cell for cell: bands inside
    /// the matrix, crossing its edges, widths with and without padding
    /// diagonals, query bias, target matrices, raw letters with high bits.
    #[test]
    fn wavefront_banded_kernel_matches_scalar_banded_kernel() {
        let m = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let go = m.gap_open() + m.gap_extend();
        let ge = m.gap_extend();
        let mut state = 977u64;
        let mut rnd = |n: u64| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) % n
        };
        let target = TargetMatrix::new((0..1024).map(|_| rnd(17) as i8 - 8).collect(), -8, 8);
        let mut scratch = BandScratch::default();
        let mut waves = 0;
        for case in 0..240 {
            let qlen = 64 + rnd(300) as usize;
            let slen = 1 + rnd(360) as usize;
            let letters: [Letter; 6] = [0, 17, 4, 9, (17u8 | 128) as Letter, (4u8 | 64) as Letter];
            let random = case % 3 == 0;
            let mut query: Vec<Letter> = (0..qlen)
                .map(|_| if random { rnd(24) as Letter } else { letters[rnd(6) as usize] })
                .collect();
            // Related sequences (long positive runs and gaps) half the time.
            let subject: Vec<Letter> = if case % 2 == 0 {
                let off = rnd(qlen as u64 / 2) as usize;
                (0..slen)
                    .map(|j| {
                        let i = (j + off) % qlen;
                        if rnd(6) == 0 { letters[rnd(6) as usize] } else { query[i] }
                    })
                    .collect()
            } else {
                (0..slen).map(|_| letters[rnd(6) as usize]).collect()
            };
            if case % 7 == 0 {
                query.reverse();
            }
            let cbs: Vec<i8> = (0..qlen).map(|_| rnd(5) as i8 - 2).collect();
            let width = 64 + rnd(qlen as u64 - 63) as i32;
            let d_begin = rnd(slen as u64 + qlen as u64 + 40) as i32 - slen as i32 - 20;
            let d_end = d_begin + width;
            let tm = (case % 4 == 3).then_some(&target);
            let bias: &[i8] = if case % 2 == 0 { &cbs } else { &[] };
            let (cgo, cge) = if case % 5 == 0 { (go * 2, ge * 2) } else { (go, ge) };
            let table = if case % 6 == 1 { &table_byte(&m) } else { m.matrix32() };
            for kind in [StatKind::None, StatKind::Forward, StatKind::Backward] {
                let args = (&query[..], &subject[..], d_begin, d_end, table, cgo, cge, bias, tm);
                let wave = match kind {
                    StatKind::None => banded_wave_impl::<0>(
                        args.0, args.1, args.2, args.3, args.4, args.5, args.6, args.7, args.8,
                        &mut scratch,
                    ),
                    StatKind::Forward => banded_wave_impl::<1>(
                        args.0, args.1, args.2, args.3, args.4, args.5, args.6, args.7, args.8,
                        &mut scratch,
                    ),
                    StatKind::Backward => banded_wave_impl::<2>(
                        args.0, args.1, args.2, args.3, args.4, args.5, args.6, args.7, args.8,
                        &mut scratch,
                    ),
                }
                .expect("profile scores in range");
                let scalar = match kind {
                    StatKind::None => banded_score_impl(
                        args.0, args.1, args.2, args.3, args.4, args.5, args.6, args.7, args.8,
                        &mut scratch,
                    ),
                    StatKind::Forward => banded_impl::<1>(
                        args.0, args.1, args.2, args.3, args.4, args.5, args.6, args.7, args.8,
                        &mut scratch,
                    ),
                    StatKind::Backward => banded_impl::<2>(
                        args.0, args.1, args.2, args.3, args.4, args.5, args.6, args.7, args.8,
                        &mut scratch,
                    ),
                };
                assert_eq!(wave, scalar, "case {case} band {d_begin}..{d_end} {kind:?}");
                if case % 8 == 0 {
                    let want = reference(
                        args.0, args.1, args.2, args.3, args.4, args.5, args.6, args.7, args.8,
                        kind,
                    );
                    assert_eq!(wave, want, "case {case} reference {kind:?}");
                }
                waves += usize::from(wave.score > 0);
            }
        }
        assert!(waves > 400, "too few cases with a positive score: {waves}");
    }

    fn table_byte(m: &ScoreMatrix) -> [i32; 32 * 32] {
        std::array::from_fn(|k| i32::from(m.matrix8()[k]))
    }

    #[test]
    fn banded_kernel_matches_2d_reference_and_full_kernel() {
        let m = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let go = m.gap_open() + m.gap_extend();
        let ge = m.gap_extend();
        let mut state = 4242u64;
        let mut rnd = |n: u64| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) % n
        };
        let target = TargetMatrix::new((0..1024).map(|_| rnd(17) as i8 - 8).collect(), -8, 8);
        let mut scratch = BandScratch::default();
        for case in 0..400 {
            let qlen = rnd(90) as usize + usize::from(case % 9 != 0);
            let slen = rnd(90) as usize + usize::from(case % 11 != 0);
            // Low-complexity letters (with masked variants) for frequent ties.
            let letters: [Letter; 6] = [0, 17, 4, 9, (17u8 | 128) as Letter, (4u8 | 64) as Letter];
            let query: Vec<Letter> = (0..qlen).map(|_| letters[rnd(6) as usize]).collect();
            let subject: Vec<Letter> = (0..slen).map(|_| letters[rnd(6) as usize]).collect();
            let cbs: Vec<i8> = (0..qlen).map(|_| rnd(5) as i8 - 2).collect();
            let span = qlen as i32 + slen as i32 + 4;
            let d_begin = rnd(span as u64) as i32 - slen as i32 - 2;
            let d_end = d_begin + rnd(span as u64) as i32 - 1;
            let tm = (case % 4 == 3).then_some(&target);
            let bias: &[i8] = if case % 2 == 0 { &cbs } else { &[] };
            let (cgo, cge) = if case % 5 == 0 { (go * 2, ge * 2) } else { (go, ge) };
            for kind in [StatKind::None, StatKind::Forward, StatKind::Backward] {
                let got = stat_banded_sw(
                    &query, &subject, d_begin, d_end, m.matrix32(), cgo, cge, bias, tm, kind,
                    &mut scratch,
                );
                let want = reference(
                    &query, &subject, d_begin, d_end, m.matrix32(), cgo, cge, bias, tm, kind,
                );
                assert_eq!(got, want, "case {case} band {d_begin}..{d_end} {kind:?}");
                // A band covering the whole matrix is the full-matrix kernel.
                let full = stat_banded_sw(
                    &query,
                    &subject,
                    -(slen as i32),
                    qlen as i32 + 1,
                    m.matrix32(),
                    cgo,
                    cge,
                    bias,
                    tm,
                    kind,
                    &mut scratch,
                );
                let want = stat_full_sw(
                    &query,
                    &subject,
                    m.matrix32(),
                    cgo,
                    cge,
                    bias,
                    tm,
                    kind,
                    &mut StatScratch::default(),
                );
                assert_eq!(full, want, "case {case} full {kind:?}");
            }
        }
    }
}
