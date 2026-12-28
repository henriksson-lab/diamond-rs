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
