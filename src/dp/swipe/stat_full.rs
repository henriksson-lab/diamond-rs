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
    match kind {
        StatKind::None => lanes_impl::<0>(query, jobs, table, query_cbs, scratch),
        StatKind::Forward => lanes_impl::<1>(query, jobs, table, query_cbs, scratch),
        StatKind::Backward => lanes_impl::<2>(query, jobs, table, query_cbs, scratch),
    }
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
