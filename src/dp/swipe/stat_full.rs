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
use crate::util::simd::level::{self, SimdKernel, SimdLevel, MAX_I32_LANES};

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
/// Production runs every target through [`stat_full_sw_lane_jobs`], which
/// uses this single-target recurrence when no SIMD level is available
/// (`DIAMOND_SIMD=generic`); it is also the kernels' reference in the tests.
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

/// One vector's lanes in memory: the first `I32_LANES` of the level in use
/// are loaded and stored, the others are unused.
type Lanes = [i32; MAX_I32_LANES];

/// Fields of a row of the lane kernels' state, one vector of `I32_LANES`
/// lanes each: the previous column's cell (`SV`, `SA`, `SB`: value and
/// statistics) and the horizontal gap cell (`HV`, `HA`, `HB`).
const SV: usize = 0;
const SA: usize = 1;
const SB: usize = 2;
const HV: usize = 3;
const HA: usize = 4;
const HB: usize = 5;
const ROW_FIELDS: usize = 6;

/// Field `field` of a row of `ROW_FIELDS` vectors.
#[inline(always)]
fn load_field<L: SimdLevel>(l: L, row: &[i32], field: usize) -> L::I32 {
    l.load_i32(&row[field * L::I32_LANES..])
}

#[inline(always)]
fn store_field<L: SimdLevel>(l: L, row: &mut [i32], field: usize, value: L::I32) {
    l.store_i32(&mut row[field * L::I32_LANES..], value);
}

/// Lane `lane` of field `field` of row `r` (rows of `ROW_FIELDS * lanes`
/// values).
fn row_lane(rows: &[i32], lanes: usize, r: usize, field: usize, lane: usize) -> i32 {
    rows[(r * ROW_FIELDS + field) * lanes + lane]
}

#[derive(Default)]
pub(crate) struct LaneScratch {
    /// Row states of the lane kernels, `ROW_FIELDS` vectors per row.
    rows: Vec<i32>,
    /// `stat_full_sw` without a SIMD level.
    single: StatScratch,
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
/// penalties (no target matrices). Subjects are streamed through the
/// `i32` lanes of the SIMD level in use; a lane is refilled with the next
/// subject as soon as its current one ends. The arithmetic is the per-lane
/// `stat_full_sw` recurrence, so each result equals `stat_full_sw` on that
/// subject, whatever the lane count.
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
    if !level::has_vector_level() {
        // Without a SIMD level the per-target recurrence (the lane
        // kernels' reference) beats the kernels on `Portable` arrays.
        return jobs
            .iter()
            .map(|job| {
                if job.subject.is_empty() {
                    return StatResult::default();
                }
                stat_full_sw(
                    query,
                    job.subject,
                    table,
                    job.gap_open,
                    job.gap_extend,
                    query_cbs,
                    job.matrix,
                    kind,
                    &mut scratch.single,
                )
            })
            .collect();
    }
    level::dispatch(LaneJobs {
        query,
        jobs,
        table,
        query_cbs,
        kind,
        scratch,
    })
}

/// The kernel of [`stat_full_sw_lane_jobs`].
struct LaneJobs<'q, 'a> {
    query: &'q [Letter],
    jobs: &'q [LaneJob<'a>],
    table: &'q [i32; 32 * 32],
    query_cbs: &'q [i8],
    kind: StatKind,
    scratch: &'q mut LaneScratch,
}

impl SimdKernel for LaneJobs<'_, '_> {
    type Output = Vec<StatResult>;

    #[inline(always)]
    fn run<L: SimdLevel>(self, l: L) -> Vec<StatResult> {
        let LaneJobs {
            query,
            jobs,
            table,
            query_cbs,
            kind,
            scratch,
        } = self;
        // Round 25 (PM-3): with few subjects most lanes would idle; run
        // each subject through all lanes as row blocks instead
        // (`wave_impl`). The results do not depend on the choice.
        let live = jobs.iter().filter(|job| !job.subject.is_empty()).count();
        if query.len() >= WAVE_MIN_ROWS && (1..=L::I32_LANES / 2).contains(&live) {
            let mut results = vec![StatResult::default(); jobs.len()];
            for (job, result) in jobs.iter().zip(results.iter_mut()) {
                if job.subject.is_empty() {
                    continue;
                }
                *result = match kind {
                    StatKind::None => wave_impl::<L, 0>(l, query, job, table, query_cbs, scratch),
                    StatKind::Forward => wave_impl::<L, 1>(l, query, job, table, query_cbs, scratch),
                    StatKind::Backward => {
                        wave_impl::<L, 2>(l, query, job, table, query_cbs, scratch)
                    }
                };
            }
            return results;
        }
        match kind {
            StatKind::None => lanes_impl::<L, 0>(l, query, jobs, table, query_cbs, scratch),
            StatKind::Forward => lanes_impl::<L, 1>(l, query, jobs, table, query_cbs, scratch),
            StatKind::Backward => lanes_impl::<L, 2>(l, query, jobs, table, query_cbs, scratch),
        }
    }
}

/// Shortest query for which `wave_impl` replaces idle lanes (every row block
/// then has rows, with up to eight lanes).
const WAVE_MIN_ROWS: usize = 64;

/// `stat_full_sw` of one subject on all `n = I32_LANES` lanes: the query is
/// split into `n` row blocks and lane `k` computes block `k` of column
/// `t - k` at step `t` (a wavefront). Block `k` needs, from block `k - 1`,
/// the bottom cell and vertical gap of the same column (one step earlier:
/// passed on by a lane shift) and the bottom cell of the previous column
/// (the diagonal of its top row, kept in its row state from the step
/// before). The column maxima of the blocks are merged in block order (the
/// last row with the maximum, as `VectorRowCounter`), and the columns are
/// scanned in order (the first column with a strictly higher maximum).
/// Every cell is the cell of `stat_full_sw`, so is the result, for any `n`.
#[inline(always)]
fn wave_impl<L: SimdLevel, const K: u8>(
    l: L,
    query: &[Letter],
    job: &LaneJob<'_>,
    table: &[i32; 32 * 32],
    query_cbs: &[i8],
    scratch: &mut LaneScratch,
) -> StatResult {
    let n = L::I32_LANES;
    let stride = ROW_FIELDS * n;
    let qlen = query.len();
    let subject = job.subject;
    let slen = subject.len();
    let block = qlen.div_ceil(n);
    // Rows of the last block; the others have `block` rows.
    let last_rows = qlen - (n - 1) * block;
    debug_assert!(last_rows >= 1 && last_rows <= block);
    let rows = &mut scratch.rows;
    rows.clear();
    rows.resize((block + 1) * stride, 0);
    let rows = &mut rows[..];
    // Per block row: the query letter index, raw letter and bias of each
    // lane's row (padding rows of the last block: letter 0, no bias).
    let use_cbs = job.matrix.is_none() && !query_cbs.is_empty();
    let lane_row = |r: usize, k: usize| k * block + r;
    let mut qidx: Vec<[usize; MAX_I32_LANES]> = Vec::with_capacity(block);
    let mut qraw: Vec<Lanes> = Vec::with_capacity(block);
    let mut bias: Vec<Lanes> = Vec::with_capacity(block);
    for r in 0..block {
        let mut idx = [0usize; MAX_I32_LANES];
        // Never equal to a subject letter (nor to an idle lane's `i32::MIN`).
        let mut raw = [i32::MIN + 1; MAX_I32_LANES];
        let mut b = [0i32; MAX_I32_LANES];
        for k in 0..n {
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
    let zero = l.splat_i32(0);
    let one = l.splat_i32(1);
    let go = l.splat_i32(job.gap_open);
    let ge = l.splat_i32(job.gap_extend);
    // Lanes whose row `r` is a query row: all but the last lane's padding.
    let all = l.splat_i32(-1);
    let mut pad = [-1i32; MAX_I32_LANES];
    pad[n - 1] = 0;
    let pad = l.load_i32(&pad);
    // Bottom cell and vertical gap of each block after the last step.
    let (mut out_lv, mut out_la, mut out_lb) = (zero, zero, zero);
    let (mut out_vv, mut out_va, mut out_vb) = (zero, zero, zero);
    // Partial column maxima (value, query row, statistics) of the last
    // `n` columns, merged block by block.
    let mut pending = [(0i32, 0usize, 0i32, 0i32); MAX_I32_LANES];
    let mut best = 0i32;
    let mut result = StatResult::default();
    let mut columns = [[0i32; 32]; MAX_I32_LANES];
    for t in 0..slen + n - 1 {
        // A lane starts its first column on zero state.
        if (1..n).contains(&t) {
            for row in rows.chunks_exact_mut(stride) {
                for field in 0..ROW_FIELDS {
                    row[field * n + t] = 0;
                }
            }
        }
        let mut letter = [i32::MIN; MAX_I32_LANES];
        for k in 0..n {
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
        let letter = l.load_i32(&letter);
        // Block k starts below block k - 1 (lane 0 below the matrix edge).
        let mut lv = l.shift_lanes_up_i32(out_lv, zero);
        let mut la = l.shift_lanes_up_i32(out_la, zero);
        let mut lb = l.shift_lanes_up_i32(out_lb, zero);
        let mut vv = l.shift_lanes_up_i32(out_vv, zero);
        let mut va = l.shift_lanes_up_i32(out_va, zero);
        let mut vb = l.shift_lanes_up_i32(out_vb, zero);
        let mut col_best = zero;
        let mut i_max = zero;
        for (r, row) in rows.chunks_exact_mut(stride).take(block).enumerate() {
            let idx = &qidx[r];
            let mut gathered = [0i32; MAX_I32_LANES];
            for k in 0..n {
                gathered[k] = columns[k][idx[k]];
            }
            let prof = l.load_i32(&gathered);
            let mut cv = l.add_i32(l.add_i32(load_field(l, row, SV), prof), l.load_i32(&bias[r]));
            let mut ca = load_field(l, row, SA);
            let mut cb = load_field(l, row, SB);
            let mut hv = load_field(l, row, HV);
            let mut ha = load_field(l, row, HA);
            let mut hb = load_field(l, row, HB);
            if K == 1 {
                let id = l.sub_i32(zero, l.eq_i32(letter, l.load_i32(&qraw[r])));
                ca = l.add_i32(ca, id);
                cb = l.add_i32(cb, one);
                hb = l.add_i32(hb, one);
                vb = l.add_i32(vb, one);
            } else if K == 2 {
                let id = l.sub_i32(zero, l.eq_i32(letter, l.load_i32(&qraw[r])));
                ca = l.add_i32(ca, l.sub_i32(one, id));
            }
            let t1 = l.ge_i32(hv, cv);
            cv = l.max_i32(cv, hv);
            if K != 0 {
                ca = l.select_i32(t1, ha, ca);
                cb = l.select_i32(t1, hb, cb);
            }
            let t2 = l.ge_i32(vv, cv);
            cv = l.max_i32(l.max_i32(cv, vv), zero);
            if K != 0 {
                ca = l.select_i32(t2, va, ca);
                cb = l.select_i32(t2, vb, cb);
            }
            // VectorRowCounter over the block's query rows.
            let counted = l.and_i32(cv, if r < last_rows { all } else { pad });
            col_best = l.max_i32(col_best, counted);
            i_max = l.select_i32(l.eq_i32(col_best, counted), l.splat_i32(r as i32), i_max);
            vv = l.sub_i32(vv, ge);
            hv = l.sub_i32(hv, ge);
            let ov = l.sub_i32(cv, go);
            let oa = ca;
            let ob = if K == 2 { l.add_i32(cb, one) } else { cb };
            if K != 0 {
                let z = l.eq_i32(cv, zero);
                ca = l.select_i32(z, zero, ca);
                cb = l.select_i32(z, zero, cb);
            }
            let t3 = l.ge_i32(ov, hv);
            hv = l.max_i32(hv, ov);
            if K != 0 {
                ha = l.select_i32(t3, oa, ha);
                hb = l.select_i32(t3, ob, hb);
            }
            let t4 = l.ge_i32(ov, vv);
            vv = l.max_i32(vv, ov);
            if K != 0 {
                va = l.select_i32(t4, oa, va);
                vb = l.select_i32(t4, ob, vb);
            }
            store_field(l, row, HV, hv);
            store_field(l, row, SV, lv);
            lv = cv;
            if K != 0 {
                store_field(l, row, HA, ha);
                store_field(l, row, HB, hb);
                store_field(l, row, SA, la);
                store_field(l, row, SB, lb);
                la = ca;
                lb = cb;
            }
        }
        {
            let row = &mut rows[block * stride..];
            store_field(l, row, SV, lv);
            store_field(l, row, SA, la);
            store_field(l, row, SB, lb);
        }
        (out_lv, out_la, out_lb) = (lv, la, lb);
        (out_vv, out_va, out_vb) = (vv, va, vb);
        let mut cb_arr = [0; MAX_I32_LANES];
        let mut im_arr = [0; MAX_I32_LANES];
        l.store_i32(&mut cb_arr, col_best);
        l.store_i32(&mut im_arr, i_max);
        for k in 0..n {
            let Some(c) = t.checked_sub(k).filter(|&c| c < slen) else {
                continue;
            };
            let r = im_arr[k] as usize;
            let cell = (
                cb_arr[k],
                lane_row(r, k),
                row_lane(rows, n, r + 1, SA, k),
                row_lane(rows, n, r + 1, SB, k),
            );
            let slot = &mut pending[c % n];
            if k == 0 || cell.0 >= slot.0 {
                *slot = cell;
            }
            if k == n - 1 {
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

/// Subjects streamed through the `I32_LANES` lanes, refilled
/// asynchronously as in upstream's `AsyncTargetBuffer`; every lane runs the
/// `stat_full_sw` recurrence of its subject.
#[inline(always)]
fn lanes_impl<L: SimdLevel, const K: u8>(
    l: L,
    query: &[Letter],
    jobs: &[LaneJob<'_>],
    table: &[i32; 32 * 32],
    query_cbs: &[i8],
    scratch: &mut LaneScratch,
) -> Vec<StatResult> {
    let n = L::I32_LANES;
    let stride = ROW_FIELDS * n;
    let qlen = query.len();
    let mut results = vec![StatResult::default(); jobs.len()];
    if qlen == 0 || jobs.is_empty() {
        return results;
    }
    let all_standard = jobs.iter().all(|job| job.matrix.is_none());
    let LaneScratch { rows, .. } = scratch;
    rows.clear();
    rows.resize((qlen + 1) * stride, 0);
    let rows = &mut rows[..];
    // Per query letter, the substitution score of each lane.
    let mut profile = [[0i32; MAX_I32_LANES]; 32];
    // Per row: substitution profile index, query bias and raw query letter.
    let qidx: Vec<u8> = query.iter().map(|&q| (q & LETTER_MASK) as u8).collect();
    let bias: Vec<i32> = (0..qlen)
        .map(|i| if query_cbs.is_empty() { 0 } else { i32::from(query_cbs[i]) })
        .collect();
    let qraw: Vec<i32> = query.iter().map(|&q| i32::from(q)).collect();

    let mut lane_job = [usize::MAX; MAX_I32_LANES];
    let mut lane_pos = [0usize; MAX_I32_LANES];
    let mut best = [0i32; MAX_I32_LANES];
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
    for job in lane_job[..n].iter_mut() {
        *job = take_next(&mut next);
    }
    let zero = l.splat_i32(0);
    let one = l.splat_i32(1);
    while lane_job[..n].iter().any(|&j| j != usize::MAX) {
        let mut letter = [i32::MIN; MAX_I32_LANES];
        let mut lane_go = [0i32; MAX_I32_LANES];
        let mut lane_ge = [0i32; MAX_I32_LANES];
        let mut lane_cbs = [-1i32; MAX_I32_LANES];
        for lane in 0..n {
            if lane_job[lane] == usize::MAX {
                for p in profile.iter_mut() {
                    p[lane] = IDLE_SCORE;
                }
            } else {
                let job = &jobs[lane_job[lane]];
                let s = job.subject[lane_pos[lane]];
                letter[lane] = i32::from(s);
                lane_go[lane] = job.gap_open;
                lane_ge[lane] = job.gap_extend;
                let sl = (s & LETTER_MASK) as usize;
                if let Some(matrix) = job.matrix {
                    lane_cbs[lane] = 0;
                    for (ql, p) in profile.iter_mut().enumerate() {
                        p[lane] = i32::from(matrix.scores[sl * 32 + ql]);
                    }
                } else {
                    for (ql, p) in profile.iter_mut().enumerate() {
                        p[lane] = table[ql * 32 + sl];
                    }
                }
            }
        }
        let go = l.load_i32(&lane_go);
        let ge = l.load_i32(&lane_ge);
        let cbs_lanes = l.load_i32(&lane_cbs);
        let letter = l.load_i32(&letter);
        let (mut vv, mut va, mut vb) = (zero, zero, zero);
        let (mut lv, mut la, mut lb) = (zero, zero, zero);
        let mut col_best = zero;
        let mut i_max = zero;
        let mut row_index = zero;
        let query_rows = qidx.iter().zip(&bias).zip(&qraw);
        for (row, ((&qi, &row_bias), &q)) in rows.chunks_exact_mut(stride).zip(query_rows) {
            let prof = l.load_i32(&profile[qi as usize & 31]);
            let row_bias = if all_standard {
                l.splat_i32(row_bias)
            } else {
                l.select_i32(cbs_lanes, l.splat_i32(row_bias), zero)
            };
            let mut cv = l.add_i32(l.add_i32(load_field(l, row, SV), prof), row_bias);
            let mut ca = load_field(l, row, SA);
            let mut cb = load_field(l, row, SB);
            let mut hv = load_field(l, row, HV);
            let mut ha = load_field(l, row, HA);
            let mut hb = load_field(l, row, HB);
            if K == 1 {
                let id = l.sub_i32(zero, l.eq_i32(letter, l.splat_i32(q)));
                ca = l.add_i32(ca, id);
                cb = l.add_i32(cb, one);
                hb = l.add_i32(hb, one);
                vb = l.add_i32(vb, one);
            } else if K == 2 {
                let id = l.sub_i32(zero, l.eq_i32(letter, l.splat_i32(q)));
                ca = l.add_i32(ca, l.sub_i32(one, id));
            }
            // set_max(current, hgap); set_max(current, vgap); saturate
            let t = l.ge_i32(hv, cv);
            cv = l.max_i32(cv, hv);
            if K != 0 {
                ca = l.select_i32(t, ha, ca);
                cb = l.select_i32(t, hb, cb);
            }
            let t = l.ge_i32(vv, cv);
            cv = l.max_i32(l.max_i32(cv, vv), zero);
            if K != 0 {
                ca = l.select_i32(t, va, ca);
                cb = l.select_i32(t, vb, cb);
            }
            // VectorRowCounter
            col_best = l.max_i32(col_best, cv);
            i_max = l.select_i32(l.eq_i32(col_best, cv), row_index, i_max);
            row_index = l.add_i32(row_index, one);
            vv = l.sub_i32(vv, ge);
            hv = l.sub_i32(hv, ge);
            let ov = l.sub_i32(cv, go);
            let oa = ca;
            let ob = if K == 2 { l.add_i32(cb, one) } else { cb };
            if K != 0 {
                let z = l.eq_i32(cv, zero);
                ca = l.select_i32(z, zero, ca);
                cb = l.select_i32(z, zero, cb);
            }
            let t = l.ge_i32(ov, hv);
            hv = l.max_i32(hv, ov);
            if K != 0 {
                ha = l.select_i32(t, oa, ha);
                hb = l.select_i32(t, ob, hb);
            }
            let t = l.ge_i32(ov, vv);
            vv = l.max_i32(vv, ov);
            if K != 0 {
                va = l.select_i32(t, oa, va);
                vb = l.select_i32(t, ob, vb);
            }
            store_field(l, row, HV, hv);
            store_field(l, row, SV, lv);
            lv = cv;
            if K != 0 {
                store_field(l, row, HA, ha);
                store_field(l, row, HB, hb);
                store_field(l, row, SA, la);
                store_field(l, row, SB, lb);
                la = ca;
                lb = cb;
            }
        }
        {
            let row = &mut rows[qlen * stride..];
            store_field(l, row, SV, lv);
            store_field(l, row, SA, la);
            store_field(l, row, SB, lb);
        }
        let mut cb_arr = [0; MAX_I32_LANES];
        let mut im_arr = [0; MAX_I32_LANES];
        l.store_i32(&mut cb_arr, col_best);
        l.store_i32(&mut im_arr, i_max);
        for lane in 0..n {
            let job = lane_job[lane];
            if job == usize::MAX {
                continue;
            }
            if cb_arr[lane] > best[lane] {
                best[lane] = cb_arr[lane];
                let im = im_arr[lane] as usize;
                results[job] = StatResult {
                    score: cb_arr[lane],
                    max_i: im_arr[lane],
                    max_j: lane_pos[lane] as i32,
                    a: row_lane(rows, n, im + 1, SA, lane),
                    b: row_lane(rows, n, im + 1, SB, lane),
                };
            }
            lane_pos[lane] += 1;
            if lane_pos[lane] == jobs[job].subject.len() {
                lane_job[lane] = take_next(&mut next);
                lane_pos[lane] = 0;
                best[lane] = 0;
                for row in rows.chunks_exact_mut(stride) {
                    for field in 0..ROW_FIELDS {
                        row[field * n + lane] = 0;
                    }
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
    /// `banded_wave_impl`: block rows (`ROW_FIELDS` vectors each) and the
    /// profile entries of masked steps (one vector per block row).
    wave: Vec<i32>,
    profile: WaveProfile,
    masked: Vec<i32>,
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
    // Without a SIMD level the scalar recurrences below are faster than the
    // wavefront on `Portable` arrays (same results).
    if width >= BAND_WAVE_MIN_WIDTH
        && width <= query.len() as i64
        && !subject.is_empty()
        && level::has_vector_level()
    {
        let wave = level::dispatch(BandWave {
            query,
            subject,
            d_begin,
            d_end,
            table,
            gap_open,
            gap_extend,
            query_cbs,
            target_matrix,
            kind,
            scratch,
        });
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
/// scalar banded recurrence: every lane block then has at least 8 rows (16
/// with four lanes).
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

/// A block row of [`banded_wave_impl`] in registers: lane `b` holds band
/// diagonal `b * m + r` (`m` rows per block) with the fields of
/// [`BandCell`]. In memory a block row is `ROW_FIELDS` vectors in this
/// order (`K == 0` uses `hv` and `ev` only).
#[derive(Clone, Copy)]
struct Cell6<V> {
    hv: V,
    ha: V,
    hb: V,
    ev: V,
    ea: V,
    eb: V,
}

impl<V: Copy> Cell6<V> {
    #[inline(always)]
    fn load<L: SimdLevel<I32 = V>, const K: u8>(l: L, c: &[i32], zero: V) -> Self {
        if K == 0 {
            Cell6 {
                hv: load_field(l, c, 0),
                ha: zero,
                hb: zero,
                ev: load_field(l, c, 3),
                ea: zero,
                eb: zero,
            }
        } else {
            Cell6 {
                hv: load_field(l, c, 0),
                ha: load_field(l, c, 1),
                hb: load_field(l, c, 2),
                ev: load_field(l, c, 3),
                ea: load_field(l, c, 4),
                eb: load_field(l, c, 5),
            }
        }
    }

    #[inline(always)]
    fn store<L: SimdLevel<I32 = V>, const K: u8>(self, l: L, c: &mut [i32]) {
        store_field(l, c, 0, self.hv);
        store_field(l, c, 3, self.ev);
        if K != 0 {
            store_field(l, c, 1, self.ha);
            store_field(l, c, 2, self.hb);
            store_field(l, c, 4, self.ea);
            store_field(l, c, 5, self.eb);
        }
    }

    #[inline(always)]
    fn select<L: SimdLevel<I32 = V>, const K: u8>(l: L, mask: V, a: Self, b: Self) -> Self {
        Cell6 {
            hv: l.select_i32(mask, a.hv, b.hv),
            ev: l.select_i32(mask, a.ev, b.ev),
            ha: if K == 0 { a.ha } else { l.select_i32(mask, a.ha, b.ha) },
            hb: if K == 0 { a.hb } else { l.select_i32(mask, a.hb, b.hb) },
            ea: if K == 0 { a.ea } else { l.select_i32(mask, a.ea, b.ea) },
            eb: if K == 0 { a.eb } else { l.select_i32(mask, a.eb, b.eb) },
        }
    }

    /// Lane `b` takes lane `b + 1`'s cell; the last lane takes `fill`.
    #[inline(always)]
    fn shift_down<L: SimdLevel<I32 = V>>(self, l: L, fill: Self) -> Self {
        Cell6 {
            hv: l.shift_lanes_down_i32(self.hv, fill.hv),
            ha: l.shift_lanes_down_i32(self.ha, fill.ha),
            hb: l.shift_lanes_down_i32(self.hb, fill.hb),
            ev: l.shift_lanes_down_i32(self.ev, fill.ev),
            ea: l.shift_lanes_down_i32(self.ea, fill.ea),
            eb: l.shift_lanes_down_i32(self.eb, fill.eb),
        }
    }
}

/// The per-column state a lane hands to the next lane (the next block of
/// the same column): the vertical gap cell with its statistics and the
/// column maximum so far (value, query row, statistics).
#[derive(Clone, Copy)]
struct WaveCarry<V> {
    vv: V,
    va: V,
    vb: V,
    best: V,
    row: V,
    a: V,
    b: V,
}

#[derive(Clone, Copy)]
struct WaveConsts<V> {
    zero: V,
    one: V,
    neg_inf: V,
    go: V,
    ge: V,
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
fn wave_row<L: SimdLevel, const K: u8, const MASKED: bool>(
    l: L,
    st: &mut WaveCarry<L::I32>,
    diag: Cell6<L::I32>,
    left: Cell6<L::I32>,
    p: L::I32,
    row: L::I32,
    mask: L::I32,
    c: WaveConsts<L::I32>,
    cell: &mut [i32],
) -> Cell6<L::I32> {
    let WaveConsts { zero, one, neg_inf, go, ge } = c;
    let mut cv = l.add_i32(diag.hv, l.shr1_i32(p));
    let (mut ca, mut cb) = (diag.ha, diag.hb);
    let (mut hv, mut ha, mut hb) = (left.ev, left.ea, left.eb);
    if K == 1 {
        ca = l.add_i32(ca, l.and_i32(p, one));
        cb = l.add_i32(cb, one);
        hb = l.add_i32(hb, one);
        st.vb = l.add_i32(st.vb, one);
    } else if K == 2 {
        ca = l.add_i32(ca, l.sub_i32(one, l.and_i32(p, one)));
    }
    let t1 = l.ge_i32(hv, cv);
    cv = l.max_i32(cv, hv);
    if K != 0 {
        ca = l.select_i32(t1, ha, ca);
        cb = l.select_i32(t1, hb, cb);
    }
    let t2 = l.ge_i32(st.vv, cv);
    cv = l.max_i32(l.max_i32(cv, st.vv), zero);
    if K != 0 {
        ca = l.select_i32(t2, st.va, ca);
        cb = l.select_i32(t2, st.vb, cb);
    }
    // VectorRowCounter: the last row with the column maximum.
    let counted = if MASKED { l.and_i32(cv, mask) } else { cv };
    let up = l.ge_i32(counted, st.best);
    st.best = l.max_i32(st.best, counted);
    st.row = l.select_i32(up, row, st.row);
    if K != 0 {
        st.a = l.select_i32(up, ca, st.a);
        st.b = l.select_i32(up, cb, st.b);
    }
    st.vv = l.sub_i32(st.vv, ge);
    hv = l.sub_i32(hv, ge);
    let ov = l.sub_i32(cv, go);
    let ob = if K == 2 { l.add_i32(cb, one) } else { cb };
    let t3 = l.ge_i32(ov, hv);
    hv = l.max_i32(hv, ov);
    if K != 0 {
        ha = l.select_i32(t3, ca, ha);
        hb = l.select_i32(t3, ob, hb);
    }
    let t4 = l.ge_i32(ov, st.vv);
    st.vv = l.max_i32(st.vv, ov);
    if K != 0 {
        st.va = l.select_i32(t4, ca, st.va);
        st.vb = l.select_i32(t4, ob, st.vb);
        let z = l.eq_i32(cv, zero);
        ca = l.select_i32(z, zero, ca);
        cb = l.select_i32(z, zero, cb);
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
        new = Cell6::select::<L, K>(l, mask, new, Cell6::load::<L, K>(l, cell, zero));
        st.vv = l.select_i32(mask, st.vv, neg_inf);
        st.va = l.select_i32(mask, st.va, zero);
        st.vb = l.select_i32(mask, st.vb, zero);
    }
    new.store::<L, K>(l, cell);
    new
}

/// Row `r` of rows of `stride` values (a slice of known length, so the
/// field accesses need no further bounds checks).
#[inline(always)]
fn block_row(rows: &[i32], r: usize, stride: usize) -> &[i32] {
    &rows[r * stride..][..stride]
}

#[inline(always)]
fn block_row_mut(rows: &mut [i32], r: usize, stride: usize) -> &mut [i32] {
    &mut rows[r * stride..][..stride]
}

/// Profile entries of block row `r` in each lane (lane `b`'s entries start
/// at `start[b]`); the last lane's entry only if `last_lane`, else 0.
#[inline(always)]
fn profile_entries<L: SimdLevel>(
    l: L,
    profile: &[i16],
    start: &[usize; MAX_I32_LANES],
    r: usize,
    last_lane: bool,
) -> L::I32 {
    let n = L::I32_LANES;
    let mut v = [0i32; MAX_I32_LANES];
    for b in 0..n - 1 {
        v[b] = i32::from(profile[start[b] + r]);
    }
    if last_lane {
        v[n - 1] = i32::from(profile[start[n - 1] + r]);
    }
    l.load_i32(&v)
}

/// Lanes whose valid rows `lo..=hi` contain block row `r`.
#[inline(always)]
fn row_mask<L: SimdLevel>(l: L, lo: L::I32, hi: L::I32, r: usize) -> L::I32 {
    let rv = l.splat_i32(r as i32);
    l.and_i32(l.ge_i32(rv, lo), l.ge_i32(hi, rv))
}

/// The arguments of [`stat_banded_sw`] for [`banded_wave_impl`].
struct BandWave<'q> {
    query: &'q [Letter],
    subject: &'q [Letter],
    d_begin: i32,
    d_end: i32,
    table: &'q [i32; 32 * 32],
    gap_open: i32,
    gap_extend: i32,
    query_cbs: &'q [i8],
    target_matrix: Option<&'q TargetMatrix>,
    kind: StatKind,
    scratch: &'q mut BandScratch,
}

impl SimdKernel for BandWave<'_> {
    type Output = Option<StatResult>;

    #[inline(always)]
    fn run<L: SimdLevel>(self, l: L) -> Option<StatResult> {
        match self.kind {
            StatKind::None => banded_wave_impl::<L, 0>(l, self),
            StatKind::Forward => banded_wave_impl::<L, 1>(l, self),
            StatKind::Backward => banded_wave_impl::<L, 2>(l, self),
        }
    }
}

/// [`banded_impl`] (`K` 1/2) or `banded_score_impl` (`K` 0) of one subject
/// on all `n = I32_LANES` lanes, for wide bands (round 28). The band
/// diagonals are split into `n` blocks of `m` diagonals and lane `b`
/// computes block `b` of column `t - b` at step `t` (a wavefront, as
/// [`wave_impl`] for the full matrix). In diagonal coordinates (`k` = row -
/// column - `d_begin`) a cell needs the diagonal cell (`k`, previous
/// column: the lane's own block from the step before), the vertical gap of
/// `k - 1` in the same column (the bottom of block `b - 1`, computed by lane
/// `b - 1` one step earlier and passed on by a lane shift with the column
/// maximum so far) and the horizontal gap of `k + 1` in the previous column.
/// For the last row of a block that is the first row of block `b + 1` in
/// the previous column, which lane `b + 1` computes in the same step, in its
/// first row: it is kept and passed down by a lane shift. Lanes outside the
/// matrix, the band or the subject are masked, so every lane block holds
/// exactly the cells the scalar kernel's band holds at that point, and every
/// cell, column maximum (merged block by block in row order) and the best
/// cell (columns completed in order by the last lane) equal the scalar
/// kernel's, for any `n`.
///
/// `None` if a profile score is outside `BAND_WAVE_SCORE_LIMIT`.
#[inline(always)]
fn banded_wave_impl<L: SimdLevel, const K: u8>(l: L, args: BandWave<'_>) -> Option<StatResult> {
    let BandWave {
        query,
        subject,
        d_begin,
        d_end,
        table,
        gap_open,
        gap_extend,
        query_cbs,
        target_matrix,
        kind: _,
        scratch,
    } = args;
    let n = L::I32_LANES;
    let stride = ROW_FIELDS * n;
    let qlen = query.len();
    let slen = subject.len();
    let w = (i64::from(d_end) - i64::from(d_begin)) as usize;
    debug_assert!(w as i64 >= BAND_WAVE_MIN_WIDTH && qlen > 0 && slen > 0);
    let m = w.div_ceil(n);
    // Padding diagonals at the end of the last block.
    let pad = n * m - w;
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
    let slot = &profile.slot[..];
    let profile = &profile.rows[..];

    // A fresh block row: zero cells, -inf gap cells.
    let mut fresh = [0i32; ROW_FIELDS * MAX_I32_LANES];
    fresh[3 * n..4 * n].fill(neg_inf);
    let fresh = &fresh[..stride];
    wave.clear();
    for _ in 0..m {
        wave.extend_from_slice(fresh);
    }
    masked.clear();
    masked.resize(m * n, 0);
    // Plain slices: the loops then keep their pointers and lengths in
    // registers (stores through them cannot change a `Vec` header).
    let wave = &mut wave[..];
    let masked = &mut masked[..];

    let c = WaveConsts {
        zero: l.splat_i32(0),
        one: l.splat_i32(1),
        neg_inf: l.splat_i32(neg_inf),
        go: l.splat_i32(gap_open),
        ge: l.splat_i32(gap_extend),
    };
    let zero = c.zero;
    let all = l.splat_i32(-1);
    let mut tail = [-1i32; MAX_I32_LANES];
    tail[n - 1] = 0;
    let tail = l.load_i32(&tail);
    // The horizontal gap cell entering the last diagonal from above the band.
    let fill = Cell6::load::<L, K>(l, fresh, zero);

    let (qlen_i, db) = (qlen as i64, i64::from(d_begin));
    // Columns with cells (the scalar kernel skips the others).
    let j0 = (1 - i64::from(d_end)).max(0);
    let j1 = (slen as i64).min(qlen_i - db);
    let mut result = StatResult::default();
    if j0 >= j1 {
        return Some(result);
    }
    let mut block_rows = [0i64; MAX_I32_LANES];
    for (b, rows) in block_rows.iter_mut().enumerate().take(n) {
        *rows = (m as i64).min(w as i64 - (b * m) as i64);
    }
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
    for t in j0..j1 + n as i64 - 1 {
        // Lane setup: valid rows `lo..=hi` of the lane's block, the query
        // row of its first block row, its profile row.
        let mut lo = [m as i32; MAX_I32_LANES];
        let mut hi = [-1i32; MAX_I32_LANES];
        let mut base = [0i32; MAX_I32_LANES];
        let mut base_i = [0i64; MAX_I32_LANES];
        let mut prow = [0usize; MAX_I32_LANES];
        let mut full = true;
        for b in 0..n {
            let j = t - b as i64;
            let kb = (b * m) as i64;
            let first = kb + j + db;
            base_i[b] = first;
            // Rows of valid cells fit `i32` (they are query rows).
            base[b] = first as i32;
            if j < j0 || j >= j1 {
                full = false;
                continue;
            }
            let lo_b = (-first).max(0);
            let hi_b = (block_rows[b] - 1).min(qlen_i - 1 - first);
            if lo_b > hi_b {
                full = false;
                continue;
            }
            lo[b] = lo_b as i32;
            hi[b] = hi_b as i32;
            full &= lo_b == 0 && hi_b == block_rows[b] - 1;
            prow[b] = usize::from(slot[subject[j as usize] as u8 as usize]) * qlen;
        }
        if !full {
            // Profile entries of the valid rows (the masked rows' entries
            // are never used).
            for b in 0..n {
                for r in lo[b].max(0)..=hi[b] {
                    let i = (base_i[b] + i64::from(r)) as usize;
                    masked[r as usize * n + b] = i32::from(profile[prow[b] + i]);
                }
            }
        }
        let mut st = WaveCarry {
            vv: l.shift_lanes_up_i32(out.vv, c.neg_inf),
            va: l.shift_lanes_up_i32(out.va, zero),
            vb: l.shift_lanes_up_i32(out.vb, zero),
            best: l.shift_lanes_up_i32(out.best, zero),
            row: l.shift_lanes_up_i32(out.row, zero),
            a: l.shift_lanes_up_i32(out.a, zero),
            b: l.shift_lanes_up_i32(out.b, zero),
        };
        let mut rowv = l.load_i32(&base);
        if full {
            // Every lane block is inside the matrix and the band (but the
            // last lane's padding rows). Lane `b`'s profile entries start at
            // `start[b]`.
            let mut start = [0usize; MAX_I32_LANES];
            for b in 0..n {
                start[b] = prow[b] + base_i[b] as usize;
            }
            let last_rows = block_rows[n - 1] as usize;
            let diag = Cell6::load::<L, K>(l, block_row(wave, 0, stride), zero);
            let mut left = Cell6::load::<L, K>(l, block_row(wave, 1, stride), zero);
            let pv = profile_entries(l, profile, &start, 0, true);
            let first =
                wave_row::<L, K, false>(l, &mut st, diag, left, pv, rowv, all, c, block_row_mut(wave, 0, stride));
            let open_rows = (m - 1).min(m - pad);
            for r in 1..open_rows {
                rowv = l.add_i32(rowv, c.one);
                let diag = left;
                left = Cell6::load::<L, K>(l, block_row(wave, r + 1, stride), zero);
                let pv = profile_entries(l, profile, &start, r, true);
                wave_row::<L, K, false>(l, &mut st, diag, left, pv, rowv, all, c, block_row_mut(wave, r, stride));
            }
            for r in open_rows..m {
                rowv = l.add_i32(rowv, c.one);
                let diag = left;
                left = if r + 1 < m {
                    Cell6::load::<L, K>(l, block_row(wave, r + 1, stride), zero)
                } else {
                    first.shift_down(l, fill)
                };
                // The last lane's padding rows have no entry.
                let pv = profile_entries(l, profile, &start, r, r < last_rows);
                let mask = if r < m - pad { all } else { tail };
                wave_row::<L, K, true>(l, &mut st, diag, left, pv, rowv, mask, c, block_row_mut(wave, r, stride));
            }
        } else {
            let lov = l.load_i32(&lo);
            let hiv = l.load_i32(&hi);
            let diag = Cell6::load::<L, K>(l, block_row(wave, 0, stride), zero);
            let mut left = Cell6::load::<L, K>(l, block_row(wave, 1, stride), zero);
            let pv = l.load_i32(&masked[..]);
            let first = wave_row::<L, K, true>(
                l,
                &mut st,
                diag,
                left,
                pv,
                rowv,
                row_mask(l, lov, hiv, 0),
                c,
                block_row_mut(wave, 0, stride),
            );
            for r in 1..m {
                rowv = l.add_i32(rowv, c.one);
                let diag = left;
                left = if r + 1 < m {
                    Cell6::load::<L, K>(l, block_row(wave, r + 1, stride), zero)
                } else {
                    first.shift_down(l, fill)
                };
                let pv = l.load_i32(&masked[r * n..]);
                wave_row::<L, K, true>(
                    l,
                    &mut st,
                    diag,
                    left,
                    pv,
                    rowv,
                    row_mask(l, lov, hiv, r),
                    c,
                    block_row_mut(wave, r, stride),
                );
            }
        }
        out = st;
        // The last lane has completed column `t - (n - 1)`.
        let col = t - (n as i64 - 1);
        if col >= j0 {
            let mut v = [0i32; MAX_I32_LANES];
            l.store_i32(&mut v, out.best);
            let col_best = v[n - 1];
            if col_best > best {
                best = col_best;
                l.store_i32(&mut v, out.row);
                let max_i = v[n - 1];
                let (mut a, mut b) = (0, 0);
                if K != 0 {
                    l.store_i32(&mut v, out.a);
                    a = v[n - 1];
                    l.store_i32(&mut v, out.b);
                    b = v[n - 1];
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

/// [`stat_full_sw_lane_jobs`] at a given test level.
#[cfg(test)]
fn lane_jobs_at(
    level: crate::util::simd::level::testing::TestLevel,
    query: &[Letter],
    jobs: &[LaneJob<'_>],
    table: &[i32; 32 * 32],
    query_cbs: &[i8],
    kind: StatKind,
    scratch: &mut LaneScratch,
) -> Vec<StatResult> {
    level.run(LaneJobs {
        query,
        jobs,
        table,
        query_cbs,
        kind,
        scratch,
    })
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
    use crate::util::simd::level::testing::test_levels;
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
        let jobs: Vec<LaneJob<'_>> = refs
            .iter()
            .map(|&subject| LaneJob { subject, matrix: None, gap_open: go, gap_extend: m.gap_extend() })
            .collect();
        for kind in [StatKind::None, StatKind::Forward, StatKind::Backward] {
            for bias in [&[][..], &cbs[..]] {
                let dispatched = stat_full_sw_lanes(
                    &query,
                    &refs,
                    m.matrix32(),
                    go,
                    m.gap_extend(),
                    bias,
                    kind,
                    &mut LaneScratch::default(),
                );
                let mut lanes = Vec::new();
                for level in test_levels() {
                    let got = lane_jobs_at(
                        level,
                        &query,
                        &jobs,
                        m.matrix32(),
                        bias,
                        kind,
                        &mut LaneScratch::default(),
                    );
                    assert_eq!(got, dispatched, "{level:?}");
                    lanes.extend(got);
                }
                for (s, got) in subjects.iter().cycle().zip(lanes) {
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
                let mut got = stat_full_sw_lane_jobs(
                    &query,
                    &jobs,
                    m.matrix32(),
                    bias,
                    kind,
                    &mut LaneScratch::default(),
                );
                for level in test_levels() {
                    got.extend(lane_jobs_at(
                        level,
                        &query,
                        &jobs,
                        m.matrix32(),
                        bias,
                        kind,
                        &mut LaneScratch::default(),
                    ));
                }
                for (job, got) in jobs.iter().cycle().zip(got) {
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
    use crate::util::simd::level::testing::test_levels;
    use crate::stats::score_matrix::ScoreMatrix;

    /// Round 25 (PM-3): one or two subjects run through the wavefront kernel;
    /// it must give `stat_full_sw`'s result for every query length (row
    /// blocks of unequal size), subjects shorter than the lane count, target
    /// matrices, bias and all cell kinds, at every level (four lanes, and
    /// eight with `Portable<32>`, which also waves up to four subjects).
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
            let count = 1 + rnd(4) as usize;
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
                    let mut got =
                        stat_full_sw_lane_jobs(&query, &jobs, m.matrix32(), bias, kind, &mut scratch);
                    for level in test_levels() {
                        got.extend(lane_jobs_at(
                            level,
                            &query,
                            &jobs,
                            m.matrix32(),
                            bias,
                            kind,
                            &mut scratch,
                        ));
                    }
                    for (job, got) in jobs.iter().cycle().zip(got) {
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
        assert!(waved > 30, "{waved}");
    }
}

#[cfg(test)]
mod band_tests {
    use super::*;
    use crate::stats::score_matrix::ScoreMatrix;
    use crate::util::simd::level::testing::{test_levels, TestLevel};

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
                let wave_at = |level: TestLevel, scratch: &mut BandScratch| {
                    level
                        .run(BandWave {
                            query: args.0,
                            subject: args.1,
                            d_begin: args.2,
                            d_end: args.3,
                            table: args.4,
                            gap_open: args.5,
                            gap_extend: args.6,
                            query_cbs: args.7,
                            target_matrix: args.8,
                            kind,
                            scratch,
                        })
                        .expect("profile scores in range")
                };
                let levels = test_levels();
                let wave = wave_at(levels[0], &mut scratch);
                for &level in &levels[1..] {
                    assert_eq!(
                        wave_at(level, &mut scratch),
                        wave,
                        "case {case} band {d_begin}..{d_end} {kind:?} {level:?}"
                    );
                }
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
