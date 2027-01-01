//! Trace-free SWIPE endpoint kernels, written once over
//! [`SimdLevel`](crate::util::simd::level::SimdLevel).
//!
//! A batch has the AVX2 lane count at every level: 32 byte lanes or 16 word
//! lanes ([`Lane::BATCH`]). A [`Vector`] is `R` native registers of one
//! level; with 128-bit registers (NEON, SSE4.1, `Portable<16>`) a full batch
//! is a register pair (`R = 2`), with 256-bit registers (AVX2,
//! `Portable<32>`) one register. Every level therefore runs the same batches
//! with the same saturating recurrence, row-counter wrap, tie rules and
//! overflow mask (a lane whose best score reached the lane maximum), so
//! promotion of saturated lanes to the next tier happens for the same targets
//! in the same order (AUDIT_DECISIONS C-2). A batch of at most one
//! register's lanes runs on one register (`R = 1`, round 27 PF-2): the same
//! per-lane results at half the vector work.

use super::{geometry, Endpoint, EndpointBatch, EndpointScratch, TraceTarget};
use crate::basic::value::{Letter, AMINO_ACID_COUNT, LETTER_MASK, SUPER_HARD_MASK};
use crate::stats::cbs::TargetMatrix;
use crate::stats::score_matrix::ScoreMatrix;
use crate::util::simd::level::{self, SimdKernel, SimdLevel};

/// A target of the refilling kernels: its subject and optional
/// target-specific (CBS) matrix.
pub(super) type StreamTarget<'t> = (&'t [Letter], Option<&'t TargetMatrix>);

/// One DP row of a whole byte batch, aligned for register loads.
#[derive(Clone, Copy)]
#[repr(C, align(32))]
pub(super) struct Row8([i8; 32]);

/// One DP row of a whole word batch.
#[derive(Clone, Copy)]
#[repr(C, align(32))]
pub(super) struct Row16([i16; 16]);

/// A score lane type (byte or word tier) and its operations at every level.
pub(super) trait Lane: Copy + PartialOrd + 'static {
    const MIN: Self;
    const MAX: Self;
    const ZERO: Self;
    /// Lanes of a batch (the AVX2 register width).
    const BATCH: usize;
    /// A native register of level `L`.
    type Reg<L: SimdLevel>: Copy;
    /// A DP row of `BATCH` lanes.
    type Row: Copy;
    /// C++ narrowing conversion (wraps).
    fn wrap(value: i32) -> Self;
    fn widen(self) -> i32;
    fn from_i8(value: i8) -> Self;
    fn row(value: Self) -> Self::Row;
    fn row_lanes(row: &Self::Row) -> &[Self];
    fn row_lanes_mut(row: &mut Self::Row) -> &mut [Self];
    fn rows(scratch: &mut EndpointScratch) -> (&mut Vec<Self::Row>, &mut Vec<Self::Row>);
    fn reg_lanes<L: SimdLevel>() -> usize;
    fn splat<L: SimdLevel>(level: L, value: Self) -> Self::Reg<L>;
    fn load<L: SimdLevel>(level: L, src: &[Self]) -> Self::Reg<L>;
    fn store<L: SimdLevel>(level: L, dst: &mut [Self], value: Self::Reg<L>);
    fn adds<L: SimdLevel>(level: L, a: Self::Reg<L>, b: Self::Reg<L>) -> Self::Reg<L>;
    fn subs<L: SimdLevel>(level: L, a: Self::Reg<L>, b: Self::Reg<L>) -> Self::Reg<L>;
    fn max<L: SimdLevel>(level: L, a: Self::Reg<L>, b: Self::Reg<L>) -> Self::Reg<L>;
    fn and<L: SimdLevel>(level: L, a: Self::Reg<L>, b: Self::Reg<L>) -> Self::Reg<L>;
    fn select_eq<L: SimdLevel>(
        level: L,
        a: Self::Reg<L>,
        b: Self::Reg<L>,
        if_equal: Self::Reg<L>,
        otherwise: Self::Reg<L>,
    ) -> Self::Reg<L>;
    /// The 32-letter byte table of query letter `ql` the standard profile
    /// looks up (the two 16-column `pshufb` tables of the AVX2 kernels).
    fn standard_table(matrix: &ScoreMatrix, ql: usize) -> [i8; 32];
    /// The standard profile registers of one table for the subject letters.
    fn standard_profile<L: SimdLevel, const R: usize>(
        level: L,
        table: &[i8; 32],
        subject: &[i8; 32],
        bias: Self::Reg<L>,
    ) -> [Self::Reg<L>; R];
    /// The bias the standard profile removes (the word tier's unsigned table).
    fn standard_bias(matrix: &ScoreMatrix) -> Self;
    /// Standard-matrix entry used by the gathered (mixed adjusted) profile.
    fn standard_entry(matrix: &ScoreMatrix, query_letter: usize, subject_letter: usize) -> Self;
}

/// Splits the 32-entry table `low[0..16] ++ high[0..16]` of row `ql` of the
/// 16-column split tables.
#[inline(always)]
fn split_table(low: &[i8; 1024], high: &[i8; 1024], ql: usize) -> [i8; 32] {
    let mut table = [0; 32];
    table[..16].copy_from_slice(&low[ql * 32..ql * 32 + 16]);
    table[16..].copy_from_slice(&high[ql * 32..ql * 32 + 16]);
    table
}

impl Lane for i8 {
    const MIN: Self = i8::MIN;
    const MAX: Self = i8::MAX;
    const ZERO: Self = 0;
    const BATCH: usize = 32;
    type Reg<L: SimdLevel> = L::I8;
    type Row = Row8;
    #[inline(always)]
    fn wrap(value: i32) -> Self {
        value as i8
    }
    #[inline(always)]
    fn widen(self) -> i32 {
        self as i32
    }
    #[inline(always)]
    fn from_i8(value: i8) -> Self {
        value
    }
    #[inline(always)]
    fn row(value: Self) -> Row8 {
        Row8([value; 32])
    }
    #[inline(always)]
    fn row_lanes(row: &Row8) -> &[i8] {
        &row.0
    }
    #[inline(always)]
    fn row_lanes_mut(row: &mut Row8) -> &mut [i8] {
        &mut row.0
    }
    #[inline(always)]
    fn rows(scratch: &mut EndpointScratch) -> (&mut Vec<Row8>, &mut Vec<Row8>) {
        (&mut scratch.score8, &mut scratch.hgap8)
    }
    #[inline(always)]
    fn reg_lanes<L: SimdLevel>() -> usize {
        L::I8_LANES
    }
    #[inline(always)]
    fn splat<L: SimdLevel>(level: L, value: i8) -> L::I8 {
        level.splat_i8(value)
    }
    #[inline(always)]
    fn load<L: SimdLevel>(level: L, src: &[i8]) -> L::I8 {
        level.load_i8(src)
    }
    #[inline(always)]
    fn store<L: SimdLevel>(level: L, dst: &mut [i8], value: L::I8) {
        level.store_i8(dst, value)
    }
    #[inline(always)]
    fn adds<L: SimdLevel>(level: L, a: L::I8, b: L::I8) -> L::I8 {
        level.adds_i8(a, b)
    }
    #[inline(always)]
    fn subs<L: SimdLevel>(level: L, a: L::I8, b: L::I8) -> L::I8 {
        level.subs_i8(a, b)
    }
    #[inline(always)]
    fn max<L: SimdLevel>(level: L, a: L::I8, b: L::I8) -> L::I8 {
        level.max_i8(a, b)
    }
    #[inline(always)]
    fn and<L: SimdLevel>(level: L, a: L::I8, b: L::I8) -> L::I8 {
        level.and_i8(a, b)
    }
    #[inline(always)]
    fn select_eq<L: SimdLevel>(level: L, a: L::I8, b: L::I8, x: L::I8, y: L::I8) -> L::I8 {
        level.select_eq_i8(a, b, x, y)
    }
    #[inline(always)]
    fn standard_table(matrix: &ScoreMatrix, ql: usize) -> [i8; 32] {
        split_table(matrix.matrix8_low(), matrix.matrix8_high(), ql)
    }
    #[inline(always)]
    fn standard_profile<L: SimdLevel, const R: usize>(
        level: L,
        table: &[i8; 32],
        subject: &[i8; 32],
        _bias: L::I8,
    ) -> [L::I8; R] {
        std::array::from_fn(|r| {
            level.profile_lookup32_i8(table, level.load_i8(&subject[r * L::I8_LANES..]))
        })
    }
    #[inline(always)]
    fn standard_bias(_matrix: &ScoreMatrix) -> i8 {
        0
    }
    #[inline(always)]
    fn standard_entry(matrix: &ScoreMatrix, ql: usize, sl: usize) -> i8 {
        matrix.matrix8()[ql * 32 + sl]
    }
}

impl Lane for i16 {
    const MIN: Self = i16::MIN;
    const MAX: Self = i16::MAX;
    const ZERO: Self = 0;
    const BATCH: usize = 16;
    type Reg<L: SimdLevel> = L::I16;
    type Row = Row16;
    #[inline(always)]
    fn wrap(value: i32) -> Self {
        value as i16
    }
    #[inline(always)]
    fn widen(self) -> i32 {
        self as i32
    }
    #[inline(always)]
    fn from_i8(value: i8) -> Self {
        value as i16
    }
    #[inline(always)]
    fn row(value: Self) -> Row16 {
        Row16([value; 16])
    }
    #[inline(always)]
    fn row_lanes(row: &Row16) -> &[i16] {
        &row.0
    }
    #[inline(always)]
    fn row_lanes_mut(row: &mut Row16) -> &mut [i16] {
        &mut row.0
    }
    #[inline(always)]
    fn rows(scratch: &mut EndpointScratch) -> (&mut Vec<Row16>, &mut Vec<Row16>) {
        (&mut scratch.score16, &mut scratch.hgap16)
    }
    #[inline(always)]
    fn reg_lanes<L: SimdLevel>() -> usize {
        L::I16_LANES
    }
    #[inline(always)]
    fn splat<L: SimdLevel>(level: L, value: i16) -> L::I16 {
        level.splat_i16(value)
    }
    #[inline(always)]
    fn load<L: SimdLevel>(level: L, src: &[i16]) -> L::I16 {
        level.load_i16(src)
    }
    #[inline(always)]
    fn store<L: SimdLevel>(level: L, dst: &mut [i16], value: L::I16) {
        level.store_i16(dst, value)
    }
    #[inline(always)]
    fn adds<L: SimdLevel>(level: L, a: L::I16, b: L::I16) -> L::I16 {
        level.adds_i16(a, b)
    }
    #[inline(always)]
    fn subs<L: SimdLevel>(level: L, a: L::I16, b: L::I16) -> L::I16 {
        level.subs_i16(a, b)
    }
    #[inline(always)]
    fn max<L: SimdLevel>(level: L, a: L::I16, b: L::I16) -> L::I16 {
        level.max_i16(a, b)
    }
    #[inline(always)]
    fn and<L: SimdLevel>(level: L, a: L::I16, b: L::I16) -> L::I16 {
        level.and_i16(a, b)
    }
    #[inline(always)]
    fn select_eq<L: SimdLevel>(level: L, a: L::I16, b: L::I16, x: L::I16, y: L::I16) -> L::I16 {
        level.select_eq_i16(a, b, x, y)
    }
    #[inline(always)]
    fn standard_table(matrix: &ScoreMatrix, ql: usize) -> [i8; 32] {
        split_table(matrix.matrix8u_low(), matrix.matrix8u_high(), ql)
    }
    /// As the AVX2 word profile: the biased unsigned byte lookup, widened
    /// (high byte cleared), minus the bias with saturation. The 16 word
    /// lanes are the low and high halves of one byte lookup.
    #[inline(always)]
    fn standard_profile<L: SimdLevel, const R: usize>(
        level: L,
        table: &[i8; 32],
        subject: &[i8; 32],
        bias: L::I16,
    ) -> [L::I16; R] {
        assert!(R * L::I16_LANES <= L::I8_LANES && R <= 2);
        let unsigned = level.profile_lookup32_i8(table, level.load_i8(subject));
        let byte = level.splat_i16(0xff);
        std::array::from_fn(|r| {
            let wide = if r == 0 {
                level.widen_low_i8(unsigned)
            } else {
                level.widen_high_i8(unsigned)
            };
            level.subs_i16(level.and_i16(wide, byte), bias)
        })
    }
    #[inline(always)]
    fn standard_bias(matrix: &ScoreMatrix) -> i16 {
        matrix.bias() as i16
    }
    #[inline(always)]
    fn standard_entry(matrix: &ScoreMatrix, ql: usize, sl: usize) -> i16 {
        matrix.matrix16()[ql * 32 + sl]
    }
}

/// `R` registers of level `L` holding `R * T::reg_lanes::<L>()` lanes; lane
/// `k` of a load or store is element `k` of the array.
#[derive(Clone, Copy)]
struct Vector<L: SimdLevel, T: Lane, const R: usize> {
    level: L,
    regs: [T::Reg<L>; R],
}

impl<L: SimdLevel, T: Lane, const R: usize> Vector<L, T, R> {
    #[inline(always)]
    fn lanes() -> usize {
        R * T::reg_lanes::<L>()
    }
    #[inline(always)]
    fn splat(level: L, value: T) -> Self {
        Self {
            level,
            regs: [T::splat(level, value); R],
        }
    }
    /// The first [`Self::lanes`] values of `values`.
    #[inline(always)]
    fn load(level: L, values: &[T; 32]) -> Self {
        let lanes = T::reg_lanes::<L>();
        Self {
            level,
            regs: std::array::from_fn(|r| T::load(level, &values[r * lanes..])),
        }
    }
    #[inline(always)]
    fn store(self, out: &mut [T; 32]) {
        let lanes = T::reg_lanes::<L>();
        for r in 0..R {
            T::store(self.level, &mut out[r * lanes..], self.regs[r]);
        }
    }
    #[inline(always)]
    fn load_row(level: L, row: &T::Row) -> Self {
        let lanes = T::reg_lanes::<L>();
        let row = T::row_lanes(row);
        Self {
            level,
            regs: std::array::from_fn(|r| T::load(level, &row[r * lanes..])),
        }
    }
    #[inline(always)]
    fn store_row(self, row: &mut T::Row) {
        let lanes = T::reg_lanes::<L>();
        let row = T::row_lanes_mut(row);
        for r in 0..R {
            T::store(self.level, &mut row[r * lanes..], self.regs[r]);
        }
    }
    #[inline(always)]
    fn zip(self, other: Self, op: impl Fn(L, T::Reg<L>, T::Reg<L>) -> T::Reg<L>) -> Self {
        Self {
            level: self.level,
            regs: std::array::from_fn(|r| op(self.level, self.regs[r], other.regs[r])),
        }
    }
    #[inline(always)]
    fn adds(self, other: Self) -> Self {
        self.zip(other, T::adds)
    }
    #[inline(always)]
    fn subs(self, other: Self) -> Self {
        self.zip(other, T::subs)
    }
    #[inline(always)]
    fn max(self, other: Self) -> Self {
        self.zip(other, T::max)
    }
    #[inline(always)]
    fn and(self, other: Self) -> Self {
        self.zip(other, T::and)
    }
    /// `if a == b { value } else { current }` lane by lane.
    #[inline(always)]
    fn select_eq(current: Self, value: Self, a: Self, b: Self) -> Self {
        let level = current.level;
        Self {
            level,
            regs: std::array::from_fn(|r| {
                T::select_eq(level, a.regs[r], b.regs[r], value.regs[r], current.regs[r])
            }),
        }
    }
}

/// Standard-matrix profile tables of one call.
struct StandardTables<L: SimdLevel, T: Lane> {
    tables: [[i8; 32]; AMINO_ACID_COUNT],
    bias: T::Reg<L>,
}

impl<L: SimdLevel, T: Lane> StandardTables<L, T> {
    #[inline(always)]
    fn new(level: L, matrix: &ScoreMatrix) -> Self {
        Self {
            tables: std::array::from_fn(|ql| T::standard_table(matrix, ql)),
            bias: T::splat(level, T::standard_bias(matrix)),
        }
    }
    /// Upstream's AVX2 `ScoreVector(letter, subject)` for every query letter.
    #[inline(always)]
    fn profile<const R: usize>(&self, level: L, subject: &[i8; 32]) -> [Vector<L, T, R>; 32] {
        let mut profile = [Vector::splat(level, T::ZERO); 32];
        for (slot, table) in profile.iter_mut().zip(&self.tables) {
            slot.regs = T::standard_profile::<L, R>(level, table, subject, self.bias);
        }
        profile
    }
}

#[inline(always)]
fn gathered_profile<'m, L: SimdLevel, T: Lane, const R: usize>(
    level: L,
    matrix: &ScoreMatrix,
    lanes: usize,
    lane_matrix: impl Fn(usize) -> Option<&'m TargetMatrix>,
    subject: &[i8; 32],
    live: &[bool; 32],
) -> [Vector<L, T, R>; 32] {
    let mut profile = [Vector::splat(level, T::ZERO); 32];
    for (ql, slot) in profile[..AMINO_ACID_COUNT].iter_mut().enumerate() {
        let mut scores = [T::ZERO; 32];
        for lane in 0..lanes {
            if !live[lane] {
                continue;
            }
            let sl = subject[lane] as usize;
            scores[lane] = if let Some(adjusted) = lane_matrix(lane) {
                T::from_i8(adjusted.scores[sl * 32 + ql])
            } else {
                T::standard_entry(matrix, ql, sl)
            };
        }
        *slot = Vector::load(level, &scores);
    }
    profile
}

/// Upstream `full_swipe.h` no-trace kernel: exactly `query.len()` rows,
/// every subject lane starting at column 0.
#[inline(always)]
fn full_impl<
    L: SimdLevel,
    T: Lane,
    const R: usize,
    const SEMI_GLOBAL: bool,
    const HAS_CBS: bool,
    const STANDARD_ONLY: bool,
>(
    level: L,
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    track_query: bool,
    scratch: &mut EndpointScratch,
) -> EndpointBatch {
    assert!(targets.len() <= Vector::<L, T, R>::lanes() && Vector::<L, T, R>::lanes() <= 32);
    let delta = if SEMI_GLOBAL { T::ZERO } else { T::MIN };
    let zero = Vector::<L, T, R>::splat(level, delta);
    let (score_row, hgap_row) = T::rows(scratch);
    score_row.clear();
    hgap_row.clear();
    score_row.resize(query.len() + 1, T::row(delta));
    hgap_row.resize(query.len() + 1, T::row(delta));
    let go = Vector::splat(level, T::wrap(matrix.gap_open() + matrix.gap_extend()));
    let ge = Vector::splat(level, T::wrap(matrix.gap_extend()));
    let one = Vector::splat(level, T::wrap(1));
    let tables = STANDARD_ONLY.then(|| StandardTables::<L, T>::new(level, matrix));
    let mut best = [delta; 32];
    let mut best_query_end = [0i32; 32];
    let mut best_subject_end = [0i32; 32];
    let mut overflow = 0u32;
    let columns = targets
        .iter()
        .map(|target| target.subject.len())
        .max()
        .unwrap_or(0);
    let score_row = &mut score_row[..query.len() + 1];
    let hgap_row = &mut hgap_row[..query.len() + 1];
    for column in 0..columns {
        let mut subject = [0i8; 32];
        let mut live_add = [T::MIN; 32];
        let mut live = [false; 32];
        for lane in 0..targets.len() {
            if let Some(&letter) = targets[lane].subject.get(column) {
                subject[lane] = (letter & LETTER_MASK) as i8;
                live_add[lane] = T::ZERO;
                live[lane] = true;
            }
        }
        let live_mask = Vector::load(level, &live_add);
        let profile = match &tables {
            Some(tables) => tables.profile::<R>(level, &subject),
            None => gathered_profile::<L, T, R>(
                level,
                matrix,
                targets.len(),
                |lane| targets[lane].matrix,
                &subject,
                &live,
            ),
        };
        let mut diagonal = Vector::load_row(level, &score_row[0]);
        zero.store_row(&mut score_row[0]);
        zero.store_row(&mut hgap_row[0]);
        let mut vertical = zero.adds(live_mask);
        let mut col_best = zero;
        let mut row_counter = Vector::splat(level, delta);
        let mut row_max = zero;
        for (qpos, &ql) in query.iter().enumerate() {
            let next_diagonal = Vector::load_row(level, &score_row[qpos + 1]);
            let mut substitution = profile[(ql & LETTER_MASK) as usize].adds(live_mask);
            if HAS_CBS {
                substitution = substitution.adds(Vector::splat(level, T::from_i8(cbs[qpos])));
            }
            let diagonal_score = diagonal.adds(substitution);
            let horizontal = Vector::load_row(level, &hgap_row[qpos + 1]).adds(live_mask);
            let score = diagonal_score.max(horizontal).max(vertical);
            col_best = col_best.max(score);
            row_max = Vector::select_eq(row_max, row_counter, col_best, score);
            row_counter = row_counter.adds(one);
            let opened = score.subs(go);
            horizontal.subs(ge).max(opened).store_row(&mut hgap_row[qpos + 1]);
            vertical = vertical.subs(ge).max(opened);
            score.store_row(&mut score_row[qpos + 1]);
            diagonal = next_diagonal;
        }
        let mut scores = [delta; 32];
        let mut rows = [delta; 32];
        col_best.store(&mut scores);
        row_max.store(&mut rows);
        for lane in 0..targets.len() {
            if live[lane] && scores[lane] > best[lane] {
                best[lane] = scores[lane];
                best_query_end[lane] = rows[lane].widen() - delta.widen() + 1;
                best_subject_end[lane] = column as i32 + 1;
            }
        }
    }
    let mut out = EndpointBatch::empty(targets.len());
    for lane in 0..targets.len() {
        out.endpoints[lane] = Endpoint {
            score: best[lane].widen() - delta.widen(),
            query_end: if track_query { best_query_end[lane] } else { 1 },
            subject_end: best_subject_end[lane],
        };
        if best[lane] == T::MAX {
            overflow |= 1 << lane;
        }
    }
    out.overflow_mask = overflow;
    out
}

/// No target (refilling kernels).
const IDLE: usize = usize::MAX;

/// Upstream `banded_swipe.h` no-trace kernel (`VectorRowCounter` with
/// `TRACK`, else `DummyRowCounter`).
#[inline(always)]
fn banded_impl<
    L: SimdLevel,
    T: Lane,
    const R: usize,
    const SEMI_GLOBAL: bool,
    const HAS_CBS: bool,
    const STANDARD_ONLY: bool,
    const TRACK: bool,
>(
    level: L,
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    scratch: &mut EndpointScratch,
) -> EndpointBatch {
    assert!(targets.len() <= Vector::<L, T, R>::lanes() && Vector::<L, T, R>::lanes() <= 32);
    let g = geometry::<32>(query.len(), targets);
    let delta = if SEMI_GLOBAL { T::ZERO } else { T::MIN };
    let zero = Vector::<L, T, R>::splat(level, delta);
    let (score_row, hgap_row) = T::rows(scratch);
    score_row.clear();
    hgap_row.clear();
    score_row.resize(g.band, T::row(delta));
    hgap_row.resize(g.band + 1, T::row(delta));
    let max = T::MAX.widen();

    let mut gap_open = [T::ZERO; 32];
    let mut gap_extend = [T::ZERO; 32];
    let mut overflow = 0u32;
    let mut standard_lanes = [T::ZERO; 32];
    for lane in 0..targets.len() {
        let scale = if targets[lane].matrix.is_some() {
            targets[lane].matrix_scale.max(1)
        } else {
            1
        };
        let go = (matrix.gap_open() + matrix.gap_extend()).saturating_mul(scale);
        let ge = matrix.gap_extend().saturating_mul(scale);
        if !(0..=max).contains(&go) || !(0..=max).contains(&ge) {
            overflow |= 1 << lane;
        }
        gap_open[lane] = T::wrap(go.clamp(0, max));
        gap_extend[lane] = T::wrap(ge.clamp(0, max));
        if targets[lane].matrix.is_none() {
            standard_lanes[lane] = T::wrap(-1);
        }
    }
    let go = Vector::load(level, &gap_open);
    let ge = Vector::load(level, &gap_extend);
    let standard_mask = Vector::load(level, &standard_lanes);
    let one = Vector::splat(level, T::wrap(1));
    let tables = STANDARD_ONLY.then(|| StandardTables::<L, T>::new(level, matrix));

    let mut sorted_offsets = g.band_offset;
    sorted_offsets[..targets.len()].sort_unstable();
    let mut part_bounds = [0usize; 34];
    let mut part_masks = [zero; 33];
    let mut part_count = 0;
    let mut part_begin = 0;
    let lane_mask = |part_begin: usize| {
        let mut lanes = [T::MIN; 32];
        for lane in 0..targets.len() {
            if part_begin >= g.band_offset[lane] {
                lanes[lane] = T::ZERO;
            }
        }
        Vector::load(level, &lanes)
    };
    for &offset in &sorted_offsets[..targets.len()] {
        let offset = offset.min(g.band);
        if offset <= part_begin || offset == g.band {
            continue;
        }
        part_bounds[part_count] = part_begin;
        part_masks[part_count] = lane_mask(part_begin);
        part_count += 1;
        part_begin = offset;
    }
    part_bounds[part_count] = part_begin;
    part_masks[part_count] = lane_mask(part_begin);
    part_count += 1;
    part_bounds[part_count] = g.band;
    // Semi-global: lanes inside their own band in each part (all ones),
    // see `keep` below.
    let mut part_in_band = [zero; 33];
    if SEMI_GLOBAL {
        for part in 0..part_count {
            let mut lanes = [T::ZERO; 32];
            for lane in 0..targets.len() {
                if part_bounds[part] >= g.band_offset[lane] {
                    lanes[lane] = T::wrap(-1);
                }
            }
            part_in_band[part] = Vector::load(level, &lanes);
        }
    }

    let score_row = &mut score_row[..g.band];
    let hgap_row = &mut hgap_row[..g.band + 1];
    let mut best = [delta; 32];
    let mut best_col = [0usize; 32];
    let mut best_row = [0i32; 32];
    for column in 0..g.columns {
        // Local mode mirrors upstream `TargetIterator` (banded_swipe.h): a
        // lane whose subject has not started yet (pos < 0) stays active with
        // the SUPER_HARD_MASK letter, i.e. only its substitution row differs
        // and nothing is added to the gap terms; a lane whose subject has
        // ended leaves `active` and no longer updates its best score.  The
        // only mask added to the cells is the STRICT_BAND part mask
        // (R8-RR-1); the zero floor makes this identical to a lone target.
        //
        // Semi-global mode has no floor, so upstream's pre-start columns and
        // the masked rows below a lane's band leak into its cells and its
        // score depends on the other targets of the batch (UPSTREAM_BUGS.md DIAMOND-B108).
        // Here every cell of a lane outside its subject or its own band is
        // held at zero (score, horizontal and vertical gap), which is exactly
        // the boundary a target alone in the batch sees (round 9 decision).
        let mut subject = [SUPER_HARD_MASK as i8; 32];
        let mut live = [false; 32];
        let mut started = [T::ZERO; 32];
        for lane in 0..targets.len() {
            let pos = g.subject_start[lane] + column as i32;
            if pos < targets[lane].subject.len() as i32 {
                if pos >= 0 {
                    subject[lane] = (targets[lane].subject[pos as usize] & LETTER_MASK) as i8;
                    started[lane] = T::wrap(-1);
                }
                live[lane] = !SEMI_GLOBAL || pos >= 0;
            }
        }
        let moving_i0 = g.i0 + column as i32;
        let query_begin = moving_i0.max(0);
        let query_end = (g.i1 + column as i32).min(query.len() as i32 - 1) + 1;
        if query_begin >= query_end {
            continue;
        }
        let profile = match &tables {
            Some(tables) => tables.profile::<R>(level, &subject),
            None => gathered_profile::<L, T, R>(
                level,
                matrix,
                targets.len(),
                |lane| targets[lane].matrix,
                &subject,
                &live,
            ),
        };
        let active_begin = (query_begin - moving_i0) as usize;
        let active_end = (query_end - moving_i0) as usize;
        let mut vertical = zero;
        let mut col_best = zero;
        // C++ integer-promotes `zero_score() + Score(i)` and narrows into
        // the lane (wraps); VectorRowCounter::inc then saturates.
        let initial_row = T::wrap(delta.widen() + active_begin as i32);
        let mut row_counter = Vector::splat(level, initial_row);
        let mut row_max = zero;
        let started = Vector::load(level, &started);
        for part in 0..part_count {
            let row_begin = part_bounds[part].max(active_begin);
            let row_end = part_bounds[part + 1].min(active_end);
            if row_begin >= row_end {
                continue;
            }
            let cell_add = part_masks[part];
            // Semi-global: all ones for lanes whose subject is running and
            // whose own band covers this part; zero (delta) elsewhere.
            let keep = part_in_band[part].and(started);
            vertical = vertical.adds(cell_add);
            if SEMI_GLOBAL {
                vertical = vertical.and(keep);
            }
            let q = &query[(moving_i0 + row_begin as i32) as usize
                ..(moving_i0 + row_end as i32) as usize];
            let c: &[i8] = if HAS_CBS {
                &cbs[(moving_i0 + row_begin as i32) as usize
                    ..(moving_i0 + row_end as i32) as usize]
            } else {
                &[]
            };
            let scores = &mut score_row[row_begin..row_end];
            let hgaps = &mut hgap_row[row_begin..row_end + 1];
            for k in 0..q.len() {
                let mut substitution = profile[(q[k] & LETTER_MASK) as usize].adds(cell_add);
                if HAS_CBS {
                    let bias = Vector::splat(level, T::from_i8(c[k])).and(standard_mask);
                    substitution = substitution.adds(bias);
                }
                let diagonal = Vector::load_row(level, &scores[k]).adds(substitution);
                let horizontal = Vector::load_row(level, &hgaps[k + 1]).adds(cell_add);
                let mut score = diagonal.max(horizontal).max(vertical);
                if SEMI_GLOBAL {
                    score = score.and(keep);
                }
                col_best = col_best.max(score);
                if TRACK {
                    row_max = Vector::select_eq(row_max, row_counter, col_best, score);
                    row_counter = row_counter.adds(one);
                }
                let opened = score.subs(go);
                let mut next_horizontal = horizontal.subs(ge).max(opened);
                vertical = vertical.subs(ge).max(opened);
                if SEMI_GLOBAL {
                    next_horizontal = next_horizontal.and(keep);
                    vertical = vertical.and(keep);
                }
                score.store_row(&mut scores[k]);
                next_horizontal.store_row(&mut hgaps[k]);
            }
        }
        let mut scores = [delta; 32];
        let mut rows = [delta; 32];
        col_best.store(&mut scores);
        if TRACK {
            row_max.store(&mut rows);
        }
        for lane in 0..targets.len() {
            if live[lane] && scores[lane] > best[lane] {
                best[lane] = scores[lane];
                best_col[lane] = column;
                best_row[lane] = rows[lane].widen() - delta.widen();
            }
        }
    }
    let mut out = EndpointBatch::empty(targets.len());
    for lane in 0..targets.len() {
        out.endpoints[lane] = Endpoint {
            score: best[lane].widen() - delta.widen(),
            query_end: g.i0 + best_col[lane] as i32 + best_row[lane] + 1,
            subject_end: g.subject_start[lane] + best_col[lane] as i32 + 1,
        };
        if best[lane] == T::MAX {
            overflow |= 1 << lane;
        }
    }
    out.overflow_mask = overflow;
    out
}

/// Upstream `full_swipe.h` with `AsyncTargetBuffer` lane refill: a lane is
/// reloaded with the next target as soon as its subject ends or its score
/// saturates, and its DP column state is reset (`dp.set_zero(c)`).  Every
/// target's recurrence is independent of the lane it ran in, so results are
/// identical to the batched kernel; they are returned in target order and
/// `full_matrix_output_order` replays the upstream completion order.
#[inline(always)]
fn full_many_impl<
    't,
    L: SimdLevel,
    T: Lane,
    const R: usize,
    const SEMI_GLOBAL: bool,
    const HAS_CBS: bool,
    const STANDARD_ONLY: bool,
    const TRACK: bool,
>(
    level: L,
    query: &[Letter],
    target: &dyn Fn(usize) -> StreamTarget<'t>,
    matrix: &ScoreMatrix,
    cbs: &[i8],
    scratch: &mut EndpointScratch,
    fetch: &mut dyn FnMut() -> usize,
    emit: &mut dyn FnMut(usize, (Endpoint, bool)),
) {
    let lanes = Vector::<L, T, R>::lanes();
    assert!(lanes <= 32);
    let delta = if SEMI_GLOBAL { T::ZERO } else { T::MIN };
    let zero = Vector::<L, T, R>::splat(level, delta);
    let rows_len = query.len() + 1;
    let (score_row, hgap_row) = T::rows(scratch);
    score_row.clear();
    hgap_row.clear();
    score_row.resize(rows_len, T::row(delta));
    hgap_row.resize(rows_len, T::row(delta));
    let score_row = &mut score_row[..rows_len];
    let hgap_row = &mut hgap_row[..rows_len];
    let go = Vector::splat(level, T::wrap(matrix.gap_open() + matrix.gap_extend()));
    let ge = Vector::splat(level, T::wrap(matrix.gap_extend()));
    let one = Vector::splat(level, T::wrap(1));
    let tables = STANDARD_ONLY.then(|| StandardTables::<L, T>::new(level, matrix));
    // One bias per query row; the exact length lets the row loop index it
    // without a bounds check.
    let cbs = if HAS_CBS { &cbs[..query.len()] } else { cbs };

    let mut lane_target = [IDLE; 32];
    let mut lane_subject: [&'t [Letter]; 32] = [&[]; 32];
    let mut lane_matrix: [Option<&'t TargetMatrix>; 32] = [None; 32];
    let mut pos = [0usize; 32];
    let mut best = [delta; 32];
    let mut best_query_end = [0i32; 32];
    let mut best_subject_end = [0i32; 32];
    let mut active = 0usize;
    // Returns the next target with a non-empty subject; empty ones finish
    // immediately with score zero.
    let take = |fetch: &mut dyn FnMut() -> usize,
                emit: &mut dyn FnMut(usize, (Endpoint, bool))|
     -> (usize, StreamTarget<'t>) {
        loop {
            let index = fetch();
            if index == IDLE {
                return (IDLE, (&[], None));
            }
            let claimed = target(index);
            if claimed.0.is_empty() {
                emit(
                    index,
                    (
                        Endpoint {
                            score: 0,
                            query_end: if TRACK { 0 } else { 1 },
                            subject_end: 0,
                        },
                        false,
                    ),
                );
                continue;
            }
            return (index, claimed);
        }
    };
    for lane in 0..lanes {
        let (index, (subject, target_matrix)) = take(fetch, emit);
        lane_target[lane] = index;
        lane_subject[lane] = subject;
        lane_matrix[lane] = target_matrix;
        if index != IDLE {
            active += 1;
        }
    }
    while active > 0 {
        let mut subject = [0i8; 32];
        let mut live = [false; 32];
        for lane in 0..lanes {
            let index = lane_target[lane];
            if index != IDLE {
                subject[lane] = (lane_subject[lane][pos[lane]] & LETTER_MASK) as i8;
                live[lane] = true;
            }
        }
        let profile = match &tables {
            Some(tables) => tables.profile::<R>(level, &subject),
            None => gathered_profile::<L, T, R>(
                level,
                matrix,
                lanes,
                |lane| lane_matrix[lane],
                &subject,
                &live,
            ),
        };
        let mut diagonal = Vector::load_row(level, &score_row[0]);
        zero.store_row(&mut score_row[0]);
        zero.store_row(&mut hgap_row[0]);
        let mut vertical = zero;
        let mut col_best = zero;
        let mut row_counter = Vector::splat(level, delta);
        let mut row_max = zero;
        for (qpos, &ql) in query.iter().enumerate() {
            let next_diagonal = Vector::load_row(level, &score_row[qpos + 1]);
            let mut substitution = profile[(ql & LETTER_MASK) as usize];
            if HAS_CBS {
                substitution = substitution.adds(Vector::splat(level, T::from_i8(cbs[qpos])));
            }
            let diagonal_score = diagonal.adds(substitution);
            let horizontal = Vector::load_row(level, &hgap_row[qpos + 1]);
            let score = diagonal_score.max(horizontal).max(vertical);
            col_best = col_best.max(score);
            if TRACK {
                row_max = Vector::select_eq(row_max, row_counter, col_best, score);
                row_counter = row_counter.adds(one);
            }
            let opened = score.subs(go);
            horizontal.subs(ge).max(opened).store_row(&mut hgap_row[qpos + 1]);
            vertical = vertical.subs(ge).max(opened);
            score.store_row(&mut score_row[qpos + 1]);
            diagonal = next_diagonal;
        }
        let mut scores = [delta; 32];
        let mut rows = [delta; 32];
        col_best.store(&mut scores);
        if TRACK {
            row_max.store(&mut rows);
        }
        for lane in 0..lanes {
            let index = lane_target[lane];
            if index == IDLE {
                continue;
            }
            if scores[lane] > best[lane] {
                best[lane] = scores[lane];
                best_query_end[lane] = rows[lane].widen() - delta.widen() + 1;
                best_subject_end[lane] = pos[lane] as i32 + 1;
            }
            pos[lane] += 1;
            let saturated = best[lane] == T::MAX;
            if !saturated && pos[lane] < lane_subject[lane].len() {
                continue;
            }
            emit(
                index,
                (
                    Endpoint {
                        score: best[lane].widen() - delta.widen(),
                        query_end: if TRACK { best_query_end[lane] } else { 1 },
                        subject_end: best_subject_end[lane],
                    },
                    saturated,
                ),
            );
            let (refill, (refill_subject, refill_matrix)) = take(fetch, emit);
            lane_target[lane] = refill;
            lane_subject[lane] = refill_subject;
            lane_matrix[lane] = refill_matrix;
            if refill == IDLE {
                active -= 1;
                continue;
            }
            pos[lane] = 0;
            best[lane] = delta;
            best_query_end[lane] = 0;
            best_subject_end[lane] = 0;
            for row in score_row.iter_mut() {
                T::row_lanes_mut(row)[lane] = delta;
            }
            for row in hgap_row.iter_mut() {
                T::row_lanes_mut(row)[lane] = delta;
            }
        }
    }
}

/// Registers of a full batch at level `L`: a pair with 128-bit registers,
/// one with 256-bit registers.
#[inline(always)]
fn batch_registers<L: SimdLevel, T: Lane>() -> usize {
    let registers = T::BATCH / T::reg_lanes::<L>();
    assert!(registers == 1 || registers == 2);
    registers
}

/// Runs `$k::<T, R, SEMI_GLOBAL, HAS_CBS, STANDARD_ONLY, ...>($args)` for the
/// runtime flags (and `$track` when given). Every flag combination is its own
/// [`SimdKernel`] and so its own function: unoptimized builds give each inlined
/// copy of a kernel separate stack slots, and all combinations in one function
/// needed a frame of 1 MiB.
macro_rules! with_flags {
    ($level:ident, $k:ident::<$t:ty, $r:ident>, $semi:expr, $cbs:expr, $std:expr, $args:expr) => {
        match ($semi, $cbs, $std) {
            (true, true, true) => $level.vectorize($k::<$t, $r, true, true, true>($args)),
            (true, true, false) => $level.vectorize($k::<$t, $r, true, true, false>($args)),
            (true, false, true) => $level.vectorize($k::<$t, $r, true, false, true>($args)),
            (true, false, false) => $level.vectorize($k::<$t, $r, true, false, false>($args)),
            (false, true, true) => $level.vectorize($k::<$t, $r, false, true, true>($args)),
            (false, true, false) => $level.vectorize($k::<$t, $r, false, true, false>($args)),
            (false, false, true) => $level.vectorize($k::<$t, $r, false, false, true>($args)),
            (false, false, false) => $level.vectorize($k::<$t, $r, false, false, false>($args)),
        }
    };
    ($level:ident, $k:ident::<$t:ty, $r:ident>, $semi:expr, $cbs:expr, $std:expr, $track:expr, $args:expr) => {
        match ($semi, $cbs, $std, $track) {
            (true, true, true, true) => {
                $level.vectorize($k::<$t, $r, true, true, true, true>($args))
            }
            (true, true, false, true) => {
                $level.vectorize($k::<$t, $r, true, true, false, true>($args))
            }
            (true, false, true, true) => {
                $level.vectorize($k::<$t, $r, true, false, true, true>($args))
            }
            (true, false, false, true) => {
                $level.vectorize($k::<$t, $r, true, false, false, true>($args))
            }
            (false, true, true, true) => {
                $level.vectorize($k::<$t, $r, false, true, true, true>($args))
            }
            (false, true, false, true) => {
                $level.vectorize($k::<$t, $r, false, true, false, true>($args))
            }
            (false, false, true, true) => {
                $level.vectorize($k::<$t, $r, false, false, true, true>($args))
            }
            (false, false, false, true) => {
                $level.vectorize($k::<$t, $r, false, false, false, true>($args))
            }
            (true, true, true, false) => {
                $level.vectorize($k::<$t, $r, true, true, true, false>($args))
            }
            (true, true, false, false) => {
                $level.vectorize($k::<$t, $r, true, true, false, false>($args))
            }
            (true, false, true, false) => {
                $level.vectorize($k::<$t, $r, true, false, true, false>($args))
            }
            (true, false, false, false) => {
                $level.vectorize($k::<$t, $r, true, false, false, false>($args))
            }
            (false, true, true, false) => {
                $level.vectorize($k::<$t, $r, false, true, true, false>($args))
            }
            (false, true, false, false) => {
                $level.vectorize($k::<$t, $r, false, true, false, false>($args))
            }
            (false, false, true, false) => {
                $level.vectorize($k::<$t, $r, false, false, true, false>($args))
            }
            (false, false, false, false) => {
                $level.vectorize($k::<$t, $r, false, false, false, false>($args))
            }
        }
    };
}

/// One batch of at most [`Lane::BATCH`] targets through [`banded_impl`]
/// (`track`: row-tracking endpoints) or [`full_impl`] (`full`).
struct Batch<'a, 't, T> {
    query: &'a [Letter],
    targets: &'a [TraceTarget<'t>],
    matrix: &'a ScoreMatrix,
    cbs: &'a [i8],
    semi_global: bool,
    /// Banded: track the end row; full matrix: report the query end.
    track: bool,
    full: bool,
    /// Run a batch that fits one register on a register pair (tests).
    force_pair: bool,
    scratch: &'a mut EndpointScratch,
    lane: std::marker::PhantomData<T>,
}

/// [`full_impl`] on `R` registers with fixed flags.
struct FullBatch<
    'a,
    't,
    T,
    const R: usize,
    const SEMI_GLOBAL: bool,
    const HAS_CBS: bool,
    const STANDARD_ONLY: bool,
>(Batch<'a, 't, T>);

impl<
        T: Lane,
        const R: usize,
        const SEMI_GLOBAL: bool,
        const HAS_CBS: bool,
        const STANDARD_ONLY: bool,
    > SimdKernel for FullBatch<'_, '_, T, R, SEMI_GLOBAL, HAS_CBS, STANDARD_ONLY>
{
    type Output = EndpointBatch;

    #[inline(always)]
    fn run<L: SimdLevel>(self, level: L) -> EndpointBatch {
        let Batch {
            query,
            targets,
            matrix,
            cbs,
            track,
            scratch,
            ..
        } = self.0;
        full_impl::<L, T, R, SEMI_GLOBAL, HAS_CBS, STANDARD_ONLY>(
            level, query, targets, matrix, cbs, track, scratch,
        )
    }
}

/// [`banded_impl`] on `R` registers with fixed flags.
struct BandedBatch<
    'a,
    't,
    T,
    const R: usize,
    const SEMI_GLOBAL: bool,
    const HAS_CBS: bool,
    const STANDARD_ONLY: bool,
    const TRACK: bool,
>(Batch<'a, 't, T>);

impl<
        T: Lane,
        const R: usize,
        const SEMI_GLOBAL: bool,
        const HAS_CBS: bool,
        const STANDARD_ONLY: bool,
        const TRACK: bool,
    > SimdKernel for BandedBatch<'_, '_, T, R, SEMI_GLOBAL, HAS_CBS, STANDARD_ONLY, TRACK>
{
    type Output = EndpointBatch;

    #[inline(always)]
    fn run<L: SimdLevel>(self, level: L) -> EndpointBatch {
        let Batch {
            query,
            targets,
            matrix,
            cbs,
            scratch,
            ..
        } = self.0;
        banded_impl::<L, T, R, SEMI_GLOBAL, HAS_CBS, STANDARD_ONLY, TRACK>(
            level, query, targets, matrix, cbs, scratch,
        )
    }
}

impl<T: Lane> Batch<'_, '_, T> {
    #[inline(always)]
    fn run_registers<L: SimdLevel, const R: usize>(self, level: L) -> EndpointBatch {
        let standard = self.targets.iter().all(|target| target.matrix.is_none());
        let has_cbs = !self.cbs.is_empty();
        if self.full {
            with_flags!(
                level,
                FullBatch::<T, R>,
                self.semi_global,
                has_cbs,
                standard,
                self
            )
        } else {
            with_flags!(
                level,
                BandedBatch::<T, R>,
                self.semi_global,
                has_cbs,
                standard,
                self.track,
                self
            )
        }
    }
}

impl<T: Lane> SimdKernel for Batch<'_, '_, T> {
    type Output = EndpointBatch;

    #[inline(always)]
    fn run<L: SimdLevel>(self, level: L) -> EndpointBatch {
        assert!(self.targets.len() <= T::BATCH);
        // `batch_registers` is a constant of the level, so a 256-bit level
        // compiles only the one-register kernels.
        if batch_registers::<L, T>() == 2
            && (self.force_pair || self.targets.len() > T::reg_lanes::<L>())
        {
            self.run_registers::<L, 2>(level)
        } else {
            self.run_registers::<L, 1>(level)
        }
    }
}

/// [`full_many_impl`] over the targets `fetch` hands out, in full batches.
struct Many<'a, 't, T> {
    query: &'a [Letter],
    target: &'a dyn Fn(usize) -> StreamTarget<'t>,
    standard: bool,
    matrix: &'a ScoreMatrix,
    cbs: &'a [i8],
    semi_global: bool,
    track_query: bool,
    scratch: &'a mut EndpointScratch,
    fetch: &'a mut dyn FnMut() -> usize,
    emit: &'a mut dyn FnMut(usize, (Endpoint, bool)),
    lane: std::marker::PhantomData<T>,
}

/// [`full_many_impl`] on `R` registers with fixed flags.
struct ManyKernel<
    'a,
    't,
    T,
    const R: usize,
    const SEMI_GLOBAL: bool,
    const HAS_CBS: bool,
    const STANDARD_ONLY: bool,
    const TRACK: bool,
>(Many<'a, 't, T>);

impl<
        T: Lane,
        const R: usize,
        const SEMI_GLOBAL: bool,
        const HAS_CBS: bool,
        const STANDARD_ONLY: bool,
        const TRACK: bool,
    > SimdKernel for ManyKernel<'_, '_, T, R, SEMI_GLOBAL, HAS_CBS, STANDARD_ONLY, TRACK>
{
    type Output = ();

    #[inline(always)]
    fn run<L: SimdLevel>(self, level: L) {
        let Many {
            query,
            target,
            matrix,
            cbs,
            scratch,
            fetch,
            emit,
            ..
        } = self.0;
        full_many_impl::<L, T, R, SEMI_GLOBAL, HAS_CBS, STANDARD_ONLY, TRACK>(
            level, query, target, matrix, cbs, scratch, fetch, emit,
        )
    }
}

impl<T: Lane> Many<'_, '_, T> {
    #[inline(always)]
    fn run_registers<L: SimdLevel, const R: usize>(self, level: L) {
        let has_cbs = !self.cbs.is_empty();
        with_flags!(
            level,
            ManyKernel::<T, R>,
            self.semi_global,
            has_cbs,
            self.standard,
            self.track_query,
            self
        )
    }
}

impl<T: Lane> SimdKernel for Many<'_, '_, T> {
    type Output = ();

    #[inline(always)]
    fn run<L: SimdLevel>(self, level: L) {
        if batch_registers::<L, T>() == 2 {
            self.run_registers::<L, 2>(level)
        } else {
            self.run_registers::<L, 1>(level)
        }
    }
}

/// Where a kernel runs: the dispatched level, or (tests) a chosen one.
pub(super) trait Runner: Copy {
    fn run<K: SimdKernel>(self, kernel: K) -> K::Output;
}

/// The level [`level::dispatch`] picks.
#[derive(Clone, Copy)]
pub(super) struct Dispatched;

impl Runner for Dispatched {
    #[inline]
    fn run<K: SimdKernel>(self, kernel: K) -> K::Output {
        level::dispatch(kernel)
    }
}

/// A batch of at most [`Lane::BATCH`] targets (`wide`: the word tier).
/// Banded (`full` false): `track` follows the end row, else score only (any
/// band width). Full matrix: `track` reports the query end.
pub(super) fn batch_at(
    runner: impl Runner,
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    wide: bool,
    track: bool,
    full: bool,
    force_pair: bool,
    scratch: &mut EndpointScratch,
) -> EndpointBatch {
    macro_rules! go {
        ($t:ty) => {
            runner.run(Batch::<$t> {
                query,
                targets,
                matrix,
                cbs,
                semi_global,
                track,
                full,
                force_pair,
                scratch,
                lane: std::marker::PhantomData,
            })
        };
    }
    if wide {
        go!(i16)
    } else {
        go!(i8)
    }
}

/// Banded batch at the dispatched level (see [`batch_at`]).
pub(super) fn banded(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    wide: bool,
    track: bool,
    scratch: &mut EndpointScratch,
) -> EndpointBatch {
    batch_at(Dispatched, query, targets, matrix, cbs, semi_global, wide, track, false, false, scratch)
}

/// Full-matrix batch at the dispatched level (see [`batch_at`]).
pub(super) fn full(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    track_query: bool,
    wide: bool,
    scratch: &mut EndpointScratch,
) -> EndpointBatch {
    batch_at(Dispatched, query, targets, matrix, cbs, semi_global, wide, track_query, true, false, scratch)
}

/// The refilling kernel over the targets `fetch` hands out.
fn many_at<'t>(
    runner: impl Runner,
    query: &[Letter],
    target: &dyn Fn(usize) -> StreamTarget<'t>,
    standard: bool,
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    track_query: bool,
    wide: bool,
    scratch: &mut EndpointScratch,
    fetch: &mut dyn FnMut() -> usize,
    emit: &mut dyn FnMut(usize, (Endpoint, bool)),
) {
    macro_rules! go {
        ($t:ty) => {
            runner.run(Many::<$t> {
                query,
                target,
                standard,
                matrix,
                cbs,
                semi_global,
                track_query,
                scratch,
                fetch,
                emit,
                lane: std::marker::PhantomData,
            })
        };
    }
    if wide {
        go!(i16)
    } else {
        go!(i8)
    }
}

/// Refilling full-matrix kernel over any number of targets (see
/// [`full_many_impl`]); `wide` selects the 16-bit tier.
pub(super) fn full_many(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    track_query: bool,
    wide: bool,
    scratch: &mut EndpointScratch,
    out: &mut Vec<(Endpoint, bool)>,
) {
    full_many_at(Dispatched, query, targets, matrix, cbs, semi_global, track_query, wide, scratch, out)
}

/// [`full_many`] at `runner`'s level.
pub(super) fn full_many_at(
    runner: impl Runner,
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    track_query: bool,
    wide: bool,
    scratch: &mut EndpointScratch,
    out: &mut Vec<(Endpoint, bool)>,
) {
    out.clear();
    out.resize(targets.len(), (Endpoint::default(), false));
    let mut next = 0usize;
    let len = targets.len();
    let mut fetch = || {
        if next < len {
            next += 1;
            next - 1
        } else {
            IDLE
        }
    };
    let standard = targets.iter().all(|target| target.matrix.is_none());
    let target = |index: usize| (targets[index].subject, targets[index].matrix);
    let out = out.as_mut_slice();
    many_at(
        runner,
        query,
        &target,
        standard,
        matrix,
        cbs,
        semi_global,
        track_query,
        wide,
        scratch,
        &mut fetch,
        &mut |index, result| out[index] = result,
    )
}

/// Score-only [`full_many`] as one stream of a set of workers sharing
/// `next`: the lanes are refilled with the targets `0..len` this call claims
/// from the counter, so that a worker's lanes only idle once the counter is
/// exhausted (upstream PARALLEL `swipe` workers). `target(index)` gives a
/// claimed target's subject and matrix (`standard`: no target has one), and
/// each claimed target's result is passed to `emit` exactly once, so the
/// stream itself keeps O(lanes) state (round 18, R18-RV-1).
pub(super) fn full_many_stream<'t>(
    query: &[Letter],
    len: usize,
    target: &dyn Fn(usize) -> StreamTarget<'t>,
    standard: bool,
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    wide: bool,
    next: &std::sync::atomic::AtomicUsize,
    scratch: &mut EndpointScratch,
    emit: &mut dyn FnMut(usize, (Endpoint, bool)),
) {
    full_many_stream_at(
        Dispatched, query, len, target, standard, matrix, cbs, semi_global, wide, next, scratch, emit,
    )
}

fn full_many_stream_at<'t>(
    runner: impl Runner,
    query: &[Letter],
    len: usize,
    target: &dyn Fn(usize) -> StreamTarget<'t>,
    standard: bool,
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    wide: bool,
    next: &std::sync::atomic::AtomicUsize,
    scratch: &mut EndpointScratch,
    emit: &mut dyn FnMut(usize, (Endpoint, bool)),
) {
    let mut fetch = || {
        let index = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        if index < len {
            index
        } else {
            IDLE
        }
    };
    many_at(
        runner, query, target, standard, matrix, cbs, semi_global, false, wide, scratch, &mut fetch,
        emit,
    )
}

#[cfg(test)]
pub(super) use crate::util::simd::level::testing::{test_levels, TestLevel};

#[cfg(test)]
impl Runner for TestLevel {
    fn run<K: SimdKernel>(self, kernel: K) -> K::Output {
        TestLevel::run(self, kernel)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::AtomicUsize;

    fn rng(seed: u64) -> impl FnMut() -> u32 {
        let mut state = seed;
        move || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) as u32
        }
    }

    /// A custom matrix with scores at the ends of the accepted range (+127 on
    /// the diagonal, -127 elsewhere), so the word tier's biased unsigned
    /// table uses the largest bias.
    fn extreme_matrix(gap_open: i32, gap_extend: i32) -> ScoreMatrix {
        let letters = b"ARNDCQEGHILKMFPSTWYVBZX*";
        let mut text = String::from("  ");
        for &c in letters {
            text.push_str(&format!(" {}", c as char));
        }
        text.push('\n');
        for (i, &a) in letters.iter().enumerate() {
            text.push(a as char);
            for j in 0..letters.len() {
                let score = if i == j { 127 } else { -127 };
                text.push_str(&format!(" {score}"));
            }
            text.push('\n');
        }
        ScoreMatrix::from_custom_str(&text, gap_open, gap_extend, 1, 10_000).unwrap()
    }

    fn key(batch: &EndpointBatch, track: bool) -> (Vec<(i32, i32, i32)>, u32) {
        (
            batch.endpoints[..batch.len]
                .iter()
                .map(|e| (e.score, if track { e.query_end } else { 0 }, e.subject_end))
                .collect(),
            batch.overflow_mask,
        )
    }

    /// Every kernel (banded with and without row tracking, full-matrix
    /// batches, the refilling kernel) gives the same endpoints and overflow
    /// lanes at every level as at `Portable<16>`: register pairs and single
    /// registers, local and semi-global, query bias, adjusted matrices,
    /// saturating targets and matrices at the ends of the byte range.
    #[test]
    fn every_level_matches_portable() {
        let matrices = [
            ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap(),
            ScoreMatrix::new("BLOSUM62", 11, 1, 0, 10, 10_000).unwrap(),
            ScoreMatrix::new("PAM30", 9, 1, 0, 1, 10_000).unwrap(),
            extreme_matrix(200, 20),
        ];
        let adjusted = TargetMatrix::new(
            (0..32 * 32).map(|k| ((k * 7 + 3) % 23) as i8 - 11).collect(),
            -11,
            11,
        );
        // Byte-range extremes in adjusted lanes (no penalty limit there).
        let extreme = TargetMatrix::new(
            (0..32 * 32).map(|k| if k / 32 == k % 32 { 127 } else { -127 }).collect(),
            -127,
            127,
        );
        let mut next = rng(0x5ead_1e7e);
        let levels = test_levels();
        let mut a = EndpointScratch::default();
        let mut b = EndpointScratch::default();
        let (mut saturated, mut compared) = (0usize, 0usize);
        for case in 0..160 {
            let matrix = &matrices[case % matrices.len()];
            let qlen = 1 + next() as usize % 260;
            let query: Vec<Letter> = (0..qlen).map(|_| (next() % 25) as Letter).collect();
            let cbs: Vec<i8> = match case % 3 {
                0 => Vec::new(),
                1 => (0..qlen).map(|_| (next() % 9) as i8 - 4).collect(),
                _ => (0..qlen).map(|_| (next() % 61) as i8 - 30).collect(),
            };
            let count = 1 + next() as usize % 32;
            let subjects: Vec<Vec<Letter>> = (0..count)
                .map(|i| match i % 6 {
                    0 => query.repeat(1 + next() as usize % 3),
                    1 => (0..1 + next() as usize % 4).map(|_| (next() % 25) as Letter).collect(),
                    _ => (0..1 + next() as usize % 400).map(|_| (next() % 25) as Letter).collect(),
                })
                .collect();
            let banded: Vec<TraceTarget<'_>> = subjects
                .iter()
                .enumerate()
                .map(|(i, s)| {
                    let d_begin = -(next() as i32 % (s.len() as i32 + 8)) + 4;
                    let width = 1 + next() as i32 % 100;
                    TraceTarget {
                        subject: s,
                        d_begin,
                        d_end: d_begin + width,
                        matrix: match (case % 4, i % 3) {
                            (1, 0) => Some(&adjusted),
                            (1, 1) | (2, 0) => Some(&extreme),
                            _ => None,
                        },
                        matrix_scale: 1,
                    }
                })
                .collect();
            let full: Vec<TraceTarget<'_>> = subjects
                .iter()
                .enumerate()
                .map(|(i, s)| TraceTarget {
                    subject: s,
                    d_begin: -(s.len() as i32 - 1),
                    d_end: qlen as i32,
                    matrix: (case % 4 == 3 && i % 3 == 0).then_some(&adjusted),
                    matrix_scale: 1,
                })
                .collect();
            for semi in [false, true] {
                for wide in [false, true] {
                    let lanes = if wide { 16 } else { 32 };
                    let band = &banded[..count.min(lanes)];
                    let all = &full[..count.min(lanes)];
                    for (is_full, targets) in [(false, band), (true, all)] {
                        for track in [false, true] {
                            let want = batch_at(
                                TestLevel::Portable16, &query, targets, matrix, &cbs, semi, wide,
                                track, is_full, false, &mut a,
                            );
                            saturated += want.overflow_mask.count_ones() as usize;
                            for &level in &levels {
                                for force_pair in [false, true] {
                                    let got = batch_at(
                                        level, &query, targets, matrix, &cbs, semi, wide, track,
                                        is_full, force_pair, &mut b,
                                    );
                                    compared += 1;
                                    assert_eq!(
                                        key(&got, track || is_full),
                                        key(&want, track || is_full),
                                        "{level:?} pair {force_pair} case {case} semi {semi} \
                                         wide {wide} full {is_full} track {track}"
                                    );
                                }
                            }
                        }
                    }
                    for track in [false, true] {
                        let mut want = Vec::new();
                        let mut got = Vec::new();
                        full_many_at(
                            TestLevel::Portable16, &query, &full, matrix, &cbs, semi, track, wide,
                            &mut a, &mut want,
                        );
                        for &level in &levels {
                            full_many_at(
                                level, &query, &full, matrix, &cbs, semi, track, wide, &mut b,
                                &mut got,
                            );
                            assert_eq!(got, want, "{level:?} many case {case} semi {semi} wide {wide}");
                        }
                    }
                }
            }
        }
        assert!(saturated > 100 && compared > 1000, "{saturated} {compared}");
    }

    /// Round 17 (BP-3): streams sharing one target counter give every target
    /// exactly the result (endpoint and saturation) of the single refilling
    /// call, whatever lanes and streams the targets land in, at every level.
    #[test]
    fn shared_counter_streams_match_single_refilling_call() {
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 0).unwrap();
        let mut next = rng(0x0517_ea11);
        for case in 0..40 {
            let qlen = 1 + next() as usize % 400;
            let query: Vec<Letter> = (0..qlen).map(|_| (next() % 25) as Letter).collect();
            let cbs: Vec<i8> = if case % 3 == 0 {
                Vec::new()
            } else {
                (0..qlen).map(|_| (next() % 9) as i8 - 4).collect()
            };
            let count = 1 + next() as usize % 300;
            let subjects: Vec<Vec<Letter>> = (0..count)
                .map(|i| match i % 11 {
                    // Empty, long and saturating (query copies) subjects.
                    0 => Vec::new(),
                    1 => (0..2000 + next() as usize % 3000).map(|_| (next() % 20) as Letter).collect(),
                    2 | 3 => query.repeat(1 + next() as usize % 3),
                    _ => (0..1 + next() as usize % 500).map(|_| (next() % 25) as Letter).collect(),
                })
                .collect();
            let targets: Vec<TraceTarget<'_>> = subjects
                .iter()
                .map(|s| TraceTarget {
                    subject: s,
                    d_begin: -(s.len() as i32 - 1),
                    d_end: qlen as i32,
                    matrix: None,
                    matrix_scale: 1,
                })
                .collect();
            let levels = test_levels();
            let level = levels[case % levels.len()];
            for semi_global in [false, true] {
                for wide in [false, true] {
                    let mut scratch = EndpointScratch::default();
                    let mut single = Vec::new();
                    full_many(
                        &query, &targets, &matrix, &cbs, semi_global, false, wide, &mut scratch,
                        &mut single,
                    );
                    let counter = AtomicUsize::new(0);
                    let streams = 1 + case % 4;
                    let target = |index: usize| (targets[index].subject, targets[index].matrix);
                    let parts: Vec<Vec<(usize, (Endpoint, bool))>> = std::thread::scope(|s| {
                        let handles: Vec<_> = (0..streams)
                            .map(|_| {
                                s.spawn(|| {
                                    let mut scratch = EndpointScratch::default();
                                    let mut done = Vec::new();
                                    full_many_stream_at(
                                        level,
                                        &query,
                                        targets.len(),
                                        &target,
                                        true,
                                        &matrix,
                                        &cbs,
                                        semi_global,
                                        wide,
                                        &counter,
                                        &mut scratch,
                                        &mut |index, result| done.push((index, result)),
                                    );
                                    done
                                })
                            })
                            .collect();
                        handles.into_iter().map(|h| h.join().unwrap()).collect()
                    });
                    let mut seen = vec![false; count];
                    for done in &parts {
                        for &(index, a) in done {
                            assert!(!seen[index], "case {case}: target {index} emitted twice");
                            seen[index] = true;
                            let b = single[index];
                            assert_eq!(
                                (a.0.score, a.0.subject_end, a.1),
                                (b.0.score, b.0.subject_end, b.1),
                                "{level:?} case {case} semi {semi_global} wide {wide} target {index}"
                            );
                        }
                    }
                    assert!(seen.iter().all(|&s| s), "case {case}: target not claimed");
                }
            }
        }
    }

    /// A full batch's register count does not depend on the level: two
    /// registers at 128 bits, one at 256 bits.
    #[test]
    fn batches_have_the_avx2_lane_counts_at_every_level() {
        assert_eq!(batch_registers::<level::Portable<16>, i8>(), 2);
        assert_eq!(batch_registers::<level::Portable<16>, i16>(), 2);
        assert_eq!(batch_registers::<level::Portable<32>, i8>(), 1);
        assert_eq!(batch_registers::<level::Portable<32>, i16>(), 1);
        assert_eq!(Vector::<level::Portable<16>, i8, 2>::lanes(), 32);
        assert_eq!(Vector::<level::Portable<16>, i16, 2>::lanes(), 16);
        assert_eq!(Vector::<level::Portable<32>, i8, 1>::lanes(), 32);
        assert_eq!(Vector::<level::Portable<32>, i16, 1>::lanes(), 16);
    }
}

#[cfg(test)]
mod bench {
    use super::*;

    /// `cargo test --release bench_banded -- --ignored --nocapture`: banded
    /// batches (score only and row-tracking) of homologous targets.
    #[test]
    #[ignore]
    fn bench_banded() {
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap();
        let mut state = 0x0bad_5eed_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 33) as u32
        };
        let query: Vec<Letter> = (0..400).map(|_| (next() % 20) as Letter).collect();
        let cbs: Vec<i8> = (0..400).map(|_| (next() % 5) as i8 - 2).collect();
        let subjects: Vec<Vec<Letter>> = (0..64)
            .map(|_| {
                let start = next() as usize % 200;
                query[start..start + 150 + next() as usize % 50]
                    .iter()
                    .map(|&l| if next() % 4 == 0 { (next() % 20) as Letter } else { l })
                    .collect()
            })
            .collect();
        let targets: Vec<TraceTarget<'_>> = subjects
            .iter()
            .map(|s| {
                let d_begin = -(next() as i32 % 40) + 100;
                TraceTarget { subject: s, d_begin, d_end: d_begin + 48, matrix: None, matrix_scale: 1 }
            })
            .collect();
        let mut scratch = EndpointScratch::default();
        for (wide, track, count) in [(false, false, 32), (false, false, 12), (true, false, 16), (true, false, 6), (false, true, 32), (true, true, 16)] {
            let t = std::time::Instant::now();
            let mut sum = 0i64;
            for i in 0..3000 {
                let batch = &targets[i % 32..i % 32 + count];
                let out = banded(&query, batch, &matrix, &cbs, false, wide, track, &mut scratch);
                sum += out.endpoints[0].score as i64;
            }
            eprintln!("wide={wide} track={track} lanes={count} {:.3} s ({sum})", t.elapsed().as_secs_f64());
        }
    }

    #[test]
    #[ignore]
    fn bench_full_many() {
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap();
        let mut state = 0x1234_5678_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 33) as u32
        };
        let query: Vec<Letter> = (0..300).map(|_| (next() % 20) as Letter).collect();
        let cbs: Vec<i8> = (0..300).map(|_| (next() % 5) as i8 - 2).collect();
        let subjects: Vec<Vec<Letter>> = (0..4000)
            .map(|_| (0..50 + next() as usize % 550).map(|_| (next() % 20) as Letter).collect())
            .collect();
        let targets: Vec<TraceTarget<'_>> = subjects
            .iter()
            .map(|s| TraceTarget {
                subject: s,
                d_begin: -(s.len() as i32 - 1),
                d_end: query.len() as i32,
                matrix: None,
                matrix_scale: 1,
            })
            .collect();
        let cells: usize = subjects.iter().map(|s| s.len() * query.len()).sum();
        let mut scratch = EndpointScratch::default();
        let mut out = Vec::new();
        for (track, wide) in [(false, false), (true, false), (false, true), (false, false), (true, false), (false, true), (true, true)] {
            let t = std::time::Instant::now();
            full_many(&query, &targets, &matrix, &cbs, false, track, wide, &mut scratch, &mut out);
            let s = t.elapsed().as_secs_f64();
            eprintln!("track={track} wide={wide} {:.2} Gcells/s", cells as f64 / s / 1e9);
        }
    }
}
