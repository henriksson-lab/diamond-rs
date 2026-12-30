//! Narrow (byte and word) SWIPE traceback tiers, and the score-only tiers of
//! batches with composition-adjusted target matrices, written once over
//! [`SimdLevel`](crate::util::simd::level::SimdLevel).
//!
//! A batch has one lane per target: `I8_LANES` byte or `I16_LANES` word
//! lanes of the level that runs it (16/8 with NEON or SSE4.1, 32/16 with
//! AVX2), so the callers form the same batches as before the kernels were
//! merged (AUDIT_DECISIONS, SIMD migration round 6). The traceback tiers
//! follow one of two promotion rule sets ([`Rules`]): AVX2 hosts keep the
//! rules of the upstream AVX2 port they ran before, the other hosts those of
//! the 128-bit kernel (and of the scalar model `swipe::scalar_lane_plan`).

use super::simd_trace::TraceTarget;
use crate::basic::packed_transcript::EditOperation;
use crate::basic::value::{Letter, LETTER_MASK};
use crate::dp::smith_waterman::SwResult;
use crate::stats::score_matrix::ScoreMatrix;
use crate::util::simd::level::{self, SimdKernel, SimdLevel, MAX_I8_LANES};

pub struct NarrowTraceBatch {
    pub results: Vec<SwResult>,
    pub overflow_mask: u32,
    /// Local tiers under [`Rules::Lane128`]: per lane, the 1-based subject
    /// column in which a cell first reached the lane maximum (0: never). A
    /// lane saturates exactly there, so this is the column
    /// `full_matrix_output_order` needs. `None` under [`Rules::Avx2Port`],
    /// whose kernel did not report it.
    pub saturation_columns: Option<[u32; MAX_I8_LANES]>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NarrowScores {
    pub scores: Vec<i32>,
    pub overflow_mask: u32,
}

/// Promotion rules of the narrow traceback tiers. Wherever neither rule
/// promotes a lane, both give the same result (score, end cell, transcript).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Rules {
    /// The 128-bit (SSE4.1/NEON) kernel's rules, also modelled by the scalar
    /// paths: a byte lane whose substitution score plus query bias leaves the
    /// byte range is promoted; the end cell's row is tracked in word lanes;
    /// saturation columns are reported; one transcript entry per cell.
    Lane128,
    /// The rules of the structural port of upstream's AVX2 `banded_swipe.h`
    /// that AVX2 hosts ran: the bias add saturates silently; a batch whose
    /// row counter (query rows in a full matrix, band rows otherwise) does
    /// not fit the lane type (more than 255 / 65535 rows) is promoted as a
    /// whole; targets with an empty band are accepted (they score 0); runs
    /// of equal operations are merged in the transcript (upstream's
    /// `push_operation_run`; the printed transcript differs only for two
    /// adjacent insertion runs, which `traceback_hsp` keeps apart).
    Avx2Port,
}

impl Rules {
    /// The rules of the kernel this host ran before the merge.
    fn host() -> Rules {
        if crate::util::simd::avx2() {
            Rules::Avx2Port
        } else {
            Rules::Lane128
        }
    }
}

const ACTIVE: i8 = 1;
const GAP_V: i8 = 1 << 1;
const GAP_H: i8 = 1 << 2;
const OPEN_V: i8 = 1 << 3;
const OPEN_H: i8 = 1 << 4;

/// Targets per batch of score bin `score_bin` (0 without a SIMD level).
pub fn lane_width(score_bin: usize) -> usize {
    if !available() {
        return 0;
    }
    match score_bin {
        0 => level::best_i8_lanes(),
        1 => level::best_i16_lanes(),
        _ => 8,
    }
}

/// Whether the narrow kernels run on this host (a SIMD level).
pub fn available() -> bool {
    level::has_vector_level()
}

fn valid(query: &[Letter], targets: &[TraceTarget<'_>], cbs: &[i8], lanes: usize, rules: Rules) -> bool {
    !targets.is_empty()
        && targets.len() <= lanes
        && (cbs.is_empty() || cbs.len() >= query.len())
        && (rules == Rules::Avx2Port || targets.iter().all(|t| t.d_end > t.d_begin))
}

/// Byte-tier traceback of one batch (at most `lane_width(0)` targets).
pub fn trace_batch_i8(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
) -> Option<NarrowTraceBatch> {
    let rules = Rules::host();
    if !available() || !valid(query, targets, cbs, level::best_i8_lanes(), rules) {
        return None;
    }
    Some(level::dispatch(TraceKernel::<i8> {
        args: Args { query, targets, matrix, cbs, semi_global },
        rules,
        tier: std::marker::PhantomData,
    }))
}

/// Word-tier traceback of one batch (at most `lane_width(1)` targets).
pub fn trace_batch_i16(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
) -> Option<NarrowTraceBatch> {
    let rules = Rules::host();
    if !available() || !valid(query, targets, cbs, level::best_i16_lanes(), rules) {
        return None;
    }
    Some(level::dispatch(TraceKernel::<i16> {
        args: Args { query, targets, matrix, cbs, semi_global },
        rules,
        tier: std::marker::PhantomData,
    }))
}

/// Score-only byte tier of a batch that may mix adjusted and standard lanes.
pub fn score_batch_i8(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
) -> Option<NarrowScores> {
    if !available() || !valid(query, targets, cbs, level::best_i8_lanes(), Rules::Lane128) {
        return None;
    }
    Some(level::dispatch(ScoreKernel::<i8> {
        args: Args { query, targets, matrix, cbs, semi_global },
        tier: std::marker::PhantomData,
    }))
}

/// Score-only word tier of a batch that may mix adjusted and standard lanes.
pub fn score_batch_i16(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
) -> Option<NarrowScores> {
    if !available() || !valid(query, targets, cbs, level::best_i16_lanes(), Rules::Lane128) {
        return None;
    }
    Some(level::dispatch(ScoreKernel::<i16> {
        args: Args { query, targets, matrix, cbs, semi_global },
        tier: std::marker::PhantomData,
    }))
}

/// The inputs shared by the kernels.
#[derive(Clone, Copy)]
struct Args<'a, 't> {
    query: &'a [Letter],
    targets: &'a [TraceTarget<'t>],
    matrix: &'a ScoreMatrix,
    cbs: &'a [i8],
    semi_global: bool,
}

struct TraceKernel<'a, 't, T> {
    args: Args<'a, 't>,
    rules: Rules,
    tier: std::marker::PhantomData<T>,
}

impl<T: Tier> SimdKernel for TraceKernel<'_, '_, T> {
    type Output = NarrowTraceBatch;

    #[inline(always)]
    fn run<L: SimdLevel>(self, level: L) -> NarrowTraceBatch {
        if self.args.semi_global {
            trace_core::<L, T, true>(level, self.rules, self.args)
        } else {
            trace_core::<L, T, false>(level, self.rules, self.args)
        }
    }
}

struct ScoreKernel<'a, 't, T> {
    args: Args<'a, 't>,
    tier: std::marker::PhantomData<T>,
}

impl<T: Tier> SimdKernel for ScoreKernel<'_, '_, T> {
    type Output = NarrowScores;

    #[inline(always)]
    fn run<L: SimdLevel>(self, level: L) -> NarrowScores {
        if self.args.semi_global {
            score_core::<L, T, true>(level, self.args)
        } else {
            score_core::<L, T, false>(level, self.args)
        }
    }
}

/// The lane type of a tier (`i8` or `i16`) and its vector operations at a
/// level. Lane arrays (`[Self; MAX_I8_LANES]`) hold at least one register.
trait Tier: Copy + Default + PartialEq + PartialOrd + Into<i32> + 'static {
    const MIN: Self;
    const MAX: Self;
    /// Largest gap penalty (`gap_open + gap_extend`, `gap_extend`, scaled)
    /// a lane holds; larger ones promote the lane.
    const GAP_LIMIT: i32;
    /// Whether a substitution score plus a query bias can leave the lane
    /// range (byte lanes; an `i8` score plus an `i8` bias fits a word lane).
    const BIAS_OVERFLOWS: bool;
    type Reg<L: SimdLevel>: Copy;
    /// Per lane, the band row of the column maximum (word lanes).
    type Rows<L: SimdLevel>: Copy;
    fn lanes<L: SimdLevel>() -> usize;
    /// `value` in the lane range (the caller clamps).
    fn narrow(value: i32) -> Self;
    fn from_i8(value: i8) -> Self;
    fn splat<L: SimdLevel>(l: L, value: Self) -> Self::Reg<L>;
    fn load<L: SimdLevel>(l: L, src: &[Self]) -> Self::Reg<L>;
    fn store<L: SimdLevel>(l: L, dst: &mut [Self], value: Self::Reg<L>);
    fn adds<L: SimdLevel>(l: L, a: Self::Reg<L>, b: Self::Reg<L>) -> Self::Reg<L>;
    fn subs<L: SimdLevel>(l: L, a: Self::Reg<L>, b: Self::Reg<L>) -> Self::Reg<L>;
    fn add<L: SimdLevel>(l: L, a: Self::Reg<L>, b: Self::Reg<L>) -> Self::Reg<L>;
    fn max<L: SimdLevel>(l: L, a: Self::Reg<L>, b: Self::Reg<L>) -> Self::Reg<L>;
    fn and<L: SimdLevel>(l: L, a: Self::Reg<L>, b: Self::Reg<L>) -> Self::Reg<L>;
    fn or<L: SimdLevel>(l: L, a: Self::Reg<L>, b: Self::Reg<L>) -> Self::Reg<L>;
    /// `!a & b`.
    fn andnot<L: SimdLevel>(l: L, a: Self::Reg<L>, b: Self::Reg<L>) -> Self::Reg<L>;
    fn select<L: SimdLevel>(l: L, mask: Self::Reg<L>, a: Self::Reg<L>, b: Self::Reg<L>) -> Self::Reg<L>;
    fn veq<L: SimdLevel>(l: L, a: Self::Reg<L>, b: Self::Reg<L>) -> Self::Reg<L>;
    fn vgt<L: SimdLevel>(l: L, a: Self::Reg<L>, b: Self::Reg<L>) -> Self::Reg<L>;
    fn set_bits<L: SimdLevel>(l: L, acc: Self::Reg<L>, cmp: Self::Reg<L>, bits: Self::Reg<L>) -> Self::Reg<L>;
    fn any<L: SimdLevel>(l: L, mask: Self::Reg<L>) -> bool;
    /// Store the lanes' trace flags (values below 32) as bytes.
    fn store_flags<L: SimdLevel>(l: L, dst: &mut [i8], flags: Self::Reg<L>);
    /// The lane values of `bytes`, the byte profile of a column.
    fn from_bytes<L: SimdLevel>(l: L, bytes: L::I8) -> Self::Reg<L>;
    fn rows_zero<L: SimdLevel>(l: L) -> Self::Rows<L>;
    /// `rows` with `row` in the lanes of `at_max` (a lane mask).
    fn rows_track<L: SimdLevel>(l: L, rows: Self::Rows<L>, at_max: Self::Reg<L>, row: L::I16) -> Self::Rows<L>;
    fn rows_lanes<L: SimdLevel>(l: L, rows: Self::Rows<L>) -> [i16; MAX_I8_LANES];
}

impl Tier for i8 {
    const MIN: Self = i8::MIN;
    const MAX: Self = i8::MAX;
    const GAP_LIMIT: i32 = 63;
    const BIAS_OVERFLOWS: bool = true;
    type Reg<L: SimdLevel> = L::I8;
    type Rows<L: SimdLevel> = (L::I16, L::I16);
    #[inline(always)]
    fn lanes<L: SimdLevel>() -> usize {
        L::I8_LANES
    }
    #[inline(always)]
    fn narrow(value: i32) -> Self {
        value as i8
    }
    #[inline(always)]
    fn from_i8(value: i8) -> Self {
        value
    }
    #[inline(always)]
    fn splat<L: SimdLevel>(l: L, value: Self) -> L::I8 {
        l.splat_i8(value)
    }
    #[inline(always)]
    fn load<L: SimdLevel>(l: L, src: &[Self]) -> L::I8 {
        l.load_i8(src)
    }
    #[inline(always)]
    fn store<L: SimdLevel>(l: L, dst: &mut [Self], value: L::I8) {
        l.store_i8(dst, value)
    }
    #[inline(always)]
    fn adds<L: SimdLevel>(l: L, a: L::I8, b: L::I8) -> L::I8 {
        l.adds_i8(a, b)
    }
    #[inline(always)]
    fn subs<L: SimdLevel>(l: L, a: L::I8, b: L::I8) -> L::I8 {
        l.subs_i8(a, b)
    }
    #[inline(always)]
    fn add<L: SimdLevel>(l: L, a: L::I8, b: L::I8) -> L::I8 {
        l.add_i8(a, b)
    }
    #[inline(always)]
    fn max<L: SimdLevel>(l: L, a: L::I8, b: L::I8) -> L::I8 {
        l.max_i8(a, b)
    }
    #[inline(always)]
    fn and<L: SimdLevel>(l: L, a: L::I8, b: L::I8) -> L::I8 {
        l.and_i8(a, b)
    }
    #[inline(always)]
    fn or<L: SimdLevel>(l: L, a: L::I8, b: L::I8) -> L::I8 {
        l.or_i8(a, b)
    }
    #[inline(always)]
    fn andnot<L: SimdLevel>(l: L, a: L::I8, b: L::I8) -> L::I8 {
        l.andnot_i8(a, b)
    }
    #[inline(always)]
    fn select<L: SimdLevel>(l: L, mask: L::I8, a: L::I8, b: L::I8) -> L::I8 {
        l.select_i8(mask, a, b)
    }
    #[inline(always)]
    fn veq<L: SimdLevel>(l: L, a: L::I8, b: L::I8) -> L::I8 {
        l.eq_i8(a, b)
    }
    #[inline(always)]
    fn vgt<L: SimdLevel>(l: L, a: L::I8, b: L::I8) -> L::I8 {
        l.gt_i8(a, b)
    }
    #[inline(always)]
    fn set_bits<L: SimdLevel>(l: L, acc: L::I8, cmp: L::I8, bits: L::I8) -> L::I8 {
        l.set_bits_i8(acc, cmp, bits)
    }
    #[inline(always)]
    fn any<L: SimdLevel>(l: L, mask: L::I8) -> bool {
        l.any_negative_i8(mask)
    }
    #[inline(always)]
    fn store_flags<L: SimdLevel>(l: L, dst: &mut [i8], flags: L::I8) {
        l.store_i8(dst, flags)
    }
    #[inline(always)]
    fn from_bytes<L: SimdLevel>(_: L, bytes: L::I8) -> L::I8 {
        bytes
    }
    #[inline(always)]
    fn rows_zero<L: SimdLevel>(l: L) -> (L::I16, L::I16) {
        (l.splat_i16(0), l.splat_i16(0))
    }
    #[inline(always)]
    fn rows_track<L: SimdLevel>(l: L, rows: (L::I16, L::I16), at_max: L::I8, row: L::I16) -> (L::I16, L::I16) {
        // A row index does not fit a byte lane: the byte masks widened to
        // the two word halves of the batch.
        (
            l.select_i16(l.widen_low_i8(at_max), row, rows.0),
            l.select_i16(l.widen_high_i8(at_max), row, rows.1),
        )
    }
    #[inline(always)]
    fn rows_lanes<L: SimdLevel>(l: L, rows: (L::I16, L::I16)) -> [i16; MAX_I8_LANES] {
        let mut out = [0; MAX_I8_LANES];
        l.store_i16(&mut out, rows.0);
        l.store_i16(&mut out[L::I16_LANES..], rows.1);
        out
    }
}

impl Tier for i16 {
    const MIN: Self = i16::MIN;
    const MAX: Self = i16::MAX;
    const GAP_LIMIT: i32 = 16_000;
    const BIAS_OVERFLOWS: bool = false;
    type Reg<L: SimdLevel> = L::I16;
    type Rows<L: SimdLevel> = L::I16;
    #[inline(always)]
    fn lanes<L: SimdLevel>() -> usize {
        L::I16_LANES
    }
    #[inline(always)]
    fn narrow(value: i32) -> Self {
        value as i16
    }
    #[inline(always)]
    fn from_i8(value: i8) -> Self {
        i16::from(value)
    }
    #[inline(always)]
    fn splat<L: SimdLevel>(l: L, value: Self) -> L::I16 {
        l.splat_i16(value)
    }
    #[inline(always)]
    fn load<L: SimdLevel>(l: L, src: &[Self]) -> L::I16 {
        l.load_i16(src)
    }
    #[inline(always)]
    fn store<L: SimdLevel>(l: L, dst: &mut [Self], value: L::I16) {
        l.store_i16(dst, value)
    }
    #[inline(always)]
    fn adds<L: SimdLevel>(l: L, a: L::I16, b: L::I16) -> L::I16 {
        l.adds_i16(a, b)
    }
    #[inline(always)]
    fn subs<L: SimdLevel>(l: L, a: L::I16, b: L::I16) -> L::I16 {
        l.subs_i16(a, b)
    }
    #[inline(always)]
    fn add<L: SimdLevel>(l: L, a: L::I16, b: L::I16) -> L::I16 {
        // Only reached for byte lanes (`BIAS_OVERFLOWS`).
        l.adds_i16(a, b)
    }
    #[inline(always)]
    fn max<L: SimdLevel>(l: L, a: L::I16, b: L::I16) -> L::I16 {
        l.max_i16(a, b)
    }
    #[inline(always)]
    fn and<L: SimdLevel>(l: L, a: L::I16, b: L::I16) -> L::I16 {
        l.and_i16(a, b)
    }
    #[inline(always)]
    fn or<L: SimdLevel>(l: L, a: L::I16, b: L::I16) -> L::I16 {
        l.or_i16(a, b)
    }
    #[inline(always)]
    fn andnot<L: SimdLevel>(l: L, a: L::I16, b: L::I16) -> L::I16 {
        l.select_i16(a, l.splat_i16(0), b)
    }
    #[inline(always)]
    fn select<L: SimdLevel>(l: L, mask: L::I16, a: L::I16, b: L::I16) -> L::I16 {
        l.select_i16(mask, a, b)
    }
    #[inline(always)]
    fn veq<L: SimdLevel>(l: L, a: L::I16, b: L::I16) -> L::I16 {
        l.eq_i16(a, b)
    }
    #[inline(always)]
    fn vgt<L: SimdLevel>(l: L, a: L::I16, b: L::I16) -> L::I16 {
        l.gt_i16(a, b)
    }
    #[inline(always)]
    fn set_bits<L: SimdLevel>(l: L, acc: L::I16, cmp: L::I16, bits: L::I16) -> L::I16 {
        l.set_bits_i16(acc, cmp, bits)
    }
    #[inline(always)]
    fn any<L: SimdLevel>(l: L, mask: L::I16) -> bool {
        l.any_negative_i16(mask)
    }
    #[inline(always)]
    fn store_flags<L: SimdLevel>(l: L, dst: &mut [i8], flags: L::I16) {
        l.store_narrow_i16(dst, flags)
    }
    #[inline(always)]
    fn from_bytes<L: SimdLevel>(l: L, bytes: L::I8) -> L::I16 {
        l.widen_low_i8(bytes)
    }
    #[inline(always)]
    fn rows_zero<L: SimdLevel>(l: L) -> L::I16 {
        l.splat_i16(0)
    }
    #[inline(always)]
    fn rows_track<L: SimdLevel>(l: L, rows: L::I16, at_max: L::I16, row: L::I16) -> L::I16 {
        l.select_i16(at_max, row, rows)
    }
    #[inline(always)]
    fn rows_lanes<L: SimdLevel>(l: L, rows: L::I16) -> [i16; MAX_I8_LANES] {
        let mut out = [0; MAX_I8_LANES];
        l.store_i16(&mut out, rows);
        out
    }
}

/// Common band of a batch (upstream's moving band): `(band, i0,
/// subject_start, band_offset, cols)`. Lane `k` covers its own diagonals
/// in rows `band_offset[k]..band` of the band whose row `r` in column `c` is
/// query position `i0 + c + r`, subject position `subject_start[k] + c`.
fn geometry(
    query_len: usize,
    targets: &[TraceTarget<'_>],
) -> (usize, i32, [i32; MAX_I8_LANES], [usize; MAX_I8_LANES], usize) {
    let band = targets
        .iter()
        .map(|t| (t.d_end - t.d_begin).max(0) as usize)
        .max()
        .unwrap_or(0);
    let i1 = targets
        .iter()
        .map(|t| (t.d_end - 1).max(0))
        .min()
        .unwrap_or(0);
    let i0 = i1 + 1 - band as i32;
    let mut subject_start = [0; MAX_I8_LANES];
    let mut band_offset = [0; MAX_I8_LANES];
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

/// Gap vectors of a batch and the lanes whose penalties do not fit the tier.
#[inline(always)]
fn gap_lanes<T: Tier>(
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
) -> ([T; MAX_I8_LANES], [T; MAX_I8_LANES], u32) {
    let mut go = [T::default(); MAX_I8_LANES];
    let mut ge = [T::default(); MAX_I8_LANES];
    let mut overflow = 0u32;
    for (lane, target) in targets.iter().enumerate() {
        let scale = target.matrix_scale.max(1);
        let open = (matrix.gap_open() + matrix.gap_extend()).saturating_mul(scale);
        let extend = matrix.gap_extend().saturating_mul(scale);
        if !(0..=T::GAP_LIMIT).contains(&open) || !(0..=T::GAP_LIMIT).contains(&extend) {
            overflow |= 1 << lane;
        }
        go[lane] = T::narrow(open.clamp(0, T::GAP_LIMIT));
        ge[lane] = T::narrow(extend.clamp(0, T::GAP_LIMIT));
    }
    (go, ge, overflow)
}

/// Lane masks `r >= band_offset[lane]` for every row of the common band.
fn band_offset_masks<T: Tier>(band: usize, lanes: usize, band_offset: &[usize; MAX_I8_LANES]) -> Vec<[T; MAX_I8_LANES]> {
    (0..band)
        .map(|r| {
            let mut m = [T::default(); MAX_I8_LANES];
            for lane in 0..lanes {
                if r >= band_offset[lane] {
                    m[lane] = T::from_i8(-1);
                }
            }
            m
        })
        .collect()
}

/// Raw substitution score of query letter `ql` against `lane`'s subject
/// letter `sl` (both already masked with LETTER_MASK).
#[inline(always)]
fn raw_score(target: &TraceTarget<'_>, matrix: &ScoreMatrix, sl: usize, ql: usize) -> i8 {
    if let Some(adjusted) = target.matrix {
        adjusted.scores[sl * 32 + ql]
    } else {
        matrix.matrix8()[ql * 32 + sl]
    }
}

/// The rows of `matrix8` as 32-entry tables.
fn matrix_rows(matrix: &ScoreMatrix) -> [[i8; 32]; 32] {
    let m = matrix.matrix8();
    std::array::from_fn(|ql| std::array::from_fn(|sl| m[ql * 32 + sl]))
}

/// The column profile `profile[ql]` of the live lanes of one column: the
/// table lookup of the subject letters where every lane is standard,
/// otherwise a per-lane gather. Dead lanes hold values that are never used
/// (their cells are masked).
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn column_profile<L: SimdLevel, T: Tier>(
    l: L,
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    rows: &[[i8; 32]; 32],
    all_standard: bool,
    live: &[T; MAX_I8_LANES],
    subject_letter: &[usize; MAX_I8_LANES],
    profile: &mut [T::Reg<L>; 32],
) {
    let lanes = targets.len();
    if all_standard {
        let mut index = [0i8; MAX_I8_LANES];
        for lane in 0..lanes {
            index[lane] = subject_letter[lane] as i8;
        }
        let index = l.load_i8(&index);
        for (entry, table) in profile.iter_mut().zip(rows) {
            *entry = T::from_bytes(l, l.profile_lookup32_i8(table, index));
        }
    } else {
        for (ql, entry) in profile.iter_mut().enumerate() {
            let mut row = [T::default(); MAX_I8_LANES];
            for lane in 0..lanes {
                if live[lane] != T::default() {
                    row[lane] = T::from_i8(raw_score(&targets[lane], matrix, subject_letter[lane], ql));
                }
            }
            *entry = T::load(l, &row);
        }
    }
}

/// Score-only narrow tier of a batch mixing adjusted and standard lanes:
/// best scores and the lanes to promote (gap penalties outside the lane
/// range, a byte score plus bias outside the byte range, a cell reaching the
/// lane maximum).
#[inline(always)]
fn score_core<L: SimdLevel, T: Tier, const SEMI_GLOBAL: bool>(l: L, args: Args<'_, '_>) -> NarrowScores {
    let Args { query, targets, matrix, cbs, .. } = args;
    let lanes = targets.len();
    let (band, i0, starts, offsets, cols) = geometry(query.len(), targets);
    let delta = if SEMI_GLOBAL { T::default() } else { T::MIN };
    let zero = T::splat(l, delta);
    let mut ph = vec![zero; band];
    let mut ch = vec![zero; band];
    let mut pe = vec![zero; band + 1];
    let mut ce = vec![zero; band + 1];
    let mut best = zero;
    let (go, ge, mut overflow) = gap_lanes::<T>(targets, matrix);
    let go = T::load(l, &go);
    let ge = T::load(l, &ge);
    let mut cbs_lanes = [T::default(); MAX_I8_LANES];
    for lane in 0..lanes {
        if targets[lane].matrix.is_none() {
            cbs_lanes[lane] = T::from_i8(-1);
        }
    }
    let cbs_mask = T::load(l, &cbs_lanes);
    let offset_masks = band_offset_masks::<T>(band, lanes, &offsets);
    let saturated = T::splat(l, T::MAX);
    let mut overflow_v = T::splat(l, T::default());
    let rows = matrix_rows(matrix);
    let all_standard = targets.iter().all(|target| target.matrix.is_none());
    let mut profile = [T::splat(l, T::default()); 32];
    for col in 0..cols {
        // Only rows whose query position is inside the query are computed
        // (at most qlen per column, even for FULL_MATRIX bands of
        // qlen + tlen diagonals); see `live_rows`.
        let (r_lo, r_hi) = live_rows(i0, col, query.len(), band);
        clear_live_boundary(&mut ch, &mut ce, r_lo, r_hi, zero, zero);
        let mut vertical = zero;
        let mut live = [T::default(); MAX_I8_LANES];
        let mut subject_letter = [0usize; MAX_I8_LANES];
        for lane in 0..lanes {
            let p = starts[lane] + col as i32;
            if p >= 0 && p < targets[lane].subject.len() as i32 {
                live[lane] = T::from_i8(-1);
                subject_letter[lane] = (targets[lane].subject[p as usize] & LETTER_MASK) as usize;
            }
        }
        column_profile(l, targets, matrix, &rows, all_standard, &live, &subject_letter, &mut profile);
        let live_v = T::load(l, &live);
        for r in r_lo..r_hi {
            let qpos = (i0 + col as i32 + r as i32) as usize;
            let maskv = T::and(l, live_v, T::load(l, &offset_masks[r]));
            let raw = profile[(query[qpos] & LETTER_MASK) as usize];
            // Standard lanes add the query bias; a byte sum outside the i8
            // range saturates and promotes the lane, as the scalar clamp did.
            let subst = if cbs.is_empty() {
                raw
            } else {
                let bias = T::and(l, T::splat(l, T::from_i8(cbs[qpos])), cbs_mask);
                let sum = T::adds(l, raw, bias);
                if T::BIAS_OVERFLOWS {
                    let exact = T::veq(l, sum, T::add(l, raw, bias));
                    overflow_v = T::or(l, overflow_v, T::andnot(l, exact, maskv));
                }
                sum
            };
            let diag = T::adds(l, ph[r], subst);
            let horizontal = pe[r + 1];
            let mut h = T::max(l, T::max(l, diag, horizontal), vertical);
            if !SEMI_GLOBAL {
                h = T::max(l, h, zero);
            }
            let h = T::select(l, maskv, h, zero);
            let open = T::subs(l, h, go);
            let nh = T::max(l, T::subs(l, horizontal, ge), open);
            let nv = T::max(l, T::subs(l, vertical, ge), open);
            ch[r] = h;
            ce[r] = T::select(l, maskv, nh, zero);
            vertical = T::select(l, maskv, nv, zero);
            best = T::max(l, best, h);
            overflow_v = T::or(l, overflow_v, T::veq(l, h, saturated));
        }
        std::mem::swap(&mut ph, &mut ch);
        std::mem::swap(&mut pe, &mut ce);
    }
    let mut overflow_lanes = [T::default(); MAX_I8_LANES];
    T::store(l, &mut overflow_lanes, overflow_v);
    for (lane, &x) in overflow_lanes[..lanes].iter().enumerate() {
        if x != T::default() {
            overflow |= 1 << lane;
        }
    }
    let mut best_lanes = [T::default(); MAX_I8_LANES];
    T::store(l, &mut best_lanes, best);
    NarrowScores {
        scores: best_lanes[..lanes].iter().map(|&x| x.into() - delta.into()).collect(),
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
/// trailing padding of one register.
///
/// Every cell the walk reads (`at`: live rows of computed columns) is
/// written by the kernel, so the buffer is recycled between batches of a
/// thread without clearing (round 27: a fresh zeroed allocation per batch
/// cost page faults and a memset of the whole matrix).
struct LaneTrace {
    data: Vec<i8>,
    stride: usize,
    col_off: Vec<usize>,
    i0: i32,
    band: usize,
    query_len: usize,
    subject_start: [i32; MAX_I8_LANES],
}

thread_local! {
    /// The trace bytes of the thread's last `LaneTrace` (see there).
    static TRACE_BUFFER: std::cell::Cell<Vec<i8>> = const { std::cell::Cell::new(Vec::new()) };
}

/// Larger trace buffers are freed rather than kept for the next batch, so
/// a thread holds at most this much between batches (a typical full-matrix
/// batch of eight 400-residue targets needs 1.3 MB).
const TRACE_BUFFER_KEEP: usize = 4 << 20;

impl Drop for LaneTrace {
    fn drop(&mut self) {
        let data = std::mem::take(&mut self.data);
        if data.capacity() <= TRACE_BUFFER_KEEP {
            // `try_with`: the thread-local may already be gone at thread exit.
            let _ = TRACE_BUFFER.try_with(|buffer| buffer.set(data));
        }
    }
}

impl LaneTrace {
    /// `pad`: the bytes of one full-width flag store.
    fn new(
        i0: i32,
        band: usize,
        cols: usize,
        query_len: usize,
        subject_start: [i32; MAX_I8_LANES],
        stride: usize,
        pad: usize,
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
        let len = total * stride + pad;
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
    fn column_mut(&mut self, column: usize, pad: usize) -> (&mut [i8], usize) {
        let begin = self.col_off[column] * self.stride;
        let end = self.col_off[column + 1] * self.stride + pad;
        (&mut self.data[begin..end], self.stride)
    }

    /// Flags of 1-based cell (i, j) of `lane`; zero for every cell the
    /// recurrence did not compute for that lane.
    fn at(&self, lane: usize, subject_len: usize, i: usize, j: usize) -> i8 {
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
trait TraceFlags {
    /// Flags of 1-based cell (i, j) of `lane`; zero for every cell the
    /// recurrence did not compute for that lane.
    fn flags(&self, lane: usize, subject_len: usize, i: usize, j: usize) -> i8;
}

impl TraceFlags for LaneTrace {
    #[inline]
    fn flags(&self, lane: usize, subject_len: usize, i: usize, j: usize) -> i8 {
        self.at(lane, subject_len, i, j)
    }
}

/// Below this many live rows in a column, gathering substitution scores per
/// row is cheaper than building the 32-letter column profile of a batch
/// with adjusted lanes.
const PROFILE_MIN_ROWS: usize = 32;
/// The same threshold for the table-lookup profile of standard lanes.
const TABLE_PROFILE_MIN_ROWS: usize = 4;

/// Loop-invariant vectors of [`trace_core`].
struct Consts<L: SimdLevel, T: Tier> {
    zero: T::Reg<L>,
    go: T::Reg<L>,
    ge: T::Reg<L>,
    cbs_mask: T::Reg<L>,
    active_bit: T::Reg<L>,
    gap_v_bit: T::Reg<L>,
    gap_h_bit: T::Reg<L>,
    open_v_bit: T::Reg<L>,
    open_h_bit: T::Reg<L>,
    one_row: L::I16,
}

impl<L: SimdLevel, T: Tier> Clone for Consts<L, T> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<L: SimdLevel, T: Tier> Copy for Consts<L, T> {}

/// Trace flags of one cell: active (local: score above zero), the gap the
/// score equals, and whether each next gap value was opened here. `mask`
/// (masked rows only) clears the flags of lanes outside the batch band.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn cell_flags<L: SimdLevel, T: Tier, const SEMI_GLOBAL: bool>(
    l: L,
    k: &Consts<L, T>,
    score: T::Reg<L>,
    vertical: T::Reg<L>,
    horizontal: T::Reg<L>,
    next_v: T::Reg<L>,
    next_h: T::Reg<L>,
    open: T::Reg<L>,
) -> T::Reg<L> {
    let mut flags = if SEMI_GLOBAL {
        k.active_bit
    } else {
        T::and(l, T::vgt(l, score, k.zero), k.active_bit)
    };
    flags = T::set_bits(l, flags, T::veq(l, score, vertical), k.gap_v_bit);
    flags = T::set_bits(l, flags, T::veq(l, score, horizontal), k.gap_h_bit);
    flags = T::set_bits(l, flags, T::veq(l, next_v, open), k.open_v_bit);
    T::set_bits(l, flags, T::veq(l, next_h, open), k.open_h_bit)
}

/// The rows `[r_lo, r_hi)` of one column of [`trace_core`], all inside the
/// query: their query letters and biases, the previous column's score cells
/// `ph[r]` and horizontal gap cells `pe[r + 1]`, and the column's trace bytes
/// (row `k` at `k * stride`).
struct UnmaskedRows<'a, R> {
    query: &'a [Letter],
    cbs: &'a [i8],
    ph: &'a [R],
    pe: &'a [R],
    trace: &'a mut [i8],
    stride: usize,
    first_row: i16,
}

/// The rows of a column of [`trace_core`] in which every lane mask is all
/// ones (see `unmasked` there), with the profile: the same cells, trace
/// flags, bias overflow lanes (`CHECK`) and row-counter column maximum as
/// its masked row loop with an all-ones mask. Returns the column maximum and its last
/// row (band row index) per lane. A separate small loop keeps everything it
/// needs in registers (round 27).
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn rows_unmasked<L: SimdLevel, T: Tier, const SEMI_GLOBAL: bool, const CBS: bool, const CHECK: bool>(
    l: L,
    k: &Consts<L, T>,
    profile: &[T::Reg<L>; 32],
    rows: UnmaskedRows<'_, T::Reg<L>>,
    ch: &mut [T::Reg<L>],
    ce: &mut [T::Reg<L>],
    used: T::Reg<L>,
    overflow: &mut T::Reg<L>,
) -> (T::Reg<L>, T::Rows<L>) {
    let k = *k;
    let n = rows.query.len();
    let (ph, pe) = (&rows.ph[..n], &rows.pe[..n]);
    let (ch, ce) = (&mut ch[..n], &mut ce[..n]);
    let cbs = if CBS { &rows.cbs[..n] } else { &[][..] };
    let (trace, stride) = (rows.trace, rows.stride);
    let pad = T::lanes::<L>();
    let mut vertical = k.zero;
    let mut col_best = k.zero;
    let mut col_row = T::rows_zero(l);
    let mut row_v = l.splat_i16(rows.first_row);
    for i in 0..n {
        let raw = profile[(rows.query[i] & LETTER_MASK) as usize];
        let subst = if CBS {
            let bias = T::and(l, T::splat(l, T::from_i8(cbs[i])), k.cbs_mask);
            let sum = T::adds(l, raw, bias);
            if CHECK {
                let exact = T::veq(l, sum, T::add(l, raw, bias));
                *overflow = T::or(l, *overflow, T::andnot(l, exact, used));
            }
            sum
        } else {
            raw
        };
        let diag = T::adds(l, ph[i], subst);
        let horizontal = pe[i];
        let mut score = T::max(l, T::max(l, diag, horizontal), vertical);
        if !SEMI_GLOBAL {
            score = T::max(l, score, k.zero);
        }
        let open = T::subs(l, score, k.go);
        let next_h = T::max(l, T::subs(l, horizontal, k.ge), open);
        let next_v = T::max(l, T::subs(l, vertical, k.ge), open);
        ch[i] = score;
        ce[i] = next_h;
        let flags = cell_flags::<L, T, SEMI_GLOBAL>(l, &k, score, vertical, horizontal, next_v, next_h, open);
        T::store_flags(l, &mut trace[i * stride..i * stride + pad], flags);
        col_best = T::max(l, col_best, score);
        col_row = T::rows_track(l, col_row, T::veq(l, col_best, score), row_v);
        row_v = l.adds_i16(row_v, k.one_row);
        vertical = next_v;
    }
    (col_best, col_row)
}

/// One narrow traceback tier on a batch: the moving band, per-lane gap
/// penalties and profiles, trace flags per cell, best cell with the
/// `VectorRowCounter` tie rule, then the walk (`finish_results`).
#[inline(always)]
fn trace_core<L: SimdLevel, T: Tier, const SEMI_GLOBAL: bool>(
    l: L,
    rules: Rules,
    args: Args<'_, '_>,
) -> NarrowTraceBatch {
    let Args { query, targets, matrix, cbs, .. } = args;
    let lanes = targets.len();
    let pad = T::lanes::<L>();
    let (band, i0, subject_start, band_offset, cols) = geometry(query.len(), targets);
    if rules == Rules::Avx2Port {
        if band == 0 {
            return NarrowTraceBatch {
                results: vec![SwResult::default(); lanes],
                overflow_mask: 0,
                saturation_columns: None,
            };
        }
        // Upstream's full_swipe row counter counts query rows, the banded
        // one band rows; a batch whose counter would wrap the lane type is
        // promoted as a whole.
        let full_matrix = targets.iter().all(|target| {
            target.d_begin == -(target.subject.len() as i32 - 1) && target.d_end == query.len() as i32
        });
        let counter_rows = if full_matrix { query.len() } else { band };
        let counter_limit = (T::MAX.into() as usize) * 2 + 1;
        if counter_rows > counter_limit {
            return NarrowTraceBatch {
                results: vec![SwResult::default(); lanes],
                overflow_mask: u32::MAX >> (32 - lanes),
                saturation_columns: None,
            };
        }
    }
    let delta = if SEMI_GLOBAL { T::default() } else { T::MIN };
    let zero = T::splat(l, delta);
    let none = T::splat(l, T::default());
    let (go_lanes, ge_lanes, mut overflow_mask) = gap_lanes::<T>(targets, matrix);
    let mut cbs_lanes = [T::default(); MAX_I8_LANES];
    for lane in 0..lanes {
        if targets[lane].matrix.is_none() {
            cbs_lanes[lane] = T::from_i8(-1);
        }
    }
    let k = Consts::<L, T> {
        zero,
        go: T::load(l, &go_lanes),
        ge: T::load(l, &ge_lanes),
        cbs_mask: T::load(l, &cbs_lanes),
        active_bit: T::splat(l, T::from_i8(ACTIVE)),
        gap_v_bit: T::splat(l, T::from_i8(GAP_V)),
        gap_h_bit: T::splat(l, T::from_i8(GAP_H)),
        open_v_bit: T::splat(l, T::from_i8(OPEN_V)),
        open_h_bit: T::splat(l, T::from_i8(OPEN_H)),
        one_row: l.splat_i16(1),
    };
    let offset_masks = band_offset_masks::<T>(band, lanes, &band_offset);
    let max_band_offset = band_offset[..lanes].iter().copied().max().unwrap_or(0);
    let mut used = [T::default(); MAX_I8_LANES];
    used[..lanes].fill(T::from_i8(-1));
    let used_v = T::load(l, &used);
    // Byte lanes whose score plus bias leaves the byte range (`Lane128`).
    let bias_check = T::BIAS_OVERFLOWS && !cbs.is_empty() && rules == Rules::Lane128;
    // Row indices of the column maximum are kept in word lanes.
    let row_counter = band < i16::MAX as usize;
    let saturated = T::splat(l, T::MAX);
    let mut ph = vec![zero; band];
    let mut ch = vec![zero; band];
    let mut pe = vec![zero; band + 1];
    let mut ce = vec![zero; band + 1];
    let mut trace = LaneTrace::new(i0, band, cols, query.len(), subject_start, lanes, pad);
    let mut best = zero;
    let mut best_i = [0usize; MAX_I8_LANES];
    let mut best_j = [0usize; MAX_I8_LANES];
    let mut overflow = none;
    let mut saturation = none;
    let mut saturation_columns = [0u32; MAX_I8_LANES];
    let mut profile = [none; 32];
    let table_rows = matrix_rows(matrix);
    let all_standard = targets.iter().all(|target| target.matrix.is_none());

    for column in 0..cols {
        // Only rows whose query position is inside the query are computed
        // (at most qlen per column, even for FULL_MATRIX bands of
        // qlen + tlen diagonals); see `live_rows`.
        let (r_lo, r_hi) = live_rows(i0, column, query.len(), band);
        clear_live_boundary(&mut ch, &mut ce, r_lo, r_hi, zero, zero);
        let mut vertical = zero;
        let mut live = [T::default(); MAX_I8_LANES];
        let mut subject_pos = [0usize; MAX_I8_LANES];
        let mut subject_letter = [0usize; MAX_I8_LANES];
        for lane in 0..lanes {
            let pos = subject_start[lane] + column as i32;
            if pos >= 0 && pos < targets[lane].subject.len() as i32 {
                live[lane] = T::from_i8(-1);
                subject_pos[lane] = pos as usize;
                subject_letter[lane] = (targets[lane].subject[pos as usize] & LETTER_MASK) as usize;
            }
        }
        let live_v = T::load(l, &live);
        // The table-lookup profile of standard lanes costs about as much as
        // gathering a few cells, so it pays from a handful of rows.
        let use_profile = r_hi - r_lo >= PROFILE_MIN_ROWS
            || (all_standard && r_hi - r_lo >= TABLE_PROFILE_MIN_ROWS);
        if use_profile {
            column_profile(l, targets, matrix, &table_rows, all_standard, &live, &subject_letter, &mut profile);
        }
        // Lanes that improved their best score in this column; an equal
        // score later in the same column moves the end cell down.
        let mut improved = none;
        let (trace_column, trace_stride) = trace.column_mut(column, pad);
        // Column maximum and its last row (`VectorRowCounter`), merged into
        // `best` once per column: the same end cell as the per-cell rule
        // (strictly better, or tied in the column that improved), without
        // a branch per cell (round 25, PM-4). Row indices must fit a lane.
        let mut col_best = zero;
        let mut col_row = T::rows_zero(l);
        let mut row_v = l.splat_i16(r_lo as i16);
        // Every target lane is live in this column and inside its own band
        // on all live rows: the lane masks are all ones there, so the rows
        // run without them (round 27). Lanes without a target compute values
        // that are never read (their results, saturation and trace flags are
        // ignored, and any later masked column holds them at `zero` again).
        let unmasked =
            row_counter && max_band_offset <= r_lo && live[..lanes].iter().all(|&x| x != T::default());
        if unmasked && use_profile {
            let q0 = (i0 + column as i32 + r_lo as i32) as usize;
            let q1 = q0 + (r_hi - r_lo);
            let rows = UnmaskedRows {
                query: &query[q0..q1],
                cbs: if cbs.is_empty() { &[][..] } else { &cbs[q0..q1] },
                ph: &ph[r_lo..r_hi],
                pe: &pe[r_lo + 1..r_hi + 1],
                trace: trace_column,
                stride: trace_stride,
                first_row: r_lo as i16,
            };
            let (ch, ce) = (&mut ch[r_lo..r_hi], &mut ce[r_lo..r_hi]);
            let o = &mut overflow;
            (col_best, col_row) = match (cbs.is_empty(), bias_check) {
                (true, _) => rows_unmasked::<L, T, SEMI_GLOBAL, false, false>(l, &k, &profile, rows, ch, ce, used_v, o),
                (false, false) => rows_unmasked::<L, T, SEMI_GLOBAL, true, false>(l, &k, &profile, rows, ch, ce, used_v, o),
                (false, true) => rows_unmasked::<L, T, SEMI_GLOBAL, true, true>(l, &k, &profile, rows, ch, ce, used_v, o),
            };
        } else {
            for r in r_lo..r_hi {
                let q = i0 + column as i32 + r as i32;
                debug_assert!(q >= 0 && (q as usize) < query.len());
                let qpos = q as usize;
                let qletter = (query[qpos] & LETTER_MASK) as usize;
                let mask = if unmasked {
                    used_v
                } else {
                    T::and(l, live_v, T::load(l, &offset_masks[r]))
                };
                let raw = if use_profile {
                    profile[qletter]
                } else {
                    let mut row = [T::default(); MAX_I8_LANES];
                    for lane in 0..lanes {
                        if live[lane] != T::default() {
                            row[lane] = T::from_i8(raw_score(&targets[lane], matrix, subject_letter[lane], qletter));
                        }
                    }
                    T::load(l, &row)
                };
                let subst = if cbs.is_empty() {
                    raw
                } else {
                    // Source adds the query bias in i16 and flags lanes
                    // whose sum leaves the signed-byte range; saturating
                    // and wrapping sums differ exactly then.
                    let bias = T::and(l, T::splat(l, T::from_i8(cbs[qpos])), k.cbs_mask);
                    let sum = T::adds(l, raw, bias);
                    if bias_check {
                        let exact = T::veq(l, sum, T::add(l, raw, bias));
                        overflow = T::or(l, overflow, T::andnot(l, exact, mask));
                    }
                    sum
                };
                let diag = T::adds(l, ph[r], subst);
                let horizontal = pe[r + 1];
                let mut score = T::max(l, T::max(l, diag, horizontal), vertical);
                if !SEMI_GLOBAL {
                    score = T::max(l, score, zero);
                }
                if !unmasked {
                    score = T::select(l, mask, score, zero);
                }
                let open = T::subs(l, score, k.go);
                let next_h = T::max(l, T::subs(l, horizontal, k.ge), open);
                let next_v = T::max(l, T::subs(l, vertical, k.ge), open);
                ch[r] = score;
                ce[r] = if unmasked { next_h } else { T::select(l, mask, next_h, zero) };
                let mut flags =
                    cell_flags::<L, T, SEMI_GLOBAL>(l, &k, score, vertical, horizontal, next_v, next_h, open);
                if !unmasked {
                    flags = T::and(l, flags, mask);
                }
                let at = (r - r_lo) * trace_stride;
                T::store_flags(l, &mut trace_column[at..at + pad], flags);
                if row_counter {
                    // Cells outside `mask` hold `zero`, which never exceeds
                    // `best`.
                    col_best = T::max(l, col_best, score);
                    col_row = T::rows_track(l, col_row, T::veq(l, col_best, score), row_v);
                    row_v = l.adds_i16(row_v, k.one_row);
                } else {
                    saturation = T::or(l, saturation, T::and(l, T::veq(l, score, saturated), mask));
                    let better = T::and(
                        l,
                        T::or(l, T::vgt(l, score, best), T::and(l, T::veq(l, score, best), improved)),
                        mask,
                    );
                    if T::any(l, better) {
                        best = T::select(l, better, score, best);
                        improved = T::or(l, improved, better);
                        let mut lanes_better = [T::default(); MAX_I8_LANES];
                        T::store(l, &mut lanes_better, better);
                        for lane in 0..lanes {
                            if lanes_better[lane] != T::default() {
                                best_i[lane] = qpos + 1;
                                best_j[lane] = subject_pos[lane] + 1;
                            }
                        }
                    }
                }
                vertical = if unmasked { next_v } else { T::select(l, mask, next_v, zero) };
            }
        }
        if row_counter {
            // A cell inside the masks reached the lane maximum iff the
            // column maximum did (the other cells hold `zero`).
            saturation = T::or(l, saturation, T::and(l, T::veq(l, col_best, saturated), used_v));
            let better = T::vgt(l, col_best, best);
            if T::any(l, better) {
                best = T::select(l, better, col_best, best);
                let mut lanes_better = [T::default(); MAX_I8_LANES];
                T::store(l, &mut lanes_better, better);
                let rows = T::rows_lanes(l, col_row);
                for lane in 0..lanes {
                    if lanes_better[lane] != T::default() {
                        let qpos = i0 + column as i32 + i32::from(rows[lane]);
                        best_i[lane] = qpos as usize + 1;
                        best_j[lane] = subject_pos[lane] + 1;
                    }
                }
            }
        }
        if !SEMI_GLOBAL && T::any(l, saturation) {
            let mut saturated_lanes = [T::default(); MAX_I8_LANES];
            T::store(l, &mut saturated_lanes, saturation);
            for lane in 0..lanes {
                if saturated_lanes[lane] != T::default() && saturation_columns[lane] == 0 {
                    saturation_columns[lane] = subject_pos[lane] as u32 + 1;
                }
            }
        }
        std::mem::swap(&mut ph, &mut ch);
        std::mem::swap(&mut pe, &mut ce);
    }
    let mut overflow_lanes = [T::default(); MAX_I8_LANES];
    T::store(l, &mut overflow_lanes, T::or(l, overflow, saturation));
    for lane in 0..lanes {
        if overflow_lanes[lane] != T::default() {
            overflow_mask |= 1 << lane;
        }
    }
    let mut best_lanes = [T::default(); MAX_I8_LANES];
    T::store(l, &mut best_lanes, best);
    let scores: Vec<i32> = best_lanes[..lanes].iter().map(|&x| x.into() - delta.into()).collect();
    let (results, promote) = finish_results::<SEMI_GLOBAL>(
        query,
        targets,
        matrix,
        cbs,
        &trace,
        &scores,
        &best_i,
        &best_j,
        overflow_mask,
        rules == Rules::Avx2Port,
    );
    NarrowTraceBatch {
        results,
        overflow_mask: overflow_mask | promote,
        saturation_columns: (rules == Rules::Lane128).then_some(saturation_columns),
    }
}
/// Trace column stride. A column holds at most `min(band, qlen)` live cells
/// (indexed from the column's first live query position), so FULL_MATRIX
/// bands of qlen + tlen diagonals need only qlen rows per column, as upstream.
pub(crate) fn trace_rows(t: &TraceTarget<'_>, query_len: usize) -> usize {
    ((t.d_end - t.d_begin).max(0) as usize).min(query_len) + 2
}

/// Rows `r` of the common band whose query position `i0 + col + r` lies in
/// `[0, query_len)`. Other rows are masked out and never written.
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
    flags_after: i8,
    n: i32,
    gap_extend: i32,
    traceback_score: i32,
    end_score: i32,
) -> bool {
    SEMI_GLOBAL && flags_after == 0 && traceback_score == end_score + (n - 1) * gap_extend
}

#[allow(clippy::too_many_arguments)]
fn finish_results<const SEMI_GLOBAL: bool>(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    trace: &impl TraceFlags,
    scores: &[i32],
    best_i: &[usize],
    best_j: &[usize],
    overflow_mask: u32,
    merge_runs: bool,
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
                    push_operation(&mut operations, EditOperation::Insertion, n, merge_runs);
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
                    push_operation(&mut operations, EditOperation::Deletion, n, merge_runs);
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
                        push_operation(&mut operations, EditOperation::Match, 1, merge_runs);
                        out.identities += 1;
                    } else {
                        push_operation(&mut operations, EditOperation::Substitution, 1, merge_runs);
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
#[cfg(test)]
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
fn checkpoint_block_cols(cols: usize) -> usize {
    ((8.0 * cols as f64).sqrt().ceil() as usize).clamp(1, cols.max(1))
}

fn trace_semi_global_i32_impl(
    query: &[Letter],
    target: &TraceTarget<'_>,
    matrix: &ScoreMatrix,
    cbs: &[i8],
    cell_budget: usize,
    force_checkpoint: bool,
) -> Option<SwResult> {
    let targets = std::slice::from_ref(target);
    if !valid(query, targets, cbs, 1, Rules::Lane128) {
        return None;
    }
    let (band, i0, subject_start, _band_offset, cols) = geometry(query.len(), targets);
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
            LaneTrace::new(i0, band, cols, query.len(), subject_start, 1, 1);
        for column in 0..cols {
            let flags = &mut trace.data[trace.col_off[column]..trace.col_off[column + 1]];
            dp.column(column, &ph, &pe, &mut ch, &mut ce, Some(flags), Some(&mut best));
            std::mem::swap(&mut ph, &mut ch);
            std::mem::swap(&mut pe, &mut ce);
        }
        finish_results::<true>(
            query,
            targets,
            matrix,
            cbs,
            &trace,
            &[best.score],
            &[best.i],
            &[best.j],
            0,
            false,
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
        finish_results::<true>(
            query,
            targets,
            matrix,
            cbs,
            &trace,
            &[best.score],
            &[best.i],
            &[best.j],
            0,
            false,
        )
    };
    (promote == 0).then(|| results.pop().unwrap_or_default())
}

/// Best cell of the 32-bit semi-global recurrence (1-based end coordinates).
#[derive(Default)]
struct SemiGlobalBest {
    score: i32,
    i: usize,
    j: usize,
}

/// One target's 32-bit semi-global recurrence (`trace_semi_global_i32`).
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
        mut flags: Option<&mut [i8]>,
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
                    | i8::from(score == vertical) * GAP_V
                    | i8::from(score == horizontal) * GAP_H
                    | i8::from(next_v == open) * OPEN_V
                    | i8::from(next_h == open) * OPEN_H;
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
struct Checkpoints {
    data: Vec<i32>,
    /// (offset into `data`, first live row `lo`, live row count)
    index: Vec<(usize, usize, usize)>,
}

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

struct CheckpointBlock {
    block: usize,
    data: Vec<i8>,
    col_off: Vec<usize>,
    h: [Vec<i32>; 2],
    e: [Vec<i32>; 2],
}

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

impl TraceFlags for CheckpointTrace<'_, '_, '_> {
    fn flags(&self, _lane: usize, subject_len: usize, i: usize, j: usize) -> i8 {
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


/// Appends a transcript entry; with `merge`, a run of the same operation as
/// the last entry extends it (upstream AVX2 port, `Rules::Avx2Port`).
#[inline]
fn push_operation(operations: &mut Vec<(EditOperation, i32)>, op: EditOperation, count: i32, merge: bool) {
    if merge {
        if let Some((last, total)) = operations.last_mut() {
            if *last == op {
                *total += count;
                return;
            }
        }
    }
    operations.push((op, count));
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dp::swipe::{banded_sw_cbs_range, TracebackScratch};
    use crate::stats::cbs::TargetMatrix;

    /// A level the tests run the kernels at.
    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    enum TestLevel {
        Portable16,
        /// The AVX2 lane layout.
        Portable32,
        #[cfg(target_arch = "aarch64")]
        Neon,
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        Sse41,
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        Avx2,
    }

    impl TestLevel {
        fn run<K: SimdKernel>(self, kernel: K) -> K::Output {
            match self {
                TestLevel::Portable16 => level::Portable::<16>.vectorize(kernel),
                TestLevel::Portable32 => level::Portable::<32>.vectorize(kernel),
                #[cfg(target_arch = "aarch64")]
                TestLevel::Neon => level::Neon::detect().unwrap().vectorize(kernel),
                #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
                TestLevel::Sse41 => level::Sse41::detect().unwrap().vectorize(kernel),
                #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
                TestLevel::Avx2 => level::Avx2::detect().unwrap().vectorize(kernel),
            }
        }

        fn byte_lanes(self) -> usize {
            match self {
                TestLevel::Portable32 => 32,
                #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
                TestLevel::Avx2 => 32,
                _ => 16,
            }
        }

        /// The `Portable` level of the same width.
        fn reference(self) -> TestLevel {
            if self.byte_lanes() == 32 {
                TestLevel::Portable32
            } else {
                TestLevel::Portable16
            }
        }
    }

    /// `Portable<16>`, `Portable<32>` and every detected vector level.
    fn test_levels() -> Vec<TestLevel> {
        #[allow(unused_mut)]
        let mut levels = vec![TestLevel::Portable16, TestLevel::Portable32];
        #[cfg(target_arch = "aarch64")]
        if level::Neon::detect().is_some() {
            levels.push(TestLevel::Neon);
        }
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        {
            if level::Sse41::detect().is_some() {
                levels.push(TestLevel::Sse41);
            }
            if level::Avx2::detect().is_some() {
                levels.push(TestLevel::Avx2);
            }
        }
        levels
    }

    fn trace_at<T: Tier>(level: TestLevel, rules: Rules, args: Args<'_, '_>) -> NarrowTraceBatch {
        level.run(TraceKernel::<T> { args, rules, tier: std::marker::PhantomData })
    }

    fn score_at<T: Tier>(level: TestLevel, args: Args<'_, '_>) -> NarrowScores {
        level.run(ScoreKernel::<T> { args, tier: std::marker::PhantomData })
    }

    fn rng(seed: u64) -> impl FnMut() -> u32 {
        let mut state = seed;
        move || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) as u32
        }
    }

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

    /// The transcript with runs of equal operations merged.
    fn coalesced(operations: &[(EditOperation, i32)]) -> Vec<(EditOperation, i32)> {
        let mut out: Vec<(EditOperation, i32)> = Vec::new();
        for &(op, count) in operations {
            match out.last_mut() {
                Some((last, total)) if *last == op => *total += count,
                _ => out.push((op, count)),
            }
        }
        out
    }

    fn summary(r: &SwResult) -> (i32, i32, i32, i32, i32, i32, i32, i32, i32, i32, Vec<(EditOperation, i32)>) {
        (
            r.score,
            r.query_begin,
            r.query_end,
            r.subject_begin,
            r.subject_end,
            r.identities,
            r.mismatches,
            r.gap_openings,
            r.gaps,
            r.length,
            coalesced(&r.operations),
        )
    }

    fn key(batch: &NarrowTraceBatch) -> (Vec<(i32, i32, i32, i32, i32, Vec<(EditOperation, i32)>)>, u32, Option<[u32; 32]>) {
        (
            batch
                .results
                .iter()
                .map(|r| (r.score, r.query_begin, r.query_end, r.subject_begin, r.subject_end, r.operations.clone()))
                .collect(),
            batch.overflow_mask,
            batch.saturation_columns,
        )
    }

    #[test]
    fn dispatched_narrow_randomized_matches_scalar() {
        if !available() {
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
                    if Rules::host() == Rules::Avx2Port {
                        assert_eq!(summary(&got.results[lane]), summary(&expected));
                    } else {
                        assert_same(&got.results[lane], &expected);
                    }
                }
            }
        }
    }

    /// Round 27: longer batches, where most columns run without lane masks
    /// (every target lane live and inside its band) and the best cell is
    /// merged once per column: every lane that does not saturate equals the
    /// scalar traceback recurrence, including repeats with many tied cells,
    /// partial batches and lanes ending at different columns. At every test
    /// level and under both rule sets.
    #[test]
    fn unmasked_columns_and_column_best_match_scalar() {
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap();
        let mut state = 0x2700_ca11_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as u32
        };
        let levels = test_levels();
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
                let max_lanes = if bin == 0 { 32 } else { 16 };
                let count = 1 + next() as usize % max_lanes;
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
                let expected: Vec<SwResult> = (0..count)
                    .map(|lane| {
                        banded_sw_cbs_range(
                            &query,
                            &subjects[lane],
                            bands[lane].0,
                            bands[lane].1,
                            &matrix,
                            &cbs,
                            None,
                            1,
                            &mut TracebackScratch::default(),
                        )
                    })
                    .collect();
                for &level in &levels {
                    let lanes = if bin == 0 { level.byte_lanes() } else { level.byte_lanes() / 2 };
                    for chunk in (0..count).collect::<Vec<_>>().chunks(lanes) {
                        let batch = &targets[chunk[0]..chunk[0] + chunk.len()];
                        let args = Args { query: &query, targets: batch, matrix: &matrix, cbs: &cbs, semi_global: false };
                        for rules in [Rules::Lane128, Rules::Avx2Port] {
                            let got = if bin == 0 {
                                trace_at::<i8>(level, rules, args)
                            } else {
                                trace_at::<i16>(level, rules, args)
                            };
                            for (k, &lane) in chunk.iter().enumerate() {
                                if got.overflow_mask & (1 << k) != 0 {
                                    continue;
                                }
                                if rules == Rules::Lane128 {
                                    assert_same(&got.results[k], &expected[lane]);
                                } else {
                                    assert_eq!(summary(&got.results[k]), summary(&expected[lane]));
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    /// Every level gives the batch result of `Portable` of its width under
    /// both rule sets (results, transcripts, overflow lanes, saturation
    /// columns), for local and semi-global batches with query bias (also
    /// outside the byte range), adjusted matrices with gap scales, masked
    /// letters, empty and overhanging bands and saturating targets; the two
    /// rule sets agree on every lane neither promotes.
    #[test]
    fn every_level_matches_portable_under_both_rules() {
        let mut next = rng(0x6a09_e667_f3bc_c908);
        let matrices = [
            ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap(),
            ScoreMatrix::new("BLOSUM45", 14, 2, 0, 1, 10_000).unwrap(),
            ScoreMatrix::new("PAM30", 9, 1, 0, 1, 10_000).unwrap(),
        ];
        let adjusted: Vec<TargetMatrix> = (0..3)
            .map(|_| {
                let hi = 4 + (next() % 30) as i32;
                TargetMatrix::new((0..1024).map(|_| ((next() % (hi as u32 + 9)) as i32 - 8) as i8).collect(), -8, hi)
            })
            .collect();
        let levels = test_levels();
        let mut compared = [0usize; 2];
        let mut promoted = 0usize;
        for case in 0..160 {
            let matrix = &matrices[case % matrices.len()];
            let semi = case % 5 == 4;
            let qlen = 1 + next() as usize % 160;
            let query: Vec<Letter> = (0..qlen)
                .map(|_| {
                    let letter = (next() % 24) as Letter;
                    if next() % 11 == 0 { letter | crate::basic::value::SEED_MASK } else { letter }
                })
                .collect();
            let cbs: Vec<i8> = match case % 4 {
                0 => Vec::new(),
                1 => (0..qlen).map(|_| (next() % 9) as i8 - 4).collect(),
                // Byte sums outside the byte range.
                2 => (0..qlen).map(|_| (next() % 241) as i8).collect(),
                _ => (0..qlen).map(|_| (next() % 5) as i8 - 2).collect(),
            };
            let subjects: Vec<Vec<Letter>> = (0..32)
                .map(|lane| {
                    if lane % 4 == 0 && qlen > 2 {
                        // A long homologous copy saturates the byte tier.
                        let mut s: Vec<Letter> = query.iter().map(|&x| x & LETTER_MASK).collect();
                        s.extend(query.iter().map(|&x| x & LETTER_MASK));
                        s
                    } else {
                        (0..1 + next() as usize % 120).map(|_| (next() % 24) as Letter).collect()
                    }
                })
                .collect();
            let full = case % 3 == 0;
            let targets: Vec<TraceTarget<'_>> = subjects
                .iter()
                .enumerate()
                .map(|(lane, s)| {
                    let (d_begin, d_end) = if full {
                        (-(s.len() as i32 - 1), qlen as i32)
                    } else {
                        let b = (next() % 60) as i32 - 30;
                        // An empty band now and then (accepted by the AVX2 port's rules only).
                        let w = if case % 7 == 6 && lane == 3 { 0 } else { 1 + (next() % 70) as i32 };
                        (b, b + w)
                    };
                    let pick = next() % 5;
                    TraceTarget {
                        subject: s,
                        d_begin,
                        d_end,
                        matrix: (pick < 3 && case % 2 == 1).then(|| &adjusted[pick as usize]),
                        matrix_scale: if pick < 3 && case % 2 == 1 { 1 + (next() % 3) as i32 } else { 1 },
                    }
                })
                .collect();
            for bin in 0..2 {
                for &level in &levels {
                    let lanes = if bin == 0 { level.byte_lanes() } else { level.byte_lanes() / 2 };
                    let count = 1 + next() as usize % lanes;
                    let batch = &targets[..count];
                    let args = Args { query: &query, targets: batch, matrix, cbs: &cbs, semi_global: semi };
                    let empty_band = batch.iter().any(|t| t.d_end <= t.d_begin);
                    let mut by_rules = Vec::new();
                    for rules in [Rules::Lane128, Rules::Avx2Port] {
                        // Byte sums outside the byte range promote under the
                        // 128-bit rules; the AVX2 port saturates them and its
                        // walk then fails ("Traceback error.", as before the
                        // merge; CBS biases stay far inside the range).
                        let wide_bias = case % 4 == 2 && bin == 0 && rules == Rules::Avx2Port;
                        if (empty_band && rules == Rules::Lane128) || wide_bias {
                            by_rules.push(None);
                            continue;
                        }
                        let (got, want) = if bin == 0 {
                            (trace_at::<i8>(level, rules, args), trace_at::<i8>(level.reference(), rules, args))
                        } else {
                            (trace_at::<i16>(level, rules, args), trace_at::<i16>(level.reference(), rules, args))
                        };
                        assert_eq!(key(&got), key(&want), "case {case} bin {bin} {level:?} {rules:?}");
                        by_rules.push(Some(got));
                    }
                    if let [Some(lane128), Some(avx2)] = &by_rules[..] {
                        for k in 0..count {
                            let bit = 1 << k;
                            if (lane128.overflow_mask | avx2.overflow_mask) & bit != 0 {
                                promoted += 1;
                                continue;
                            }
                            assert_eq!(summary(&lane128.results[k]), summary(&avx2.results[k]), "case {case} lane {k}");
                            compared[bin] += 1;
                        }
                    }
                }
            }
        }
        assert!(compared[0] > 500 && compared[1] > 500 && promoted > 100, "{compared:?} {promoted}");
    }

    /// The AVX2 port's rules: a byte batch whose row counter would wrap is
    /// promoted as a whole (no saturation columns), a target with an empty
    /// band scores 0, and equal operations are merged.
    #[test]
    fn avx2_port_rules() {
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap();
        let mut next = rng(0x3c6e_f372_fe94_f82b);
        let query: Vec<Letter> = (0..300).map(|_| (next() % 20) as Letter).collect();
        let subject = query[100..130].to_vec();
        let target = TraceTarget {
            subject: &subject,
            d_begin: -(subject.len() as i32 - 1),
            d_end: query.len() as i32,
            matrix: None,
            matrix_scale: 1,
        };
        let args = Args { query: &query, targets: &[target], matrix: &matrix, cbs: &[], semi_global: false };
        for level in test_levels() {
            let avx2 = trace_at::<i8>(level, Rules::Avx2Port, args);
            assert_eq!(avx2.overflow_mask, 1);
            assert_eq!(avx2.saturation_columns, None);
            let lane128 = trace_at::<i8>(level, Rules::Lane128, args);
            assert_eq!(lane128.overflow_mask, 0);
            assert_eq!((lane128.results[0].query_begin, lane128.results[0].query_end), (100, 130));
            assert_eq!(lane128.results[0].operations, vec![(EditOperation::Match, 1); 30]);
            let word = trace_at::<i16>(level, Rules::Avx2Port, args);
            assert_eq!(word.overflow_mask, 0);
            assert_eq!(word.results[0].operations, [(EditOperation::Match, 30)]);
            assert_eq!(summary(&word.results[0]), summary(&lane128.results[0]));

            let empty = TraceTarget { d_begin: 5, d_end: 5, ..target };
            let args = Args { targets: &[empty, target], ..args };
            let word = trace_at::<i16>(level, Rules::Avx2Port, args);
            assert_eq!(word.overflow_mask, 0);
            assert_eq!(word.results[0].score, 0);
            assert_eq!(word.results[1].operations, [(EditOperation::Match, 30)]);
        }
    }

    #[test]
    fn dispatched_overflow_and_ties() {
        if !available() {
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
        assert_eq!(summary(&word.results[0]), summary(&expected));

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

    /// The round 9 score kernels before row vectorization, lane by lane in
    /// `i32` with the tier's saturation: scalar per-row masks, bias and
    /// overflow scan. The kernels must return exactly the same scores and
    /// overflow masks.
    fn reference_scores(
        query: &[Letter],
        targets: &[TraceTarget<'_>],
        matrix: &ScoreMatrix,
        cbs: &[i8],
        semi: bool,
        byte: bool,
    ) -> NarrowScores {
        let (lo, hi, gap_limit) = if byte { (-128, 127, 63) } else { (-32768, 32767, 16_000) };
        let sat = |x: i32| x.clamp(lo, hi);
        let (band, i0, starts, offsets, cols) = geometry(query.len(), targets);
        let delta = if semi { 0 } else { lo };
        let n = targets.len();
        let mut ph = vec![[delta; 32]; band];
        let mut ch = ph.clone();
        let mut pe = vec![[delta; 32]; band + 1];
        let mut ce = pe.clone();
        let mut best = [delta; 32];
        let mut overflow = 0u32;
        let mut go = vec![0; n];
        let mut ge = vec![0; n];
        for lane in 0..n {
            let scale = targets[lane].matrix_scale.max(1);
            let xgo = (matrix.gap_open() + matrix.gap_extend()).saturating_mul(scale);
            let xge = matrix.gap_extend().saturating_mul(scale);
            if !(0..=gap_limit).contains(&xgo) || !(0..=gap_limit).contains(&xge) {
                overflow |= 1 << lane;
            }
            go[lane] = xgo.clamp(0, gap_limit);
            ge[lane] = xge.clamp(0, gap_limit);
        }
        for col in 0..cols {
            let (r_lo, r_hi) = live_rows(i0, col, query.len(), band);
            clear_rows(&mut ch, &mut ce, r_lo, r_hi, [delta; 32], [delta; 32]);
            let mut vertical = [delta; 32];
            for r in r_lo..r_hi {
                let qpos = (i0 + col as i32 + r as i32) as usize;
                for lane in 0..n {
                    let t = &targets[lane];
                    let p = starts[lane] + col as i32;
                    let live = p >= 0 && p < t.subject.len() as i32 && r >= offsets[lane];
                    if !live {
                        ch[r][lane] = delta;
                        ce[r][lane] = delta;
                        vertical[lane] = delta;
                        continue;
                    }
                    let sl = (t.subject[p as usize] & LETTER_MASK) as usize;
                    let ql = (query[qpos] & LETTER_MASK) as usize;
                    let mut subst = i32::from(raw_score(t, matrix, sl, ql));
                    if t.matrix.is_none() && !cbs.is_empty() {
                        subst += i32::from(cbs[qpos]);
                        if sat(subst) != subst {
                            overflow |= 1 << lane;
                        }
                        subst = sat(subst);
                    }
                    let diag = sat(ph[r][lane] + subst);
                    let horizontal = pe[r + 1][lane];
                    let mut h = diag.max(horizontal).max(vertical[lane]);
                    if !semi {
                        h = h.max(delta);
                    }
                    let open = sat(h - go[lane]);
                    ch[r][lane] = h;
                    ce[r][lane] = sat(horizontal - ge[lane]).max(open);
                    vertical[lane] = sat(vertical[lane] - ge[lane]).max(open);
                    best[lane] = best[lane].max(h);
                    if h == hi {
                        overflow |= 1 << lane;
                    }
                }
            }
            std::mem::swap(&mut ph, &mut ch);
            std::mem::swap(&mut pe, &mut ce);
        }
        NarrowScores {
            scores: best[..n].iter().map(|&x| x - delta).collect(),
            overflow_mask: overflow,
        }
    }

    #[test]
    fn score_tiers_match_scalar_reference_at_every_level() {
        let mut next = rng(0x2545_f491_4f6c_dd1d);
        let levels = test_levels();
        for case in 0..240 {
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
                (0..qlen).map(|_| ((next() % (2 * span as u32 + 1)) as i32 - span) as i8).collect()
            };
            let matrices: Vec<TargetMatrix> = (0..4)
                .map(|_| {
                    let hi = 1 + (next() % 127) as i32;
                    TargetMatrix::new(
                        (0..1024).map(|_| ((next() % (hi as u32 + 9)) as i32 - 8) as i8).collect(),
                        -8,
                        hi,
                    )
                })
                .collect();
            let subjects: Vec<Vec<Letter>> = (0..32)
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
                for &level in &levels {
                    for lanes in [1usize, 5, level.byte_lanes() / 2, level.byte_lanes()] {
                        let t = &targets[..lanes];
                        let args = Args { query: &query, targets: t, matrix: &matrix, cbs: &cbs, semi_global: semi };
                        let want = reference_scores(&query, t, &matrix, &cbs, semi, true);
                        assert_eq!(score_at::<i8>(level, args), want, "i8 case {case} semi {semi} lanes {lanes} {level:?}");
                        if lanes <= level.byte_lanes() / 2 {
                            let want = reference_scores(&query, t, &matrix, &cbs, semi, false);
                            assert_eq!(score_at::<i16>(level, args), want, "i16 case {case} semi {semi} lanes {lanes} {level:?}");
                        }
                    }
                }
            }
        }
    }
}
