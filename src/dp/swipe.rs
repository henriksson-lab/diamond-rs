//! Scalar SWIPE wrapper pieces.
//!
//! This module ports the bottom-up, non-SIMD parts of
//! `diamond/src/dp/dp.h` and `diamond/src/dp/swipe/swipe_wrapper.cpp`: target
//! containers, value flags, bin selection, target sorting, and the sequential
//! banded swipe flow. The C++ implementation dispatches to score-vector SIMD
//! kernels; this Rust path evaluates each target with the same diagonal band
//! semantics in scalar code.

use crate::align::hsp::Hsp;
use crate::basic::packed_transcript::EditOperation;
use crate::basic::statistics::{StatValue, Statistics};
use crate::basic::translate::{Frame, TranslatedPosition};
use crate::basic::value::{Letter, LETTER_MASK};
use crate::data::sequence_set::SequenceSet;
use crate::dp::smith_waterman::SwResult;
use crate::stats;
use crate::stats::cbs::TargetMatrix;
use crate::stats::score_matrix::ScoreMatrix;
use crate::util::geo;
use crate::util::interval::Interval;
use rayon::prelude::*;
use std::cell::RefCell;
use std::sync::atomic::AtomicU64;
use std::sync::{Arc, Mutex};

#[path = "swipe/banded_3frame_swipe.rs"]
pub mod banded_3frame_swipe;
use std::time::Instant;

#[path = "swipe/anchored_wrapper.rs"]
pub mod anchored_wrapper;

#[path = "swipe/swipe_wrapper.rs"]
pub mod swipe_wrapper;

#[path = "swipe/simd_score.rs"]
pub(crate) mod simd_score;

#[path = "swipe/simd_score8.rs"]
pub(crate) mod simd_score8;

#[path = "swipe/simd_score8_portable.rs"]
pub(crate) mod simd_score8_portable;

#[path = "swipe/simd_score_portable.rs"]
pub(crate) mod simd_score_portable;

#[path = "swipe/simd_endpoint.rs"]
pub(crate) mod simd_endpoint;

#[path = "swipe/simd_adjusted_narrow.rs"]
mod simd_adjusted_narrow;

#[path = "swipe/simd_trace.rs"]
pub(crate) mod simd_trace;

#[path = "swipe/simd_trace_narrow.rs"]
mod simd_trace_narrow;
#[cfg(target_arch = "x86_64")]
mod simd_trace_upstream;

#[path = "swipe/simd_trace_narrow_portable.rs"]
mod simd_trace_narrow_portable;

#[path = "swipe/simd_trace_portable.rs"]
pub(crate) mod simd_trace_portable;

#[path = "swipe/stat_full.rs"]
mod stat_full;

pub use swipe_wrapper::{
    DispatchCell, DispatchConfig, IdMaskKind, RowCounterKind, SwipeRuntimeConfig,
};

pub const BINS: usize = 6;
pub const SCORE_BINS: usize = 3;
pub const ALGO_BINS: usize = 2;
pub const BLANK_TARGET: i64 = i64::MAX;
pub const MIN_LETTERS: i32 = 3;
const DEFAULT_SWIPE_TASK_SIZE: i64 = 100_000_000;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Flags(pub u8);

impl Flags {
    pub const NONE: Flags = Flags(0);
    pub const PARALLEL: Flags = Flags(1);
    pub const FULL_MATRIX: Flags = Flags(2);
    pub const SEMI_GLOBAL: Flags = Flags(4);

    pub fn any(self, rhs: Flags) -> bool {
        self.0 & rhs.0 != 0
    }
}

impl std::ops::BitOr for Flags {
    type Output = Flags;

    fn bitor(self, rhs: Flags) -> Flags {
        Flags(self.0 | rhs.0)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct HspValues(pub u32);

impl HspValues {
    pub const NONE: HspValues = HspValues(0);
    pub const TRANSCRIPT: HspValues = HspValues(1);
    pub const QUERY_START: HspValues = HspValues(1 << 1);
    pub const QUERY_END: HspValues = HspValues(1 << 2);
    pub const TARGET_START: HspValues = HspValues(1 << 3);
    pub const TARGET_END: HspValues = HspValues(1 << 4);
    pub const IDENT: HspValues = HspValues(1 << 5);
    pub const LENGTH: HspValues = HspValues(1 << 6);
    pub const MISMATCHES: HspValues = HspValues(1 << 7);
    pub const GAP_OPENINGS: HspValues = HspValues(1 << 8);
    pub const GAPS: HspValues = HspValues(Self::IDENT.0 | Self::LENGTH.0 | Self::MISMATCHES.0);
    pub const QUERY_COORDS: HspValues = HspValues(Self::QUERY_START.0 | Self::QUERY_END.0);
    pub const TARGET_COORDS: HspValues = HspValues(Self::TARGET_START.0 | Self::TARGET_END.0);
    pub const COORDS: HspValues = HspValues(Self::QUERY_COORDS.0 | Self::TARGET_COORDS.0);

    pub fn any(self, rhs: HspValues) -> bool {
        self.0 & rhs.0 != 0
    }

    pub fn only(self, rhs: HspValues) -> bool {
        self.0 & !rhs.0 == 0
    }

    pub fn all(self, rhs: HspValues) -> bool {
        self.0 & rhs.0 == rhs.0
    }
}

impl std::ops::BitOr for HspValues {
    type Output = HspValues;

    fn bitor(self, rhs: HspValues) -> HspValues {
        HspValues(self.0 | rhs.0)
    }
}

pub fn have_coords(v: HspValues) -> bool {
    v.any(HspValues::TRANSCRIPT) || v.all(HspValues::QUERY_COORDS | HspValues::TARGET_COORDS)
}

const NO_TRACEBACK: HspValues = HspValues(
    HspValues::COORDS.0
        | HspValues::IDENT.0
        | HspValues::LENGTH.0
        | HspValues::MISMATCHES.0
        | HspValues::GAP_OPENINGS.0,
);

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct CarryOver {
    pub i1: i32,
    pub j1: i32,
    pub ident: i32,
    pub len: i32,
    /// Semi-global only: the forward pass's reported score, which the
    /// reversed (start coordinate) pass keeps; 0 = report the reversed score.
    pub score: i32,
}

impl CarryOver {
    pub fn new(i1: i32, j1: i32, ident: i32, len: i32) -> Self {
        CarryOver {
            i1,
            j1,
            ident,
            len,
            score: 0,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Anchor {
    pub query_begin: i32,
    pub query_end: i32,
    pub subject_begin: i32,
    pub subject_end: i32,
    pub d_min_left: i32,
    pub d_max_left: i32,
    pub d_min_right: i32,
    pub d_max_right: i32,
    pub prefix_score: i32,
    pub score: i32,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DpTarget {
    /// Immutable target sequence shared across bins and alignment rounds.
    pub seq: Arc<[Letter]>,
    pub d_begin: i32,
    pub d_end: i32,
    pub cols: i32,
    pub true_target_len: i32,
    pub target_idx: i64,
    pub carry_over: CarryOver,
    pub anchor: Anchor,
    pub matrix: Option<Arc<TargetMatrix>>,
    pub matrix_scale: i32,
}

impl Default for DpTarget {
    fn default() -> Self {
        DpTarget {
            seq: Arc::from([]),
            d_begin: 0,
            d_end: 0,
            cols: 0,
            true_target_len: 0,
            target_idx: BLANK_TARGET,
            carry_over: CarryOver::default(),
            anchor: Anchor::default(),
            matrix: None,
            matrix_scale: 1,
        }
    }
}

impl DpTarget {
    pub fn banded_cols(qlen: i32, tlen: i32, d_begin: i32, d_end: i32) -> i32 {
        let pos = (d_end - 1).max(0) - (d_end - 1);
        let d0 = d_begin;
        let j1 = (qlen - 1 - d0).min(tlen - 1) + 1;
        j1 - pos
    }

    pub fn new<S>(
        seq: S,
        true_target_len: i32,
        d_begin: i32,
        d_end: i32,
        target_idx: i64,
        qlen: i32,
        carry_over: CarryOver,
        anchor: Anchor,
    ) -> Self
    where
        S: Into<Arc<[Letter]>>,
    {
        let seq = seq.into();
        let cols = Self::banded_cols(qlen, seq.len() as i32, d_begin, d_end);
        DpTarget {
            true_target_len,
            d_begin,
            d_end,
            cols,
            target_idx,
            carry_over,
            anchor,
            matrix: None,
            matrix_scale: 1,
            seq,
        }
    }

    pub fn full<S>(seq: S, true_target_len: i32, target_idx: i64, carry_over: CarryOver) -> Self
    where
        S: Into<Arc<[Letter]>>,
    {
        DpTarget {
            true_target_len,
            target_idx,
            carry_over,
            seq: seq.into(),
            ..Default::default()
        }
    }

    pub fn with_matrix(mut self, matrix: Arc<TargetMatrix>, matrix_scale: i32) -> Self {
        self.matrix = Some(matrix);
        self.matrix_scale = matrix_scale;
        self
    }

    pub fn left_i1(&self) -> i32 {
        (self.d_end - 1).max(0)
    }

    pub fn band(&self) -> i32 {
        self.d_end - self.d_begin
    }

    pub fn blank(&self) -> bool {
        self.target_idx == BLANK_TARGET
    }

    pub fn adjusted_matrix(&self) -> bool {
        self.matrix.is_some()
    }

    pub fn matrix_scale(&self) -> i32 {
        if self.adjusted_matrix() {
            self.matrix_scale
        } else {
            1
        }
    }

    pub fn cells(&self, flags: Flags, qlen: i32) -> i64 {
        if flags.any(Flags::FULL_MATRIX) {
            self.seq.len() as i64 * qlen as i64
        } else {
            self.band() as i64 * self.cols as i64
        }
    }

    pub fn extend_right(&self, qlen: i32) -> bool {
        (qlen - self.anchor.query_end).min(self.seq.len() as i32 - self.anchor.subject_end)
            >= MIN_LETTERS
    }

    pub fn extend_left(&self) -> bool {
        self.anchor.query_begin.min(self.anchor.subject_begin) >= MIN_LETTERS
    }
}

#[derive(Debug, Clone, Default)]
pub struct TargetVec {
    targets: Vec<DpTarget>,
    max_len: i32,
}

impl TargetVec {
    pub fn begin(&self) -> std::slice::Iter<'_, DpTarget> {
        self.targets.iter()
    }

    pub fn end(&self) -> std::slice::Iter<'_, DpTarget> {
        self.targets[self.targets.len()..].iter()
    }

    pub fn as_slice(&self) -> &[DpTarget] {
        &self.targets
    }

    pub fn as_mut_slice(&mut self) -> &mut [DpTarget] {
        &mut self.targets
    }

    pub fn front(&self) -> Option<&DpTarget> {
        self.targets.first()
    }

    pub fn back(&self) -> Option<&DpTarget> {
        self.targets.last()
    }

    pub fn size(&self) -> i64 {
        self.targets.len() as i64
    }

    pub fn reserve(&mut self, size: i64) {
        self.targets.reserve(size.max(0) as usize);
    }

    pub fn push_back(&mut self, target: DpTarget) {
        self.max_len = self.max_len.max(target.seq.len() as i32);
        self.targets.push(target);
    }

    pub fn push_back_vec(&mut self, targets: &TargetVec) {
        self.max_len = self.max_len.max(targets.max_len);
        self.targets.extend_from_slice(&targets.targets);
    }

    pub fn empty(&self) -> bool {
        self.targets.is_empty()
    }

    pub fn clear(&mut self) {
        self.targets.clear();
        self.max_len = 0;
    }

    pub fn max_len(&self) -> i32 {
        self.max_len
    }
}

impl std::ops::Index<usize> for TargetVec {
    type Output = DpTarget;

    fn index(&self, index: usize) -> &Self::Output {
        &self.targets[index]
    }
}

impl std::ops::IndexMut<usize> for TargetVec {
    fn index_mut(&mut self, index: usize) -> &mut Self::Output {
        &mut self.targets[index]
    }
}

pub type Targets = [TargetVec; BINS];

pub fn targets() -> Targets {
    std::array::from_fn(|_| TargetVec::default())
}

/// Shared failure channel for one query's DP calls and cloned reverse passes.
/// Equality compares channel identity, not its transient failure contents.
#[derive(Clone, Debug, Default)]
pub struct SwipeError(Arc<Mutex<Option<String>>>);

impl PartialEq for SwipeError {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.0, &other.0)
    }
}

impl SwipeError {
    pub fn record(&self, error: String) {
        let mut slot = self.0.lock().unwrap();
        if slot.is_none() {
            *slot = Some(error);
        }
    }

    pub fn take(&self) -> Option<String> {
        self.0.lock().unwrap().take()
    }
}

/// Owned real inputs for child tasks on the existing Source ThreadPool.
/// Sequence buffers and the scoring matrix are shared, never copied per range.
#[derive(Clone)]
pub struct SwipeTaskPool {
    pool: crate::util::parallel::ThreadPool,
    query: Arc<[Letter]>,
    matrix: Arc<ScoreMatrix>,
    composition_bias: Option<Arc<[i8]>>,
}
impl SwipeTaskPool {
    pub fn new(
        pool: crate::util::parallel::ThreadPool,
        query: Arc<[Letter]>,
        matrix: Arc<ScoreMatrix>,
    ) -> Self {
        Self {
            pool,
            query,
            matrix,
            composition_bias: None,
        }
    }
    pub fn with_composition_bias(mut self, bias: Arc<[i8]>) -> Self {
        self.composition_bias = Some(bias);
        self
    }
    fn reversed(&self, query: Arc<[Letter]>, bias: Option<Arc<[i8]>>) -> Self {
        Self {
            pool: self.pool.clone(),
            query,
            matrix: Arc::clone(&self.matrix),
            composition_bias: bias,
        }
    }
}

// Snapshot every nonborrowed Params field. The borrowed fields are supplied
// from actual Arc owners inside each task, so queued closures require neither
// fabricated static references nor unsafe lifetime extension.
#[derive(Clone)]
struct SwipeTaskSettings {
    frame: i32,
    query_source_len: i32,
    query_translated: bool,
    flags: Flags,
    reverse_targets: bool,
    target_max_len: i32,
    swipe_bin: i32,
    v: HspValues,
    band_bin: i32,
    col_bin: i32,
    cutoff_score_8bit: i32,
    max_swipe_dp: i64,
    swipe_task_size: i64,
    threads_align: u32,
    target_parallel_verbosity: u32,
    error_sink: Option<SwipeError>,
    rayon_task_pool: bool,
    transcript_len_estimate: f64,
    approx_backtrace: bool,
    max_evalue: f64,
    min_bit_score: f64,
    query_cover: f64,
    subject_cover: f64,
    query_or_target_cover: f64,
    approx_min_id: f64,
    cbs_matrix_scale: i32,
    statistics: Option<Arc<Mutex<Statistics>>>,
}
struct OwnedSwipeParams {
    inputs: SwipeTaskPool,
    query_id: Option<Arc<str>>,
    query_id_bytes: Option<Arc<[u8]>>,
    settings: SwipeTaskSettings,
}
impl OwnedSwipeParams {
    fn new(params: &Params<'_>, inputs: &SwipeTaskPool) -> Result<Self, String> {
        let bias_matches = match (params.composition_bias, inputs.composition_bias.as_deref()) {
            (None, None) => true,
            (Some(a), Some(b)) => std::ptr::eq(a, b),
            _ => false,
        };
        if !std::ptr::eq(params.query, inputs.query.as_ref())
            || !std::ptr::eq(params.score_matrix, inputs.matrix.as_ref())
            || !bias_matches
        {
            return Err(
                "DP child tasks require their actual query, matrix and bias owners.".into(),
            );
        }
        Ok(Self {
            inputs: inputs.clone(),
            query_id: params.query_id.map(Arc::from),
            query_id_bytes: params.query_id_bytes.map(Arc::from),
            settings: SwipeTaskSettings {
                frame: params.frame,
                query_source_len: params.query_source_len,
                query_translated: params.query_translated,
                flags: params.flags,
                reverse_targets: params.reverse_targets,
                target_max_len: params.target_max_len,
                swipe_bin: params.swipe_bin,
                v: params.v,
                band_bin: params.band_bin,
                col_bin: params.col_bin,
                cutoff_score_8bit: params.cutoff_score_8bit,
                max_swipe_dp: params.max_swipe_dp,
                swipe_task_size: params.swipe_task_size,
                threads_align: params.threads_align,
                target_parallel_verbosity: params.target_parallel_verbosity,
                error_sink: params.error_sink.clone(),
                rayon_task_pool: params.rayon_task_pool,
                transcript_len_estimate: params.transcript_len_estimate,
                approx_backtrace: params.approx_backtrace,
                max_evalue: params.max_evalue,
                min_bit_score: params.min_bit_score,
                query_cover: params.query_cover,
                subject_cover: params.subject_cover,
                query_or_target_cover: params.query_or_target_cover,
                approx_min_id: params.approx_min_id,
                cbs_matrix_scale: params.cbs_matrix_scale,
                statistics: params.statistics.clone(),
            },
        })
    }
    fn params(&self) -> Params<'_> {
        Params {
            query: &self.inputs.query,
            query_id: self.query_id.as_deref(),
            query_id_bytes: self.query_id_bytes.as_deref(),
            composition_bias: self.inputs.composition_bias.as_deref(),
            score_matrix: &self.inputs.matrix,
            task_pool: Some(self.inputs.clone()),
            frame: self.settings.frame,
            query_source_len: self.settings.query_source_len,
            query_translated: self.settings.query_translated,
            flags: self.settings.flags,
            reverse_targets: self.settings.reverse_targets,
            target_max_len: self.settings.target_max_len,
            swipe_bin: self.settings.swipe_bin,
            v: self.settings.v,
            band_bin: self.settings.band_bin,
            col_bin: self.settings.col_bin,
            cutoff_score_8bit: self.settings.cutoff_score_8bit,
            max_swipe_dp: self.settings.max_swipe_dp,
            swipe_task_size: self.settings.swipe_task_size,
            threads_align: self.settings.threads_align,
            target_parallel_verbosity: self.settings.target_parallel_verbosity,
            error_sink: self.settings.error_sink.clone(),
            rayon_task_pool: self.settings.rayon_task_pool,
            transcript_len_estimate: self.settings.transcript_len_estimate,
            approx_backtrace: self.settings.approx_backtrace,
            max_evalue: self.settings.max_evalue,
            min_bit_score: self.settings.min_bit_score,
            query_cover: self.settings.query_cover,
            subject_cover: self.settings.subject_cover,
            query_or_target_cover: self.settings.query_or_target_cover,
            approx_min_id: self.settings.approx_min_id,
            cbs_matrix_scale: self.settings.cbs_matrix_scale,
            statistics: self.settings.statistics.clone(),
        }
    }
}

#[derive(Clone)]
pub struct Params<'a> {
    pub query: &'a [Letter],
    /// Legacy checked UTF-8 diagnostic label. Byte callers use query_id_bytes.
    pub query_id: Option<&'a str>,
    /// Source diagnostic label, retained as bytes without a duplicate String.
    pub query_id_bytes: Option<&'a [u8]>,
    pub frame: i32,
    pub query_source_len: i32,
    /// Whether query coordinates are amino-acid positions translated from a
    /// nucleotide source. C++ obtains this from `align_mode`; keeping it on
    /// the per-search parameters prevents blastp coordinates from being
    /// multiplied by three when constructing `query_source_range`.
    pub query_translated: bool,
    pub composition_bias: Option<&'a [i8]>,
    pub flags: Flags,
    pub reverse_targets: bool,
    pub target_max_len: i32,
    pub swipe_bin: i32,
    pub v: HspValues,
    pub score_matrix: &'a ScoreMatrix,
    pub band_bin: i32,
    pub col_bin: i32,
    pub cutoff_score_8bit: i32,
    pub max_swipe_dp: i64,
    pub swipe_task_size: i64,
    pub threads_align: u32,
    pub target_parallel_verbosity: u32,
    pub error_sink: Option<SwipeError>,
    /// Source's actual parent ThreadPool, with owned input lifetimes.
    pub task_pool: Option<SwipeTaskPool>,
    /// Explicit adaptation for callers executing on their Source-equivalent
    /// Rayon pool. Ambient/global Rayon availability alone is not a pool.
    pub rayon_task_pool: bool,
    pub transcript_len_estimate: f64,
    pub approx_backtrace: bool,
    pub max_evalue: f64,
    /// A nonzero bit-score threshold overrides the E-value cutoff.
    pub min_bit_score: f64,
    pub query_cover: f64,
    pub subject_cover: f64,
    pub query_or_target_cover: f64,
    pub approx_min_id: f64,
    pub cbs_matrix_scale: i32,
    /// Shared sink mirroring C++ `DP::Params::stat`. `Arc<Mutex<_>>` keeps
    /// cloned reverse-pass parameters on the same accumulator.
    pub statistics: Option<Arc<Mutex<Statistics>>>,
}

impl<'a> Params<'a> {
    pub fn new(query: &'a [Letter], score_matrix: &'a ScoreMatrix) -> Self {
        Params {
            query,
            query_id: None,
            query_id_bytes: None,
            frame: 0,
            query_source_len: query.len() as i32,
            query_translated: false,
            composition_bias: None,
            flags: Flags::NONE,
            reverse_targets: false,
            target_max_len: 0,
            swipe_bin: 0,
            v: HspValues::COORDS,
            score_matrix,
            band_bin: 24,
            col_bin: 400,
            cutoff_score_8bit: i8::MAX as i32,
            max_swipe_dp: 1_000_000,
            swipe_task_size: DEFAULT_SWIPE_TASK_SIZE,
            threads_align: 0,
            target_parallel_verbosity: u32::MAX,
            error_sink: None,
            task_pool: None,
            rayon_task_pool: false,
            transcript_len_estimate: 1.0,
            approx_backtrace: false,
            max_evalue: f64::MAX,
            min_bit_score: 0.0,
            query_cover: 0.0,
            subject_cover: 0.0,
            query_or_target_cover: 0.0,
            approx_min_id: 0.0,
            cbs_matrix_scale: 1,
            statistics: None,
        }
    }

    pub fn inc_stat(&self, value: StatValue, count: i64) {
        if let Some(statistics) = &self.statistics {
            statistics.lock().unwrap().inc(value, count);
        }
    }
}

pub fn sort(targets: &mut [DpTarget], band_bin: i32, col_bin: i32) {
    targets.sort_by(|a, b| {
        let i = a.left_i1();
        let j = b.left_i1();
        let b1 = a.band();
        let b2 = b.band();
        let bin_b1 = b1 / band_bin;
        let bin_b2 = b2 / band_bin;
        let t1 = a.cols;
        let t2 = b.cols;
        let bin_t1 = t1 / col_bin;
        let bin_t2 = t2 / col_bin;
        bin_b1
            .cmp(&bin_b2)
            .then_with(|| bin_t1.cmp(&bin_t2))
            .then_with(|| i.cmp(&j))
    });
}

pub fn bin_score(x: i32) -> usize {
    if x < u8::MAX as i32 {
        0
    } else if x < u16::MAX as i32 {
        1
    } else {
        2
    }
}

pub fn bin(
    v: HspValues,
    query_len: i32,
    score: i32,
    ungapped_score: i32,
    dp_size: i64,
    score_width: usize,
    mismatch_est: i32,
    cutoff_score_8bit: i32,
    max_swipe_dp: i64,
    approx_backtrace: bool,
) -> usize {
    let mut b = 0usize;
    b = b.max(bin_score(score));
    if ungapped_score > cutoff_score_8bit {
        b = b.max(1);
    }
    b = b.max(score_width);
    b = b.max(bin_score(mismatch_est));
    if v != HspValues::NONE {
        b = b.max(bin_score(query_len));
        if dp_size > max_swipe_dp {
            if v.only(NO_TRACEBACK) {
                b += SCORE_BINS;
            } else {
                b = 2;
            }
        } else if v.only(HspValues::COORDS) && !approx_backtrace {
            b += SCORE_BINS;
        }
    }
    b
}

pub fn matrix_size(query_len: i32, targets: &[DpTarget], flags: Flags, channels: i64) -> i64 {
    let mut s = 0i64;
    for target in targets {
        let cols = if flags.any(Flags::FULL_MATRIX) {
            target.seq.len() as i32
        } else {
            target.cols
        };
        let rows = if flags.any(Flags::FULL_MATRIX) {
            query_len
        } else {
            target.d_end - target.d_begin
        };
        let size = rows as i64 * cols as i64 * channels / 2;
        s = s.max(size);
    }
    s
}

pub fn reversed(v: HspValues) -> bool {
    v.only(NO_TRACEBACK)
        && v.any(
            HspValues::QUERY_START
                | HspValues::TARGET_START
                | HspValues::MISMATCHES
                | HspValues::GAP_OPENINGS,
        )
}

pub fn mismatch_est(query_len: i32, target_len: i32, aln_len: i32, v: HspValues) -> i32 {
    if !v.any(HspValues::MISMATCHES) {
        return 0;
    }
    let m = query_len.min(target_len);
    if aln_len > 0 {
        aln_len.min(m)
    } else {
        m
    }
}

/// Banded score-only batch through the 128-bit pair endpoint kernels, on
/// hosts where they replace the portable score kernels
/// (`simd_endpoint::banded_pair_native`). `None` leaves the batch to the
/// portable kernel: other hosts, zero-width lanes, or (word tier) a band
/// wider than the tier's row counter. `WIDE` selects the word tier (at most
/// 16 lanes), else the byte tier (at most 32 lanes).
///
/// The score-only kernels keep no row counter, so the byte tier also takes
/// bands wider than 255 (round 17, BP-2), but only where the portable byte
/// kernel would have run (at most 16 lanes, gap penalties within its 0..=63
/// range); otherwise those batches keep their previous route (portable, or
/// the scalar fallback).
fn banded_score_pair<const WIDE: bool>(
    query: &[Letter],
    lanes: &[simd_score::ScoreTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    scratch: &mut simd_endpoint::EndpointScratch,
) -> Option<([i32; 32], u32)> {
    if lanes.is_empty()
        || lanes.len() > if WIDE { 16 } else { 32 }
        || !simd_endpoint::banded_pair_native()
    {
        return None;
    }
    // The endpoint dispatcher's row-counter limit (signed without the
    // local score shift); wider bands stay on the portable kernels.
    let max_band = match (WIDE, semi_global) {
        (true, false) => u16::MAX as i32,
        (true, true) => i16::MAX as i32,
        (false, false) => u8::MAX as i32,
        (false, true) => i8::MAX as i32,
    };
    let mut targets = [simd_trace::TraceTarget {
        subject: &[],
        d_begin: 0,
        d_end: 0,
        matrix: None,
        matrix_scale: 1,
    }; 32];
    let portable_wide_ok = !WIDE
        && lanes.len() <= 16
        && matches!(
            matrix.gap_open().checked_add(matrix.gap_extend()),
            Some(go) if (0..=63).contains(&go)
        )
        && (0..=63).contains(&matrix.gap_extend());
    for (target, lane) in targets.iter_mut().zip(lanes) {
        if lane.d_end <= lane.d_begin
            || (lane.d_end - lane.d_begin > max_band && !portable_wide_ok)
        {
            return None;
        }
        target.subject = lane.subject;
        target.d_begin = lane.d_begin;
        target.d_end = lane.d_end;
    }
    let targets = &targets[..lanes.len()];
    let batch = simd_endpoint::banded_score_batch_pair(
        query,
        targets,
        matrix,
        cbs,
        semi_global,
        WIDE,
        scratch,
    )?;
    let mut scores = [0i32; 32];
    for (score, endpoint) in scores.iter_mut().zip(&batch.endpoints[..lanes.len()]) {
        *score = endpoint.score;
    }
    Some((scores, batch.overflow_mask))
}

fn score_only_hsp(
    target: &DpTarget,
    sw_score: i32,
    d_begin: i32,
    d_end: i32,
    p: &Params<'_>,
) -> Option<Hsp> {
    if sw_score <= 0 {
        return None;
    }
    let score = if target.adjusted_matrix() {
        sw_score
    } else {
        sw_score * p.cbs_matrix_scale
    };
    let evalue = p
        .score_matrix
        .evalue(score, p.query.len() as u32, target.true_target_len as u32);
    if !p
        .score_matrix
        .report_cutoff(score, evalue, p.min_bit_score, p.max_evalue)
    {
        return None;
    }
    let mut hsp = Hsp::new();
    hsp.score = score;
    hsp.bit_score = p.score_matrix.bitscore(score as f64);
    hsp.corrected_bit_score = p.score_matrix.bitscore_corrected(
        score,
        p.query.len() as u32,
        target.true_target_len as u32,
    );
    hsp.evalue = evalue;
    hsp.frame = p.frame;
    if !p.flags.any(Flags::FULL_MATRIX) {
        hsp.d_begin = d_begin;
        hsp.d_end = d_end;
    }
    hsp.swipe_target = target.target_idx as i32;
    hsp.swipe_bin = p.swipe_bin;
    Some(hsp)
}

fn traceback_hsp(
    target: &DpTarget,
    target_seq: &[Letter],
    d_begin: i32,
    d_end: i32,
    sw: SwResult,
    p: &Params<'_>,
) -> Option<Hsp> {
    // Semi-global reversed (start coordinate) pass: keep the forward score,
    // as in `endpoint_hsp`.
    let forward_score = target.carry_over.score;
    if sw.score <= 0 && forward_score <= 0 {
        return None;
    }
    let score = if forward_score > 0 {
        forward_score
    } else if target.adjusted_matrix() {
        sw.score
    } else {
        sw.score * p.cbs_matrix_scale
    };
    let evalue = p
        .score_matrix
        .evalue(score, p.query.len() as u32, target.true_target_len as u32);
    if !p
        .score_matrix
        .report_cutoff(score, evalue, p.min_bit_score, p.max_evalue)
    {
        return None;
    }
    let mut hsp = Hsp::new();
    // Source reserves from the unscaled DP score before constructing edits.
    hsp.transcript
        .reserve((sw.score as f64 * p.transcript_len_estimate) as usize);
    hsp.backtraced = true;
    hsp.score = score;
    hsp.bit_score = p.score_matrix.bitscore(score as f64);
    hsp.corrected_bit_score = p.score_matrix.bitscore_corrected(
        score,
        p.query.len() as u32,
        target.true_target_len as u32,
    );
    hsp.evalue = evalue;
    hsp.frame = p.frame;
    if target.carry_over.i1 == 0 {
        // C++ round 0 uses a plain score cell unless identity/length values
        // were requested.  Its forward HSP also carries only the end
        // coordinates; the begin coordinates are determined by the reversed
        // pass.  Preserving both details is significant for COORDS-only edge
        // output, where nonzero carry-over stats change the reversed DP.
        if p.v
            .any(HspValues::IDENT | HspValues::LENGTH | HspValues::TRANSCRIPT)
        {
            hsp.length = sw.length;
            hsp.identities = sw.identities;
        }
    } else {
        hsp.length = target.carry_over.len;
        hsp.identities = target.carry_over.ident;
    }
    if p.v
        .any(HspValues::MISMATCHES | HspValues::GAP_OPENINGS | HspValues::TRANSCRIPT)
    {
        hsp.mismatches = sw.mismatches;
        hsp.gap_openings = sw.gap_openings;
    }
    hsp.gaps = hsp.length - hsp.identities - hsp.mismatches;
    if target.carry_over.i1 == 0 {
        hsp.query_range = Interval::new(sw.query_begin, sw.query_end);
        hsp.subject_range = Interval::new(sw.subject_begin, sw.subject_end);
        hsp.d_begin = d_begin;
        hsp.d_end = d_end;
    } else {
        let qlen = p.query.len() as i32;
        let tlen = target.seq.len() as i32;
        hsp.query_range = Interval::new(qlen - sw.query_end, target.carry_over.i1);
        hsp.subject_range = Interval::new(tlen - sw.subject_end, target.carry_over.j1);
        hsp.d_begin = -target.d_end + qlen - tlen + 1;
        hsp.d_end = -target.d_begin + qlen - tlen + 1;
    }
    if p.flags.any(Flags::FULL_MATRIX) {
        // full_swipe.h leaves these constructor defaults untouched. Giving
        // a full-matrix alternative the synthetic full diagonal range makes
        // it outrank an equal-scoring banded HSP during inner culling.
        hsp.d_begin = 0;
        hsp.d_end = 0;
    }
    hsp.query_source_range = TranslatedPosition::absolute_interval(
        TranslatedPosition::new(hsp.query_range.begin, Frame::from_index(p.frame)),
        TranslatedPosition::new(hsp.query_range.end, Frame::from_index(p.frame)),
        p.query_source_len,
        p.query_translated,
    );
    hsp.subject_source_range = hsp.subject_range;
    hsp.target_seq = target.seq.clone();
    hsp.matrix = target.matrix.clone();
    hsp.swipe_target = target.target_idx as i32;
    hsp.swipe_bin = p.swipe_bin;
    let mut qi = sw.query_begin as usize;
    let mut sj = sw.subject_begin as usize;
    for (op, len) in sw.operations {
        match op {
            EditOperation::Match => {
                // Hsp::push_match uses the count overload with 1u for each
                // diagonal cell. It does not coalesce adjacent matches.
                // DAA stores these bytes verbatim, so run compression would
                // preserve the alignment while changing the archive.
                for _ in 0..len {
                    hsp.transcript.push_with_count(EditOperation::Match, 1);
                }
                hsp.positives += len;
                qi += len as usize;
                sj += len as usize;
            }
            EditOperation::Substitution => {
                for _ in 0..len {
                    let ql = p.query[qi];
                    let sl = target_seq[sj];
                    let match_score = if let Some(matrix) = target.matrix.as_deref() {
                        matrix.scores
                            [(sl & LETTER_MASK) as usize * 32 + (ql & LETTER_MASK) as usize]
                            as i32
                    } else {
                        p.score_matrix.score(ql & LETTER_MASK, sl & LETTER_MASK)
                    };
                    if match_score > 0 {
                        hsp.positives += 1;
                    }
                    hsp.transcript
                        .push_with_letter(EditOperation::Substitution, sl);
                    qi += 1;
                    sj += 1;
                }
            }
            EditOperation::Insertion => {
                let begin = hsp.transcript.raw_length();
                hsp.transcript
                    .push_with_count(EditOperation::Insertion, len as u32);
                // C++ emits each gap while walking backwards and reverses
                // the complete transcript afterwards. For gaps >63 cells,
                // the short remainder therefore precedes the full chunks.
                hsp.transcript.reverse_from(begin);
                qi += len as usize;
            }
            EditOperation::Deletion => {
                for _ in 0..len {
                    hsp.transcript
                        .push_with_letter(EditOperation::Deletion, target_seq[sj]);
                    sj += 1;
                }
            }
            EditOperation::FrameshiftForward | EditOperation::FrameshiftReverse => {
                for _ in 0..len {
                    hsp.transcript.push(op);
                }
            }
        }
    }
    hsp.transcript.push_terminator();
    hsp.approx_id = hsp.approx_id_percent(p.query, target_seq);
    Some(hsp)
}

/// Construct the result produced by upstream's `Matrix<Cell>` endpoint path.
/// Unlike a trace-matrix result this is `Hsp(false)`: no synthetic transcript,
/// positives, or traceback flag are attached. The forward pass stores only end
/// coordinates; the reversed pass merges the saved ends/stats with new begins.
fn endpoint_hsp(
    target: &DpTarget,
    d_begin: i32,
    d_end: i32,
    sw: SwResult,
    p: &Params<'_>,
) -> Option<Hsp> {
    let forward_score = target.carry_over.score;
    if sw.score <= 0 && forward_score <= 0 {
        return None;
    }
    // Semi-global: the reversed pass only recovers the start coordinates;
    // its own best score is a different (reverse-direction) optimum, so the
    // forward score is reported (round 9 decision; upstream reports the
    // reversed one).
    let score = if forward_score > 0 {
        forward_score
    } else if target.adjusted_matrix() {
        sw.score
    } else {
        sw.score * p.cbs_matrix_scale
    };
    let evalue = p
        .score_matrix
        .evalue(score, p.query.len() as u32, target.true_target_len as u32);
    if !p
        .score_matrix
        .report_cutoff(score, evalue, p.min_bit_score, p.max_evalue)
    {
        return None;
    }
    let mut hsp = Hsp::new();
    hsp.score = score;
    hsp.bit_score = p.score_matrix.bitscore(score as f64);
    hsp.corrected_bit_score = p.score_matrix.bitscore_corrected(
        score,
        p.query.len() as u32,
        target.true_target_len as u32,
    );
    hsp.evalue = evalue;
    hsp.frame = p.frame;
    if target.carry_over.i1 == 0 {
        hsp.query_range = Interval::new(0, sw.query_end);
        hsp.subject_range = Interval::new(0, sw.subject_end);
        hsp.d_begin = d_begin;
        hsp.d_end = d_end;
    } else {
        let qlen = p.query.len() as i32;
        let tlen = target.seq.len() as i32;
        hsp.query_range = Interval::new(qlen - sw.query_end, target.carry_over.i1);
        hsp.subject_range = Interval::new(tlen - sw.subject_end, target.carry_over.j1);
        hsp.d_begin = -target.d_end + qlen - tlen + 1;
        hsp.d_end = -target.d_begin + qlen - tlen + 1;
        hsp.identities = target.carry_over.ident;
        hsp.length = target.carry_over.len;
        let mut query = p.query.to_vec();
        query.reverse();
        let mut subject = target.seq.to_vec();
        subject.reverse();
        hsp.approx_id = hsp.approx_id_percent(&query, &subject);
    }
    if p.flags.any(Flags::FULL_MATRIX) {
        // full_swipe.h leaves these constructor defaults untouched. Giving
        // a full-matrix alternative the synthetic full diagonal range makes
        // it outrank an equal-scoring banded HSP during inner culling.
        hsp.d_begin = 0;
        hsp.d_end = 0;
    }
    hsp.query_source_range = TranslatedPosition::absolute_interval(
        TranslatedPosition::new(hsp.query_range.begin, Frame::from_index(p.frame)),
        TranslatedPosition::new(hsp.query_range.end, Frame::from_index(p.frame)),
        p.query_source_len,
        p.query_translated,
    );
    hsp.subject_source_range = hsp.subject_range;
    hsp.target_seq = target.seq.clone();
    hsp.matrix = target.matrix.clone();
    hsp.swipe_target = target.target_idx as i32;
    hsp.swipe_bin = p.swipe_bin;
    Some(hsp)
}

#[derive(Default)]
struct DispatchScratch {
    score: ScoreScratch,
    traceback: TracebackScratch,
    endpoint: simd_endpoint::EndpointScratch,
    endpoint_reversed: [Vec<Letter>; 32],
    endpoint_reversed_all: Vec<Vec<Letter>>,
    endpoint_many: Vec<(simd_endpoint::Endpoint, bool)>,
    score8: simd_score8::Scratch8,
    score8_portable: simd_score8_portable::PortableScratch8,
    score16: simd_score::SimdScoreScratch,
    score16_portable: simd_score_portable::PortableSimdScoreScratch,
    stat_lanes: stat_full::LaneScratch,
    stat_band: stat_full::BandScratch,
    /// `(target_idx, column)` of the targets a byte/word refilling kernel
    /// promoted in this call: the 1-based subject column at which the lane
    /// saturated (see `full_matrix_output_order`).
    saturation_columns: Vec<(i64, usize)>,
}

thread_local! {
    /// C++ gives each alignment worker one monotonic allocation resource.
    /// Retaining the large DP rows per OS worker provides the same important
    /// property here: consecutive queries reuse capacity without making the
    /// result objects allocator-parametric or extending any borrowed data.
    static DISPATCH_SCRATCH: RefCell<DispatchScratch> = RefCell::new(DispatchScratch::default());
    /// Per-target results of the PARALLEL shared-counter streams
    /// (`full_many_stream`), reused across calls.
    static STREAM_RESULTS: RefCell<Vec<AtomicU64>> = const { RefCell::new(Vec::new()) };
}

pub fn dispatch_swipe(
    subject_begin: &[DpTarget],
    overflow: &mut TargetVec,
    p: &Params<'_>,
) -> Vec<Hsp> {
    DISPATCH_SCRATCH.with(|scratch| {
        let mut scratch = scratch.borrow_mut();
        let mut out = dispatch_swipe_with_scratch(subject_begin, overflow, p, &mut scratch, None);
        if p.flags.any(Flags::FULL_MATRIX) {
            full_matrix_output_order(
                subject_begin,
                &mut out,
                overflow,
                p,
                &scratch.saturation_columns,
            );
        }
        out
    })
}

/// [`dispatch_swipe`] for a score-only full-matrix range whose kernel
/// results (`(endpoint, saturated)` per target of `subject_begin`) were
/// already computed by [`full_many_stream`]; everything after the kernel
/// (HSPs, promotion, output order) is unchanged.
fn dispatch_swipe_precomputed(
    subject_begin: &[DpTarget],
    overflow: &mut TargetVec,
    p: &Params<'_>,
    precomputed: &[AtomicU64],
) -> Vec<Hsp> {
    debug_assert_eq!(subject_begin.len(), precomputed.len());
    DISPATCH_SCRATCH.with(|scratch| {
        let mut scratch = scratch.borrow_mut();
        let mut out =
            dispatch_swipe_with_scratch(subject_begin, overflow, p, &mut scratch, Some(precomputed));
        full_matrix_output_order(subject_begin, &mut out, overflow, p, &scratch.saturation_columns);
        out
    })
}

/// Whether [`dispatch_swipe_with_scratch`] runs every target of a call
/// through the refilling score-only full-matrix kernel
/// (`simd_endpoint::endpoint_full_many`, 128-bit hosts): score-only
/// (`HspValues::NONE`) full-matrix byte/word tiers.
fn full_many_streamable(p: &Params<'_>) -> bool {
    p.v == HspValues::NONE
        && p.flags.any(Flags::FULL_MATRIX)
        && !p.reverse_targets
        && p.swipe_bin.max(0) as usize % SCORE_BINS < 2
}

/// Round 17 (BP-3): upstream's PARALLEL full-matrix SWIPE workers each run
/// one `AsyncTargetBuffer` stream that pulls the next target from a shared
/// counter whenever a lane frees up, so lanes only idle at the very end.
/// Dispatching fixed ranges of a few lane widths instead left most lanes
/// idle at the end of every range (behind its longest target). This runs
/// the refilling kernel as one stream per worker over all of `targets`
/// (shared counter) and returns each target's kernel result; `None` where
/// the kernel does not apply (the caller then dispatches as before).
/// Results do not depend on lane or stream (every lane's recurrence is
/// independent), so the per-range post-processing gives the same output.
fn full_many_stream(
    targets: &[DpTarget],
    p: &Params<'_>,
    workers: usize,
    results: &[AtomicU64],
) -> bool {
    debug_assert!(results.len() >= targets.len());
    let bias = p.composition_bias.unwrap_or(&[]);
    // Round 18 (R18-RV-1): the streams read the targets in place and store
    // each claimed result into the shared `results` slot of its index (each
    // index is claimed exactly once), so per-stream state is O(lanes), not
    // O(targets).
    let target = |index: usize| {
        let target = &targets[index];
        let subject: &[Letter] = if target.blank() { &[] } else { target.seq.as_ref() };
        (subject, target.matrix.as_deref())
    };
    let standard = targets.iter().all(|target| target.matrix.is_none());
    let next = std::sync::atomic::AtomicUsize::new(0);
    let score_bin = p.swipe_bin.max(0) as usize % SCORE_BINS;
    let run = || {
        DISPATCH_SCRATCH.with(|scratch| {
            let mut scratch = scratch.borrow_mut();
            simd_endpoint::endpoint_full_many_stream(
                p.query,
                targets.len(),
                &target,
                standard,
                p.score_matrix,
                bias,
                p.flags.any(Flags::SEMI_GLOBAL),
                p.cbs_matrix_scale,
                score_bin,
                &next,
                &mut scratch.endpoint,
                &mut |index, (endpoint, saturated)| {
                    results[index].store(
                        pack_stream_result(endpoint, saturated),
                        std::sync::atomic::Ordering::Relaxed,
                    )
                },
            )
        })
    };
    // Every stream makes the same (deterministic) applicability decision.
    if workers <= 1 {
        run()
    } else {
        (0..workers).into_par_iter().map(|_| run()).collect::<Vec<_>>().into_iter().all(|ok| ok)
    }
}

/// A score-only stream result `(endpoint, saturated)` in one word: score in
/// bits 0..32, subject end in bits 32..63, saturation in bit 63. Score-only
/// endpoints have `query_end == 1` (no row tracking).
fn pack_stream_result(endpoint: simd_endpoint::Endpoint, saturated: bool) -> u64 {
    debug_assert!(endpoint.query_end == 1 && endpoint.score >= 0 && endpoint.subject_end >= 0);
    endpoint.score as u32 as u64
        | (endpoint.subject_end as u32 as u64 & 0x7fff_ffff) << 32
        | (saturated as u64) << 63
}

fn unpack_stream_result(word: u64) -> (simd_endpoint::Endpoint, bool) {
    (
        simd_endpoint::Endpoint {
            score: word as u32 as i32,
            query_end: 1,
            subject_end: ((word >> 32) & 0x7fff_ffff) as i32,
        },
        word >> 63 != 0,
    )
}

/// Keep the saturation column a byte/word kernel reported for a promoted
/// full-matrix target (`column`, 1-based; 0: none), for
/// `full_matrix_output_order`. It equals the column the scalar model
/// `full_matrix_saturation_column` computes for local lanes with unscaled
/// gaps whose substitution tables agree with the model's 32-bit table (no
/// score outside `i8`; `tables_agree` caches that check per call); pinned by
/// `refilling_kernel_saturation_column_matches_model` and
/// `narrow_trace_saturation_column_matches_model`. Other targets keep the
/// model.
fn record_saturation_column(
    target: &DpTarget,
    column: u32,
    p: &Params<'_>,
    tables_agree: &mut Option<bool>,
    columns: &mut Vec<(i64, usize)>,
) {
    if !p.flags.any(Flags::FULL_MATRIX)
        || p.flags.any(Flags::SEMI_GLOBAL)
        || column == 0
        || target.matrix_scale() != 1
    {
        return;
    }
    let agree = *tables_agree.get_or_insert_with(|| {
        let m = p.score_matrix;
        (0..32 * 32).all(|k| {
            let v = m.matrix32()[k];
            i32::from(m.matrix8()[k]) == v && i32::from(m.matrix16()[k]) == v
        })
    });
    if agree {
        columns.push((target.target_idx, column as usize));
    }
}

/// Upstream SWIPE lane counts (`ScoreTraits<Sv>::CHANNELS`) per score bin
/// that the full-matrix output order (`full_matrix_output_order`) and the
/// task ranges of `swipe_threads_with_config` model: the 128-bit SSE4.1/NEON
/// configuration (16 byte lanes, 8 word lanes; bins 2/5 run
/// `swipe_threads<int32_t>` with CHANNELS = 1, one target at a time in input
/// order). Upstream's order follows its build's vector width (an AVX2 build
/// has 32/16 lanes); the port uses one model everywhere, so the output does
/// not depend on the host CPU or on `DIAMOND_SIMD`. The kernels themselves
/// may be wider; their results do not depend on lane assignment.
const ORDER_CHANNELS: [usize; SCORE_BINS] = [16, 8, 1];

/// `AsyncTargetBuffer` refills a lane as soon as its subject ends or its score
/// saturates. Batched kernels compute the same alignments independently; replay
/// those completion events to retain the upstream output and promotion order.
///
/// `saturation_columns` holds the saturation column of the targets a
/// refilling kernel promoted (round 25, PM-2): the column at which its lane
/// was refilled, which is the column `full_matrix_saturation_column`
/// recomputes in a scalar pass for the other promoted targets.
fn full_matrix_output_order(
    targets: &[DpTarget],
    out: &mut [Hsp],
    overflow: &mut TargetVec,
    p: &Params<'_>,
    saturation_columns: &[(i64, usize)],
) {
    use std::cmp::Reverse;
    use std::collections::{BinaryHeap, HashMap, HashSet};
    let score_bin = p.swipe_bin.max(0) as usize % SCORE_BINS;
    // The replayed lane count is a fixed model, not the host's SIMD width
    // (see `ORDER_CHANNELS`), so the output order is the same on every host
    // and SIMD level.
    let channels = ORDER_CHANNELS[score_bin];
    let overflow_ids: HashSet<_> = overflow.as_slice().iter().map(|t| t.target_idx).collect();
    let known: HashMap<i64, usize> = saturation_columns.iter().copied().collect();
    let mut durations = Vec::with_capacity(targets.len());
    for target in targets {
        let mut duration = target.seq.len().max(1);
        if overflow_ids.contains(&target.target_idx) && score_bin < 2 {
            duration = match known.get(&target.target_idx) {
                Some(&column) => column,
                None => full_matrix_saturation_column(target, p, score_bin),
            };
        }
        durations.push(duration);
    }
    let mut active = BinaryHeap::new();
    let mut next = 0;
    for lane in 0..channels.min(targets.len()) {
        active.push(Reverse((durations[next], lane, next)));
        next += 1;
    }
    let mut order = HashMap::new();
    while let Some(Reverse((time, lane, index))) = active.pop() {
        order.insert(targets[index].target_idx, order.len());
        if next < targets.len() {
            active.push(Reverse((time + durations[next], lane, next)));
            next += 1;
        }
    }
    out.sort_by_key(|hsp| order.get(&(hsp.swipe_target as i64)).copied());
    overflow
        .as_mut_slice()
        .sort_by_key(|target| order.get(&target.target_idx).copied());
}

/// Reproduce the saturating full-matrix recurrence only for promoted targets.
/// Row counters do not affect scores, so score-only searches can locate their
/// first saturation column even when the query exceeds a byte row counter.
fn full_matrix_saturation_column(target: &DpTarget, p: &Params<'_>, score_bin: usize) -> usize {
    let limit = if score_bin == 0 { 255 } else { 65535 };
    let (sub_min, sub_max) = if score_bin == 0 {
        (-128, 127)
    } else {
        (-32768, 32767)
    };
    let scale = target.matrix_scale();
    let open = (p.score_matrix.gap_open() + p.score_matrix.gap_extend()) * scale;
    let extend = p.score_matrix.gap_extend() * scale;
    let mut scores = vec![0i32; p.query.len() + 1];
    let mut horizontal = vec![0i32; p.query.len() + 1];
    for column in 0..target.seq.len() {
        let sl = target.seq[if p.reverse_targets {
            target.seq.len() - column - 1
        } else {
            column
        }];
        let mut diagonal = 0;
        let mut vertical = 0;
        for (row, &ql) in p.query.iter().enumerate() {
            let previous = scores[row + 1];
            let substitution = if let Some(matrix) = target.matrix.as_deref() {
                i32::from(
                    matrix.scores[(sl & LETTER_MASK) as usize * 32 + (ql & LETTER_MASK) as usize],
                )
            } else {
                p.score_matrix.score(ql & LETTER_MASK, sl & LETTER_MASK)
            };
            let bias = p.composition_bias.map_or(0, |bias| i32::from(bias[row]));
            let substitution = (substitution + bias).clamp(sub_min, sub_max);
            let score = (diagonal + substitution)
                .clamp(0, limit)
                .max(horizontal[row + 1])
                .max(vertical);
            if score == limit {
                return column + 1;
            }
            scores[row + 1] = score;
            horizontal[row + 1] = (horizontal[row + 1] - extend).max(score - open).max(0);
            vertical = (vertical - extend).max(score - open).max(0);
            diagonal = previous;
        }
    }
    target.seq.len().max(1)
}

/// Full-matrix NONE requests retain a subject endpoint even though Source's
/// DummyRowCounter supplies query row zero. This scalar fallback uses the same
/// signed saturated score encoding as the byte/word vector kernels.
fn full_score_endpoint(
    target: &DpTarget,
    p: &Params<'_>,
    score_bin: usize,
    scratch: &mut ScoreScratch,
) -> SwResult {
    assert!(
        p.cbs_matrix_scale == 1,
        "Matrix scale != 1.0 not supported."
    );
    if score_bin >= 2 {
        return full_score_endpoint_i32(target, p, scratch);
    }
    let (low, high) = match score_bin {
        0 => (i8::MIN as i32, i8::MAX as i32),
        1 => (i16::MIN as i32, i16::MAX as i32),
        _ => (i32::MIN, i32::MAX),
    };
    let zero = if score_bin < 2 && !p.flags.any(Flags::SEMI_GLOBAL) {
        low
    } else {
        0
    };
    let open = p.score_matrix.gap_open() + p.score_matrix.gap_extend();
    let extend = p.score_matrix.gap_extend();
    scratch.prev_h.resize(p.query.len() + 1, zero);
    scratch.prev_e.resize(p.query.len() + 1, zero);
    scratch.prev_h.fill(zero);
    scratch.prev_e.fill(zero);
    let mut best = zero;
    let mut subject_end = 0;
    for column in 0..target.seq.len() {
        let sl = target.seq[if p.reverse_targets {
            target.seq.len() - column - 1
        } else {
            column
        }];
        let mut diagonal = zero;
        let mut vertical = zero;
        let mut column_best = zero;
        for (row, &ql) in p.query.iter().enumerate() {
            let previous = scratch.prev_h[row + 1];
            let substitution = target.matrix.as_deref().map_or_else(
                || p.score_matrix.score(ql & LETTER_MASK, sl & LETTER_MASK),
                |matrix| {
                    i32::from(
                        matrix.scores
                            [(sl & LETTER_MASK) as usize * 32 + (ql & LETTER_MASK) as usize],
                    )
                },
            );
            let bias = p.composition_bias.map_or(0, |bias| i32::from(bias[row]));
            let substitution = substitution.saturating_add(bias).clamp(low, high);
            let mut score = diagonal
                .saturating_add(substitution)
                .clamp(low, high)
                .max(scratch.prev_e[row + 1])
                .max(vertical);
            if score_bin >= 2 {
                // `saturate(int32_t&)` (score_vector.h:209): the 32-bit
                // tier floors every cell at zero, as the byte/word tiers do
                // through their DELTA = lane minimum encoding.
                score = score.max(0);
            }
            scratch.prev_h[row + 1] = score;
            scratch.prev_e[row + 1] = scratch.prev_e[row + 1]
                .saturating_sub(extend)
                .clamp(low, high)
                .max(score.saturating_sub(open).clamp(low, high));
            vertical = vertical
                .saturating_sub(extend)
                .clamp(low, high)
                .max(score.saturating_sub(open).clamp(low, high));
            diagonal = previous;
            column_best = column_best.max(score);
        }
        if column_best > best {
            best = column_best;
            subject_end = column as i32 + 1;
        }
        if score_bin < 2 && best == high {
            break;
        }
    }
    SwResult {
        score: best - zero,
        query_end: 1,
        subject_end,
        ..Default::default()
    }
}

/// `full_score_endpoint` for the 32-bit tier (`score_bin >= 2`): the lane
/// range is all of `i32`, so the clamps are no-ops and the cell floor is zero.
/// The matrix/target-matrix choice is hoisted into a per-column 32-entry
/// score row and the rows are walked with zipped iterators; the cell
/// arithmetic (saturating adds/subtracts, max order) is unchanged.
fn full_score_endpoint_i32(
    target: &DpTarget,
    p: &Params<'_>,
    scratch: &mut ScoreScratch,
) -> SwResult {
    let open = p.score_matrix.gap_open() + p.score_matrix.gap_extend();
    let extend = p.score_matrix.gap_extend();
    let rows = p.query.len();
    scratch.prev_h.resize(rows + 1, 0);
    scratch.prev_e.resize(rows + 1, 0);
    scratch.prev_h.fill(0);
    scratch.prev_e.fill(0);
    // Query letters and biases, laid out once per call.
    scratch.curr_h.clear();
    scratch
        .curr_h
        .extend(p.query.iter().map(|&ql| (ql & LETTER_MASK) as i32));
    scratch.curr_e.clear();
    match p.composition_bias {
        Some(bias) => scratch
            .curr_e
            .extend(bias[..rows].iter().map(|&b| i32::from(b))),
        None => scratch.curr_e.resize(rows, 0),
    }
    let query_letters = &scratch.curr_h[..rows];
    let query_bias = &scratch.curr_e[..rows];
    let prev_h = &mut scratch.prev_h[1..];
    let prev_e = &mut scratch.prev_e[1..];
    let mut best = 0i32;
    let mut subject_end = 0;
    let mut score_row = [0i32; 32];
    // Round 25 (PM-3): every value of this recurrence is bounded: cells lie
    // in `0..=rows * max |substitution|`, gap values in `-(open + extend)..`
    // above that. Where those bounds are far inside `i32`, plain arithmetic
    // gives exactly the saturating results (upstream's 32-bit tier is plain
    // `int` arithmetic too); otherwise keep the saturating recurrence.
    let max_substitution = match target.matrix.as_deref() {
        None => p.score_matrix.matrix32().iter().map(|v| i64::from(*v).abs()).max().unwrap_or(0),
        Some(matrix) => matrix.scores.iter().map(|v| i64::from(*v).abs()).max().unwrap_or(0),
    } + 128;
    let plain = (0..1 << 20).contains(&open)
        && (0..1 << 20).contains(&extend)
        && (rows as i64 + 1) * max_substitution < 1 << 29;
    for column in 0..target.seq.len() {
        let sl = target.seq[if p.reverse_targets {
            target.seq.len() - column - 1
        } else {
            column
        }];
        match target.matrix.as_deref() {
            None => {
                for (ql, entry) in score_row.iter_mut().enumerate() {
                    *entry = p.score_matrix.score(ql as Letter, sl & LETTER_MASK);
                }
            }
            Some(matrix) => {
                let base = (sl & LETTER_MASK) as usize * 32;
                for (entry, &value) in score_row.iter_mut().zip(&matrix.scores[base..base + 32]) {
                    *entry = i32::from(value);
                }
            }
        }
        let column_best = match (plain, p.composition_bias.is_some()) {
            (true, true) => full_score_column::<true, true>(
                prev_h, prev_e, query_letters, query_bias, &score_row, open, extend,
            ),
            (true, false) => full_score_column::<true, false>(
                prev_h, prev_e, query_letters, query_bias, &score_row, open, extend,
            ),
            (false, _) => full_score_column::<false, true>(
                prev_h, prev_e, query_letters, query_bias, &score_row, open, extend,
            ),
        };
        if column_best > best {
            best = column_best;
            subject_end = column as i32 + 1;
        }
    }
    SwResult {
        score: best,
        query_end: 1,
        subject_end,
        ..Default::default()
    }
}

/// One column of `full_score_endpoint_i32`; returns the column maximum.
/// `PLAIN`: wrapping arithmetic (exact where the caller's bounds hold);
/// `BIAS`: add the query composition bias.
#[inline(always)]
fn full_score_column<const PLAIN: bool, const BIAS: bool>(
    prev_h: &mut [i32],
    prev_e: &mut [i32],
    query_letters: &[i32],
    query_bias: &[i32],
    score_row: &[i32; 32],
    open: i32,
    extend: i32,
) -> i32 {
    let add = |a: i32, b: i32| if PLAIN { a.wrapping_add(b) } else { a.saturating_add(b) };
    let sub = |a: i32, b: i32| if PLAIN { a.wrapping_sub(b) } else { a.saturating_sub(b) };
    let mut diagonal = 0i32;
    let mut vertical = 0i32;
    let mut column_best = 0i32;
    for (((h, e), &ql), &bias) in prev_h
        .iter_mut()
        .zip(prev_e.iter_mut())
        .zip(query_letters)
        .zip(query_bias)
    {
        let previous = *h;
        let substitution = if BIAS {
            add(score_row[ql as usize & 31], bias)
        } else {
            score_row[ql as usize & 31]
        };
        let score = add(diagonal, substitution).max(*e).max(vertical).max(0);
        *h = score;
        let opened = sub(score, open);
        *e = sub(*e, extend).max(opened);
        vertical = sub(vertical, extend).max(opened);
        diagonal = previous;
        column_best = column_best.max(score);
    }
    column_best
}

fn dispatch_swipe_with_scratch(
    subject_begin: &[DpTarget],
    overflow: &mut TargetVec,
    p: &Params<'_>,
    scratch: &mut DispatchScratch,
    precomputed: Option<&[AtomicU64]>,
) -> Vec<Hsp> {
    if subject_begin.is_empty() {
        return Vec::new();
    }
    let mut out = Vec::new();
    let bias = p.composition_bias.unwrap_or(&[]);
    scratch.saturation_columns.clear();

    // Target-specific composition matrices use per-lane profiles and scaled
    // gap vectors. Keep them in the same byte -> word -> i32 promotion cascade
    // as upstream, including batches which mix adjusted and ordinary lanes.
    if p.v == HspValues::NONE
        && !p.flags.any(Flags::FULL_MATRIX)
        && !p.reverse_targets
        && subject_begin.iter().any(DpTarget::adjusted_matrix)
    {
        let score_bin = p.swipe_bin.max(0) as usize % SCORE_BINS;
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        let avx2 = crate::util::simd::avx2();
        #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
        let avx2 = false;
        let lane_width = match (avx2, score_bin) {
            (true, 0) => 32,
            (true, 1) => 16,
            (false, 0) => 16,
            (false, 1) => 8,
            _ => 8,
        };
        for chunk in subject_begin.chunks(lane_width) {
            // Upstream passes a bounded iterator range directly into SWIPE.
            // Keep the equivalent lane metadata on the stack rather than
            // allocating two short-lived Vecs for every SIMD batch.
            let mut lane_targets = [&subject_begin[0]; 32];
            let mut score_targets = [simd_trace::TraceTarget {
                subject: &[],
                d_begin: 0,
                d_end: 0,
                matrix: None,
                matrix_scale: 1,
            }; 32];
            let mut lane_count = 0usize;
            for target in chunk {
                if target.blank() || target.seq.is_empty() {
                    continue;
                }
                let (d_begin, d_end) = if p.flags.any(Flags::FULL_MATRIX) {
                    (-(target.seq.len() as i32 - 1), p.query.len() as i32)
                } else {
                    (target.d_begin, target.d_end)
                };
                lane_targets[lane_count] = target;
                score_targets[lane_count] = simd_trace::TraceTarget {
                    subject: target.seq.as_ref(),
                    d_begin,
                    d_end,
                    matrix: target.matrix.as_deref(),
                    matrix_scale: target.matrix_scale(),
                };
                lane_count += 1;
            }
            if lane_count == 0 {
                continue;
            }
            let lane_targets = &lane_targets[..lane_count];
            let score_targets = &score_targets[..lane_count];
            let (scores, overflow_mask) = match score_bin {
                0 => simd_adjusted_narrow::score_batch_avx2_i8(
                    p.query,
                    score_targets,
                    p.score_matrix,
                    bias,
                    p.flags.any(Flags::SEMI_GLOBAL),
                )
                .map(|x| (Some(x.scores), x.overflow_mask))
                .or_else(|| {
                    simd_trace_narrow_portable::score_batch_i8(
                        p.query,
                        score_targets,
                        p.score_matrix,
                        bias,
                        p.flags.any(Flags::SEMI_GLOBAL),
                    )
                    .map(|x| (Some(x.scores), x.overflow_mask))
                })
                .unwrap_or((None, 0)),
                1 => simd_adjusted_narrow::score_batch_avx2_i16(
                    p.query,
                    score_targets,
                    p.score_matrix,
                    bias,
                    p.flags.any(Flags::SEMI_GLOBAL),
                )
                .map(|x| (Some(x.scores), x.overflow_mask))
                .or_else(|| {
                    simd_trace_narrow_portable::score_batch_i16(
                        p.query,
                        score_targets,
                        p.score_matrix,
                        bias,
                        p.flags.any(Flags::SEMI_GLOBAL),
                    )
                    .map(|x| (Some(x.scores), x.overflow_mask))
                })
                .unwrap_or((None, 0)),
                _ => (
                    simd_trace::score_adjusted_batch_avx2(
                        p.query,
                        score_targets,
                        p.score_matrix,
                        bias,
                    )
                    .or_else(|| {
                        simd_trace_portable::score_adjusted_batch_portable(
                            p.query,
                            score_targets,
                            p.score_matrix,
                            bias,
                        )
                    }),
                    0,
                ),
            };
            for (lane, (&target, score_target)) in
                lane_targets.iter().zip(score_targets).enumerate()
            {
                if overflow_mask & (1 << lane) != 0 {
                    overflow.push_back(target.clone());
                    continue;
                }
                let score = scores
                    .as_ref()
                    .map(|scores| scores[lane])
                    .unwrap_or_else(|| {
                        fallback_sw_score(
                            p.query,
                            score_target.subject,
                            score_target.d_begin,
                            score_target.d_end,
                            p,
                            bias,
                            target.matrix.as_deref(),
                            target.matrix_scale(),
                            &mut scratch.score,
                        )
                    });
                if scores.is_none() && fallback_saturates(p, score) {
                    overflow.push_back(target.clone());
                    continue;
                }
                if let Some(hsp) =
                    score_only_hsp(target, score, score_target.d_begin, score_target.d_end, p)
                {
                    out.push(hsp);
                }
            }
        }
        return out;
    }

    // C++ bin 0/3 uses 32 signed-byte lanes and promotes saturated lanes to
    // the next score-width bin. Keep that flow instead of paying for i16 on
    // every low-scoring target.
    if p.v == HspValues::NONE
        && !p.flags.any(Flags::FULL_MATRIX)
        && !p.reverse_targets
        && (simd_score8::available() || simd_score8_portable::available())
        && p.swipe_bin >= 0
        && p.swipe_bin as usize % SCORE_BINS == 0
        && subject_begin
            .iter()
            .all(|target| target.blank() || target.seq.is_empty() || !target.adjusted_matrix())
    {
        let lane_width = if simd_score8::available() { 32 } else { 16 };
        for chunk in subject_begin.chunks(lane_width) {
            let mut lanes = [simd_score::ScoreTarget {
                subject: &[],
                d_begin: 0,
                d_end: 0,
            }; 32];
            let mut lane_targets: [&DpTarget; 32] = [&subject_begin[0]; 32];
            let mut count = 0;
            for target in chunk {
                if target.blank() || target.seq.is_empty() {
                    continue;
                }
                lanes[count] = simd_score::ScoreTarget {
                    subject: target.seq.as_ref(),
                    d_begin: if p.flags.any(Flags::FULL_MATRIX) {
                        -(target.seq.len() as i32 - 1)
                    } else {
                        target.d_begin
                    },
                    d_end: if p.flags.any(Flags::FULL_MATRIX) {
                        p.query.len() as i32
                    } else {
                        target.d_end
                    },
                };
                lane_targets[count] = target;
                count += 1;
            }
            if count == 0 {
                continue;
            }
            let batch = if p.flags.any(Flags::FULL_MATRIX) {
                let mut subjects = [&[][..]; 32];
                for lane in 0..count {
                    subjects[lane] = lanes[lane].subject;
                }
                simd_score8::score_full_batch_avx2_i8(
                    p.query,
                    &subjects[..count],
                    p.score_matrix,
                    bias,
                    p.flags.any(Flags::SEMI_GLOBAL),
                    &mut scratch.score8,
                )
                .or_else(|| {
                    simd_score8_portable::score_full_batch_portable_i8(
                        p.query,
                        &subjects[..count],
                        p.score_matrix,
                        bias,
                        p.flags.any(Flags::SEMI_GLOBAL),
                        &mut scratch.score8_portable,
                    )
                })
            } else {
                simd_score8::score_batch_avx2_i8(
                    p.query,
                    &lanes[..count],
                    p.score_matrix,
                    bias,
                    p.flags.any(Flags::SEMI_GLOBAL),
                    &mut scratch.score8,
                )
                .or_else(|| {
                    banded_score_pair::<false>(
                        p.query,
                        &lanes[..count],
                        p.score_matrix,
                        bias,
                        p.flags.any(Flags::SEMI_GLOBAL),
                        &mut scratch.endpoint,
                    )
                    .map(|(scores, overflow_mask)| simd_score8::BatchScores8 {
                        scores,
                        overflow_mask,
                        len: count,
                    })
                })
                .or_else(|| {
                    simd_score8_portable::score_batch_portable_i8(
                        p.query,
                        &lanes[..count],
                        p.score_matrix,
                        bias,
                        p.flags.any(Flags::SEMI_GLOBAL),
                        &mut scratch.score8_portable,
                    )
                })
            };
            let Some(batch) = batch else {
                for &target in &lane_targets[..count] {
                    let (d_begin, d_end) = if p.flags.any(Flags::FULL_MATRIX) {
                        (-(target.seq.len() as i32 - 1), p.query.len() as i32)
                    } else {
                        (target.d_begin, target.d_end)
                    };
                    let score = fallback_sw_score(
                        p.query,
                        target.seq.as_ref(),
                        d_begin,
                        d_end,
                        p,
                        bias,
                        None,
                        1,
                        &mut scratch.score,
                    );
                    if fallback_saturates(p, score) {
                        overflow.push_back(target.clone());
                        continue;
                    }
                    if p.flags.any(Flags::FULL_MATRIX)
                        && p.swipe_bin >= 0
                        && p.swipe_bin as usize % SCORE_BINS < 2
                        && score >= [255, 65535][p.swipe_bin as usize % SCORE_BINS]
                    {
                        overflow.push_back(target.clone());
                        continue;
                    }
                    if let Some(hsp) = score_only_hsp(target, score, d_begin, d_end, p) {
                        out.push(hsp);
                    }
                }
                continue;
            };
            for (lane, &target) in lane_targets[..count].iter().enumerate() {
                if batch.overflow_mask & (1 << lane) != 0 {
                    overflow.push_back(target.clone());
                } else if let Some(hsp) = score_only_hsp(
                    target,
                    batch.scores[lane],
                    lanes[lane].d_begin,
                    lanes[lane].d_end,
                    p,
                ) {
                    out.push(hsp);
                }
            }
        }
        return out;
    }

    // The normal first extension round is score-only. Batch ordinary forward,
    // banded targets into AVX2 lanes, retaining the scalar i32 calculation for
    // saturation and every unsupported semantic combination.
    if p.v == HspValues::NONE
        && !p.flags.any(Flags::FULL_MATRIX)
        && !p.reverse_targets
        && subject_begin
            .iter()
            .all(|target| target.blank() || target.seq.is_empty() || !target.adjusted_matrix())
    {
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        let lane_width = if crate::util::simd::avx2() {
            16
        } else {
            8
        };
        #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
        let lane_width = 8;
        for chunk in subject_begin.chunks(lane_width) {
            let mut lanes = [simd_score::ScoreTarget {
                subject: &[],
                d_begin: 0,
                d_end: 0,
            }; 16];
            let mut lane_targets: [&DpTarget; 16] = [&subject_begin[0]; 16];
            let mut lane_count = 0usize;
            for target in chunk {
                if target.blank() || target.seq.is_empty() {
                    continue;
                }
                lanes[lane_count] = simd_score::ScoreTarget {
                    subject: target.seq.as_ref(),
                    d_begin: if p.flags.any(Flags::FULL_MATRIX) {
                        -(target.seq.len() as i32 - 1)
                    } else {
                        target.d_begin
                    },
                    d_end: if p.flags.any(Flags::FULL_MATRIX) {
                        p.query.len() as i32
                    } else {
                        target.d_end
                    },
                };
                lane_targets[lane_count] = target;
                lane_count += 1;
            }
            if lane_count == 0 {
                continue;
            }
            let mut subjects = [&[][..]; 16];
            for lane in 0..lane_count {
                subjects[lane] = lanes[lane].subject;
            }
            // The 32-bit bin (upstream `swipe<int32_t>`) holds the targets
            // that saturated the word tier or are known to score beyond it:
            // a word batch would mostly saturate again and every saturated
            // lane is recomputed below anyway, so local banded targets go
            // straight to the 32-bit recurrence, whose score equals the word
            // lane's wherever that does not saturate (round 27). Semi-global
            // batches keep the word attempt (their scalar fallback differs).
            let skip_word_tier = !p.flags.any(Flags::FULL_MATRIX)
                && !p.flags.any(Flags::SEMI_GLOBAL)
                && p.swipe_bin >= 0
                && p.swipe_bin as usize % SCORE_BINS == 2;
            let batch = if skip_word_tier {
                None
            } else if p.flags.any(Flags::FULL_MATRIX) {
                simd_score::score_full_batch_avx2(
                    p.query,
                    &subjects[..lane_count],
                    p.score_matrix,
                    bias,
                    p.flags.any(Flags::SEMI_GLOBAL),
                    &mut scratch.score16,
                )
                .or_else(|| {
                    simd_score_portable::score_full_batch_portable_i16(
                        p.query,
                        &subjects[..lane_count],
                        p.score_matrix,
                        bias,
                        p.flags.any(Flags::SEMI_GLOBAL),
                        &mut scratch.score16_portable,
                    )
                })
            } else {
                simd_score::score_batch_avx2(
                    p.query,
                    &lanes[..lane_count],
                    p.score_matrix,
                    bias,
                    p.flags.any(Flags::SEMI_GLOBAL),
                    &mut scratch.score16,
                )
                .or_else(|| {
                    banded_score_pair::<true>(
                        p.query,
                        &lanes[..lane_count],
                        p.score_matrix,
                        bias,
                        p.flags.any(Flags::SEMI_GLOBAL),
                        &mut scratch.endpoint,
                    )
                    .map(|(scores, overflow_mask)| {
                        let mut wide = [0i32; 16];
                        wide.copy_from_slice(&scores[..16]);
                        simd_score::BatchScores {
                            scores: wide,
                            overflow_mask: overflow_mask as u16,
                            len: lane_count,
                        }
                    })
                })
                .or_else(|| {
                    simd_score_portable::score_batch_portable_i16(
                        p.query,
                        &lanes[..lane_count],
                        p.score_matrix,
                        bias,
                        p.flags.any(Flags::SEMI_GLOBAL),
                        &mut scratch.score16_portable,
                    )
                })
            };
            let Some(batch) = batch else {
                for &target in &lane_targets[..lane_count] {
                    let (d_begin, d_end) = if p.flags.any(Flags::FULL_MATRIX) {
                        (-(target.seq.len() as i32 - 1), p.query.len() as i32)
                    } else {
                        (target.d_begin, target.d_end)
                    };
                    let score = fallback_sw_score(
                        p.query,
                        target.seq.as_ref(),
                        d_begin,
                        d_end,
                        p,
                        bias,
                        None,
                        1,
                        &mut scratch.score,
                    );
                    if fallback_saturates(p, score) {
                        overflow.push_back(target.clone());
                        continue;
                    }
                    if let Some(hsp) = score_only_hsp(target, score, d_begin, d_end, p) {
                        out.push(hsp);
                    }
                }
                continue;
            };
            debug_assert_eq!(batch.len, lane_count);
            for (lane, &target) in lane_targets[..lane_count].iter().enumerate() {
                let (d_begin, d_end) = if p.flags.any(Flags::FULL_MATRIX) {
                    (-(target.seq.len() as i32 - 1), p.query.len() as i32)
                } else {
                    (target.d_begin, target.d_end)
                };
                if batch.overflow_mask & (1 << lane) != 0
                    && p.swipe_bin >= 0
                    && p.swipe_bin as usize % SCORE_BINS == 1
                {
                    overflow.push_back(target.clone());
                    continue;
                }
                let score = if batch.overflow_mask & (1 << lane) != 0 {
                    banded_sw_cbs_score(
                        p.query,
                        target.seq.as_ref(),
                        d_begin,
                        d_end,
                        p.score_matrix,
                        bias,
                        None,
                        1,
                        &mut scratch.score,
                    )
                } else {
                    batch.scores[lane]
                };
                if p.flags.any(Flags::FULL_MATRIX)
                    && p.swipe_bin >= 0
                    && p.swipe_bin as usize % SCORE_BINS == 0
                    && score >= 255
                {
                    overflow.push_back(target.clone());
                    continue;
                }
                if let Some(hsp) = score_only_hsp(target, score, d_begin, d_end, p) {
                    out.push(hsp);
                }
            }
        }
        return out;
    }

    // Final-pass traceback uses the same vector recurrence as score-only
    // SWIPE, but records one compact trace byte per live lane/cell.
    // Upstream's COORDS-only high bins are deliberately *not* traceback
    // configurations: VectorRowCounter records the best end cell and the
    // reversed pass recovers the begin cell. Keep that path trace-free here.
    let full_dummy_rows = p.v == HspValues::NONE && p.flags.any(Flags::FULL_MATRIX);
    if full_dummy_rows
        || (p.v.only(HspValues::COORDS) && p.swipe_bin >= SCORE_BINS as i32 && !p.approx_backtrace)
    {
        let score_bin = p.swipe_bin.max(0) as usize % SCORE_BINS;
        let lane_width = match score_bin {
            0 => 32,
            1 => 16,
            _ => 1,
        };

        // Full-matrix byte/word tiers: one refilling pass over all targets
        // (upstream `AsyncTargetBuffer`), where the architecture has it.
        // Results come back in target order, exactly as the batched loop
        // below would produce them.
        if p.flags.any(Flags::FULL_MATRIX) && score_bin < 2 {
            let live: Vec<&DpTarget> = subject_begin
                .iter()
                .filter(|target| !target.blank() && !target.seq.is_empty())
                .collect();
            if p.reverse_targets {
                if scratch.endpoint_reversed_all.len() < live.len() {
                    scratch.endpoint_reversed_all.resize_with(live.len(), Vec::new);
                }
                for (reversed, target) in scratch.endpoint_reversed_all.iter_mut().zip(&live) {
                    reversed.clear();
                    reversed.extend(target.seq.iter().rev().copied());
                }
            }
            let reversed_all = &scratch.endpoint_reversed_all;
            let score_targets: Vec<simd_trace::TraceTarget<'_>> = live
                .iter()
                .enumerate()
                .map(|(index, target)| {
                    let subject = if p.reverse_targets {
                        reversed_all[index].as_slice()
                    } else {
                        target.seq.as_ref()
                    };
                    simd_trace::TraceTarget {
                        subject,
                        d_begin: -(subject.len() as i32 - 1),
                        d_end: p.query.len() as i32,
                        matrix: target.matrix.as_deref(),
                        matrix_scale: target.matrix_scale(),
                    }
                })
                .collect();
            let mut results = std::mem::take(&mut scratch.endpoint_many);
            let done = if let Some(precomputed) = precomputed {
                debug_assert!(full_dummy_rows && !p.reverse_targets);
                results.clear();
                results.extend(
                    subject_begin
                        .iter()
                        .zip(precomputed)
                        .filter(|(target, _)| !target.blank() && !target.seq.is_empty())
                        .map(|(_, result)| {
                            unpack_stream_result(result.load(std::sync::atomic::Ordering::Relaxed))
                        }),
                );
                true
            } else {
                simd_endpoint::endpoint_full_many(
                    p.query,
                    &score_targets,
                    p.score_matrix,
                    bias,
                    p.flags.any(Flags::SEMI_GLOBAL),
                    p.cbs_matrix_scale,
                    !full_dummy_rows,
                    score_bin,
                    &mut scratch.endpoint,
                    &mut results,
                )
            };
            if done {
                let mut tables_agree = None;
                for (index, &target) in live.iter().enumerate() {
                    let (endpoint, saturated) = results[index];
                    if saturated {
                        // The refilling kernel ends a lane at the column whose
                        // best cell reaches the lane maximum, and reports that
                        // column as the end.
                        record_saturation_column(
                            target,
                            endpoint.subject_end.max(0) as u32,
                            p,
                            &mut tables_agree,
                            &mut scratch.saturation_columns,
                        );
                        overflow.push_back(target.clone());
                        continue;
                    }
                    let sw = SwResult {
                        score: endpoint.score,
                        query_end: endpoint.query_end,
                        subject_end: endpoint.subject_end,
                        ..Default::default()
                    };
                    let score_target = score_targets[index];
                    if let Some(hsp) =
                        endpoint_hsp(target, score_target.d_begin, score_target.d_end, sw, p)
                    {
                        out.push(hsp);
                    }
                }
            }
            scratch.endpoint_many = results;
            if done {
                return out;
            }
        }

        for chunk in subject_begin.chunks(lane_width) {
            let mut lane_targets = [&subject_begin[0]; 32];
            let mut lane_count = 0usize;
            for target in chunk {
                if !target.blank() && !target.seq.is_empty() {
                    lane_targets[lane_count] = target;
                    lane_count += 1;
                }
            }
            if lane_count == 0 {
                continue;
            }

            if p.reverse_targets {
                for (lane, target) in lane_targets[..lane_count].iter().enumerate() {
                    scratch.endpoint_reversed[lane].clear();
                    scratch.endpoint_reversed[lane].extend(target.seq.iter().rev().copied());
                }
            }

            let mut score_targets = [simd_trace::TraceTarget {
                subject: &[],
                d_begin: 0,
                d_end: 0,
                matrix: None,
                matrix_scale: 1,
            }; 32];
            for (lane, target) in lane_targets[..lane_count].iter().enumerate() {
                let subject = if p.reverse_targets {
                    scratch.endpoint_reversed[lane].as_slice()
                } else {
                    target.seq.as_ref()
                };
                let (d_begin, d_end) = if p.flags.any(Flags::FULL_MATRIX) {
                    (-(subject.len() as i32 - 1), p.query.len() as i32)
                } else {
                    (target.d_begin, target.d_end)
                };
                score_targets[lane] = simd_trace::TraceTarget {
                    subject,
                    d_begin,
                    d_end,
                    matrix: target.matrix.as_deref(),
                    matrix_scale: target.matrix_scale(),
                };
            }

            let batch = match (score_bin, p.flags.any(Flags::FULL_MATRIX)) {
                (0, true) => simd_endpoint::endpoint_full_batch_avx2_i8_with_row_counter(
                    p.query,
                    &score_targets[..lane_count],
                    p.score_matrix,
                    bias,
                    p.flags.any(Flags::SEMI_GLOBAL),
                    p.cbs_matrix_scale,
                    !full_dummy_rows,
                    &mut scratch.endpoint,
                ),
                (1, true) => simd_endpoint::endpoint_full_batch_avx2_i16_with_row_counter(
                    p.query,
                    &score_targets[..lane_count],
                    p.score_matrix,
                    bias,
                    p.flags.any(Flags::SEMI_GLOBAL),
                    p.cbs_matrix_scale,
                    !full_dummy_rows,
                    &mut scratch.endpoint,
                ),
                (0, false) => simd_endpoint::endpoint_batch_avx2_i8(
                    p.query,
                    &score_targets[..lane_count],
                    p.score_matrix,
                    bias,
                    p.flags.any(Flags::SEMI_GLOBAL),
                    &mut scratch.endpoint,
                ),
                (1, false) => simd_endpoint::endpoint_batch_avx2_i16(
                    p.query,
                    &score_targets[..lane_count],
                    p.score_matrix,
                    bias,
                    p.flags.any(Flags::SEMI_GLOBAL),
                    &mut scratch.endpoint,
                ),
                _ if full_dummy_rows => None,
                _ => simd_endpoint::endpoint_batch_i32(
                    p.query,
                    &score_targets[..lane_count],
                    p.score_matrix,
                    bias,
                    &mut scratch.endpoint,
                ),
            };

            if let Some(batch) = batch {
                debug_assert_eq!(batch.len, lane_count);
                for (lane, &target) in lane_targets[..lane_count].iter().enumerate() {
                    if batch.overflow_mask & (1 << lane) != 0 {
                        // As in upstream, a saturated byte/word lane is
                        // replayed by the next score-width bin.
                        overflow.push_back(target.clone());
                        continue;
                    }
                    let endpoint = batch.endpoints[lane];
                    let sw = SwResult {
                        score: endpoint.score,
                        query_end: endpoint.query_end,
                        subject_end: endpoint.subject_end,
                        ..Default::default()
                    };
                    let score_target = score_targets[lane];
                    if let Some(hsp) =
                        endpoint_hsp(target, score_target.d_begin, score_target.d_end, sw, p)
                    {
                        out.push(hsp);
                    }
                }
                continue;
            }

            // Unsupported CPU/argument shapes retain the exact scalar
            // no-trace recurrence. Adjusted matrices are handled in SIMD and
            // do not force an ordinary lane in the same batch to scalar.
            for (lane, &target) in lane_targets[..lane_count].iter().enumerate() {
                let score_target = score_targets[lane];
                let sw = if full_dummy_rows {
                    full_score_endpoint(target, p, score_bin, &mut scratch.score)
                } else {
                    banded_sw_cbs_endpoint(
                        p.query,
                        score_target.subject,
                        score_target.d_begin,
                        score_target.d_end,
                        p.score_matrix,
                        bias,
                        target.matrix.as_deref(),
                        target.matrix_scale(),
                        &mut scratch.score,
                    )
                };
                // A byte/word SIMD lane saturates at this score whether or not
                // it carries dummy rows; the scalar fallback must promote the
                // same targets (and in the same order) as the vector kernels
                // and upstream, or FULL_MATRIX output order changes (C-2).
                if score_bin < 2
                    && sw.score
                        >= if p.flags.any(Flags::SEMI_GLOBAL) {
                            [127, 32767][score_bin]
                        } else {
                            [255, 65535][score_bin]
                        }
                {
                    overflow.push_back(target.clone());
                    continue;
                }
                if let Some(hsp) =
                    endpoint_hsp(target, score_target.d_begin, score_target.d_end, sw, p)
                {
                    out.push(hsp);
                }
            }
        }
        return out;
    }

    if let Some(out) = full_matrix_stat_swipe(subject_begin, overflow, p, bias, scratch) {
        return out;
    }
    if let Some(out) = banded_stat_swipe(subject_begin, overflow, p, bias, scratch) {
        return out;
    }

    if p.v != HspValues::NONE {
        let score_bin = p.swipe_bin.max(0) as usize % SCORE_BINS;
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        let avx2 = crate::util::simd::avx2();
        #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
        let avx2 = false;
        let lane_width = if !avx2 && simd_trace_narrow_portable::available() {
            simd_trace_narrow_portable::lane_width(score_bin)
        } else {
            match score_bin {
                0 => 32,
                1 => 16,
                _ => 8,
            }
        };
        let mut reversed_sequences: [Vec<Letter>; 32] = std::array::from_fn(|_| Vec::new());
        let mut tables_agree = None;
        for chunk in subject_begin.chunks(lane_width) {
            // These are fixed-width upstream SIMD lanes. Stack storage avoids
            // allocator traffic for lane references and TraceTarget metadata
            // in every final-pass batch.
            let mut lane_targets = [&subject_begin[0]; 32];
            let mut lane_count = 0usize;
            for target in chunk {
                if !target.blank() && !target.seq.is_empty() {
                    lane_targets[lane_count] = target;
                    lane_count += 1;
                }
            }
            if lane_count == 0 {
                continue;
            }
            if p.reverse_targets {
                for (lane, target) in lane_targets[..lane_count].iter().enumerate() {
                    reversed_sequences[lane].clear();
                    reversed_sequences[lane].extend(target.seq.iter().rev().copied());
                }
            }
            let mut trace_targets = [simd_trace::TraceTarget {
                subject: &[],
                d_begin: 0,
                d_end: 0,
                matrix: None,
                matrix_scale: 1,
            }; 32];
            for (lane, target) in lane_targets[..lane_count].iter().enumerate() {
                let subject = if p.reverse_targets {
                    reversed_sequences[lane].as_slice()
                } else {
                    target.seq.as_ref()
                };
                let (d_begin, d_end) = if p.flags.any(Flags::FULL_MATRIX) {
                    (-(subject.len() as i32 - 1), p.query.len() as i32)
                } else {
                    (target.d_begin, target.d_end)
                };
                trace_targets[lane] = simd_trace::TraceTarget {
                    subject,
                    d_begin,
                    d_end,
                    matrix: target.matrix.as_deref(),
                    matrix_scale: target.matrix_scale(),
                };
            }
            let lane_targets = &lane_targets[..lane_count];
            let trace_targets = &trace_targets[..lane_count];
            // A lone target (the common case in alternative-HSP rounds, which
            // realign one target after another) wastes all other SIMD lanes,
            // and the per-lane bookkeeping of the i32 tier costs more than a
            // scalar recurrence. Upstream runs its i32 tier on one channel too.
            // The scalar recurrence gives the same results and the same
            // narrow-tier promotions; see `scalar_trace_lane`.
            // Without any narrow trace kernel (no SIMD level), the scalar
            // model of the portable kernel's rules covers every batch it can.
            let no_trace_kernel =
                !crate::util::simd::avx2() && !simd_trace_narrow_portable::available();
            if lane_count == 1 || score_bin == 2 || no_trace_kernel {
                let semi_global = p.flags.any(Flags::SEMI_GLOBAL);
                let plans: Option<Vec<ScalarLane>> = trace_targets
                    .iter()
                    .map(|t| scalar_lane_plan(p.query, t, p.score_matrix, bias, score_bin, semi_global))
                    .collect();
                if let Some(plans) = plans {
                    let byte_table: [i32; 32 * 32] =
                        std::array::from_fn(|k| i32::from(p.score_matrix.matrix8()[k]));
                    for ((&target, trace_target), plan) in
                        lane_targets.iter().zip(trace_targets).zip(plans)
                    {
                        let semi_global_i32 = if semi_global && score_bin == 2 {
                            simd_trace_narrow_portable::trace_semi_global_i32(
                                p.query,
                                trace_target,
                                p.score_matrix,
                                bias,
                            )
                        } else {
                            None
                        };
                        let sw = match plan {
                            _ if semi_global_i32.is_some() => semi_global_i32,
                            ScalarLane::Overflow => None,
                            ScalarLane::Run(table) => {
                                let sw = banded_sw_table_range(
                                    p.query,
                                    trace_target.subject,
                                    trace_target.d_begin,
                                    trace_target.d_end,
                                    match table {
                                        ScalarTable::Byte => &byte_table,
                                        ScalarTable::Word => p.score_matrix.matrix32(),
                                    },
                                    p.score_matrix,
                                    bias,
                                    target.matrix.as_deref(),
                                    trace_target.matrix_scale,
                                    &mut scratch.traceback,
                                );
                                // A byte/word lane saturates exactly when some
                                // cell, hence the best cell, reaches 255/65535.
                                let limit = [255, 65535, i32::MAX][score_bin];
                                (score_bin == 2 || sw.score < limit).then_some(sw)
                            }
                        };
                        let Some(sw) = sw else {
                            overflow.push_back(target.clone());
                            continue;
                        };
                        if let Some(hsp) = traceback_hsp(
                            target,
                            trace_target.subject,
                            trace_target.d_begin,
                            trace_target.d_end,
                            sw,
                            p,
                        ) {
                            out.push(hsp);
                        }
                    }
                    continue;
                }
            }
            let mut narrow_saturation: Option<[u32; 16]> = None;
            let Some(batch) = simd_trace::trace_batch_tier_avx2(
                p.query,
                trace_targets,
                p.score_matrix,
                bias,
                score_bin,
                p.flags.any(Flags::SEMI_GLOBAL),
            )
            .or_else(|| {
                let narrow = match score_bin {
                    0 => simd_trace_narrow_portable::trace_batch_i8(
                        p.query,
                        trace_targets,
                        p.score_matrix,
                        bias,
                        p.flags.any(Flags::SEMI_GLOBAL),
                    ),
                    1 => simd_trace_narrow_portable::trace_batch_i16(
                        p.query,
                        trace_targets,
                        p.score_matrix,
                        bias,
                        p.flags.any(Flags::SEMI_GLOBAL),
                    ),
                    _ => None,
                };
                narrow.map(|batch| {
                    narrow_saturation = Some(batch.saturation_columns);
                    simd_trace::TraceBatch {
                        results: batch.results,
                        overflow_mask: batch.overflow_mask,
                    }
                })
            })
            .or_else(|| {
                simd_trace_portable::trace_batch_portable(
                    p.query,
                    trace_targets,
                    p.score_matrix,
                    bias,
                )
                .map(|results| simd_trace::TraceBatch {
                    results,
                    overflow_mask: 0,
                })
            }) else {
                // Runtime fallback is handled by the scalar loop below. This
                // only occurs on a non-AVX2 host or unsupported input.
                for (&target, trace_target) in lane_targets.iter().zip(trace_targets) {
                    let sw = fallback_sw_range(
                        p.query,
                        trace_target.subject,
                        trace_target.d_begin,
                        trace_target.d_end,
                        p,
                        bias,
                        target.matrix.as_deref(),
                        target.matrix_scale(),
                        &mut scratch.traceback,
                    );
                    if fallback_saturates(p, sw.score) {
                        overflow.push_back(target.clone());
                        continue;
                    }
                    if let Some(hsp) = traceback_hsp(
                        target,
                        trace_target.subject,
                        trace_target.d_begin,
                        trace_target.d_end,
                        sw,
                        p,
                    ) {
                        out.push(hsp);
                    }
                }
                continue;
            };
            for (lane, ((&target, trace_target), sw)) in lane_targets
                .iter()
                .zip(trace_targets)
                .zip(batch.results)
                .enumerate()
            {
                if batch.overflow_mask & (1 << lane) != 0 {
                    // The portable narrow kernels report where a local lane
                    // saturated: the full-matrix output order needs nothing
                    // else (see `record_saturation_column`).
                    // These kernels add no query bias to adjusted lanes; the
                    // scalar model does, so such lanes keep the model.
                    if let Some(columns) = narrow_saturation
                        .as_ref()
                        .filter(|_| bias.is_empty() || !target.adjusted_matrix())
                    {
                        record_saturation_column(
                            target,
                            columns[lane],
                            p,
                            &mut tables_agree,
                            &mut scratch.saturation_columns,
                        );
                    }
                    overflow.push_back(target.clone());
                    continue;
                }
                if let Some(hsp) = traceback_hsp(
                    target,
                    trace_target.subject,
                    trace_target.d_begin,
                    trace_target.d_end,
                    sw,
                    p,
                ) {
                    out.push(hsp);
                }
            }
        }
        return out;
    }

    for target in subject_begin {
        if target.blank() || target.seq.is_empty() {
            continue;
        }
        let mut reversed_seq;
        let target_seq: &[Letter] = if p.reverse_targets {
            reversed_seq = target.seq.to_vec();
            reversed_seq.reverse();
            reversed_seq.as_slice()
        } else {
            target.seq.as_ref()
        };
        let (d_begin, d_end) = if p.flags.any(Flags::FULL_MATRIX) {
            (-(target_seq.len() as i32 - 1), p.query.len() as i32)
        } else {
            (target.d_begin, target.d_end)
        };
        if p.v == HspValues::NONE {
            let sw_score = fallback_sw_score(
                p.query,
                target_seq,
                d_begin,
                d_end,
                p,
                bias,
                target.matrix.as_deref(),
                target.matrix_scale(),
                &mut scratch.score,
            );
            if fallback_saturates(p, sw_score) {
                overflow.push_back(target.clone());
                continue;
            }
            if let Some(hsp) = score_only_hsp(target, sw_score, d_begin, d_end, p) {
                out.push(hsp);
            }
            continue;
        }
        let sw = fallback_sw_range(
            p.query,
            target_seq,
            d_begin,
            d_end,
            p,
            bias,
            target.matrix.as_deref(),
            target.matrix_scale(),
            &mut scratch.traceback,
        );
        if fallback_saturates(p, sw.score) {
            overflow.push_back(target.clone());
            continue;
        }
        if let Some(hsp) = traceback_hsp(target, target_seq, d_begin, d_end, sw, p) {
            out.push(hsp);
        }
    }
    out
}

pub fn swipe_threads(
    begin: &[DpTarget],
    overflow: &mut TargetVec,
    round: i32,
    bin: usize,
    p: &Params<'_>,
) -> Vec<Hsp> {
    match swipe_threads_with_config(begin, overflow, round, bin, p) {
        Ok(output) => output,
        Err(error) => {
            if let Some(sink) = &p.error_sink {
                sink.record(error);
                Vec::new()
            } else {
                panic!("{error}");
            }
        }
    }
}

pub fn swipe_threads_with_config(
    begin: &[DpTarget],
    overflow: &mut TargetVec,
    _round: i32,
    bin: usize,
    p: &Params<'_>,
) -> Result<Vec<Hsp>, String> {
    if begin.is_empty() {
        return Ok(Vec::new());
    }

    // Non-PARALLEL Source calls use the actual parent pool pointer, or
    // dispatch directly when it is null. Explicit Rayon callers adapt their
    // existing execution pool; foreign worker threads never start global Rayon.
    let avx2 = crate::util::simd::avx2();
    // Lanes per upstream SWIPE call (the order model `ORDER_CHANNELS`; bins
    // 2/5 only use it as the PARALLEL fetch size below).
    let channels = [ORDER_CHANNELS[0], ORDER_CHANNELS[1], 4][bin % SCORE_BINS];
    if p.flags.any(Flags::PARALLEL) {
        use std::sync::atomic::{AtomicUsize, Ordering};
        let mut timer = crate::util::log_stream::TaskTimer::with_msg(
            "Banded swipe (run)",
            p.target_parallel_verbosity,
        );
        let workers = if p.threads_align == 0 {
            rayon::current_num_threads()
        } else {
            p.threads_align as usize
        };
        let next = AtomicUsize::new(0);
        // Upstream workers pull targets one lane at a time from the shared
        // counter. The 128-bit endpoint kernels (NEON, and SSE4.1 on x86
        // hosts without AVX2) are 32/16 lanes wide and refill lanes within
        // one call, so hand out a few lane-widths at a time: with only
        // `channels` (16/8) targets per call half the byte lanes stayed idle.
        // Worker merge order is scheduling-dependent here anyway, as
        // upstream's; callers order the results.
        // AVX2 hosts run 32/16/8-lane batched kernels: one batch per fetch.
        let refilling = !avx2
            && cfg!(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))
            && bin % SCORE_BINS < 2;
        let fetch = if refilling {
            channels * 4
        } else if avx2 {
            channels * 2
        } else {
            channels
        };
        let monitor = crate::output::live_sink::current_monitor();
        // Ranges of the refilling score-only kernel: compute the kernel
        // results as one stream per worker first (see `full_many_stream`),
        // then post-process the same ranges as before.
        let stream = refilling && full_many_streamable(p);
        let work = || STREAM_RESULTS.with(|cell| {
            // The stream results are reused across calls (one slot per
            // target); a nested call on this thread (work stealing) gets its
            // own buffer.
            let mut guard = cell.try_borrow_mut().ok();
            let mut owned = Vec::new();
            let buffer: &mut Vec<AtomicU64> = guard.as_deref_mut().unwrap_or(&mut owned);
            let precomputed = if stream {
                if buffer.len() < begin.len() {
                    buffer.resize_with(begin.len(), || AtomicU64::new(0));
                }
                let results = &buffer[..begin.len()];
                full_many_stream(begin, p, workers, results).then_some(results)
            } else {
                None
            };
            (0..workers)
                .into_par_iter()
                .map(|_| {
                    let _progress_scope = crate::output::live_sink::enter(monitor.clone());
                    let mut output = Vec::new();
                    let mut local_overflow = TargetVec::default();
                    loop {
                        let first = next.fetch_add(fetch, Ordering::Relaxed);
                        if first >= begin.len() {
                            break;
                        }
                        let range = first..(first + fetch).min(begin.len());
                        output.extend(match precomputed {
                            Some(precomputed) => dispatch_swipe_precomputed(
                                &begin[range.clone()],
                                &mut local_overflow,
                                p,
                                &precomputed[range],
                            ),
                            None => dispatch_swipe(&begin[range], &mut local_overflow, p),
                        });
                    }
                    (output, local_overflow)
                })
                .collect::<Vec<_>>()
        });
        let results = if workers == rayon::current_num_threads() {
            work()
        } else {
            rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()
                .map_err(|error| format!("Error creating alignment threads: {error}"))?
                .install(work)
        };
        timer.go(Some("Banded swipe (merge)"));
        let mut output = Vec::new();
        for (mut local_output, local_overflow) in results {
            output.append(&mut local_output);
            overflow.push_back_vec(&local_overflow);
        }
        return Ok(output);
    }
    if p.task_pool.is_none() && !p.rayon_task_pool {
        return Ok(dispatch_swipe(begin, overflow, p));
    }
    let mut ranges = Vec::new();
    let mut task_begin = 0usize;
    let mut task_cells = 0i64;
    let mut i = 0usize;
    // Source task ranges advance by `ScoreTraits<Sv>::CHANNELS`, which is 1
    // for the int32_t bins 2/5 (the port's wider 32-bit kernels are an
    // implementation detail and must not move task boundaries).
    let task_channels = if bin % SCORE_BINS == 2 { 1 } else { channels };
    while i < begin.len() {
        let end = (i + task_channels).min(begin.len());
        task_cells = task_cells.saturating_add(
            begin[i..end]
                .iter()
                .map(|target| target.cells(p.flags, p.query.len() as i32))
                .sum::<i64>(),
        );
        i = end;
        if task_cells >= p.swipe_task_size {
            ranges.push(task_begin..i);
            task_begin = i;
            task_cells = 0;
        }
    }

    // Upstream avoids the task pool entirely unless at least one range hit
    // the threshold. This matters for the many small per-query SWIPE calls.
    if ranges.is_empty() {
        p.inc_stat(StatValue::SwipeTasksTotal, 1);
        return Ok(dispatch_swipe(begin, overflow, p));
    }
    if task_begin < begin.len() {
        ranges.push(task_begin..begin.len());
    }
    p.inc_stat(StatValue::SwipeTasksTotal, ranges.len() as i64);
    p.inc_stat(StatValue::SwipeTasksAsync, ranges.len() as i64);

    if let Some(pool) = &p.task_pool {
        let settings = Arc::new(OwnedSwipeParams::new(p, pool)?);
        let results = Arc::new(Mutex::new((Vec::new(), TargetVec::default())));
        let tasks = crate::util::parallel::TaskSet::new(&pool.pool, 0);
        let monitor = crate::output::live_sink::current_monitor();
        if let Some(monitor) = &monitor {
            monitor.enqueue_dp(ranges.len());
        }
        for range in ranges {
            // DpTarget clones only range metadata and its Arc sequence/matrix
            // owners. No target sequence Vec is duplicated for child work.
            let targets = begin[range].to_vec();
            let settings = Arc::clone(&settings);
            let results = Arc::clone(&results);
            let monitor = monitor.clone();
            tasks.enqueue(move || {
                if let Some(monitor) = &monitor {
                    monitor.start_dp();
                }
                let _progress = crate::output::live_sink::enter(monitor);
                let params = settings.params();
                let mut local_overflow = TargetVec::default();
                let mut output = dispatch_swipe(&targets, &mut local_overflow, &params);
                // Source merges completed child ranges under one mutex. The
                // waiting outer worker also executes this priority-zero set.
                let mut results = results.lock().unwrap();
                results.0.append(&mut output);
                results.1.push_back_vec(&local_overflow);
            });
        }
        tasks.run();
        let mut results = results.lock().unwrap();
        overflow.push_back_vec(&results.1);
        return Ok(std::mem::take(&mut results.0));
    }

    let monitor = crate::output::live_sink::current_monitor();
    if let Some(monitor) = &monitor {
        monitor.enqueue_dp(ranges.len());
    }
    // Source swipe_task splices HSPs and overflow as each range completes,
    // under one mutex. Indexed collect would instead impose input-range order.
    let results = Mutex::new((Vec::new(), TargetVec::default()));
    ranges.into_par_iter().for_each(|range| {
        if let Some(monitor) = &monitor {
            monitor.start_dp();
        }
        let _progress_scope = crate::output::live_sink::enter(monitor.clone());
        let mut local_overflow = TargetVec::default();
        let mut output = dispatch_swipe(&begin[range], &mut local_overflow, p);
        let mut results = results.lock().unwrap();
        results.0.append(&mut output);
        results.1.push_back_vec(&local_overflow);
    });
    let (output, local_overflow) = results.into_inner().unwrap();
    overflow.push_back_vec(&local_overflow);
    Ok(output)
}

/// Whether the full-matrix byte (`score_bin` 0) / word (1) kernels can
/// represent the gap penalties in a lane without wrapping. The 32-bit tier
/// always can.
pub(crate) fn full_matrix_gaps_fit(matrix: &ScoreMatrix, score_bin: usize) -> bool {
    let max = match score_bin {
        0 => i8::MAX as i32,
        1 => i16::MAX as i32,
        _ => return true,
    };
    let open = matrix.gap_open().checked_add(matrix.gap_extend());
    let extend = matrix.gap_extend();
    matches!(open, Some(open) if (0..=max).contains(&open)) && (0..=max).contains(&extend)
}

pub fn swipe_bin(
    bin: usize,
    begin: &mut [DpTarget],
    round: i32,
    p: &mut Params<'_>,
) -> (Vec<Hsp>, TargetVec) {
    if begin.is_empty() {
        return (Vec::new(), TargetVec::default());
    }
    if p.flags.any(Flags::FULL_MATRIX)
        && !full_matrix_gaps_fit(p.score_matrix, bin % SCORE_BINS)
    {
        // Upstream `full_swipe.h:156` narrows `gap_open + gap_extend` into
        // the byte/word lane and wraps (garbage scores, spurious hits; see
        // UPSTREAM_BUGS.md). A penalty that does not fit the tier cannot be
        // represented by its kernels at all, so skip the tier and promote
        // every target, as the banded kernel does per lane.
        let mut overflow = TargetVec::default();
        overflow.reserve(begin.len() as i64);
        for target in begin.iter() {
            overflow.push_back(target.clone());
        }
        return (Vec::new(), overflow);
    }
    let timer = Instant::now();
    let extension_stat = match bin % SCORE_BINS {
        0 => StatValue::Ext8,
        1 => StatValue::Ext16,
        _ => StatValue::Ext32,
    };
    p.inc_stat(extension_stat, begin.len() as i64);
    let cells = begin
        .iter()
        .map(|target| {
            if p.flags.any(Flags::FULL_MATRIX) {
                p.query.len() as i64 * target.seq.len() as i64
            } else {
                p.query.len() as i64 * (target.d_end - target.d_begin).max(0) as i64
            }
        })
        .sum::<i64>();
    p.inc_stat(StatValue::GrossDpCells, cells);
    p.inc_stat(StatValue::NetDpCells, cells);
    let mut overflow = TargetVec::default();
    if !p.flags.any(Flags::FULL_MATRIX) {
        sort(begin, p.band_bin, p.col_bin);
    }
    let out = swipe_threads(begin, &mut overflow, round, bin, p);
    let time_stat = if p.v.any(HspValues::TRANSCRIPT) {
        StatValue::TimeTracebackSw
    } else {
        StatValue::TimeSw
    };
    p.inc_stat(
        time_stat,
        timer.elapsed().as_micros().min(i64::MAX as u128) as i64,
    );
    (out, overflow)
}

pub fn recompute_reversed(hsps: &mut [Hsp], p: &mut Params<'_>) -> Vec<Hsp> {
    let mut dp_targets = targets();
    let qlen = p.query.len() as i32;

    for hsp in hsps.iter() {
        let qcov = hsp.query_cover_percent(p.query_source_len as u32);
        let tcov = hsp.subject_cover(hsp.target_seq.len() as i32);
        let qcov_filter = if p.query_or_target_cover > 0.0 {
            p.query_or_target_cover
        } else {
            p.query_cover
        };
        let tcov_filter = if p.query_or_target_cover > 0.0 {
            p.query_or_target_cover
        } else {
            p.subject_cover
        };
        let (query_min_len, subject_min_len) =
            hsp.min_range_len(qcov_filter, tcov_filter, qlen, hsp.target_seq.len() as i32);
        let qa = stats::approx_id(hsp.score, query_min_len, 0);
        let ta = stats::approx_id(hsp.score, subject_min_len, 0);
        if qcov < p.query_cover
            || tcov < p.subject_cover
            || qcov.max(tcov) < p.query_or_target_cover
            || (p.query_or_target_cover == 0.0 && qa.min(ta) < p.approx_min_id)
            || (p.query_or_target_cover > 0.0 && qa.max(ta) < p.approx_min_id)
        {
            continue;
        }
        let tlen = hsp.subject_range.end;
        if tlen <= 0 || hsp.swipe_bin < 0 {
            continue;
        }
        let reversed_seq = hsp.target_seq[..tlen as usize].to_vec();
        let band = if p.flags.any(Flags::FULL_MATRIX) {
            qlen
        } else {
            hsp.d_end - hsp.d_begin
        };
        let b = bin(
            p.v,
            band,
            hsp.score,
            0,
            i64::MAX,
            0,
            mismatch_est(hsp.query_range.end, tlen, hsp.length, p.v),
            p.cutoff_score_8bit,
            p.max_swipe_dp,
            p.approx_backtrace,
        )
        .max(hsp.swipe_bin as usize);
        debug_assert!(b >= SCORE_BINS);
        if b >= BINS {
            continue;
        }
        let mut carry_over = CarryOver::new(
            hsp.query_range.end,
            hsp.subject_range.end,
            hsp.identities,
            hsp.length,
        );
        if p.flags.any(Flags::SEMI_GLOBAL) {
            carry_over.score = hsp.score;
        }
        let mut target = DpTarget::new(
            reversed_seq,
            hsp.target_seq.len() as i32,
            geo::rev_diag(hsp.d_end - 1, qlen, tlen),
            geo::rev_diag(hsp.d_begin, qlen, tlen) + 1,
            hsp.swipe_target as i64,
            qlen,
            carry_over,
            Anchor::default(),
        );
        if let Some(matrix) = &hsp.matrix {
            target = target.with_matrix(matrix.clone(), p.cbs_matrix_scale);
        }
        dp_targets[b].push_back(target);
    }

    let mut reversed_query = p.query.to_vec();
    reversed_query.reverse();
    let reversed_query: Arc<[Letter]> = reversed_query.into();
    let reversed_bias: Option<Arc<[i8]>> = p
        .composition_bias
        .map(|bias| reversed_composition_bias(bias, p.query.len()).into());
    let task_pool = p
        .task_pool
        .as_ref()
        .map(|pool| pool.reversed(Arc::clone(&reversed_query), reversed_bias.clone()));
    let mut params = Params {
        query: &reversed_query,
        composition_bias: reversed_bias.as_deref(),
        task_pool,
        reverse_targets: true,
        target_max_len: 0,
        ..p.clone()
    };
    let mut out = Vec::new();
    let mut overflow_targets: Option<Targets> = None;
    for bin_idx in SCORE_BINS..BINS {
        params.target_max_len = dp_targets[bin_idx].max_len();
        params.swipe_bin = bin_idx as i32;
        let (mut bin_out, overflow) =
            swipe_bin(bin_idx, dp_targets[bin_idx].as_mut_slice(), 1, &mut params);
        if !overflow.empty() && bin_idx + 1 < BINS {
            let targets = overflow_targets.get_or_insert_with(targets);
            for target in overflow.as_slice() {
                for hsp in hsps.iter() {
                    if hsp.swipe_target as i64 == target.target_idx {
                        let mut overflow_target = DpTarget::new(
                            hsp.target_seq.clone(),
                            hsp.target_seq.len() as i32,
                            hsp.d_begin,
                            hsp.d_end,
                            hsp.swipe_target as i64,
                            p.query.len() as i32,
                            CarryOver::default(),
                            Anchor::default(),
                        );
                        if let Some(matrix) = &hsp.matrix {
                            overflow_target =
                                overflow_target.with_matrix(matrix.clone(), p.cbs_matrix_scale);
                        }
                        targets[bin_idx + 1].push_back(overflow_target);
                    }
                }
            }
        }
        out.append(&mut bin_out);
    }
    if let Some(overflow_targets) = overflow_targets {
        out.extend(swipe(&overflow_targets, p));
    }
    out
}

fn reversed_composition_bias(bias: &[i8], query_len: usize) -> Vec<i8> {
    let mut out: Vec<i8> = bias[..query_len.min(bias.len())].to_vec();
    out.reverse();
    out.extend(std::iter::repeat_n(0, 32));
    out
}

/// Semi-global (`--ext global`) targets that upstream's `bin()` puts in a
/// traceback-free COORDS bin (`SCORE_BINS..`) only because coordinates
/// without a transcript were requested are moved to a traceback bin.
/// Upstream scores them forward and then reports the score of the reversed
/// DP that recovers the start coordinates; without a zero floor that score
/// differs from the forward one, so the same hit got a different score,
/// e-value and alignment depending on the output fields and the sensitivity
/// (round 9 decision, UPSTREAM_BUGS.md). The traceback tiers give the forward
/// score and the traceback coordinates every other request gets.
///
/// A target goes to the traceback bin of its score width, or, if its DP
/// exceeds `max_swipe_dp`, to the 32-bit traceback bin
/// (`semi_global_traceback_bin`).
fn semi_global_traceback_bins(targets: &Targets, p: &Params<'_>) -> Option<Targets> {
    if !p.flags.any(Flags::SEMI_GLOBAL) || p.flags.any(Flags::FULL_MATRIX) {
        return None;
    }
    if (SCORE_BINS..BINS).all(|bin| targets[bin].empty()) {
        return None;
    }
    let mut out = self::targets();
    for bin in 0..BINS {
        for target in targets[bin].as_slice() {
            let to = if bin >= SCORE_BINS {
                semi_global_traceback_bin(target, bin - SCORE_BINS, p)
            } else {
                bin
            };
            out[to].push_back(target.clone());
        }
    }
    Some(out)
}

/// Traceback bin of a semi-global target whose score bin is `score_bin`.
/// Targets whose DP exceeds `max_swipe_dp` (round 11, R11-RV-1) take the
/// 32-bit bin, where each target is traced alone by the semi-global 32-bit
/// recurrence (`simd_trace_narrow_portable::trace_semi_global_i32`): one trace
/// byte per cell of that target, as the 32-bit traceback that upstream's
/// `bin()` already selects for them when a transcript is requested, and a
/// checkpointed trace above `SEMI_GLOBAL_I32_TRACE_CELLS` (round 12). In a
/// narrow SIMD batch their trace would take a byte per cell of the batch's
/// common band and lane. The result equals what the narrow semi-global tiers
/// give (they are batch independent and promote every saturating lane).
fn semi_global_traceback_bin(target: &DpTarget, score_bin: usize, p: &Params<'_>) -> usize {
    if target.cells(p.flags, p.query.len() as i32) > p.max_swipe_dp {
        SCORE_BINS - 1
    } else {
        score_bin
    }
}

/// Semi-global (`--ext global`) score-only requests (round 10, R10-RR-2):
/// the reported score of a semi-global hit is the score of the alignment
/// the traceback walk prints, which exceeds the DP end score when the walk
/// stops at a leading boundary gap (`semi_global_boundary_gap`). Score-only
/// requests therefore run with `HspValues::COORDS` in the traceback tiers,
/// so every output field set reports the same score. Since round 11 this
/// includes targets whose DP exceeds `max_swipe_dp`, which take the 32-bit
/// semi-global traceback (`semi_global_traceback_bin`); before, they kept
/// the score-only kernels (DP end score) while traceback fields aligned them
/// locally (R11-RV-1).
pub fn swipe(targets: &Targets, p: &mut Params<'_>) -> Vec<Hsp> {
    if p.v == HspValues::NONE
        && p.flags.any(Flags::SEMI_GLOBAL)
        && !p.flags.any(Flags::FULL_MATRIX)
        && (0..BINS).any(|bin| !targets[bin].empty())
    {
        let mut traced = self::targets();
        for bin in 0..BINS {
            for target in targets[bin].as_slice() {
                let to = semi_global_traceback_bin(target, bin % SCORE_BINS, p);
                traced[to.max(bin % SCORE_BINS)].push_back(target.clone());
            }
        }
        p.v = HspValues::COORDS;
        let out = swipe_bins(&traced, p);
        p.v = HspValues::NONE;
        return out;
    }
    swipe_bins(targets, p)
}

fn swipe_bins(targets: &Targets, p: &mut Params<'_>) -> Vec<Hsp> {
    let remapped = semi_global_traceback_bins(targets, p);
    let targets = remapped.as_ref().unwrap_or(targets);
    let mut result: (Vec<Hsp>, TargetVec) = (Vec::new(), TargetVec::default());
    let mut out = Vec::new();
    let mut out_tmp = Vec::new();
    for algo_bin in 0..ALGO_BINS {
        for score_bin in 0..SCORE_BINS {
            let bin = algo_bin * SCORE_BINS + score_bin;
            let mut round_targets = TargetVec::default();
            round_targets.reserve(targets[bin].size() + result.1.size());
            round_targets.push_back_vec(&targets[bin]);
            round_targets.push_back_vec(&result.1);
            p.target_max_len = round_targets.max_len();
            p.swipe_bin = bin as i32;
            result = swipe_bin(bin, round_targets.as_mut_slice(), 0, p);
            if algo_bin == 0 {
                out.append(&mut result.0);
            } else {
                out_tmp.append(&mut result.0);
            }
        }
        debug_assert!(result.1.empty());
    }
    if !out_tmp.is_empty() {
        out.append(&mut recompute_reversed(&mut out_tmp, p));
    }
    out
}

pub fn swipe_set(subjects: &SequenceSet, p: &mut Params<'_>) -> Vec<Hsp> {
    let b = bin(
        p.v,
        0,
        0,
        0,
        0,
        0,
        0,
        p.cutoff_score_8bit,
        p.max_swipe_dp,
        p.approx_backtrace,
    );
    let mut round_targets = TargetVec::default();
    round_targets.reserve(subjects.len() as i64);
    for i in 0..subjects.len() {
        let seq = subjects.get(i).to_vec();
        let qlen = p.query.len() as i32;
        let tlen = seq.len() as i32;
        round_targets.push_back(DpTarget::new(
            seq,
            tlen,
            -(tlen - 1),
            qlen,
            i as i64,
            qlen,
            CarryOver::default(),
            Anchor::default(),
        ));
    }
    let (mut out, overflow) = swipe_bin(b.min(BINS - 1), round_targets.as_mut_slice(), 0, p);
    if reversed(p.v) {
        out = recompute_reversed(&mut out, p);
    }
    if b < BINS - 1 && !overflow.empty() {
        let mut targets = targets();
        targets[b + 1] = overflow;
        out.extend(swipe(&targets, p));
    }
    out
}

/// Upstream's traceback-free full-matrix configurations (`SwipeConfig<false,
/// VectorRowCounter, Cell, IdMask>` in `swipe_wrapper.cpp:dispatch_swipe`):
/// bins `SCORE_BINS..BINS` of a FULL_MATRIX swipe whose HSP values need no
/// transcript. Round 0 carries identities/length (`ForwardCell`) if those are
/// requested, the reversed round 1 mismatches/gap openings (`BackwardCell`).
/// Memory is O(query length) instead of a trace byte per cell and lane.
///
/// Returns `None` (caller keeps the traceback kernels) where the scalar
/// recurrence is not known to reproduce the vector tier of this host
/// (`scalar_lane_plan`), and for semi-global alignment.
fn full_matrix_stat_swipe(
    subject_begin: &[DpTarget],
    overflow: &mut TargetVec,
    p: &Params<'_>,
    bias: &[i8],
    scratch: &mut DispatchScratch,
) -> Option<Vec<Hsp>> {
    if p.v == HspValues::NONE
        || p.swipe_bin < SCORE_BINS as i32
        || !p.flags.any(Flags::FULL_MATRIX)
        || p.flags.any(Flags::SEMI_GLOBAL)
        || !p.v.only(NO_TRACEBACK)
    {
        return None;
    }
    let score_bin = p.swipe_bin as usize % SCORE_BINS;
    let kind = if p.reverse_targets {
        if p.v.any(HspValues::MISMATCHES | HspValues::GAP_OPENINGS) {
            stat_full::StatKind::Backward
        } else {
            stat_full::StatKind::None
        }
    } else if p.v.any(HspValues::IDENT | HspValues::LENGTH) {
        stat_full::StatKind::Forward
    } else {
        stat_full::StatKind::None
    };
    let mut plans = Vec::with_capacity(subject_begin.len());
    for target in subject_begin {
        if target.blank() || target.seq.is_empty() {
            plans.push(None);
            continue;
        }
        let trace_target = simd_trace::TraceTarget {
            subject: target.seq.as_ref(),
            d_begin: -(target.seq.len() as i32 - 1),
            d_end: p.query.len() as i32,
            matrix: target.matrix.as_deref(),
            matrix_scale: target.matrix_scale(),
        };
        plans.push(Some(scalar_lane_plan(
            p.query,
            &trace_target,
            p.score_matrix,
            bias,
            score_bin,
            false,
        )?));
    }
    let byte_table: [i32; 32 * 32] =
        std::array::from_fn(|k| i32::from(p.score_matrix.matrix8()[k]));
    // Saturation limits of the vector tier (local: offset by the type minimum).
    let limit = [255, 65535, i32::MAX][score_bin];
    let go = p.score_matrix.gap_open() + p.score_matrix.gap_extend();
    let ge = p.score_matrix.gap_extend();
    fn oriented(target: &DpTarget, reverse: bool) -> std::borrow::Cow<'_, [Letter]> {
        if reverse {
            std::borrow::Cow::Owned(target.seq.iter().rev().copied().collect())
        } else {
            std::borrow::Cow::Borrowed(target.seq.as_ref())
        }
    }
    // All targets run in the lane kernel. Ordinary lanes share one table;
    // a target with its own (composition-adjusted) matrix brings its matrix
    // and scaled gap penalties into its lane, as `stat_full_sw` would get
    // them (upstream's per-lane target-matrix profile).
    let mut results: Vec<Option<stat_full::StatResult>> = vec![None; subject_begin.len()];
    let mut lane_jobs = Vec::new();
    let mut lane_seqs = Vec::new();
    let mut lane_matrices = Vec::new();
    let mut shared_table: Option<&[i32; 32 * 32]> = None;
    for (index, (target, plan)) in subject_begin.iter().zip(&plans).enumerate() {
        let table = match plan {
            None | Some(ScalarLane::Overflow) => continue,
            Some(ScalarLane::Run(ScalarTable::Byte)) => &byte_table,
            Some(ScalarLane::Run(ScalarTable::Word)) => p.score_matrix.matrix32(),
        };
        if target.matrix.is_none() {
            debug_assert!(shared_table.is_none_or(|t| std::ptr::eq(t, table)));
            shared_table = Some(table);
        }
        lane_jobs.push(index);
        lane_seqs.push(oriented(target, p.reverse_targets));
        lane_matrices.push(target.matrix.as_deref().map(|m| (m, target.matrix_scale())));
    }
    if !lane_jobs.is_empty() {
        let jobs: Vec<stat_full::LaneJob<'_>> = lane_seqs
            .iter()
            .zip(&lane_matrices)
            .map(|(subject, matrix)| match *matrix {
                Some((matrix, scale)) => stat_full::LaneJob {
                    subject: subject.as_ref(),
                    matrix: Some(matrix),
                    gap_open: go * scale,
                    gap_extend: ge * scale,
                },
                None => stat_full::LaneJob {
                    subject: subject.as_ref(),
                    matrix: None,
                    gap_open: go,
                    gap_extend: ge,
                },
            })
            .collect();
        let lane_results = stat_full::stat_full_sw_lane_jobs(
            p.query,
            &jobs,
            shared_table.unwrap_or(&byte_table),
            bias,
            kind,
            &mut scratch.stat_lanes,
        );
        for (index, r) in lane_jobs.into_iter().zip(lane_results) {
            results[index] = Some(r);
        }
    }
    let mut out = Vec::new();
    for ((target, plan), r) in subject_begin.iter().zip(plans).zip(results) {
        if matches!(plan, Some(ScalarLane::Overflow)) {
            overflow.push_back(target.clone());
            continue;
        }
        let Some(r) = r else { continue };
        let stats_overflow = kind != stat_full::StatKind::None && (r.a >= limit || r.b >= limit);
        if score_bin < 2 && (r.score >= limit || stats_overflow) {
            overflow.push_back(target.clone());
            continue;
        }
        let sw = SwResult {
            score: r.score,
            query_end: r.max_i + 1,
            subject_end: r.max_j + 1,
            ..Default::default()
        };
        let d_begin = -(target.seq.len() as i32 - 1);
        let d_end = p.query.len() as i32;
        if let Some(mut hsp) = endpoint_hsp(target, d_begin, d_end, sw, p) {
            match kind {
                stat_full::StatKind::None => {}
                stat_full::StatKind::Forward => {
                    hsp.identities = r.a;
                    hsp.length = r.b;
                }
                stat_full::StatKind::Backward => {
                    hsp.mismatches = r.a;
                    hsp.gap_openings = r.b;
                    hsp.gaps = hsp.length - hsp.identities - hsp.mismatches;
                }
            }
            out.push(hsp);
        }
    }
    Some(out)
}

/// Statistics carried by the traceback-free cells of a bin `SCORE_BINS..BINS`
/// pass: round 0 identities/length (`ForwardCell`) if those are requested,
/// the reversed round 1 mismatches/gap openings (`BackwardCell`).
fn stat_kind(p: &Params<'_>) -> stat_full::StatKind {
    if p.reverse_targets {
        if p.v.any(HspValues::MISMATCHES | HspValues::GAP_OPENINGS) {
            stat_full::StatKind::Backward
        } else {
            stat_full::StatKind::None
        }
    } else if p.v.any(HspValues::IDENT | HspValues::LENGTH) {
        stat_full::StatKind::Forward
    } else {
        stat_full::StatKind::None
    }
}

/// Copy the statistics of a traceback-free pass into its HSP.
fn assign_stats(hsp: &mut Hsp, kind: stat_full::StatKind, r: &stat_full::StatResult) {
    match kind {
        stat_full::StatKind::None => {}
        stat_full::StatKind::Forward => {
            hsp.identities = r.a;
            hsp.length = r.b;
        }
        stat_full::StatKind::Backward => {
            hsp.mismatches = r.a;
            hsp.gap_openings = r.b;
            hsp.gaps = hsp.length - hsp.identities - hsp.mismatches;
        }
    }
}

/// Upstream's traceback-free banded configurations (`banded_swipe.h` with
/// `Matrix<Cell>`): bins `SCORE_BINS..BINS` of a banded, local swipe whose HSP
/// values need no transcript, i.e. targets whose DP exceeds `max_swipe_dp`.
/// The statistics are carried along the DP (`stat_full::stat_banded_sw`), so
/// memory is O(band) per target instead of a trace byte per band cell and
/// lane (hundreds of MB for long, divergent pairs; round 25, PM-1).
///
/// The 32-bit tier has no saturation, so the scalar recurrence is exactly the
/// tier (upstream runs it with one channel too). The narrow tiers take this
/// path where the portable SSE4.1/NEON traceback kernel is the one that would
/// run (`portable_narrow_kernel_selected`), with that kernel's promotion
/// rules (`banded_stat_target`); on AVX2 hosts they keep the AVX2 traceback
/// port. Targets are processed, promoted and reported in input order, as by
/// the lane batches.
fn banded_stat_swipe(
    subject_begin: &[DpTarget],
    overflow: &mut TargetVec,
    p: &Params<'_>,
    bias: &[i8],
    scratch: &mut DispatchScratch,
) -> Option<Vec<Hsp>> {
    let score_bin = p.swipe_bin.max(0) as usize % SCORE_BINS;
    if p.v == HspValues::NONE
        || p.swipe_bin < SCORE_BINS as i32
        || p.flags.any(Flags::FULL_MATRIX)
        || p.flags.any(Flags::SEMI_GLOBAL)
        || !p.v.only(NO_TRACEBACK)
        || (score_bin < 2 && !portable_narrow_kernel_selected())
        || (!bias.is_empty() && bias.len() < p.query.len())
        || subject_begin.iter().any(|t| t.matrix_scale() < 1)
    {
        return None;
    }
    let kind = stat_kind(p);
    let byte_table: [i32; 32 * 32] =
        std::array::from_fn(|k| i32::from(p.score_matrix.matrix8()[k]));
    let mut out = Vec::new();
    let mut reversed = Vec::new();
    for target in subject_begin {
        if target.blank() || target.seq.is_empty() {
            continue;
        }
        let subject: &[Letter] = if p.reverse_targets {
            reversed.clear();
            reversed.extend(target.seq.iter().rev().copied());
            &reversed
        } else {
            target.seq.as_ref()
        };
        let trace_target = simd_trace::TraceTarget {
            subject,
            d_begin: target.d_begin,
            d_end: target.d_end,
            matrix: target.matrix.as_deref(),
            matrix_scale: target.matrix_scale(),
        };
        let Some(r) = banded_stat_target(
            p.query,
            &trace_target,
            p.score_matrix,
            &byte_table,
            bias,
            score_bin,
            kind,
            &mut scratch.stat_band,
        ) else {
            overflow.push_back(target.clone());
            continue;
        };
        let sw = SwResult {
            score: r.score,
            query_end: r.max_i + 1,
            subject_end: r.max_j + 1,
            ..Default::default()
        };
        if let Some(mut hsp) = endpoint_hsp(target, target.d_begin, target.d_end, sw, p) {
            assign_stats(&mut hsp, kind, &r);
            out.push(hsp);
        }
    }
    Some(out)
}

/// One local banded target of score bin `score_bin` through the statistics
/// kernel; `None` where the traceback tier it replaces promotes the target
/// to the next score width (`simd_trace_narrow_portable::trace_i8_core` /
/// `trace_i16_core`; the 32-bit tier never does):
/// - gap penalties outside the lane range (`0..=63` / `0..=16000`);
/// - byte tier: a substitution score plus query bias outside the signed-byte
///   range in some band cell (`byte_bias_overflow`);
/// - some cell reaching the tier maximum (255 / 65535). Up to the first such
///   cell the saturating lane arithmetic equals the exact one, so this is
///   the best score reaching it;
/// - statistics of the best cell reaching the tier maximum (upstream
///   `overflow_stats`, round 26).
///
/// Below those limits the narrow lane computes exactly the cells of the
/// 32-bit recurrence on the byte matrix (`matrix8`), which the narrow tiers
/// read.
#[allow(clippy::too_many_arguments)]
fn banded_stat_target(
    query: &[Letter],
    target: &simd_trace::TraceTarget<'_>,
    matrix: &ScoreMatrix,
    byte_table: &[i32; 32 * 32],
    cbs: &[i8],
    score_bin: usize,
    kind: stat_full::StatKind,
    scratch: &mut stat_full::BandScratch,
) -> Option<stat_full::StatResult> {
    let scale = target.matrix_scale;
    let go = (matrix.gap_open() + matrix.gap_extend()).saturating_mul(scale);
    let ge = matrix.gap_extend().saturating_mul(scale);
    if score_bin < 2 {
        let gap_limit = [63, 16_000][score_bin];
        if !(0..=gap_limit).contains(&go) || !(0..=gap_limit).contains(&ge) {
            return None;
        }
        if score_bin == 0
            && target.matrix.is_none()
            && !cbs.is_empty()
            && byte_bias_overflow(query, target, matrix, cbs)
        {
            return None;
        }
    }
    let r = stat_full::stat_banded_sw(
        query,
        target.subject,
        target.d_begin,
        target.d_end,
        if score_bin < 2 { byte_table } else { matrix.matrix32() },
        go,
        ge,
        cbs,
        target.matrix,
        kind,
        scratch,
    );
    // Upstream `banded_swipe.h:339` also promotes a target whose statistics
    // at the best cell reach the tier maximum (`overflow_stats`: identities
    // or length, mismatches or gap openings), as the full-matrix path does.
    let limit = [255, 65535, i32::MAX][score_bin];
    let stats_overflow = kind != stat_full::StatKind::None && (r.a >= limit || r.b >= limit);
    (score_bin == 2 || (r.score < limit && !stats_overflow)).then_some(r)
}

/// Whether some band cell of `target` has a byte substitution score plus
/// query bias outside `i8` (the byte traceback tier flags such lanes, as
/// upstream's i16 bias addition does). A per-query-letter bound settles the
/// common case without visiting cells.
fn byte_bias_overflow(
    query: &[Letter],
    target: &simd_trace::TraceTarget<'_>,
    matrix: &ScoreMatrix,
    cbs: &[i8],
) -> bool {
    let byte = matrix.matrix8();
    let out = |raw: i32, b: i8| !(-128..=127).contains(&(raw + i32::from(b)));
    let mut lo = [i32::MAX; 32];
    let mut hi = [i32::MIN; 32];
    for ql in 0..32 {
        for sl in 0..32 {
            let raw = i32::from(byte[ql * 32 + sl]);
            lo[ql] = lo[ql].min(raw);
            hi[ql] = hi[ql].max(raw);
        }
    }
    if query.iter().zip(cbs).all(|(&q, &b)| {
        let ql = (q & LETTER_MASK) as usize;
        !out(lo[ql], b) && !out(hi[ql], b)
    }) {
        return false;
    }
    let qlen = query.len() as i64;
    for (j, &s) in target.subject.iter().enumerate() {
        let j = j as i64;
        let first = (i64::from(target.d_begin) + j).max(0);
        let last = (i64::from(target.d_end) - 1 + j).min(qlen - 1);
        let sl = (s & LETTER_MASK) as usize;
        for i in first..=last {
            let i = i as usize;
            let ql = (query[i] & LETTER_MASK) as usize;
            if out(i32::from(byte[ql * 32 + sl]), cbs[i]) {
                return true;
            }
        }
    }
    false
}

/// Substitution table of a scalar single-target traceback.
#[derive(Clone, Copy)]
enum ScalarTable {
    /// The byte matrix read by the narrow (i8/i16) SIMD tiers, widened.
    Byte,
    /// The 32-bit matrix read by the i32 tier.
    Word,
}

enum ScalarLane {
    /// The narrow tier flags this lane before computing anything.
    Overflow,
    Run(ScalarTable),
}

/// Decide whether one traceback target of SWIPE score bin `score_bin` can be
/// computed by the scalar recurrence (`banded_sw_table_range`) with results
/// identical to the SIMD tier, including the narrow tiers' promotion of
/// saturating lanes. `None` keeps the SIMD kernel.
///
/// The i32 tier is local-only and exactly the scalar recurrence. A narrow
/// lane without saturation computes the same cells, scores and traceback
/// flags as the scalar recurrence (negative gap values clamp to the zero
/// bias, which only touches inactive cells). It is promoted if its gap
/// penalties do not fit, if a byte-tier substitution score plus query bias
/// leaves the byte range (checked here, for the full matrix only), or if any
/// cell saturates (checked by the caller on the best score).
fn scalar_lane_plan(
    query: &[Letter],
    target: &simd_trace::TraceTarget<'_>,
    matrix: &ScoreMatrix,
    cbs: &[i8],
    score_bin: usize,
    semi_global: bool,
) -> Option<ScalarLane> {
    if target.matrix_scale < 1 || target.subject.is_empty() || query.is_empty() {
        return None;
    }
    if score_bin >= 2 {
        return Some(ScalarLane::Run(ScalarTable::Word));
    }
    // The narrow-tier rules below (gap limits, bias overflow, saturation at
    // 255/65535) are those of the portable SSE4.1/NEON kernel. On AVX2 hosts
    // the narrow tiers run the upstream AVX2 port instead, which saturates the
    // bias add and has its own promotion rules; a lone target must then use
    // that kernel too, or the result would depend on batch composition.
    if !portable_narrow_kernel_selected() {
        return None;
    }
    let full = target.d_begin + target.subject.len() as i32 - 1 <= 0
        && target.d_end >= query.len() as i32;
    if semi_global || !full || (!cbs.is_empty() && cbs.len() < query.len()) {
        return None;
    }
    let scale = target.matrix_scale;
    let go = (matrix.gap_open() + matrix.gap_extend()).saturating_mul(scale);
    let ge = matrix.gap_extend().saturating_mul(scale);
    let gap_limit = [63, 16_000][score_bin];
    if !(0..=gap_limit).contains(&go) || !(0..=gap_limit).contains(&ge) {
        return Some(ScalarLane::Overflow);
    }
    if score_bin == 0 && target.matrix.is_none() && !cbs.is_empty() {
        // Range of the bias per query letter, then every (query letter,
        // subject letter) pair the full matrix visits.
        let mut bias_min = [i32::MAX; 32];
        let mut bias_max = [i32::MIN; 32];
        for (&q, &c) in query.iter().zip(cbs) {
            let ql = (q & LETTER_MASK) as usize;
            bias_min[ql] = bias_min[ql].min(i32::from(c));
            bias_max[ql] = bias_max[ql].max(i32::from(c));
        }
        let mut subject_letters = [false; 32];
        for &s in target.subject {
            subject_letters[(s & LETTER_MASK) as usize] = true;
        }
        let byte = matrix.matrix8();
        for ql in (0..32).filter(|&ql| bias_min[ql] <= bias_max[ql]) {
            for sl in (0..32).filter(|&sl| subject_letters[sl]) {
                let raw = i32::from(byte[ql * 32 + sl]);
                if raw + bias_min[ql] < i32::from(i8::MIN) || raw + bias_max[ql] > i32::from(i8::MAX)
                {
                    return Some(ScalarLane::Overflow);
                }
            }
        }
    }
    Some(ScalarLane::Run(ScalarTable::Byte))
}

/// Whether the narrow SWIPE traceback tiers follow the portable SSE4.1/NEON
/// kernel's rules (`simd_trace_narrow_portable`): that kernel runs on this
/// host, i.e. the AVX2 kernel (`simd_trace_narrow`, x86_64 only) is not taken
/// first, or no narrow kernel runs at all (no SIMD level, e.g.
/// `DIAMOND_SIMD=generic`), where the scalar model of those rules
/// (`scalar_lane_plan`) stands in for it.
fn portable_narrow_kernel_selected() -> bool {
    let no_kernel = !simd_trace_narrow_portable::available();
    #[cfg(target_arch = "x86_64")]
    {
        !crate::util::simd::avx2()
            && ((crate::util::simd::sse41() && crate::util::simd::ssse3()) || no_kernel)
    }
    #[cfg(target_arch = "x86")]
    {
        (crate::util::simd::sse41() && crate::util::simd::ssse3()) || no_kernel
    }
    #[cfg(target_arch = "aarch64")]
    {
        crate::util::simd::neon() || no_kernel
    }
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
    {
        no_kernel
    }
}

/// Whether no SWIPE kernel can run on this host (no SIMD level, e.g.
/// `DIAMOND_SIMD=generic`, or an architecture without kernels).
fn no_swipe_kernels() -> bool {
    !crate::util::simd::avx2() && !crate::util::simd::sse2() && !crate::util::simd::neon()
}

/// Promotion of a scalar fallback result where no SWIPE kernel runs: a local
/// byte/word lane saturates exactly when some cell, hence the best cell,
/// reaches 255/65535, so the kernels would have promoted the target to the
/// next score bin. A semi-global lane (signed lanes without the local shift)
/// saturates at 127/32767; a best score there implies saturation, but a cell
/// above the final score that saturates is not modelled (that target keeps
/// its exact 32-bit result in this bin, which the next bin would give too).
fn fallback_saturates(p: &Params<'_>, score: i32) -> bool {
    let bin = p.swipe_bin.max(0) as usize % SCORE_BINS;
    if !no_swipe_kernels() || bin >= 2 {
        return false;
    }
    let limit = if p.flags.any(Flags::SEMI_GLOBAL) {
        [i8::MAX as i32, i16::MAX as i32][bin]
    } else {
        [255, 65535][bin]
    };
    score >= limit
}

/// Scalar replacement of a SWIPE kernel that did not run (no SIMD level,
/// e.g. `DIAMOND_SIMD=generic`, or an architecture without kernels):
/// semi-global targets take the 32-bit semi-global recurrence
/// (`trace_semi_global_i32`, the narrow semi-global tiers' result wherever
/// they do not saturate), local targets (or a semi-global walk that cannot
/// reproduce its score, as on the i32 tier) the local recurrence.
#[allow(clippy::too_many_arguments)]
fn fallback_sw_range(
    query: &[Letter],
    subject: &[Letter],
    d_begin: i32,
    d_end: i32,
    p: &Params<'_>,
    query_cbs: &[i8],
    target_matrix: Option<&TargetMatrix>,
    matrix_scale: i32,
    scratch: &mut TracebackScratch,
) -> SwResult {
    if p.flags.any(Flags::SEMI_GLOBAL) {
        let target = simd_trace::TraceTarget {
            subject,
            d_begin,
            d_end,
            matrix: target_matrix,
            matrix_scale,
        };
        if let Some(sw) =
            simd_trace_narrow_portable::trace_semi_global_i32(query, &target, p.score_matrix, query_cbs)
        {
            return sw;
        }
    }
    banded_sw_cbs_range(
        query,
        subject,
        d_begin,
        d_end,
        p.score_matrix,
        query_cbs,
        target_matrix,
        matrix_scale,
        scratch,
    )
}

/// Score of [`fallback_sw_range`] (score-only passes).
#[allow(clippy::too_many_arguments)]
fn fallback_sw_score(
    query: &[Letter],
    subject: &[Letter],
    d_begin: i32,
    d_end: i32,
    p: &Params<'_>,
    query_cbs: &[i8],
    target_matrix: Option<&TargetMatrix>,
    matrix_scale: i32,
    scratch: &mut ScoreScratch,
) -> i32 {
    if p.flags.any(Flags::SEMI_GLOBAL) {
        let target = simd_trace::TraceTarget {
            subject,
            d_begin,
            d_end,
            matrix: target_matrix,
            matrix_scale,
        };
        if let Some(sw) =
            simd_trace_narrow_portable::trace_semi_global_i32(query, &target, p.score_matrix, query_cbs)
        {
            return sw.score;
        }
    }
    banded_sw_cbs_score(
        query,
        subject,
        d_begin,
        d_end,
        p.score_matrix,
        query_cbs,
        target_matrix,
        matrix_scale,
        scratch,
    )
}

fn banded_sw_cbs_range(
    query: &[Letter],
    subject: &[Letter],
    d_begin: i32,
    d_end: i32,
    score_matrix: &ScoreMatrix,
    query_cbs: &[i8],
    target_matrix: Option<&TargetMatrix>,
    matrix_scale: i32,
    scratch: &mut TracebackScratch,
) -> SwResult {
    banded_sw_table_range(
        query,
        subject,
        d_begin,
        d_end,
        score_matrix.matrix32(),
        score_matrix,
        query_cbs,
        target_matrix,
        matrix_scale,
        scratch,
    )
}

/// `banded_sw_cbs_range` with an explicit substitution table indexed
/// `[query_letter * 32 + subject_letter]` (used when no target matrix is
/// given). The narrow SIMD tiers read the byte matrix, the i32 tier the
/// 32-bit one; a single-target replacement must use the same table.
fn banded_sw_table_range(
    query: &[Letter],
    subject: &[Letter],
    d_begin: i32,
    d_end: i32,
    table: &[i32; 32 * 32],
    score_matrix: &ScoreMatrix,
    query_cbs: &[i8],
    target_matrix: Option<&TargetMatrix>,
    matrix_scale: i32,
    scratch: &mut TracebackScratch,
) -> SwResult {
    let qlen = query.len();
    let slen = subject.len();
    let gap_open = (score_matrix.gap_open() + score_matrix.gap_extend()) * matrix_scale;
    let gap_extend = score_matrix.gap_extend() * matrix_scale;
    let neg_inf = i32::MIN / 4;
    let use_cbs = target_matrix.is_none() && !query_cbs.is_empty();
    let rows = qlen + 1;
    let band_rows = ((d_end - d_begin + 2).max(1) as usize).min(rows);
    let col_lower = |j: usize| -> usize {
        if j == 0 {
            1
        } else {
            let target_pos = j as i32 - 1;
            (d_begin + target_pos).max(0) as usize + 1
        }
    };
    let band_offset = |i: usize, j: usize| -> Option<usize> {
        if j > slen {
            return None;
        }
        let lower = col_lower(j);
        if i < lower {
            return None;
        }
        let k = i - lower;
        if k < band_rows {
            Some(k)
        } else {
            None
        }
    };
    let band_idx =
        |i: usize, j: usize| -> Option<usize> { band_offset(i, j).map(|k| j * band_rows + k) };
    const ACTIVE: u8 = 1 << 0;
    const GAP_V: u8 = 1 << 1;
    const GAP_H: u8 = 1 << 2;
    const OPEN_V: u8 = 1 << 3;
    const OPEN_H: u8 = 1 << 4;
    let cells = band_rows * (slen + 1);
    scratch.prepare(cells, band_rows, neg_inf);
    let TracebackScratch {
        trace,
        prev_h,
        curr_h,
        prev_e,
        curr_e,
        f_col,
    } = scratch;
    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    // Full matrix: every column covers all query rows from row 1, so the
    // band bookkeeping below reduces to a plain rectangle (band_rows is then
    // qlen + 1 and only offsets 0..qlen are ever read or written).
    let rectangle = qlen > 0 && d_begin + slen as i32 - 1 <= 0 && d_end >= qlen as i32;
    if rectangle {
        debug_assert_eq!(band_rows, qlen + 1);
        let query_letters: Vec<usize> =
            query.iter().map(|&q| (q & LETTER_MASK) as usize).collect();
        let query_bias: Vec<i32> = (0..qlen)
            .map(|q| if use_cbs { i32::from(query_cbs[q]) } else { 0 })
            .collect();
        let mut column_scores = [0i32; 32];
        for j in 1..=slen {
            let sl = (subject[j - 1] & LETTER_MASK) as usize;
            for (ql, entry) in column_scores.iter_mut().enumerate() {
                *entry = match target_matrix {
                    Some(matrix) => i32::from(matrix.scores[sl * 32 + ql]),
                    None => table[ql * 32 + sl],
                };
            }
            // Equal-length views, so the row loop indexes without checks.
            let query_letters = &query_letters[..qlen];
            let query_bias = &query_bias[..qlen];
            let ph = &prev_h[..qlen];
            let pe = &prev_e[..qlen];
            let ch = &mut curr_h[..qlen];
            let ce = &mut curr_e[..qlen];
            let column = &mut trace[j * band_rows..j * band_rows + qlen];
            let mut diag_h = 0i32;
            let mut f_in = neg_inf;
            let mut best_in_column = false;
            for o in 0..qlen {
                let diag_score =
                    diag_h + column_scores[query_letters[o] & 31] + query_bias[o];
                diag_h = ph[o];
                let e_in = pe[o];
                let score = diag_score.max(e_in).max(f_in).max(0);
                ch[o] = score;
                let open = score - gap_open;
                let e_val = (e_in - gap_extend).max(open);
                let f_val = (f_in - gap_extend).max(open);
                ce[o] = e_val;
                column[o] = u8::from(score > 0) * ACTIVE
                    | u8::from(score == f_in) * GAP_V
                    | u8::from(score == e_in) * GAP_H
                    | u8::from(f_val == open) * OPEN_V
                    | u8::from(e_val == open) * OPEN_H;
                // Same tie-breaking as the banded loop below.
                if score > best_score || (score == best_score && best_in_column) {
                    best_score = score;
                    best_i = o + 1;
                    best_j = j;
                    best_in_column = true;
                }
                f_in = f_val;
            }
            std::mem::swap(prev_h, curr_h);
            std::mem::swap(prev_e, curr_e);
        }
    }

    for j in (1..=slen).filter(|_| !rectangle) {
        curr_h.fill(0);
        curr_e.fill(neg_inf);
        f_col.fill(neg_inf);
        let target_pos = j as i32 - 1;
        let lower = (d_begin + target_pos).max(0);
        let upper = (d_end + target_pos - 1).min(qlen as i32 - 1);
        if lower > upper {
            std::mem::swap(prev_h, curr_h);
            std::mem::swap(prev_e, curr_e);
            continue;
        }
        let lower_i = lower as usize + 1;
        let upper_i = upper as usize + 1;
        let prev_lower = col_lower(j - 1);
        let curr_col_offset = j * band_rows;
        for i in lower_i..=upper_i {
            let qpos = i - 1;
            let spos = j - 1;
            let ql = query[qpos];
            let sl = subject[spos];
            // Upstream's SIMD score-vector constructors apply `letter_mask`
            // to subject lanes: seed masking suppresses seeds, not DP scores.
            let match_score = if let Some(matrix) = target_matrix {
                matrix.scores[(sl & LETTER_MASK) as usize * 32 + (ql & LETTER_MASK) as usize] as i32
            } else {
                table[(ql & LETTER_MASK) as usize * 32 + (sl & LETTER_MASK) as usize]
            };
            let current_offset = i - lower_i;
            let cbs = if use_cbs { query_cbs[qpos] as i32 } else { 0 };
            let diag_score = if i > prev_lower {
                let diag_offset = i - 1 - prev_lower;
                if diag_offset < band_rows {
                    prev_h[diag_offset]
                } else {
                    0
                }
            } else {
                0
            } + match_score
                + cbs;
            let e_in = if i >= prev_lower {
                let prev_offset = i - prev_lower;
                if prev_offset < band_rows {
                    prev_e[prev_offset]
                } else {
                    neg_inf
                }
            } else {
                neg_inf
            };
            let f_in = if i > lower_i {
                f_col[current_offset - 1]
            } else {
                neg_inf
            };
            let score = diag_score.max(e_in).max(f_in).max(0);
            curr_h[current_offset] = score;

            let e_extend = e_in - gap_extend;
            let f_extend = f_in - gap_extend;
            let open = score - gap_open;
            let e_val = e_extend.max(open);
            let f_val = f_extend.max(open);
            curr_e[current_offset] = e_val;
            f_col[current_offset] = f_val;
            let trace_idx = curr_col_offset + current_offset;
            trace[trace_idx] = u8::from(score > 0) * ACTIVE
                | u8::from(score == f_in) * GAP_V
                | u8::from(score == e_in) * GAP_H
                | u8::from(f_val == open) * OPEN_V
                | u8::from(e_val == open) * OPEN_H;
            // Best-cell tie-breaking: within a column, the LATEST tied row wins
            // (matches C++ `VectorRowCounter::inc` in `cell_update.h:45-47`:
            //  `i_max = blend(i_max, i, best == current_cell)` overwrites on
            //  equality). Between columns, the earliest tied column wins
            //  (strict `>` on the column-max in `banded_swipe.h:323`). So
            //  update when the score is strictly greater, OR when it ties
            //  the current best AND we're still in the same column.
            if score > best_score || (score == best_score && j == best_j) {
                best_score = score;
                best_i = i;
                best_j = j;
            }
        }
        std::mem::swap(prev_h, curr_h);
        std::mem::swap(prev_e, curr_e);
    }

    if best_score == 0 {
        return SwResult::default();
    }

    let mut i = best_i;
    let mut j = best_j;
    let mut result = SwResult {
        score: best_score,
        query_end: i as i32,
        subject_end: j as i32,
        ..Default::default()
    };
    let mut ops = Vec::new();
    let get_trace = |i: usize, j: usize| -> u8 { band_idx(i, j).map_or(0, |idx| trace[idx]) };

    while i > 0 && j > 0 && get_trace(i, j) & ACTIVE != 0 {
        let cell_trace = get_trace(i, j);
        let ql = query[i - 1];
        let sl = subject[j - 1];
        // Match C++ TracebackVectorMatrix::walk_gap(): prefer vertical gap
        // masks, then horizontal masks, then diagonal.
        if cell_trace & GAP_V != 0 {
            let mut gap_len = 0i32;
            loop {
                gap_len += 1;
                if i == 0 {
                    break;
                }
                i -= 1;
                if get_trace(i, j) & OPEN_V != 0 || i == 0 {
                    break;
                }
            }
            ops.push((EditOperation::Insertion, gap_len));
            result.gap_openings += 1;
            result.gaps += gap_len;
            result.length += gap_len;
        } else if cell_trace & GAP_H != 0 {
            let mut gap_len = 0i32;
            loop {
                gap_len += 1;
                if j == 0 {
                    break;
                }
                j -= 1;
                if get_trace(i, j) & OPEN_H != 0 || j == 0 {
                    break;
                }
            }
            ops.push((EditOperation::Deletion, gap_len));
            result.gap_openings += 1;
            result.gaps += gap_len;
            result.length += gap_len;
        } else {
            if (ql & LETTER_MASK) == (sl & LETTER_MASK) {
                ops.push((EditOperation::Match, 1));
                result.identities += 1;
            } else {
                ops.push((EditOperation::Substitution, 1));
                result.mismatches += 1;
            }
            result.length += 1;
            i -= 1;
            j -= 1;
        }
    }

    result.query_begin = i as i32;
    result.subject_begin = j as i32;
    ops.reverse();
    result.operations = ops;
    result
}

fn banded_sw_cbs_score(
    query: &[Letter],
    subject: &[Letter],
    d_begin: i32,
    d_end: i32,
    score_matrix: &ScoreMatrix,
    query_cbs: &[i8],
    target_matrix: Option<&TargetMatrix>,
    matrix_scale: i32,
    scratch: &mut ScoreScratch,
) -> i32 {
    banded_sw_cbs_endpoint(
        query,
        subject,
        d_begin,
        d_end,
        score_matrix,
        query_cbs,
        target_matrix,
        matrix_scale,
        scratch,
    )
    .score
}

/// C++ `SwipeConfig<false, VectorRowCounter, Sv, DummyIdMask>`: compute the
/// best score and its end coordinates without allocating a traceback matrix.
/// This is the statistics-free banded kernel (`stat_full::stat_banded_sw`);
/// round 25 (PM-1) replaced the row-offset loop kept as
/// `tests::banded_sw_cbs_endpoint_reference`.
#[allow(clippy::too_many_arguments)]
fn banded_sw_cbs_endpoint(
    query: &[Letter],
    subject: &[Letter],
    d_begin: i32,
    d_end: i32,
    score_matrix: &ScoreMatrix,
    query_cbs: &[i8],
    target_matrix: Option<&TargetMatrix>,
    matrix_scale: i32,
    scratch: &mut ScoreScratch,
) -> SwResult {
    let r = stat_full::stat_banded_sw(
        query,
        subject,
        d_begin,
        d_end,
        score_matrix.matrix32(),
        (score_matrix.gap_open() + score_matrix.gap_extend()) * matrix_scale,
        score_matrix.gap_extend() * matrix_scale,
        query_cbs,
        target_matrix,
        stat_full::StatKind::None,
        &mut scratch.band,
    );
    if r.score <= 0 {
        return SwResult::default();
    }
    SwResult {
        score: r.score,
        query_end: r.max_i + 1,
        subject_end: r.max_j + 1,
        ..Default::default()
    }
}

#[derive(Default)]
struct ScoreScratch {
    band: stat_full::BandScratch,
    prev_h: Vec<i32>,
    curr_h: Vec<i32>,
    prev_e: Vec<i32>,
    curr_e: Vec<i32>,
    /// Vertical gaps of `tests::banded_sw_cbs_endpoint_reference` only.
    #[cfg_attr(not(test), allow(dead_code))]
    f: Vec<i32>,
}

#[derive(Default)]
struct TracebackScratch {
    trace: Vec<u8>,
    prev_h: Vec<i32>,
    curr_h: Vec<i32>,
    prev_e: Vec<i32>,
    curr_e: Vec<i32>,
    f_col: Vec<i32>,
}

impl TracebackScratch {
    fn prepare(&mut self, cells: usize, band_rows: usize, neg_inf: i32) {
        self.trace.clear();
        self.trace.resize(cells, 0);
        self.prev_h.clear();
        self.prev_h.resize(band_rows, 0);
        self.curr_h.clear();
        self.curr_h.resize(band_rows, 0);
        self.prev_e.clear();
        self.prev_e.resize(band_rows, neg_inf);
        self.curr_e.clear();
        self.curr_e.resize(band_rows, neg_inf);
        self.f_col.clear();
        self.f_col.resize(band_rows, neg_inf);
    }
}

impl ScoreScratch {
    #[cfg(test)]
    fn prepare(&mut self, rows: usize, neg_inf: i32) {
        self.prev_h.clear();
        self.prev_h.resize(rows, 0);
        self.curr_h.clear();
        self.curr_h.resize(rows, 0);
        self.prev_e.clear();
        self.prev_e.resize(rows, neg_inf);
        self.curr_e.clear();
        self.curr_e.resize(rows, neg_inf);
        self.f.clear();
        self.f.resize(rows, neg_inf);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::basic::value::AMINO_ACID_COUNT;

    /// Score-only banded local SWIPE routes to the pair endpoint kernels
    /// where `banded_pair_native` holds; they must give the portable score
    /// kernels' scores and overflow lanes for mixed-width batches, with
    /// bands inside and overhanging the DP matrix.
    #[test]
    fn banded_score_pair_matches_portable_score_kernels() {
        if !simd_endpoint::banded_pair_native() {
            return;
        }
        let matrix = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let mut state = 0x0bad_5eed_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 33) as u32
        };
        let mut scratch = simd_endpoint::EndpointScratch::default();
        let mut s16 = simd_score_portable::PortableSimdScoreScratch::default();
        let mut s8 = simd_score8_portable::PortableScratch8::default();
        let mut compared = [0usize; 2];
        let mut overflowed = [0usize; 2];
        for case in 0..3000 {
            let letter = |x: u32| -> Letter {
                match x % 40 {
                    0 => crate::basic::value::SUPER_HARD_MASK,
                    1 => 23,
                    v => (v % 20) as Letter,
                }
            };
            let qlen = 1 + next() as usize % 120;
            let query: Vec<Letter> = (0..qlen).map(|_| letter(next())).collect();
            let wide = case % 2 == 1;
            let lanes = 1 + next() as usize % if wide { 8 } else { 16 };
            let subjects: Vec<Vec<Letter>> = (0..lanes)
                .map(|lane| {
                    if (case + lane) % 9 == 0 {
                        let mut s = query.repeat(1 + next() as usize % 6);
                        s.truncate(1 + next() as usize % s.len());
                        s
                    } else {
                        (0..1 + next() as usize % 150)
                            .map(|_| letter(next()))
                            .collect()
                    }
                })
                .collect();
            let max_width = if case % 5 == 0 { 120 } else { 40 };
            let targets: Vec<simd_score::ScoreTarget<'_>> = subjects
                .iter()
                .map(|subject| {
                    let width = 1 + next() as i32 % max_width;
                    if case % 4 < 2 {
                        // Bands inside the matrix.
                        let lo = -(subject.len() as i32 - 1);
                        let hi = qlen as i32;
                        let d_begin = lo + next() as i32 % (hi - lo);
                        simd_score::ScoreTarget {
                            subject,
                            d_begin,
                            d_end: (d_begin + width).min(hi),
                        }
                    } else {
                        // Bands overhanging (or outside) the matrix.
                        let d_begin = next() as i32 % (qlen as i32 + subject.len() as i32 + 20)
                            - subject.len() as i32
                            - 10;
                        simd_score::ScoreTarget {
                            subject,
                            d_begin,
                            d_end: d_begin + width,
                        }
                    }
                })
                .collect();
            let cbs: Vec<i8> = if case % 3 == 0 {
                Vec::new()
            } else {
                (0..qlen).map(|_| (next() % 9) as i8 - 4).collect()
            };
            // Round 9: semi-global lanes hold zero outside their subject and
            // band in both families, so they agree there too.
            for semi_global in [false, true] {
                let (pair, portable) = if wide {
                    let pair = banded_score_pair::<true>(
                        &query,
                        &targets,
                        &matrix,
                        &cbs,
                        semi_global,
                        &mut scratch,
                    );
                    let portable = simd_score_portable::score_batch_portable_i16(
                        &query,
                        &targets,
                        &matrix,
                        &cbs,
                        semi_global,
                        &mut s16,
                    )
                    .map(|b| {
                        let mut scores = [0i32; 32];
                        scores[..16].copy_from_slice(&b.scores);
                        (scores, b.overflow_mask as u32)
                    });
                    (pair, portable)
                } else {
                    let pair = banded_score_pair::<false>(
                        &query,
                        &targets,
                        &matrix,
                        &cbs,
                        semi_global,
                        &mut scratch,
                    );
                    let portable = simd_score8_portable::score_batch_portable_i8(
                        &query,
                        &targets,
                        &matrix,
                        &cbs,
                        semi_global,
                        &mut s8,
                    )
                    .map(|b| (b.scores, b.overflow_mask));
                    (pair, portable)
                };
                let Some((pair_scores, pair_overflow)) = pair else {
                    continue;
                };
                let (scores, overflow) = portable.expect("portable kernel runs");
                assert_eq!(pair_overflow, overflow, "case {case} semi {semi_global}");
                for lane in 0..lanes {
                    if overflow & (1 << lane) == 0 {
                        assert_eq!(
                            pair_scores[lane], scores[lane],
                            "case {case} lane {lane} semi {semi_global}"
                        );
                    }
                }
                compared[wide as usize] += 1;
                overflowed[wide as usize] += (overflow != 0) as usize;
            }
        }
        assert!(compared[0] > 2000 && compared[1] > 2000, "{compared:?}");
        assert!(overflowed[0] > 10, "{overflowed:?}");
    }

    /// Round 17 (BP-2): byte batches with bands wider than the row counter
    /// (255, or 127 semi-global) now run on the score-only pair kernel. Its
    /// scores and overflow lanes must be the portable byte kernel's, which
    /// those batches used before; within the row-counter limit the
    /// score-only kernel must also agree with the row-tracking endpoint
    /// kernel it replaced.
    #[test]
    fn wide_band_score_pair_matches_portable_and_endpoint_kernels() {
        if !simd_endpoint::banded_pair_native() {
            return;
        }
        let matrix = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let mut state = 0x5eed_0b17_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 33) as u32
        };
        let mut scratch = simd_endpoint::EndpointScratch::default();
        let mut s8 = simd_score8_portable::PortableScratch8::default();
        let (mut wide_compared, mut narrow_compared, mut overflowed, mut wide_seen) = (0, 0, 0, 0);
        for case in 0..600 {
            let letter = |x: u32| -> Letter {
                match x % 50 {
                    0 => crate::basic::value::SUPER_HARD_MASK,
                    1 => 23,
                    v => (v % 20) as Letter,
                }
            };
            let qlen = 1 + next() as usize % 900;
            let query: Vec<Letter> = (0..qlen).map(|_| letter(next())).collect();
            let lanes = 1 + next() as usize % 16;
            let subjects: Vec<Vec<Letter>> = (0..lanes)
                .map(|lane| {
                    if (case + lane) % 4 == 0 {
                        // Homologous (saturating) subjects: query copies with
                        // a few substitutions.
                        let mut s = query.repeat(1 + next() as usize % 2);
                        let start = next() as usize % s.len();
                        s.drain(..start.min(s.len() - 1));
                        for x in s.iter_mut() {
                            if next() % 6 == 0 {
                                *x = letter(next());
                            }
                        }
                        s
                    } else {
                        (0..1 + next() as usize % 1200)
                            .map(|_| letter(next()))
                            .collect()
                    }
                })
                .collect();
            let max_width = match case % 3 {
                0 => 120,
                1 => 600,
                _ => 2000,
            };
            let targets: Vec<simd_score::ScoreTarget<'_>> = subjects
                .iter()
                .map(|subject| {
                    let width = 1 + next() as i32 % max_width;
                    let lo = -(subject.len() as i32 - 1);
                    let hi = qlen as i32;
                    let d_begin = if case % 2 == 0 {
                        lo + next() as i32 % (hi - lo)
                    } else {
                        next() as i32 % (hi - lo + 40) + lo - 20 - width / 2
                    };
                    simd_score::ScoreTarget {
                        subject,
                        d_begin,
                        d_end: if case % 2 == 0 { (d_begin + width).min(hi) } else { d_begin + width },
                    }
                })
                .collect();
            let cbs: Vec<i8> = if case % 3 == 0 {
                Vec::new()
            } else {
                (0..qlen).map(|_| (next() % 9) as i8 - 4).collect()
            };
            let band = targets.iter().map(|t| t.d_end - t.d_begin).max().unwrap();
            for semi_global in [false, true] {
                let pair = banded_score_pair::<false>(
                    &query,
                    &targets,
                    &matrix,
                    &cbs,
                    semi_global,
                    &mut scratch,
                );
                let Some((pair_scores, pair_overflow)) = pair else {
                    continue;
                };
                let portable = simd_score8_portable::score_batch_portable_i8(
                    &query, &targets, &matrix, &cbs, semi_global, &mut s8,
                )
                .expect("portable kernel runs");
                assert_eq!(pair_overflow, portable.overflow_mask, "case {case} semi {semi_global}");
                for lane in 0..lanes {
                    if portable.overflow_mask & (1 << lane) == 0 {
                        assert_eq!(
                            pair_scores[lane], portable.scores[lane],
                            "case {case} lane {lane} semi {semi_global}"
                        );
                    }
                }
                overflowed += (pair_overflow != 0) as usize;
                let limit = if semi_global { i8::MAX as i32 } else { u8::MAX as i32 };
                if band > limit {
                    wide_compared += 1;
                    wide_seen += (band > 2 * limit) as usize;
                    continue;
                }
                // Within the row-counter limit: the row-tracking endpoint
                // kernel gives the same scores and overflow lanes.
                let mut trace_targets = [simd_trace::TraceTarget {
                    subject: &[],
                    d_begin: 0,
                    d_end: 0,
                    matrix: None,
                    matrix_scale: 1,
                }; 32];
                for (t, lane) in trace_targets.iter_mut().zip(&targets) {
                    t.subject = lane.subject;
                    t.d_begin = lane.d_begin;
                    t.d_end = lane.d_end;
                }
                let endpoint = simd_endpoint::endpoint_batch_avx2_i8(
                    &query,
                    &trace_targets[..lanes],
                    &matrix,
                    &cbs,
                    semi_global,
                    &mut scratch,
                )
                .expect("endpoint kernel runs");
                assert_eq!(pair_overflow, endpoint.overflow_mask, "case {case} semi {semi_global}");
                for lane in 0..lanes {
                    assert_eq!(
                        pair_scores[lane], endpoint.endpoints[lane].score,
                        "case {case} lane {lane} semi {semi_global}"
                    );
                }
                narrow_compared += 1;
            }
        }
        assert!(wide_compared > 300 && wide_seen > 100, "{wide_compared} {wide_seen}");
        assert!(narrow_compared > 100, "{narrow_compared}");
        assert!(overflowed > 50, "{overflowed}");
    }

    #[test]
    fn semi_global_i32_trace_matches_narrow_semi_global_tiers() {
        // Round 11 (R11-RV-1): the 32-bit semi-global traceback gives the
        // narrow semi-global tiers' result (score, coordinates, transcript)
        // wherever they do not saturate, and stays semi-global (not local)
        // above their range.
        let matrix = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let mut state = 0x7a11_0b1e_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) as u32
        };
        // The AVX2 tier merges runs of equal operations ((Match, 3)); the
        // portable walk emits one entry per diagonal cell ((Match, 1) x 3).
        // Both describe the same transcript (`traceback_hsp` expands runs).
        let coalesced = |operations: &[(EditOperation, i32)]| {
            let mut out: Vec<(EditOperation, i32)> = Vec::new();
            for &(op, count) in operations {
                match out.last_mut() {
                    Some((last, total)) if *last == op => *total += count,
                    _ => out.push((op, count)),
                }
            }
            out
        };
        let summary = |r: &SwResult| {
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
        };
        let mut compared = 0usize;
        let mut boundary = 0usize;
        for iteration in 0..600 {
            let qlen = 8 + next() as usize % 150;
            let query: Vec<Letter> = (0..qlen).map(|_| (next() % 20) as Letter).collect();
            let cbs: Vec<i8> = if iteration % 3 == 0 {
                (0..qlen).map(|_| (next() % 5) as i8 - 2).collect()
            } else {
                Vec::new()
            };
            let subject: Vec<Letter> = if next() % 3 != 0 {
                let start = next() as usize % qlen;
                let len = 1 + next() as usize % (qlen - start);
                let mut s = query[start..start + len].to_vec();
                for letter in s.iter_mut() {
                    if next() % 6 == 0 {
                        *letter = (next() % 20) as Letter;
                    }
                }
                if next() % 2 == 0 {
                    let at = next() as usize % s.len();
                    let n = 1 + next() as usize % 8;
                    for _ in 0..n {
                        s.insert(at, (next() % 20) as Letter);
                    }
                }
                s
            } else {
                (0..1 + next() as usize % 150).map(|_| (next() % 20) as Letter).collect()
            };
            let d_end = next() as i32 % (qlen as i32 + 20) - 10;
            let width = 1 + next() as i32 % 80;
            let target = simd_trace::TraceTarget {
                subject: &subject,
                d_begin: d_end - width,
                d_end,
                matrix: None,
                matrix_scale: 1,
            };
            let Some(wide) =
                simd_trace_narrow_portable::trace_semi_global_i32(&query, &target, &matrix, &cbs)
            else {
                continue;
            };
            let narrow = [
                simd_trace_narrow_portable::trace_batch_i16(&query, &[target], &matrix, &cbs, true)
                    .map(|b| (b.results[0].clone(), b.overflow_mask)),
                simd_trace::trace_batch_tier_avx2(&query, &[target], &matrix, &cbs, 1, true)
                    .map(|b| (b.results[0].clone(), b.overflow_mask)),
            ];
            for (result, overflow) in narrow.into_iter().flatten() {
                if overflow == 0 {
                    assert_eq!(summary(&wide), summary(&result), "iteration {iteration}");
                    compared += 1;
                }
            }
            if wide.score > 0 && wide.query_begin > 0 && wide.subject_begin > 0 {
                boundary += 1;
            }
        }
        // Without narrow kernels (no SIMD level) there is nothing to compare.
        if crate::util::simd::avx2() || simd_trace_narrow_portable::available() {
            assert!(compared > 300, "compared {compared}");
        }
        assert!(boundary > 0);

        // Above the 16-bit range: a long identical pair. The semi-global
        // score is the full-length sum; the 16-bit tier overflows.
        let query: Vec<Letter> = (0..4000).map(|i| [17u8, 4, 17, 18][i % 4] as Letter).collect();
        let subject = query.clone();
        let target = simd_trace::TraceTarget {
            subject: &subject,
            d_begin: -20,
            d_end: 20,
            matrix: None,
            matrix_scale: 1,
        };
        let narrow =
            simd_trace_narrow_portable::trace_batch_i16(&query, &[target], &matrix, &[], true);
        if let Some(batch) = narrow {
            assert_eq!(batch.overflow_mask, 1);
        }
        let want: i32 = query.iter().map(|&l| matrix.score(l, l)).sum();
        let wide =
            simd_trace_narrow_portable::trace_semi_global_i32(&query, &target, &matrix, &[]).unwrap();
        assert_eq!((wide.score, wide.query_begin, wide.query_end), (want, 0, 4000));
        assert_eq!(wide.length, 4000);
    }

    #[test]
    fn semi_global_i32_checkpoints_with_band_much_wider_than_query() {
        // Round 13 (R13-RV-1): checkpoints keep only the live rows of each
        // block's first column. With a band far wider than the query the live
        // rows start at a non-zero offset that moves every column; the
        // checkpointed walk must still equal the full trace.
        let matrix = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let mut state = 0x13_2026_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) as u32
        };
        for (qlen, tlen) in [(30usize, 3000usize), (57, 1200), (8, 500)] {
            let query: Vec<Letter> = (0..qlen).map(|_| (next() % 20) as Letter).collect();
            let mut subject: Vec<Letter> = (0..tlen).map(|_| (next() % 20) as Letter).collect();
            let at = tlen / 2;
            subject[at..at + qlen].copy_from_slice(&query);
            subject.insert(at + qlen / 2, 7);
            let target = simd_trace::TraceTarget {
                subject: &subject,
                d_begin: -(tlen as i32) - 5,
                d_end: qlen as i32 + 5,
                matrix: None,
                matrix_scale: 1,
            };
            let full = simd_trace_narrow_portable::trace_semi_global_i32_budget(
                &query, &target, &matrix, &[], usize::MAX,
            )
            .unwrap();
            let checkpointed = simd_trace_narrow_portable::trace_semi_global_i32_checkpointed(
                &query, &target, &matrix, &[],
            )
            .unwrap();
            assert_eq!(
                (full.score, full.query_begin, full.query_end, full.subject_begin, full.subject_end),
                (
                    checkpointed.score,
                    checkpointed.query_begin,
                    checkpointed.query_end,
                    checkpointed.subject_begin,
                    checkpointed.subject_end
                ),
                "qlen {qlen}"
            );
            assert_eq!(full.operations, checkpointed.operations, "qlen {qlen}");
            assert_eq!(full.subject_begin, at as i32, "qlen {qlen}");
        }
    }

    #[test]
    fn semi_global_i32_checkpointed_trace_matches_full_trace() {
        // Round 12 (R12-RV-5): above the cell budget the 32-bit semi-global
        // tier recomputes the trace block by block from checkpoints. The
        // result (score, coordinates, statistics, transcript, promotion) must
        // equal the full trace's, including boundary-gap walks, dead rows
        // above/below the query and targets narrower than the band.
        let matrix = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let mut state = 0xc4ec_9017_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) as u32
        };
        let summary = |r: &Option<SwResult>| {
            r.as_ref().map(|r| {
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
                    r.operations.clone(),
                )
            })
        };
        let (mut compared, mut boundary, mut multi_block) = (0usize, 0usize, 0usize);
        for iteration in 0..400 {
            let qlen = 4 + next() as usize % 400;
            let query: Vec<Letter> = (0..qlen).map(|_| (next() % 20) as Letter).collect();
            let cbs: Vec<i8> = if iteration % 4 == 0 {
                (0..qlen).map(|_| (next() % 5) as i8 - 2).collect()
            } else {
                Vec::new()
            };
            let mut subject: Vec<Letter> = if next() % 4 != 0 {
                let start = next() as usize % qlen;
                let len = 1 + next() as usize % (qlen - start);
                let mut s = query[start..start + len].to_vec();
                for letter in s.iter_mut() {
                    if next() % 5 == 0 {
                        *letter = (next() % 20) as Letter;
                    }
                }
                for _ in 0..next() % 4 {
                    let at = next() as usize % s.len();
                    for _ in 0..1 + next() as usize % 10 {
                        s.insert(at, (next() % 20) as Letter);
                    }
                }
                s
            } else {
                (0..1 + next() as usize % 400).map(|_| (next() % 20) as Letter).collect()
            };
            if next() % 3 == 0 {
                let n = 1 + next() as usize % 40;
                let flank: Vec<Letter> = (0..n).map(|_| (next() % 20) as Letter).collect();
                subject.splice(0..0, flank);
            }
            let d_end = next() as i32 % (qlen as i32 + 40) - 20;
            let width = 1 + next() as i32 % 120;
            let target = simd_trace::TraceTarget {
                subject: &subject,
                d_begin: d_end - width,
                d_end,
                matrix: None,
                matrix_scale: 1,
            };
            let full = simd_trace_narrow_portable::trace_semi_global_i32_budget(
                &query,
                &target,
                &matrix,
                &cbs,
                usize::MAX,
            );
            let checkpointed = simd_trace_narrow_portable::trace_semi_global_i32_checkpointed(
                &query, &target, &matrix, &cbs,
            );
            assert_eq!(summary(&full), summary(&checkpointed), "iteration {iteration}");
            compared += 1;
            if let Some(r) = &full {
                if r.score > 0 && (r.query_begin > 0 && r.subject_begin > 0) {
                    boundary += 1;
                }
                if r.subject_end - r.subject_begin > 60 {
                    multi_block += 1;
                }
            }
        }
        assert!(compared == 400 && boundary > 10 && multi_block > 10, "{boundary} {multi_block}");
        // The default budget keeps the full trace below it.
        assert!(simd_trace_narrow_portable::SEMI_GLOBAL_I32_TRACE_CELLS >= 1 << 20);
    }

    type Run = Option<Vec<(i32, bool)>>;
    fn banded_families(
        query: &[Letter],
        targets: &[simd_trace::TraceTarget<'_>],
        matrix: &ScoreMatrix,
        cbs: &[i8],
        wide: bool,
        semi_global: bool,
    ) -> Vec<(&'static str, Run)> {
        let n = targets.len();
        let lanes: Vec<simd_score::ScoreTarget<'_>> = targets
            .iter()
            .map(|t| simd_score::ScoreTarget {
                subject: t.subject,
                d_begin: t.d_begin,
                d_end: t.d_end,
            })
            .collect();
        let from32 = |scores: &[i32], mask: u32| -> Vec<(i32, bool)> {
            (0..n).map(|l| (scores[l], mask & (1 << l) != 0)).collect()
        };
        let mut out: Vec<(&'static str, Run)> = Vec::new();
        let mut s8 = simd_score8::Scratch8::default();
        let mut s16 = simd_score::SimdScoreScratch::default();
        let mut p8 = simd_score8_portable::PortableScratch8::default();
        let mut p16 = simd_score_portable::PortableSimdScoreScratch::default();
        let mut ep = simd_endpoint::EndpointScratch::default();
        if wide {
            out.push((
                "score16-avx2",
                simd_score::score_batch_avx2(query, &lanes, matrix, cbs, semi_global, &mut s16)
                    .map(|b| from32(&b.scores, b.overflow_mask as u32)),
            ));
            out.push((
                "score16-pair",
                banded_score_pair::<true>(query, &lanes, matrix, cbs, semi_global, &mut ep)
                    .map(|(s, m)| from32(&s, m)),
            ));
            out.push((
                "score16-portable",
                simd_score_portable::score_batch_portable_i16(query, &lanes, matrix, cbs, semi_global, &mut p16)
                    .map(|b| from32(&b.scores, b.overflow_mask as u32)),
            ));
            out.push((
                "endpoint16",
                simd_endpoint::endpoint_batch_avx2_i16(query, targets, matrix, cbs, semi_global, &mut ep)
                    .map(|b| (0..n).map(|l| (b.endpoints[l].score, b.overflow_mask & (1 << l) != 0)).collect()),
            ));
            out.push((
                "adjusted16-avx2",
                simd_adjusted_narrow::score_batch_avx2_i16(query, targets, matrix, cbs, semi_global)
                    .map(|b| from32(&b.scores, b.overflow_mask)),
            ));
            out.push((
                "adjusted16-portable",
                simd_trace_narrow_portable::score_batch_i16(query, targets, matrix, cbs, semi_global)
                    .map(|b| from32(&b.scores, b.overflow_mask)),
            ));
            out.push((
                "trace16-avx2",
                simd_trace::trace_batch_tier_avx2(query, targets, matrix, cbs, 1, semi_global).map(|b| {
                    (0..n).map(|l| (b.results[l].score, b.overflow_mask & (1 << l) != 0)).collect()
                }),
            ));
            out.push((
                "trace16-portable",
                simd_trace_narrow_portable::trace_batch_i16(query, targets, matrix, cbs, semi_global).map(|b| {
                    (0..n).map(|l| (b.results[l].score, b.overflow_mask & (1 << l) != 0)).collect()
                }),
            ));
        } else {
            out.push((
                "score8-avx2",
                simd_score8::score_batch_avx2_i8(query, &lanes, matrix, cbs, semi_global, &mut s8)
                    .map(|b| from32(&b.scores, b.overflow_mask)),
            ));
            out.push((
                "score8-pair",
                banded_score_pair::<false>(query, &lanes, matrix, cbs, semi_global, &mut ep)
                    .map(|(s, m)| from32(&s, m)),
            ));
            out.push((
                "score8-portable",
                simd_score8_portable::score_batch_portable_i8(query, &lanes, matrix, cbs, semi_global, &mut p8)
                    .map(|b| from32(&b.scores, b.overflow_mask)),
            ));
            out.push((
                "endpoint8",
                simd_endpoint::endpoint_batch_avx2_i8(query, targets, matrix, cbs, semi_global, &mut ep)
                    .map(|b| (0..n).map(|l| (b.endpoints[l].score, b.overflow_mask & (1 << l) != 0)).collect()),
            ));
            out.push((
                "adjusted8-avx2",
                simd_adjusted_narrow::score_batch_avx2_i8(query, targets, matrix, cbs, semi_global)
                    .map(|b| from32(&b.scores, b.overflow_mask)),
            ));
            out.push((
                "adjusted8-portable",
                simd_trace_narrow_portable::score_batch_i8(query, targets, matrix, cbs, semi_global)
                    .map(|b| from32(&b.scores, b.overflow_mask)),
            ));
            out.push((
                "trace8-avx2",
                simd_trace::trace_batch_tier_avx2(query, targets, matrix, cbs, 0, semi_global).map(|b| {
                    (0..n).map(|l| (b.results[l].score, b.overflow_mask & (1 << l) != 0)).collect()
                }),
            ));
            out.push((
                "trace8-portable",
                simd_trace_narrow_portable::trace_batch_i8(query, targets, matrix, cbs, semi_global).map(|b| {
                    (0..n).map(|l| (b.results[l].score, b.overflow_mask & (1 << l) != 0)).collect()
                }),
            ));
        }
        out
    }

    /// Round 9 (SP-3/SP-4/SP-5): in semi-global mode every banded kernel
    /// family reachable on this host scores a target exactly as if it were
    /// alone in its batch (late-starting lanes and lanes with a narrower band
    /// than the batch get a fresh zero boundary), and the score-only,
    /// COORDS endpoint, adjusted-matrix and traceback families agree.
    #[test]
    fn semi_global_kernels_score_targets_as_if_alone_and_agree() {
        // Kernel test: nothing to compare without the SIMD kernels.
        if !crate::util::simd::avx2() && !simd_trace_narrow_portable::available() {
            return;
        }
        let matrix = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let mut state = 0x5e31_a10e_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) as u32
        };
        // (family, wide) -> per-lane (score, overflow); None = not available.
        let mut checked = std::collections::BTreeMap::<&'static str, usize>::new();
        let mut delayed = 0usize;
        for iteration in 0..400 {
            let wide = iteration % 2 == 1;
            let qlen = 8 + next() as usize % 110;
            let query: Vec<Letter> = (0..qlen).map(|_| (next() % 20) as Letter).collect();
            let cbs: Vec<i8> = if iteration % 3 == 0 {
                (0..qlen).map(|_| (next() % 5) as i8 - 2).collect()
            } else {
                Vec::new()
            };
            let count = 2 + next() as usize % if wide { 7 } else { 15 };
            let subjects: Vec<Vec<Letter>> = (0..count)
                .map(|_| {
                    if next() % 2 == 0 {
                        // A near copy of part of the query (positive scores,
                        // byte saturation now and then).
                        let start = next() as usize % qlen;
                        let len = 1 + next() as usize % (qlen - start);
                        let mut s = query[start..start + len].to_vec();
                        for letter in s.iter_mut() {
                            if next() % 7 == 0 {
                                *letter = (next() % 20) as Letter;
                            }
                        }
                        s
                    } else {
                        (0..1 + next() as usize % 120).map(|_| (next() % 20) as Letter).collect()
                    }
                })
                .collect();
            let targets: Vec<simd_trace::TraceTarget<'_>> = subjects
                .iter()
                .map(|subject| {
                    let d_end = next() as i32 % (qlen as i32 + 20) - 10;
                    let width = 1 + next() as i32 % 60;
                    simd_trace::TraceTarget {
                        subject,
                        d_begin: d_end - width,
                        d_end,
                        matrix: None,
                        matrix_scale: 1,
                    }
                })
                .collect();
            let i1 = targets.iter().map(|t| (t.d_end - 1).max(0)).min().unwrap();
            delayed += targets.iter().filter(|t| i1 - (t.d_end - 1) < 0).count();
            let batch = banded_families(&query, &targets, &matrix, &cbs, wide, true);
            let alone: Vec<_> = targets
                .iter()
                .map(|t| banded_families(&query, std::slice::from_ref(t), &matrix, &cbs, wide, true))
                .collect();
            for lane in 0..count {
                // A traceback lane may only be promoted when its score
                // overflows the tier: a semi-global path that starts with a
                // gap out of the band or matrix edge (no opening penalty) must
                // be walked, not promoted to the local 32-bit tier.
                let portable = if wide { "score16-portable" } else { "score8-portable" };
                let fits = batch
                    .iter()
                    .find(|(name, _)| *name == portable)
                    .and_then(|(_, run)| run.as_ref())
                    .is_some_and(|run| !run[lane].1);
                for (name, run) in &batch {
                    if let (true, Some(run)) = (name.starts_with("trace"), run) {
                        assert!(!fits || !run[lane].1, "{name} it {iteration} lane {lane} promoted");
                        *checked.entry("trace-walked").or_default() += fits as usize;
                    }
                }
                // The DP families agree; the traceback families agree with
                // each other and report the printed alignment's score, which
                // exceeds the DP score when the walk stops at a leading
                // boundary gap (round 10 R10-RR-2).
                let mut reference: Option<(&str, i32)> = None;
                let mut trace_reference: Option<(&str, i32)> = None;
                for (k, (name, run)) in batch.iter().enumerate() {
                    let (Some(run), Some(single)) = (run, &alone[lane][k].1) else {
                        continue;
                    };
                    let (score, overflow) = run[lane];
                    assert_eq!(
                        (score, overflow),
                        if overflow == single[0].1 && overflow { (score, overflow) } else { single[0] },
                        "{name} it {iteration} lane {lane}: batch vs alone"
                    );
                    if overflow {
                        continue;
                    }
                    *checked.entry(name).or_default() += 1;
                    let slot =
                        if name.starts_with("trace") { &mut trace_reference } else { &mut reference };
                    match *slot {
                        None => *slot = Some((name, score)),
                        Some((first, want)) => {
                            assert_eq!(score, want, "{name} vs {first} it {iteration} lane {lane}")
                        }
                    }
                }
                if let (Some((dp_name, dp)), Some((trace_name, traced))) = (reference, trace_reference) {
                    assert!(traced >= dp, "{trace_name} {traced} < {dp_name} {dp} it {iteration} lane {lane}");
                    *checked.entry("trace-above-dp").or_default() += (traced > dp) as usize;
                }
            }
            // The reported traceback score is the score of the transcript.
            let traced = if wide {
                simd_trace_narrow_portable::trace_batch_i16(&query, &targets, &matrix, &cbs, true)
            } else {
                simd_trace_narrow_portable::trace_batch_i8(&query, &targets, &matrix, &cbs, true)
            };
            for (lane, result) in traced.iter().flat_map(|b| {
                let mask = b.overflow_mask;
                b.results.iter().enumerate().filter(move |(l, _)| mask & (1 << l) == 0)
            }) {
                if result.score == 0 {
                    continue;
                }
                let subject = targets[lane].subject;
                let (mut i, mut j, mut rescored) =
                    (result.query_begin as usize, result.subject_begin as usize, 0i32);
                for &(op, n) in &result.operations {
                    match op {
                        EditOperation::Match | EditOperation::Substitution => {
                            rescored += matrix.score(query[i], subject[j])
                                + cbs.get(i).copied().unwrap_or(0) as i32;
                            i += 1;
                            j += 1;
                        }
                        EditOperation::Insertion => {
                            rescored -= matrix.gap_open() + n * matrix.gap_extend();
                            i += n as usize;
                        }
                        EditOperation::Deletion => {
                            rescored -= matrix.gap_open() + n * matrix.gap_extend();
                            j += n as usize;
                        }
                        _ => unreachable!(),
                    }
                }
                assert_eq!(rescored, result.score, "transcript score it {iteration} lane {lane}");
                assert_eq!((i, j), (result.query_end as usize, result.subject_end as usize));
                *checked.entry("trace-rescored").or_default() += 1;
            }
        }
        assert!(delayed > 300, "{delayed}");
        for name in ["score8-portable", "score16-portable", "endpoint8", "endpoint16", "trace-walked", "trace-rescored"] {
            assert!(checked.get(name).copied().unwrap_or(0) > 300, "{name}: {checked:?}");
        }
        assert!(checked.get("trace-above-dp").copied().unwrap_or(0) > 5, "{checked:?}");
    }

    /// Round 26 (SWP-2): in local mode, too, every banded kernel family scores
    /// a target (score and end cell where reported, and which lanes overflow
    /// the tier) exactly as if it were alone in its batch, whatever the band
    /// widths and subject offsets of its batch mates. The rows of the shared
    /// band below a lane's own band are masked (upstream STRICT_BAND).
    #[test]
    fn local_kernels_score_targets_as_if_alone() {
        // Kernel test: nothing to compare without the SIMD kernels.
        if !crate::util::simd::avx2() && !simd_trace_narrow_portable::available() {
            return;
        }
        let matrix = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let mut state = 0x10ca_1b0d_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) as u32
        };
        let mut checked = std::collections::BTreeMap::<&'static str, usize>::new();
        let mut narrower = 0usize;
        let mut widened_higher = 0usize;
        for iteration in 0..400 {
            let wide = iteration % 2 == 1;
            let qlen = 8 + next() as usize % 150;
            let query: Vec<Letter> = (0..qlen).map(|_| (next() % 20) as Letter).collect();
            let cbs: Vec<i8> = if iteration % 3 == 0 {
                (0..qlen).map(|_| (next() % 5) as i8 - 2).collect()
            } else {
                Vec::new()
            };
            let count = 2 + next() as usize % if wide { 7 } else { 15 };
            let subjects: Vec<Vec<Letter>> = (0..count)
                .map(|_| {
                    // Near copies of the query with an indel now and then,
                    // so a wider band admits a better local path.
                    let start = next() as usize % qlen;
                    let mut s = Vec::new();
                    let mut i = start;
                    while i < qlen {
                        match next() % 40 {
                            0 => i += 1 + next() as usize % 6,
                            1 => s.extend((0..1 + next() % 6).map(|_| (next() % 20) as Letter)),
                            2..=6 => s.push((next() % 20) as Letter),
                            _ => s.push(query[i]),
                        }
                        i += 1;
                    }
                    if s.is_empty() {
                        s.push(query[0]);
                    }
                    s
                })
                .collect();
            let targets: Vec<simd_trace::TraceTarget<'_>> = subjects
                .iter()
                .map(|subject| {
                    let d_end = next() as i32 % (qlen as i32 + 20) - 10;
                    let width = 1 + next() as i32 % if next() % 2 == 0 { 8 } else { 90 };
                    simd_trace::TraceTarget {
                        subject,
                        d_begin: d_end - width,
                        d_end,
                        matrix: None,
                        matrix_scale: 1,
                    }
                })
                .collect();
            let band = targets.iter().map(|t| t.d_end - t.d_begin).max().unwrap();
            narrower += targets.iter().filter(|t| t.d_end - t.d_begin < band).count();
            let batch = banded_families(&query, &targets, &matrix, &cbs, wide, false);
            for lane in 0..count {
                let alone =
                    banded_families(&query, std::slice::from_ref(&targets[lane]), &matrix, &cbs, wide, false);
                for (k, (name, run)) in batch.iter().enumerate() {
                    let (Some(run), Some(single)) = (run, &alone[k].1) else {
                        continue;
                    };
                    assert_eq!(run[lane], single[0], "{name} it {iteration} lane {lane}: batch vs alone");
                    *checked.entry(name).or_default() += !run[lane].1 as usize;
                }
                // Sensitivity of the test: the batch's widest band (what
                // upstream without STRICT_BAND would give the lane) often
                // scores higher than the lane's own band.
                let mut widened = targets[lane];
                widened.d_begin = widened.d_end - band;
                let portable = 2; // score8-portable / score16-portable
                if let (Some(own), Some(wider)) = (
                    &alone[portable].1,
                    &banded_families(&query, std::slice::from_ref(&widened), &matrix, &cbs, wide, false)[portable].1,
                ) {
                    widened_higher += (!own[0].1 && !wider[0].1 && wider[0].0 > own[0].0) as usize;
                }
            }
        }
        assert!(narrower > 1000 && widened_higher > 100, "{narrower} {widened_higher}");
        for name in ["score8-portable", "score16-portable", "trace8-portable", "trace16-portable"] {
            assert!(checked.get(name).copied().unwrap_or(0) > 300, "{name}: {checked:?}");
        }
    }

    /// The scalar single-target path must reproduce the narrow SIMD tiers,
    /// including which lanes they promote (masked letters with a negative
    /// query bias overflow the byte tier; long identities saturate it).
    #[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
    /// The row-offset banded endpoint loop that `banded_sw_cbs_endpoint` used
    /// before round 25; reference of the diagonal-layout kernel.
    /// C++ `SwipeConfig<false, VectorRowCounter, Sv, DummyIdMask>`: compute the
    /// best score and its end coordinates without allocating a traceback matrix.
    pub(super) fn banded_sw_cbs_endpoint_reference(
        query: &[Letter],
        subject: &[Letter],
        d_begin: i32,
        d_end: i32,
        score_matrix: &ScoreMatrix,
        query_cbs: &[i8],
        target_matrix: Option<&TargetMatrix>,
        matrix_scale: i32,
        scratch: &mut ScoreScratch,
    ) -> SwResult {
        let qlen = query.len();
        let slen = subject.len();
        let gap_open = (score_matrix.gap_open() + score_matrix.gap_extend()) * matrix_scale;
        let gap_extend = score_matrix.gap_extend() * matrix_scale;
        let neg_inf = i32::MIN / 4;
        let use_cbs = target_matrix.is_none() && !query_cbs.is_empty();
        let rows = qlen + 1;
        let band_rows = ((d_end - d_begin + 2).max(1) as usize).min(rows);
        scratch.prepare(band_rows, neg_inf);
        let mut best_score = 0i32;
        let mut best_i = 0usize;
        let mut best_j = 0usize;
        let mut prev_begin = usize::MAX;
        let mut prev_end = 0usize;

        for j in 1..=slen {
            let target_pos = j as i32 - 1;
            let lower = (d_begin + target_pos).max(0);
            let upper = (d_end + target_pos - 1).min(qlen as i32 - 1);
            if lower > upper {
                prev_begin = usize::MAX;
                prev_end = 0;
                continue;
            }
            let lower_i = lower as usize + 1;
            let upper_i = upper as usize + 1;
            for i in lower_i..=upper_i {
                let qpos = i - 1;
                let spos = j - 1;
                let ql = query[qpos];
                let sl = subject[spos];
                let match_score = if let Some(matrix) = target_matrix {
                    matrix.scores[(sl & LETTER_MASK) as usize * 32 + (ql & LETTER_MASK) as usize] as i32
                } else {
                    score_matrix.score(ql & LETTER_MASK, sl & LETTER_MASK)
                };
                let current_offset = i - lower_i;
                let cbs = if use_cbs { query_cbs[qpos] as i32 } else { 0 };
                let diag_score = if i > prev_begin {
                    let diag_offset = i - 1 - prev_begin;
                    if i - 1 < prev_end {
                        scratch.prev_h[diag_offset]
                    } else {
                        0
                    }
                } else {
                    0
                } + match_score
                    + cbs;
                let e_in = if i >= prev_begin {
                    let prev_offset = i - prev_begin;
                    if i < prev_end {
                        scratch.prev_e[prev_offset]
                    } else {
                        neg_inf
                    }
                } else {
                    neg_inf
                };
                let f_in = if i > lower_i {
                    scratch.f[current_offset - 1]
                } else {
                    neg_inf
                };
                let score = diag_score.max(e_in).max(f_in).max(0);
                scratch.curr_h[current_offset] = score;
                let e_extend = e_in - gap_extend;
                let f_extend = f_in - gap_extend;
                let open = score - gap_open;
                scratch.curr_e[current_offset] = e_extend.max(open);
                scratch.f[current_offset] = f_extend.max(open);
                if score > best_score || (score == best_score && j == best_j) {
                    best_score = score;
                    best_i = i;
                    best_j = j;
                }
            }
            std::mem::swap(&mut scratch.prev_h, &mut scratch.curr_h);
            std::mem::swap(&mut scratch.prev_e, &mut scratch.curr_e);
            prev_begin = lower_i;
            prev_end = upper_i + 1;
        }

        SwResult {
            score: best_score,
            query_end: best_i as i32,
            subject_end: best_j as i32,
            ..Default::default()
        }
    }


    #[test]
    fn banded_endpoint_matches_row_offset_reference() {
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap();
        let mut state = 0x1234_5678_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 33) as u32
        };
        let tmatrix = TargetMatrix::new((0..1024).map(|_| (next() % 15) as i8 - 7).collect(), -7, 7);
        let mut a = ScoreScratch::default();
        let mut b = ScoreScratch::default();
        for case in 0..800 {
            let qlen = 1 + next() as usize % 100;
            let query: Vec<Letter> = (0..qlen).map(|_| (next() % 21) as Letter).collect();
            let slen = 1 + next() as usize % 100;
            let subject: Vec<Letter> = if case % 3 == 0 {
                query.iter().cycle().skip(next() as usize % qlen).take(slen).copied().collect()
            } else {
                (0..slen).map(|_| (next() % 21) as Letter).collect()
            };
            let cbs: Vec<i8> = if case % 2 == 0 {
                Vec::new()
            } else {
                (0..qlen).map(|_| (next() % 9) as i8 - 4).collect()
            };
            let span = (qlen + slen + 6) as u32;
            let d_begin = (next() % span) as i32 - slen as i32 - 3;
            let d_end = d_begin + (next() % span) as i32 - 1;
            let (tm, scale) = if case % 7 == 0 { (Some(&tmatrix), 3) } else { (None, 1) };
            let got = banded_sw_cbs_endpoint(
                &query, &subject, d_begin, d_end, &matrix, &cbs, tm, scale, &mut a,
            );
            let want = banded_sw_cbs_endpoint_reference(
                &query, &subject, d_begin, d_end, &matrix, &cbs, tm, scale, &mut b,
            );
            assert_eq!(
                (got.score, got.query_end, got.subject_end),
                (want.score, want.query_end, want.subject_end),
                "case {case} band {d_begin}..{d_end}"
            );
        }
    }

    /// Round 25 (PM-1): for the narrow tiers, `banded_stat_target` promotes
    /// exactly the lanes the portable banded traceback kernels promote (gap
    /// limits, byte bias overflow inside the band, saturation) and otherwise
    /// gives their score and end cell, for batches of lanes with different
    /// bands, adjusted matrices and composition bias.
    #[test]
    fn banded_stat_target_matches_narrow_traceback_tiers() {
        // Kernel test: nothing to compare without the narrow kernels.
        if !simd_trace_narrow_portable::available() {
            return;
        }
        if !portable_narrow_kernel_selected() {
            return;
        }
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap();
        let byte_table: [i32; 32 * 32] = std::array::from_fn(|k| i32::from(matrix.matrix8()[k]));
        let mut state = 0xfeed_beef_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 33) as u32
        };
        let tmatrix = TargetMatrix::new((0..1024).map(|_| (next() % 21) as i8 - 9).collect(), -9, 11);
        let mut scratch = stat_full::BandScratch::default();
        let mut seen = [[0usize; 2]; 2];
        for case in 0..300 {
            let score_bin = case % 2;
            // Every tenth word-tier case: a 6,100 letter W run, whose
            // self-alignment (score 67,100) saturates the word tier.
            let long = score_bin == 1 && case % 10 == 1;
            let qlen = if long { 6100 } else { 1 + next() as usize % [120, 400][score_bin] };
            let query: Vec<Letter> = if long {
                vec![17; qlen]
            } else {
                (0..qlen).map(|_| (next() % 20) as Letter).collect()
            };
            let cbs: Vec<i8> = match case % 3 {
                0 => Vec::new(),
                1 => (0..qlen).map(|_| (next() % 7) as i8 - 3).collect(),
                _ => (0..qlen).map(|_| ((next() % 241) as i32 - 120) as i8).collect(),
            };
            let lanes = 1 + next() as usize % [16, 8][score_bin];
            let subjects: Vec<Vec<Letter>> = (0..lanes)
                .map(|k| {
                    if k % 3 == 0 {
                        // A copy (with a shifted start): saturates the tier.
                        let mut s: Vec<Letter> = query.clone();
                        if !(long && k == 0) {
                            s.drain(..next() as usize % s.len().min(5));
                        }
                        s
                    } else {
                        (0..1 + next() as usize % 150).map(|_| (next() % 20) as Letter).collect()
                    }
                })
                .collect();
            let targets: Vec<simd_trace::TraceTarget<'_>> = subjects
                .iter()
                .enumerate()
                .map(|(k, subject)| {
                    let slen = subject.len() as i32;
                    let (d_begin, d_end) = if long && k == 0 {
                        (-5, 6)
                    } else {
                        let d_begin = (next() % (qlen as u32 + 20)) as i32 - slen.min(40) - 10;
                        (d_begin, d_begin + 1 + (next() % 60) as i32)
                    };
                    let (m, scale) = match (case + k) % 7 {
                        0 => (Some(&tmatrix), 2),
                        // Gap penalties beyond the byte (and, at 1,500, the
                        // word) lane range.
                        1 => (Some(&tmatrix), [6, 1500][score_bin]),
                        _ => (None, 1),
                    };
                    simd_trace::TraceTarget {
                        subject,
                        d_begin,
                        d_end,
                        matrix: m,
                        matrix_scale: scale,
                    }
                })
                .collect();
            let batch = if score_bin == 0 {
                simd_trace_narrow_portable::trace_batch_i8(&query, &targets, &matrix, &cbs, false)
            } else {
                simd_trace_narrow_portable::trace_batch_i16(&query, &targets, &matrix, &cbs, false)
            }
            .unwrap();
            for (lane, target) in targets.iter().enumerate() {
                let got = banded_stat_target(
                    &query,
                    target,
                    &matrix,
                    &byte_table,
                    &cbs,
                    score_bin,
                    stat_full::StatKind::Forward,
                    &mut scratch,
                );
                let promoted = batch.overflow_mask & (1 << lane) != 0;
                seen[score_bin][usize::from(promoted)] += 1;
                assert_eq!(got.is_none(), promoted, "case {case} lane {lane}");
                if let Some(got) = got {
                    let want = &batch.results[lane];
                    assert_eq!(got.score, want.score, "case {case} lane {lane}");
                    if want.score > 0 {
                        assert_eq!(
                            (got.max_i + 1, got.max_j + 1),
                            (want.query_end, want.subject_end),
                            "case {case} lane {lane}"
                        );
                    }
                }
            }
        }
        assert!(seen.iter().flatten().all(|&n| n > 20), "{seen:?}");
    }

    /// Round 25 (PM-1): the banded statistics kernel computes the cells, the
    /// score and the end coordinates of the banded i32 traceback recurrence
    /// it replaces, for bands inside, overhanging and outside the matrix.
    #[test]
    fn banded_stat_kernel_matches_banded_traceback_scores_and_ends() {
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap();
        let go = matrix.gap_open() + matrix.gap_extend();
        let ge = matrix.gap_extend();
        let mut state = 0x0bad_5eed_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 33) as u32
        };
        let tmatrix = Arc::new(TargetMatrix::new(
            (0..1024).map(|_| (next() % 15) as i8 - 7).collect(),
            -7,
            7,
        ));
        let mut tb = TracebackScratch::default();
        let mut sb = stat_full::BandScratch::default();
        let mut nonzero = 0;
        for case in 0..600 {
            let qlen = 1 + next() as usize % 120;
            let query: Vec<Letter> = (0..qlen).map(|_| (next() % 20) as Letter).collect();
            let subject: Vec<Letter> = if case % 4 == 0 {
                let mut s = query.clone();
                let cut = next() as usize % s.len();
                s.drain(cut..(cut + next() as usize % 9).min(s.len()));
                s.extend((0..next() % 30).map(|_| (next() % 20) as Letter));
                if s.is_empty() {
                    s.push(1);
                }
                s
            } else {
                (0..1 + next() as usize % 120).map(|_| (next() % 20) as Letter).collect()
            };
            let slen = subject.len() as i32;
            let cbs: Vec<i8> = if case % 3 == 0 {
                Vec::new()
            } else {
                (0..qlen).map(|_| (next() % 7) as i8 - 3).collect()
            };
            let span = (qlen as i32 + slen + 6) as u32;
            let d_begin = (next() % span) as i32 - slen - 3;
            let d_end = d_begin + 1 + (next() % span) as i32;
            let (tm, scale) = if case % 5 == 0 {
                (Some(tmatrix.as_ref()), 2)
            } else {
                (None, 1)
            };
            let want = banded_sw_table_range(
                &query,
                &subject,
                d_begin,
                d_end,
                matrix.matrix32(),
                &matrix,
                &cbs,
                tm,
                scale,
                &mut tb,
            );
            for kind in [
                stat_full::StatKind::None,
                stat_full::StatKind::Forward,
                stat_full::StatKind::Backward,
            ] {
                let got = stat_full::stat_banded_sw(
                    &query,
                    &subject,
                    d_begin,
                    d_end,
                    matrix.matrix32(),
                    go * scale,
                    ge * scale,
                    &cbs,
                    tm,
                    kind,
                    &mut sb,
                );
                assert_eq!(got.score, want.score, "case {case}");
                if want.score > 0 {
                    assert_eq!(
                        (got.max_i + 1, got.max_j + 1),
                        (want.query_end, want.subject_end),
                        "case {case}"
                    );
                }
            }
            nonzero += usize::from(want.score > 0);
        }
        assert!(nonzero > 300);
    }

    #[test]
    fn scalar_single_target_matches_narrow_tiers() {
        // Kernel test: nothing to compare without the narrow kernels.
        if !simd_trace_narrow_portable::available() {
            return;
        }
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap();
        if !portable_narrow_kernel_selected() {
            // Round 4 R4-3: on AVX2 hosts the narrow tiers run the AVX2 port,
            // whose bias saturation and promotion rules differ; a lone target
            // must take that kernel, not the scalar replacement.
            let query: Vec<Letter> = vec![0, 1, 2, 3];
            let target = simd_trace::TraceTarget {
                subject: &query,
                d_begin: -3,
                d_end: 4,
                matrix: None,
                matrix_scale: 1,
            };
            for bin in 0..2 {
                assert!(scalar_lane_plan(&query, &target, &matrix, &[], bin, false).is_none());
            }
            return;
        }
        let byte_table: [i32; 32 * 32] = std::array::from_fn(|k| i32::from(matrix.matrix8()[k]));
        let mut state = 0x5ca1_ab1e_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 33) as u32
        };
        let mut promoted = [0usize; 2];
        let mut computed = [0usize; 2];
        for case in 0..400 {
            let qlen = 5 + next() as usize % 70;
            let query: Vec<Letter> = (0..qlen).map(|_| (next() % 20) as Letter).collect();
            let mut subject: Vec<Letter> = if case % 7 == 0 {
                query.repeat(1 + next() as usize % 4)
            } else {
                (0..3 + next() as usize % 80).map(|_| (next() % 20) as Letter).collect()
            };
            if case % 3 == 0 {
                let b = next() as usize % subject.len();
                let e = (b + next() as usize % 9).min(subject.len());
                subject[b..e].fill(crate::basic::value::SUPER_HARD_MASK);
            }
            let cbs: Vec<i8> = if case % 5 == 0 {
                Vec::new()
            } else {
                (0..qlen).map(|_| (next() % 7) as i8 - 3).collect()
            };
            let target = simd_trace::TraceTarget {
                subject: &subject,
                d_begin: -(subject.len() as i32 - 1),
                d_end: qlen as i32,
                matrix: None,
                matrix_scale: 1,
            };
            for bin in 0..2 {
                let simd = if bin == 0 {
                    simd_trace_narrow_portable::trace_batch_i8(&query, &[target], &matrix, &cbs, false)
                } else {
                    simd_trace_narrow_portable::trace_batch_i16(&query, &[target], &matrix, &cbs, false)
                }
                .unwrap();
                let scalar = match scalar_lane_plan(&query, &target, &matrix, &cbs, bin, false) {
                    Some(ScalarLane::Overflow) => None,
                    Some(ScalarLane::Run(table)) => {
                        assert!(matches!(table, ScalarTable::Byte));
                        let sw = banded_sw_table_range(
                            &query,
                            &subject,
                            target.d_begin,
                            target.d_end,
                            &byte_table,
                            &matrix,
                            &cbs,
                            None,
                            1,
                            &mut TracebackScratch::default(),
                        );
                        (sw.score < [255, 65535][bin]).then_some(sw)
                    }
                    None => panic!("full-matrix narrow lane must take the scalar path"),
                };
                assert_eq!(simd.overflow_mask == 1, scalar.is_none(), "case {case} bin {bin}");
                if let Some(sw) = scalar {
                    computed[bin] += 1;
                    let got = &simd.results[0];
                    assert_eq!(
                        (got.score, got.query_begin, got.query_end, got.subject_begin, got.subject_end),
                        (sw.score, sw.query_begin, sw.query_end, sw.subject_begin, sw.subject_end),
                        "case {case} bin {bin}"
                    );
                    assert_eq!(got.operations, sw.operations, "case {case} bin {bin}");
                    assert_eq!(
                        (got.identities, got.mismatches, got.gap_openings, got.gaps, got.length),
                        (sw.identities, sw.mismatches, sw.gap_openings, sw.gaps, sw.length)
                    );
                } else {
                    promoted[bin] += 1;
                }
            }
        }
        assert!(promoted[0] > 0 && computed[0] > 0 && computed[1] > 0);
    }

    #[test]
    fn test_dp_target_banded_cols() {
        assert_eq!(DpTarget::banded_cols(10, 10, -1, 2), 10);
        assert_eq!(DpTarget::banded_cols(10, 5, 2, 5), 5);
    }

    #[test]
    fn test_hsp_values_have_coords() {
        assert!(have_coords(HspValues::TRANSCRIPT));
        assert!(have_coords(HspValues::COORDS));
        assert!(!have_coords(HspValues::QUERY_COORDS));
    }

    #[test]
    fn test_bin_coords_promotes_to_reversed_bin() {
        let b = bin(
            HspValues::COORDS,
            100,
            40,
            0,
            100,
            0,
            0,
            127,
            i64::MAX,
            false,
        );
        assert_eq!(b, 3);
    }

    #[test]
    fn test_mismatch_est() {
        assert_eq!(mismatch_est(10, 7, 0, HspValues::MISMATCHES), 7);
        assert_eq!(mismatch_est(10, 7, 4, HspValues::MISMATCHES), 4);
        assert_eq!(mismatch_est(10, 7, 4, HspValues::COORDS), 0);
    }

    #[test]
    fn full_matrix_none_retains_dummy_query_row_and_true_subject_endpoint() {
        let matrix = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        // NONE uses DummyRowCounter, so the byte score tier must accept a
        // query longer than its real row counter. Trailing X residues leave
        // the best subject column before the end of the actual target.
        let query = vec![0; 300];
        let subject = vec![0, 0, 0, 0, 23, 23, 23, 23];
        let target = DpTarget::full(subject, 8, 0, CarryOver::default());
        let mut params = Params::new(&query, &matrix);
        params.flags = Flags::FULL_MATRIX;
        params.v = HspValues::NONE;
        params.swipe_bin = 0;
        params.max_evalue = f64::MAX;
        let scalar = full_score_endpoint(&target, &params, 0, &mut ScoreScratch::default());
        assert_eq!(
            (scalar.score, scalar.query_end, scalar.subject_end),
            (16, 1, 4)
        );
        let mut overflow = TargetVec::default();
        let output = dispatch_swipe(&[target], &mut overflow, &params);
        assert!(overflow.empty());
        assert_eq!(output.len(), 1);
        let hsp = &output[0];
        assert_eq!(hsp.score, 16);
        assert_eq!((hsp.query_range.begin, hsp.query_range.end), (0, 1));
        assert_eq!(
            (hsp.query_source_range.begin, hsp.query_source_range.end),
            (0, 1)
        );
        assert_eq!((hsp.subject_range.begin, hsp.subject_range.end), (0, 4));
        assert_eq!(
            (hsp.subject_source_range.begin, hsp.subject_source_range.end),
            (0, 4)
        );
        assert_eq!((hsp.length, hsp.identities), (0, 0));
    }

    #[test]
    fn full_matrix_hsps_keep_the_upstream_default_diagonal_culling_key() {
        let matrix = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query = vec![0; 4];
        let subject = vec![0; 8];
        let target = DpTarget::full(subject.clone(), 8, 0, CarryOver::default());
        let mut params = Params::new(&query, &matrix);
        params.flags = Flags::FULL_MATRIX;
        params.v = HspValues::TRANSCRIPT;
        let result = SwResult {
            score: 16,
            query_begin: 0,
            query_end: 4,
            subject_begin: 0,
            subject_end: 4,
            length: 4,
            identities: 4,
            operations: vec![(EditOperation::Match, 4)],
            ..Default::default()
        };
        let traced = traceback_hsp(&target, &subject, -7, 4, result.clone(), &params).unwrap();
        let endpoint = endpoint_hsp(&target, -7, 4, result, &params).unwrap();
        let scored = score_only_hsp(&target, 16, -7, 4, &params).unwrap();
        for hsp in [&traced, &endpoint, &scored] {
            assert_eq!((hsp.d_begin, hsp.d_end), (0, 0));
        }
        let mut primary = traced.clone();
        primary.d_begin = -5;
        primary.d_end = 3;
        let mut hsps = vec![traced, primary];
        crate::align::culling::inner_hsp_culling(&mut hsps, 0, 50.0);
        assert_eq!(hsps.len(), 1);
        assert_eq!(hsps[0].d_begin, -5);
    }

    #[test]
    fn traceback_preserves_upstream_wire_operations_and_long_gap_chunk_order() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query = vec![0; 135];
        let subject = vec![0; 8];
        let target = DpTarget::new(
            subject.clone(),
            8,
            -1,
            136,
            0,
            135,
            CarryOver::default(),
            Anchor::default(),
        );
        let mut params = Params::new(&query, &sm);
        params.v = HspValues::TRANSCRIPT;
        let result = SwResult {
            score: 40,
            query_begin: 0,
            query_end: 135,
            subject_begin: 0,
            subject_end: 8,
            length: 135,
            identities: 8,
            mismatches: 0,
            gap_openings: 1,
            gaps: 127,
            operations: vec![
                (EditOperation::Match, 4),
                (EditOperation::Insertion, 127),
                (EditOperation::Match, 4),
            ],
        };
        let hsp = traceback_hsp(&target, &subject, -1, 136, result, &params).unwrap();
        let bytes: Vec<_> = hsp.transcript.data().iter().map(|op| op.code).collect();
        // C++ Hsp::push_match appends count 1 without merging. Backward
        // traceback emits gap chunks 63/63/1 before reversing the transcript.
        assert_eq!(bytes, [1, 1, 1, 1, 0x41, 0x7f, 0x7f, 1, 1, 1, 1, 0]);
    }

    #[test]
    fn forward_traceback_respects_requested_hsp_values() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query: Vec<Letter> = vec![0; 12];
        let subject: Vec<Letter> = vec![0; 14];
        let target = DpTarget::new(
            subject.clone(),
            subject.len() as i32,
            -4,
            5,
            0,
            query.len() as i32,
            CarryOver::default(),
            Anchor::default(),
        );
        let sw = SwResult {
            score: 40,
            query_begin: 3,
            query_end: 11,
            subject_begin: 4,
            subject_end: 13,
            length: 9,
            identities: 7,
            mismatches: 2,
            gap_openings: 1,
            gaps: 0,
            operations: Vec::new(),
        };

        let mut coords = Params::new(&query, &sm);
        coords.v = HspValues::COORDS;
        let hsp = traceback_hsp(&target, &subject, -4, 5, sw.clone(), &coords).unwrap();
        assert_eq!(hsp.query_range, Interval::new(3, 11));
        assert_eq!(hsp.subject_range, Interval::new(4, 13));
        assert_eq!((hsp.identities, hsp.length), (0, 0));
        assert_eq!((hsp.mismatches, hsp.gap_openings), (0, 0));

        let endpoint = endpoint_hsp(&target, -4, 5, sw.clone(), &coords).unwrap();
        assert!(!endpoint.backtraced);
        assert!(endpoint.transcript.data().is_empty());
        assert_eq!(endpoint.query_range, Interval::new(0, 11));
        assert_eq!(endpoint.subject_range, Interval::new(0, 13));
        assert_eq!((endpoint.identities, endpoint.length), (0, 0));

        let mut values = Params::new(&query, &sm);
        values.v = HspValues::COORDS
            | HspValues::IDENT
            | HspValues::LENGTH
            | HspValues::MISMATCHES
            | HspValues::GAP_OPENINGS;
        let hsp = traceback_hsp(&target, &subject, -4, 5, sw, &values).unwrap();
        assert_eq!(hsp.query_range, Interval::new(3, 11));
        assert_eq!(hsp.subject_range, Interval::new(4, 13));
        assert_eq!((hsp.identities, hsp.length), (7, 9));
        assert_eq!((hsp.mismatches, hsp.gap_openings), (2, 1));
    }

    #[test]
    fn test_swipe_single_target_self_alignment() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query: Vec<Letter> = vec![0, 1, 2, 3, 4, 5, 6];
        let mut ts = targets();
        ts[0].push_back(DpTarget::new(
            query.clone(),
            query.len() as i32,
            -1,
            2,
            0,
            query.len() as i32,
            CarryOver::default(),
            Anchor::default(),
        ));
        let mut params = Params::new(&query, &sm);
        params.v = HspValues::TRANSCRIPT | HspValues::COORDS;
        let statistics = Arc::new(Mutex::new(Statistics::new()));
        params.statistics = Some(statistics.clone());
        let out = swipe(&ts, &mut params);
        assert_eq!(out.len(), 1);
        assert!(out[0].score > 0);
        assert_eq!(out[0].query_range, Interval::new(0, query.len() as i32));
        assert_eq!(out[0].subject_range, Interval::new(0, query.len() as i32));
        let statistics = statistics.lock().unwrap();
        // Source returns directly when Params::thread_pool is null, before
        // incrementing its queued-task counters.
        assert_eq!(statistics.get(StatValue::SwipeTasksTotal), 0);
        assert!(statistics.get(StatValue::GrossDpCells) > 0);
        assert!(statistics.get(StatValue::TimeTracebackSw) >= 0);
    }

    /// Round 17 (BP-3): PARALLEL score-only full-matrix ranges dispatched
    /// with kernel results from the shared-counter streams give exactly the
    /// HSPs, overflow targets and their order of a direct dispatch.
    /// Round 25 (PM-2): the saturation column a refilling full-matrix kernel
    /// reports for a promoted target is the one the scalar model
    /// (`full_matrix_saturation_column`) computes, for both tiers, forward
    /// and reversed targets, composition bias and adjusted matrices.
    #[test]
    fn refilling_kernel_saturation_column_matches_model() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let mut state = 0x5a7c_0123_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 33) as u32
        };
        let tm = Arc::new(TargetMatrix::new((0..1024).map(|_| (next() % 17) as i8 - 5).collect(), -5, 11));
        for bin in [0usize, 1] {
            let qlen = [150, 6200][bin];
            let query: Vec<Letter> = (0..qlen)
                .map(|i| if bin == 1 && i % 50 != 0 { 17 } else { (next() % 20) as Letter })
                .collect();
            let cbs: Vec<i8> = (0..qlen).map(|_| (next() % 5) as i8 - 2).collect();
            let count = [300, 12][bin];
            let targets: Vec<DpTarget> = (0..count)
                .map(|i| {
                    let mut seq: Vec<Letter> = if i % 3 == 0 {
                        query.clone()
                    } else if i % 3 == 1 {
                        let mut s = query.clone();
                        s.drain(..next() as usize % 40);
                        s.extend((0..next() % 60).map(|_| (next() % 20) as Letter));
                        s
                    } else {
                        (0..1 + next() as usize % 300).map(|_| (next() % 20) as Letter).collect()
                    };
                    if seq.is_empty() {
                        seq.push(3);
                    }
                    let tlen = seq.len() as i32;
                    let t = DpTarget::new(
                        seq,
                        tlen,
                        -(tlen - 1),
                        qlen as i32,
                        i as i64,
                        qlen as i32,
                        CarryOver::default(),
                        Anchor::default(),
                    );
                    if i % 5 == 4 {
                        t.with_matrix(tm.clone(), 1)
                    } else {
                        t
                    }
                })
                .collect();
            let mut checked = 0;
            for reverse in [false, true] {
                for bias in [None, Some(&cbs[..])] {
                    let mut p = Params::new(&query, &sm);
                    p.v = HspValues::NONE;
                    p.flags = Flags::FULL_MATRIX;
                    p.swipe_bin = bin as i32;
                    p.reverse_targets = reverse;
                    p.composition_bias = bias;
                    let mut scratch = DispatchScratch::default();
                    let mut overflow = TargetVec::default();
                    let _ = dispatch_swipe_with_scratch(&targets, &mut overflow, &p, &mut scratch, None);
                    for &(id, column) in &scratch.saturation_columns {
                        let target = targets.iter().find(|t| t.target_idx == id).unwrap();
                        assert_eq!(
                            column,
                            full_matrix_saturation_column(target, &p, bin),
                            "bin {bin} reverse {reverse} target {id}"
                        );
                        checked += 1;
                    }
                    assert!(scratch.saturation_columns.len() <= overflow.size() as usize);
                }
            }
            // Hosts without a refilling kernel (AVX2, or no SIMD level) give
            // no hints.
            #[cfg(any(target_arch = "aarch64"))]
            if crate::util::simd::neon() {
                assert!(checked > [100, 8][bin], "bin {bin}: {checked}");
            }
            let _ = checked;
        }
    }

    /// Round 25 (PM-3): the plain-arithmetic i32 full-matrix score pass gives
    /// the score and subject end of the independent statistics kernel, with
    /// and without bias, for standard and adjusted matrices, both directions.
    #[test]
    fn full_score_endpoint_i32_matches_stat_kernel() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let mut state = 0x77aa_1357_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 33) as u32
        };
        let tm = Arc::new(TargetMatrix::new((0..1024).map(|_| (next() % 17) as i8 - 8).collect(), -8, 8));
        let mut scratch = ScoreScratch::default();
        for case in 0..200 {
            let qlen = 1 + next() as usize % 150;
            let query: Vec<Letter> = (0..qlen).map(|_| (next() % 20) as Letter).collect();
            let cbs: Vec<i8> = (0..qlen).map(|_| (next() % 9) as i8 - 4).collect();
            let seq: Vec<Letter> = if case % 3 == 0 {
                query.iter().rev().copied().chain((0..next() % 20).map(|_| 1)).collect()
            } else {
                (0..1 + next() as usize % 150).map(|_| (next() % 20) as Letter).collect()
            };
            let tlen = seq.len() as i32;
            let mut target = DpTarget::new(
                seq.clone(),
                tlen,
                -(tlen - 1),
                qlen as i32,
                0,
                qlen as i32,
                CarryOver::default(),
                Anchor::default(),
            );
            if case % 4 == 1 {
                target = target.with_matrix(tm.clone(), 1);
            }
            for reverse in [false, true] {
                for bias in [None, Some(&cbs[..])] {
                    let mut p = Params::new(&query, &sm);
                    p.flags = Flags::FULL_MATRIX;
                    p.reverse_targets = reverse;
                    p.composition_bias = bias;
                    let got = full_score_endpoint_i32(&target, &p, &mut scratch);
                    let oriented: Vec<Letter> =
                        if reverse { seq.iter().rev().copied().collect() } else { seq.clone() };
                    // The pass adds the bias to every lane, adjusted or not.
                    let want = {
                        let mut s = stat_full::StatScratch::default();
                        let go = sm.gap_open() + sm.gap_extend();
                        match target.matrix.as_deref() {
                            None => stat_full::stat_full_sw(
                                &query, &oriented, sm.matrix32(), go, sm.gap_extend(),
                                bias.unwrap_or(&[]), None, stat_full::StatKind::None, &mut s,
                            ),
                            Some(m) => {
                                let table: [i32; 1024] = std::array::from_fn(|k| {
                                    i32::from(m.scores[(k % 32) * 32 + k / 32])
                                });
                                stat_full::stat_full_sw(
                                    &query, &oriented, &table, go, sm.gap_extend(),
                                    bias.unwrap_or(&[]), None, stat_full::StatKind::None, &mut s,
                                )
                            }
                        }
                    };
                    assert_eq!(got.score, want.score, "case {case}");
                    if want.score > 0 {
                        assert_eq!(got.subject_end, want.max_j + 1, "case {case}");
                    }
                }
            }
        }
    }

    /// Round 25 (PM-2): the saturation column the portable narrow traceback
    /// kernels report for a promoted full-matrix target is the scalar
    /// model's.
    #[test]
    fn narrow_trace_saturation_column_matches_model() {
        if !simd_trace_narrow_portable::available() || !portable_narrow_kernel_selected() {
            return;
        }
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let mut state = 0x0dd5_eed5_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 33) as u32
        };
        let tm = Arc::new(TargetMatrix::new((0..1024).map(|_| (next() % 17) as i8 - 5).collect(), -5, 11));
        let mut checked = [0usize; 2];
        for bin in [0usize, 1] {
            let qlen = [120, 6400][bin];
            let query: Vec<Letter> = (0..qlen)
                .map(|i| if bin == 1 && i % 60 != 0 { 17 } else { (next() % 20) as Letter })
                .collect();
            let cbs: Vec<i8> = (0..qlen).map(|_| (next() % 5) as i8 - 2).collect();
            let count = [64, 2][bin];
            let targets: Vec<DpTarget> = (0..count)
                .map(|i| {
                    let mut seq: Vec<Letter> = if i % 2 == 0 {
                        let mut s = query.clone();
                        s.drain(..next() as usize % 30);
                        s
                    } else {
                        (0..1 + next() as usize % 200).map(|_| (next() % 20) as Letter).collect()
                    };
                    if seq.is_empty() {
                        seq.push(3);
                    }
                    let tlen = seq.len() as i32;
                    let t = DpTarget::new(
                        seq,
                        tlen,
                        -(tlen - 1),
                        qlen as i32,
                        i as i64,
                        qlen as i32,
                        CarryOver::default(),
                        Anchor::default(),
                    );
                    if i % 5 == 4 {
                        t.with_matrix(tm.clone(), 1)
                    } else {
                        t
                    }
                })
                .collect();
            for reverse in [false, true] {
                for bias in [None, Some(&cbs[..])] {
                    let mut p = Params::new(&query, &sm);
                    p.v = HspValues::TRANSCRIPT;
                    p.flags = Flags::FULL_MATRIX;
                    p.swipe_bin = bin as i32;
                    p.reverse_targets = reverse;
                    p.composition_bias = bias;
                    let mut scratch = DispatchScratch::default();
                    let mut overflow = TargetVec::default();
                    let _ = dispatch_swipe_with_scratch(&targets, &mut overflow, &p, &mut scratch, None);
                    for &(id, column) in &scratch.saturation_columns {
                        let target = targets.iter().find(|t| t.target_idx == id).unwrap();
                        assert_eq!(
                            column,
                            full_matrix_saturation_column(target, &p, bin),
                            "bin {bin} reverse {reverse} target {id}"
                        );
                        checked[bin] += 1;
                    }
                }
            }
        }
        assert!(checked[0] > 40 && checked[1] >= 2, "{checked:?}");
    }

    #[test]
    fn precomputed_full_matrix_dispatch_matches_direct_dispatch() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let mut state = 0x2bad_cafe_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 33) as u32
        };
        let query: Vec<Letter> = (0..180).map(|_| (next() % 20) as Letter).collect();
        let cbs: Vec<i8> = (0..query.len()).map(|_| (next() % 5) as i8 - 2).collect();
        let targets: Vec<DpTarget> = (0..400)
            .map(|i| {
                let seq: Vec<Letter> = match i % 7 {
                    0 => query.clone(),
                    1 => (0..1500 + next() as usize % 1500).map(|_| (next() % 20) as Letter).collect(),
                    _ => (0..1 + next() as usize % 400).map(|_| (next() % 20) as Letter).collect(),
                };
                let tlen = seq.len() as i32;
                DpTarget::new(
                    seq,
                    tlen,
                    -(tlen - 1),
                    query.len() as i32,
                    i as i64,
                    query.len() as i32,
                    CarryOver::default(),
                    Anchor::default(),
                )
            })
            .collect();
        for bin in [0, 1] {
            let mut p = Params::new(&query, &sm);
            p.v = HspValues::NONE;
            p.flags = Flags::FULL_MATRIX;
            p.swipe_bin = bin;
            p.composition_bias = Some(&cbs);
            assert!(full_many_streamable(&p));
            let pre: Vec<AtomicU64> = (0..targets.len() + 5).map(|_| AtomicU64::new(0)).collect();
            if !full_many_stream(&targets, &p, 3, &pre) {
                return;
            }
            let mut compared = 0;
            for range in (0..targets.len()).step_by(64).map(|i| i..(i + 64).min(targets.len())) {
                let (mut o1, mut o2) = (TargetVec::default(), TargetVec::default());
                let direct = dispatch_swipe(&targets[range.clone()], &mut o1, &p);
                let via = dispatch_swipe_precomputed(&targets[range.clone()], &mut o2, &p, &pre[range]);
                let key = |h: &Hsp| (h.swipe_target, h.score, h.query_range, h.subject_range);
                assert_eq!(
                    direct.iter().map(key).collect::<Vec<_>>(),
                    via.iter().map(key).collect::<Vec<_>>()
                );
                let ids = |o: &TargetVec| o.as_slice().iter().map(|t| t.target_idx).collect::<Vec<_>>();
                assert_eq!(ids(&o1), ids(&o2));
                compared += direct.len() + o1.size() as usize;
            }
            assert!(compared > 50, "bin {bin}: {compared}");
        }
    }

    /// Round 18 (R18-RV-1): the shared stream result slots hold every
    /// score-only kernel result exactly.
    #[test]
    fn stream_result_packing_round_trips() {
        for score in [0, 1, 127, 255, 32_767, 65_535] {
            for subject_end in [0, 1, 5_000, i32::MAX] {
                for saturated in [false, true] {
                    let endpoint = simd_endpoint::Endpoint { score, query_end: 1, subject_end };
                    assert_eq!(
                        unpack_stream_result(pack_stream_result(endpoint, saturated)),
                        (endpoint, saturated)
                    );
                }
            }
        }
    }

    #[test]
    fn test_i8_saturation_promotes_target_to_i16_bin() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query: Vec<Letter> = vec![17; 30];
        let target = DpTarget::new(
            query.clone(),
            query.len() as i32,
            0,
            1,
            9,
            query.len() as i32,
            CarryOver::default(),
            Anchor::default(),
        );
        let mut direct_params = Params::new(&query, &sm);
        direct_params.swipe_bin = 0;
        direct_params.v = HspValues::NONE;
        let mut overflow = TargetVec::default();
        let direct = dispatch_swipe(std::slice::from_ref(&target), &mut overflow, &direct_params);
        assert!(
            direct.is_empty(),
            "direct={:?}, overflow={}",
            direct.iter().map(|h| h.score).collect::<Vec<_>>(),
            overflow.size()
        );
        assert_eq!(overflow.size(), 1);

        let mut bins = targets();
        bins[0].push_back(target);
        let mut params = Params::new(&query, &sm);
        params.v = HspValues::NONE;
        let output = swipe(&bins, &mut params);
        assert_eq!(output.len(), 1);
        assert_eq!(output[0].score, 330);
        assert_eq!(output[0].swipe_target, 9);
    }

    #[test]
    fn test_traceback_i8_saturation_promotes_target_to_i16_bin() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query: Vec<Letter> = vec![17; 30];
        let target = DpTarget::new(
            query.clone(),
            query.len() as i32,
            0,
            1,
            10,
            query.len() as i32,
            CarryOver::default(),
            Anchor::default(),
        );
        let mut direct_params = Params::new(&query, &sm);
        direct_params.swipe_bin = 0;
        direct_params.v = HspValues::TRANSCRIPT | HspValues::COORDS;
        let mut overflow = TargetVec::default();
        let batch = vec![target.clone(), target.clone(), target.clone()];
        let direct = dispatch_swipe(&batch, &mut overflow, &direct_params);
        assert!(direct.is_empty());
        assert_eq!(overflow.size(), 3);

        let mut bins = targets();
        bins[0].push_back_vec(&TargetVec {
            targets: batch,
            max_len: 30,
        });
        let mut params = Params::new(&query, &sm);
        params.v = HspValues::TRANSCRIPT | HspValues::COORDS;
        let output = swipe(&bins, &mut params);
        assert_eq!(output.len(), 3);
        assert_eq!(output[0].score, 330);
        assert_eq!(output[0].swipe_bin, 1);
        assert_eq!(output[0].query_range, Interval::new(0, 30));
        assert_eq!(output[0].subject_range, Interval::new(0, 30));
    }

    #[test]
    fn test_coords_endpoint_i8_saturation_promotes_to_i16_bin() {
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        if !crate::util::simd::avx2() {
            return;
        }
        #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
        return;

        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query: Vec<Letter> = vec![17; 30];
        let target = DpTarget::new(
            query.clone(),
            query.len() as i32,
            0,
            1,
            11,
            query.len() as i32,
            CarryOver::default(),
            Anchor::default(),
        );
        let mut params = Params::new(&query, &sm);
        params.swipe_bin = SCORE_BINS as i32;
        params.v = HspValues::COORDS;
        let mut overflow = TargetVec::default();
        let out = dispatch_swipe(std::slice::from_ref(&target), &mut overflow, &params);
        assert!(out.is_empty());
        assert_eq!(overflow.size(), 1);

        params.swipe_bin += 1;
        let promoted = dispatch_swipe(overflow.as_slice(), &mut TargetVec::default(), &params);
        assert_eq!(promoted.len(), 1);
        assert_eq!(promoted[0].score, 330);
        assert_eq!(promoted[0].query_range, Interval::new(0, 30));
        assert_eq!(promoted[0].subject_range, Interval::new(0, 30));
        assert!(!promoted[0].backtraced);
        assert!(promoted[0].transcript.data().is_empty());
    }

    #[test]
    fn test_coords_endpoint_i16_saturation_promotes_to_i32_bin() {
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        if !crate::util::simd::avx2() {
            return;
        }
        #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
        return;

        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 100_000).unwrap();
        let query: Vec<Letter> = vec![0; 512];
        let bias = vec![i8::MAX; query.len()];
        let target = DpTarget::new(
            query.clone(),
            query.len() as i32,
            0,
            1,
            12,
            query.len() as i32,
            CarryOver::default(),
            Anchor::default(),
        );
        let mut params = Params::new(&query, &sm);
        params.composition_bias = Some(&bias);
        params.swipe_bin = SCORE_BINS as i32 + 1;
        params.v = HspValues::COORDS;
        let mut overflow = TargetVec::default();
        let out = dispatch_swipe(std::slice::from_ref(&target), &mut overflow, &params);
        assert!(out.is_empty());
        assert_eq!(overflow.size(), 1);

        params.swipe_bin += 1;
        let promoted = dispatch_swipe(overflow.as_slice(), &mut TargetVec::default(), &params);
        assert_eq!(promoted.len(), 1);
        assert_eq!(
            promoted[0].score,
            (sm.score(0, 0) + i8::MAX as i32) * query.len() as i32
        );
        assert_eq!(promoted[0].query_range, Interval::new(0, 512));
        assert_eq!(promoted[0].subject_range, Interval::new(0, 512));
    }

    #[test]
    fn test_semi_global_i8_promotion_keeps_delta_zero_score() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query: Vec<Letter> = vec![17; 20];
        let mut bins = targets();
        bins[0].push_back(DpTarget::new(
            query.clone(),
            query.len() as i32,
            0,
            1,
            5,
            query.len() as i32,
            CarryOver::default(),
            Anchor::default(),
        ));
        let mut params = Params::new(&query, &sm);
        params.v = HspValues::NONE;
        params.flags = Flags::SEMI_GLOBAL;
        let output = swipe(&bins, &mut params);
        assert_eq!(output.len(), 1);
        assert_eq!(output[0].score, 220);
        assert_eq!(output[0].swipe_target, 5);
        assert_eq!(output[0].swipe_bin, 1);
    }

    #[test]
    fn test_swipe_set_self_alignment() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query: Vec<Letter> = vec![0, 1, 2, 3, 4, 5, 6];
        let mut subjects = SequenceSet::new();
        subjects.push(&query);
        let mut params = Params::new(&query, &sm);
        params.v = HspValues::TRANSCRIPT | HspValues::COORDS;
        let out = swipe_set(&subjects, &mut params);
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].swipe_target, 0);
        assert_eq!(out[0].query_range, Interval::new(0, query.len() as i32));
        assert_eq!(out[0].subject_range, Interval::new(0, query.len() as i32));
    }

    #[test]
    fn test_full_matrix_swipe_set_self_alignment() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query: Vec<Letter> = vec![0, 1, 2, 3, 4, 5, 6];
        let mut subjects = SequenceSet::new();
        subjects.push(&query);
        let mut params = Params::new(&query, &sm);
        params.flags = Flags::FULL_MATRIX;
        params.v = HspValues::TRANSCRIPT | HspValues::COORDS;
        let out = swipe_set(&subjects, &mut params);
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].swipe_target, 0);
        assert_eq!(out[0].query_range, Interval::new(0, query.len() as i32));
        assert_eq!(out[0].subject_range, Interval::new(0, query.len() as i32));
    }

    #[test]
    fn test_recompute_reversed_self_alignment() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query: Vec<Letter> = vec![0, 1, 2, 3, 4, 5, 6];
        let mut subjects = SequenceSet::new();
        subjects.push(&query);
        let mut params = Params::new(&query, &sm);
        params.v = HspValues::COORDS;
        let out = swipe_set(&subjects, &mut params);
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].swipe_target, 0);
        assert_eq!(out[0].query_range, Interval::new(0, query.len() as i32));
        assert_eq!(out[0].subject_range, Interval::new(0, query.len() as i32));
        assert!(out[0].approx_id >= 99.0);
    }

    #[test]
    fn test_adjusted_target_matrix_scores_without_cbs_or_final_rescale() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query: Vec<Letter> = vec![0, 1, 2];
        let mut scores = vec![-5i8; 32 * AMINO_ACID_COUNT];
        for i in 0..AMINO_ACID_COUNT {
            scores[i * 32 + i] = 3;
        }
        let matrix = Arc::new(TargetMatrix::new(scores, -5, 3));
        let target = DpTarget::new(
            query.clone(),
            query.len() as i32,
            -1,
            2,
            0,
            query.len() as i32,
            CarryOver::default(),
            Anchor::default(),
        )
        .with_matrix(matrix, 2);
        assert!(target.adjusted_matrix());
        assert_eq!(target.matrix_scale(), 2);

        let cbs = [10i8; 3];
        let mut params = Params::new(&query, &sm);
        params.composition_bias = Some(&cbs);
        params.cbs_matrix_scale = 2;
        params.v = HspValues::TRANSCRIPT | HspValues::COORDS;
        let mut overflow = TargetVec::default();
        let out = dispatch_swipe(&[target], &mut overflow, &params);
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].score, 9);
        assert!(out[0].matrix.is_some());
        assert_eq!(out[0].identities, 3);
        assert_eq!(out[0].gaps, 0);
    }

    #[test]
    fn test_swipe_uses_true_target_len_for_statistics() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query: Vec<Letter> = vec![0, 1, 2];
        let true_target_len = 100;
        let target = DpTarget::new(
            query.clone(),
            true_target_len,
            -1,
            2,
            0,
            query.len() as i32,
            CarryOver::default(),
            Anchor::default(),
        );
        let mut params = Params::new(&query, &sm);
        params.v = HspValues::TRANSCRIPT | HspValues::COORDS;
        let mut overflow = TargetVec::default();
        let out = dispatch_swipe(&[target], &mut overflow, &params);
        assert_eq!(out.len(), 1);
        assert_eq!(
            out[0].evalue,
            sm.evalue(out[0].score, query.len() as u32, true_target_len as u32)
        );
        assert_eq!(
            out[0].corrected_bit_score,
            sm.bitscore_corrected(out[0].score, query.len() as u32, true_target_len as u32)
        );
    }

    #[test]
    fn test_traceback_transcript_stores_substitution_subject_letter() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query: Vec<Letter> = vec![0, 1, 2];
        let subject: Vec<Letter> = vec![0, 3, 2];
        let mut scores = vec![-20i8; 32 * AMINO_ACID_COUNT];
        for i in 0..AMINO_ACID_COUNT {
            scores[i * 32 + i] = 20;
        }
        scores[3 * 32 + 1] = 7;
        let matrix = Arc::new(TargetMatrix::new(scores, -20, 20));
        let target = DpTarget::new(
            subject.clone(),
            subject.len() as i32,
            -1,
            2,
            0,
            query.len() as i32,
            CarryOver::default(),
            Anchor::default(),
        )
        .with_matrix(matrix, 1);
        let mut params = Params::new(&query, &sm);
        params.v = HspValues::TRANSCRIPT | HspValues::COORDS;
        let mut overflow = TargetVec::default();
        let out = dispatch_swipe(&[target], &mut overflow, &params);
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].positives, 3);

        let ops: Vec<_> = out[0].transcript.iter().collect();
        assert_eq!(ops.len(), 3);
        assert_eq!(ops[0].op, EditOperation::Match);
        assert_eq!(ops[0].count, 1);
        assert_eq!(ops[1].op, EditOperation::Substitution);
        assert_eq!(ops[1].letter, 3);
        assert_eq!(ops[2].op, EditOperation::Match);
        assert_eq!(ops[2].count, 1);
    }

    #[test]
    fn test_traceback_positives_score_masked_subject_letter() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query: Vec<Letter> = vec![0, 1, 2];
        let subject: Vec<Letter> = vec![0, 3 | crate::basic::value::SEED_MASK, 2];
        let mut scores = vec![-20i8; 32 * AMINO_ACID_COUNT];
        for i in 0..AMINO_ACID_COUNT {
            scores[i * 32 + i] = 20;
        }
        scores[3 * 32 + 1] = 7;
        let matrix = Arc::new(TargetMatrix::new(scores, -20, 20));
        let target = DpTarget::new(
            subject,
            query.len() as i32,
            -1,
            2,
            0,
            query.len() as i32,
            CarryOver::default(),
            Anchor::default(),
        )
        .with_matrix(matrix, 1);
        let mut params = Params::new(&query, &sm);
        params.v = HspValues::TRANSCRIPT | HspValues::COORDS;
        let mut overflow = TargetVec::default();
        let out = dispatch_swipe(&[target], &mut overflow, &params);
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].identities, 2);
        assert_eq!(out[0].positives, 3);
    }

    #[test]
    fn test_traceback_transcript_stores_deletion_subject_letter() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query: Vec<Letter> = vec![0, 1];
        let subject: Vec<Letter> = vec![0, 2, 1];
        let mut scores = vec![-20i8; 32 * AMINO_ACID_COUNT];
        for i in 0..AMINO_ACID_COUNT {
            scores[i * 32 + i] = 20;
        }
        let matrix = Arc::new(TargetMatrix::new(scores, -20, 20));
        let target = DpTarget::new(
            subject.clone(),
            subject.len() as i32,
            -2,
            2,
            0,
            query.len() as i32,
            CarryOver::default(),
            Anchor::default(),
        )
        .with_matrix(matrix, 1);
        let mut params = Params::new(&query, &sm);
        params.v = HspValues::TRANSCRIPT | HspValues::COORDS;
        let mut overflow = TargetVec::default();
        let out = dispatch_swipe(&[target], &mut overflow, &params);
        assert_eq!(out.len(), 1);

        let ops: Vec<_> = out[0].transcript.iter().collect();
        assert_eq!(ops.len(), 3);
        assert_eq!(ops[0].op, EditOperation::Match);
        assert_eq!(ops[1].op, EditOperation::Deletion);
        assert_eq!(ops[1].letter, 2);
        assert_eq!(ops[2].op, EditOperation::Match);
    }

    #[test]
    fn test_swipe_exact_identity_approx_id_is_percent_identity() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query: Vec<Letter> = vec![0, 1, 2];
        let mut scores = vec![-5i8; 32 * AMINO_ACID_COUNT];
        for i in 0..AMINO_ACID_COUNT {
            scores[i * 32 + i] = 1;
        }
        let matrix = Arc::new(TargetMatrix::new(scores, -5, 1));
        let target = DpTarget::new(
            query.clone(),
            query.len() as i32,
            -5,
            1,
            0,
            query.len() as i32,
            CarryOver::default(),
            Anchor::default(),
        )
        .with_matrix(matrix, 1);
        let mut params = Params::new(&query, &sm);
        params.v = HspValues::TRANSCRIPT | HspValues::COORDS;
        let mut overflow = TargetVec::default();
        let out = dispatch_swipe(&[target], &mut overflow, &params);
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].score, 3);
        assert_eq!(out[0].approx_id, 100.0);
        assert!(stats::approx_id(out[0].score, 3, 3) < 100.0);
    }

    #[test]
    fn test_swipe_query_source_range_uses_translated_frame() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query: Vec<Letter> = vec![0, 1, 2];
        let target = DpTarget::new(
            query.clone(),
            query.len() as i32,
            -1,
            2,
            0,
            query.len() as i32,
            CarryOver::default(),
            Anchor::default(),
        );
        let mut params = Params::new(&query, &sm);
        params.frame = 1;
        params.query_source_len = 12;
        params.query_translated = true;
        params.v = HspValues::TRANSCRIPT | HspValues::COORDS;
        let mut overflow = TargetVec::default();
        let out = dispatch_swipe(&[target], &mut overflow, &params);
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].query_range, Interval::new(0, 3));
        assert_eq!(out[0].query_source_range, Interval::new(1, 10));
        assert_eq!(out[0].subject_source_range, out[0].subject_range);
    }

    #[test]
    fn test_swipe_query_source_range_stays_in_protein_coordinates() {
        let sm = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
        let query: Vec<Letter> = vec![0, 1, 2];
        let target = DpTarget::new(
            query.clone(),
            query.len() as i32,
            -1,
            2,
            0,
            query.len() as i32,
            CarryOver::default(),
            Anchor::default(),
        );
        let mut params = Params::new(&query, &sm);
        params.frame = 0;
        params.query_source_len = query.len() as i32;
        params.v = HspValues::TRANSCRIPT | HspValues::COORDS;
        let mut overflow = TargetVec::default();
        let out = dispatch_swipe(&[target], &mut overflow, &params);
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].query_range, Interval::new(0, 3));
        assert_eq!(out[0].query_source_range, out[0].query_range);
    }

    #[test]
    fn test_reversed_composition_bias_preserves_tail_padding() {
        let mut bias = vec![1, 2, 3];
        bias.extend(std::iter::repeat_n(0, 32));
        let reversed = reversed_composition_bias(&bias, 3);
        assert_eq!(&reversed[..3], &[3, 2, 1]);
        assert_eq!(reversed.len(), 35);
        assert!(reversed[3..].iter().all(|&x| x == 0));
    }

    #[test]
    fn source_null_pool_stays_direct_inside_unrelated_rayon() {
        let ambient = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        ambient.install(|| {
            let matrix = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
            let query: Vec<Letter> = (0..8).collect();
            let target = DpTarget::full(query.clone(), query.len() as i32, 0, CarryOver::default());
            let mut params = Params::new(&query, &matrix);
            params.flags = Flags::FULL_MATRIX;
            params.swipe_task_size = 1;
            let statistics = Arc::new(Mutex::new(Statistics::new()));
            params.statistics = Some(Arc::clone(&statistics));
            let mut overflow = TargetVec::default();
            let out = swipe_threads_with_config(&[target], &mut overflow, 0, 3, &params).unwrap();
            assert_eq!(out.len(), 1);
            assert_eq!(
                statistics.lock().unwrap().get(StatValue::SwipeTasksTotal),
                0
            );
            assert_eq!(
                statistics.lock().unwrap().get(StatValue::SwipeTasksAsync),
                0
            );
        });
    }

    #[test]
    fn explicit_rayon_pool_retains_results_and_source_async_task_counts() {
        for workers in [1, 3] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()
                .unwrap();
            pool.install(|| {
                let matrix = ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap();
                let query: Arc<[Letter]> = (0..8).collect::<Vec<Letter>>().into();
                let targets: Vec<_> = (0..64)
                    .map(|id| {
                        DpTarget::full(
                            Arc::clone(&query),
                            query.len() as i32,
                            id,
                            CarryOver::default(),
                        )
                    })
                    .collect();
                let statistics = Arc::new(Mutex::new(Statistics::new()));
                let mut params = Params::new(&query, &matrix);
                params.flags = Flags::FULL_MATRIX;
                params.swipe_task_size = 1;
                params.rayon_task_pool = true;
                params.statistics = Some(Arc::clone(&statistics));
                let mut overflow = TargetVec::default();
                let out =
                    swipe_threads_with_config(&targets, &mut overflow, 0, 3, &params).unwrap();
                assert_eq!(out.len(), 64);
                assert!(overflow.empty());
                let mut direct_params = params.clone();
                direct_params.statistics = None;
                let mut direct_overflow = TargetVec::default();
                let direct = dispatch_swipe(&targets, &mut direct_overflow, &direct_params);
                let signature = |out: &[Hsp]| {
                    out.iter()
                        .map(|hsp| {
                            (
                                hsp.swipe_target,
                                hsp.score,
                                hsp.query_range.begin,
                                hsp.query_range.end,
                                hsp.subject_range.begin,
                                hsp.subject_range.end,
                            )
                        })
                        .collect::<Vec<_>>()
                };
                let mut actual = signature(&out);
                let mut expected = signature(&direct);
                if workers == 1 {
                    assert_eq!(
                        actual, expected,
                        "one worker preserves sequential range completion order"
                    );
                }
                // Multiple workers may finish ranges in any order. Compare the
                // exact alignment bag, without requiring a particular schedule.
                actual.sort_unstable();
                expected.sort_unstable();
                assert_eq!(actual, expected);
                assert!(direct_overflow.empty());
                let statistics = statistics.lock().unwrap();
                assert!(statistics.get(StatValue::SwipeTasksAsync) > 0);
                assert_eq!(
                    statistics.get(StatValue::SwipeTasksAsync),
                    statistics.get(StatValue::SwipeTasksTotal)
                );
            });
        }
    }

    #[test]
    fn source_nested_taskset_reuses_parent_pool_and_reverse_owners() {
        use crate::util::parallel::{TaskSet, ThreadPool};
        for workers in [1, 3] {
            let matrix = Arc::new(ScoreMatrix::new("blosum62", 11, 1, 0, 1, 0).unwrap());
            let query: Arc<[Letter]> = (0..8).collect::<Vec<Letter>>().into();
            let statistics = Arc::new(Mutex::new(Statistics::new()));
            let result = Arc::new(Mutex::new(Vec::new()));
            let pool = ThreadPool::default();
            let tasks = TaskSet::new(&pool, 1);
            let child_pool =
                SwipeTaskPool::new(pool.clone(), Arc::clone(&query), Arc::clone(&matrix));
            let result_for_task = Arc::clone(&result);
            let stats_for_task = Arc::clone(&statistics);
            tasks.enqueue(move || {
                let bias: Arc<[i8]> = vec![0; query.len() + 32].into();
                let child_pool = child_pool.with_composition_bias(Arc::clone(&bias));
                let mut params = Params::new(&query, &matrix);
                params.composition_bias = Some(&bias);
                params.flags = Flags::FULL_MATRIX;
                params.v = HspValues::COORDS;
                params.swipe_task_size = 1;
                params.statistics = Some(stats_for_task);
                params.task_pool = Some(child_pool);
                let mut input = targets();
                for id in 0..64 {
                    input[3].push_back(DpTarget::full(
                        Arc::clone(&query),
                        query.len() as i32,
                        id,
                        CarryOver::default(),
                    ));
                }
                let mut out = swipe(&input, &mut params);
                out.sort_by_key(|hsp| hsp.swipe_target);
                *result_for_task.lock().unwrap() = out;
            });
            pool.run(workers, false, Some(&tasks));
            pool.join();
            let result = result.lock().unwrap();
            assert_eq!(result.len(), 64);
            for (id, hsp) in result.iter().enumerate() {
                assert_eq!(hsp.swipe_target as usize, id);
                assert_eq!(hsp.query_range, Interval::new(0, 8));
                assert_eq!(hsp.subject_range, Interval::new(0, 8));
            }
            let stats = statistics.lock().unwrap();
            assert!(stats.get(StatValue::SwipeTasksAsync) > 0);
            assert_eq!(
                stats.get(StatValue::SwipeTasksAsync),
                stats.get(StatValue::SwipeTasksTotal)
            );
        }
    }
}
