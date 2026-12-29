//! Trace-free SWIPE score/end-coordinate kernels.
//!
//! This is the no-trace `SwipeConfig<false, VectorRowCounter<...>>` path from
//! upstream `banded_swipe.h`: byte/word lanes retain one in-place score row,
//! one in-place horizontal-gap row, and SIMD row counters.  No traceback or
//! per-cell statistics storage is allocated.

use super::simd_trace::TraceTarget;
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
use crate::basic::value::{AMINO_ACID_COUNT, SUPER_HARD_MASK};

#[path = "simd_endpoint_pair.rs"]
mod pair;
use crate::basic::value::{Letter, LETTER_MASK};
use crate::stats::score_matrix::ScoreMatrix;

#[cfg(target_arch = "x86")]
use std::arch::x86 as arch;
#[cfg(target_arch = "x86_64")]
use std::arch::x86_64 as arch;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Endpoint {
    pub score: i32,
    pub query_end: i32,
    pub subject_end: i32,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EndpointBatch {
    pub endpoints: [Endpoint; 32],
    pub overflow_mask: u32,
    pub len: usize,
}

impl EndpointBatch {
    fn empty(len: usize) -> Self {
        Self {
            endpoints: [Endpoint::default(); 32],
            overflow_mask: 0,
            len,
        }
    }

    /// Every lane saturated: the tier cannot represent this request.
    fn all_overflow(len: usize) -> Self {
        let mut batch = Self::empty(len);
        batch.overflow_mask = if len >= 32 { u32::MAX } else { (1u32 << len) - 1 };
        batch
    }
}

#[derive(Default)]
pub struct EndpointScratch {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    score8: Vec<arch::__m256i>,
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    hgap8: Vec<arch::__m256i>,
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    score16: Vec<arch::__m256i>,
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    hgap16: Vec<arch::__m256i>,
    #[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
    pair_score8: Vec<pair::V8>,
    #[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
    pair_hgap8: Vec<pair::V8>,
    #[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
    pair_score16: Vec<pair::V16>,
    #[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
    pair_hgap16: Vec<pair::V16>,
    #[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
    half_score8: Vec<pair::H8>,
    #[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
    half_hgap8: Vec<pair::H8>,
    #[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
    half_score16: Vec<pair::H16>,
    #[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
    half_hgap16: Vec<pair::H16>,
    portable_score8: Vec<pair::P8>,
    portable_hgap8: Vec<pair::P8>,
    portable_score16: Vec<pair::P16>,
    portable_hgap16: Vec<pair::P16>,
    i32_score: Vec<i32>,
    i32_hgap: Vec<i32>,
    i32_query: Vec<u8>,
    i32_bias: Vec<i32>,
    i32_zero: Vec<i32>,
}

/// Whether the banded endpoint dispatchers below run the 128-bit pair
/// kernels (NEON, or SSE4.1 on an x86 host without AVX2). Score-only banded
/// SWIPE uses them on those hosts in place of the per-lane-gather portable
/// score kernels: both compute the same per-lane strict-band maxima, and the
/// pair kernels use upstream's shared-row geometry with one profile load per
/// cell.
pub fn banded_pair_native() -> bool {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        !std::arch::is_x86_feature_detected!("avx2") && pair::available()
    }
    #[cfg(target_arch = "aarch64")]
    {
        pair::available()
    }
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
    {
        false
    }
}

/// Score-only banded batch on the 128-bit pair kernels where
/// [`banded_pair_native`] holds: the scores and overflow lanes of
/// [`endpoint_batch_avx2_i8`] / [`endpoint_batch_avx2_i16`] (`wide`), without
/// row tracking, so any band width is accepted (upstream `DummyRowCounter`
/// score-only configuration). Endpoint coordinates are not meaningful.
pub fn banded_score_batch_pair(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    wide: bool,
    scratch: &mut EndpointScratch,
) -> Option<EndpointBatch> {
    if targets.is_empty()
        || targets.len() > if wide { 16 } else { 32 }
        || (!cbs.is_empty() && cbs.len() < query.len())
        || targets.iter().any(|target| target.d_end <= target.d_begin)
        || !banded_pair_native()
    {
        return None;
    }
    #[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
    {
        // SAFETY: `banded_pair_native` implies `pair::available()`.
        Some(unsafe { pair::banded_score(query, targets, matrix, cbs, semi_global, wide, scratch) })
    }
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
    {
        let _ = (matrix, semi_global, scratch);
        None
    }
}

pub fn endpoint_batch_avx2_i8(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    scratch: &mut EndpointScratch,
) -> Option<EndpointBatch> {
    if targets.is_empty()
        || targets.len() > 32
        || (!cbs.is_empty() && cbs.len() < query.len())
        || targets.iter().any(|target| target.d_end <= target.d_begin)
    {
        return None;
    }
    let max_band = if semi_global {
        i8::MAX as i32
    } else {
        u8::MAX as i32
    };
    let band = targets
        .iter()
        .map(|target| target.d_end - target.d_begin)
        .max()
        .unwrap_or(0);
    if band > max_band {
        // Upstream throws "Band size exceeds row counter maximum."
        // (`banded_swipe.h:208`): `bin()` picks this tier for bands below
        // the unsigned limit, but a semi-global lane (no score shift) only
        // counts up to the signed maximum. Promote the batch to the next
        // score width instead (SP-1; UPSTREAM_BUGS.md).
        return Some(EndpointBatch::all_overflow(targets.len()));
    }
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if !std::arch::is_x86_feature_detected!("avx2") {
            if !pair::available() {
                return Some(pair::banded_portable_i8(query, targets, matrix, cbs, semi_global, scratch));
            }
            // SAFETY: SSE4.1 was detected (AVX2 hosts keep the 256-bit
            // kernels below).
            return Some(unsafe { pair::banded_i8(query, targets, matrix, cbs, semi_global, scratch) });
        }
        let has_cbs = !cbs.is_empty();
        let standard = targets.iter().all(|target| target.matrix.is_none());
        // SAFETY: AVX2 is runtime-detected; kernels size all retained rows and
        // fixed lane arrays before unchecked access.
        Some(unsafe {
            match (semi_global, has_cbs, standard) {
                (true, true, true) => {
                    endpoint_i8_impl::<true, true, true>(query, targets, matrix, cbs, scratch)
                }
                (true, true, false) => {
                    endpoint_i8_impl::<true, true, false>(query, targets, matrix, cbs, scratch)
                }
                (true, false, true) => {
                    endpoint_i8_impl::<true, false, true>(query, targets, matrix, cbs, scratch)
                }
                (true, false, false) => {
                    endpoint_i8_impl::<true, false, false>(query, targets, matrix, cbs, scratch)
                }
                (false, true, true) => {
                    endpoint_i8_impl::<false, true, true>(query, targets, matrix, cbs, scratch)
                }
                (false, true, false) => {
                    endpoint_i8_impl::<false, true, false>(query, targets, matrix, cbs, scratch)
                }
                (false, false, true) => {
                    endpoint_i8_impl::<false, false, true>(query, targets, matrix, cbs, scratch)
                }
                (false, false, false) => {
                    endpoint_i8_impl::<false, false, false>(query, targets, matrix, cbs, scratch)
                }
            }
        })
    }
    #[cfg(target_arch = "aarch64")]
    {
        if !pair::available() {
            return Some(pair::banded_portable_i8(query, targets, matrix, cbs, semi_global, scratch));
        }
        // SAFETY: NEON was detected.
        Some(unsafe { pair::banded_i8(query, targets, matrix, cbs, semi_global, scratch) })
    }
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
    {
        // No 128-bit kernels: the same recurrence on portable lanes (the
        // scalar fallback in swipe.rs is a local-only model).
        Some(pair::banded_portable_i8(query, targets, matrix, cbs, semi_global, scratch))
    }
}

pub fn endpoint_batch_avx2_i16(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    scratch: &mut EndpointScratch,
) -> Option<EndpointBatch> {
    if targets.is_empty()
        || targets.len() > 16
        || (!cbs.is_empty() && cbs.len() < query.len())
        || targets.iter().any(|target| target.d_end <= target.d_begin)
    {
        return None;
    }
    let max_band = if semi_global {
        i16::MAX as i32
    } else {
        u16::MAX as i32
    };
    let band = targets
        .iter()
        .map(|target| target.d_end - target.d_begin)
        .max()
        .unwrap_or(0);
    if band > max_band {
        // Upstream throws "Band size exceeds row counter maximum."
        // (`banded_swipe.h:208`): `bin()` picks this tier for bands below
        // the unsigned limit, but a semi-global lane (no score shift) only
        // counts up to the signed maximum. Promote the batch to the next
        // score width instead (SP-1; UPSTREAM_BUGS.md).
        return Some(EndpointBatch::all_overflow(targets.len()));
    }
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if !std::arch::is_x86_feature_detected!("avx2") {
            if !pair::available() {
                return Some(pair::banded_portable_i16(query, targets, matrix, cbs, semi_global, scratch));
            }
            // SAFETY: SSE4.1 was detected (AVX2 hosts keep the 256-bit
            // kernels below).
            return Some(unsafe { pair::banded_i16(query, targets, matrix, cbs, semi_global, scratch) });
        }
        let has_cbs = !cbs.is_empty();
        let standard = targets.iter().all(|target| target.matrix.is_none());
        // SAFETY: see the byte dispatcher above.
        Some(unsafe {
            match (semi_global, has_cbs, standard) {
                (true, true, true) => {
                    endpoint_i16_impl::<true, true, true>(query, targets, matrix, cbs, scratch)
                }
                (true, true, false) => {
                    endpoint_i16_impl::<true, true, false>(query, targets, matrix, cbs, scratch)
                }
                (true, false, true) => {
                    endpoint_i16_impl::<true, false, true>(query, targets, matrix, cbs, scratch)
                }
                (true, false, false) => {
                    endpoint_i16_impl::<true, false, false>(query, targets, matrix, cbs, scratch)
                }
                (false, true, true) => {
                    endpoint_i16_impl::<false, true, true>(query, targets, matrix, cbs, scratch)
                }
                (false, true, false) => {
                    endpoint_i16_impl::<false, true, false>(query, targets, matrix, cbs, scratch)
                }
                (false, false, true) => {
                    endpoint_i16_impl::<false, false, true>(query, targets, matrix, cbs, scratch)
                }
                (false, false, false) => {
                    endpoint_i16_impl::<false, false, false>(query, targets, matrix, cbs, scratch)
                }
            }
        })
    }
    #[cfg(target_arch = "aarch64")]
    {
        if !pair::available() {
            return Some(pair::banded_portable_i16(query, targets, matrix, cbs, semi_global, scratch));
        }
        // SAFETY: NEON was detected.
        Some(unsafe { pair::banded_i16(query, targets, matrix, cbs, semi_global, scratch) })
    }
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
    {
        // No 128-bit kernels: the same recurrence on portable lanes (the
        // scalar fallback in swipe.rs is a local-only model).
        Some(pair::banded_portable_i16(query, targets, matrix, cbs, semi_global, scratch))
    }
}

/// Upstream `full_swipe.h` no-trace byte tier. Unlike the banded kernel this
/// walks exactly `query.len()` rows and starts every subject lane at column 0.
pub fn endpoint_full_batch_avx2_i8(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    matrix_scale: i32,
    scratch: &mut EndpointScratch,
) -> Option<EndpointBatch> {
    endpoint_full_batch_avx2_i8_with_row_counter(
        query,
        targets,
        matrix,
        cbs,
        semi_global,
        matrix_scale,
        true,
        scratch,
    )
}

/// `full_swipe.h` also uses DummyRowCounter for NONE requests: no query
/// length limit, but the best subject column is still retained.
pub(super) fn endpoint_full_batch_avx2_i8_with_row_counter(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    matrix_scale: i32,
    track_query: bool,
    scratch: &mut EndpointScratch,
) -> Option<EndpointBatch> {
    if targets.is_empty() || targets.len() > 32 || (!cbs.is_empty() && cbs.len() < query.len()) {
        return None;
    }
    let max_rows = if semi_global {
        i8::MAX as usize
    } else {
        u8::MAX as usize
    };
    assert!(
        !track_query || query.len() <= max_rows,
        "Query length exceeds row counter maximum."
    );
    assert!(matrix_scale == 1, "Matrix scale != 1.0 not supported.");
    if !super::full_matrix_gaps_fit(matrix, 0) {
        return Some(EndpointBatch::all_overflow(targets.len()));
    }
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if !std::arch::is_x86_feature_detected!("avx2") {
            if !pair::available() {
                return None;
            }
            // SAFETY: SSE4.1 was detected (AVX2 hosts keep the 256-bit
            // kernels below).
            return Some(unsafe { pair::full_i8(query, targets, matrix, cbs, semi_global, track_query, scratch) });
        }
        let standard = targets.iter().all(|target| target.matrix.is_none());
        // SAFETY: AVX2 was detected and fixed arrays cover all lanes.
        Some(unsafe {
            match (semi_global, !cbs.is_empty(), standard) {
                (true, true, true) => full_i8_impl::<true, true, true>(
                    query,
                    targets,
                    matrix,
                    cbs,
                    track_query,
                    scratch,
                ),
                (true, true, false) => full_i8_impl::<true, true, false>(
                    query,
                    targets,
                    matrix,
                    cbs,
                    track_query,
                    scratch,
                ),
                (true, false, true) => full_i8_impl::<true, false, true>(
                    query,
                    targets,
                    matrix,
                    cbs,
                    track_query,
                    scratch,
                ),
                (true, false, false) => full_i8_impl::<true, false, false>(
                    query,
                    targets,
                    matrix,
                    cbs,
                    track_query,
                    scratch,
                ),
                (false, true, true) => full_i8_impl::<false, true, true>(
                    query,
                    targets,
                    matrix,
                    cbs,
                    track_query,
                    scratch,
                ),
                (false, true, false) => full_i8_impl::<false, true, false>(
                    query,
                    targets,
                    matrix,
                    cbs,
                    track_query,
                    scratch,
                ),
                (false, false, true) => full_i8_impl::<false, false, true>(
                    query,
                    targets,
                    matrix,
                    cbs,
                    track_query,
                    scratch,
                ),
                (false, false, false) => full_i8_impl::<false, false, false>(
                    query,
                    targets,
                    matrix,
                    cbs,
                    track_query,
                    scratch,
                ),
            }
        })
    }
    #[cfg(target_arch = "aarch64")]
    {
        if !pair::available() {
            return None;
        }
        // SAFETY: NEON was detected.
        Some(unsafe { pair::full_i8(query, targets, matrix, cbs, semi_global, track_query, scratch) })
    }
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
    {
        let _ = (
            query,
            targets,
            matrix,
            cbs,
            semi_global,
            matrix_scale,
            track_query,
            scratch,
        );
        None
    }
}

pub fn endpoint_full_batch_avx2_i16(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    matrix_scale: i32,
    scratch: &mut EndpointScratch,
) -> Option<EndpointBatch> {
    endpoint_full_batch_avx2_i16_with_row_counter(
        query,
        targets,
        matrix,
        cbs,
        semi_global,
        matrix_scale,
        true,
        scratch,
    )
}

/// `full_swipe.h` also uses DummyRowCounter for NONE requests: no query
/// length limit, but the best subject column is still retained.
pub(super) fn endpoint_full_batch_avx2_i16_with_row_counter(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    matrix_scale: i32,
    track_query: bool,
    scratch: &mut EndpointScratch,
) -> Option<EndpointBatch> {
    if targets.is_empty() || targets.len() > 16 || (!cbs.is_empty() && cbs.len() < query.len()) {
        return None;
    }
    let max_rows = if semi_global {
        i16::MAX as usize
    } else {
        u16::MAX as usize
    };
    assert!(
        !track_query || query.len() <= max_rows,
        "Query length exceeds row counter maximum."
    );
    assert!(matrix_scale == 1, "Matrix scale != 1.0 not supported.");
    if !super::full_matrix_gaps_fit(matrix, 1) {
        return Some(EndpointBatch::all_overflow(targets.len()));
    }
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if !std::arch::is_x86_feature_detected!("avx2") {
            if !pair::available() {
                return None;
            }
            // SAFETY: SSE4.1 was detected (AVX2 hosts keep the 256-bit
            // kernels below).
            return Some(unsafe { pair::full_i16(query, targets, matrix, cbs, semi_global, track_query, scratch) });
        }
        let standard = targets.iter().all(|target| target.matrix.is_none());
        // SAFETY: AVX2 was detected and fixed arrays cover all lanes.
        Some(unsafe {
            match (semi_global, !cbs.is_empty(), standard) {
                (true, true, true) => full_i16_impl::<true, true, true>(
                    query,
                    targets,
                    matrix,
                    cbs,
                    track_query,
                    scratch,
                ),
                (true, true, false) => full_i16_impl::<true, true, false>(
                    query,
                    targets,
                    matrix,
                    cbs,
                    track_query,
                    scratch,
                ),
                (true, false, true) => full_i16_impl::<true, false, true>(
                    query,
                    targets,
                    matrix,
                    cbs,
                    track_query,
                    scratch,
                ),
                (true, false, false) => full_i16_impl::<true, false, false>(
                    query,
                    targets,
                    matrix,
                    cbs,
                    track_query,
                    scratch,
                ),
                (false, true, true) => full_i16_impl::<false, true, true>(
                    query,
                    targets,
                    matrix,
                    cbs,
                    track_query,
                    scratch,
                ),
                (false, true, false) => full_i16_impl::<false, true, false>(
                    query,
                    targets,
                    matrix,
                    cbs,
                    track_query,
                    scratch,
                ),
                (false, false, true) => full_i16_impl::<false, false, true>(
                    query,
                    targets,
                    matrix,
                    cbs,
                    track_query,
                    scratch,
                ),
                (false, false, false) => full_i16_impl::<false, false, false>(
                    query,
                    targets,
                    matrix,
                    cbs,
                    track_query,
                    scratch,
                ),
            }
        })
    }
    #[cfg(target_arch = "aarch64")]
    {
        if !pair::available() {
            return None;
        }
        // SAFETY: NEON was detected.
        Some(unsafe { pair::full_i16(query, targets, matrix, cbs, semi_global, track_query, scratch) })
    }
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
    {
        let _ = (
            query,
            targets,
            matrix,
            cbs,
            semi_global,
            matrix_scale,
            track_query,
            scratch,
        );
        None
    }
}

/// Full-matrix (`full_swipe.h`) score/endpoint pass over any number of
/// targets with upstream's lane refill. Fills `out` in target order with
/// each target's endpoint and whether its byte/word lane saturated (such
/// targets must be promoted to the next score bin). Returns `false` when no
/// refilling kernel exists for this architecture or argument shape; callers
/// then use the batched kernels above.
pub(super) fn endpoint_full_many(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    matrix_scale: i32,
    track_query: bool,
    score_bin: usize,
    scratch: &mut EndpointScratch,
    out: &mut Vec<(Endpoint, bool)>,
) -> bool {
    if score_bin > 1 || (!cbs.is_empty() && cbs.len() < query.len()) {
        return false;
    }
    #[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
    {
        // AVX2 hosts use the batched 256-bit kernels (callers replay the
        // refill order); others the 128-bit refilling kernel.
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        if std::arch::is_x86_feature_detected!("avx2") {
            return false;
        }
        if !pair::available() {
            return false;
        }
        let max_rows = match (score_bin, semi_global) {
            (0, true) => i8::MAX as usize,
            (0, false) => u8::MAX as usize,
            (_, true) => i16::MAX as usize,
            (_, false) => u16::MAX as usize,
        };
        assert!(
            !track_query || query.len() <= max_rows,
            "Query length exceeds row counter maximum."
        );
        assert!(matrix_scale == 1, "Matrix scale != 1.0 not supported.");
        if !super::full_matrix_gaps_fit(matrix, score_bin) {
            out.clear();
            out.resize(targets.len(), (Endpoint::default(), true));
            return true;
        }
        // SAFETY: `pair::available()` was checked above.
        unsafe {
            pair::full_many(
                query,
                targets,
                matrix,
                cbs,
                semi_global,
                track_query,
                score_bin == 1,
                scratch,
                out,
            )
        };
        true
    }
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
    {
        let _ = (
            query,
            targets,
            matrix,
            semi_global,
            matrix_scale,
            track_query,
            scratch,
            out,
        );
        false
    }
}

/// Score-only [`endpoint_full_many`] (no row tracking) over the targets
/// `0..len` (`target(index)`; `standard`: none has its own matrix) as one of
/// several streams sharing the target counter `next`
/// (`pair::full_many_stream`); each claimed target's result goes to `emit`.
/// Returns `false`, having claimed no target, wherever
/// [`endpoint_full_many`] would not run its refilling kernel or would
/// promote every target (penalties that do not fit the tier); the caller
/// then dispatches as before.
pub(super) fn endpoint_full_many_stream<'t>(
    query: &[Letter],
    len: usize,
    target: &dyn Fn(usize) -> (&'t [Letter], Option<&'t crate::stats::cbs::TargetMatrix>),
    standard: bool,
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    matrix_scale: i32,
    score_bin: usize,
    next: &std::sync::atomic::AtomicUsize,
    scratch: &mut EndpointScratch,
    emit: &mut dyn FnMut(usize, (Endpoint, bool)),
) -> bool {
    if score_bin > 1
        || (!cbs.is_empty() && cbs.len() < query.len())
        || matrix_scale != 1
        || !super::full_matrix_gaps_fit(matrix, score_bin)
    {
        return false;
    }
    #[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
    {
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        if std::arch::is_x86_feature_detected!("avx2") {
            return false;
        }
        if !pair::available() {
            return false;
        }
        // SAFETY: `pair::available()` was checked above.
        unsafe {
            pair::full_many_stream(
                query,
                len,
                target,
                standard,
                matrix,
                cbs,
                semi_global,
                score_bin == 1,
                next,
                scratch,
                emit,
            )
        };
        true
    }
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
    {
        let _ = (len, target, standard, semi_global, next, scratch, emit);
        false
    }
}

#[derive(Clone, Copy)]
struct Geometry<const LANES: usize> {
    band: usize,
    i0: i32,
    i1: i32,
    subject_start: [i32; LANES],
    band_offset: [usize; LANES],
    columns: usize,
}

fn geometry<const LANES: usize>(query_len: usize, targets: &[TraceTarget<'_>]) -> Geometry<LANES> {
    let band = targets
        .iter()
        .map(|target| (target.d_end - target.d_begin) as usize)
        .max()
        .unwrap_or(0);
    let i1 = targets
        .iter()
        .map(|target| (target.d_end - 1).max(0))
        .min()
        .unwrap_or(0);
    let i0 = i1 + 1 - band as i32;
    let mut subject_start = [0; LANES];
    let mut band_offset = [0; LANES];
    let mut columns = 0;
    for (lane, target) in targets.iter().enumerate() {
        let expanded_begin = target.d_end - band as i32;
        subject_start[lane] = i1 - (target.d_end - 1);
        band_offset[lane] = (target.d_begin - expanded_begin).max(0) as usize;
        let subject_end =
            ((query_len as i32 - 1 - expanded_begin).min(target.subject.len() as i32 - 1) + 1)
                .max(0);
        columns = columns.max((subject_end - subject_start[lane]).max(0) as usize);
    }
    Geometry {
        band,
        i0,
        i1,
        subject_start,
        band_offset,
        columns,
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn standard_profile_i8(
    low: &[i8; 1024],
    high: &[i8; 1024],
    subject: &[i8; 32],
) -> [arch::__m256i; 32] {
    let subject = arch::_mm256_loadu_si256(subject.as_ptr().cast());
    let high_mask = arch::_mm256_slli_epi16(
        arch::_mm256_and_si256(subject, arch::_mm256_set1_epi8(16)),
        3,
    );
    let low_index = arch::_mm256_or_si256(subject, high_mask);
    let high_index = arch::_mm256_or_si256(
        subject,
        arch::_mm256_xor_si256(high_mask, arch::_mm256_set1_epi8(i8::MIN)),
    );
    let mut profile = [arch::_mm256_setzero_si256(); 32];
    for (query_letter, slot) in profile[..AMINO_ACID_COUNT].iter_mut().enumerate() {
        let lo = arch::_mm256_loadu_si256(low.as_ptr().add(query_letter * 32).cast());
        let hi = arch::_mm256_loadu_si256(high.as_ptr().add(query_letter * 32).cast());
        *slot = arch::_mm256_or_si256(
            arch::_mm256_shuffle_epi8(lo, low_index),
            arch::_mm256_shuffle_epi8(hi, high_index),
        );
    }
    profile
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn standard_profile_i16(
    low: &[i8; 1024],
    high: &[i8; 1024],
    bias: i8,
    subject: &[i16; 16],
) -> [arch::__m256i; 32] {
    // `ScoreVector<int16_t>::ScoreVector(unsigned, Register)` keeps the
    // subject letters in 16-bit lanes, uses their low bytes as two pshufb
    // indices, then clears each result's high byte before removing the
    // unsigned score-matrix bias.  Keeping this as the same vector operation
    // avoids rebuilding every profile row with 16 scalar indexed loads.
    let subject = arch::_mm256_loadu_si256(subject.as_ptr().cast());
    let high_mask = arch::_mm256_slli_epi16(
        arch::_mm256_and_si256(subject, arch::_mm256_set1_epi8(16)),
        3,
    );
    let low_index = arch::_mm256_or_si256(subject, high_mask);
    let high_index = arch::_mm256_or_si256(
        subject,
        arch::_mm256_xor_si256(high_mask, arch::_mm256_set1_epi8(i8::MIN)),
    );
    let byte_mask = arch::_mm256_set1_epi16(255);
    let bias = arch::_mm256_set1_epi16(bias as i16);
    let mut profile = [arch::_mm256_setzero_si256(); 32];
    for (query_letter, slot) in profile[..AMINO_ACID_COUNT].iter_mut().enumerate() {
        let lo = arch::_mm256_loadu_si256(low.as_ptr().add(query_letter * 32).cast());
        let hi = arch::_mm256_loadu_si256(high.as_ptr().add(query_letter * 32).cast());
        let unsigned = arch::_mm256_and_si256(
            arch::_mm256_or_si256(
                arch::_mm256_shuffle_epi8(lo, low_index),
                arch::_mm256_shuffle_epi8(hi, high_index),
            ),
            byte_mask,
        );
        *slot = arch::_mm256_subs_epi16(unsigned, bias);
    }
    profile
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn full_i8_impl<const SEMI_GLOBAL: bool, const HAS_CBS: bool, const STANDARD_ONLY: bool>(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    track_query: bool,
    scratch: &mut EndpointScratch,
) -> EndpointBatch {
    const LANES: usize = 32;
    let delta = if SEMI_GLOBAL { 0 } else { i8::MIN };
    let zero = arch::_mm256_set1_epi8(delta);
    scratch.score8.resize(query.len() + 1, zero);
    scratch.hgap8.resize(query.len() + 1, zero);
    scratch.score8.fill(zero);
    scratch.hgap8.fill(zero);
    let go = arch::_mm256_set1_epi8((matrix.gap_open() + matrix.gap_extend()) as i8);
    let ge = arch::_mm256_set1_epi8(matrix.gap_extend() as i8);
    let mut best = [delta; LANES];
    let mut best_query_end = [0i32; LANES];
    let mut best_subject_end = [0i32; LANES];
    let mut overflow = 0u32;
    let columns = targets
        .iter()
        .map(|target| target.subject.len())
        .max()
        .unwrap_or(0);
    for column in 0..columns {
        let mut subject = [0i8; LANES];
        let mut live_add = [i8::MIN; LANES];
        let mut live = [false; LANES];
        for lane in 0..targets.len() {
            if let Some(&letter) = targets[lane].subject.get(column) {
                subject[lane] = (letter & LETTER_MASK) as i8;
                live_add[lane] = 0;
                live[lane] = true;
            }
        }
        let live_mask = arch::_mm256_loadu_si256(live_add.as_ptr().cast());
        let profile = if STANDARD_ONLY {
            standard_profile_i8(matrix.matrix8_low(), matrix.matrix8_high(), &subject)
        } else {
            let mut profile = [zero; 32];
            for (ql, slot) in profile[..AMINO_ACID_COUNT].iter_mut().enumerate() {
                let mut scores = [0i8; LANES];
                for lane in 0..targets.len() {
                    if !live[lane] {
                        continue;
                    }
                    let sl = subject[lane] as usize;
                    scores[lane] = if let Some(adjusted) = targets[lane].matrix {
                        adjusted.scores[sl * 32 + ql]
                    } else {
                        matrix.matrix8()[ql * 32 + sl]
                    };
                }
                *slot = arch::_mm256_loadu_si256(scores.as_ptr().cast());
            }
            profile
        };
        let mut diagonal = scratch.score8[0];
        scratch.score8[0] = zero;
        scratch.hgap8[0] = zero;
        let mut vertical = arch::_mm256_adds_epi8(zero, live_mask);
        let mut col_best = zero;
        let mut row_counter = arch::_mm256_set1_epi8(delta);
        let mut row_max = zero;
        for (qpos, &ql) in query.iter().enumerate() {
            let next_diagonal = scratch.score8[qpos + 1];
            let mut substitution = profile[(ql & LETTER_MASK) as usize];
            substitution = arch::_mm256_adds_epi8(substitution, live_mask);
            if HAS_CBS {
                substitution =
                    arch::_mm256_adds_epi8(substitution, arch::_mm256_set1_epi8(cbs[qpos]));
            }
            let diagonal_score = arch::_mm256_adds_epi8(diagonal, substitution);
            let horizontal = arch::_mm256_adds_epi8(scratch.hgap8[qpos + 1], live_mask);
            let mut score = arch::_mm256_max_epi8(diagonal_score, horizontal);
            score = arch::_mm256_max_epi8(score, vertical);
            col_best = arch::_mm256_max_epi8(col_best, score);
            row_max = arch::_mm256_blendv_epi8(
                row_max,
                row_counter,
                arch::_mm256_cmpeq_epi8(col_best, score),
            );
            row_counter = arch::_mm256_adds_epi8(row_counter, arch::_mm256_set1_epi8(1));
            let opened = arch::_mm256_subs_epi8(score, go);
            scratch.hgap8[qpos + 1] =
                arch::_mm256_max_epi8(arch::_mm256_subs_epi8(horizontal, ge), opened);
            vertical = arch::_mm256_max_epi8(arch::_mm256_subs_epi8(vertical, ge), opened);
            scratch.score8[qpos + 1] = score;
            diagonal = next_diagonal;
        }
        let mut scores = [delta; LANES];
        let mut rows = [delta; LANES];
        arch::_mm256_storeu_si256(scores.as_mut_ptr().cast(), col_best);
        arch::_mm256_storeu_si256(rows.as_mut_ptr().cast(), row_max);
        for lane in 0..targets.len() {
            if live[lane] && scores[lane] > best[lane] {
                best[lane] = scores[lane];
                best_query_end[lane] = scores_decode_i8(rows[lane], delta) + 1;
                best_subject_end[lane] = column as i32 + 1;
            }
        }
    }
    let mut out = EndpointBatch::empty(targets.len());
    for lane in 0..targets.len() {
        out.endpoints[lane] = Endpoint {
            score: scores_decode_i8(best[lane], delta),
            query_end: if track_query { best_query_end[lane] } else { 1 },
            subject_end: best_subject_end[lane],
        };
        if best[lane] == i8::MAX {
            overflow |= 1 << lane;
        }
    }
    out.overflow_mask = overflow;
    out
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn full_i16_impl<const SEMI_GLOBAL: bool, const HAS_CBS: bool, const STANDARD_ONLY: bool>(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    track_query: bool,
    scratch: &mut EndpointScratch,
) -> EndpointBatch {
    const LANES: usize = 16;
    let delta = if SEMI_GLOBAL { 0 } else { i16::MIN };
    let zero = arch::_mm256_set1_epi16(delta);
    scratch.score16.resize(query.len() + 1, zero);
    scratch.hgap16.resize(query.len() + 1, zero);
    scratch.score16.fill(zero);
    scratch.hgap16.fill(zero);
    let go = arch::_mm256_set1_epi16((matrix.gap_open() + matrix.gap_extend()) as i16);
    let ge = arch::_mm256_set1_epi16(matrix.gap_extend() as i16);
    let mut best = [delta; LANES];
    let mut best_query_end = [0i32; LANES];
    let mut best_subject_end = [0i32; LANES];
    let mut overflow = 0u32;
    let columns = targets
        .iter()
        .map(|target| target.subject.len())
        .max()
        .unwrap_or(0);
    for column in 0..columns {
        let mut subject = [0i16; LANES];
        let mut live_add = [i16::MIN; LANES];
        let mut live = [false; LANES];
        for lane in 0..targets.len() {
            if let Some(&letter) = targets[lane].subject.get(column) {
                subject[lane] = (letter & LETTER_MASK) as i16;
                live_add[lane] = 0;
                live[lane] = true;
            }
        }
        let live_mask = arch::_mm256_loadu_si256(live_add.as_ptr().cast());
        let profile = if STANDARD_ONLY {
            standard_profile_i16(
                matrix.matrix8u_low(),
                matrix.matrix8u_high(),
                matrix.bias(),
                &subject,
            )
        } else {
            let mut profile = [zero; 32];
            for (ql, slot) in profile[..AMINO_ACID_COUNT].iter_mut().enumerate() {
                let mut scores = [0i16; LANES];
                for lane in 0..targets.len() {
                    if !live[lane] {
                        continue;
                    }
                    let sl = subject[lane] as usize;
                    scores[lane] = if let Some(adjusted) = targets[lane].matrix {
                        adjusted.scores[sl * 32 + ql] as i16
                    } else {
                        matrix.matrix16()[ql * 32 + sl]
                    };
                }
                *slot = arch::_mm256_loadu_si256(scores.as_ptr().cast());
            }
            profile
        };
        let mut diagonal = scratch.score16[0];
        scratch.score16[0] = zero;
        scratch.hgap16[0] = zero;
        let mut vertical = arch::_mm256_adds_epi16(zero, live_mask);
        let mut col_best = zero;
        let mut row_counter = arch::_mm256_set1_epi16(delta);
        let mut row_max = zero;
        for (qpos, &ql) in query.iter().enumerate() {
            let next_diagonal = scratch.score16[qpos + 1];
            let mut substitution = profile[(ql & LETTER_MASK) as usize];
            substitution = arch::_mm256_adds_epi16(substitution, live_mask);
            if HAS_CBS {
                substitution = arch::_mm256_adds_epi16(
                    substitution,
                    arch::_mm256_set1_epi16(cbs[qpos] as i16),
                );
            }
            let diagonal_score = arch::_mm256_adds_epi16(diagonal, substitution);
            let horizontal = arch::_mm256_adds_epi16(scratch.hgap16[qpos + 1], live_mask);
            let mut score = arch::_mm256_max_epi16(diagonal_score, horizontal);
            score = arch::_mm256_max_epi16(score, vertical);
            col_best = arch::_mm256_max_epi16(col_best, score);
            row_max = arch::_mm256_blendv_epi8(
                row_max,
                row_counter,
                arch::_mm256_cmpeq_epi16(col_best, score),
            );
            row_counter = arch::_mm256_adds_epi16(row_counter, arch::_mm256_set1_epi16(1));
            let opened = arch::_mm256_subs_epi16(score, go);
            scratch.hgap16[qpos + 1] =
                arch::_mm256_max_epi16(arch::_mm256_subs_epi16(horizontal, ge), opened);
            vertical = arch::_mm256_max_epi16(arch::_mm256_subs_epi16(vertical, ge), opened);
            scratch.score16[qpos + 1] = score;
            diagonal = next_diagonal;
        }
        let mut scores = [delta; LANES];
        let mut rows = [delta; LANES];
        arch::_mm256_storeu_si256(scores.as_mut_ptr().cast(), col_best);
        arch::_mm256_storeu_si256(rows.as_mut_ptr().cast(), row_max);
        for lane in 0..targets.len() {
            if live[lane] && scores[lane] > best[lane] {
                best[lane] = scores[lane];
                best_query_end[lane] = rows[lane] as i32 - delta as i32 + 1;
                best_subject_end[lane] = column as i32 + 1;
            }
        }
    }
    let mut out = EndpointBatch::empty(targets.len());
    for lane in 0..targets.len() {
        out.endpoints[lane] = Endpoint {
            score: best[lane] as i32 - delta as i32,
            query_end: if track_query { best_query_end[lane] } else { 1 },
            subject_end: best_subject_end[lane],
        };
        if best[lane] == i16::MAX {
            overflow |= 1 << lane;
        }
    }
    out.overflow_mask = overflow;
    out
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn endpoint_i8_impl<
    const SEMI_GLOBAL: bool,
    const HAS_CBS: bool,
    const STANDARD_ONLY: bool,
>(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    scratch: &mut EndpointScratch,
) -> EndpointBatch {
    const LANES: usize = 32;
    let g = geometry::<LANES>(query.len(), targets);
    let delta = if SEMI_GLOBAL { 0 } else { i8::MIN };
    let zero = arch::_mm256_set1_epi8(delta);
    scratch.score8.resize(g.band, zero);
    scratch.hgap8.resize(g.band + 1, zero);
    scratch.score8.fill(zero);
    scratch.hgap8.fill(zero);

    let mut gap_open = [0i8; LANES];
    let mut gap_extend = [0i8; LANES];
    let mut overflow = 0u32;
    let mut standard_lanes = [0i8; LANES];
    for lane in 0..targets.len() {
        let scale = if targets[lane].matrix.is_some() {
            targets[lane].matrix_scale.max(1)
        } else {
            1
        };
        let go = (matrix.gap_open() + matrix.gap_extend()).saturating_mul(scale);
        let ge = matrix.gap_extend().saturating_mul(scale);
        if !(0..=i8::MAX as i32).contains(&go) || !(0..=i8::MAX as i32).contains(&ge) {
            overflow |= 1 << lane;
        }
        gap_open[lane] = go.clamp(0, i8::MAX as i32) as i8;
        gap_extend[lane] = ge.clamp(0, i8::MAX as i32) as i8;
        if targets[lane].matrix.is_none() {
            standard_lanes[lane] = -1;
        }
    }
    let go = arch::_mm256_loadu_si256(gap_open.as_ptr().cast());
    let ge = arch::_mm256_loadu_si256(gap_extend.as_ptr().cast());
    let standard_mask = arch::_mm256_loadu_si256(standard_lanes.as_ptr().cast());

    let mut sorted_offsets = g.band_offset;
    sorted_offsets[..targets.len()].sort_unstable();
    let mut part_bounds = [0usize; 34];
    let mut part_masks = [arch::_mm256_setzero_si256(); 33];
    let mut part_count = 0;
    let mut part_begin = 0;
    for &offset in &sorted_offsets[..targets.len()] {
        let offset = offset.min(g.band);
        if offset <= part_begin || offset == g.band {
            continue;
        }
        part_bounds[part_count] = part_begin;
        let mut lanes = [i8::MIN; LANES];
        for lane in 0..targets.len() {
            if part_begin >= g.band_offset[lane] {
                lanes[lane] = 0;
            }
        }
        part_masks[part_count] = arch::_mm256_loadu_si256(lanes.as_ptr().cast());
        part_count += 1;
        part_begin = offset;
    }
    part_bounds[part_count] = part_begin;
    let mut lanes = [i8::MIN; LANES];
    for lane in 0..targets.len() {
        if part_begin >= g.band_offset[lane] {
            lanes[lane] = 0;
        }
    }
    part_masks[part_count] = arch::_mm256_loadu_si256(lanes.as_ptr().cast());
    part_count += 1;
    part_bounds[part_count] = g.band;
    // Semi-global: all-ones lanes inside their own band in each part.
    let mut part_in_band = [arch::_mm256_setzero_si256(); 33];
    if SEMI_GLOBAL {
        for part in 0..part_count {
            let mut lanes = [0i8; LANES];
            for lane in 0..targets.len() {
                if part_bounds[part] >= g.band_offset[lane] {
                    lanes[lane] = -1;
                }
            }
            part_in_band[part] = arch::_mm256_loadu_si256(lanes.as_ptr().cast());
        }
    }

    let mut best = [delta; LANES];
    let mut best_col = [0usize; LANES];
    let mut best_row = [0i32; LANES];
    for column in 0..g.columns {
        // Local mode: upstream `TargetIterator`: before its subject starts a
        // lane is active with the SUPER_HARD_MASK letter (substitution row
        // only); after it ends the lane stops updating its best score. Only
        // the STRICT_BAND part mask is added to the cells (R8-RR-1).
        // Semi-global mode holds every cell of a lane outside its subject or
        // its own band at zero, the boundary of a lone target (round 9; see
        // `simd_endpoint_pair::banded_impl`).
        let mut subject = [SUPER_HARD_MASK as i8; LANES];
        let mut live = [false; LANES];
        let mut started = [0i8; LANES];
        for lane in 0..targets.len() {
            let pos = g.subject_start[lane] + column as i32;
            if pos < targets[lane].subject.len() as i32 {
                if pos >= 0 {
                    subject[lane] = (targets[lane].subject[pos as usize] & LETTER_MASK) as i8;
                    started[lane] = -1;
                }
                live[lane] = !SEMI_GLOBAL || pos >= 0;
            }
        }
        let started = arch::_mm256_loadu_si256(started.as_ptr().cast());
        let profile = if STANDARD_ONLY {
            standard_profile_i8(matrix.matrix8_low(), matrix.matrix8_high(), &subject)
        } else {
            let mut profile = [zero; 32];
            for (ql, slot) in profile[..AMINO_ACID_COUNT].iter_mut().enumerate() {
                let mut scores = [0i8; LANES];
                for lane in 0..targets.len() {
                    if !live[lane] {
                        continue;
                    }
                    let sl = subject[lane] as usize;
                    scores[lane] = if let Some(adjusted) = targets[lane].matrix {
                        adjusted.scores[sl * 32 + ql]
                    } else {
                        matrix.matrix8()[ql * 32 + sl]
                    };
                }
                *slot = arch::_mm256_loadu_si256(scores.as_ptr().cast());
            }
            profile
        };
        let moving_i0 = g.i0 + column as i32;
        let query_begin = moving_i0.max(0);
        let query_end = (g.i1 + column as i32).min(query.len() as i32 - 1) + 1;
        if query_begin >= query_end {
            continue;
        }
        let active_begin = (query_begin - moving_i0) as usize;
        let active_end = (query_end - moving_i0) as usize;
        let mut vertical = zero;
        let mut col_best = zero;
        // C++ integer-promotes `zero_score() + Score(i)` and then narrows
        // into the lane. This wraps the shifted coordinate representation;
        // subsequent `VectorRowCounter::inc` operations are saturating.
        let initial_row = (delta as i32 + active_begin as i32) as i8;
        let mut row_counter = arch::_mm256_set1_epi8(initial_row);
        let mut row_max = zero;
        for part in 0..part_count {
            let row_begin = part_bounds[part].max(active_begin);
            let row_end = part_bounds[part + 1].min(active_end);
            if row_begin >= row_end {
                continue;
            }
            let cell_add = part_masks[part];
            let keep = arch::_mm256_and_si256(part_in_band[part], started);
            vertical = arch::_mm256_adds_epi8(vertical, cell_add);
            if SEMI_GLOBAL {
                vertical = arch::_mm256_and_si256(vertical, keep);
            }
            for row in row_begin..row_end {
                let qpos = (moving_i0 + row as i32) as usize;
                let mut substitution = *profile.get_unchecked((query[qpos] & LETTER_MASK) as usize);
                substitution = arch::_mm256_adds_epi8(substitution, cell_add);
                if HAS_CBS {
                    let bias = arch::_mm256_and_si256(
                        arch::_mm256_set1_epi8(*cbs.get_unchecked(qpos)),
                        standard_mask,
                    );
                    substitution = arch::_mm256_adds_epi8(substitution, bias);
                }
                let diagonal =
                    arch::_mm256_adds_epi8(*scratch.score8.get_unchecked(row), substitution);
                let horizontal =
                    arch::_mm256_adds_epi8(*scratch.hgap8.get_unchecked(row + 1), cell_add);
                let mut score = arch::_mm256_max_epi8(diagonal, horizontal);
                score = arch::_mm256_max_epi8(score, vertical);
                if SEMI_GLOBAL {
                    score = arch::_mm256_and_si256(score, keep);
                }
                col_best = arch::_mm256_max_epi8(col_best, score);
                row_max = arch::_mm256_blendv_epi8(
                    row_max,
                    row_counter,
                    arch::_mm256_cmpeq_epi8(col_best, score),
                );
                row_counter = arch::_mm256_adds_epi8(row_counter, arch::_mm256_set1_epi8(1));
                let opened = arch::_mm256_subs_epi8(score, go);
                let mut next_horizontal =
                    arch::_mm256_max_epi8(arch::_mm256_subs_epi8(horizontal, ge), opened);
                vertical = arch::_mm256_max_epi8(arch::_mm256_subs_epi8(vertical, ge), opened);
                if SEMI_GLOBAL {
                    next_horizontal = arch::_mm256_and_si256(next_horizontal, keep);
                    vertical = arch::_mm256_and_si256(vertical, keep);
                }
                *scratch.score8.get_unchecked_mut(row) = score;
                *scratch.hgap8.get_unchecked_mut(row) = next_horizontal;
            }
        }
        let mut scores = [delta; LANES];
        let mut rows = [delta; LANES];
        arch::_mm256_storeu_si256(scores.as_mut_ptr().cast(), col_best);
        arch::_mm256_storeu_si256(rows.as_mut_ptr().cast(), row_max);
        for lane in 0..targets.len() {
            if live[lane] && scores[lane] > best[lane] {
                best[lane] = scores[lane];
                best_col[lane] = column;
                best_row[lane] = scores_decode_i8(rows[lane], delta);
            }
        }
    }
    let mut out = EndpointBatch::empty(targets.len());
    for lane in 0..targets.len() {
        let score = scores_decode_i8(best[lane], delta);
        out.endpoints[lane] = Endpoint {
            score,
            query_end: g.i0 + best_col[lane] as i32 + best_row[lane] + 1,
            subject_end: g.subject_start[lane] + best_col[lane] as i32 + 1,
        };
        if best[lane] == i8::MAX {
            overflow |= 1 << lane;
        }
    }
    out.overflow_mask = overflow;
    out
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[inline]
fn scores_decode_i8(value: i8, delta: i8) -> i32 {
    value as i32 - delta as i32
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn endpoint_i16_impl<
    const SEMI_GLOBAL: bool,
    const HAS_CBS: bool,
    const STANDARD_ONLY: bool,
>(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    scratch: &mut EndpointScratch,
) -> EndpointBatch {
    const LANES: usize = 16;
    let g = geometry::<LANES>(query.len(), targets);
    let delta = if SEMI_GLOBAL { 0 } else { i16::MIN };
    let zero = arch::_mm256_set1_epi16(delta);
    scratch.score16.resize(g.band, zero);
    scratch.hgap16.resize(g.band + 1, zero);
    scratch.score16.fill(zero);
    scratch.hgap16.fill(zero);
    let mut gap_open = [0i16; LANES];
    let mut gap_extend = [0i16; LANES];
    let mut overflow = 0u32;
    let mut standard_lanes = [0i16; LANES];
    for lane in 0..targets.len() {
        let scale = if targets[lane].matrix.is_some() {
            targets[lane].matrix_scale.max(1)
        } else {
            1
        };
        let go = (matrix.gap_open() + matrix.gap_extend()).saturating_mul(scale);
        let ge = matrix.gap_extend().saturating_mul(scale);
        if !(0..=i16::MAX as i32).contains(&go) || !(0..=i16::MAX as i32).contains(&ge) {
            overflow |= 1 << lane;
        }
        gap_open[lane] = go.clamp(0, i16::MAX as i32) as i16;
        gap_extend[lane] = ge.clamp(0, i16::MAX as i32) as i16;
        if targets[lane].matrix.is_none() {
            standard_lanes[lane] = -1;
        }
    }
    let go = arch::_mm256_loadu_si256(gap_open.as_ptr().cast());
    let ge = arch::_mm256_loadu_si256(gap_extend.as_ptr().cast());
    let standard_mask = arch::_mm256_loadu_si256(standard_lanes.as_ptr().cast());
    let mut sorted_offsets = g.band_offset;
    sorted_offsets[..targets.len()].sort_unstable();
    let mut part_bounds = [0usize; 18];
    let mut part_masks = [arch::_mm256_setzero_si256(); 17];
    let mut part_count = 0;
    let mut part_begin = 0;
    for &offset in &sorted_offsets[..targets.len()] {
        let offset = offset.min(g.band);
        if offset <= part_begin || offset == g.band {
            continue;
        }
        part_bounds[part_count] = part_begin;
        let mut lanes = [i16::MIN; LANES];
        for lane in 0..targets.len() {
            if part_begin >= g.band_offset[lane] {
                lanes[lane] = 0;
            }
        }
        part_masks[part_count] = arch::_mm256_loadu_si256(lanes.as_ptr().cast());
        part_count += 1;
        part_begin = offset;
    }
    part_bounds[part_count] = part_begin;
    let mut lanes = [i16::MIN; LANES];
    for lane in 0..targets.len() {
        if part_begin >= g.band_offset[lane] {
            lanes[lane] = 0;
        }
    }
    part_masks[part_count] = arch::_mm256_loadu_si256(lanes.as_ptr().cast());
    part_count += 1;
    part_bounds[part_count] = g.band;
    // Semi-global: all-ones lanes inside their own band in each part.
    let mut part_in_band = [arch::_mm256_setzero_si256(); 17];
    if SEMI_GLOBAL {
        for part in 0..part_count {
            let mut lanes = [0i16; LANES];
            for lane in 0..targets.len() {
                if part_bounds[part] >= g.band_offset[lane] {
                    lanes[lane] = -1;
                }
            }
            part_in_band[part] = arch::_mm256_loadu_si256(lanes.as_ptr().cast());
        }
    }
    let mut best = [delta; LANES];
    let mut best_col = [0usize; LANES];
    let mut best_row = [0i32; LANES];
    for column in 0..g.columns {
        // Local mode: upstream `TargetIterator`: before its subject starts a
        // lane is active with the SUPER_HARD_MASK letter (substitution row
        // only); after it ends the lane stops updating its best score. Only
        // the STRICT_BAND part mask is added to the cells (R8-RR-1).
        // Semi-global mode holds every cell of a lane outside its subject or
        // its own band at zero, the boundary of a lone target (round 9; see
        // `simd_endpoint_pair::banded_impl`).
        let mut subject = [SUPER_HARD_MASK as i16; LANES];
        let mut live = [false; LANES];
        let mut started = [0i16; LANES];
        for lane in 0..targets.len() {
            let pos = g.subject_start[lane] + column as i32;
            if pos < targets[lane].subject.len() as i32 {
                if pos >= 0 {
                    subject[lane] = (targets[lane].subject[pos as usize] & LETTER_MASK) as i16;
                    started[lane] = -1;
                }
                live[lane] = !SEMI_GLOBAL || pos >= 0;
            }
        }
        let started = arch::_mm256_loadu_si256(started.as_ptr().cast());
        let profile = if STANDARD_ONLY {
            standard_profile_i16(
                matrix.matrix8u_low(),
                matrix.matrix8u_high(),
                matrix.bias(),
                &subject,
            )
        } else {
            let mut profile = [zero; 32];
            for (ql, slot) in profile[..AMINO_ACID_COUNT].iter_mut().enumerate() {
                let mut scores = [0i16; LANES];
                for lane in 0..targets.len() {
                    if !live[lane] {
                        continue;
                    }
                    let sl = subject[lane] as usize;
                    scores[lane] = if let Some(adjusted) = targets[lane].matrix {
                        adjusted.scores[sl * 32 + ql] as i16
                    } else {
                        matrix.matrix16()[ql * 32 + sl]
                    };
                }
                *slot = arch::_mm256_loadu_si256(scores.as_ptr().cast());
            }
            profile
        };
        let moving_i0 = g.i0 + column as i32;
        let query_begin = moving_i0.max(0);
        let query_end = (g.i1 + column as i32).min(query.len() as i32 - 1) + 1;
        if query_begin >= query_end {
            continue;
        }
        let active_begin = (query_begin - moving_i0) as usize;
        let active_end = (query_end - moving_i0) as usize;
        let mut vertical = zero;
        let mut col_best = zero;
        let initial_row = (delta as i32 + active_begin as i32) as i16;
        let mut row_counter = arch::_mm256_set1_epi16(initial_row);
        let mut row_max = zero;
        for part in 0..part_count {
            let row_begin = part_bounds[part].max(active_begin);
            let row_end = part_bounds[part + 1].min(active_end);
            if row_begin >= row_end {
                continue;
            }
            let cell_add = part_masks[part];
            let keep = arch::_mm256_and_si256(part_in_band[part], started);
            vertical = arch::_mm256_adds_epi16(vertical, cell_add);
            if SEMI_GLOBAL {
                vertical = arch::_mm256_and_si256(vertical, keep);
            }
            for row in row_begin..row_end {
                let qpos = (moving_i0 + row as i32) as usize;
                let mut substitution = *profile.get_unchecked((query[qpos] & LETTER_MASK) as usize);
                substitution = arch::_mm256_adds_epi16(substitution, cell_add);
                if HAS_CBS {
                    let bias = arch::_mm256_and_si256(
                        arch::_mm256_set1_epi16(*cbs.get_unchecked(qpos) as i16),
                        standard_mask,
                    );
                    substitution = arch::_mm256_adds_epi16(substitution, bias);
                }
                let diagonal =
                    arch::_mm256_adds_epi16(*scratch.score16.get_unchecked(row), substitution);
                let horizontal =
                    arch::_mm256_adds_epi16(*scratch.hgap16.get_unchecked(row + 1), cell_add);
                let mut score = arch::_mm256_max_epi16(diagonal, horizontal);
                score = arch::_mm256_max_epi16(score, vertical);
                if SEMI_GLOBAL {
                    score = arch::_mm256_and_si256(score, keep);
                }
                col_best = arch::_mm256_max_epi16(col_best, score);
                row_max = arch::_mm256_blendv_epi8(
                    row_max,
                    row_counter,
                    arch::_mm256_cmpeq_epi16(col_best, score),
                );
                row_counter = arch::_mm256_adds_epi16(row_counter, arch::_mm256_set1_epi16(1));
                let opened = arch::_mm256_subs_epi16(score, go);
                let mut next_horizontal =
                    arch::_mm256_max_epi16(arch::_mm256_subs_epi16(horizontal, ge), opened);
                vertical = arch::_mm256_max_epi16(arch::_mm256_subs_epi16(vertical, ge), opened);
                if SEMI_GLOBAL {
                    next_horizontal = arch::_mm256_and_si256(next_horizontal, keep);
                    vertical = arch::_mm256_and_si256(vertical, keep);
                }
                *scratch.score16.get_unchecked_mut(row) = score;
                *scratch.hgap16.get_unchecked_mut(row) = next_horizontal;
            }
        }
        let mut scores = [delta; LANES];
        let mut rows = [delta; LANES];
        arch::_mm256_storeu_si256(scores.as_mut_ptr().cast(), col_best);
        arch::_mm256_storeu_si256(rows.as_mut_ptr().cast(), row_max);
        for lane in 0..targets.len() {
            if live[lane] && scores[lane] > best[lane] {
                best[lane] = scores[lane];
                best_col[lane] = column;
                best_row[lane] = rows[lane] as i32 - delta as i32;
            }
        }
    }
    let mut out = EndpointBatch::empty(targets.len());
    for lane in 0..targets.len() {
        out.endpoints[lane] = Endpoint {
            score: best[lane] as i32 - delta as i32,
            query_end: g.i0 + best_col[lane] as i32 + best_row[lane] + 1,
            subject_end: g.subject_start[lane] + best_col[lane] as i32 + 1,
        };
        if best[lane] == i16::MAX {
            overflow |= 1 << lane;
        }
    }
    out.overflow_mask = overflow;
    out
}

pub fn endpoint_batch_i32(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    scratch: &mut EndpointScratch,
) -> Option<EndpointBatch> {
    if targets.is_empty() || targets.len() > 32 || (!cbs.is_empty() && cbs.len() < query.len()) {
        return None;
    }
    // Query letters and composition biases, laid out once per batch.
    scratch.i32_query.clear();
    scratch
        .i32_query
        .extend(query.iter().map(|&ql| (ql & LETTER_MASK) as u8));
    scratch.i32_bias.clear();
    scratch
        .i32_bias
        .extend((0..query.len()).map(|q| cbs.get(q).copied().unwrap_or(0) as i32));
    scratch.i32_zero.clear();
    scratch.i32_zero.resize(query.len(), 0);
    let mut out = EndpointBatch::empty(targets.len());
    for (lane, &target) in targets.iter().enumerate() {
        out.endpoints[lane] = endpoint_i32(target, matrix, scratch)?;
    }
    Some(out)
}

/// One lane of the 32-bit tier, using the batch's prepared query letters and
/// biases in `scratch`.
fn endpoint_i32(
    target: TraceTarget<'_>,
    matrix: &ScoreMatrix,
    scratch: &mut EndpointScratch,
) -> Option<Endpoint> {
    let scale = if target.matrix.is_some() {
        target.matrix_scale.max(1)
    } else {
        1
    };
    let open = matrix
        .gap_open()
        .checked_add(matrix.gap_extend())?
        .checked_mul(scale)?;
    let extend = matrix.gap_extend().checked_mul(scale)?;
    let neg = i32::MIN / 4;
    let band = target.d_end.saturating_sub(target.d_begin).max(0) as usize;
    let EndpointScratch {
        i32_score,
        i32_hgap,
        i32_query,
        i32_bias,
        i32_zero,
        ..
    } = scratch;
    i32_score.resize(band, 0);
    i32_hgap.resize(band + 1, neg);
    i32_score.fill(0);
    i32_hgap.fill(neg);
    // Composition biases apply to the standard matrix only.
    let bias = if target.matrix.is_some() {
        &i32_zero[..]
    } else {
        &i32_bias[..]
    };
    let gaps = I32Gaps { open, extend, neg };
    let qlen = i32_query.len() as i64;
    let mut best = Endpoint::default();
    for (column, &sl) in target.subject.iter().enumerate() {
        // Only rows whose query position is inside the query are cells of the
        // matrix. The valid rows form one contiguous range; the vertical gap
        // starts at `neg` there, as it does after any skipped row.
        let first_qpos = i64::from(target.d_begin) + column as i64;
        let lo = (-first_qpos).clamp(0, band as i64) as usize;
        let hi = (qlen - first_qpos).clamp(0, band as i64) as usize;
        if lo >= hi {
            continue;
        }
        let q_lo = (first_qpos + lo as i64) as usize;
        let q_hi = q_lo + (hi - lo);
        let sl = (sl & LETTER_MASK) as usize;
        let row: [i32; 32] = match target.matrix {
            Some(adjusted) => std::array::from_fn(|ql| adjusted.scores[sl * 32 + ql] as i32),
            None => std::array::from_fn(|ql| matrix.score(ql as Letter, sl as Letter)),
        };
        let (col_score, col_query_end) = i32_column(
            &mut i32_score[lo..hi],
            &mut i32_hgap[lo..=hi],
            &i32_query[q_lo..q_hi],
            &bias[q_lo..q_hi],
            &row,
            q_lo,
            gaps,
        );
        if col_score > best.score {
            best = Endpoint {
                score: col_score,
                query_end: col_query_end,
                subject_end: column as i32 + 1,
            };
        }
    }
    Some(best)
}

#[derive(Clone, Copy)]
struct I32Gaps {
    open: i32,
    extend: i32,
    neg: i32,
}

/// One column of the 32-bit endpoint recurrence over the valid rows: `h` and
/// `e` are the band rows (with `e` one longer for the next row's horizontal
/// gap), `query`/`bias` the matching query letters and biases, starting at
/// query position `q_lo`. Returns the column's best score and the query end
/// of its last maximum.
#[inline(always)]
fn i32_column(
    h: &mut [i32],
    e: &mut [i32],
    query: &[u8],
    bias: &[i32],
    row: &[i32; 32],
    q_lo: usize,
    gaps: I32Gaps,
) -> (i32, i32) {
    let len = h.len();
    assert!(e.len() == len + 1 && query.len() == len && bias.len() == len);
    let mut vertical = gaps.neg;
    let mut col_score = 0;
    let mut col_query_end = 0;
    for i in 0..len {
        let next_gap = e[i + 1];
        let subst = row[(query[i] & 31) as usize] + bias[i];
        let score = (h[i] + subst).max(next_gap).max(vertical).max(0);
        let opened = score - gaps.open;
        e[i] = (next_gap - gaps.extend).max(opened);
        h[i] = score;
        vertical = (vertical - gaps.extend).max(opened);
        if score >= col_score {
            col_score = score;
            col_query_end = (q_lo + i) as i32 + 1;
        }
    }
    (col_score, col_query_end)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::basic::value::SEED_MASK;
    use crate::stats::cbs::TargetMatrix;

    fn ordinary<'a>(subject: &'a [Letter], d_begin: i32, d_end: i32) -> TraceTarget<'a> {
        TraceTarget {
            subject,
            d_begin,
            d_end,
            matrix: None,
            matrix_scale: 1,
        }
    }

    fn oracle(
        query: &[Letter],
        target: TraceTarget<'_>,
        matrix: &ScoreMatrix,
        cbs: &[i8],
    ) -> Endpoint {
        let scale = if target.matrix.is_some() {
            target.matrix_scale.max(1)
        } else {
            1
        };
        let open = (matrix.gap_open() + matrix.gap_extend()) * scale;
        let extend = matrix.gap_extend() * scale;
        let neg = i32::MIN / 4;
        let mut previous = vec![0; query.len() + 1];
        let mut previous_gap = vec![neg; query.len() + 1];
        let mut best = Endpoint::default();
        for (j, &sl) in target.subject.iter().enumerate() {
            let mut current = vec![0; query.len() + 1];
            let mut current_gap = vec![neg; query.len() + 1];
            let mut vertical = neg;
            let mut col = Endpoint::default();
            for (q, &ql) in query.iter().enumerate() {
                if (q as i32) < target.d_begin + j as i32 || (q as i32) >= target.d_end + j as i32 {
                    vertical = neg;
                    continue;
                }
                let substitution = if let Some(adjusted) = target.matrix {
                    adjusted.scores[(sl & LETTER_MASK) as usize * 32 + (ql & LETTER_MASK) as usize]
                        as i32
                } else {
                    matrix.score(ql & LETTER_MASK, sl & LETTER_MASK)
                        + cbs.get(q).copied().unwrap_or(0) as i32
                };
                let score = (previous[q] + substitution)
                    .max(previous_gap[q + 1])
                    .max(vertical)
                    .max(0);
                current[q + 1] = score;
                current_gap[q + 1] = (previous_gap[q + 1] - extend).max(score - open);
                vertical = (vertical - extend).max(score - open);
                if score >= col.score {
                    col.score = score;
                    col.query_end = q as i32 + 1;
                    col.subject_end = j as i32 + 1;
                }
            }
            if col.score > best.score {
                best = col;
            }
            previous = current;
            previous_gap = current_gap;
        }
        best
    }

    #[test]
    fn randomized_true_i8_and_i16_match_independent_oracle() {
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        if !std::arch::is_x86_feature_detected!("avx2") && !pair::available() {
            return;
        }
        #[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
        return;
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap();
        let mut state = 0x51de_cafe_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as u32
        };
        let mut scratch = EndpointScratch::default();
        for _ in 0..60 {
            let qlen = 8 + next() as usize % 70;
            let query: Vec<_> = (0..qlen).map(|_| (next() % 25) as Letter).collect();
            let cbs: Vec<_> = (0..qlen).map(|_| (next() % 5) as i8 - 2).collect();
            let count = 2 + next() as usize % 15;
            let subjects: Vec<Vec<Letter>> = (0..count)
                .map(|_| {
                    (0..5 + next() as usize % 70)
                        .map(|_| {
                            let letter = (next() % 25) as Letter;
                            if next() % 13 == 0 {
                                letter | SEED_MASK
                            } else {
                                letter
                            }
                        })
                        .collect()
                })
                .collect();
            let bands: Vec<_> = (0..count)
                .map(|_| {
                    let begin = (next() % 21) as i32 - 10;
                    (begin, begin + 1 + (next() % 31) as i32)
                })
                .collect();
            let targets: Vec<_> = subjects
                .iter()
                .zip(&bands)
                .map(|(subject, &(begin, end))| ordinary(subject, begin, end))
                .collect();
            let byte = endpoint_batch_avx2_i8(&query, &targets, &matrix, &cbs, false, &mut scratch)
                .unwrap();
            let word =
                endpoint_batch_avx2_i16(&query, &targets, &matrix, &cbs, false, &mut scratch)
                    .unwrap();
            for lane in 0..count {
                let expected = oracle(&query, targets[lane], &matrix, &cbs);
                if expected.score == 0 {
                    assert_eq!(word.endpoints[lane].score, 0, "word lane {lane}");
                } else {
                    assert_eq!(word.endpoints[lane], expected, "word lane {lane}");
                }
                if byte.overflow_mask & (1 << lane) == 0 {
                    if expected.score == 0 {
                        assert_eq!(byte.endpoints[lane].score, 0, "byte lane {lane}");
                    } else {
                        assert_eq!(byte.endpoints[lane], expected, "byte lane {lane}");
                    }
                }
            }
        }
    }

    #[test]
    fn mixed_adjusted_lanes_keep_profiles_gaps_and_cbs_separate() {
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        if !std::arch::is_x86_feature_detected!("avx2") && !pair::available() {
            return;
        }
        #[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
        return;
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap();
        let adjusted = TargetMatrix::new(
            (0..1024)
                .map(|i| if i / 32 == i % 32 { 3 } else { -4 })
                .collect(),
            -4,
            3,
        );
        let query = vec![0, 1, 2, 3, 4, 5, 6, 7];
        let a = query.clone();
        let b: Vec<_> = query.iter().rev().copied().collect();
        let targets = [
            ordinary(&a, -2, 4),
            TraceTarget {
                subject: &b,
                d_begin: 0,
                d_end: 3,
                matrix: Some(&adjusted),
                matrix_scale: 2,
            },
        ];
        let cbs = vec![7; query.len()];
        let mut scratch = EndpointScratch::default();
        for batch in [
            endpoint_batch_avx2_i8(&query, &targets, &matrix, &cbs, false, &mut scratch).unwrap(),
            endpoint_batch_avx2_i16(&query, &targets, &matrix, &cbs, false, &mut scratch).unwrap(),
        ] {
            assert_eq!(batch.overflow_mask, 0);
            for lane in 0..targets.len() {
                assert_eq!(
                    batch.endpoints[lane],
                    oracle(&query, targets[lane], &matrix, &cbs)
                );
            }
        }
    }

    #[test]
    fn shifted_and_unshifted_tiers_promote_at_upstream_limits() {
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        if !std::arch::is_x86_feature_detected!("avx2") && !pair::available() {
            return;
        }
        #[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
        return;
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 100_000).unwrap();
        let q8 = vec![0; 40];
        let t8 = ordinary(&q8, 0, 1);
        let mut scratch = EndpointScratch::default();
        let semi8 = endpoint_batch_avx2_i8(&q8, &[t8], &matrix, &[], true, &mut scratch).unwrap();
        let local8 = endpoint_batch_avx2_i8(&q8, &[t8], &matrix, &[], false, &mut scratch).unwrap();
        assert_eq!(semi8.overflow_mask, 1);
        assert_eq!(local8.overflow_mask, 0);
        assert_eq!(local8.endpoints[0], oracle(&q8, t8, &matrix, &[]));

        let q16 = vec![0; 256];
        let bias = vec![i8::MAX; q16.len()];
        let t16 = ordinary(&q16, 0, 1);
        let semi16 =
            endpoint_batch_avx2_i16(&q16, &[t16], &matrix, &bias, true, &mut scratch).unwrap();
        let local16 =
            endpoint_batch_avx2_i16(&q16, &[t16], &matrix, &bias, false, &mut scratch).unwrap();
        assert_eq!(semi16.overflow_mask, 1);
        assert_eq!(local16.overflow_mask, 0);
        assert_eq!(local16.endpoints[0], oracle(&q16, t16, &matrix, &bias));
    }

    #[test]
    fn semi_global_does_not_add_a_per_cell_zero_clamp() {
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        if !std::arch::is_x86_feature_detected!("avx2") && !pair::available() {
            return;
        }
        #[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
        return;
        // Pinned upstream counterexample: DELTA=0's saturating recurrence
        // selects the second query residue, whereas an added h=max(h,0)
        // selects the third.
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap();
        let query = [0, 0, 0];
        let subject = [1, 1, 0];
        let target = ordinary(&subject, -2, 2);
        let mut scratch = EndpointScratch::default();
        let byte =
            endpoint_batch_avx2_i8(&query, &[target], &matrix, &[], true, &mut scratch).unwrap();
        let word =
            endpoint_batch_avx2_i16(&query, &[target], &matrix, &[], true, &mut scratch).unwrap();
        assert_eq!(
            byte.endpoints[0],
            Endpoint {
                score: 4,
                query_end: 2,
                subject_end: 3
            }
        );
        assert_eq!(word.endpoints[0], byte.endpoints[0]);
    }

    #[test]
    fn shifted_i8_row_counter_wraps_clipped_offset_above_127() {
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        if !std::arch::is_x86_feature_detected!("avx2") && !pair::available() {
            return;
        }
        #[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
        return;
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap();
        let query = vec![0, 0, 0, 0];
        let subject = vec![0, 0, 0, 0];
        let target = ordinary(&subject, -200, 1);
        let got = endpoint_batch_avx2_i8(
            &query,
            &[target],
            &matrix,
            &[],
            false,
            &mut EndpointScratch::default(),
        )
        .unwrap();
        assert_eq!(got.overflow_mask, 0);
        assert_eq!(got.endpoints[0], oracle(&query, target, &matrix, &[]));
    }

    #[test]
    fn full_matrix_kernels_use_query_rows_and_match_oracle() {
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        if !std::arch::is_x86_feature_detected!("avx2") && !pair::available() {
            return;
        }
        #[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
        return;
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap();
        let query: Vec<_> = (0..23).map(|i| (i * 7 % 20) as Letter).collect();
        let subjects: Vec<Vec<Letter>> = (0..32)
            .map(|lane| {
                (0..7 + lane % 13)
                    .map(|i| ((i * 11 + lane) % 20) as Letter)
                    .collect()
            })
            .collect();
        let targets: Vec<_> = subjects
            .iter()
            .map(|subject| ordinary(subject, -(subject.len() as i32 - 1), query.len() as i32))
            .collect();
        let mut scratch = EndpointScratch::default();
        let byte =
            endpoint_full_batch_avx2_i8(&query, &targets, &matrix, &[], false, 1, &mut scratch)
                .unwrap();
        assert_eq!(byte.len, 32);
        for lane in 0..32 {
            assert_eq!(
                byte.endpoints[lane],
                oracle(&query, targets[lane], &matrix, &[])
            );
        }
        let word = endpoint_full_batch_avx2_i16(
            &query,
            &targets[..16],
            &matrix,
            &[],
            false,
            1,
            &mut scratch,
        )
        .unwrap();
        for lane in 0..16 {
            assert_eq!(
                word.endpoints[lane],
                oracle(&query, targets[lane], &matrix, &[])
            );
        }
    }

    /// Scalar model of the byte/word full-matrix vector recurrence
    /// (`full_i8_impl` / `full_i16_impl`, upstream `full_swipe.h`): signed
    /// lanes saturating at `[low, high]`, DELTA = low (local) or 0
    /// (semi-global), last-row tie rule within a column, first column across
    /// columns. Returns the endpoint and whether the lane saturated.
    fn full_model(
        query: &[Letter],
        target: TraceTarget<'_>,
        matrix: &ScoreMatrix,
        cbs: &[i8],
        semi_global: bool,
        wide: bool,
    ) -> (Endpoint, bool) {
        let (low, high) = if wide {
            (i16::MIN as i32, i16::MAX as i32)
        } else {
            (i8::MIN as i32, i8::MAX as i32)
        };
        let sat = |v: i32| v.clamp(low, high);
        let wrap = |v: i32| if wide { v as i16 as i32 } else { v as i8 as i32 };
        let delta = if semi_global { 0 } else { low };
        let go = wrap(matrix.gap_open() + matrix.gap_extend());
        let ge = wrap(matrix.gap_extend());
        let mut score_row = vec![delta; query.len() + 1];
        let mut hgap = vec![delta; query.len() + 1];
        let (mut best, mut query_end, mut subject_end) = (delta, 0, 0);
        for (column, &sl) in target.subject.iter().enumerate() {
            let sl = (sl & LETTER_MASK) as usize;
            let mut diagonal = score_row[0];
            score_row[0] = delta;
            hgap[0] = delta;
            let mut vertical = delta;
            let (mut col_best, mut row_counter, mut row_max) = (delta, delta, delta);
            for (q, &ql) in query.iter().enumerate() {
                let ql = (ql & LETTER_MASK) as usize;
                let next = score_row[q + 1];
                let mut subst = match target.matrix {
                    Some(adjusted) => adjusted.scores[sl * 32 + ql] as i32,
                    None if wide => matrix.matrix16()[ql * 32 + sl] as i32,
                    None => matrix.matrix8()[ql * 32 + sl] as i32,
                };
                if !cbs.is_empty() {
                    subst = sat(subst + cbs[q] as i32);
                }
                let score = sat(diagonal + subst).max(hgap[q + 1]).max(vertical);
                col_best = col_best.max(score);
                if col_best == score {
                    row_max = row_counter;
                }
                row_counter = sat(row_counter + 1);
                let opened = sat(score - go);
                hgap[q + 1] = sat(hgap[q + 1] - ge).max(opened);
                vertical = sat(vertical - ge).max(opened);
                score_row[q + 1] = score;
                diagonal = next;
            }
            if col_best > best {
                best = col_best;
                query_end = row_max - delta + 1;
                subject_end = column as i32 + 1;
            }
        }
        (
            Endpoint {
                score: best - delta,
                query_end,
                subject_end,
            },
            best == high,
        )
    }

    fn random_letters(next: &mut impl FnMut() -> u32, len: usize, alphabet: u32) -> Vec<Letter> {
        (0..len)
            .map(|_| {
                let letter = (next() % alphabet) as Letter;
                if next() % 17 == 0 {
                    letter | SEED_MASK
                } else {
                    letter
                }
            })
            .collect()
    }

    /// The batched and the lane-refilling full-matrix kernels against the
    /// scalar saturating model: random lengths (including targets longer
    /// than the query and single letters), CBS, semi-global, mixed adjusted
    /// lanes, and a high-scoring adjusted matrix and long identical pairs
    /// that saturate both the byte and the word tier.
    #[test]
    fn full_matrix_kernels_match_scalar_model_on_random_and_saturating_input() {
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        if !std::arch::is_x86_feature_detected!("avx2") && !pair::available() {
            return;
        }
        #[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
        return;
        let matrices = [
            ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap(),
            ScoreMatrix::new("BLOSUM45", 14, 2, 0, 1, 10_000).unwrap(),
            ScoreMatrix::new("PAM30", 9, 1, 0, 1, 10_000).unwrap(),
        ];
        let strong = TargetMatrix::new(
            (0..1024)
                .map(|i| if i / 32 == i % 32 { 120 } else { -7 })
                .collect(),
            -7,
            120,
        );
        let mild = TargetMatrix::new(
            (0..1024).map(|i| ((i * 7) % 13) as i8 - 6).collect(),
            -6,
            6,
        );
        let mut state = 0x9e37_79b9_u64;
        let mut next = move || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) as u32
        };
        let mut scratch = EndpointScratch::default();
        let mut many = Vec::new();
        let mut saturated_seen = [0usize; 2];
        for iteration in 0..120 {
            let matrix = &matrices[iteration % matrices.len()];
            let semi_global = iteration % 5 == 3;
            let max_rows = if semi_global { 127 } else { 255 };
            let qlen = 1 + next() as usize % max_rows.min(220);
            let query = random_letters(&mut next, qlen, 25);
            let cbs: Vec<i8> = if iteration % 3 == 0 {
                Vec::new()
            } else {
                (0..qlen).map(|_| (next() % 9) as i8 - 4).collect()
            };
            let count = 1 + next() as usize % 70;
            let subjects: Vec<Vec<Letter>> = (0..count)
                .map(|lane| {
                    if lane % 11 == 5 {
                        // Identical to the query: saturates the byte tier.
                        query.clone()
                    } else {
                        let len = 1 + next() as usize % 300;
                        random_letters(&mut next, len, 25)
                    }
                })
                .collect();
            let adjusted: Vec<Option<&TargetMatrix>> = (0..count)
                .map(|lane| match (iteration % 4, lane % 7) {
                    (1, 2) => Some(&strong),
                    (1, 4) | (2, _) => Some(&mild),
                    _ => None,
                })
                .collect();
            let targets: Vec<_> = subjects
                .iter()
                .zip(&adjusted)
                .map(|(subject, &matrix)| TraceTarget {
                    subject,
                    d_begin: -(subject.len() as i32 - 1),
                    d_end: qlen as i32,
                    matrix,
                    matrix_scale: 1,
                })
                .collect();
            for (wide, lanes) in [(false, 32usize), (true, 16usize)] {
                let expected: Vec<_> = targets
                    .iter()
                    .map(|&target| full_model(&query, target, matrix, &cbs, semi_global, wide))
                    .collect();
                for (index, &(_, saturated)) in expected.iter().enumerate() {
                    if saturated {
                        saturated_seen[wide as usize] += 1;
                    }
                    let _ = index;
                }
                for track in [true, false] {
                    for (chunk_index, chunk) in targets.chunks(lanes).enumerate() {
                        let batch = if wide {
                            endpoint_full_batch_avx2_i16_with_row_counter(
                                &query, chunk, matrix, &cbs, semi_global, 1, track, &mut scratch,
                            )
                        } else {
                            endpoint_full_batch_avx2_i8_with_row_counter(
                                &query, chunk, matrix, &cbs, semi_global, 1, track, &mut scratch,
                            )
                        }
                        .unwrap();
                        for lane in 0..chunk.len() {
                            let (want, saturated) = expected[chunk_index * lanes + lane];
                            assert_eq!(
                                batch.overflow_mask & (1 << lane) != 0,
                                saturated,
                                "it {iteration} wide {wide} lane {lane}"
                            );
                            if !saturated {
                                let mut want = want;
                                if !track {
                                    want.query_end = 1;
                                }
                                assert_eq!(batch.endpoints[lane], want, "it {iteration} wide {wide}");
                            }
                        }
                    }
                    if endpoint_full_many(
                        &query,
                        &targets,
                        matrix,
                        &cbs,
                        semi_global,
                        1,
                        track,
                        wide as usize,
                        &mut scratch,
                        &mut many,
                    ) {
                        assert_eq!(many.len(), targets.len());
                        for (index, &(got, saturated)) in many.iter().enumerate() {
                            let (mut want, want_saturated) = expected[index];
                            assert_eq!(saturated, want_saturated, "many it {iteration} #{index}");
                            if !saturated {
                                if !track {
                                    want.query_end = 1;
                                }
                                assert_eq!(got, want, "many it {iteration} wide {wide} #{index}");
                            }
                        }
                    }
                }
            }
        }
        assert!(saturated_seen[0] > 20, "{saturated_seen:?}");

        // Word tier: semi-global saturates at 32767; without a row counter
        // the query may exceed the byte/word row limits.
        let matrix = &matrices[0];
        let query = random_letters(&mut next, 400, 25);
        let other = random_letters(&mut next, 333, 25);
        let targets: Vec<_> = [(&query, Some(&strong)), (&other, Some(&strong)), (&query, None)]
            .into_iter()
            .map(|(subject, matrix)| TraceTarget {
                subject,
                d_begin: -(subject.len() as i32 - 1),
                d_end: query.len() as i32,
                matrix,
                matrix_scale: 1,
            })
            .collect();
        let batch = endpoint_full_batch_avx2_i16_with_row_counter(
            &query, &targets, matrix, &[], true, 1, false, &mut scratch,
        )
        .unwrap();
        let mut flags = Vec::new();
        for (lane, &target) in targets.iter().enumerate() {
            let (mut want, saturated) = full_model(&query, target, matrix, &[], true, true);
            want.query_end = 1;
            flags.push(saturated);
            assert_eq!(batch.overflow_mask & (1 << lane) != 0, saturated);
            if !saturated {
                assert_eq!(batch.endpoints[lane], want);
            }
        }
        assert_eq!(flags, [true, false, false]);
        if endpoint_full_many(&query, &targets, matrix, &[], true, 1, false, 1, &mut scratch, &mut many) {
            assert_eq!(many.iter().map(|&(_, s)| s).collect::<Vec<_>>(), flags);
            assert_eq!(many[1].0, batch.endpoints[1]);
            assert_eq!(many[2].0, batch.endpoints[2]);
        }
    }

    /// Banded byte/word kernels promote exactly the lanes whose exact local
    /// score reaches the tier limit and match the oracle everywhere else.
    #[test]
    fn banded_kernels_saturate_at_tier_limits_on_random_input() {
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        if !std::arch::is_x86_feature_detected!("avx2") && !pair::available() {
            return;
        }
        #[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
        return;
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap();
        let strong = TargetMatrix::new(
            (0..1024)
                .map(|i| if i / 32 == i % 32 { 100 } else { -5 })
                .collect(),
            -5,
            100,
        );
        let mut state = 0x0123_4567_u64;
        let mut next = move || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 33) as u32
        };
        let mut scratch = EndpointScratch::default();
        let mut saturated = [0usize; 2];
        for iteration in 0..80 {
            let qlen = 20 + next() as usize % 400;
            let query = random_letters(&mut next, qlen, 25);
            let cbs: Vec<i8> = (0..qlen).map(|_| (next() % 5) as i8 - 2).collect();
            let count = 1 + next() as usize % 16;
            let subjects: Vec<Vec<Letter>> = (0..count)
                .map(|lane| {
                    if lane % 4 == 1 {
                        query.clone()
                    } else {
                        let len = 5 + next() as usize % 400;
                        random_letters(&mut next, len, 25)
                    }
                })
                .collect();
            let targets: Vec<_> = subjects
                .iter()
                .enumerate()
                .map(|(lane, subject)| {
                    let begin = if lane % 4 == 1 {
                        -((next() % 20) as i32)
                    } else {
                        (next() % 41) as i32 - 20
                    };
                    TraceTarget {
                        subject,
                        d_begin: begin,
                        d_end: begin + 1 + (next() % 60) as i32,
                        matrix: (iteration % 3 == 1 && lane % 3 == 0).then_some(&strong),
                        matrix_scale: 1,
                    }
                })
                .collect();
            for (wide, limit) in [(false, 255), (true, 65535)] {
                let batch = if wide {
                    endpoint_batch_avx2_i16(&query, &targets, &matrix, &cbs, false, &mut scratch)
                } else {
                    endpoint_batch_avx2_i8(&query, &targets, &matrix, &cbs, false, &mut scratch)
                }
                .unwrap();
                for lane in 0..count {
                    let expected = oracle(&query, targets[lane], &matrix, &cbs);
                    let overflow = batch.overflow_mask & (1 << lane) != 0;
                    assert_eq!(overflow, expected.score >= limit, "it {iteration} lane {lane}");
                    if overflow {
                        saturated[wide as usize] += 1;
                    } else if expected.score == 0 {
                        assert_eq!(batch.endpoints[lane].score, 0);
                    } else {
                        assert_eq!(batch.endpoints[lane], expected, "it {iteration} lane {lane}");
                    }
                }
            }
        }
        assert!(saturated[0] > 10, "{saturated:?}");
    }

    /// The 128-bit (NEON / SSE4.1) kernels called directly, so that they are
    /// also exercised on AVX2 hosts where the dispatchers prefer the 256-bit
    /// kernels: the refilling and batched full-matrix kernels against the
    /// scalar saturating model (single-letter queries and subjects, gap
    /// penalties at the byte limit, mixed adjusted lanes, CBS, saturation),
    /// and the banded kernels against the public dispatcher (the AVX2
    /// kernel on AVX2 hosts, the same 128-bit kernel elsewhere) and the
    /// unbounded oracle on non-saturated lanes.
    /// BLOSUM62 as a custom matrix: custom matrices accept any gap penalty.
    fn custom_blosum62(gap_open: i32, gap_extend: i32) -> ScoreMatrix {
        let standard = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap();
        let letters = b"ARNDCQEGHILKMFPSTWYVBZX*";
        let index = |c: u8| {
            crate::basic::value::AMINO_ACID_ALPHABET
                .iter()
                .position(|&a| a == c)
                .unwrap() as Letter
        };
        let mut text = String::from("  ");
        for &c in letters {
            text.push_str(&format!(" {}", c as char));
        }
        text.push('\n');
        for &a in letters {
            text.push(a as char);
            for &b in letters {
                text.push_str(&format!(" {}", standard.score(index(a), index(b))));
            }
            text.push('\n');
        }
        ScoreMatrix::from_custom_str(&text, gap_open, gap_extend, 1, 10_000).unwrap()
    }

    #[test]
    fn pair_kernels_match_scalar_model_directly() {
        #[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
        return;
        #[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
        {
            if !pair::available() {
                return;
            }
            let matrices = [
                ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap(),
                // gap_open + gap_extend == i8::MAX: still fits the byte tier.
                custom_blosum62(120, 7),
                ScoreMatrix::new("PAM30", 9, 1, 0, 1, 10_000).unwrap(),
            ];
            let strong = TargetMatrix::new(
                (0..1024)
                    .map(|i| if i / 32 == i % 32 { 110 } else { -9 })
                    .collect(),
                -9,
                110,
            );
            let mut state = 0x5eed_0f_5e41_u64;
            let mut next = move || {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                (state >> 33) as u32
            };
            let mut scratch = EndpointScratch::default();
            let mut many = Vec::new();
            let mut saturated_seen = 0usize;
            for iteration in 0..90 {
                let matrix = &matrices[iteration % matrices.len()];
                let semi_global = iteration % 4 == 1;
                let qlen = if iteration % 9 == 0 {
                    1
                } else {
                    1 + next() as usize % 120
                };
                let query = random_letters(&mut next, qlen, 25);
                let cbs: Vec<i8> = if iteration % 2 == 0 {
                    Vec::new()
                } else {
                    (0..qlen).map(|_| (next() % 7) as i8 - 3).collect()
                };
                let count = 1 + next() as usize % 50;
                let subjects: Vec<Vec<Letter>> = (0..count)
                    .map(|lane| match lane % 13 {
                        3 => query.clone(),
                        7 => random_letters(&mut next, 1, 25),
                        8 => Vec::new(),
                        _ => {
                            let len = 1 + next() as usize % 200;
                            random_letters(&mut next, len, 25)
                        }
                    })
                    .collect();
                let targets: Vec<_> = subjects
                    .iter()
                    .enumerate()
                    .map(|(lane, subject)| TraceTarget {
                        subject,
                        d_begin: -(subject.len() as i32 - 1),
                        d_end: qlen as i32,
                        matrix: if iteration % 3 == 2 && lane % 5 == 1 {
                            Some(&strong)
                        } else {
                            None
                        },
                        matrix_scale: 1,
                    })
                    .collect();
                for wide in [false, true] {
                    let expected: Vec<_> = targets
                        .iter()
                        .map(|&target| full_model(&query, target, matrix, &cbs, semi_global, wide))
                        .collect();
                    for track in [true, false] {
                        // SAFETY: `pair::available()` was checked above.
                        unsafe {
                            pair::full_many(
                                &query, &targets, matrix, &cbs, semi_global, track, wide,
                                &mut scratch, &mut many,
                            )
                        };
                        for (index, &(got, saturated)) in many.iter().enumerate() {
                            let (mut want, want_saturated) = expected[index];
                            if !track {
                                want.query_end = 1;
                            }
                            if subjects[index].is_empty() {
                                want = Endpoint {
                                    score: 0,
                                    query_end: if track { 0 } else { 1 },
                                    subject_end: 0,
                                };
                            }
                            saturated_seen += saturated as usize;
                            assert_eq!(saturated, want_saturated, "it {iteration} wide {wide} #{index}");
                            if !saturated {
                                assert_eq!(got, want, "it {iteration} wide {wide} track {track} #{index}");
                            }
                        }
                        let lanes = if wide { 16 } else { 32 };
                        let live: Vec<_> = targets
                            .iter()
                            .copied()
                            .enumerate()
                            .filter(|(_, t)| !t.subject.is_empty())
                            .collect();
                        for chunk in live.chunks(lanes) {
                            let chunk_targets: Vec<_> = chunk.iter().map(|&(_, t)| t).collect();
                            // SAFETY: as above.
                            let batch = unsafe {
                                if wide {
                                    pair::full_i16(
                                        &query, &chunk_targets, matrix, &cbs, semi_global, track,
                                        &mut scratch,
                                    )
                                } else {
                                    pair::full_i8(
                                        &query, &chunk_targets, matrix, &cbs, semi_global, track,
                                        &mut scratch,
                                    )
                                }
                            };
                            for (lane, &(index, _)) in chunk.iter().enumerate() {
                                let (mut want, saturated) = expected[index];
                                assert_eq!(batch.overflow_mask & (1 << lane) != 0, saturated);
                                if !saturated {
                                    if !track {
                                        want.query_end = 1;
                                    }
                                    assert_eq!(batch.endpoints[lane], want, "batch it {iteration}");
                                }
                            }
                        }
                    }
                }

                // Banded: random diagonal windows.
                let banded: Vec<_> = subjects
                    .iter()
                    .filter(|subject| !subject.is_empty())
                    .take(16)
                    .map(|subject| {
                        let d_begin = -(next() as i32 % subject.len() as i32);
                        let width = 1 + next() as i32 % 40;
                        ordinary(subject, d_begin, (d_begin + width).min(qlen as i32).max(d_begin + 1))
                    })
                    .collect();
                if banded.is_empty() {
                    continue;
                }
                for wide in [false, true] {
                    let reference = if wide {
                        endpoint_batch_avx2_i16(&query, &banded, matrix, &cbs, semi_global, &mut scratch)
                    } else {
                        endpoint_batch_avx2_i8(&query, &banded, matrix, &cbs, semi_global, &mut scratch)
                    }
                    .unwrap();
                    // SAFETY: as above.
                    let got = unsafe {
                        if wide {
                            pair::banded_i16(&query, &banded, matrix, &cbs, semi_global, &mut scratch)
                        } else {
                            pair::banded_i8(&query, &banded, matrix, &cbs, semi_global, &mut scratch)
                        }
                    };
                    assert_eq!(got, reference, "banded it {iteration} wide {wide}");
                    if !semi_global {
                        for (lane, &target) in banded.iter().enumerate() {
                            if got.overflow_mask & (1 << lane) == 0 {
                                let want = oracle(&query, target, matrix, &cbs);
                                assert_eq!(got.endpoints[lane].score, want.score, "oracle it {iteration}");
                            }
                        }
                    }
                }
            }
            assert!(saturated_seen > 10, "{saturated_seen}");

            // Gap penalties beyond the byte tier: the dispatcher promotes every
            // target of bin 0 and the word tier still matches the model.
            let matrix = custom_blosum62(300, 2);
            let query = random_letters(&mut next, 90, 25);
            let subjects: Vec<_> = (0..40).map(|i| random_letters(&mut next, 1 + i * 3, 25)).collect();
            let targets: Vec<_> = subjects
                .iter()
                .map(|subject| ordinary(subject, -(subject.len() as i32 - 1), query.len() as i32))
                .collect();
            #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
            let refilling = !std::arch::is_x86_feature_detected!("avx2");
            #[cfg(target_arch = "aarch64")]
            let refilling = true;
            assert_eq!(
                endpoint_full_many(&query, &targets, &matrix, &[], false, 1, true, 0, &mut scratch, &mut many),
                refilling
            );
            if refilling {
                assert!(many.iter().all(|&(_, saturated)| saturated));
            }
            // SAFETY: as above.
            unsafe {
                pair::full_many(&query, &targets, &matrix, &[], false, true, true, &mut scratch, &mut many)
            };
            for (index, &target) in targets.iter().enumerate() {
                let (want, saturated) = full_model(&query, target, &matrix, &[], false, true);
                assert_eq!(many[index], (want, saturated));
            }
        }
    }

    /// Scalar per-lane model of upstream's batched banded score-only SWIPE
    /// (`banded_swipe.h` + `TargetIterator` + STRICT_BAND `RangePartition`):
    /// shared band geometry; a lane before its subject start is active with
    /// the SUPER_HARD_MASK letter and gets no extra gap penalty; after its
    /// subject ends it no longer updates its best score; the part mask is
    /// added to vgap (once per part), hgap and the substitution.
    ///
    /// Semi-global (round 9): every cell of a lane outside its subject or
    /// below its own band is held at zero (score and both gaps), and only
    /// columns inside its subject update its best score, so the lane scores
    /// as if it were alone in the batch.
    fn banded_model(
        query: &[Letter],
        targets: &[TraceTarget<'_>],
        matrix: &ScoreMatrix,
        cbs: &[i8],
        semi_global: bool,
        wide: bool,
    ) -> Vec<(Endpoint, bool)> {
        let g = geometry::<32>(query.len(), targets);
        let (low, high) = if wide {
            (i16::MIN as i32, i16::MAX as i32)
        } else {
            (i8::MIN as i32, i8::MAX as i32)
        };
        let sat = |v: i32| v.clamp(low, high);
        let wrap = |v: i32| if wide { v as i16 as i32 } else { v as i8 as i32 };
        let delta = if semi_global { 0 } else { low };
        let mut offsets: Vec<usize> = g.band_offset[..targets.len()].to_vec();
        offsets.sort_unstable();
        let mut part_begins = vec![0usize];
        for offset in offsets {
            let offset = offset.min(g.band);
            if offset > *part_begins.last().unwrap() && offset != g.band {
                part_begins.push(offset);
            }
        }
        let mut part_ends: Vec<usize> = part_begins[1..].to_vec();
        part_ends.push(g.band);
        targets
            .iter()
            .enumerate()
            .map(|(lane, target)| {
                let scale = if target.matrix.is_some() { target.matrix_scale.max(1) } else { 1 };
                let go_raw = (matrix.gap_open() + matrix.gap_extend()) * scale;
                let ge_raw = matrix.gap_extend() * scale;
                let mut overflow = !(0..=high).contains(&go_raw) || !(0..=high).contains(&ge_raw);
                let (go, ge) = (go_raw.clamp(0, high), ge_raw.clamp(0, high));
                let mut score_row = vec![delta; g.band];
                let mut hgap_row = vec![delta; g.band + 1];
                let (mut best, mut best_col, mut best_row) = (delta, 0usize, 0i32);
                for column in 0..g.columns {
                    let pos = g.subject_start[lane] + column as i32;
                    let active = pos < target.subject.len() as i32 && (!semi_global || pos >= 0);
                    let started = pos >= 0 && pos < target.subject.len() as i32;
                    let letter = if pos >= 0 && active {
                        (target.subject[pos as usize] & LETTER_MASK) as usize
                    } else {
                        SUPER_HARD_MASK_LETTER
                    };
                    let moving_i0 = g.i0 + column as i32;
                    let query_begin = moving_i0.max(0);
                    let query_end = (g.i1 + column as i32).min(query.len() as i32 - 1) + 1;
                    if query_begin >= query_end {
                        continue;
                    }
                    let active_begin = (query_begin - moving_i0) as usize;
                    let active_end = (query_end - moving_i0) as usize;
                    let mut vertical = delta;
                    let mut col_best = delta;
                    let mut row_counter = wrap(delta + active_begin as i32);
                    let mut row_max = delta;
                    for (&part_begin, &part_end) in part_begins.iter().zip(&part_ends) {
                        let row_begin = part_begin.max(active_begin);
                        let row_end = part_end.min(active_end);
                        if row_begin >= row_end {
                            continue;
                        }
                        let mask = if part_begin >= g.band_offset[lane] { 0 } else { low };
                        let hold_zero = semi_global && (!started || mask != 0);
                        vertical = sat(vertical + mask);
                        if hold_zero {
                            vertical = 0;
                        }
                        for row in row_begin..row_end {
                            let q = (moving_i0 + row as i32) as usize;
                            let ql = (query[q] & LETTER_MASK) as usize;
                            let profile = match target.matrix {
                                Some(adjusted) if active => adjusted.scores[letter * 32 + ql] as i32,
                                Some(_) => 0,
                                None if wide => matrix.matrix16()[ql * 32 + letter] as i32,
                                None => matrix.matrix8()[ql * 32 + letter] as i32,
                            };
                            let mut substitution = sat(profile + mask);
                            if target.matrix.is_none() && !cbs.is_empty() {
                                substitution = sat(substitution + cbs[q] as i32);
                            }
                            let diagonal = sat(score_row[row] + substitution);
                            let horizontal = sat(hgap_row[row + 1] + mask);
                            let mut score = diagonal.max(horizontal).max(vertical);
                            if hold_zero {
                                score = 0;
                            }
                            col_best = col_best.max(score);
                            if col_best == score {
                                row_max = row_counter;
                            }
                            row_counter = sat(row_counter + 1);
                            let opened = sat(score - go);
                            hgap_row[row] = sat(horizontal - ge).max(opened);
                            vertical = sat(vertical - ge).max(opened);
                            if hold_zero {
                                hgap_row[row] = 0;
                                vertical = 0;
                            }
                            score_row[row] = score;
                        }
                    }
                    if active && col_best > best {
                        best = col_best;
                        best_col = column;
                        best_row = row_max - delta;
                    }
                }
                overflow |= best == high;
                (
                    Endpoint {
                        score: best - delta,
                        query_end: g.i0 + best_col as i32 + best_row + 1,
                        subject_end: g.subject_start[lane] + best_col as i32 + 1,
                    },
                    overflow,
                )
            })
            .collect()
    }

    const SUPER_HARD_MASK_LETTER: usize = crate::basic::value::SUPER_HARD_MASK as usize;

    /// Every banded score-only implementation available on this host:
    /// the dispatcher (AVX2 kernels on AVX2 hosts), the 128-bit pair kernels
    /// (NEON / SSE4.1) called directly, and the portable-lane kernels.
    fn banded_kernels(
        query: &[Letter],
        targets: &[TraceTarget<'_>],
        matrix: &ScoreMatrix,
        cbs: &[i8],
        semi_global: bool,
        wide: bool,
        scratch: &mut EndpointScratch,
    ) -> Vec<(&'static str, EndpointBatch)> {
        let mut out = Vec::new();
        let dispatched = if wide {
            endpoint_batch_avx2_i16(query, targets, matrix, cbs, semi_global, scratch)
        } else {
            endpoint_batch_avx2_i8(query, targets, matrix, cbs, semi_global, scratch)
        };
        out.push(("dispatch", dispatched.expect("banded dispatcher declined")));
        #[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
        if pair::available() {
            // SAFETY: `pair::available()` was checked.
            let batch = unsafe {
                if wide {
                    pair::banded_i16(query, targets, matrix, cbs, semi_global, scratch)
                } else {
                    pair::banded_i8(query, targets, matrix, cbs, semi_global, scratch)
                }
            };
            out.push(("pair", batch));
        }
        let portable = if wide {
            pair::banded_portable_i16(query, targets, matrix, cbs, semi_global, scratch)
        } else {
            pair::banded_portable_i8(query, targets, matrix, cbs, semi_global, scratch)
        };
        out.push(("portable", portable));
        out
    }

    /// R8-RR-1: lanes that start later than others in the batch (and lanes
    /// that end earlier) follow upstream's `TargetIterator` semantics in
    /// every kernel, local and semi-global, with and without CBS and
    /// adjusted matrices.
    #[test]
    fn banded_kernels_match_batched_upstream_model_with_delayed_lanes() {
        let matrices = [
            ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap(),
            ScoreMatrix::new("PAM30", 9, 1, 0, 1, 10_000).unwrap(),
        ];
        let adjusted = TargetMatrix::new(
            (0..1024).map(|i| if i / 32 == i % 32 { 7 } else { -3 + (i % 5) as i8 }).collect(),
            -3,
            7,
        );
        let mut state = 0xbadd_e1a7_u64;
        let mut next = move || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) as u32
        };
        let mut scratch = EndpointScratch::default();
        let mut checked_delayed = 0usize;
        for iteration in 0..160 {
            let matrix = &matrices[iteration % 2];
            let semi_global = iteration % 3 != 0;
            let wide = iteration % 4 >= 2;
            let qlen = 5 + next() as usize % 110;
            let query = random_letters(&mut next, qlen, 25);
            let cbs: Vec<i8> = if iteration % 5 < 2 {
                (0..qlen).map(|_| (next() % 7) as i8 - 3).collect()
            } else {
                Vec::new()
            };
            let count = 1 + next() as usize % if wide { 16 } else { 32 };
            let subjects: Vec<Vec<Letter>> = (0..count)
                .map(|lane| {
                    if lane % 6 == 2 {
                        // A related subject so that scores reach the tier
                        // limits and alignments start at different columns.
                        let start = next() as usize % qlen;
                        let mut s = query[start..].to_vec();
                        for letter in s.iter_mut() {
                            if next() % 6 == 0 {
                                *letter = (next() % 25) as Letter;
                            }
                        }
                        if s.is_empty() {
                            s.push(0);
                        }
                        s
                    } else {
                        let len = 1 + next() as usize % 150;
                        random_letters(&mut next, len, 25)
                    }
                })
                .collect();
            let targets: Vec<_> = subjects
                .iter()
                .enumerate()
                .map(|(lane, subject)| {
                    let d_end = 1 + next() as i32 % (qlen as i32 + 20) - 10;
                    let width = 1 + next() as i32 % 60;
                    TraceTarget {
                        subject,
                        d_begin: d_end - width,
                        d_end,
                        matrix: if iteration % 7 == 3 && lane % 4 == 1 { Some(&adjusted) } else { None },
                        matrix_scale: 1,
                    }
                })
                .collect();
            let g = geometry::<32>(qlen, &targets);
            checked_delayed += g.subject_start[..count].iter().filter(|&&s| s < 0).count();
            let expected = banded_model(&query, &targets, matrix, &cbs, semi_global, wide);
            for (name, batch) in banded_kernels(&query, &targets, matrix, &cbs, semi_global, wide, &mut scratch) {
                for (lane, &(want, overflow)) in expected.iter().enumerate() {
                    assert_eq!(
                        batch.overflow_mask & (1 << lane) != 0,
                        overflow,
                        "{name} it {iteration} lane {lane} semi {semi_global} wide {wide}"
                    );
                    assert_eq!(
                        batch.endpoints[lane], want,
                        "{name} it {iteration} lane {lane} semi {semi_global} wide {wide}"
                    );
                }
            }
        }
        assert!(checked_delayed > 500, "{checked_delayed}");
    }

    /// R8-RR-1: a semi-global target scores the same alone and in a batch
    /// with targets whose diagonals end earlier (its lane then runs columns
    /// before its subject starts), for every kernel.  The target's best
    /// alignment starts at its first subject letter on the lowest diagonal
    /// of its band, a start the pre-start columns must leave open (the
    /// regression put the band's bottom cells at the lane minimum there).
    /// Since round 9 every cell before the subject start is held at zero
    /// (see `semi_global_kernels_score_targets_as_if_alone_and_agree` in
    /// swipe.rs for the general alone-vs-batch property).
    #[test]
    fn semi_global_target_scores_the_same_alone_and_in_a_batch() {
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap();
        let mut state = 0x0a1e_7e57_u64;
        let mut next = move || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) as u32
        };
        let mut scratch = EndpointScratch::default();
        for iteration in 0..40 {
            let wide = iteration % 2 == 1;
            let qlen = 70 + next() as usize % 60;
            let query: Vec<Letter> = (0..qlen).map(|_| (next() % 20) as Letter).collect();
            let d_end = 12 + (next() % 10) as i32;
            // The target under test: a near copy of the query from position
            // `d_end - 1` (short enough to stay inside the byte tier).
            let len = if wide { 30 + next() as usize % 10 } else { 8 + next() as usize % 6 };
            let start = d_end as usize - 1;
            let mut subject = query[start..start + len].to_vec();
            subject[len / 2] = (subject[len / 2] + 1) % 20;
            let others: Vec<Vec<Letter>> = (0..if wide { 15 } else { 31 })
                .map(|_| (0..20 + next() as usize % 80).map(|_| (next() % 20) as Letter).collect())
                .collect();
            let tested = TraceTarget {
                subject: &subject,
                d_begin: -3 - (next() % 5) as i32,
                d_end,
                matrix: None,
                matrix_scale: 1,
            };
            let mut batch = vec![tested];
            for other in &others {
                // Smaller d_end: these lanes start first, so the tested lane
                // runs `tested.d_end - d_end` columns before its subject.
                let d_end = -((next() % 15) as i32);
                batch.push(ordinary(other, d_end - 1 - (next() % 30) as i32, d_end));
            }
            let alone = banded_kernels(&query, &[tested], &matrix, &[], true, wide, &mut scratch);
            let together = banded_kernels(&query, &batch, &matrix, &[], true, wide, &mut scratch);
            let g = geometry::<32>(qlen, &batch);
            assert!(g.subject_start[0] < 0);
            for ((name, a), (_, b)) in alone.iter().zip(&together) {
                assert_eq!(a.overflow_mask & 1, b.overflow_mask & 1, "{name} it {iteration}");
                if a.overflow_mask & 1 == 0 {
                    assert_eq!(a.endpoints[0], b.endpoints[0], "{name} it {iteration} wide {wide}");
                    assert!(a.endpoints[0].score > 0);
                }
            }
        }
    }

    /// The pre-round-24 32-bit kernel, which visited every band row of every
    /// column and skipped those outside the query.
    fn endpoint_i32_full_band(
        query: &[Letter],
        target: TraceTarget<'_>,
        matrix: &ScoreMatrix,
        cbs: &[i8],
    ) -> Endpoint {
        let scale = if target.matrix.is_some() {
            target.matrix_scale.max(1)
        } else {
            1
        };
        let open = (matrix.gap_open() + matrix.gap_extend()) * scale;
        let extend = matrix.gap_extend() * scale;
        let neg = i32::MIN / 4;
        let band = target.d_end.saturating_sub(target.d_begin).max(0) as usize;
        let mut h = vec![0; band];
        let mut e = vec![neg; band + 1];
        let mut best = Endpoint::default();
        for (column, &sl) in target.subject.iter().enumerate() {
            let mut vertical = neg;
            let mut col_score = 0;
            let mut col_query_end = 0;
            for row in 0..band {
                let qpos = target.d_begin + column as i32 + row as i32;
                if qpos < 0 || qpos >= query.len() as i32 {
                    vertical = neg;
                    continue;
                }
                let qpos = qpos as usize;
                let ql = query[qpos];
                let subst = if let Some(adjusted) = target.matrix {
                    adjusted.scores[(sl & LETTER_MASK) as usize * 32 + (ql & LETTER_MASK) as usize]
                        as i32
                } else {
                    matrix.score(ql & LETTER_MASK, sl & LETTER_MASK)
                        + cbs.get(qpos).copied().unwrap_or(0) as i32
                };
                let score = (h[row] + subst).max(e[row + 1]).max(vertical).max(0);
                let opened = score - open;
                e[row] = (e[row + 1] - extend).max(opened);
                h[row] = score;
                vertical = (vertical - extend).max(opened);
                if score >= col_score {
                    col_score = score;
                    col_query_end = qpos as i32 + 1;
                }
            }
            if col_score > best.score {
                best = Endpoint {
                    score: col_score,
                    query_end: col_query_end,
                    subject_end: column as i32 + 1,
                };
            }
        }
        best
    }

    #[test]
    fn i32_tier_visits_only_query_rows_and_matches_full_band_kernel() {
        let matrices = [
            ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap(),
            ScoreMatrix::new("PAM30", 9, 1, 0, 1, 10_000).unwrap(),
        ];
        // Asymmetric, so a transposed lookup would be caught.
        let asymmetric = TargetMatrix::new(
            (0..1024).map(|i| ((i * 7) % 13) as i8 - 6).collect(),
            -6,
            6,
        );
        let mut state = 0x2545_f491_u64;
        let mut next = move || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) as u32
        };
        let mut scratch = EndpointScratch::default();
        for iteration in 0..200 {
            let matrix = &matrices[iteration % matrices.len()];
            let qlen = 1 + next() as usize % 260;
            let query = random_letters(&mut next, qlen, 25);
            let cbs: Vec<i8> = if iteration % 3 == 0 {
                Vec::new()
            } else {
                (0..qlen).map(|_| (next() % 9) as i8 - 4).collect()
            };
            let count = 1 + next() as usize % 8;
            let subjects: Vec<Vec<Letter>> = (0..count)
                .map(|lane| {
                    if lane % 3 == 1 {
                        query.clone()
                    } else {
                        let len = 1 + next() as usize % 300;
                        random_letters(&mut next, len, 25)
                    }
                })
                .collect();
            let targets: Vec<_> = subjects
                .iter()
                .enumerate()
                .map(|(lane, subject)| {
                    let slen = subject.len() as i32;
                    // Full-matrix band, or a random band that may extend
                    // past either end of the query or be empty.
                    let (d_begin, d_end) = if iteration % 2 == 0 {
                        (-(slen - 1), qlen as i32)
                    } else {
                        let d_begin = next() as i32 % 400 - 300;
                        (d_begin, d_begin + next() as i32 % 120)
                    };
                    TraceTarget {
                        subject,
                        d_begin,
                        d_end,
                        matrix: (iteration % 4 == 1 && lane % 2 == 0).then_some(&asymmetric),
                        matrix_scale: 1 + (iteration % 3) as i32,
                    }
                })
                .collect();
            let batch = endpoint_batch_i32(&query, &targets, matrix, &cbs, &mut scratch).unwrap();
            for (lane, &target) in targets.iter().enumerate() {
                assert_eq!(
                    batch.endpoints[lane],
                    endpoint_i32_full_band(&query, target, matrix, &cbs),
                    "iteration {iteration} lane {lane}"
                );
            }
        }
    }
}
