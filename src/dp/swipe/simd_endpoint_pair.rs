//! 128-bit (AArch64 NEON / x86 SSE4.1) versions of the trace-free SWIPE
//! endpoint kernels.
//!
//! These mirror the AVX2 kernels in the parent module operation for
//! operation: the same 32 byte / 16 word lane counts, the same saturating
//! recurrence, the same row-counter wrap and tie rules, and the same
//! overflow mask (a lane whose best score reached the lane maximum).  A
//! "vector" here is a pair of 128-bit registers so that one call processes
//! exactly the lane set the AVX2 kernel would, and promotion of saturated
//! lanes to the next tier happens for the same targets in the same order
//! (AUDIT_DECISIONS C-2).
//!
//! The kernels are generic over [`Vector`]; only the two vector types are
//! architecture specific.  On x86 the entry points carry
//! `#[target_feature(enable = "sse4.1")]` (they are `unsafe` and require
//! [`available`]), so the `#[inline(always)]` kernels and vector methods are
//! compiled with SSE4.1 inside them.

use super::{geometry, EndpointBatch, EndpointScratch, Endpoint, TraceTarget};
use crate::basic::value::{Letter, AMINO_ACID_COUNT, LETTER_MASK, SUPER_HARD_MASK};
use crate::stats::cbs::TargetMatrix;
use crate::stats::score_matrix::ScoreMatrix;

/// A target of the refilling kernels: its subject and optional
/// target-specific (CBS) matrix.
pub(super) type StreamTarget<'t> = (&'t [Letter], Option<&'t TargetMatrix>);
#[cfg(target_arch = "aarch64")]
use std::arch::aarch64 as arch;
#[cfg(target_arch = "x86")]
use std::arch::x86 as arch;
#[cfg(target_arch = "x86_64")]
use std::arch::x86_64 as arch;

pub(super) trait Lane: Copy + PartialOrd + PartialEq {
    const MIN: Self;
    const MAX: Self;
    const ZERO: Self;
    /// C++ narrowing conversion (wraps).
    fn wrap(value: i32) -> Self;
    fn widen(self) -> i32;
}

impl Lane for i8 {
    const MIN: Self = i8::MIN;
    const MAX: Self = i8::MAX;
    const ZERO: Self = 0;
    #[inline(always)]
    fn wrap(value: i32) -> Self {
        value as i8
    }
    #[inline(always)]
    fn widen(self) -> i32 {
        self as i32
    }
}

impl Lane for i16 {
    const MIN: Self = i16::MIN;
    const MAX: Self = i16::MAX;
    const ZERO: Self = 0;
    #[inline(always)]
    fn wrap(value: i32) -> Self {
        value as i16
    }
    #[inline(always)]
    fn widen(self) -> i32 {
        self as i32
    }
}

/// Two NEON registers holding 32 signed byte lanes.
#[cfg(target_arch = "aarch64")]
#[derive(Clone, Copy)]
#[repr(C)]
pub(super) struct V8(arch::int8x16_t, arch::int8x16_t);

/// Two NEON registers holding 16 signed word lanes.
#[cfg(target_arch = "aarch64")]
#[derive(Clone, Copy)]
#[repr(C)]
pub(super) struct V16(arch::int16x8_t, arch::int16x8_t);

/// Two SSE registers holding 32 signed byte lanes.
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[derive(Clone, Copy)]
#[repr(C)]
pub(super) struct V8(arch::__m128i, arch::__m128i);

/// Two SSE registers holding 16 signed word lanes.
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[derive(Clone, Copy)]
#[repr(C)]
pub(super) struct V16(arch::__m128i, arch::__m128i);

pub(super) trait Vector: Copy {
    type L: Lane;
    const LANES: usize;
    fn splat(value: Self::L) -> Self;
    /// Loads the first `LANES` entries.
    fn load(values: &[Self::L; 32]) -> Self;
    fn store(self, out: &mut [Self::L; 32]);
    fn adds(self, other: Self) -> Self;
    fn subs(self, other: Self) -> Self;
    fn max(self, other: Self) -> Self;
    fn and(self, other: Self) -> Self;
    /// `blendv(current, value, cmpeq(a, b))`.
    fn select_eq(current: Self, value: Self, a: Self, b: Self) -> Self;
    fn rows(scratch: &mut EndpointScratch) -> (&mut Vec<Self>, &mut Vec<Self>);
    /// Overwrites one lane in place.
    #[inline(always)]
    fn set_lane(&mut self, lane: usize, value: Self::L) {
        // Once per refilled lane, not per cell.
        assert!(lane < Self::LANES);
        // SAFETY: every implementor is a `repr(C)` type holding exactly
        // `LANES` contiguous `L` values (a pair of 128-bit registers, one
        // register, or an array), and `lane < LANES`.
        unsafe { *(self as *mut Self as *mut Self::L).add(lane) = value }
    }
    /// Standard-matrix profile, built exactly as the AVX2 pshufb profile.
    fn standard_profile(matrix: &ScoreMatrix, subject: &[u8; 32]) -> [Self; 32];
    /// Standard-matrix entry used by the gathered (mixed adjusted) profile.
    fn standard_entry(matrix: &ScoreMatrix, query_letter: usize, subject_letter: usize) -> Self::L;
    fn from_i8(value: i8) -> Self::L;
}

// SAFETY (all intrinsic calls below): NEON is a mandatory AArch64 feature;
// pointer loads/stores stay inside the fixed-size arrays they are taken from.
#[cfg(target_arch = "aarch64")]
#[allow(unused_unsafe)]
impl Vector for V8 {
    type L = i8;
    const LANES: usize = 32;
    #[inline(always)]
    fn splat(value: i8) -> Self {
        unsafe {
            let v = arch::vdupq_n_s8(value);
            V8(v, v)
        }
    }
    #[inline(always)]
    fn load(values: &[i8; 32]) -> Self {
        unsafe {
            V8(
                arch::vld1q_s8(values.as_ptr()),
                arch::vld1q_s8(values.as_ptr().add(16)),
            )
        }
    }
    #[inline(always)]
    fn store(self, out: &mut [i8; 32]) {
        unsafe {
            arch::vst1q_s8(out.as_mut_ptr(), self.0);
            arch::vst1q_s8(out.as_mut_ptr().add(16), self.1);
        }
    }
    #[inline(always)]
    fn adds(self, o: Self) -> Self {
        unsafe { V8(arch::vqaddq_s8(self.0, o.0), arch::vqaddq_s8(self.1, o.1)) }
    }
    #[inline(always)]
    fn subs(self, o: Self) -> Self {
        unsafe { V8(arch::vqsubq_s8(self.0, o.0), arch::vqsubq_s8(self.1, o.1)) }
    }
    #[inline(always)]
    fn max(self, o: Self) -> Self {
        unsafe { V8(arch::vmaxq_s8(self.0, o.0), arch::vmaxq_s8(self.1, o.1)) }
    }
    #[inline(always)]
    fn and(self, o: Self) -> Self {
        unsafe { V8(arch::vandq_s8(self.0, o.0), arch::vandq_s8(self.1, o.1)) }
    }
    #[inline(always)]
    fn select_eq(current: Self, value: Self, a: Self, b: Self) -> Self {
        unsafe {
            V8(
                arch::vbslq_s8(arch::vceqq_s8(a.0, b.0), value.0, current.0),
                arch::vbslq_s8(arch::vceqq_s8(a.1, b.1), value.1, current.1),
            )
        }
    }
    #[inline(always)]
    fn rows(scratch: &mut EndpointScratch) -> (&mut Vec<Self>, &mut Vec<Self>) {
        (&mut scratch.pair_score8, &mut scratch.pair_hgap8)
    }
    #[inline(always)]
    fn standard_profile(matrix: &ScoreMatrix, subject: &[u8; 32]) -> [Self; 32] {
        // `_mm256_shuffle_epi8(low|high)` selects low[ql][s & 15] when bit 4
        // of the subject letter is clear and high[ql][s & 15] otherwise; a
        // two-register table lookup over (low row, high row) is the same.
        let low = matrix.matrix8_low();
        let high = matrix.matrix8_high();
        let mut profile = [Self::splat(0); 32];
        unsafe {
            let idx0 = arch::vld1q_u8(subject.as_ptr());
            let idx1 = arch::vld1q_u8(subject.as_ptr().add(16));
            for (ql, slot) in profile[..AMINO_ACID_COUNT].iter_mut().enumerate() {
                let table = arch::int8x16x2_t(
                    arch::vld1q_s8(low.as_ptr().add(ql * 32)),
                    arch::vld1q_s8(high.as_ptr().add(ql * 32)),
                );
                *slot = V8(
                    arch::vqtbl2q_s8(table, idx0),
                    arch::vqtbl2q_s8(table, idx1),
                );
            }
        }
        profile
    }
    #[inline(always)]
    fn standard_entry(matrix: &ScoreMatrix, ql: usize, sl: usize) -> i8 {
        matrix.matrix8()[ql * 32 + sl]
    }
    #[inline(always)]
    fn from_i8(value: i8) -> i8 {
        value
    }
}

#[cfg(target_arch = "aarch64")]
#[allow(unused_unsafe)]
impl Vector for V16 {
    type L = i16;
    const LANES: usize = 16;
    #[inline(always)]
    fn splat(value: i16) -> Self {
        unsafe {
            let v = arch::vdupq_n_s16(value);
            V16(v, v)
        }
    }
    #[inline(always)]
    fn load(values: &[i16; 32]) -> Self {
        unsafe {
            V16(
                arch::vld1q_s16(values.as_ptr()),
                arch::vld1q_s16(values.as_ptr().add(8)),
            )
        }
    }
    #[inline(always)]
    fn store(self, out: &mut [i16; 32]) {
        unsafe {
            arch::vst1q_s16(out.as_mut_ptr(), self.0);
            arch::vst1q_s16(out.as_mut_ptr().add(8), self.1);
        }
    }
    #[inline(always)]
    fn adds(self, o: Self) -> Self {
        unsafe { V16(arch::vqaddq_s16(self.0, o.0), arch::vqaddq_s16(self.1, o.1)) }
    }
    #[inline(always)]
    fn subs(self, o: Self) -> Self {
        unsafe { V16(arch::vqsubq_s16(self.0, o.0), arch::vqsubq_s16(self.1, o.1)) }
    }
    #[inline(always)]
    fn max(self, o: Self) -> Self {
        unsafe { V16(arch::vmaxq_s16(self.0, o.0), arch::vmaxq_s16(self.1, o.1)) }
    }
    #[inline(always)]
    fn and(self, o: Self) -> Self {
        unsafe { V16(arch::vandq_s16(self.0, o.0), arch::vandq_s16(self.1, o.1)) }
    }
    #[inline(always)]
    fn select_eq(current: Self, value: Self, a: Self, b: Self) -> Self {
        unsafe {
            V16(
                arch::vbslq_s16(arch::vceqq_s16(a.0, b.0), value.0, current.0),
                arch::vbslq_s16(arch::vceqq_s16(a.1, b.1), value.1, current.1),
            )
        }
    }
    #[inline(always)]
    fn rows(scratch: &mut EndpointScratch) -> (&mut Vec<Self>, &mut Vec<Self>) {
        (&mut scratch.pair_score16, &mut scratch.pair_hgap16)
    }
    #[inline(always)]
    fn standard_profile(matrix: &ScoreMatrix, subject: &[u8; 32]) -> [Self; 32] {
        // AVX2: pshufb over the biased unsigned tables, keep the low byte of
        // each word, then `subs_epi16(unsigned, bias)`.
        let low = matrix.matrix8u_low();
        let high = matrix.matrix8u_high();
        let mut profile = [Self::splat(0); 32];
        unsafe {
            let bias = arch::vdupq_n_s16(matrix.bias() as i16);
            let idx = arch::vld1q_u8(subject.as_ptr());
            for (ql, slot) in profile[..AMINO_ACID_COUNT].iter_mut().enumerate() {
                let table = arch::int8x16x2_t(
                    arch::vld1q_s8(low.as_ptr().add(ql * 32)),
                    arch::vld1q_s8(high.as_ptr().add(ql * 32)),
                );
                let unsigned = arch::vreinterpretq_u8_s8(arch::vqtbl2q_s8(table, idx));
                let lo = arch::vreinterpretq_s16_u16(arch::vmovl_u8(arch::vget_low_u8(unsigned)));
                let hi = arch::vreinterpretq_s16_u16(arch::vmovl_high_u8(unsigned));
                *slot = V16(arch::vqsubq_s16(lo, bias), arch::vqsubq_s16(hi, bias));
            }
        }
        profile
    }
    #[inline(always)]
    fn standard_entry(matrix: &ScoreMatrix, ql: usize, sl: usize) -> i16 {
        matrix.matrix16()[ql * 32 + sl]
    }
    #[inline(always)]
    fn from_i8(value: i8) -> i16 {
        value as i16
    }
}

/// SSE `pshufb` profile indices for subject letters `s` (< 32): the low-table
/// index selects `low[s & 15]` when bit 4 is clear and the high-table index
/// `high[s & 15]` when it is set (bit 7 zeroes the other lookup), exactly as
/// the AVX2 `standard_profile_i8` builds them.
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[inline(always)]
unsafe fn sse_profile_indices(subject: arch::__m128i) -> (arch::__m128i, arch::__m128i) {
    let high_mask = arch::_mm_slli_epi16(arch::_mm_and_si128(subject, arch::_mm_set1_epi8(16)), 3);
    let low_index = arch::_mm_or_si128(subject, high_mask);
    let high_index = arch::_mm_or_si128(
        subject,
        arch::_mm_xor_si128(high_mask, arch::_mm_set1_epi8(i8::MIN)),
    );
    (low_index, high_index)
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[inline(always)]
unsafe fn sse_lookup(
    low: arch::__m128i,
    high: arch::__m128i,
    (low_index, high_index): (arch::__m128i, arch::__m128i),
) -> arch::__m128i {
    arch::_mm_or_si128(
        arch::_mm_shuffle_epi8(low, low_index),
        arch::_mm_shuffle_epi8(high, high_index),
    )
}

// SAFETY (all intrinsic calls below): the methods are only reached from the
// `#[target_feature(enable = "sse4.1")]` entry points, which require
// `available()`; pointer loads/stores stay inside the fixed-size arrays they
// are taken from.
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
impl Vector for V8 {
    type L = i8;
    const LANES: usize = 32;
    #[inline(always)]
    fn splat(value: i8) -> Self {
        unsafe {
            let v = arch::_mm_set1_epi8(value);
            V8(v, v)
        }
    }
    #[inline(always)]
    fn load(values: &[i8; 32]) -> Self {
        unsafe {
            V8(
                arch::_mm_loadu_si128(values.as_ptr().cast()),
                arch::_mm_loadu_si128(values.as_ptr().add(16).cast()),
            )
        }
    }
    #[inline(always)]
    fn store(self, out: &mut [i8; 32]) {
        unsafe {
            arch::_mm_storeu_si128(out.as_mut_ptr().cast(), self.0);
            arch::_mm_storeu_si128(out.as_mut_ptr().add(16).cast(), self.1);
        }
    }
    #[inline(always)]
    fn adds(self, o: Self) -> Self {
        unsafe { V8(arch::_mm_adds_epi8(self.0, o.0), arch::_mm_adds_epi8(self.1, o.1)) }
    }
    #[inline(always)]
    fn subs(self, o: Self) -> Self {
        unsafe { V8(arch::_mm_subs_epi8(self.0, o.0), arch::_mm_subs_epi8(self.1, o.1)) }
    }
    #[inline(always)]
    fn max(self, o: Self) -> Self {
        unsafe { V8(arch::_mm_max_epi8(self.0, o.0), arch::_mm_max_epi8(self.1, o.1)) }
    }
    #[inline(always)]
    fn and(self, o: Self) -> Self {
        unsafe { V8(arch::_mm_and_si128(self.0, o.0), arch::_mm_and_si128(self.1, o.1)) }
    }
    #[inline(always)]
    fn select_eq(current: Self, value: Self, a: Self, b: Self) -> Self {
        unsafe {
            V8(
                arch::_mm_blendv_epi8(current.0, value.0, arch::_mm_cmpeq_epi8(a.0, b.0)),
                arch::_mm_blendv_epi8(current.1, value.1, arch::_mm_cmpeq_epi8(a.1, b.1)),
            )
        }
    }
    #[inline(always)]
    fn rows(scratch: &mut EndpointScratch) -> (&mut Vec<Self>, &mut Vec<Self>) {
        (&mut scratch.pair_score8, &mut scratch.pair_hgap8)
    }
    #[inline(always)]
    fn standard_profile(matrix: &ScoreMatrix, subject: &[u8; 32]) -> [Self; 32] {
        let low = matrix.matrix8_low();
        let high = matrix.matrix8_high();
        let mut profile = [Self::splat(0); 32];
        unsafe {
            let idx0 = sse_profile_indices(arch::_mm_loadu_si128(subject.as_ptr().cast()));
            let idx1 = sse_profile_indices(arch::_mm_loadu_si128(subject.as_ptr().add(16).cast()));
            for (ql, slot) in profile[..AMINO_ACID_COUNT].iter_mut().enumerate() {
                let lo = arch::_mm_loadu_si128(low.as_ptr().add(ql * 32).cast());
                let hi = arch::_mm_loadu_si128(high.as_ptr().add(ql * 32).cast());
                *slot = V8(sse_lookup(lo, hi, idx0), sse_lookup(lo, hi, idx1));
            }
        }
        profile
    }
    #[inline(always)]
    fn standard_entry(matrix: &ScoreMatrix, ql: usize, sl: usize) -> i8 {
        matrix.matrix8()[ql * 32 + sl]
    }
    #[inline(always)]
    fn from_i8(value: i8) -> i8 {
        value
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
impl Vector for V16 {
    type L = i16;
    const LANES: usize = 16;
    #[inline(always)]
    fn splat(value: i16) -> Self {
        unsafe {
            let v = arch::_mm_set1_epi16(value);
            V16(v, v)
        }
    }
    #[inline(always)]
    fn load(values: &[i16; 32]) -> Self {
        unsafe {
            V16(
                arch::_mm_loadu_si128(values.as_ptr().cast()),
                arch::_mm_loadu_si128(values.as_ptr().add(8).cast()),
            )
        }
    }
    #[inline(always)]
    fn store(self, out: &mut [i16; 32]) {
        unsafe {
            arch::_mm_storeu_si128(out.as_mut_ptr().cast(), self.0);
            arch::_mm_storeu_si128(out.as_mut_ptr().add(8).cast(), self.1);
        }
    }
    #[inline(always)]
    fn adds(self, o: Self) -> Self {
        unsafe { V16(arch::_mm_adds_epi16(self.0, o.0), arch::_mm_adds_epi16(self.1, o.1)) }
    }
    #[inline(always)]
    fn subs(self, o: Self) -> Self {
        unsafe { V16(arch::_mm_subs_epi16(self.0, o.0), arch::_mm_subs_epi16(self.1, o.1)) }
    }
    #[inline(always)]
    fn max(self, o: Self) -> Self {
        unsafe { V16(arch::_mm_max_epi16(self.0, o.0), arch::_mm_max_epi16(self.1, o.1)) }
    }
    #[inline(always)]
    fn and(self, o: Self) -> Self {
        unsafe { V16(arch::_mm_and_si128(self.0, o.0), arch::_mm_and_si128(self.1, o.1)) }
    }
    #[inline(always)]
    fn select_eq(current: Self, value: Self, a: Self, b: Self) -> Self {
        // Word compares give whole-word masks, so the byte blend selects
        // whole words.
        unsafe {
            V16(
                arch::_mm_blendv_epi8(current.0, value.0, arch::_mm_cmpeq_epi16(a.0, b.0)),
                arch::_mm_blendv_epi8(current.1, value.1, arch::_mm_cmpeq_epi16(a.1, b.1)),
            )
        }
    }
    #[inline(always)]
    fn rows(scratch: &mut EndpointScratch) -> (&mut Vec<Self>, &mut Vec<Self>) {
        (&mut scratch.pair_score16, &mut scratch.pair_hgap16)
    }
    #[inline(always)]
    fn standard_profile(matrix: &ScoreMatrix, subject: &[u8; 32]) -> [Self; 32] {
        // AVX2: pshufb over the biased unsigned tables, keep the low byte of
        // each word, then `subs_epi16(unsigned, bias)`.
        let low = matrix.matrix8u_low();
        let high = matrix.matrix8u_high();
        let mut profile = [Self::splat(0); 32];
        unsafe {
            let bias = arch::_mm_set1_epi16(matrix.bias() as i16);
            let idx = sse_profile_indices(arch::_mm_loadu_si128(subject.as_ptr().cast()));
            for (ql, slot) in profile[..AMINO_ACID_COUNT].iter_mut().enumerate() {
                let lo = arch::_mm_loadu_si128(low.as_ptr().add(ql * 32).cast());
                let hi = arch::_mm_loadu_si128(high.as_ptr().add(ql * 32).cast());
                let unsigned = sse_lookup(lo, hi, idx);
                let words_lo = arch::_mm_cvtepu8_epi16(unsigned);
                let words_hi = arch::_mm_cvtepu8_epi16(arch::_mm_srli_si128(unsigned, 8));
                *slot = V16(
                    arch::_mm_subs_epi16(words_lo, bias),
                    arch::_mm_subs_epi16(words_hi, bias),
                );
            }
        }
        profile
    }
    #[inline(always)]
    fn standard_entry(matrix: &ScoreMatrix, ql: usize, sl: usize) -> i16 {
        matrix.matrix16()[ql * 32 + sl]
    }
    #[inline(always)]
    fn from_i8(value: i8) -> i16 {
        value as i16
    }
}

/// One 128-bit register holding 16 signed byte lanes: [`V8`] for batches of
/// at most 16 targets. Lanes are independent, so a batch gives the same
/// per-target results in either width; only the batch composition (chosen by
/// the caller in AVX2-sized chunks, C-2) matters.
#[cfg(target_arch = "aarch64")]
#[derive(Clone, Copy)]
#[repr(C)]
pub(super) struct H8(arch::int8x16_t);

/// One 128-bit register holding 8 signed word lanes: [`V16`] for batches of
/// at most 8 targets.
#[cfg(target_arch = "aarch64")]
#[derive(Clone, Copy)]
#[repr(C)]
pub(super) struct H16(arch::int16x8_t);

/// One SSE register holding 16 signed byte lanes (see the NEON `H8`).
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[derive(Clone, Copy)]
#[repr(C)]
pub(super) struct H8(arch::__m128i);

/// One SSE register holding 8 signed word lanes (see the NEON `H16`).
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[derive(Clone, Copy)]
#[repr(C)]
pub(super) struct H16(arch::__m128i);

// SAFETY (all intrinsic calls below): NEON is a mandatory AArch64 feature;
// pointer loads/stores stay inside the fixed-size arrays they are taken from
// (16 bytes from offset 0 of a 32-entry array).
#[cfg(target_arch = "aarch64")]
#[allow(unused_unsafe)]
impl Vector for H8 {
    type L = i8;
    const LANES: usize = 16;
    #[inline(always)]
    fn splat(value: i8) -> Self {
        unsafe { H8(arch::vdupq_n_s8(value)) }
    }
    #[inline(always)]
    fn load(values: &[i8; 32]) -> Self {
        unsafe { H8(arch::vld1q_s8(values.as_ptr())) }
    }
    #[inline(always)]
    fn store(self, out: &mut [i8; 32]) {
        unsafe { arch::vst1q_s8(out.as_mut_ptr(), self.0) }
    }
    #[inline(always)]
    fn adds(self, o: Self) -> Self {
        unsafe { H8(arch::vqaddq_s8(self.0, o.0)) }
    }
    #[inline(always)]
    fn subs(self, o: Self) -> Self {
        unsafe { H8(arch::vqsubq_s8(self.0, o.0)) }
    }
    #[inline(always)]
    fn max(self, o: Self) -> Self {
        unsafe { H8(arch::vmaxq_s8(self.0, o.0)) }
    }
    #[inline(always)]
    fn and(self, o: Self) -> Self {
        unsafe { H8(arch::vandq_s8(self.0, o.0)) }
    }
    #[inline(always)]
    fn select_eq(current: Self, value: Self, a: Self, b: Self) -> Self {
        unsafe { H8(arch::vbslq_s8(arch::vceqq_s8(a.0, b.0), value.0, current.0)) }
    }
    #[inline(always)]
    fn rows(scratch: &mut EndpointScratch) -> (&mut Vec<Self>, &mut Vec<Self>) {
        (&mut scratch.half_score8, &mut scratch.half_hgap8)
    }
    #[inline(always)]
    fn standard_profile(matrix: &ScoreMatrix, subject: &[u8; 32]) -> [Self; 32] {
        // The first register of the `V8` profile.
        let low = matrix.matrix8_low();
        let high = matrix.matrix8_high();
        let mut profile = [Self::splat(0); 32];
        unsafe {
            let idx = arch::vld1q_u8(subject.as_ptr());
            for (ql, slot) in profile[..AMINO_ACID_COUNT].iter_mut().enumerate() {
                let table = arch::int8x16x2_t(
                    arch::vld1q_s8(low.as_ptr().add(ql * 32)),
                    arch::vld1q_s8(high.as_ptr().add(ql * 32)),
                );
                *slot = H8(arch::vqtbl2q_s8(table, idx));
            }
        }
        profile
    }
    #[inline(always)]
    fn standard_entry(matrix: &ScoreMatrix, ql: usize, sl: usize) -> i8 {
        matrix.matrix8()[ql * 32 + sl]
    }
    #[inline(always)]
    fn from_i8(value: i8) -> i8 {
        value
    }
}

#[cfg(target_arch = "aarch64")]
#[allow(unused_unsafe)]
impl Vector for H16 {
    type L = i16;
    const LANES: usize = 8;
    #[inline(always)]
    fn splat(value: i16) -> Self {
        unsafe { H16(arch::vdupq_n_s16(value)) }
    }
    #[inline(always)]
    fn load(values: &[i16; 32]) -> Self {
        unsafe { H16(arch::vld1q_s16(values.as_ptr())) }
    }
    #[inline(always)]
    fn store(self, out: &mut [i16; 32]) {
        unsafe { arch::vst1q_s16(out.as_mut_ptr(), self.0) }
    }
    #[inline(always)]
    fn adds(self, o: Self) -> Self {
        unsafe { H16(arch::vqaddq_s16(self.0, o.0)) }
    }
    #[inline(always)]
    fn subs(self, o: Self) -> Self {
        unsafe { H16(arch::vqsubq_s16(self.0, o.0)) }
    }
    #[inline(always)]
    fn max(self, o: Self) -> Self {
        unsafe { H16(arch::vmaxq_s16(self.0, o.0)) }
    }
    #[inline(always)]
    fn and(self, o: Self) -> Self {
        unsafe { H16(arch::vandq_s16(self.0, o.0)) }
    }
    #[inline(always)]
    fn select_eq(current: Self, value: Self, a: Self, b: Self) -> Self {
        unsafe { H16(arch::vbslq_s16(arch::vceqq_s16(a.0, b.0), value.0, current.0)) }
    }
    #[inline(always)]
    fn rows(scratch: &mut EndpointScratch) -> (&mut Vec<Self>, &mut Vec<Self>) {
        (&mut scratch.half_score16, &mut scratch.half_hgap16)
    }
    #[inline(always)]
    fn standard_profile(matrix: &ScoreMatrix, subject: &[u8; 32]) -> [Self; 32] {
        // The first register of the `V16` profile.
        let low = matrix.matrix8u_low();
        let high = matrix.matrix8u_high();
        let mut profile = [Self::splat(0); 32];
        unsafe {
            let bias = arch::vdupq_n_s16(matrix.bias() as i16);
            let idx = arch::vld1q_u8(subject.as_ptr());
            for (ql, slot) in profile[..AMINO_ACID_COUNT].iter_mut().enumerate() {
                let table = arch::int8x16x2_t(
                    arch::vld1q_s8(low.as_ptr().add(ql * 32)),
                    arch::vld1q_s8(high.as_ptr().add(ql * 32)),
                );
                let unsigned = arch::vreinterpretq_u8_s8(arch::vqtbl2q_s8(table, idx));
                let lo = arch::vreinterpretq_s16_u16(arch::vmovl_u8(arch::vget_low_u8(unsigned)));
                *slot = H16(arch::vqsubq_s16(lo, bias));
            }
        }
        profile
    }
    #[inline(always)]
    fn standard_entry(matrix: &ScoreMatrix, ql: usize, sl: usize) -> i16 {
        matrix.matrix16()[ql * 32 + sl]
    }
    #[inline(always)]
    fn from_i8(value: i8) -> i16 {
        value as i16
    }
}

// SAFETY (all intrinsic calls below): as for `V8`/`V16` on x86, only reached
// from the `sse4.1` entry points; loads/stores take 16 bytes from offset 0
// of 32-entry arrays.
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
impl Vector for H8 {
    type L = i8;
    const LANES: usize = 16;
    #[inline(always)]
    fn splat(value: i8) -> Self {
        unsafe { H8(arch::_mm_set1_epi8(value)) }
    }
    #[inline(always)]
    fn load(values: &[i8; 32]) -> Self {
        unsafe { H8(arch::_mm_loadu_si128(values.as_ptr().cast())) }
    }
    #[inline(always)]
    fn store(self, out: &mut [i8; 32]) {
        unsafe { arch::_mm_storeu_si128(out.as_mut_ptr().cast(), self.0) }
    }
    #[inline(always)]
    fn adds(self, o: Self) -> Self {
        unsafe { H8(arch::_mm_adds_epi8(self.0, o.0)) }
    }
    #[inline(always)]
    fn subs(self, o: Self) -> Self {
        unsafe { H8(arch::_mm_subs_epi8(self.0, o.0)) }
    }
    #[inline(always)]
    fn max(self, o: Self) -> Self {
        unsafe { H8(arch::_mm_max_epi8(self.0, o.0)) }
    }
    #[inline(always)]
    fn and(self, o: Self) -> Self {
        unsafe { H8(arch::_mm_and_si128(self.0, o.0)) }
    }
    #[inline(always)]
    fn select_eq(current: Self, value: Self, a: Self, b: Self) -> Self {
        unsafe { H8(arch::_mm_blendv_epi8(current.0, value.0, arch::_mm_cmpeq_epi8(a.0, b.0))) }
    }
    #[inline(always)]
    fn rows(scratch: &mut EndpointScratch) -> (&mut Vec<Self>, &mut Vec<Self>) {
        (&mut scratch.half_score8, &mut scratch.half_hgap8)
    }
    #[inline(always)]
    fn standard_profile(matrix: &ScoreMatrix, subject: &[u8; 32]) -> [Self; 32] {
        let low = matrix.matrix8_low();
        let high = matrix.matrix8_high();
        let mut profile = [Self::splat(0); 32];
        unsafe {
            let idx = sse_profile_indices(arch::_mm_loadu_si128(subject.as_ptr().cast()));
            for (ql, slot) in profile[..AMINO_ACID_COUNT].iter_mut().enumerate() {
                let lo = arch::_mm_loadu_si128(low.as_ptr().add(ql * 32).cast());
                let hi = arch::_mm_loadu_si128(high.as_ptr().add(ql * 32).cast());
                *slot = H8(sse_lookup(lo, hi, idx));
            }
        }
        profile
    }
    #[inline(always)]
    fn standard_entry(matrix: &ScoreMatrix, ql: usize, sl: usize) -> i8 {
        matrix.matrix8()[ql * 32 + sl]
    }
    #[inline(always)]
    fn from_i8(value: i8) -> i8 {
        value
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
impl Vector for H16 {
    type L = i16;
    const LANES: usize = 8;
    #[inline(always)]
    fn splat(value: i16) -> Self {
        unsafe { H16(arch::_mm_set1_epi16(value)) }
    }
    #[inline(always)]
    fn load(values: &[i16; 32]) -> Self {
        unsafe { H16(arch::_mm_loadu_si128(values.as_ptr().cast())) }
    }
    #[inline(always)]
    fn store(self, out: &mut [i16; 32]) {
        unsafe { arch::_mm_storeu_si128(out.as_mut_ptr().cast(), self.0) }
    }
    #[inline(always)]
    fn adds(self, o: Self) -> Self {
        unsafe { H16(arch::_mm_adds_epi16(self.0, o.0)) }
    }
    #[inline(always)]
    fn subs(self, o: Self) -> Self {
        unsafe { H16(arch::_mm_subs_epi16(self.0, o.0)) }
    }
    #[inline(always)]
    fn max(self, o: Self) -> Self {
        unsafe { H16(arch::_mm_max_epi16(self.0, o.0)) }
    }
    #[inline(always)]
    fn and(self, o: Self) -> Self {
        unsafe { H16(arch::_mm_and_si128(self.0, o.0)) }
    }
    #[inline(always)]
    fn select_eq(current: Self, value: Self, a: Self, b: Self) -> Self {
        unsafe { H16(arch::_mm_blendv_epi8(current.0, value.0, arch::_mm_cmpeq_epi16(a.0, b.0))) }
    }
    #[inline(always)]
    fn rows(scratch: &mut EndpointScratch) -> (&mut Vec<Self>, &mut Vec<Self>) {
        (&mut scratch.half_score16, &mut scratch.half_hgap16)
    }
    #[inline(always)]
    fn standard_profile(matrix: &ScoreMatrix, subject: &[u8; 32]) -> [Self; 32] {
        let low = matrix.matrix8u_low();
        let high = matrix.matrix8u_high();
        let mut profile = [Self::splat(0); 32];
        unsafe {
            let bias = arch::_mm_set1_epi16(matrix.bias() as i16);
            let idx = sse_profile_indices(arch::_mm_loadu_si128(subject.as_ptr().cast()));
            for (ql, slot) in profile[..AMINO_ACID_COUNT].iter_mut().enumerate() {
                let lo = arch::_mm_loadu_si128(low.as_ptr().add(ql * 32).cast());
                let hi = arch::_mm_loadu_si128(high.as_ptr().add(ql * 32).cast());
                let words = arch::_mm_cvtepu8_epi16(sse_lookup(lo, hi, idx));
                *slot = H16(arch::_mm_subs_epi16(words, bias));
            }
        }
        profile
    }
    #[inline(always)]
    fn standard_entry(matrix: &ScoreMatrix, ql: usize, sl: usize) -> i16 {
        matrix.matrix16()[ql * 32 + sl]
    }
    #[inline(always)]
    fn from_i8(value: i8) -> i16 {
        value as i16
    }
}

/// Portable (scalar) 32 signed byte lanes: the banded score-only kernel on
/// hosts without NEON/SSE4.1, so that they run the same saturating
/// recurrence (and the same semi-global lane handling) as the vector
/// kernels instead of a separate scalar model.
#[derive(Clone, Copy)]
#[repr(C)]
pub(super) struct P8([i8; 32]);

/// Portable (scalar) 16 signed word lanes.
#[derive(Clone, Copy)]
#[repr(C)]
pub(super) struct P16([i16; 16]);

/// Two-table byte lookup as `vqtbl2q`/`pshufb` over (low row, high row):
/// `low[s]` for `s < 16`, `high[s - 16]` for `s < 32`, otherwise 0.
#[inline(always)]
fn portable_lookup(low: &[i8], high: &[i8], s: u8) -> i8 {
    match s {
        0..=15 => low[s as usize],
        16..=31 => high[s as usize - 16],
        _ => 0,
    }
}

impl Vector for P8 {
    type L = i8;
    const LANES: usize = 32;
    #[inline(always)]
    fn splat(value: i8) -> Self {
        P8([value; 32])
    }
    #[inline(always)]
    fn load(values: &[i8; 32]) -> Self {
        P8(*values)
    }
    #[inline(always)]
    fn store(self, out: &mut [i8; 32]) {
        *out = self.0;
    }
    #[inline(always)]
    fn adds(self, o: Self) -> Self {
        P8(std::array::from_fn(|i| self.0[i].saturating_add(o.0[i])))
    }
    #[inline(always)]
    fn subs(self, o: Self) -> Self {
        P8(std::array::from_fn(|i| self.0[i].saturating_sub(o.0[i])))
    }
    #[inline(always)]
    fn max(self, o: Self) -> Self {
        P8(std::array::from_fn(|i| self.0[i].max(o.0[i])))
    }
    #[inline(always)]
    fn and(self, o: Self) -> Self {
        P8(std::array::from_fn(|i| self.0[i] & o.0[i]))
    }
    #[inline(always)]
    fn select_eq(current: Self, value: Self, a: Self, b: Self) -> Self {
        P8(std::array::from_fn(|i| if a.0[i] == b.0[i] { value.0[i] } else { current.0[i] }))
    }
    #[inline(always)]
    fn rows(scratch: &mut EndpointScratch) -> (&mut Vec<Self>, &mut Vec<Self>) {
        (&mut scratch.portable_score8, &mut scratch.portable_hgap8)
    }
    fn standard_profile(matrix: &ScoreMatrix, subject: &[u8; 32]) -> [Self; 32] {
        let low = matrix.matrix8_low();
        let high = matrix.matrix8_high();
        let mut profile = [Self::splat(0); 32];
        for (ql, slot) in profile[..AMINO_ACID_COUNT].iter_mut().enumerate() {
            let (lo, hi) = (&low[ql * 32..ql * 32 + 16], &high[ql * 32..ql * 32 + 16]);
            *slot = P8(std::array::from_fn(|lane| portable_lookup(lo, hi, subject[lane])));
        }
        profile
    }
    #[inline(always)]
    fn standard_entry(matrix: &ScoreMatrix, ql: usize, sl: usize) -> i8 {
        matrix.matrix8()[ql * 32 + sl]
    }
    #[inline(always)]
    fn from_i8(value: i8) -> i8 {
        value
    }
}

impl Vector for P16 {
    type L = i16;
    const LANES: usize = 16;
    #[inline(always)]
    fn splat(value: i16) -> Self {
        P16([value; 16])
    }
    #[inline(always)]
    fn load(values: &[i16; 32]) -> Self {
        P16(std::array::from_fn(|i| values[i]))
    }
    #[inline(always)]
    fn store(self, out: &mut [i16; 32]) {
        out[..16].copy_from_slice(&self.0);
    }
    #[inline(always)]
    fn adds(self, o: Self) -> Self {
        P16(std::array::from_fn(|i| self.0[i].saturating_add(o.0[i])))
    }
    #[inline(always)]
    fn subs(self, o: Self) -> Self {
        P16(std::array::from_fn(|i| self.0[i].saturating_sub(o.0[i])))
    }
    #[inline(always)]
    fn max(self, o: Self) -> Self {
        P16(std::array::from_fn(|i| self.0[i].max(o.0[i])))
    }
    #[inline(always)]
    fn and(self, o: Self) -> Self {
        P16(std::array::from_fn(|i| self.0[i] & o.0[i]))
    }
    #[inline(always)]
    fn select_eq(current: Self, value: Self, a: Self, b: Self) -> Self {
        P16(std::array::from_fn(|i| if a.0[i] == b.0[i] { value.0[i] } else { current.0[i] }))
    }
    #[inline(always)]
    fn rows(scratch: &mut EndpointScratch) -> (&mut Vec<Self>, &mut Vec<Self>) {
        (&mut scratch.portable_score16, &mut scratch.portable_hgap16)
    }
    fn standard_profile(matrix: &ScoreMatrix, subject: &[u8; 32]) -> [Self; 32] {
        // As the vector kernels: biased unsigned byte lookup, widened, then
        // a saturating subtraction of the bias.
        let low = matrix.matrix8u_low();
        let high = matrix.matrix8u_high();
        let bias = matrix.bias() as i16;
        let mut profile = [Self::splat(0); 32];
        for (ql, slot) in profile[..AMINO_ACID_COUNT].iter_mut().enumerate() {
            let (lo, hi) = (&low[ql * 32..ql * 32 + 16], &high[ql * 32..ql * 32 + 16]);
            *slot = P16(std::array::from_fn(|lane| {
                let unsigned = portable_lookup(lo, hi, subject[lane]) as u8 as i16;
                unsigned.saturating_sub(bias)
            }));
        }
        profile
    }
    #[inline(always)]
    fn standard_entry(matrix: &ScoreMatrix, ql: usize, sl: usize) -> i16 {
        matrix.matrix16()[ql * 32 + sl]
    }
    #[inline(always)]
    fn from_i8(value: i8) -> i16 {
        value as i16
    }
}

#[inline(always)]
fn gathered_profile<V: Vector>(
    matrix: &ScoreMatrix,
    targets: &[TraceTarget<'_>],
    subject: &[u8; 32],
    live: &[bool; 32],
    zero: V,
) -> [V; 32] {
    let mut profile = [zero; 32];
    for (ql, slot) in profile[..AMINO_ACID_COUNT].iter_mut().enumerate() {
        let mut scores = [V::L::ZERO; 32];
        for lane in 0..targets.len() {
            if !live[lane] {
                continue;
            }
            let sl = subject[lane] as usize;
            scores[lane] = if let Some(adjusted) = targets[lane].matrix {
                V::from_i8(adjusted.scores[sl * 32 + ql])
            } else {
                V::standard_entry(matrix, ql, sl)
            };
        }
        *slot = V::load(&scores);
    }
    profile
}

/// Mirror of `full_i8_impl` / `full_i16_impl` (upstream `full_swipe.h`).
#[inline(always)]
fn full_impl<V: Vector, const SEMI_GLOBAL: bool, const HAS_CBS: bool, const STANDARD_ONLY: bool>(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    track_query: bool,
    scratch: &mut EndpointScratch,
) -> EndpointBatch {
    let delta = if SEMI_GLOBAL { V::L::ZERO } else { V::L::MIN };
    let zero = V::splat(delta);
    let (score_row, hgap_row) = V::rows(scratch);
    score_row.clear();
    hgap_row.clear();
    score_row.resize(query.len() + 1, zero);
    hgap_row.resize(query.len() + 1, zero);
    let go = V::splat(V::L::wrap(matrix.gap_open() + matrix.gap_extend()));
    let ge = V::splat(V::L::wrap(matrix.gap_extend()));
    let one = V::splat(V::L::wrap(1));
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
        let mut subject = [0u8; 32];
        let mut live_add = [V::L::MIN; 32];
        let mut live = [false; 32];
        for lane in 0..targets.len() {
            if let Some(&letter) = targets[lane].subject.get(column) {
                subject[lane] = (letter & LETTER_MASK) as u8;
                live_add[lane] = V::L::ZERO;
                live[lane] = true;
            }
        }
        let live_mask = V::load(&live_add);
        let profile = if STANDARD_ONLY {
            V::standard_profile(matrix, &subject)
        } else {
            gathered_profile::<V>(matrix, targets, &subject, &live, zero)
        };
        let mut diagonal = score_row[0];
        score_row[0] = zero;
        hgap_row[0] = zero;
        let mut vertical = zero.adds(live_mask);
        let mut col_best = zero;
        let mut row_counter = V::splat(delta);
        let mut row_max = zero;
        for (qpos, &ql) in query.iter().enumerate() {
            let next_diagonal = score_row[qpos + 1];
            let mut substitution = profile[(ql & LETTER_MASK) as usize].adds(live_mask);
            if HAS_CBS {
                substitution = substitution.adds(V::splat(V::from_i8(cbs[qpos])));
            }
            let diagonal_score = diagonal.adds(substitution);
            let horizontal = hgap_row[qpos + 1].adds(live_mask);
            let score = diagonal_score.max(horizontal).max(vertical);
            col_best = col_best.max(score);
            row_max = V::select_eq(row_max, row_counter, col_best, score);
            row_counter = row_counter.adds(one);
            let opened = score.subs(go);
            hgap_row[qpos + 1] = horizontal.subs(ge).max(opened);
            vertical = vertical.subs(ge).max(opened);
            score_row[qpos + 1] = score;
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
        if best[lane] == V::L::MAX {
            overflow |= 1 << lane;
        }
    }
    out.overflow_mask = overflow;
    out
}

/// No target (refilling kernels).
const IDLE: usize = usize::MAX;

/// Mirror of `endpoint_i8_impl` / `endpoint_i16_impl` (upstream
/// `banded_swipe.h`, no-trace VectorRowCounter configuration).
#[inline(always)]
fn banded_impl<
    V: Vector,
    const SEMI_GLOBAL: bool,
    const HAS_CBS: bool,
    const STANDARD_ONLY: bool,
    const TRACK: bool,
>(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    scratch: &mut EndpointScratch,
) -> EndpointBatch {
    let g = geometry::<32>(query.len(), targets);
    let delta = if SEMI_GLOBAL { V::L::ZERO } else { V::L::MIN };
    let zero = V::splat(delta);
    let (score_row, hgap_row) = V::rows(scratch);
    score_row.clear();
    hgap_row.clear();
    score_row.resize(g.band, zero);
    hgap_row.resize(g.band + 1, zero);
    let max = V::L::MAX.widen();

    let mut gap_open = [V::L::ZERO; 32];
    let mut gap_extend = [V::L::ZERO; 32];
    let mut overflow = 0u32;
    let mut standard_lanes = [V::L::ZERO; 32];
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
        gap_open[lane] = V::L::wrap(go.clamp(0, max));
        gap_extend[lane] = V::L::wrap(ge.clamp(0, max));
        if targets[lane].matrix.is_none() {
            standard_lanes[lane] = V::L::wrap(-1);
        }
    }
    let go = V::load(&gap_open);
    let ge = V::load(&gap_extend);
    let standard_mask = V::load(&standard_lanes);
    let one = V::splat(V::L::wrap(1));

    let mut sorted_offsets = g.band_offset;
    sorted_offsets[..targets.len()].sort_unstable();
    let mut part_bounds = [0usize; 34];
    let mut part_masks = [zero; 33];
    let mut part_count = 0;
    let mut part_begin = 0;
    let lane_mask = |part_begin: usize| {
        let mut lanes = [V::L::MIN; 32];
        for lane in 0..targets.len() {
            if part_begin >= g.band_offset[lane] {
                lanes[lane] = V::L::ZERO;
            }
        }
        V::load(&lanes)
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
            let mut lanes = [V::L::ZERO; 32];
            for lane in 0..targets.len() {
                if part_bounds[part] >= g.band_offset[lane] {
                    lanes[lane] = V::L::wrap(-1);
                }
            }
            part_in_band[part] = V::load(&lanes);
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
        // score depends on the other targets of the batch (UPSTREAM_BUGS.md).
        // Here every cell of a lane outside its subject or its own band is
        // held at zero (score, horizontal and vertical gap), which is exactly
        // the boundary a target alone in the batch sees (round 9 decision).
        let mut subject = [SUPER_HARD_MASK as u8; 32];
        let mut live = [false; 32];
        let mut started = [V::L::ZERO; 32];
        for lane in 0..targets.len() {
            let pos = g.subject_start[lane] + column as i32;
            if pos < targets[lane].subject.len() as i32 {
                if pos >= 0 {
                    subject[lane] = (targets[lane].subject[pos as usize] & LETTER_MASK) as u8;
                    started[lane] = V::L::wrap(-1);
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
        let profile = if STANDARD_ONLY {
            V::standard_profile(matrix, &subject)
        } else {
            gathered_profile::<V>(matrix, targets, &subject, &live, zero)
        };
        let active_begin = (query_begin - moving_i0) as usize;
        let active_end = (query_end - moving_i0) as usize;
        let mut vertical = zero;
        let mut col_best = zero;
        // C++ integer-promotes `zero_score() + Score(i)` and narrows into
        // the lane (wraps); VectorRowCounter::inc then saturates.
        let initial_row = V::L::wrap(delta.widen() + active_begin as i32);
        let mut row_counter = V::splat(initial_row);
        let mut row_max = zero;
        let started = V::load(&started);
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
                    let bias = V::splat(V::from_i8(c[k])).and(standard_mask);
                    substitution = substitution.adds(bias);
                }
                let diagonal = scores[k].adds(substitution);
                let horizontal = hgaps[k + 1].adds(cell_add);
                let mut score = diagonal.max(horizontal).max(vertical);
                if SEMI_GLOBAL {
                    score = score.and(keep);
                }
                col_best = col_best.max(score);
                if TRACK {
                    row_max = V::select_eq(row_max, row_counter, col_best, score);
                    row_counter = row_counter.adds(one);
                }
                let opened = score.subs(go);
                let mut next_horizontal = horizontal.subs(ge).max(opened);
                vertical = vertical.subs(ge).max(opened);
                if SEMI_GLOBAL {
                    next_horizontal = next_horizontal.and(keep);
                    vertical = vertical.and(keep);
                }
                scores[k] = score;
                hgaps[k] = next_horizontal;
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
        if best[lane] == V::L::MAX {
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
    V: Vector,
    const SEMI_GLOBAL: bool,
    const HAS_CBS: bool,
    const STANDARD_ONLY: bool,
    const TRACK: bool,
>(
    query: &[Letter],
    target: &dyn Fn(usize) -> StreamTarget<'t>,
    matrix: &ScoreMatrix,
    cbs: &[i8],
    scratch: &mut EndpointScratch,
    fetch: &mut dyn FnMut() -> usize,
    emit: &mut dyn FnMut(usize, (Endpoint, bool)),
) {
    let lanes = V::LANES;
    let delta = if SEMI_GLOBAL { V::L::ZERO } else { V::L::MIN };
    let zero = V::splat(delta);
    let rows_len = query.len() + 1;
    let (score_row, hgap_row) = V::rows(scratch);
    score_row.clear();
    hgap_row.clear();
    score_row.resize(rows_len, zero);
    hgap_row.resize(rows_len, zero);
    let score_row = &mut score_row[..rows_len];
    let hgap_row = &mut hgap_row[..rows_len];
    let go = V::splat(V::L::wrap(matrix.gap_open() + matrix.gap_extend()));
    let ge = V::splat(V::L::wrap(matrix.gap_extend()));
    let one = V::splat(V::L::wrap(1));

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
        let mut subject = [0u8; 32];
        let mut live = [false; 32];
        for lane in 0..lanes {
            let index = lane_target[lane];
            if index != IDLE {
                subject[lane] = (lane_subject[lane][pos[lane]] & LETTER_MASK) as u8;
                live[lane] = true;
            }
        }
        let profile = if STANDARD_ONLY {
            V::standard_profile(matrix, &subject)
        } else {
            let mut profile = [zero; 32];
            for (ql, slot) in profile[..AMINO_ACID_COUNT].iter_mut().enumerate() {
                let mut scores = [V::L::ZERO; 32];
                for lane in 0..lanes {
                    if !live[lane] {
                        continue;
                    }
                    let sl = subject[lane] as usize;
                    scores[lane] = if let Some(adjusted) = lane_matrix[lane] {
                        V::from_i8(adjusted.scores[sl * 32 + ql])
                    } else {
                        V::standard_entry(matrix, ql, sl)
                    };
                }
                *slot = V::load(&scores);
            }
            profile
        };
        let mut diagonal = score_row[0];
        score_row[0] = zero;
        hgap_row[0] = zero;
        let mut vertical = zero;
        let mut col_best = zero;
        let mut row_counter = V::splat(delta);
        let mut row_max = zero;
        for (qpos, &ql) in query.iter().enumerate() {
            let next_diagonal = score_row[qpos + 1];
            let mut substitution = profile[(ql & LETTER_MASK) as usize];
            if HAS_CBS {
                substitution = substitution.adds(V::splat(V::from_i8(cbs[qpos])));
            }
            let diagonal_score = diagonal.adds(substitution);
            let horizontal = hgap_row[qpos + 1];
            let score = diagonal_score.max(horizontal).max(vertical);
            col_best = col_best.max(score);
            if TRACK {
                row_max = V::select_eq(row_max, row_counter, col_best, score);
                row_counter = row_counter.adds(one);
            }
            let opened = score.subs(go);
            hgap_row[qpos + 1] = horizontal.subs(ge).max(opened);
            vertical = vertical.subs(ge).max(opened);
            score_row[qpos + 1] = score;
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
            let saturated = best[lane] == V::L::MAX;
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
                row.set_lane(lane, delta);
            }
            for row in hgap_row.iter_mut() {
                row.set_lane(lane, delta);
            }
        }
    }
}

macro_rules! dispatch16 {
    ($v:ty, $semi:expr, $cbs:expr, $std:expr, $track:expr, ($($arg:expr),*)) => {
        match ($semi, $cbs, $std, $track) {
            (true, true, true, true) => full_many_impl::<$v, true, true, true, true>($($arg),*),
            (true, true, false, true) => full_many_impl::<$v, true, true, false, true>($($arg),*),
            (true, false, true, true) => full_many_impl::<$v, true, false, true, true>($($arg),*),
            (true, false, false, true) => full_many_impl::<$v, true, false, false, true>($($arg),*),
            (false, true, true, true) => full_many_impl::<$v, false, true, true, true>($($arg),*),
            (false, true, false, true) => full_many_impl::<$v, false, true, false, true>($($arg),*),
            (false, false, true, true) => full_many_impl::<$v, false, false, true, true>($($arg),*),
            (false, false, false, true) => full_many_impl::<$v, false, false, false, true>($($arg),*),
            (true, true, true, false) => full_many_impl::<$v, true, true, true, false>($($arg),*),
            (true, true, false, false) => full_many_impl::<$v, true, true, false, false>($($arg),*),
            (true, false, true, false) => full_many_impl::<$v, true, false, true, false>($($arg),*),
            (true, false, false, false) => full_many_impl::<$v, true, false, false, false>($($arg),*),
            (false, true, true, false) => full_many_impl::<$v, false, true, true, false>($($arg),*),
            (false, true, false, false) => full_many_impl::<$v, false, true, false, false>($($arg),*),
            (false, false, true, false) => full_many_impl::<$v, false, false, true, false>($($arg),*),
            (false, false, false, false) => full_many_impl::<$v, false, false, false, false>($($arg),*),
        }
    };
}

/// Refilling full-matrix kernel over any number of targets (see
/// [`full_many_impl`]); `wide` selects the 16-bit tier.
/// # Safety
/// [`available`] must have returned `true`.
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
#[cfg_attr(any(target_arch = "x86", target_arch = "x86_64"), target_feature(enable = "sse4.1"))]
pub(super) unsafe fn full_many(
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
    full_many_with(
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
/// # Safety
/// [`available`] must have returned `true`.
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
#[cfg_attr(any(target_arch = "x86", target_arch = "x86_64"), target_feature(enable = "sse4.1"))]
pub(super) unsafe fn full_many_stream<'t>(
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
    full_many_with(
        query, target, standard, matrix, cbs, semi_global, false, wide, scratch, &mut fetch, emit,
    )
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
#[cfg_attr(any(target_arch = "x86", target_arch = "x86_64"), target_feature(enable = "sse4.1"))]
unsafe fn full_many_with<'t>(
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
    let has_cbs = !cbs.is_empty();
    if wide {
        dispatch16!(
            V16,
            semi_global,
            has_cbs,
            standard,
            track_query,
            (query, target, matrix, cbs, scratch, fetch, emit)
        )
    } else {
        dispatch16!(
            V8,
            semi_global,
            has_cbs,
            standard,
            track_query,
            (query, target, matrix, cbs, scratch, fetch, emit)
        )
    }
}

macro_rules! dispatch8 {
    ($f:ident, $v:ty, $semi:expr, $cbs:expr, $std:expr, ($($arg:expr),*)) => {
        match ($semi, $cbs, $std) {
            (true, true, true) => $f::<$v, true, true, true>($($arg),*),
            (true, true, false) => $f::<$v, true, true, false>($($arg),*),
            (true, false, true) => $f::<$v, true, false, true>($($arg),*),
            (true, false, false) => $f::<$v, true, false, false>($($arg),*),
            (false, true, true) => $f::<$v, false, true, true>($($arg),*),
            (false, true, false) => $f::<$v, false, true, false>($($arg),*),
            (false, false, true) => $f::<$v, false, false, true>($($arg),*),
            (false, false, false) => $f::<$v, false, false, false>($($arg),*),
        }
    };
}

/// [`dispatch8`] for [`banded_impl`] with its row-tracking switch.
macro_rules! dispatch_banded {
    ($v:ty, $semi:expr, $cbs:expr, $std:expr, $track:literal, ($($arg:expr),*)) => {
        match ($semi, $cbs, $std) {
            (true, true, true) => banded_impl::<$v, true, true, true, $track>($($arg),*),
            (true, true, false) => banded_impl::<$v, true, true, false, $track>($($arg),*),
            (true, false, true) => banded_impl::<$v, true, false, true, $track>($($arg),*),
            (true, false, false) => banded_impl::<$v, true, false, false, $track>($($arg),*),
            (false, true, true) => banded_impl::<$v, false, true, true, $track>($($arg),*),
            (false, true, false) => banded_impl::<$v, false, true, false, $track>($($arg),*),
            (false, false, true) => banded_impl::<$v, false, false, true, $track>($($arg),*),
            (false, false, false) => banded_impl::<$v, false, false, false, $track>($($arg),*),
        }
    };
}

/// Whether the 128-bit kernels can run (NEON on AArch64; SSE4.1, which
/// includes SSSE3 `pshufb`, on x86).
pub(super) fn available() -> bool {
    #[cfg(target_arch = "aarch64")]
    {
        std::arch::is_aarch64_feature_detected!("neon")
    }
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        std::arch::is_x86_feature_detected!("sse4.1")
            && std::arch::is_x86_feature_detected!("ssse3")
    }
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
    {
        false
    }
}

/// Banded byte tier on portable lanes ([`P8`]), for hosts where
/// [`available`] is false.
pub(super) fn banded_portable_i8(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    scratch: &mut EndpointScratch,
) -> EndpointBatch {
    let standard = targets.iter().all(|target| target.matrix.is_none());
    dispatch_banded!(
        P8,
        semi_global,
        !cbs.is_empty(),
        standard,
        true,
        (query, targets, matrix, cbs, scratch)
    )
}

/// Banded word tier on portable lanes ([`P16`]).
pub(super) fn banded_portable_i16(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    scratch: &mut EndpointScratch,
) -> EndpointBatch {
    let standard = targets.iter().all(|target| target.matrix.is_none());
    dispatch_banded!(
        P16,
        semi_global,
        !cbs.is_empty(),
        standard,
        true,
        (query, targets, matrix, cbs, scratch)
    )
}

/// # Safety
/// [`available`] must have returned `true`.
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
#[cfg_attr(any(target_arch = "x86", target_arch = "x86_64"), target_feature(enable = "sse4.1"))]
pub(super) unsafe fn banded_i8(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    scratch: &mut EndpointScratch,
) -> EndpointBatch {
    let standard = targets.iter().all(|target| target.matrix.is_none());
    if targets.len() <= H8::LANES {
        return dispatch_banded!(
            H8,
            semi_global,
            !cbs.is_empty(),
            standard,
            true,
            (query, targets, matrix, cbs, scratch)
        );
    }
    dispatch_banded!(
        V8,
        semi_global,
        !cbs.is_empty(),
        standard,
        true,
        (query, targets, matrix, cbs, scratch)
    )
}

/// # Safety
/// [`available`] must have returned `true`.
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
#[cfg_attr(any(target_arch = "x86", target_arch = "x86_64"), target_feature(enable = "sse4.1"))]
pub(super) unsafe fn banded_i16(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    scratch: &mut EndpointScratch,
) -> EndpointBatch {
    let standard = targets.iter().all(|target| target.matrix.is_none());
    if targets.len() <= H16::LANES {
        return dispatch_banded!(
            H16,
            semi_global,
            !cbs.is_empty(),
            standard,
            true,
            (query, targets, matrix, cbs, scratch)
        );
    }
    dispatch_banded!(
        V16,
        semi_global,
        !cbs.is_empty(),
        standard,
        true,
        (query, targets, matrix, cbs, scratch)
    )
}

/// Score-only [`banded_i8`] / [`banded_i16`] (`wide`): the same recurrence,
/// scores and overflow lanes, without the row counter (upstream
/// `DummyRowCounter`), so the endpoint `query_end` is not meaningful and the
/// band is not limited by a row counter.
/// # Safety
/// [`available`] must have returned `true`.
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
#[cfg_attr(any(target_arch = "x86", target_arch = "x86_64"), target_feature(enable = "sse4.1"))]
pub(super) unsafe fn banded_score(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    wide: bool,
    scratch: &mut EndpointScratch,
) -> EndpointBatch {
    let standard = targets.iter().all(|target| target.matrix.is_none());
    // Batches that fit one register run on it (`H8`/`H16`): the same lanes
    // and per-lane results at half the work.
    if wide && targets.len() <= H16::LANES {
        return dispatch_banded!(
            H16,
            semi_global,
            !cbs.is_empty(),
            standard,
            false,
            (query, targets, matrix, cbs, scratch)
        );
    }
    if !wide && targets.len() <= H8::LANES {
        return dispatch_banded!(
            H8,
            semi_global,
            !cbs.is_empty(),
            standard,
            false,
            (query, targets, matrix, cbs, scratch)
        );
    }
    if wide {
        dispatch_banded!(
            V16,
            semi_global,
            !cbs.is_empty(),
            standard,
            false,
            (query, targets, matrix, cbs, scratch)
        )
    } else {
        dispatch_banded!(
            V8,
            semi_global,
            !cbs.is_empty(),
            standard,
            false,
            (query, targets, matrix, cbs, scratch)
        )
    }
}

/// # Safety
/// [`available`] must have returned `true`.
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
#[cfg_attr(any(target_arch = "x86", target_arch = "x86_64"), target_feature(enable = "sse4.1"))]
pub(super) unsafe fn full_i8(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    track_query: bool,
    scratch: &mut EndpointScratch,
) -> EndpointBatch {
    let standard = targets.iter().all(|target| target.matrix.is_none());
    if targets.len() <= H8::LANES {
        return dispatch8!(
            full_impl,
            H8,
            semi_global,
            !cbs.is_empty(),
            standard,
            (query, targets, matrix, cbs, track_query, scratch)
        );
    }
    dispatch8!(
        full_impl,
        V8,
        semi_global,
        !cbs.is_empty(),
        standard,
        (query, targets, matrix, cbs, track_query, scratch)
    )
}

/// # Safety
/// [`available`] must have returned `true`.
#[cfg(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64"))]
#[cfg_attr(any(target_arch = "x86", target_arch = "x86_64"), target_feature(enable = "sse4.1"))]
pub(super) unsafe fn full_i16(
    query: &[Letter],
    targets: &[TraceTarget<'_>],
    matrix: &ScoreMatrix,
    cbs: &[i8],
    semi_global: bool,
    track_query: bool,
    scratch: &mut EndpointScratch,
) -> EndpointBatch {
    let standard = targets.iter().all(|target| target.matrix.is_none());
    if targets.len() <= H16::LANES {
        return dispatch8!(
            full_impl,
            H16,
            semi_global,
            !cbs.is_empty(),
            standard,
            (query, targets, matrix, cbs, track_query, scratch)
        );
    }
    dispatch8!(
        full_impl,
        V16,
        semi_global,
        !cbs.is_empty(),
        standard,
        (query, targets, matrix, cbs, track_query, scratch)
    )
}

#[cfg(all(test, any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
mod stream_tests {
    use super::*;
    use std::sync::atomic::AtomicUsize;

    /// Round 17 (BP-3): streams sharing one target counter give every target
    /// exactly the result (endpoint and saturation) of the single refilling
    /// call, whatever lanes and streams the targets land in.
    #[test]
    fn shared_counter_streams_match_single_refilling_call() {
        if !available() {
            return;
        }
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 0).unwrap();
        let mut state = 0x0517_ea11_u64;
        let mut next = move || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 33) as u32
        };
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
            for semi_global in [false, true] {
                for wide in [false, true] {
                    let mut scratch = EndpointScratch::default();
                    let mut single = Vec::new();
                    // SAFETY: `available()` was checked above.
                    unsafe {
                        full_many(
                            &query, &targets, &matrix, &cbs, semi_global, false, wide,
                            &mut scratch, &mut single,
                        )
                    };
                    let counter = AtomicUsize::new(0);
                    let streams = 1 + case % 4;
                    let target = |index: usize| (targets[index].subject, targets[index].matrix);
                    let parts: Vec<Vec<(usize, (Endpoint, bool))>> = std::thread::scope(|s| {
                        let handles: Vec<_> = (0..streams)
                            .map(|_| {
                                s.spawn(|| {
                                    let mut scratch = EndpointScratch::default();
                                    let mut done = Vec::new();
                                    // SAFETY: `available()` was checked above.
                                    unsafe {
                                        full_many_stream(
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
                                        )
                                    };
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
                                "case {case} semi {semi_global} wide {wide} target {index}"
                            );
                        }
                    }
                    assert!(seen.iter().all(|&s| s), "case {case}: target not claimed");
                }
            }
        }
    }
}

#[cfg(all(test, any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
mod half_tests {
    use super::*;

    fn key(batch: &EndpointBatch) -> (Vec<(i32, i32, i32)>, u32) {
        (
            batch.endpoints[..batch.len]
                .iter()
                .map(|e| (e.score, e.query_end, e.subject_end))
                .collect(),
            batch.overflow_mask,
        )
    }

    /// Round 27: a batch that fits one register (`H8`: 16 byte lanes,
    /// `H16`: 8 word lanes) gives every lane exactly the endpoint and
    /// saturation of the two-register kernel (`V8`/`V16`), for the banded
    /// (row-tracking and score-only) and full-matrix kernels, local and
    /// semi-global, with and without a query bias, adjusted matrices and
    /// saturating targets.
    #[test]
    fn single_register_kernels_match_register_pairs() {
        if !available() {
            return;
        }
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 0).unwrap();
        let mut state = 0x27_ba1f_u64;
        let mut next = move || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 33) as u32
        };
        let adjusted = TargetMatrix::new(
            (0..32 * 32).map(|k| ((k * 7 + 3) % 23) as i8 - 11).collect(),
            -11,
            11,
        );
        for case in 0..120 {
            let qlen = 1 + next() as usize % 300;
            let query: Vec<Letter> = (0..qlen).map(|_| (next() % 25) as Letter).collect();
            let cbs: Vec<i8> = if case % 3 == 0 {
                Vec::new()
            } else {
                (0..qlen).map(|_| (next() % 9) as i8 - 4).collect()
            };
            let count = 1 + next() as usize % 16;
            let subjects: Vec<Vec<Letter>> = (0..count)
                .map(|i| match i % 5 {
                    // Query copies saturate the byte (and long ones the
                    // word) tier.
                    0 => query.repeat(1 + next() as usize % 3),
                    _ => (0..1 + next() as usize % 400).map(|_| (next() % 25) as Letter).collect(),
                })
                .collect();
            let targets: Vec<TraceTarget<'_>> = subjects
                .iter()
                .enumerate()
                .map(|(i, s)| {
                    let d_begin = -(next() as i32 % (s.len() as i32 + 8)) + 4;
                    let width = 1 + next() as i32 % 64;
                    TraceTarget {
                        subject: s,
                        d_begin,
                        d_end: d_begin + width,
                        matrix: (case % 4 == 1 && i % 2 == 0).then_some(&adjusted),
                        matrix_scale: 1,
                    }
                })
                .collect();
            let full: Vec<TraceTarget<'_>> = subjects
                .iter()
                .map(|s| TraceTarget {
                    subject: s,
                    d_begin: -(s.len() as i32 - 1),
                    d_end: qlen as i32,
                    matrix: None,
                    matrix_scale: 1,
                })
                .collect();
            let standard = targets.iter().all(|t| t.matrix.is_none());
            let has_cbs = !cbs.is_empty();
            for semi in [false, true] {
                let mut a = EndpointScratch::default();
                let mut b = EndpointScratch::default();
                let byte = &targets[..count.min(H8::LANES)];
                let word = &targets[..count.min(H16::LANES)];
                macro_rules! same_banded {
                    ($half:ty, $pair:ty, $t:expr, $track:literal) => {{
                        let x = dispatch_banded!($half, semi, has_cbs, standard, $track,
                            (&query, $t, &matrix, &cbs, &mut a));
                        let y = dispatch_banded!($pair, semi, has_cbs, standard, $track,
                            (&query, $t, &matrix, &cbs, &mut b));
                        let (x, y) = (key(&x), key(&y));
                        if $track {
                            assert_eq!(x, y, "case {case} semi {semi}");
                        } else {
                            // Score-only: end rows are not tracked.
                            let s = |k: &(Vec<(i32, i32, i32)>, u32)| {
                                (k.0.iter().map(|e| (e.0, e.2)).collect::<Vec<_>>(), k.1)
                            };
                            assert_eq!(s(&x), s(&y), "case {case} semi {semi}");
                        }
                    }};
                }
                same_banded!(H8, V8, byte, true);
                same_banded!(H8, V8, byte, false);
                same_banded!(H16, V16, word, true);
                same_banded!(H16, V16, word, false);
                let full_byte = &full[..count.min(H8::LANES)];
                let full_word = &full[..count.min(H16::LANES)];
                for track in [false, true] {
                    let x = dispatch8!(full_impl, H8, semi, has_cbs, true,
                        (&query, full_byte, &matrix, &cbs, track, &mut a));
                    let y = dispatch8!(full_impl, V8, semi, has_cbs, true,
                        (&query, full_byte, &matrix, &cbs, track, &mut b));
                    assert_eq!(key(&x), key(&y), "full byte case {case} semi {semi}");
                    let x = dispatch8!(full_impl, H16, semi, has_cbs, true,
                        (&query, full_word, &matrix, &cbs, track, &mut a));
                    let y = dispatch8!(full_impl, V16, semi, has_cbs, true,
                        (&query, full_word, &matrix, &cbs, track, &mut b));
                    assert_eq!(key(&x), key(&y), "full word case {case} semi {semi}");
                }
            }
        }
    }
}

#[cfg(all(test, any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
mod bench {
    use super::*;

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
            assert!(available());
            // SAFETY: checked above.
            unsafe {
                full_many(&query, &targets, &matrix, &cbs, false, track, wide, &mut scratch, &mut out)
            };
            let s = t.elapsed().as_secs_f64();
            eprintln!("track={track} wide={wide} {:.2} Gcells/s", cells as f64 / s / 1e9);
        }
    }

    fn read_fasta(path: &str) -> Vec<Vec<Letter>> {
        let text = std::fs::read_to_string(path).unwrap();
        let alphabet = crate::basic::value::AMINO_ACID_ALPHABET;
        let mut out: Vec<Vec<Letter>> = Vec::new();
        for line in text.lines() {
            if line.starts_with('>') {
                out.push(Vec::new());
            } else if let Some(seq) = out.last_mut() {
                seq.extend(line.bytes().map(|c| {
                    alphabet
                        .iter()
                        .position(|&a| a == c.to_ascii_uppercase())
                        .unwrap_or(23) as Letter
                }));
            }
        }
        out
    }

    /// `DIAMOND_BENCH_Q=q.faa DIAMOND_BENCH_DB=db.faa cargo test --release
    /// bench_full_many_files -- --ignored --nocapture`
    #[test]
    #[ignore]
    fn bench_full_many_files() {
        let (Ok(q), Ok(db)) = (std::env::var("DIAMOND_BENCH_Q"), std::env::var("DIAMOND_BENCH_DB"))
        else {
            return;
        };
        let matrix = ScoreMatrix::new("BLOSUM62", 11, 1, 0, 1, 10_000).unwrap();
        let queries = read_fasta(&q);
        let subjects = read_fasta(&db);
        let targets: Vec<TraceTarget<'_>> = subjects
            .iter()
            .map(|s| TraceTarget {
                subject: s,
                d_begin: -(s.len() as i32 - 1),
                d_end: 1,
                matrix: None,
                matrix_scale: 1,
            })
            .collect();
        let db_letters: usize = subjects.iter().map(|s| s.len()).sum();
        let mut scratch = EndpointScratch::default();
        let mut out = Vec::new();
        assert!(available());
        for wide in [false, true] {
            let t = std::time::Instant::now();
            let mut cells = 0usize;
            let mut saturated = 0usize;
            for query in &queries {
                let cbs: Vec<i8> = query.iter().map(|&l| (l % 5) as i8 - 2).collect();
                // SAFETY: checked above.
                unsafe {
                    full_many(query, &targets, &matrix, &cbs, false, false, wide, &mut scratch, &mut out)
                };
                saturated += out.iter().filter(|o| o.1).count();
                cells += query.len() * db_letters;
            }
            let s = t.elapsed().as_secs_f64();
            eprintln!(
                "wide={wide} {:.2} s {:.2} Gcells/s saturated {saturated}",
                s,
                cells as f64 / s / 1e9
            );
        }
    }
}
