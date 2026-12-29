//! Crate-private SIMD levels for kernels written once, generic over the
//! instruction set.
//!
//! A level is a zero-sized token type (`Neon`, `Sse41`, `Avx2`, or the
//! scalar [`Portable`]). A token value exists only after runtime detection
//! (through the predicates of [`super`], so `DIAMOND_SIMD` applies), which
//! makes its vector operations safe to call. Operations are added here as
//! kernel families migrate; each one is `#[inline(always)]` and defined lane
//! by lane, so a kernel's result does not depend on the level. A kernel implements
//! [`SimdKernel::run`] once against the [`SimdLevel`] operations;
//! [`dispatch`] picks the best level and [`SimdLevel::vectorize`] enters
//! the kernel through that level's single `#[target_feature]` trampoline,
//! into which the kernel and all `#[inline(always)]` operations are
//! inlined. Nothing here is public outside the crate and no caller sees a
//! level: entry points stay plain safe functions.
//!
//! [`Portable`] is the reference implementation: the unit tests compare
//! every detected level with it, and `Portable<32>` runs a kernel in the
//! AVX2 lane layout on any host.

/// A kernel written once for every level.
pub(crate) trait SimdKernel {
    type Output;
    /// The kernel body. Implementations must be `#[inline(always)]` so the
    /// body is compiled inside the level's trampoline.
    fn run<L: SimdLevel>(self, level: L) -> Self::Output;
}

/// Vector operations of one SIMD level. `I8` is the level's native vector
/// of `I8_LANES` signed bytes; lane `k` of a load is byte `k` of memory.
pub(crate) trait SimdLevel: Copy + Send + Sync + 'static {
    type I8: Copy;
    const I8_LANES: usize;
    /// A zeroed stack buffer of at least `I8_LANES²` bytes.
    type ByteBlock: AsRef<[i8]> + AsMut<[i8]>;

    /// This level's token, if the CPU supports it and `DIAMOND_SIMD` allows
    /// it.
    fn detect() -> Option<Self>;

    /// This level's token without detection, for callers that hold on to a
    /// level chosen earlier (e.g. as a monomorphized function pointer).
    ///
    /// # Safety
    /// `detect` must have returned `Some` in this process.
    unsafe fn assume_supported() -> Self;

    /// Run `kernel` with this level's CPU features enabled.
    fn vectorize<K: SimdKernel>(self, kernel: K) -> K::Output;

    fn byte_block(self) -> Self::ByteBlock;
    fn splat_i8(self, value: i8) -> Self::I8;
    /// The first `I8_LANES` bytes of `src` (panics if shorter).
    fn load_i8(self, src: &[i8]) -> Self::I8;
    /// Store all lanes to the first `I8_LANES` bytes of `dst` (panics if
    /// shorter).
    fn store_i8(self, dst: &mut [i8], value: Self::I8);
    fn and_i8(self, a: Self::I8, b: Self::I8) -> Self::I8;
    /// Lane-wise `i8::saturating_add`.
    fn adds_i8(self, a: Self::I8, b: Self::I8) -> Self::I8;
    /// Lane-wise signed maximum.
    fn max_i8(self, a: Self::I8, b: Self::I8) -> Self::I8;
    /// Lane-wise `table[index & 31]` (a 32-entry byte table lookup).
    fn lookup32_i8(self, table: &[i8; 32], index: Self::I8) -> Self::I8;
    /// Byte transpose of `rows.len() <= I8_LANES` rows, each read from
    /// `offset`: `out[c * I8_LANES + I8_LANES - rows.len() + r] =
    /// rows[r][offset + c]` for every column `c < I8_LANES`; the leading
    /// `I8_LANES - rows.len()` lanes of each column are zero. Returns false
    /// and leaves `out` unchanged if a row has fewer than `offset +
    /// I8_LANES` bytes. Panics if `out` is shorter than `I8_LANES²`.
    fn transpose_i8(self, rows: &[&[i8]], offset: usize, out: &mut [i8]) -> bool;
    /// Store every lane sign-extended to `i16` in the first `I8_LANES`
    /// elements of `dst` (panics if shorter).
    fn store_i8_as_i16(self, dst: &mut [i16], value: Self::I8);

    /// The level's native vector of `I32_LANES` signed 32-bit lanes.
    type I32: Copy;
    const I32_LANES: usize;

    fn splat_i32(self, value: i32) -> Self::I32;
    /// The first `I32_LANES` values of `src` (panics if shorter).
    fn load_i32(self, src: &[i32]) -> Self::I32;
    /// Store all lanes to the first `I32_LANES` elements of `dst` (panics if
    /// shorter).
    fn store_i32(self, dst: &mut [i32], value: Self::I32);
    /// Lane-wise `i32::wrapping_add`.
    fn add_i32(self, a: Self::I32, b: Self::I32) -> Self::I32;
    /// Lane-wise `i32::wrapping_sub`.
    fn sub_i32(self, a: Self::I32, b: Self::I32) -> Self::I32;
    /// Lane-wise signed maximum.
    fn max_i32(self, a: Self::I32, b: Self::I32) -> Self::I32;
    /// Lane-wise bit select `(mask & a) | (!mask & b)`; with lanes of `mask`
    /// all ones or zero, `a` where set and `b` elsewhere.
    fn select_i32(self, mask: Self::I32, a: Self::I32, b: Self::I32) -> Self::I32;
}

/// Largest `I8_LANES` of any level (AVX2); kernels size stack buffers by it.
pub(crate) const MAX_I8_LANES: usize = 32;

/// Largest `I32_LANES` of any level (AVX2).
pub(crate) const MAX_I32_LANES: usize = MAX_I8_LANES / 4;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Best {
    Portable,
    #[cfg(target_arch = "aarch64")]
    Neon,
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    Sse41,
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    Avx2,
}

fn best() -> Best {
    static BEST: std::sync::OnceLock<Best> = std::sync::OnceLock::new();
    *BEST.get_or_init(|| {
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        {
            if Avx2::detect().is_some() {
                return Best::Avx2;
            }
            if Sse41::detect().is_some() {
                return Best::Sse41;
            }
        }
        #[cfg(target_arch = "aarch64")]
        if Neon::detect().is_some() {
            return Best::Neon;
        }
        Best::Portable
    })
}

/// Number of byte lanes of the level [`dispatch`] uses.
pub(crate) fn best_i8_lanes() -> usize {
    match best() {
        Best::Portable => Portable::<16>::I8_LANES,
        #[cfg(target_arch = "aarch64")]
        Best::Neon => Neon::I8_LANES,
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        Best::Sse41 => Sse41::I8_LANES,
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        Best::Avx2 => Avx2::I8_LANES,
    }
}

/// Number of `i32` lanes of the level [`dispatch`] uses.
pub(crate) fn best_i32_lanes() -> usize {
    match best() {
        Best::Portable => Portable::<16>::I32_LANES,
        #[cfg(target_arch = "aarch64")]
        Best::Neon => Neon::I32_LANES,
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        Best::Sse41 => Sse41::I32_LANES,
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        Best::Avx2 => Avx2::I32_LANES,
    }
}

/// Run `kernel` at the best available level (detected once and cached).
#[inline]
pub(crate) fn dispatch<K: SimdKernel>(kernel: K) -> K::Output {
    match best() {
        // SAFETY (all arms): `best` chose the level because its `detect`
        // succeeded, and detection results do not change during the process.
        Best::Portable => Portable::<16>.vectorize(kernel),
        #[cfg(target_arch = "aarch64")]
        Best::Neon => unsafe { Neon::assume_supported() }.vectorize(kernel),
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        Best::Sse41 => unsafe { Sse41::assume_supported() }.vectorize(kernel),
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        Best::Avx2 => unsafe { Avx2::assume_supported() }.vectorize(kernel),
    }
}

/// Scalar reference level: `N` byte lanes in an array, no CPU requirement.
/// [`dispatch`] uses `Portable<16>`; tests also run kernels with other
/// widths (e.g. `Portable<32>` reproduces the AVX2 lane layout on any host).
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Portable<const N: usize = 16>;

impl<const N: usize> SimdLevel for Portable<N> {
    type I8 = [i8; N];
    const I8_LANES: usize = N;
    type ByteBlock = [i8; MAX_I8_LANES * MAX_I8_LANES];

    fn detect() -> Option<Self> {
        Some(Portable)
    }

    unsafe fn assume_supported() -> Self {
        Portable
    }

    #[inline(always)]
    fn vectorize<K: SimdKernel>(self, kernel: K) -> K::Output {
        kernel.run(self)
    }

    #[inline(always)]
    fn byte_block(self) -> Self::ByteBlock {
        assert!(N <= MAX_I8_LANES);
        [0; MAX_I8_LANES * MAX_I8_LANES]
    }

    #[inline(always)]
    fn splat_i8(self, value: i8) -> [i8; N] {
        [value; N]
    }

    #[inline(always)]
    fn load_i8(self, src: &[i8]) -> [i8; N] {
        src[..N].try_into().unwrap()
    }

    #[inline(always)]
    fn store_i8(self, dst: &mut [i8], value: [i8; N]) {
        dst[..N].copy_from_slice(&value);
    }

    #[inline(always)]
    fn and_i8(self, a: [i8; N], b: [i8; N]) -> [i8; N] {
        std::array::from_fn(|k| a[k] & b[k])
    }

    #[inline(always)]
    fn adds_i8(self, a: [i8; N], b: [i8; N]) -> [i8; N] {
        std::array::from_fn(|k| a[k].saturating_add(b[k]))
    }

    #[inline(always)]
    fn max_i8(self, a: [i8; N], b: [i8; N]) -> [i8; N] {
        std::array::from_fn(|k| a[k].max(b[k]))
    }

    #[inline(always)]
    fn lookup32_i8(self, table: &[i8; 32], index: [i8; N]) -> [i8; N] {
        std::array::from_fn(|k| table[(index[k] & 31) as usize])
    }

    fn transpose_i8(self, rows: &[&[i8]], offset: usize, out: &mut [i8]) -> bool {
        transpose_scalar(N, rows, offset, out)
    }

    #[inline(always)]
    fn store_i8_as_i16(self, dst: &mut [i16], value: [i8; N]) {
        for (dst, &value) in dst[..N].iter_mut().zip(&value) {
            *dst = i16::from(value);
        }
    }

    // `I32` holds `MAX_I32_LANES` values (a length of `N / 4` would need
    // generic const expressions); only the first `I32_LANES` are loaded and
    // stored, the others stay inert.
    type I32 = [i32; MAX_I32_LANES];
    const I32_LANES: usize = {
        assert!(N % 4 == 0 && N / 4 <= MAX_I32_LANES);
        N / 4
    };

    #[inline(always)]
    fn splat_i32(self, value: i32) -> [i32; MAX_I32_LANES] {
        [value; MAX_I32_LANES]
    }

    #[inline(always)]
    fn load_i32(self, src: &[i32]) -> [i32; MAX_I32_LANES] {
        let mut value = [0; MAX_I32_LANES];
        value[..Self::I32_LANES].copy_from_slice(&src[..Self::I32_LANES]);
        value
    }

    #[inline(always)]
    fn store_i32(self, dst: &mut [i32], value: [i32; MAX_I32_LANES]) {
        dst[..Self::I32_LANES].copy_from_slice(&value[..Self::I32_LANES]);
    }

    #[inline(always)]
    fn add_i32(self, a: [i32; MAX_I32_LANES], b: [i32; MAX_I32_LANES]) -> [i32; MAX_I32_LANES] {
        std::array::from_fn(|k| a[k].wrapping_add(b[k]))
    }

    #[inline(always)]
    fn sub_i32(self, a: [i32; MAX_I32_LANES], b: [i32; MAX_I32_LANES]) -> [i32; MAX_I32_LANES] {
        std::array::from_fn(|k| a[k].wrapping_sub(b[k]))
    }

    #[inline(always)]
    fn max_i32(self, a: [i32; MAX_I32_LANES], b: [i32; MAX_I32_LANES]) -> [i32; MAX_I32_LANES] {
        std::array::from_fn(|k| a[k].max(b[k]))
    }

    #[inline(always)]
    fn select_i32(
        self,
        mask: [i32; MAX_I32_LANES],
        a: [i32; MAX_I32_LANES],
        b: [i32; MAX_I32_LANES],
    ) -> [i32; MAX_I32_LANES] {
        std::array::from_fn(|k| (mask[k] & a[k]) | (!mask[k] & b[k]))
    }
}

fn transpose_scalar(width: usize, rows: &[&[i8]], offset: usize, out: &mut [i8]) -> bool {
    assert!(out.len() >= width * width);
    if !rows_fit(rows, offset, width) {
        return false;
    }
    let row0 = width - rows.len();
    for column in 0..width {
        let out_column = &mut out[column * width..][..width];
        out_column[..row0].fill(0);
        for (dst, row) in out_column[row0..].iter_mut().zip(rows) {
            *dst = row[offset + column];
        }
    }
    true
}

/// Whether a `width`-lane transpose may read `offset..offset + width` of
/// every row (at most `width` rows).
#[inline(always)]
fn rows_fit(rows: &[&[i8]], offset: usize, width: usize) -> bool {
    assert!(rows.len() <= width);
    rows.iter().all(|row| row.len().checked_sub(offset).is_some_and(|rest| rest >= width))
}

#[cfg(target_arch = "aarch64")]
pub(crate) use neon::Neon;

#[cfg(target_arch = "aarch64")]
mod neon {
    use super::{SimdKernel, SimdLevel};
    use std::arch::aarch64::*;

    /// AArch64 Advanced SIMD (16 byte lanes).
    #[derive(Clone, Copy, Debug)]
    pub(crate) struct Neon(());

    // SAFETY (every `unsafe` block below): a `Neon` value exists only if
    // NEON is available; pointer accesses are bounds-checked first.
    impl SimdLevel for Neon {
        type I8 = int8x16_t;
        const I8_LANES: usize = 16;
        type ByteBlock = [i8; 16 * 16];

        fn detect() -> Option<Self> {
            crate::util::simd::neon().then_some(Neon(()))
        }

        #[inline(always)]
        unsafe fn assume_supported() -> Self {
            Neon(())
        }

        #[inline(always)]
        fn vectorize<K: SimdKernel>(self, kernel: K) -> K::Output {
            #[target_feature(enable = "neon")]
            unsafe fn trampoline<K: SimdKernel>(level: Neon, kernel: K) -> K::Output {
                kernel.run(level)
            }
            unsafe { trampoline(self, kernel) }
        }

        #[inline(always)]
        fn byte_block(self) -> Self::ByteBlock {
            [0; 16 * 16]
        }

        #[inline(always)]
        fn splat_i8(self, value: i8) -> int8x16_t {
            unsafe { vdupq_n_s8(value) }
        }

        #[inline(always)]
        fn load_i8(self, src: &[i8]) -> int8x16_t {
            assert!(src.len() >= 16);
            unsafe { vld1q_s8(src.as_ptr()) }
        }

        #[inline(always)]
        fn store_i8(self, dst: &mut [i8], value: int8x16_t) {
            assert!(dst.len() >= 16);
            unsafe { vst1q_s8(dst.as_mut_ptr(), value) }
        }

        #[inline(always)]
        fn and_i8(self, a: int8x16_t, b: int8x16_t) -> int8x16_t {
            unsafe { vandq_s8(a, b) }
        }

        #[inline(always)]
        fn adds_i8(self, a: int8x16_t, b: int8x16_t) -> int8x16_t {
            unsafe { vqaddq_s8(a, b) }
        }

        #[inline(always)]
        fn max_i8(self, a: int8x16_t, b: int8x16_t) -> int8x16_t {
            unsafe { vmaxq_s8(a, b) }
        }

        #[inline(always)]
        fn lookup32_i8(self, table: &[i8; 32], index: int8x16_t) -> int8x16_t {
            // Two one-register lookups and a select measured faster than
            // `vqtbl2q_s8` on Apple cores (`work/simd-eval`).
            unsafe {
                let index = vandq_s8(index, vdupq_n_s8(31));
                let low_index = vreinterpretq_u8_s8(vandq_s8(index, vdupq_n_s8(15)));
                let low = vqtbl1q_s8(vld1q_s8(table.as_ptr()), low_index);
                let high = vqtbl1q_s8(vld1q_s8(table.as_ptr().add(16)), low_index);
                vbslq_s8(vcgeq_s8(index, vdupq_n_s8(16)), high, low)
            }
        }

        #[inline(always)]
        fn transpose_i8(self, rows: &[&[i8]], offset: usize, out: &mut [i8]) -> bool {
            assert!(out.len() >= 16 * 16);
            if !super::rows_fit(rows, offset, 16) {
                return false;
            }
            // SAFETY: every row has `offset + 16` readable bytes.
            unsafe { crate::util::simd::transpose_16_neon(rows, rows.len(), offset, out) };
            true
        }

        #[inline(always)]
        fn store_i8_as_i16(self, dst: &mut [i16], value: int8x16_t) {
            assert!(dst.len() >= 16);
            unsafe {
                vst1q_s16(dst.as_mut_ptr(), vmovl_s8(vget_low_s8(value)));
                vst1q_s16(dst.as_mut_ptr().add(8), vmovl_high_s8(value));
            }
        }

        type I32 = int32x4_t;
        const I32_LANES: usize = 4;

        #[inline(always)]
        fn splat_i32(self, value: i32) -> int32x4_t {
            unsafe { vdupq_n_s32(value) }
        }

        #[inline(always)]
        fn load_i32(self, src: &[i32]) -> int32x4_t {
            assert!(src.len() >= 4);
            unsafe { vld1q_s32(src.as_ptr()) }
        }

        #[inline(always)]
        fn store_i32(self, dst: &mut [i32], value: int32x4_t) {
            assert!(dst.len() >= 4);
            unsafe { vst1q_s32(dst.as_mut_ptr(), value) }
        }

        #[inline(always)]
        fn add_i32(self, a: int32x4_t, b: int32x4_t) -> int32x4_t {
            unsafe { vaddq_s32(a, b) }
        }

        #[inline(always)]
        fn sub_i32(self, a: int32x4_t, b: int32x4_t) -> int32x4_t {
            unsafe { vsubq_s32(a, b) }
        }

        #[inline(always)]
        fn max_i32(self, a: int32x4_t, b: int32x4_t) -> int32x4_t {
            unsafe { vmaxq_s32(a, b) }
        }

        #[inline(always)]
        fn select_i32(self, mask: int32x4_t, a: int32x4_t, b: int32x4_t) -> int32x4_t {
            unsafe { vbslq_s32(vreinterpretq_u32_s32(mask), a, b) }
        }
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
pub(crate) use x86::{Avx2, Sse41};

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
mod x86 {
    use super::{SimdKernel, SimdLevel};
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    /// x86 SSE2 + SSSE3 + SSE4.1 (16 byte lanes).
    #[derive(Clone, Copy, Debug)]
    pub(crate) struct Sse41(());

    /// x86 AVX2 (32 byte lanes).
    #[derive(Clone, Copy, Debug)]
    pub(crate) struct Avx2(());

    // SAFETY (every `unsafe` block below): a `Sse41` value exists only if
    // SSSE3 and SSE4.1 are available; pointer accesses are bounds-checked.
    impl SimdLevel for Sse41 {
        type I8 = __m128i;
        const I8_LANES: usize = 16;
        type ByteBlock = [i8; 16 * 16];

        fn detect() -> Option<Self> {
            (crate::util::simd::ssse3() && crate::util::simd::sse41()).then_some(Sse41(()))
        }

        #[inline(always)]
        unsafe fn assume_supported() -> Self {
            Sse41(())
        }

        #[inline(always)]
        fn vectorize<K: SimdKernel>(self, kernel: K) -> K::Output {
            #[target_feature(enable = "sse2,ssse3,sse4.1")]
            unsafe fn trampoline<K: SimdKernel>(level: Sse41, kernel: K) -> K::Output {
                kernel.run(level)
            }
            unsafe { trampoline(self, kernel) }
        }

        #[inline(always)]
        fn byte_block(self) -> Self::ByteBlock {
            [0; 16 * 16]
        }

        #[inline(always)]
        fn splat_i8(self, value: i8) -> __m128i {
            unsafe { _mm_set1_epi8(value) }
        }

        #[inline(always)]
        fn load_i8(self, src: &[i8]) -> __m128i {
            assert!(src.len() >= 16);
            unsafe { _mm_loadu_si128(src.as_ptr().cast()) }
        }

        #[inline(always)]
        fn store_i8(self, dst: &mut [i8], value: __m128i) {
            assert!(dst.len() >= 16);
            unsafe { _mm_storeu_si128(dst.as_mut_ptr().cast(), value) }
        }

        #[inline(always)]
        fn and_i8(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_and_si128(a, b) }
        }

        #[inline(always)]
        fn adds_i8(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_adds_epi8(a, b) }
        }

        #[inline(always)]
        fn max_i8(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_max_epi8(a, b) }
        }

        #[inline(always)]
        fn lookup32_i8(self, table: &[i8; 32], index: __m128i) -> __m128i {
            unsafe {
                // Bit 7 clear, so `pshufb` selects byte `index & 15`; bit 4
                // (moved to bit 7) picks the high half.
                let index = _mm_and_si128(index, _mm_set1_epi8(31));
                let low = _mm_shuffle_epi8(_mm_loadu_si128(table.as_ptr().cast()), index);
                let high = _mm_shuffle_epi8(_mm_loadu_si128(table.as_ptr().add(16).cast()), index);
                let high_lanes = _mm_slli_epi16(_mm_and_si128(index, _mm_set1_epi8(0x10)), 3);
                _mm_blendv_epi8(low, high, high_lanes)
            }
        }

        #[inline(always)]
        fn transpose_i8(self, rows: &[&[i8]], offset: usize, out: &mut [i8]) -> bool {
            assert!(out.len() >= 16 * 16);
            if !super::rows_fit(rows, offset, 16) {
                return false;
            }
            // SAFETY: every row has `offset + 16` readable bytes.
            unsafe { crate::util::simd::transpose_16_sse2(rows, rows.len(), offset, out) };
            true
        }

        #[inline(always)]
        fn store_i8_as_i16(self, dst: &mut [i16], value: __m128i) {
            assert!(dst.len() >= 16);
            unsafe {
                let dst = dst.as_mut_ptr();
                _mm_storeu_si128(dst.cast(), _mm_cvtepi8_epi16(value));
                _mm_storeu_si128(dst.add(8).cast(), _mm_cvtepi8_epi16(_mm_srli_si128(value, 8)));
            }
        }

        type I32 = __m128i;
        const I32_LANES: usize = 4;

        #[inline(always)]
        fn splat_i32(self, value: i32) -> __m128i {
            unsafe { _mm_set1_epi32(value) }
        }

        #[inline(always)]
        fn load_i32(self, src: &[i32]) -> __m128i {
            assert!(src.len() >= 4);
            unsafe { _mm_loadu_si128(src.as_ptr().cast()) }
        }

        #[inline(always)]
        fn store_i32(self, dst: &mut [i32], value: __m128i) {
            assert!(dst.len() >= 4);
            unsafe { _mm_storeu_si128(dst.as_mut_ptr().cast(), value) }
        }

        #[inline(always)]
        fn add_i32(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_add_epi32(a, b) }
        }

        #[inline(always)]
        fn sub_i32(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_sub_epi32(a, b) }
        }

        #[inline(always)]
        fn max_i32(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_max_epi32(a, b) }
        }

        #[inline(always)]
        fn select_i32(self, mask: __m128i, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_or_si128(_mm_and_si128(mask, a), _mm_andnot_si128(mask, b)) }
        }
    }

    // SAFETY (every `unsafe` block below): an `Avx2` value exists only if
    // AVX2 is available; pointer accesses are bounds-checked.
    impl SimdLevel for Avx2 {
        type I8 = __m256i;
        const I8_LANES: usize = 32;
        type ByteBlock = [i8; 32 * 32];

        fn detect() -> Option<Self> {
            crate::util::simd::avx2().then_some(Avx2(()))
        }

        #[inline(always)]
        unsafe fn assume_supported() -> Self {
            Avx2(())
        }

        #[inline(always)]
        fn vectorize<K: SimdKernel>(self, kernel: K) -> K::Output {
            #[target_feature(enable = "avx2")]
            unsafe fn trampoline<K: SimdKernel>(level: Avx2, kernel: K) -> K::Output {
                kernel.run(level)
            }
            unsafe { trampoline(self, kernel) }
        }

        #[inline(always)]
        fn byte_block(self) -> Self::ByteBlock {
            [0; 32 * 32]
        }

        #[inline(always)]
        fn splat_i8(self, value: i8) -> __m256i {
            unsafe { _mm256_set1_epi8(value) }
        }

        #[inline(always)]
        fn load_i8(self, src: &[i8]) -> __m256i {
            assert!(src.len() >= 32);
            unsafe { _mm256_loadu_si256(src.as_ptr().cast()) }
        }

        #[inline(always)]
        fn store_i8(self, dst: &mut [i8], value: __m256i) {
            assert!(dst.len() >= 32);
            unsafe { _mm256_storeu_si256(dst.as_mut_ptr().cast(), value) }
        }

        #[inline(always)]
        fn and_i8(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_and_si256(a, b) }
        }

        #[inline(always)]
        fn adds_i8(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_adds_epi8(a, b) }
        }

        #[inline(always)]
        fn max_i8(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_max_epi8(a, b) }
        }

        #[inline(always)]
        fn lookup32_i8(self, table: &[i8; 32], index: __m256i) -> __m256i {
            unsafe {
                // `vpshufb` looks up within each 128-bit half, so both halves
                // carry the same 16-entry table. Bit 4 of the index (moved to
                // bit 7, which makes `vpshufb` return zero) steers every lane
                // to exactly one of the two lookups, so OR merges them.
                let index = _mm256_and_si256(index, _mm256_set1_epi8(31));
                let low_table = _mm256_broadcastsi128_si256(_mm_loadu_si128(table.as_ptr().cast()));
                let high_table =
                    _mm256_broadcastsi128_si256(_mm_loadu_si128(table.as_ptr().add(16).cast()));
                let high_lanes =
                    _mm256_slli_epi16(_mm256_and_si256(index, _mm256_set1_epi8(0x10)), 3);
                let low_index = _mm256_or_si256(index, high_lanes);
                let high_index =
                    _mm256_or_si256(index, _mm256_xor_si256(high_lanes, _mm256_set1_epi8(i8::MIN)));
                _mm256_or_si256(
                    _mm256_shuffle_epi8(low_table, low_index),
                    _mm256_shuffle_epi8(high_table, high_index),
                )
            }
        }

        #[inline(always)]
        fn transpose_i8(self, rows: &[&[i8]], offset: usize, out: &mut [i8]) -> bool {
            assert!(out.len() >= 32 * 32);
            if !super::rows_fit(rows, offset, 32) {
                return false;
            }
            let mut pointers = [std::ptr::null(); 32];
            for (pointer, row) in pointers.iter_mut().zip(rows) {
                *pointer = row.as_ptr();
            }
            // SAFETY: every row has `offset + 32` readable bytes.
            unsafe {
                crate::util::simd::transpose_32_avx2(&pointers[..rows.len()], rows.len(), offset, out)
            };
            true
        }

        #[inline(always)]
        fn store_i8_as_i16(self, dst: &mut [i16], value: __m256i) {
            assert!(dst.len() >= 32);
            unsafe {
                let dst = dst.as_mut_ptr();
                let low = _mm256_cvtepi8_epi16(_mm256_castsi256_si128(value));
                let high = _mm256_cvtepi8_epi16(_mm256_extracti128_si256(value, 1));
                _mm256_storeu_si256(dst.cast(), low);
                _mm256_storeu_si256(dst.add(16).cast(), high);
            }
        }

        type I32 = __m256i;
        const I32_LANES: usize = 8;

        #[inline(always)]
        fn splat_i32(self, value: i32) -> __m256i {
            unsafe { _mm256_set1_epi32(value) }
        }

        #[inline(always)]
        fn load_i32(self, src: &[i32]) -> __m256i {
            assert!(src.len() >= 8);
            unsafe { _mm256_loadu_si256(src.as_ptr().cast()) }
        }

        #[inline(always)]
        fn store_i32(self, dst: &mut [i32], value: __m256i) {
            assert!(dst.len() >= 8);
            unsafe { _mm256_storeu_si256(dst.as_mut_ptr().cast(), value) }
        }

        #[inline(always)]
        fn add_i32(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_add_epi32(a, b) }
        }

        #[inline(always)]
        fn sub_i32(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_sub_epi32(a, b) }
        }

        #[inline(always)]
        fn max_i32(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_max_epi32(a, b) }
        }

        #[inline(always)]
        fn select_i32(self, mask: __m256i, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_or_si256(_mm256_and_si256(mask, a), _mm256_andnot_si256(mask, b)) }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Runs every operation on fixed inputs and returns the stored lanes, so
    /// a level can be compared with `Portable` of the same width.
    struct Ops<'a> {
        a: &'a [i8],
        b: &'a [i8],
        table: &'a [i8; 32],
    }

    impl SimdKernel for Ops<'_> {
        type Output = Vec<Vec<i8>>;

        #[inline(always)]
        fn run<L: SimdLevel>(self, level: L) -> Vec<Vec<i8>> {
            let a = level.load_i8(self.a);
            let b = level.load_i8(self.b);
            let results = [
                level.splat_i8(-7),
                level.and_i8(a, b),
                level.adds_i8(a, b),
                level.max_i8(a, b),
                level.lookup32_i8(self.table, a),
            ];
            results
                .iter()
                .map(|&value| {
                    let mut bytes = vec![0; L::I8_LANES];
                    level.store_i8(&mut bytes, value);
                    bytes
                })
                .collect()
        }
    }

    /// The `i32` operations and the widening store on fixed inputs: the
    /// stored `I32_LANES` lanes of each result, then the widened `a`.
    struct Ops32<'a> {
        a: &'a [i32],
        b: &'a [i32],
        mask: &'a [i32],
        bytes: &'a [i8],
    }

    impl SimdKernel for Ops32<'_> {
        type Output = (Vec<Vec<i32>>, Vec<i16>);

        #[inline(always)]
        fn run<L: SimdLevel>(self, level: L) -> Self::Output {
            let a = level.load_i32(self.a);
            let b = level.load_i32(self.b);
            let mask = level.load_i32(self.mask);
            let results = [
                level.splat_i32(-123_456),
                level.add_i32(a, b),
                level.sub_i32(a, b),
                level.max_i32(a, b),
                level.select_i32(mask, a, b),
            ];
            let words = results
                .iter()
                .map(|&value| {
                    let mut words = vec![0; L::I32_LANES];
                    level.store_i32(&mut words, value);
                    words
                })
                .collect();
            let mut widened = vec![0; L::I8_LANES];
            level.store_i8_as_i16(&mut widened, level.load_i8(self.bytes));
            (words, widened)
        }
    }

    fn inputs32(lanes: usize, seed: u32) -> (Vec<i32>, Vec<i32>, Vec<i32>) {
        let mut x = seed.wrapping_mul(2_246_822_519).wrapping_add(7);
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 17;
            x ^= x << 5;
            x as i32
        };
        let mut a: Vec<i32> = (0..lanes).map(|_| next()).collect();
        let b: Vec<i32> = (0..lanes).map(|_| next()).collect();
        // Wrapping edges, and masks that are not all ones or zero.
        a[0] = i32::MAX;
        a[1] = i32::MIN;
        let mask = (0..lanes)
            .map(|k| match k % 3 {
                0 => -1,
                1 => 0,
                _ => next(),
            })
            .collect();
        (a, b, mask)
    }

    fn check_level32<L: SimdLevel>(level: L) {
        for seed in 0..64 {
            let (a, b, mask) = inputs32(L::I32_LANES, seed);
            let (bytes, _, _) = inputs(L::I8_LANES, seed);
            let ops = || Ops32 { a: &a, b: &b, mask: &mask, bytes: &bytes };
            let actual = level.vectorize(ops());
            let expected = match L::I8_LANES {
                16 => Portable::<16>.vectorize(ops()),
                32 => Portable::<32>.vectorize(ops()),
                width => panic!("no portable reference for {width} lanes"),
            };
            assert_eq!(actual, expected, "seed {seed}");
        }
    }

    fn inputs(width: usize, seed: u32) -> (Vec<i8>, Vec<i8>, [i8; 32]) {
        let mut x = seed.wrapping_mul(2_654_435_761).wrapping_add(1);
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 17;
            x ^= x << 5;
            x as i8
        };
        let mut a: Vec<i8> = (0..width).map(|_| next()).collect();
        let b: Vec<i8> = (0..width).map(|_| next()).collect();
        // Saturation edges in both directions.
        a[0] = 127;
        a[1] = -128;
        let table = std::array::from_fn(|_| next());
        (a, b, table)
    }

    fn check_level<L: SimdLevel>(level: L) {
        for seed in 0..64 {
            let (a, b, table) = inputs(L::I8_LANES, seed);
            let actual = level.vectorize(Ops { a: &a, b: &b, table: &table });
            let expected = match L::I8_LANES {
                16 => Portable::<16>.vectorize(Ops { a: &a, b: &b, table: &table }),
                32 => Portable::<32>.vectorize(Ops { a: &a, b: &b, table: &table }),
                width => panic!("no portable reference for {width} lanes"),
            };
            assert_eq!(actual, expected, "seed {seed}");
        }
    }

    fn check_transpose<L: SimdLevel>(level: L) {
        let width = L::I8_LANES;
        let data: Vec<Vec<i8>> = (0..width)
            .map(|r| (0..width + 5).map(|c| (r * 41 + c * 3) as i8).collect())
            .collect();
        for n in 0..=width {
            for offset in [0, 5] {
                let rows: Vec<&[i8]> = data[..n].iter().map(Vec::as_slice).collect();
                let mut actual = vec![99; width * width];
                let mut expected = vec![99; width * width];
                assert!(level.transpose_i8(&rows, offset, &mut actual));
                assert!(transpose_scalar(width, &rows, offset, &mut expected));
                assert_eq!(actual, expected, "n={n} offset={offset}");
                if n > 0 {
                    let mut untouched = vec![99; width * width];
                    assert!(!level.transpose_i8(&rows, offset + 6, &mut untouched));
                    assert!(untouched.iter().all(|&v| v == 99));
                }
            }
        }
    }

    #[test]
    fn portable_ops_follow_scalar_semantics() {
        let (a, b, table) = inputs(16, 7);
        let out = Portable::<16>.vectorize(Ops { a: &a, b: &b, table: &table });
        for k in 0..16 {
            assert_eq!(out[0][k], -7);
            assert_eq!(out[1][k], a[k] & b[k]);
            assert_eq!(out[2][k], a[k].saturating_add(b[k]));
            assert_eq!(out[3][k], a[k].max(b[k]));
            assert_eq!(out[4][k], table[(a[k] & 31) as usize]);
        }
        check_transpose(Portable::<16>);
        check_transpose(Portable::<32>);

        for width in [16, 32] {
            let (a, b, mask) = inputs32(width / 4, 3);
            let (bytes, _, _) = inputs(width, 3);
            let ops = Ops32 { a: &a, b: &b, mask: &mask, bytes: &bytes };
            let (words, widened) = if width == 16 {
                Portable::<16>.vectorize(ops)
            } else {
                Portable::<32>.vectorize(ops)
            };
            assert_eq!(words.iter().map(Vec::len).collect::<Vec<_>>(), [width / 4; 5]);
            for k in 0..width / 4 {
                assert_eq!(words[0][k], -123_456);
                assert_eq!(words[1][k], a[k].wrapping_add(b[k]));
                assert_eq!(words[2][k], a[k].wrapping_sub(b[k]));
                assert_eq!(words[3][k], a[k].max(b[k]));
                assert_eq!(words[4][k], (mask[k] & a[k]) | (!mask[k] & b[k]));
            }
            assert!(widened.iter().zip(&bytes).all(|(&w, &b)| w == i16::from(b)));
        }
    }

    #[test]
    fn every_available_level_matches_portable() {
        #[cfg(target_arch = "aarch64")]
        if let Some(level) = Neon::detect() {
            check_level(level);
            check_level32(level);
            check_transpose(level);
        }
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        {
            if let Some(level) = Sse41::detect() {
                check_level(level);
                check_level32(level);
                check_transpose(level);
            }
            if let Some(level) = Avx2::detect() {
                check_level(level);
                check_level32(level);
                check_transpose(level);
            }
        }
    }

    #[test]
    fn best_level_follows_the_predicates() {
        let lanes = best_i8_lanes();
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        assert_eq!(lanes, if crate::util::simd::avx2() { 32 } else { 16 });
        #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
        assert_eq!(lanes, 16);
        assert_eq!(best_i32_lanes(), lanes / 4);
    }
}
