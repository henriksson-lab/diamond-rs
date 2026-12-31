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
    /// The lanes of [`lookup32_i8`](Self::lookup32_i8), for profile
    /// construction (one index vector looked up in many tables). NEON uses
    /// one two-register `tbl` here, which measured faster for this pattern
    /// (round 5 endpoint profiles); `lookup32_i8` keeps two one-register
    /// lookups, faster where the index changes with the table.
    #[inline(always)]
    fn profile_lookup32_i8(self, table: &[i8; 32], index: Self::I8) -> Self::I8 {
        self.lookup32_i8(table, index)
    }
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
    /// Lane-wise `a == b` as all ones or zero.
    fn eq_i8(self, a: Self::I8, b: Self::I8) -> Self::I8;
    /// Lane-wise `i8::wrapping_sub`.
    fn sub_i8(self, a: Self::I8, b: Self::I8) -> Self::I8;
    /// Sum of all lanes read as unsigned bytes.
    fn sum_u8(self, value: Self::I8) -> u32;
    /// Bit `k` set iff lane `k` is negative.
    fn negative_lanes_i8(self, value: Self::I8) -> u32;
    /// Lane-wise `i8::saturating_sub`.
    fn subs_i8(self, a: Self::I8, b: Self::I8) -> Self::I8;
    /// Lane-wise `if a == b { if_equal } else { otherwise }`.
    fn select_eq_i8(self, a: Self::I8, b: Self::I8, if_equal: Self::I8, otherwise: Self::I8) -> Self::I8;

    fn or_i8(self, a: Self::I8, b: Self::I8) -> Self::I8;
    /// Lane-wise `!a & b`.
    fn andnot_i8(self, a: Self::I8, b: Self::I8) -> Self::I8;
    /// Lane-wise `i8::wrapping_add`.
    fn add_i8(self, a: Self::I8, b: Self::I8) -> Self::I8;
    /// Lane-wise `a > b` (signed) as all ones or zero.
    fn gt_i8(self, a: Self::I8, b: Self::I8) -> Self::I8;
    /// Lane-wise bit select `(mask & a) | (!mask & b)`.
    fn select_i8(self, mask: Self::I8, a: Self::I8, b: Self::I8) -> Self::I8;
    /// Whether any lane is negative.
    fn any_negative_i8(self, value: Self::I8) -> bool;
    /// `acc | (cmp & bits)` lane-wise, for `acc` with every bit of `bits`
    /// clear (then it equals the bit select of `cmp` and `acc` by `bits`,
    /// which NEON does in one instruction). Other `acc` are a contract
    /// violation: levels may differ there.
    fn set_bits_i8(self, acc: Self::I8, cmp: Self::I8, bits: Self::I8) -> Self::I8;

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
    /// Lane-wise `a == b` as all ones or zero.
    fn eq_i32(self, a: Self::I32, b: Self::I32) -> Self::I32;
    /// Lane-wise `a > b` (signed) as all ones or zero.
    fn gt_i32(self, a: Self::I32, b: Self::I32) -> Self::I32;
    /// Lane-wise `a >= b` (signed) as all ones or zero.
    fn ge_i32(self, a: Self::I32, b: Self::I32) -> Self::I32;
    fn and_i32(self, a: Self::I32, b: Self::I32) -> Self::I32;
    /// Lane-wise arithmetic shift right by one (`a >> 1`).
    fn shr1_i32(self, a: Self::I32) -> Self::I32;
    /// Lane `k` takes lane `k - 1` of `a`; lane 0 takes the last lane
    /// (`I32_LANES - 1`) of `fill` (crosses the 128-bit halves on AVX2).
    fn shift_lanes_up_i32(self, a: Self::I32, fill: Self::I32) -> Self::I32;
    /// Lane `k` takes lane `k + 1` of `a`; the last lane takes lane 0 of
    /// `fill`.
    fn shift_lanes_down_i32(self, a: Self::I32, fill: Self::I32) -> Self::I32;

    /// The level's native vector of `f32` lanes, as many as `I32_LANES`.
    /// Every op is one IEEE operation per lane (no fused multiply-add), so
    /// results do not depend on the level.
    type F32: Copy;

    fn splat_f32(self, value: f32) -> Self::F32;
    /// The first `I32_LANES` values of `src` (panics if shorter).
    fn load_f32(self, src: &[f32]) -> Self::F32;
    /// Store all lanes to the first `I32_LANES` elements of `dst` (panics if
    /// shorter).
    fn store_f32(self, dst: &mut [f32], value: Self::F32);
    /// Lane-wise `a + b`.
    fn add_f32(self, a: Self::F32, b: Self::F32) -> Self::F32;
    /// Lane-wise `a * b` (rounded; never fused with a later add).
    fn mul_f32(self, a: Self::F32, b: Self::F32) -> Self::F32;
    /// `acc` plus each group of four lanes in lane order, every group summed
    /// pairwise: `acc += (v[0] + v[1]) + (v[2] + v[3])`, then the next group
    /// (AVX2: the low half first). The same rounding at every level.
    fn add_quad_sums_f32(self, acc: f32, v: Self::F32) -> f32;

    /// The level's native vector of `I16_LANES` signed 16-bit lanes.
    type I16: Copy;
    const I16_LANES: usize;

    fn splat_i16(self, value: i16) -> Self::I16;
    /// The first `I16_LANES` values of `src` (panics if shorter).
    fn load_i16(self, src: &[i16]) -> Self::I16;
    /// Store all lanes to the first `I16_LANES` elements of `dst` (panics if
    /// shorter).
    fn store_i16(self, dst: &mut [i16], value: Self::I16);
    /// Lane-wise `i16::saturating_add`.
    fn adds_i16(self, a: Self::I16, b: Self::I16) -> Self::I16;
    /// Lane-wise `i16::saturating_sub`.
    fn subs_i16(self, a: Self::I16, b: Self::I16) -> Self::I16;
    /// Lane-wise signed maximum.
    fn max_i16(self, a: Self::I16, b: Self::I16) -> Self::I16;
    fn and_i16(self, a: Self::I16, b: Self::I16) -> Self::I16;
    fn or_i16(self, a: Self::I16, b: Self::I16) -> Self::I16;
    /// Lane-wise bit select `(mask & a) | (!mask & b)`.
    fn select_i16(self, mask: Self::I16, a: Self::I16, b: Self::I16) -> Self::I16;
    /// Lane-wise `a > b` (signed) as all ones or zero.
    fn gt_i16(self, a: Self::I16, b: Self::I16) -> Self::I16;
    /// Lane-wise `a == b` as all ones or zero.
    fn eq_i16(self, a: Self::I16, b: Self::I16) -> Self::I16;
    /// Whether any lane is negative (has its sign bit set).
    fn any_negative_i16(self, value: Self::I16) -> bool;
    /// Bit `k` set iff lane `k` is negative.
    fn negative_lanes_i16(self, value: Self::I16) -> u32;
    /// The first `I16_LANES` byte lanes of `value`, sign-extended.
    fn widen_low_i8(self, value: Self::I8) -> Self::I16;
    /// Byte lanes `I16_LANES..2 * I16_LANES` of `value`, sign-extended.
    fn widen_high_i8(self, value: Self::I8) -> Self::I16;
    /// Lane-wise `if a == b { if_equal } else { otherwise }`.
    fn select_eq_i16(
        self,
        a: Self::I16,
        b: Self::I16,
        if_equal: Self::I16,
        otherwise: Self::I16,
    ) -> Self::I16;
    /// `acc | (cmp & bits)` lane-wise, for `acc` with every bit of `bits`
    /// clear (see [`set_bits_i8`](Self::set_bits_i8)).
    fn set_bits_i16(self, acc: Self::I16, cmp: Self::I16, bits: Self::I16) -> Self::I16;
    /// Store every lane narrowed to a byte with signed saturation in the
    /// first `I16_LANES` bytes of `dst` (panics if shorter).
    fn store_narrow_i16(self, dst: &mut [i8], value: Self::I16);
}

/// Largest `I8_LANES` of any level (AVX2); kernels size stack buffers by it.
pub(crate) const MAX_I8_LANES: usize = 32;

/// Largest `I32_LANES` of any level (AVX2).
pub(crate) const MAX_I32_LANES: usize = MAX_I8_LANES / 4;

/// Largest `I16_LANES` of any level (AVX2).
pub(crate) const MAX_I16_LANES: usize = MAX_I8_LANES / 2;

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

/// Number of `i16` lanes of the level [`dispatch`] uses.
pub(crate) fn best_i16_lanes() -> usize {
    match best() {
        Best::Portable => Portable::<16>::I16_LANES,
        #[cfg(target_arch = "aarch64")]
        Best::Neon => Neon::I16_LANES,
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        Best::Sse41 => Sse41::I16_LANES,
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        Best::Avx2 => Avx2::I16_LANES,
    }
}

/// Whether [`dispatch`] runs a vector instruction set, not [`Portable`].
pub(crate) fn has_vector_level() -> bool {
    !matches!(best(), Best::Portable)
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
        // A function of its own like the vector levels' trampolines, so that
        // in unoptimized builds the frame of [`dispatch`] does not also hold
        // the kernel's `Portable` copy while a vector level runs.
        fn trampoline<const N: usize, K: SimdKernel>(level: Portable<N>, kernel: K) -> K::Output {
            kernel.run(level)
        }
        trampoline(self, kernel)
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

    #[inline(always)]
    fn eq_i8(self, a: [i8; N], b: [i8; N]) -> [i8; N] {
        std::array::from_fn(|k| -i8::from(a[k] == b[k]))
    }

    #[inline(always)]
    fn sub_i8(self, a: [i8; N], b: [i8; N]) -> [i8; N] {
        std::array::from_fn(|k| a[k].wrapping_sub(b[k]))
    }

    #[inline(always)]
    fn sum_u8(self, value: [i8; N]) -> u32 {
        value.iter().map(|&x| u32::from(x as u8)).sum()
    }

    #[inline(always)]
    fn negative_lanes_i8(self, value: [i8; N]) -> u32 {
        value
            .iter()
            .enumerate()
            .fold(0, |bits, (k, &x)| bits | (u32::from(x < 0) << k))
    }

    #[inline(always)]
    fn subs_i8(self, a: [i8; N], b: [i8; N]) -> [i8; N] {
        std::array::from_fn(|k| a[k].saturating_sub(b[k]))
    }

    #[inline(always)]
    fn select_eq_i8(self, a: [i8; N], b: [i8; N], if_equal: [i8; N], otherwise: [i8; N]) -> [i8; N] {
        std::array::from_fn(|k| if a[k] == b[k] { if_equal[k] } else { otherwise[k] })
    }

    #[inline(always)]
    fn or_i8(self, a: [i8; N], b: [i8; N]) -> [i8; N] {
        std::array::from_fn(|k| a[k] | b[k])
    }

    #[inline(always)]
    fn andnot_i8(self, a: [i8; N], b: [i8; N]) -> [i8; N] {
        std::array::from_fn(|k| !a[k] & b[k])
    }

    #[inline(always)]
    fn add_i8(self, a: [i8; N], b: [i8; N]) -> [i8; N] {
        std::array::from_fn(|k| a[k].wrapping_add(b[k]))
    }

    #[inline(always)]
    fn gt_i8(self, a: [i8; N], b: [i8; N]) -> [i8; N] {
        std::array::from_fn(|k| -i8::from(a[k] > b[k]))
    }

    #[inline(always)]
    fn select_i8(self, mask: [i8; N], a: [i8; N], b: [i8; N]) -> [i8; N] {
        std::array::from_fn(|k| (mask[k] & a[k]) | (!mask[k] & b[k]))
    }

    #[inline(always)]
    fn any_negative_i8(self, value: [i8; N]) -> bool {
        value.iter().any(|&x| x < 0)
    }

    #[inline(always)]
    fn set_bits_i8(self, acc: [i8; N], cmp: [i8; N], bits: [i8; N]) -> [i8; N] {
        std::array::from_fn(|k| acc[k] | (cmp[k] & bits[k]))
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

    #[inline(always)]
    fn eq_i32(self, a: [i32; MAX_I32_LANES], b: [i32; MAX_I32_LANES]) -> [i32; MAX_I32_LANES] {
        std::array::from_fn(|k| -i32::from(a[k] == b[k]))
    }

    #[inline(always)]
    fn gt_i32(self, a: [i32; MAX_I32_LANES], b: [i32; MAX_I32_LANES]) -> [i32; MAX_I32_LANES] {
        std::array::from_fn(|k| -i32::from(a[k] > b[k]))
    }

    #[inline(always)]
    fn ge_i32(self, a: [i32; MAX_I32_LANES], b: [i32; MAX_I32_LANES]) -> [i32; MAX_I32_LANES] {
        std::array::from_fn(|k| -i32::from(a[k] >= b[k]))
    }

    #[inline(always)]
    fn and_i32(self, a: [i32; MAX_I32_LANES], b: [i32; MAX_I32_LANES]) -> [i32; MAX_I32_LANES] {
        std::array::from_fn(|k| a[k] & b[k])
    }

    #[inline(always)]
    fn shr1_i32(self, a: [i32; MAX_I32_LANES]) -> [i32; MAX_I32_LANES] {
        std::array::from_fn(|k| a[k] >> 1)
    }

    // The lane shifts move the first `I32_LANES` lanes; the inert lanes
    // past them keep their values.
    #[inline(always)]
    fn shift_lanes_up_i32(
        self,
        a: [i32; MAX_I32_LANES],
        fill: [i32; MAX_I32_LANES],
    ) -> [i32; MAX_I32_LANES] {
        let n = Self::I32_LANES;
        std::array::from_fn(|k| match k {
            0 => fill[n - 1],
            k if k < n => a[k - 1],
            k => a[k],
        })
    }

    #[inline(always)]
    fn shift_lanes_down_i32(
        self,
        a: [i32; MAX_I32_LANES],
        fill: [i32; MAX_I32_LANES],
    ) -> [i32; MAX_I32_LANES] {
        let n = Self::I32_LANES;
        std::array::from_fn(|k| match k {
            k if k + 1 < n => a[k + 1],
            k if k + 1 == n => fill[0],
            k => a[k],
        })
    }

    type F32 = [f32; MAX_I32_LANES];

    #[inline(always)]
    fn splat_f32(self, value: f32) -> [f32; MAX_I32_LANES] {
        [value; MAX_I32_LANES]
    }

    #[inline(always)]
    fn load_f32(self, src: &[f32]) -> [f32; MAX_I32_LANES] {
        let mut value = [0.0; MAX_I32_LANES];
        value[..Self::I32_LANES].copy_from_slice(&src[..Self::I32_LANES]);
        value
    }

    #[inline(always)]
    fn store_f32(self, dst: &mut [f32], value: [f32; MAX_I32_LANES]) {
        dst[..Self::I32_LANES].copy_from_slice(&value[..Self::I32_LANES]);
    }

    #[inline(always)]
    fn add_f32(self, a: [f32; MAX_I32_LANES], b: [f32; MAX_I32_LANES]) -> [f32; MAX_I32_LANES] {
        std::array::from_fn(|k| a[k] + b[k])
    }

    #[inline(always)]
    fn mul_f32(self, a: [f32; MAX_I32_LANES], b: [f32; MAX_I32_LANES]) -> [f32; MAX_I32_LANES] {
        std::array::from_fn(|k| a[k] * b[k])
    }

    #[inline(always)]
    fn add_quad_sums_f32(self, acc: f32, v: [f32; MAX_I32_LANES]) -> f32 {
        v[..Self::I32_LANES]
            .chunks_exact(4)
            .fold(acc, |acc, q| acc + ((q[0] + q[1]) + (q[2] + q[3])))
    }

    // `I16` holds `MAX_I16_LANES` values, like `I32`; the lanes past
    // `I16_LANES` are computed but never loaded, stored or tested.
    type I16 = [i16; MAX_I16_LANES];
    const I16_LANES: usize = {
        assert!(N % 2 == 0 && N / 2 <= MAX_I16_LANES);
        N / 2
    };

    #[inline(always)]
    fn splat_i16(self, value: i16) -> [i16; MAX_I16_LANES] {
        [value; MAX_I16_LANES]
    }

    #[inline(always)]
    fn load_i16(self, src: &[i16]) -> [i16; MAX_I16_LANES] {
        let mut value = [0; MAX_I16_LANES];
        value[..Self::I16_LANES].copy_from_slice(&src[..Self::I16_LANES]);
        value
    }

    #[inline(always)]
    fn store_i16(self, dst: &mut [i16], value: [i16; MAX_I16_LANES]) {
        dst[..Self::I16_LANES].copy_from_slice(&value[..Self::I16_LANES]);
    }

    #[inline(always)]
    fn adds_i16(self, a: [i16; MAX_I16_LANES], b: [i16; MAX_I16_LANES]) -> [i16; MAX_I16_LANES] {
        std::array::from_fn(|k| a[k].saturating_add(b[k]))
    }

    #[inline(always)]
    fn subs_i16(self, a: [i16; MAX_I16_LANES], b: [i16; MAX_I16_LANES]) -> [i16; MAX_I16_LANES] {
        std::array::from_fn(|k| a[k].saturating_sub(b[k]))
    }

    #[inline(always)]
    fn max_i16(self, a: [i16; MAX_I16_LANES], b: [i16; MAX_I16_LANES]) -> [i16; MAX_I16_LANES] {
        std::array::from_fn(|k| a[k].max(b[k]))
    }

    #[inline(always)]
    fn and_i16(self, a: [i16; MAX_I16_LANES], b: [i16; MAX_I16_LANES]) -> [i16; MAX_I16_LANES] {
        std::array::from_fn(|k| a[k] & b[k])
    }

    #[inline(always)]
    fn or_i16(self, a: [i16; MAX_I16_LANES], b: [i16; MAX_I16_LANES]) -> [i16; MAX_I16_LANES] {
        std::array::from_fn(|k| a[k] | b[k])
    }

    #[inline(always)]
    fn select_i16(
        self,
        mask: [i16; MAX_I16_LANES],
        a: [i16; MAX_I16_LANES],
        b: [i16; MAX_I16_LANES],
    ) -> [i16; MAX_I16_LANES] {
        std::array::from_fn(|k| (mask[k] & a[k]) | (!mask[k] & b[k]))
    }

    #[inline(always)]
    fn gt_i16(self, a: [i16; MAX_I16_LANES], b: [i16; MAX_I16_LANES]) -> [i16; MAX_I16_LANES] {
        std::array::from_fn(|k| -i16::from(a[k] > b[k]))
    }

    #[inline(always)]
    fn eq_i16(self, a: [i16; MAX_I16_LANES], b: [i16; MAX_I16_LANES]) -> [i16; MAX_I16_LANES] {
        std::array::from_fn(|k| -i16::from(a[k] == b[k]))
    }

    #[inline(always)]
    fn any_negative_i16(self, value: [i16; MAX_I16_LANES]) -> bool {
        value[..Self::I16_LANES].iter().any(|&lane| lane < 0)
    }

    #[inline(always)]
    fn negative_lanes_i16(self, value: [i16; MAX_I16_LANES]) -> u32 {
        let mut bits = 0;
        for (k, &lane) in value[..Self::I16_LANES].iter().enumerate() {
            bits |= u32::from(lane < 0) << k;
        }
        bits
    }

    #[inline(always)]
    fn widen_low_i8(self, value: [i8; N]) -> [i16; MAX_I16_LANES] {
        let mut wide = [0; MAX_I16_LANES];
        for (wide, &byte) in wide[..Self::I16_LANES].iter_mut().zip(&value) {
            *wide = i16::from(byte);
        }
        wide
    }

    #[inline(always)]
    fn widen_high_i8(self, value: [i8; N]) -> [i16; MAX_I16_LANES] {
        let mut wide = [0; MAX_I16_LANES];
        for (wide, &byte) in wide[..Self::I16_LANES].iter_mut().zip(&value[Self::I16_LANES..]) {
            *wide = i16::from(byte);
        }
        wide
    }

    #[inline(always)]
    fn select_eq_i16(
        self,
        a: [i16; MAX_I16_LANES],
        b: [i16; MAX_I16_LANES],
        if_equal: [i16; MAX_I16_LANES],
        otherwise: [i16; MAX_I16_LANES],
    ) -> [i16; MAX_I16_LANES] {
        std::array::from_fn(|k| if a[k] == b[k] { if_equal[k] } else { otherwise[k] })
    }

    #[inline(always)]
    fn set_bits_i16(
        self,
        acc: [i16; MAX_I16_LANES],
        cmp: [i16; MAX_I16_LANES],
        bits: [i16; MAX_I16_LANES],
    ) -> [i16; MAX_I16_LANES] {
        std::array::from_fn(|k| acc[k] | (cmp[k] & bits[k]))
    }

    #[inline(always)]
    fn store_narrow_i16(self, dst: &mut [i8], value: [i16; MAX_I16_LANES]) {
        for (dst, &lane) in dst[..Self::I16_LANES].iter_mut().zip(&value) {
            *dst = lane.clamp(i16::from(i8::MIN), i16::from(i8::MAX)) as i8;
        }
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
        fn profile_lookup32_i8(self, table: &[i8; 32], index: int8x16_t) -> int8x16_t {
            unsafe {
                let index = vreinterpretq_u8_s8(vandq_s8(index, vdupq_n_s8(31)));
                let table = int8x16x2_t(vld1q_s8(table.as_ptr()), vld1q_s8(table.as_ptr().add(16)));
                vqtbl2q_s8(table, index)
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

        #[inline(always)]
        fn eq_i8(self, a: int8x16_t, b: int8x16_t) -> int8x16_t {
            unsafe { vreinterpretq_s8_u8(vceqq_s8(a, b)) }
        }

        #[inline(always)]
        fn sub_i8(self, a: int8x16_t, b: int8x16_t) -> int8x16_t {
            unsafe { vsubq_s8(a, b) }
        }

        #[inline(always)]
        fn sum_u8(self, value: int8x16_t) -> u32 {
            unsafe { u32::from(vaddlvq_u8(vreinterpretq_u8_s8(value))) }
        }

        #[inline(always)]
        fn negative_lanes_i8(self, value: int8x16_t) -> u32 {
            // Sign bits weighted 1..128 within each half; a half sums to at
            // most 255, so the byte reductions are exact.
            unsafe {
                let sign = vreinterpretq_u8_s8(vshrq_n_s8::<7>(value));
                let weights = vcreate_u8(0x8040_2010_0804_0201);
                let low = vaddv_u8(vand_u8(vget_low_u8(sign), weights));
                let high = vaddv_u8(vand_u8(vget_high_u8(sign), weights));
                u32::from(low) | (u32::from(high) << 8)
            }
        }

        #[inline(always)]
        fn subs_i8(self, a: int8x16_t, b: int8x16_t) -> int8x16_t {
            unsafe { vqsubq_s8(a, b) }
        }

        #[inline(always)]
        fn select_eq_i8(
            self,
            a: int8x16_t,
            b: int8x16_t,
            if_equal: int8x16_t,
            otherwise: int8x16_t,
        ) -> int8x16_t {
            unsafe { vbslq_s8(vceqq_s8(a, b), if_equal, otherwise) }
        }

        #[inline(always)]
        fn or_i8(self, a: int8x16_t, b: int8x16_t) -> int8x16_t {
            unsafe { vorrq_s8(a, b) }
        }

        #[inline(always)]
        fn andnot_i8(self, a: int8x16_t, b: int8x16_t) -> int8x16_t {
            unsafe { vbicq_s8(b, a) }
        }

        #[inline(always)]
        fn add_i8(self, a: int8x16_t, b: int8x16_t) -> int8x16_t {
            unsafe { vaddq_s8(a, b) }
        }

        #[inline(always)]
        fn gt_i8(self, a: int8x16_t, b: int8x16_t) -> int8x16_t {
            unsafe { vreinterpretq_s8_u8(vcgtq_s8(a, b)) }
        }

        #[inline(always)]
        fn select_i8(self, mask: int8x16_t, a: int8x16_t, b: int8x16_t) -> int8x16_t {
            unsafe { vbslq_s8(vreinterpretq_u8_s8(mask), a, b) }
        }

        #[inline(always)]
        fn any_negative_i8(self, value: int8x16_t) -> bool {
            unsafe { vminvq_s8(value) < 0 }
        }

        #[inline(always)]
        fn set_bits_i8(self, acc: int8x16_t, cmp: int8x16_t, bits: int8x16_t) -> int8x16_t {
            // The bit select by `bits`; equal to `acc | (cmp & bits)` since
            // `acc` has those bits clear.
            unsafe { vbslq_s8(vreinterpretq_u8_s8(bits), cmp, acc) }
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

        #[inline(always)]
        fn eq_i32(self, a: int32x4_t, b: int32x4_t) -> int32x4_t {
            unsafe { vreinterpretq_s32_u32(vceqq_s32(a, b)) }
        }

        #[inline(always)]
        fn gt_i32(self, a: int32x4_t, b: int32x4_t) -> int32x4_t {
            unsafe { vreinterpretq_s32_u32(vcgtq_s32(a, b)) }
        }

        #[inline(always)]
        fn ge_i32(self, a: int32x4_t, b: int32x4_t) -> int32x4_t {
            unsafe { vreinterpretq_s32_u32(vcgeq_s32(a, b)) }
        }

        #[inline(always)]
        fn and_i32(self, a: int32x4_t, b: int32x4_t) -> int32x4_t {
            unsafe { vandq_s32(a, b) }
        }

        #[inline(always)]
        fn shr1_i32(self, a: int32x4_t) -> int32x4_t {
            unsafe { vshrq_n_s32::<1>(a) }
        }

        #[inline(always)]
        fn shift_lanes_up_i32(self, a: int32x4_t, fill: int32x4_t) -> int32x4_t {
            unsafe { vextq_s32::<3>(fill, a) }
        }

        #[inline(always)]
        fn shift_lanes_down_i32(self, a: int32x4_t, fill: int32x4_t) -> int32x4_t {
            unsafe { vextq_s32::<1>(a, fill) }
        }

        type F32 = float32x4_t;

        #[inline(always)]
        fn splat_f32(self, value: f32) -> float32x4_t {
            unsafe { vdupq_n_f32(value) }
        }

        #[inline(always)]
        fn load_f32(self, src: &[f32]) -> float32x4_t {
            assert!(src.len() >= 4);
            unsafe { vld1q_f32(src.as_ptr()) }
        }

        #[inline(always)]
        fn store_f32(self, dst: &mut [f32], value: float32x4_t) {
            assert!(dst.len() >= 4);
            unsafe { vst1q_f32(dst.as_mut_ptr(), value) }
        }

        #[inline(always)]
        fn add_f32(self, a: float32x4_t, b: float32x4_t) -> float32x4_t {
            unsafe { vaddq_f32(a, b) }
        }

        #[inline(always)]
        fn mul_f32(self, a: float32x4_t, b: float32x4_t) -> float32x4_t {
            unsafe { vmulq_f32(a, b) }
        }

        #[inline(always)]
        fn add_quad_sums_f32(self, acc: f32, v: float32x4_t) -> f32 {
            // Two pairwise adds (`faddp`): (v0 + v1) + (v2 + v3).
            acc + unsafe { vaddvq_f32(v) }
        }

        type I16 = int16x8_t;
        const I16_LANES: usize = 8;

        #[inline(always)]
        fn splat_i16(self, value: i16) -> int16x8_t {
            unsafe { vdupq_n_s16(value) }
        }

        #[inline(always)]
        fn load_i16(self, src: &[i16]) -> int16x8_t {
            assert!(src.len() >= 8);
            unsafe { vld1q_s16(src.as_ptr()) }
        }

        #[inline(always)]
        fn store_i16(self, dst: &mut [i16], value: int16x8_t) {
            assert!(dst.len() >= 8);
            unsafe { vst1q_s16(dst.as_mut_ptr(), value) }
        }

        #[inline(always)]
        fn adds_i16(self, a: int16x8_t, b: int16x8_t) -> int16x8_t {
            unsafe { vqaddq_s16(a, b) }
        }

        #[inline(always)]
        fn subs_i16(self, a: int16x8_t, b: int16x8_t) -> int16x8_t {
            unsafe { vqsubq_s16(a, b) }
        }

        #[inline(always)]
        fn max_i16(self, a: int16x8_t, b: int16x8_t) -> int16x8_t {
            unsafe { vmaxq_s16(a, b) }
        }

        #[inline(always)]
        fn and_i16(self, a: int16x8_t, b: int16x8_t) -> int16x8_t {
            unsafe { vandq_s16(a, b) }
        }

        #[inline(always)]
        fn or_i16(self, a: int16x8_t, b: int16x8_t) -> int16x8_t {
            unsafe { vorrq_s16(a, b) }
        }

        #[inline(always)]
        fn select_i16(self, mask: int16x8_t, a: int16x8_t, b: int16x8_t) -> int16x8_t {
            unsafe { vbslq_s16(vreinterpretq_u16_s16(mask), a, b) }
        }

        #[inline(always)]
        fn gt_i16(self, a: int16x8_t, b: int16x8_t) -> int16x8_t {
            unsafe { vreinterpretq_s16_u16(vcgtq_s16(a, b)) }
        }

        #[inline(always)]
        fn eq_i16(self, a: int16x8_t, b: int16x8_t) -> int16x8_t {
            unsafe { vreinterpretq_s16_u16(vceqq_s16(a, b)) }
        }

        #[inline(always)]
        fn any_negative_i16(self, value: int16x8_t) -> bool {
            unsafe { vminvq_s16(value) < 0 }
        }

        #[inline(always)]
        fn negative_lanes_i16(self, value: int16x8_t) -> u32 {
            unsafe {
                const SHIFT: [i16; 8] = [0, 1, 2, 3, 4, 5, 6, 7];
                let sign = vshrq_n_u16::<15>(vreinterpretq_u16_s16(value));
                u32::from(vaddvq_u16(vshlq_u16(sign, vld1q_s16(SHIFT.as_ptr()))))
            }
        }

        #[inline(always)]
        fn widen_low_i8(self, value: int8x16_t) -> int16x8_t {
            unsafe { vmovl_s8(vget_low_s8(value)) }
        }

        #[inline(always)]
        fn widen_high_i8(self, value: int8x16_t) -> int16x8_t {
            unsafe { vmovl_high_s8(value) }
        }

        #[inline(always)]
        fn select_eq_i16(
            self,
            a: int16x8_t,
            b: int16x8_t,
            if_equal: int16x8_t,
            otherwise: int16x8_t,
        ) -> int16x8_t {
            unsafe { vbslq_s16(vceqq_s16(a, b), if_equal, otherwise) }
        }

        #[inline(always)]
        fn set_bits_i16(self, acc: int16x8_t, cmp: int16x8_t, bits: int16x8_t) -> int16x8_t {
            unsafe { vbslq_s16(vreinterpretq_u16_s16(bits), cmp, acc) }
        }

        #[inline(always)]
        fn store_narrow_i16(self, dst: &mut [i8], value: int16x8_t) {
            assert!(dst.len() >= 8);
            unsafe { vst1_s8(dst.as_mut_ptr(), vqmovn_s16(value)) }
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

    /// `(v[0] + v[1]) + (v[2] + v[3])`.
    ///
    /// # Safety
    /// SSE must be available (inlined into the `Sse41`/`Avx2` ops).
    #[inline(always)]
    unsafe fn quad_sum(v: __m128) -> f32 {
        // [v1, v0, v3, v2]; sums = [v0 + v1, _, v2 + v3, _].
        let sums = _mm_add_ps(v, _mm_shuffle_ps::<0b10_11_00_01>(v, v));
        _mm_cvtss_f32(_mm_add_ss(sums, _mm_movehl_ps(sums, sums)))
    }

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
            // Out of line as on targets whose baseline lacks SSE4.1 (where
            // it cannot be inlined): x86_64-apple-darwin's baseline has it,
            // and the 3-frame kernel inlined there next to its `Portable`
            // copy measured 5-10% slower (`work/simd2`).
            #[inline(never)]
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

        #[inline(always)]
        fn eq_i8(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_cmpeq_epi8(a, b) }
        }

        #[inline(always)]
        fn sub_i8(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_sub_epi8(a, b) }
        }

        #[inline(always)]
        fn sum_u8(self, value: __m128i) -> u32 {
            unsafe {
                // Two 64-bit sums of eight bytes each (at most 2040).
                let sums = _mm_sad_epu8(value, _mm_setzero_si128());
                (_mm_cvtsi128_si32(sums) + _mm_extract_epi16::<4>(sums)) as u32
            }
        }

        #[inline(always)]
        fn negative_lanes_i8(self, value: __m128i) -> u32 {
            unsafe { _mm_movemask_epi8(value) as u32 }
        }

        #[inline(always)]
        fn subs_i8(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_subs_epi8(a, b) }
        }

        #[inline(always)]
        fn select_eq_i8(self, a: __m128i, b: __m128i, if_equal: __m128i, otherwise: __m128i) -> __m128i {
            // The compare gives whole-lane masks, so the byte blend is exact.
            unsafe { _mm_blendv_epi8(otherwise, if_equal, _mm_cmpeq_epi8(a, b)) }
        }

        #[inline(always)]
        fn or_i8(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_or_si128(a, b) }
        }

        #[inline(always)]
        fn andnot_i8(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_andnot_si128(a, b) }
        }

        #[inline(always)]
        fn add_i8(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_add_epi8(a, b) }
        }

        #[inline(always)]
        fn gt_i8(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_cmpgt_epi8(a, b) }
        }

        #[inline(always)]
        fn select_i8(self, mask: __m128i, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_or_si128(_mm_and_si128(mask, a), _mm_andnot_si128(mask, b)) }
        }

        #[inline(always)]
        fn any_negative_i8(self, value: __m128i) -> bool {
            unsafe { _mm_movemask_epi8(value) != 0 }
        }

        #[inline(always)]
        fn set_bits_i8(self, acc: __m128i, cmp: __m128i, bits: __m128i) -> __m128i {
            unsafe { _mm_or_si128(acc, _mm_and_si128(cmp, bits)) }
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

        #[inline(always)]
        fn eq_i32(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_cmpeq_epi32(a, b) }
        }

        #[inline(always)]
        fn gt_i32(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_cmpgt_epi32(a, b) }
        }

        #[inline(always)]
        fn ge_i32(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_xor_si128(_mm_cmpgt_epi32(b, a), _mm_set1_epi32(-1)) }
        }

        #[inline(always)]
        fn and_i32(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_and_si128(a, b) }
        }

        #[inline(always)]
        fn shr1_i32(self, a: __m128i) -> __m128i {
            unsafe { _mm_srai_epi32::<1>(a) }
        }

        #[inline(always)]
        fn shift_lanes_up_i32(self, a: __m128i, fill: __m128i) -> __m128i {
            unsafe { _mm_alignr_epi8::<12>(a, fill) }
        }

        #[inline(always)]
        fn shift_lanes_down_i32(self, a: __m128i, fill: __m128i) -> __m128i {
            unsafe { _mm_alignr_epi8::<4>(fill, a) }
        }

        type F32 = __m128;

        #[inline(always)]
        fn splat_f32(self, value: f32) -> __m128 {
            unsafe { _mm_set1_ps(value) }
        }

        #[inline(always)]
        fn load_f32(self, src: &[f32]) -> __m128 {
            assert!(src.len() >= 4);
            unsafe { _mm_loadu_ps(src.as_ptr()) }
        }

        #[inline(always)]
        fn store_f32(self, dst: &mut [f32], value: __m128) {
            assert!(dst.len() >= 4);
            unsafe { _mm_storeu_ps(dst.as_mut_ptr(), value) }
        }

        #[inline(always)]
        fn add_f32(self, a: __m128, b: __m128) -> __m128 {
            unsafe { _mm_add_ps(a, b) }
        }

        #[inline(always)]
        fn mul_f32(self, a: __m128, b: __m128) -> __m128 {
            unsafe { _mm_mul_ps(a, b) }
        }

        #[inline(always)]
        fn add_quad_sums_f32(self, acc: f32, v: __m128) -> f32 {
            acc + unsafe { quad_sum(v) }
        }

        type I16 = __m128i;
        const I16_LANES: usize = 8;

        #[inline(always)]
        fn splat_i16(self, value: i16) -> __m128i {
            unsafe { _mm_set1_epi16(value) }
        }

        #[inline(always)]
        fn load_i16(self, src: &[i16]) -> __m128i {
            assert!(src.len() >= 8);
            unsafe { _mm_loadu_si128(src.as_ptr().cast()) }
        }

        #[inline(always)]
        fn store_i16(self, dst: &mut [i16], value: __m128i) {
            assert!(dst.len() >= 8);
            unsafe { _mm_storeu_si128(dst.as_mut_ptr().cast(), value) }
        }

        #[inline(always)]
        fn adds_i16(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_adds_epi16(a, b) }
        }

        #[inline(always)]
        fn subs_i16(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_subs_epi16(a, b) }
        }

        #[inline(always)]
        fn max_i16(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_max_epi16(a, b) }
        }

        #[inline(always)]
        fn and_i16(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_and_si128(a, b) }
        }

        #[inline(always)]
        fn or_i16(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_or_si128(a, b) }
        }

        #[inline(always)]
        fn select_i16(self, mask: __m128i, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_or_si128(_mm_and_si128(mask, a), _mm_andnot_si128(mask, b)) }
        }

        #[inline(always)]
        fn gt_i16(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_cmpgt_epi16(a, b) }
        }

        #[inline(always)]
        fn eq_i16(self, a: __m128i, b: __m128i) -> __m128i {
            unsafe { _mm_cmpeq_epi16(a, b) }
        }

        #[inline(always)]
        fn any_negative_i16(self, value: __m128i) -> bool {
            // The high byte's sign bit of every 16-bit lane.
            unsafe { _mm_movemask_epi8(value) & 0xaaaa != 0 }
        }

        #[inline(always)]
        fn negative_lanes_i16(self, value: __m128i) -> u32 {
            // Saturating packing keeps each lane's sign.
            unsafe { _mm_movemask_epi8(_mm_packs_epi16(value, value)) as u32 & 0xff }
        }

        #[inline(always)]
        fn widen_low_i8(self, value: __m128i) -> __m128i {
            unsafe { _mm_cvtepi8_epi16(value) }
        }

        #[inline(always)]
        fn widen_high_i8(self, value: __m128i) -> __m128i {
            unsafe { _mm_cvtepi8_epi16(_mm_unpackhi_epi64(value, value)) }
        }

        #[inline(always)]
        fn select_eq_i16(
            self,
            a: __m128i,
            b: __m128i,
            if_equal: __m128i,
            otherwise: __m128i,
        ) -> __m128i {
            unsafe { _mm_blendv_epi8(otherwise, if_equal, _mm_cmpeq_epi16(a, b)) }
        }

        #[inline(always)]
        fn set_bits_i16(self, acc: __m128i, cmp: __m128i, bits: __m128i) -> __m128i {
            unsafe { _mm_or_si128(acc, _mm_and_si128(cmp, bits)) }
        }

        #[inline(always)]
        fn store_narrow_i16(self, dst: &mut [i8], value: __m128i) {
            assert!(dst.len() >= 8);
            unsafe { _mm_storel_epi64(dst.as_mut_ptr().cast(), _mm_packs_epi16(value, value)) }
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

        #[inline(always)]
        fn eq_i8(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_cmpeq_epi8(a, b) }
        }

        #[inline(always)]
        fn sub_i8(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_sub_epi8(a, b) }
        }

        #[inline(always)]
        fn sum_u8(self, value: __m256i) -> u32 {
            unsafe {
                // Four 64-bit sums of eight bytes each; folded to two (at
                // most 4080 each) before the SSE extraction.
                let sums = _mm256_sad_epu8(value, _mm256_setzero_si256());
                let sums = _mm_add_epi64(
                    _mm256_castsi256_si128(sums),
                    _mm256_extracti128_si256::<1>(sums),
                );
                (_mm_cvtsi128_si32(sums) + _mm_extract_epi16::<4>(sums)) as u32
            }
        }

        #[inline(always)]
        fn negative_lanes_i8(self, value: __m256i) -> u32 {
            unsafe { _mm256_movemask_epi8(value) as u32 }
        }

        #[inline(always)]
        fn subs_i8(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_subs_epi8(a, b) }
        }

        #[inline(always)]
        fn select_eq_i8(self, a: __m256i, b: __m256i, if_equal: __m256i, otherwise: __m256i) -> __m256i {
            // The compare gives whole-lane masks, so the byte blend is exact.
            unsafe { _mm256_blendv_epi8(otherwise, if_equal, _mm256_cmpeq_epi8(a, b)) }
        }

        #[inline(always)]
        fn or_i8(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_or_si256(a, b) }
        }

        #[inline(always)]
        fn andnot_i8(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_andnot_si256(a, b) }
        }

        #[inline(always)]
        fn add_i8(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_add_epi8(a, b) }
        }

        #[inline(always)]
        fn gt_i8(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_cmpgt_epi8(a, b) }
        }

        #[inline(always)]
        fn select_i8(self, mask: __m256i, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_or_si256(_mm256_and_si256(mask, a), _mm256_andnot_si256(mask, b)) }
        }

        #[inline(always)]
        fn any_negative_i8(self, value: __m256i) -> bool {
            unsafe { _mm256_movemask_epi8(value) != 0 }
        }

        #[inline(always)]
        fn set_bits_i8(self, acc: __m256i, cmp: __m256i, bits: __m256i) -> __m256i {
            unsafe { _mm256_or_si256(acc, _mm256_and_si256(cmp, bits)) }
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

        #[inline(always)]
        fn eq_i32(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_cmpeq_epi32(a, b) }
        }

        #[inline(always)]
        fn gt_i32(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_cmpgt_epi32(a, b) }
        }

        #[inline(always)]
        fn ge_i32(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_xor_si256(_mm256_cmpgt_epi32(b, a), _mm256_set1_epi32(-1)) }
        }

        #[inline(always)]
        fn and_i32(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_and_si256(a, b) }
        }

        #[inline(always)]
        fn shr1_i32(self, a: __m256i) -> __m256i {
            unsafe { _mm256_srai_epi32::<1>(a) }
        }

        // `alignr` shifts within each 128-bit half; the permute supplies the
        // lane that crosses between the halves.
        #[inline(always)]
        fn shift_lanes_up_i32(self, a: __m256i, fill: __m256i) -> __m256i {
            // Low half: fill's high half; high half: a's low half.
            unsafe { _mm256_alignr_epi8::<12>(a, _mm256_permute2x128_si256::<0x21>(fill, a)) }
        }

        #[inline(always)]
        fn shift_lanes_down_i32(self, a: __m256i, fill: __m256i) -> __m256i {
            // Low half: a's high half; high half: fill's low half.
            unsafe { _mm256_alignr_epi8::<4>(_mm256_permute2x128_si256::<0x21>(a, fill), a) }
        }

        type F32 = __m256;

        #[inline(always)]
        fn splat_f32(self, value: f32) -> __m256 {
            unsafe { _mm256_set1_ps(value) }
        }

        #[inline(always)]
        fn load_f32(self, src: &[f32]) -> __m256 {
            assert!(src.len() >= 8);
            unsafe { _mm256_loadu_ps(src.as_ptr()) }
        }

        #[inline(always)]
        fn store_f32(self, dst: &mut [f32], value: __m256) {
            assert!(dst.len() >= 8);
            unsafe { _mm256_storeu_ps(dst.as_mut_ptr(), value) }
        }

        #[inline(always)]
        fn add_f32(self, a: __m256, b: __m256) -> __m256 {
            unsafe { _mm256_add_ps(a, b) }
        }

        #[inline(always)]
        fn mul_f32(self, a: __m256, b: __m256) -> __m256 {
            unsafe { _mm256_mul_ps(a, b) }
        }

        #[inline(always)]
        fn add_quad_sums_f32(self, acc: f32, v: __m256) -> f32 {
            unsafe {
                let low = acc + quad_sum(_mm256_castps256_ps128(v));
                low + quad_sum(_mm256_extractf128_ps::<1>(v))
            }
        }

        type I16 = __m256i;
        const I16_LANES: usize = 16;

        #[inline(always)]
        fn splat_i16(self, value: i16) -> __m256i {
            unsafe { _mm256_set1_epi16(value) }
        }

        #[inline(always)]
        fn load_i16(self, src: &[i16]) -> __m256i {
            assert!(src.len() >= 16);
            unsafe { _mm256_loadu_si256(src.as_ptr().cast()) }
        }

        #[inline(always)]
        fn store_i16(self, dst: &mut [i16], value: __m256i) {
            assert!(dst.len() >= 16);
            unsafe { _mm256_storeu_si256(dst.as_mut_ptr().cast(), value) }
        }

        #[inline(always)]
        fn adds_i16(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_adds_epi16(a, b) }
        }

        #[inline(always)]
        fn subs_i16(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_subs_epi16(a, b) }
        }

        #[inline(always)]
        fn max_i16(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_max_epi16(a, b) }
        }

        #[inline(always)]
        fn and_i16(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_and_si256(a, b) }
        }

        #[inline(always)]
        fn or_i16(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_or_si256(a, b) }
        }

        #[inline(always)]
        fn select_i16(self, mask: __m256i, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_or_si256(_mm256_and_si256(mask, a), _mm256_andnot_si256(mask, b)) }
        }

        #[inline(always)]
        fn gt_i16(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_cmpgt_epi16(a, b) }
        }

        #[inline(always)]
        fn eq_i16(self, a: __m256i, b: __m256i) -> __m256i {
            unsafe { _mm256_cmpeq_epi16(a, b) }
        }

        #[inline(always)]
        fn any_negative_i16(self, value: __m256i) -> bool {
            // The high byte's sign bit of every 16-bit lane.
            unsafe { _mm256_movemask_epi8(value) as u32 & 0xaaaa_aaaa != 0 }
        }

        #[inline(always)]
        fn negative_lanes_i16(self, value: __m256i) -> u32 {
            // Saturating packing keeps each lane's sign; it packs within
            // 128-bit halves, so bytes 0-7 are lanes 0-7 and bytes 16-23
            // are lanes 8-15.
            unsafe {
                let bits = _mm256_movemask_epi8(_mm256_packs_epi16(value, value)) as u32;
                (bits & 0xff) | ((bits >> 8) & 0xff00)
            }
        }

        #[inline(always)]
        fn widen_low_i8(self, value: __m256i) -> __m256i {
            unsafe { _mm256_cvtepi8_epi16(_mm256_castsi256_si128(value)) }
        }

        #[inline(always)]
        fn widen_high_i8(self, value: __m256i) -> __m256i {
            unsafe { _mm256_cvtepi8_epi16(_mm256_extracti128_si256::<1>(value)) }
        }

        #[inline(always)]
        fn select_eq_i16(
            self,
            a: __m256i,
            b: __m256i,
            if_equal: __m256i,
            otherwise: __m256i,
        ) -> __m256i {
            unsafe { _mm256_blendv_epi8(otherwise, if_equal, _mm256_cmpeq_epi16(a, b)) }
        }

        #[inline(always)]
        fn set_bits_i16(self, acc: __m256i, cmp: __m256i, bits: __m256i) -> __m256i {
            unsafe { _mm256_or_si256(acc, _mm256_and_si256(cmp, bits)) }
        }

        #[inline(always)]
        fn store_narrow_i16(self, dst: &mut [i8], value: __m256i) {
            assert!(dst.len() >= 16);
            // `packs` works within 128-bit halves: qwords 0 and 2 hold lanes
            // 0-7 and 8-15.
            unsafe {
                let packed = _mm256_packs_epi16(value, value);
                let ordered = _mm256_permute4x64_epi64::<0b1000>(packed);
                _mm_storeu_si128(dst.as_mut_ptr().cast(), _mm256_castsi256_si128(ordered));
            }
        }

    }
}

/// The levels kernel tests run at: `Portable<16>`, `Portable<32>` (the AVX2
/// lane layout) and every detected vector level.
#[cfg(test)]
pub(crate) mod testing {
    use super::*;

    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    pub(crate) enum TestLevel {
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
        pub(crate) fn run<K: SimdKernel>(self, kernel: K) -> K::Output {
            match self {
                TestLevel::Portable16 => Portable::<16>.vectorize(kernel),
                TestLevel::Portable32 => Portable::<32>.vectorize(kernel),
                #[cfg(target_arch = "aarch64")]
                TestLevel::Neon => Neon::detect().unwrap().vectorize(kernel),
                #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
                TestLevel::Sse41 => Sse41::detect().unwrap().vectorize(kernel),
                #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
                TestLevel::Avx2 => Avx2::detect().unwrap().vectorize(kernel),
            }
        }

        /// The level's `I8_LANES`.
        pub(crate) fn i8_lanes(self) -> usize {
            match self {
                TestLevel::Portable32 => 32,
                #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
                TestLevel::Avx2 => 32,
                _ => 16,
            }
        }

        /// The `Portable` level of the same width.
        pub(crate) fn reference(self) -> TestLevel {
            if self.i8_lanes() == 32 {
                TestLevel::Portable32
            } else {
                TestLevel::Portable16
            }
        }
    }

    pub(crate) fn test_levels() -> Vec<TestLevel> {
        #[allow(unused_mut)]
        let mut levels = vec![TestLevel::Portable16, TestLevel::Portable32];
        #[cfg(target_arch = "aarch64")]
        if Neon::detect().is_some() {
            levels.push(TestLevel::Neon);
        }
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        {
            if Sse41::detect().is_some() {
                levels.push(TestLevel::Sse41);
            }
            if Avx2::detect().is_some() {
                levels.push(TestLevel::Avx2);
            }
        }
        levels
    }

    #[test]
    fn test_levels_report_their_lane_count() {
        struct Lanes;
        impl SimdKernel for Lanes {
            type Output = usize;
            fn run<L: SimdLevel>(self, _: L) -> usize {
                L::I8_LANES
            }
        }
        for level in test_levels() {
            assert_eq!(level.run(Lanes), level.i8_lanes(), "{level:?}");
            assert_eq!(level.reference().run(Lanes), level.i8_lanes(), "{level:?}");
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
        /// The stored lanes of each vector result, then the scalar results.
        type Output = (Vec<Vec<i8>>, Vec<u32>);

        #[inline(always)]
        fn run<L: SimdLevel>(self, level: L) -> Self::Output {
            let a = level.load_i8(self.a);
            let b = level.load_i8(self.b);
            // Equal to `a` in the lanes where `a >= b`.
            let equal = level.eq_i8(a, level.max_i8(a, b));
            let results = [
                level.splat_i8(-7),
                level.and_i8(a, b),
                level.adds_i8(a, b),
                level.max_i8(a, b),
                level.lookup32_i8(self.table, a),
                equal,
                level.sub_i8(a, b),
                level.subs_i8(a, b),
                // `b` where `a >= b`, else `a`.
                level.select_eq_i8(a, level.max_i8(a, b), b, a),
                level.profile_lookup32_i8(self.table, a),
                level.or_i8(a, b),
                level.andnot_i8(a, b),
                level.add_i8(a, b),
                level.gt_i8(a, b),
                level.gt_i8(b, a),
                // A mask that is not all ones or zero.
                level.select_i8(level.sub_i8(a, b), a, b),
                // `acc` with the bits of `a` cleared, so the contract holds.
                level.set_bits_i8(level.andnot_i8(a, b), level.max_i8(a, b), a),
            ];
            let vectors = results
                .iter()
                .map(|&value| {
                    let mut bytes = vec![0; L::I8_LANES];
                    level.store_i8(&mut bytes, value);
                    bytes
                })
                .collect();
            let scalars = vec![
                level.sum_u8(a),
                level.sum_u8(b),
                level.sum_u8(equal),
                level.negative_lanes_i8(a),
                level.negative_lanes_i8(b),
                level.negative_lanes_i8(equal),
                u32::from(level.any_negative_i8(a)),
                u32::from(level.any_negative_i8(level.max_i8(a, level.splat_i8(0)))),
                u32::from(level.any_negative_i8(level.gt_i8(a, b))),
            ];
            (vectors, scalars)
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
        /// The `i32` results, the widening store, then `widen_low_i8` and
        /// `widen_high_i8`.
        type Output = (Vec<Vec<i32>>, Vec<i16>, Vec<i16>, Vec<i16>);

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
                level.eq_i32(a, level.select_i32(mask, a, b)),
                level.gt_i32(a, b),
                level.gt_i32(b, a),
                level.ge_i32(a, b),
                level.ge_i32(b, a),
                level.ge_i32(a, level.select_i32(mask, a, b)),
                level.and_i32(a, b),
                level.shr1_i32(a),
                level.shift_lanes_up_i32(a, b),
                level.shift_lanes_down_i32(a, b),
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
            let mut low = vec![0; L::I16_LANES];
            level.store_i16(&mut low, level.widen_low_i8(level.load_i8(self.bytes)));
            let mut high = vec![0; L::I16_LANES];
            level.store_i16(&mut high, level.widen_high_i8(level.load_i8(self.bytes)));
            (words, widened, low, high)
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

    /// The `i16` operations on fixed inputs: the stored `I16_LANES` lanes of
    /// each result, then `any_negative_i16` of `a`, `b` and the mask.
    struct Ops16<'a> {
        a: &'a [i16],
        b: &'a [i16],
        mask: &'a [i16],
    }

    impl SimdKernel for Ops16<'_> {
        type Output = (Vec<Vec<i16>>, [bool; 3], [u32; 3], Vec<i8>);

        #[inline(always)]
        fn run<L: SimdLevel>(self, level: L) -> Self::Output {
            let a = level.load_i16(self.a);
            let b = level.load_i16(self.b);
            let mask = level.load_i16(self.mask);
            let results = [
                level.splat_i16(-12_345),
                level.adds_i16(a, b),
                level.subs_i16(a, b),
                level.max_i16(a, b),
                level.and_i16(a, b),
                level.or_i16(a, b),
                level.select_i16(mask, a, b),
                level.gt_i16(a, b),
                level.eq_i16(a, mask),
                level.select_eq_i16(a, mask, b, a),
                level.select_eq_i16(a, b, mask, b),
                level.set_bits_i16(level.and_i16(b, level.splat_i16(!0x5a5a)), mask, level.splat_i16(0x5a5a)),
            ];
            let words = results
                .iter()
                .map(|&value| {
                    let mut words = vec![0; L::I16_LANES];
                    level.store_i16(&mut words, value);
                    words
                })
                .collect();
            let any = [a, b, mask].map(|value| level.any_negative_i16(value));
            let bits = [a, b, mask].map(|value| level.negative_lanes_i16(value));
            // Saturating narrowing of `a` (saturation edges) and of `b`
            // shifted into the byte range.
            let mut narrow = vec![0; 2 * L::I16_LANES];
            level.store_narrow_i16(&mut narrow, a);
            level.store_narrow_i16(&mut narrow[L::I16_LANES..], level.and_i16(b, level.splat_i16(0x7f)));
            (words, any, bits, narrow)
        }
    }

    fn inputs16(lanes: usize, seed: u32) -> (Vec<i16>, Vec<i16>, Vec<i16>) {
        let mut x = seed.wrapping_mul(3_266_489_917).wrapping_add(11);
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 17;
            x ^= x << 5;
            x as i16
        };
        let mut a: Vec<i16> = (0..lanes).map(|_| next()).collect();
        let mut b: Vec<i16> = (0..lanes).map(|_| next()).collect();
        // Saturation edges, equal lanes, and masks that are not all ones or
        // zero (lane 1 of `a` equals lane 1 of the mask).
        a[0] = i16::MAX;
        b[0] = 7;
        a[1] = i16::MIN;
        b[1] = 9;
        a[2] = b[2];
        let mut mask: Vec<i16> = (0..lanes)
            .map(|k| match k % 3 {
                0 => -1,
                1 => 0,
                _ => next(),
            })
            .collect();
        mask[1] = a[1];
        // Seeds 0 and 1: no negative lane in `b` (seed 0) or only in the
        // last lane (seed 1), so `any_negative_i16` sees both outcomes.
        if seed < 2 {
            for value in &mut b {
                *value &= i16::MAX;
            }
            if seed == 1 {
                b[lanes - 1] = -1;
            }
        }
        (a, b, mask)
    }

    fn check_level16<L: SimdLevel>(level: L) {
        for seed in 0..64 {
            let (a, b, mask) = inputs16(L::I16_LANES, seed);
            let ops = || Ops16 { a: &a, b: &b, mask: &mask };
            let actual = level.vectorize(ops());
            let expected = match L::I16_LANES {
                8 => Portable::<16>.vectorize(ops()),
                16 => Portable::<32>.vectorize(ops()),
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
        let (out, scalars) = Portable::<16>.vectorize(Ops { a: &a, b: &b, table: &table });
        for k in 0..16 {
            assert_eq!(out[0][k], -7);
            assert_eq!(out[1][k], a[k] & b[k]);
            assert_eq!(out[2][k], a[k].saturating_add(b[k]));
            assert_eq!(out[3][k], a[k].max(b[k]));
            assert_eq!(out[4][k], table[(a[k] & 31) as usize]);
            assert_eq!(out[5][k], if a[k] >= b[k] { -1 } else { 0 });
            assert_eq!(out[6][k], a[k].wrapping_sub(b[k]));
            assert_eq!(out[7][k], a[k].saturating_sub(b[k]));
            assert_eq!(out[8][k], a[k].min(b[k]));
            assert_eq!(out[9][k], out[4][k]);
            assert_eq!(out[10][k], a[k] | b[k]);
            assert_eq!(out[11][k], !a[k] & b[k]);
            assert_eq!(out[12][k], a[k].wrapping_add(b[k]));
            assert_eq!(out[13][k], if a[k] > b[k] { -1 } else { 0 });
            assert_eq!(out[14][k], if b[k] > a[k] { -1 } else { 0 });
            let m = a[k].wrapping_sub(b[k]);
            assert_eq!(out[15][k], (m & a[k]) | (!m & b[k]));
            assert_eq!(out[16][k], (!a[k] & b[k]) | (a[k].max(b[k]) & a[k]));
        }
        let sum = |v: &[i8]| v.iter().map(|&x| u32::from(x as u8)).sum::<u32>();
        let signs = |v: &[i8]| (0..16).fold(0u32, |bits, k| bits | (u32::from(v[k] < 0) << k));
        let any = |v: &[i8]| u32::from(v.iter().any(|&x| x < 0));
        assert_eq!(
            scalars,
            [
                sum(&a),
                sum(&b),
                sum(&out[5]),
                signs(&a),
                signs(&b),
                signs(&out[5]),
                any(&a),
                0,
                any(&out[13]),
            ]
        );
        assert_eq!(scalars[6], 1);
        assert!(out[5].contains(&0) && out[5].contains(&-1));
        check_transpose(Portable::<16>);
        check_transpose(Portable::<32>);

        for width in [16, 32] {
            let (a, b, mask) = inputs32(width / 4, 3);
            let (bytes, _, _) = inputs(width, 3);
            let ops = Ops32 { a: &a, b: &b, mask: &mask, bytes: &bytes };
            let (words, widened, low, high) = if width == 16 {
                Portable::<16>.vectorize(ops)
            } else {
                Portable::<32>.vectorize(ops)
            };
            assert_eq!(words.iter().map(Vec::len).collect::<Vec<_>>(), [width / 4; 15]);
            let n = width / 4;
            for k in 0..n {
                assert_eq!(words[8][k], -i32::from(a[k] >= b[k]));
                assert_eq!(words[9][k], -i32::from(b[k] >= a[k]));
                assert_eq!(words[10][k], -i32::from(a[k] >= words[4][k]));
                assert_eq!(words[11][k], a[k] & b[k]);
                assert_eq!(words[12][k], a[k] >> 1);
                assert_eq!(words[13][k], if k == 0 { b[n - 1] } else { a[k - 1] });
                assert_eq!(words[14][k], if k + 1 == n { b[0] } else { a[k + 1] });
                assert_eq!(words[0][k], -123_456);
                assert_eq!(words[1][k], a[k].wrapping_add(b[k]));
                assert_eq!(words[2][k], a[k].wrapping_sub(b[k]));
                assert_eq!(words[3][k], a[k].max(b[k]));
                assert_eq!(words[4][k], (mask[k] & a[k]) | (!mask[k] & b[k]));
                assert_eq!(words[5][k], -i32::from(a[k] == words[4][k]));
                assert_eq!(words[6][k], -i32::from(a[k] > b[k]));
                assert_eq!(words[7][k], -i32::from(b[k] > a[k]));
            }
            assert!(words[5].contains(&-1) && words[6].contains(&-1) && words[7].contains(&-1));
            assert!(widened.iter().zip(&bytes).all(|(&w, &b)| w == i16::from(b)));
            assert_eq!(low, widened[..width / 2]);
            assert_eq!(high, widened[width / 2..]);
        }

        for width in [16, 32] {
            let lanes = width / 2;
            for seed in 0..2 {
                let (a, b, mask) = inputs16(lanes, seed);
                let ops = Ops16 { a: &a, b: &b, mask: &mask };
                let (words, any, bits, narrow) = if width == 16 {
                    Portable::<16>.vectorize(ops)
                } else {
                    Portable::<32>.vectorize(ops)
                };
                assert_eq!(words.iter().map(Vec::len).collect::<Vec<_>>(), [lanes; 12]);
                for k in 0..lanes {
                    assert_eq!(words[0][k], -12_345);
                    assert_eq!(words[1][k], a[k].saturating_add(b[k]));
                    assert_eq!(words[2][k], a[k].saturating_sub(b[k]));
                    assert_eq!(words[3][k], a[k].max(b[k]));
                    assert_eq!(words[4][k], a[k] & b[k]);
                    assert_eq!(words[5][k], a[k] | b[k]);
                    assert_eq!(words[6][k], (mask[k] & a[k]) | (!mask[k] & b[k]));
                    assert_eq!(words[7][k], if a[k] > b[k] { -1 } else { 0 });
                    assert_eq!(words[8][k], if a[k] == mask[k] { -1 } else { 0 });
                    assert_eq!(words[9][k], if a[k] == mask[k] { b[k] } else { a[k] });
                    assert_eq!(words[10][k], if a[k] == b[k] { mask[k] } else { b[k] });
                    assert_eq!(words[11][k], (b[k] & !0x5a5a) | (mask[k] & 0x5a5a));
                    assert_eq!(narrow[k], a[k].clamp(-128, 127) as i8);
                    assert_eq!(narrow[lanes + k], (b[k] & 0x7f) as i8);
                }
                assert_eq!((narrow[0], narrow[1]), (127, -128));
                assert_eq!(words[1][0], i16::MAX);
                assert_eq!(words[2][1], i16::MIN);
                let expected = [&a, &b, &mask].map(|v| v.iter().any(|&x| x < 0));
                assert_eq!(any, expected);
                assert_eq!(any[1], seed == 1);
                let expected = [&a, &b, &mask].map(|v| {
                    v.iter().enumerate().fold(0u32, |bits, (k, &x)| bits | (u32::from(x < 0) << k))
                });
                assert_eq!(bits, expected);
                assert_eq!(bits[1], if seed == 1 { 1 << (lanes - 1) } else { 0 });
            }
        }
    }

    #[test]
    fn every_available_level_matches_portable() {
        #[cfg(target_arch = "aarch64")]
        if let Some(level) = Neon::detect() {
            check_level(level);
            check_level32(level);
            check_level16(level);
            check_transpose(level);
        }
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        {
            if let Some(level) = Sse41::detect() {
                check_level(level);
                check_level32(level);
                check_level16(level);
                check_transpose(level);
            }
            if let Some(level) = Avx2::detect() {
                check_level(level);
                check_level32(level);
                check_level16(level);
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
        assert_eq!(best_i16_lanes(), lanes / 2);
    }
}
