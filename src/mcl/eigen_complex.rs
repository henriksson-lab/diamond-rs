//! Dense f32 linear algebra for DIAMOND's MCL expansion: the real product
//! used for integer expansion powers, and the complex LU (determinant and
//! inverse) and products behind the fractional power `V * real(D^r) * V^-1`.
//!
//! Every coefficient is a sequential left-to-right sum over the inner index,
//! so results do not depend on blocking, SIMD width or the host CPU (unlike
//! nalgebra's f32 `*`, which picks SIMD kernels at run time). Complex
//! arithmetic is num-complex's, re-exported by nalgebra. Upstream's Eigen
//! packet evaluation order, GCC's `__divsc3` division and glibc's `clogf`
//! reduction are deliberately not reproduced (AUDIT_DECISIONS.md, "Round 23
//! policy: no C++ library emulation").
use nalgebra::{Complex, DMatrix, Scalar};
use std::ops::{AddAssign, Mul};

type C = Complex<f32>;

// nalgebra's num-complex is built without `std`, so its float methods
// (`norm`, `powf`, ...) are unavailable; the arithmetic operators are.
fn modulus(z: C) -> f32 {
    z.re.hypot(z.im)
}

/// Principal-branch `z^power` in polar form, `|z|^power * e^(i*power*arg z)`.
/// A positive real `z` gives `(z.re.powf(power), 0)`.
pub(super) fn complex_pow(z: C, power: f32) -> C {
    let radius = modulus(z).powf(power);
    let angle = z.im.atan2(z.re) * power;
    C::new(radius * angle.cos(), radius * angle.sin())
}

fn product<A, B, T>(a: &DMatrix<A>, b: &DMatrix<B>) -> DMatrix<T>
where
    A: Scalar + Copy + Mul<B, Output = T>,
    B: Scalar + Copy,
    T: Scalar + Default + AddAssign,
{
    assert_eq!(a.ncols(), b.nrows());
    DMatrix::from_fn(a.nrows(), b.ncols(), |row, col| {
        let mut sum = T::default();
        for k in 0..a.ncols() {
            sum += a[(row, k)] * b[(k, col)];
        }
        sum
    })
}

pub(super) fn real_product(a: &DMatrix<f32>, b: &DMatrix<f32>) -> DMatrix<f32> {
    product(a, b)
}

pub(super) fn complex_real_product(a: &DMatrix<C>, b: &DMatrix<f32>) -> DMatrix<C> {
    product(a, b)
}

pub(super) fn complex_product(a: &DMatrix<C>, b: &DMatrix<C>) -> DMatrix<C> {
    product(a, b)
}

/// LU decomposition with partial pivoting by modulus, `P * A = L * U`, with
/// unit-diagonal `L` stored below the diagonal of `lu`.
struct PartialLu {
    lu: DMatrix<C>,
    /// Row `k` was swapped with row `swaps[k]` at step `k`.
    swaps: Vec<usize>,
    sign: f32,
}

impl PartialLu {
    fn new(matrix: &DMatrix<C>) -> Self {
        assert!(matrix.is_square());
        let n = matrix.nrows();
        let mut lu = matrix.clone();
        let mut swaps = Vec::with_capacity(n);
        let mut sign = 1.0;
        for k in 0..n {
            // First row of maximal modulus; a NaN never displaces the pivot.
            let pivot = (k + 1..n).fold(k, |best, i| {
                if modulus(lu[(i, k)]) > modulus(lu[(best, k)]) {
                    i
                } else {
                    best
                }
            });
            swaps.push(pivot);
            if pivot != k {
                lu.swap_rows(k, pivot);
                sign = -sign;
            }
            let diagonal = lu[(k, k)];
            // A zero column leaves L's column zero instead of 0/0.
            if diagonal != C::new(0.0, 0.0) {
                for i in k + 1..n {
                    lu[(i, k)] /= diagonal;
                }
            }
            for j in k + 1..n {
                let upper = lu[(k, j)];
                for i in k + 1..n {
                    let lower = lu[(i, k)];
                    lu[(i, j)] -= lower * upper;
                }
            }
        }
        Self { lu, swaps, sign }
    }
}

pub(super) fn complex_determinant(matrix: &DMatrix<C>) -> C {
    let decomposition = PartialLu::new(matrix);
    decomposition
        .lu
        .diagonal()
        .iter()
        .fold(C::new(decomposition.sign, 0.0), |product, &d| product * d)
}

/// Upstream does not test invertibility here; the determinant gate belongs
/// to get_exp. A singular matrix yields non-finite entries.
pub(super) fn complex_inverse(matrix: &DMatrix<C>) -> DMatrix<C> {
    let PartialLu { lu, swaps, .. } = PartialLu::new(matrix);
    let n = lu.nrows();
    let mut x = DMatrix::<C>::identity(n, n);
    for (i, &pivot) in swaps.iter().enumerate() {
        x.swap_rows(i, pivot);
    }
    for j in 0..n {
        // Forward substitution with unit-diagonal L.
        for i in 0..n {
            let mut value = x[(i, j)];
            for k in 0..i {
                value -= lu[(i, k)] * x[(k, j)];
            }
            x[(i, j)] = value;
        }
        // Back substitution with U.
        for i in (0..n).rev() {
            let mut value = x[(i, j)];
            for k in i + 1..n {
                value -= lu[(i, k)] * x[(k, j)];
            }
            x[(i, j)] = value / lu[(i, i)];
        }
    }
    x
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: C, b: C, tolerance: f32) {
        assert!(modulus(a - b) <= tolerance, "{a} != {b}");
    }

    #[test]
    fn pow_matches_polar_form() {
        close(complex_pow(C::new(4.0, 0.0), 0.5), C::new(2.0, 0.0), 1e-6);
        // (-1)^0.5 = i on the principal branch.
        close(complex_pow(C::new(-1.0, 0.0), 0.5), C::new(0.0, 1.0), 1e-6);
        // (2i)^0.7 = 2^0.7 * e^(i*0.35*pi).
        let angle = 0.35 * std::f32::consts::PI;
        let radius = 2f32.powf(0.7);
        close(
            complex_pow(C::new(0.0, 2.0), 0.7),
            C::new(radius * angle.cos(), radius * angle.sin()),
            1e-5,
        );
        assert_eq!(complex_pow(C::new(9.0, 0.0), 1.5).im, 0.0);
    }

    #[test]
    fn inverse_and_determinant_of_pivoted_matrix() {
        let m = DMatrix::from_row_slice(
            3,
            3,
            &[
                C::new(0.0, 0.0),
                C::new(1.0, 1.0),
                C::new(2.0, 0.0),
                C::new(3.0, -1.0),
                C::new(0.5, 0.0),
                C::new(0.0, 2.0),
                C::new(1.0, 0.0),
                C::new(-1.0, 0.5),
                C::new(4.0, 0.0),
            ],
        );
        let inverse = complex_inverse(&m);
        let identity = complex_product(&m, &inverse);
        for row in 0..3 {
            for col in 0..3 {
                let expected = if row == col { 1.0 } else { 0.0 };
                close(identity[(row, col)], C::new(expected, 0.0), 1e-5);
            }
        }
        // Cofactor expansion along the first row.
        let e = |r: usize, c: usize| m[(r, c)];
        let minor = |r0, r1, c0, c1| e(r0, c0) * e(r1, c1) - e(r0, c1) * e(r1, c0);
        let expected =
            e(0, 0) * minor(1, 2, 1, 2) - e(0, 1) * minor(1, 2, 0, 2) + e(0, 2) * minor(1, 2, 0, 1);
        close(complex_determinant(&m), expected, 1e-4);
    }

    #[test]
    fn singular_matrix_has_zero_determinant() {
        let m = DMatrix::from_element(2, 2, C::new(1.0, 0.0));
        assert_eq!(complex_determinant(&m), C::new(0.0, 0.0));
        let zero = DMatrix::from_element(2, 2, C::new(0.0, 0.0));
        assert_eq!(modulus(complex_determinant(&zero)), 0.0);
    }

    #[test]
    fn products_are_sequential_sums() {
        let a = DMatrix::from_fn(5, 7, |r, c| (r * 7 + c) as f32 * 0.1 - 1.3);
        let b = DMatrix::from_fn(7, 3, |r, c| (r + 2 * c) as f32 * 0.37 - 0.9);
        let p = real_product(&a, &b);
        for row in 0..5 {
            for col in 0..3 {
                let mut sum = 0.0f32;
                for k in 0..7 {
                    sum += a[(row, k)] * b[(k, col)];
                }
                assert_eq!(p[(row, col)].to_bits(), sum.to_bits());
            }
        }
        let ac = a.map(|v| C::new(v, -v * 0.5));
        let mixed = complex_real_product(&ac, &b);
        let full = complex_product(&ac, &b.map(|v| C::new(v, 0.0)));
        for (x, y) in mixed.iter().zip(full.iter()) {
            close(*x, *y, 1e-5);
        }
    }
}
