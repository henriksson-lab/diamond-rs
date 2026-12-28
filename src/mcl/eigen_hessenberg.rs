//! Eigen 3.3.8 real Hessenberg and elementary Householder operations.
//!
//! Translated from Eigen/src/Householder/Householder.h (Benoit Jacob,
//! copyright 2010; Gael Guennebaud, copyright 2009), HouseholderSequence.h,
//! Eigenvalues/HessenbergDecomposition.h, and Core/{Redux.h,
//! products/GeneralMatrixVector.h}. Those files are licensed under MPL-2.0:
//! https://mozilla.org/MPL/2.0/ . This file is subject to that license.
//!
//! The algorithm (reflector construction, left/right Householder updates,
//! the reverse-order Q accumulation) follows Eigen. The arithmetic is plain
//! sequential f32: every dot product and reduction is a left-to-right sum.
//! Eigen's SIMD packet traversal (lane-wise partial sums, alignment peels)
//! is not reproduced, so results do not depend on the platform or on
//! allocation alignment.

use nalgebra::DMatrix;

/// Sum of squares, left to right.
pub(super) fn squared_norm(v: &[f32]) -> f32 {
    let mut sum = 0.0f32;
    for &x in v {
        sum += x * x;
    }
    sum
}

/// Essential part, coefficient tau, and transformed leading coefficient beta.
pub(super) fn reflector(v: &[f32]) -> (Vec<f32>, f32, f32) {
    assert!(!v.is_empty());
    let tail_norm = squared_norm(&v[1..]);
    let c0 = v[0];
    if tail_norm <= f32::MIN_POSITIVE {
        (vec![0.0; v.len() - 1], 0.0, c0)
    } else {
        let mut beta = (c0 * c0 + tail_norm).sqrt();
        if c0 >= 0.0 {
            beta = -beta;
        }
        let essential = v[1..].iter().map(|&x| x / (c0 - beta)).collect();
        (essential, (beta - c0) / beta, beta)
    }
}

pub(super) fn apply_left(
    a: &mut DMatrix<f32>,
    r: usize,
    c: usize,
    rows: usize,
    cols: usize,
    e: &[f32],
    tau: f32,
) {
    assert_eq!(e.len(), rows.saturating_sub(1));
    if rows == 1 {
        for col in c..c + cols {
            a[(r, col)] *= 1.0 - tau;
        }
    } else if tau != 0.0 {
        // tmp = essential^T * bottom + top row.
        let depth = rows - 1;
        let mut tmp = vec![0.0f32; cols];
        for (col, slot) in tmp.iter_mut().enumerate() {
            let mut sum = 0.0f32;
            for (i, &x) in e.iter().enumerate() {
                sum += a[(r + 1 + i, c + col)] * x;
            }
            *slot = sum + a[(r, c + col)];
        }
        for (col, &t) in tmp.iter().enumerate() {
            a[(r, c + col)] -= tau * t;
        }
        // Eigen's OuterProduct evaluates the scaled left vector once.
        let scaled: Vec<_> = e.iter().map(|&x| tau * x).collect();
        for (col, &t) in tmp.iter().enumerate() {
            for i in 0..depth {
                a[(r + 1 + i, c + col)] -= t * scaled[i];
            }
        }
    }
}

/// `A[r.., c..][rows x cols] * v`, each row a left-to-right sum over the
/// columns. Used by Householder updates and EigenSolver's eigenvector
/// backtransformation.
pub(super) fn column_product(
    a: &DMatrix<f32>,
    r: usize,
    c: usize,
    rows: usize,
    cols: usize,
    v: &[f32],
) -> Vec<f32> {
    assert_eq!(v.len(), cols);
    let mut tmp = vec![0.0f32; rows];
    for (k, &x) in v.iter().enumerate() {
        for (row, slot) in tmp.iter_mut().enumerate() {
            *slot += a[(r + row, c + k)] * x;
        }
    }
    tmp
}

pub(super) fn apply_right(
    a: &mut DMatrix<f32>,
    r: usize,
    c: usize,
    rows: usize,
    cols: usize,
    e: &[f32],
    tau: f32,
) {
    assert_eq!(e.len(), cols.saturating_sub(1));
    if cols == 1 {
        for row in r..r + rows {
            a[(row, c)] *= 1.0 - tau;
        }
    } else if tau != 0.0 {
        let mut tmp = column_product(a, r, c + 1, rows, cols - 1, e);
        for row in 0..rows {
            tmp[row] += a[(r + row, c)];
        }
        for row in 0..rows {
            a[(r + row, c)] -= tau * tmp[row];
        }
        let scaled: Vec<_> = tmp.iter().map(|&x| tau * x).collect();
        for col in 0..e.len() {
            for row in 0..rows {
                a[(r + row, c + 1 + col)] -= e[col] * scaled[row];
            }
        }
    }
}

pub(super) fn hessenberg(mut input: DMatrix<f32>) -> (DMatrix<f32>, DMatrix<f32>) {
    assert_eq!(input.nrows(), input.ncols());
    let n = input.nrows();
    let mut coefficients = vec![0.0; n.saturating_sub(1)];
    for i in 0..n.saturating_sub(1) {
        let remaining = n - i - 1;
        let vector: Vec<_> = (i + 1..n).map(|row| input[(row, i)]).collect();
        let (essential, tau, beta) = reflector(&vector);
        input[(i + 1, i)] = beta;
        for (j, &x) in essential.iter().enumerate() {
            input[(i + 2 + j, i)] = x;
        }
        coefficients[i] = tau;
        apply_left(
            &mut input,
            i + 1,
            i + 1,
            remaining,
            remaining,
            &essential,
            tau,
        );
        apply_right(&mut input, 0, i + 1, n, remaining, &essential, tau);
    }
    // HouseholderSequence::evalTo, separate destination, shift=1. It applies
    // reflectors in reverse order to successively smaller identity corners.
    let mut q = DMatrix::identity(n, n);
    for i in (0..n.saturating_sub(1)).rev() {
        let essential: Vec<_> = (i + 2..n).map(|row| input[(row, i)]).collect();
        apply_left(
            &mut q,
            i + 1,
            i + 1,
            n - i - 1,
            n - i - 1,
            &essential,
            coefficients[i],
        );
    }
    for col in 0..n {
        for row in col + 2..n {
            input[(row, col)] = 0.0;
        }
    }
    (input, q)
}
