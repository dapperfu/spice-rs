//! Forward/back substitution, determinant, and PZ column operations.

use super::matrix::{MarkowitzMatrix, NONE};
use super::FactorError;

fn cmplx_mul(a_re: f64, a_im: f64, b_re: f64, b_im: f64) -> (f64, f64) {
    (a_re * b_re - a_im * b_im, a_re * b_im + a_im * b_re)
}

fn cmplx_reciprocal(re: f64, im: f64) -> (f64, f64) {
    if (re >= im && re > -im) || (re < im && re <= -im) {
        let r = im / re;
        let out_re = 1.0 / (re + r * im);
        (out_re, -r * out_re)
    } else {
        let r = re / im;
        let out_im = -1.0 / (im + r * re);
        (-r * out_im, out_im)
    }
}

/// Substitution through the linked elements, for factors left there by the ordering pass.
fn solve_linked(matrix: &MarkowitzMatrix, intermediate: &mut [f64]) -> Result<(), FactorError> {
    let n = matrix.size;
    for i in 1..=n {
        let temp0 = intermediate[i];
        if temp0 != 0.0 {
            let pivot = matrix.diag[i];
            if pivot == NONE {
                return Err(FactorError::Singular);
            }
            let temp = temp0 * matrix.elements[pivot as usize].real;
            intermediate[i] = temp;
            let mut p = matrix.elements[pivot as usize].next_in_col;
            while p != NONE {
                let row = matrix.elements[p as usize].row as usize;
                intermediate[row] -= temp * matrix.elements[p as usize].real;
                p = matrix.elements[p as usize].next_in_col;
            }
        }
    }
    for i in (1..=n).rev() {
        let mut temp = intermediate[i];
        let diag = matrix.diag[i];
        if diag == NONE {
            return Err(FactorError::Singular);
        }
        let mut p = matrix.elements[diag as usize].next_in_row;
        while p != NONE {
            let col = matrix.elements[p as usize].col as usize;
            temp -= matrix.elements[p as usize].real * intermediate[col];
            p = matrix.elements[p as usize].next_in_row;
        }
        intermediate[i] = temp;
    }
    Ok(())
}

/// Solve `A x = b` with a factored real matrix.
///
/// `b` is 0-based length `n` holding external RHS entries `rhs[1..=n]`.
pub fn solve_with_matrix(matrix: &MarkowitzMatrix, b: &mut [f64]) -> Result<(), FactorError> {
    let n = matrix.size;
    if n == 0 {
        return Ok(());
    }
    if b.len() < n {
        return Err(FactorError::Singular);
    }
    let mut intermediate = vec![0.0; n + 1];
    for i in 1..=n {
        let ext = matrix.int_to_ext_row[i];
        intermediate[i] = if ext >= 1 && ext <= n { b[ext - 1] } else { 0.0 };
    }
    match &matrix.plan {
        Some(plan) if matrix.factors_in_plan => plan.solve(&mut intermediate),
        _ => solve_linked(matrix, &mut intermediate)?,
    }
    for i in 1..=n {
        let ext = matrix.int_to_ext_col[i];
        if ext >= 1 && ext <= n {
            b[ext - 1] = intermediate[i];
        }
    }
    Ok(())
}

/// Complex counterpart of `solve_linked`.
fn solve_complex_linked(
    matrix: &MarkowitzMatrix,
    int_re: &mut [f64],
    int_im: &mut [f64],
) -> Result<(), FactorError> {
    let n = matrix.size;
    for i in 1..=n {
        if int_re[i] != 0.0 || int_im[i] != 0.0 {
            let pivot = matrix.diag[i];
            if pivot == NONE {
                return Err(FactorError::Singular);
            }
            let (tre, tim) = cmplx_mul(
                int_re[i],
                int_im[i],
                matrix.elements[pivot as usize].real,
                matrix.elements[pivot as usize].imag,
            );
            int_re[i] = tre;
            int_im[i] = tim;
            let mut p = matrix.elements[pivot as usize].next_in_col;
            while p != NONE {
                let row = matrix.elements[p as usize].row as usize;
                let (mre, mim) = cmplx_mul(
                    tre,
                    tim,
                    matrix.elements[p as usize].real,
                    matrix.elements[p as usize].imag,
                );
                int_re[row] -= mre;
                int_im[row] -= mim;
                p = matrix.elements[p as usize].next_in_col;
            }
        }
    }
    for i in (1..=n).rev() {
        let mut tre = int_re[i];
        let mut tim = int_im[i];
        let diag = matrix.diag[i];
        if diag == NONE {
            return Err(FactorError::Singular);
        }
        let mut p = matrix.elements[diag as usize].next_in_row;
        while p != NONE {
            let col = matrix.elements[p as usize].col as usize;
            let (mre, mim) = cmplx_mul(
                matrix.elements[p as usize].real,
                matrix.elements[p as usize].imag,
                int_re[col],
                int_im[col],
            );
            tre -= mre;
            tim -= mim;
            p = matrix.elements[p as usize].next_in_row;
        }
        int_re[i] = tre;
        int_im[i] = tim;
    }
    Ok(())
}

/// Solve a factored complex system. `b_re`/`b_im` are 0-based external RHS.
pub fn solve_complex_with_matrix(
    matrix: &MarkowitzMatrix,
    b_re: &mut [f64],
    b_im: &mut [f64],
) -> Result<(), FactorError> {
    let n = matrix.size;
    if n == 0 {
        return Ok(());
    }
    let mut int_re = vec![0.0; n + 1];
    let mut int_im = vec![0.0; n + 1];
    for i in 1..=n {
        let ext = matrix.int_to_ext_row[i];
        if ext >= 1 && ext <= n {
            int_re[i] = b_re[ext - 1];
            int_im[i] = b_im[ext - 1];
        }
    }
    match &matrix.plan {
        Some(plan) if matrix.factors_in_plan => plan.solve_complex(&mut int_re, &mut int_im),
        _ => solve_complex_linked(matrix, &mut int_re, &mut int_im)?,
    }
    for i in 1..=n {
        let ext = matrix.int_to_ext_col[i];
        if ext >= 1 && ext <= n {
            b_re[ext - 1] = int_re[i];
            b_im[ext - 1] = int_im[i];
        }
    }
    Ok(())
}

/// Complex determinant as `(real, imag, base10_exponent)`.
pub fn determinant_complex(matrix: &MarkowitzMatrix) -> (f64, f64, i32) {
    if matrix.error_singular {
        return (0.0, 0.0, 0);
    }
    let mut det_re = 1.0;
    let mut det_im = 0.0;
    let mut exp = 0i32;
    for i in 1..=matrix.size {
        let diag = matrix.diag[i];
        if diag == NONE {
            return (0.0, 0.0, 0);
        }
        let (pre, pim) = cmplx_reciprocal(
            matrix.elements[diag as usize].real,
            matrix.elements[diag as usize].imag,
        );
        let (nre, nim) = cmplx_mul(det_re, det_im, pre, pim);
        det_re = nre;
        det_im = nim;
        let mut norm = det_re.abs().max(det_im.abs());
        if norm != 0.0 {
            while norm >= 1.0e12 {
                det_re *= 1.0e-12;
                det_im *= 1.0e-12;
                exp += 12;
                norm = det_re.abs().max(det_im.abs());
            }
            while norm < 1.0e-12 {
                det_re *= 1.0e12;
                det_im *= 1.0e12;
                exp -= 12;
                norm = det_re.abs().max(det_im.abs());
            }
        }
    }
    let mut norm = det_re.abs().max(det_im.abs());
    if norm != 0.0 {
        while norm >= 10.0 {
            det_re *= 0.1;
            det_im *= 0.1;
            exp += 1;
            norm = det_re.abs().max(det_im.abs());
        }
        while norm < 1.0 {
            det_re *= 10.0;
            det_im *= 10.0;
            exp -= 1;
            norm = det_re.abs().max(det_im.abs());
        }
    }
    if matrix.number_of_interchanges_is_odd {
        det_re = -det_re;
        det_im = -det_im;
    }
    (det_re, det_im, exp)
}

/// Add external column `addend_col` into external column `accum_col`.
pub fn add_col(matrix: &mut MarkowitzMatrix, accum_col: usize, addend_col: usize) {
    if accum_col == 0 || addend_col == 0 {
        return;
    }
    let accum = *matrix
        .ext_to_int_col
        .get(accum_col)
        .unwrap_or(&accum_col);
    let addend = *matrix
        .ext_to_int_col
        .get(addend_col)
        .unwrap_or(&addend_col);
    if accum == 0 || addend == 0 {
        return;
    }
    let mut add = matrix.first_in_col[addend];
    while add != NONE {
        let row = matrix.elements[add as usize].row;
        let dst = matrix.find_or_create_in_col(row, accum as i32, true, false);
        matrix.elements[dst as usize].real += matrix.elements[add as usize].real;
        matrix.elements[dst as usize].imag += matrix.elements[add as usize].imag;
        add = matrix.elements[add as usize].next_in_col;
    }
}

/// Zero every entry in an external column.
pub fn zero_col(matrix: &mut MarkowitzMatrix, col: usize) {
    if col == 0 {
        return;
    }
    let int_col = *matrix.ext_to_int_col.get(col).unwrap_or(&col);
    if int_col == 0 || int_col > matrix.size {
        return;
    }
    let mut p = matrix.first_in_col[int_col];
    while p != NONE {
        matrix.elements[p as usize].real = 0.0;
        matrix.elements[p as usize].imag = 0.0;
        p = matrix.elements[p as usize].next_in_col;
    }
}
