//! Purpose: Refactor and solve a matrix whose pivot order is already known, without following links.
//! Rationale: A simulation orders once and refactors thousands of times. Flat arrays keep that inner loop in cache, and runs of consecutive rows become slices the compiler can vectorize.
//! Constraints: Every subtraction happens in the same sequence as the Sparse 1.3 loops, so results are bit-identical. That rules out fused multiply-add.
//! Reference: plans/20261231_185018_ngspice-benchmarks-and-acceleration.md

use super::FactorError;
use super::matrix::{Element, MarkowitzMatrix, NONE};

/// Shorter runs of consecutive rows are cheaper to treat as scattered.
const MIN_RUN: usize = 4;

/// Column-compressed pattern of L and U, in pivot order, and their values.
/// Columns are numbered from 0; entries of a column ascend by row.
pub(crate) struct FactorPlan {
    /// Extent of each column in the entry arrays; one longer than the column count.
    start: Vec<usize>,
    /// Entry of each column's pivot.
    diag: Vec<usize>,
    /// First entry of each column from which rows are consecutive to its end.
    run: Vec<usize>,
    row: Vec<u32>,
    /// Arena element behind each entry.
    source: Vec<u32>,
    /// U by rows for back substitution: extents, then (entry, column) in column order.
    upper_start: Vec<usize>,
    upper: Vec<(u32, u32)>,
    re: Vec<f64>,
    im: Vec<f64>,
    work_re: Vec<f64>,
    work_im: Vec<f64>,
}

fn multiply(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}

fn reciprocal(re: f64, im: f64) -> (f64, f64) {
    if (re >= im && re > -im) || (re < im && re <= -im) {
        let r = im / re;
        let out = 1.0 / (re + r * im);
        (out, -r * out)
    } else {
        let r = re / im;
        let out = -1.0 / (im + r * re);
        (-r * out, out)
    }
}

impl FactorPlan {
    /// Flatten the current pattern. None when a pivot is structurally missing.
    pub(crate) fn compile(matrix: &MarkowitzMatrix) -> Option<Self> {
        let n = matrix.size;
        let mut plan = Self {
            start: vec![0],
            diag: Vec::with_capacity(n),
            run: Vec::with_capacity(n),
            row: Vec::new(),
            source: Vec::new(),
            upper_start: vec![0],
            upper: Vec::new(),
            re: Vec::new(),
            im: Vec::new(),
            work_re: vec![0.0; n],
            work_im: vec![0.0; n],
        };
        let mut entry_of = vec![u32::MAX; matrix.elements.len()];
        for col in 1..=n {
            let mut p = matrix.first_in_col[col];
            let mut pivot = None;
            while p != NONE {
                let element = &matrix.elements[p as usize];
                let entry = plan.row.len();
                if p == matrix.diag[col] {
                    pivot = Some(entry);
                }
                entry_of[p as usize] = entry as u32;
                plan.row.push(element.row as u32 - 1);
                plan.source.push(p);
                p = element.next_in_col;
            }
            let (pivot, end) = (pivot?, plan.row.len());
            let mut run = end;
            while run > pivot + 1 && (run == end || plan.row[run - 1] + 1 == plan.row[run]) {
                run -= 1;
            }
            plan.diag.push(pivot);
            plan.run.push(if end - run >= MIN_RUN { run } else { end });
            plan.start.push(end);
        }
        for step in 1..=n {
            let mut p = matrix.elements[matrix.diag[step] as usize].next_in_row;
            while p != NONE {
                let element = &matrix.elements[p as usize];
                plan.upper.push((entry_of[p as usize], element.col as u32 - 1));
                p = element.next_in_row;
            }
            plan.upper_start.push(plan.upper.len());
        }
        plan.re = vec![0.0; plan.row.len()];
        plan.im = vec![0.0; plan.row.len()];
        Some(plan)
    }

    /// Factor the values in `elements`. Pivot reciprocals are also written back to
    /// their elements, where the determinant is read.
    pub(crate) fn factor(&mut self, elements: &mut [Element], complex: bool) -> Result<(), FactorError> {
        if complex { self.factor_complex(elements)? } else { self.factor_real(elements)? }
        for &d in &self.diag {
            let pivot = &mut elements[self.source[d] as usize];
            pivot.real = self.re[d];
            if complex {
                pivot.imag = self.im[d];
            }
        }
        Ok(())
    }

    /// Subtract `mult` times the part of column `col` below its pivot from `x`.
    #[inline(always)]
    fn eliminate(&self, col: usize, mult: f64, x: &mut [f64]) {
        let (first, run, end) = (self.diag[col] + 1, self.run[col], self.start[col + 1]);
        for (&r, &v) in self.row[first..run].iter().zip(&self.re[first..run]) {
            x[r as usize] -= mult * v;
        }
        if run < end {
            let top = self.row[run] as usize;
            for (t, &v) in x[top..top + (end - run)].iter_mut().zip(&self.re[run..end]) {
                *t -= mult * v;
            }
        }
    }

    fn factor_real(&mut self, elements: &[Element]) -> Result<(), FactorError> {
        let mut work = std::mem::take(&mut self.work_re);
        let outcome = self.factor_real_with(elements, &mut work);
        self.work_re = work;
        outcome
    }

    fn factor_real_with(&mut self, elements: &[Element], work: &mut [f64]) -> Result<(), FactorError> {
        for col in 0..self.diag.len() {
            let (start, diag, end) = (self.start[col], self.diag[col], self.start[col + 1]);
            for (&r, &p) in self.row[start..end].iter().zip(&self.source[start..end]) {
                work[r as usize] = elements[p as usize].real;
            }
            for k in start..diag {
                let r = self.row[k] as usize;
                let mult = work[r] * self.re[self.diag[r]];
                self.re[k] = mult;
                self.eliminate(r, mult, work);
            }
            for k in diag + 1..end {
                self.re[k] = work[self.row[k] as usize];
            }
            if work[col] == 0.0 {
                return Err(FactorError::ZeroDiagonal);
            }
            self.re[diag] = 1.0 / work[col];
        }
        Ok(())
    }

    fn factor_complex(&mut self, elements: &[Element]) -> Result<(), FactorError> {
        for col in 0..self.diag.len() {
            let (start, diag, end) = (self.start[col], self.diag[col], self.start[col + 1]);
            for k in start..end {
                let (r, element) = (self.row[k] as usize, &elements[self.source[k] as usize]);
                self.work_re[r] = element.real;
                self.work_im[r] = element.imag;
            }
            for k in start..diag {
                let r = self.row[k] as usize;
                let d = self.diag[r];
                let m = multiply((self.work_re[r], self.work_im[r]), (self.re[d], self.im[d]));
                (self.re[k], self.im[k]) = m;
                for e in d + 1..self.start[r + 1] {
                    let t = self.row[e] as usize;
                    self.work_re[t] -= m.0 * self.re[e] - m.1 * self.im[e];
                    self.work_im[t] -= m.0 * self.im[e] + m.1 * self.re[e];
                }
            }
            for k in diag + 1..end {
                let r = self.row[k] as usize;
                (self.re[k], self.im[k]) = (self.work_re[r], self.work_im[r]);
            }
            let (re, im) = (self.work_re[col], self.work_im[col]);
            if re.abs() + im.abs() == 0.0 {
                return Err(FactorError::ZeroDiagonal);
            }
            (self.re[diag], self.im[diag]) = reciprocal(re, im);
        }
        Ok(())
    }

    /// Substitute in place. `x` is 1-based, in pivot order.
    pub(crate) fn solve(&self, x: &mut [f64]) {
        let x = &mut x[1..];
        for col in 0..self.diag.len() {
            if x[col] != 0.0 {
                let t = x[col] * self.re[self.diag[col]];
                x[col] = t;
                self.eliminate(col, t, x);
            }
        }
        for step in (0..self.diag.len()).rev() {
            let mut t = x[step];
            for &(entry, col) in &self.upper[self.upper_start[step]..self.upper_start[step + 1]] {
                t -= self.re[entry as usize] * x[col as usize];
            }
            x[step] = t;
        }
    }

    /// Complex counterpart of `solve`.
    pub(crate) fn solve_complex(&self, x_re: &mut [f64], x_im: &mut [f64]) {
        let (x_re, x_im) = (&mut x_re[1..], &mut x_im[1..]);
        for col in 0..self.diag.len() {
            if x_re[col] != 0.0 || x_im[col] != 0.0 {
                let d = self.diag[col];
                let t = multiply((x_re[col], x_im[col]), (self.re[d], self.im[d]));
                (x_re[col], x_im[col]) = t;
                for e in d + 1..self.start[col + 1] {
                    let r = self.row[e] as usize;
                    let m = multiply(t, (self.re[e], self.im[e]));
                    x_re[r] -= m.0;
                    x_im[r] -= m.1;
                }
            }
        }
        for step in (0..self.diag.len()).rev() {
            let (mut re, mut im) = (x_re[step], x_im[step]);
            for &(entry, col) in &self.upper[self.upper_start[step]..self.upper_start[step + 1]] {
                let (e, c) = (entry as usize, col as usize);
                let m = multiply((self.re[e], self.im[e]), (x_re[c], x_im[c]));
                re -= m.0;
                im -= m.1;
            }
            (x_re[step], x_im[step]) = (re, im);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::*;

    /// A 2-D grid Laplacian with unsymmetric coupling; it fills in when factored.
    fn stamp_grid(matrix: &mut MarkowitzMatrix, side: u32, scale: f64) {
        let id = |r: u32, c: u32| r * side + c + 1;
        for r in 0..side {
            for c in 0..side {
                let d = matrix.get_element(id(r, c), id(r, c));
                matrix.el_mut(d).real = 4.5 * scale + f64::from(r * 3 + c) * 0.01;
                matrix.el_mut(d).imag = 0.3 * scale;
                for (r2, c2) in [(r + 1, c), (r, c + 1)] {
                    if r2 < side && c2 < side {
                        let a = matrix.get_element(id(r, c), id(r2, c2));
                        let b = matrix.get_element(id(r2, c2), id(r, c));
                        matrix.el_mut(a).real = -1.0 * scale;
                        matrix.el_mut(b).real = -0.7;
                    }
                }
            }
        }
    }

    /// A refactor must solve the newly stamped system, not the one it was ordered for.
    #[test]
    fn refactor_solves_new_values() {
        const SIDE: u32 = 9;
        let n = (SIDE * SIDE) as usize;
        let mut matrix = MarkowitzMatrix::new(n);
        stamp_grid(&mut matrix, SIDE, 1.0);
        order_and_factor_in_place(&mut matrix).unwrap();
        matrix.clear();
        stamp_grid(&mut matrix, SIDE, 1.7);

        let want: Vec<f64> = (0..n).map(|i| (i as f64 * 0.37).sin()).collect();
        let (mut b, mut c_re, mut c_im) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        for e in &matrix.elements[1..] {
            let row = matrix.int_to_ext_row[e.row as usize] - 1;
            let x = want[matrix.int_to_ext_col[e.col as usize] - 1];
            b[row] += e.real * x;
            c_re[row] += e.real * x;
            c_im[row] += e.imag * x;
        }
        let mut complex = MarkowitzMatrix::new(n);
        stamp_grid(&mut complex, SIDE, 1.0);
        order_and_factor_in_place(&mut complex).unwrap();
        complex.clear();
        stamp_grid(&mut complex, SIDE, 1.7);

        refactor_in_place(&mut matrix).unwrap();
        solve_with_matrix(&matrix, &mut b).unwrap();
        factor_complex_in_place(&mut complex).unwrap();
        solve_complex_with_matrix(&complex, &mut c_re, &mut c_im).unwrap();
        for i in 0..n {
            assert!((b[i] - want[i]).abs() < 1e-12, "real {i}");
            assert!((c_re[i] - want[i]).abs() < 1e-12 && c_im[i].abs() < 1e-12, "complex {i}");
        }
    }

    /// An element added after a refactor must take part in the next one.
    #[test]
    fn new_element_invalidates_the_plan() {
        let mut matrix = MarkowitzMatrix::new(2);
        let (a, d) = (matrix.get_element(1, 1), matrix.get_element(2, 2));
        let stamp = |m: &mut MarkowitzMatrix| {
            m.clear();
            m.el_mut(a).real = 2.0;
            m.el_mut(d).real = 4.0;
        };
        stamp(&mut matrix);
        order_and_factor_in_place(&mut matrix).unwrap();
        stamp(&mut matrix);
        refactor_in_place(&mut matrix).unwrap();
        stamp(&mut matrix);
        let off = matrix.get_element(1, 2);
        matrix.el_mut(off).real = 1.0;
        refactor_in_place(&mut matrix).unwrap();
        let mut b = vec![4.0, 8.0];
        solve_with_matrix(&matrix, &mut b).unwrap();
        assert_eq!(b, [1.0, 2.0]);
    }

    #[test]
    fn zero_pivot_is_reported() {
        let mut matrix = MarkowitzMatrix::new(1);
        let a = matrix.get_element(1, 1);
        matrix.el_mut(a).real = 1.0;
        order_and_factor_in_place(&mut matrix).unwrap();
        matrix.clear();
        assert_eq!(refactor_in_place(&mut matrix), Err(FactorError::ZeroDiagonal));
    }
}
