//! Sparse 1.3 factorization: order-and-factor and numeric refactor.

use super::matrix::{MarkowitzMatrix, NONE};
use super::FactorError;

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

fn cmplx_mul(a_re: f64, a_im: f64, b_re: f64, b_im: f64) -> (f64, f64) {
    (a_re * b_re - a_im * b_im, a_re * b_im + a_im * b_re)
}

impl MarkowitzMatrix {
    pub(crate) fn order_and_factor(&mut self, complex: bool) -> Result<(), FactorError> {
        self.complex = complex;
        self.error_singular = false;
        let size = self.size;
        if size == 0 {
            self.factored = true;
            self.needs_ordering = false;
            return Ok(());
        }

        let mut step = 1usize;
        let mut reordering_required = false;

        if !self.needs_ordering {
            for s in 1..=size {
                step = s;
                let pivot = self.diag[s];
                if pivot == NONE {
                    reordering_required = true;
                    break;
                }
                let next = self.elements[pivot as usize].next_in_col;
                let largest = self.find_largest_in_col(next);
                if largest * self.rel_threshold < self.element_mag(pivot) {
                    if complex {
                        self.complex_row_col_elimination(pivot);
                    } else {
                        self.real_row_col_elimination(pivot);
                    }
                } else {
                    reordering_required = true;
                    break;
                }
            }
            if !reordering_required {
                self.needs_ordering = false;
                self.reordered = true;
                self.factored = true;
                return Ok(());
            }
        } else {
            step = 1;
            if !self.rows_linked {
                self.link_rows();
            }
            self.ensure_internal_vectors();
        }

        if !self.rows_linked {
            self.link_rows();
        }
        self.ensure_internal_vectors();
        self.count_markowitz(step);
        self.markowitz_products(step);

        for s in step..=size {
            let pivot = self.search_for_pivot(s, true);
            if pivot == NONE {
                self.error_singular = true;
                return Err(FactorError::Singular);
            }
            self.exchange_rows_and_cols(pivot, s);
            self.recompute_markowitz_prod(s);
            let pivot = self.diag[s];
            if pivot == NONE {
                self.error_singular = true;
                return Err(FactorError::Singular);
            }
            if complex {
                self.complex_row_col_elimination(pivot);
            } else {
                self.real_row_col_elimination(pivot);
            }
            if self.error_singular {
                return Err(FactorError::Singular);
            }
            self.update_markowitz_numbers(pivot);
        }

        self.needs_ordering = false;
        self.reordered = true;
        self.factored = true;
        Ok(())
    }

    pub(crate) fn factor_numeric(&mut self, complex: bool) -> Result<(), FactorError> {
        self.complex = complex;
        if self.needs_ordering {
            return self.order_and_factor(complex);
        }
        if !self.rows_linked {
            self.link_rows();
        }
        self.ensure_internal_vectors();
        let size = self.size;
        if size == 0 {
            self.factored = true;
            return Ok(());
        }
        if complex {
            self.factor_complex()
        } else {
            self.factor_real()
        }
    }

    fn factor_real(&mut self) -> Result<(), FactorError> {
        let size = self.size;
        let d1 = self.diag[1];
        if d1 == NONE || self.elements[d1 as usize].real == 0.0 {
            self.error_singular = true;
            return Err(FactorError::ZeroDiagonal);
        }
        self.elements[d1 as usize].real = 1.0 / self.elements[d1 as usize].real;

        for step in 2..=size {
            let mut dest = vec![0.0; size + 1];
            let mut p = self.first_in_col[step];
            while p != NONE {
                dest[self.elements[p as usize].row as usize] = self.elements[p as usize].real;
                p = self.elements[p as usize].next_in_col;
            }
            let mut p_col = self.first_in_col[step];
            while p_col != NONE && (self.elements[p_col as usize].row as usize) < step {
                let row = self.elements[p_col as usize].row as usize;
                let diag = self.diag[row];
                dest[row] *= self.elements[diag as usize].real;
                let mult = dest[row];
                self.elements[p_col as usize].real = mult;
                let mut p_el = self.elements[diag as usize].next_in_col;
                while p_el != NONE {
                    dest[self.elements[p_el as usize].row as usize] -=
                        mult * self.elements[p_el as usize].real;
                    p_el = self.elements[p_el as usize].next_in_col;
                }
                p_col = self.elements[p_col as usize].next_in_col;
            }
            let mut p = self.diag[step];
            if p == NONE {
                self.error_singular = true;
                return Err(FactorError::ZeroDiagonal);
            }
            p = self.elements[p as usize].next_in_col;
            while p != NONE {
                self.elements[p as usize].real = dest[self.elements[p as usize].row as usize];
                p = self.elements[p as usize].next_in_col;
            }
            if dest[step] == 0.0 {
                self.error_singular = true;
                return Err(FactorError::ZeroDiagonal);
            }
            let diag = self.diag[step];
            self.elements[diag as usize].real = 1.0 / dest[step];
        }
        self.factored = true;
        Ok(())
    }

    fn factor_complex(&mut self) -> Result<(), FactorError> {
        let size = self.size;
        let d1 = self.diag[1];
        if d1 == NONE || self.element_mag(d1) == 0.0 {
            self.error_singular = true;
            return Err(FactorError::ZeroDiagonal);
        }
        let (re, im) = cmplx_reciprocal(
            self.elements[d1 as usize].real,
            self.elements[d1 as usize].imag,
        );
        self.elements[d1 as usize].real = re;
        self.elements[d1 as usize].imag = im;

        for step in 2..=size {
            let mut dest_re = vec![0.0; size + 1];
            let mut dest_im = vec![0.0; size + 1];
            let mut p = self.first_in_col[step];
            while p != NONE {
                let row = self.elements[p as usize].row as usize;
                dest_re[row] = self.elements[p as usize].real;
                dest_im[row] = self.elements[p as usize].imag;
                p = self.elements[p as usize].next_in_col;
            }
            let mut p_col = self.first_in_col[step];
            while p_col != NONE && (self.elements[p_col as usize].row as usize) < step {
                let row = self.elements[p_col as usize].row as usize;
                let diag = self.diag[row];
                let (mre, mim) = cmplx_mul(
                    dest_re[row],
                    dest_im[row],
                    self.elements[diag as usize].real,
                    self.elements[diag as usize].imag,
                );
                dest_re[row] = mre;
                dest_im[row] = mim;
                self.elements[p_col as usize].real = mre;
                self.elements[p_col as usize].imag = mim;
                let mut p_el = self.elements[diag as usize].next_in_col;
                while p_el != NONE {
                    let r = self.elements[p_el as usize].row as usize;
                    dest_re[r] -= mre * self.elements[p_el as usize].real
                        - mim * self.elements[p_el as usize].imag;
                    dest_im[r] -= mre * self.elements[p_el as usize].imag
                        + mim * self.elements[p_el as usize].real;
                    p_el = self.elements[p_el as usize].next_in_col;
                }
                p_col = self.elements[p_col as usize].next_in_col;
            }
            let diag = self.diag[step];
            if diag == NONE {
                self.error_singular = true;
                return Err(FactorError::ZeroDiagonal);
            }
            let mut p = self.elements[diag as usize].next_in_col;
            while p != NONE {
                let row = self.elements[p as usize].row as usize;
                self.elements[p as usize].real = dest_re[row];
                self.elements[p as usize].imag = dest_im[row];
                p = self.elements[p as usize].next_in_col;
            }
            if dest_re[step].abs() + dest_im[step].abs() == 0.0 {
                self.error_singular = true;
                return Err(FactorError::ZeroDiagonal);
            }
            let (re, im) = cmplx_reciprocal(dest_re[step], dest_im[step]);
            self.elements[diag as usize].real = re;
            self.elements[diag as usize].imag = im;
        }
        self.factored = true;
        Ok(())
    }

    fn exchange_rows_and_cols(&mut self, pivot: u32, step: usize) {
        let row = self.elements[pivot as usize].row as usize;
        let col = self.elements[pivot as usize].col as usize;
        if row == step && col == step {
            return;
        }
        if row == col {
            self.row_exchange(step, row);
            self.col_exchange(step, col);
            self.diag.swap(row, step);
        } else {
            if row != step {
                self.row_exchange(step, row);
                self.number_of_interchanges_is_odd = !self.number_of_interchanges_is_odd;
            }
            if col != step {
                self.col_exchange(step, col);
                self.number_of_interchanges_is_odd = !self.number_of_interchanges_is_odd;
            }
            self.refresh_diag(step);
            if row != step {
                self.refresh_diag(row);
            }
            if col != step {
                self.refresh_diag(col);
            }
        }
    }

    fn refresh_diag(&mut self, i: usize) {
        self.diag[i] = self.find_or_create_in_col(i as i32, i as i32, false, false);
    }

    fn recompute_markowitz_prod(&mut self, step: usize) {
        self.singletons = 0;
        for i in step..=self.size {
            if i < self.markowitz_prod.len() {
                let product = self.markowitz_row[i] as i64 * self.markowitz_col[i] as i64;
                self.markowitz_prod[i] = product;
                if product == 0 {
                    self.singletons += 1;
                }
            }
        }
    }

    fn row_exchange(&mut self, mut row1: usize, mut row2: usize) {
        if row1 > row2 {
            std::mem::swap(&mut row1, &mut row2);
        }
        self.first_in_row.swap(row1, row2);
        let mut p = self.first_in_row[row1];
        while p != NONE {
            self.elements[p as usize].row = row1 as i32;
            p = self.elements[p as usize].next_in_row;
        }
        let mut p = self.first_in_row[row2];
        while p != NONE {
            self.elements[p as usize].row = row2 as i32;
            p = self.elements[p as usize].next_in_row;
        }
        for col in 1..=self.size {
            self.resort_column(col);
        }
        if row1 < self.markowitz_row.len() && row2 < self.markowitz_row.len() {
            self.markowitz_row.swap(row1, row2);
        }
        self.int_to_ext_row.swap(row1, row2);
        let e1 = self.int_to_ext_row[row1];
        let e2 = self.int_to_ext_row[row2];
        if e1 < self.ext_to_int_row.len() {
            self.ext_to_int_row[e1] = row1;
        }
        if e2 < self.ext_to_int_row.len() {
            self.ext_to_int_row[e2] = row2;
        }
    }

    fn col_exchange(&mut self, mut col1: usize, mut col2: usize) {
        if col1 > col2 {
            std::mem::swap(&mut col1, &mut col2);
        }
        self.first_in_col.swap(col1, col2);
        let mut p = self.first_in_col[col1];
        while p != NONE {
            self.elements[p as usize].col = col1 as i32;
            p = self.elements[p as usize].next_in_col;
        }
        let mut p = self.first_in_col[col2];
        while p != NONE {
            self.elements[p as usize].col = col2 as i32;
            p = self.elements[p as usize].next_in_col;
        }
        for row in 1..=self.size {
            self.resort_row(row);
        }
        if col1 < self.markowitz_col.len() && col2 < self.markowitz_col.len() {
            self.markowitz_col.swap(col1, col2);
        }
        self.int_to_ext_col.swap(col1, col2);
        let e1 = self.int_to_ext_col[col1];
        let e2 = self.int_to_ext_col[col2];
        if e1 < self.ext_to_int_col.len() {
            self.ext_to_int_col[e1] = col1;
        }
        if e2 < self.ext_to_int_col.len() {
            self.ext_to_int_col[e2] = col2;
        }
    }

    fn resort_column(&mut self, col: usize) {
        let mut ids = Vec::new();
        let mut p = self.first_in_col[col];
        while p != NONE {
            ids.push(p);
            p = self.elements[p as usize].next_in_col;
        }
        ids.sort_by_key(|&id| self.elements[id as usize].row);
        self.first_in_col[col] = ids.first().copied().unwrap_or(NONE);
        for i in 0..ids.len() {
            self.elements[ids[i] as usize].next_in_col = ids.get(i + 1).copied().unwrap_or(NONE);
        }
    }

    fn resort_row(&mut self, row: usize) {
        let mut ids = Vec::new();
        let mut p = self.first_in_row[row];
        while p != NONE {
            ids.push(p);
            p = self.elements[p as usize].next_in_row;
        }
        ids.sort_by_key(|&id| self.elements[id as usize].col);
        self.first_in_row[row] = ids.first().copied().unwrap_or(NONE);
        for i in 0..ids.len() {
            self.elements[ids[i] as usize].next_in_row = ids.get(i + 1).copied().unwrap_or(NONE);
        }
    }

    fn real_row_col_elimination(&mut self, pivot: u32) {
        if self.elements[pivot as usize].real.abs() == 0.0 {
            self.error_singular = true;
            return;
        }
        self.elements[pivot as usize].real = 1.0 / self.elements[pivot as usize].real;
        let pivot_inv = self.elements[pivot as usize].real;
        let mut upper = self.elements[pivot as usize].next_in_row;
        while upper != NONE {
            self.elements[upper as usize].real *= pivot_inv;
            let upper_val = self.elements[upper as usize].real;
            let upper_col = self.elements[upper as usize].col;
            let mut lower = self.elements[pivot as usize].next_in_col;
            while lower != NONE {
                let row = self.elements[lower as usize].row;
                let mut sub_prev = NONE;
                let mut sub = self.first_in_col[upper_col as usize];
                while sub != NONE && self.elements[sub as usize].row < row {
                    sub_prev = sub;
                    sub = self.elements[sub as usize].next_in_col;
                }
                if sub == NONE || self.elements[sub as usize].row > row {
                    sub = self.create_element(row, upper_col, sub_prev, true);
                    self.bump_markowitz_fillin(row as usize, upper_col as usize);
                }
                let lower_val = self.elements[lower as usize].real;
                self.elements[sub as usize].real -= upper_val * lower_val;
                lower = self.elements[lower as usize].next_in_col;
            }
            upper = self.elements[upper as usize].next_in_row;
        }
    }

    fn complex_row_col_elimination(&mut self, pivot: u32) {
        if self.element_mag(pivot) == 0.0 {
            self.error_singular = true;
            return;
        }
        let (pre, pim) = cmplx_reciprocal(
            self.elements[pivot as usize].real,
            self.elements[pivot as usize].imag,
        );
        self.elements[pivot as usize].real = pre;
        self.elements[pivot as usize].imag = pim;
        let mut upper = self.elements[pivot as usize].next_in_row;
        while upper != NONE {
            let (ure, uim) = cmplx_mul(
                self.elements[upper as usize].real,
                self.elements[upper as usize].imag,
                pre,
                pim,
            );
            self.elements[upper as usize].real = ure;
            self.elements[upper as usize].imag = uim;
            let upper_col = self.elements[upper as usize].col;
            let mut lower = self.elements[pivot as usize].next_in_col;
            while lower != NONE {
                let row = self.elements[lower as usize].row;
                let mut sub_prev = NONE;
                let mut sub = self.first_in_col[upper_col as usize];
                while sub != NONE && self.elements[sub as usize].row < row {
                    sub_prev = sub;
                    sub = self.elements[sub as usize].next_in_col;
                }
                if sub == NONE || self.elements[sub as usize].row > row {
                    sub = self.create_element(row, upper_col, sub_prev, true);
                    self.bump_markowitz_fillin(row as usize, upper_col as usize);
                }
                let lre = self.elements[lower as usize].real;
                let lim = self.elements[lower as usize].imag;
                self.elements[sub as usize].real -= ure * lre - uim * lim;
                self.elements[sub as usize].imag -= ure * lim + uim * lre;
                lower = self.elements[lower as usize].next_in_col;
            }
            upper = self.elements[upper as usize].next_in_row;
        }
    }

    fn bump_markowitz_fillin(&mut self, row: usize, col: usize) {
        if row < self.markowitz_row.len() {
            self.markowitz_row[row] += 1;
            self.markowitz_prod[row] =
                self.markowitz_row[row] as i64 * self.markowitz_col[row] as i64;
            if self.markowitz_row[row] == 1 && self.markowitz_col[row] != 0 {
                self.singletons -= 1;
            }
        }
        if col < self.markowitz_col.len() {
            self.markowitz_col[col] += 1;
            self.markowitz_prod[col] =
                self.markowitz_col[col] as i64 * self.markowitz_row[col] as i64;
            if self.markowitz_row[col] != 0 && self.markowitz_col[col] == 1 {
                self.singletons -= 1;
            }
        }
    }

    fn update_markowitz_numbers(&mut self, pivot: u32) {
        let mut col_ptr = self.elements[pivot as usize].next_in_col;
        while col_ptr != NONE {
            let row = self.elements[col_ptr as usize].row as usize;
            self.markowitz_row[row] -= 1;
            self.markowitz_prod[row] =
                self.markowitz_row[row] as i64 * self.markowitz_col[row] as i64;
            if self.markowitz_row[row] == 0 {
                self.singletons += 1;
            }
            col_ptr = self.elements[col_ptr as usize].next_in_col;
        }
        let mut row_ptr = self.elements[pivot as usize].next_in_row;
        while row_ptr != NONE {
            let col = self.elements[row_ptr as usize].col as usize;
            self.markowitz_col[col] -= 1;
            self.markowitz_prod[col] =
                self.markowitz_row[col] as i64 * self.markowitz_col[col] as i64;
            if self.markowitz_col[col] == 0 && self.markowitz_row[col] != 0 {
                self.singletons += 1;
            }
            row_ptr = self.elements[row_ptr as usize].next_in_row;
        }
    }
}

/// Full Markowitz order and real LU factor in place.
pub fn order_and_factor_in_place(matrix: &mut MarkowitzMatrix) -> Result<(), FactorError> {
    matrix.order_and_factor(false)
}

/// Numeric refactor using the existing pivot order.
pub fn refactor_in_place(matrix: &mut MarkowitzMatrix) -> Result<(), FactorError> {
    matrix.factor_numeric(false)
}

/// Complex numeric refactor using the existing pivot order.
pub fn factor_complex_in_place(matrix: &mut MarkowitzMatrix) -> Result<(), FactorError> {
    matrix.factor_numeric(true)
}

/// Full Markowitz order and complex LU factor in place.
pub fn order_and_factor_complex_in_place(matrix: &mut MarkowitzMatrix) -> Result<(), FactorError> {
    matrix.needs_ordering = true;
    matrix.order_and_factor(true)
}
