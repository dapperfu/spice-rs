//! Markowitz pivot search. Port of Sparse 1.3 `spfactor.c` search routines.

use super::matrix::{MarkowitzMatrix, NONE};

const TIES_MULTIPLIER: i64 = 5;

impl MarkowitzMatrix {
    pub(crate) fn count_markowitz(&mut self, step: usize) {
        let size = self.size;
        for i in step..=size {
            let mut count = -1;
            let mut p = self.first_in_row[i];
            while p != NONE && (self.elements[p as usize].col as usize) < step {
                p = self.elements[p as usize].next_in_row;
            }
            while p != NONE {
                count += 1;
                p = self.elements[p as usize].next_in_row;
            }
            self.markowitz_row[i] = count;
        }
        for i in step..=size {
            let mut count = -1;
            let mut p = self.first_in_col[i];
            while p != NONE && (self.elements[p as usize].row as usize) < step {
                p = self.elements[p as usize].next_in_col;
            }
            while p != NONE {
                count += 1;
                p = self.elements[p as usize].next_in_col;
            }
            self.markowitz_col[i] = count;
        }
    }

    pub(crate) fn markowitz_products(&mut self, step: usize) {
        self.singletons = 0;
        for i in step..=self.size {
            let product = self.markowitz_row[i] as i64 * self.markowitz_col[i] as i64;
            self.markowitz_prod[i] = product;
            if product == 0 {
                self.singletons += 1;
            }
        }
    }

    pub(crate) fn search_for_pivot(&mut self, step: usize, diag_pivoting: bool) -> u32 {
        if self.singletons != 0 {
            let chosen = self.search_for_singleton(step);
            if chosen != NONE {
                return chosen;
            }
        }
        if diag_pivoting {
            let chosen = self.quickly_search_diagonal(step);
            if chosen != NONE {
                return chosen;
            }
            let chosen = self.search_diagonal(step);
            if chosen != NONE {
                return chosen;
            }
        }
        self.search_entire_matrix(step)
    }

    fn search_for_singleton(&mut self, step: usize) -> u32 {
        let size = self.size;
        self.markowitz_prod[size + 1] = self.markowitz_prod[step];
        let mut singletons = self.singletons;
        self.singletons -= 1;
        if step > 0 {
            self.markowitz_prod[step - 1] = 0;
        }

        let mut p_idx = size + 1;
        while singletons > 0 {
            singletons -= 1;
            while self.markowitz_prod[p_idx] != 0 {
                if p_idx == 0 {
                    break;
                }
                p_idx -= 1;
            }
            let i_signed = p_idx as i32;
            if p_idx > 0 {
                p_idx -= 1;
            }
            if i_signed < step as i32 {
                break;
            }
            let mut i = i_signed as usize;
            if i > size {
                i = step;
            }

            if self.diag[i] != NONE {
                let chosen = self.diag[i];
                let mag = self.element_mag(chosen);
                if mag > self.abs_threshold
                    && mag > self.rel_threshold * self.find_biggest_in_col_exclude(chosen, step)
                {
                    return chosen;
                }
            } else if self.markowitz_col[i] == 0 {
                let mut chosen = self.first_in_col[i];
                while chosen != NONE && (self.elements[chosen as usize].row as usize) < step {
                    chosen = self.elements[chosen as usize].next_in_col;
                }
                if chosen == NONE {
                    break;
                }
                let mag = self.element_mag(chosen);
                if mag > self.abs_threshold
                    && mag > self.rel_threshold * self.find_biggest_in_col_exclude(chosen, step)
                {
                    return chosen;
                }
                if self.markowitz_row[i] == 0 {
                    let mut chosen = self.first_in_row[i];
                    while chosen != NONE && (self.elements[chosen as usize].col as usize) < step {
                        chosen = self.elements[chosen as usize].next_in_row;
                    }
                    if chosen == NONE {
                        break;
                    }
                    let mag = self.element_mag(chosen);
                    if mag > self.abs_threshold
                        && mag
                            > self.rel_threshold * self.find_biggest_in_col_exclude(chosen, step)
                    {
                        return chosen;
                    }
                }
            } else {
                let mut chosen = self.first_in_row[i];
                while chosen != NONE && (self.elements[chosen as usize].col as usize) < step {
                    chosen = self.elements[chosen as usize].next_in_row;
                }
                if chosen == NONE {
                    break;
                }
                let mag = self.element_mag(chosen);
                if mag > self.abs_threshold
                    && mag > self.rel_threshold * self.find_biggest_in_col_exclude(chosen, step)
                {
                    return chosen;
                }
            }
        }
        self.singletons += 1;
        NONE
    }

    fn quickly_search_diagonal(&mut self, step: usize) -> u32 {
        let size = self.size;
        let mut chosen = NONE;
        let mut min_prod = i64::MAX;
        self.markowitz_prod[size + 1] = self.markowitz_prod[step];
        if step > 0 {
            self.markowitz_prod[step - 1] = -1;
        }
        let mut p_idx = size + 2;
        loop {
            if p_idx == 0 {
                break;
            }
            p_idx -= 1;
            while p_idx < self.markowitz_prod.len() && self.markowitz_prod[p_idx] >= min_prod {
                if p_idx == 0 {
                    break;
                }
                p_idx -= 1;
            }
            let i_raw = p_idx;
            if i_raw < step {
                break;
            }
            let i = if i_raw > size { step } else { i_raw };
            let p_diag = self.diag[i];
            if p_diag == NONE {
                continue;
            }
            let magnitude = self.element_mag(p_diag);
            if magnitude <= self.abs_threshold {
                continue;
            }
            if self.markowitz_prod[i_raw.min(self.markowitz_prod.len() - 1)] == 1
                || (i_raw > size && self.markowitz_prod[step] == 1)
            {
                let mut p_other_row = self.elements[p_diag as usize].next_in_row;
                let mut p_other_col = self.elements[p_diag as usize].next_in_col;
                if p_other_row == NONE && p_other_col == NONE {
                    p_other_row = self.first_in_row[i];
                    while p_other_row != NONE {
                        let col = self.elements[p_other_row as usize].col as usize;
                        if col >= step && col != i {
                            break;
                        }
                        p_other_row = self.elements[p_other_row as usize].next_in_row;
                    }
                    p_other_col = self.first_in_col[i];
                    while p_other_col != NONE {
                        let row = self.elements[p_other_col as usize].row as usize;
                        if row >= step && row != i {
                            break;
                        }
                        p_other_col = self.elements[p_other_col as usize].next_in_col;
                    }
                }
                if p_other_row != NONE && p_other_col != NONE {
                    if self.elements[p_other_row as usize].col
                        == self.elements[p_other_col as usize].row
                    {
                        let largest = self
                            .element_mag(p_other_row)
                            .max(self.element_mag(p_other_col));
                        if magnitude >= largest {
                            return p_diag;
                        }
                    }
                }
            }
            min_prod = if i_raw > size {
                self.markowitz_prod[step]
            } else {
                self.markowitz_prod[i_raw]
            };
            chosen = p_diag;
        }
        if chosen != NONE {
            let largest = self.find_biggest_in_col_exclude(chosen, step);
            if self.element_mag(chosen) <= self.rel_threshold * largest {
                chosen = NONE;
            }
        }
        chosen
    }

    fn search_diagonal(&mut self, step: usize) -> u32 {
        let size = self.size;
        let mut chosen = NONE;
        let mut min_prod = i64::MAX;
        let mut ratio_accepted = 0.0;
        let mut ties = 0i64;
        self.markowitz_prod[size + 1] = self.markowitz_prod[step];
        let mut p_idx = size + 2;
        for j in ((step + 1)..=(size + 1)).rev() {
            p_idx -= 1;
            if self.markowitz_prod[p_idx] > min_prod {
                continue;
            }
            let i = if j > size { step } else { j };
            let p_diag = self.diag[i];
            if p_diag == NONE {
                continue;
            }
            let magnitude = self.element_mag(p_diag);
            if magnitude <= self.abs_threshold {
                continue;
            }
            let largest = self.find_biggest_in_col_exclude(p_diag, step);
            if magnitude <= self.rel_threshold * largest {
                continue;
            }
            let prod = self.markowitz_prod[p_idx];
            if prod < min_prod {
                chosen = p_diag;
                min_prod = prod;
                ratio_accepted = largest / magnitude;
                ties = 0;
            } else {
                ties += 1;
                let ratio = largest / magnitude;
                if ratio < ratio_accepted {
                    chosen = p_diag;
                    ratio_accepted = ratio;
                }
                if ties >= min_prod * TIES_MULTIPLIER {
                    return chosen;
                }
            }
        }
        chosen
    }

    fn search_entire_matrix(&mut self, step: usize) -> u32 {
        let size = self.size;
        let mut chosen = NONE;
        let mut largest_mag = 0.0;
        let mut largest_elt = NONE;
        let mut min_prod = i64::MAX;
        let mut ratio_accepted = 0.0;
        let mut ties = 0i64;

        for i in step..=size {
            let mut p = self.first_in_col[i];
            while p != NONE && (self.elements[p as usize].row as usize) < step {
                p = self.elements[p as usize].next_in_col;
            }
            let largest_in_col = self.find_largest_in_col(p);
            if largest_in_col == 0.0 {
                continue;
            }
            while p != NONE {
                let magnitude = self.element_mag(p);
                if magnitude > largest_mag {
                    largest_mag = magnitude;
                    largest_elt = p;
                }
                let row = self.elements[p as usize].row as usize;
                let col = self.elements[p as usize].col as usize;
                let product = self.markowitz_row[row] as i64 * self.markowitz_col[col] as i64;
                if product <= min_prod
                    && magnitude > self.rel_threshold * largest_in_col
                    && magnitude > self.abs_threshold
                {
                    if product < min_prod {
                        chosen = p;
                        min_prod = product;
                        ratio_accepted = largest_in_col / magnitude;
                        ties = 0;
                    } else {
                        ties += 1;
                        let ratio = largest_in_col / magnitude;
                        if ratio < ratio_accepted {
                            chosen = p;
                            ratio_accepted = ratio;
                        }
                        if ties >= min_prod * TIES_MULTIPLIER {
                            return chosen;
                        }
                    }
                }
                p = self.elements[p as usize].next_in_col;
            }
        }
        if chosen != NONE {
            return chosen;
        }
        if largest_mag == 0.0 {
            self.error_singular = true;
            return NONE;
        }
        largest_elt
    }

    pub(crate) fn find_largest_in_col(&self, mut p: u32) -> f64 {
        let mut largest: f64 = 0.0;
        while p != NONE {
            largest = largest.max(self.element_mag(p));
            p = self.elements[p as usize].next_in_col;
        }
        largest
    }

    pub(crate) fn find_biggest_in_col_exclude(&self, element: u32, step: usize) -> f64 {
        let row = self.elements[element as usize].row;
        let col = self.elements[element as usize].col as usize;
        let mut p = self.first_in_col[col];
        while p != NONE && (self.elements[p as usize].row as usize) < step {
            p = self.elements[p as usize].next_in_col;
        }
        if p == NONE {
            return 0.0;
        }
        let mut largest = if self.elements[p as usize].row != row {
            self.element_mag(p)
        } else {
            0.0
        };
        loop {
            p = self.elements[p as usize].next_in_col;
            if p == NONE {
                break;
            }
            let mag = self.element_mag(p);
            if mag > largest && self.elements[p as usize].row != row {
                largest = mag;
            }
        }
        largest
    }
}
