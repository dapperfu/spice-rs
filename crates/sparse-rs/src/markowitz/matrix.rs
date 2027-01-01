//! Arena-based Sparse 1.3 matrix frame.

use super::plan::FactorPlan;

/// Sentinel replacing a NULL element pointer.
pub const NONE: u32 = u32::MAX;

/// One structurally nonzero matrix entry.
#[derive(Clone, Copy, Debug)]
pub struct Element {
    pub real: f64,
    pub imag: f64,
    pub row: i32,
    pub col: i32,
    pub next_in_row: u32,
    pub next_in_col: u32,
}

/// Linked-list sparse matrix matching Sparse 1.3 `MatrixFrame`.
pub struct MarkowitzMatrix {
    pub size: usize,
    pub elements: Vec<Element>,
    pub first_in_row: Vec<u32>,
    pub first_in_col: Vec<u32>,
    pub diag: Vec<u32>,
    pub markowitz_row: Vec<i32>,
    pub markowitz_col: Vec<i32>,
    pub markowitz_prod: Vec<i64>,
    pub int_to_ext_row: Vec<usize>,
    pub int_to_ext_col: Vec<usize>,
    pub ext_to_int_row: Vec<usize>,
    pub ext_to_int_col: Vec<usize>,
    pub intermediate: Vec<f64>,
    pub rel_threshold: f64,
    pub abs_threshold: f64,
    pub complex: bool,
    pub previous_complex: bool,
    pub factored: bool,
    pub needs_ordering: bool,
    pub rows_linked: bool,
    pub reordered: bool,
    pub number_of_interchanges_is_odd: bool,
    pub singletons: i32,
    pub fillins: i32,
    pub originals: i32,
    pub error_singular: bool,
    allocated_size: usize,
    /// Flat form of the current pattern and pivot order, built on the first refactor.
    pub(crate) plan: Option<FactorPlan>,
    /// True while `plan`, not `elements`, holds the LU factors.
    pub(crate) factors_in_plan: bool,
    /// Scratch list for the pivot exchanges.
    pub(crate) sort_buffer: Vec<u32>,
}

impl MarkowitzMatrix {
    /// Create an empty matrix of order `size`. Matches `spCreate`.
    pub fn new(size: usize) -> Self {
        let allocated = size.max(6);
        let n = allocated + 1;
        let mut int_to_ext_row = vec![0; n];
        let mut int_to_ext_col = vec![0; n];
        let mut ext_to_int_row = vec![0; n];
        let mut ext_to_int_col = vec![0; n];
        for i in 1..=allocated {
            int_to_ext_row[i] = i;
            int_to_ext_col[i] = i;
            ext_to_int_row[i] = i;
            ext_to_int_col[i] = i;
        }
        Self {
            size,
            elements: vec![Element {
                real: 0.0,
                imag: 0.0,
                row: 0,
                col: 0,
                next_in_row: NONE,
                next_in_col: NONE,
            }],
            first_in_row: vec![NONE; n],
            first_in_col: vec![NONE; n],
            diag: vec![NONE; n],
            markowitz_row: vec![0; n],
            markowitz_col: vec![0; n],
            markowitz_prod: vec![0; n + 2],
            int_to_ext_row,
            int_to_ext_col,
            ext_to_int_row,
            ext_to_int_col,
            intermediate: vec![0.0; 2 * (allocated + 1)],
            rel_threshold: 1.0e-3,
            abs_threshold: 0.0,
            complex: true,
            previous_complex: true,
            factored: false,
            needs_ordering: true,
            rows_linked: false,
            reordered: false,
            number_of_interchanges_is_odd: false,
            singletons: 0,
            fillins: 0,
            originals: 0,
            error_singular: false,
            allocated_size: allocated,
            plan: None,
            factors_in_plan: false,
            sort_buffer: Vec::new(),
        }
    }

    pub fn set_abs_threshold(&mut self, abs_threshold: f64) {
        self.abs_threshold = abs_threshold;
    }

    /// Find or create element at internal `(row, col)`. Matches `spGetElement`
    /// with TRANSLATE already applied by the caller.
    pub fn get_element(&mut self, row: u32, col: u32) -> u32 {
        let row = row as usize;
        let col = col as usize;
        if row == 0 || col == 0 {
            return NONE;
        }
        if row > self.size || col > self.size {
            self.enlarge(row.max(col));
        }
        if row == col && self.diag[row] != NONE {
            return self.diag[row];
        }
        self.find_or_create_in_col(row as i32, col as i32, true, false)
    }

    pub fn el(&self, idx: u32) -> &Element {
        &self.elements[idx as usize]
    }

    pub fn el_mut(&mut self, idx: u32) -> &mut Element {
        &mut self.elements[idx as usize]
    }

    /// Zero every stored value. Matches `spClear`.
    pub fn clear(&mut self) {
        for element in &mut self.elements {
            element.real = 0.0;
            element.imag = 0.0;
        }
        self.factors_in_plan = false;
        self.factored = false;
        self.error_singular = false;
        self.previous_complex = self.complex;
    }

    /// Preorder MNA matrices so zero diagonals receive ±1 twins.
    /// Port of `spMNA_Preorder`.
    pub fn mna_preorder(&mut self) {
        if self.rows_linked {
            return;
        }
        let size = self.size;
        self.reordered = true;
        self.plan = None;
        let mut start_at = 1usize;
        loop {
            let mut another_pass = false;
            let mut swapped = false;
            for j in start_at..=size {
                if self.diag[j] == NONE {
                    let (twins, twin1, twin2) = self.count_twins(j);
                    if twins == 1 {
                        self.swap_cols_preorder(twin1, twin2);
                        swapped = true;
                    } else if twins > 1 && !another_pass {
                        another_pass = true;
                        start_at = j;
                    }
                }
            }
            if another_pass {
                for j in start_at..=size {
                    if swapped {
                        break;
                    }
                    if self.diag[j] == NONE {
                        let (_twins, twin1, twin2) = self.count_twins(j);
                        if twin1 != NONE && twin2 != NONE {
                            self.swap_cols_preorder(twin1, twin2);
                            swapped = true;
                        }
                    }
                }
            }
            if !another_pass {
                break;
            }
        }
    }

    pub(crate) fn element_mag(&self, idx: u32) -> f64 {
        let e = &self.elements[idx as usize];
        e.real.abs() + e.imag.abs()
    }

    pub(crate) fn link_rows(&mut self) {
        for row in 1..=self.size {
            self.first_in_row[row] = NONE;
        }
        for col in (1..=self.size).rev() {
            let mut idx = self.first_in_col[col];
            while idx != NONE {
                self.elements[idx as usize].col = col as i32;
                let row = self.elements[idx as usize].row as usize;
                self.elements[idx as usize].next_in_row = self.first_in_row[row];
                self.first_in_row[row] = idx;
                idx = self.elements[idx as usize].next_in_col;
            }
        }
        self.rows_linked = true;
    }

    pub(crate) fn ensure_internal_vectors(&mut self) {
        let n = self.allocated_size + 1;
        if self.markowitz_row.len() < n {
            self.markowitz_row.resize(n, 0);
            self.markowitz_col.resize(n, 0);
        }
        if self.markowitz_prod.len() < n + 2 {
            self.markowitz_prod.resize(n + 2, 0);
        }
        let need = 2 * (self.allocated_size + 1);
        if self.intermediate.len() < need {
            self.intermediate.resize(need, 0.0);
        }
    }

    pub(crate) fn find_or_create_in_col(
        &mut self,
        row: i32,
        col: i32,
        create: bool,
        fillin: bool,
    ) -> u32 {
        let mut prev = NONE;
        let mut idx = self.first_in_col[col as usize];
        while idx != NONE {
            let erow = self.elements[idx as usize].row;
            if erow < row {
                prev = idx;
                idx = self.elements[idx as usize].next_in_col;
            } else if erow == row {
                return idx;
            } else {
                break;
            }
        }
        if create {
            self.create_element(row, col, prev, fillin)
        } else {
            NONE
        }
    }

    pub(crate) fn create_element(&mut self, row: i32, col: i32, prev_in_col: u32, fillin: bool) -> u32 {
        self.plan = None;
        let idx = self.elements.len() as u32;
        self.elements.push(Element {
            real: 0.0,
            imag: 0.0,
            row,
            col,
            next_in_row: NONE,
            next_in_col: NONE,
        });
        if fillin {
            self.fillins += 1;
        } else {
            self.originals += 1;
            if self.rows_linked {
                self.needs_ordering = true;
            }
        }
        if row == col {
            self.diag[row as usize] = idx;
        }
        if prev_in_col == NONE {
            self.elements[idx as usize].next_in_col = self.first_in_col[col as usize];
            self.first_in_col[col as usize] = idx;
        } else {
            self.elements[idx as usize].next_in_col = self.elements[prev_in_col as usize].next_in_col;
            self.elements[prev_in_col as usize].next_in_col = idx;
        }
        if self.rows_linked {
            let mut prev_row = NONE;
            let mut p = self.first_in_row[row as usize];
            while p != NONE && self.elements[p as usize].col < col {
                prev_row = p;
                p = self.elements[p as usize].next_in_row;
            }
            if prev_row == NONE {
                self.elements[idx as usize].next_in_row = self.first_in_row[row as usize];
                self.first_in_row[row as usize] = idx;
            } else {
                self.elements[idx as usize].next_in_row =
                    self.elements[prev_row as usize].next_in_row;
                self.elements[prev_row as usize].next_in_row = idx;
            }
        }
        idx
    }

    fn enlarge(&mut self, new_size: usize) {
        self.size = new_size;
        if new_size <= self.allocated_size {
            return;
        }
        let allocated = ((self.allocated_size as f64) * 1.5) as usize;
        let allocated = allocated.max(new_size);
        let n = allocated + 1;
        self.first_in_row.resize(n, NONE);
        self.first_in_col.resize(n, NONE);
        self.diag.resize(n, NONE);
        self.markowitz_row.resize(n, 0);
        self.markowitz_col.resize(n, 0);
        self.markowitz_prod.resize(n + 2, 0);
        self.int_to_ext_row.resize(n, 0);
        self.int_to_ext_col.resize(n, 0);
        self.ext_to_int_row.resize(n, 0);
        self.ext_to_int_col.resize(n, 0);
        for i in (self.allocated_size + 1)..=allocated {
            self.int_to_ext_row[i] = i;
            self.int_to_ext_col[i] = i;
            self.ext_to_int_row[i] = i;
            self.ext_to_int_col[i] = i;
        }
        self.intermediate.resize(2 * n, 0.0);
        self.allocated_size = allocated;
    }

    fn count_twins(&mut self, col: usize) -> (i32, u32, u32) {
        let mut twins = 0;
        let mut found1 = NONE;
        let mut found2 = NONE;
        let mut twin1 = self.first_in_col[col];
        while twin1 != NONE {
            if self.elements[twin1 as usize].real.abs() == 1.0 {
                let row = self.elements[twin1 as usize].row as usize;
                let mut twin2 = self.first_in_col[row];
                while twin2 != NONE && self.elements[twin2 as usize].row != col as i32 {
                    twin2 = self.elements[twin2 as usize].next_in_col;
                }
                if twin2 != NONE && self.elements[twin2 as usize].real.abs() == 1.0 {
                    twins += 1;
                    if twins >= 2 {
                        return (twins, found1, found2);
                    }
                    self.elements[twin1 as usize].col = col as i32;
                    self.elements[twin2 as usize].col = row as i32;
                    found1 = twin1;
                    found2 = twin2;
                }
            }
            twin1 = self.elements[twin1 as usize].next_in_col;
        }
        (twins, found1, found2)
    }

    fn swap_cols_preorder(&mut self, twin1: u32, twin2: u32) {
        let col1 = self.elements[twin1 as usize].col as usize;
        let col2 = self.elements[twin2 as usize].col as usize;
        self.first_in_col.swap(col1, col2);
        self.int_to_ext_col.swap(col1, col2);
        let ext1 = self.int_to_ext_col[col1];
        let ext2 = self.int_to_ext_col[col2];
        if ext1 < self.ext_to_int_col.len() {
            self.ext_to_int_col[ext1] = col1;
        }
        if ext2 < self.ext_to_int_col.len() {
            self.ext_to_int_col[ext2] = col2;
        }
        self.diag[col1] = twin2;
        self.diag[col2] = twin1;
        self.number_of_interchanges_is_odd = !self.number_of_interchanges_is_odd;
    }
}
