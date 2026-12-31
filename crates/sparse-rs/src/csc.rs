//! Compressed-sparse-column matrix used as the KLU interchange format.

/// Square CSC matrix. Duplicate `(row, col)` entries are summed on assembly.
#[derive(Clone, Debug, PartialEq)]
pub struct CscMatrix {
    pub n: usize,
    pub col_ptr: Vec<usize>,
    pub row_idx: Vec<usize>,
    pub values: Vec<f64>,
}

impl CscMatrix {
    /// Build from coordinate triplets. Duplicate entries at the same
    /// `(row, col)` are summed, matching circuit-matrix assembly.
    ///
    /// Purpose: Assemble sparse matrices the way KLU and sparse-eval expect.
    /// Rationale: Circuit stamps produce duplicate coordinates that must combine.
    /// Assumptions: `rows`, `cols`, and `values` have equal length.
    /// Constraints: Indices must be in `0..n`.
    /// Reference: plans/20261231_173059_readme-parity-restore.md
    pub fn from_triplets(n: usize, rows: &[usize], cols: &[usize], values: &[f64]) -> Self {
        assert_eq!(rows.len(), cols.len());
        assert_eq!(rows.len(), values.len());
        let mut buckets: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
        for ((&r, &c), &v) in rows.iter().zip(cols.iter()).zip(values.iter()) {
            assert!(r < n && c < n, "triplet index out of range");
            buckets[c].push((r, v));
        }
        let mut col_ptr = Vec::with_capacity(n + 1);
        let mut row_idx = Vec::new();
        let mut vals = Vec::new();
        col_ptr.push(0);
        for col in buckets {
            let mut col = col;
            col.sort_by_key(|(r, _)| *r);
            let mut i = 0;
            while i < col.len() {
                let row = col[i].0;
                let mut sum = col[i].1;
                i += 1;
                while i < col.len() && col[i].0 == row {
                    sum += col[i].1;
                    i += 1;
                }
                if sum != 0.0 {
                    row_idx.push(row);
                    vals.push(sum);
                }
            }
            col_ptr.push(row_idx.len());
        }
        Self {
            n,
            col_ptr,
            row_idx,
            values: vals,
        }
    }

    /// Number of stored nonzeros.
    pub fn nnz(&self) -> usize {
        self.row_idx.len()
    }

    /// Dense row-major copy, used by tests and residual checks.
    pub fn to_dense(&self) -> Vec<f64> {
        let n = self.n;
        let mut a = vec![0.0; n * n];
        for col in 0..n {
            for p in self.col_ptr[col]..self.col_ptr[col + 1] {
                a[self.row_idx[p] * n + col] += self.values[p];
            }
        }
        a
    }

    /// Multiply `A * x`.
    pub fn mul_vec(&self, x: &[f64]) -> Vec<f64> {
        let mut y = vec![0.0; self.n];
        for col in 0..self.n {
            let xc = x[col];
            for p in self.col_ptr[col]..self.col_ptr[col + 1] {
                y[self.row_idx[p]] += self.values[p] * xc;
            }
        }
        y
    }
}
