//! Left-looking Gilbert-Peierls LU with partial pivoting and row max scaling.
//! Port of the numeric kernel in ngspice 45.2 `src/maths/KLU/klu.c` and `klu_kernel.c`.

use crate::csc::CscMatrix;

const PIVOT_TOL: f64 = 0.001;

/// Numeric LU factors for one sparse matrix.
#[derive(Clone, Debug)]
pub struct NumericLu {
    pub n: usize,
    /// Combined row permutation: `pnum[k]` is the original row used as pivot k.
    pub pnum: Vec<usize>,
    pub pinv: Vec<usize>,
    /// Column k of L: original row indices below the pivot, unit diagonal omitted.
    pub l_rows: Vec<Vec<usize>>,
    pub l_vals: Vec<Vec<f64>>,
    /// Column k of U: earlier pivot indices.
    pub u_rows: Vec<Vec<usize>>,
    pub u_vals: Vec<Vec<f64>>,
    pub u_diag: Vec<f64>,
    /// Row scale factors; `rs[i]` is max abs value in original row i.
    pub rs: Vec<f64>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KluError {
    Singular,
    PatternChanged,
}

/// Row-max scale factors matching KLU `scale = 2`.
pub fn row_max_scale(mat: &CscMatrix) -> Vec<f64> {
    let mut rs = vec![0.0; mat.n];
    for col in 0..mat.n {
        for p in mat.col_ptr[col]..mat.col_ptr[col + 1] {
            let row = mat.row_idx[p];
            let a = mat.values[p].abs();
            if a > rs[row] {
                rs[row] = a;
            }
        }
    }
    for v in &mut rs {
        if *v == 0.0 {
            *v = 1.0;
        }
    }
    rs
}

/// Factor `A` with column ordering `q`. Partial pivoting produces `pnum`.
///
/// Purpose: Compute sparse L and U so KLU can solve Ax=b.
/// Rationale: Gilbert-Peierls left-looking LU is the KLU numeric kernel.
/// Assumptions: `q` is a permutation of `0..n`. Duplicate CSC entries already summed.
/// Constraints: Zero pivot after scaling and pivoting is reported as singular.
/// Reference: plans/20261231_173059_readme-parity-restore.md
pub fn factor(mat: &CscMatrix, q: &[usize]) -> Result<NumericLu, KluError> {
    let n = mat.n;
    let rs = row_max_scale(mat);
    let mut pnum = vec![0; n];
    let mut pinv = vec![usize::MAX; n];
    let mut l_rows = vec![Vec::new(); n];
    let mut l_vals = vec![Vec::new(); n];
    let mut u_rows = vec![Vec::new(); n];
    let mut u_vals = vec![Vec::new(); n];
    let mut u_diag = vec![0.0; n];
    let mut x = vec![0.0; n];
    let mut marked = vec![false; n];

    for k in 0..n {
        x.fill(0.0);
        marked.fill(false);
        let col = q[k];
        for p in mat.col_ptr[col]..mat.col_ptr[col + 1] {
            let row = mat.row_idx[p];
            x[row] = mat.values[p] / rs[row];
            marked[row] = true;
        }

        // Left-looking update: for each previous pivot j with U(j,k) candidate.
        // Reachable previous columns are those whose pivot row is nonzero in x
        // after scattering, then closed under L.
        let mut stack: Vec<usize> = Vec::new();
        for i in 0..n {
            if marked[i] && pinv[i] != usize::MAX && pinv[i] < k {
                stack.push(pinv[i]);
            }
        }
        stack.sort_unstable();
        stack.dedup();
        let mut seen_j = vec![false; k];
        for &j0 in &stack {
            seen_j[j0] = true;
        }
        let mut work_j = stack;
        let mut head = 0;
        while head < work_j.len() {
            let j = work_j[head];
            head += 1;
            for &row in &l_rows[j] {
                let pj: usize = pinv[row];
                if pj != usize::MAX && pj < k && !seen_j[pj] {
                    seen_j[pj] = true;
                    work_j.push(pj);
                }
            }
        }
        work_j.sort_unstable();

        for &j in &work_j {
            let uj = x[pnum[j]];
            if uj == 0.0 {
                continue;
            }
            u_rows[k].push(j);
            u_vals[k].push(uj);
            x[pnum[j]] = 0.0;
            for t in 0..l_rows[j].len() {
                let row = l_rows[j][t];
                x[row] -= l_vals[j][t] * uj;
            }
        }

        // Partial pivoting among rows not yet pivotal.
        let mut imax = None;
        let mut amax = 0.0;
        for i in 0..n {
            if pinv[i] != usize::MAX {
                continue;
            }
            let a = x[i].abs();
            if a > amax {
                amax = a;
                imax = Some(i);
            }
        }
        let Some(mut pivot_row) = imax else {
            return Err(KluError::Singular);
        };
        if amax == 0.0 {
            return Err(KluError::Singular);
        }
        // Prefer the KLU diagonal A(Q[k], Q[k]) when it is large enough.
        let diag_row = q[k];
        if pinv[diag_row] == usize::MAX && x[diag_row].abs() >= PIVOT_TOL * amax {
            pivot_row = diag_row;
        }

        let pivot = x[pivot_row];
        pnum[k] = pivot_row;
        pinv[pivot_row] = k;
        u_diag[k] = pivot;
        x[pivot_row] = 0.0;

        for i in 0..n {
            if pinv[i] == usize::MAX && x[i] != 0.0 {
                l_rows[k].push(i);
                l_vals[k].push(x[i] / pivot);
            }
        }
    }

    Ok(NumericLu {
        n,
        pnum,
        pinv,
        l_rows,
        l_vals,
        u_rows,
        u_vals,
        u_diag,
        rs,
    })
}

/// Refactor with the previous pivot order. Fails if a stored pivot is zero.
pub fn refactor(mat: &CscMatrix, q: &[usize], prev: &NumericLu) -> Result<NumericLu, KluError> {
    let n = mat.n;
    if prev.n != n {
        return Err(KluError::PatternChanged);
    }
    let rs = row_max_scale(mat);
    let l_rows = prev.l_rows.clone();
    let mut l_vals = vec![Vec::new(); n];
    let u_rows = prev.u_rows.clone();
    let mut u_vals = vec![Vec::new(); n];
    let mut u_diag = vec![0.0; n];
    let mut x = vec![0.0; n];

    for k in 0..n {
        x.fill(0.0);
        let col = q[k];
        for p in mat.col_ptr[col]..mat.col_ptr[col + 1] {
            let row = mat.row_idx[p];
            x[row] = mat.values[p] / rs[row];
        }
        for t in 0..u_rows[k].len() {
            let j = u_rows[k][t];
            let uj = x[prev.pnum[j]];
            u_vals[k].push(uj);
            x[prev.pnum[j]] = 0.0;
            for s in 0..l_rows[j].len() {
                x[l_rows[j][s]] -= prev.l_vals[j][s] * uj;
            }
        }
        let pivot_row = prev.pnum[k];
        let pivot = x[pivot_row];
        if pivot == 0.0 {
            return Err(KluError::Singular);
        }
        u_diag[k] = pivot;
        x[pivot_row] = 0.0;
        l_vals[k] = l_rows[k].iter().map(|&row| x[row] / pivot).collect();
        // Keep the previous L pattern; extra fill means the pattern changed.
        for i in 0..n {
            if prev.pinv[i] == usize::MAX && x[i] != 0.0 && !l_rows[k].contains(&i) {
                return Err(KluError::PatternChanged);
            }
        }
    }

    Ok(NumericLu {
        n,
        pnum: prev.pnum.clone(),
        pinv: prev.pinv.clone(),
        l_rows,
        l_vals,
        u_rows,
        u_vals,
        u_diag,
        rs,
    })
}

/// Solve `A x = b` in place. `b` is overwritten with `x`.
pub fn solve(num: &NumericLu, q: &[usize], b: &mut [f64]) -> Result<(), KluError> {
    let n = num.n;
    if b.len() != n {
        return Err(KluError::PatternChanged);
    }
    let mut x = vec![0.0; n];
    for k in 0..n {
        let row = num.pnum[k];
        x[k] = b[row] / num.rs[row];
    }
    // Forward substitution with unit L. L entries use original rows.
    for k in 0..n {
        let xk = x[k];
        for t in 0..num.l_rows[k].len() {
            let row = num.l_rows[k][t];
            let pk = num.pinv[row];
            x[pk] -= num.l_vals[k][t] * xk;
        }
    }
    // Back substitution with U.
    for k in (0..n).rev() {
        if num.u_diag[k] == 0.0 {
            return Err(KluError::Singular);
        }
        x[k] /= num.u_diag[k];
        let xk = x[k];
        for t in 0..num.u_rows[k].len() {
            let j = num.u_rows[k][t];
            x[j] -= num.u_vals[k][t] * xk;
        }
    }
    for k in 0..n {
        b[q[k]] = x[k];
    }
    Ok(())
}
