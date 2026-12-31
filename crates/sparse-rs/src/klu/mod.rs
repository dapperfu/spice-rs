//! KLU sparse solver: BTF, fill-reducing ordering, and Gilbert-Peierls LU.

pub mod amd;
pub mod btf;
pub mod lu;

use crate::csc::CscMatrix;
pub use lu::KluError;

/// Symbolic analysis: permutations and block ranges for a sparsity pattern.
#[derive(Clone, Debug)]
pub struct SymbolicLu {
    pub n: usize,
    /// Row permutation after BTF and per-block ordering. Numeric pivoting may replace it.
    pub p: Vec<usize>,
    /// Column permutation `Q`.
    pub q: Vec<usize>,
    pub r: Vec<usize>,
    pub nblocks: usize,
    pub structural_rank: usize,
}

/// Numeric factors plus the column permutation they were built with.
#[derive(Clone, Debug)]
pub struct Numeric {
    pub lu: lu::NumericLu,
    pub q: Vec<usize>,
}

/// Analyze the sparsity pattern: BTF, then minimum-degree ordering per block.
///
/// Purpose: Produce the KLU column ordering used by later numeric factorization.
/// Rationale: Symbolic work depends only on the pattern and is reused across NR iterations.
/// Assumptions: `mat` is square CSC with valid indices.
/// Constraints: Default path uses BTF; blocks of size <= 3 keep natural order.
/// Reference: plans/20261231_173059_readme-parity-restore.md
pub fn symbolic(mat: &CscMatrix) -> SymbolicLu {
    let n = mat.n;
    if n == 0 {
        return SymbolicLu {
            n: 0,
            p: Vec::new(),
            q: Vec::new(),
            r: vec![0],
            nblocks: 0,
            structural_rank: 0,
        };
    }
    let (nblocks, p_btf, q_btf, r, structural_rank) = btf::order(n, &mat.col_ptr, &mat.row_idx);

    // Inverse of BTF row permutation.
    let mut pinv = vec![0; n];
    for k in 0..n {
        pinv[p_btf[k]] = k;
    }

    let mut p = vec![0; n];
    let mut q = vec![0; n];

    for block in 0..nblocks {
        let k1 = r[block];
        let k2 = r[block + 1];
        let nk = k2 - k1;

        // Extract the diagonal block C of A(Pbtf, Qbtf).
        let mut trips_r = Vec::new();
        let mut trips_c = Vec::new();
        let mut trips_v = Vec::new();
        for newcol in 0..nk {
            let oldcol = q_btf[k1 + newcol];
            for idx in mat.col_ptr[oldcol]..mat.col_ptr[oldcol + 1] {
                let newrow = pinv[mat.row_idx[idx]];
                if newrow >= k1 && newrow < k2 {
                    trips_r.push(newrow - k1);
                    trips_c.push(newcol);
                    trips_v.push(1.0);
                }
            }
        }
        let block_csc = CscMatrix::from_triplets(nk, &trips_r, &trips_c, &trips_v);
        let pblk = amd::order(nk, &block_csc.col_ptr, &block_csc.row_idx);
        for k in 0..nk {
            q[k1 + k] = q_btf[k1 + pblk[k]];
            p[k1 + k] = p_btf[k1 + pblk[k]];
        }
    }

    SymbolicLu {
        n,
        p,
        q,
        r,
        nblocks,
        structural_rank,
    }
}

/// Numeric factorization using the symbolic column permutation.
pub fn numeric(mat: &CscMatrix, sym: &SymbolicLu) -> Result<Numeric, KluError> {
    if mat.n != sym.n {
        return Err(KluError::PatternChanged);
    }
    let lu = lu::factor(mat, &sym.q)?;
    Ok(Numeric {
        lu,
        q: sym.q.clone(),
    })
}

/// Refactor with a previous numeric pivot order.
pub fn refactor(mat: &CscMatrix, sym: &SymbolicLu, prev: &Numeric) -> Result<Numeric, KluError> {
    let lu = lu::refactor(mat, &sym.q, &prev.lu)?;
    Ok(Numeric {
        lu,
        q: sym.q.clone(),
    })
}

/// Solve `A x = b`, overwriting `b` with `x`.
pub fn solve(num: &Numeric, _sym: &SymbolicLu, b: &mut [f64]) -> Result<(), KluError> {
    lu::solve(&num.lu, &num.q, b)
}

/// One-shot solve from triplets.
pub fn solve_from_triplets(
    n: usize,
    rows: &[usize],
    cols: &[usize],
    values: &[f64],
    b: &mut [f64],
) -> Result<(), KluError> {
    let mat = CscMatrix::from_triplets(n, rows, cols, values);
    let sym = symbolic(&mat);
    let num = numeric(&mat, &sym)?;
    solve(&num, &sym, b)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn docs_3x3_example() {
        let rows = vec![0, 1, 0, 1, 2, 1, 2];
        let cols = vec![0, 0, 1, 1, 1, 2, 2];
        let vals = vec![2.0, 1.0, 1.0, 3.0, 2.0, 2.0, 4.0];
        let mut b = vec![5.0, 15.0, 20.0];
        solve_from_triplets(3, &rows, &cols, &vals, &mut b).unwrap();
        // 2x+y=5, x+3y+2z=15, 2y+4z=20 has solution (5/3, 5/3, 25/6).
        assert!((b[0] - 5.0 / 3.0).abs() < 1e-12, "x={}", b[0]);
        assert!((b[1] - 5.0 / 3.0).abs() < 1e-12, "y={}", b[1]);
        assert!((b[2] - 25.0 / 6.0).abs() < 1e-12, "z={}", b[2]);
        let ax0 = 2.0 * b[0] + b[1];
        let ax1 = b[0] + 3.0 * b[1] + 2.0 * b[2];
        let ax2 = 2.0 * b[1] + 4.0 * b[2];
        assert!((ax0 - 5.0).abs() < 1e-12);
        assert!((ax1 - 15.0).abs() < 1e-12);
        assert!((ax2 - 20.0).abs() < 1e-12);
    }

    #[test]
    fn identity_solve() {
        let mat = CscMatrix::from_triplets(3, &[0, 1, 2], &[0, 1, 2], &[1.0, 1.0, 1.0]);
        let sym = symbolic(&mat);
        let num = numeric(&mat, &sym).unwrap();
        let mut b = vec![4.0, 5.0, 6.0];
        solve(&num, &sym, &mut b).unwrap();
        assert_eq!(b, vec![4.0, 5.0, 6.0]);
    }
}
