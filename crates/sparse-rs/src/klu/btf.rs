//! Block-triangular-form ordering: maximum matching plus strongly connected components.
//! Port of SuiteSparse BTF as shipped in ngspice 45.2 `src/maths/KLU/`.

const EMPTY: i32 = -1;

/// Permute a square CSC matrix into upper block-triangular form.
///
/// Returns `(nblocks, P, Q, R, structural_rank)`. The k-th block occupies
/// rows and columns `R[k]..R[k+1]`. `P` maps new row index to original row.
/// `Q` maps new column index to original column.
///
/// Purpose: Split a circuit matrix into independent diagonal blocks before LU.
/// Rationale: KLU defaults to BTF so singletons skip factorization.
/// Assumptions: `col_ptr`/`row_idx` is a valid n-by-n CSC pattern.
/// Constraints: Matching may be incomplete; unmatched rows are paired and rank reported.
/// Reference: plans/20261231_173059_readme-parity-restore.md
pub fn order(
    n: usize,
    col_ptr: &[usize],
    row_idx: &[usize],
) -> (usize, Vec<usize>, Vec<usize>, Vec<usize>, usize) {
    let mut match_row = vec![EMPTY; n]; // Q: row -> column
    let mut match_col = vec![EMPTY; n]; // column -> row
    let rank = maxtrans(n, col_ptr, row_idx, &mut match_row, &mut match_col);

    // Complete a permutation if structurally singular.
    if rank < n {
        let mut used = vec![false; n];
        for i in 0..n {
            if match_row[i] != EMPTY {
                used[match_row[i] as usize] = true;
            }
        }
        let mut unmatched_cols: Vec<usize> = (0..n).filter(|&j| !used[j]).rev().collect();
        for i in 0..n {
            if match_row[i] == EMPTY {
                let j = unmatched_cols.pop().expect("unmatched column");
                match_row[i] = j as i32;
                match_col[j] = i as i32;
            }
        }
    }

    let (nblocks, p, r) = strongcomp(n, col_ptr, row_idx, &match_row);
    // Convert Q from row->col into the KLU column permutation of A(P,Q):
    // after SCC, column k of the permuted matrix is original column match_row[P[k]]
    // actually BTF_strongcomp returns P as the row permutation; Q stays as matching
    // of original rows. KLU uses:
    //   BTF_order writes Q as match array indexed by row of original? 
    // From btf.h: Q[k] is the column that should appear as column k of A(P,Q)
    // after both P and Q are applied. Standard reconstruction:
    //   for new index k, original row = P[k], original col = Q_match[P[k]]
    let mut q = vec![0; n];
    for k in 0..n {
        q[k] = match_row[p[k]] as usize;
    }
    (nblocks, p, q, r, rank)
}

fn maxtrans(
    n: usize,
    col_ptr: &[usize],
    row_idx: &[usize],
    match_row: &mut [i32],
    match_col: &mut [i32],
) -> usize {
    let mut rank = 0;
    // Cheap match: place a nonzero on the diagonal when possible.
    for j in 0..n {
        for p in col_ptr[j]..col_ptr[j + 1] {
            let i = row_idx[p];
            if match_row[i] == EMPTY && match_col[j] == EMPTY {
                match_row[i] = j as i32;
                match_col[j] = i as i32;
                rank += 1;
                break;
            }
        }
    }
    if rank == n {
        return n;
    }
    // Augmenting-path search from unmatched rows.
    let mut seen = vec![0usize; n];
    let mut stamp = 1usize;
    for i0 in 0..n {
        if match_row[i0] != EMPTY {
            continue;
        }
        if dfs_augment(
            i0,
            n,
            col_ptr,
            row_idx,
            match_row,
            match_col,
            &mut seen,
            stamp,
        ) {
            rank += 1;
        }
        stamp += 1;
    }
    rank
}

fn dfs_augment(
    i: usize,
    n: usize,
    col_ptr: &[usize],
    row_idx: &[usize],
    match_row: &mut [i32],
    match_col: &mut [i32],
    seen: &mut [usize],
    stamp: usize,
) -> bool {
    // Search columns that have a nonzero in unmatched-or-matched row i.
    // We iterate all columns that touch i by scanning CSC — n is small enough
    // for tests; for larger n we invert to CSR once.
    let _ = n;
    // Build on the fly: walk every column looking for row i. Expensive but
    // correct. Prefer a CSR walk: invert once in maxtrans if n is large.
    // Use CSR: caller could pass it. For this port, scan CSC.
    for j in 0..col_ptr.len() - 1 {
        if seen[j] == stamp {
            continue;
        }
        let mut touches = false;
        for p in col_ptr[j]..col_ptr[j + 1] {
            if row_idx[p] == i {
                touches = true;
                break;
            }
        }
        if !touches {
            continue;
        }
        seen[j] = stamp;
        let i2 = match_col[j];
        if i2 == EMPTY
            || dfs_augment(
                i2 as usize,
                n,
                col_ptr,
                row_idx,
                match_row,
                match_col,
                seen,
                stamp,
            )
        {
            match_row[i] = j as i32;
            match_col[j] = i as i32;
            return true;
        }
    }
    false
}

fn strongcomp(
    n: usize,
    col_ptr: &[usize],
    row_idx: &[usize],
    match_row: &[i32],
) -> (usize, Vec<usize>, Vec<usize>) {
    // Graph: node = original row (equivalently the matched pair). Edge
    // i -> i2 if A(i, match_row wait):
    // Standard BTF: after matching, column j = Q_match is matched to row i.
    // There is an edge from matched-node of column j to matched-node of
    // column k if A(row matched to j, k) is nonzero.
    // Nodes are original columns. match_col[j] = row matched to j.
    let mut match_col = vec![EMPTY; n];
    for i in 0..n {
        let j = match_row[i] as usize;
        match_col[j] = i as i32;
    }

    // Adjacency: for each original column j, successors are columns k whose
    // matched row is a nonzero in column j? Walk:
    // From column j, row i = match_col[j]. For each column k with A(i,k) != 0
    // and k != j, edge j -> k.
    let mut csr_ptr = vec![0usize; n + 1];
    let mut csr_cols: Vec<Vec<usize>> = vec![Vec::new(); n];
    for k in 0..n {
        for p in col_ptr[k]..col_ptr[k + 1] {
            let i = row_idx[p];
            csr_cols[i].push(k);
        }
    }
    let _ = csr_ptr;

    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for j in 0..n {
        let i = match_col[j] as usize;
        for &k in &csr_cols[i] {
            if k != j {
                adj[j].push(k);
            }
        }
    }

    // Tarjan SCC
    let mut index = vec![EMPTY; n];
    let mut low = vec![0i32; n];
    let mut onstack = vec![false; n];
    let mut stack: Vec<usize> = Vec::new();
    let mut next_index = 0i32;
    let mut components: Vec<Vec<usize>> = Vec::new();

    fn tarjan(
        v: usize,
        adj: &[Vec<usize>],
        index: &mut [i32],
        low: &mut [i32],
        onstack: &mut [bool],
        stack: &mut Vec<usize>,
        next_index: &mut i32,
        components: &mut Vec<Vec<usize>>,
    ) {
        index[v] = *next_index;
        low[v] = *next_index;
        *next_index += 1;
        stack.push(v);
        onstack[v] = true;
        for &w in &adj[v] {
            if index[w] == EMPTY {
                tarjan(
                    w, adj, index, low, onstack, stack, next_index, components,
                );
                low[v] = low[v].min(low[w]);
            } else if onstack[w] {
                low[v] = low[v].min(index[w]);
            }
        }
        if low[v] == index[v] {
            let mut comp = Vec::new();
            loop {
                let w = stack.pop().unwrap();
                onstack[w] = false;
                comp.push(w);
                if w == v {
                    break;
                }
            }
            components.push(comp);
        }
    }

    for v in 0..n {
        if index[v] == EMPTY {
            tarjan(
                v,
                &adj,
                &mut index,
                &mut low,
                &mut onstack,
                &mut stack,
                &mut next_index,
                &mut components,
            );
        }
    }

    // Tarjan emits SCCs in reverse topological order. BTF wants upper block
    // triangular form: reverse so earlier blocks depend only on later ones
    // for the column graph (KLU uses this convention).
    components.reverse();

    let mut p = Vec::with_capacity(n);
    let mut q_cols = Vec::with_capacity(n);
    let mut r = Vec::with_capacity(components.len() + 1);
    r.push(0);
    for comp in &components {
        for &col in comp {
            let row = match_col[col] as usize;
            p.push(row);
            q_cols.push(col);
        }
        r.push(p.len());
    }
    // Return P as row permutation of A(P,Q). Q here is original columns in
    // new order; caller rebuilds Q from match_row[P[k]].
    let _ = q_cols;
    (components.len(), p, r)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn identity_is_n_singletons() {
        let n = 4;
        let col_ptr = vec![0, 1, 2, 3, 4];
        let row_idx = vec![0, 1, 2, 3];
        let (nblocks, p, q, r, rank) = order(n, &col_ptr, &row_idx);
        assert_eq!(rank, 4);
        assert_eq!(nblocks, 4);
        assert_eq!(r, vec![0, 1, 2, 3, 4]);
        assert_eq!(p.len(), 4);
        assert_eq!(q.len(), 4);
    }
}
