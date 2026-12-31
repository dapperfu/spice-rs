//! Fill-reducing column ordering for a KLU BTF block.
//! Approximates SuiteSparse AMD by minimum-degree elimination on the graph of A+A'.

/// Return a permutation `P` of `0..n` for a CSC block.
///
/// Purpose: Reduce LU fill-in inside each KLU diagonal block.
/// Rationale: KLU defaults to AMD on C+C' for blocks larger than 3.
/// Assumptions: CSC indices are in range for an `n`-by-`n` block.
/// Constraints: Ties break toward the smaller column index.
/// Reference: plans/20261231_173059_readme-parity-restore.md
pub fn order(n: usize, col_ptr: &[usize], row_idx: &[usize]) -> Vec<usize> {
    if n <= 3 {
        return (0..n).collect();
    }
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for col in 0..n {
        for p in col_ptr[col]..col_ptr[col + 1] {
            let row = row_idx[p];
            if row != col {
                adj[col].push(row);
                adj[row].push(col);
            }
        }
    }
    for list in &mut adj {
        list.sort_unstable();
        list.dedup();
    }

    let mut alive = vec![true; n];
    let mut degree: Vec<usize> = adj.iter().map(|a| a.len()).collect();
    let mut perm = Vec::with_capacity(n);

    for _ in 0..n {
        let mut best = None;
        let mut best_deg = usize::MAX;
        for i in 0..n {
            if alive[i] && degree[i] < best_deg {
                best_deg = degree[i];
                best = Some(i);
            }
        }
        let v = best.expect("alive vertex");
        perm.push(v);
        alive[v] = false;

        // Neighbors of v that are still alive form a clique.
        let nbrs: Vec<usize> = adj[v].iter().copied().filter(|&u| alive[u]).collect();
        for i in 0..nbrs.len() {
            for j in i + 1..nbrs.len() {
                let a = nbrs[i];
                let b = nbrs[j];
                if !adj[a].contains(&b) {
                    adj[a].push(b);
                    adj[b].push(a);
                }
            }
        }
        for i in 0..n {
            if alive[i] {
                degree[i] = adj[i].iter().filter(|&&u| alive[u]).count();
            }
        }
    }
    perm
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tiny_blocks_use_natural_order() {
        let col_ptr = [0, 1, 2, 3];
        let row_idx = [0, 1, 2];
        assert_eq!(order(3, &col_ptr, &row_idx), vec![0, 1, 2]);
    }
}
