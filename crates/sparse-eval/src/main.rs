//! Compare KLU and Markowitz solutions on a small matrix suite.

use sparse_rs::klu::{numeric, solve, symbolic};
use sparse_rs::markowitz::{order_and_factor_in_place, solve_with_matrix, MarkowitzMatrix};
use sparse_rs::CscMatrix;

struct Case {
    name: &'static str,
    mat: CscMatrix,
    rhs: Vec<f64>,
}

fn load_markowitz(mat: &CscMatrix) -> MarkowitzMatrix {
    let mut m = MarkowitzMatrix::new(mat.n);
    for col in 0..mat.n {
        for p in mat.col_ptr[col]..mat.col_ptr[col + 1] {
            let idx = m.get_element((mat.row_idx[p] + 1) as u32, (col + 1) as u32);
            m.el_mut(idx).real = mat.values[p];
        }
    }
    m
}

fn max_abs_rel(a: &[f64], b: &[f64]) -> (f64, f64) {
    let mut max_abs: f64 = 0.0;
    let mut max_rel: f64 = 0.0;
    for (x, y) in a.iter().zip(b.iter()) {
        let abs = (x - y).abs();
        if abs > max_abs {
            max_abs = abs;
        }
        let denom = y.abs().max(1e-30);
        let rel = abs / denom;
        if rel > max_rel {
            max_rel = rel;
        }
    }
    (max_abs, max_rel)
}

fn cases() -> Vec<Case> {
    let mut out = Vec::new();

    out.push(Case {
        name: "identity-4",
        mat: CscMatrix::from_triplets(4, &[0, 1, 2, 3], &[0, 1, 2, 3], &[1.0, 1.0, 1.0, 1.0]),
        rhs: vec![1.0, 2.0, 3.0, 4.0],
    });

    out.push(Case {
        name: "dense-3",
        mat: CscMatrix::from_triplets(
            3,
            &[0, 1, 0, 1, 2, 1, 2],
            &[0, 0, 1, 1, 1, 2, 2],
            &[2.0, 1.0, 1.0, 3.0, 2.0, 2.0, 4.0],
        ),
        rhs: vec![5.0, 15.0, 20.0],
    });

    // Diagonally dominant sparse matrix.
    let n = 16;
    let mut rows = Vec::new();
    let mut cols = Vec::new();
    let mut vals = Vec::new();
    for i in 0..n {
        rows.push(i);
        cols.push(i);
        vals.push(8.0);
        if i + 1 < n {
            rows.push(i);
            cols.push(i + 1);
            vals.push(-1.0);
            rows.push(i + 1);
            cols.push(i);
            vals.push(-1.5);
        }
        if i + 3 < n {
            rows.push(i);
            cols.push(i + 3);
            vals.push(0.25);
        }
    }
    out.push(Case {
        name: "banded-16",
        mat: CscMatrix::from_triplets(n, &rows, &cols, &vals),
        rhs: (0..n).map(|i| (i as f64) + 1.0).collect(),
    });

    // Block-triangular pattern: two 3x3 blocks with a coupling above the diagonal.
    out.push(Case {
        name: "btf-6",
        mat: CscMatrix::from_triplets(
            6,
            &[0, 1, 2, 0, 1, 2, 3, 4, 5, 3, 4, 5, 0, 1],
            &[0, 0, 0, 1, 1, 2, 3, 3, 3, 4, 4, 5, 3, 4],
            &[4.0, 1.0, 0.5, 1.0, 3.0, 2.0, 5.0, 1.0, 0.2, 1.0, 4.0, 3.0, 0.3, 0.4],
        ),
        rhs: vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
    });

    out
}

/// Purpose: Verify KLU and Markowitz agree on Ax=b for representative matrices.
/// Rationale: The plan requires a small sparse-eval after the KLU port.
/// Assumptions: Both backends solve the same CSC pattern without dropping zeros incorrectly.
/// Constraints: Fail if max abs error exceeds 1e-9.
/// Reference: plans/20261231_173059_readme-parity-restore.md
fn main() {
    let abs_tol = 1e-9;
    let mut failed = 0usize;
    println!(
        "{:<12} {:>12} {:>12} {:>8}",
        "matrix", "max_abs", "max_rel", "status"
    );
    for case in cases() {
        let mut klu_x = case.rhs.clone();
        let sym = symbolic(&case.mat);
        let num = match numeric(&case.mat, &sym) {
            Ok(n) => n,
            Err(e) => {
                println!("{:<12} {:>12} {:>12} {:>8}", case.name, "-", "-", "KLUERR");
                eprintln!("{}: KLU factor {e:?}", case.name);
                failed += 1;
                continue;
            }
        };
        if let Err(e) = solve(&num, &sym, &mut klu_x) {
            println!("{:<12} {:>12} {:>12} {:>8}", case.name, "-", "-", "KLUERR");
            eprintln!("{}: KLU solve {e:?}", case.name);
            failed += 1;
            continue;
        }

        let mut mk = load_markowitz(&case.mat);
        let mut mk_x = case.rhs.clone();
        if order_and_factor_in_place(&mut mk).is_err() || solve_with_matrix(&mk, &mut mk_x).is_err()
        {
            println!("{:<12} {:>12} {:>12} {:>8}", case.name, "-", "-", "MKERR");
            failed += 1;
            continue;
        }

        let (max_abs, max_rel) = max_abs_rel(&klu_x, &mk_x);
        let residual = case.mat.mul_vec(&klu_x);
        let mut res_max: f64 = 0.0;
        for i in 0..case.rhs.len() {
            let d = (residual[i] - case.rhs[i]).abs();
            if d > res_max {
                res_max = d;
            }
        }
        let pass = max_abs <= abs_tol && res_max <= 1e-8;
        if !pass {
            failed += 1;
        }
        println!(
            "{:<12} {:>12.3e} {:>12.3e} {:>8}",
            case.name,
            max_abs,
            max_rel,
            if pass { "PASS" } else { "FAIL" }
        );
        if !pass {
            eprintln!(
                "{}: klu={:?} markowitz={:?} residual_max={:.3e}",
                case.name, klu_x, mk_x, res_max
            );
        }
    }
    if failed > 0 {
        eprintln!("{failed} sparse-eval cases failed");
        std::process::exit(1);
    }
}
