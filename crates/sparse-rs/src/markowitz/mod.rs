//! Markowitz LU factorization port of Sparse 1.3.

pub mod factor;
pub mod matrix;
pub mod pivot;
mod plan;
pub mod solve;

pub use factor::{
    factor_complex_in_place, order_and_factor_complex_in_place, order_and_factor_in_place,
    refactor_in_place,
};
pub use matrix::MarkowitzMatrix;
pub use solve::{
    add_col, determinant_complex, solve_complex_with_matrix, solve_with_matrix, zero_col,
};

/// Error returned when a matrix cannot be factored or solved.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FactorError {
    Singular,
    ZeroDiagonal,
}
