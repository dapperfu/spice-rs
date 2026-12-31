//! Sparse matrix solver crate for spice-rs.
//!
//! The Markowitz backend is a port of Sparse 1.3 (Kundert) as embedded in
//! ngspice 45.2 `src/maths/sparse/`.
//!
//! The KLU backend is a port of SuiteSparse KLU as embedded in ngspice 45.2
//! `src/maths/KLU/`. Markowitz remains the engine default.

pub mod csc;
pub mod klu;
pub mod markowitz;

pub use csc::CscMatrix;
