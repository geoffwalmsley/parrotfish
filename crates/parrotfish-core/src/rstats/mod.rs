//! R's statistics that the ported methods call: `lm()` for a straight line, with `summary()`
//! of it ([`lm_line`]), and Student's t distribution ([`qt`], [`pt`]).
//!
//! `catchCurve` fits its regression lines with `lm()` and takes their confidence intervals from
//! `qt()`. The fit follows R's arithmetic step by step (LINPACK's QR decomposition, the
//! reference BLAS, LAPACK's `dpotri`), so it gives R's numbers to the last bit; `qt()` follows
//! R's algorithm but not R's `pbeta`, so it can differ from R in the last bits.

mod blas;
pub mod lm;
pub mod t_dist;

pub use lm::{LineFit, lm_line};
pub use t_dist::{pt, qt};
