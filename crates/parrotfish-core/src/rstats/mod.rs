//! R's statistics that the ported methods call: `lm()` for a straight line, with `summary()`
//! of it ([`lm_line`]), Student's t distribution ([`pt`], [`qt`]) and the incomplete beta ratio
//! it rests on ([`pbeta`]).
//!
//! `catchCurve` fits its regression lines with `lm()` and takes their confidence intervals from
//! `qt()`. Both follow R's arithmetic step by step (LINPACK's QR decomposition, the reference
//! BLAS, LAPACK's `dpotri`; TOMS 708's `bratio` for `pt()`, which `qt()` and `summary.lm()`'s
//! p-values call), so they give R's numbers to the last bit where the maths library rounds as
//! glibc's does.

mod blas;
pub(crate) mod fft;
pub(crate) mod gamma;
pub mod lm;
pub(crate) mod normal;
pub(crate) mod quantile;
pub mod t_dist;
mod toms708;

pub use lm::{LineFit, lm_line};
pub use t_dist::{pt, qt};
pub use toms708::pbeta;
