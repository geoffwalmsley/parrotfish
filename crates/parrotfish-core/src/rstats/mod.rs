//! R's statistics that the ported methods call: `lm()` for a straight line, with `summary()`
//! of it ([`lm_line`]), Student's t distribution ([`pt`], [`qt`]), the incomplete beta ratio
//! it rests on ([`pbeta`]), and the cubic smoothing spline `smooth.spline()` with `predict()`
//! of it ([`smooth_spline()`]).
//!
//! `catchCurve` fits its regression lines with `lm()` and takes their confidence intervals from
//! `qt()`. Both follow R's arithmetic step by step (LINPACK's QR decomposition, the reference
//! BLAS, LAPACK's `dpotri`; TOMS 708's `bratio` for `pt()`, which `qt()` and `summary.lm()`'s
//! p-values call), so they give R's numbers to the last bit where the maths library rounds as
//! glibc's does.
//!
//! `predict_mod`'s Thompson and Bell model finds its reference points on `smooth.spline()`s of
//! the yield, the biomass and the spawning potential ratio. [`smooth_spline()`] follows R's
//! `smspline.R` and its Fortran (`sbart.c`, `sslvrg`, `sgram`, `stxwx`, `sinerp`, `bsplvd`,
//! `bvalue`, LINPACK's `dpbfa` and `dpbsl`) in the same way, for a `spar` that is given.

pub mod approx;
mod blas;
pub(crate) mod fft;
pub(crate) mod gamma;
pub mod lm;
pub(crate) mod normal;
pub(crate) mod quantile;
mod sbart;
pub mod smooth_spline;
pub mod t_dist;
mod toms708;

pub use approx::approx;
pub use lm::{LineFit, lm_line};
pub use smooth_spline::{SmoothSpline, SmoothSplineFit, nknots_smspl, smooth_spline};
pub use t_dist::{pt, qt};
pub use toms708::pbeta;
