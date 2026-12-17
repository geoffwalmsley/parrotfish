//! R's `smooth.spline(x, y, spar = )` and `predict()` of it (R 4.6.1,
//! `src/library/stats/R/smspline.R`: `.nknots.smspl`, `smooth.spline`, `predict.smooth.spline`
//! and `predict.smooth.spline.fit`; their C and Fortran in `rstats/sbart.rs`).
//!
//! `predict_mod`'s Thompson and Bell model finds its reference points on such splines
//! (`R/predict_mod.R`, lines 758-768): `smooth.spline(x = FM_change, y = ..., spar = 0.4)` of
//! the yield, the biomass and the spawning potential ratio, then `predict(spl, x, deriv = 0)`
//! or `1` at 500 points. This ports what that calls: `spar` given, no weights, R's own choice
//! of knots, and the generalised cross-validation criterion (`cv = FALSE`).

use std::cmp::Ordering;

use super::quantile::quantile7;
use super::sbart::{bvalue, sbart};
use crate::error::{Error, Result};
use crate::rnum::{self, CMath};

/// R's `.nknots.smspl(n)`: the number of inner knots `smooth.spline` takes for `n` unique `x`.
///
/// `n` below 50, then `trunc()` of a count that grows with `log2`: `2^(a1 + (a2 - a1) * (n -
/// 50) / 150)` below 200 (`a1 = log2(50)`, `a2 = log2(100)`), and so on to `200 + (n -
/// 3200)^0.2` from 3200. `2^log2(50)` rounds to just below 50, so 50 unique `x` take 49 knots,
/// the same as 49.
pub fn nknots_smspl(n: usize) -> usize {
    if n < 50 {
        return n;
    }
    let a1 = 50.0.c_log2();
    let a2 = 100.0.c_log2();
    let a3 = 140.0.c_log2();
    let a4 = 200.0.c_log2();
    #[allow(clippy::cast_precision_loss)] // a count of points
    let nf = n as f64;
    let knots = if n < 200 {
        rnum::pow(2.0, a1 + (a2 - a1) * (nf - 50.0) / 150.0)
    } else if n < 800 {
        rnum::pow(2.0, a2 + (a3 - a2) * (nf - 200.0) / 600.0)
    } else if n < 3200 {
        rnum::pow(2.0, a3 + (a4 - a3) * (nf - 800.0) / 2400.0)
    } else {
        200.0 + rnum::pow(nf - 3200.0, 0.2)
    };
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // trunc(), 49 or more
    let knots = knots.trunc() as usize;
    knots
}

/// The spline itself, R's `smooth.spline.fit` (`fit$fit`): the knots and B-spline coefficients
/// on `x` scaled to `[0, 1]`, which [`predict`](Self::predict) evaluates.
#[derive(Debug, Clone, PartialEq)]
pub struct SmoothSplineFit {
    knot: Vec<f64>,
    nk: usize,
    min: f64,
    range: f64,
    coef: Vec<f64>,
}

impl SmoothSplineFit {
    /// `knot`: the knots on the scaled `x`, `nk + 4` of them: 0 three times, the inner knots
    /// from 0 to 1, and 1 three times.
    pub fn knot(&self) -> &[f64] {
        &self.knot
    }

    /// `nk`: the number of B-spline coefficients, the inner knots plus 2.
    pub fn nk(&self) -> usize {
        self.nk
    }

    /// `min`: the smallest `x`.
    pub fn min(&self) -> f64 {
        self.min
    }

    /// `range`: the largest `x` minus the smallest.
    pub fn range(&self) -> f64 {
        self.range
    }

    /// `coef`: the B-spline coefficients.
    pub fn coef(&self) -> &[f64] {
        &self.coef
    }

    /// R's `predict(fit, x, deriv)` (`predict.smooth.spline.fit`): the spline's derivative of
    /// order `deriv` (0 for its value) at each `x`.
    ///
    /// Inside the data the B-splines are evaluated by `bvalue` on `xs = (x - min) / range`, and
    /// a derivative divided by `range^deriv`. Outside, R goes on along a straight line: the
    /// value and slope at the nearer end for `deriv = 0` (`end.object + end.slopes * xs`, so an
    /// infinite `x` gives an infinite value, or NaN where the end slope is 0), the end slope
    /// for `deriv = 1`, and 0 for higher derivatives. `deriv` of 4 or more gives 0 everywhere
    /// (a cubic spline).
    ///
    /// Fails where R stops: for a NaN among `x` ([`Error::SmoothSplinePredictMissing`]).
    pub fn predict(&self, x: &[f64], deriv: usize) -> Result<Vec<f64>> {
        self.predict_recall(x, deriv, false)
    }

    /// [`predict`](Self::predict); `recall` is true in R's `Recall(object, xrange)`, which asks
    /// for the ends of the data.
    fn predict_recall(&self, x: &[f64], deriv: usize, recall: bool) -> Result<Vec<f64>> {
        // xs <- (x - object$min)/object$range # x scaled to [0,1]
        let xs: Vec<f64> = x.iter().map(|&v| (v - self.min) / self.range).collect();
        // extrap.left <- xs < 0; extrap.right <- xs > 1; interp <- !(extrap.left |
        // extrap.right); n <- sum(interp): NA for a NaN, and R stops, in `if(any(interp))`
        // or in .Fortran
        if let Some(index) = xs.iter().position(|v| v.is_nan()) {
            return Err(Error::SmoothSplinePredictMissing { index });
        }
        let extrap_left = |v: f64| v < 0.0;
        let extrap_right = |v: f64| v > 1.0;

        // y <- xs; y[interp] <- .Fortran(C_bvalus, ...)$s
        let mut y = xs.clone();
        let mut i = 1;
        for (y, &v) in y.iter_mut().zip(&xs) {
            if !extrap_left(v) && !extrap_right(v) {
                *y = bvalue(&self.knot, &self.coef, self.nk, 4, v, deriv, &mut i);
            }
        }

        if xs.iter().any(|&v| extrap_left(v) || extrap_right(v)) {
            if recall {
                // R's Recall() would call itself again, without end
                return Err(Error::SmoothSplineEndOutsideRange);
            }
            // xrange <- c(object$min, object$min + object$range)
            let xrange = [self.min, self.min + self.range];
            if deriv == 0 {
                // end.object <- Recall(object, xrange)$y
                // end.slopes <- Recall(object, xrange, 1)$y * object$range
                let end_object = self.predict_recall(&xrange, 0, true)?;
                let end_slopes = self.end_slopes(&xrange)?;
                for (y, &v) in y.iter_mut().zip(&xs) {
                    if extrap_left(v) {
                        *y = end_object[0] + end_slopes[0] * (v - 0.0);
                    } else if extrap_right(v) {
                        *y = end_object[1] + end_slopes[1] * (v - 1.0);
                    }
                }
            } else if deriv == 1 {
                let end_slopes = self.end_slopes(&xrange)?;
                for (y, &v) in y.iter_mut().zip(&xs) {
                    if extrap_left(v) {
                        *y = end_slopes[0];
                    } else if extrap_right(v) {
                        *y = end_slopes[1];
                    }
                }
            } else {
                // y[extrap] <- 0
                for (y, &v) in y.iter_mut().zip(&xs) {
                    if extrap_left(v) || extrap_right(v) {
                        *y = 0.0;
                    }
                }
            }
        }
        if deriv > 0 {
            // y <- y/(object$range^deriv)
            #[allow(clippy::cast_precision_loss)] // the order of a derivative
            let scale = rnum::pow(self.range, deriv as f64);
            for y in &mut y {
                *y /= scale;
            }
        }
        Ok(y)
    }

    /// `Recall(object, xrange, 1)$y * object$range`: the slopes at the two ends of the data,
    /// on the scaled `x` (divided by `range` in the call, and multiplied again here, as in R).
    fn end_slopes(&self, xrange: &[f64; 2]) -> Result<[f64; 2]> {
        let slopes = self.predict_recall(xrange, 1, true)?;
        Ok([slopes[0] * self.range, slopes[1] * self.range])
    }
}

/// R's `smooth.spline` object, for a fit with `spar` given: what [`smooth_spline`] returns.
/// The fields have R's names.
#[derive(Debug, Clone, PartialEq)]
pub struct SmoothSpline {
    /// `x`: the unique `x`, sorted; of `x` within `tol` of one another, the smallest.
    pub x: Vec<f64>,
    /// `y`: the fitted values at `x`. `mean(y)` throughout where [`ier`](Self::ier) is set.
    pub y: Vec<f64>,
    /// `w`: the weights of the unique `x`, the number of observations at each.
    pub w: Vec<f64>,
    /// `yin`: the `y` fitted, the mean of the observations at each unique `x`.
    pub yin: Vec<f64>,
    /// `tol`: `1e-6 * IQR(x)`; `x` closer than this are one point.
    pub tol: f64,
    /// `n`: the number of observations.
    pub n: usize,
    /// `lev`: the leverages, the diagonal of the smoother matrix. Zeros where
    /// [`ier`](Self::ier) is set.
    pub lev: Vec<f64>,
    /// `cv.crit`: the generalised cross-validation score from the observations' own residuals,
    /// `mean((y - fitted)^2) / (1 - df / n)^2`.
    pub cv_crit: f64,
    /// `pen.crit`: the weighted residual sum of squares, `sum(w * (yin - y)^2)`.
    pub pen_crit: f64,
    /// `crit`: the criterion the Fortran computes, the generalised cross-validation score of
    /// the unique points. 0 where [`ier`](Self::ier) is set.
    pub crit: f64,
    /// `df`: the equivalent degrees of freedom, `sum(lev)`. 1 where [`ier`](Self::ier) is set.
    pub df: f64,
    /// `spar`: the smoothing parameter given.
    pub spar: f64,
    /// `ratio`: `tr(X'WX) / tr(SIGMA)`, which scales `lambda`.
    pub ratio: f64,
    /// `lambda`: `ratio * 256^(3 * spar - 1)`, the weight of the penalty.
    pub lambda: f64,
    /// `iparms[["errorI"]]`, `None` for R's NA: LINPACK's `info` where the matrix `X'WX +
    /// lambda SIGMA` could not be factorised with a `spar` of 0.5 or more. R then warns
    /// ("smoothing parameter value too large", "setting df = 1  __use with care!__"), sets
    /// the fitted values to `mean(y)` and `df` to 1, and leaves the coefficients unsolved
    /// (`X'Wy`), which [`predict`](Self::predict) then evaluates.
    pub ier: Option<usize>,
    /// `fit`: the spline, for [`predict`](Self::predict).
    pub fit: SmoothSplineFit,
}

impl SmoothSpline {
    /// R's `predict(spl, x, deriv)` (`predict.smooth.spline` with `x` given):
    /// [`SmoothSplineFit::predict`] of [`fit`](Self::fit).
    pub fn predict(&self, x: &[f64], deriv: usize) -> Result<Vec<f64>> {
        self.fit.predict(x, deriv)
    }
}

/// R's `smooth.spline(x, y, spar = spar)`: the cubic smoothing spline of `y` on `x` that
/// minimises the weighted residual sum of squares plus `lambda` times the integral of the
/// squared second derivative, with `lambda = ratio * 256^(3 * spar - 1)`.
///
/// As in R:
///
/// 1. `x` within `tol = 1e-6 * IQR(x)` of one another (`round((x - mean(x)) / tol)` alike) are
///    one point, with the number of observations as its weight and the mean of their `y`.
/// 2. The unique `x` are scaled to `[0, 1]`. Fewer than 50 are all knots; more take
///    [`nknots_smspl`] of them, `x[seq.int(1, nx, length.out = nknots)]` with the indices
///    truncated.
/// 3. `sbart` (`rstats/sbart.rs`) computes `ratio`, `lambda`, the coefficients, the fitted
///    values, the leverages and the criterion.
///
/// For R's `smooth.spline(x, y = NULL)`, which `predict_mod` runs on data without a spawning
/// potential ratio, pass what `xy.coords()` makes of it: the index 1, 2, ... as `x` and the
/// vector as `y`.
///
/// Fails where R stops: `x` and `y` of different lengths
/// ([`Error::SmoothSplineLengthsDiffer`]), a missing or infinite value
/// ([`Error::SmoothSplineNotFinite`]), an interquartile range of `x` of 0
/// ([`Error::SmoothSplineTolNotPositive`]), fewer than four unique `x`
/// ([`Error::SmoothSplineTooFewUniqueX`]), a value that overflows on the way or a `spar` that
/// is not finite ([`Error::SmoothSplineArgumentNotFinite`]), a `spar` so large that the
/// leverages are NaN ([`Error::SmoothSplineLeveragesMissing`]), and a matrix that cannot be
/// factorised with `spar` below 0.5 ([`Error::SmoothSplineSparTooSmall`]).
pub fn smooth_spline(x: &[f64], y: &[f64], spar: f64) -> Result<SmoothSpline> {
    // xy <- xy.coords(x, y, setLab=FALSE): stop("'x' and 'y' lengths differ")
    if x.len() != y.len() {
        return Err(Error::SmoothSplineLengthsDiffer {
            x: x.len(),
            y: y.len(),
        });
    }
    // if(!all(is.finite(c(x, y)))) stop("missing or infinite values in inputs are not allowed")
    if !x.iter().chain(y).all(|v| v.is_finite()) {
        return Err(Error::SmoothSplineNotFinite);
    }
    let n = x.len();
    #[allow(clippy::cast_precision_loss)] // a count of observations
    let nf = n as f64;

    // tol = 1e-6 * IQR(x): diff(quantile(x, c(0.25, 0.75))), NA for no x
    // if(!is.finite(tol) || tol <= 0) stop("'tol' must be strictly positive and finite")
    let quartiles = quantile7(x, &[0.25, 0.75]);
    let tol = 1e-6 * (quartiles[1] - quartiles[0]);
    if !tol.is_finite() || tol <= 0.0 {
        return Err(Error::SmoothSplineTolNotPositive { tol });
    }

    // xx <- round((x - mean(x))/tol)  # de-mean to avoid possible overflow
    let mean_x = rnum::mean(x);
    let xx: Vec<f64> = x
        .iter()
        .map(|&v| ((v - mean_x) / tol).round_ties_even())
        .collect();
    // uns.x <- is.unsorted(x); iOx <- if(uns.x) sort.list(x) else TRUE
    // sort.list() is stable, and -0 and 0 are equal to it
    let mut i_ox: Vec<usize> = (0..n).collect();
    if x.windows(2).any(|pair| pair[0] > pair[1]) {
        i_ox.sort_by(|&a, &b| x[a].partial_cmp(&x[b]).unwrap_or(Ordering::Equal));
    }
    // xxs <- xx[iOx]; nd <- c(TRUE, xxs[-n] < xxs[-1L]) # === !duplicated(xxs)
    // nx <- length(ux <- x[iOx][nd]) # ux := unique & sorted x
    // ox <- match(xx, xxs[nd]): the unique x of each observation (from 0 here)
    let mut ux: Vec<f64> = Vec::new();
    let mut ox = vec![0_usize; n];
    for (k, &i) in i_ox.iter().enumerate() {
        if k == 0 || xx[i_ox[k - 1]] < xx[i] {
            ux.push(x[i]);
        }
        ox[i] = ux.len() - 1;
    }
    let nx = ux.len();
    // if(nx <= 3L) stop("need at least four unique 'x' values")
    if nx <= 3 {
        return Err(Error::SmoothSplineTooFewUniqueX { unique: nx });
    }

    // tmp: per unique x, the weight, sum(w y) and sum(w y^2), with w = 1
    let mut wbar = vec![1.0_f64; nx];
    let mut sum_y = vec![0.0_f64; nx];
    let mut sum_y2 = vec![0.0_f64; nx];
    if nx == n {
        // tmp <- cbind(w, w*y, w*y^2)[iOx,]
        for (k, &i) in i_ox.iter().enumerate() {
            sum_y[k] = y[i];
            sum_y2[k] = y[i] * y[i];
        }
    } else {
        // tapply1(seq_len(n), ox, function(i) c(length(i), sum(y[i]), sum(y[i]^2))): each
        // group's observations in the data's order
        let mut groups: Vec<Vec<f64>> = vec![Vec::new(); nx];
        for (i, &group) in ox.iter().enumerate() {
            groups[group].push(y[i]);
        }
        for (k, group) in groups.iter().enumerate() {
            #[allow(clippy::cast_precision_loss)] // a count of observations
            let count = group.len() as f64;
            wbar[k] = count;
            sum_y[k] = rnum::sum(group.iter().copied());
            sum_y2[k] = rnum::sum(group.iter().map(|&v| v * v));
        }
    }
    // wbar <- tmp[, 1L]; ybar <- tmp[, 2L]/ifelse(wbar > 0, wbar, 1)
    let ybar: Vec<f64> = sum_y
        .iter()
        .zip(&wbar)
        .map(|(&s, &w)| s / if w > 0.0 { w } else { 1.0 })
        .collect();
    // yssw <- sum(tmp[, 3L] - wbar*ybar^2) # will be added to RSS for GCV
    let yssw = rnum::sum((0..nx).map(|k| sum_y2[k] - wbar[k] * (ybar[k] * ybar[k])));

    // r.ux <- ux[nx] - ux[1L]; xbar <- (ux - ux[1L])/r.ux  # scaled to [0,1]
    let r_ux = ux[nx - 1] - ux[0];
    let xbar: Vec<f64> = ux.iter().map(|&v| (v - ux[0]) / r_ux).collect();

    // nknots <- .nknots.smspl(nx)
    // knot <- c(rep(xbar[1], 3), xbar[seq.int(1, nx, length.out = nknots)], rep(xbar[nx], 3))
    let nknots = nknots_smspl(nx);
    let mut knot = Vec::with_capacity(nknots + 6);
    knot.extend([xbar[0]; 3]);
    knot.extend(seq_int_indices(nx, nknots).map(|index| xbar[index - 1]));
    knot.extend([xbar[nx - 1]; 3]);
    // nk <- nknots + 2L ## == length(knot) - 4
    let nk = nknots + 2;

    // .Fortran(C_rbart, ...) stops for an argument that is not finite: "NA/NaN/Inf in foreign
    // function call (arg i)", the first of x = xbar (3), y = ybar (4), ssw = yssw (6) and
    // spar (15)
    let not_finite =
        |what: &'static str, arg: u8| Error::SmoothSplineArgumentNotFinite { what, arg };
    if !xbar.iter().all(|v| v.is_finite()) {
        return Err(not_finite("the range of x", 3));
    }
    if !ybar.iter().all(|v| v.is_finite()) {
        return Err(not_finite("the mean of y at a repeated x", 4));
    }
    if !yssw.is_finite() {
        return Err(not_finite("the sum of squares of y", 6));
    }
    if !spar.is_finite() {
        return Err(not_finite("spar", 15));
    }

    // penalty = 1, dofoff = df.offset = 0, icrit = 1 (cv = FALSE), ispar = 1
    let (penalty, df_offset) = (1.0, 0.0);
    let mut ws = wbar.clone();
    let fit = sbart(
        penalty, df_offset, &xbar, &ybar, &mut ws, yssw, nx, &knot, nk, spar,
    );

    // lev <- fit$lev; df <- sum(lev)
    // if(is.na(df)) stop("NA lev[]; probably smoothing parameter 'spar' way too large!")
    let mut df = rnum::sum(fit.lev.iter().copied());
    if df.is_nan() {
        return Err(Error::SmoothSplineLeveragesMissing { spar });
    }
    let mut ty = fit.ty;
    if fit.ier > 0 {
        // offKind <- if(sml <- fit$spar < 0.5) "small" else "large"
        if spar < 0.5 {
            // stop("smoothing parameter value too small")
            return Err(Error::SmoothSplineSparTooSmall { spar });
        }
        // fit$ty <- rep(mean(y), nx) ## would be df = 1
        // df <- 1; warning(wtxt, "\nsetting df = 1  __use with care!__")
        ty = vec![rnum::mean(y); nx];
        df = 1.0;
    }

    // cv.crit (GCV): r <- y - fit$ty[ox] # true residuals
    // mean(r^2) / (1 - (df.offset + penalty * df)/n)^2
    let r2: Vec<f64> = (0..n)
        .map(|i| {
            let r = y[i] - ty[ox[i]];
            r * r
        })
        .collect();
    let shrink = 1.0 - (df_offset + penalty * df) / nf;
    let cv_crit = rnum::mean(&r2) / (shrink * shrink);
    // pen.crit = sum(wbar * (ybar - fit$ty)^2)
    let pen_crit = rnum::sum((0..nx).map(|k| {
        let r = ybar[k] - ty[k];
        wbar[k] * (r * r)
    }));

    Ok(SmoothSpline {
        y: ty,
        w: wbar,
        yin: ybar,
        tol,
        n,
        lev: fit.lev,
        cv_crit,
        pen_crit,
        crit: fit.crit,
        df,
        spar,
        ratio: fit.ratio,
        lambda: fit.lambda,
        ier: (fit.ier > 0).then_some(fit.ier),
        fit: SmoothSplineFit {
            knot,
            nk,
            min: ux[0],
            range: r_ux,
            coef: fit.coef,
        },
        x: ux,
    })
}

/// R's `seq.int(1, nx, length.out = lout)` as subscripts (`do_seq` in `src/main/seq.c`): 1,
/// `1 + i * by` for `i` in `1..lout - 1` with `by = (nx - 1) / (lout - 1)`, and `nx`. A
/// subscript that is not whole is truncated, by `seq.int` itself where `by` is whole and by
/// `[` otherwise. `lout` is at least 4 and at most `nx` here.
fn seq_int_indices(nx: usize, lout: usize) -> impl Iterator<Item = usize> {
    #[allow(clippy::cast_precision_loss)] // counts of points
    let (rfrom, rto, nint) = (1.0, nx as f64, (lout - 1) as f64);
    // rby = (rto - rfrom); rby /= nint
    let rby = (rto - rfrom) / nint;
    (0..lout).map(move |i| {
        if i == 0 {
            1
        } else if i == lout - 1 {
            nx
        } else {
            #[allow(clippy::cast_precision_loss)] // a count of knots
            let index = rfrom + i as f64 * rby;
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // 1 <= index <= nx
            let index = index as usize;
            index
        }
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::float_cmp)]

    use super::*;

    fn assert_close(a: f64, b: f64, tol: f64, what: &str) {
        assert!((a - b).abs() <= tol, "{what}: {a} vs {b}");
    }

    /// `.nknots.smspl(c(4, 49, 50, 51, 59, 199, 200, 250, 799, 800, 1000, 3199, 3200, 3300,
    /// 10000))` in R 4.6.1.
    #[test]
    fn nknots_follows_r() {
        let r = [
            (4, 4),
            (49, 49),
            (50, 49),
            (51, 50),
            (59, 52),
            (199, 99),
            (200, 99),
            (250, 102),
            (799, 139),
            (800, 140),
            (1000, 144),
            (3199, 199),
            (3200, 200),
            (3300, 202),
            (10000, 205),
        ];
        for (n, knots) in r {
            assert_eq!(nknots_smspl(n), knots, "n = {n}");
        }
    }

    #[test]
    fn seq_int_indices_are_truncated() {
        // every x a knot
        assert_eq!(seq_int_indices(5, 5).collect::<Vec<_>>(), [1, 2, 3, 4, 5]);
        // seq.int(1, 50, length.out = 49): by = 49/48, 1 + i * by truncated
        let knots: Vec<usize> = seq_int_indices(50, 49).collect();
        assert_eq!(knots.len(), 49);
        assert_eq!(&knots[..4], [1, 2, 3, 4]);
        assert_eq!(knots[24], 25); // 1 + 24 * 49/48 = 25.5
        assert_eq!(&knots[46..], [47, 48, 50]); // 47.96, 48.98, then nx itself
    }

    /// The penalty is on the second derivative, which a straight line does not have: points on
    /// a line are fitted by that line whatever `lambda` is. Worked by hand for `y = 2 + x / 2`
    /// (the reference case `ss_line`).
    #[test]
    fn a_straight_line_is_fitted_exactly() {
        let x = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0];
        let y: Vec<f64> = x.iter().map(|v| 2.0 + 0.5 * v).collect();
        let spl = smooth_spline(&x, &y, 0.4).unwrap();
        assert_eq!(spl.x, x);
        assert_eq!(spl.yin, y);
        assert_eq!(spl.w, [1.0; 8]);
        assert_eq!(spl.n, 8);
        // tol = 1e-6 * IQR(x): quantile(x, c(0.25, 0.75)) = 1.75 and 5.25
        assert_eq!(spl.tol, 1e-6 * 3.5);
        // every x is a knot: 8 inner knots, 10 coefficients, 14 knots on [0, 1]
        assert_eq!(spl.fit.nk(), 10);
        assert_eq!(spl.fit.knot().len(), 14);
        assert_eq!(&spl.fit.knot()[..5], [0.0, 0.0, 0.0, 0.0, 0.125]);
        assert_eq!(&spl.fit.knot()[10..], [1.0; 4]);
        assert_eq!((spl.fit.min(), spl.fit.range()), (0.0, 8.0));
        // lambda = ratio * 256^(3 spar - 1) = ratio * 16^(6 spar - 2)
        assert_eq!(spl.lambda, spl.ratio * rnum::pow(16.0, 0.4 * 6.0 - 2.0));
        assert_eq!(spl.spar, 0.4);
        assert_eq!(spl.ier, None);
        for (fitted, want) in spl.y.iter().zip(&y) {
            assert_close(*fitted, *want, 1e-12, "fitted");
        }
        assert_close(spl.pen_crit, 0.0, 1e-20, "pen.crit");
        // df is the sum of the leverages, between 2 (a line) and the 8 points
        assert_eq!(spl.df, rnum::sum(spl.lev.iter().copied()));
        assert!(spl.df > 2.0 && spl.df < 8.0);

        // predict: the line and its slope, inside the data and beyond both ends
        let at = [-3.0, 0.0, 0.5, 4.0, 7.3, 8.0, 20.0];
        for (value, v) in spl.predict(&at, 0).unwrap().iter().zip(at) {
            assert_close(*value, 2.0 + 0.5 * v, 1e-11, "value");
        }
        for slope in spl.predict(&at, 1).unwrap() {
            assert_close(slope, 0.5, 1e-11, "slope");
        }
        for curvature in spl.predict(&at, 2).unwrap() {
            assert_close(curvature, 0.0, 1e-9, "second derivative");
        }
        // beyond the data R sets the second and third derivatives to 0, and a cubic has no
        // fourth
        let outside = spl.predict(&[-3.0, 20.0], 3).unwrap();
        assert_eq!(outside, [0.0, 0.0]);
        assert_eq!(spl.predict(&at, 4).unwrap(), [0.0; 7]);
        assert_eq!(spl.predict(&[], 0).unwrap(), Vec::<f64>::new());
    }

    /// Ties: observations at one `x` become a point with their count as weight and their mean
    /// as `yin`, and the fit is that of the weighted unique points.
    #[test]
    fn ties_are_averaged_and_weighted() {
        let x = [3.0, 1.0, 2.0, 2.0, 4.0, 5.0, 1.0, 2.0, 6.0];
        let y = [9.0, 1.0, 3.0, 5.0, 16.0, 25.0, 3.0, 4.0, 36.0];
        let spl = smooth_spline(&x, &y, 0.4).unwrap();
        assert_eq!(spl.x, [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]);
        assert_eq!(spl.w, [2.0, 3.0, 1.0, 1.0, 1.0, 1.0]);
        assert_eq!(spl.yin, [2.0, 4.0, 9.0, 16.0, 25.0, 36.0]);
        assert_eq!(spl.n, 9);
        // pen.crit is of the unique points; cv.crit also counts the spread within the ties
        let pen: f64 = (0..6)
            .map(|k| spl.w[k] * (spl.yin[k] - spl.y[k]).powi(2))
            .sum();
        assert_close(spl.pen_crit, pen, 1e-12, "pen.crit");
        let rss: f64 = (0..9)
            .map(|i| {
                let k = spl.x.iter().position(|&u| u == x[i]).unwrap();
                (y[i] - spl.y[k]).powi(2)
            })
            .sum();
        let gcv = rss / 9.0 / (1.0 - spl.df / 9.0).powi(2);
        assert_close(spl.cv_crit, gcv, 1e-12, "cv.crit");
        // within-tie sum of squares: (1 - 2)^2 + (3 - 2)^2 + (3 - 4)^2 + (5 - 4)^2 + 0 = 4
        assert!(rss > 4.0);
        // the Fortran's criterion is the same score (yssw carries the ties' spread)
        assert_close(spl.crit, spl.cv_crit, 1e-10, "crit");

        // x closer than tol = 1e-6 IQR(x) are one point, the first of them in sorted order
        let near = [1.0, 1.0 + 1e-9, 2.0, 3.0, 4.0, 5.0];
        let spl = smooth_spline(&near, &[1.0, 2.0, 3.0, 4.0, 5.0, 6.0], 0.4).unwrap();
        assert_eq!(spl.x, [1.0, 2.0, 3.0, 4.0, 5.0]);
        assert_eq!(spl.w, [2.0, 1.0, 1.0, 1.0, 1.0]);
        assert_eq!(spl.yin[0], 1.5);
    }

    /// Each of R's stops, in R's order.
    #[test]
    fn stops_as_r_does() {
        let x: Vec<f64> = (1..=10).map(f64::from).collect();
        let y = [1.0, 3.0, 2.0, 5.0, 4.0, 6.0, 8.0, 7.0, 9.0, 12.0];
        let err = |x: &[f64], y: &[f64], spar: f64| smooth_spline(x, y, spar).unwrap_err();

        assert_eq!(
            err(&x, &y[..9], 0.4),
            Error::SmoothSplineLengthsDiffer { x: 10, y: 9 }
        );
        // all NA (predict_mod's SPR without Lmat), one NaN, an infinite value
        assert_eq!(err(&x, &[f64::NAN; 10], 0.4), Error::SmoothSplineNotFinite);
        let mut bad = y;
        bad[3] = f64::INFINITY;
        assert_eq!(err(&x, &bad, 0.4), Error::SmoothSplineNotFinite);
        let mut bad = x.clone();
        bad[0] = f64::NAN;
        assert_eq!(err(&bad, &y, 0.4), Error::SmoothSplineNotFinite);
        // IQR(x) = 0: a constant x, no x, and four unique x with most of them equal
        assert_eq!(
            err(&[1.0; 10], &y, 0.4),
            Error::SmoothSplineTolNotPositive { tol: 0.0 }
        );
        assert!(matches!(
            err(&[], &[], 0.4),
            Error::SmoothSplineTolNotPositive { tol } if tol.is_nan()
        ));
        let mut mostly = [1.0; 13];
        mostly[10..].copy_from_slice(&[2.0, 3.0, 4.0]);
        let index: Vec<f64> = (1..=13).map(f64::from).collect();
        assert_eq!(
            err(&mostly, &index, 0.4),
            Error::SmoothSplineTolNotPositive { tol: 0.0 }
        );
        // three unique x
        let three = [1.0, 2.0, 3.0, 3.0, 3.0, 2.0, 1.0, 1.0, 2.0, 3.0];
        assert_eq!(
            err(&three, &y, 0.4),
            Error::SmoothSplineTooFewUniqueX { unique: 3 }
        );
        // .Fortran's check of its arguments, in their order
        let mut wide = x.clone();
        (wide[0], wide[9]) = (-1e308, 1e308);
        assert!(matches!(
            err(&wide, &y, f64::NAN),
            Error::SmoothSplineArgumentNotFinite { arg: 3, .. }
        ));
        let tied = [1.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
        let huge = [1e308, 1e308, 1.0, 2.0, 3.0, 4.0, 5.0];
        assert!(matches!(
            err(&tied, &huge, 0.4),
            Error::SmoothSplineArgumentNotFinite { arg: 4, .. }
        ));
        let mut square = y;
        square[0] = 1e200;
        assert!(matches!(
            err(&x, &square, 0.4),
            Error::SmoothSplineArgumentNotFinite { arg: 6, .. }
        ));
        for spar in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(matches!(
                err(&x, &y, spar),
                Error::SmoothSplineArgumentNotFinite { arg: 15, .. }
            ));
        }
        // lambda overflows: the leverages are NaN
        assert_eq!(
            err(&x, &y, 50.0),
            Error::SmoothSplineLeveragesMissing { spar: 50.0 }
        );
        // dpbfa fails with spar < 0.5 (the reference case ss_spar_small_stop)
        let spread: Vec<f64> = std::iter::once(0.0)
            .chain((0..7).map(|i| rnum::pow(10.0, -5.0 + 5.0 * f64::from(i) / 6.0)))
            .collect();
        let values = [1.3, 1.2, 0.4, -1.5, -0.9, -0.3, 0.0, 2.4];
        assert_eq!(
            err(&spread, &values, -1.0),
            Error::SmoothSplineSparTooSmall { spar: -1.0 }
        );
        assert!(smooth_spline(&spread, &values, 0.4).is_ok());

        // predict() at a NaN
        let spl = smooth_spline(&x, &y, 0.4).unwrap();
        assert_eq!(
            spl.predict(&[1.0, f64::NAN], 0).unwrap_err(),
            Error::SmoothSplinePredictMissing { index: 1 }
        );
        assert_eq!(
            spl.predict(&[f64::NAN], 1).unwrap_err(),
            Error::SmoothSplinePredictMissing { index: 0 }
        );
    }

    /// `dpbfa` fails with `spar >= 0.5`: where R warns, the fitted values are `mean(y)`, `df`
    /// is 1 and the coefficients stay `X'Wy` (the reference case `ss_spar_large_df1`).
    #[test]
    fn a_spar_too_large_sets_df_to_one() {
        let x: Vec<f64> = (1..=10).map(f64::from).collect();
        let y = [1.0, 3.0, 2.0, 5.0, 4.0, 6.0, 8.0, 7.0, 9.0, 12.0];
        let spl = smooth_spline(&x, &y, 10.0).unwrap();
        assert_eq!(spl.ier, Some(11));
        assert_eq!(spl.df, 1.0);
        assert_eq!(spl.y, [rnum::mean(&y); 10]);
        assert_eq!(spl.lev, [0.0; 10]);
        assert_eq!(spl.crit, 0.0);
        // the first B-spline is 1 at the first x alone, so X'Wy starts with y[1]
        assert_eq!(spl.fit.coef()[0], 1.0);
        // cv.crit = mean((y - mean(y))^2) / (1 - 1/10)^2
        let m = rnum::mean(&y);
        let rss: f64 = y.iter().map(|v| (v - m).powi(2)).sum();
        assert_close(spl.cv_crit, rss / 10.0 / 0.81, 1e-12, "cv.crit");
    }

    /// Outside the data R extrapolates along the end slope; at infinity that gives an infinite
    /// value, of the slope's sign on the right and the other sign on the left.
    #[test]
    fn predict_extrapolates_along_the_end_slopes() {
        let x: Vec<f64> = (0..12).map(|i| 0.5 + 0.25 * f64::from(i)).collect();
        let y: Vec<f64> = x.iter().map(|v| v / (1.0 + v * v)).collect();
        let spl = smooth_spline(&x, &y, 0.4).unwrap();
        let (lo, hi) = (x[0], x[11]);
        let ends = spl.predict(&[lo, hi], 0).unwrap();
        let slopes = spl.predict(&[lo, hi], 1).unwrap();
        let out = spl.predict(&[lo - 1.0, hi + 2.0], 0).unwrap();
        assert_close(out[0], ends[0] - slopes[0], 1e-12, "left");
        assert_close(out[1], ends[1] + 2.0 * slopes[1], 1e-12, "right");
        assert_eq!(spl.predict(&[lo - 1.0, hi + 2.0], 1).unwrap(), slopes);
        assert_eq!(spl.predict(&[lo - 1.0, hi + 2.0], 2).unwrap(), [0.0, 0.0]);
        // the curve rises at the left end and falls at the right one
        assert!(slopes[0] > 0.0 && slopes[1] < 0.0);
        let inf = spl.predict(&[f64::NEG_INFINITY, f64::INFINITY], 0).unwrap();
        assert_eq!(inf, [f64::NEG_INFINITY, f64::NEG_INFINITY]);
        // the data's own ends are inside: no extrapolation, and the right end takes the last
        // knot interval from the left
        assert_eq!(spl.predict(&[lo, hi], 0).unwrap(), [spl.y[0], spl.y[11]]);
    }
}
