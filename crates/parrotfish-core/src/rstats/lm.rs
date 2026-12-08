//! R's `lm(y ~ x)` for a straight line, and what `summary.lm()` makes of it (R 4.6.1:
//! `lm`, `lm.fit` and `summary.lm` in `src/library/stats/R/lm.R`; `Cdqrls` in
//! `src/library/stats/src/lm.c`; LINPACK's `dqrls`, `dqrdc2` and `dqrsl` in `src/appl/`;
//! `chol2inv` through LAPACK's `dpotri`).
//!
//! The fit is the QR decomposition by Householder reflections of the model matrix
//! `[1, x]`, with R's limited pivoting (a column whose norm falls below `1e-7` of its original
//! norm moves to the end, and the rank drops), so it gives R's coefficients, residuals and
//! standard errors to the last bit when the BLAS is the reference one (`blas`).

use super::blas::{daxpy, ddot, ddot_strided, dnrm2, dscal};
use super::t_dist::pt;
use crate::error::{Error, Result};
use crate::rnum;

/// `lm.fit`'s `tol`: the relative norm below which a column counts as linearly dependent.
const TOL: f64 = 1e-7;

/// A straight line fitted by [`lm_line`]: R's `lm(y ~ x)` and `summary()` of it.
#[derive(Debug, Clone, PartialEq)]
pub struct LineFit {
    /// `coef(lm)`: the intercept and the slope; the slope is NaN (R's NA) when the rank is 1
    /// (one case, or every `x` alike).
    pub coefficients: [f64; 2],
    /// `lm$rank`: 2, or 1 when the slope cannot be estimated.
    pub rank: usize,
    /// `lm$df.residual`: the cases used minus the rank.
    pub df_residual: usize,
    /// The cases used: the pairs where neither `x` nor `y` is missing.
    pub cases: usize,
    /// `summary(lm)$coefficients`: a row per estimated coefficient (`rank` rows) and the
    /// columns Estimate, Std. Error, t value and `Pr(>|t|)`, stored by column as R stores
    /// it. Index it as R does with [`summary_coefficient`](Self::summary_coefficient).
    pub summary_coefficients: Vec<f64>,
    /// `summary(lm)$r.squared`: `mss / (mss + rss)`, or 0 when only the intercept is
    /// estimated.
    pub r_squared: f64,
}

impl LineFit {
    /// R's `summary(lm)$coefficients[k]`, counting `k` from 1 down the columns as R does: for
    /// a rank of 2, `[1]` is the intercept, `[2]` the slope, `[4]` the slope's standard error;
    /// for a rank of 1, `[2]` is the intercept's standard error and `[4]` its p-value. NaN (R's
    /// NA) beyond the end.
    pub fn summary_coefficient(&self, k: usize) -> f64 {
        k.checked_sub(1)
            .and_then(|i| self.summary_coefficients.get(i))
            .copied()
            .unwrap_or(f64::NAN)
    }
}

/// R's `lm(y ~ x)` with `na.action = na.omit` (the default), and `summary()` of it.
///
/// Pairs where `x` or `y` is missing (NaN) are left out, as `model.frame` leaves them out. Fails
/// as R stops: with no case left ("0 (non-NA) cases", [`Error::RegressionNoCases`]), and with an
/// infinite `x` or `y` ("NA/NaN/Inf in 'x'", [`Error::RegressionNotFinite`]).
///
/// # Panics
///
/// If `x` and `y` differ in length; R's `model.frame` stops then ("variable lengths differ"),
/// which callers check first.
pub fn lm_line(x: &[f64], y: &[f64]) -> Result<LineFit> {
    assert_eq!(x.len(), y.len(), "lm_line: x and y differ in length");
    // na.omit: complete cases only (is.na is TRUE for NaN too)
    let (xs, ys): (Vec<f64>, Vec<f64>) = x
        .iter()
        .zip(y)
        .filter(|(a, b)| !a.is_nan() && !b.is_nan())
        .map(|(&a, &b)| (a, b))
        .unzip();
    let n = xs.len();
    // lm.fit: if(n == 0L) stop("0 (non-NA) cases")
    if n == 0 {
        return Err(Error::RegressionNoCases);
    }
    // Cdqrls: every element of x (the model matrix), then of y, must be finite
    if xs.iter().any(|v| !v.is_finite()) {
        return Err(Error::RegressionNotFinite { variable: "x" });
    }
    if ys.iter().any(|v| !v.is_finite()) {
        return Err(Error::RegressionNotFinite { variable: "y" });
    }

    // The model matrix [1, x], stored by column as Fortran does.
    let p = 2;
    let mut qr = vec![1.0; n];
    qr.extend_from_slice(&xs);
    let fit = dqrls(&mut qr, n, p, &ys);

    // lm.fit: coef[r2] <- NA; if(z$pivoted) coef[pivot] <- coef
    let mut coef = fit.b.clone();
    for c in coef.iter_mut().skip(fit.rank) {
        *c = f64::NAN;
    }
    let mut coefficients = [f64::NAN; 2];
    for (j, &piv) in fit.jpvt.iter().enumerate() {
        coefficients[piv] = coef[j];
    }
    // fitted.values = y - residuals
    let fitted: Vec<f64> = ys.iter().zip(&fit.rsd).map(|(y, r)| y - r).collect();
    let df_residual = n - fit.rank;

    let (summary_coefficients, r_squared) = summary(&qr, n, &fit, &fitted, df_residual);
    Ok(LineFit {
        coefficients,
        rank: fit.rank,
        df_residual,
        cases: n,
        summary_coefficients,
        r_squared,
    })
}

/// `summary.lm()` for an unweighted fit with an intercept: the coefficients matrix and
/// `r.squared`.
fn summary(qr: &[f64], n: usize, fit: &Dqrls, fitted: &[f64], rdf: usize) -> (Vec<f64>, f64) {
    let p = fit.rank;
    // mss <- sum((f - mean(f))^2); rss <- sum(r^2)
    let mean_f = rnum::mean(fitted);
    let mss = rnum::sum(fitted.iter().map(|f| (f - mean_f) * (f - mean_f)));
    let rss = rnum::sum(fit.rsd.iter().map(|r| r * r));
    #[allow(clippy::cast_precision_loss)] // a count of cases
    let resvar = rss / rdf as f64;
    // R <- chol2inv(Qr$qr[p1, p1, drop = FALSE]); se <- sqrt(diag(R) * resvar)
    let r_inv = chol2inv(qr, n, p);
    let se: Vec<f64> = (0..p).map(|i| (r_inv[i + i * p] * resvar).sqrt()).collect();
    // est <- z$coefficients[Qr$pivot[p1]]: the first `rank` of dqrls's coefficients
    let est = &fit.b[..p];
    let tval: Vec<f64> = est.iter().zip(&se).map(|(e, s)| e / s).collect();
    // "Pr(>|t|)" = 2*pt(abs(tval), rdf, lower.tail = FALSE)
    #[allow(clippy::cast_precision_loss)] // a count of cases
    let pval: Vec<f64> = tval
        .iter()
        .map(|t| 2.0 * pt(t.abs(), rdf as f64, false, false))
        .collect();
    let mut matrix = Vec::with_capacity(4 * p);
    matrix.extend_from_slice(est);
    matrix.extend_from_slice(&se);
    matrix.extend_from_slice(&tval);
    matrix.extend_from_slice(&pval);
    // if (p != attr(z$terms, "intercept")) mss/(mss + rss) else 0
    let r_squared = if p == 1 { 0.0 } else { mss / (mss + rss) };
    (matrix, r_squared)
}

/// What `dqrls` returns: the coefficients `b`, residuals `rsd`, effects `qty`, rank, pivot
/// (0-based column numbers) and `qraux`.
struct Dqrls {
    b: Vec<f64>,
    rsd: Vec<f64>,
    rank: usize,
    jpvt: Vec<usize>,
}

/// LINPACK's `dqrls` (`src/appl/dqrls.f`) for one response: `dqrdc2`, then `dqrsl` with
/// `job = 1110` (`qty`, `b`, `rsd`). `x` is `n` by `p`, by column, and becomes the QR
/// decomposition.
fn dqrls(x: &mut [f64], n: usize, p: usize, y: &[f64]) -> Dqrls {
    let mut qraux = vec![0.0; p];
    let mut jpvt: Vec<usize> = (0..p).collect();
    let k = dqrdc2(x, n, p, TOL, &mut qraux, &mut jpvt);
    let mut b = vec![0.0; p];
    let mut rsd = vec![0.0; n];
    if k > 0 {
        let mut qty = vec![0.0; n];
        dqrsl(x, n, k, &qraux, y, &mut qty, &mut b, &mut rsd);
    } else {
        rsd.copy_from_slice(y);
    }
    // b(j) = 0 for j = k+1, ..., p
    for bj in b.iter_mut().skip(k) {
        *bj = 0.0;
    }
    Dqrls {
        b,
        rsd,
        rank: k,
        jpvt,
    }
}

/// LINPACK's `dqrdc2` (`src/appl/dqrdc2.f`, Ross Ihaka's modification of `dqrdc` for R): the
/// Householder QR decomposition with limited column pivoting. Returns the rank `k`.
///
/// Indices follow the Fortran's 1-based `l` and `j` through `at(i, j)`.
#[allow(clippy::float_cmp)] // the Fortran compares exactly
fn dqrdc2(
    x: &mut [f64],
    n: usize,
    p: usize,
    tol: f64,
    qraux: &mut [f64],
    jpvt: &mut [usize],
) -> usize {
    let at = |i: usize, j: usize| (i - 1) + (j - 1) * n; // x(i, j), 1-based
    let col = |j: usize, from: usize| at(from, j)..at(n, j) + 1; // x(from:n, j)
    let mut work = vec![[0.0_f64; 2]; p];
    if n > 0 {
        for j in 1..=p {
            qraux[j - 1] = dnrm2(&x[col(j, 1)]);
            work[j - 1] = [qraux[j - 1], qraux[j - 1]];
            if work[j - 1][1] == 0.0 {
                work[j - 1][1] = 1.0;
            }
        }
    }
    let lup = n.min(p);
    let mut k = p + 1;
    for l in 1..=lup {
        // Move columns with a small norm to the end.
        while !(l >= k || qraux[l - 1] >= work[l - 1][1] * tol) {
            for i in 1..=n {
                let t = x[at(i, l)];
                for j in (l + 1)..=p {
                    x[at(i, j - 1)] = x[at(i, j)];
                }
                x[at(i, p)] = t;
            }
            let (i, t, w) = (jpvt[l - 1], qraux[l - 1], work[l - 1]);
            for j in (l + 1)..=p {
                jpvt[j - 2] = jpvt[j - 1];
                qraux[j - 2] = qraux[j - 1];
                work[j - 2] = work[j - 1];
            }
            jpvt[p - 1] = i;
            qraux[p - 1] = t;
            work[p - 1] = w;
            k -= 1;
        }
        if l == n {
            continue;
        }
        // The Householder transformation for column l.
        let mut nrmxl = dnrm2(&x[col(l, l)]);
        if nrmxl == 0.0 {
            continue;
        }
        if x[at(l, l)] != 0.0 {
            // nrmxl = sign(nrmxl, x(l,l))
            nrmxl = nrmxl.abs().copysign(x[at(l, l)]);
        }
        dscal(1.0 / nrmxl, &mut x[col(l, l)]);
        x[at(l, l)] += 1.0; // x(l,l) = 1.0d0 + x(l,l)
        // Apply it to the remaining columns, updating their norms.
        for j in (l + 1)..=p {
            let (left, right) = x.split_at_mut(at(1, j));
            let xl = &left[col(l, l)];
            let xj = &mut right[(l - 1)..n];
            let t = -ddot(xl, xj) / xl[0];
            daxpy(t, xl, xj);
            if qraux[j - 1] != 0.0 {
                let r = xj[0].abs() / qraux[j - 1];
                let tt = (1.0 - r * r).max(0.0);
                if tt.abs() >= 1e-6 {
                    qraux[j - 1] *= tt.sqrt();
                } else {
                    qraux[j - 1] = dnrm2(&xj[1..]);
                    work[j - 1][0] = qraux[j - 1];
                }
            }
        }
        qraux[l - 1] = x[at(l, l)];
        x[at(l, l)] = -nrmxl;
    }
    (k - 1).min(n)
}

/// LINPACK's `dqrsl` (`src/appl/dqrsl.f`) with `job = 1110`, as `dqrls` calls it: `qty` (Q'y),
/// the coefficients `b` and the residuals `rsd`. `x` holds the decomposition of rank `k`.
#[allow(clippy::float_cmp, clippy::too_many_arguments)] // the Fortran compares exactly
fn dqrsl(
    x: &mut [f64],
    n: usize,
    k: usize,
    qraux: &[f64],
    y: &[f64],
    qty: &mut [f64],
    b: &mut [f64],
    rsd: &mut [f64],
) {
    let at = |i: usize, j: usize| (i - 1) + (j - 1) * n;
    let ju = k.min(n - 1);
    if ju == 0 {
        // One case: qty(1) = y(1); b(1) = y(1)/x(1,1) unless x(1,1) is 0; rsd(1) = 0.
        qty[0] = y[0];
        if x[at(1, 1)] != 0.0 {
            b[0] = y[0] / x[at(1, 1)];
        }
        rsd[0] = 0.0;
        return;
    }
    qty.copy_from_slice(y);
    // Q'y: apply the Householder transformations in order.
    let apply = |x: &mut [f64], v: &mut [f64], j: usize| {
        if qraux[j - 1] == 0.0 {
            return;
        }
        let temp = x[at(j, j)];
        x[at(j, j)] = qraux[j - 1];
        let xj = &x[at(j, j)..=at(n, j)];
        let t = -ddot(xj, &v[(j - 1)..n]) / xj[0];
        daxpy(t, xj, &mut v[(j - 1)..n]);
        x[at(j, j)] = temp;
    };
    for j in 1..=ju {
        apply(x, qty, j);
    }
    // b = qty(1:k); rsd(k+1:n) = qty(k+1:n); rsd(1:k) = 0
    b[..k].copy_from_slice(&qty[..k]);
    rsd[k..n].copy_from_slice(&qty[k..n]);
    for r in &mut rsd[..k] {
        *r = 0.0;
    }
    // Back substitution: R b = Q'y.
    for j in (1..=k).rev() {
        if x[at(j, j)] == 0.0 {
            break; // info = j
        }
        b[j - 1] /= x[at(j, j)];
        if j != 1 {
            let t = -b[j - 1];
            daxpy(t, &x[at(1, j)..at(j, j)], &mut b[..j - 1]);
        }
    }
    // The residuals: Q (0, Q'y(k+1:n)), the transformations in reverse.
    for j in (1..=ju).rev() {
        apply(x, rsd, j);
    }
}

/// R's `chol2inv(x[1:p, 1:p])` (`La_chol2inv`, `src/modules/lapack/Lapack.c`): the inverse of
/// `R'R` for the upper triangle `R` of the decomposition, by LAPACK's `dpotri` (`dtrti2`, then
/// `dlauu2`: the unblocked forms, as LAPACK takes for fewer than 64 columns), for `p <= 2`.
/// Returns the full `p` by `p` matrix, by column.
fn chol2inv(qr: &[f64], n: usize, p: usize) -> Vec<f64> {
    assert!(p <= 2, "chol2inv: ported for a straight line (p <= 2)");
    let mut a = vec![0.0; p * p];
    for j in 0..p {
        for i in 0..=j {
            a[i + j * p] = qr[i + j * n];
        }
    }
    // dtrtri: a zero on the diagonal stops R ("element (i, i) is zero, so the inverse cannot
    // be computed"); dqrdc2 leaves none within the rank.
    // dtrti2 (upper, non-unit)
    for j in 0..p {
        a[j + j * p] = 1.0 / a[j + j * p];
        let ajj = -a[j + j * p];
        // dtrmv('Upper', 'No transpose', 'Non-unit', j, A, A(1, j)): x = T x, column by column
        for jj in 0..j {
            let temp = a[jj + j * p];
            if temp != 0.0 {
                for i in 0..jj {
                    a[i + j * p] += temp * a[i + jj * p];
                }
                a[jj + j * p] = temp * a[jj + jj * p];
            }
        }
        // dscal(j, ajj, A(1, j))
        let (_, rest) = a.split_at_mut(j * p);
        dscal(ajj, &mut rest[..j]);
    }
    // dlauu2 (upper): A = U U'
    for i in 0..p {
        let aii = a[i + i * p];
        if i + 1 < p {
            // A(i,i) = ddot(n-i+1, A(i,i), lda, A(i,i), lda): along row i
            let row = (i..p).map(|j| a[i + j * p]);
            a[i + i * p] = ddot_strided(row.clone(), row);
            // dgemv('No transpose', i-1, n-i, ...) updates rows 1 to i-1: none for p <= 2
        } else {
            // dscal(i, aii, A(1, i))
            let (_, rest) = a.split_at_mut(i * p);
            dscal(aii, &mut rest[..=i]);
        }
    }
    // The lower triangle mirrors the upper one.
    for j in 0..p {
        for i in (j + 1)..p {
            a[i + j * p] = a[j + i * p];
        }
    }
    a
}

#[cfg(test)]
#[allow(clippy::float_cmp, clippy::excessive_precision)] // R's values, digit for digit
mod tests {
    use super::*;

    #[test]
    fn fits_a_line_as_r_does() {
        // R 4.6.1 with the reference BLAS (the R reference image):
        // s <- summary(lm(y ~ x)); sprintf("%.17g", c(s$coefficients, s$r.squared))
        let x = [1.0, 2.0, 4.0, 5.0, 7.0];
        let y = [2.1, 3.9, 8.2, 9.8, 14.1];
        let fit = lm_line(&x, &y).unwrap();
        let r = [
            0.016666666666666215,
            2.0008771929824558,
            0.17319101219651242,
            0.039732743162848305,
            0.096232861366704545,
            50.358395461941214,
            0.92940390234201786,
            1.7244036101365674e-05,
        ];
        // estimates and standard errors bit for bit; t values too; p-values from pt (not R's)
        assert_eq!(&fit.summary_coefficients[..6], &r[..6]);
        for (a, b) in fit.summary_coefficients[6..].iter().zip(&r[6..]) {
            assert!((a - b).abs() <= 1e-13 * b, "{a} vs R {b}");
        }
        assert_eq!(fit.r_squared, 0.99881841755875667);
        assert_eq!(fit.coefficients, [r[0], r[1]]);
        assert_eq!((fit.rank, fit.df_residual, fit.cases), (2, 3, 5));
        assert_eq!(fit.summary_coefficient(2), r[1]);
        assert_eq!(fit.summary_coefficient(4), r[3]);
        assert!(fit.summary_coefficient(9).is_nan() && fit.summary_coefficient(0).is_nan());
    }

    #[test]
    fn one_case_estimates_only_the_intercept() {
        // R: summary(lm(3 ~ 2))$coefficients is 3, NaN, NaN, NaN; r.squared 0
        let fit = lm_line(&[2.0], &[3.0]).unwrap();
        assert_eq!(fit.rank, 1);
        assert_eq!(fit.df_residual, 0);
        assert_eq!(fit.coefficients[0], 3.0);
        assert!(fit.coefficients[1].is_nan());
        assert_eq!(fit.summary_coefficient(1), 3.0);
        assert!(fit.summary_coefficient(2).is_nan() && fit.summary_coefficient(4).is_nan());
        assert_eq!(fit.r_squared, 0.0);
    }

    #[test]
    fn equal_x_drops_the_slope_and_indexes_like_r() {
        // R: summary(lm(c(3, 4, 6) ~ c(2, 2, 2))): one row; [2] is the intercept's standard
        // error and [4] its p-value
        let fit = lm_line(&[2.0, 2.0, 2.0], &[3.0, 4.0, 6.0]).unwrap();
        assert_eq!((fit.rank, fit.df_residual), (1, 2));
        assert_eq!(fit.summary_coefficient(1), 4.3333333333333339);
        assert_eq!(fit.summary_coefficient(2), 0.88191710368819676);
        assert_eq!(fit.summary_coefficient(3), 4.9135381491199555);
        assert!((fit.summary_coefficient(4) - 0.039012347759055287).abs() <= 1e-15);
        assert!(fit.coefficients[1].is_nan());
        assert_eq!(fit.r_squared, 0.0);
    }

    #[test]
    fn leaves_out_missing_pairs_and_stops_as_r_does() {
        let fit = lm_line(&[1.0, f64::NAN, 2.0, 3.0], &[1.0, 5.0, f64::NAN, 2.0]).unwrap();
        assert_eq!(fit.cases, 2);
        assert_eq!(lm_line(&[f64::NAN], &[1.0]), Err(Error::RegressionNoCases));
        assert_eq!(lm_line(&[], &[]), Err(Error::RegressionNoCases));
        assert_eq!(
            lm_line(&[1.0, f64::INFINITY], &[1.0, f64::NEG_INFINITY]),
            Err(Error::RegressionNotFinite { variable: "x" })
        );
        assert_eq!(
            lm_line(&[1.0, 2.0], &[1.0, f64::NEG_INFINITY]),
            Err(Error::RegressionNotFinite { variable: "y" })
        );
    }
}
