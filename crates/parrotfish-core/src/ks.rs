//! The kernel density of the R package ks (1.15.3, the version in the R reference image) that
//! TropFishR's bootstrap summary calls (`bootKde`, `R/lfqBoot_internal.R`): the plug-in
//! bandwidth matrix `Hpi(x, nstage = 1)` ([`hpi`]) and the density at the data,
//! `kde(x, H, eval.points = x)` ([`kde_at_data`]).
//!
//! Only the path `bootKde` takes is ported: 3 or 5 parameters (TropFishR's `Linf`, `K` and
//! `t_anchor`, and `C` and `ts` when seasonalised) and no derivatives (`deriv.order = 0`).
//! With these, `Hpi` pre-spheres the data (`pre = "sphere"`), takes the scalar pilot
//! `"dscalar"` (Chacon and Duong 2010) for the fourth-order density derivative functional, and
//! minimises the plug-in estimate of the AMISE with `optim(method = "BFGS")`
//! ([`crate::roptim::optim_bfgs`]). For more than 1000 rows of 3 columns `ks` bins
//! (`default.bflag`): the functional and the density come from the counts of a grid of 31
//! points a dimension (`binning`, `kdde.binned.nd`, `symconv.nd` with R's `fft()`), and the
//! density at the data is interpolated on that grid (`predict.kde`). With 5 columns `Hpi` does
//! not bin and `kde` stops. 4 columns, which `bootSummary` never has, are not ported.
//!
//! The functions follow ks's R code line by line, with its names, and R's arithmetic
//! ([`crate::rlinalg`], [`crate::rnum`]). The singular value and eigen decompositions are not
//! LAPACK's, so the bandwidth matrix and the density differ from R's in the last bits, which
//! the BFGS search magnifies (TECHNICAL.md, "Kernel density").

use crate::error::Error;
use crate::rlinalg::{
    Matrix, backsolve_t, chol, chol2inv, det, matmul, matrix_sqrt, sym_eigen, var,
};
use crate::rnum;
use crate::rnum::CMath;
use crate::roptim::{BfgsControl, optim_bfgs};
use crate::rstats::fft::{complex_mul, fft_array, fft_pow2, fft_real};
use crate::rstats::gamma::gammafn;
use crate::rstats::normal::dnorm;

/// Why the kernel density could not be estimated.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum KsFailure {
    /// R stops, with this message (`conditionMessage(e)`), which `bootKde` passes on.
    R(String),
    /// A path of ks that is not ported.
    NotPorted(Error),
}

impl From<Error> for KsFailure {
    fn from(e: Error) -> Self {
        match e {
            Error::OptimStopped(message) => Self::R(message),
            other => Self::NotPorted(other),
        }
    }
}

type KsResult<T> = Result<T, KsFailure>;

/// R's message when `chol()` fails at leading minor `k`.
fn chol_r(x: &Matrix) -> KsResult<Matrix> {
    chol(x).map_err(|k| KsFailure::R(format!("the leading minor of order {k} is not positive")))
}

/// R's `chol2inv(chol(x))`.
fn chol_inv(x: &Matrix) -> KsResult<Matrix> {
    let r = chol_r(x)?;
    chol2inv(&r).map_err(|i| {
        KsFailure::R(format!(
            "element ({i}, {i}) is zero, so the inverse cannot be computed"
        ))
    })
}

/// `default.bflag(d, n)` (`R/binning.R`): whether ks bins by default: more than 1 row for one
/// column, 500 for two, 1000 for more.
fn default_bflag(d: usize, n: usize) -> bool {
    let thr = match d {
        1 => 1,
        2 => 500,
        _ => 1000,
    };
    n > thr
}

/// `kde`'s stop for binned estimation in more than 4 dimensions.
const BINNED_D4: &str =
    "Binned estimation for d>4 not implemented. Set binned=FALSE for exact estimation.";

/// `H <- ks::Hpi(x, nstage = 1); ks::kde(x = x, H = H, eval.points = x)`, as `bootKde`
/// (`R/lfqBoot_internal.R`, lines 54-55) calls them: the bandwidth matrix and the density at
/// each row.
///
/// With more than 4 columns and more than 1000 rows, R computes `Hpi` without binning, then
/// `kde` bins and stops ([`kde_at_data`]), so the bandwidth is thrown away. Only the steps of
/// `Hpi` that can stop on such data, `chol()` of `var(x)` and of its square root, are run before
/// `kde`'s stop: the rest (the pilot, the functionals over all pairs of rows, the BFGS search)
/// takes seconds and only stops for values that are not finite, which the data cannot give
/// (TECHNICAL.md, "Kernel density").
pub(crate) fn hpi_kde_at_data(x: &Matrix) -> KsResult<(Matrix, Vec<f64>)> {
    if x.ncol > 4 && default_bflag(x.ncol, x.nrow) {
        hpi_sphere(x)?;
        return Err(KsFailure::R(BINNED_D4.into()));
    }
    let h = hpi(x)?;
    let estimate = kde_at_data(x, &h)?;
    Ok((h, estimate))
}

/// `Hpi`'s first steps: `x.star <- pre.sphere(x)`, `S12 <- matrix.sqrt(var(x))` and `Sinv12 <-
/// chol2inv(chol(S12))` (not used by the `dscalar` pilot, but it can stop).
fn hpi_sphere(x: &Matrix) -> KsResult<(Matrix, Matrix)> {
    let x_star = pre_sphere(x)?;
    let s12 = matrix_sqrt(&var(x));
    chol_inv(&s12)?;
    Ok((x_star, s12))
}

/// `ks::Hpi(x, nstage = 1)` (`R/selector.R`, `Hpi`) for 3 to 5 columns, without binning: the
/// plug-in bandwidth matrix.
///
/// 1. `pre.sphere(x)`: `x %*% matrix.sqrt(chol2inv(chol(var(x))))`; `S12 <-
///    matrix.sqrt(var(x))` (and `chol2inv(chol(S12))`, which can stop).
/// 2. The pilot `gdscalar` (`nstage = 1`) on the sphered data, and the sixth- and fourth-order
///    functionals (`psins`, `kfe`).
/// 3. `optim(vech(matrix.sqrt(Hns(x.star))), pi.temp, method = "BFGS")`, `H <- invvech(par)
///    %*% invvech(par)`, back-transformed: `S12 %*% H %*% S12`.
pub(crate) fn hpi(x: &Matrix) -> KsResult<Matrix> {
    let n = x.nrow;
    let d = x.ncol;
    assert!(d == 3 || d == 5, "ks::Hpi is ported for 3 and 5 columns");
    // if (missing(binned)) binned <- default.bflag(d=d,n=n); if (d > 4) binned <- FALSE
    let binned = default_bflag(d, n) && d <= 4;
    // pilot: d==2 & r==0 gives "samse", else "dscalar"; pre = "sphere"
    let (x_star, s12) = hpi_sphere(x)?;

    // if (binned): bin.par <- binning(x=x, bgridsize=bgridsize, H=H.max) is not used by the
    // dscalar pilot, and could only stop (seq()) for bounds that are not finite, where
    // pre.sphere's chol() has stopped already; bin.par.star is binning(x=x.star, H=H.max.star)
    let bin_par_star = if binned {
        let h_max_star = var(&x_star).scale(h_max_factor(d, n));
        let h: Vec<f64> = (0..d).map(|i| h_max_star.get(i, i).sqrt()).collect();
        Some(binning(&x_star, &h, BGRIDSIZE_3D)?)
    } else {
        None
    };

    // g2r4 <- gdscalar(x=x.star, r=r, n=n, d=d, verbose=verbose, nstage=nstage, binned=binned)
    // (nstage = 1 does not bin)
    let g2r4 = gdscalar(&x_star)?;
    // G2r4 <- g2r4^2 * diag(d)
    let g2 = Matrix::identity(d).scale(g2r4 * g2r4);
    // vecPsi2r4 <- kfe(x=x.star, G=G2r4, binned=binned, deriv.order=2*r+4, deriv.vec=TRUE,
    //                  add.index=FALSE, bin.par=bin.par.star)
    let vec_psi4 = match &bin_par_star {
        Some(bin_par) => kfe4_binned(&x_star, &g2, bin_par)?,
        None => kfe4(&x_star, &g2)?,
    };
    // Hstart <- Hns(x=x.star, deriv.order=r)
    let hstart = hns(&x_star);

    #[allow(clippy::cast_precision_loss)] // small counts
    let (nf, df) = (n as f64, d as f64);
    let pi_temp = |vech_h: &[f64]| -> KsResult<f64> {
        // H <- invvech(vechH) %*% invvech(vechH)
        let a = invvech(vech_h);
        let h = matmul(&a, &a);
        // Hinv <- chol2inv(chol(H)): only its failure matters for r = 0
        chol_inv(&h)?;
        // int.var <- 1/(det(H)^(1/2)*n)*nur(r=r, A=Hinv, mu=rep(0,d), Sigma=diag(d))*
        //            2^(-d-r)*pi^(-d/2); nur(r = 0) is 1
        let int_var = 1.0 / (rnum::pow(det(&h), 0.5) * nf)
            * 1.0
            * rnum::pow(2.0, -df)
            * rnum::pow(std::f64::consts::PI, -df / 2.0);
        // pi.val <- int.var + (-1)^r*1/4*vecPsi2r4 %*% (vec(diag(d^r) %x% vec(H) %x% vec(H)))
        let vh = &h.data;
        let mut dot = 0.0;
        let mut c = 0;
        for &hi in vh {
            for &hj in vh {
                // diag(1) %x% vec(H) is 1 * H[i]; then %x% vec(H): (1 * H[i]) * H[j]
                let v = (1.0 * hi) * hj;
                dot += v * vec_psi4[c];
                c += 1;
            }
        }
        Ok(int_var + 0.25 * dot)
    };

    // Hstart <- matrix.sqrt(Hstart); optim(vech(Hstart), pi.temp, method="BFGS")
    let start = vech(&matrix_sqrt(&hstart));
    let result = optim_bfgs(&start, pi_temp, &BfgsControl::default())?;
    let a = invvech(&result.par);
    let h = matmul(&a, &a);
    // H <- S12 %*% H %*% S12 (back-transform)
    Ok(matmul(&matmul(&s12, &h), &s12))
}

/// The factor of `var(x)` in `Hpi`'s `H.max` and `H.max.star`, for `deriv.order = 0`:
/// `(((d+8)^((d+6)/2)*pi^(d/2)*RKr)/(16*(d+2)*n*gamma(d/2+4)))^(2/(d+4))`, with `RKr <-
/// nu(r=0, diag(d))*2^(-d-r)*pi^(-d/2)`. `nu(r = 0, A)` is 1: its loop `for(p in 1:r)` runs over
/// `1:0` but only fills `tr.vec`, and it returns `factorial(0)*2^0*nu.val[1]`.
fn h_max_factor(d: usize, n: usize) -> f64 {
    use std::f64::consts::PI;
    #[allow(clippy::cast_precision_loss)] // small counts
    let (df, nf) = (d as f64, n as f64);
    let rkr = 1.0 * rnum::pow(2.0, -df - 0.0) * rnum::pow(PI, -df / 2.0);
    rnum::pow(
        (rnum::pow(df + 8.0, (df + 6.0) / 2.0) * rnum::pow(PI, df / 2.0) * rkr)
            / (16.0 * (df + 2.0) * nf * gammafn(df / 2.0 + 4.0)),
        2.0 / (df + 4.0),
    )
}

/// `pre.sphere(x)` (`R/prelim.R`): `S <- var(x)`, `Sinv12 <- matrix.sqrt(chol2inv(chol(S)))`,
/// `x %*% Sinv12` (not centred).
fn pre_sphere(x: &Matrix) -> KsResult<Matrix> {
    let s = var(x);
    let sinv12 = matrix_sqrt(&chol_inv(&s)?);
    Ok(matmul(x, &sinv12))
}

/// `Hns(x, deriv.order = 0)` (`R/selector.R`): `(4/(n*(d+2*r+2)))^(2/(d+2*r+4)) * var(x)`.
fn hns(x: &Matrix) -> Matrix {
    #[allow(clippy::cast_precision_loss)] // small counts
    let (n, d) = (x.nrow as f64, x.ncol as f64);
    let c = rnum::pow(4.0 / (n * (d + 2.0)), 2.0 / (d + 4.0));
    var(x).scale(c)
}

/// `vech(x)` (`R/prelim.R`): the lower triangle, column by column.
fn vech(x: &Matrix) -> Vec<f64> {
    let d = x.ncol;
    let mut v = Vec::with_capacity(d * (d + 1) / 2);
    for j in 0..d {
        for i in j..d {
            v.push(x.get(i, j));
        }
    }
    v
}

/// `invvech(x)` (`R/prelim.R`): the symmetric matrix with lower triangle `x`, as
/// `invvechx + t(invvechx) - diag(diag(invvechx))`.
fn invvech(x: &[f64]) -> Matrix {
    // d <- (-1 + sqrt(8*length(x) + 1))/2
    let mut d = 0;
    while d * (d + 1) / 2 < x.len() {
        d += 1;
    }
    let mut m = Matrix::zeros(d, d);
    let mut k = 0;
    for j in 0..d {
        for i in j..d {
            m.set(i, j, x[k]);
            k += 1;
        }
    }
    let t = m.t();
    let mut out = Matrix::zeros(d, d);
    for j in 0..d {
        for i in 0..d {
            let diag = if i == j { m.get(i, j) } else { 0.0 };
            out.set(i, j, (m.get(i, j) + t.get(i, j)) - diag);
        }
    }
    out
}

/// `OF(m)`, the odd factorial `factorial(m)/(2^(m/2)*factorial(m/2))`, for even `m`: exact.
fn odd_factorial(m: u32) -> f64 {
    (1..=m).filter(|k| k % 2 == 1).map(f64::from).product()
}

/// `gdscalar(x, d, r = 0, n, nstage = 1)` (`R/selector.R`): the scalar pilot bandwidth `g` of
/// the fourth-order functional, from the normal-scale sixth-order functional.
fn gdscalar(x: &Matrix) -> KsResult<f64> {
    let d = x.ncol;
    #[allow(clippy::cast_precision_loss)] // small counts
    let (nf, df) = (x.nrow as f64, d as f64);
    let s = var(x);
    let sinv = chol_inv(&s)?;
    // psi2r6.ns <- psins(r=2*r+6, Sigma=S)
    let psi6 = psins(6, &s)?;
    // B3 <- norm(Matrix(psi6, nrow=1) %*% (vec(diag(d)) %*% t(vec(diag(d))) %x% Diagonal(d^4))
    //            %*% Matrix(psi6, ncol=1), type="1")
    let b3 = b3(&psi6, d).abs();
    let two_pi = 2.0 * std::f64::consts::PI;
    // B1 <- 2*(2*pi)^(-d)*OF(2*r+4)*prod(d+2*(0:(r+2)))
    let b1 = 2.0 * rnum::pow(two_pi, -df) * odd_factorial(4) * (df * (df + 2.0) * (df + 4.0));
    // B2 <- -(d+2*r+2)*2^(-d/2-r)*(2*pi)^(-d)*det(S)^(-1/2)*OF(2*r+4)*nu(r=r+2, A=Sinv)
    let b2 = -(df + 2.0)
        * rnum::pow(2.0, -df / 2.0)
        * rnum::pow(two_pi, -df)
        * rnum::pow(det(&s), -0.5)
        * odd_factorial(4)
        * nu2(&sinv);
    // g2r4 <- (2*B1/(-B2 + sqrt(B2^2 + 4*B1*B3)))^(1/(d+2*r+8))*n^(-1/(d+2*r+8))
    let e = 1.0 / (df + 8.0);
    Ok(
        rnum::pow(2.0 * b1 / (-b2 + (b2 * b2 + 4.0 * b1 * b3).sqrt()), e)
            * rnum::pow(nf, -1.0 / (df + 8.0)),
    )
}

/// `B3` of `gdscalar`: `psi' ((vec(I) vec(I)') %x% I_{d^4}) psi`, summed as the Matrix package
/// computes the row times the sparse matrix (column by column, the rows in order), then the
/// dense product with `psi`.
fn b3(psi6: &[f64], d: usize) -> f64 {
    let d4 = d.pow(4);
    let d2 = d * d;
    // vec(diag(d))[a] is 1 where a is a diagonal position
    let on = |a: usize| a.is_multiple_of(d + 1);
    let mut total = 0.0;
    for b in 0..d2 {
        for q in 0..d4 {
            let y = if on(b) {
                let mut s = 0.0;
                for a in (0..d2).filter(|&a| on(a)) {
                    s += psi6[a * d4 + q];
                }
                s
            } else {
                0.0
            };
            total += y * psi6[b * d4 + q];
        }
    }
    total
}

/// `nu(r = 2, A)` (`R/mise.R`): from the eigenvalues `ei` of `A`, the traces `sum(ei^p)`, then
/// Kan's (2008) recursion: `factorial(2) * 2^2 * nu.val[3]`.
fn nu2(a: &Matrix) -> f64 {
    let (ei, _) = sym_eigen(a);
    // tr.vec[p] <- sum(ei^p)
    let tr: Vec<f64> = (1..=2)
        .map(|p| rnum::sum(ei.iter().map(|&e| rnum::pow(e, f64::from(p)))))
        .collect();
    let mut nu_val = vec![1.0];
    for p in 1..=2_usize {
        // a <- sum(tr.vec[1:p]*rev(nu.val))/(2*p)
        let prods = (0..p).map(|i| tr[i] * nu_val[p - 1 - i]);
        #[allow(clippy::cast_precision_loss)]
        let a = rnum::sum(prods) / (2.0 * p as f64);
        nu_val.push(a);
    }
    2.0 * 4.0 * nu_val[2]
}

/// `pinv.all(d, r)` / `perm.rep(d, r)` (`R/prelim.R`): row `i` lists the base-`d` digits of
/// `i - 1`, most significant first (plus 1); `dind` counts each variable in a row.
fn derivative_counts(d: usize, r: usize) -> Vec<Vec<usize>> {
    let total = d.pow(u32::try_from(r).unwrap_or(u32::MAX));
    (0..total)
        .map(|i| {
            let mut counts = vec![0; d];
            let mut rest = i;
            for _ in 0..r {
                counts[rest % d] += 1;
                rest /= d;
            }
            counts
        })
        .collect()
}

/// The Hermite polynomial recursion of `dmvnorm.deriv.unique` and of the exact branch of
/// `dmvnorm.deriv.sum` (`R/normal.R`, Chacon and Duong 2015, Algorithm 3): for the rows of
/// `arg <- x %*% Ginv`, the unique `r`-th order products, and their derivative multi-indices
/// (`udind1`), in the recursion's order.
fn hermite_unique(arg: &Matrix, ginv: &Matrix, r: usize) -> (Matrix, Vec<Vec<i64>>) {
    let n = arg.nrow;
    let d = arg.ncol;
    let mut hmold0 = Matrix {
        nrow: n,
        ncol: 1,
        data: vec![1.0; n],
    };
    let mut hmold1 = arg.clone();
    let mut udind0: Vec<Vec<i64>> = vec![vec![0; d]];
    let mut udind1: Vec<Vec<i64>> = (0..d)
        .map(|i| (0..d).map(|k| i64::from(i == k)).collect())
        .collect();
    for i in 2..=r {
        let ndi1 = hmold1.ncol;
        let mut hmnew_cols: Vec<Vec<f64>> = Vec::new();
        for j in 0..d {
            // nrecj <- choose(d-j+i-1, i-1) (j 1-based)
            let nrecj = choose(d - (j + 1) + i - 1, i - 1);
            let cols: Vec<usize> = (ndi1 - nrecj..ndi1).collect();
            // hmnew.aux <- arg[,j]*hmold1[,Ndi1-(nrecj:1)+1]
            let mut aux: Vec<Vec<f64>> = cols
                .iter()
                .map(|&c| {
                    (0..n)
                        .map(|row| arg.get(row, j) * hmold1.get(row, c))
                        .collect()
                })
                .collect();
            for k in j..d {
                for (ell, &c) in cols.iter().enumerate() {
                    // udind0.aux <- udind1[...]; udind0.aux[,k] <- udind0.aux[,k]-1
                    let mut target = udind1[c].clone();
                    target[k] -= 1;
                    let valid = target.iter().all(|&v| v >= 0);
                    let pos = if valid {
                        udind0.iter().position(|u| *u == target)
                    } else {
                        None
                    };
                    // Ginv[j,k]*matrix(udind1[...,k], byrow)*enlarged.hmold0
                    #[allow(clippy::cast_precision_loss)]
                    let coef = ginv.get(j, k) * udind1[c][k] as f64;
                    for (row, v) in aux[ell].iter_mut().enumerate() {
                        let enlarged = pos.map_or(0.0, |p| hmold0.get(row, p));
                        *v -= coef * enlarged;
                    }
                }
            }
            hmnew_cols.extend(aux);
        }
        hmold0 = hmold1;
        hmold1 = Matrix::from_columns(&hmnew_cols);

        // the unique i-th derivative multi-indices
        let nudind1 = udind1.len();
        let mut udindnew = Vec::new();
        for j in 0..d {
            // Ndj1i <- choose(d+i-1-j, i-1) (j 1-based)
            let ndj1i = choose(d + i - 1 - (j + 1), i - 1);
            for row in &udind1[nudind1 - ndj1i..] {
                let mut u = row.clone();
                u[j] += 1;
                udindnew.push(u);
            }
        }
        udind0 = udind1;
        udind1 = udindnew;
    }
    (hmold1, udind1)
}

fn choose(n: usize, k: usize) -> usize {
    (0..k).fold(1, |acc, i| acc * (n - i) / (i + 1))
}

/// `mvtnorm::dmvnorm(x, mean = 0, sigma)` (mvtnorm 1.4-2, `R/mvnorm.R`) of each row of `x`:
/// `dec <- chol(sigma)`, `rss <- colSums(backsolve(dec, t(x) - mean, transpose = TRUE)^2)`,
/// `exp(-sum(log(diag(dec))) - 0.5 * p * log(2 * pi) - 0.5 * rss)`. When `chol()` fails, the
/// density is 0 (Inf where `x` is the mean), as mvtnorm gives. A single row's `exp` is C's
/// (byte code), a vector's R's ([`rnum::exp`]).
#[allow(clippy::float_cmp, clippy::needless_range_loop)] // mvtnorm's x == mean; R's indices
fn dmvnorm(x: &Matrix, mean: &[f64], sigma: &Matrix) -> Vec<f64> {
    let p = x.ncol;
    let Ok(dec) = chol(sigma) else {
        return (0..x.nrow)
            .map(|row| {
                if (0..p).all(|j| x.get(row, j) == mean[j]) {
                    f64::INFINITY
                } else {
                    0.0
                }
            })
            .collect();
    };
    // t(x) - mean
    let mut centred = Matrix::zeros(p, x.nrow);
    for row in 0..x.nrow {
        for j in 0..p {
            centred.set(j, row, x.get(row, j) - mean[j]);
        }
    }
    let tmp = backsolve_t(&dec, &centred);
    let log_det = rnum::sum((0..p).map(|i| dec.get(i, i).c_log()));
    #[allow(clippy::cast_precision_loss)]
    let c = 0.5 * p as f64 * (2.0 * std::f64::consts::PI).c_log();
    let single = x.nrow == 1;
    (0..x.nrow)
        .map(|col| {
            let rss = rnum::sum(tmp.column(col).iter().map(|&v| v * v));
            let l = -log_det - c - 0.5 * rss;
            if single { l.c_exp() } else { rnum::exp(l) }
        })
        .collect()
}

/// `dmvnorm.deriv(x = rep(0, d), Sigma = sigma, deriv.order = r)` (`type = "unique"`): the
/// whole `d^r` vector of `r`-th derivatives of the normal density at 0, for even `r >= 2`.
fn dmvnorm_deriv_at_zero(sigma: &Matrix, r: usize) -> KsResult<Vec<f64>> {
    let d = sigma.ncol;
    let ginv = chol_inv(sigma)?;
    // arg <- x %*% Ginv, with x a 1 x d row of zeros
    let x = Matrix::zeros(1, d);
    let arg = matmul(&x, &ginv);
    let (hmnew, udind1) = hermite_unique(&arg, &ginv, r);
    // dlabs <- match(dind.base, udind.base): each derivative's unique index
    let dind = derivative_counts(d, r);
    let phi = dmvnorm(&x, &vec![0.0; d], sigma)[0];
    dind.iter()
        .map(|counts| {
            let counts: Vec<i64> = counts
                .iter()
                .map(|&c| i64::try_from(c).unwrap_or(0))
                .collect();
            let label = udind1
                .iter()
                .position(|u| *u == counts)
                .expect("every derivative has a unique index");
            // hmnew[, dlabs] * (-1)^rowSums(dind); then dmvnorm(...) * deriv.vector
            let sign = if r.is_multiple_of(2) { 1.0 } else { -1.0 };
            Ok(phi * (hmnew.get(0, label) * sign))
        })
        .collect()
}

/// `psins(r, Sigma)` (`R/normal.R`): the normal-scale functional, `dmvnorm.deriv(0, 0,
/// deriv.order = r, Sigma = 2 * Sigma)`.
fn psins(r: usize, sigma: &Matrix) -> KsResult<Vec<f64>> {
    dmvnorm_deriv_at_zero(&sigma.scale(2.0), r)
}

/// `kfe(x, G, deriv.order = 4, inc = 1, binned = FALSE, deriv.vec = TRUE, add.index = FALSE)`
/// (`R/kfe.R`), through the exact branch of `dmvnorm.deriv.sum` (`R/normal.R`): the sum of the
/// fourth derivatives of the normal density with variance `G` over the pairs of rows, in R's
/// blocks of pairs, `(2 * result + n * hm0) / n^2`.
fn kfe4(x: &Matrix, sigma: &Matrix) -> KsResult<Vec<f64>> {
    let r = 4;
    let d = x.ncol;
    let n = x.nrow;
    let sigmainv = chol_inv(sigma)?;
    // per <- perm.rep(d=d,r=r); dind: the counts; udind <- unique(dind); dlabs
    let dind = derivative_counts(d, r);
    let mut udind: Vec<Vec<usize>> = Vec::new();
    for row in &dind {
        if !udind.contains(row) {
            udind.push(row.clone());
        }
    }
    let nudind = udind.len();
    let dlabs: Vec<usize> = dind
        .iter()
        .map(|row| udind.iter().position(|u| u == row).unwrap_or(0))
        .collect();
    let mut result = vec![0.0; nudind];

    // ndif <- n*(n-1)/2; max.loop.size <- ceiling(M/nudind); blocks of pairs
    let ndif = n * (n - 1) / 2;
    let max_loop_size = 1_000_000_usize.div_ceil(nudind);
    let nblocks = ndif.div_ceil(max_loop_size);
    // tri.num <- (1:n)*((1:n)-1)/2
    let tri_num: Vec<usize> = (1..=n).map(|i| i * (i - 1) / 2).collect();
    let sign = 1.0; // (-1)^rowSums(udind) for r = 4
    for kk in 0..nblocks {
        let kkm = kk * max_loop_size;
        let b = if kk + 1 < nblocks {
            max_loop_size
        } else {
            ndif - max_loop_size * (nblocks - 1)
        };
        // the pairs of the block: tri.ind <- findInterval(kkm:(kkm+b-1), tri.num);
        // dif.ind.block <- cbind(m - tri.num[tri.ind] + 1, tri.ind + 1)
        let mut difs = Matrix::zeros(b, d);
        let mut tri = 0; // 0-based index of the last tri.num <= m
        for (row, m) in (kkm..kkm + b).enumerate() {
            while tri + 1 < n && tri_num[tri + 1] <= m {
                tri += 1;
            }
            let i1 = m - tri_num[tri];
            let i2 = tri + 1;
            for j in 0..d {
                difs.set(row, j, x.get(i1, j) - x.get(i2, j));
            }
        }
        // arg <- difs.block %*% Sigmainv, then the recursion
        let arg = matmul(&difs, &sigmainv);
        let (hmnew, _) = hermite_unique(&arg, &sigmainv, r);
        // phi <- dmvnorm(difs.block, mean=rep(0,d), sigma=Sigma)
        let phi = dmvnorm(&difs, &vec![0.0; d], sigma);
        // result <- result + drop(colSums(phi*hmnew))
        for (c, res) in result.iter_mut().enumerate() {
            let col = hmnew.column(c);
            *res += rnum::sum(phi.iter().zip(col).map(|(&p, &h)| p * (h * sign)));
        }
    }
    // result <- result[dlabs]; hm0 <- dmvnorm.deriv(x=rep(0,d),Sigma=Sigma,deriv.order=r)
    let hm0 = dmvnorm_deriv_at_zero(sigma, r)?;
    #[allow(clippy::cast_precision_loss)] // small counts
    let nf = n as f64;
    // sumval <- 2*result+n*hm0; sumval/n^2
    Ok(dlabs
        .iter()
        .zip(&hm0)
        .map(|(&l, &h)| (2.0 * result[l] + nf * h) / (nf * nf))
        .collect())
}

/// `ks::kde(x, H, eval.points = x)` (`R/kde.R`), without binning: `kde.points`, the mixture
/// `dmvnorm.mixt(x = eval.points, mus = x, Sigmas = H, props = 1/n)`, its components added in
/// order: `dens <- dens + props[i]*dmvnorm(x=x, mean=mus[i,], sigma=H)`.
///
/// For more than 1000 rows `ks.defaults` bins: with more than 4 columns `kde` stops ("Binned
/// estimation for d>4 not implemented. Set binned=FALSE for exact estimation."), which is
/// R's; with 3 it is the binned estimate interpolated at the data ([`kde_binned_at_data`]).
pub(crate) fn kde_at_data(x: &Matrix, h: &Matrix) -> KsResult<Vec<f64>> {
    let n = x.nrow;
    let d = x.ncol;
    if default_bflag(d, n) {
        if d > 4 {
            return Err(KsFailure::R(BINNED_D4.into()));
        }
        assert!(d == 3, "ks's binned kde is ported for 3 columns");
        return kde_binned_at_data(x, h);
    }
    #[allow(clippy::cast_precision_loss)] // small counts
    let prop = 1.0 / n as f64;
    let mut dens = vec![0.0; n];
    for i in 0..n {
        let mean: Vec<f64> = (0..d).map(|j| x.get(i, j)).collect();
        let phi = dmvnorm(x, &mean, h);
        for (e, p) in dens.iter_mut().zip(phi) {
            *e += prop * p;
        }
    }
    Ok(dens)
}

/// The univariate kernel density estimate `ks::kde(x)` with its defaults (ks 1.15.3,
/// `R/kde.R`): the bandwidth, the grid and the density on it.
#[derive(Debug, Clone, PartialEq)]
pub struct Kde1d {
    /// `fhat$h`: the plug-in bandwidth, `hpi(x)`: KernSmooth's `dpik(x, level = 2, gridsize = 401)`.
    pub h: f64,
    /// `fhat$eval.points`: the 401 grid points, from `min(x) - 3.7 h` to `max(x) + 3.7 h`.
    pub eval_points: Vec<f64>,
    /// `fhat$estimate`: the binned density on the grid.
    pub estimate: Vec<f64>,
}

/// `ks::kde(x)` of a vector, with the defaults (`R/kde.R`): ks bins one-dimensional data of
/// more than one value (`default.bflag`), so this is the binned estimator on the default grid
/// of 401 points (`default.bgridsize(1)`). Of fewer values `kde` stops in the bandwidth.
///
/// 1. `ks.defaults`: weights 1; `truncate.grid` without `xmin` and `xmax` keeps every point.
/// 2. `h <- hpi(x, nstage = 2, binned = TRUE, deriv.order = 0)`, which is KernSmooth's
///    `dpik(x, level = 2, gridsize = 401)`.
/// 3. `kdde.binned(x, h = h, deriv.order = 0, bgridsize = 401, w = w)`: `binning` from
///    `min(x) - 3.7 h` to `max(x) + 3.7 h` (with `h` as `sqrt(diag(as.matrix(h^2)))`), linear
///    binning (`massdist1d`, C), then `kdde.binned.1d`: the normal kernel on `2L - 1` grid
///    offsets, `L = min(ceiling(4 h / delta), M - 1)`, convolved with the counts by
///    `symconv.1d`, through R's `fft()`.
///
/// `symconv.1d` places the counts from `round(N/2) + 1`, `N = 2L - 1`, which R's `round()`
/// takes half to even: for an even `L` that is `L + 1`, not `L`, so the density R returns is
/// shifted one grid point up (`est[i]` is the density at `eval.points[i - 1]`). That is kept.
///
/// # Errors
/// R's message where `kde` stops: [`crate::kernsmooth::dpik`]'s (fewer than two values, more
/// than half the values the same), and `seq()`'s when the grid's ends are not finite (`"'from'
/// must be a finite number"`, `"'to' must be a finite number"`).
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss,
    clippy::cast_sign_loss
)]
pub(crate) fn kde_1d(x: &[f64]) -> Result<Kde1d, String> {
    // ks.defaults: binned <- default.bflag(d = 1, n) = n > 1. For fewer than two values kde
    // would take the exact estimator, but the bandwidth comes first, and dpik stops on them.
    // h <- hpi(x = x1, nstage = 2, binned = default.bflag(d = d, n = n), deriv.order = 0)
    let h = crate::kernsmooth::dpik(x)?;

    // kdde.binned: H <- as.matrix(h^2); binning(x, H = Hd, h = h, bgridsize, supp = 3.7 + max(r))
    // binning: if (!missing(H)) h <- sqrt(diag(H))
    let hb = (h * h).sqrt();
    let supp = 3.7 + 0.0;
    let xmin = x.iter().copied().fold(f64::INFINITY, f64::min);
    let xmax = x.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    // range.x[[i]] <- c(min(x[,i]) - supp*h[i], max(x[,i]) + supp*h[i])
    let lo = xmin - supp * hb;
    let hi = xmax + supp * hb;
    // a <- sapply(range.x, min); b <- sapply(range.x, max); seq(a, b, length = bgridsize)
    // stops on a bound that is not finite (NaN from min() and max() as well)
    if lo.is_nan() || hi.is_nan() || !lo.is_finite() {
        return Err("'from' must be a finite number".to_string());
    }
    if !hi.is_finite() {
        return Err("'to' must be a finite number".to_string());
    }
    let (a, b) = (lo.min(hi), lo.max(hi));
    let m: usize = 401;
    let gpoints = rnum::seq_length_out(a, b, 401);
    // linbin.ks(x, gpoints, w): massdist1d(x, a = gpoints[1], b = gpoints[M], M, w)
    let counts = massdist1d(x, gpoints[0], gpoints[m - 1], m);

    // kdde.binned.1d(h, deriv.order = 0, bin.par)
    // n <- sum(bin.par$counts); a <- min(eval.points); b <- max(eval.points)
    let n = rnum::sum(counts.iter().copied());
    let a = gpoints.iter().copied().fold(f64::INFINITY, f64::min);
    let b = gpoints.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    // delta <- (b-a)/(M-1); L <- min(ceiling((4+r)*h/delta), M-1); N <- 2*L-1
    let delta = (b - a) / (m - 1) as f64;
    let l = ((4.0 + 0.0) * h / delta).ceil().min((m - 1) as f64);
    // grid1 <- seq(-(L-1), L-1), which is -(L-1):(L-1) (descending, 1:-1, for L = 0)
    let (from, to) = (-(l - 1.0), l - 1.0);
    let steps = (to - from).abs() as i64;
    let step = if from <= to { 1.0 } else { -1.0 };
    // keval <- dnorm.deriv(x = delta*grid1, mu = 0, sigma = h, deriv.order = 0)/n, where
    // dnorm.deriv of order 0 is (-1)^0 * phi * 1 / h^0 = phi
    let keval: Vec<f64> = (0..=steps)
        .map(|i| dnorm(delta * (from + step * i as f64), 0.0, h) / n)
        .collect();
    let estimate = symconv_1d(&keval, &counts);
    Ok(Kde1d {
        h,
        eval_points: gpoints,
        estimate,
    })
}

/// ks's `massdist1d` (`src/ks.c`): linear binning of `x` on `m` grid points from `a` to `b`,
/// with weights 1. A point between the grid's ends gives `1 - fx` to the grid point below it
/// and `fx` to the one above; points within one bin outside the grid give their share to the
/// end point; points further out are dropped.
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss,
    clippy::cast_sign_loss
)]
fn massdist1d(x: &[f64], a: f64, b: f64, m: usize) -> Vec<f64> {
    let ixmax = m as i64 - 2;
    // xdelta1 = (b1[0] - a1[0]) / (MM1 - 1)
    let xdelta = (b - a) / (m - 1) as f64;
    let mut est = vec![0.0; m];
    for &xi in x {
        if xi.is_finite() {
            // xpos1 = (x1[i] - a1[0]) / xdelta1; ix1 = floor(xpos1); fx1 = xpos1 - ix1
            let xpos = (xi - a) / xdelta;
            let ix = xpos.floor() as i64;
            let fx = xpos - ix as f64;
            // wi = weight[i] = 1
            if (0..=ixmax).contains(&ix) {
                est[ix as usize] += 1.0 * (1.0 - fx);
                est[ix as usize + 1] += 1.0 * fx;
            } else if ix == -1 {
                est[0] += 1.0 * fx;
            } else if ix == ixmax + 1 {
                est[ix as usize] += 1.0 * (1.0 - fx);
            }
        }
    }
    est
}

/// ks's `symconv.1d(keval, gcounts)` (`R/binning.R`): the discrete convolution of the kernel
/// values with the grid counts by R's `fft()`, zero-padded to a power of two `P >= M + N`.
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss,
    clippy::cast_sign_loss
)]
fn symconv_1d(keval: &[f64], gcounts: &[f64]) -> Vec<f64> {
    let m = gcounts.len();
    let nk = keval.len();
    // L <- round(length(keval)/2)+1: half to even
    let l = rnum::round(nk as f64 / 2.0, 0.0) + 1.0;
    let lu = l as usize;
    // P <- 2^(ceiling(log2(M + N)))
    let p = rnum::pow(2.0, ((m + nk) as f64).c_log2().ceil());
    let pu = p as usize;
    // keval.zeropad[1:N] <- keval; gcounts.zeropad[L:(L+M-1)] <- gcounts
    let mut kz = vec![0.0; pu];
    kz[..nk].copy_from_slice(keval);
    let mut gz = vec![0.0; pu];
    gz[lu - 1..lu - 1 + m].copy_from_slice(gcounts);
    // K <- fft(keval.zeropad); C <- fft(gcounts.zeropad)
    let kf = fft_real(&kz);
    let cf = fft_real(&gz);
    // Re(fft(K*C, inverse=TRUE)/P)[N:(N+M-1)]: the real part of z / (P + 0i) is Re(z) / P
    let mut conv = complex_mul(&kf, &cf);
    fft_pow2(&mut conv, true);
    (nk - 1..nk - 1 + m).map(|j| conv[2 * j] / p).collect()
}

/// `default.bgridsize(3)` (`R/binning.R`): the binning grid of `Hpi` and `kde` for 3 columns,
/// 31 points a dimension (`ks.defaults` gives `kde` this too: `bgridsize` and `gridsize` are
/// missing, so `bgridsize <- default.bgridsize(d)`).
const BGRIDSIZE_3D: usize = 31;

/// `seq(a, b, length = m)` of `binning`, with `seq()`'s stops for bounds that are not finite
/// (NaN from `min()` and `max()` as well).
fn grid_seq(lo: f64, hi: f64, m: usize) -> KsResult<Vec<f64>> {
    if lo.is_nan() || hi.is_nan() || !lo.is_finite() {
        return Err(KsFailure::R("'from' must be a finite number".into()));
    }
    if !hi.is_finite() {
        return Err(KsFailure::R("'to' must be a finite number".into()));
    }
    // a <- sapply(range.x, min); b <- sapply(range.x, max)
    let (a, b) = (lo.min(hi), lo.max(hi));
    let m = u32::try_from(m).expect("small grids");
    Ok(rnum::seq_length_out(a, b, m))
}

/// The linear binning of 3 columns: `bin.par`'s `counts` (an `M1 x M2 x M3` array, the first
/// index fastest, as R stores it) and `eval.points`.
#[derive(Debug, Clone, PartialEq)]
struct BinPar3 {
    counts: Vec<f64>,
    eval_points: [Vec<f64>; 3],
}

/// `binning(x, H, bgridsize = rep(m, 3))` (`R/binning.R`) of 3 columns, with `h <-
/// sqrt(diag(H))` given as `h`, `supp = 3.7` and weights 1: the grid from `min(x[,i]) -
/// supp*h[i]` to `max(x[,i]) + supp*h[i]` in each dimension, and `linbin3D.ks`, ks's
/// `massdist3d` (`src/ks.c`).
fn binning(x: &Matrix, h: &[f64], m: usize) -> KsResult<BinPar3> {
    assert_eq!(x.ncol, 3, "binning is ported for 3 columns");
    let supp = 3.7;
    let mut eval_points: [Vec<f64>; 3] = Default::default();
    for (i, points) in eval_points.iter_mut().enumerate() {
        let col = x.column(i);
        // min() and max() of a column: NaN if any value is NaN
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for &v in col {
            if v.is_nan() {
                (lo, hi) = (f64::NAN, f64::NAN);
                break;
            }
            lo = lo.min(v);
            hi = hi.max(v);
        }
        // range.x[[i]] <- c(min(x[,i]) - supp*h[i], max(x[,i]) + supp*h[i])
        *points = grid_seq(lo - supp * h[i], hi + supp * h[i], m)?;
    }
    let counts = massdist3d(x, &eval_points);
    Ok(BinPar3 {
        counts,
        eval_points,
    })
}

/// The grid positions of `massdist3d` and `interp3d` (`src/ks.c`): `xpos = (x - a) / xdelta`,
/// `ix = floor(xpos)` (C's conversion to `int`) and `fx = xpos - ix`.
#[allow(clippy::cast_possible_truncation)] // C's (int) of floor()
fn grid_pos(x: f64, a: f64, xdelta: f64) -> (i64, f64) {
    let xpos = (x - a) / xdelta;
    let ix = xpos.floor() as i64;
    #[allow(clippy::cast_precision_loss)]
    let fx = xpos - ix as f64;
    (ix, fx)
}

/// The first and last points of each dimension of the grid, its size and `xdelta = (b - a) /
/// (M - 1)`.
#[allow(clippy::cast_precision_loss)] // small grids
fn grid_frame(gpoints: &[Vec<f64>; 3]) -> ([f64; 3], [usize; 3], [f64; 3]) {
    let a = [gpoints[0][0], gpoints[1][0], gpoints[2][0]];
    let mm = [gpoints[0].len(), gpoints[1].len(), gpoints[2].len()];
    let xdelta = [0, 1, 2].map(|i| (gpoints[i][mm[i] - 1] - a[i]) / (mm[i] - 1) as f64);
    (a, mm, xdelta)
}

/// Where `massdist3d` and `interp3d` place a point in one dimension: in the grid's interior
/// (`ixmin <= ix <= ixmax`, both neighbours), on its last point (`ix == ixmax + 1`, that one
/// only), or nowhere (outside: no `ix == -1` case in 3 dimensions, unlike `massdist1d`).
#[derive(Clone, Copy, PartialEq)]
enum Side {
    Inside,
    Last,
    Out,
}

fn side(ix: i64, m: usize) -> Side {
    #[allow(clippy::cast_possible_wrap)] // small grids
    let ixmax = m as i64 - 2;
    if (0..=ixmax).contains(&ix) {
        Side::Inside
    } else if ix == ixmax + 1 {
        Side::Last
    } else {
        Side::Out
    }
}

/// ks's `massdist3d` (`src/ks.c`) with weights 1: each point with three finite coordinates
/// gives `wi*(1-fx1)*(1-fx2)*(1-fx3)` (and so on) to the 8 corners of its cell, or to the
/// corners that exist when it lies on the grid's last point in a dimension; points outside
/// are dropped. The products in C's order, left to right.
#[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)] // indices checked by side()
fn massdist3d(x: &Matrix, gpoints: &[Vec<f64>; 3]) -> Vec<f64> {
    let (a, mm, xdelta) = grid_frame(gpoints);
    let mut est = vec![0.0; mm[0] * mm[1] * mm[2]];
    let wi = 1.0;
    for row in 0..x.nrow {
        let xi = [x.get(row, 0), x.get(row, 1), x.get(row, 2)];
        if !xi.iter().all(|v| v.is_finite()) {
            continue;
        }
        let pos = [0, 1, 2].map(|k| grid_pos(xi[k], a[k], xdelta[k]));
        let sides = [0, 1, 2].map(|k| side(pos[k].0, mm[k]));
        if sides.contains(&Side::Out) {
            continue;
        }
        let (ix1, ix2, ix3) = (pos[0].0 as usize, pos[1].0 as usize, pos[2].0 as usize);
        let (fx1, fx2, fx3) = (pos[0].1, pos[1].1, pos[2].1);
        let at = |i1: usize, i2: usize, i3: usize| i3 * mm[0] * mm[1] + i2 * mm[0] + i1;
        // the corners in C's order; a corner one past the last point is not reached
        let inside = sides.map(|s| s == Side::Inside);
        est[at(ix1, ix2, ix3)] += wi * (1.0 - fx1) * (1.0 - fx2) * (1.0 - fx3);
        if inside[0] {
            est[at(ix1 + 1, ix2, ix3)] += wi * fx1 * (1.0 - fx2) * (1.0 - fx3);
        }
        if inside[1] {
            est[at(ix1, ix2 + 1, ix3)] += wi * (1.0 - fx1) * fx2 * (1.0 - fx3);
        }
        if inside[0] && inside[1] {
            est[at(ix1 + 1, ix2 + 1, ix3)] += wi * fx1 * fx2 * (1.0 - fx3);
        }
        if inside[2] {
            est[at(ix1, ix2, ix3 + 1)] += wi * (1.0 - fx1) * (1.0 - fx2) * fx3;
        }
        if inside[0] && inside[2] {
            est[at(ix1 + 1, ix2, ix3 + 1)] += wi * fx1 * (1.0 - fx2) * fx3;
        }
        if inside[1] && inside[2] {
            est[at(ix1, ix2 + 1, ix3 + 1)] += wi * (1.0 - fx1) * fx2 * fx3;
        }
        if inside[0] && inside[1] && inside[2] {
            est[at(ix1 + 1, ix2 + 1, ix3 + 1)] += wi * fx1 * fx2 * fx3;
        }
    }
    est
}

/// ks's `interp3d` (`src/ks.c`), which `predict.kde` calls through `grid.interp` and
/// `grid.interp.3d` (`R/kde.R`) on the uniform grid of `binning` (`seq(..., length = m)`,
/// whose differences `all.equal` finds equal): the trilinear interpolation of `fun` at each row
/// of `x`, the 8 terms (or those of the corners that exist on the grid's last point) added
/// left to right; 0 outside the grid and for coordinates that are not finite.
#[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)] // indices checked by side()
fn interp3d(x: &Matrix, gpoints: &[Vec<f64>; 3], fun: &[f64]) -> Vec<f64> {
    let (a, mm, xdelta) = grid_frame(gpoints);
    (0..x.nrow)
        .map(|row| {
            let xi = [x.get(row, 0), x.get(row, 1), x.get(row, 2)];
            if !xi.iter().all(|v| v.is_finite()) {
                return 0.0;
            }
            let pos = [0, 1, 2].map(|k| grid_pos(xi[k], a[k], xdelta[k]));
            let sides = [0, 1, 2].map(|k| side(pos[k].0, mm[k]));
            if sides.contains(&Side::Out) {
                return 0.0;
            }
            let (ix1, ix2, ix3) = (pos[0].0 as usize, pos[1].0 as usize, pos[2].0 as usize);
            let (fx1, fx2, fx3) = (pos[0].1, pos[1].1, pos[2].1);
            let f = |i1: usize, i2: usize, i3: usize| fun[i3 * mm[0] * mm[1] + i2 * mm[0] + i1];
            let inside = sides.map(|s| s == Side::Inside);
            // est[i] = fun[...]*(1-fx1)*(1-fx2)*(1-fx3) + ..., the terms of C's expression
            let mut est = f(ix1, ix2, ix3) * (1.0 - fx1) * (1.0 - fx2) * (1.0 - fx3);
            if inside[0] {
                est += f(ix1 + 1, ix2, ix3) * fx1 * (1.0 - fx2) * (1.0 - fx3);
            }
            if inside[1] {
                est += f(ix1, ix2 + 1, ix3) * (1.0 - fx1) * fx2 * (1.0 - fx3);
            }
            if inside[0] && inside[1] {
                est += f(ix1 + 1, ix2 + 1, ix3) * fx1 * fx2 * (1.0 - fx3);
            }
            if inside[2] {
                est += f(ix1, ix2, ix3 + 1) * (1.0 - fx1) * (1.0 - fx2) * fx3;
            }
            if inside[0] && inside[2] {
                est += f(ix1 + 1, ix2, ix3 + 1) * fx1 * (1.0 - fx2) * fx3;
            }
            if inside[1] && inside[2] {
                est += f(ix1, ix2 + 1, ix3 + 1) * (1.0 - fx1) * fx2 * fx3;
            }
            if inside[0] && inside[1] && inside[2] {
                est += f(ix1 + 1, ix2 + 1, ix3 + 1) * fx1 * fx2 * fx3;
            }
            est
        })
        .collect()
}

/// The unique derivatives of order `r` in the order `dmvnorm.deriv(..., deriv.vec = FALSE)`
/// gives them (`unique(ind.mat)`, `ind.mat` built by `Ksum`: the first index slowest), and for
/// each of the `d^r` derivatives its position in that list (`which.mat`).
fn minimal_derivatives(d: usize, r: usize) -> (Vec<Vec<usize>>, Vec<usize>) {
    let mut minimal: Vec<Vec<usize>> = Vec::new();
    let mut rep = Vec::new();
    for counts in derivative_counts(d, r) {
        let s = minimal
            .iter()
            .position(|m| *m == counts)
            .unwrap_or_else(|| {
                minimal.push(counts);
                minimal.len() - 1
            });
        rep.push(s);
    }
    (minimal, rep)
}

/// `dmvnorm.deriv(x, mu = 0, Sigma, deriv.order = r, deriv.vec = FALSE)` (`R/normal.R`, with
/// `dmvnorm.deriv.unique`) for `r = 0` or an even `r`: one column per unique derivative
/// ([`minimal_derivatives`]), `phi * (hmnew[, label] * (-1)^r)`. `Ginv <-
/// chol2inv(chol(Sigma))` comes first and can stop, for `r = 0` as well.
fn dmvnorm_deriv_minimal(x: &Matrix, sigma: &Matrix, r: usize) -> KsResult<Vec<Vec<f64>>> {
    let d = x.ncol;
    let ginv = chol_inv(sigma)?;
    // phi <- dmvnorm(x, mean = rep(0, d), sigma = Sigma)
    let zero = vec![0.0; d];
    if r == 0 {
        return Ok(vec![dmvnorm(x, &zero, sigma)]);
    }
    assert!(r.is_multiple_of(2), "even derivatives only");
    // arg <- x %*% Ginv, then the recursion
    let arg = matmul(x, &ginv);
    let (hmnew, udind1) = hermite_unique(&arg, &ginv, r);
    let phi = dmvnorm(x, &zero, sigma);
    let (minimal, _) = minimal_derivatives(d, r);
    Ok(minimal
        .iter()
        .map(|counts| {
            let counts: Vec<i64> = counts
                .iter()
                .map(|&c| i64::try_from(c).unwrap_or(0))
                .collect();
            let label = udind1
                .iter()
                .position(|u| *u == counts)
                .expect("every derivative has a unique index");
            // deriv.vector <- hmnew[,dlabs] * (-1)^rowSums(dind), which is 1 for an even r
            (0..x.nrow)
                .map(|i| phi[i] * (hmnew.get(i, label) * 1.0))
                .collect()
        })
        .collect())
}

/// `kdde.binned.nd(H, deriv.order = r, bin.par)` (`R/kdde.R`) of 3 columns: the binned
/// estimate on the grid of each unique derivative of order `r` (one for `r = 0`), in the order
/// of [`minimal_derivatives`].
///
/// 1. `n <- sum(bin.par$counts)`; `delta <- (b-a)/(M-1)`; `lambda <-
///    max(sqrt(abs(svd(H)$d)))`; `L <- pmin(ceiling((4+r)*lambda/delta), M-1)`; `N <- 2*L-1`.
///    The singular values of the symmetric positive definite `H` are its eigenvalues
///    ([`sym_eigen`], not LAPACK's: only `ceiling()` of them is used).
/// 2. `xgrid <- expand.grid(delta[1]*grid1, delta[2]*grid2, delta[3]*grid3)`, `gridk <-
///    seq(-(L[k]-1), L[k]-1)`, in blocks of `block.indices(1, nrow(xgrid), ...)`: `1e6` rows
///    for `r = 0`, `1e5` for `d^r < 3^7`, `1e4` otherwise.
/// 3. Per block, `keval <- dmvnorm.deriv(xgrid[block,], 0, H, r, deriv.vec = FALSE)/n`; per
///    unique derivative, `symconv.nd(array(keval[,s], dim = N), bin.par$counts)`, added to the
///    sum over the blocks. With more than one block, `array()` recycles the block's values to
///    `prod(N)`, as R does.
///
/// R warns when `min(L) <= 1` ("Binning grid may be too coarse for current (small) bandwidth
/// ..."); the warning is not reproduced, the estimate is.
#[allow(
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss
)]
fn kdde_binned_nd(h: &Matrix, r: usize, bin_par: &BinPar3) -> KsResult<Vec<Vec<f64>>> {
    let d = 3;
    let n = rnum::sum(bin_par.counts.iter().copied());
    // a <- sapply(eval.points, min); b <- sapply(eval.points, max); M; delta <- (b-a)/(M-1)
    let mm: [usize; 3] = [0, 1, 2].map(|i| bin_par.eval_points[i].len());
    let delta: [f64; 3] = [0, 1, 2].map(|i| {
        let p = &bin_par.eval_points[i];
        let a = p.iter().copied().fold(f64::INFINITY, f64::min);
        let b = p.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        (b - a) / (mm[i] - 1) as f64
    });
    // lambda <- max(sqrt(abs(svd(H)$d)))
    let (ei, _) = sym_eigen(h);
    let lambda = ei
        .iter()
        .map(|e| e.abs().sqrt())
        .fold(f64::NEG_INFINITY, f64::max);
    // L <- pmin(ceiling((4+r)*lambda/delta), M-1); seq(-(L-1), L-1) stops on NaN
    let mut l = [0_usize; 3];
    for i in 0..d {
        let li = ((4.0 + r as f64) * lambda / delta[i]).ceil();
        if li.is_nan() {
            return Err(KsFailure::R("'from' must be a finite number".into()));
        }
        // lambda > 0 for the positive definite H of Hpi and kde, so L >= 1 (the max() only
        // keeps 2L - 1 an index)
        l[i] = li.min((mm[i] - 1) as f64).max(1.0) as usize;
    }
    let nn: [usize; 3] = l.map(|li| 2 * li - 1);
    let ngrid = nn[0] * nn[1] * nn[2];
    // xgrid: expand.grid, the first column fastest; gridk[j] = -(L-1) + j
    let coord = |k: usize, j: usize| delta[k] * (j as f64 - (l[k] as f64 - 1.0));

    // block.indices(1, nrow(xgrid), d, r, diff = FALSE, block.limit): npergroup = block.limit
    let block_limit: usize = if r == 0 {
        1_000_000
    } else if d.pow(u32::try_from(r).unwrap_or(u32::MAX)) >= 3_usize.pow(7) {
        10_000
    } else {
        100_000
    };
    let nderiv = if r == 0 {
        1
    } else {
        minimal_derivatives(d, r).0.len()
    };
    let mut est_list = vec![vec![0.0; bin_par.counts.len()]; nderiv];
    let mut start = 0;
    while start < ngrid {
        let end = (start + block_limit).min(ngrid);
        let mut xblock = Matrix::zeros(end - start, d);
        for (row, q) in (start..end).enumerate() {
            let js = [q % nn[0], (q / nn[0]) % nn[1], q / (nn[0] * nn[1])];
            for (k, &jk) in js.iter().enumerate() {
                xblock.set(row, k, coord(k, jk));
            }
        }
        // keval <- dmvnorm.deriv(...)$deriv/n
        let keval = dmvnorm_deriv_minimal(&xblock, h, r)?;
        for (s, col) in keval.iter().enumerate() {
            // kevals <- array(keval[,s], dim=N): recycled to prod(N)
            let kevals: Vec<f64> = (0..ngrid).map(|q| col[q % col.len()] / n).collect();
            let est_temp = symconv_nd(&kevals, nn, &bin_par.counts, mm);
            // est.list[[j]] <- est.list[[j]] + est[[j]]
            for (e, t) in est_list[s].iter_mut().zip(est_temp) {
                *e += t;
            }
        }
        start = end;
    }
    Ok(est_list)
}

/// ks's `symconv.nd(keval, gcounts, d = 3)` (`R/binning.R`): the discrete convolution of the
/// kernel values (an `N1 x N2 x N3` array) with the grid counts (`M1 x M2 x M3`) by R's
/// `fft()` of arrays zero-padded to `P = 2^ceiling(log2(M + N))` in each dimension, the counts
/// placed from `L <- round(dim(keval)/2)+1` (R's `round()`, half to even, as in
/// [`symconv_1d`]), and `Re(fft(K*C, inverse=TRUE)/prod(P))[N:(N+M-1), ...]`.
#[allow(
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss
)]
fn symconv_nd(keval: &[f64], nn: [usize; 3], gcounts: &[f64], mm: [usize; 3]) -> Vec<f64> {
    // L <- round(dim(keval)/2)+1
    let l: [usize; 3] = nn.map(|n| (rnum::round(n as f64 / 2.0, 0.0) + 1.0) as usize);
    // P <- 2^(ceiling(log2(M + N)))
    let pf: [f64; 3] = [0, 1, 2].map(|i| rnum::pow(2.0, ((mm[i] + nn[i]) as f64).c_log2().ceil()));
    let p: [usize; 3] = pf.map(|v| v as usize);
    let total = p[0] * p[1] * p[2];
    let at = |i: usize, j: usize, k: usize| i + p[0] * (j + p[1] * k);
    // keval.zeropad[1:N[1], 1:N[2], 1:N[3]] <- keval (complex: imaginary parts 0)
    let mut kz = vec![0.0; 2 * total];
    for k in 0..nn[2] {
        for j in 0..nn[1] {
            for i in 0..nn[0] {
                kz[2 * at(i, j, k)] = keval[i + nn[0] * (j + nn[1] * k)];
            }
        }
    }
    // gcounts.zeropad[L[1]:(L[1]+M[1]-1), ...] <- gcounts
    let mut gz = vec![0.0; 2 * total];
    for k in 0..mm[2] {
        for j in 0..mm[1] {
            for i in 0..mm[0] {
                gz[2 * at(l[0] - 1 + i, l[1] - 1 + j, l[2] - 1 + k)] =
                    gcounts[i + mm[0] * (j + mm[1] * k)];
            }
        }
    }
    // K <- fft(keval.zeropad); C <- fft(gcounts.zeropad)
    fft_array(&mut kz, &p, false);
    fft_array(&mut gz, &p, false);
    // Re(fft(K*C, inverse=TRUE)/prod(P)): the real part of z / (prod(P) + 0i) is Re(z) /
    // prod(P), a power of two (prod() is exact)
    let mut conv = complex_mul(&kz, &gz);
    fft_array(&mut conv, &p, true);
    let prod_p = pf[0] * pf[1] * pf[2];
    let mut out = Vec::with_capacity(mm[0] * mm[1] * mm[2]);
    for k in 0..mm[2] {
        for j in 0..mm[1] {
            for i in 0..mm[0] {
                out.push(conv[2 * at(nn[0] - 1 + i, nn[1] - 1 + j, nn[2] - 1 + k)] / prod_p);
            }
        }
    }
    out
}

/// `kfe(x, G, deriv.order = 4, binned = TRUE, bin.par, deriv.vec = TRUE, add.index = FALSE)`
/// (`R/kfe.R`), through the binned branch of `dmvnorm.deriv.sum` (`R/normal.R`): `est <-
/// kdde.binned(x, bin.par, H = Sigma, deriv.order = 4)$estimate` ([`kdde_binned_nd`]: one
/// estimate per unique derivative, repeated for each of the `d^4`), `sumval[j] <-
/// sum(bin.par$counts * n * est[[j]])` with `n <- nrow(x)`, then `sumval/n^2`.
fn kfe4_binned(x: &Matrix, sigma: &Matrix, bin_par: &BinPar3) -> KsResult<Vec<f64>> {
    let r = 4;
    let est = kdde_binned_nd(sigma, r, bin_par)?;
    #[allow(clippy::cast_precision_loss)] // small counts
    let nf = x.nrow as f64;
    let sums: Vec<f64> = est
        .iter()
        .map(|e| rnum::sum(bin_par.counts.iter().zip(e).map(|(&c, &v)| c * nf * v)))
        .collect();
    let (_, rep) = minimal_derivatives(x.ncol, r);
    Ok(rep.iter().map(|&s| sums[s] / (nf * nf)).collect())
}

/// `ks::kde(x, H, eval.points = x)` (`R/kde.R`) for more than 1000 rows of 3 columns, binned:
/// `truncate.grid` without `xmin` and `xmax` keeps every row; `kdde.binned(x, H, bgridsize =
/// rep(31, 3), deriv.order = 0)`: `binning(x, H = diag(diag(H)), supp = 3.7)` (`h <-
/// sqrt(diag(H))`) and [`kdde_binned_nd`]; then `predict(fhat, x = eval.points)`, the
/// trilinear interpolation on the grid ([`interp3d`]).
fn kde_binned_at_data(x: &Matrix, h: &Matrix) -> KsResult<Vec<f64>> {
    // Hd <- diag(diag(H)); binning(..., H = Hd): h <- sqrt(diag(H))
    let hd: Vec<f64> = (0..x.ncol).map(|i| h.get(i, i).sqrt()).collect();
    let bin_par = binning(x, &hd, BGRIDSIZE_3D)?;
    let mut est = kdde_binned_nd(h, 0, &bin_par)?;
    // fhat$estimate <- fhat.grid$estimate[[1]]; predict(fhat, x = eval.points)
    Ok(interp3d(x, &bin_par.eval_points, &est.swap_remove(0)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::float_cmp)]

    #[test]
    fn symconv_1d_shifts_the_density_for_an_even_l() {
        // One count at the third of five grid points. N = 3 kernel values (L = 2): R's
        // round(3/2) is 2, the counts start at L + 1, and the peak comes out one point up.
        let counts = [0.0, 0.0, 1.0, 0.0, 0.0];
        let est = super::symconv_1d(&[0.25, 0.5, 0.25], &counts);
        let want = [0.0, 0.0, 0.25, 0.5, 0.25];
        assert!(
            est.iter().zip(&want).all(|(a, b)| (a - b).abs() < 1e-15),
            "{est:?}"
        );
        // N = 5 (L = 3): round(5/2) is 2, the counts start at L, and the density is centred
        let est = super::symconv_1d(&[0.125, 0.25, 0.5, 0.25, 0.125], &counts);
        let want = [0.125, 0.25, 0.5, 0.25, 0.125];
        assert!(
            est.iter().zip(&want).all(|(a, b)| (a - b).abs() < 1e-15),
            "{est:?}"
        );
    }

    use super::*;

    #[test]
    fn vech_and_invvech_round_trip() {
        let v = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
        let m = invvech(&v);
        assert_eq!(m.data, [1.0, 2.0, 3.0, 2.0, 4.0, 5.0, 3.0, 5.0, 6.0]);
        assert_eq!(vech(&m), v);
    }

    #[test]
    fn odd_factorial_is_r_s() {
        // OF(4) = 4!/(2^2 2!) = 3, OF(6) = 15
        assert_eq!(odd_factorial(4), 3.0);
        assert_eq!(odd_factorial(6), 15.0);
    }

    #[test]
    fn derivative_counts_follow_perm_rep() {
        // d = 2, r = 2: (1,1), (1,2), (2,1), (2,2)
        assert_eq!(
            derivative_counts(2, 2),
            [vec![2, 0], vec![1, 1], vec![1, 1], vec![0, 2]]
        );
    }

    #[test]
    fn fourth_derivative_of_the_standard_normal_at_zero() {
        // d^4/dx^4 phi(0) = 3 phi(0) for one variable; in d = 3 dimensions with identity
        // variance, the (1,1,1,1) derivative is 3 (2 pi)^(-3/2) and (1,1,2,2) is (2 pi)^(-3/2)
        let v = dmvnorm_deriv_at_zero(&Matrix::identity(3), 4).unwrap();
        let phi0 = (2.0 * std::f64::consts::PI).c_pow(-1.5);
        assert!((v[0] - 3.0 * phi0).abs() < 1e-15);
        // index of (1,1,2,2): digits (0,0,1,1) in base 3 = 0*27 + 0*9 + 1*3 + 1 = 4
        assert!((v[4] - phi0).abs() < 1e-15);
        // (1,1,1,2): an odd power of one variable, 0
        assert_eq!(v[1], 0.0);
    }

    #[test]
    fn kde_stops_where_ks_bins() {
        let x = Matrix::zeros(1001, 5);
        assert_eq!(
            kde_at_data(&x, &Matrix::identity(5)),
            Err(KsFailure::R(BINNED_D4.into()))
        );
        // Hpi's chol() of var(x) stops first for constant columns
        assert_eq!(
            hpi_kde_at_data(&x),
            Err(KsFailure::R(
                "the leading minor of order 1 is not positive".into()
            ))
        );
        let mut x = x;
        for (k, v) in x.data.iter_mut().enumerate() {
            #[allow(clippy::cast_precision_loss)]
            let k = k as f64;
            *v = (k * 0.618_033_988_75).fract() + (k * 0.1).c_sin();
        }
        assert_eq!(hpi_kde_at_data(&x), Err(KsFailure::R(BINNED_D4.into())));
    }

    #[test]
    fn h_max_factor_is_r_s() {
        // R: d <- 3; n <- 1100; RKr <- ks:::nu(r=0, diag(d))*2^(-d)*pi^(-d/2);
        // (((d+8)^((d+6)/2)*pi^(d/2)*RKr)/(16*(d+2)*n*gamma(d/2+4)))^(2/(d+4))
        assert_eq!(h_max_factor(3, 1100), 0.150_347_590_907_570_33);
    }

    /// The grid 0, 1, 2 in each of 3 dimensions.
    fn grid012() -> [Vec<f64>; 3] {
        [
            vec![0.0, 1.0, 2.0],
            vec![0.0, 1.0, 2.0],
            vec![0.0, 1.0, 2.0],
        ]
    }

    fn rows(r: &[[f64; 3]]) -> Matrix {
        let cols: Vec<Vec<f64>> = (0..3).map(|j| r.iter().map(|p| p[j]).collect()).collect();
        Matrix::from_columns(&cols)
    }

    #[test]
    fn massdist3d_bins_by_hand() {
        let at = |i: usize, j: usize, k: usize| i + 3 * j + 9 * k;
        let x = rows(&[
            // interior: ix = (0, 0, 1), fx = (1/4, 1/2, 0)
            [0.25, 0.5, 1.0],
            // on the last point of the first dimension: only the corners at ix1 = 2
            [2.0, 0.5, 0.5],
            // on the grid's last corner: all of it there
            [2.0, 2.0, 2.0],
            // below the grid (ix1 = -1): dropped, no ix == -1 case in 3 dimensions
            [-0.1, 1.0, 1.0],
            // not finite: dropped
            [f64::NAN, 1.0, 1.0],
        ]);
        let est = massdist3d(&x, &grid012());
        let mut want = vec![0.0; 27];
        // (1-1/4)(1-1/2)(1-0) = 3/8 at (0,0,1), 1/8 at (1,0,1), 3/8 at (0,1,1), 1/8 at (1,1,1),
        // and fx3 = 0 at k = 2
        want[at(0, 0, 1)] += 0.375;
        want[at(1, 0, 1)] += 0.125;
        want[at(0, 1, 1)] += 0.375;
        want[at(1, 1, 1)] += 0.125;
        for (j, k) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
            want[at(2, j, k)] += 0.25;
        }
        want[at(2, 2, 2)] += 1.0;
        assert_eq!(est, want);
    }

    #[test]
    fn interp3d_interpolates_by_hand() {
        // f(i, j, k) = i + 10 j + 100 k, which trilinear interpolation reproduces
        #[allow(clippy::cast_precision_loss)]
        let fun: Vec<f64> = (0..27)
            .map(|q| (q % 3) as f64 + 10.0 * ((q / 3) % 3) as f64 + 100.0 * (q / 9) as f64)
            .collect();
        let x = rows(&[
            [0.25, 0.5, 1.0],
            [2.0, 0.5, 0.5],
            [2.0, 2.0, 2.0],
            [-0.1, 1.0, 1.0],
            [1.0, f64::INFINITY, 1.0],
        ]);
        let est = interp3d(&x, &grid012(), &fun);
        assert_eq!(est, [105.25, 57.0, 222.0, 0.0, 0.0]);
    }

    #[test]
    fn symconv_nd_shifts_the_density_for_an_even_l() {
        // One count at the centre of a 5 x 5 x 5 grid, the kernel the outer product of k
        let conv = |k: &[f64]| {
            let n = k.len();
            let mut keval = Vec::new();
            for c in k {
                for b in k {
                    for a in k {
                        keval.push(a * b * c);
                    }
                }
            }
            let mut counts = vec![0.0; 125];
            counts[2 + 5 * 2 + 25 * 2] = 1.0;
            symconv_nd(&keval, [n; 3], &counts, [5; 3])
        };
        let peak = |est: &[f64]| {
            let m = est.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let q = est.iter().position(|&v| (v - m).abs() < 1e-15).unwrap();
            (q % 5, (q / 5) % 5, q / 25)
        };
        // N = 3 (L = 2): round(3/2) is 2, the counts start at L + 1, the peak one point up in
        // each dimension
        assert_eq!(peak(&conv(&[0.25, 0.5, 0.25])), (3, 3, 3));
        // N = 5 (L = 3): round(5/2) is 2, the density centred
        assert_eq!(peak(&conv(&[0.125, 0.25, 0.5, 0.25, 0.125])), (2, 2, 2));
    }

    #[test]
    fn minimal_derivatives_in_ksum_order() {
        let (minimal, rep) = minimal_derivatives(3, 4);
        // choose(3 + 4 - 1, 4) unique fourth derivatives, by first appearance
        assert_eq!(minimal.len(), 15);
        assert_eq!(
            minimal[..4],
            [vec![4, 0, 0], vec![3, 1, 0], vec![3, 0, 1], vec![2, 2, 0]]
        );
        assert_eq!(rep.len(), 81);
        // (1,1,2,1) is (3,1,0), as (1,1,1,2)
        assert_eq!(rep[3], 1);
        assert_eq!(rep[80], 14);
        assert_eq!(minimal[14], vec![0, 0, 4]);
    }
}
