//! The kernel density of the R package ks (1.15.3, the version in the R reference image) that
//! TropFishR's bootstrap summary calls (`bootKde`, `R/lfqBoot_internal.R`): the plug-in
//! bandwidth matrix `Hpi(x, nstage = 1)` ([`hpi`]) and the density at the data,
//! `kde(x, H, eval.points = x)` ([`kde_at_data`]).
//!
//! Only the path `bootKde` takes is ported: 3 to 5 parameters (TropFishR's `Linf`, `K` and
//! `t_anchor`, and `C` and `ts` when seasonalised), no derivatives (`deriv.order = 0`), and the
//! exact estimators. With these, `Hpi` pre-spheres the data (`pre = "sphere"`), takes the
//! scalar pilot `"dscalar"` (Chacon and Duong 2010) for the fourth-order density derivative
//! functional, and minimises the plug-in estimate of the AMISE with `optim(method = "BFGS")`
//! ([`crate::roptim::optim_bfgs`]). `ks` bins the data instead for more than 1000 rows of 2 to
//! 4 columns (`default.bflag`): that is not ported (`Error::BinnedKdeNotPorted`).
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
use crate::roptim::{BfgsControl, optim_bfgs};
use crate::rstats::fft::{complex_mul, fft_pow2, fft_real};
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
    assert!((3..=5).contains(&d), "ks::Hpi is ported for 3 to 5 columns");
    // if (missing(binned)) binned <- default.bflag(d=d,n=n); if (d > 4) binned <- FALSE
    if default_bflag(d, n) && d <= 4 {
        return Err(KsFailure::NotPorted(Error::BinnedKdeNotPorted {
            nresamp: n,
            d,
        }));
    }
    // pilot: d==2 & r==0 gives "samse", else "dscalar"; pre = "sphere"
    let (x_star, s12) = hpi_sphere(x)?;

    // g2r4 <- gdscalar(x=x.star, r=r, n=n, d=d, verbose=verbose, nstage=nstage, binned=binned)
    let g2r4 = gdscalar(&x_star)?;
    // G2r4 <- g2r4^2 * diag(d)
    let g2 = Matrix::identity(d).scale(g2r4 * g2r4);
    // vecPsi2r4 <- kfe(x=x.star, G=G2r4, binned=binned, deriv.order=2*r+4, deriv.vec=TRUE, ...)
    let vec_psi4 = kfe4(&x_star, &g2)?;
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
    let log_det = rnum::sum((0..p).map(|i| dec.get(i, i).ln()));
    #[allow(clippy::cast_precision_loss)]
    let c = 0.5 * p as f64 * (2.0 * std::f64::consts::PI).ln();
    let single = x.nrow == 1;
    (0..x.nrow)
        .map(|col| {
            let rss = rnum::sum(tmp.column(col).iter().map(|&v| v * v));
            let l = -log_det - c - 0.5 * rss;
            if single { l.exp() } else { rnum::exp(l) }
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
/// R's; with fewer it is not ported.
pub(crate) fn kde_at_data(x: &Matrix, h: &Matrix) -> KsResult<Vec<f64>> {
    let n = x.nrow;
    let d = x.ncol;
    if default_bflag(d, n) {
        if d > 4 {
            return Err(KsFailure::R(BINNED_D4.into()));
        }
        return Err(KsFailure::NotPorted(Error::BinnedKdeNotPorted {
            nresamp: n,
            d,
        }));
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
    let p = rnum::pow(2.0, ((m + nk) as f64).log2().ceil());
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
        let phi0 = (2.0 * std::f64::consts::PI).powf(-1.5);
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
            *v = (k * 0.618_033_988_75).fract() + (k * 0.1).sin();
        }
        assert_eq!(hpi_kde_at_data(&x), Err(KsFailure::R(BINNED_D4.into())));
        let x = Matrix::zeros(1001, 3);
        assert!(matches!(
            hpi(&x),
            Err(KsFailure::NotPorted(Error::BinnedKdeNotPorted {
                nresamp: 1001,
                d: 3
            }))
        ));
    }
}
