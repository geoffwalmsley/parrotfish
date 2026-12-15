//! The plug-in bandwidth of the R package KernSmooth (2.23-26, the version in the R reference
//! image) that ks's univariate `kde` and `hpi` call: `dpik` ([`dpik`]), Wand and Jones' direct
//! plug-in selector for a normal kernel, with its binned functional estimates `bkfe`
//! ([`bkfe`]) and linear binning `linbin` ([`linbin`], Fortran).
//!
//! Only the path `ks::hpi(x)` takes is ported: `dpik(x, level = 2L, gridsize = 401L)` with
//! its other defaults (`scalest = "minim"`, `kernel = "normal"`, `canonical = FALSE`,
//! `range.x = range(x)`, `truncate = TRUE`), and `bkfe` of binned counts (`binned = TRUE`).
//! The functions follow KernSmooth's R code (`R/all.R`) and Fortran (`src/linbin.f`) line by
//! line, with their names, and R's arithmetic: `fft()` is R's ([`crate::rstats::fft`]), so the
//! functional estimates are R's to the last bit where the maths library rounds as glibc's.

use crate::rnum::CMath;
use std::f64::consts::PI;

use crate::rlinalg::{Matrix, var};
use crate::rnum;
use crate::rstats::fft::{complex_mul, fft_pow2, fft_real};
use crate::rstats::normal::dnorm;
use crate::rstats::quantile::quantile7;

/// `linbin(X, gpoints, truncate)` (`src/linbin.f`): the linear binning counts of `x` on the
/// `m` equally spaced grid points from `a` to `b`. With `truncate` (`trun = 1`) the points
/// outside the grid are dropped, and so is a point whose position is the last grid point
/// exactly (`li >= M`), as in the Fortran.
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss,
    clippy::cast_sign_loss // li >= 1 where it indexes
)]
pub(crate) fn linbin(x: &[f64], a: f64, b: f64, m: usize, truncate: bool) -> Vec<f64> {
    // do i=1,M: gcnts(i) = dble(0)
    let mut gcnts = vec![0.0_f64; m];
    // delta = (b-a)/(M-1)
    let delta = (b - a) / (m - 1) as f64;
    let mm = m as i64;
    for &xi in x {
        // lxi = ((X(i)-a)/delta) + 1; li = int(lxi), towards zero; rem = lxi - li
        let lxi = ((xi - a) / delta) + 1.0;
        let li = lxi as i64;
        let rem = lxi - li as f64;
        if li >= 1 && li < mm {
            let l = (li - 1) as usize;
            gcnts[l] += 1.0 - rem;
            gcnts[l + 1] += rem;
        }
        if li < 1 && !truncate {
            gcnts[0] += 1.0;
        }
        if li >= mm && !truncate {
            gcnts[m - 1] += 1.0;
        }
    }
    gcnts
}

/// `bkfe(x = gcounts, drv, bandwidth, range.x = c(a, b), binned = TRUE)`: the binned kernel
/// estimate of the density functional of order `drv`, `psi_drv`, from the grid counts.
///
/// # Errors
/// R's message where `bkfe` stops: a bandwidth that is not positive (`"'bandwidth' must be
/// strictly positive"`), or NaN (`if (NA)`: `"missing value where TRUE/FALSE needed"`).
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss,
    clippy::cast_sign_loss
)]
pub(crate) fn bkfe(
    gcounts: &[f64],
    drv: u32,
    bandwidth: f64,
    a: f64,
    b: f64,
) -> Result<f64, String> {
    // if (!missing(bandwidth) && bandwidth <= 0) stop(...)
    if bandwidth.is_nan() {
        return Err("missing value where TRUE/FALSE needed".to_string());
    }
    if bandwidth <= 0.0 {
        return Err("'bandwidth' must be strictly positive".to_string());
    }
    let h = bandwidth;
    // binned: gcounts <- x; M <- length(gcounts)
    let m = gcounts.len();
    // n <- sum(gcounts); delta <- (b-a)/(M-1)
    let n = rnum::sum(gcounts.iter().copied());
    let delta = (b - a) / (m - 1) as f64;

    // Obtain kernel weights
    // tau <- 4 + drv; L <- min(floor(tau*h/delta), M)
    let tau = 4.0 + f64::from(drv);
    let l = (tau * h / delta).floor().min(m as f64);
    // (R warns when L == 0: "Binning grid too coarse for current (small) bandwidth")
    let lu = l as usize;
    // lvec <- 0L:L; arg <- lvec*delta/h
    let arg: Vec<f64> = (0..=lu).map(|i| i as f64 * delta / h).collect();
    // kappam <- dnorm(arg)/(h^(drv+1))
    let hp = rnum::pow(h, f64::from(drv) + 1.0);
    let mut kappam: Vec<f64> = arg.iter().map(|&t| dnorm(t, 0.0, 1.0) / hp).collect();
    // hmold0 <- 1; hmold1 <- arg; hmnew <- 1; for (i in 2L:drv) the Hermite recurrence
    // hmnew <- arg*hmold1 - (i-1)*hmold0 (drv >= 2 on this path)
    let mut hmold0 = vec![1.0_f64; arg.len()];
    let mut hmold1 = arg.clone();
    let mut hmnew = vec![1.0_f64; arg.len()];
    if drv >= 2 {
        for i in 2..=drv {
            let im1 = f64::from(i - 1);
            for k in 0..arg.len() {
                hmnew[k] = arg[k] * hmold1[k] - im1 * hmold0[k];
            }
            hmold0 = hmold1;
            hmold1 = hmnew.clone();
        }
    }
    // kappam <- hmnew * kappam
    for (k, v) in kappam.iter_mut().enumerate() {
        *v *= hmnew[k]; // hmnew * kappam: the product is the same either way
    }

    // Now combine weights and counts to obtain estimate; we need P >= 2L+1L, M: L <= M.
    // P <- 2^(ceiling(log(M+L+1L)/log(2)))
    let p_exp = ((m as f64 + l + 1.0).c_log() / 2.0_f64.c_log()).ceil();
    let p = rnum::pow(2.0, p_exp);
    let pu = p as usize;
    // kappam <- c(kappam, rep(0, P-2L*L-1L), rev(kappam[-1L]))
    let mut kz = kappam.clone();
    kz.resize(pu - lu, 0.0);
    kz.extend(kappam[1..].iter().rev());
    // Gcounts <- c(gcounts, rep(0, P-M))
    let mut gz = gcounts.to_vec();
    gz.resize(pu, 0.0);
    // kappam <- fft(kappam); Gcounts <- fft(Gcounts)
    let kf = fft_real(&kz);
    let gf = fft_real(&gz);
    // sum(gcounts * (Re(fft(kappam*Gcounts, TRUE))/P)[1L:M] )/(n^2)
    let mut conv = complex_mul(&kf, &gf);
    fft_pow2(&mut conv, true);
    let s = rnum::sum((0..m).map(|i| gcounts[i] * (conv[2 * i] / p)));
    Ok(s / (n * n))
}

/// `dpik(x, level = 2L, gridsize = 401L)`, the defaults otherwise: the direct plug-in
/// bandwidth of a normal kernel density estimate of `x` (`R/all.R`).
///
/// # Errors
/// R's message where `dpik` stops: no value (`seq()`: `"'from' must be a finite number"`); a
/// single value (`var()` is NA, so `if (scalest == 0)` stops: `"missing value where
/// TRUE/FALSE needed"`); the scale estimate is zero (more than half the values the same:
/// `"scale estimate is zero for input data"`); or where [`bkfe`] does.
#[allow(clippy::cast_precision_loss)]
pub(crate) fn dpik(x: &[f64]) -> Result<f64, String> {
    // level = 2L, kernel = "normal": del0 <- 1/((4*pi)^(1/10))
    let del0 = 1.0 / rnum::pow(4.0 * PI, 1.0 / 10.0);
    // n <- length(x); M <- gridsize; a <- range.x[1L]; b <- range.x[2L]
    let n = x.len() as f64;
    let m: usize = 401;
    let a = x.iter().copied().fold(f64::INFINITY, f64::min);
    let b = x.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    // gpoints <- seq(a, b, length.out = M) stops on a range that is not finite: no value
    // (range(numeric(0)) is c(Inf, -Inf)). With finite values a and b are finite.
    if !a.is_finite() {
        return Err("'from' must be a finite number".to_string());
    }
    // (gcounts of x itself are computed, then replaced below: no effect)

    // scalest = "minim": min((quantile(x, 3/4)-quantile(x, 1/4))/1.349, sqrt(var(x)))
    let q = quantile7(x, &[3.0 / 4.0]);
    let q1 = quantile7(x, &[1.0 / 4.0]);
    let sd = var(&Matrix::from_columns(&[x.to_vec()])).get(0, 0).sqrt();
    let iqr = (q[0] - q1[0]) / 1.349;
    // R's min() is NA if either is NA (var() of one value), where f64::min would drop it
    let scalest = if iqr.is_nan() || sd.is_nan() {
        f64::NAN
    } else {
        iqr.min(sd)
    };
    // if (scalest == 0) stop(...): if (NA) stops first
    if scalest.is_nan() {
        return Err("missing value where TRUE/FALSE needed".to_string());
    }
    if scalest == 0.0 {
        return Err("scale estimate is zero for input data".to_string());
    }

    // Replace input data by standardised data for numerical stability
    // sx <- (x-mean(x))/scalest; sa <- (a-mean(x))/scalest; sb <- (b-mean(x))/scalest
    let mean = rnum::mean(x);
    let sx: Vec<f64> = x.iter().map(|&v| (v - mean) / scalest).collect();
    let sa = (a - mean) / scalest;
    let sb = (b - mean) / scalest;
    // gpoints <- seq(sa, sb, length.out = M): its ends are sa and sb exactly
    // gcounts <- linbin(sx, gpoints, truncate)
    let gcounts = linbin(&sx, sa, sb, m, true);

    // level == 2L
    // alpha <- (2*(sqrt(2))^9/(7*n))^(1/9): bandwidth for psi_6
    let alpha = rnum::pow(2.0 * rnum::pow(2.0_f64.sqrt(), 9.0) / (7.0 * n), 1.0 / 9.0);
    let psi6hat = bkfe(&gcounts, 6, alpha, sa, sb)?;
    // alpha <- (-3*sqrt(2/pi)/(psi6hat*n))^(1/7): bandwidth for psi_4
    let alpha = rnum::pow(-3.0 * (2.0 / PI).sqrt() / (psi6hat * n), 1.0 / 7.0);
    let psi4hat = bkfe(&gcounts, 4, alpha, sa, sb)?;

    // scalest * del0 * (1/(psi4hat*n))^(1/5)
    Ok(scalest * del0 * rnum::pow(1.0 / (psi4hat * n), 1.0 / 5.0))
}

#[cfg(test)]
#[allow(clippy::float_cmp)]
mod tests {
    use super::*;

    #[test]
    fn linbin_splits_each_point_between_its_grid_points() {
        // grid 0, 1, 2, 3: 0.25 gives 0.75 and 0.25; 2 gives 1 to the third point
        let g = linbin(&[0.25, 2.0], 0.0, 3.0, 4, true);
        assert_eq!(g, vec![0.75, 0.25, 1.0, 0.0]);
    }

    #[test]
    fn linbin_drops_the_last_grid_point_when_truncating() {
        // li = M for x = b: dropped with truncate, given to the last point without
        assert_eq!(
            linbin(&[0.0, 3.0], 0.0, 3.0, 4, true),
            vec![1.0, 0.0, 0.0, 0.0]
        );
        assert_eq!(
            linbin(&[0.0, 3.0], 0.0, 3.0, 4, false),
            vec![1.0, 0.0, 0.0, 1.0]
        );
        assert_eq!(
            linbin(&[-1.0, 0.5], 0.0, 3.0, 4, false),
            vec![1.5, 0.5, 0.0, 0.0]
        );
    }

    #[test]
    fn dpik_stops_on_a_zero_scale() {
        // more than half the values the same: the interquartile range is 0
        assert_eq!(
            dpik(&[1.0, 1.0, 1.0, 1.0, 2.0]),
            Err("scale estimate is zero for input data".to_string())
        );
    }

    #[test]
    fn dpik_stops_on_one_value_or_none() {
        // R: var() of one value is NA, and min(0, NA) is NA; range() of none is c(Inf, -Inf)
        assert_eq!(
            dpik(&[5.0]),
            Err("missing value where TRUE/FALSE needed".to_string())
        );
        assert_eq!(dpik(&[]), Err("'from' must be a finite number".to_string()));
    }

    #[test]
    fn bkfe_stops_on_a_bandwidth_that_is_not_positive() {
        let g = [0.0, 1.0, 1.0, 0.0];
        assert_eq!(
            bkfe(&g, 4, 0.0, 0.0, 1.0),
            Err("'bandwidth' must be strictly positive".to_string())
        );
        assert_eq!(
            bkfe(&g, 4, f64::NAN, 0.0, 1.0),
            Err("missing value where TRUE/FALSE needed".to_string())
        );
    }
}
