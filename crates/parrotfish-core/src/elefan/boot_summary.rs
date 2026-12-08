//! `bootSummary`: the summary `ELEFAN_GA_boot` returns besides the fits of its resamples
//! (TropFishR's `R/lfqBoot_internal.R`, lines 95-177 at the pinned commit, with its helpers
//! `bootKde`, lines 37-63, `unwrapCircular` and `unwrapTimes`, lines 73-92).
//!
//! The most likely estimates (`maxDen`, the resample where the multivariate kernel density of
//! the estimates is highest), the medians and univariate confidence intervals (`median`,
//! `CI`), and the multivariate confidence intervals (`multiCI`, the range of the resamples
//! whose density is above its `(100 - CI)/100` quantile). The density is `ks::kde` with the
//! plug-in bandwidth `ks::Hpi(x, nstage = 1)` (ks 1.15.3, ported in the private `ks` module). It draws no random
//! numbers.

use crate::elefan::{ElefanGaBoot, GrowthParams};
use crate::error::{Error, Result};
use crate::ks::{KsFailure, hpi_kde_at_data};
use crate::rlinalg::Matrix;
use crate::rnum;
use crate::rstats::quantile::{median, quantile7};

/// The arguments of `bootSummary(res, CI, agemax)`, with `ELEFAN_GA_boot`'s defaults.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BootSummaryOptions {
    /// `CI`: the confidence level of the intervals, in percent. Default 95.
    pub ci: f64,
    /// `agemax`: the maximum age the derived `agemax` takes, as `ELEFAN_GA_boot`'s `agemax`
    /// argument; `None` (R's `NULL`, the default) computes it from `K` (and `Linf`).
    pub agemax: Option<f64>,
}

impl Default for BootSummaryOptions {
    fn default() -> Self {
        Self {
            ci: 95.0,
            agemax: None,
        }
    }
}

/// The kernel density of the estimates: `ks::Hpi`'s bandwidth matrix and `ks::kde`'s density
/// at each resample.
#[derive(Debug, Clone, PartialEq)]
pub struct BootDensity {
    /// The bandwidth matrix `H`, `d` by `d` stored by column (`d` = the number of parameters,
    /// [`BootSummary::parameters`]).
    pub h: Vec<f64>,
    /// `fhat$estimate`: the density at each resample, in the order of the resamples.
    pub estimate: Vec<f64>,
    /// The resample with the highest density (`which.max`, from 0): `maxDen`.
    pub max_index: usize,
    /// Whether each resample is in the multivariate confidence region: its density is above
    /// `quantile(estimate, (100 - CI)/100)`.
    pub in_ci: Vec<bool>,
}

/// What `bootSummary` returns besides `bootRaw` and `seed`: `Rn_max` rounded, and the
/// estimates and confidence intervals of the parameters and of `phiL` and `agemax`.
///
/// Each vector has one value per name in [`BootSummary::names`]: the parameters (`Linf`, `K`,
/// `t_anchor`, and `C` and `ts` when seasonalised), then `phiL` and `agemax`. NaN is R's `NA`.
#[derive(Debug, Clone, PartialEq)]
pub struct BootSummary {
    /// The names of the values: the parameters, `phiL`, `agemax`.
    pub names: Vec<&'static str>,
    /// `Rn_max`: each resample's score, rounded to 3 decimals (R's `round()`).
    pub rn_max: Vec<f64>,
    /// `maxDen`: the estimates of the resample with the highest density, `t_anchor` and `ts`
    /// in `[0, 1)`; NaN when the density could not be estimated.
    pub max_den: Vec<f64>,
    /// `median`: the medians over the resamples, `t_anchor` and `ts` in `[0, 1)`.
    pub median: Vec<f64>,
    /// `CI["lo", ]`: the lower limits of the univariate confidence intervals (`quantile()`).
    pub ci_lo: Vec<f64>,
    /// `CI["up", ]`: the upper limits.
    pub ci_up: Vec<f64>,
    /// `multiCI["lo", ]`: the smallest value in the multivariate confidence region; NaN when
    /// the density could not be estimated.
    pub multi_ci_lo: Vec<f64>,
    /// `multiCI["up", ]`: the largest.
    pub multi_ci_up: Vec<f64>,
    /// The kernel density, when it could be estimated.
    pub density: Option<BootDensity>,
    /// R's warning when the density could not be estimated (`maxDen` and `multiCI` are then
    /// NaN), word for word.
    pub warning: Option<String>,
}

impl BootSummary {
    /// The number of parameters (without `phiL` and `agemax`).
    #[must_use]
    pub fn parameters(&self) -> usize {
        self.names.len() - 2
    }
}

impl ElefanGaBoot {
    /// `bootSummary(res, CI, agemax)` of the fits: [`boot_summary`] of their estimates and
    /// scores. `agemax` is `ELEFAN_GA_boot`'s argument (`ElefanGaBootOptions::ga.agemax`).
    ///
    /// # Errors
    /// [`boot_summary`]'s.
    pub fn summary(&self, options: &BootSummaryOptions) -> Result<BootSummary> {
        let pars: Vec<GrowthParams> = self.fits.iter().map(|f| f.par).collect();
        let rn_max: Vec<f64> = self.fits.iter().map(|f| f.rn_max).collect();
        boot_summary(&pars, &rn_max, self.seasonalised, options)
    }
}

/// The parameters' names and values, as the columns of `bootRaw` without `phiL` and `agemax`.
fn columns(pars: &[GrowthParams], seasonalised: bool) -> Vec<(&'static str, Vec<f64>)> {
    let col = |f: fn(&GrowthParams) -> f64| pars.iter().map(f).collect::<Vec<f64>>();
    let mut cols = vec![
        ("Linf", col(|p| p.linf)),
        ("K", col(|p| p.k)),
        ("t_anchor", col(|p| p.t_anchor)),
    ];
    if seasonalised {
        cols.push(("C", col(|p| p.c)));
        cols.push(("ts", col(|p| p.ts)));
    }
    cols
}

/// TropFishR's `bootSummary(res, CI, agemax)` (`R/lfqBoot_internal.R`, lines 95-177) on the
/// estimates and scores of the resamples.
///
/// 1. `x`: the estimates without `phiL` and `agemax`, `t_anchor` and `ts` unwrapped
///    ([`unwrap_circular`]).
/// 2. `bootKde(x)`: stops, which `bootSummary` turns into a warning ([`BootSummary::warning`])
///    and NA for `maxDen` and `multiCI`, for no more resamples than parameters, a parameter
///    with the same value in every resample, or an error of `ks` (the message passed on).
///    Otherwise `ks::Hpi(x, nstage = 1)` and `ks::kde(x, H, eval.points = x)`.
/// 3. `median` and `CI`: `median()` and `quantile()` (type 7) of each parameter, at `(100 -
///    CI)/2/100` and `1 - (100 - CI)/2/100`.
/// 4. `maxDen`: the resample at `which.max` of the density; `multiCI`: the range of the
///    resamples whose density is above its `(100 - CI)/100` quantile.
/// 5. `t_anchor` and `ts` of `maxDen` and `median` back to `[0, 1)` (`%% 1`); `phiL` and
///    `agemax` of `maxDen` from its `Linf` and `K`; their medians, quantiles and ranges over
///    the resamples (`log10(K) + 2 * log10(Linf)`, `ceiling(-log(0.05) / K)` or `agemax`).
/// 6. `Rn_max` rounded to 3 decimals.
///
/// # Errors
/// [`Error::NoResamples`] for no resamples (R stops: "undefined columns selected");
/// [`Error::InvalidCi`] for `CI` outside `[0, 100]` or NaN; [`Error::BinnedKdeNotPorted`] for
/// more than 1000
/// resamples without seasonality, where `ks` bins.
///
/// # Panics
/// If `rn_max` and `pars` differ in length.
pub fn boot_summary(
    pars: &[GrowthParams],
    rn_max: &[f64],
    seasonalised: bool,
    options: &BootSummaryOptions,
) -> Result<BootSummary> {
    assert_eq!(pars.len(), rn_max.len(), "one score per resample");
    if pars.is_empty() {
        return Err(Error::NoResamples);
    }
    let ci = options.ci;
    if !(0.0..=100.0).contains(&ci) {
        return Err(Error::InvalidCi(ci));
    }
    let n = pars.len();
    // x <- bootRaw[,!(names(bootRaw) %in% c("phiL", "agemax")), drop = FALSE]
    let mut x = columns(pars, seasonalised);
    // x <- unwrapTimes(x)
    for (name, values) in &mut x {
        if *name == "t_anchor" || *name == "ts" {
            *values = unwrap_circular(values);
        }
    }
    let d = x.len();

    // fhat <- tryCatch(bootKde(x), error = function(e){ warning(...); NULL })
    let (density, warning) = match boot_kde(&x) {
        Ok(mut density) => {
            // inCI <- fhat$estimate > quantile(fhat$estimate, probs = (100-CI)/100)
            let q = quantile7(&density.estimate, &[(100.0 - ci) / 100.0])[0];
            density.in_ci = density.estimate.iter().map(|&e| e > q).collect();
            (Some(density), None)
        }
        Err(KsFailure::R(message)) => (
            None,
            Some(format!(
                "{message} The fits of the resamples are returned (bootRaw, seed, Rn_max) with the medians and univariate confidence intervals (median, CI); maxDen and multiCI are NA."
            )),
        ),
        Err(KsFailure::NotPorted(e)) => return Err(e),
    };

    // medians <- apply(x, 2, median, na.rm = TRUE)
    let mut medians: Vec<f64> = x.iter().map(|(_, v)| median(&na_rm(v))).collect();
    // tmp <- (100-CI)/2/100
    // limCIuni <- apply(x, 2, quantile, na.rm = TRUE, probs = c(tmp, 1-tmp))
    let tmp = (100.0 - ci) / 2.0 / 100.0;
    let probs = [tmp, 1.0 - tmp];
    let lim_ci_uni: Vec<Vec<f64>> = x
        .iter()
        .map(|(_, v)| quantile7(&na_rm(v), &probs))
        .collect();

    let (mut max_dens, lim_ci) = if let Some(density) = &density {
        // maxDens <- unlist(fhat$eval.points[which.max(fhat$estimate),])
        let max_dens: Vec<f64> = x.iter().map(|(_, v)| v[density.max_index]).collect();
        // limCI <- apply(x[inCI,, drop = FALSE], 2, range)
        let lim_ci: Vec<[f64; 2]> = x.iter().map(|(_, v)| range_in(v, &density.in_ci)).collect();
        (max_dens, lim_ci)
    } else {
        (vec![f64::NAN; d], vec![[f64::NAN; 2]; d])
    };

    // times of the year of the point estimates back to [0, 1)
    for (i, (name, _)) in x.iter().enumerate() {
        if *name == "t_anchor" || *name == "ts" {
            max_dens[i] = mod_one(max_dens[i]);
            medians[i] = mod_one(medians[i]);
        }
    }
    let col = |name: &str| &x.iter().find(|(n, _)| *n == name).expect("Linf and K").1;
    let (linf, k) = (col("Linf"), col("K"));
    let (max_linf, max_k) = (max_dens[0], max_dens[1]);
    // maxDens <- c(maxDens, phiL = phiL(maxDens), agemax = tmax(maxDens))
    max_dens.push(max_k.log10() + 2.0 * max_linf.log10());
    max_dens.push(options.agemax.unwrap_or_else(|| {
        // ceiling((1/-p[["K"]]) * log(1-((p[["Linf"]]*0.95)/p[["Linf"]])))
        ((1.0 / -max_k) * (1.0 - ((max_linf * 0.95) / max_linf)).ln()).ceil()
    }));

    // derived <- data.frame(phiL = log10(x$K) + 2 * log10(x$Linf),
    //   agemax = if(is.null(agemax)) ceiling(-log(0.05) / x$K) else rep(agemax, nrow(x)))
    let phi_l: Vec<f64> = k
        .iter()
        .zip(linf)
        .map(|(&k, &l)| k.log10() + 2.0 * l.log10())
        .collect();
    let agemax: Vec<f64> = match options.agemax {
        Some(a) => vec![a; n],
        None => {
            let minus_log = -(0.05_f64.ln());
            k.iter().map(|&k| (minus_log / k).ceil()).collect()
        }
    };
    let mut lim_ci_uni = lim_ci_uni;
    let mut lim_ci = lim_ci;
    for derived in [&phi_l, &agemax] {
        medians.push(median(&na_rm(derived)));
        lim_ci_uni.push(quantile7(&na_rm(derived), &probs));
        lim_ci.push(match &density {
            Some(density) => range_in(derived, &density.in_ci),
            None => [f64::NAN; 2],
        });
    }

    let mut names: Vec<&'static str> = x.iter().map(|(n, _)| *n).collect();
    names.extend(["phiL", "agemax"]);
    Ok(BootSummary {
        names,
        rn_max: rn_max.iter().map(|&r| rnum::round(r, 3.0)).collect(),
        max_den: max_dens,
        median: medians,
        ci_lo: lim_ci_uni.iter().map(|q| q[0]).collect(),
        ci_up: lim_ci_uni.iter().map(|q| q[1]).collect(),
        multi_ci_lo: lim_ci.iter().map(|r| r[0]).collect(),
        multi_ci_up: lim_ci.iter().map(|r| r[1]).collect(),
        density,
        warning,
    })
}

/// `v[!is.na(v)]`: `na.rm = TRUE` of `median()` and `quantile()`, which drop NA and NaN.
fn na_rm(v: &[f64]) -> Vec<f64> {
    v.iter().copied().filter(|x| !x.is_nan()).collect()
}

/// `range(v[in_ci])`: the smallest and largest value; `c(Inf, -Inf)` for none (R warns).
fn range_in(v: &[f64], in_ci: &[bool]) -> [f64; 2] {
    let mut lo = f64::INFINITY;
    let mut up = f64::NEG_INFINITY;
    for (&x, _) in v.iter().zip(in_ci).filter(|(_, inside)| **inside) {
        lo = lo.min(x);
        up = up.max(x);
    }
    [lo, up]
}

/// `bootKde(x)` (`R/lfqBoot_internal.R`, lines 37-63): the checks R makes before the kernel
/// density, then `ks::Hpi(x, nstage = 1)` and `ks::kde(x, H, eval.points = x)`. Its stops
/// (`KsFailure::R`) carry R's message.
fn boot_kde(x: &[(&'static str, Vec<f64>)]) -> std::result::Result<BootDensity, KsFailure> {
    let d = x.len();
    let n = x[0].1.len();
    let pars = x.iter().map(|(n, _)| *n).collect::<Vec<_>>().join(", ");
    let msg0 = "The bootstrap results cannot be summarised: ";
    if n <= d {
        return Err(KsFailure::R(format!(
            "{msg0}the kernel density of the {d} parameters ({pars}) requires more resamples than parameters, but there are only {n} resamples. Increase 'nresamp' (several hundred resamples are recommended for reliable confidence intervals)."
        )));
    }
    // const <- names(x)[vapply(x, function(v) length(unique(v)) < 2, logical(1))]
    // (unique() compares exactly, and NaN with NaN as the same value)
    let constant: Vec<&str> = x
        .iter()
        .filter(|(_, v)| {
            #[allow(clippy::float_cmp)]
            v.iter()
                .all(|&a| a == v[0] || (a.is_nan() && v[0].is_nan()))
        })
        .map(|(n, _)| *n)
        .collect();
    if !constant.is_empty() {
        return Err(KsFailure::R(format!(
            "{msg0}the parameter(s) {} have the same value in all resamples, so that their kernel density cannot be estimated. Check the search range (low_par and up_par).",
            constant.join(", ")
        )));
    }
    let m = Matrix::from_columns(&x.iter().map(|(_, v)| v.clone()).collect::<Vec<_>>());
    let (h, estimate) = hpi_kde_at_data(&m).map_err(|e| match e {
        KsFailure::R(message) => KsFailure::R(format!(
            "{msg0}the kernel density of the {d} parameters ({pars}) could not be estimated from {n} resamples ({message}). This happens with few resamples or strongly correlated estimates; increase 'nresamp' (several hundred resamples are recommended)."
        )),
        other => other,
    })?;
    // which.max: the first largest
    let mut max_index = 0;
    for (i, &e) in estimate.iter().enumerate() {
        if e > estimate[max_index] {
            max_index = i;
        }
    }
    // in_ci: set by boot_summary, which has CI
    Ok(BootDensity {
        h: h.data,
        estimate,
        max_index,
        in_ci: Vec::new(),
    })
}

/// R's `x %% 1` (R 4.6.1, `arithmetic.c`: `myfmod`), which computes `x - floor(x)` in long
/// double before rounding it to double: the same double as Rust's `x - x.floor()` for the
/// values here (between -2 and 2), except for a negative `x` within 2^-11 of 0, where
/// rounding twice can differ from rounding once in the last bit, and within 2^-65 of 0, where R
/// gives 0 and Rust 1 (neither met by a time of the year a fit returns). NaN stays NaN.
fn mod_one(x: f64) -> f64 {
    x - x.floor()
}

/// TropFishR's `unwrapCircular(v)` (`R/lfqBoot_internal.R`, lines 73-87): times of the year
/// are circular (0.98 and 0.02 are close), so the circle is cut in the middle of the largest
/// gap between the values, which then form one continuous range (possibly below 0 or above
/// 1), unless the gap across the turn of the year is at least half of the largest gap.
///
/// ```text
/// s <- sort(v[ok] %% 1); gaps <- c(diff(s), s[1] + 1 - s[n]); i <- which.max(gaps)
/// if(i == n || gaps[n] >= gaps[i] / 2) return(v)
/// cut <- s[i] + gaps[i] / 2; u <- v %% 1; u <- ifelse(u < cut, u + 1, u)
/// if(mean(u[ok]) >= 1) u <- u - 1
/// ```
#[must_use]
pub fn unwrap_circular(v: &[f64]) -> Vec<f64> {
    let ok: Vec<f64> = v.iter().copied().filter(|x| x.is_finite()).collect();
    if ok.len() < 2 {
        return v.to_vec();
    }
    let mut s: Vec<f64> = ok.iter().map(|&x| mod_one(x)).collect();
    s.sort_by(f64::total_cmp);
    let n = s.len();
    let mut gaps: Vec<f64> = s.windows(2).map(|w| w[1] - w[0]).collect();
    gaps.push(s[0] + 1.0 - s[n - 1]);
    // which.max: the first largest
    let mut i = 0;
    for (j, &g) in gaps.iter().enumerate() {
        if g > gaps[i] {
            i = j;
        }
    }
    if i == n - 1 || gaps[n - 1] >= gaps[i] / 2.0 {
        return v.to_vec();
    }
    let cut = s[i] + gaps[i] / 2.0;
    let mut u: Vec<f64> = v
        .iter()
        .map(|&x| {
            let u = mod_one(x);
            if u < cut { u + 1.0 } else { u }
        })
        .collect();
    let u_ok: Vec<f64> = u.iter().copied().filter(|x| x.is_finite()).collect();
    if rnum::mean(&u_ok) >= 1.0 {
        for x in &mut u {
            *x -= 1.0;
        }
    }
    u
}

#[cfg(test)]
mod tests {
    #![allow(clippy::float_cmp)]

    use super::*;

    fn close(a: &[f64], b: &[f64]) -> bool {
        a.len() == b.len() && a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-12)
    }

    /// `n` resamples with distinct estimates.
    fn pars(n: usize) -> Vec<GrowthParams> {
        (0..n)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let x = i as f64;
                GrowthParams::new(
                    100.0 + (x * 0.37).sin() * 5.0,
                    0.5 + (x * 0.91).cos() * 0.1,
                    (0.3 + x * 0.013) % 1.0,
                )
            })
            .collect()
    }

    #[test]
    fn unwrap_circular_by_hand() {
        // s = 0.05 0.1 0.9 0.95, gaps 0.05 0.8 0.05 0.1: cut at 0.5, u = 0.9 0.95 1.05 1.1,
        // mean 1 >= 1, so 1 is taken off
        let u = unwrap_circular(&[0.9, 0.95, 0.05, 0.1]);
        assert!(close(&u, &[-0.1, -0.05, 0.05, 0.1]), "{u:?}");
        // the largest gap is across the turn of the year: unchanged
        assert_eq!(unwrap_circular(&[0.2, 0.3, 0.4]), [0.2, 0.3, 0.4]);
        // the gap across the turn of the year (0.5) is at least half the largest (0.6)
        assert_eq!(unwrap_circular(&[0.1, 0.4]), [0.1, 0.4]);
        // NaN is left out of the gaps and kept in place; one value is unchanged
        let u = unwrap_circular(&[0.9, f64::NAN, 0.05, 0.1, 0.95]);
        assert!(u[1].is_nan());
        assert!(
            close(&[u[0], u[2], u[3], u[4]], &[-0.1, 0.05, 0.1, -0.05]),
            "{u:?}"
        );
        assert_eq!(unwrap_circular(&[0.7]), [0.7]);
    }

    #[test]
    fn errors() {
        let options = BootSummaryOptions::default();
        assert_eq!(
            boot_summary(&[], &[], false, &options),
            Err(Error::NoResamples)
        );
        let p = pars(10);
        let rn = vec![0.5; 10];
        for ci in [-1.0, 100.5, f64::NAN] {
            let options = BootSummaryOptions { ci, agemax: None };
            assert!(matches!(
                boot_summary(&p, &rn, false, &options),
                Err(Error::InvalidCi(_))
            ));
        }
        // more than 1000 resamples of 3 parameters: ks bins
        assert_eq!(
            boot_summary(&pars(1001), &vec![0.5; 1001], false, &options),
            Err(Error::BinnedKdeNotPorted {
                nresamp: 1001,
                d: 3
            })
        );
    }

    #[test]
    fn falls_back_as_r_does() {
        let tail = " The fits of the resamples are returned (bootRaw, seed, Rn_max) with the medians and univariate confidence intervals (median, CI); maxDen and multiCI are NA.";
        // no more resamples than parameters
        let s = boot_summary(
            &pars(3),
            &[0.1, 0.2, 0.3],
            false,
            &BootSummaryOptions::default(),
        )
        .unwrap();
        assert_eq!(
            s.warning.unwrap(),
            format!(
                "The bootstrap results cannot be summarised: the kernel density of the 3 parameters (Linf, K, t_anchor) requires more resamples than parameters, but there are only 3 resamples. Increase 'nresamp' (several hundred resamples are recommended for reliable confidence intervals).{tail}"
            )
        );
        assert!(s.density.is_none());
        assert!(s.max_den.iter().all(|v| v.is_nan()));
        assert!(
            s.multi_ci_lo
                .iter()
                .chain(&s.multi_ci_up)
                .all(|v| v.is_nan())
        );
        assert!(s.median.iter().all(|v| v.is_finite()));
        // a given agemax is maxDen's agemax even without a density (tmax() returns it)
        let options = BootSummaryOptions {
            ci: 95.0,
            agemax: Some(5.0),
        };
        let s = boot_summary(&pars(3), &[0.1, 0.2, 0.3], false, &options).unwrap();
        assert!(s.max_den[..4].iter().all(|v| v.is_nan()));
        assert_eq!(s.max_den[4], 5.0);
        // a parameter with one value
        let mut p = pars(10);
        for q in &mut p {
            q.k = 0.4;
        }
        let s = boot_summary(&p, &[0.5; 10], false, &BootSummaryOptions::default()).unwrap();
        assert_eq!(
            s.warning.unwrap(),
            format!(
                "The bootstrap results cannot be summarised: the parameter(s) K have the same value in all resamples, so that their kernel density cannot be estimated. Check the search range (low_par and up_par).{tail}"
            )
        );
        // agemax of the resamples: ceiling(-log(0.05) / 0.4) = 8
        assert_eq!(s.median[4], 8.0);
        // a missing estimate: R's var() is NA for K, so chol() stops at the second column;
        // the medians and quantiles leave it out (na.rm = TRUE)
        let mut p = pars(10);
        p[3].k = f64::NAN;
        let s = boot_summary(&p, &[0.5; 10], false, &BootSummaryOptions::default()).unwrap();
        assert_eq!(
            s.warning.unwrap(),
            format!(
                "The bootstrap results cannot be summarised: the kernel density of the 3 parameters (Linf, K, t_anchor) could not be estimated from 10 resamples (the leading minor of order 2 is not positive). This happens with few resamples or strongly correlated estimates; increase 'nresamp' (several hundred resamples are recommended).{tail}"
            )
        );
        let ks: Vec<f64> = p.iter().map(|q| q.k).filter(|k| !k.is_nan()).collect();
        assert_eq!(s.median[1], median(&ks));
        assert!(s.median.iter().all(|v| v.is_finite()));
    }

    #[test]
    fn summary_of_the_density() {
        let p = pars(40);
        let rn: Vec<f64> = (0..40).map(|i| f64::from(i) * 0.012_345_6).collect();
        let options = BootSummaryOptions {
            ci: 90.0,
            agemax: Some(7.0),
        };
        let s = boot_summary(&p, &rn, false, &options).unwrap();
        assert_eq!(s.names, ["Linf", "K", "t_anchor", "phiL", "agemax"]);
        assert_eq!(s.parameters(), 3);
        assert!(s.warning.is_none());
        let density = s.density.unwrap();
        assert_eq!(density.h.len(), 9);
        // maxDen: the resample of highest density
        let best = density.max_index;
        assert!(
            density
                .estimate
                .iter()
                .all(|&e| e <= density.estimate[best])
        );
        assert_eq!(s.max_den[0], p[best].linf);
        assert_eq!(s.max_den[1], p[best].k);
        // above the 10% quantile of the densities: 36 of 40
        assert_eq!(density.in_ci.iter().filter(|&&i| i).count(), 36);
        // multiCI holds maxDen; agemax as given
        for j in 0..5 {
            assert!(s.multi_ci_lo[j] <= s.max_den[j] && s.max_den[j] <= s.multi_ci_up[j]);
            assert!(s.ci_lo[j] <= s.median[j] && s.median[j] <= s.ci_up[j]);
        }
        assert_eq!(&s.max_den[4..], [7.0]);
        assert_eq!([s.median[4], s.ci_lo[4], s.multi_ci_up[4]], [7.0; 3]);
        // Rn_max rounded to 3 decimals
        assert_eq!(s.rn_max[3], 0.037);
    }
}
