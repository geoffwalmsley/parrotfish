//! Beverton and Holt's yield per recruit of one fishing mortality scenario: TropFishR's `ypr`
//! (`R/ypr.R` at the pinned commit), with knife-edge selection, and `ypr_sel`
//! (`R/ypr_sel.R`), with a selection ogive over length classes.
//!
//! Both are internal to TropFishR (`predict_mod` calls them). The Rust keeps R's names,
//! operand order and vector shapes: `ypr` recycles a scalar against a vector as R does, so its
//! results have the length of the fishing mortalities (knife edge) or of the ages (`t`, one
//! fishing mortality), and `ypr_sel` reproduces its loops one for one.

use crate::error::{Error, Result};
use crate::growth::{VbgfParams, age_at_length};
use crate::rnum;

/// The parameter list `ypr` and `ypr_sel` read (`param`, built by `predict_mod`): `None` is an
/// element that is `NULL` in R, NaN one that is `NA`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct YprInput {
    /// `Linf`: only `ypr_sel` reads it.
    pub linf: f64,
    /// `Winf`: `NULL` gives no biomass or yield per recruit (`br`, `yr`).
    pub winf: Option<f64>,
    pub k: f64,
    pub m: f64,
    pub t0: f64,
    /// `tr`: `NULL` gives no biomass or yield per recruit.
    pub tr: Option<f64>,
    /// `tc`: `NULL` gives empty results for knife-edge selection, and no biomass or yield per
    /// recruit with `t`.
    pub tc: Option<f64>,
}

/// What `ypr` returns besides its input: `yr`, `br`, `ryr`, `rbr` and `derivative`. `yr` and
/// `br` are `None` where R's are `numeric(0)` (no `Winf`, `tr` or `tc`).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct YprOut {
    pub yr: Option<Vec<f64>>,
    pub br: Option<Vec<f64>>,
    pub ryr: Vec<f64>,
    pub rbr: Vec<f64>,
    pub derivative: Vec<f64>,
}

/// The length of R's result of an arithmetic operation of vectors of lengths `a` and `b`: 0 if
/// either is empty, else the longer (`ypr` only combines a vector with a scalar).
fn recycled_len(a: usize, b: usize) -> usize {
    if a == 0 || b == 0 { 0 } else { a.max(b) }
}

/// R's `exp()` of a vector: C's for a single element (byte code's `FastMath1`), R's
/// (`rnum::exp`) for several.
fn exp_of(xs: &[f64]) -> Vec<f64> {
    if xs.len() == 1 {
        vec![rnum::c_exp(xs[0])]
    } else {
        xs.iter().map(|&x| rnum::exp(x)).collect()
    }
}

/// Beverton and Holt's yield and biomass per recruit and their relative values: TropFishR's
/// `ypr(param, FM_change, t = NA)` (`R/ypr.R`).
///
/// Without `t` (`None`, or `t[1]` NA: R tests `is.na(t[1])`), knife-edge selection at `tc`:
/// `S = exp(-K (tc - t0))`, one result per fishing mortality. With `t` (from `ypr_sel`, the
/// ages of the length-class bounds, and one fishing mortality), `S = exp(-K (t - t0))`, one
/// result per age, with `m_p = 1 / (1 - F/Z)` and the relative biomass scaled by `1 - F/Z`.
#[allow(clippy::many_single_char_names, clippy::similar_names)] // R's names
pub(crate) fn ypr(res: &YprInput, fm_change: &[f64], t: Option<&[f64]>) -> YprOut {
    let (k, m) = (res.k, res.m);
    let pow = rnum::pow;
    // if(is.na(t[1])): knife edge; t[1] of an empty vector is NA too
    let t = t.filter(|t| t.first().is_some_and(|t1| !t1.is_nan()));
    let knife_edge = t.is_none();
    let s: Vec<f64> = match t {
        // S <- exp(-res$K * (res$tc - res$t0)): a scalar, or numeric(0) for a NULL tc
        None => res
            .tc
            .map(|tc| vec![rnum::c_exp(-k * (tc - res.t0))])
            .unwrap_or_default(),
        // S <- exp(-res$K * (t - res$t0))
        Some(t) => exp_of(&t.iter().map(|&t| -k * (t - res.t0)).collect::<Vec<_>>()),
    };
    // A <- exp(-res$M * (res$tc - res$tr)): numeric(0) for a NULL tc or tr
    let a = match (res.tc, res.tr) {
        (Some(tc), Some(tr)) => Some(rnum::c_exp(-m * (tc - tr))),
        _ => None,
    };

    let n = recycled_len(s.len(), fm_change.len());
    let at = |v: &[f64], i: usize| v[i % v.len()];
    let mut br = Vec::with_capacity(n);
    let mut ryr = Vec::with_capacity(n);
    let mut rbr = Vec::with_capacity(n);
    let mut des = Vec::with_capacity(n);
    for i in 0..n {
        let s = at(&s, i);
        let fm = at(fm_change, i);
        // Z <- (FM_change + res$M)
        let z = fm + m;
        // 1 - (FM_change/Z), as R computes it at each use
        let one_minus_e = 1.0 - (fm / z);
        // m <- ((1-(FM_change/Z))/(res$M/res$K))
        let mm = one_minus_e / (m / k);
        // br <- A * res$Winf * ((1/Z) - (3*S)/(Z + res$K) + (3*S^2)/(Z + 2*res$K) -
        //       (S^3)/(Z + 3*res$K))
        if let (Some(a), Some(winf)) = (a, res.winf) {
            br.push(
                a * winf
                    * ((1.0 / z) - (3.0 * s) / (z + k) + (3.0 * pow(s, 2.0)) / (z + 2.0 * k)
                        - pow(s, 3.0) / (z + 3.0 * k)),
            );
        }
        // m_p <- (1/(res$M/res$K)) (knife edge), else (1/(1-(FM_change/Z)))
        let m_p = if knife_edge {
            1.0 / (m / k)
        } else {
            1.0 / one_minus_e
        };
        // Ol <- 1-(3*S/(1+m_p))+(3*S^2/(1+(2*m_p)))-(S^3/(1+(3*m_p)))
        let ol = 1.0 - (3.0 * s / (1.0 + m_p)) + (3.0 * pow(s, 2.0) / (1.0 + (2.0 * m_p)))
            - (pow(s, 3.0) / (1.0 + (3.0 * m_p)));
        // Ox <- (1-(FM_change/Z))*(1-((3*S)/(1+m))+((3*S^2)/(1+(2*m)))-(S^3/(1+(3*m))))
        let ox = one_minus_e
            * (1.0 - ((3.0 * s) / (1.0 + mm)) + ((3.0 * pow(s, 2.0)) / (1.0 + (2.0 * mm)))
                - (pow(s, 3.0) / (1.0 + (3.0 * mm))));
        // rbr <- Ox/Ol (knife edge), else (1-(FM_change/Z)) * (Ox/Ol)
        rbr.push(if knife_edge {
            ox / ol
        } else {
            one_minus_e * (ox / ol)
        });
        // ryr <- (FM_change/Z) * ((S)^(res$M/res$K)) * (1 - ((3*S)/(1+m)) +
        //        ((3*S^2)/(1+2*m)) - ((S^3)/(1+3*m)))
        let s_mk = pow(s, m / k);
        ryr.push(
            (fm / z)
                * s_mk
                * (1.0 - ((3.0 * s) / (1.0 + mm)) + ((3.0 * pow(s, 2.0)) / (1.0 + 2.0 * mm))
                    - (pow(s, 3.0) / (1.0 + 3.0 * mm))),
        );
        // C <- ((res$K*(1-(FM_change/Z)))/res$M)
        let c = (k * one_minus_e) / m;
        // B <- (S^(res$M/res$K)) * (1 - ((3*S)/(1+C)) + ((3*S^2)/(1+2*C)) - ((S^3)/(1+3*C)))
        let b = s_mk
            * (1.0 - ((3.0 * s) / (1.0 + c)) + ((3.0 * pow(s, 2.0)) / (1.0 + 2.0 * c))
                - (pow(s, 3.0) / (1.0 + 3.0 * c)));
        // D <- (-((3*K*S^3)/(M*((3*K*(1-(FM/Z))/M)+1)^2)) +
        //        ((6*K*S^2)/(M*((2*K*(1-(FM/Z))/M)+1)^2)) -
        //        ((3*K*S)/(M*((K*(1-(FM/Z))/M)+1)^2)))
        let d = (-((3.0 * k * pow(s, 3.0)) / (m * pow((3.0 * k * one_minus_e / m) + 1.0, 2.0))))
            + ((6.0 * k * pow(s, 2.0)) / (m * pow((2.0 * k * one_minus_e / m) + 1.0, 2.0)))
            - ((3.0 * k * s) / (m * pow((k * one_minus_e / m) + 1.0, 2.0)));
        // des <- (FM_change/Z) * (S^(res$M/res$K)) * D + B
        des.push((fm / z) * s_mk * d + b);
    }
    // yr <- br * FM_change
    let br = (a.is_some() && res.winf.is_some()).then_some(br);
    let yr = br.as_ref().map(|br| {
        br.iter()
            .enumerate()
            .map(|(i, &b)| b * at(fm_change, i))
            .collect()
    });
    YprOut {
        yr,
        br,
        ryr,
        rbr,
        derivative: des,
    }
}

/// What `ypr_sel` returns besides its input: `rbr`, `ryr` and `derivative`, one per fishing
/// mortality.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct YprSelOut {
    pub rbr: Vec<f64>,
    pub ryr: Vec<f64>,
    pub derivative: Vec<f64>,
}

/// Relative yield and biomass per recruit with a selection ogive: TropFishR's
/// `ypr_sel(param, FM_change, Lt, P)` (`R/ypr_sel.R`), `Lt` the mid-lengths of the classes
/// and `P` the probability of capture of each.
///
/// Per fishing mortality: the reduction factor `r` of each class from its bounds `S1 = 1 -
/// lower/Linf` and `S2 = 1 - upper/Linf`, its product `G` over the classes, their derivatives,
/// and `ypr` at the ages of the lower and upper bounds (`VBGF(L = )`); the relative yield is
/// the cumulated `P (G[i-1] Y_1[i] - G[i] Y_2[i])`.
///
/// R quirks kept (TECHNICAL.md, "predict_mod (ypr)"): the relative yield is the cumulated
/// value at the position of the number of non-missing values (`cum_Y_R.rel[length(nonNA)]`),
/// which is the last non-missing one, since a cumulated sum stays NaN once it is; the relative
/// biomass is the last non-missing `rbr` of the lower bounds; `G` multiplies with `prod(G[x1-1], r[x1], na.rm = TRUE)` in double, skipping a
/// missing factor; the derivative of `G` takes `prod(r[1:x2a][-x2b], na.rm = TRUE)` in long
/// double and `sum(G_pre, na.rm = TRUE)`.
///
/// Fails where R stops: with fewer than 3 length classes ([`Error::TooFewLengthClasses`]),
/// when `VBGF(L = )` stops, and when every `rbr` of a fishing mortality is missing
/// ([`Error::YprNoReferencePoint`] of run `run`, with `"B_R.rel"`).
#[allow(clippy::many_single_char_names, clippy::similar_names)] // R's names
pub(crate) fn ypr_sel(
    res: &YprInput,
    fm_change: &[f64],
    lt: &[f64],
    p: &[f64],
    run: usize,
) -> Result<YprSelOut> {
    let n = lt.len();
    if n < 3 {
        return Err(Error::TooFewLengthClasses(n));
    }
    debug_assert_eq!(p.len(), n);
    let (k, m, linf) = (res.k, res.m, res.linf);
    let pow = rnum::pow;

    // interval <- (Lt[2] - Lt[1])/ 2
    let interval = (lt[1] - lt[0]) / 2.0;
    let lower_classes: Vec<f64> = lt.iter().map(|&l| l - interval).collect();
    let upper_classes: Vec<f64> = lt.iter().map(|&l| l + interval).collect();
    // lower_t <- VBGF(param, L = lower_classes): Linf and Winf are in param, so age at length
    let vbgf = VbgfParams {
        t0: res.t0,
        ..VbgfParams::new(linf, k)
    };
    let lower_t = age_at_length(&vbgf, &lower_classes)?;
    let upper_t = age_at_length(&vbgf, &upper_classes)?;
    // S1 <- (1 - (lower_classes/res$Linf)); S2 <- (1 - (upper_classes/res$Linf))
    let s1: Vec<f64> = lower_classes.iter().map(|&l| 1.0 - (l / linf)).collect();
    let s2: Vec<f64> = upper_classes.iter().map(|&l| 1.0 - (l / linf)).collect();
    let log_s1: Vec<f64> = s1.iter().map(|&s| rnum::c_log(s)).collect();
    let log_s2: Vec<f64> = s2.iter().map(|&s| rnum::c_log(s)).collect();

    let mut sryr = Vec::with_capacity(fm_change.len());
    let mut srbr = Vec::with_capacity(fm_change.len());
    let mut des = Vec::with_capacity(fm_change.len());
    for &fmx in fm_change {
        // Z <- FM_change + res$M
        let zx = fmx + m;
        // r <- (S2 ^ ((M/K) * ((FMx/Zx)/(1-(FMx/Zx)))*P)) / (S1 ^ (...))
        let ratio = (m / k) * ((fmx / zx) / (1.0 - (fmx / zx)));
        let r: Vec<f64> = (0..n)
            .map(|i| {
                let e = ratio * p[i];
                pow(s2[i], e) / pow(s1[i], e)
            })
            .collect();
        // expo <- (res$M * P * FMx) / (res$K * Zx *(1 - (FMx/Zx)))
        // r.dev <- (res$M * P * S2^expo * (log(S2) - log(S1)) * Zx) /
        //          (res$K * S1^expo * (FMx-Zx)^2)
        let fz2 = pow(fmx - zx, 2.0);
        let r_dev: Vec<f64> = (0..n)
            .map(|i| {
                let expo = (m * p[i] * fmx) / (k * zx * (1.0 - (fmx / zx)));
                (m * p[i] * pow(s2[i], expo) * (log_s2[i] - log_s1[i]) * zx)
                    / (k * pow(s1[i], expo) * fz2)
            })
            .collect();

        // G[1] <- r[1]; G[x1] <- prod(G[x1-1], r[x1], na.rm = TRUE): each argument on its own,
        // a missing one counting as 1, multiplied in double
        let mut g = vec![f64::NAN; n];
        g[0] = r[0];
        let skip_na = |x: f64| if x.is_nan() { 1.0 } else { x };
        for x1 in 1..n {
            g[x1] = 1.0 * skip_na(g[x1 - 1]) * skip_na(r[x1]);
        }
        // G.dev[1] <- r.dev[1]; G.dev[x2a] <- sum(r.dev[x2b] * prod(r[1:x2a][-x2b],
        // na.rm = TRUE), na.rm = TRUE)
        let mut g_dev = vec![f64::NAN; n];
        g_dev[0] = r_dev[0];
        for x2a in 1..n {
            let g_pre = (0..=x2a).map(|x2b| {
                r_dev[x2b]
                    * rnum::prod_na_rm(
                        r[..=x2a]
                            .iter()
                            .enumerate()
                            .filter(|&(j, _)| j != x2b)
                            .map(|(_, &x)| x),
                    )
            });
            g_dev[x2a] = rnum::sum(g_pre.filter(|x| !x.is_nan()));
        }

        // ry_rd1 <- ypr(param = res, FM_change = FMx, t = lower_t); ry_rd2 at upper_t
        let ry_rd1 = ypr(res, &[fmx], Some(&lower_t));
        let ry_rd2 = ypr(res, &[fmx], Some(&upper_t));
        // Y_R.rel_1[x2] and the others: NA beyond their length (a knife-edge ypr has one)
        let get = |v: &[f64], i: usize| v.get(i).copied().unwrap_or(f64::NAN);
        let (y1, y2) = (&ry_rd1.ryr, &ry_rd2.ryr);
        let (dy1, dy2) = (&ry_rd1.derivative, &ry_rd2.derivative);

        // b_1[x2] <- G[x2-1] * Y_R.rel_1[x2]; b_2[x2] <- G[x2] * Y_R.rel_2[x2] (b[1] NA);
        // Y_R.rel_pre <- P * (b_1-b_2); likewise their derivatives
        let mut y_pre = vec![f64::NAN; n];
        let mut dy_pre = vec![f64::NAN; n];
        for x2 in 1..n {
            let b_1 = g[x2 - 1] * get(y1, x2);
            let b_2 = g[x2] * get(y2, x2);
            y_pre[x2] = p[x2] * (b_1 - b_2);
            let dev_b_1 = g_dev[x2 - 1] * get(dy1, x2);
            let dev_b_2 = g_dev[x2] * get(dy2, x2);
            dy_pre[x2] = p[x2] * (dev_b_1 - dev_b_2);
        }
        // cum_Y_R.rel[1] <- 0; cum_Y_R.rel[x3] <- cum_Y_R.rel[x3-1] + Y_R.rel_pre[x3]
        let mut cum = vec![0.0; n];
        for x3 in 1..n {
            cum[x3] = cum[x3 - 1] + y_pre[x3];
        }
        // nonNA <- which(!is.na(cum_Y_R.rel)); sryr[FMi] <- cum_Y_R.rel[length(nonNA)]: at
        // least cum[1] = 0 is there
        let non_na = cum.iter().filter(|c| !c.is_nan()).count();
        sryr.push(cum[non_na - 1]);

        // dev.tot[x5] <- P[x5] * (firstA - secondA), x5 in 2:(length(Lt)-1)
        let dev_tot = (1..n - 1).map(|x5| {
            let first_a = y_pre[x5] * g_dev[x5 - 1] + dy_pre[x5] * g[x5 - 1];
            let second_a = y_pre[x5 + 1] * g_dev[x5] + dy_pre[x5 + 1] * g[x5];
            p[x5] * (first_a - second_a)
        });
        // des[FMi] <- sum(dev.tot, na.rm=TRUE)
        des.push(rnum::sum(dev_tot.filter(|x| !x.is_nan())));

        // srbr[FMi] <- the last non-missing B_R.rel.tot (ry_rd1$rbr)
        let last = ry_rd1.rbr.iter().rev().find(|x| !x.is_nan()).copied();
        srbr.push(last.ok_or(Error::YprNoReferencePoint {
            run,
            point: "B_R.rel",
        })?);
    }
    Ok(YprSelOut {
        rbr: srbr,
        ryr: sryr,
        derivative: des,
    })
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant
mod tests {
    use super::*;

    fn input(tc: Option<f64>) -> YprInput {
        YprInput {
            linf: 100.0,
            winf: Some(80.0),
            k: 1.0,
            m: 1.0,
            t0: 0.0,
            tr: Some(0.0),
            tc,
        }
    }

    #[test]
    fn ypr_knife_edge_by_hand() {
        // K = M = 1, tc = t0 = tr: S = 1, A = 1. At F = 0, Z = 1 and m = m_p = K/M = 1:
        // br = Winf (1 - 3/2 + 3/3 - 1/4) = Winf / 4, yr = 0, ryr = 0, rbr = Ox/Ol = 1
        let out = ypr(&input(Some(0.0)), &[0.0, 1.0], None);
        assert_eq!(out.br.as_ref().unwrap()[0], 20.0);
        assert_eq!(out.yr.as_ref().unwrap()[0], 0.0);
        assert_eq!(out.ryr[0], 0.0);
        assert_eq!(out.rbr[0], 1.0);
        // F = 1: Z = 2, br = Winf (1/2 - 3/3 + 3/4 - 1/5) = 80 * 0.05, yr = br
        let br1 = 80.0 * ((1.0 / 2.0) - 3.0 / 3.0 + 3.0 / 4.0 - 1.0 / 5.0);
        assert_eq!(out.br.as_ref().unwrap()[1], br1);
        assert_eq!(out.yr.as_ref().unwrap()[1], br1);
        assert_eq!(out.ryr.len(), 2);
    }

    #[test]
    fn ypr_without_winf_tr_or_tc_gives_r_s_empty_vectors() {
        // Winf NULL: br and yr are numeric(0), the relative values are there
        let res = YprInput {
            winf: None,
            ..input(Some(0.5))
        };
        let out = ypr(&res, &[0.0, 0.5], None);
        assert!(out.br.is_none() && out.yr.is_none());
        assert_eq!(out.ryr.len(), 2);
        // tc NULL with knife edge: S is numeric(0), so is everything
        let out = ypr(&input(None), &[0.0, 0.5], None);
        assert!(out.ryr.is_empty() && out.rbr.is_empty() && out.br.is_none());
    }

    #[test]
    fn ypr_with_t_first_na_is_knife_edge() {
        // is.na(t[1]): the knife-edge formulas at tc, one value per fishing mortality
        let knife = ypr(&input(Some(0.5)), &[0.3], None);
        let na_first = ypr(&input(Some(0.5)), &[0.3], Some(&[f64::NAN, 1.0, 2.0]));
        assert_eq!(knife, na_first);
        let with_t = ypr(&input(Some(0.5)), &[0.3], Some(&[0.5, 1.0, 2.0]));
        assert_eq!(with_t.ryr.len(), 3);
        // with t, rbr is scaled by 1 - F/Z
        assert_ne!(with_t.rbr[0], knife.rbr[0]);
    }

    #[test]
    fn ypr_sel_without_selection_yields_nothing() {
        // P = 0: r = S2^0 / S1^0 = 1, G = 1, and every class's yield is P (...) = 0
        let lt = [10.0, 20.0, 30.0, 40.0];
        let out = ypr_sel(&input(Some(0.5)), &[0.0, 0.5, 1.0], &lt, &[0.0; 4], 0).unwrap();
        assert_eq!(out.ryr, [0.0, 0.0, 0.0]);
        assert_eq!(out.derivative, [0.0, 0.0, 0.0]);
        assert_eq!(out.rbr.len(), 3);
    }

    #[test]
    fn ypr_sel_needs_three_length_classes() {
        // R stops ("replacement has length zero") for x5 in 2:(length(Lt) - 1) = 2:1
        let err = ypr_sel(&input(Some(0.5)), &[0.5], &[10.0, 20.0], &[1.0, 1.0], 0);
        assert_eq!(err, Err(Error::TooFewLengthClasses(2)));
    }

    #[test]
    fn ypr_sel_classes_past_linf_are_skipped() {
        // upper bounds past Linf: S2 < 0, NaN reduction factors, skipped by prod(na.rm = TRUE)
        let lt = [70.0, 80.0, 90.0, 100.0, 110.0];
        let out = ypr_sel(&input(Some(0.5)), &[0.5], &lt, &[1.0; 5], 0).unwrap();
        assert!(out.ryr[0].is_finite() && out.rbr[0].is_finite());
    }
}
