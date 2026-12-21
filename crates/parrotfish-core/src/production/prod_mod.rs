//! The equilibrium surplus production models of Schaefer and Fox: TropFishR's
//! `prod_mod(data, plot = FALSE)` (`R/prod_mod.R` at the pinned commit).
//!
//! Schaefer's model regresses the catch per unit of effort on the effort, `CPUE = a + b f`;
//! Fox's its logarithm, `ln(CPUE) = a + b f`, both with R's `lm()`
//! ([`crate::rstats::lm_line`]). MSY, the effort at MSY and the virgin biomass index follow
//! from `a` and `b`. The R behaviours reproduced on purpose are listed in TECHNICAL.md,
//! "prod_mod".

use crate::error::{Error, Result};
use crate::rnum;
use crate::rnum::CMath;
use crate::rstats::lm_line;

/// `prod_mod`'s `data`: the columns `year`, `Y`, and `f` or `CPUE` or both.
///
/// Without `f`, R takes `f <- Y/CPUE`; without `CPUE`, `CPUE <- Y/f`. With both, `Y` is not
/// used. With neither, R's `Y/res$CPUE` is `Y/NULL`, `numeric(0)`, and the regression has no
/// case ([`Error::RegressionNoCases`], as R stops).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ProdModData<'a> {
    /// `data$year`: returned as it is, not used.
    pub year: &'a [f64],
    /// `data$Y`: the catch in weight per year.
    pub y: &'a [f64],
    /// `data$f`: the fishing effort per year, if given.
    pub f: Option<&'a [f64]>,
    /// `data$CPUE`: the catch per unit of effort per year, if given.
    pub cpue: Option<&'a [f64]>,
}

/// What `prod_mod` returns (R's list of class `prod_mod`, without the plot).
#[derive(Debug, Clone, PartialEq)]
pub struct ProdMod {
    /// `year`: `data$year`.
    pub year: Vec<f64>,
    /// `Y`: `data$Y`.
    pub y: Vec<f64>,
    /// `f`: `data$f`, or `Y/CPUE`.
    pub f: Vec<f64>,
    /// `CPUE`: `data$CPUE`, or `Y/f`.
    pub cpue: Vec<f64>,
    /// `Schaefer_lm`: the intercept `a` and slope `b` of `lm(CPUE ~ f)`, as R reads them by
    /// position from `summary()$coefficients` (see [`prod_mod`]).
    pub schaefer_lm: [f64; 2],
    /// `Fox_lm`: the same for `lm(log(CPUE) ~ f)`.
    pub fox_lm: [f64; 2],
    /// `Schaefer_MSY`: `-0.25 * a^2/b`.
    pub schaefer_msy: f64,
    /// `Schaefer_fMSY`: `-0.5 * a/b`.
    pub schaefer_fmsy: f64,
    /// `Schaefer_Bv`: Schaefer's `a`, the CPUE at no effort.
    pub schaefer_bv: f64,
    /// `ln_CPUE`: `log(CPUE)` (NaN for a negative CPUE, `-Inf` for 0).
    pub ln_cpue: Vec<f64>,
    /// `Fox_MSY`: `-(1/b) * exp(a-1)`.
    pub fox_msy: f64,
    /// `Fox_fMSY`: `-1/b`.
    pub fox_fmsy: f64,
    /// `Fox_Bv`: `exp(a)` of Fox's `a`, the CPUE at no effort.
    pub fox_bv: f64,
}

/// `Y / x` element by element, for R's `f <- Y/res$CPUE` and `CPUE <- Y/f`: R recycles the
/// shorter vector, Rust asks for equal lengths ([`Error::ProdModLengthsDiffer`]), but for an
/// empty `x` (R's `Y/NULL` is `numeric(0)`).
fn y_over(y: &[f64], x: &[f64]) -> Vec<f64> {
    y.iter().zip(x).map(|(y, x)| y / x).collect()
}

/// TropFishR's `prod_mod(data, plot = FALSE)` (`R/prod_mod.R`): Schaefer's and Fox's
/// equilibrium production models.
///
/// For Schaefer (`CPUEi` the CPUE) and then Fox (`CPUEi` its logarithm), R fits
/// `lm(CPUEi ~ f)`, leaving out the years with a missing value (`na.omit`), and reads
/// `a <- mod.sum$coefficients[1]` and `b <- mod.sum$coefficients[2]` from `summary()`. When
/// the slope cannot be estimated (one year left, or every effort alike), `summary()` has no
/// row for it, and `b` is the intercept's standard error: R's result is kept (TECHNICAL.md,
/// "prod_mod").
///
/// # Errors
///
/// As R's `lm()` stops: [`Error::RegressionNotFinite`] for an infinite effort (`x`), or an
/// infinite CPUE or log CPUE (`y`: a zero effort or a zero CPUE), the Schaefer model first;
/// [`Error::RegressionNoCases`] with no year left (or neither `f` nor `CPUE`).
/// [`Error::ProdModLengthsDiffer`] when `f` and `CPUE`, or `Y` and the one of them given,
/// differ in length (R stops, "variable lengths differ", or recycles `Y`).
pub fn prod_mod(data: &ProdModData<'_>) -> Result<ProdMod> {
    let y = data.y;
    let given = |v: Option<&[f64]>| v.map_or(0, <[f64]>::len);
    let lengths_differ = || Error::ProdModLengthsDiffer {
        y: y.len(),
        f: given(data.f),
        cpue: given(data.cpue),
    };
    // if("f" %in% names(res)) f <- res$f else f <- Y/res$CPUE
    let f = match (data.f, data.cpue) {
        (Some(f), _) => f.to_vec(),
        (None, Some(cpue)) if cpue.len() != y.len() => return Err(lengths_differ()),
        (None, cpue) => y_over(y, cpue.unwrap_or(&[])),
    };
    // if("CPUE" %in% names(res)) CPUE <- res$CPUE else CPUE <- Y/f
    let cpue = match data.cpue {
        Some(cpue) => cpue.to_vec(),
        None if data.f.is_some() && f.len() != y.len() => return Err(lengths_differ()),
        None => y_over(y, &f),
    };
    // lm(CPUEi ~ f): model.frame stops, "variable lengths differ (found for 'f')"
    if f.len() != cpue.len() {
        return Err(lengths_differ());
    }
    // mean.f, sd.f, and in the loop mean.CPUEi, sd.CPUEi, sb2, sb, tdis (qt), conf.b, sa2,
    // sa and conf.a are not returned and no returned value depends on them; none of them
    // stops R, so they are left out.

    // CPUEs <- list(CPUE, log(CPUE))
    let ln_cpue: Vec<f64> = cpue.iter().map(|c| c.c_log()).collect();

    // i = 1: Schaefer
    let fit = lm_line(&f, &cpue)?;
    // a <- mod.sum$coefficients[1]; b <- mod.sum$coefficients[2]
    let (a1, b1) = (fit.summary_coefficient(1), fit.summary_coefficient(2));
    // MSY <- -0.25 * a^2/b; fMSY <- -0.5 * a/b
    let schaefer_msy = -0.25 * rnum::pow(a1, 2.0) / b1;
    let schaefer_fmsy = -0.5 * a1 / b1;

    // i = 2: Fox
    let fit = lm_line(&f, &ln_cpue)?;
    let (a2, b2) = (fit.summary_coefficient(1), fit.summary_coefficient(2));
    // MSY <- -(1/b) * exp(a-1); fMSY <- -1/b (exp of a scalar: C's, byte code's FastMath1)
    let fox_msy = -(1.0 / b2) * (a2 - 1.0).c_exp();
    let fox_fmsy = -1.0 / b2;

    Ok(ProdMod {
        year: data.year.to_vec(),
        y: y.to_vec(),
        f,
        cpue,
        schaefer_lm: [a1, b1],
        fox_lm: [a2, b2],
        schaefer_msy,
        schaefer_fmsy,
        schaefer_bv: a1,
        ln_cpue,
        fox_msy,
        fox_fmsy,
        // Fox_Bv = exp(as[2])
        fox_bv: a2.c_exp(),
    })
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant
mod tests {
    use super::*;

    fn near(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-13 * b.abs().max(1.0)
    }

    fn data<'a>(y: &'a [f64], f: Option<&'a [f64]>, cpue: Option<&'a [f64]>) -> ProdModData<'a> {
        ProdModData {
            year: &[2001.0, 2002.0, 2003.0],
            y,
            f,
            cpue,
        }
    }

    #[test]
    fn schaefer_and_fox_by_hand() {
        // Y = f (4 - f): CPUE = Y/f = 4 - f exactly, a = 4, b = -1
        let r = prod_mod(&data(&[3.0, 4.0, 3.0], Some(&[1.0, 2.0, 3.0]), None)).unwrap();
        assert_eq!(r.cpue, [3.0, 2.0, 1.0]);
        assert!(near(r.schaefer_lm[0], 4.0) && near(r.schaefer_lm[1], -1.0));
        // MSY = -0.25 * 16 / -1 = 4 at f = -0.5 * 4 / -1 = 2; Bv = a
        assert!(near(r.schaefer_msy, 4.0) && near(r.schaefer_fmsy, 2.0));
        assert_eq!(r.schaefer_bv, r.schaefer_lm[0]);
        // Fox: ln CPUE = (ln 3, ln 2, 0) on f = (1, 2, 3); mean f 2, Sxx = 2
        let (l3, l2) = (3.0_f64.c_log(), 2.0_f64.c_log());
        let b = -l3 / 2.0;
        let a = (l3 + l2) / 3.0 - 2.0 * b;
        assert!(near(r.fox_lm[0], a) && near(r.fox_lm[1], b));
        assert!(near(r.fox_fmsy, -1.0 / b));
        assert!(near(r.fox_msy, -(1.0 / b) * (a - 1.0).c_exp()));
        assert!(near(r.fox_bv, a.c_exp()));
        assert_eq!(r.ln_cpue, [l3, l2, 0.0]);
    }

    #[test]
    fn f_and_cpue_rules() {
        // CPUE only: f <- Y/CPUE
        let r = prod_mod(&data(&[3.0, 4.0, 3.0], None, Some(&[3.0, 2.0, 1.0]))).unwrap();
        assert_eq!(r.f, [1.0, 2.0, 3.0]);
        assert!(near(r.schaefer_msy, 4.0));
        // both given: neither computed, Y not used
        let r = prod_mod(&data(
            &[f64::NAN, 0.0, 1.0],
            Some(&[1.0, 2.0, 3.0]),
            Some(&[3.0, 2.0, 1.0]),
        ))
        .unwrap();
        assert_eq!((r.f, r.cpue), (vec![1.0, 2.0, 3.0], vec![3.0, 2.0, 1.0]));
        assert!(near(r.schaefer_msy, 4.0));
    }

    #[test]
    fn missing_values_are_left_out() {
        // a missing Y: CPUE NA, lm drops the year; (1, 3) and (3, 1) give a = 4, b = -1
        let r = prod_mod(&data(&[3.0, f64::NAN, 3.0], Some(&[1.0, 2.0, 3.0]), None)).unwrap();
        assert!(r.cpue[1].is_nan() && r.ln_cpue[1].is_nan());
        assert!(near(r.schaefer_lm[0], 4.0) && near(r.schaefer_lm[1], -1.0));
        // Fox through (1, ln 3) and (3, 0)
        assert!(near(r.fox_lm[1], -3.0_f64.c_log() / 2.0));
    }

    #[test]
    fn a_negative_cpue_is_left_out_of_fox_only() {
        let r = prod_mod(&data(
            &[0.0; 4],
            Some(&[1.0, 2.0, 3.0, 4.0]),
            Some(&[3.0, 2.0, -1.0, 1.0]),
        ))
        .unwrap();
        assert!(r.ln_cpue[2].is_nan());
        // Fox on (1, ln 3), (2, ln 2), (4, 0)
        let fox = lm_line(&[1.0, 2.0, 4.0], &[3.0_f64.c_log(), 2.0_f64.c_log(), 0.0]).unwrap();
        assert_eq!(r.fox_lm, fox.coefficients);
    }

    #[test]
    fn without_a_slope_b_is_the_intercept_standard_error() {
        // every effort alike: rank 1, summary()$coefficients[2] is the intercept's SE
        let y = [10.0, 12.0, 9.0, 11.0, 13.0];
        let r = prod_mod(&ProdModData {
            year: &[1.0, 2.0, 3.0, 4.0, 5.0],
            y: &y,
            f: Some(&[4.0; 5]),
            cpue: None,
        })
        .unwrap();
        assert!(near(r.schaefer_lm[0], 2.75));
        // CPUE (2.5, 3, 2.25, 2.75, 3.25): sd sqrt(0.15625), SE sd / sqrt(5)
        assert!(near(r.schaefer_lm[1], (0.156_25_f64 / 5.0).sqrt()));
        assert!(r.schaefer_msy < 0.0);
        // one year: the SE is NaN (no residual degree of freedom)
        let r = prod_mod(&ProdModData {
            year: &[2001.0],
            y: &[10.0],
            f: Some(&[2.0]),
            cpue: None,
        })
        .unwrap();
        assert_eq!(r.schaefer_lm[0], 5.0);
        assert!(r.schaefer_lm[1].is_nan() && r.fox_msy.is_nan() && r.schaefer_msy.is_nan());
    }

    #[test]
    fn errors_are_r_stops() {
        let f = [1.0, 2.0, 3.0];
        // a zero CPUE: log(0) is -Inf, the Fox lm stops on y
        assert!(matches!(
            prod_mod(&data(&[3.0, 0.0, 3.0], Some(&f), None)),
            Err(Error::RegressionNotFinite { variable: "y" })
        ));
        // a zero effort: CPUE Inf, the Schaefer lm stops on y
        assert!(matches!(
            prod_mod(&data(&[3.0, 4.0, 3.0], Some(&[0.0, 2.0, 3.0]), None)),
            Err(Error::RegressionNotFinite { variable: "y" })
        ));
        // an infinite effort: x
        assert!(matches!(
            prod_mod(&data(
                &[3.0; 3],
                Some(&[1.0, f64::INFINITY, 3.0]),
                Some(&[1.0; 3])
            )),
            Err(Error::RegressionNotFinite { variable: "x" })
        ));
        // no year without a missing value
        assert!(matches!(
            prod_mod(&data(&[f64::NAN; 3], Some(&f), None)),
            Err(Error::RegressionNoCases)
        ));
        // neither f nor CPUE: Y/NULL is numeric(0)
        assert!(matches!(
            prod_mod(&data(&[3.0; 3], None, None)),
            Err(Error::RegressionNoCases)
        ));
        // lengths that differ
        for (f, cpue) in [
            (Some(&f[..2]), None),
            (None, Some(&f[..2])),
            (Some(&f[..]), Some(&f[..2])),
        ] {
            assert!(matches!(
                prod_mod(&data(&[3.0; 3], f, cpue)),
                Err(Error::ProdModLengthsDiffer { .. })
            ));
        }
    }
}
