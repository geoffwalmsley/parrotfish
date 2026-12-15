//! The von Bertalanffy growth function: TropFishR's `VBGF` (`R/VBGF.R` at the pinned commit),
//! length at age.
//!
//! The generalised, seasonalised VBGF of Somers (1988), as TropFishR computes it (lines
//! 98-99), with the `S(t0)` term the project brief leaves out:
//!
//! ```text
//! L(t) = Linf * (1 - exp(-(K*D*(t - t0) + S(t) - S(t0)))) ^ (1/D)
//! S(x) = ((C*K*D)/(2*pi)) * sin(2*pi*(x - ts))
//! ```
//!
//! The Rust keeps R's operand order and R's own `exp()`, `sin()` and `^` (`rnum`).
//! The R behaviours reproduced on purpose are listed in TECHNICAL.md, "VBGF".

use std::f64::consts::PI;

use crate::error::{Error, Result};
use crate::rnum;

/// A function of one double, such as `exp`.
pub(crate) type MathFn = fn(f64) -> f64;

/// Growth parameters of [`length_at_age`]: TropFishR's `param` list for `VBGF`, with its
/// defaults (`VBGF.R`, lines 77-88).
///
/// Build it with [`VbgfParams::new`] and set the others by name:
///
/// ```
/// use parrotfish_core::growth::VbgfParams;
///
/// let par = VbgfParams { t_anchor: Some(0.25), c: 0.75, ..VbgfParams::new(80.0, 0.5) };
/// assert_eq!(par.ts, 0.0);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct VbgfParams {
    /// `Linf`: the asymptotic length.
    pub linf: f64,
    /// `K`: the growth coefficient, per year.
    pub k: f64,
    /// `t0`: the theoretical age at length 0. Default 0.
    pub t0: f64,
    /// `t_anchor`: the time a cohort has length 0, as ELEFAN anchors its curves. R puts it in
    /// place of `t0` when the list has it (line 88), so it wins over [`t0`](Self::t0). Default
    /// `None`.
    pub t_anchor: Option<f64>,
    /// `C`: the amplitude of the seasonal oscillation (0: none). Default 0.
    pub c: f64,
    /// `ts`: the onset of the oscillation, relative to `t0`. Default 0.
    pub ts: f64,
    /// `D`: the surface factor (1: the special VBGF). Default 1.
    pub d: f64,
}

impl VbgfParams {
    /// `Linf` and `K`, with R's defaults for the others: `t0 = 0`, no `t_anchor`, `C = 0`,
    /// `ts = 0`, `D = 1`.
    pub fn new(linf: f64, k: f64) -> Self {
        Self {
            linf,
            k,
            t0: 0.0,
            t_anchor: None,
            c: 0.0,
            ts: 0.0,
            d: 1.0,
        }
    }
}

/// Length at age: TropFishR's `VBGF(param, t = t)` (`R/VBGF.R`, lines 68-99).
///
/// One length per age, in the order of `t`. A missing (NaN) age after the first gives a NaN
/// length, as does an infinite age (`sin(Inf)` is NaN, so even with `C = 0`; R also warns
/// "NaNs produced"). Ages before `t0` give negative lengths when `1/D` is an odd integer (as for
/// `D = 1`), positive ones when it is even, and NaN otherwise.
///
/// Fails, as R stops, when `t` is empty or its first age is NaN (R checks only `t[1]`), or when
/// `Linf` is NaN.
///
/// Byte-compiled R takes the C library's `exp` and `sin` for a single age, and R's own (which
/// treat tiny arguments differently: TECHNICAL.md, "VBGF") for several; so does this function.
pub fn length_at_age(param: &VbgfParams, t: &[f64]) -> Result<Vec<f64>> {
    // if(is.na(t[1]) & is.na(L[1])) stop("Either length L or age t has to be provided ...")
    if t.first().is_none_or(|t1| t1.is_nan()) {
        return Err(Error::MissingFirstAge);
    }
    // if(is.na(Linf) & is.na(Winf)) stop("You have to provide either Linf or Winf.")
    if param.linf.is_nan() {
        return Err(Error::MissingLinf);
    }

    let vbgf = Vbgf::new(param);
    // exp() and sin() of the length(t) vectors: C's for a single age (byte code's FastMath1
    // and math1funs), R's math1_ari for several.
    let (exp, sin): (MathFn, MathFn) = if t.len() == 1 {
        (rnum::c_exp, rnum::c_sin)
    } else {
        (rnum::exp, rnum::sin)
    };
    Ok(t.iter()
        .map(|&t| vbgf.length(t, sin(vbgf.sin_arg(t)), exp))
        .collect())
}

/// `VBGF`'s length at age, split as R computes it (lines 82-99): the scalars once per call, then
/// the length at each age. [`length_at_age`] maps it over its ages; the ELEFAN score
/// ([`crate::elefan::FitCurvesData::score`]) calls it point by point, with `sin(2*pi*(t-ts))`
/// computed once per sampling time for all its cohorts.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Vbgf {
    linf: f64,
    t0: f64,
    ts: f64,
    two_pi: f64,
    /// `K * D`.
    kd: f64,
    /// `(C*K*D)/(2*pi)`.
    ckd_2pi: f64,
    /// `((C*K*D)/(2*pi)) * sin(2*pi*(t0-ts))`.
    s_t0: f64,
    /// `1/D`.
    inv_d: f64,
}

impl Vbgf {
    /// The scalars of `VBGF(param, t)`. Assumes R's checks of [`length_at_age`] have passed.
    #[inline]
    pub(crate) fn new(param: &VbgfParams) -> Self {
        // ((C*K*D)/(2*pi)) * sin(2*pi*(t0-ts)): a length-1 argument, so C's sin
        Self::new_with(param, |arg, ckd_2pi| ckd_2pi * rnum::c_sin(arg))
    }

    /// [`Vbgf::new`], with `S(t0)` computed by `s_t0(2*pi*(t0-ts), (C*K*D)/(2*pi))`.
    #[inline]
    fn new_with(param: &VbgfParams, s_t0: impl Fn(f64, f64) -> f64) -> Self {
        let VbgfParams {
            linf, k, c, ts, d, ..
        } = *param;
        // if("t_anchor" %in% names(res)) t0 <- res$t_anchor
        let t0 = param.t_anchor.unwrap_or(param.t0);
        // R computes the scalars once: K * D, (C*K*D)/(2*pi), the S(t0) term, 1/D.
        let two_pi = 2.0 * PI;
        let kd = k * d;
        let ckd_2pi = (c * k * d) / two_pi;
        let s_t0 = s_t0(two_pi * (t0 - ts), ckd_2pi);
        let inv_d = 1.0 / d;
        Self {
            linf,
            t0,
            ts,
            two_pi,
            kd,
            ckd_2pi,
            s_t0,
            inv_d,
        }
    }

    /// Whether the seasonal terms are ±0 whatever the sines (finite): `(C*K*D)/(2*pi)` is ±0,
    /// as for `C = 0`. A ±0 term can only change the sign of a zero exponent, and `exp` of
    /// either zero is 1, so the lengths are those of any finite sines: [`Self::length`] may be
    /// given 0 for `sin_t` where its argument is finite.
    pub(crate) fn seasonal_terms_zero(param: &VbgfParams) -> bool {
        let VbgfParams { k, c, d, .. } = *param;
        (c * k * d) / (2.0 * PI) == 0.0
    }

    /// [`Vbgf::new`], without the sine of `S(t0)` when [`Self::seasonal_terms_zero`] and its
    /// argument is finite: the same lengths (the `S(t0)` term is ±0 either way).
    pub(crate) fn new_skipping_zero_season(param: &VbgfParams) -> Self {
        Self::new_with(param, |arg, ckd_2pi| {
            if ckd_2pi == 0.0 && arg.is_finite() {
                ckd_2pi * 0.0
            } else {
                ckd_2pi * rnum::c_sin(arg)
            }
        })
    }

    /// `2*pi*(t-ts)`, the argument of the sine at age `t`. It does not depend on `t0`.
    #[inline]
    pub(crate) fn sin_arg(&self, t: f64) -> f64 {
        self.two_pi * (t - self.ts)
    }

    /// The length at age `t`, given `sin_t`, the sine of [`sin_arg`](Self::sin_arg)`(t)` (R's or
    /// C's), and `exp` (R's or C's):
    ///
    /// ```text
    /// res <- Linf * (1 - exp(-(K * D * (t - t0) + (((C*K*D)/(2*pi)) * sin(2*pi*(t-ts))) -
    ///                           (((C*K*D)/(2*pi)) * sin(2*pi*(t0-ts)))))) ^ (1/D)
    /// ```
    #[inline]
    pub(crate) fn length(&self, t: f64, sin_t: f64, exp: impl Fn(f64) -> f64) -> f64 {
        let x = self.kd * (t - self.t0) + self.ckd_2pi * sin_t - self.s_t0;
        self.linf * rnum::pow(1.0 - exp(-x), self.inv_d)
    }
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant: these check bit-for-bit results
mod tests {
    use super::*;
    use crate::rnum::CMath;

    const EPS_26: f64 = 1.0 / 67_108_864.0; // 2^-26

    fn seasonal(d: f64) -> VbgfParams {
        VbgfParams {
            t_anchor: Some(0.25),
            c: 0.75,
            ts: 0.5,
            d,
            ..VbgfParams::new(80.0, 0.5)
        }
    }

    #[test]
    fn defaults_are_those_of_r() {
        let par = VbgfParams::new(80.0, 0.5);
        assert_eq!(
            (par.t0, par.t_anchor, par.c, par.ts, par.d),
            (0.0, None, 0.0, 0.0, 1.0)
        );
    }

    #[test]
    fn is_the_standard_vbgf_when_c_is_0_and_d_is_1() {
        // test-VBGF.R: VBGF(list(Linf = 80, K = 0.5, t0 = -0.2), t) == 80 * (1 - exp(-0.5 * (t + 0.2)))
        let par = VbgfParams {
            t0: -0.2,
            ..VbgfParams::new(80.0, 0.5)
        };
        let t = [0.0, 0.5, 1.0, 2.0, 5.0, 10.0];
        let expected: Vec<f64> = t
            .iter()
            .map(|&t: &f64| 80.0 * (1.0 - (-(0.5 * (t + 0.2))).c_exp()))
            .collect();
        assert_eq!(length_at_age(&par, &t).unwrap(), expected);
        // With C = 0 given, ts makes no difference.
        let with_ts = VbgfParams { ts: 0.3, ..par };
        assert_eq!(length_at_age(&with_ts, &t).unwrap(), expected);
    }

    #[test]
    fn length_is_0_at_t_anchor() {
        for d in [1.0, 0.5, 0.25, 0.7, 2.0] {
            let par = seasonal(d);
            assert_eq!(length_at_age(&par, &[0.25]).unwrap(), [0.0], "D = {d}");
            assert_eq!(
                length_at_age(&par, &[0.25, 3.0]).unwrap()[0],
                0.0,
                "D = {d}"
            );
        }
        let decimal_years = VbgfParams {
            t_anchor: Some(2007.25),
            ..seasonal(1.0)
        };
        assert_eq!(
            length_at_age(&decimal_years, &[2007.25, 2008.0]).unwrap()[0],
            0.0
        );
    }

    #[test]
    fn hand_worked_seasonal_values() {
        // C = 1, ts = 0: sin(2 pi t) is 1 at t = 0.25 and -1 at 0.75 (exactly, in doubles), and
        // the amplitude is C K D / (2 pi) = 1 / (4 pi), so L(t) = 80 (1 - exp(-(t/2 +- 1/(4 pi)))).
        // Values from bc -l at 40 digits; 1e-14 leaves room for the maths library.
        let par = VbgfParams {
            c: 1.0,
            ..VbgfParams::new(80.0, 0.5)
        };
        let l = length_at_age(&par, &[0.25, 0.75]).unwrap();
        let expected = [14.800_671_935_002_28, 20.462_634_549_069_88];
        for (l, e) in l.iter().zip(expected) {
            assert!((l - e).abs() <= 1e-14 * e, "{l} vs {e}");
        }
        // D = 0.5: 80 (1 - exp(-(1/16 + 1/(8 pi))))^2 at t = 0.25.
        let par = VbgfParams { d: 0.5, ..par };
        let l = length_at_age(&par, &[0.25]).unwrap()[0];
        let e = 0.756_311_685_529_687_2;
        assert!((l - e).abs() <= 1e-14 * e, "{l} vs {e}");
    }

    #[test]
    fn t_anchor_replaces_t0() {
        // VBGF.R line 88: if("t_anchor" %in% names(res)) t0 <- res$t_anchor
        let t = [1.0, 2.0];
        let both = VbgfParams {
            t0: -0.5,
            t_anchor: Some(0.25),
            ..VbgfParams::new(80.0, 0.5)
        };
        let t0 = VbgfParams {
            t0: 0.25,
            ..VbgfParams::new(80.0, 0.5)
        };
        assert_eq!(
            length_at_age(&both, &t).unwrap(),
            length_at_age(&t0, &t).unwrap()
        );
    }

    #[test]
    fn stops_when_the_first_age_is_missing() {
        let par = VbgfParams::new(80.0, 0.5);
        assert_eq!(length_at_age(&par, &[]), Err(Error::MissingFirstAge));
        assert_eq!(
            length_at_age(&par, &[f64::NAN, 1.0]),
            Err(Error::MissingFirstAge)
        );
        // Only t[1] is checked: a missing age after it gives a missing length.
        let l = length_at_age(&par, &[1.0, f64::NAN]).unwrap();
        assert!(l[0].is_finite() && l[1].is_nan());
    }

    #[test]
    fn stops_when_linf_is_missing_after_checking_the_ages() {
        let par = VbgfParams::new(f64::NAN, 0.5);
        assert_eq!(length_at_age(&par, &[1.0]), Err(Error::MissingLinf));
        assert_eq!(length_at_age(&par, &[]), Err(Error::MissingFirstAge));
    }

    #[test]
    fn infinite_ages_give_nan_even_without_seasonality() {
        let par = VbgfParams::new(80.0, 0.5);
        let l = length_at_age(&par, &[f64::INFINITY, f64::NEG_INFINITY, 1e300]).unwrap();
        assert!(l[0].is_nan() && l[1].is_nan());
        assert_eq!(l[2], 80.0);
    }

    #[test]
    fn a_single_age_takes_c_exp_and_several_take_rs() {
        // reference case vbgf_near_t0_single: R gives 2^-26 - 2^-53 for t = 2^-26 alone, but
        // 2^-26 when it is part of a longer vector (exp(-2^-26) taken as 1 - 2^-26).
        let par = VbgfParams::new(1.0, 1.0);
        assert_eq!(
            length_at_age(&par, &[EPS_26]).unwrap(),
            [EPS_26 - EPS_26 * EPS_26 / 2.0]
        );
        assert_eq!(length_at_age(&par, &[EPS_26, 1.0]).unwrap()[0], EPS_26);
    }

    #[test]
    fn ages_before_t0_follow_the_power() {
        let t = [-1.0, 1.0];
        // 1/D = 1: negative; 1/D = 2: squared, positive; 1/D = 0.5: NaN.
        assert!(length_at_age(&seasonal(1.0), &t).unwrap()[0] < 0.0);
        assert!(length_at_age(&seasonal(0.5), &t).unwrap()[0] > 0.0);
        assert!(length_at_age(&seasonal(2.0), &t).unwrap()[0].is_nan());
    }
}
