//! R's one-dimensional optimiser, `optimize()` (alias `optimise()`), which ELEFAN calls to find
//! `t_anchor` in each cell of its grid.
//!
//! Ports R 4.6.1's `optimize` (`src/library/stats/R/nlm.R`, lines 35-46) and the C it calls,
//! `do_fmin`, `fcn1` and `Brent_fmin` (`src/library/stats/src/optimize.c`): Brent's (1973)
//! golden-section search with parabolic interpolation, line for line, so it evaluates the
//! function at the same points as R and returns the same point. It is not TropFishR code, so the
//! source is R's, not the pinned commit's; it sits at the crate root because the other methods
//! that need R's optimisers will share it.

use crate::error::Error;

/// R's default `tol` of `optimize()`: `.Machine$double.eps^0.25`, exactly 2^-13.
pub const DEFAULT_TOL: f64 = 0.000_122_070_312_5;

/// The result of [`optimize`]: R's `list(minimum = , objective = )`, or `list(maximum = ,
/// objective = )` with `maximum = TRUE`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Optimum {
    /// `minimum` (or `maximum`): the point Brent's method stops at.
    pub x: f64,
    /// `objective`: `f(x)`, from one more call of `f` (R calls it again, after the search).
    pub objective: f64,
}

/// R's `optimize(f, lower = lower, upper = upper, maximum = maximum, tol = tol)`: the minimum
/// (or maximum) of `f` on `[lower, upper]` by Brent's method.
///
/// As in R, `f` is called once per step of the search and once more at the point found, for
/// `objective`. With `maximum`, the search minimises `-f(x)`. A value of `f` that is not finite
/// is replaced, for the search only, by the largest double (`-Inf` by the most negative), as R's
/// `fcn1` does (R also warns). An error from `f` stops the search and is returned, as an R error
/// in `f` stops `optimize`.
///
/// Fails where R's `do_fmin` stops, with [`Error::InvalidOptimizeInterval`]: `lower` or `upper`
/// not finite, `lower >= upper`, or `tol` not finite and positive (checked in that order).
pub fn optimize<E>(
    mut f: impl FnMut(f64) -> std::result::Result<f64, E>,
    lower: f64,
    upper: f64,
    maximum: bool,
    tol: f64,
) -> std::result::Result<Optimum, E>
where
    E: From<Error>,
{
    // do_fmin: xmin, xmax, then tol
    if !lower.is_finite() {
        return Err(Error::InvalidOptimizeInterval("invalid 'xmin' value").into());
    }
    if !upper.is_finite() {
        return Err(Error::InvalidOptimizeInterval("invalid 'xmax' value").into());
    }
    if lower >= upper {
        return Err(Error::InvalidOptimizeInterval("'xmin' not less than 'xmax'").into());
    }
    if !tol.is_finite() || tol <= 0.0 {
        return Err(Error::InvalidOptimizeInterval("invalid 'tol' value").into());
    }
    // val <- .External2(C_do_fmin, function(arg) -f(arg, ...), lower, upper, tol) (maximum),
    // or function(arg) f(arg, ...)
    let x = brent_fmin(
        lower,
        upper,
        |x| -> std::result::Result<f64, E> {
            let v = f(x)?;
            Ok(fcn1(if maximum { -v } else { v }))
        },
        tol,
    )?;
    // list(maximum = val, objective = f(val, ...))
    let objective = f(x)?;
    Ok(Optimum { x, objective })
}

/// `fcn1` (`optimize.c`, line 202): the value of the function for the search. NaN and `+Inf`
/// become `DBL_MAX`, `-Inf` becomes `-DBL_MAX` ("keep sign for root finding"); R warns.
fn fcn1(v: f64) -> f64 {
    if v.is_finite() {
        v
    } else if v == f64::NEG_INFINITY {
        -f64::MAX
    } else {
        f64::MAX
    }
}

/// `Brent_fmin(ax, bx, f, info, tol)` (`optimize.c`, lines 86-188): the minimum of `f` on
/// `[ax, bx]`, to within `tol`. R's variable names and comments, and its order of operations.
#[allow(clippy::many_single_char_names)] // R's names
fn brent_fmin<E>(
    ax: f64,
    bx: f64,
    mut f: impl FnMut(f64) -> std::result::Result<f64, E>,
    tol: f64,
) -> std::result::Result<f64, E> {
    // c is the squared inverse of the golden ratio
    let c = (3. - 5_f64.sqrt()) * 0.5;

    // eps is approximately the square root of the relative machine precision.
    let eps = f64::EPSILON.sqrt();

    let mut a = ax;
    let mut b = bx;
    let mut v = a + c * (b - a);
    let mut w = v;
    let mut x = v;

    let mut d = 0_f64;
    let mut e = 0_f64;
    let mut fx = f(x)?;
    let mut fv = fx;
    let mut fw = fx;
    let tol3 = tol / 3.;

    // main loop starts here
    loop {
        let xm = (a + b) * 0.5;
        let tol1 = eps * x.abs() + tol3;
        let t2 = tol1 * 2.;

        // check stopping criterion
        if (x - xm).abs() <= t2 - (b - a) * 0.5 {
            break;
        }
        let mut p = 0.;
        let mut q = 0.;
        let mut r = 0.;
        if e.abs() > tol1 {
            // fit parabola
            r = (x - w) * (fx - fv);
            q = (x - v) * (fx - fw);
            p = (x - v) * q - (x - w) * r;
            q = (q - r) * 2.;
            if q > 0. {
                p = -p;
            } else {
                q = -q;
            }
            r = e;
            e = d;
        }

        if p.abs() >= (q * 0.5 * r).abs() || p <= q * (a - x) || p >= q * (b - x) {
            // a golden-section step
            e = if x < xm { b - x } else { a - x };
            d = c * e;
        } else {
            // a parabolic-interpolation step
            d = p / q;
            let u = x + d;

            // f must not be evaluated too close to ax or bx
            if u - a < t2 || b - u < t2 {
                d = tol1;
                if x >= xm {
                    d = -d;
                }
            }
        }

        // f must not be evaluated too close to x
        let u = if d.abs() >= tol1 {
            x + d
        } else if d > 0. {
            x + tol1
        } else {
            x - tol1
        };

        let fu = f(u)?;

        // update a, b, v, w, and x
        #[allow(clippy::float_cmp)] // R compares exactly
        if fu <= fx {
            if u < x {
                b = x;
            } else {
                a = x;
            }
            v = w;
            w = x;
            x = u;
            fv = fw;
            fw = fx;
            fx = fu;
        } else {
            if u < x {
                a = u;
            } else {
                b = u;
            }
            if fu <= fw || w == x {
                v = w;
                fv = fw;
                w = u;
                fw = fu;
            } else if fu <= fv || v == x || v == w {
                v = u;
                fv = fu;
            }
        }
    }
    // end of main loop

    Ok(x)
}

#[cfg(test)]
#[allow(clippy::float_cmp, clippy::excessive_precision)] // R's values, written with %.17g
mod tests {
    use super::*;
    use crate::error::Result;

    /// Runs `optimize` on `f`, recording the points evaluated.
    fn run(
        f: impl Fn(f64) -> f64,
        lower: f64,
        upper: f64,
        maximum: bool,
        tol: f64,
    ) -> (Optimum, Vec<f64>) {
        let mut xs = Vec::new();
        let opt = optimize(
            |x| {
                xs.push(x);
                Ok::<_, Error>(f(x))
            },
            lower,
            upper,
            maximum,
            tol,
        )
        .unwrap();
        (opt, xs)
    }

    #[test]
    fn default_tol_is_eps_to_the_quarter() {
        assert_eq!(DEFAULT_TOL, f64::EPSILON.powf(0.25));
        assert_eq!(DEFAULT_TOL, 2_f64.powi(-13));
    }

    /// R 4.6.1: `optimize(function(x) if (x > 0.5) Inf else (x - 0.2) * (x - 0.2), c(0, 1))`
    /// evaluates at these points (`reference/output/optimise/optimise_inf`).
    #[test]
    fn inf_replaced_matches_r() {
        let (opt, xs) = run(
            |x| {
                if x > 0.5 {
                    f64::INFINITY
                } else {
                    (x - 0.2) * (x - 0.2)
                }
            },
            0.0,
            1.0,
            false,
            DEFAULT_TOL,
        );
        assert_eq!(
            xs,
            [
                0.381_966_011_250_105_1,
                0.618_033_988_749_894_8,
                0.236_067_977_499_789_7,
                0.309_016_994_374_947_4,
                0.199_999_999_999_999_96,
                0.200_040_693_084_398_87,
                0.199_959_306_915_601_04,
                0.199_999_999_999_999_96,
            ]
        );
        assert_eq!(opt.x, 0.199_999_999_999_999_96);
        assert_eq!(opt.objective, 3.081_487_911_019_577_4e-33);
    }

    #[test]
    fn maximum_minimises_the_negated_function() {
        let (max, xs_max) = run(|x| -(x - 0.7) * (x - 0.7) + 2.0, 0.0, 1.0, true, 0.001);
        let (min, xs_min) = run(|x| (x - 0.7) * (x - 0.7) - 2.0, 0.0, 1.0, false, 0.001);
        assert_eq!(xs_max, xs_min);
        assert_eq!(max.x, min.x);
        assert!((max.x - 0.7).abs() < 1e-3);
        assert_eq!(max.objective, -min.objective);
    }

    /// A constant: every comparison `fu <= fx` holds, so x moves to each new point and the
    /// search walks to the upper end by golden-section steps.
    #[test]
    fn flat_function_walks_to_the_upper_end() {
        let (opt, xs) = run(|_| 0.0, 0.0, 1.0, true, 0.001);
        assert!(xs.windows(2).take(xs.len() - 2).all(|w| w[1] > w[0]));
        assert!(opt.x > 0.999 && opt.x < 1.0);
    }

    #[test]
    fn non_finite_values_are_replaced_for_the_search() {
        assert_eq!(fcn1(f64::INFINITY), f64::MAX);
        assert_eq!(fcn1(f64::NAN), f64::MAX);
        assert_eq!(fcn1(f64::NEG_INFINITY), -f64::MAX);
        assert_eq!(fcn1(-0.0).to_bits(), (-0.0_f64).to_bits());
        // objective is f's own value, not the replacement
        let (opt, _) = run(
            |x| {
                if x > 0.5 {
                    f64::INFINITY
                } else {
                    (x - 0.2) * (x - 0.2)
                }
            },
            0.0,
            1.0,
            false,
            DEFAULT_TOL,
        );
        assert!(opt.objective.is_finite());
    }

    #[test]
    fn stops_where_r_stops() {
        let f = |x: f64| Ok::<_, Error>(x);
        let msg = |r: Result<Optimum>| match r {
            Err(Error::InvalidOptimizeInterval(m)) => m,
            other => panic!("{other:?}"),
        };
        assert_eq!(
            msg(optimize(f, f64::NEG_INFINITY, 1.0, false, 1e-3)),
            "invalid 'xmin' value"
        );
        assert_eq!(
            msg(optimize(f, 0.0, f64::NAN, false, 1e-3)),
            "invalid 'xmax' value"
        );
        assert_eq!(
            msg(optimize(f, 1.0, 0.0, false, 1e-3)),
            "'xmin' not less than 'xmax'"
        );
        assert_eq!(
            msg(optimize(f, 0.5, 0.5, false, 1e-3)),
            "'xmin' not less than 'xmax'"
        );
        assert_eq!(
            msg(optimize(f, 0.0, 1.0, false, 0.0)),
            "invalid 'tol' value"
        );
        // xmin is checked before tol
        assert_eq!(
            msg(optimize(f, f64::NAN, 1.0, false, f64::NAN)),
            "invalid 'xmin' value"
        );
    }

    #[test]
    fn errors_of_f_stop_the_search() {
        let mut calls = 0;
        let r = optimize(
            |_| {
                calls += 1;
                if calls == 3 {
                    Err(Error::MissingLinf)
                } else {
                    Ok(1.0)
                }
            },
            0.0,
            1.0,
            false,
            1e-3,
        );
        assert_eq!(r, Err(Error::MissingLinf));
        assert_eq!(calls, 3);
    }
}
