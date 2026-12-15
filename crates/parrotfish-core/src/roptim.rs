//! R's optimisers: the one-dimensional `optimize()` (alias `optimise()`), which ELEFAN calls to
//! find `t_anchor` in each cell of its grid, and `optim(method = "BFGS")` ([`optim_bfgs`]),
//! which `ks::Hpi` calls for the bandwidth of the bootstrap summary's kernel density.
//!
//! Ports R 4.6.1's `optimize` (`src/library/stats/R/nlm.R`, lines 35-46) and the C it calls,
//! `do_fmin`, `fcn1` and `Brent_fmin` (`src/library/stats/src/optimize.c`): Brent's (1973)
//! golden-section search with parabolic interpolation, line for line, so it evaluates the
//! function at the same points as R and returns the same point. `optim_bfgs` ports `optim`
//! (`src/library/stats/R/optim.R`) with `method = "BFGS"` and no gradient: `fminfn` and
//! `fmingr` (`src/library/stats/src/optim.c`), the central differences, and `vmmin`
//! (`src/appl/optim.c`), Nash's variable-metric method, line for line. It is not TropFishR
//! code, so the source is R's, not the pinned commit's; it sits at the crate root because the
//! other methods that need R's optimisers will share it.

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

/// The settings of [`optim_bfgs`]: R's `optim(control = )` for `method = "BFGS"`, with R's
/// defaults.
#[derive(Debug, Clone, PartialEq)]
pub struct BfgsControl {
    /// `maxit`: the most iterations. Default 100.
    pub maxit: usize,
    /// `reltol`: stop when an iteration lowers the value by less than `reltol * (|value| +
    /// reltol)`. Default `sqrt(.Machine$double.eps)`, 2^-26.
    pub reltol: f64,
    /// `abstol`: stop when the value falls to `abstol`. Default `-Inf`.
    pub abstol: f64,
    /// `ndeps`: the steps of the central differences that estimate the gradient, one per
    /// parameter (empty: R's default, 1e-3 for each).
    pub ndeps: Vec<f64>,
}

impl Default for BfgsControl {
    fn default() -> Self {
        Self {
            maxit: 100,
            // sqrt(.Machine$double.eps): exactly 2^-26
            reltol: 1.490_116_119_384_765_6e-8,
            abstol: f64::NEG_INFINITY,
            ndeps: Vec::new(),
        }
    }
}

/// What [`optim_bfgs`] returns: R's `optim()` list.
#[derive(Debug, Clone, PartialEq)]
pub struct BfgsResult {
    /// `par`: the point found.
    pub par: Vec<f64>,
    /// `value`: the function there.
    pub value: f64,
    /// `counts["function"]`: the calls of the function, without those for the gradient.
    pub fncount: usize,
    /// `counts["gradient"]`: the gradients computed.
    pub grcount: usize,
    /// `convergence`: 0, or 1 when `maxit` was reached.
    pub convergence: i32,
}

/// `stepredn`, `acctol` and `reltest` of `vmmin` (`src/appl/optim.c`).
const STEPREDN: f64 = 0.2;
const ACCTOL: f64 = 0.0001;
const RELTEST: f64 = 10.0;

/// R's `optim(par, fn, method = "BFGS", control = control)` without a gradient function, and
/// with `fnscale = 1` and `parscale = 1` (R's defaults): Nash's variable-metric method
/// (`vmmin`), the gradient from central differences (`fmingr`: `(f(p + e) - f(p - e)) / (2
/// e)`, one parameter at a time, `e = ndeps`).
///
/// An error from `f` stops the search and is returned, as an R error in `fn` stops `optim`.
///
/// # Errors
/// R's stops, as [`Error::OptimStopped`] with R's message: a value that is not finite at
/// `par` ("initial value in 'vmmin' is not finite"), a point that is not finite ("non-finite
/// value supplied by optim"), a central difference that is not finite ("non-finite
/// finite-difference value \[i\]"), `ndeps` of the wrong length ("'ndeps' is of the wrong
/// length").
pub fn optim_bfgs<E>(
    par: &[f64],
    mut f: impl FnMut(&[f64]) -> std::result::Result<f64, E>,
    control: &BfgsControl,
) -> std::result::Result<BfgsResult, E>
where
    E: From<Error>,
{
    let n = par.len();
    let ndeps = if control.ndeps.is_empty() {
        vec![1e-3; n]
    } else {
        control.ndeps.clone()
    };
    if ndeps.len() != n {
        return Err(Error::OptimStopped("'ndeps' is of the wrong length".into()).into());
    }
    // fminfn: the point must be finite; val = f(p * parscale) / fnscale
    let mut fminfn = |p: &[f64]| -> std::result::Result<f64, E> {
        if p.iter().any(|v| !v.is_finite()) {
            return Err(Error::OptimStopped("non-finite value supplied by optim".into()).into());
        }
        f(p)
    };
    let mut b = par.to_vec();
    let mut x = b.clone();

    // vmmin (src/appl/optim.c), with mask all 1 (l[i] = i)
    let maxit = control.maxit;
    if maxit == 0 {
        let value = fminfn(&b)?;
        return Ok(BfgsResult {
            par: b,
            value,
            fncount: 0,
            grcount: 0,
            convergence: 0,
        });
    }
    let mut g = vec![0.0; n];
    let mut t = vec![0.0; n];
    let mut xx = vec![0.0; n];
    let mut c = vec![0.0; n];
    // B: the lower triangle of the inverse Hessian approximation
    let mut bm = vec![vec![0.0; n]; n];
    let mut f_val = fminfn(&b)?;
    if !f_val.is_finite() {
        return Err(Error::OptimStopped("initial value in 'vmmin' is not finite".into()).into());
    }
    let mut fmin = f_val;
    let mut funcount = 1;
    let mut gradcount = 1;
    fmingr(&mut fminfn, &b, &mut x, &ndeps, &mut g)?;
    let mut iter = 1;
    let mut ilast = gradcount;
    let mut count;

    loop {
        if ilast == gradcount {
            for (i, row) in bm.iter_mut().enumerate() {
                for v in row.iter_mut().take(i) {
                    *v = 0.0;
                }
                row[i] = 1.0;
            }
        }
        xx.copy_from_slice(&b);
        c.copy_from_slice(&g);
        let mut gradproj = 0.0;
        for i in 0..n {
            let mut s = 0.0;
            for j in 0..=i {
                s -= bm[i][j] * g[j];
            }
            for j in (i + 1)..n {
                s -= bm[j][i] * g[j];
            }
            t[i] = s;
            gradproj += s * g[i];
        }

        if gradproj < 0.0 {
            // search direction is downhill
            let mut steplength = 1.0;
            let mut accpoint = false;
            loop {
                count = 0;
                for i in 0..n {
                    b[i] = xx[i] + steplength * t[i];
                    #[allow(clippy::float_cmp)] // vmmin compares exactly
                    if RELTEST + xx[i] == RELTEST + b[i] {
                        // no change
                        count += 1;
                    }
                }
                if count < n {
                    f_val = fminfn(&b)?;
                    funcount += 1;
                    accpoint = f_val.is_finite() && f_val <= fmin + gradproj * steplength * ACCTOL;
                    if !accpoint {
                        steplength *= STEPREDN;
                    }
                }
                if count == n || accpoint {
                    break;
                }
            }
            let enough = f_val > control.abstol
                && (f_val - fmin).abs() > control.reltol * (fmin.abs() + control.reltol);
            // stop if value if small or if relative change is low
            if !enough {
                count = n;
                fmin = f_val;
            }
            if count < n {
                // making progress
                fmin = f_val;
                fmingr(&mut fminfn, &b, &mut x, &ndeps, &mut g)?;
                gradcount += 1;
                iter += 1;
                let mut d1 = 0.0;
                for i in 0..n {
                    t[i] *= steplength;
                    c[i] = g[i] - c[i];
                    d1 += t[i] * c[i];
                }
                if d1 > 0.0 {
                    let mut d2 = 0.0;
                    for i in 0..n {
                        let mut s = 0.0;
                        for j in 0..=i {
                            s += bm[i][j] * c[j];
                        }
                        for j in (i + 1)..n {
                            s += bm[j][i] * c[j];
                        }
                        xx[i] = s;
                        d2 += s * c[i];
                    }
                    d2 = 1.0 + d2 / d1;
                    for i in 0..n {
                        for j in 0..=i {
                            bm[i][j] += (d2 * t[i] * t[j] - xx[i] * t[j] - t[i] * xx[j]) / d1;
                        }
                    }
                } else {
                    // D1 < 0
                    ilast = gradcount;
                }
            } else if ilast < gradcount {
                // no progress
                count = 0;
                ilast = gradcount;
            }
        } else {
            // uphill search
            count = 0;
            if ilast == gradcount {
                count = n;
            } else {
                ilast = gradcount;
            }
            // Resets unless has just been reset
        }
        if iter >= maxit {
            break;
        }
        if gradcount - ilast > 2 * n {
            ilast = gradcount; // periodic restart
        }
        if count == n && ilast == gradcount {
            break;
        }
    }
    Ok(BfgsResult {
        par: b,
        value: fmin,
        fncount: funcount,
        grcount: gradcount,
        convergence: i32::from(iter >= maxit),
    })
}

/// `fmingr` (`src/library/stats/src/optim.c`) without a gradient function: `df[i] = (f(p +
/// e_i) - f(p - e_i)) / (2 e_i)`, changing one coordinate of a copy `x` of `p` at a time and
/// restoring it.
fn fmingr<E>(
    f: &mut impl FnMut(&[f64]) -> std::result::Result<f64, E>,
    p: &[f64],
    x: &mut [f64],
    ndeps: &[f64],
    df: &mut [f64],
) -> std::result::Result<(), E>
where
    E: From<Error>,
{
    x.copy_from_slice(p);
    for i in 0..p.len() {
        let eps = ndeps[i];
        x[i] = p[i] + eps;
        let val1 = f(x)?;
        x[i] = p[i] - eps;
        let val2 = f(x)?;
        df[i] = (val1 - val2) / (2.0 * eps);
        if !df[i].is_finite() {
            return Err(Error::OptimStopped(format!(
                "non-finite finite-difference value [{}]",
                i + 1
            ))
            .into());
        }
        x[i] = p[i];
    }
    Ok(())
}

#[cfg(test)]
#[allow(clippy::float_cmp, clippy::excessive_precision)] // R's values, written with %.17g
mod tests {
    use super::*;
    use crate::error::Result;
    use crate::rnum::CMath;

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
        assert_eq!(DEFAULT_TOL, f64::EPSILON.c_pow(0.25));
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

    /// Rosenbrock's function, `optim`'s example.
    fn fr(x: &[f64]) -> Result<f64> {
        Ok(100.0 * (x[1] - x[0] * x[0]).powi(2) + (1.0 - x[0]).powi(2))
    }

    fn bfgs(
        par: &[f64],
        f: impl FnMut(&[f64]) -> Result<f64>,
        control: &BfgsControl,
    ) -> (Vec<f64>, f64, usize, usize, i32) {
        let o = optim_bfgs(par, f, control).unwrap();
        (o.par, o.value, o.fncount, o.grcount, o.convergence)
    }

    #[test]
    fn bfgs_matches_r_on_rosenbrock() {
        // optim(c(-1.2, 1), fr, method = "BFGS")
        assert_eq!(
            bfgs(&[-1.2, 1.0], fr, &BfgsControl::default()),
            (
                vec![0.99980443323139745, 0.99960838062348123],
                3.8273827561079511e-08,
                118,
                38,
                0
            )
        );
        // control = list(maxit = 10): stops early, convergence 1
        let control = BfgsControl {
            maxit: 10,
            ..BfgsControl::default()
        };
        assert_eq!(
            bfgs(&[-1.2, 1.0], fr, &control),
            (
                vec![-0.060631702892768591, -0.045831408426261225],
                1.3700399720123855,
                26,
                10,
                1
            )
        );
    }

    #[test]
    fn bfgs_matches_r_on_a_quadratic() {
        // optim(c(0, 0, 0), function(x) sum((x - c(1, 2, 3))^2 * c(1, 10, 100)),
        //       method = "BFGS")
        let q = |x: &[f64]| {
            let t: Vec<f64> = [(x[0] - 1.0, 1.0), (x[1] - 2.0, 10.0), (x[2] - 3.0, 100.0)]
                .iter()
                .map(|&(d, w)| d * d * w)
                .collect();
            Ok(crate::rnum::sum(t))
        };
        assert_eq!(
            bfgs(&[0.0, 0.0, 0.0], q, &BfgsControl::default()),
            (
                vec![0.99999999945252305, 1.9999999999724194, 2.9999999999949161],
                3.0992574602676909e-19,
                37,
                14,
                0
            )
        );
    }

    #[test]
    fn bfgs_stops_where_r_stops() {
        let control = BfgsControl::default();
        assert_eq!(
            optim_bfgs(&[0.0, 0.0], |_| Ok::<_, Error>(f64::INFINITY), &control),
            Err(Error::OptimStopped(
                "initial value in 'vmmin' is not finite".into()
            ))
        );
        // NA away from the start: the central difference of the first parameter
        assert_eq!(
            optim_bfgs(
                &[0.0, 0.0],
                |x| Ok::<_, Error>(if x[0] > 0.0 { f64::NAN } else { 1.0 }),
                &control
            ),
            Err(Error::OptimStopped(
                "non-finite finite-difference value [1]".into()
            ))
        );
        let control = BfgsControl {
            ndeps: vec![1e-3],
            ..BfgsControl::default()
        };
        assert_eq!(
            optim_bfgs(&[0.0, 0.0], fr, &control),
            Err(Error::OptimStopped("'ndeps' is of the wrong length".into()))
        );
    }
}
