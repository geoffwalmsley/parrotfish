//! Total mortality Z from the catch curve: TropFishR's `catchCurve` (`R/catchCurve.R` at the
//! pinned commit) for length-frequency data ([`catch_curve`]), with its selection ogive
//! (`calc_ogive`), and for age composition data ([`catch_curve_age`]).
//!
//! The catch of each length class is set against the relative age of the class: the age at its
//! mid-length (`t_midL`), with `ln(C/dt)`, `dt` the time the fish take to grow through the
//! class; or, for the cumulative catch curve, `ln(Linf - L)` of its lower length, with the
//! logarithm of the catch of that class and every larger one. Z is the slope of a straight line
//! through the points the user chooses (`reg_int`, or `auto`), fitted with R's `lm()`
//! ([`crate::rstats::lm_line`]); its confidence interval takes R's `qt()`
//! ([`crate::rstats::qt`]). The ages come from the inverse of the VBGF
//! ([`crate::growth::age_at_length`]), seasonal when `C` is not 0.
//!
//! With `binSize` ([`CatchCurveOptions::bin_size`]) the length classes are first re-binned as
//! TropFishR's internal `rebinCatch` does it.
//!
//! For age composition data (`param$age`), the catch of each age is set against the age:
//! `ln(C/dt)` against `t + dt/2`, `dt` the step to the next age; for the cumulative catch curve,
//! `ln` of the catch of that age and every older one against `t`; and, for a catch matrix
//! without `catch_columns` (the catch curve with constant parameter system), `ln C` of the
//! cohort on the matrix's diagonal against `t`.
//!
//! `boot` is [`catch_curve_boot()`](crate::mortality::catch_curve_boot()). Not ported: choosing the points on a plot
//! (`identify()`) and the plot. The R behaviours reproduced on purpose are listed in
//! TECHNICAL.md, "catchCurve".

use crate::rnum::CMath;
use ndarray::{Array2, ArrayView2, Axis};

use crate::error::{Error, Result};
use crate::growth::{VbgfParams, age_at_length};
use crate::rstats::{LineFit, lm_line, qt};
use crate::{rformat, rnum};

/// The catch: R's `param$catch`.
#[derive(Debug, Clone, Copy)]
pub enum Catch<'a> {
    /// A catch vector: one catch per length or age class.
    Vector(&'a [f64]),
    /// A catch matrix: a row per length or age class, a column per sample (or year).
    /// `catchCurve` takes the columns in [`CatchCurveOptions::catch_columns`]; without them,
    /// it stops for length data, and takes the catch curve with constant parameter system for
    /// age data.
    Matrix(ArrayView2<'a, f64>),
    /// A catch data frame (R's `data.frame`, as `whiting`'s catch): as [`Catch::Matrix`],
    /// except in the cumulative catch curve with constant parameter system of age data, where
    /// R's `rev()` reverses a data frame's columns and a matrix's values
    /// ([`catch_curve_age`]).
    Frame(ArrayView2<'a, f64>),
}

/// The age classes of age composition data: R's `param$age`, which `catchCurve` reads as
/// text (`as.character`), up to a `+` (a plus group, such as `7+`).
#[derive(Debug, Clone, Copy)]
pub enum AgeClasses<'a> {
    /// Numeric ages, which R writes to 15 significant digits first (so `1e5`, written
    /// `1e+05`, is cut to `1e` and missing).
    Numeric(&'a [f64]),
    /// Ages as text, such as `whiting`'s `"0"`, ..., `"7+"`.
    Labels(&'a [&'a str]),
}

/// The growth parameters `catchCurve` takes from the data (`R/catchCurve.R`, lines 353-365):
/// from `param$par` if the data has it, else from `param` itself.
///
/// `catchCurve` passes only these to `VBGF`: so `D` is 1, and a `t_anchor` in the data is not
/// used.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CatchCurveGrowth {
    /// `Linf`. NaN (R's NA or a missing `Linf`) stops the catch curve.
    pub linf: f64,
    /// `K`. NaN stops the catch curve.
    pub k: f64,
    /// `t0`: R's default 0.
    pub t0: f64,
    /// `C`, the amplitude of the seasonal oscillation: R's default 0 (no oscillation).
    pub c: f64,
    /// `ts`, the summer point: R's default 0.
    pub ts: f64,
}

impl CatchCurveGrowth {
    /// `Linf` and `K`, with R's defaults for the others: `t0 = 0`, `C = 0`, `ts = 0`.
    pub fn new(linf: f64, k: f64) -> Self {
        Self {
            linf,
            k,
            t0: 0.0,
            c: 0.0,
            ts: 0.0,
        }
    }

    fn vbgf(&self) -> VbgfParams {
        VbgfParams {
            t0: self.t0,
            c: self.c,
            ts: self.ts,
            ..VbgfParams::new(self.linf, self.k)
        }
    }
}

/// The points each regression line goes through: R's `reg_int` (with `reg_num`) or `auto`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum RegressionPoints {
    /// A regression line per pair: its first and last point, 0-based, in either order (R's
    /// `reg_int`, counted from 1; `reg_num` is the number of pairs).
    Lines(Vec<(usize, usize)>),
    /// One line, from the point after the highest to the last point above 0.2 (R's `auto =
    /// TRUE`).
    Auto,
}

/// The arguments of `catchCurve` besides the data.
#[derive(Debug, Clone, PartialEq)]
pub struct CatchCurveOptions {
    /// `catch_columns`: the columns of a catch matrix to use, 0-based; several are summed.
    /// `None` (or empty) for a catch vector. R's default `NA`.
    pub catch_columns: Option<Vec<usize>>,
    /// `cumulative`: the cumulative catch curve. R's default `FALSE`.
    pub cumulative: bool,
    /// `calc_ogive`: also estimate the selection ogive. R's default `FALSE`.
    pub calc_ogive: bool,
    /// `reg_int`, `reg_num` and `auto`: the points of the regression lines.
    pub points: RegressionPoints,
    /// `param$M`, natural mortality, if the data has a single one: each line's fishing
    /// mortality is then `Z - M`.
    pub m: Option<f64>,
    /// `binSize`: re-bin the length classes into classes this wide, from 0, before anything
    /// else (TropFishR's `rebinCatch`). `None` or NaN (R's default `NA`) keeps the classes.
    pub bin_size: Option<f64>,
}

impl CatchCurveOptions {
    /// One regression line through the given points (0-based), with R's defaults otherwise.
    pub fn new(points: RegressionPoints) -> Self {
        Self {
            catch_columns: None,
            cumulative: false,
            calc_ogive: false,
            points,
            m: None,
            bin_size: None,
        }
    }
}

impl Default for CatchCurveOptions {
    /// R's defaults, with `auto = TRUE` for the points of the regression line: R's own default
    /// chooses them on a plot (`identify()`), which Rust has no counterpart of.
    fn default() -> Self {
        Self::new(RegressionPoints::Auto)
    }
}

/// The length classes and catch after re-binning ([`CatchCurveOptions::bin_size`]): R's
/// result's `midLengths` and `catch`.
#[derive(Debug, Clone, PartialEq)]
pub struct Rebinned {
    /// The mid-lengths of the new classes, `binSize` wide from 0, without the empty classes at
    /// both ends.
    pub mid_lengths: Vec<f64>,
    /// The catch of each new class: a row per class, a column per sample (one column for a
    /// catch vector). A class with a missing (NaN) catch has a missing catch.
    pub catch: Array2<f64>,
    /// Whether the catch was a vector, as R's result keeps it.
    pub vector: bool,
}

/// A regression line of the catch curve and the mortality it gives.
#[derive(Debug, Clone, PartialEq)]
pub struct RegressionLine {
    /// The points of the line, 0-based, as R's result gives them (`reg_int`): the first and
    /// the last, sorted, for [`RegressionPoints::Lines`]; for `auto`, the point after each
    /// highest point and each point with the largest age above 0.2, the first two of which make
    /// the line (from the first to the second, so possibly downwards, and one past the last
    /// point, which R's data frame gives as a missing row).
    pub points: Vec<usize>,
    /// The fit: R's `lm(yvar ~ xvar)` and `summary()` of it.
    pub fit: LineFit,
    /// `summary(lm)$coefficients[1]`: the intercept.
    pub intercept: f64,
    /// `summary(lm)$coefficients[2]`: the slope, or the intercept's standard error when the
    /// line has a single point or every age alike (R indexes the matrix as a vector).
    pub slope: f64,
    /// `summary(lm)$coefficients[4]`: the slope's standard error (or, as for `slope`, the
    /// intercept's p-value).
    pub se_slope: f64,
    /// `Z`: `abs(slope)`, times `K` for the cumulative catch curve.
    pub z: f64,
    /// `se`: `abs(se_slope)`, times `K` for the cumulative catch curve.
    pub se: f64,
    /// `confidenceInt`: `abs(slope) -/+ abs(se_slope) * qt(0.975, df)` with the residual degrees
    /// of freedom; not times `K` for the cumulative catch curve, as in R.
    pub conf_int: [f64; 2],
    /// `FM`: `Z - M` when the data has `M`.
    pub fm: Option<f64>,
}

/// The selection ogive (`calc_ogive = TRUE`), from the points below the regression line with
/// the smallest point.
#[derive(Debug, Clone, PartialEq)]
pub struct SelectionOgive {
    /// `intercept`: the intercept of the last regression line (R keeps the loop's last).
    pub intercept: f64,
    /// The fit of `ln(1/Sobs - 1)` against the ages: R's `linear_mod_sel`.
    pub fit: LineFit,
    /// `T1`: the fit's `coefficients[1]`.
    pub t1: f64,
    /// `T2`: `abs()` of the fit's `coefficients[2]`.
    pub t2: f64,
    /// `Sobs`: the observed selection of each point before the line's first.
    pub sobs: Vec<f64>,
    /// `ln_1_S_1`: `log(1/Sobs - 1)`, every value that is not finite replaced by NaN (R's NA).
    pub ln_1_s_1: Vec<f64>,
    /// `Sest`: the estimated selection of each point, `1/(1 + exp(T1 - T2 * x))`.
    pub sest: Vec<f64>,
    /// `t50`: `T1/T2`.
    pub t50: f64,
    /// `t75`: `(T1 + log(3))/T2`.
    pub t75: f64,
    /// `t95`: `(T1 - log(1/0.95 - 1))/T2`.
    pub t95: f64,
    /// `L50`: the length at `t50`, `Linf * (1 - exp(-K * (t50 - t0)))`; `None` for age data,
    /// whose result has no `L50`.
    pub l50: Option<f64>,
    /// `L75`: the length at `t75`; `None` for age data.
    pub l75: Option<f64>,
    /// `L95`: the length at `t95`; `None` for age data.
    pub l95: Option<f64>,
}

/// R's warning when the selection ogive cannot be estimated (`R/catchCurve.R`, lines 650-651).
pub const OGIVE_NOT_ESTIMATED: &str = "The selection ogive could not be estimated: fewer than two length or age classes below the regression interval have an observed selectivity between 0 and 1. The selection parameters (t50, L50, ...) are NA. Try a regression interval (reg_int) that starts at a larger length or age.";

impl SelectionOgive {
    /// R's warning, [`OGIVE_NOT_ESTIMATED`], when fewer than two classes below the regression
    /// line have a finite `ln_1_S_1` and age (`sum(is.finite(ln_1_S_1) & is.finite(t_ogive)) <
    /// 2`): the regression then has one case, and the selection parameters are NaN (R's NA).
    /// With none, R warns too, but `lm()` stops ([`Error::RegressionNoCases`]).
    pub fn warning(&self) -> Option<&'static str> {
        // lm() succeeded, so every case it kept is finite: fit.cases is R's count
        (self.fit.cases < 2).then_some(OGIVE_NOT_ESTIMATED)
    }
}

/// The result of [`catch_curve`] and [`catch_curve_age`].
#[derive(Debug, Clone, PartialEq)]
pub struct CatchCurve {
    /// The points' x: the relative age at each mid-length (`t_midL`), or for the cumulative
    /// catch curve `ln(Linf - L)` of each lower length (`ln_Linf_L`). For age data `t + dt/2`
    /// (`tplusdt_2`), or for the cumulative catch curve and the constant parameter system the
    /// age `t` (`tplusdt_2` or `classes.num`).
    pub x: Vec<f64>,
    /// The points' y: `ln(C/dt)` (`lnC_dt`, NaN where not finite), or for the cumulative catch
    /// curve `ln C(L, Linf)` (`lnC`). For age data `ln(C/dt)` (`lnC_dt`, infinite values
    /// kept), or for the cumulative catch curve and the constant parameter system `ln C(t,
    /// inf)` (`lnC`).
    pub y: Vec<f64>,
    /// The regression lines, in the order given.
    pub lines: Vec<RegressionLine>,
    /// The selection ogive, with `calc_ogive`.
    pub ogive: Option<SelectionOgive>,
    /// The re-binned length classes and catch, with [`CatchCurveOptions::bin_size`].
    pub rebinned: Option<Rebinned>,
}

/// The length-converted catch curve: TropFishR's `catchCurve(param, catch_columns, cumulative,
/// calc_ogive, reg_int, reg_num, auto, binSize)` (`R/catchCurve.R`) for length-frequency data
/// (`param$midLengths`), without the plot.
///
/// Fails as R stops, in R's order: re-binning ([`CatchCurveOptions::bin_size`]) a single length
/// class, with a `bin_size` below the width of the first class, mid-lengths that are not finite
/// or are negative, or a catch of another length than the mid-lengths; with `catch_columns`
/// for a catch vector or beyond the matrix, a catch matrix without `catch_columns`, a catch of
/// another length than the mid-lengths, a missing `Linf` or `K`, lengths `VBGF` cannot convert to ages (a single length
/// class, for one), points of a regression line beyond the catch curve or equal, no point for
/// `auto`, a regression `lm()` cannot fit, and a selection ogive for the cumulative catch
/// curve. Rust also rejects empty mid-lengths, an empty list of lines and a `bin_size` that is
/// not positive.
pub fn catch_curve(
    mid_lengths: &[f64],
    catch: Catch<'_>,
    growth: &CatchCurveGrowth,
    options: &CatchCurveOptions,
) -> Result<CatchCurve> {
    if mid_lengths.is_empty() {
        return Err(Error::EmptyData {
            n_lengths: 0,
            n_samples: n_samples(catch),
        });
    }
    // Lines 262-269: if(!is.na(binSize)) { rb <- rebinCatch(res$midLengths, res$catch,
    // binSize); res$midLengths <- rb$midLengths; res$catch <- rb$catch }
    let rebinned = match options.bin_size.filter(|b| !b.is_nan()) {
        Some(bin_size) => Some(rebin_catch(mid_lengths, catch, bin_size)?),
        None => None,
    };
    let mut res = match &rebinned {
        Some(rb) if rb.vector => {
            let v = rb
                .catch
                .as_slice()
                .expect("a new one-column array is contiguous");
            catch_curve_classes(&rb.mid_lengths, Catch::Vector(v), growth, options)?
        }
        Some(rb) => catch_curve_classes(
            &rb.mid_lengths,
            Catch::Matrix(rb.catch.view()),
            growth,
            options,
        )?,
        None => catch_curve_classes(mid_lengths, catch, growth, options)?,
    };
    res.rebinned = rebinned;
    Ok(res)
}

/// [`catch_curve`] from line 271 on, once the classes are re-binned.
fn catch_curve_classes(
    mid_lengths: &[f64],
    catch: Catch<'_>,
    growth: &CatchCurveGrowth,
    options: &CatchCurveOptions,
) -> Result<CatchCurve> {
    let classes_num = length_classes(mid_lengths);

    let columns = checked_catch_columns(catch, options)?;

    // The catch vector: the column, or the sum of the columns, and for the cumulative catch
    // curve rev(cumsum(rev(.))). A matrix without catch_columns is R's constant parameter
    // system, which stops for length data.
    let catch: Vec<f64> = match (catch, columns) {
        (Catch::Vector(v), _) => v.to_vec(),
        (Catch::Matrix(_) | Catch::Frame(_), None) => {
            return Err(Error::CatchMatrixWithoutColumns);
        }
        (Catch::Matrix(m) | Catch::Frame(m), Some(columns)) => column_catch(m, columns),
    };
    let catch = if options.cumulative {
        rev_cumsum(&catch)
    } else {
        catch
    };
    // if(length(classes) != length(catch)) stop("Age/length classes and catch vector do not
    // have the same length!")
    if catch.len() != classes_num.len() {
        return Err(Error::CatchLengthMismatch {
            classes: classes_num.len(),
            catch: catch.len(),
        });
    }

    // if(is.null(Linf) || is.null(K) || any(is.na(c(Linf, K)))) stop(...)
    let CatchCurveGrowth { linf, k, .. } = *growth;
    if linf.is_nan() || k.is_nan() {
        return Err(Error::MissingGrowthParameters);
    }
    let vbgf = growth.vbgf();

    // interval <- midLengths[2] - midLengths[1]; lowerLengths <- midLengths - (interval / 2)
    let midl = &classes_num;
    let n = midl.len();
    let interval = if n > 1 { midl[1] - midl[0] } else { f64::NAN };
    let lower: Vec<f64> = midl.iter().map(|&l| l - interval / 2.0).collect();
    // t_L1 <- VBGF(param = list(Linf, K, t0, C, ts), L = lowerLengths)
    let t_l1 = age_at_length(&vbgf, &lower)?;
    // dt[x1] <- t_L1[x1+1] - t_L1[x1]; the last NA
    let dt: Vec<f64> = (0..n)
        .map(|i| {
            if i + 1 < n {
                t_l1[i + 1] - t_l1[i]
            } else {
                f64::NAN
            }
        })
        .collect();
    // ln_Linf_L <- log(Linf - lowerLengths)
    let ln_linf_l: Vec<f64> = lower.iter().map(|&l| (linf - l).c_log()).collect();
    // t_midL <- VBGF(param = list(Linf, K, t0, C, ts), L = midLengths)
    let t_mid_l = age_at_length(&vbgf, midl)?;

    let (xvar, yvar) = if options.cumulative {
        // lnC <- log(catch)
        let ln_c: Vec<f64> = catch.iter().map(|c| c.c_log()).collect();
        (ln_linf_l, ln_c)
    } else {
        // lnC_dt <- log(catch / dt); lnC_dt[which(!is.finite(lnC_dt))] <- NA
        let ln_c_dt: Vec<f64> = catch
            .iter()
            .zip(&dt)
            .map(|(c, d)| {
                let y = (c / d).c_log();
                if y.is_finite() { y } else { f64::NAN }
            })
            .collect();
        (t_mid_l, ln_c_dt)
    };

    // Z and its standard error times K for the cumulative catch curve of length data
    let z_factor = options.cumulative.then_some(k);
    let (cutters, lines) = regression_lines(&xvar, &yvar, options, z_factor)?;

    if options.calc_ogive && options.cumulative {
        return Err(Error::OgiveWithCumulative);
    }
    let ogive = if options.calc_ogive {
        Some(selection_ogive(
            &cutters,
            &lines,
            &xvar,
            &dt,
            &catch,
            Some(growth),
        )?)
    } else {
        None
    };
    Ok(CatchCurve {
        x: xvar,
        y: yvar,
        lines,
        ogive,
        rebinned: None,
    })
}

/// The text of a class up to its first `+`, as a number: `as.numeric(do.call(rbind,
/// strsplit(classes, split = "\\+"))[, 1])` for one class, NaN where R gives NA.
fn first_number(class: &str) -> f64 {
    let first = class.split('+').next().unwrap_or_default();
    rformat::as_numeric(first).unwrap_or(f64::NAN)
}

/// `classes <- as.character(res$midLengths); classes.num <- as.numeric(do.call(rbind,
/// strsplit(classes, split = "\\+"))[, 1])` (`catchCurve`, `Z_BevertonHolt`,
/// `powell_wetherall`): the mid-lengths to 15 significant digits, and NA for those R writes
/// with a positive exponent ("1e+05" splits into "1e" and "05").
pub(super) fn length_classes(mid_lengths: &[f64]) -> Vec<f64> {
    mid_lengths
        .iter()
        .map(|&l| first_number(&rformat::as_character(l)))
        .collect()
}

/// The same of `res$age` (`catchCurve`, `Z_BevertonHolt`): the text up to the first +, so
/// "7+" is 7 and "+7" is NA ("" and "7"). `strsplit("", ...)` is `character(0)`, which `rbind`
/// drops, so the ages no longer line up with the catch: Rust rejects an empty label
/// ([`Error::EmptyAgeLabel`]).
pub(super) fn age_classes(ages: AgeClasses<'_>) -> Result<Vec<f64>> {
    Ok(match ages {
        AgeClasses::Numeric(ages) => ages
            .iter()
            .map(|&a| first_number(&rformat::as_character(a)))
            .collect(),
        AgeClasses::Labels(labels) => {
            if let Some(index) = labels.iter().position(|l| l.is_empty()) {
                return Err(Error::EmptyAgeLabel { index });
            }
            labels.iter().map(|l| first_number(l)).collect()
        }
    })
}

/// The number of samples (columns) of the catch.
pub(super) fn n_samples(catch: Catch<'_>) -> usize {
    match catch {
        Catch::Vector(_) => 1,
        Catch::Matrix(m) | Catch::Frame(m) => m.ncols(),
    }
}

/// `catch_columns` (lines 277-286), checked: `None` for R's `NA` (or an empty vector, whose
/// `catch_columns[1]` is NA). They require a catch matrix, and columns in it.
fn checked_catch_columns<'o>(
    catch: Catch<'_>,
    options: &'o CatchCurveOptions,
) -> Result<Option<&'o [usize]>> {
    let columns = options
        .catch_columns
        .as_deref()
        .filter(|columns| !columns.is_empty());
    if let Some(columns) = columns {
        let (Catch::Matrix(matrix) | Catch::Frame(matrix)) = catch else {
            return Err(Error::CatchColumnsWithVector);
        };
        if let Some(&column) = columns.iter().find(|&&c| c >= matrix.ncols()) {
            return Err(Error::InvalidCatchColumn {
                column,
                ncol: matrix.ncols(),
            });
        }
    }
    Ok(columns)
}

/// `res$catch[, catch_columns]`: the column as it is, or the sum of the columns
/// (`rowSums(na.rm = TRUE)`, in the order given).
pub(super) fn column_catch(m: ArrayView2<'_, f64>, columns: &[usize]) -> Vec<f64> {
    match columns {
        [column] => m.column(*column).to_vec(),
        _ => (0..m.nrows())
            .map(|i| rnum::sum(columns.iter().map(|&j| m[[i, j]]).filter(|v| !v.is_nan())))
            .collect(),
    }
}

/// `rev(cumsum(rev(x)))`: the catch of each class and every larger (or older) one.
fn rev_cumsum(x: &[f64]) -> Vec<f64> {
    let reversed: Vec<f64> = x.iter().rev().copied().collect();
    let mut cum = rnum::cumsum(&reversed);
    cum.reverse();
    cum
}

/// The regression lines (lines 479-589): the points of each line (`cutterList`), and the fit
/// and mortality of each. `z_factor` is `K` for the cumulative catch curve of length data,
/// which multiplies Z and its standard error (not the confidence interval).
fn regression_lines(
    xvar: &[f64],
    yvar: &[f64],
    options: &CatchCurveOptions,
    z_factor: Option<f64>,
) -> Result<(Vec<Vec<usize>>, Vec<RegressionLine>)> {
    let n = xvar.len();
    // The points of each line (cutterList), and the rows each regression takes.
    let cutters: Vec<Vec<usize>> = match &options.points {
        RegressionPoints::Lines(lines) => {
            if lines.is_empty() {
                return Err(Error::NoRegressionLine);
            }
            // checkRegInt: every line is checked, then sorted
            lines
                .iter()
                .map(|&(first, last)| {
                    if first >= n || last >= n || first == last {
                        Err(Error::InvalidRegressionPoints {
                            first,
                            last,
                            points: n,
                        })
                    } else {
                        Ok(vec![first.min(last), first.max(last)])
                    }
                })
                .collect::<Result<_>>()?
        }
        RegressionPoints::Auto => vec![auto_points(xvar, yvar)],
    };

    let mut lines = Vec::with_capacity(cutters.len());
    for cutter in &cutters {
        // df.CC.cut <- df.CC[cutter[1]:cutter[2], ]: in either direction, a row of NA
        // beyond the last point; lm(yvar ~ xvar, data = df.CC.cut)
        // fewer than two points (auto): cutter[2] is NA, and a:NA stops R ("NA/NaN argument")
        let [a, b, ..] = cutter[..] else {
            return Err(Error::AutoRegressionFailed);
        };
        let rows: Vec<usize> = if a <= b {
            (a..=b).collect()
        } else {
            (b..=a).rev().collect()
        };
        let at = |v: &[f64], i: usize| v.get(i).copied().unwrap_or(f64::NAN);
        let x: Vec<f64> = rows.iter().map(|&i| at(xvar, i)).collect();
        let y: Vec<f64> = rows.iter().map(|&i| at(yvar, i)).collect();
        let fit = lm_line(&x, &y)?;
        let intercept = fit.summary_coefficient(1);
        let slope = fit.summary_coefficient(2);
        let se_slope = fit.summary_coefficient(4);
        let mut z = slope.abs();
        let mut se = se_slope.abs();
        // confi <- abs(se_slope_lm1) * qt(0.975, sum_lm1$df[2])
        #[allow(clippy::cast_precision_loss)] // a count of points, far below 2^53
        let df = fit.df_residual as f64;
        let confi = se_slope.abs() * qt(0.975, df, true, false);
        let conf_int = [z + -confi, z + confi];
        // if(cumulative & "midLengths" %in% names(res)) { Z_lm1 <- Z_lm1 * K; SE_Z_lm1 <- ... }
        if let Some(k) = z_factor {
            z *= k;
            se *= k;
        }
        lines.push(RegressionLine {
            points: cutter.clone(),
            fit,
            intercept,
            slope,
            se_slope,
            z,
            se,
            conf_int,
            fm: options.m.map(|m| z - m),
        });
    }
    Ok((cutters, lines))
}

/// The catch curve of age composition data: TropFishR's `catchCurve(param, catch_columns,
/// cumulative, calc_ogive, reg_int, reg_num, auto)` (`R/catchCurve.R`) for `param$age`, without
/// the plot.
///
/// Three catch curves, as R chooses them:
/// - a catch vector, or the columns `catch_columns` of a catch matrix: `ln(C/dt)` against `t +
///   dt/2` (lines 423-461), `dt` the step to the next age (missing for the last);
/// - with `cumulative`: `ln` of the catch of each age and every older one against `t`;
/// - a catch matrix without `catch_columns`, the catch curve with constant parameter system
///   (lines 288-337): the cohort on the matrix's diagonal (row `i`, column `i`), missing for
///   the ages beyond it, `ln C` against `t`, and `dt` the first step for every age. With
///   `cumulative`, R takes the cohort of `rev(cumsum(rev(catch)))`: for a
///   [`Catch::Frame`], `rev()` reverses the columns, so each column is summed from the
///   youngest age down; for a [`Catch::Matrix`], `rev()` flattens it, so the cohort is the sum
///   of the whole matrix, followed by missing values.
///
/// Unlike the length-converted catch curve, an infinite `ln(C/dt)` (no catch) stays infinite,
/// and the regression stops at it; Z is not multiplied by anything for the cumulative catch
/// curve. [`CatchCurveOptions::m`] gives the fishing mortality as for length data.
///
/// Fails as R stops, in R's order: a [`CatchCurveOptions::bin_size`] (R: "binSize requires
/// length-frequency data"), `catch_columns` for a catch vector or beyond the matrix, a catch
/// vector of another length than the ages, a cohort longer than the ages, points of a
/// regression line beyond the catch curve or equal, no point for `auto`, a regression `lm()`
/// cannot fit (the selection ogive's included), and a selection ogive for the cumulative catch
/// curve. Rust also rejects empty ages, an empty age label and an empty list of lines.
///
/// The selection ogive of age data has `t50`, `t75` and `t95` but no lengths
/// ([`SelectionOgive::l50`] and the others are `None`).
pub fn catch_curve_age(
    ages: AgeClasses<'_>,
    catch: Catch<'_>,
    options: &CatchCurveOptions,
) -> Result<CatchCurve> {
    // if(!is.na(binSize)) { if(!("midLengths" %in% names(res))) stop(...) }
    if options.bin_size.is_some_and(|b| !b.is_nan()) {
        return Err(Error::BinSizeWithAges);
    }
    let classes_num = age_classes(ages)?;
    let n = classes_num.len();
    if n == 0 {
        return Err(Error::EmptyData {
            n_lengths: 0,
            n_samples: n_samples(catch),
        });
    }

    let columns = checked_catch_columns(catch, options)?;
    // constant_dt: a catch matrix (or data frame) without catch_columns
    let constant_dt = columns.is_none() && !matches!(catch, Catch::Vector(_));

    let catch: Vec<f64> = match (catch, columns) {
        (Catch::Matrix(m) | Catch::Frame(m), Some(columns)) => {
            // catchmat <- res$catch[, catch_columns]; a column, or rowSums(na.rm = TRUE)
            let catch = column_catch(m, columns);
            if options.cumulative {
                rev_cumsum(&catch)
            } else {
                catch
            }
        }
        (Catch::Vector(v), _) => {
            if options.cumulative {
                rev_cumsum(v)
            } else {
                v.to_vec()
            }
        }
        (Catch::Matrix(m) | Catch::Frame(m), None) => {
            // the constant parameter system: real.cohort <- diag(as.matrix(catch)), of
            // catch <- res$catch, or with cumulative of catch <- rev(cumsum(rev(res$catch)))
            let cohort: Vec<f64> = match (options.cumulative, catch) {
                (false, _) => m.diag().to_vec(),
                // rev() of a data frame reverses its columns, cumsum() runs down each one
                // (Math.data.frame), and rev() puts the columns back
                (true, Catch::Frame(_)) => {
                    let cums: Vec<Vec<f64>> = m
                        .columns()
                        .into_iter()
                        .map(|c| rnum::cumsum(&c.to_vec()))
                        .collect();
                    (0..m.nrows().min(m.ncols())).map(|i| cums[i][i]).collect()
                }
                // rev() of a matrix is the vector of its values (column by column) reversed,
                // so catch is a vector, as.matrix() makes it one column, and diag() takes its
                // first value: the sum of every value, from the last
                (true, _) => {
                    let flat: Vec<f64> = m.t().iter().copied().collect();
                    rev_cumsum(&flat).into_iter().take(1).collect()
                }
            };
            // catch <- c(real.cohort, rep(NA, length(classes.num) - length(real.cohort))):
            // rep() stops for a negative count
            if cohort.len() > n {
                return Err(Error::CohortLongerThanAges {
                    cohort: cohort.len(),
                    ages: n,
                });
            }
            let mut catch = cohort;
            catch.resize(n, f64::NAN);
            catch
        }
    };
    // if(length(classes) != length(catch)) stop("Age/length classes and catch vector do not
    // have the same length!")
    if catch.len() != n {
        return Err(Error::CatchLengthMismatch {
            classes: n,
            catch: catch.len(),
        });
    }

    // dt: the step to the next age, the last NA; for the constant parameter system
    // rep(classes.num[2] - classes.num[1], length(classes.num))
    let step = |i: usize| {
        if i + 1 < n {
            classes_num[i + 1] - classes_num[i]
        } else {
            f64::NAN
        }
    };
    let dt: Vec<f64> = if constant_dt {
        vec![step(0); n]
    } else {
        (0..n).map(step).collect()
    };
    // x: tplusdt_2 <- classes.num + (dt / 2), or classes.num for the cumulative catch curve
    // and the constant parameter system
    let xvar: Vec<f64> = if options.cumulative || constant_dt {
        classes_num.clone()
    } else {
        classes_num
            .iter()
            .zip(&dt)
            .map(|(t, d)| t + (d / 2.0))
            .collect()
    };
    // y: lnC <- log(catch), or lnC_dt <- log(catch / dt), infinite values kept
    let yvar: Vec<f64> = if options.cumulative || constant_dt {
        catch.iter().map(|c| c.c_log()).collect()
    } else {
        catch
            .iter()
            .zip(&dt)
            .map(|(c, d)| (c / d).c_log())
            .collect()
    };

    let (cutters, lines) = regression_lines(&xvar, &yvar, options, None)?;

    if options.calc_ogive && options.cumulative {
        return Err(Error::OgiveWithCumulative);
    }
    // R's catch.cohort branch takes catch[1:(cutter[1]-1)] as the other branch does: the
    // cohort, for the constant parameter system. No growth parameters: t50 to t95 only.
    let ogive = if options.calc_ogive {
        Some(selection_ogive(&cutters, &lines, &xvar, &dt, &catch, None)?)
    } else {
        None
    };
    Ok(CatchCurve {
        x: xvar,
        y: yvar,
        lines,
        ogive,
        rebinned: None,
    })
}

/// `rebinCatch(midLengths, catch, binSize)` (`R/catchCurve.R`, lines 700-721): the catches
/// summed in classes `binSize` wide from 0, without the empty classes at both ends.
///
/// The breaks are `lfqModify`'s ([`crate::lfq::rebin_breaks`]), but the rest is not: R puts
/// each mid-length in a class with `findInterval` and sums with `rowsum`, where `lfqModify`
/// counts the lengths per class and sums with `aggregate`. So the sums accumulate in double,
/// not long double; a missing catch makes its class's catch missing, not 0; classes are told
/// apart by number, not by their break to 15 significant digits; the mid-lengths need not be
/// in order; and the empty classes are found with `rowSums(na.rm = TRUE) != 0`, so catches that
/// cancel out make an empty class (TECHNICAL.md, "catchCurve").
fn rebin_catch(mid_lengths: &[f64], catch: Catch<'_>, bin_size: f64) -> Result<Rebinned> {
    // if(binSize < midLengths[2] - midLengths[1]) stop(...)
    // breaks <- seq(0, max(midLengths) + binSize, by = binSize)
    let breaks = crate::lfq::rebin_breaks(mid_lengths, bin_size)?;
    let nb = breaks.len();
    // bin <- findInterval(midLengths, breaks): the number of breaks at or below each
    // mid-length, 0 below the first. The breaks increase (binSize > 0), and no mid-length is
    // missing (rebin_breaks stops).
    let bin: Vec<usize> = mid_lengths
        .iter()
        .map(|&l| breaks.partition_point(|&b| b <= l))
        .collect();
    // isVec <- is.null(dim(catch)); catchM <- as.matrix(catch)
    let (catch_m, vector) = match catch {
        Catch::Vector(v) => (
            Array2::from_shape_vec((v.len(), 1), v.to_vec()).expect("n x 1 holds n values"),
            true,
        ),
        Catch::Matrix(m) | Catch::Frame(m) => (m.to_owned(), false),
    };
    // agg <- rowsum(catchM, bin): stops with "incorrect length for 'group'" unless there is a
    // catch per mid-length
    if catch_m.nrows() != bin.len() {
        return Err(Error::CatchLengthMismatch {
            classes: bin.len(),
            catch: catch_m.nrows(),
        });
    }
    // rowsum_matrix (R's unique.c): per column, each row added to its group's sum in row
    // order, in double (not long double, as sum() and aggregate() would), from 0; NA
    // propagates (na.rm = FALSE). Groups are bin numbers 0..=nb.
    let p = catch_m.ncols();
    let mut agg = Array2::<f64>::zeros((nb + 1, p));
    let mut present = vec![false; nb + 1];
    for (row, &g) in catch_m.rows().into_iter().zip(&bin) {
        present[g] = true;
        for (sum, &x) in agg.row_mut(g).iter_mut().zip(row) {
            *sum += x;
        }
    }
    // new <- matrix(0, nrow = length(breaks), ncol = ncol(catchM))
    // new[as.integer(rownames(agg)), ] <- agg: R drops the index 0 (the mid-lengths below 0),
    // so with other groups the rows selected are fewer than agg's and R stops ("number of
    // items to replace is not a multiple of replacement length"); alone, nothing is assigned.
    let mut new = Array2::<f64>::zeros((nb, p));
    if present[0] {
        if p > 0 && present[1..].iter().any(|&x| x) {
            let below = bin
                .iter()
                .position(|&g| g == 0)
                .expect("group 0 is present");
            return Err(Error::NegativeMidLength(mid_lengths[below]));
        }
    } else {
        for g in (1..=nb).filter(|&g| present[g]) {
            new.row_mut(g - 1).assign(&agg.row(g));
        }
    }
    // midLengths <- breaks + binSize / 2
    let mut mid_new: Vec<f64> = breaks.iter().map(|&b| b + bin_size / 2.0).collect();
    // nonzero <- which(rowSums(new, na.rm = TRUE) != 0): rowSums accumulates in long double
    // if(length(nonzero) > 0) keep <- min(nonzero):max(nonzero)
    let nonzero = |i: usize| rnum::sum(new.row(i).iter().copied().filter(|v| !v.is_nan())) != 0.0;
    if let (Some(lo), Some(hi)) = (
        (0..nb).find(|&i| nonzero(i)),
        (0..nb).rfind(|&i| nonzero(i)),
    ) {
        new = new.select(Axis(0), &(lo..=hi).collect::<Vec<_>>());
        mid_new = mid_new[lo..=hi].to_vec();
    }
    Ok(Rebinned {
        mid_lengths: mid_new,
        catch: new,
        vector,
    })
}

/// `auto = TRUE` (lines 533-543): `c(which(yvar == max(yvar, na.rm = TRUE)) + 1,
/// which(xvar == max(xvar[which(yvar > 0.2)], na.rm = TRUE)))`, 0-based.
#[allow(clippy::float_cmp)] // R compares exactly
fn auto_points(xvar: &[f64], yvar: &[f64]) -> Vec<usize> {
    // max(.., na.rm = TRUE): -Inf when nothing is left (R warns)
    let max = |v: &mut dyn Iterator<Item = f64>| {
        v.filter(|v| !v.is_nan()).fold(f64::NEG_INFINITY, f64::max)
    };
    let max_y = max(&mut yvar.iter().copied());
    let max_x = max(&mut xvar
        .iter()
        .zip(yvar)
        .filter(|(_, y)| **y > 0.2)
        .map(|(x, _)| *x));
    let mut cutter: Vec<usize> = (0..yvar.len())
        .filter(|&i| yvar[i] == max_y)
        .map(|i| i + 1)
        .collect();
    cutter.extend((0..xvar.len()).filter(|&i| xvar[i] == max_x));
    cutter
}

/// The selection ogive (lines 620-689). `growth` is `None` for age data, whose `Linf`, `K` and
/// `t0` are `NULL` (lines 343-349), so it has no `L50`, `L75` or `L95`.
#[allow(clippy::float_cmp)] // R compares exactly
fn selection_ogive(
    cutters: &[Vec<usize>],
    lines: &[RegressionLine],
    xvar: &[f64],
    dt: &[f64],
    catch: &[f64],
    growth: Option<&CatchCurveGrowth>,
) -> Result<SelectionOgive> {
    // mini <- min(unlist(cutterList)); ind: the lines whose points' decimals contain mini's
    // (grep(mini, x), on R's point numbers, counted from 1)
    let mini = cutters.iter().flatten().min().map_or(0, |m| m + 1);
    let pattern = mini.to_string();
    let ind: Vec<bool> = cutters
        .iter()
        .map(|c| c.iter().any(|p| (p + 1).to_string().contains(&pattern)))
        .collect();
    // cutter <- unlist(cutterList[ind]); cutter[1], counted from 1
    let c1 = cutters
        .iter()
        .zip(&ind)
        .filter(|(_, sel)| **sel)
        .flat_map(|(c, _)| c.iter())
        .next()
        .map_or(1, |c| c + 1);
    // 1:(cutter[1] - 1), which is c(1, 0) (the first point) for cutter[1] = 1; NA beyond
    let idx: Vec<usize> = if c1 == 1 {
        vec![0]
    } else {
        (0..c1 - 1).collect()
    };
    let at = |v: &[f64], i: usize| v.get(i).copied().unwrap_or(f64::NAN);
    let mut t_ogive: Vec<f64> = idx.iter().map(|&i| at(xvar, i)).collect();
    let dt_ogive: Vec<f64> = idx.iter().map(|&i| at(dt, i)).collect();
    let catch_ogive: Vec<f64> = idx.iter().map(|&i| at(catch, i)).collect();

    // Sobs <- catch_ogive/(dt_ogive * exp(unlist(intercept_lm1List[ind]) -
    //                                     unlist(Z_lm1List[ind]) * t_ogive)), recycled as R does
    let (intercepts, zs): (Vec<f64>, Vec<f64>) = lines
        .iter()
        .zip(&ind)
        .filter(|(_, sel)| **sel)
        .map(|(l, _)| (l.intercept, l.z))
        .unzip();
    let len = t_ogive.len().max(zs.len());
    // exp() of a single value is C's, of several R's
    let exp: fn(f64) -> f64 = if len == 1 { rnum::c_exp } else { rnum::exp };
    let sobs: Vec<f64> = (0..len)
        .map(|i| {
            let zt = zs[i % zs.len()] * t_ogive[i % t_ogive.len()];
            let e = exp(intercepts[i % intercepts.len()] - zt);
            catch_ogive[i % catch_ogive.len()] / (dt_ogive[i % dt_ogive.len()] * e)
        })
        .collect();
    // ln_1_S_1 <- log((1/Sobs) - 1); ln_1_S_1[which(ln_1_S_1 == Inf)] <- NA;
    // t_ogive[which(t_ogive == Inf)] <- NA (+Inf only, in t_ogive)
    for t in &mut t_ogive {
        if *t == f64::INFINITY {
            *t = f64::NAN;
        }
    }
    // the warning (fewer than two finite pairs) is SelectionOgive::warning, from the fit's
    // cases; then ln_1_S_1[!is.finite(ln_1_S_1)] <- NA: NaN (Sobs above 1) and -Inf (Sobs of
    // exactly 1) too
    let ln_1_s_1: Vec<f64> = sobs
        .iter()
        .map(|s| {
            let v = ((1.0 / s) - 1.0).c_log();
            if v.is_finite() { v } else { f64::NAN }
        })
        .collect();
    // lm(ln_1_S_1 ~ t_ogive): model.frame stops when they differ in length
    if ln_1_s_1.len() != t_ogive.len() {
        return Err(Error::OgiveLengthsDiffer {
            x: t_ogive.len(),
            y: ln_1_s_1.len(),
        });
    }
    let fit = lm_line(&t_ogive, &ln_1_s_1)?;
    let t1 = fit.summary_coefficient(1);
    let t2 = fit.summary_coefficient(2).abs();
    // Sest <- 1/(1+exp(T1 - T2*xvar))
    let exp: fn(f64) -> f64 = if xvar.len() == 1 {
        rnum::c_exp
    } else {
        rnum::exp
    };
    let sest: Vec<f64> = xvar
        .iter()
        .map(|&x| 1.0 / (1.0 + exp(t1 - t2 * x)))
        .collect();
    let t50 = t1 / t2;
    let t75 = (t1 + 3.0_f64.c_log()) / t2;
    let t95 = (t1 - ((1.0 / 0.95) - 1.0_f64).c_log()) / t2;
    // if(!is.null(Linf) & !is.null(K)): L50 <- Linf*(1-exp(-K*(t50-t0))), ..., a scalar: C's
    // exp; for age data Linf is NULL, and the result has no L50, L75 or L95
    let length_at = |t: f64| {
        growth.map(|&CatchCurveGrowth { linf, k, t0, .. }| linf * (1.0 - (-k * (t - t0)).c_exp()))
    };
    Ok(SelectionOgive {
        intercept: lines.last().map_or(f64::NAN, |l| l.intercept),
        fit,
        t1,
        t2,
        sobs,
        ln_1_s_1,
        sest,
        t50,
        t75,
        t95,
        l50: length_at(t50),
        l75: length_at(t75),
        l95: length_at(t95),
    })
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant
mod tests {
    use super::*;
    use ndarray::array;

    /// test-mortality.R's make_length_catch(): 2 cm classes, the numbers dying in each class
    /// for Z = 0.8, Linf = 60, K = 0.4.
    fn length_catch() -> (Vec<f64>, Vec<f64>) {
        let (z, linf, k) = (0.8, 60.0_f64, 0.4);
        let ml: Vec<f64> = (0..26).map(|i| 5.0 + 2.0 * f64::from(i)).collect();
        let catch = ml
            .iter()
            .map(|&l| {
                let t_low = -(1.0 - (l - 1.0) / linf).c_log() / k;
                let t_up = -(1.0 - (l + 1.0) / linf).c_log() / k;
                1e5 * ((-z * t_low).c_exp() - (-z * t_up).c_exp())
            })
            .collect();
        (ml, catch)
    }

    fn lines(points: &[(usize, usize)]) -> CatchCurveOptions {
        CatchCurveOptions::new(RegressionPoints::Lines(points.to_vec()))
    }

    #[test]
    fn recovers_z_as_test_mortality_does() {
        // test-mortality.R: expect_equal(res$Z, 0.8, tolerance = 0.05) for reg_int = c(3, 20)
        let (ml, catch) = length_catch();
        let growth = CatchCurveGrowth::new(60.0, 0.4);
        let res = catch_curve(&ml, Catch::Vector(&catch), &growth, &lines(&[(2, 19)])).unwrap();
        assert!((res.lines[0].z - 0.8).abs() < 0.05, "{}", res.lines[0].z);
        assert_eq!(res.x.len(), 26);
        let [lo, hi] = res.lines[0].conf_int;
        assert!(lo < res.lines[0].z && res.lines[0].z < hi);
        // reg_int in either order
        let reversed =
            catch_curve(&ml, Catch::Vector(&catch), &growth, &lines(&[(19, 2)])).unwrap();
        assert_eq!(reversed.lines[0].z, res.lines[0].z);
        assert_eq!(reversed.lines[0].points, [2, 19]);
        // the cumulative catch curve: Z near 0.8 too, and its confidence interval not times K
        let cumulative = CatchCurveOptions {
            cumulative: true,
            ..lines(&[(2, 19)])
        };
        let res = catch_curve(&ml, Catch::Vector(&catch), &growth, &cumulative).unwrap();
        let line = &res.lines[0];
        assert!((line.z - 0.8).abs() < 0.05, "{}", line.z);
        assert_eq!(line.z, line.slope.abs() * 0.4);
        assert!(line.conf_int[0] < line.slope.abs() && line.slope.abs() < line.conf_int[1]);
    }

    #[test]
    fn stops_where_r_stops() {
        let (ml, catch) = length_catch();
        let growth = CatchCurveGrowth::new(60.0, 0.4);
        let cc = |o: &CatchCurveOptions| catch_curve(&ml, Catch::Vector(&catch), &growth, o);
        assert_eq!(
            cc(&lines(&[(2, 26)])),
            Err(Error::InvalidRegressionPoints {
                first: 2,
                last: 26,
                points: 26
            })
        );
        assert!(matches!(
            cc(&lines(&[(2, 2)])),
            Err(Error::InvalidRegressionPoints { .. })
        ));
        // every line is checked first
        assert!(matches!(
            cc(&lines(&[(2, 9), (4, 29)])),
            Err(Error::InvalidRegressionPoints { first: 4, .. })
        ));
        assert_eq!(cc(&lines(&[])), Err(Error::NoRegressionLine));
        let with_columns = CatchCurveOptions {
            catch_columns: Some(vec![0]),
            ..lines(&[(2, 19)])
        };
        assert_eq!(cc(&with_columns), Err(Error::CatchColumnsWithVector));
        let ogive_cumulative = CatchCurveOptions {
            cumulative: true,
            calc_ogive: true,
            ..lines(&[(2, 19)])
        };
        assert_eq!(cc(&ogive_cumulative), Err(Error::OgiveWithCumulative));
        let no_linf = CatchCurveGrowth::new(f64::NAN, 0.4);
        assert_eq!(
            catch_curve(&ml, Catch::Vector(&catch), &no_linf, &lines(&[(2, 19)])),
            Err(Error::MissingGrowthParameters)
        );
        assert_eq!(
            catch_curve(&ml, Catch::Vector(&catch[1..]), &growth, &lines(&[(2, 19)])),
            Err(Error::CatchLengthMismatch {
                classes: 26,
                catch: 25
            })
        );
        // a single class: no interval, so VBGF gets a NaN first length
        assert_eq!(
            catch_curve(&[10.5], Catch::Vector(&[5.0]), &growth, &lines(&[(0, 0)])),
            Err(Error::MissingFirstLength)
        );
        assert!(matches!(
            catch_curve(&[], Catch::Vector(&[]), &growth, &lines(&[(0, 1)])),
            Err(Error::EmptyData { n_lengths: 0, .. })
        ));
    }

    #[test]
    fn takes_the_columns_of_a_catch_matrix() {
        let ml = [10.5, 11.5, 12.5, 13.5, 14.5, 15.5];
        let m = array![
            [5.0, 1.0],
            [40.0, f64::NAN],
            [30.0, 3.0],
            [20.0, 2.0],
            [10.0, 1.0],
            [5.0, 0.5]
        ];
        let growth = CatchCurveGrowth::new(30.0, 0.5);
        let opts = |columns: Vec<usize>| CatchCurveOptions {
            catch_columns: Some(columns),
            ..lines(&[(1, 5)])
        };
        let cc = |o: &CatchCurveOptions| catch_curve(&ml, Catch::Matrix(m.view()), &growth, o);
        assert_eq!(cc(&lines(&[(1, 5)])), Err(Error::CatchMatrixWithoutColumns));
        assert_eq!(
            cc(&opts(vec![0, 2])),
            Err(Error::InvalidCatchColumn { column: 2, ncol: 2 })
        );
        // one column as it is; two summed with NaN left out (rowSums(na.rm = TRUE))
        // (the last point's y is NaN, dt being NA there, so compare the lines)
        let one = cc(&opts(vec![0])).unwrap();
        let first: Vec<f64> = m.column(0).to_vec();
        let vector = catch_curve(&ml, Catch::Vector(&first), &growth, &lines(&[(1, 5)]));
        assert_eq!(one.lines, vector.unwrap().lines);
        let both = cc(&opts(vec![1, 0])).unwrap();
        let summed = [6.0, 40.0, 33.0, 22.0, 11.0, 5.5];
        let vector = catch_curve(&ml, Catch::Vector(&summed), &growth, &lines(&[(1, 5)]));
        assert_eq!(both.lines, vector.unwrap().lines);
    }

    #[test]
    fn mid_lengths_go_through_r_text() {
        // as.character(1e5) is "1e+05", which strsplit(, "\\+") cuts to "1e": NA, so its
        // lower length, age and dt are NaN, and so are the points around it
        let ml: Vec<f64> = (0..11).map(|i| 99995.0 + f64::from(i)).collect();
        let catch = [
            5.0, 10.0, 20.0, 40.0, 35.0, 30.0, 25.0, 20.0, 15.0, 10.0, 5.0,
        ];
        let growth = CatchCurveGrowth::new(2e5, 0.1);
        let res = catch_curve(&ml, Catch::Vector(&catch), &growth, &lines(&[(4, 10)])).unwrap();
        assert!(res.x[5].is_nan() && res.y[4].is_nan() && res.y[5].is_nan());
        assert!(res.x[4].is_finite() && res.y[6].is_finite());
        // 0.1 + 0.2 is 0.3 to 15 digits: the classes are the decimals
        let ml = [0.1 + 0.2, 0.4, 0.5, 0.6, 0.7];
        let res = catch_curve(
            &ml,
            Catch::Vector(&[5.0, 9.0, 7.0, 5.0, 3.0]),
            &CatchCurveGrowth::new(1.0, 0.5),
            &lines(&[(1, 3)]),
        )
        .unwrap();
        let exact = catch_curve(
            &[0.3, 0.4, 0.5, 0.6, 0.7],
            Catch::Vector(&[5.0, 9.0, 7.0, 5.0, 3.0]),
            &CatchCurveGrowth::new(1.0, 0.5),
            &lines(&[(1, 3)]),
        )
        .unwrap();
        assert_eq!(res.lines, exact.lines);
    }

    #[test]
    fn auto_takes_the_point_after_the_highest() {
        // R: auto_points for y peaking at point 3 (0-based 2), last y above 0.2 at point 6
        let x = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7];
        let y = [1.0, 2.0, 5.0, 4.0, 3.0, 1.0, 0.1];
        assert_eq!(auto_points(&x, &y), [3, 5]);
        // ties: every highest point, then every largest x
        let y = [1.0, 5.0, 5.0, 4.0, f64::NAN, 1.0, 0.1];
        assert_eq!(auto_points(&x, &y), [2, 3, 5]);
        // nothing above 0.2: max(numeric(0)) is -Inf, which no x equals
        assert_eq!(auto_points(&x, &[0.1; 7]), [1, 2, 3, 4, 5, 6, 7]);
        assert_eq!(auto_points(&x, &[f64::NAN; 7]), Vec::<usize>::new());
    }

    #[test]
    fn auto_without_a_last_point_stops() {
        let ml: Vec<f64> = (0..11).map(|i| 10.5 + f64::from(i)).collect();
        let growth = CatchCurveGrowth::new(100.0, 0.1);
        let opts = CatchCurveOptions::new(RegressionPoints::Auto);
        // no catch: every ln(C/dt) is NA, so auto finds no point at all
        let res = catch_curve(&ml, Catch::Vector(&[0.0; 11]), &growth, &opts);
        assert_eq!(res, Err(Error::AutoRegressionFailed));
    }

    #[test]
    fn grep_selects_the_lines_for_the_ogive() {
        // two_lines_ogive_grep: mini 3 is in 3 and in 13
        let (ml, catch) = length_catch();
        let growth = CatchCurveGrowth::new(60.0, 0.4);
        let opts = CatchCurveOptions {
            calc_ogive: true,
            ..lines(&[(2, 7), (12, 20)])
        };
        // two intercepts recycled over two points below point 3: Sobs of length 2
        let res = catch_curve(&ml, Catch::Vector(&catch), &growth, &opts).unwrap();
        let ogive = res.ogive.unwrap();
        assert_eq!(ogive.sobs.len(), 2);
        assert_eq!(ogive.intercept, res.lines[1].intercept);
        // the first line alone, starting at point 1: 1:0 takes the first point only
        let opts = CatchCurveOptions {
            calc_ogive: true,
            ..lines(&[(0, 20)])
        };
        let res = catch_curve(&ml, Catch::Vector(&catch), &growth, &opts);
        // one point, so its regression has no slope: R gets NaN estimates, not an error
        let ogive = res.unwrap().ogive.unwrap();
        assert_eq!(ogive.sobs.len(), 1);
        assert_eq!(ogive.fit.rank, 1);
        // ... and R warns that the ogive could not be estimated
        assert_eq!(ogive.warning(), Some(OGIVE_NOT_ESTIMATED));
        assert!(ogive.l50.is_some_and(f64::is_nan));
    }

    #[test]
    fn ogive_drops_every_ln_1_s_1_that_is_not_finite() {
        // Ages 0 to 7, dt 1, and ln(C/dt) = 0 from age 3 on: the line has intercept and Z 0
        // exactly, so Sobs is the catch. Age 0: Sobs 0.25, ln(3); age 1: 0.5, ln(1) = 0;
        // age 2: Sobs 1, -Inf, which stopped lm() up to TropFishR 15cf896 and is NA now.
        let ages = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0];
        let catch = [0.25, 0.5, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0];
        let opts = CatchCurveOptions {
            calc_ogive: true,
            ..lines(&[(3, 6)])
        };
        let res = catch_curve_age(AgeClasses::Numeric(&ages), Catch::Vector(&catch), &opts);
        let o = res.unwrap().ogive.unwrap();
        assert_eq!(o.sobs, [0.25, 0.5, 1.0]);
        assert_eq!(o.ln_1_s_1[1], 0.0);
        assert!(o.ln_1_s_1[2].is_nan());
        assert_eq!(o.fit.cases, 2);
        assert_eq!(o.warning(), None);
        // Sobs above 1 gives NaN: one case left, so R warns
        let catch = [0.25, 2.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0];
        let res = catch_curve_age(AgeClasses::Numeric(&ages), Catch::Vector(&catch), &opts);
        let o = res.unwrap().ogive.unwrap();
        assert_eq!(o.fit.cases, 1);
        assert_eq!(o.warning(), Some(OGIVE_NOT_ESTIMATED));
        assert!(o.t50.is_nan());
    }

    fn rebin(ml: &[f64], catch: &[f64], bin_size: f64) -> Result<Rebinned> {
        rebin_catch(ml, Catch::Vector(catch), bin_size)
    }

    #[test]
    fn rebins_as_test_bootstrap_assessment_does() {
        // expect_equal(rebinCatch(1:6 + 0.5, rep(1, 6), 2)$catch, c(1, 2, 2, 1)): breaks
        // seq(0, 8.5, by = 2) = 0, 2, 4, 6, 8; the class [8, 10) is empty, and dropped
        let ml: Vec<f64> = (1..=6).map(|i| f64::from(i) + 0.5).collect();
        let rb = rebin(&ml, &[1.0; 6], 2.0).unwrap();
        assert_eq!(rb.mid_lengths, [1.0, 3.0, 5.0, 7.0]);
        assert_eq!(rb.catch.column(0).to_vec(), [1.0, 2.0, 2.0, 1.0]);
        assert!(rb.vector);
        // expect_error(rebinCatch(seq(1, 11, 2), rep(1, 6), 1), "smaller")
        let ml: Vec<f64> = (0..6).map(|i| 1.0 + 2.0 * f64::from(i)).collect();
        assert_eq!(
            rebin(&ml, &[1.0; 6], 1.0),
            Err(Error::BinSizeBelowClassWidth {
                bin_size: 1.0,
                width: 2.0
            })
        );
    }

    #[test]
    fn rebinning_sums_in_double_and_keeps_missing_catches() {
        // rowsum() adds in double: 0.1 + 0.2 + 0.3 is 0.6000000000000001 (sum() gives 0.6)
        let rb = rebin(&[0.5, 1.5, 2.5, 4.5], &[0.1, 0.2, 0.3, 1.0], 4.0).unwrap();
        assert_eq!(rb.mid_lengths, [2.0, 6.0]);
        assert_eq!(rb.catch.column(0).to_vec(), [0.1 + 0.2 + 0.3, 1.0]);
        assert_eq!(rb.catch[[0, 0]], 0.600_000_000_000_000_1);
        // na.rm = FALSE: a missing catch makes its class missing (lfqModify would give 0)
        let rb = rebin(&[1.0, 2.0, 3.0, 4.0], &[1.0, f64::NAN, 3.0, 4.0], 2.0).unwrap();
        assert_eq!(rb.mid_lengths, [1.0, 3.0, 5.0]);
        let c = rb.catch.column(0).to_vec();
        assert_eq!((c[0], c[2]), (1.0, 4.0));
        assert!(c[1].is_nan());
    }

    #[test]
    fn rebinning_drops_classes_whose_catches_cancel_at_the_ends() {
        // rowSums(new, na.rm = TRUE) != 0: 1 + -1 is an empty class; zero classes inside stay
        let rb = rebin(
            &[1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
            &[1.0, -1.0, 1.0, 0.0, 0.0, 3.0],
            2.0,
        )
        .unwrap();
        // classes [0, 2): 1; [2, 4): -1 + 1 = 0; [4, 6): 0; [6, 8): 3
        assert_eq!(rb.mid_lengths, [1.0, 3.0, 5.0, 7.0]);
        assert_eq!(rb.catch.column(0).to_vec(), [1.0, 0.0, 0.0, 3.0]);
        // at the start: [2, 4) has 1 + -1 = 0, and goes with the empty [0, 2)
        let rb = rebin(&[2.0, 3.0, 4.0, 5.0], &[1.0, -1.0, 2.0, 0.0], 2.0).unwrap();
        assert_eq!(rb.mid_lengths, [5.0]);
        assert_eq!(rb.catch.column(0).to_vec(), [2.0]);
        // all zero: every class is kept
        let rb = rebin(&[1.0, 2.0, 3.0, 4.0], &[0.0; 4], 2.0).unwrap();
        assert_eq!(rb.mid_lengths, [1.0, 3.0, 5.0, 7.0]);
        assert_eq!(rb.catch.column(0).to_vec(), [0.0; 4]);
    }

    #[test]
    fn rebinning_takes_mid_lengths_in_any_order_and_keeps_a_matrix() {
        // findInterval puts each mid-length in its class, in order or not
        let rb = rebin(&[3.0, 1.0, 2.0, 4.0], &[1.0, 2.0, 3.0, 4.0], 2.0).unwrap();
        assert_eq!(rb.mid_lengths, [1.0, 3.0, 5.0]);
        assert_eq!(rb.catch.column(0).to_vec(), [2.0, 4.0, 4.0]);
        // a catch matrix stays one, even with one column (drop = FALSE)
        let m = array![[1.0, 5.0], [2.0, 6.0], [3.0, 7.0], [4.0, 8.0]];
        let rb = rebin_catch(&[1.0, 2.0, 3.0, 4.0], Catch::Matrix(m.view()), 2.0).unwrap();
        assert_eq!(rb.catch, array![[1.0, 5.0], [5.0, 13.0], [4.0, 8.0]]);
        assert!(!rb.vector);
        let m = array![[1.0], [2.0], [3.0], [4.0]];
        let rb = rebin_catch(&[1.0, 2.0, 3.0, 4.0], Catch::Matrix(m.view()), 2.0).unwrap();
        assert_eq!(rb.catch, array![[1.0], [5.0], [4.0]]);
        assert!(!rb.vector);
    }

    #[test]
    fn rebinning_negative_mid_lengths() {
        // with others: findInterval gives 0, which new[0, ] drops, and R stops
        assert_eq!(
            rebin(&[-1.5, -0.5, 0.5, 1.5], &[1.0, 2.0, 3.0, 4.0], 1.0),
            Err(Error::NegativeMidLength(-1.5))
        );
        // alone: nothing is assigned, so a single empty class (R: midLengths 1, catch 0)
        let rb = rebin(&[-1.5, -0.5], &[1.0, 2.0], 2.0).unwrap();
        assert_eq!(rb.mid_lengths, [1.0]);
        assert_eq!(rb.catch.column(0).to_vec(), [0.0]);
        // every one below -binSize: seq() stops ("wrong sign in 'by' argument")
        assert_eq!(
            rebin(&[-5.0, -4.0], &[1.0, 2.0], 2.0),
            Err(Error::NegativeMidLength(-5.0))
        );
    }

    #[test]
    fn rebinning_stops_where_r_stops() {
        // if(NA): a single class, or a missing first or second mid-length
        assert_eq!(rebin(&[5.0], &[3.0], 2.0), Err(Error::SingleLengthClass));
        assert!(matches!(
            rebin(&[1.0, f64::NAN, 3.0], &[1.0; 3], 2.0),
            Err(Error::NonFiniteMidLength(w)) if w.is_nan()
        ));
        // seq(): 'to' must be a finite number
        assert!(matches!(
            rebin(&[1.0, 2.0, f64::NAN], &[1.0; 3], 2.0),
            Err(Error::NonFiniteMidLength(w)) if w.is_nan()
        ));
        assert_eq!(
            rebin(&[1.0, 2.0, f64::INFINITY], &[1.0; 3], 2.0),
            Err(Error::NonFiniteMidLength(f64::INFINITY))
        );
        assert_eq!(
            rebin(&[1.0, 2.0], &[1.0; 2], f64::INFINITY),
            Err(Error::InvalidBinSize(f64::INFINITY))
        );
        // rowsum(): incorrect length for 'group'
        assert_eq!(
            rebin(&[1.0, 2.0, 3.0], &[1.0; 2], 2.0),
            Err(Error::CatchLengthMismatch {
                classes: 3,
                catch: 2
            })
        );
        // Rust's own: a bin size that is not positive (R: seq() stops for 0)
        assert_eq!(
            rebin(&[2.0, 2.0], &[1.0; 2], 0.0),
            Err(Error::InvalidBinSize(0.0))
        );
        assert_eq!(
            rebin(&[2.0, 1.0], &[1.0; 2], -1.0),
            Err(Error::InvalidBinSize(-1.0))
        );
    }

    #[test]
    fn bin_size_rebins_before_the_catch_curve() {
        // test-bootstrap-assessment.R: catchCurve(lfq, binSize = 4) is catchCurve of the
        // re-binned data; and binSize = NA does not re-bin
        let (ml, catch) = length_catch();
        let growth = CatchCurveGrowth::new(60.0, 0.4);
        let options = CatchCurveOptions {
            bin_size: Some(4.0),
            ..lines(&[(2, 10)])
        };
        let res = catch_curve(&ml, Catch::Vector(&catch), &growth, &options).unwrap();
        let rb = res.rebinned.clone().unwrap();
        assert_eq!(rb.mid_lengths.len(), 13);
        let direct = catch_curve(
            &rb.mid_lengths,
            Catch::Vector(rb.catch.as_slice().unwrap()),
            &growth,
            &lines(&[(2, 10)]),
        )
        .unwrap();
        assert_eq!(res.lines, direct.lines);
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(&res.x), bits(&direct.x));
        assert_eq!(bits(&res.y), bits(&direct.y));
        let na = CatchCurveOptions {
            bin_size: Some(f64::NAN),
            ..lines(&[(2, 19)])
        };
        let res = catch_curve(&ml, Catch::Vector(&catch), &growth, &na).unwrap();
        assert!(res.rebinned.is_none());
        assert_eq!(res.x.len(), 26);
        // the re-binning comes first: R stops there before it looks at catch_columns
        let below = CatchCurveOptions {
            bin_size: Some(1.0),
            catch_columns: Some(vec![0]),
            ..lines(&[(2, 10)])
        };
        assert_eq!(
            catch_curve(&ml, Catch::Vector(&catch), &growth, &below),
            Err(Error::BinSizeBelowClassWidth {
                bin_size: 1.0,
                width: 2.0
            })
        );
        assert_eq!(CatchCurveOptions::default().points, RegressionPoints::Auto);
    }

    /// `whiting`'s ages and its catch of 1974 and 1975 (the first two columns).
    const WHITING_AGES: [&str; 8] = ["0", "1", "2", "3", "4", "5", "6", "7+"];
    fn whiting_catch() -> Array2<f64> {
        array![
            [599.0, 239.0],
            [678.0, 860.0],
            [1097.0, 390.0],
            [275.0, 298.0],
            [40.0, 54.0],
            [6.0, 9.0],
            [1.0, 8.0],
            [6.0, 0.0]
        ]
    }

    #[test]
    fn age_catch_curve_takes_t_plus_dt_over_2() {
        // catchCurve(whiting, catch_columns = 1): dt = 1 but the last (NA), the plus group 7+
        // is 7, x = t + dt/2, y = ln(C/dt)
        let m = whiting_catch();
        let opts = CatchCurveOptions {
            catch_columns: Some(vec![0]),
            m: Some(0.2),
            ..lines(&[(2, 6)])
        };
        let ages = AgeClasses::Labels(&WHITING_AGES);
        let res = catch_curve_age(ages, Catch::Frame(m.view()), &opts).unwrap();
        assert_eq!(res.x[..7], [0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5]);
        assert!(res.x[7].is_nan() && res.y[7].is_nan());
        assert_eq!(res.y[0], 599.0_f64.c_log());
        let line = &res.lines[0];
        assert_eq!(line.fm, Some(line.z - 0.2));
        assert!(res.ogive.is_none());
        // numeric ages give the same
        let numeric = AgeClasses::Numeric(&[0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]);
        let same = catch_curve_age(numeric, Catch::Matrix(m.view()), &opts).unwrap();
        assert_eq!(same.lines, res.lines);
        // the cumulative catch curve: ln of the catch of each age and every older one against
        // t, Z as the slope (not times K)
        let cumulative = CatchCurveOptions {
            cumulative: true,
            ..opts.clone()
        };
        let res = catch_curve_age(ages, Catch::Frame(m.view()), &cumulative).unwrap();
        assert_eq!(res.x[..3], [0.0, 1.0, 2.0]);
        assert_eq!(res.y[7], 6.0_f64.c_log());
        assert_eq!(res.y[6], 7.0_f64.c_log());
        assert_eq!(res.lines[0].z, res.lines[0].slope.abs());
    }

    #[test]
    fn constant_parameter_system_takes_the_diagonal() {
        // a catch matrix without catch_columns: the cohort m[i, i], NA beyond; dt the first
        // step for every age; x the ages, y ln C
        let m = whiting_catch();
        let ages = AgeClasses::Numeric(&[0.0, 2.0, 3.0, 4.0]);
        let catch = m.select(Axis(0), &[0, 1, 2, 3]);
        let res = catch_curve_age(ages, Catch::Matrix(catch.view()), &lines(&[(0, 1)])).unwrap();
        assert_eq!(res.x, [0.0, 2.0, 3.0, 4.0]);
        assert_eq!(res.y[..2], [599.0_f64.c_log(), 860.0_f64.c_log()]);
        assert!(res.y[2].is_nan() && res.y[3].is_nan());
        // a cohort longer than the ages: rep() stops
        let ages = AgeClasses::Numeric(&[0.0]);
        assert_eq!(
            catch_curve_age(ages, Catch::Matrix(m.view()), &lines(&[(0, 1)])),
            Err(Error::CohortLongerThanAges { cohort: 2, ages: 1 })
        );
    }

    #[test]
    fn cumulative_constant_parameter_system_tells_frames_from_matrices() {
        let m = array![[1.0, 10.0, 100.0], [2.0, 20.0, 200.0], [3.0, 30.0, 300.0]];
        let ages = AgeClasses::Numeric(&[1.0, 2.0, 3.0]);
        let opts = CatchCurveOptions {
            cumulative: true,
            ..lines(&[(0, 2)])
        };
        // a data frame: rev() reverses the columns, so each column is summed downwards, and the
        // diagonal of that is 1, 10 + 20, 100 + 200 + 300
        let res = catch_curve_age(ages, Catch::Frame(m.view()), &opts).unwrap();
        assert_eq!(
            res.y,
            [1.0_f64.c_log(), 30.0_f64.c_log(), 600.0_f64.c_log()]
        );
        // a matrix: rev() flattens it, so the cohort is the sum of everything, then NA
        let res = catch_curve_age(ages, Catch::Matrix(m.view()), &opts).unwrap();
        assert_eq!(res.y[0], 666.0_f64.c_log());
        assert!(res.y[1].is_nan() && res.y[2].is_nan());
        assert!(res.lines[0].z.is_nan());
    }

    #[test]
    fn age_labels_are_read_up_to_a_plus() {
        // " 1" is 1 (as.numeric skips blanks), "5+" is 5, "+6" splits into "" and "6": NA
        let labels = [" 1", "2", "3", "4", "5+", "+6"];
        let catch = [100.0, 300.0, 200.0, 100.0, 50.0, 20.0];
        let res = catch_curve_age(
            AgeClasses::Labels(&labels),
            Catch::Vector(&catch),
            &lines(&[(1, 4)]),
        )
        .unwrap();
        assert_eq!(res.x[..4], [1.5, 2.5, 3.5, 4.5]);
        // dt of 5+ is NA - 5, of +6 NA
        assert!(res.x[4].is_nan() && res.x[5].is_nan());
        // an empty label: R's rbind() would drop it; Rust rejects it
        assert_eq!(
            catch_curve_age(
                AgeClasses::Labels(&["1", "", "3"]),
                Catch::Vector(&[1.0, 2.0, 3.0]),
                &lines(&[(0, 2)])
            ),
            Err(Error::EmptyAgeLabel { index: 1 })
        );
        // as.character(1e5) is "1e+05": NA, as for mid-lengths
        let res = catch_curve_age(
            AgeClasses::Numeric(&[99_999.0, 1e5, 100_001.0]),
            Catch::Vector(&[3.0, 2.0, 1.0]),
            &CatchCurveOptions {
                cumulative: true,
                ..lines(&[(0, 2)])
            },
        )
        .unwrap();
        assert_eq!(res.x[0], 99_999.0);
        assert!(res.x[1].is_nan());
    }

    #[test]
    fn age_catch_curve_keeps_infinite_points() {
        // no catch at age 2: ln(0) = -Inf stays (the length path makes it NA), and lm stops
        let ages = AgeClasses::Numeric(&[1.0, 2.0, 3.0, 4.0, 5.0, 6.0]);
        let catch = [100.0, 0.0, 50.0, 20.0, 10.0, 5.0];
        let res = catch_curve_age(ages, Catch::Vector(&catch), &lines(&[(0, 4)]));
        assert_eq!(res, Err(Error::RegressionNotFinite { variable: "y" }));
        let res = catch_curve_age(ages, Catch::Vector(&catch), &lines(&[(2, 4)])).unwrap();
        assert_eq!(res.y[1], f64::NEG_INFINITY);
    }

    #[test]
    fn age_catch_curve_stops_where_r_stops() {
        let m = whiting_catch();
        let ages = AgeClasses::Labels(&WHITING_AGES);
        let column = |o: CatchCurveOptions| CatchCurveOptions {
            catch_columns: Some(vec![0]),
            ..o
        };
        let cc = |o: &CatchCurveOptions| catch_curve_age(ages, Catch::Frame(m.view()), o);
        let binned = column(CatchCurveOptions {
            bin_size: Some(2.0),
            ..lines(&[(1, 5)])
        });
        assert_eq!(cc(&binned), Err(Error::BinSizeWithAges));
        let nan_bin = column(CatchCurveOptions {
            bin_size: Some(f64::NAN),
            ..lines(&[(1, 5)])
        });
        assert!(cc(&nan_bin).is_ok());
        assert_eq!(
            catch_curve_age(ages, Catch::Vector(&[1.0; 7]), &lines(&[(1, 5)])),
            Err(Error::CatchLengthMismatch {
                classes: 8,
                catch: 7
            })
        );
        assert_eq!(
            cc(&CatchCurveOptions {
                catch_columns: Some(vec![2]),
                ..lines(&[(1, 5)])
            }),
            Err(Error::InvalidCatchColumn { column: 2, ncol: 2 })
        );
        // the selection ogive: t50 to t95, no lengths (TropFishR f64e2c1; it stopped at Linf before)
        let ogive = column(CatchCurveOptions {
            calc_ogive: true,
            ..lines(&[(2, 5)])
        });
        let o = cc(&ogive).unwrap().ogive.unwrap();
        assert_eq!((o.l50, o.l75, o.l95), (None, None, None));
        assert_eq!(o.sobs.len(), 2);
        // the constant parameter system (R's catch.cohort branch) alike
        let cohort = Array2::from_diag(&ndarray::arr1(&[1000.0, 800.0, 400.0, 150.0, 50.0]));
        let constant = catch_curve_age(
            AgeClasses::Numeric(&[0.0, 1.0, 2.0, 3.0, 4.0]),
            Catch::Matrix(cohort.view()),
            &CatchCurveOptions {
                calc_ogive: true,
                ..lines(&[(2, 4)])
            },
        );
        let o = constant.unwrap().ogive.unwrap();
        assert_eq!(o.sobs.len(), 2);
        assert_eq!(o.l50, None);
        // ... and the regression can stop: every Sobs above 1
        let res = catch_curve_age(
            AgeClasses::Numeric(&[0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]),
            Catch::Vector(&[5000.0, 4000.0, 300.0, 150.0, 70.0, 30.0, 12.0]),
            &CatchCurveOptions {
                calc_ogive: true,
                ..lines(&[(2, 6)])
            },
        );
        assert_eq!(res, Err(Error::RegressionNoCases));
        let cumulative = column(CatchCurveOptions {
            cumulative: true,
            calc_ogive: true,
            ..lines(&[(1, 5)])
        });
        assert_eq!(cc(&cumulative), Err(Error::OgiveWithCumulative));
        // a single age: dt is NA, so auto finds no point
        assert_eq!(
            catch_curve_age(
                AgeClasses::Numeric(&[3.0]),
                Catch::Vector(&[10.0]),
                &CatchCurveOptions::default()
            ),
            Err(Error::AutoRegressionFailed)
        );
        assert!(matches!(
            catch_curve_age(
                AgeClasses::Numeric(&[]),
                Catch::Vector(&[]),
                &lines(&[(0, 1)])
            ),
            Err(Error::EmptyData { .. })
        ));
    }
}
