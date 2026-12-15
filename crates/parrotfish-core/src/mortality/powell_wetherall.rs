//! `Linf` and `Z/K` from the mean length above each length: TropFishR's `powell_wetherall`
//! (`R/powell_wetherall.R` at the pinned commit), with the points of the regression given
//! (`reg_int`; not the interactive `identify()` choice), without the plot.
//!
//! Powell (1979) and Wetherall et al. (1987): for each length `L'`, the mean length `Lmean` of
//! the fish at and above it gives `Lmean - L' = a + b L'`, a straight line, with `Linf = -a/b`
//! and `Z/K = -(1 + b)/b`. The R behaviours reproduced on purpose are listed in TECHNICAL.md,
//! "powell_wetherall".

use ndarray::ArrayView2;

use super::beverton_holt::half_interval;
use super::catch_curve::{Catch, column_catch, length_classes};
use crate::error::{Error, Result};
use crate::rnum;
use crate::rstats::{LineFit, lm_line, qt};

/// The result of [`powell_wetherall`]: the values R adds to `param`, and the fit.
#[derive(Debug, Clone, PartialEq)]
pub struct PowellWetherall {
    /// `Lmean_Lprime`: the mean length of the catch from each class on, less `Lprime`; NaN (R's
    /// NA) where the mean is missing. One per length class.
    pub lmean_lprime: Vec<f64>,
    /// `Lprime`: each class's mid-length less half the width of the first class. One per
    /// length class.
    pub lprime: Vec<f64>,
    /// `lm(Lmean_Lprime ~ Lprime)` on the rows of `reg_int`, and `summary()` of it.
    pub fit: LineFit,
    /// `Linf_est`: `-a/b`, from the intercept `a` and the slope `b` of the line.
    pub linf: f64,
    /// `se_Linf`: `(|se_a|/|a| + |se_b|/|b|) * |a|/|b|`.
    pub se_linf: f64,
    /// `confidenceInt_Linf`: `Linf -/+ se_Linf * qt(0.975, df.residual)`.
    pub conf_int_linf: [f64; 2],
    /// `ZK`: `-(1 + b)/b`, Z/K.
    pub zk: f64,
    /// `se_ZK`: `|se_b|`.
    pub se_zk: f64,
    /// `confidenceInt_ZK`: `ZK -/+ se_ZK * qt(0.975, df.residual)`.
    pub conf_int_zk: [f64; 2],
}

/// The catch as `powell_wetherall` computes with it (lines 86-95).
enum PwCatch<'a> {
    /// A vector: the catch vector, the column of a matrix or data frame, or the sum of its
    /// columns.
    Vector(Vec<f64>),
    /// A matrix of several columns without `catch_columns`, which R keeps whole.
    Matrix(ArrayView2<'a, f64>),
    /// A data frame without `catch_columns`, which R keeps whole.
    Frame(ArrayView2<'a, f64>),
}

/// TropFishR's `powell_wetherall(param, catch_columns, reg_int = reg_int)`
/// (`R/powell_wetherall.R`, lines 79-241), without the plot.
///
/// `catch_columns` (0-based) picks the column of a catch matrix or data frame, or sums several
/// (`rowSums(na.rm = TRUE)`); R's default `NA` is `None`, which keeps the whole matrix or data
/// frame, and a catch vector ignores it. `reg_int` is R's `reg_int` counted from 0: the first
/// and the last row of the regression, in either order; rows beyond the classes are missing.
///
/// Fails as R stops, in R's order: a column beyond the catch ([`Error::InvalidCatchColumn`]), a
/// catch of another length than the mid-lengths ([`Error::CatchLengthMismatch`]), a regression
/// without a complete case ([`Error::RegressionNoCases`]) or with an infinite value
/// ([`Error::RegressionNotFinite`]), and a line R cannot draw, its intercept or the slope it
/// reads not finite ([`Error::LineNotFinite`]). A whole matrix of several columns, or a whole
/// data frame of more columns than rows, gives R more means than mid-lengths and stops it in the
/// plot; Rust stops before the regression ([`Error::CatchColumnsRequired`]).
pub fn powell_wetherall(
    mid_lengths: &[f64],
    catch: Catch<'_>,
    catch_columns: Option<&[usize]>,
    reg_int: (usize, usize),
) -> Result<PowellWetherall> {
    // lines 86-95: the catch
    let catch = pw_catch(catch, catch_columns)?;
    // lines 99-102: classes.num
    let classes_num = length_classes(mid_lengths);
    let n = classes_num.len();
    // lines 108-112: if(length(classes) != length(catch[,1])) stop(...), for a vector
    // length(catch)
    let rows = match &catch {
        PwCatch::Vector(v) => v.len(),
        PwCatch::Matrix(m) | PwCatch::Frame(m) => m.nrows(),
    };
    if rows != n {
        return Err(Error::CatchLengthMismatch {
            classes: n,
            catch: rows,
        });
    }

    // lines 120-122: interval <- (classes.num[2] - classes.num[1]) / 2; Lprime <- classes.num
    // - interval
    let interval = half_interval(&classes_num);
    let lprime: Vec<f64> = classes_num.iter().map(|c| c - interval).collect();
    // lines 117-131: c_midlength <- catch * classes.num; Lmean[i] <-
    // sum(c_midlength[i:length(c_midlength)]) / sum(catch[i:length(catch)])
    let lmean = match catch {
        PwCatch::Vector(catch) => {
            let c_midlength: Vec<f64> =
                catch.iter().zip(&classes_num).map(|(c, l)| c * l).collect();
            (0..n)
                .map(|i| {
                    rnum::sum(c_midlength[i..].iter().copied())
                        / rnum::sum(catch[i..].iter().copied())
                })
                .collect()
        }
        // The matrix's length is n * ncol: R's Lmean is longer than Lprime, and plot() stops
        PwCatch::Matrix(_) => return Err(Error::CatchColumnsRequired),
        PwCatch::Frame(frame) => frame_means(frame, &classes_num)?,
    };
    // line 134: Lmean_Lprime <- Lmean - Lprime
    let lmean_lprime: Vec<f64> = lmean.iter().zip(&lprime).map(|(m, l)| m - l).collect();

    // lines 172-180: df.BH.cut <- df.BH[cutter[1]:cutter[2], ]; lm(Lmean_Lprime ~ Lprime): the
    // rows in R's order, NA beyond the classes
    let (first, last) = reg_int;
    let cut: Vec<usize> = if first <= last {
        (first..=last).collect()
    } else {
        (last..=first).rev().collect()
    };
    let at = |v: &[f64], i: usize| v.get(i).copied().unwrap_or(f64::NAN);
    let x: Vec<f64> = cut.iter().map(|&i| at(&lprime, i)).collect();
    let y: Vec<f64> = cut.iter().map(|&i| at(&lmean_lprime, i)).collect();
    let fit = lm_line(&x, &y)?;
    // lines 183-186: the coefficients by position, so with a rank of 1 the "slope" is the
    // intercept's standard error
    let intercept_lm1 = fit.summary_coefficient(1);
    let slope_lm1 = fit.summary_coefficient(2);
    let se_slope_lm1 = fit.summary_coefficient(4);
    let se_intercept_lm1 = fit.summary_coefficient(3);
    // qt(0.975, sum_lm1$df[2]): the residual degrees of freedom (the intercept's interval,
    // with df[1], is not returned)
    #[allow(clippy::cast_precision_loss)] // a count of points, far below 2^53
    let t = qt(0.975, fit.df_residual as f64, true, false);

    // lines 191 and 195: SE_slope <- abs(se_slope_lm1); SE_intercept <- abs(se_intercept_lm1)
    let se_slope = se_slope_lm1.abs();
    let se_intercept = se_intercept_lm1.abs();
    // lines 200-207: Linf, its standard error and confidence interval
    let linf = -intercept_lm1 / slope_lm1;
    let se_linf = (se_intercept.abs() / intercept_lm1.abs() + se_slope.abs() / slope_lm1.abs())
        * (intercept_lm1.abs() / slope_lm1.abs());
    let confi_linf = se_linf * t;
    // lines 210-213: Z/K
    let zk = -(1.0 + slope_lm1) / slope_lm1;
    let se_zk = se_slope.abs();
    let confi_zk = se_zk * t;

    // line 222: abline(a = intercept_lm1, b = slope_lm1) stops with "'a' and 'b' must be
    // finite"
    if !intercept_lm1.is_finite() || !slope_lm1.is_finite() {
        return Err(Error::LineNotFinite {
            intercept: intercept_lm1,
            slope: slope_lm1,
        });
    }
    Ok(PowellWetherall {
        lmean_lprime,
        lprime,
        fit,
        linf,
        se_linf,
        // Linf.BH + c(-confi_Linf, confi_Linf)
        conf_int_linf: [linf + -confi_linf, linf + confi_linf],
        zk,
        se_zk,
        conf_int_zk: [zk + -confi_zk, zk + confi_zk],
    })
}

/// Lines 86-95: a catch matrix or data frame with `catch_columns` gives the column, or the
/// columns' `rowSums(na.rm = TRUE)`; without them (`is.na(catch_columns[1])`, so an empty
/// vector too) R keeps it whole. A matrix of one column is then its column, as R computes with
/// it. A catch vector ignores `catch_columns`.
fn pw_catch<'a>(catch: Catch<'a>, catch_columns: Option<&[usize]>) -> Result<PwCatch<'a>> {
    let (matrix, frame) = match catch {
        Catch::Vector(v) => return Ok(PwCatch::Vector(v.to_vec())),
        Catch::Matrix(m) => (m, false),
        Catch::Frame(m) => (m, true),
    };
    let columns = catch_columns.filter(|c| !c.is_empty());
    // catch[, catch_columns] ("subscript out of bounds", "undefined columns selected"), or
    // catch[, 1] in the length check without them
    let wanted = columns.unwrap_or(&[0]);
    if let Some(&column) = wanted.iter().find(|&&c| c >= matrix.ncols()) {
        return Err(Error::InvalidCatchColumn {
            column,
            ncol: matrix.ncols(),
        });
    }
    Ok(match columns {
        Some(columns) => PwCatch::Vector(column_catch(matrix, columns)),
        None if frame => PwCatch::Frame(matrix),
        None if matrix.ncols() == 1 => PwCatch::Vector(matrix.column(0).to_vec()),
        None => PwCatch::Matrix(matrix),
    })
}

/// Lines 117-131 for a whole data frame: `catch * classes.num` multiplies each column by the
/// mid-lengths, `length()` of a data frame is its number of columns, `x[i:k]` takes columns
/// and `sum()` adds their values, column after column, so `Lmean[i]` is the mean length of
/// columns `i` to the last, and `Lmean` is NA after the number of columns. More columns than
/// rows make `Lmean` longer than `Lprime`, and R stops in the plot.
fn frame_means(frame: ArrayView2<'_, f64>, classes_num: &[f64]) -> Result<Vec<f64>> {
    let (n, ncol) = frame.dim();
    if ncol > n {
        return Err(Error::CatchColumnsRequired);
    }
    // sum(df[i:ncol]): the values of the columns in R's column-major order
    let column_sum = |i: usize, f: &dyn Fn(usize, usize) -> f64| {
        rnum::sum(
            (i..ncol)
                .flat_map(|j| (0..n).map(move |r| (r, j)))
                .map(|(r, j)| f(r, j)),
        )
    };
    let c_midlength = |r: usize, j: usize| frame[[r, j]] * classes_num[r];
    let catch = |r: usize, j: usize| frame[[r, j]];
    let mut lmean = vec![f64::NAN; n];
    for (i, mean) in lmean.iter_mut().enumerate().take(ncol) {
        *mean = column_sum(i, &c_midlength) / column_sum(i, &catch);
    }
    Ok(lmean)
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant
mod tests {
    use ndarray::array;

    use super::*;

    #[test]
    fn means_and_line_by_hand() {
        // classes 10, 12, 14, 16 (width 2), catch 40, 30, 20, 10: Lprime 9, 11, 13, 15;
        // Lmean 12 (1200/100), 800/60, 440/30, 16
        let res = powell_wetherall(
            &[10.0, 12.0, 14.0, 16.0],
            Catch::Vector(&[40.0, 30.0, 20.0, 10.0]),
            None,
            (0, 3),
        )
        .unwrap();
        assert_eq!(res.lprime, vec![9.0, 11.0, 13.0, 15.0]);
        assert_eq!(res.lmean_lprime[0], 12.0 - 9.0);
        assert_eq!(res.lmean_lprime[1], 800.0 / 60.0 - 11.0);
        assert_eq!(res.lmean_lprime[3], 16.0 - 15.0);
        assert_eq!(res.fit.cases, 4);
        // Linf = -a/b and Z/K = -(1 + b)/b from the line's coefficients
        let [a, b] = res.fit.coefficients;
        assert_eq!(res.linf, -a / b);
        assert_eq!(res.zk, -(1.0 + b) / b);
        assert!(res.conf_int_linf[0] < res.linf && res.linf < res.conf_int_linf[1]);
    }

    #[test]
    fn reversed_reg_int_takes_the_same_points() {
        let lengths = [10.0, 12.0, 14.0, 16.0, 18.0];
        let catch = [50.0, 35.0, 22.0, 12.0, 5.0];
        let up = powell_wetherall(&lengths, Catch::Vector(&catch), None, (0, 4)).unwrap();
        let down = powell_wetherall(&lengths, Catch::Vector(&catch), None, (4, 0)).unwrap();
        assert_eq!(up.fit.cases, down.fit.cases);
        assert!((up.linf - down.linf).abs() < 1e-12);
    }

    #[test]
    fn rows_beyond_the_classes_are_left_out() {
        let lengths = [10.0, 12.0, 14.0, 16.0];
        let catch = [40.0, 30.0, 20.0, 10.0];
        let res = powell_wetherall(&lengths, Catch::Vector(&catch), None, (1, 9)).unwrap();
        assert_eq!(res.fit.cases, 3);
        let err = powell_wetherall(&lengths, Catch::Vector(&catch), None, (5, 9)).unwrap_err();
        assert!(matches!(err, Error::RegressionNoCases));
    }

    #[test]
    fn one_point_cannot_be_drawn() {
        // rank 1: summary's coefficients have one row, and [2] is the intercept's NaN
        // standard error
        let err = powell_wetherall(
            &[10.0, 12.0, 14.0],
            Catch::Vector(&[3.0, 2.0, 1.0]),
            None,
            (1, 1),
        )
        .unwrap_err();
        assert!(matches!(err, Error::LineNotFinite { .. }));
    }

    #[test]
    fn two_points_have_nan_errors() {
        let res = powell_wetherall(
            &[10.0, 12.0, 14.0],
            Catch::Vector(&[3.0, 2.0, 1.0]),
            None,
            (0, 1),
        )
        .unwrap();
        assert!(res.linf.is_finite());
        assert!(res.se_linf.is_nan() && res.se_zk.is_nan());
        assert!(res.conf_int_zk.iter().all(|v| v.is_nan()));
    }

    #[test]
    fn catch_columns_of_a_matrix() {
        let m = array![[10.0, 30.0], [8.0, 22.0], [5.0, 15.0], [2.0, 8.0]];
        let lengths = [10.0, 12.0, 14.0, 16.0];
        let summed =
            powell_wetherall(&lengths, Catch::Matrix(m.view()), Some(&[0, 1]), (0, 3)).unwrap();
        let vector = powell_wetherall(
            &lengths,
            Catch::Vector(&[40.0, 30.0, 20.0, 10.0]),
            None,
            (0, 3),
        )
        .unwrap();
        assert_eq!(summed, vector);
        // the whole matrix of several columns: R stops in the plot
        let err = powell_wetherall(&lengths, Catch::Matrix(m.view()), None, (0, 3)).unwrap_err();
        assert!(matches!(err, Error::CatchColumnsRequired));
        let err =
            powell_wetherall(&lengths, Catch::Matrix(m.view()), Some(&[2]), (0, 3)).unwrap_err();
        assert!(matches!(
            err,
            Error::InvalidCatchColumn { column: 2, ncol: 2 }
        ));
        // a vector ignores catch_columns
        let res = powell_wetherall(
            &lengths,
            Catch::Vector(&[40.0, 30.0, 20.0, 10.0]),
            Some(&[5]),
            (0, 3),
        )
        .unwrap();
        assert_eq!(res, vector);
    }

    #[test]
    fn a_whole_data_frame_gives_a_mean_per_column() {
        // two columns: Lmean[1] from both columns, Lmean[2] from the second; NA after
        let m = array![[10.0, 30.0], [8.0, 22.0], [5.0, 15.0], [2.0, 8.0]];
        let lengths = [10.0, 12.0, 14.0, 16.0];
        let res = powell_wetherall(&lengths, Catch::Frame(m.view()), None, (0, 1)).unwrap();
        let first = (100.0 + 96.0 + 70.0 + 32.0 + 300.0 + 264.0 + 210.0 + 128.0) / 100.0;
        let second = (300.0 + 264.0 + 210.0 + 128.0) / 75.0;
        assert_eq!(res.lmean_lprime[0], first - 9.0);
        assert_eq!(res.lmean_lprime[1], second - 11.0);
        assert!(res.lmean_lprime[2].is_nan() && res.lmean_lprime[3].is_nan());
        // more columns than rows: R stops in the plot
        let wide = array![[1.0, 2.0, 3.0], [1.0, 2.0, 3.0]];
        let err =
            powell_wetherall(&[10.0, 12.0], Catch::Frame(wide.view()), None, (0, 1)).unwrap_err();
        assert!(matches!(err, Error::CatchColumnsRequired));
    }

    #[test]
    fn a_catch_of_another_length_is_rejected() {
        let err = powell_wetherall(
            &[10.0, 12.0, 14.0],
            Catch::Vector(&[3.0, 2.0]),
            None,
            (0, 2),
        )
        .unwrap_err();
        assert!(matches!(
            err,
            Error::CatchLengthMismatch {
                classes: 3,
                catch: 2
            }
        ));
    }

    #[test]
    fn a_single_class_has_no_lprime() {
        let err = powell_wetherall(&[10.0], Catch::Vector(&[5.0]), None, (0, 0)).unwrap_err();
        assert!(matches!(err, Error::RegressionNoCases));
    }
}
