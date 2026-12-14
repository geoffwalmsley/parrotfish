//! Total mortality Z from the mean length or age: TropFishR's `Z_BevertonHolt` (`R/Z_BevertonHolt.R`
//! at the pinned commit), for length-frequency data ([`z_beverton_holt`]) and age composition
//! data ([`z_beverton_holt_age`]).
//!
//! Beverton and Holt (1956): of the fish at and above `L'` (`t'`), the length under full
//! exploitation, the mean length `Lmean` gives `Z = K (Linf - Lmean) / (Lmean - L')`, and the
//! mean age `tmean` gives `Z = 1 / (tmean - t')`. The R behaviours reproduced on purpose are
//! listed in TECHNICAL.md, "Z_BevertonHolt".

use ndarray::ArrayView2;

use super::catch_curve::{AgeClasses, Catch, age_classes, column_catch, length_classes};
use crate::error::{Error, Result};
use crate::rnum;

/// The result of [`z_beverton_holt`] and [`z_beverton_holt_age`]: the three values R adds to
/// `param`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ZBevertonHolt {
    /// `Lmean` (length data) or `tmean` (age data): the mean length or age of the catch from
    /// the class nearest `Lprime_tprime` on.
    pub mean: f64,
    /// `Lprime` or `tprime`: `Lprime_tprime` less half the width of the first class (not the
    /// lower bound of the class nearest it).
    pub prime: f64,
    /// `Z`: total mortality.
    pub z: f64,
}

/// Z from the mean length: TropFishR's `Z_BevertonHolt(param, catch_columns, Lprime_tprime)`
/// (`R/Z_BevertonHolt.R`, lines 52-105) for length-frequency data (`param$midLengths`).
///
/// `linf` and `k` are `param$Linf` and `param$K` (NaN for R's NA gives a NaN Z).
/// `catch_columns` (0-based) picks the column of a catch matrix or data frame, or sums several
/// (`rowSums(na.rm = TRUE)`); R's default `NA` is `None`, and a catch vector ignores it.
///
/// Fails as R stops, in R's order: a catch matrix without `catch_columns`
/// ([`Error::CatchColumnsRequired`]), a column beyond it ([`Error::InvalidCatchColumn`]), a
/// catch of another length than the mid-lengths ([`Error::CatchLengthMismatch`]), and no class
/// nearest `lprime`, when it or every mid-length is NA ([`Error::NoPrimeClass`]).
pub fn z_beverton_holt(
    mid_lengths: &[f64],
    catch: Catch<'_>,
    linf: f64,
    k: f64,
    lprime: f64,
    catch_columns: Option<&[usize]>,
) -> Result<ZBevertonHolt> {
    // lines 56-62: the catch vector
    let catch = catch_vector(catch, catch_columns)?;
    // lines 67-71: classes.num, and the class nearest Lprime_tprime
    let classes_num = length_classes(mid_lengths);
    let ind = nearest_class(&classes_num, lprime);
    // lines 77-79: if(inherits(catch, 'numeric')) if(length(classes) != length(catch)) stop(...)
    check_lengths(&classes_num, &catch)?;
    let ind = ind.ok_or(Error::NoPrimeClass(lprime))?;
    // lines 84-85: interval <- (classes.num[2] - classes.num[1]) / 2; Lprime_tprime <-
    // Lprime_tprime - interval
    let lprime = lprime - half_interval(&classes_num);
    // lines 89-94: c_midlength <- catch * classes.num; Lmean <- sum(c_midlength[ind:n], na.rm =
    // TRUE) / sum(catch[ind:n], na.rm = TRUE)
    let c_midlength: Vec<f64> = catch.iter().zip(&classes_num).map(|(c, l)| c * l).collect();
    let lmean = sum_na_rm(&c_midlength[ind..]) / sum_na_rm(&catch[ind..]);
    // line 96: Z <- K * (Linf - Lmean) / (Lmean - Lprime_tprime)
    let z = k * (linf - lmean) / (lmean - lprime);
    Ok(ZBevertonHolt {
        mean: lmean,
        prime: lprime,
        z,
    })
}

/// Z from the mean age: TropFishR's `Z_BevertonHolt(param, catch_columns, Lprime_tprime)`
/// (`R/Z_BevertonHolt.R`, lines 107-140) for age composition data: `ages` is `param$age` if the
/// list has it, else `param$midAge` (R only takes them when the list has no `midLengths`).
///
/// `catch_columns` and the failures are those of [`z_beverton_holt`]; Rust also rejects an
/// empty age label ([`Error::EmptyAgeLabel`], as `catch_curve_age`).
pub fn z_beverton_holt_age(
    ages: AgeClasses<'_>,
    catch: Catch<'_>,
    tprime: f64,
    catch_columns: Option<&[usize]>,
) -> Result<ZBevertonHolt> {
    let catch = catch_vector(catch, catch_columns)?;
    // lines 110-115
    let classes_num = age_classes(ages)?;
    let ind = nearest_class(&classes_num, tprime);
    // lines 118-120
    check_lengths(&classes_num, &catch)?;
    let ind = ind.ok_or(Error::NoPrimeClass(tprime))?;
    // lines 122-123
    let tprime = tprime - half_interval(&classes_num);
    // lines 125-129: sample.size <- sum(catch_for_tprime, na.rm = TRUE); sum.age.number <-
    // sum(catch_for_tprime * classes.num_for_tprime, na.rm = TRUE); tmean <- sum.age.number /
    // sample.size
    let catch_for_tprime = &catch[ind..];
    let sample_size = sum_na_rm(catch_for_tprime);
    let products: Vec<f64> = catch_for_tprime
        .iter()
        .zip(&classes_num[ind..])
        .map(|(c, t)| c * t)
        .collect();
    let tmean = sum_na_rm(&products) / sample_size;
    // line 131: Z.BH <- 1 / (tmean - Lprime_tprime)
    Ok(ZBevertonHolt {
        mean: tmean,
        prime: tprime,
        z: 1.0 / (tmean - tprime),
    })
}

/// Lines 56-62: a catch matrix (or data frame) needs `catch_columns` (`is.na(catch_columns[1])`
/// stops, so an empty vector does too), and takes the column, or the columns'
/// `rowSums(na.rm = TRUE)`; a catch vector is taken as it is.
fn catch_vector(catch: Catch<'_>, catch_columns: Option<&[usize]>) -> Result<Vec<f64>> {
    let matrix: ArrayView2<'_, f64> = match catch {
        Catch::Vector(v) => return Ok(v.to_vec()),
        Catch::Matrix(m) | Catch::Frame(m) => m,
    };
    let columns = catch_columns
        .filter(|c| !c.is_empty())
        .ok_or(Error::CatchColumnsRequired)?;
    // res$catch[, catch_columns]: "subscript out of bounds" (a matrix) or "undefined columns
    // selected" (a data frame)
    if let Some(&column) = columns.iter().find(|&&c| c >= matrix.ncols()) {
        return Err(Error::InvalidCatchColumn {
            column,
            ncol: matrix.ncols(),
        });
    }
    Ok(column_catch(matrix, columns))
}

/// `which.min(abs(classes.num - Lprime_tprime))`: the first class nearest, NA ignored; `None`
/// (R's `integer(0)`) when every distance is NA.
pub(super) fn nearest_class(classes_num: &[f64], prime: f64) -> Option<usize> {
    let mut best: Option<(usize, f64)> = None;
    for (i, &c) in classes_num.iter().enumerate() {
        let d = (c - prime).abs();
        if d.is_nan() {
            continue;
        }
        // which.min keeps the first of ties
        if best.is_none_or(|(_, b)| d < b) {
            best = Some((i, d));
        }
    }
    best.map(|(i, _)| i)
}

/// The length check of lines 77-79 (118-120): R checks a catch of type double only
/// (`inherits(catch, 'numeric')`), which Rust's always is.
fn check_lengths(classes_num: &[f64], catch: &[f64]) -> Result<()> {
    if classes_num.len() == catch.len() {
        Ok(())
    } else {
        Err(Error::CatchLengthMismatch {
            classes: classes_num.len(),
            catch: catch.len(),
        })
    }
}

/// `(classes.num[2] - classes.num[1]) / 2`, NA with a single class.
pub(super) fn half_interval(classes_num: &[f64]) -> f64 {
    match classes_num {
        [first, second, ..] => (second - first) / 2.0,
        _ => f64::NAN,
    }
}

/// `sum(x, na.rm = TRUE)`: R's sum ([`rnum::sum`]) of the values that are not NA or NaN.
fn sum_na_rm(x: &[f64]) -> f64 {
    rnum::sum(x.iter().copied().filter(|v| !v.is_nan()))
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant
mod tests {
    use ndarray::array;

    use super::*;

    #[test]
    fn mean_length_by_hand() {
        // classes 10, 12, 14, 16 (width 2), catch 40, 30, 20, 10, L' = 12: from the class 12,
        // Lmean = (30*12 + 20*14 + 10*16) / 60 = 800/60; Lprime = 12 - 1 = 11;
        // Z = 0.5 * (30 - 40/3) / (40/3 - 11)
        let res = z_beverton_holt(
            &[10.0, 12.0, 14.0, 16.0],
            Catch::Vector(&[40.0, 30.0, 20.0, 10.0]),
            30.0,
            0.5,
            12.0,
            None,
        )
        .unwrap();
        assert_eq!(res.mean, 800.0 / 60.0);
        assert_eq!(res.prime, 11.0);
        assert_eq!(res.z, 0.5 * (30.0 - 800.0 / 60.0) / (800.0 / 60.0 - 11.0));
    }

    #[test]
    fn mean_age_by_hand() {
        // ages 1..4, catch 40, 30, 20, 10, t' = 2: tmean = (60 + 60 + 40) / 60 = 8/3,
        // tprime = 1.5, Z = 1 / (8/3 - 1.5)
        let res = z_beverton_holt_age(
            AgeClasses::Numeric(&[1.0, 2.0, 3.0, 4.0]),
            Catch::Vector(&[40.0, 30.0, 20.0, 10.0]),
            2.0,
            None,
        )
        .unwrap();
        assert_eq!(res.mean, 160.0 / 60.0);
        assert_eq!(res.prime, 1.5);
        assert_eq!(res.z, 1.0 / (160.0 / 60.0 - 1.5));
    }

    #[test]
    fn lprime_is_the_given_value_less_half_a_class() {
        // 13 is nearest the class 12 (first of the tie 12 and 14), but Lprime is 13 - 1
        let res = z_beverton_holt(
            &[10.0, 12.0, 14.0, 16.0],
            Catch::Vector(&[40.0, 30.0, 20.0, 10.0]),
            30.0,
            0.5,
            13.0,
            None,
        )
        .unwrap();
        assert_eq!(res.mean, 800.0 / 60.0);
        assert_eq!(res.prime, 12.0);
    }

    #[test]
    fn nearest_class_is_which_min() {
        assert_eq!(nearest_class(&[10.0, 12.0, 14.0], 13.0), Some(1));
        assert_eq!(nearest_class(&[f64::NAN, 12.0, 14.0], 0.0), Some(1));
        assert_eq!(nearest_class(&[10.0, 12.0], f64::INFINITY), Some(0));
        assert_eq!(nearest_class(&[10.0, 12.0], f64::NAN), None);
        assert_eq!(nearest_class(&[f64::NAN], 1.0), None);
        assert_eq!(nearest_class(&[], 1.0), None);
    }

    #[test]
    fn a_missing_mid_length_counts_in_the_denominator_only() {
        // c_midlength is NA for the class, but its catch is summed: (80*12 + 10*16) / 110
        let res = z_beverton_holt(
            &[10.0, 12.0, f64::NAN, 16.0],
            Catch::Vector(&[100.0, 80.0, 20.0, 10.0]),
            30.0,
            0.5,
            12.0,
            None,
        )
        .unwrap();
        assert_eq!(res.mean, (80.0 * 12.0 + 10.0 * 16.0) / 110.0);
    }

    #[test]
    fn catch_columns_pick_or_sum() {
        let catch = array![[1.0, 10.0], [2.0, f64::NAN], [3.0, 30.0]];
        let ml = [10.0, 12.0, 14.0];
        let one = z_beverton_holt(
            &ml,
            Catch::Matrix(catch.view()),
            30.0,
            0.5,
            10.0,
            Some(&[0]),
        )
        .unwrap();
        assert_eq!(one.mean, (10.0 + 24.0 + 42.0) / 6.0);
        let both = z_beverton_holt(
            &ml,
            Catch::Matrix(catch.view()),
            30.0,
            0.5,
            10.0,
            Some(&[1, 0]),
        )
        .unwrap();
        assert_eq!(both.mean, (110.0 + 24.0 + 33.0 * 14.0) / 46.0);
        // a catch vector ignores them
        let v = z_beverton_holt(
            &ml,
            Catch::Vector(&[1.0, 2.0, 3.0]),
            30.0,
            0.5,
            10.0,
            Some(&[5]),
        )
        .unwrap();
        assert_eq!(v, one);
    }

    #[test]
    fn a_single_class_has_no_interval() {
        let res = z_beverton_holt(&[50.0], Catch::Vector(&[10.0]), 100.0, 0.3, 50.0, None).unwrap();
        assert_eq!(res.mean, 50.0);
        assert!(res.prime.is_nan() && res.z.is_nan());
    }

    #[test]
    fn age_labels_take_the_plus_group() {
        let labels = ["1", "2", "3+"];
        let res = z_beverton_holt_age(
            AgeClasses::Labels(&labels),
            Catch::Vector(&[30.0, 20.0, 10.0]),
            2.0,
            None,
        )
        .unwrap();
        assert_eq!(res.mean, (40.0 + 30.0) / 30.0);
        assert_eq!(
            z_beverton_holt_age(
                AgeClasses::Labels(&["1", ""]),
                Catch::Vector(&[1.0, 2.0]),
                1.0,
                None
            ),
            Err(Error::EmptyAgeLabel { index: 1 })
        );
    }

    #[test]
    fn r_stops() {
        let catch = array![[1.0, 10.0], [2.0, 20.0]];
        let ml = [10.0, 12.0];
        assert_eq!(
            z_beverton_holt(&ml, Catch::Matrix(catch.view()), 30.0, 0.5, 10.0, None),
            Err(Error::CatchColumnsRequired)
        );
        assert_eq!(
            z_beverton_holt(&ml, Catch::Frame(catch.view()), 30.0, 0.5, 10.0, Some(&[])),
            Err(Error::CatchColumnsRequired)
        );
        assert_eq!(
            z_beverton_holt(
                &ml,
                Catch::Matrix(catch.view()),
                30.0,
                0.5,
                10.0,
                Some(&[2])
            ),
            Err(Error::InvalidCatchColumn { column: 2, ncol: 2 })
        );
        assert_eq!(
            z_beverton_holt(&ml, Catch::Vector(&[1.0]), 30.0, 0.5, 10.0, None),
            Err(Error::CatchLengthMismatch {
                classes: 2,
                catch: 1
            })
        );
        assert!(matches!(
            z_beverton_holt(&ml, Catch::Vector(&[1.0, 2.0]), 30.0, 0.5, f64::NAN, None),
            Err(Error::NoPrimeClass(p)) if p.is_nan()
        ));
        // the length check comes before the missing class
        assert!(matches!(
            z_beverton_holt_age(
                AgeClasses::Numeric(&[1.0, 2.0]),
                Catch::Vector(&[1.0]),
                f64::NAN,
                None
            ),
            Err(Error::CatchLengthMismatch { .. })
        ));
    }
}
