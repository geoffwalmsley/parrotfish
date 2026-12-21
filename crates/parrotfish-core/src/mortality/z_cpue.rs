//! Total mortality Z from catch per unit of effort by age: TropFishR's `Z_CPUE` (`R/Z_CPUE.R`
//! at the pinned commit), with the standard method (Z between every pair of age groups),
//! Heincke's or Robson and Chapman's ([`z_cpue`]).
//!
//! The standard method takes Z between age groups `k < i` as
//! `ln(CPUE_k / CPUE_i) / (t_i - t_k)`; Heincke's as `-ln(sum of CPUE but the first / sum of
//! CPUE)`; Robson and Chapman's as `-ln(T / (sum of CPUE + T - 1))`, `T` the CPUE weighted by
//! their rank from 0. The R behaviours reproduced on purpose are listed in TECHNICAL.md,
//! "Z_CPUE".

use std::str::FromStr;

use super::catch_curve::{AgeClasses, age_classes};
use crate::error::{Error, Result};
use crate::rnum;
use crate::rnum::CMath;

/// `Z_CPUE`'s `method`: R's `switch(method, ...)` (`R/Z_CPUE.R`, lines 64-115).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ZCpueMethod {
    /// `"standard"` (R's default): the matrix `Z_mat` of Z between every pair of age groups.
    #[default]
    Standard,
    /// `"Heincke"`: one Z.
    Heincke,
    /// `"RobsonChapman"`: one Z.
    RobsonChapman,
}

impl FromStr for ZCpueMethod {
    type Err = Error;

    /// The method of an R name, case-sensitive as `switch()` is. Any other name is
    /// [`Error::UnknownZCpueMethod`]: R's `switch()` has no default branch and returns `NULL`.
    fn from_str(name: &str) -> Result<Self> {
        match name {
            "standard" => Ok(Self::Standard),
            "Heincke" => Ok(Self::Heincke),
            "RobsonChapman" => Ok(Self::RobsonChapman),
            _ => Err(Error::UnknownZCpueMethod(name.to_owned())),
        }
    }
}

/// The values of a column of [`ZMat`].
#[derive(Debug, Clone, PartialEq)]
pub enum ZMatValues {
    /// The cohort column: `cohort[1:(length(cohort) - 1)]`, the labels of the rows.
    Cohort(Vec<String>),
    /// A column of Z, NaN (R's NA) below the diagonal.
    Z(Vec<f64>),
}

/// A column of [`ZMat`]: its name, as R's data frame has it, and its values.
#[derive(Debug, Clone, PartialEq)]
pub struct ZMatColumn {
    /// The column's name: `"cohort"`, or a cohort label (`paste(cohort[i + 1])`).
    pub name: String,
    /// The column's values, a row per age group but the last.
    pub values: ZMatValues,
}

/// R's data frame `Z_mat` (the standard method): the column `cohort`, then a column of Z per
/// cohort from the second, named by its label.
///
/// Row `k` of the column of age group `i` (0-based, `k < i`) is Z between age groups `k` and
/// `i`. A label met twice overwrites its column in place, and the label `"cohort"` overwrites
/// the cohort column, as R's `df.HZ[[paste(cohort[i+1])]] <- ...` does: so there can be fewer
/// columns than age groups.
#[derive(Debug, Clone, PartialEq)]
pub struct ZMat {
    /// The columns, in R's order.
    pub columns: Vec<ZMatColumn>,
}

/// The result of [`z_cpue`]: what R adds to `param`.
#[derive(Debug, Clone, PartialEq)]
pub enum ZCpue {
    /// The standard method's `Z_mat`.
    ZMat(ZMat),
    /// Heincke's or Robson and Chapman's `Z`.
    Z(f64),
}

/// Z from CPUE by age: TropFishR's `Z_CPUE(param, method, omit_age1)` (`R/Z_CPUE.R`, lines
/// 54-116).
///
/// `cohort`, `age` and `cpue` are `param$cohort` (as `paste()` writes them), `param$age`
/// (numbers, or labels such as `"7+"`, read up to the `+`) and `param$CPUE`. `omit_age1` drops
/// the first CPUE for Heincke's and Robson and Chapman's methods; the standard method does not
/// use it. Those two methods use only `cpue`.
///
/// A zero CPUE gives an infinite Z, a negative one NaN, and a missing (NaN) CPUE or age NaN
/// where it is used, as in R.
///
/// Fails where R has no defined result: fewer than two age groups
/// ([`Error::TooFewCpueAgeGroups`]); for the standard method, cohorts, ages and CPUE of
/// different lengths ([`Error::CpueLengthMismatch`]) and an empty age label
/// ([`Error::EmptyAgeLabel`]).
pub fn z_cpue(
    cohort: &[&str],
    age: AgeClasses<'_>,
    cpue: &[f64],
    method: ZCpueMethod,
    omit_age1: bool,
) -> Result<ZCpue> {
    match method {
        ZCpueMethod::Standard => z_mat(cohort, age, cpue).map(ZCpue::ZMat),
        ZCpueMethod::Heincke => heincke(cpue, omit_age1).map(ZCpue::Z),
        ZCpueMethod::RobsonChapman => robson_chapman(cpue, omit_age1).map(ZCpue::Z),
    }
}

/// The standard method (lines 66-86).
fn z_mat(cohort: &[&str], age: AgeClasses<'_>, cpue: &[f64]) -> Result<ZMat> {
    // lines 58-62: classes.num <- as.numeric(do.call(rbind, strsplit(classes, split =
    // "\\+"))[, 1])
    let classes_num = age_classes(age)?;
    let n = classes_num.len();
    if cohort.len() != n || cpue.len() != n {
        return Err(Error::CpueLengthMismatch {
            cohort: cohort.len(),
            ages: n,
            cpue: cpue.len(),
        });
    }
    // for(i in 2:length(classes.num)) counts down with one age group
    if n < 2 {
        return Err(Error::TooFewCpueAgeGroups {
            groups: n,
            omit_age1: false,
        });
    }
    // line 67: df.HZ <- data.frame(cohort = cohort[1:(length(cohort)-1)])
    let mut columns = vec![ZMatColumn {
        name: "cohort".to_owned(),
        values: ZMatValues::Cohort(cohort[..n - 1].iter().map(|&c| c.to_owned()).collect()),
    }];
    // lines 69-76, 0-based: for(i in 2:n) { Zi <- rep(NA, n - 1); for(k in 1:(i-1)) Zi[k] <-
    // round((1 / (classes.num[i] - classes.num[k])) * (log(CPUE[k] / CPUE[i])), digits = 2) }
    for i in 1..n {
        let mut zi = vec![f64::NAN; n - 1];
        for (k, z) in zi.iter_mut().enumerate().take(i) {
            *z = rnum::round(
                (1.0 / (classes_num[i] - classes_num[k])) * (cpue[k] / cpue[i]).c_log(),
                2.0,
            );
        }
        // lines 77-79: df.HZ[[paste(cohort[i+1])]] <- result_Z[[i]]: a name already there
        // (a duplicate label, or "cohort") is overwritten in place
        let name = cohort[i];
        let values = ZMatValues::Z(zi);
        match columns.iter_mut().find(|c| c.name == name) {
            Some(column) => column.values = values,
            None => columns.push(ZMatColumn {
                name: name.to_owned(),
                values,
            }),
        }
    }
    Ok(ZMat { columns })
}

/// `if(omit_age1) CPUE <- CPUE[-1]`, and at least two CPUE left (`CPUE[2:length(CPUE)]` counts
/// down otherwise).
fn omitted(cpue: &[f64], omit_age1: bool) -> Result<&[f64]> {
    let cpue = if omit_age1 {
        cpue.get(1..).unwrap_or_default()
    } else {
        cpue
    };
    if cpue.len() < 2 {
        return Err(Error::TooFewCpueAgeGroups {
            groups: cpue.len(),
            omit_age1,
        });
    }
    Ok(cpue)
}

/// Heincke's method (lines 88-97).
fn heincke(cpue: &[f64], omit_age1: bool) -> Result<f64> {
    let cpue = omitted(cpue, omit_age1)?;
    // CPUE.H.n <- CPUE[2:length(CPUE)]; CPUE.H.d <- CPUE[1:length(CPUE)]
    // Z.H = - log((sum(CPUE.H.n)) / (sum(CPUE.H.d)))
    let n = rnum::sum(cpue[1..].iter().copied());
    let d = rnum::sum(cpue.iter().copied());
    Ok(-(n / d).c_log())
}

/// Robson and Chapman's method (lines 98-107).
fn robson_chapman(cpue: &[f64], omit_age1: bool) -> Result<f64> {
    let cpue = omitted(cpue, omit_age1)?;
    // sum_CPUE.H.n <- sum(CPUE[2:length(CPUE)] * 1:(length(CPUE)-1))
    #[allow(clippy::cast_precision_loss)] // exact below 2^53 age groups
    let sum_n = rnum::sum(
        cpue[1..]
            .iter()
            .enumerate()
            .map(|(j, &c)| c * (j + 1) as f64),
    );
    // sum_CPUE.H.d <- sum(CPUE[1:length(CPUE)])
    let sum_d = rnum::sum(cpue.iter().copied());
    // Z.H = -log((sum_CPUE.H.n)/(sum_CPUE.H.d + sum_CPUE.H.n - 1))
    Ok(-(sum_n / (sum_d + sum_n - 1.0)).c_log())
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant
mod tests {
    use super::*;

    fn z_columns(res: &ZCpue) -> Vec<(&str, &ZMatValues)> {
        let ZCpue::ZMat(m) = res else {
            panic!("not a Z_mat")
        };
        m.columns
            .iter()
            .map(|c| (c.name.as_str(), &c.values))
            .collect()
    }

    fn z(values: &ZMatValues) -> &[f64] {
        match values {
            ZMatValues::Z(z) => z,
            ZMatValues::Cohort(_) => panic!("the cohort column"),
        }
    }

    fn round2(x: f64) -> f64 {
        rnum::round(x, 2.0)
    }

    #[test]
    fn standard_matrix_by_hand() {
        // ages 1, 2, 4, CPUE 800, 200, 50: Z(1,2) = ln 4, Z(1,4) = ln 16 / 3, Z(2,4) = ln 4 / 2
        let res = z_cpue(
            &["a", "b", "c"],
            AgeClasses::Numeric(&[1.0, 2.0, 4.0]),
            &[800.0, 200.0, 50.0],
            ZCpueMethod::Standard,
            false,
        )
        .unwrap();
        let cols = z_columns(&res);
        assert_eq!(cols.len(), 3);
        assert_eq!(cols[0].0, "cohort");
        assert_eq!(
            cols[0].1,
            &ZMatValues::Cohort(vec!["a".to_owned(), "b".to_owned()])
        );
        assert_eq!(cols[1].0, "b");
        let b = z(cols[1].1);
        assert_eq!(b[0], round2(4.0_f64.c_log()));
        assert_eq!(b[0], 1.39);
        assert!(b[1].is_nan());
        assert_eq!(cols[2].0, "c");
        assert_eq!(z(cols[2].1), [0.92, 0.69]); // ln 16 / 3 = 0.924, ln 4 / 2 = 0.693
    }

    #[test]
    fn standard_rounds_as_r_to_exactly_0_6() {
        // test-mortality.R: 500 exp(-0.6 age) gives 0.6 everywhere after round(, 2)
        let ages: Vec<f64> = (1..=6).map(f64::from).collect();
        let cpue: Vec<f64> = ages.iter().map(|a| 500.0 * (-0.6 * a).c_exp()).collect();
        let labels = ["c1", "c2", "c3", "c4", "c5", "c6"];
        let res = z_cpue(
            &labels,
            AgeClasses::Numeric(&ages),
            &cpue,
            ZCpueMethod::default(),
            false,
        )
        .unwrap();
        for (_, values) in &z_columns(&res)[1..] {
            assert!(z(values).iter().filter(|v| !v.is_nan()).all(|&v| v == 0.6));
        }
    }

    #[test]
    fn heincke_and_robson_chapman_by_hand() {
        let cpue = [100.0, 50.0, 30.0, 20.0];
        // Heincke: -ln(100 / 200)
        assert_eq!(
            z_cpue(
                &[],
                AgeClasses::Numeric(&[]),
                &cpue,
                ZCpueMethod::Heincke,
                false
            )
            .unwrap(),
            ZCpue::Z(-(0.5_f64).c_log())
        );
        // omit_age1, of 50, 30, 20: -ln(50 / 100)
        assert_eq!(
            z_cpue(
                &[],
                AgeClasses::Numeric(&[]),
                &cpue,
                ZCpueMethod::Heincke,
                true
            )
            .unwrap(),
            ZCpue::Z(-(0.5_f64).c_log())
        );
        // Robson and Chapman: T = 50 + 60 + 60 = 170, -ln(170 / (200 + 170 - 1))
        assert_eq!(
            z_cpue(
                &[],
                AgeClasses::Numeric(&[]),
                &cpue,
                ZCpueMethod::RobsonChapman,
                false
            )
            .unwrap(),
            ZCpue::Z(-(170.0_f64 / 369.0).c_log())
        );
        // omit_age1: 50, 30, 20: T = 30 + 40 = 70, -ln(70 / (100 + 70 - 1))
        assert_eq!(
            z_cpue(
                &[],
                AgeClasses::Numeric(&[]),
                &cpue,
                ZCpueMethod::RobsonChapman,
                true
            )
            .unwrap(),
            ZCpue::Z(-(70.0_f64 / 169.0).c_log())
        );
    }

    #[test]
    fn plus_group_and_odd_age_labels() {
        // "3+" is 3; "+" splits into "", NA; "x" is NA
        let res = z_cpue(
            &["a", "b", "c", "d"],
            AgeClasses::Labels(&["1", "+", "x", "3+"]),
            &[400.0, 200.0, 100.0, 50.0],
            ZCpueMethod::Standard,
            false,
        )
        .unwrap();
        let cols = z_columns(&res);
        assert!(z(cols[1].1)[0].is_nan());
        assert!(z(cols[2].1)[0].is_nan());
        assert_eq!(z(cols[3].1)[0], round2((1.0 / 2.0) * 8.0_f64.c_log()));
        assert!(z(cols[3].1)[1].is_nan() && z(cols[3].1)[2].is_nan());
        // an empty label: R's rbind() would drop it; Rust rejects it
        assert_eq!(
            z_cpue(
                &["a", "b"],
                AgeClasses::Labels(&["1", ""]),
                &[2.0, 1.0],
                ZCpueMethod::Standard,
                false
            ),
            Err(Error::EmptyAgeLabel { index: 1 })
        );
    }

    #[test]
    fn duplicate_labels_overwrite_their_column() {
        let res = z_cpue(
            &["a", "b", "b", "c"],
            AgeClasses::Numeric(&[1.0, 2.0, 3.0, 4.0]),
            &[800.0, 400.0, 200.0, 100.0],
            ZCpueMethod::Standard,
            false,
        )
        .unwrap();
        let cols = z_columns(&res);
        let names: Vec<&str> = cols.iter().map(|c| c.0).collect();
        assert_eq!(names, ["cohort", "b", "c"]);
        // the second b (age 3) replaced the first (age 2): two values, not one
        assert_eq!(z(cols[1].1)[..2], [0.69, 0.69]);
        assert!(z(cols[1].1)[2].is_nan());
        // a label "cohort" overwrites the cohort column with Z
        let res = z_cpue(
            &["a", "cohort", "b"],
            AgeClasses::Numeric(&[1.0, 2.0, 3.0]),
            &[400.0, 200.0, 100.0],
            ZCpueMethod::Standard,
            false,
        )
        .unwrap();
        let cols = z_columns(&res);
        assert_eq!(cols.len(), 2);
        assert_eq!(cols[0].0, "cohort");
        assert_eq!(z(cols[0].1)[0], 0.69);
    }

    #[test]
    fn zero_negative_and_missing_cpue() {
        let res = z_cpue(
            &["a", "b", "c"],
            AgeClasses::Numeric(&[1.0, 2.0, 3.0]),
            &[100.0, 0.0, -5.0],
            ZCpueMethod::Standard,
            false,
        )
        .unwrap();
        let cols = z_columns(&res);
        assert_eq!(z(cols[1].1)[0], f64::INFINITY); // log(100 / 0)
        assert!(z(cols[2].1)[0].is_nan()); // log(-20)
        assert_eq!(z(cols[2].1)[1], f64::NEG_INFINITY); // log(0 / -5) = log(-0)
        let cpue_na = [100.0, f64::NAN, 30.0];
        assert!(matches!(
            z_cpue(&[], AgeClasses::Numeric(&[]), &cpue_na, ZCpueMethod::Heincke, false),
            Ok(ZCpue::Z(z)) if z.is_nan()
        ));
        // Robson and Chapman with nothing after the first: -log(0 / -0.5) = -log(-0) = Inf
        assert_eq!(
            z_cpue(
                &[],
                AgeClasses::Numeric(&[]),
                &[0.5, 0.0, 0.0],
                ZCpueMethod::RobsonChapman,
                false
            ),
            Ok(ZCpue::Z(f64::INFINITY))
        );
    }

    #[test]
    fn rejects_too_few_age_groups() {
        assert_eq!(
            z_cpue(
                &["a"],
                AgeClasses::Numeric(&[1.0]),
                &[10.0],
                ZCpueMethod::Standard,
                false
            ),
            Err(Error::TooFewCpueAgeGroups {
                groups: 1,
                omit_age1: false
            })
        );
        for method in [ZCpueMethod::Heincke, ZCpueMethod::RobsonChapman] {
            assert_eq!(
                z_cpue(&[], AgeClasses::Numeric(&[]), &[10.0], method, false),
                Err(Error::TooFewCpueAgeGroups {
                    groups: 1,
                    omit_age1: false
                })
            );
            assert_eq!(
                z_cpue(&[], AgeClasses::Numeric(&[]), &[10.0, 5.0], method, true),
                Err(Error::TooFewCpueAgeGroups {
                    groups: 1,
                    omit_age1: true
                })
            );
            assert_eq!(
                z_cpue(&[], AgeClasses::Numeric(&[]), &[], method, true),
                Err(Error::TooFewCpueAgeGroups {
                    groups: 0,
                    omit_age1: true
                })
            );
        }
    }

    #[test]
    fn rejects_lengths_that_differ_and_unknown_methods() {
        assert_eq!(
            z_cpue(
                &["a", "b", "c"],
                AgeClasses::Numeric(&[1.0, 2.0, 3.0]),
                &[10.0, 5.0],
                ZCpueMethod::Standard,
                false
            ),
            Err(Error::CpueLengthMismatch {
                cohort: 3,
                ages: 3,
                cpue: 2
            })
        );
        assert_eq!(
            "heincke".parse::<ZCpueMethod>(),
            Err(Error::UnknownZCpueMethod("heincke".to_owned()))
        );
        assert_eq!(
            "RobsonChapman".parse::<ZCpueMethod>(),
            Ok(ZCpueMethod::RobsonChapman)
        );
    }
}
