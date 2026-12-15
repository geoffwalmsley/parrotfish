//! Raising length-frequency samples to the total catch: TropFishR's `lfqRaise`
//! (`R/lfqRaise.R` at the pinned commit), which `VPA(landings = )` calls (`R/VPA.R`, lines
//! 249-265).
//!
//! The sampled numbers of fish per length class are multiplied, sample by sample
//! ([`RaiseBy::Sample`]) or year by year ([`RaiseBy::Year`]), by the landings in kg over the
//! weight of the samples: measured (`sampleWeight`) or estimated from the length-weight
//! relationship, `sum(catch * a * midLengths^b)`.

use std::fmt;
use std::str::FromStr;

use chrono::NaiveDate;
use ndarray::Array2;

use super::LwUnit;
use crate::error::{Error, Result};
use crate::mortality::Catch;
use crate::rnum;

/// `by` (`raiseBy` in `VPA`): what gets one raising factor.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum RaiseBy {
    /// `"sample"` (R's default): each sample (column of the catch).
    #[default]
    Sample,
    /// `"year"`: all the samples of a year, from the dates.
    Year,
}

impl RaiseBy {
    /// R's name (`"sample"`, `"year"`), which also names the first column of the raising
    /// table.
    pub fn r_name(self) -> &'static str {
        match self {
            Self::Sample => "sample",
            Self::Year => "year",
        }
    }
}

impl fmt::Display for RaiseBy {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.r_name())
    }
}

impl FromStr for RaiseBy {
    type Err = Error;

    /// `"sample"` or `"year"`. Any other fails ([`Error::UnknownRaiseBy`]), as R's
    /// `match.arg(by, c("sample", "year"))` stops; R's partial matching (`"y"`) is not
    /// reproduced.
    fn from_str(name: &str) -> Result<Self> {
        match name {
            "sample" => Ok(Self::Sample),
            "year" => Ok(Self::Year),
            _ => Err(Error::UnknownRaiseBy(name.to_owned())),
        }
    }
}

/// One value per sample or year (`landings`, `sampleWeight`): an R numeric vector, with its
/// names if it has them. With [`RaiseBy::Year`], named values are matched to the years by
/// name; otherwise the names are ignored.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct PerGroup {
    /// The values, in kg.
    pub values: Vec<f64>,
    /// R's `names()`: `None` for an unnamed vector, else one name per value.
    pub names: Option<Vec<String>>,
}

impl PerGroup {
    /// Unnamed values.
    pub fn new(values: Vec<f64>) -> Self {
        Self {
            values,
            names: None,
        }
    }

    /// Named values, such as `c("2016" = 240000)`.
    pub fn named<S: Into<String>>(pairs: impl IntoIterator<Item = (S, f64)>) -> Self {
        let (names, values): (Vec<String>, Vec<f64>) =
            pairs.into_iter().map(|(n, v)| (n.into(), v)).unzip();
        Self {
            values,
            names: Some(names),
        }
    }
}

impl From<Vec<f64>> for PerGroup {
    fn from(values: Vec<f64>) -> Self {
        Self::new(values)
    }
}

/// `lfqRaise`'s arguments other than the lfq data.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct RaiseOptions {
    /// `landings`: the total landings in kg, one value per sample or year.
    pub landings: PerGroup,
    /// `sampleWeight`: the measured weight of the samples in kg, one value per sample or
    /// year. `None` (R's `NULL`) estimates it from `a` and `b`.
    pub sample_weight: Option<PerGroup>,
    /// `by`.
    pub by: RaiseBy,
    /// `a` of `W = a L^b`, as `lfqRaise` takes it: the argument, else `lfq$par$a`, else
    /// `lfq$a` (the caller resolves it; `None` for R's `NULL`). Only used without
    /// `sample_weight`.
    pub a: Option<f64>,
    /// `b`, likewise.
    pub b: Option<f64>,
    /// `LW_unit`: the unit of `a`.
    pub lw_unit: LwUnit,
}

/// The raised catch: a vector for a catch vector, otherwise a matrix (R's `as.matrix` turns a
/// data frame into one).
#[derive(Debug, Clone, PartialEq)]
pub enum RaisedCatch {
    /// One raised catch per length class.
    Vector(Vec<f64>),
    /// A row per length class, a column per sample.
    Matrix(Array2<f64>),
}

/// `lfq$raising`: one row per sample or year.
#[derive(Debug, Clone, PartialEq)]
pub struct Raising {
    /// What the rows are (the name of R's first column, `"sample"` or `"year"`).
    pub by: RaiseBy,
    /// The first column: the samples' dates (`YYYY-MM-DD`; their numbers `1`, `2`, ... when the
    /// data has no dates, or not one per sample), or the years, sorted.
    pub group: Vec<String>,
    /// `landings`, in the order of `group`.
    pub landings: Vec<f64>,
    /// `sampleWeight`: measured, or estimated, in kg.
    pub sample_weight: Vec<f64>,
    /// `estimated`: whether the sample weights were estimated (the same for every row).
    pub estimated: bool,
    /// `factor`: `landings / sampleWeight`, or 0 where the sample weight is not positive.
    pub factor: Vec<f64>,
}

/// `lfqRaise`'s result: the raised `catch` and `raising`.
#[derive(Debug, Clone, PartialEq)]
pub struct Raised {
    /// `lfq$catch`, raised.
    pub catch: RaisedCatch,
    /// `lfq$raising`.
    pub raising: Raising,
}

/// `lfqRaise(lfq, landings, sampleWeight, by, a, b, LW_unit)` (`R/lfqRaise.R`): the sampled
/// numbers of fish raised to the landings.
///
/// `mid_lengths`, `dates` and `catch` are `lfq$midLengths`, `lfq$dates` (`None` for R's
/// `NULL`; any length) and `lfq$catch`. The samples get one raising factor each, or one per
/// year ([`RaiseBy::Year`], from the dates); the factor is the landings over the weight of the
/// sample(s), `sum(catch * a * midLengths^b, na.rm = TRUE)` when not measured. A missing count
/// stays missing.
///
/// Fails as R stops, in R's order: a catch with another number of rows than length classes, by
/// year without one date per sample, `landings` (then `sampleWeight`) without one value per
/// group, with names that miss a year, or not finite and >= 0; no `a` or `b` without
/// `sampleWeight`; a sample (or year) with no weight but landings. R's first stop, for data
/// already raised (`lfq$raising`), has no counterpart: the Rust input carries no raising table
/// (TECHNICAL.md, "Differences between Rust and R").
pub fn lfq_raise(
    mid_lengths: &[f64],
    dates: Option<&[NaiveDate]>,
    catch: Catch<'_>,
    options: &RaiseOptions,
) -> Result<Raised> {
    // isVec <- !is.matrix(catch) && !is.data.frame(catch); catch <- as.matrix(catch)
    let (is_vec, catch) = match catch {
        Catch::Vector(v) => (true, Array2::from_shape_vec((v.len(), 1), v.to_vec())),
        Catch::Matrix(m) | Catch::Frame(m) => (false, Ok(m.to_owned())),
    };
    let mut catch = catch.expect("a vector is an n x 1 matrix");
    if catch.nrows() != mid_lengths.len() {
        return Err(Error::RaiseRowsMismatch {
            rows: catch.nrows(),
            n_lengths: mid_lengths.len(),
        });
    }
    let ncol = catch.ncols();

    // groups of samples with one raising factor each
    let by = options.by;
    let (group, group_names): (Vec<usize>, Vec<String>) = match by {
        RaiseBy::Sample => {
            // groupNames <- if (dates of every sample) as.character(lfq$dates) else
            // as.character(group)
            let names = match dates {
                Some(d) if d.len() == ncol => d.iter().map(|d| date_string(*d)).collect(),
                _ => (1..=ncol).map(|g| g.to_string()).collect(),
            };
            ((0..ncol).collect(), names)
        }
        RaiseBy::Year => {
            let dates = dates
                .filter(|d| d.len() == ncol)
                .ok_or(Error::RaiseByYearWithoutDates)?;
            // years <- format(lfq$dates, "%Y"); groupNames <- sort(unique(years));
            // group <- match(years, groupNames)
            let years: Vec<String> = dates.iter().map(|d| d.format("%Y").to_string()).collect();
            let mut names = years.clone();
            names.sort();
            names.dedup();
            let group = years
                .iter()
                .map(|y| {
                    names
                        .iter()
                        .position(|n| n == y)
                        .expect("a year of the data")
                })
                .collect();
            (group, names)
        }
    };
    let n_g = group_names.len();

    let landings = match_groups(&options.landings, "landings", by, &group_names)?;

    // weight of the samples in kg
    let estimated = options.sample_weight.is_none();
    let sample_weight = match &options.sample_weight {
        None => {
            let (Some(a), Some(b)) = (options.a, options.b) else {
                return Err(Error::RaiseMissingLengthWeight);
            };
            // a <- lwUnitA(list(a = a), LW_unit)$a; w <- a * lfq$midLengths^b
            let a = match options.lw_unit {
                LwUnit::Kg => a,
                LwUnit::G => a / 1000.0,
            };
            let w: Vec<f64> = mid_lengths.iter().map(|&l| a * rnum::pow(l, b)).collect();
            // colSums(catch * w, na.rm = TRUE): a long double sum per sample, without NAs
            let col_sums: Vec<f64> = (0..ncol)
                .map(|j| {
                    rnum::sum(
                        catch
                            .column(j)
                            .iter()
                            .zip(&w)
                            .map(|(c, w)| c * w)
                            .filter(|x| !x.is_nan()),
                    )
                })
                .collect();
            // tapply(colSums, factor(group, levels = seq_len(nG)), sum): R's sum() of each
            // group's samples, in their order
            (0..n_g)
                .map(|g| {
                    rnum::sum(
                        col_sums
                            .iter()
                            .zip(&group)
                            .filter(|&(_, &gj)| gj == g)
                            .map(|(s, _)| *s),
                    )
                })
                .collect::<Vec<f64>>()
        }
        Some(sample_weight) => match_groups(sample_weight, "sampleWeight", by, &group_names)?,
    };

    // noFish <- sampleWeight == 0 & landings > 0
    let no_fish: Vec<String> = group_names
        .iter()
        .zip(sample_weight.iter().zip(&landings))
        .filter(|&(_, (&w, &l))| w == 0.0 && l > 0.0)
        .map(|(name, _)| name.clone())
        .collect();
    if !no_fish.is_empty() {
        return Err(Error::RaiseNoFish { groups: no_fish });
    }
    // fac <- ifelse(sampleWeight > 0, landings / sampleWeight, 0)
    let factor: Vec<f64> = landings
        .iter()
        .zip(&sample_weight)
        .map(|(&l, &w)| if w > 0.0 { l / w } else { 0.0 })
        .collect();

    // catch <- sweep(catch, 2, fac[group], "*")
    for (mut column, &g) in catch.columns_mut().into_iter().zip(&group) {
        column.mapv_inplace(|c| c * factor[g]);
    }
    let catch = if is_vec {
        RaisedCatch::Vector(catch.into_raw_vec_and_offset().0)
    } else {
        RaisedCatch::Matrix(catch)
    };
    Ok(Raised {
        catch,
        raising: Raising {
            by,
            group: group_names,
            landings,
            sample_weight,
            estimated,
            factor,
        },
    })
}

/// `matchGroups(x, name)`: one value per group (checked first), matched to the years by name
/// for [`RaiseBy::Year`] with named values (`x[groupNames]`: the first value of each name),
/// finite and >= 0.
fn match_groups(
    x: &PerGroup,
    name: &'static str,
    by: RaiseBy,
    group_names: &[String],
) -> Result<Vec<f64>> {
    if x.values.len() != group_names.len() {
        return Err(Error::RaiseWrongLength {
            name,
            by,
            groups: group_names.len(),
            len: x.values.len(),
        });
    }
    let values = match (&x.names, by) {
        (Some(names), RaiseBy::Year) => {
            let mut matched = Vec::with_capacity(group_names.len());
            for year in group_names {
                let Some(i) = names.iter().position(|n| n == year) else {
                    return Err(Error::RaiseNamesNotYears {
                        name,
                        years: group_names.to_vec(),
                    });
                };
                matched.push(x.values[i]);
            }
            matched
        }
        _ => x.values.clone(),
    };
    // if(any(!is.finite(x) | x < 0)) stop(...)
    if values.iter().any(|v| !v.is_finite() || *v < 0.0) {
        return Err(Error::RaiseNotFinite { name });
    }
    Ok(values)
}

/// R's `as.character()` of a `Date`: `YYYY-MM-DD`.
fn date_string(date: NaiveDate) -> String {
    date.format("%Y-%m-%d").to_string()
}

/// `rowsum` of the raised catch per year (`R/VPA.R`, lines 258-264), for a catch matrix with a
/// date per sample: `t(rowsum(t(catch), format(dates, "%Y")))`, the years sorted, each sum in
/// double precision over the samples in their order (R's `rowsum_matrix`), NA propagating. One
/// year gives a vector (`as.numeric(cy)`); anything else is returned unchanged.
pub(crate) fn sum_per_year(catch: RaisedCatch, dates: Option<&[NaiveDate]>) -> RaisedCatch {
    let RaisedCatch::Matrix(m) = catch else {
        return catch;
    };
    let Some(dates) = dates.filter(|d| d.len() == m.ncols()) else {
        return RaisedCatch::Matrix(m);
    };
    let years: Vec<String> = dates.iter().map(|d| d.format("%Y").to_string()).collect();
    let mut unique = years.clone();
    unique.sort();
    unique.dedup();
    let mut cy = Array2::<f64>::zeros((m.nrows(), unique.len()));
    for (j, year) in years.iter().enumerate() {
        let k = unique
            .iter()
            .position(|y| y == year)
            .expect("a year of the data");
        for i in 0..m.nrows() {
            cy[[i, k]] += m[[i, j]];
        }
    }
    if cy.ncols() == 1 {
        RaisedCatch::Vector(cy.into_raw_vec_and_offset().0)
    } else {
        RaisedCatch::Matrix(cy)
    }
}

#[cfg(test)]
mod tests {
    //! Hand-worked examples (test-lfqRaise.R's toy data: two samples, length classes 10 and
    //! 20 cm, W = 0.01 L^3 kg, so 10 kg and 80 kg per fish), the R behaviours kept and R's
    //! stops. The R reference cases (`reference/cases/lfqraise.csv`) check the rest against R.

    #![allow(clippy::float_cmp)] // the hand-worked values are exact

    use ndarray::array;

    use super::*;

    const MID: [f64; 2] = [10.0, 20.0];

    fn date(y: i32, m: u32, d: u32) -> NaiveDate {
        NaiveDate::from_ymd_opt(y, m, d).unwrap()
    }

    fn toy_dates() -> Vec<NaiveDate> {
        vec![date(2020, 6, 1), date(2021, 6, 1)]
    }

    fn toy_catch() -> Array2<f64> {
        array![[2.0, 4.0], [1.0, 0.0]]
    }

    fn opts(landings: PerGroup) -> RaiseOptions {
        RaiseOptions {
            landings,
            a: Some(0.01),
            b: Some(3.0),
            ..RaiseOptions::default()
        }
    }

    fn raise(dates: Option<&[NaiveDate]>, catch: &Array2<f64>, o: &RaiseOptions) -> Result<Raised> {
        lfq_raise(&MID, dates, Catch::Matrix(catch.view()), o)
    }

    #[test]
    fn each_sample_raised_to_its_landings() {
        let res = raise(
            Some(&toy_dates()),
            &toy_catch(),
            &opts(vec![1000.0, 200.0].into()),
        )
        .unwrap();
        // sample weights: 2 * 10 + 1 * 80 = 100 kg and 4 * 10 = 40 kg
        assert_eq!(res.raising.sample_weight, [100.0, 40.0]);
        assert_eq!(res.raising.factor, [10.0, 5.0]);
        assert!(res.raising.estimated);
        assert_eq!(res.raising.by, RaiseBy::Sample);
        assert_eq!(res.raising.group, ["2020-06-01", "2021-06-01"]);
        assert_eq!(res.raising.landings, [1000.0, 200.0]);
        assert_eq!(
            res.catch,
            RaisedCatch::Matrix(array![[20.0, 20.0], [10.0, 0.0]])
        );
    }

    #[test]
    fn samples_named_by_number_without_a_date_each() {
        let o = opts(vec![1000.0, 200.0].into());
        for dates in [None, Some(&toy_dates()[..1])] {
            let res = raise(dates, &toy_catch(), &o).unwrap();
            assert_eq!(res.raising.group, ["1", "2"]);
        }
    }

    #[test]
    fn by_sample_ignores_the_names() {
        let o = opts(PerGroup::named([("b", 1000.0), ("a", 200.0)]));
        let res = raise(Some(&toy_dates()), &toy_catch(), &o).unwrap();
        assert_eq!(res.raising.landings, [1000.0, 200.0]);
    }

    #[test]
    fn by_year_matches_named_landings_to_the_sorted_years() {
        let dates = [date(2021, 3, 1), date(2020, 6, 1)];
        for landings in [
            PerGroup::named([("2020", 400.0), ("2021", 1000.0)]),
            PerGroup::named([("2021", 1000.0), ("2020", 400.0)]),
            // unnamed: in the order of the sorted years
            PerGroup::new(vec![400.0, 1000.0]),
        ] {
            let o = RaiseOptions {
                by: RaiseBy::Year,
                ..opts(landings)
            };
            let res = raise(Some(&dates), &toy_catch(), &o).unwrap();
            assert_eq!(res.raising.group, ["2020", "2021"]);
            assert_eq!(res.raising.landings, [400.0, 1000.0]);
            assert_eq!(res.raising.sample_weight, [40.0, 100.0]);
            assert_eq!(res.raising.factor, [10.0, 10.0]);
        }
    }

    #[test]
    fn samples_of_a_year_share_one_factor() {
        let dates = [date(2020, 3, 1), date(2020, 6, 1)];
        let o = RaiseOptions {
            by: RaiseBy::Year,
            ..opts(vec![1400.0].into())
        };
        let res = raise(Some(&dates), &toy_catch(), &o).unwrap();
        assert_eq!(res.raising.sample_weight, [140.0]);
        assert_eq!(res.catch, RaisedCatch::Matrix(toy_catch() * 10.0));
    }

    #[test]
    fn measured_weights_and_the_unit_of_a() {
        let o = RaiseOptions {
            sample_weight: Some(vec![50.0, 40.0].into()),
            a: None,
            b: None,
            ..opts(vec![1000.0, 200.0].into())
        };
        let res = raise(None, &toy_catch(), &o).unwrap();
        assert_eq!(res.raising.factor, [20.0, 5.0]);
        assert!(!res.raising.estimated);
        // a in g is divided by 1000
        let g = RaiseOptions {
            a: Some(10.0),
            lw_unit: LwUnit::G,
            ..opts(vec![1000.0, 200.0].into())
        };
        assert_eq!(
            raise(None, &toy_catch(), &g).unwrap().raising.factor,
            [10.0, 5.0]
        );
    }

    #[test]
    fn a_vector_stays_a_vector_and_a_frame_becomes_a_matrix() {
        let o = opts(vec![1000.0].into());
        let res = lfq_raise(&MID, None, Catch::Vector(&[2.0, 1.0]), &o).unwrap();
        assert_eq!(res.catch, RaisedCatch::Vector(vec![20.0, 10.0]));
        let o = opts(vec![1000.0, 200.0].into());
        let catch = toy_catch();
        let res = lfq_raise(&MID, None, Catch::Frame(catch.view()), &o).unwrap();
        assert!(matches!(res.catch, RaisedCatch::Matrix(_)));
    }

    #[test]
    fn a_missing_count_is_left_out_of_the_weight_and_stays_missing() {
        let catch = array![[2.0, 4.0], [f64::NAN, 0.0]];
        let res = raise(None, &catch, &opts(vec![1000.0, 200.0].into())).unwrap();
        assert_eq!(res.raising.sample_weight, [20.0, 40.0]);
        let RaisedCatch::Matrix(m) = res.catch else {
            panic!("a matrix")
        };
        assert_eq!(m[[0, 0]], 100.0);
        assert!(m[[1, 0]].is_nan());
    }

    #[test]
    fn no_landings_for_an_empty_sample_give_factor_0() {
        let catch = array![[2.0, 0.0], [1.0, 0.0]];
        let res = raise(None, &catch, &opts(vec![1000.0, 0.0].into())).unwrap();
        assert_eq!(res.raising.factor, [10.0, 0.0]);
    }

    #[test]
    fn stops() {
        let dates = toy_dates();
        let catch = toy_catch();
        let two = || opts(vec![1000.0, 200.0].into());
        // rows of the catch against the length classes
        assert_eq!(
            lfq_raise(
                &[10.0, 20.0, 30.0],
                None,
                Catch::Matrix(catch.view()),
                &two()
            ),
            Err(Error::RaiseRowsMismatch {
                rows: 2,
                n_lengths: 3
            })
        );
        // by year without a date per sample
        let by_year = RaiseOptions {
            by: RaiseBy::Year,
            ..two()
        };
        assert_eq!(
            raise(None, &catch, &by_year),
            Err(Error::RaiseByYearWithoutDates)
        );
        assert_eq!(
            raise(Some(&dates[..1]), &catch, &by_year),
            Err(Error::RaiseByYearWithoutDates)
        );
        // one value per sample, landings first
        assert_eq!(
            raise(None, &catch, &opts(vec![1000.0].into())),
            Err(Error::RaiseWrongLength {
                name: "landings",
                by: RaiseBy::Sample,
                groups: 2,
                len: 1
            })
        );
        let weight3 = RaiseOptions {
            sample_weight: Some(vec![50.0, 40.0, 30.0].into()),
            ..two()
        };
        assert_eq!(
            raise(None, &catch, &weight3),
            Err(Error::RaiseWrongLength {
                name: "sampleWeight",
                by: RaiseBy::Sample,
                groups: 2,
                len: 3
            })
        );
        // names that miss a year
        let one_year = [date(2020, 3, 1), date(2020, 6, 1)];
        let wrong = RaiseOptions {
            by: RaiseBy::Year,
            ..opts(PerGroup::named([("2019", 1.0)]))
        };
        let err = raise(Some(&one_year), &catch, &wrong).unwrap_err();
        assert_eq!(
            err,
            Error::RaiseNamesNotYears {
                name: "landings",
                years: vec!["2020".into()]
            }
        );
        // finite and >= 0
        for bad in [f64::NAN, -1.0, f64::INFINITY] {
            assert_eq!(
                raise(None, &catch, &opts(vec![1000.0, bad].into())),
                Err(Error::RaiseNotFinite { name: "landings" })
            );
        }
        let inf_weight = RaiseOptions {
            sample_weight: Some(vec![f64::INFINITY, 40.0].into()),
            ..two()
        };
        assert_eq!(
            raise(None, &catch, &inf_weight),
            Err(Error::RaiseNotFinite {
                name: "sampleWeight"
            })
        );
        // no length-weight relationship without sample weights
        for (a, b) in [(None, Some(3.0)), (Some(0.01), None)] {
            let o = RaiseOptions { a, b, ..two() };
            assert_eq!(
                raise(None, &catch, &o),
                Err(Error::RaiseMissingLengthWeight)
            );
        }
        // an empty sample with landings, named by its date or its number
        let empty = array![[2.0, 0.0], [1.0, 0.0]];
        assert_eq!(
            raise(Some(&dates), &empty, &two()),
            Err(Error::RaiseNoFish {
                groups: vec!["2021-06-01".into()]
            })
        );
        assert_eq!(
            raise(None, &empty, &two()),
            Err(Error::RaiseNoFish {
                groups: vec!["2".into()]
            })
        );
    }

    #[test]
    fn raise_by_from_r_names() {
        assert_eq!("sample".parse::<RaiseBy>(), Ok(RaiseBy::Sample));
        assert_eq!("year".parse::<RaiseBy>(), Ok(RaiseBy::Year));
        assert_eq!(
            "y".parse::<RaiseBy>(),
            Err(Error::UnknownRaiseBy("y".into()))
        );
        assert_eq!(RaiseBy::Year.to_string(), "year");
    }

    #[test]
    fn rowsum_per_year() {
        let m = array![[1.0, 2.0, 4.0], [f64::NAN, 1.0, 1.0]];
        let dates = [date(2017, 1, 1), date(2016, 1, 1), date(2017, 5, 1)];
        let RaisedCatch::Matrix(cy) = sum_per_year(RaisedCatch::Matrix(m.clone()), Some(&dates))
        else {
            panic!("two years give a matrix")
        };
        // the years sorted, NA propagating
        assert_eq!(cy.row(0).to_vec(), [2.0, 5.0]);
        assert_eq!(cy[[1, 0]], 1.0);
        assert!(cy[[1, 1]].is_nan());
        // one year: a vector
        let one = [date(2016, 1, 1), date(2016, 2, 1), date(2016, 3, 1)];
        assert!(matches!(
            sum_per_year(RaisedCatch::Matrix(m.clone()), Some(&one)),
            RaisedCatch::Vector(v) if v[0] == 7.0
        ));
        // no date per column: unchanged
        let m = array![[1.0, 2.0, 4.0], [0.0, 1.0, 1.0]];
        assert_eq!(
            sum_per_year(RaisedCatch::Matrix(m.clone()), Some(&one[..2])),
            RaisedCatch::Matrix(m.clone())
        );
        assert_eq!(
            sum_per_year(RaisedCatch::Matrix(m.clone()), None),
            RaisedCatch::Matrix(m)
        );
    }
}
