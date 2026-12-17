//! Length-frequency data: TropFishR's `lfq` object; [`lfq_create`], which makes it from
//! individual length measurements; [`lfq_modify`], which re-bins, subsets and aggregates it;
//! and [`lfq_resample`], which resamples it for the bootstrap.

use std::io::Read;

use chrono::{Datelike, NaiveDate};
use ndarray::{Array2, ArrayView2};

use crate::error::{Error, Result};
use crate::wide::read_wide_csv;

mod create;
pub(crate) use create::seq_by;
pub use create::{CreateOptions, LengthUnit, MAX_LENGTH_CLASSES, Measurements, lfq_create};
mod modify;
pub(crate) use modify::plus_group_of_vector;
pub(crate) use modify::rebin_breaks;
pub use modify::{Aggregate, ModifyOptions, lfq_modify};
mod resample;
pub use resample::{lfq_resample, lfq_resample_seeds};

/// Length-frequency (LFQ) data: counts per length class and sampling date.
///
/// TropFishR's `lfq` list (`lfqCreate.R`) with its `midLengths`, `dates` and `catch`: the
/// catch matrix's rows are the length classes and its columns the samples. Missing counts are
/// NaN (R's `NA`); `lfqRestructure` treats them as zero.
///
/// Built through [`LfqData::new`] or [`LfqData::from_csv_reader`], which check that
/// - there is at least one length class and one sample, and the shapes agree;
/// - the mid-lengths are finite and strictly increasing;
/// - the counts are finite and non-negative, or missing.
///
/// TropFishR checks none of these; R computes nonsense from such data, or stops later
/// (TECHNICAL.md, "Input validation"). The dates need not be ordered or unique, as in R.
#[derive(Debug, Clone, PartialEq)]
pub struct LfqData {
    mid_lengths: Vec<f64>,
    dates: Vec<NaiveDate>,
    catch: Array2<f64>,
}

impl LfqData {
    /// Length-frequency data from mid-lengths, sampling dates and the catch matrix
    /// (`mid_lengths.len()` rows, `dates.len()` columns).
    pub fn new(mid_lengths: Vec<f64>, dates: Vec<NaiveDate>, catch: Array2<f64>) -> Result<Self> {
        let (rows, cols) = catch.dim();
        if rows != mid_lengths.len() || cols != dates.len() {
            return Err(Error::ShapeMismatch {
                rows,
                cols,
                n_lengths: mid_lengths.len(),
                n_dates: dates.len(),
            });
        }
        if rows == 0 || cols == 0 {
            return Err(Error::EmptyData {
                n_lengths: rows,
                n_samples: cols,
            });
        }
        for (index, &value) in mid_lengths.iter().enumerate() {
            if !value.is_finite() || (index > 0 && value <= mid_lengths[index - 1]) {
                return Err(Error::InvalidMidLength { index, value });
            }
        }
        if let Some(((row, col), &value)) = catch
            .indexed_iter()
            .find(|&(_, &v)| v.is_infinite() || v < 0.0)
        {
            return Err(Error::InvalidCount {
                mid_length: mid_lengths[row],
                date: dates[col],
                value,
            });
        }
        Ok(Self {
            mid_lengths,
            dates,
            catch,
        })
    }

    /// Reads length-frequency data in the wide CSV layout ([`crate::wide`]).
    pub fn from_csv_reader(reader: impl Read) -> Result<Self> {
        let table = read_wide_csv(reader)?;
        Self::new(table.mid_lengths, table.dates, table.values)
    }

    /// Reads length-frequency data in the wide CSV layout ([`crate::wide`]).
    pub fn from_csv_str(csv: &str) -> Result<Self> {
        Self::from_csv_reader(csv.as_bytes())
    }

    /// Mid-lengths of the length classes (R: `midLengths`).
    pub fn mid_lengths(&self) -> &[f64] {
        &self.mid_lengths
    }

    /// Sampling dates (R: `dates`).
    pub fn dates(&self) -> &[NaiveDate] {
        &self.dates
    }

    /// Counts, one row per length class and one column per sample; NaN where missing
    /// (R: `catch`).
    pub fn catch(&self) -> ArrayView2<'_, f64> {
        self.catch.view()
    }

    /// Number of length classes.
    pub fn n_lengths(&self) -> usize {
        self.mid_lengths.len()
    }

    /// Number of samples.
    pub fn n_samples(&self) -> usize {
        self.dates.len()
    }

    /// The sampling dates as decimal years (R: `date2yeardec(lfq$dates)`).
    pub fn year_decimals(&self) -> Vec<f64> {
        self.dates
            .iter()
            .map(|&d| date_to_year_decimal(d))
            .collect()
    }
}

/// A date as a decimal year: TropFishR's `date2yeardec` for a `Date` (`date2yeardec.R`),
/// the year plus the elapsed fraction of it, `Y + (yday * 86400) / ((365 + leap) * 86400)`.
pub fn date_to_year_decimal(date: NaiveDate) -> f64 {
    let year = date.year();
    let leap = (year % 4 == 0 && year % 100 != 0) || year % 400 == 0;
    let yday = f64::from(date.ordinal0());
    let days = if leap { 366.0 } else { 365.0 };
    f64::from(year) + (yday * 86400.0) / (days * 86400.0)
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant: these check bit-for-bit results
mod tests {
    use ndarray::array;

    use super::*;

    fn date(y: i32, m: u32, d: u32) -> NaiveDate {
        NaiveDate::from_ymd_opt(y, m, d).unwrap()
    }

    #[test]
    fn year_decimals_follow_date2yeardec() {
        assert_eq!(date_to_year_decimal(date(2024, 1, 1)), 2024.0);
        // 2024 is a leap year: 1 July is day 182 (0-based) of 366.
        assert_eq!(
            date_to_year_decimal(date(2024, 7, 1)),
            2024.0 + 182.0 / 366.0
        );
        assert_eq!(
            date_to_year_decimal(date(2023, 12, 31)),
            2023.0 + 364.0 / 365.0
        );
        assert_eq!(
            date_to_year_decimal(date(1900, 3, 1)),
            1900.0 + 59.0 / 365.0
        ); // not leap
        assert_eq!(
            date_to_year_decimal(date(2000, 3, 1)),
            2000.0 + 60.0 / 366.0
        ); // leap
    }

    #[test]
    fn reads_csv() {
        let lfq =
            LfqData::from_csv_str("length,2024-01-15,2024-02-15\n10.5,0,3\n11.5,2,NA\n").unwrap();
        assert_eq!(lfq.n_lengths(), 2);
        assert_eq!(lfq.n_samples(), 2);
        assert_eq!(lfq.mid_lengths(), [10.5, 11.5]);
        assert_eq!(lfq.dates(), [date(2024, 1, 15), date(2024, 2, 15)]);
        assert!(lfq.catch()[[1, 1]].is_nan());
    }

    #[test]
    fn rejects_shapes_that_disagree_or_are_empty() {
        let err = LfqData::new(vec![1.0], vec![date(2024, 1, 1)], array![[1.0, 2.0]]).unwrap_err();
        assert!(matches!(
            err,
            Error::ShapeMismatch {
                rows: 1,
                cols: 2,
                ..
            }
        ));
        let err = LfqData::new(vec![], vec![date(2024, 1, 1)], Array2::zeros((0, 1))).unwrap_err();
        assert!(matches!(
            err,
            Error::EmptyData {
                n_lengths: 0,
                n_samples: 1
            }
        ));
        assert!(matches!(
            LfqData::from_csv_str("length,2024-01-15\n"),
            Err(Error::EmptyData { .. })
        ));
    }

    #[test]
    fn rejects_mid_lengths_that_do_not_increase() {
        let err = LfqData::from_csv_str("length,2024-01-15\n10.5,1\n10.5,2\n").unwrap_err();
        assert_eq!(
            err,
            Error::InvalidMidLength {
                index: 1,
                value: 10.5
            }
        );
        assert_eq!(
            err.to_string(),
            "mid-lengths must be finite and strictly increasing, but length class 2 is 10.5"
        );
    }

    #[test]
    fn rejects_negative_and_infinite_counts() {
        let err = LfqData::from_csv_str("length,2024-01-15\n10.5,1\n11.5,-2\n").unwrap_err();
        assert_eq!(
            err,
            Error::InvalidCount {
                mid_length: 11.5,
                date: date(2024, 1, 15),
                value: -2.0
            }
        );
        assert!(matches!(
            LfqData::from_csv_str("length,2024-01-15\n10.5,inf\n"),
            Err(Error::InvalidCount { .. })
        ));
    }
}
