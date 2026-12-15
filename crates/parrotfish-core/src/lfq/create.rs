//! `lfqCreate`: length-frequency data from individual length measurements.

use std::collections::HashMap;
use std::io::Read;

use chrono::{Datelike, NaiveDate};
use ndarray::Array2;

use crate::error::{Error, Result};
use crate::lfq::LfqData;
use crate::rnum;

/// The most length classes [`lfq_create`] makes. R allows up to 2147483647
/// (`.Machine$integer.max`, in `seq()`), as much memory as that takes.
pub const MAX_LENGTH_CLASSES: usize = 1_000_000;

/// Individual length measurements: one per fish, or per length with its frequency (R:
/// `lfqCreate`'s `data`, with its `Dname`, `Lname` and `Fname` columns).
///
/// Missing values are `None` for dates and NaN for lengths and frequencies, R's `NA`.
/// [`crate::long`] reads them from the long CSV layout.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Measurements {
    /// Sampling date of each measurement (R: the `Dname` column).
    pub dates: Vec<Option<NaiveDate>>,
    /// Length of each measurement, in [`CreateOptions::length_unit`] (R: the `Lname`
    /// column).
    pub lengths: Vec<f64>,
    /// How many fish each measurement stands for (R: the `Fname` column); `None` counts each
    /// measurement once.
    pub frequencies: Option<Vec<f64>>,
}

impl Measurements {
    /// Reads measurements in the long CSV layout ([`crate::long`]).
    pub fn from_csv_reader(reader: impl Read) -> Result<Self> {
        crate::long::read_long_csv(reader)
    }

    /// Reads measurements in the long CSV layout ([`crate::long`]).
    pub fn from_csv_str(csv: &str) -> Result<Self> {
        Self::from_csv_reader(csv.as_bytes())
    }
}

/// The unit of the lengths (R: `lfqCreate`'s `length_unit`); lengths are converted to cm.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum LengthUnit {
    /// Centimetres (R: `"cm"`, the default).
    #[default]
    Cm,
    /// Millimetres (R: `"mm"`), divided by 10.
    Mm,
    /// Metres (R: `"m"`), multiplied by 100.
    M,
}

/// The arguments of `lfqCreate` besides the data. `Default` gives R's defaults.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CreateOptions {
    /// Width of the length classes, in cm (R: `bin_size`, default 1). Must be finite and
    /// positive.
    pub bin_size: f64,
    /// Lower end of the first length class, in cm (R: `Lmin`, default 0).
    pub lmin: f64,
    /// Unit of the lengths (R: `length_unit`, default `"cm"`).
    pub length_unit: LengthUnit,
    /// Lump the samples of each month into one, dated the 15th (R: `aggregate_dates`,
    /// default `FALSE`).
    pub aggregate_dates: bool,
    /// The mid-length of a plus group, which collects its own and every larger class (R:
    /// `plus_group = c(TRUE, <mid-length>)`; default `FALSE`, none). R's interactive plus
    /// group (`plus_group = TRUE`) is not ported.
    pub plus_group: Option<f64>,
}

impl Default for CreateOptions {
    fn default() -> Self {
        Self {
            bin_size: 1.0,
            lmin: 0.0,
            length_unit: LengthUnit::Cm,
            aggregate_dates: false,
            plus_group: None,
        }
    }
}

/// One `aggregate()` group: the measurements of a sample whose lengths R writes alike.
struct Group {
    /// The length of the group's first measurement, in the order of the data.
    length: f64,
    /// The frequencies of its measurements, in the order of the data.
    freqs: Vec<f64>,
}

/// Bins individual length measurements into length-frequency data: TropFishR's
/// `lfqCreate(data, Lname, Dname, Fname, bin_size, Lmin = Lmin, length_unit, plus_group,
/// aggregate_dates)` (`R/lfqCreate.R`, lines 53-173 at the pinned commit), without its
/// `species`, `stock`, `comment` and `plot`.
///
/// The length classes start at `Lmin` and are `bin_size` wide, up to the largest length plus
/// `bin_size` (R's `seq()`); each class holds the lengths from its lower break up to the next,
/// and the last every length from its break up. Lengths of 0 and missing lengths and dates are
/// dropped. The samples are the sampling dates (or months), in order.
///
/// Fails where R stops: a length below `Lmin` ([`Error::LengthBelowLmin`]), `Lmin` above
/// every length plus `bin_size` ([`Error::LminAboveLengths`]), no measurements left
/// ([`Error::NoMeasurements`]), an infinite largest length ([`Error::InfiniteLength`]), a
/// missing `Lmin` ([`Error::InvalidLmin`]), too many classes
/// ([`Error::TooManyLengthClasses`]), a plus group that is not a mid-length
/// ([`Error::PlusGroupNotMidLength`]). Rejects input R has no sensible result for: columns of
/// different lengths, a `bin_size` that is not finite and positive, negative or infinite
/// frequencies (TECHNICAL.md, "Input validation").
#[allow(clippy::float_cmp)] // R compares lengths and mid-lengths exactly
pub fn lfq_create(data: &Measurements, options: &CreateOptions) -> Result<LfqData> {
    let n = data.lengths.len();
    let n_freq = data.frequencies.as_ref().map_or(n, Vec::len);
    if data.dates.len() != n || n_freq != n {
        return Err(Error::MeasurementsMismatch {
            lengths: n,
            dates: data.dates.len(),
            frequencies: n_freq,
        });
    }
    let bin_size = options.bin_size;
    if !(bin_size.is_finite() && bin_size > 0.0) {
        return Err(Error::InvalidBinSize(bin_size));
    }
    if let Some(freqs) = &data.frequencies
        && let Some((index, &value)) = freqs
            .iter()
            .enumerate()
            .find(|&(_, &f)| f.is_infinite() || f < 0.0)
    {
        return Err(Error::InvalidFrequency { index, value });
    }

    // Lines 62-66: data$freq <- get(Fname, data), or rep(1, nrow(data))
    let freq = |i: usize| data.frequencies.as_ref().map_or(1.0, |f| f[i]);

    // Lines 70-71: if(length_unit == "m") data$length <- data$length * 100, "mm": / 10
    let length: Vec<f64> = data
        .lengths
        .iter()
        .map(|&l| match options.length_unit {
            LengthUnit::Cm => l,
            LengthUnit::M => l * 100.0,
            LengthUnit::Mm => l / 10.0,
        })
        .collect();

    // Line 74: data$length[which(data$length == 0)] <- NA, after the conversion.
    // Lines 80-81: data <- data[!is.na(data$length),]; data <- data[!is.na(data$date),]
    let mut rows: Vec<usize> = (0..n)
        .filter(|&i| !length[i].is_nan() && length[i] != 0.0 && data.dates[i].is_some())
        .collect();
    let date = |i: usize| data.dates[i].expect("rows with missing dates are dropped");

    // Line 84: data <- data[order(data$date),]; order() is stable, so measurements of one
    // date keep the order of the data.
    rows.sort_by_key(|&i| date(i));

    // Lines 87-89: data$samplings <- as.Date(paste(format(data$date, "%Y-%m"), "15", sep="-"))
    let sampling = |i: usize| {
        let d = date(i);
        if options.aggregate_dates {
            d.with_day(15).expect("every month has a 15th")
        } else {
            d
        }
    };

    // Line 92: bin.breaks <- seq(Lmin, max(data$length) + bin_size, by=bin_size)
    let max_length = rows
        .iter()
        .map(|&i| length[i])
        .fold(f64::NEG_INFINITY, f64::max);
    let breaks = bin_breaks(options.lmin, max_length, bin_size, rows.is_empty())?;
    // Line 93: midLengths <- bin.breaks + bin_size/2
    let mut mid_lengths: Vec<f64> = breaks.iter().map(|&b| b + bin_size / 2.0).collect();

    // Lines 95-99: data2 <- aggregate(list(freq=data$freq), by=list(date=data$samplings,
    // length=data$length), sum), then ordered by date. aggregate() groups the lengths by
    // as.character() (R's long-double rounding included, rformat), so lengths equal to 15
    // significant digits are one group, which takes the length of its first measurement; the
    // groups of a sample come in order of length.
    let mut samples: Vec<(NaiveDate, Vec<Group>)> = Vec::new();
    let mut index: HashMap<String, usize> = HashMap::new();
    for &i in &rows {
        let s = sampling(i);
        if samples.last().is_none_or(|(d, _)| *d != s) {
            samples.push((s, Vec::new()));
            index.clear();
        }
        let groups = &mut samples.last_mut().expect("pushed above").1;
        let g = *index
            .entry(rnum::as_character_key(length[i]))
            .or_insert_with(|| {
                groups.push(Group {
                    length: length[i],
                    freqs: Vec::new(),
                });
                groups.len() - 1
            });
        groups[g].freqs.push(freq(i));
    }

    // Lines 102-125: one column per sample.
    let mut catch = Array2::<f64>::zeros((breaks.len(), samples.len()));
    for (j, (sampli, groups)) in samples.iter_mut().enumerate() {
        groups.sort_by(|a, b| a.length.total_cmp(&b.length));
        // lengthi <- data2$length[data2$date == sampli]; freqi: their summed frequencies
        let lengthi: Vec<f64> = groups.iter().map(|g| g.length).collect();
        let freqi: Vec<f64> = groups
            .iter()
            .map(|g| rnum::sum(g.freqs.iter().copied()))
            .collect();
        let column =
            bin_sample(&breaks, &lengthi, &freqi).map_err(|length| Error::LengthBelowLmin {
                date: *sampli,
                length,
                lmin: options.lmin,
            })?;
        catch.column_mut(j).assign(&ndarray::Array1::from(column));
    }
    let dates: Vec<NaiveDate> = samples.iter().map(|(d, _)| *d).collect();

    // Lines 128-160: the plus group. pg = as.numeric(as.character(plus_group[2])): R rounds
    // it to 15 significant digits, and reads it back with R_strtod's long-double rounding
    // (rformat), before it looks for it among the mid-lengths.
    if let Some(plus_group) = options.plus_group {
        let pg = rnum::as_numeric_as_character(plus_group);
        // pgi <- which(midLengths == pg); midLengths[1:pgi] stops when there is none
        let pgi = mid_lengths
            .iter()
            .position(|&m| m == pg)
            .ok_or(Error::PlusGroupNotMidLength(plus_group))?;
        mid_lengths.truncate(pgi + 1);
        // catch_mat[pgi,] <- colSums(catch_mat[pgi:nrow(catch_mat),,drop=FALSE])
        for mut column in catch.columns_mut() {
            column[pgi] = rnum::sum(column.iter().skip(pgi).copied());
        }
        catch = catch.select(ndarray::Axis(0), &(0..=pgi).collect::<Vec<_>>());
    }

    // Line 166: dates = unique(data$samplings), in order of date.
    LfqData::new(mid_lengths, dates, catch)
}

/// The breaks of the length classes: R's `seq(Lmin, max(data$length) + bin_size, by =
/// bin_size)` (`lfqCreate.R`, line 92), with `seq.default`'s checks in its order (R 4.6.1).
/// `empty` says there are no lengths (`max()` of nothing is -Inf).
fn bin_breaks(lmin: f64, max_length: f64, bin_size: f64, empty: bool) -> Result<Vec<f64>> {
    let (from, to, by) = (lmin, max_length + bin_size, bin_size);
    // if (!is.finite(from)) stop("'from' must be a finite number")
    if !from.is_finite() {
        return Err(Error::InvalidLmin(from));
    }
    // if (!is.finite(to)) stop("'to' must be a finite number")
    if !to.is_finite() {
        return Err(if empty {
            Error::NoMeasurements
        } else if max_length.is_infinite() {
            Error::InfiniteLength(max_length)
        } else {
            Error::InvalidBinSize(bin_size) // max_length + bin_size overflows
        });
    }
    seq_by(from, to, by)
}

/// R's `seq(from, to, by = by)` (`seq.default`, R 4.6.1), as `lfqCreate` and `lfqModify` call
/// it, for finite doubles `from` and `to` and `by > 0`: `from + (0:n) * by` with `n =
/// as.integer((to - from)/by + 1e-10)`, the overshoot of that fuzz cut back to `to` by
/// `pmin(x, to)`.
#[allow(clippy::float_cmp)] // seq.default compares exactly
pub(crate) fn seq_by(from: f64, to: f64, by: f64) -> Result<Vec<f64>> {
    let del = to - from;
    // if (del == 0 && to == 0) return(to)
    if del == 0.0 && to == 0.0 {
        return Ok(vec![to]);
    }
    // n <- if (finite.del <- is.finite(del)) del/by else to/by - from/by
    let finite_del = del.is_finite();
    let n = if finite_del {
        del / by
    } else {
        to / by - from / by
    };
    let too_many = |classes: f64| Error::TooManyLengthClasses {
        bin_size: by,
        classes,
    };
    // if (!is.finite(n)) stop("invalid '(to - from)/by'"): by > 0 here, so the exception
    // for by == 0 && del == 0 does not apply
    if !n.is_finite() {
        return Err(too_many(n));
    }
    // if (n < 0L) stop("wrong sign in 'by' argument")
    if n < 0.0 {
        return Err(Error::LminAboveLengths { lmin: from, to });
    }
    // if (n > .Machine$integer.max) stop("'by' argument is much too small")
    if n > f64::from(i32::MAX) {
        return Err(too_many(n + 1.0));
    }
    // if (finite.del && abs(del)/max(abs(to), abs(from)) < 100 * .Machine$double.eps)
    //     return(from)
    if finite_del && del.abs() / to.abs().max(from.abs()) < 100.0 * f64::EPSILON {
        return Ok(vec![from]);
    }
    // n <- as.integer(n + 1e-10): truncates; 0 <= n <= .Machine$integer.max
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let n = (n + 1e-10) as usize;
    if n >= MAX_LENGTH_CLASSES {
        #[allow(clippy::cast_precision_loss)] // n < 2^31
        return Err(too_many(n as f64 + 1.0));
    }
    // x <- if (finite.del) from + (0L:n) * by else (from/4 + (0L:n) * (by/4)) * 4
    // if (by > 0) pmin(x, to)
    Ok((0..=n)
        .map(|i| {
            #[allow(clippy::cast_precision_loss)] // i < 2^31
            let i = i as f64;
            let x = if finite_del {
                from + i * by
            } else {
                (from / 4.0 + i * (by / 4.0)) * 4.0
            };
            x.min(to)
        })
        .collect())
}

/// One column of the catch matrix: the summed frequencies of one sample's length groups per
/// length class (`lfqCreate.R`, lines 106-125). `lengthi` are the groups' lengths, in
/// increasing order, and `freqi` their summed frequencies. Fails with the smallest length
/// when a length is below the first break. `lfqModify` re-bins with the same code
/// (`lfqModify.R`, lines 190-214), the mid-lengths as the lengths.
pub(super) fn bin_sample(
    breaks: &[f64],
    lengthi: &[f64],
    freqi: &[f64],
) -> std::result::Result<Vec<f64>, f64> {
    let nb = breaks.len();
    // bin.breaks2[ii]: the number of lengths with lengthi >= bin.breaks[ii] &
    // lengthi < bin.breaks[ii+1], and lengthi >= bin.breaks[ii] for the last class. As the
    // lengths are in order, class ii holds the lengths from first[ii] to first[ii + 1].
    let first = |ii: usize| {
        if ii < nb {
            lengthi.partition_point(|&l| l < breaks[ii])
        } else {
            lengthi.len()
        }
    };
    // bin.breaks3 <- rep(bin.breaks, bin.breaks2): a length below the first break is in no
    // class, so bin.breaks3 is shorter than freqi, and aggregate(list(freq=freqi),
    // by=list(bin=bin.breaks3), sum) stops.
    if first(0) > 0 {
        return Err(lengthi[0]);
    }

    // dati <- aggregate(list(freq=freqi), by=list(bin=bin.breaks3), sum): the classes with
    // lengths, grouped by as.character(break) (15 significant digits: breaks closer than that
    // are one group, which takes the first of them), summing in order.
    let mut dati: Vec<(String, f64, Vec<f64>)> = Vec::new();
    for (ii, &break_ii) in breaks.iter().enumerate() {
        let (lo, hi) = (first(ii), first(ii + 1));
        if lo == hi {
            continue;
        }
        let key = rnum::as_character_key(break_ii);
        // Equal keys are adjacent, as the breaks are in order.
        match dati.last_mut() {
            Some((k, _, freqs)) if *k == key => freqs.extend_from_slice(&freqi[lo..hi]),
            _ => dati.push((key, break_ii, freqi[lo..hi].to_vec())),
        }
    }

    // merge(LF_dat, dati, by.x = "bin", all.x = TRUE)[,2]: each break takes the sum of the
    // group whose break equals it exactly, NA if none; catch_mat[is.na(catch_mat)] <- 0, also
    // for a sum that is NA because a frequency is.
    let sums: Vec<(f64, f64)> = dati
        .into_iter()
        .map(|(_, bin, freqs)| (bin, rnum::sum(freqs)))
        .collect();
    let mut k = 0;
    Ok(breaks
        .iter()
        .map(|&b| {
            while k < sums.len() && sums[k].0 < b {
                k += 1;
            }
            match sums.get(k) {
                #[allow(clippy::float_cmp)] // merge() matches the keys exactly
                Some(&(bin, sum)) if bin == b && !sum.is_nan() => sum,
                _ => 0.0,
            }
        })
        .collect())
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant: these check bit-for-bit results
mod tests {
    use ndarray::array;

    use super::*;

    fn date(y: i32, m: u32, d: u32) -> NaiveDate {
        NaiveDate::from_ymd_opt(y, m, d).unwrap()
    }

    /// `reference/input/lfqcreate_boundaries.csv`, the case `lfqcreate_boundaries`.
    const BOUNDARIES: &str = "date,length,frequency
2024-02-05,11,1
2024-01-10,10,2
2024-01-10,11,1
2024-01-10,10.5,3
2024-01-10,0,5
2024-01-10,NA,1
NA,12,4
2024-01-10,12.25,1
2024-01-10,12.25,2
2024-02-05,13.5,NA
2024-02-05,13,2
2024-02-05,14,1
2024-01-10,14.999,1
2024-03-01,12.5,NA
";

    fn boundaries_options() -> CreateOptions {
        CreateOptions {
            lmin: 10.0,
            ..CreateOptions::default()
        }
    }

    /// The test data of TropFishR (`tests/testthat/test-lfq.R`).
    fn raw() -> Measurements {
        let jan = Some(date(2020, 1, 10));
        let feb = Some(date(2020, 2, 10));
        Measurements {
            dates: vec![jan, jan, jan, jan, feb, feb, feb, feb],
            lengths: vec![1.2, 1.7, 2.5, 3.1, 3.3, 4.9, 5.5, 2.2],
            frequencies: Some(vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]),
        }
    }

    fn without_frequencies(mut m: Measurements) -> Measurements {
        m.frequencies = None;
        m
    }

    #[test]
    fn bins_the_hand_checked_boundaries() {
        // Lmin = 10, bin_size = 1; the largest length is 14.999, so the breaks are
        // seq(10, 15.999, 1) = 10, ..., 15. Lengths on a break (10, 11, 13, 14) go to the class
        // above it; the zero and the missing length and date are dropped; 12.25 twice sums to
        // 3; the NA frequency of 13.5 makes its class 0 (with the 2 fish of 13); the sample of
        // 2024-03-01 has only an NA frequency.
        let m = Measurements::from_csv_str(BOUNDARIES).unwrap();
        let lfq = lfq_create(&m, &boundaries_options()).unwrap();
        assert_eq!(lfq.mid_lengths(), [10.5, 11.5, 12.5, 13.5, 14.5, 15.5]);
        assert_eq!(
            lfq.dates(),
            [date(2024, 1, 10), date(2024, 2, 5), date(2024, 3, 1)]
        );
        assert_eq!(
            lfq.catch(),
            array![
                [5.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [3.0, 0.0, 0.0],
                [0.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 0.0, 0.0]
            ]
        );
    }

    #[test]
    fn plus_group_collects_the_larger_classes() {
        let m = Measurements::from_csv_str(BOUNDARIES).unwrap();
        let options = CreateOptions {
            plus_group: Some(13.5),
            ..boundaries_options()
        };
        let lfq = lfq_create(&m, &options).unwrap();
        assert_eq!(lfq.mid_lengths(), [10.5, 11.5, 12.5, 13.5]);
        assert_eq!(lfq.catch().row(3), array![1.0, 1.0, 0.0]);
        let first = CreateOptions {
            plus_group: Some(10.5),
            ..boundaries_options()
        };
        let lfq = lfq_create(&m, &first).unwrap();
        assert_eq!(lfq.catch(), array![[10.0, 2.0, 0.0]]);
    }

    #[test]
    fn follows_tropfishr_tests() {
        // test-lfq.R: "bins individual measurements correctly"
        let one = CreateOptions::default();
        let lfq = lfq_create(&without_frequencies(raw()), &one).unwrap();
        assert_eq!(lfq.mid_lengths(), [0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5]);
        assert_eq!(lfq.dates(), [date(2020, 1, 10), date(2020, 2, 10)]);
        assert_eq!(
            lfq.catch().column(0),
            array![0.0, 2.0, 1.0, 1.0, 0.0, 0.0, 0.0]
        );
        assert_eq!(
            lfq.catch().column(1),
            array![0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0]
        );
        // "weights measurements by the frequency column"
        let lfq = lfq_create(&raw(), &one).unwrap();
        assert_eq!(
            lfq.catch().column(1),
            array![0.0, 0.0, 8.0, 5.0, 6.0, 7.0, 0.0]
        );
        // "aggregate_dates lumps samples to the 15th of each month"
        let monthly = CreateOptions {
            aggregate_dates: true,
            ..one
        };
        let lfq = lfq_create(&raw(), &monthly).unwrap();
        assert_eq!(lfq.dates(), [date(2020, 1, 15), date(2020, 2, 15)]);
        // "plus group keeps the total number of fish"
        let plus = CreateOptions {
            plus_group: Some(3.5),
            ..one
        };
        let lfq = lfq_create(&without_frequencies(raw()), &plus).unwrap();
        assert_eq!(lfq.mid_lengths().last(), Some(&3.5));
        assert_eq!(lfq.catch().row(3), array![1.0, 3.0]);
    }

    #[test]
    fn converts_mm_and_m_before_binning() {
        // test-lfq.R: "converts mm and m to cm"
        let cm = lfq_create(&without_frequencies(raw()), &CreateOptions::default()).unwrap();
        for (unit, scale) in [(LengthUnit::Mm, 10.0), (LengthUnit::M, 0.01)] {
            let mut m = without_frequencies(raw());
            for l in &mut m.lengths {
                *l *= scale;
            }
            let options = CreateOptions {
                length_unit: unit,
                ..CreateOptions::default()
            };
            assert_eq!(lfq_create(&m, &options).unwrap(), cm);
        }
        // 0.2 m is 20.000000000000004 cm (0.2 * 100), above the break 20; 0.19 m is
        // 19.000000000000004 (above 19), 0.29 m 28.999999999999996 (below 29).
        let m = Measurements {
            dates: vec![Some(date(2024, 1, 1)); 3],
            lengths: vec![0.2, 0.19, 0.29],
            frequencies: None,
        };
        let options = CreateOptions {
            lmin: 19.0,
            length_unit: LengthUnit::M,
            ..CreateOptions::default()
        };
        let lfq = lfq_create(&m, &options).unwrap();
        assert_eq!(
            lfq.mid_lengths()[..10],
            [19.5, 20.5, 21.5, 22.5, 23.5, 24.5, 25.5, 26.5, 27.5, 28.5]
        );
        assert_eq!(lfq.catch()[[0, 0]], 1.0); // 19.000000000000004
        assert_eq!(lfq.catch()[[1, 0]], 1.0); // 20.000000000000004
        assert_eq!(lfq.catch()[[9, 0]], 1.0); // 28.999999999999996, class 28.5
    }

    #[test]
    fn lengths_on_inexact_breaks() {
        // bin_size 0.3: the breaks are i * 0.3, and 3 * 0.3 is 0.8999999999999999, so 0.9 is
        // in the class from 3 * 0.3 up, and 0.6 (2 * 0.3 exactly) in the class from 0.6.
        let m = Measurements {
            dates: vec![Some(date(2024, 1, 1)); 2],
            lengths: vec![0.9, 0.6],
            frequencies: None,
        };
        let options = CreateOptions {
            bin_size: 0.3,
            ..CreateOptions::default()
        };
        let lfq = lfq_create(&m, &options).unwrap();
        // seq(0, 1.2, by = 0.3): n = 4.000000000000001, so 5 breaks; 4 * 0.3 = 1.2 exactly
        assert_eq!(lfq.n_lengths(), 5);
        assert_eq!(lfq.catch().column(0), array![0.0, 0.0, 1.0, 1.0, 0.0]);
    }

    #[test]
    fn seq_follows_r() {
        // seq(0, 1, by = 0.1): from + (0:10) * 0.1, so 3 * 0.1 = 0.30000000000000004
        let s = seq_by(0.0, 1.0, 0.1).unwrap();
        assert_eq!(s.len(), 11);
        assert_eq!(s[3], 0.300_000_000_000_000_04);
        assert_eq!(s[10], 1.0);
        // The fuzz of 1e-10 keeps a last break just above to, cut back to to by pmin():
        // seq(0, 0.7, by = 0.1): 0.7 / 0.1 = 6.999999999999999, 7 * 0.1 = 0.7000000000000001
        let s = seq_by(0.0, 0.7, 0.1).unwrap();
        assert_eq!(s.len(), 8);
        assert_eq!(s[7], 0.7);
        assert_eq!(seq_by(5.0, 5.0, 1.0).unwrap(), [5.0]);
        assert_eq!(seq_by(0.0, 0.0, 1.0).unwrap(), [0.0]);
        assert!(matches!(
            seq_by(3.0, 2.0, 1.0),
            Err(Error::LminAboveLengths { .. })
        ));
        assert!(matches!(
            seq_by(0.0, 1.0, 1e-10),
            Err(Error::TooManyLengthClasses { .. })
        ));
    }

    #[test]
    fn lengths_alike_to_15_digits_are_one_group() {
        // R groups lengths by as.character(), so 9.999999999999998 and 10 are one length,
        // binned by the first in the data: below 10 here, from 10 when 10 comes first.
        let m = Measurements {
            dates: vec![
                Some(date(2024, 1, 10)),
                Some(date(2024, 1, 10)),
                Some(date(2024, 2, 10)),
                Some(date(2024, 2, 10)),
            ],
            lengths: vec![9.999_999_999_999_998, 10.0, 10.0, 9.999_999_999_999_998],
            frequencies: None,
        };
        let options = CreateOptions {
            lmin: 9.0,
            ..CreateOptions::default()
        };
        let lfq = lfq_create(&m, &options).unwrap();
        assert_eq!(lfq.catch(), array![[2.0, 0.0], [0.0, 2.0], [0.0, 0.0]]);
    }

    #[test]
    fn breaks_alike_to_15_digits_are_one_class() {
        // Breaks 1e5 + i * 1e-10 are all "1e+05" to R: aggregate() puts the fish of every
        // class into the first class with fish, and merge() matches that break only.
        let breaks = [100_000.0, 100_000.000_000_000_1, 100_000.000_000_000_2];
        assert_eq!(
            bin_sample(&breaks, &[100_000.000_000_000_15, 100_000.5], &[2.0, 3.0]),
            Ok(vec![0.0, 5.0, 0.0])
        );
    }

    #[test]
    fn stops_where_r_stops() {
        let one = CreateOptions::default();
        let m = without_frequencies(raw());
        let err = lfq_create(&m, &CreateOptions { lmin: 2.0, ..one }).unwrap_err();
        assert_eq!(
            err,
            Error::LengthBelowLmin {
                date: date(2020, 1, 10),
                length: 1.2,
                lmin: 2.0
            }
        );
        let err = lfq_create(&m, &CreateOptions { lmin: 100.0, ..one }).unwrap_err();
        assert_eq!(
            err,
            Error::LminAboveLengths {
                lmin: 100.0,
                to: 6.5
            }
        );
        let err = lfq_create(
            &m,
            &CreateOptions {
                lmin: f64::NAN,
                ..one
            },
        )
        .unwrap_err();
        assert!(matches!(err, Error::InvalidLmin(l) if l.is_nan()));
        let err = lfq_create(
            &m,
            &CreateOptions {
                plus_group: Some(3.7),
                ..one
            },
        )
        .unwrap_err();
        assert_eq!(err, Error::PlusGroupNotMidLength(3.7));
        let err = lfq_create(
            &m,
            &CreateOptions {
                bin_size: 1e-10,
                ..one
            },
        )
        .unwrap_err();
        assert!(matches!(err, Error::TooManyLengthClasses { .. }));

        let empty = Measurements {
            dates: vec![Some(date(2024, 1, 1)), None],
            lengths: vec![0.0, 12.0],
            frequencies: None,
        };
        assert_eq!(lfq_create(&empty, &one), Err(Error::NoMeasurements));
        let infinite = Measurements {
            dates: vec![Some(date(2024, 1, 1)); 2],
            lengths: vec![12.0, f64::INFINITY],
            frequencies: None,
        };
        assert_eq!(
            lfq_create(&infinite, &one),
            Err(Error::InfiniteLength(f64::INFINITY))
        );
    }

    #[test]
    fn plus_group_is_rounded_to_15_digits() {
        // as.numeric(as.character(15.750000000000002)) is 15.75, a mid-length here.
        let m = without_frequencies(raw());
        let options = CreateOptions {
            bin_size: 0.5,
            plus_group: Some(15.750_000_000_000_002),
            ..CreateOptions::default()
        };
        assert_eq!(
            lfq_create(&m, &options),
            Err(Error::PlusGroupNotMidLength(15.750_000_000_000_002))
        );
        let options = CreateOptions {
            bin_size: 0.5,
            plus_group: Some(4.750_000_000_000_002),
            ..CreateOptions::default()
        };
        let lfq = lfq_create(&m, &options).unwrap();
        assert_eq!(lfq.mid_lengths().last(), Some(&4.75));
        // With bin_size 0.1 the mid-length near 1.15 is 1.1500000000000001, which rounds to
        // 1.15 and so is never found.
        let options = CreateOptions {
            bin_size: 0.1,
            plus_group: Some(1.150_000_000_000_000_1),
            ..CreateOptions::default()
        };
        assert!(matches!(
            lfq_create(&m, &options),
            Err(Error::PlusGroupNotMidLength(_))
        ));
    }

    #[test]
    fn rejects_input_r_has_no_result_for() {
        let mut m = raw();
        m.lengths.pop();
        assert!(matches!(
            lfq_create(&m, &CreateOptions::default()),
            Err(Error::MeasurementsMismatch {
                lengths: 7,
                dates: 8,
                frequencies: 8
            })
        ));
        for bin_size in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            let options = CreateOptions {
                bin_size,
                ..CreateOptions::default()
            };
            assert!(matches!(
                lfq_create(&raw(), &options),
                Err(Error::InvalidBinSize(_))
            ));
        }
        let mut m = raw();
        m.frequencies.as_mut().unwrap()[2] = -1.0;
        assert_eq!(
            lfq_create(&m, &CreateOptions::default()),
            Err(Error::InvalidFrequency {
                index: 2,
                value: -1.0
            })
        );
    }
}
