//! `lfqModify`: re-binning, subsets, aggregation and a plus group of length-frequency data.

use chrono::{Datelike, NaiveDate};
use ndarray::{Array2, Axis};

use super::create::{bin_sample, seq_by};
use crate::error::{Error, Result};
use crate::lfq::LfqData;
use crate::rnum;

/// How `lfqModify` sums the samples (R: `aggregate`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Aggregate {
    /// One sample per year, dated 1 January (R: `"year"`).
    Year,
    /// One sample per quarter, dated 15 February, May, August or November (R: `"quarter"`).
    Quarter,
    /// One sample per month, dated the 15th (R: `"month"`).
    Month,
}

/// The arguments of `lfqModify` besides the data. `Default` gives R's defaults: nothing
/// changes.
///
/// `None` (and NaN for the numbers) is R's `NA`. The steps run in R's order, whatever the
/// order of the fields: the subsets by date, by year and by length, then the re-binning, the
/// aggregation and the plus group.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ModifyOptions {
    /// Width of the new length classes, from 0 (R: `bin_size`, default `NA`). At least the
    /// width of the first length class.
    pub bin_size: Option<f64>,
    /// Sum the samples per year, quarter or month (R: `aggregate`, default `NA`).
    pub aggregate: Option<Aggregate>,
    /// The mid-length of a plus group, which collects its own and every larger class (R:
    /// `plus_group = <mid-length>`; default `FALSE`, none). R's interactive plus group
    /// (`plus_group = TRUE`) and `plus_group = "Linf"` are not ported.
    pub plus_group: Option<f64>,
    /// Keep the samples from this date on (R: `minDate`, default `NA`).
    pub min_date: Option<NaiveDate>,
    /// Keep the samples up to this date (R: `maxDate`, default `NA`).
    pub max_date: Option<NaiveDate>,
    /// Keep the samples of these years (R: `years`, default `NA`); empty keeps them all.
    pub years: Vec<i32>,
    /// Keep the length classes from this mid-length on (R: `Lmin`, default `NA`).
    pub lmin: Option<f64>,
    /// Keep the length classes up to this mid-length (R: `Lmax`, default `NA`).
    pub lmax: Option<f64>,
}

/// The catch as `lfqModify` holds it in R. Subsetting a matrix to one row or column drops it
/// to a vector (`drop = TRUE`), and the aggregation makes a data frame, which drops only when
/// it has one column. What R can do next depends on which of these the catch is.
#[derive(Debug, Clone, PartialEq)]
enum Catch {
    /// A matrix, a row per length class and a column per sample.
    Matrix(Array2<f64>),
    /// A data frame, as `as.data.frame(c_list)` makes it (after the aggregation only).
    Frame(Array2<f64>),
    /// A vector: one sample's counts, or one length class's.
    Vector(Vec<f64>),
}

/// `m[rows, cols]` with R's `drop = TRUE`: a vector, column-major, when either has one index.
fn subset(m: &Array2<f64>, rows: &[usize], cols: &[usize]) -> Catch {
    let sub = m.select(Axis(0), rows).select(Axis(1), cols);
    if rows.len() == 1 || cols.len() == 1 {
        Catch::Vector(sub.t().iter().copied().collect())
    } else {
        Catch::Matrix(sub)
    }
}

/// The 0-based indices where `keep` holds (R: `which()`).
fn which<T: Copy>(xs: &[T], keep: impl Fn(T) -> bool) -> Vec<usize> {
    (0..xs.len()).filter(|&i| keep(xs[i])).collect()
}

/// `x[which(...)]`.
fn pick<T: Copy>(xs: &[T], idx: &[usize]) -> Vec<T> {
    idx.iter().map(|&i| xs[i]).collect()
}

/// R's `unique()`: the distinct values, in order of first appearance.
fn unique<T: Copy + PartialEq>(xs: &[T]) -> Vec<T> {
    let mut out: Vec<T> = Vec::new();
    for &x in xs {
        if !out.contains(&x) {
            out.push(x);
        }
    }
    out
}

/// Modifies length-frequency data: TropFishR's `lfqModify(lfq, bin_size, aggregate,
/// plus_group, minDate, maxDate, years, Lmin, Lmax)` (`R/lfqModify.R`, lines 48-485 at the
/// pinned commit), without `par`, `vectorise_catch`, `lfq2` and the interactive and `"Linf"`
/// plus groups.
///
/// In R's order: keeps the samples from `min_date`, up to `max_date` and of `years`, and the
/// length classes from `lmin` up to `lmax`; re-bins into classes `bin_size` wide from 0,
/// dropping empty classes at both ends; sums the samples per year, quarter or month, dropping
/// empty classes at both ends; and makes the plus group. Missing counts are 0, except after
/// `min_date`, which takes them from the data again (TECHNICAL.md, "lfqModify").
///
/// Fails where R stops: a `bin_size` narrower than the classes
/// ([`Error::BinSizeBelowClassWidth`]), infinite ([`Error::InvalidBinSize`]) or making too many
/// classes ([`Error::TooManyLengthClasses`]); re-binning one length class
/// ([`Error::SingleLengthClass`]), negative mid-lengths ([`Error::NegativeMidLength`]) or two
/// samples of one date ([`Error::DuplicateSampleDate`]); a step R cannot take once the catch
/// has dropped to a vector ([`Error::CatchIsVector`]); aggregated counts that are all zero or
/// missing ([`Error::AggregatedCountsMissing`]); a plus group that is not a mid-length
/// ([`Error::PlusGroupNotMidLength`]). Rejects what R has no result for: subsets that leave no
/// sample or length class ([`Error::EmptySelection`]), a plus group of one length class over
/// several samples ([`Error::PlusGroupAcrossSamples`]) (TECHNICAL.md, "Input validation").
#[allow(clippy::float_cmp)] // R compares mid-lengths and counts exactly
pub fn lfq_modify(lfq: &LfqData, options: &ModifyOptions) -> Result<LfqData> {
    let mut dates = lfq.dates().to_vec();
    let mut mid_lengths = lfq.mid_lengths().to_vec();
    let not_na = |x: &f64| !x.is_nan();

    // Line 79: catch[which(is.na(catch))] <- 0
    let mut catch = Catch::Matrix(lfq.catch().mapv(|x| if x.is_nan() { 0.0 } else { x }));

    // Lines 82-86: catch <- lfq$catch[,which(dates >= minDate)]. It subsets lfq$catch, not
    // catch, so the missing counts come back.
    if let Some(min_date) = options.min_date {
        let cols = which(&dates, |d| d >= min_date);
        let all_rows: Vec<usize> = (0..mid_lengths.len()).collect();
        catch = subset(&lfq.catch().to_owned(), &all_rows, &cols);
        dates = pick(&dates, &cols);
        not_empty(&mid_lengths, &dates)?;
    }

    // Lines 88-92: catch <- catch[,which(dates <= maxDate)]
    if let Some(max_date) = options.max_date {
        let cols = which(&dates, |d| d <= max_date);
        catch = subset_samples(&catch, &cols, "select samples by date")?;
        dates = pick(&dates, &cols);
        not_empty(&mid_lengths, &dates)?;
    }

    // Lines 94-98: catch <- catch[,which(format(dates,"%Y") %in% years)]; skipped when
    // years[1] is NA, or years is empty.
    if !options.years.is_empty() {
        let cols = which(&dates, |d| options.years.contains(&d.year()));
        catch = subset_samples(&catch, &cols, "select samples by year")?;
        dates = pick(&dates, &cols);
        not_empty(&mid_lengths, &dates)?;
    }

    // Lines 100-104: catch <- catch[which(midLengths >= Lmin),]
    if let Some(lmin) = options.lmin.filter(not_na) {
        let rows = which(&mid_lengths, |m| m >= lmin);
        catch = subset_lengths(&catch, &rows)?;
        mid_lengths = pick(&mid_lengths, &rows);
        not_empty(&mid_lengths, &dates)?;
    }

    // Lines 106-110: catch <- catch[which(midLengths <= Lmax),]
    if let Some(lmax) = options.lmax.filter(not_na) {
        let rows = which(&mid_lengths, |m| m <= lmax);
        catch = subset_lengths(&catch, &rows)?;
        mid_lengths = pick(&mid_lengths, &rows);
        not_empty(&mid_lengths, &dates)?;
    }

    // Lines 180-247: re-binning.
    if let Some(bin_size) = options.bin_size.filter(not_na) {
        (catch, mid_lengths) = rebin(&catch, &mid_lengths, &dates, bin_size)?;
    }

    // Lines 253-368: if(!is.na(aggregate) & is.matrix(catch)). A vector is not aggregated.
    if let (Some(aggregate), Catch::Matrix(m)) = (options.aggregate, &catch) {
        (catch, mid_lengths, dates) = aggregate_samples(m, &mid_lengths, &dates, aggregate)?;
    }

    // Lines 370-442: the plus group.
    if let Some(plus_group) = options.plus_group {
        (catch, mid_lengths) = add_plus_group(catch, mid_lengths, dates.len(), plus_group)?;
    }

    // Lines 446-448: catches <- as.vector(catch), or as.matrix(catch).
    match catch {
        Catch::Matrix(m) | Catch::Frame(m) => LfqData::new(mid_lengths, dates, m),
        Catch::Vector(v) => {
            // One sample's counts, or one length class's.
            let shape = if dates.len() == 1 {
                (v.len(), 1)
            } else {
                (1, v.len())
            };
            let m = Array2::from_shape_vec(shape, v).expect("the shape holds the vector");
            LfqData::new(mid_lengths, dates, m)
        }
    }
}

/// [`Error::EmptySelection`] when a subset leaves no length class or no sample.
fn not_empty(mid_lengths: &[f64], dates: &[NaiveDate]) -> Result<()> {
    if mid_lengths.is_empty() || dates.is_empty() {
        return Err(Error::EmptySelection {
            n_lengths: mid_lengths.len(),
            n_samples: dates.len(),
        });
    }
    Ok(())
}

/// `catch[, cols]`: R stops ("incorrect number of dimensions") when the catch is a vector.
fn subset_samples(catch: &Catch, cols: &[usize], step: &'static str) -> Result<Catch> {
    match catch {
        // A data frame only comes from the aggregation, after the subsets.
        Catch::Matrix(m) | Catch::Frame(m) => {
            let all_rows: Vec<usize> = (0..m.nrows()).collect();
            Ok(subset(m, &all_rows, cols))
        }
        Catch::Vector(_) => Err(Error::CatchIsVector { step }),
    }
}

/// `catch[rows, ]`: R stops ("incorrect number of dimensions") when the catch is a vector.
fn subset_lengths(catch: &Catch, rows: &[usize]) -> Result<Catch> {
    match catch {
        Catch::Matrix(m) | Catch::Frame(m) => {
            let all_cols: Vec<usize> = (0..m.ncols()).collect();
            Ok(subset(m, rows, &all_cols))
        }
        Catch::Vector(_) => Err(Error::CatchIsVector {
            step: "select length classes",
        }),
    }
}

/// The breaks of the new length classes, `bin_size` wide from 0: `lfqModify.R`, lines 183-186,
/// and `rebinCatch` in `catchCurve.R`, lines 701-703, which are the same R:
///
/// ```r
/// if(bin_size < midLengths[2] - midLengths[1]) stop("The specified bin_size is smaller ...")
/// bin.breaks <- seq(0, max(midLengths) + bin_size, by = bin_size)
/// ```
///
/// Fails as R stops, in R's order: a single length class (`midLengths[2]` is NA, and `if(NA)`
/// stops), a missing first or second mid-length (the same), `bin_size` below the width of the
/// first class, a mid-length that is not finite (`max()` is, and `seq()` stops: "'to' must be a
/// finite number"), an infinite `bin_size` or one whose sum with the largest mid-length
/// overflows (the same), and every mid-length below `-bin_size` ("wrong sign in 'by'
/// argument"). Rust also rejects a `bin_size` that is not positive (Rust's [`seq_by`] needs
/// `by > 0`): R stops in `seq()` for 0, and for a negative one that passes the width check (the
/// mid-lengths decrease) stops in `seq()` or `findInterval()`, or bins nothing.
pub(crate) fn rebin_breaks(mid_lengths: &[f64], bin_size: f64) -> Result<Vec<f64>> {
    // if(bin_size < midLengths[2]-midLengths[1]): with one length class midLengths[2] is NA,
    // and if(NA) stops.
    if mid_lengths.len() < 2 {
        return Err(Error::SingleLengthClass);
    }
    let width = mid_lengths[1] - mid_lengths[0];
    if width.is_nan() {
        return Err(Error::NonFiniteMidLength(width));
    }
    if bin_size < width {
        return Err(Error::BinSizeBelowClassWidth { bin_size, width });
    }
    // max(midLengths): NaN if any is (R's NA or NaN), then seq() stops with "'to' must be a
    // finite number", as for an infinite one.
    let max_length = if mid_lengths.iter().any(|l| l.is_nan()) {
        f64::NAN
    } else {
        mid_lengths
            .iter()
            .copied()
            .fold(f64::NEG_INFINITY, f64::max)
    };
    if !max_length.is_finite() {
        return Err(Error::NonFiniteMidLength(max_length));
    }
    let to = max_length + bin_size;
    // seq() stops with "'to' must be a finite number": an infinite bin_size, or an overflow;
    // and with "invalid '(to - from)/by'" for 0
    if !to.is_finite() || bin_size <= 0.0 {
        return Err(Error::InvalidBinSize(bin_size));
    }
    seq_by(0.0, to, bin_size).map_err(|e| match e {
        // "wrong sign in 'by' argument": every mid-length is below -bin_size
        Error::LminAboveLengths { .. } => Error::NegativeMidLength(mid_lengths[0]),
        e => e,
    })
}

/// The re-binning (`lfqModify.R`, lines 180-247): new length classes `bin_size` wide from 0,
/// binned as `lfqCreate` bins lengths, without the empty classes at both ends.
#[allow(clippy::float_cmp)]
fn rebin(
    catch: &Catch,
    mid_lengths: &[f64],
    dates: &[NaiveDate],
    bin_size: f64,
) -> Result<(Catch, Vec<f64>)> {
    // Lines 183-186: the width check and bin.breaks <- seq(0, max(midLengths) + bin_size,
    // by=bin_size), as catchCurve's rebinCatch does them
    let breaks = rebin_breaks(mid_lengths, bin_size)?;
    // Line 187: midLengthsNEW <- bin.breaks + bin_size/2
    let mid_new: Vec<f64> = breaks.iter().map(|&b| b + bin_size / 2.0).collect();

    // Lines 190-211: for(i in 1:length(unique(dates))). freqi <- catch[,dates == sampli] needs
    // a matrix when there are several dates; with one, freqi is all of catch.
    let samplings = unique(dates);
    let columns: Vec<Vec<f64>> = match catch {
        Catch::Matrix(m) | Catch::Frame(m) => m.columns().into_iter().map(|c| c.to_vec()).collect(),
        Catch::Vector(_) if samplings.len() > 1 => {
            return Err(Error::CatchIsVector { step: "re-bin" });
        }
        Catch::Vector(v) => vec![v.clone()],
    };
    // A negative mid-length is in no class, and a date that is there twice takes two columns:
    // either way aggregate() gets more counts than class labels, and stops.
    if mid_lengths[0] < 0.0 {
        return Err(Error::NegativeMidLength(mid_lengths[0]));
    }
    if samplings.len() < dates.len() {
        let duplicated = samplings
            .iter()
            .find(|&&d| dates.iter().filter(|&&x| x == d).count() > 1)
            .expect("a date is there twice");
        return Err(Error::DuplicateSampleDate(*duplicated));
    }

    // Lines 203-214: as lfqCreate, with the mid-lengths as the lengths; the dates are unique,
    // so unique(dates) is dates, in order. catch_mat[is.na(catch_mat)] <- 0, also for a class
    // with a missing count (after minDate).
    let mut binned = Array2::<f64>::zeros((breaks.len(), columns.len()));
    for (j, freqi) in columns.iter().enumerate() {
        let column = bin_sample(&breaks, mid_lengths, freqi).map_err(Error::NegativeMidLength)?;
        binned.column_mut(j).assign(&ndarray::Array1::from(column));
    }

    // Lines 219-238: if(any(catch != 0)), drop the classes whose rowSums(catch, na.rm = TRUE)
    // is 0 at both ends: catch <- catch[lowRow:upRow,]. The counts are not negative, so a sum
    // is 0 where every count is.
    let zero_row = |i: usize| binned.row(i).iter().all(|&x| x == 0.0);
    let n = breaks.len();
    match (
        (0..n).find(|&i| !zero_row(i)),
        (0..n).rev().find(|&i| !zero_row(i)),
    ) {
        (Some(low), Some(up)) => {
            let rows: Vec<usize> = (low..=up).collect();
            let cols: Vec<usize> = (0..binned.ncols()).collect();
            Ok((subset(&binned, &rows, &cols), mid_new[low..=up].to_vec()))
        }
        _ => Ok((Catch::Matrix(binned), mid_new)),
    }
}

/// The date that stands for the samples of `date`'s year, quarter or month: R's
/// `as.Date(paste0(format(dates,"%Y"),"-01-01"))`, `dateFac` (the 15th of the quarter's middle
/// month) and `as.Date(paste0(format(dates,"%Y-%m"),"-15"))`.
fn aggregated_date(date: NaiveDate, aggregate: Aggregate) -> NaiveDate {
    let (year, month) = (date.year(), date.month());
    let ymd = |m, d| NaiveDate::from_ymd_opt(year, m, d).expect("a valid date");
    match aggregate {
        Aggregate::Year => ymd(1, 1),
        // seasons: 2 for months 01-03, 5 for 04-06, 8 for 07-09, 11 for 10-12
        Aggregate::Quarter => ymd((month - 1) / 3 * 3 + 2, 15),
        Aggregate::Month => ymd(month, 15),
    }
}

/// The aggregation (`lfqModify.R`, lines 253-368): the samples summed per year, quarter or
/// month, without the empty classes at both ends.
#[allow(clippy::type_complexity)]
fn aggregate_samples(
    m: &Array2<f64>,
    mid_lengths: &[f64],
    dates: &[NaiveDate],
    aggregate: Aggregate,
) -> Result<(Catch, Vec<f64>, Vec<NaiveDate>)> {
    let keys: Vec<NaiveDate> = dates
        .iter()
        .map(|&d| aggregated_date(d, aggregate))
        .collect();
    // c_sum <- by(t(catch), <key>, FUN = colSums): by() groups with as.factor(), whose levels
    // are sorted (the text "%Y" or "%Y-%m", or the dates of dateFac: the same order for years
    // 1000 to 9999). Each group sums its samples in their order, as colSums() does (in long
    // double).
    let mut levels = keys.clone();
    levels.sort_unstable();
    levels.dedup();
    let mut c_dat = Array2::<f64>::zeros((m.nrows(), levels.len()));
    for (g, level) in levels.iter().enumerate() {
        let cols = which(&keys, |k| k == *level);
        for i in 0..m.nrows() {
            c_dat[[i, g]] = rnum::sum(cols.iter().map(|&j| m[[i, j]]));
        }
    }
    // dates <- unique(<key>): in order of the samples, while the columns are in order of the
    // levels; the two disagree when the dates are not in order.
    let new_dates = unique(&keys);

    // if(any(c_dat != 0)): NA when the only counts that are not 0 are missing, and if(NA)
    // stops.
    let any_nonzero = c_dat.iter().any(|&x| !x.is_nan() && x != 0.0);
    if !any_nonzero {
        if c_dat.iter().any(|x| x.is_nan()) {
            return Err(Error::AggregatedCountsMissing);
        }
        // catch <- c_dat: a data frame, even with one column
        return Ok((Catch::Frame(c_dat), mid_lengths.to_vec(), new_dates));
    }
    // Drop the classes whose rowSums(c_dat, na.rm = TRUE) is 0 at both ends: missing counts
    // count as 0 here.
    #[allow(clippy::float_cmp)]
    let zero_row = |i: usize| c_dat.row(i).iter().all(|&x| x.is_nan() || x == 0.0);
    let n = m.nrows();
    let low = (0..n).find(|&i| !zero_row(i)).expect("a count is not 0");
    let up = (0..n)
        .rev()
        .find(|&i| !zero_row(i))
        .expect("a count is not 0");
    // catch <- c_dat[lowRow:upRow,]: a data frame of one column drops to a vector.
    let rows: Vec<usize> = (low..=up).collect();
    let catch = if c_dat.ncols() == 1 {
        Catch::Vector(rows.iter().map(|&i| c_dat[[i, 0]]).collect())
    } else {
        Catch::Frame(c_dat.select(Axis(0), &rows))
    };
    Ok((catch, mid_lengths[low..=up].to_vec(), new_dates))
}

/// The plus group (`lfqModify.R`, lines 370-442): the class with mid-length `plus_group` gets
/// the counts of every larger class, which are dropped.
#[allow(clippy::float_cmp)] // which(midLengths == pg) is exact
fn add_plus_group(
    catch: Catch,
    mut mid_lengths: Vec<f64>,
    n_samples: usize,
    plus_group: f64,
) -> Result<(Catch, Vec<f64>)> {
    // Line 405: pg = as.numeric(as.character(plus_group)), 15 significant digits read back
    // with R_strtod's long-double rounding (rformat).
    let pg = rnum::as_numeric_as_character(plus_group);
    // Lines 415-417: if(!(pg %in% midLengths)) stop(...)
    let k = mid_lengths
        .iter()
        .position(|&m| m == pg)
        .ok_or(Error::PlusGroupNotMidLength(plus_group))?;
    let n_lengths = mid_lengths.len();
    // Line 418: midLengths <- midLengths[1:which(midLengths == pg)]
    mid_lengths.truncate(k + 1);
    // R's which(midLengths == pg), 1-based.
    let kk = k + 1;

    let catch = match catch {
        Catch::Vector(mut v) => {
            // A vector of one length class over several samples: R adds the samples together
            // below, and returns one count for all the dates.
            if n_lengths == 1 && n_samples > 1 {
                return Err(Error::PlusGroupAcrossSamples { n_samples });
            }
            // Lines 420-427: addplus <- sum(catch[(pg+1):length(catch)]), catch[pg+1], or 0
            let len = v.len();
            let addplus = if kk + 1 < len {
                rnum::sum(v[kk..].iter().copied())
            } else if kk + 1 == len {
                v[kk]
            } else {
                0.0
            };
            // catch <- catch[1:pg]; catch[pg] <- catch[pg] + addplus
            v.truncate(kk);
            v[k] += addplus;
            Catch::Vector(v)
        }
        Catch::Matrix(a) => Catch::Matrix(plus_group_rows(&a, kk, false)?),
        Catch::Frame(a) => Catch::Frame(plus_group_rows(&a, kk, true)?),
    };
    Ok((catch, mid_lengths))
}

/// `lfqModify(lfq, plus_group = pg)` for a catch vector with its length classes, such as the
/// catch of one year `bootLfq` returns (`lfqModify.R`, lines 79 and 370-442): missing counts
/// are 0, and the class with mid-length `plus_group` gets the counts of every larger class,
/// which are dropped. Returns the mid-lengths and the catch.
///
/// # Errors
/// [`Error::PlusGroupNotMidLength`] when `as.numeric(as.character(plus_group))` (15
/// significant digits) is not a mid-length, as R stops.
pub(crate) fn plus_group_of_vector(
    mid_lengths: Vec<f64>,
    catch: Vec<f64>,
    plus_group: f64,
) -> Result<(Vec<f64>, Vec<f64>)> {
    // Line 79: catch[which(is.na(catch))] <- 0
    let catch = catch
        .into_iter()
        .map(|x| if x.is_nan() { 0.0 } else { x })
        .collect();
    let (catch, mid_lengths) = add_plus_group(Catch::Vector(catch), mid_lengths, 1, plus_group)?;
    let Catch::Vector(catch) = catch else {
        unreachable!("the plus group of a vector is a vector")
    };
    Ok((mid_lengths, catch))
}

/// The plus group of a matrix or data frame (`lfqModify.R`, lines 431-440), at the 1-based
/// row `kk`.
fn plus_group_rows(a: &Array2<f64>, kk: usize, frame: bool) -> Result<Array2<f64>> {
    let (nrow, ncol) = a.dim();
    let dropped = Err(Error::CatchIsVector {
        step: "add the plus group",
    });
    // Line 432: addplus <- colSums(catch[(pg+1):nrow(catch),]); with one column the rows are
    // a vector, and colSums() stops.
    if kk + 1 < nrow && ncol == 1 {
        return dropped;
    }
    // Line 438: catch <- catch[1:pg,] drops to a vector (a matrix with one row or column, a
    // data frame with one column), and catch[pg,] then stops.
    if ncol == 1 || (!frame && kk == 1) {
        return dropped;
    }
    // Lines 431-437: colSums() of the larger classes (in long double), the next class alone,
    // or 0.
    let addplus: Vec<f64> = if kk + 1 < nrow {
        a.columns()
            .into_iter()
            .map(|c| rnum::sum(c.iter().skip(kk).copied()))
            .collect()
    } else if kk + 1 == nrow {
        a.row(kk).to_vec()
    } else {
        vec![0.0; ncol]
    };
    // Lines 438-440: catch[pg,] <- catch[pg,] + addplus
    let mut out = a.select(Axis(0), &(0..kk).collect::<Vec<_>>());
    for (j, add) in addplus.into_iter().enumerate() {
        out[[kk - 1, j]] += add;
    }
    Ok(out)
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant: these check bit-for-bit results
mod tests {
    use ndarray::array;

    use super::*;

    fn date(y: i32, m: u32, d: u32) -> NaiveDate {
        NaiveDate::from_ymd_opt(y, m, d).unwrap()
    }

    fn lfq(csv: &str) -> LfqData {
        LfqData::from_csv_str(csv).unwrap()
    }

    /// Three samples over two years, with a missing count. The expected results below are
    /// R's (TropFishR at the pinned commit).
    fn three() -> LfqData {
        lfq("length,2020-01-10,2020-05-10,2021-02-10
1.5,1,0,4
2.5,NA,2,0
3.5,3,0,0
4.5,0,0,1
")
    }

    fn one_sample() -> LfqData {
        lfq("length,2020-01-10\n1.5,1\n2.5,2\n3.5,3\n4.5,0\n")
    }

    fn modify(lfq: &LfqData, options: ModifyOptions) -> Result<LfqData> {
        lfq_modify(lfq, &options)
    }

    #[test]
    fn defaults_set_missing_counts_to_zero() {
        let out = modify(&three(), ModifyOptions::default()).unwrap();
        assert_eq!(out.mid_lengths(), three().mid_lengths());
        assert_eq!(out.dates(), three().dates());
        assert_eq!(out.catch()[[1, 0]], 0.0);
    }

    #[test]
    fn min_date_takes_the_missing_counts_back() {
        // catch <- lfq$catch[,which(dates >= minDate)]: lfq$catch, with its NA
        let out = modify(
            &three(),
            ModifyOptions {
                min_date: Some(date(2020, 1, 1)),
                ..ModifyOptions::default()
            },
        )
        .unwrap();
        assert!(out.catch()[[1, 0]].is_nan());
        let out = modify(
            &three(),
            ModifyOptions {
                max_date: Some(date(2030, 1, 1)),
                ..ModifyOptions::default()
            },
        )
        .unwrap();
        assert_eq!(out.catch()[[1, 0]], 0.0);
    }

    #[test]
    fn rebins_from_zero_and_drops_empty_classes_at_the_ends() {
        // Breaks seq(0, 4.5 + 2, 2) = 0, 2, 4, 6; 1.5 is in [0, 2), 2.5 and 3.5 in [2, 4),
        // 4.5 in [4, 6). Counts 1, 5, 0, 0: the two empty classes at the end are dropped.
        let out = modify(
            &one_sample(),
            ModifyOptions {
                bin_size: Some(2.0),
                ..ModifyOptions::default()
            },
        )
        .unwrap();
        assert_eq!(out.mid_lengths(), [1.0, 3.0]);
        assert_eq!(out.catch(), array![[1.0], [5.0]]);
        // Only zeros: nothing is dropped.
        let zero = lfq("length,2020-01-10,2020-05-10\n1.5,0,0\n2.5,0,0\n3.5,0,0\n4.5,0,0\n");
        let out = modify(
            &zero,
            ModifyOptions {
                bin_size: Some(2.0),
                ..ModifyOptions::default()
            },
        )
        .unwrap();
        assert_eq!(out.mid_lengths(), [1.0, 3.0, 5.0, 7.0]);
    }

    #[test]
    fn one_sample_drops_to_a_vector() {
        let one = |extra: ModifyOptions| {
            modify(
                &three(),
                ModifyOptions {
                    years: vec![2021],
                    ..extra
                },
            )
        };
        let out = one(ModifyOptions::default()).unwrap();
        assert_eq!(out.catch(), array![[4.0], [0.0], [0.0], [1.0]]);
        // catch[which(midLengths >= Lmin),] of a vector stops
        assert_eq!(
            one(ModifyOptions {
                lmin: Some(2.0),
                ..ModifyOptions::default()
            }),
            Err(Error::CatchIsVector {
                step: "select length classes"
            })
        );
        // A vector is not aggregated: the date stays.
        let out = one(ModifyOptions {
            aggregate: Some(Aggregate::Month),
            ..ModifyOptions::default()
        })
        .unwrap();
        assert_eq!(out.dates(), [date(2021, 2, 10)]);
        // The plus group of a vector: 0 + (0 + 1)
        let out = one(ModifyOptions {
            plus_group: Some(2.5),
            ..ModifyOptions::default()
        })
        .unwrap();
        assert_eq!(out.mid_lengths(), [1.5, 2.5]);
        assert_eq!(out.catch(), array![[4.0], [1.0]]);
    }

    #[test]
    fn plus_group_of_a_matrix_and_of_a_data_frame() {
        let out = modify(
            &three(),
            ModifyOptions {
                plus_group: Some(2.5),
                ..ModifyOptions::default()
            },
        )
        .unwrap();
        assert_eq!(out.catch(), array![[1.0, 0.0, 4.0], [3.0, 2.0, 1.0]]);
        // The first class of a matrix: catch[1:1,] drops to a vector, and R stops.
        let first = ModifyOptions {
            plus_group: Some(1.5),
            ..ModifyOptions::default()
        };
        assert!(matches!(
            modify(&three(), first.clone()),
            Err(Error::CatchIsVector { .. })
        ));
        // A data frame (after the aggregation) does not drop.
        let out = modify(
            &three(),
            ModifyOptions {
                aggregate: Some(Aggregate::Month),
                ..first
            },
        )
        .unwrap();
        assert_eq!(out.mid_lengths(), [1.5]);
        assert_eq!(out.catch(), array![[4.0, 2.0, 5.0]]);
        // A matrix of one column: catch[1:pg,] drops to a vector, and R stops.
        assert!(matches!(
            modify(
                &one_sample(),
                ModifyOptions {
                    plus_group: Some(3.5),
                    ..ModifyOptions::default()
                }
            ),
            Err(Error::CatchIsVector { .. })
        ));
    }

    #[test]
    fn plus_group_adds_the_sum_of_the_larger_classes_to_its_own() {
        // catch[pg,] + colSums(catch[(pg+1):nrow,]) = 0.1 + (0.1 + 0.4) = 0.6; the sum of
        // all three in one go is 0.6000000000000001.
        let data = lfq("length,2020-01-10,2020-02-10\n1.5,0.1,0\n2.5,0.1,0\n3.5,0.4,0\n");
        let out = modify(
            &data,
            ModifyOptions {
                plus_group: Some(1.5),
                aggregate: Some(Aggregate::Month),
                ..ModifyOptions::default()
            },
        )
        .unwrap();
        assert_eq!(out.catch()[[0, 0]], 0.6);
        assert_eq!(rnum::sum([0.1, 0.1, 0.4]), 0.600_000_000_000_000_1);
    }

    #[test]
    fn aggregated_dates_follow_the_samples_and_the_columns_the_levels() {
        let unsorted = lfq("length,2021-01-10,2020-05-10,2020-02-10
1.5,1,0,4
2.5,0,2,0
3.5,3,0,0
4.5,0,0,1
");
        let out = modify(
            &unsorted,
            ModifyOptions {
                aggregate: Some(Aggregate::Year),
                ..ModifyOptions::default()
            },
        )
        .unwrap();
        // dates <- unique(...) in order of the samples; the columns are 2020, then 2021.
        assert_eq!(out.dates(), [date(2021, 1, 1), date(2020, 1, 1)]);
        assert_eq!(
            out.catch(),
            array![[4.0, 1.0], [2.0, 0.0], [0.0, 3.0], [1.0, 0.0]]
        );
    }

    #[test]
    fn quarters_are_dated_the_15th_of_their_middle_month() {
        let quarter = |m| aggregated_date(date(2020, m, 28), Aggregate::Quarter);
        let months: Vec<u32> = (1..=12).map(|m| quarter(m).month()).collect();
        assert_eq!(months, [2, 2, 2, 5, 5, 5, 8, 8, 8, 11, 11, 11]);
        assert_eq!(quarter(12), date(2020, 11, 15));
        assert_eq!(
            aggregated_date(date(2020, 7, 2), Aggregate::Month),
            date(2020, 7, 15)
        );
        assert_eq!(
            aggregated_date(date(2020, 7, 2), Aggregate::Year),
            date(2020, 1, 1)
        );
    }

    #[test]
    fn aggregation_of_one_group_drops_to_a_vector_unless_all_zero() {
        // A data frame of one column drops to a vector when its empty classes are dropped.
        let out = modify(
            &one_sample(),
            ModifyOptions {
                aggregate: Some(Aggregate::Year),
                ..ModifyOptions::default()
            },
        )
        .unwrap();
        assert_eq!(out.mid_lengths(), [1.5, 2.5, 3.5]);
        assert_eq!(out.dates(), [date(2020, 1, 1)]);
        // Only zeros: catch <- c_dat stays a data frame, and its plus group stops.
        let zero = lfq("length,2020-01-10,2020-05-10\n1.5,0,0\n2.5,0,0\n3.5,0,0\n4.5,0,0\n");
        let year = ModifyOptions {
            aggregate: Some(Aggregate::Year),
            ..ModifyOptions::default()
        };
        assert_eq!(modify(&zero, year.clone()).unwrap().n_lengths(), 4);
        assert!(matches!(
            modify(
                &zero,
                ModifyOptions {
                    plus_group: Some(2.5),
                    ..year
                }
            ),
            Err(Error::CatchIsVector { .. })
        ));
    }

    #[test]
    fn duplicated_dates() {
        let dup = lfq("length,2020-01-10,2020-01-10,2020-02-10
1.5,1,0,4
2.5,0,2,0
3.5,3,0,0
4.5,0,0,1
");
        assert_eq!(
            modify(
                &dup,
                ModifyOptions {
                    bin_size: Some(2.0),
                    ..ModifyOptions::default()
                }
            ),
            Err(Error::DuplicateSampleDate(date(2020, 1, 10)))
        );
        let out = modify(
            &dup,
            ModifyOptions {
                aggregate: Some(Aggregate::Month),
                ..ModifyOptions::default()
            },
        )
        .unwrap();
        assert_eq!(
            out.catch(),
            array![[1.0, 4.0], [2.0, 0.0], [3.0, 0.0], [0.0, 1.0]]
        );
    }

    #[test]
    fn one_length_class() {
        let one_class = |extra: ModifyOptions| {
            modify(
                &three(),
                ModifyOptions {
                    lmin: Some(4.0),
                    ..extra
                },
            )
        };
        let out = one_class(ModifyOptions::default()).unwrap();
        assert_eq!(out.catch(), array![[0.0, 0.0, 1.0]]);
        // A vector, so not aggregated
        let out = one_class(ModifyOptions {
            aggregate: Some(Aggregate::Year),
            ..ModifyOptions::default()
        })
        .unwrap();
        assert_eq!(out.n_samples(), 3);
        assert_eq!(
            one_class(ModifyOptions {
                bin_size: Some(2.0),
                ..ModifyOptions::default()
            }),
            Err(Error::SingleLengthClass)
        );
        assert_eq!(
            one_class(ModifyOptions {
                plus_group: Some(4.5),
                ..ModifyOptions::default()
            }),
            Err(Error::PlusGroupAcrossSamples { n_samples: 3 })
        );
    }

    #[test]
    fn stops_where_r_stops() {
        let bin = |bin_size| {
            modify(
                &three(),
                ModifyOptions {
                    bin_size: Some(bin_size),
                    ..ModifyOptions::default()
                },
            )
        };
        assert_eq!(
            bin(0.5),
            Err(Error::BinSizeBelowClassWidth {
                bin_size: 0.5,
                width: 1.0
            })
        );
        assert_eq!(
            bin(f64::INFINITY),
            Err(Error::InvalidBinSize(f64::INFINITY))
        );
        // NaN is R's NA: no re-binning
        assert_eq!(bin(f64::NAN).unwrap().n_lengths(), 4);
        let negative = lfq("length,2020-01-10\n-0.5,1\n0.5,2\n1.5,3\n");
        assert_eq!(
            modify(
                &negative,
                ModifyOptions {
                    bin_size: Some(2.0),
                    ..ModifyOptions::default()
                }
            ),
            Err(Error::NegativeMidLength(-0.5))
        );
        assert_eq!(
            modify(
                &three(),
                ModifyOptions {
                    plus_group: Some(2.4),
                    ..ModifyOptions::default()
                }
            ),
            Err(Error::PlusGroupNotMidLength(2.4))
        );
        // Only zeros and a missing count: if(any(c_dat != 0)) is if(NA)
        let missing = lfq("length,2020-01-10,2020-05-10\n1.5,0,0\n2.5,NA,0\n3.5,0,0\n");
        assert_eq!(
            modify(
                &missing,
                ModifyOptions {
                    min_date: Some(date(2019, 1, 1)),
                    aggregate: Some(Aggregate::Year),
                    ..ModifyOptions::default()
                }
            ),
            Err(Error::AggregatedCountsMissing)
        );
    }

    #[test]
    fn rejects_subsets_that_leave_nothing() {
        assert_eq!(
            modify(
                &three(),
                ModifyOptions {
                    years: vec![1990],
                    ..ModifyOptions::default()
                }
            ),
            Err(Error::EmptySelection {
                n_lengths: 4,
                n_samples: 0
            })
        );
        assert_eq!(
            modify(
                &three(),
                ModifyOptions {
                    lmax: Some(1.0),
                    ..ModifyOptions::default()
                }
            ),
            Err(Error::EmptySelection {
                n_lengths: 0,
                n_samples: 3
            })
        );
    }
}
