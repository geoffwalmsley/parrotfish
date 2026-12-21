//! Errors of parrotfish-core.

use chrono::NaiveDate;

/// Everything that can go wrong in parrotfish-core.
///
/// Variants that mirror a `stop()` in TropFishR say so. The others reject input that R
/// accepts but computes nonsense from (TECHNICAL.md, "Input validation").
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum Error {
    /// The data has no length classes or no samples.
    #[error(
        "length-frequency data needs at least one length class and one sample, got {n_lengths} x {n_samples}"
    )]
    EmptyData {
        /// Number of length classes.
        n_lengths: usize,
        /// Number of samples.
        n_samples: usize,
    },

    /// The catch matrix, mid-lengths and dates don't fit together.
    #[error(
        "the catch matrix is {rows} x {cols}, but there are {n_lengths} mid-lengths and {n_dates} dates"
    )]
    ShapeMismatch {
        /// Rows of the catch matrix.
        rows: usize,
        /// Columns of the catch matrix.
        cols: usize,
        /// Number of mid-lengths.
        n_lengths: usize,
        /// Number of dates.
        n_dates: usize,
    },

    /// A mid-length is not finite or not larger than the one before it.
    #[error(
        "mid-lengths must be finite and strictly increasing, but length class {} is {value}",
        .index + 1
    )]
    InvalidMidLength {
        /// Index of the length class (0-based).
        index: usize,
        /// The offending mid-length.
        value: f64,
    },

    /// A count is negative or infinite.
    #[error(
        "the count for length {mid_length} on {date} is {value}; counts must be finite and non-negative, or missing"
    )]
    InvalidCount {
        /// Mid-length of the count's length class.
        mid_length: f64,
        /// Date of the count's sample.
        date: NaiveDate,
        /// The offending count.
        value: f64,
    },

    /// `MA` is even (or 0). R: `lfqRestructure` stops with "MA must be an odd integer".
    #[error("MA must be an odd integer of at least 1, got {0}")]
    InvalidMovingAverage(usize),

    /// A sample has only zero or missing counts. R: `lfqRestructure` stops with
    /// "Sample i (Date: d) contains only zeros! Please remove this sample and run again!".
    #[error("sample {} (date {date}) contains only zeros; remove it and run again", .index + 1)]
    EmptySample {
        /// Index of the sample (0-based).
        index: usize,
        /// Date of the sample.
        date: NaiveDate,
    },

    /// There are no ages, or the first age is missing (NaN). R: `VBGF` checks only the first
    /// age, `t[1]`, and stops with "Either length L or age t has to be provided to calculate
    /// the corresponding."; a missing age after the first gives a missing length.
    #[error("VBGF needs ages, and the first must not be missing (NaN)")]
    MissingFirstAge,

    /// `Linf` is missing (NaN). R: `VBGF` stops with "You have to provide either Linf or Winf.".
    #[error("Linf is missing (NaN)")]
    MissingLinf,

    /// A method of `M_empirical` lacks one of the inputs it needs. R: `M_empirical` stops with
    /// "`<method>` requires `<inputs>`" (TECHNICAL.md, "Errors", has R's exact messages).
    #[error("{method} requires {requires}")]
    MissingMortalityInput {
        /// The method, by its R name (`"Pauly_Linf"`).
        method: &'static str,
        /// The inputs it needs, by their R names.
        requires: &'static str,
    },

    /// `lfqFitCurves` cannot lay out the anchor times of the cohorts: R's
    /// `seq(floor(tmax - ncohort), floor(tmax), by = 1)` stops, for `ncohort = agemax +
    /// ceiling(diff(range(yeardec)))` (an infinite or NaN `agemax`, as from `K = 0`; a negative
    /// `agemax`; a tiny `K`).
    #[error("cannot lay out the anchor times of {ncohort} cohorts: {reason}")]
    InvalidCohortCount {
        /// `ncohort`: `agemax` plus the whole years the samples span.
        ncohort: f64,
        /// Which of `seq()`'s checks fails.
        reason: CohortSeqError,
    },

    /// The length-bin limits `lfqFitCurves` derives from the mid-lengths are missing or not
    /// sorted, as with a single length class. R: `findInterval` stops with "'vec' must be sorted
    /// non-decreasingly and not contain NAs".
    #[error(
        "the length-bin limits derived from the mid-lengths are missing or not sorted; lfqFitCurves needs at least two length classes"
    )]
    LengthBinsUnsorted,

    /// A CSV file could not be read.
    #[error("CSV line {line}: {message}")]
    Csv {
        /// Line of the file (1-based; 0 when unknown).
        line: u64,
        /// What is wrong.
        message: String,
    },

    /// The seed is -2^31, R's `NA_integer_`. R: `set.seed` stops with "supplied seed is not a
    /// valid integer".
    #[error("the seed {0} is R's missing integer (NA), not a valid seed")]
    InvalidSeed(i32),

    /// No values to sample from, but a sample was asked for, or more than R can sample from.
    /// R: `sample` stops with "invalid first argument" (`n = 0` with `size > 0`, `n > 4.5e15`,
    /// or more than 2^31 - 1 probabilities).
    #[error("cannot draw a sample of {size} from {n} values")]
    InvalidPopulationSize {
        /// The number of values to sample from.
        n: u64,
        /// The sample size.
        size: usize,
    },

    /// The sample size is more than R's integers hold (2^31 - 1), where R takes it as an
    /// integer. R: `sample` stops with "invalid 'size' argument".
    #[error("the sample size {size} is larger than 2^31 - 1")]
    InvalidSampleSize {
        /// The sample size.
        size: usize,
    },

    /// More values than there are, without replacement. R: `sample` stops with "cannot take a
    /// sample larger than the population when 'replace = FALSE'".
    #[error("cannot take a sample of {size} from {n} values without replacement")]
    SampleLargerThanPopulation {
        /// The number of values to sample from.
        n: u64,
        /// The sample size.
        size: usize,
    },

    /// A probability is NaN or infinite. R: `sample` stops with "NA in probability vector";
    /// Rcpp's `sample` with "Probabilities must be finite and non-negative!".
    #[error("probability {} is not finite", .index + 1)]
    NonFiniteProbability {
        /// Index of the probability (0-based).
        index: usize,
    },

    /// A probability is negative. R: `sample` stops with "negative probability"; Rcpp's
    /// `sample` with "Probabilities must be finite and non-negative!".
    #[error("probability {} is negative", .index + 1)]
    NegativeProbability {
        /// Index of the probability (0-based).
        index: usize,
    },

    /// No probability is positive. R: `sample` stops with "too few positive probabilities";
    /// Rcpp's `sample` with "Too few positive probabilities!".
    #[error("no probability is positive")]
    TooFewPositiveProbabilities,

    /// The columns of the measurements have different lengths.
    #[error(
        "the measurements have {lengths} lengths, {dates} dates and {frequencies} frequencies; they must be as many"
    )]
    MeasurementsMismatch {
        /// Number of lengths.
        lengths: usize,
        /// Number of dates.
        dates: usize,
        /// Number of frequencies (the number of lengths when there are none).
        frequencies: usize,
    },

    /// `bin_size` is not finite and positive, or so large that the largest length plus
    /// `bin_size` is infinite. R: `lfqCreate`'s `seq()` stops for 0 ("invalid '(to -
    /// from)/by'") and for most negative sizes ("wrong sign in 'by' argument").
    #[error("bin_size must be finite and positive, got {0}")]
    InvalidBinSize(f64),

    /// A frequency is negative or infinite.
    #[error(
        "the frequency of measurement {} is {value}; frequencies must be finite and non-negative, or missing",
        .index + 1
    )]
    InvalidFrequency {
        /// Index of the measurement (0-based).
        index: usize,
        /// The offending frequency.
        value: f64,
    },

    /// `Lmin` is not finite. R: `lfqCreate`'s `seq()` stops with "'from' must be a finite
    /// number".
    #[error("Lmin must be a finite number, got {0}")]
    InvalidLmin(f64),

    /// No measurement is left once missing and zero lengths and missing dates are dropped. R:
    /// `max()` of no lengths is -Inf (with a warning), and `lfqCreate`'s `seq()` stops with
    /// "'to' must be a finite number".
    #[error("no measurements left once missing and zero lengths and missing dates are dropped")]
    NoMeasurements,

    /// The largest length is infinite. R: `lfqCreate`'s `seq()` stops with "'to' must be a
    /// finite number".
    #[error("the largest length is {0}; lengths must be finite")]
    InfiniteLength(f64),

    /// `Lmin` is above the largest length plus `bin_size`. R: `lfqCreate`'s `seq()` stops with
    /// "wrong sign in 'by' argument".
    #[error("Lmin ({lmin}) is above the largest length plus bin_size ({to})")]
    LminAboveLengths {
        /// `Lmin`.
        lmin: f64,
        /// The largest length plus `bin_size`.
        to: f64,
    },

    /// `bin_size` makes too many length classes. R: `lfqCreate`'s `seq()` stops with "'by'
    /// argument is much too small" above 2147483647 classes; Rust allows at most
    /// 1000000 (TECHNICAL.md, "Input validation").
    #[error("bin_size {bin_size} makes {classes} length classes, more than the 1000000 allowed")]
    TooManyLengthClasses {
        /// `bin_size`.
        bin_size: f64,
        /// The number of classes it would make.
        classes: f64,
    },

    /// A sample has a length below `Lmin`. R: `lfqCreate` puts it in no length class, and
    /// `aggregate()` stops with "arguments must have same length".
    #[error("the sample of {date} has a length of {length}, below Lmin ({lmin})")]
    LengthBelowLmin {
        /// Date of the sample.
        date: NaiveDate,
        /// The smallest length of the sample.
        length: f64,
        /// `Lmin`.
        lmin: f64,
    },

    /// The plus group is not one of the mid-lengths (after R rounds it to 15 significant
    /// digits). R: `lfqCreate` stops with "argument of length 0", `lfqModify` with "`<pg>` is
    /// not an element of midLengths. ...".
    #[error("the plus group {0} is not one of the mid-lengths")]
    PlusGroupNotMidLength(f64),

    /// A setting of the genetic algorithm is out of range. R: `GA::ga` stops (TECHNICAL.md,
    /// "Errors", has R's messages); two of the checks are Rust's own.
    #[error("invalid setting of the genetic algorithm: {0}")]
    InvalidGaSetting(GaSettingError),

    /// Every fitness value of a generation of the genetic algorithm is missing (NaN), as for
    /// ELEFAN on data without positive peaks (`ASP = 0`). R goes on for at most one generation,
    /// then stops (`object@run` becomes NA) or returns no solution.
    #[error("every fitness value of generation {iter} is missing (NaN)")]
    NoFitness {
        /// The generation, from 1.
        iter: usize,
    },

    /// The interval or tolerance of R's `optimize` is not valid. R: `optimize` stops with the
    /// message given ("invalid 'xmin' value", "invalid 'xmax' value", "'xmin' not less than
    /// 'xmax'", "invalid 'tol' value"), checked in that order.
    #[error("optimize: {0}")]
    InvalidOptimizeInterval(&'static str),

    /// `ELEFAN`'s cross method cannot lay out the anchor times it looks the bin up in: R's
    /// `seq(floor(min(yeardec) - agemax), ceiling(max(yeardec)), by = 0.01)` stops (an infinite
    /// or NaN `agemax`, as from `K = 0`; a negative one, from a negative `K`; more than 2^31 - 1
    /// steps, from a tiny `K`).
    #[error(
        "the cross method cannot lay out its anchor times from {from} to {to} by 0.01: {reason}"
    )]
    InvalidCrossGrid {
        /// `floor(min(yeardec) - agemax)`.
        from: f64,
        /// `ceiling(max(yeardec))`.
        to: f64,
        /// Which of `seq()`'s checks fails.
        reason: CohortSeqError,
    },

    /// R's `seq(from, to, length.out)` stops: an end is not finite ([`crate::elefan::grid`]; on
    /// a log scale, an end of 0 or below has no finite log). R: "'from' must be a finite
    /// number" (or 'to').
    #[error("'{0}' must be a finite number")]
    SeqNotFinite(&'static str),

    /// `ELEFAN` got no `Linf` or no `K` value to score. R has no defined result.
    #[error("ELEFAN needs at least one Linf and one K value")]
    EmptyElefanGrid,

    /// No cell of `ELEFAN`'s score matrix has a score, as when the data has no positive peak
    /// (`ASP = 0`, so every score is 0/0). R: `max()` returns -Inf (with a warning), and
    /// `which(score_mat == Rn_max, arr.ind = TRUE)[1, ]` stops with "subscript out of bounds".
    #[error("no cell of the ELEFAN grid has a score (the data has no positive peak, ASP = 0)")]
    NoElefanScore,

    /// `lfqModify`'s `bin_size` (or `catchCurve`'s `binSize`) is narrower than the first length
    /// class. R: "The specified bin_size is smaller than the bin size in your data. This is not
    /// possible!" (`catchCurve`: "The specified binSize ...").
    #[error("bin_size {bin_size} is smaller than the width of the length classes ({width})")]
    BinSizeBelowClassWidth {
        /// `bin_size`.
        bin_size: f64,
        /// The width of the first length class, `midLengths[2] - midLengths[1]`.
        width: f64,
    },

    /// `lfqModify` (or `catchCurve`'s `binSize`) cannot re-bin a single length class, as it
    /// takes the width of the classes from the first two. R: `midLengths[2]` is NA, and R
    /// stops with "missing value where TRUE/FALSE needed".
    #[error("re-binning needs at least two length classes, to know their width")]
    SingleLengthClass,

    /// A mid-length is negative, so the new length classes of `lfqModify` or `catchCurve`'s
    /// `binSize`, which start at 0, cannot hold it. R: `seq()` stops with "wrong sign in 'by'
    /// argument"; or `lfqModify`'s `aggregate()` with "arguments must have same length", and
    /// `catchCurve`'s `rebinCatch` with "number of items to replace is not a multiple of
    /// replacement length" (unless every mid-length is negative: see TECHNICAL.md,
    /// "catchCurve").
    #[error("cannot re-bin the negative mid-length {0}; the new length classes start at 0")]
    NegativeMidLength(f64),

    /// A mid-length is missing (NaN) or infinite, so the length classes cannot be re-binned.
    /// R (`catchCurve`'s `rebinCatch`): `if(binSize < midLengths[2] - midLengths[1])` stops with
    /// "missing value where TRUE/FALSE needed" when one of the first two is missing, and
    /// `seq(0, max(midLengths) + binSize, ...)` with "'to' must be a finite number" otherwise.
    #[error("cannot re-bin the mid-length {0}; mid-lengths must be finite")]
    NonFiniteMidLength(f64),

    /// Two samples have the same date, which `lfqModify` cannot re-bin. R: `aggregate()` stops
    /// with "arguments must have same length".
    #[error("cannot re-bin two samples of the same date ({0})")]
    DuplicateSampleDate(NaiveDate),

    /// An earlier step of `lfqModify` left one sample or one length class, so R dropped the
    /// catch matrix to a vector (or would, as it subsets it), and the next step cannot handle
    /// that. R stops with "incorrect number of dimensions", or `colSums()` with "'x' must be an
    /// array of at least two dimensions".
    #[error(
        "lfqModify cannot {step}: the catch has one sample or one length class, which R drops to a vector"
    )]
    CatchIsVector {
        /// The step that fails.
        step: &'static str,
    },

    /// `lfqModify`'s aggregated counts are all zero or missing, and some are missing. R:
    /// `any(c_dat != 0)` is NA, and `lfqModify` stops with "missing value where TRUE/FALSE
    /// needed".
    #[error("the aggregated counts are all zero or missing, and some are missing")]
    AggregatedCountsMissing,

    /// `lfqModify`'s subsets leave no sample or no length class. R returns length-frequency
    /// data without samples or length classes, or stops in a later step.
    #[error("the subsets leave {n_lengths} length classes and {n_samples} samples")]
    EmptySelection {
        /// Number of length classes left.
        n_lengths: usize,
        /// Number of samples left.
        n_samples: usize,
    },

    /// `lfqModify`'s plus group with one length class and several samples. R adds the counts
    /// of the samples together, and returns one count with all the sampling dates.
    #[error(
        "a plus group needs a catch matrix, but one length class is left, with {n_samples} samples"
    )]
    PlusGroupAcrossSamples {
        /// Number of samples.
        n_samples: usize,
    },

    // ---- VBGF, age at length --------------------------------------------------------------
    /// `VBGF(param, L = L)` gets no lengths, or a missing (NaN) first length. R: "Either length
    /// L or age t has to be provided to calculate the corresponding." (only `L[1]` is checked).
    #[error("VBGF needs lengths, and the first must not be missing (NaN)")]
    MissingFirstLength,

    /// `C` or `D` is missing (NaN). R: `if (D == 1 & C == 0)` stops with "missing value where
    /// TRUE/FALSE needed".
    #[error("{0} is missing (NaN)")]
    MissingVbgfParameter(&'static str),

    /// The lookup table of ages for age at length, `seq(t0 - 1, tmax + 10, 0.001)`, cannot be
    /// laid out. R: `seq()` stops ("'from' must be a finite number", "wrong sign in 'by'
    /// argument", "'by' argument is much too small").
    #[error("cannot lay out VBGF's lookup table of ages from {from} to {to} by 0.001: {reason}")]
    InvalidLookupTable {
        /// `t0 - 1`.
        from: f64,
        /// `tmax + 10`.
        to: f64,
        /// Why not.
        reason: LookupTableError,
    },

    /// The lookup table of lengths has NaN or decreases, as for `D != 1` with ages before `t0`
    /// (R: `findInterval` stops with "'vec' must be sorted non-decreasingly and not contain
    /// NAs").
    #[error(
        "VBGF's lookup table of lengths is not sorted or has NaN (as with D != 1, for ages before t0), so the ages at length cannot be looked up"
    )]
    LookupTableUnsorted,

    /// A missing (NaN) length with `C > 1`. R's `which.min` finds no closest length and drops
    /// it, so the ages no longer line up with the lengths; Rust rejects it.
    #[error("length {} is missing (NaN); with C > 1, R loses its age", .index + 1)]
    MissingLengthNonMonotonic {
        /// 0-based index of the length.
        index: usize,
    },

    // ---- lm (catchCurve's regressions) ----------------------------------------------------
    /// A regression has no case without a missing value. R's `lm`: "0 (non-NA) cases".
    #[error("the regression has no points without a missing value")]
    RegressionNoCases,

    /// A regression has an infinite value. R's `lm`: "NA/NaN/Inf in 'x'" (or `'y'`).
    #[error("the regression has an infinite {variable}")]
    RegressionNotFinite {
        /// `"x"` or `"y"`.
        variable: &'static str,
    },

    // ---- catchCurve -----------------------------------------------------------------------
    /// `catch_columns` with a catch vector. R: "catch_columns selects columns of a catch
    /// matrix, but the catch is a vector ..." (`catchCurve`), "incorrect number of dimensions"
    /// (`VPA`).
    #[error("catch_columns selects columns of a catch matrix, but the catch is a vector")]
    CatchColumnsWithVector,

    /// A column of `catch_columns` is not in the catch matrix. R: "catch_columns has to
    /// contain column numbers of the catch matrix (between 1 and n)." (`catchCurve`);
    /// R's indexing, "subscript out of bounds" of a matrix or "undefined columns selected" of
    /// a data frame (`Z_BevertonHolt`, `powell_wetherall`, `VPA`).
    #[error("catch column {} is not in the catch matrix, which has {ncol} columns", .column + 1)]
    InvalidCatchColumn {
        /// The 0-based column.
        column: usize,
        /// The columns of the matrix.
        ncol: usize,
    },

    /// A catch matrix without `catch_columns`: R takes the catch curve with constant parameter
    /// system, and stops for length data ("The catch curve with constant time interval is not
    /// applicable to length-frequency data. Please provide a catch vector.").
    #[error(
        "a catch matrix needs catch_columns: the catch curve with constant time intervals does not apply to length-frequency data"
    )]
    CatchMatrixWithoutColumns,

    /// The catch and the length or age classes differ in length. R: "Age/length classes and
    /// catch vector do not have the same length!" (`catchCurve`); "Ages and catch do not have
    /// the same length!" (`Z_BevertonHolt`, `powell_wetherall`); "Age/length classes and
    /// catch do not have the same length!" or "Midlengths and catch do not have the same
    /// length!" (`VPA`).
    #[error("{classes} length or age classes, but {catch} catches")]
    CatchLengthMismatch {
        /// The number of length or age classes.
        classes: usize,
        /// The number of catches.
        catch: usize,
    },

    /// `binSize` with age composition data. R: "binSize requires length-frequency data
    /// (midLengths)."
    #[error("binSize re-bins length classes, and requires length-frequency data, not ages")]
    BinSizeWithAges,

    /// An age label is empty. R's `strsplit()` makes it `character(0)`, which `rbind()` drops,
    /// so the ages no longer line up with the catch; Rust rejects it.
    #[error("age class {} is empty", .index + 1)]
    EmptyAgeLabel {
        /// 0-based index of the age.
        index: usize,
    },

    /// The catch curve with constant parameter system, or `VPA`'s real cohort: the cohort on
    /// the catch matrix's diagonal is longer than the ages. R's `rep()`: "invalid 'times'
    /// argument".
    #[error(
        "the cohort on the catch matrix's diagonal has {cohort} catches, but there are {ages} ages"
    )]
    CohortLongerThanAges {
        /// The length of the diagonal.
        cohort: usize,
        /// The number of ages.
        ages: usize,
    },

    /// `Linf` or `K` is missing (NaN). R: "You need to assign values to Linf and K for the
    /// catch curve based on length-frequency data! ..."
    #[error("the catch curve of length-frequency data needs Linf and K, and one is missing (NaN)")]
    MissingGrowthParameters,

    /// A point of a regression line is not one of the points of the catch curve, or the first
    /// and last are the same. R: "reg_int has to contain the numbers of the first and last
    /// point used for the regression line (whole numbers between 1 and n, ...)".
    #[error(
        "regression line from point {} to {}: the points must differ and lie between 1 and {points}",
        .first + 1, .last + 1
    )]
    InvalidRegressionPoints {
        /// The first point, 0-based.
        first: usize,
        /// The last point, 0-based.
        last: usize,
        /// The points of the catch curve.
        points: usize,
    },

    /// No regression line given (an empty list). R: `cutterList[[1]]` stops with "subscript
    /// out of bounds".
    #[error("no regression line given")]
    NoRegressionLine,

    /// `auto` finds no last point: no point of the catch curve is above 0.2, or the highest is
    /// missing. R: `cutter[1]:cutter[2]` stops with "NA/NaN argument".
    #[error("auto finds no regression line: no point of the catch curve is above 0.2")]
    AutoRegressionFailed,

    /// The selection ogive of the cumulative catch curve. R: "It is not possible to estimate
    /// the selection ogive for the cumulative catch curve."
    #[error("the selection ogive cannot be estimated from the cumulative catch curve")]
    OgiveWithCumulative,

    /// The selection ogive's regression gets more `ln(1/S - 1)` values than ages: with several
    /// regression lines, R recycles their intercepts and Z over the points below the first.
    /// R's `lm`: "variable lengths differ (found for 't_ogive')".
    #[error("the selection ogive's regression has {y} values for {x} ages")]
    OgiveLengthsDiffer {
        /// The ages.
        x: usize,
        /// The values of `ln(1/Sobs - 1)`.
        y: usize,
    },

    /// The starting values and the bounds of an optimisation differ in length. R: `GenSA`
    /// stops with "Lower bounds vector size does not match with par size" (or the same for the
    /// upper bounds, or "Lower and upper bounds vector do not have the same length").
    #[error(
        "{n_par} starting values but {n_lower} lower and {n_upper} upper bounds; they must have the same length"
    )]
    BoundsLengthMismatch {
        /// Number of starting values.
        n_par: usize,
        /// Number of lower bounds.
        n_lower: usize,
        /// Number of upper bounds.
        n_upper: usize,
    },

    /// A lower bound is not below its upper bound, or one is NaN. R: `GenSA` stops with "Lower
    /// and upper bounds are not consistent (lower >= upper)".
    #[error(
        "lower and upper bounds are not consistent (lower >= upper): parameter {} has bounds {lower} and {upper}",
        .index + 1
    )]
    InconsistentBounds {
        /// Index of the parameter (0-based; for `ELEFAN_SA`: `Linf`, `K`, `t_anchor`, `C`, `ts`).
        index: usize,
        /// Its lower bound.
        lower: f64,
        /// Its upper bound.
        upper: f64,
    },

    /// A bound is infinite. R accepts it, and then wraps every proposal into an infinite range,
    /// which gives NaN parameters (TECHNICAL.md, "Input validation").
    #[error("parameter {} has an infinite bound ({lower}, {upper}); bounds must be finite", .index + 1)]
    InfiniteBound {
        /// Index of the parameter (0-based).
        index: usize,
        /// Its lower bound.
        lower: f64,
        /// Its upper bound.
        upper: f64,
    },

    /// A starting value is NaN or infinite. R: `GenSA` stops with "par contains NA, NAN or Inf".
    #[error("the starting value of parameter {} is {value}; it must be finite", .index + 1)]
    NonFiniteStart {
        /// Index of the parameter (0-based).
        index: usize,
        /// The starting value.
        value: f64,
    },

    /// A time limit was set, but no clock was given, and this platform has none (wasm32
    /// without an operating system): pass a clock, or no time limit.
    #[error(
        "a time limit needs a clock, and this platform has none; pass a clock or no time limit"
    )]
    ClockRequired,
    /// `lfqResample` with one length class: its bins need the width of the classes. R: the
    /// breaks are `NA` and `hist()` stops with "invalid number of 'breaks'" (or, for a
    /// mid-length of 2 or more, `sample()` takes it as `1:midLength` and stops with "incorrect
    /// number of probabilities").
    #[error("resampling needs at least two length classes, to know their width")]
    ResampleSingleLengthClass,

    /// `lfqResample`'s number of fish to draw for a sample, `round(sampSize)` or the rounded
    /// sum of its counts, is missing (a missing count), negative or above 2^31 - 1. R:
    /// `sample()` stops with "invalid 'size' argument".
    #[error("sample {}: cannot draw {size} fish (a whole number from 0 to 2^31 - 1 is needed)", .sample + 1)]
    ResampleSize {
        /// The sample (0-based).
        sample: usize,
        /// The number before rounding: `sampSize`, or the sum of the sample's counts.
        size: f64,
    },

    /// `lfqResample`'s bin limits give more bins than length classes: the upper limit of a
    /// class and the lower limit of the next, equal in exact arithmetic, differ in the last
    /// bit, and `unique()` keeps both. R stops with "number of items to replace is not a
    /// multiple of replacement length".
    #[error(
        "the bin limits of the {n_lengths} length classes make {n_bins} bins, so the resampled counts do not fit them"
    )]
    ResampleBins {
        /// Number of bins `hist()` counts in.
        n_bins: usize,
        /// Number of length classes.
        n_lengths: usize,
    },

    /// A bootstrap seed, `seed + x` for resample `x`, is above R's largest integer (2^31 - 1).
    /// R: `set.seed` stops with "supplied seed is not a valid integer".
    #[error("the seed {0} of a resample is above 2^31 - 1, R's largest integer")]
    SeedOutOfRange(i64),

    /// `ELEFAN_GA_boot` or `ELEFAN_SA_boot` with `nresamp = 0`. R fits nothing and stops in
    /// `bootSummary` with "undefined columns selected".
    #[error("nresamp must be at least 1")]
    NoResamples,

    /// R's `optim()` stops, with R's message: a value or a central difference that is not
    /// finite, a point that is not finite, or settings of the wrong length.
    #[error("optim: {0}")]
    OptimStopped(String),

    /// `bootSummary`'s `CI` is not a percentage. R computes the quantiles at `(100 - CI) / 2 /
    /// 100` and `(100 - CI) / 100`, and stops in `quantile()` ("'probs' outside \[0,1\]") for a
    /// `CI` above 100, and, when the kernel density can be estimated, below 0.
    #[error("CI must be between 0 and 100, got {0}")]
    InvalidCi(f64),

    /// `catchCurve` with `boot`: `yearSel` selects no sample of the resampled data. R:
    /// `bootLfq` stops with "The selected year(s) ... are not in the lfq data!".
    #[error("the selected year(s) {0:?} are not in the lfq data")]
    YearsNotInData(Vec<i32>),

    /// `catchCurve` with `boot`: the data of a resample, summed per year, spans several years,
    /// and neither `yearSel` picks one nor `yearCombine` sums them. R: `bootLfq` stops with
    /// "The lfq data spans several years, please subset for one year (yearSel) at a time or
    /// use yearCombine = TRUE!".
    #[error(
        "the lfq data spans several years: select one with yearSel, or sum them with yearCombine"
    )]
    SeveralYears,

    /// `lfqModify(vectorise_catch = TRUE)` on a catch that is not a matrix: with `bin_size`,
    /// the re-binned catch of a single sample (or of a single length class) drops to a vector.
    /// R: "Catch is not of class matrix. To vectorise catch, it has to be a matrix."
    #[error(
        "the catch is not a matrix (one sample or one length class after re-binning), so it cannot be summed per year"
    )]
    VectoriseCatchNotMatrix,

    /// `boot$bootRaw` lacks columns a function needs: TropFishR's `checkBoot`
    /// (`R/lfqBoot_internal.R`), with R's message, naming the missing columns in the order
    /// asked for.
    #[error(
        "The boot object requires the column(s) {} (in boot$bootRaw). Please run the corresponding step of the assessment first.",
        .0.join(", ")
    )]
    BootMissingColumns(Vec<String>),

    /// The columns of `boot$bootRaw` have different lengths. Rust only: R's `bootRaw` is a
    /// data frame, whose columns have one row per resample.
    #[error("boot$bootRaw's column {column} has {got} values, but its first column has {rows}")]
    BootRawColumnLength {
        /// The column.
        column: String,
        /// The length of the first column: the number of resamples.
        rows: usize,
        /// The length of this column.
        got: usize,
    },

    /// `MstochThen` without `seed`, and `boot$seed` has another number of seeds than there are
    /// resamples. R's message.
    #[error("The boot object has to contain one seed per resample (boot$seed).")]
    BootSeedCount {
        /// The number of resamples (rows of `boot$bootRaw`).
        resamples: usize,
        /// The number of seeds.
        seeds: usize,
    },

    /// `catchCurve` with `boot` and `natMort`: the natural mortality has another number of
    /// values than there are resamples. Rust only: in R, `natMort` names a column of the
    /// resamples' table.
    #[error("natMort has {got} values, but there are {resamples} resamples")]
    NatMortLength {
        /// The number of resamples.
        resamples: usize,
        /// The number of natural mortality values.
        got: usize,
    },

    /// `ccAutoRegInt(robustReg = TRUE)` with no finite point above 0.2: `which.max()` of
    /// nothing makes `if()`'s condition NA. R stops with "missing value where TRUE/FALSE
    /// needed".
    #[error("robustReg needs a point of the catch curve above 0.2")]
    RobustRegressionNoPoints,

    /// `select_ogive` with a `selecType` it does not know. R stops with "`<type>` not
    /// recognised, possible curve types are "knife_edge", "trawl_ogive", "lognormal" and
    /// "normal_fixed"".
    #[error(
        "{0} not recognised, possible curve types are \"knife_edge\", \"trawl_ogive\", \"lognormal\" and \"normal_fixed\""
    )]
    UnknownSelectionCurve(String),

    /// `select_ogive` with a parameter of its curve missing from `s_list`. R computes with
    /// `NULL` and returns an empty selection (all zeros for `"knife_edge"`); Rust rejects it
    /// (TECHNICAL.md, "Input validation").
    #[error("the {curve} selection curve needs {parameter} in s_list")]
    MissingSelectivityParameter {
        /// The curve, by its R name (`"trawl_ogive"`).
        curve: &'static str,
        /// The parameters it lacks, by their R names (`"L75"`, `"L50 or Lc"`).
        parameter: &'static str,
    },

    // ---- select ---------------------------------------------------------------------------
    /// `select` without `param$midLengths`. R: "The method requires midpoints of length
    /// classes (midLengths)."
    #[error("The method requires midpoints of length classes (midLengths).")]
    SelectMissingMidLengths,

    /// `select` without `param$type`. R: "Please indicate if a gillnet or trawl selectivity
    /// experiment was peroformed (see 'param$type')."
    #[error(
        "Please indicate if a gillnet or trawl selectivity experiment was performed (see 'param$type')."
    )]
    SelectMissingType,

    /// `select` with a `type` other than `"gillnet"` and `"trawl_net"` (case-sensitive).
    /// Neither branch runs, and R's `c(res, res2)` stops: "object 'res2' not found".
    #[error("select's type must be \"gillnet\" or \"trawl_net\", got \"{0}\"")]
    UnknownSelectType(String),

    /// `select`'s `CatchPerNet_mat` with fewer than two columns. R's `CatchPerNet_mat[,2]`:
    /// "subscript out of bounds".
    #[error("CatchPerNet_mat needs a column per net, two, got {columns}")]
    SelectTooFewNets {
        /// The columns of the catch matrix.
        columns: usize,
    },

    /// `select` with as many length classes as rows of `CatchPerNet_mat`. R's `lm()`:
    /// "variable lengths differ (found for 'classes.num')".
    #[error("{classes} length classes and {rows} rows of CatchPerNet_mat; they must be as many")]
    SelectLengthsDiffer {
        /// The length classes.
        classes: usize,
        /// The rows of the catch matrix.
        rows: usize,
    },

    /// `select` without `param$meshSizes` (or with none). R computes with `NULL` and returns
    /// results of length 0; Rust rejects it (TECHNICAL.md, "Input validation").
    #[error("select needs the mesh sizes (meshSizes)")]
    SelectNoMeshSizes,

    /// `Z_BevertonHolt` with a catch matrix and no `catch_columns`. R: "Please provide numbers
    /// indicating which column of the catch matrix should be analysed!" `powell_wetherall`
    /// with a catch matrix of several columns, or a data frame of more columns than rows, and
    /// no `catch_columns`: R keeps it whole, which gives more means than mid-lengths, and stops
    /// in the plot with "'x' and 'y' lengths differ".
    #[error(
        "Please provide numbers indicating which column of the catch matrix should be analysed!"
    )]
    CatchColumnsRequired,

    /// No class to start the mean from: `Lprime_tprime` (or `tprime`) is NA, or no class has a
    /// value (`which.min()` of NAs is `integer(0)`). R stops indexing from it with "argument of
    /// length 0".
    #[error("no length or age class is nearest to Lprime_tprime {0}")]
    NoPrimeClass(f64),

    // ---- Z_CPUE ---------------------------------------------------------------------------
    /// `Z_CPUE` with a `method` its `switch()` does not know (the names are case-sensitive).
    /// R returns `NULL`; Rust rejects it (TECHNICAL.md, "Differences between Rust and R").
    #[error("Z_CPUE's method must be \"standard\", \"Heincke\" or \"RobsonChapman\", got \"{0}\"")]
    UnknownZCpueMethod(String),

    /// `Z_CPUE` with fewer than two age groups: one age (the standard method), or one CPUE
    /// (Heincke's and Robson and Chapman's, after `omit_age1`). `2:length(...)` counts down,
    /// and R stops ("attempt to select less than one element", the standard method) or gives
    /// NA; Rust rejects it (TECHNICAL.md, "Differences between Rust and R").
    #[error(
        "Z_CPUE needs at least two age groups, got {groups}{}",
        if *.omit_age1 { " once omit_age1 drops the first" } else { "" }
    )]
    TooFewCpueAgeGroups {
        /// The age groups (CPUE values) left.
        groups: usize,
        /// Whether `omit_age1` dropped the first.
        omit_age1: bool,
    },

    /// `Z_CPUE`'s standard method with cohorts, ages and CPUE of different lengths. R stops
    /// when the cohorts and the ages differ ("replacement has ... rows, data has ...") and
    /// reads NA past the end of a shorter CPUE; Rust rejects both (TECHNICAL.md, "Differences
    /// between Rust and R").
    #[error("{cohort} cohorts, {ages} ages and {cpue} CPUE values; they must be as many")]
    CpueLengthMismatch {
        /// The cohort labels.
        cohort: usize,
        /// The ages.
        ages: usize,
        /// The CPUE values.
        cpue: usize,
    },

    // ---- prod_mod -------------------------------------------------------------------------
    /// `prod_mod` with `f` and `CPUE` of different lengths, or `Y` and the one given. R's
    /// `lm()` stops ("variable lengths differ") when `f` and `CPUE` differ, but recycles `Y` in
    /// `Y/f` or `Y/CPUE` (with a warning when the lengths are not multiples), which can still
    /// give a result when `Y` has length 1; Rust rejects every case (TECHNICAL.md,
    /// "Differences between Rust and R").
    #[error("prod_mod's Y ({y}), f ({f}) and CPUE ({cpue}) values must be as many")]
    ProdModLengthsDiffer {
        /// The yields.
        y: usize,
        /// The efforts given (0 when not given).
        f: usize,
        /// The CPUE values given (0 when not given).
        cpue: usize,
    },

    // ---- recruitment ----------------------------------------------------------------------
    /// `recruitment` without what `ti` is computed from: `param$Linf` or `param$K` missing (R's
    /// `NULL`), no length class or no sampling time. R's `ti[,i] <- ...` of a vector of length
    /// 0 stops: "replacement has length zero".
    #[error("recruitment needs {what}")]
    RecruitmentEmpty {
        /// What is missing: `"Linf"`, `"K"`, `"the mid-lengths"` or `"tsample"`.
        what: &'static str,
    },

    /// `recruitment`'s `catch_column` of more than one column, or none. R's
    /// `if(is.na(catch_column))` stops: "the condition has length > 1" ("argument is of length
    /// zero" for none).
    #[error("recruitment's catch_column must be one column, got {given}")]
    RecruitmentCatchColumns {
        /// The columns given.
        given: usize,
    },

    /// `recruitment` with as many catches as the longer of the length classes and (one catch
    /// set) the sampling times, or a multiple of it. R's `ti[,i] <- ...` stops: "number of
    /// items to replace is not a multiple of replacement length".
    #[error(
        "recruitment: {catches} catches per set, {classes} length classes and {tsample} sampling times; the catches must be a multiple of the longer of the other two"
    )]
    RecruitmentLengthsDiffer {
        /// The catches of each set (rows of the catch).
        catches: usize,
        /// The length classes.
        classes: usize,
        /// The sampling times of the set (all of `tsample` for one set, else 1).
        tsample: usize,
    },

    /// A catch set of `recruitment` with no length in any month: every `ti` NaN (every length
    /// at or above `Linf`, or the set's sampling time missing). `aggregate()` gives no row, its
    /// `numbers` column a list, and R stops later: "dim(X) must have a positive length" or
    /// "incorrect number of subscripts on matrix".
    #[error("recruitment: no length of catch set {} has a month (every ti is missing)", .set + 1)]
    RecruitmentNoMonths {
        /// The 0-based catch set.
        set: usize,
    },

    /// `powell_wetherall`'s regression line has an intercept or a slope that is not finite
    /// (one point: the slope R reads by position is the intercept's NaN standard error). R's
    /// `abline()` stops with "'a' and 'b' must be finite".
    #[error("the regression line (intercept {intercept}, slope {slope}) is not finite")]
    LineNotFinite {
        /// `summary(lm)$coefficients[1]`.
        intercept: f64,
        /// `summary(lm)$coefficients[2]`.
        slope: f64,
    },

    // ---- VPA ------------------------------------------------------------------------------
    /// Neither `terminalF` nor `terminalE`. R's `checkTerminal`: "Please provide either the
    /// terminal exploitation rate (terminalE) or the terminal fishing mortality rate
    /// (terminalF)!"
    #[error(
        "VPA needs the terminal fishing mortality (terminalF) or exploitation rate (terminalE)"
    )]
    VpaNoTerminal,

    /// `terminalF <= 0`. R: "'terminalF' has to be > 0."
    #[error("terminalF has to be > 0")]
    VpaTerminalFNotPositive,

    /// `terminalE` outside `(0, 1)`. R: "'terminalE' has to be > 0 and < 1."
    #[error("terminalE has to be > 0 and < 1")]
    VpaTerminalEOutOfRange,

    /// An infinite `terminalF` or `terminalE`. R: "'terminalF' has to be a finite number."
    #[error("{name} has to be a finite number")]
    VpaTerminalNotFinite {
        /// `"terminalF"` or `"terminalE"`.
        name: &'static str,
    },

    /// No `a` or `b`. R: "VPA requires information about the length-weight relationship.
    /// Please provide 'a' and 'b' estimates in res."
    #[error("VPA needs the length-weight relationship's a and b")]
    VpaMissingLengthWeight,

    /// No `M`. R: "Please provide a natural mortality estimate 'M' in res."
    #[error("VPA needs the natural mortality M")]
    VpaMissingM,

    /// A catch in weight for age data. R: "The age-based VPA/CA is not applicable to catch in
    /// weight. ..."
    #[error("the age-based VPA and cohort analysis need the catch in numbers, not in weight")]
    VpaCatchInWeightForAges,

    /// A `catch_unit` VPA does not know. R: "\<unit\> not known. Please use either NA, '000, or
    /// '000000 for catch in numbers." (age data), or "... either 'tons' or 'kg' for catch in
    /// weight or NA, ..." (length data).
    #[error("catch_unit {unit} is not known")]
    UnknownCatchUnit {
        /// The unit given.
        unit: String,
        /// Age data (R's first message) or length data (its second).
        ages: bool,
    },

    /// A length catch matrix without `catch_columns`. R: "The length-based Cohort analysis is
    /// not applicable to length frequency data. Please provide catch as vector or use the
    /// argument 'catch_columns'."
    #[error("the length-based VPA needs a catch vector, or catch_columns for a catch matrix")]
    VpaCatchMatrixWithoutColumns,

    /// No `Linf` for length data. R stops at the plus group, "replacement has length zero", or
    /// without one at `if (upperLength[n] > Linf)`, "argument is of length zero".
    #[error("the length-based VPA needs Linf")]
    VpaMissingLinf {
        /// Where R stops: at the plus group's upper length, or at the comparison.
        plus_group: bool,
    },

    /// No `K` for length data. R computes NA from an empty `K`; Rust rejects it.
    #[error("the length-based VPA needs K")]
    VpaMissingK,

    /// No catch: `lastLengthClass` is `-Inf`, and R's `(lastLengthClass - 1):1` stops with
    /// "result would be too long a vector".
    #[error("VPA needs a catch in at least one class")]
    VpaNoCatch,

    /// The VPA of a single class: R's loop `0:1` takes index 0, whose empty values stop
    /// `optimise()` ("invalid function value in 'optimize'") or the old algorithm's `if()`
    /// ("argument is of length zero").
    #[error("the VPA needs more than one class with a catch")]
    VpaOneClass {
        /// The new algorithm (`optimise()`), or the old one.
        optimise: bool,
    },

    /// A missing value where R's `if()` tests one: the old algorithm's `LHS - RHS < 0` (a
    /// missing catch, or `M = 0` at `F = 0`), or the upper limit of the last length class
    /// against `Linf` (one class without plus group). R: "missing value where TRUE/FALSE
    /// needed".
    #[error("a missing value where VPA needs TRUE or FALSE")]
    VpaMissingCondition,

    /// `landings` for age data. R: "'landings' is only available for the length-based
    /// VPA/CA."
    #[error("landings are only available for the length-based VPA and cohort analysis")]
    VpaLandingsForAges,

    /// `landings` with a `catch_unit`. R: "With 'landings', the catch is raised to numbers of
    /// fish: please leave catch_unit = NA."
    #[error("with landings, the catch is raised to numbers of fish: leave catch_unit unset")]
    VpaLandingsWithCatchUnit,

    // ---- lfqRaise -------------------------------------------------------------------------
    /// `by` (or `raiseBy`) is neither `"sample"` nor `"year"`
    /// ([`RaiseBy`](crate::vpa::RaiseBy)'s `FromStr`). R's `match.arg` stops.
    #[error("by must be \"sample\" or \"year\", got \"{0}\"")]
    UnknownRaiseBy(String),

    /// A catch with another number of rows than length classes. R: "The number of rows of the
    /// catch matrix does not match the number of length classes."
    #[error("the catch has {rows} rows, but there are {n_lengths} length classes")]
    RaiseRowsMismatch {
        /// Rows of the catch (its length for a vector).
        rows: usize,
        /// Number of mid-lengths.
        n_lengths: usize,
    },

    /// `by = "year"` without one date per sample. R: "by = 'year' requires the dates of the
    /// samples (lfq$dates)."
    #[error("raising by year needs the date of every sample")]
    RaiseByYearWithoutDates,

    /// `landings` or `sampleWeight` without one value per sample (or year). R: "'landings' has
    /// to have one value per sample (2), but has 1."
    #[error("{name} has to have one value per {by} ({groups}), but has {len}")]
    RaiseWrongLength {
        /// `"landings"` or `"sampleWeight"`.
        name: &'static str,
        /// What gets one value.
        by: crate::vpa::RaiseBy,
        /// Number of samples or years.
        groups: usize,
        /// Number of values given.
        len: usize,
    },

    /// Named `landings` or `sampleWeight`, by year, whose names miss a year. R: "The names of
    /// 'landings' do not match the years of the lfq data (2020, 2021)."
    #[error("the names of {name} do not match the years of the data ({})", .years.join(", "))]
    RaiseNamesNotYears {
        /// `"landings"` or `"sampleWeight"`.
        name: &'static str,
        /// The years of the data, sorted.
        years: Vec<String>,
    },

    /// A missing, infinite or negative `landings` or `sampleWeight`. R: "'landings' has to be
    /// finite and >= 0."
    #[error("{name} has to be finite and >= 0")]
    RaiseNotFinite {
        /// `"landings"` or `"sampleWeight"`.
        name: &'static str,
    },

    /// No `sampleWeight` and no `a` or `b`. R: "Please provide the sample weight
    /// (sampleWeight) or the parameters of the length-weight relationship (a and b)."
    #[error("raising needs the sample weight or the length-weight relationship's a and b")]
    RaiseMissingLengthWeight,

    /// Samples (or years) with no weight but positive landings. R: "The following samples
    /// have no fish (or weight) but positive landings and cannot be raised: 2021-06-01."
    #[error(
        "these samples have no fish (or weight) but positive landings and cannot be raised: {}",
        .groups.join(", ")
    )]
    RaiseNoFish {
        /// The samples' (or years') names, as in the raising table.
        groups: Vec<String>,
    },

    // ---- VPA with boot ----------------------------------------------------------------------
    /// `bootLfq`: `catch_corFac` has neither one value nor one per sample (of the selected
    /// years). R: "catch_corFac has to be a single value or one value per sample."
    #[error(
        "catch_corFac has to be a single value or one value per sample ({samples}), but has {got}"
    )]
    CatchCorFacLength {
        /// The number of samples (of the selected years).
        samples: usize,
        /// The number of factors given.
        got: usize,
    },

    /// `VPA` with `boot`: the fishing mortality has another number of values than there are
    /// resamples. Rust only: in R, `FM` is a column of the resamples' table.
    #[error("FM has {got} values, but there are {resamples} resamples")]
    BootFmLength {
        /// The number of resamples.
        resamples: usize,
        /// The number of fishing mortality values.
        got: usize,
    },

    /// `VPA` with `boot`: the resample (0-based) has no `Linf` (NA), or its data a single
    /// length class, whose upper limit is NA: `if(growth$Linf < max(upperLength))` has no
    /// condition. R stops with "missing value where TRUE/FALSE needed".
    #[error(
        "the plus group of resample {} needs its Linf and at least two length classes",
        .resample + 1
    )]
    VpaBootPlusGroup {
        /// The resample, 0-based.
        resample: usize,
    },

    // ---- predict_mod (ypr) -------------------------------------------------------------------
    /// `LW_unit` is neither `"kg"` nor `"g"` ([`LwUnit`](crate::vpa::LwUnit)'s `FromStr`). R:
    /// `match.arg` stops with "'arg' should be one of “kg”, “g”" (`lwUnitA`, `R/VPA.R`).
    #[error("LW_unit must be \"kg\" or \"g\", got \"{0}\"")]
    UnknownLwUnit(String),

    /// `predict_mod(type = "ypr")` with `FM_relative = TRUE`. R: "ypr does not work with
    /// relative changes in FM, please provide absolute values.".
    #[error("ypr does not work with relative changes in FM, please provide absolute values.")]
    YprRelativeFishingMortality,

    /// `predict_mod(type = "ypr")` without `tr` and `Lr`. R: "Either the age or the length at
    /// recruitment (tr or Lr) has to be provided in param!".
    #[error("Either the age or the length at recruitment (tr or Lr) has to be provided in param!")]
    MissingRecruitment,

    /// `predict_mod(type = "ypr")` with no age at first capture for a run: no `tc`, `Lc`,
    /// `tc_change` or `Lc_change` (or `Lc` without `Linf`, which leaves `tc` unknown) for
    /// knife-edge selection. R computes with `NULL` and stops building the run's data frame
    /// ("replacement has 0 rows").
    #[error("run {}: no age at first capture (tc, or Lc with Linf)", .run + 1)]
    MissingFirstCapture {
        /// The 0-based run (Lc or tc value).
        run: usize,
    },

    /// `predict_mod(type = "ypr")` lacks a parameter it needs for part of its result. R
    /// computes with `NULL` and stops (`seq()`, `ifelse()` or `data.frame()` of a vector of
    /// length 0), or, for the selection ogive without `Linf` but with `Winf`, takes the
    /// lengths for weights (TECHNICAL.md, "Input validation").
    #[error("{needed_for} cannot be computed without {parameter}")]
    YprMissingParameter {
        /// The parameters, by their R names (`"Linf"`, `"Winf and tr"`).
        parameter: &'static str,
        /// What needs them.
        needed_for: &'static str,
    },

    /// `ypr_sel` with fewer than 3 length classes. R stops ("replacement has length zero").
    #[error("ypr_sel needs at least 3 length classes, got {0}")]
    TooFewLengthClasses(usize),

    /// `predict_mod(type = "ypr")`'s length classes for the selection ogive, `seq(Lmin, Linf *
    /// 0.98, Lincr)`, cannot be laid out: `Lmin`, `Linf` or `Lincr` not finite, `Lincr` not
    /// positive, `Lmin` above `Linf * 0.98`, or too many classes. R: `seq()` stops.
    #[error("no length classes from Lmin = {lmin} to Linf * 0.98 = {to} by Lincr = {lincr}")]
    InvalidOgiveLengths {
        /// `Lmin`.
        lmin: f64,
        /// `Linf * 0.98`.
        to: f64,
        /// `Lincr`.
        lincr: f64,
    },

    /// `predict_mod(type = "ypr")` cannot find a reference point of a run: every yield per
    /// recruit (`Fmax`), every derivative up to `Fmax` (`F01`) or every biomass percentage
    /// (`F05`) is missing (NaN), as when `FM_change` is empty or NA (a single `E_change` is
    /// not used). R stops ("argument of length 0", "arguments imply differing number of rows",
    /// "replacement has 0 rows"). The Thompson and Bell grid returns it too, when every yield
    /// of a length at first capture is NaN (`Fmax`).
    #[error("run {}: {point} cannot be found, its values are all missing", .run + 1)]
    YprNoReferencePoint {
        /// The 0-based run.
        run: usize,
        /// `"Fmax"`, `"F01"` or `"F05"`.
        point: &'static str,
    },

    // ---- smooth.spline (R's stats) ---------------------------------------------------------
    /// `smooth.spline()` with `x` and `y` of different lengths. R (`xy.coords`): "'x' and 'y'
    /// lengths differ".
    #[error("'x' and 'y' lengths differ ({x} and {y})")]
    SmoothSplineLengthsDiffer {
        /// The number of `x` values.
        x: usize,
        /// The number of `y` values.
        y: usize,
    },

    /// `smooth.spline()` with an `x` or `y` that is NA, NaN or infinite. R: "missing or
    /// infinite values in inputs are not allowed".
    #[error("missing or infinite values in inputs are not allowed")]
    SmoothSplineNotFinite,

    /// `smooth.spline()`'s tolerance for ties, `1e-6 * IQR(x)`, is not positive and finite: no
    /// `x`, one `x`, or `x` whose quartiles are equal (constant `x`, among others). R: "'tol'
    /// must be strictly positive and finite". R checks this before it counts the unique `x`.
    #[error("'tol' must be strictly positive and finite, got {tol}")]
    SmoothSplineTolNotPositive {
        /// `1e-6 * IQR(x)`.
        tol: f64,
    },

    /// `smooth.spline()` with fewer than four `x` that differ by more than the tolerance. R:
    /// "need at least four unique 'x' values".
    #[error("need at least four unique 'x' values, got {unique}")]
    SmoothSplineTooFewUniqueX {
        /// The number of unique `x`.
        unique: usize,
    },

    /// `smooth.spline()` would hand its Fortran a value that is not finite: the scaled `x`
    /// (argument 3; the range of `x` overflows), the mean `y` of the unique `x` (argument 4),
    /// their weighted sum of squares (argument 6; a `y * y` overflows) or `spar` (argument
    /// 15). R: "NA/NaN/Inf in foreign function call (arg N)".
    #[error("NA/NaN/Inf in foreign function call (arg {arg}): {what} is not finite")]
    SmoothSplineArgumentNotFinite {
        /// What is not finite, by its R name (`"xbar"`, `"ybar"`, `"yssw"`, `"spar"`).
        what: &'static str,
        /// The number of the argument in R's `.Fortran(C_rbart, ...)` call.
        arg: u8,
    },

    /// `smooth.spline()` with a `spar` so large that the leverages are NaN (`lambda` is
    /// infinite). R: "NA lev[]; probably smoothing parameter 'spar' way too large!".
    #[error("NA lev[]; probably smoothing parameter 'spar' way too large! (spar = {spar})")]
    SmoothSplineLeveragesMissing {
        /// `spar`.
        spar: f64,
    },

    /// `smooth.spline()` with a `spar` below 0.5 for which the penalised matrix is not
    /// positive definite (LINPACK's `dpbfa` fails). R: "smoothing parameter value too small".
    /// With a `spar` of 0.5 or more R warns instead and sets `df` to 1
    /// ([`SmoothSpline::ier`](crate::rstats::SmoothSpline)).
    #[error("smoothing parameter value too small (spar = {spar})")]
    SmoothSplineSparTooSmall {
        /// `spar`.
        spar: f64,
    },

    /// `predict()` of a smoothing spline at an `x` that is NA or NaN. R stops: "vector size
    /// cannot be NA" when another `x` lies inside the range of the data, "missing value where
    /// TRUE/FALSE needed" otherwise.
    #[error("x[{}] is missing: a smoothing spline cannot be predicted there", .index + 1)]
    SmoothSplinePredictMissing {
        /// The 0-based index of the first missing `x`.
        index: usize,
    },

    /// `predict()` of a smoothing spline outside the range of the data, where the ends of
    /// that range, scaled as R scales them (`(x - min) / range`), do not fall on 0 and 1. R's
    /// `predict.smooth.spline.fit` would then call itself without end. No input is known to
    /// reach this (TECHNICAL.md, "Differences between Rust and R").
    #[error("the ends of the smoothing spline's range do not scale to 0 and 1")]
    SmoothSplineEndOutsideRange,

    /// `stock_sim` with fewer than two age or length classes. R's `for(x1 in 2:length(N))`
    /// runs backwards to `N[0]` and stops ("replacement has length zero").
    #[error("stock_sim needs at least 2 age or length classes, got {0}")]
    StockSimTooFewClasses(usize),

    /// `stock_sim` with neither `M` nor `Z` in `param` (`param$par`'s are not read). R
    /// computes with `NULL` and stops ("invalid argument to unary operator" for age data,
    /// "replacement has length zero" for length data).
    #[error("stock_sim needs the natural mortality M or the total mortality Z in param")]
    StockSimMissingMortality,

    /// `stock_sim` without `FM` in `param`. For length data R stops ("replacement has length
    /// zero"); for age data it returns NA numbers and totals of 0, which Rust rejects.
    #[error("stock_sim needs the fishing mortality FM of each class in param")]
    StockSimMissingFm,

    /// A vector of `stock_sim`'s `param` (`FM`, `Z`, `M`, `meanWeight`, `meanValue`) has
    /// another number of values than there are classes (`M` may also have one). R recycles
    /// it or reads NA past its end, so the stock is NA from the second or third class on;
    /// Rust rejects it.
    #[error("{name} has {len} values, but there are {classes} age or length classes")]
    StockSimLengthMismatch {
        /// The element, by its R name.
        name: &'static str,
        /// Its number of values.
        len: usize,
        /// The number of age or length classes.
        classes: usize,
    },

    /// `stock_sim`'s `plus_group` is the first age or beyond the last. R stops ("incorrect
    /// number of dimensions" for the first, whose one row is a vector; "subscript out of
    /// bounds" beyond the last).
    #[error(
        "plus_group has to be an age class after the first (2 to {classes}), got {}",
        .plus_group + 1
    )]
    StockSimPlusGroup {
        /// The 0-based age class.
        plus_group: usize,
        /// The number of age classes.
        classes: usize,
    },

    /// `stock_sim` with a plus group but without `meanWeight` or `meanValue`: the yield,
    /// biomass or value is `numeric(0)`, `cbind()` drops it, and R stops assigning the plus
    /// group's ("subscript out of bounds").
    #[error("a plus group needs {name} in param")]
    StockSimPlusGroupMissing {
        /// `"meanWeight"` or `"meanValue"`.
        name: &'static str,
    },

    /// An `age_unit` other than `"year"` and `"month"`. R takes anything but `"month"` as
    /// years; Rust rejects it.
    #[error("unknown age_unit '{0}': use \"year\" or \"month\"")]
    UnknownAgeUnit(String),

    /// `predict_mod(type = "ThompBell")` with neither `M` nor `Z`, in `param$par` or `param`.
    /// R: "Either M or Z has to be provided (in 'param$par' or 'param')!".
    #[error("Either M or Z has to be provided (in 'param$par' or 'param')!")]
    ThompBellMissingMortality,

    /// `predict_mod(type = "ThompBell")` with `Lc_change` or `tc_change` has the lengths at
    /// first capture without their ages, or the ages without their lengths: `Linf` (and `K`)
    /// to convert one into the other is missing, and only one of `Lc_change` and `tc_change`
    /// (or `Lc` and `tc`) is given. R stops in an `if()` of `NULL` ("argument is of length
    /// zero"): in `select_ogive` without the lengths, after the simulations without the ages.
    #[error(
        "the Thompson and Bell model with Lc_change or tc_change needs both the lengths and the ages at first capture: give Linf and K to convert one into the other, or both"
    )]
    ThompBellMissingFirstCapture,

    /// `predict_mod(type = "ThompBell")` with `Lc_change` or `tc_change` on age data.
    /// `stock_sim`'s totals have no `meanSSB` for age data, and R stops reading it
    /// ("undefined columns selected") after the first length at first capture.
    #[error(
        "the Thompson and Bell model with Lc_change or tc_change needs length data (midLengths): stock_sim gives no spawning stock biomass for age data"
    )]
    ThompBellGridWithAges,

    /// `predict_mod(type = "ThompBell")` with `Lc_change` or `tc_change` and fewer than three
    /// fishing mortalities (as for a single `E_change`, which is not used and leaves
    /// `FM_change` NA). R's slopes read rows 2 and 3 of the yield matrix and stop ("subscript
    /// out of bounds").
    #[error(
        "the Thompson and Bell model with Lc_change or tc_change needs at least 3 fishing mortalities (FM_change), got {0}"
    )]
    ThompBellTooFewFishingMortalities(usize),

    /// `predict_mod(type = "ThompBell")` with a single length at first capture (one
    /// `Lc_change` or `tc_change` and no `Lc` or `tc` in `param`). R's `t(apply())` of a
    /// matrix of one column is a row, and R stops ("subscript out of bounds", or "NA/NaN
    /// argument" when the largest yield is the first).
    #[error(
        "the Thompson and Bell model with Lc_change or tc_change needs at least 2 lengths at first capture, got 1"
    )]
    ThompBellSingleFirstCapture,

    /// `predict_mod(type = "ThompBell")`: the lengths and the ages at first capture do not
    /// make the rows of `df_Es` (one's number is not a multiple of the other's, as for a
    /// `tc_change` of 3 with an `Lc_change` of 2; or `K` is missing, so `VBGF` gives no ages).
    /// R's `data.frame()`: "arguments imply differing number of rows".
    #[error(
        "{lc} lengths and {tc} ages at first capture do not fit together (with Linf, K is needed to convert them)"
    )]
    ThompBellFirstCaptureRows {
        /// The number of lengths at first capture.
        lc: usize,
        /// The number of ages at first capture.
        tc: usize,
    },

    /// `predict_mod(type = "ThompBell")` lacks a parameter it needs for part of its result:
    /// `Linf` or `K` for `curr.tc` (`VBGF(L = curr.Lc)`), or `t0` in `param$par` when `param`
    /// itself has one. R computes with `NULL` and stops ("replacement has length zero",
    /// "arguments imply differing number of rows").
    #[error("{needed_for} cannot be computed without {parameter}")]
    ThompBellMissingParameter {
        /// The parameter, by its R name.
        parameter: &'static str,
        /// What needs it.
        needed_for: &'static str,
    },

    /// `predict_mod(type = "ThompBell")` without `Lc_change` and `tc_change`, with a single
    /// fishing mortality `FM` and neither a selection ogive (`s_list`) nor a length at first
    /// capture (`Lc`, or `tc` and `Linf`) to spread it over the classes. R: "Please provide
    /// either fishing mortality FM (in 'param') per length class or a Lc value!".
    #[error(
        "Please provide either fishing mortality FM (in 'param') per length class or a Lc value!"
    )]
    ThompBellMissingSelection,

    /// `predict_mod(type = "ThompBell")` without `Lc_change` and `tc_change`, with no fishing
    /// mortality (an empty `FM_change`, or an empty `E_change` without it). R's
    /// `for(x7 in 1:length(FM_change))` reads the first column of an empty matrix
    /// ("subscript out of bounds").
    #[error("the Thompson and Bell model needs at least one fishing mortality (FM_change)")]
    ThompBellNoFishingMortality,

    /// `predict_mod(type = "ThompBell")` without `Lc_change` and `tc_change`: the exploitation
    /// rates (`E_change` as given, or `FM_change / (FM_change + M)` recycled to a value per
    /// class of `M`) do not fill a column of the totals, a row per `FM_change`: more of them,
    /// or a number that does not divide it. R's `$<-.data.frame`: "replacement has N rows,
    /// data has M".
    #[error(
        "{e_change} exploitation rates (E_change) for {fm_change} fishing mortalities (FM_change): give as many, or a divisor of them"
    )]
    ThompBellExploitationRows {
        /// The number of exploitation rates.
        e_change: usize,
        /// The number of fishing mortalities.
        fm_change: usize,
    },

    /// `predict_mod(type = "ThompBell")` without `Lc_change` and `tc_change`, with `curr.E`,
    /// on age data: the current selection is taken on `param$midLengths`, which age data
    /// lacks, and `stock_sim`'s totals have no spawning stock biomass for age data. R's
    /// `data.frame()` of the currents stops ("arguments imply differing number of rows").
    #[error(
        "the current state (curr.E) of the Thompson and Bell model needs length data (midLengths)"
    )]
    ThompBellCurrentsWithAges,

    /// `predict_mod(boot = )` (`predict_mod_boot`) without `FM_change`, or with a single NA.
    /// R: "Please provide FM_change (E_change is not available with boot, because the
    /// corresponding fishing mortalities would differ between resamples).".
    #[error(
        "Please provide FM_change (E_change is not available with boot, because the corresponding fishing mortalities would differ between resamples)."
    )]
    PredictModBootNoFmChange,

    /// `predict_mod(boot = , type = "ThompBell")` without `a` or `b`. R: "The Thompson and Bell
    /// model requires information about the length-weight relationship. Please provide 'a'
    /// and 'b' estimates in param.".
    #[error(
        "The Thompson and Bell model requires information about the length-weight relationship. Please provide 'a' and 'b' estimates in param."
    )]
    PredictModBootMissingLengthWeight,

    /// `predict_mod(boot = , type = "ypr")` without `Lr` or `tr`. R: "The yield per recruit
    /// model requires the length or age at recruitment ('Lr' or 'tr' in param).".
    #[error(
        "The yield per recruit model requires the length or age at recruitment ('Lr' or 'tr' in param)."
    )]
    PredictModBootMissingRecruitment,

    /// `predict_mod(boot = , bootSel = "VPA", type = "ypr")`. R: "bootSel = 'VPA' is only
    /// available for type = 'ThompBell'.".
    #[error("bootSel = 'VPA' is only available for type = 'ThompBell'.")]
    PredictModBootVpaWithYpr,

    /// `predict_mod(boot = )`: a column of the resamples (`natMort`'s, `FM`, `L50`, `L75` or
    /// `misc$FMvecVPA`) has another number of values than there are resamples. Rust only: in R
    /// they are columns of the same `bootRaw`.
    #[error("{column} has {got} values, but there are {resamples} resamples")]
    PredictModBootColumnLength {
        /// The column.
        column: &'static str,
        /// The number of resamples.
        resamples: usize,
        /// The number of values.
        got: usize,
    },

    /// `predict_mod(boot = , bootSel = "catchCurve")`: a resample with finite `M`, `FM`, `L50`
    /// and `L75` (`0 <= L50 <= L75`) but a missing `Linf` (resample `index`, 0-based): `L75 >=
    /// growth$Linf` is NA in `if()`. R stops with "missing value where TRUE/FALSE needed".
    #[error("resample {} has a missing Linf (NaN)", .index + 1)]
    PredictModBootMissingLinf {
        /// The resample, 0-based.
        index: usize,
    },

    /// `stats::approx()` of the spawning potential ratio on fewer than two pairs without NA:
    /// `predict_mod_boot` interpolates the SPR at the current fishing mortality when some of it
    /// is finite. R stops with "need at least two non-NA values to interpolate".
    #[error("need at least two non-NA values to interpolate")]
    ApproxTooFewValues,
}

/// Which setting of the genetic algorithm is out of range ([`Error::InvalidGaSetting`]), in
/// the order `GA::ga` (GA 3.2.5, `R/ga.R`) checks them.
#[derive(Debug, Clone, Copy, PartialEq, thiserror::Error)]
pub enum GaSettingError {
    /// `maxiter` is 0. R: "The maximum number of iterations must be at least 1.".
    #[error("maxiter must be at least 1")]
    MaxIterBelowOne,
    /// `elitism` is above `popSize`. R: "The elitism cannot be larger that population size.".
    #[error("elitism ({elitism}) cannot be larger than the population size ({pop_size})")]
    ElitismAbovePopSize {
        /// The elitism.
        elitism: usize,
        /// The population size.
        pop_size: usize,
    },
    /// `pcrossover` is outside \[0, 1\] or NaN. R: "Probability of crossover must be between 0
    /// and 1.".
    #[error("the probability of crossover must be between 0 and 1, got {0}")]
    CrossoverProbability(f64),
    /// `pmutation` is outside \[0, 1\] or NaN. R: "If numeric probability of mutation must be
    /// between 0 and 1.".
    #[error("the probability of mutation must be between 0 and 1, got {0}")]
    MutationProbability(f64),
    /// `lower` and `upper` differ in length. R: "lower and upper must be vector of the same
    /// length!".
    #[error("lower has {lower} bounds and upper {upper}; they must be the same length")]
    BoundsLength {
        /// Length of `lower`.
        lower: usize,
        /// Length of `upper`.
        upper: usize,
    },
    /// `popSize` is 0 (with `elitism` 0). R has no defined result. Rust only.
    #[error("the population size must be at least 1")]
    EmptyPopulation,
    /// No variables (`lower` is empty). R has no defined result. Rust only.
    #[error("there must be at least one variable")]
    NoVariables,
}

/// Why VBGF's lookup table of ages cannot be laid out ([`Error::InvalidLookupTable`]): the
/// `seq()` check that fails (`seq.default`, R 4.6.1), or Rust's limit on its size.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
pub enum LookupTableError {
    /// `t0 - 1` is infinite or NaN. R: "'from' must be a finite number".
    #[error("the first age is not finite")]
    NotFinite,
    /// `tmax + 10` is below `t0 - 1`. R: "wrong sign in 'by' argument".
    #[error("the last age is below the first")]
    WrongSign,
    /// More ages than Rust allows (`MAX_LOOKUP_AGES`, 10^7; R stops above 2^31 - 1, "'by'
    /// argument is much too small").
    #[error("more than 10000000 ages")]
    TooMany,
    /// A single age (`t0 - 1` at or within rounding of `tmax + 10`) with `C <= 1`, which leaves
    /// nothing to interpolate between. R returns a result of the wrong length.
    #[error("a single age, nothing to interpolate between")]
    TooFew,
}

/// Why `lfqFitCurves` cannot lay out its cohorts ([`Error::InvalidCohortCount`]): the `seq()`
/// check that fails (`seq.default`, R 4.6.1).
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
pub enum CohortSeqError {
    /// The number of cohorts is infinite or NaN. R: "'from' must be a finite number".
    #[error("the number is not finite")]
    NotFinite,
    /// There are fewer than 0 cohorts. R: "wrong sign in 'by' argument".
    #[error("the number is negative")]
    WrongSign,
    /// There are more than 2^31 - 1 cohorts. R: "'by' argument is much too small".
    #[error("the number is above 2^31 - 1")]
    TooMany,
}

/// `Result` with [`Error`].
pub type Result<T> = std::result::Result<T, Error>;
