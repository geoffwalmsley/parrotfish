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
    /// "<method> requires <inputs>" (TECHNICAL.md, "Errors", has R's exact messages).
    #[error("{method} requires {requires}")]
    MissingMortalityInput {
        /// The method, by its R name (`"Pauly_Linf"`).
        method: &'static str,
        /// The inputs it needs, by their R names.
        requires: &'static str,
    },

    /// A CSV file could not be read.
    #[error("CSV line {line}: {message}")]
    Csv {
        /// Line of the file (1-based; 0 when unknown).
        line: u64,
        /// What is wrong.
        message: String,
    },
}

/// `Result` with [`Error`].
pub type Result<T> = std::result::Result<T, Error>;
