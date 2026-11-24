//! Restructuring of length-frequency data: TropFishR's `lfqRestructure` (`R/lfqRestructure.R`
//! at the pinned commit), the first step of ELEFAN.
//!
//! Each sample (column) is scored separately, following the steps of Gayanilo (1997), FAO-ICLARM
//! stock assessment tools: reference manual. The step letters and R variable names are kept in
//! the comments so the code can be read side by side with the R. Several R behaviours here look
//! like bugs but are reproduced on purpose; TECHNICAL.md, "lfqRestructure", lists them. Don't
//! "fix" them here: a change of behaviour starts in R reference cases.

use ndarray::{Array2, ArrayView1};

use crate::error::{Error, Result};
use crate::lfq::LfqData;
use crate::rnum;

/// Options of [`lfq_restructure`], with TropFishR's defaults.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RestructureOptions {
    /// `MA`: how many length classes the moving average spans; odd. Default 5.
    pub ma: usize,
    /// `addl.sqrt`: divide the positive scores by `sqrt(1 + 2 / count)` (Brey et al. 1988), to
    /// weaken peaks made of few fish. Default `false`.
    pub addl_sqrt: bool,
}

impl Default for RestructureOptions {
    fn default() -> Self {
        Self {
            ma: 5,
            addl_sqrt: false,
        }
    }
}

/// Restructured length-frequency data: what `lfqRestructure` adds to the `lfq` list.
#[derive(Debug, Clone, PartialEq)]
pub struct Restructured {
    /// `rcounts`: the restructured scores, shaped like the catch matrix. Positive scores mark
    /// peaks (likely cohorts), negative ones troughs; bins outside a sample's first and last
    /// non-zero count are 0.
    pub rcounts: Array2<f64>,
    /// `peaks_mat`: each run of positive scores in a sample numbered uniquely over the whole
    /// matrix (`run + max_runs * column`, with 1-based columns as in R); 0 elsewhere.
    pub peaks_mat: Array2<usize>,
    /// `ASP`: the available sum of peaks, the sum over all samples of the largest score of each
    /// run of positive scores.
    pub asp: f64,
    /// `MA`: the moving average used.
    pub ma: usize,
    /// `addl.sqrt`: whether the square-root adjustment was made.
    pub addl_sqrt: bool,
}

/// Restructures length-frequency data: TropFishR's `lfqRestructure(lfq, MA, addl.sqrt)`.
///
/// Missing counts are treated as zero. Fails, as R stops, when `MA` is even (or 0) or a sample
/// has only zero or missing counts.
pub fn lfq_restructure(lfq: &LfqData, options: RestructureOptions) -> Result<Restructured> {
    let RestructureOptions { ma, addl_sqrt } = options;
    if ma % 2 == 0 {
        return Err(Error::InvalidMovingAverage(ma));
    }

    let catch = lfq.catch();
    let mut rcounts = Array2::zeros(catch.dim());
    for (i, column) in catch.columns().into_iter().enumerate() {
        // lfq$catch[which(is.na(lfq$catch))] <- 0
        let counts: Vec<f64> = column
            .iter()
            .map(|&c| if c.is_nan() { 0.0 } else { c })
            .collect();
        let (first, scores) =
            restructure_sample(&counts, ma, addl_sqrt).ok_or(Error::EmptySample {
                index: i,
                date: lfq.dates()[i],
            })?;
        for (k, score) in scores.into_iter().enumerate() {
            rcounts[[first + k, i]] = score;
        }
    }

    let peaks_mat = number_peaks(&rcounts);
    let asp = available_sum_of_peaks(&rcounts);
    Ok(Restructured {
        rcounts,
        peaks_mat,
        asp,
        ma,
        addl_sqrt,
    })
}

/// The scores of one sample: the body of `lfqRestructure`'s loop over columns.
///
/// `counts` has no missing values. Returns the index of the first non-zero count and the scores
/// of the bins from it to the last non-zero count (R's `val_pos`), or `None` if every count is
/// zero. `ma` is odd.
fn restructure_sample(counts: &[f64], ma: usize, addl_sqrt: bool) -> Option<(usize, Vec<f64>)> {
    // val_first, val_last, val_string: the counts from the first to the last non-zero one
    let first = counts.iter().position(|&c| c != 0.0)?;
    let last = counts.iter().rposition(|&c| c != 0.0)?;
    let vals = &counts[first..=last];
    let n = vals.len();
    let pm = (ma - 1) / 2;
    #[allow(clippy::cast_precision_loss)] // MA is small
    let ma_f = ma as f64;

    // Steps A & B: the moving average over MA bins and the quotient AF of each count and its
    // moving average. The window (idx) is cut to the bins of val_string; the moving average still
    // divides by MA, so the bins cut off count as zeros. nz is the number of zero counts among
    // the window's neighbours, plus the bins cut off.
    let mut af = vec![0.0; n];
    let mut nz = vec![0_i32; n];
    for j in 0..n {
        let lo = j.saturating_sub(pm);
        let hi = (j + pm).min(n - 1);
        let window = &vals[lo..=hi];
        let zero_neighbours = (lo..=hi).filter(|&k| k != j && vals[k] == 0.0).count();
        nz[j] = i32::try_from(zero_neighbours + (ma - window.len())).expect("MA fits in i32");
        let ma_j = rnum::sum(window.iter().copied()) / ma_f;
        af[j] = vals[j] / ma_j;
    }
    // AF <- replace(AF, which(AF==Inf | is.na(AF)), 0): 0/0 where a zero count has only zero
    // neighbours.
    for a in &mut af {
        if *a == f64::INFINITY || a.is_nan() {
            *a = 0.0;
        }
    }

    // Step C: divide by the mean quotient and subtract 1.
    let mprime = rnum::mean(&af);
    let mut fs: Vec<f64> = af.iter().map(|&a| a / mprime - 1.0).collect();

    // Steps D & E: halve each positive score once per zero neighbour (isolated peaks).
    for (f, &z) in fs.iter_mut().zip(&nz) {
        if *f > 0.0 {
            *f *= 0.5_f64.powi(z);
        }
    }
    // Set the last bin to 0 if negative, then halve the penultimate bin if negative. (R tests
    // sign() == -1, and R's sign(-0) is 0, so -0.0 is not negative here either.)
    if fs[n - 1] < 0.0 {
        fs[n - 1] = 0.0;
    }
    if n >= 2 && fs[n - 2] < 0.0 {
        fs[n - 2] *= 0.5;
    }

    // Step F: scale the negative scores so they balance the positive ones. SPV and SNV are taken
    // *before* the scores of zero counts (-1) are set to 0, so after that the column no longer
    // balances. A zero count in the penultimate bin was halved to -0.5 above, so it is not set to
    // 0 here and keeps a negative score. Both as in R.
    let spv = rnum::sum(fs.iter().copied().filter(|&f| f > 0.0));
    let snv = rnum::sum(fs.iter().copied().filter(|&f| f < 0.0));
    for f in &mut fs {
        // minus1 <- which((1+Fs) < 1e-8 | is.na(Fs))
        if 1.0 + *f < 1e-8 || f.is_nan() {
            *f = 0.0;
        }
    }
    let ratio = spv / -snv;
    for f in &mut fs {
        if *f < 0.0 {
            *f *= ratio;
        }
    }

    // Optional square-root adjustment of the positive scores, with the counts of the same bins.
    if addl_sqrt {
        for (f, &count) in fs.iter_mut().zip(vals) {
            if *f > 0.0 {
                *f /= (1.0 + 2.0 / count).sqrt();
            }
        }
    }

    Some((first, fs))
}

/// `peaks_mat`: numbers each run of positive scores within a sample (R: `rle` of
/// `rcounts > 0`), then adds `max_runs * column` (1-based column) so the numbers are unique.
fn number_peaks(rcounts: &Array2<f64>) -> Array2<usize> {
    let mut peaks = Array2::zeros(rcounts.dim());
    for (mut out, col) in peaks.columns_mut().into_iter().zip(rcounts.columns()) {
        for (run, range) in positive_runs(col).into_iter().enumerate() {
            for k in range {
                out[k] = run + 1;
            }
        }
    }
    // maxn.peaks <- max(peaks_mat); peaks_mat + (prep_mat * maxn.peaks * col(peaks_mat))
    let max_runs = peaks.iter().copied().max().unwrap_or(0);
    for ((_, col), p) in peaks.indexed_iter_mut() {
        if *p > 0 {
            *p += max_runs * (col + 1);
        }
    }
    peaks
}

/// `ASP`: per sample, the sum of the largest score of each run of positive scores (R: `rle` of
/// `sign(rcounts)`), summed over the samples.
fn available_sum_of_peaks(rcounts: &Array2<f64>) -> f64 {
    let per_sample: Vec<f64> = rcounts
        .columns()
        .into_iter()
        .map(|col| {
            rnum::sum(
                positive_runs(col)
                    .into_iter()
                    .map(|range| range.map(|k| col[k]).fold(f64::NEG_INFINITY, f64::max)),
            )
        })
        .collect();
    rnum::sum(per_sample)
}

/// The index ranges of the maximal runs of positive values.
fn positive_runs(col: ArrayView1<'_, f64>) -> Vec<std::ops::Range<usize>> {
    let mut runs = Vec::new();
    let mut start = None;
    for (k, &x) in col.iter().enumerate() {
        match (x > 0.0, start) {
            (true, None) => start = Some(k),
            (false, Some(s)) => {
                runs.push(s..k);
                start = None;
            }
            _ => {}
        }
    }
    if let Some(s) = start {
        runs.push(s..col.len());
    }
    runs
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant: these check bit-for-bit results
mod tests {
    use chrono::NaiveDate;
    use ndarray::array;

    use super::*;

    /// The mock data of the reference case `mock_ma3` (`reference/input/mock.csv`). With MA = 3,
    /// the scores work out to simple fractions (TECHNICAL.md, "lfqRestructure", has the
    /// derivation); R's own output agrees with them to 2e-16.
    ///
    /// - 2024-01-15: leading and trailing zero rows, a zero inside the sample and a zero in the
    ///   penultimate bin;
    /// - 2024-02-15: a single non-zero count, and an NA;
    /// - 2024-03-15: three zero counts in a row, cleared after the rescaling ratio is taken.
    const MOCK_CSV: &str = "\
length,2024-01-15,2024-02-15,2024-03-15
10.5,0,NA,1
11.5,2,0,0
12.5,4,7,0
13.5,2,0,0
14.5,0,0,1
15.5,1,0,4
16.5,0,0,2
";

    fn mock() -> LfqData {
        LfqData::from_csv_str(MOCK_CSV).unwrap()
    }

    fn ma(ma: usize) -> RestructureOptions {
        RestructureOptions {
            ma,
            addl_sqrt: false,
        }
    }

    /// Scores at the precision R reaches: each step rounds, so the fractions hold to a few ulps.
    fn assert_close(actual: &Array2<f64>, expected: &Array2<f64>) {
        assert_eq!(actual.dim(), expected.dim());
        for ((idx, &a), &e) in actual.indexed_iter().zip(expected) {
            assert!((a - e).abs() <= 1e-15, "{idx:?}: {a} != {e}");
        }
    }

    #[test]
    fn mock_ma3_matches_the_hand_calculation() {
        let r = lfq_restructure(&mock(), ma(3)).unwrap();
        let expected = array![
            [0.0, 0.0, 257.0 / 442.0],
            [-3.0 / 26.0, 0.0, 0.0],
            [2.0 / 13.0, 0.0, 0.0],
            [-3.0 / 26.0, 0.0, 0.0],
            [-1.0 / 4.0, 0.0, -25123.0 / 162_877.0],
            [17.0 / 52.0, 0.0, 199.0 / 221.0],
            [0.0, 0.0, 12.0 / 221.0],
        ];
        assert_close(&r.rcounts, &expected);
        assert_eq!(
            r.peaks_mat,
            array![
                [0, 0, 7],
                [0, 0, 0],
                [3, 0, 0],
                [0, 0, 0],
                [0, 0, 0],
                [4, 0, 8],
                [0, 0, 8]
            ]
        );
        // 25/52 from the first sample, 0 from the second, 655/442 from the third
        assert!((r.asp - 1735.0 / 884.0).abs() <= 1e-15);
        assert_eq!((r.ma, r.addl_sqrt), (3, false));
    }

    #[test]
    fn zero_penultimate_bin_is_halved_not_cleared() {
        // 2024-01-15: the count of 14.5 is 0, its score -1 is halved to -0.5 before step F, so
        // it is not set to 0, and ends at -0.5 * (SPV / -SNV) = -1/4.
        let r = lfq_restructure(&mock(), ma(3)).unwrap();
        assert!((r.rcounts[[4, 0]] + 0.25).abs() <= 1e-15);
    }

    #[test]
    fn rescaling_ratio_counts_the_cleared_zero_bins() {
        // 2024-03-15: SNV includes the three -1 scores of the zero counts, which are then set to
        // 0, so the negative scores sum to much less than the positive ones.
        let r = lfq_restructure(&mock(), ma(3)).unwrap();
        let col = r.rcounts.column(2);
        let pos: f64 = col.iter().filter(|&&x| x > 0.0).sum();
        let neg: f64 = col.iter().filter(|&&x| x < 0.0).sum();
        assert!((pos - 679.0 / 442.0).abs() <= 1e-15);
        assert!((neg + 25123.0 / 162_877.0).abs() <= 1e-15);
    }

    #[test]
    fn single_nonzero_count_scores_zero() {
        let r = lfq_restructure(&mock(), ma(3)).unwrap();
        assert!(r.rcounts.column(1).iter().all(|&x| x == 0.0));
    }

    #[test]
    fn addl_sqrt_uses_the_counts_of_the_same_bins() {
        // Upstream 7ef59e4 fixed addl.sqrt to divide by the counts of the scored bins; before, it
        // took the counts from the top of the column, which is wrong when the first non-zero count
        // is not in the first row (2024-01-15 here).
        let r = lfq_restructure(
            &mock(),
            RestructureOptions {
                ma: 3,
                addl_sqrt: true,
            },
        )
        .unwrap();
        let s15 = 1.5_f64.sqrt(); // sqrt(1 + 2/4)
        let s3 = 3.0_f64.sqrt(); // sqrt(1 + 2/1)
        let s2 = 2.0_f64.sqrt(); // sqrt(1 + 2/2)
        let expected = array![
            [0.0, 0.0, 257.0 / 442.0 / s3],
            [-3.0 / 26.0, 0.0, 0.0],
            [2.0 / 13.0 / s15, 0.0, 0.0],
            [-3.0 / 26.0, 0.0, 0.0],
            [-1.0 / 4.0, 0.0, -25123.0 / 162_877.0],
            [17.0 / 52.0 / s3, 0.0, 199.0 / 221.0 / s15],
            [0.0, 0.0, 12.0 / 221.0 / s2],
        ];
        assert_close(&r.rcounts, &expected);
        let asp = 2.0 / 13.0 / s15 + 17.0 / 52.0 / s3 + 257.0 / 442.0 / s3 + 199.0 / 221.0 / s15;
        assert!((r.asp - asp).abs() <= 1e-15);
    }

    #[test]
    fn missing_counts_are_zero() {
        let filled = LfqData::from_csv_str(&MOCK_CSV.replace("NA", "0")).unwrap();
        assert_eq!(
            lfq_restructure(&mock(), ma(5)).unwrap(),
            lfq_restructure(&filled, ma(5)).unwrap()
        );
    }

    #[test]
    fn default_options_are_tropfishr_defaults() {
        assert_eq!(
            RestructureOptions::default(),
            RestructureOptions {
                ma: 5,
                addl_sqrt: false
            }
        );
    }

    #[test]
    fn even_or_zero_ma_is_an_error() {
        for m in [0, 2, 4] {
            assert_eq!(
                lfq_restructure(&mock(), ma(m)),
                Err(Error::InvalidMovingAverage(m))
            );
        }
    }

    #[test]
    fn sample_with_only_zeros_is_an_error() {
        let lfq =
            LfqData::from_csv_str("length,2024-01-15,2024-02-15\n10.5,1,0\n11.5,3,NA\n").unwrap();
        let err = lfq_restructure(&lfq, ma(5)).unwrap_err();
        assert_eq!(
            err,
            Error::EmptySample {
                index: 1,
                date: NaiveDate::from_ymd_opt(2024, 2, 15).unwrap()
            }
        );
        assert_eq!(
            err.to_string(),
            "sample 2 (date 2024-02-15) contains only zeros; remove it and run again"
        );
    }

    #[test]
    fn positive_runs_are_maximal() {
        let col = array![1.0, 2.0, 0.0, -1.0, 3.0, -0.0, 4.0, 5.0];
        assert_eq!(positive_runs(col.view()), [0..2, 4..5, 6..8]);
        assert!(positive_runs(array![0.0, -1.0].view()).is_empty());
    }
}
