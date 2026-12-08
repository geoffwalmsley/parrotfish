//! `lfqResample`: the length-frequency data resampled sample by sample (TropFishR's
//! `R/lfqResample.R`, lines 48-85 at the pinned commit), the first step of each resample of
//! the bootstrapped ELEFAN ([`crate::elefan::elefan_ga_boot`]).
//!
//! Each sample's fish are drawn again, with replacement, in proportion to its counts, with
//! R's `sample()` ([`RRng::sample_int_prob`]), and counted into the length classes with R's
//! `hist()`. With the generator R's, the resampled counts are R's, draw for draw.

use ndarray::Array2;

use crate::error::{Error, Result};
use crate::lfq::LfqData;
use crate::rnum;
use crate::rrandom::RRng;

/// The largest sample size R's `sample()` takes (`asInteger`): 2^31 - 1.
const INT_MAX: f64 = 2_147_483_647.0;

/// TropFishR's `lfqResample(lfq, sampSize)`, drawing from `rng` (R's generator after
/// `set.seed`): each sample resampled in turn, the generator left where R's is after the call.
///
/// `samp_size` is `sampSize`: `None` (or NaN, R's `NA`) draws as many fish as the sample has,
/// `round(sum(lfq$catch[,i]))`; a number draws `round(sampSize)` fish for every sample. R's
/// `round()` takes halves to even.
///
/// The steps, for each sample `i`, with the lines of `R/lfqResample.R`:
/// 1. The sample size (64-68): `sum(lfq$catch[,i])` (R's `sum()`, in long double) or `sampSize`.
/// 2. The draws (69-70): `sample(x = lfq$midLengths, size = round(sampSizi), prob =
///    lfq$catch[,i], replace = TRUE)`: `sample.int` with `prob` ([`RRng::sample_int_prob`]).
/// 3. The counts (72-77): `hist(inds, breaks)$counts`, the bin limits halfway between the
///    mid-lengths (the first and last a half width outside them), with `hist()`'s fuzz.
///
/// # Errors
/// Where R stops, in R's order: [`Error::ResampleSingleLengthClass`] for one length class (no
/// class width; Rust checks it first); [`Error::ResampleSize`] when a sample size is missing
/// (a missing count), negative or above 2^31 - 1 ("invalid 'size' argument");
/// `sample()`'s [`Error::NonFiniteProbability`] (a missing count with `sampSize`) and
/// [`Error::TooFewPositiveProbabilities`] (a sample of zeros); and [`Error::ResampleBins`]
/// when the bin limits give more bins than length classes.
pub fn lfq_resample(lfq: &LfqData, samp_size: Option<f64>, rng: &mut RRng) -> Result<LfqData> {
    let mids = lfq.mid_lengths();
    let catch = lfq.catch();
    let n_lengths = mids.len();
    if n_lengths < 2 {
        // bin.width is numeric(0), so the breaks are NA and hist() stops ("invalid number of
        // 'breaks'"); or sample(x = midLength) with one mid-length of at least 1 samples
        // 1:midLength and stops ("incorrect number of probabilities")
        return Err(Error::ResampleSingleLengthClass);
    }
    let breaks = Breaks::new(mids);

    let mut counts = Array2::zeros(catch.dim());
    for (i, column) in catch.columns().into_iter().enumerate() {
        // if(is.na(sampSize) || is.nan(sampSize)) sampSizi <- sum(lfq$catch[,i]) else sampSize
        let samp_sizi = match samp_size {
            Some(s) if !s.is_nan() => s,
            _ => rnum::sum(column.iter().copied()),
        };
        // size = round(sampSizi): R's round() to 0 digits is nearbyint (halves to even);
        // do_sample takes it with asInteger, NA outside R's integers: "invalid 'size' argument"
        let size = samp_sizi.round_ties_even();
        if !(0.0..=INT_MAX).contains(&size) {
            return Err(Error::ResampleSize {
                sample: i,
                size: samp_sizi,
            });
        }
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // whole, 0 to 2^31 - 1
        let size = size as usize;
        // inds <- sample(x = lfq$midLengths, size, prob = lfq$catch[,i], replace = TRUE):
        // x[sample.int(length(x), size, replace, prob)]
        let prob: Vec<f64> = column.to_vec();
        let drawn = rng.sample_int_prob(&prob, size)?;

        // h <- hist(inds, breaks = breaks, plot = FALSE); lfqb$catch[,i] <- h$counts
        let mut times = vec![0_u32; n_lengths];
        for k in drawn {
            times[k - 1] += 1;
        }
        let h = breaks.counts(mids, &times);
        if h.len() != n_lengths {
            // "number of items to replace is not a multiple of replacement length"
            return Err(Error::ResampleBins {
                n_bins: h.len(),
                n_lengths,
            });
        }
        for (cell, c) in counts.column_mut(i).iter_mut().zip(h) {
            *cell = f64::from(c);
        }
    }
    LfqData::new(mids.to_vec(), lfq.dates().to_vec(), counts)
}

/// `lfqResample(lfq, sampSize, boot)` with `boot$seed`: one resampled data set per seed,
/// each after `set.seed(seed)`. With the seeds of an `ELEFAN_GA_boot` run
/// ([`crate::elefan::ElefanGaBoot::seeds`]), these are the data sets its resamples were
/// fitted to (before `bin_size`'s re-binning).
///
/// # Errors
/// As [`lfq_resample`], and [`Error::InvalidSeed`] for a seed of -2^31 (R's NA). With no
/// seeds, R runs `for(I in 1:0)` and stops in `set.seed(NA)`: [`Error::InvalidSeed`] with
/// R's NA, -2^31.
pub fn lfq_resample_seeds(
    lfq: &LfqData,
    samp_size: Option<f64>,
    seeds: &[i32],
) -> Result<Vec<LfqData>> {
    if seeds.is_empty() {
        // nI <- length(boot$seed) is 0; 1:nI is c(1, 0); set.seed(boot$seed[1]) is set.seed(NA)
        return Err(Error::InvalidSeed(i32::MIN));
    }
    seeds
        .iter()
        .map(|&seed| lfq_resample(lfq, samp_size, &mut RRng::set_seed(seed)?))
        .collect()
}

/// `hist()`'s bins for `lfqResample` (R 4.6.1, `hist.default` and `C_BinCount`): the breaks
/// as R computes them, sorted, and their widths.
struct Breaks {
    /// `breaks`, sorted.
    breaks: Vec<f64>,
    /// `h <- diff(breaks)`.
    h: Vec<f64>,
}

impl Breaks {
    /// The breaks of `lfqResample` (lines 72-75) for at least two mid-lengths.
    fn new(mids: &[f64]) -> Self {
        let n = mids.len();
        // bin.width <- diff(lfq$midLengths)
        let width: Vec<f64> = mids.windows(2).map(|w| w[1] - w[0]).collect();
        // bin.lower <- midLengths - (c(bin.width[1], bin.width)/2)
        // bin.upper <- midLengths + (c(bin.width, bin.width[length(bin.width)])/2)
        let lower = (0..n).map(|j| mids[j] - width[j.saturating_sub(1)] / 2.0);
        let upper = (0..n).map(|j| mids[j] + width[j.min(n - 2)] / 2.0);
        // breaks <- unique(c(bin.lower, bin.upper)): exact equality, the first kept. The upper
        // limit of a class and the lower limit of the next are equal in exact arithmetic but
        // can differ in the last bit, and then both are kept.
        let mut breaks: Vec<f64> = Vec::with_capacity(2 * n);
        for b in lower.chain(upper) {
            if !breaks.contains(&b) {
                breaks.push(b);
            }
        }
        // hist.default: breaks <- sort(breaks) (finite and distinct)
        breaks.sort_by(f64::total_cmp);
        let h = breaks.windows(2).map(|w| w[1] - w[0]).collect();
        Self { breaks, h }
    }

    /// `hist(inds, breaks)$counts`, where `inds` holds `times[j]` copies of `mids[j]`: one
    /// count per bin (`length(breaks) - 1` of them), with `right = TRUE` and `include.lowest =
    /// TRUE`, R's defaults.
    fn counts(&self, mids: &[f64], times: &[u32]) -> Vec<u32> {
        let nb = self.breaks.len();
        // diddle <- fuzz * if(nB > 5) median(h) else if(nB <= 3) diff(range(x))
        //           else min(h[h > 0]); fuzz = 1e-7
        let diddle = 1e-7
            * if nb > 5 {
                median(&self.h)
            } else if nb <= 3 {
                // range of the draws: min and max of the mid-lengths drawn
                let mut drawn = mids.iter().zip(times).filter(|&(_, &t)| t > 0);
                match drawn.next() {
                    // range(numeric(0)) is c(Inf, -Inf): no draws, nothing to count
                    None => f64::NEG_INFINITY,
                    Some((&first, _)) => {
                        let (lo, hi) =
                            drawn.fold((first, first), |(lo, hi), (&m, _)| (lo.min(m), hi.max(m)));
                        hi - lo
                    }
                }
            } else {
                // the breaks are distinct, so every h is positive
                self.h.iter().copied().fold(f64::INFINITY, f64::min)
            };
        // fuzz <- c(-diddle, rep.int(diddle, nB - 1L)) (right, include.lowest);
        // fuzzybreaks <- breaks + fuzz
        let fuzzy: Vec<f64> = self
            .breaks
            .iter()
            .enumerate()
            .map(|(k, &b)| b + if k == 0 { -diddle } else { diddle })
            .collect();
        let mut counts = vec![0_u32; nb - 1];
        for (&x, &t) in mids.iter().zip(times) {
            if t > 0
                && let Some(bin) = bin_count_index(&fuzzy, x)
            {
                counts[bin] += t;
            }
        }
        counts
    }
}

/// The bin R's `C_BinCount` (graphics, R 4.6.1; `hist.default` calls it as
/// `.Call(C_BinCount, x, fuzzybreaks, right = TRUE, include.lowest = TRUE)`) counts `x` in, by
/// bisection; `None` outside the breaks.
fn bin_count_index(breaks: &[f64], x: f64) -> Option<usize> {
    let (mut lo, mut hi) = (0, breaks.len() - 1);
    // if(rB[lo] <= rx[i] && (rx[i] < rB[hi] || (rx[i] == rB[hi] && sl)))
    if !(breaks[lo] <= x && x <= breaks[hi]) {
        return None;
    }
    while hi - lo >= 2 {
        let new = usize::midpoint(hi, lo);
        // if(rx[i] > rB[new] || (!sr && rx[i] == rB[new])) lo = new; else hi = new;
        if x > breaks[new] {
            lo = new;
        } else {
            hi = new;
        }
    }
    Some(lo)
}

/// R's `median()` of finite values (`median.default`): the middle value, or the `mean()` of
/// the two middle values.
fn median(x: &[f64]) -> f64 {
    let mut s = x.to_vec();
    s.sort_by(f64::total_cmp);
    let n = s.len();
    // half <- (n + 1L) %/% 2L
    let half = n.div_ceil(2);
    if n % 2 == 1 {
        s[half - 1]
    } else {
        rnum::mean(&s[half - 1..=half])
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::float_cmp)]

    use chrono::NaiveDate;
    use ndarray::array;

    use super::*;

    fn dates(n: usize) -> Vec<NaiveDate> {
        (0..n)
            .map(|i| NaiveDate::from_ymd_opt(2020, u32::try_from(i).unwrap() + 1, 15).unwrap())
            .collect()
    }

    fn lfq(mids: &[f64], catch: Array2<f64>) -> LfqData {
        LfqData::new(mids.to_vec(), dates(catch.ncols()), catch).unwrap()
    }

    #[test]
    fn keeps_each_sample_size_and_draws_only_where_there_are_fish() {
        let data = lfq(
            &[1.5, 2.5, 3.5, 4.5],
            array![[3.0, 0.0], [0.0, 2.0], [5.0, 0.0], [0.0, 7.0]],
        );
        let mut rng = RRng::set_seed(1).unwrap();
        let r = lfq_resample(&data, None, &mut rng).unwrap();
        assert_eq!(r.mid_lengths(), data.mid_lengths());
        assert_eq!(r.dates(), data.dates());
        let c = r.catch();
        assert_eq!(c.column(0).sum(), 8.0);
        assert_eq!(c.column(1).sum(), 9.0);
        assert_eq!(
            (c[[1, 0]], c[[3, 0]], c[[0, 1]], c[[2, 1]]),
            (0.0, 0.0, 0.0, 0.0)
        );
    }

    #[test]
    fn the_sample_size_rounds_halves_to_even() {
        // sums 2.5 and 3.5: round() gives 2 and 4
        let data = lfq(&[1.5, 2.5, 3.5], array![[1.0, 0.5], [0.5, 1.0], [1.0, 2.0]]);
        let r = lfq_resample(&data, None, &mut RRng::set_seed(7).unwrap()).unwrap();
        assert_eq!(r.catch().column(0).sum(), 2.0);
        assert_eq!(r.catch().column(1).sum(), 4.0);
        let r = lfq_resample(&data, Some(4.5), &mut RRng::set_seed(7).unwrap()).unwrap();
        assert_eq!(r.catch().sum(), 8.0);
        // NaN is R's NA: each sample's own size
        let r = lfq_resample(&data, Some(f64::NAN), &mut RRng::set_seed(7).unwrap()).unwrap();
        assert_eq!(r.catch().sum(), 6.0);
    }

    #[test]
    fn draws_as_r_sample_with_prob_does() {
        // the counts are those of sample.int(n, size, TRUE, prob) tabulated
        let data = lfq(&[10.0, 12.0, 15.0], array![[2.0], [1.0], [4.0]]);
        let mut a = RRng::set_seed(3).unwrap();
        let r = lfq_resample(&data, None, &mut a).unwrap();
        let mut b = RRng::set_seed(3).unwrap();
        let drawn = b.sample_int_prob(&[2.0, 1.0, 4.0], 7).unwrap();
        let mut expected = [0.0; 3];
        for k in drawn {
            expected[k - 1] += 1.0;
        }
        assert_eq!(r.catch().column(0).to_vec(), expected);
        assert_eq!(a, b);
    }

    #[test]
    fn breaks_are_halfway_between_the_mid_lengths() {
        let b = Breaks::new(&[1.0, 2.0, 4.0, 7.0]);
        assert_eq!(b.breaks, [0.5, 1.5, 3.0, 5.5, 8.5]);
        // a bin per class, each mid-length in its own
        assert_eq!(b.counts(&[1.0, 2.0, 4.0, 7.0], &[1, 2, 3, 4]), [1, 2, 3, 4]);
    }

    #[test]
    fn limits_that_differ_in_the_last_bit_make_a_bin_too_many() {
        // 2.98 + (4.16 - 2.98)/2 and 4.16 - (4.16 - 2.98)/2 differ in the last bit
        let mids = [0.55, 2.98, 4.16, 5.18];
        assert_eq!(Breaks::new(&mids).breaks.len(), 6);
        let data = lfq(&mids, array![[3.0], [5.0], [1.0], [2.0]]);
        assert_eq!(
            lfq_resample(&data, None, &mut RRng::set_seed(1).unwrap()),
            Err(Error::ResampleBins {
                n_bins: 5,
                n_lengths: 4
            })
        );
    }

    #[test]
    fn two_classes_take_the_fuzz_from_the_range_of_the_draws() {
        let b = Breaks::new(&[10.0, 12.0]);
        assert_eq!(b.breaks, [9.0, 11.0, 13.0]);
        assert_eq!(b.counts(&[10.0, 12.0], &[3, 0]), [3, 0]);
        assert_eq!(b.counts(&[10.0, 12.0], &[0, 0]), [0, 0]);
        assert_eq!(b.counts(&[10.0, 12.0], &[1, 4]), [1, 4]);
    }

    #[test]
    fn median_of_an_even_number_is_the_mean_of_the_middle_two() {
        assert_eq!(median(&[4.0, 1.0, 3.0]), 3.0);
        assert_eq!(median(&[4.0, 1.0, 3.0, 2.0]), 2.5);
    }

    #[test]
    fn stops_where_r_stops() {
        let one = lfq(&[1.5], array![[2.0, 3.0]]);
        assert_eq!(
            lfq_resample(&one, None, &mut RRng::set_seed(1).unwrap()),
            Err(Error::ResampleSingleLengthClass)
        );
        let na = lfq(&[1.5, 2.5], array![[1.0, 3.0], [f64::NAN, 4.0]]);
        assert!(matches!(
            lfq_resample(&na, None, &mut RRng::set_seed(1).unwrap()),
            Err(Error::ResampleSize { sample: 0, .. })
        ));
        assert_eq!(
            lfq_resample(&na, Some(5.0), &mut RRng::set_seed(1).unwrap()),
            Err(Error::NonFiniteProbability { index: 1 })
        );
        for size in [-1.0, f64::INFINITY, 3e9] {
            assert!(matches!(
                lfq_resample(&na, Some(size), &mut RRng::set_seed(1).unwrap()),
                Err(Error::ResampleSize { sample: 0, .. })
            ));
        }
        let zeros = lfq(&[1.5, 2.5], array![[1.0, 0.0], [2.0, 0.0]]);
        assert_eq!(
            lfq_resample(&zeros, None, &mut RRng::set_seed(1).unwrap()),
            Err(Error::TooFewPositiveProbabilities)
        );
        assert_eq!(
            lfq_resample_seeds(&zeros, None, &[]),
            Err(Error::InvalidSeed(i32::MIN))
        );
    }

    #[test]
    fn boot_seeds_reproduce_resamples() {
        let data = lfq(&[1.5, 2.5, 3.5], array![[3.0, 1.0], [2.0, 4.0], [5.0, 2.0]]);
        let sets = lfq_resample_seeds(&data, None, &[2, 3]).unwrap();
        for (set, seed) in sets.iter().zip([2, 3]) {
            let one = lfq_resample(&data, None, &mut RRng::set_seed(seed).unwrap()).unwrap();
            assert_eq!(*set, one);
        }
    }
}
