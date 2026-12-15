//! The ELEFAN score of a set of growth parameters: TropFishR's `lfqFitCurves`
//! (`R/lfqFitCurves.R` at the pinned commit), without its plotting (`draw`).
//!
//! One growth curve is drawn per cohort, anchored a whole number of years apart; at each sampling
//! time the curve passes through a length class, and the restructured scores of the classes hit
//! add up to `ESP`, the explained sum of peaks. ELEFAN maximises `fESP = 10^(ESP/ASP) / 10`
//! (TropFishR's `Rn_max`), not `ESP/ASP` (`fASP`).
//!
//! [`FitCurvesData`] holds what does not change between calls of a fit (the sampling times, the
//! length bins, the scores and their peaks); [`FitCurvesData::fit`] scores one parameter set, and
//! [`FitCurvesData::score`] gives the same score faster, without the curves (for the optimisers).
//! The Rust keeps R's variable names in comments, and R's order of operations. The R behaviours
//! reproduced on purpose are listed in TECHNICAL.md, "lfqFitCurves".

use std::cell::RefCell;

use ndarray::{Array2, ShapeBuilder};

use crate::elefan::Restructured;
use crate::error::{CohortSeqError, Error, Result};
use crate::growth::vbgf::Vbgf;
use crate::growth::{VbgfParams, length_at_age};
use crate::lfq::LfqData;
use crate::rnum;

/// The growth parameters `lfqFitCurves` scores: TropFishR's `par` list.
///
/// R requires `Linf`, `K` and `t_anchor`; `C` and `ts` default to 0 when left out (`VBGF`'s
/// defaults), which [`GrowthParams::new`] sets. [`Default`] is the default of `lfqFitCurves`'s
/// `par` argument: `Linf = 100`, `K = 0.1`, `t_anchor = 0.25`, `C = 0`, `ts = 0`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GrowthParams {
    /// `Linf`: the asymptotic length.
    pub linf: f64,
    /// `K`: the growth coefficient, per year.
    pub k: f64,
    /// `t_anchor`: the time of year (0 to 1) at which the cohorts have length 0. Only its
    /// fractional part, `(t_anchor + 1e6) %% 1`, is used.
    pub t_anchor: f64,
    /// `C`: the amplitude of the seasonal oscillation (0: none).
    pub c: f64,
    /// `ts`: the onset of the oscillation.
    pub ts: f64,
}

impl GrowthParams {
    /// `Linf`, `K` and `t_anchor`, without seasonality (`C = 0`, `ts = 0`).
    pub fn new(linf: f64, k: f64, t_anchor: f64) -> Self {
        Self {
            linf,
            k,
            t_anchor,
            c: 0.0,
            ts: 0.0,
        }
    }
}

impl Default for GrowthParams {
    /// `par = list(Linf = 100, K = 0.1, t_anchor = 0.25, C = 0, ts = 0)`.
    fn default() -> Self {
        Self::new(100.0, 0.1, 0.25)
    }
}

/// Options of [`FitCurvesData::fit`], with TropFishR's defaults.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FitCurvesOptions {
    /// `agemax`: the oldest relative age a curve is drawn to, in years. Default `None`: R's
    /// `ceiling((1/-K) * log(1 - (Linf*0.95)/Linf))`, the age at 95% of `Linf`.
    pub agemax: Option<f64>,
    /// `flagging.out`: count each positive peak at most once. Default `true`.
    pub flagging_out: bool,
}

impl Default for FitCurvesOptions {
    fn default() -> Self {
        Self {
            agemax: None,
            flagging_out: true,
        }
    }
}

/// A point of a growth curve: a row of R's `Lt` data frame.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CurvePoint {
    /// `t`: the time, a sampling time or the last one plus 0.2 years, as a decimal year.
    pub t: f64,
    /// `Lt`: the length at that time.
    pub lt: f64,
    /// The cohort, an index into [`FitCurves::anchors`] (0-based; R's `ct` is 1-based).
    pub cohort: usize,
    /// `rel.age`: the time since the cohort's anchor, `t - anchor`.
    pub rel_age: f64,
}

/// The score of one parameter set: what `lfqFitCurves` adds to the `lfq` list.
#[derive(Debug, Clone, PartialEq)]
pub struct FitCurves {
    /// `Lt`: the points of every cohort's curve at the sampling times, and at the last sampling
    /// time plus 0.2 years (for plotting; never scored), cohort by cohort. Negative lengths are
    /// dropped.
    pub lt: Vec<CurvePoint>,
    /// `agemax`: the oldest relative age drawn, given or computed from `Linf` and `K`.
    pub agemax: f64,
    /// `tAs`: the anchor times of the cohorts, one per cohort (all before the last sample).
    pub anchors: Vec<f64>,
    /// `hit`: the cells (length class by sample, like `rcounts`) the score counts, and how often:
    /// the number of curve points in a cell, set to 0 or 1 within the positive peaks flagged out
    /// (`flagging.out`), or 1 for every cell hit (without `flagging.out`).
    pub hit: Array2<u32>,
    /// `ESP`: the explained sum of peaks, `sum(rcounts * hit)`.
    pub esp: f64,
    /// `fASP`: `ESP / ASP`.
    pub fasp: f64,
    /// `fESP`: `10^(ESP / ASP) / 10`, the score ELEFAN maximises (`Rn_max`).
    pub fesp: f64,
}

/// The score of one parameter set without the curves: what [`FitCurvesData::score`] returns,
/// the fields of [`FitCurves`] that ELEFAN's optimisers read.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FitScore {
    /// `ESP`: the explained sum of peaks ([`FitCurves::esp`]).
    pub esp: f64,
    /// `fASP`: `ESP / ASP` ([`FitCurves::fasp`]).
    pub fasp: f64,
    /// `fESP`: `10^(ESP / ASP) / 10`, the score ELEFAN maximises ([`FitCurves::fesp`]).
    pub fesp: f64,
    /// `agemax` ([`FitCurves::agemax`]).
    pub agemax: f64,
    /// `ncohort`: the number of cohorts ([`FitCurves::ncohort`]).
    pub ncohort: usize,
}

impl From<&FitCurves> for FitScore {
    fn from(fit: &FitCurves) -> Self {
        Self {
            esp: fit.esp,
            fasp: fit.fasp,
            fesp: fit.fesp,
            agemax: fit.agemax,
            ncohort: fit.ncohort(),
        }
    }
}

impl FitCurves {
    /// `ncohort`: the number of cohorts.
    pub fn ncohort(&self) -> usize {
        self.anchors.len()
    }

    /// `Rn_max`: the same as [`fesp`](Self::fesp).
    pub fn rn_max(&self) -> f64 {
        self.fesp
    }
}

/// What `lfqFitCurves` derives from the data alone, so a fit computes it once for all the
/// parameter sets it scores: the sampling times, the length bins, the restructured scores and
/// their peaks.
#[derive(Debug, Clone, PartialEq)]
pub struct FitCurvesData {
    /// `yeardec`: the sampling times as decimal years.
    yeardec: Vec<f64>,
    /// `tmax`: the last sampling time.
    tmax: f64,
    /// `diff(range(yeardec))`: the time from the first sample to the last.
    span: f64,
    /// `t`: the sampling times and the last plus 0.2.
    t: Vec<f64>,
    /// `t` sorted, with each time's index in `t`: the times of a cohort are a run of it.
    t_sorted: Vec<(f64, usize)>,
    /// For each sample, the samples at the same time (`Lt$t == yeardec[j]`): itself, and any
    /// with an equal date.
    same_time: Vec<Vec<usize>>,
    /// `breaks`: the limits of the length bins.
    breaks: Vec<f64>,
    /// Whether `findInterval` accepts `breaks`: sorted, and no NA.
    breaks_sorted: bool,
    /// `breaks[0]` and the number of bins per unit of length, `nbin / (breaks[nbin] -
    /// breaks[0])`: where [`FitCurvesData::find_bin`] starts looking.
    bin_guess: (f64, f64),
    /// `Fs`: `rcounts` as a vector, column by column.
    fs: Vec<f64>,
    /// `cohort_peaks`, `peaks_mat` as a vector column by column, as indices into `peaks`
    /// ([`NO_PEAK`] where `peaks_mat` is 0).
    peak_of: Vec<usize>,
    /// The positive peaks (a number `chi` of `peaks_mat` each), in the order of their first
    /// cell.
    peaks: Vec<Peak>,
    /// `ASP`: the available sum of peaks.
    asp: f64,
    n_lengths: usize,
}

/// `peak_of` of a cell outside the positive peaks.
const NO_PEAK: usize = usize::MAX;

/// A positive peak: a run of positive scores of `rcounts` in a sample, one number of `peaks_mat`.
#[derive(Debug, Clone, PartialEq)]
struct Peak {
    /// `peaki <- which(cohort_peaks == chi)`: its cells, in column-major order.
    cells: Vec<usize>,
    /// `peaki[which.max(Fs[peaki])]`: the cell with its highest score (the first, if tied).
    max_cell: Option<usize>,
}

impl FitCurvesData {
    /// The data `lfqFitCurves` reads from the restructured `lfq` list: the sampling dates and
    /// mid-lengths of `lfq`, and `rcounts`, `peaks_mat` and `ASP` of `restructured`
    /// ([`crate::elefan::lfq_restructure`] of the same data).
    ///
    /// Fails if `restructured` does not have the shape of `lfq`'s catch matrix.
    pub fn new(lfq: &LfqData, restructured: &Restructured) -> Result<Self> {
        let (n_lengths, n_samples) = (lfq.n_lengths(), lfq.n_samples());
        for dim in [restructured.rcounts.dim(), restructured.peaks_mat.dim()] {
            if dim != (n_lengths, n_samples) {
                return Err(Error::ShapeMismatch {
                    rows: dim.0,
                    cols: dim.1,
                    n_lengths,
                    n_dates: n_samples,
                });
            }
        }

        // yeardec <- date2yeardec(lfq$dates); tmax, tmin, diff(range(yeardec))
        let yeardec = lfq.year_decimals();
        let tmax = yeardec.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let tmin = yeardec.iter().copied().fold(f64::INFINITY, f64::min);
        let span = tmax - tmin;
        // t <- c(yeardec, max(yeardec) + 0.2)
        let mut t = yeardec.clone();
        t.push(tmax + 0.2);
        let mut t_sorted: Vec<(f64, usize)> = t.iter().copied().zip(0..).collect();
        t_sorted.sort_by(|a, b| a.0.total_cmp(&b.0));
        #[allow(clippy::float_cmp)] // Lt$t == yeardec[j]: R compares the times exactly
        let same_time: Vec<Vec<usize>> = yeardec
            .iter()
            .map(|&ti| (0..n_samples).filter(|&j| yeardec[j] == ti).collect())
            .collect();

        let breaks = length_breaks(lfq.mid_lengths());
        // findInterval: if(!identical(FALSE, is.unsorted(vec))) stop(...)
        let breaks_sorted =
            !breaks.iter().any(|b| b.is_nan()) && breaks.windows(2).all(|w| w[0] <= w[1]);
        #[allow(clippy::cast_precision_loss)] // a number of length classes
        let bin_guess = (
            breaks[0],
            n_lengths as f64 / (breaks[n_lengths] - breaks[0]),
        );

        // Fs <- c(lfq$rcounts); cohort_peaks <- c(lfq$peaks_mat): column-major
        let fs: Vec<f64> = restructured.rcounts.t().iter().copied().collect();
        let cohort_peaks: Vec<usize> = restructured.peaks_mat.t().iter().copied().collect();
        // The peaks' numbers, as indices into peaks. The cells of a peak are consecutive (a run
        // in one sample), but the lookup does not rely on it.
        let mut index_of_chi: Vec<usize> = Vec::new();
        let mut peak_of = vec![NO_PEAK; cohort_peaks.len()];
        let mut peaks: Vec<Peak> = Vec::new();
        for (cell, &chi) in cohort_peaks.iter().enumerate() {
            if chi != 0 {
                if index_of_chi.len() <= chi {
                    index_of_chi.resize(chi + 1, NO_PEAK);
                }
                if index_of_chi[chi] == NO_PEAK {
                    index_of_chi[chi] = peaks.len();
                    peaks.push(Peak {
                        cells: Vec::new(),
                        max_cell: None,
                    });
                }
                peak_of[cell] = index_of_chi[chi];
                peaks[index_of_chi[chi]].cells.push(cell);
            }
        }
        for peak in &mut peaks {
            // maxi <- which.max(Fs[peaki])
            peak.max_cell =
                which_max(peak.cells.iter().map(|&cell| fs[cell])).map(|maxi| peak.cells[maxi]);
        }

        Ok(Self {
            yeardec,
            tmax,
            span,
            t,
            t_sorted,
            same_time,
            breaks,
            breaks_sorted,
            bin_guess,
            fs,
            peak_of,
            peaks,
            asp: restructured.asp,
            n_lengths,
        })
    }

    /// The score of one parameter set: TropFishR's `lfqFitCurves(lfq, par, agemax,
    /// flagging.out)` (`R/lfqFitCurves.R`, lines 115-219), without plotting.
    ///
    /// Fails where R stops: when the cohorts' anchor times cannot be laid out (an infinite or
    /// NaN `agemax`, as from `K = 0`; a negative number of cohorts; more than 2^31 - 1 of them),
    /// when `Linf` is NaN and a curve is drawn, and when the data has a single length class.
    pub fn fit(&self, par: &GrowthParams, options: FitCurvesOptions) -> Result<FitCurves> {
        let GrowthParams {
            linf,
            k,
            t_anchor,
            c,
            ts,
        } = *par;
        // agemax <- ceiling((1/-par$K)*log(1-((par$Linf*0.95)/par$Linf))): (Linf*0.95)/Linf is
        // not always 0.95. R's log() of a scalar is C's log for x > 0, -Inf at 0 and NaN below,
        // as `c_log`.
        let agemax = options
            .agemax
            .unwrap_or_else(|| ((1.0 / -k) * rnum::c_log(1.0 - (linf * 0.95) / linf)).ceil());

        // ncohort <- agemax + ceiling(diff(range(yeardec)))
        let ncohort = agemax + self.span.ceil();
        // tAs <- seq(floor(tmax-ncohort), floor(tmax), by=1) + (tA.use+1e6)%%1
        let years = seq_by_one((self.tmax - ncohort).floor(), self.tmax.floor())
            .map_err(|reason| Error::InvalidCohortCount { ncohort, reason })?;
        let frac = mod_one(t_anchor + 1e6);
        // tAs <- tAs[which(tAs < tmax)] (drops NaN, from a NaN t_anchor)
        let anchors: Vec<f64> = years
            .values()
            .map(|y| y + frac)
            .filter(|&a| a < self.tmax)
            .collect();
        // ncohort <- length(tAs). With no anchor, R's seq(ncohort) is c(1, 0), but both
        // iterations select no time (tAs[1] is NA, tAs[0] empty), so there are no curves.

        // The curve of each cohort at the times within agemax after its anchor, and the sample
        // of each point (the extra time, max(yeardec) + 0.2, is sample n_samples: never scored).
        let mut points: Vec<(CurvePoint, usize)> = Vec::new();
        for (ct, &anchor) in anchors.iter().enumerate() {
            // rel.age <- t-tAs[ct]; t.use <- which(rel.age <= agemax & rel.age > 0)
            let t_use: Vec<usize> = (0..self.t.len())
                .filter(|&i| {
                    let rel_age = self.t[i] - anchor;
                    rel_age <= agemax && rel_age > 0.0
                })
                .collect();
            if t_use.is_empty() {
                continue;
            }
            // Lt.ct <- VBGF(param = par2, t = t.ct), with par2$t_anchor <- tAs[ct]: exactly the
            // times R passes, since a single time takes C's exp and sin (TECHNICAL.md, "VBGF").
            let t_ct: Vec<f64> = t_use.iter().map(|&i| self.t[i]).collect();
            let vbgf = VbgfParams {
                t_anchor: Some(anchor),
                c,
                ts,
                ..VbgfParams::new(linf, k)
            };
            let lengths = length_at_age(&vbgf, &t_ct)?;
            for ((&i, &t), length) in t_use.iter().zip(&t_ct).zip(lengths) {
                let point = CurvePoint {
                    t,
                    lt: length,
                    cohort: ct,
                    rel_age: t - anchor,
                };
                points.push((point, i));
            }
        }
        // Lt <- Lt[which(Lt$Lt>=0),]: drops negative lengths and NaN
        points.retain(|(p, _)| p.lt >= 0.0);
        let (lt, sample_of): (Vec<CurvePoint>, Vec<usize>) = points.into_iter().unzip();

        // findInterval(..., breaks) stops on NA or unsorted breaks, for the first sample already
        if !self.breaks_sorted {
            return Err(Error::LengthBinsUnsorted);
        }

        let mut hit = self.count_hits(&lt, &sample_of);
        if options.flagging_out {
            self.flag_out(&mut hit);
        } else {
            // hit <- as.numeric(hit > 0)
            for h in &mut hit {
                *h = u32::from(*h > 0);
            }
        }

        // ESP <- sum(Fs * hit, na.rm = TRUE)
        let esp = rnum::sum(
            self.fs
                .iter()
                .zip(&hit)
                .map(|(&f, &h)| f * f64::from(h))
                .filter(|x| !x.is_nan()),
        );
        // fASP <- ESP/lfq$ASP; fESP <- (10^(ESP/lfq$ASP)) /10
        let fasp = esp / self.asp;
        let fesp = rnum::pow(10.0, esp / self.asp) / 10.0;

        let hit = Array2::from_shape_vec((self.n_lengths, self.yeardec.len()).f(), hit)
            .expect("hit has one value per cell");
        Ok(FitCurves {
            lt,
            agemax,
            anchors,
            hit,
            esp,
            fasp,
            fesp,
        })
    }

    /// `hit` before flagging out: per cell (column-major), the number of curve points at the
    /// sample's time within the cell's length bin.
    ///
    /// R, per sample `j`: `bins <- findInterval(Lt$Lt[which(Lt$t == yeardec[j])], breaks)`,
    /// keeps `bins` 1 to `nbin`, and `hit[,j] <- tabulate(bins, nbins = nbin)`.
    fn count_hits(&self, lt: &[CurvePoint], sample_of: &[usize]) -> Vec<u32> {
        let nbin = self.n_lengths;
        let mut hit = vec![0_u32; self.fs.len()];
        for (point, &i) in lt.iter().zip(sample_of) {
            let Some(same_time) = self.same_time.get(i) else {
                continue; // max(yeardec) + 0.2: no sample has that time
            };
            let bin = find_interval(&self.breaks, point.lt);
            if (1..=nbin).contains(&bin) {
                for &j in same_time {
                    hit[(bin - 1) + j * nbin] += 1;
                }
            }
        }
        hit
    }

    /// `flagging.out`: a positive peak hit more than once counts once, at its highest score.
    ///
    /// ```text
    /// hitpeaks <- unique(cohort_peaks[hit > 0]); hitpeaks <- hitpeaks[... hitpeaks != 0]
    /// for(chi in hitpeaks){
    ///   peaki <- which(cohort_peaks == chi)
    ///   if(sum(hit[peaki], na.rm = TRUE) > 1){
    ///     maxi <- which.max(Fs[peaki]); hit[peaki] <- 0; hit[peaki[maxi]] <- 1 } }
    /// ```
    ///
    /// A peak hit exactly once keeps the cell hit, which need not be its highest; cells outside
    /// the peaks keep their counts, so a trough crossed by two curves counts twice.
    fn flag_out(&self, hit: &mut [u32]) {
        let mut seen = vec![false; self.peaks.len()];
        let mut hitpeaks: Vec<usize> = Vec::new();
        for (cell, &h) in hit.iter().enumerate() {
            let chi = self.peak_of[cell];
            if h > 0 && chi != NO_PEAK && !seen[chi] {
                seen[chi] = true;
                hitpeaks.push(chi);
            }
        }
        for chi in hitpeaks {
            self.flag_out_peak(chi, hit);
        }
    }

    /// `flagging.out` for one peak hit: `if(sum(hit[peaki]) > 1) { hit[peaki] <- 0;
    /// hit[peaki[maxi]] <- 1 }`.
    fn flag_out_peak(&self, chi: usize, hit: &mut [u32]) {
        let peak = &self.peaks[chi];
        if peak.cells.iter().map(|&cell| hit[cell]).sum::<u32>() > 1 {
            for &cell in &peak.cells {
                hit[cell] = 0;
            }
            if let Some(max_cell) = peak.max_cell {
                hit[max_cell] = 1;
            }
        }
    }

    /// The score of one parameter set, without the curves and the cells hit:
    /// [`fit`](Self::fit)`(par, options)`'s `esp`, `fasp`, `fesp`, `agemax` and `ncohort`, bit for
    /// bit, with the same errors. For the optimisers, which score thousands of parameter sets.
    ///
    /// It allocates nothing (it reuses buffers kept per thread), computes `sin(2*pi*(t-ts))` once
    /// per sampling time rather than once per cohort, skips the curve points at the last
    /// sampling time plus 0.2 (never scored), finds bins by stepping from an even bin width's
    /// guess, and visits only the cells hit. The floating-point operations that reach the result
    /// are [`fit`](Self::fit)'s, which are R's, in the same order (TECHNICAL.md, "Performance").
    ///
    /// # Errors
    /// As [`fit`](Self::fit).
    pub fn score(&self, par: &GrowthParams, options: FitCurvesOptions) -> Result<FitScore> {
        // Where R stops in VBGF (a NaN Linf) or in findInterval (a single length class), the
        // order of the checks matters: take fit's path, which keeps R's.
        if par.linf.is_nan() || !self.breaks_sorted {
            return self.fit(par, options).map(|fit| FitScore::from(&fit));
        }
        SCRATCH.with(|scratch| match scratch.try_borrow_mut() {
            Ok(mut scratch) => self.score_with(par, options, &mut scratch),
            // only if a fitness function scored from inside another score: not reachable
            Err(_) => self.score_with(par, options, &mut Scratch::default()),
        })
    }

    /// [`score`](Self::score) with the given buffers, for a `Linf` that is not NaN and sorted
    /// breaks.
    fn score_with(
        &self,
        par: &GrowthParams,
        options: FitCurvesOptions,
        scratch: &mut Scratch,
    ) -> Result<FitScore> {
        let GrowthParams {
            linf,
            k,
            t_anchor,
            c,
            ts,
        } = *par;
        // agemax, ncohort and the anchor years as in fit
        let agemax = options
            .agemax
            .unwrap_or_else(|| ((1.0 / -k) * rnum::c_log(1.0 - (linf * 0.95) / linf)).ceil());
        let ncohort = agemax + self.span.ceil();
        let years = seq_by_one((self.tmax - ncohort).floor(), self.tmax.floor())
            .map_err(|reason| Error::InvalidCohortCount { ncohort, reason })?;
        let frac = mod_one(t_anchor + 1e6);

        let Scratch {
            hit,
            hit_bits,
            sin_r,
            sin_c,
            terms,
            peak_seen,
            peak_flagged,
            peak_emitted,
            stamp,
        } = scratch;
        let n_cells = self.fs.len();
        if hit.len() < n_cells {
            hit.resize(n_cells, 0);
            hit_bits.resize(n_cells.div_ceil(64), 0);
        }
        // sin(2*pi*(t-ts)) at each sampling time, R's (several times in a cohort) and C's (one).
        // VBGF computes it per cohort, from the same t and ts, so the same doubles.
        let vbgf_par = |anchor: f64| VbgfParams {
            t_anchor: Some(anchor),
            c,
            ts,
            ..VbgfParams::new(linf, k)
        };
        let sin_arg = Vbgf::new(&vbgf_par(0.0));
        // C = 0: no sine changes a length (Vbgf::seasonal_terms_zero)
        let no_season = Vbgf::seasonal_terms_zero(&vbgf_par(0.0));
        sin_r.clear();
        sin_c.clear();
        for &t in &self.yeardec {
            let arg = sin_arg.sin_arg(t);
            let (r, c) = if no_season && arg.is_finite() {
                (0.0, 0.0)
            } else {
                rnum::sin_r_and_c(arg)
            };
            sin_r.push(r);
            sin_c.push(c);
        }

        // hit: the curve points counted per cell, as fit's count_hits; hit_bits marks the cells
        // hit, so they are visited in column-major order without sorting.
        let nbin = self.n_lengths;
        let mut n_anchors = 0;
        for anchor in years.values().map(|y| y + frac).filter(|&a| a < self.tmax) {
            n_anchors += 1;
            // t.use <- which(rel.age <= agemax & rel.age > 0), over the sampling times and
            // max(yeardec) + 0.2: its length decides R's or C's exp and sin. rel.age = t - tAs[ct]
            // never decreases with t, so the times in use are a run of the sorted times.
            // (!(rel.age > 0), written for NaN)
            let first = self.t_sorted.partition_point(|&(t, _)| {
                let rel_age = t - anchor;
                rel_age.is_nan() || rel_age <= 0.0
            });
            let end = self
                .t_sorted
                .partition_point(|&(t, _)| t - anchor <= agemax);
            let n_use = end.saturating_sub(first);
            if n_use == 0 {
                continue;
            }
            let vbgf = Vbgf::new_skipping_zero_season(&vbgf_par(anchor));
            for &(t, i) in &self.t_sorted[first..end] {
                // The sampling times only: the point at max(yeardec) + 0.2 is never scored.
                if i == sin_r.len() {
                    continue;
                }
                // C's exp and sin for a cohort with a single time, R's for several
                let lt = if n_use == 1 {
                    vbgf.length(t, sin_c[i], rnum::c_exp)
                } else {
                    vbgf.length(t, sin_r[i], rnum::exp)
                };
                // Lt[which(Lt$Lt>=0),], then the bins 1 to nbin of findInterval
                if lt.is_nan() || lt < 0.0 {
                    continue;
                }
                let bin = self.find_bin(lt);
                if (1..=nbin).contains(&bin) {
                    for &j in &self.same_time[i] {
                        let cell = (bin - 1) + j * nbin;
                        hit[cell] += 1;
                        hit_bits[cell / 64] |= 1 << (cell % 64);
                    }
                }
            }
        }

        // flagging.out: which peaks hit more than once count once, at their highest score.
        // Each peak is looked at once; the order does not matter, the peaks share no cell.
        let flagging_out = options.flagging_out;
        if flagging_out {
            if peak_seen.len() < self.peaks.len() {
                peak_seen.resize(self.peaks.len(), 0);
                peak_flagged.resize(self.peaks.len(), 0);
                peak_emitted.resize(self.peaks.len(), 0);
            }
            *stamp = stamp.wrapping_add(1);
            if *stamp == 0 {
                peak_seen.fill(0);
                peak_flagged.fill(0);
                peak_emitted.fill(0);
                *stamp = 1;
            }
            for cell in set_bits(hit_bits) {
                let chi = self.peak_of[cell];
                if chi != NO_PEAK && peak_seen[chi] != *stamp {
                    peak_seen[chi] = *stamp;
                    // if(sum(hit[peaki], na.rm = TRUE) > 1)
                    let peaki = &self.peaks[chi].cells;
                    if peaki.iter().map(|&cell| hit[cell]).sum::<u32>() > 1 {
                        peak_flagged[chi] = *stamp;
                    }
                }
            }
        }

        // ESP <- sum(Fs * hit, na.rm = TRUE), column by column. Only the non-zero terms are
        // summed: a cell with hit 0 adds 0 (or NaN, removed), which changes no compensated sum.
        // A peak flagged out has hit 0 but at its highest cell (hit[peaki] <- 0;
        // hit[peaki[maxi]] <- 1): that cell's term goes in where the peak's first hit cell is,
        // which is its place in column-major order among the non-zero terms, since the cells of
        // a peak are a run of one sample and the cells hit within the run all have hit 0 now.
        terms.clear();
        for cell in set_bits(hit_bits) {
            let chi = self.peak_of[cell];
            if flagging_out && chi != NO_PEAK && peak_flagged[chi] == *stamp {
                if peak_emitted[chi] != *stamp {
                    peak_emitted[chi] = *stamp;
                    if let Some(max_cell) = self.peaks[chi].max_cell {
                        terms.push(self.fs[max_cell] * f64::from(1_u32));
                    }
                }
            } else {
                // without flagging.out, hit <- as.numeric(hit > 0)
                let h = if flagging_out {
                    hit[cell]
                } else {
                    u32::from(hit[cell] > 0)
                };
                terms.push(self.fs[cell] * f64::from(h));
            }
            hit[cell] = 0;
        }
        hit_bits.fill(0);
        let esp = rnum::sum(terms.iter().copied().filter(|x| !x.is_nan()));

        let fasp = esp / self.asp;
        let fesp = rnum::pow(10.0, esp / self.asp) / 10.0;
        Ok(FitScore {
            esp,
            fasp,
            fesp,
            agemax,
            ncohort: n_anchors,
        })
    }
}

impl FitCurvesData {
    /// [`find_interval`]`(breaks, x)` for sorted breaks: the number of limits at or below `x`,
    /// found by stepping from where an even bin width puts `x` rather than by bisection. Exact for
    /// any sorted limits (uneven bins take more steps); NaN gives 0, as `find_interval`.
    fn find_bin(&self, x: f64) -> usize {
        let breaks = &self.breaks;
        let (first, per_unit) = self.bin_guess;
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // clamped; NaN is 0
        let mut bin = ((x - first) * per_unit).floor().clamp(0.0, 1e9) as usize;
        bin = bin.min(breaks.len());
        while bin < breaks.len() && breaks[bin] <= x {
            bin += 1;
        }
        while bin > 0 && breaks[bin - 1] > x {
            bin -= 1;
        }
        bin
    }
}

/// The buffers of [`FitCurvesData::score`], kept per thread between calls.
#[derive(Debug, Default)]
struct Scratch {
    /// `hit`, per cell; all 0 between calls.
    hit: Vec<u32>,
    /// A bit per cell, set where `hit` is not 0; all 0 between calls.
    hit_bits: Vec<u64>,
    /// R's `sin(2*pi*(t-ts))` at each sampling time.
    sin_r: Vec<f64>,
    /// C's `sin(2*pi*(t-ts))` at each sampling time.
    sin_c: Vec<f64>,
    /// The non-zero terms of `ESP`'s sum, in column-major order.
    terms: Vec<f64>,
    /// Per peak, the `stamp` of the last call that looked at it,
    peak_seen: Vec<u32>,
    /// that flagged it out,
    peak_flagged: Vec<u32>,
    /// and that added its term to `ESP` after flagging it out.
    peak_emitted: Vec<u32>,
    /// The current call's stamp.
    stamp: u32,
}

/// The positions of the set bits of `words`, in increasing order.
fn set_bits(words: &[u64]) -> impl Iterator<Item = usize> + '_ {
    words.iter().enumerate().flat_map(|(w, &word)| {
        let mut word = word;
        std::iter::from_fn(move || {
            (word != 0).then(|| {
                let bit = word.trailing_zeros() as usize;
                word &= word - 1;
                w * 64 + bit
            })
        })
    })
}

thread_local! {
    static SCRATCH: RefCell<Scratch> = RefCell::new(Scratch::default());
}

/// [`FitCurvesData::new`] and [`FitCurvesData::fit`] in one: TropFishR's
/// `lfqFitCurves(lfq, par, agemax, flagging.out)`, for `restructured`, the
/// [`lfq_restructure`](crate::elefan::lfq_restructure) of `lfq`.
///
/// To score many parameter sets of the same data, build the [`FitCurvesData`] once.
pub fn lfq_fit_curves(
    lfq: &LfqData,
    restructured: &Restructured,
    par: &GrowthParams,
    options: FitCurvesOptions,
) -> Result<FitCurves> {
    FitCurvesData::new(lfq, restructured)?.fit(par, options)
}

/// `breaks`: the limits of the length bins, from the mid-lengths (lines 171-174). Each bin
/// reaches halfway to its neighbours, and the first and last as far out as their inner
/// neighbour, so uneven bins are allowed:
///
/// ```text
/// bin.width <- diff(lfq$midLengths)
/// bin.lower <- lfq$midLengths - (c(bin.width[1], bin.width)/2)
/// bin.upper <- lfq$midLengths + (c(bin.width, bin.width[length(bin.width)])/2)
/// breaks <- c(bin.lower, bin.upper[nbin])
/// ```
///
/// With one length class, `bin.width` is empty and both limits are NA (NaN here).
fn length_breaks(mid: &[f64]) -> Vec<f64> {
    let bin_width: Vec<f64> = mid.windows(2).map(|w| w[1] - w[0]).collect();
    let first = bin_width.first().copied().unwrap_or(f64::NAN);
    let last = bin_width.last().copied().unwrap_or(f64::NAN);
    let mut breaks: Vec<f64> = mid
        .iter()
        .enumerate()
        .map(|(i, &m)| m - (if i == 0 { first } else { bin_width[i - 1] }) / 2.0)
        .collect();
    breaks.push(mid.last().map_or(f64::NAN, |&m| m + last / 2.0));
    breaks
}

/// R's `findInterval(x, vec)` with its defaults, for sorted `vec` without NA: the number of
/// elements of `vec` at or below `x` (0 below the first, `vec.len()` at or above the last), so
/// the intervals are closed on the left. NaN, which R maps to NA, gives 0 here; the points
/// scored have no NaN.
fn find_interval(vec: &[f64], x: f64) -> usize {
    vec.partition_point(|&v| v <= x)
}

/// R's `which.max`: the index of the first maximum, ignoring NaN; `None` if there is none.
fn which_max(xs: impl Iterator<Item = f64>) -> Option<usize> {
    let mut best: Option<(usize, f64)> = None;
    for (i, x) in xs.enumerate() {
        if !x.is_nan() && best.is_none_or(|(_, b)| x > b) {
            best = Some((i, x));
        }
    }
    best.map(|(i, _)| i)
}

/// R's `x %% 1` for doubles (R 4.6.1, `arithmetic.c`: `myfmod`), for `x = t_anchor + 1e6`.
///
/// `myfmod(x, 1)` computes `tmp = x - floor(x)` in long double, then `tmp - floorl(tmp)`: the
/// exact `x - floor(x)`, rounded once to double. Here `x - floor(x)` rounds once too, to the
/// same double, and is below 1 unless `x` is a negative number of magnitude below 2^-53; a sum
/// `t_anchor + 1e6` is never that (it is 0 or at least 2^-33 in magnitude). Infinite and NaN `x`
/// give NaN, as in R.
fn mod_one(x: f64) -> f64 {
    x - x.floor()
}

/// R's `seq(from, to, by = 1)` for the whole-number doubles `lfqFitCurves` passes
/// (`seq.default`, R 4.6.1, `src/library/base/R/seq.R`), with its three ways to stop.
///
/// `from` and `to` are whole numbers or infinite, and `to` is finite (`floor(tmax)`), so the
/// sequence is `from, from + 1, ..., to` ([`SeqByOne::values`]).
fn seq_by_one(from: f64, to: f64) -> std::result::Result<SeqByOne, CohortSeqError> {
    // if (!missing(from) && !is.finite(from)) stop("'from' must be a finite number")
    if !from.is_finite() || !to.is_finite() {
        return Err(CohortSeqError::NotFinite);
    }
    // del <- to - from; if(del == 0 && to == 0) return(to)
    let del = to - from;
    if del == 0.0 && to == 0.0 {
        return Ok(SeqByOne::only(to));
    }
    // n <- del/by; if(n < 0L) stop("wrong sign in 'by' argument")
    let n = del / 1.0;
    if n < 0.0 {
        return Err(CohortSeqError::WrongSign);
    }
    // if(n > .Machine$integer.max) stop("'by' argument is much too small")
    if n > f64::from(i32::MAX) {
        return Err(CohortSeqError::TooMany);
    }
    // if (abs(del)/max(abs(to), abs(from)) < 100*.Machine$double.eps) return(from)
    if del.abs() / to.abs().max(from.abs()) < 100.0 * f64::EPSILON {
        return Ok(SeqByOne::only(from));
    }
    // n <- as.integer(n + 1e-10)
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // 0 <= n <= 2^31 - 1
    let n = (n + 1e-10) as u32;
    Ok(SeqByOne {
        from,
        to,
        n,
        only: None,
    })
}

/// The sequence [`seq_by_one`] gives, without allocating it.
#[derive(Debug, Clone, Copy, PartialEq)]
struct SeqByOne {
    from: f64,
    to: f64,
    n: u32,
    /// The single value of R's early returns.
    only: Option<f64>,
}

impl SeqByOne {
    fn only(value: f64) -> Self {
        Self {
            from: value,
            to: value,
            n: 0,
            only: Some(value),
        }
    }

    /// `from + (0L:n) * by`, then `pmin(x, to)`; or the single value.
    fn values(self) -> impl Iterator<Item = f64> {
        let Self { from, to, n, only } = self;
        (0..=n).map(move |i| only.unwrap_or_else(|| (from + f64::from(i) * 1.0).min(to)))
    }
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant: these check bit-for-bit results
mod tests {
    use super::*;
    use crate::elefan::{RestructureOptions, lfq_restructure};
    use crate::rnum::CMath;

    /// `reference/input/mock.csv`, worked by hand in TECHNICAL.md ("lfqRestructure" and
    /// "lfqFitCurves").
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

    /// synLFQ5, as the reference case `fitcurves_example` passes it to R.
    const SYNLFQ5_CSV: &str =
        include_str!("../../../../reference/output/fitcurves/fitcurves_example/input.csv");

    fn data(csv: &str, ma: usize) -> (LfqData, FitCurvesData) {
        let lfq = LfqData::from_csv_str(csv).unwrap();
        let rs = lfq_restructure(
            &lfq,
            RestructureOptions {
                ma,
                addl_sqrt: false,
            },
        )
        .unwrap();
        let data = FitCurvesData::new(&lfq, &rs).unwrap();
        (lfq, data)
    }

    fn mock() -> FitCurvesData {
        data(MOCK_CSV, 3).1
    }

    /// The nonzero cells of `hit`, as (row, column, count).
    fn hit_cells(hit: &Array2<u32>) -> Vec<(usize, usize, u32)> {
        let mut cells: Vec<_> = hit
            .indexed_iter()
            .filter(|&(_, &h)| h > 0)
            .map(|((i, j), &h)| (i, j, h))
            .collect();
        cells.sort_by_key(|&(i, j, _)| (j, i));
        cells
    }

    #[test]
    fn mock_matches_the_hand_calculation() {
        // Linf = 20, K = 1, t_anchor = 0.5 (reference case fitcurves_mock). agemax =
        // ceiling(-log(1 - 19/20)) = ceiling(2.996) = 3; the samples span 0.16 years, so 4
        // cohorts, anchored at 2020.5 to 2023.5 (2024.5 is after the last sample, 2024.2).
        let fit = mock()
            .fit(
                &GrowthParams::new(20.0, 1.0, 0.5),
                FitCurvesOptions::default(),
            )
            .unwrap();
        assert_eq!(fit.agemax, 3.0);
        assert_eq!(fit.anchors, [2020.5, 2021.5, 2022.5, 2023.5]);
        // The 2020.5 cohort is older than agemax at every time. The 2021.5 cohort is longer
        // than 17 (the last limit) at every time, the 2023.5 cohort shorter than 10 (the first)
        // on the first two dates. Four points per cohort with the extra time, 2024.4.
        assert_eq!(fit.lt.len(), 12);
        assert!(fit.lt.iter().all(|p| p.cohort >= 1));
        // Hits: 2024-01-15 at 15.5 (cohort 2022.5, 15.70); 2024-02-15 at 16.5 (16.05);
        // 2024-03-15 at 16.5 (16.35) and at 10.5 (cohort 2023.5, 10.09).
        assert_eq!(
            hit_cells(&fit.hit),
            [(5, 0, 1), (6, 1, 1), (0, 2, 1), (6, 2, 1)]
        );
        // ESP = 17/52 + 0 + 257/442 + 12/221 = 851/884; ASP = 1735/884.
        assert!((fit.esp - 851.0 / 884.0).abs() <= 1e-15);
        assert!((fit.fasp - 851.0 / 1735.0).abs() <= 1e-15);
        assert!((fit.fesp - 10_f64.c_pow(851.0 / 1735.0) / 10.0).abs() <= 1e-15);
        assert_eq!(fit.rn_max(), fit.fesp);
        assert_eq!(fit.ncohort(), 4);
    }

    #[test]
    fn flagging_out_counts_a_peak_once_at_its_highest_score() {
        let data = mock();
        let n = 7; // cells are column-major: row + 7 * column
        // The third sample's peak at 15.5 and 16.5 (199/221 and 12/221), hit in both cells:
        // counted once, at 15.5.
        let mut hit = vec![0; 21];
        hit[5 + 2 * n] = 1;
        hit[6 + 2 * n] = 1;
        data.flag_out(&mut hit);
        assert_eq!((hit[5 + 2 * n], hit[6 + 2 * n]), (1, 0));
        // Hit once, at 16.5 only: kept there, although 15.5 scores higher.
        let mut hit = vec![0; 21];
        hit[6 + 2 * n] = 1;
        data.flag_out(&mut hit);
        assert_eq!((hit[5 + 2 * n], hit[6 + 2 * n]), (0, 1));
        // Hit twice in one cell: once, moved to the highest cell.
        let mut hit = vec![0; 21];
        hit[6 + 2 * n] = 2;
        data.flag_out(&mut hit);
        assert_eq!((hit[5 + 2 * n], hit[6 + 2 * n]), (1, 0));
        // A trough (-25123/162877, at 14.5) hit twice still counts twice.
        let mut hit = vec![0; 21];
        hit[4 + 2 * n] = 2;
        data.flag_out(&mut hit);
        assert_eq!(hit[4 + 2 * n], 2);
    }

    #[test]
    fn without_flagging_out_every_cell_hit_counts_once() {
        let (lfq, _) = data(SYNLFQ5_CSV, 11);
        let rs = lfq_restructure(
            &lfq,
            RestructureOptions {
                ma: 11,
                addl_sqrt: false,
            },
        )
        .unwrap();
        let par = GrowthParams {
            c: 0.75,
            ts: 0.5,
            ..GrowthParams::new(80.0, 0.5, 0.25)
        };
        let options = FitCurvesOptions {
            agemax: None,
            flagging_out: false,
        };
        let fit = lfq_fit_curves(&lfq, &rs, &par, options).unwrap();
        assert!(fit.hit.iter().all(|&h| h <= 1));
        let esp: f64 = rs
            .rcounts
            .iter()
            .zip(&fit.hit)
            .map(|(&f, &h)| f * f64::from(h))
            .sum();
        assert!((fit.esp - esp).abs() <= 1e-12);
    }

    #[test]
    fn the_true_curve_of_synlfq5_scores_above_a_wrong_one() {
        // test-lfq.R: synLFQ5 was simulated with Linf = 80, K = 0.5, t_anchor = 0.25.
        let (_, data) = data(SYNLFQ5_CSV, 11);
        let options = FitCurvesOptions::default();
        let truth = data
            .fit(&GrowthParams::new(80.0, 0.5, 0.25), options)
            .unwrap();
        let wrong = data
            .fit(&GrowthParams::new(60.0, 1.0, 0.7), options)
            .unwrap();
        assert!(truth.fesp > wrong.fesp);
        assert!(truth.fesp > 0.0 && truth.fesp <= 1.0);
    }

    #[test]
    fn uneven_bins_reach_halfway_to_their_neighbours() {
        assert_eq!(
            length_breaks(&[1.0, 2.0, 4.0, 7.0]),
            [0.5, 1.5, 3.0, 5.5, 8.5]
        );
        assert_eq!(length_breaks(&[10.5, 11.5]), [10.0, 11.0, 12.0]);
        // One length class: no width, so NA limits, which findInterval refuses.
        assert!(length_breaks(&[10.5]).iter().all(|b| b.is_nan()));
    }

    /// `score` against `fit`: every double bit for bit, or the same error.
    fn assert_score_is_fit(data: &FitCurvesData, par: &GrowthParams, options: FitCurvesOptions) {
        let bits = |s: &FitScore| {
            (
                s.esp.to_bits(),
                s.fasp.to_bits(),
                s.fesp.to_bits(),
                s.agemax.to_bits(),
                s.ncohort,
            )
        };
        match (data.score(par, options), data.fit(par, options)) {
            (Ok(score), Ok(fit)) => assert_eq!(
                bits(&score),
                bits(&FitScore::from(&fit)),
                "{par:?} {options:?}: {score:?}"
            ),
            // Debug, not ==: an error can hold a NaN
            (Err(a), Err(b)) => {
                assert_eq!(format!("{a:?}"), format!("{b:?}"), "{par:?} {options:?}")
            }
            (a, b) => panic!("{par:?} {options:?}: score {a:?}, fit {b:?}"),
        }
    }

    #[test]
    fn score_is_fit_bit_for_bit() {
        use crate::rrandom::RRng;
        // Random parameter sets, wide enough to reach every path: no curve, a single time in a
        // cohort (C's exp and sin), negative lengths (C > 1), anchors outside 0 to 1, C = 0 (the
        // sines skipped), flagging out or not, a given agemax, and the errors.
        let mut rng = RRng::set_seed(14).unwrap();
        let unordered = "length,2024-03-15,2024-01-15,2024-03-15,2023-11-02
            10.5,1,0,3,0
11.5,2,5,0,1
12.5,4,7,0,6
13.5,2,0,1,2
14.5,0,1,1,0
";
        for (csv, ma) in [(MOCK_CSV, 3), (SYNLFQ5_CSV, 11), (unordered, 3)] {
            let (lfq, data) = data(csv, ma);
            let max_length = lfq.mid_lengths()[lfq.n_lengths() - 1];
            for set in 0..400 {
                let seasonal = set % 3 != 0;
                let par = GrowthParams {
                    linf: rng.runif(0.5, 1.5) * max_length,
                    k: rng.runif(0.05, 2.0),
                    t_anchor: rng.runif(-1.5, 2.5),
                    c: if seasonal { rng.runif(0.0, 1.6) } else { 0.0 },
                    ts: if seasonal { rng.runif(0.0, 1.0) } else { 0.0 },
                };
                for agemax in [None, Some(rng.runif(0.1, 6.0)), Some(3.0)] {
                    for flagging_out in [true, false] {
                        assert_score_is_fit(
                            &data,
                            &par,
                            FitCurvesOptions {
                                agemax,
                                flagging_out,
                            },
                        );
                    }
                }
            }
            // R's stops, and the edges of seq() and the times
            for par in [
                GrowthParams::new(f64::NAN, 0.5, 0.2),
                GrowthParams::new(20.0, 0.0, 0.2),
                GrowthParams::new(20.0, -0.5, 0.2),
                GrowthParams::new(20.0, 1e-12, 0.2),
                GrowthParams::new(20.0, 0.5, f64::NAN),
                GrowthParams::new(20.0, f64::INFINITY, 0.2),
                GrowthParams::new(1e-3, 0.5, 0.2),
                GrowthParams {
                    c: 0.5,
                    ts: f64::INFINITY,
                    ..GrowthParams::new(20.0, 0.5, 0.2)
                },
                GrowthParams {
                    c: 0.0,
                    ts: 1e308,
                    ..GrowthParams::new(20.0, 0.5, 0.2)
                },
            ] {
                for agemax in [None, Some(2.0), Some(f64::NAN), Some(-1.0)] {
                    for flagging_out in [true, false] {
                        assert_score_is_fit(
                            &data,
                            &par,
                            FitCurvesOptions {
                                agemax,
                                flagging_out,
                            },
                        );
                    }
                }
            }
        }
        // One length class: R stops in findInterval
        let (_, one) = data_one_class();
        assert_score_is_fit(
            &one,
            &GrowthParams::new(20.0, 0.5, 0.2),
            FitCurvesOptions::default(),
        );
    }

    #[test]
    fn find_bin_is_find_interval() {
        let (_, even) = data(SYNLFQ5_CSV, 11);
        let uneven = FitCurvesData::new(
            &LfqData::from_csv_str(
                "length,2024-01-15
10,1
11,2
13,0
17.5,1
18,2
",
            )
            .unwrap(),
            &lfq_restructure(
                &LfqData::from_csv_str(
                    "length,2024-01-15
10,1
11,2
13,0
17.5,1
18,2
",
                )
                .unwrap(),
                RestructureOptions {
                    ma: 3,
                    addl_sqrt: false,
                },
            )
            .unwrap(),
        )
        .unwrap();
        for data in [&even, &uneven] {
            let (lo, hi) = (data.breaks[0], data.breaks[data.breaks.len() - 1]);
            let mut xs: Vec<f64> = data.breaks.clone();
            xs.extend(
                data.breaks
                    .iter()
                    .flat_map(|&b| [b.next_up(), b.next_down()]),
            );
            xs.extend((0..=2000).map(|i| lo - 3.0 + f64::from(i) * (hi - lo + 6.0) / 2000.0));
            xs.extend([
                0.0,
                -0.0,
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::NAN,
                1e300,
                -1e300,
            ]);
            for x in xs {
                assert_eq!(data.find_bin(x), find_interval(&data.breaks, x), "x = {x}");
            }
        }
    }

    #[test]
    fn find_interval_is_closed_on_the_left() {
        let breaks = [10.0, 11.0, 12.0];
        assert_eq!(find_interval(&breaks, 9.99), 0);
        assert_eq!(find_interval(&breaks, 10.0), 1);
        assert_eq!(find_interval(&breaks, 10.99), 1);
        assert_eq!(find_interval(&breaks, 11.0), 2);
        assert_eq!(find_interval(&breaks, 12.0), 3); // beyond the last bin: dropped
        assert_eq!(find_interval(&breaks, f64::INFINITY), 3);
    }

    #[test]
    fn which_max_takes_the_first_maximum() {
        assert_eq!(which_max([1.0, 3.0, 2.0, 3.0].into_iter()), Some(1));
        assert_eq!(which_max([f64::NAN, 1.0].into_iter()), Some(1));
        assert_eq!(which_max(std::iter::empty()), None);
    }

    #[test]
    fn t_anchor_keeps_only_its_fraction_less_about_20_bits() {
        // (t_anchor + 1e6) %% 1: the sum rounds to a multiple of 2^-33.
        assert_eq!(mod_one(0.25 + 1e6), 0.25);
        assert_ne!(mod_one(0.1 + 1e6), 0.1);
        assert_eq!(mod_one(0.1 + 1e6), 0.099_999_999_976_716_94);
        assert_eq!(mod_one(-0.3 + 1e6), mod_one(0.7 + 1e6));
        assert!(mod_one(f64::NAN).is_nan() && mod_one(f64::INFINITY).is_nan());
    }

    #[test]
    fn seq_follows_r() {
        let seq_by_one = |from, to| seq_by_one(from, to).map(|s| s.values().collect::<Vec<_>>());
        assert_eq!(
            seq_by_one(2000.0, 2003.0),
            Ok(vec![2000.0, 2001.0, 2002.0, 2003.0])
        );
        assert_eq!(seq_by_one(2003.0, 2003.0), Ok(vec![2003.0]));
        assert_eq!(seq_by_one(0.0, 0.0), Ok(vec![0.0]));
        assert_eq!(
            seq_by_one(f64::NEG_INFINITY, 2003.0),
            Err(CohortSeqError::NotFinite)
        );
        assert_eq!(seq_by_one(f64::NAN, 2003.0), Err(CohortSeqError::NotFinite));
        assert_eq!(seq_by_one(2004.0, 2003.0), Err(CohortSeqError::WrongSign));
        assert_eq!(seq_by_one(-3e12, 2003.0), Err(CohortSeqError::TooMany));
    }

    #[test]
    fn default_agemax_is_the_age_at_95_percent_of_linf() {
        let data = mock();
        let fit = |linf: f64, k: f64| {
            data.fit(
                &GrowthParams::new(linf, k, 0.5),
                FitCurvesOptions::default(),
            )
            .unwrap()
            .agemax
        };
        // -log(0.05) = 2.996
        assert_eq!(fit(20.0, 1.0), 3.0);
        assert_eq!(fit(20.0, 0.5), 6.0);
        assert_eq!(fit(20.0, 2.0), 2.0);
        // An agemax given is used as it is, fractions too.
        let given = data
            .fit(
                &GrowthParams::new(20.0, 1.0, 0.5),
                FitCurvesOptions {
                    agemax: Some(1.5),
                    flagging_out: true,
                },
            )
            .unwrap();
        assert_eq!(given.agemax, 1.5);
        assert!(given.lt.iter().all(|p| p.rel_age <= 1.5));
    }

    #[test]
    fn a_relative_age_of_0_is_not_a_curve_point() {
        // synLFQ5 samples on 2006-01-01, 2007-01-01 and 2008-01-01; with t_anchor = 0 the
        // cohorts are anchored there, and those times are not on their own curve.
        let (_, data) = data(SYNLFQ5_CSV, 11);
        let fit = data
            .fit(
                &GrowthParams::new(80.0, 0.5, 0.0),
                FitCurvesOptions::default(),
            )
            .unwrap();
        assert!(fit.anchors.contains(&2007.0));
        assert!(fit.lt.iter().all(|p| p.rel_age > 0.0));
    }

    #[test]
    fn negative_lengths_are_dropped() {
        // C > 1: the curve shrinks at times, below 0 shortly after its anchor.
        let (_, data) = data(SYNLFQ5_CSV, 11);
        let par = GrowthParams {
            c: 2.0,
            ts: 0.9,
            ..GrowthParams::new(80.0, 0.5, 0.25)
        };
        let fit = data.fit(&par, FitCurvesOptions::default()).unwrap();
        let without = data
            .fit(
                &GrowthParams::new(80.0, 0.5, 0.25),
                FitCurvesOptions::default(),
            )
            .unwrap();
        assert!(fit.lt.len() < without.lt.len());
        assert!(fit.lt.iter().all(|p| p.lt >= 0.0));
    }

    #[test]
    fn no_anchor_before_the_last_sample_scores_0() {
        // t_anchor NaN: no anchor is kept (R: seq(ncohort) is then c(1, 0), and neither
        // iteration draws a curve).
        let fit = mock()
            .fit(
                &GrowthParams::new(20.0, 1.0, f64::NAN),
                FitCurvesOptions::default(),
            )
            .unwrap();
        assert_eq!((fit.ncohort(), fit.lt.len(), fit.esp), (0, 0, 0.0));
        assert_eq!(fit.fesp, 0.1);
    }

    #[test]
    fn errors_are_rs_stops() {
        let data = mock();
        let options = FitCurvesOptions::default();
        // K = 0: agemax is Inf, and seq() needs a finite start.
        assert!(matches!(
            data.fit(&GrowthParams::new(20.0, 0.0, 0.5), options),
            Err(Error::InvalidCohortCount {
                reason: CohortSeqError::NotFinite,
                ..
            })
        ));
        assert!(matches!(
            data.fit(&GrowthParams::new(20.0, 1e-12, 0.5), options),
            Err(Error::InvalidCohortCount {
                reason: CohortSeqError::TooMany,
                ..
            })
        ));
        let negative = FitCurvesOptions {
            agemax: Some(-5.0),
            flagging_out: true,
        };
        assert!(matches!(
            data.fit(&GrowthParams::new(20.0, 1.0, 0.5), negative),
            Err(Error::InvalidCohortCount {
                reason: CohortSeqError::WrongSign,
                ..
            })
        ));
        // Linf NaN with agemax given: VBGF stops.
        let given = FitCurvesOptions {
            agemax: Some(3.0),
            flagging_out: true,
        };
        assert_eq!(
            data.fit(&GrowthParams::new(f64::NAN, 1.0, 0.5), given),
            Err(Error::MissingLinf)
        );
        // One length class: findInterval refuses the NA bin limits.
        let (_, one) = data_one_class();
        assert_eq!(
            one.fit(&GrowthParams::new(20.0, 0.5, 0.3), options),
            Err(Error::LengthBinsUnsorted)
        );
    }

    fn data_one_class() -> (LfqData, FitCurvesData) {
        data("length,2024-01-15,2024-02-15\n10.5,3,4\n", 5)
    }

    #[test]
    fn restructured_data_of_another_shape_is_an_error() {
        let (lfq, _) = data(MOCK_CSV, 3);
        let small = LfqData::from_csv_str("length,2024-01-15\n10.5,1\n11.5,3\n").unwrap();
        let rs = lfq_restructure(&small, RestructureOptions::default()).unwrap();
        assert!(matches!(
            FitCurvesData::new(&lfq, &rs),
            Err(Error::ShapeMismatch { .. })
        ));
    }
}
