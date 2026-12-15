//! ELEFAN's response surface analysis and K-scan: TropFishR's `ELEFAN` (`R/ELEFAN.R` at the
//! pinned commit), without its plots; its progress bar is a hook ([`elefan_with_progress`]).
//!
//! `ELEFAN` scores a grid of `Linf` and `K` values (one `Linf` for a K-scan). In each cell it
//! finds `t_anchor`, either with R's `optimise` on the score (`method = "optimise"`) or by
//! making the curve pass through a chosen length bin (`method = "cross"`, as FiSAT II does), and
//! keeps the best cell. It draws no random numbers, so it matches R exactly. The Rust keeps R's
//! variable names in comments, and R's order of operations; TECHNICAL.md, "ELEFAN", lists the R
//! behaviours reproduced on purpose.

use std::f64::consts::PI;
use std::ops::ControlFlow;

use chrono::NaiveDate;
use ndarray::Array2;

use crate::elefan::{
    FitCurvesData, FitCurvesOptions, GrowthParams, RestructureOptions, Restructured,
    lfq_restructure,
};
use crate::error::{CohortSeqError, Error, Result};
use crate::lfq::{LfqData, date_to_year_decimal};
use crate::par::{self, Evaluation};
use crate::rformat::{as_character, as_numeric};
use crate::{rnum, roptim};

/// How `ELEFAN` finds `t_anchor` in each cell: its `method` argument.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum TAnchorMethod {
    /// `method = "optimise"` (the default): the `t_anchor` in `[0, 1]` that maximises the score,
    /// by R's `optimise` with `tol = 0.001`.
    Optimise,
    /// `method = "cross"`: the `t_anchor` (to 0.01 years) whose curve passes closest to a length
    /// bin, as in FiSAT II.
    Cross(CrossBin),
}

/// The bin the curves cross with [`TAnchorMethod::Cross`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CrossBin {
    /// `cross.date` and `cross.midLength`: a date and a length, which need not be a sampling date
    /// or a mid-length.
    At {
        /// `cross.date`.
        date: NaiveDate,
        /// `cross.midLength`.
        mid_length: f64,
    },
    /// `cross.max = TRUE`: the bin with the highest restructured score (the first, in
    /// column-major order, if several tie).
    Max,
}

/// The arguments of [`elefan`], with TropFishR's defaults.
#[derive(Debug, Clone, PartialEq)]
pub struct ElefanOptions {
    /// `Linf_fix`: a K-scan with this `Linf` only. Default `None` (R's `NA`; a NaN counts as
    /// `None`, as in R).
    pub linf_fix: Option<f64>,
    /// `Linf_range`: the `Linf` values. Default `None`: the largest mid-length plus or minus 5, by
    /// 1 (R also takes the default when the first value is NaN, or the vector empty).
    pub linf_range: Option<Vec<f64>>,
    /// `K_range`: the `K` values. Default `None`: `exp(seq(log(0.1), log(10), length.out =
    /// 100))` ([`default_k_range`]).
    pub k_range: Option<Vec<f64>>,
    /// `C`: the amplitude of the seasonal oscillation. Default 0.
    pub c: f64,
    /// `ts`: the onset of the oscillation. Default 0.
    pub ts: f64,
    /// `MA` and `addl.sqrt` of [`lfq_restructure`]. Default 5 and `false`.
    pub restructure: RestructureOptions,
    /// `agemax`: the oldest relative age drawn. Default `None`: from `Linf` and `K` in each cell.
    pub agemax: Option<f64>,
    /// `flagging.out`. Default `true`.
    pub flagging_out: bool,
    /// `method`, with `cross.date`, `cross.midLength` and `cross.max`. Default
    /// [`TAnchorMethod::Optimise`].
    pub method: TAnchorMethod,
}

impl Default for ElefanOptions {
    fn default() -> Self {
        Self {
            linf_fix: None,
            linf_range: None,
            k_range: None,
            c: 0.0,
            ts: 0.0,
            restructure: RestructureOptions::default(),
            agemax: None,
            flagging_out: true,
            method: TAnchorMethod::Optimise,
        }
    }
}

/// The growth parameters `ELEFAN` estimates: its `par` list.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ElefanPar {
    /// `Linf`: read back from the column name of the best cell, so rounded to 15 significant
    /// digits (`11.1111111111111` for the grid value `10 + 10/9`).
    pub linf: f64,
    /// `K`: read back from the row name of the best cell, which is rounded to 2 decimals.
    pub k: f64,
    /// `t_anchor`: the best cell's, rounded to 15 significant digits.
    pub t_anchor: f64,
    /// `C`, as given.
    pub c: f64,
    /// `ts`, as given.
    pub ts: f64,
    /// `phiL`: the growth performance index, `log10(K) + 2 * log10(Linf)`.
    pub phi_l: f64,
}

impl ElefanPar {
    /// The estimates as the parameters [`FitCurvesData::fit`] scores (what TropFishR passes to
    /// `lfqFitCurves` to draw the curves).
    pub fn growth_params(&self) -> GrowthParams {
        GrowthParams {
            linf: self.linf,
            k: self.k,
            t_anchor: self.t_anchor,
            c: self.c,
            ts: self.ts,
        }
    }
}

/// What `ELEFAN` returns (besides the data and its restructuring): the score surface and the
/// estimates. Matrices have a row per `K` and a column per `Linf`, as R's `score_mat`.
#[derive(Debug, Clone, PartialEq)]
pub struct ElefanFit {
    /// `lfqRestructure`'s `rcounts`, `peaks_mat` and `ASP`.
    pub restructured: Restructured,
    /// `Linfs`: the `Linf` values scored (columns).
    pub linfs: Vec<f64>,
    /// `Ks`: the `K` values scored (rows).
    pub ks: Vec<f64>,
    /// `ESP_list_L`: the score `ESP` of each cell at its `t_anchor` (not returned by R).
    pub esp: Array2<f64>,
    /// `ESP_tanch_L`: the `t_anchor` of each cell (not returned by R).
    pub t_anchor: Array2<f64>,
    /// `score_mat`: `round(10^(ESP/ASP) / 10, 3)`, each cell's `fESP` to 3 decimals.
    pub score_mat: Array2<f64>,
    /// `colnames(score_mat)`: the `Linf` values as R prints them, `as.character(Linfs)`.
    pub linf_names: Vec<String>,
    /// `rownames(score_mat)`: the `K` values rounded to 2 decimals, as R prints them.
    pub k_names: Vec<String>,
    /// The best cell, `(row, column)` (0-based): the first in column-major order whose score is
    /// `Rn_max` (`which(score_mat == Rn_max, arr.ind = TRUE)[1, ]`).
    pub best: (usize, usize),
    /// `par`: the estimates.
    pub par: ElefanPar,
    /// `Rn_max` (and `fESP`): the highest score in `score_mat`.
    pub rn_max: f64,
    /// `ncohort` of the estimates' curves (`lfqFitCurves` with `par` and the given `agemax`).
    pub ncohort: usize,
    /// `agemax` of the estimates' curves.
    pub agemax: f64,
    /// Whether the progress hook of [`elefan_with_progress`] stopped the fit (R cannot): the
    /// cells not reached are NaN, and the estimates are those of the best cell scored.
    pub cancelled: bool,
}

/// One call of `lfqFitCurves` in [`elefan_with`]: an evaluation of the score in a cell, or the
/// final fit with the estimates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ElefanEvaluation {
    /// The cell, `(row, column)` of the score matrix; `None` for the final fit.
    pub cell: Option<(usize, usize)>,
    /// The parameters scored.
    pub par: GrowthParams,
    /// The `agemax` used.
    pub agemax: f64,
    /// `ESP`, the score.
    pub esp: f64,
}

/// The state after a cell of the grid, passed to the progress hook of
/// [`elefan_with_progress`]: where R moves its progress bar (`setTxtProgressBar(pb, counter)`,
/// `R/ELEFAN.R`, line 325).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ElefanProgress {
    /// `counter`: the cells done, from 1.
    pub cells_done: usize,
    /// `nlk`: the cells of the grid, `length(Ks) * length(Linfs)`.
    pub n_cells: usize,
    /// The cell, `(row, column)` of the score matrix (0-based): `(ki, li)`.
    pub cell: (usize, usize),
    /// `Linfs[li]`.
    pub linf: f64,
    /// `Ks[ki]`.
    pub k: f64,
    /// The cell's `t_anchor` (`ESP_tanch_L[ki, li]`).
    pub t_anchor: f64,
    /// The cell's `ESP` (`ESP_list_L[ki, li]`).
    pub esp: f64,
    /// The cell's score as in `score_mat`, `round(10^(ESP/ASP)/10, 3)`.
    pub score: f64,
}

/// R's default `K_range`: `exp(seq(log(0.1), log(10), length.out = 100))`, 100 values from 0.1
/// to 10, evenly spaced on a log scale (`grid(0.1, 10.0, 100, true)`).
pub fn default_k_range() -> Vec<f64> {
    grid(0.1, 10.0, 100, true).expect("finite, positive ends")
}

/// A `Linf_range` or `K_range` as `ELEFAN`'s default (`R/ELEFAN.R`, line 202), its examples and
/// the vignette write them: R's `seq(from, to, length.out = length_out)` (`seq.default` for
/// doubles), or with `log`, `exp(seq(log(from), log(to), length.out = length_out))`, evenly
/// spaced on a log scale. Bit for bit R's values, for a grid typed as "from, to, steps".
///
/// `length_out` 1 gives `from`, 0 nothing (R's `c(from, to)[seq_len(length.out)]`).
///
/// # Errors
///
/// [`Error::SeqNotFinite`] when `from` or `to` (with `log`, its log: an end of 0 or below) is
/// not finite, as R's `seq()` stops.
pub fn grid(from: f64, to: f64, length_out: u32, log: bool) -> Result<Vec<f64>> {
    // log() of a scalar is C's log; exp() of the vector is R's (rnum::exp)
    let (a, b) = if log {
        (rnum::c_log(from), rnum::c_log(to))
    } else {
        (from, to)
    };
    // seq.default: "'from' must be a finite number", then the same for 'to' (NaN too)
    if !a.is_finite() {
        return Err(Error::SeqNotFinite("from"));
    }
    if !b.is_finite() {
        return Err(Error::SeqNotFinite("to"));
    }
    let x = rnum::seq_length_out(a, b, length_out);
    Ok(if log {
        x.into_iter().map(rnum::exp).collect()
    } else {
        x
    })
}

/// TropFishR's `ELEFAN(lfq, Linf_fix, Linf_range, K_range, C, ts, MA, addl.sqrt, agemax,
/// flagging.out, method, cross.date, cross.midLength, cross.max)` (`R/ELEFAN.R`, lines
/// 201-423), without plotting.
///
/// Fails where R stops: [`lfq_restructure`]'s errors; [`Error::InvalidCohortCount`] when a
/// cell's curves cannot be laid out (`K = 0`, a negative `K`); [`Error::InvalidCrossGrid`] when
/// the cross method's anchors cannot (the same, and a tiny `K`); [`Error::NoElefanScore`] when
/// no score is finite (no positive peak, `ASP = 0`). Rejects an empty `Linf` or `K` grid
/// ([`Error::EmptyElefanGrid`]), for which R has no defined result.
pub fn elefan(lfq: &LfqData, options: &ElefanOptions) -> Result<ElefanFit> {
    run(
        lfq,
        options,
        |_| {},
        |_| ControlFlow::Continue(()),
        Evaluation::default(),
    )
}

/// [`elefan`], calling `progress` after each cell of the grid, in R's order, as R moves its
/// progress bar. Returning `ControlFlow::Break(())` stops the fit there: the result then has
/// the cells scored so far (NaN elsewhere), the estimates of the best of them, and
/// [`ElefanFit::cancelled`] set. A fit stopped after its last cell is the whole fit.
///
/// With the crate's `parallel` feature on a native target, `progress` sees each batch's cells
/// once the batch is scored, in R's order, and a stop keeps the cells up to the one it was
/// called for, as in the sequential run.
///
/// # Errors
///
/// As [`elefan`].
pub fn elefan_with_progress(
    lfq: &LfqData,
    options: &ElefanOptions,
    progress: impl FnMut(&ElefanProgress) -> ControlFlow<()>,
) -> Result<ElefanFit> {
    run(lfq, options, |_| {}, progress, Evaluation::default())
}

/// [`elefan`], calling `observer` after every call of `lfqFitCurves`: each evaluation of the
/// score, cell by cell in R's order (`Linf` in the outer loop, `K` in the inner), then the final
/// fit with the estimates. For the parity tests, which compare every evaluation with R's;
/// [`elefan_with_progress`] reports progress per cell, and can stop the fit.
///
/// With the crate's `parallel` feature on a native target, the cells are scored on rayon's
/// thread pool, a batch at a time, and `observer` sees each batch's evaluations afterwards, in
/// R's order: the same calls, and the same results, as the sequential run.
pub fn elefan_with(
    lfq: &LfqData,
    options: &ElefanOptions,
    observer: impl FnMut(&ElefanEvaluation),
) -> Result<ElefanFit> {
    run(
        lfq,
        options,
        observer,
        |_| ControlFlow::Continue(()),
        Evaluation::default(),
    )
}

/// [`elefan`] with both hooks, `observer` after each call of `lfqFitCurves` and `progress` after
/// each cell, and the cells scored in order or in parallel batches: an [`ElefanRun`] taken
/// through its cells.
fn run(
    lfq: &LfqData,
    options: &ElefanOptions,
    mut observer: impl FnMut(&ElefanEvaluation),
    mut progress: impl FnMut(&ElefanProgress) -> ControlFlow<()>,
    evaluation: Evaluation,
) -> Result<ElefanFit> {
    let mut fit = ElefanRun::new(lfq, options)?;
    // for(li in 1:length(Linfs)){ for(ki in 1:length(Ks)){ ...
    let cells: Vec<(usize, usize)> = (0..fit.linfs.len())
        .flat_map(|li| (0..fit.ks.len()).map(move |ki| (li, ki)))
        .collect();
    // True when the hook stops the fit before the last cell
    let mut stops = |p: &ElefanProgress| progress(p).is_break() && p.cells_done < p.n_cells;
    match evaluation {
        Evaluation::Sequential => {
            for &cell in &cells {
                let result = fit.score_cell(cell, &mut observer)?;
                if stops(&fit.keep(cell, result)) {
                    break;
                }
            }
        }
        Evaluation::Parallel => {
            // A batch of cells at a time on rayon's pool; then, in R's order, the observer sees
            // each cell's evaluations, and the first cell that fails stops the fit, after the
            // evaluations before its error, as in the sequential run. The progress hook sees the
            // cells in that order too, and a stop drops the rest of the batch.
            'batches: for batch in cells.chunks(par::batch_size()) {
                let results = par::map(batch, |&cell| {
                    let mut evaluations = Vec::new();
                    let result = fit.score_cell(cell, &mut |e| evaluations.push(*e));
                    (evaluations, result)
                });
                for (&cell, (evaluations, result)) in batch.iter().zip(results) {
                    for evaluation in &evaluations {
                        observer(evaluation);
                    }
                    if stops(&fit.keep(cell, result?)) {
                        break 'batches;
                    }
                }
            }
        }
    }
    fit.finish_with(observer)
}

/// [`elefan`] one cell of the grid at a time, in R's order, for a caller that stops between
/// cells without a progress hook: a Web Worker returns to JavaScript's event loop between them
/// to read a message (#59).
///
/// Taken through every cell, the fit is [`elefan`]'s bit for bit (which is an `ElefanRun`
/// taken through its cells); finished early, it is the fit [`elefan_with_progress`] gives when
/// its hook stops it at the same cell, [`ElefanFit::cancelled`] set. It owns the data it
/// needs, so it can be kept between calls. The cells draw nothing, so they are independent.
#[derive(Debug, Clone)]
pub struct ElefanRun {
    c: f64,
    ts: f64,
    flagging_out: bool,
    agemax: Option<f64>,
    restructured: Restructured,
    /// `Linfs`.
    linfs: Vec<f64>,
    /// `Ks`.
    ks: Vec<f64>,
    data: FitCurvesData,
    /// `min(yeardec)` and `max(yeardec)`, for the cross method.
    yeardec_range: (f64, f64),
    /// The date (as a year decimal) and mid-length of the bin the cross method crosses.
    cross: Option<(f64, f64)>,
    /// `ESP_list_L`: a row per K, a column per Linf.
    esp: Array2<f64>,
    /// `ESP_tanch_L`.
    t_anchor: Array2<f64>,
    /// `counter - 1`: the cells scored.
    cells_done: usize,
}

impl ElefanRun {
    /// Sets the fit up as [`elefan`] does, up to its first cell (`R/ELEFAN.R`, lines
    /// 201-270): the grid, `lfqRestructure` and the cross method's bin.
    ///
    /// # Errors
    /// As [`elefan`], before its first cell.
    pub fn new(lfq: &LfqData, options: &ElefanOptions) -> Result<Self> {
        // is.na(Linf_fix): a NaN is NA
        let linf_fix = options.linf_fix.filter(|v| !v.is_nan());

        // if(is.na(Linf_fix) & is.na(Linf_range[1]))
        //   Linf_range <- seq(classes[n_classes]-5, classes[n_classes]+5, 1)
        let classes = lfq.mid_lengths();
        let last = classes[classes.len() - 1];
        let linf_range = match &options.linf_range {
            Some(range) if range.first().is_some_and(|v| !v.is_nan()) => range.clone(),
            _ if linf_fix.is_none() => {
                seq_by(last - 5.0, last + 5.0, 1.0).expect("finite mid-lengths, ten steps of 1")
            }
            _ => Vec::new(), // not used: Linf_fix replaces it
        };

        // res <- lfqRestructure(res, MA = MA, addl.sqrt = addl.sqrt)
        let restructured = lfq_restructure(lfq, options.restructure)?;

        // if(!is.na(Linf_fix)) Linfs <- Linf_fix else Linfs <- Linf_range; Ks <- K_range
        let linfs = linf_fix.map_or(linf_range, |v| vec![v]);
        let ks = options.k_range.clone().unwrap_or_else(default_k_range);
        if linfs.is_empty() || ks.is_empty() {
            return Err(Error::EmptyElefanGrid);
        }

        let data = FitCurvesData::new(lfq, &restructured)?;
        let yeardec = lfq.year_decimals();
        let min_yeardec = yeardec.iter().copied().fold(f64::INFINITY, f64::min);
        let max_yeardec = yeardec.iter().copied().fold(f64::NEG_INFINITY, f64::max);

        // The bin crossed: with cross.max, which.max(res$rcounts) through
        // expand.grid(midLengths, dates), so the first maximum in column-major order.
        let cross = match options.method {
            TAnchorMethod::Optimise => None,
            TAnchorMethod::Cross(CrossBin::At { date, mid_length }) => {
                Some((date_to_year_decimal(date), mid_length))
            }
            TAnchorMethod::Cross(CrossBin::Max) => {
                let n = lfq.n_lengths();
                let max_rcount = which_max(restructured.rcounts.t().iter().copied())
                    .ok_or(Error::NoElefanScore)?;
                let date = lfq.dates()[max_rcount / n];
                Some((date_to_year_decimal(date), classes[max_rcount % n]))
            }
        };

        let shape = (ks.len(), linfs.len());
        Ok(Self {
            c: options.c,
            ts: options.ts,
            flagging_out: options.flagging_out,
            agemax: options.agemax,
            restructured,
            linfs,
            ks,
            data,
            yeardec_range: (min_yeardec, max_yeardec),
            cross,
            esp: Array2::from_elem(shape, f64::NAN),
            t_anchor: Array2::from_elem(shape, f64::NAN),
            cells_done: 0,
        })
    }

    /// `nlk`: the cells of the grid, `length(Ks) * length(Linfs)`.
    #[must_use]
    pub fn n_cells(&self) -> usize {
        self.ks.len() * self.linfs.len()
    }

    /// The cells scored so far.
    #[must_use]
    pub fn cells_done(&self) -> usize {
        self.cells_done
    }

    /// Scores the next cell, in R's order (`Linf` in the outer loop, `K` in the inner), and
    /// returns what [`elefan_with_progress`]'s hook sees after it; `None` once every cell has
    /// been scored.
    ///
    /// # Errors
    /// As [`elefan`], at the cell: [`Error::InvalidCohortCount`], [`Error::InvalidCrossGrid`],
    /// [`Error::NoElefanScore`]. The fit cannot go on after an error.
    pub fn step(&mut self) -> Result<Option<ElefanProgress>> {
        if self.cells_done == self.n_cells() {
            return Ok(None);
        }
        let (li, ki) = (
            self.cells_done / self.ks.len(),
            self.cells_done % self.ks.len(),
        );
        let result = self.score_cell((li, ki), &mut |_| {})?;
        Ok(Some(self.keep((li, ki), result)))
    }

    /// The ESP and `t_anchor` of a cell `(li, ki)` (`R/ELEFAN.R`, lines 279-321), calling
    /// `emit` after each evaluation of the score.
    fn score_cell(
        &self,
        (li, ki): (usize, usize),
        emit: &mut dyn FnMut(&ElefanEvaluation),
    ) -> Result<(f64, f64)> {
        let (linf, k) = (self.linfs[li], self.ks[ki]);
        let (c, ts) = (self.c, self.ts);
        // agemax.i <- ceiling((1/-Ks[ki])*log(1-((Linfs[li]*0.95)/Linfs[li])))
        let agemax_i = self
            .agemax
            .unwrap_or_else(|| ((1.0 / -k) * rnum::c_log(1.0 - (linf * 0.95) / linf)).ceil());
        let fit_options = FitCurvesOptions {
            agemax: Some(agemax_i),
            flagging_out: self.flagging_out,
        };
        // sofun: the score ESP of the curves anchored at tanch (lfqFitCurves(...)$ESP, which
        // FitCurvesData::score gives bit for bit, faster)
        let mut sofun = |tanch: f64| -> Result<f64> {
            let par = GrowthParams {
                linf,
                k,
                t_anchor: tanch,
                c,
                ts,
            };
            let esp = self.data.score(&par, fit_options)?.esp;
            emit(&ElefanEvaluation {
                cell: Some((ki, li)),
                par,
                agemax: agemax_i,
                esp,
            });
            Ok(esp)
        };

        if let Some((cross_yeardec, cross_mid_length)) = self.cross {
            let t_anchor = cross_t_anchor(
                linf,
                k,
                c,
                ts,
                agemax_i,
                self.yeardec_range,
                cross_yeardec,
                cross_mid_length,
            )?;
            Ok((sofun(t_anchor)?, t_anchor))
        } else {
            // optimise(f = sofun, lower = 0, upper = 1, ..., tol = 0.001, maximum = TRUE)
            let opt = roptim::optimize(&mut sofun, 0.0, 1.0, true, 0.001)?;
            Ok((opt.objective, opt.x))
        }
    }

    /// Keeps a cell's ESP and `t_anchor`, then gives what the progress hook sees where R
    /// moves its progress bar (`setTxtProgressBar(pb, counter); counter <- counter + 1`).
    fn keep(
        &mut self,
        (li, ki): (usize, usize),
        (cell_esp, cell_t_anchor): (f64, f64),
    ) -> ElefanProgress {
        self.esp[[ki, li]] = cell_esp;
        self.t_anchor[[ki, li]] = cell_t_anchor;
        self.cells_done += 1;
        ElefanProgress {
            cells_done: self.cells_done,
            n_cells: self.n_cells(),
            cell: (ki, li),
            linf: self.linfs[li],
            k: self.ks[ki],
            t_anchor: cell_t_anchor,
            esp: cell_esp,
            score: score(cell_esp, self.restructured.asp),
        }
    }

    /// The fit: [`elefan`]'s once every cell has been scored; before that, the fit of the
    /// cells scored so far (NaN elsewhere), with [`ElefanFit::cancelled`] set. With no cell
    /// scored yet, it scores the first, so the result has one.
    ///
    /// # Errors
    /// The first cell's errors, if it is scored; [`Error::NoElefanScore`] when no score is
    /// finite; `lfqFitCurves`'s at the estimates.
    pub fn finish(mut self) -> Result<ElefanFit> {
        if self.cells_done == 0 {
            self.step()?;
        }
        self.finish_with(|_| {})
    }

    /// `ELEFAN` after its grid (`R/ELEFAN.R`, lines 330-423), calling `observer` after the
    /// final `lfqFitCurves`.
    fn finish_with(self, mut observer: impl FnMut(&ElefanEvaluation)) -> Result<ElefanFit> {
        let Self {
            c,
            ts,
            flagging_out,
            agemax,
            restructured,
            linfs,
            ks,
            data,
            esp,
            t_anchor: t_anchor_mat,
            cells_done,
            ..
        } = self;
        let asp = restructured.asp;
        // score_mat <- round((10^(ESP_list_L/ASP)) /10,digits = 3)
        let score_mat = esp.mapv(|e| score(e, asp));
        // dimnames(ESP_list_L) <- list(Ks,Linfs), then
        // rownames(score_mat) <- round(as.numeric(rownames(score_mat)), digits = 2)
        let linf_names: Vec<String> = linfs.iter().map(|&v| as_character(v)).collect();
        let k_names: Vec<String> = ks
            .iter()
            .map(|&v| as_character(rnum::round(r_number(&as_character(v)), 2.0)))
            .collect();

        // Rn_max <- max(score_mat, na.rm = TRUE)[1]
        let rn_max = score_mat
            .iter()
            .copied()
            .filter(|v| !v.is_nan())
            .fold(f64::NEG_INFINITY, f64::max);
        // idxs <- which(score_mat == Rn_max, arr.ind = TRUE)[1,]: the first in column-major
        // order. With no finite score, max() is -Inf (R warns) and nothing equals it: R's
        // [1, ] stops.
        #[allow(clippy::float_cmp)] // R compares exactly
        let best = (0..linfs.len())
            .flat_map(|li| (0..ks.len()).map(move |ki| (ki, li)))
            .find(|&cell| score_mat[cell] == rn_max)
            .ok_or(Error::NoElefanScore)?;

        // Linfest <- as.numeric(as.character(colnames(score_mat)[idxs[2]])), and Kest, tanchest
        let linf_est = r_number(&linf_names[best.1]);
        let k_est = r_number(&k_names[best.0]);
        let tanch_est = r_number(&as_character(t_anchor_mat[best]));
        // phiL <- log10(Kest) + 2 * log10(Linfest)
        let phi_l = rnum::c_log10(k_est) + 2.0 * rnum::c_log10(linf_est);
        let par = ElefanPar {
            linf: linf_est,
            k: k_est,
            t_anchor: tanch_est,
            c,
            ts,
            phi_l,
        };

        // final_res <- lfqFitCurves(lfq = res, par=pars, flagging.out = flagging.out, agemax = agemax)
        let final_options = FitCurvesOptions {
            agemax,
            flagging_out,
        };
        let final_res = data.fit(&par.growth_params(), final_options)?;
        observer(&ElefanEvaluation {
            cell: None,
            par: par.growth_params(),
            agemax: final_res.agemax,
            esp: final_res.esp,
        });

        let n_cells = ks.len() * linfs.len();
        Ok(ElefanFit {
            restructured,
            linfs,
            ks,
            esp,
            t_anchor: t_anchor_mat,
            score_mat,
            linf_names,
            k_names,
            best,
            par,
            rn_max,
            ncohort: final_res.ncohort(),
            agemax: final_res.agemax,
            cancelled: cells_done < n_cells,
        })
    }
}

/// A cell's score in `score_mat`: `round((10^(ESP/ASP)) / 10, digits = 3)` (line 333).
fn score(esp: f64, asp: f64) -> f64 {
    rnum::round(rnum::pow(10.0, esp / asp) / 10.0, 3.0)
}

/// `as.numeric()` of a string [`as_character`] wrote, which always reads back.
fn r_number(s: &str) -> f64 {
    as_numeric(s).expect("as.character() of a double reads back")
}

/// The cross method's `t_anchor` for one cell (`R/ELEFAN.R`, lines 290-298): the anchor, on a
/// grid of 0.01 years, of the curve that passes closest to `cross.midLength` at `cross.date`.
///
/// ```text
/// t0s <- seq(floor(min(yeardec) - agemax.i), ceiling(max(yeardec)), by = 0.01)
/// Ltlut <- Linfs[li] * (1-exp(-(Ks[ki]*(cross - t0s)
///            + (((C*Ks[ki])/(2*pi))*sin(2*pi*(cross-ts)))
///            - (((C*Ks[ki])/(2*pi))*sin(2*pi*(t0s-ts))))))
/// t_anchor <- t0s[which.min((Ltlut - cross.midLength)^2)] %% 1
/// ```
#[allow(clippy::too_many_arguments)] // R's variables
fn cross_t_anchor(
    linf: f64,
    k: f64,
    c: f64,
    ts: f64,
    agemax_i: f64,
    (min_yeardec, max_yeardec): (f64, f64),
    cross: f64,
    cross_mid_length: f64,
) -> Result<f64> {
    let from = (min_yeardec - agemax_i).floor();
    let to = max_yeardec.ceil();
    let t0s =
        seq_by(from, to, 0.01).map_err(|reason| Error::InvalidCrossGrid { from, to, reason })?;
    // A single t0 takes C's exp and sin (byte code), a vector R's own (TECHNICAL.md, "VBGF").
    let (exp, sin): (MathFn, MathFn) = if t0s.len() == 1 {
        (rnum::c_exp, rnum::c_sin)
    } else {
        (rnum::exp, rnum::sin)
    };
    // the term of cross.date is a scalar: C's sin
    let s_cross = ((c * k) / (2.0 * PI)) * rnum::c_sin(2.0 * PI * (cross - ts));
    let squares = t0s.iter().map(|&t0| {
        let lt = linf
            * (1.0
                - exp(-(k * (cross - t0) + s_cross
                    - ((c * k) / (2.0 * PI)) * sin(2.0 * PI * (t0 - ts)))));
        // (Ltlut - cross.midLength)^2: R's ^2 is x * x
        rnum::pow(lt - cross_mid_length, 2.0)
    });
    // which.min: the first minimum, ignoring NaN. With none (every length NaN), R's t_anchor is
    // empty and R stops when it stores it.
    let i = which_min(squares).ok_or(Error::NoElefanScore)?;
    // %% 1 (R's myfmod): t0s are whole years plus hundredths, x - floor(x) is exact
    Ok(t0s[i] - t0s[i].floor())
}

/// A maths function of one double (`exp`, `sin`).
type MathFn = fn(f64) -> f64;

/// R's `which.max`: the index of the first maximum, ignoring NaN.
fn which_max(xs: impl Iterator<Item = f64>) -> Option<usize> {
    let mut best: Option<(usize, f64)> = None;
    for (i, x) in xs.enumerate() {
        if !x.is_nan() && best.is_none_or(|(_, b)| x > b) {
            best = Some((i, x));
        }
    }
    best.map(|(i, _)| i)
}

/// R's `which.min`: the index of the first minimum, ignoring NaN.
fn which_min(xs: impl Iterator<Item = f64>) -> Option<usize> {
    which_max(xs.map(|x| -x))
}

/// R's `seq(from, to, by)` for finite doubles and `by > 0` (`seq.default`, R 4.6.1,
/// `src/library/base/R/seq.R`), with its checks in its order: `from + (0:n) * by`, capped at
/// `to`, for `n = as.integer((to - from)/by + 1e-10)`.
fn seq_by(from: f64, to: f64, by: f64) -> std::result::Result<Vec<f64>, CohortSeqError> {
    // if (!is.finite(from)) stop("'from' must be a finite number"); the same for 'to'
    if !from.is_finite() || !to.is_finite() {
        return Err(CohortSeqError::NotFinite);
    }
    // del <- to - from; if(del == 0 && to == 0) return(to)
    let del = to - from;
    if del == 0.0 && to == 0.0 {
        return Ok(vec![to]);
    }
    // n <- del/by (finite, as from, to and by are)
    let n = del / by;
    if n < 0.0 {
        return Err(CohortSeqError::WrongSign);
    }
    if n > f64::from(i32::MAX) {
        return Err(CohortSeqError::TooMany);
    }
    // if (abs(del)/max(abs(to), abs(from)) < 100*.Machine$double.eps) return(from)
    if del.abs() / to.abs().max(from.abs()) < 100.0 * f64::EPSILON {
        return Ok(vec![from]);
    }
    // n <- as.integer(n + 1e-10); x <- from + (0L:n) * by; pmin(x, to)
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // 0 <= n <= 2^31 - 1
    let n = (n + 1e-10) as u32;
    Ok((0..=n)
        .map(|i| (from + f64::from(i) * by).min(to))
        .collect())
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant
mod tests {
    use super::*;
    use crate::rnum::CMath;

    fn mock() -> LfqData {
        LfqData::from_csv_str(
            "length,2024-01-15,2024-02-15,2024-03-15\n\
             10.5,0,NA,1\n11.5,2,0,0\n12.5,4,7,0\n13.5,2,0,0\n14.5,0,0,1\n15.5,1,0,4\n16.5,0,0,2\n",
        )
        .unwrap()
    }

    #[test]
    fn default_k_range_is_rs() {
        let k = default_k_range();
        assert_eq!(k.len(), 100);
        // R: exp(seq(log(0.1), log(10), length.out = 100))[c(1, 2, 50, 100)]
        assert_eq!(k[0], 0.1_f64.c_log().c_exp());
        assert_eq!(k[99], 10_f64.c_log().c_exp());
        assert!((k[1] - 0.104_761_575_278_966_4).abs() < 1e-15);
    }

    #[test]
    fn seq_by_is_rs() {
        assert_eq!(
            seq_by(9.5, 19.5, 1.0).unwrap(),
            (0..=10).map(|i| 9.5 + f64::from(i)).collect::<Vec<_>>()
        );
        let t0s = seq_by(1973.0, 1978.0, 0.01).unwrap();
        assert_eq!(t0s.len(), 501);
        assert_eq!(t0s[1], 1973.0 + 0.01);
        assert_eq!(t0s[500], 1978.0);
        assert_eq!(
            seq_by(f64::NEG_INFINITY, 1.0, 0.01),
            Err(CohortSeqError::NotFinite)
        );
        assert_eq!(seq_by(2.0, 1.0, 0.01), Err(CohortSeqError::WrongSign));
        assert_eq!(seq_by(-3e7, 1.0, 0.01), Err(CohortSeqError::TooMany));
        assert_eq!(seq_by(0.0, 0.0, 0.01).unwrap(), [0.0]);
        assert_eq!(seq_by(5.0, 5.0, 0.01).unwrap(), [5.0]);
    }

    #[test]
    fn grid_is_rs_seq() {
        // R: seq(7, 20, length.out = 30)[c(1, 2, 30)]
        let x = grid(7.0, 20.0, 30, false).unwrap();
        assert_eq!(x.len(), 30);
        assert_eq!((x[0], x[1], x[29]), (7.0, 7.0 + 1.0 * (13.0 / 29.0), 20.0));
        // R: seq(5, 5, length.out = 3) is rep.int(5, 3); length.out 1 and 2 are c(from, to)[...]
        assert_eq!(grid(5.0, 5.0, 3, false).unwrap(), [5.0; 3]);
        assert_eq!(grid(3.0, 9.0, 1, false).unwrap(), [3.0]);
        assert_eq!(grid(3.0, 9.0, 2, false).unwrap(), [3.0, 9.0]);
        assert_eq!(grid(3.0, 9.0, 0, false).unwrap(), Vec::<f64>::new());
        assert_eq!(grid(2.0, 0.5, 3, false).unwrap(), [2.0, 1.25, 0.5]);
        // del overflows: seq.default works on from/4 and to/4
        let x = grid(-f64::MAX, f64::MAX, 3, false).unwrap();
        assert_eq!(x, [-f64::MAX, 0.0, f64::MAX]);
        // the log scale is the default K_range's arithmetic
        assert_eq!(grid(0.1, 10.0, 100, true).unwrap(), default_k_range());
        assert_eq!(
            grid(0.1, 4.0, 1, true).unwrap(),
            [rnum::exp(rnum::c_log(0.1))]
        );
    }

    #[test]
    fn grid_stops_as_seq_does() {
        assert_eq!(
            grid(f64::NAN, 1.0, 3, false),
            Err(Error::SeqNotFinite("from"))
        );
        assert_eq!(
            grid(1.0, f64::INFINITY, 3, false),
            Err(Error::SeqNotFinite("to"))
        );
        // log(0) is -Inf, log(-1) NaN: seq() stops on them
        assert_eq!(grid(0.0, 1.0, 3, true), Err(Error::SeqNotFinite("from")));
        assert_eq!(grid(0.1, -1.0, 3, true), Err(Error::SeqNotFinite("to")));
        assert_eq!(
            Error::SeqNotFinite("from").to_string(),
            "'from' must be a finite number"
        );
    }

    #[test]
    fn seq_length_out_keeps_the_ends() {
        let x = rnum::seq_length_out(10.0, 20.0, 10);
        assert_eq!(x.len(), 10);
        assert_eq!(x[1], 10.0 + 10.0 / 9.0);
        assert_eq!(x[9], 20.0);
    }

    #[test]
    fn which_min_and_max_take_the_first_and_skip_nan() {
        assert_eq!(which_max([1.0, 3.0, f64::NAN, 3.0].into_iter()), Some(1));
        assert_eq!(which_min([f64::NAN, 2.0, 1.0, 1.0].into_iter()), Some(2));
        assert_eq!(which_min([f64::NAN].into_iter()), None);
    }

    /// The estimates go through R's dimnames: `Linf` keeps 15 significant digits, `K` is
    /// rounded to 2 decimals, and each cell's evaluations come in R's loop order.
    #[test]
    fn estimates_are_read_back_from_the_names() {
        let options = ElefanOptions {
            linf_range: Some(vec![18.0, 20.0 + 1.0 / 3.0]),
            k_range: Some(vec![0.8, 1.234_567]),
            restructure: RestructureOptions {
                ma: 3,
                addl_sqrt: false,
            },
            ..ElefanOptions::default()
        };
        let mut cells = Vec::new();
        let fit = elefan_with(&mock(), &options, |e| cells.push(e.cell)).unwrap();
        assert_eq!(fit.linf_names, ["18", "20.3333333333333"]);
        assert_eq!(fit.k_names, ["0.8", "1.23"]);
        assert_eq!(fit.score_mat.dim(), (2, 2));
        let (ki, li) = fit.best;
        assert_eq!(fit.par.linf, r_number(["18", "20.3333333333333"][li]));
        assert_eq!(fit.par.k, r_number(["0.8", "1.23"][ki]));
        assert_eq!(
            fit.par.phi_l,
            fit.par.k.c_log10() + 2.0 * fit.par.linf.c_log10()
        );
        // Linf outer, K inner, the final fit last
        let order: Vec<_> = cells.iter().flatten().copied().collect();
        let mut sorted = order.clone();
        sorted.sort_by_key(|&(ki, li)| (li, ki));
        assert_eq!(order, sorted);
        assert_eq!(cells.last(), Some(&None));
        // each cell's ESP is its last evaluation (optimise's extra call)
        assert!(fit.esp.iter().all(|v| v.is_finite()));
    }

    #[test]
    fn linf_fix_overrides_the_range_and_nan_is_na() {
        let base = ElefanOptions {
            linf_range: Some(vec![18.0, 20.0]),
            k_range: Some(vec![1.0]),
            restructure: RestructureOptions {
                ma: 3,
                addl_sqrt: false,
            },
            ..ElefanOptions::default()
        };
        let fixed = elefan(
            &mock(),
            &ElefanOptions {
                linf_fix: Some(22.0),
                ..base.clone()
            },
        )
        .unwrap();
        assert_eq!(fixed.linfs, [22.0]);
        let nan = elefan(
            &mock(),
            &ElefanOptions {
                linf_fix: Some(f64::NAN),
                ..base.clone()
            },
        )
        .unwrap();
        assert_eq!(nan.linfs, [18.0, 20.0]);
        // a Linf_range starting with NA takes the default: the largest mid-length +- 5
        let default = elefan(
            &mock(),
            &ElefanOptions {
                linf_range: Some(vec![f64::NAN, 3.0]),
                ..base
            },
        )
        .unwrap();
        assert_eq!(
            default.linfs,
            (0..=10).map(|i| 11.5 + f64::from(i)).collect::<Vec<_>>()
        );
    }

    #[test]
    fn errors() {
        let base = ElefanOptions {
            linf_fix: Some(20.0),
            k_range: Some(vec![1.0]),
            restructure: RestructureOptions {
                ma: 3,
                addl_sqrt: false,
            },
            ..ElefanOptions::default()
        };
        let run = |o: ElefanOptions| elefan(&mock(), &o);
        assert_eq!(
            run(ElefanOptions {
                k_range: Some(vec![]),
                ..base.clone()
            }),
            Err(Error::EmptyElefanGrid)
        );
        assert!(matches!(
            run(ElefanOptions {
                k_range: Some(vec![0.0]),
                ..base.clone()
            }),
            Err(Error::InvalidCohortCount {
                reason: CohortSeqError::NotFinite,
                ..
            })
        ));
        let cross = TAnchorMethod::Cross(CrossBin::At {
            date: NaiveDate::from_ymd_opt(2024, 2, 15).unwrap(),
            mid_length: 12.5,
        });
        for (k, reason) in [
            (0.0, CohortSeqError::NotFinite),
            (-0.5, CohortSeqError::WrongSign),
            (1e-9, CohortSeqError::TooMany),
        ] {
            assert!(
                matches!(
                    run(ElefanOptions {
                        k_range: Some(vec![k]),
                        method: cross,
                        ..base.clone()
                    }),
                    Err(Error::InvalidCrossGrid { reason: r, .. }) if r == reason
                ),
                "K = {k}"
            );
        }
        assert_eq!(
            run(ElefanOptions {
                restructure: RestructureOptions {
                    ma: 4,
                    addl_sqrt: false
                },
                ..base
            }),
            Err(Error::InvalidMovingAverage(4))
        );
    }

    /// With `ASP = 0` every score is 0/0: R's `max()` is -Inf and `[1, ]` stops.
    #[test]
    fn no_peaks_stops() {
        let lfq =
            LfqData::from_csv_str("length,2024-01-15,2024-04-15\n10.5,0,0\n11.5,5,0\n12.5,0,3\n")
                .unwrap();
        let options = ElefanOptions {
            linf_fix: Some(20.0),
            k_range: Some(vec![0.5, 1.0]),
            ..ElefanOptions::default()
        };
        assert_eq!(elefan(&lfq, &options), Err(Error::NoElefanScore));
    }

    /// The progress hook sees every cell in R's order, with its `score_mat` value; stopping it
    /// keeps the cells scored, and the best of them; stopping at the last cell is the whole fit.
    #[test]
    fn progress_sees_each_cell_and_can_stop_the_fit() {
        let options = ElefanOptions {
            linf_range: Some(vec![18.0, 20.0, 22.0]),
            k_range: Some(vec![0.8, 1.0]),
            restructure: RestructureOptions {
                ma: 3,
                addl_sqrt: false,
            },
            ..ElefanOptions::default()
        };
        let whole = elefan(&mock(), &options).unwrap();
        assert!(!whole.cancelled);
        let mut seen = Vec::new();
        let fit = elefan_with_progress(&mock(), &options, |p| {
            seen.push(*p);
            ControlFlow::Continue(())
        })
        .unwrap();
        assert_eq!(fit, whole);
        let cells: Vec<(usize, usize)> = seen.iter().map(|p| p.cell).collect();
        assert_eq!(cells, [(0, 0), (1, 0), (0, 1), (1, 1), (0, 2), (1, 2)]);
        for (i, p) in seen.iter().enumerate() {
            assert_eq!((p.cells_done, p.n_cells), (i + 1, 6));
            assert_eq!((p.linf, p.k), (whole.linfs[p.cell.1], whole.ks[p.cell.0]));
            assert_eq!(p.esp.to_bits(), whole.esp[p.cell].to_bits());
            assert_eq!(p.t_anchor.to_bits(), whole.t_anchor[p.cell].to_bits());
            assert_eq!(p.score.to_bits(), whole.score_mat[p.cell].to_bits());
        }

        let stop_after = |n: usize| {
            elefan_with_progress(&mock(), &options, |p| {
                if p.cells_done == n {
                    ControlFlow::Break(())
                } else {
                    ControlFlow::Continue(())
                }
            })
            .unwrap()
        };
        let stopped = stop_after(3);
        assert!(stopped.cancelled);
        for (cell, &v) in stopped.score_mat.indexed_iter() {
            // column-major: the first three cells are (0, 0), (1, 0), (0, 1)
            let reached = cell.1 * 2 + cell.0 < 3;
            assert_eq!(v.is_nan(), !reached, "{cell:?}");
            if reached {
                assert_eq!(v.to_bits(), whole.score_mat[cell].to_bits());
            }
        }
        let best = [(0, 0), (1, 0), (0, 1)]
            .into_iter()
            .map(|c| whole.score_mat[c])
            .fold(f64::NEG_INFINITY, f64::max);
        assert_eq!(stopped.rn_max, best);
        assert_eq!(stop_after(6), whole);
    }

    /// An ElefanRun taken through its cells is elefan's fit; finished early, the fit a progress
    /// hook stopped at the same cell gives.
    #[test]
    fn a_stepped_fit_is_elefan_bit_for_bit() {
        let options = ElefanOptions {
            linf_range: Some(vec![18.0, 20.0, 22.0]),
            k_range: Some(vec![0.8, 1.0]),
            restructure: RestructureOptions {
                ma: 3,
                addl_sqrt: false,
            },
            ..ElefanOptions::default()
        };
        let mut seen = Vec::new();
        let whole = elefan_with_progress(&mock(), &options, |p| {
            seen.push(*p);
            ControlFlow::Continue(())
        })
        .unwrap();
        let mut run = ElefanRun::new(&mock(), &options).unwrap();
        assert_eq!((run.cells_done(), run.n_cells()), (0, 6));
        let mut stepped = Vec::new();
        while let Some(p) = run.step().unwrap() {
            stepped.push(p);
        }
        assert_eq!(stepped, seen);
        assert_eq!(run.step(), Ok(None));
        assert_eq!(run.finish().unwrap(), whole);

        let stopped = elefan_with_progress(&mock(), &options, |p| {
            if p.cells_done == 4 {
                ControlFlow::Break(())
            } else {
                ControlFlow::Continue(())
            }
        })
        .unwrap();
        let mut run = ElefanRun::new(&mock(), &options).unwrap();
        for _ in 0..4 {
            run.step().unwrap();
        }
        assert_eq!(
            format!("{:?}", run.finish()),
            format!("{:?}", Ok::<_, Error>(stopped))
        );

        // finished before its first cell, it scores one
        let one = ElefanRun::new(&mock(), &options).unwrap().finish().unwrap();
        assert!(one.cancelled);
        assert_eq!(one.score_mat.iter().filter(|v| !v.is_nan()).count(), 1);
    }

    /// The cross method's lookup: the anchor of the curve nearest the bin, to 0.01 years.
    #[test]
    fn cross_takes_the_nearest_anchor_on_the_grid() {
        // Linf 20, K 1, no seasonality: L(cross) = 20 (1 - exp(-(cross - t0))) = 10 at
        // cross - t0 = ln 2 = 0.6931..., so t0 = 2000.5 - 0.69 = 1999.81 on the grid
        let t = cross_t_anchor(20.0, 1.0, 0.0, 0.0, 3.0, (2000.0, 2000.9), 2000.5, 10.0).unwrap();
        assert!((t - 0.81).abs() < 1e-9, "{t}");
    }

    #[test]
    fn parallel_cells_are_sequential_bit_for_bit() {
        // Every evaluation the observer sees, in order, and the result, the same with the
        // cells scored in parallel batches (rayon's pool with the parallel feature) as in order;
        // and the same evaluations before the same error where a cell stops the fit
        let synlfq5 = LfqData::from_csv_str(include_str!(
            "../../../../reference/output/elefan/elefan_test_rsa/input.csv"
        ))
        .unwrap();
        let rsa = ElefanOptions {
            linf_range: Some(vec![76.0, 80.0, 84.0]),
            k_range: Some((1..=12).map(|i| 0.1 * f64::from(i)).collect()),
            restructure: RestructureOptions {
                ma: 11,
                addl_sqrt: false,
            },
            ..ElefanOptions::default()
        };
        let cross = ElefanOptions {
            linf_fix: Some(80.0),
            method: TAnchorMethod::Cross(CrossBin::Max),
            ..rsa.clone()
        };
        let stops = ElefanOptions {
            k_range: Some(vec![0.3, 0.5, 0.0, 0.7]),
            ..rsa.clone()
        };
        for options in [rsa, cross, stops] {
            let run_with = |evaluation| {
                let mut evaluations = Vec::new();
                let fit = run(
                    &synlfq5,
                    &options,
                    |e| evaluations.push(format!("{e:?}")),
                    |_| ControlFlow::Continue(()),
                    evaluation,
                );
                (format!("{fit:?}"), evaluations)
            };
            let sequential = run_with(Evaluation::Sequential);
            assert!(sequential.1.len() > 10);
            assert_eq!(sequential, run_with(Evaluation::Parallel));
        }
    }
}
