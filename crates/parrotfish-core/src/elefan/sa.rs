//! ELEFAN with simulated annealing: TropFishR's `ELEFAN_SA` (`R/ELEFAN_SA.R` at the pinned
//! commit), without plotting (`plot`, `plot.score`) and messages (`verbose`).
//!
//! `ELEFAN_SA` restructures the data (`lfqRestructure`), then maximises the score `fESP` of
//! `lfqFitCurves` over `Linf`, `K` and `t_anchor` (and `C`, `ts` when `seasonalised`) by
//! generalized simulated annealing ([`crate::gensa`], GenSA 1.1.15), which minimises `-fESP`.
//!
//! The search is accepted by its outcome, not draw for draw (#10; TECHNICAL.md, "ELEFAN_SA"):
//! the port keeps GenSA's algorithm and its generator, so seeding it with
//! [`GENSA_SEED`] replays R's run, which always uses that seed.

use std::ops::ControlFlow;

use crate::Result;
use crate::elefan::{
    FitCurvesData, FitCurvesOptions, GrowthParams, RestructureOptions, Restructured,
    lfq_restructure,
};
use crate::gensa::{BoxedClock, Clock, GENSA_SEED, GenSaControl, GenSaRun, GenSaStop, Objective};
use crate::lfq::LfqData;
use crate::rnum;

/// One of `init_par`, `low_par` and `up_par`: a value per parameter, or `None` where the list
/// has no entry, so `ELEFAN_SA`'s default applies.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct SaParams {
    /// `Linf`.
    pub linf: Option<f64>,
    /// `K`.
    pub k: Option<f64>,
    /// `t_anchor`.
    pub t_anchor: Option<f64>,
    /// `C` (used only when `seasonalised`).
    pub c: Option<f64>,
    /// `ts` (used only when `seasonalised`).
    pub ts: Option<f64>,
}

impl SaParams {
    /// No entries: every parameter takes `ELEFAN_SA`'s default (R's `NULL`).
    pub fn none() -> Self {
        Self::default()
    }

    /// All five entries.
    pub fn all(linf: f64, k: f64, t_anchor: f64, c: f64, ts: f64) -> Self {
        SaParams {
            linf: Some(linf),
            k: Some(k),
            t_anchor: Some(t_anchor),
            c: Some(c),
            ts: Some(ts),
        }
    }

    fn get(&self, i: usize) -> Option<f64> {
        [self.linf, self.k, self.t_anchor, self.c, self.ts][i]
    }
}

/// `ELEFAN_SA`'s arguments, with its defaults ([`Default`]).
#[derive(Debug, Clone, PartialEq)]
pub struct ElefanSaOptions {
    /// `seasonalised`: also fit `C` and `ts` (default false).
    pub seasonalised: bool,
    /// `init_par`: the starting values. R's default is `list(Linf = 50, K = 0.5, t_anchor =
    /// 0.5, C = 0, ts = 0)`, whatever the data (not the largest mid-length its documentation
    /// gives); an entry left out takes `Linf` = the largest mid-length, `K = 0.5`, `t_anchor =
    /// 0.5`, `C = 0`, `ts = 0`.
    pub init_par: SaParams,
    /// `low_par`: the lower bounds; an entry left out takes `Linf` = half the largest
    /// mid-length, `K = 0.01`, `t_anchor = 0`, `C = 0`, `ts = 0`.
    pub low_par: SaParams,
    /// `up_par`: the upper bounds; an entry left out takes `Linf` = 1.5 times the largest
    /// mid-length, `K = 1`, `t_anchor = 1`, `C = 1`, `ts = 1`.
    pub up_par: SaParams,
    /// `SA_time`: stop after this many seconds (default 60); `None` for no limit. Measured
    /// with [`SaHooks::clock`], or the system's clock.
    pub sa_time: Option<f64>,
    /// `maxit`: the number of temperature steps; `None` for GenSA's default, 5000.
    pub maxit: Option<u32>,
    /// `nb.stop.improvement`: stop after this many steps without a better score from the
    /// local search; `None` (the default) never stops.
    pub nb_stop_improvement: Option<i32>,
    /// `SA_temp`: the starting temperature (default 1e5).
    pub sa_temp: f64,
    /// `MA`: the moving average of `lfqRestructure` (default 5).
    pub ma: usize,
    /// `addl.sqrt` of `lfqRestructure` (default false).
    pub addl_sqrt: bool,
    /// `agemax` of `lfqFitCurves`; `None` (the default) for its own.
    pub agemax: Option<f64>,
    /// `flagging.out` of `lfqFitCurves` (default true).
    pub flagging_out: bool,
    /// The seed of GenSA's generator: [`GENSA_SEED`] by default,
    /// the seed R's GenSA always uses, so the default run is R's. Other seeds give other
    /// draws of the same algorithm; the core never draws one (TECHNICAL.md, "ELEFAN_SA").
    pub seed: u32,
}

impl Default for ElefanSaOptions {
    fn default() -> Self {
        ElefanSaOptions {
            seasonalised: false,
            init_par: SaParams::all(50.0, 0.5, 0.5, 0.0, 0.0),
            low_par: SaParams::none(),
            up_par: SaParams::none(),
            sa_time: Some(60.0),
            maxit: None,
            nb_stop_improvement: None,
            sa_temp: 1e5,
            ma: 5,
            addl_sqrt: false,
            agemax: None,
            flagging_out: true,
            seed: GENSA_SEED,
        }
    }
}

/// The state after a temperature step, passed to [`SaHooks::on_iteration`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SaProgress {
    /// GenSA's step counter, from 1 to `maxit`.
    pub iteration: u32,
    /// `maxit`.
    pub maxit: u32,
    /// The temperature of the step.
    pub temperature: f64,
    /// Evaluations of the score so far.
    pub evaluations: i64,
    /// The best score so far (`fESP`).
    pub rn_max: f64,
    /// Its parameters (`C` and `ts` are 0 unless `seasonalised`).
    pub par: GrowthParams,
}

/// The progress hook of [`SaHooks`].
pub type OnSaIteration<'a> = &'a mut dyn FnMut(&SaProgress) -> ControlFlow<()>;

/// A clock and a progress hook for [`elefan_sa_with`] (see [`GenSaHooks`](crate::gensa::GenSaHooks)).
#[derive(Default)]
pub struct SaHooks<'a> {
    /// The clock `SA_time` is measured with, in seconds. Without one, the system's monotonic
    /// clock (none on wasm32 without an operating system: pass one there, or no `sa_time`).
    pub clock: Option<Clock<'a>>,
    /// Called after each temperature step; `ControlFlow::Break(())` stops the run, which then
    /// returns the best fit so far.
    pub on_iteration: Option<OnSaIteration<'a>>,
}

/// Why a run stopped.
pub type SaStop = GenSaStop;

/// The result of `ELEFAN_SA`: what it adds to the `lfq` list.
#[derive(Debug, Clone, PartialEq)]
pub struct ElefanSa {
    /// `rcounts`, `peaks_mat`, `ASP`, `MA` and `addl.sqrt` (`lfqRestructure`).
    pub restructured: Restructured,
    /// `par`: the growth parameters found. `C` and `ts` are 0 unless `seasonalised` (R's
    /// `par` then has no `C` and `ts`).
    pub par: GrowthParams,
    /// Whether `C` and `ts` were fitted.
    pub seasonalised: bool,
    /// `par$phiL`: the growth performance index, `log10(K) + 2 * log10(Linf)`.
    pub phi_l: f64,
    /// `Rn_max` (and `fESP`): the best score, `abs(SAfit$value)`.
    pub rn_max: f64,
    /// `agemax` of the final fit.
    pub agemax: f64,
    /// `ncohort` of the final fit.
    pub ncohort: usize,
    /// The score (`fESP`) of every evaluation, in order: the data of `ELEFAN_SA`'s score graph
    /// (`plot.score`).
    pub score_trace: Vec<f64>,
    /// The seed GenSA's generator used.
    pub seed: u32,
    /// GenSA's step counter when the run stopped.
    pub iterations: u32,
    /// Why the run stopped.
    pub stop: SaStop,
}

/// `ELEFAN_SA(lfq, ...)`: growth parameters by simulated annealing, with the system's clock
/// for `sa_time`. See [`elefan_sa_with`].
///
/// # Errors
///
/// As [`elefan_sa_with`].
pub fn elefan_sa(lfq: &LfqData, options: &ElefanSaOptions) -> Result<ElefanSa> {
    elefan_sa_with(lfq, options, SaHooks::default())
}

/// `ELEFAN_SA(lfq, ...)` (`R/ELEFAN_SA.R`, lines 150-361), with a clock and a progress hook.
///
/// # Errors
///
/// Where R stops: an even `MA` or an empty sample ([`lfq_restructure`]); bounds that are not
/// increasing ([`Error::InconsistentBounds`](crate::Error::InconsistentBounds)) and a
/// starting value that is not finite ([`Error::NonFiniteStart`](crate::Error::NonFiniteStart)),
/// as `GenSA` checks them; and any error of `lfqFitCurves` at a parameter set the search
/// visits. Rust also rejects infinite bounds
/// ([`Error::InfiniteBound`](crate::Error::InfiniteBound)), and fails with `sa_time` but no
/// clock where the platform has none ([`Error::ClockRequired`](crate::Error::ClockRequired)).
pub fn elefan_sa_with(
    lfq: &LfqData,
    options: &ElefanSaOptions,
    hooks: SaHooks<'_>,
) -> Result<ElefanSa> {
    let SaHooks {
        clock,
        mut on_iteration,
    } = hooks;
    let clock = clock.map(|c| Box::new(c) as BoxedClock<'_>);
    let mut run = ElefanSaRun::new(lfq, options, clock)?;
    // GenSA calls its hook after each step that does not stop the run
    while run.step()?.is_none() {
        if let Some(hook) = on_iteration.as_mut()
            && hook(&run.progress()).is_break()
        {
            break;
        }
    }
    run.finish()
}

/// `soSAfun` and `SAfun` (`R/ELEFAN_SA.R`, lines 240-262): `-fESP`, recording each score
/// (`scoreTrace`). `lfqFitCurves`'s `fESP` through `FitCurvesData::score`, fit's bits without
/// the curve points (TECHNICAL.md, "Performance").
struct SaCost {
    data: FitCurvesData,
    fit_options: FitCurvesOptions,
    score_trace: Vec<f64>,
}

impl Objective for SaCost {
    fn value(&mut self, x: &[f64]) -> Result<f64> {
        let fesp = self.data.score(&to_par(x), self.fit_options)?.fesp;
        self.score_trace.push(fesp);
        Ok(-fesp)
    }
}

/// The growth parameters of a point of the search: `Linf`, `K`, `t_anchor`, and `C` and `ts`
/// (`soSAfun`) or 0 (`SAfun`).
fn to_par(x: &[f64]) -> GrowthParams {
    if x.len() == 5 {
        GrowthParams {
            linf: x[0],
            k: x[1],
            t_anchor: x[2],
            c: x[3],
            ts: x[4],
        }
    } else {
        // SAfun: C = 0, ts = 0
        GrowthParams::new(x[0], x[1], x[2])
    }
}

/// [`elefan_sa`] one temperature step at a time ([`GenSaRun`]), for a caller that stops
/// between steps without a hook: a Web Worker returns to JavaScript's event loop between them
/// to read a message (#59).
///
/// Stepped to its end, the fit is [`elefan_sa_with`]'s bit for bit, with the same clock;
/// finished early, it is the fit [`elefan_sa_with`] gives when its hook stops it at the same
/// step ([`GenSaStop::Cancelled`]). It owns the data, the search and the clock, so it can be
/// kept between calls.
pub struct ElefanSaRun<'a> {
    restructured: Restructured,
    seasonalised: bool,
    seed: u32,
    run: GenSaRun<'a, SaCost>,
}

impl<'a> ElefanSaRun<'a> {
    /// Sets the fit up as [`elefan_sa_with`] does (`R/ELEFAN_SA.R`, lines 150-262), and
    /// starts GenSA's search: the starting point's score. `clock` measures `sa_time`, in
    /// seconds; without one, the system's monotonic clock (none on wasm32 without an operating
    /// system).
    ///
    /// # Errors
    /// As [`elefan_sa_with`], before its first step.
    pub fn new(
        lfq: &LfqData,
        options: &ElefanSaOptions,
        clock: Option<BoxedClock<'a>>,
    ) -> Result<Self> {
        // classes <- res$midLengths; Linf_est <- classes[n_classes]
        let mid = lfq.mid_lengths();
        let linf_est = mid[mid.len() - 1];
        // init_par_ALL, low_par_ALL, up_par_ALL (lines 173-233), each entry taken from the
        // list when it has one
        let init_all = [linf_est, 0.5, 0.5, 0.0, 0.0];
        let low_all = [linf_est * 0.5, 0.01, 0.0, 0.0, 0.0];
        let up_all = [linf_est * 1.5, 1.0, 1.0, 1.0, 1.0];
        let pick = |p: &SaParams, all: &[f64; 5], i: usize| p.get(i).unwrap_or(all[i]);
        let npar = if options.seasonalised { 5 } else { 3 };
        let init: Vec<f64> = (0..npar)
            .map(|i| pick(&options.init_par, &init_all, i))
            .collect();
        let lower: Vec<f64> = (0..npar)
            .map(|i| pick(&options.low_par, &low_all, i))
            .collect();
        let upper: Vec<f64> = (0..npar)
            .map(|i| pick(&options.up_par, &up_all, i))
            .collect();

        // ELEFAN 0 (line 236)
        let restructured = lfq_restructure(
            lfq,
            RestructureOptions {
                ma: options.ma,
                addl_sqrt: options.addl_sqrt,
            },
        )?;
        let cost = SaCost {
            data: FitCurvesData::new(lfq, &restructured)?,
            fit_options: FitCurvesOptions {
                agemax: options.agemax,
                flagging_out: options.flagging_out,
            },
            score_trace: Vec::new(),
        };

        let seed = options.seed;
        let control = GenSaControl {
            maxit: options.maxit.unwrap_or(GenSaControl::default().maxit),
            temperature: options.sa_temp,
            nb_stop_improvement: options.nb_stop_improvement.unwrap_or(-1),
            max_time: options.sa_time,
            seed,
            ..GenSaControl::default()
        };
        let run = GenSaRun::new(&init, &lower, &upper, cost, &control, clock)?;
        Ok(Self {
            restructured,
            seasonalised: options.seasonalised,
            seed,
            run,
        })
    }

    /// Runs the next temperature step ([`GenSaRun::step`]). Returns why the run stopped, once
    /// it has; a step after that does nothing.
    ///
    /// # Errors
    /// `lfqFitCurves`'s errors at a parameter set the search visits. The fit cannot go on
    /// after an error.
    pub fn step(&mut self) -> Result<Option<SaStop>> {
        self.run.step()
    }

    /// Why the run stopped, once it has.
    #[must_use]
    pub fn stop(&self) -> Option<SaStop> {
        self.run.stop()
    }

    /// The state after the last step, as [`elefan_sa_with`]'s hook sees it.
    #[must_use]
    pub fn progress(&self) -> SaProgress {
        let p = self.run.progress();
        SaProgress {
            iteration: p.iteration,
            maxit: p.maxit,
            temperature: p.temperature,
            evaluations: p.evaluations,
            rn_max: p.best_value.abs(),
            par: to_par(p.best_par),
        }
    }

    /// The fit: [`elefan_sa_with`]'s once the run has stopped; before that, the best fit so
    /// far, stopped with [`GenSaStop::Cancelled`] (with no step run, the starting point's).
    ///
    /// # Errors
    /// `lfqFitCurves`'s errors at the estimates.
    pub fn finish(self) -> Result<ElefanSa> {
        let sa_fit = self.run.result();
        let SaCost {
            data,
            fit_options,
            score_trace,
        } = self.run.into_objective();
        // final_res <- lfqFitCurves(lfq = res, par = pars, ...) (line 342)
        let par = to_par(&sa_fit.par);
        let final_res = data.fit(&par, fit_options)?;
        // phiL <- log10(pars$K) + 2 * log10(pars$Linf)
        let phi_l = rnum::c_log10(par.k) + 2.0 * rnum::c_log10(par.linf);
        Ok(ElefanSa {
            restructured: self.restructured,
            par,
            seasonalised: self.seasonalised,
            phi_l,
            // res$Rn_max <- abs(SAfit$value)
            rn_max: sa_fit.value.abs(),
            agemax: final_res.agemax,
            ncohort: final_res.ncohort(),
            score_trace,
            seed: self.seed,
            iterations: sa_fit.iterations,
            stop: sa_fit.stop,
        })
    }
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // the runs are reproducible bit for bit
mod tests {
    use super::*;
    use crate::Error;

    fn mock() -> LfqData {
        LfqData::from_csv_str(
            "length,2024-01-15,2024-04-15,2024-07-15,2024-10-15\n\
             10.5,5,0,0,1\n11.5,9,2,0,0\n12.5,4,7,1,0\n13.5,1,8,6,2\n14.5,0,3,9,7\n\
             15.5,0,1,4,8\n16.5,0,0,1,3\n17.5,1,0,0,1\n",
        )
        .unwrap()
    }

    fn quick(seed: u32) -> ElefanSaOptions {
        ElefanSaOptions {
            ma: 3,
            maxit: Some(30),
            sa_time: None,
            seed,
            ..ElefanSaOptions::default()
        }
    }

    #[test]
    fn a_seed_reproduces_the_run() {
        let a = elefan_sa(&mock(), &quick(7)).unwrap();
        let b = elefan_sa(&mock(), &quick(7)).unwrap();
        assert_eq!(a, b);
        assert_eq!(a.seed, 7);
        assert_eq!(a.stop, SaStop::MaxIterations);
        // the best score is the largest score evaluated
        let best = a.score_trace.iter().copied().fold(f64::MIN, f64::max);
        assert_eq!(a.rn_max, best);
    }

    #[test]
    fn defaults_follow_r() {
        let o = ElefanSaOptions::default();
        assert_eq!(o.init_par, SaParams::all(50.0, 0.5, 0.5, 0.0, 0.0));
        assert_eq!(o.sa_time, Some(60.0));
        assert_eq!(o.sa_temp, 1e5);
        assert_eq!(o.ma, 5);
        assert_eq!(o.seed, GENSA_SEED);
        assert!(o.flagging_out && !o.seasonalised && !o.addl_sqrt);
        // init_par = NULL: Linf starts at the largest mid-length (maxit = 1: the start only)
        let o = ElefanSaOptions {
            init_par: SaParams::none(),
            maxit: Some(1),
            ..quick(1)
        };
        let r = elefan_sa(&mock(), &o).unwrap();
        assert_eq!(r.par, GrowthParams::new(17.5, 0.5, 0.5));
        assert_eq!(r.score_trace.len(), 1);
    }

    #[test]
    fn non_seasonal_fits_keep_c_and_ts_at_zero() {
        let o = ElefanSaOptions {
            init_par: SaParams::all(15.0, 0.5, 0.5, 0.7, 0.7),
            ..quick(3)
        };
        let r = elefan_sa(&mock(), &o).unwrap();
        assert_eq!((r.par.c, r.par.ts), (0.0, 0.0));
        let s = elefan_sa(
            &mock(),
            &ElefanSaOptions {
                seasonalised: true,
                ..o
            },
        )
        .unwrap();
        assert!(s.seasonalised);
    }

    #[test]
    fn stops_as_r_does() {
        let even = ElefanSaOptions { ma: 4, ..quick(1) };
        assert_eq!(
            elefan_sa(&mock(), &even),
            Err(Error::InvalidMovingAverage(4))
        );
        let reversed = ElefanSaOptions {
            low_par: SaParams {
                linf: Some(20.0),
                ..SaParams::none()
            },
            up_par: SaParams {
                linf: Some(15.0),
                ..SaParams::none()
            },
            ..quick(1)
        };
        assert!(matches!(
            elefan_sa(&mock(), &reversed),
            Err(Error::InconsistentBounds { index: 0, .. })
        ));
        let nan = ElefanSaOptions {
            init_par: SaParams {
                linf: Some(f64::NAN),
                ..SaParams::none()
            },
            ..quick(1)
        };
        assert!(matches!(
            elefan_sa(&mock(), &nan),
            Err(Error::NonFiniteStart { index: 0, .. })
        ));
    }

    #[test]
    fn progress_and_cancel() {
        let mut last = None;
        let mut hook = |p: &SaProgress| {
            last = Some(*p);
            if p.iteration >= 5 {
                ControlFlow::Break(())
            } else {
                ControlFlow::Continue(())
            }
        };
        let hooks = SaHooks {
            clock: None,
            on_iteration: Some(&mut hook),
        };
        let r = elefan_sa_with(&mock(), &quick(2), hooks).unwrap();
        assert_eq!(r.stop, SaStop::Cancelled);
        let last = last.unwrap();
        assert_eq!(last.iteration, 5);
        assert_eq!(last.rn_max, r.rn_max);
        assert_eq!(last.par, r.par);
    }

    #[test]
    fn sa_time_uses_the_clock() {
        let mut t = 0.0;
        let mut clock = || {
            t += 1.0;
            t
        };
        let o = ElefanSaOptions {
            sa_time: Some(10.0),
            maxit: Some(10_000),
            ..quick(4)
        };
        let hooks = SaHooks {
            clock: Some(&mut clock),
            on_iteration: None,
        };
        let r = elefan_sa_with(&mock(), &o, hooks).unwrap();
        // the clock is read after each evaluation of the Markov chain, not inside the local
        // search, so a few more evaluations than ticks happen
        assert_eq!(r.stop, SaStop::MaxTime);
        assert!(r.score_trace.len() < 100, "{}", r.score_trace.len());
    }

    #[test]
    fn a_stepped_fit_is_elefan_sa_bit_for_bit() {
        let options = ElefanSaOptions {
            seasonalised: true,
            ..quick(7)
        };
        let mut seen = Vec::new();
        let mut hook = |p: &SaProgress| {
            seen.push(*p);
            ControlFlow::Continue(())
        };
        let hooks = SaHooks {
            clock: None,
            on_iteration: Some(&mut hook),
        };
        let whole = elefan_sa_with(&mock(), &options, hooks).unwrap();
        let mut run = ElefanSaRun::new(&mock(), &options, None).unwrap();
        let mut stepped = Vec::new();
        while run.step().unwrap().is_none() {
            stepped.push(run.progress());
        }
        assert_eq!(stepped, seen);
        assert_eq!(run.stop(), Some(whole.stop));
        assert_eq!(run.finish().unwrap(), whole);

        // stopped between steps: the fit a hook stopping at the same step gives
        let mut hook = |p: &SaProgress| {
            if p.iteration == 6 {
                ControlFlow::Break(())
            } else {
                ControlFlow::Continue(())
            }
        };
        let hooks = SaHooks {
            clock: None,
            on_iteration: Some(&mut hook),
        };
        let cancelled = elefan_sa_with(&mock(), &options, hooks).unwrap();
        let mut run = ElefanSaRun::new(&mock(), &options, None).unwrap();
        while run.progress().iteration < 6 {
            assert_eq!(run.step(), Ok(None));
        }
        assert_eq!(run.finish().unwrap(), cancelled);
        assert_eq!(cancelled.stop, SaStop::Cancelled);
    }
}
