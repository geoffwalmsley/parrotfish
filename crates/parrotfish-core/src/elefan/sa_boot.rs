//! `ELEFAN_SA_boot`: bootstrapped `ELEFAN_SA` (TropFishR's `R/ELEFAN_SA_boot.R`, lines
//! 113-158, and `bootFits` in `R/lfqBoot_internal.R`, lines 9-32, at the pinned commit).
//!
//! Resample `x` sets R's generator with `set.seed(seed + x)`, resamples the data
//! ([`lfq_resample`]) and fits `ELEFAN_SA` to it ([`elefan_sa_with`]). GenSA draws from its own
//! generator, which R's GenSA 1.1.15 always seeds with `idum_ = -100377`
//! ([`crate::gensa::GENSA_SEED`]): `seed` reaches the resampling only, and every resample's
//! annealing starts from the same stream on its own data. With `maxit` and no time limit, each
//! resample is therefore R's, bit for bit on R's platform (TECHNICAL.md, "ELEFAN_SA_boot"), and
//! a resample depends only on the data, the settings and `seed + x`: the resamples can run in
//! any order, or in parallel, and give the same fits.
//!
//! [`ElefanSaBootRun`] runs the same fits a step (a temperature step, or the end of a
//! resample) at a time, for a caller that stops between steps without a monitor: a Web Worker
//! returns to JavaScript's event loop between them to read a message, as for
//! [`crate::elefan::ElefanGaBootRun`].
//!
//! The summary `ELEFAN_SA_boot` returns besides the fits (`bootSummary`) is
//! [`ElefanSaBoot::summary`] ([`crate::elefan::boot_summary()`]), computed separately as for
//! [`crate::elefan::ElefanGaBoot`].

use std::cell::RefCell;
use std::ops::ControlFlow;
use std::rc::Rc;

use crate::elefan::boot::resample_seed;
use crate::elefan::{
    BootSummary, BootSummaryOptions, ElefanSa, ElefanSaOptions, ElefanSaRun, GrowthParams, SaHooks,
    SaProgress, SaStop, boot_summary, elefan_sa_with,
};
use crate::error::{Error, Result};
use crate::ga::NoMonitor;
use crate::gensa::{BoxedClock, Clock};
use crate::lfq::{LfqData, lfq_resample};
use crate::rrandom::RRng;

/// The arguments of `ELEFAN_SA_boot`, with TropFishR's defaults. The seed is an argument of
/// [`elefan_sa_boot`] of its own.
#[derive(Debug, Clone, PartialEq)]
pub struct ElefanSaBootOptions {
    /// The arguments passed to `ELEFAN_SA` for each resample. `ELEFAN_SA_boot`'s defaults are
    /// `ELEFAN_SA`'s ([`ElefanSaOptions::default`]): `init_par = list(Linf = 50, K = 0.5,
    /// t_anchor = 0.5, C = 0, ts = 0)`, the default bounds, `SA_time = 60` (seconds per
    /// resample), `SA_temp = 1e5`, `maxit = NULL`, `MA = 5`, `addl.sqrt = FALSE`, `agemax =
    /// NULL`, `flagging.out = TRUE`. `ELEFAN_SA_boot` has no `nb.stop.improvement`: leave
    /// `nb_stop_improvement` at `None` for R's run. `seed` is GenSA's, [`GENSA_SEED`] for R's
    /// (`ELEFAN_SA_boot`'s own seed does not reach GenSA).
    ///
    /// [`GENSA_SEED`]: crate::gensa::GENSA_SEED
    pub sa: ElefanSaOptions,
    /// `nresamp`: the number of resamples. Default 200.
    pub nresamp: usize,
}

impl Default for ElefanSaBootOptions {
    fn default() -> Self {
        Self {
            sa: ElefanSaOptions::default(),
            nresamp: 200,
        }
    }
}

/// One resample's fit: a row of `bootRaw`, with its seed and score.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SaBootFit {
    /// The resample, from 1 (`x` in `fitOne(x)`).
    pub x: usize,
    /// Its seed, `seed + x` (an element of R's `seed`).
    pub seed: i32,
    /// `Linf`, `K`, `t_anchor`, and `C` and `ts` when seasonalised (0 otherwise): `ELEFAN_SA`'s
    /// `par` on the resample.
    pub par: GrowthParams,
    /// `phiL`: `log10(K) + 2 * log10(Linf)`.
    pub phi_l: f64,
    /// `agemax`: `ELEFAN_SA`'s, from `lfqFitCurves` at `par`.
    pub agemax: f64,
    /// `Rn_max`: the fit's score, unrounded (`ELEFAN_SA_boot` returns it rounded to 3 decimals,
    /// [`BootSummary::rn_max`]).
    pub rn_max: f64,
    /// `ncohort`: `ELEFAN_SA`'s, from `lfqFitCurves` at `par` (R does not return it).
    pub ncohort: usize,
    /// The evaluations of the score in the search (R does not return it).
    pub evaluations: usize,
    /// GenSA's step counter when the search stopped (R does not return it).
    pub iterations: u32,
    /// Why the search stopped: [`SaStop::MaxTime`] after `SA_time` seconds, as in R;
    /// [`SaStop::Cancelled`] when the monitor stopped it, and then the fit is not R's.
    pub stop: SaStop,
}

/// What `ELEFAN_SA_boot` returns, without its summary ([`ElefanSaBoot::summary`]): the fit of
/// each resample.
#[derive(Debug, Clone, PartialEq)]
pub struct ElefanSaBoot {
    /// The seed given; resample `x` used `seed + x`.
    pub seed: i32,
    /// Whether `C` and `ts` were fitted.
    pub seasonalised: bool,
    /// The fits, in the order of the resamples (`bootRaw`, `seed` and `Rn_max`): all
    /// `nresamp`, or those finished before the monitor stopped the run.
    pub fits: Vec<SaBootFit>,
    /// Whether the monitor stopped the run before the last resample.
    pub cancelled: bool,
}

impl ElefanSaBoot {
    /// The seed of each resample (R's `seed`), for [`crate::lfq::lfq_resample_seeds`].
    #[must_use]
    pub fn seeds(&self) -> Vec<i32> {
        self.fits.iter().map(|f| f.seed).collect()
    }

    /// `bootSummary(res, CI, agemax)` of the fits: [`boot_summary()`] of their estimates and
    /// scores. `agemax` is `ELEFAN_SA_boot`'s argument (`ElefanSaBootOptions::sa.agemax`).
    ///
    /// # Errors
    /// [`boot_summary()`]'s.
    pub fn summary(&self, options: &BootSummaryOptions) -> Result<BootSummary> {
        let pars: Vec<GrowthParams> = self.fits.iter().map(|f| f.par).collect();
        let rn_max: Vec<f64> = self.fits.iter().map(|f| f.rn_max).collect();
        boot_summary(&pars, &rn_max, self.seasonalised, options)
    }
}

/// What [`elefan_sa_boot`] shows its monitor.
#[derive(Debug, Clone, Copy)]
pub enum SaBootProgress<'a> {
    /// A temperature step of resample `x`'s annealing.
    Iteration {
        /// The resample, from 1.
        x: usize,
        /// `nresamp`.
        nresamp: usize,
        /// The step ([`SaHooks::on_iteration`]).
        progress: SaProgress,
    },
    /// Resample `fit.x` is done: R's `bootFits` writes "resamp x completed" to its `outfile`
    /// here.
    Resample {
        /// `nresamp`.
        nresamp: usize,
        /// Its fit.
        fit: &'a SaBootFit,
    },
}

/// Watches [`elefan_sa_boot`] resample by resample and step by step, and can stop it: the
/// progress and cancellation of a Web Worker or a Python callback, where R writes its progress
/// to `outfile`.
///
/// Any `FnMut(&SaBootProgress) -> ControlFlow<()>` is a monitor; [`NoMonitor`] watches nothing.
pub trait SaBootMonitor {
    /// Called after each temperature step of each resample, and once per resample when it is
    /// done. `ControlFlow::Break(())` stops the run: during a resample's annealing, that
    /// resample's fit is dropped (it is not R's); after a resample, the fits so far are
    /// returned.
    fn progress(&mut self, progress: &SaBootProgress<'_>) -> ControlFlow<()>;
}

impl<F> SaBootMonitor for F
where
    F: FnMut(&SaBootProgress<'_>) -> ControlFlow<()>,
{
    fn progress(&mut self, progress: &SaBootProgress<'_>) -> ControlFlow<()> {
        self(progress)
    }
}

impl SaBootMonitor for NoMonitor {
    fn progress(&mut self, _: &SaBootProgress<'_>) -> ControlFlow<()> {
        ControlFlow::Continue(())
    }
}

/// TropFishR's `ELEFAN_SA_boot(lfq, ..., seed = seed)` with the system's clock for `SA_time`.
/// See [`elefan_sa_boot_with`].
///
/// # Errors
/// As [`elefan_sa_boot_with`].
pub fn elefan_sa_boot<M>(
    lfq: &LfqData,
    options: &ElefanSaBootOptions,
    seed: i32,
    monitor: &mut M,
) -> Result<ElefanSaBoot>
where
    M: SaBootMonitor + ?Sized,
{
    elefan_sa_boot_with(lfq, options, seed, None, monitor)
}

/// TropFishR's `ELEFAN_SA_boot(lfq, ..., seed = seed)`, without its summary
/// ([`ElefanSaBoot::summary`]), `outfile`, and the cluster (`parallel`, `no_cores`,
/// `clusterType`): R's parallel run gives the serial run's fits, as each resample sets its own
/// seed, and [`elefan_sa_boot_resample`] runs one resample for a caller that runs them in
/// parallel. `clock` measures each resample's `SA_time` (a time limit per resample, as each
/// `ELEFAN_SA` starts its own `GenSA`), in seconds; without one, the system's monotonic clock.
///
/// For `x` in `1:nresamp` (`bootFits`, `lapply(seq_len(nresamp), run)`), `fitOne(x)`
/// (lines 133-151):
/// 1. `set.seed(seed + x)`.
/// 2. `lfqb <- lfqResample(lfq)` ([`lfq_resample`]).
/// 3. `ELEFAN_SA(lfqb, ...)` ([`elefan_sa_with`]): GenSA's own generator, seeded with
///    `options.sa.seed` (R's always [`crate::gensa::GENSA_SEED`]).
/// 4. The fit: `c(unlist(par), agemax, seed + x, Rn_max)` ([`SaBootFit`]).
///
/// R's `seed = NULL` draws `round(runif(1, 0, 1e6))` from a generator seeded by the clock; here
/// the seed is required, as for [`crate::elefan::elefan_ga_boot`].
///
/// # Errors
/// [`Error::NoResamples`] for `nresamp = 0` (R stops in its summary);
/// [`Error::SeedOutOfRange`] when `seed + x` is above 2^31 - 1 (R's `set.seed` stops at that
/// resample); [`lfq_resample`]'s and [`elefan_sa_with`]'s errors, at the first resample that
/// has them.
pub fn elefan_sa_boot_with<M>(
    lfq: &LfqData,
    options: &ElefanSaBootOptions,
    seed: i32,
    mut clock: Option<Clock<'_>>,
    monitor: &mut M,
) -> Result<ElefanSaBoot>
where
    M: SaBootMonitor + ?Sized,
{
    let nresamp = options.nresamp;
    if nresamp == 0 {
        return Err(Error::NoResamples);
    }
    let mut fits = Vec::with_capacity(nresamp);
    let mut cancelled = false;
    for x in 1..=nresamp {
        let mut on_iteration = |progress: &SaProgress| {
            monitor.progress(&SaBootProgress::Iteration {
                x,
                nresamp,
                progress: *progress,
            })
        };
        let hooks = SaHooks {
            clock: clock.as_deref_mut().map(|c| c as Clock<'_>),
            on_iteration: Some(&mut on_iteration),
        };
        let fit = elefan_sa_boot_resample(lfq, options, seed, x, hooks)?;
        if fit.stop == SaStop::Cancelled {
            cancelled = true;
            break;
        }
        fits.push(fit);
        let done = monitor.progress(&SaBootProgress::Resample { nresamp, fit: &fit });
        if done.is_break() && x < nresamp {
            cancelled = true;
            break;
        }
    }
    Ok(ElefanSaBoot {
        seed,
        seasonalised: options.sa.seasonalised,
        fits,
        cancelled,
    })
}

/// Resample `x` (from 1) of [`elefan_sa_boot`] on its own: `fitOne(x)`, as a worker of R's
/// parallel run computes it. The fit depends only on `lfq`, `options` and `seed + x`
/// (`options.nresamp` is not used), so resamples run in parallel give [`elefan_sa_boot`]'s
/// fits (with a time limit, each as far as its own clock allows). `hooks` are
/// [`elefan_sa_with`]'s: a clock for `SA_time` and a step hook that can stop the annealing; the
/// fit is then [`SaStop::Cancelled`] and not R's.
///
/// # Errors
/// [`Error::SeedOutOfRange`] when `seed + x` is above 2^31 - 1; [`lfq_resample`]'s and
/// [`elefan_sa_with`]'s errors.
pub fn elefan_sa_boot_resample(
    lfq: &LfqData,
    options: &ElefanSaBootOptions,
    seed: i32,
    x: usize,
    hooks: SaHooks<'_>,
) -> Result<SaBootFit> {
    let (seed_x, lfqb) = resample_data(lfq, seed, x)?;
    // fitboot <- ELEFAN_SA(lfqb, ..., plot.score = FALSE, verbose = FALSE): GenSA draws from
    // its own generator, not R's
    let fitboot = elefan_sa_with(&lfqb, &options.sa, hooks)?;
    Ok(sa_boot_fit(x, seed_x, &fitboot))
}

/// `fitOne(x)` up to its `ELEFAN_SA` (lines 134-137): `set.seed(seed + x)` and
/// `lfqResample`. Returns `seed + x` and the data to fit.
fn resample_data(lfq: &LfqData, seed: i32, x: usize) -> Result<(i32, LfqData)> {
    // set.seed(seed + x)
    let seed_x = resample_seed(seed, x)?;
    let mut rng = RRng::set_seed(seed_x)?;
    // lfqb <- lfqResample(lfq)
    let lfqb = lfq_resample(lfq, None, &mut rng)?;
    Ok((seed_x, lfqb))
}

/// The row of `bootRaw` (line 150): `c(unlist(fitboot$par), agemax = fitboot$agemax, seed + x,
/// fitboot$Rn_max)`, with the search's counts.
fn sa_boot_fit(x: usize, seed_x: i32, fitboot: &ElefanSa) -> SaBootFit {
    SaBootFit {
        x,
        seed: seed_x,
        par: fitboot.par,
        phi_l: fitboot.phi_l,
        agemax: fitboot.agemax,
        rn_max: fitboot.rn_max,
        ncohort: fitboot.ncohort,
        evaluations: fitboot.score_trace.len(),
        iterations: fitboot.iterations,
        stop: fitboot.stop,
    }
}

/// The clock a run shares between its resamples: each resample's `ELEFAN_SA` reads it through
/// its own handle, as [`elefan_sa_boot_with`] lends the same clock to each.
type SharedClock<'a> = Rc<RefCell<BoxedClock<'a>>>;

/// [`elefan_sa_boot_with`] a step at a time, for a caller that stops between steps without a
/// monitor: a Web Worker returns to JavaScript's event loop between them to read a message
/// (#59). It owns the data, the clock, the fits so far and the resample being fitted
/// ([`ElefanSaRun`]), so it can be kept between calls.
///
/// Each [`ElefanSaBootRun::step`] returns what [`elefan_sa_boot_with`]'s monitor sees next, in
/// the same order: a temperature step of the resample being fitted
/// ([`SaBootProgress::Iteration`]), and, from the step that ends its annealing (which the
/// monitor does not see, as `GenSA` calls its hook only after a step that goes on), the
/// resample's fit ([`SaBootProgress::Resample`]). Stepped to its end, the run is
/// [`elefan_sa_boot_with`]'s bit for bit, with the same clock readings.
/// [`ElefanSaBootRun::finish`] before that returns the fits so far, as [`elefan_sa_boot_with`]
/// does when its monitor stops it after the same step.
pub struct ElefanSaBootRun<'a> {
    lfq: LfqData,
    options: ElefanSaBootOptions,
    seed: i32,
    clock: Option<SharedClock<'a>>,
    fits: Vec<SaBootFit>,
    /// The resample being fitted: `x`, `seed + x` and its `ELEFAN_SA`.
    current: Option<(usize, i32, ElefanSaRun<'a>)>,
}

impl<'a> ElefanSaBootRun<'a> {
    /// Sets the run up. `clock` measures each resample's `SA_time`, as in
    /// [`elefan_sa_boot_with`]; without one, the system's monotonic clock (none on wasm32
    /// without an operating system). Each resample is set up at the step that starts it, where
    /// [`elefan_sa_boot_with`] sets it up.
    ///
    /// # Errors
    /// [`Error::NoResamples`] for `nresamp = 0`, as [`elefan_sa_boot_with`].
    pub fn new(
        lfq: &LfqData,
        options: &ElefanSaBootOptions,
        seed: i32,
        clock: Option<BoxedClock<'a>>,
    ) -> Result<Self> {
        if options.nresamp == 0 {
            return Err(Error::NoResamples);
        }
        Ok(Self {
            lfq: lfq.clone(),
            options: options.clone(),
            seed,
            clock: clock.map(|c| Rc::new(RefCell::new(c))),
            fits: Vec::with_capacity(options.nresamp),
            current: None,
        })
    }

    /// Runs the next step and returns what [`elefan_sa_boot_with`]'s monitor sees after it:
    /// the next temperature step of the resample being fitted (setting the next resample up
    /// first, [`elefan_sa_boot_resample`]'s steps, when none is), or the fit of the resample
    /// whose annealing that step stopped. `None` once every resample is fitted.
    ///
    /// # Errors
    /// [`elefan_sa_boot_with`]'s, at the step where it has them. The run cannot go on after an
    /// error.
    pub fn step(&mut self) -> Result<Option<SaBootProgress<'_>>> {
        let nresamp = self.options.nresamp;
        if self.current.is_none() {
            if self.fits.len() == nresamp {
                return Ok(None);
            }
            let x = self.fits.len() + 1;
            let (seed_x, lfqb) = resample_data(&self.lfq, self.seed, x)?;
            let clock = self.clock.clone().map(|c| {
                let read = move || (c.borrow_mut())();
                Box::new(read) as BoxedClock<'a>
            });
            let run = ElefanSaRun::new(&lfqb, &self.options.sa, clock)?;
            self.current = Some((x, seed_x, run));
        }
        let (x, _, run) = self.current.as_mut().expect("a resample is being fitted");
        // GenSA calls its hook after each step that does not stop the run
        if run.step()?.is_none() {
            return Ok(Some(SaBootProgress::Iteration {
                x: *x,
                nresamp,
                progress: run.progress(),
            }));
        }
        let (x, seed_x, run) = self.current.take().expect("a resample is being fitted");
        self.fits.push(sa_boot_fit(x, seed_x, &run.finish()?));
        let fit = self.fits.last().expect("a fit was added");
        Ok(Some(SaBootProgress::Resample { nresamp, fit }))
    }

    /// Whether every resample is fitted.
    #[must_use]
    pub fn done(&self) -> bool {
        self.fits.len() == self.options.nresamp
    }

    /// The fits so far, in the order of the resamples.
    #[must_use]
    pub fn fits(&self) -> &[SaBootFit] {
        &self.fits
    }

    /// The seed given; resample `x` uses `seed + x`.
    #[must_use]
    pub fn seed(&self) -> i32 {
        self.seed
    }

    /// The run's result: [`elefan_sa_boot_with`]'s once [`ElefanSaBootRun::done`]; before
    /// that, the fits so far, with [`ElefanSaBoot::cancelled`]. The resample being fitted is
    /// dropped: its annealing has not stopped by its own rules (a step that stops it ends the
    /// resample), so its fit is not R's.
    #[must_use]
    pub fn finish(self) -> ElefanSaBoot {
        ElefanSaBoot {
            seed: self.seed,
            seasonalised: self.options.sa.seasonalised,
            cancelled: self.fits.len() < self.options.nresamp,
            fits: self.fits,
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::float_cmp)]

    use super::*;
    use crate::elefan::{SaParams, elefan_sa};
    use crate::gensa::GENSA_SEED;

    const MOCK: &str = "length,2024-01-15,2024-02-15,2024-03-15,2024-04-15\n\
        10.5,1,0,0,0\n11.5,6,1,0,0\n12.5,2,5,1,0\n13.5,0,2,6,1\n14.5,1,0,2,5\n\
        15.5,3,1,0,2\n16.5,6,3,1,0\n17.5,2,6,3,1\n18.5,0,2,5,4\n19.5,1,0,1,3\n";

    fn options(nresamp: usize) -> ElefanSaBootOptions {
        ElefanSaBootOptions {
            sa: ElefanSaOptions {
                init_par: SaParams::none(),
                low_par: SaParams {
                    linf: Some(18.0),
                    ..SaParams::none()
                },
                up_par: SaParams {
                    linf: Some(25.0),
                    ..SaParams::none()
                },
                sa_time: None,
                maxit: Some(5),
                ma: 3,
                ..ElefanSaOptions::default()
            },
            nresamp,
        }
    }

    #[test]
    fn defaults_are_elefan_sa_boot_s() {
        let o = ElefanSaBootOptions::default();
        assert_eq!(o.sa, ElefanSaOptions::default());
        assert_eq!(o.nresamp, 200);
        assert_eq!(o.sa.init_par, SaParams::all(50.0, 0.5, 0.5, 0.0, 0.0));
        assert_eq!(
            (o.sa.sa_time, o.sa.maxit, o.sa.sa_temp),
            (Some(60.0), None, 1e5)
        );
        assert_eq!((o.sa.nb_stop_improvement, o.sa.seed), (None, GENSA_SEED));
    }

    #[test]
    fn each_resample_is_set_seed_resample_then_elefan_sa() {
        let lfq = LfqData::from_csv_str(MOCK).unwrap();
        let o = options(3);
        let boot = elefan_sa_boot(&lfq, &o, 10, &mut NoMonitor).unwrap();
        assert_eq!(boot.seeds(), [11, 12, 13]);
        assert!(!boot.cancelled);
        for fit in &boot.fits {
            let mut rng = RRng::set_seed(fit.seed).unwrap();
            let lfqb = lfq_resample(&lfq, None, &mut rng).unwrap();
            // GenSA's seed is R's fixed one in every resample, whatever `seed`
            let r = elefan_sa(&lfqb, &o.sa).unwrap();
            assert_eq!(r.seed, GENSA_SEED);
            assert_eq!(
                (fit.par, fit.rn_max, fit.agemax, fit.phi_l),
                (r.par, r.rn_max, r.agemax, r.phi_l)
            );
            assert_eq!(
                (fit.ncohort, fit.evaluations, fit.iterations, fit.stop),
                (
                    r.ncohort,
                    r.score_trace.len(),
                    r.iterations,
                    SaStop::MaxIterations
                )
            );
            // and on its own, in any order
            let one = elefan_sa_boot_resample(&lfq, &o, 10, fit.x, SaHooks::default()).unwrap();
            assert_eq!(one, *fit);
        }
    }

    #[test]
    fn each_resample_has_its_own_time_limit() {
        let lfq = LfqData::from_csv_str(MOCK).unwrap();
        let mut o = options(2);
        o.sa.maxit = Some(1000);
        o.sa.sa_time = Some(5.0);
        // a clock that moves a second per reading: each resample's GenSA starts its own count
        let mut t = 0.0;
        let mut clock = || {
            t += 1.0;
            t
        };
        let boot = elefan_sa_boot_with(&lfq, &o, 1, Some(&mut clock), &mut NoMonitor).unwrap();
        assert_eq!(boot.fits.len(), 2);
        for fit in &boot.fits {
            assert_eq!(fit.stop, SaStop::MaxTime);
            assert!(fit.iterations < 1000);
        }
        assert_eq!(boot.fits[0].evaluations, boot.fits[1].evaluations);
    }

    #[test]
    fn the_monitor_sees_and_can_stop_each_resample() {
        let lfq = LfqData::from_csv_str(MOCK).unwrap();
        let o = options(3);
        let full = elefan_sa_boot(&lfq, &o, 1, &mut NoMonitor).unwrap();

        let mut done = Vec::new();
        let mut steps = 0;
        let mut stop_after_two = |p: &SaBootProgress<'_>| match p {
            SaBootProgress::Iteration { nresamp, .. } => {
                assert_eq!(*nresamp, 3);
                steps += 1;
                ControlFlow::Continue(())
            }
            SaBootProgress::Resample { fit, .. } => {
                done.push(fit.x);
                if fit.x == 2 {
                    ControlFlow::Break(())
                } else {
                    ControlFlow::Continue(())
                }
            }
        };
        let boot = elefan_sa_boot(&lfq, &o, 1, &mut stop_after_two).unwrap();
        assert!(boot.cancelled);
        assert_eq!(done, [1, 2]);
        // the hook runs after every step but the one that ends the search
        assert_eq!(steps, full.fits[0].iterations + full.fits[1].iterations - 2);
        assert_eq!(boot.fits, full.fits[..2]);

        // stopped during resample 2's annealing: that fit is dropped
        let mut stop_in_two = |p: &SaBootProgress<'_>| match p {
            SaBootProgress::Iteration { x: 2, .. } => ControlFlow::Break(()),
            _ => ControlFlow::Continue(()),
        };
        let boot = elefan_sa_boot(&lfq, &o, 1, &mut stop_in_two).unwrap();
        assert!(boot.cancelled);
        assert_eq!(boot.fits, full.fits[..1]);

        // a break after the last resample is not a cancellation
        let mut stop_at_end = |p: &SaBootProgress<'_>| match p {
            SaBootProgress::Resample { fit, .. } if fit.x == 3 => ControlFlow::Break(()),
            _ => ControlFlow::Continue(()),
        };
        let boot = elefan_sa_boot(&lfq, &o, 1, &mut stop_at_end).unwrap();
        assert!(!boot.cancelled);
        assert_eq!(boot, full);
    }

    #[test]
    fn the_summary_is_boot_summary_of_the_fits() {
        let lfq = LfqData::from_csv_str(MOCK).unwrap();
        let boot = elefan_sa_boot(&lfq, &options(5), 7, &mut NoMonitor).unwrap();
        let pars: Vec<GrowthParams> = boot.fits.iter().map(|f| f.par).collect();
        let rn: Vec<f64> = boot.fits.iter().map(|f| f.rn_max).collect();
        let o = BootSummaryOptions::default();
        assert_eq!(
            boot.summary(&o).unwrap(),
            boot_summary(&pars, &rn, false, &o).unwrap()
        );
    }

    /// What a monitor sees: a temperature step (`x`, the step, the best score) or a resample's
    /// fit.
    #[derive(Debug, PartialEq)]
    enum Seen {
        Iteration(usize, SaProgress),
        Resample(SaBootFit),
    }

    fn seen(p: &SaBootProgress<'_>) -> Seen {
        match p {
            SaBootProgress::Iteration { x, progress, .. } => Seen::Iteration(*x, *progress),
            SaBootProgress::Resample { fit, .. } => Seen::Resample(**fit),
        }
    }

    /// A clock that moves a second per reading, from 0.
    fn ticking() -> impl FnMut() -> f64 {
        let mut t = 0.0;
        move || {
            t += 1.0;
            t
        }
    }

    #[test]
    fn the_run_stepped_to_its_end_is_elefan_sa_boot() {
        let lfq = LfqData::from_csv_str(MOCK).unwrap();
        let o = options(3);
        let mut events = Vec::new();
        let mut watch = |p: &SaBootProgress<'_>| {
            events.push(seen(p));
            ControlFlow::Continue(())
        };
        let full = elefan_sa_boot(&lfq, &o, 10, &mut watch).unwrap();

        let mut run = ElefanSaBootRun::new(&lfq, &o, 10, None).unwrap();
        assert_eq!(run.seed(), 10);
        let mut steps = Vec::new();
        while let Some(p) = run.step().unwrap() {
            steps.push(seen(&p));
        }
        assert_eq!(steps, events);
        assert!(run.done());
        assert_eq!(run.fits(), &full.fits[..]);
        assert!(run.step().unwrap().is_none());
        assert_eq!(run.finish(), full);
    }

    #[test]
    fn the_run_reads_the_clock_as_elefan_sa_boot_with() {
        let lfq = LfqData::from_csv_str(MOCK).unwrap();
        let mut o = options(3);
        o.sa.maxit = Some(1000);
        o.sa.sa_time = Some(7.0);
        let mut events = Vec::new();
        let mut watch = |p: &SaBootProgress<'_>| {
            events.push(seen(p));
            ControlFlow::Continue(())
        };
        let mut clock = ticking();
        let full = elefan_sa_boot_with(&lfq, &o, 2, Some(&mut clock), &mut watch).unwrap();
        assert!(full.fits.iter().all(|f| f.stop == SaStop::MaxTime));

        let mut run = ElefanSaBootRun::new(&lfq, &o, 2, Some(Box::new(ticking()))).unwrap();
        let mut steps = Vec::new();
        while let Some(p) = run.step().unwrap() {
            steps.push(seen(&p));
        }
        assert_eq!(steps, events);
        assert_eq!(run.finish(), full);
    }

    #[test]
    fn finished_early_it_is_elefan_sa_boot_stopped_at_that_step() {
        let lfq = LfqData::from_csv_str(MOCK).unwrap();
        let o = options(3);
        let mut steps = 0;
        let mut count = |_: &SaBootProgress<'_>| {
            steps += 1;
            ControlFlow::Continue(())
        };
        let full = elefan_sa_boot(&lfq, &o, 4, &mut count).unwrap();
        for k in 0..=steps {
            let mut run = ElefanSaBootRun::new(&lfq, &o, 4, None).unwrap();
            for _ in 0..k {
                run.step().unwrap();
            }
            let stepped = run.finish();
            // the monitor stops the run at step k
            let mut seen = 0;
            let mut stop_at_k = |_: &SaBootProgress<'_>| {
                seen += 1;
                if seen == k {
                    ControlFlow::Break(())
                } else {
                    ControlFlow::Continue(())
                }
            };
            let stopped = if k == 0 {
                ElefanSaBoot {
                    fits: Vec::new(),
                    cancelled: true,
                    ..full.clone()
                }
            } else {
                elefan_sa_boot(&lfq, &o, 4, &mut stop_at_k).unwrap()
            };
            assert_eq!(stepped, stopped, "finished after {k} steps");
        }
    }

    #[test]
    fn the_run_stops_where_elefan_sa_boot_stops() {
        let lfq = LfqData::from_csv_str(MOCK).unwrap();
        assert_eq!(
            ElefanSaBootRun::new(&lfq, &options(0), 1, None).err(),
            Some(Error::NoResamples)
        );
        // the second resample's seed is above 2^31 - 1: the first is fitted, then the error
        let mut run = ElefanSaBootRun::new(&lfq, &options(2), i32::MAX - 1, None).unwrap();
        let error = loop {
            match run.step() {
                Ok(Some(_)) => {}
                Ok(None) => panic!("the run ended"),
                Err(e) => break e,
            }
        };
        assert_eq!(error, Error::SeedOutOfRange(2_147_483_648));
        assert_eq!(run.fits().len(), 1);
        // ELEFAN_SA's errors, at the first step: an even MA
        let mut o = options(1);
        o.sa.ma = 4;
        let mut run = ElefanSaBootRun::new(&lfq, &o, 1, None).unwrap();
        assert_eq!(run.step().err(), Some(Error::InvalidMovingAverage(4)));
    }

    #[test]
    fn stops_where_r_stops() {
        let lfq = LfqData::from_csv_str(MOCK).unwrap();
        assert_eq!(
            elefan_sa_boot(&lfq, &options(0), 1, &mut NoMonitor),
            Err(Error::NoResamples)
        );
        // seed + 1 runs; seed + 2 is above 2^31 - 1
        assert!(
            elefan_sa_boot_resample(&lfq, &options(1), i32::MAX - 1, 1, SaHooks::default()).is_ok()
        );
        assert_eq!(
            elefan_sa_boot(&lfq, &options(2), i32::MAX - 1, &mut NoMonitor),
            Err(Error::SeedOutOfRange(2_147_483_648))
        );
        // ELEFAN_SA's errors, at the first resample: an even MA
        let mut o = options(1);
        o.sa.ma = 4;
        assert_eq!(
            elefan_sa_boot(&lfq, &o, 1, &mut NoMonitor),
            Err(Error::InvalidMovingAverage(4))
        );
    }
}
