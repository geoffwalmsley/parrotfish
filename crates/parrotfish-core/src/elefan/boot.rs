//! `ELEFAN_GA_boot`: bootstrapped `ELEFAN_GA` (TropFishR's `R/ELEFAN_GA_boot.R`, lines
//! 155-204, and `bootFits` in `R/lfqBoot_internal.R`, lines 9-32, at the pinned commit).
//!
//! Resample `x` sets R's generator with `set.seed(seed + x)`, resamples the data
//! ([`lfq_resample`]) and fits `ELEFAN_GA` to it, continuing the same stream
//! ([`elefan_ga_with_rng`]). Every draw is R's (#10, option C), so each resample's estimates
//! are TropFishR's, and a resample depends only on the data, the settings and `seed + x`: the
//! resamples can run in any order, or in parallel, and give the same fits.
//!
//! [`ElefanGaBootRun`] runs the same fits a step (a generation, or the end of a resample) at a
//! time, for a caller that stops between steps without a monitor: a Web Worker returns to
//! JavaScript's event loop between them to read a message (as #59 did for the fits).
//!
//! The summary `ELEFAN_GA_boot` returns besides the fits (`bootSummary`: the maximum density
//! of `ks::kde`, the medians and the confidence intervals) is [`ElefanGaBoot::summary`]
//! ([`crate::elefan::boot_summary()`]), computed separately so that a caller can summarise the
//! fits of resamples it ran itself.

use std::ops::ControlFlow;

use crate::elefan::{ElefanGa, ElefanGaOptions, ElefanGaRun, GrowthParams, elefan_ga_with_rng};
use crate::error::{Error, Result};
use crate::ga::{GaGeneration, GaStop, NoMonitor};
use crate::lfq::{LfqData, ModifyOptions, lfq_modify, lfq_resample};
use crate::rrandom::RRng;

/// The arguments of `ELEFAN_GA_boot`, with TropFishR's defaults. The seed is an argument of
/// [`elefan_ga_boot`] of its own.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ElefanGaBootOptions {
    /// The arguments passed to `ELEFAN_GA` for each resample. `ELEFAN_GA_boot`'s defaults
    /// differ from `ELEFAN_GA`'s: `popSize = 60`, `maxiter = 50`, `run = 10`, `pmutation =
    /// 0.2`; the others are the same (`pcrossover = 0.8`, `elitism = max(1, round(popSize *
    /// 0.05))`, `MA = 5`, `addl.sqrt = FALSE`, `agemax = NULL`, `flagging.out = TRUE`, the
    /// default bounds).
    pub ga: ElefanGaOptions,
    /// `nresamp`: the number of resamples. Default 200.
    pub nresamp: usize,
    /// `bin_size`: re-bin each resample with `lfqModify(lfqb, bin_size = bin_size)` before
    /// the fit. Default `None` (R's `NA`, no re-binning); NaN is `NA` too.
    pub bin_size: Option<f64>,
}

impl Default for ElefanGaBootOptions {
    fn default() -> Self {
        Self {
            ga: ElefanGaOptions {
                pop_size: 60,
                maxiter: 50,
                run: 10,
                pmutation: 0.2,
                ..ElefanGaOptions::default()
            },
            nresamp: 200,
            bin_size: None,
        }
    }
}

/// One resample's fit: a row of `bootRaw`, with its seed and score.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BootFit {
    /// The resample, from 1 (`x` in `fitOne(x)`).
    pub x: usize,
    /// Its seed, `seed + x` (an element of R's `seed`).
    pub seed: i32,
    /// `Linf`, `K`, `t_anchor`, and `C` and `ts` when seasonalised (0 otherwise): `ELEFAN_GA`'s
    /// `par` on the resample.
    pub par: GrowthParams,
    /// `phiL`: `log10(K) + 2 * log10(Linf)`.
    pub phi_l: f64,
    /// `agemax`: `ELEFAN_GA`'s, from `lfqFitCurves` at `par`.
    pub agemax: f64,
    /// `Rn_max`: the fit's score, unrounded (`ELEFAN_GA_boot` returns it rounded to 3 decimals,
    /// [`crate::elefan::BootSummary::rn_max`]).
    pub rn_max: f64,
    /// `ncohort`: `ELEFAN_GA`'s, from `lfqFitCurves` at `par` (R does not return it).
    pub ncohort: usize,
    /// The generations the genetic algorithm ran (R does not return it).
    pub iter: usize,
    /// Why it stopped: [`GaStop::Cancelled`] when the monitor stopped it, and then the fit is
    /// not R's.
    pub stop: GaStop,
}

/// What `ELEFAN_GA_boot` returns, without its summary ([`ElefanGaBoot::summary`]): the fit of
/// each resample.
#[derive(Debug, Clone, PartialEq)]
pub struct ElefanGaBoot {
    /// The seed given; resample `x` used `seed + x`.
    pub seed: i32,
    /// Whether `C` and `ts` were fitted.
    pub seasonalised: bool,
    /// The fits, in the order of the resamples (`bootRaw`, `seed` and `Rn_max`): all
    /// `nresamp`, or those finished before the monitor stopped the run.
    pub fits: Vec<BootFit>,
    /// Whether the monitor stopped the run before the last resample.
    pub cancelled: bool,
}

impl ElefanGaBoot {
    /// The seed of each resample (R's `seed`), for [`crate::lfq::lfq_resample_seeds`].
    #[must_use]
    pub fn seeds(&self) -> Vec<i32> {
        self.fits.iter().map(|f| f.seed).collect()
    }
}

/// What [`elefan_ga_boot`] shows its monitor.
#[derive(Debug, Clone, Copy)]
pub enum BootProgress<'a> {
    /// A generation of resample `x`'s genetic algorithm.
    Generation {
        /// The resample, from 1.
        x: usize,
        /// `nresamp`.
        nresamp: usize,
        /// The generation ([`crate::ga::GaMonitor`]).
        generation: GaGeneration<'a>,
    },
    /// Resample `fit.x` is done: R's `bootFits` writes "resamp x completed" to its `outfile`
    /// here.
    Resample {
        /// `nresamp`.
        nresamp: usize,
        /// Its fit.
        fit: &'a BootFit,
    },
}

/// Watches [`elefan_ga_boot`] resample by resample and generation by generation, and can stop
/// it: the progress and cancellation of a Web Worker or a Python callback, where R writes its
/// progress to `outfile`.
///
/// Any `FnMut(&BootProgress) -> ControlFlow<()>` is a monitor; [`NoMonitor`] watches nothing.
pub trait BootMonitor {
    /// Called once per generation of each resample, and once per resample when it is done.
    /// `ControlFlow::Break(())` stops the run: during a generation, that resample's fit is
    /// dropped (it is not R's); after a resample, the fits so far are returned.
    fn progress(&mut self, progress: &BootProgress<'_>) -> ControlFlow<()>;
}

impl<F> BootMonitor for F
where
    F: FnMut(&BootProgress<'_>) -> ControlFlow<()>,
{
    fn progress(&mut self, progress: &BootProgress<'_>) -> ControlFlow<()> {
        self(progress)
    }
}

impl BootMonitor for NoMonitor {
    fn progress(&mut self, _: &BootProgress<'_>) -> ControlFlow<()> {
        ControlFlow::Continue(())
    }
}

/// TropFishR's `ELEFAN_GA_boot(lfq, ..., seed = seed)`, without its summary
/// ([`ElefanGaBoot::summary`]), `outfile`, and
/// the cluster (`parallel`, `no_cores`, `clusterType`): R's parallel run gives the serial run's
/// fits, as each resample sets its own seed, and [`elefan_ga_boot_resample`] runs one resample
/// for a caller that runs them in parallel.
///
/// For `x` in `1:nresamp` (`bootFits`, `lapply(seq_len(nresamp), run)`), `fitOne(x)`
/// (lines 176-197):
/// 1. `set.seed(seed + x)`.
/// 2. `lfqb <- lfqResample(lfq)` ([`lfq_resample`]); with `bin_size`, `lfqb <-
///    lfqModify(lfqb, bin_size = bin_size)`.
/// 3. `ELEFAN_GA(lfqb, ..., seed = NULL)`: the genetic algorithm continues the generator
///    ([`elefan_ga_with_rng`]).
/// 4. The fit: `c(unlist(par), agemax, seed + x, Rn_max)` ([`BootFit`]).
///
/// R's `seed = NULL` draws `round(runif(1, 0, 1e6))` from a generator seeded by the clock; here
/// the seed is required, as for [`crate::elefan::elefan_ga`] (TECHNICAL.md, "The seed").
///
/// # Errors
/// [`Error::NoResamples`] for `nresamp = 0` (R stops in its summary);
/// [`Error::SeedOutOfRange`] when `seed + x` is above 2^31 - 1 (R's `set.seed` stops at that
/// resample); [`lfq_resample`]'s, [`lfq_modify`]'s and [`elefan_ga_with_rng`]'s errors, at the
/// first resample that has them.
pub fn elefan_ga_boot<M>(
    lfq: &LfqData,
    options: &ElefanGaBootOptions,
    seed: i32,
    monitor: &mut M,
) -> Result<ElefanGaBoot>
where
    M: BootMonitor + ?Sized,
{
    let nresamp = options.nresamp;
    if nresamp == 0 {
        return Err(Error::NoResamples);
    }
    let mut fits = Vec::with_capacity(nresamp);
    let mut cancelled = false;
    for x in 1..=nresamp {
        let mut ga_monitor = |generation: &GaGeneration<'_>| {
            monitor.progress(&BootProgress::Generation {
                x,
                nresamp,
                generation: *generation,
            })
        };
        let fit = elefan_ga_boot_resample(lfq, options, seed, x, &mut ga_monitor)?;
        if fit.stop == GaStop::Cancelled {
            cancelled = true;
            break;
        }
        fits.push(fit);
        let done = monitor.progress(&BootProgress::Resample { nresamp, fit: &fit });
        if done.is_break() && x < nresamp {
            cancelled = true;
            break;
        }
    }
    Ok(ElefanGaBoot {
        seed,
        seasonalised: options.ga.seasonalised,
        fits,
        cancelled,
    })
}

/// Resample `x` (from 1) of [`elefan_ga_boot`] on its own: `fitOne(x)`, as a worker of R's
/// parallel run computes it. The fit depends only on `lfq`, `options` and `seed + x`
/// (`options.nresamp` is not used), so resamples run in parallel give [`elefan_ga_boot`]'s
/// fits. `monitor` sees the genetic algorithm's generations and can stop it; the fit is then
/// [`GaStop::Cancelled`] and not R's.
///
/// # Errors
/// [`Error::SeedOutOfRange`] when `seed + x` is above 2^31 - 1; [`lfq_resample`]'s,
/// [`lfq_modify`]'s and [`elefan_ga_with_rng`]'s errors.
pub fn elefan_ga_boot_resample<M>(
    lfq: &LfqData,
    options: &ElefanGaBootOptions,
    seed: i32,
    x: usize,
    monitor: &mut M,
) -> Result<BootFit>
where
    M: crate::ga::GaMonitor + ?Sized,
{
    let (seed_x, mut rng, lfqb) = resample_data(lfq, options, seed, x)?;
    // fitboot <- ELEFAN_GA(lfqb, ..., parallel = FALSE, plot.score = FALSE, seed = NULL)
    let fitboot = elefan_ga_with_rng(&lfqb, &options.ga, &mut rng, monitor)?;
    Ok(boot_fit(x, seed_x, &fitboot))
}

/// `fitOne(x)` up to its `ELEFAN_GA` (lines 177-183): `set.seed(seed + x)`, `lfqResample` and
/// `bin_size`'s re-binning. Returns `seed + x`, the generator after the resampling, and the
/// data to fit.
fn resample_data(
    lfq: &LfqData,
    options: &ElefanGaBootOptions,
    seed: i32,
    x: usize,
) -> Result<(i32, RRng, LfqData)> {
    // set.seed(seed + x)
    let seed_x = resample_seed(seed, x)?;
    let mut rng = RRng::set_seed(seed_x)?;

    // lfqb <- lfqResample(lfq)
    let mut lfqb = lfq_resample(lfq, None, &mut rng)?;
    // if(!is.na(bin_size) && is.numeric(bin_size)) lfqb <- lfqModify(lfqb, bin_size = bin_size)
    if let Some(bin_size) = options.bin_size.filter(|b| !b.is_nan()) {
        lfqb = lfq_modify(
            &lfqb,
            &ModifyOptions {
                bin_size: Some(bin_size),
                ..ModifyOptions::default()
            },
        )?;
    }
    Ok((seed_x, rng, lfqb))
}

/// The row of `bootRaw` (line 196): `c(unlist(fitboot$par), agemax = fitboot$agemax, seed + x,
/// fitboot$Rn_max)`.
fn boot_fit(x: usize, seed_x: i32, fitboot: &ElefanGa) -> BootFit {
    BootFit {
        x,
        seed: seed_x,
        par: fitboot.par,
        phi_l: fitboot.phi_l,
        agemax: fitboot.agemax,
        rn_max: fitboot.rn_max,
        ncohort: fitboot.ncohort,
        iter: fitboot.ga.iter,
        stop: fitboot.ga.stop,
    }
}

/// [`elefan_ga_boot`] a step at a time, for a caller that stops between steps without a
/// monitor: a Web Worker returns to JavaScript's event loop between them to read a message
/// (#59). It owns the data, the fits so far and the resample being fitted, so it can be kept
/// between calls.
///
/// Each [`ElefanGaBootRun::step`] returns what [`elefan_ga_boot`]'s monitor sees next, in the
/// same order: a generation of the resample being fitted ([`BootProgress::Generation`], from
/// [`ElefanGaRun::step`]), and after the generation that ends its genetic algorithm, the
/// resample's fit ([`BootProgress::Resample`]). Stepped to its end, the run is
/// [`elefan_ga_boot`]'s bit for bit. [`ElefanGaBootRun::finish`] before that returns the fits
/// so far, as [`elefan_ga_boot`] does when its monitor stops it after the same step and at
/// every step after.
#[derive(Debug, Clone)]
pub struct ElefanGaBootRun {
    lfq: LfqData,
    options: ElefanGaBootOptions,
    seed: i32,
    fits: Vec<BootFit>,
    /// The resample being fitted: `x`, `seed + x` and its `ELEFAN_GA`.
    current: Option<(usize, i32, ElefanGaRun)>,
}

impl ElefanGaBootRun {
    /// Sets the run up. Each resample is set up at the step that starts it, where
    /// [`elefan_ga_boot`] sets it up.
    ///
    /// # Errors
    /// [`Error::NoResamples`] for `nresamp = 0`, as [`elefan_ga_boot`].
    pub fn new(lfq: &LfqData, options: &ElefanGaBootOptions, seed: i32) -> Result<Self> {
        if options.nresamp == 0 {
            return Err(Error::NoResamples);
        }
        Ok(Self {
            lfq: lfq.clone(),
            options: *options,
            seed,
            fits: Vec::with_capacity(options.nresamp),
            current: None,
        })
    }

    /// Runs the next step and returns what [`elefan_ga_boot`]'s monitor sees after it: the
    /// next generation of the resample being fitted (setting the next resample up first,
    /// [`elefan_ga_boot_resample`]'s steps, when none is), or the fit of the resample whose
    /// genetic algorithm stopped at the last step. `None` once every resample is fitted.
    ///
    /// # Errors
    /// [`elefan_ga_boot`]'s, at the step where it has them. The run cannot go on after an
    /// error.
    pub fn step(&mut self) -> Result<Option<BootProgress<'_>>> {
        let nresamp = self.options.nresamp;
        if self
            .current
            .as_ref()
            .is_some_and(|(_, _, run)| run.stop().is_some())
        {
            let (x, seed_x, run) = self.current.take().expect("a resample is being fitted");
            self.fits.push(boot_fit(x, seed_x, &run.finish()?));
            let fit = self.fits.last().expect("a fit was added");
            return Ok(Some(BootProgress::Resample { nresamp, fit }));
        }
        if self.current.is_none() {
            if self.fits.len() == nresamp {
                return Ok(None);
            }
            let x = self.fits.len() + 1;
            let (seed_x, rng, lfqb) = resample_data(&self.lfq, &self.options, self.seed, x)?;
            let run = ElefanGaRun::with_rng(&lfqb, &self.options.ga, rng)?;
            self.current = Some((x, seed_x, run));
        }
        let (x, _, run) = self.current.as_mut().expect("a resample is being fitted");
        run.step()?;
        let generation = run.generation().expect("a generation was evaluated");
        Ok(Some(BootProgress::Generation {
            x: *x,
            nresamp,
            generation,
        }))
    }

    /// Whether every resample is fitted.
    #[must_use]
    pub fn done(&self) -> bool {
        self.fits.len() == self.options.nresamp
    }

    /// The fits so far, in the order of the resamples.
    #[must_use]
    pub fn fits(&self) -> &[BootFit] {
        &self.fits
    }

    /// The seed given; resample `x` uses `seed + x`.
    #[must_use]
    pub fn seed(&self) -> i32 {
        self.seed
    }

    /// The run's result: [`elefan_ga_boot`]'s once [`ElefanGaBootRun::done`]; before that, the
    /// fits so far, with [`ElefanGaBoot::cancelled`]. The fit of the resample being fitted is
    /// one of them if its genetic algorithm has stopped by its own rules (it is then R's), and
    /// is dropped otherwise.
    ///
    /// # Errors
    /// `lfqFitCurves`'s at the estimates of the resample being fitted, if they are taken.
    pub fn finish(mut self) -> Result<ElefanGaBoot> {
        if let Some((x, seed_x, run)) = self.current.take()
            && run.stop().is_some()
        {
            self.fits.push(boot_fit(x, seed_x, &run.finish()?));
        }
        Ok(ElefanGaBoot {
            seed: self.seed,
            seasonalised: self.options.ga.seasonalised,
            cancelled: self.fits.len() < self.options.nresamp,
            fits: self.fits,
        })
    }
}

/// `seed + x`, the seed of resample `x` of `ELEFAN_GA_boot` and `ELEFAN_SA_boot`.
///
/// # Errors
/// [`Error::SeedOutOfRange`] when it is above 2^31 - 1 (R's `set.seed` stops).
pub(crate) fn resample_seed(seed: i32, x: usize) -> Result<i32> {
    let seed_x = i64::from(seed) + i64::try_from(x).unwrap_or(i64::MAX);
    i32::try_from(seed_x).map_err(|_| Error::SeedOutOfRange(seed_x))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::float_cmp)]

    use super::*;
    use crate::elefan::PartialGrowthParams;

    const MOCK: &str = "length,2024-01-15,2024-02-15,2024-03-15,2024-04-15\n\
        10.5,1,0,0,0\n11.5,6,1,0,0\n12.5,2,5,1,0\n13.5,0,2,6,1\n14.5,1,0,2,5\n\
        15.5,3,1,0,2\n16.5,6,3,1,0\n17.5,2,6,3,1\n18.5,0,2,5,4\n19.5,1,0,1,3\n";

    fn options(nresamp: usize) -> ElefanGaBootOptions {
        ElefanGaBootOptions {
            ga: ElefanGaOptions {
                pop_size: 12,
                maxiter: 4,
                run: 3,
                ma: 3,
                low_par: PartialGrowthParams {
                    linf: Some(18.0),
                    ..PartialGrowthParams::default()
                },
                up_par: PartialGrowthParams {
                    linf: Some(25.0),
                    ..PartialGrowthParams::default()
                },
                ..ElefanGaBootOptions::default().ga
            },
            nresamp,
            bin_size: None,
        }
    }

    #[test]
    fn defaults_are_elefan_ga_boot_s() {
        let o = ElefanGaBootOptions::default();
        assert_eq!(
            (o.ga.pop_size, o.ga.maxiter, o.ga.run, o.ga.pmutation),
            (60, 50, 10, 0.2)
        );
        assert_eq!((o.ga.pcrossover, o.ga.elitism, o.ga.ma), (0.8, None, 5));
        assert!(o.ga.flagging_out && !o.ga.seasonalised && !o.ga.addl_sqrt);
        assert_eq!((o.nresamp, o.bin_size), (200, None));
    }

    #[test]
    fn each_resample_is_set_seed_resample_then_elefan_ga() {
        let lfq = LfqData::from_csv_str(MOCK).unwrap();
        let o = options(3);
        let boot = elefan_ga_boot(&lfq, &o, 10, &mut NoMonitor).unwrap();
        assert_eq!(boot.seeds(), [11, 12, 13]);
        assert!(!boot.cancelled);
        for fit in &boot.fits {
            let mut rng = RRng::set_seed(fit.seed).unwrap();
            let lfqb = lfq_resample(&lfq, None, &mut rng).unwrap();
            let r = elefan_ga_with_rng(&lfqb, &o.ga, &mut rng, &mut NoMonitor).unwrap();
            assert_eq!(
                (fit.par, fit.rn_max, fit.agemax),
                (r.par, r.rn_max, r.agemax)
            );
            assert_eq!(fit.phi_l, r.phi_l);
            // and on its own, in any order
            let one = elefan_ga_boot_resample(&lfq, &o, 10, fit.x, &mut NoMonitor).unwrap();
            assert_eq!(one, *fit);
        }
    }

    #[test]
    fn bin_size_re_bins_each_resample() {
        let lfq = LfqData::from_csv_str(MOCK).unwrap();
        let mut o = options(1);
        o.bin_size = Some(2.0);
        let fit = elefan_ga_boot_resample(&lfq, &o, 5, 1, &mut NoMonitor).unwrap();
        let mut rng = RRng::set_seed(6).unwrap();
        let lfqb = lfq_resample(&lfq, None, &mut rng).unwrap();
        let modify = ModifyOptions {
            bin_size: Some(2.0),
            ..ModifyOptions::default()
        };
        let lfqb = lfq_modify(&lfqb, &modify).unwrap();
        let r = elefan_ga_with_rng(&lfqb, &o.ga, &mut rng, &mut NoMonitor).unwrap();
        assert_eq!(fit.par, r.par);
        // NaN is R's NA: no re-binning
        o.bin_size = Some(f64::NAN);
        let plain = elefan_ga_boot_resample(&lfq, &o, 5, 1, &mut NoMonitor).unwrap();
        o.bin_size = None;
        assert_eq!(
            plain,
            elefan_ga_boot_resample(&lfq, &o, 5, 1, &mut NoMonitor).unwrap()
        );
    }

    #[test]
    fn the_monitor_sees_and_can_stop_each_resample() {
        let lfq = LfqData::from_csv_str(MOCK).unwrap();
        let o = options(3);
        let full = elefan_ga_boot(&lfq, &o, 1, &mut NoMonitor).unwrap();

        let mut done = Vec::new();
        let mut generations = 0;
        let mut stop_after_two = |p: &BootProgress<'_>| match p {
            BootProgress::Generation { nresamp, .. } => {
                assert_eq!(*nresamp, 3);
                generations += 1;
                ControlFlow::Continue(())
            }
            BootProgress::Resample { fit, .. } => {
                done.push(fit.x);
                if fit.x == 2 {
                    ControlFlow::Break(())
                } else {
                    ControlFlow::Continue(())
                }
            }
        };
        let boot = elefan_ga_boot(&lfq, &o, 1, &mut stop_after_two).unwrap();
        assert!(boot.cancelled);
        assert_eq!(done, [1, 2]);
        assert_eq!(generations, full.fits[0].iter + full.fits[1].iter);
        assert_eq!(boot.fits, full.fits[..2]);

        // stopped during resample 2's genetic algorithm: that fit is dropped
        let mut stop_in_two = |p: &BootProgress<'_>| match p {
            BootProgress::Generation { x: 2, .. } => ControlFlow::Break(()),
            _ => ControlFlow::Continue(()),
        };
        let boot = elefan_ga_boot(&lfq, &o, 1, &mut stop_in_two).unwrap();
        assert!(boot.cancelled);
        assert_eq!(boot.fits, full.fits[..1]);

        // a break after the last resample is not a cancellation
        let mut stop_at_end = |p: &BootProgress<'_>| match p {
            BootProgress::Resample { fit, .. } if fit.x == 3 => ControlFlow::Break(()),
            _ => ControlFlow::Continue(()),
        };
        let boot = elefan_ga_boot(&lfq, &o, 1, &mut stop_at_end).unwrap();
        assert!(!boot.cancelled);
        assert_eq!(boot, full);
    }

    /// What a monitor sees: a generation (`x`, `iter`, its best fitness) or a resample's fit.
    #[derive(Debug, PartialEq)]
    enum Seen {
        Generation(usize, usize, f64),
        Resample(BootFit),
    }

    fn seen(p: &BootProgress<'_>) -> Seen {
        match p {
            BootProgress::Generation { x, generation, .. } => {
                Seen::Generation(*x, generation.iter, generation.summary.max)
            }
            BootProgress::Resample { fit, .. } => Seen::Resample(**fit),
        }
    }

    #[test]
    fn the_run_stepped_to_its_end_is_elefan_ga_boot() {
        let lfq = LfqData::from_csv_str(MOCK).unwrap();
        let o = options(3);
        let mut events = Vec::new();
        let mut watch = |p: &BootProgress<'_>| {
            events.push(seen(p));
            ControlFlow::Continue(())
        };
        let full = elefan_ga_boot(&lfq, &o, 10, &mut watch).unwrap();

        let mut run = ElefanGaBootRun::new(&lfq, &o, 10).unwrap();
        assert_eq!(run.seed(), 10);
        let mut steps = Vec::new();
        while let Some(p) = run.step().unwrap() {
            steps.push(seen(&p));
        }
        assert_eq!(steps, events);
        assert!(run.done());
        assert_eq!(run.fits(), &full.fits[..]);
        assert!(run.step().unwrap().is_none());
        assert_eq!(run.finish().unwrap(), full);
    }

    #[test]
    fn finished_early_it_is_elefan_ga_boot_stopped_at_that_step() {
        let lfq = LfqData::from_csv_str(MOCK).unwrap();
        let o = options(3);
        let mut steps = 0;
        let mut count = |_: &BootProgress<'_>| {
            steps += 1;
            ControlFlow::Continue(())
        };
        let full = elefan_ga_boot(&lfq, &o, 4, &mut count).unwrap();
        for k in 0..=steps {
            let mut run = ElefanGaBootRun::new(&lfq, &o, 4).unwrap();
            for _ in 0..k {
                run.step().unwrap();
            }
            let stepped = run.finish().unwrap();
            // the monitor stops the run at step k and at every step after, as the bindings'
            // progress callbacks do
            let mut seen = 0;
            let mut stop_from_k = |_: &BootProgress<'_>| {
                seen += 1;
                if seen >= k {
                    ControlFlow::Break(())
                } else {
                    ControlFlow::Continue(())
                }
            };
            let stopped = if k == 0 {
                ElefanGaBoot {
                    fits: Vec::new(),
                    cancelled: true,
                    ..full.clone()
                }
            } else {
                elefan_ga_boot(&lfq, &o, 4, &mut stop_from_k).unwrap()
            };
            assert_eq!(stepped, stopped, "finished after {k} steps");
        }
    }

    #[test]
    fn the_run_stops_where_elefan_ga_boot_stops() {
        let lfq = LfqData::from_csv_str(MOCK).unwrap();
        assert_eq!(
            ElefanGaBootRun::new(&lfq, &options(0), 1).unwrap_err(),
            Error::NoResamples
        );
        // the second resample's seed is above 2^31 - 1: the first is fitted, then the error
        let mut run = ElefanGaBootRun::new(&lfq, &options(2), i32::MAX - 1).unwrap();
        let error = loop {
            match run.step() {
                Ok(Some(_)) => {}
                Ok(None) => panic!("the run ended"),
                Err(e) => break e,
            }
        };
        assert_eq!(error, Error::SeedOutOfRange(2_147_483_648));
        assert_eq!(run.fits().len(), 1);
        let mut o = options(1);
        o.ga.pop_size = 0;
        let mut run = ElefanGaBootRun::new(&lfq, &o, 1).unwrap();
        assert!(matches!(run.step(), Err(Error::InvalidGaSetting(_))));
    }

    #[test]
    fn stops_where_r_stops() {
        let lfq = LfqData::from_csv_str(MOCK).unwrap();
        assert_eq!(
            elefan_ga_boot(&lfq, &options(0), 1, &mut NoMonitor),
            Err(Error::NoResamples)
        );
        // seed + 1 runs; seed + 2 is above 2^31 - 1
        assert!(
            elefan_ga_boot_resample(&lfq, &options(1), i32::MAX - 1, 1, &mut NoMonitor).is_ok()
        );
        assert_eq!(
            elefan_ga_boot(&lfq, &options(2), i32::MAX - 1, &mut NoMonitor),
            Err(Error::SeedOutOfRange(2_147_483_648))
        );
        let mut o = options(1);
        o.ga.pop_size = 0;
        assert!(matches!(
            elefan_ga_boot(&lfq, &o, 1, &mut NoMonitor),
            Err(Error::InvalidGaSetting(_))
        ));
    }
}
