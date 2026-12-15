//! Generalized simulated annealing: the R package GenSA 1.1.15, which TropFishR's `ELEFAN_SA`
//! calls.
//!
//! A port of GenSA's engine (`src/Engine.cpp`, `Engine::initialize` and `Engine::startSearch`
//! with what they call), its random numbers (`Utils::ran2`, `Utils::yyGas`), and its local
//! search (`Engine::smoothSearch`: L-BFGS-B on finite-difference gradients, in the private
//! module `gensa::lbfgsb`), with the settings `GenSA()` (`R/GenSA.R`) passes and `ELEFAN_SA` leaves alone: the visiting
//! parameter 2.62, the acceptance parameter -5, a Markov chain of twice the number of
//! parameters, re-annealing below a temperature of 0.1 (`tem.restart`), `smooth = TRUE`,
//! `high.dim = TRUE` and `trace.mat = TRUE`. Not ported: `threshold.stop`, a constraint
//! function (`jc`), `simple.function`, `smooth = FALSE` (R's `constrOptim`) and `high.dim =
//! FALSE`, which `ELEFAN_SA` cannot reach.
//!
//! `ELEFAN_SA` is accepted by its outcome, not draw for draw (#10; TECHNICAL.md, "ELEFAN_SA"),
//! but the engine follows the C line for line, with GenSA's own generator, so that a run seeded
//! with [`GENSA_SEED`] can replay R's: GenSA 1.1.15 ignores its `seed` control and always uses
//! -100377 (`Engine::initialize` resets it).

pub(crate) mod lbfgsb;

use std::ops::ControlFlow;

use crate::rnum::{c_exp, c_log, c_sin};
use crate::rstats::gamma::lgammafn;
use crate::{Error, Result};
use lbfgsb::{Lbfgsb, Task};

/// The seed GenSA 1.1.15 always uses: `Engine::initialize` sets `idum_ = -100377` whatever
/// `control$seed` says. Seeding [`gensa`] with it reproduces R's stream of random numbers.
pub const GENSA_SEED: u32 = 100377;

/// `BIG_VALUE` (`Engine.h`): the energy of a point where the function is NaN or infinite.
const BIG_VALUE: f64 = 1e13;

/// GenSA's controls that `ELEFAN_SA` can set (`con` in `R/GenSA.R`), with GenSA's defaults.
#[derive(Debug, Clone, PartialEq)]
pub struct GenSaControl {
    /// `maxit`: the number of temperature steps (default 5000). The last step runs no Markov
    /// chain (`stepRecord == maxStep_` stops first), so `maxit = 1` evaluates only the start.
    pub maxit: u32,
    /// `temperature`: the starting temperature (default 5230).
    pub temperature: f64,
    /// `nb.stop.improvement`: stop after this many steps without a new minimum from the local
    /// search; -1 (the default) never stops.
    pub nb_stop_improvement: i32,
    /// `max.call`: stop after this many evaluations, checked where GenSA checks its stopping
    /// rules (not inside a local search, which can run over); default 1e7.
    pub max_call: i64,
    /// `max.time`: stop after this many seconds of the clock ([`GenSaHooks::clock`]); `None`
    /// (the default) for no limit.
    pub max_time: Option<f64>,
    /// The seed of GenSA's generator (`idum = -seed`); [`GENSA_SEED`] by default, which is R's.
    pub seed: u32,
}

impl Default for GenSaControl {
    fn default() -> Self {
        GenSaControl {
            maxit: 5000,
            temperature: 5230.0,
            nb_stop_improvement: -1,
            max_call: 10_000_000,
            max_time: None,
            seed: GENSA_SEED,
        }
    }
}

/// Why a run stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GenSaStop {
    /// `maxit` steps.
    MaxIterations,
    /// `max.time` seconds.
    MaxTime,
    /// `max.call` evaluations.
    MaxCalls,
    /// `nb.stop.improvement` steps without a new minimum.
    NoImprovement,
    /// The progress hook asked to stop.
    Cancelled,
}

/// The state after a temperature step, passed to [`GenSaHooks::on_iteration`].
#[derive(Debug, Clone, Copy)]
pub struct GenSaProgress<'a> {
    /// GenSA's step counter (`stepRecord`), from 1 to `maxit`.
    pub iteration: u32,
    /// `maxit`.
    pub maxit: u32,
    /// The temperature of the step.
    pub temperature: f64,
    /// Evaluations of the function so far.
    pub evaluations: i64,
    /// The smallest value found so far (`eMini_`).
    pub best_value: f64,
    /// Where it was found (`xMini_`).
    pub best_par: &'a [f64],
}

/// A clock in seconds (any origin), for `max.time`.
pub type Clock<'a> = &'a mut dyn FnMut() -> f64;

/// A hook called after each temperature step; `ControlFlow::Break(())` stops the run.
pub type OnIteration<'a> = &'a mut dyn FnMut(&GenSaProgress<'_>) -> ControlFlow<()>;

/// What a caller can plug into a run: a clock and a progress hook. With `clock: None`,
/// `max_time` uses the system's monotonic clock where there is one (not on wasm32 without an
/// operating system, where a time limit then fails with [`Error::ClockRequired`]).
#[derive(Default)]
pub struct GenSaHooks<'a> {
    /// The clock `max_time` is measured with. R's GenSA measures CPU time (`clock()`).
    pub clock: Option<Clock<'a>>,
    /// Called after each temperature step, with the best point so far; returning
    /// `ControlFlow::Break(())` stops the run, which then returns the best point so far
    /// ([`GenSaStop::Cancelled`]).
    pub on_iteration: Option<OnIteration<'a>>,
}

/// The result of [`gensa`] (`GenSA()`'s list, without `trace.mat`).
#[derive(Debug, Clone, PartialEq)]
pub struct GenSaResult {
    /// `value`: the smallest value found.
    pub value: f64,
    /// `par`: where it was found.
    pub par: Vec<f64>,
    /// `counts`: the number of evaluations of the function.
    pub counts: i64,
    /// GenSA's step counter when it stopped (`stepRecord`).
    pub iterations: u32,
    /// Why it stopped.
    pub stop: GenSaStop,
}

/// `GenSA(par, fn, lower, upper, control)`: minimises `f` from `par` within `lower` and
/// `upper` (`R/GenSA.R` and `Engine.cpp`).
///
/// `f` may fail; the error ends the run (as an R error in `fn` stops `GenSA`). Its value is
/// the energy GenSA minimises: NaN and infinities count as 1e13, and a point outside the
/// bounds (only the start can be) adds a penalty of 1e8 per unit outside.
///
/// # Errors
///
/// [`Error::BoundsLengthMismatch`], [`Error::InconsistentBounds`] and
/// [`Error::NonFiniteStart`] where GenSA stops; [`Error::InfiniteBound`]; [`Error::ClockRequired`]
/// for a time limit without a clock on wasm32; and any error of `f`.
pub fn gensa<F>(
    par: &[f64],
    lower: &[f64],
    upper: &[f64],
    f: F,
    control: &GenSaControl,
    hooks: GenSaHooks<'_>,
) -> Result<GenSaResult>
where
    F: FnMut(&[f64]) -> Result<f64>,
{
    let GenSaHooks {
        clock,
        mut on_iteration,
    } = hooks;
    let clock = clock.map(|c| Box::new(c) as BoxedClock<'_>);
    let mut run = GenSaRun::new(par, lower, upper, f, control, clock)?;
    // Engine::startSearch calls the hook after each step that does not stop the run
    while run.step()?.is_none() {
        if let Some(hook) = on_iteration.as_mut()
            && hook(&run.progress()).is_break()
        {
            break;
        }
    }
    Ok(run.result())
}

/// A clock [`GenSaRun`] owns: any `FnMut() -> f64`, such as a [`Clock`] boxed.
pub type BoxedClock<'a> = Box<dyn FnMut() -> f64 + 'a>;

/// The function GenSA minimises: any `FnMut(&[f64]) -> Result<f64>`, or a type of the
/// caller's that keeps what it needs between steps of a [`GenSaRun`] ([`GenSaRun::objective`]
/// reads it back).
pub trait Objective {
    /// The value of the function at `x`.
    ///
    /// # Errors
    /// Any error ends the run (as an R error in `fn` stops `GenSA`).
    fn value(&mut self, x: &[f64]) -> Result<f64>;
}

impl<F> Objective for F
where
    F: FnMut(&[f64]) -> Result<f64>,
{
    fn value(&mut self, x: &[f64]) -> Result<f64> {
        self(x)
    }
}

/// [`gensa`] one temperature step at a time, for a caller that stops between steps without a
/// hook: a Web Worker returns to JavaScript's event loop between them to read a message (#59).
///
/// Stepped to its end, a run is [`gensa`]'s bit for bit (which is a `GenSaRun` stepped to its
/// end, calling its hook between steps); stopped between steps, it is the run [`gensa`] gives
/// when its hook stops it at the same step, [`GenSaStop::Cancelled`]. It owns the function and
/// the clock, so it can be kept between calls.
pub struct GenSaRun<'a, F> {
    engine: Engine<'a, F>,
    /// Why the run stopped, once a stopping rule has stopped it.
    stop: Option<GenSaStop>,
}

impl<'a, F> GenSaRun<'a, F>
where
    F: Objective,
{
    /// Checks the inputs as `GenSA()` does, then starts the search as GenSA's engine does
    /// (`Engine::initialize` and `Engine::startSearch` up to its main loop): the energy of the
    /// start, redrawn while it is not finite. With `clock: None`, `max_time` uses the system's
    /// monotonic clock where there is one.
    ///
    /// # Errors
    /// As [`gensa`], before its first step.
    pub fn new(
        par: &[f64],
        lower: &[f64],
        upper: &[f64],
        f: F,
        control: &GenSaControl,
        clock: Option<BoxedClock<'a>>,
    ) -> Result<Self> {
        check_inputs(par, lower, upper)?;
        let clock = match (clock, control.max_time) {
            (Some(clock), _) => Some(clock),
            (None, Some(_)) => Some(Box::new(system_clock_fn()?) as BoxedClock<'a>),
            (None, None) => None,
        };
        let mut engine = Engine::new(par, lower, upper, f, control, clock);
        engine.initialize()?;
        let stop = engine.start_search()?;
        Ok(Self { engine, stop })
    }

    /// Runs the next temperature step (a re-annealing restarts the schedule within the step).
    /// Returns why the run stopped, once it has; a step after that does nothing.
    ///
    /// # Errors
    /// Any error of the function. The run cannot go on after an error.
    pub fn step(&mut self) -> Result<Option<GenSaStop>> {
        if self.stop.is_none() {
            self.stop = self.engine.step()?;
        }
        Ok(self.stop)
    }

    /// Why the run stopped, once it has.
    #[must_use]
    pub fn stop(&self) -> Option<GenSaStop> {
        self.stop
    }

    /// The state after the last step, as [`gensa`]'s hook sees it.
    #[must_use]
    pub fn progress(&self) -> GenSaProgress<'_> {
        let e = &self.engine;
        GenSaProgress {
            iteration: e.step_record,
            maxit: u32::try_from(e.max_step).unwrap_or(0),
            temperature: e.tem,
            evaluations: e.nb_fct_call,
            best_value: e.e_mini,
            best_par: &e.x_mini,
        }
    }

    /// The result so far: [`gensa`]'s once the run has stopped; before that, the best point so
    /// far, with [`GenSaStop::Cancelled`].
    #[must_use]
    pub fn result(&self) -> GenSaResult {
        let e = &self.engine;
        GenSaResult {
            value: e.e_mini,
            par: e.x_mini.clone(),
            counts: e.nb_fct_call,
            iterations: e.step_record,
            stop: self.stop.unwrap_or(GenSaStop::Cancelled),
        }
    }

    /// The function minimised.
    pub fn objective(&self) -> &F {
        &self.engine.f
    }

    /// The function minimised, taken out of the run.
    pub fn into_objective(self) -> F {
        self.engine.f
    }
}

/// `GenSA()`'s checks (`R/GenSA.R`, lines 301-320), in its order, and Rust's own on infinite
/// bounds.
fn check_inputs(par: &[f64], lower: &[f64], upper: &[f64]) -> Result<()> {
    let mismatch = Error::BoundsLengthMismatch {
        n_par: par.len(),
        n_lower: lower.len(),
        n_upper: upper.len(),
    };
    if lower.len() != upper.len() || lower.is_empty() {
        return Err(mismatch);
    }
    // cmp <- unique(lower < upper); if (length(cmp) != 1 || !cmp) stop(...)
    for (index, (&lo, &up)) in lower.iter().zip(upper).enumerate() {
        // NaN bounds fail too, as R's `!cmp` is NA there
        if lo.partial_cmp(&up) != Some(std::cmp::Ordering::Less) {
            return Err(Error::InconsistentBounds {
                index,
                lower: lo,
                upper: up,
            });
        }
    }
    if par.len() != lower.len() {
        return Err(mismatch);
    }
    for (index, &value) in par.iter().enumerate() {
        if !value.is_finite() {
            return Err(Error::NonFiniteStart { index, value });
        }
    }
    for (index, (&lo, &up)) in lower.iter().zip(upper).enumerate() {
        if !lo.is_finite() || !up.is_finite() {
            return Err(Error::InfiniteBound {
                index,
                lower: lo,
                upper: up,
            });
        }
    }
    Ok(())
}

/// The system's monotonic clock, in seconds since the call.
#[cfg(not(all(target_arch = "wasm32", target_os = "unknown")))]
fn system_clock_fn() -> Result<impl FnMut() -> f64> {
    let start = std::time::Instant::now();
    Ok(move || start.elapsed().as_secs_f64())
}

/// wasm32 without an operating system has no clock: the caller must pass one.
#[cfg(all(target_arch = "wasm32", target_os = "unknown"))]
fn system_clock_fn() -> Result<impl FnMut() -> f64> {
    Err::<fn() -> f64, _>(Error::ClockRequired)
}

/// GenSA's generator: Numerical Recipes' `ran2` (L'Ecuyer's combined generator with a
/// Bays-Durham shuffle; `Utils::ran2`), whose C statics become fields.
#[derive(Debug, Clone)]
pub(crate) struct Ran2 {
    idum: i64,
    idum2: i64,
    iv: [i64; 32],
    iy: i64,
}

impl Ran2 {
    /// A generator to be seeded by its first draw: `idum = -seed` (GenSA's `seed` is negative;
    /// `Caller::execute` negates a positive one). Seeds 0 and 1 give the same stream, as
    /// `ran2` takes `max(-idum, 1)`.
    pub(crate) fn new(seed: u32) -> Self {
        Ran2 {
            idum: -i64::from(seed),
            idum2: 123_456_789,
            iv: [0; 32],
            iy: 0,
        }
    }

    /// `Utils::ran2`: a uniform deviate in (0, 1), at most 0.99999987999999995.
    #[allow(clippy::excessive_precision)] // AM and RNMX as Engine.cpp writes them
    pub(crate) fn next(&mut self) -> f64 {
        if self.idum <= 0 {
            self.idum = (-self.idum).max(1);
            self.idum2 = self.idum;
            for j in (1..=40).rev() {
                let k = self.idum / 53668;
                self.idum = (self.idum - k * 53668) * 40014 - k * 12211;
                if self.idum < 0 {
                    self.idum += 2_147_483_563;
                }
                if j <= 32 {
                    self.iv[j - 1] = self.idum;
                }
            }
            self.iy = self.iv[0];
        }
        let k = self.idum / 53668;
        self.idum = (self.idum - k * 53668) * 40014 - k * 12211;
        if self.idum < 0 {
            self.idum += 2_147_483_563;
        }
        let k = self.idum2 / 52774;
        self.idum2 = (self.idum2 - k * 52774) * 40692 - k * 3791;
        if self.idum2 < 0 {
            self.idum2 += 2_147_483_399;
        }
        // iy is in [1, 2147483562], so j is in [1, 32]
        let j = usize::try_from(self.iy / 67_108_862 + 1).unwrap_or(1);
        self.iy = self.iv[j - 1] - self.idum2;
        self.iv[j - 1] = self.idum;
        if self.iy < 1 {
            self.iy += 2_147_483_562;
        }
        let d1 = self.iy as f64 * 4.6566130573917691e-10;
        if d1 <= 0.99999987999999995 {
            d1
        } else {
            0.99999987999999995
        }
    }
}

/// `Utils::yyGas`: standard normal deviates by Marsaglia's polar method, two per pair of
/// uniforms, the second kept for the next call.
#[derive(Debug, Clone)]
struct YyGas {
    usey: bool,
    ranbyx: f64,
}

impl YyGas {
    fn new() -> Self {
        YyGas {
            usey: true,
            ranbyx: 0.0,
        }
    }

    fn next(&mut self, rng: &mut Ran2) -> f64 {
        if self.usey {
            loop {
                let x = rng.next() * 2.0 - 1.0;
                let y = rng.next() * 2.0 - 1.0;
                let s = x * x + y * y;
                if s <= 0.0 || s >= 1.0 {
                    continue;
                }
                let root = (-2.0 / s * c_log(s)).sqrt();
                self.ranbyx = x * root;
                let ranbyy = y * root;
                self.usey = false;
                return ranbyy;
            }
        }
        self.usey = true;
        self.ranbyx
    }
}

/// `Engine` (`Engine.h`, `Engine.cpp`), with the R function as an [`Objective`], and the
/// locals of `Engine::startSearch`'s main loop as fields, so that the loop can run a step at a
/// time ([`Engine::step`]).
struct Engine<'a, F> {
    f: F,
    clock: Option<BoxedClock<'a>>,
    lower: Vec<f64>,
    upper: Vec<f64>,
    x_range: Vec<f64>,
    x: Vec<f64>,
    x_mini: Vec<f64>,
    x_buffer: Vec<f64>,
    g: Vec<f64>,
    etot: f64,
    etot0: f64,
    e_mini: f64,
    f_value: f64,
    tem_sta: f64,
    tem: f64,
    qv: f64,
    qa: f64,
    reps: f64,
    pg_tol: f64,
    factr: f64,
    max_time: f64,
    tem_restart: f64,
    start_time: f64,
    nb_fct_call: i64,
    max_fct_call: i64,
    it_soft_max: i32,
    ind_trace: i32,
    max_step: i32,
    step_record: u32,
    no_improvement_stop: i32,
    markov_length: usize,
    /// The step (`nSteps`) of the last row of GenSA's trace matrix, which `checkStoping`
    /// reads for `nb.stop.improvement`; `None` while the trace is empty.
    last_trace_step: Option<f64>,
    rng: Ran2,
    gas: YyGas,
    /// `startSearch`'s `eMiniMarkov`.
    e_mini_markov: f64,
    /// `startSearch`'s `indexNoEminiUpdate`.
    index_no_emini_update: i32,
    /// `startSearch`'s `indexTolEminiUpdate`.
    index_tol_emini_update: i32,
    /// `startSearch`'s `xMiniMarkov`.
    x_mini_markov: Vec<f64>,
    /// `startSearch`'s loop counter `i`, which re-annealing sets back to 0.
    i: i32,
}

impl<'a, F> Engine<'a, F>
where
    F: Objective,
{
    fn new(
        par: &[f64],
        lower: &[f64],
        upper: &[f64],
        f: F,
        control: &GenSaControl,
        clock: Option<BoxedClock<'a>>,
    ) -> Self {
        let n = par.len();
        Engine {
            f,
            clock,
            lower: lower.to_vec(),
            upper: upper.to_vec(),
            x_range: vec![0.0; n],
            x: par.to_vec(),
            x_mini: vec![0.0; n],
            x_buffer: vec![0.0; n],
            g: vec![0.0; n],
            etot: 0.0,
            etot0: 0.0,
            e_mini: 0.0,
            f_value: 0.0,
            tem_sta: control.temperature,
            tem: 0.0,
            qv: 2.62,
            qa: -5.0,
            reps: 1e-6,
            pg_tol: 1e-6,
            factr: 1000.0,
            // R's max.time = NULL is DBL_MAX
            max_time: control.max_time.unwrap_or(f64::MAX),
            tem_restart: 0.1,
            start_time: 0.0,
            nb_fct_call: 0,
            max_fct_call: control.max_call,
            it_soft_max: 0,
            ind_trace: 0,
            max_step: i32::try_from(control.maxit).unwrap_or(i32::MAX),
            step_record: 0,
            no_improvement_stop: control.nb_stop_improvement,
            // con$markov.length <- 2 * length(lower)
            markov_length: 2 * n,
            last_trace_step: None,
            rng: Ran2::new(control.seed),
            gas: YyGas::new(),
            e_mini_markov: 0.0,
            index_no_emini_update: 0,
            index_tol_emini_update: 1000,
            x_mini_markov: vec![0.0; n],
            i: 0,
        }
    }

    fn now(&mut self) -> f64 {
        self.clock.as_mut().map_or(0.0, |c| c())
    }

    /// `Engine::initialize`: the energy of the starting point, redrawn uniformly within the
    /// bounds while it is 1e13 or more (NaN or infinite).
    fn initialize(&mut self) -> Result<()> {
        let n = self.x.len();
        self.it_soft_max = i32::try_from(n * 6).unwrap_or(i32::MAX);
        for i in 0..n {
            self.x_range[i] = self.upper[i] - self.lower[i];
        }
        loop {
            let x = self.x.clone();
            self.energy(&x)?;
            if self.etot >= BIG_VALUE {
                for i in 0..n {
                    let rd = self.rng.next();
                    self.x[i] = self.lower[i] + rd * (self.upper[i] - self.lower[i]);
                }
            } else {
                return Ok(());
            }
        }
    }

    /// `Engine::energy`: `fn(x)` plus a penalty of 1e8 per unit outside the bounds; NaN and
    /// infinities become `BIG_VALUE`.
    fn energy(&mut self, x: &[f64]) -> Result<()> {
        const K_SPRING: f64 = 1e8;
        let mut penalty = 0.0;
        // deltaEnergy is not reset per parameter: a NaN parameter adds the previous one's
        let mut delta_energy = 0.0;
        for (i, &xi) in x.iter().enumerate() {
            if xi >= self.lower[i] && xi <= self.upper[i] {
                delta_energy = 0.0;
            } else {
                if xi < self.lower[i] {
                    delta_energy = (xi - self.lower[i]).abs() * K_SPRING;
                }
                if xi > self.upper[i] {
                    delta_energy = (xi - self.upper[i]).abs() * K_SPRING;
                }
            }
            penalty += delta_energy;
        }
        // Engine::fn passes 0 for a parameter that is not finite
        let x4r: Vec<f64> = x
            .iter()
            .map(|&v| if v.is_finite() { v } else { 0.0 })
            .collect();
        self.etot = self.f.value(&x4r)?;
        self.nb_fct_call += 1;
        self.etot += penalty;
        if !self.etot.is_finite() {
            self.etot = BIG_VALUE;
        }
        Ok(())
    }

    /// `Engine::fObjective`: copies x into the current state `x_` (so a local search leaves
    /// `x_` at the last point it evaluated), then its energy.
    fn f_objective(&mut self, x: &[f64]) -> Result<f64> {
        self.x.copy_from_slice(x);
        let x = self.x.clone();
        self.energy(&x)?;
        Ok(self.etot)
    }

    /// `Engine::visita`: a step from the visiting distribution at temperature `tem`.
    fn visita(&mut self) -> f64 {
        let q = self.qv;
        let temp = self.tem;
        let pi = 1f64.asin() * 2.0;
        let fator1 = c_exp(c_log(temp) / (q - 1.0));
        let fator2 = c_exp((4.0 - q) * c_log(q - 1.0));
        let fator3 = c_exp((2.0 - q) * c_log(2.0) / (q - 1.0));
        let fator4 = pi.sqrt() * fator1 * fator2 / (fator3 * (3.0 - q));
        let fator5 = 1.0 / (q - 1.0) - 0.5;
        let d1 = 2.0 - fator5;
        let fator6 = pi * (1.0 - fator5) / c_sin(pi * (1.0 - fator5)) / c_exp(lgammafn(d1));
        let sigmax = c_exp(-(q - 1.0) * c_log(fator6 / fator4) / (3.0 - q));
        let x = sigmax * self.gas.next(&mut self.rng);
        let y = self.gas.next(&mut self.rng);
        let den = c_exp((q - 1.0) * c_log(y.abs()) / (3.0 - q));
        x / den
    }

    /// A visit of component k: `visita`, clamped at 1e8, added to `xBackup_[k]` and wrapped
    /// into the bounds with `Utils::dMod`.
    fn visit_component(&mut self, k: usize, x_backup: &[f64]) {
        let mut visit = self.visita();
        if visit > 1e8 {
            visit = 1e8 * self.rng.next();
        } else if visit < -1e8 {
            visit = -1e8 * self.rng.next();
        }
        self.x[k] = visit + x_backup[k];
        let a = self.x[k] - self.lower[k];
        let b = d_mod(a, self.x_range[k]) + self.x_range[k];
        self.x[k] = d_mod(b, self.x_range[k]) + self.lower[k];
        if (self.x[k] - self.lower[k]).abs() < 1e-10 {
            self.x[k] += 1e-10;
        }
    }

    /// `Engine::checkStoping`, without `threshold.stop` (`knowRealEnergy_` is false).
    fn check_stopping(&mut self) -> Option<GenSaStop> {
        let time_span = self.now() - self.start_time;
        if time_span > self.max_time {
            return Some(GenSaStop::MaxTime);
        }
        if self.nb_fct_call >= self.max_fct_call {
            return Some(GenSaStop::MaxCalls);
        }
        if self.no_improvement_stop != -1 {
            let last_iter_best_value = self.last_trace_step?;
            if f64::from(self.ind_trace) - last_iter_best_value
                >= f64::from(self.no_improvement_stop)
            {
                return Some(GenSaStop::NoImprovement);
            }
        }
        None
    }

    /// `tracer_.addValue(...)` for the four keys: only the step is read again.
    fn add_trace(&mut self) {
        self.last_trace_step = Some(f64::from(self.ind_trace));
    }

    /// `Engine::lsEnergy`: the local search from x, which it overwrites with the point found.
    fn ls_energy(&mut self, x: &mut [f64]) -> Result<f64> {
        self.x_buffer.copy_from_slice(x);
        self.smooth_search()?;
        x.copy_from_slice(&self.x_buffer);
        Ok(self.f_value)
    }

    /// `Engine::smoothSearch`: L-BFGS-B from `xBuffer_` (5 corrections, `factr` 1000, `pgtol`
    /// 1e-6), stopped after `itSoftMax_` calls of `setulb` (`6 n`, within 100 and 1000).
    fn smooth_search(&mut self) -> Result<()> {
        let m = 5;
        // if (itSoftMax_ < 100) itSoftMax_ = 100; else if (itSoftMax_ > 1000) ...
        self.it_soft_max = self.it_soft_max.clamp(100, 1000);
        let mut lb = Lbfgsb::new(&self.lower, &self.upper, m, self.factr, self.pg_tol);
        // `double f` is uninitialised in the C; setulb sets it before it is read
        let mut f = 0.0;
        let mut iter = 0;
        loop {
            // L111
            if iter >= self.it_soft_max {
                self.f_value = f;
                return Ok(());
            }
            let mut xb = std::mem::take(&mut self.x_buffer);
            let mut g = std::mem::take(&mut self.g);
            let task = lb.setulb(&mut xb, &mut f, &mut g);
            self.x_buffer = xb;
            self.g = g;
            iter += 1;
            match task {
                Task::FgStart | Task::FgLnsrch => {
                    let xb = self.x_buffer.clone();
                    f = self.f_objective(&xb)?;
                    self.gradient()?;
                }
                Task::NewX => {}
                _ => {
                    self.f_value = f;
                    return Ok(());
                }
            }
        }
    }

    /// `Engine::gradient`: central differences with steps of 1e-6, shortened at the bounds,
    /// `f(x + e)` evaluated before `f(x - e)`; 101 where the result is not finite.
    fn gradient(&mut self) -> Result<()> {
        let n = self.x_buffer.len();
        for i in 0..n {
            let mut x1 = self.x_buffer.clone();
            let mut x2 = self.x_buffer.clone();
            let mut reps_l = self.reps;
            let mut reps_r = self.reps;
            x1[i] = self.x_buffer[i] + reps_r;
            if x1[i] > self.upper[i] {
                x1[i] = self.upper[i];
                reps_r = x1[i] - self.x_buffer[i];
            }
            x2[i] = self.x_buffer[i] - reps_l;
            if x2[i] < self.lower[i] {
                x2[i] = self.lower[i];
                reps_l = self.x_buffer[i] - x2[i];
            }
            let f1 = self.f_objective(&x1)?;
            let f2 = self.f_objective(&x2)?;
            self.g[i] = (f1 - f2) / (reps_l + reps_r);
            if !self.g[i].is_finite() {
                self.g[i] = 101.0;
            }
        }
        Ok(())
    }

    /// `Engine::startSearch` with `lsEnd_` true (`high.dim = TRUE`), up to its main loop.
    /// Returns a stop when the stopping rules stop the run before its first step.
    fn start_search(&mut self) -> Result<Option<GenSaStop>> {
        self.ind_trace = 0;
        self.start_time = self.now();
        self.e_mini = self.etot;
        self.x_mini = self.x.clone();
        self.etot0 = self.etot;
        // (the local search of the start, `if (!lsEnd_)`, is skipped)
        if self.etot < self.e_mini {
            self.e_mini = self.etot;
            self.x_mini = self.x.clone();
        }
        self.etot0 = self.etot;
        self.tem = self.tem_sta;
        if let Some(stop) = self.check_stopping() {
            return Ok(Some(stop));
        }
        self.step_record = 0;
        // L2435: the main loop starts with i = 0
        self.i = 0;
        Ok(None)
    }

    /// One temperature step of `Engine::startSearch`'s main loop: the Markov chain, then the
    /// local searches. Returns a stop when the run stops in the step. Re-annealing (`goto
    /// L2435` with `i = 0`) goes on within the step, to the next temperature.
    fn step(&mut self) -> Result<Option<GenSaStop>> {
        let n = self.x.len();
        loop {
            // while (i < maxStep_)
            if self.i >= self.max_step {
                return Ok(Some(GenSaStop::MaxIterations));
            }
            let i = self.i;
            let it_new = i + 1;
            self.ind_trace += 1;
            let s1 = f64::from(it_new);
            let s = s1 + 1.0;
            let t1 = c_exp((self.qv - 1.0) * c_log(2.0)) - 1.0;
            let t2 = c_exp((self.qv - 1.0) * c_log(s)) - 1.0;
            self.tem = self.tem_sta * t1 / t2;
            self.step_record += 1;
            if self.step_record as i64 == i64::from(self.max_step) {
                return Ok(Some(GenSaStop::MaxIterations));
            }
            if self.tem < self.tem_restart {
                // re-annealing: back to L2435 with i = 0
                self.i = 0;
                continue;
            }
            let tem_qa = self.tem / f64::from(it_new);
            self.index_no_emini_update += 1;

            // the Markov chain
            let mut e_mini_not_changed = true;
            for j in 0..self.markov_length {
                if j == 0 {
                    e_mini_not_changed = true;
                }
                if j == 0 && i == 0 {
                    e_mini_not_changed = false;
                }
                let x_backup = self.x.clone();
                if j < n {
                    for k in 0..n {
                        self.visit_component(k, &x_backup);
                    }
                } else {
                    self.visit_component(j - n, &x_backup);
                }
                let x = self.x.clone();
                self.energy(&x)?;
                if self.etot < self.etot0 {
                    self.etot0 = self.etot;
                    if self.etot < self.e_mini {
                        self.e_mini = self.etot;
                        self.x_mini = self.x.clone();
                        e_mini_not_changed = false;
                        self.index_no_emini_update = 0;
                    }
                } else {
                    let r = self.rng.next();
                    let pqa1 = (self.qa - 1.0) * (self.etot - self.etot0) / tem_qa + 1.0;
                    let pqa = if pqa1 < 0.0 {
                        0.0
                    } else {
                        c_exp(c_log(pqa1) / (1.0 - self.qa))
                    };
                    if r > pqa {
                        self.x = x_backup;
                    } else {
                        self.etot0 = self.etot;
                    }
                }
                if let Some(stop) = self.check_stopping() {
                    return Ok(Some(stop));
                }
                if self.index_no_emini_update >= self.index_tol_emini_update - 1 {
                    // Engine.cpp: if (j == 0) {...} else if (etot0_ < eMiniMarkov) {...}
                    if j == 0 || self.etot0 < self.e_mini_markov {
                        self.e_mini_markov = self.etot0;
                        self.x_mini_markov.copy_from_slice(&self.x);
                    }
                }
            }
            // the local search (lsEnd_)
            if !e_mini_not_changed {
                let mut temp = self.x_mini.clone();
                let e_temp = self.ls_energy(&mut temp)?;
                if e_temp < self.e_mini {
                    self.x_mini = temp;
                    self.e_mini = e_temp;
                    self.index_no_emini_update = 0;
                    self.add_trace();
                }
            }
            if self.index_no_emini_update >= self.index_tol_emini_update {
                let mut xm = self.x_mini_markov.clone();
                self.e_mini_markov = self.ls_energy(&mut xm)?;
                self.x_mini_markov = xm;
                self.index_no_emini_update = 0;
                self.index_tol_emini_update = i32::try_from(n).unwrap_or(i32::MAX);
                if self.e_mini_markov < self.e_mini {
                    self.x_mini.copy_from_slice(&self.x_mini_markov);
                    self.e_mini = self.e_mini_markov;
                    self.add_trace();
                    if let Some(stop) = self.check_stopping() {
                        return Ok(Some(stop));
                    }
                }
            }
            self.i += 1;
            return Ok(None);
        }
    }
}

/// `Utils::dMod`: `x - y * trunc(x / y)` (C's `fmod` sign convention), computed as GenSA does.
fn d_mod(x: f64, y: f64) -> f64 {
    let mut quotient = x / y;
    if quotient >= 0.0 {
        quotient = quotient.floor();
    } else {
        quotient = -(-quotient).floor();
    }
    x - y * quotient
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // the runs are reproducible bit for bit
mod tests {
    use super::*;
    use crate::rnum::CMath;

    #[test]
    fn ran2_draws_in_the_unit_interval() {
        // R's draws are checked through whole GenSA runs (the gensa parity cases)
        let mut r = Ran2::new(GENSA_SEED);
        let draws: Vec<f64> = (0..10_000).map(|_| r.next()).collect();
        assert!(draws.iter().all(|&u| u > 0.0 && u < 1.0));
        let mean = draws.iter().sum::<f64>() / draws.len() as f64;
        assert!((mean - 0.5).abs() < 0.01, "{mean}");
        // seed 0 is seed 1 (max(-idum, 1))
        let (mut a, mut b) = (Ran2::new(0), Ran2::new(1));
        assert_eq!(a.next(), b.next());
    }

    #[test]
    fn d_mod_wraps_like_fmod() {
        assert_eq!(d_mod(7.0, 3.0), 1.0);
        assert_eq!(d_mod(-7.0, 3.0), -1.0);
    }

    #[test]
    fn inputs_are_checked_in_gensa_order() {
        let f = |x: &[f64]| Ok(x[0]);
        let c = GenSaControl {
            maxit: 3,
            ..GenSaControl::default()
        };
        let run = |p: &[f64], l: &[f64], u: &[f64]| gensa(p, l, u, f, &c, GenSaHooks::default());
        assert!(matches!(
            run(&[1.0], &[2.0], &[1.0]),
            Err(Error::InconsistentBounds { .. })
        ));
        assert!(matches!(
            run(&[1.0], &[f64::NAN], &[1.0]),
            Err(Error::InconsistentBounds { .. })
        ));
        assert!(matches!(
            run(&[f64::NAN], &[0.0], &[1.0]),
            Err(Error::NonFiniteStart { .. })
        ));
        assert!(matches!(
            run(&[1.0, 2.0], &[0.0], &[1.0]),
            Err(Error::BoundsLengthMismatch { .. })
        ));
        assert!(matches!(
            run(&[1.0], &[0.0], &[f64::INFINITY]),
            Err(Error::InfiniteBound { .. })
        ));
    }

    #[test]
    fn maxit_one_evaluates_only_the_start() {
        let f = |x: &[f64]| Ok((x[0] - 0.3) * (x[0] - 0.3));
        let c = GenSaControl {
            maxit: 1,
            ..GenSaControl::default()
        };
        let r = gensa(&[1.0], &[-5.0], &[5.0], f, &c, GenSaHooks::default()).unwrap();
        assert_eq!(r.counts, 1);
        assert_eq!(r.par, vec![1.0]);
    }

    #[test]
    fn the_hook_can_cancel() {
        let f = |x: &[f64]| Ok((x[0] - 0.3) * (x[0] - 0.3));
        let c = GenSaControl {
            maxit: 1000,
            ..GenSaControl::default()
        };
        let mut seen = 0;
        let mut hook = |p: &GenSaProgress<'_>| {
            seen = p.iteration;
            if p.iteration == 3 {
                ControlFlow::Break(())
            } else {
                ControlFlow::Continue(())
            }
        };
        let hooks = GenSaHooks {
            clock: None,
            on_iteration: Some(&mut hook),
        };
        let r = gensa(&[1.0], &[-5.0], &[5.0], f, &c, hooks).unwrap();
        assert_eq!(r.stop, GenSaStop::Cancelled);
        assert_eq!(r.iterations, 3);
        assert_eq!(seen, 3);
    }

    #[test]
    fn a_clock_limits_the_time() {
        let f = |x: &[f64]| Ok(x[0] * x[0]);
        let c = GenSaControl {
            maxit: 100_000,
            max_time: Some(5.0),
            ..GenSaControl::default()
        };
        let mut t = 0.0;
        let mut clock = || {
            t += 0.01;
            t
        };
        let hooks = GenSaHooks {
            clock: Some(&mut clock),
            on_iteration: None,
        };
        let r = gensa(&[1.0], &[-5.0], &[5.0], f, &c, hooks).unwrap();
        assert_eq!(r.stop, GenSaStop::MaxTime);
    }

    #[test]
    fn a_stepped_run_is_gensa_bit_for_bit() {
        // a re-annealing schedule (tem.restart) and local searches within 400 steps
        let f = |x: &[f64]| Ok((x[0] - 0.3).powi(2) + (x[1] + 1.2).powi(2) + (3.0 * x[0]).c_sin());
        let c = GenSaControl {
            maxit: 400,
            temperature: 50.0,
            ..GenSaControl::default()
        };
        let (start, lower, upper) = ([1.0, 1.0], [-5.0, -4.0], [5.0, 3.0]);
        let mut seen = Vec::new();
        let mut hook = |p: &GenSaProgress<'_>| {
            seen.push(format!("{p:?}"));
            ControlFlow::Continue(())
        };
        let hooks = GenSaHooks {
            clock: None,
            on_iteration: Some(&mut hook),
        };
        let whole = gensa(&start, &lower, &upper, f, &c, hooks).unwrap();
        let mut run = GenSaRun::new(&start, &lower, &upper, f, &c, None).unwrap();
        let mut stepped = Vec::new();
        while run.step().unwrap().is_none() {
            stepped.push(format!("{:?}", run.progress()));
        }
        assert_eq!(stepped, seen);
        assert_eq!(run.result(), whole);
        assert_eq!(run.step(), Ok(Some(whole.stop)));

        // stopped between steps: the run a hook stopping at the same step gives
        let mut hook = |p: &GenSaProgress<'_>| {
            if p.iteration == 37 {
                ControlFlow::Break(())
            } else {
                ControlFlow::Continue(())
            }
        };
        let hooks = GenSaHooks {
            clock: None,
            on_iteration: Some(&mut hook),
        };
        let cancelled = gensa(&start, &lower, &upper, f, &c, hooks).unwrap();
        let mut run = GenSaRun::new(&start, &lower, &upper, f, &c, None).unwrap();
        while run.progress().iteration < 37 {
            assert_eq!(run.step(), Ok(None));
        }
        assert_eq!(run.stop(), None);
        assert_eq!(run.result(), cancelled);
        assert_eq!(cancelled.stop, GenSaStop::Cancelled);
    }
}
