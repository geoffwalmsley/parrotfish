//! The genetic algorithm of the R package GA (3.2.5): `ga(type = "real-valued")` with its
//! default operators, draw for draw.
//!
//! `ELEFAN_GA` fits its growth parameters with `GA::ga()`, and parrotfish matches it to R draw
//! for draw (#10, option C), so this module ports GA 3.2.5 (the version in the R reference
//! image) rather than writing a genetic algorithm of its own: `ga()`'s loop in R (`R/ga.R`),
//! its summary (`gaSummary`) and stopping rule (`garun`, `R/miscfun.R`), and the four default
//! real-valued operators, which run in C++ (`gaControl("useRcpp")` is `TRUE`; `src/genope.cpp`).
//! The operators draw through Rcpp's `runif()` and `sample()`, the loop through R's.
//!
//! | GA 3.2.5 | Rust |
//! | --- | --- |
//! | `ga(type = "real-valued", fitness, lower, upper, popSize, pcrossover, pmutation, elitism, maxiter, run, maxFitness, monitor)` | [`ga`], [`GaOptions`], [`GaMonitor`] |
//! | `gareal_Population_Rcpp` | [`population`] |
//! | `gareal_lsSelection_Rcpp` | [`ls_selection`] |
//! | `gareal_laCrossover_Rcpp` | [`la_crossover`] |
//! | `gareal_raMutation_Rcpp` | [`ra_mutation`] |
//! | `gaSummary` (its `max` and `mean`) | [`GaSummary`] |
//! | `garun` | `garun` |
//!
//! Not ported: the binary and permutation types, the other operators, `suggestions`,
//! `optim`, `keepBest`, `updatePop`, `postFitness`, a `pmutation` function, and R's
//! `parallel`. Fitness evaluation is in one place (`evaluate`), between the draws, so
//! [`ga_parallel`] evaluates each generation on rayon's thread pool (with the crate's
//! `parallel` feature, on native targets) with the same draws and results as [`ga`].
//! [`GaRun`] is the same loop a generation at a time, for a caller that stops between
//! generations (a Web Worker, #59); [`ga`] is a `GaRun` stepped to its end.
//!
//! The fitness is maximised. A missing value (R's `NA`) is NaN: an individual whose fitness is
//! NaN is evaluated (again) at the next generation, as in R.

use std::cmp::Ordering;
use std::ops::ControlFlow;

use ndarray::Array2;

use crate::error::{Error, GaSettingError, Result};
use crate::rnum;
use crate::rrandom::RRng;

/// `gaControl("eps")`: `sqrt(.Machine$double.eps)`, which is 2^-26 exactly.
pub const GA_EPS: f64 = 1.0 / 67_108_864.0;

/// The settings of [`ga`], with GA's defaults. `ELEFAN_GA` has its own defaults
/// ([`crate::elefan::ElefanGaOptions`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GaOptions {
    /// `popSize`: the number of individuals; default 50.
    pub pop_size: usize,
    /// `maxiter`: the most generations to run; default 100.
    pub maxiter: usize,
    /// `run`: stop when this many generations have the best fitness so far (within
    /// [`GA_EPS`]); GA's default is `maxiter`, 100.
    pub run: usize,
    /// `pcrossover`: the probability that a pair of parents mates; default 0.8.
    pub pcrossover: f64,
    /// `pmutation`: the probability that an individual mutates; default 0.1.
    pub pmutation: f64,
    /// `elitism`: how many of the best individuals survive each generation; `None` for GA's
    /// default, [`default_elitism`]`(pop_size)`.
    pub elitism: Option<usize>,
    /// `maxFitness`: stop once the best fitness reaches it; default infinity.
    pub max_fitness: f64,
}

impl Default for GaOptions {
    fn default() -> Self {
        Self {
            pop_size: 50,
            maxiter: 100,
            run: 100,
            pcrossover: 0.8,
            pmutation: 0.1,
            elitism: None,
            max_fitness: f64::INFINITY,
        }
    }
}

/// GA's default `elitism`, `base::max(1, round(popSize*0.05))`, with R's `round()`, which
/// takes halves to even: 2 for `popSize = 50` (`round(2.5)`), where `f64::round` would give 3.
#[must_use]
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss
)] // a rounded, non-negative double below 2^53
pub fn default_elitism(pop_size: usize) -> usize {
    1.max((pop_size as f64 * 0.05).round_ties_even() as usize)
}

impl GaOptions {
    /// The elitism `ga()` uses: the one given, or [`default_elitism`].
    #[must_use]
    pub fn elitism(&self) -> usize {
        self.elitism
            .unwrap_or_else(|| default_elitism(self.pop_size))
    }

    /// `ga()`'s checks of its settings, in R's order (`R/ga.R`, lines 49-64 and 97-98), then
    /// two of Rust's own.
    ///
    /// # Errors
    /// [`Error::InvalidGaSetting`]: `maxiter` below 1, `elitism` above `pop_size`, a
    /// probability outside \[0, 1\] (or NaN), bounds of different lengths; and, where R has no
    /// defined result, no individuals or no variables. R only warns for a population below 10;
    /// so does nothing here.
    pub fn check(&self, lower: &[f64], upper: &[f64]) -> Result<()> {
        let fail = |e| Err(Error::InvalidGaSetting(e));
        let elitism = self.elitism();
        if self.maxiter < 1 {
            return fail(GaSettingError::MaxIterBelowOne);
        }
        if elitism > self.pop_size {
            return fail(GaSettingError::ElitismAbovePopSize {
                elitism,
                pop_size: self.pop_size,
            });
        }
        // if(pcrossover < 0 | pcrossover > 1); R stops on NaN too (if (NA))
        if !(0.0..=1.0).contains(&self.pcrossover) {
            return fail(GaSettingError::CrossoverProbability(self.pcrossover));
        }
        if !(0.0..=1.0).contains(&self.pmutation) {
            return fail(GaSettingError::MutationProbability(self.pmutation));
        }
        if lower.len() != upper.len() {
            return fail(GaSettingError::BoundsLength {
                lower: lower.len(),
                upper: upper.len(),
            });
        }
        if self.pop_size == 0 {
            return fail(GaSettingError::EmptyPopulation);
        }
        if lower.is_empty() {
            return fail(GaSettingError::NoVariables);
        }
        Ok(())
    }
}

/// One generation's row of `fitnessSummary` (`gaSummary`): its best and mean fitness, over the
/// individuals whose fitness is not missing.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GaSummary {
    /// `max`: the best fitness.
    pub max: f64,
    /// `mean`: the mean fitness (R's `mean()`, [`rnum::mean`]).
    pub mean: f64,
}

/// Why [`ga`] stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GaStop {
    /// `run` generations had the best fitness so far.
    Run,
    /// The best fitness reached `maxFitness`.
    MaxFitness,
    /// `maxiter` generations ran.
    MaxIter,
    /// The monitor asked to stop ([`GaMonitor`]). The result is the one `maxiter` set to this
    /// generation would give.
    Cancelled,
}

/// A generation, as [`ga`] shows it to its monitor (R's `monitor(object)`): after its fitness is
/// evaluated, before the stopping rules.
#[derive(Debug, Clone, Copy)]
pub struct GaGeneration<'a> {
    /// The generation, from 1 (`object@iter`).
    pub iter: usize,
    /// `maxiter`.
    pub maxiter: usize,
    /// The best and mean fitness of this generation.
    pub summary: GaSummary,
    /// `object@run`: how many generations so far had the best fitness so far (within
    /// [`GA_EPS`]); 1 at the first generation. `ga()` stops when it reaches `run`.
    pub run: usize,
    /// The population, a row per individual.
    pub population: &'a [Vec<f64>],
    /// The fitness of each individual (NaN where missing).
    pub fitness: &'a [f64],
}

/// Watches [`ga`] generation by generation, and can stop it: the progress and cancellation of
/// a Web Worker or a Python callback. R's `monitor` argument, which can only watch.
///
/// Any `FnMut(&GaGeneration) -> ControlFlow<()>` is a monitor; [`NoMonitor`] is R's
/// `monitor = FALSE`.
pub trait GaMonitor {
    /// Called once per generation. Returning `ControlFlow::Break(())` stops the run after this
    /// generation ([`GaStop::Cancelled`]); the draws up to it are R's.
    fn generation(&mut self, generation: &GaGeneration<'_>) -> ControlFlow<()>;
}

impl<F> GaMonitor for F
where
    F: FnMut(&GaGeneration<'_>) -> ControlFlow<()>,
{
    fn generation(&mut self, generation: &GaGeneration<'_>) -> ControlFlow<()> {
        self(generation)
    }
}

/// A monitor that watches nothing and never stops the run: R's `monitor = FALSE`.
#[derive(Debug, Clone, Copy, Default)]
pub struct NoMonitor;

impl GaMonitor for NoMonitor {
    fn generation(&mut self, _: &GaGeneration<'_>) -> ControlFlow<()> {
        ControlFlow::Continue(())
    }
}

/// What [`ga`] returns: the slots of R's `ga` object that a fit uses.
#[derive(Debug, Clone, PartialEq)]
pub struct Ga {
    /// `iter`: the generations run.
    pub iter: usize,
    /// Why the run stopped.
    pub stop: GaStop,
    /// `fitnessValue`: the best fitness of the last generation.
    pub fitness_value: f64,
    /// `solution`: the individuals of the last generation with the best fitness, a row each.
    /// With more than one, rounded to multiples of [`GA_EPS`] and made unique, as R does.
    pub solution: Array2<f64>,
    /// `population`: the last generation, a row per individual.
    pub population: Array2<f64>,
    /// `fitness`: the last generation's fitness (NaN where missing).
    pub fitness: Vec<f64>,
    /// `summary`: the best and mean fitness of each generation.
    pub summary: Vec<GaSummary>,
}

/// `gareal_Population_Rcpp`: the first population, column by column, each column drawn with
/// `Rcpp::runif(popSize, lower[j], upper[j])`. A row per individual.
///
/// A column with `lower[j] == upper[j]` draws nothing (R's `runif(a, a)`), so fixing a
/// parameter shifts every later draw.
#[must_use]
pub fn population(rng: &mut RRng, pop_size: usize, lower: &[f64], upper: &[f64]) -> Vec<Vec<f64>> {
    let mut pop = vec![vec![f64::NAN; lower.len()]; pop_size];
    for j in 0..lower.len() {
        for row in &mut pop {
            row[j] = rng.runif(lower[j], upper[j]);
        }
    }
    pop
}

/// Rcpp's `min()`: the first value, replaced only by a strictly smaller one; `Inf` for no
/// values.
fn rcpp_min(x: &[f64]) -> f64 {
    match x.split_first() {
        Some((&first, rest)) => rest.iter().fold(first, |m, &v| if v < m { v } else { m }),
        None => f64::INFINITY,
    }
}

/// Rcpp's `max()`: the first value, replaced only by a strictly larger one; `-Inf` for no
/// values.
fn rcpp_max(x: &[f64]) -> f64 {
    match x.split_first() {
        Some((&first, rest)) => rest.iter().fold(first, |m, &v| if v > m { v } else { m }),
        None => f64::NEG_INFINITY,
    }
}

/// R's `max(x, na.rm = TRUE)` (`rmax` in `summary.c`): the first value, replaced only by a
/// strictly larger one; `-Inf` for no values.
fn r_max(x: &[f64]) -> f64 {
    let mut it = x.iter().copied().filter(|v| !v.is_nan());
    let first = it.next().unwrap_or(f64::NEG_INFINITY);
    it.fold(first, |s, v| if v > s { v } else { s })
}

/// `gareal_lsSelection_Rcpp`: fitness-proportional selection with linear scaling. The 0-based
/// indices of the `fitness.len()` individuals selected, with replacement, through Rcpp's
/// `sample(prob)`. Missing (NaN) fitness is left out of the scaling and selected with
/// probability `DBL_EPSILON` before normalising; with no fitness at all, every individual is
/// equally likely, as in Rcpp (whose `min()` of nothing is `Inf` and `mean()` NaN).
///
/// # Errors
/// From Rcpp's `sample()` ([`RRng::rcpp_sample_prob`]), when no probability is positive.
pub fn ls_selection(rng: &mut RRng, fitness: &[f64]) -> Result<Vec<usize>> {
    let eps = f64::EPSILON; // std::numeric_limits<double>::epsilon()
    let na_omit = |f: &[f64]| {
        f.iter()
            .copied()
            .filter(|x| !x.is_nan())
            .collect::<Vec<_>>()
    };
    let mut f = fitness.to_vec();
    let mut fo = na_omit(&f);
    let mut fmin = rcpp_min(&fo);
    if fmin < 0.0 {
        for x in &mut f {
            *x -= fmin;
        }
        fo = na_omit(&f);
        fmin = rcpp_min(&fo);
    }
    // Rcpp's mean(): two passes in long double, as R's mean()
    let fave = rnum::mean(&fo);
    let fmax = rcpp_max(&fo);
    let sfactor = 2.0; // scaling factor
    // transform f -> f' = a*f + b
    let (a, b) = if fmin > (sfactor * fave - fmax) / (sfactor - 1.0) {
        // ave(f) = ave(f'), 2*ave(f') = max(f')
        let delta = fmax - fave;
        (
            (sfactor - 1.0) * fave / delta,
            fave * (fmax - sfactor * fave) / delta,
        )
    } else {
        // ave(f) = ave(f'), min(f') = 0
        let delta = fave - fmin;
        (fave / delta, -fmin * fave / delta) // C++: -1.0*fmin*fave/delta, the same double
    };
    // prob = abs(a*f + b); NaN and infinite values become eps
    let mut prob: Vec<f64> = f.iter().map(|&x| (a * x + b).abs()).collect();
    for p in &mut prob {
        if p.is_nan() || p.is_infinite() {
            *p = eps;
        }
    }
    // Rcpp's sum(): left to right in double
    let s = prob.iter().fold(0.0, |acc, &x| acc + x);
    let prob: Vec<f64> = prob
        .iter()
        .map(|&x| {
            let x = x / s;
            let x = if 0.0 > x { 0.0 } else { x }; // pmax(0.0, .)
            if x > 1.0 { 1.0 } else { x } // pmin(., 1.0)
        })
        .collect();
    rng.rcpp_sample_prob(&prob, fitness.len())
}

/// `gareal_laCrossover_Rcpp`: local arithmetic crossover. `a = Rcpp::runif(n)`; the children
/// are `a*x + (1-a)*y` and `a*y + (1-a)*x`.
pub fn la_crossover(rng: &mut RRng, x: &[f64], y: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let a: Vec<f64> = (0..x.len()).map(|_| rng.runif(0.0, 1.0)).collect();
    let c1 = (0..x.len())
        .map(|k| a[k] * x[k] + (1.0 - a[k]) * y[k])
        .collect();
    let c2 = (0..x.len())
        .map(|k| a[k] * y[k] + (1.0 - a[k]) * x[k])
        .collect();
    (c1, c2)
}

/// `gareal_raMutation_Rcpp`: uniform random mutation. One variable, chosen by Rcpp's
/// `sample(0:(n-1), 1, TRUE)`, is drawn anew with `Rcpp::runif(1, lower[j], upper[j])`.
///
/// # Errors
/// [`Error::InvalidPopulationSize`] for an individual with no variables.
pub fn ra_mutation(
    rng: &mut RRng,
    parent: &[f64],
    lower: &[f64],
    upper: &[f64],
) -> Result<Vec<f64>> {
    let mut m = parent.to_vec();
    let j = rng.rcpp_sample_index(parent.len(), 1)?[0];
    m[j] = rng.runif(lower[j], upper[j]);
    Ok(m)
}

/// `garun(x)`: `sum(rev(x) >= (max(x, na.rm = TRUE) - gaControl("eps")))`, the number of
/// generations whose best fitness is within [`GA_EPS`] of the best so far. Not necessarily the
/// last ones in a row, though with elitism the best fitness never falls.
fn garun(best: &[f64]) -> usize {
    let m = r_max(best);
    best.iter().filter(|&&x| x >= m - GA_EPS).count()
}

/// R's `order(x, decreasing)` with `na.last = TRUE`: 0-based, stable for ties (R's radix
/// sort), NaN last.
fn order(x: &[f64], decreasing: bool) -> Vec<usize> {
    let mut ord: Vec<usize> = (0..x.len()).collect();
    ord.sort_by(|&i, &j| match (x[i].is_nan(), x[j].is_nan()) {
        (false, false) => {
            let o = x[i].partial_cmp(&x[j]).unwrap_or(Ordering::Equal);
            if decreasing { o.reverse() } else { o }
        }
        (false, true) => Ordering::Less,
        (true, false) => Ordering::Greater,
        (true, true) => Ordering::Equal,
    });
    ord
}

/// Rows compared as R's `duplicated()` and `unique()` compare them: exactly, with every NaN
/// equal to every other.
#[allow(clippy::float_cmp)] // R compares exactly
fn same_row(a: &[f64], b: &[f64]) -> bool {
    a.iter()
        .zip(b)
        .all(|(x, y)| x == y || (x.is_nan() && y.is_nan()))
}

/// The 0-based indices of the rows not duplicated by an earlier row: `which(!duplicated(x,
/// margin = 1))`.
fn not_duplicated(rows: &[Vec<f64>]) -> Vec<usize> {
    (0..rows.len())
        .filter(|&i| !rows[..i].iter().any(|r| same_row(r, &rows[i])))
        .collect()
}

/// Evaluates the fitness of every individual whose fitness is missing (NaN), in order: `for(i
/// in seq_len(popSize)) if(is.na(Fitness[i])) Fitness[i] <- fitness(Pop[i,])`. The only place
/// the fitness function is called; it draws nothing, so the evaluations can run in parallel
/// (#14) without changing the draws.
fn evaluate<F>(fitness: &F, pop: &[Vec<f64>], fit: &mut [f64]) -> Result<()>
where
    F: Fn(&[f64]) -> Result<f64>,
{
    for (f, individual) in fit.iter_mut().zip(pop) {
        if f.is_nan() {
            *f = fitness(individual)?;
        }
    }
    Ok(())
}

/// [`evaluate`] on rayon's thread pool ([`crate::par::map`]): every missing fitness is
/// evaluated, then stored in order, and the first error in the population's order is returned,
/// the one [`evaluate`] would stop at. The fitness values are the same doubles.
fn evaluate_parallel<F>(fitness: &F, pop: &[Vec<f64>], fit: &mut [f64]) -> Result<()>
where
    F: Fn(&[f64]) -> Result<f64> + Sync,
{
    let missing: Vec<usize> = (0..fit.len()).filter(|&i| fit[i].is_nan()).collect();
    let values = crate::par::map(&missing, |&i| fitness(&pop[i]));
    for (i, value) in missing.into_iter().zip(values) {
        fit[i] = value?;
    }
    Ok(())
}

fn to_array(rows: &[Vec<f64>], ncol: usize) -> Array2<f64> {
    Array2::from_shape_fn((rows.len(), ncol), |(i, j)| rows[i][j])
}

/// `GA::ga(type = "real-valued", fitness, lower = lower, upper = upper, ...)` (GA 3.2.5,
/// `R/ga.R`) with the default operators, drawing from `rng` as R draws from its generator.
///
/// `ga(..., seed = s)` is `rng = RRng::set_seed(s)`; `seed = NULL` continues the stream
/// `rng` is at, as `ELEFAN_GA_boot` does. The fitness function is maximised, and must not draw
/// from `rng`. `monitor` sees each generation and can stop the run.
///
/// The steps, with the lines of `R/ga.R`:
/// 1. `rnorm(10)` (181), only to name the summary's columns: 20 draws.
/// 2. The first population (217), [`population`].
/// 3. Each generation (221-373): evaluate the fitness where it is missing; the summary; the
///    monitor; stop on `run`, `maxFitness` or `maxiter`; sort by fitness (stable,
///    decreasing); selection ([`ls_selection`]); crossover of `floor(popSize/2)` pairs drawn by
///    `sample(1:(2*nmating))`, each with probability `pcrossover` ([`la_crossover`]); mutation
///    of each individual with probability `pmutation` ([`ra_mutation`]); elitism: the
///    `elitism` best distinct individuals of the sorted population, with their fitness, replace
///    the worst (missing fitness last).
/// 4. The solution (415-422): the individuals with the best fitness.
///
/// # Errors
/// [`GaOptions::check`]'s; the fitness function's, at the first individual that fails, as R
/// stops there; [`Error::NoFitness`] when a whole generation has missing fitness (R goes on
/// for at most one generation, then stops or returns no solution).
pub fn ga<F, M>(
    fitness: F,
    lower: &[f64],
    upper: &[f64],
    options: &GaOptions,
    rng: &mut RRng,
    monitor: &mut M,
) -> Result<Ga>
where
    F: Fn(&[f64]) -> Result<f64>,
    M: GaMonitor + ?Sized,
{
    ga_with(
        |pop, fit| evaluate(&fitness, pop, fit),
        lower,
        upper,
        options,
        rng,
        monitor,
    )
}

/// [`ga`], with each generation's fitness evaluated on rayon's thread pool: with the crate's
/// `parallel` feature on a native target. Otherwise (on wasm32, or without the feature) it is
/// [`ga`].
///
/// The draws happen between the evaluations and the fitness function draws nothing, so the
/// result is [`ga`]'s bit for bit; the first error, in the population's order, is the one
/// [`ga`] returns. The monitor is called on the calling thread.
///
/// # Errors
/// As [`ga`].
pub fn ga_parallel<F, M>(
    fitness: F,
    lower: &[f64],
    upper: &[f64],
    options: &GaOptions,
    rng: &mut RRng,
    monitor: &mut M,
) -> Result<Ga>
where
    F: Fn(&[f64]) -> Result<f64> + Sync,
    M: GaMonitor + ?Sized,
{
    ga_with(
        |pop, fit| evaluate_parallel(&fitness, pop, fit),
        lower,
        upper,
        options,
        rng,
        monitor,
    )
}

/// [`ga`]'s loop, with `evaluate(pop, fit)` filling in the missing fitness of a generation: a
/// [`GaRun`] stepped to its end.
fn ga_with<E, M>(
    mut evaluate: E,
    lower: &[f64],
    upper: &[f64],
    options: &GaOptions,
    rng: &mut RRng,
    monitor: &mut M,
) -> Result<Ga>
where
    E: FnMut(&[Vec<f64>], &mut [f64]) -> Result<()>,
    M: GaMonitor + ?Sized,
{
    let mut run = GaRun::new(lower, upper, options, rng)?;
    while run.step_with(&mut evaluate, rng, monitor)?.is_none() {}
    Ok(run.result().expect("a generation was evaluated"))
}

/// [`ga`] one generation at a time, so a caller can stop between generations without a
/// monitor: a Web Worker returns to JavaScript's event loop between them to read a message
/// (#59). Stepped to its end, a run is [`ga`]'s bit for bit (which is a `GaRun` stepped to its
/// end); stopped after generation `k`, it is the run `maxiter = k` gives, the result of
/// [`GaStop::Cancelled`].
///
/// The population, its fitness, the summary and the stopping state are carried between steps;
/// the generator is the caller's, passed to each step, so the caller must pass the same one,
/// untouched, to every step. A generation is bred from the last one (selection, crossover,
/// mutation, elitism: `R/ga.R`, lines 322-371) at the start of the next step, not at the end
/// of its own, so a run stopped between steps has drawn what `maxiter` set to its last
/// generation would.
#[derive(Debug, Clone)]
pub struct GaRun {
    options: GaOptions,
    lower: Vec<f64>,
    upper: Vec<f64>,
    /// The population: the first, drawn by [`GaRun::new`], then the last generation.
    pop: Vec<Vec<f64>>,
    /// Its fitness (NaN where missing).
    fit: Vec<f64>,
    summary: Vec<GaSummary>,
    /// `fitnessSummary[, "max"]`, for `garun`.
    best: Vec<f64>,
    /// `object@run`.
    run: usize,
    /// `object@iter`: the generations evaluated.
    iter: usize,
    /// Why the run stopped, once a stopping rule (or the monitor) stopped it.
    stop: Option<GaStop>,
}

impl GaRun {
    /// Checks the settings ([`GaOptions::check`]), then draws what `ga()` draws before its
    /// first generation (`R/ga.R`, lines 181 and 217): `rnorm(10)`, 20 draws, to name the
    /// summary's columns, and the first population ([`population`]).
    ///
    /// # Errors
    /// [`GaOptions::check`]'s.
    pub fn new(lower: &[f64], upper: &[f64], options: &GaOptions, rng: &mut RRng) -> Result<Self> {
        options.check(lower, upper)?;
        // colnames(fitnessSummary) <- names(gaSummary(rnorm(10))): 10 normals, 20 draws
        rng.skip_norm_rand(10);
        let pop = population(rng, options.pop_size, lower, upper);
        Ok(Self {
            options: *options,
            lower: lower.to_vec(),
            upper: upper.to_vec(),
            fit: vec![f64::NAN; options.pop_size], // Fitness <- rep(NA, popSize)
            pop,
            summary: Vec::new(),
            best: Vec::new(),
            run: 1, // object@run starts at 1
            iter: 0,
            stop: None,
        })
    }

    /// Runs the next generation, as [`ga`] runs it, with the fitness evaluated in order:
    /// breeds it from the last one (none before the first), evaluates its fitness where
    /// missing, adds it to the summary, shows it to `monitor` and checks the stopping rules.
    /// Returns why the run stopped, once it has; a step after that does nothing and returns
    /// the same.
    ///
    /// # Errors
    /// As [`ga`]: the fitness function's, and [`Error::NoFitness`]. The run cannot go on after
    /// an error.
    pub fn step<F, M>(
        &mut self,
        fitness: F,
        rng: &mut RRng,
        monitor: &mut M,
    ) -> Result<Option<GaStop>>
    where
        F: Fn(&[f64]) -> Result<f64>,
        M: GaMonitor + ?Sized,
    {
        self.step_with(|pop, fit| evaluate(&fitness, pop, fit), rng, monitor)
    }

    /// [`GaRun::step`], with the fitness evaluated as [`ga_parallel`] evaluates it.
    ///
    /// # Errors
    /// As [`GaRun::step`].
    pub fn step_parallel<F, M>(
        &mut self,
        fitness: F,
        rng: &mut RRng,
        monitor: &mut M,
    ) -> Result<Option<GaStop>>
    where
        F: Fn(&[f64]) -> Result<f64> + Sync,
        M: GaMonitor + ?Sized,
    {
        self.step_with(
            |pop, fit| evaluate_parallel(&fitness, pop, fit),
            rng,
            monitor,
        )
    }

    /// One generation of `ga()`'s loop (`R/ga.R`, lines 221-373), with `evaluate`.
    fn step_with<E, M>(
        &mut self,
        mut evaluate: E,
        rng: &mut RRng,
        monitor: &mut M,
    ) -> Result<Option<GaStop>>
    where
        E: FnMut(&[Vec<f64>], &mut [f64]) -> Result<()>,
        M: GaMonitor + ?Sized,
    {
        if self.stop.is_some() {
            return Ok(self.stop);
        }
        if self.iter > 0 {
            self.breed(rng)?;
        }
        self.iter += 1;
        let iter = self.iter;
        evaluate(&self.pop, &mut self.fit)?;

        // fitnessSummary[iter,] <- gaSummary(object@fitness): over na.exclude(fitness)
        let present: Vec<f64> = self.fit.iter().copied().filter(|f| !f.is_nan()).collect();
        if present.is_empty() {
            return Err(Error::NoFitness { iter });
        }
        let s = GaSummary {
            max: r_max(&present), // fivenum(x)[5]
            mean: rnum::mean(&present),
        };
        self.summary.push(s);
        self.best.push(s.max);
        if iter > 1 {
            self.run = garun(&self.best);
        }

        let flow = monitor.generation(&GaGeneration {
            iter,
            maxiter: self.options.maxiter,
            summary: s,
            run: self.run,
            population: &self.pop,
            fitness: &self.fit,
        });

        // check stopping criteria
        self.stop = if self.run >= self.options.run {
            Some(GaStop::Run)
        } else if s.max >= self.options.max_fitness {
            Some(GaStop::MaxFitness)
        } else if iter == self.options.maxiter {
            Some(GaStop::MaxIter)
        } else if flow.is_break() {
            Some(GaStop::Cancelled)
        } else {
            None
        };
        Ok(self.stop)
    }

    /// The next generation from the last (`R/ga.R`, lines 322-371): selection, crossover,
    /// mutation and elitism. The draws `ga()` makes after a generation that does not stop it.
    fn breed(&mut self, rng: &mut RRng) -> Result<()> {
        let options = &self.options;
        let (pop_size, nvars) = (options.pop_size, self.lower.len());
        let elitism = options.elitism();
        let (lower, upper) = (&self.lower, &self.upper);
        let (pop, fit) = (&mut self.pop, &mut self.fit);

        // ord <- order(Fitness, decreasing = TRUE)
        let ord = order(fit, true);
        let pop_sorted: Vec<Vec<f64>> = ord.iter().map(|&i| pop[i].clone()).collect();
        let fit_sorted: Vec<f64> = ord.iter().map(|&i| fit[i]).collect();

        // selection: the selected individuals keep their fitness
        let sel = ls_selection(rng, fit)?;
        *pop = sel.iter().map(|&i| pop[i].clone()).collect();
        *fit = sel.iter().map(|&i| fit[i]).collect();

        // crossover: mating <- matrix(sample(1:(2*nmating), size = (2*nmating)), ncol = 2)
        if options.pcrossover > 0.0 {
            let nmating = pop_size / 2;
            // sample(c(1, 0), size = 0) draws nothing
            let mating = if nmating > 0 {
                rng.sample_int(2 * nmating as u64, 2 * nmating, false)?
            } else {
                Vec::new()
            };
            // the operator reads object@population, updated only after the loop
            let parents = pop.clone();
            for i in 0..nmating {
                if options.pcrossover > rng.runif(0.0, 1.0) {
                    // mating[i,]: 1-based, column-major
                    let (p1, p2) = (index(mating[i]) - 1, index(mating[i + nmating]) - 1);
                    let (c1, c2) = la_crossover(rng, &parents[p1], &parents[p2]);
                    pop[p1] = c1;
                    pop[p2] = c2;
                    fit[p1] = f64::NAN;
                    fit[p2] = f64::NAN;
                }
            }
        }

        // mutation
        if options.pmutation > 0.0 {
            let parents = pop.clone();
            for i in 0..pop_size {
                if options.pmutation > rng.runif(0.0, 1.0) {
                    pop[i] = ra_mutation(rng, &parents[i], lower, upper)?;
                    fit[i] = f64::NAN;
                }
            }
        }

        // elitism: ord <- order(object@fitness, na.last = TRUE);
        // u <- which(!duplicated(PopSorted, margin = 1))
        if elitism > 0 {
            let ord = order(fit, false);
            let u = not_duplicated(&pop_sorted);
            for e in 0..elitism {
                if let Some(&ue) = u.get(e) {
                    pop[ord[e]] = pop_sorted[ue].clone();
                    fit[ord[e]] = fit_sorted[ue];
                } else {
                    // fewer distinct individuals than elitism: PopSorted[NA,] is a row of NA
                    pop[ord[e]] = vec![f64::NAN; nvars];
                    fit[ord[e]] = f64::NAN;
                }
            }
        }
        Ok(())
    }

    /// The generations evaluated so far (`object@iter`).
    #[must_use]
    pub fn iter(&self) -> usize {
        self.iter
    }

    /// Why the run stopped, once a stopping rule (or a monitor) has stopped it.
    #[must_use]
    pub fn stop(&self) -> Option<GaStop> {
        self.stop
    }

    /// The last generation evaluated, as a monitor sees it; `None` before the first step.
    #[must_use]
    pub fn generation(&self) -> Option<GaGeneration<'_>> {
        Some(GaGeneration {
            iter: self.iter,
            maxiter: self.options.maxiter,
            summary: *self.summary.last()?,
            run: self.run,
            population: &self.pop,
            fitness: &self.fit,
        })
    }

    /// The result so far (`R/ga.R`, lines 375-422): [`ga`]'s once the run has stopped; before
    /// that, [`GaStop::Cancelled`], the result `maxiter` set to the last generation would
    /// give. `None` before the first step, with no generation evaluated.
    #[must_use]
    pub fn result(&self) -> Option<Ga> {
        if self.iter == 0 {
            return None;
        }
        let (pop, fit) = (&self.pop, &self.fit);
        let nvars = self.lower.len();
        // object@fitnessValue <- max(object@fitness, na.rm = TRUE)
        let fitness_value = r_max(fit);
        #[allow(clippy::float_cmp)] // which(object@fitness == object@fitnessValue)
        let mut solution: Vec<Vec<f64>> = (0..pop.len())
            .filter(|&i| fit[i] == fitness_value)
            .map(|i| pop[i].clone())
            .collect();
        if solution.len() > 1 {
            // unique(round(solution/eps)*eps, margin = 1); R's round() takes halves to even
            let rounded: Vec<Vec<f64>> = solution
                .iter()
                .map(|row| {
                    row.iter()
                        .map(|x| (x / GA_EPS).round_ties_even() * GA_EPS)
                        .collect()
                })
                .collect();
            solution = not_duplicated(&rounded)
                .into_iter()
                .map(|i| rounded[i].clone())
                .collect();
        }

        Some(Ga {
            iter: self.iter,
            stop: self.stop.unwrap_or(GaStop::Cancelled),
            fitness_value,
            solution: to_array(&solution, nvars),
            population: to_array(pop, nvars),
            fitness: fit.clone(),
            summary: self.summary.clone(),
        })
    }
}

/// An index R drew (at most `2 * nmating`).
fn index(i: u64) -> usize {
    usize::try_from(i).unwrap_or(usize::MAX)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::float_cmp)]

    use super::*;

    fn sphere(x: &[f64]) -> Result<f64> {
        Ok(-x.iter().map(|v| (v - 0.5) * (v - 0.5)).sum::<f64>())
    }

    #[test]
    fn default_elitism_rounds_halves_to_even() {
        // max(1, round(popSize * 0.05))
        assert_eq!(default_elitism(10), 1); // round(0.5) = 0
        assert_eq!(default_elitism(30), 2); // round(1.5) = 2
        assert_eq!(default_elitism(50), 2); // round(2.5) = 2, not 3
        assert_eq!(default_elitism(60), 3);
        assert_eq!(default_elitism(70), 4); // round(3.5) = 4
        assert_eq!(default_elitism(90), 4); // round(4.5) = 4, not 5
        assert_eq!(default_elitism(100), 5);
        assert_eq!(default_elitism(1), 1);
        assert_eq!(default_elitism(0), 1);
    }

    #[test]
    fn checks_settings_in_r_order() {
        let check = |o: GaOptions| o.check(&[0.0], &[1.0]);
        let err = |e| Err(Error::InvalidGaSetting(e));
        let o = GaOptions::default();
        assert_eq!(check(o), Ok(()));
        assert_eq!(
            check(GaOptions {
                maxiter: 0,
                elitism: Some(99),
                ..o
            }),
            err(GaSettingError::MaxIterBelowOne)
        );
        assert_eq!(
            check(GaOptions {
                pop_size: 10,
                elitism: Some(11),
                pcrossover: 2.0,
                ..o
            }),
            err(GaSettingError::ElitismAbovePopSize {
                elitism: 11,
                pop_size: 10
            })
        );
        assert_eq!(
            check(GaOptions { pop_size: 0, ..o }),
            err(GaSettingError::ElitismAbovePopSize {
                elitism: 1,
                pop_size: 0
            })
        );
        assert!(matches!(
            check(GaOptions {
                pcrossover: f64::NAN,
                ..o
            }),
            Err(Error::InvalidGaSetting(
                GaSettingError::CrossoverProbability(_)
            ))
        ));
        assert!(matches!(
            check(GaOptions {
                pmutation: -0.1,
                ..o
            }),
            Err(Error::InvalidGaSetting(
                GaSettingError::MutationProbability(_)
            ))
        ));
        assert_eq!(
            o.check(&[0.0, 1.0], &[1.0]),
            err(GaSettingError::BoundsLength { lower: 2, upper: 1 })
        );
        assert_eq!(
            check(GaOptions {
                pop_size: 0,
                elitism: Some(0),
                ..o
            }),
            err(GaSettingError::EmptyPopulation)
        );
        assert_eq!(o.check(&[], &[]), err(GaSettingError::NoVariables));
    }

    #[test]
    fn garun_counts_generations_at_the_best() {
        assert_eq!(garun(&[0.1]), 1);
        assert_eq!(garun(&[0.1, 0.2, 0.2, 0.2]), 3);
        // within eps of the best counts, wherever it is
        assert_eq!(garun(&[0.2, 0.1, 0.2 - GA_EPS / 2.0, 0.2]), 3);
        assert_eq!(garun(&[0.1, 0.2, 0.3]), 1);
    }

    #[test]
    fn order_is_stable_with_nan_last() {
        let x = [0.2, f64::NAN, 0.5, 0.2, 0.5];
        assert_eq!(order(&x, true), [2, 4, 0, 3, 1]);
        assert_eq!(order(&x, false), [0, 3, 2, 4, 1]);
    }

    #[test]
    fn duplicated_rows_compare_exactly() {
        let rows = vec![
            vec![1.0, 2.0],
            vec![1.0, 2.0 + f64::EPSILON * 2.0],
            vec![1.0, 2.0],
            vec![f64::NAN, 0.0],
            vec![f64::NAN, -0.0],
        ];
        assert_eq!(not_duplicated(&rows), [0, 1, 3]);
    }

    #[test]
    fn stops_on_run_maxiter_and_max_fitness() {
        let lower = [0.0, 0.0];
        let upper = [1.0, 1.0];
        let o = GaOptions {
            pop_size: 20,
            maxiter: 30,
            run: 5,
            ..GaOptions::default()
        };
        let mut rng = RRng::set_seed(1).unwrap();
        let g = ga(sphere, &lower, &upper, &o, &mut rng, &mut NoMonitor).unwrap();
        assert_eq!(g.summary.len(), g.iter);
        match g.stop {
            GaStop::Run => {
                assert!(garun(&g.summary.iter().map(|s| s.max).collect::<Vec<_>>()) >= 5)
            }
            GaStop::MaxIter => assert_eq!(g.iter, 30),
            other => panic!("stopped by {other:?}"),
        }
        // with elitism, the best fitness never falls
        assert!(g.summary.windows(2).all(|w| w[1].max >= w[0].max));
        assert_eq!(g.fitness_value, g.summary.last().unwrap().max);

        let mut rng = RRng::set_seed(1).unwrap();
        let g = ga(
            sphere,
            &lower,
            &upper,
            &GaOptions {
                maxiter: 3,
                run: 50,
                ..o
            },
            &mut rng,
            &mut NoMonitor,
        )
        .unwrap();
        assert_eq!((g.iter, g.stop), (3, GaStop::MaxIter));

        // run = 1 stops at the first generation, as object@run starts at 1
        let mut rng = RRng::set_seed(1).unwrap();
        let g = ga(
            sphere,
            &lower,
            &upper,
            &GaOptions { run: 1, ..o },
            &mut rng,
            &mut NoMonitor,
        )
        .unwrap();
        assert_eq!((g.iter, g.stop), (1, GaStop::Run));

        let mut rng = RRng::set_seed(1).unwrap();
        let g = ga(
            sphere,
            &lower,
            &upper,
            &GaOptions {
                max_fitness: -1.0,
                ..o
            },
            &mut rng,
            &mut NoMonitor,
        )
        .unwrap();
        assert_eq!((g.iter, g.stop), (1, GaStop::MaxFitness));
    }

    #[test]
    fn cancelling_gives_the_result_of_a_shorter_run() {
        let lower = [0.0, 0.0, 0.0];
        let upper = [1.0, 2.0, 3.0];
        let o = GaOptions {
            pop_size: 30,
            maxiter: 40,
            run: 40,
            ..GaOptions::default()
        };
        let mut seen = Vec::new();
        let mut monitor = |g: &GaGeneration<'_>| {
            seen.push((g.iter, g.summary));
            if g.iter == 7 {
                ControlFlow::Break(())
            } else {
                ControlFlow::Continue(())
            }
        };
        let mut rng = RRng::set_seed(11).unwrap();
        let cancelled = ga(sphere, &lower, &upper, &o, &mut rng, &mut monitor).unwrap();
        assert_eq!((cancelled.iter, cancelled.stop), (7, GaStop::Cancelled));
        assert_eq!(seen.len(), 7);
        assert!(
            seen.iter()
                .zip(&cancelled.summary)
                .all(|((_, a), b)| a == b)
        );

        let mut rng7 = RRng::set_seed(11).unwrap();
        let short = ga(
            sphere,
            &lower,
            &upper,
            &GaOptions { maxiter: 7, ..o },
            &mut rng7,
            &mut NoMonitor,
        )
        .unwrap();
        assert_eq!(short.stop, GaStop::MaxIter);
        assert_eq!(
            (short.population, short.solution, short.summary),
            (cancelled.population, cancelled.solution, cancelled.summary)
        );
        assert_eq!(rng.state(), rng7.state());
    }

    #[test]
    fn the_fitness_error_stops_the_run() {
        let failing = |x: &[f64]| {
            if x[0] > 0.9 {
                Err(Error::MissingLinf)
            } else {
                Ok(x[0])
            }
        };
        let mut rng = RRng::set_seed(3).unwrap();
        let r = ga(
            failing,
            &[0.0],
            &[1.0],
            &GaOptions::default(),
            &mut rng,
            &mut NoMonitor,
        );
        assert_eq!(r, Err(Error::MissingLinf));
    }

    #[test]
    fn a_generation_without_fitness_stops_the_run() {
        let mut rng = RRng::set_seed(3).unwrap();
        let r = ga(
            |_: &[f64]| Ok(f64::NAN),
            &[0.0],
            &[1.0],
            &GaOptions::default(),
            &mut rng,
            &mut NoMonitor,
        );
        assert_eq!(r, Err(Error::NoFitness { iter: 1 }));
    }

    #[test]
    fn missing_fitness_is_evaluated_again_and_sorted_last() {
        // NaN for x below 0.3: those individuals are re-evaluated every generation, never win
        let calls = std::cell::Cell::new(0);
        let f = |x: &[f64]| {
            calls.set(calls.get() + 1);
            Ok(if x[0] < 0.3 { f64::NAN } else { x[0] })
        };
        let mut rng = RRng::set_seed(5).unwrap();
        let o = GaOptions {
            pop_size: 20,
            maxiter: 5,
            run: 5,
            ..GaOptions::default()
        };
        let g = ga(f, &[0.0], &[1.0], &o, &mut rng, &mut NoMonitor).unwrap();
        assert!(g.fitness_value >= 0.3);
        assert!(calls.get() > 20);
        assert!(
            g.summary
                .iter()
                .all(|s| s.max.is_finite() && s.mean.is_finite())
        );
    }

    #[test]
    fn a_fixed_variable_draws_nothing() {
        // runif(a, a) returns a without drawing: the second column takes no draws
        let mut fixed = RRng::set_seed(9).unwrap();
        let pop = population(&mut fixed, 4, &[0.0, 0.5], &[1.0, 0.5]);
        let mut one = RRng::set_seed(9).unwrap();
        let col = population(&mut one, 4, &[0.0], &[1.0]);
        assert!(
            pop.iter()
                .zip(&col)
                .all(|(p, c)| p[0] == c[0] && p[1] == 0.5)
        );
        assert_eq!(fixed.state(), one.state());
    }

    /// The generations a monitor sees, as text (Debug prints every double exactly).
    fn watch(generations: &mut Vec<String>) -> impl FnMut(&GaGeneration<'_>) -> ControlFlow<()> {
        move |g| {
            generations.push(format!(
                "{:?} {:?} {:?}",
                g.summary, g.population, g.fitness
            ));
            ControlFlow::Continue(())
        }
    }

    #[test]
    fn ga_parallel_is_ga_bit_for_bit() {
        // with the parallel feature, ga_parallel evaluates on rayon's pool; without, as ga
        let options = GaOptions {
            pop_size: 60,
            maxiter: 40,
            run: 40,
            ..GaOptions::default()
        };
        let (lower, upper) = ([0.0, -1.0, 0.25], [1.0, 2.0, 0.25]);
        let (mut seen_a, mut seen_b) = (Vec::new(), Vec::new());
        let mut rng_a = RRng::set_seed(1414).unwrap();
        let a = ga(
            sphere,
            &lower,
            &upper,
            &options,
            &mut rng_a,
            &mut watch(&mut seen_a),
        )
        .unwrap();
        let mut rng_b = RRng::set_seed(1414).unwrap();
        let b = ga_parallel(
            sphere,
            &lower,
            &upper,
            &options,
            &mut rng_b,
            &mut watch(&mut seen_b),
        )
        .unwrap();
        assert_eq!(format!("{a:?}"), format!("{b:?}"));
        assert_eq!(seen_a, seen_b);
        assert_eq!(rng_a.state(), rng_b.state());
    }

    #[test]
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    fn ga_parallel_fails_at_ga_s_first_error() {
        // individuals with x > 0.8 fail, each with its own error: both stop at the first in
        // the population's order, in the same generation
        let fitness = |x: &[f64]| {
            if x[0] > 0.8 {
                Err(Error::InvalidMovingAverage((x[0] * 1e6) as usize))
            } else {
                sphere(x)
            }
        };
        let options = GaOptions {
            pop_size: 30,
            ..GaOptions::default()
        };
        let mut rng_a = RRng::set_seed(3).unwrap();
        let a = ga(
            fitness,
            &[0.0],
            &[1.0],
            &options,
            &mut rng_a,
            &mut NoMonitor,
        );
        let mut rng_b = RRng::set_seed(3).unwrap();
        let b = ga_parallel(
            fitness,
            &[0.0],
            &[1.0],
            &options,
            &mut rng_b,
            &mut NoMonitor,
        );
        assert!(matches!(a, Err(Error::InvalidMovingAverage(_))), "{a:?}");
        assert_eq!(format!("{a:?}"), format!("{b:?}"));
        assert_eq!(rng_a.state(), rng_b.state());
    }

    #[test]
    fn a_stepped_run_is_ga_bit_for_bit() {
        let options = GaOptions {
            pop_size: 30,
            maxiter: 25,
            run: 25,
            ..GaOptions::default()
        };
        let (lower, upper) = ([0.0, -1.0, 0.25], [1.0, 2.0, 0.25]);
        let (mut seen_a, mut seen_b) = (Vec::new(), Vec::new());
        let mut rng_a = RRng::set_seed(59).unwrap();
        let a = ga(
            sphere,
            &lower,
            &upper,
            &options,
            &mut rng_a,
            &mut watch(&mut seen_a),
        )
        .unwrap();
        let mut rng_b = RRng::set_seed(59).unwrap();
        let mut run = GaRun::new(&lower, &upper, &options, &mut rng_b).unwrap();
        assert!(run.generation().is_none() && run.result().is_none());
        let mut monitor = watch(&mut seen_b);
        let stop = loop {
            if let Some(stop) = run.step(sphere, &mut rng_b, &mut monitor).unwrap() {
                break stop;
            }
            assert_eq!(run.generation().unwrap().iter, run.iter());
        };
        drop(monitor);
        assert_eq!((stop, run.stop()), (a.stop, Some(a.stop)));
        let b = run.result().unwrap();
        assert_eq!(format!("{a:?}"), format!("{b:?}"));
        assert_eq!(seen_a, seen_b);
        assert_eq!(rng_a.state(), rng_b.state());
        // a step after the end does nothing
        assert_eq!(
            run.step(sphere, &mut rng_b, &mut NoMonitor),
            Ok(Some(a.stop))
        );
        assert_eq!(rng_a.state(), rng_b.state());
    }

    #[test]
    fn a_run_stopped_between_steps_is_a_shorter_run() {
        let options = GaOptions {
            pop_size: 30,
            maxiter: 40,
            run: 40,
            ..GaOptions::default()
        };
        let (lower, upper) = ([0.0, 0.0], [1.0, 2.0]);
        let mut rng = RRng::set_seed(7).unwrap();
        let mut run = GaRun::new(&lower, &upper, &options, &mut rng).unwrap();
        for _ in 0..6 {
            assert_eq!(
                run.step_parallel(sphere, &mut rng, &mut NoMonitor),
                Ok(None)
            );
        }
        let stopped = run.result().unwrap();
        assert_eq!((stopped.iter, stopped.stop), (6, GaStop::Cancelled));

        let mut rng6 = RRng::set_seed(7).unwrap();
        let short = ga(
            sphere,
            &lower,
            &upper,
            &GaOptions {
                maxiter: 6,
                ..options
            },
            &mut rng6,
            &mut NoMonitor,
        )
        .unwrap();
        assert_eq!(short.stop, GaStop::MaxIter);
        assert_eq!(
            Ga {
                stop: GaStop::Cancelled,
                ..short
            },
            stopped
        );
        assert_eq!(rng.state(), rng6.state());
    }
}
