//! `ELEFAN_GA`: growth parameters by maximising ELEFAN's score with a genetic algorithm, with
//! progress and early stopping through a JavaScript callback, and a seed drawn with
//! `crypto.getRandomValues` when none is given. The result has the keys of the Python API's
//! `fit_ga`, in camelCase.

use std::ops::ControlFlow;

use js_sys::{Function, Object, Reflect, Uint32Array};
use parrotfish_core::elefan::{self, ElefanGa, ElefanGaOptions};
use parrotfish_core::ga::{GaGeneration, GaMonitor, GaStop};
use parrotfish_core::rrandom;
use wasm_bindgen::prelude::*;

use crate::convert;
use crate::elefan::fit_curves::read_fit_curves_options;
use crate::elefan::params;
use crate::elefan::progress::{JsProgress, Stepped};
use crate::elefan::restructure::read_restructure_options;
use crate::error::invalid_argument;
use crate::lfq::LfqData;

#[wasm_bindgen]
extern "C" {
    /// `ElefanGaOptions` in TypeScript (`lib.rs`), checked when converted.
    #[wasm_bindgen(typescript_type = "ElefanGaOptions")]
    pub type ElefanGaOptionsArg;
}

/// The options of `elefanGa`: TropFishR's arguments of `ELEFAN_GA`, in camelCase, and
/// `progress` (R's `monitor`, which can only watch).
pub(super) const KEYS: [&str; 15] = [
    "seasonalised",
    "lowPar",
    "upPar",
    "popSize",
    "maxiter",
    "run",
    "pmutation",
    "pcrossover",
    "elitism",
    "ma",
    "addlSqrt",
    "agemax",
    "flaggingOut",
    "seed",
    "progress",
];

/// Fits growth parameters with a genetic algorithm: TropFishR's `ELEFAN_GA(lfq, ...)`, ported
/// in `parrotfish_core::elefan::elefan_ga`, with `parallel = FALSE` and without plots.
///
/// `options` takes `ELEFAN_GA`'s arguments in camelCase, with its defaults: `seasonalised`,
/// `lowPar`, `upPar` (`{ Linf, K, tAnchor, C, ts }`, any of them), `popSize`, `maxiter`,
/// `run`, `pmutation`, `pcrossover`, `elitism`, `ma`, `addlSqrt`, `agemax`, `flaggingOut` and
/// `seed`; and `progress`. Without a `seed`, one is drawn from 32 bits of
/// `crypto.getRandomValues` (`parrotfish_core::rrandom::seed_from_random_bits`) and reported
/// in the result, so the run can be repeated. `progress`, a function, is called once per
/// generation with `{ iter, maxiter, bestFitness, meanFitness, run }`; returning `false`
/// (exactly) stops the run there, with the result `maxiter` set to that generation would give
/// (`stop` is `"cancelled"`). An exception it throws stops the run and is rethrown.
///
/// Returns `{ Linf, K, tAnchor, C, ts, phiL, RnMax, par, ncohort, agemax, seasonalised, seed,
/// lowPar, upPar, iter, stop, bestFitness, meanFitness, solution, population, fitness }`
/// (TypeScript: `GaFit`).
#[wasm_bindgen(js_name = elefanGa, unchecked_return_type = "GaFit")]
pub fn elefan_ga(lfq: &LfqData, options: Option<ElefanGaOptionsArg>) -> Result<JsValue, JsValue> {
    let args = read_options(&options.map_or(JsValue::UNDEFINED, JsValue::from))?;
    let seed = match args.seed {
        Some(seed) => seed,
        None => rrandom::seed_from_random_bits(random_bits()?),
    };
    let mut monitor = GaProgress(args.progress);
    let result = elefan::elefan_ga(lfq.inner(), &args.options, seed, &mut monitor);
    let fit = monitor.0.finish(result)?;
    Ok(ga_fit(&fit, seed))
}

/// Draws a seed as `elefanGa` does without one: 32 bits of `crypto.getRandomValues`, turned
/// into a whole number from 0 to 2^31 - 1 by `parrotfish_core::rrandom::seed_from_random_bits`.
/// For a caller that shows the seed before the fit's result (the web app's progress panel),
/// then passes it as `seed`, which gives the same fit as drawing it in `elefanGa` would.
#[wasm_bindgen(js_name = drawSeed)]
pub fn draw_seed() -> Result<i32, JsValue> {
    Ok(rrandom::seed_from_random_bits(random_bits()?))
}

/// `elefanGa` one generation at a time, for a Web Worker that returns to JavaScript's event
/// loop between generations to read a message, and so can stop the fit and keep its result
/// (`parrotfish_core::elefan::ElefanGaRun`).
///
/// `new ElefanGaRun(lfq, options)` takes `elefanGa`'s options, without `progress`. `step()`
/// runs the next generation and returns what `progress` would see (`GaProgress`), or
/// `undefined` once the fit has stopped; `done` says whether it has. `finish()` returns the
/// fit (`GaFit`): `elefanGa`'s once `done`, bit for bit; before that, the fit `maxiter` set to
/// the last generation would give, with `stop` `"cancelled"`, as when `progress` returns
/// `false` (with no generation run yet, it runs the first). The run takes no more steps after
/// `finish()` or an error.
#[wasm_bindgen(js_name = ElefanGaRun)]
pub struct GaRun {
    run: Stepped<elefan::ElefanGaRun>,
    seed: i32,
}

const GA_RUN: &str = "ElefanGaRun";

#[wasm_bindgen(js_class = ElefanGaRun)]
impl GaRun {
    /// Sets the fit up: `elefanGa`'s checks, `lfqRestructure`, the seed (drawn when none is
    /// given) and the first population.
    #[wasm_bindgen(constructor)]
    pub fn new(lfq: &LfqData, options: Option<ElefanGaOptionsArg>) -> Result<GaRun, JsValue> {
        let args = read_options(&options.map_or(JsValue::UNDEFINED, JsValue::from))?;
        let seed = match args.seed {
            Some(seed) => seed,
            None => rrandom::seed_from_random_bits(random_bits()?),
        };
        let run = elefan::ElefanGaRun::new(lfq.inner(), &args.options, seed)
            .map_err(|e| crate::error::core_error(&e))?;
        Ok(GaRun {
            run: Stepped::new(run, &args.progress, GA_RUN)?,
            seed,
        })
    }

    /// Runs the next generation; returns its progress, or `undefined` if the fit had stopped.
    #[wasm_bindgen(unchecked_return_type = "GaProgress | undefined")]
    pub fn step(&mut self) -> Result<JsValue, JsValue> {
        if self.run.get(GA_RUN)?.stop().is_some() {
            return Ok(JsValue::UNDEFINED);
        }
        self.run.with(GA_RUN, |run| {
            run.step()?;
            Ok(run
                .generation()
                .map_or(JsValue::UNDEFINED, |g| generation_object(&g).into()))
        })
    }

    /// Whether the fit has stopped (by `run`, `maxFitness` or `maxiter`), finished or failed.
    #[wasm_bindgen(getter)]
    pub fn done(&self) -> bool {
        self.run
            .get(GA_RUN)
            .map_or(true, |run| run.stop().is_some())
    }

    /// The seed of the run (the one given, or the one drawn).
    #[wasm_bindgen(getter)]
    pub fn seed(&self) -> i32 {
        self.seed
    }

    /// The fit so far (TypeScript: `GaFit`); the run takes no more steps.
    #[wasm_bindgen(unchecked_return_type = "GaFit")]
    pub fn finish(&mut self) -> Result<JsValue, JsValue> {
        let fit = self
            .run
            .take(GA_RUN)?
            .finish()
            .map_err(|e| crate::error::core_error(&e))?;
        Ok(ga_fit(&fit, self.seed))
    }
}

/// What `elefanGa`'s options object holds.
struct Args {
    options: ElefanGaOptions,
    seed: Option<i32>,
    progress: JsProgress,
}

/// `elefanGa`'s options, with TropFishR's defaults for those left out.
fn read_options(value: &JsValue) -> Result<Args, JsValue> {
    const WHAT: &str = "elefanGa's options";
    let mut args = Args {
        options: ElefanGaOptions::default(),
        seed: None,
        progress: JsProgress::none(),
    };
    let Some(object) = convert::options(value, &KEYS, WHAT)? else {
        return Ok(args);
    };
    args.seed = read_ga_options(&object, WHAT, &mut args.options)?;
    args.progress = JsProgress::read(&object, WHAT)?;
    Ok(args)
}

/// The options of `ELEFAN_GA` (`KEYS` but `progress`) in `object` into `o`, keeping its values
/// for those left out; returns the `seed`, if given. Also `elefanGaBoot`'s, which passes them
/// to `ELEFAN_GA` for each resample.
pub(super) fn read_ga_options(
    object: &Object,
    what: &str,
    o: &mut ElefanGaOptions,
) -> Result<Option<i32>, JsValue> {
    let restructure = read_restructure_options(object, what)?;
    (o.ma, o.addl_sqrt) = (restructure.ma, restructure.addl_sqrt);
    let fit = read_fit_curves_options(object, what)?;
    (o.agemax, o.flagging_out) = (fit.agemax, fit.flagging_out);

    let get = |key: &str| convert::get(object, key, what);
    let given = |key: &str| get(key).map(|v| (!v.is_undefined()).then_some(v));
    if let Some(v) = given("seasonalised")? {
        o.seasonalised = convert::boolean(&v, "seasonalised")?;
    }
    o.low_par = params::partial_growth_params(&get("lowPar")?, "lowPar")?;
    o.up_par = params::partial_growth_params(&get("upPar")?, "upPar")?;
    if let Some(v) = given("popSize")? {
        o.pop_size = convert::whole_number(&v, "popSize")?;
    }
    if let Some(v) = given("maxiter")? {
        o.maxiter = convert::whole_number(&v, "maxiter")?;
    }
    if let Some(v) = given("run")? {
        o.run = convert::whole_number(&v, "run")?;
    }
    if let Some(v) = given("pmutation")? {
        o.pmutation = convert::number_arg(&v, "pmutation")?;
    }
    if let Some(v) = given("pcrossover")? {
        o.pcrossover = convert::number_arg(&v, "pcrossover")?;
    }
    let elitism = get("elitism")?;
    if !(elitism.is_undefined() || elitism.is_null()) {
        o.elitism = Some(convert::whole_number(&elitism, "elitism")?);
    }
    let seed = get("seed")?;
    if seed.is_undefined() || seed.is_null() {
        Ok(None)
    } else {
        Ok(Some(convert::integer(&seed, "seed")?))
    }
}

/// 32 random bits from `crypto.getRandomValues`, for a seed.
pub(super) fn random_bits() -> Result<u32, JsValue> {
    let unavailable = || {
        invalid_argument(
            "no seed was given, and crypto.getRandomValues is not available to draw one",
        )
    };
    let crypto = Reflect::get(&js_sys::global(), &"crypto".into()).map_err(|_| unavailable())?;
    if !crypto.is_object() {
        return Err(unavailable());
    }
    let get_random_values: Function = Reflect::get(&crypto, &"getRandomValues".into())
        .ok()
        .and_then(|f| f.dyn_into().ok())
        .ok_or_else(unavailable)?;
    let bits = Uint32Array::new_with_length(1);
    get_random_values.call1(&crypto, &bits)?;
    Ok(bits.get_index(0))
}

/// The core's monitor, calling `progress`, if any, once per generation.
struct GaProgress(JsProgress);

impl GaMonitor for GaProgress {
    fn generation(&mut self, generation: &GaGeneration<'_>) -> ControlFlow<()> {
        self.0.report(|| generation_object(generation).into())
    }
}

/// `{ iter, maxiter, bestFitness, meanFitness, run }` (TypeScript: `GaProgress`).
pub(super) fn generation_object(g: &GaGeneration<'_>) -> Object {
    let object = Object::new();
    convert::set(&object, "iter", &convert::number(g.iter));
    convert::set(&object, "maxiter", &convert::number(g.maxiter));
    convert::set(&object, "bestFitness", &JsValue::from_f64(g.summary.max));
    convert::set(&object, "meanFitness", &JsValue::from_f64(g.summary.mean));
    convert::set(&object, "run", &convert::number(g.run));
    object
}

/// Why the run stopped, named after the option that stopped it (TypeScript: `GaStop`).
pub(super) fn stop_name(stop: GaStop) -> &'static str {
    match stop {
        GaStop::Run => "run",
        GaStop::MaxFitness => "maxFitness",
        GaStop::MaxIter => "maxiter",
        GaStop::Cancelled => "cancelled",
    }
}

/// The result (TypeScript: `GaFit`): the estimates flat, R's `par`, and the run.
fn ga_fit(fit: &ElefanGa, seed: i32) -> JsValue {
    let p = &fit.par;
    let estimates = [p.linf, p.k, p.t_anchor, p.c, p.ts];
    let object = params::growth_params_object(&estimates);
    convert::set(&object, "phiL", &JsValue::from_f64(fit.phi_l));
    convert::set(&object, "RnMax", &JsValue::from_f64(fit.rn_max));
    // R's par: C and ts only when seasonalised, then phiL
    let fitted = if fit.seasonalised { 5 } else { 3 };
    let par = params::growth_params_object(&estimates[..fitted]);
    convert::set(&par, "phiL", &JsValue::from_f64(fit.phi_l));
    convert::set(&object, "par", &par.into());
    convert::set(&object, "ncohort", &convert::number(fit.ncohort));
    convert::set(&object, "agemax", &JsValue::from_f64(fit.agemax));
    convert::set(
        &object,
        "seasonalised",
        &JsValue::from_bool(fit.seasonalised),
    );
    convert::set(&object, "seed", &JsValue::from(fit.seed.unwrap_or(seed)));
    let low_par = params::growth_params_object(&fit.lower);
    convert::set(&object, "lowPar", &low_par.into());
    let up_par = params::growth_params_object(&fit.upper);
    convert::set(&object, "upPar", &up_par.into());

    let ga = &fit.ga;
    convert::set(&object, "iter", &convert::number(ga.iter));
    convert::set(&object, "stop", &stop_name(ga.stop).into());
    let best: Vec<f64> = ga.summary.iter().map(|s| s.max).collect();
    let mean: Vec<f64> = ga.summary.iter().map(|s| s.mean).collect();
    convert::set(&object, "bestFitness", &convert::float64_array(&best));
    convert::set(&object, "meanFitness", &convert::float64_array(&mean));
    convert::set(&object, "solution", &convert::matrix(ga.solution.view()));
    convert::set(
        &object,
        "population",
        &convert::matrix(ga.population.view()),
    );
    convert::set(&object, "fitness", &convert::float64_array(&ga.fitness));
    object.into()
}
