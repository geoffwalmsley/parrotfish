//! `ELEFAN_SA`: growth parameters by simulated annealing (GenSA), with progress after each
//! temperature step through a JavaScript callback, which can stop the run, and
//! `performance.now()` as the clock of the time limit (wasm32 has none of its own). The
//! result has the keys of the Python API's `fit_sa`, in camelCase.

use std::ops::ControlFlow;

use js_sys::{Function, Object, Reflect};
use parrotfish_core::elefan::{
    self, ElefanSa, ElefanSaOptions, SaHooks, SaParams, SaProgress, SaStop,
};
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
    /// `ElefanSaOptions` in TypeScript (`lib.rs`), checked when converted.
    #[wasm_bindgen(typescript_type = "ElefanSaOptions")]
    pub type ElefanSaOptionsArg;
}

/// The options of `elefanSa`: TropFishR's arguments of `ELEFAN_SA`, in camelCase, the seed of
/// GenSA's generator, and `progress` (R's `verbose`).
const KEYS: [&str; 14] = [
    "seasonalised",
    "initPar",
    "lowPar",
    "upPar",
    "saTime",
    "maxit",
    "nbStopImprovement",
    "saTemp",
    "ma",
    "addlSqrt",
    "agemax",
    "flaggingOut",
    "seed",
    "progress",
];

/// Fits growth parameters by simulated annealing: TropFishR's `ELEFAN_SA(lfq, ...)`, ported in
/// `parrotfish_core::elefan::elefan_sa` with GenSA's own generator, without plots.
///
/// `options` takes `ELEFAN_SA`'s arguments in camelCase, with its defaults: `seasonalised`,
/// `initPar` (R's default `{ Linf: 50, K: 0.5, tAnchor: 0.5, C: 0, ts: 0 }` when left out;
/// `null`, R's `NULL`, starts each parameter at its own default), `lowPar`, `upPar`, `saTime`
/// (seconds, default 60, measured with `performance.now()`; `null` for no limit), `maxit`,
/// `nbStopImprovement`, `saTemp`, `ma`, `addlSqrt`, `agemax`, `flaggingOut`; `seed`, GenSA's
/// (default 100377, the seed R's GenSA always uses, so the default run is R's); and
/// `progress`, a function called after each temperature step with `{ iter, maxit,
/// temperature, evaluations, RnMax, par }`. Returning `false` (exactly) stops the run there,
/// with the best fit so far (`stop` is `"cancelled"`). An exception it throws stops the run
/// and is rethrown.
///
/// Returns `{ Linf, K, tAnchor, C, ts, phiL, RnMax, par, ncohort, agemax, seasonalised, seed,
/// iter, stop, scoreTrace }` (TypeScript: `SaFit`).
#[wasm_bindgen(js_name = elefanSa, unchecked_return_type = "SaFit")]
pub fn elefan_sa(lfq: &LfqData, options: Option<ElefanSaOptionsArg>) -> Result<JsValue, JsValue> {
    let (options, mut progress) = read_options(&options.map_or(JsValue::UNDEFINED, JsValue::from))?;
    let fitted = if options.seasonalised { 5 } else { 3 };
    let mut clock = js_clock();
    let mut on_iteration = |s: &SaProgress| -> ControlFlow<()> {
        progress.report(|| progress_object(s, fitted).into())
    };
    let hooks = SaHooks {
        clock: Some(&mut clock),
        on_iteration: Some(&mut on_iteration),
    };
    let result = elefan::elefan_sa_with(lfq.inner(), &options, hooks);
    let fit = progress.finish(result)?;
    Ok(sa_fit(&fit))
}

/// `elefanSa` one temperature step at a time, for a Web Worker that returns to JavaScript's
/// event loop between steps to read a message, and so can stop the fit and keep its result
/// (`parrotfish_core::elefan::ElefanSaRun`).
///
/// `new ElefanSaRun(lfq, options)` takes `elefanSa`'s options, without `progress`, and scores
/// the starting point. `step()` runs the next temperature step and returns what `progress`
/// would see (`SaProgress`), or `undefined` when the step stopped the fit (as `progress` is
/// not called then) or it had stopped; `done` says whether it has. `finish()` returns the fit
/// (`SaFit`): `elefanSa`'s once `done`, bit for bit (but for `saTime`, measured with
/// `performance.now()`, which counts the time between steps too); before that, the best fit
/// so far, with `stop` `"cancelled"`, as when `progress` returns `false`. The run takes no more
/// steps after `finish()` or an error.
#[wasm_bindgen(js_name = ElefanSaRun)]
pub struct SaRun {
    run: Stepped<elefan::ElefanSaRun<'static>>,
    fitted: usize,
}

const SA_RUN: &str = "ElefanSaRun";

#[wasm_bindgen(js_class = ElefanSaRun)]
impl SaRun {
    /// Sets the fit up: `lfqRestructure`, GenSA's checks, and the starting point's score.
    #[wasm_bindgen(constructor)]
    pub fn new(lfq: &LfqData, options: Option<ElefanSaOptionsArg>) -> Result<SaRun, JsValue> {
        let (options, progress) = read_options(&options.map_or(JsValue::UNDEFINED, JsValue::from))?;
        let fitted = if options.seasonalised { 5 } else { 3 };
        let run = elefan::ElefanSaRun::new(lfq.inner(), &options, Some(Box::new(js_clock())))
            .map_err(|e| crate::error::core_error(&e))?;
        Ok(SaRun {
            run: Stepped::new(run, &progress, SA_RUN)?,
            fitted,
        })
    }

    /// Runs the next temperature step; returns its progress, or `undefined` if the step
    /// stopped the fit or it had stopped.
    #[wasm_bindgen(unchecked_return_type = "SaProgress | undefined")]
    pub fn step(&mut self) -> Result<JsValue, JsValue> {
        let fitted = self.fitted;
        self.run.with(SA_RUN, |run| {
            Ok(match run.step()? {
                Some(_) => JsValue::UNDEFINED,
                None => progress_object(&run.progress(), fitted).into(),
            })
        })
    }

    /// Whether the fit has stopped (by `maxit`, `saTime`, `nbStopImprovement` or GenSA's
    /// limit on evaluations), finished or failed.
    #[wasm_bindgen(getter)]
    pub fn done(&self) -> bool {
        self.run
            .get(SA_RUN)
            .map_or(true, |run| run.stop().is_some())
    }

    /// The fit so far (TypeScript: `SaFit`); the run takes no more steps.
    #[wasm_bindgen(unchecked_return_type = "SaFit")]
    pub fn finish(&mut self) -> Result<JsValue, JsValue> {
        let fit = self
            .run
            .take(SA_RUN)?
            .finish()
            .map_err(|e| crate::error::core_error(&e))?;
        Ok(sa_fit(&fit))
    }
}

/// The clock of `SA_time`, in seconds: `performance.now()`, which browsers, workers and Node.js
/// have, or `Date.now()` where there is no `performance`.
pub(super) fn js_clock() -> impl FnMut() -> f64 {
    let performance = Reflect::get(&js_sys::global(), &"performance".into())
        .ok()
        .filter(JsValue::is_object);
    let now = performance.and_then(|p| {
        let now: Function = Reflect::get(&p, &"now".into()).ok()?.dyn_into().ok()?;
        Some((p, now))
    });
    // Milliseconds to seconds: a unit conversion, not arithmetic of the method.
    move || match &now {
        Some((p, now)) => {
            now.call0(p)
                .ok()
                .and_then(|t| t.as_f64())
                .unwrap_or(f64::NAN)
                / 1000.0
        }
        None => js_sys::Date::now() / 1000.0,
    }
}

/// `elefanSa`'s options, with TropFishR's defaults for those left out.
fn read_options(value: &JsValue) -> Result<(ElefanSaOptions, JsProgress), JsValue> {
    const WHAT: &str = "elefanSa's options";
    let mut o = ElefanSaOptions::default();
    let Some(object) = convert::options(value, &KEYS, WHAT)? else {
        return Ok((o, JsProgress::none()));
    };
    read_sa_options(&object, WHAT, &mut o)?;
    let present = |key: &str| {
        convert::get(&object, key, WHAT).map(|v| (!(v.is_undefined() || v.is_null())).then_some(v))
    };
    if let Some(v) = present("nbStopImprovement")? {
        o.nb_stop_improvement = Some(convert::integer(&v, "nbStopImprovement")?);
    }
    if let Some(v) = present("seed")? {
        o.seed = u32_number(&v, "seed")?;
    }
    Ok((o, JsProgress::read(&object, WHAT)?))
}

/// The options of `ELEFAN_SA` in `object` into `o`, keeping its values for those left out:
/// `KEYS` but `nbStopImprovement`, `seed` (GenSA's) and `progress`. Also `elefanSaBoot`'s,
/// which passes them to `ELEFAN_SA` for each resample (`ELEFAN_SA_boot` has no
/// `nb.stop.improvement`, and its `seed` is the bootstrap's).
pub(super) fn read_sa_options(
    object: &Object,
    what: &str,
    o: &mut ElefanSaOptions,
) -> Result<(), JsValue> {
    let restructure = read_restructure_options(object, what)?;
    (o.ma, o.addl_sqrt) = (restructure.ma, restructure.addl_sqrt);
    let fit = read_fit_curves_options(object, what)?;
    (o.agemax, o.flagging_out) = (fit.agemax, fit.flagging_out);

    let get = |key: &str| convert::get(object, key, what);
    // given: not undefined; present: not undefined or null (R's NULL or NA, the default)
    let given = |key: &str| get(key).map(|v| (!v.is_undefined()).then_some(v));
    let present = |key: &str| get(key).map(|v| (!(v.is_undefined() || v.is_null())).then_some(v));
    if let Some(v) = given("seasonalised")? {
        o.seasonalised = convert::boolean(&v, "seasonalised")?;
    }
    // initPar: left out, R's default list; null, R's NULL
    let init_par = get("initPar")?;
    if !init_par.is_undefined() {
        o.init_par = sa_params(&init_par, "initPar")?;
    }
    o.low_par = sa_params(&get("lowPar")?, "lowPar")?;
    o.up_par = sa_params(&get("upPar")?, "upPar")?;
    // saTime: left out, 60 seconds; null, R's NULL (no limit)
    let sa_time = get("saTime")?;
    if !sa_time.is_undefined() {
        o.sa_time = convert::optional_number(&sa_time, "saTime")?;
    }
    if let Some(v) = present("maxit")? {
        o.maxit = Some(u32_number(&v, "maxit")?);
    }
    if let Some(v) = given("saTemp")? {
        o.sa_temp = convert::number_arg(&v, "saTemp")?;
    }
    Ok(())
}

/// A whole number from 0 to 2^32 - 1.
fn u32_number(value: &JsValue, what: &str) -> Result<u32, JsValue> {
    value
        .as_f64()
        .and_then(convert::to_whole_number)
        .and_then(|n| u32::try_from(n).ok())
        .ok_or_else(|| {
            invalid_argument(&format!(
                "{what} must be a whole number from 0 to 4294967295"
            ))
        })
}

/// `initPar`, `lowPar` or `upPar`: any of `{ Linf, K, tAnchor, C, ts }`, or `null` (R's
/// `NULL`): those left out take `ELEFAN_SA`'s defaults.
fn sa_params(value: &JsValue, what: &str) -> Result<SaParams, JsValue> {
    let p = params::partial_growth_params(value, what)?;
    Ok(SaParams {
        linf: p.linf,
        k: p.k,
        t_anchor: p.t_anchor,
        c: p.c,
        ts: p.ts,
    })
}

/// `{ iter, maxit, temperature, evaluations, RnMax, par }` (TypeScript: `SaProgress`); `par`
/// has the parameters fitted.
pub(super) fn progress_object(s: &SaProgress, fitted: usize) -> Object {
    let object = Object::new();
    convert::set(&object, "iter", &JsValue::from(s.iteration));
    convert::set(&object, "maxit", &JsValue::from(s.maxit));
    convert::set(&object, "temperature", &JsValue::from_f64(s.temperature));
    // Exact: fewer evaluations than 2^53
    #[allow(clippy::cast_precision_loss)]
    let evaluations = s.evaluations as f64;
    convert::set(&object, "evaluations", &JsValue::from_f64(evaluations));
    convert::set(&object, "RnMax", &JsValue::from_f64(s.rn_max));
    let p = &s.par;
    let par = params::growth_params_object(&[p.linf, p.k, p.t_anchor, p.c, p.ts][..fitted]);
    convert::set(&object, "par", &par.into());
    object
}

/// Why the run stopped, named after the option that stopped it (TypeScript: `SaStop`).
pub(super) fn stop_name(stop: SaStop) -> &'static str {
    match stop {
        SaStop::MaxIterations => "maxit",
        SaStop::MaxTime => "saTime",
        SaStop::NoImprovement => "nbStopImprovement",
        SaStop::MaxCalls => "maxCall",
        SaStop::Cancelled => "cancelled",
    }
}

/// The result (TypeScript: `SaFit`): the estimates flat, R's `par`, and the run.
fn sa_fit(fit: &ElefanSa) -> JsValue {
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
    convert::set(&object, "seed", &JsValue::from(fit.seed));
    convert::set(&object, "iter", &JsValue::from(fit.iterations));
    convert::set(&object, "stop", &stop_name(fit.stop).into());
    convert::set(
        &object,
        "scoreTrace",
        &convert::float64_array(&fit.score_trace),
    );
    object.into()
}
