//! `ELEFAN_SA_boot`: `elefanSaBoot`, with progress and early stopping through a JavaScript
//! callback, and `ElefanSaBootRun`, the same a step at a time for a Web Worker
//! (`parrotfish_core::elefan::{elefan_sa_boot_with, ElefanSaBootRun}`), with
//! `performance.now()` as the clock of each resample's time limit (wasm32 has none of its own).
//! Its summary is `bootSummary` (`elefan::boot`). The result has the keys of the Python API's
//! `fit_sa_boot`, in camelCase, with R's `bootRaw`.
//!
//! Each result is converted in one function (`boot_object`, `fit_object`, `progress_object`),
//! so a change of the core's types changes one place.

use js_sys::{Array, Object};
use parrotfish_core::elefan::{self, ElefanSaBoot, ElefanSaBootOptions, SaBootFit, SaBootProgress};
use parrotfish_core::rrandom;
use wasm_bindgen::prelude::*;

use crate::convert;
use crate::elefan::ga::random_bits;
use crate::elefan::params;
use crate::elefan::progress::{JsProgress, Stepped};
use crate::elefan::sa::{self, js_clock, read_sa_options};
use crate::lfq::LfqData;

#[wasm_bindgen]
extern "C" {
    /// `ElefanSaBootOptions` in TypeScript (`lib.rs`), checked when converted.
    #[wasm_bindgen(typescript_type = "ElefanSaBootOptions")]
    pub type ElefanSaBootOptionsArg;
}

/// The options of `elefanSaBoot`: TropFishR's arguments of `ELEFAN_SA_boot`, in camelCase
/// (`elefanSa`'s but `nbStopImprovement` and GenSA's `seed`, which `ELEFAN_SA_boot` does not
/// have), with the bootstrap's `seed`, `nresamp` and `progress`.
const KEYS: [&str; 14] = [
    "seasonalised",
    "initPar",
    "lowPar",
    "upPar",
    "nresamp",
    "saTime",
    "saTemp",
    "maxit",
    "ma",
    "addlSqrt",
    "agemax",
    "flaggingOut",
    "seed",
    "progress",
];

/// Bootstrapped growth parameters by simulated annealing: TropFishR's `ELEFAN_SA_boot(lfq,
/// ...)`, ported in `parrotfish_core::elefan::elefan_sa_boot_with`, without its parallel run.
///
/// For each resample `x` from 1 to `nresamp`: sets R's generator with `set.seed(seed + x)`,
/// resamples the data (`lfqResample`) and fits `elefanSa` to it. GenSA draws from its own
/// generator, which R's GenSA always seeds the same way, so `seed` reaches the resampling
/// only; with `maxit` and `saTime: null`, each resample's estimates are TropFishR's. The
/// summary `ELEFAN_SA_boot` also returns is `bootSummary` of this result, computed separately
/// so that a run stopped early keeps its fits.
///
/// `options` takes `elefanSa`'s options with their defaults (`initPar`, `saTime` 60 seconds
/// per resample, measured with `performance.now()`, `saTemp`, `maxit`, ...) but
/// `nbStopImprovement` and GenSA's `seed`, which `ELEFAN_SA_boot` does not have; `nresamp`
/// (default 200); and `seed`, the bootstrap's: resample `x` uses `set.seed(seed + x)`. Without
/// a `seed`, one is drawn from `crypto.getRandomValues` and reported as `baseSeed`.
/// `progress`, a function, is called after each temperature step of each resample's annealing
/// (but the one that ends it), with `{ kind: "iteration", resample, nresamp, iter, maxit,
/// temperature, evaluations, RnMax, par }`, and once per resample when it is done, with `{
/// kind: "resample", resample, nresamp, fit }`. Returning `false` (exactly) stops the run there
/// with the fits so far (`cancelled` is `true`; the resample whose annealing it stopped is
/// dropped, as its fit is not R's). An exception it throws stops the run and is rethrown.
///
/// Returns `{ bootRaw, seed, RnMax, seasonalised, baseSeed, cancelled, ncohort, evaluations,
/// iter, stop }` (TypeScript: `SaBoot`).
#[wasm_bindgen(js_name = elefanSaBoot, unchecked_return_type = "SaBoot")]
pub fn elefan_sa_boot(
    lfq: &LfqData,
    options: Option<ElefanSaBootOptionsArg>,
) -> Result<JsValue, JsValue> {
    let args = read_options(&options.map_or(JsValue::UNDEFINED, JsValue::from))?;
    let seed = match args.seed {
        Some(seed) => seed,
        None => rrandom::seed_from_random_bits(random_bits()?),
    };
    let fitted = fitted(&args.options);
    let mut progress = args.progress;
    let mut clock = js_clock();
    // The core calls the monitor no more once it has stopped the run.
    let mut monitor = |p: &SaBootProgress<'_>| progress.report(|| progress_object(p, fitted));
    let result = elefan::elefan_sa_boot_with(
        lfq.inner(),
        &args.options,
        seed,
        Some(&mut clock),
        &mut monitor,
    );
    let boot = progress.finish(result)?;
    Ok(boot_object(&boot))
}

/// `elefanSaBoot` a step at a time, for a Web Worker that returns to JavaScript's event loop
/// between steps to read a message, and so can stop the run and keep the resamples fitted so
/// far (`parrotfish_core::elefan::ElefanSaBootRun`).
///
/// `new ElefanSaBootRun(lfq, options)` takes `elefanSaBoot`'s options, without `progress`.
/// `step()` runs the next step and returns what `progress` would see after it
/// (`SaBootProgress`): a temperature step of the resample being fitted, or a resample's fit
/// once the step stopped its annealing; `undefined` once every resample is fitted. `done` says
/// whether they are. `finish()` returns the result (`SaBoot`): `elefanSaBoot`'s once `done`,
/// bit for bit (but for `saTime`, measured with `performance.now()`, which counts the time
/// between steps too); before that, the fits so far (`cancelled` is `true`), as when
/// `progress` returns `false` after the same step. The run takes no more steps after
/// `finish()` or an error.
#[wasm_bindgen(js_name = ElefanSaBootRun)]
pub struct SaBootRun {
    run: Stepped<elefan::ElefanSaBootRun<'static>>,
    fitted: usize,
}

const BOOT_RUN: &str = "ElefanSaBootRun";

#[wasm_bindgen(js_class = ElefanSaBootRun)]
impl SaBootRun {
    /// Sets the run up: the seed (drawn when none is given) and the options' checks. Each
    /// resample is set up at the step that starts it.
    #[wasm_bindgen(constructor)]
    pub fn new(
        lfq: &LfqData,
        options: Option<ElefanSaBootOptionsArg>,
    ) -> Result<SaBootRun, JsValue> {
        let args = read_options(&options.map_or(JsValue::UNDEFINED, JsValue::from))?;
        let seed = match args.seed {
            Some(seed) => seed,
            None => rrandom::seed_from_random_bits(random_bits()?),
        };
        let fitted = fitted(&args.options);
        let run = elefan::ElefanSaBootRun::new(
            lfq.inner(),
            &args.options,
            seed,
            Some(Box::new(js_clock())),
        )
        .map_err(|e| crate::error::core_error(&e))?;
        Ok(SaBootRun {
            run: Stepped::new(run, &args.progress, BOOT_RUN)?,
            fitted,
        })
    }

    /// Runs the next step; returns its progress, or `undefined` once every resample is fitted.
    #[wasm_bindgen(unchecked_return_type = "SaBootProgress | undefined")]
    pub fn step(&mut self) -> Result<JsValue, JsValue> {
        let fitted = self.fitted;
        self.run.with(BOOT_RUN, |run| {
            Ok(run
                .step()?
                .map_or(JsValue::UNDEFINED, |p| progress_object(&p, fitted)))
        })
    }

    /// Whether every resample is fitted, or the run has finished or failed.
    #[wasm_bindgen(getter)]
    pub fn done(&self) -> bool {
        self.run.get(BOOT_RUN).map_or(true, |run| run.done())
    }

    /// The resamples fitted so far.
    #[wasm_bindgen(getter)]
    pub fn fitted(&self) -> usize {
        self.run.get(BOOT_RUN).map_or(0, |run| run.fits().len())
    }

    /// The seed of the run (the one given, or the one drawn); resample `x` uses `seed + x`.
    #[wasm_bindgen(getter)]
    pub fn seed(&self) -> Result<i32, JsValue> {
        self.run.get(BOOT_RUN).map(|run| run.seed())
    }

    /// The fits so far (TypeScript: `SaBoot`); the run takes no more steps.
    #[wasm_bindgen(unchecked_return_type = "SaBoot")]
    pub fn finish(&mut self) -> Result<JsValue, JsValue> {
        Ok(boot_object(&self.run.take(BOOT_RUN)?.finish()))
    }
}

/// The parameters fitted: 5 when seasonalised, else 3.
fn fitted(options: &ElefanSaBootOptions) -> usize {
    if options.sa.seasonalised { 5 } else { 3 }
}

/// What `elefanSaBoot`'s options object holds.
struct Args {
    options: ElefanSaBootOptions,
    seed: Option<i32>,
    progress: JsProgress,
}

/// `elefanSaBoot`'s options, with TropFishR's defaults for those left out.
fn read_options(value: &JsValue) -> Result<Args, JsValue> {
    const WHAT: &str = "elefanSaBoot's options";
    let mut args = Args {
        options: ElefanSaBootOptions::default(),
        seed: None,
        progress: JsProgress::none(),
    };
    let Some(object) = convert::options(value, &KEYS, WHAT)? else {
        return Ok(args);
    };
    read_sa_options(&object, WHAT, &mut args.options.sa)?;
    let nresamp = convert::get(&object, "nresamp", WHAT)?;
    if !nresamp.is_undefined() {
        args.options.nresamp = convert::whole_number(&nresamp, "nresamp")?;
    }
    let seed = convert::get(&object, "seed", WHAT)?;
    if !(seed.is_undefined() || seed.is_null()) {
        args.seed = Some(convert::integer(&seed, "seed")?);
    }
    args.progress = JsProgress::read(&object, WHAT)?;
    Ok(args)
}

/// What `progress` gets (TypeScript: `SaBootProgress`): a temperature step of a resample, or a
/// resample's fit.
fn progress_object(p: &SaBootProgress<'_>, fitted: usize) -> JsValue {
    match p {
        SaBootProgress::Iteration {
            x,
            nresamp,
            progress,
        } => {
            let object = Object::new();
            convert::set(&object, "kind", &"iteration".into());
            convert::set(&object, "resample", &convert::number(*x));
            convert::set(&object, "nresamp", &convert::number(*nresamp));
            // then elefanSa's progress: iter, maxit, temperature, evaluations, RnMax, par
            Object::assign(&object, &sa::progress_object(progress, fitted));
            object.into()
        }
        SaBootProgress::Resample { nresamp, fit } => {
            let object = Object::new();
            convert::set(&object, "kind", &"resample".into());
            convert::set(&object, "resample", &convert::number(fit.x));
            convert::set(&object, "nresamp", &convert::number(*nresamp));
            convert::set(&object, "fit", &fit_object(fit).into());
            object.into()
        }
    }
}

/// One resample's fit (TypeScript: `SaBootFit`): a row of the result.
fn fit_object(fit: &SaBootFit) -> Object {
    let p = &fit.par;
    let object = params::growth_params_object(&[p.linf, p.k, p.t_anchor, p.c, p.ts]);
    convert::set(&object, "phiL", &JsValue::from_f64(fit.phi_l));
    convert::set(&object, "agemax", &JsValue::from_f64(fit.agemax));
    convert::set(&object, "seed", &JsValue::from(fit.seed));
    convert::set(&object, "RnMax", &JsValue::from_f64(fit.rn_max));
    convert::set(&object, "ncohort", &convert::number(fit.ncohort));
    convert::set(&object, "evaluations", &convert::number(fit.evaluations));
    convert::set(&object, "iter", &JsValue::from(fit.iterations));
    convert::set(&object, "stop", &sa::stop_name(fit.stop).into());
    object
}

/// The result of `elefanSaBoot` (TypeScript: `SaBoot`).
fn boot_object(boot: &ElefanSaBoot) -> JsValue {
    let fits = &boot.fits;
    let column = |f: &dyn Fn(&SaBootFit) -> f64| {
        let values: Vec<f64> = fits.iter().map(f).collect();
        convert::float64_array(&values)
    };
    let raw = Object::new();
    convert::set(&raw, "Linf", &column(&|f| f.par.linf));
    convert::set(&raw, "K", &column(&|f| f.par.k));
    convert::set(&raw, "tAnchor", &column(&|f| f.par.t_anchor));
    if boot.seasonalised {
        convert::set(&raw, "C", &column(&|f| f.par.c));
        convert::set(&raw, "ts", &column(&|f| f.par.ts));
    }
    convert::set(&raw, "phiL", &column(&|f| f.phi_l));
    convert::set(&raw, "agemax", &column(&|f| f.agemax));
    let object = Object::new();
    convert::set(&object, "bootRaw", &raw.into());
    convert::set(&object, "seed", &column(&|f| f64::from(f.seed)));
    convert::set(&object, "RnMax", &column(&|f| f.rn_max));
    convert::set(
        &object,
        "seasonalised",
        &JsValue::from_bool(boot.seasonalised),
    );
    convert::set(&object, "baseSeed", &JsValue::from(boot.seed));
    convert::set(&object, "cancelled", &JsValue::from_bool(boot.cancelled));
    // counts: exact as doubles (`convert::number`)
    #[allow(clippy::cast_precision_loss)]
    let whole = |n: usize| n as f64;
    convert::set(&object, "ncohort", &column(&|f| whole(f.ncohort)));
    convert::set(&object, "evaluations", &column(&|f| whole(f.evaluations)));
    convert::set(&object, "iter", &column(&|f| f64::from(f.iterations)));
    let stops: Array = fits
        .iter()
        .map(|f| JsValue::from(sa::stop_name(f.stop)))
        .collect();
    convert::set(&object, "stop", &stops.into());
    object.into()
}
