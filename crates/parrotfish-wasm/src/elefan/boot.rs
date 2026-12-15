//! `ELEFAN_GA_boot` and its summary `bootSummary`: `elefanGaBoot`, with progress and early
//! stopping through a JavaScript callback, `ElefanGaBootRun`, the same a step at a time for a
//! Web Worker, and `bootSummary` (`parrotfish_core::elefan::{elefan_ga_boot, ElefanGaBootRun,
//! boot_summary}`). The results have the keys of the Python API's `fit_ga_boot` and
//! `boot_summary`, in camelCase, with R's `bootRaw`, `maxDen`, `CI` and `multiCI`.
//!
//! Each result is converted in one function (`boot_object`, `fit_object`, `progress_object`,
//! `summary_object`), so a change of the core's types changes one place.

use std::ops::ControlFlow;

use js_sys::{Array, Object};
use ndarray::{Array2, ShapeBuilder};
use parrotfish_core::elefan::{
    self, BootFit, BootProgress, BootSummary, BootSummaryOptions, ElefanGaBoot,
    ElefanGaBootOptions, GrowthParams,
};
use parrotfish_core::rrandom;
use wasm_bindgen::prelude::*;

use crate::boot::{BootObjectArg, BootRaw, pair, read_ci, same_length};
use crate::convert;
use crate::elefan::ga::{self, random_bits, read_ga_options};
use crate::elefan::params;
use crate::elefan::progress::{JsProgress, Stepped};
use crate::error::invalid_argument;
use crate::lfq::LfqData;

#[wasm_bindgen]
extern "C" {
    /// `ElefanGaBootOptions` in TypeScript (`lib.rs`), checked when converted.
    #[wasm_bindgen(typescript_type = "ElefanGaBootOptions")]
    pub type ElefanGaBootOptionsArg;

    /// `BootSummaryOptions` in TypeScript.
    #[wasm_bindgen(typescript_type = "BootSummaryOptions")]
    pub type BootSummaryOptionsArg;
}

/// The options of `elefanGaBoot`: `elefanGa`'s, and TropFishR's `nresamp` and `bin_size`.
const KEYS: [&str; 17] = [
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
    "nresamp",
    "binSize",
];

/// Bootstrapped growth parameters by a genetic algorithm: TropFishR's `ELEFAN_GA_boot(lfq,
/// ...)`, ported in `parrotfish_core::elefan::elefan_ga_boot`, without its parallel run.
///
/// For each resample `x` from 1 to `nresamp`: sets R's generator with `set.seed(seed + x)`,
/// resamples the data (`lfqResample`), re-bins it with `binSize` if given, and fits `elefanGa`
/// to it, continuing the same stream of random numbers; with the same data, settings and seed,
/// each resample's estimates are TropFishR's. The summary `ELEFAN_GA_boot` also returns is
/// `bootSummary` of this result, computed separately so that a run stopped early keeps its
/// fits.
///
/// `options` takes `elefanGa`'s options with `ELEFAN_GA_boot`'s defaults (`popSize` 60,
/// `maxiter` 50, `run` 10, `pmutation` 0.2), `nresamp` (default 200) and `binSize` (`null`
/// or `NaN`, R's `NA`, does not re-bin). Without a `seed`, one is drawn from
/// `crypto.getRandomValues` and reported as `baseSeed`. `progress`, a function, is called once
/// per generation of each resample's genetic algorithm, with `{ kind: "generation", resample,
/// nresamp, iter, maxiter, bestFitness, meanFitness, run }`, and once per resample when it is
/// done, with `{ kind: "resample", resample, nresamp, fit }`. Returning `false` (exactly) stops
/// the run there with the fits so far (`cancelled` is `true`; the fit of a resample whose
/// genetic algorithm had not stopped by its own rules is dropped, as it is not R's). An
/// exception it throws stops the run and is rethrown.
///
/// Returns `{ bootRaw, seed, RnMax, seasonalised, baseSeed, cancelled, ncohort, iter, stop }`
/// (TypeScript: `GaBoot`).
#[wasm_bindgen(js_name = elefanGaBoot, unchecked_return_type = "GaBoot")]
pub fn elefan_ga_boot(
    lfq: &LfqData,
    options: Option<ElefanGaBootOptionsArg>,
) -> Result<JsValue, JsValue> {
    let args = read_options(&options.map_or(JsValue::UNDEFINED, JsValue::from))?;
    let seed = match args.seed {
        Some(seed) => seed,
        None => rrandom::seed_from_random_bits(random_bits()?),
    };
    let mut progress = args.progress;
    // Once the callback has stopped the run, it stays stopped: a stop at the generation that
    // ends a resample's genetic algorithm is seen again when the resample is done.
    let mut stopped = false;
    let mut monitor = |p: &BootProgress<'_>| {
        if stopped {
            return ControlFlow::Break(());
        }
        let flow = progress.report(|| progress_object(p));
        stopped = flow.is_break();
        flow
    };
    let result = elefan::elefan_ga_boot(lfq.inner(), &args.options, seed, &mut monitor);
    let boot = progress.finish(result)?;
    Ok(boot_object(&boot))
}

/// `elefanGaBoot` a step at a time, for a Web Worker that returns to JavaScript's event loop
/// between steps to read a message, and so can stop the run and keep the resamples fitted so
/// far (`parrotfish_core::elefan::ElefanGaBootRun`).
///
/// `new ElefanGaBootRun(lfq, options)` takes `elefanGaBoot`'s options, without `progress`.
/// `step()` runs the next step and returns what `progress` would see after it
/// (`GaBootProgress`): a generation of the resample being fitted, or a resample's fit once its
/// genetic algorithm has stopped; `undefined` once every resample is fitted. `done` says
/// whether they are. `finish()` returns the result (`GaBoot`): `elefanGaBoot`'s once `done`,
/// bit for bit; before that, the fits so far (`cancelled` is `true`), as when `progress`
/// returns `false` after the same step. The run takes no more steps after `finish()` or an
/// error.
#[wasm_bindgen(js_name = ElefanGaBootRun)]
pub struct GaBootRun {
    run: Stepped<elefan::ElefanGaBootRun>,
}

const BOOT_RUN: &str = "ElefanGaBootRun";

#[wasm_bindgen(js_class = ElefanGaBootRun)]
impl GaBootRun {
    /// Sets the run up: the seed (drawn when none is given) and the options' checks. Each
    /// resample is set up at the step that starts it.
    #[wasm_bindgen(constructor)]
    pub fn new(
        lfq: &LfqData,
        options: Option<ElefanGaBootOptionsArg>,
    ) -> Result<GaBootRun, JsValue> {
        let args = read_options(&options.map_or(JsValue::UNDEFINED, JsValue::from))?;
        let seed = match args.seed {
            Some(seed) => seed,
            None => rrandom::seed_from_random_bits(random_bits()?),
        };
        let run = elefan::ElefanGaBootRun::new(lfq.inner(), &args.options, seed)
            .map_err(|e| crate::error::core_error(&e))?;
        Ok(GaBootRun {
            run: Stepped::new(run, &args.progress, BOOT_RUN)?,
        })
    }

    /// Runs the next step; returns its progress, or `undefined` once every resample is fitted.
    #[wasm_bindgen(unchecked_return_type = "GaBootProgress | undefined")]
    pub fn step(&mut self) -> Result<JsValue, JsValue> {
        self.run.with(BOOT_RUN, |run| {
            Ok(run
                .step()?
                .map_or(JsValue::UNDEFINED, |p| progress_object(&p)))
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

    /// The fits so far (TypeScript: `GaBoot`); the run takes no more steps.
    #[wasm_bindgen(unchecked_return_type = "GaBoot")]
    pub fn finish(&mut self) -> Result<JsValue, JsValue> {
        let boot = self
            .run
            .take(BOOT_RUN)?
            .finish()
            .map_err(|e| crate::error::core_error(&e))?;
        Ok(boot_object(&boot))
    }
}

/// What `elefanGaBoot`'s options object holds.
struct Args {
    options: ElefanGaBootOptions,
    seed: Option<i32>,
    progress: JsProgress,
}

/// `elefanGaBoot`'s options, with TropFishR's defaults for those left out.
fn read_options(value: &JsValue) -> Result<Args, JsValue> {
    const WHAT: &str = "elefanGaBoot's options";
    let mut args = Args {
        options: ElefanGaBootOptions::default(),
        seed: None,
        progress: JsProgress::none(),
    };
    let Some(object) = convert::options(value, &KEYS, WHAT)? else {
        return Ok(args);
    };
    args.seed = read_ga_options(&object, WHAT, &mut args.options.ga)?;
    let nresamp = convert::get(&object, "nresamp", WHAT)?;
    if !nresamp.is_undefined() {
        args.options.nresamp = convert::whole_number(&nresamp, "nresamp")?;
    }
    args.options.bin_size =
        convert::optional_number(&convert::get(&object, "binSize", WHAT)?, "binSize")?;
    args.progress = JsProgress::read(&object, WHAT)?;
    Ok(args)
}

/// What `progress` gets (TypeScript: `GaBootProgress`): a generation of a resample, or a
/// resample's fit.
fn progress_object(p: &BootProgress<'_>) -> JsValue {
    match p {
        BootProgress::Generation {
            x,
            nresamp,
            generation,
        } => {
            let object = ga::generation_object(generation);
            convert::set(&object, "kind", &"generation".into());
            convert::set(&object, "resample", &convert::number(*x));
            convert::set(&object, "nresamp", &convert::number(*nresamp));
            object.into()
        }
        BootProgress::Resample { nresamp, fit } => {
            let object = Object::new();
            convert::set(&object, "kind", &"resample".into());
            convert::set(&object, "resample", &convert::number(fit.x));
            convert::set(&object, "nresamp", &convert::number(*nresamp));
            convert::set(&object, "fit", &fit_object(fit).into());
            object.into()
        }
    }
}

/// One resample's fit (TypeScript: `BootFit`): a row of the result.
fn fit_object(fit: &BootFit) -> Object {
    let p = &fit.par;
    let object = params::growth_params_object(&[p.linf, p.k, p.t_anchor, p.c, p.ts]);
    convert::set(&object, "phiL", &JsValue::from_f64(fit.phi_l));
    convert::set(&object, "agemax", &JsValue::from_f64(fit.agemax));
    convert::set(&object, "seed", &JsValue::from(fit.seed));
    convert::set(&object, "RnMax", &JsValue::from_f64(fit.rn_max));
    convert::set(&object, "ncohort", &convert::number(fit.ncohort));
    convert::set(&object, "iter", &convert::number(fit.iter));
    convert::set(&object, "stop", &ga::stop_name(fit.stop).into());
    object
}

/// The result of `elefanGaBoot` (TypeScript: `GaBoot`).
fn boot_object(boot: &ElefanGaBoot) -> JsValue {
    let fits = &boot.fits;
    let column = |f: &dyn Fn(&BootFit) -> f64| {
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
    convert::set(&object, "iter", &column(&|f| whole(f.iter)));
    let stops: Array = fits
        .iter()
        .map(|f| JsValue::from(ga::stop_name(f.stop)))
        .collect();
    convert::set(&object, "stop", &stops.into());
    object.into()
}

/// The `bootRaw` columns `bootSummary` summarises, by their JavaScript names, and those it
/// ignores (`phiL` and `agemax`, as R does).
const SUMMARY_COLUMNS: [&str; 7] = ["Linf", "K", "tAnchor", "C", "ts", "phiL", "agemax"];

/// The summary of bootstrapped growth parameters: TropFishR's internal `bootSummary(res, CI,
/// agemax)` (`R/lfqBoot_internal.R`), in `parrotfish_core::elefan::boot_summary`, which
/// `ELEFAN_GA_boot` and `ELEFAN_SA_boot` return with their fits.
///
/// Of the estimates of each resample: `maxDen`, the estimates of the resample where their
/// multivariate kernel density is highest (`ks::kde` with the plug-in bandwidth `ks::Hpi(x,
/// nstage = 1)`, `tAnchor` and `ts` unwrapped around the turn of the year first); the medians
/// and univariate confidence intervals (`quantile()`); and the multivariate confidence
/// intervals, the range of the resamples whose density is above its `(100 - CI)/100` quantile.
/// It draws no random numbers.
///
/// `boot` is the result of `elefanGaBoot` or `elefanSaBoot`, or an object with its `bootRaw`
/// (`Linf`, `K` and `tAnchor`, and both `C` and `ts` when seasonalised; `phiL` and `agemax` are
/// ignored, any other column throws) and `RnMax`. `options` takes `CI` (default 95) and
/// `agemax`, the one given to the fit (R passes it on; `null`, R's `NULL`, derives it from
/// `K`).
///
/// Returns `{ names, RnMax, maxDen, median, CI, multiCI, density, warning }` (TypeScript:
/// `BootSummary`).
#[wasm_bindgen(js_name = bootSummary, unchecked_return_type = "BootSummary")]
pub fn boot_summary(
    boot: BootObjectArg,
    options: Option<BootSummaryOptionsArg>,
) -> Result<JsValue, JsValue> {
    const WHAT: &str = "bootSummary's options";
    let boot = JsValue::from(boot);
    let mut summary_options = BootSummaryOptions {
        ci: 95.0,
        agemax: None,
    };
    let options = options.map_or(JsValue::UNDEFINED, JsValue::from);
    if let Some(object) = convert::options(&options, &["CI", "agemax"], WHAT)? {
        summary_options.ci = read_ci(&object, WHAT)?;
        summary_options.agemax =
            convert::optional_number(&convert::get(&object, "agemax", WHAT)?, "agemax")?;
    }
    let raw = BootRaw::of(&boot)?;
    for name in raw.names() {
        if !SUMMARY_COLUMNS.contains(&name.as_str()) {
            return Err(invalid_argument(&format!(
                "boot.bootRaw: unknown column '{name}'; bootSummary summarises Linf, K, \
                 tAnchor, and C and ts when seasonalised"
            )));
        }
    }
    let rn_max = convert::get(&boot, "RnMax", "boot")?;
    if rn_max.is_undefined() || rn_max.is_null() {
        return Err(invalid_argument(
            "boot must have RnMax, the score of each resample",
        ));
    }
    let rn_max = convert::f64_vec(&rn_max, "boot.RnMax", true)?;
    let column = |name: &str| {
        raw.column(name)?.ok_or_else(|| {
            invalid_argument(&format!(
                "boot.bootRaw must have Linf, K and tAnchor; it has no {name}"
            ))
        })
    };
    let (linf, k, t_anchor) = (column("Linf")?, column("K")?, column("tAnchor")?);
    let (c, ts) = match (raw.column("C")?, raw.column("ts")?) {
        (Some(c), Some(ts)) => (Some(c), Some(ts)),
        (None, None) => (None, None),
        _ => {
            return Err(invalid_argument(
                "boot.bootRaw must have both C and ts (seasonalised) or neither",
            ));
        }
    };
    let n = linf.len();
    let mut lengths = vec![
        ("boot.bootRaw.K", k.len()),
        ("boot.bootRaw.tAnchor", t_anchor.len()),
        ("boot.RnMax", rn_max.len()),
    ];
    if let (Some(c), Some(ts)) = (&c, &ts) {
        lengths.push(("boot.bootRaw.C", c.len()));
        lengths.push(("boot.bootRaw.ts", ts.len()));
    }
    same_length(n, &lengths)?;
    let seasonalised = c.is_some();
    let pars: Vec<GrowthParams> = (0..n)
        .map(|i| GrowthParams {
            linf: linf[i],
            k: k[i],
            t_anchor: t_anchor[i],
            c: c.as_ref().map_or(0.0, |c| c[i]),
            ts: ts.as_ref().map_or(0.0, |ts| ts[i]),
        })
        .collect();
    let summary = elefan::boot_summary(&pars, &rn_max, seasonalised, &summary_options)
        .map_err(|e| crate::error::core_error(&e))?;
    Ok(summary_object(&summary))
}

/// R's name of an estimate as the JavaScript API names it: `t_anchor` in camelCase.
fn js_name(name: &str) -> &str {
    if name == "t_anchor" { "tAnchor" } else { name }
}

/// The result of `bootSummary` (TypeScript: `BootSummary`).
fn summary_object(s: &BootSummary) -> JsValue {
    let names: Vec<&str> = s.names.iter().map(|n| js_name(n)).collect();
    let by_name = |values: &[f64]| {
        let object = Object::new();
        for (name, v) in names.iter().zip(values) {
            convert::set(&object, name, &JsValue::from_f64(*v));
        }
        JsValue::from(object)
    };
    let pairs = |lo: &[f64], up: &[f64]| {
        let object = Object::new();
        for ((name, lo), up) in names.iter().zip(lo).zip(up) {
            convert::set(&object, name, &pair(*lo, *up));
        }
        JsValue::from(object)
    };
    let object = Object::new();
    let name_array: Array = names.iter().map(|n| JsValue::from(*n)).collect();
    convert::set(&object, "names", &name_array.into());
    convert::set(&object, "RnMax", &convert::float64_array(&s.rn_max));
    convert::set(&object, "maxDen", &by_name(&s.max_den));
    convert::set(&object, "median", &by_name(&s.median));
    convert::set(&object, "CI", &pairs(&s.ci_lo, &s.ci_up));
    convert::set(&object, "multiCI", &pairs(&s.multi_ci_lo, &s.multi_ci_up));
    let density = match &s.density {
        Some(density) => {
            let d = s.parameters();
            // H is stored by column; `convert::matrix` writes it row by row
            let h = Array2::from_shape_vec((d, d).f(), density.h.clone())
                .expect("the bandwidth matrix is d by d");
            let den = Object::new();
            convert::set(&den, "H", &convert::matrix(h.view()));
            convert::set(&den, "estimate", &convert::float64_array(&density.estimate));
            convert::set(&den, "maxIndex", &convert::number(density.max_index));
            let in_ci: Array = density.in_ci.iter().map(|&b| JsValue::from(b)).collect();
            convert::set(&den, "inCi", &in_ci.into());
            JsValue::from(den)
        }
        None => JsValue::NULL,
    };
    convert::set(&object, "density", &density);
    let warning = s
        .warning
        .as_deref()
        .map_or(JsValue::NULL, JsValue::from_str);
    convert::set(&object, "warning", &warning);
    object.into()
}
