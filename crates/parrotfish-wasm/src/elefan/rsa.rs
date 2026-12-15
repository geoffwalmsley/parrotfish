//! `ELEFAN`: growth parameters by response surface analysis, or a K-scan, with progress after
//! each cell of the grid (R's progress bar) through a JavaScript callback, which can stop the
//! fit. The result has the keys of the Python API's `fit_rsa`, in camelCase.

use js_sys::{Array, Object};
use parrotfish_core::elefan::{
    self, CrossBin, ElefanFit, ElefanOptions, ElefanProgress, TAnchorMethod,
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
    /// `ElefanRsaOptions` in TypeScript (`lib.rs`), checked when converted.
    #[wasm_bindgen(typescript_type = "ElefanRsaOptions")]
    pub type ElefanRsaOptionsArg;
}

/// The options of `elefanRsa`: TropFishR's arguments of `ELEFAN`, in camelCase (`C` and `ts`
/// keep their names, as growth parameters do), and `progress` (R's progress bar).
const KEYS: [&str; 14] = [
    "linfFix",
    "linfRange",
    "kRange",
    "C",
    "ts",
    "ma",
    "addlSqrt",
    "agemax",
    "flaggingOut",
    "method",
    "crossDate",
    "crossMidLength",
    "crossMax",
    "progress",
];

/// Fits growth parameters by response surface analysis, or a K-scan: TropFishR's `ELEFAN(lfq,
/// ...)`, ported in `parrotfish_core::elefan::elefan`, without plots.
///
/// `options` takes `ELEFAN`'s arguments in camelCase, with its defaults: `linfFix` (a K-scan
/// at this `Linf`), `linfRange` and `kRange` (arrays: the grid), `C`, `ts`, `ma`, `addlSqrt`,
/// `agemax`, `flaggingOut`, `method` (`"optimise"` or `"cross"`), `crossDate` (`YYYY-MM-DD`),
/// `crossMidLength` and `crossMax`; and `progress`, a function called after each cell with `{
/// cell, nCells, row, column, Linf, K, tAnchor, ESP, score }`. Returning `false` (exactly)
/// stops the fit there, with the cells scored so far (`NaN` elsewhere) and the best of them
/// (`cancelled` is `true`). An exception it throws stops the fit and is rethrown.
///
/// Returns `{ Linf, K, tAnchor, C, ts, phiL, RnMax, par, ncohort, agemax, scoreMat, linfs, ks,
/// linfNames, kNames, best, espMat, tAnchorMat, cancelled }` (TypeScript: `RsaFit`).
#[wasm_bindgen(js_name = elefanRsa, unchecked_return_type = "RsaFit")]
pub fn elefan_rsa(lfq: &LfqData, options: Option<ElefanRsaOptionsArg>) -> Result<JsValue, JsValue> {
    let (options, mut progress) = read_options(&options.map_or(JsValue::UNDEFINED, JsValue::from))?;
    let result = elefan::elefan_with_progress(lfq.inner(), &options, |p| {
        progress.report(|| progress_object(p))
    });
    let fit = progress.finish(result)?;
    Ok(rsa_fit(&fit))
}

/// A `linfRange` or `kRange` as `ELEFAN`'s default, its examples and the vignette write them:
/// R's `seq(from, to, length.out = lengthOut)`, or with `log`, `exp(seq(log(from), log(to),
/// length.out = lengthOut))`, evenly spaced on a log scale; ported in
/// `parrotfish_core::elefan::grid`. Bit for bit R's values, for a grid typed as "from, to,
/// steps" (JavaScript's `Math.exp` and `Math.log` are not R's).
///
/// `lengthOut` is a whole number of at least 0 (1 gives `from`); `log` defaults to `false`.
/// Returns a `Float64Array`. Throws as R's `seq()` stops: an end that is not finite (on a log
/// scale, an end of 0 or below) is "'from' must be a finite number" (or 'to').
#[wasm_bindgen(js_name = elefanGrid, unchecked_return_type = "Float64Array")]
pub fn elefan_grid(
    from: f64,
    to: f64,
    #[wasm_bindgen(js_name = lengthOut, unchecked_param_type = "number")] length_out: JsValue,
    log: Option<bool>,
) -> Result<JsValue, JsValue> {
    let n = convert::whole_number(&length_out, "lengthOut")?;
    let n = u32::try_from(n).map_err(|_| invalid_argument("lengthOut is too large"))?;
    let x = elefan::grid(from, to, n, log.unwrap_or(false))
        .map_err(|e| crate::error::core_error(&e))?;
    Ok(convert::float64_array(&x))
}

/// `elefanRsa` one cell of the grid at a time, for a Web Worker that returns to JavaScript's
/// event loop between cells to read a message, and so can stop the fit and keep its result
/// (`parrotfish_core::elefan::ElefanRun`).
///
/// `new ElefanRsaRun(lfq, options)` takes `elefanRsa`'s options, without `progress`. `step()`
/// scores the next cell and returns what `progress` would see (`RsaProgress`), or `undefined`
/// once every cell is scored; `done` says whether they are. `finish()` returns the fit
/// (`RsaFit`): `elefanRsa`'s once `done`, bit for bit; before that, the cells scored so far
/// and the best of them, `cancelled` `true`, as when `progress` returns `false` (with no cell
/// scored yet, it scores the first). The run takes no more steps after `finish()` or an error.
#[wasm_bindgen(js_name = ElefanRsaRun)]
pub struct RsaRun {
    run: Stepped<elefan::ElefanRun>,
}

const RSA_RUN: &str = "ElefanRsaRun";

#[wasm_bindgen(js_class = ElefanRsaRun)]
impl RsaRun {
    /// Sets the fit up: the grid, `lfqRestructure` and the cross method's bin.
    #[wasm_bindgen(constructor)]
    pub fn new(lfq: &LfqData, options: Option<ElefanRsaOptionsArg>) -> Result<RsaRun, JsValue> {
        let (options, progress) = read_options(&options.map_or(JsValue::UNDEFINED, JsValue::from))?;
        let run = elefan::ElefanRun::new(lfq.inner(), &options)
            .map_err(|e| crate::error::core_error(&e))?;
        Ok(RsaRun {
            run: Stepped::new(run, &progress, RSA_RUN)?,
        })
    }

    /// Scores the next cell; returns its progress, or `undefined` if every cell was scored.
    #[wasm_bindgen(unchecked_return_type = "RsaProgress | undefined")]
    pub fn step(&mut self) -> Result<JsValue, JsValue> {
        self.run.with(RSA_RUN, |run| {
            Ok(run
                .step()?
                .map_or(JsValue::UNDEFINED, |p| progress_object(&p)))
        })
    }

    /// Whether every cell has been scored, or the run finished or failed.
    #[wasm_bindgen(getter)]
    pub fn done(&self) -> bool {
        self.run
            .get(RSA_RUN)
            .map_or(true, |run| run.cells_done() == run.n_cells())
    }

    /// The fit so far (TypeScript: `RsaFit`); the run takes no more steps.
    #[wasm_bindgen(unchecked_return_type = "RsaFit")]
    pub fn finish(&mut self) -> Result<JsValue, JsValue> {
        let fit = self
            .run
            .take(RSA_RUN)?
            .finish()
            .map_err(|e| crate::error::core_error(&e))?;
        Ok(rsa_fit(&fit))
    }
}

/// `elefanRsa`'s options, with TropFishR's defaults for those left out.
fn read_options(value: &JsValue) -> Result<(ElefanOptions, JsProgress), JsValue> {
    const WHAT: &str = "elefanRsa's options";
    let mut o = ElefanOptions::default();
    let Some(object) = convert::options(value, &KEYS, WHAT)? else {
        return Ok((o, JsProgress::none()));
    };
    o.restructure = read_restructure_options(&object, WHAT)?;
    let fit = read_fit_curves_options(&object, WHAT)?;
    (o.agemax, o.flagging_out) = (fit.agemax, fit.flagging_out);

    let get = |key: &str| convert::get(&object, key, WHAT);
    // given: not undefined; present: not undefined or null (R's NULL or NA, the default)
    let given = |key: &str| get(key).map(|v| (!v.is_undefined()).then_some(v));
    let present = |key: &str| get(key).map(|v| (!(v.is_undefined() || v.is_null())).then_some(v));
    o.linf_fix = convert::optional_number(&get("linfFix")?, "linfFix")?;
    if let Some(v) = present("linfRange")? {
        o.linf_range = Some(convert::f64_vec(&v, "linfRange", false)?);
    }
    if let Some(v) = present("kRange")? {
        o.k_range = Some(convert::f64_vec(&v, "kRange", false)?);
    }
    if let Some(v) = given("C")? {
        o.c = convert::number_arg(&v, "C")?;
    }
    if let Some(v) = given("ts")? {
        o.ts = convert::number_arg(&v, "ts")?;
    }
    let method = match given("method")? {
        Some(v) => convert::string(&v, "method")?,
        None => "optimise".to_owned(),
    };
    let cross_max = match given("crossMax")? {
        Some(v) => convert::boolean(&v, "crossMax")?,
        None => false,
    };
    o.method = match method.as_str() {
        "optimise" => TAnchorMethod::Optimise,
        "cross" if cross_max => TAnchorMethod::Cross(CrossBin::Max),
        "cross" => match (present("crossDate")?, present("crossMidLength")?) {
            (Some(date), Some(mid_length)) => {
                let text = convert::string(&date, "crossDate")?;
                TAnchorMethod::Cross(CrossBin::At {
                    date: convert::parse_date(&text).ok_or_else(|| {
                        invalid_argument(&format!(
                            "crossDate must be a date as YYYY-MM-DD, got '{text}'"
                        ))
                    })?,
                    mid_length: convert::number_arg(&mid_length, "crossMidLength")?,
                })
            }
            // R's message
            _ => {
                return Err(invalid_argument(
                    "Must define both 'cross.date' and 'cross.midLength' when 'cross.max' \
                     equals FALSE",
                ));
            }
        },
        other => {
            return Err(invalid_argument(&format!(
                "method must be \"optimise\" or \"cross\", got \"{other}\""
            )));
        }
    };
    Ok((o, JsProgress::read(&object, WHAT)?))
}

/// `{ cell, nCells, row, column, Linf, K, tAnchor, ESP, score }` (TypeScript: `RsaProgress`).
fn progress_object(p: &ElefanProgress) -> JsValue {
    let object = Object::new();
    convert::set(&object, "cell", &convert::number(p.cells_done));
    convert::set(&object, "nCells", &convert::number(p.n_cells));
    convert::set(&object, "row", &convert::number(p.cell.0));
    convert::set(&object, "column", &convert::number(p.cell.1));
    convert::set(&object, "Linf", &JsValue::from_f64(p.linf));
    convert::set(&object, "K", &JsValue::from_f64(p.k));
    convert::set(&object, "tAnchor", &JsValue::from_f64(p.t_anchor));
    convert::set(&object, "ESP", &JsValue::from_f64(p.esp));
    convert::set(&object, "score", &JsValue::from_f64(p.score));
    object.into()
}

/// The result (TypeScript: `RsaFit`): the estimates flat, R's `par`, and the score surface.
fn rsa_fit(fit: &ElefanFit) -> JsValue {
    let p = &fit.par;
    let estimates = [p.linf, p.k, p.t_anchor, p.c, p.ts];
    let object = params::growth_params_object(&estimates);
    convert::set(&object, "phiL", &JsValue::from_f64(p.phi_l));
    convert::set(&object, "RnMax", &JsValue::from_f64(fit.rn_max));
    // R's par: all five, then phiL
    let par = params::growth_params_object(&estimates);
    convert::set(&par, "phiL", &JsValue::from_f64(p.phi_l));
    convert::set(&object, "par", &par.into());
    convert::set(&object, "ncohort", &convert::number(fit.ncohort));
    convert::set(&object, "agemax", &JsValue::from_f64(fit.agemax));
    convert::set(&object, "scoreMat", &convert::matrix(fit.score_mat.view()));
    convert::set(&object, "linfs", &convert::float64_array(&fit.linfs));
    convert::set(&object, "ks", &convert::float64_array(&fit.ks));
    let strings = |names: &[String]| -> JsValue {
        names
            .iter()
            .map(|n| JsValue::from_str(n))
            .collect::<Array>()
            .into()
    };
    convert::set(&object, "linfNames", &strings(&fit.linf_names));
    convert::set(&object, "kNames", &strings(&fit.k_names));
    let best = Array::of2(&convert::number(fit.best.0), &convert::number(fit.best.1));
    convert::set(&object, "best", &best.into());
    convert::set(&object, "espMat", &convert::matrix(fit.esp.view()));
    convert::set(&object, "tAnchorMat", &convert::matrix(fit.t_anchor.view()));
    convert::set(&object, "cancelled", &JsValue::from_bool(fit.cancelled));
    object.into()
}
