//! Virtual population analysis ([`parrotfish_core::vpa`]): `vpaAge` and `vpaLength`,
//! TropFishR's `VPA` for age composition and length-frequency data; `vpaBoot`, `VPA` with
//! `boot` ([`boot`]); and `lfqRaise`, which raises the samples to the landings ([`raise`]).
//!
//! The data are taken as `catchCurveAge` and `catchCurve` take them (the helpers of
//! [`crate::mortality`]), `vpaLength`'s with its dates; the result is converted in one
//! function (`vpa_object`).

pub mod boot;
pub mod raise;

use chrono::NaiveDate;
use js_sys::{Array, Object};
use parrotfish_core::mortality::AgeClasses;
use parrotfish_core::vpa::{
    self as core, Algorithm, AnalysisType, LwUnit, Vpa, VpaLandings, VpaOptions, VpaParams,
};
use wasm_bindgen::prelude::*;

use crate::convert;
use crate::error::{core_error, invalid_argument};
use crate::mortality::{
    CatchCurveAgeDataArg, OwnedAges, ages_arg, catch_arg, catch_columns_arg, dated_length_data,
};
use raise::{per_group_arg, raise_by_arg, raising_object};

#[wasm_bindgen]
extern "C" {
    /// `LfqData | LfqRaiseData` in TypeScript: the length data of `vpaLength` and `lfqRaise`.
    #[wasm_bindgen(typescript_type = "LfqData | LfqRaiseData")]
    pub type LfqRaiseDataArg;

    /// `VpaPar` in TypeScript.
    #[wasm_bindgen(typescript_type = "VpaPar")]
    pub type VpaParArg;

    /// `VpaOptions` in TypeScript.
    #[wasm_bindgen(typescript_type = "VpaOptions")]
    pub type VpaOptionsArg;
}

/// The keys of `par` that `VPA` reads.
const PARAMS: [&str; 5] = ["M", "a", "b", "Linf", "K"];

/// The keys of `par` that `VPA` does not use (R reads `t0`, `C` and `ts`, and drops them),
/// ignored so that the `par` of an ELEFAN fit can be passed as it is.
const IGNORED: [&str; 5] = ["t0", "C", "ts", "tAnchor", "phiL"];

/// `par`: `{ M, a, b, Linf, K }`, by R's names, `M` a number or one per class. A key left out
/// or `null` is R's `NULL` (the core stops where R does); `NaN` is R's `NA`. `t0`, `C`, `ts`,
/// `tAnchor` and `phiL` are ignored; any other key is an error.
fn par_arg(value: &JsValue) -> Result<VpaParams, JsValue> {
    convert::object(value, "par")?;
    let object: &Object = value.unchecked_ref();
    for key in Object::keys(object) {
        let key = key.as_string().unwrap_or_default();
        if !(PARAMS.contains(&key.as_str()) || IGNORED.contains(&key.as_str())) {
            return Err(invalid_argument(&format!(
                "par has no parameter '{key}'; VPA reads {}",
                PARAMS.join(", ")
            )));
        }
    }
    let number = |key: &str| {
        convert::optional_number(&convert::get(value, key, "par")?, &format!("par.{key}"))
    };
    let m = convert::get(value, "M", "par")?;
    let m = if m.is_undefined() || m.is_null() {
        Vec::new()
    } else if let Some(v) = m.as_f64() {
        vec![v]
    } else {
        convert::f64_vec(&m, "par.M", true)?
    };
    Ok(VpaParams {
        m,
        a: number("a")?,
        b: number("b")?,
        linf: number("Linf")?,
        k: number("K")?,
    })
}

/// `LWUnit`: R's `"kg"` (the default, when left out) or `"g"`, and R's prefix `"k"`, as
/// `lwUnitA`'s `match.arg()` takes it (VPA.R, line 749).
pub(crate) fn lw_unit_arg(value: Option<&str>) -> Result<LwUnit, JsValue> {
    match value {
        None | Some("kg" | "k") => Ok(LwUnit::Kg),
        Some("g") => Ok(LwUnit::G),
        Some(other) => Err(invalid_argument(&format!(
            "options.LWUnit must be \"kg\" or \"g\" (or R's prefix \"k\"), got \"{other}\""
        ))),
    }
}

/// `analysisType`: R's `"VPA"` (the default, when left out) or `"CA"`.
pub(crate) fn analysis_type_arg(value: Option<&str>) -> Result<AnalysisType, JsValue> {
    match value {
        None | Some("VPA") => Ok(AnalysisType::Vpa),
        Some("CA") => Ok(AnalysisType::Ca),
        Some(other) => Err(invalid_argument(&format!(
            "options.analysisType must be \"VPA\" or \"CA\", got \"{other}\""
        ))),
    }
}

/// `algorithm`: R's `"new"` (the default, when left out) or `"old"`.
pub(crate) fn algorithm_arg(value: Option<&str>) -> Result<Algorithm, JsValue> {
    match value {
        None | Some("new") => Ok(Algorithm::New),
        Some("old") => Ok(Algorithm::Old),
        Some(other) => Err(invalid_argument(&format!(
            "options.algorithm must be \"new\" or \"old\", got \"{other}\""
        ))),
    }
}

/// The options of `vpaAge` and `vpaLength`, in camelCase.
const OPTIONS: [&str; 12] = [
    "catchColumns",
    "catchUnit",
    "catchCorFac",
    "terminalF",
    "terminalE",
    "analysisType",
    "algorithm",
    "plusGroup",
    "LWUnit",
    "landings",
    "sampleWeight",
    "raiseBy",
];

/// `VPA`'s options; those left out take R's defaults, and `null` is R's `NA`. `dates` are the
/// data's, for `landings`; without `landings` (left out or `null`, R's `NULL`) `sampleWeight`
/// and `raiseBy` are not read, as in R.
fn options_arg(value: &JsValue, dates: Option<Vec<NaiveDate>>) -> Result<VpaOptions, JsValue> {
    const WHAT: &str = "VPA's options";
    let object = convert::options(value, &OPTIONS, WHAT)?;
    let get = |key: &str| match &object {
        Some(o) => convert::get(o, key, WHAT),
        None => Ok(JsValue::UNDEFINED),
    };
    let present = |key: &str| get(key).map(|v| (!(v.is_undefined() || v.is_null())).then_some(v));
    let text = |key: &str| {
        present(key)?
            .map(|v| convert::string(&v, &format!("options.{key}")))
            .transpose()
    };
    let analysis_type = analysis_type_arg(text("analysisType")?.as_deref())?;
    let algorithm = algorithm_arg(text("algorithm")?.as_deref())?;
    let lw_unit = lw_unit_arg(text("LWUnit")?.as_deref())?;
    let plus_group = match get("plusGroup")? {
        v if v.is_undefined() => true,
        v => convert::boolean(&v, "options.plusGroup")?,
    };
    let number = |key: &str| convert::optional_number(&get(key)?, &format!("options.{key}"));
    let landings = present("landings")?
        .map(|landings| {
            Ok::<_, JsValue>(VpaLandings {
                landings: per_group_arg(&landings, "options.landings")?,
                sample_weight: present("sampleWeight")?
                    .map(|w| per_group_arg(&w, "options.sampleWeight"))
                    .transpose()?,
                raise_by: raise_by_arg(text("raiseBy")?.as_deref())?,
                dates,
            })
        })
        .transpose()?;
    Ok(VpaOptions {
        catch_columns: catch_columns_arg(present("catchColumns")?)?,
        catch_unit: text("catchUnit")?,
        catch_cor_fac: number("catchCorFac")?,
        terminal_f: number("terminalF")?,
        terminal_e: number("terminalE")?,
        analysis_type,
        algorithm,
        plus_group,
        lw_unit,
        landings,
    })
}

/// The result as an object: R's names (`classes.num` and `catch.cohort` in camelCase), `null`
/// for what R's result does not have (`catchCohort` for length data, the weights for age
/// data, `raising` without landings), and R's warnings and printed messages as arrays of texts.
fn vpa_object(vpa: &Vpa) -> JsValue {
    let object = Object::new();
    let set = |key: &str, v: &[f64]| convert::set(&object, key, &convert::float64_array(v));
    let optional = |key: &str, v: &Option<Vec<f64>>| {
        convert::set(
            &object,
            key,
            &v.as_deref().map_or(JsValue::NULL, convert::float64_array),
        );
    };
    set("classesNum", &vpa.classes_num);
    optional("catchCohort", &vpa.catch_cohort);
    set("catch_numbers", &vpa.catch_numbers);
    set("FM_calc", &vpa.fm_calc);
    set("Z", &vpa.z);
    set("survivors_L1", &vpa.survivors_l1);
    set("survivors_L2", &vpa.survivors_l2);
    set("annualMeanNr", &vpa.annual_mean_nr);
    set("natLoss", &vpa.nat_loss);
    optional("meanBodyWeight", &vpa.mean_body_weight);
    optional("meanBiomassTon", &vpa.mean_biomass_ton);
    optional("yieldTon", &vpa.yield_ton);
    convert::set(
        &object,
        "raising",
        &vpa.raising.as_ref().map_or(JsValue::NULL, raising_object),
    );
    let warnings: Array = vpa
        .warnings
        .iter()
        .map(|w| JsValue::from_str(w.message()))
        .collect();
    convert::set(&object, "warnings", &warnings.into());
    let messages: Array = vpa
        .messages
        .iter()
        .map(|m| JsValue::from_str(m.text()))
        .collect();
    convert::set(&object, "messages", &messages.into());
    object.into()
}

/// Virtual population analysis or Pope's cohort analysis of age composition data: TropFishR's
/// `VPA(param, ...)` with `param$age`, ported in `parrotfish_core::vpa::vpa_age` (not the plot;
/// `boot` is `vpaBoot`, for length data).
///
/// `data` is `{ age, catch }` as `catchCurveAge` takes it: the ages numbers or strings (`"7+"`:
/// R reads the text up to a `+`), the catch a vector (a pseudo cohort), a `Matrix` (a row per
/// age, a column per year; without `catchColumns` the real cohort on its diagonal) or `{
/// columns }` (R's data frame). `par` is `{ M, a, b }` (`VpaPar`; `Linf` and `K` taken but not
/// used, `t0`, `C`, `ts`, `tAnchor` and `phiL` ignored), each left out or `null` for R's
/// `NULL`. `options` is `{ catchColumns, catchUnit, catchCorFac, terminalF, terminalE,
/// analysisType, algorithm, plusGroup, LWUnit }` (`VpaOptions`), R's defaults when left out;
/// one of `terminalF` and `terminalE` is needed. `landings` raise length data only: given
/// here, they throw `VpaLandingsForAges`, as R stops. Returns `Vpa`, with R's warnings and
/// printed messages. Throws as R stops, and where R has no defined result (TECHNICAL.md,
/// "Input validation").
#[wasm_bindgen(js_name = vpaAge, unchecked_return_type = "Vpa")]
pub fn vpa_age(
    data: CatchCurveAgeDataArg,
    par: VpaParArg,
    options: Option<VpaOptionsArg>,
) -> Result<JsValue, JsValue> {
    let data: JsValue = data.into();
    convert::object(&data, "data")?;
    convert::options(&data, &["age", "catch"], "data")?;
    let ages = ages_arg(&convert::required(&data, "age", "data")?)?;
    let catch = catch_arg(&convert::required(&data, "catch", "data")?)?;
    let params = par_arg(&par.into())?;
    let options = options_arg(&options.map_or(JsValue::UNDEFINED, JsValue::from), None)?;
    let vpa = match &ages {
        OwnedAges::Numeric(a) => {
            core::vpa_age(AgeClasses::Numeric(a), catch.view(), &params, &options)
        }
        OwnedAges::Labels(labels) => {
            let labels: Vec<&str> = labels.iter().map(String::as_str).collect();
            core::vpa_age(AgeClasses::Labels(&labels), catch.view(), &params, &options)
        }
    }
    .map_err(|e| core_error(&e))?;
    Ok(vpa_object(&vpa))
}

/// Length-based virtual population analysis or Jones' length-based cohort analysis:
/// TropFishR's `VPA(param, ...)` with `param$midLengths`, ported in
/// `parrotfish_core::vpa::vpa_length` (not the plot; `boot` is `vpaBoot`).
///
/// `data` as `catchCurve`'s (an `LfqData`, not consumed, or `{ midLengths, catch }`), and its
/// `dates` (`LfqRaiseData`), which only `landings` uses; a catch matrix needs `catchColumns`.
/// `par` is `{ M, a, b, Linf, K }` (`VpaPar`; `t0`, `C`, `ts`,
/// `tAnchor` and `phiL` ignored, so the `par` of an ELEFAN fit can be passed as it is, with
/// `M`, `a` and `b` added). `options` as `vpaAge`'s; `plusGroup` makes `Linf` the upper limit of
/// the last class. With `landings` (and `sampleWeight`, `raiseBy`), the catch is the sampled
/// numbers, raised to the landings first (`lfqRaise`) and, for a catch matrix with a date per
/// column, summed per year: one year gives a catch vector, several a column per year for
/// `catchColumns`. Returns `Vpa`, with the mean body weight, biomass and yield of each class,
/// the `raising` table with landings, and R's warnings and printed messages. Throws as R
/// stops, and where R has no defined result.
#[wasm_bindgen(js_name = vpaLength, unchecked_return_type = "Vpa")]
pub fn vpa_length(
    data: LfqRaiseDataArg,
    par: VpaParArg,
    options: Option<VpaOptionsArg>,
) -> Result<JsValue, JsValue> {
    let data = dated_length_data(&data.into())?;
    let params = par_arg(&par.into())?;
    let options = options_arg(
        &options.map_or(JsValue::UNDEFINED, JsValue::from),
        data.dates,
    )?;
    let vpa = core::vpa_length(&data.mid_lengths, data.catch.view(), &params, &options)
        .map_err(|e| core_error(&e))?;
    Ok(vpa_object(&vpa))
}
