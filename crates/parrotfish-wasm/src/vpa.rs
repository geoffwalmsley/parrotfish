//! Virtual population analysis ([`parrotfish_core::vpa`]): `vpaAge` and `vpaLength`,
//! TropFishR's `VPA` for age composition and length-frequency data.
//!
//! The data are taken as `catchCurveAge` and `catchCurve` take them (the helpers of
//! [`crate::mortality`]); the result is converted in one function (`vpa_object`).

use js_sys::{Array, Object};
use parrotfish_core::mortality::AgeClasses;
use parrotfish_core::vpa::{
    self as core, Algorithm, AnalysisType, LwUnit, Vpa, VpaOptions, VpaParams,
};
use wasm_bindgen::prelude::*;

use crate::convert;
use crate::error::{core_error, invalid_argument};
use crate::mortality::{
    CatchCurveAgeDataArg, CatchCurveDataArg, OwnedAges, ages_arg, catch_arg, catch_columns_arg,
    length_data,
};

#[wasm_bindgen]
extern "C" {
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

/// The options of `vpaAge` and `vpaLength`, in camelCase.
const OPTIONS: [&str; 9] = [
    "catchColumns",
    "catchUnit",
    "catchCorFac",
    "terminalF",
    "terminalE",
    "analysisType",
    "algorithm",
    "plusGroup",
    "LWUnit",
];

/// `VPA`'s options; those left out take R's defaults, and `null` is R's `NA`.
fn options_arg(value: &JsValue) -> Result<VpaOptions, JsValue> {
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
    let analysis_type = match text("analysisType")?.as_deref() {
        None | Some("VPA") => AnalysisType::Vpa,
        Some("CA") => AnalysisType::Ca,
        Some(other) => {
            return Err(invalid_argument(&format!(
                "options.analysisType must be \"VPA\" or \"CA\", got \"{other}\""
            )));
        }
    };
    let algorithm = match text("algorithm")?.as_deref() {
        None | Some("new") => Algorithm::New,
        Some("old") => Algorithm::Old,
        Some(other) => {
            return Err(invalid_argument(&format!(
                "options.algorithm must be \"new\" or \"old\", got \"{other}\""
            )));
        }
    };
    let lw_unit = match text("LWUnit")?.as_deref() {
        // `lwUnitA`'s `match.arg()` (VPA.R, line 749) also takes the prefix "k"
        None | Some("kg" | "k") => LwUnit::Kg,
        Some("g") => LwUnit::G,
        Some(other) => {
            return Err(invalid_argument(&format!(
                "options.LWUnit must be \"kg\" or \"g\" (or R's prefix \"k\"), got \"{other}\""
            )));
        }
    };
    let plus_group = match get("plusGroup")? {
        v if v.is_undefined() => true,
        v => convert::boolean(&v, "options.plusGroup")?,
    };
    let number = |key: &str| convert::optional_number(&get(key)?, &format!("options.{key}"));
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
        landings: None,
    })
}

/// The result as an object: R's names (`classes.num` and `catch.cohort` in camelCase), `null`
/// for what R's result does not have (`catchCohort` for length data, the weights for age
/// data), and R's warnings and printed messages as arrays of texts.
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
/// `VPA(param, ...)` with `param$age`, ported in `parrotfish_core::vpa::vpa_age` (not
/// `landings`, #109, `boot`, #110, or the plot).
///
/// `data` is `{ age, catch }` as `catchCurveAge` takes it: the ages numbers or strings (`"7+"`:
/// R reads the text up to a `+`), the catch a vector (a pseudo cohort), a `Matrix` (a row per
/// age, a column per year; without `catchColumns` the real cohort on its diagonal) or `{
/// columns }` (R's data frame). `par` is `{ M, a, b }` (`VpaPar`; `Linf` and `K` taken but not
/// used, `t0`, `C`, `ts`, `tAnchor` and `phiL` ignored), each left out or `null` for R's
/// `NULL`. `options` is `{ catchColumns, catchUnit, catchCorFac, terminalF, terminalE,
/// analysisType, algorithm, plusGroup, LWUnit }` (`VpaOptions`), R's defaults when left out;
/// one of `terminalF` and `terminalE` is needed. Returns `Vpa`, with R's warnings and printed
/// messages. Throws as R stops, and where R has no defined result (TECHNICAL.md, "Input
/// validation").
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
    let options = options_arg(&options.map_or(JsValue::UNDEFINED, JsValue::from))?;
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
/// `parrotfish_core::vpa::vpa_length` (not `landings`, #109, `boot`, #110, or the plot).
///
/// `data` as `catchCurve`'s (an `LfqData`, not consumed, or `{ midLengths, catch }`); a catch
/// matrix needs `catchColumns`. `par` is `{ M, a, b, Linf, K }` (`VpaPar`; `t0`, `C`, `ts`,
/// `tAnchor` and `phiL` ignored, so the `par` of an ELEFAN fit can be passed as it is, with
/// `M`, `a` and `b` added). `options` as `vpaAge`'s; `plusGroup` makes `Linf` the upper limit of
/// the last class. Returns `Vpa`, with the mean body weight, biomass and yield of each class
/// and R's warnings and printed messages. Throws as R stops, and where R has no defined
/// result.
#[wasm_bindgen(js_name = vpaLength, unchecked_return_type = "Vpa")]
pub fn vpa_length(
    data: CatchCurveDataArg,
    par: VpaParArg,
    options: Option<VpaOptionsArg>,
) -> Result<JsValue, JsValue> {
    let (mid_lengths, catch) = length_data(&data.into())?;
    let params = par_arg(&par.into())?;
    let options = options_arg(&options.map_or(JsValue::UNDEFINED, JsValue::from))?;
    let vpa = core::vpa_length(&mid_lengths, catch.view(), &params, &options)
        .map_err(|e| core_error(&e))?;
    Ok(vpa_object(&vpa))
}
