//! `zBevertonHolt` and `zBevertonHoltAge`: total mortality Z from the mean length or age,
//! TropFishR's `Z_BevertonHolt` (`parrotfish_core::mortality::z_beverton_holt`,
//! `z_beverton_holt_age`).
//!
//! The result is converted in one function (`z_object`).

use js_sys::Object;
use parrotfish_core::mortality::{self as core, AgeClasses, ZBevertonHolt};
use wasm_bindgen::prelude::*;

use super::{
    CatchCurveAgeDataArg, CatchCurveDataArg, OwnedAges, ages_arg, catch_arg, catch_columns_arg,
    length_data,
};
use crate::convert;
use crate::error::{core_error, invalid_argument};

#[wasm_bindgen]
extern "C" {
    /// `ZBevertonHoltPar` in TypeScript.
    #[wasm_bindgen(typescript_type = "ZBevertonHoltPar")]
    pub type ZBevertonHoltParArg;

    /// `ZBevertonHoltOptions` in TypeScript.
    #[wasm_bindgen(typescript_type = "ZBevertonHoltOptions")]
    pub type ZBevertonHoltOptionsArg;
}

/// The keys of `par` that `Z_BevertonHolt` does not read, ignored so that the `par` of an
/// ELEFAN fit can be passed as it is.
const IGNORED: [&str; 5] = ["t0", "C", "ts", "tAnchor", "phiL"];

/// `Linf` and `K` from `par` (R: `param$Linf` and `param$K`), both required; `NaN` is R's
/// `NA`.
fn linf_k(value: &JsValue) -> Result<(f64, f64), JsValue> {
    convert::object(value, "par")?;
    let object: &Object = value.unchecked_ref();
    for key in Object::keys(object) {
        let key = key.as_string().unwrap_or_default();
        if !(key == "Linf" || key == "K" || IGNORED.contains(&key.as_str())) {
            return Err(invalid_argument(&format!(
                "par has no parameter '{key}'; zBevertonHolt reads Linf and K"
            )));
        }
    }
    let number = |key: &str| {
        convert::optional_number(&convert::get(value, key, "par")?, &format!("par.{key}"))
    };
    match (number("Linf")?, number("K")?) {
        (Some(linf), Some(k)) => Ok((linf, k)),
        _ => Err(invalid_argument(
            "par needs Linf and K (R computes an empty Z without them)",
        )),
    }
}

/// `{ LprimeTprime, catchColumns }`: `LprimeTprime` required.
fn options_arg(value: &JsValue) -> Result<(f64, Option<Vec<usize>>), JsValue> {
    const WHAT: &str = "options";
    convert::object(value, WHAT)?;
    convert::options(value, &["LprimeTprime", "catchColumns"], WHAT)?;
    let prime = convert::number_arg(
        &convert::required(value, "LprimeTprime", WHAT)?,
        "options.LprimeTprime",
    )?;
    let columns = convert::get(value, "catchColumns", WHAT)?;
    let columns =
        catch_columns_arg((!(columns.is_undefined() || columns.is_null())).then_some(columns))?;
    Ok((prime, columns))
}

/// R's three values as an object: `{ Lmean, Lprime, Z }` or `{ tmean, tprime, Z }`.
fn z_object(z: ZBevertonHolt, names: [&str; 2]) -> JsValue {
    let object = Object::new();
    convert::set(&object, names[0], &JsValue::from_f64(z.mean));
    convert::set(&object, names[1], &JsValue::from_f64(z.prime));
    convert::set(&object, "Z", &JsValue::from_f64(z.z));
    object.into()
}

/// Total mortality Z from the mean length: TropFishR's `Z_BevertonHolt(param, catch_columns,
/// Lprime_tprime)` for length-frequency data, ported in
/// `parrotfish_core::mortality::z_beverton_holt`.
///
/// `data` as `catchCurve`'s (an `LfqData`, not consumed, or `{ midLengths, catch }`). `par`
/// is `{ Linf, K }` (`ZBevertonHoltPar`, both required; `t0`, `C`, `ts`, `tAnchor` and `phiL`
/// ignored, so the `par` of an ELEFAN fit can be passed as it is). `options` is `{
/// LprimeTprime, catchColumns }` (`ZBevertonHoltOptions`): `LprimeTprime` (R:
/// `Lprime_tprime`) required, the columns counted from 1 as in R and required for a catch
/// matrix. Returns `{ Lmean, Lprime, Z }` (`ZBevertonHolt`). Throws as R stops, and where R has
/// no defined result (TECHNICAL.md, "Input validation").
#[wasm_bindgen(js_name = zBevertonHolt, unchecked_return_type = "ZBevertonHolt")]
pub fn z_beverton_holt(
    data: CatchCurveDataArg,
    par: ZBevertonHoltParArg,
    options: ZBevertonHoltOptionsArg,
) -> Result<JsValue, JsValue> {
    let (mid_lengths, catch) = length_data(&data.into())?;
    let (linf, k) = linf_k(&par.into())?;
    let (prime, columns) = options_arg(&options.into())?;
    let z = core::z_beverton_holt(
        &mid_lengths,
        catch.view(),
        linf,
        k,
        prime,
        columns.as_deref(),
    )
    .map_err(|e| core_error(&e))?;
    Ok(z_object(z, ["Lmean", "Lprime"]))
}

/// Total mortality Z from the mean age: TropFishR's `Z_BevertonHolt` for age composition data,
/// ported in `parrotfish_core::mortality::z_beverton_holt_age`.
///
/// `data` is `{ age, catch }`, as `catchCurveAge` takes it; `options` as `zBevertonHolt`'s.
/// Returns `{ tmean, tprime, Z }` (`ZBevertonHoltAge`). Throws as `zBevertonHolt`, and for an
/// empty age.
#[wasm_bindgen(js_name = zBevertonHoltAge, unchecked_return_type = "ZBevertonHoltAge")]
pub fn z_beverton_holt_age(
    data: CatchCurveAgeDataArg,
    options: ZBevertonHoltOptionsArg,
) -> Result<JsValue, JsValue> {
    let data: JsValue = data.into();
    convert::object(&data, "data")?;
    convert::options(&data, &["age", "catch"], "data")?;
    let ages = ages_arg(&convert::required(&data, "age", "data")?)?;
    let catch = catch_arg(&convert::required(&data, "catch", "data")?)?;
    let (prime, columns) = options_arg(&options.into())?;
    let z = match &ages {
        OwnedAges::Numeric(a) => core::z_beverton_holt_age(
            AgeClasses::Numeric(a),
            catch.view(),
            prime,
            columns.as_deref(),
        ),
        OwnedAges::Labels(labels) => {
            let labels: Vec<&str> = labels.iter().map(String::as_str).collect();
            core::z_beverton_holt_age(
                AgeClasses::Labels(&labels),
                catch.view(),
                prime,
                columns.as_deref(),
            )
        }
    }
    .map_err(|e| core_error(&e))?;
    Ok(z_object(z, ["tmean", "tprime"]))
}
