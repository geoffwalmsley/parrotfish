//! `powellWetherall`: `Linf` and Z/K from the mean length above each length, TropFishR's
//! `powell_wetherall` (`parrotfish_core::mortality::powell_wetherall`).
//!
//! The result is converted in one function (`powell_wetherall_object`).

use js_sys::{Array, Object};
use parrotfish_core::mortality::{self as core, PowellWetherall};
use wasm_bindgen::prelude::*;

use super::{CatchCurveDataArg, catch_columns_arg, length_data, r_number};
use crate::convert;
use crate::error::invalid_argument;

#[wasm_bindgen]
extern "C" {
    /// `PowellWetherallOptions` in TypeScript.
    #[wasm_bindgen(typescript_type = "PowellWetherallOptions")]
    pub type PowellWetherallOptionsArg;
}

/// The options as the core takes them: `reg_int` (0-based) and `catch_columns`.
type PwOptions = ((usize, usize), Option<Vec<usize>>);

/// `{ regInt, catchColumns }`: `regInt` required, `[first, last]` counted from 1.
fn options_arg(value: &JsValue) -> Result<PwOptions, JsValue> {
    const WHAT: &str = "options";
    convert::object(value, WHAT)?;
    convert::options(value, &["regInt", "catchColumns"], WHAT)?;
    let reg_int = convert::required(value, "regInt", WHAT)?;
    let pair = Array::is_array(&reg_int)
        .then(|| Array::from(&reg_int))
        .filter(|a| a.length() == 2)
        .ok_or_else(|| invalid_argument("options.regInt must be [first, last]"))?;
    let reg_int = (
        r_number(&pair.get(0), "regInt")?,
        r_number(&pair.get(1), "regInt")?,
    );
    let columns = convert::get(value, "catchColumns", WHAT)?;
    let columns =
        catch_columns_arg((!(columns.is_undefined() || columns.is_null())).then_some(columns))?;
    Ok((reg_int, columns))
}

/// The result as an object.
fn powell_wetherall_object(pw: &PowellWetherall) -> JsValue {
    let object = Object::new();
    let set = |key: &str, v: f64| convert::set(&object, key, &JsValue::from_f64(v));
    let pair = |p: [f64; 2]| -> JsValue {
        Array::of2(&JsValue::from_f64(p[0]), &JsValue::from_f64(p[1])).into()
    };
    convert::set(
        &object,
        "Lmean_Lprime",
        &convert::float64_array(&pw.lmean_lprime),
    );
    convert::set(&object, "Lprime", &convert::float64_array(&pw.lprime));
    set("Linf_est", pw.linf);
    set("se_Linf", pw.se_linf);
    convert::set(&object, "confidenceInt_Linf", &pair(pw.conf_int_linf));
    set("ZK", pw.zk);
    set("se_ZK", pw.se_zk);
    convert::set(&object, "confidenceInt_ZK", &pair(pw.conf_int_zk));
    // the line R draws: summary(lm)$coefficients[1] and [2]
    set("intercept", pw.fit.summary_coefficient(1));
    set("slope", pw.fit.summary_coefficient(2));
    set("rSquared", pw.fit.r_squared);
    convert::set(&object, "dfResidual", &convert::number(pw.fit.df_residual));
    object.into()
}

/// `Linf` and Z/K from the mean length above each length: TropFishR's
/// `powell_wetherall(param, catch_columns, reg_int)`, ported in
/// `parrotfish_core::mortality::powell_wetherall` (not the plot or the interactive choice of
/// points).
///
/// `data` as `catchCurve`'s (an `LfqData`, not consumed, or `{ midLengths, catch }`).
/// `options` is `{ regInt, catchColumns }` (`PowellWetherallOptions`): `regInt` (R:
/// `reg_int`) required, the first and the last length class of the regression counted from 1
/// as in R, in either order; `catchColumns` counted from 1, several summed. Returns
/// `PowellWetherall`: R's `Lmean_Lprime`, `Lprime`, `Linf_est`, `se_Linf`,
/// `confidenceInt_Linf`, `ZK`, `se_ZK` and `confidenceInt_ZK`, and the line R draws
/// (`intercept`, `slope`, `rSquared`, `dfResidual`). Throws as R stops, and where R has no
/// defined result (TECHNICAL.md, "Input validation").
#[wasm_bindgen(js_name = powellWetherall, unchecked_return_type = "PowellWetherall")]
pub fn powell_wetherall(
    data: CatchCurveDataArg,
    options: PowellWetherallOptionsArg,
) -> Result<JsValue, JsValue> {
    let (mid_lengths, catch) = length_data(&data.into())?;
    let (reg_int, columns) = options_arg(&options.into())?;
    let pw = core::powell_wetherall(&mid_lengths, catch.view(), columns.as_deref(), reg_int)
        .map_err(|e| crate::error::core_error(&e))?;
    Ok(powell_wetherall_object(&pw))
}
