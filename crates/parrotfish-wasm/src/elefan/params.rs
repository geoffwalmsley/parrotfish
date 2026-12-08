//! The growth parameters (R's `par` list, `low_par` and `up_par`) as JavaScript objects keyed
//! by TropFishR's names, `t_anchor` in camelCase: `{ Linf, K, tAnchor, C, ts }` (TypeScript:
//! `GrowthPar`), as the Python API keys its dicts by `Linf`, `K`, `t_anchor`, `C`, `ts`.

use js_sys::Object;
use parrotfish_core::elefan::{GrowthParams, PartialGrowthParams};
use wasm_bindgen::JsValue;

use crate::convert;

/// The names of the growth parameters, in the order of R's `par` and of `ga()`'s variables.
pub const NAMES: [&str; 5] = ["Linf", "K", "tAnchor", "C", "ts"];

/// The parameters `lfqFitCurves` scores: `{ Linf, K, tAnchor, C, ts }`, `C` and `ts` optional
/// (0, `VBGF`'s defaults; `null` leaves one out, as an absent element of R's list). `phiL` is
/// allowed and ignored, as R's `par` list from `ELEFAN_GA` carries it. `undefined` or `null` is
/// R's default `par` ([`GrowthParams::default`]).
pub fn growth_params(value: &JsValue, what: &str) -> Result<GrowthParams, JsValue> {
    let Some(object) = convert::options(value, &[&NAMES[..], &["phiL"]].concat(), what)? else {
        return Ok(GrowthParams::default());
    };
    let get = |key: &str| {
        convert::optional_number(&convert::get(&object, key, what)?, &format!("{what}.{key}"))
    };
    let required = |key: &str| {
        get(key)?.ok_or_else(|| {
            crate::error::invalid_argument(&format!(
                "{what}.{key} is missing: Linf, K and tAnchor have to be given"
            ))
        })
    };
    Ok(GrowthParams {
        linf: required("Linf")?,
        k: required("K")?,
        t_anchor: required("tAnchor")?,
        c: get("C")?.unwrap_or(0.0),
        ts: get("ts")?.unwrap_or(0.0),
    })
}

/// Bounds of the parameters (`low_par`, `up_par`): any of `{ Linf, K, tAnchor, C, ts }`;
/// those left out (or `null`) take `ELEFAN_GA`'s defaults. `undefined` or `null` (R's `NULL`)
/// leaves out all of them.
pub fn partial_growth_params(value: &JsValue, what: &str) -> Result<PartialGrowthParams, JsValue> {
    let Some(object) = convert::options(value, &NAMES, what)? else {
        return Ok(PartialGrowthParams::default());
    };
    let get = |key: &str| {
        convert::optional_number(&convert::get(&object, key, what)?, &format!("{what}.{key}"))
    };
    Ok(PartialGrowthParams {
        linf: get("Linf")?,
        k: get("K")?,
        t_anchor: get("tAnchor")?,
        c: get("C")?,
        ts: get("ts")?,
    })
}

/// Sets the first `values.len()` growth parameters on `object`, by name: `Linf`, `K`,
/// `tAnchor`, then `C` and `ts`.
pub fn set_growth_params(object: &Object, values: &[f64]) {
    for (name, &value) in NAMES.iter().zip(values) {
        convert::set(object, name, &JsValue::from_f64(value));
    }
}

/// An object of the first `values.len()` growth parameters (TypeScript: `GrowthPar`).
pub fn growth_params_object(values: &[f64]) -> Object {
    let object = Object::new();
    set_growth_params(&object, values);
    object
}
