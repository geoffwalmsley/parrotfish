//! The von Bertalanffy growth function ([`parrotfish_core::growth`]): `vbgf`, length at age
//! (TropFishR's `VBGF(param, t = t)`), and `ageAtLength`, age at length (`VBGF(param, L = L)`).

use js_sys::Object;
use parrotfish_core::Error;
use parrotfish_core::growth::{self, VbgfParams};
use wasm_bindgen::prelude::*;

use crate::convert;
use crate::error::{core_error, invalid_argument};

#[wasm_bindgen]
extern "C" {
    /// `VbgfPar` in TypeScript (`lib.rs`), checked when converted.
    #[wasm_bindgen(typescript_type = "VbgfPar")]
    pub type VbgfParArg;

    /// `Float64Array | readonly (number | null | undefined)[]` in TypeScript, checked when
    /// converted.
    #[wasm_bindgen(typescript_type = "Float64Array | readonly (number | null | undefined)[]")]
    pub type ValuesArg;
}

/// The names `param` takes: `VBGF`'s, `t_anchor` in camelCase as in `GrowthPar`.
const NAMES: [&str; 7] = ["Linf", "K", "t0", "tAnchor", "C", "ts", "D"];

/// R's message when `param` has no `K` (`VBGF.R`, line 81).
const NO_K: &str = "Please provide a K parameter in 'param'.";

/// `VBGF`'s `param`: `{ Linf, K, t0, tAnchor, C, ts, D }`, each a number, or `null` or left
/// out for R's default (an absent element of R's list). `phiL` is ignored, so the `par` of an
/// ELEFAN fit can be passed as it is; `Winf`, `b` and `L0`, which R takes, are not ported; any
/// other key is an error. Returns the parameters, `Linf` NaN when left out (R's `NA`, which
/// the core rejects as R does), and `K` when given.
fn read_param(value: &JsValue) -> Result<(VbgfParams, Option<f64>), JsValue> {
    convert::object(value, "param")?;
    let object: &Object = value.unchecked_ref();
    let mut par = VbgfParams::new(f64::NAN, f64::NAN);
    let mut k = None;
    for key in Object::keys(object) {
        let key = key.as_string().unwrap_or_default();
        if !NAMES.contains(&key.as_str()) {
            return Err(invalid_argument(&match key.as_str() {
                "phiL" => continue,
                "Winf" | "b" | "L0" => format!(
                    "param.{key} is not ported (the VBGF for weight and the form with L0); the \
                     parameters are {}",
                    NAMES.join(", ")
                ),
                _ => format!(
                    "param has no parameter '{key}'; the parameters are {}",
                    NAMES.join(", ")
                ),
            }));
        }
        let what = format!("param.{key}");
        let Some(v) = convert::optional_number(&convert::get(value, &key, "param")?, &what)? else {
            continue;
        };
        match key.as_str() {
            "Linf" => par.linf = v,
            "K" => k = Some(v),
            "t0" => par.t0 = v,
            "tAnchor" => par.t_anchor = Some(v),
            "C" => par.c = v,
            "ts" => par.ts = v,
            _ => par.d = v,
        }
    }
    if let Some(k) = k {
        par.k = k;
    }
    Ok((par, k))
}

/// Runs `f`, the core's `length_at_age` or `age_at_length`, in R's order of checks: the first
/// age or length (line 76), then `K` (line 81), then `Linf` and the rest (in the core).
fn vbgf_call(
    param: &JsValue,
    values: &JsValue,
    what: &str,
    f: fn(&VbgfParams, &[f64]) -> parrotfish_core::Result<Vec<f64>>,
) -> Result<JsValue, JsValue> {
    let values = convert::f64_vec(values, what, true)?;
    let (par, k) = read_param(param)?;
    if k.is_none() {
        // Without K, only the core's check of the first value comes before R's stop.
        return Err(match f(&par, &values[..values.len().min(1)]) {
            Err(e @ (Error::MissingFirstAge | Error::MissingFirstLength)) => core_error(&e),
            _ => invalid_argument(NO_K),
        });
    }
    let out = f(&par, &values).map_err(|e| core_error(&e))?;
    Ok(convert::float64_array(&out))
}

/// Length at age: TropFishR's `VBGF(param, t = t)`, ported in
/// `parrotfish_core::growth::length_at_age`.
///
/// `param` is `{ Linf, K, t0, tAnchor, C, ts, D }` (TypeScript: `VbgfPar`): `Linf` and `K`
/// required, `t0` default 0, `tAnchor` (replaces `t0`), `C` default 0, `ts` default 0, `D`
/// default 1. `t` is the ages, a `Float64Array` or an array of numbers (`NaN`, `null` or
/// `undefined` where missing). Returns one length per age, a `Float64Array`. Throws, as R
/// stops, when there are no ages or the first is missing, without `K`, and with a missing
/// `Linf`.
#[wasm_bindgen(js_name = vbgf, unchecked_return_type = "Float64Array")]
pub fn vbgf(param: VbgfParArg, t: ValuesArg) -> Result<JsValue, JsValue> {
    vbgf_call(&param.into(), &t.into(), "t", growth::length_at_age)
}

/// Age at length, the inverse of the VBGF: TropFishR's `VBGF(param, L = L)`, ported in
/// `parrotfish_core::growth::age_at_length`.
///
/// `param` as `vbgf`; `L` the lengths, as `vbgf`'s ages. Returns one age per length, a
/// `Float64Array`: `Infinity` at `Linf`, `NaN` above it. Throws as R stops (no lengths, a
/// missing first length, no `K`, a missing `Linf`, `C` or `D`, a lookup table that cannot be
/// laid out or is not sorted), and where R has no sensible result (TECHNICAL.md, "Input
/// validation").
#[wasm_bindgen(js_name = ageAtLength, unchecked_return_type = "Float64Array")]
#[allow(non_snake_case)] // R's name
pub fn age_at_length(param: VbgfParArg, L: ValuesArg) -> Result<JsValue, JsValue> {
    vbgf_call(&param.into(), &L.into(), "L", growth::age_at_length)
}
