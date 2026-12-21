//! `zCpue`: total mortality Z from catch per unit of effort by age, TropFishR's `Z_CPUE`
//! (`parrotfish_core::mortality::z_cpue`).
//!
//! The result is converted in one function (`z_cpue_object`).

use js_sys::{Array, Object};
use parrotfish_core::mortality::{self as core, AgeClasses, ZCpue, ZCpueMethod, ZMatValues};
use wasm_bindgen::prelude::*;

use super::{OwnedAges, ages_named};
use crate::convert;
use crate::error::core_error;

#[wasm_bindgen]
extern "C" {
    /// `ZCpueOptions` in TypeScript (`lib.rs`).
    #[wasm_bindgen(typescript_type = "ZCpueOptions")]
    pub type ZCpueOptionsArg;
}

/// `{ method, omitAge1 }`, with R's defaults `"standard"` and `false`.
fn options_arg(value: &JsValue) -> Result<(ZCpueMethod, bool), JsValue> {
    const WHAT: &str = "zCpue's options";
    let Some(object) = convert::options(value, &["method", "omitAge1"], WHAT)? else {
        return Ok((ZCpueMethod::Standard, false));
    };
    let method = convert::get(&object, "method", WHAT)?;
    let method = if method.is_undefined() {
        ZCpueMethod::Standard
    } else {
        convert::string(&method, "method")?
            .parse::<ZCpueMethod>()
            .map_err(|e| core_error(&e))?
    };
    let omit = convert::get(&object, "omitAge1", WHAT)?;
    let omit_age1 = if omit.is_undefined() {
        false
    } else {
        convert::boolean(&omit, "omitAge1")?
    };
    Ok((method, omit_age1))
}

/// The result as an object: `{ Z_mat }`, its columns an array in R's order, or `{ Z }`.
fn z_cpue_object(z: &ZCpue) -> JsValue {
    let object = Object::new();
    match z {
        ZCpue::Z(z) => convert::set(&object, "Z", &JsValue::from_f64(*z)),
        ZCpue::ZMat(m) => {
            // an array, not an object keyed by label: an object would put labels that are
            // integers ("2002") before the others
            let columns: Array = m
                .columns
                .iter()
                .map(|c| {
                    let column = Object::new();
                    convert::set(&column, "name", &JsValue::from_str(&c.name));
                    let values = match &c.values {
                        ZMatValues::Cohort(labels) => labels
                            .iter()
                            .map(|l| JsValue::from_str(l))
                            .collect::<Array>()
                            .into(),
                        ZMatValues::Z(z) => convert::float64_array(z),
                    };
                    convert::set(&column, "values", &values);
                    JsValue::from(column)
                })
                .collect();
            convert::set(&object, "Z_mat", &columns.into());
        }
    }
    object.into()
}

/// Total mortality Z from catch per unit of effort by age: TropFishR's `Z_CPUE(param, method,
/// omit_age1)`, in `parrotfish_core::mortality::z_cpue`.
///
/// The standard method gives Z between every pair of age groups `k < i`, `ln(CPUE_k /
/// CPUE_i) / (t_i - t_k)`, rounded to two digits as R does; Heincke's `-ln(sum of CPUE but the
/// first / sum of CPUE)`; Robson and Chapman's `-ln(T / (sum of CPUE + T - 1))`, `T` the CPUE
/// weighted by their rank from 0.
///
/// `cohort` is `param$cohort`, the labels as R's `paste()` writes them; `age` is `param$age`,
/// numbers or strings (`"7+"`: R reads the text up to a `+`); only the standard method uses
/// them. `CPUE` is `param$CPUE` (`NaN`, `null` or `undefined` is R's `NA`). `options` takes
/// `method` (`"standard"`, the default, `"Heincke"` or `"RobsonChapman"`, case-sensitive as
/// R's `switch()`) and `omitAge1` (leave out the first CPUE; default `false`; Heincke's and
/// Robson and Chapman's methods only).
///
/// Returns (TypeScript: `ZCpue`) `{ Z_mat }` with the standard method, R's data frame as an
/// array of columns `{ name, values }` in R's order: `cohort`, the labels of the rows, then Z
/// per cohort from the second (`NaN` below the diagonal), a label met twice overwriting its
/// column and a label `"cohort"` the cohort column, as in R; else `{ Z }`. Throws where R has
/// no defined result: an unknown method (R returns `NULL`), fewer than two age groups,
/// cohorts, ages and CPUE of different lengths and an empty age label (TECHNICAL.md,
/// "Differences between Rust and R").
#[wasm_bindgen(js_name = zCpue, unchecked_return_type = "ZCpue")]
pub fn z_cpue(
    #[wasm_bindgen(unchecked_param_type = "readonly string[]")] cohort: JsValue,
    #[wasm_bindgen(
        unchecked_param_type = "Float64Array | readonly (number | null | undefined)[] | readonly string[]"
    )]
    age: JsValue,
    #[wasm_bindgen(
        js_name = CPUE,
        unchecked_param_type = "Float64Array | readonly (number | null | undefined)[]"
    )]
    cpue: JsValue,
    options: Option<ZCpueOptionsArg>,
) -> Result<JsValue, JsValue> {
    let cohort = convert::string_vec(&cohort, "cohort")?;
    let ages = ages_named(&age, "age")?;
    let cpue = convert::f64_vec(&cpue, "CPUE", true)?;
    let (method, omit_age1) = options_arg(&options.map_or(JsValue::UNDEFINED, JsValue::from))?;
    let cohort: Vec<&str> = cohort.iter().map(String::as_str).collect();
    let z = match &ages {
        OwnedAges::Numeric(a) => {
            core::z_cpue(&cohort, AgeClasses::Numeric(a), &cpue, method, omit_age1)
        }
        OwnedAges::Labels(labels) => {
            let labels: Vec<&str> = labels.iter().map(String::as_str).collect();
            core::z_cpue(
                &cohort,
                AgeClasses::Labels(&labels),
                &cpue,
                method,
                omit_age1,
            )
        }
    }
    .map_err(|e| core_error(&e))?;
    Ok(z_cpue_object(&z))
}
