//! Surplus production models ([`parrotfish_core::production`]): `prodMod`, Schaefer's and Fox's
//! equilibrium models (TropFishR's `prod_mod`).
//!
//! The result is converted in one function (`prod_mod_object`).

use js_sys::{Array, Object};
use parrotfish_core::production::{self as core, ProdMod, ProdModData};
use wasm_bindgen::prelude::*;

use crate::convert;
use crate::error::core_error;

#[wasm_bindgen]
extern "C" {
    /// `ProdModData` in TypeScript (`lib.rs`).
    #[wasm_bindgen(typescript_type = "ProdModData")]
    pub type ProdModDataArg;
}

/// A coefficient pair, `[a, b]`.
fn pair(values: [f64; 2]) -> JsValue {
    Array::of2(&values[0].into(), &values[1].into()).into()
}

/// The result as an object, its keys R's names in R's order.
fn prod_mod_object(p: &ProdMod) -> JsValue {
    let object = Object::new();
    let set = |key: &str, value: &JsValue| convert::set(&object, key, value);
    set("year", &convert::float64_array(&p.year));
    set("Y", &convert::float64_array(&p.y));
    set("f", &convert::float64_array(&p.f));
    set("CPUE", &convert::float64_array(&p.cpue));
    set("Schaefer_lm", &pair(p.schaefer_lm));
    set("Fox_lm", &pair(p.fox_lm));
    set("Schaefer_MSY", &p.schaefer_msy.into());
    set("Schaefer_fMSY", &p.schaefer_fmsy.into());
    set("Schaefer_Bv", &p.schaefer_bv.into());
    set("ln_CPUE", &convert::float64_array(&p.ln_cpue));
    set("Fox_MSY", &p.fox_msy.into());
    set("Fox_fMSY", &p.fox_fmsy.into());
    set("Fox_Bv", &p.fox_bv.into());
    object.into()
}

/// Schaefer's and Fox's equilibrium surplus production models: TropFishR's `prod_mod(data,
/// plot = FALSE)`, in `parrotfish_core::production::prod_mod`.
///
/// Schaefer's model regresses the catch per unit of effort on the effort, `CPUE = a + b f`;
/// Fox's its logarithm, `ln(CPUE) = a + b f`, leaving out the years with a missing value. MSY,
/// the effort at MSY and the virgin biomass index follow from `a` and `b`.
///
/// `data` is R's `data`, `{ year, Y, f, CPUE }` (`ProdModData`): `year` returned as it is, `Y`
/// the catch in weight, and `f` (the effort) or `CPUE` or both, each a `Float64Array` or an
/// array of numbers (`NaN`, `null` or `undefined` is R's `NA`). Without `f`, `f = Y/CPUE`;
/// without `CPUE`, `CPUE = Y/f`; with both, `Y` is not used.
///
/// Returns (TypeScript: `ProdMod`) R's list by R's names: `year`, `Y`, `f`, `CPUE`, `ln_CPUE`,
/// `Schaefer_lm` and `Fox_lm` (`[a, b]`), `Schaefer_MSY`, `Schaefer_fMSY`, `Schaefer_Bv`,
/// `Fox_MSY`, `Fox_fMSY` and `Fox_Bv`. Throws as R's `lm()` stops (`RegressionNotFinite`,
/// `RegressionNoCases`), and for vectors of different lengths (`ProdModLengthsDiffer`;
/// TECHNICAL.md, "Differences between Rust and R").
#[wasm_bindgen(js_name = prodMod, unchecked_return_type = "ProdMod")]
pub fn prod_mod(data: ProdModDataArg) -> Result<JsValue, JsValue> {
    const WHAT: &str = "data";
    let data: JsValue = data.into();
    convert::object(&data, WHAT)?;
    convert::options(&data, &["year", "Y", "f", "CPUE"], WHAT)?;
    let column = |key: &str| -> Result<Option<Vec<f64>>, JsValue> {
        let v = convert::get(&data, key, WHAT)?;
        if v.is_undefined() || v.is_null() {
            Ok(None)
        } else {
            convert::f64_vec(&v, &format!("data.{key}"), true).map(Some)
        }
    };
    let year = convert::f64_vec(&convert::required(&data, "year", WHAT)?, "data.year", true)?;
    let y = convert::f64_vec(&convert::required(&data, "Y", WHAT)?, "data.Y", true)?;
    let f = column("f")?;
    let cpue = column("CPUE")?;
    let p = core::prod_mod(&ProdModData {
        year: &year,
        y: &y,
        f: f.as_deref(),
        cpue: cpue.as_deref(),
    })
    .map_err(|e| core_error(&e))?;
    Ok(prod_mod_object(&p))
}
