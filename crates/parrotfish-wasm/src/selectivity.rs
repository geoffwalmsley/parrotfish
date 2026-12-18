//! Selectivity ([`parrotfish_core::selectivity`]): `selectOgive`, the fraction of each length
//! the gear retains (TropFishR's `select_ogive`).

use parrotfish_core::selectivity::{self as core, SelectionCurve, SelectivityParams};
use wasm_bindgen::prelude::*;

use crate::convert;
use crate::error::{core_error, invalid_argument};
use crate::growth::ValuesArg;

#[wasm_bindgen]
extern "C" {
    /// `SelectivityList` in TypeScript.
    #[wasm_bindgen(typescript_type = "SelectivityList")]
    pub type SelectivityListArg;
}

/// The keys `sList` takes: R's names.
const S_LIST_KEYS: [&str; 8] = [
    "selecType",
    "Lc",
    "L50",
    "L75",
    "meshSizes",
    "select_p1",
    "select_p2",
    "tc",
];

/// `sList`: `{ selecType, Lc, L50, L75, meshSizes, select_p1, select_p2, tc }`, by R's names.
/// A key left out or `null` is missing from R's list (`NULL`); `NaN` is R's `NA`. `tc`, which
/// no curve reads, is ignored; any other key is an error.
pub(crate) fn s_list_arg(value: &JsValue) -> Result<SelectivityParams, JsValue> {
    const WHAT: &str = "sList";
    convert::object(value, WHAT)?;
    convert::options(value, &S_LIST_KEYS, WHAT)?;
    let present = |key: &str| {
        convert::get(value, key, WHAT).map(|v| (!(v.is_undefined() || v.is_null())).then_some(v))
    };
    let number = |key: &str| {
        convert::optional_number(&convert::get(value, key, WHAT)?, &format!("sList.{key}"))
    };
    let name = present("selecType")?
        .ok_or_else(|| invalid_argument("sList.selecType is missing: the curve"))?;
    let name = convert::string(&name, "sList.selecType")?;
    let curve: SelectionCurve = name.parse().map_err(|e| core_error(&e))?;
    let mut s = SelectivityParams::new(curve);
    s.lc = number("Lc")?;
    s.l50 = number("L50")?;
    s.l75 = number("L75")?;
    s.select_p1 = number("select_p1")?;
    s.select_p2 = number("select_p2")?;
    s.mesh_sizes = present("meshSizes")?
        .map(|m| {
            if m.as_f64().is_some() {
                Ok(vec![convert::number_arg(&m, "sList.meshSizes")?])
            } else {
                convert::f64_vec(&m, "sList.meshSizes", true)
            }
        })
        .transpose()?;
    Ok(s)
}

/// The fraction of each length retained by the gear: TropFishR's `select_ogive(s_list, Lt,
/// Lc)`, ported in `parrotfish_core::selectivity::select_ogive`.
///
/// `sList` is `{ selecType, Lc, L50, L75, meshSizes, select_p1, select_p2 }` (`SelectivityList`,
/// R's `s_list` by R's names; `tc` ignored): `selecType` one of `"knife_edge"`,
/// `"trawl_ogive"`, `"lognormal"` and `"normal_fixed"`, and the parameters that curve reads.
/// `Lt` is the lengths, a `Float64Array` or an array of numbers (`NaN`, `null` or `undefined`
/// where missing). `Lc` (R's default `NA` when left out, `null` or `NaN`) replaces `L50` in
/// the knife edge and the trawl ogive. Returns one fraction per length, a `Float64Array`.
/// Throws as R stops (an unknown curve), and where R computes an empty selection: a parameter
/// the curve reads missing (TECHNICAL.md, "Input validation").
#[wasm_bindgen(js_name = selectOgive, unchecked_return_type = "Float64Array")]
#[allow(non_snake_case)] // R's names
pub fn select_ogive(
    sList: SelectivityListArg,
    Lt: ValuesArg,
    Lc: Option<f64>,
) -> Result<JsValue, JsValue> {
    let s_list = s_list_arg(&sList.into())?;
    let lt = convert::f64_vec(&Lt.into(), "Lt", true)?;
    let sel = core::select_ogive(&s_list, &lt, Lc).map_err(|e| core_error(&e))?;
    Ok(convert::float64_array(&sel))
}
