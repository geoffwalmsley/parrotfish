//! Selectivity ([`parrotfish_core::selectivity`]): `selectOgive`, the fraction of each length
//! the gear retains (TropFishR's `select_ogive`), and `select`, selectivity from a gillnet or
//! covered codend experiment (`select`).
//!
//! `select`'s result is converted in one function (`select_object`).

use js_sys::{Array, Object};
use parrotfish_core::mortality::AgeClasses;
use parrotfish_core::selectivity::{
    self as core, Select, SelectParams, SelectionCurve, SelectivityParams,
};
use wasm_bindgen::prelude::*;

use crate::convert;
use crate::error::{core_error, invalid_argument};
use crate::growth::ValuesArg;
use crate::mortality::{OwnedAges, ages_named};

#[wasm_bindgen]
extern "C" {
    /// `SelectivityList` in TypeScript.
    #[wasm_bindgen(typescript_type = "SelectivityList")]
    pub type SelectivityListArg;

    /// `SelectParam` in TypeScript.
    #[wasm_bindgen(typescript_type = "SelectParam")]
    pub type SelectParamArg;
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

/// The regression's intercept and slope, `[a, b]`.
fn pair(values: [f64; 2]) -> JsValue {
    Array::of2(&values[0].into(), &values[1].into()).into()
}

/// `select`'s result as an object: `type`, then what R adds to `param`, by R's names
/// (`classes.num`, `linear_mod` and `stand.dev` in camelCase), in R's order.
fn select_object(sel: &Select) -> JsValue {
    let object = Object::new();
    let set = |key: &str, value: &JsValue| convert::set(&object, key, value);
    match sel {
        Select::Gillnet(g) => {
            set("type", &"gillnet".into());
            set("classesNum", &convert::float64_array(&g.classes_num));
            set("SNet1", &convert::float64_array(&g.s_net1));
            set("SNet2", &convert::float64_array(&g.s_net2));
            set("lnNet2_Net1", &convert::float64_array(&g.ln_net2_net1));
            set("linearMod", &pair(g.linear_mod));
            set("LmNet1", &g.lm_net1.into());
            set("LmNet2", &g.lm_net2.into());
            set("SF", &g.sf.into());
            set("standDev", &g.stand_dev.into());
        }
        Select::TrawlNet(t) => {
            set("type", &"trawl_net".into());
            set("classesNum", &convert::float64_array(&t.classes_num));
            set("SLobs", &convert::float64_array(&t.sl_obs));
            set("SLest", &convert::float64_array(&t.sl_est));
            set("lnSL", &convert::float64_array(&t.ln_sl));
            set("linearMod", &pair(t.linear_mod));
            set("S1", &t.s1.into());
            set("S2", &t.s2.into());
            set("L25", &t.l25.into());
            set("L50", &t.l50.into());
            set("L75", &t.l75.into());
            set("SF", &t.sf.into());
        }
    }
    object.into()
}

/// Selectivity from an experiment with two gillnets or a covered codend: TropFishR's
/// `select(param, plot = FALSE)`, in `parrotfish_core::selectivity::select`.
///
/// Gillnets (Holt's method): `ln(net 2 / net 1)` regressed on length gives the selection
/// factor, the optimum length of each net and the common spread of their normal selection
/// curves. Trawl nets: `ln(1/SL - 1)` of the fraction retained in the codend, regressed on
/// length up to the first length retained in full, gives the logistic curve's `S1` and `S2`,
/// `L25`, `L50`, `L75` and the selection factor.
///
/// `param` is R's `param`, `{ midLengths, type, catchPerNet, meshSizes }` (`SelectParam`):
/// `midLengths` numbers or strings read up to a `+` (`"25.5+"` is 25.5); `type` `"gillnet"` or
/// `"trawl_net"` (case-sensitive); `catchPerNet` (R: `CatchPerNet_mat`) a matrix `{ data,
/// shape }` of a row per length class and a column per net (gillnets: net 1 and net 2; trawl
/// nets: the cover and the codend); `meshSizes` in the order of the columns. `midLengths` and
/// `type` left out or `null` are R's `NULL`, which R stops on.
///
/// Returns (TypeScript: `Select`) `type`, then for gillnets `{ classesNum, SNet1, SNet2,
/// lnNet2_Net1, linearMod, LmNet1, LmNet2, SF, standDev }`, for trawl nets `{ classesNum,
/// SLobs, SLest, lnSL, linearMod, S1, S2, L25, L50, L75, SF }`, `linearMod` the regression's
/// `[intercept, slope]`. Throws as R stops (`SelectMissingMidLengths`, `SelectMissingType`,
/// `SelectTooFewNets`, `SelectLengthsDiffer`, `RegressionNoCases`, `RegressionNotFinite`,
/// `UnknownSelectType`), and where R has no defined result: an empty label (`EmptyAgeLabel`)
/// and no mesh sizes (`SelectNoMeshSizes`; TECHNICAL.md, "Differences between Rust and R").
#[wasm_bindgen(unchecked_return_type = "Select")]
pub fn select(param: SelectParamArg) -> Result<JsValue, JsValue> {
    const WHAT: &str = "param";
    let param: JsValue = param.into();
    convert::object(&param, WHAT)?;
    convert::options(
        &param,
        &["midLengths", "type", "catchPerNet", "meshSizes"],
        WHAT,
    )?;
    let present = |key: &str| {
        convert::get(&param, key, WHAT).map(|v| (!(v.is_undefined() || v.is_null())).then_some(v))
    };
    let classes = present("midLengths")?
        .map(|m| ages_named(&m, "param.midLengths"))
        .transpose()?;
    let select_type = present("type")?
        .map(|t| convert::string(&t, "param.type"))
        .transpose()?;
    let catch = convert::matrix_input(
        &convert::required(&param, "catchPerNet", WHAT)?,
        "param.catchPerNet",
    )?;
    let mesh_sizes = present("meshSizes")?
        .map(|m| convert::f64_vec(&m, "param.meshSizes", true))
        .transpose()?
        .unwrap_or_default();
    let labels: Option<Vec<&str>> = match &classes {
        Some(OwnedAges::Labels(l)) => Some(l.iter().map(String::as_str).collect()),
        _ => None,
    };
    let mid_lengths = match (&classes, &labels) {
        (Some(OwnedAges::Numeric(n)), _) => Some(AgeClasses::Numeric(n)),
        (Some(OwnedAges::Labels(_)), Some(l)) => Some(AgeClasses::Labels(l)),
        _ => None,
    };
    let sel = core::select(&SelectParams {
        mid_lengths,
        select_type: select_type.as_deref(),
        catch_per_net: catch.view(),
        mesh_sizes: &mesh_sizes,
    })
    .map_err(|e| core_error(&e))?;
    Ok(select_object(&sel))
}
