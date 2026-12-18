//! Prediction models ([`parrotfish_core::prediction`]): `predictModYpr` and
//! `predictModThompBell`, TropFishR's `predict_mod` with `type = "ypr"` and `type =
//! "ThompBell"`.
//!
//! `param` is an object by R's names; `sList` is taken as `selectOgive` takes it
//! (`selectivity::s_list_arg`), an object of one entry being R's list of length 1,
//! the knife edge; the results are converted in `ypr_object`, `grid_object` and `fm_object`.
//! `predictModBoot`, `predict_mod` with `boot`, is in [`boot`].

use js_sys::{Array, Object};
use parrotfish_core::prediction::{
    self as core, AgeUnit, StockClasses, StockPar, StockParams, ThompBell, ThompBellCurrents,
    ThompBellFm, ThompBellGrid, ThompBellOptions, Ypr, YprOptions, YprParams,
};
use parrotfish_core::selectivity::SelectivityParams;
use wasm_bindgen::prelude::*;

use crate::convert;
use crate::error::{core_error, invalid_argument};
use crate::mortality::{OwnedAges, ages_arg};
use crate::selectivity::s_list_arg;
use crate::vpa::lw_unit_arg;

pub mod boot;

#[wasm_bindgen]
extern "C" {
    /// `YprParam` in TypeScript.
    #[wasm_bindgen(typescript_type = "YprParam")]
    pub type YprParamArg;

    /// `PredictModYprOptions` in TypeScript.
    #[wasm_bindgen(typescript_type = "PredictModYprOptions")]
    pub type PredictModYprOptionsArg;

    /// `StockParam` in TypeScript.
    #[wasm_bindgen(typescript_type = "StockParam")]
    pub type StockParamArg;

    /// `PredictModThompBellOptions` in TypeScript.
    #[wasm_bindgen(typescript_type = "PredictModThompBellOptions")]
    pub type PredictModThompBellOptionsArg;
}

/// The keys of `param` that `predict_mod(type = "ypr")` reads.
const YPR_PARAMS: [&str; 12] = [
    "Linf",
    "Winf",
    "K",
    "t0",
    "M",
    "a",
    "b",
    "tr",
    "Lr",
    "tc",
    "Lc",
    "midLengths",
];

/// The keys of `param` that the Thompson and Bell model reads.
const STOCK_PARAMS: [&str; 17] = [
    "age",
    "midLengths",
    "meanWeight",
    "meanValue",
    "FM",
    "Z",
    "M",
    "Linf",
    "K",
    "t0",
    "tc",
    "Lc",
    "Lmat",
    "wmat",
    "a",
    "b",
    "par",
];

/// The keys of `param.par` that the Thompson and Bell model reads.
const PAR_PARAMS: [&str; 12] = [
    "FM", "Z", "M", "Linf", "K", "t0", "tc", "Lc", "Lmat", "wmat", "a", "b",
];

/// The keys of an ELEFAN fit's `par` that `predict_mod` does not read, ignored so that it can
/// be passed as it is.
const IGNORED: [&str; 4] = ["C", "ts", "tAnchor", "phiL"];

/// An object of R's parameters (`what`), every key one of `keys` or `IGNORED`.
fn param_object(value: &JsValue, what: &str, keys: &[&str]) -> Result<(), JsValue> {
    convert::object(value, what)?;
    let object: &Object = value.unchecked_ref();
    for key in Object::keys(object) {
        let key = key.as_string().unwrap_or_default();
        if !(keys.contains(&key.as_str()) || IGNORED.contains(&key.as_str())) {
            return Err(invalid_argument(&format!(
                "{what} has no parameter '{key}'; predict_mod reads {}",
                keys.join(", ")
            )));
        }
    }
    Ok(())
}

/// A property that is there and neither `undefined` nor `null`.
fn present(value: &JsValue, key: &str, what: &str) -> Result<Option<JsValue>, JsValue> {
    convert::get(value, key, what).map(|v| (!(v.is_undefined() || v.is_null())).then_some(v))
}

/// A number, or an array of them (`NaN`, `null` or `undefined` where missing).
fn values(value: &JsValue, what: &str) -> Result<Vec<f64>, JsValue> {
    match value.as_f64() {
        Some(v) => Ok(vec![v]),
        None => convert::f64_vec(value, what, true),
    }
}

/// An optional number or array of them: `undefined` and `null` are `None`.
fn optional_values(value: &JsValue, key: &str, what: &str) -> Result<Option<Vec<f64>>, JsValue> {
    present(value, key, what)?
        .map(|v| values(&v, &format!("{what}.{key}")))
        .transpose()
}

/// An optional number of `param`.
fn optional_number(value: &JsValue, key: &str, what: &str) -> Result<Option<f64>, JsValue> {
    convert::optional_number(&convert::get(value, key, what)?, &format!("{what}.{key}"))
}

/// `param` of `predict_mod(type = "ypr")`, by R's names. `K` and `M` are required.
fn ypr_param_arg(value: &JsValue) -> Result<YprParams, JsValue> {
    const WHAT: &str = "param";
    param_object(value, WHAT, &YPR_PARAMS)?;
    let number = |key: &str| optional_number(value, key, WHAT);
    let (Some(k), Some(m)) = (number("K")?, number("M")?) else {
        return Err(invalid_argument("param needs K and M"));
    };
    Ok(YprParams {
        linf: number("Linf")?,
        winf: number("Winf")?,
        t0: number("t0")?,
        a: number("a")?,
        b: number("b")?,
        tr: number("tr")?,
        lr: number("Lr")?,
        tc: number("tc")?,
        lc: number("Lc")?,
        mid_lengths: optional_values(value, "midLengths", WHAT)?,
        ..YprParams::new(k, m)
    })
}

/// `param.par` of the Thompson and Bell model.
fn par_arg(value: &JsValue) -> Result<StockPar, JsValue> {
    const WHAT: &str = "param.par";
    param_object(value, WHAT, &PAR_PARAMS)?;
    let number = |key: &str| optional_number(value, key, WHAT);
    Ok(StockPar {
        fm: optional_values(value, "FM", WHAT)?,
        z: optional_values(value, "Z", WHAT)?,
        m: optional_values(value, "M", WHAT)?,
        linf: number("Linf")?,
        k: number("K")?,
        t0: number("t0")?,
        tc: number("tc")?,
        lc: number("Lc")?,
        lmat: number("Lmat")?,
        wmat: number("wmat")?,
        a: number("a")?,
        b: number("b")?,
    })
}

/// `param` of the Thompson and Bell model: `age` (numbers, or strings such as `"7+"`) or
/// `midLengths`, the other elements and `par` by R's names.
fn stock_param_arg(value: &JsValue) -> Result<StockParams, JsValue> {
    const WHAT: &str = "param";
    param_object(value, WHAT, &STOCK_PARAMS)?;
    let classes = match (
        present(value, "age", WHAT)?,
        present(value, "midLengths", WHAT)?,
    ) {
        (Some(age), None) => match ages_arg(&age)? {
            OwnedAges::Numeric(ages) => StockClasses::Ages(ages),
            OwnedAges::Labels(labels) => StockClasses::AgeLabels(labels),
        },
        (None, Some(mid_lengths)) => {
            StockClasses::MidLengths(values(&mid_lengths, "param.midLengths")?)
        }
        _ => {
            return Err(invalid_argument(
                "param needs either age (age data) or midLengths (length data)",
            ));
        }
    };
    let number = |key: &str| optional_number(value, key, WHAT);
    let vector = |key: &str| optional_values(value, key, WHAT);
    Ok(StockParams {
        mean_weight: vector("meanWeight")?,
        mean_value: vector("meanValue")?,
        fm: vector("FM")?,
        z: vector("Z")?,
        m: vector("M")?,
        linf: number("Linf")?,
        k: number("K")?,
        t0: number("t0")?,
        tc: number("tc")?,
        lc: number("Lc")?,
        lmat: number("Lmat")?,
        wmat: number("wmat")?,
        a: number("a")?,
        b: number("b")?,
        par: present(value, "par", WHAT)?
            .map(|par| par_arg(&par))
            .transpose()?,
        ..StockParams::new(classes)
    })
}

/// `sList`: left out or `null` (R's `NA`), or an object of one entry (R's list of length 1),
/// is the knife edge, as R tests `length(s_list) == 1`; else the selection ogive, as
/// `selectOgive` takes it.
fn s_list_option(value: Option<JsValue>) -> Result<Option<SelectivityParams>, JsValue> {
    let Some(value) = value else {
        return Ok(None);
    };
    if value.is_object() && !Array::is_array(&value) {
        let object: &Object = value.unchecked_ref();
        let length = Object::values(object)
            .iter()
            .filter(|v| !(v.is_undefined() || v.is_null()))
            .count();
        if length <= 1 {
            return Ok(None);
        }
    }
    s_list_arg(&value).map(Some)
}

/// The options both models take.
struct Common {
    fm_change: Option<Vec<f64>>,
    e_change: Option<Vec<f64>>,
    fm_relative: bool,
    lc_change: Option<Vec<f64>>,
    tc_change: Option<Vec<f64>>,
    s_list: Option<SelectivityParams>,
    curr_e: Option<f64>,
    curr_lc: Option<f64>,
    lw_unit: core::LwUnit,
}

/// The options object (`what`), its keys among `keys`: those both models take, and a reader
/// of the others.
fn common_options(
    value: &JsValue,
    keys: &[&str],
    what: &str,
) -> Result<(Common, Option<Object>), JsValue> {
    let object = convert::options(value, keys, what)?;
    let get = |key: &str| match &object {
        Some(o) => present(o, key, what),
        None => Ok(None),
    };
    let vector = |key: &str| {
        get(key)?
            .map(|v| values(&v, &format!("options.{key}")))
            .transpose()
    };
    let number = |key: &str| match get(key)? {
        Some(v) => convert::number_arg(&v, &format!("options.{key}")).map(Some),
        None => Ok(None),
    };
    let fm_relative = match get("FMRelative")? {
        Some(v) => convert::boolean(&v, "options.FMRelative")?,
        None => false,
    };
    let lw_unit = get("LWUnit")?
        .map(|v| convert::string(&v, "options.LWUnit"))
        .transpose()?;
    let common = Common {
        fm_change: vector("FMChange")?,
        e_change: vector("EChange")?,
        fm_relative,
        lc_change: vector("LcChange")?,
        tc_change: vector("tcChange")?,
        s_list: s_list_option(get("sList")?)?,
        curr_e: number("currE")?,
        curr_lc: number("currLc")?,
        lw_unit: lw_unit_arg(lw_unit.as_deref())?,
    };
    Ok((common, object))
}

/// The options of `predictModYpr`.
const YPR_OPTIONS: [&str; 11] = [
    "FMChange",
    "EChange",
    "FMRelative",
    "LcChange",
    "tcChange",
    "sList",
    "currE",
    "currLc",
    "lmin",
    "lincr",
    "LWUnit",
];

/// The options of `predictModThompBell`.
const THOMP_BELL_OPTIONS: [&str; 12] = [
    "FMChange",
    "EChange",
    "FMRelative",
    "LcChange",
    "tcChange",
    "sList",
    "stockSize1",
    "ageUnit",
    "currE",
    "currLc",
    "plusGroup",
    "LWUnit",
];

fn ypr_options_arg(value: &JsValue) -> Result<YprOptions, JsValue> {
    const WHAT: &str = "predictModYpr's options";
    let (c, object) = common_options(value, &YPR_OPTIONS, WHAT)?;
    let number = |key: &str| match &object {
        Some(o) => optional_number(o, key, "options"),
        None => Ok(None),
    };
    Ok(YprOptions {
        fm_change: c.fm_change,
        e_change: c.e_change,
        fm_relative: c.fm_relative,
        lc_change: c.lc_change,
        tc_change: c.tc_change,
        s_list: c.s_list,
        curr_e: c.curr_e,
        curr_lc: c.curr_lc,
        lmin: number("lmin")?,
        lincr: number("lincr")?,
        lw_unit: c.lw_unit,
    })
}

fn thomp_bell_options_arg(value: &JsValue) -> Result<ThompBellOptions, JsValue> {
    const WHAT: &str = "predictModThompBell's options";
    let (c, object) = common_options(value, &THOMP_BELL_OPTIONS, WHAT)?;
    let get = |key: &str| match &object {
        Some(o) => present(o, key, WHAT),
        None => Ok(None),
    };
    let age_unit = match get("ageUnit")? {
        Some(v) => convert::string(&v, "options.ageUnit")?
            .parse::<AgeUnit>()
            .map_err(|e| core_error(&e))?,
        None => AgeUnit::default(),
    };
    // R's row index, counted from 1; NaN is R's NA
    let plus_group = match get("plusGroup")? {
        Some(v) if v.as_f64().is_some_and(f64::is_nan) => None,
        Some(v) => Some(
            v.as_f64()
                .and_then(convert::to_whole_number)
                .filter(|&n| n >= 1)
                .map(|n| n - 1)
                .ok_or_else(|| {
                    invalid_argument(
                        "options.plusGroup must be a whole number of at least 1 (counted from \
                         1, as in R)",
                    )
                })?,
        ),
        None => None,
    };
    let stock_size_1 = match get("stockSize1")? {
        Some(v) => Some(convert::number_arg(&v, "options.stockSize1")?),
        None => None,
    };
    Ok(ThompBellOptions {
        fm_change: c.fm_change,
        e_change: c.e_change,
        fm_relative: c.fm_relative,
        lc_change: c.lc_change,
        tc_change: c.tc_change,
        s_list: c.s_list,
        stock_size_1,
        age_unit,
        plus_group,
        curr_e: c.curr_e,
        curr_lc: c.curr_lc,
        lw_unit: c.lw_unit,
    })
}

/// An optional vector: a `Float64Array`, or `null` for R's `NULL` (or a column R's data
/// frame lacks).
fn optional(values: Option<&[f64]>) -> JsValue {
    values.map_or(JsValue::NULL, convert::float64_array)
}

/// The result of `type = "ypr"`: R's names, camelCase at R's `.`.
fn ypr_object(ypr: &Ypr) -> JsValue {
    let object = Object::new();
    let set = |o: &Object, key: &str, v: &JsValue| convert::set(o, key, v);
    set(
        &object,
        "FM_change",
        &convert::float64_array(&ypr.fm_change),
    );
    set(&object, "Lc", &convert::float64_array(&ypr.lc));
    set(&object, "tc", &convert::float64_array(&ypr.tc));
    let runs: Array = ypr
        .runs
        .iter()
        .map(|run| {
            let r = Object::new();
            set(&r, "FM", &convert::float64_array(&run.fm));
            set(&r, "E", &convert::float64_array(&run.e));
            set(&r, "Ty", &optional(run.ty.as_deref()));
            set(&r, "Ly", &optional(run.ly.as_deref()));
            set(&r, "Wy", &optional(run.wy.as_deref()));
            set(&r, "Y_RRel", &convert::float64_array(&run.y_r_rel));
            set(&r, "B_RRel", &convert::float64_array(&run.b_r_rel));
            set(&r, "Y_R", &optional(run.y_r.as_deref()));
            set(&r, "B_R", &optional(run.b_r.as_deref()));
            set(&r, "B_RPercent", &optional(run.b_r_percent.as_deref()));
            JsValue::from(r)
        })
        .collect();
    set(&object, "list_Lc_runs", &runs.into());
    let rp = &ypr.ref_points;
    let df = Object::new();
    let column = |key: &str, values: Vec<f64>| set(&df, key, &convert::float64_array(&values));
    column("Lc", rp.iter().map(|r| r.lc).collect());
    column("tc", rp.iter().map(|r| r.tc).collect());
    column("F01", rp.iter().map(|r| r.f01).collect());
    column("Fmax", rp.iter().map(|r| r.fmax).collect());
    let f05: Option<Vec<f64>> = rp.iter().map(|r| r.f05).collect();
    set(&df, "F05", &optional(f05.as_deref()));
    column("E01", rp.iter().map(|r| r.e01).collect());
    column("Emax", rp.iter().map(|r| r.emax).collect());
    let e05: Option<Vec<f64>> = rp.iter().map(|r| r.e05).collect();
    set(&df, "E05", &optional(e05.as_deref()));
    set(&object, "df_Es", &df.into());
    let currents = ypr.currents.as_ref().map_or(JsValue::NULL, |c| {
        let o = Object::new();
        for (key, value) in [
            ("currLc", c.curr_lc),
            ("currTc", c.curr_tc),
            ("currE", c.curr_e),
            ("currF", c.curr_f),
            ("currYPR", c.curr_ypr),
            ("currYPRRel", c.curr_ypr_rel),
            ("currBPR", c.curr_bpr),
            ("currBPRRel", c.curr_bpr_rel),
        ] {
            set(&o, key, &value.into());
        }
        o.into()
    });
    set(&object, "currents", &currents);
    object.into()
}

/// `currents` of the Thompson and Bell model, or `null`.
fn tb_currents(currents: Option<&ThompBellCurrents>) -> JsValue {
    currents.map_or(JsValue::NULL, |c| {
        let o = Object::new();
        convert::set(&o, "currF", &convert::float64_array(&c.curr_f));
        for (key, value) in [
            ("currLc", c.curr_lc),
            ("currTc", c.curr_tc),
            ("currE", c.curr_e),
            ("currC", c.curr_c),
            ("currY", c.curr_y),
            ("currV", c.curr_v),
            ("currB", c.curr_b),
            ("currSSB", c.curr_ssb),
            ("currSPR", c.curr_spr),
        ] {
            convert::set(&o, key, &value.into());
        }
        o.into()
    })
}

fn grid_object(grid: &ThompBellGrid) -> JsValue {
    let object = Object::new();
    let set = |key: &str, v: &JsValue| convert::set(&object, key, v);
    set("branch", &"grid".into());
    set("FM_change", &convert::float64_array(&grid.fm_change));
    set("E_change", &convert::float64_array(&grid.e_change));
    set("Lc_change", &optional(grid.lc_change.as_deref()));
    set("tc_change", &optional(grid.tc_change.as_deref()));
    set("Lc", &convert::float64_array(&grid.lc));
    set("Lt", &convert::float64_array(&grid.lt));
    set("sel", &convert::float64_array(&grid.sel));
    for (key, mat) in [
        ("mat_FM_Lc_comC", &grid.mat_c),
        ("mat_FM_Lc_comY", &grid.mat_y),
        ("mat_FM_Lc_comV", &grid.mat_v),
        ("mat_FM_Lc_comB", &grid.mat_b),
        ("mat_FM_Lc_comSSB", &grid.mat_ssb),
        ("mat_FM_Lc_comSPR", &grid.mat_spr),
    ] {
        set(key, &convert::matrix(mat.view()));
    }
    let rp = &grid.ref_points;
    let df = Object::new();
    let column =
        |key: &str, values: Vec<f64>| convert::set(&df, key, &convert::float64_array(&values));
    column("Lc", rp.iter().map(|r| r.lc).collect());
    column("tc", rp.iter().map(|r| r.tc).collect());
    column("F01", rp.iter().map(|r| r.f01).collect());
    column("Fmax", rp.iter().map(|r| r.fmax).collect());
    column("F05", rp.iter().map(|r| r.f05).collect());
    column("E01", rp.iter().map(|r| r.e01).collect());
    column("Emax", rp.iter().map(|r| r.emax).collect());
    column("E05", rp.iter().map(|r| r.e05).collect());
    set("df_Es", &df.into());
    set("currents", &tb_currents(grid.currents.as_ref()));
    object.into()
}

fn fm_object(fm: &ThompBellFm) -> JsValue {
    let object = Object::new();
    let set = |key: &str, v: &JsValue| convert::set(&object, key, v);
    set("branch", &"FM_change".into());
    set("FM_change", &convert::float64_array(&fm.fm_change));
    set("E_change", &convert::float64_array(&fm.e_change));
    set("totC", &convert::float64_array(&fm.tot_c));
    set("totY", &convert::float64_array(&fm.tot_y));
    set("totV", &convert::float64_array(&fm.tot_v));
    set("meanB", &convert::float64_array(&fm.mean_b));
    set("meanSSB", &optional(fm.mean_ssb.as_deref()));
    set("SPR", &optional(fm.spr.as_deref()));
    let rp = &fm.ref_points;
    let df = Object::new();
    let number = |v: Option<f64>| v.map_or(JsValue::NULL, JsValue::from);
    convert::set(&df, "Lc", &number(rp.lc));
    convert::set(&df, "tc", &number(rp.tc));
    for (key, value) in [
        ("F01", rp.f01),
        ("Fmax", rp.fmax),
        ("F05", rp.f05),
        ("F04", rp.f04),
        ("E01", rp.e01),
        ("Emax", rp.emax),
        ("E05", rp.e05),
        ("E04", rp.e04),
        ("YPR_F01", rp.ypr_f01),
        ("YPR_Fmax", rp.ypr_fmax),
        ("YPR_F05", rp.ypr_f05),
        ("YPR_F04", rp.ypr_f04),
        ("BPR_F01", rp.bpr_f01),
        ("BPR_Fmax", rp.bpr_fmax),
        ("BPR_F05", rp.bpr_f05),
        ("BPR_F04", rp.bpr_f04),
        ("SPR_F01", rp.spr_f01),
        ("SPR_Fmax", rp.spr_fmax),
        ("SPR_F05", rp.spr_f05),
        ("SPR_F04", rp.spr_f04),
    ] {
        convert::set(&df, key, &value.into());
    }
    set("df_Es", &df.into());
    set(
        "sprSplineError",
        &fm.spr_spline_error
            .as_ref()
            .map_or(JsValue::NULL, |e| e.to_string().into()),
    );
    set("currents", &tb_currents(fm.currents.as_ref()));
    object.into()
}

/// Beverton and Holt's yield per recruit: TropFishR's `predict_mod(param, type = "ypr", ...)`,
/// ported in `parrotfish_core::prediction::predict_mod_ypr` (not the plot; with `boot`, `predictModBoot`).
///
/// `param` is `{ K, M, Linf, Winf, t0, a, b, tr, Lr, tc, Lc, midLengths }` (`YprParam`, R's
/// names; `K` and `M` required; `C`, `ts`, `tAnchor` and `phiL` ignored). `options` is `{
/// FMChange, EChange, FMRelative, LcChange, tcChange, sList, currE, currLc, lmin, lincr,
/// LWUnit }` (`PredictModYprOptions`), R's defaults when left out; `sList` as `selectOgive`
/// takes it, `null` or an object of one entry (R's list of length 1) being the knife edge.
/// Returns `PredictModYpr`: `FM_change`, `Lc`, `tc`, `list_Lc_runs` (an object of columns per
/// run), `df_Es` (an object of columns) and `currents`. Throws as R stops, and where R has no
/// defined result (TECHNICAL.md, "Input validation").
#[wasm_bindgen(js_name = predictModYpr, unchecked_return_type = "PredictModYpr")]
pub fn predict_mod_ypr(
    param: YprParamArg,
    options: Option<PredictModYprOptionsArg>,
) -> Result<JsValue, JsValue> {
    let param = ypr_param_arg(&param.into())?;
    let options = ypr_options_arg(&options.map_or(JsValue::UNDEFINED, JsValue::from))?;
    let ypr = core::predict_mod_ypr(&param, &options).map_err(|e| core_error(&e))?;
    Ok(ypr_object(&ypr))
}

/// Thompson and Bell's model: TropFishR's `predict_mod(param, type = "ThompBell", ...)`, ported
/// in `parrotfish_core::prediction::predict_mod_thomp_bell` (not the plot; with `boot`, `predictModBoot`).
///
/// `param` is the stock (`StockParam`, R's names): `age` (numbers or strings such as `"7+"`)
/// or `midLengths`, `meanWeight`, `meanValue`, `FM`, `Z`, `M`, `Linf`, `K`, `t0`, `tc`, `Lc`,
/// `Lmat`, `wmat`, `a`, `b`, and `par` (R's `param$par`). `options` is `{ FMChange, EChange,
/// FMRelative, LcChange, tcChange, sList, stockSize1, ageUnit, currE, currLc, plusGroup,
/// LWUnit }` (`PredictModThompBellOptions`), R's defaults when left out; `plusGroup` counts
/// from 1, as R's row index. Returns `PredictModThompBell`: with `LcChange` or `tcChange` the
/// grid (`branch` `"grid"`), else the totals per fishing mortality (`branch` `"FM_change"`).
/// Throws as R stops, and where R has no defined result.
#[wasm_bindgen(js_name = predictModThompBell, unchecked_return_type = "PredictModThompBell")]
pub fn predict_mod_thomp_bell(
    param: StockParamArg,
    options: Option<PredictModThompBellOptionsArg>,
) -> Result<JsValue, JsValue> {
    let param = stock_param_arg(&param.into())?;
    let options = thomp_bell_options_arg(&options.map_or(JsValue::UNDEFINED, JsValue::from))?;
    let result = core::predict_mod_thomp_bell(&param, &options).map_err(|e| core_error(&e))?;
    match &result {
        ThompBell::Grid(grid) => Ok(grid_object(grid)),
        ThompBell::FmChange(fm) => Ok(fm_object(fm)),
        _ => Err(invalid_argument(
            "predict_mod returned a result this version cannot convert",
        )),
    }
}
