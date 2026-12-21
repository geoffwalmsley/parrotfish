//! Mortality ([`parrotfish_core::mortality`]): `mEmpirical`, natural mortality from empirical
//! formulas (TropFishR's `M_empirical`); `catchCurve` and `catchCurveAge`, total mortality
//! from the catch curve of length and of age data (`catchCurve`); `zBevertonHolt` and
//! `zBevertonHoltAge`, total mortality from the mean length or age (`Z_BevertonHolt`,
//! [`beverton_holt`]); `powellWetherall`, `Linf` and Z/K from the Powell-Wetherall plot
//! (`powell_wetherall`, [`powell_wetherall`](mod@powell_wetherall)); `zCpue`, total mortality
//! from catch per unit of effort by age (`Z_CPUE`, [`z_cpue`](mod@z_cpue)); and `mStochThen`,
//! natural mortality of each resample of a bootstrapped growth analysis (`MstochThen`,
//! [`stoch_then`]).
//!
//! Each result is converted in one function (`m_empirical_object`, `catch_curve_object`
//! and the functions it calls, `line_object`, `ogive_object`, `rebinned_object`), so a
//! change of the core's result types changes one place.

pub mod beverton_holt;
pub mod boot;
pub mod powell_wetherall;
pub mod stoch_then;
pub mod z_cpue;

use chrono::NaiveDate;
use js_sys::{Array, Function, Object};
use ndarray::Array2;
use parrotfish_core::mortality::{
    self as core, AgeClasses, Catch, CatchCurve, CatchCurveGrowth, CatchCurveOptions,
    EmpiricalInputs, EmpiricalM, EmpiricalMethod, Rebinned, RegressionLine, RegressionPoints,
    SelectionOgive,
};
use wasm_bindgen::prelude::*;

use crate::convert;
use crate::error::{core_error, invalid_argument};

#[wasm_bindgen]
extern "C" {
    /// `EmpiricalMethod | readonly EmpiricalMethod[]` in TypeScript (`lib.rs`).
    #[wasm_bindgen(typescript_type = "EmpiricalMethod | readonly EmpiricalMethod[]")]
    pub type EmpiricalMethodArg;

    /// `MEmpiricalInputs` in TypeScript.
    #[wasm_bindgen(typescript_type = "MEmpiricalInputs")]
    pub type MEmpiricalInputsArg;

    /// `LfqData | CatchCurveData` in TypeScript.
    #[wasm_bindgen(typescript_type = "LfqData | CatchCurveData")]
    pub type CatchCurveDataArg;

    /// `CatchCurveAgeData` in TypeScript.
    #[wasm_bindgen(typescript_type = "CatchCurveAgeData")]
    pub type CatchCurveAgeDataArg;

    /// `CatchCurvePar` in TypeScript.
    #[wasm_bindgen(typescript_type = "CatchCurvePar")]
    pub type CatchCurveParArg;

    /// `CatchCurveOptions` in TypeScript.
    #[wasm_bindgen(typescript_type = "CatchCurveOptions")]
    pub type CatchCurveOptionsArg;
}

// ---- M_empirical ---------------------------------------------------------------------------

/// The inputs of `M_empirical`, by R's names.
const M_INPUTS: [&str; 12] = [
    "Linf",
    "Winf",
    "K_l",
    "K_w",
    "temp",
    "tmax",
    "tm50",
    "GSI",
    "Wdry",
    "Wwet",
    "Bl",
    "schooling",
];

/// `method`: one of R's method names, or an array of them.
fn methods(value: &JsValue) -> Result<Vec<EmpiricalMethod>, JsValue> {
    let names = if let Some(name) = value.as_string() {
        vec![name]
    } else {
        convert::string_vec(value, "method").map_err(|_| {
            invalid_argument("method must be a method name or an array of method names")
        })?
    };
    names
        .iter()
        .map(|name| {
            EmpiricalMethod::from_r_name(name).ok_or_else(|| {
                let all: Vec<&str> = EmpiricalMethod::ALL.iter().map(|m| m.r_name()).collect();
                invalid_argument(&format!(
                    "method: unknown method '{name}'; the methods are {}",
                    all.join(", ")
                ))
            })
        })
        .collect()
}

/// `M_empirical`'s inputs; those left out or `null` are R's `NULL`.
fn m_inputs(value: &JsValue) -> Result<EmpiricalInputs, JsValue> {
    const WHAT: &str = "mEmpirical's inputs";
    let mut i = EmpiricalInputs::default();
    let Some(object) = convert::options(value, &M_INPUTS, WHAT)? else {
        return Ok(i);
    };
    let number = |key: &str| convert::optional_number(&convert::get(&object, key, WHAT)?, key);
    i.linf = number("Linf")?;
    i.winf = number("Winf")?;
    i.k_l = number("K_l")?;
    i.k_w = number("K_w")?;
    i.temp = number("temp")?;
    i.tmax = number("tmax")?;
    i.tm50 = number("tm50")?;
    i.gsi = number("GSI")?;
    i.wdry = number("Wdry")?;
    i.wwet = number("Wwet")?;
    let bl = convert::get(&object, "Bl", WHAT)?;
    if !(bl.is_undefined() || bl.is_null()) {
        i.bl = Some(if bl.as_f64().is_some() {
            vec![convert::number_arg(&bl, "Bl")?]
        } else {
            convert::f64_vec(&bl, "Bl", true)?
        });
    }
    let schooling = convert::get(&object, "schooling", WHAT)?;
    if !schooling.is_undefined() {
        i.schooling = convert::boolean(&schooling, "schooling")?;
    }
    Ok(i)
}

/// R's matrix of estimates, `{ names, M }`, or Gislason's data frame, `{ Bl, Ml }`.
fn m_empirical_object(m: &EmpiricalM) -> JsValue {
    let object = Object::new();
    match m {
        EmpiricalM::Estimates(rows) => {
            let names: Array = rows
                .iter()
                .map(|r| r.name.map_or(JsValue::NULL, JsValue::from_str))
                .collect();
            let values: Vec<f64> = rows.iter().map(|r| r.m.unwrap_or(f64::NAN)).collect();
            convert::set(&object, "names", &names.into());
            convert::set(&object, "M", &convert::float64_array(&values));
        }
        EmpiricalM::SizeDependent { bl, ml } => {
            convert::set(&object, "Bl", &convert::float64_array(bl));
            convert::set(&object, "Ml", &convert::float64_array(ml));
        }
    }
    object.into()
}

/// Natural mortality from empirical formulas: TropFishR's `M_empirical(Linf, Winf, K_l, K_w,
/// temp, tmax, tm50, GSI, Wdry, Wwet, Bl, schooling, method)`, ported in
/// `parrotfish_core::mortality::m_empirical` (not `boot`).
///
/// `method` is a method name (`"Pauly_Linf"`, ...) or an array of them; `inputs` is `{ Linf,
/// Winf, K_l, K_w, temp, tmax, tm50, GSI, Wdry, Wwet, Bl, schooling }`, by R's names, each
/// left out or `null` for R's `NULL` (not given); `NaN` is R's `NA`. Returns R's matrix as
/// `{ names, M }` (`names` `null` for the rows of duplicated methods, `M` `NaN` where R's is
/// `NA`), or with `"Gislason"` R's data frame `{ Bl, Ml }`. Throws as R stops (a method
/// without an input it needs), and for an unknown method name.
#[wasm_bindgen(js_name = mEmpirical, unchecked_return_type = "MEstimates | SizeDependentM")]
pub fn m_empirical(
    method: EmpiricalMethodArg,
    inputs: Option<MEmpiricalInputsArg>,
) -> Result<JsValue, JsValue> {
    let method = methods(&method.into())?;
    let inputs = m_inputs(&inputs.map_or(JsValue::UNDEFINED, JsValue::from))?;
    let m = core::m_empirical(&inputs, &method).map_err(|e| core_error(&e))?;
    Ok(m_empirical_object(&m))
}

// ---- catchCurve: the arguments -------------------------------------------------------------

/// The catch as the core borrows it, owned: R's vector, matrix or data frame.
pub(crate) enum OwnedCatch {
    Vector(Vec<f64>),
    Matrix(Array2<f64>),
    Frame(Array2<f64>),
}

impl OwnedCatch {
    pub(crate) fn view(&self) -> Catch<'_> {
        match self {
            Self::Vector(v) => Catch::Vector(v),
            Self::Matrix(m) => Catch::Matrix(m.view()),
            Self::Frame(m) => Catch::Frame(m.view()),
        }
    }
}

/// The catch: a `Float64Array` or array of numbers (R's vector), a `Matrix` (R's matrix, a row
/// per class), or `{ columns }`, an array of columns (R's data frame).
pub(crate) fn catch_arg(value: &JsValue) -> Result<OwnedCatch, JsValue> {
    const WHAT: &str = "catch";
    if value.is_object()
        && !Array::is_array(value)
        && !value.is_instance_of::<js_sys::Float64Array>()
    {
        let columns = convert::get(value, "columns", WHAT)?;
        if columns.is_undefined() {
            return Ok(OwnedCatch::Matrix(convert::matrix_input(value, WHAT)?));
        }
        convert::options(value, &["columns"], WHAT)?;
        if !Array::is_array(&columns) {
            return Err(invalid_argument(
                "catch.columns must be an array of columns",
            ));
        }
        let columns: Vec<Vec<f64>> = Array::from(&columns)
            .iter()
            .enumerate()
            .map(|(j, c)| convert::f64_vec(&c, &format!("catch.columns[{j}]"), true))
            .collect::<Result<_, _>>()?;
        let rows = columns.first().map_or(0, Vec::len);
        if let Some(j) = columns.iter().position(|c| c.len() != rows) {
            return Err(invalid_argument(&format!(
                "catch.columns[{j}] has {} values, but catch.columns[0] {rows}",
                columns[j].len()
            )));
        }
        let m = Array2::from_shape_fn((rows, columns.len()), |(i, j)| columns[j][i]);
        return Ok(OwnedCatch::Frame(m));
    }
    Ok(OwnedCatch::Vector(convert::f64_vec(value, WHAT, true)?))
}

/// The length data: an `LfqData` (read through its `toArrays()`, so it stays the caller's), or
/// `{ midLengths, catch }`.
pub(crate) fn length_data(value: &JsValue) -> Result<(Vec<f64>, OwnedCatch), JsValue> {
    let data = length_data_with(value, false)?;
    Ok((data.mid_lengths, data.catch))
}

/// Length data with its sampling dates (R's `lfq` list: `midLengths`, `dates`, `catch`).
pub(crate) struct DatedLengthData {
    pub(crate) mid_lengths: Vec<f64>,
    /// `None` for R's `NULL`; any length, as in R.
    pub(crate) dates: Option<Vec<NaiveDate>>,
    pub(crate) catch: OwnedCatch,
}

/// The length data of an R `lfq` list that may have `dates`, as `lfqRaise` and `vpaLength`
/// take it: an `LfqData` (with its dates), or `{ midLengths, catch, dates }`, the dates
/// (R: `param$dates`) strings `YYYY-MM-DD`, left out or `null` for R's `NULL`, and of any
/// length, as in R.
pub(crate) fn dated_length_data(value: &JsValue) -> Result<DatedLengthData, JsValue> {
    length_data_with(value, true)
}

/// [`length_data`], and with `dated` the data's dates ([`dated_length_data`]).
fn length_data_with(value: &JsValue, dated: bool) -> Result<DatedLengthData, JsValue> {
    const WHAT: &str = "data";
    convert::object(value, WHAT)?;
    let to_arrays = convert::get(value, "toArrays", WHAT)?;
    if let Some(f) = to_arrays.dyn_ref::<Function>() {
        let arrays = f
            .call0(value)
            .map_err(|_| invalid_argument("data.toArrays() failed: is the LfqData freed?"))?;
        let mid_lengths = convert::f64_vec(
            &convert::get(&arrays, "midLengths", WHAT)?,
            "data.midLengths",
            false,
        )?;
        let dates = dated
            .then(|| convert::date_vec(&convert::get(&arrays, "dates", WHAT)?, "data.dates"))
            .transpose()?;
        let catch = convert::matrix_input(&convert::get(&arrays, "catch", WHAT)?, "data.catch")?;
        return Ok(DatedLengthData {
            mid_lengths,
            dates,
            catch: OwnedCatch::Matrix(catch),
        });
    }
    let keys: &[&str] = if dated {
        &["midLengths", "catch", "dates"]
    } else {
        &["midLengths", "catch"]
    };
    convert::options(value, keys, WHAT)?;
    let mid_lengths = convert::f64_vec(
        &convert::required(value, "midLengths", WHAT)?,
        "data.midLengths",
        true,
    )?;
    let dates = if dated {
        let dates = convert::get(value, "dates", WHAT)?;
        (!(dates.is_undefined() || dates.is_null()))
            .then(|| convert::date_vec(&dates, "data.dates"))
            .transpose()?
    } else {
        None
    };
    let catch = catch_arg(&convert::required(value, "catch", WHAT)?)?;
    Ok(DatedLengthData {
        mid_lengths,
        dates,
        catch,
    })
}

/// The ages: numbers, or text such as `"7+"`.
pub(crate) enum OwnedAges {
    Numeric(Vec<f64>),
    Labels(Vec<String>),
}

/// `age`: numbers (`NaN`, `null` or `undefined` where missing) or strings, R's text ages.
pub(crate) fn ages_arg(value: &JsValue) -> Result<OwnedAges, JsValue> {
    ages_named(value, "data.age")
}

/// The ages as [`ages_arg`] reads them, `what` naming them in errors.
pub(crate) fn ages_named(value: &JsValue, what: &str) -> Result<OwnedAges, JsValue> {
    if Array::is_array(value) {
        let array = Array::from(value);
        if array.length() > 0 && array.iter().all(|a| a.is_string()) {
            return Ok(OwnedAges::Labels(convert::string_vec(value, what)?));
        }
    }
    convert::f64_vec(value, what, true)
        .map(OwnedAges::Numeric)
        .map_err(|_| {
            invalid_argument(&format!(
                "{what} must be a Float64Array, an array of numbers or an array of strings"
            ))
        })
}

/// The names `par` takes: the growth parameters `catchCurve` passes to `VBGF`.
const CC_PARAMS: [&str; 5] = ["Linf", "K", "t0", "C", "ts"];

/// `catchCurve`'s growth parameters: `{ Linf, K, t0, C, ts }`, `Linf` and `K` NaN when left out
/// or `null` (which the core rejects, as R does), the others 0 (R's default). `tAnchor` and
/// `phiL`, which `catchCurve` does not use, are ignored, so the `par` of an ELEFAN fit can be
/// passed as it is; any other key is an error.
fn growth_arg(value: &JsValue) -> Result<CatchCurveGrowth, JsValue> {
    convert::object(value, "par")?;
    let object: &Object = value.unchecked_ref();
    let mut growth = CatchCurveGrowth::new(f64::NAN, f64::NAN);
    for key in Object::keys(object) {
        let key = key.as_string().unwrap_or_default();
        let slot = match key.as_str() {
            "Linf" => &mut growth.linf,
            "K" => &mut growth.k,
            "t0" => &mut growth.t0,
            "C" => &mut growth.c,
            "ts" => &mut growth.ts,
            "tAnchor" | "phiL" => continue,
            _ => {
                return Err(invalid_argument(&format!(
                    "par has no parameter '{key}'; the parameters are {}",
                    CC_PARAMS.join(", ")
                )));
            }
        };
        let what = format!("par.{key}");
        if let Some(v) = convert::optional_number(&convert::get(value, &key, "par")?, &what)? {
            *slot = v;
        }
    }
    Ok(growth)
}

/// The options of `catchCurve`, in camelCase.
const CC_OPTIONS: [&str; 7] = [
    "M",
    "catchColumns",
    "cumulative",
    "calcOgive",
    "regInt",
    "auto",
    "binSize",
];

/// A point or column number counted from 1, as R's, as a 0-based index.
fn r_number(value: &JsValue, what: &str) -> Result<usize, JsValue> {
    value
        .as_f64()
        .and_then(convert::to_whole_number)
        .filter(|&n| n >= 1)
        .map(|n| n - 1)
        .ok_or_else(|| {
            invalid_argument(&format!(
                "{what} must be whole numbers of at least 1 (counted from 1, as in R), got {}",
                value
                    .as_f64()
                    .map_or_else(|| "not a number".into(), |v| v.to_string())
            ))
        })
}

/// `catchColumns`: a column number or an array of them, counted from 1 as in R, as 0-based
/// indices; `None` (left out or `null`) is R's `NA`.
pub(crate) fn catch_columns_arg(value: Option<JsValue>) -> Result<Option<Vec<usize>>, JsValue> {
    match value {
        None => Ok(None),
        Some(v) if v.as_f64().is_some() => Ok(Some(vec![r_number(&v, "catchColumns")?])),
        Some(v) if Array::is_array(&v) => Ok(Some(
            Array::from(&v)
                .iter()
                .map(|c| r_number(&c, "catchColumns"))
                .collect::<Result<_, _>>()?,
        )),
        Some(_) => Err(invalid_argument(
            "catchColumns must be a column number or an array of them",
        )),
    }
}

/// `regInt`: `[first, last]`, or an array of them, one per regression line, counted from 1.
fn reg_int_arg(value: &JsValue) -> Result<Vec<(usize, usize)>, JsValue> {
    const SHAPE: &str = "regInt must be [first, last] or an array of [first, last]";
    if !Array::is_array(value) {
        return Err(invalid_argument(SHAPE));
    }
    let array = Array::from(value);
    let pair = |p: &JsValue| -> Result<(usize, usize), JsValue> {
        let p = Array::from(p);
        if p.length() != 2 {
            return Err(invalid_argument(SHAPE));
        }
        Ok((
            r_number(&p.get(0), "regInt")?,
            r_number(&p.get(1), "regInt")?,
        ))
    };
    if array.length() == 2 && !Array::is_array(&array.get(0)) {
        return Ok(vec![pair(value)?]);
    }
    array
        .iter()
        .map(|p| {
            if Array::is_array(&p) {
                pair(&p)
            } else {
                Err(invalid_argument(SHAPE))
            }
        })
        .collect()
}

/// `catchCurve`'s options; those left out take R's defaults, and `null` is R's `NA` (or
/// `NULL`).
fn options_arg(value: &JsValue) -> Result<CatchCurveOptions, JsValue> {
    const WHAT: &str = "catchCurve's options";
    let object = convert::options(value, &CC_OPTIONS, WHAT)?;
    let get = |key: &str| match &object {
        Some(o) => convert::get(o, key, WHAT),
        None => Ok(JsValue::UNDEFINED),
    };
    let present = |key: &str| get(key).map(|v| (!(v.is_undefined() || v.is_null())).then_some(v));
    let flag = |key: &str| match get(key)? {
        v if v.is_undefined() => Ok(false),
        v => convert::boolean(&v, key),
    };
    let auto = flag("auto")?;
    let points = match (present("regInt")?, auto) {
        (Some(_), true) => {
            return Err(invalid_argument(
                "give regInt or auto: true, not both (R would check regInt, then use auto)",
            ));
        }
        (Some(r), false) => RegressionPoints::Lines(reg_int_arg(&r)?),
        (None, true) => RegressionPoints::Auto,
        (None, false) => {
            return Err(invalid_argument(
                "choose the points of the regression line: regInt, or auto: true (R would ask \
                 for them on a plot)",
            ));
        }
    };
    let catch_columns = catch_columns_arg(present("catchColumns")?)?;
    Ok(CatchCurveOptions {
        catch_columns,
        cumulative: flag("cumulative")?,
        calc_ogive: flag("calcOgive")?,
        points,
        m: convert::optional_number(&get("M")?, "M")?,
        bin_size: convert::optional_number(&get("binSize")?, "binSize")?,
    })
}

// ---- catchCurve: the result ----------------------------------------------------------------

/// A regression line as an object.
fn line_object(line: &RegressionLine) -> JsValue {
    let object = Object::new();
    let reg_int: Array = line
        .points
        .iter()
        .map(|&p| convert::number(p + 1))
        .collect();
    let set = |key: &str, v: f64| convert::set(&object, key, &JsValue::from_f64(v));
    convert::set(&object, "regInt", &reg_int.into());
    set("intercept", line.intercept);
    set("slope", line.slope);
    set("seSlope", line.se_slope);
    set("rSquared", line.fit.r_squared);
    convert::set(
        &object,
        "dfResidual",
        &convert::number(line.fit.df_residual),
    );
    set("Z", line.z);
    set("se", line.se);
    let ci = Array::of2(
        &JsValue::from_f64(line.conf_int[0]),
        &JsValue::from_f64(line.conf_int[1]),
    );
    convert::set(&object, "confidenceInt", &ci.into());
    convert::set(
        &object,
        "FM",
        &line.fm.map_or(JsValue::NULL, JsValue::from_f64),
    );
    object.into()
}

/// The selection ogive as an object: `L50`, `L75` and `L95` `null` for age data (R's result has
/// no such elements), and `warning` R's warning when the ogive could not be estimated, else
/// `null`.
fn ogive_object(o: &SelectionOgive) -> JsValue {
    let object = Object::new();
    let set = |key: &str, v: f64| convert::set(&object, key, &JsValue::from_f64(v));
    set("intercept", o.intercept);
    set("T1", o.t1);
    set("T2", o.t2);
    convert::set(&object, "Sobs", &convert::float64_array(&o.sobs));
    convert::set(&object, "ln_1_S_1", &convert::float64_array(&o.ln_1_s_1));
    convert::set(&object, "Sest", &convert::float64_array(&o.sest));
    set("t50", o.t50);
    set("t75", o.t75);
    set("t95", o.t95);
    let optional = |v: Option<f64>| v.map_or(JsValue::NULL, JsValue::from_f64);
    convert::set(&object, "L50", &optional(o.l50));
    convert::set(&object, "L75", &optional(o.l75));
    convert::set(&object, "L95", &optional(o.l95));
    convert::set(
        &object,
        "warning",
        &o.warning().map_or(JsValue::NULL, JsValue::from_str),
    );
    object.into()
}

/// The re-binned classes and catch: the catch a `Float64Array` if R's was a vector, else a
/// `Matrix`.
fn rebinned_object(rb: &Rebinned) -> JsValue {
    let object = Object::new();
    convert::set(
        &object,
        "midLengths",
        &convert::float64_array(&rb.mid_lengths),
    );
    let catch = if rb.vector {
        let v: Vec<f64> = rb.catch.iter().copied().collect();
        convert::float64_array(&v)
    } else {
        convert::matrix(rb.catch.view())
    };
    convert::set(&object, "catch", &catch);
    object.into()
}

/// The catch curve as an object.
fn catch_curve_object(cc: &CatchCurve) -> JsValue {
    let object = Object::new();
    convert::set(&object, "x", &convert::float64_array(&cc.x));
    convert::set(&object, "y", &convert::float64_array(&cc.y));
    let lines: Array = cc.lines.iter().map(line_object).collect();
    convert::set(&object, "lines", &lines.into());
    convert::set(
        &object,
        "ogive",
        &cc.ogive.as_ref().map_or(JsValue::NULL, ogive_object),
    );
    convert::set(
        &object,
        "rebinned",
        &cc.rebinned.as_ref().map_or(JsValue::NULL, rebinned_object),
    );
    object.into()
}

// ---- catchCurve ----------------------------------------------------------------------------

/// Total mortality from the length-converted catch curve: TropFishR's `catchCurve(param,
/// catch_columns, cumulative, calc_ogive, reg_int, reg_num, auto, binSize)` for
/// length-frequency data, ported in `parrotfish_core::mortality::catch_curve` (not the plot,
/// the interactive choice of points or `boot`).
///
/// `data` is an `LfqData` (its catch matrix; it is not consumed) or `{ midLengths, catch }`,
/// the catch a `Float64Array` or array (R's vector), a `Matrix` (R's matrix) or `{ columns }`
/// (R's data frame). `par` is `{ Linf, K, t0, C, ts }` (`CatchCurvePar`; `tAnchor` and `phiL`
/// ignored). `options` is `{ M, catchColumns, cumulative, calcOgive, regInt, auto, binSize }`
/// (`CatchCurveOptions`), the points and columns counted from 1 as in R; one of `regInt` and
/// `auto` is needed. Returns `{ x, y, lines, ogive, rebinned }` (`CatchCurve`). Throws as R
/// stops, and for what R has no defined result for (TECHNICAL.md, "Input validation").
#[wasm_bindgen(js_name = catchCurve, unchecked_return_type = "CatchCurve")]
pub fn catch_curve(
    data: CatchCurveDataArg,
    par: CatchCurveParArg,
    options: Option<CatchCurveOptionsArg>,
) -> Result<JsValue, JsValue> {
    let (mid_lengths, catch) = length_data(&data.into())?;
    let growth = growth_arg(&par.into())?;
    let options = options_arg(&options.map_or(JsValue::UNDEFINED, JsValue::from))?;
    let cc = core::catch_curve(&mid_lengths, catch.view(), &growth, &options)
        .map_err(|e| core_error(&e))?;
    Ok(catch_curve_object(&cc))
}

/// Total mortality from the catch curve of age composition data: TropFishR's `catchCurve` with
/// `param$age`, ported in `parrotfish_core::mortality::catch_curve_age`.
///
/// `data` is `{ age, catch }`: the ages numbers or strings (`"7+"`: R reads the text up to a
/// `+`), the catch as `catchCurve` takes it (a matrix without `catchColumns` gives the catch
/// curve with constant parameter system). `options` as `catchCurve`'s (`binSize` stops, as in
/// R). Returns a `CatchCurve` whose `rebinned` is `null`, and whose `ogive`, with `calcOgive`,
/// has `t50` to `t95` but `L50`, `L75` and `L95` `null` (R has no growth parameters for age
/// data). Throws as R stops.
#[wasm_bindgen(js_name = catchCurveAge, unchecked_return_type = "CatchCurve")]
pub fn catch_curve_age(
    data: CatchCurveAgeDataArg,
    options: Option<CatchCurveOptionsArg>,
) -> Result<JsValue, JsValue> {
    let data: JsValue = data.into();
    convert::object(&data, "data")?;
    convert::options(&data, &["age", "catch"], "data")?;
    let ages = ages_arg(&convert::required(&data, "age", "data")?)?;
    let catch = catch_arg(&convert::required(&data, "catch", "data")?)?;
    let options = options_arg(&options.map_or(JsValue::UNDEFINED, JsValue::from))?;
    let cc = match &ages {
        OwnedAges::Numeric(a) => {
            core::catch_curve_age(AgeClasses::Numeric(a), catch.view(), &options)
        }
        OwnedAges::Labels(labels) => {
            let labels: Vec<&str> = labels.iter().map(String::as_str).collect();
            core::catch_curve_age(AgeClasses::Labels(&labels), catch.view(), &options)
        }
    }
    .map_err(|e| core_error(&e))?;
    Ok(catch_curve_object(&cc))
}
