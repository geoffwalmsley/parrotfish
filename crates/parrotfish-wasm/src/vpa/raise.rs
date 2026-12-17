//! `lfqRaise`: raising length-frequency samples to the total catch, TropFishR's `lfqRaise`
//! ([`parrotfish_core::vpa::lfq_raise`]); and the conversions of `landings`, `sampleWeight`
//! and the raising table that `vpaLength` shares.

use js_sys::{Array, ArrayBuffer, Object};
use parrotfish_core::vpa::{
    self as core, LwUnit, PerGroup, RaiseBy, RaiseOptions, RaisedCatch, Raising,
};
use wasm_bindgen::prelude::*;

use super::{LfqRaiseDataArg, lw_unit_arg};
use crate::convert;
use crate::error::{core_error, invalid_argument};
use crate::mortality::dated_length_data;

#[wasm_bindgen]
extern "C" {
    /// `PerGroup` in TypeScript.
    #[wasm_bindgen(typescript_type = "PerGroup")]
    pub type PerGroupArg;

    /// `LfqRaiseOptions` in TypeScript.
    #[wasm_bindgen(typescript_type = "LfqRaiseOptions")]
    pub type LfqRaiseOptionsArg;
}

/// `landings` or `sampleWeight`: one value per sample or year. A number is one value; a
/// `Float64Array` or an array of numbers R's unnamed vector; any other object R's named
/// vector, its keys the names (`{ "2016": 240000 }`), in the order JavaScript lists them.
/// `null` and `undefined` values are missing (NaN, R's `NA`).
pub(crate) fn per_group_arg(value: &JsValue, what: &str) -> Result<PerGroup, JsValue> {
    if let Some(v) = value.as_f64() {
        return Ok(PerGroup::new(vec![v]));
    }
    if Array::is_array(value) || ArrayBuffer::is_view(value) {
        return Ok(PerGroup::new(convert::f64_vec(value, what, true)?));
    }
    if !value.is_object() {
        return Err(invalid_argument(&format!(
            "{what} must be a number, a Float64Array, an array of numbers, or an object of \
             numbers by name"
        )));
    }
    let object: &Object = value.unchecked_ref();
    let pairs = Object::entries(object)
        .iter()
        .map(|entry| {
            let entry: Array = entry.unchecked_into();
            let name = entry.get(0).as_string().unwrap_or_default();
            let v = entry.get(1);
            match v.as_f64() {
                Some(v) => Ok((name, v)),
                None if v.is_null() || v.is_undefined() => Ok((name, f64::NAN)),
                None => Err(invalid_argument(&format!(
                    "{what}.{name} must be a number, null or undefined"
                ))),
            }
        })
        .collect::<Result<Vec<_>, JsValue>>()?;
    Ok(PerGroup::named(pairs))
}

/// `by` (`raiseBy` in `VPA`): R's `"sample"` (the default, when left out) or `"year"`, as the
/// core reads them; any other throws `UnknownRaiseBy`.
pub(crate) fn raise_by_arg(value: Option<&str>) -> Result<RaiseBy, JsValue> {
    value.map_or(Ok(RaiseBy::Sample), |by| {
        by.parse().map_err(|e| core_error(&e))
    })
}

/// R's `raising` data frame as an object of its columns: `by`, the name of R's first column
/// (`"sample"` or `"year"`), `group`, that column, and `landings`, `sampleWeight`, `estimated`
/// (one value: R's column repeats it) and `factor`.
pub(crate) fn raising_object(raising: &Raising) -> JsValue {
    let object = Object::new();
    convert::set(&object, "by", &raising.by.r_name().into());
    let group: Array = raising.group.iter().map(|g| JsValue::from_str(g)).collect();
    convert::set(&object, "group", &group.into());
    convert::set(
        &object,
        "landings",
        &convert::float64_array(&raising.landings),
    );
    convert::set(
        &object,
        "sampleWeight",
        &convert::float64_array(&raising.sample_weight),
    );
    convert::set(&object, "estimated", &raising.estimated.into());
    convert::set(&object, "factor", &convert::float64_array(&raising.factor));
    object.into()
}

/// The options of `lfqRaise`, in camelCase.
const OPTIONS: [&str; 5] = ["sampleWeight", "by", "a", "b", "LWUnit"];

/// Raises length-frequency samples to the total catch: TropFishR's `lfqRaise(lfq, landings,
/// sampleWeight, by, a, b, LW_unit)`, ported in `parrotfish_core::vpa::lfq_raise`.
///
/// `data` is an `LfqData` (not consumed) or `{ midLengths, catch, dates }` (`LfqRaiseData`:
/// the catch a vector, one sample, a `Matrix`, a column per sample, or `{ columns }`; the
/// dates, `YYYY-MM-DD`, left out or `null` for R's `NULL`). `landings` (`PerGroup`) is the
/// total landings in kg, one value per sample or year: a number, an array, or an object of
/// numbers by name (R's named vector), which by year are matched to the years by name.
/// `options` is `{ sampleWeight, by, a, b, LWUnit }` (`LfqRaiseOptions`), R's defaults when
/// left out; `a`, `b` and `LWUnit` are used only when the sample weights are estimated (no
/// `sampleWeight`), as in R, so another `LWUnit` throws only then. Returns `Raised`: the raised `catch` (a `Float64Array` for a
/// catch vector, else a `Matrix`) and the `raising` table. Throws as R stops.
#[wasm_bindgen(js_name = lfqRaise, unchecked_return_type = "Raised")]
pub fn lfq_raise(
    data: LfqRaiseDataArg,
    landings: PerGroupArg,
    options: Option<LfqRaiseOptionsArg>,
) -> Result<JsValue, JsValue> {
    const WHAT: &str = "lfqRaise's options";
    let data = dated_length_data(&data.into())?;
    let landings = per_group_arg(&landings.into(), "landings")?;
    let options = options.map_or(JsValue::UNDEFINED, JsValue::from);
    let object = convert::options(&options, &OPTIONS, WHAT)?;
    let get = |key: &str| match &object {
        Some(o) => convert::get(o, key, WHAT),
        None => Ok(JsValue::UNDEFINED),
    };
    let present = |key: &str| get(key).map(|v| (!(v.is_undefined() || v.is_null())).then_some(v));
    let text = |key: &str| {
        present(key)?
            .map(|v| convert::string(&v, &format!("options.{key}")))
            .transpose()
    };
    let number = |key: &str| convert::optional_number(&get(key)?, &format!("options.{key}"));
    let sample_weight = present("sampleWeight")?
        .map(|w| per_group_arg(&w, "options.sampleWeight"))
        .transpose()?;
    let options = RaiseOptions {
        landings,
        by: raise_by_arg(text("by")?.as_deref())?,
        a: number("a")?,
        b: number("b")?,
        // lwUnitA() runs only when the sample weights are estimated
        lw_unit: match sample_weight {
            None => lw_unit_arg(text("LWUnit")?.as_deref())?,
            Some(_) => LwUnit::Kg,
        },
        sample_weight,
    };
    let raised = core::lfq_raise(
        &data.mid_lengths,
        data.dates.as_deref(),
        data.catch.view(),
        &options,
    )
    .map_err(|e| core_error(&e))?;
    let object = Object::new();
    let catch = match &raised.catch {
        RaisedCatch::Vector(v) => convert::float64_array(v),
        RaisedCatch::Matrix(m) => convert::matrix(m.view()),
    };
    convert::set(&object, "catch", &catch);
    convert::set(&object, "raising", &raising_object(&raised.raising));
    Ok(object.into())
}
