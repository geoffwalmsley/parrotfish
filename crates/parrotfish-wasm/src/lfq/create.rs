//! `lfqCreate`: length-frequency data from individual length measurements, and the long CSV
//! layout they are read from.

use js_sys::{Array, Object};
use parrotfish_core::lfq::{self, CreateOptions, LengthUnit, Measurements};
use wasm_bindgen::prelude::*;

use super::LfqData;
use crate::convert;
use crate::error::{core_error, invalid_argument};

#[wasm_bindgen]
extern "C" {
    /// `MeasurementsInput` in TypeScript (`lib.rs`), checked when converted.
    #[wasm_bindgen(typescript_type = "MeasurementsInput")]
    pub type MeasurementsArg;

    /// `LfqCreateOptions` in TypeScript (`lib.rs`), checked when converted.
    #[wasm_bindgen(typescript_type = "LfqCreateOptions")]
    pub type LfqCreateOptionsArg;
}

/// The options of `lfqCreate`: TropFishR's arguments, in camelCase.
const KEYS: [&str; 5] = [
    "binSize",
    "lmin",
    "lengthUnit",
    "plusGroup",
    "aggregateDates",
];

/// Bins individual length measurements into length-frequency data: TropFishR's
/// `lfqCreate(data, Lname, Dname, Fname, bin_size, Lmin = Lmin, length_unit, plus_group,
/// aggregate_dates)`, ported in `parrotfish_core::lfq::lfq_create`.
///
/// `measurements` is `{ lengths, dates, frequencies }`, the columns of R's `data` (`Lname`,
/// `Dname`, `Fname`): one length and date per measurement, `NaN` or `null` where missing, and
/// optionally how many fish each stands for (each counts once without). What
/// `readMeasurementsCsv` returns. `options` is `{ binSize, lmin, lengthUnit, plusGroup,
/// aggregateDates }` (R: `bin_size`, default 1; `Lmin`, 0; `length_unit`, `"cm"`; `plus_group =
/// c(TRUE, <mid-length>)`, none; `aggregate_dates`, `false`). Returns an `LfqData`. Throws as
/// R stops, and for what R has no sensible result for (TECHNICAL.md, "Input validation").
#[wasm_bindgen(js_name = lfqCreate)]
pub fn lfq_create(
    measurements: MeasurementsArg,
    options: Option<LfqCreateOptionsArg>,
) -> Result<LfqData, JsValue> {
    let data = read_measurements(&measurements.into())?;
    let options = read_options(&options.map_or(JsValue::UNDEFINED, JsValue::from))?;
    lfq::lfq_create(&data, &options)
        .map(|inner| LfqData { inner })
        .map_err(|e| core_error(&e))
}

/// `{ lengths, dates, frequencies }`: lengths and frequencies `NaN`, `null` or `undefined`
/// where missing, dates `YYYY-MM-DD` or `null`; `frequencies` may be left out or `null`.
fn read_measurements(value: &JsValue) -> Result<Measurements, JsValue> {
    const WHAT: &str = "the measurements";
    convert::object(value, WHAT)?;
    convert::options(value, &["lengths", "dates", "frequencies"], WHAT)?;
    let frequencies = convert::get(value, "frequencies", WHAT)?;
    Ok(Measurements {
        lengths: convert::f64_vec(&convert::required(value, "lengths", WHAT)?, "lengths", true)?,
        dates: convert::optional_date_vec(&convert::required(value, "dates", WHAT)?, "dates")?,
        frequencies: if frequencies.is_undefined() || frequencies.is_null() {
            None
        } else {
            Some(convert::f64_vec(&frequencies, "frequencies", true)?)
        },
    })
}

/// `lfqCreate`'s options, with TropFishR's defaults for those left out.
fn read_options(value: &JsValue) -> Result<CreateOptions, JsValue> {
    const WHAT: &str = "lfqCreate's options";
    let mut o = CreateOptions::default();
    let Some(object) = convert::options(value, &KEYS, WHAT)? else {
        return Ok(o);
    };
    let given =
        |key: &str| convert::get(&object, key, WHAT).map(|v| (!v.is_undefined()).then_some(v));
    if let Some(v) = given("binSize")? {
        o.bin_size = convert::number_arg(&v, "binSize")?;
    }
    if let Some(v) = given("lmin")? {
        o.lmin = convert::number_arg(&v, "lmin")?;
    }
    if let Some(v) = given("lengthUnit")? {
        o.length_unit = match convert::string(&v, "lengthUnit")?.as_str() {
            "cm" => LengthUnit::Cm,
            "mm" => LengthUnit::Mm,
            "m" => LengthUnit::M,
            other => {
                return Err(invalid_argument(&format!(
                    "lengthUnit must be \"cm\", \"mm\" or \"m\", got \"{other}\""
                )));
            }
        };
    }
    if let Some(v) = given("aggregateDates")? {
        o.aggregate_dates = convert::boolean(&v, "aggregateDates")?;
    }
    o.plus_group = plus_group(&convert::get(&object, "plusGroup", WHAT)?)?;
    Ok(o)
}

/// A plus group (R: `plus_group`): a mid-length, or `false`, `null` or `undefined` for none
/// (R's default `FALSE`). `true`, R's interactive plus group, is not ported.
pub(super) fn plus_group(value: &JsValue) -> Result<Option<f64>, JsValue> {
    if value.is_undefined() || value.is_null() || value.as_bool() == Some(false) {
        return Ok(None);
    }
    if value.as_bool() == Some(true) {
        return Err(invalid_argument(
            "plusGroup: true, which asks for the plus group on R's console, is not ported; \
             give the mid-length of the plus group",
        ));
    }
    value
        .as_f64()
        .map(Some)
        .ok_or_else(|| invalid_argument("plusGroup must be a mid-length (a number), false or null"))
}

/// Reads individual length measurements from CSV text in the long layout: a header naming
/// the columns `date` (`YYYY-MM-DD`), `length` and, optionally, `frequency`, in any order
/// (other columns are ignored), then one row per measurement; empty cells, `NA` and `NaN` are
/// missing. Returns `{ lengths, dates, frequencies }` (TypeScript: `Measurements`), what
/// `lfqCreate` takes: `NaN` where a length or frequency is missing, `null` where a date is,
/// and `frequencies` `null` without a `frequency` column. The values are checked by
/// `lfqCreate`, which drops the rows with a missing date or length, as R's `lfqCreate` does.
#[wasm_bindgen(js_name = readMeasurementsCsv, unchecked_return_type = "Measurements")]
pub fn read_measurements_csv(
    #[wasm_bindgen(unchecked_param_type = "string")] text: JsValue,
) -> Result<JsValue, JsValue> {
    let text = convert::string(&text, "the CSV text")?;
    let data = Measurements::from_csv_str(&text).map_err(|e| core_error(&e))?;
    let object = Object::new();
    convert::set(&object, "lengths", &convert::float64_array(&data.lengths));
    let dates: Array = data
        .dates
        .iter()
        .map(|d| d.map_or(JsValue::NULL, |d| convert::format_date(d).into()))
        .collect();
    convert::set(&object, "dates", &dates.into());
    let frequencies = data
        .frequencies
        .as_deref()
        .map_or(JsValue::NULL, convert::float64_array);
    convert::set(&object, "frequencies", &frequencies);
    Ok(object.into())
}
