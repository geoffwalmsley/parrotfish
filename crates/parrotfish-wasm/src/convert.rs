//! Conversions between JavaScript values and Rust: arrays, matrices, whole numbers, dates and
//! options objects. Every check of a JavaScript argument's type or range fails with an
//! `"InvalidArgument"` error that names the argument.

use chrono::NaiveDate;
use js_sys::{Array, Float64Array, Object, Reflect};
use ndarray::{Array2, ArrayView2};
use wasm_bindgen::{JsCast, JsValue};

use crate::error::invalid_argument;

/// `{ data: Float64Array, shape: [rows, columns] }`, row-major (TypeScript: `Matrix`).
pub fn matrix(values: ArrayView2<'_, f64>) -> JsValue {
    let (rows, cols) = values.dim();
    // `iter()` visits the elements in logical (row-major) order, whatever the memory layout.
    let data: Vec<f64> = values.iter().copied().collect();
    let object = Object::new();
    set(&object, "data", &Float64Array::from(data.as_slice()).into());
    set(&object, "shape", &shape(rows, cols).into());
    object.into()
}

/// `[rows, columns]`.
fn shape(rows: usize, cols: usize) -> Array {
    Array::of2(&number(rows), &number(cols))
}

/// A count or index as a JavaScript number. Exact: `usize` is 32 bits on wasm32, and a
/// double holds every integer up to 2^53.
#[allow(clippy::cast_precision_loss)]
pub fn number(n: usize) -> JsValue {
    JsValue::from_f64(n as f64)
}

/// Sets a property of an object built here, which cannot fail.
pub fn set(object: &Object, key: &str, value: &JsValue) {
    let _ = Reflect::set(object, &key.into(), value);
}

/// A property of an object; `undefined` if it has none.
pub fn get(object: &JsValue, key: &str, what: &str) -> Result<JsValue, JsValue> {
    Reflect::get(object, &key.into())
        .map_err(|_| invalid_argument(&format!("cannot read {what}.{key}")))
}

/// An object of options: its own keys must all be among `allowed`, so a misspelt option
/// fails instead of being ignored. `undefined` and `null` are no options.
pub fn options(value: &JsValue, allowed: &[&str], what: &str) -> Result<Option<Object>, JsValue> {
    if value.is_undefined() || value.is_null() {
        return Ok(None);
    }
    if !value.is_object() || Array::is_array(value) {
        return Err(invalid_argument(&format!("{what} must be an object")));
    }
    let object: Object = value.clone().unchecked_into();
    for key in Object::keys(&object) {
        let key = key.as_string().unwrap_or_default();
        if !allowed.contains(&key.as_str()) {
            return Err(invalid_argument(&format!(
                "{what} has no option '{key}'; the options are {}",
                allowed.join(", ")
            )));
        }
    }
    Ok(Some(object))
}

/// The value of a required property of an object.
pub fn required(object: &JsValue, key: &str, what: &str) -> Result<JsValue, JsValue> {
    let value = get(object, key, what)?;
    if value.is_undefined() {
        return Err(invalid_argument(&format!("{what}.{key} is missing")));
    }
    Ok(value)
}

/// An object argument (not `null`, not an array).
pub fn object(value: &JsValue, what: &str) -> Result<(), JsValue> {
    if value.is_object() && !Array::is_array(value) {
        Ok(())
    } else {
        Err(invalid_argument(&format!("{what} must be an object")))
    }
}

/// A `Float64Array`, or an array of numbers. With `missing_as_nan`, `null` and `undefined`
/// elements are missing values (NaN); otherwise every element must be a number.
pub fn f64_vec(value: &JsValue, what: &str, missing_as_nan: bool) -> Result<Vec<f64>, JsValue> {
    if let Some(typed) = value.dyn_ref::<Float64Array>() {
        return Ok(typed.to_vec());
    }
    if !Array::is_array(value) {
        return Err(invalid_argument(&format!(
            "{what} must be a Float64Array or an array of numbers"
        )));
    }
    let array: &Array = value.unchecked_ref();
    array
        .iter()
        .enumerate()
        .map(|(i, element)| match element.as_f64() {
            Some(v) => Ok(v),
            None if missing_as_nan && (element.is_null() || element.is_undefined()) => Ok(f64::NAN),
            None => Err(invalid_argument(&format!(
                "{what}[{i}] must be a number{}",
                if missing_as_nan {
                    ", null or undefined"
                } else {
                    ""
                }
            ))),
        })
        .collect()
}

/// An array of strings.
pub fn string_vec(value: &JsValue, what: &str) -> Result<Vec<String>, JsValue> {
    if !Array::is_array(value) {
        return Err(invalid_argument(&format!(
            "{what} must be an array of strings"
        )));
    }
    let array: &Array = value.unchecked_ref();
    array
        .iter()
        .enumerate()
        .map(|(i, element)| {
            element
                .as_string()
                .ok_or_else(|| invalid_argument(&format!("{what}[{i}] must be a string")))
        })
        .collect()
}

/// A string argument.
pub fn string(value: &JsValue, what: &str) -> Result<String, JsValue> {
    value
        .as_string()
        .ok_or_else(|| invalid_argument(&format!("{what} must be a string")))
}

/// A boolean argument.
pub fn boolean(value: &JsValue, what: &str) -> Result<bool, JsValue> {
    value
        .as_bool()
        .ok_or_else(|| invalid_argument(&format!("{what} must be true or false")))
}

/// A number argument: any JavaScript number, `NaN` (R's `NA`) and infinities included.
pub fn number_arg(value: &JsValue, what: &str) -> Result<f64, JsValue> {
    value.as_f64().ok_or_else(|| {
        invalid_argument(&format!("{what} must be a number, got {}", describe(value)))
    })
}

/// An optional number: `undefined` and `null` (R's `NULL`) are `None`.
pub fn optional_number(value: &JsValue, what: &str) -> Result<Option<f64>, JsValue> {
    if value.is_undefined() || value.is_null() {
        Ok(None)
    } else {
        number_arg(value, what).map(Some)
    }
}

/// A whole number from -2^31 to 2^31 - 1, as R's `set.seed` takes (an R integer; -2^31 is
/// R's `NA`, which the core rejects).
pub fn integer(value: &JsValue, what: &str) -> Result<i32, JsValue> {
    value.as_f64().and_then(to_integer).ok_or_else(|| {
        invalid_argument(&format!(
            "{what} must be a whole number from -2147483648 to 2147483647, got {}",
            describe(value)
        ))
    })
}

/// A number that is a whole number in `i32`'s range, as an `i32`.
pub fn to_integer(v: f64) -> Option<i32> {
    if !(v >= f64::from(i32::MIN) && v <= f64::from(i32::MAX) && v.fract() == 0.0) {
        return None;
    }
    // In range and whole, so exact.
    #[allow(clippy::cast_possible_truncation)]
    let n = v as i32;
    Some(n)
}

/// A `Float64Array` copy of a slice.
pub fn float64_array(values: &[f64]) -> JsValue {
    Float64Array::from(values).into()
}

/// A whole-number argument (a count or a size), at least 0.
pub fn whole_number(value: &JsValue, what: &str) -> Result<usize, JsValue> {
    value.as_f64().and_then(to_whole_number).ok_or_else(|| {
        invalid_argument(&format!(
            "{what} must be a whole number of at least 0, got {}",
            describe(value)
        ))
    })
}

/// A number that is a whole number from 0 to 2^32 - 1, as a `usize`.
pub fn to_whole_number(v: f64) -> Option<usize> {
    if !(v >= 0.0 && v <= f64::from(u32::MAX) && v.fract() == 0.0) {
        return None;
    }
    // In range and whole, so exact.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let n = v as u32;
    usize::try_from(n).ok()
}

/// A short description of a JavaScript value, for messages.
fn describe(value: &JsValue) -> String {
    match (value.as_f64(), value.as_string()) {
        (Some(v), _) => v.to_string(),
        (_, Some(s)) => format!("'{s}'"),
        _ if value.is_undefined() => "undefined".into(),
        _ if value.is_null() => "null".into(),
        _ => value.js_typeof().as_string().unwrap_or_default(),
    }
}

/// A matrix argument, `{ data, shape: [rows, columns] }`, data row-major (TypeScript:
/// `MatrixInput`); missing values as NaN, `null` or `undefined`.
pub fn matrix_input(value: &JsValue, what: &str) -> Result<Array2<f64>, JsValue> {
    object(value, what)?;
    let data = f64_vec(
        &required(value, "data", what)?,
        &format!("{what}.data"),
        true,
    )?;
    let shape_value = required(value, "shape", what)?;
    let shape_what = format!("{what}.shape");
    let dims = f64_vec(&shape_value, &shape_what, false)?;
    let [rows, cols] = dims[..] else {
        return Err(invalid_argument(&format!(
            "{shape_what} must be [rows, columns]"
        )));
    };
    let wrong = |v| invalid_argument(&format!("{shape_what} must be whole numbers, got {v}"));
    let rows = to_whole_number(rows).ok_or_else(|| wrong(rows))?;
    let cols = to_whole_number(cols).ok_or_else(|| wrong(cols))?;
    if rows.checked_mul(cols) != Some(data.len()) {
        return Err(invalid_argument(&format!(
            "{what}.data has {} values, but its shape is [{rows}, {cols}]",
            data.len()
        )));
    }
    Array2::from_shape_vec((rows, cols), data)
        .map_err(|e| invalid_argument(&format!("{what}: {e}")))
}

/// A date argument, a string `YYYY-MM-DD`.
pub fn date_arg(value: &JsValue, what: &str) -> Result<NaiveDate, JsValue> {
    let text = string(value, what)?;
    parse_date(&text).ok_or_else(|| {
        invalid_argument(&format!(
            "{what} must be a date as YYYY-MM-DD, got '{text}'"
        ))
    })
}

/// An array of dates, strings `YYYY-MM-DD` (sampling dates).
pub fn date_vec(value: &JsValue, what: &str) -> Result<Vec<NaiveDate>, JsValue> {
    string_vec(value, what)?
        .iter()
        .enumerate()
        .map(|(i, s)| {
            parse_date(s).ok_or_else(|| {
                invalid_argument(&format!(
                    "{what}[{i}]: '{s}' is not a date in the form YYYY-MM-DD"
                ))
            })
        })
        .collect()
}

/// An array of dates, strings `YYYY-MM-DD`, where `null` and `undefined` are missing dates
/// (R's `NA`): the dates of individual measurements.
pub fn optional_date_vec(value: &JsValue, what: &str) -> Result<Vec<Option<NaiveDate>>, JsValue> {
    if !Array::is_array(value) {
        return Err(invalid_argument(&format!(
            "{what} must be an array of dates (strings YYYY-MM-DD, or null where missing)"
        )));
    }
    let array: &Array = value.unchecked_ref();
    array
        .iter()
        .enumerate()
        .map(|(i, element)| {
            if element.is_null() || element.is_undefined() {
                return Ok(None);
            }
            let text = element.as_string().ok_or_else(|| {
                invalid_argument(&format!("{what}[{i}] must be a string or null"))
            })?;
            parse_date(&text).map(Some).ok_or_else(|| {
                invalid_argument(&format!(
                    "{what}[{i}]: '{text}' is not a date in the form YYYY-MM-DD"
                ))
            })
        })
        .collect()
}

/// A date as `YYYY-MM-DD`, as the wide CSV layout writes it.
pub fn parse_date(s: &str) -> Option<NaiveDate> {
    NaiveDate::parse_from_str(s.trim(), "%Y-%m-%d").ok()
}

/// A date as `YYYY-MM-DD`.
pub fn format_date(date: NaiveDate) -> String {
    date.format("%Y-%m-%d").to_string()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn whole_numbers() {
        assert_eq!(to_whole_number(0.0), Some(0));
        assert_eq!(to_whole_number(5.0), Some(5));
        assert_eq!(to_whole_number(4_294_967_295.0), Some(4_294_967_295));
        for v in [-1.0, 2.5, f64::NAN, f64::INFINITY, 4_294_967_296.0] {
            assert_eq!(to_whole_number(v), None, "{v}");
        }
    }

    #[test]
    fn integers() {
        assert_eq!(to_integer(0.0), Some(0));
        assert_eq!(to_integer(-0.0), Some(0));
        assert_eq!(to_integer(-2_147_483_648.0), Some(i32::MIN));
        assert_eq!(to_integer(2_147_483_647.0), Some(i32::MAX));
        for v in [
            2_147_483_648.0,
            -2_147_483_649.0,
            1.5,
            f64::NAN,
            f64::INFINITY,
        ] {
            assert_eq!(to_integer(v), None, "{v}");
        }
    }

    #[test]
    fn dates_round_trip() {
        let date = parse_date("2024-01-05").unwrap();
        assert_eq!(format_date(date), "2024-01-05");
        assert_eq!(
            parse_date(" 2024-02-29 "),
            NaiveDate::from_ymd_opt(2024, 2, 29)
        );
        assert_eq!(parse_date("2023-02-29"), None);
        assert_eq!(parse_date("15/01/2024"), None);
    }
}
