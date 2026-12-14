//! `LfqData`: length-frequency data ([`parrotfish_core::LfqData`], TropFishR's `lfq` list);
//! and `lfqCreate`, `lfqModify` and `readMeasurementsCsv` ([`parrotfish_core::lfq`]), which
//! make and change it.

use js_sys::Object;
use wasm_bindgen::prelude::*;

use crate::convert;
use crate::error::{core_error, invalid_argument};

pub mod create;
pub mod modify;
pub mod resample;

/// Length-frequency data: counts per length class and sampling date (R: the `lfq` list, with
/// `midLengths`, `dates` and `catch`).
///
/// Made with `LfqData.fromCsv` or `LfqData.fromArrays`, which check the data
/// (`parrotfish_core::LfqData::new`). The data lives in WebAssembly memory: call `free()`
/// when done with it (or let the garbage collector's finaliser do it). The properties return
/// copies.
#[wasm_bindgen]
pub struct LfqData {
    inner: parrotfish_core::LfqData,
}

impl LfqData {
    /// The core's data.
    pub fn inner(&self) -> &parrotfish_core::LfqData {
        &self.inner
    }
}

#[wasm_bindgen]
impl LfqData {
    /// Reads length-frequency data from CSV text in the wide layout: a header of a label and
    /// the sampling dates (`YYYY-MM-DD`), then one row per length class, its mid-length and one
    /// count per date; empty cells, `NA` and `NaN` are missing.
    #[wasm_bindgen(js_name = fromCsv)]
    pub fn from_csv(
        #[wasm_bindgen(unchecked_param_type = "string")] text: JsValue,
    ) -> Result<LfqData, JsValue> {
        let text = convert::string(&text, "the CSV text")?;
        parrotfish_core::LfqData::from_csv_str(&text)
            .map(|inner| Self { inner })
            .map_err(|e| core_error(&e))
    }

    /// Length-frequency data from arrays: `{ midLengths, dates, catch }`, with `catch` a
    /// matrix `{ data, shape }` of one row per length class and one column per date, in
    /// row-major order. What `toArrays` returns.
    #[wasm_bindgen(js_name = fromArrays)]
    pub fn from_arrays(
        #[wasm_bindgen(unchecked_param_type = "LfqArraysInput")] arrays: JsValue,
    ) -> Result<LfqData, JsValue> {
        const WHAT: &str = "the arrays";
        convert::object(&arrays, WHAT)?;
        let mid_lengths = convert::f64_vec(
            &convert::required(&arrays, "midLengths", WHAT)?,
            "midLengths",
            false,
        )?;
        let dates = convert::string_vec(&convert::required(&arrays, "dates", WHAT)?, "dates")?
            .iter()
            .enumerate()
            .map(|(i, s)| {
                convert::parse_date(s).ok_or_else(|| {
                    invalid_argument(&format!(
                        "dates[{i}]: '{s}' is not a date in the form YYYY-MM-DD"
                    ))
                })
            })
            .collect::<Result<Vec<_>, _>>()?;
        let catch = convert::matrix_input(&convert::required(&arrays, "catch", WHAT)?, "catch")?;
        parrotfish_core::LfqData::new(mid_lengths, dates, catch)
            .map(|inner| Self { inner })
            .map_err(|e| core_error(&e))
    }

    /// The data as plain arrays, `{ midLengths, dates, catch }`: what `fromArrays` takes, and
    /// what can be posted to a Web Worker.
    #[wasm_bindgen(js_name = toArrays, unchecked_return_type = "LfqArrays")]
    pub fn to_arrays(&self) -> JsValue {
        let object = Object::new();
        convert::set(
            &object,
            "midLengths",
            &js_sys::Float64Array::from(self.inner.mid_lengths()).into(),
        );
        convert::set(&object, "dates", &self.dates().into());
        convert::set(&object, "catch", &self.catch());
        object.into()
    }

    /// Mid-lengths of the length classes (R: `midLengths`).
    #[wasm_bindgen(getter, js_name = midLengths)]
    pub fn mid_lengths(&self) -> Vec<f64> {
        self.inner.mid_lengths().to_vec()
    }

    /// Sampling dates as `YYYY-MM-DD` (R: `dates`).
    #[wasm_bindgen(getter)]
    pub fn dates(&self) -> Vec<String> {
        self.inner
            .dates()
            .iter()
            .map(|&d| convert::format_date(d))
            .collect()
    }

    /// Counts, one row per length class and one column per sample; NaN where missing
    /// (R: `catch`).
    #[wasm_bindgen(getter = catch, unchecked_return_type = "Matrix")]
    pub fn catch(&self) -> JsValue {
        convert::matrix(self.inner.catch())
    }

    /// Number of length classes.
    #[wasm_bindgen(getter, js_name = nLengths)]
    pub fn n_lengths(&self) -> usize {
        self.inner.n_lengths()
    }

    /// Number of samples.
    #[wasm_bindgen(getter, js_name = nSamples)]
    pub fn n_samples(&self) -> usize {
        self.inner.n_samples()
    }

    /// The sampling dates as decimal years (R: `date2yeardec(lfq$dates)`).
    #[wasm_bindgen(js_name = yearDecimals)]
    pub fn year_decimals(&self) -> Vec<f64> {
        self.inner.year_decimals()
    }
}
