//! `lfqRestructure`.

use js_sys::Object;
use parrotfish_core::elefan::{self, RestructureOptions, Restructured};
use wasm_bindgen::prelude::*;

use crate::convert;
use crate::error::core_error;
use crate::lfq::LfqData;

#[wasm_bindgen]
extern "C" {
    /// `RestructureOptions` in TypeScript (`lib.rs`), checked when converted.
    #[wasm_bindgen(typescript_type = "RestructureOptions")]
    pub type RestructureOptionsArg;
}

/// Restructures length-frequency data: TropFishR's `lfqRestructure(lfq, MA, addl.sqrt)`,
/// ported in `parrotfish_core::elefan::lfq_restructure`.
///
/// `options` is `{ ma, addlSqrt }` (R: `MA`, default 5; `addl.sqrt`, default `false`); either
/// may be left out, and other keys are an error. Returns `{ rcounts, peaksMat, asp, ma,
/// addlSqrt }`. Throws, as R stops, when `ma` is even or a sample has only zero or missing
/// counts.
#[wasm_bindgen(js_name = lfqRestructure, unchecked_return_type = "Restructured")]
pub fn lfq_restructure(
    lfq: &LfqData,
    options: Option<RestructureOptionsArg>,
) -> Result<JsValue, JsValue> {
    let options = restructure_options(&options.map_or(JsValue::UNDEFINED, JsValue::from))?;
    let r = elefan::lfq_restructure(lfq.inner(), options).map_err(|e| core_error(&e))?;
    Ok(restructured(&r))
}

/// `{ rcounts, peaksMat, asp, ma, addlSqrt }` (TypeScript: `Restructured`).
fn restructured(r: &Restructured) -> JsValue {
    let object = Object::new();
    convert::set(&object, "rcounts", &convert::matrix(r.rcounts.view()));
    // Exact: a run number is a usize, and wasm32's usize is 32 bits.
    #[allow(clippy::cast_precision_loss)]
    let peaks_mat = r.peaks_mat.mapv(|p| p as f64);
    convert::set(&object, "peaksMat", &convert::matrix(peaks_mat.view()));
    convert::set(&object, "asp", &JsValue::from_f64(r.asp));
    convert::set(&object, "ma", &convert::number(r.ma));
    convert::set(&object, "addlSqrt", &JsValue::from_bool(r.addl_sqrt));
    object.into()
}

/// `{ ma, addlSqrt }`, with TropFishR's defaults for those left out.
fn restructure_options(value: &JsValue) -> Result<RestructureOptions, JsValue> {
    const WHAT: &str = "lfqRestructure's options";
    match convert::options(value, &["ma", "addlSqrt"], WHAT)? {
        Some(object) => read_restructure_options(&object, WHAT),
        None => Ok(RestructureOptions::default()),
    }
}

/// `ma` and `addlSqrt` of an options object whose keys have been checked, with TropFishR's
/// defaults (5, `false`) for those left out. The fitting functions take them too.
pub(crate) fn read_restructure_options(
    object: &Object,
    what: &str,
) -> Result<RestructureOptions, JsValue> {
    let mut options = RestructureOptions::default();
    let ma = convert::get(object, "ma", what)?;
    if !ma.is_undefined() {
        options.ma = convert::whole_number(&ma, "ma")?;
    }
    let addl_sqrt = convert::get(object, "addlSqrt", what)?;
    if !addl_sqrt.is_undefined() {
        options.addl_sqrt = convert::boolean(&addl_sqrt, "addlSqrt")?;
    }
    Ok(options)
}
