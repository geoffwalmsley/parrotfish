//! `lfqModify`: re-binning, subsets, aggregation and a plus group of length-frequency data.

use parrotfish_core::lfq::{self, Aggregate, ModifyOptions};
use wasm_bindgen::prelude::*;

use super::LfqData;
use super::create::plus_group;
use crate::convert;
use crate::error::{core_error, invalid_argument};

#[wasm_bindgen]
extern "C" {
    /// `LfqModifyOptions` in TypeScript (`lib.rs`), checked when converted.
    #[wasm_bindgen(typescript_type = "LfqModifyOptions")]
    pub type LfqModifyOptionsArg;
}

/// The options of `lfqModify`: TropFishR's arguments, in camelCase.
const KEYS: [&str; 8] = [
    "binSize",
    "aggregate",
    "plusGroup",
    "minDate",
    "maxDate",
    "years",
    "lmin",
    "lmax",
];

/// Modifies length-frequency data: TropFishR's `lfqModify(lfq, bin_size, aggregate,
/// plus_group, minDate, maxDate, years, Lmin, Lmax)`, ported in
/// `parrotfish_core::lfq::lfq_modify`.
///
/// `options` is `{ binSize, aggregate, plusGroup, minDate, maxDate, years, lmin, lmax }`, each
/// left out or `null` (R's `NA`, the default) for no change: `aggregate` is `"year"`,
/// `"quarter"` or `"month"`, the dates `YYYY-MM-DD`, `years` a year or an array of years,
/// `plusGroup` a mid-length or `false`. The steps run in R's order. Returns a new `LfqData`;
/// `lfq` is unchanged. Throws as R stops, and for what R has no sensible result for
/// (TECHNICAL.md, "Input validation").
#[wasm_bindgen(js_name = lfqModify)]
pub fn lfq_modify(lfq: &LfqData, options: Option<LfqModifyOptionsArg>) -> Result<LfqData, JsValue> {
    let options = read_options(&options.map_or(JsValue::UNDEFINED, JsValue::from))?;
    lfq::lfq_modify(lfq.inner(), &options)
        .map(|inner| LfqData { inner })
        .map_err(|e| core_error(&e))
}

/// `lfqModify`'s options; those left out or `null` are R's `NA`.
fn read_options(value: &JsValue) -> Result<ModifyOptions, JsValue> {
    const WHAT: &str = "lfqModify's options";
    let mut o = ModifyOptions::default();
    let Some(object) = convert::options(value, &KEYS, WHAT)? else {
        return Ok(o);
    };
    let get = |key: &str| convert::get(&object, key, WHAT);
    // present: not undefined or null (R's NA, the default)
    let present = |key: &str| get(key).map(|v| (!(v.is_undefined() || v.is_null())).then_some(v));
    o.bin_size = convert::optional_number(&get("binSize")?, "binSize")?;
    o.lmin = convert::optional_number(&get("lmin")?, "lmin")?;
    o.lmax = convert::optional_number(&get("lmax")?, "lmax")?;
    if let Some(v) = present("aggregate")? {
        o.aggregate = Some(match v.as_string().as_deref() {
            Some("year") => Aggregate::Year,
            Some("quarter") => Aggregate::Quarter,
            Some("month") => Aggregate::Month,
            // R's message (lfqModify.R, line 366)
            _ => {
                return Err(invalid_argument(
                    "aggregate has to be either NA, \"year\", \"quarter\", or \"month\"",
                ));
            }
        });
    }
    o.plus_group = plus_group(&get("plusGroup")?)?;
    if let Some(v) = present("minDate")? {
        o.min_date = Some(convert::date_arg(&v, "minDate")?);
    }
    if let Some(v) = present("maxDate")? {
        o.max_date = Some(convert::date_arg(&v, "maxDate")?);
    }
    if let Some(v) = present("years")? {
        let years = if v.as_f64().is_some() {
            vec![v.clone()]
        } else {
            convert::f64_vec(&v, "years", false)
                .map_err(|_| {
                    invalid_argument("years must be a year or an array of years (whole numbers)")
                })?
                .into_iter()
                .map(JsValue::from_f64)
                .collect()
        };
        o.years = years
            .iter()
            .map(|y| convert::integer(y, "years"))
            .collect::<Result<_, _>>()?;
    }
    Ok(o)
}
