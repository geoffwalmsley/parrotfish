//! `mStochThen`: natural mortality of Then et al.'s growth-based model for each resample of a
//! bootstrapped growth analysis, TropFishR's `MstochThen`
//! (`parrotfish_core::mortality::m_stoch_then`).
//!
//! The boot object is read as the other boot functions read it ([`crate::boot`]), but every
//! column of `bootRaw` goes to the core, which checks for `Linf` and `K` (R's `checkBoot`) and
//! for one seed per resample itself. The result is converted in one function
//! (`m_stoch_then_object`).

use js_sys::Object;
use parrotfish_core::mortality::{self as core, MStochThen, MStochThenOptions};
use wasm_bindgen::prelude::*;

use crate::boot::{BootObjectArg, BootRaw, read_ci, seeds_or_empty, summaries_into};
use crate::convert;
use crate::error::core_error;

#[wasm_bindgen]
extern "C" {
    /// `MStochThenOptions` in TypeScript (`lib.rs`).
    #[wasm_bindgen(typescript_type = "MStochThenOptions")]
    pub type MStochThenOptionsArg;
}

/// `{ resid, seed, CI }`, with R's defaults `false`, `null` and 95.
fn options_arg(value: &JsValue) -> Result<MStochThenOptions, JsValue> {
    const WHAT: &str = "mStochThen's options";
    let mut options = MStochThenOptions::default();
    let Some(object) = convert::options(value, &["resid", "seed", "CI"], WHAT)? else {
        return Ok(options);
    };
    let resid = convert::get(&object, "resid", WHAT)?;
    if !resid.is_undefined() {
        options.resid = convert::boolean(&resid, "resid")?;
    }
    let seed = convert::get(&object, "seed", WHAT)?;
    if !(seed.is_undefined() || seed.is_null()) {
        options.seed = Some(convert::integer(&seed, "seed")?);
    }
    options.ci = read_ci(&object, WHAT)?;
    Ok(options)
}

/// The result as an object: the column R adds to `bootRaw`, and its summaries.
fn m_stoch_then_object(m: &MStochThen) -> JsValue {
    let object = Object::new();
    convert::set(&object, "M_Then", &convert::float64_array(&m.m_then));
    summaries_into(&object, &[("M_Then", &m.summary)]);
    object.into()
}

/// Natural mortality for each resample of a bootstrapped growth analysis, with the uncertainty
/// of the estimator: TropFishR's `MstochThen(boot, resid, seed, CI)`, in
/// `parrotfish_core::mortality::m_stoch_then`.
///
/// Then et al.'s (2015) growth-based model `M = a K^b Linf^c` (`mEmpirical`'s
/// `"Then_growth"`) was refitted to 2000 bootstrap samples of their data; TropFishR keeps the
/// coefficient sets and the residuals of the fit to all data, embedded here. For each
/// resample, after R's `set.seed` of its seed, one coefficient set is drawn, and with `resid`
/// one residual (on the log scale), so every M is TropFishR's.
///
/// `boot` is a boot object, as `elefanGaBoot` or `elefanSaBoot` returns: `bootRaw` with at
/// least `Linf` and `K` (the other columns are only checked for their length), and `seed`, the
/// seed of each resample (not used with `options.seed`; `null` or left out is R's `NULL`).
/// `options` takes `resid` (multiply each M by `exp()` of a drawn residual; default `false`),
/// `seed` (resample `x`, from 1, uses `set.seed(seed + x)`; default `null`, R's `NULL`: the
/// resamples' own seeds) and `CI` (default 95).
///
/// Returns `{ M_Then, maxDen, median, CI }` (TypeScript: `MStochThen`): each resample's M
/// (`NaN` where its `Linf` or `K` is), and its summary keyed by `"M_Then"`. Throws as R stops:
/// `bootRaw` without `Linf` or `K` (`BootMissingColumns`, R's message), without
/// `options.seed` a `boot.seed` of another length than the columns (`BootSeedCount`), a
/// `seed + x` above 2147483647 (`SeedOutOfRange`) or of -2147483648 (`InvalidSeed`); and
/// where R has no defined result, `bootRaw` columns of different lengths
/// (`BootRawColumnLength`).
#[wasm_bindgen(js_name = mStochThen, unchecked_return_type = "MStochThen")]
pub fn m_stoch_then(
    boot: BootObjectArg,
    options: Option<MStochThenOptionsArg>,
) -> Result<JsValue, JsValue> {
    let boot = JsValue::from(boot);
    let raw = BootRaw::of(&boot)?;
    // every column, in order: the core checks for Linf and K, and their lengths
    let mut columns = Vec::new();
    for name in raw.names() {
        if let Some(column) = raw.column(&name)? {
            columns.push((name, column));
        }
    }
    let boot_raw: Vec<(&str, &[f64])> = columns
        .iter()
        .map(|(n, c)| (n.as_str(), c.as_slice()))
        .collect();
    let boot_seed = seeds_or_empty(&boot)?;
    let options = options_arg(&options.map_or(JsValue::UNDEFINED, JsValue::from))?;
    let m = core::m_stoch_then(&boot_raw, &boot_seed, &options).map_err(|e| core_error(&e))?;
    Ok(m_stoch_then_object(&m))
}
