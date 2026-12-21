//! What the bootstrap functions share ([`parrotfish_core::boot`]): the univariate summary
//! `bootUniSummary`, and reading a boot object (TropFishR's `lfqBoot`: its `bootRaw` columns
//! and `seed`), as `elefanGaBoot` and `elefanSaBoot` return one.

use js_sys::{Array, Object};
use parrotfish_core::boot::BootUniSummary;
use wasm_bindgen::prelude::*;

use crate::convert;
use crate::error::invalid_argument;

#[wasm_bindgen]
extern "C" {
    /// `BootObject` in TypeScript (`lib.rs`).
    #[wasm_bindgen(typescript_type = "BootObject")]
    pub type BootObjectArg;

    /// `BootUniSummaryOptions` in TypeScript.
    #[wasm_bindgen(typescript_type = "BootUniSummaryOptions")]
    pub type BootUniSummaryOptionsArg;
}

/// A boot object's `bootRaw` (R: `boot$bootRaw`): an object of columns, each an array of
/// numbers, one per resample.
pub(crate) struct BootRaw {
    columns: Object,
}

impl BootRaw {
    /// `boot.bootRaw`.
    pub(crate) fn of(boot: &JsValue) -> Result<Self, JsValue> {
        convert::object(boot, "boot")?;
        let raw = convert::get(boot, "bootRaw", "boot")?;
        if raw.is_undefined() || raw.is_null() {
            return Err(invalid_argument(
                "boot must have bootRaw, the estimates of each resample",
            ));
        }
        convert::object(&raw, "boot.bootRaw")?;
        Ok(Self {
            columns: raw.unchecked_into(),
        })
    }

    /// The names of the columns.
    pub(crate) fn names(&self) -> Vec<String> {
        Object::keys(&self.columns)
            .iter()
            .filter_map(|k| k.as_string())
            .collect()
    }

    /// The column `name` as numbers (`NaN`, `null` and `undefined` are R's `NA`), or `None` if
    /// there is none.
    pub(crate) fn column(&self, name: &str) -> Result<Option<Vec<f64>>, JsValue> {
        let value = convert::get(&self.columns, name, "boot.bootRaw")?;
        if value.is_undefined() || value.is_null() {
            return Ok(None);
        }
        convert::f64_vec(&value, &format!("boot.bootRaw.{name}"), true).map(Some)
    }

    /// The columns `required` names, R's `checkBoot` (`R/lfqBoot_internal.R`): R's message for
    /// those missing.
    pub(crate) fn require(&self, required: &[&str]) -> Result<Vec<Vec<f64>>, JsValue> {
        let mut missing = Vec::new();
        let mut columns = Vec::new();
        for name in required {
            match self.column(name)? {
                Some(c) => columns.push(c),
                None => missing.push(*name),
            }
        }
        if missing.is_empty() {
            Ok(columns)
        } else {
            Err(invalid_argument(&format!(
                "The boot object requires the column(s) {} (in boot$bootRaw). Please run the \
                 corresponding step of the assessment first.",
                missing.join(", ")
            )))
        }
    }
}

/// A boot object's `seed` (R: `boot$seed`): the seed of each resample, whole numbers in R's
/// integer range.
pub(crate) fn seeds(boot: &JsValue) -> Result<Vec<i32>, JsValue> {
    convert::object(boot, "boot")?;
    let seed = convert::get(boot, "seed", "boot")?;
    if seed.is_undefined() || seed.is_null() {
        return Err(invalid_argument(
            "boot must have seed, the seed of each resample",
        ));
    }
    seed_values(&seed)
}

/// A boot object's `seed` as [`seeds`] reads it, but empty without one (or `null`, R's
/// `NULL`), for a function that tells R's error from the count of seeds itself.
pub(crate) fn seeds_or_empty(boot: &JsValue) -> Result<Vec<i32>, JsValue> {
    convert::object(boot, "boot")?;
    let seed = convert::get(boot, "seed", "boot")?;
    if seed.is_undefined() || seed.is_null() {
        Ok(Vec::new())
    } else {
        seed_values(&seed)
    }
}

/// The seeds of `boot.seed`: whole numbers in R's integer range.
fn seed_values(seed: &JsValue) -> Result<Vec<i32>, JsValue> {
    convert::f64_vec(seed, "boot.seed", false)?
        .into_iter()
        .map(|s| {
            convert::to_integer(s).ok_or_else(|| {
                invalid_argument(&format!(
                    "boot.seed must be whole numbers from -2147483648 to 2147483647, got {s}"
                ))
            })
        })
        .collect()
}

/// Columns of one length each, `n`: an `"InvalidArgument"` error naming the first that is not.
pub(crate) fn same_length(n: usize, columns: &[(&str, usize)]) -> Result<(), JsValue> {
    match columns.iter().find(|(_, len)| *len != n) {
        Some((name, len)) => Err(invalid_argument(&format!(
            "{name} has {len} values, for {n} resamples"
        ))),
        None => Ok(()),
    }
}

/// `[lo, up]`.
pub(crate) fn pair(lo: f64, up: f64) -> JsValue {
    Array::of2(&JsValue::from_f64(lo), &JsValue::from_f64(up)).into()
}

/// `bootAddPars`' summaries of several estimates, as R keeps them: `maxDen`, `median` and `CI`
/// on `object`, each an object keyed by the estimates' names, `CI` holding `[lo, up]` pairs.
pub(crate) fn summaries_into(object: &Object, summaries: &[(&str, &BootUniSummary)]) {
    let (max_den, median, ci) = (Object::new(), Object::new(), Object::new());
    for (name, s) in summaries {
        convert::set(&max_den, name, &JsValue::from_f64(s.max_den));
        convert::set(&median, name, &JsValue::from_f64(s.median));
        convert::set(&ci, name, &pair(s.ci[0], s.ci[1]));
    }
    convert::set(object, "maxDen", &max_den.into());
    convert::set(object, "median", &median.into());
    convert::set(object, "CI", &ci.into());
}

/// `yearSel`: a year or an array of years; left out or `null` (R's `NA`) is every sample, an
/// empty vector.
pub(crate) fn year_sel_arg(value: Option<JsValue>) -> Result<Vec<i32>, JsValue> {
    match value {
        None => Ok(Vec::new()),
        Some(v) if v.as_f64().is_some() => Ok(vec![convert::integer(&v, "yearSel")?]),
        Some(v) => convert::f64_vec(&v, "yearSel", false)?
            .into_iter()
            .map(|y| {
                convert::to_integer(y).ok_or_else(|| {
                    invalid_argument(&format!("yearSel must be whole years, got {y}"))
                })
            })
            .collect(),
    }
}

/// `CI`, the confidence level in percent, of an options object: R's default 95.
pub(crate) fn read_ci(object: &Object, what: &str) -> Result<f64, JsValue> {
    let ci = convert::get(object, "CI", what)?;
    if ci.is_undefined() {
        Ok(95.0)
    } else {
        convert::number_arg(&ci, "CI")
    }
}

/// The univariate summary of bootstrapped estimates: TropFishR's internal `bootUniSummary(x,
/// CI)` (`R/lfqBoot_internal.R`), in `parrotfish_core::boot::boot_uni_summary`.
///
/// Of the finite values of `x`: the median, the confidence interval (`quantile()`, type 7) and
/// `maxDen`, the mode of the kernel density `ks::kde(x)` (a point of its grid of 401). It is
/// how `catchCurveBoot` summarises `Z`, `FM`, `L50` and `L75`. It draws no random numbers.
///
/// `x` is a number or an array of numbers (`NaN`, `null`, `undefined` and infinities are left
/// out); `options` takes `CI`, the confidence level in percent (default 95).
///
/// Returns `{ maxDen, median, CI: [lo, up] }` (TypeScript: `BootUniSummary`), `NaN` without a
/// finite value (and `maxDen` `NaN` when `ks::kde` stops; the value itself when all are the
/// same).
#[wasm_bindgen(js_name = bootUniSummary, unchecked_return_type = "BootUniSummary")]
pub fn boot_uni_summary(
    #[wasm_bindgen(
        unchecked_param_type = "number | Float64Array | readonly (number | null | undefined)[]"
    )]
    x: JsValue,
    options: Option<BootUniSummaryOptionsArg>,
) -> Result<JsValue, JsValue> {
    const WHAT: &str = "bootUniSummary's options";
    let options = options.map_or(JsValue::UNDEFINED, JsValue::from);
    let ci = match convert::options(&options, &["CI"], WHAT)? {
        Some(object) => read_ci(&object, WHAT)?,
        None => 95.0,
    };
    let x = match x.as_f64() {
        Some(v) => vec![v],
        None => convert::f64_vec(&x, "x", true)?,
    };
    Ok(uni_object(&parrotfish_core::boot::boot_uni_summary(&x, ci)))
}

/// A [`BootUniSummary`] as `{ maxDen, median, CI }`.
fn uni_object(s: &BootUniSummary) -> JsValue {
    let object = Object::new();
    convert::set(&object, "maxDen", &JsValue::from_f64(s.max_den));
    convert::set(&object, "median", &JsValue::from_f64(s.median));
    convert::set(&object, "CI", &pair(s.ci[0], s.ci[1]));
    object.into()
}
