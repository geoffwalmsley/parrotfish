//! `lfqResample`: TropFishR's `lfqResample`, the length-frequency data resampled as the
//! bootstrap does (`parrotfish_core::lfq::{lfq_resample, lfq_resample_seeds}`).

use js_sys::Array;
use parrotfish_core::rrandom::RRng;
use wasm_bindgen::prelude::*;

use super::LfqData;
use crate::boot::seeds;
use crate::convert;
use crate::error::{core_error, invalid_argument};

#[wasm_bindgen]
extern "C" {
    /// `LfqResampleOptions` in TypeScript (`lib.rs`).
    #[wasm_bindgen(typescript_type = "LfqResampleOptions")]
    pub type LfqResampleOptionsArg;
}

/// Resamples length-frequency data: TropFishR's `lfqResample(lfq, sampSize)`, in
/// `parrotfish_core::lfq::lfq_resample`.
///
/// Each sample (column) is drawn again with replacement from its own length distribution, as
/// many fish as it has (rounded), or `sampSize`, with R's `sample()`; the draws are binned
/// back into the length classes with `hist()`. The bootstrap (`elefanGaBoot`, `elefanSaBoot`,
/// `catchCurveBoot`) resamples this way after `set.seed(seed + x)`.
///
/// `options` takes `sampSize` (default `null` or `NaN`, R's `NA`: each sample's number of
/// fish) and exactly one of `seed` (a whole number from -2147483647 to 2147483647: `set.seed(
/// seed)` first; returns the `LfqData` resampled) and `boot` (a boot object, as
/// `elefanGaBoot` or `elefanSaBoot` returns: an `LfqData` per resample, each from its
/// `boot.seed`, the data sets the bootstrap fitted). R's session generator, which
/// `lfqResample` uses without them, has no counterpart here.
#[wasm_bindgen(js_name = lfqResample, unchecked_return_type = "LfqData | LfqData[]")]
pub fn lfq_resample(lfq: &LfqData, options: LfqResampleOptionsArg) -> Result<JsValue, JsValue> {
    const WHAT: &str = "lfqResample's options";
    let options = JsValue::from(options);
    let Some(object) = convert::options(&options, &["sampSize", "seed", "boot"], WHAT)? else {
        return Err(missing());
    };
    let samp_size =
        convert::optional_number(&convert::get(&object, "sampSize", WHAT)?, "sampSize")?;
    let given = |key: &str| {
        convert::get(&object, key, WHAT).map(|v| (!(v.is_undefined() || v.is_null())).then_some(v))
    };
    match (given("seed")?, given("boot")?) {
        (Some(seed), None) => {
            let seed = convert::integer(&seed, "seed")?;
            let inner = RRng::set_seed(seed)
                .and_then(|mut rng| {
                    parrotfish_core::lfq::lfq_resample(lfq.inner(), samp_size, &mut rng)
                })
                .map_err(|e| core_error(&e))?;
            Ok(LfqData { inner }.into())
        }
        (None, Some(boot)) => {
            let seeds = seeds(&boot)?;
            let sets = parrotfish_core::lfq::lfq_resample_seeds(lfq.inner(), samp_size, &seeds)
                .map_err(|e| core_error(&e))?;
            let array: Array = sets
                .into_iter()
                .map(|inner| JsValue::from(LfqData { inner }))
                .collect();
            Ok(array.into())
        }
        (Some(_), Some(_)) => Err(invalid_argument("give seed or boot, not both")),
        (None, None) => Err(missing()),
    }
}

fn missing() -> JsValue {
    invalid_argument(
        "give seed (set.seed(seed) before the resampling) or boot (the seeds of a bootstrap run)",
    )
}
