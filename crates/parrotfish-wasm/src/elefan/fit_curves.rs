//! `lfqFitCurves`: the ELEFAN score of a set of growth parameters, with the growth curves'
//! points for plotting.

use js_sys::Object;
use parrotfish_core::elefan::{self, FitCurves, FitCurvesOptions};
use wasm_bindgen::prelude::*;

use crate::convert;
use crate::elefan::params;
use crate::elefan::restructure::read_restructure_options;
use crate::error::core_error;
use crate::lfq::LfqData;

#[wasm_bindgen]
extern "C" {
    /// `ScoredPar` in TypeScript (`lib.rs`), checked when converted.
    #[wasm_bindgen(typescript_type = "ScoredPar")]
    pub type ScoredParArg;

    /// `FitCurvesOptions` in TypeScript (`lib.rs`), checked when converted.
    #[wasm_bindgen(typescript_type = "FitCurvesOptions")]
    pub type FitCurvesOptionsArg;
}

/// Scores a set of growth parameters: TropFishR's `lfqFitCurves(lfqRestructure(lfq, MA,
/// addl.sqrt), par, agemax, flagging.out)`, ported in `parrotfish_core::elefan::lfq_fit_curves`.
///
/// `par` is `{ Linf, K, tAnchor, C, ts }` (`C` and `ts` default to 0; left out, R's default
/// `par`). `options` is `{ ma, addlSqrt, agemax, flaggingOut }` (R: `MA`, default 5;
/// `addl.sqrt`, `false`; `agemax`, computed from `Linf` and `K`; `flagging.out`, `true`).
/// Returns `{ ESP, fASP, fESP, RnMax, agemax, ncohort, curves, anchors, hit }`, with the curve
/// points `curves` as columns `{ t, Lt, cohort, relAge }` for plotting.
#[wasm_bindgen(js_name = lfqFitCurves, unchecked_return_type = "CurveFit")]
pub fn lfq_fit_curves(
    lfq: &LfqData,
    par: Option<ScoredParArg>,
    options: Option<FitCurvesOptionsArg>,
) -> Result<JsValue, JsValue> {
    const WHAT: &str = "lfqFitCurves's options";
    let par = params::growth_params(&par.map_or(JsValue::UNDEFINED, JsValue::from), "par")?;
    let options = options.map_or(JsValue::UNDEFINED, JsValue::from);
    let (restructure, fit_options) =
        match convert::options(&options, &["ma", "addlSqrt", "agemax", "flaggingOut"], WHAT)? {
            Some(object) => (
                read_restructure_options(&object, WHAT)?,
                read_fit_curves_options(&object, WHAT)?,
            ),
            None => (Default::default(), FitCurvesOptions::default()),
        };
    let restructured =
        elefan::lfq_restructure(lfq.inner(), restructure).map_err(|e| core_error(&e))?;
    let fit = elefan::lfq_fit_curves(lfq.inner(), &restructured, &par, fit_options)
        .map_err(|e| core_error(&e))?;
    Ok(fit_curves(&fit))
}

/// `agemax` and `flaggingOut` of an options object whose keys have been checked, with
/// TropFishR's defaults (`NULL`, `true`) for those left out. `ELEFAN_GA` takes them too.
pub(crate) fn read_fit_curves_options(
    object: &Object,
    what: &str,
) -> Result<FitCurvesOptions, JsValue> {
    let mut options = FitCurvesOptions {
        agemax: convert::optional_number(&convert::get(object, "agemax", what)?, "agemax")?,
        ..FitCurvesOptions::default()
    };
    let flagging_out = convert::get(object, "flaggingOut", what)?;
    if !flagging_out.is_undefined() {
        options.flagging_out = convert::boolean(&flagging_out, "flaggingOut")?;
    }
    Ok(options)
}

/// `{ ESP, fASP, fESP, RnMax, agemax, ncohort, curves: { t, Lt, cohort, relAge }, anchors,
/// hit }` (TypeScript: `CurveFit`), the keys of the Python API's `fit_curves` in camelCase.
fn fit_curves(fit: &FitCurves) -> JsValue {
    let column = |f: fn(&elefan::CurvePoint) -> f64| {
        convert::float64_array(&fit.lt.iter().map(f).collect::<Vec<_>>())
    };
    let curves = Object::new();
    convert::set(&curves, "t", &column(|p| p.t));
    convert::set(&curves, "Lt", &column(|p| p.lt));
    // Exact: a cohort index is a usize, and wasm32's usize is 32 bits.
    #[allow(clippy::cast_precision_loss)]
    let cohort = column(|p| p.cohort as f64);
    convert::set(&curves, "cohort", &cohort);
    convert::set(&curves, "relAge", &column(|p| p.rel_age));

    let object = Object::new();
    convert::set(&object, "ESP", &JsValue::from_f64(fit.esp));
    convert::set(&object, "fASP", &JsValue::from_f64(fit.fasp));
    convert::set(&object, "fESP", &JsValue::from_f64(fit.fesp));
    convert::set(&object, "RnMax", &JsValue::from_f64(fit.rn_max()));
    convert::set(&object, "agemax", &JsValue::from_f64(fit.agemax));
    convert::set(&object, "ncohort", &convert::number(fit.ncohort()));
    convert::set(&object, "curves", &curves.into());
    convert::set(&object, "anchors", &convert::float64_array(&fit.anchors));
    let hit = fit.hit.mapv(f64::from);
    convert::set(&object, "hit", &convert::matrix(hit.view()));
    object.into()
}
