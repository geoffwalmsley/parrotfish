//! `predictModBoot`: TropFishR's `predict_mod(param, boot = boot, ...)` (`predict_mod_boot`),
//! the prediction model of each resample of a bootstrapped assessment
//! (`parrotfish_core::prediction::predict_mod_boot`). The boot object is read as `vpaBoot`
//! reads it ([`crate::boot`]), with `FMvecVPA` as `vpaBoot` returns it; the result is
//! converted in one function (`predict_mod_boot_object`).

use js_sys::{Array, Object};
use parrotfish_core::boot::BootResample;
use parrotfish_core::prediction::{
    AgeUnit, BootModel, BootPredict, BootPredictOptions, BootPredictParams, BootSelection,
    predict_mod_boot as core_predict_mod_boot,
};
use parrotfish_core::vpa::VpaFmVec;
use wasm_bindgen::prelude::*;

use super::optional;
use crate::boot::{BootObjectArg, BootRaw, read_ci, same_length, seeds, summaries_into};
use crate::convert;
use crate::error::{core_error, invalid_argument};
use crate::lfq::LfqData;
use crate::vpa::lw_unit_arg;

#[wasm_bindgen]
extern "C" {
    /// `PredictModBootOptions` in TypeScript (`lib.rs`).
    #[wasm_bindgen(typescript_type = "PredictModBootOptions")]
    pub type PredictModBootOptionsArg;
}

/// The options of `predictModBoot`: the arguments of `predict_mod` that `predict_mod_boot`
/// takes, in camelCase, and the elements of `param` it reads.
const KEYS: [&str; 16] = [
    "type",
    "FMChange",
    "natMort",
    "bootSel",
    "a",
    "b",
    "Lmat",
    "wmat",
    "Lr",
    "tr",
    "stockSize1",
    "ageUnit",
    "plusGroup",
    "LWUnit",
    "binSize",
    "CI",
];

/// `type`: R's `"ypr"` or `"ThompBell"`.
fn type_arg(value: Option<&str>) -> Result<BootModel, JsValue> {
    match value {
        Some("ypr") => Ok(BootModel::Ypr),
        Some("ThompBell") => Ok(BootModel::ThompBell),
        // if(!(type %in% c("ThompBell", "ypr"))) stop(...)
        _ => Err(invalid_argument(
            "type has to be either 'ThompBell' or 'ypr'.",
        )),
    }
}

/// Whether `bootSel` is `"VPA"`: R's `match.arg(bootSel, c("catchCurve", "VPA"))`, which
/// takes a prefix of either; left out, `"catchCurve"`.
fn boot_sel_arg(value: Option<&str>) -> Result<bool, JsValue> {
    match value {
        None => Ok(false),
        Some(v) if !v.is_empty() && "catchCurve".starts_with(v) => Ok(false),
        Some(v) if !v.is_empty() && "VPA".starts_with(v) => Ok(true),
        Some(v) => Err(invalid_argument(&format!(
            "options.bootSel must be \"catchCurve\" or \"VPA\" (or R's prefix of one), got \
             {v:?}"
        ))),
    }
}

/// `boot.FMvecVPA` (R: `boot$misc$FMvecVPA`): per resample, `{ midLengths, FM }`, as `vpaBoot`
/// returns them, or `null` (R's `NULL`).
fn fm_vec_vpa(boot: &JsValue) -> Result<Vec<Option<VpaFmVec>>, JsValue> {
    let list = convert::get(boot, "FMvecVPA", "boot")?;
    if list.is_undefined() || list.is_null() {
        // if(is.null(boot$misc$FMvecVPA)) stop(...)
        return Err(invalid_argument(
            "bootSel = 'VPA' requires the fishing mortality at length of the VPA: run VPA with \
             boot first.",
        ));
    }
    if !Array::is_array(&list) {
        return Err(invalid_argument(
            "boot.FMvecVPA must be an array, an element per resample",
        ));
    }
    Array::from(&list)
        .iter()
        .enumerate()
        .map(|(x, f)| {
            if f.is_undefined() || f.is_null() {
                return Ok(None);
            }
            let what = format!("boot.FMvecVPA[{x}]");
            convert::object(&f, &what)?;
            let column = |name: &str| {
                let c = convert::required(&f, name, &what)?;
                convert::f64_vec(&c, &format!("{what}.{name}"), true)
            };
            Ok(Some(VpaFmVec {
                mid_lengths: column("midLengths")?,
                fm: column("FM")?,
            }))
        })
        .collect()
}

/// The prediction model of each resample of a bootstrapped assessment: TropFishR's
/// `predict_mod(param, boot = boot, ...)`, in `parrotfish_core::prediction::predict_mod_boot`.
/// The plot is not made.
///
/// For each resample of `boot`, the yield per recruit (`predictModYpr`) or Thompson and Bell's
/// model with changes of the fishing mortality only (`predictModThompBell`), run with the
/// resample's `Linf` and `K` (`t0 = 0`), its natural mortality, and its selection: with
/// `bootSel: "catchCurve"`, the selection ogive of its `L50` and `L75` (a knife edge where
/// they are equal) with its `FM`, the current fishing mortality; with `"VPA"` (Thompson and
/// Bell only), the fishing mortality at length of its VPA (`vpaBoot`). Then its reference
/// points, the SPR at the current fishing mortality, the current fishing mortality over each
/// reference point, and their summaries. Nothing is drawn at random. A resample without a
/// finite natural mortality, with an invalid selection, or whose model stops, is skipped (its
/// estimates `NaN`), as in R.
///
/// `lfq` is R's `param` (only its mid-lengths are used). `boot` is a boot object: `seed`,
/// `bootRaw` with at least `Linf`, `K`, the column `natMort` names, and with `"catchCurve"`
/// `FM`, `L50` and `L75` (of `catchCurveBoot` with `calcOgive`); with `"VPA"`, `FMvecVPA` (R's
/// `misc$FMvecVPA`) as `vpaBoot` returns it. `options` takes `type` (`"ypr"` or
/// `"ThompBell"`, required), `FMChange` (required, as R stops without it), `natMort` (the name
/// of a `bootRaw` column, as R's, or a value per resample; required), `bootSel`, `a`, `b`,
/// `Lmat`, `wmat`, `Lr`, `tr` (R's `param$par` or `param`), `stockSize1`, `ageUnit`,
/// `plusGroup` (counted from 1, as R's row index), `LWUnit`, `binSize` and `CI`, with R's
/// defaults.
///
/// Returns `{ <the added columns>, columns, maxDen, median, CI, FMcurr, skip, FM_change, totY,
/// meanB, predType, warnings }` (TypeScript: `PredictModBoot`), R's warnings word for word
/// and in R's order.
#[wasm_bindgen(js_name = predictModBoot, unchecked_return_type = "PredictModBoot")]
pub fn predict_mod_boot(
    lfq: &LfqData,
    boot: BootObjectArg,
    options: Option<PredictModBootOptionsArg>,
) -> Result<JsValue, JsValue> {
    const WHAT: &str = "predictModBoot's options";
    let boot = JsValue::from(boot);
    let options = options.map_or(JsValue::UNDEFINED, JsValue::from);
    let object = convert::options(&options, &KEYS, WHAT)?.unwrap_or_default();
    let get = |key: &str| convert::get(&object, key, WHAT);
    let given = |key: &str| get(key).map(|v| (!(v.is_undefined() || v.is_null())).then_some(v));
    let text = |key: &str| {
        given(key)?
            .map(|v| convert::string(&v, &format!("options.{key}")))
            .transpose()
    };
    let number = |key: &str| convert::optional_number(&get(key)?, &format!("options.{key}"));

    let raw = BootRaw::of(&boot)?;
    // if(is.null(natMort)) stop(...)
    let Some(nat_mort) = given("natMort")? else {
        return Err(invalid_argument(
            "Please provide the name of the column with natural mortality estimates in \
             boot$bootRaw (natMort).",
        ));
    };
    // checkBoot(boot, c("Linf", "K", natMort))
    let nat_mort_column = nat_mort.as_string();
    let mut required = vec!["Linf", "K"];
    if let Some(name) = &nat_mort_column {
        required.push(name);
    }
    let mut columns = raw.require(&required)?.into_iter();
    let (linf, k) = (
        columns.next().unwrap_or_default(),
        columns.next().unwrap_or_default(),
    );
    let nat_mort = match nat_mort_column {
        Some(_) => columns.next().unwrap_or_default(),
        None => match nat_mort.as_f64() {
            Some(x) => vec![x],
            None => convert::f64_vec(&nat_mort, "options.natMort", true)?,
        },
    };
    let model = type_arg(text("type")?.as_deref())?;
    let seeds = seeds(&boot)?;
    let n = seeds.len();
    same_length(
        n,
        &[
            ("boot.bootRaw.Linf", linf.len()),
            ("boot.bootRaw.K", k.len()),
        ],
    )?;
    let resamples: Vec<BootResample> = (0..n)
        .map(|i| BootResample::new(seeds[i], linf[i], k[i]))
        .collect();

    let selection = if boot_sel_arg(text("bootSel")?.as_deref())? {
        BootSelection::Vpa(fm_vec_vpa(&boot)?)
    } else {
        match (raw.column("FM")?, raw.column("L50")?, raw.column("L75")?) {
            (Some(fm), Some(l50), Some(l75)) => BootSelection::CatchCurve { fm, l50, l75 },
            // if(useSel && !all(c("L50", "L75", "FM") %in% names(bootRaw))) stop(...)
            _ => {
                return Err(invalid_argument(
                    "bootSel = 'catchCurve' requires selectivity and fishing mortality \
                     estimates (L50, L75, FM): run catchCurve with boot, calc_ogive = TRUE and \
                     natMort first.",
                ));
            }
        }
    };
    // FM_change = NA, R's default
    let fm_change = match given("FMChange")? {
        Some(v) => match v.as_f64() {
            Some(x) => vec![x],
            None => convert::f64_vec(&v, "options.FMChange", true)?,
        },
        None => vec![f64::NAN],
    };
    let mut options = BootPredictOptions::new(model, fm_change, nat_mort, selection);
    options.stock_size_1 = number("stockSize1")?;
    if let Some(unit) = text("ageUnit")? {
        options.age_unit = unit.parse::<AgeUnit>().map_err(|e| core_error(&e))?;
    }
    // R's row index, counted from 1; NaN is R's NA
    options.plus_group = match given("plusGroup")? {
        Some(v) if v.as_f64().is_some_and(f64::is_nan) => None,
        Some(v) => Some(
            v.as_f64()
                .and_then(convert::to_whole_number)
                .filter(|&n| n >= 1)
                .map(|n| n - 1)
                .ok_or_else(|| {
                    invalid_argument(
                        "options.plusGroup must be a whole number of at least 1 (counted from \
                         1, as in R)",
                    )
                })?,
        ),
        None => None,
    };
    options.lw_unit = lw_unit_arg(text("LWUnit")?.as_deref())?;
    options.bin_size = number("binSize")?;
    options.ci = read_ci(&object, WHAT)?;
    let param = BootPredictParams {
        a: number("a")?,
        b: number("b")?,
        lmat: number("Lmat")?,
        wmat: number("wmat")?,
        lr: number("Lr")?,
        tr: number("tr")?,
    };
    let result = core_predict_mod_boot(lfq.inner(), &param, &resamples, &options)
        .map_err(|e| core_error(&e))?;
    Ok(predict_mod_boot_object(&result))
}

/// The result of `predictModBoot` (TypeScript: `PredictModBoot`).
fn predict_mod_boot_object(p: &BootPredict) -> JsValue {
    let r = &p.resamples;
    let object = Object::new();
    for e in &p.estimates {
        convert::set(&object, e.name, &convert::float64_array(&e.values));
    }
    let names: Array = p
        .estimates
        .iter()
        .map(|e| JsValue::from_str(e.name))
        .collect();
    convert::set(&object, "columns", &names.into());
    let summaries: Vec<(&str, _)> = p.estimates.iter().map(|e| (e.name, &e.summary)).collect();
    summaries_into(&object, &summaries);
    let fm_curr: Vec<f64> = r.iter().map(|x| x.fm_curr).collect();
    convert::set(&object, "FMcurr", &convert::float64_array(&fm_curr));
    let skip: Array = r
        .iter()
        .map(|x| x.skip.map_or(JsValue::NULL, |s| JsValue::from(s.r_name())))
        .collect();
    convert::set(&object, "skip", &skip.into());
    convert::set(&object, "FM_change", &optional(p.fm_change.as_deref()));
    let tot_y: Array = r.iter().map(|x| optional(x.tot_y.as_deref())).collect();
    convert::set(&object, "totY", &tot_y.into());
    let mean_b: Array = r.iter().map(|x| optional(x.mean_b.as_deref())).collect();
    convert::set(&object, "meanB", &mean_b.into());
    convert::set(&object, "predType", &JsValue::from_str(p.model.r_name()));
    let warnings: Array = p
        .r_warnings()
        .iter()
        .map(|w| JsValue::from_str(w))
        .collect();
    convert::set(&object, "warnings", &warnings.into());
    object.into()
}
