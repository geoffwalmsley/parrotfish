//! `vpaBoot`: TropFishR's `VPA(param, boot = boot, ...)` (`VPA_boot`), the length-based VPA
//! or cohort analysis of each resample of a bootstrapped assessment
//! (`parrotfish_core::vpa::vpa_boot`). The boot object is read as `catchCurveBoot` reads it
//! ([`crate::boot`]); the result is converted in one function (`vpa_boot_object`).

use js_sys::{Array, Object};
use parrotfish_core::mortality::BootResample;
use parrotfish_core::vpa::{VpaBoot, VpaBootLandings, VpaBootOptions, vpa_boot as core_vpa_boot};
use wasm_bindgen::prelude::*;

use super::raise::{per_group_arg, raise_by_arg};
use super::{algorithm_arg, analysis_type_arg, lw_unit_arg};
use crate::boot::{
    BootObjectArg, BootRaw, read_ci, same_length, seeds, summaries_into, year_sel_arg,
};
use crate::convert;
use crate::error::{core_error, invalid_argument};
use crate::lfq::LfqData;

#[wasm_bindgen]
extern "C" {
    /// `VpaBootOptions` in TypeScript (`lib.rs`).
    #[wasm_bindgen(typescript_type = "VpaBootOptions")]
    pub type VpaBootOptionsArg;
}

/// The options of `vpaBoot`: the arguments of `VPA` that `VPA_boot` takes, in camelCase, and
/// `FM`, the fishing mortality of each resample when it is not `bootRaw`'s.
const KEYS: [&str; 16] = [
    "natMort",
    "FM",
    "a",
    "b",
    "catchUnit",
    "catchCorFac",
    "LWUnit",
    "landings",
    "sampleWeight",
    "raiseBy",
    "analysisType",
    "algorithm",
    "yearSel",
    "yearCombine",
    "binSize",
    "CI",
];

/// The length-based VPA or Jones' cohort analysis of each resample of a bootstrapped
/// assessment: TropFishR's `VPA(param, boot = boot, ...)`, in
/// `parrotfish_core::vpa::vpa_boot`. The plot is not made.
///
/// For each resample of `boot`, its data set is made again from its seed (`lfqResample`),
/// raised to the landings if they are given (`lfqRaise`), corrected by `catchCorFac`, summed
/// to the catch of one year (`yearSel`, `yearCombine`), re-binned (`binSize`), given a plus
/// group at the resample's `Linf`, and analysed with `vpaLength`: the resample's `Linf`, `K`
/// and natural mortality, and its fishing mortality as the terminal F. Every draw is R's. A
/// resample without a finite natural mortality, without a fishing mortality above 0, or whose
/// VPA stops, is skipped (its estimates `NaN`), as in R.
///
/// `boot` is a boot object: `seed`, and `bootRaw` with at least `Linf` and `K`, the column
/// `natMort` names, and `FM` unless `options.FM` is given. `options` takes `natMort` (the name
/// of a `bootRaw` column, as R's, or a value per resample; required, as R stops without it),
/// `FM` (a value per resample; default `bootRaw.FM`), `a` and `b` (the length-weight
/// relationship; R stops without them), `catchUnit`, `catchCorFac` (a number or one per
/// sample), `LWUnit`, `landings`, `sampleWeight` and `raiseBy` (as `vpaLength`'s),
/// `analysisType`, `algorithm`, `yearSel`, `yearCombine`, `binSize` and `CI`, with R's
/// defaults.
///
/// Returns `{ N, B, maxDen, median, CI, FMvecVPA, plusGroup, skip, nonIntegerCatch, warnings
/// }` (TypeScript: `VpaBoot`), R's warnings word for word and in R's order.
#[wasm_bindgen(js_name = vpaBoot, unchecked_return_type = "VpaBoot")]
pub fn vpa_boot(
    lfq: &LfqData,
    boot: BootObjectArg,
    options: Option<VpaBootOptionsArg>,
) -> Result<JsValue, JsValue> {
    const WHAT: &str = "vpaBoot's options";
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
    let values = |key: &str| {
        given(key)?
            .map(|v| match v.as_f64() {
                Some(x) => Ok(vec![x]),
                None => convert::f64_vec(&v, &format!("options.{key}"), true),
            })
            .transpose()
    };

    let raw = BootRaw::of(&boot)?;
    // if(is.null(natMort)) stop(...)
    let Some(nat_mort) = given("natMort")? else {
        return Err(invalid_argument(
            "Please provide the name of the column with natural mortality estimates in \
             boot$bootRaw (natMort).",
        ));
    };
    // checkBoot(boot, c("Linf", "K", natMort, "FM"))
    let nat_mort_column = nat_mort.as_string();
    let fm = values("FM")?;
    let mut required = vec!["Linf", "K"];
    if let Some(name) = &nat_mort_column {
        required.push(name);
    }
    if fm.is_none() {
        required.push("FM");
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
    let fm = match fm {
        Some(fm) => fm,
        None => columns.next().unwrap_or_default(),
    };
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

    let landings = given("landings")?
        .map(|landings| {
            Ok::<_, JsValue>(VpaBootLandings {
                landings: per_group_arg(&landings, "options.landings")?,
                sample_weight: given("sampleWeight")?
                    .map(|w| per_group_arg(&w, "options.sampleWeight"))
                    .transpose()?,
                raise_by: raise_by_arg(text("raiseBy")?.as_deref())?,
            })
        })
        .transpose()?;
    let year_combine = match given("yearCombine")? {
        Some(v) => convert::boolean(&v, "options.yearCombine")?,
        None => false,
    };
    let options = VpaBootOptions {
        nat_mort,
        fm,
        a: number("a")?,
        b: number("b")?,
        catch_unit: text("catchUnit")?,
        catch_cor_fac: values("catchCorFac")?.unwrap_or_default(),
        lw_unit: lw_unit_arg(text("LWUnit")?.as_deref())?,
        landings,
        analysis_type: analysis_type_arg(text("analysisType")?.as_deref())?,
        algorithm: algorithm_arg(text("algorithm")?.as_deref())?,
        year_sel: year_sel_arg(given("yearSel")?)?,
        year_combine,
        bin_size: number("binSize")?,
        ci: read_ci(&object, WHAT)?,
    };
    let result = core_vpa_boot(lfq.inner(), &resamples, &options).map_err(|e| core_error(&e))?;
    Ok(vpa_boot_object(&result))
}

/// The result of `vpaBoot` (TypeScript: `VpaBoot`).
fn vpa_boot_object(v: &VpaBoot) -> JsValue {
    let r = &v.resamples;
    let object = Object::new();
    let n: Vec<f64> = r.iter().map(|x| x.n).collect();
    let b: Vec<f64> = r.iter().map(|x| x.b).collect();
    convert::set(&object, "N", &convert::float64_array(&n));
    convert::set(&object, "B", &convert::float64_array(&b));
    summaries_into(&object, &[("N", &v.n), ("B", &v.b)]);
    let fm_vec: Array = r
        .iter()
        .map(|x| {
            x.fm_vec.as_ref().map_or(JsValue::NULL, |f| {
                let o = Object::new();
                convert::set(&o, "midLengths", &convert::float64_array(&f.mid_lengths));
                convert::set(&o, "FM", &convert::float64_array(&f.fm));
                o.into()
            })
        })
        .collect();
    convert::set(&object, "FMvecVPA", &fm_vec.into());
    let plus_group: Array = r
        .iter()
        .map(|x| x.plus_group.map_or(JsValue::NULL, JsValue::from_bool))
        .collect();
    convert::set(&object, "plusGroup", &plus_group.into());
    let skip: Array = r
        .iter()
        .map(|x| x.skip.map_or(JsValue::NULL, |s| JsValue::from(s.r_name())))
        .collect();
    convert::set(&object, "skip", &skip.into());
    convert::set(
        &object,
        "nonIntegerCatch",
        &JsValue::from_bool(v.non_integer_catch),
    );
    let warnings: Array = v
        .r_warnings()
        .iter()
        .map(|w| JsValue::from_str(w))
        .collect();
    convert::set(&object, "warnings", &warnings.into());
    object.into()
}
