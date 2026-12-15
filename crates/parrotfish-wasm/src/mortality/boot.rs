//! `catchCurveBoot`: TropFishR's `catchCurve(param, boot = boot, ...)` (`catchCurve_boot`),
//! the catch curve of each resample of a bootstrapped growth analysis
//! (`parrotfish_core::mortality::catch_curve_boot`). The result is converted in one function
//! (`catch_curve_boot_object`).

use js_sys::{Array, Object};
use parrotfish_core::mortality::{
    BootResample, CatchCurveBoot, CatchCurveBootOptions, CatchCurveResample,
};
use wasm_bindgen::prelude::*;

use super::r_number;
use crate::boot::{BootObjectArg, BootRaw, pair, read_ci, same_length, seeds, summaries_into};
use crate::convert;
use crate::error::{core_error, invalid_argument};
use crate::lfq::LfqData;

#[wasm_bindgen]
extern "C" {
    /// `CatchCurveBootOptions` in TypeScript (`lib.rs`).
    #[wasm_bindgen(typescript_type = "CatchCurveBootOptions")]
    pub type CatchCurveBootOptionsArg;
}

/// The options of `catchCurveBoot`: the arguments of `catchCurve` that `catchCurve_boot`
/// takes, in camelCase.
const KEYS: [&str; 10] = [
    "cumulative",
    "calcOgive",
    "regInt",
    "agerange",
    "natMort",
    "robustReg",
    "yearSel",
    "yearCombine",
    "binSize",
    "CI",
];

/// Total mortality from the catch curve, for each resample of a bootstrapped growth analysis:
/// TropFishR's `catchCurve(param, boot = boot, ...)`, in
/// `parrotfish_core::mortality::catch_curve_boot`.
///
/// For each resample of `boot`, its data set is made again from its seed (`lfqResample`),
/// summed per year (`yearSel`, `yearCombine`), and the length-converted catch curve is fitted
/// with its `Linf` and `K` (and `C` and `ts`): through the points `ccAutoRegInt` chooses (or
/// `regInt`), with the selection ogive if asked. Every draw is R's. A resample whose catch
/// curve fails is skipped (its estimates `NaN`), as in R. The plot is not made.
///
/// `boot` is a boot object, as `elefanGaBoot` or `elefanSaBoot` returns: `seed`, and `bootRaw`
/// with at least `Linf` and `K` (and `C` and `ts`, used when both are there). `options` takes
/// `cumulative`, `calcOgive`, `regInt` (`[first, last]`, counted from 1; default `null`, R's
/// `NULL`: chosen per resample), `agerange` (`[lo, up]`), `natMort` (the name of a `bootRaw`
/// column, as R's, or a value per resample: `FM = Z - M`), `robustReg`, `yearSel` (a year or
/// an array of them; default every sample), `yearCombine`, `binSize` and `CI` (default 95).
///
/// Returns `{ Z, FM, L50, L75, maxDen, median, CI, intercept, points, knifeEdge, regint,
/// regInt, skip, noOgive, nonIntegerCatch }` (TypeScript: `CatchCurveBoot`).
#[wasm_bindgen(js_name = catchCurveBoot, unchecked_return_type = "CatchCurveBoot")]
pub fn catch_curve_boot(
    lfq: &LfqData,
    boot: BootObjectArg,
    options: Option<CatchCurveBootOptionsArg>,
) -> Result<JsValue, JsValue> {
    const WHAT: &str = "catchCurveBoot's options";
    let boot = JsValue::from(boot);
    let options = options.map_or(JsValue::UNDEFINED, JsValue::from);
    let object = convert::options(&options, &KEYS, WHAT)?.unwrap_or_default();
    let get = |key: &str| convert::get(&object, key, WHAT);
    let given = |key: &str| get(key).map(|v| (!(v.is_undefined() || v.is_null())).then_some(v));
    let flag = |key: &str| -> Result<bool, JsValue> {
        given(key)?.map_or(Ok(false), |v| convert::boolean(&v, key))
    };

    let raw = BootRaw::of(&boot)?;
    // checkBoot(boot, c("Linf", "K", natMort))
    let nat_mort = given("natMort")?;
    let nat_mort_column = nat_mort.as_ref().and_then(JsValue::as_string);
    let mut required = vec!["Linf", "K"];
    if let Some(name) = &nat_mort_column {
        required.push(name);
    }
    let mut columns = raw.require(&required)?.into_iter();
    let (linf, k) = (
        columns.next().unwrap_or_default(),
        columns.next().unwrap_or_default(),
    );
    let nat_mort = match (nat_mort, columns.next()) {
        (_, Some(column)) => Some(column),
        (Some(m), None) => Some(convert::f64_vec(&m, "natMort", true)?),
        (None, None) => None,
    };
    let seeds = seeds(&boot)?;
    let n = seeds.len();
    // bootGrowthPar: C and ts when bootRaw has both
    let seasonal = match (raw.column("C")?, raw.column("ts")?) {
        (Some(c), Some(ts)) => Some((c, ts)),
        _ => None,
    };
    let mut lengths = vec![
        ("boot.bootRaw.Linf", linf.len()),
        ("boot.bootRaw.K", k.len()),
    ];
    if let Some((c, ts)) = &seasonal {
        lengths.push(("boot.bootRaw.C", c.len()));
        lengths.push(("boot.bootRaw.ts", ts.len()));
    }
    same_length(n, &lengths)?;
    let resamples: Vec<BootResample> = (0..n)
        .map(|i| {
            let mut b = BootResample::new(seeds[i], linf[i], k[i]);
            if let Some((c, ts)) = &seasonal {
                (b.c, b.ts) = (c[i], ts[i]);
            }
            b
        })
        .collect();

    let pair_of = |key: &str, shape: &str| -> Result<Option<(JsValue, JsValue)>, JsValue> {
        let Some(v) = given(key)? else {
            return Ok(None);
        };
        let wrong = || invalid_argument(&format!("{key} must be {shape}"));
        if !Array::is_array(&v) {
            return Err(wrong());
        }
        let a: Array = v.unchecked_into();
        if a.length() != 2 {
            return Err(wrong());
        }
        Ok(Some((a.get(0), a.get(1))))
    };
    let reg_int = pair_of("regInt", "a pair [first, last], counted from 1")?
        .map(|(a, b)| Ok::<_, JsValue>((r_number(&a, "regInt")?, r_number(&b, "regInt")?)))
        .transpose()?;
    let agerange = pair_of("agerange", "a pair of ages [lo, up]")?
        .map(|(lo, up)| {
            Ok::<_, JsValue>([
                convert::number_arg(&lo, "agerange")?,
                convert::number_arg(&up, "agerange")?,
            ])
        })
        .transpose()?;
    let year_sel = match given("yearSel")? {
        None => Vec::new(),
        Some(v) if v.as_f64().is_some() => vec![convert::integer(&v, "yearSel")?],
        Some(v) => {
            let years = convert::f64_vec(&v, "yearSel", false)?;
            years
                .into_iter()
                .map(|y| {
                    convert::to_integer(y).ok_or_else(|| {
                        invalid_argument(&format!("yearSel must be whole years, got {y}"))
                    })
                })
                .collect::<Result<_, _>>()?
        }
    };
    let options = CatchCurveBootOptions {
        cumulative: flag("cumulative")?,
        calc_ogive: flag("calcOgive")?,
        reg_int,
        agerange,
        nat_mort,
        robust_reg: flag("robustReg")?,
        year_sel,
        year_combine: flag("yearCombine")?,
        bin_size: convert::optional_number(&get("binSize")?, "binSize")?,
        ci: read_ci(&object, WHAT)?,
    };
    let result = parrotfish_core::mortality::catch_curve_boot(lfq.inner(), &resamples, &options)
        .map_err(|e| core_error(&e))?;
    Ok(catch_curve_boot_object(&result, options.calc_ogive))
}

/// The result of `catchCurveBoot` (TypeScript: `CatchCurveBoot`).
fn catch_curve_boot_object(cc: &CatchCurveBoot, calc_ogive: bool) -> JsValue {
    let r = &cc.resamples;
    let column = |f: &dyn Fn(&CatchCurveResample) -> f64| {
        let values: Vec<f64> = r.iter().map(f).collect();
        convert::float64_array(&values)
    };
    let optional = |present: bool, f: fn(&CatchCurveResample) -> Option<f64>| {
        if present {
            column(&|x| f(x).unwrap_or(f64::NAN))
        } else {
            JsValue::NULL
        }
    };
    let object = Object::new();
    convert::set(&object, "Z", &column(&|x| x.z));
    convert::set(&object, "FM", &optional(cc.fm.is_some(), |x| x.fm));
    convert::set(&object, "L50", &optional(cc.l50.is_some(), |x| x.l50));
    convert::set(&object, "L75", &optional(cc.l75.is_some(), |x| x.l75));
    let mut summaries = vec![("Z", &cc.z)];
    for (name, s) in [("FM", &cc.fm), ("L50", &cc.l50), ("L75", &cc.l75)] {
        if let Some(s) = s {
            summaries.push((name, s));
        }
    }
    summaries_into(&object, &summaries);
    convert::set(&object, "intercept", &column(&|x| x.intercept));
    let points: Array = r
        .iter()
        .map(|x| {
            let p = Object::new();
            let xs: Vec<f64> = x.points.iter().map(|p| p.0).collect();
            let ys: Vec<f64> = x.points.iter().map(|p| p.1).collect();
            convert::set(&p, "x", &convert::float64_array(&xs));
            convert::set(&p, "y", &convert::float64_array(&ys));
            JsValue::from(p)
        })
        .collect();
    convert::set(&object, "points", &points.into());
    let knife_edge = if calc_ogive {
        let knife: Array = r.iter().map(|x| JsValue::from(x.knife_edge)).collect();
        knife.into()
    } else {
        JsValue::NULL
    };
    convert::set(&object, "knifeEdge", &knife_edge);
    convert::set(&object, "regint", &pair(cc.regint[0], cc.regint[1]));
    let reg_int: Array = r
        .iter()
        .map(|x| {
            x.reg_int.map_or(JsValue::NULL, |(a, b)| {
                Array::of2(&convert::number(a + 1), &convert::number(b + 1)).into()
            })
        })
        .collect();
    convert::set(&object, "regInt", &reg_int.into());
    let skip: Array = r
        .iter()
        .map(|x| x.skip.map_or(JsValue::NULL, |s| JsValue::from(s.r_name())))
        .collect();
    convert::set(&object, "skip", &skip.into());
    convert::set(&object, "noOgive", &convert::number(cc.no_ogive));
    convert::set(
        &object,
        "nonIntegerCatch",
        &JsValue::from_bool(cc.non_integer_catch),
    );
    object.into()
}
