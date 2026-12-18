//! `predict_mod_boot`: the prediction model of each resample of a bootstrapped assessment,
//! TropFishR's `predict_mod(param, boot = boot)` (`predict_mod_boot`,
//! `parrotfish_core::prediction::predict_mod_boot`).
//!
//! The boot object is read as `vpa_boot` reads it ([`crate::boot`]), with `FMvecVPA` as
//! `vpa_boot` returns it; the result is converted in one function ([`predict_mod_boot_dict`]).

use numpy::PyArray1;
use parrotfish_core::boot::BootResample;
use parrotfish_core::prediction::{
    AgeUnit, BootModel, BootPredict, BootPredictOptions, BootPredictParams, BootSelection,
    predict_mod_boot as core_predict_mod_boot,
};
use parrotfish_core::vpa::VpaFmVec;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PyString};

use super::{optional, values_option};
use crate::boot::{BootRaw, item, mapping, same_length, seeds, summaries_into};
use crate::convert::float_values;
use crate::lfq::LfqData;
use crate::mortality::r_number;
use crate::vpa::lw_unit_arg;
use crate::{core_error, invalid};

/// `type`: R's `"ypr"` or `"ThompBell"`.
fn type_arg(value: &str) -> PyResult<BootModel> {
    match value {
        "ypr" => Ok(BootModel::Ypr),
        "ThompBell" => Ok(BootModel::ThompBell),
        // if(!(type %in% c("ThompBell", "ypr"))) stop(...)
        _ => Err(invalid("type has to be either 'ThompBell' or 'ypr'.")),
    }
}

/// Whether `bootSel` is `"VPA"`: R's `match.arg(bootSel, c("catchCurve", "VPA"))`, which
/// takes a prefix of either.
fn boot_sel_arg(value: &str) -> PyResult<bool> {
    if !value.is_empty() && "catchCurve".starts_with(value) {
        Ok(false)
    } else if !value.is_empty() && "VPA".starts_with(value) {
        Ok(true)
    } else {
        Err(invalid(format!(
            "boot_sel must be \"catchCurve\" or \"VPA\" (or R's prefix of one), got {value:?}"
        )))
    }
}

/// `boot["FMvecVPA"]` (R: `boot$misc$FMvecVPA`): per resample, a mapping of `midLengths` and
/// `FM`, as `vpa_boot` returns them, or `None` (R's `NULL`).
fn fm_vec_vpa(boot: &Bound<'_, pyo3::types::PyMapping>) -> PyResult<Vec<Option<VpaFmVec>>> {
    let Some(list) = item(boot, "FMvecVPA")?.filter(|v| !v.is_none()) else {
        // if(is.null(boot$misc$FMvecVPA)) stop(...)
        return Err(invalid(
            "bootSel = 'VPA' requires the fishing mortality at length of the VPA: run VPA with \
             boot first.",
        ));
    };
    list.try_iter()?
        .enumerate()
        .map(|(x, f)| {
            let f = f?;
            if f.is_none() {
                return Ok(None);
            }
            let what = format!("boot['FMvecVPA'][{x}]");
            let f = mapping(&what, &f)?;
            let column = |name: &str| {
                let c =
                    item(f, name)?.ok_or_else(|| invalid(format!("{what} must have {name}")))?;
                float_values(&format!("{what}[{name:?}]"), &c)
            };
            Ok(Some(VpaFmVec {
                mid_lengths: column("midLengths")?,
                fm: column("FM")?,
            }))
        })
        .collect()
}

/// The prediction model of each resample of a bootstrapped assessment: TropFishR's
/// ``predict_mod(param, boot = boot, type, FM_change, stock_size_1, age_unit, plus_group,
/// natMort, bootSel, LW_unit, binSize, CI)`` (``predict_mod_boot``).
///
/// For each resample of ``boot``, the yield per recruit (:func:`predict_mod_ypr`) or Thompson
/// and Bell's model with changes of the fishing mortality only
/// (:func:`predict_mod_thomp_bell`), run with the resample's ``Linf`` and ``K`` (``t0 = 0``),
/// its natural mortality, and its selection: with ``boot_sel="catchCurve"``, the selection
/// ogive of its ``L50`` and ``L75`` (a knife edge where they are equal) with its ``FM``, the
/// current fishing mortality; with ``"VPA"`` (Thompson and Bell only), the fishing mortality
/// at length of its VPA (:func:`parrotfish.vpa.vpa_boot`), whose largest finite value is the
/// current one. Then each resample's reference points ``F01``, ``Fmax``, ``F05`` and ``F04``,
/// the spawning potential ratio at the current fishing mortality, the current fishing
/// mortality over each reference point, and their summaries (``bootUniSummary``). Nothing is
/// drawn at random. A resample without a finite natural mortality, with an invalid
/// selection, or whose model stops, is skipped (its estimates NaN), as in R.
///
/// Parameters
/// ----------
/// lfq : LfqData
///     The length-frequency data (R: ``param``); only its mid-lengths are used.
/// boot : dict
///     A bootstrap result (R: ``boot``, an ``lfqBoot``): ``seed``, the seed of each resample;
///     ``boot_raw``, a dict of a sequence per estimate with at least ``Linf``, ``K``, the
///     column ``nat_mort`` names, and, with ``boot_sel="catchCurve"``, ``FM``, ``L50`` and
///     ``L75`` (of :func:`parrotfish.mortality.catch_curve_boot` with ``calc_ogive=True``);
///     and, with ``boot_sel="VPA"``, ``FMvecVPA`` (R's ``misc$FMvecVPA``), as
///     :func:`parrotfish.vpa.vpa_boot` returns it. Other keys are ignored.
/// type : {"ypr", "ThompBell"}
///     The prediction model.
/// FM_change : array_like of float
///     The fishing mortalities. ``None`` (R's default ``NA``) raises, as R stops.
/// nat_mort : str or array_like
///     The natural mortality of each resample: the name of a ``boot_raw`` column (R's
///     ``natMort``), or a value per resample; NaN is R's ``NA``. ``None`` (R's default
///     ``NULL``) raises, as R stops.
/// boot_sel : {"catchCurve", "VPA"}, default "catchCurve"
///     Where each resample's selection comes from (R: ``bootSel``); R's prefixes too.
/// a, b : float, optional
///     The length-weight relationship ``W = a L^b`` (R: ``param$par$a`` or ``param$a``, and
///     ``b``), ``a`` in kg or, with ``LW_unit="g"``, g. Thompson and Bell needs them.
/// Lmat, wmat : float, optional
///     The maturity ogive: with both, Thompson and Bell's spawning stock biomass, the SPR and
///     ``F04``.
/// Lr, tr : float, optional
///     The length or age at recruitment; the yield per recruit needs one.
/// stock_size_1 : float, optional
///     The number in the first class, for Thompson and Bell (default, ``None`` or NaN: 1000).
/// age_unit : {"year", "month"}, default "year"
///     As :func:`predict_mod_thomp_bell`.
/// plus_group : int, optional
///     As :func:`predict_mod_thomp_bell`, counted from 1 as R's row index.
/// LW_unit : {"kg", "g"}, default "kg"
///     The unit of the weight in the length-weight relationship; R's prefix ``"k"`` too.
/// bin_size : float, optional
///     The mid-lengths of ``lfq_modify(lfq, bin_size=bin_size)`` instead of ``lfq``'s (R:
///     ``binSize``; not with ``"VPA"``, whose resamples have their own); ``None`` or NaN (R's
///     ``NA``) does not re-bin.
/// ci : float, default 95
///     The confidence level of the intervals, in percent (R: ``CI``).
///
/// Returns
/// -------
/// dict
///     ``PredictModBoot``: the columns R adds to ``boot$bootRaw``, a float64 array each, NaN
///     where skipped: ``SPR`` (Thompson and Bell with ``Lmat`` and ``wmat`` only), ``F01``,
///     ``Fmax``, ``F05``, ``F04`` (as ``SPR``), and the current fishing mortality over each,
///     ``FF01``, ``FFmax``, ``FF05`` and ``FF04`` (as ``SPR``); ``columns``, their names in R's
///     order; their summaries (``bootUniSummary``), as R adds them to ``maxDen``, ``median``
///     and ``CI``: ``max_den``, ``median`` and ``ci`` (``(lo, up)``), dicts keyed by the
///     names; ``FMcurr``, each resample's current fishing mortality; ``skip``, why each
///     resample was skipped, R's text (``"M not available"``, ``"FM not available or <= 0"``,
///     ``"selectivity not available or invalid"``, ``"VPA estimates not available"``,
///     ``"prediction model failed"``), or ``None``; R's ``misc``: ``FM_change``, the fishing
///     mortalities of the last resample not skipped (``None`` when every one was), ``totY``
///     and ``meanB``, each resample's yield and biomass at each fishing mortality (``None``
///     where skipped), and ``predType``; and ``warnings``, R's warnings, word for word and in
///     R's order (``approx()``'s collapsed ties, the skipped resamples).
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops: no ``nat_mort``; ``boot`` without ``Linf``, ``K`` or the ``nat_mort``
///     column; a ``type`` other than R's; no ``FM_change``; Thompson and Bell without ``a`` or
///     ``b``; ypr without ``Lr`` and ``tr``; ``"catchCurve"`` without ``FM``, ``L50`` or
///     ``L75``; ``"VPA"`` with ypr, or without ``FMvecVPA``; :func:`parrotfish.lfq_modify`'s
///     errors with ``bin_size``; a missing ``Linf`` with ``"catchCurve"`` (R's ``if (NA)``);
///     and ``approx()`` without two finite SPR values. Also, where R has no defined result:
///     columns, ``nat_mort`` or ``FMvecVPA`` of other lengths than ``seed``, and
///     ``LW_unit``, ``age_unit`` or ``boot_sel`` other than R's values.
#[pyfunction]
#[pyo3(signature = (
    lfq, boot, *, r#type, FM_change = None, nat_mort = None, boot_sel = "catchCurve",
    a = None, b = None, Lmat = None, wmat = None, Lr = None, tr = None, stock_size_1 = None,
    age_unit = "year", plus_group = None, LW_unit = "kg", bin_size = None, ci = 95.0
))]
#[allow(non_snake_case, clippy::too_many_arguments)] // R's arguments, by R's names
pub(crate) fn predict_mod_boot<'py>(
    py: Python<'py>,
    lfq: &Bound<'py, LfqData>,
    boot: &Bound<'py, PyAny>,
    r#type: &str,
    FM_change: Option<&Bound<'py, PyAny>>,
    nat_mort: Option<&Bound<'py, PyAny>>,
    boot_sel: &str,
    a: Option<f64>,
    b: Option<f64>,
    Lmat: Option<f64>,
    wmat: Option<f64>,
    Lr: Option<f64>,
    tr: Option<f64>,
    stock_size_1: Option<f64>,
    age_unit: &str,
    plus_group: Option<f64>,
    LW_unit: &str,
    bin_size: Option<f64>,
    ci: f64,
) -> PyResult<Bound<'py, PyDict>> {
    let boot = mapping("boot", boot)?;
    let raw = BootRaw::of(boot)?;
    // if(is.null(natMort)) stop(...)
    let Some(nat_mort) = nat_mort.filter(|m| !m.is_none()) else {
        return Err(invalid(
            "Please provide the name of the column with natural mortality estimates in \
             boot$bootRaw (natMort).",
        ));
    };
    let nat_mort_column = nat_mort
        .cast::<PyString>()
        .ok()
        .map(|s| s.to_str().map(str::to_owned))
        .transpose()?;
    // checkBoot(boot, c("Linf", "K", natMort))
    let mut required = vec!["Linf", "K"];
    if let Some(name) = &nat_mort_column {
        required.push(name);
    }
    let mut columns = raw.require(&required)?.into_iter();
    let (linf, k) = (columns.next().expect("Linf"), columns.next().expect("K"));
    let nat_mort = match nat_mort_column {
        Some(_) => columns.next().expect("natMort"),
        None => float_values("nat_mort", nat_mort)?,
    };
    let model = type_arg(r#type)?;
    let seeds = seeds(boot)?;
    let n = seeds.len();
    same_length(
        n,
        &[("boot_raw['Linf']", linf.len()), ("boot_raw['K']", k.len())],
    )?;
    let resamples: Vec<BootResample> = (0..n)
        .map(|i| BootResample::new(seeds[i], linf[i], k[i]))
        .collect();

    let selection = if boot_sel_arg(boot_sel)? {
        BootSelection::Vpa(fm_vec_vpa(boot)?)
    } else {
        let [fm, l50, l75] = ["FM", "L50", "L75"].map(|name| raw.column(name));
        match (fm?, l50?, l75?) {
            (Some(fm), Some(l50), Some(l75)) => BootSelection::CatchCurve { fm, l50, l75 },
            // if(useSel && !all(c("L50", "L75", "FM") %in% names(bootRaw))) stop(...)
            _ => {
                return Err(invalid(
                    "bootSel = 'catchCurve' requires selectivity and fishing mortality \
                     estimates (L50, L75, FM): run catchCurve with boot, calc_ogive = TRUE and \
                     natMort first.",
                ));
            }
        }
    };
    // FM_change = NA, R's default
    let fm_change = values_option("FM_change", FM_change)?.unwrap_or_else(|| vec![f64::NAN]);
    let mut options = BootPredictOptions::new(model, fm_change, nat_mort, selection);
    options.stock_size_1 = stock_size_1;
    options.age_unit = age_unit.parse::<AgeUnit>().map_err(core_error)?;
    // R's row index; NaN is R's NA
    options.plus_group = plus_group
        .filter(|p| !p.is_nan())
        .map(|p| r_number("plus_group", p))
        .transpose()?;
    options.lw_unit = lw_unit_arg(LW_unit)?;
    options.bin_size = bin_size;
    options.ci = ci;
    let param = BootPredictParams {
        a,
        b,
        lmat: Lmat,
        wmat,
        lr: Lr,
        tr,
    };
    let lfq = &lfq.get().inner;
    let result = py
        .detach(|| core_predict_mod_boot(lfq, &param, &resamples, &options))
        .map_err(core_error)?;
    predict_mod_boot_dict(py, &result)
}

/// The dictionary [`predict_mod_boot`] returns.
fn predict_mod_boot_dict<'py>(py: Python<'py>, p: &BootPredict) -> PyResult<Bound<'py, PyDict>> {
    let r = &p.resamples;
    let dict = PyDict::new(py);
    for e in &p.estimates {
        dict.set_item(e.name, PyArray1::from_slice(py, &e.values))?;
    }
    let names: Vec<&str> = p.estimates.iter().map(|e| e.name).collect();
    dict.set_item("columns", PyList::new(py, names)?)?;
    let summaries: Vec<(&str, _)> = p.estimates.iter().map(|e| (e.name, &e.summary)).collect();
    summaries_into(&dict, &summaries)?;
    dict.set_item(
        "FMcurr",
        PyArray1::from_vec(py, r.iter().map(|x| x.fm_curr).collect()),
    )?;
    let skip: Vec<Option<&str>> = r.iter().map(|x| x.skip.map(|s| s.r_name())).collect();
    dict.set_item("skip", PyList::new(py, skip)?)?;
    dict.set_item("FM_change", optional(py, p.fm_change.as_deref()))?;
    let tot_y: Vec<_> = r.iter().map(|x| optional(py, x.tot_y.as_deref())).collect();
    dict.set_item("totY", PyList::new(py, tot_y)?)?;
    let mean_b: Vec<_> = r
        .iter()
        .map(|x| optional(py, x.mean_b.as_deref()))
        .collect();
    dict.set_item("meanB", PyList::new(py, mean_b)?)?;
    dict.set_item("predType", p.model.r_name())?;
    dict.set_item("warnings", PyList::new(py, p.r_warnings())?)?;
    Ok(dict)
}
