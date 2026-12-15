//! `catch_curve_boot`: the catch curve with bootstrapped growth parameters, TropFishR's
//! `catchCurve(param, boot = boot)` (`parrotfish_core::mortality::catch_curve_boot`).
//!
//! The result is converted in one function ([`catch_curve_boot_dict`]).

use numpy::PyArray1;
use parrotfish_core::mortality::{BootResample, CatchCurveBoot, CatchCurveBootOptions};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PyString};

use super::r_number;
use crate::boot::{BootRaw, mapping, same_length, seeds, summaries_into};
use crate::convert::{float_values, repr};
use crate::lfq::LfqData;
use crate::{core_error, invalid};

/// Total mortality from the catch curve, for each resample of a bootstrapped growth analysis:
/// TropFishR's ``catchCurve(param, boot = boot, ...)`` (``catchCurve_boot``).
///
/// For each resample of ``boot``, its data set is made again from its seed (``lfqResample``),
/// summed per year (``year_sel``, ``year_combine``), and the length-converted catch curve is
/// fitted with its ``Linf`` and ``K`` (and ``C`` and ``ts``): with ``auto=True`` for the points,
/// then through those ``ccAutoRegInt`` chooses (or ``reg_int``), with the selection ogive if
/// asked. Every draw is R's, so each resample's Z, ``L50`` and ``L75`` are TropFishR's. A
/// resample whose catch curve fails is skipped (its estimates NaN), as in R. The plot is not
/// made.
///
/// Parameters
/// ----------
/// lfq : LfqData
///     The length-frequency data the bootstrap resampled (R: ``param``).
/// boot : dict
///     A bootstrap result, as :func:`parrotfish.elefan.fit_ga_boot` or
///     :func:`parrotfish.elefan.fit_sa_boot` returns (R: ``boot``, an ``lfqBoot``): ``seed``,
///     the seed of each resample, and ``boot_raw``, a dict of a sequence per estimate with at
///     least ``Linf`` and ``K`` (and ``C`` and ``ts``, used when both are there); other keys
///     are ignored.
/// cumulative : bool, default False
///     The cumulative catch curve (R: ``cumulative``).
/// calc_ogive : bool, default False
///     Also estimate the selection ogive's ``L50`` and ``L75`` (R: ``calc_ogive``).
/// reg_int : pair of int, optional
///     The first and last point of every resample's regression, counted from 1 as in R (R:
///     ``reg_int``). ``None`` (R's ``NULL``) chooses them per resample (``ccAutoRegInt``).
/// agerange : pair of float, optional
///     Limit the automatic regression to the points nearest these two ages (R: ``agerange``).
/// nat_mort : str or array_like, optional
///     Natural mortality, for ``FM = Z - M``: the name of a ``boot_raw`` column (R's
///     ``natMort``), or a value per resample. ``None`` (R's ``NULL``): no FM.
/// robust_reg : bool, default False
///     Drop the last point of the automatic regression when the last three points are much
///     flatter than the rest (R: ``robustReg``).
/// year_sel : int or sequence of int, optional
///     The years of the samples to use (R: ``yearSel``); ``None`` (R's ``NA``): every sample.
/// year_combine : bool, default False
///     Sum the catches of several years (R: ``yearCombine``); without it, data of several years
///     raise, as R stops.
/// bin_size : float, optional
///     Re-bin each resample first (R: ``binSize``); ``None`` or NaN (R's ``NA``) does not.
/// ci : float, default 95
///     The confidence level of the intervals, in percent (R: ``CI``).
///
/// Returns
/// -------
/// dict
///     The columns R adds to ``boot$bootRaw``, a float64 array each: ``Z``, and ``FM`` (with
///     ``nat_mort``), ``L50`` and ``L75`` (with ``calc_ogive``), else ``None``; their summaries
///     (``bootUniSummary``), as R adds them to ``maxDen``, ``median`` and ``CI``: ``max_den``,
///     ``median`` and ``ci`` (``(lo, up)``), dicts keyed by those names; R's ``misc``:
///     ``intercept`` (``intsCC``, per resample), ``points`` (``datcc``: per resample, a dict of
///     ``x`` and ``y``, the regression's points; empty when skipped), ``knife_edge``
///     (``knifeEdge``, a bool array, with ``calc_ogive``; else ``None``) and ``regint``
///     (``(lo, up)``, the range of every regression's x); and what R warns about: ``reg_int``
///     (each resample's first and last point, counted from 1, or ``None`` when skipped before
///     they were chosen), ``skip`` (why each resample was skipped, R's text: ``"catch curve
///     failed"``, ``"no descending limb found"``, ``"regression failed"``, ``"positive
///     slope"``, or ``None``), ``no_ogive`` (the resamples whose ogive could not be estimated)
///     and ``non_integer_catch`` (counts that are not whole numbers: R warns that the catch
///     should be numbers of fish).
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops: ``boot`` without ``Linf`` or ``K`` (or the ``nat_mort`` column),
///     ``calc_ogive`` with ``cumulative``, years not in the data, data of several years
///     without ``year_combine``, and :func:`parrotfish.lfq_resample`'s and
///     :func:`parrotfish.lfq_modify`'s errors at the first resample that has them; and for
///     columns of other lengths than ``seed``.
#[pyfunction]
#[pyo3(signature = (
    lfq, boot, *, cumulative = false, calc_ogive = false, reg_int = None, agerange = None,
    nat_mort = None, robust_reg = false, year_sel = None, year_combine = false, bin_size = None,
    ci = 95.0
))]
#[allow(clippy::too_many_arguments)] // R's arguments
pub(crate) fn catch_curve_boot<'py>(
    py: Python<'py>,
    lfq: &Bound<'py, LfqData>,
    boot: &Bound<'py, PyAny>,
    cumulative: bool,
    calc_ogive: bool,
    reg_int: Option<&Bound<'py, PyAny>>,
    agerange: Option<&Bound<'py, PyAny>>,
    nat_mort: Option<&Bound<'py, PyAny>>,
    robust_reg: bool,
    year_sel: Option<&Bound<'py, PyAny>>,
    year_combine: bool,
    bin_size: Option<f64>,
    ci: f64,
) -> PyResult<Bound<'py, PyDict>> {
    let boot = mapping("boot", boot)?;
    let raw = BootRaw::of(boot)?;
    // checkBoot(boot, c("Linf", "K", natMort))
    let nat_mort = nat_mort.filter(|m| !m.is_none());
    let nat_mort_column = nat_mort
        .and_then(|m| m.cast::<PyString>().ok())
        .map(|s| s.to_str().map(str::to_owned))
        .transpose()?;
    let mut required = vec!["Linf", "K"];
    if let Some(name) = &nat_mort_column {
        required.push(name);
    }
    let mut columns = raw.require(&required)?.into_iter();
    let (linf, k) = (columns.next().expect("Linf"), columns.next().expect("K"));
    let nat_mort = match (nat_mort, columns.next()) {
        (_, Some(column)) => Some(column),
        (Some(m), None) => Some(float_values("nat_mort", m)?),
        (None, None) => None,
    };
    let seeds = seeds(boot)?;
    let n = seeds.len();
    // bootGrowthPar: C and ts when bootRaw has both
    let seasonal = match (raw.column("C")?, raw.column("ts")?) {
        (Some(c), Some(ts)) => Some((c, ts)),
        _ => None,
    };
    let mut lengths = vec![("boot_raw['Linf']", linf.len()), ("boot_raw['K']", k.len())];
    if let Some((c, ts)) = &seasonal {
        lengths.push(("boot_raw['C']", c.len()));
        lengths.push(("boot_raw['ts']", ts.len()));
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

    let reg_int = reg_int
        .filter(|r| !r.is_none())
        .map(|r| match float_values("reg_int", r)?[..] {
            [a, b] => Ok((r_number("reg_int", a)?, r_number("reg_int", b)?)),
            _ => Err(invalid(format!(
                "reg_int must be a pair (first, last), got {}",
                repr(r)
            ))),
        })
        .transpose()?;
    let agerange = agerange
        .filter(|a| !a.is_none())
        .map(|a| match float_values("agerange", a)?[..] {
            [lo, up] => Ok([lo, up]),
            _ => Err(invalid(format!(
                "agerange must be a pair of ages, got {}",
                repr(a)
            ))),
        })
        .transpose()?;
    let year_sel = match year_sel.filter(|y| !y.is_none()) {
        None => Vec::new(),
        Some(y) => match y.extract::<i32>() {
            Ok(year) => vec![year],
            Err(_) => y.extract::<Vec<i32>>().map_err(|_| {
                invalid(format!(
                    "year_sel must be a year or a sequence of years (integers), got {}",
                    repr(y)
                ))
            })?,
        },
    };
    let options = CatchCurveBootOptions {
        cumulative,
        calc_ogive,
        reg_int,
        agerange,
        nat_mort,
        robust_reg,
        year_sel,
        year_combine,
        bin_size,
        ci,
    };
    let lfq = &lfq.get().inner;
    let result = py
        .detach(|| parrotfish_core::mortality::catch_curve_boot(lfq, &resamples, &options))
        .map_err(core_error)?;
    catch_curve_boot_dict(py, &result, calc_ogive)
}

/// The dictionary [`catch_curve_boot`] returns.
fn catch_curve_boot_dict<'py>(
    py: Python<'py>,
    cc: &CatchCurveBoot,
    calc_ogive: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let r = &cc.resamples;
    let dict = PyDict::new(py);
    let column = |values: Vec<f64>| PyArray1::from_vec(py, values);
    let optional =
        |present: bool, f: fn(&parrotfish_core::mortality::CatchCurveResample) -> Option<f64>| {
            present.then(|| column(r.iter().map(|x| f(x).unwrap_or(f64::NAN)).collect()))
        };
    dict.set_item("Z", column(r.iter().map(|x| x.z).collect()))?;
    dict.set_item("FM", optional(cc.fm.is_some(), |x| x.fm))?;
    dict.set_item("L50", optional(cc.l50.is_some(), |x| x.l50))?;
    dict.set_item("L75", optional(cc.l75.is_some(), |x| x.l75))?;
    let mut summaries = vec![("Z", &cc.z)];
    for (name, s) in [("FM", &cc.fm), ("L50", &cc.l50), ("L75", &cc.l75)] {
        if let Some(s) = s {
            summaries.push((name, s));
        }
    }
    summaries_into(&dict, &summaries)?;
    dict.set_item("intercept", column(r.iter().map(|x| x.intercept).collect()))?;
    let points = r
        .iter()
        .map(|x| {
            let d = PyDict::new(py);
            d.set_item("x", column(x.points.iter().map(|p| p.0).collect()))?;
            d.set_item("y", column(x.points.iter().map(|p| p.1).collect()))?;
            Ok(d)
        })
        .collect::<PyResult<Vec<_>>>()?;
    dict.set_item("points", PyList::new(py, points)?)?;
    if calc_ogive {
        let knife: Vec<bool> = r.iter().map(|x| x.knife_edge).collect();
        dict.set_item("knife_edge", PyArray1::from_vec(py, knife))?;
    } else {
        dict.set_item("knife_edge", py.None())?;
    }
    dict.set_item("regint", (cc.regint[0], cc.regint[1]))?;
    let reg_int: Vec<Option<(usize, usize)>> = r
        .iter()
        .map(|x| x.reg_int.map(|(a, b)| (a + 1, b + 1)))
        .collect();
    dict.set_item("reg_int", PyList::new(py, reg_int)?)?;
    let skip: Vec<Option<&str>> = r.iter().map(|x| x.skip.map(|s| s.r_name())).collect();
    dict.set_item("skip", PyList::new(py, skip)?)?;
    dict.set_item("no_ogive", cc.no_ogive)?;
    dict.set_item("non_integer_catch", cc.non_integer_catch)?;
    Ok(dict)
}
