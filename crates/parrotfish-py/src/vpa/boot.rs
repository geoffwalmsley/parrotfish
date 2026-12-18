//! `vpa_boot`: the length-based VPA or cohort analysis of each resample of a bootstrapped
//! assessment, TropFishR's `VPA(param, boot = boot)` (`VPA_boot`,
//! `parrotfish_core::vpa::vpa_boot`).
//!
//! The boot object is read as `catch_curve_boot` reads it ([`crate::boot`]); the result is
//! converted in one function ([`vpa_boot_dict`]).

use numpy::PyArray1;
use parrotfish_core::mortality::BootResample;
use parrotfish_core::vpa::{VpaBoot, VpaBootLandings, VpaBootOptions, vpa_boot as core_vpa_boot};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PyString};

use super::raise::{per_group_arg, raise_by_arg};
use super::{algorithm_arg, analysis_type_arg, lw_unit_arg};
use crate::boot::{BootRaw, mapping, same_length, seeds, summaries_into, year_sel_arg};
use crate::convert::float_values;
use crate::lfq::LfqData;
use crate::{core_error, invalid};

/// The column `nat_mort` names, or its values; `fm`'s values, or `boot_raw["FM"]`. R's
/// `checkBoot(boot, c("Linf", "K", natMort, "FM"))`, after R's stop for no `natMort`.
struct Mortalities {
    linf: Vec<f64>,
    k: Vec<f64>,
    nat_mort: Vec<f64>,
    fm: Vec<f64>,
}

fn mortalities(
    raw: &BootRaw<'_>,
    nat_mort: Option<&Bound<'_, PyAny>>,
    fm: Option<&Bound<'_, PyAny>>,
) -> PyResult<Mortalities> {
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
    let fm = fm.filter(|f| !f.is_none());
    let mut required = vec!["Linf", "K"];
    if let Some(name) = &nat_mort_column {
        required.push(name);
    }
    if fm.is_none() {
        required.push("FM");
    }
    let mut columns = raw.require(&required)?.into_iter();
    let (linf, k) = (columns.next().expect("Linf"), columns.next().expect("K"));
    let nat_mort = match nat_mort_column {
        Some(_) => columns.next().expect("natMort"),
        None => float_values("nat_mort", nat_mort)?,
    };
    let fm = match fm {
        Some(f) => float_values("fm", f)?,
        None => columns.next().expect("FM"),
    };
    Ok(Mortalities {
        linf,
        k,
        nat_mort,
        fm,
    })
}

/// The length-based VPA or Jones' cohort analysis of each resample of a bootstrapped
/// assessment: TropFishR's ``VPA(param, boot = boot, catch_unit, catch_corFac, LW_unit,
/// landings, sampleWeight, raiseBy, analysis_type, algorithm, natMort, yearSel, yearCombine,
/// binSize, CI)`` (``VPA_boot``), without the plot.
///
/// For each resample of ``boot``, its data set is made again from its seed (``lfqResample``),
/// raised to the landings if they are given (``lfqRaise``), corrected by ``catch_cor_fac``,
/// summed to the catch of one year (``year_sel``, ``year_combine``), re-binned
/// (``bin_size``), given a plus group at the resample's ``Linf`` (the class whose upper limit
/// is nearest ``floor(Linf)``, when ``Linf`` is below the largest), and analysed with
/// :func:`vpa_length`: the resample's ``Linf``, ``K`` and natural mortality, and its fishing
/// mortality as the terminal F. Every draw is R's, so each resample's numbers, biomass and
/// fishing mortalities are TropFishR's. A resample without a finite natural mortality, without
/// a fishing mortality above 0, or whose VPA stops, is skipped (its estimates NaN), as in R.
///
/// Parameters
/// ----------
/// lfq : LfqData
///     The length-frequency data the bootstrap resampled (R: ``param``), the sampled numbers of
///     fish.
/// boot : dict
///     A bootstrap result (R: ``boot``, an ``lfqBoot``): ``seed``, the seed of each resample,
///     and ``boot_raw``, a dict of a sequence per estimate with at least ``Linf`` and ``K``, the
///     column ``nat_mort`` names, and ``FM`` unless ``fm`` is given; other keys are ignored.
///     :func:`parrotfish.elefan.fit_ga_boot` returns one; add the natural mortality of each
///     resample and the ``FM`` of :func:`parrotfish.mortality.catch_curve_boot` to its
///     ``boot_raw``.
/// nat_mort : str or array_like
///     The natural mortality of each resample: the name of a ``boot_raw`` column (R's
///     ``natMort``), or a value per resample; NaN is R's ``NA``. ``None`` (R's default
///     ``NULL``) raises, as R stops.
/// fm : array_like, optional
///     The fishing mortality of each resample, its terminal F; NaN is R's ``NA``. ``None``:
///     ``boot_raw["FM"]``, as R reads it.
/// a, b : float, optional
///     The length-weight relationship ``W = a L^b`` (R: ``param$par$a`` or ``param$a``, and
///     ``b``), ``a`` in kg or, with ``LW_unit="g"``, g. ``None`` (R's ``NULL``) raises, as R
///     stops.
/// catch_unit : str, optional
///     The unit of the catch, as :func:`vpa_length` takes it. ``None`` (R's ``NA``): numbers
///     of fish, without R's warning (``VPA_boot`` muffles it).
/// catch_cor_fac : float or array_like, optional
///     A raising factor for every sample, or one per sample of the selected years (R:
///     ``catch_corFac``). ``None`` or a first value of NaN (R's ``NA``): none.
/// LW_unit : {"kg", "g"}, default "kg"
///     The unit of the weight in the length-weight relationship; R's prefix ``"k"`` too.
/// landings, sample_weight, raise_by
///     R's ``landings``, ``sampleWeight`` and ``raiseBy``, as :func:`vpa_length` takes them:
///     every resample is raised to the landings before its years are selected and summed, its
///     sample weights estimated from its own fish unless ``sample_weight`` is given.
///     ``catch_unit`` has to be ``None`` then. Without ``landings`` the other two are not read.
/// analysis_type : {"VPA", "CA"}, default "VPA"
///     The VPA, or Jones' length-based cohort analysis.
/// algorithm : {"new", "old"}, default "new"
///     How the VPA solves for F, as :func:`vpa_length`.
/// year_sel : int or sequence of int, optional
///     The years of the samples to use (R: ``yearSel``); ``None`` (R's ``NA``): every sample.
/// year_combine : bool, default False
///     Sum the catches of several years (R: ``yearCombine``); without it, data of several
///     years raise, as R stops.
/// bin_size : float, optional
///     Re-bin each resample (R: ``binSize``); ``None`` or NaN (R's ``NA``) does not.
/// ci : float, default 95
///     The confidence level of the intervals, in percent (R: ``CI``).
///
/// Returns
/// -------
/// dict
///     ``VpaBoot``: the columns R adds to ``boot$bootRaw``, a float64 array each, ``N`` (the
///     stock's numbers, the sum of each resample's ``annualMeanNr``) and ``B`` (its biomass in
///     tonnes, the sum of ``meanBiomassTon``), NaN where skipped; their summaries
///     (``bootUniSummary``), as R adds them to ``maxDen``, ``median`` and ``CI``: ``max_den``,
///     ``median`` and ``ci`` (``(lo, up)``), dicts keyed by ``N`` and ``B``; ``FMvecVPA`` (R's
///     ``misc$FMvecVPA``): per resample, a dict of ``midLengths`` and ``FM`` (``FM_calc`` of
///     each class), or ``None`` where skipped; ``plus_group``: per resample, whether its last
///     class became a plus group at its ``Linf`` (``None`` when skipped before its data was
///     made); ``skip``: why each resample was skipped, R's text (``"M not available"``, ``"FM
///     not available or <= 0"``, ``"VPA failed"``), or ``None``; ``non_integer_catch``: counts
///     that are not whole numbers; and ``warnings``, R's warnings, word for word and in R's
///     order (``checkSampledLfq``'s, each resample's ``VPA`` warnings, the skipped resamples).
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops, in R's order: no ``nat_mort``; ``boot`` without ``Linf``, ``K``, the
///     ``nat_mort`` column or ``FM``; no ``a`` or ``b``; ``landings`` with a ``catch_unit``;
///     and, at the first resample that is not skipped for its mortalities,
///     :func:`parrotfish.lfq_resample`'s, :func:`lfq_raise`'s and
///     :func:`parrotfish.lfq_modify`'s errors, years not in the data, a ``catch_cor_fac`` of
///     another length than the samples, data of several years without ``year_combine``, a
///     plus group without a ``Linf`` or of data of one length class, and a plus group that is
///     not a mid-length. Also, where R has no defined result: columns, ``nat_mort`` or ``fm``
///     of other lengths than ``seed``, a raised or corrected count that is negative or
///     infinite, and ``analysis_type``, ``algorithm``, ``LW_unit`` or ``raise_by`` other than
///     R's values.
#[pyfunction]
#[pyo3(signature = (
    lfq, boot, *, nat_mort = None, fm = None, a = None, b = None, catch_unit = None,
    catch_cor_fac = None, LW_unit = "kg", landings = None, sample_weight = None,
    raise_by = "sample", analysis_type = "VPA", algorithm = "new", year_sel = None,
    year_combine = false, bin_size = None, ci = 95.0
))]
#[allow(non_snake_case, clippy::too_many_arguments)] // R's arguments, by R's names
pub(crate) fn vpa_boot<'py>(
    py: Python<'py>,
    lfq: &Bound<'py, LfqData>,
    boot: &Bound<'py, PyAny>,
    nat_mort: Option<&Bound<'py, PyAny>>,
    fm: Option<&Bound<'py, PyAny>>,
    a: Option<f64>,
    b: Option<f64>,
    catch_unit: Option<String>,
    catch_cor_fac: Option<&Bound<'py, PyAny>>,
    LW_unit: &str,
    landings: Option<&Bound<'py, PyAny>>,
    sample_weight: Option<&Bound<'py, PyAny>>,
    raise_by: &str,
    analysis_type: &str,
    algorithm: &str,
    year_sel: Option<&Bound<'py, PyAny>>,
    year_combine: bool,
    bin_size: Option<f64>,
    ci: f64,
) -> PyResult<Bound<'py, PyDict>> {
    let boot = mapping("boot", boot)?;
    let raw = BootRaw::of(boot)?;
    let m = mortalities(&raw, nat_mort, fm)?;
    let seeds = seeds(boot)?;
    let n = seeds.len();
    same_length(
        n,
        &[
            ("boot_raw['Linf']", m.linf.len()),
            ("boot_raw['K']", m.k.len()),
        ],
    )?;
    let resamples: Vec<BootResample> = (0..n)
        .map(|i| BootResample::new(seeds[i], m.linf[i], m.k[i]))
        .collect();

    let analysis_type = analysis_type_arg(analysis_type)?;
    let algorithm = algorithm_arg(algorithm)?;
    let landings = landings
        .filter(|l| !l.is_none())
        .map(|l| {
            Ok::<_, PyErr>(VpaBootLandings {
                landings: per_group_arg("landings", l)?,
                sample_weight: sample_weight
                    .filter(|w| !w.is_none())
                    .map(|w| per_group_arg("sample_weight", w))
                    .transpose()?,
                raise_by: raise_by_arg(raise_by)?,
            })
        })
        .transpose()?;
    let options = VpaBootOptions {
        nat_mort: m.nat_mort,
        fm: m.fm,
        a,
        b,
        catch_unit,
        catch_cor_fac: catch_cor_fac
            .filter(|c| !c.is_none())
            .map(|c| float_values("catch_cor_fac", c))
            .transpose()?
            .unwrap_or_default(),
        lw_unit: lw_unit_arg(LW_unit)?,
        landings,
        analysis_type,
        algorithm,
        year_sel: year_sel_arg(year_sel)?,
        year_combine,
        bin_size,
        ci,
    };
    let lfq = &lfq.get().inner;
    let result = py
        .detach(|| core_vpa_boot(lfq, &resamples, &options))
        .map_err(core_error)?;
    vpa_boot_dict(py, &result)
}

/// The dictionary [`vpa_boot`] returns.
fn vpa_boot_dict<'py>(py: Python<'py>, v: &VpaBoot) -> PyResult<Bound<'py, PyDict>> {
    let r = &v.resamples;
    let dict = PyDict::new(py);
    dict.set_item("N", PyArray1::from_vec(py, r.iter().map(|x| x.n).collect()))?;
    dict.set_item("B", PyArray1::from_vec(py, r.iter().map(|x| x.b).collect()))?;
    summaries_into(&dict, &[("N", &v.n), ("B", &v.b)])?;
    let fm_vec = r
        .iter()
        .map(|x| match &x.fm_vec {
            Some(f) => {
                let d = PyDict::new(py);
                d.set_item("midLengths", PyArray1::from_slice(py, &f.mid_lengths))?;
                d.set_item("FM", PyArray1::from_slice(py, &f.fm))?;
                Ok(d.into_any())
            }
            None => Ok(py.None().into_bound(py)),
        })
        .collect::<PyResult<Vec<_>>>()?;
    dict.set_item("FMvecVPA", PyList::new(py, fm_vec)?)?;
    let plus_group: Vec<Option<bool>> = r.iter().map(|x| x.plus_group).collect();
    dict.set_item("plus_group", PyList::new(py, plus_group)?)?;
    let skip: Vec<Option<&str>> = r.iter().map(|x| x.skip.map(|s| s.r_name())).collect();
    dict.set_item("skip", PyList::new(py, skip)?)?;
    dict.set_item("non_integer_catch", v.non_integer_catch)?;
    dict.set_item("warnings", PyList::new(py, v.r_warnings())?)?;
    Ok(dict)
}
