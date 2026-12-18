//! `parrotfish.vpa`: virtual population analysis and cohort analysis, TropFishR's `VPA`
//! (`parrotfish_core::vpa`): `vpa_age` and `vpa_length`; `vpa_boot`, `VPA` with `boot`
//! ([`boot`]); and `lfqRaise`, which raises the samples to the landings ([`raise`]).
//!
//! The data are taken as `catch_curve` and `catch_curve_age` take them (the helpers of
//! [`crate::mortality`]), `vpa_length`'s with its dates; the result is converted in one
//! function ([`vpa_dict`]).

use chrono::NaiveDate;
use numpy::PyArray1;
use parrotfish_core::mortality::AgeClasses;
use parrotfish_core::vpa::{
    self as core, Algorithm, AnalysisType, LwUnit, Vpa, VpaLandings, VpaOptions, VpaParams,
};
use pyo3::exceptions::PyTypeError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PyMapping};

use crate::convert::{float_values, repr};
use crate::mortality::{
    OwnedAges, ages_arg, catch_arg, catch_columns_arg, data_mapping, dated_length_data,
};
use crate::{core_error, invalid};

pub(crate) mod boot;
pub(crate) mod raise;

use raise::{per_group_arg, raise_by_arg, raising_dict};

/// The keys of `par` that `VPA` reads.
const PARAMS: [&str; 5] = ["M", "a", "b", "Linf", "K"];

/// The keys of `par` that `VPA` does not use (R reads `t0`, `C` and `ts`, and drops them),
/// ignored so that the `par` of an ELEFAN fit can be passed as it is.
const IGNORED: [&str; 5] = ["t0", "C", "ts", "t_anchor", "phiL"];

/// `par`: a mapping of `M` (a number, or one per class), `a`, `b`, `Linf` and `K`, by R's
/// names. A key left out or `None` is R's `NULL` (the core stops where R does); NaN is R's
/// `NA`. `t0`, `C`, `ts`, `t_anchor` and `phiL` are ignored; any other key raises.
fn par_arg(value: &Bound<'_, PyAny>) -> PyResult<VpaParams> {
    let mapping = value.cast::<PyMapping>().map_err(|_| {
        PyTypeError::new_err(format!(
            "par must be a dict (a mapping), got {}",
            value
                .get_type()
                .name()
                .map_or_else(|_| "?".into(), |n| n.to_string())
        ))
    })?;
    let mut params = VpaParams::default();
    for item in mapping.items()?.iter() {
        let (key, v): (Bound<'_, PyAny>, Bound<'_, PyAny>) = item.extract()?;
        let key: String = key
            .extract()
            .map_err(|_| invalid(format!("par: keys must be strings, got {}", repr(&key))))?;
        if IGNORED.contains(&key.as_str()) {
            continue;
        }
        if !PARAMS.contains(&key.as_str()) {
            return Err(invalid(format!(
                "par: unknown parameter '{key}'; VPA reads {}",
                PARAMS.join(", ")
            )));
        }
        if v.is_none() {
            continue;
        }
        if key == "M" {
            params.m = float_values("par: M", &v)?;
            continue;
        }
        let number = v
            .extract::<f64>()
            .map_err(|_| invalid(format!("par: {key} must be a number, got {}", repr(&v))))?;
        match key.as_str() {
            "a" => params.a = Some(number),
            "b" => params.b = Some(number),
            "Linf" => params.linf = Some(number),
            _ => params.k = Some(number),
        }
    }
    Ok(params)
}

/// `LW_unit`: R's `"kg"` or `"g"`, and R's prefix `"k"`, as `lwUnitA`'s `match.arg()` takes it
/// (VPA.R, line 749).
pub(crate) fn lw_unit_arg(value: &str) -> PyResult<LwUnit> {
    match value {
        "kg" | "k" => Ok(LwUnit::Kg),
        "g" => Ok(LwUnit::G),
        other => Err(invalid(format!(
            "LW_unit must be \"kg\" or \"g\" (or R's prefix \"k\"), got {other:?}"
        ))),
    }
}

/// `analysis_type`: R's `"VPA"` or `"CA"`.
pub(crate) fn analysis_type_arg(value: &str) -> PyResult<AnalysisType> {
    match value {
        "VPA" => Ok(AnalysisType::Vpa),
        "CA" => Ok(AnalysisType::Ca),
        other => Err(invalid(format!(
            "analysis_type must be \"VPA\" or \"CA\", got {other:?}"
        ))),
    }
}

/// `algorithm`: R's `"new"` or `"old"`.
pub(crate) fn algorithm_arg(value: &str) -> PyResult<Algorithm> {
    match value {
        "new" => Ok(Algorithm::New),
        "old" => Ok(Algorithm::Old),
        other => Err(invalid(format!(
            "algorithm must be \"new\" or \"old\", got {other:?}"
        ))),
    }
}

/// `landings`, `sampleWeight` and `raiseBy`, with the data's dates. Without `landings` (`None`,
/// R's `NULL`) the other two are not read, as in R.
fn landings_arg(
    landings: Option<&Bound<'_, PyAny>>,
    sample_weight: Option<&Bound<'_, PyAny>>,
    raise_by: &str,
    dates: Option<Vec<NaiveDate>>,
) -> PyResult<Option<VpaLandings>> {
    let Some(landings) = landings.filter(|l| !l.is_none()) else {
        return Ok(None);
    };
    Ok(Some(VpaLandings {
        landings: per_group_arg("landings", landings)?,
        sample_weight: sample_weight
            .filter(|w| !w.is_none())
            .map(|w| per_group_arg("sample_weight", w))
            .transpose()?,
        raise_by: raise_by_arg(raise_by)?,
        dates,
    }))
}

/// `VPA`'s options, by R's names in snake case; `None` is R's `NA`. R's `analysis_type` and
/// `algorithm` take R's values only; `LW_unit` also R's prefix `"k"` ([`lw_unit_arg`]).
#[allow(non_snake_case, clippy::too_many_arguments)] // R's arguments
fn options_arg(
    catch_columns: Option<&Bound<'_, PyAny>>,
    catch_unit: Option<String>,
    catch_cor_fac: Option<f64>,
    terminal_F: Option<f64>,
    terminal_E: Option<f64>,
    analysis_type: &str,
    algorithm: &str,
    plus_group: bool,
    LW_unit: &str,
    landings: Option<VpaLandings>,
) -> PyResult<VpaOptions> {
    let analysis_type = analysis_type_arg(analysis_type)?;
    let algorithm = algorithm_arg(algorithm)?;
    let lw_unit = lw_unit_arg(LW_unit)?;
    Ok(VpaOptions {
        catch_columns: catch_columns_arg(catch_columns)?,
        catch_unit,
        catch_cor_fac,
        terminal_f: terminal_F,
        terminal_e: terminal_E,
        analysis_type,
        algorithm,
        plus_group,
        lw_unit,
        landings,
    })
}

/// The result as a dict: R's names (`classes.num` and `catch.cohort` with `_`), `None` for
/// what R's result does not have (`catch_cohort` for length data, the weights for age data,
/// `raising` without landings), and R's warnings and printed messages as texts.
fn vpa_dict<'py>(py: Python<'py>, vpa: &Vpa) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    let optional = |key: &str, v: &Option<Vec<f64>>| match v {
        Some(v) => dict.set_item(key, PyArray1::from_slice(py, v)),
        None => dict.set_item(key, py.None()),
    };
    dict.set_item("classes_num", PyArray1::from_slice(py, &vpa.classes_num))?;
    optional("catch_cohort", &vpa.catch_cohort)?;
    dict.set_item(
        "catch_numbers",
        PyArray1::from_slice(py, &vpa.catch_numbers),
    )?;
    dict.set_item("FM_calc", PyArray1::from_slice(py, &vpa.fm_calc))?;
    dict.set_item("Z", PyArray1::from_slice(py, &vpa.z))?;
    dict.set_item("survivors_L1", PyArray1::from_slice(py, &vpa.survivors_l1))?;
    dict.set_item("survivors_L2", PyArray1::from_slice(py, &vpa.survivors_l2))?;
    dict.set_item(
        "annualMeanNr",
        PyArray1::from_slice(py, &vpa.annual_mean_nr),
    )?;
    dict.set_item("natLoss", PyArray1::from_slice(py, &vpa.nat_loss))?;
    optional("meanBodyWeight", &vpa.mean_body_weight)?;
    optional("meanBiomassTon", &vpa.mean_biomass_ton)?;
    optional("yieldTon", &vpa.yield_ton)?;
    match &vpa.raising {
        Some(raising) => dict.set_item("raising", raising_dict(py, raising)?)?,
        None => dict.set_item("raising", py.None())?,
    }
    let warnings: Vec<&str> = vpa.warnings.iter().map(|w| w.message()).collect();
    dict.set_item("warnings", PyList::new(py, warnings)?)?;
    let messages: Vec<&str> = vpa.messages.iter().map(|m| m.text()).collect();
    dict.set_item("messages", PyList::new(py, messages)?)?;
    Ok(dict)
}

/// Virtual population analysis or Pope's cohort analysis of age composition data: TropFishR's
/// ``VPA(param, catch_columns, catch_unit, catch_corFac, terminalF, terminalE, analysis_type,
/// algorithm, plus_group, LW_unit, landings, sampleWeight, raiseBy)`` with ``param$age``,
/// without the plot.
///
/// From the catch of each age and natural mortality ``M``, the numbers of fish that reached
/// each age (``survivors_L1``) and the fishing mortality of each age (``FM_calc``) are
/// reconstructed from the oldest age down, starting from the terminal fishing mortality or
/// exploitation rate. The cohort analysis (``"CA"``) is Pope's, the catch taken in the middle
/// of the year; the VPA solves the catch equation for F in each age. ``boot`` is
/// :func:`vpa_boot`, for length data.
///
/// Parameters
/// ----------
/// data : dict
///     The data (R: ``param``): ``age`` (R: ``age``), numbers or strings (``"7+"``: R reads the
///     text up to a ``+``), and ``catch``: a 1-dimensional array is R's catch vector (a pseudo
///     cohort, one catch per age), a 2-dimensional one R's matrix (a row per age, a column per
///     year) and a pandas DataFrame R's data frame. A matrix without ``catch_columns`` is
///     followed as the real cohort on its diagonal.
/// par : dict
///     The parameters (R: ``param$par``, or ``M``, ``a``, ``b`` in ``param``), by TropFishR's
///     names: ``M``, natural mortality, a number or one per age; ``a`` and ``b``, the
///     length-weight relationship (not used for age data, but required, as in R). A key left
///     out or ``None`` is missing (R's ``NULL``), NaN is R's ``NA``. ``Linf`` and ``K`` are
///     taken, as R reads them, but not used; ``t0``, ``C``, ``ts``, ``t_anchor`` and ``phiL``
///     are ignored, so the ``par`` of an ELEFAN fit can be passed as it is; any other key
///     raises.
/// catch_columns : int or sequence of int, optional
///     The columns of a catch matrix to use, counted from 1 as in R; several are summed
///     (``rowSums(na.rm = TRUE)``). Not taken for a vector.
/// catch_unit : str, optional
///     The unit of the catch, as R spells it: ``None`` (R's ``NA``, numbers, with R's
///     warning), ``"'000"`` (thousands) or ``"'000000"`` (millions), and R's other spellings.
/// catch_cor_fac : float, optional
///     A raising factor for the catch (R: ``catch_corFac``).
/// terminal_F : float, optional
///     The fishing mortality of the last age (R: ``terminalF``), above 0.
/// terminal_E : float, optional
///     The exploitation rate of the last age (R: ``terminalE``), between 0 and 1. One of
///     ``terminal_F`` and ``terminal_E`` is needed; given both, ``terminal_E`` is ignored, with
///     R's warning.
/// analysis_type : {"VPA", "CA"}, default "VPA"
///     The VPA, or Pope's cohort analysis.
/// algorithm : {"new", "old"}, default "new"
///     How the VPA solves for F: R's ``optimise()``, or Sparre and Venema's trial and error.
/// plus_group : bool, default True
///     The last age is a plus group: its survivors are ``C / E``.
/// LW_unit : {"kg", "g"}, default "kg"
///     The unit of the weight in the length-weight relationship (``a`` is divided by 1000 for
///     ``"g"``). R's ``match.arg()`` also takes the prefix ``"k"`` for ``"kg"``.
/// landings, sample_weight, raise_by
///     R's ``landings``, ``sampleWeight`` and ``raiseBy``, as :func:`vpa_length` takes them.
///     Landings raise length data only: given for age data they raise, as R stops.
///
/// Returns
/// -------
/// dict
///     ``Vpa``: one value per age, by R's names: ``classes_num`` (R: ``classes.num``),
///     ``catch_cohort`` (R: ``catch.cohort``, the catch used), ``catch_numbers``,
///     ``FM_calc``, ``Z``, ``survivors_L1``, ``survivors_L2``, ``annualMeanNr`` and
///     ``natLoss``; ``meanBodyWeight``, ``meanBiomassTon``, ``yieldTon`` and ``raising`` are
///     ``None``; ``warnings``, R's warnings, and ``messages``, what R prints, as texts in R's
///     order.
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops, in R's order: neither terminal value, ``terminal_F`` not above 0,
///     ``terminal_E`` outside (0, 1), or either not finite; ``landings``; ``catch_columns`` for
///     a vector or
///     beyond the matrix; no ``a`` or ``b``; no ``M``; a vector of another length than the
///     ages; a real cohort longer than the ages; a catch in weight or an unknown ``catch_unit``;
///     no catch; a single age for the VPA; a missing value in the old algorithm's test. Also,
///     where R has no defined result: no ages, an empty age, column numbers below 1 or not
///     whole, and ``analysis_type``, ``algorithm`` or ``LW_unit`` other than R's values.
#[pyfunction]
#[pyo3(signature = (
    data, par, *, catch_columns = None, catch_unit = None, catch_cor_fac = None,
    terminal_F = None, terminal_E = None, analysis_type = "VPA", algorithm = "new",
    plus_group = true, LW_unit = "kg", landings = None, sample_weight = None,
    raise_by = "sample"
))]
#[allow(non_snake_case, clippy::too_many_arguments)] // R's arguments, by R's names
pub(crate) fn vpa_age<'py>(
    py: Python<'py>,
    data: &Bound<'py, PyAny>,
    par: &Bound<'py, PyAny>,
    catch_columns: Option<&Bound<'py, PyAny>>,
    catch_unit: Option<String>,
    catch_cor_fac: Option<f64>,
    terminal_F: Option<f64>,
    terminal_E: Option<f64>,
    analysis_type: &str,
    algorithm: &str,
    plus_group: bool,
    LW_unit: &str,
    landings: Option<&Bound<'py, PyAny>>,
    sample_weight: Option<&Bound<'py, PyAny>>,
    raise_by: &str,
) -> PyResult<Bound<'py, PyDict>> {
    let (age, catch) = data_mapping(data, "age", "a dict")?;
    let ages = ages_arg(&age)?;
    let catch = catch_arg(&catch)?;
    let params = par_arg(par)?;
    let options = options_arg(
        catch_columns,
        catch_unit,
        catch_cor_fac,
        terminal_F,
        terminal_E,
        analysis_type,
        algorithm,
        plus_group,
        LW_unit,
        landings_arg(landings, sample_weight, raise_by, None)?,
    )?;
    let vpa = py
        .detach(|| match &ages {
            OwnedAges::Numeric(a) => {
                core::vpa_age(AgeClasses::Numeric(a), catch.view(), &params, &options)
            }
            OwnedAges::Labels(labels) => {
                let labels: Vec<&str> = labels.iter().map(String::as_str).collect();
                core::vpa_age(AgeClasses::Labels(&labels), catch.view(), &params, &options)
            }
        })
        .map_err(core_error)?;
    vpa_dict(py, &vpa)
}

/// Length-based virtual population analysis or Jones' length-based cohort analysis:
/// TropFishR's ``VPA(param, catch_columns, catch_unit, catch_corFac, terminalF, terminalE,
/// analysis_type, algorithm, plus_group, LW_unit, landings, sampleWeight, raiseBy)`` with
/// ``param$midLengths``, without the plot.
///
/// From the catch of each length class, natural mortality ``M`` and the growth parameters, the
/// numbers of fish that reached each class (``survivors_L1``) and the fishing mortality of
/// each class (``FM_calc``) are reconstructed from the largest class down, with the time each
/// class takes to grow through it from the VBGF, starting from the terminal fishing mortality
/// or exploitation rate; and the mean body weight, biomass and yield of each class. With
/// ``landings``, the catch is the sampled numbers of fish, which are first raised to the
/// landings (:func:`lfq_raise`). ``boot`` is :func:`vpa_boot`.
///
/// Parameters
/// ----------
/// data : LfqData or dict
///     The data (R: ``param``), as :func:`parrotfish.mortality.catch_curve` takes it: an
///     :class:`LfqData` (its catch matrix, a column per sample), or a dict of ``mid_lengths``
///     (R: ``midLengths``) and ``catch`` (a 1-dimensional array is R's catch vector, a
///     2-dimensional one R's matrix, a pandas DataFrame R's data frame). The catch is the total
///     catch of the stock in a year (numbers, or see ``catch_unit``), or with ``landings`` the
///     sampled numbers. The dict may also have ``dates`` (R: ``dates``, as :class:`LfqData`
///     takes them; ``None`` or left out is R's ``NULL``), the sampling date of each column of
///     the catch, which only ``landings`` uses.
/// par : dict
///     The parameters (R: ``param$par``, or ``M``, ``a``, ``b``, ``Linf``, ``K`` in
///     ``param``), by TropFishR's names: ``M``, natural mortality, a number or one per class;
///     ``a`` and ``b``, the length-weight relationship ``W = a L^b``; ``Linf`` and ``K``, the
///     growth parameters. A key left out or ``None`` is missing (R's ``NULL``), NaN is R's
///     ``NA``. ``t0``, ``C``, ``ts``, ``t_anchor`` and ``phiL`` are ignored, as by R's ``VPA``,
///     so the ``par`` of an ELEFAN fit can be passed as it is; any other key raises.
/// catch_columns : int or sequence of int, optional
///     The columns of a catch matrix to use, counted from 1 as in R; several are summed
///     (``rowSums(na.rm = TRUE)``). Required for a catch matrix (an :class:`LfqData`'s
///     included); not taken for a vector.
/// catch_unit : str, optional
///     The unit of the catch, as R spells it: ``None`` (R's ``NA``, numbers, with R's
///     warning), ``"'000"`` (thousands), ``"'000000"`` (millions), or the catch in weight of
///     each class, ``"kg"`` or ``"tons"``, and R's other spellings.
/// catch_cor_fac, terminal_F, terminal_E, analysis_type, algorithm, LW_unit
///     As :func:`vpa_age`; ``"CA"`` is Jones' length-based cohort analysis.
/// plus_group : bool, default True
///     The last class is a plus group: its upper limit is ``Linf``.
/// landings : float, array_like, dict or pandas.Series, optional
///     The total landings (or catch) of the stock in kg, one value per sample
///     (``raise_by="sample"``) or year (``raise_by="year"``), as :func:`lfq_raise` takes them
///     (a dict or a pandas Series is R's named vector). The catch is then raised to the
///     landings, with ``a`` and ``b`` of ``par`` (in ``LW_unit``) unless ``sample_weight`` is
///     given, and ``catch_unit`` has to be ``None``. A raised catch matrix with a date per
///     column is summed per year: one year gives a catch vector (no ``catch_columns``), several
///     a column per year, sorted, for ``catch_columns``. ``None`` (R's ``NULL``): no raising.
/// sample_weight : float, array_like, dict or pandas.Series, optional
///     With ``landings``, the measured weight of the samples in kg (R: ``sampleWeight``), one
///     value per sample or year. ``None`` (R's ``NULL``) estimates it from ``a`` and ``b``.
/// raise_by : {"sample", "year"}, default "sample"
///     With ``landings``, raise each sample by itself or all the samples of a year with one
///     factor (R: ``raiseBy``). Not read without ``landings``, as ``sample_weight``.
///
/// Returns
/// -------
/// dict
///     ``Vpa``: one value per class, by R's names: ``classes_num`` (R: ``classes.num``),
///     ``catch_numbers`` (the catch in numbers), ``FM_calc``, ``Z``, ``survivors_L1``,
///     ``survivors_L2``, ``annualMeanNr``, ``natLoss``, ``meanBodyWeight`` (kg),
///     ``meanBiomassTon`` and ``yieldTon``; ``catch_cohort`` is ``None``; ``raising``, with
///     ``landings`` the raising table of :func:`lfq_raise` (else ``None``); ``warnings``, R's
///     warnings, and ``messages``, what R prints, as texts in R's order.
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops, in R's order: the terminal values, as :func:`vpa_age`; ``landings`` with a
///     ``catch_unit``, and :func:`lfq_raise`'s stops; ``catch_columns``
///     for a vector or beyond the matrix; no ``a`` or ``b``; no ``M``; a catch matrix without
///     ``catch_columns``; a catch of another length than the classes; no ``Linf``; an unknown
///     ``catch_unit``; one class without a plus group; no catch; a single class for the VPA; a
///     missing value in the old algorithm's test. Also, where R has no defined result: no
///     mid-lengths, no ``K``, column numbers below 1 or not whole, and ``analysis_type``,
///     ``algorithm``, ``LW_unit`` or ``raise_by`` other than R's values.
#[pyfunction]
#[pyo3(signature = (
    data, par, *, catch_columns = None, catch_unit = None, catch_cor_fac = None,
    terminal_F = None, terminal_E = None, analysis_type = "VPA", algorithm = "new",
    plus_group = true, LW_unit = "kg", landings = None, sample_weight = None,
    raise_by = "sample"
))]
#[allow(non_snake_case, clippy::too_many_arguments)] // R's arguments, by R's names
pub(crate) fn vpa_length<'py>(
    py: Python<'py>,
    data: &Bound<'py, PyAny>,
    par: &Bound<'py, PyAny>,
    catch_columns: Option<&Bound<'py, PyAny>>,
    catch_unit: Option<String>,
    catch_cor_fac: Option<f64>,
    terminal_F: Option<f64>,
    terminal_E: Option<f64>,
    analysis_type: &str,
    algorithm: &str,
    plus_group: bool,
    LW_unit: &str,
    landings: Option<&Bound<'py, PyAny>>,
    sample_weight: Option<&Bound<'py, PyAny>>,
    raise_by: &str,
) -> PyResult<Bound<'py, PyDict>> {
    let data = dated_length_data(data)?;
    let params = par_arg(par)?;
    let options = options_arg(
        catch_columns,
        catch_unit,
        catch_cor_fac,
        terminal_F,
        terminal_E,
        analysis_type,
        algorithm,
        plus_group,
        LW_unit,
        landings_arg(landings, sample_weight, raise_by, data.dates)?,
    )?;
    let vpa = py
        .detach(|| core::vpa_length(&data.mid_lengths, data.catch.view(), &params, &options))
        .map_err(core_error)?;
    vpa_dict(py, &vpa)
}
