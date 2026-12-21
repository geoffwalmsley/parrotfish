//! `parrotfish.mortality`: natural mortality from empirical formulas (`M_empirical`) and total
//! mortality from the catch curve (`catchCurve`), for length and age data, from the mean length
//! or age (`Z_BevertonHolt`, [`beverton_holt`]), from the Powell-Wetherall plot
//! (`powell_wetherall`, [`powell_wetherall`](mod@powell_wetherall)) and from catch per unit of
//! effort (`Z_CPUE`, [`z_cpue`](mod@z_cpue)), and natural mortality of each resample of a
//! bootstrapped growth analysis (`MstochThen`, [`stoch_then`])
//! (`parrotfish_core::mortality`).
//!
//! Each result is converted in one function ([`m_empirical_dict`], [`catch_curve_dict`] and the
//! functions it calls, [`line_dict`], [`ogive_dict`], [`rebinned_dict`]), so a change of the
//! core's result types changes one place.

use chrono::NaiveDate;
use ndarray::Array2;
use numpy::{PyArray1, PyArrayMethods};
use parrotfish_core::mortality::{
    self as core, AgeClasses, Catch, CatchCurve, CatchCurveGrowth, CatchCurveOptions,
    EmpiricalInputs, EmpiricalM, EmpiricalMethod, Rebinned, RegressionLine, RegressionPoints,
    SelectionOgive,
};
use pyo3::exceptions::PyTypeError;
use pyo3::prelude::*;
use pyo3::types::{IntoPyDict, PyDict, PyList, PyMapping, PyString};

use crate::convert::{dates_vec, float_array, float_values, float_vec, matrix_array, repr};
use crate::lfq::LfqData;
use crate::{core_error, invalid};

pub(crate) mod beverton_holt;
pub(crate) mod boot;
pub(crate) mod powell_wetherall;
pub(crate) mod stoch_then;
pub(crate) mod z_cpue;

// ---- M_empirical ---------------------------------------------------------------------------

/// `method`: one of R's method names, or a sequence of them.
fn methods(value: &Bound<'_, PyAny>) -> PyResult<Vec<EmpiricalMethod>> {
    let names: Vec<String> = if let Ok(s) = value.cast::<PyString>() {
        vec![s.to_str()?.to_owned()]
    } else {
        value
            .try_iter()
            .map_err(|_| {
                PyTypeError::new_err(format!(
                    "method must be a method name or a sequence of them, got {}",
                    repr(value)
                ))
            })?
            .map(|item| {
                let item = item?;
                item.extract::<String>().map_err(|_| {
                    invalid(format!(
                        "method: names must be strings, got {}",
                        repr(&item)
                    ))
                })
            })
            .collect::<PyResult<_>>()?
    };
    names
        .iter()
        .map(|name| {
            EmpiricalMethod::from_r_name(name).ok_or_else(|| {
                let all: Vec<&str> = EmpiricalMethod::ALL.iter().map(|m| m.r_name()).collect();
                invalid(format!(
                    "method: unknown method '{name}'; the methods are {}",
                    all.join(", ")
                ))
            })
        })
        .collect()
}

/// R's matrix of estimates, or Gislason's data frame, as a dict.
fn m_empirical_dict<'py>(py: Python<'py>, m: EmpiricalM) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    match m {
        EmpiricalM::Estimates(rows) => {
            let names: Vec<Option<&str>> = rows.iter().map(|r| r.name).collect();
            let values: Vec<f64> = rows.iter().map(|r| r.m.unwrap_or(f64::NAN)).collect();
            dict.set_item("names", PyList::new(py, names)?)?;
            dict.set_item("M", PyArray1::from_vec(py, values))?;
        }
        EmpiricalM::SizeDependent { bl, ml } => {
            dict.set_item("Bl", PyArray1::from_vec(py, bl))?;
            dict.set_item("Ml", PyArray1::from_vec(py, ml))?;
        }
    }
    Ok(dict)
}

/// Natural mortality from empirical formulas: TropFishR's ``M_empirical(Linf, Winf, K_l, K_w,
/// temp, tmax, tm50, GSI, Wdry, Wwet, Bl, schooling, method)``.
///
/// Each method is an empirical relation between natural mortality M and life-history
/// parameters. Each estimate is rounded to 3 decimals, as in R. Not ported: ``boot`` (M of each
/// bootstrapped growth fit, #80).
///
/// Parameters
/// ----------
/// method : str or sequence of str
///     The methods (R: ``method``), by R's names: ``"AlversonCarney"`` (``K_l``, ``tmax``),
///     ``"Gislason"`` (``Linf``, ``K_l``, ``Bl``), ``"GundersonDygert"`` (``GSI``),
///     ``"Hoenig"`` (``tmax``), ``"Lorenzen"`` (``Wwet``), ``"Pauly_Linf"`` (``Linf``,
///     ``K_l``, ``temp``), ``"Pauly_Winf"`` (``Winf``, ``K_w``, ``temp``),
///     ``"PetersonWroblewski"`` (``Wdry``), ``"RikhterEfanov"`` (``tm50``), ``"Roff"``
///     (``K_l``, ``tm50``), ``"Then_growth"`` (``Linf``, ``K_l``) and ``"Then_tmax"``
///     (``tmax``), each with the inputs it needs.
/// Linf, Winf : float, optional
///     The asymptotic total length, cm, and wet weight, g, of the VBGF.
/// K_l, K_w : float, optional
///     The growth coefficient of the VBGF for length and for weight, per year.
/// temp : float, optional
///     The mean annual surface temperature, degrees Celsius.
/// tmax : float, optional
///     The oldest age observed, years.
/// tm50 : float, optional
///     The age at which 50% of the population is mature, years.
/// GSI : float, optional
///     The gonadosomatic index.
/// Wdry, Wwet : float, optional
///     The total dry weight, and the wet weight at mean length, g.
/// Bl : array_like of float, optional
///     Body lengths, cm, for Gislason's size-dependent estimates; a number is one length.
/// schooling : bool, default False
///     Multiply Pauly's estimates by 0.8, for schooling species (Pauly 1983).
///
/// ``None`` is R's ``NULL``: the input is not given. NaN is R's ``NA``: it gives a NaN
/// estimate, as in R.
///
/// Returns
/// -------
/// dict
///     R's matrix of estimates (``MEstimates``): ``names``, the row names (such as ``"Pauly
///     (1980) - Length Equation"``), and ``M``, the estimates, in R's fixed order of the methods
///     (not the order of ``method``): Hoenig gives two rows, Gunderson and Dygert's is always
///     NaN (R's ``NA``), and each duplicated method adds a row named ``None`` with NaN at the
///     end. With ``"Gislason"``, R's data frame (``SizeDependentM``) instead, which replaces
///     every other method's estimates: ``Bl`` and ``Ml``, M at each body length.
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops: a method without an input it needs (in R's order of the methods). Also an
///     unknown method name (R adds an NA row for it, as for a duplicate).
#[pyfunction]
#[pyo3(signature = (
    method, *, Linf = None, Winf = None, K_l = None, K_w = None, temp = None, tmax = None,
    tm50 = None, GSI = None, Wdry = None, Wwet = None, Bl = None, schooling = false
))]
#[allow(non_snake_case, clippy::too_many_arguments)] // R's arguments, by R's names
pub(crate) fn m_empirical<'py>(
    py: Python<'py>,
    method: &Bound<'py, PyAny>,
    Linf: Option<f64>,
    Winf: Option<f64>,
    K_l: Option<f64>,
    K_w: Option<f64>,
    temp: Option<f64>,
    tmax: Option<f64>,
    tm50: Option<f64>,
    GSI: Option<f64>,
    Wdry: Option<f64>,
    Wwet: Option<f64>,
    Bl: Option<&Bound<'py, PyAny>>,
    schooling: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let method = methods(method)?;
    let inputs = EmpiricalInputs {
        linf: Linf,
        winf: Winf,
        k_l: K_l,
        k_w: K_w,
        temp,
        tmax,
        tm50,
        gsi: GSI,
        wdry: Wdry,
        wwet: Wwet,
        bl: Bl
            .filter(|b| !b.is_none())
            .map(|b| float_values("Bl", b))
            .transpose()?,
        schooling,
    };
    let m = py
        .detach(|| core::m_empirical(&inputs, &method))
        .map_err(core_error)?;
    m_empirical_dict(py, m)
}

// ---- catchCurve: the arguments ---------------------------------------------------------------

/// The catch as the core borrows it, owned: R's vector, matrix or data frame.
pub(crate) enum OwnedCatch {
    Vector(Vec<f64>),
    Matrix(Array2<f64>),
    Frame(Array2<f64>),
}

impl OwnedCatch {
    pub(crate) fn view(&self) -> Catch<'_> {
        match self {
            Self::Vector(v) => Catch::Vector(v),
            Self::Matrix(m) => Catch::Matrix(m.view()),
            Self::Frame(m) => Catch::Frame(m.view()),
        }
    }
}

/// The catch: a pandas DataFrame is R's data frame, a 1-dimensional array R's vector and a
/// 2-dimensional one R's matrix (a row per length or age class, a column per sample).
pub(crate) fn catch_arg(value: &Bound<'_, PyAny>) -> PyResult<OwnedCatch> {
    let py = value.py();
    let is_frame =
        value.hasattr("columns")? && value.hasattr("index")? && value.hasattr("to_numpy")?;
    let array = if is_frame {
        let kwargs = [
            ("dtype", "float64".into_pyobject(py)?.into_any()),
            ("na_value", f64::NAN.into_pyobject(py)?.into_any()),
        ]
        .into_py_dict(py)?;
        let values = value.call_method("to_numpy", (), Some(&kwargs))?;
        float_array("catch", &values, Some(2))?
    } else {
        float_array("catch", value, None)?
    };
    let view = array.readonly();
    let view = view.as_array();
    match (view.ndim(), is_frame) {
        (1, _) => Ok(OwnedCatch::Vector(view.iter().copied().collect())),
        (2, frame) => {
            let shape = (view.shape()[0], view.shape()[1]);
            let values: Vec<f64> = view.iter().copied().collect();
            let m = Array2::from_shape_vec(shape, values).expect("the shape is the array's");
            Ok(if frame {
                OwnedCatch::Frame(m)
            } else {
                OwnedCatch::Matrix(m)
            })
        }
        (n, _) => Err(invalid(format!(
            "catch must have 1 dimension (a vector) or 2 (a matrix), got {n}"
        ))),
    }
}

/// The data of `catch_curve` or `catch_curve_age`: a mapping with exactly the keys `classes`
/// (`mid_lengths` or `age`) and `catch`.
pub(crate) fn data_mapping<'py>(
    value: &Bound<'py, PyAny>,
    classes: &str,
    expected: &str,
) -> PyResult<(Bound<'py, PyAny>, Bound<'py, PyAny>)> {
    let items = data_items(value, classes, None, expected)?;
    Ok((items.classes, items.catch))
}

/// The values of a data mapping: its classes, its catch and its optional key.
struct DataItems<'py> {
    classes: Bound<'py, PyAny>,
    catch: Bound<'py, PyAny>,
    optional: Option<Bound<'py, PyAny>>,
}

/// The values of a mapping with the keys `classes` and `catch` and, if it has it, the key
/// `optional` (`dates`); any other key raises.
fn data_items<'py>(
    value: &Bound<'py, PyAny>,
    classes: &str,
    optional: Option<&str>,
    expected: &str,
) -> PyResult<DataItems<'py>> {
    let mapping = value.cast::<PyMapping>().map_err(|_| {
        PyTypeError::new_err(format!(
            "data must be {expected} with '{classes}' and 'catch', got {}",
            value
                .get_type()
                .name()
                .map_or_else(|_| "?".into(), |n| n.to_string())
        ))
    })?;
    let (mut found_classes, mut catch, mut found_optional) = (None, None, None);
    for item in mapping.items()?.iter() {
        let (key, v): (Bound<'_, PyAny>, Bound<'_, PyAny>) = item.extract()?;
        let key: String = key
            .extract()
            .map_err(|_| invalid(format!("data: keys must be strings, got {}", repr(&key))))?;
        match key.as_str() {
            k if k == classes => found_classes = Some(v),
            "catch" => catch = Some(v),
            k if Some(k) == optional => found_optional = Some(v),
            _ => {
                return Err(invalid(match optional {
                    Some(optional) => format!(
                        "data: unknown key '{key}'; the keys are '{classes}', 'catch' and \
                         '{optional}'"
                    ),
                    None => {
                        format!("data: unknown key '{key}'; the keys are '{classes}' and 'catch'")
                    }
                }));
            }
        }
    }
    match (found_classes, catch) {
        (Some(classes), Some(catch)) => Ok(DataItems {
            classes,
            catch,
            optional: found_optional,
        }),
        (None, _) => Err(invalid(format!("data has no '{classes}'"))),
        (_, None) => Err(invalid("data has no 'catch'")),
    }
}

/// The length data: an `LfqData` (its mid-lengths and catch matrix) or a mapping of
/// `mid_lengths` and `catch`.
pub(crate) fn length_data(data: &Bound<'_, PyAny>) -> PyResult<(Vec<f64>, OwnedCatch)> {
    if let Ok(lfq) = data.cast::<LfqData>() {
        let lfq = &lfq.get().inner;
        return Ok((
            lfq.mid_lengths().to_vec(),
            OwnedCatch::Matrix(lfq.catch().to_owned()),
        ));
    }
    let (classes, catch) = data_mapping(data, "mid_lengths", "an LfqData or a dict")?;
    Ok((float_vec("mid_lengths", &classes)?, catch_arg(&catch)?))
}

/// Length data with its sampling dates (R's `lfq` list: `midLengths`, `dates`, `catch`).
pub(crate) struct DatedLengthData {
    pub(crate) mid_lengths: Vec<f64>,
    /// `None` for R's `NULL`; any length, as in R.
    pub(crate) dates: Option<Vec<NaiveDate>>,
    pub(crate) catch: OwnedCatch,
}

/// The length data of an R `lfq` list that may have `dates`, as `lfq_raise` and `vpa_length`
/// take it: an `LfqData` (its mid-lengths, dates and catch matrix), or a mapping of
/// `mid_lengths` and `catch` that may also have `dates` (R: `param$dates`; left out or `None`
/// for R's `NULL`, and of any length, as in R).
pub(crate) fn dated_length_data(data: &Bound<'_, PyAny>) -> PyResult<DatedLengthData> {
    if let Ok(lfq) = data.cast::<LfqData>() {
        let lfq = &lfq.get().inner;
        return Ok(DatedLengthData {
            mid_lengths: lfq.mid_lengths().to_vec(),
            dates: Some(lfq.dates().to_vec()),
            catch: OwnedCatch::Matrix(lfq.catch().to_owned()),
        });
    }
    let items = data_items(data, "mid_lengths", Some("dates"), "an LfqData or a dict")?;
    let dates = items
        .optional
        .filter(|d| !d.is_none())
        .map(|d| dates_vec("dates", &d))
        .transpose()?;
    Ok(DatedLengthData {
        mid_lengths: float_vec("mid_lengths", &items.classes)?,
        dates,
        catch: catch_arg(&items.catch)?,
    })
}

/// `catch_columns`: a column number or a sequence of them, counted from 1 as in R, as 0-based
/// indices; `None` is R's `NA` (none given).
pub(crate) fn catch_columns_arg(value: Option<&Bound<'_, PyAny>>) -> PyResult<Option<Vec<usize>>> {
    value
        .filter(|c| !c.is_none())
        .map(|c| {
            float_values("catch_columns", c)?
                .into_iter()
                .map(|v| r_number("catch_columns", v))
                .collect::<PyResult<Vec<usize>>>()
        })
        .transpose()
}

/// The names `par` takes: the growth parameters `catchCurve` passes to `VBGF`.
const CC_PARAMS: [&str; 5] = ["Linf", "K", "t0", "C", "ts"];

/// `catchCurve`'s growth parameters from `par`, a mapping keyed by TropFishR's names: `Linf`
/// and `K` (NaN when left out or `None`, which the core rejects as R does), `t0`, `C` and `ts`
/// (R's default 0 when left out or `None`). `t_anchor` and `phiL`, which R's `catchCurve` does
/// not use, are ignored, so the `par` of an ELEFAN fit can be passed as it is; any other key
/// raises.
fn growth_arg(value: &Bound<'_, PyAny>) -> PyResult<CatchCurveGrowth> {
    let mapping = value.cast::<PyMapping>().map_err(|_| {
        PyTypeError::new_err(format!(
            "par must be a dict (a mapping), got {}",
            value
                .get_type()
                .name()
                .map_or_else(|_| "?".into(), |n| n.to_string())
        ))
    })?;
    let mut growth = CatchCurveGrowth::new(f64::NAN, f64::NAN);
    for item in mapping.items()?.iter() {
        let (key, v): (Bound<'_, PyAny>, Bound<'_, PyAny>) = item.extract()?;
        let key: String = key
            .extract()
            .map_err(|_| invalid(format!("par: keys must be strings, got {}", repr(&key))))?;
        let slot = match key.as_str() {
            "Linf" => &mut growth.linf,
            "K" => &mut growth.k,
            "t0" => &mut growth.t0,
            "C" => &mut growth.c,
            "ts" => &mut growth.ts,
            "t_anchor" | "phiL" => continue,
            _ => {
                return Err(invalid(format!(
                    "par: unknown parameter '{key}'; the parameters are {}",
                    CC_PARAMS.join(", ")
                )));
            }
        };
        if v.is_none() {
            continue;
        }
        *slot = v
            .extract()
            .map_err(|_| invalid(format!("par: {key} must be a number, got {}", repr(&v))))?;
    }
    Ok(growth)
}

/// A point or column number counted from 1, as R's, as a 0-based index.
pub(crate) fn r_number(name: &str, v: f64) -> PyResult<usize> {
    if v >= 1.0 && v.fract() == 0.0 && v <= f64::from(u32::MAX) {
        // Whole and in range, so exact.
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        Ok(v as usize - 1)
    } else {
        Err(invalid(format!(
            "{name} must be whole numbers of at least 1 (counted from 1, as in R), got {v}"
        )))
    }
}

/// `reg_int`: a pair `(first, last)`, or a sequence of pairs, one per regression line, the
/// points counted from 1 as in R.
fn reg_int_arg(value: &Bound<'_, PyAny>) -> PyResult<Vec<(usize, usize)>> {
    let array = float_array("reg_int", value, None)?;
    let view = array.readonly();
    let view = view.as_array();
    let pairs: Vec<[f64; 2]> = match view.shape() {
        [0] => Vec::new(),
        [2] => vec![[view[[0]], view[[1]]]],
        [_, 2] => view.outer_iter().map(|p| [p[[0]], p[[1]]]).collect(),
        _ => {
            return Err(invalid(format!(
                "reg_int must be a pair (first, last) or a sequence of pairs, got shape {:?}",
                view.shape()
            )));
        }
    };
    pairs
        .into_iter()
        .map(|[a, b]| Ok((r_number("reg_int", a)?, r_number("reg_int", b)?)))
        .collect()
}

/// The options of `catchCurve` besides the data and the growth parameters.
#[allow(clippy::too_many_arguments)] // R's arguments
fn options_arg(
    m: Option<f64>,
    catch_columns: Option<&Bound<'_, PyAny>>,
    cumulative: bool,
    calc_ogive: bool,
    reg_int: Option<&Bound<'_, PyAny>>,
    auto: bool,
    bin_size: Option<f64>,
) -> PyResult<CatchCurveOptions> {
    let reg_int = reg_int.filter(|r| !r.is_none());
    let points = match (reg_int, auto) {
        (Some(_), true) => {
            return Err(invalid(
                "give reg_int or auto=True, not both (R would check reg_int, then use auto)",
            ));
        }
        (Some(r), false) => RegressionPoints::Lines(reg_int_arg(r)?),
        (None, true) => RegressionPoints::Auto,
        (None, false) => {
            return Err(invalid(
                "choose the points of the regression line: reg_int, or auto=True (R would \
                 ask for them on a plot)",
            ));
        }
    };
    let catch_columns = catch_columns_arg(catch_columns)?;
    Ok(CatchCurveOptions {
        catch_columns,
        cumulative,
        calc_ogive,
        points,
        m,
        bin_size,
    })
}

// ---- catchCurve: the result ----------------------------------------------------------------

/// A regression line as a dict.
fn line_dict<'py>(py: Python<'py>, line: &RegressionLine) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    let reg_int: Vec<usize> = line.points.iter().map(|p| p + 1).collect();
    dict.set_item("reg_int", reg_int)?;
    dict.set_item("intercept", line.intercept)?;
    dict.set_item("slope", line.slope)?;
    dict.set_item("se_slope", line.se_slope)?;
    dict.set_item("r_squared", line.fit.r_squared)?;
    dict.set_item("df_residual", line.fit.df_residual)?;
    dict.set_item("Z", line.z)?;
    dict.set_item("se", line.se)?;
    dict.set_item("confidence_int", (line.conf_int[0], line.conf_int[1]))?;
    dict.set_item("FM", line.fm)?;
    Ok(dict)
}

/// The selection ogive as a dict: `L50`, `L75` and `L95` `None` for age data (R's result has
/// no such elements), and `warning` R's warning when the ogive could not be estimated, else
/// `None`.
fn ogive_dict<'py>(py: Python<'py>, o: &SelectionOgive) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("intercept", o.intercept)?;
    dict.set_item("T1", o.t1)?;
    dict.set_item("T2", o.t2)?;
    dict.set_item("Sobs", PyArray1::from_slice(py, &o.sobs))?;
    dict.set_item("ln_1_S_1", PyArray1::from_slice(py, &o.ln_1_s_1))?;
    dict.set_item("Sest", PyArray1::from_slice(py, &o.sest))?;
    dict.set_item("t50", o.t50)?;
    dict.set_item("t75", o.t75)?;
    dict.set_item("t95", o.t95)?;
    dict.set_item("L50", o.l50)?;
    dict.set_item("L75", o.l75)?;
    dict.set_item("L95", o.l95)?;
    dict.set_item("warning", o.warning())?;
    Ok(dict)
}

/// The re-binned classes and catch as a dict: the catch a vector if R's was one.
fn rebinned_dict<'py>(py: Python<'py>, rb: &Rebinned) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("mid_lengths", PyArray1::from_slice(py, &rb.mid_lengths))?;
    if rb.vector {
        let v: Vec<f64> = rb.catch.iter().copied().collect();
        dict.set_item("catch", PyArray1::from_vec(py, v))?;
    } else {
        dict.set_item("catch", matrix_array(py, rb.catch.clone()))?;
    }
    Ok(dict)
}

/// The catch curve as a dict.
fn catch_curve_dict<'py>(py: Python<'py>, cc: &CatchCurve) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("x", PyArray1::from_slice(py, &cc.x))?;
    dict.set_item("y", PyArray1::from_slice(py, &cc.y))?;
    let lines = cc
        .lines
        .iter()
        .map(|l| line_dict(py, l))
        .collect::<PyResult<Vec<_>>>()?;
    dict.set_item("lines", PyList::new(py, lines)?)?;
    match &cc.ogive {
        Some(o) => dict.set_item("ogive", ogive_dict(py, o)?)?,
        None => dict.set_item("ogive", py.None())?,
    }
    match &cc.rebinned {
        Some(rb) => dict.set_item("rebinned", rebinned_dict(py, rb)?)?,
        None => dict.set_item("rebinned", py.None())?,
    }
    Ok(dict)
}

// ---- catchCurve ----------------------------------------------------------------------------

/// Total mortality Z from the length-converted catch curve: TropFishR's ``catchCurve(param,
/// catch_columns, cumulative, calc_ogive, reg_int, reg_num, auto, binSize)`` for
/// length-frequency data, without the plot.
///
/// The catch of each length class is set against the relative age of the class, from the
/// inverse of the VBGF: ``ln(C/dt)`` against the age at the mid-length, ``dt`` the time the
/// fish take to grow through the class; or, for the cumulative catch curve, the logarithm of
/// the catch of the class and every larger one against ``ln(Linf - L)`` of its lower length.
/// Z is the slope of a straight line through the points chosen. Not ported: choosing the points
/// on a plot (R's default, ``identify()``) and ``boot`` (#80).
///
/// Parameters
/// ----------
/// data : LfqData or dict
///     The data (R: ``param``): an :class:`LfqData` (its mid-lengths and catch matrix, a column
///     per sample), or a dict of ``mid_lengths`` (R: ``midLengths``) and ``catch`` (R:
///     ``catch``): a 1-dimensional array is R's catch vector, a 2-dimensional one R's matrix (a
///     row per length class), and a pandas DataFrame R's data frame.
/// par : dict
///     The growth parameters (R: ``param$par``, or ``Linf``, ``K``, ... in ``param``), by
///     TropFishR's names: ``Linf`` and ``K`` (required), ``t0``, ``C`` and ``ts`` (default 0).
///     ``None`` leaves one out. ``t_anchor`` and ``phiL``, which ``catchCurve`` does not use,
///     are ignored, so the ``par`` of an ELEFAN fit can be passed as it is; any other key
///     raises.
/// M : float, optional
///     Natural mortality (R: ``param$M``): each line's fishing mortality is then ``Z - M``.
/// catch_columns : int or sequence of int, optional
///     The columns of a catch matrix to use, counted from 1 as in R; several are summed.
///     Required for a catch matrix (an :class:`LfqData`'s included), not taken for a vector.
/// cumulative : bool, default False
///     The cumulative catch curve (Jones and van Zalinge 1981).
/// calc_ogive : bool, default False
///     Also estimate the selection ogive, from the points before the regression line.
/// reg_int : (int, int) or sequence of (int, int), optional
///     The first and last point of the regression line (R: ``reg_int``), counted from 1 as in
///     R (the numbers R's plot shows), in either order; a sequence of pairs fits a line per
///     pair (R: ``reg_num``, the number of pairs).
/// auto : bool, default False
///     One line, from the point after the highest to the last point above 0.2 (R: ``auto =
///     TRUE``). One of ``reg_int`` and ``auto`` is needed.
/// bin_size : float, optional
///     Re-bin the length classes into classes this wide, from 0, first (R: ``binSize``).
///
/// Returns
/// -------
/// dict
///     ``CatchCurve``: ``x`` and ``y``, the points (R: ``t_midL`` and ``lnC_dt``, or for the
///     cumulative catch curve ``ln_Linf_L`` and ``lnC``); ``lines``, one dict per line
///     (``RegressionLine``: ``reg_int``, its points counted from 1, ``intercept``, ``slope``,
///     ``se_slope``, ``r_squared``, ``df_residual``, ``Z``, ``se``, ``confidence_int`` and
///     ``FM``, ``None`` without ``M``); ``ogive`` (``SelectionOgive``, with ``calc_ogive``,
///     else ``None``; its ``warning`` is R's when the ogive could not be estimated, and
///     the selection parameters are then NaN); and ``rebinned`` (the re-binned ``mid_lengths`` and ``catch``, with
///     ``bin_size``, else ``None``).
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops, in R's order: re-binning a single class, with a ``bin_size`` below the width
///     of the classes, or negative or missing mid-lengths; ``catch_columns`` for a vector or
///     beyond the matrix; a matrix without ``catch_columns``; a catch of another length than
///     the classes; a missing ``Linf`` or ``K``; lengths the VBGF cannot turn into ages; points
///     beyond the catch curve, or equal; no point for ``auto``; a regression R's ``lm()``
///     cannot fit; a selection ogive of the cumulative catch curve. Also, where R has no
///     defined result: neither or both of ``reg_int`` and ``auto``, no mid-lengths, no
///     regression line, a ``bin_size`` that is not positive, and point or column numbers
///     below 1 or not whole.
#[pyfunction]
#[pyo3(signature = (
    data, par, *, M = None, catch_columns = None, cumulative = false, calc_ogive = false,
    reg_int = None, auto = false, bin_size = None
))]
#[allow(non_snake_case, clippy::too_many_arguments)] // R's arguments; M is R's name
pub(crate) fn catch_curve<'py>(
    py: Python<'py>,
    data: &Bound<'py, PyAny>,
    par: &Bound<'py, PyAny>,
    M: Option<f64>,
    catch_columns: Option<&Bound<'py, PyAny>>,
    cumulative: bool,
    calc_ogive: bool,
    reg_int: Option<&Bound<'py, PyAny>>,
    auto: bool,
    bin_size: Option<f64>,
) -> PyResult<Bound<'py, PyDict>> {
    let (mid_lengths, catch) = length_data(data)?;
    let growth = growth_arg(par)?;
    let options = options_arg(
        M,
        catch_columns,
        cumulative,
        calc_ogive,
        reg_int,
        auto,
        bin_size,
    )?;
    let cc = py
        .detach(|| core::catch_curve(&mid_lengths, catch.view(), &growth, &options))
        .map_err(core_error)?;
    catch_curve_dict(py, &cc)
}

/// The ages: numbers, or text such as ``"7+"`` (strings).
pub(crate) enum OwnedAges {
    Numeric(Vec<f64>),
    Labels(Vec<String>),
}

/// `age`: numbers, or strings (R's text ages, a plus group such as `"7+"`).
pub(crate) fn ages_arg(value: &Bound<'_, PyAny>) -> PyResult<OwnedAges> {
    ages_named(value, "age")
}

/// The ages (or mid-lengths) as [`ages_arg`] reads them, `what` naming them in errors.
pub(crate) fn ages_named(value: &Bound<'_, PyAny>, what: &str) -> PyResult<OwnedAges> {
    let np = crate::convert::numpy(value.py())?;
    let array = np
        .call_method1("asarray", (value,))
        .map_err(|e| invalid(format!("{what}: {}", e.value(value.py()))))?;
    let kind: String = array.getattr("dtype")?.getattr("kind")?.extract()?;
    let ndim: usize = array.getattr("ndim")?.extract()?;
    if ndim > 1 {
        return Err(invalid(format!(
            "{what} must be a number or have 1 dimension, got {ndim}"
        )));
    }
    let strings = || -> PyResult<Option<Vec<String>>> {
        let items = array.call_method0("tolist")?;
        let items = if ndim == 0 {
            PyList::new(value.py(), [items])?.into_any()
        } else {
            items
        };
        let items: Vec<Bound<'_, PyAny>> = items.extract()?;
        if items.iter().all(|i| i.is_instance_of::<PyString>()) {
            Ok(Some(
                items
                    .iter()
                    .map(|i| i.extract::<String>())
                    .collect::<PyResult<_>>()?,
            ))
        } else {
            Ok(None)
        }
    };
    match kind.as_str() {
        "U" | "S" | "O" => match strings()? {
            Some(labels) => Ok(OwnedAges::Labels(labels)),
            None if kind == "O" => Ok(OwnedAges::Numeric(float_values(what, value)?)),
            None => unreachable!("an array of strings has strings"),
        },
        _ => Ok(OwnedAges::Numeric(float_values(what, value)?)),
    }
}

/// Total mortality Z from the catch curve of age composition data: TropFishR's
/// ``catchCurve(param, catch_columns, cumulative, calc_ogive, reg_int, reg_num, auto)`` with
/// ``param$age``, without the plot.
///
/// The catch of each age is set against the age: ``ln(C/dt)`` against ``t + dt/2``, ``dt`` the
/// step to the next age; for the cumulative catch curve, the logarithm of the catch of that age
/// and every older one against ``t``; for a catch matrix without ``catch_columns`` (the catch
/// curve with constant parameter system), the logarithm of the catch of the cohort on the
/// matrix's diagonal against ``t``. Z is the slope of a straight line through the points
/// chosen.
///
/// Parameters
/// ----------
/// data : dict
///     The data (R: ``param``): ``age`` (R: ``age``), numbers or strings (``"7+"``: R reads the
///     text up to a ``+``), and ``catch``, as :func:`catch_curve` takes it: a vector, a matrix
///     (a row per age, a column per year) or a pandas DataFrame (R's data frame, which differs
///     from a matrix in the cumulative catch curve with constant parameter system).
/// M, catch_columns, cumulative, calc_ogive, reg_int, auto
///     As :func:`catch_curve`. Without ``catch_columns``, a matrix gives the catch curve with
///     constant parameter system.
/// bin_size : float, optional
///     Taken, as R takes it, to stop: R's ``binSize`` needs length-frequency data.
///
/// Returns
/// -------
/// dict
///     As :func:`catch_curve` (``CatchCurve``): the points ``x`` (R: ``tplusdt_2``, or
///     ``classes.num`` for the constant parameter system) and ``y`` (``lnC_dt`` or ``lnC``) and
///     the ``lines``; ``ogive`` with ``calc_ogive`` (``t50``, ``t75`` and ``t95``; ``L50``,
///     ``L75`` and ``L95`` are ``None``: R has no growth parameters for age data), else
///     ``None``; ``rebinned`` is ``None``.
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops, in R's order: ``bin_size``; ``catch_columns`` for a vector or beyond the
///     matrix; a vector of another length than the ages; a cohort longer than the ages; points
///     beyond the catch curve, or equal; no point for ``auto``; a regression R's ``lm()``
///     cannot fit (an age without catch, for one, or the selection ogive's with no point); a
///     selection ogive of the cumulative catch curve. Also, where R has no defined result: neither or both of ``reg_int`` and
///     ``auto``, no ages, an empty age, no regression line, and point or column numbers below
///     1 or not whole.
#[pyfunction]
#[pyo3(signature = (
    data, *, M = None, catch_columns = None, cumulative = false, calc_ogive = false,
    reg_int = None, auto = false, bin_size = None
))]
#[allow(non_snake_case, clippy::too_many_arguments)] // R's arguments; M is R's name
pub(crate) fn catch_curve_age<'py>(
    py: Python<'py>,
    data: &Bound<'py, PyAny>,
    M: Option<f64>,
    catch_columns: Option<&Bound<'py, PyAny>>,
    cumulative: bool,
    calc_ogive: bool,
    reg_int: Option<&Bound<'py, PyAny>>,
    auto: bool,
    bin_size: Option<f64>,
) -> PyResult<Bound<'py, PyDict>> {
    let (age, catch) = data_mapping(data, "age", "a dict")?;
    let ages = ages_arg(&age)?;
    let catch = catch_arg(&catch)?;
    let options = options_arg(
        M,
        catch_columns,
        cumulative,
        calc_ogive,
        reg_int,
        auto,
        bin_size,
    )?;
    let cc = py
        .detach(|| match &ages {
            OwnedAges::Numeric(a) => {
                core::catch_curve_age(AgeClasses::Numeric(a), catch.view(), &options)
            }
            OwnedAges::Labels(labels) => {
                let labels: Vec<&str> = labels.iter().map(String::as_str).collect();
                core::catch_curve_age(AgeClasses::Labels(&labels), catch.view(), &options)
            }
        })
        .map_err(core_error)?;
    catch_curve_dict(py, &cc)
}
