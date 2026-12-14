//! `parrotfish.growth`: the von Bertalanffy growth function (`parrotfish_core::growth`).

use numpy::PyArray1;
use parrotfish_core::Error;
use parrotfish_core::growth::{VbgfParams, age_at_length as core_age_at_length, length_at_age};
use pyo3::exceptions::PyTypeError;
use pyo3::prelude::*;
use pyo3::types::PyMapping;

use crate::convert::{float_values, repr};
use crate::{core_error, invalid};

/// The names `param` takes: `VBGF`'s, as R's list has them, and `phiL`, which is ignored.
const VBGF_PARAMS: [&str; 7] = ["Linf", "K", "t0", "t_anchor", "C", "ts", "D"];

/// R's message when `param` has no `K` (`VBGF.R`, line 81).
const NO_K: &str = "Please provide a K parameter in 'param'.";

/// `VBGF`'s `param` from a mapping keyed by TropFishR's names (R's `list(Linf = , K = , ...)`):
/// any of `Linf`, `K`, `t0`, `t_anchor`, `C`, `ts` and `D`, each a number or `None` (left out,
/// as an absent element of R's list). `phiL` is ignored, so the `par` of an ELEFAN fit can be
/// passed as it is; `Winf`, `b` and `L0`, which R takes, are not ported; any other key raises.
///
/// Returns the parameters, `Linf` NaN when left out (R's `NA`, which the core rejects as R
/// does), and `K` when given: R stops without it, but only after checking the ages.
fn vbgf_params(value: &Bound<'_, PyAny>) -> PyResult<(VbgfParams, Option<f64>)> {
    let mapping = value.cast::<PyMapping>().map_err(|_| {
        PyTypeError::new_err(format!(
            "param must be a dict (a mapping), got {}",
            value
                .get_type()
                .name()
                .map_or_else(|_| "?".into(), |n| n.to_string())
        ))
    })?;
    let mut par = VbgfParams::new(f64::NAN, f64::NAN);
    let mut k = None;
    for item in mapping.items()?.iter() {
        let (key, v): (Bound<'_, PyAny>, Bound<'_, PyAny>) = item.extract()?;
        let key: String = key
            .extract()
            .map_err(|_| invalid(format!("param: keys must be strings, got {}", repr(&key))))?;
        if !VBGF_PARAMS.contains(&key.as_str()) {
            return Err(invalid(match key.as_str() {
                "phiL" => continue,
                "Winf" | "b" | "L0" => format!(
                    "param: {key} is not ported (the VBGF for weight and the form with L0); \
                     the parameters are {}",
                    VBGF_PARAMS.join(", ")
                ),
                _ => format!(
                    "param: unknown parameter '{key}'; the parameters are {}",
                    VBGF_PARAMS.join(", ")
                ),
            }));
        }
        if v.is_none() {
            continue;
        }
        let v: f64 = v
            .extract()
            .map_err(|_| invalid(format!("param: {key} must be a number, got {}", repr(&v))))?;
        match key.as_str() {
            "Linf" => par.linf = v,
            "K" => k = Some(v),
            "t0" => par.t0 = v,
            "t_anchor" => par.t_anchor = Some(v),
            "C" => par.c = v,
            "ts" => par.ts = v,
            _ => par.d = v,
        }
    }
    if let Some(k) = k {
        par.k = k;
    }
    Ok((par, k))
}

/// Runs `f`, the core's `length_at_age` or `age_at_length`, in R's order of checks: the first
/// age or length (line 76), then `K` (line 81), then `Linf` and the rest (in the core).
fn vbgf_call(
    py: Python<'_>,
    param: &Bound<'_, PyAny>,
    values: Vec<f64>,
    f: fn(&VbgfParams, &[f64]) -> parrotfish_core::Result<Vec<f64>>,
) -> PyResult<Vec<f64>> {
    let (par, k) = vbgf_params(param)?;
    if k.is_none() {
        // Without K, only the core's check of the first value comes before R's stop.
        return Err(match f(&par, &values[..values.len().min(1)]) {
            Err(e @ (Error::MissingFirstAge | Error::MissingFirstLength)) => core_error(e),
            _ => invalid(NO_K),
        });
    }
    py.detach(|| f(&par, &values)).map_err(core_error)
}

/// Length at age: TropFishR's ``VBGF(param, t = t)``.
///
/// The generalised, seasonalised von Bertalanffy growth function of Somers (1988), as
/// TropFishR computes it::
///
///     L(t) = Linf * (1 - exp(-(K*D*(t - t0) + S(t) - S(t0)))) ^ (1/D)
///     S(x) = ((C*K*D)/(2*pi)) * sin(2*pi*(x - ts))
///
/// Parameters
/// ----------
/// param : dict
///     The growth parameters (R: ``param``), by TropFishR's names: ``Linf`` and ``K``
///     (required), ``t0`` (default 0), ``t_anchor`` (replaces ``t0``, as ELEFAN anchors its
///     curves), ``C`` (default 0, no seasonality), ``ts`` (default 0) and ``D`` (default 1).
///     ``None`` leaves a parameter out; ``phiL`` is ignored, so the ``par`` of an ELEFAN fit
///     can be passed as it is. ``Winf``, ``b`` and ``L0`` (the VBGF for weight, and the form
///     with ``L0``) are not ported, and any other key raises.
/// t : array_like of float
///     The ages (R: ``t``), in years; a number is one age. NaN is a missing age.
///
/// Returns
/// -------
/// numpy.ndarray of float64
///     One length per age. A missing or infinite age gives NaN; ages before ``t0`` give
///     negative lengths when ``1/D`` is an odd integer (as for ``D = 1``).
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops: no ages, or a missing first age (R checks only the first); no ``K``; a
///     missing ``Linf``.
#[pyfunction]
#[pyo3(name = "vbgf", signature = (param, t))]
pub(crate) fn vbgf<'py>(
    py: Python<'py>,
    param: &Bound<'py, PyAny>,
    t: &Bound<'py, PyAny>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let t = float_values("t", t)?;
    let lt = vbgf_call(py, param, t, length_at_age)?;
    Ok(PyArray1::from_vec(py, lt))
}

/// Age at length, the inverse of the VBGF: TropFishR's ``VBGF(param, L = L)``.
///
/// For the special VBGF (``C = 0`` and ``D = 1``) the closed form ``t0 - log(1 - L/Linf) /
/// K``. Otherwise TropFishR's lookup table: the lengths of :func:`vbgf` every 0.001 years from
/// ``t0 - 1`` to ten years past the age of the largest length below ``Linf``, interpolated
/// linearly while length increases with age (``C <= 1``), else the closest.
///
/// Parameters
/// ----------
/// param : dict
///     The growth parameters (R: ``param``), as :func:`vbgf`.
/// L : array_like of float
///     The lengths (R: ``L``); a number is one length. NaN is a missing length.
///
/// Returns
/// -------
/// numpy.ndarray of float64
///     One age per length: ``inf`` at ``Linf``, NaN above it and for a missing length. From
///     the lookup table, lengths below its first get its first age, ``t0 - 1``.
///
/// Raises
/// ------
/// ParrotfishError
///     As R stops: no lengths, or a missing first length; no ``K``; a missing ``Linf``, ``C``
///     or ``D``; a lookup table that cannot be laid out, or whose lengths decrease or are NaN
///     (as for ``D != 1``, before ``t0``). Also, where R has no sensible result: a missing
///     length with ``C > 1``, and a table of more than 10^7 ages or of a single one.
#[pyfunction]
#[pyo3(name = "age_at_length", signature = (param, L))]
#[allow(non_snake_case)] // R's name, as fit_rsa's C
pub(crate) fn age_at_length<'py>(
    py: Python<'py>,
    param: &Bound<'py, PyAny>,
    L: &Bound<'py, PyAny>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let l = float_values("L", L)?;
    let t = vbgf_call(py, param, l, core_age_at_length)?;
    Ok(PyArray1::from_vec(py, t))
}
