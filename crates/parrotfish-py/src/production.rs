//! `parrotfish.production`: the equilibrium surplus production models of Schaefer and Fox,
//! TropFishR's `prod_mod` (`parrotfish_core::production`).
//!
//! The result is converted in one function ([`prod_mod_dict`]).

use numpy::PyArray1;
use parrotfish_core::production::{self as core, ProdMod, ProdModData};
use pyo3::prelude::*;
use pyo3::types::PyDict;

use crate::convert::float_values;
use crate::core_error;

/// The result as a dict, its keys R's names in R's order.
fn prod_mod_dict<'py>(py: Python<'py>, p: &ProdMod) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("year", PyArray1::from_slice(py, &p.year))?;
    dict.set_item("Y", PyArray1::from_slice(py, &p.y))?;
    dict.set_item("f", PyArray1::from_slice(py, &p.f))?;
    dict.set_item("CPUE", PyArray1::from_slice(py, &p.cpue))?;
    dict.set_item("Schaefer_lm", (p.schaefer_lm[0], p.schaefer_lm[1]))?;
    dict.set_item("Fox_lm", (p.fox_lm[0], p.fox_lm[1]))?;
    dict.set_item("Schaefer_MSY", p.schaefer_msy)?;
    dict.set_item("Schaefer_fMSY", p.schaefer_fmsy)?;
    dict.set_item("Schaefer_Bv", p.schaefer_bv)?;
    dict.set_item("ln_CPUE", PyArray1::from_slice(py, &p.ln_cpue))?;
    dict.set_item("Fox_MSY", p.fox_msy)?;
    dict.set_item("Fox_fMSY", p.fox_fmsy)?;
    dict.set_item("Fox_Bv", p.fox_bv)?;
    Ok(dict)
}

/// Schaefer's and Fox's equilibrium surplus production models: TropFishR's
/// ``prod_mod(data, plot = FALSE)``.
///
/// Schaefer's model regresses the catch per unit of effort on the effort, ``CPUE = a + b f``;
/// Fox's its logarithm, ``ln(CPUE) = a + b f``, leaving out the years with a missing value. MSY,
/// the effort at MSY and the virgin biomass index follow from ``a`` and ``b``: for Schaefer,
/// ``-0.25 a^2 / b``, ``-0.5 a / b`` and ``a``; for Fox, ``-(1/b) exp(a - 1)``, ``-1/b`` and
/// ``exp(a)``.
///
/// Parameters
/// ----------
/// year : array_like of float
///     The years (R: ``data$year``), returned as they are.
/// Y : array_like of float
///     The catch in weight of each year (R: ``data$Y``); NaN is R's ``NA``.
/// f : array_like of float, optional
///     The fishing effort of each year (R: ``data$f``). Without it, ``f = Y / CPUE``.
/// CPUE : array_like of float, optional
///     The catch per unit of effort of each year (R: ``data$CPUE``). Without it,
///     ``CPUE = Y / f``. With both ``f`` and ``CPUE``, ``Y`` is not used.
///
/// Returns
/// -------
/// dict
///     R's list (``ProdMod``), by R's names: ``year``, ``Y``, ``f``, ``CPUE`` and ``ln_CPUE``
///     (float64 arrays), ``Schaefer_lm`` and ``Fox_lm`` (``(a, b)``), ``Schaefer_MSY``,
///     ``Schaefer_fMSY``, ``Schaefer_Bv``, ``Fox_MSY``, ``Fox_fMSY`` and ``Fox_Bv``. When the
///     slope cannot be estimated (one year, or every effort alike), ``b`` is the intercept's
///     standard error, as R reads it from ``summary(lm)``.
///
/// Raises
/// ------
/// ParrotfishError
///     As R's ``lm()`` stops: an infinite effort, CPUE or log CPUE (a zero effort or catch); no
///     year left, or neither ``f`` nor ``CPUE``. Also ``f`` and ``CPUE``, or ``Y`` and the one of
///     them given, of different lengths (R stops, or recycles ``Y``).
#[pyfunction]
#[pyo3(signature = (year, Y, f = None, CPUE = None))]
#[allow(non_snake_case)] // R's arguments
pub(crate) fn prod_mod<'py>(
    py: Python<'py>,
    year: &Bound<'py, PyAny>,
    Y: &Bound<'py, PyAny>,
    f: Option<&Bound<'py, PyAny>>,
    CPUE: Option<&Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyDict>> {
    let year = float_values("year", year)?;
    let y = float_values("Y", Y)?;
    let f = f.map(|f| float_values("f", f)).transpose()?;
    let cpue = CPUE.map(|c| float_values("CPUE", c)).transpose()?;
    let p = py
        .detach(|| {
            core::prod_mod(&ProdModData {
                year: &year,
                y: &y,
                f: f.as_deref(),
                cpue: cpue.as_deref(),
            })
        })
        .map_err(core_error)?;
    prod_mod_dict(py, &p)
}
