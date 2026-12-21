//! Python bindings of parrotfish-core: the native module `parrotfish._core` of the `parrotfish`
//! package.
//!
//! Keep this crate thin: it converts between Python objects and parrotfish-core's types, and
//! does no arithmetic, which belongs in parrotfish-core. The Python package
//! (`python/parrotfish/`) re-exports these names at its top level and in its submodules (`parrotfish.elefan`,
//! `parrotfish.growth`, `parrotfish.mortality`, `parrotfish.selectivity`, `parrotfish.vpa`, `parrotfish.prediction`, `parrotfish.production`, `parrotfish.boot`), and
//! `python/parrotfish/_core.pyi` types them. TECHNICAL.md, "Python API", describes the
//! conversions.

use pyo3::create_exception;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

mod boot;
mod convert;
mod elefan;
mod growth;
mod lfq;
mod mortality;
mod prediction;
mod production;
mod progress;
mod selectivity;
mod vpa;

create_exception!(
    parrotfish,
    ParrotfishError,
    PyValueError,
    "Invalid input, or a TropFishR `stop()`: the message says which.\n\nA `ValueError`."
);

/// A [`parrotfish_core::Error`] as a [`ParrotfishError`], with its message.
pub(crate) fn core_error(err: parrotfish_core::Error) -> PyErr {
    ParrotfishError::new_err(err.to_string())
}

/// A [`ParrotfishError`] for input that cannot be converted.
pub(crate) fn invalid(message: impl Into<String>) -> PyErr {
    ParrotfishError::new_err(message.into())
}

/// The native module `parrotfish._core`.
#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add("ParrotfishError", m.py().get_type::<ParrotfishError>())?;
    m.add_class::<lfq::LfqData>()?;
    m.add_function(wrap_pyfunction!(lfq::lfq_create, m)?)?;
    m.add_function(wrap_pyfunction!(lfq::lfq_modify, m)?)?;
    m.add_function(wrap_pyfunction!(lfq::read_measurements_csv, m)?)?;
    m.add_function(wrap_pyfunction!(lfq::read_measurements_csv_text, m)?)?;
    m.add_function(wrap_pyfunction!(lfq::resample::lfq_resample, m)?)?;
    m.add_function(wrap_pyfunction!(growth::vbgf, m)?)?;
    m.add_function(wrap_pyfunction!(growth::age_at_length, m)?)?;
    m.add_function(wrap_pyfunction!(mortality::m_empirical, m)?)?;
    m.add_function(wrap_pyfunction!(mortality::catch_curve, m)?)?;
    m.add_function(wrap_pyfunction!(mortality::catch_curve_age, m)?)?;
    m.add_function(wrap_pyfunction!(mortality::boot::catch_curve_boot, m)?)?;
    m.add_function(wrap_pyfunction!(
        mortality::beverton_holt::z_beverton_holt,
        m
    )?)?;
    m.add_function(wrap_pyfunction!(
        mortality::beverton_holt::z_beverton_holt_age,
        m
    )?)?;
    m.add_function(wrap_pyfunction!(
        mortality::powell_wetherall::powell_wetherall,
        m
    )?)?;
    m.add_function(wrap_pyfunction!(mortality::z_cpue::z_cpue, m)?)?;
    m.add_function(wrap_pyfunction!(mortality::stoch_then::m_stoch_then, m)?)?;
    m.add_function(wrap_pyfunction!(selectivity::select_ogive, m)?)?;
    m.add_function(wrap_pyfunction!(selectivity::select, m)?)?;
    m.add_function(wrap_pyfunction!(production::prod_mod, m)?)?;
    m.add_function(wrap_pyfunction!(vpa::vpa_age, m)?)?;
    m.add_function(wrap_pyfunction!(vpa::vpa_length, m)?)?;
    m.add_function(wrap_pyfunction!(vpa::boot::vpa_boot, m)?)?;
    m.add_function(wrap_pyfunction!(vpa::raise::lfq_raise, m)?)?;
    m.add_function(wrap_pyfunction!(prediction::predict_mod_ypr, m)?)?;
    m.add_function(wrap_pyfunction!(prediction::predict_mod_thomp_bell, m)?)?;
    m.add_function(wrap_pyfunction!(prediction::boot::predict_mod_boot, m)?)?;
    m.add_function(wrap_pyfunction!(boot::boot_uni_summary, m)?)?;
    m.add_function(wrap_pyfunction!(elefan::restructure, m)?)?;
    m.add_function(wrap_pyfunction!(elefan::fit_curves, m)?)?;
    m.add_function(wrap_pyfunction!(elefan::fit_ga, m)?)?;
    m.add_function(wrap_pyfunction!(elefan::fit_rsa, m)?)?;
    m.add_function(wrap_pyfunction!(elefan::grid, m)?)?;
    m.add_function(wrap_pyfunction!(elefan::fit_sa, m)?)?;
    m.add_function(wrap_pyfunction!(elefan::boot::fit_ga_boot, m)?)?;
    m.add_function(wrap_pyfunction!(elefan::sa_boot::fit_sa_boot, m)?)?;
    m.add_function(wrap_pyfunction!(elefan::boot::boot_summary, m)?)?;
    Ok(())
}
