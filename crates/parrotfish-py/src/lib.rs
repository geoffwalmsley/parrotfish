//! Python bindings of parrotfish-core: the native module `parrotfish._core` of the `parrotfish` package.
//!
//! A stub until Phase 3, which adds the API (numpy arrays in, dictionaries out). Keep this crate
//! thin: conversions only, no ELEFAN arithmetic, which belongs in parrotfish-core.

use pyo3::prelude::*;

/// The native module `parrotfish._core`.
#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    Ok(())
}
