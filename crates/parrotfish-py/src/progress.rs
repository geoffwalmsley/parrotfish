//! Progress and cancellation of a fit that runs without the GIL: the Python side of a
//! [`parrotfish_core::ga::GaMonitor`], and of the progress hooks of `ELEFAN` and `ELEFAN_SA`.
//!
//! Once per step of the fit (a generation of `ELEFAN_GA`, a cell of `ELEFAN`'s grid, a
//! temperature step of `ELEFAN_SA`), [`Progress::report`] takes the GIL
//! back, runs Python's signal handlers (so Ctrl-C raises `KeyboardInterrupt`), then calls the
//! caller's `progress` callback, if any, with a dictionary. The fit stops when a signal handler
//! or the callback raises (the exception is raised from the fitting function, and the partial
//! result dropped), or when the callback returns `False` (the fit returns what it has so far).

use std::ops::ControlFlow;

use pyo3::exceptions::PyTypeError;
use pyo3::prelude::*;
use pyo3::types::{PyBool, PyDict};

use crate::core_error;

/// The callback of a fit, and the exception that stopped it.
pub(crate) struct Progress {
    callback: Option<Py<PyAny>>,
    error: Option<PyErr>,
}

impl Progress {
    /// `callback`, which must be callable (or `None`).
    pub(crate) fn new(callback: Option<&Bound<'_, PyAny>>) -> PyResult<Self> {
        let callback = callback.filter(|c| !c.is_none());
        if let Some(c) = callback
            && !c.is_callable()
        {
            return Err(PyTypeError::new_err(format!(
                "progress must be callable or None, got {}",
                c.get_type().name()?
            )));
        }
        Ok(Self {
            callback: callback.map(|c| c.clone().unbind()),
            error: None,
        })
    }

    /// One step of the fit, called without the GIL: run the signal handlers, then the callback
    /// with the dictionary `info` makes. `Break` stops the fit.
    pub(crate) fn report<F>(&mut self, info: F) -> ControlFlow<()>
    where
        F: for<'py> FnOnce(Python<'py>) -> PyResult<Bound<'py, PyDict>>,
    {
        Python::attach(|py| {
            let step = || -> PyResult<bool> {
                py.check_signals()?;
                let Some(callback) = &self.callback else {
                    return Ok(true);
                };
                let answer = callback.bind(py).call1((info(py)?,))?;
                // Only `False` itself stops the fit: a callback that returns nothing goes on.
                Ok(!answer.cast::<PyBool>().is_ok_and(|b| !b.is_true()))
            };
            match step() {
                Ok(true) => ControlFlow::Continue(()),
                Ok(false) => ControlFlow::Break(()),
                Err(err) => {
                    self.error = Some(err);
                    ControlFlow::Break(())
                }
            }
        })
    }

    /// The fit's result, unless a signal handler or the callback raised: then that exception.
    pub(crate) fn finish<T>(self, result: parrotfish_core::Result<T>) -> PyResult<T> {
        match self.error {
            Some(err) => Err(err),
            None => result.map_err(core_error),
        }
    }
}
