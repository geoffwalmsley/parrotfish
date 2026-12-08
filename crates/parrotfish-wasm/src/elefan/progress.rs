//! A `progress` option: a JavaScript function called after each step of a fit (a generation of
//! `ELEFAN_GA`, a cell of `ELEFAN`'s grid, a temperature step of `ELEFAN_SA`), which stops the
//! fit by returning `false` (exactly, as the Python API's `is False`) or by throwing.

use std::ops::ControlFlow;

use js_sys::Function;
use wasm_bindgen::{JsCast, JsValue};

use crate::convert;
use crate::error::invalid_argument;

/// The callback of a fit, if any, and the exception it threw.
pub(crate) struct JsProgress {
    callback: Option<Function>,
    /// The exception the callback threw, which stopped the fit; rethrown by the binding.
    pub(crate) thrown: Option<JsValue>,
}

impl JsProgress {
    /// The `progress` option of the options `object`: a function, or `undefined` or `null`.
    pub(crate) fn read(object: &JsValue, what: &str) -> Result<Self, JsValue> {
        let progress = convert::get(object, "progress", what)?;
        let callback = if progress.is_undefined() || progress.is_null() {
            None
        } else {
            Some(
                progress
                    .dyn_into::<Function>()
                    .map_err(|_| invalid_argument("progress must be a function"))?,
            )
        };
        Ok(Self {
            callback,
            thrown: None,
        })
    }

    /// No callback.
    pub(crate) fn none() -> Self {
        Self {
            callback: None,
            thrown: None,
        }
    }

    /// One step: calls the callback, if any, with the object `info` makes. `Break` stops the fit.
    pub(crate) fn report(&mut self, info: impl FnOnce() -> JsValue) -> ControlFlow<()> {
        let Some(callback) = &self.callback else {
            return ControlFlow::Continue(());
        };
        match callback.call1(&JsValue::UNDEFINED, &info()) {
            // Only false stops, as the Python API's `progress` (`is False`).
            Ok(answer) if answer.as_bool() == Some(false) => ControlFlow::Break(()),
            Ok(_) => ControlFlow::Continue(()),
            Err(thrown) => {
                self.thrown = Some(thrown);
                ControlFlow::Break(())
            }
        }
    }

    /// The fit's result, unless the callback threw: then that exception, as it was thrown.
    pub(crate) fn finish<T>(self, result: parrotfish_core::Result<T>) -> Result<T, JsValue> {
        match self.thrown {
            Some(thrown) => Err(thrown),
            None => result.map_err(|e| crate::error::core_error(&e)),
        }
    }
}
