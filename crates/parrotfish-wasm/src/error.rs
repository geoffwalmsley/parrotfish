//! Errors as JavaScript `Error`s: `name` `"ParrotfishError"`, `message` the Rust message, and
//! `kind` what went wrong, for code to branch on (TypeScript: `ParrotfishError`). A CSV error
//! also has `line`, the file's line it is on, so a caller can show the file there.

use wasm_bindgen::{JsCast, JsValue};

/// The `name` of every error the API throws.
pub const ERROR_NAME: &str = "ParrotfishError";

/// The kind of an error in the JavaScript arguments: a wrong type, or a value out of range.
pub const INVALID_ARGUMENT: &str = "InvalidArgument";

/// The kind of a [`parrotfish_core::Error`]: the name of its variant (`"EmptySample"`).
///
/// Taken from the derived `Debug`, which starts with the variant's name, so a variant added
/// to the core has its kind here without a change to this crate. Add it to
/// `ParrotfishErrorKind` in the TypeScript types (`lib.rs`) once the API can throw it.
pub fn kind_of(error: &parrotfish_core::Error) -> String {
    let debug = format!("{error:?}");
    debug
        .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
        .next()
        .unwrap_or_default()
        .to_owned()
}

/// A `ParrotfishError` of the given kind and message.
pub fn js_error(kind: &str, message: &str) -> JsValue {
    let error = js_sys::Error::new(message);
    error.set_name(ERROR_NAME);
    // Setting a property of a new, ordinary Error object cannot fail.
    let _ = js_sys::Reflect::set(&error, &"kind".into(), &kind.into());
    error.unchecked_into()
}

/// A `ParrotfishError` from a core error. A [`parrotfish_core::Error::Csv`] also gets `line`,
/// its line of the file (1-based; 0 when unknown), which is otherwise only in the message.
pub fn core_error(error: &parrotfish_core::Error) -> JsValue {
    let js = js_error(&kind_of(error), &error.to_string());
    if let parrotfish_core::Error::Csv { line, .. } = error {
        // A u64 line number as a JavaScript number: exact up to 2^53, far beyond any file.
        #[allow(clippy::cast_precision_loss)]
        let line = *line as f64;
        // Setting a property of a new, ordinary Error object cannot fail.
        let _ = js_sys::Reflect::set(&js, &"line".into(), &line.into());
    }
    js
}

/// A `ParrotfishError` of kind `"InvalidArgument"`.
pub fn invalid_argument(message: &str) -> JsValue {
    js_error(INVALID_ARGUMENT, message)
}

#[cfg(test)]
mod tests {
    use chrono::NaiveDate;
    use parrotfish_core::Error;

    use super::kind_of;

    #[test]
    fn kinds_are_variant_names() {
        let date = NaiveDate::from_ymd_opt(2024, 1, 15).unwrap();
        let cases = [
            (Error::InvalidMovingAverage(4), "InvalidMovingAverage"),
            (Error::EmptySample { index: 1, date }, "EmptySample"),
            (
                Error::EmptyData {
                    n_lengths: 0,
                    n_samples: 1,
                },
                "EmptyData",
            ),
            (
                Error::Csv {
                    line: 2,
                    message: "x".into(),
                },
                "Csv",
            ),
            (
                Error::TooFewPositiveProbabilities,
                "TooFewPositiveProbabilities",
            ),
        ];
        for (error, kind) in cases {
            assert_eq!(kind_of(&error), kind);
        }
    }
}
