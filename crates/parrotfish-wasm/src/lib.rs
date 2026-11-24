//! WebAssembly bindings of parrotfish-core, for the web app (`wasm-pack build crates/parrotfish-wasm`).
//!
//! A stub until Phase 3, which adds the API (arrays and JSON in, JSON out). Keep this crate
//! thin: conversions only, no ELEFAN arithmetic, which belongs in parrotfish-core.

use wasm_bindgen::prelude::*;

/// The version of the parrotfish crates.
#[wasm_bindgen]
pub fn version() -> String {
    env!("CARGO_PKG_VERSION").to_owned()
}
