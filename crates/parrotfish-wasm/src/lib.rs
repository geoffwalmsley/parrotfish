//! WebAssembly bindings of parrotfish-core, for the web app (`wasm-pack build crates/parrotfish-wasm`).
//!
//! The JavaScript API, with TropFishR's names in camelCase (TECHNICAL.md, "WebAssembly API"):
//!
//! - [`LfqData`]: length-frequency data, read from CSV text in the wide layout
//!   (`LfqData.fromCsv`) or from arrays (`LfqData.fromArrays`), and back to arrays.
//! - `lfqRestructure(lfq, { ma, addlSqrt })` ([`elefan::lfq_restructure`]): TropFishR's
//!   `lfqRestructure`.
//!
//! Results are plain objects of numbers and `Float64Array`s, matrices as `{ data, shape }` in
//! row-major order, so they can be posted to and from a Web Worker. Errors are JavaScript
//! `Error`s named `ParrotfishError`, with the Rust message and a machine-readable `kind`
//! ([`error`]). The TypeScript types of the whole API are in the `.d.ts` file wasm-bindgen
//! writes, from the declarations below and the `typescript_type`s of the functions.
//!
//! Keep this crate thin: conversions between JavaScript and Rust only, no arithmetic, which
//! belongs in parrotfish-core.

use wasm_bindgen::prelude::*;

mod convert;
pub mod elefan;
pub mod error;
pub mod lfq;

pub use lfq::LfqData;

/// The version of the parrotfish crates.
#[wasm_bindgen]
pub fn version() -> String {
    env!("CARGO_PKG_VERSION").to_owned()
}

#[wasm_bindgen(typescript_custom_section)]
const TYPES: &'static str = r#"
/**
 * A matrix: its values in row-major order and its shape, `[rows, columns]`. The value in row
 * `i` and column `j` is `data[i * shape[1] + j]`.
 */
export interface Matrix {
  data: Float64Array;
  shape: [number, number];
}

/** A matrix as `LfqData.fromArrays` takes it: a `Matrix`, or its data as an array. */
export interface MatrixInput {
  /** The values in row-major order; `NaN`, `null` or `undefined` where missing. */
  data: Float64Array | readonly (number | null | undefined)[];
  shape: readonly [number, number];
}

/** Length-frequency data as plain arrays, as `LfqData.toArrays` returns it. */
export interface LfqArrays {
  /** Mid-lengths of the length classes, strictly increasing (R: `midLengths`). */
  midLengths: Float64Array;
  /** Sampling dates, as `YYYY-MM-DD` (R: `dates`). */
  dates: string[];
  /** Counts, one row per length class and one column per sample; `NaN` where missing (R: `catch`). */
  catch: Matrix;
}

/** Length-frequency data as `LfqData.fromArrays` takes it. */
export interface LfqArraysInput {
  /** Mid-lengths of the length classes, strictly increasing (R: `midLengths`). */
  midLengths: Float64Array | readonly number[];
  /** Sampling dates, as `YYYY-MM-DD` (R: `dates`). They need not be ordered or unique. */
  dates: readonly string[];
  /**
   * Counts, one row per length class and one column per sample, so of shape
   * `[midLengths.length, dates.length]`; missing counts as `NaN`, `null` or `undefined` (R: `catch`).
   */
  catch: MatrixInput;
}

/** Options of `lfqRestructure`, with TropFishR's defaults. */
export interface RestructureOptions {
  /** `MA`: how many length classes the moving average spans; odd. Default 5. */
  ma?: number;
  /** `addl.sqrt`: divide the positive scores by `sqrt(1 + 2 / count)`. Default `false`. */
  addlSqrt?: boolean;
}

/** What `lfqRestructure` adds to the length-frequency data (R: the `lfq` list it returns). */
export interface Restructured {
  /** `rcounts`: the restructured scores, shaped like the catch matrix. */
  rcounts: Matrix;
  /** `peaks_mat`: each run of positive scores numbered uniquely over the matrix; 0 elsewhere. */
  peaksMat: Matrix;
  /** `ASP`: the available sum of peaks. */
  asp: number;
  /** `MA`: the moving average used. */
  ma: number;
  /** `addl.sqrt`: whether the square-root adjustment was made. */
  addlSqrt: boolean;
}

/**
 * What went wrong, by the name of the Rust error (`parrotfish_core::Error`), or
 * `"InvalidArgument"` for a JavaScript argument of the wrong type or out of range.
 */
export type ParrotfishErrorKind =
  | "InvalidArgument"
  | "Csv"
  | "EmptyData"
  | "ShapeMismatch"
  | "InvalidMidLength"
  | "InvalidCount"
  | "InvalidMovingAverage"
  | "EmptySample";

/**
 * The `Error` every function of parrotfish throws: `name` is `"ParrotfishError"`, `message`
 * the Rust message and `kind` what went wrong.
 */
export interface ParrotfishError extends Error {
  name: "ParrotfishError";
  kind: ParrotfishErrorKind;
}
"#;
