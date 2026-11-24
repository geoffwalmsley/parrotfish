//! ELEFAN (Electronic LEngth Frequency ANalysis): growth parameters from length-frequency data.
//!
//! Ports TropFishR's `lfqRestructure` ([`restructure`]); Phase 2 adds the seasonal VBGF, the
//! score of a set of growth curves (`lfqFitCurves`) and the optimisers (`ELEFAN_GA`,
//! `ELEFAN_SA`).

pub mod restructure;

pub use restructure::{RestructureOptions, Restructured, lfq_restructure};
