//! ELEFAN (Electronic LEngth Frequency ANalysis): growth parameters from length-frequency data.
//!
//! Ports TropFishR's `lfqRestructure` ([`restructure`]) and the score of a set of growth curves,
//! `lfqFitCurves` ([`fit_curves`], which draws them with [`crate::growth`]'s VBGF); Phase 2
//! adds the optimisers (`ELEFAN_GA`, `ELEFAN_SA`).

pub mod fit_curves;
pub mod restructure;

pub use fit_curves::{
    CurvePoint, FitCurves, FitCurvesData, FitCurvesOptions, GrowthParams, lfq_fit_curves,
};
pub use restructure::{RestructureOptions, Restructured, lfq_restructure};
