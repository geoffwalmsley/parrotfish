//! ELEFAN (Electronic LEngth Frequency ANalysis): growth parameters from length-frequency data.
//!
//! Ports TropFishR's `lfqRestructure` ([`restructure`]) and the score of a set of growth curves,
//! `lfqFitCurves` ([`fit_curves`], which draws them with [`crate::growth`]'s VBGF), and the
//! optimiser `ELEFAN_GA` ([`ga`], on [`crate::ga`]'s genetic algorithm); `ELEFAN_SA` and
//! `ELEFAN` are still to come.

pub mod fit_curves;
pub mod ga;
pub mod restructure;

pub use fit_curves::{
    CurvePoint, FitCurves, FitCurvesData, FitCurvesOptions, GrowthParams, lfq_fit_curves,
};
pub use ga::{ElefanGa, ElefanGaOptions, PartialGrowthParams, elefan_ga, elefan_ga_with_rng};
pub use restructure::{RestructureOptions, Restructured, lfq_restructure};
