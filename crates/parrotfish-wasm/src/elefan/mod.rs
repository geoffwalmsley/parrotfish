//! ELEFAN ([`parrotfish_core::elefan`]): `lfqRestructure`, the score of a set of growth curves
//! (`lfqFitCurves`) and the genetic-algorithm fit (`ELEFAN_GA`).
//!
//! The modules follow the core's: one per TropFishR function, and [`params`] for the growth
//! parameters they share. `ELEFAN` (response surface) and `ELEFAN_SA` take the same data,
//! parameters and restructuring options, so their bindings reuse [`params`] and
//! `restructure::read_restructure_options`.

pub mod fit_curves;
pub mod ga;
pub mod params;
pub mod restructure;
