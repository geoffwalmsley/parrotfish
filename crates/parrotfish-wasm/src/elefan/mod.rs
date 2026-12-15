//! ELEFAN ([`parrotfish_core::elefan`]): `lfqRestructure`, the score of a set of growth curves
//! (`lfqFitCurves`), and the three fits: the response surface analysis and K-scan (`ELEFAN`),
//! the genetic algorithm (`ELEFAN_GA`) and the simulated annealing (`ELEFAN_SA`), and the
//! bootstraps (`ELEFAN_GA_boot`, `ELEFAN_SA_boot`).
//!
//! The modules follow the core's: one per TropFishR function, [`params`] for the growth
//! parameters they share, and `progress` for the fits' `progress` option.

pub mod boot;
pub mod fit_curves;
pub mod ga;
pub mod params;
mod progress;
pub mod restructure;
pub mod rsa;
pub mod sa;
pub mod sa_boot;
