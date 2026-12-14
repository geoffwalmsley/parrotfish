//! Selectivity: TropFishR's selection curves, the fraction of each length the gear retains.
//!
//! Ports `select_ogive` ([`ogive`](mod@ogive)): the knife-edge and trawl ogives and the
//! lognormal and normal gillnet curves, from a few parameters, which TropFishR's yield per
//! recruit (`predict_mod`, `ypr`) applies to every length.

pub mod ogive;

pub use ogive::{SelectionCurve, SelectivityParams, select_ogive};
