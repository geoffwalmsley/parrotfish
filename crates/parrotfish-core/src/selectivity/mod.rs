//! Selectivity: TropFishR's selection curves, the fraction of each length the gear retains.
//!
//! Ports `select_ogive` ([`ogive`](mod@ogive)): the knife-edge and trawl ogives and the
//! lognormal and normal gillnet curves, from a few parameters, which TropFishR's yield per
//! recruit (`predict_mod`, `ypr`) applies to every length; and `select`
//! ([`select`](mod@select)): the selectivity of two gillnets (Holt's method) or a covered trawl
//! codend, estimated from experimental catches.

pub mod ogive;
pub mod select;

pub use ogive::{SelectionCurve, SelectivityParams, select_ogive};
pub use select::{GillnetSelect, Select, SelectParams, TrawlSelect, select};
