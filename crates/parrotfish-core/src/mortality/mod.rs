//! Mortality: TropFishR's estimators of natural and total mortality.
//!
//! Ports `M_empirical` ([`empirical`]): natural mortality M from life-history parameters with
//! twelve empirical formulas (Pauly, Then, Hoenig, ...), several of which take the growth
//! parameters ELEFAN estimates.

pub mod empirical;

pub use empirical::{EmpiricalInputs, EmpiricalM, EmpiricalMethod, MEstimate, m_empirical};
