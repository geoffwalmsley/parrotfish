//! Mortality: TropFishR's estimators of natural and total mortality.
//!
//! Ports `M_empirical` ([`empirical`]): natural mortality M from life-history parameters with
//! twelve empirical formulas (Pauly, Then, Hoenig, ...), several of which take the growth
//! parameters ELEFAN estimates; and `catchCurve` ([`catch_curve`](mod@catch_curve)): total mortality Z from the
//! length-converted catch curve, with the selection ogive.

pub mod catch_curve;
pub mod empirical;

pub use catch_curve::{
    Catch, CatchCurve, CatchCurveGrowth, CatchCurveOptions, Rebinned, RegressionLine,
    RegressionPoints, SelectionOgive, catch_curve,
};
pub use empirical::{EmpiricalInputs, EmpiricalM, EmpiricalMethod, MEstimate, m_empirical};
