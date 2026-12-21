//! Mortality: TropFishR's estimators of natural and total mortality.
//!
//! Ports `M_empirical` ([`empirical`]): natural mortality M from life-history parameters with
//! twelve empirical formulas (Pauly, Then, Hoenig, ...), several of which take the growth
//! parameters ELEFAN estimates; and `catchCurve` ([`catch_curve`](mod@catch_curve)): total mortality Z from the
//! length-converted catch curve, with the selection ogive, and from the age-based catch curves;
//! and the catch curve with bootstrapped growth parameters ([`catch_curve_boot`](mod@catch_curve_boot):
//! `catchCurve(boot = )`); `Z_BevertonHolt` ([`beverton_holt`]): Z from the mean length or
//! age of the catch; and `powell_wetherall` ([`powell_wetherall`](mod@powell_wetherall)):
//! `Linf` and Z/K from the mean length above each length; and `Z_CPUE` ([`z_cpue`](mod@z_cpue)):
//! Z from catch per unit of effort by age; and `MstochThen` ([`stoch_then`](mod@stoch_then)): M
//! of Then et al.'s growth-based model for each resample of a bootstrapped growth analysis, with
//! bootstrapped coefficients.

pub mod beverton_holt;
pub mod catch_curve;
pub mod catch_curve_boot;
pub mod empirical;
pub mod powell_wetherall;
pub mod stoch_then;
pub mod z_cpue;

pub use beverton_holt::{ZBevertonHolt, z_beverton_holt, z_beverton_holt_age};
pub use catch_curve::{
    AgeClasses, Catch, CatchCurve, CatchCurveGrowth, CatchCurveOptions, OGIVE_NOT_ESTIMATED,
    Rebinned, RegressionLine, RegressionPoints, SelectionOgive, catch_curve, catch_curve_age,
};
pub use catch_curve_boot::{
    BootResample, BootUniSummary, CatchCurveBoot, CatchCurveBootOptions, CatchCurveResample,
    SkipReason, catch_curve_boot, cc_auto_reg_int,
};
pub use empirical::{EmpiricalInputs, EmpiricalM, EmpiricalMethod, MEstimate, m_empirical};
pub use powell_wetherall::{PowellWetherall, powell_wetherall};
pub use stoch_then::{MStochThen, MStochThenOptions, ThenBoot, m_stoch_then, then_boot};
pub use z_cpue::{ZCpue, ZCpueMethod, ZMat, ZMatColumn, ZMatValues, z_cpue};
