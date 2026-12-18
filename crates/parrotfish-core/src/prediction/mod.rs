//! Prediction models: TropFishR's `predict_mod` (`R/predict_mod.R` at the pinned commit), the
//! yield, biomass and value a stock gives under other fishing mortalities and gear.
//!
//! - Beverton and Holt's yield per recruit, `predict_mod(type = "ypr")` ([`predict_mod_ypr`]),
//!   with its knife-edge model `ypr` (`R/ypr.R`) and its selection-ogive model `ypr_sel`
//!   (`R/ypr_sel.R`, through [`select_ogive`](crate::selectivity::select_ogive)).
//! - The stock simulation `stock_sim` (`R/stock_sim.R`; [`stock_sim()`]) for age and length data.
//! - Thompson and Bell's model, `predict_mod(type = "ThompBell")` ([`predict_mod_thomp_bell`]),
//!   which runs `stock_sim` for every fishing mortality: with `Lc_change` or `tc_change`, the
//!   grid of fishing mortalities and lengths at first capture; with changes of the fishing
//!   mortality only, the totals per fishing mortality and the reference points on
//!   [`smooth_spline`](crate::rstats::smooth_spline()) fits.
//!
//! - The prediction models with bootstrapped estimates, `predict_mod(boot = )`
//!   (`R/predict_mod_boot.R`; [`predict_mod_boot`]): ypr or Thompson and Bell for every resample
//!   of an `lfqBoot` object, with the selection of `catchCurve(boot = )` or `VPA(boot = )`.
//!
//! The R behaviours reproduced on purpose are listed in TECHNICAL.md, "predict_mod (ypr)",
//! "stock_sim" and "predict_mod (ThompBell)".

mod boot;
mod predict_mod;
mod stock_sim;
mod thomp_bell;
mod ypr;

/// `LW_unit`, shared with [`vpa`](crate::vpa): both go through TropFishR's `lwUnitA`.
pub use crate::vpa::LwUnit;
pub use boot::{
    BootModel, BootPredict, BootPredictEstimate, BootPredictOptions, BootPredictParams,
    BootPredictResample, BootPredictSkip, BootSelection, predict_mod_boot,
};
pub use predict_mod::{
    Ypr, YprCurrents, YprOptions, YprParams, YprRefPoints, YprRun, predict_mod_ypr,
};
pub use stock_sim::{
    AgeUnit, StockClasses, StockPar, StockParams, StockSim, StockSimOptions, StockTotals, stock_sim,
};
pub use thomp_bell::{
    ThompBell, ThompBellCurrents, ThompBellFm, ThompBellFmRefPoints, ThompBellGrid,
    ThompBellOptions, ThompBellRefPoints, predict_mod_thomp_bell,
};
