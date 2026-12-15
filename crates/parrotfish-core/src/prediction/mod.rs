//! Prediction models: TropFishR's `predict_mod` (`R/predict_mod.R` at the pinned commit), the
//! yield, biomass and value a stock gives under other fishing mortalities and gear.
//!
//! Ports Beverton and Holt's yield per recruit, `predict_mod(type = "ypr")`
//! ([`predict_mod_ypr`]), with its knife-edge model `ypr` (`R/ypr.R`) and its selection-ogive
//! model `ypr_sel` (`R/ypr_sel.R`, through [`select_ogive`](crate::selectivity::select_ogive)).
//! Thompson and Bell's model (`type = "ThompBell"`, with `stock_sim`) is still to come. The R
//! behaviours reproduced on purpose are listed in TECHNICAL.md, "predict_mod (ypr)".

mod predict_mod;
mod ypr;

/// `LW_unit`, shared with [`vpa`](crate::vpa): both go through TropFishR's `lwUnitA`.
pub use crate::vpa::LwUnit;
pub use predict_mod::{
    Ypr, YprCurrents, YprOptions, YprParams, YprRefPoints, YprRun, predict_mod_ypr,
};
