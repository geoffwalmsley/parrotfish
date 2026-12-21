//! Production models: TropFishR's surplus production models, which estimate the maximum
//! sustainable yield (MSY) from a time series of catch and effort.
//!
//! Ports `prod_mod` ([`prod_mod`](mod@prod_mod)): the equilibrium models of Schaefer and Fox,
//! fitted by linear regression of the catch per unit of effort (Schaefer) and its logarithm
//! (Fox) on the effort.

pub mod prod_mod;

pub use prod_mod::{ProdMod, ProdModData, prod_mod};
