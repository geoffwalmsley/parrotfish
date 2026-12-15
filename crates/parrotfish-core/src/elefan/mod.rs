//! ELEFAN (Electronic LEngth Frequency ANalysis): growth parameters from length-frequency data.
//!
//! Ports TropFishR's `lfqRestructure` ([`restructure`]) and the score of a set of growth curves,
//! `lfqFitCurves` ([`fit_curves`], which draws them with [`crate::growth`]'s VBGF), the
//! optimisers `ELEFAN_GA` ([`ga`], on [`crate::ga`]'s genetic algorithm) and `ELEFAN_SA`
//! ([`sa`], on [`crate::gensa`]'s simulated annealing), the response surface analysis and
//! K-scan `ELEFAN` ([`rsa`], with [`crate::roptim`]'s `optimize`), and the bootstrapped
//! `ELEFAN_GA_boot` ([`boot`], on [`crate::lfq::lfq_resample`]) and `ELEFAN_SA_boot`
//! ([`sa_boot`]).

pub mod boot;
pub mod boot_summary;
pub mod fit_curves;
pub mod ga;
pub mod restructure;
pub mod rsa;
pub mod sa;
pub mod sa_boot;

pub use boot::{
    BootFit, BootMonitor, BootProgress, ElefanGaBoot, ElefanGaBootOptions, ElefanGaBootRun,
    elefan_ga_boot, elefan_ga_boot_resample,
};
pub use boot_summary::{
    BootDensity, BootSummary, BootSummaryOptions, boot_summary, unwrap_circular,
};
pub use fit_curves::{
    CurvePoint, FitCurves, FitCurvesData, FitCurvesOptions, FitScore, GrowthParams, lfq_fit_curves,
};
pub use ga::{
    ElefanGa, ElefanGaOptions, ElefanGaRun, PartialGrowthParams, elefan_ga, elefan_ga_with_rng,
};
pub use restructure::{RestructureOptions, Restructured, lfq_restructure};
pub use rsa::{
    CrossBin, ElefanEvaluation, ElefanFit, ElefanOptions, ElefanPar, ElefanProgress, ElefanRun,
    TAnchorMethod, default_k_range, elefan, elefan_with, elefan_with_progress, grid,
};
pub use sa::{
    ElefanSa, ElefanSaOptions, ElefanSaRun, SaHooks, SaParams, SaProgress, SaStop, elefan_sa,
    elefan_sa_with,
};
pub use sa_boot::{
    ElefanSaBoot, ElefanSaBootOptions, ElefanSaBootRun, SaBootFit, SaBootMonitor, SaBootProgress,
    elefan_sa_boot, elefan_sa_boot_resample, elefan_sa_boot_with,
};
