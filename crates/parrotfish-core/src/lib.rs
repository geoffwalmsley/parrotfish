//! Length-based fish stock assessment, ported from the R package TropFishR.
//!
//! TropFishR's R source, at the commit in `reference/TROPFISHR_COMMIT`, is the specification:
//! each public function names the R function it ports, the parity tests compare the results
//! with R's on the cases in `reference/cases/`, and TECHNICAL.md lists every difference.
//!
//! Methods live in a module per family ([`elefan`], [`mortality`], [`selectivity`], [`vpa`],
//! [`prediction`], [`production`]); what several families use
//! ([`growth`], the von Bertalanffy growth function; [`rrandom`], R's random number generator;
//! [`ga`], the GA package's genetic algorithm; [`gensa`], the simulated annealing of the R
//! package GenSA; [`roptim`], R's optimiser; [`rformat`], R's conversions between numbers and
//! strings; [`rnum`], R's arithmetic; [`rstats`], R's `lm()`, `pt()`, `qt()`, `pbeta()` and
//! `smooth.spline()`), the data they share ([`LfqData`]) and the crate's [`Error`] are at the
//! root.
//!
//! ```
//! use parrotfish_core::LfqData;
//! use parrotfish_core::elefan::{RestructureOptions, lfq_restructure};
//!
//! let lfq = LfqData::from_csv_str("length,2024-01-15,2024-02-15\n10.5,1,0\n11.5,4,2\n12.5,2,5\n13.5,0,3\n")?;
//! let r = lfq_restructure(&lfq, RestructureOptions { ma: 3, addl_sqrt: false })?;
//! assert_eq!(r.rcounts.dim(), (4, 2));
//! assert!(r.asp > 0.0);
//! # Ok::<(), parrotfish_core::Error>(())
//! ```

#![forbid(unsafe_code)]

pub mod boot;
mod csvfile;
pub mod elefan;
mod error;
pub mod ga;
pub mod gensa;
mod glibc;
pub mod growth;
mod kernsmooth;
mod ks;
pub mod lfq;
pub mod long;
pub mod mortality;
mod par;
pub mod prediction;
pub mod production;
pub mod rformat;
mod rlinalg;
pub mod rnum;
pub mod roptim;
pub mod rrandom;
pub mod rstats;
pub mod selectivity;
pub mod vpa;
pub mod wide;

pub use error::{CohortSeqError, Error, GaSettingError, LookupTableError, Result};
pub use lfq::{LfqData, date_to_year_decimal};
