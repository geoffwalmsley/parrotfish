//! Growth: the von Bertalanffy growth function (VBGF), and what follows from it.
//!
//! Ports TropFishR's `VBGF`: length at age ([`vbgf`]) for the generalised, seasonalised VBGF,
//! and its inverse, age at length ([`age`]); and `recruitment`, the seasonal recruitment
//! pattern from the growth parameters ELEFAN estimates ([`recruitment`](mod@recruitment)). ELEFAN's score (`lfqFitCurves`) draws its growth
//! curves with it, and the catch curve, VPA and yield per recruit use it too, so it lives here
//! rather than in [`crate::elefan`].

pub mod age;
pub mod recruitment;
pub mod vbgf;

pub use age::{MAX_LOOKUP_AGES, age_at_length};
pub use recruitment::{Recruitment, RecruitmentParams, recruitment};
pub use vbgf::{VbgfParams, length_at_age};
