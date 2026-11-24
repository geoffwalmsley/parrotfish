//! Growth: the von Bertalanffy growth function (VBGF).
//!
//! Ports TropFishR's `VBGF` ([`vbgf`]): length at age for the generalised, seasonalised VBGF.
//! ELEFAN's score (`lfqFitCurves`) draws its growth curves with it, and the catch curve, VPA
//! and yield per recruit use it too, so it lives here rather than in [`crate::elefan`].

pub mod vbgf;

pub use vbgf::{VbgfParams, length_at_age};
