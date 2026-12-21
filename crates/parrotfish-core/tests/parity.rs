//! R parity: runs the port on every reference case and compares the results with TropFishR's
//! outputs in `reference/output/` (`reference/README.md`), at the tolerance tiers of
//! TECHNICAL.md, "Tolerance tiers".
//!
//! The cases come in families, one per TropFishR function: `reference/cases/<family>.csv` lists
//! them, `reference/output/<family>/<case>/` holds R's outputs, and [`FAMILIES`] has the
//! comparison of each.
//!
//! - `EXACT`: `peaks_mat`; which scores are positive, negative and zero; `date2yeardec`;
//!   `M_empirical`'s row names, which estimates are NA, and Gislason's `Bl`; `lfqFitCurves`'s
//!   `agemax`, `ncohort`, curve times and cohorts, and the cells hit; `lfqCreate`'s and
//!   `lfqModify`'s mid-lengths, dates and catch; `catchCurve`'s regression points and degrees
//!   of freedom; R's errors.
//! - `CLOSE`: `rcounts`, `ASP`, the VBGF's lengths and ages at length, `M_empirical`'s
//!   estimates, `lfqFitCurves`'s lengths, relative ages, `ESP`, `fASP` and `fESP`, and
//!   `catchCurve`'s points, lines and selection ogive: `|rust - r| <= 1e-12 |r| + 1e-12`.
//! - `EXACT`, bit for bit: every value of the `rrandom` family (`parity/rrandom.rs`), whose
//!   `GA::ga()` runs go through `parrotfish_core::ga`.
//! - `ELEFAN_GA` (`parity/elefan_ga.rs`): the estimates, bounds, solutions, last population and
//!   generator state `EXACT`, bit for bit; `Rn_max`, `phiL` and the fitness `CLOSE`.
//! - `ELEFAN` (`parity/elefan.rs`): each fit's `Linf`, `K` and `agemax`, `score_mat`'s dimnames,
//!   and the estimates' `Linf`, `K`, `ncohort` and `agemax` `EXACT`; `t_anchor`, `ESP`, the
//!   scores, `phiL`, `Rn_max` and `ASP` `CLOSE`. R's `optimize()` and `as.character()` /
//!   `as.numeric()` of doubles, which it rests on, `EXACT`, bit for bit.
//! - `lfqResample` and `ELEFAN_GA_boot` (`parity/boot.rs`): the resampled counts, the generator's
//!   state, and each resample's seed, estimates, `agemax`, data, generations, `ncohort` and
//!   generator state `EXACT`, bit for bit; each resample's `phiL` and `Rn_max` `CLOSE`.
//! - `catchCurve` with `boot` (`parity/catchcurve_boot.rs`): each resample's regression points,
//!   skip reason, knife-edge selection and number of points, and the number of failed ogives
//!   `EXACT`; each resample's Z, FM, `L50`, `L75`, intercept and points, the medians, the
//!   confidence intervals and `regint` `CLOSE`; `maxDen` (univariate `ks::kde()`) `EXACT`, bit
//!   for bit.
//! - R's `pt`, `qt` and `pbeta` (`tdist`, which `catchCurve` rests on): `CLOSE`; the summary
//!   gives the largest difference in units in the last place.
//! - `bootSummary` (`parity/boot_summary.rs`), for the `bootsummary` cases and the summaries of
//!   the `ELEFAN_GA_boot` cases: the rounded `Rn_max`, `maxDen` and `multiCI` (but `phiL`) and
//!   the unwrapped times `EXACT`; `median`, `CI` and `phiL` `CLOSE`; the bandwidth matrix and
//!   the densities `KDE` (`|rust - r| <= 1e-9 |r|`).
//! - `bootUniSummary` (`parity/boot_uni_summary.rs`), on given vectors: `maxDen` and R's
//!   message where `ks::kde()` stops `EXACT`, bit for bit; `median`, `CI`, `kde`'s bandwidth and
//!   grid `CLOSE`; the density on the grid `KDE`, relative to the largest density.
//! - `select_ogive` (`parity/selectivity.rs`): the knife edge's 0 and 1 `EXACT`; the other
//!   curves' selection `CLOSE`.
//! - `Z_BevertonHolt` (`parity/beverton_holt.rs`): `Lmean` or `tmean`, `Lprime` or `tprime`,
//!   and `Z` `CLOSE`.
//! - `Z_CPUE` (`parity/z_cpue.rs`): `Z_mat`'s column names and kinds, the cohort labels and
//!   what R does with the inputs Rust rejects `EXACT`; every Z `CLOSE`.
//! - `MstochThen` (`parity/m_stoch_then.rs`): each resample's `M_Then`, the median and the
//!   confidence interval `CLOSE`; `maxDen`, and the embedded `thenBoot` against R's, `EXACT`,
//!   bit for bit.
//! - `powell_wetherall` (`parity/powell_wetherall.rs`): `Lprime`, `Lmean_Lprime`, `Linf`,
//!   `Z/K`, their standard errors and confidence intervals `CLOSE`.
//! - `VPA` (`parity/vpa.rs`): R's warnings, printed messages and errors `EXACT`, word for word
//!   and in order; every output `CLOSE`.
//! - `predict_mod` with `type = "ypr"` (`parity/prediction.rs`): `FM_change`, `Lc`, `tc`, every
//!   column of `list_Lc_runs`, `df_Es` and `currents` `CLOSE`.
//! - `lfqRaise` (`parity/lfqraise.rs`), and the raising table of `VPA` with landings: the
//!   groups, `estimated`, whether the raised catch is a vector or a matrix, and R's errors
//!   `EXACT`; the raised catch, landings, sample weights and factors `CLOSE`.
//! - R's `smooth.spline` and `predict` of it (`parity/smoothspline.rs`): the counts (`n`, the
//!   unique `x`, `nk`), LINPACK's `info`, whether R warns, and R's errors `EXACT`; the fit, its
//!   knots and coefficients and the predictions of every derivative `CLOSE`.
//! - `stock_sim` (`parity/thomp_bell.rs`): which outputs R has and their lengths `EXACT`; every
//!   value of them and the totals `CLOSE`.
//! - `predict_mod` with `type = "ThompBell"` and `Lc_change` or `tc_change`
//!   (`parity/thomp_bell.rs`): the reference points `F01`, `Fmax` and `F05` and the shapes
//!   `EXACT`; `FM_change`, `E_change`, `Lc_change`, `tc_change`, `Lt`, `sel`, the six matrices,
//!   the rest of `df_Es` and `currents` `CLOSE`.
//! - `VPA` with `boot` (`parity/vpa_boot.rs`): each resample's skip reason, plus group and
//!   number of length classes, R's warnings (in order) and errors `EXACT`; each resample's N,
//!   B, mid-lengths and fishing mortality at length, the medians and the confidence intervals
//!   `CLOSE`; `maxDen` (univariate `ks::kde()`) `EXACT`, bit for bit.
//! - `predict_mod` with `boot` (`parity/predict_mod_boot.rs`): each resample's skip reason, the
//!   added columns, R's warnings (in order) and errors `EXACT`; each resample's current fishing
//!   mortality, `SPR`, reference points and their ratios, `misc$FM_change`, the yield and
//!   biomass curves, the medians and the confidence intervals `CLOSE`; `maxDen` `EXACT`, bit
//!   for bit.
//! - `prod_mod` (`parity/prod_mod.rs`): R's errors, and its stop where Rust rejects input,
//!   `EXACT`; the vectors, the regressions' coefficients, MSY, fMSY and the virgin biomass
//!   of both models `CLOSE`.
//! - `select` (`parity/select.rs`): R's errors, and what R does with the inputs Rust rejects,
//!   `EXACT`; every vector, the regression's coefficients and every scalar of the gillnet and
//!   trawl experiments `CLOSE`.
//! - `recruitment` (`parity/recruitment.rs`): R's errors, `cor_months`, `months`, `months_abb`
//!   and whether R returns vectors `EXACT`; `ti`, `tS_frac`, `all_recruits`, `mean_recruits`
//!   and `per_recruits` `CLOSE`.
//!
//! The cases in [`SLOW_CASES`] run only with `PARROTFISH_FULL_PARITY=1` (the summary lists them
//! as skipped otherwise, and CI skips them).
//!
//! Writes the summary to `.parity-summary.txt` at the repository root (git-ignored).

// EXACT comparisons are meant exactly; R writes peaks_mat as doubles.
#![allow(clippy::float_cmp, clippy::cast_precision_loss)]

use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use chrono::NaiveDate;
use ndarray::Array2;
use parrotfish_core::elefan::{
    FitCurves, FitCurvesData, FitCurvesOptions, FitScore, GrowthParams, RestructureOptions,
    Restructured, lfq_restructure,
};
use parrotfish_core::growth::{VbgfParams, age_at_length, length_at_age};
use parrotfish_core::lfq::{
    Aggregate, CreateOptions, LengthUnit, Measurements, ModifyOptions, lfq_create, lfq_modify,
};
use parrotfish_core::mortality::{
    AgeClasses, Catch, CatchCurve, CatchCurveGrowth, CatchCurveOptions, EmpiricalInputs,
    EmpiricalM, EmpiricalMethod, OGIVE_NOT_ESTIMATED, RegressionPoints, catch_curve,
    catch_curve_age, m_empirical,
};
use parrotfish_core::rstats::{pbeta, pt, qt};
use parrotfish_core::wide::{WideTable, read_wide_csv};
use parrotfish_core::{
    CohortSeqError, Error, GaSettingError, LfqData, LookupTableError, date_to_year_decimal,
};

#[path = "parity/beverton_holt.rs"]
mod beverton_holt;
#[path = "parity/boot.rs"]
mod boot;
#[path = "parity/boot_summary.rs"]
mod boot_summary;
#[path = "parity/boot_uni_summary.rs"]
mod boot_uni_summary;
#[path = "parity/catchcurve_boot.rs"]
mod catchcurve_boot;
#[path = "parity/elefan.rs"]
mod elefan;
#[path = "parity/elefan_ga.rs"]
mod elefan_ga;
#[path = "parity/elefansa.rs"]
mod elefansa;
#[path = "parity/gensa.rs"]
mod gensa;
#[path = "parity/lfqraise.rs"]
mod lfqraise;
#[path = "parity/m_stoch_then.rs"]
mod m_stoch_then;
#[path = "parity/powell_wetherall.rs"]
mod powell_wetherall;
#[path = "parity/predict_mod_boot.rs"]
mod predict_mod_boot;
#[path = "parity/prediction.rs"]
mod prediction;
#[path = "parity/prod_mod.rs"]
mod prod_mod;
#[path = "parity/recruitment.rs"]
mod recruitment;
#[path = "parity/rrandom.rs"]
mod rrandom;
#[path = "parity/sa_boot.rs"]
mod sa_boot;
#[path = "parity/select.rs"]
mod select;
#[path = "parity/selectivity.rs"]
mod selectivity;
#[path = "parity/smoothspline.rs"]
mod smoothspline;
#[path = "parity/thomp_bell.rs"]
mod thomp_bell;
#[path = "parity/vpa.rs"]
mod vpa;
#[path = "parity/vpa_boot.rs"]
mod vpa_boot;
#[path = "parity/z_cpue.rs"]
mod z_cpue;

const CLOSE_REL: f64 = 1e-12;
const CLOSE_ABS: f64 = 1e-12;

fn close(rust: f64, r: f64) -> bool {
    (rust - r).abs() <= CLOSE_REL * r.abs() + CLOSE_ABS
}

/// Bit-identical, counting NaN as equal to NaN (R's NA and NaN are both NaN in Rust).
fn identical(rust: f64, r: f64) -> bool {
    rust == r || (rust.is_nan() && r.is_nan())
}

/// Units in the last place between two finite doubles of the same sign.
fn ulps(a: f64, b: f64) -> u64 {
    if a == b || a.is_nan() || b.is_nan() || a.is_sign_negative() != b.is_sign_negative() {
        return 0;
    }
    a.to_bits().abs_diff(b.to_bits())
}

fn reference_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../reference")
}

fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// One row of a cases file: its cells by column name.
struct Case {
    name: String,
    cells: HashMap<String, String>,
}

impl Case {
    fn get(&self, column: &str) -> &str {
        self.cells
            .get(column)
            .unwrap_or_else(|| panic!("case {}: no column {column}", self.name))
    }
}

/// A family of reference cases: one TropFishR function.
struct Family {
    /// `reference/cases/<name>.csv` and `reference/output/<name>/`.
    name: &'static str,
    /// The R function, for the summary.
    r_function: &'static str,
    /// Compares one case with R's outputs in its folder.
    check: fn(&Case, &Path) -> Result<Checked, String>,
}

/// The cases left out of the default run (and CI) for time; `PARROTFISH_FULL_PARITY=1` runs
/// them. `bootsummary_binned3_blocks`: `kdde.binned.nd`'s blocks, 90 `fft()`s of 128^3 points,
/// about 70 s of a debug build against 21 s for every other case together (2026-12-18, aarch64
/// macOS).
const SLOW_CASES: [&str; 1] = ["bootsummary_binned3_blocks"];

/// Whether `PARROTFISH_FULL_PARITY=1` asks for the [`SLOW_CASES`] too.
fn full_parity() -> bool {
    std::env::var("PARROTFISH_FULL_PARITY").is_ok_and(|v| v == "1")
}

const FAMILIES: [Family; 40] = [
    Family {
        name: "restructure",
        r_function: "lfqRestructure",
        check: check_restructure,
    },
    Family {
        name: "vbgf",
        r_function: "VBGF",
        check: check_vbgf,
    },
    Family {
        name: "date2yeardec",
        r_function: "date2yeardec",
        check: check_date2yeardec,
    },
    Family {
        name: "mempirical",
        r_function: "M_empirical",
        check: check_mempirical,
    },
    Family {
        name: "rrandom",
        r_function: "set.seed, runif, sample and GA::ga()",
        check: rrandom::check_rrandom,
    },
    Family {
        name: "fitcurves",
        r_function: "lfqFitCurves",
        check: check_fitcurves,
    },
    Family {
        name: "lfqcreate",
        r_function: "lfqCreate",
        check: check_lfqcreate,
    },
    Family {
        name: "elefan_ga",
        r_function: "ELEFAN_GA",
        check: elefan_ga::check_elefan_ga,
    },
    Family {
        name: "optimise",
        r_function: "optimize (R's stats)",
        check: elefan::check_optimise,
    },
    Family {
        name: "ascharacter",
        r_function: "as.character and as.numeric of doubles",
        check: elefan::check_ascharacter,
    },
    Family {
        name: "elefan",
        r_function: "ELEFAN",
        check: elefan::check_elefan,
    },
    Family {
        name: "lfqmodify",
        r_function: "lfqModify",
        check: check_lfqmodify,
    },
    Family {
        name: "ageatlength",
        r_function: "VBGF(L = )",
        check: check_ageatlength,
    },
    Family {
        name: "catchcurve",
        r_function: "catchCurve",
        check: check_catchcurve,
    },
    Family {
        name: "gensa",
        r_function: "GenSA::GenSA()",
        check: gensa::check_gensa,
    },
    Family {
        name: "elefansa",
        r_function: "ELEFAN_SA",
        check: elefansa::check_elefansa,
    },
    Family {
        name: "lfqresample",
        r_function: "lfqResample",
        check: boot::check_lfqresample,
    },
    Family {
        name: "elefan_ga_boot",
        r_function: "ELEFAN_GA_boot",
        check: boot::check_elefan_ga_boot,
    },
    Family {
        name: "elefan_sa_boot",
        r_function: "ELEFAN_SA_boot",
        check: sa_boot::check_elefan_sa_boot,
    },
    Family {
        name: "tdist",
        r_function: "pt, qt and pbeta (R's stats)",
        check: check_tdist,
    },
    Family {
        name: "bootsummary",
        r_function: "bootSummary (ks::Hpi, ks::kde)",
        check: boot_summary::check_bootsummary,
    },
    Family {
        name: "catchcurve_boot",
        r_function: "catchCurve(boot = )",
        check: catchcurve_boot::check_catchcurve_boot,
    },
    Family {
        name: "bootunisummary",
        r_function: "bootUniSummary (ks::kde, KernSmooth::dpik)",
        check: boot_uni_summary::check_bootunisummary,
    },
    Family {
        name: "selectogive",
        r_function: "select_ogive",
        check: selectivity::check_selectogive,
    },
    Family {
        name: "zbevertonholt",
        r_function: "Z_BevertonHolt",
        check: beverton_holt::check_zbevertonholt,
    },
    Family {
        name: "zcpue",
        r_function: "Z_CPUE",
        check: z_cpue::check_zcpue,
    },
    Family {
        name: "mstochthen",
        r_function: "MstochThen",
        check: m_stoch_then::check_mstochthen,
    },
    Family {
        name: "powellwetherall",
        r_function: "powell_wetherall",
        check: powell_wetherall::check_powellwetherall,
    },
    Family {
        name: "vpa",
        r_function: "VPA",
        check: vpa::check_vpa,
    },
    Family {
        name: "predictmod_ypr",
        r_function: "predict_mod (type = \"ypr\")",
        check: prediction::check_predictmod_ypr,
    },
    Family {
        name: "lfqraise",
        r_function: "lfqRaise",
        check: lfqraise::check_lfqraise,
    },
    Family {
        name: "smoothspline",
        r_function: "smooth.spline and predict (R's stats)",
        check: smoothspline::check_smoothspline,
    },
    Family {
        name: "stocksim",
        r_function: "stock_sim",
        check: thomp_bell::check_stocksim,
    },
    Family {
        name: "predictmod_tb_grid",
        r_function: "predict_mod (type = \"ThompBell\", Lc_change or tc_change)",
        check: thomp_bell::check_predictmod_tb_grid,
    },
    Family {
        name: "vpa_boot",
        r_function: "VPA(boot = )",
        check: vpa_boot::check_vpa_boot,
    },
    Family {
        name: "predictmod_tb_fm",
        r_function: "predict_mod (type = \"ThompBell\", FM_change only)",
        check: thomp_bell::check_predictmod_tb_fm,
    },
    Family {
        name: "predictmod_boot",
        r_function: "predict_mod(boot = )",
        check: predict_mod_boot::check_predictmod_boot,
    },
    Family {
        name: "prodmod",
        r_function: "prod_mod",
        check: prod_mod::check_prodmod,
    },
    Family {
        name: "select",
        r_function: "select",
        check: select::check_select,
    },
    Family {
        name: "recruitment",
        r_function: "recruitment",
        check: recruitment::check_recruitment,
    },
];

/// A case that matches R: its summary line, and how many of its values are bit-identical.
struct Checked {
    line: String,
    identical: usize,
    values: usize,
}

impl Checked {
    fn error(line: String) -> Self {
        Self {
            line,
            identical: 0,
            values: 0,
        }
    }
}

fn cases(family: &str) -> Vec<Case> {
    let path = reference_dir().join("cases").join(format!("{family}.csv"));
    let mut rdr =
        csv::Reader::from_path(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let header = rdr.headers().unwrap().clone();
    rdr.records()
        .map(|rec| {
            let rec = rec.unwrap();
            let cells: HashMap<String, String> = header
                .iter()
                .zip(rec.iter())
                .map(|(h, v)| (h.to_owned(), v.to_owned()))
                .collect();
            Case {
                name: cells["case"].clone(),
                cells,
            }
        })
        .collect()
}

fn read_table(path: &Path) -> Result<WideTable, String> {
    let file = fs::File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    read_wide_csv(file).map_err(|e| format!("{}: {e}", path.display()))
}

/// A number as R writes it: `%.17g`, `NA`, `NaN`, `Inf`, `-Inf`.
fn parse_r_number(s: &str) -> Result<f64, String> {
    match s {
        "NA" => Ok(f64::NAN),
        _ => s.parse().map_err(|e| format!("'{s}': {e}")),
    }
}

/// The lines after the header of a one-column file R wrote.
fn read_column(path: &Path) -> Result<Vec<String>, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(text.lines().skip(1).map(str::to_owned).collect())
}

/// R's error message, if R stopped; and its warnings, for the summary.
fn r_conditions(dir: &Path) -> (Option<String>, String) {
    let error = fs::read_to_string(dir.join("error.txt"))
        .ok()
        .map(|e| e.trim().to_owned());
    let warnings = fs::read_to_string(dir.join("warnings.txt"))
        .map(|w| format!(" (R warns: {})", w.trim().replace('\n', "; ")))
        .unwrap_or_default();
    (error, warnings)
}

/// R's `stop()` message for the error Rust returned.
fn same_error(rust: &Error, r_message: &str) -> bool {
    match rust {
        Error::InvalidMovingAverage(_) => r_message.contains("MA must be an odd integer"),
        Error::EmptySample { index, date } => r_message.contains(&format!(
            "Sample {} (Date: {date}) contains only zeros",
            index + 1
        )),
        Error::MissingFirstAge => r_message.contains("Either length L or age t has to be provided"),
        Error::MissingLinf => r_message.contains("You have to provide either Linf or Winf"),
        // R's messages, two of which Rust corrects (TECHNICAL.md, "Errors")
        Error::MissingMortalityInput { method, .. } => {
            r_message
                == match *method {
                    "RikhterEfanov" => "RikhterEfanov requires K_l and tm50".to_owned(),
                    "Then_tmax" => "Then_max requires tmax".to_owned(),
                    _ => rust.to_string(),
                }
        }
        Error::InvalidCohortCount { reason, .. } => r_message.contains(match reason {
            CohortSeqError::NotFinite => "'from' must be a finite number",
            CohortSeqError::WrongSign => "wrong sign in 'by' argument",
            CohortSeqError::TooMany => "'by' argument is much too small",
        }),
        Error::LengthBinsUnsorted => {
            r_message.contains("'vec' must be sorted non-decreasingly and not contain NAs")
        }
        Error::InvalidLmin(_) => r_message.contains("'from' must be a finite number"),
        Error::NoMeasurements | Error::InfiniteLength(_) => {
            r_message.contains("'to' must be a finite number")
        }
        Error::LminAboveLengths { .. } => r_message.contains("wrong sign in 'by' argument"),
        Error::TooManyLengthClasses { .. } => {
            r_message.contains("'by' argument is much too small")
                || r_message.contains("invalid '(to - from)/by'")
        }
        // Rust rejects every bin_size that is not finite and positive; R stops in seq()
        Error::InvalidBinSize(_) => {
            r_message.contains("invalid '(to - from)/by'")
                || r_message.contains("wrong sign in 'by' argument")
                || r_message.contains("'to' must be a finite number")
        }
        Error::LengthBelowLmin { .. } => r_message.contains("arguments must have same length"),
        Error::PlusGroupNotMidLength(_) => {
            r_message.contains("argument of length 0")
                || r_message.contains(" is not an element of midLengths")
        }
        // lfqModify's bin_size, catchCurve's binSize
        Error::BinSizeBelowClassWidth { .. } => {
            r_message.contains("The specified bin_size is smaller than the bin size")
                || r_message.contains("The specified binSize is smaller than the bin size")
        }
        Error::NonFiniteMidLength(_) => {
            r_message.contains("missing value where TRUE/FALSE needed")
                || r_message.contains("'to' must be a finite number")
        }
        Error::SingleLengthClass | Error::AggregatedCountsMissing => {
            r_message.contains("missing value where TRUE/FALSE needed")
        }
        Error::NegativeMidLength(_) => {
            r_message.contains("arguments must have same length")
                || r_message.contains("wrong sign in 'by' argument")
                || r_message
                    .contains("number of items to replace is not a multiple of replacement length")
        }
        Error::DuplicateSampleDate(_) => r_message.contains("arguments must have same length"),
        Error::CatchIsVector { .. } => {
            r_message.contains("incorrect number of dimensions")
                || r_message.contains("'x' must be an array of at least two dimensions")
        }
        // Rust rejects a subset that leaves nothing; R returns no samples or length classes
        // (shape.txt), or stops in a later step: if(NA) of midLengths[2] when re-binning
        Error::EmptySelection { .. } => {
            r_message.contains("missing value where TRUE/FALSE needed")
                || r_message.contains("no rows to aggregate")
        }
        Error::InvalidGaSetting(e) => r_message.contains(match e {
            GaSettingError::MaxIterBelowOne => {
                "The maximum number of iterations must be at least 1."
            }
            GaSettingError::ElitismAbovePopSize { .. } => {
                "The elitism cannot be larger that population size."
            }
            GaSettingError::CrossoverProbability(_) => {
                "Probability of crossover must be between 0 and 1."
            }
            GaSettingError::MutationProbability(_) => {
                "If numeric probability of mutation must be between 0 and 1."
            }
            GaSettingError::BoundsLength { .. } => {
                "lower and upper must be vector of the same length!"
            }
            GaSettingError::EmptyPopulation | GaSettingError::NoVariables => return false,
        }),
        Error::InvalidOptimizeInterval(message) => r_message == *message,
        Error::InvalidCrossGrid { reason, .. } => r_message.contains(match reason {
            CohortSeqError::NotFinite => "'from' must be a finite number",
            CohortSeqError::WrongSign => "wrong sign in 'by' argument",
            CohortSeqError::TooMany => "'by' argument is much too small",
        }),
        Error::NoElefanScore => r_message == "subscript out of bounds",
        // VBGF(L = ) and catchCurve
        Error::MissingFirstLength => {
            r_message.contains("Either length L or age t has to be provided")
        }
        Error::MissingVbgfParameter(_) => {
            r_message.contains("missing value where TRUE/FALSE needed")
        }
        Error::InvalidLookupTable { reason, .. } => match reason {
            LookupTableError::NotFinite => r_message.contains("'from' must be a finite number"),
            LookupTableError::WrongSign => r_message.contains("wrong sign in 'by' argument"),
            LookupTableError::TooMany => {
                r_message.contains("'by' argument is much too small")
                    || r_message.contains("invalid '(to - from)/by'")
            }
            _ => false,
        },
        Error::LookupTableUnsorted => {
            r_message.contains("'vec' must be sorted non-decreasingly and not contain NAs")
        }
        Error::SelectMissingMidLengths => r_message
            .contains("The method requires midpoints of length classes (midLengths)."),
        Error::SelectMissingType => r_message.contains(
            "Please indicate if a gillnet or trawl selectivity experiment was peroformed",
        ),
        Error::UnknownSelectType(_) => r_message.contains("object 'res2' not found"),
        Error::SelectTooFewNets { .. } => r_message.contains("subscript out of bounds"),
        Error::SelectLengthsDiffer { .. } => {
            r_message.contains("variable lengths differ (found for 'classes.num')")
        }
        Error::RegressionNoCases => r_message.contains("0 (non-NA) cases"),
        Error::RegressionNotFinite { variable } => {
            r_message.contains(&format!("NA/NaN/Inf in '{variable}'"))
        }
        // catchCurve's message; R's indexing of a vector in recruitment
        Error::CatchColumnsWithVector => {
            r_message
                .contains("catch_columns selects columns of a catch matrix, but the catch is a vector")
                || r_message == "incorrect number of dimensions"
        }
        // recruitment: R's ti[,i] <- ..., if(is.na(catch_column)), and the list N_months_loop
        // becomes without a month
        Error::RecruitmentEmpty { .. } => r_message == "replacement has length zero",
        Error::RecruitmentCatchColumns { given } => {
            if *given == 0 {
                r_message == "argument is of length zero"
            } else {
                r_message == "the condition has length > 1"
            }
        }
        Error::RecruitmentLengthsDiffer { .. } => {
            r_message == "number of items to replace is not a multiple of replacement length"
        }
        Error::RecruitmentNoMonths { .. } => {
            r_message == "dim(X) must have a positive length"
                || r_message == "incorrect number of subscripts on matrix"
        }
        // catchCurve's message; R's indexing in Z_BevertonHolt and powell_wetherall
        Error::InvalidCatchColumn { ncol, .. } => {
            r_message.contains(&format!(
                "catch_columns has to contain column numbers of the catch matrix (between 1 and {ncol})."
            )) || r_message == "subscript out of bounds"
                || r_message == "undefined columns selected"
        }
        Error::CatchMatrixWithoutColumns => r_message.contains(
            "The catch curve with constant time interval is not applicable to length-frequency data",
        ),
        // catchCurve, or rowsum() when re-binning
        Error::CatchLengthMismatch { .. } => {
            r_message.contains("Age/length classes and catch vector do not have the same length!")
                || r_message.contains("incorrect length for 'group'")
                || r_message.contains("Ages and catch do not have the same length!")
        }
        Error::MissingGrowthParameters => {
            r_message.contains("You need to assign values to Linf and K")
        }
        Error::InvalidRegressionPoints { points, .. } => r_message.contains(&format!(
            "reg_int has to contain the numbers of the first and last point used for the regression line (whole numbers between 1 and {points},"
        )),
        Error::NoRegressionLine => r_message.contains("subscript out of bounds"),
        Error::AutoRegressionFailed => r_message.contains("NA/NaN argument"),
        Error::OgiveWithCumulative => r_message
            .contains("It is not possible to estimate the selection ogive for the cumulative"),
        Error::OgiveLengthsDiffer { .. } => r_message.contains("variable lengths differ"),
        Error::BinSizeWithAges => {
            r_message.contains("binSize requires length-frequency data (midLengths).")
        }
        Error::CohortLongerThanAges { .. } => r_message.contains("invalid 'times' argument"),
        Error::InconsistentBounds { .. } => {
            r_message.contains("Lower and upper bounds are not consistent")
        }
        Error::NonFiniteStart { .. } => r_message.contains("par contains NA, NAN or Inf"),
        // lfqResample's sample() and hist(), and ELEFAN_GA_boot's set.seed() and bootSummary
        Error::NonFiniteProbability { .. } => r_message.contains("NA in probability vector"),
        Error::TooFewPositiveProbabilities => r_message.contains("too few positive probabilities"),
        Error::ResampleSize { .. } => r_message.contains("invalid 'size' argument"),
        Error::ResampleSingleLengthClass => {
            r_message.contains("invalid number of 'breaks'")
                || r_message.contains("incorrect number of probabilities")
        }
        Error::ResampleBins { .. } => {
            r_message.contains("number of items to replace is not a multiple of replacement length")
        }
        // checkBoot and MstochThen: R's messages word for word
        Error::BootMissingColumns(_) | Error::BootSeedCount { .. } => r_message == rust.to_string(),
        Error::InvalidSeed(_) | Error::SeedOutOfRange(_) => {
            r_message.contains("supplied seed is not a valid integer")
        }
        // Rust rejects nresamp = 0; R fits nothing and stops in bootSummary
        Error::NoResamples => r_message.contains("undefined columns selected"),
        Error::YearsNotInData(_) => r_message.contains("are not in the lfq data!"),
        Error::SeveralYears => r_message.contains("The lfq data spans several years"),
        Error::VectoriseCatchNotMatrix => r_message.contains("Catch is not of class matrix"),
        Error::RobustRegressionNoPoints => {
            r_message.contains("missing value where TRUE/FALSE needed")
        }
        Error::UnknownSelectionCurve(name) => r_message.contains(&format!(
            "{name} not recognised, possible curve types are"
        )),
        // Z_BevertonHolt's message; powell_wetherall stops in its plot
        Error::CatchColumnsRequired => {
            r_message.contains(
                "Please provide numbers indicating which column of the catch matrix should be analysed!",
            ) || r_message.contains("'x' and 'y' lengths differ")
        }
        Error::LineNotFinite { .. } => r_message.contains("'a' and 'b' must be finite"),
        Error::NoPrimeClass(_) => r_message.contains("argument of length 0"),
        Error::UnknownLwUnit(_) => r_message.contains("'arg' should be one of"),
        Error::YprRelativeFishingMortality => {
            r_message.contains("ypr does not work with relative changes in FM")
        }
        Error::MissingRecruitment => {
            r_message.contains("Either the age or the length at recruitment (tr or Lr)")
        }
        // R computes with NULL and stops building a data frame, in ifelse() or in seq()
        Error::MissingFirstCapture { .. } => {
            r_message.contains("replacement has 0 rows")
                || r_message.contains("argument is of length zero")
        }
        Error::YprMissingParameter { .. } => {
            r_message.contains("replacement has length zero")
                || r_message.contains("arguments imply differing number of rows")
                || r_message.contains("'to' must be of length 1")
        }
        Error::TooFewLengthClasses(_) => r_message.contains("replacement has length zero"),
        Error::InvalidOgiveLengths { .. } => {
            r_message.contains("wrong sign in 'by' argument")
                || r_message.contains("'by' argument is much too small")
                || r_message.contains("must be a finite number")
                || r_message.contains("invalid '(to - from)/by'")
        }
        // stock_sim: R computes with NULL, or indexes a data frame that lost its columns
        Error::StockSimTooFewClasses(_) | Error::StockSimMissingFm => {
            r_message.contains("replacement has length zero")
        }
        Error::StockSimMissingMortality => {
            r_message.contains("invalid argument to unary operator")
                || r_message.contains("replacement has length zero")
        }
        Error::StockSimPlusGroup { .. } => {
            r_message.contains("incorrect number of dimensions")
                || r_message.contains("subscript out of bounds")
        }
        Error::StockSimPlusGroupMissing { .. } => r_message.contains("subscript out of bounds"),
        Error::ThompBellMissingMortality => r_message
            .contains("Either M or Z has to be provided (in 'param$par' or 'param')!"),
        Error::ThompBellMissingFirstCapture => r_message.contains("argument is of length zero"),
        Error::ThompBellGridWithAges => r_message.contains("undefined columns selected"),
        Error::ThompBellTooFewFishingMortalities(_) => {
            r_message.contains("subscript out of bounds")
        }
        Error::ThompBellSingleFirstCapture => {
            r_message.contains("subscript out of bounds") || r_message.contains("NA/NaN argument")
        }
        Error::ThompBellFirstCaptureRows { .. } => {
            r_message.contains("arguments imply differing number of rows")
        }
        Error::ThompBellMissingSelection => r_message.contains(
            "Please provide either fishing mortality FM (in 'param') per length class or a Lc value!",
        ),
        Error::ThompBellNoFishingMortality => r_message.contains("subscript out of bounds"),
        Error::ThompBellExploitationRows {
            e_change,
            fm_change,
        } => r_message.contains(&format!(
            "replacement has {e_change} rows, data has {fm_change}"
        )),
        Error::ThompBellCurrentsWithAges => {
            r_message.contains("arguments imply differing number of rows")
        }
        Error::ThompBellMissingParameter { .. } => {
            r_message.contains("replacement has length zero")
                || r_message.contains("arguments imply differing number of rows")
        }
        Error::YprNoReferencePoint { .. } => {
            r_message.contains("argument of length 0")
                || r_message.contains("arguments imply differing number of rows")
                || r_message.contains("replacement has 0 rows")
                || r_message.contains("replacement has length zero")
        }
        // smooth.spline and predict() of it: R's messages word for word
        Error::SmoothSplineLengthsDiffer { .. } => r_message == "'x' and 'y' lengths differ",
        Error::SmoothSplineNotFinite => {
            r_message == "missing or infinite values in inputs are not allowed"
        }
        Error::SmoothSplineTolNotPositive { .. } => {
            r_message == "'tol' must be strictly positive and finite"
        }
        Error::SmoothSplineTooFewUniqueX { .. } => {
            r_message == "need at least four unique 'x' values"
        }
        Error::SmoothSplineArgumentNotFinite { arg, .. } => {
            r_message == format!("NA/NaN/Inf in foreign function call (arg {arg})")
        }
        Error::SmoothSplineLeveragesMissing { .. } => {
            r_message == "NA lev[]; probably smoothing parameter 'spar' way too large!"
        }
        Error::SmoothSplineSparTooSmall { .. } => {
            r_message == "smoothing parameter value too small"
        }
        Error::SmoothSplinePredictMissing { .. } => {
            r_message == "vector size cannot be NA"
                || r_message == "missing value where TRUE/FALSE needed"
        }
        _ => false,
    }
}

/// Compares Rust's result with R's error, when R stopped.
fn compare_error<T>(result: Result<T, Error>, r_error: &str) -> Result<Checked, String> {
    match result {
        Err(e) if same_error(&e, r_error) => Ok(Checked::error(format!("both stop: {e}"))),
        Err(e) => Err(format!("R stops with '{r_error}', Rust with '{e}'")),
        Ok(_) => Err(format!("R stops with '{r_error}', Rust does not")),
    }
}

// ---- lfqRestructure ----------------------------------------------------------------------

fn check_restructure(case: &Case, dir: &Path) -> Result<Checked, String> {
    let input = fs::read_to_string(dir.join("input.csv")).map_err(|e| e.to_string())?;
    let lfq = LfqData::from_csv_str(&input).map_err(|e| format!("input.csv: {e}"))?;
    let options = RestructureOptions {
        ma: case.get("MA").parse().map_err(|e| format!("MA: {e}"))?,
        addl_sqrt: match case.get("addl_sqrt") {
            "TRUE" => true,
            "FALSE" => false,
            other => return Err(format!("addl_sqrt must be TRUE or FALSE, got {other}")),
        },
    };
    let result = lfq_restructure(&lfq, options);

    if let (Some(r_error), _) = r_conditions(dir) {
        return compare_error(result, &r_error);
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;
    compare_restructure(&rust, dir)
}

fn compare_restructure(rust: &Restructured, dir: &Path) -> Result<Checked, String> {
    let rcounts = read_table(&dir.join("rcounts.csv"))?.values;
    let peaks = read_table(&dir.join("peaks_mat.csv"))?.values;
    let summary = fs::read_to_string(dir.join("summary.csv")).map_err(|e| e.to_string())?;
    let r_asp: f64 = summary
        .lines()
        .nth(1)
        .and_then(|l| l.split(',').next())
        .and_then(|v| v.parse().ok())
        .ok_or("summary.csv: no ASP")?;

    if rust.rcounts.dim() != rcounts.dim() || rust.peaks_mat.dim() != peaks.dim() {
        return Err(format!(
            "shape {:?}, R {:?}",
            rust.rcounts.dim(),
            rcounts.dim()
        ));
    }

    let mut problems = Vec::new();
    let (mut identical, mut max_abs) = (0, 0.0_f64);
    for ((idx, &a), &b) in rust.rcounts.indexed_iter().zip(&rcounts) {
        if a == b {
            identical += 1;
        }
        max_abs = max_abs.max((a - b).abs());
        if (a > 0.0, a < 0.0) != (b > 0.0, b < 0.0) {
            problems.push(format!("rcounts{idx:?} sign: {a} vs R {b}"));
        } else if !close(a, b) {
            problems.push(format!("rcounts{idx:?}: {a} vs R {b}"));
        }
    }
    for ((idx, &a), &b) in rust.peaks_mat.indexed_iter().zip(&peaks) {
        if a as f64 != b {
            problems.push(format!("peaks_mat{idx:?}: {a} vs R {b}"));
        }
    }
    if !close(rust.asp, r_asp) {
        problems.push(format!("ASP: {} vs R {r_asp}", rust.asp));
    }

    if problems.is_empty() {
        Ok(Checked {
            line: format!(
                "rcounts {identical}/{} identical (max |diff| {max_abs:.1e}), peaks_mat identical, ASP |diff| {:.1e}",
                rcounts.len(),
                (rust.asp - r_asp).abs()
            ),
            identical,
            values: rcounts.len(),
        })
    } else {
        problems.truncate(10);
        Err(problems.join("; "))
    }
}

// ---- VBGF --------------------------------------------------------------------------------

/// The param list R passed to VBGF (`param.csv`), with R's defaults for the rest.
fn read_vbgf_params(dir: &Path) -> Result<VbgfParams, String> {
    let text = fs::read_to_string(dir.join("param.csv")).map_err(|e| e.to_string())?;
    let mut given = BTreeMap::new();
    for line in text.lines().skip(1) {
        let (name, value) = line
            .split_once(',')
            .ok_or_else(|| format!("param.csv: '{line}'"))?;
        given.insert(name.to_owned(), parse_r_number(value)?);
    }
    let required = |name: &str| {
        given
            .get(name)
            .copied()
            .ok_or_else(|| format!("param.csv: no {name}"))
    };
    let mut par = VbgfParams::new(required("Linf")?, required("K")?);
    for (name, &value) in &given {
        match name.as_str() {
            "Linf" | "K" => {}
            "t0" => par.t0 = value,
            "t_anchor" => par.t_anchor = Some(value),
            "C" => par.c = value,
            "ts" => par.ts = value,
            "D" => par.d = value,
            other => return Err(format!("param.csv: unknown parameter {other}")),
        }
    }
    Ok(par)
}

fn check_vbgf(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let par = read_vbgf_params(dir)?;
    let t = read_column(&dir.join("t.csv"))?
        .iter()
        .map(|v| parse_r_number(v))
        .collect::<Result<Vec<f64>, _>>()?;
    let result = length_at_age(&par, &t);

    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error);
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;
    let r_lt = read_column(&dir.join("Lt.csv"))?
        .iter()
        .map(|v| parse_r_number(v))
        .collect::<Result<Vec<f64>, _>>()?;
    if rust.len() != r_lt.len() {
        return Err(format!("{} lengths, R {}", rust.len(), r_lt.len()));
    }

    let mut problems = Vec::new();
    let (mut identical_n, mut max_abs, mut max_ulps, mut max_margin) = (0, 0.0_f64, 0, 0.0_f64);
    for (i, (&a, &b)) in rust.iter().zip(&r_lt).enumerate() {
        if identical(a, b) {
            identical_n += 1;
        } else if a.is_finite() && b.is_finite() && close(a, b) {
            max_abs = max_abs.max((a - b).abs());
            max_ulps = max_ulps.max(ulps(a, b));
            max_margin = max_margin.max((a - b).abs() / (CLOSE_REL * b.abs() + CLOSE_ABS));
        } else {
            problems.push(format!("Lt[{i}] (t = {}): {a} vs R {b}", t[i]));
        }
    }
    if problems.is_empty() {
        Ok(Checked {
            line: format!(
                "Lt {identical_n}/{} identical (max |diff| {max_abs:.1e}, {max_ulps} ulp, {:.2}% of CLOSE){warnings}",
                r_lt.len(),
                100.0 * max_margin
            ),
            identical: identical_n,
            values: r_lt.len(),
        })
    } else {
        problems.truncate(10);
        Err(problems.join("; "))
    }
}

// ---- date2yeardec ------------------------------------------------------------------------

fn check_date2yeardec(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let rows = read_column(&dir.join("yeardec.csv"))?;
    let mut problems = Vec::new();
    for row in &rows {
        let (date, r_value) = row
            .split_once(',')
            .ok_or_else(|| format!("yeardec.csv: '{row}'"))?;
        let date =
            NaiveDate::parse_from_str(date, "%Y-%m-%d").map_err(|e| format!("{date}: {e}"))?;
        let r_value = parse_r_number(r_value)?;
        let rust = date_to_year_decimal(date);
        if rust != r_value {
            problems.push(format!("{date}: {rust} vs R {r_value}"));
        }
    }
    if problems.is_empty() {
        Ok(Checked {
            line: format!("{0}/{0} identical", rows.len()),
            identical: rows.len(),
            values: rows.len(),
        })
    } else {
        problems.truncate(10);
        Err(problems.join("; "))
    }
}

// ---- M_empirical -------------------------------------------------------------------------

/// The inputs R passed to `M_empirical`: `inputs.csv`, `Bl.csv` and `method.csv`.
fn read_mempirical_inputs(dir: &Path) -> Result<(EmpiricalInputs, Vec<EmpiricalMethod>), String> {
    let mut inputs = EmpiricalInputs::default();
    for line in read_column(&dir.join("inputs.csv"))? {
        let (name, value) = line
            .split_once(',')
            .ok_or_else(|| format!("inputs.csv: '{line}'"))?;
        if name == "schooling" {
            inputs.schooling = match value {
                "TRUE" => true,
                "FALSE" => false,
                other => return Err(format!("schooling must be TRUE or FALSE, got {other}")),
            };
            continue;
        }
        let value = Some(parse_r_number(value)?);
        match name {
            "Linf" => inputs.linf = value,
            "Winf" => inputs.winf = value,
            "K_l" => inputs.k_l = value,
            "K_w" => inputs.k_w = value,
            "temp" => inputs.temp = value,
            "tmax" => inputs.tmax = value,
            "tm50" => inputs.tm50 = value,
            "GSI" => inputs.gsi = value,
            "Wdry" => inputs.wdry = value,
            "Wwet" => inputs.wwet = value,
            other => return Err(format!("inputs.csv: unknown input {other}")),
        }
    }
    if dir.join("Bl.csv").exists() {
        inputs.bl = Some(
            read_column(&dir.join("Bl.csv"))?
                .iter()
                .map(|v| parse_r_number(v))
                .collect::<Result<_, _>>()?,
        );
    }
    let method = read_column(&dir.join("method.csv"))?
        .iter()
        .map(|m| EmpiricalMethod::from_r_name(m).ok_or_else(|| format!("unknown method {m}")))
        .collect::<Result<_, _>>()?;
    Ok((inputs, method))
}

/// Compares estimates at `CLOSE`: R's NA is Rust's `None` or NaN, R's NaN is NaN.
fn compare_estimate(what: &str, rust: Option<f64>, r: &str, problems: &mut Vec<String>) -> bool {
    let r_value = match parse_r_number(r) {
        Ok(v) => v,
        Err(e) => {
            problems.push(format!("{what}: {e}"));
            return false;
        }
    };
    let same = match (rust, r) {
        (None, "NA") => true,
        (None, _) => false,
        (Some(a), "NA") => a.is_nan(),
        (Some(a), _) => identical(a, r_value),
    };
    if !same && !rust.is_some_and(|a| a.is_finite() && r_value.is_finite() && close(a, r_value)) {
        problems.push(format!("{what}: {rust:?} vs R {r}"));
    }
    same
}

fn check_mempirical(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let (inputs, method) = read_mempirical_inputs(dir)?;
    let result = m_empirical(&inputs, &method);

    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error);
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;

    let mut problems = Vec::new();
    let mut identical_n = 0;
    let values = match &rust {
        EmpiricalM::Estimates(rows) => {
            let r_rows = read_column(&dir.join("M.csv"))
                .map_err(|_| "R returned Gislason's data frame, Rust the matrix".to_owned())?;
            if rows.len() != r_rows.len() {
                return Err(format!("{} rows, R {}", rows.len(), r_rows.len()));
            }
            for (row, r_row) in rows.iter().zip(&r_rows) {
                let (r_name, r_m) = r_row
                    .rsplit_once(',')
                    .ok_or_else(|| format!("M.csv: '{r_row}'"))?;
                let name = row.name.unwrap_or("NA");
                if name != r_name {
                    problems.push(format!("row name '{name}' vs R '{r_name}'"));
                }
                if compare_estimate(name, row.m, r_m, &mut problems) {
                    identical_n += 1;
                }
            }
            rows.len()
        }
        EmpiricalM::SizeDependent { bl, ml } => {
            let r_rows = read_column(&dir.join("Ml.csv"))
                .map_err(|_| "R returned the matrix, Rust Gislason's data frame".to_owned())?;
            if ml.len() != r_rows.len() {
                return Err(format!("{} body lengths, R {}", ml.len(), r_rows.len()));
            }
            for ((&b, &m), r_row) in bl.iter().zip(ml).zip(&r_rows) {
                let (r_b, r_m) = r_row
                    .split_once(',')
                    .ok_or_else(|| format!("Ml.csv: '{r_row}'"))?;
                if !identical(b, parse_r_number(r_b)?) {
                    problems.push(format!("Bl {b} vs R {r_b}"));
                }
                if compare_estimate(&format!("Ml at Bl = {b}"), Some(m), r_m, &mut problems) {
                    identical_n += 1;
                }
            }
            ml.len()
        }
    };
    if problems.is_empty() {
        Ok(Checked {
            line: format!("M {identical_n}/{values} identical{warnings}"),
            identical: identical_n,
            values,
        })
    } else {
        problems.truncate(10);
        Err(problems.join("; "))
    }
}

// ---- lfqFitCurves ------------------------------------------------------------------------

/// The parameter sets R scored (`par.csv`, one per row); an empty cell is a parameter R left
/// out, which `C` and `ts` default to 0 in R's `VBGF`.
fn read_fitcurves_params(dir: &Path) -> Result<Vec<GrowthParams>, String> {
    let text = fs::read_to_string(dir.join("par.csv")).map_err(|e| e.to_string())?;
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().ok_or("par.csv: empty")?.split(',').collect();
    if header != ["Linf", "K", "t_anchor", "C", "ts"] {
        return Err(format!("par.csv: header {header:?}"));
    }
    lines
        .map(|line| {
            let cells: Vec<&str> = line.split(',').collect();
            let value = |i: usize, default: Option<f64>| match (cells.get(i), default) {
                (Some(&""), Some(d)) => Ok(d),
                (Some(v), _) if !v.is_empty() => parse_r_number(v),
                _ => Err(format!("par.csv: '{line}' needs column {}", header[i])),
            };
            Ok(GrowthParams {
                linf: value(0, None)?,
                k: value(1, None)?,
                t_anchor: value(2, None)?,
                c: value(3, Some(0.0))?,
                ts: value(4, Some(0.0))?,
            })
        })
        .collect()
}

/// Values compared at `CLOSE`, with the count of bit-identical ones.
#[derive(Default)]
struct CloseCount {
    identical: usize,
    values: usize,
    max_abs: f64,
}

impl CloseCount {
    /// The case's summary line, or its problems.
    fn finish(
        self,
        what: &str,
        warnings: &str,
        mut problems: Vec<String>,
    ) -> Result<Checked, String> {
        if problems.is_empty() {
            Ok(Checked {
                line: format!(
                    "{what} {}/{} identical (max |diff| {:.1e}){warnings}",
                    self.identical, self.values, self.max_abs
                ),
                identical: self.identical,
                values: self.values,
            })
        } else {
            problems.truncate(10);
            Err(problems.join("; "))
        }
    }

    fn check(&mut self, what: &str, rust: f64, r: f64, problems: &mut Vec<String>) {
        self.values += 1;
        if identical(rust, r) {
            self.identical += 1;
        } else if rust.is_finite() && r.is_finite() && close(rust, r) {
            self.max_abs = self.max_abs.max((rust - r).abs());
        } else {
            problems.push(format!("{what}: {rust} vs R {r}"));
        }
    }
}

/// The cells hit, as R writes them: `cell:count`, 1-based and column-major, space-separated.
fn hit_string(fit: &FitCurves) -> String {
    let (rows, cols) = fit.hit.dim();
    let mut cells = Vec::new();
    for j in 0..cols {
        for i in 0..rows {
            let h = fit.hit[[i, j]];
            if h != 0 {
                cells.push(format!("{}:{h}", 1 + i + j * rows));
            }
        }
    }
    cells.join(" ")
}

/// `FitCurvesData::score` against `FitCurvesData::fit`: the same doubles, bit for bit, or the
/// same error.
fn check_score_is_fit(
    score: Result<FitScore, parrotfish_core::Error>,
    fit: Result<&FitCurves, &parrotfish_core::Error>,
) -> Result<(), String> {
    match (score, fit) {
        (Ok(score), Ok(fit)) => {
            let bits = |s: &FitScore| {
                (
                    s.esp.to_bits(),
                    s.fasp.to_bits(),
                    s.fesp.to_bits(),
                    s.agemax.to_bits(),
                    s.ncohort,
                )
            };
            let of_fit = FitScore::from(fit);
            if bits(&score) == bits(&of_fit) {
                Ok(())
            } else {
                Err(format!("score {score:?} differs from fit {of_fit:?}"))
            }
        }
        // Debug, not ==: an error can hold a NaN
        (Err(a), Err(b)) if format!("{a:?}") == format!("{b:?}") => Ok(()),
        (score, fit) => Err(format!("score {score:?}, fit {fit:?}")),
    }
}

fn check_fitcurves(case: &Case, dir: &Path) -> Result<Checked, String> {
    let input = fs::read_to_string(dir.join("input.csv")).map_err(|e| e.to_string())?;
    let lfq = LfqData::from_csv_str(&input).map_err(|e| format!("input.csv: {e}"))?;
    let restructure = RestructureOptions {
        ma: case.get("MA").parse().map_err(|e| format!("MA: {e}"))?,
        addl_sqrt: case.get("addl_sqrt") == "TRUE",
    };
    let options = FitCurvesOptions {
        agemax: match case.get("agemax") {
            "" => None,
            v => Some(parse_r_number(v)?),
        },
        flagging_out: match case.get("flagging_out") {
            "TRUE" => true,
            "FALSE" => false,
            other => return Err(format!("flagging_out must be TRUE or FALSE, got {other}")),
        },
    };
    let pars = read_fitcurves_params(dir)?;
    let rs = lfq_restructure(&lfq, restructure).map_err(|e| format!("lfq_restructure: {e}"))?;
    let data = FitCurvesData::new(&lfq, &rs).map_err(|e| format!("FitCurvesData: {e}"))?;
    let results: Vec<_> = pars.iter().map(|par| data.fit(par, options)).collect();
    // FitCurvesData::score, the optimisers' fast path, gives fit's score bit for bit (#14)
    for (set, (par, fit)) in pars.iter().zip(&results).enumerate() {
        check_score_is_fit(data.score(par, options), fit.as_ref())
            .map_err(|e| format!("set {}: {e}", set + 1))?;
    }

    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        let [result] = <[_; 1]>::try_from(results)
            .map_err(|_| "a case where R stops has one parameter set".to_owned())?;
        return compare_error(result, &r_error);
    }
    let fits = results
        .into_iter()
        .collect::<Result<Vec<_>, _>>()
        .map_err(|e| format!("Rust fails ({e}), R does not"))?;
    let rows = read_column(&dir.join("scores.csv"))?;
    if rows.len() != fits.len() {
        return Err(format!("{} parameter sets, R {}", fits.len(), rows.len()));
    }

    let mut problems = Vec::new();
    let mut scores = CloseCount::default();
    let mut curves = CloseCount::default();
    for (set, (fit, row)) in fits.iter().zip(&rows).enumerate() {
        // agemax,ncohort,n_points,ESP,fASP,fESP,hit
        let cells: Vec<&str> = row.splitn(7, ',').collect();
        let [agemax, ncohort, n_points, esp, fasp, fesp, hit] = cells[..] else {
            return Err(format!("scores.csv: '{row}'"));
        };
        let exact = [
            (
                "agemax",
                fit.agemax.to_string(),
                parse_r_number(agemax)?.to_string(),
            ),
            ("ncohort", fit.ncohort().to_string(), ncohort.to_owned()),
            ("points", fit.lt.len().to_string(), n_points.to_owned()),
            ("hit", hit_string(fit), hit.to_owned()),
        ];
        for (what, rust, r) in exact {
            if rust != r {
                problems.push(format!("set {}: {what} {rust} vs R {r}", set + 1));
            }
        }
        let set = set + 1;
        scores.check(
            &format!("set {set}: ESP"),
            fit.esp,
            parse_r_number(esp)?,
            &mut problems,
        );
        scores.check(
            &format!("set {set}: fASP"),
            fit.fasp,
            parse_r_number(fasp)?,
            &mut problems,
        );
        scores.check(
            &format!("set {set}: fESP"),
            fit.fesp,
            parse_r_number(fesp)?,
            &mut problems,
        );
    }

    // The curve points, for a case with one parameter set: t,Lt,ct,rel_age
    if let [fit] = &fits[..] {
        let rows = read_column(&dir.join("Lt.csv"))?;
        if rows.len() != fit.lt.len() {
            return Err(format!("{} curve points, R {}", fit.lt.len(), rows.len()));
        }
        for (k, (p, row)) in fit.lt.iter().zip(&rows).enumerate() {
            let cells: Vec<&str> = row.split(',').collect();
            let [t, lt, ct, rel_age] = cells[..] else {
                return Err(format!("Lt.csv: '{row}'"));
            };
            if p.t != parse_r_number(t)? || (p.cohort + 1).to_string() != ct {
                problems.push(format!(
                    "Lt[{k}]: t {} ct {} vs R {t} {ct}",
                    p.t,
                    p.cohort + 1
                ));
            }
            curves.check(
                &format!("Lt[{k}]"),
                p.lt,
                parse_r_number(lt)?,
                &mut problems,
            );
            curves.check(
                &format!("rel.age[{k}]"),
                p.rel_age,
                parse_r_number(rel_age)?,
                &mut problems,
            );
        }
    }

    if problems.is_empty() {
        let points = if fits.len() == 1 {
            format!(
                ", Lt and rel.age {}/{} identical (max |diff| {:.1e})",
                curves.identical, curves.values, curves.max_abs
            )
        } else {
            String::new()
        };
        Ok(Checked {
            line: format!(
                "{} set(s): cells hit identical, ESP/fASP/fESP {}/{} identical (max |diff| {:.1e}){points}{warnings}",
                fits.len(),
                scores.identical,
                scores.values,
                scores.max_abs
            ),
            identical: scores.identical + curves.identical,
            values: scores.values + curves.values,
        })
    } else {
        problems.truncate(10);
        Err(problems.join("; "))
    }
}

// ---- lfqCreate ---------------------------------------------------------------------------

/// lfqCreate's arguments as R used them (`options.csv`, `name,value`).
fn read_create_options(dir: &Path) -> Result<CreateOptions, String> {
    let text = fs::read_to_string(dir.join("options.csv")).map_err(|e| e.to_string())?;
    let mut options = CreateOptions::default();
    for line in text.lines().skip(1) {
        let (name, value) = line
            .split_once(',')
            .ok_or_else(|| format!("options.csv: '{line}'"))?;
        match name {
            "bin_size" => options.bin_size = parse_r_number(value)?,
            "Lmin" => options.lmin = parse_r_number(value)?,
            "length_unit" => {
                options.length_unit = match value {
                    "cm" => LengthUnit::Cm,
                    "mm" => LengthUnit::Mm,
                    "m" => LengthUnit::M,
                    other => return Err(format!("options.csv: length_unit {other}")),
                }
            }
            "aggregate_dates" => options.aggregate_dates = value == "TRUE",
            "plus_group" if value == "FALSE" => options.plus_group = None,
            "plus_group" => options.plus_group = Some(parse_r_number(value)?),
            other => return Err(format!("options.csv: unknown argument {other}")),
        }
    }
    Ok(options)
}

fn check_lfqcreate(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let file = fs::File::open(dir.join("measurements.csv")).map_err(|e| e.to_string())?;
    let data = Measurements::from_csv_reader(file).map_err(|e| format!("measurements.csv: {e}"))?;
    let result = lfq_create(&data, &read_create_options(dir)?);

    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error).map(|mut c| {
            c.line.push_str(&warnings);
            c
        });
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;
    compare_lfq(&rust, dir, &warnings)
}

/// Compares length-frequency data with R's `catch.csv`: mid-lengths, dates and catch, `EXACT`.
fn compare_lfq(rust: &LfqData, dir: &Path, warnings: &str) -> Result<Checked, String> {
    let r = read_table(&dir.join("catch.csv"))?;
    if rust.dates() != r.dates.as_slice() {
        return Err(format!("dates {:?}, R {:?}", rust.dates(), r.dates));
    }
    if rust.catch().dim() != r.values.dim() {
        return Err(format!(
            "catch {:?}, R {:?}",
            rust.catch().dim(),
            r.values.dim()
        ));
    }
    let mut problems = Vec::new();
    for (i, (&a, &b)) in rust.mid_lengths().iter().zip(&r.mid_lengths).enumerate() {
        if !identical(a, b) {
            problems.push(format!("midLengths[{i}]: {a} vs R {b}"));
        }
    }
    for ((idx, &a), &b) in rust.catch().indexed_iter().zip(&r.values) {
        if !identical(a, b) {
            problems.push(format!("catch{idx:?}: {a} vs R {b}"));
        }
    }
    if problems.is_empty() {
        let values = r.mid_lengths.len() + r.values.len();
        Ok(Checked {
            line: format!(
                "{} x {}: midLengths, dates and catch identical ({values} values){warnings}",
                r.mid_lengths.len(),
                r.dates.len()
            ),
            identical: values,
            values,
        })
    } else {
        problems.truncate(10);
        Err(problems.join("; "))
    }
}

// ---- lfqModify ---------------------------------------------------------------------------

/// An option of `options.csv`, `NA` for none.
fn r_option<T>(
    value: &str,
    parse: impl FnOnce(&str) -> Result<T, String>,
) -> Result<Option<T>, String> {
    if value == "NA" {
        Ok(None)
    } else {
        parse(value).map(Some)
    }
}

/// lfqModify's arguments as R used them (`options.csv`, `name,value`; `years` repeats its
/// name, and is `NA` for none).
fn read_modify_options(dir: &Path) -> Result<ModifyOptions, String> {
    let text = fs::read_to_string(dir.join("options.csv")).map_err(|e| e.to_string())?;
    let date =
        |v: &str| NaiveDate::parse_from_str(v, "%Y-%m-%d").map_err(|e| format!("date '{v}': {e}"));
    let mut options = ModifyOptions::default();
    for line in text.lines().skip(1) {
        let (name, value) = line
            .split_once(',')
            .ok_or_else(|| format!("options.csv: '{line}'"))?;
        match name {
            "bin_size" => options.bin_size = r_option(value, parse_r_number)?,
            "Lmin" => options.lmin = r_option(value, parse_r_number)?,
            "Lmax" => options.lmax = r_option(value, parse_r_number)?,
            "minDate" => options.min_date = r_option(value, date)?,
            "maxDate" => options.max_date = r_option(value, date)?,
            "plus_group" if value == "FALSE" => options.plus_group = None,
            "plus_group" => options.plus_group = Some(parse_r_number(value)?),
            "aggregate" => {
                options.aggregate = match value {
                    "NA" => None,
                    "year" => Some(Aggregate::Year),
                    "quarter" => Some(Aggregate::Quarter),
                    "month" => Some(Aggregate::Month),
                    other => return Err(format!("options.csv: aggregate {other}")),
                }
            }
            // R skips years when years[1] is NA
            "years" if value == "NA" && options.years.is_empty() => {}
            "years" => options
                .years
                .push(value.parse().map_err(|e| format!("years '{value}': {e}"))?),
            other => return Err(format!("options.csv: unknown argument {other}")),
        }
    }
    Ok(options)
}

fn check_lfqmodify(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let input = fs::read_to_string(dir.join("input.csv")).map_err(|e| e.to_string())?;
    let lfq = LfqData::from_csv_str(&input).map_err(|e| format!("input.csv: {e}"))?;
    let result = lfq_modify(&lfq, &read_modify_options(dir)?);

    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error);
    }
    // R returned no samples or length classes, or a catch that fits neither the dates nor
    // the mid-lengths (TECHNICAL.md, "Input validation"); Rust rejects both.
    if let Ok(shape) = fs::read_to_string(dir.join("shape.txt")) {
        let shape = shape.trim();
        return match result {
            Err(e @ (Error::EmptySelection { .. } | Error::PlusGroupAcrossSamples { .. })) => Ok(
                Checked::error(format!("R returns {shape}; Rust stops: {e}")),
            ),
            Err(e) => Err(format!("R returns {shape}, Rust stops with '{e}'")),
            Ok(_) => Err(format!("R returns {shape}, Rust returns data")),
        };
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;
    compare_lfq(&rust, dir, &warnings)
}

// ---- VBGF, age at length -----------------------------------------------------------------

fn read_numbers(path: &Path) -> Result<Vec<f64>, String> {
    read_column(path)?
        .iter()
        .map(|v| parse_r_number(v))
        .collect()
}

fn check_ageatlength(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let par = read_vbgf_params(dir)?;
    let l = read_numbers(&dir.join("L.csv"))?;
    let result = age_at_length(&par, &l);

    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error);
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;
    let r_t = read_numbers(&dir.join("t.csv"))?;
    if rust.len() != r_t.len() {
        return Err(format!("{} ages, R {}", rust.len(), r_t.len()));
    }
    let mut problems = Vec::new();
    let mut count = CloseCount::default();
    for (i, (&a, &b)) in rust.iter().zip(&r_t).enumerate() {
        count.check(&format!("t[{i}] (L = {})", l[i]), a, b, &mut problems);
    }
    count.finish("t", &warnings, problems)
}

// ---- catchCurve ---------------------------------------------------------------------------

/// The `name,value` rows of a file R wrote.
fn read_name_values(path: &Path) -> Result<Vec<(String, String)>, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    text.lines()
        .skip(1)
        .map(|line| {
            line.split_once(',')
                .map(|(n, v)| (n.to_owned(), v.to_owned()))
                .ok_or_else(|| format!("{}: '{line}'", path.display()))
        })
        .collect()
}

/// R's point or column number (from 1) as Rust's index (from 0).
fn r_index(s: &str) -> Result<usize, String> {
    let v = parse_r_number(s)?;
    if v >= 1.0 && v == v.floor() && v < 1e9 {
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        Ok(v as usize - 1)
    } else {
        Err(format!("R's index {s} has no Rust counterpart"))
    }
}

/// The classes of a catchCurve case: mid-lengths (`midlengths.csv`), or ages (`ages.csv`),
/// numeric (column `age`) or as text (column `label`).
enum CatchCurveClasses {
    MidLengths(Vec<f64>),
    Ages(Vec<f64>),
    AgeLabels(Vec<String>),
}

/// How R holds the catch of a catchCurve case (catch.csv's header): a vector (`catch`), a
/// matrix (`catch1`, ...) or a data frame (`frame1`, ...).
#[derive(Clone, Copy, PartialEq)]
enum CatchKind {
    Vector,
    Matrix,
    Frame,
}

/// The inputs of a catchCurve case: the classes, the catch, how R holds it, the growth
/// parameters and the options.
type CatchCurveInputs = (
    CatchCurveClasses,
    Array2<f64>,
    CatchKind,
    CatchCurveGrowth,
    CatchCurveOptions,
);

/// The classes and catch of a case in catchCurve's files (`midlengths.csv` or `ages.csv`, and
/// `catch.csv`), which the `zbevertonholt` cases use too.
fn read_classes_catch(dir: &Path) -> Result<(CatchCurveClasses, Array2<f64>, CatchKind), String> {
    let ages = dir.join("ages.csv");
    let classes = if ages.is_file() {
        let text = fs::read_to_string(&ages).map_err(|e| e.to_string())?;
        let mut lines = text.lines();
        match lines.next() {
            Some("age") => CatchCurveClasses::Ages(read_numbers(&ages)?),
            Some("label") => CatchCurveClasses::AgeLabels(lines.map(str::to_owned).collect()),
            other => return Err(format!("ages.csv: header {other:?}")),
        }
    } else {
        CatchCurveClasses::MidLengths(read_numbers(&dir.join("midlengths.csv"))?)
    };
    let text = fs::read_to_string(dir.join("catch.csv")).map_err(|e| e.to_string())?;
    let mut lines = text.lines();
    let header = lines.next().ok_or("catch.csv: empty")?;
    let ncol = header.split(',').count();
    let values = lines
        .flat_map(|line| line.split(','))
        .map(parse_r_number)
        .collect::<Result<Vec<f64>, _>>()?;
    let catch = Array2::from_shape_vec((values.len() / ncol, ncol), values)
        .map_err(|e| format!("catch.csv: {e}"))?;
    let kind = if header == "catch" {
        CatchKind::Vector
    } else if header.starts_with("frame") {
        CatchKind::Frame
    } else {
        CatchKind::Matrix
    };
    Ok((classes, catch, kind))
}

fn read_catchcurve_inputs(dir: &Path) -> Result<CatchCurveInputs, String> {
    let (classes, catch, kind) = read_classes_catch(dir)?;
    let mut growth = CatchCurveGrowth::new(f64::NAN, f64::NAN);
    let mut m = None;
    for (name, value) in read_name_values(&dir.join("param.csv"))? {
        let v = parse_r_number(&value)?;
        match name.as_str() {
            "Linf" => growth.linf = v,
            "K" => growth.k = v,
            "t0" => growth.t0 = v,
            "C" => growth.c = v,
            "ts" => growth.ts = v,
            "M" => m = Some(v),
            other => return Err(format!("param.csv: unknown parameter {other}")),
        }
    }

    let mut options = CatchCurveOptions::new(RegressionPoints::Lines(Vec::new()));
    options.m = m;
    let (mut reg_int, mut reg_num, mut auto) = (Vec::new(), 1, false);
    for (name, value) in read_name_values(&dir.join("options.csv"))? {
        match name.as_str() {
            "catch_columns" if value == "NA" => options.catch_columns = None,
            "catch_columns" => {
                options.catch_columns = Some(
                    value
                        .split(' ')
                        .map(r_index)
                        .collect::<Result<Vec<usize>, _>>()?,
                );
            }
            "cumulative" => options.cumulative = value == "TRUE",
            "calc_ogive" => options.calc_ogive = value == "TRUE",
            "reg_int" if value.is_empty() => {}
            "reg_int" => {
                for pair in value.split(';') {
                    let p: Vec<usize> = pair.split(' ').map(r_index).collect::<Result<_, _>>()?;
                    let [a, b] = p[..] else {
                        return Err(format!("reg_int '{pair}' is not a pair"));
                    };
                    reg_int.push((a, b));
                }
            }
            "reg_num" => reg_num = r_index(&value)? + 1,
            "auto" => auto = value == "TRUE",
            "binSize" => options.bin_size = Some(parse_r_number(&value)?),
            other => return Err(format!("options.csv: unknown argument {other}")),
        }
    }
    // Rust has one line per pair, or one for auto: R's reg_num must agree.
    options.points = if auto {
        if !reg_int.is_empty() || reg_num != 1 {
            return Err("auto with reg_int or reg_num has no Rust counterpart".into());
        }
        RegressionPoints::Auto
    } else {
        if reg_int.len() != reg_num {
            return Err(format!(
                "{} lines in reg_int but reg_num {reg_num}: no Rust counterpart",
                reg_int.len()
            ));
        }
        RegressionPoints::Lines(reg_int)
    };
    Ok((classes, catch, kind, growth, options))
}

fn read_rows(path: &Path) -> Result<Vec<Vec<String>>, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(text
        .lines()
        .skip(1)
        .map(|l| l.split(',').map(str::to_owned).collect())
        .collect())
}

fn compare_catchcurve(rust: &CatchCurve, dir: &Path) -> Result<CloseCount, Vec<String>> {
    let mut problems = Vec::new();
    let mut count = CloseCount::default();
    let num = |s: &str, problems: &mut Vec<String>| {
        parse_r_number(s).unwrap_or_else(|e| {
            problems.push(e);
            f64::NAN
        })
    };
    let rows = |file: &str, problems: &mut Vec<String>| {
        read_rows(&dir.join(file)).unwrap_or_else(|e| {
            problems.push(e);
            Vec::new()
        })
    };

    // rebinned.csv, with binSize: the re-binned mid-lengths and catch
    let rebinned = dir.join("rebinned.csv");
    match (&rust.rebinned, rebinned.is_file()) {
        (Some(rb), true) => {
            let r_rows = rows("rebinned.csv", &mut problems);
            if r_rows.len() == rb.mid_lengths.len()
                && r_rows.iter().all(|r| r.len() == rb.catch.ncols() + 1)
            {
                for (i, r) in r_rows.iter().enumerate() {
                    let ml = num(&r[0], &mut problems);
                    count.check(
                        &format!("midLengths[{i}]"),
                        rb.mid_lengths[i],
                        ml,
                        &mut problems,
                    );
                    for (j, v) in r[1..].iter().enumerate() {
                        let v = num(v, &mut problems);
                        count.check(
                            &format!("catch[{i}, {j}]"),
                            rb.catch[[i, j]],
                            v,
                            &mut problems,
                        );
                    }
                }
            } else {
                problems.push(format!(
                    "{} re-binned classes of {} columns, R {} rows",
                    rb.mid_lengths.len(),
                    rb.catch.ncols(),
                    r_rows.len()
                ));
            }
        }
        (None, false) => {}
        (Some(_), false) => problems.push("Rust re-bins, R does not".into()),
        (None, true) => problems.push("R re-bins, Rust does not".into()),
    }

    let points = rows("points.csv", &mut problems);
    if points.len() == rust.x.len() {
        for (i, p) in points.iter().enumerate() {
            let (x, y) = (num(&p[0], &mut problems), num(&p[1], &mut problems));
            count.check(&format!("x[{i}]"), rust.x[i], x, &mut problems);
            count.check(&format!("y[{i}]"), rust.y[i], y, &mut problems);
        }
    } else {
        problems.push(format!("{} points, R {}", rust.x.len(), points.len()));
    }

    let lines = rows("lines.csv", &mut problems);
    if lines.len() == rust.lines.len() {
        for (i, (r, line)) in lines.iter().zip(&rust.lines).enumerate() {
            // from, to and df: EXACT
            let from = line.points.first().map(|p| (p + 1).to_string());
            let to = line.points.get(1).map(|p| (p + 1).to_string());
            if from.as_deref() != Some(r[0].as_str()) || to.as_deref() != Some(r[1].as_str()) {
                problems.push(format!(
                    "line {i}: points {:?}, R {}-{}",
                    line.points, r[0], r[1]
                ));
            }
            if line.fit.df_residual.to_string() != r[6] {
                problems.push(format!("line {i}: df {}, R {}", line.fit.df_residual, r[6]));
            }
            let values = [
                ("intercept", line.intercept, &r[2]),
                ("slope", line.slope, &r[3]),
                ("se_slope", line.se_slope, &r[4]),
                ("r_squared", line.fit.r_squared, &r[5]),
                ("Z", line.z, &r[7]),
                ("se", line.se, &r[8]),
                ("ci_low", line.conf_int[0], &r[9]),
                ("ci_high", line.conf_int[1], &r[10]),
                ("FM", line.fm.unwrap_or(f64::NAN), &r[11]),
            ];
            for (what, a, b) in values {
                let b = num(b, &mut problems);
                count.check(&format!("line {i} {what}"), a, b, &mut problems);
            }
        }
    } else {
        problems.push(format!("{} lines, R {}", rust.lines.len(), lines.len()));
    }

    let ogive_file = dir.join("ogive.csv");
    match (&rust.ogive, ogive_file.is_file()) {
        (None, false) => {}
        (Some(o), true) => {
            let r = rows("ogive.csv", &mut problems);
            let mut rust_values = vec![
                ("intercept", o.intercept),
                ("T1", o.t1),
                ("T2", o.t2),
                ("t50", o.t50),
                ("t75", o.t75),
                ("t95", o.t95),
            ];
            // age data has no L50, L75 or L95, and R's result no element of that name
            for (name, value) in [("L50", o.l50), ("L75", o.l75), ("L95", o.l95)] {
                if let Some(v) = value {
                    rust_values.push((name, v));
                }
            }
            if r.len() == rust_values.len() {
                for ((name, a), row) in rust_values.iter().zip(&r) {
                    if row[0] != *name {
                        problems.push(format!("ogive.csv: {} for {name}", row[0]));
                    }
                    // R's names for its values (T1 and T2 are not in its result)
                    if !matches!(*name, "T1" | "T2") && row.get(2).map(String::as_str) != Some(name)
                    {
                        problems.push(format!("ogive.csv: R names {name} {:?}", row.get(2)));
                    }
                    let b = num(&row[1], &mut problems);
                    count.check(name, *a, b, &mut problems);
                }
            } else {
                problems.push(format!("ogive.csv: {} rows", r.len()));
            }
            let sobs = rows("sobs.csv", &mut problems);
            if sobs.len() == o.sobs.len() {
                for (i, row) in sobs.iter().enumerate() {
                    let (s, l) = (num(&row[0], &mut problems), num(&row[1], &mut problems));
                    count.check(&format!("Sobs[{i}]"), o.sobs[i], s, &mut problems);
                    count.check(&format!("ln_1_S_1[{i}]"), o.ln_1_s_1[i], l, &mut problems);
                }
            } else {
                problems.push(format!("{} Sobs, R {}", o.sobs.len(), sobs.len()));
            }
            // R's warning that the ogive could not be estimated, and Rust's
            let r_warns = fs::read_to_string(dir.join("warnings.txt"))
                .is_ok_and(|w| w.contains(OGIVE_NOT_ESTIMATED));
            if o.warning().is_some() != r_warns {
                problems.push(format!(
                    "ogive warning: Rust {}, R {r_warns}",
                    o.warning().is_some()
                ));
            }
            let sest = rows("sest.csv", &mut problems);
            if sest.len() == o.sest.len() {
                for (i, row) in sest.iter().enumerate() {
                    let s = num(&row[0], &mut problems);
                    count.check(&format!("Sest[{i}]"), o.sest[i], s, &mut problems);
                }
            } else {
                problems.push(format!("{} Sest, R {}", o.sest.len(), sest.len()));
            }
        }
        (rust_ogive, _) => problems.push(format!(
            "selection ogive: Rust {}, R {}",
            rust_ogive.is_some(),
            ogive_file.is_file()
        )),
    }
    if problems.is_empty() {
        Ok(count)
    } else {
        Err(problems)
    }
}

fn check_catchcurve(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let (classes, catch, kind, growth, options) = read_catchcurve_inputs(dir)?;
    let catch = match kind {
        CatchKind::Vector => Catch::Vector(catch.as_slice().ok_or("catch.csv: not contiguous")?),
        CatchKind::Matrix => Catch::Matrix(catch.view()),
        CatchKind::Frame => Catch::Frame(catch.view()),
    };
    let result = match &classes {
        CatchCurveClasses::MidLengths(mid_lengths) => {
            catch_curve(mid_lengths, catch, &growth, &options)
        }
        CatchCurveClasses::Ages(ages) => {
            catch_curve_age(AgeClasses::Numeric(ages), catch, &options)
        }
        CatchCurveClasses::AgeLabels(labels) => {
            let labels: Vec<&str> = labels.iter().map(String::as_str).collect();
            catch_curve_age(AgeClasses::Labels(&labels), catch, &options)
        }
    };

    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error).map(|mut c| {
            c.line.push_str(&warnings);
            c
        });
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;
    let count = compare_catchcurve(&rust, dir).map_err(|mut p| {
        p.truncate(10);
        p.join("; ")
    })?;
    let z: Vec<String> = rust.lines.iter().map(|l| format!("{:.6}", l.z)).collect();
    count.finish(&format!("Z {}:", z.join(" ")), &warnings, Vec::new())
}

// ---- pt, qt and pbeta ---------------------------------------------------------------------

fn check_tdist(case: &Case, dir: &Path) -> Result<Checked, String> {
    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return Err(format!(
            "R stops ({r_error}); no case of this family should"
        ));
    }
    let lower_tail = case.get("lower_tail") == "TRUE";
    let log_p = case.get("log_p") == "TRUE";
    let fun = case.get("fun");
    let mut problems = Vec::new();
    let mut count = CloseCount::default();
    let mut max_ulps = 0;
    for row in read_rows(&dir.join("values.csv"))? {
        let [x, a, b, value] = row.as_slice() else {
            return Err(format!("values.csv: row {row:?}"));
        };
        let (x, a, b, r) = (
            parse_r_number(x)?,
            parse_r_number(a)?,
            parse_r_number(b)?,
            parse_r_number(value)?,
        );
        let rust = match fun {
            "pt" => pt(x, a, lower_tail, log_p),
            "qt" => qt(x, a, lower_tail, log_p),
            "pbeta" => pbeta(x, a, b, lower_tail, log_p),
            _ => return Err(format!("unknown function {fun}")),
        };
        max_ulps = max_ulps.max(ulps(rust, r));
        count.check(&format!("{fun}({x}, {a}, {b})"), rust, r, &mut problems);
    }
    count.finish(&format!("{fun}, max {max_ulps} ulp:"), &warnings, problems)
}

// ---- the tests ---------------------------------------------------------------------------

/// Runs every family; the summary of each, and the names of the cases that differ from R.
fn check_family(family: &Family) -> (String, Vec<String>) {
    let cases = cases(family.name);
    let mut lines = Vec::new();
    let mut failures = Vec::new();
    let (mut identical, mut values) = (0, 0);
    let mut skipped = 0;
    for case in &cases {
        if !full_parity() && SLOW_CASES.contains(&case.name.as_str()) {
            skipped += 1;
            lines.push(format!(
                "  {:<26} skip  a slow case: PARROTFISH_FULL_PARITY=1 runs it",
                case.name
            ));
            continue;
        }
        let dir = reference_dir()
            .join("output")
            .join(family.name)
            .join(&case.name);
        let result = if dir.is_dir() {
            (family.check)(case, &dir)
        } else {
            Err(format!(
                "no R output; run reference/run_r_reference.sh {}",
                case.name
            ))
        };
        match result {
            Ok(checked) => {
                identical += checked.identical;
                values += checked.values;
                lines.push(format!("  {:<26} ok    {}", case.name, checked.line));
            }
            Err(e) => {
                lines.push(format!("  {:<26} FAIL  {e}", case.name));
                failures.push(case.name.clone());
            }
        }
    }
    let run = cases.len() - skipped;
    let skipped = if skipped > 0 {
        format!(", {skipped} skipped")
    } else {
        String::new()
    };
    let mut summary = format!(
        "{}: {}/{run} reference cases match R, {} failing{skipped}; {identical}/{values} values bit-identical\n",
        family.r_function,
        run - failures.len(),
        failures.len()
    );
    for line in &lines {
        writeln!(summary, "{line}").unwrap();
    }
    (summary, failures)
}

#[test]
fn port_matches_tropfishr() {
    let provenance = fs::read_to_string(reference_dir().join("output/provenance.txt"))
        .unwrap_or_else(|_| "no reference/output/provenance.txt".into());
    let now = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or_default();
    let now = chrono::DateTime::from_timestamp(i64::try_from(now).unwrap_or_default(), 0)
        .map(|t| t.to_rfc3339())
        .unwrap_or_default();
    let mut summary = String::new();
    writeln!(
        summary,
        "# R parity summary (crates/parrotfish-core/tests/parity.rs), written {now}"
    )
    .unwrap();
    for line in provenance.lines() {
        writeln!(summary, "# R reference: {line}").unwrap();
    }
    // C's maths functions (exp, log, sin, cos, tan, pow, log10, log2, log1p and expm1) are
    // glibc's on every platform: the system's on x86_64 Linux with FMA and AVX2, the port
    // (parrotfish_core's glibc module) elsewhere.
    let target_env = if cfg!(target_env = "gnu") {
        "-gnu"
    } else if cfg!(target_env = "musl") {
        "-musl"
    } else if cfg!(target_env = "msvc") {
        "-msvc"
    } else {
        ""
    };
    #[cfg(all(target_arch = "x86_64", target_os = "linux", target_env = "gnu"))]
    let system =
        std::arch::is_x86_feature_detected!("fma") && std::arch::is_x86_feature_detected!("avx2");
    #[cfg(not(all(target_arch = "x86_64", target_os = "linux", target_env = "gnu")))]
    let system = false;
    writeln!(
        summary,
        "# Rust: {}-{}{target_env} (C's maths functions: {})",
        std::env::consts::ARCH,
        std::env::consts::OS,
        if system {
            "the system's glibc"
        } else {
            "glibc 2.39's, ported"
        },
    )
    .unwrap();
    writeln!(
        summary,
        "# CLOSE: |rust - r| <= {CLOSE_REL:e} |r| + {CLOSE_ABS:e}"
    )
    .unwrap();

    let mut failures = Vec::new();
    for family in &FAMILIES {
        let (family_summary, family_failures) = check_family(family);
        write!(summary, "\n{family_summary}").unwrap();
        failures.extend(family_failures);
    }
    print!("{summary}");
    fs::write(repo_root().join(".parity-summary.txt"), &summary).unwrap();

    assert!(
        failures.is_empty(),
        "cases differing from R: {failures:?}\n{summary}"
    );
}

#[test]
fn reference_outputs_come_from_the_pinned_commit() {
    let pinned = fs::read_to_string(reference_dir().join("TROPFISHR_COMMIT")).unwrap();
    let provenance = fs::read_to_string(reference_dir().join("output/provenance.txt")).unwrap();
    assert!(
        provenance.contains(&format!("at commit {}", pinned.trim())),
        "reference/output was made with another TropFishR commit; rerun reference/run_r_reference.sh\n{provenance}"
    );
}

#[test]
fn every_cases_file_has_a_family_and_case_names_are_unique() {
    let families: Vec<&str> = FAMILIES.iter().map(|f| f.name).collect();
    for entry in fs::read_dir(reference_dir().join("cases")).unwrap() {
        let file = entry.unwrap().file_name().into_string().unwrap();
        let family = file.strip_suffix(".csv").unwrap_or(&file);
        assert!(
            families.contains(&family),
            "reference/cases/{file} has no comparison in parity.rs (FAMILIES)"
        );
    }
    let mut seen = HashMap::new();
    for family in &FAMILIES {
        for case in cases(family.name) {
            if let Some(other) = seen.insert(case.name.clone(), family.name) {
                panic!(
                    "case {} is in both cases/{other}.csv and cases/{}.csv",
                    case.name, family.name
                );
            }
        }
    }
    for name in SLOW_CASES {
        assert!(
            seen.contains_key(name),
            "SLOW_CASES names {name}, not a case"
        );
    }
}

#[test]
fn every_reference_output_has_a_case() {
    for entry in fs::read_dir(reference_dir().join("output")).unwrap() {
        let entry = entry.unwrap();
        if !entry.file_type().unwrap().is_dir() {
            continue; // provenance.txt, r-package-versions.csv
        }
        let family = entry.file_name().into_string().unwrap();
        assert!(
            FAMILIES.iter().any(|f| f.name == family),
            "reference/output/{family} is not a family of cases; delete it"
        );
        let names: Vec<String> = cases(&family).into_iter().map(|c| c.name).collect();
        for case in fs::read_dir(entry.path()).unwrap() {
            let name = case.unwrap().file_name().into_string().unwrap();
            assert!(
                names.contains(&name),
                "reference/output/{family}/{name} is not in cases/{family}.csv; delete it"
            );
        }
    }
}
