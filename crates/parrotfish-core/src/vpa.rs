//! Virtual population analysis: TropFishR's `VPA` (`R/VPA.R` at the pinned commit), with its
//! helpers `checkTerminal` and `lwUnitA` (same file).
//!
//! From the catch of one year (a pseudo cohort) or of a cohort followed through the years (the
//! "real" cohort on the diagonal of a catch matrix), and the natural mortality `M`, `VPA`
//! reconstructs the numbers of fish that entered each age or length class (the survivors,
//! `survivors_L1`) and the fishing mortality of each class (`FM_calc`), from the oldest or
//! largest class down, starting from the terminal fishing mortality (`terminalF`) or
//! exploitation rate (`terminalE`).
//!
//! - [`vpa_age`]: age composition data (`param$age`, `R/VPA.R` lines 312-505). The
//!   cohort analysis (`analysis_type = "CA"`) is Pope's: the catch taken in the middle of the
//!   year. The VPA (`"VPA"`) solves the catch equation for F in each age, with R's
//!   `optimise()` ([`crate::roptim::optimize`]; `algorithm = "new"`) or Sparre and Venema's
//!   trial and error (`"old"`).
//! - [`vpa_length`]: length-frequency data (`param$midLengths`, lines 510-742): Jones'
//!   length-based cohort analysis, or the length-based VPA, with the time each class takes to
//!   grow through it from the VBGF (`dt`), and the mean body weight, biomass and yield of each
//!   class.
//!
//! - [`lfq_raise`]: `lfqRaise` (`R/lfqRaise.R`), which raises the sampled numbers of fish to
//!   the landings; `vpa_length` calls it for [`VpaOptions::landings`] (lines 249-265), and
//!   sums the raised catch per year.
//!
//! - [`vpa_boot`]: `VPA(boot = )`, the internal `VPA_boot` (`R/VPA_boot.R`): the length-based
//!   VPA of every resample of a bootstrapped assessment, with the summaries of the stock's
//!   numbers and biomass.
//!
//! Not ported: the plot. The R behaviours reproduced on purpose are listed in TECHNICAL.md,
//! "VPA", "lfqRaise" and "VPA with boot".
//!
//! `exp` and `log` go through C's (`rnum::c_exp`, `rnum::c_log`: glibc's, as on R's reference
//! platform), which R's byte code calls for a length-1 argument and `log()` for a vector; `^`
//! goes through `rnum::pow`. R's indexing is kept where it matters: a loop `(n - 1):1` with
//! `n = 1` runs over `0:1`, where index 0 reads and writes nothing, and an index past the end
//! reads NA.

use std::fmt;
use std::str::FromStr;

use chrono::NaiveDate;
use ndarray::ArrayView2;

use crate::error::{Error, Result};
use crate::mortality::{AgeClasses, Catch};
use crate::roptim::{DEFAULT_TOL, optimize};
use crate::{rformat, rnum};

mod boot;
mod raise;
pub use boot::{
    VpaBoot, VpaBootLandings, VpaBootOptions, VpaBootResample, VpaFmVec, VpaSkipReason, vpa_boot,
};
pub use raise::{PerGroup, RaiseBy, RaiseOptions, Raised, RaisedCatch, Raising, lfq_raise};

/// `analysis_type`: how the fishing mortality of each class is found.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum AnalysisType {
    /// `"VPA"` (R's default): the catch equation solved for F in each class.
    #[default]
    Vpa,
    /// `"CA"`: Pope's cohort analysis (age data) or Jones' length-based cohort analysis.
    Ca,
}

/// `algorithm`: how the VPA solves the catch equation for F. The cohort analysis uses neither.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Algorithm {
    /// `"new"` (R's default): `optimise()` of the squared difference on `c(0, 100)`.
    #[default]
    New,
    /// `"old"`: Sparre and Venema's trial and error, in steps of 0.1 down to 1e-7, from 0 up to
    /// at most 10.
    Old,
}

/// `LW_unit`: the unit of the weight in the length-weight relationship `W = a L^b`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum LwUnit {
    /// `"kg"` (R's default).
    #[default]
    Kg,
    /// `"g"`: `lwUnitA` divides `a` by 1000.
    G,
}

impl LwUnit {
    /// The unit's R name (`"kg"`, `"g"`).
    pub fn r_name(self) -> &'static str {
        match self {
            Self::Kg => "kg",
            Self::G => "g",
        }
    }
}

impl fmt::Display for LwUnit {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.r_name())
    }
}

impl FromStr for LwUnit {
    type Err = Error;

    /// The unit of an R name. Any other fails as R's `match.arg(LW_unit, c("kg", "g"))` stops
    /// in `lwUnitA` ([`Error::UnknownLwUnit`]); R's partial matching (`"k"`) is not reproduced.
    fn from_str(name: &str) -> Result<Self> {
        match name {
            "kg" => Ok(Self::Kg),
            "g" => Ok(Self::G),
            _ => Err(Error::UnknownLwUnit(name.to_owned())),
        }
    }
}

/// The parameters `VPA` reads from the data (`R/VPA.R`, lines 278-300): from `param$par` if
/// the data has it, else from `param`; `M`, `a` and `b` from `param` when `par` lacks them
/// (`Linf` and `K` are not).
///
/// R's `$` matches names partially: without an `a`, `param$a` is `param$age` (or
/// `param$par$agemax`), which R takes as `a`. Rust has no such lookup: the caller passes the
/// values, and `Some(f64::NAN)` stands for an `a` (or `b`) that R finds but is not a number.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct VpaParams {
    /// `M`: one natural mortality, or one per class. Empty for R's `NULL` (VPA stops).
    pub m: Vec<f64>,
    /// `a`, in kg (or g with [`LwUnit::G`]). `None` for R's `NULL` (VPA stops, for age data
    /// too).
    pub a: Option<f64>,
    /// `b`. `None` for R's `NULL` (VPA stops).
    pub b: Option<f64>,
    /// `Linf`, for length data. `None` for R's `NULL`, which stops the length-based VPA.
    pub linf: Option<f64>,
    /// `K`, for length data. `None` is rejected by Rust (R computes NA from an empty `K`).
    pub k: Option<f64>,
}

/// `VPA`'s other arguments, with R's defaults ([`Default`]).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct VpaOptions {
    /// `catch_columns`, 0-based: the columns of the catch matrix to use (several are summed
    /// with `rowSums(na.rm = TRUE)`). `None` (or empty) for R's `NA`: a catch vector, or for age
    /// data the real cohort on the catch matrix's diagonal.
    pub catch_columns: Option<Vec<usize>>,
    /// `catch_unit`, as R spells it: `None` for R's `NA` (numbers), `"'000"`, `"1000"` or
    /// `"1e3"` (thousands), `"'000000"`, `"1000000"`, `"1e6"` or `"'000.000"` (millions), and
    /// for length data the catch in weight per length class, `"kg"` (and R's other spellings)
    /// or `"tons"` (`"t"`, `"tonnes"`, ...). Any other text stops, as in R.
    pub catch_unit: Option<String>,
    /// `catch_corFac`: a raising factor for the catch. `None` or NaN for R's `NA` (none).
    pub catch_cor_fac: Option<f64>,
    /// `terminalF`. `None` or NaN for R's `NA`.
    pub terminal_f: Option<f64>,
    /// `terminalE`. `None` or NaN for R's `NA`. Ignored, with R's warning, when `terminal_f` is
    /// given.
    pub terminal_e: Option<f64>,
    /// `analysis_type`.
    pub analysis_type: AnalysisType,
    /// `algorithm`.
    pub algorithm: Algorithm,
    /// `plus_group`: the last class is a plus group. R's default is `TRUE`.
    pub plus_group: bool,
    /// `LW_unit`.
    pub lw_unit: LwUnit,
    /// `landings`, `sampleWeight` and `raiseBy`: the sampled numbers of fish raised to the
    /// landings with `lfqRaise` before the length-based VPA. `None` for R's `NULL`.
    pub landings: Option<VpaLandings>,
}

/// `VPA`'s `landings`, `sampleWeight` and `raiseBy` (`R/VPA.R`, lines 249-265), and the dates
/// they need.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct VpaLandings {
    /// `landings`: the total landings in kg, one value per sample or year.
    pub landings: PerGroup,
    /// `sampleWeight`: the measured weight of the samples in kg. `None` (R's `NULL`) estimates
    /// it from `a` and `b`.
    pub sample_weight: Option<PerGroup>,
    /// `raiseBy`.
    pub raise_by: RaiseBy,
    /// `param$dates`, the sampling dates of the catch's columns (`None` for R's `NULL`; any
    /// length): they name the samples, give the years of [`RaiseBy::Year`], and with one date
    /// per column of a catch matrix the raised catch is summed per year.
    pub dates: Option<Vec<NaiveDate>>,
}

impl VpaOptions {
    /// R's defaults (`analysis_type = "VPA"`, `algorithm = "new"`, `plus_group = TRUE`,
    /// `LW_unit = "kg"`, no catch columns, unit, raising factor or terminal value) with the
    /// terminal exploitation rate `terminalE`.
    pub fn with_terminal_e(terminal_e: f64) -> Self {
        Self {
            terminal_e: Some(terminal_e),
            plus_group: true,
            ..Self::default()
        }
    }

    /// R's defaults with the terminal fishing mortality `terminalF`.
    pub fn with_terminal_f(terminal_f: f64) -> Self {
        Self {
            terminal_f: Some(terminal_f),
            plus_group: true,
            ..Self::default()
        }
    }
}

/// A warning R gives while `VPA` runs (`warning()`), in R's order.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VpaWarning {
    /// `checkTerminal`: both `terminalF` and `terminalE` were given.
    BothTerminal,
    /// Age data: the real cohort on the catch matrix's diagonal has another length than the
    /// ages, which are cut to it.
    CohortLength,
    /// No `catch_unit`: the catch is taken as numbers.
    CatchUnitMissing,
    /// R's `log()` of a negative number (a length class above `Linf`).
    NaNsProduced,
    /// No catch: R's `max()` of nothing, in `lastLengthClass` (which stops the VPA, not Jones'
    /// cohort analysis).
    MaxOfNothing,
    /// R's `optimize()` replaced a NaN value of the function by the largest double.
    OptimizeNaN,
    /// R's `optimize()` replaced an infinite value of the function by the largest double.
    OptimizeInf,
}

impl VpaWarning {
    /// R's message.
    pub fn message(self) -> &'static str {
        match self {
            Self::BothTerminal => {
                "Both terminalF and terminalE are provided; terminalE is ignored."
            }
            Self::CohortLength => {
                "Age/length classes and the real cohort in the catch matrix do not have the same length. The missing age/length classes will be omitted."
            }
            Self::CatchUnitMissing => {
                "You did not specify catch_unit. The Method assumes that catch is provided in numbers!"
            }
            Self::NaNsProduced => "NaNs produced",
            Self::MaxOfNothing => "no non-missing arguments to max; returning -Inf",
            Self::OptimizeNaN => "NA/NaN replaced by maximum positive value",
            Self::OptimizeInf => "Inf replaced by maximum positive value",
        }
    }
}

/// A note R prints while `VPA` runs (`writeLines`), in R's order.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VpaMessage {
    /// More than one `M`, but not one per class: the first is used.
    MLengthMismatch,
    /// Age data: a catch matrix without `catch_columns`, so the real cohort is followed.
    RealCohort,
    /// Length data: the upper limit of the last class is above `Linf`.
    UpperAboveLinf,
}

impl VpaMessage {
    /// What R prints (two lines for two of them).
    pub fn text(self) -> &'static str {
        match self {
            Self::MLengthMismatch => {
                "The number of natural mortality values does not correspond to the number of length classes. \nOnly the first value will be used."
            }
            Self::RealCohort => {
                "A catch matrix was provided: The VPA/CA will follow the 'real' cohort, assuming yearly intervals in the catch matrix. If you want to perform the VPA/CA with a pseudo cohort please use the argument 'catch_columns' specifying which column(s) of the catch matrix to use."
            }
            Self::UpperAboveLinf => {
                "Upper limit of last length class is larger than Linf, \nconsider creating lower plus group or set the argument plus_group = TRUE."
            }
        }
    }
}

/// `VPA`'s result: the outputs it adds to the input (R's names in the field docs), one value
/// per class. R's `plot_mat` is `survivors_l2`, `nat_loss`, `catch_numbers`, `fm_calc` and, for
/// length data, `mean_body_weight` and `mean_biomass_ton`, as rows.
#[derive(Debug, Clone, PartialEq)]
pub struct Vpa {
    /// `classes.num`: the ages or mid-lengths as numbers (the text up to a `+`).
    pub classes_num: Vec<f64>,
    /// `catch.cohort` (age data only): the catch used, before `catch_corFac` and `catch_unit`.
    pub catch_cohort: Option<Vec<f64>>,
    /// `catch_numbers` (for age data, `plot_mat`'s `catch` row): the catch in numbers.
    pub catch_numbers: Vec<f64>,
    /// `FM_calc`: the fishing mortality.
    pub fm_calc: Vec<f64>,
    /// `Z`: `M + FM_calc`.
    pub z: Vec<f64>,
    /// `survivors_L1`: the numbers entering each class.
    pub survivors_l1: Vec<f64>,
    /// `survivors_L2`: the numbers leaving each class (0 for the last).
    pub survivors_l2: Vec<f64>,
    /// `annualMeanNr`: the mean number in each class over the year.
    pub annual_mean_nr: Vec<f64>,
    /// `natLoss`: the numbers dying of natural causes.
    pub nat_loss: Vec<f64>,
    /// `meanBodyWeight` (length data only), in kg.
    pub mean_body_weight: Option<Vec<f64>>,
    /// `meanBiomassTon` (length data only).
    pub mean_biomass_ton: Option<Vec<f64>>,
    /// `yieldTon` (length data only).
    pub yield_ton: Option<Vec<f64>>,
    /// `raising` (with [`VpaOptions::landings`] only): `lfqRaise`'s table of the landings,
    /// sample weights and raising factors.
    pub raising: Option<Raising>,
    /// R's warnings, in order.
    pub warnings: Vec<VpaWarning>,
    /// What R prints, in order.
    pub messages: Vec<VpaMessage>,
}

/// `VPA(param, ...)` for age composition data (`param$age`; `R/VPA.R`, lines 241-306 and
/// 312-505): the age-based VPA or Pope's cohort analysis.
///
/// The catch is a vector (one catch per age), a column or the sum of columns of a catch
/// matrix ([`VpaOptions::catch_columns`]), or, for a matrix without `catch_columns`, the real
/// cohort on its diagonal: then the ages (and `M`) are cut to the cohort, with R's warning,
/// after the terminal values are taken from the last `M` of all the ages.
///
/// Fails as R stops, in R's order: `checkTerminal` (neither terminal value, `terminalF <= 0`,
/// `terminalE` outside `(0, 1)`, a terminal value not finite), `landings`
/// ([`Error::VpaLandingsForAges`]: R raises length data only), `catch_columns` for a catch
/// vector or beyond the matrix, no `a` or `b`, no `M`, a catch vector of another length than
/// the ages, a real cohort longer than the ages, a catch in weight or an unknown
/// `catch_unit`, no catch ([`Error::VpaNoCatch`]), a single age for the VPA
/// ([`Error::VpaOneClass`]), and a missing value in the old algorithm's test. Rust also
/// rejects empty ages and an empty age label.
pub fn vpa_age(
    ages: AgeClasses<'_>,
    catch: Catch<'_>,
    params: &VpaParams,
    options: &VpaOptions,
) -> Result<Vpa> {
    let mut warnings = Vec::new();
    let mut messages = Vec::new();
    // term <- checkTerminal(terminalF, terminalE)
    let terminal = check_terminal(options.terminal_f, options.terminal_e, &mut warnings)?;
    // param <- lwUnitA(param, LW_unit): a is not used for age data
    if options.landings.is_some() {
        return Err(Error::VpaLandingsForAges);
    }
    let selected = select_catch(catch, options)?;
    let m = check_params(params)?;

    // classes <- as.character(res$age); classes.num <- as.numeric(do.call(rbind,
    // strsplit(classes, split = "\\+"))[, 1])
    let mut classes_num = age_classes_num(ages)?;
    let n = classes_num.len();
    if n == 0 {
        return Err(Error::EmptyData {
            n_lengths: 0,
            n_samples: n_samples(catch),
        });
    }
    match &selected {
        // if(length(classes) != length(diag(as.matrix(catch)))) warning(...)
        Selected::Matrix(mat) => {
            if n != mat.nrows().min(mat.ncols()) {
                warnings.push(VpaWarning::CohortLength);
            }
        }
        // if(length(classes) != length(catch)) stop(...)
        Selected::Vector(v) => {
            if n != v.len() {
                return Err(Error::CatchLengthMismatch {
                    classes: n,
                    catch: v.len(),
                });
            }
        }
    }
    let mut m_vec = m_vec(m, n, &mut messages);
    // terminalE or terminalF from the last M of every age, before the cut to the cohort
    let (terminal_f, terminal_e, terminal_z) = terminal.complete(m_vec[n - 1]);

    let catch_cohort = match selected {
        Selected::Matrix(mat) => {
            messages.push(VpaMessage::RealCohort);
            // real.cohort <- diag(as.matrix(catch)); catch.cohort <- c(real.cohort,
            // rep(NA, length(classes.num) - length(real.cohort))): rep() stops for a negative
            // count
            let real: Vec<f64> = mat.diag().to_vec();
            if real.len() > n {
                return Err(Error::CohortLongerThanAges {
                    cohort: real.len(),
                    ages: n,
                });
            }
            // classes.num <- classes.num[1:length(catch.cohort)]; M_vec <- M_vec[1:...]: 1:0
            // is c(1, 0), so an empty cohort keeps one age (and then stops for no catch)
            let keep = real.len().max(1);
            classes_num.truncate(keep);
            m_vec.truncate(keep);
            real
        }
        Selected::Vector(v) => v,
    };

    // if(!is.na(catch_corFac)) catch_cor <- catch.cohort * catch_corFac
    let catch_cor = correct_catch(&catch_cohort, options.catch_cor_fac);
    // translate catch into individuals
    let catch_numbers = match unit(options.catch_unit.as_deref()) {
        Some(CatchUnit::Tonnes | CatchUnit::Kilograms) => {
            return Err(Error::VpaCatchInWeightForAges);
        }
        Some(CatchUnit::Thousands) => catch_cor.iter().map(|c| c * 1000.0).collect(),
        Some(CatchUnit::Millions) => catch_cor.iter().map(|c| c * 1_000_000.0).collect(),
        Some(CatchUnit::Unknown(unit)) => {
            return Err(Error::UnknownCatchUnit {
                unit: unit.to_owned(),
                ages: true,
            });
        }
        None => {
            warnings.push(VpaWarning::CatchUnitMissing);
            catch_cor
        }
    };

    let n2 = classes_num.len();
    let mut survivors = vec![f64::NAN; n2];
    // lastLengthClass <- max(which(!is.na(catch_numbers)), na.rm = TRUE): -Inf without a
    // catch, and both analyses stop at (lastLengthClass - 1):1
    let last = last_class(&catch_numbers, &mut warnings).ok_or(Error::VpaNoCatch)?;
    // survivors last size class
    survivors[last - 1] = if options.plus_group {
        catch_numbers[last - 1] / terminal_e
    } else {
        catch_numbers[last - 1] / (terminal_e * (1.0 - rnum::c_exp(-terminal_z)))
    };

    let fm_calc = match options.analysis_type {
        // Age-based Cohort Analysis (Pope's cohort analysis)
        AnalysisType::Ca => {
            for x3 in r_colon(last - 1, 1) {
                if x3 == 0 {
                    continue; // survivors[0] <- numeric(0)
                }
                // survivors[x3] <- (survivors[x3+1] * exp((M_vec[x3]/2)) +
                //     catch_numbers[x3]) * exp((M_vec[x3]/2))
                let h = rnum::c_exp(at(&m_vec, x3) / 2.0);
                survivors[x3 - 1] = (at(&survivors, x3 + 1) * h + at(&catch_numbers, x3)) * h;
            }
            let mut fm_calc = vec![f64::NAN; n2];
            fm_calc[last - 1] = terminal_f;
            for x5 in r_colon(1, last - 1) {
                if x5 == 0 {
                    continue;
                }
                // FM_calc[x5] <- log(survivors[x5]/survivors[x5+1]) - M_vec[x5]
                fm_calc[x5 - 1] = log1(at(&survivors, x5) / at(&survivors, x5 + 1), &mut warnings)
                    - at(&m_vec, x5);
            }
            fm_calc
        }
        // Traditional VPA
        AnalysisType::Vpa => vpa_loop(
            &catch_numbers,
            &m_vec,
            None,
            &mut survivors,
            last,
            terminal_f,
            options.algorithm,
            &mut warnings,
        )?,
    };

    let tail = Tail::new(&m_vec, fm_calc, survivors, &catch_numbers);
    Ok(Vpa {
        classes_num,
        catch_cohort: Some(catch_cohort),
        catch_numbers,
        fm_calc: tail.fm_calc,
        z: tail.z,
        survivors_l1: tail.survivors,
        survivors_l2: tail.survivors_rea,
        annual_mean_nr: tail.annual_mean_nr,
        nat_loss: tail.nat_loss,
        mean_body_weight: None,
        mean_biomass_ton: None,
        yield_ton: None,
        raising: None,
        warnings,
        messages,
    })
}

/// `VPA(param, ...)` for length-frequency data (`param$midLengths`; `R/VPA.R`, lines 241-306
/// and 510-742): the length-based VPA or Jones' length-based cohort analysis.
///
/// The catch is a vector (one catch per length class), or a column or the sum of columns of a
/// catch matrix ([`VpaOptions::catch_columns`]). The class width is the difference of the
/// first two mid-lengths; with [`VpaOptions::plus_group`] the upper limit of the last class is
/// `Linf`.
///
/// With [`VpaOptions::landings`], the catch is first raised to the landings ([`lfq_raise`],
/// with `a` in kg) and, for a catch matrix with a date per column, summed per year
/// (`rowsum`): one year gives a catch vector, several a matrix of the years (sorted), for
/// `catch_columns`. A data frame is a matrix after raising. R's warning for no `catch_unit` is
/// not given: the raised catch is in numbers. The result has the raising table
/// ([`Vpa::raising`]).
///
/// Fails as R stops, in R's order: `checkTerminal`, landings with a `catch_unit`, `lfqRaise`'s
/// stops, `catch_columns` for a catch vector or
/// beyond the matrix, no `a` or `b`, no `M`, a catch matrix without `catch_columns`, a catch of
/// another length than the mid-lengths, no `Linf` with a plus group, an unknown `catch_unit`,
/// no `Linf` without one, a missing upper limit or `Linf` (R's `if (NA)`, as for one class
/// without plus group), no catch, a single class for the VPA, and a missing value in the old
/// algorithm's test. Rust also rejects empty mid-lengths and a missing `K`
/// ([`Error::VpaMissingK`]).
pub fn vpa_length(
    mid_lengths: &[f64],
    catch: Catch<'_>,
    params: &VpaParams,
    options: &VpaOptions,
) -> Result<Vpa> {
    let mut warnings = Vec::new();
    let mut messages = Vec::new();
    vpa_length_conditions(
        mid_lengths,
        catch,
        params,
        options,
        &mut warnings,
        &mut messages,
    )
}

/// [`vpa_length`], with R's warnings and printed notes added to `warnings` and `messages` as
/// they are given: the caller has them when the VPA fails too, as R's calling handlers have
/// the warnings given before a `stop()` (`VPA_boot` runs `VPA` inside `try()`). On success
/// they are moved into the result.
pub(crate) fn vpa_length_conditions(
    mid_lengths: &[f64],
    catch: Catch<'_>,
    params: &VpaParams,
    options: &VpaOptions,
    warnings: &mut Vec<VpaWarning>,
    messages: &mut Vec<VpaMessage>,
) -> Result<Vpa> {
    let terminal = check_terminal(options.terminal_f, options.terminal_e, warnings)?;
    // lwUnitA: a in g is divided by 1000
    let a = params.a.map(|a| match options.lw_unit {
        LwUnit::Kg => a,
        LwUnit::G => a / 1000.0,
    });
    // raise the sampled numbers of fish to the total catch
    let raised = options
        .landings
        .as_ref()
        .map(|landings| raise_catch(mid_lengths, catch, landings, a, params.b, options))
        .transpose()?;
    let (raised_catch, raising) = raised.unzip();
    let catch = match &raised_catch {
        Some(RaisedCatch::Vector(v)) => Catch::Vector(v),
        Some(RaisedCatch::Matrix(m)) => Catch::Matrix(m.view()),
        // the catch as given (ArrayView2 is invariant: reborrowed to the raised catch's lifetime)
        None => match catch {
            Catch::Vector(v) => Catch::Vector(v),
            Catch::Matrix(m) => Catch::Matrix(m.reborrow()),
            Catch::Frame(m) => Catch::Frame(m.reborrow()),
        },
    };
    let selected = select_catch(catch, options)?;
    let m = check_params(params)?;
    let (Some(a), Some(b)) = (a, params.b) else {
        unreachable!("check_params checks a and b")
    };
    // the length-based cohort analysis of a catch matrix stops without catch_columns
    let catch = match selected {
        Selected::Matrix(_) => return Err(Error::VpaCatchMatrixWithoutColumns),
        Selected::Vector(v) => v,
    };
    let n = mid_lengths.len();
    if n == 0 {
        return Err(Error::EmptyData {
            n_lengths: 0,
            n_samples: 1,
        });
    }
    // if(length(classes) != length(catch)) stop("Midlengths and catch do not have the same
    // length!")
    if n != catch.len() {
        return Err(Error::CatchLengthMismatch {
            classes: n,
            catch: catch.len(),
        });
    }
    let k = params.k.ok_or(Error::VpaMissingK)?;
    let m_vec = m_vec(m, n, messages);
    let (terminal_f, terminal_e, terminal_z) = terminal.complete(m_vec[n - 1]);
    let catch_cor = correct_catch(&catch, options.catch_cor_fac);

    // classes <- as.character(res$midLengths); classes.num <- as.numeric(do.call(rbind,
    // strsplit(classes, split = "\\+"))[, 1]): the mid-lengths to 15 significant digits
    let classes_num: Vec<f64> = mid_lengths
        .iter()
        .map(|&l| first_number(&rformat::as_character(l)))
        .collect();
    // interval <- classes.num[2] - classes.num[1]: NA for one class
    let interval = at(&classes_num, 2) - classes_num[0];
    let lower: Vec<f64> = classes_num.iter().map(|l| l - (interval / 2.0)).collect();
    let mut upper: Vec<f64> = classes_num.iter().map(|l| l + (interval / 2.0)).collect();
    // if(plus_group) upperLength[length(upperLength)] <- Linf: NULL stops ("replacement has
    // length zero")
    if options.plus_group {
        upper[n - 1] = params
            .linf
            .ok_or(Error::VpaMissingLinf { plus_group: true })?;
    }
    // meanBodyWeight <- a * ((lowerLength + upperLength)/2)^b
    let mean_body_weight: Vec<f64> = lower
        .iter()
        .zip(&upper)
        .map(|(l, u)| a * rnum::pow((l + u) / 2.0, b))
        .collect();

    // translate catch in tons into numbers
    let catch_numbers: Vec<f64> = match unit(options.catch_unit.as_deref()) {
        Some(CatchUnit::Tonnes) => catch_cor
            .iter()
            .zip(&mean_body_weight)
            .map(|(c, w)| (c * 1000.0) / w)
            .collect(),
        Some(CatchUnit::Kilograms) => catch_cor
            .iter()
            .zip(&mean_body_weight)
            .map(|(c, w)| c / w)
            .collect(),
        Some(CatchUnit::Thousands) => catch_cor.iter().map(|c| c * 1000.0).collect(),
        Some(CatchUnit::Millions) => catch_cor.iter().map(|c| c * 1_000_000.0).collect(),
        Some(CatchUnit::Unknown(unit)) => {
            return Err(Error::UnknownCatchUnit {
                unit: unit.to_owned(),
                ages: false,
            });
        }
        // if(!raised) warning(...)
        None => {
            if raising.is_none() {
                warnings.push(VpaWarning::CatchUnitMissing);
            }
            catch_cor
        }
    };

    // Without a plus group, a NULL Linf stops at the comparison below; t_L1 and t_L2 are then
    // empty, without warnings.
    let linf = params
        .linf
        .ok_or(Error::VpaMissingLinf { plus_group: false })?;
    // t_L1 <- t0 - (1/K) * log(1 - (lowerLength / Linf)) and t_L2 of upperLength: not used,
    // but R warns when a log() is of a negative number
    log_warning(lower.iter().map(|l| 1.0 - (l / linf)), warnings);
    log_warning(upper.iter().map(|u| 1.0 - (u / linf)), warnings);
    // if(upperLength[length(upperLength)] > Linf) writeLines(...): if (NA) stops
    let upper_last = upper[n - 1];
    if upper_last.is_nan() || linf.is_nan() {
        return Err(Error::VpaMissingCondition);
    }
    if upper_last > linf {
        messages.push(VpaMessage::UpperAboveLinf);
    }
    // dt <- (1/K) * log((Linf - lowerLength)/(Linf - upperLength))
    let dt_arg: Vec<f64> = lower
        .iter()
        .zip(&upper)
        .map(|(l, u)| (linf - l) / (linf - u))
        .collect();
    log_warning(dt_arg.iter().copied(), warnings);
    let dt: Vec<f64> = dt_arg.iter().map(|x| (1.0 / k) * rnum::c_log(*x)).collect();

    let mut survivors = vec![f64::NAN; n];
    // lastLengthClass <- max(which(!is.na(catch_numbers)), na.rm = TRUE): -Inf without a
    // catch, which only the VPA uses (and stops at)
    let last = last_class(&catch_numbers, warnings);
    // the survivors of the last class (not lastLengthClass)
    survivors[n - 1] = if options.plus_group {
        catch_numbers[n - 1] / terminal_e
    } else {
        catch_numbers[n - 1] / (terminal_e * (1.0 - rnum::c_exp(-terminal_z * dt[n - 1])))
    };

    let fm_calc = match options.analysis_type {
        // Jones' Length-based Cohort Analysis
        AnalysisType::Ca => {
            // H <- ((Linf - lowerLength)/(Linf - upperLength))^(M_vec/(2*K))
            let h: Vec<f64> = dt_arg
                .iter()
                .zip(&m_vec)
                .map(|(x, m)| rnum::pow(*x, m / (2.0 * k)))
                .collect();
            for x3 in r_colon(n - 1, 1) {
                if x3 == 0 {
                    continue;
                }
                // survivors[x3] <- (survivors[x3+1] * H[x3] + catch_numbers[x3]) * H[x3]
                survivors[x3 - 1] =
                    (at(&survivors, x3 + 1) * at(&h, x3) + at(&catch_numbers, x3)) * at(&h, x3);
            }
            // F_Z <- catch_numbers[-length(survivors)] / deads; F_Z[length(survivors)] <-
            // terminalE
            let mut f_z: Vec<f64> = survivors
                .windows(2)
                .zip(&catch_numbers)
                .map(|(s, c)| c / (s[1] - s[0]).abs())
                .collect();
            f_z.push(terminal_e);
            // FM_calc <- M_vec * F_Z / (1 - F_Z)
            m_vec
                .iter()
                .zip(&f_z)
                .map(|(m, fz)| m * fz / (1.0 - fz))
                .collect()
        }
        // Length-based VPA
        AnalysisType::Vpa => vpa_loop(
            &catch_numbers,
            &m_vec,
            Some(&dt),
            &mut survivors,
            last.ok_or(Error::VpaNoCatch)?,
            terminal_f,
            options.algorithm,
            warnings,
        )?,
    };

    let tail = Tail::new(&m_vec, fm_calc, survivors, &catch_numbers);
    // meanBiomass <- annualMeanNr * meanBodyWeight; meanBiomassTon <- meanBiomass / 1000
    let mean_biomass_ton = tail
        .annual_mean_nr
        .iter()
        .zip(&mean_body_weight)
        .map(|(nr, w)| nr * w / 1000.0)
        .collect();
    // yield <- catch_numbers * meanBodyWeight; yieldTon <- yield / 1000
    let yield_ton = catch_numbers
        .iter()
        .zip(&mean_body_weight)
        .map(|(c, w)| c * w / 1000.0)
        .collect();
    Ok(Vpa {
        classes_num,
        catch_cohort: None,
        catch_numbers,
        fm_calc: tail.fm_calc,
        z: tail.z,
        survivors_l1: tail.survivors,
        survivors_l2: tail.survivors_rea,
        annual_mean_nr: tail.annual_mean_nr,
        nat_loss: tail.nat_loss,
        mean_body_weight: Some(mean_body_weight),
        mean_biomass_ton: Some(mean_biomass_ton),
        yield_ton: Some(yield_ton),
        raising,
        warnings: std::mem::take(warnings),
        messages: std::mem::take(messages),
    })
}

/// VPA's landings (`R/VPA.R`, lines 249-265): no `catch_unit`, then `lfqRaise(param,
/// landings, sampleWeight, by = raiseBy, LW_unit = "kg")` with `a` already in kg (`lwUnitA`),
/// and the raised catch of a matrix with a date per column summed per year.
fn raise_catch(
    mid_lengths: &[f64],
    catch: Catch<'_>,
    landings: &VpaLandings,
    a: Option<f64>,
    b: Option<f64>,
    options: &VpaOptions,
) -> Result<(RaisedCatch, Raising)> {
    // if(!is.na(catch_unit)) stop(...)
    if options.catch_unit.is_some() {
        return Err(Error::VpaLandingsWithCatchUnit);
    }
    let dates = landings.dates.as_deref();
    let raised = lfq_raise(
        mid_lengths,
        dates,
        catch,
        &RaiseOptions {
            landings: landings.landings.clone(),
            sample_weight: landings.sample_weight.clone(),
            by: landings.raise_by,
            a,
            b,
            lw_unit: LwUnit::Kg,
        },
    )?;
    // sum the raised catches per year (columns = years)
    Ok((raise::sum_per_year(raised.catch, dates), raised.raising))
}

/// The terminal values after `checkTerminal`: one of them, finite.
#[derive(Debug, Clone, Copy)]
enum Terminal {
    F(f64),
    E(f64),
}

impl Terminal {
    /// `terminalF`, `terminalE` and `terminalZ` with the last `M` (lines 332-339, 538-545):
    /// `terminalE <- terminalF / (terminalF + M)` or `terminalF <- M * terminalE / (1 -
    /// terminalE)`, and `terminalZ <- terminalF + M`.
    fn complete(self, m_last: f64) -> (f64, f64, f64) {
        let (f, e) = match self {
            Self::F(f) => (f, f / (f + m_last)),
            Self::E(e) => (m_last * e / (1.0 - e), e),
        };
        (f, e, f + m_last)
    }
}

/// `checkTerminal(terminalF, terminalE)` (`R/VPA.R`, lines 760-789): NA (`None` or NaN) is not
/// given; a value given has to be finite; `terminalF` has to be positive and wins over
/// `terminalE`, with a warning; `terminalE` has to be in `(0, 1)`.
fn check_terminal(
    terminal_f: Option<f64>,
    terminal_e: Option<f64>,
    warnings: &mut Vec<VpaWarning>,
) -> Result<Terminal> {
    // chk(): if(is.na(x)) NA; if(!is.finite(x)) stop("'<name>' has to be a finite number.")
    let chk = |x: Option<f64>, name: &'static str| match x {
        None => Ok(None),
        Some(x) if x.is_nan() => Ok(None),
        Some(x) if !x.is_finite() => Err(Error::VpaTerminalNotFinite { name }),
        Some(x) => Ok(Some(x)),
    };
    let f = chk(terminal_f, "terminalF")?;
    let e = chk(terminal_e, "terminalE")?;
    match (f, e) {
        (None, None) => Err(Error::VpaNoTerminal),
        (Some(f), _) if f <= 0.0 => Err(Error::VpaTerminalFNotPositive),
        (Some(f), e) => {
            if e.is_some() {
                warnings.push(VpaWarning::BothTerminal);
            }
            Ok(Terminal::F(f))
        }
        (None, Some(e)) if e <= 0.0 || e >= 1.0 => Err(Error::VpaTerminalEOutOfRange),
        (None, Some(e)) => Ok(Terminal::E(e)),
    }
}

/// The catch after `catch_columns` (lines 268-274).
enum Selected<'a> {
    /// A catch vector: `res$catch`, one column, or `rowSums` of several.
    Vector(Vec<f64>),
    /// A catch matrix (or data frame) without `catch_columns`.
    Matrix(ArrayView2<'a, f64>),
}

/// `catch <- res$catch`, or `catchmat <- res$catch[, catch_columns]`: a column, or
/// `rowSums(catchmat, na.rm = TRUE)` of several (long double sums, without the NAs).
fn select_catch<'a>(catch: Catch<'a>, options: &VpaOptions) -> Result<Selected<'a>> {
    let columns = options
        .catch_columns
        .as_deref()
        .filter(|columns| !columns.is_empty());
    match (catch, columns) {
        (Catch::Vector(v), None) => Ok(Selected::Vector(v.to_vec())),
        (Catch::Matrix(m) | Catch::Frame(m), None) => Ok(Selected::Matrix(m)),
        // res$catch[, 1] of a vector: "incorrect number of dimensions"
        (Catch::Vector(_), Some(_)) => Err(Error::CatchColumnsWithVector),
        (Catch::Matrix(m) | Catch::Frame(m), Some(columns)) => {
            // "subscript out of bounds" (a matrix), "undefined columns selected" (a data frame)
            if let Some(&column) = columns.iter().find(|&&c| c >= m.ncols()) {
                return Err(Error::InvalidCatchColumn {
                    column,
                    ncol: m.ncols(),
                });
            }
            Ok(Selected::Vector(match columns {
                [column] => m.column(*column).to_vec(),
                _ => (0..m.nrows())
                    .map(|i| rnum::sum(columns.iter().map(|&j| m[[i, j]]).filter(|v| !v.is_nan())))
                    .collect(),
            }))
        }
    }
}

/// The checks of lines 297-305: `a` and `b` (for age data too), then `M`.
fn check_params(params: &VpaParams) -> Result<&[f64]> {
    if params.a.is_none() || params.b.is_none() {
        return Err(Error::VpaMissingLengthWeight);
    }
    if params.m.is_empty() {
        return Err(Error::VpaMissingM);
    }
    Ok(&params.m)
}

/// `M_vec` (lines 324-331): `M` if it has one value per class, else (with R's message for
/// more than one) the first, for every class.
fn m_vec(m: &[f64], n: usize, messages: &mut Vec<VpaMessage>) -> Vec<f64> {
    if m.len() == n {
        m.to_vec()
    } else {
        if m.len() > 1 {
            messages.push(VpaMessage::MLengthMismatch);
        }
        vec![m[0]; n]
    }
}

/// `catch * catch_corFac` unless `catch_corFac` is NA.
fn correct_catch(catch: &[f64], cor_fac: Option<f64>) -> Vec<f64> {
    match cor_fac {
        Some(fac) if !fac.is_nan() => catch.iter().map(|c| c * fac).collect(),
        _ => catch.to_vec(),
    }
}

/// `catch_unit`, as `VPA` matches it (`%in%`, exactly).
enum CatchUnit<'a> {
    Tonnes,
    Kilograms,
    Thousands,
    Millions,
    Unknown(&'a str),
}

fn unit(catch_unit: Option<&str>) -> Option<CatchUnit<'_>> {
    Some(match catch_unit? {
        "tons" | "t" | "T" | "Tons" | "tonnes" | "Tonnes" => CatchUnit::Tonnes,
        "kg" | "Kg" | "KG" | "kilo" | "KILO" | "kilogramm" | "Kilogramm" => CatchUnit::Kilograms,
        "'000" | "1000" | "1e3" => CatchUnit::Thousands,
        "'000000" | "1000000" | "1e6" | "'000.000" => CatchUnit::Millions,
        other => CatchUnit::Unknown(other),
    })
}

/// `lastLengthClass <- max(which(!is.na(catch_numbers)), na.rm = TRUE)`, 1-based. Without a
/// catch, `max()` is `-Inf`, with R's warning (`None`), and `(lastLengthClass - 1):1` stops.
fn last_class(catch_numbers: &[f64], warnings: &mut Vec<VpaWarning>) -> Option<usize> {
    let last = catch_numbers
        .iter()
        .rposition(|c| !c.is_nan())
        .map(|i| i + 1);
    if last.is_none() {
        warnings.push(VpaWarning::MaxOfNothing);
    }
    last
}

/// The VPA's loop over the classes below the last with a catch (lines 409-453 and 631-676):
/// the fishing mortality that solves the catch equation, and the survivors from it. `dt` is
/// the time in each length class, `None` for age data (one year).
#[allow(clippy::too_many_arguments)]
fn vpa_loop(
    catch_numbers: &[f64],
    m_vec: &[f64],
    dt: Option<&[f64]>,
    survivors: &mut [f64],
    last: usize,
    terminal_f: f64,
    algorithm: Algorithm,
    warnings: &mut Vec<VpaWarning>,
) -> Result<Vec<f64>> {
    let mut fm_calc = vec![f64::NAN; survivors.len()];
    fm_calc[last - 1] = terminal_f;
    for num_class in r_colon(last - 1, 1) {
        // index 0 (a single class): sur.C and sur.M are numeric(0); optimise() stops with
        // "invalid function value", the old algorithm's if() with "argument is of length zero"
        if num_class == 0 {
            return Err(Error::VpaOneClass {
                optimise: algorithm == Algorithm::New,
            });
        }
        let sur_c = at(catch_numbers, num_class);
        let sur_ntplus1 = at(survivors, num_class + 1);
        let sur_m = at(m_vec, num_class);
        let sur_dt = dt.map(|dt| at(dt, num_class));
        // LHS <- sur.C / sur.Ntplus1
        let lhs = sur_c / sur_ntplus1;
        let sur_f = match algorithm {
            Algorithm::Old => old_algorithm(lhs, sur_m, sur_dt)?,
            Algorithm::New => {
                // Fcalc <- function(sur.F = sur.M) ((sur.F/(sur.F+sur.M)) *
                //     (exp(sur.F+sur.M) - 1) - (sur.C / sur.Ntplus1))^2, with
                //     exp((sur.F+sur.M) * sur.dt) for length data
                let fcalc = |f: f64| -> f64 {
                    let e = match sur_dt {
                        None => rnum::c_exp(f + sur_m),
                        Some(dt) => rnum::c_exp((f + sur_m) * dt),
                    };
                    rnum::pow((f / (f + sur_m)) * (e - 1.0) - (sur_c / sur_ntplus1), 2.0)
                };
                let mut values = Vec::new();
                // tmp <- optimise(Fcalc, interval = c(0, 100)); sur.F <- tmp$min
                let tmp = optimize(
                    |f| -> Result<f64> {
                        let v = fcalc(f);
                        values.push(v);
                        Ok(v)
                    },
                    0.0,
                    100.0,
                    false,
                    DEFAULT_TOL,
                )?;
                // fcn1 warns for each value of the search that is not finite (not for the last
                // call, for the objective)
                values.pop();
                warnings.extend(values.iter().filter(|v| !v.is_finite()).map(|v| {
                    if v.is_nan() {
                        VpaWarning::OptimizeNaN
                    } else {
                        VpaWarning::OptimizeInf
                    }
                }));
                tmp.x
            }
        };
        // FM_calc[num_class] <- sur.F
        fm_calc[num_class - 1] = sur_f;
        // survivors[num_class] <- survivors[(num_class+1)] * exp(sur.F + sur.M), or
        // exp((sur.F + sur.M) * sur.dt)
        survivors[num_class - 1] = sur_ntplus1
            * match sur_dt {
                None => rnum::c_exp(sur_f + sur_m),
                Some(dt) => rnum::c_exp((sur_f + sur_m) * dt),
            };
    }
    Ok(fm_calc)
}

/// The old algorithm (lines 422-436 and 645-659), Sparre and Venema's trial and error: for
/// steps of 0.1 down to 1e-7, F runs over `seq(sur.F, 10, stepi)` until `LHS - RHS < 0`, and
/// goes back one step. If it never gets there, F ends just below 10.
///
/// `RHS <- (sur.F/(sur.F + sur.M)) * (exp(sur.F+sur.M) - 1)`; for length data R multiplies
/// the exponential by `dt`, `exp(sur.F+sur.M) * sur.dt - 1`, where the new algorithm takes
/// `exp((sur.F+sur.M) * sur.dt)`: kept as R has it. A missing value in the test stops, as R's
/// `if (NA)`.
fn old_algorithm(lhs: f64, sur_m: f64, sur_dt: Option<f64>) -> Result<f64> {
    const SEQI: [f64; 7] = [1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7];
    let mut sur_f = 0.0;
    for stepi in SEQI {
        let mut x = f64::NAN;
        for xi in seq_by(sur_f, 10.0, stepi) {
            x = xi;
            sur_f = x;
            let e = rnum::c_exp(sur_f + sur_m);
            let rhs = (sur_f / (sur_f + sur_m))
                * match sur_dt {
                    None => e - 1.0,
                    Some(dt) => e * dt - 1.0,
                };
            let d = lhs - rhs;
            if d.is_nan() {
                return Err(Error::VpaMissingCondition);
            }
            if d < 0.0 {
                break;
            }
        }
        // sur.F = x - stepi
        sur_f = x - stepi;
    }
    Ok(sur_f)
}

/// R's `seq(from, to, by)` (`seq.default`, R 4.6.1) as the old algorithm calls it, with
/// `from <= to - by` (so 0 or 1 below 10) and `by > 0`: `pmin(from + (0:n) * by, to)` with
/// `n = as.integer((to - from)/by + 1e-10)`, lazily (R builds up to 10^8 values).
#[allow(clippy::float_cmp)] // seq.default compares exactly
fn seq_by(from: f64, to: f64, by: f64) -> impl Iterator<Item = f64> {
    let del = to - from;
    debug_assert!(from.is_finite() && by > 0.0 && del > 0.0);
    // if (abs(del)/max(abs(to), abs(from)) < 100 * .Machine$double.eps) return(from)
    let n = if del.abs() / to.abs().max(from.abs()) < 100.0 * f64::EPSILON {
        0
    } else {
        // n <- as.integer(del/by + 1e-10), below 2^31 here
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let n = (del / by + 1e-10) as u32;
        n
    };
    (0..=n).map(move |i| (from + f64::from(i) * by).min(to))
}

/// What the two analyses share at the end (lines 455-474 and 678-704).
struct Tail {
    fm_calc: Vec<f64>,
    z: Vec<f64>,
    survivors: Vec<f64>,
    survivors_rea: Vec<f64>,
    annual_mean_nr: Vec<f64>,
    nat_loss: Vec<f64>,
}

impl Tail {
    fn new(m_vec: &[f64], fm_calc: Vec<f64>, survivors: Vec<f64>, catch_numbers: &[f64]) -> Self {
        let n = survivors.len();
        // Z <- M_vec + FM_calc
        let z: Vec<f64> = m_vec.iter().zip(&fm_calc).map(|(m, f)| m + f).collect();
        // deads <- abs(diff(survivors)); annualMeanNr <- deads / Z[-length(survivors)];
        // annualMeanNr[length(survivors)] <- survivors[length(survivors)] / Z[length(survivors)]
        let mut annual_mean_nr: Vec<f64> = survivors
            .windows(2)
            .zip(&z)
            .map(|(s, z)| (s[1] - s[0]).abs() / z)
            .collect();
        annual_mean_nr.push(survivors[n - 1] / z[n - 1]);
        // survivors_rea[x8] <- survivors[x8+1]; survivors_rea[length(survivors_rea)] <- 0
        let mut survivors_rea: Vec<f64> = survivors[1..].to_vec();
        survivors_rea.push(0.0);
        // natLoss <- survivors - survivors_rea - catch_numbers
        let nat_loss = survivors
            .iter()
            .zip(&survivors_rea)
            .zip(catch_numbers)
            .map(|((s, r), c)| s - r - c)
            .collect();
        Self {
            fm_calc,
            z,
            survivors,
            survivors_rea,
            annual_mean_nr,
            nat_loss,
        }
    }
}

/// R's `x[i]` for a 1-based `i >= 1`: NA past the end.
fn at(v: &[f64], i: usize) -> f64 {
    v.get(i - 1).copied().unwrap_or(f64::NAN)
}

/// R's `a:b` for whole numbers `a, b >= 0`: up or down.
fn r_colon(a: usize, b: usize) -> Box<dyn Iterator<Item = usize>> {
    if a >= b {
        Box::new((b..=a).rev())
    } else {
        Box::new(a..=b)
    }
}

/// R's `log(x)` of a scalar (C's `log`): NaN, with R's warning, for a negative `x`.
fn log1(x: f64, warnings: &mut Vec<VpaWarning>) -> f64 {
    let y = rnum::c_log(x);
    if y.is_nan() && !x.is_nan() {
        warnings.push(VpaWarning::NaNsProduced);
    }
    y
}

/// R's one warning for a vectorised `log()` that makes a NaN of a number.
fn log_warning(xs: impl Iterator<Item = f64>, warnings: &mut Vec<VpaWarning>) {
    if xs.into_iter().any(|x| x < 0.0) {
        warnings.push(VpaWarning::NaNsProduced);
    }
}

/// The ages as numbers: `as.numeric` of the text up to the first `+` (`"7+"` is 7), of
/// `as.character(res$age)`. Rejects an empty label, as `catch_curve_age` does.
pub(crate) fn age_classes_num(ages: AgeClasses<'_>) -> Result<Vec<f64>> {
    Ok(match ages {
        AgeClasses::Numeric(ages) => ages
            .iter()
            .map(|&a| first_number(&rformat::as_character(a)))
            .collect(),
        AgeClasses::Labels(labels) => {
            if let Some(index) = labels.iter().position(|l| l.is_empty()) {
                return Err(Error::EmptyAgeLabel { index });
            }
            labels.iter().map(|l| first_number(l)).collect()
        }
    })
}

/// `as.numeric(strsplit(class, split = "\\+")[[1]][1])`: so `"+7"` (and `as.character(1e5)`,
/// `"1e+05"`) is NA.
fn first_number(class: &str) -> f64 {
    let first = class.split('+').next().unwrap_or_default();
    rformat::as_numeric(first).unwrap_or(f64::NAN)
}

fn n_samples(catch: Catch<'_>) -> usize {
    match catch {
        Catch::Vector(_) => 1,
        Catch::Matrix(m) | Catch::Frame(m) => m.ncols(),
    }
}

#[cfg(test)]
mod tests;
