//! The bootstrapped length-based VPA and cohort analysis: TropFishR's `VPA(param, boot = boot,
//! ...)`, which calls the internal `VPA_boot` (`R/VPA_boot.R`) with the helpers `bootLfq`,
//! `bootGrowthPar`, `bootSkipWarning`, `bootUniSummary` and `bootAddPars`
//! (`R/lfqBoot_internal.R`) and `checkSampledLfq` (`R/lfqRaise.R`) at the pinned commit.
//!
//! For each resample of a bootstrapped assessment (an `lfqBoot` object after
//! `ELEFAN_GA_boot`, `M_empirical(boot = )` and `catchCurve(boot = )`), the resampled data set
//! is made again from the resample's seed ([`crate::lfq::lfq_resample`]), raised to the
//! landings if they are given ([`super::lfq_raise`]), summed to the catch of one year, given a
//! plus group at the resample's `Linf`, and analysed with [`super::vpa_length`]: the
//! resample's `Linf`, `K` and natural mortality, and its fishing mortality as the terminal F.
//! Every draw is R's, so each resample's numbers, biomass and fishing mortalities are
//! TropFishR's.
//!
//! The summary `bootAddPars` adds is `bootUniSummary` ([`crate::boot::boot_uni_summary`]): the
//! mode of the kernel density (`maxDen`), the median and the confidence interval of the
//! stock's numbers (`N`) and biomass (`B`).

use crate::boot::{BootLfqOptions, BootResample, BootUniSummary, boot_lfq, boot_uni_summary};
use crate::error::{Error, Result};
use crate::lfq::{LfqData, plus_group_of_vector};
use crate::mortality::Catch;
use crate::rnum;

use super::{
    Algorithm, AnalysisType, LwUnit, PerGroup, RaiseBy, RaiseOptions, VpaOptions, VpaParams,
    VpaWarning, vpa_length_conditions,
};

/// `VPA`'s `landings`, `sampleWeight` and `raiseBy` with `boot`: every resample is raised to
/// the landings with `lfqRaise` (its sample weights estimated again from its own fish, unless
/// they were measured) before its years are selected and summed.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct VpaBootLandings {
    /// `landings`: the total landings in kg, one value per sample or year of the data.
    pub landings: PerGroup,
    /// `sampleWeight`: the measured weight of the samples in kg. `None` (R's `NULL`) estimates
    /// it from each resample with `a` and `b`.
    pub sample_weight: Option<PerGroup>,
    /// `raiseBy`.
    pub raise_by: RaiseBy,
}

/// The arguments of `VPA` that `VPA_boot` takes, with R's defaults ([`VpaBootOptions::new`]).
///
/// R reads the natural and the fishing mortality of the resamples from the columns of
/// `boot$bootRaw` that `natMort` names and `FM` (which `catchCurve(boot = , natMort = )`
/// adds); Rust takes the values.
#[derive(Debug, Clone, PartialEq)]
pub struct VpaBootOptions {
    /// The natural mortality of each resample (the `bootRaw` column R's `natMort` names); NaN
    /// is R's NA. A resample without a finite one is skipped.
    pub nat_mort: Vec<f64>,
    /// The fishing mortality of each resample (`bootRaw$FM`), its terminal F; NaN is R's NA.
    /// A resample whose FM is not finite or not above 0 is skipped.
    pub fm: Vec<f64>,
    /// `a` of `W = a L^b` (`param$par$a`, else `param$a`), in kg or, with [`LwUnit::G`], g.
    /// `None` for R's `NULL` (R stops).
    pub a: Option<f64>,
    /// `b`, likewise.
    pub b: Option<f64>,
    /// `catch_unit`, as [`VpaOptions::catch_unit`]: `None` for R's `NA`, the resampled counts
    /// as numbers of fish (without R's warning).
    pub catch_unit: Option<String>,
    /// `catch_corFac`: a raising factor for every sample, or one per sample (of the selected
    /// years). Empty, or a first value of NaN, is R's default `NA`: none.
    pub catch_cor_fac: Vec<f64>,
    /// `LW_unit`.
    pub lw_unit: LwUnit,
    /// `landings`, `sampleWeight` and `raiseBy`. `None` for R's default `NULL`.
    pub landings: Option<VpaBootLandings>,
    /// `analysis_type`.
    pub analysis_type: AnalysisType,
    /// `algorithm`.
    pub algorithm: Algorithm,
    /// `yearSel`: the years of the samples to use. Empty is R's default `NA`: every sample.
    pub year_sel: Vec<i32>,
    /// `yearCombine`: sum the catches of several years. R's default `FALSE`, which stops for
    /// data of several years.
    pub year_combine: bool,
    /// `binSize`: re-bin each resample with `lfqModify(bin_size = binSize)`. `None` or NaN is
    /// R's default `NA`.
    pub bin_size: Option<f64>,
    /// `CI`: the percentage of the confidence intervals. R's default 95.
    pub ci: f64,
}

impl VpaBootOptions {
    /// R's defaults (`analysis_type = "VPA"`, `algorithm = "new"`, `LW_unit = "kg"`, `CI =
    /// 95`, no unit, raising factor, landings, year or bin size) with the natural and fishing
    /// mortality of each resample and the length-weight relationship.
    pub fn new(nat_mort: Vec<f64>, fm: Vec<f64>, a: f64, b: f64) -> Self {
        Self {
            nat_mort,
            fm,
            a: Some(a),
            b: Some(b),
            catch_unit: None,
            catch_cor_fac: Vec::new(),
            lw_unit: LwUnit::Kg,
            landings: None,
            analysis_type: AnalysisType::Vpa,
            algorithm: Algorithm::New,
            year_sel: Vec::new(),
            year_combine: false,
            bin_size: None,
            ci: 95.0,
        }
    }
}

/// Why `VPA_boot` skipped a resample (R's `skip`), whose estimates are then NaN.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum VpaSkipReason {
    /// The fishing mortality is missing, infinite, 0 or negative: R's `"FM not available or <=
    /// 0"`.
    FmNotAvailable,
    /// The natural mortality is missing or infinite: R's `"M not available"`.
    MNotAvailable,
    /// `VPA` stopped: R's `"VPA failed"`.
    VpaFailed,
}

impl VpaSkipReason {
    /// R's text for the reason.
    pub fn r_name(self) -> &'static str {
        match self {
            Self::FmNotAvailable => "FM not available or <= 0",
            Self::MNotAvailable => "M not available",
            Self::VpaFailed => "VPA failed",
        }
    }
}

/// The fishing mortality at length of one resample: an element of `misc$FMvecVPA`.
#[derive(Debug, Clone, PartialEq)]
pub struct VpaFmVec {
    /// `midLengths`: the length classes of the resample's VPA, the last one its plus group.
    pub mid_lengths: Vec<f64>,
    /// `FM`: `VPA`'s `FM_calc` of each class.
    pub fm: Vec<f64>,
}

/// The VPA of one resample.
#[derive(Debug, Clone, PartialEq)]
pub struct VpaBootResample {
    /// `N` (`bootRaw$N`): the stock's numbers, the sum of `VPA`'s `annualMeanNr`; NaN when
    /// skipped.
    pub n: f64,
    /// `B` (`bootRaw$B`): the stock's biomass in tonnes, the sum of `meanBiomassTon`; NaN when
    /// skipped.
    pub b: f64,
    /// `misc$FMvecVPA[[x]]`; `None` (R's `NULL`) when skipped.
    pub fm_vec: Option<VpaFmVec>,
    /// Whether the resample's `Linf` is below the upper limit of its last length class, so
    /// that the class nearest `floor(Linf)` became a plus group; `None` when the resample was
    /// skipped before its data was made.
    pub plus_group: Option<bool>,
    /// Why the resample was skipped; `None` if it was not.
    pub skip: Option<VpaSkipReason>,
    /// The warnings of the resample's `VPA`, in R's order, also when it then stopped. R's
    /// warning for no `catch_unit` is not among them: `VPA_boot` muffles it. (`VPA` prints
    /// none of its notes here: there is one `M`, and no class reaches above `Linf`.)
    pub warnings: Vec<VpaWarning>,
}

/// What `VPA(param, boot = boot)` adds to the `lfqBoot` object.
#[derive(Debug, Clone, PartialEq)]
pub struct VpaBoot {
    /// The VPA of each resample, in order.
    pub resamples: Vec<VpaBootResample>,
    /// The summary of `N`.
    pub n: BootUniSummary,
    /// The summary of `B`.
    pub b: BootUniSummary,
    /// Whether the catch has counts that are not whole numbers (R's `checkSampledLfq` warns:
    /// the catch should be numbers of fish, not raised catches or weights).
    pub non_integer_catch: bool,
}

impl VpaBoot {
    /// R's warning for the skipped resamples (`bootSkipWarning(skip, "VPA")`): how many were
    /// skipped, and how many for each reason, sorted by R's text of the reason (`table()`).
    /// `None` when no resample was skipped.
    pub fn skip_warning(&self) -> Option<String> {
        // r <- reason[!is.na(reason)]; tab <- table(r)
        let mut r: Vec<VpaSkipReason> = self.resamples.iter().filter_map(|r| r.skip).collect();
        if r.is_empty() {
            return None;
        }
        // the variants are declared in the order of their texts
        r.sort_unstable();
        let tab: Vec<String> = r
            .chunk_by(|a, b| a == b)
            .map(|same| format!("{} ({})", same[0].r_name(), same.len()))
            .collect();
        // sprintf("%s: %d of %d resamples were skipped (estimates are NA): %s.", fun, ...)
        Some(format!(
            "VPA: {} of {} resamples were skipped (estimates are NA): {}.",
            r.len(),
            self.resamples.len(),
            tab.join(", ")
        ))
    }

    /// R's warnings, in R's order: `checkSampledLfq`'s for counts that are not whole numbers,
    /// each resample's `VPA` warnings, and the skipped resamples ([`Self::skip_warning`]).
    pub fn r_warnings(&self) -> Vec<String> {
        let mut warnings = Vec::new();
        if self.non_integer_catch {
            warnings.push(
                "The catch in lfq contains non-integer values. VPA with boot resamples the measured fish and requires the sampled numbers of fish, not raised catches or weights."
                    .to_owned(),
            );
        }
        for r in &self.resamples {
            warnings.extend(r.warnings.iter().map(|w| w.message().to_owned()));
        }
        warnings.extend(self.skip_warning());
        warnings
    }
}

/// TropFishR's `VPA(param, boot = boot, catch_unit, catch_corFac, LW_unit, landings,
/// sampleWeight, raiseBy, analysis_type, algorithm, natMort, yearSel, yearCombine, binSize,
/// CI)`: `VPA_boot` (`R/VPA_boot.R`), the length-based VPA or Jones' cohort analysis of every
/// resample.
///
/// For each resample `x` (lines 39-87):
/// 1. A natural mortality that is not finite, then a fishing mortality that is not finite or
///    not above 0, skips the resample, before its data is made.
/// 2. `lfqx <- bootLfq(param, boot, x, yearSel, yearCombine, binSize, catch_corFac, raise)`:
///    `set.seed(seed)`, `lfqResample`, with `landings` `lfqRaise` of every sample, the samples
///    of `yearSel`, `catch_corFac`, `lfqModify(vectorise_catch = TRUE, bin_size = binSize)`
///    and, for several years with `yearCombine`, `rowSums()`.
/// 3. The plus group: with the class width `interval` of the first two classes and the upper
///    limits `midLengths + interval / 2`, a resample whose `Linf` is below the largest upper
///    limit gets the class whose upper limit is nearest `floor(Linf)` as its plus group
///    (`lfqModify(plus_group = )`), and `VPA(plus_group = TRUE)`; otherwise none.
/// 4. `VPA(list(midLengths, catch, Linf, K, t0 = 0, M, a, b), terminalF = FM, catch_unit,
///    analysis_type, algorithm, plus_group, LW_unit)` inside `try()`: if it stops, the
///    resample is skipped. Its warning for no `catch_unit` is muffled; its other warnings are
///    given ([`VpaBootResample::warnings`]).
/// 5. `N` and `B`: the sums of `annualMeanNr` and `meanBiomassTon` over the classes, without
///    the missing ones; and the fishing mortality at length.
///
/// Then the summaries of `N` and `B` (`bootAddPars`).
///
/// Every resample's data comes from its own seed, so resamples are independent of each other.
/// `catch_corFac` and the landings are applied to the resample's samples; `VPA` gets the
/// corrected catch without them.
///
/// # Errors
/// As R stops: [`Error::VpaMissingLengthWeight`] without `a` or `b` and
/// [`Error::VpaLandingsWithCatchUnit`] for landings with a `catch_unit` (both before any
/// resample); at the first resample that is not skipped for its mortalities and has them,
/// [`crate::lfq::lfq_resample`]'s, [`super::lfq_raise`]'s and [`crate::lfq::lfq_modify`]'s
/// errors, [`Error::YearsNotInData`], [`Error::CatchCorFacLength`],
/// [`Error::VectoriseCatchNotMatrix`], [`Error::SeveralYears`], [`Error::VpaBootPlusGroup`]
/// (a missing `Linf`, or data of one length class) and [`Error::PlusGroupNotMidLength`] (a
/// plus group's mid-length that 15 significant digits do not give back). Rust also rejects
/// mortalities of another length than the resamples ([`Error::NatMortLength`],
/// [`Error::BootFmLength`]) and a raised or corrected count that is negative or infinite
/// ([`Error::InvalidCount`]).
pub fn vpa_boot(lfq: &LfqData, boot: &[BootResample], options: &VpaBootOptions) -> Result<VpaBoot> {
    // checkBoot(boot, c("Linf", "K", natMort, "FM")): the columns are values here
    let n = boot.len();
    if options.nat_mort.len() != n {
        return Err(Error::NatMortLength {
            resamples: n,
            got: options.nat_mort.len(),
        });
    }
    if options.fm.len() != n {
        return Err(Error::BootFmLength {
            resamples: n,
            got: options.fm.len(),
        });
    }
    // if(is.null(a) || is.null(b)) stop(...)
    let (Some(a), Some(b)) = (options.a, options.b) else {
        return Err(Error::VpaMissingLengthWeight);
    };
    // checkSampledLfq(param, "VPA with boot"): warns if any(abs(cc - round(cc)) > 1e-8,
    // na.rm = TRUE)
    let non_integer_catch = lfq
        .catch()
        .iter()
        .any(|c| (c - c.round_ties_even()).abs() > 1e-8);
    // raising of each resample to the total catch: raise <- list(landings, sampleWeight, by =
    // raiseBy, a, b, LW_unit)
    let raise = match &options.landings {
        Some(landings) => {
            // if(!is.na(catch_unit)) stop(...)
            if options.catch_unit.is_some() {
                return Err(Error::VpaLandingsWithCatchUnit);
            }
            Some(RaiseOptions {
                landings: landings.landings.clone(),
                sample_weight: landings.sample_weight.clone(),
                by: landings.raise_by,
                a: Some(a),
                b: Some(b),
                lw_unit: options.lw_unit,
            })
        }
        None => None,
    };

    let mut resamples = Vec::with_capacity(n);
    for (x, resample) in boot.iter().enumerate() {
        resamples.push(vpa_resample(
            lfq,
            x,
            resample,
            a,
            b,
            raise.as_ref(),
            options,
        )?);
    }

    // bootAddPars(boot, list(N = N, B = B), CI = CI, misc = list(FMvecVPA = FMvecVPA))
    let summary = |values: Vec<f64>| boot_uni_summary(&values, options.ci);
    let n_summary = summary(resamples.iter().map(|r| r.n).collect());
    let b_summary = summary(resamples.iter().map(|r| r.b).collect());
    Ok(VpaBoot {
        resamples,
        n: n_summary,
        b: b_summary,
        non_integer_catch,
    })
}

/// One resample of [`vpa_boot`]: the loop body of `VPA_boot` (lines 39-87).
fn vpa_resample(
    lfq: &LfqData,
    x: usize,
    resample: &BootResample,
    a: f64,
    b: f64,
    raise: Option<&RaiseOptions>,
    options: &VpaBootOptions,
) -> Result<VpaBootResample> {
    let mut res = VpaBootResample {
        n: f64::NAN,
        b: f64::NAN,
        fm_vec: None,
        plus_group: None,
        skip: None,
        warnings: Vec::new(),
    };
    // M <- bootRaw[[natMort]][x]; terminalF <- bootRaw$FM[x]
    let m = options.nat_mort[x];
    let terminal_f = options.fm[x];
    // if(!is.finite(M)) skip[x] <- "M not available"
    if !m.is_finite() {
        res.skip = Some(VpaSkipReason::MNotAvailable);
        return Ok(res);
    }
    // if(!is.finite(terminalF) || terminalF <= 0) skip[x] <- "FM not available or <= 0"
    if !terminal_f.is_finite() || terminal_f <= 0.0 {
        res.skip = Some(VpaSkipReason::FmNotAvailable);
        return Ok(res);
    }

    // lfqx <- bootLfq(param, boot, x, yearSel = yearSel, yearCombine = yearCombine, binSize =
    // binSize, catch_corFac = catch_corFac, raise = raise)
    let (mut mid_lengths, mut catch) = boot_lfq(
        lfq,
        resample.seed,
        &BootLfqOptions {
            year_sel: &options.year_sel,
            year_combine: options.year_combine,
            bin_size: options.bin_size,
            catch_cor_fac: &options.catch_cor_fac,
            raise,
        },
    )?;
    // growth <- bootGrowthPar(boot, x)
    let linf = resample.linf;

    // plus group at Linf of the resample
    // interval <- lfqx$midLengths[2] - lfqx$midLengths[1]: NA for one class
    let interval = mid_lengths.get(1).copied().unwrap_or(f64::NAN)
        - mid_lengths.first().copied().unwrap_or(f64::NAN);
    // upperLength <- lfqx$midLengths + interval / 2
    let upper_length: Vec<f64> = mid_lengths.iter().map(|l| l + interval / 2.0).collect();
    // max(upperLength): NA with a missing one
    let max_upper = upper_length
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, |max, u| {
            if max.is_nan() || u.is_nan() {
                f64::NAN
            } else {
                max.max(u)
            }
        });
    // if(growth$Linf < max(upperLength)): if (NA) stops, outside try()
    if linf.is_nan() || max_upper.is_nan() {
        return Err(Error::VpaBootPlusGroup { resample: x });
    }
    let plus_group = linf < max_upper;
    if plus_group {
        // pg <- lfqx$midLengths[which.min(abs(upperLength - floor(growth$Linf)))]: the first
        // of the nearest
        let floor_linf = linf.floor();
        let mut nearest = 0;
        for (i, u) in upper_length.iter().enumerate() {
            if (u - floor_linf).abs() < (upper_length[nearest] - floor_linf).abs() {
                nearest = i;
            }
        }
        let pg = mid_lengths[nearest];
        // lfqx <- lfqModify(lfqx, plus_group = pg)
        (mid_lengths, catch) = plus_group_of_vector(mid_lengths, catch, pg)?;
    }
    res.plus_group = Some(plus_group);

    // p <- list(midLengths = lfqx$midLengths, catch = lfqx$catch, Linf = growth$Linf, K =
    // growth$K, t0 = 0, M = M, a = a, b = b)
    let params = VpaParams {
        m: vec![m],
        a: Some(a),
        b: Some(b),
        linf: Some(linf),
        k: Some(resample.k),
    };
    // v <- try(withCallingHandlers(VPA(p, terminalF = terminalF, catch_unit = catch_unit,
    // analysis_type = analysis_type, algorithm = algorithm, plus_group = plus_group, LW_unit =
    // LW_unit, plot = FALSE), warning = ...), silent = TRUE)
    let v = vpa_length_conditions(
        &mid_lengths,
        Catch::Vector(&catch),
        &params,
        &VpaOptions {
            catch_unit: options.catch_unit.clone(),
            terminal_f: Some(terminal_f),
            analysis_type: options.analysis_type,
            algorithm: options.algorithm,
            plus_group,
            lw_unit: options.lw_unit,
            ..VpaOptions::default()
        },
        &mut res.warnings,
        &mut Vec::new(),
    );
    // the warnings given before a stop() stay in res.warnings; a result has taken them
    let v = v.ok().map(|mut v| {
        res.warnings = std::mem::take(&mut v.warnings);
        v
    });
    // if(grepl("did not specify catch_unit", conditionMessage(w)))
    // invokeRestart("muffleWarning")
    res.warnings.retain(|w| *w != VpaWarning::CatchUnitMissing);
    // if(inherits(v, "try-error")) skip[x] <- "VPA failed"
    let Some(v) = v else {
        res.skip = Some(VpaSkipReason::VpaFailed);
        return Ok(res);
    };

    // N[x] <- sum(v$annualMeanNr, na.rm = TRUE); B[x] <- sum(v$meanBiomassTon, na.rm = TRUE)
    let sum_na_rm = |values: &[f64]| rnum::sum(values.iter().copied().filter(|v| !v.is_nan()));
    res.n = sum_na_rm(&v.annual_mean_nr);
    res.b = sum_na_rm(v.mean_biomass_ton.as_deref().unwrap_or_default());
    // FMvecVPA[[x]] <- data.frame(midLengths = p$midLengths, FM = v$FM_calc)
    res.fm_vec = Some(VpaFmVec {
        mid_lengths,
        fm: v.fm_calc,
    });
    Ok(res)
}

#[cfg(test)]
mod tests;
