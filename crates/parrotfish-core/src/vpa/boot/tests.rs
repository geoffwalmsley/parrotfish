//! Unit tests of `VPA` with `boot`: the VPA of a resample made by hand, the R behaviours kept
//! and R's stops. The R reference cases (`reference/cases/vpa_boot.csv`) check the rest
//! against R.

#![allow(clippy::float_cmp)] // the values are computed with R's operations

use chrono::NaiveDate;
use ndarray::{Array2, array};

use super::*;
use crate::lfq::{Aggregate, ModifyOptions, lfq_modify, lfq_resample};
use crate::rrandom::RRng;
use crate::vpa::{RaisedCatch, lfq_raise, vpa_length};

const A: f64 = 0.01;
const B: f64 = 3.0;

fn date(y: i32, m: u32, d: u32) -> NaiveDate {
    NaiveDate::from_ymd_opt(y, m, d).unwrap()
}

/// Six classes of 1 cm (upper limits 2, ..., 7) in three samples of two years, every class so
/// full that no resample leaves the first or the last one empty.
fn lfq() -> LfqData {
    LfqData::new(
        vec![1.5, 2.5, 3.5, 4.5, 5.5, 6.5],
        vec![date(2020, 2, 1), date(2020, 6, 1), date(2021, 3, 1)],
        array![
            [40.0, 30.0, 35.0],
            [80.0, 70.0, 60.0],
            [60.0, 65.0, 70.0],
            [45.0, 40.0, 50.0],
            [30.0, 35.0, 25.0],
            [20.0, 25.0, 30.0],
        ],
    )
    .unwrap()
}

/// Resamples with the seeds 1, 2, ... and `K = 0.5`.
fn boot(linf: &[f64]) -> Vec<BootResample> {
    (1..)
        .zip(linf)
        .map(|(seed, &linf)| BootResample::new(seed, linf, 0.5))
        .collect()
}

/// `M = 0.4` and `FM = 0.8` for `n` resamples, both years summed.
fn options(n: usize) -> VpaBootOptions {
    VpaBootOptions {
        year_combine: true,
        ..VpaBootOptions::new(vec![0.4; n], vec![0.8; n], A, B)
    }
}

/// The catch of a resample summed over its samples, as `bootLfq` makes it, with the landings
/// if any.
fn catch_of(lfq: &LfqData, seed: i32, landings: Option<&[f64]>) -> Vec<f64> {
    let mut rng = RRng::set_seed(seed).unwrap();
    let mut lfqb = lfq_resample(lfq, None, &mut rng).unwrap();
    if let Some(landings) = landings {
        let raised = lfq_raise(
            lfqb.mid_lengths(),
            Some(lfqb.dates()),
            Catch::Matrix(lfqb.catch()),
            &RaiseOptions {
                landings: landings.to_vec().into(),
                a: Some(A),
                b: Some(B),
                ..RaiseOptions::default()
            },
        )
        .unwrap();
        let RaisedCatch::Matrix(catch) = raised.catch else {
            panic!("a matrix is raised to a matrix")
        };
        lfqb = LfqData::new(lfqb.mid_lengths().to_vec(), lfqb.dates().to_vec(), catch).unwrap();
    }
    let years = lfq_modify(
        &lfqb,
        &ModifyOptions {
            aggregate: Some(Aggregate::Year),
            ..ModifyOptions::default()
        },
    )
    .unwrap();
    assert_eq!(years.n_lengths(), 6, "no class of the resample is empty");
    years
        .catch()
        .rows()
        .into_iter()
        .map(|r| rnum::sum(r.iter().copied()))
        .collect()
}

/// `VPA` of a catch with the last `merged` classes added to the one before them (the plus
/// group), or without a plus group for `merged = None`: N, B and the result.
fn vpa_of(catch: &[f64], merged: Option<usize>, linf: f64) -> (f64, f64, VpaFmVec) {
    let mut catch = catch.to_vec();
    let mut mid_lengths = lfq().mid_lengths().to_vec();
    if let Some(merged) = merged {
        let pg = catch.len() - merged - 1;
        let addplus = rnum::sum(catch[pg + 1..].iter().copied());
        catch.truncate(pg + 1);
        catch[pg] += addplus;
        mid_lengths.truncate(pg + 1);
    }
    let v = vpa_length(
        &mid_lengths,
        Catch::Vector(&catch),
        &VpaParams {
            m: vec![0.4],
            a: Some(A),
            b: Some(B),
            linf: Some(linf),
            k: Some(0.5),
        },
        &VpaOptions {
            plus_group: merged.is_some(),
            ..VpaOptions::with_terminal_f(0.8)
        },
    )
    .unwrap();
    (
        rnum::sum(v.annual_mean_nr.iter().copied()),
        rnum::sum(v.mean_biomass_ton.unwrap().iter().copied()),
        VpaFmVec {
            mid_lengths,
            fm: v.fm_calc,
        },
    )
}

#[test]
fn equals_the_vpa_of_each_resample() {
    // test-bootstrap-assessment.R, "VPA with boot equals the VPA of each resample". The upper
    // limits are 2, ..., 7: Linf = 5.9 makes the class up to floor(5.9) = 5 the plus group
    // (two classes merged into it), 6.2 the class up to 6, 7 and 9 none (Linf is not below 7)
    let linf = [5.9, 6.2, 7.0, 9.0];
    let merged = [Some(2), Some(1), None, None];
    let lfq = lfq();
    let res = vpa_boot(&lfq, &boot(&linf), &options(4)).unwrap();
    assert_eq!(res.resamples.len(), 4);
    for (x, r) in res.resamples.iter().enumerate() {
        #[allow(clippy::cast_possible_truncation, clippy::cast_possible_wrap)]
        let catch = catch_of(&lfq, x as i32 + 1, None);
        let (n, b, fm_vec) = vpa_of(&catch, merged[x], linf[x]);
        assert_eq!(r.plus_group, Some(merged[x].is_some()));
        assert_eq!(r.n, n);
        assert_eq!(r.b, b);
        assert_eq!(r.fm_vec.as_ref(), Some(&fm_vec));
        assert_eq!(r.skip, None);
        // VPA's warning for no catch_unit is muffled
        assert!(r.warnings.is_empty());
    }
    assert_eq!(res.resamples[0].fm_vec.as_ref().unwrap().fm.len(), 4);
    assert_eq!(res.resamples[3].fm_vec.as_ref().unwrap().fm.len(), 6);
    // the terminal F is the resample's FM
    assert_eq!(res.resamples[2].fm_vec.as_ref().unwrap().fm[5], 0.8);

    // bootAddPars: bootUniSummary of N and B
    let n: Vec<f64> = res.resamples.iter().map(|r| r.n).collect();
    let b: Vec<f64> = res.resamples.iter().map(|r| r.b).collect();
    assert_eq!(res.n, boot_uni_summary(&n, 95.0));
    assert_eq!(res.b, boot_uni_summary(&b, 95.0));
    assert!(!res.non_integer_catch);
    assert_eq!(res.skip_warning(), None);
    assert!(res.r_warnings().is_empty());
}

#[test]
fn landings_raise_each_resample() {
    // test-bootstrap-assessment.R, "VPA with boot and landings raises each resample": the
    // sample weights are estimated again from each resample (a few hundred kg here)
    let landings = [10_000.0, 20_000.0, 15_000.0];
    let lfq = lfq();
    let options = VpaBootOptions {
        landings: Some(VpaBootLandings {
            landings: landings.to_vec().into(),
            ..VpaBootLandings::default()
        }),
        ..options(2)
    };
    let res = vpa_boot(&lfq, &boot(&[5.9, 9.0]), &options).unwrap();
    let plain = vpa_boot(&lfq, &boot(&[5.9, 9.0]), &self::options(2)).unwrap();
    for (x, (r, merged)) in res.resamples.iter().zip([Some(2), None]).enumerate() {
        #[allow(clippy::cast_possible_truncation, clippy::cast_possible_wrap)]
        let catch = catch_of(&lfq, x as i32 + 1, Some(&landings));
        let (n, b, fm_vec) = vpa_of(&catch, merged, [5.9, 9.0][x]);
        assert_eq!((r.n, r.b), (n, b));
        assert_eq!(r.fm_vec.as_ref(), Some(&fm_vec));
        assert!(r.n > plain.resamples[x].n);
    }
}

#[test]
fn catch_cor_fac_multiplies_the_samples() {
    let lfq = lfq();
    let boot = boot(&[5.9, 9.0]);
    let plain = vpa_boot(&lfq, &boot, &options(2)).unwrap();
    let with = |catch_cor_fac: &[f64]| {
        vpa_boot(
            &lfq,
            &boot,
            &VpaBootOptions {
                catch_cor_fac: catch_cor_fac.to_vec(),
                ..options(2)
            },
        )
    };
    // a factor of 2 doubles every number, exactly; F at length is the same
    let doubled = with(&[2.0]).unwrap();
    for (d, p) in doubled.resamples.iter().zip(&plain.resamples) {
        assert_eq!(d.n, 2.0 * p.n);
        assert_eq!(d.b, 2.0 * p.b);
        assert_eq!(d.fm_vec, p.fm_vec);
    }
    // one factor per sample
    assert_eq!(with(&[2.0, 2.0, 2.0]).unwrap(), doubled);
    assert_ne!(with(&[2.0, 1.0, 2.0]).unwrap(), doubled);
    // if(!is.na(catch_corFac[1])): a first factor of NA is no factor, whatever follows
    assert_eq!(with(&[f64::NAN, 3.0]).unwrap(), plain);
    assert_eq!(with(&[]).unwrap(), plain);
    // neither one value nor one per sample
    assert_eq!(
        with(&[1.0, 2.0]),
        Err(Error::CatchCorFacLength { samples: 3, got: 2 })
    );
    // R computes with a negative factor; LfqData does not hold a negative count
    assert!(matches!(with(&[-1.0]), Err(Error::InvalidCount { .. })));
}

#[test]
fn skips_before_the_resample_is_made() {
    let lfq = lfq();
    let nan = f64::NAN;
    // M is looked at before FM
    let m = [nan, f64::INFINITY, 0.4, 0.4, 0.4, 0.4, nan];
    let fm = [0.8, 0.8, nan, 0.0, -0.5, f64::INFINITY, nan];
    // alba-like data of two years, without yearCombine, and a missing Linf: nothing stops,
    // because no resample is made
    let options = VpaBootOptions::new(m.to_vec(), fm.to_vec(), A, B);
    let res = vpa_boot(&lfq, &boot(&[nan; 7]), &options).unwrap();
    let skips: Vec<_> = res.resamples.iter().map(|r| r.skip.unwrap()).collect();
    assert_eq!(
        skips,
        [
            VpaSkipReason::MNotAvailable,
            VpaSkipReason::MNotAvailable,
            VpaSkipReason::FmNotAvailable,
            VpaSkipReason::FmNotAvailable,
            VpaSkipReason::FmNotAvailable,
            VpaSkipReason::FmNotAvailable,
            VpaSkipReason::MNotAvailable,
        ]
    );
    for r in &res.resamples {
        assert!(r.n.is_nan() && r.b.is_nan());
        assert_eq!(r.fm_vec, None);
        assert_eq!(r.plus_group, None);
    }
    assert!(res.n.median.is_nan() && res.b.max_den.is_nan());
    // table() sorts the reasons
    assert_eq!(
        res.skip_warning().as_deref(),
        Some(
            "VPA: 7 of 7 resamples were skipped (estimates are NA): FM not available or <= 0 (4), M not available (3)."
        )
    );

    // a resample that is not skipped is made, and stops R
    let mut options = options;
    options.nat_mort[6] = 0.4;
    options.fm[6] = 0.8;
    assert_eq!(
        vpa_boot(&lfq, &boot(&[6.0; 7]), &options),
        Err(Error::SeveralYears)
    );
}

#[test]
fn a_failing_vpa_is_skipped_with_its_warnings() {
    let lfq = lfq();
    // Linf = 1.2: the first class (upper limit 2) is nearest floor(1.2) = 1, and the plus
    // group: one class, which stops the VPA but not the cohort analysis
    let boot = boot(&[1.2, 9.0]);
    let res = vpa_boot(&lfq, &boot, &options(2)).unwrap();
    let first = &res.resamples[0];
    assert_eq!(first.skip, Some(VpaSkipReason::VpaFailed));
    assert_eq!(first.plus_group, Some(true));
    assert!(first.n.is_nan() && first.b.is_nan());
    assert_eq!(first.fm_vec, None);
    assert!(first.warnings.is_empty());
    assert_eq!(res.resamples[1].skip, None);
    assert_eq!(
        res.skip_warning().as_deref(),
        Some("VPA: 1 of 2 resamples were skipped (estimates are NA): VPA failed (1).")
    );
    // the summaries are of the other resample
    assert_eq!(res.n.median, res.resamples[1].n);

    // the cohort analysis of one class: its limits are NA, and N and B the sums of nothing
    let ca = vpa_boot(
        &lfq,
        &boot,
        &VpaBootOptions {
            analysis_type: AnalysisType::Ca,
            ..options(2)
        },
    )
    .unwrap();
    let first = &ca.resamples[0];
    assert_eq!(first.skip, None);
    assert_eq!((first.n, first.b), (0.0, 0.0));
    // FM_calc <- M_vec * F_Z / (1 - F_Z), with F_Z the terminal E = F / (F + M)
    let terminal_e = 0.8 / (0.8 + 0.4);
    assert_eq!(
        first.fm_vec,
        Some(VpaFmVec {
            mid_lengths: vec![1.5],
            fm: vec![0.4 * terminal_e / (1.0 - terminal_e)]
        })
    );

    // a catch in weight of one class: its mean body weight is NA, so max() of no catch warns
    // before the VPA stops, and VPA_boot's handler lets the warning through
    let kg = vpa_boot(
        &lfq,
        &boot,
        &VpaBootOptions {
            catch_unit: Some("kg".to_owned()),
            ..options(2)
        },
    )
    .unwrap();
    assert_eq!(kg.resamples[0].skip, Some(VpaSkipReason::VpaFailed));
    assert_eq!(kg.resamples[0].warnings, [VpaWarning::MaxOfNothing]);
    assert_eq!(
        kg.r_warnings(),
        [
            "no non-missing arguments to max; returning -Inf",
            "VPA: 1 of 2 resamples were skipped (estimates are NA): VPA failed (1)."
        ]
    );

    // an unknown catch_unit stops every VPA
    let unknown = vpa_boot(
        &lfq,
        &boot,
        &VpaBootOptions {
            catch_unit: Some("pounds".to_owned()),
            ..options(2)
        },
    )
    .unwrap();
    assert!(
        unknown
            .resamples
            .iter()
            .all(|r| r.skip == Some(VpaSkipReason::VpaFailed))
    );
    assert!(unknown.n.median.is_nan());
}

#[test]
fn counts_that_are_not_whole_numbers_warn() {
    let lfq = lfq();
    let halves = LfqData::new(
        lfq.mid_lengths().to_vec(),
        lfq.dates().to_vec(),
        lfq.catch().mapv(|c| c * 1.5),
    )
    .unwrap();
    let res = vpa_boot(&halves, &boot(&[9.0]), &options(1)).unwrap();
    assert!(res.non_integer_catch);
    assert_eq!(
        res.r_warnings(),
        [
            "The catch in lfq contains non-integer values. VPA with boot resamples the measured fish and requires the sampled numbers of fish, not raised catches or weights."
        ]
    );
}

#[test]
fn year_sel_takes_the_samples_of_a_year() {
    let lfq = lfq();
    let boot = boot(&[9.0]);
    let year = |year_sel: &[i32]| {
        vpa_boot(
            &lfq,
            &boot,
            &VpaBootOptions {
                year_sel: year_sel.to_vec(),
                year_combine: false,
                ..options(1)
            },
        )
    };
    let both = vpa_boot(&lfq, &boot, &options(1)).unwrap();
    let y2020 = year(&[2020]).unwrap();
    let y2021 = year(&[2021]).unwrap();
    assert!(y2020.resamples[0].n < both.resamples[0].n);
    assert!(y2021.resamples[0].n < y2020.resamples[0].n);
    assert_eq!(year(&[1999]), Err(Error::YearsNotInData(vec![1999])));
    assert_eq!(year(&[2020, 2021]), Err(Error::SeveralYears));
}

#[test]
fn stops_where_r_stops() {
    let lfq = lfq();
    let boot2 = boot(&[5.9, 9.0]);
    // no a or b, before anything else
    for (a, b) in [(None, Some(B)), (Some(A), None)] {
        let options = VpaBootOptions { a, b, ..options(2) };
        assert_eq!(
            vpa_boot(&lfq, &boot2, &options),
            Err(Error::VpaMissingLengthWeight)
        );
    }
    // landings with a catch_unit
    let landings = |values: &[f64]| {
        Some(VpaBootLandings {
            landings: values.to_vec().into(),
            ..VpaBootLandings::default()
        })
    };
    let options = VpaBootOptions {
        landings: landings(&[100.0, 200.0, 150.0]),
        catch_unit: Some("'000".to_owned()),
        ..self::options(2)
    };
    assert_eq!(
        vpa_boot(&lfq, &boot2, &options),
        Err(Error::VpaLandingsWithCatchUnit)
    );
    // lfqRaise's stops, at the first resample
    let options = VpaBootOptions {
        landings: landings(&[100.0, 200.0]),
        ..self::options(2)
    };
    assert_eq!(
        vpa_boot(&lfq, &boot2, &options),
        Err(Error::RaiseWrongLength {
            name: "landings",
            by: RaiseBy::Sample,
            groups: 3,
            len: 2
        })
    );
    // a missing Linf: if (NA) at the plus group of the second resample
    assert_eq!(
        vpa_boot(&lfq, &boot(&[5.9, f64::NAN]), &self::options(2)),
        Err(Error::VpaBootPlusGroup { resample: 1 })
    );
    // every fish in one length class: the summed catch has one class, without a width
    let one_class = LfqData::new(
        vec![1.5, 2.5, 3.5],
        vec![date(2020, 2, 1), date(2020, 6, 1)],
        array![[0.0, 0.0], [30.0, 25.0], [0.0, 0.0]],
    )
    .unwrap();
    assert_eq!(
        vpa_boot(&one_class, &boot2, &self::options(2)),
        Err(Error::VpaBootPlusGroup { resample: 0 })
    );
    // binSize with one sample: lfqModify's re-binned catch is a vector
    let one_sample = LfqData::new(
        lfq.mid_lengths().to_vec(),
        vec![date(2020, 2, 1)],
        Array2::from_shape_fn((6, 1), |(i, _)| lfq.catch()[[i, 0]]),
    )
    .unwrap();
    let options = VpaBootOptions {
        bin_size: Some(2.0),
        ..self::options(2)
    };
    assert_eq!(
        vpa_boot(&one_sample, &boot2, &options),
        Err(Error::VectoriseCatchNotMatrix)
    );
}

#[test]
fn the_plus_group_is_read_back_from_15_digits() {
    // binSize = 1.1: mid-lengths 0.55, 1.65, ... of which some have more than 15 significant
    // digits; lfqModify's as.numeric(as.character(plus_group)) is then no mid-length, and R
    // stops outside try()
    let lfq = lfq();
    let options = VpaBootOptions {
        bin_size: Some(1.1),
        ..options(1)
    };
    let stops = (1..=6).any(|i| {
        let linf = f64::from(i) * 1.1 + 0.3;
        matches!(
            vpa_boot(&lfq, &boot(&[linf]), &options),
            Err(Error::PlusGroupNotMidLength(_))
        )
    });
    assert!(stops);
}

#[test]
fn rejects_mortalities_of_another_length() {
    let lfq = lfq();
    let boot = boot(&[5.9, 9.0]);
    let mut options = options(2);
    options.nat_mort.push(0.4);
    assert_eq!(
        vpa_boot(&lfq, &boot, &options),
        Err(Error::NatMortLength {
            resamples: 2,
            got: 3
        })
    );
    options.nat_mort.pop();
    options.fm.pop();
    assert_eq!(
        vpa_boot(&lfq, &boot, &options),
        Err(Error::BootFmLength {
            resamples: 2,
            got: 1
        })
    );
    // no resamples: nothing to analyse, and summaries of nothing
    let none = vpa_boot(&lfq, &[], &self::options(0)).unwrap();
    assert!(none.resamples.is_empty() && none.n.median.is_nan());
}
