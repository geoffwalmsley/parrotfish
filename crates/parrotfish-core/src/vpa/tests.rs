//! Unit tests of `VPA`: hand-worked examples, the R behaviours kept and R's stops. The R
//! reference cases (`reference/cases/vpa.csv`) check the rest against R.

#![allow(clippy::float_cmp)] // the hand-worked values are computed with R's operations

use ndarray::array;

use super::*;

fn params(m: &[f64]) -> VpaParams {
    VpaParams {
        m: m.to_vec(),
        a: Some(0.01),
        b: Some(3.0),
        linf: Some(50.0),
        k: Some(0.3),
    }
}

fn options(analysis_type: AnalysisType) -> VpaOptions {
    VpaOptions {
        analysis_type,
        catch_unit: Some("'000".to_owned()),
        ..VpaOptions::with_terminal_e(0.5)
    }
}

const AGES: [&str; 3] = ["1", "2", "3+"];

#[test]
fn pope_cohort_analysis_by_hand() {
    let catch = [100.0, 50.0, 20.0];
    let res = vpa_age(
        AgeClasses::Labels(&AGES),
        Catch::Vector(&catch),
        &params(&[0.2]),
        &options(AnalysisType::Ca),
    )
    .unwrap();
    assert_eq!(res.classes_num, [1.0, 2.0, 3.0]);
    assert_eq!(res.catch_cohort.as_deref(), Some(&catch[..]));
    let c = [100_000.0, 50_000.0, 20_000.0];
    assert_eq!(res.catch_numbers, c);
    // plus group: N(3) = C(3) / E; N(t) = (N(t + 1) exp(M/2) + C(t)) exp(M/2)
    let h = rnum::c_exp(0.2 / 2.0);
    let n3 = c[2] / 0.5;
    let n2 = (n3 * h + c[1]) * h;
    let n1 = (n2 * h + c[0]) * h;
    assert_eq!(res.survivors_l1, [n1, n2, n3]);
    assert_eq!(res.survivors_l2, [n2, n3, 0.0]);
    // F(t) = log(N(t) / N(t + 1)) - M; the last F = M E / (1 - E)
    let f_last = 0.2 * 0.5 / (1.0 - 0.5);
    assert_eq!(
        res.fm_calc,
        [
            rnum::c_log(n1 / n2) - 0.2,
            rnum::c_log(n2 / n3) - 0.2,
            f_last
        ]
    );
    assert_eq!(
        res.z,
        [0.2 + res.fm_calc[0], 0.2 + res.fm_calc[1], 0.2 + f_last]
    );
    assert_eq!(
        res.annual_mean_nr,
        [
            (n2 - n1).abs() / res.z[0],
            (n3 - n2).abs() / res.z[1],
            n3 / res.z[2]
        ]
    );
    assert_eq!(res.nat_loss, [n1 - n2 - c[0], n2 - n3 - c[1], n3 - c[2]]);
    assert!(res.mean_body_weight.is_none());
    assert!(res.warnings.is_empty() && res.messages.is_empty());
}

#[test]
fn vpa_solves_the_catch_equation() {
    let catch = [100.0, 50.0, 20.0];
    let res = vpa_age(
        AgeClasses::Labels(&AGES),
        Catch::Vector(&catch),
        &params(&[0.2]),
        &options(AnalysisType::Vpa),
    )
    .unwrap();
    // C(t) / N(t + 1) = F / Z (exp(Z) - 1), to optimise()'s tolerance
    for t in 0..2 {
        let (f, z) = (res.fm_calc[t], res.z[t]);
        let lhs = res.catch_numbers[t] / res.survivors_l1[t + 1];
        assert!(
            (f / z * (rnum::c_exp(z) - 1.0) - lhs).abs() < 1e-3,
            "age {t}"
        );
        assert_eq!(
            res.survivors_l1[t],
            res.survivors_l1[t + 1] * rnum::c_exp(z)
        );
    }
    // the old algorithm solves it to 1e-7, optimise() to its tolerance (2^-13)
    let old = vpa_age(
        AgeClasses::Labels(&AGES),
        Catch::Vector(&catch),
        &params(&[0.2]),
        &VpaOptions {
            algorithm: Algorithm::Old,
            ..options(AnalysisType::Vpa)
        },
    )
    .unwrap();
    for t in 0..2 {
        assert!(
            (old.fm_calc[t] - res.fm_calc[t]).abs() < DEFAULT_TOL,
            "age {t}"
        );
    }
}

#[test]
fn jones_length_cohort_analysis_by_hand() {
    let mid = [10.0, 20.0, 30.0];
    let catch = [300.0, 200.0, 100.0];
    let p = params(&[0.2]);
    let res = vpa_length(&mid, Catch::Vector(&catch), &p, &options(AnalysisType::Ca)).unwrap();
    // class limits 5-15, 15-25, 25-Linf (plus group)
    let lower = [5.0, 15.0, 25.0];
    let upper = [15.0, 25.0, 50.0];
    let w: Vec<f64> = (0..3)
        .map(|i| 0.01 * rnum::pow((lower[i] + upper[i]) / 2.0, 3.0))
        .collect();
    assert_eq!(res.mean_body_weight.as_deref(), Some(&w[..]));
    let c: Vec<f64> = catch.iter().map(|c| c * 1000.0).collect();
    // H = ((Linf - L1) / (Linf - L2))^(M / 2K)
    let h = |i: usize| rnum::pow((50.0 - lower[i]) / (50.0 - upper[i]), 0.2 / (2.0 * 0.3));
    let n3 = c[2] / 0.5;
    let n2 = (n3 * h(1) + c[1]) * h(1);
    let n1 = (n2 * h(0) + c[0]) * h(0);
    assert_eq!(res.survivors_l1, [n1, n2, n3]);
    // F/Z = C / (N(L1) - N(L2)); F = M (F/Z) / (1 - F/Z)
    let fz = [c[0] / (n2 - n1).abs(), c[1] / (n3 - n2).abs(), 0.5];
    let f: Vec<f64> = fz.iter().map(|fz| 0.2 * fz / (1.0 - fz)).collect();
    assert_eq!(res.fm_calc, f);
    let yield_ton: Vec<f64> = (0..3).map(|i| c[i] * w[i] / 1000.0).collect();
    assert_eq!(res.yield_ton.as_deref(), Some(&yield_ton[..]));
}

#[test]
fn jones_last_fishing_mortality_is_not_terminal_f() {
    // R takes the last F of Jones' cohort analysis from E = F / (F + M), as M E / (1 - E)
    let mid = [10.0, 20.0, 30.0];
    let catch = [300.0, 200.0, 100.0];
    let opts = VpaOptions {
        analysis_type: AnalysisType::Ca,
        catch_unit: Some("'000".to_owned()),
        ..VpaOptions::with_terminal_f(0.3)
    };
    let res = vpa_length(&mid, Catch::Vector(&catch), &params(&[0.28]), &opts).unwrap();
    let e = 0.3 / (0.3 + 0.28);
    assert_eq!(res.fm_calc[2], 0.28 * e / (1.0 - e));
    // the VPA keeps terminalF
    let vpa = vpa_length(
        &mid,
        Catch::Vector(&catch),
        &params(&[0.28]),
        &VpaOptions {
            analysis_type: AnalysisType::Vpa,
            ..opts
        },
    )
    .unwrap();
    assert_eq!(vpa.fm_calc[2], 0.3);
}

#[test]
fn real_cohort_takes_terminal_values_before_the_cut() {
    // 4 ages, a 3 x 3 catch matrix: the cohort on the diagonal has 3 ages, but terminalF is
    // taken from the fourth M
    let catch = array![
        [10.0, 1.0, 1.0],
        [1.0, 8.0, 1.0],
        [1.0, 1.0, 5.0],
        [1.0, 1.0, 1.0]
    ];
    let ages = ["0", "1", "2", "3"];
    let res = vpa_age(
        AgeClasses::Labels(&ages),
        Catch::Matrix(catch.view()),
        &params(&[0.4, 0.3, 0.2, 0.1]),
        &VpaOptions {
            analysis_type: AnalysisType::Ca,
            ..VpaOptions::with_terminal_e(0.5)
        },
    )
    .unwrap();
    assert_eq!(res.classes_num, [0.0, 1.0, 2.0]);
    assert_eq!(res.catch_cohort.as_deref(), Some(&[10.0, 8.0, 5.0][..]));
    assert_eq!(res.fm_calc[2], 0.1 * 0.5 / (1.0 - 0.5));
    assert_eq!(res.z[2], 0.2 + res.fm_calc[2]);
    assert_eq!(
        res.warnings,
        [VpaWarning::CohortLength, VpaWarning::CatchUnitMissing]
    );
    assert_eq!(res.messages, [VpaMessage::RealCohort]);
}

#[test]
fn a_single_class() {
    // (n - 1):1 is 0:1: the cohort analysis overwrites the survivors of the one class with NA
    let res = vpa_age(
        AgeClasses::Labels(&["3"]),
        Catch::Vector(&[100.0]),
        &params(&[0.2]),
        &options(AnalysisType::Ca),
    )
    .unwrap();
    assert!(res.survivors_l1[0].is_nan() && res.fm_calc[0].is_nan());
    assert_eq!(res.survivors_l2, [0.0]);
    for (algorithm, optimise) in [(Algorithm::New, true), (Algorithm::Old, false)] {
        let err = vpa_age(
            AgeClasses::Labels(&["3"]),
            Catch::Vector(&[100.0]),
            &params(&[0.2]),
            &VpaOptions {
                algorithm,
                ..options(AnalysisType::Vpa)
            },
        )
        .unwrap_err();
        assert_eq!(err, Error::VpaOneClass { optimise });
    }
}

#[test]
fn missing_catch() {
    let ages = ["0", "1", "2", "3"];
    // no catch at all: the age-based analyses stop
    let none = [f64::NAN; 4];
    let err = vpa_age(
        AgeClasses::Labels(&ages),
        Catch::Vector(&none),
        &params(&[0.2]),
        &options(AnalysisType::Ca),
    )
    .unwrap_err();
    assert_eq!(err, Error::VpaNoCatch);
    // Jones' cohort analysis does not use lastLengthClass: NA, with max()'s warning
    let res = vpa_length(
        &[10.0, 20.0, 30.0, 40.0],
        Catch::Vector(&none),
        &params(&[0.2]),
        &options(AnalysisType::Ca),
    )
    .unwrap();
    assert!(res.fm_calc[..3].iter().all(|f| f.is_nan()));
    assert_eq!(res.warnings, [VpaWarning::MaxOfNothing]);
    // one missing: optimise() of NA values, which R replaces by DBL_MAX, warning each time
    let catch = [100.0, f64::NAN, 50.0, 20.0];
    let res = vpa_age(
        AgeClasses::Labels(&ages),
        Catch::Vector(&catch),
        &params(&[0.2]),
        &options(AnalysisType::Vpa),
    )
    .unwrap();
    assert!(res.warnings.len() > 1);
    assert!(res.warnings.iter().all(|w| *w == VpaWarning::OptimizeNaN));
    // the old algorithm's if (NA) stops
    let err = vpa_age(
        AgeClasses::Labels(&ages),
        Catch::Vector(&catch),
        &params(&[0.2]),
        &VpaOptions {
            algorithm: Algorithm::Old,
            ..options(AnalysisType::Vpa)
        },
    )
    .unwrap_err();
    assert_eq!(err, Error::VpaMissingCondition);
}

#[test]
fn old_algorithm_stops_below_ten() {
    // no F up to 10 solves the equation: F ends one step of 1e-7 below 10
    let f = old_algorithm(1e9, 0.2, None).unwrap();
    assert!(f < 10.0 && f > 10.0 - 2e-7, "{f}");
    // R's length-based RHS multiplies the exponential by dt: F / Z (exp(Z) dt - 1)
    let (lhs, m, dt) = (0.4, 0.2, 1.5);
    let f = old_algorithm(lhs, m, Some(dt)).unwrap();
    let rhs = |f: f64| (f / (f + m)) * (rnum::c_exp(f + m) * dt - 1.0);
    assert!(rhs(f) <= lhs && rhs(f + 1e-7) >= lhs - 1e-12, "{f}");
    // M = 0: 0/0 at F = 0 stops
    assert_eq!(
        old_algorithm(0.5, 0.0, None).unwrap_err(),
        Error::VpaMissingCondition
    );
}

#[test]
fn seq_by_follows_r() {
    let x: Vec<f64> = seq_by(0.0, 10.0, 0.1).collect();
    assert_eq!(x.len(), 101);
    assert_eq!(x[3], 0.0 + 3.0 * 0.1);
    assert_eq!(x[100], 10.0);
    let x: Vec<f64> = seq_by(9.9, 10.0, 0.01).collect();
    assert_eq!(x.len(), 11);
    assert_eq!(*x.last().unwrap(), 10.0); // pmin(x, to)
}

#[test]
fn r_colon_counts_down_through_zero() {
    assert_eq!(r_colon(3, 1).collect::<Vec<_>>(), [3, 2, 1]);
    assert_eq!(r_colon(0, 1).collect::<Vec<_>>(), [0, 1]);
    assert_eq!(r_colon(1, 0).collect::<Vec<_>>(), [1, 0]);
}

#[test]
fn check_terminal_follows_r() {
    let mut w = Vec::new();
    assert_eq!(
        check_terminal(None, Some(f64::NAN), &mut w).unwrap_err(),
        Error::VpaNoTerminal
    );
    assert_eq!(
        check_terminal(Some(0.0), None, &mut w).unwrap_err(),
        Error::VpaTerminalFNotPositive
    );
    // terminalF <= 0 stops before the warning for both
    assert_eq!(
        check_terminal(Some(-1.0), Some(0.5), &mut w).unwrap_err(),
        Error::VpaTerminalFNotPositive
    );
    assert_eq!(
        check_terminal(None, Some(1.0), &mut w).unwrap_err(),
        Error::VpaTerminalEOutOfRange
    );
    assert_eq!(
        check_terminal(Some(f64::INFINITY), None, &mut w).unwrap_err(),
        Error::VpaTerminalNotFinite { name: "terminalF" }
    );
    // terminalE is checked for finiteness even when terminalF wins
    assert_eq!(
        check_terminal(Some(0.3), Some(f64::NEG_INFINITY), &mut w).unwrap_err(),
        Error::VpaTerminalNotFinite { name: "terminalE" }
    );
    assert!(w.is_empty());
    assert!(matches!(
        check_terminal(Some(0.3), Some(0.5), &mut w),
        Ok(Terminal::F(f)) if f == 0.3
    ));
    assert_eq!(w, [VpaWarning::BothTerminal]);
}

#[test]
fn stops() {
    let catch = [100.0, 50.0, 20.0];
    let age = |p: &VpaParams, o: &VpaOptions| {
        vpa_age(AgeClasses::Labels(&AGES), Catch::Vector(&catch), p, o).unwrap_err()
    };
    let mut p = params(&[0.2]);
    p.b = None;
    assert_eq!(
        age(&p, &options(AnalysisType::Ca)),
        Error::VpaMissingLengthWeight
    );
    assert_eq!(
        age(&params(&[]), &options(AnalysisType::Ca)),
        Error::VpaMissingM
    );
    for unit in ["kg", "Tonnes"] {
        let o = VpaOptions {
            catch_unit: Some(unit.to_owned()),
            ..options(AnalysisType::Ca)
        };
        assert_eq!(age(&params(&[0.2]), &o), Error::VpaCatchInWeightForAges);
    }
    let o = VpaOptions {
        catch_unit: Some("lbs".to_owned()),
        ..options(AnalysisType::Ca)
    };
    assert_eq!(
        age(&params(&[0.2]), &o),
        Error::UnknownCatchUnit {
            unit: "lbs".to_owned(),
            ages: true
        }
    );
    let o = VpaOptions {
        catch_columns: Some(vec![0]),
        ..options(AnalysisType::Ca)
    };
    assert_eq!(age(&params(&[0.2]), &o), Error::CatchColumnsWithVector);

    let mid = [10.0, 20.0, 30.0];
    let length = |p: &VpaParams, o: &VpaOptions, catch: Catch<'_>| {
        vpa_length(&mid, catch, p, o).unwrap_err()
    };
    let o = options(AnalysisType::Vpa);
    assert_eq!(
        length(&params(&[0.2]), &o, Catch::Vector(&catch[..2])),
        Error::CatchLengthMismatch {
            classes: 3,
            catch: 2
        }
    );
    let m = array![[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]];
    assert_eq!(
        length(&params(&[0.2]), &o, Catch::Matrix(m.view())),
        Error::VpaCatchMatrixWithoutColumns
    );
    let mut p = params(&[0.2]);
    p.linf = None;
    assert_eq!(
        length(&p, &o, Catch::Vector(&catch)),
        Error::VpaMissingLinf { plus_group: true }
    );
    let noplus = VpaOptions {
        plus_group: false,
        ..o.clone()
    };
    assert_eq!(
        length(&p, &noplus, Catch::Vector(&catch)),
        Error::VpaMissingLinf { plus_group: false }
    );
    let mut p = params(&[0.2]);
    p.k = None;
    assert_eq!(length(&p, &o, Catch::Vector(&catch)), Error::VpaMissingK);
    // one class without plus group: no class width, so if (NA > Linf) stops
    assert_eq!(
        vpa_length(&[30.0], Catch::Vector(&[10.0]), &params(&[0.2]), &noplus).unwrap_err(),
        Error::VpaMissingCondition
    );
}

#[test]
fn lw_unit_g_divides_a() {
    let mid = [10.0, 20.0, 30.0];
    let catch = [300.0, 200.0, 100.0];
    let kg = vpa_length(
        &mid,
        Catch::Vector(&catch),
        &params(&[0.2]),
        &options(AnalysisType::Ca),
    )
    .unwrap();
    let mut p = params(&[0.2]);
    p.a = Some(10.0);
    let g = vpa_length(
        &mid,
        Catch::Vector(&catch),
        &p,
        &VpaOptions {
            lw_unit: LwUnit::G,
            ..options(AnalysisType::Ca)
        },
    )
    .unwrap();
    assert_eq!(kg, g);
}

#[test]
fn classes_above_linf_warn() {
    // without a plus group, the classes above Linf = 28 make log() of negative numbers: R warns
    // for t_L2 and dt, and prints its message
    let mid = [10.0, 20.0, 30.0];
    let mut p = params(&[0.2]);
    p.linf = Some(28.0);
    let res = vpa_length(
        &mid,
        Catch::Vector(&[300.0, 200.0, 100.0]),
        &p,
        &VpaOptions {
            plus_group: false,
            ..options(AnalysisType::Ca)
        },
    )
    .unwrap();
    assert_eq!(
        res.warnings,
        [VpaWarning::NaNsProduced, VpaWarning::NaNsProduced]
    );
    assert_eq!(res.messages, [VpaMessage::UpperAboveLinf]);
}

#[test]
fn mid_lengths_go_through_fifteen_digits() {
    // as.character(0.1 + 0.2) is "0.3"
    let res = vpa_length(
        &[0.1 + 0.2, 0.5, 0.7],
        Catch::Vector(&[300.0, 200.0, 100.0]),
        &params(&[0.2]),
        &options(AnalysisType::Ca),
    )
    .unwrap();
    assert_eq!(res.classes_num[0], 0.3);
}

#[test]
fn m_of_another_length_takes_the_first() {
    let res = vpa_age(
        AgeClasses::Labels(&AGES),
        Catch::Vector(&[100.0, 50.0, 20.0]),
        &params(&[0.3, 0.2]),
        &options(AnalysisType::Ca),
    )
    .unwrap();
    assert_eq!(res.z[2] - res.fm_calc[2], 0.3);
    assert_eq!(res.messages, [VpaMessage::MLengthMismatch]);
}

// ---- landings (lfqRaise) ----------------------------------------------------------------------

fn date(y: i32, m: u32, d: u32) -> NaiveDate {
    NaiveDate::from_ymd_opt(y, m, d).unwrap()
}

/// test-lfqRaise.R's toy data (W = 0.01 L^3 kg: 10 and 80 kg per fish) raised to 1000 and 200
/// kg: factors 10 and 5.
fn landings_options(dates: Vec<NaiveDate>) -> VpaOptions {
    VpaOptions {
        analysis_type: AnalysisType::Ca,
        landings: Some(VpaLandings {
            landings: vec![1000.0, 200.0].into(),
            dates: Some(dates),
            ..VpaLandings::default()
        }),
        ..VpaOptions::with_terminal_e(0.5)
    }
}

#[test]
fn landings_raise_and_sum_the_samples_of_a_year() {
    let mid = [10.0, 20.0];
    let catch = array![[2.0, 4.0], [1.0, 0.0]];
    let p = params(&[0.2]);
    let opts = landings_options(vec![date(2020, 3, 1), date(2020, 6, 1)]);
    let res = vpa_length(&mid, Catch::Matrix(catch.view()), &p, &opts).unwrap();
    // raised [[20, 20], [10, 0]], one year: the catch vector [40, 10], in numbers, without
    // the catch_unit warning
    let raised = [40.0, 10.0];
    let plain = vpa_length(
        &mid,
        Catch::Vector(&raised),
        &p,
        &VpaOptions {
            landings: None,
            ..opts.clone()
        },
    )
    .unwrap();
    assert_eq!(plain.warnings, [VpaWarning::CatchUnitMissing]);
    assert!(res.warnings.is_empty());
    assert_eq!(res.catch_numbers, raised);
    assert_eq!(res.fm_calc, plain.fm_calc);
    assert_eq!(res.survivors_l1, plain.survivors_l1);
    let raising = res.raising.unwrap();
    assert_eq!(raising.group, ["2020-03-01", "2020-06-01"]);
    assert_eq!(raising.factor, [10.0, 5.0]);
    assert!(plain.raising.is_none());
}

#[test]
fn landings_of_two_years_give_a_matrix_of_the_years() {
    let mid = [10.0, 20.0];
    let catch = array![[2.0, 4.0], [1.0, 0.0]];
    let p = params(&[0.2]);
    // the second sample is the earlier year: the columns are the years sorted
    let opts = landings_options(vec![date(2021, 3, 1), date(2020, 6, 1)]);
    assert_eq!(
        vpa_length(&mid, Catch::Matrix(catch.view()), &p, &opts),
        Err(Error::VpaCatchMatrixWithoutColumns)
    );
    let first_year = VpaOptions {
        catch_columns: Some(vec![0]),
        ..opts
    };
    let res = vpa_length(&mid, Catch::Matrix(catch.view()), &p, &first_year).unwrap();
    assert_eq!(res.catch_numbers, [20.0, 0.0]);
}

#[test]
fn landings_stops() {
    let mid = [10.0, 20.0];
    let catch = array![[2.0, 4.0], [1.0, 0.0]];
    let p = params(&[0.2]);
    let opts = landings_options(vec![date(2020, 3, 1), date(2020, 6, 1)]);
    // checkTerminal first, then the landings for age data
    let ages = ["1", "2"];
    assert_eq!(
        vpa_age(
            AgeClasses::Labels(&ages),
            Catch::Matrix(catch.view()),
            &p,
            &VpaOptions {
                terminal_e: None,
                ..opts.clone()
            }
        ),
        Err(Error::VpaNoTerminal)
    );
    assert_eq!(
        vpa_age(
            AgeClasses::Labels(&ages),
            Catch::Matrix(catch.view()),
            &p,
            &opts
        ),
        Err(Error::VpaLandingsForAges)
    );
    // no catch_unit with landings, before lfqRaise's stops
    let with_unit = VpaOptions {
        catch_unit: Some("kg".to_owned()),
        ..opts.clone()
    };
    assert_eq!(
        vpa_length(&mid, Catch::Matrix(catch.view()), &p, &with_unit),
        Err(Error::VpaLandingsWithCatchUnit)
    );
    // lfqRaise stops before VPA's own checks: no a and b
    let no_ab = VpaParams {
        a: None,
        b: None,
        ..p.clone()
    };
    assert_eq!(
        vpa_length(&mid, Catch::Matrix(catch.view()), &no_ab, &opts),
        Err(Error::RaiseMissingLengthWeight)
    );
    // with measured sample weights lfqRaise needs no a and b, but VPA does
    let mut weighed = opts;
    if let Some(landings) = weighed.landings.as_mut() {
        landings.sample_weight = Some(vec![100.0, 40.0].into());
    }
    assert_eq!(
        vpa_length(&mid, Catch::Matrix(catch.view()), &no_ab, &weighed),
        Err(Error::VpaMissingLengthWeight)
    );
}
