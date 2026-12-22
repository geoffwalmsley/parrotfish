//! The `elefansa` family: `ELEFAN_SA` (`R/ELEFAN_SA.R`) with `maxit` and no time limit
//! (`reference/cases/elefansa.csv`).
//!
//! R's GenSA always seeds its generator with [`GENSA_SEED`], so a run with that seed replays R's
//! run: the single-run cases compare every score of the search (`scoreTrace`), the parameters,
//! `Rn_max`, `phiL`, `ncohort`, `agemax` and the number of evaluations at `EXACT` (`PATH` on a
//! platform not measured, `gensa::REPLAYS_R`), and R's errors.
//!
//! The cases with `starts` (decision C of #10) are 20 runs from random starting values each,
//! at `maxit = 1000`. The parity run replays the first start of each at `EXACT`;
//! [`elefan_sa_matches_r_statistically`] (`#[ignore]`d: minutes in a release build) runs all
//! 60 with other seeds and checks the acceptance rule of TECHNICAL.md, "ELEFAN_SA".

use std::fs;
use std::path::Path;

use parrotfish_core::LfqData;
use parrotfish_core::elefan::{ElefanSa, ElefanSaOptions, SaParams, elefan_sa};
use parrotfish_core::gensa::GENSA_SEED;
use parrotfish_core::rrandom::RRng;

use crate::gensa::{Input, PathCompare, read_rows};
use crate::{Case, Checked, compare_error, parse_r_number, r_conditions};

/// The data, and `ELEFAN_SA`'s arguments, of a case (`input.csv`, `options.csv`, `par.csv`).
fn read_case(case: &Case, dir: &Path) -> Result<(LfqData, ElefanSaOptions), String> {
    let input = fs::read_to_string(dir.join("input.csv")).map_err(|e| e.to_string())?;
    let lfq = LfqData::from_csv_str(&input).map_err(|e| format!("input.csv: {e}"))?;
    let o = Input::read(&dir.join("options.csv"))?;
    let flag = |name: &str| -> Result<Option<bool>, String> {
        match o.text(name) {
            None => Ok(None),
            Some("TRUE") => Ok(Some(true)),
            Some("FALSE") => Ok(Some(false)),
            Some(v) => Err(format!("options.csv: {name} = {v}")),
        }
    };
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // whole and small
    let mut options = ElefanSaOptions {
        seasonalised: flag("seasonalised")?.unwrap_or(false),
        sa_time: None,
        maxit: o.number("maxit")?.map(|v| v as u32),
        nb_stop_improvement: o.number("nb_stop_improvement")?.map(|v| v as i32),
        ma: o.number("MA")?.ok_or("options.csv: no MA")? as usize,
        addl_sqrt: flag("addl_sqrt")?.unwrap_or(false),
        agemax: o.number("agemax")?,
        seed: GENSA_SEED,
        ..ElefanSaOptions::default()
    };
    if let Some(t) = o.number("SA_temp")? {
        options.sa_temp = t;
    }
    if let Some(f) = flag("flagging_out")? {
        options.flagging_out = f;
    }
    if case.get("init_par") == "NULL" {
        options.init_par = SaParams::none();
    }
    let text = fs::read_to_string(dir.join("par.csv")).map_err(|e| e.to_string())?;
    for line in text.lines().skip(1) {
        let cells: Vec<&str> = line.split(',').collect();
        let [which, linf, k, t_anchor, c, ts] = cells[..] else {
            return Err(format!("par.csv: '{line}'"));
        };
        let p = |v: &str| -> Result<Option<f64>, String> {
            if v.is_empty() {
                Ok(None)
            } else {
                parse_r_number(v).map(Some)
            }
        };
        let params = SaParams {
            linf: p(linf)?,
            k: p(k)?,
            t_anchor: p(t_anchor)?,
            c: p(c)?,
            ts: p(ts)?,
        };
        match which {
            "init_par" => options.init_par = params,
            "low_par" => options.low_par = params,
            "up_par" => options.up_par = params,
            other => return Err(format!("par.csv: row {other}")),
        }
    }
    Ok((lfq, options))
}

/// One row of `runs.csv`.
pub(crate) struct Run {
    /// The starting values ELEFAN_SA used: Linf, K, t_anchor, C, ts.
    pub init: [f64; 5],
    /// Linf, K, t_anchor, C, ts (NaN when not fitted), phiL, Rn_max, ncohort, agemax,
    /// evaluations.
    pub result: [f64; 10],
}

fn read_runs(dir: &Path) -> Result<Vec<Run>, String> {
    read_rows(&dir.join("runs.csv"))?
        .into_iter()
        .map(|r| {
            // start, init x5, Linf, K, t_anchor, C, ts, phiL, Rn_max, ncohort, agemax, evaluations
            if r.len() != 16 {
                return Err(format!("runs.csv: {} columns", r.len()));
            }
            Ok(Run {
                init: r[1..6].try_into().unwrap(),
                result: r[6..16].try_into().unwrap(),
            })
        })
        .collect()
}

/// The same values as a row of `runs.csv`, in its order.
#[allow(clippy::cast_precision_loss)]
fn result_row(fit: &ElefanSa) -> [f64; 10] {
    let (c, ts) = if fit.seasonalised {
        (fit.par.c, fit.par.ts)
    } else {
        (f64::NAN, f64::NAN)
    };
    [
        fit.par.linf,
        fit.par.k,
        fit.par.t_anchor,
        c,
        ts,
        fit.phi_l,
        fit.rn_max,
        fit.ncohort as f64,
        fit.agemax,
        fit.score_trace.len() as f64,
    ]
}

const RESULT_NAMES: [&str; 10] = [
    "Linf",
    "K",
    "t_anchor",
    "C",
    "ts",
    "phiL",
    "Rn_max",
    "ncohort",
    "agemax",
    "evaluations",
];

/// The options of a run of a case with `starts`: R's starting values, and a seed.
fn from_start(options: &ElefanSaOptions, run: &Run, seed: u32) -> ElefanSaOptions {
    let seasonalised = options.seasonalised;
    let i = &run.init;
    ElefanSaOptions {
        init_par: SaParams {
            linf: Some(i[0]),
            k: Some(i[1]),
            t_anchor: Some(i[2]),
            c: seasonalised.then_some(i[3]),
            ts: seasonalised.then_some(i[4]),
        },
        seed,
        ..options.clone()
    }
}

/// The result of a run against R's: the parameters, `phiL` and `Rn_max` at `EXACT` or
/// `PATH` ([`PathCompare`]), the cohorts, `agemax` and the number of evaluations exactly.
fn compare_result(cmp: &mut PathCompare, fit: &ElefanSa, run: &Run) {
    let rust = result_row(fit);
    for (i, ((name, a), b)) in RESULT_NAMES.iter().zip(rust).zip(run.result).enumerate() {
        if i < 7 {
            cmp.close(name, a, b);
        } else {
            cmp.exact(name, a, b);
        }
    }
}

pub(crate) fn check_elefansa(case: &Case, dir: &Path) -> Result<Checked, String> {
    let (lfq, mut options) = read_case(case, dir)?;
    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return compare_error(elefan_sa(&lfq, &options), &r_error);
    }
    let runs = read_runs(dir)?;
    let run = runs.first().ok_or("runs.csv: no runs")?;
    let starts = !case.get("starts").is_empty();
    if starts {
        options = from_start(&options, run, GENSA_SEED);
    }
    let fit = elefan_sa(&lfq, &options).map_err(|e| format!("Rust fails ({e}), R does not"))?;

    let mut cmp = PathCompare::default();
    if !starts {
        let trace = read_rows(&dir.join("trace.csv"))?;
        // the first evaluation is at the starting values ELEFAN_SA used
        let n = if options.seasonalised { 5 } else { 3 };
        for (name, (a, b)) in RESULT_NAMES
            .iter()
            .zip(run.init.iter().zip(&trace[0]))
            .take(n)
        {
            cmp.exact(&format!("starting {name}"), *a, *b);
        }
        let r_scores: Vec<Vec<f64>> = trace.iter().map(|r| vec![r[5]]).collect();
        let rust_scores: Vec<Vec<f64>> = fit.score_trace.iter().map(|&s| vec![s]).collect();
        cmp.trace(&rust_scores, &r_scores);
    }
    compare_result(&mut cmp, &fit, run);
    cmp.finish(format!(
        "Rn_max {:.4}, {} evaluations{}{warnings}",
        fit.rn_max,
        fit.score_trace.len(),
        if starts { " (start 1)" } else { "" }
    ))
}

/// The median, as R's `median()`: the mean of the two middle values of an even count.
fn median(v: &[f64]) -> f64 {
    let mut s = v.to_vec();
    s.sort_by(f64::total_cmp);
    let n = s.len();
    if n % 2 == 1 {
        s[n / 2]
    } else {
        f64::midpoint(s[n / 2 - 1], s[n / 2])
    }
}

/// Seeds per starting value in [`elefan_sa_matches_r_statistically`].
const SEEDS_PER_START: u32 = 5;

/// Starting values drawn as the R runner draws them, for the control runs of
/// [`elefan_sa_matches_r_statistically`]: `set.seed(s)`, then `runif(1, low, up)` for Linf,
/// K, t_anchor (and C, ts), within `ELEFAN_SA`'s bounds.
fn fresh_starts(lfq: &LfqData, options: &ElefanSaOptions, seeds: std::ops::Range<i32>) -> Vec<Run> {
    let mid = lfq.mid_lengths();
    let linf_est = mid[mid.len() - 1];
    let low_all = [linf_est * 0.5, 0.01, 0.0, 0.0, 0.0];
    let up_all = [linf_est * 1.5, 1.0, 1.0, 1.0, 1.0];
    let get = |p: &SaParams, i: usize| [p.linf, p.k, p.t_anchor, p.c, p.ts][i];
    let n = if options.seasonalised { 5 } else { 3 };
    seeds
        .map(|s| {
            let mut rng = RRng::set_seed(s).unwrap();
            let mut init = [0.0; 5];
            for (i, x) in init.iter_mut().enumerate().take(n) {
                *x = rng.runif(
                    get(&options.low_par, i).unwrap_or(low_all[i]),
                    get(&options.up_par, i).unwrap_or(up_all[i]),
                );
            }
            Run {
                init,
                result: [f64::NAN; 10],
            }
        })
        .collect()
}

/// Runs `ELEFAN_SA` from each (start, seed), on every core.
fn run_all(lfq: &LfqData, options: &ElefanSaOptions, jobs: &[(&Run, u32)]) -> Vec<ElefanSa> {
    std::thread::scope(|scope| {
        let workers = std::thread::available_parallelism().map_or(4, usize::from);
        let handles: Vec<_> = jobs
            .chunks(jobs.len().div_ceil(workers))
            .map(|chunk| {
                scope.spawn(move || {
                    chunk
                        .iter()
                        .map(|&(run, seed)| {
                            elefan_sa(lfq, &from_start(options, run, seed)).unwrap()
                        })
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        handles
            .into_iter()
            .flat_map(|h| h.join().unwrap())
            .collect()
    })
}

/// Decision C of #10: `ELEFAN_SA` is accepted by its outcome (TECHNICAL.md, "ELEFAN_SA").
/// For each case with `starts` (20 runs of R from random starting values; R's GenSA always
/// uses the same seed):
///
/// 1. Rust with GenSA's seed replays each of R's runs (`EXACT`, or `PATH` on a
///    platform not measured): the same algorithm and the same draws.
/// 2. From R's starting values with other seeds (1 to 100, five per start), Rust's median
///    `Rn_max` is at least R's median less 0.01.
/// 3. Those runs' `Linf` and `K` lie within R's range, widened by 10% of its width on each
///    side, at least as often as R's own algorithm does from 100 other starting values (GenSA's
///    seed, `set.seed(1001)` to `set.seed(1100)`), less 10 points. R's 20 runs share one
///    stream of draws, so their range understates the spread: R's own runs from other starts
///    fall outside it too (on synLFQ4, 22 in 100).
///
/// Seconds in a release build:
/// `cargo test --release -p parrotfish-core --test parity -- --ignored --nocapture`.
#[test]
#[ignore = "220 runs of ELEFAN_SA per data set: run with --release -- --ignored"]
fn elefan_sa_matches_r_statistically() {
    let mut failures = Vec::new();
    for case in crate::cases("elefansa") {
        if case.get("starts").is_empty() {
            continue;
        }
        let dir = crate::reference_dir()
            .join("output/elefansa")
            .join(&case.name);
        let (lfq, options) = read_case(&case, &dir).unwrap();
        let runs = read_runs(&dir).unwrap();
        let control_starts = fresh_starts(&lfq, &options, 1001..1101);
        // R's starts with GenSA's seed, R's starts with seeds 1 to 100, other starts with
        // GenSA's seed
        let jobs: Vec<(&Run, u32)> = runs
            .iter()
            .map(|r| (r, GENSA_SEED))
            .chain(runs.iter().zip(0..).flat_map(|(r, i)| {
                (i * SEEDS_PER_START + 1..=(i + 1) * SEEDS_PER_START).map(move |seed| (r, seed))
            }))
            .chain(control_starts.iter().map(|r| (r, GENSA_SEED)))
            .collect();
        let fits = run_all(&lfq, &options, &jobs);
        let (replays, rest) = fits.split_at(runs.len());
        let (others, control) = rest.split_at(runs.len() * SEEDS_PER_START as usize);

        // 1. the replays
        let mut replayed = 0;
        for (i, (fit, run)) in replays.iter().zip(&runs).enumerate() {
            let mut cmp = PathCompare::default();
            compare_result(&mut cmp, fit, run);
            if cmp.identical == cmp.values {
                replayed += 1;
            }
            if let Err(e) = cmp.finish(String::new()) {
                failures.push(format!(
                    "{} start {}: replay differs: {e}",
                    case.name,
                    i + 1
                ));
            }
        }

        // 2. the median Rn_max
        let r_rn: Vec<f64> = runs.iter().map(|r| r.result[6]).collect();
        let rust_rn: Vec<f64> = others.iter().map(|f| f.rn_max).collect();
        let (r_median, rust_median) = (median(&r_rn), median(&rust_rn));
        if rust_median < r_median - 0.01 {
            failures.push(format!(
                "{}: median Rn_max {rust_median}, R {r_median}",
                case.name
            ));
        }

        // 3. Linf and K
        let range = |col: usize| {
            let v: Vec<f64> = runs.iter().map(|r| r.result[col]).collect();
            let lo = v.iter().copied().fold(f64::INFINITY, f64::min);
            let hi = v.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            (lo - 0.1 * (hi - lo), hi + 0.1 * (hi - lo))
        };
        let ((l0, l1), (k0, k1)) = (range(0), range(1));
        let inside = |fits: &[ElefanSa]| {
            fits.iter()
                .filter(|f| (l0..=l1).contains(&f.par.linf) && (k0..=k1).contains(&f.par.k))
                .count()
        };
        let (n_rust, n_control) = (inside(others), inside(control));
        #[allow(clippy::cast_precision_loss)]
        let (share_rust, share_control) = (
            n_rust as f64 / others.len() as f64,
            n_control as f64 / control.len() as f64,
        );
        if share_rust < share_control - 0.1 {
            failures.push(format!(
                "{}: {n_rust}/{} runs have Linf and K within R's widened range, R's own \
                 algorithm from other starts {n_control}/{}",
                case.name,
                others.len(),
                control.len()
            ));
        }
        // the brief's first rule, on the first seed of each start
        let first: Vec<&ElefanSa> = others.iter().step_by(SEEDS_PER_START as usize).collect();
        let first_inside = first
            .iter()
            .filter(|f| (l0..=l1).contains(&f.par.linf) && (k0..=k1).contains(&f.par.k))
            .count();
        let first_median = median(&first.iter().map(|f| f.rn_max).collect::<Vec<_>>());

        println!(
            "{}:\n  1. replays: {replayed}/{} of R's runs bit for bit with GenSA's seed, the rest \
             within PATH\n  2. median Rn_max: Rust {rust_median:.4} ({} runs), R {r_median:.4}: \
             rule >= {:.4}; R's algorithm from other starts {:.4}\n  3. Linf and K within R's \
             range widened by 10% (Linf {l0:.3}..{l1:.3}, K {k0:.4}..{k1:.4}): Rust {n_rust}/{}, \
             R's algorithm from other starts {n_control}/{}\n  the brief's rule on the first \
             seed of each start: median {first_median:.4}, {first_inside}/{} within the range",
            case.name,
            runs.len(),
            others.len(),
            r_median - 0.01,
            median(&control.iter().map(|f| f.rn_max).collect::<Vec<_>>()),
            others.len(),
            control.len(),
            first.len(),
        );
    }
    assert!(failures.is_empty(), "{failures:#?}");
}
