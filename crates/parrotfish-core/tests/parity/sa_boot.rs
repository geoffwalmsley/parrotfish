//! The `elefan_sa_boot` family: `ELEFAN_SA_boot` (`R/ELEFAN_SA_boot.R`) with `maxit` and no
//! time limit (`reference/cases/elefan_sa_boot.csv`).
//!
//! Each resample draws its data through R's generator (`set.seed(seed + x)`, `lfqResample`),
//! then anneals with GenSA's own generator, which R always seeds with [`GENSA_SEED`]: so every
//! resample replays R's, as `elefansa`'s single runs do.
//!
//! - `EXACT`, bit for bit: each resample's seed, `agemax`, data (what `lfqResample` gave) and,
//!   with `parallel = FALSE`, its `ncohort`, its number of evaluations and the generator's
//!   state after its `ELEFAN_SA` (GenSA leaves R's generator where `lfqResample` left it).
//! - `elefansa`'s tiers (`EXACT` on x86_64 Linux, `PATH` elsewhere): each resample's `Linf`,
//!   `K`, `t_anchor`, `C`, `ts`, `phiL` and `Rn_max`, and every score of the first resample's
//!   search (`trace_1.csv`).
//! - The summary (`boot.csv`) at `bootSummary`'s tiers (`parity/boot_summary.rs`), of Rust's
//!   fits; off x86_64 Linux, of R's fits when Rust's are not R's to the bit, as `maxDen` and
//!   `multiCI` are values of the resamples.
//!
//! The step-wise run (`ElefanSaBootRun`) must give `elefan_sa_boot`'s result.

use std::fs;
use std::path::Path;

use parrotfish_core::LfqData;
use parrotfish_core::elefan::{
    BootSummaryOptions, ElefanSaBootOptions, ElefanSaBootRun, GrowthParams, SaParams, boot_summary,
    elefan_sa, elefan_sa_boot,
};
use parrotfish_core::ga::NoMonitor;
use parrotfish_core::gensa::GENSA_SEED;
use parrotfish_core::lfq::lfq_resample;
use parrotfish_core::rrandom::RRng;

use crate::boot::{compare_lfq, parse_state, read_pairs, seed};
use crate::gensa::{PathCompare, read_rows, same};
use crate::{Case, Checked, compare_error, parse_r_number, r_conditions, read_column};

/// The arguments R passed (`args.csv`), as `ElefanSaBootOptions` and the seed.
fn read_args(dir: &Path) -> Result<(ElefanSaBootOptions, i32), String> {
    let mut o = ElefanSaBootOptions::default();
    // every case runs with maxit and SA_time = NULL
    o.sa.sa_time = None;
    let mut init = None;
    let (mut low, mut up) = (SaParams::none(), SaParams::none());
    let mut seed_given = None;
    for (name, value) in read_pairs(&dir.join("args.csv"))? {
        let number = || parse_r_number(&value);
        let flag = || match value.as_str() {
            "TRUE" => Ok(true),
            "FALSE" => Ok(false),
            _ => Err(format!("args.csv: {name} is {value}")),
        };
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // checked whole numbers
        let whole = || {
            let v = number()?;
            if v.fract() == 0.0 && (0.0..1e9).contains(&v) {
                Ok(v as usize)
            } else {
                Err(format!("args.csv: {name} = {value} is not a count"))
            }
        };
        let entry = |p: &mut SaParams, par: &str| -> Result<(), String> {
            let v = Some(number()?);
            match par {
                "Linf" => p.linf = v,
                "K" => p.k = v,
                "t_anchor" => p.t_anchor = v,
                "C" => p.c = v,
                "ts" => p.ts = v,
                _ => return Err(format!("args.csv: unknown parameter {name}")),
            }
            Ok(())
        };
        let sa = &mut o.sa;
        match name.as_str() {
            "init_par" if value == "NULL" => init = Some(SaParams::none()),
            "seasonalised" => sa.seasonalised = flag()?,
            "addl.sqrt" => sa.addl_sqrt = flag()?,
            "flagging.out" => sa.flagging_out = flag()?,
            // R's parallel run gives the serial run's fits (sa_boot_example_parallel)
            "parallel" => {
                flag()?;
            }
            #[allow(clippy::cast_possible_truncation)] // a small count
            "maxit" => sa.maxit = Some(whole()? as u32),
            "SA_temp" => sa.sa_temp = number()?,
            "MA" => sa.ma = whole()?,
            "agemax" => sa.agemax = Some(number()?),
            "nresamp" => o.nresamp = whole()?,
            "seed" => seed_given = Some(seed(&value)?),
            _ => match (
                name.strip_prefix("init_"),
                name.strip_prefix("low_"),
                name.strip_prefix("up_"),
            ) {
                (Some(par), _, _) => entry(init.get_or_insert_with(SaParams::none), par)?,
                (_, Some(par), _) => entry(&mut low, par)?,
                (_, _, Some(par)) => entry(&mut up, par)?,
                _ => return Err(format!("args.csv: unknown argument {name}")),
            },
        }
    }
    if let Some(init) = init {
        o.sa.init_par = init;
    }
    o.sa.low_par = low;
    o.sa.up_par = up;
    Ok((o, seed_given.ok_or("args.csv: no seed")?))
}

pub(crate) fn check_elefan_sa_boot(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let input = fs::read_to_string(dir.join("input.csv")).map_err(|e| e.to_string())?;
    let lfq = LfqData::from_csv_str(&input).map_err(|e| format!("input.csv: {e}"))?;
    let (options, seed) = read_args(dir)?;
    assert_eq!(options.sa.seed, GENSA_SEED, "R's GenSA seed");
    let result = elefan_sa_boot(&lfq, &options, seed, &mut NoMonitor);

    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error).map(|mut c| {
            c.line.push_str(&warnings);
            c
        });
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;
    let mut cmp = PathCompare::default();

    // ElefanSaBootRun, stepped to its end, gives elefan_sa_boot's result
    let mut run = ElefanSaBootRun::new(&lfq, &options, seed, None).map_err(|e| e.to_string())?;
    while run.step().map_err(|e| e.to_string())?.is_some() {}
    if run.finish() != rust {
        cmp.problems
            .push("ElefanSaBootRun stepped to its end differs from elefan_sa_boot".into());
    }

    // resamples.csv: x, Linf, K, t_anchor, (C, ts,) phiL, agemax, seed, Rn_max
    let path = dir.join("resamples.csv");
    let text = fs::read_to_string(&path).map_err(|e| e.to_string())?;
    let mut lines = text.lines();
    let header: Vec<&str> = lines
        .next()
        .ok_or("resamples.csv: empty")?
        .split(',')
        .collect();
    let expected: &[&str] = if rust.seasonalised {
        &[
            "x", "Linf", "K", "t_anchor", "C", "ts", "phiL", "agemax", "seed", "Rn_max",
        ]
    } else {
        &[
            "x", "Linf", "K", "t_anchor", "phiL", "agemax", "seed", "Rn_max",
        ]
    };
    if header != expected {
        return Err(format!("resamples.csv columns {header:?}"));
    }
    let rows: Vec<&str> = lines.collect();
    if rows.len() != rust.fits.len() {
        cmp.problems
            .push(format!("{} resamples, R {}", rust.fits.len(), rows.len()));
    }
    // R's estimates, for the summary off the reference platform
    let mut r_pars = Vec::new();
    let mut r_rn_max = Vec::new();
    let mut same_resamples = 0;
    for (row, fit) in rows.iter().zip(&rust.fits) {
        let mut resample_same = true;
        let cells: Vec<f64> = row
            .split(',')
            .map(parse_r_number)
            .collect::<Result<_, _>>()?;
        let mut r_par = GrowthParams::new(0.0, 0.0, 0.0);
        for (&name, &r) in header.iter().zip(&cells) {
            let what = format!("resample {}: {name}", fit.x);
            let p = &fit.par;
            #[allow(clippy::cast_precision_loss)] // small whole numbers
            let (rust_value, path_tier) = match name {
                "x" => (fit.x as f64, false),
                "seed" => (f64::from(fit.seed), false),
                "agemax" => (fit.agemax, false),
                "Linf" => (p.linf, true),
                "K" => (p.k, true),
                "t_anchor" => (p.t_anchor, true),
                "C" => (p.c, true),
                "ts" => (p.ts, true),
                "phiL" => (fit.phi_l, true),
                "Rn_max" => (fit.rn_max, true),
                other => return Err(format!("resamples.csv: unknown column {other}")),
            };
            match name {
                "Linf" => r_par.linf = r,
                "K" => r_par.k = r,
                "t_anchor" => r_par.t_anchor = r,
                "C" => r_par.c = r,
                "ts" => r_par.ts = r,
                "Rn_max" => r_rn_max.push(r),
                _ => {}
            }
            // the summary's inputs: the estimates and Rn_max (phiL and agemax are recomputed)
            if !matches!(name, "phiL" | "agemax") {
                resample_same &= same(rust_value, r);
            }
            if path_tier {
                cmp.close(&what, rust_value, r);
            } else {
                cmp.exact(&what, rust_value, r);
            }
        }
        r_pars.push(r_par);
        same_resamples += usize::from(resample_same);
    }
    let all_same = same_resamples == rust.fits.len();

    // With parallel = FALSE, R wrote each resample's data, evaluations, ncohort and state
    let fits_csv = dir.join("fits.csv");
    let mut detail = "";
    if fits_csv.exists() {
        detail = ", data, evaluations, ncohort and states";
        let fits = read_column(&fits_csv)?;
        let states = read_column(&dir.join("state.csv"))?;
        for (line, fit) in fits.iter().zip(&rust.fits) {
            let cells: Vec<f64> = line
                .split(',')
                .map(parse_r_number)
                .collect::<Result<_, _>>()?;
            let [x, evaluations, ncohort] = cells[..] else {
                return Err(format!("fits.csv: '{line}'"));
            };
            #[allow(clippy::cast_precision_loss)] // small counts
            for (what, rust_value, r) in [
                ("x", fit.x as f64, x),
                ("evaluations", fit.evaluations as f64, evaluations),
                ("ncohort", fit.ncohort as f64, ncohort),
            ] {
                cmp.exact(&format!("resample {}: {what}", fit.x), rust_value, r);
            }
            // the resample step by step: set.seed(seed + x), lfqResample
            let mut rng = RRng::set_seed(fit.seed).map_err(|e| e.to_string())?;
            let lfqb = lfq_resample(&lfq, None, &mut rng).map_err(|e| e.to_string())?;
            let (mut exact, mut problems) = (0, Vec::new());
            compare_lfq(
                &format!("resample {}", fit.x),
                &lfqb,
                &dir.join(format!("resample_{}.csv", fit.x)),
                &mut exact,
                &mut problems,
            )?;
            let prefix = format!("{},", fit.x);
            let r_state = parse_state(
                &states
                    .iter()
                    .filter_map(|l| l.strip_prefix(&prefix).map(str::to_owned))
                    .collect::<Vec<_>>(),
            )?;
            exact += r_state.len();
            if r_state != rng.state() {
                problems.push(format!("resample {}: the generator's state differs", fit.x));
            }
            cmp.identical += exact;
            cmp.values += exact;
            cmp.problems.extend(problems);

            // the first resample's search, score by score
            if fit.x == 1 {
                let sa = elefan_sa(&lfqb, &options.sa).map_err(|e| e.to_string())?;
                if (sa.par, sa.rn_max) != (fit.par, fit.rn_max) {
                    cmp.problems
                        .push("resample 1: elefan_sa_boot differs from its steps".into());
                }
                let r_scores = read_rows(&dir.join("trace_1.csv"))?;
                let rust_scores: Vec<Vec<f64>> = sa.score_trace.iter().map(|&s| vec![s]).collect();
                cmp.trace(&rust_scores, &r_scores);
            }
        }
    }

    // boot.csv: the summary (bootSummary, CI = 95 and ELEFAN_SA_boot's agemax), of Rust's fits,
    // or of R's where they differ (off the reference platform: PATH)
    let summary_options = BootSummaryOptions {
        agemax: options.sa.agemax,
        ..BootSummaryOptions::default()
    };
    let (summary, of) = if all_same {
        (rust.summary(&summary_options), "")
    } else {
        (
            boot_summary(&r_pars, &r_rn_max, rust.seasonalised, &summary_options),
            " (of R's fits)",
        )
    };
    let summary = summary.map_err(|e| e.to_string())?;
    let mut summary_count = crate::boot_summary::SummaryCount::default();
    crate::boot_summary::compare_summary(
        &summary,
        dir,
        false,
        &mut summary_count,
        &mut cmp.problems,
    )?;
    cmp.identical += summary_count.identical();
    cmp.values += summary_count.values();

    let n = rust.fits.len();
    let summary_line = summary_count.line();
    cmp.finish(format!(
        "{n} resamples ({same_resamples} with estimates bit-identical): seeds, estimates{detail} at their tiers; {summary_line}{of}{warnings}"
    ))
}
