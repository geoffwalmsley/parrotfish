//! The bootstrap families: `lfqresample` (`lfqResample` after `set.seed`, or with `boot`'s
//! seeds; `reference/cases/lfqresample.csv`) and `elefan_ga_boot` (`ELEFAN_GA_boot`;
//! `reference/cases/elefan_ga_boot.csv`).
//!
//! `EXACT`, bit for bit: the resampled counts and the generator's state after `lfqResample`;
//! each resample's seed, `Linf`, `K`, `t_anchor`, `C`, `ts` and `agemax`, its data (what
//! `lfqResample` gave), its generations and `ncohort`, and the generator's state after its
//! `ELEFAN_GA`. `CLOSE`: each resample's `phiL` and `Rn_max`. The summary `ELEFAN_GA_boot`
//! returns (`boot.csv`) at the tiers of `bootSummary` (`parity/boot_summary.rs`). The step-wise
//! run (`ElefanGaBootRun`) must give `elefan_ga_boot`'s result.

use std::fs;
use std::path::Path;

use parrotfish_core::LfqData;
use parrotfish_core::elefan::{
    BootFit, BootSummaryOptions, ElefanGaBootOptions, ElefanGaBootRun, PartialGrowthParams,
    elefan_ga_boot, elefan_ga_with_rng,
};
use parrotfish_core::ga::NoMonitor;
use parrotfish_core::lfq::{ModifyOptions, lfq_modify, lfq_resample, lfq_resample_seeds};
use parrotfish_core::rrandom::RRng;

use crate::{
    Case, Checked, CloseCount, compare_error, parse_r_number, r_conditions, read_column, read_table,
};

/// `name,value` rows.
pub(crate) fn read_pairs(path: &Path) -> Result<Vec<(String, String)>, String> {
    read_column(path)?
        .iter()
        .map(|line| {
            line.split_once(',')
                .map(|(n, v)| (n.to_owned(), v.to_owned()))
                .ok_or_else(|| format!("{}: '{line}'", path.display()))
        })
        .collect()
}

/// A whole number R wrote, as an `i32` seed.
pub(crate) fn seed(value: &str) -> Result<i32, String> {
    let v = parse_r_number(value)?;
    if v.fract() != 0.0 || v < f64::from(i32::MIN) || v > f64::from(i32::MAX) {
        return Err(format!("seed {value}"));
    }
    #[allow(clippy::cast_possible_truncation)] // checked to be in i32's range
    Ok(v as i32)
}

/// The generator's state R wrote (`.Random.seed[-1]`, a word per line).
pub(crate) fn parse_state(lines: &[String]) -> Result<Vec<i32>, String> {
    lines
        .iter()
        .map(|s| s.parse().map_err(|e| format!("state: '{s}': {e}")))
        .collect()
}

/// Compares resampled data with R's (`catch.csv` and the like), bit for bit.
pub(crate) fn compare_lfq(
    what: &str,
    rust: &LfqData,
    path: &Path,
    exact: &mut usize,
    problems: &mut Vec<String>,
) -> Result<(), String> {
    let r = read_table(path)?;
    if r.mid_lengths != rust.mid_lengths() || r.dates != rust.dates() {
        problems.push(format!("{what}: other mid-lengths or dates"));
        return Ok(());
    }
    if r.values.dim() != rust.catch().dim() {
        problems.push(format!("{what}: shape {:?}", rust.catch().dim()));
        return Ok(());
    }
    *exact += r.values.len();
    for ((idx, &a), &b) in rust.catch().indexed_iter().zip(&r.values) {
        if a.to_bits() != b.to_bits() {
            problems.push(format!("{what} catch{idx:?}: {a} vs R {b}"));
        }
    }
    Ok(())
}

fn finish(
    problems: Vec<String>,
    line: String,
    identical: usize,
    values: usize,
) -> Result<Checked, String> {
    if problems.is_empty() {
        Ok(Checked {
            line,
            identical,
            values,
        })
    } else {
        let mut problems = problems;
        problems.truncate(10);
        Err(problems.join("; "))
    }
}

pub(crate) fn check_lfqresample(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let input = fs::read_to_string(dir.join("input.csv")).map_err(|e| e.to_string())?;
    let lfq = LfqData::from_csv_str(&input).map_err(|e| format!("input.csv: {e}"))?;
    let (mut seed_given, mut samp_size, mut boot_seeds) = (None, None, Vec::new());
    for (name, value) in read_pairs(&dir.join("options.csv"))? {
        match name.as_str() {
            "seed" => seed_given = Some(seed(&value)?),
            "sampSize" => samp_size = Some(parse_r_number(&value)?).filter(|s| !s.is_nan()),
            "boot_seed" => boot_seeds.push(seed(&value)?),
            other => return Err(format!("options.csv: unknown {other}")),
        }
    }

    // lfqResample(lfq, boot = list(seed = ...)), or set.seed(seed); lfqResample(lfq, sampSize)
    let (result, state) = if boot_seeds.is_empty() {
        let mut rng =
            RRng::set_seed(seed_given.ok_or("options.csv: no seed")?).map_err(|e| e.to_string())?;
        let r = lfq_resample(&lfq, samp_size, &mut rng).map(|r| vec![r]);
        (r, rng.state())
    } else {
        let r = lfq_resample_seeds(&lfq, samp_size, &boot_seeds);
        let last = boot_seeds[boot_seeds.len() - 1];
        let mut rng = RRng::set_seed(last).map_err(|e| e.to_string())?;
        // the generator is left after the last data set
        if r.is_ok() {
            lfq_resample(&lfq, samp_size, &mut rng).map_err(|e| e.to_string())?;
        }
        (r, rng.state())
    };

    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error).map(|mut c| {
            c.line.push_str(&warnings);
            c
        });
    }
    let sets = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;
    let mut problems = Vec::new();
    let mut exact = 0;
    for (i, set) in sets.iter().enumerate() {
        let file = if boot_seeds.is_empty() {
            "catch.csv".to_owned()
        } else {
            format!("catch_{}.csv", i + 1)
        };
        compare_lfq(&file, set, &dir.join(&file), &mut exact, &mut problems)?;
    }
    let r_state = parse_state(&read_column(&dir.join("state.csv"))?)?;
    exact += r_state.len();
    if r_state != state {
        problems.push("the generator's state after the call differs".into());
    }
    let fish: f64 = sets[0].catch().sum();
    finish(
        problems,
        format!(
            "{} data set(s) ({fish} fish in the first) and the generator's state identical{warnings}",
            sets.len()
        ),
        exact,
        exact,
    )
}

/// The arguments R passed (`args.csv`), as `ElefanGaBootOptions` and the seed.
fn read_boot_args(dir: &Path) -> Result<(ElefanGaBootOptions, i32), String> {
    let mut o = ElefanGaBootOptions::default();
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
        let bound = |p: &mut PartialGrowthParams, par: &str| -> Result<(), String> {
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
        let ga = &mut o.ga;
        match name.as_str() {
            "seasonalised" => ga.seasonalised = flag()?,
            "addl.sqrt" => ga.addl_sqrt = flag()?,
            "flagging.out" => ga.flagging_out = flag()?,
            // R's parallel run gives the serial run's fits (boot_example_parallel)
            "parallel" => {
                flag()?;
            }
            "popSize" => ga.pop_size = whole()?,
            "maxiter" => ga.maxiter = whole()?,
            "run" => ga.run = whole()?,
            "elitism" => ga.elitism = Some(whole()?),
            "MA" => ga.ma = whole()?,
            "pmutation" => ga.pmutation = number()?,
            "pcrossover" => ga.pcrossover = number()?,
            "agemax" => ga.agemax = Some(number()?),
            "nresamp" => o.nresamp = whole()?,
            "bin_size" => o.bin_size = Some(number()?),
            "seed" => seed_given = Some(seed(&value)?),
            _ => match (name.strip_prefix("low_"), name.strip_prefix("up_")) {
                (Some(par), _) => bound(&mut ga.low_par, par)?,
                (_, Some(par)) => bound(&mut ga.up_par, par)?,
                _ => return Err(format!("args.csv: unknown argument {name}")),
            },
        }
    }
    Ok((o, seed_given.ok_or("args.csv: no seed")?))
}

/// One resample recomputed step by step, for its data and the generator's state: Rust's
/// `elefan_ga_boot` must give the same fit.
fn replay(
    lfq: &LfqData,
    o: &ElefanGaBootOptions,
    fit: &BootFit,
) -> Result<(LfqData, Vec<i32>, f64), String> {
    let mut rng = RRng::set_seed(fit.seed).map_err(|e| e.to_string())?;
    let lfqb = lfq_resample(lfq, None, &mut rng).map_err(|e| e.to_string())?;
    let mut fitted = lfqb.clone();
    if let Some(bin_size) = o.bin_size {
        let modify = ModifyOptions {
            bin_size: Some(bin_size),
            ..ModifyOptions::default()
        };
        fitted = lfq_modify(&fitted, &modify).map_err(|e| e.to_string())?;
    }
    let r =
        elefan_ga_with_rng(&fitted, &o.ga, &mut rng, &mut NoMonitor).map_err(|e| e.to_string())?;
    if (r.par, r.rn_max, r.agemax, r.ga.iter) != (fit.par, fit.rn_max, fit.agemax, fit.iter) {
        return Err(format!(
            "resample {}: elefan_ga_boot differs from its steps",
            fit.x
        ));
    }
    Ok((lfqb, rng.state(), r.phi_l))
}

pub(crate) fn check_elefan_ga_boot(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let input = fs::read_to_string(dir.join("input.csv")).map_err(|e| e.to_string())?;
    let lfq = LfqData::from_csv_str(&input).map_err(|e| format!("input.csv: {e}"))?;
    let (options, seed) = read_boot_args(dir)?;
    let result = elefan_ga_boot(&lfq, &options, seed, &mut NoMonitor);

    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error).map(|mut c| {
            c.line.push_str(&warnings);
            c
        });
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;
    let mut problems = Vec::new();
    let mut exact = 0;
    let mut close = CloseCount::default();

    // ElefanGaBootRun, stepped to its end, gives elefan_ga_boot's result
    let mut run = ElefanGaBootRun::new(&lfq, &options, seed).map_err(|e| e.to_string())?;
    while run.step().map_err(|e| e.to_string())?.is_some() {}
    if run.finish().map_err(|e| e.to_string())? != rust {
        problems.push("ElefanGaBootRun stepped to its end differs from elefan_ga_boot".into());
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
    let rows: Vec<&str> = lines.collect();
    if rows.len() != rust.fits.len() {
        problems.push(format!("{} resamples, R {}", rust.fits.len(), rows.len()));
    }
    for (row, fit) in rows.iter().zip(&rust.fits) {
        let cells: Vec<&str> = row.split(',').collect();
        if cells.len() != header.len() {
            return Err(format!("resamples.csv: '{row}'"));
        }
        for (&name, &cell) in header.iter().zip(&cells) {
            let r = parse_r_number(cell)?;
            let what = format!("resample {}: {name}", fit.x);
            let p = &fit.par;
            #[allow(clippy::cast_precision_loss)] // small whole numbers
            let rust_value = match name {
                "x" => fit.x as f64,
                "Linf" => p.linf,
                "K" => p.k,
                "t_anchor" => p.t_anchor,
                "C" => p.c,
                "ts" => p.ts,
                "agemax" => fit.agemax,
                "seed" => f64::from(fit.seed),
                "phiL" => {
                    close.check(&what, fit.phi_l, r, &mut problems);
                    continue;
                }
                "Rn_max" => {
                    close.check(&what, fit.rn_max, r, &mut problems);
                    continue;
                }
                other => return Err(format!("resamples.csv: unknown column {other}")),
            };
            exact += 1;
            if rust_value.to_bits() != r.to_bits() {
                problems.push(format!("{what}: {rust_value:e} vs R {r:e}"));
            }
        }
    }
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
        problems.push(format!("resamples.csv columns {header:?}"));
    }

    // With parallel = FALSE, R wrote each resample's data, generations, ncohort and state
    let fits_csv = dir.join("fits.csv");
    let mut detail = "";
    if fits_csv.exists() {
        detail = ", data, generations and states";
        let fits = read_column(&fits_csv)?;
        let states = read_column(&dir.join("state.csv"))?;
        for (line, fit) in fits.iter().zip(&rust.fits) {
            let cells: Vec<&str> = line.split(',').collect();
            let [x, iter, _n_solutions, ncohort] = cells[..] else {
                return Err(format!("fits.csv: '{line}'"));
            };
            for (what, rust_value, r) in [
                ("x", fit.x.to_string(), x),
                ("generations", fit.iter.to_string(), iter),
                ("ncohort", fit.ncohort.to_string(), ncohort),
            ] {
                exact += 1;
                if rust_value != r {
                    problems.push(format!("resample {}: {what} {rust_value} vs R {r}", fit.x));
                }
            }
            let (lfqb, state, _) = replay(&lfq, &options, fit)?;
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
            if r_state != state {
                problems.push(format!("resample {}: the generator's state differs", fit.x));
            }
        }
    }

    // boot.csv: the summary (bootSummary, CI = 95 and ELEFAN_GA_boot's agemax)
    let summary_options = BootSummaryOptions {
        agemax: options.ga.agemax,
        ..BootSummaryOptions::default()
    };
    let summary = rust.summary(&summary_options).map_err(|e| e.to_string())?;
    let mut summary_count = crate::boot_summary::SummaryCount::default();
    crate::boot_summary::compare_summary(&summary, dir, false, &mut summary_count, &mut problems)?;

    finish(
        problems,
        format!(
            "{} resamples: estimates{detail} identical; phiL and Rn_max {}/{} identical (max |diff| {:.1e}); {}{warnings}",
            rust.fits.len(),
            close.identical,
            close.values,
            close.max_abs,
            summary_count.line()
        ),
        exact + close.identical + summary_count.identical(),
        exact + close.values + summary_count.values(),
    )
}
