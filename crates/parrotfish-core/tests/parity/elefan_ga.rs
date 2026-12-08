//! The `elefan_ga` family: `ELEFAN_GA(seed = s)` with GA 3.2.5 (`reference/cases/elefan_ga.csv`).
//!
//! `EXACT`, bit for bit: the bounds searched, the estimates (`par`: `Linf`, `K`, `t_anchor`,
//! `C`, `ts`), `ncohort`, `agemax`, the generations run, the solutions, the last population
//! and the generator's state after the run. `CLOSE`: `phiL`, `Rn_max`, the best and mean
//! fitness of each generation and the last generation's fitness, which come through
//! `lfqFitCurves`'s `pow` (and `phiL` through `log10`).

use std::fs;
use std::ops::ControlFlow;
use std::path::Path;

use ndarray::Array2;
use parrotfish_core::LfqData;
use parrotfish_core::elefan::{ElefanGa, ElefanGaOptions, PartialGrowthParams, elefan_ga_with_rng};
use parrotfish_core::ga::{GaGeneration, GaSummary};
use parrotfish_core::rrandom::RRng;

use crate::{Case, Checked, CloseCount, compare_error, parse_r_number, r_conditions, read_column};

/// The arguments R passed (`args.csv`), as `ElefanGaOptions` and the seed.
fn read_args(dir: &Path) -> Result<(ElefanGaOptions, i32), String> {
    let text = fs::read_to_string(dir.join("args.csv")).map_err(|e| e.to_string())?;
    let mut o = ElefanGaOptions::default();
    let mut seed = None;
    for line in text.lines().skip(1) {
        let (name, value) = line
            .split_once(',')
            .ok_or_else(|| format!("args.csv: '{line}'"))?;
        let number = || parse_r_number(value);
        let flag = || match value {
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
        match name {
            "seasonalised" => o.seasonalised = flag()?,
            "addl.sqrt" => o.addl_sqrt = flag()?,
            "flagging.out" => o.flagging_out = flag()?,
            "popSize" => o.pop_size = whole()?,
            "maxiter" => o.maxiter = whole()?,
            "run" => o.run = whole()?,
            "elitism" => o.elitism = Some(whole()?),
            "MA" => o.ma = whole()?,
            "pmutation" => o.pmutation = number()?,
            "pcrossover" => o.pcrossover = number()?,
            "agemax" => o.agemax = Some(number()?),
            "seed" => {
                let v = number()?;
                if v.fract() != 0.0 || v < f64::from(i32::MIN) || v > f64::from(i32::MAX) {
                    return Err(format!("args.csv: seed {value}"));
                }
                #[allow(clippy::cast_possible_truncation)] // checked to be in i32's range
                let s = v as i32;
                seed = Some(s);
            }
            _ => match (name.strip_prefix("low_"), name.strip_prefix("up_")) {
                (Some(par), _) => bound(&mut o.low_par, par)?,
                (_, Some(par)) => bound(&mut o.up_par, par)?,
                _ => return Err(format!("args.csv: unknown argument {name}")),
            },
        }
    }
    Ok((o, seed.ok_or("args.csv: no seed")?))
}

/// The rows of a matrix R wrote with `write_rows` (a header, then a row each).
fn read_matrix(path: &Path) -> Result<Vec<Vec<f64>>, String> {
    read_column(path)?
        .iter()
        .map(|line| line.split(',').map(parse_r_number).collect())
        .collect()
}

/// Values compared bit for bit.
#[derive(Default)]
struct Exact {
    values: usize,
}

impl Exact {
    fn check(&mut self, what: &str, rust: f64, r: f64, problems: &mut Vec<String>) {
        self.values += 1;
        if rust.to_bits() != r.to_bits() && !(rust.is_nan() && r.is_nan()) {
            problems.push(format!("{what}: {rust:e} vs R {r:e}"));
        }
    }

    fn matrix(
        &mut self,
        what: &str,
        rust: &Array2<f64>,
        r: &[Vec<f64>],
        problems: &mut Vec<String>,
    ) {
        if rust.nrows() != r.len() || r.iter().any(|row| row.len() != rust.ncols()) {
            problems.push(format!(
                "{what}: {} x {}, R {} rows",
                rust.nrows(),
                rust.ncols(),
                r.len()
            ));
            return;
        }
        for (i, row) in r.iter().enumerate() {
            for (j, &v) in row.iter().enumerate() {
                self.check(&format!("{what}[{i}, {j}]"), rust[[i, j]], v, problems);
            }
        }
    }
}

fn compare(
    rust: &ElefanGa,
    summary: &[GaSummary],
    state: &[i32],
    dir: &Path,
) -> Result<Checked, String> {
    let mut problems = Vec::new();
    let mut exact = Exact::default();
    let mut close = CloseCount::default();

    // bounds.csv: name,lower,upper
    let bounds = read_column(&dir.join("bounds.csv"))?;
    if bounds.len() != rust.lower.len() {
        problems.push(format!("{} bounds, R {}", rust.lower.len(), bounds.len()));
    }
    for (k, line) in bounds.iter().enumerate().take(rust.lower.len()) {
        let cells: Vec<&str> = line.split(',').collect();
        let [name, lower, upper] = cells[..] else {
            return Err(format!("bounds.csv: '{line}'"));
        };
        exact.check(
            &format!("lower {name}"),
            rust.lower[k],
            parse_r_number(lower)?,
            &mut problems,
        );
        exact.check(
            &format!("upper {name}"),
            rust.upper[k],
            parse_r_number(upper)?,
            &mut problems,
        );
    }

    // par.csv: name,value
    let mut names = Vec::new();
    for line in read_column(&dir.join("par.csv"))? {
        let (name, value) = line
            .split_once(',')
            .ok_or_else(|| format!("par.csv: '{line}'"))?;
        let r = parse_r_number(value)?;
        names.push(name.to_owned());
        let p = &rust.par;
        match name {
            "Linf" => exact.check("Linf", p.linf, r, &mut problems),
            "K" => exact.check("K", p.k, r, &mut problems),
            "t_anchor" => exact.check("t_anchor", p.t_anchor, r, &mut problems),
            "C" => exact.check("C", p.c, r, &mut problems),
            "ts" => exact.check("ts", p.ts, r, &mut problems),
            "phiL" => close.check("phiL", rust.phi_l, r, &mut problems),
            other => problems.push(format!("par.csv: unknown {other}")),
        }
    }
    let expected: &[&str] = if rust.seasonalised {
        &["Linf", "K", "t_anchor", "C", "ts", "phiL"]
    } else {
        &["Linf", "K", "t_anchor", "phiL"]
    };
    if names != expected {
        problems.push(format!("par.csv names {names:?}"));
    }

    // result.csv: Rn_max,ncohort,agemax,iter
    let result = read_column(&dir.join("result.csv"))?;
    let cells: Vec<&str> = result
        .first()
        .ok_or("result.csv: empty")?
        .split(',')
        .collect();
    let [rn_max, ncohort, agemax, iter] = cells[..] else {
        return Err(format!("result.csv: {cells:?}"));
    };
    close.check(
        "Rn_max",
        rust.rn_max,
        parse_r_number(rn_max)?,
        &mut problems,
    );
    exact.check(
        "agemax",
        rust.agemax,
        parse_r_number(agemax)?,
        &mut problems,
    );
    for (what, rust, r) in [
        ("ncohort", rust.ncohort.to_string(), ncohort),
        ("iter", rust.ga.iter.to_string(), iter),
    ] {
        exact.values += 1;
        if rust != r {
            problems.push(format!("{what}: {rust} vs R {r}"));
        }
    }

    // summary.csv: max,mean per generation; the monitor saw the same values
    let r_summary = read_column(&dir.join("summary.csv"))?;
    if r_summary.len() != rust.ga.summary.len() {
        problems.push(format!(
            "{} generations summarised, R {}",
            rust.ga.summary.len(),
            r_summary.len()
        ));
    }
    if summary != rust.ga.summary {
        problems.push("the monitor's summaries differ from the result's".into());
    }
    for (g, (line, s)) in r_summary.iter().zip(&rust.ga.summary).enumerate() {
        let (max, mean) = line
            .split_once(',')
            .ok_or_else(|| format!("summary.csv: '{line}'"))?;
        close.check(
            &format!("generation {}: max", g + 1),
            s.max,
            parse_r_number(max)?,
            &mut problems,
        );
        close.check(
            &format!("generation {}: mean", g + 1),
            s.mean,
            parse_r_number(mean)?,
            &mut problems,
        );
    }

    exact.matrix(
        "solution",
        &rust.ga.solution,
        &read_matrix(&dir.join("solution.csv"))?,
        &mut problems,
    );
    exact.matrix(
        "population",
        &rust.ga.population,
        &read_matrix(&dir.join("population.csv"))?,
        &mut problems,
    );
    let fitness = read_column(&dir.join("fitness.csv"))?;
    if fitness.len() != rust.ga.fitness.len() {
        problems.push(format!(
            "{} fitness values, R {}",
            rust.ga.fitness.len(),
            fitness.len()
        ));
    }
    for (i, (r, &f)) in fitness.iter().zip(&rust.ga.fitness).enumerate() {
        close.check(
            &format!("fitness[{i}]"),
            f,
            parse_r_number(r)?,
            &mut problems,
        );
    }

    // state.csv: .Random.seed[-1] after the run
    let r_state: Vec<i32> = read_column(&dir.join("state.csv"))?
        .iter()
        .map(|s| s.parse().map_err(|e| format!("state.csv: '{s}': {e}")))
        .collect::<Result<_, String>>()?;
    exact.values += r_state.len();
    if r_state != state {
        problems.push("the generator's state after the run differs".into());
    }

    if problems.is_empty() {
        Ok(Checked {
            line: format!(
                "{} generations, {} solution(s): par, bounds, population and state identical; Rn_max, phiL and fitness {}/{} identical (max |diff| {:.1e})",
                rust.ga.iter,
                rust.ga.solution.nrows(),
                close.identical,
                close.values,
                close.max_abs
            ),
            identical: exact.values + close.identical,
            values: exact.values + close.values,
        })
    } else {
        problems.truncate(10);
        Err(problems.join("; "))
    }
}

pub(crate) fn check_elefan_ga(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let input = fs::read_to_string(dir.join("input.csv")).map_err(|e| e.to_string())?;
    let lfq = LfqData::from_csv_str(&input).map_err(|e| format!("input.csv: {e}"))?;
    let (options, seed) = read_args(dir)?;

    let mut summary = Vec::new();
    let mut monitor = |g: &GaGeneration<'_>| {
        summary.push(g.summary);
        ControlFlow::Continue(())
    };
    // ELEFAN_GA(seed = s) is set.seed(s), then ga() on R's generator (elefan_ga does the same,
    // a unit test checks): the generator's state after the run is compared too
    let mut rng = RRng::set_seed(seed);
    let result = match &mut rng {
        Ok(rng) => elefan_ga_with_rng(&lfq, &options, rng, &mut monitor).map(|r| ElefanGa {
            seed: Some(seed),
            ..r
        }),
        Err(e) => Err(e.clone()),
    };

    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error).map(|mut c| {
            c.line.push_str(&warnings);
            c
        });
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;
    let state = rng.map_err(|e| e.to_string())?.state();
    compare(&rust, &summary, &state, dir).map(|mut c| {
        c.line.push_str(&warnings);
        c
    })
}
