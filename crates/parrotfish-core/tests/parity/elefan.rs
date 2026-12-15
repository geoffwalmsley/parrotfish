//! The `elefan` family (TropFishR's `ELEFAN`), and the two R functions it rests on: `optimise`
//! (R's `optimize()`) and `ascharacter` (R's `as.character()` and `as.numeric()` of doubles).
//!
//! - `elefan`: every call of `lfqFitCurves` in R's order (the cells' `Linf`, `K` and `agemax`
//!   `EXACT`, but `K` of the default `K_range`, from `exp()`, `CLOSE`; `t_anchor` and `ESP`
//!   `CLOSE`), `score_mat` (its dimnames `EXACT`, its scores
//!   `CLOSE`), and the estimates (`Linf`, `K`, `ncohort` and `agemax` `EXACT`; `t_anchor`,
//!   `phiL`, `Rn_max` and `ASP` `CLOSE`); and `elefan::grid` against the `Linf_range` and
//!   `K_range` of a case written as "from, to, steps" (`EXACT`, #128).
//! - `optimise` and `ascharacter`: `EXACT`, bit for bit: every point `optimize()` evaluates and
//!   its result; every string and every number read back.

use std::collections::HashMap;
use std::fs;
use std::path::Path;

use chrono::NaiveDate;
use parrotfish_core::elefan::{
    CrossBin, ElefanEvaluation, ElefanOptions, RestructureOptions, TAnchorMethod, elefan_with, grid,
};
use parrotfish_core::rformat::{as_character, as_numeric};
use parrotfish_core::{Error, LfqData, roptim};

use crate::{
    Case, Checked, CloseCount, compare_error, identical, parse_r_number, r_conditions, read_column,
};

/// `name,value` rows R wrote; a vector repeats its name.
fn read_named(path: &Path) -> Result<HashMap<String, Vec<String>>, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut map: HashMap<String, Vec<String>> = HashMap::new();
    for line in text.lines().skip(1) {
        let (name, value) = line
            .split_once(',')
            .ok_or_else(|| format!("{}: '{line}'", path.display()))?;
        map.entry(name.to_owned())
            .or_default()
            .push(value.to_owned());
    }
    Ok(map)
}

fn one_number(map: &HashMap<String, Vec<String>>, name: &str) -> Result<Option<f64>, String> {
    map.get(name).map(|v| parse_r_number(&v[0])).transpose()
}

fn numbers(map: &HashMap<String, Vec<String>>, name: &str) -> Result<Option<Vec<f64>>, String> {
    map.get(name)
        .map(|v| v.iter().map(|s| parse_r_number(s)).collect())
        .transpose()
}

/// A cases file's `Linf_range` or `K_range` written as "from, to, steps":
/// `seq([from =] a, [to =] b, length.out = n)`, or `exp(seq(... log(a), ... log(b), length.out =
/// n))` on a log scale. Anything else (`c(...)`, `round(...)`) is `None`.
fn grid_expr(expr: &str) -> Option<(f64, f64, u32, bool)> {
    let e: String = expr.chars().filter(|c| !c.is_whitespace()).collect();
    let (inner, log) = match e.strip_prefix("exp(seq(") {
        Some(rest) => (rest.strip_suffix("))")?, true),
        None => (e.strip_prefix("seq(")?.strip_suffix(')')?, false),
    };
    let parts: Vec<&str> = inner.split(',').collect();
    let [from, to, n] = parts[..] else {
        return None;
    };
    let end = |part: &str, name: &str| -> Option<f64> {
        let v = part.strip_prefix(name).unwrap_or(part);
        let v = if log {
            v.strip_prefix("log(")?.strip_suffix(')')?
        } else {
            v
        };
        v.parse().ok()
    };
    Some((
        end(from, "from=")?,
        end(to, "to=")?,
        n.strip_prefix("length.out=")?.parse().ok()?,
        log,
    ))
}

fn logical(case: &Case, column: &str) -> Result<bool, String> {
    match case.get(column) {
        "TRUE" => Ok(true),
        "FALSE" => Ok(false),
        other => Err(format!("{column} must be TRUE or FALSE, got {other}")),
    }
}

// ---- optimise ----------------------------------------------------------------------------

/// The functions of `OPTIMISE_FUNCTIONS` in `reference/r/run_reference.R`, in R's order of
/// operations.
fn optimise_function(name: &str) -> Option<fn(f64) -> f64> {
    Some(match name {
        "quad" => |x| (x - 1.0 / 3.0) * (x - 1.0 / 3.0),
        "quad_max" => |x| -(x - 0.7) * (x - 0.7) + 2.0,
        "abs_kink" => |x| (x - 0.3).abs(),
        "cubic" => |x| x * x * x - 2.0 * x,
        "steps" => |x| (7.0 * x).floor(),
        "steps_max" => |x| -((10.0 * x).floor() - 6.0).abs(),
        "flat" => |x| 0.0 * x,
        "edge" => |x| x,
        "wiggle" => |x| (x - 0.2) * (x - 0.5) * (x - 0.9) * (x - 0.3) + (50.0 * x).floor() / 1000.0,
        "inf_right" => |x| {
            if x > 0.5 {
                f64::INFINITY
            } else {
                (x - 0.2) * (x - 0.2)
            }
        },
        "nan_left" => |x| {
            if x < 0.3 {
                f64::NAN
            } else {
                (x - 0.6) * (x - 0.6)
            }
        },
        "neg_inf" => |x| {
            if x > 0.9 {
                f64::NEG_INFINITY
            } else {
                (x - 0.4) * (x - 0.4)
            }
        },
        _ => return None,
    })
}

pub(crate) fn check_optimise(case: &Case, dir: &Path) -> Result<Checked, String> {
    let f = optimise_function(case.get("f"))
        .ok_or_else(|| format!("no Rust function {}", case.get("f")))?;
    let input = read_named(&dir.join("input.csv"))?;
    let number = |name| one_number(&input, name)?.ok_or(format!("input.csv: no {name}"));
    let (lower, upper, tol) = (number("lower")?, number("upper")?, number("tol")?);
    let maximum = input.get("maximum").is_some_and(|v| v[0] == "TRUE");

    let mut xs = Vec::new();
    let result = roptim::optimize(
        |x| {
            xs.push(x);
            Ok::<_, Error>(f(x))
        },
        lower,
        upper,
        maximum,
        tol,
    );

    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error);
    }
    let opt = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;
    let r_xs = read_column(&dir.join("evals.csv"))?
        .iter()
        .map(|s| parse_r_number(s))
        .collect::<Result<Vec<_>, _>>()?;
    let r_result = read_named(&dir.join("result.csv"))?;
    let r_x = one_number(&r_result, if maximum { "maximum" } else { "minimum" })?
        .ok_or("result.csv: no minimum or maximum")?;
    let r_objective = one_number(&r_result, "objective")?.ok_or("result.csv: no objective")?;

    if xs.len() != r_xs.len() {
        return Err(format!(
            "{} evaluations, R {}: {xs:?} vs R {r_xs:?}",
            xs.len(),
            r_xs.len()
        ));
    }
    let mut problems = Vec::new();
    for (i, (&a, &b)) in xs.iter().zip(&r_xs).enumerate() {
        if a.to_bits() != b.to_bits() {
            problems.push(format!("evaluation {}: x {a:e} vs R {b:e}", i + 1));
        }
    }
    for (what, a, b) in [("x", opt.x, r_x), ("objective", opt.objective, r_objective)] {
        if !identical(a, b) {
            problems.push(format!("{what} {a:e} vs R {b:e}"));
        }
    }
    if !problems.is_empty() {
        problems.truncate(10);
        return Err(problems.join("; "));
    }
    Ok(Checked {
        line: format!(
            "{} evaluations identical, {} {} and objective identical{warnings}",
            xs.len(),
            if maximum { "maximum" } else { "minimum" },
            opt.x
        ),
        identical: xs.len() + 2,
        values: xs.len() + 2,
    })
}

// ---- ascharacter -------------------------------------------------------------------------

pub(crate) fn check_ascharacter(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let rows = read_column(&dir.join("values.csv"))?;
    let mut problems = Vec::new();
    let (mut identical_count, mut values) = (0, 0);
    for row in &rows {
        let cells: Vec<&str> = row.split(',').collect();
        let [x, chr, num] = cells[..] else {
            return Err(format!("values.csv: '{row}'"));
        };
        if x == "NA" {
            continue; // R's NA, which Rust has not (it is a NaN)
        }
        let x = parse_r_number(x)?;
        let rust_chr = as_character(x);
        values += 2;
        if rust_chr == chr {
            identical_count += 1;
        } else {
            problems.push(format!("as.character({x:e}): {rust_chr} vs R {chr}"));
        }
        let r_num = parse_r_number(num)?;
        match as_numeric(chr) {
            Some(v) if v.to_bits() == r_num.to_bits() || (v.is_nan() && r_num.is_nan()) => {
                identical_count += 1;
            }
            other => problems.push(format!("as.numeric(\"{chr}\"): {other:?} vs R {r_num:e}")),
        }
    }
    if !problems.is_empty() {
        let n = problems.len();
        problems.truncate(10);
        return Err(format!("{n} differ: {}", problems.join("; ")));
    }
    Ok(Checked {
        line: format!("{} strings and numbers read back identical", values / 2),
        identical: identical_count,
        values,
    })
}

// ---- ELEFAN ------------------------------------------------------------------------------

/// The options of the case: the arguments R used (`args.csv`) and the case's columns.
fn elefan_options(case: &Case, dir: &Path) -> Result<ElefanOptions, String> {
    let args = read_named(&dir.join("args.csv"))?;
    let method = match case.get("method") {
        "optimise" => TAnchorMethod::Optimise,
        "cross" if logical(case, "cross_max")? => TAnchorMethod::Cross(CrossBin::Max),
        "cross" => {
            let date = args
                .get("cross_date")
                .ok_or("args.csv: no cross_date")?
                .first()
                .and_then(|d| NaiveDate::parse_from_str(d, "%Y-%m-%d").ok())
                .ok_or("args.csv: cross_date")?;
            let mid_length =
                one_number(&args, "cross_midLength")?.ok_or("args.csv: no cross_midLength")?;
            TAnchorMethod::Cross(CrossBin::At { date, mid_length })
        }
        other => return Err(format!("unknown method {other}")),
    };
    Ok(ElefanOptions {
        linf_fix: one_number(&args, "Linf_fix")?,
        linf_range: numbers(&args, "Linf_range")?,
        k_range: numbers(&args, "K_range")?,
        c: one_number(&args, "C")?.unwrap_or(0.0),
        ts: one_number(&args, "ts")?.unwrap_or(0.0),
        restructure: RestructureOptions {
            ma: case.get("MA").parse().map_err(|e| format!("MA: {e}"))?,
            addl_sqrt: logical(case, "addl_sqrt")?,
        },
        agemax: one_number(&args, "agemax")?,
        flagging_out: logical(case, "flagging_out")?,
        method,
    })
}

#[allow(clippy::too_many_lines)] // one comparison per output file
pub(crate) fn check_elefan(case: &Case, dir: &Path) -> Result<Checked, String> {
    let input = fs::read_to_string(dir.join("input.csv")).map_err(|e| e.to_string())?;
    let lfq = LfqData::from_csv_str(&input).map_err(|e| format!("input.csv: {e}"))?;
    let options = elefan_options(case, dir)?;
    let mut evals: Vec<ElefanEvaluation> = Vec::new();
    let result = elefan_with(&lfq, &options, |e| evals.push(*e));

    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error).map(|c| Checked {
            line: format!("{}{warnings}", c.line),
            ..c
        });
    }
    let fit = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;
    let mut problems = Vec::new();

    // elefan::grid (#128): a grid the case writes as "from, to, steps" is R's, bit for bit
    let mut grid_values = 0;
    for (column, r_values) in [
        ("Linf_range", &options.linf_range),
        ("K_range", &options.k_range),
    ] {
        let (Some((from, to, n, log)), Some(r_values)) = (grid_expr(case.get(column)), r_values)
        else {
            continue;
        };
        let x = grid(from, to, n, log).map_err(|e| format!("{column}: grid: {e}"))?;
        if x.len() != r_values.len() || x.iter().zip(r_values).any(|(a, b)| !identical(*a, *b)) {
            problems.push(format!("{column}: grid {x:?} vs R {r_values:?}"));
        }
        grid_values += x.len();
    }

    // evals.csv: Linf,K,t_anchor,agemax,ESP per call of lfqFitCurves
    let rows = read_column(&dir.join("evals.csv"))?;
    if rows.len() != evals.len() {
        return Err(format!("{} fits, R {}", evals.len(), rows.len()));
    }
    let mut scores = CloseCount::default();
    let mut default_k = CloseCount::default();
    let mut exact = 0;
    for (i, (e, row)) in evals.iter().zip(&rows).enumerate() {
        let cells = row
            .split(',')
            .map(parse_r_number)
            .collect::<Result<Vec<_>, _>>()?;
        let [linf, k, t_anchor, agemax, esp] = cells[..] else {
            return Err(format!("evals.csv: '{row}'"));
        };
        let fit_no = i + 1;
        // R's default K_range calls exp() (glibc's on every platform since #68): CLOSE
        if options.k_range.is_none() && e.cell.is_some() {
            default_k.check(&format!("fit {fit_no}: K"), e.par.k, k, &mut problems);
        }
        let k_exact = (options.k_range.is_some() || e.cell.is_none()).then_some(("K", e.par.k, k));
        for (what, a, b) in [
            Some(("Linf", e.par.linf, linf)),
            k_exact,
            Some(("agemax", e.agemax, agemax)),
        ]
        .into_iter()
        .flatten()
        {
            if identical(a, b) {
                exact += 1;
            } else {
                problems.push(format!("fit {fit_no}: {what} {a} vs R {b}"));
            }
        }
        scores.check(
            &format!("fit {fit_no}: t_anchor"),
            e.par.t_anchor,
            t_anchor,
            &mut problems,
        );
        scores.check(&format!("fit {fit_no}: ESP"), e.esp, esp, &mut problems);
    }

    // score_mat.csv: K down, Linf across, with R's dimnames
    let text = fs::read_to_string(dir.join("score_mat.csv")).map_err(|e| e.to_string())?;
    let mut lines = text.lines();
    let header: Vec<&str> = lines
        .next()
        .ok_or("score_mat.csv: empty")?
        .split(',')
        .collect();
    let r_linf_names: Vec<&str> = header[1..].to_vec();
    let rust_linf_names: Vec<&str> = fit.linf_names.iter().map(String::as_str).collect();
    if rust_linf_names != r_linf_names {
        problems.push(format!(
            "Linf names {rust_linf_names:?} vs R {r_linf_names:?}"
        ));
    }
    let mut score_mat = CloseCount::default();
    let mut n_rows = 0;
    for (ki, line) in lines.enumerate() {
        n_rows += 1;
        let cells: Vec<&str> = line.split(',').collect();
        if fit.k_names.get(ki).map(String::as_str) != Some(cells[0]) {
            problems.push(format!(
                "K name {}: {:?} vs R {}",
                ki + 1,
                fit.k_names.get(ki),
                cells[0]
            ));
        }
        if cells.len() != fit.linfs.len() + 1 {
            return Err(format!(
                "score_mat.csv: row {} has {} cells",
                ki + 1,
                cells.len()
            ));
        }
        for (li, cell) in cells[1..].iter().enumerate() {
            score_mat.check(
                &format!("score_mat[{}, {}]", ki + 1, li + 1),
                fit.score_mat[[ki, li]],
                parse_r_number(cell)?,
                &mut problems,
            );
        }
    }
    if n_rows != fit.ks.len() {
        problems.push(format!("{} rows of score_mat, R {n_rows}", fit.ks.len()));
    }
    let names = fit.linf_names.len() + fit.k_names.len();

    // result.csv: the estimates
    let result = read_named(&dir.join("result.csv"))?;
    let r = |name: &str| -> Result<f64, String> {
        one_number(&result, name)?.ok_or(format!("result.csv: no {name}"))
    };
    let par = fit.par;
    #[allow(clippy::cast_precision_loss)] // ncohort is small
    let ncohort = fit.ncohort as f64;
    for (what, a, b) in [
        ("Linf", par.linf, r("Linf")?),
        ("K", par.k, r("K")?),
        ("C", par.c, r("C")?),
        ("ts", par.ts, r("ts")?),
        ("ncohort", ncohort, r("ncohort")?),
        ("agemax", fit.agemax, r("agemax")?),
    ] {
        if identical(a, b) {
            exact += 1;
        } else {
            problems.push(format!("{what} {a} vs R {b}"));
        }
    }
    let mut estimates = CloseCount::default();
    for (what, a, b) in [
        ("t_anchor", par.t_anchor, r("t_anchor")?),
        ("phiL", par.phi_l, r("phiL")?),
        ("Rn_max", fit.rn_max, r("Rn_max")?),
        ("fESP", fit.rn_max, r("fESP")?),
        ("ASP", fit.restructured.asp, r("ASP")?),
    ] {
        estimates.check(what, a, b, &mut problems);
    }

    if !problems.is_empty() {
        let n = problems.len();
        problems.truncate(10);
        return Err(format!("{n} differ: {}", problems.join("; ")));
    }
    let close_identical =
        scores.identical + score_mat.identical + estimates.identical + default_k.identical;
    let close_values = scores.values + score_mat.values + estimates.values + default_k.values;
    let max_abs = scores
        .max_abs
        .max(score_mat.max_abs)
        .max(estimates.max_abs)
        .max(default_k.max_abs);
    let grid_line = if grid_values == 0 {
        String::new()
    } else {
        format!(", grid {grid_values}/{grid_values} identical")
    };
    let default_k = if default_k.values == 0 {
        String::new()
    } else {
        format!(
            ", default K {}/{} identical",
            default_k.identical, default_k.values
        )
    };
    Ok(Checked {
        line: format!(
            "{} x {} grid, {} fits: t_anchor and ESP {}/{} identical, score_mat {}/{} and names identical{default_k}{grid_line}, par Linf {} K {} t_anchor {} (max |diff| {max_abs:.1e}){warnings}",
            fit.linfs.len(),
            fit.ks.len(),
            evals.len(),
            scores.identical,
            scores.values,
            score_mat.identical,
            score_mat.values,
            par.linf,
            par.k,
            par.t_anchor,
        ),
        identical: exact + close_identical + names + grid_values,
        values: exact + close_values + names + grid_values,
    })
}
