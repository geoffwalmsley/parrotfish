//! The `predictmod_ypr` family: `predict_mod(param, type = "ypr", ...)`
//! (`reference/cases/predictmod_ypr.csv`).
//!
//! `CLOSE`: every value of the result (`FM_change`, `Lc`, `tc`, each run's columns, `df_Es`,
//! `currents`), and which columns R has. `EXACT`: R's errors.

use std::path::Path;

use parrotfish_core::prediction::{
    LwUnit, Ypr, YprOptions, YprParams, YprRefPoints, predict_mod_ypr,
};
use parrotfish_core::selectivity::SelectionCurve;

use crate::selectivity::read_s_list;
use crate::{
    Case, Checked, CloseCount, compare_error, parse_r_number, r_conditions, read_name_values,
    read_numbers,
};

pub fn numbers(value: &str) -> Result<Vec<f64>, String> {
    value.split_whitespace().map(parse_r_number).collect()
}

pub fn scalar(value: &str) -> Result<f64, String> {
    match numbers(value)?.as_slice() {
        [x] => Ok(*x),
        other => Err(format!("'{value}': {} values, expected 1", other.len())),
    }
}

fn read_inputs(dir: &Path) -> Result<(YprParams, YprOptions), String> {
    let mut param = YprParams::new(f64::NAN, f64::NAN);
    for (name, value) in read_name_values(&dir.join("param.csv"))? {
        match name.as_str() {
            "Linf" => param.linf = Some(scalar(&value)?),
            "Winf" => param.winf = Some(scalar(&value)?),
            "K" => param.k = scalar(&value)?,
            "t0" => param.t0 = Some(scalar(&value)?),
            "M" => param.m = scalar(&value)?,
            "a" => param.a = Some(scalar(&value)?),
            "b" => param.b = Some(scalar(&value)?),
            "tr" => param.tr = Some(scalar(&value)?),
            "Lr" => param.lr = Some(scalar(&value)?),
            "tc" => param.tc = Some(scalar(&value)?),
            "Lc" => param.lc = Some(scalar(&value)?),
            "midLengths" => param.mid_lengths = Some(numbers(&value)?),
            other => return Err(format!("param.csv: {other}")),
        }
    }
    let mut options = YprOptions::default();
    let mut s_list_length = None;
    let mut lw_unit = None;
    for (name, value) in read_name_values(&dir.join("args.csv"))? {
        match name.as_str() {
            "FM_change" => options.fm_change = Some(numbers(&value)?),
            "E_change" => options.e_change = Some(numbers(&value)?),
            "Lc_change" => options.lc_change = Some(numbers(&value)?),
            "tc_change" => options.tc_change = Some(numbers(&value)?),
            "curr.E" => options.curr_e = Some(scalar(&value)?),
            "curr.Lc" => options.curr_lc = Some(scalar(&value)?),
            "Lmin" => options.lmin = Some(scalar(&value)?),
            "Lincr" => options.lincr = Some(scalar(&value)?),
            "LW_unit" => lw_unit = Some(value),
            "FM_relative" => options.fm_relative = value == "TRUE",
            "s_list_length" => {
                s_list_length = Some(value.parse::<usize>().map_err(|e| e.to_string())?);
            }
            other => return Err(format!("args.csv: {other}")),
        }
    }
    // an s_list of one element is R's knife edge, as NA (length(s_list) == 1)
    if s_list_length.is_some_and(|n| n > 1) {
        let (name, mut s_list) = read_s_list(dir)?;
        s_list.selec_type = name
            .parse::<SelectionCurve>()
            .map_err(|e| format!("s_list.csv: {e}"))?;
        options.s_list = Some(s_list);
    }
    if let Some(unit) = lw_unit {
        // parsed in check_predictmod_ypr, where R's error is compared
        options.lw_unit = match unit.as_str() {
            "kg" => LwUnit::Kg,
            "g" => LwUnit::G,
            _ => return Err(format!("unit:{unit}")),
        };
    }
    Ok((param, options))
}

/// A data frame R wrote: its header and rows of numbers.
pub fn read_frame(path: &Path) -> Result<(Vec<String>, Vec<Vec<f64>>), String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut lines = text.lines();
    let header = lines
        .next()
        .ok_or_else(|| format!("{}: empty", path.display()))?
        .split(',')
        .map(str::to_owned)
        .collect();
    let rows = lines
        .map(|line| line.split(',').map(parse_r_number).collect())
        .collect::<Result<_, _>>()?;
    Ok((header, rows))
}

/// Compares R's columns with Rust's, by name: the same columns, then the values.
fn compare_columns(
    what: &str,
    r_header: &[String],
    r_rows: &[&Vec<f64>],
    rust: &[(&str, Option<&[f64]>)],
    count: &mut CloseCount,
    problems: &mut Vec<String>,
) {
    let rust_names: Vec<&str> = rust
        .iter()
        .filter(|(_, v)| v.is_some())
        .map(|(n, _)| *n)
        .collect();
    let r_names: Vec<&str> = r_header.iter().map(String::as_str).collect();
    if rust_names != r_names {
        problems.push(format!("{what}: columns {rust_names:?} vs R {r_names:?}"));
        return;
    }
    for (c, (name, values)) in rust.iter().filter(|(_, v)| v.is_some()).enumerate() {
        let values = values.unwrap_or_default();
        if values.len() != r_rows.len() {
            problems.push(format!(
                "{what} {name}: {} values vs R {}",
                values.len(),
                r_rows.len()
            ));
            continue;
        }
        for (j, (&v, row)) in values.iter().zip(r_rows).enumerate() {
            count.check(&format!("{what} {name}[{}]", j + 1), v, row[c], problems);
        }
    }
}

pub fn compare_vector(
    what: &str,
    rust: &[f64],
    r: &[f64],
    count: &mut CloseCount,
    p: &mut Vec<String>,
) {
    if rust.len() != r.len() {
        p.push(format!("{what}: {} values vs R {}", rust.len(), r.len()));
        return;
    }
    for (j, (&a, &b)) in rust.iter().zip(r).enumerate() {
        count.check(&format!("{what}[{}]", j + 1), a, b, p);
    }
}

fn ref_point_columns(rp: &[YprRefPoints]) -> Vec<(&'static str, Option<Vec<f64>>)> {
    let col = |f: fn(&YprRefPoints) -> f64| Some(rp.iter().map(f).collect::<Vec<_>>());
    let opt = |f: fn(&YprRefPoints) -> Option<f64>| rp.iter().map(f).collect::<Option<Vec<f64>>>();
    vec![
        ("Lc", col(|r| r.lc)),
        ("tc", col(|r| r.tc)),
        ("F01", col(|r| r.f01)),
        ("Fmax", col(|r| r.fmax)),
        ("F05", opt(|r| r.f05)),
        ("E01", col(|r| r.e01)),
        ("Emax", col(|r| r.emax)),
        ("E05", opt(|r| r.e05)),
    ]
}

fn compare_ypr(rust: &Ypr, dir: &Path, warnings: &str) -> Result<Checked, String> {
    let mut problems = Vec::new();
    let mut count = CloseCount::default();
    let p = &mut problems;
    compare_vector(
        "FM_change",
        &rust.fm_change,
        &read_numbers(&dir.join("FM_change.csv"))?,
        &mut count,
        p,
    );
    compare_vector(
        "Lc",
        &rust.lc,
        &read_numbers(&dir.join("Lc.csv"))?,
        &mut count,
        p,
    );
    compare_vector(
        "tc",
        &rust.tc,
        &read_numbers(&dir.join("tc.csv"))?,
        &mut count,
        p,
    );

    let (header, rows) = read_frame(&dir.join("runs.csv"))?;
    // the rows of each run, without the run column
    let mut by_run: Vec<Vec<Vec<f64>>> = Vec::new();
    for row in &rows {
        let run = crate::r_index(&format!("{}", row[0]))?;
        if run >= by_run.len() {
            by_run.resize(run + 1, Vec::new());
        }
        by_run[run].push(row[1..].to_vec());
    }
    if by_run.len() != rust.runs.len() {
        p.push(format!("{} runs vs R {}", rust.runs.len(), by_run.len()));
    } else {
        for (i, (run, r_rows)) in rust.runs.iter().zip(&by_run).enumerate() {
            let r_rows: Vec<&Vec<f64>> = r_rows.iter().collect();
            compare_columns(
                &format!("run {}", i + 1),
                &header[1..],
                &r_rows,
                &[
                    ("FM", Some(&run.fm)),
                    ("E", Some(&run.e)),
                    ("Ty", run.ty.as_deref()),
                    ("Ly", run.ly.as_deref()),
                    ("Wy", run.wy.as_deref()),
                    ("Y_R.rel", Some(&run.y_r_rel)),
                    ("B_R.rel", Some(&run.b_r_rel)),
                    ("Y_R", run.y_r.as_deref()),
                    ("B_R", run.b_r.as_deref()),
                    ("B_R.percent", run.b_r_percent.as_deref()),
                ],
                &mut count,
                p,
            );
        }
    }

    let (header, rows) = read_frame(&dir.join("df_Es.csv"))?;
    let columns = ref_point_columns(&rust.ref_points);
    let columns: Vec<(&str, Option<&[f64]>)> =
        columns.iter().map(|(n, v)| (*n, v.as_deref())).collect();
    compare_columns(
        "df_Es",
        &header,
        &rows.iter().collect::<Vec<_>>(),
        &columns,
        &mut count,
        p,
    );

    let currents_csv = dir.join("currents.csv");
    match (&rust.currents, currents_csv.is_file()) {
        (None, false) => {}
        (Some(c), true) => {
            let (header, rows) = read_frame(&currents_csv)?;
            let values = [
                ("curr.Lc", c.curr_lc),
                ("curr.tc", c.curr_tc),
                ("curr.E", c.curr_e),
                ("curr.F", c.curr_f),
                ("curr.YPR", c.curr_ypr),
                ("curr.YPR.rel", c.curr_ypr_rel),
                ("curr.BPR", c.curr_bpr),
                ("curr.BPR.rel", c.curr_bpr_rel),
            ];
            let vectors: Vec<Vec<f64>> = values.iter().map(|(_, v)| vec![*v]).collect();
            let columns: Vec<(&str, Option<&[f64]>)> = values
                .iter()
                .zip(&vectors)
                .map(|((n, _), v)| (*n, Some(v.as_slice())))
                .collect();
            compare_columns(
                "currents",
                &header,
                &rows.iter().collect::<Vec<_>>(),
                &columns,
                &mut count,
                p,
            );
        }
        (rust, _) => p.push(format!(
            "currents: Rust {}, R {}",
            if rust.is_some() { "has them" } else { "none" },
            if currents_csv.is_file() {
                "has them"
            } else {
                "none"
            }
        )),
    }

    let fmax: Vec<String> = rust
        .ref_points
        .iter()
        .take(4)
        .map(|r| format!("{}", r.fmax))
        .collect();
    count.finish(
        &format!("{} runs, Fmax {}:", rust.runs.len(), fmax.join(" ")),
        warnings,
        problems,
    )
}

pub fn check_predictmod_ypr(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let (r_error, warnings) = r_conditions(dir);
    let result = match read_inputs(dir) {
        Ok((param, options)) => predict_mod_ypr(&param, &options),
        // an LW_unit R rejects: Rust's parse gives Rust's error
        Err(e) if e.starts_with("unit:") => e["unit:".len()..]
            .parse::<LwUnit>()
            .map(|_| unreachable!("parsed above")),
        Err(e) => return Err(e),
    };
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error);
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;
    compare_ypr(&rust, dir, &warnings)
}
