//! The `recruitment` family: `recruitment(param, tsample, catch_column, plot = FALSE)`
//! (`reference/cases/recruitment.csv`).
//!
//! `CLOSE`: `ti`, `tS_frac`, `all_recruits`, `mean_recruits` and `per_recruits`. `EXACT`:
//! `cor_months` (whole numbers, 13 included, or NaN), `months`, `months_abb` and whether R
//! returns vectors (one catch set) or matrices; R's errors.

use std::fs;
use std::path::Path;

use ndarray::{Array2, ArrayView2};
use parrotfish_core::growth::{Recruitment, RecruitmentParams, recruitment};
use parrotfish_core::mortality::{AgeClasses, Catch};

use crate::{
    Case, Checked, CloseCount, compare_error, parse_r_number, r_conditions, read_column,
    read_name_values, read_numbers, read_rows,
};

/// A `set1, set2, ...` file of R's (a row per catch) as a matrix.
fn read_sets(path: &Path) -> Result<Array2<f64>, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let ncol = text.lines().next().ok_or("empty")?.split(',').count();
    let rows = read_rows(path)?;
    let mut cells = Vec::with_capacity(rows.len() * ncol);
    for row in &rows {
        for cell in row {
            cells.push(parse_r_number(cell)?);
        }
    }
    Array2::from_shape_vec((rows.len(), ncol), cells).map_err(|e| e.to_string())
}

/// Compares a matrix of Rust's with R's, `CLOSE` or (`exact`) bit for bit.
fn compare_sets(
    what: &str,
    rust: ArrayView2<'_, f64>,
    r: &Array2<f64>,
    exact: bool,
    count: &mut CloseCount,
    problems: &mut Vec<String>,
) {
    if rust.dim() != r.dim() {
        problems.push(format!("{what}: {:?} vs R {:?}", rust.dim(), r.dim()));
        return;
    }
    for ((i, j), &r) in r.indexed_iter() {
        let v = rust[[i, j]];
        let at = format!("{what}[{}, {}]", i + 1, j + 1);
        if exact && !(v == r || v.is_nan() && r.is_nan()) {
            problems.push(format!("{at}: {v} vs R {r} (EXACT)"));
        } else {
            count.check(&at, v, r, problems);
        }
    }
}

pub fn check_recruitment(_case: &Case, dir: &Path) -> Result<Checked, String> {
    // param.csv: Linf, K, t0, D, C and ts as param has them; R's ifelse() takes the first
    // element of t0, D, C and ts
    let mut values: Vec<(String, f64)> = Vec::new();
    for (name, value) in read_name_values(&dir.join("param.csv"))? {
        let first = value.split(' ').next().unwrap_or_default();
        values.push((name, parse_r_number(first)?));
    }
    let get = |name: &str| values.iter().find(|(n, _)| n == name).map(|(_, v)| *v);
    // midlengths.csv: a column length (numbers) or label (text)
    let ml_path = dir.join("midlengths.csv");
    let text = fs::read_to_string(&ml_path).map_err(|e| e.to_string())?;
    let (numeric, labels) = match text.lines().next() {
        Some("length") => (read_numbers(&ml_path)?, Vec::new()),
        Some("label") => (Vec::new(), read_column(&ml_path)?),
        other => return Err(format!("midlengths.csv: header {other:?}")),
    };
    let label_refs: Vec<&str> = labels.iter().map(String::as_str).collect();
    let mid_lengths = if labels.is_empty() {
        AgeClasses::Numeric(&numeric)
    } else {
        AgeClasses::Labels(&label_refs)
    };
    let catch_text = fs::read_to_string(dir.join("catch.csv")).map_err(|e| e.to_string())?;
    let header = catch_text
        .lines()
        .next()
        .ok_or("catch.csv: empty")?
        .to_owned();
    let catch_values = read_sets(&dir.join("catch.csv"))?;
    let vector: Vec<f64> = catch_values.column(0).to_vec();
    let catch = if header == "catch" {
        Catch::Vector(&vector)
    } else if header.starts_with("frame") {
        Catch::Frame(catch_values.view())
    } else {
        Catch::Matrix(catch_values.view())
    };
    let tsample = read_numbers(&dir.join("tsample.csv"))?;
    // args.csv: catch_column, counted from 1 (R's NA: no row)
    let mut catch_column: Option<Vec<usize>> = None;
    for (name, value) in read_name_values(&dir.join("args.csv"))? {
        if name != "catch_column" {
            return Err(format!("args.csv: {name}"));
        }
        let cols = value
            .split(' ')
            .map(|c| {
                c.parse::<usize>()
                    .map_err(|e| format!("catch_column {c}: {e}"))
                    .map(|c| c - 1)
            })
            .collect::<Result<_, _>>()?;
        catch_column = Some(cols);
    }

    let mut param = RecruitmentParams::new(mid_lengths, catch, get("Linf"), get("K"));
    param.t0 = get("t0");
    param.d = get("D").unwrap_or(1.0);
    param.c = get("C").unwrap_or(0.0);
    param.ts = get("ts").unwrap_or(0.0);
    let result = recruitment(&param, &tsample, catch_column.as_deref());

    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error);
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;
    compare(&rust, dir, &warnings)
}

fn compare(rust: &Recruitment, dir: &Path, warnings: &str) -> Result<Checked, String> {
    let mut problems = Vec::new();
    let mut count = CloseCount::default();
    let shape = read_name_values(&dir.join("shape.csv"))?;
    let flag = |name: &str| shape.iter().any(|(n, v)| n == name && v == "TRUE");
    if rust.vectors != flag("vectors") {
        problems.push(format!(
            "vectors: {} vs R {}",
            rust.vectors,
            flag("vectors")
        ));
    }
    if rust.months_abb.is_some() != flag("months_abb") {
        problems.push(format!("months_abb given: R {}", flag("months_abb")));
    }
    compare_sets(
        "ti",
        rust.ti.view(),
        &read_sets(&dir.join("ti.csv"))?,
        false,
        &mut count,
        &mut problems,
    );
    compare_sets(
        "tS_frac",
        rust.ts_frac.view(),
        &read_sets(&dir.join("ts_frac.csv"))?,
        false,
        &mut count,
        &mut problems,
    );
    compare_sets(
        "cor_months",
        rust.cor_months.view(),
        &read_sets(&dir.join("cor_months.csv"))?,
        true,
        &mut count,
        &mut problems,
    );
    // months.csv: month, months_abb (when given), all1, ..., mean_recruits, per_recruits
    let months_path = dir.join("months.csv");
    let text = fs::read_to_string(&months_path).map_err(|e| e.to_string())?;
    let header: Vec<&str> = text
        .lines()
        .next()
        .ok_or("months.csv: empty")?
        .split(',')
        .collect();
    let sets = rust.all_recruits.ncols();
    let offset = if rust.months_abb.is_some() { 2 } else { 1 };
    if header.len() != offset + sets + 2 {
        return Err(format!("months.csv: {header:?}, Rust {sets} set(s)"));
    }
    let rows = read_rows(&months_path)?;
    if rows.len() != 12 {
        return Err(format!("months.csv: {} rows", rows.len()));
    }
    for (m, row) in rows.iter().enumerate() {
        if row[0] != rust.months[m].to_string() {
            problems.push(format!(
                "months[{}]: {} vs R {}",
                m + 1,
                rust.months[m],
                row[0]
            ));
        }
        if let Some(abb) = rust.months_abb
            && row[1] != abb[m]
        {
            problems.push(format!("months_abb[{}]: {} vs R {}", m + 1, abb[m], row[1]));
        }
        for j in 0..sets {
            count.check(
                &format!("all_recruits[{}, {}]", m + 1, j + 1),
                rust.all_recruits[[m, j]],
                parse_r_number(&row[offset + j])?,
                &mut problems,
            );
        }
        count.check(
            &format!("mean_recruits[{}]", m + 1),
            rust.mean_recruits[m],
            parse_r_number(&row[offset + sets])?,
            &mut problems,
        );
        count.check(
            &format!("per_recruits[{}]", m + 1),
            rust.per_recruits[m],
            parse_r_number(&row[offset + sets + 1])?,
            &mut problems,
        );
    }
    let peak = rust
        .mean_recruits
        .iter()
        .enumerate()
        .fold((0, f64::NEG_INFINITY), |(bm, bv), (m, &v)| {
            if v > bv { (m + 1, v) } else { (bm, bv) }
        })
        .0;
    count.finish(
        &format!("{sets} set(s), peak month {peak}:"),
        warnings,
        problems,
    )
}
