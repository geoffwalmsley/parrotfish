//! The `zcpue` family: `Z_CPUE(param, method, omit_age1)` (`reference/cases/zcpue.csv`).
//!
//! `CLOSE`: every Z of `Z_mat` and Heincke's and Robson and Chapman's `Z`. `EXACT`: the names
//! and kinds of `Z_mat`'s columns, the cohort labels and R's errors. The inputs Rust rejects
//! (TECHNICAL.md, "Differences between Rust and R") are checked against what R does with
//! them: `NULL` for an unknown method, NA or a stop for too few age groups, a stop or a
//! result for vectors of different lengths.

use std::fs;
use std::path::Path;

use parrotfish_core::Error;
use parrotfish_core::mortality::{AgeClasses, ZCpue, ZCpueMethod, ZMatValues, z_cpue};

use crate::{
    Case, Checked, CloseCount, compare_error, parse_r_number, r_conditions, read_column,
    read_name_values, read_numbers,
};

pub fn check_zcpue(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let cohort = read_column(&dir.join("cohort.csv"))?;
    let cohort: Vec<&str> = cohort.iter().map(String::as_str).collect();
    let ages_path = dir.join("ages.csv");
    let ages_text = fs::read_to_string(&ages_path).map_err(|e| e.to_string())?;
    let is_numeric = match ages_text.lines().next() {
        Some("age") => true,
        Some("label") => false,
        other => return Err(format!("ages.csv: header {other:?}")),
    };
    let (numeric, labels) = if is_numeric {
        (read_numbers(&ages_path)?, Vec::new())
    } else {
        (Vec::new(), read_column(&ages_path)?)
    };
    let label_refs: Vec<&str> = labels.iter().map(String::as_str).collect();
    let ages = if is_numeric {
        AgeClasses::Numeric(&numeric)
    } else {
        AgeClasses::Labels(&label_refs)
    };
    let cpue = read_numbers(&dir.join("cpue.csv"))?;
    let (mut method, mut omit_age1) = (String::new(), false);
    for (name, value) in read_name_values(&dir.join("param.csv"))? {
        match name.as_str() {
            "method" => method = value,
            "omit_age1" => omit_age1 = value == "TRUE",
            other => return Err(format!("param.csv: {other}")),
        }
    }
    let result = method
        .parse::<ZCpueMethod>()
        .and_then(|m| z_cpue(&cohort, ages, &cpue, m, omit_age1));

    let (r_error, warnings) = r_conditions(dir);
    // the inputs Rust rejects, against what R does with them
    match &result {
        Err(e @ Error::UnknownZCpueMethod(_)) => {
            return if dir.join("null.txt").is_file() {
                Ok(Checked::error(format!(
                    "Rust rejects ({e}); R returns NULL"
                )))
            } else {
                Err(format!("Rust rejects ({e}); R does not return NULL"))
            };
        }
        Err(e @ Error::TooFewCpueAgeGroups { .. }) => {
            return match &r_error {
                Some(r) if r.contains("attempt to select less than one element") => {
                    Ok(Checked::error(format!("Rust rejects ({e}); R stops: {r}")))
                }
                Some(r) => Err(format!("Rust rejects ({e}); R stops with '{r}'")),
                None => {
                    let z = r_z(dir)?;
                    if z.is_nan() {
                        Ok(Checked::error(format!("Rust rejects ({e}); R gives NA")))
                    } else {
                        Err(format!("Rust rejects ({e}); R gives {z}"))
                    }
                }
            };
        }
        Err(e @ Error::CpueLengthMismatch { .. }) => {
            return match &r_error {
                Some(r) if r.contains("replacement has") => {
                    Ok(Checked::error(format!("Rust rejects ({e}); R stops: {r}")))
                }
                Some(r) => Err(format!("Rust rejects ({e}); R stops with '{r}'")),
                None if dir.join("Z_mat.csv").is_file() => Ok(Checked::error(format!(
                    "Rust rejects ({e}); R reads past the end{warnings}"
                ))),
                None => Err(format!("Rust rejects ({e}); R gives no Z_mat")),
            };
        }
        _ => {}
    }
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error);
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;
    let mut problems = Vec::new();
    let mut count = CloseCount::default();
    match &rust {
        ZCpue::Z(z) => {
            count.check("Z", *z, r_z(dir)?, &mut problems);
            count.finish(&format!("Z {z:.6}:"), &warnings, problems)
        }
        ZCpue::ZMat(zmat) => {
            let kinds = read_name_values(&dir.join("columns.csv"))?;
            let text = fs::read_to_string(dir.join("Z_mat.csv")).map_err(|e| e.to_string())?;
            let mut lines = text.lines();
            let header: Vec<&str> = lines.next().ok_or("Z_mat.csv: empty")?.split(',').collect();
            let rows: Vec<Vec<&str>> = lines.map(|l| l.split(',').collect()).collect();
            if zmat.columns.len() != kinds.len() || header.len() != kinds.len() {
                return Err(format!(
                    "{} columns, R {} ({:?})",
                    zmat.columns.len(),
                    kinds.len(),
                    header
                ));
            }
            for (j, (column, (name, kind))) in zmat.columns.iter().zip(&kinds).enumerate() {
                if column.name != *name || header[j] != name {
                    problems.push(format!("column {}: {} vs R {name}", j + 1, column.name));
                    continue;
                }
                match (&column.values, kind.as_str()) {
                    (ZMatValues::Cohort(labels), "label") => {
                        let r: Vec<&str> = rows.iter().map(|row| row[j]).collect();
                        if *labels != r {
                            problems.push(format!("{name}: {labels:?} vs R {r:?}"));
                        }
                    }
                    (ZMatValues::Z(z), "Z") => {
                        if z.len() != rows.len() {
                            problems.push(format!("{name}: {} rows vs R {}", z.len(), rows.len()));
                            continue;
                        }
                        for (k, (&v, row)) in z.iter().zip(&rows).enumerate() {
                            count.check(
                                &format!("{name}[{}]", k + 1),
                                v,
                                parse_r_number(row[j])?,
                                &mut problems,
                            );
                        }
                    }
                    (_, kind) => problems.push(format!("{name}: kind differs from R's {kind}")),
                }
            }
            count.finish(
                &format!("Z_mat {} x {}:", rows.len(), header.len()),
                &warnings,
                problems,
            )
        }
    }
}

/// R's `Z` (`result.csv`).
fn r_z(dir: &Path) -> Result<f64, String> {
    let values = read_name_values(&dir.join("result.csv"))?;
    match values.as_slice() {
        [(name, value)] if name == "Z" => parse_r_number(value),
        other => Err(format!("result.csv: {other:?}")),
    }
}
