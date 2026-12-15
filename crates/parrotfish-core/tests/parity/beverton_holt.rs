//! The `zbevertonholt` family: `Z_BevertonHolt(param, catch_columns, Lprime_tprime)`
//! (`reference/cases/zbevertonholt.csv`).
//!
//! `CLOSE`: `Lmean` or `tmean`, `Lprime` or `tprime`, and `Z`. `EXACT`: R's errors.

use std::path::Path;

use parrotfish_core::mortality::{AgeClasses, Catch, z_beverton_holt, z_beverton_holt_age};

use crate::{
    Case, CatchCurveClasses, CatchKind, Checked, CloseCount, compare_error, parse_r_number,
    r_conditions, r_index, read_classes_catch, read_name_values,
};

pub fn check_zbevertonholt(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let (classes, catch, kind) = read_classes_catch(dir)?;
    let (mut linf, mut k, mut prime) = (f64::NAN, f64::NAN, f64::NAN);
    let mut columns: Option<Vec<usize>> = None;
    for (name, value) in read_name_values(&dir.join("param.csv"))? {
        match name.as_str() {
            "Linf" => linf = parse_r_number(&value)?,
            "K" => k = parse_r_number(&value)?,
            "Lprime_tprime" => prime = parse_r_number(&value)?,
            // R's NA: none; empty: numeric(0)
            "catch_columns" if value == "NA" => {}
            "catch_columns" => {
                columns = Some(
                    value
                        .split_whitespace()
                        .map(r_index)
                        .collect::<Result<_, _>>()?,
                );
            }
            other => return Err(format!("param.csv: {other}")),
        }
    }
    let catch = match kind {
        CatchKind::Vector => Catch::Vector(catch.as_slice().ok_or("catch.csv: not contiguous")?),
        CatchKind::Matrix => Catch::Matrix(catch.view()),
        CatchKind::Frame => Catch::Frame(catch.view()),
    };
    let columns = columns.as_deref();
    let (result, names) = match &classes {
        CatchCurveClasses::MidLengths(ml) => (
            z_beverton_holt(ml, catch, linf, k, prime, columns),
            ["Lmean", "Lprime", "Z"],
        ),
        CatchCurveClasses::Ages(ages) => (
            z_beverton_holt_age(AgeClasses::Numeric(ages), catch, prime, columns),
            ["tmean", "tprime", "Z"],
        ),
        CatchCurveClasses::AgeLabels(labels) => {
            let labels: Vec<&str> = labels.iter().map(String::as_str).collect();
            (
                z_beverton_holt_age(AgeClasses::Labels(&labels), catch, prime, columns),
                ["tmean", "tprime", "Z"],
            )
        }
    };

    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error);
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;
    let r = read_name_values(&dir.join("result.csv"))?;
    let mut problems = Vec::new();
    let mut count = CloseCount::default();
    for ((name, r_value), (expected, value)) in r
        .iter()
        .zip(names.iter().zip([rust.mean, rust.prime, rust.z]))
    {
        if name != expected {
            return Err(format!("result.csv: {name}, expected {expected}"));
        }
        count.check(name, value, parse_r_number(r_value)?, &mut problems);
    }
    count.finish(&format!("Z {:.6}:", rust.z), &warnings, problems)
}
