//! The `powellwetherall` family: `powell_wetherall(param, catch_columns, reg_int = reg_int)`
//! (`reference/cases/powellwetherall.csv`).
//!
//! `CLOSE`: `Lprime`, `Lmean_Lprime`, `Linf_est`, `se_Linf`, `confidenceInt_Linf`, `ZK`,
//! `se_ZK` and `confidenceInt_ZK`. `EXACT`: R's errors.

use std::path::Path;

use parrotfish_core::mortality::{Catch, powell_wetherall};

use crate::{
    Case, CatchCurveClasses, CatchKind, Checked, CloseCount, compare_error, parse_r_number,
    r_conditions, r_index, read_classes_catch, read_name_values, read_rows,
};

pub fn check_powellwetherall(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let (classes, catch, kind) = read_classes_catch(dir)?;
    let CatchCurveClasses::MidLengths(mid_lengths) = classes else {
        return Err("powellwetherall: no midlengths.csv".to_owned());
    };
    let mut columns: Option<Vec<usize>> = None;
    let mut reg_int: Option<(usize, usize)> = None;
    for (name, value) in read_name_values(&dir.join("param.csv"))? {
        match name.as_str() {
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
            "reg_int" => {
                let rows: Vec<usize> = value
                    .split_whitespace()
                    .map(r_index)
                    .collect::<Result<_, _>>()?;
                let [first, last] = rows[..] else {
                    return Err(format!("reg_int {value}: not two rows"));
                };
                reg_int = Some((first, last));
            }
            other => return Err(format!("param.csv: {other}")),
        }
    }
    let reg_int = reg_int.ok_or("param.csv: no reg_int")?;
    let catch = match kind {
        CatchKind::Vector => Catch::Vector(catch.as_slice().ok_or("catch.csv: not contiguous")?),
        CatchKind::Matrix => Catch::Matrix(catch.view()),
        CatchKind::Frame => Catch::Frame(catch.view()),
    };
    let result = powell_wetherall(&mid_lengths, catch, columns.as_deref(), reg_int);

    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error);
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;
    let mut problems = Vec::new();
    let mut count = CloseCount::default();

    let points = read_rows(&dir.join("points.csv"))?;
    if points.len() != rust.lprime.len() || points.len() != rust.lmean_lprime.len() {
        return Err(format!("{} points, R {}", rust.lprime.len(), points.len()));
    }
    for (i, row) in points.iter().enumerate() {
        let [lprime, lmean_lprime] = &row[..] else {
            return Err(format!("points.csv row {}: {row:?}", i + 1));
        };
        count.check(
            &format!("Lprime[{i}]"),
            rust.lprime[i],
            parse_r_number(lprime)?,
            &mut problems,
        );
        count.check(
            &format!("Lmean_Lprime[{i}]"),
            rust.lmean_lprime[i],
            parse_r_number(lmean_lprime)?,
            &mut problems,
        );
    }

    let names = [
        "Linf_est",
        "se_Linf",
        "confidenceInt_Linf_lo",
        "confidenceInt_Linf_up",
        "ZK",
        "se_ZK",
        "confidenceInt_ZK_lo",
        "confidenceInt_ZK_up",
    ];
    let values = [
        rust.linf,
        rust.se_linf,
        rust.conf_int_linf[0],
        rust.conf_int_linf[1],
        rust.zk,
        rust.se_zk,
        rust.conf_int_zk[0],
        rust.conf_int_zk[1],
    ];
    let r = read_name_values(&dir.join("result.csv"))?;
    if r.len() != names.len() {
        return Err(format!("result.csv: {} values", r.len()));
    }
    for ((name, r_value), (expected, value)) in r.iter().zip(names.iter().zip(values)) {
        if name != expected {
            return Err(format!("result.csv: {name}, expected {expected}"));
        }
        count.check(name, value, parse_r_number(r_value)?, &mut problems);
    }
    count.finish(
        &format!(
            "Linf {:.6}, ZK {:.6}, {} points:",
            rust.linf, rust.zk, rust.fit.cases
        ),
        &warnings,
        problems,
    )
}
