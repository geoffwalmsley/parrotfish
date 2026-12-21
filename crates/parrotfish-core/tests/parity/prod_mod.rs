//! The `prodmod` family: `prod_mod(data, plot = FALSE)` (`reference/cases/prodmod.csv`).
//!
//! `CLOSE`: `year`, `Y`, `f`, `CPUE`, `ln_CPUE`, the two regressions' `a` and `b`, MSY, fMSY
//! and the virgin biomass of both models. `EXACT`: R's errors. The input Rust rejects
//! (TECHNICAL.md, "Differences between Rust and R") is checked against R's stop.

use std::path::Path;

use parrotfish_core::Error;
use parrotfish_core::production::{ProdModData, prod_mod};

use crate::{
    Case, Checked, CloseCount, compare_error, parse_r_number, r_conditions, read_name_values,
    read_rows,
};

pub fn check_prodmod(_case: &Case, dir: &Path) -> Result<Checked, String> {
    // input.csv: name,value, a column repeating its name
    let mut columns: Vec<(String, Vec<f64>)> = Vec::new();
    for (name, value) in read_name_values(&dir.join("input.csv"))? {
        let v = parse_r_number(&value)?;
        match columns.iter_mut().find(|(n, _)| *n == name) {
            Some((_, values)) => values.push(v),
            None => columns.push((name, vec![v])),
        }
    }
    let column = |name: &str| {
        columns
            .iter()
            .find(|(n, _)| n == name)
            .map(|(_, v)| v.as_slice())
    };
    let data = ProdModData {
        year: column("year").unwrap_or(&[]),
        y: column("Y").unwrap_or(&[]),
        f: column("f"),
        cpue: column("CPUE"),
    };
    let result = prod_mod(&data);

    let (r_error, warnings) = r_conditions(dir);
    if let Err(e @ Error::ProdModLengthsDiffer { .. }) = &result {
        return match &r_error {
            Some(r) if r.contains("variable lengths differ") => {
                Ok(Checked::error(format!("Rust rejects ({e}); R stops: {r}")))
            }
            Some(r) => Err(format!("Rust rejects ({e}); R stops with '{r}'")),
            None => Err(format!("Rust rejects ({e}); R does not stop")),
        };
    }
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error);
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;

    let mut problems = Vec::new();
    let mut count = CloseCount::default();
    let rows = read_rows(&dir.join("vectors.csv"))?;
    let vectors = [
        ("year", &rust.year),
        ("Y", &rust.y),
        ("f", &rust.f),
        ("CPUE", &rust.cpue),
        ("ln_CPUE", &rust.ln_cpue),
    ];
    for (j, (name, values)) in vectors.iter().enumerate() {
        if values.len() != rows.len() {
            problems.push(format!(
                "{name}: {} values vs R {}",
                values.len(),
                rows.len()
            ));
            continue;
        }
        for (i, (&v, row)) in values.iter().zip(&rows).enumerate() {
            count.check(
                &format!("{name}[{}]", i + 1),
                v,
                parse_r_number(&row[j])?,
                &mut problems,
            );
        }
    }
    let scalars = [
        ("Schaefer_a", rust.schaefer_lm[0]),
        ("Schaefer_b", rust.schaefer_lm[1]),
        ("Fox_a", rust.fox_lm[0]),
        ("Fox_b", rust.fox_lm[1]),
        ("Schaefer_MSY", rust.schaefer_msy),
        ("Schaefer_fMSY", rust.schaefer_fmsy),
        ("Schaefer_Bv", rust.schaefer_bv),
        ("Fox_MSY", rust.fox_msy),
        ("Fox_fMSY", rust.fox_fmsy),
        ("Fox_Bv", rust.fox_bv),
    ];
    let r_scalars = read_name_values(&dir.join("result.csv"))?;
    if r_scalars.len() != scalars.len() {
        return Err(format!("result.csv: {} rows", r_scalars.len()));
    }
    for ((name, v), (r_name, r_value)) in scalars.iter().zip(&r_scalars) {
        if name != r_name {
            return Err(format!("result.csv: {r_name} where {name} was expected"));
        }
        count.check(name, *v, parse_r_number(r_value)?, &mut problems);
    }
    count.finish(
        &format!(
            "Schaefer MSY {:.6}, Fox MSY {:.6}:",
            rust.schaefer_msy, rust.fox_msy
        ),
        &warnings,
        problems,
    )
}
