//! The `selectogive` family: `select_ogive(s_list, Lt, Lc)` (`reference/cases/selectogive.csv`).
//!
//! `EXACT`: the knife edge's 0 and 1, which values are NaN, and R's errors. `CLOSE`: the
//! selection of the other curves. Where `s_list` lacks a parameter of the curve, R returns an
//! empty selection (all zeros for the knife edge) and Rust rejects the list
//! (`Error::MissingSelectivityParameter`; TECHNICAL.md, "Input validation").

use std::path::Path;

use parrotfish_core::Error;
use parrotfish_core::selectivity::{SelectionCurve, SelectivityParams, select_ogive};

use crate::{
    Case, Checked, CloseCount, compare_error, parse_r_number, r_conditions, read_name_values,
    read_numbers,
};

/// `s_list.csv`: the curve's name, and the parameters in the list.
pub fn read_s_list(dir: &Path) -> Result<(String, SelectivityParams), String> {
    let mut name = None;
    let mut s = SelectivityParams::new(SelectionCurve::KnifeEdge);
    let scalar = |v: &str| parse_r_number(v);
    for (key, value) in read_name_values(&dir.join("s_list.csv"))? {
        match key.as_str() {
            "selecType" => name = Some(value),
            "Lc" => s.lc = Some(scalar(&value)?),
            "L50" => s.l50 = Some(scalar(&value)?),
            "L75" => s.l75 = Some(scalar(&value)?),
            "select_p1" => s.select_p1 = Some(scalar(&value)?),
            "select_p2" => s.select_p2 = Some(scalar(&value)?),
            "meshSizes" => {
                s.mesh_sizes = Some(
                    value
                        .split_whitespace()
                        .map(parse_r_number)
                        .collect::<Result<_, _>>()?,
                );
            }
            // elements no curve reads (the example's tc)
            _ => {}
        }
    }
    Ok((name.ok_or("s_list.csv: no selecType")?, s))
}

pub fn check_selectogive(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let (name, mut s_list) = read_s_list(dir)?;
    let lt = read_numbers(&dir.join("Lt.csv"))?;
    let lc = if dir.join("Lc.csv").exists() {
        Some(read_numbers(&dir.join("Lc.csv"))?[0])
    } else {
        None
    };
    let result = name.parse::<SelectionCurve>().and_then(|curve| {
        s_list.selec_type = curve;
        select_ogive(&s_list, &lt, lc)
    });

    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error);
    }
    let r_sel = read_numbers(&dir.join("sel.csv"))?;
    let rust = match result {
        // R computes with NULL: an empty selection, or the knife edge's zeros
        Err(e @ Error::MissingSelectivityParameter { .. })
            if r_sel.is_empty()
                || (s_list.selec_type == SelectionCurve::KnifeEdge
                    && r_sel.iter().all(|&v| v == 0.0)) =>
        {
            return Ok(Checked::error(format!(
                "Rust rejects ({e}); R returns {} values{warnings}",
                if r_sel.is_empty() { "no" } else { "zero" }
            )));
        }
        Err(e) => return Err(format!("Rust fails ({e}), R does not")),
        Ok(rust) => rust,
    };
    if rust.len() != r_sel.len() {
        return Err(format!("{} values vs R {}", rust.len(), r_sel.len()));
    }
    let mut problems = Vec::new();
    let mut count = CloseCount::default();
    for (i, (&x, &r)) in rust.iter().zip(&r_sel).enumerate() {
        // the knife edge's 0 and 1 are never close unless identical: EXACT
        count.check(
            &format!("sel[{}] of Lt {}", i + 1, lt[i]),
            x,
            r,
            &mut problems,
        );
    }
    count.finish(
        &format!("{name}, {} lengths:", lt.len()),
        &warnings,
        problems,
    )
}
