//! The `select` family: `select(param, plot = FALSE)` (`reference/cases/select.csv`).
//!
//! `CLOSE`: every vector (`classes.num`, `SNet1`, `SNet2`, `lnNet2_Net1`; `SLobs`, `SLest`,
//! `lnSL`), the regression's coefficients and every scalar (`LmNet1`, `LmNet2`, `SF`,
//! `stand.dev`; `S1`, `S2`, `L25`, `L50`, `L75`, `SF`). `EXACT`: R's errors. The inputs Rust
//! rejects (TECHNICAL.md, "Differences between Rust and R") are checked against what R does
//! with them: a stop, or results of length 0.

use std::fs;
use std::path::Path;

use ndarray::Array2;
use parrotfish_core::Error;
use parrotfish_core::mortality::AgeClasses;
use parrotfish_core::selectivity::{Select, SelectParams, select};

use crate::{
    Case, Checked, CloseCount, compare_error, parse_r_number, r_conditions, read_column,
    read_name_values, read_numbers, read_rows,
};

/// The result's vectors, by their R names.
type Vectors<'a> = Vec<(&'static str, &'a Vec<f64>)>;

pub fn check_select(_case: &Case, dir: &Path) -> Result<Checked, String> {
    // midlengths.csv: a column length (numbers) or label (text); no file for NULL
    let ml_path = dir.join("midlengths.csv");
    let (numeric, labels, ml_kind) = if ml_path.is_file() {
        let text = fs::read_to_string(&ml_path).map_err(|e| e.to_string())?;
        match text.lines().next() {
            Some("length") => (read_numbers(&ml_path)?, Vec::new(), Some(true)),
            Some("label") => (Vec::new(), read_column(&ml_path)?, Some(false)),
            other => return Err(format!("midlengths.csv: header {other:?}")),
        }
    } else {
        (Vec::new(), Vec::new(), None)
    };
    let label_refs: Vec<&str> = labels.iter().map(String::as_str).collect();
    let mid_lengths = ml_kind.map(|is_numeric| {
        if is_numeric {
            AgeClasses::Numeric(&numeric)
        } else {
            AgeClasses::Labels(&label_refs)
        }
    });
    let text = fs::read_to_string(dir.join("catch.csv")).map_err(|e| e.to_string())?;
    let ncol = text
        .lines()
        .next()
        .ok_or("catch.csv: empty")?
        .split(',')
        .count();
    let rows = read_rows(&dir.join("catch.csv"))?;
    let mut cells = Vec::with_capacity(rows.len() * ncol);
    for row in &rows {
        for cell in row {
            cells.push(parse_r_number(cell)?);
        }
    }
    let catch = Array2::from_shape_vec((rows.len(), ncol), cells).map_err(|e| e.to_string())?;
    let (mut select_type, mut mesh_sizes) = (None, Vec::new());
    for (name, value) in read_name_values(&dir.join("param.csv"))? {
        match name.as_str() {
            "type" => select_type = Some(value),
            "meshSizes" => {
                mesh_sizes = value
                    .split(' ')
                    .map(parse_r_number)
                    .collect::<Result<_, _>>()?;
            }
            other => return Err(format!("param.csv: {other}")),
        }
    }
    let result = select(&SelectParams {
        mid_lengths,
        select_type: select_type.as_deref(),
        catch_per_net: catch.view(),
        mesh_sizes: &mesh_sizes,
    });

    let (r_error, warnings) = r_conditions(dir);
    // the inputs Rust rejects, against what R does with them
    match &result {
        Err(e @ Error::SelectNoMeshSizes) => {
            return if dir.join("lengths.csv").is_file() {
                Ok(Checked::error(format!(
                    "Rust rejects ({e}); R gives results of length 0"
                )))
            } else {
                Err(format!(
                    "Rust rejects ({e}); R gives results of full length"
                ))
            };
        }
        Err(e @ Error::EmptyAgeLabel { .. }) => {
            return match &r_error {
                Some(r) if r.contains("variable lengths differ") => {
                    Ok(Checked::error(format!("Rust rejects ({e}); R stops: {r}")))
                }
                Some(r) => Err(format!("Rust rejects ({e}); R stops with '{r}'")),
                None => Err(format!("Rust rejects ({e}); R does not stop")),
            };
        }
        _ => {}
    }
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error);
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;

    let (kind, vectors, scalars): (&str, Vectors<'_>, Vec<(&str, f64)>) = match &rust {
        Select::Gillnet(g) => (
            "gillnet",
            vec![
                ("classes.num", &g.classes_num),
                ("SNet1", &g.s_net1),
                ("SNet2", &g.s_net2),
                ("lnNet2_Net1", &g.ln_net2_net1),
            ],
            vec![
                ("lm_a", g.linear_mod[0]),
                ("lm_b", g.linear_mod[1]),
                ("LmNet1", g.lm_net1),
                ("LmNet2", g.lm_net2),
                ("SF", g.sf),
                ("stand.dev", g.stand_dev),
            ],
        ),
        Select::TrawlNet(t) => (
            "trawl_net",
            vec![
                ("classes.num", &t.classes_num),
                ("SLobs", &t.sl_obs),
                ("SLest", &t.sl_est),
                ("lnSL", &t.ln_sl),
            ],
            vec![
                ("lm_a", t.linear_mod[0]),
                ("lm_b", t.linear_mod[1]),
                ("S1", t.s1),
                ("S2", t.s2),
                ("L25", t.l25),
                ("L50", t.l50),
                ("L75", t.l75),
                ("SF", t.sf),
            ],
        ),
    };
    let mut problems = Vec::new();
    let mut count = CloseCount::default();
    let text = fs::read_to_string(dir.join("vectors.csv")).map_err(|e| e.to_string())?;
    let header: Vec<&str> = text
        .lines()
        .next()
        .ok_or("vectors.csv: empty")?
        .split(',')
        .collect();
    let names: Vec<&str> = vectors.iter().map(|(n, _)| *n).collect();
    if header != names {
        return Err(format!("vectors.csv: {header:?}, Rust {kind} {names:?}"));
    }
    let r_rows = read_rows(&dir.join("vectors.csv"))?;
    for (j, (name, values)) in vectors.iter().enumerate() {
        if values.len() != r_rows.len() {
            problems.push(format!(
                "{name}: {} values vs R {}",
                values.len(),
                r_rows.len()
            ));
            continue;
        }
        for (i, (&v, row)) in values.iter().zip(&r_rows).enumerate() {
            count.check(
                &format!("{name}[{}]", i + 1),
                v,
                parse_r_number(&row[j])?,
                &mut problems,
            );
        }
    }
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
    let sf = scalars
        .iter()
        .find(|(n, _)| *n == "SF")
        .map_or(f64::NAN, |s| s.1);
    count.finish(&format!("{kind} SF {sf:.6}:"), &warnings, problems)
}
