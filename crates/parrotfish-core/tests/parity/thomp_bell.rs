//! The `stocksim` family: `stock_sim(param, age_unit, stock_size_1, plus_group)`
//! (`reference/cases/stocksim.csv`), and the `predictmod_tb_grid` family: `predict_mod(param,
//! type = "ThompBell", ...)` with `Lc_change` or `tc_change`
//! (`reference/cases/predictmod_tb_grid.csv`).
//!
//! `stocksim`: `CLOSE` every value of `dt`, `N`, `dead`, `C`, `Y`, `B`, `SSB` and `V` and the
//! totals; `EXACT` which of them R has and their lengths, and R's errors.
//!
//! `predictmod_tb_grid`: `CLOSE` `FM_change`, `E_change`, `Lc_change`, `tc_change`, `Lt`,
//! `sel`, the six matrices, `df_Es`'s `Lc`, `tc`, `E01`, `Emax` and `E05`, and `currents`;
//! `EXACT` the reference points `F01`, `Fmax` and `F05`, the shapes, and R's errors.
//!
//! `predictmod_tb_fm` (`reference/cases/predictmod_tb_fm.csv`), `predict_mod(type =
//! "ThompBell")` with `FM_change` only: `CLOSE` the totals per fishing mortality (`totC`,
//! `totY`, `totV`, `meanB`, `meanSSB`, `SPR`, `FM_change`, `E_change`), `df_Es`'s `Lc`, `tc`,
//! `E*`, `YPR_F*`, `BPR_F*` and `SPR_F*`, and `currents`; `EXACT` the reference points `F01`,
//! `Fmax`, `F05` and `F04` (picked from `seq(0, max(FM_change), length.out = 500)`), which
//! columns R has, where R keeps the error of the spline of the SPR, and R's errors.

use std::path::Path;

use ndarray::Array2;
use parrotfish_core::prediction::{
    AgeUnit, LwUnit, StockClasses, StockPar, StockParams, StockSim, StockSimOptions, ThompBell,
    ThompBellCurrents, ThompBellFm, ThompBellGrid, ThompBellOptions, predict_mod_thomp_bell,
    stock_sim,
};
use parrotfish_core::selectivity::SelectionCurve;

use crate::prediction::{compare_vector, numbers, read_frame, scalar};
use crate::selectivity::read_s_list;
use crate::{
    Case, Checked, CloseCount, compare_error, identical, parse_r_number, r_conditions, r_index,
    read_name_values, read_numbers,
};

/// The `param` list R ran: `ages.csv` or `midlengths.csv`, `param.csv` and, when `param` has
/// a `par`, `par.csv`.
fn read_stock_param(dir: &Path) -> Result<StockParams, String> {
    let ages = dir.join("ages.csv");
    let classes = if ages.is_file() {
        let text = std::fs::read_to_string(&ages).map_err(|e| e.to_string())?;
        let mut lines = text.lines();
        match lines.next() {
            Some("age") => StockClasses::Ages(read_numbers(&ages)?),
            Some("label") => StockClasses::AgeLabels(lines.map(str::to_owned).collect()),
            other => return Err(format!("ages.csv: header {other:?}")),
        }
    } else {
        StockClasses::MidLengths(read_numbers(&dir.join("midlengths.csv"))?)
    };
    let mut param = StockParams::new(classes);
    for (name, value) in read_name_values(&dir.join("param.csv"))? {
        match name.as_str() {
            "meanWeight" => param.mean_weight = Some(numbers(&value)?),
            "meanValue" => param.mean_value = Some(numbers(&value)?),
            "FM" => param.fm = Some(numbers(&value)?),
            "Z" => param.z = Some(numbers(&value)?),
            "M" => param.m = Some(numbers(&value)?),
            "Linf" => param.linf = Some(scalar(&value)?),
            "K" => param.k = Some(scalar(&value)?),
            "t0" => param.t0 = Some(scalar(&value)?),
            "tc" => param.tc = Some(scalar(&value)?),
            "Lc" => param.lc = Some(scalar(&value)?),
            "Lmat" => param.lmat = Some(scalar(&value)?),
            "wmat" => param.wmat = Some(scalar(&value)?),
            "a" => param.a = Some(scalar(&value)?),
            "b" => param.b = Some(scalar(&value)?),
            other => return Err(format!("param.csv: {other}")),
        }
    }
    let par_csv = dir.join("par.csv");
    if par_csv.is_file() {
        let mut par = StockPar::default();
        for (name, value) in read_name_values(&par_csv)? {
            match name.as_str() {
                "FM" => par.fm = Some(numbers(&value)?),
                "Z" => par.z = Some(numbers(&value)?),
                "M" => par.m = Some(numbers(&value)?),
                "Linf" => par.linf = Some(scalar(&value)?),
                "K" => par.k = Some(scalar(&value)?),
                "t0" => par.t0 = Some(scalar(&value)?),
                "tc" => par.tc = Some(scalar(&value)?),
                "Lc" => par.lc = Some(scalar(&value)?),
                "Lmat" => par.lmat = Some(scalar(&value)?),
                "wmat" => par.wmat = Some(scalar(&value)?),
                "a" => par.a = Some(scalar(&value)?),
                "b" => par.b = Some(scalar(&value)?),
                // R reads neither from par
                "meanWeight" | "meanValue" => {}
                other => return Err(format!("par.csv: {other}")),
            }
        }
        param.par = Some(par);
    }
    Ok(param)
}

fn age_unit(value: &str) -> Result<AgeUnit, String> {
    value.parse().map_err(|e| format!("age_unit: {e}"))
}

// ---- stock_sim ---------------------------------------------------------------------------

fn compare_stock_sim(rust: &StockSim, dir: &Path, warnings: &str) -> Result<Checked, String> {
    let mut problems = Vec::new();
    let mut count = CloseCount::default();
    let outputs: [(&str, Option<&[f64]>); 8] = [
        ("dt", rust.dt.as_deref()),
        ("N", Some(&rust.n)),
        ("dead", Some(&rust.dead)),
        ("C", Some(&rust.c)),
        ("Y", Some(&rust.y)),
        ("B", Some(&rust.b)),
        ("SSB", rust.ssb.as_deref()),
        ("V", Some(&rust.v)),
    ];

    // which outputs R has, and their lengths
    let shape = read_name_values(&dir.join("shape.csv"))?;
    let rust_shape: Vec<(String, String)> = outputs
        .iter()
        .filter_map(|(name, v)| v.map(|v| ((*name).to_owned(), v.len().to_string())))
        .collect();
    if rust_shape != shape {
        return Err(format!("outputs {rust_shape:?} vs R {shape:?}"));
    }

    let mut seen = 0;
    for (name, value) in read_name_values(&dir.join("results.csv"))? {
        let (i, value) = value
            .split_once(',')
            .ok_or_else(|| format!("results.csv: '{value}'"))?;
        let i = r_index(i)?;
        let rust_values = outputs
            .iter()
            .find(|(n, _)| *n == name)
            .and_then(|(_, v)| *v)
            .ok_or_else(|| format!("results.csv: {name}"))?;
        count.check(
            &format!("{name}[{}]", i + 1),
            rust_values[i],
            parse_r_number(value)?,
            &mut problems,
        );
        seen += 1;
    }
    let expected: usize = outputs
        .iter()
        .filter_map(|(_, v)| v.map(<[f64]>::len))
        .sum();
    if seen != expected {
        problems.push(format!("results.csv has {seen} values, Rust {expected}"));
    }

    let t = &rust.totals;
    let totals: Vec<(&str, f64)> = [
        ("totC", Some(t.tot_c)),
        ("totY", Some(t.tot_y)),
        ("totV", Some(t.tot_v)),
        ("meanB", Some(t.mean_b)),
        ("meanSSB", t.mean_ssb),
    ]
    .into_iter()
    .filter_map(|(n, v)| v.map(|v| (n, v)))
    .collect();
    let r_totals = read_name_values(&dir.join("totals.csv"))?;
    let names = |v: &[(&str, f64)]| v.iter().map(|(n, _)| (*n).to_owned()).collect::<Vec<_>>();
    let r_names: Vec<String> = r_totals.iter().map(|(n, _)| n.clone()).collect();
    if names(&totals) != r_names {
        problems.push(format!("totals {:?} vs R {r_names:?}", names(&totals)));
    } else {
        for ((name, v), (_, r)) in totals.iter().zip(&r_totals) {
            count.check(name, *v, parse_r_number(r)?, &mut problems);
        }
    }

    count.finish(
        &format!("{} classes, totY {}:", rust.n.len(), t.tot_y),
        warnings,
        problems,
    )
}

pub fn check_stocksim(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let param = read_stock_param(dir)?;
    let mut options = StockSimOptions::default();
    for (name, value) in read_name_values(&dir.join("args.csv"))? {
        match name.as_str() {
            "age_unit" => options.age_unit = age_unit(&value)?,
            "stock_size_1" => options.stock_size_1 = Some(scalar(&value)?),
            // R's row index
            "plus_group" => options.plus_group = Some(r_index(&value)?),
            other => return Err(format!("args.csv: {other}")),
        }
    }
    let result = stock_sim(&param, &options);

    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error);
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;
    compare_stock_sim(&rust, dir, &warnings)
}

// ---- predict_mod(type = "ThompBell") with Lc_change or tc_change -------------------------

/// `args.csv` and `s_list.csv` of both Thompson and Bell families.
fn read_tb_options(dir: &Path) -> Result<ThompBellOptions, String> {
    let mut options = ThompBellOptions::default();
    let mut s_list_length = None;
    for (name, value) in read_name_values(&dir.join("args.csv"))? {
        match name.as_str() {
            "FM_change" => options.fm_change = Some(numbers(&value)?),
            "E_change" => options.e_change = Some(numbers(&value)?),
            "Lc_change" => options.lc_change = Some(numbers(&value)?),
            "tc_change" => options.tc_change = Some(numbers(&value)?),
            "curr.E" => options.curr_e = Some(scalar(&value)?),
            "curr.Lc" => options.curr_lc = Some(scalar(&value)?),
            "FM_relative" => options.fm_relative = value == "TRUE",
            "stock_size_1" => options.stock_size_1 = Some(scalar(&value)?),
            "age_unit" => options.age_unit = age_unit(&value)?,
            "plus_group" => options.plus_group = Some(r_index(&value)?),
            // parsed in check_predictmod_tb_grid, where R's error is compared
            "LW_unit" => {
                options.lw_unit = match value.as_str() {
                    "kg" => LwUnit::Kg,
                    "g" => LwUnit::G,
                    _ => return Err(format!("unit:{value}")),
                };
            }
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
    Ok(options)
}

/// A vector R has only when it is not `NULL`: its file is there.
fn compare_optional(
    what: &str,
    rust: Option<&[f64]>,
    dir: &Path,
    count: &mut CloseCount,
    p: &mut Vec<String>,
) -> Result<(), String> {
    let path = dir.join(format!("{what}.csv"));
    match (rust, path.is_file()) {
        (None, false) => {}
        (Some(rust), true) => compare_vector(what, rust, &read_numbers(&path)?, count, p),
        (rust, r) => p.push(format!(
            "{what}: Rust {}, R {}",
            if rust.is_some() { "has it" } else { "NULL" },
            if r { "has it" } else { "NULL" }
        )),
    }
    Ok(())
}

fn compare_matrix(
    what: &str,
    rust: &Array2<f64>,
    dir: &Path,
    count: &mut CloseCount,
    p: &mut Vec<String>,
) -> Result<(), String> {
    let (header, rows) = read_frame(&dir.join(format!("{what}.csv")))?;
    if rust.dim() != (rows.len(), header.len()) {
        p.push(format!(
            "{what}: {:?} vs R {:?}",
            rust.dim(),
            (rows.len(), header.len())
        ));
        return Ok(());
    }
    for ((i, j), &v) in rust.indexed_iter() {
        count.check(&format!("{what}[{}, {}]", i + 1, j + 1), v, rows[i][j], p);
    }
    Ok(())
}

/// `currents.csv`, when R returns the currents.
fn compare_currents(
    currents: Option<&ThompBellCurrents>,
    dir: &Path,
    count: &mut CloseCount,
    p: &mut Vec<String>,
) -> Result<(), String> {
    let currents_csv = dir.join("currents.csv");
    match (currents, currents_csv.is_file()) {
        (None, false) => {}
        (Some(c), true) => {
            let (header, rows) = read_frame(&currents_csv)?;
            let expected = [
                "curr.Lc", "curr.tc", "curr.E", "curr.F", "curr.C", "curr.Y", "curr.V", "curr.B",
                "curr.SSB", "curr.SPR",
            ];
            if header != expected {
                p.push(format!("currents: R's columns {header:?}"));
            } else if rows.len() != c.curr_f.len() {
                p.push(format!(
                    "currents: {} rows vs R {}",
                    c.curr_f.len(),
                    rows.len()
                ));
            } else {
                // a row per curr.F, the other columns repeated
                for (i, (row, &curr_f)) in rows.iter().zip(&c.curr_f).enumerate() {
                    let values = [
                        c.curr_lc, c.curr_tc, c.curr_e, curr_f, c.curr_c, c.curr_y, c.curr_v,
                        c.curr_b, c.curr_ssb, c.curr_spr,
                    ];
                    for (j, (&name, &v)) in expected.iter().zip(&values).enumerate() {
                        count.check(&format!("currents {name}[{}]", i + 1), v, row[j], p);
                    }
                }
            }
        }
        (rust, r) => p.push(format!(
            "currents: Rust {}, R {}",
            if rust.is_some() { "has them" } else { "none" },
            if r { "has them" } else { "none" }
        )),
    }
    Ok(())
}

fn compare_grid(rust: &ThompBellGrid, dir: &Path, warnings: &str) -> Result<Checked, String> {
    let mut problems = Vec::new();
    let mut count = CloseCount::default();
    let p = &mut problems;
    for (what, values) in [
        ("FM_change", &rust.fm_change),
        ("E_change", &rust.e_change),
        ("Lt", &rust.lt),
        ("sel", &rust.sel),
    ] {
        let r = read_numbers(&dir.join(format!("{what}.csv")))?;
        compare_vector(what, values, &r, &mut count, p);
    }
    compare_optional("Lc_change", rust.lc_change.as_deref(), dir, &mut count, p)?;
    compare_optional("tc_change", rust.tc_change.as_deref(), dir, &mut count, p)?;
    for (what, mat) in [
        ("mat_C", &rust.mat_c),
        ("mat_Y", &rust.mat_y),
        ("mat_V", &rust.mat_v),
        ("mat_B", &rust.mat_b),
        ("mat_SSB", &rust.mat_ssb),
        ("mat_SPR", &rust.mat_spr),
    ] {
        compare_matrix(what, mat, dir, &mut count, p)?;
    }
    if rust.lc.len() != rust.mat_y.ncols() {
        p.push(format!(
            "{} Lc for {} columns",
            rust.lc.len(),
            rust.mat_y.ncols()
        ));
    }

    // df_Es: the reference points EXACT, the others CLOSE
    let (header, rows) = read_frame(&dir.join("df_Es.csv"))?;
    let expected = ["Lc", "tc", "F01", "Fmax", "F05", "E01", "Emax", "E05"];
    if header != expected {
        p.push(format!("df_Es: R's columns {header:?}"));
    } else if rows.len() != rust.ref_points.len() {
        p.push(format!(
            "df_Es: {} rows vs R {}",
            rust.ref_points.len(),
            rows.len()
        ));
    } else {
        for (i, (rp, row)) in rust.ref_points.iter().zip(&rows).enumerate() {
            let values = [
                rp.lc, rp.tc, rp.f01, rp.fmax, rp.f05, rp.e01, rp.emax, rp.e05,
            ];
            for (c, (&name, &v)) in expected.iter().zip(&values).enumerate() {
                let what = format!("df_Es {name}[{}]", i + 1);
                if name.starts_with('F') && !identical(v, row[c]) {
                    p.push(format!("{what}: {v} vs R {}", row[c]));
                } else {
                    count.check(&what, v, row[c], p);
                }
            }
        }
    }

    compare_currents(rust.currents.as_ref(), dir, &mut count, p)?;

    let fmax: Vec<String> = rust
        .ref_points
        .iter()
        .take(4)
        .map(|r| format!("{}", r.fmax))
        .collect();
    count.finish(
        &format!(
            "{} FM x {} Lc, Fmax {}:",
            rust.mat_y.nrows(),
            rust.mat_y.ncols(),
            fmax.join(" ")
        ),
        warnings,
        problems,
    )
}

pub fn check_predictmod_tb_grid(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let (r_error, warnings) = r_conditions(dir);
    let param = read_stock_param(dir)?;
    let result = match read_tb_options(dir) {
        Ok(options) => predict_mod_thomp_bell(&param, &options),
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
    let ThompBell::Grid(grid) = rust else {
        return Err("Rust returns another result than the grid".to_owned());
    };
    compare_grid(&grid, dir, &warnings)
}

// ---- predict_mod(type = "ThompBell") with FM_change only ---------------------------------

/// The columns of `df_Es` without `Lc` and `tc`, in R's order.
const FM_REF_POINTS: [&str; 20] = [
    "F01", "Fmax", "F05", "F04", "E01", "Emax", "E05", "E04", "YPR_F01", "YPR_Fmax", "YPR_F05",
    "YPR_F04", "BPR_F01", "BPR_Fmax", "BPR_F05", "BPR_F04", "SPR_F01", "SPR_Fmax", "SPR_F05",
    "SPR_F04",
];

fn compare_fm(rust: &ThompBellFm, dir: &Path, warnings: &str) -> Result<Checked, String> {
    let mut problems = Vec::new();
    let mut count = CloseCount::default();
    let p = &mut problems;

    // totals.csv: a column per R name, meanSSB and SPR for length data only
    let (header, rows) = read_frame(&dir.join("totals.csv"))?;
    let mut rust_columns: Vec<(&str, &[f64])> = vec![
        ("totC", &rust.tot_c),
        ("totY", &rust.tot_y),
        ("totV", &rust.tot_v),
        ("meanB", &rust.mean_b),
    ];
    if let (Some(mean_ssb), Some(spr)) = (&rust.mean_ssb, &rust.spr) {
        rust_columns.push(("meanSSB", mean_ssb));
        rust_columns.push(("SPR", spr));
    }
    rust_columns.push(("FM_change", &rust.fm_change));
    rust_columns.push(("E_change", &rust.e_change));
    let names: Vec<&str> = rust_columns.iter().map(|(name, _)| *name).collect();
    if header != names {
        p.push(format!("totals: R's columns {header:?}, Rust's {names:?}"));
    } else {
        for (c, (name, values)) in rust_columns.iter().enumerate() {
            let r: Vec<f64> = rows.iter().map(|row| row[c]).collect();
            compare_vector(name, values, &r, &mut count, p);
        }
    }

    // df_Es.csv: Lc and tc when R has them; the four reference points EXACT (they are among
    // the 500 fishing mortalities), the rest CLOSE; "try-error" where R keeps the error of
    // the spline of the SPR
    let text = std::fs::read_to_string(dir.join("df_Es.csv")).map_err(|e| e.to_string())?;
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap_or_default().split(',').collect();
    let row: Vec<&str> = lines.next().unwrap_or_default().split(',').collect();
    let rp = &rust.ref_points;
    let mut expected: Vec<(&str, f64)> = Vec::new();
    if let (Some(lc), Some(tc)) = (rp.lc, rp.tc) {
        expected.push(("Lc", lc));
        expected.push(("tc", tc));
    }
    let values = [
        rp.f01,
        rp.fmax,
        rp.f05,
        rp.f04,
        rp.e01,
        rp.emax,
        rp.e05,
        rp.e04,
        rp.ypr_f01,
        rp.ypr_fmax,
        rp.ypr_f05,
        rp.ypr_f04,
        rp.bpr_f01,
        rp.bpr_fmax,
        rp.bpr_f05,
        rp.bpr_f04,
        rp.spr_f01,
        rp.spr_fmax,
        rp.spr_f05,
        rp.spr_f04,
    ];
    expected.extend(FM_REF_POINTS.iter().copied().zip(values));
    let names: Vec<&str> = expected.iter().map(|(name, _)| *name).collect();
    if header != names || row.len() != names.len() {
        p.push(format!("df_Es: R's columns {header:?}, Rust's {names:?}"));
    } else {
        for ((name, v), r) in expected.iter().zip(&row) {
            let what = format!("df_Es {name}");
            if *r == "try-error" {
                // R's character error object: Rust has NaN and the spline's error
                if !v.is_nan() || rust.spr_spline_error.is_none() {
                    p.push(format!("{what}: {v} vs R's error of the spline of the SPR"));
                }
                continue;
            }
            let r = parse_r_number(r)?;
            if name.starts_with('F') && name.len() <= 4 && !identical(*v, r) {
                p.push(format!("{what}: {v} vs R {r}"));
            } else {
                count.check(&what, *v, r, p);
            }
        }
    }

    compare_currents(rust.currents.as_ref(), dir, &mut count, p)?;

    count.finish(
        &format!(
            "{} FM, Fmax {}, F01 {}, F05 {}, F04 {}:",
            rust.fm_change.len(),
            rp.fmax,
            rp.f01,
            rp.f05,
            rp.f04
        ),
        warnings,
        problems,
    )
}

pub fn check_predictmod_tb_fm(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let (r_error, warnings) = r_conditions(dir);
    let param = read_stock_param(dir)?;
    let result = match read_tb_options(dir) {
        Ok(options) => predict_mod_thomp_bell(&param, &options),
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
    let ThompBell::FmChange(fm) = rust else {
        return Err("Rust returns another result than FM_change's".to_owned());
    };
    compare_fm(&fm, dir, &warnings)
}
