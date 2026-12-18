//! The `predictmod_boot` family: `predict_mod(param, boot = boot)`, which calls
//! `predict_mod_boot` (`reference/cases/predictmod_boot.csv`).
//!
//! `EXACT`: the reason each resample was skipped, the names of the added columns, R's warnings
//! in order (`approx()`'s collapsed ties, the skipped resamples), which resamples have a yield
//! and biomass curve (`misc$totY`, `misc$meanB`), `maxDen` of each added column (a point of
//! `ks::kde()`'s grid) bit for bit, R's errors.
//! `CLOSE`: each resample's current fishing mortality and added columns (`SPR`, `F01`, ...,
//! `FF04`), the medians and confidence intervals, `misc$FM_change` and the curves.

use std::fs;
use std::path::Path;

use parrotfish_core::boot::{BootResample, boot_uni_summary};
use parrotfish_core::prediction::{
    BootModel, BootPredictOptions, BootPredictParams, BootPredictResample, BootSelection,
    predict_mod_boot,
};
use parrotfish_core::vpa::VpaFmVec;
use parrotfish_core::{Error, LfqData};

use crate::{Case, Checked, CloseCount, parse_r_number, read_name_values, read_rows, same_error};

/// The numbers of a cell of blank-separated values; empty for none.
fn numbers(value: &str) -> Result<Vec<f64>, String> {
    value
        .split(' ')
        .filter(|v| !v.is_empty())
        .map(parse_r_number)
        .collect()
}

/// The resamples (`boot.csv`, `fmvec.csv`), `param.csv` and `options.csv`.
fn read_inputs(
    dir: &Path,
) -> Result<(Vec<BootResample>, BootPredictParams, BootPredictOptions), String> {
    let mut boot = Vec::new();
    let (mut m, mut fm, mut l50, mut l75) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for row in read_rows(&dir.join("boot.csv"))? {
        let [_, seed, linf, k, mx, fmx, l50x, l75x] = &row[..] else {
            return Err(format!("boot.csv: {row:?}"));
        };
        #[allow(clippy::cast_possible_truncation)] // R's seeds are integers
        boot.push(BootResample::new(
            parse_r_number(seed)? as i32,
            parse_r_number(linf)?,
            parse_r_number(k)?,
        ));
        m.push(parse_r_number(mx)?);
        fm.push(parse_r_number(fmx)?);
        l50.push(parse_r_number(l50x)?);
        l75.push(parse_r_number(l75x)?);
    }

    let mut param = BootPredictParams::default();
    for (name, value) in read_name_values(&dir.join("param.csv"))? {
        let v = Some(parse_r_number(&value)?);
        match name.as_str() {
            "a" => param.a = v,
            "b" => param.b = v,
            "Lmat" => param.lmat = v,
            "wmat" => param.wmat = v,
            "Lr" => param.lr = v,
            "tr" => param.tr = v,
            other => return Err(format!("param.csv: unknown {other}")),
        }
    }

    let selection = BootSelection::CatchCurve { fm, l50, l75 };
    let mut options = BootPredictOptions::new(BootModel::Ypr, Vec::new(), m, selection);
    for (name, value) in read_name_values(&dir.join("options.csv"))? {
        match name.as_str() {
            "natMort" => {}
            "type" => {
                options.model = match value.as_str() {
                    "ypr" => BootModel::Ypr,
                    "ThompBell" => BootModel::ThompBell,
                    other => return Err(format!("type {other}")),
                };
            }
            "FM_change" => options.fm_change = numbers(&value)?,
            "bootSel" => match value.as_str() {
                "catchCurve" => {}
                "VPA" => {
                    let mut vpas: Vec<Option<VpaFmVec>> = vec![None; boot.len()];
                    for row in read_rows(&dir.join("fmvec.csv"))? {
                        let [x, _, l, f] = &row[..] else {
                            return Err(format!("fmvec.csv: {row:?}"));
                        };
                        let x: usize = x.parse().map_err(|e| format!("fmvec.csv: {e}"))?;
                        let v = vpas[x - 1].get_or_insert_with(|| VpaFmVec {
                            mid_lengths: Vec::new(),
                            fm: Vec::new(),
                        });
                        v.mid_lengths.push(parse_r_number(l)?);
                        v.fm.push(parse_r_number(f)?);
                    }
                    options.selection = BootSelection::Vpa(vpas);
                }
                other => return Err(format!("bootSel {other}")),
            },
            "LW_unit" => options.lw_unit = value.parse().map_err(|e| format!("LW_unit: {e}"))?,
            "stock_size_1" if !value.is_empty() => {
                options.stock_size_1 = Some(parse_r_number(&value)?);
            }
            "age_unit" => options.age_unit = value.parse().map_err(|e| format!("age_unit: {e}"))?,
            "binSize" if !value.is_empty() => options.bin_size = Some(parse_r_number(&value)?),
            "stock_size_1" | "binSize" => {}
            "CI" => options.ci = parse_r_number(&value)?,
            other => return Err(format!("options.csv: unknown {other}")),
        }
    }
    Ok((boot, param, options))
}

/// The lines of a file R wrote, if it did.
fn lines_of(path: &Path) -> Vec<String> {
    fs::read_to_string(path)
        .map(|t| t.lines().map(str::to_owned).collect())
        .unwrap_or_default()
}

/// R's `stop()` message for the error Rust returned.
fn same_boot_error(rust: &Error, r_message: &str) -> bool {
    match rust {
        Error::PredictModBootMissingLinf { .. } => {
            r_message == "missing value where TRUE/FALSE needed"
        }
        _ => rust.to_string() == r_message || same_error(rust, r_message),
    }
}

#[allow(clippy::too_many_lines)] // one comparison per output file
pub(crate) fn check_predictmod_boot(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let input = fs::read_to_string(dir.join("input.csv")).map_err(|e| e.to_string())?;
    let lfq = LfqData::from_csv_str(&input).map_err(|e| format!("input.csv: {e}"))?;
    let (boot, param, options) = read_inputs(dir)?;
    let ci = options.ci;
    let result = predict_mod_boot(&lfq, &param, &boot, &options);

    if let Ok(r_error) = fs::read_to_string(dir.join("error.txt")) {
        let r_error = r_error.trim();
        return match result {
            Err(e) if same_boot_error(&e, r_error) => Ok(Checked::error(format!("both stop: {e}"))),
            Err(e) => Err(format!("R stops with '{r_error}', Rust with '{e}'")),
            Ok(_) => Err(format!("R stops with '{r_error}', Rust does not")),
        };
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;

    let mut problems = Vec::new();
    let mut count = CloseCount::default();
    let num = |s: &str, problems: &mut Vec<String>| {
        parse_r_number(s).unwrap_or_else(|e| {
            problems.push(e);
            f64::NAN
        })
    };

    // EXACT: the warnings, in order
    let r_warnings = lines_of(&dir.join("warnings.txt"));
    let warnings = rust.r_warnings();
    if warnings != r_warnings {
        problems.push(format!("warnings {warnings:?} vs R {r_warnings:?}"));
    }

    // resamples.csv: x,skip,FMcurr,<added columns>
    let rows = read_rows(&dir.join("resamples.csv"))?;
    let header = fs::read_to_string(dir.join("resamples.csv"))
        .map_err(|e| e.to_string())?
        .lines()
        .next()
        .unwrap_or_default()
        .to_owned();
    let r_names: Vec<&str> = header.split(',').skip(3).collect();
    let rust_names: Vec<&str> = rust.estimates.iter().map(|e| e.name).collect();
    if rust_names != r_names {
        return Err(format!("columns {rust_names:?}, R {r_names:?}"));
    }
    if rows.len() != rust.resamples.len() {
        return Err(format!(
            "{} resamples, R {}",
            rust.resamples.len(),
            rows.len()
        ));
    }
    let mut r_columns: Vec<Vec<f64>> = vec![Vec::new(); r_names.len()];
    let mut same_bits = vec![true; r_names.len()];
    for (x, (row, r)) in rows.iter().zip(&rust.resamples).enumerate() {
        let skip_rust = r.skip.map_or("NA", |s| s.r_name());
        if skip_rust != row[1] {
            problems.push(format!(
                "resample {}: skipped '{skip_rust}', R '{}'",
                x + 1,
                row[1]
            ));
        }
        let fm_curr = num(&row[2], &mut problems);
        count.check(
            &format!("resample {} FMcurr", x + 1),
            r.fm_curr,
            fm_curr,
            &mut problems,
        );
        for (j, e) in rust.estimates.iter().enumerate() {
            let (a, b) = (e.values[x], num(&row[3 + j], &mut problems));
            count.check(
                &format!("resample {} {}", x + 1, e.name),
                a,
                b,
                &mut problems,
            );
            r_columns[j].push(b);
            same_bits[j] &= a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan());
        }
    }

    // summary.csv: what,name,value
    let mut compared = 0;
    let mut of_r_values: Vec<String> = Vec::new();
    for row in read_rows(&dir.join("summary.csv"))? {
        let [what, name, value] = &row[..] else {
            return Err(format!("summary.csv: {row:?}"));
        };
        let r_value = num(value, &mut problems);
        let Some(j) = rust.estimates.iter().position(|e| e.name == name) else {
            problems.push(format!("summary.csv: R has {what} of {name}, Rust not"));
            continue;
        };
        let s = &rust.estimates[j].summary;
        compared += 1;
        let rust_value = match what.as_str() {
            // ks::kde's mode: EXACT; where Rust's values are not R's to the bit, compare
            // bootUniSummary of R's (as vpa_boot)
            "maxDen" => {
                let m = if same_bits[j] {
                    s.max_den
                } else {
                    of_r_values.push(name.to_owned());
                    boot_uni_summary(&r_columns[j], ci).max_den
                };
                if m.to_bits() == r_value.to_bits() || (m.is_nan() && r_value.is_nan()) {
                    count.identical += 1;
                    count.values += 1;
                } else {
                    problems.push(format!("maxDen {name}: {m:e} vs R {r_value:e}"));
                }
                continue;
            }
            "median" => s.median,
            "CI_lo" => s.ci[0],
            "CI_up" => s.ci[1],
            _ => return Err(format!("summary.csv: unknown {what}")),
        };
        count.check(
            &format!("{what} {name}"),
            rust_value,
            r_value,
            &mut problems,
        );
    }
    if compared != 4 * rust.estimates.len() {
        problems.push(format!(
            "{} estimates in Rust, {compared} summaries in R",
            rust.estimates.len()
        ));
    }

    // fm_change.csv: misc$FM_change, when not NULL
    let fm_path = dir.join("fm_change.csv");
    match (&rust.fm_change, fm_path.is_file()) {
        (Some(grid), true) => {
            let r_grid = read_rows(&fm_path)?;
            if r_grid.len() == grid.len() {
                for (i, (row, &g)) in r_grid.iter().zip(grid).enumerate() {
                    let v = num(&row[0], &mut problems);
                    count.check(&format!("FM_change[{}]", i + 1), g, v, &mut problems);
                }
            } else {
                problems.push(format!("{} FM_change, R {}", grid.len(), r_grid.len()));
            }
        }
        (None, false) => {}
        (rust_grid, _) => problems.push(format!(
            "misc$FM_change: Rust {}, R {}",
            if rust_grid.is_some() {
                "has it"
            } else {
                "NULL"
            },
            if fm_path.is_file() { "has it" } else { "NULL" }
        )),
    }

    // curves.csv: what,pos,i,value. No resample's curve is NULL in R (ypr's run$Y_R partially
    // matches Y_R.rel), so totY[[x]] <- ... never drops an element and pos is the resample.
    type Curve = fn(&BootPredictResample) -> Option<&Vec<f64>>;
    let curves: [(&str, Curve); 2] = [
        ("totY", |r| r.tot_y.as_ref()),
        ("meanB", |r| r.mean_b.as_ref()),
    ];
    for (what, curve) in curves {
        let mut r_curves: Vec<Vec<f64>> = Vec::new();
        for row in read_rows(&dir.join("curves.csv"))? {
            let [w, pos, i, value] = &row[..] else {
                return Err(format!("curves.csv: {row:?}"));
            };
            if w != what {
                continue;
            }
            if pos == "length" {
                let len: usize = i.parse().map_err(|e| format!("curves.csv: {e}"))?;
                if len != rust.resamples.len() {
                    problems.push(format!("misc${what} has {len} elements in R"));
                }
                r_curves = vec![Vec::new(); len];
                continue;
            }
            let pos: usize = pos.parse().map_err(|e| format!("curves.csv: {e}"))?;
            r_curves[pos - 1].push(num(value, &mut problems));
        }
        for (x, (r, r_curve)) in rust.resamples.iter().zip(&r_curves).enumerate() {
            let rust_curve = curve(r).map_or(&[][..], Vec::as_slice);
            if rust_curve.len() != r_curve.len() {
                problems.push(format!(
                    "{what}[[{}]]: {} values, R {}",
                    x + 1,
                    rust_curve.len(),
                    r_curve.len()
                ));
                continue;
            }
            for (i, (&a, &b)) in rust_curve.iter().zip(r_curve).enumerate() {
                count.check(
                    &format!("{what}[[{}]][{}]", x + 1, i + 1),
                    a,
                    b,
                    &mut problems,
                );
            }
        }
    }

    let skipped = rust.resamples.iter().filter(|r| r.skip.is_some()).count();
    let of_r = if of_r_values.is_empty() {
        String::new()
    } else {
        format!(
            " (maxDen of R's {}: Rust's differ in the last bits)",
            of_r_values.join(", ")
        )
    };
    let warns = match r_warnings.len() {
        0 => String::new(),
        n => format!(" ({n} warnings, as R's)"),
    };
    let fmax = rust.estimate("Fmax").map_or(f64::NAN, |e| e.summary.median);
    count.finish(
        &format!(
            "{} {} resamples, {skipped} skipped, median Fmax {fmax:.6}{of_r}:",
            rust.model.r_name(),
            rust.resamples.len(),
        ),
        &warns,
        problems,
    )
}
