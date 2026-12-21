//! The `mstochthen` family: `MstochThen(boot, resid, seed, CI)` (`reference/cases/mstochthen.csv`).
//!
//! `CLOSE`: each resample's `M_Then`, the median and the confidence interval. `EXACT`, bit for
//! bit: `maxDen` (a point of `ks::kde()`'s grid) and the embedded `thenBoot`
//! (`mstochthen_then_boot`: every coefficient and residual, and their numbers, against R's);
//! R's errors.

use std::fs;
use std::path::Path;

use parrotfish_core::boot::boot_uni_summary;
use parrotfish_core::mortality::{MStochThenOptions, m_stoch_then, then_boot};

use crate::{
    Case, Checked, CloseCount, compare_error, parse_r_number, r_conditions, read_name_values,
    read_numbers, read_rows,
};

pub fn check_mstochthen(_case: &Case, dir: &Path) -> Result<Checked, String> {
    if dir.join("coef.csv").is_file() {
        return check_then_boot(dir);
    }
    let text = fs::read_to_string(dir.join("bootraw.csv")).map_err(|e| e.to_string())?;
    let names: Vec<&str> = text
        .lines()
        .next()
        .ok_or("bootraw.csv: no header")?
        .split(',')
        .collect();
    let mut columns: Vec<Vec<f64>> = vec![Vec::new(); names.len()];
    for row in read_rows(&dir.join("bootraw.csv"))? {
        if row.len() != names.len() {
            return Err(format!("bootraw.csv: {row:?}"));
        }
        for (c, v) in columns.iter_mut().zip(&row) {
            c.push(parse_r_number(v)?);
        }
    }
    let boot_raw: Vec<(&str, &[f64])> = names
        .iter()
        .zip(&columns)
        .map(|(n, c)| (*n, c.as_slice()))
        .collect();
    let boot_seed = read_numbers(&dir.join("seed.csv"))?
        .into_iter()
        .map(whole_seed)
        .collect::<Result<Vec<i32>, String>>()?;
    let mut options = MStochThenOptions::default();
    for (name, value) in read_name_values(&dir.join("args.csv"))? {
        match name.as_str() {
            "resid" => options.resid = value == "TRUE",
            "seed" if value.is_empty() => options.seed = None,
            "seed" => options.seed = Some(whole_seed(parse_r_number(&value)?)?),
            "CI" => options.ci = parse_r_number(&value)?,
            other => return Err(format!("args.csv: {other}")),
        }
    }
    let result = m_stoch_then(&boot_raw, &boot_seed, &options);

    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error).map(|mut c| {
            c.line.push_str(&warnings);
            c
        });
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;

    let mut problems = Vec::new();
    let mut count = CloseCount::default();
    // resamples.csv: x,seed,row,res,M_Then
    let rows = read_rows(&dir.join("resamples.csv"))?;
    if rows.len() != rust.m_then.len() {
        return Err(format!("{} resamples, R {}", rust.m_then.len(), rows.len()));
    }
    let mut r_m = Vec::with_capacity(rows.len());
    for (x, (row, &m)) in rows.iter().zip(&rust.m_then).enumerate() {
        let [_, _, _, _, r] = &row[..] else {
            return Err(format!("resamples.csv: {row:?}"));
        };
        let r = parse_r_number(r)?;
        count.check(&format!("resample {} M_Then", x + 1), m, r, &mut problems);
        r_m.push(r);
    }
    let same_bits = rust
        .m_then
        .iter()
        .zip(&r_m)
        .all(|(a, b)| a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan()));

    // summary.csv: what,value
    let mut of_r = "";
    for (what, value) in read_name_values(&dir.join("summary.csv"))? {
        let r = parse_r_number(&value)?;
        let s = &rust.summary;
        let rust_value = match what.as_str() {
            // ks::kde's mode, a grid point: EXACT. Where Rust's M are not R's to the bit, it
            // moves with their last bits: compare bootUniSummary of R's
            "maxDen" => {
                let m = if same_bits {
                    s.max_den
                } else {
                    of_r = " (maxDen of R's M_Then: Rust's differ in the last bits)";
                    boot_uni_summary(&r_m, options.ci).max_den
                };
                count.values += 1;
                if m.to_bits() == r.to_bits() || (m.is_nan() && r.is_nan()) {
                    count.identical += 1;
                } else {
                    problems.push(format!("maxDen: {m:e} vs R {r:e}"));
                }
                continue;
            }
            "median" => s.median,
            "CI_lo" => s.ci[0],
            "CI_up" => s.ci[1],
            other => return Err(format!("summary.csv: {other}")),
        };
        count.check(&what, rust_value, r, &mut problems);
    }
    count.finish(
        &format!(
            "{} resamples{}, median M_Then {:.6}{of_r}:",
            rust.m_then.len(),
            if options.resid { ", resid" } else { "" },
            rust.summary.median
        ),
        &warnings,
        problems,
    )
}

/// `mstochthen_then_boot`: the embedded `thenBoot` against R's, bit for bit.
fn check_then_boot(dir: &Path) -> Result<Checked, String> {
    let tb = then_boot();
    let mut problems = Vec::new();
    let mut count = CloseCount::default();
    let mut exact = |what: String, rust: f64, r: f64, problems: &mut Vec<String>| {
        count.values += 1;
        if rust.to_bits() == r.to_bits() {
            count.identical += 1;
        } else {
            problems.push(format!("{what}: {rust:e} vs R {r:e}"));
        }
    };
    let coef = read_rows(&dir.join("coef.csv"))?;
    if coef.len() != tb.coef.len() {
        return Err(format!(
            "{} coefficient sets, R {}",
            tb.coef.len(),
            coef.len()
        ));
    }
    for (i, (row, rust)) in coef.iter().zip(&tb.coef).enumerate() {
        if row.len() != 3 {
            return Err(format!("coef.csv: {row:?}"));
        }
        for (j, (r, &v)) in row.iter().zip(rust).enumerate() {
            let name = ["a", "b", "c"][j];
            exact(
                format!("coef[{}, {name}]", i + 1),
                v,
                parse_r_number(r)?,
                &mut problems,
            );
        }
    }
    let logres = read_numbers(&dir.join("logres.csv"))?;
    if logres.len() != tb.logres.len() {
        return Err(format!("{} residuals, R {}", tb.logres.len(), logres.len()));
    }
    for (i, (&r, &v)) in logres.iter().zip(&tb.logres).enumerate() {
        exact(format!("logres[{}]", i + 1), v, r, &mut problems);
    }
    for (name, value) in read_name_values(&dir.join("info.csv"))? {
        if name == "nobs" && value != tb.logres.len().to_string() {
            problems.push(format!("nobs {value}, {} residuals", tb.logres.len()));
        }
    }
    count.finish(
        &format!(
            "thenBoot: {} coefficient sets, {} residuals:",
            tb.coef.len(),
            tb.logres.len()
        ),
        "",
        problems,
    )
}

/// A seed R wrote, as R's `set.seed` takes it; R's NA and fractions are not representable.
fn whole_seed(v: f64) -> Result<i32, String> {
    if v.fract() == 0.0 && (f64::from(i32::MIN)..=f64::from(i32::MAX)).contains(&v) {
        #[allow(clippy::cast_possible_truncation)] // whole and in range
        Ok(v as i32)
    } else {
        Err(format!("seed {v} is not an integer"))
    }
}
