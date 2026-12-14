//! The `catchcurve_boot` family: `catchCurve(param, boot = boot)`, which calls `catchCurve_boot`
//! and `ccAutoRegInt` (`reference/cases/catchcurve_boot.csv`).
//!
//! `EXACT`: each resample's regression points (`ccAutoRegInt`'s result, or `reg_int`), the
//! reason it was skipped, whether its selection was knife-edge and the number of its points
//! (`misc$datcc`); the number of resamples whose ogive failed (R's warning); `maxDen` of Z,
//! FM, `L50` and `L75` (a point of `ks::kde()`'s grid), bit for bit; R's errors.
//! `CLOSE`: each resample's Z, FM, `L50`, `L75`, intercept (`misc$intsCC`) and points, the
//! medians and confidence intervals, and `misc$regint`.

use std::path::Path;

use parrotfish_core::LfqData;
use parrotfish_core::boot::boot_uni_summary;
use parrotfish_core::mortality::{
    BootResample, BootUniSummary, CatchCurveBootOptions, catch_curve_boot,
};

use crate::{Case, Checked, CloseCount, compare_error, parse_r_number, r_conditions, read_rows};

/// A 1-based point number R wrote, 0-based; `None` for NA.
fn point(s: &str) -> Result<Option<usize>, String> {
    let v = parse_r_number(s)?;
    if v.is_nan() {
        return Ok(None);
    }
    if v < 1.0 || v.fract() != 0.0 {
        return Err(format!("point {s}"));
    }
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // a whole number >= 1
    Ok(Some(v as usize - 1))
}

/// "a b" as two numbers; `None` for an empty cell.
fn pair(s: &str) -> Result<Option<[f64; 2]>, String> {
    if s.is_empty() {
        return Ok(None);
    }
    let v: Vec<f64> = s.split(' ').map(parse_r_number).collect::<Result<_, _>>()?;
    match v[..] {
        [a, b] => Ok(Some([a, b])),
        _ => Err(format!("'{s}': two numbers expected")),
    }
}

/// The resamples (`boot.csv`) and the options (`options.csv`).
fn read_inputs(dir: &Path) -> Result<(Vec<BootResample>, CatchCurveBootOptions), String> {
    let mut options = CatchCurveBootOptions::default();
    let mut seasonal = false;
    let mut nat_mort = false;
    let flag = |v: &str| match v {
        "TRUE" => Ok(true),
        "FALSE" => Ok(false),
        _ => Err(format!("options.csv: '{v}' is not TRUE or FALSE")),
    };
    for row in read_rows(&dir.join("options.csv"))? {
        let [name, value] = &row[..] else {
            return Err(format!("options.csv: {row:?}"));
        };
        match name.as_str() {
            "cumulative" => options.cumulative = flag(value)?,
            "calc_ogive" => options.calc_ogive = flag(value)?,
            "reg_int" => {
                options.reg_int = match pair(value)? {
                    Some([a, b]) => Some((
                        point(&a.to_string())?.ok_or("reg_int NA")?,
                        point(&b.to_string())?.ok_or("reg_int NA")?,
                    )),
                    None => None,
                };
            }
            "agerange" => options.agerange = pair(value)?,
            "natMort" => nat_mort = !value.is_empty(),
            "robustReg" => options.robust_reg = flag(value)?,
            "yearSel" if !value.is_empty() => {
                let year = parse_r_number(value)?;
                #[allow(clippy::cast_possible_truncation)] // a year
                options.year_sel.push(year as i32);
            }
            "yearSel" => {}
            "yearCombine" => options.year_combine = flag(value)?,
            "binSize" if !value.is_empty() => options.bin_size = Some(parse_r_number(value)?),
            "binSize" => {}
            "CI" => options.ci = parse_r_number(value)?,
            "seasonal" => seasonal = flag(value)?,
            other => return Err(format!("options.csv: unknown {other}")),
        }
    }
    let mut boot = Vec::new();
    let mut m = Vec::new();
    for row in read_rows(&dir.join("boot.csv"))? {
        let [_, seed, linf, k, c, ts, mx] = &row[..] else {
            return Err(format!("boot.csv: {row:?}"));
        };
        let seed = parse_r_number(seed)?;
        #[allow(clippy::cast_possible_truncation)] // R's seeds are integers
        let mut b = BootResample::new(seed as i32, parse_r_number(linf)?, parse_r_number(k)?);
        if seasonal {
            b.c = parse_r_number(c)?;
            b.ts = parse_r_number(ts)?;
        }
        boot.push(b);
        m.push(parse_r_number(mx)?);
    }
    if nat_mort {
        options.nat_mort = Some(m);
    }
    Ok((boot, options))
}

pub(crate) fn check_catchcurve_boot(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let input = std::fs::read_to_string(dir.join("input.csv")).map_err(|e| e.to_string())?;
    let lfq = LfqData::from_csv_str(&input).map_err(|e| format!("input.csv: {e}"))?;
    let (boot, options) = read_inputs(dir)?;
    let ci = options.ci;
    let result = catch_curve_boot(&lfq, &boot, &options);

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
    // R's Z, FM, L50 and L75 of each resample, and whether Rust's are the same bits
    let mut r_columns: [Vec<f64>; 4] = Default::default();
    let mut same_bits = [true; 4];
    let num = |s: &str, problems: &mut Vec<String>| {
        parse_r_number(s).unwrap_or_else(|e| {
            problems.push(e);
            f64::NAN
        })
    };

    // resamples.csv: x,Z,FM,L50,L75,intercept,knifeEdge,skip,from,to
    let rows = read_rows(&dir.join("resamples.csv"))?;
    if rows.len() != rust.resamples.len() {
        return Err(format!(
            "{} resamples, R {}",
            rust.resamples.len(),
            rows.len()
        ));
    }
    for (x, (row, r)) in rows.iter().zip(&rust.resamples).enumerate() {
        let [_, z, fm, l50, l75, intercept, knife_edge, skip, from, to] = &row[..] else {
            return Err(format!("resamples.csv: {row:?}"));
        };
        let skip_rust = r.skip.map_or("NA", |s| s.r_name());
        if skip_rust != skip {
            problems.push(format!(
                "resample {}: skipped '{skip_rust}', R '{skip}'",
                x + 1
            ));
        }
        let (from, to) = (point(from)?, point(to)?);
        let ri_r = from.zip(to);
        if r.reg_int != ri_r {
            problems.push(format!(
                "resample {}: points {:?}, R {ri_r:?} (0-based)",
                x + 1,
                r.reg_int
            ));
        }
        if r.knife_edge.to_string().to_uppercase() != *knife_edge {
            problems.push(format!("resample {}: knife-edge {}", x + 1, r.knife_edge));
        }
        let values = [
            ("Z", r.z, z),
            ("FM", r.fm.unwrap_or(f64::NAN), fm),
            ("L50", r.l50.unwrap_or(f64::NAN), l50),
            ("L75", r.l75.unwrap_or(f64::NAN), l75),
            ("intercept", r.intercept, intercept),
        ];
        for (j, (what, a, b)) in values.into_iter().enumerate() {
            let b = num(b, &mut problems);
            count.check(&format!("resample {} {what}", x + 1), a, b, &mut problems);
            if j < 4 {
                r_columns[j].push(b);
                same_bits[j] &= a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan());
            }
        }
    }

    // datcc.csv: x,i,px,py
    let datcc = read_rows(&dir.join("datcc.csv"))?;
    let rust_points: Vec<(usize, f64, f64)> = rust
        .resamples
        .iter()
        .enumerate()
        .flat_map(|(x, r)| r.points.iter().map(move |&(px, py)| (x + 1, px, py)))
        .collect();
    if datcc.len() == rust_points.len() {
        for (row, &(x, px, py)) in datcc.iter().zip(&rust_points) {
            if row[0] != x.to_string() {
                problems.push(format!("datcc: a point of resample {x}, R {}", row[0]));
                break;
            }
            let (rx, ry) = (num(&row[2], &mut problems), num(&row[3], &mut problems));
            count.check(&format!("datcc {x} x[{}]", row[1]), px, rx, &mut problems);
            count.check(&format!("datcc {x} y[{}]", row[1]), py, ry, &mut problems);
        }
    } else {
        problems.push(format!(
            "{} regression points, R {}",
            rust_points.len(),
            datcc.len()
        ));
    }

    // summary.csv: what,name,value
    let summaries: [(&str, Option<&BootUniSummary>); 4] = [
        ("Z", Some(&rust.z)),
        ("FM", rust.fm.as_ref()),
        ("L50", rust.l50.as_ref()),
        ("L75", rust.l75.as_ref()),
    ];
    let mut compared = 0;
    let mut of_r_values: Vec<String> = Vec::new();
    for row in read_rows(&dir.join("summary.csv"))? {
        let [what, name, value] = &row[..] else {
            return Err(format!("summary.csv: {row:?}"));
        };
        let r_value = num(value, &mut problems);
        let rust_value = match (what.as_str(), name.as_str()) {
            ("regint", "lo") => rust.regint[0],
            ("regint", "up") => rust.regint[1],
            ("noOgive", _) => {
                if rust.no_ogive.to_string() != *value {
                    problems.push(format!("noOgive {}, R {value}", rust.no_ogive));
                }
                continue;
            }
            (what, name) => {
                let Some((j, (_, Some(s)))) =
                    summaries.iter().enumerate().find(|(_, (n, _))| *n == name)
                else {
                    problems.push(format!("summary.csv: R has {what} of {name}, Rust not"));
                    continue;
                };
                compared += 1;
                match what {
                    // ks::kde's mode, a grid point: EXACT. It moves with the last bits of
                    // the values (linbin's truncation of the largest one changes dpik's
                    // bandwidth and the grid), so where Rust's resamples are not R's to the
                    // bit (the maths library: TECHNICAL.md), compare bootUniSummary of R's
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
                }
            }
        };
        count.check(
            &format!("{what} {name}"),
            rust_value,
            r_value,
            &mut problems,
        );
    }
    let rust_summaries = summaries.iter().filter(|(_, s)| s.is_some()).count();
    if compared != 4 * rust_summaries {
        problems.push(format!(
            "{rust_summaries} summaries in Rust, {compared} values in R"
        ));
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
    count.finish(
        &format!(
            "{} resamples, {skipped} skipped, median Z {:.6}{of_r}:",
            rust.resamples.len(),
            rust.z.median
        ),
        &warnings,
        problems,
    )
}
