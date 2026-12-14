//! `bootUniSummary`: the `bootunisummary` family (`reference/cases/bootunisummary.csv`,
//! TropFishR's internal `bootUniSummary` on given vectors), with the univariate kernel density
//! `ks::kde(xx)` it takes the mode of.
//!
//! - `EXACT`, bit for bit: `maxDen` (a point of `kde`'s grid, or a value of the vector); R's
//!   message where `kde` stops.
//! - `CLOSE`: `median` and `CI`; `kde`'s bandwidth `h` (KernSmooth's `dpik`) and grid
//!   (`eval.points`).
//! - `KDE`: the density on the grid (`estimate`, `|rust - r| <= 1e-9 |r|`): it goes through
//!   `exp` and R's `fft()` (`sin`, `cos`), from the maths library; TECHNICAL.md, "Tolerance
//!   tiers".

use std::fs;
use std::path::Path;

use parrotfish_core::boot::{boot_uni_summary, kde_1d};

use crate::boot_summary::KDE_REL;
use crate::{Case, Checked, CloseCount, parse_r_number, read_column, read_rows};

/// The `KDE` values of one case: how many, how many identical, the largest relative
/// difference.
#[derive(Default)]
struct KdeCount {
    values: usize,
    identical: usize,
    max_rel: f64,
}

pub(crate) fn check_bootunisummary(_case: &Case, dir: &Path) -> Result<Checked, String> {
    // input.csv: x, the vector, non-finite values kept
    let x: Vec<f64> = read_column(&dir.join("input.csv"))?
        .iter()
        .map(|v| parse_r_number(v))
        .collect::<Result<_, _>>()?;
    let mut ci = 95.0;
    for line in read_column(&dir.join("args.csv"))? {
        match line.split_once(',') {
            Some(("CI", value)) => ci = parse_r_number(value)?,
            _ => return Err(format!("args.csv: '{line}'")),
        }
    }
    let rust = boot_uni_summary(&x, ci);

    let mut problems = Vec::new();
    let mut close = CloseCount::default();
    let mut exact = 0;
    // summary.csv: what,value
    for row in read_rows(&dir.join("summary.csv"))? {
        let [what, value] = &row[..] else {
            return Err(format!("summary.csv: {row:?}"));
        };
        let r = parse_r_number(value)?;
        match what.as_str() {
            "maxDen" => {
                exact += 1;
                if !(rust.max_den.to_bits() == r.to_bits() || (rust.max_den.is_nan() && r.is_nan()))
                {
                    problems.push(format!("maxDen: {:e} vs R {r:e}", rust.max_den));
                }
            }
            "median" => close.check("median", rust.median, r, &mut problems),
            "CI_lo" => close.check("CI lo", rust.ci[0], r, &mut problems),
            "CI_up" => close.check("CI up", rust.ci[1], r, &mut problems),
            other => return Err(format!("summary.csv: unknown {other}")),
        }
    }
    if exact != 1 || close.values != 3 {
        return Err("summary.csv: maxDen, median, CI_lo and CI_up expected".into());
    }

    // kde.csv (the density) or kde_error.txt (kde stops): of the finite values, when they are
    // not all the same
    let xx: Vec<f64> = x.iter().copied().filter(|v| v.is_finite()).collect();
    let kde_path = dir.join("kde.csv");
    let error_path = dir.join("kde_error.txt");
    let mut kde = KdeCount::default();
    let density = if kde_path.exists() || error_path.exists() {
        "density"
    } else {
        "no density"
    };
    match (kde_path.exists(), fs::read_to_string(&error_path).ok()) {
        (false, None) =>
        {
            #[allow(clippy::float_cmp)]
            if xx.len() > 1 && xx.iter().any(|&v| v != xx[0]) {
                return Err("R wrote no density for values that are not all the same".into());
            }
        }
        (false, Some(r_message)) => match kde_1d(&xx) {
            Err(m) if m == r_message.trim() => exact += 1,
            Err(m) => problems.push(format!("kde stops: '{m}', R '{}'", r_message.trim())),
            Ok(_) => problems.push(format!("R's kde stops ({}), Rust's not", r_message.trim())),
        },
        (true, Some(_)) => return Err("both kde.csv and kde_error.txt".into()),
        (true, None) => {
            let k = kde_1d(&xx).map_err(|e| format!("Rust's kde stops ({e}), R's not"))?;
            let (mut r_h, mut r_points, mut r_estimate) = (Vec::new(), Vec::new(), Vec::new());
            for row in read_rows(&kde_path)? {
                let [what, index, value] = &row[..] else {
                    return Err(format!("kde.csv: {row:?}"));
                };
                let values = match what.as_str() {
                    "h" => &mut r_h,
                    "eval.points" => &mut r_points,
                    "estimate" => &mut r_estimate,
                    _ => return Err(format!("kde.csv: {row:?}")),
                };
                if index.parse::<usize>() != Ok(values.len() + 1) {
                    return Err(format!("kde.csv: {row:?}"));
                }
                values.push(parse_r_number(value)?);
            }
            if r_h.len() != 1
                || r_points.len() != k.eval_points.len()
                || r_estimate.len() != k.estimate.len()
            {
                return Err(format!(
                    "kde.csv: {} grid points and {} densities, Rust {} and {}",
                    r_points.len(),
                    r_estimate.len(),
                    k.eval_points.len(),
                    k.estimate.len()
                ));
            }
            close.check("h", k.h, r_h[0], &mut problems);
            for (i, (&rust_value, &r)) in k.eval_points.iter().zip(&r_points).enumerate() {
                close.check(
                    &format!("eval.points {}", i + 1),
                    rust_value,
                    r,
                    &mut problems,
                );
            }
            for (i, (&rust_value, &r)) in k.estimate.iter().zip(&r_estimate).enumerate() {
                kde.values += 1;
                #[allow(clippy::float_cmp)]
                if rust_value == r {
                    kde.identical += 1;
                    continue;
                }
                let rel = (rust_value - r).abs() / r.abs();
                kde.max_rel = kde.max_rel.max(rel);
                if rel.is_nan() || rel > KDE_REL {
                    problems.push(format!(
                        "estimate {}: {rust_value:e} vs R {r:e} (rel {rel:.1e})",
                        i + 1
                    ));
                }
            }
        }
    }

    if !problems.is_empty() {
        problems.truncate(10);
        return Err(problems.join("; "));
    }
    let kde_line = if kde.values > 0 {
        format!(
            "; density {}/{} identical (max rel diff {:.1e})",
            kde.identical, kde.values, kde.max_rel
        )
    } else {
        format!("; {density}")
    };
    Ok(Checked {
        line: format!(
            "maxDen identical; median, CI, h and grid {}/{} identical (max |diff| {:.1e}){kde_line}",
            close.identical, close.values, close.max_abs
        ),
        identical: exact + close.identical + kde.identical,
        values: exact + close.values + kde.values,
    })
}
