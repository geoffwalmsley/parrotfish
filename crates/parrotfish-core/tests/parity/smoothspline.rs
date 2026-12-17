//! The `smoothspline` family: R's `smooth.spline(x, y, spar = )` and `predict()` of it
//! (`reference/cases/smoothspline.csv`), as `predict_mod`'s Thompson and Bell model calls them.
//!
//! `EXACT`: the number of observations, of unique `x` and of coefficients, LINPACK's `info`
//! where R warns, whether R warns, and R's errors (of `smooth.spline` and of `predict`).
//! `CLOSE`: the unique `x`, their weights, mean `y`, fitted values and leverages, `tol`, `df`,
//! `lambda`, `ratio`, `spar`, the three criteria, the knots, the coefficients, `min`, `range`
//! and the predictions of every derivative from 0 to 4.

use std::fs;
use std::path::Path;

use parrotfish_core::rstats::{SmoothSpline, smooth_spline};

use crate::{
    Case, Checked, CloseCount, compare_error, parse_r_number, r_conditions, read_name_values,
    read_numbers, read_rows, same_error,
};

/// The derivatives R predicted: the columns `d0` to `d4` of predict.csv.
const DERIVS: usize = 5;

/// A count R wrote as a number (`n`, `nk`, `errorI`), which must be Rust's exactly.
fn check_count(what: &str, rust: usize, r: &str, problems: &mut Vec<String>) {
    if r.parse::<usize>() != Ok(rust) {
        problems.push(format!("{what}: {rust} vs R {r}"));
    }
}

/// fit.csv, scalars.csv, knot.csv and coef.csv against the fit.
fn compare_fit(
    rust: &SmoothSpline,
    dir: &Path,
    count: &mut CloseCount,
    problems: &mut Vec<String>,
) -> Result<(), String> {
    let rows = read_rows(&dir.join("fit.csv"))?;
    if rows.len() != rust.x.len() {
        return Err(format!("{} unique x, R {}", rust.x.len(), rows.len()));
    }
    for (i, row) in rows.iter().enumerate() {
        let [x, y, w, yin, lev] = row.as_slice() else {
            return Err(format!("fit.csv: row {row:?}"));
        };
        for (name, rust, r) in [
            ("x", rust.x[i], x),
            ("y", rust.y[i], y),
            ("w", rust.w[i], w),
            ("yin", rust.yin[i], yin),
            ("lev", rust.lev[i], lev),
        ] {
            count.check(&format!("{name}[{i}]"), rust, parse_r_number(r)?, problems);
        }
    }

    for (name, r) in read_name_values(&dir.join("scalars.csv"))? {
        let value = match name.as_str() {
            "n" => {
                check_count("n", rust.n, &r, problems);
                continue;
            }
            "nk" => {
                check_count("nk", rust.fit.nk(), &r, problems);
                continue;
            }
            // iparms[["errorI"]]: NA unless dpbfa failed
            "errorI" => {
                match rust.ier {
                    Some(ier) => check_count("errorI", ier, &r, problems),
                    None if r == "NA" => {}
                    None => problems.push(format!("errorI: none vs R {r}")),
                }
                continue;
            }
            "tol" => rust.tol,
            "df" => rust.df,
            "lambda" => rust.lambda,
            "ratio" => rust.ratio,
            "spar" => rust.spar,
            "cv.crit" => rust.cv_crit,
            "pen.crit" => rust.pen_crit,
            "crit" => rust.crit,
            "min" => rust.fit.min(),
            "range" => rust.fit.range(),
            other => return Err(format!("scalars.csv: unknown name {other}")),
        };
        count.check(&name, value, parse_r_number(&r)?, problems);
    }

    for (name, rust, file) in [
        ("knot", rust.fit.knot(), "knot.csv"),
        ("coef", rust.fit.coef(), "coef.csv"),
    ] {
        let r = read_numbers(&dir.join(file))?;
        if rust.len() != r.len() {
            return Err(format!("{} {name}, R {}", rust.len(), r.len()));
        }
        for (i, (&a, &b)) in rust.iter().zip(&r).enumerate() {
            count.check(&format!("{name}[{i}]"), a, b, problems);
        }
    }
    Ok(())
}

/// `predict(fit, newx, deriv = 0)`, ..., `deriv = 4` against predict.csv, or R's error
/// (predict_error.txt). `Ok(true)` where both stop.
fn compare_predict(
    rust: &SmoothSpline,
    dir: &Path,
    count: &mut CloseCount,
    problems: &mut Vec<String>,
) -> Result<bool, String> {
    let newx = read_numbers(&dir.join("newx.csv"))?;
    let predicted: Result<Vec<Vec<f64>>, _> = (0..DERIVS)
        .map(|deriv| rust.predict(&newx, deriv))
        .collect();

    if let Ok(r_error) = fs::read_to_string(dir.join("predict_error.txt")) {
        let r_error = r_error.trim();
        return match predicted {
            Err(e) if same_error(&e, r_error) => Ok(true),
            Err(e) => Err(format!(
                "predict: R stops with '{r_error}', Rust with '{e}'"
            )),
            Ok(_) => Err(format!("predict: R stops with '{r_error}', Rust does not")),
        };
    }
    let predicted = predicted.map_err(|e| format!("predict: Rust fails ({e}), R does not"))?;
    let rows = read_rows(&dir.join("predict.csv"))?;
    if rows.len() != newx.len() {
        return Err(format!(
            "predict.csv: {} rows for {} x",
            rows.len(),
            newx.len()
        ));
    }
    for (i, row) in rows.iter().enumerate() {
        if row.len() != 1 + DERIVS {
            return Err(format!("predict.csv: row {row:?}"));
        }
        count.check(
            &format!("predict x[{i}]"),
            newx[i],
            parse_r_number(&row[0])?,
            problems,
        );
        for (deriv, y) in predicted.iter().enumerate() {
            count.check(
                &format!("deriv {deriv} at x[{i}] = {}", newx[i]),
                y[i],
                parse_r_number(&row[1 + deriv])?,
                problems,
            );
        }
    }
    Ok(false)
}

pub(crate) fn check_smoothspline(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let x = read_numbers(&dir.join("x.csv"))?;
    let y = read_numbers(&dir.join("y.csv"))?;
    let args = read_name_values(&dir.join("args.csv"))?;
    let [(name, spar)] = args.as_slice() else {
        return Err(format!("args.csv: {args:?}"));
    };
    if name != "spar" {
        return Err(format!("args.csv: unknown name {name}"));
    }
    let result = smooth_spline(&x, &y, parse_r_number(spar)?);

    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error);
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;

    let mut problems = Vec::new();
    let mut count = CloseCount::default();
    // R warns ("smoothing parameter value too large", "setting df = 1  __use with care!__")
    // exactly where dpbfa failed
    let r_warns = !warnings.is_empty();
    if r_warns != rust.ier.is_some() {
        problems.push(format!(
            "R {}, Rust's ier is {:?}",
            if r_warns { "warns" } else { "does not warn" },
            rust.ier
        ));
    }
    compare_fit(&rust, dir, &mut count, &mut problems)?;
    let predict_stops = compare_predict(&rust, dir, &mut count, &mut problems)?;

    let what = format!(
        "{} unique x, nk {}, df {:.6}, lambda {:.3e}{}:",
        rust.x.len(),
        rust.fit.nk(),
        rust.df,
        rust.lambda,
        if predict_stops {
            ", predict stops in both"
        } else {
            ""
        }
    );
    count.finish(&what, &warnings, problems)
}
