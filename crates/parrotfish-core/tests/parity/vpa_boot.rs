//! The `vpa_boot` family: `VPA(param, boot = boot)`, which calls `VPA_boot`
//! (`reference/cases/vpa_boot.csv`).
//!
//! `EXACT`: the reason each resample was skipped, whether it got a plus group, the number of
//! its length classes (`misc$FMvecVPA`); R's warnings, in order (`checkSampledLfq`'s, each
//! resample's `VPA` warnings, the skipped resamples); `maxDen` of N and B (a point of
//! `ks::kde()`'s grid), bit for bit; R's errors.
//! `CLOSE`: each resample's N and B, its mid-lengths and fishing mortality at length, the
//! medians and confidence intervals.

use std::fs;
use std::path::Path;

use parrotfish_core::boot::boot_uni_summary;
use parrotfish_core::mortality::BootResample;
use parrotfish_core::vpa::{Algorithm, AnalysisType, VpaBootLandings, VpaBootOptions, vpa_boot};
use parrotfish_core::{Error, LfqData};

use crate::lfqraise::{raise_error_message, read_per_group};
use crate::{Case, Checked, CloseCount, parse_r_number, read_name_values, read_rows, same_error};

/// The resamples (`boot.csv`) and the options (`options.csv`, and with landings
/// `landings.csv`, `sampleweight.csv` and `raise.csv`).
fn read_inputs(dir: &Path) -> Result<(Vec<BootResample>, VpaBootOptions), String> {
    let mut boot = Vec::new();
    let (mut m, mut fm) = (Vec::new(), Vec::new());
    for row in read_rows(&dir.join("boot.csv"))? {
        let [_, seed, linf, k, mx, fmx] = &row[..] else {
            return Err(format!("boot.csv: {row:?}"));
        };
        let seed = parse_r_number(seed)?;
        #[allow(clippy::cast_possible_truncation)] // R's seeds are integers
        boot.push(BootResample::new(
            seed as i32,
            parse_r_number(linf)?,
            parse_r_number(k)?,
        ));
        m.push(parse_r_number(mx)?);
        fm.push(parse_r_number(fmx)?);
    }

    let mut options = VpaBootOptions::new(m, fm, f64::NAN, f64::NAN);
    // no row for a NULL a or b
    (options.a, options.b) = (None, None);
    for (name, value) in read_name_values(&dir.join("options.csv"))? {
        match name.as_str() {
            "natMort" => {}
            "a" => options.a = Some(parse_r_number(&value)?),
            "b" => options.b = Some(parse_r_number(&value)?),
            "catch_unit" => options.catch_unit = (!value.is_empty()).then_some(value),
            "catch_corFac" if !value.is_empty() => {
                options.catch_cor_fac = value
                    .split(' ')
                    .map(parse_r_number)
                    .collect::<Result<_, _>>()?;
            }
            "catch_corFac" => {}
            "LW_unit" => options.lw_unit = value.parse().map_err(|e| format!("LW_unit: {e}"))?,
            "analysis_type" => {
                options.analysis_type = match value.as_str() {
                    "VPA" => AnalysisType::Vpa,
                    "CA" => AnalysisType::Ca,
                    other => return Err(format!("analysis_type {other}")),
                };
            }
            "algorithm" => {
                options.algorithm = match value.as_str() {
                    "new" => Algorithm::New,
                    "old" => Algorithm::Old,
                    other => return Err(format!("algorithm {other}")),
                };
            }
            "yearSel" if !value.is_empty() => {
                let year = parse_r_number(&value)?;
                #[allow(clippy::cast_possible_truncation)] // a year
                options.year_sel.push(year as i32);
            }
            "yearSel" => {}
            "yearCombine" => {
                options.year_combine = match value.as_str() {
                    "TRUE" => true,
                    "FALSE" => false,
                    other => return Err(format!("yearCombine {other}")),
                };
            }
            "binSize" if !value.is_empty() => options.bin_size = Some(parse_r_number(&value)?),
            "binSize" => {}
            "CI" => options.ci = parse_r_number(&value)?,
            other => return Err(format!("options.csv: unknown {other}")),
        }
    }

    let landings = dir.join("landings.csv");
    if landings.is_file() {
        let sample_weight = dir.join("sampleweight.csv");
        let mut l = VpaBootLandings {
            landings: read_per_group(&landings)?,
            sample_weight: sample_weight
                .is_file()
                .then(|| read_per_group(&sample_weight))
                .transpose()?,
            ..VpaBootLandings::default()
        };
        for (name, value) in read_name_values(&dir.join("raise.csv"))? {
            match name.as_str() {
                "raiseBy" => l.raise_by = value.parse().map_err(|e| format!("raiseBy: {e}"))?,
                other => return Err(format!("raise.csv: unknown {other}")),
            }
        }
        options.landings = Some(l);
    }
    Ok((boot, options))
}

/// The lines of a file R wrote, if it did.
fn lines_of(path: &Path) -> Vec<String> {
    fs::read_to_string(path)
        .map(|t| t.lines().map(str::to_owned).collect())
        .unwrap_or_default()
}

/// R's `stop()` message for the error Rust returned: `VPA_boot`'s own, `lfqRaise`'s, or one
/// of `bootLfq`'s and `lfqModify`'s.
fn same_boot_error(rust: &Error, r_message: &str) -> bool {
    match rust {
        Error::VpaMissingLengthWeight => {
            r_message
                == "VPA requires information about the length-weight relationship. Please provide 'a' and 'b' estimates in param."
        }
        Error::CatchCorFacLength { .. } => {
            r_message == "catch_corFac has to be a single value or one value per sample."
        }
        Error::VpaBootPlusGroup { .. } => r_message == "missing value where TRUE/FALSE needed",
        _ => match raise_error_message(rust) {
            Some(message) => r_message == message,
            None => same_error(rust, r_message),
        },
    }
}

pub(crate) fn check_vpa_boot(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let input = fs::read_to_string(dir.join("input.csv")).map_err(|e| e.to_string())?;
    let lfq = LfqData::from_csv_str(&input).map_err(|e| format!("input.csv: {e}"))?;
    let (boot, options) = read_inputs(dir)?;
    let ci = options.ci;
    let result = vpa_boot(&lfq, &boot, &options);

    let r_warnings = lines_of(&dir.join("warnings.txt"));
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
    let warnings = rust.r_warnings();
    if warnings != r_warnings {
        problems.push(format!("warnings {warnings:?} vs R {r_warnings:?}"));
    }

    // resamples.csv: x,N,B,plus_group,skip
    // R's N and B of each resample, and whether Rust's are the same bits
    let mut r_columns: [Vec<f64>; 2] = Default::default();
    let mut same_bits = [true; 2];
    let rows = read_rows(&dir.join("resamples.csv"))?;
    if rows.len() != rust.resamples.len() {
        return Err(format!(
            "{} resamples, R {}",
            rust.resamples.len(),
            rows.len()
        ));
    }
    for (x, (row, r)) in rows.iter().zip(&rust.resamples).enumerate() {
        let [_, n, b, plus_group, skip] = &row[..] else {
            return Err(format!("resamples.csv: {row:?}"));
        };
        let skip_rust = r.skip.map_or("NA", |s| s.r_name());
        if skip_rust != skip {
            problems.push(format!(
                "resample {}: skipped '{skip_rust}', R '{skip}'",
                x + 1
            ));
        }
        let plus_group_rust = match r.plus_group {
            Some(true) => "TRUE",
            Some(false) => "FALSE",
            None => "NA",
        };
        if plus_group_rust != plus_group {
            problems.push(format!(
                "resample {}: plus group {plus_group_rust}, R {plus_group}",
                x + 1
            ));
        }
        for (j, (what, a, b)) in [("N", r.n, n), ("B", r.b, b)].into_iter().enumerate() {
            let b = num(b, &mut problems);
            count.check(&format!("resample {} {what}", x + 1), a, b, &mut problems);
            r_columns[j].push(b);
            same_bits[j] &= a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan());
        }
    }

    // fmvec.csv: x,i,midLength,FM
    let fmvec = read_rows(&dir.join("fmvec.csv"))?;
    let rust_fm: Vec<(usize, f64, f64)> = rust
        .resamples
        .iter()
        .enumerate()
        .filter_map(|(x, r)| r.fm_vec.as_ref().map(|f| (x, f)))
        .flat_map(|(x, f)| {
            f.mid_lengths
                .iter()
                .zip(&f.fm)
                .map(move |(&l, &fm)| (x + 1, l, fm))
        })
        .collect();
    if fmvec.len() == rust_fm.len() {
        for (row, &(x, l, fm)) in fmvec.iter().zip(&rust_fm) {
            let [rx, i, r_l, r_fm] = &row[..] else {
                return Err(format!("fmvec.csv: {row:?}"));
            };
            if *rx != x.to_string() {
                problems.push(format!("FMvecVPA: a class of resample {x}, R {rx}"));
                break;
            }
            let (r_l, r_fm) = (num(r_l, &mut problems), num(r_fm, &mut problems));
            count.check(
                &format!("FMvecVPA {x} midLengths[{i}]"),
                l,
                r_l,
                &mut problems,
            );
            count.check(&format!("FMvecVPA {x} FM[{i}]"), fm, r_fm, &mut problems);
        }
    } else {
        problems.push(format!(
            "{} length classes in FMvecVPA, R {}",
            rust_fm.len(),
            fmvec.len()
        ));
    }

    // summary.csv: what,name,value
    let summaries = [("N", &rust.n), ("B", &rust.b)];
    let mut compared = 0;
    let mut of_r_values: Vec<String> = Vec::new();
    for row in read_rows(&dir.join("summary.csv"))? {
        let [what, name, value] = &row[..] else {
            return Err(format!("summary.csv: {row:?}"));
        };
        let r_value = num(value, &mut problems);
        let Some((j, (_, s))) = summaries.iter().enumerate().find(|(_, (n, _))| n == name) else {
            problems.push(format!("summary.csv: R has {what} of {name}, Rust not"));
            continue;
        };
        compared += 1;
        let rust_value = match what.as_str() {
            // ks::kde's mode, a grid point: EXACT. It moves with the last bits of the values
            // (linbin's truncation of the largest one changes dpik's bandwidth and the grid),
            // so where Rust's resamples are not R's to the bit (the maths library:
            // TECHNICAL.md), compare bootUniSummary of R's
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
    if compared != 4 * summaries.len() {
        problems.push(format!("2 summaries in Rust, {compared} values in R"));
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
    count.finish(
        &format!(
            "{} resamples, {skipped} skipped, median N {:.6}{of_r}:",
            rust.resamples.len(),
            rust.n.median
        ),
        &warns,
        problems,
    )
}
