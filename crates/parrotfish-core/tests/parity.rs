//! R parity: runs the port on every case in `reference/cases.csv` and compares the results with
//! TropFishR's outputs in `reference/output/` (`reference/README.md`), at the tolerance tiers of
//! TECHNICAL.md, "Tolerance tiers":
//!
//! - `EXACT`: `peaks_mat`; which scores are positive, negative and zero; R's errors.
//! - `CLOSE`: `rcounts` and `ASP`, `|rust - r| <= 1e-12 |r| + 1e-12`.
//!
//! Writes the summary to `.parity-summary.txt` at the repository root (git-ignored).

// EXACT comparisons are meant exactly; R writes peaks_mat as doubles.
#![allow(clippy::float_cmp, clippy::cast_precision_loss)]

use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use parrotfish_core::elefan::{RestructureOptions, Restructured, lfq_restructure};
use parrotfish_core::wide::{WideTable, read_wide_csv};
use parrotfish_core::{Error, LfqData};

const CLOSE_REL: f64 = 1e-12;
const CLOSE_ABS: f64 = 1e-12;

fn close(rust: f64, r: f64) -> bool {
    (rust - r).abs() <= CLOSE_REL * r.abs() + CLOSE_ABS
}

fn reference_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../reference")
}

fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

struct Case {
    name: String,
    ma: usize,
    addl_sqrt: bool,
}

fn cases() -> Vec<Case> {
    let mut rdr = csv::Reader::from_path(reference_dir().join("cases.csv")).unwrap();
    let header = rdr.headers().unwrap().clone();
    let col = |name: &str| header.iter().position(|h| h == name).unwrap();
    let (case, ma, sqrt) = (col("case"), col("MA"), col("addl_sqrt"));
    rdr.records()
        .map(|rec| {
            let rec = rec.unwrap();
            Case {
                name: rec[case].to_owned(),
                ma: rec[ma].parse().unwrap(),
                addl_sqrt: match &rec[sqrt] {
                    "TRUE" => true,
                    "FALSE" => false,
                    other => panic!("addl_sqrt must be TRUE or FALSE, got {other}"),
                },
            }
        })
        .collect()
}

fn read_table(path: &Path) -> Result<WideTable, String> {
    let file = fs::File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    read_wide_csv(file).map_err(|e| format!("{}: {e}", path.display()))
}

/// R's `stop()` message for the error Rust returned.
fn same_error(rust: &Error, r_message: &str) -> bool {
    match rust {
        Error::InvalidMovingAverage(_) => r_message.contains("MA must be an odd integer"),
        Error::EmptySample { index, date } => r_message.contains(&format!(
            "Sample {} (Date: {date}) contains only zeros",
            index + 1
        )),
        _ => false,
    }
}

/// Compares one case; the summary line, or what differs.
fn check_restructure(case: &Case) -> Result<String, String> {
    let dir = reference_dir().join("output/restructure").join(&case.name);
    if !dir.is_dir() {
        return Err(format!(
            "no R output; run reference/run_r_reference.sh {}",
            case.name
        ));
    }
    let input = fs::read_to_string(dir.join("input.csv")).map_err(|e| e.to_string())?;
    let lfq = LfqData::from_csv_str(&input).map_err(|e| format!("input.csv: {e}"))?;
    let result = lfq_restructure(
        &lfq,
        RestructureOptions {
            ma: case.ma,
            addl_sqrt: case.addl_sqrt,
        },
    );

    if let Ok(r_error) = fs::read_to_string(dir.join("error.txt")) {
        let r_error = r_error.trim();
        return match result {
            Err(e) if same_error(&e, r_error) => Ok(format!("both stop: {e}")),
            Err(e) => Err(format!("R stops with '{r_error}', Rust with '{e}'")),
            Ok(_) => Err(format!("R stops with '{r_error}', Rust does not")),
        };
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;
    compare(&rust, &dir)
}

fn compare(rust: &Restructured, dir: &Path) -> Result<String, String> {
    let rcounts = read_table(&dir.join("rcounts.csv"))?.values;
    let peaks = read_table(&dir.join("peaks_mat.csv"))?.values;
    let summary = fs::read_to_string(dir.join("summary.csv")).map_err(|e| e.to_string())?;
    let r_asp: f64 = summary
        .lines()
        .nth(1)
        .and_then(|l| l.split(',').next())
        .and_then(|v| v.parse().ok())
        .ok_or("summary.csv: no ASP")?;

    if rust.rcounts.dim() != rcounts.dim() || rust.peaks_mat.dim() != peaks.dim() {
        return Err(format!(
            "shape {:?}, R {:?}",
            rust.rcounts.dim(),
            rcounts.dim()
        ));
    }

    let mut problems = Vec::new();
    let (mut identical, mut max_abs) = (0, 0.0_f64);
    for ((idx, &a), &b) in rust.rcounts.indexed_iter().zip(&rcounts) {
        if a == b {
            identical += 1;
        }
        max_abs = max_abs.max((a - b).abs());
        if (a > 0.0, a < 0.0) != (b > 0.0, b < 0.0) {
            problems.push(format!("rcounts{idx:?} sign: {a} vs R {b}"));
        } else if !close(a, b) {
            problems.push(format!("rcounts{idx:?}: {a} vs R {b}"));
        }
    }
    for ((idx, &a), &b) in rust.peaks_mat.indexed_iter().zip(&peaks) {
        if a as f64 != b {
            problems.push(format!("peaks_mat{idx:?}: {a} vs R {b}"));
        }
    }
    if !close(rust.asp, r_asp) {
        problems.push(format!("ASP: {} vs R {r_asp}", rust.asp));
    }

    if problems.is_empty() {
        Ok(format!(
            "rcounts {identical}/{} identical (max |diff| {max_abs:.1e}), peaks_mat identical, ASP |diff| {:.1e}",
            rcounts.len(),
            (rust.asp - r_asp).abs()
        ))
    } else {
        problems.truncate(10);
        Err(problems.join("; "))
    }
}

#[test]
fn restructure_matches_tropfishr() {
    let cases = cases();
    let mut lines = Vec::new();
    let mut failures = Vec::new();
    for case in &cases {
        match check_restructure(case) {
            Ok(line) => lines.push(format!("  {:<20} ok    {line}", case.name)),
            Err(e) => {
                lines.push(format!("  {:<20} FAIL  {e}", case.name));
                failures.push(case.name.clone());
            }
        }
    }

    let provenance = fs::read_to_string(reference_dir().join("output/provenance.txt"))
        .unwrap_or_else(|_| "no reference/output/provenance.txt".into());
    let now = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or_default();
    let now = chrono::DateTime::from_timestamp(i64::try_from(now).unwrap_or_default(), 0)
        .map(|t| t.to_rfc3339())
        .unwrap_or_default();
    let mut summary = String::new();
    writeln!(
        summary,
        "# R parity summary (crates/parrotfish-core/tests/parity.rs), written {now}"
    )
    .unwrap();
    for line in provenance.lines() {
        writeln!(summary, "# R reference: {line}").unwrap();
    }
    writeln!(
        summary,
        "# CLOSE: |rust - r| <= {CLOSE_REL:e} |r| + {CLOSE_ABS:e}\n"
    )
    .unwrap();
    writeln!(
        summary,
        "lfqRestructure: {}/{} reference cases match R, {} failing",
        cases.len() - failures.len(),
        cases.len(),
        failures.len()
    )
    .unwrap();
    for line in &lines {
        writeln!(summary, "{line}").unwrap();
    }
    print!("{summary}");
    fs::write(repo_root().join(".parity-summary.txt"), &summary).unwrap();

    assert!(
        failures.is_empty(),
        "cases differing from R: {failures:?}\n{summary}"
    );
}

#[test]
fn reference_outputs_come_from_the_pinned_commit() {
    let pinned = fs::read_to_string(reference_dir().join("TROPFISHR_COMMIT")).unwrap();
    let provenance = fs::read_to_string(reference_dir().join("output/provenance.txt")).unwrap();
    assert!(
        provenance.contains(&format!("at commit {}", pinned.trim())),
        "reference/output was made with another TropFishR commit; rerun reference/run_r_reference.sh\n{provenance}"
    );
}

#[test]
fn every_reference_output_has_a_case() {
    let names: Vec<String> = cases().into_iter().map(|c| c.name).collect();
    for entry in fs::read_dir(reference_dir().join("output/restructure")).unwrap() {
        let name = entry.unwrap().file_name().into_string().unwrap();
        assert!(
            names.contains(&name),
            "reference/output/restructure/{name} is not in cases.csv; delete it"
        );
    }
}
