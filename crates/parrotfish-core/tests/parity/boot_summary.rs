//! `bootSummary`: the `bootsummary` family (`reference/cases/bootsummary.csv`, TropFishR's
//! internal `bootSummary` on given estimates) and the summaries of the `elefan_ga_boot` cases.
//!
//! - `EXACT`, bit for bit: the rounded `Rn_max`; `maxDen` and `multiCI` of the parameters and
//!   of `agemax` (values of a resample: which resample has the highest density, and which are
//!   in the confidence region); the unwrapped `t_anchor` and `ts`; R's warning, word for word.
//! - `CLOSE`: `median` and `CI`, and `phiL` of `maxDen` and `multiCI`.
//! - `KDE`: the density at each resample (`|rust - r| <= 1e-9 |r|`) and the bandwidth matrix
//!   (`|rust - r| <= 1e-9 sqrt(H_ii H_jj)` for `H_ij`); TECHNICAL.md, "Kernel density".

use std::fs;
use std::path::Path;

use parrotfish_core::elefan::unwrap_circular;
use parrotfish_core::elefan::{BootSummary, BootSummaryOptions, GrowthParams, boot_summary};

use crate::{Case, Checked, CloseCount, compare_error, parse_r_number, r_conditions, read_column};

/// The `KDE` tier: the densities relative to R's, the bandwidth matrix relative to its
/// diagonal (`sqrt(H_ii H_jj)` for `H_ij`).
pub(crate) const KDE_REL: f64 = 1e-9;

/// How a summary compared.
#[derive(Default)]
pub(crate) struct SummaryCount {
    /// `EXACT` values (all identical, or a problem).
    pub exact: usize,
    /// `CLOSE` values.
    pub close: CloseCount,
    /// `KDE` values: how many, how many identical, the largest relative difference.
    pub kde: usize,
    pub kde_identical: usize,
    pub kde_max_rel: f64,
}

impl SummaryCount {
    pub(crate) fn identical(&self) -> usize {
        self.exact + self.close.identical + self.kde_identical
    }

    pub(crate) fn values(&self) -> usize {
        self.exact + self.close.values + self.kde
    }

    pub(crate) fn line(&self) -> String {
        let kde = if self.kde > 0 {
            format!(
                "; H and density {}/{} identical (max rel diff {:.1e})",
                self.kde_identical, self.kde, self.kde_max_rel
            )
        } else {
            "; no density".to_owned()
        };
        format!(
            "summary: maxDen and multiCI identical; median, CI and phiL {}/{} identical (max |diff| {:.1e}){kde}",
            self.close.identical, self.close.values, self.close.max_abs
        )
    }

    fn exact(&mut self, what: &str, rust: f64, r: f64, problems: &mut Vec<String>) {
        self.exact += 1;
        if !(rust.to_bits() == r.to_bits() || rust == r || (rust.is_nan() && r.is_nan())) {
            problems.push(format!("{what}: {rust:e} vs R {r:e}"));
        }
    }

    /// A `KDE` value, its difference relative to `scale` (`|r|` for a density,
    /// `sqrt(H_ii H_jj)` for the entry `H_ij` of the bandwidth matrix).
    fn kde(&mut self, what: &str, rust: f64, r: f64, scale: f64, problems: &mut Vec<String>) {
        self.kde += 1;
        if rust == r {
            self.kde_identical += 1;
            return;
        }
        let rel = (rust - r).abs() / scale;
        self.kde_max_rel = self.kde_max_rel.max(rel);
        if rel.is_nan() || rel > KDE_REL {
            problems.push(format!("{what}: {rust:e} vs R {r:e} (rel {rel:.1e})"));
        }
    }
}

/// Compares Rust's summary with R's `boot.csv` (`what,name,value`), its warning with R's
/// `warnings.txt`, and, when R wrote it, the kernel density with `kde.csv`.
pub(crate) fn compare_summary(
    rust: &BootSummary,
    dir: &Path,
    with_kde: bool,
    count: &mut SummaryCount,
    problems: &mut Vec<String>,
) -> Result<(), String> {
    let rows = read_column(&dir.join("boot.csv"))?;
    let mut rn = 0;
    let mut seen = 0;
    for line in &rows {
        let cells: Vec<&str> = line.split(',').collect();
        let [what, name, value] = cells[..] else {
            return Err(format!("boot.csv: '{line}'"));
        };
        let r = parse_r_number(value)?;
        if what == "Rn_max" {
            let i: usize = name.parse().map_err(|_| format!("boot.csv: '{line}'"))?;
            if i != rn + 1 || i > rust.rn_max.len() {
                return Err(format!("boot.csv: Rn_max {i}"));
            }
            count.exact(&format!("Rn_max {i}"), rust.rn_max[i - 1], r, problems);
            rn = i;
            continue;
        }
        let Some(j) = rust.names.iter().position(|&n| n == name) else {
            problems.push(format!(
                "boot.csv: R has {what} {name}, Rust names {:?}",
                rust.names
            ));
            continue;
        };
        seen += 1;
        let label = format!("{what} {name}");
        let close = name == "phiL";
        match what {
            "maxDen" if !close => count.exact(&label, rust.max_den[j], r, problems),
            "maxDen" => count.close.check(&label, rust.max_den[j], r, problems),
            "median" => count.close.check(&label, rust.median[j], r, problems),
            "CI_lo" => count.close.check(&label, rust.ci_lo[j], r, problems),
            "CI_up" => count.close.check(&label, rust.ci_up[j], r, problems),
            "multiCI_lo" if !close => count.exact(&label, rust.multi_ci_lo[j], r, problems),
            "multiCI_up" if !close => count.exact(&label, rust.multi_ci_up[j], r, problems),
            "multiCI_lo" => count.close.check(&label, rust.multi_ci_lo[j], r, problems),
            "multiCI_up" => count.close.check(&label, rust.multi_ci_up[j], r, problems),
            other => return Err(format!("boot.csv: unknown {other}")),
        }
    }
    if rn != rust.rn_max.len() || seen != 6 * rust.names.len() {
        problems.push(format!(
            "boot.csv has {rn} scores and {seen} values, Rust {} and {}",
            rust.rn_max.len(),
            6 * rust.names.len()
        ));
    }

    // R's warning, word for word (warnings.txt can hold others before it)
    let r_warnings = fs::read_to_string(dir.join("warnings.txt")).unwrap_or_default();
    let r_summary_warning = r_warnings
        .lines()
        .find(|l| l.starts_with("The bootstrap results cannot be summarised"));
    match (&rust.warning, r_summary_warning) {
        (None, None) => {}
        (Some(w), Some(r)) if w == r => count.exact += 1,
        (w, r) => problems.push(format!("warning: Rust {w:?}, R {r:?}")),
    }

    // kde.csv: the bandwidth matrix and the densities
    let kde_path = dir.join("kde.csv");
    if !with_kde {
        return Ok(());
    }
    match (&rust.density, kde_path.exists()) {
        (None, false) => {}
        (Some(density), true) => {
            let mut r_h = Vec::new();
            let mut r_estimate = Vec::new();
            for line in read_column(&kde_path)? {
                let cells: Vec<&str> = line.split(',').collect();
                let [what, index, value] = cells[..] else {
                    return Err(format!("kde.csv: '{line}'"));
                };
                let i: usize = index.parse().map_err(|_| format!("kde.csv: '{line}'"))?;
                let values = match what {
                    "H" => &mut r_h,
                    "estimate" => &mut r_estimate,
                    _ => return Err(format!("kde.csv: '{line}'")),
                };
                if i != values.len() + 1 {
                    return Err(format!("kde.csv: '{line}'"));
                }
                values.push(parse_r_number(value)?);
            }
            if r_h.len() != density.h.len() || r_estimate.len() != density.estimate.len() {
                problems.push(format!(
                    "kde.csv: {} H entries and {} densities, Rust {} and {}",
                    r_h.len(),
                    r_estimate.len(),
                    density.h.len(),
                    density.estimate.len()
                ));
                return Ok(());
            }
            // H by column: H_ij relative to sqrt(H_ii H_jj), so that a small covariance is
            // judged on the scale of its variances
            let d = (1..=r_h.len()).find(|d| d * d == r_h.len()).unwrap_or(0);
            for (k, (&rust_value, &r)) in density.h.iter().zip(&r_h).enumerate() {
                let (i, j) = (k % d, k / d);
                let scale = (r_h[i * d + i] * r_h[j * d + j]).abs().sqrt();
                count.kde(&format!("H {}", k + 1), rust_value, r, scale, problems);
            }
            for (k, (&rust_value, &r)) in density.estimate.iter().zip(&r_estimate).enumerate() {
                count.kde(
                    &format!("estimate {}", k + 1),
                    rust_value,
                    r,
                    r.abs(),
                    problems,
                );
            }
        }
        (Some(_), false) => problems.push("Rust estimated the density, R did not".into()),
        (None, true) => problems.push("R estimated the density, Rust did not".into()),
    }
    Ok(())
}

pub(crate) fn check_bootsummary(_case: &Case, dir: &Path) -> Result<Checked, String> {
    // input.csv: Linf, K, t_anchor, (C, ts,) phiL, agemax, seed, Rn_max
    let text = fs::read_to_string(dir.join("input.csv")).map_err(|e| e.to_string())?;
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().ok_or("input.csv: empty")?.split(',').collect();
    let seasonalised = header.contains(&"C");
    let col = |name: &str| header.iter().position(|&h| h == name);
    let mut pars = Vec::new();
    let mut rn_max = Vec::new();
    for line in lines {
        let v: Vec<f64> = line
            .split(',')
            .map(parse_r_number)
            .collect::<Result<_, _>>()?;
        let get = |name: &str| col(name).map_or(0.0, |i| v[i]);
        pars.push(GrowthParams {
            linf: get("Linf"),
            k: get("K"),
            t_anchor: get("t_anchor"),
            c: get("C"),
            ts: get("ts"),
        });
        rn_max.push(v[header.len() - 1]);
    }
    let mut options = BootSummaryOptions::default();
    for line in read_column(&dir.join("args.csv"))? {
        let (name, value) = line.split_once(',').ok_or("args.csv")?;
        match name {
            "CI" => options.ci = parse_r_number(value)?,
            "agemax" => options.agemax = Some(parse_r_number(value)?),
            other => return Err(format!("args.csv: unknown {other}")),
        }
    }
    let result = boot_summary(&pars, &rn_max, seasonalised, &options);
    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error);
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;
    let mut problems = Vec::new();
    let mut count = SummaryCount::default();
    compare_summary(&rust, dir, true, &mut count, &mut problems)?;

    // unwrapped.csv: the estimates the density is of, t_anchor and ts unwrapped
    let unwrapped = read_column(&dir.join("unwrapped.csv"))?;
    for name in ["t_anchor", "ts"] {
        let Some(i) = col(name) else { continue };
        let values: Vec<f64> = pars
            .iter()
            .map(|p| if name == "t_anchor" { p.t_anchor } else { p.ts })
            .collect();
        let rust_u = unwrap_circular(&values);
        for (row, line) in unwrapped.iter().enumerate() {
            let r = parse_r_number(line.split(',').nth(i).ok_or("unwrapped.csv")?)?;
            count.exact(
                &format!("unwrapped {name} {}", row + 1),
                rust_u[row],
                r,
                &mut problems,
            );
        }
    }

    let line = format!("{} resamples; {}{warnings}", pars.len(), count.line());
    if problems.is_empty() {
        Ok(Checked {
            line,
            identical: count.identical(),
            values: count.values(),
        })
    } else {
        problems.truncate(10);
        Err(problems.join("; "))
    }
}
