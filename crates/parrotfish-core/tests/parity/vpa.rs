//! The `vpa` family: `VPA(param, ...)` for age and length-frequency data, with and without
//! `landings`, without `boot` (`reference/cases/vpa.csv`).
//!
//! `EXACT`: R's warnings and printed messages, in order, its errors, and the raising table's
//! groups. `CLOSE`: every output (`classes.num`, `catch.cohort`, `catch_numbers`, `FM_calc`,
//! `Z`, `survivors_L1`, `survivors_L2`, `annualMeanNr`, `natLoss`, `meanBodyWeight`,
//! `meanBiomassTon`, `yieldTon`) and the raising table's numbers.

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

use ndarray::Array2;
use parrotfish_core::Error;
use parrotfish_core::mortality::{AgeClasses, Catch};
use parrotfish_core::vpa::{
    Algorithm, AnalysisType, LwUnit, RaiseBy, Vpa, VpaLandings, VpaOptions, VpaParams, vpa_age,
    vpa_length,
};

use crate::lfqraise::{compare_raising, raise_error_message, read_dates, read_per_group};
use crate::{Case, Checked, CloseCount, parse_r_number, r_index, read_name_values, read_numbers};

/// The classes of a case: mid-lengths, numeric ages or age labels.
enum Classes {
    MidLengths(Vec<f64>),
    Ages(Vec<f64>),
    AgeLabels(Vec<String>),
}

/// How R holds the catch (catch.csv's header): a vector, a matrix or a data frame.
#[derive(Clone, Copy, PartialEq)]
pub(crate) enum CatchKind {
    Vector,
    Matrix,
    Frame,
}

fn read_classes(dir: &Path) -> Result<Classes, String> {
    let ages = dir.join("ages.csv");
    if !ages.is_file() {
        return Ok(Classes::MidLengths(read_numbers(
            &dir.join("midlengths.csv"),
        )?));
    }
    let text = fs::read_to_string(&ages).map_err(|e| e.to_string())?;
    let mut lines = text.lines();
    match lines.next() {
        Some("age") => Ok(Classes::Ages(read_numbers(&ages)?)),
        Some("label") => Ok(Classes::AgeLabels(lines.map(str::to_owned).collect())),
        other => Err(format!("ages.csv: header {other:?}")),
    }
}

pub(crate) fn read_catch(dir: &Path) -> Result<(Array2<f64>, CatchKind), String> {
    read_catch_at(&dir.join("catch.csv"))
}

/// A catch file R wrote (`write_catch`): a header of catch (a vector), catch1, ... (a matrix)
/// or frame1, ... (a data frame), then a row per class.
pub(crate) fn read_catch_at(path: &Path) -> Result<(Array2<f64>, CatchKind), String> {
    let text = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut lines = text.lines();
    let header = lines.next().ok_or("catch.csv: empty")?;
    let ncol = header.split(',').count();
    let values = lines
        .flat_map(|line| line.split(','))
        .map(parse_r_number)
        .collect::<Result<Vec<f64>, _>>()?;
    let catch = Array2::from_shape_vec((values.len() / ncol, ncol), values)
        .map_err(|e| format!("catch.csv: {e}"))?;
    let kind = if header == "catch" {
        CatchKind::Vector
    } else if header.starts_with("frame") {
        CatchKind::Frame
    } else {
        CatchKind::Matrix
    };
    Ok((catch, kind))
}

fn read_params(dir: &Path) -> Result<VpaParams, String> {
    let mut params = VpaParams::default();
    for (name, value) in read_name_values(&dir.join("param.csv"))? {
        let v = parse_r_number(&value)?;
        match name.as_str() {
            "M" => params.m.push(v),
            "a" => params.a = Some(v),
            "b" => params.b = Some(v),
            "Linf" => params.linf = Some(v),
            "K" => params.k = Some(v),
            other => return Err(format!("param.csv: unknown parameter {other}")),
        }
    }
    Ok(params)
}

fn read_options(dir: &Path) -> Result<VpaOptions, String> {
    let mut options = VpaOptions::default();
    let number = |v: &str| -> Result<Option<f64>, String> {
        let x = parse_r_number(v)?;
        Ok((!x.is_nan()).then_some(x))
    };
    for (name, value) in read_name_values(&dir.join("options.csv"))? {
        match name.as_str() {
            "catch_columns" if value == "NA" => options.catch_columns = None,
            "catch_columns" => {
                options.catch_columns = Some(
                    value
                        .split(' ')
                        .map(r_index)
                        .collect::<Result<Vec<usize>, _>>()?,
                );
            }
            "catch_unit" if value == "NA" => options.catch_unit = None,
            "catch_unit" => options.catch_unit = Some(value),
            "catch_corFac" => options.catch_cor_fac = number(&value)?,
            "terminalF" => options.terminal_f = number(&value)?,
            "terminalE" => options.terminal_e = number(&value)?,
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
            "plus_group" => options.plus_group = value == "TRUE",
            "LW_unit" => {
                options.lw_unit = match value.as_str() {
                    "kg" => LwUnit::Kg,
                    "g" => LwUnit::G,
                    other => return Err(format!("LW_unit {other}")),
                };
            }
            other => return Err(format!("options.csv: unknown argument {other}")),
        }
    }
    Ok(options)
}

/// `landings`, `sampleWeight`, `raiseBy` and the dates, when the case has landings.
fn read_landings(dir: &Path) -> Result<Option<VpaLandings>, String> {
    let path = dir.join("landings.csv");
    if !path.is_file() {
        return Ok(None);
    }
    let mut landings = VpaLandings {
        landings: read_per_group(&path)?,
        dates: read_dates(dir)?,
        ..VpaLandings::default()
    };
    let weight = dir.join("sampleweight.csv");
    if weight.is_file() {
        landings.sample_weight = Some(read_per_group(&weight)?);
    }
    for (name, value) in read_name_values(&dir.join("raise.csv"))? {
        match name.as_str() {
            "raiseBy" => landings.raise_by = value.parse::<RaiseBy>().map_err(|e| e.to_string())?,
            other => return Err(format!("raise.csv: unknown argument {other}")),
        }
    }
    Ok(Some(landings))
}

/// R's `stop()` message for the error Rust returned.
fn same_error(rust: &Error, r: &str, kind: CatchKind) -> bool {
    let expected: String = match rust {
        Error::VpaNoTerminal => "Please provide either the terminal exploitation rate (terminalE) or the terminal fishing mortality rate (terminalF)!".into(),
        Error::VpaTerminalFNotPositive => "'terminalF' has to be > 0.".into(),
        Error::VpaTerminalEOutOfRange => "'terminalE' has to be > 0 and < 1.".into(),
        Error::VpaTerminalNotFinite { name } => format!("'{name}' has to be a finite number."),
        Error::CatchColumnsWithVector => "incorrect number of dimensions".into(),
        Error::InvalidCatchColumn { .. } => match kind {
            CatchKind::Frame => "undefined columns selected".into(),
            _ => "subscript out of bounds".into(),
        },
        Error::VpaMissingLengthWeight => "VPA requires information about the length-weight relationship. Please provide 'a' and 'b' estimates in res.".into(),
        Error::VpaMissingM => "Please provide a natural mortality estimate 'M' in res.".into(),
        Error::CatchLengthMismatch { .. } => match kind {
            CatchKind::Vector if r.starts_with("Midlengths") => "Midlengths and catch do not have the same length!".into(),
            _ => "Age/length classes and catch do not have the same length!".into(),
        },
        Error::CohortLongerThanAges { .. } => "invalid 'times' argument".into(),
        Error::VpaCatchInWeightForAges => "The age-based VPA/CA is not applicable to catch in weight. Please set the argument 'catch_unit' either to NA, '000, or '000000 for catch in numbers.".into(),
        Error::UnknownCatchUnit { unit, ages: true } => format!("{unit} not known. Please use either NA, '000, or '000000 for catch in numbers."),
        Error::UnknownCatchUnit { unit, ages: false } => format!("{unit} not known. Please use either 'tons' or 'kg' for catch in weight or NA, '000, or '000000 for catch in numbers."),
        Error::VpaCatchMatrixWithoutColumns => "The length-based Cohort analysis is not applicable to length frequency data. Please provide catch as vector or use the argument 'catch_columns'.".into(),
        Error::VpaMissingLinf { plus_group: true } => "replacement has length zero".into(),
        Error::VpaMissingLinf { plus_group: false } => "argument is of length zero".into(),
        Error::VpaNoCatch => "result would be too long a vector".into(),
        Error::VpaOneClass { optimise: true } => "invalid function value in 'optimize'".into(),
        Error::VpaOneClass { optimise: false } => "argument is of length zero".into(),
        Error::VpaMissingCondition => "missing value where TRUE/FALSE needed".into(),
        _ => match raise_error_message(rust) {
            Some(message) => message,
            None => return false,
        },
    };
    expected == r
}

/// The lines of a file R wrote, if it did.
fn lines_of(path: &Path) -> Vec<String> {
    fs::read_to_string(path)
        .map(|t| t.lines().map(str::to_owned).collect())
        .unwrap_or_default()
}

pub(crate) fn check_vpa(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let classes = read_classes(dir)?;
    let (catch, mut kind) = read_catch(dir)?;
    let params = read_params(dir)?;
    let mut options = read_options(dir)?;
    options.landings = read_landings(dir)?;
    let catch_view = match kind {
        CatchKind::Vector => Catch::Vector(catch.as_slice().ok_or("catch.csv: not contiguous")?),
        CatchKind::Matrix => Catch::Matrix(catch.view()),
        CatchKind::Frame => Catch::Frame(catch.view()),
    };
    let result = match &classes {
        Classes::MidLengths(mid_lengths) => vpa_length(mid_lengths, catch_view, &params, &options),
        Classes::Ages(ages) => vpa_age(AgeClasses::Numeric(ages), catch_view, &params, &options),
        Classes::AgeLabels(labels) => {
            let labels: Vec<&str> = labels.iter().map(String::as_str).collect();
            vpa_age(AgeClasses::Labels(&labels), catch_view, &params, &options)
        }
    };

    // lfqRaise's as.matrix() turns a data frame into a matrix
    if options.landings.is_some() && kind == CatchKind::Frame {
        kind = CatchKind::Matrix;
    }
    let r_warnings = lines_of(&dir.join("warnings.txt"));
    let r_messages = lines_of(&dir.join("messages.txt"));
    if let Ok(r_error) = fs::read_to_string(dir.join("error.txt")) {
        let r_error = r_error.trim();
        return match result {
            Err(e) if same_error(&e, r_error, kind) => Ok(Checked::error(format!(
                "both stop: {e}{}",
                if r_warnings.is_empty() {
                    String::new()
                } else {
                    format!(" (R warns {} times first)", r_warnings.len())
                }
            ))),
            Err(e) => Err(format!("R stops with '{r_error}', Rust with '{e}'")),
            Ok(_) => Err(format!("R stops with '{r_error}', Rust does not")),
        };
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;
    compare_vpa(&rust, dir, &r_warnings, &r_messages)
}

fn compare_vpa(
    rust: &Vpa,
    dir: &Path,
    r_warnings: &[String],
    r_messages: &[String],
) -> Result<Checked, String> {
    let mut problems = Vec::new();
    // EXACT: the warnings and the messages, in order
    let warnings: Vec<&str> = rust.warnings.iter().map(|w| w.message()).collect();
    if warnings != r_warnings {
        problems.push(format!("warnings {warnings:?} vs R {r_warnings:?}"));
    }
    let messages: Vec<&str> = rust
        .messages
        .iter()
        .flat_map(|m| m.text().lines())
        .collect();
    if messages != r_messages {
        problems.push(format!("messages {messages:?} vs R {r_messages:?}"));
    }

    let mut r: BTreeMap<String, Vec<f64>> = BTreeMap::new();
    let text = fs::read_to_string(dir.join("results.csv")).map_err(|e| e.to_string())?;
    for line in text.lines().skip(1) {
        let cells: Vec<&str> = line.split(',').collect();
        let [output, _, value] = cells[..] else {
            return Err(format!("results.csv: '{line}'"));
        };
        r.entry(output.to_owned())
            .or_default()
            .push(parse_r_number(value)?);
    }
    let outputs: [(&str, Option<&Vec<f64>>); 12] = [
        ("classes.num", Some(&rust.classes_num)),
        ("catch.cohort", rust.catch_cohort.as_ref()),
        ("catch_numbers", Some(&rust.catch_numbers)),
        ("FM_calc", Some(&rust.fm_calc)),
        ("Z", Some(&rust.z)),
        ("survivors_L1", Some(&rust.survivors_l1)),
        ("survivors_L2", Some(&rust.survivors_l2)),
        ("annualMeanNr", Some(&rust.annual_mean_nr)),
        ("natLoss", Some(&rust.nat_loss)),
        ("meanBodyWeight", rust.mean_body_weight.as_ref()),
        ("meanBiomassTon", rust.mean_biomass_ton.as_ref()),
        ("yieldTon", rust.yield_ton.as_ref()),
    ];
    let mut count = CloseCount::default();
    for (name, values) in outputs {
        match (values, r.remove(name)) {
            (None, None) => {}
            (Some(values), Some(r_values)) => {
                if values.len() == r_values.len() {
                    for (i, (&v, &rv)) in values.iter().zip(&r_values).enumerate() {
                        count.check(&format!("{name}[{}]", i + 1), v, rv, &mut problems);
                    }
                } else {
                    problems.push(format!(
                        "{name}: {} values vs R's {}",
                        values.len(),
                        r_values.len()
                    ));
                }
            }
            (Some(_), None) => problems.push(format!("{name}: R has none")),
            (None, Some(_)) => problems.push(format!("{name}: Rust has none")),
        }
    }
    if let Some(name) = r.keys().next() {
        problems.push(format!("results.csv: unknown output {name}"));
    }
    let raising = dir.join("raising.csv");
    match (&rust.raising, raising.is_file()) {
        (None, false) => {}
        (Some(rust_raising), true) => {
            compare_raising(rust_raising, &raising, &mut count, &mut problems)?;
        }
        (Some(_), false) => problems.push("raising: R has none".into()),
        (None, true) => problems.push("raising: Rust has none".into()),
    }
    let fm: Vec<String> = rust.fm_calc.iter().map(|f| format!("{f:.4}")).collect();
    let conditions = match (r_warnings.len(), r_messages.is_empty()) {
        (0, true) => String::new(),
        (w, true) => format!(" (R warns {w} times, identical)"),
        (0, false) => " (R's message identical)".to_owned(),
        (w, false) => format!(" (R warns {w} times and prints a message, identical)"),
    };
    count.finish(
        &format!("{} classes, FM {}:", rust.classes_num.len(), fm.join(" ")),
        &conditions,
        problems,
    )
}
