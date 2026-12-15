//! The `lfqraise` family: `lfqRaise(lfq, landings, sampleWeight, by, a, b, LW_unit)`
//! (`reference/cases/lfqraise.csv`), and the raising table and landings files the `vpa` cases
//! with landings share.
//!
//! `EXACT`: the raising table's groups and `estimated`, and R's errors. `CLOSE`: the raised
//! catch and the raising table's landings, sample weights and factors.

use std::fs;
use std::path::Path;

use chrono::NaiveDate;
use parrotfish_core::Error;
use parrotfish_core::mortality::Catch;
use parrotfish_core::vpa::{
    LwUnit, PerGroup, RaiseBy, RaiseOptions, RaisedCatch, Raising, lfq_raise,
};

use crate::vpa::{CatchKind, read_catch, read_catch_at};
use crate::{
    Case, Checked, CloseCount, parse_r_number, read_column, read_name_values, read_numbers,
};

/// landings.csv or sampleweight.csv: a column `value`, or `name,value` for a named vector.
pub(crate) fn read_per_group(path: &Path) -> Result<PerGroup, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    match text.lines().next() {
        Some("value") => Ok(PerGroup::new(read_numbers(path)?)),
        Some("name,value") => {
            let pairs = read_name_values(path)?
                .into_iter()
                .map(|(n, v)| parse_r_number(&v).map(|v| (n, v)))
                .collect::<Result<Vec<_>, _>>()?;
            Ok(PerGroup::named(pairs))
        }
        other => Err(format!("{}: header {other:?}", path.display())),
    }
}

/// dates.csv, if R wrote one (the data has dates).
pub(crate) fn read_dates(dir: &Path) -> Result<Option<Vec<NaiveDate>>, String> {
    let path = dir.join("dates.csv");
    if !path.is_file() {
        return Ok(None);
    }
    read_column(&path)?
        .iter()
        .map(|d| NaiveDate::parse_from_str(d, "%Y-%m-%d").map_err(|e| format!("'{d}': {e}")))
        .collect::<Result<Vec<_>, _>>()
        .map(Some)
}

/// R's `stop()` message for an error of `lfqRaise` (or VPA's landings), if it is one.
pub(crate) fn raise_error_message(rust: &Error) -> Option<String> {
    Some(match rust {
        Error::RaiseRowsMismatch { .. } => {
            "The number of rows of the catch matrix does not match the number of length classes."
                .into()
        }
        Error::RaiseByYearWithoutDates => {
            "by = 'year' requires the dates of the samples (lfq$dates).".into()
        }
        Error::RaiseWrongLength {
            name,
            by,
            groups,
            len,
        } => format!("'{name}' has to have one value per {by} ({groups}), but has {len}."),
        Error::RaiseNamesNotYears { name, years } => format!(
            "The names of '{name}' do not match the years of the lfq data ({}).",
            years.join(", ")
        ),
        Error::RaiseNotFinite { name } => format!("'{name}' has to be finite and >= 0."),
        Error::RaiseMissingLengthWeight => "Please provide the sample weight (sampleWeight) or the parameters of the length-weight relationship (a and b).".into(),
        Error::RaiseNoFish { groups } => format!(
            "The following samples have no fish (or weight) but positive landings and cannot be raised: {}.",
            groups.join(", ")
        ),
        Error::VpaLandingsForAges => {
            "'landings' is only available for the length-based VPA/CA.".into()
        }
        Error::VpaLandingsWithCatchUnit => "With 'landings', the catch is raised to numbers of fish: please leave catch_unit = NA.".into(),
        _ => return None,
    })
}

/// Compares the raising table with R's raising.csv: the groups (and the first column's name)
/// and `estimated` `EXACT`, the numbers `CLOSE`.
pub(crate) fn compare_raising(
    rust: &Raising,
    path: &Path,
    count: &mut CloseCount,
    problems: &mut Vec<String>,
) -> Result<(), String> {
    let text = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut lines = text.lines();
    let header = lines.next().ok_or("raising.csv: empty")?;
    let expected = format!("{},landings,sampleWeight,estimated,factor", rust.by);
    if header != expected {
        problems.push(format!("raising.csv: header '{header}', Rust '{expected}'"));
    }
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split(',').collect()).collect();
    if rows.len() != rust.group.len() {
        problems.push(format!(
            "raising: {} rows vs R's {}",
            rust.group.len(),
            rows.len()
        ));
        return Ok(());
    }
    for (i, row) in rows.iter().enumerate() {
        let [group, landings, weight, estimated, factor] = row[..] else {
            return Err(format!("raising.csv: row {row:?}"));
        };
        if rust.group[i] != group {
            problems.push(format!(
                "raising group[{}]: {} vs R {group}",
                i + 1,
                rust.group[i]
            ));
        }
        let r_estimated = estimated == "TRUE";
        if rust.estimated != r_estimated {
            problems.push(format!(
                "raising estimated[{}]: {} vs R {estimated}",
                i + 1,
                rust.estimated
            ));
        }
        let what = |name: &str| format!("raising {name}[{}]", i + 1);
        count.check(
            &what("landings"),
            rust.landings[i],
            parse_r_number(landings)?,
            problems,
        );
        count.check(
            &what("sampleWeight"),
            rust.sample_weight[i],
            parse_r_number(weight)?,
            problems,
        );
        count.check(
            &what("factor"),
            rust.factor[i],
            parse_r_number(factor)?,
            problems,
        );
    }
    Ok(())
}

pub(crate) fn check_lfqraise(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let mid_lengths = read_numbers(&dir.join("midlengths.csv"))?;
    let dates = read_dates(dir)?;
    let (catch, kind) = read_catch(dir)?;
    let mut options = RaiseOptions {
        landings: read_per_group(&dir.join("landings.csv"))?,
        ..RaiseOptions::default()
    };
    let weight = dir.join("sampleweight.csv");
    if weight.is_file() {
        options.sample_weight = Some(read_per_group(&weight)?);
    }
    for (name, value) in read_name_values(&dir.join("lw.csv"))? {
        let v = parse_r_number(&value)?;
        match name.as_str() {
            "a" => options.a = Some(v),
            "b" => options.b = Some(v),
            other => return Err(format!("lw.csv: unknown parameter {other}")),
        }
    }
    for (name, value) in read_name_values(&dir.join("options.csv"))? {
        match name.as_str() {
            "by" => options.by = value.parse::<RaiseBy>().map_err(|e| e.to_string())?,
            "LW_unit" => options.lw_unit = value.parse::<LwUnit>().map_err(|e| e.to_string())?,
            other => return Err(format!("options.csv: unknown argument {other}")),
        }
    }
    let catch_view = match kind {
        CatchKind::Vector => Catch::Vector(catch.as_slice().ok_or("catch.csv: not contiguous")?),
        CatchKind::Matrix => Catch::Matrix(catch.view()),
        CatchKind::Frame => Catch::Frame(catch.view()),
    };
    let result = lfq_raise(&mid_lengths, dates.as_deref(), catch_view, &options);

    if let Ok(r_error) = fs::read_to_string(dir.join("error.txt")) {
        let r_error = r_error.trim();
        return match result {
            Err(e) if raise_error_message(&e).as_deref() == Some(r_error) => {
                Ok(Checked::error(format!("both stop: {e}")))
            }
            Err(e) => Err(format!("R stops with '{r_error}', Rust with '{e}'")),
            Ok(_) => Err(format!("R stops with '{r_error}', Rust does not")),
        };
    }
    let rust = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;

    let mut problems = Vec::new();
    let mut count = CloseCount::default();
    // EXACT: a vector stays a vector, a matrix or data frame becomes a matrix
    let (r_raised, r_kind) = read_catch_at(&dir.join("raised.csv"))?;
    let values: Vec<f64> = match (&rust.catch, r_kind) {
        (RaisedCatch::Vector(v), CatchKind::Vector) => v.clone(),
        (RaisedCatch::Matrix(m), CatchKind::Matrix) if m.dim() == r_raised.dim() => {
            m.iter().copied().collect()
        }
        (RaisedCatch::Matrix(m), CatchKind::Matrix) => {
            return Err(format!("raised: {:?} vs R's {:?}", m.dim(), r_raised.dim()));
        }
        _ => return Err("raised: a vector in one, a matrix in the other".into()),
    };
    if values.len() != r_raised.len() {
        return Err(format!(
            "raised: {} values vs R's {}",
            values.len(),
            r_raised.len()
        ));
    }
    for (i, (&v, &rv)) in values.iter().zip(r_raised.iter()).enumerate() {
        count.check(&format!("catch[{}]", i + 1), v, rv, &mut problems);
    }
    compare_raising(
        &rust.raising,
        &dir.join("raising.csv"),
        &mut count,
        &mut problems,
    )?;
    let factors: Vec<String> = rust
        .raising
        .factor
        .iter()
        .map(|f| format!("{f:.6}"))
        .collect();
    count.finish(
        &format!(
            "by {}, {} groups, factor {}:",
            rust.raising.by,
            rust.raising.group.len(),
            factors.join(" ")
        ),
        "",
        problems,
    )
}
