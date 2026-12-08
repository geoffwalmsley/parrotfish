//! The long CSV layout of individual length measurements, the input of
//! [`lfq_create`](crate::lfq::lfq_create).
//!
//! ```text
//! date,length,frequency
//! 2024-01-15,10.5,2
//! 2024-01-15,12,1
//! 2024-02-15,NA,1
//! ```
//!
//! A header naming the columns `date` (`YYYY-MM-DD`), `length` and, optionally, `frequency`,
//! in any order; other columns are ignored. Then one row per measurement. Empty cells, `NA`
//! and `NaN` are missing values: `lfq_create` drops rows with a missing date or length, as
//! TropFishR's `lfqCreate` does. A UTF-8 byte-order mark and CRLF line ends are accepted.

use std::io::Read;

use chrono::NaiveDate;

use crate::error::{Error, Result};
use crate::lfq::Measurements;

/// Reads measurements in the long layout. Checks its structure (the columns, dates and numbers
/// that parse) but not its values.
pub fn read_long_csv(reader: impl Read) -> Result<Measurements> {
    let mut rdr = csv::ReaderBuilder::new()
        .has_headers(true)
        .trim(csv::Trim::All)
        .from_reader(reader);

    let header = rdr.headers().map_err(csv_error)?.clone();
    let column = |name: &str| -> Result<Option<usize>> {
        let mut found = header.iter().enumerate().filter(|&(_, h)| h == name);
        let first = found.next().map(|(i, _)| i);
        if found.next().is_some() {
            return Err(Error::Csv {
                line: 1,
                message: format!("the header has two columns named '{name}'"),
            });
        }
        Ok(first)
    };
    let required = |name: &str| -> Result<usize> {
        column(name)?.ok_or_else(|| Error::Csv {
            line: 1,
            message: format!("the header has no column named '{name}'"),
        })
    };
    let (date_col, length_col) = (required("date")?, required("length")?);
    let frequency_col = column("frequency")?;

    let mut data = Measurements {
        frequencies: frequency_col.map(|_| Vec::new()),
        ..Measurements::default()
    };
    for record in rdr.records() {
        let record = record.map_err(csv_error)?;
        let line = record.position().map_or(0, csv::Position::line);
        let cell = |i: usize| record.get(i).unwrap_or_default();
        let date = match cell(date_col) {
            "" | "NA" => None,
            text => Some(
                NaiveDate::parse_from_str(text, "%Y-%m-%d").map_err(|_| Error::Csv {
                    line,
                    message: format!("'{text}' is not a date in the form YYYY-MM-DD"),
                })?,
            ),
        };
        data.dates.push(date);
        data.lengths.push(parse_number(cell(length_col), line)?);
        if let (Some(col), Some(freqs)) = (frequency_col, data.frequencies.as_mut()) {
            freqs.push(parse_number(cell(col), line)?);
        }
    }
    Ok(data)
}

/// A number, or NaN for a missing value.
fn parse_number(cell: &str, line: u64) -> Result<f64> {
    match cell {
        "" | "NA" | "NaN" => Ok(f64::NAN),
        _ => cell.parse().map_err(|_| Error::Csv {
            line,
            message: format!("'{cell}' is not a number"),
        }),
    }
}

fn csv_error(err: csv::Error) -> Error {
    let line = err.position().map_or(0, csv::Position::line);
    let message = match err.kind() {
        csv::ErrorKind::UnequalLengths {
            expected_len, len, ..
        } => format!("{len} cells, but the header has {expected_len}"),
        _ => err.to_string(),
    };
    Error::Csv { line, message }
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant: these check bit-for-bit results
mod tests {
    use super::*;

    fn date(y: i32, m: u32, d: u32) -> Option<NaiveDate> {
        NaiveDate::from_ymd_opt(y, m, d)
    }

    #[test]
    fn reads_the_long_layout() {
        let m = read_long_csv(
            "\u{feff}date,length,frequency\r\n2024-01-15,10.5,2\r\nNA,12,\r\n,NA,NaN\r\n2024-02-15, 3 ,1\r\n"
                .as_bytes(),
        )
        .unwrap();
        assert_eq!(m.dates, [date(2024, 1, 15), None, None, date(2024, 2, 15)]);
        assert_eq!(m.lengths[0], 10.5);
        assert!(m.lengths[2].is_nan());
        assert_eq!(m.lengths[3], 3.0);
        let f = m.frequencies.unwrap();
        assert_eq!(f[0], 2.0);
        assert!(f[1].is_nan() && f[2].is_nan());
    }

    #[test]
    fn finds_columns_by_name_and_ignores_others() {
        let m = read_long_csv("species,length,date\nsardine,7,2024-03-01\n".as_bytes()).unwrap();
        assert_eq!(m.dates, [date(2024, 3, 1)]);
        assert_eq!(m.lengths, [7.0]);
        assert_eq!(m.frequencies, None);
    }

    #[test]
    fn rejects_bad_headers_and_cells() {
        assert_eq!(
            read_long_csv("date,len\n".as_bytes()),
            Err(Error::Csv {
                line: 1,
                message: "the header has no column named 'length'".into()
            })
        );
        assert!(matches!(
            read_long_csv("date,length,length\n".as_bytes()),
            Err(Error::Csv { line: 1, .. })
        ));
        assert_eq!(
            read_long_csv("date,length\n15.01.2024,3\n".as_bytes()),
            Err(Error::Csv {
                line: 2,
                message: "'15.01.2024' is not a date in the form YYYY-MM-DD".into()
            })
        );
        assert_eq!(
            read_long_csv("date,length\n2024-01-15,3\n2024-01-15,ten\n".as_bytes()),
            Err(Error::Csv {
                line: 3,
                message: "'ten' is not a number".into()
            })
        );
        assert!(matches!(
            read_long_csv("date,length\n2024-01-15\n".as_bytes()),
            Err(Error::Csv { line: 2, .. })
        ));
    }
}
