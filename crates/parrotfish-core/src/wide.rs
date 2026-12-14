//! The wide CSV layout of length-frequency data.
//!
//! ```text
//! length,2024-01-15,2024-02-15
//! 10.5,0,3
//! 11.5,2,NA
//! ```
//!
//! A header of a label (any text) and the sampling dates (`YYYY-MM-DD`), then one row per
//! length class: its mid-length and one value per date. Empty cells, `NA` and `NaN` are
//! missing values (NaN). The R reference outputs use the same layout (`reference/README.md`).

use std::io::Read;

use chrono::NaiveDate;
use ndarray::Array2;

use crate::csvfile::CsvFile;
use crate::error::{Error, Result};

/// A table in the wide layout, before any check of its values.
#[derive(Debug, Clone, PartialEq)]
pub struct WideTable {
    /// The first column: mid-lengths of the length classes.
    pub mid_lengths: Vec<f64>,
    /// The header after the label: one date per column.
    pub dates: Vec<NaiveDate>,
    /// The values, one row per length class and one column per date; NaN where missing.
    pub values: Array2<f64>,
}

/// Reads a table in the wide layout. Checks its structure (the header's dates, one value
/// per date in every row, numbers that parse) but not its values.
pub fn read_wide_csv(reader: impl Read) -> Result<WideTable> {
    let file = CsvFile::read(reader)?;
    let mut rdr = file.reader();

    let header = rdr.headers().map_err(|e| file.error(&e))?.clone();
    let header_line = file.line(header.position());
    if header.len() < 2 {
        return Err(Error::Csv {
            line: header_line,
            message: "the header needs a label for the length column and at least one date".into(),
        });
    }
    let dates = header
        .iter()
        .skip(1)
        .map(|cell| {
            NaiveDate::parse_from_str(cell, "%Y-%m-%d").map_err(|_| Error::Csv {
                line: header_line,
                message: format!("'{cell}' is not a date in the form YYYY-MM-DD"),
            })
        })
        .collect::<Result<Vec<_>>>()?;

    let mut mid_lengths = Vec::new();
    let mut values = Vec::new();
    for record in rdr.records() {
        let record = record.map_err(|e| file.error(&e))?;
        let line = file.line(record.position());
        let mut cells = record.iter();
        let mid = cells.next().unwrap_or_default();
        match parse_cell(mid) {
            Some(m) if !m.is_nan() => mid_lengths.push(m),
            _ => {
                return Err(Error::Csv {
                    line,
                    message: format!("'{mid}' is not a mid-length"),
                });
            }
        }
        for cell in cells {
            values.push(parse_cell(cell).ok_or_else(|| Error::Csv {
                line,
                message: format!("'{cell}' is not a number"),
            })?);
        }
    }

    let values = Array2::from_shape_vec((mid_lengths.len(), dates.len()), values)
        .expect("the csv reader checks every row has as many cells as the header");
    Ok(WideTable {
        mid_lengths,
        dates,
        values,
    })
}

/// A number, or NaN for a missing value; `None` if the cell is neither.
fn parse_cell(cell: &str) -> Option<f64> {
    match cell {
        "" | "NA" | "NaN" => Some(f64::NAN),
        _ => cell.parse().ok(),
    }
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant: these check bit-for-bit results
mod tests {
    use super::*;

    #[test]
    fn reads_the_wide_layout() {
        let t = read_wide_csv(
            "length,2024-01-15,2024-02-15\n10.5,0,3\n11.5, 2 ,NA\n12.5,,NaN\n".as_bytes(),
        )
        .unwrap();
        assert_eq!(t.mid_lengths, [10.5, 11.5, 12.5]);
        assert_eq!(
            t.dates,
            [
                NaiveDate::from_ymd_opt(2024, 1, 15).unwrap(),
                NaiveDate::from_ymd_opt(2024, 2, 15).unwrap()
            ]
        );
        assert_eq!(t.values.dim(), (3, 2));
        assert_eq!(t.values[[1, 0]], 2.0);
        assert!(t.values[[1, 1]].is_nan());
        assert!(t.values[[2, 0]].is_nan());
        assert!(t.values[[2, 1]].is_nan());
    }

    #[test]
    fn accepts_a_byte_order_mark_and_crlf() {
        let t = read_wide_csv("\u{feff}length,2024-01-15\r\n10.5,1\r\n".as_bytes()).unwrap();
        assert_eq!(t.mid_lengths, [10.5]);
        assert_eq!(t.values[[0, 0]], 1.0);
    }

    #[test]
    fn rejects_a_bad_date() {
        let err = read_wide_csv("length,15/01/2024\n10.5,1\n".as_bytes()).unwrap_err();
        assert_eq!(
            err,
            Error::Csv {
                line: 1,
                message: "'15/01/2024' is not a date in the form YYYY-MM-DD".into()
            }
        );
    }

    #[test]
    fn rejects_a_ragged_row() {
        let err = read_wide_csv("length,2024-01-15,2024-02-15\n10.5,1,2\n11.5,1\n".as_bytes())
            .unwrap_err();
        assert_eq!(
            err,
            Error::Csv {
                line: 3,
                message: "2 cells, but the header has 3".into()
            }
        );
    }

    #[test]
    fn rejects_text_and_missing_mid_lengths() {
        let err = read_wide_csv("length,2024-01-15\n10.5,many\n".as_bytes()).unwrap_err();
        assert_eq!(
            err,
            Error::Csv {
                line: 2,
                message: "'many' is not a number".into()
            }
        );
        let err = read_wide_csv("length,2024-01-15\nNA,1\n".as_bytes()).unwrap_err();
        assert_eq!(
            err,
            Error::Csv {
                line: 2,
                message: "'NA' is not a mid-length".into()
            }
        );
    }

    /// The line of an error, of the csv crate's or the reader's own.
    fn error_line(text: &str) -> u64 {
        match read_wide_csv(text.as_bytes()) {
            Err(Error::Csv { line, .. }) => line,
            other => panic!("expected a CSV error, got {other:?}"),
        }
    }

    #[test]
    fn errors_name_the_files_line() {
        // CRLF line ends (#90): the bad cell is on line 3.
        assert_eq!(
            read_wide_csv("length,2024-01-15\r\n10.5,1\r\n11.5,x\r\n".as_bytes()),
            Err(Error::Csv {
                line: 3,
                message: "'x' is not a number".into()
            })
        );
        // A blank line before a ragged row (#90): the row is on line 4.
        assert_eq!(
            read_wide_csv("length,2024-01-15,2024-02-15\n10.5,1,2\n\n11.5,1\n".as_bytes()),
            Err(Error::Csv {
                line: 4,
                message: "2 cells, but the header has 3".into()
            })
        );
        assert_eq!(error_line("length,2024-01-15\n10.5,1\n\n\n11.5,x\n"), 5);
        assert_eq!(error_line("length,2024-01-15\r\n\r\n10.5,1\r\nNA,1\r\n"), 4);
        assert_eq!(
            error_line("length,2024-01-15,2024-02-15\r\n10.5,1,2\r\n\r\n11.5,1\r\n"),
            4
        );
        assert_eq!(error_line("length,2024-01-15\r10.5,1\r11.5,x\r"), 3);
        // A quoted cell spanning lines: the record's first line.
        assert_eq!(error_line("length,2024-01-15\n10.5,1\n11.5,\"x\ny\"\n"), 3);
        assert_eq!(
            error_line("\"length\n(cm)\",2024-01-15\n10.5,1\n11.5,x\n"),
            4
        );
        // The header after blank lines, and after a byte-order mark.
        assert_eq!(error_line("\n\nlength,15/01/2024\n10.5,1\n"), 3);
        assert_eq!(error_line("\u{feff}\r\nlength,2024-01-15\r\n10.5,x\r\n"), 3);
    }

    #[test]
    fn rejects_a_header_without_dates() {
        assert!(matches!(
            read_wide_csv("length\n10.5\n".as_bytes()),
            Err(Error::Csv { line: 1, .. })
        ));
    }
}
