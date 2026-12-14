//! What the wide and the long CSV readers ([`crate::wide`], [`crate::long`]) share: the
//! csv reader's settings, and the file's line for an error.
//!
//! The csv crate's [`csv::Position::line`] is not the file's line of a record: a record's
//! position is where the reader stood before it skipped the blank lines ahead of the record,
//! and the `\n` of the previous record's `\r\n` (the reader stops at its `\r`). So the file is
//! read whole, and the line is counted from the record's first byte: one more than the line
//! ends (`\r\n`, `\n` or a lone `\r`, as the csv crate takes them) before it.

use std::io::Read;

use crate::error::{Error, Result};

/// A CSV file read into memory, so that an error can name the file's line.
pub(crate) struct CsvFile {
    bytes: Vec<u8>,
}

impl CsvFile {
    /// Reads the whole file.
    pub(crate) fn read(mut reader: impl Read) -> Result<Self> {
        let mut bytes = Vec::new();
        reader.read_to_end(&mut bytes).map_err(|err| Error::Csv {
            line: 0,
            message: err.to_string(),
        })?;
        Ok(Self { bytes })
    }

    /// A csv reader of the file: a header, cells trimmed of white space.
    pub(crate) fn reader(&self) -> csv::Reader<&[u8]> {
        csv::ReaderBuilder::new()
            .has_headers(true)
            .trim(csv::Trim::All)
            .from_reader(self.bytes.as_slice())
    }

    /// The file's line (1-based) of the record at `pos`, its first line if a quoted cell
    /// spans lines; 0 without a position.
    pub(crate) fn line(&self, pos: Option<&csv::Position>) -> u64 {
        let Some(pos) = pos else { return 0 };
        let bytes = self.bytes.as_slice();
        let mut start = usize::try_from(pos.byte()).map_or(bytes.len(), |b| b.min(bytes.len()));
        if start == 0 && bytes.starts_with(b"\xef\xbb\xbf") {
            start = 3; // the byte-order mark, which the csv crate skips
        }
        while bytes.get(start).is_some_and(|&b| b == b'\r' || b == b'\n') {
            start += 1;
        }
        let before = &bytes[..start];
        let line_ends = before
            .iter()
            .enumerate()
            .filter(|&(i, &b)| b == b'\n' || (b == b'\r' && before.get(i + 1) != Some(&b'\n')))
            .count();
        1 + line_ends as u64
    }

    /// An error of the csv crate, at the file's line.
    pub(crate) fn error(&self, err: &csv::Error) -> Error {
        let line = self.line(err.position());
        let message = match err.kind() {
            csv::ErrorKind::UnequalLengths {
                expected_len, len, ..
            } => format!("{len} cells, but the header has {expected_len}"),
            _ => err.to_string(),
        };
        Error::Csv { line, message }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The file's line of each record, the header's first.
    fn lines(text: &str) -> Vec<u64> {
        let file = CsvFile::read(text.as_bytes()).unwrap();
        let mut rdr = csv::ReaderBuilder::new()
            .has_headers(false)
            .flexible(true)
            .from_reader(file.bytes.as_slice());
        rdr.records()
            .map(|r| file.line(r.unwrap().position()))
            .collect()
    }

    #[test]
    fn counts_the_files_lines() {
        assert_eq!(lines("a\nb\nc\n"), [1, 2, 3]);
        assert_eq!(lines("a\r\nb\r\nc\r\n"), [1, 2, 3]);
        assert_eq!(lines("a\rb\rc"), [1, 2, 3]);
        assert_eq!(lines("a\n\nb\n\n\nc"), [1, 3, 6]);
        assert_eq!(lines("a\r\n\r\nb\r\n\r\n\r\nc\r\n"), [1, 3, 6]);
        assert_eq!(lines("\n\r\na\nb"), [3, 4]);
        assert_eq!(lines("\u{feff}\na\nb"), [2, 3]);
        assert_eq!(lines("a\n\"x\ny\",1\nb\n"), [1, 2, 4]);
        assert_eq!(lines("a\r\n\"x\r\ny\",1\r\nb\r\n"), [1, 2, 4]);
    }

    #[test]
    fn has_no_line_without_a_position() {
        assert_eq!(CsvFile::read(&b"a\n"[..]).unwrap().line(None), 0);
    }
}
