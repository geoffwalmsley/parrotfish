// A file that can't be read (DESIGN.md, Behaviour, "Errors"; board docs/design/load.html, "File
// can't be read"): the core's message verbatim, one or two sentences of the app's help for the
// common cases, and the lines of the file around the error with the cell marked.

/** What the package threw, as the load page shows it. */
export interface ReadFailure {
  /** The file's name. */
  fileName: string;
  /** The error's kind (`ParrotfishError.kind`), or `null` for an error outside the package. */
  kind: string | null;
  /** The message, verbatim. */
  message: string;
  /** For a CSV error: the line of the file (`ParrotfishError.line`; 0 when unknown). */
  line: number | null;
  /** The file's text, for the excerpt. */
  text: string;
}

/** The value a CSV message quotes (`'15/01/2024' is not a date ...`), if any. */
function quoted(message: string): string | null {
  const match = /^CSV line \d+: '([\s\S]*)' is not /.exec(message);
  return match ? (match[1] as string) : null;
}

/** Cells people use for a missing count that the format does not read. */
const MISSING_MARKERS = new Set([
  "n/a",
  "na",
  "nan",
  "-",
  "--",
  ".",
  "?",
  "null",
  "none",
  "missing",
]);

/**
 * The app's help for a message (DESIGN.md: "one or two sentences of help for the common
 * cases"), or `null` when it has none.
 */
export function helpFor(failure: Pick<ReadFailure, "kind" | "message">): string | null {
  const { kind, message } = failure;
  if (kind === "Csv") {
    const cell = quoted(message);
    if (/is not a date in the form YYYY-MM-DD$/.test(message)) {
      return (
        "The header must hold the sampling dates as YYYY-MM-DD, such as 2024-01-15. " +
        "Spreadsheets often rewrite dates: format the header cells as text, or as yyyy-mm-dd, before saving as CSV."
      );
    }
    if (/is not a mid-length$/.test(message)) {
      return "The first column holds the mid-length of each length class, as a number, such as 10.5.";
    }
    if (/is not a number$/.test(message)) {
      if (cell !== null && MISSING_MARKERS.has(cell.toLowerCase())) {
        return "A missing count must be empty, NA or NaN.";
      }
      return "Counts must be numbers, with a point for decimals (12.5) and no thousands separator. A missing count must be empty, NA or NaN.";
    }
    if (/cells, but the header has \d+$/.test(message)) {
      return "Each row needs its mid-length and one count per date in the header. Look for a missing or extra comma, or a comma used as the decimal mark.";
    }
    if (/the header needs a label for the length column/.test(message)) {
      return "The first line is the header: a label for the length column, then the sampling dates, separated by commas.";
    }
    return null;
  }
  switch (kind) {
    case "EmptyData":
      return "The file needs a header and at least one length class under it.";
    case "InvalidMidLength":
      return "Mid-lengths must increase down the first column, with no class repeated.";
    case "InvalidCount":
      return "Counts must be zero or more. A missing count must be empty, NA or NaN.";
    default:
      return null;
  }
}

/** One line of the excerpt: its number, its text, and the marked cell's span in it. */
export interface ExcerptLine {
  number: number;
  text: string;
  hit: boolean;
  /** The marked cell: `[start, end)` in `text`. */
  mark: [number, number] | null;
}

/** The spans of a CSV line's cells (double quotes as RFC 4180; display only). */
function cellSpans(line: string): [number, number][] {
  const spans: [number, number][] = [];
  let start = 0;
  let quotedCell = false;
  for (let i = 0; i <= line.length; i++) {
    const c = line[i];
    if (c === '"') quotedCell = !quotedCell;
    else if ((c === "," && !quotedCell) || i === line.length) {
      spans.push([start, i]);
      start = i + 1;
    }
  }
  return spans;
}

/** The cell a message is about, in its line: the first that holds the quoted value. */
function markedCell(line: string, message: string): [number, number] | null {
  const cell = quoted(message);
  if (cell === null || cell === "") return null;
  const spans = cellSpans(line);
  // A mid-length is the first cell; a count or a date is after it.
  const candidates = /is not a mid-length$/.test(message) ? spans.slice(0, 1) : spans.slice(1);
  for (const [a, b] of candidates) {
    const raw = line.slice(a, b);
    const text = raw.trim().replace(/^"([\s\S]*)"$/, "$1");
    if (text === cell) {
      const lead = raw.length - raw.trimStart().length;
      return [a + lead, a + lead + raw.trim().length];
    }
  }
  return null;
}

/**
 * The lines of the file around the error: the line before and the one after, and the first
 * four lines when the error is near the top (the board shows lines 1 to 4 for line 1, and 36
 * to 38 for line 37). Empty when the line is unknown.
 */
export function excerpt(failure: Pick<ReadFailure, "line" | "text" | "message">): ExcerptLine[] {
  const { line, text, message } = failure;
  if (!line || line < 1) return [];
  const lines = text.replace(/^﻿/, "").split(/\r\n|\n|\r/);
  if (lines.length > 0 && lines[lines.length - 1] === "") lines.pop();
  if (line > lines.length) return [];
  const first = Math.max(1, line - 1);
  const last = Math.min(lines.length, Math.max(line + 1, 4));
  const out: ExcerptLine[] = [];
  for (let n = first; n <= last; n++) {
    const lineText = lines[n - 1] as string;
    out.push({
      number: n,
      text: lineText,
      hit: n === line,
      mark: n === line ? markedCell(lineText, message) : null,
    });
  }
  return out;
}
