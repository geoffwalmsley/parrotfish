// Numbers on screen and in exports (DESIGN.md, "Typography, names and numbers"; Behaviour,
// "Exports"). Formatting only: the numbers come from the WebAssembly package.

const MINUS = "−";

/** `x` to `places` decimals, with U+2212 for minus; `sign` adds `+` to positive numbers. */
export function fixed(x: number, places: number, sign = false): string {
  if (!Number.isFinite(x)) return Number.isNaN(x) ? "NA" : x > 0 ? "Inf" : `${MINUS}Inf`;
  const text = Math.abs(x).toFixed(places);
  // A number that rounds to zero has no sign.
  const zero = Number(text) === 0;
  if (x < 0 && !zero) return `${MINUS}${text}`;
  return sign && !zero ? `+${text}` : text;
}

const groupedFormat = new Intl.NumberFormat("en-GB", { maximumFractionDigits: 6 });

/** A count, grouped with commas (`84,819`); `NA` where missing. */
export function grouped(x: number): string {
  if (Number.isNaN(x)) return "NA";
  return groupedFormat.format(x).replace("-", MINUS);
}

/**
 * A number as R would print it short (`29.5`, `0.25`), the shortest text that reads back as the
 * same double: mid-lengths and typed values; `NA` where missing.
 */
export function plain(x: number): string {
  if (Number.isNaN(x)) return "NA";
  return String(x).replace("-", MINUS);
}

/** A number in an export: every digit (the shortest text that reads back as the same double), ASCII minus, `NA` where missing. */
export function exact(x: number): string {
  return Number.isNaN(x) ? "NA" : String(x);
}

const MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"];

/** The month abbreviations of the plots' time axes. */
export function monthName(month: number): string {
  return MONTHS[month] ?? "";
}

/**
 * A fraction of a year (`t_anchor`) as the day it falls on, for reading: "2 Apr". A year of 365
 * days, like the boards (docs/design/build_boards.py, `day_of_year`).
 */
export function dayOfYear(fraction: number): string {
  const day = Math.round((((fraction % 1) + 1) % 1) * 365);
  const date = new Date(Date.UTC(2001, 0, 1 + day));
  return `${date.getUTCDate()} ${monthName(date.getUTCMonth())}`;
}

/** A file name without its extension, for exports and the rail's summary. */
export function fileStem(fileName: string): string {
  return fileName.replace(/\.[^.]*$/, "") || fileName;
}

/** Text typed in a number field as a number, or `null` if it isn't one. */
export function parseNumber(text: string): number | null {
  const trimmed = text.trim().replace(MINUS, "-");
  if (trimmed === "") return null;
  const value = Number(trimmed);
  return Number.isFinite(value) ? value : null;
}
