// The check of the data read (DESIGN.md, "The flow and the screens", Load; board
// docs/design/load.html, "File read: check"): its summary line and the checks a user looks at
// before the analysis. Display arithmetic only (a sample's total, the steps between
// mid-lengths, counting cells): no assessment number is computed here.

import type { LfqArrays } from "parrotfish-wasm";

/** The steps between consecutive mid-lengths, rounded for display to 12 significant digits. */
function steps(midLengths: ArrayLike<number>): number[] {
  const out: number[] = [];
  for (let i = 1; i < midLengths.length; i++) {
    const step = (midLengths[i] as number) - (midLengths[i - 1] as number);
    out.push(Number(step.toPrecision(12)));
  }
  return out;
}

/** Each sample's total count, missing counts left out (R's `colSums(catch, na.rm = TRUE)`). */
export function sampleTotals(lfq: LfqArrays): number[] {
  const [rows, cols] = lfq.catch.shape;
  const totals = new Array<number>(cols).fill(0);
  for (let i = 0; i < rows; i++) {
    for (let j = 0; j < cols; j++) {
      const v = lfq.catch.data[i * cols + j] as number;
      if (!Number.isNaN(v)) totals[j] = (totals[j] as number) + v;
    }
  }
  return totals;
}

/** A sample with only zero or missing counts, which stops `lfqRestructure`. */
export interface EmptySample {
  /** Its column in the data (0-based). */
  index: number;
  date: string;
}

export interface DataCheck {
  nLengths: number;
  /** The first and last mid-lengths. */
  minLength: number;
  maxLength: number;
  nSamples: number;
  /** The earliest and latest dates. */
  firstDate: string;
  lastDate: string;
  /** All counts, missing ones left out. */
  totalFish: number;
  /** Each sample's total. */
  totals: number[];
  /** The smallest and largest step between mid-lengths (equal when the classes are even). */
  minStep: number | null;
  maxStep: number | null;
  /** Whether each date is later than the one before it. */
  datesInOrder: boolean;
  /** Dates that appear more than once, each once. */
  repeatedDates: string[];
  /** The number of missing counts (empty, `NA` or `NaN` in the file). */
  missingCounts: number;
  /** Samples with only zero or missing counts. */
  emptySamples: EmptySample[];
  /** The smallest sample that is not empty, if any. */
  smallest: { total: number; date: string } | null;
}

/** The summary and checks of length-frequency data. */
export function checkData(lfq: LfqArrays): DataCheck {
  const { midLengths, dates } = lfq;
  const totals = sampleTotals(lfq);
  const s = steps(midLengths);
  const sorted = [...dates].sort();
  const seen = new Set<string>();
  const repeated = new Set<string>();
  for (const d of dates) {
    if (seen.has(d)) repeated.add(d);
    seen.add(d);
  }
  let missingCounts = 0;
  for (const v of lfq.catch.data) if (Number.isNaN(v)) missingCounts++;

  const [rows, cols] = lfq.catch.shape;
  const emptySamples: EmptySample[] = [];
  for (let j = 0; j < cols; j++) {
    let empty = true;
    for (let i = 0; i < rows && empty; i++) {
      const v = lfq.catch.data[i * cols + j] as number;
      if (!Number.isNaN(v) && v !== 0) empty = false;
    }
    if (empty) emptySamples.push({ index: j, date: dates[j] as string });
  }

  let smallest: DataCheck["smallest"] = null;
  totals.forEach((total, j) => {
    if (emptySamples.some((e) => e.index === j)) return;
    if (!smallest || total < smallest.total) smallest = { total, date: dates[j] as string };
  });

  return {
    nLengths: midLengths.length,
    minLength: midLengths[0] as number,
    maxLength: midLengths[midLengths.length - 1] as number,
    nSamples: dates.length,
    firstDate: sorted[0] ?? "",
    lastDate: sorted[sorted.length - 1] ?? "",
    totalFish: totals.reduce((a, b) => a + b, 0),
    totals,
    minStep: s.length ? Math.min(...s) : null,
    maxStep: s.length ? Math.max(...s) : null,
    datesInOrder: dates.every((d, i) => i === 0 || d > (dates[i - 1] as string)),
    repeatedDates: [...repeated],
    missingCounts,
    emptySamples,
    smallest,
  };
}

const grouping = new Intl.NumberFormat("en-GB", { maximumFractionDigits: 6 });

/** A count as DESIGN.md writes it: grouped with a comma (`84,819`). */
export function formatCount(value: number): string {
  return Number.isNaN(value) ? "NA" : grouping.format(value).replace("-", "−");
}

/** A number as the file has it: the shortest text that reads back as the same double. */
export function formatAsRead(value: number): string {
  return Number.isNaN(value) ? "NA" : String(value).replace("-", "−");
}
