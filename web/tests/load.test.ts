// The load page's logic in Node.js (#22): the checks of the data, the store's data slice (the
// samples left out), and the help and the excerpt of a file that can't be read. The counts plot
// is LfqPlot's (#91), tested in lfq.test.ts.

import type { LfqArrays } from "parrotfish-wasm";
import { expect, test } from "vitest";
import { loadedData, useAppStore, withoutSamples } from "../src/app/store.ts";
import { checkData, sampleTotals } from "../src/data/check.ts";
import { excerpt, helpFor } from "../src/data/fileError.ts";

/** Arrays from rows of counts, one row per length class. */
function lfq(mids: number[], dates: string[], rows: number[][]): LfqArrays {
  return {
    midLengths: new Float64Array(mids),
    dates,
    catch: { data: new Float64Array(rows.flat()), shape: [mids.length, dates.length] },
  };
}

const DATA = lfq(
  [10.5, 11.5, 12.5, 13.5],
  ["2024-01-15", "2024-02-15", "2024-04-03", "2024-03-01"],
  [
    [1, 0, 0, 4],
    [3, Number.NaN, 0, 5],
    [2, 0, Number.NaN, 6],
    [0.5, 0, 0, 7],
  ],
);

test("the check sums each sample, missing counts left out, and finds what is worth a look", () => {
  expect(sampleTotals(DATA)).toEqual([6.5, 0, 0, 22]);
  const check = checkData(DATA);
  expect(check).toMatchObject({
    nLengths: 4,
    minLength: 10.5,
    maxLength: 13.5,
    nSamples: 4,
    firstDate: "2024-01-15",
    lastDate: "2024-04-03",
    totalFish: 28.5,
    minStep: 1,
    maxStep: 1,
    datesInOrder: false,
    repeatedDates: [],
    missingCounts: 2,
    emptySamples: [
      { index: 1, date: "2024-02-15" },
      { index: 2, date: "2024-04-03" },
    ],
    smallest: { total: 6.5, date: "2024-01-15" },
  });
});

test("uneven steps and repeated dates are found; steps are compared as printed", () => {
  const check = checkData(
    lfq(
      [0.1, 0.2, 0.3, 0.5],
      ["2024-01-01", "2024-01-01"],
      [
        [1, 1],
        [1, 1],
        [1, 1],
        [1, 1],
      ],
    ),
  );
  // 0.2 - 0.1 and 0.3 - 0.2 differ in the last bits; they print as 0.1.
  expect([check.minStep, check.maxStep]).toEqual([0.1, 0.2]);
  expect(check.repeatedDates).toEqual(["2024-01-01"]);
  expect(check.datesInOrder).toBe(false);
  expect(checkData(lfq([5], ["2024-01-01"], [[0]])).minStep).toBeNull();
});

test("leaving samples out selects their columns; putting one back restores it", () => {
  const out = withoutSamples(DATA, [1, 2]);
  expect(out.dates).toEqual(["2024-01-15", "2024-03-01"]);
  expect(out.catch.shape).toEqual([4, 2]);
  expect(Array.from(out.catch.data)).toEqual([1, 4, 3, 5, 2, 6, 0.5, 7]);
  expect(withoutSamples(DATA, [])).toBe(DATA);

  const store = useAppStore.getState();
  store.setData(loadedData({ fileName: "x.csv", file: DATA }));
  store.setLeftOut(2, true);
  store.setLeftOut(1, true);
  let data = useAppStore.getState().data;
  expect(data?.leftOut).toEqual([1, 2]);
  expect(data?.lfq.dates).toEqual(["2024-01-15", "2024-03-01"]);
  expect(data?.file).toBe(DATA);
  store.setLeftOut(1, false);
  data = useAppStore.getState().data;
  expect(data?.leftOut).toEqual([2]);
  expect(data?.lfq.dates).toEqual(["2024-01-15", "2024-02-15", "2024-03-01"]);
  store.setUnit("mm");
  expect(useAppStore.getState().data?.unit).toBe("mm");
  store.clearData();
});

test("the help covers the common messages, and only those", () => {
  const csv = (message: string) => helpFor({ kind: "Csv", message });
  expect(csv("CSV line 1: '15/01/2024' is not a date in the form YYYY-MM-DD")).toMatch(
    /^The header must hold the sampling dates as YYYY-MM-DD/,
  );
  expect(csv("CSV line 37: 'n/a' is not a number")).toBe(
    "A missing count must be empty, NA or NaN.",
  );
  expect(csv("CSV line 3: '1,234' is not a number")).toMatch(/no thousands separator/);
  expect(csv("CSV line 2: 'NA' is not a mid-length")).toMatch(/^The first column/);
  expect(csv("CSV line 3: 2 cells, but the header has 3")).toMatch(/one count per date/);
  expect(
    csv("CSV line 1: the header needs a label for the length column and at least one date"),
  ).toMatch(/^The first line is the header/);
  expect(csv("CSV line 4: invalid UTF-8")).toBeNull();
  expect(helpFor({ kind: "InvalidMidLength", message: "" })).toMatch(/increase/);
  expect(helpFor({ kind: "InvalidCount", message: "" })).toMatch(/zero or more/);
  expect(helpFor({ kind: "EmptyData", message: "" })).toMatch(/at least one length class/);
  expect(helpFor({ kind: null, message: "WebAssembly failed" })).toBeNull();
});

test("the excerpt is the line before and after, or lines 1 to 4, with the cell marked", () => {
  const text = "length,15/01/2024,15/02/2024\n10.5,0,3\n11.5,2,NA\n12.5,7,5\n13.5,1,1\n";
  const top = excerpt({
    line: 1,
    text,
    message: "CSV line 1: '15/01/2024' is not a date in the form YYYY-MM-DD",
  });
  expect(top.map((l) => l.number)).toEqual([1, 2, 3, 4]);
  expect(top[0]).toMatchObject({ hit: true, mark: [7, 17] });
  expect(top.slice(1).every((l) => !l.hit && l.mark === null)).toBe(true);

  const rows = Array.from({ length: 40 }, (_, i) => `${i + 0.5},1,2`);
  rows[36] = "36.5, n/a ,2";
  const middle = excerpt({
    line: 38,
    text: `length,2024-01-15,2024-02-15\r\n${rows.join("\r\n")}`,
    message: "CSV line 38: 'n/a' is not a number",
  });
  expect(middle.map((l) => l.number)).toEqual([37, 38, 39]);
  const hit = middle[1];
  expect(hit?.text.slice(...(hit.mark as [number, number]))).toBe("n/a");

  // A mid-length is looked for in the first cell only; a quoted cell is unquoted.
  const mid = excerpt({
    line: 2,
    text: 'length,2024-01-15\n"x",x\n',
    message: "CSV line 2: 'x' is not a mid-length",
  });
  expect(mid[1]?.mark).toEqual([0, 3]);
  // No cell for a ragged row; no excerpt when the line is unknown or past the end.
  expect(
    excerpt({ line: 2, text, message: "CSV line 2: 2 cells, but the header has 3" })[1]?.mark,
  ).toBeNull();
  expect(excerpt({ line: 0, text, message: "CSV line 0: x" })).toEqual([]);
  expect(excerpt({ line: null, text, message: "" })).toEqual([]);
  expect(excerpt({ line: 99, text, message: "" })).toEqual([]);
});
