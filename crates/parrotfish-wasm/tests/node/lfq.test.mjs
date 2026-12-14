// lfqCreate and lfqModify through the JavaScript API, against TropFishR's outputs in
// reference/output/lfqcreate/ and lfqmodify/, at the tiers of the Rust parity tests
// (TECHNICAL.md, "Tolerance tiers"): the mid-lengths, the dates and the catch EXACT (bit for
// bit, NaN equal to NaN); R's stops as their kinds. Where R returns data without samples or
// length classes, or a catch that fits neither (shape.txt), the API throws EmptySelection or
// PlusGroupAcrossSamples (TECHNICAL.md, "Input validation").
//
// Needs the Node.js build: `npm run build:node` in crates/parrotfish-wasm, then `npm test`.

import { strict as assert } from "node:assert";
import { existsSync, readFileSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import { identical, pf, rError, readCases, readRows, reference, rNumber, sameError } from "./reference.mjs";

const outputs = join(reference, "output");

/** R's `catch.csv` in the wide layout: { midLengths, dates, catch (row-major) }. */
function readLfq(path) {
  const lines = readFileSync(path, "utf8").trim().split("\n");
  const dates = lines[0].split(",").slice(1);
  const midLengths = [];
  const data = [];
  for (const line of lines.slice(1)) {
    const [mid, ...cells] = line.split(",");
    midLengths.push(rNumber(mid));
    data.push(...cells.map(rNumber));
  }
  return { midLengths, dates, data };
}

/** EXACT: the mid-lengths, dates and catch of `lfq` are R's (`catch.csv`). */
function assertSameLfq(lfq, dir) {
  const r = readLfq(join(dir, "catch.csv"));
  assert.deepEqual(lfq.dates, r.dates, "dates");
  const { data, shape } = lfq.catch;
  assert.deepEqual(shape, [r.midLengths.length, r.dates.length], "shape");
  const problems = [];
  lfq.midLengths.forEach((v, i) => {
    if (!identical(v, r.midLengths[i])) problems.push(`midLengths[${i}]: ${v} vs R ${r.midLengths[i]}`);
  });
  data.forEach((v, i) => {
    if (!identical(v, r.data[i])) problems.push(`catch[${i}]: ${v} vs R ${r.data[i]}`);
  });
  assert.deepEqual(problems.slice(0, 10), []);
  return r.midLengths.length + r.data.length;
}

/** The arguments R was called with (`options.csv`, `name,value`; `years` repeats). */
const readOptions = (dir) => readRows(join(dir, "options.csv")).map((row) => [row.name, row.value]);

function createOptions(dir) {
  const options = {};
  for (const [name, value] of readOptions(dir)) {
    if (name === "bin_size") options.binSize = rNumber(value);
    else if (name === "Lmin") options.lmin = rNumber(value);
    else if (name === "length_unit") options.lengthUnit = value;
    else if (name === "aggregate_dates") options.aggregateDates = value === "TRUE";
    else if (name === "plus_group") options.plusGroup = value === "FALSE" ? false : rNumber(value);
    else throw new Error(`unknown lfqCreate argument ${name}`);
  }
  return options;
}

function modifyOptions(dir) {
  const options = {};
  const years = [];
  const na = (value, f) => (value === "NA" ? null : f(value));
  for (const [name, value] of readOptions(dir)) {
    if (name === "bin_size") options.binSize = na(value, rNumber);
    else if (name === "Lmin") options.lmin = na(value, rNumber);
    else if (name === "Lmax") options.lmax = na(value, rNumber);
    else if (name === "minDate") options.minDate = na(value, String);
    else if (name === "maxDate") options.maxDate = na(value, String);
    else if (name === "aggregate") options.aggregate = na(value, String);
    else if (name === "plus_group") options.plusGroup = value === "FALSE" ? null : rNumber(value);
    // R skips years when years[1] is NA
    else if (name === "years") {
      if (value !== "NA") years.push(Number(value));
    } else throw new Error(`unknown lfqModify argument ${name}`);
  }
  options.years = years.length > 0 ? years : null;
  return options;
}

const total = { create: 0, modify: 0 };

for (const c of readCases("lfqcreate")) {
  test(`lfqCreate ${c.case}`, (t) => {
    const dir = join(outputs, "lfqcreate", c.case);
    const measurements = pf.readMeasurementsCsv(readFileSync(join(dir, "measurements.csv"), "utf8"));
    const options = createOptions(dir);
    const rMessage = rError(dir);
    if (rMessage !== undefined) {
      assert.throws(() => pf.lfqCreate(measurements, options), (e) => sameError(e, rMessage));
      t.diagnostic(`both stop: ${rMessage}`);
      return;
    }
    const lfq = pf.lfqCreate(measurements, options);
    total.create += assertSameLfq(lfq, dir);
    lfq.free();
    // The measurements as plain arrays, dates null where missing, give the same data.
    const plain = {
      lengths: Array.from(measurements.lengths),
      dates: measurements.dates,
      frequencies: measurements.frequencies && Array.from(measurements.frequencies),
    };
    const again = pf.lfqCreate(plain, options);
    assertSameLfq(again, dir);
    again.free();
  });
}

for (const c of readCases("lfqmodify")) {
  test(`lfqModify ${c.case}`, (t) => {
    const dir = join(outputs, "lfqmodify", c.case);
    const lfq = pf.LfqData.fromCsv(readFileSync(join(dir, "input.csv"), "utf8"));
    const options = modifyOptions(dir);
    const rMessage = rError(dir);
    try {
      if (rMessage !== undefined) {
        assert.throws(() => pf.lfqModify(lfq, options), (e) => sameError(e, rMessage));
        t.diagnostic(`both stop: ${rMessage}`);
        return;
      }
      if (existsSync(join(dir, "shape.txt"))) {
        assert.throws(
          () => pf.lfqModify(lfq, options),
          (e) => e.name === "ParrotfishError" && ["EmptySelection", "PlusGroupAcrossSamples"].includes(e.kind),
        );
        return;
      }
      const out = pf.lfqModify(lfq, options);
      total.modify += assertSameLfq(out, dir);
      out.free();
    } finally {
      lfq.free();
    }
  });
}

test("lfqCreate and lfqModify: every value bit-identical", (t) => {
  t.diagnostic(`lfqCreate ${total.create} values, lfqModify ${total.modify} values identical`);
});
