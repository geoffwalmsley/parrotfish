// The JavaScript API's conversions and errors: LfqData from CSV text and from arrays, back to
// arrays, lfqRestructure's options, and the kind of every error.

import { strict as assert } from "node:assert";
import { createRequire } from "node:module";
import { dirname, join } from "node:path";
import { test } from "node:test";
import { fileURLToPath } from "node:url";

const here = dirname(fileURLToPath(import.meta.url));
const pf = createRequire(import.meta.url)(join(here, "../../pkg-node/parrotfish_wasm.js"));

const CSV = "length,2024-01-15,2024-02-15\n10.5,0,3\n11.5,2,NA\n12.5,4,1\n";

/** Asserts that `f` throws a ParrotfishError of `kind` whose message matches `message`. */
function throwsKind(f, kind, message) {
  assert.throws(f, (e) => {
    assert.ok(e instanceof Error, "an Error");
    assert.equal(e.name, "ParrotfishError");
    assert.equal(e.kind, kind, e.message);
    if (message) assert.match(e.message, message);
    return true;
  });
}

test("version", () => {
  assert.match(pf.version(), /^\d+\.\d+\.\d+$/);
});

test("LfqData from CSV text", () => {
  const lfq = pf.LfqData.fromCsv(CSV);
  assert.equal(lfq.nLengths, 3);
  assert.equal(lfq.nSamples, 2);
  assert.deepEqual(lfq.midLengths, new Float64Array([10.5, 11.5, 12.5]));
  assert.deepEqual(lfq.dates, ["2024-01-15", "2024-02-15"]);
  assert.deepEqual(lfq.catch, { data: new Float64Array([0, 3, 2, NaN, 4, 1]), shape: [3, 2] });
  // 2024 is a leap year: 15 January is day 14 (0-based) of 366.
  assert.deepEqual(lfq.yearDecimals(), new Float64Array([2024 + 14 / 366, 2024 + 45 / 366]));
  lfq.free();
});

test("LfqData from arrays, and back", () => {
  const arrays = {
    midLengths: [10.5, 11.5, 12.5],
    dates: ["2024-01-15", "2024-02-15"],
    catch: { data: [0, 3, 2, null, 4, 1], shape: [3, 2] },
  };
  const lfq = pf.LfqData.fromArrays(arrays);
  const back = lfq.toArrays();
  assert.deepEqual(back, pf.LfqData.fromCsv(CSV).toArrays());
  // Typed arrays, undefined and NaN as missing.
  const typed = pf.LfqData.fromArrays({
    midLengths: new Float64Array([10.5, 11.5, 12.5]),
    dates: ["2024-01-15", "2024-02-15"],
    catch: { data: [0, 3, 2, undefined, 4, 1], shape: [3, 2] },
  });
  assert.deepEqual(typed.toArrays(), back);
  assert.deepEqual(pf.LfqData.fromArrays(back).toArrays(), back);
  // The result can be posted to a worker.
  assert.deepEqual(structuredClone(back), back);
});

test("lfqRestructure's options and defaults", () => {
  const lfq = pf.LfqData.fromCsv(CSV);
  const byDefault = pf.lfqRestructure(lfq);
  assert.equal(byDefault.ma, 5);
  assert.equal(byDefault.addlSqrt, false);
  assert.deepEqual(pf.lfqRestructure(lfq, {}), byDefault);
  assert.deepEqual(pf.lfqRestructure(lfq, null), byDefault);
  assert.deepEqual(pf.lfqRestructure(lfq, { ma: 5, addlSqrt: false }), byDefault);
  const r = pf.lfqRestructure(lfq, { ma: 3, addlSqrt: true });
  assert.equal(r.ma, 3);
  assert.equal(r.addlSqrt, true);
  assert.deepEqual(Object.keys(r), ["rcounts", "peaksMat", "asp", "ma", "addlSqrt"]);
  assert.equal(typeof r.asp, "number");
});

test("errors of the core carry its kind and message", () => {
  throwsKind(() => pf.LfqData.fromCsv("length,15/01/2024\n10.5,1\n"), "Csv", /not a date/);
  throwsKind(() => pf.LfqData.fromCsv("length,2024-01-15\n10.5,x\n"), "Csv");
  throwsKind(() => pf.LfqData.fromCsv("length,2024-01-15\n"), "EmptyData");
  // A CSV error has its line as a property; other errors have none.
  for (const [csv, line] of [
    ["length,15/01/2024\n10.5,1\n", 1],
    ["length,2024-01-15\n10.5,1\n11.5,x\n", 3],
    ["length,2024-01-15,2024-02-15\n10.5,1,2\n11.5,1\n", 3],
    // The file's line with CRLF line ends and after blank lines (#90)
    ["length,2024-01-15\r\n10.5,1\r\n11.5,x\r\n", 3],
    ["length,2024-01-15,2024-02-15\n10.5,1,2\n\n11.5,1\n", 4],
    ["length,2024-01-15,2024-02-15\r\n\r\n10.5,1,2\r\n11.5,1\r\n", 4],
  ]) {
    assert.throws(
      () => pf.LfqData.fromCsv(csv),
      (e) => e.kind === "Csv" && e.line === line && e.message.startsWith(`CSV line ${line}:`),
    );
  }
  assert.throws(
    () => pf.LfqData.fromCsv("length,2024-01-15\n"),
    (e) => e.kind === "EmptyData" && !("line" in e),
  );
  throwsKind(
    () => pf.LfqData.fromCsv("length,2024-01-15\n10.5,1\n10.5,2\n"),
    "InvalidMidLength",
    /length class 2 is 10.5/,
  );
  throwsKind(() => pf.LfqData.fromCsv("length,2024-01-15\n10.5,-1\n"), "InvalidCount");
  throwsKind(
    () =>
      pf.LfqData.fromArrays({
        midLengths: [10.5, 11.5],
        dates: ["2024-01-15"],
        catch: { data: [1, 2, 3], shape: [3, 1] },
      }),
    "ShapeMismatch",
  );
  const lfq = pf.LfqData.fromCsv(CSV);
  throwsKind(() => pf.lfqRestructure(lfq, { ma: 4 }), "InvalidMovingAverage", /got 4/);
  throwsKind(() => pf.lfqRestructure(lfq, { ma: 0 }), "InvalidMovingAverage", /got 0/);
  throwsKind(
    () => pf.lfqRestructure(pf.LfqData.fromCsv("length,2024-01-15\n10.5,0\n11.5,NA\n")),
    "EmptySample",
    /sample 1 \(date 2024-01-15\)/,
  );
});

test("JavaScript arguments of the wrong type or out of range are InvalidArgument", () => {
  const lfq = pf.LfqData.fromCsv(CSV);
  const ok = { midLengths: [10.5], dates: ["2024-01-15"], catch: { data: [1], shape: [1, 1] } };
  const cases = [
    [() => pf.LfqData.fromCsv(42), /CSV text must be a string/],
    [() => pf.LfqData.fromArrays(null), /must be an object/],
    [() => pf.LfqData.fromArrays({ ...ok, midLengths: undefined }), /midLengths is missing/],
    [() => pf.LfqData.fromArrays({ ...ok, midLengths: new Float32Array([1]) }), /Float64Array/],
    [() => pf.LfqData.fromArrays({ ...ok, midLengths: [null] }), /midLengths\[0\] must be a number$/],
    [() => pf.LfqData.fromArrays({ ...ok, dates: "2024-01-15" }), /array of strings/],
    [() => pf.LfqData.fromArrays({ ...ok, dates: ["2024-13-01"] }), /dates\[0\]: '2024-13-01'/],
    [() => pf.LfqData.fromArrays({ ...ok, catch: { data: ["1"], shape: [1, 1] } }), /catch.data\[0\]/],
    [() => pf.LfqData.fromArrays({ ...ok, catch: { data: [1, 2], shape: [1, 1] } }), /2 values/],
    [() => pf.LfqData.fromArrays({ ...ok, catch: { data: [1], shape: [1] } }), /\[rows, columns\]/],
    [() => pf.LfqData.fromArrays({ ...ok, catch: { data: [1], shape: [1.5, 1] } }), /whole/],
    [() => pf.lfqRestructure(lfq, 5), /options must be an object/],
    [() => pf.lfqRestructure(lfq, { MA: 5 }), /no option 'MA'/],
    [() => pf.lfqRestructure(lfq, { addl_sqrt: true }), /no option 'addl_sqrt'/],
    [() => pf.lfqRestructure(lfq, { ma: 2.5 }), /ma must be a whole number of at least 0, got 2.5/],
    [() => pf.lfqRestructure(lfq, { ma: -1 }), /got -1/],
    [() => pf.lfqRestructure(lfq, { ma: "5" }), /got '5'/],
    [() => pf.lfqRestructure(lfq, { addlSqrt: 1 }), /addlSqrt must be true or false/],
  ];
  for (const [f, message] of cases) throwsKind(f, "InvalidArgument", message);
});
