// The JavaScript API of lfqCreate, readMeasurementsCsv, lfqModify, vbgf and ageAtLength: the
// conversions, the defaults (undefined and null), the options and the kind of every error.
// R parity is in lfq.test.mjs and vbgf.test.mjs.

import { strict as assert } from "node:assert";
import { test } from "node:test";

import { pf } from "./reference.mjs";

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

const LENGTHS = [10.2, 11.7, 10.9, 12.4];
const DATES = ["2024-01-10", "2024-01-10", "2024-02-20", "2024-02-20"];
const MEASUREMENTS = { lengths: LENGTHS, dates: DATES };

const mock = () =>
  pf.LfqData.fromArrays({
    midLengths: [10.5, 11.5, 12.5, 13.5],
    dates: ["2024-01-15", "2024-02-15", "2025-01-15"],
    catch: { data: [1, 0, 2, 3, 2, 1, 2, 5, 0, 0, 1, 4], shape: [4, 3] },
  });

/** The catch of `lfq` as rows, and frees it. */
function rows(lfq) {
  const { data, shape } = lfq.catch;
  lfq.free();
  return Array.from({ length: shape[0] }, (_, i) => Array.from(data.slice(i * shape[1], (i + 1) * shape[1])));
}

// ---- lfqCreate ------------------------------------------------------------------------------

test("lfqCreate: R's defaults", () => {
  for (const options of [undefined, null, {}]) {
    const lfq = pf.lfqCreate(MEASUREMENTS, options);
    // bin_size 1 from Lmin 0, up to the largest length plus bin_size: breaks 0 to 13
    assert.deepEqual(lfq.midLengths, Float64Array.from({ length: 14 }, (_, i) => i + 0.5));
    assert.deepEqual(lfq.dates, ["2024-01-10", "2024-02-20"]);
    assert.deepEqual(rows(lfq).slice(10), [[1, 1], [1, 0], [0, 1], [0, 0]]);
  }
});

test("lfqCreate: options", () => {
  const lfq = pf.lfqCreate(
    { lengths: LENGTHS.map((x) => x * 10), dates: DATES, frequencies: [1, 2, 3, 4] },
    { binSize: 2, lmin: 8, lengthUnit: "mm", plusGroup: 11, aggregateDates: true },
  );
  assert.deepEqual(lfq.midLengths, new Float64Array([9, 11]));
  assert.deepEqual(lfq.dates, ["2024-01-15", "2024-02-15"]);
  assert.deepEqual(rows(lfq), [[0, 0], [3, 7]]);
  for (const plusGroup of [false, null, undefined]) {
    assert.equal(pf.lfqCreate(MEASUREMENTS, { plusGroup }).nLengths, 14);
  }
  assert.equal(pf.lfqCreate({ ...MEASUREMENTS, frequencies: null }).nLengths, 14);
});

test("lfqCreate: missing values are dropped", () => {
  const lfq = pf.lfqCreate({
    lengths: [10.2, NaN, null, 0, 11.7, 12.4],
    dates: ["2024-01-10", "2024-01-10", "2024-01-10", "2024-01-10", null, undefined],
  });
  assert.equal(lfq.nSamples, 1);
  assert.equal(rows(lfq).flat().reduce((a, b) => a + b), 1);
  // A missing frequency gives a count of 0
  const weighted = pf.lfqCreate({ ...MEASUREMENTS, frequencies: [1, null, NaN, 4] });
  assert.deepEqual(rows(weighted).map((r) => r[0] + r[1]).slice(10), [1, 0, 4, 0]);
});

test("lfqCreate: errors", () => {
  const cases = [
    [{ lengths: LENGTHS }, undefined, "InvalidArgument", /the measurements\.dates is missing/],
    [{ ...MEASUREMENTS, freq: [1] }, undefined, "InvalidArgument", /has no option 'freq'/],
    [{ ...MEASUREMENTS, dates: ["10/01/2024", ...DATES.slice(1)] }, undefined, "InvalidArgument", /dates\[0\]: '10\/01\/2024' is not a date/],
    [{ ...MEASUREMENTS, dates: [1, ...DATES.slice(1)] }, undefined, "InvalidArgument", /dates\[0\] must be a string or null/],
    [{ ...MEASUREMENTS, lengths: ["10", ...LENGTHS.slice(1)] }, undefined, "InvalidArgument", /lengths\[0\] must be a number/],
    [MEASUREMENTS, { bin_size: 2 }, "InvalidArgument", /has no option 'bin_size'/],
    [MEASUREMENTS, { binSize: null }, "InvalidArgument", /binSize must be a number/],
    [MEASUREMENTS, { lengthUnit: "inch" }, "InvalidArgument", /lengthUnit must be "cm", "mm" or "m", got "inch"/],
    [MEASUREMENTS, { plusGroup: true }, "InvalidArgument", /plusGroup: true, which asks for the plus group/],
    [MEASUREMENTS, { plusGroup: "12.5" }, "InvalidArgument", /plusGroup must be a mid-length/],
    [MEASUREMENTS, { aggregateDates: 1 }, "InvalidArgument", /aggregateDates must be true or false/],
    [MEASUREMENTS, { binSize: 0 }, "InvalidBinSize", /bin_size must be finite and positive, got 0/],
    [MEASUREMENTS, { lmin: 11 }, "LengthBelowLmin", /below Lmin \(11\)/],
    [MEASUREMENTS, { lmin: NaN }, "InvalidLmin"],
    [MEASUREMENTS, { lmin: 100 }, "LminAboveLengths"],
    [MEASUREMENTS, { plusGroup: 12 }, "PlusGroupNotMidLength"],
    [MEASUREMENTS, { binSize: 1e-10 }, "TooManyLengthClasses"],
    [{ ...MEASUREMENTS, frequencies: [1, 2, 3] }, undefined, "MeasurementsMismatch"],
    [{ ...MEASUREMENTS, frequencies: [1, -2, 3, 4] }, undefined, "InvalidFrequency"],
    [{ lengths: [1, 2], dates: [null, null] }, undefined, "NoMeasurements"],
    [{ lengths: [1, Infinity], dates: DATES.slice(2) }, undefined, "InfiniteLength"],
  ];
  for (const [measurements, options, kind, message] of cases) {
    throwsKind(() => pf.lfqCreate(measurements, options), kind, message);
  }
  throwsKind(() => pf.lfqCreate(null), "InvalidArgument", /the measurements must be an object/);
});

// ---- readMeasurementsCsv --------------------------------------------------------------------

test("readMeasurementsCsv", () => {
  const m = pf.readMeasurementsCsv(
    "date,length,frequency\n2024-01-10,10.2,2\n2024-01-10,11.7,1\n2024-02-20,NA,1\n,10.9,3\n2024-02-20,12.4,\n",
  );
  assert.deepEqual(Object.keys(m).sort(), ["dates", "frequencies", "lengths"]);
  assert.deepEqual(m.lengths, new Float64Array([10.2, 11.7, NaN, 10.9, 12.4]));
  assert.deepEqual(m.dates, ["2024-01-10", "2024-01-10", "2024-02-20", null, "2024-02-20"]);
  assert.deepEqual(m.frequencies, new Float64Array([2, 1, 1, 3, NaN]));
  // What lfqCreate takes, and what a structured clone keeps
  const lfq = pf.lfqCreate(structuredClone(m));
  assert.deepEqual(rows(lfq).map((r) => r[0] + r[1]).slice(10), [2, 1, 0, 0]);
  const plain = pf.readMeasurementsCsv("length,date\n10.5,2024-01-10\n");
  assert.equal(plain.frequencies, null);
  throwsKind(() => pf.readMeasurementsCsv("date,len\n2024-01-10,1\n"), "Csv", /^CSV line 1: the header has no column named 'length'/);
  throwsKind(() => pf.readMeasurementsCsv("date,length\n2024-01-10,one\n"), "Csv", /^CSV line 2/);
  // The file's line with CRLF line ends and after blank lines (#90)
  for (const [csv, line] of [
    ["date,length\r\n2024-01-10,1\r\n2024-01-10,one\r\n", 3],
    ["date,length\n2024-01-10,1\n\n2024-01-10\n", 4],
  ]) {
    assert.throws(
      () => pf.readMeasurementsCsv(csv),
      (e) => e.kind === "Csv" && e.line === line && e.message.startsWith(`CSV line ${line}:`),
    );
  }
  throwsKind(() => pf.readMeasurementsCsv(42), "InvalidArgument", /the CSV text must be a string/);
});

// ---- lfqModify ------------------------------------------------------------------------------

test("lfqModify: the defaults change nothing", () => {
  for (const options of [undefined, null, {}, { binSize: null, aggregate: null, years: null, plusGroup: false }]) {
    const lfq = mock();
    const out = pf.lfqModify(lfq, options);
    assert.deepEqual(out.toArrays(), lfq.toArrays());
    out.free();
    lfq.free();
  }
});

test("lfqModify: options", () => {
  const lfq = mock();
  const binned = pf.lfqModify(lfq, { binSize: 2 });
  assert.deepEqual(binned.midLengths, new Float64Array([11, 13]));
  assert.deepEqual(rows(binned), [[4, 2, 3], [2, 6, 4]]);
  const yearly = pf.lfqModify(lfq, { aggregate: "year" });
  assert.deepEqual(yearly.dates, ["2024-01-01", "2025-01-01"]);
  assert.deepEqual(rows(yearly).map((r) => r[0]), [1, 5, 7, 1]);
  assert.deepEqual(rows(pf.lfqModify(lfq, { plusGroup: 12.5 })).at(-1), [2, 6, 4]);
  assert.deepEqual(pf.lfqModify(lfq, { minDate: "2024-02-01", maxDate: "2024-12-31" }).dates, ["2024-02-15"]);
  assert.deepEqual(pf.lfqModify(lfq, { lmin: 11, lmax: 12.5 }).midLengths, new Float64Array([11.5, 12.5]));
  for (const years of [2025, [2025], new Float64Array([2025])]) {
    assert.deepEqual(pf.lfqModify(lfq, { years }).dates, ["2025-01-15"]);
  }
  assert.equal(pf.lfqModify(lfq, { years: [] }).nSamples, 3);
  assert.equal(pf.lfqModify(lfq, { binSize: NaN, lmin: NaN }).nLengths, 4); // NaN is R's NA
  assert.equal(lfq.nLengths, 4, "lfq is unchanged");
  lfq.free();
});

test("lfqModify: errors", () => {
  const lfq = mock();
  const cases = [
    [{ bin_size: 2 }, "InvalidArgument", /has no option 'bin_size'/],
    [{ aggregate: "week" }, "InvalidArgument", /aggregate has to be either NA, "year", "quarter", or "month"/],
    [{ plusGroup: true }, "InvalidArgument", /plusGroup: true/],
    [{ minDate: "2024-02" }, "InvalidArgument", /minDate must be a date as YYYY-MM-DD/],
    [{ maxDate: 20240201 }, "InvalidArgument", /maxDate must be a string/],
    [{ years: [2025.5] }, "InvalidArgument", /years must be a whole number/],
    [{ years: "2025" }, "InvalidArgument", /years must be a year or an array of years/],
    [{ binSize: "2" }, "InvalidArgument", /binSize must be a number/],
    [{ binSize: 0.5 }, "BinSizeBelowClassWidth"],
    [{ binSize: Infinity }, "InvalidBinSize"],
    [{ plusGroup: 12 }, "PlusGroupNotMidLength"],
    [{ years: [1990] }, "EmptySelection", /the subsets leave 4 length classes and 0 samples/],
    [{ lmin: 13.5, binSize: 2 }, "SingleLengthClass"],
    [{ minDate: "2025-01-01", lmin: 11, plusGroup: 12.5, aggregate: "month" }, "CatchIsVector"],
  ];
  for (const [options, kind, message] of cases) {
    throwsKind(() => pf.lfqModify(lfq, options), kind, message);
  }
  lfq.free();
});

// ---- vbgf and ageAtLength -------------------------------------------------------------------

const PAR = { Linf: 80, K: 0.5 };
const closedForm = (t, t0 = 0) => 80 * (1 - Math.exp(-0.5 * (t - t0)));

test("vbgf: R's defaults and the parameters", () => {
  const lt = pf.vbgf(PAR, [0, 1, 2.5]);
  assert.ok(lt instanceof Float64Array);
  lt.forEach((v, i) => assert.ok(Math.abs(v - closedForm([0, 1, 2.5][i])) < 1e-12));
  assert.ok(Math.abs(pf.vbgf({ ...PAR, t0: -0.5 }, [1])[0] - closedForm(1, -0.5)) < 1e-12);
  // tAnchor replaces t0, as in R; null leaves a parameter out
  assert.deepEqual(pf.vbgf({ ...PAR, t0: -0.5, tAnchor: 0.25 }, [1]), pf.vbgf({ ...PAR, t0: 0.25 }, [1]));
  assert.deepEqual(pf.vbgf({ ...PAR, t0: null, C: null, ts: undefined }, [1]), pf.vbgf(PAR, [1]));
  assert.notDeepEqual(pf.vbgf({ ...PAR, C: 0.75, ts: 0.5 }, [0.3]), pf.vbgf(PAR, [0.3]));
  assert.ok(pf.vbgf({ ...PAR, D: 0.5 }, [-1])[0] > 0);
  // Missing ages give missing lengths
  const missing = pf.vbgf(PAR, new Float64Array([1, NaN]));
  assert.ok(Number.isFinite(missing[0]) && Number.isNaN(missing[1]));
  assert.ok(Number.isNaN(pf.vbgf(PAR, [1, null, undefined])[2]));
});

test("vbgf takes the par of an ELEFAN fit, phiL included", () => {
  const lfq = pf.LfqData.fromCsv("length,2024-01-15,2024-04-15\n10.5,1,0\n11.5,3,2\n12.5,2,5\n13.5,0,1\n");
  const fit = pf.elefanGa(lfq, { popSize: 10, maxiter: 2, seed: 1 });
  lfq.free();
  const { phiL, ...rest } = fit.par;
  assert.equal(typeof phiL, "number");
  assert.deepEqual(pf.vbgf(fit.par, [0.5, 1]), pf.vbgf(rest, [0.5, 1]));
});

test("ageAtLength", () => {
  const t = pf.ageAtLength(PAR, [40, 80, 90]);
  assert.ok(Math.abs(t[0] - Math.log(2) / 0.5) < 1e-12);
  assert.equal(t[1], Infinity);
  assert.ok(Number.isNaN(t[2]));
  const seasonal = pf.ageAtLength({ ...PAR, C: 0.3 }, [10, 40]);
  pf.vbgf({ ...PAR, C: 0.3 }, seasonal).forEach((v, i) => assert.ok(Math.abs(v - [10, 40][i]) < 0.01));
});

test("vbgf and ageAtLength: errors", () => {
  const noK = /^Please provide a K parameter in 'param'\.$/;
  for (const f of [pf.vbgf, pf.ageAtLength]) {
    const cases = [
      [{ Linf: 80 }, [1], "InvalidArgument", noK],
      [{ Linf: 80, K: null }, [1], "InvalidArgument", noK],
      [{}, [1], "InvalidArgument", noK],
      // R checks the first age or length before K, and K before Linf
      [{ Linf: 80 }, [], f === pf.vbgf ? "MissingFirstAge" : "MissingFirstLength"],
      [{ Linf: 80 }, [NaN, 1], f === pf.vbgf ? "MissingFirstAge" : "MissingFirstLength"],
      [{ K: 0.5 }, [1], "MissingLinf"],
      [{ Linf: NaN, K: 0.5 }, [1], "MissingLinf"],
      [{ ...PAR, linf: 80 }, [1], "InvalidArgument", /param has no parameter 'linf'/],
      [{ ...PAR, t_anchor: 0.25 }, [1], "InvalidArgument", /param has no parameter 't_anchor'/],
      [{ ...PAR, Winf: 4000 }, [1], "InvalidArgument", /param\.Winf is not ported/],
      [{ ...PAR, C: "0.5" }, [1], "InvalidArgument", /param\.C must be a number/],
      [PAR, "1", "InvalidArgument", /must be a Float64Array or an array of numbers/],
      [PAR, ["1"], "InvalidArgument", /\[0\] must be a number, null or undefined/],
      [[80, 0.5], [1], "InvalidArgument", /param must be an object/],
    ];
    for (const [param, values, kind, message] of cases) {
      throwsKind(() => f(param, values), kind, message);
    }
  }
  throwsKind(() => pf.ageAtLength({ ...PAR, C: NaN }, [1]), "MissingVbgfParameter");
  throwsKind(() => pf.ageAtLength({ ...PAR, D: 0.5 }, [1]), "LookupTableUnsorted");
  throwsKind(() => pf.ageAtLength({ ...PAR, C: 1.5 }, [10, NaN]), "MissingLengthNonMonotonic");
  throwsKind(() => pf.ageAtLength({ ...PAR, C: 0.3, t0: 100 }, [85]), "InvalidLookupTable");
});
