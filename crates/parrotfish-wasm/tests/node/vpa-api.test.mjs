// The JavaScript API of vpaAge, vpaLength and lfqRaise: the conversions, the defaults (undefined
// and null), the results, R's warnings and messages, and the kind of every error. R parity is
// in vpa.test.mjs and lfqraise.test.mjs.

import { strict as assert } from "node:assert";
import { test } from "node:test";

import { pf } from "./reference.mjs";

/** Asserts that `f` throws a ParrotfishError of `kind` whose message matches `message`. */
function throwsKind(f, kind, message) {
  assert.throws(f, (e) => {
    assert.equal(e.name, "ParrotfishError");
    assert.equal(e.kind, kind, e.message);
    if (message) assert.match(e.message, message);
    return true;
  });
}

// whiting's first year (TropFishR's data set), and its parameters
const WHITING = { age: ["0", "1", "2", "3", "4", "5", "6", "7+"], catch: [599, 678, 1097, 275, 40, 6, 1, 6] };
const WHITING_PAR = { M: 0.2, a: 0.00984, b: 2.926 };
const MID_LENGTHS = [10, 15, 20, 25, 30, 35, 40, 45, 50, 55];
const CATCH = [50, 400, 900, 800, 500, 300, 150, 60, 20, 5];
const LENGTH = { midLengths: MID_LENGTHS, catch: CATCH };
const LENGTH_PAR = { M: 0.3, a: 1e-5, b: 3, Linf: 65, K: 0.25 };
const NO_UNIT = "You did not specify catch_unit. The Method assumes that catch is provided in numbers!";
const KEYS = [
  "classesNum",
  "catchCohort",
  "catch_numbers",
  "FM_calc",
  "Z",
  "survivors_L1",
  "survivors_L2",
  "annualMeanNr",
  "natLoss",
  "meanBodyWeight",
  "meanBiomassTon",
  "yieldTon",
  "raising",
  "warnings",
  "messages",
];
// test-lfqRaise.R's toy data: two samples, W = 0.01 L^3 kg, so 10 kg and 80 kg per fish and
// sample weights of 100 kg and 40 kg
const TOY_CATCH = { data: [2, 4, 1, 0], shape: [2, 2] };
const TOY_DATES = ["2020-06-01", "2021-06-01"];
const TOY = { midLengths: [10, 20], catch: TOY_CATCH, dates: TOY_DATES };
const TOY_LW = { a: 0.01, b: 3 };

test("vpaAge: the result, R's defaults and R's warning", () => {
  const vpa = pf.vpaAge(WHITING, WHITING_PAR, { terminalE: 0.5 });
  assert.deepEqual(Object.keys(vpa).sort(), [...KEYS].sort());
  assert.deepEqual(Array.from(vpa.classesNum), [0, 1, 2, 3, 4, 5, 6, 7]);
  assert.deepEqual(Array.from(vpa.catchCohort), WHITING.catch);
  for (const key of ["catch_numbers", "FM_calc", "Z", "survivors_L1", "survivors_L2", "annualMeanNr", "natLoss"]) {
    assert.ok(vpa[key] instanceof Float64Array, key);
    assert.equal(vpa[key].length, 8, key);
  }
  assert.ok(Math.abs(vpa.FM_calc[7] - 0.2) < 1e-12);
  assert.equal(vpa.survivors_L2[7], 0);
  assert.equal(vpa.meanBodyWeight, null);
  assert.equal(vpa.meanBiomassTon, null);
  assert.equal(vpa.yieldTon, null);
  assert.equal(vpa.raising, null);
  assert.deepEqual(vpa.warnings, [NO_UNIT]);
  assert.deepEqual(vpa.messages, []);
  // R's defaults, given or left out (null is R's NA)
  const explicit = pf.vpaAge(WHITING, WHITING_PAR, {
    catchColumns: null,
    catchUnit: null,
    catchCorFac: null,
    terminalF: null,
    terminalE: 0.5,
    analysisType: "VPA",
    algorithm: "new",
    plusGroup: true,
    LWUnit: "kg",
    landings: null,
    sampleWeight: null,
    raiseBy: "sample",
  });
  assert.deepEqual(explicit.FM_calc, vpa.FM_calc);
});

test("vpaAge: options, numeric ages and catch matrices", () => {
  const data = { age: new Float64Array([0, 1, 2, 3, 4, 5, 6, 7]), catch: new Float64Array(WHITING.catch) };
  assert.deepEqual(pf.vpaAge(data, WHITING_PAR, { terminalF: 0.4, analysisType: "CA", catchUnit: "'000" }).warnings, []);
  assert.equal(pf.vpaAge(data, WHITING_PAR, { terminalE: 0.5, algorithm: "old", plusGroup: false }).FM_calc.length, 8);
  const raised = pf.vpaAge(data, WHITING_PAR, { terminalE: 0.5, catchCorFac: 2, catchUnit: "'000" });
  assert.deepEqual(Array.from(raised.catch_numbers), WHITING.catch.map((c) => 2000 * c));
  const both = pf.vpaAge(data, WHITING_PAR, { terminalF: 0.4, terminalE: 0.5, catchUnit: "'000" });
  assert.deepEqual(both.warnings, ["Both terminalF and terminalE are provided; terminalE is ignored."]);
  // a matrix (a row per age): columns summed, or the real cohort on the diagonal
  const matrix = { data: [599, 239, 678, 860, 1097, 390], shape: [3, 2] };
  const ages = { age: [0, 1, 2], catch: matrix };
  assert.deepEqual(Array.from(pf.vpaAge(ages, WHITING_PAR, { terminalE: 0.5, catchColumns: [1, 2] }).catch_numbers), [838, 1538, 1487]);
  assert.deepEqual(Array.from(pf.vpaAge(ages, WHITING_PAR, { terminalE: 0.5, catchColumns: 2 }).catch_numbers), [239, 860, 390]);
  const cohort = pf.vpaAge(ages, WHITING_PAR, { terminalE: 0.5 });
  assert.deepEqual(Array.from(cohort.classesNum), [0, 1]);
  assert.deepEqual(Array.from(cohort.catchCohort), [599, 860]);
  assert.match(cohort.warnings[0], /^Age\/length classes and the real cohort/);
  assert.match(cohort.messages[0], /^A catch matrix was provided/);
  // a data frame, { columns }, is a matrix to VPA
  const frame = { age: [0, 1, 2], catch: { columns: [[599, 678, 1097], [239, 860, 390]] } };
  assert.deepEqual(pf.vpaAge(frame, WHITING_PAR, { terminalE: 0.5 }).FM_calc, cohort.FM_calc);
});

test("vpaAge and vpaLength: par", () => {
  const vpa = pf.vpaAge(WHITING, WHITING_PAR, { terminalE: 0.5 });
  const elefan = { ...WHITING_PAR, Linf: 50, K: 0.3, t0: 0, C: 0, ts: 0, tAnchor: 0.4, phiL: 2.9 };
  assert.deepEqual(pf.vpaAge(WHITING, elefan, { terminalE: 0.5 }).FM_calc, vpa.FM_calc);
  const perAge = pf.vpaAge(WHITING, { ...WHITING_PAR, M: new Float64Array(8).fill(0.2) }, { terminalE: 0.5 });
  assert.deepEqual(perAge.FM_calc, vpa.FM_calc);
  const first = pf.vpaAge(WHITING, { ...WHITING_PAR, M: [0.2, 0.5] }, { terminalE: 0.5 });
  assert.deepEqual(first.FM_calc, vpa.FM_calc);
  assert.deepEqual(first.messages, [
    "The number of natural mortality values does not correspond to the number of length classes. \nOnly the first value will be used.",
  ]);
  throwsKind(() => pf.vpaAge(WHITING, { ...WHITING_PAR, Minf: 1 }, { terminalE: 0.5 }), "InvalidArgument", /no parameter 'Minf'; VPA reads M, a, b, Linf, K/);
  throwsKind(() => pf.vpaAge(WHITING, { ...WHITING_PAR, a: "x" }, { terminalE: 0.5 }), "InvalidArgument", /par\.a must be a number/);
  throwsKind(() => pf.vpaAge(WHITING, [0.2], { terminalE: 0.5 }), "InvalidArgument", /par must be an object/);
  // left out or null is R's NULL: VPA stops
  throwsKind(() => pf.vpaAge(WHITING, { ...WHITING_PAR, M: null }, { terminalE: 0.5 }), "VpaMissingM");
  throwsKind(() => pf.vpaAge(WHITING, { M: 0.2, a: 0.01 }, { terminalE: 0.5 }), "VpaMissingLengthWeight");
  throwsKind(() => pf.vpaLength(LENGTH, { ...LENGTH_PAR, Linf: null }, { terminalE: 0.5 }), "VpaMissingLinf");
  throwsKind(() => pf.vpaLength(LENGTH, { ...LENGTH_PAR, K: undefined }, { terminalE: 0.5 }), "VpaMissingK");
});

test("vpaLength: the result, an LfqData and catchColumns", () => {
  const vpa = pf.vpaLength(LENGTH, LENGTH_PAR, { terminalE: 0.5, catchUnit: "'000" });
  assert.deepEqual(Object.keys(vpa).sort(), [...KEYS].sort());
  assert.deepEqual(Array.from(vpa.classesNum), MID_LENGTHS);
  assert.equal(vpa.catchCohort, null);
  assert.deepEqual(Array.from(vpa.catch_numbers), CATCH.map((c) => 1000 * c));
  for (const key of ["meanBodyWeight", "meanBiomassTon", "yieldTon"]) {
    assert.ok(vpa[key] instanceof Float64Array, key);
    assert.equal(vpa[key].length, MID_LENGTHS.length);
  }
  assert.deepEqual(vpa.warnings, []);
  const jones = pf.vpaLength(LENGTH, LENGTH_PAR, { terminalF: 0.5, analysisType: "CA", LWUnit: "g" });
  assert.deepEqual(jones.warnings, [NO_UNIT]);
  jones.meanBodyWeight.forEach((w, i) => assert.ok(Math.abs(w - vpa.meanBodyWeight[i] / 1000) <= 1e-15 * w));

  const data = MID_LENGTHS.flatMap((_, i) => [CATCH[i], 2 * CATCH[i]]);
  const lfq = pf.LfqData.fromArrays({ midLengths: MID_LENGTHS, dates: ["2024-01-15", "2025-01-15"], catch: { data, shape: [10, 2] } });
  try {
    throwsKind(() => pf.vpaLength(lfq, LENGTH_PAR, { terminalE: 0.5 }), "VpaCatchMatrixWithoutColumns");
    const second = pf.vpaLength(lfq, LENGTH_PAR, { terminalE: 0.5, catchColumns: 2 });
    const doubled = pf.vpaLength({ midLengths: MID_LENGTHS, catch: CATCH.map((c) => 2 * c) }, LENGTH_PAR, { terminalE: 0.5 });
    assert.deepEqual(second.FM_calc, doubled.FM_calc);
    assert.deepEqual(Array.from(pf.vpaLength(lfq, LENGTH_PAR, { terminalE: 0.5, catchColumns: [1, 2] }).catch_numbers), CATCH.map((c) => 3 * c));
    throwsKind(() => pf.vpaLength(lfq, LENGTH_PAR, { terminalE: 0.5, catchColumns: 3 }), "InvalidCatchColumn");
    throwsKind(() => pf.vpaLength(lfq, LENGTH_PAR, { terminalE: 0.5, catchColumns: 0 }), "InvalidArgument", /at least 1/);
    // the LfqData is not consumed
    assert.equal(lfq.toArrays().midLengths.length, 10);
  } finally {
    lfq.free();
  }
});

test("vpaLength: classes above Linf warn and print, as R", () => {
  const vpa = pf.vpaLength(LENGTH, { ...LENGTH_PAR, Linf: 50 }, { terminalE: 0.5, plusGroup: false });
  assert.ok(vpa.warnings.includes("NaNs produced"));
  assert.deepEqual(vpa.messages, [
    "Upper limit of last length class is larger than Linf, \nconsider creating lower plus group or set the argument plus_group = TRUE.",
  ]);
});

test("vpaAge and vpaLength: R's stops as their kinds", () => {
  throwsKind(() => pf.vpaAge(WHITING, WHITING_PAR), "VpaNoTerminal");
  throwsKind(() => pf.vpaAge(WHITING, WHITING_PAR, {}), "VpaNoTerminal");
  throwsKind(() => pf.vpaAge(WHITING, WHITING_PAR, { terminalF: 0 }), "VpaTerminalFNotPositive");
  throwsKind(() => pf.vpaAge(WHITING, WHITING_PAR, { terminalE: 1 }), "VpaTerminalEOutOfRange");
  throwsKind(() => pf.vpaAge(WHITING, WHITING_PAR, { terminalF: Infinity }), "VpaTerminalNotFinite", /^terminalF has to be a finite number$/);
  throwsKind(() => pf.vpaAge(WHITING, WHITING_PAR, { terminalE: 0.5, catchColumns: 1 }), "CatchColumnsWithVector");
  throwsKind(() => pf.vpaAge(WHITING, WHITING_PAR, { terminalE: 0.5, catchUnit: "kg" }), "VpaCatchInWeightForAges");
  throwsKind(() => pf.vpaAge(WHITING, WHITING_PAR, { terminalE: 0.5, catchUnit: "pounds" }), "UnknownCatchUnit", /^catch_unit pounds is not known$/);
  throwsKind(() => pf.vpaAge({ age: [1, 2], catch: [NaN, NaN] }, WHITING_PAR, { terminalE: 0.5 }), "VpaNoCatch");
  throwsKind(() => pf.vpaAge({ age: [1], catch: [5] }, WHITING_PAR, { terminalE: 0.5, catchUnit: "'000" }), "VpaOneClass");
  throwsKind(() => pf.vpaAge({ age: [1, 2], catch: [5] }, WHITING_PAR, { terminalE: 0.5 }), "CatchLengthMismatch");
  throwsKind(() => pf.vpaLength({ midLengths: [10], catch: [5] }, LENGTH_PAR, { terminalE: 0.5, plusGroup: false }), "VpaMissingCondition");
});

test("vpaAge and vpaLength: invalid arguments", () => {
  throwsKind(() => pf.vpaAge(WHITING, WHITING_PAR, { terminalE: 0.5, analysisType: "vpa" }), "InvalidArgument", /analysisType must be "VPA" or "CA"/);
  throwsKind(() => pf.vpaAge(WHITING, WHITING_PAR, { terminalE: 0.5, algorithm: "brent" }), "InvalidArgument", /algorithm must be "new" or "old"/);
  throwsKind(() => pf.vpaLength(LENGTH, LENGTH_PAR, { terminalE: 0.5, LWUnit: "t" }), "InvalidArgument", /LWUnit must be "kg" or "g"/);
  throwsKind(() => pf.vpaLength(LENGTH, LENGTH_PAR, { terminalE: 0.5, LWUnit: "" }), "InvalidArgument", /LWUnit must be "kg" or "g"/);
  // lwUnitA's match.arg(LW_unit, c("kg", "g")): "k" is "kg"
  assert.deepEqual(
    pf.vpaLength(LENGTH, LENGTH_PAR, { terminalE: 0.5, LWUnit: "k" }).meanBodyWeight,
    pf.vpaLength(LENGTH, LENGTH_PAR, { terminalE: 0.5, LWUnit: "kg" }).meanBodyWeight,
  );
  throwsKind(() => pf.vpaLength(LENGTH, LENGTH_PAR, { terminalE: 0.5, lw_unit: "g" }), "InvalidArgument", /has no option 'lw_unit'/);
  throwsKind(() => pf.vpaLength(LENGTH, LENGTH_PAR, { terminalE: 0.5, plusGroup: 1 }), "InvalidArgument", /plusGroup must be true or false/);
  throwsKind(() => pf.vpaLength(LENGTH, LENGTH_PAR, { terminalE: "0.5" }), "InvalidArgument", /terminalE must be a number/);
  throwsKind(() => pf.vpaLength(LENGTH, LENGTH_PAR, { terminalE: 0.5, catchUnit: 1000 }), "InvalidArgument", /catchUnit must be a string/);
  throwsKind(() => pf.vpaAge({ age: [1, 2] }, WHITING_PAR, { terminalE: 0.5 }), "InvalidArgument", /data\.catch is missing/);
  throwsKind(() => pf.vpaAge(LENGTH, WHITING_PAR, { terminalE: 0.5 }), "InvalidArgument", /has no option 'midLengths'/);
  // vpaLength's data may have the dates; vpaAge's has none
  throwsKind(() => pf.vpaLength({ ...LENGTH, date: [] }, LENGTH_PAR, { terminalE: 0.5 }), "InvalidArgument", /has no option 'date'; the options are midLengths, catch, dates/);
  throwsKind(() => pf.vpaAge({ ...WHITING, dates: [] }, WHITING_PAR, { terminalE: 0.5 }), "InvalidArgument", /has no option 'dates'/);
  throwsKind(() => pf.vpaLength({ ...LENGTH, dates: ["2024-01"] }, LENGTH_PAR, { terminalE: 0.5 }), "InvalidArgument", /data\.dates\[0\]: '2024-01' is not a date/);
});

// ---- lfqRaise ----------------------------------------------------------------------------------

test("lfqRaise: the result and R's defaults", () => {
  const raised = pf.lfqRaise(TOY, [1000, 200], TOY_LW);
  assert.deepEqual(Object.keys(raised).sort(), ["catch", "raising"]);
  assert.ok(raised.catch.data instanceof Float64Array);
  assert.deepEqual(raised.catch, { data: Float64Array.of(20, 20, 10, 0), shape: [2, 2] });
  assert.deepEqual(raised.raising, {
    by: "sample",
    group: TOY_DATES,
    landings: Float64Array.of(1000, 200),
    sampleWeight: Float64Array.of(100, 40),
    estimated: true,
    factor: Float64Array.of(10, 5),
  });
  // R's defaults, given (null is R's NULL)
  const explicit = pf.lfqRaise(TOY, new Float64Array([1000, 200]), { sampleWeight: null, by: "sample", ...TOY_LW, LWUnit: "kg" });
  assert.deepEqual(explicit, raised);
  // the data is the caller's
  assert.deepEqual(TOY_CATCH.data, [2, 4, 1, 0]);
});

test("lfqRaise: the data", () => {
  const expected = pf.lfqRaise(TOY, [1000, 200], TOY_LW);
  // an LfqData, with its dates, not consumed
  const lfq = pf.LfqData.fromArrays(TOY);
  try {
    assert.deepEqual(pf.lfqRaise(lfq, [1000, 200], TOY_LW), expected);
    assert.equal(lfq.nSamples, 2);
  } finally {
    lfq.free();
  }
  // dates left out, null, or not one per sample: the samples are named by their numbers
  const noDates = { midLengths: [10, 20], catch: TOY_CATCH };
  for (const data of [noDates, { ...noDates, dates: null }, { ...noDates, dates: TOY_DATES.slice(0, 1) }]) {
    assert.deepEqual(pf.lfqRaise(data, [1000, 200], TOY_LW).raising.group, ["1", "2"]);
  }
  // a catch vector (one sample) stays a vector, and a number is one value
  const vector = pf.lfqRaise({ midLengths: [10, 20], catch: [2, 1] }, 1000, TOY_LW);
  assert.deepEqual(vector.catch, Float64Array.of(20, 10));
  assert.deepEqual(vector.raising.group, ["1"]);
  // a data frame, { columns }, becomes a matrix
  const frame = pf.lfqRaise({ ...noDates, catch: { columns: [[2, 1], [4, 0]] } }, [1000, 200], TOY_LW);
  assert.deepEqual(frame.catch, expected.catch);
  throwsKind(() => pf.lfqRaise({ ...TOY, par: TOY_LW }, [1000, 200]), "InvalidArgument", /has no option 'par'; the options are midLengths, catch, dates/);
  throwsKind(() => pf.lfqRaise({ ...noDates, dates: ["2020-06"] }, [1000, 200], TOY_LW), "InvalidArgument", /data\.dates\[0\]: '2020-06' is not a date/);
  throwsKind(() => pf.lfqRaise({ ...noDates, dates: "2020-06-01" }, [1000, 200], TOY_LW), "InvalidArgument", /data\.dates must be an array of strings/);
  throwsKind(() => pf.lfqRaise([2, 1], [1000, 200], TOY_LW), "InvalidArgument", /data must be an object/);
});

test("lfqRaise: named landings", () => {
  // R's c("2021" = 1000, "2020" = 400): by year, matched to the years by name
  const data = { ...TOY, dates: ["2021-03-01", "2020-06-01"] };
  for (const landings of [{ 2021: 1000, 2020: 400 }, { "2020": 400, "2021": 1000 }, [400, 1000], new Float64Array([400, 1000])]) {
    const { raising } = pf.lfqRaise(data, landings, { by: "year", ...TOY_LW });
    assert.equal(raising.by, "year");
    assert.deepEqual(raising.group, ["2020", "2021"]);
    assert.deepEqual(Array.from(raising.landings), [400, 1000]);
    assert.deepEqual(Array.from(raising.sampleWeight), [40, 100]);
    assert.deepEqual(Array.from(raising.factor), [10, 10]);
  }
  // by sample the names are ignored: the values in the order of the keys
  assert.deepEqual(Array.from(pf.lfqRaise(TOY, { b: 1000, a: 200 }, TOY_LW).raising.landings), [1000, 200]);
  throwsKind(() => pf.lfqRaise(data, { 2019: 1, 2020: 2 }, { by: "year", ...TOY_LW }), "RaiseNamesNotYears", /^the names of landings do not match the years of the data \(2020, 2021\)$/);
  // null and undefined are R's NA
  throwsKind(() => pf.lfqRaise(data, { 2020: null, 2021: 1000 }, { by: "year", ...TOY_LW }), "RaiseNotFinite", /^landings has to be finite and >= 0$/);
  throwsKind(() => pf.lfqRaise(TOY, [1000, undefined], TOY_LW), "RaiseNotFinite");
  throwsKind(() => pf.lfqRaise(TOY, { a: "x", b: 1 }, TOY_LW), "InvalidArgument", /landings\.a must be a number, null or undefined/);
  throwsKind(() => pf.lfqRaise(TOY, "1000", TOY_LW), "InvalidArgument", /landings must be a number, a Float64Array, an array of numbers, or an object/);
  throwsKind(() => pf.lfqRaise(TOY, new Int32Array([1000, 200]), TOY_LW), "InvalidArgument", /landings must be a Float64Array or an array of numbers/);
  throwsKind(() => pf.lfqRaise(TOY, undefined, TOY_LW), "InvalidArgument", /landings must be a number/);
});

test("lfqRaise: sampleWeight and LWUnit", () => {
  // measured weights: a, b and LWUnit are not read, as R reads them only to estimate
  const measured = pf.lfqRaise(TOY, [1000, 200], { sampleWeight: [50, 40] });
  assert.equal(measured.raising.estimated, false);
  assert.deepEqual(Array.from(measured.raising.factor), [20, 5]);
  assert.deepEqual(pf.lfqRaise(TOY, [1000, 200], { sampleWeight: [50, 40], LWUnit: "lb" }), measured);
  const named = pf.lfqRaise(TOY, { 2020: 1000, 2021: 200 }, { sampleWeight: { 2021: 40, 2020: 50 }, by: "year" });
  assert.deepEqual(Array.from(named.raising.sampleWeight), [50, 40]);
  // a in g is divided by 1000; "k" is R's prefix of "kg"
  assert.deepEqual(Array.from(pf.lfqRaise(TOY, [1000, 200], { a: 10, b: 3, LWUnit: "g" }).raising.factor), [10, 5]);
  assert.deepEqual(Array.from(pf.lfqRaise(TOY, [1000, 200], { ...TOY_LW, LWUnit: "k" }).raising.factor), [10, 5]);
  throwsKind(() => pf.lfqRaise(TOY, [1000, 200], { ...TOY_LW, LWUnit: "lb" }), "InvalidArgument", /LWUnit must be "kg" or "g"/);
  throwsKind(() => pf.lfqRaise(TOY, [1000, 200], { ...TOY_LW, sample_weight: [50, 40] }), "InvalidArgument", /lfqRaise's options has no option 'sample_weight'; the options are sampleWeight, by, a, b, LWUnit/);
  throwsKind(() => pf.lfqRaise(TOY, [1000, 200], { a: "0.01", b: 3 }), "InvalidArgument", /options\.a must be a number/);
  throwsKind(() => pf.lfqRaise(TOY, [1000, 200], { ...TOY_LW, by: 1 }), "InvalidArgument", /options\.by must be a string/);
});

test("lfqRaise: R's stops as their kinds", () => {
  throwsKind(() => pf.lfqRaise(TOY, [1000, 200], { ...TOY_LW, by: "y" }), "UnknownRaiseBy", /^by must be "sample" or "year", got "y"$/);
  throwsKind(() => pf.lfqRaise({ ...TOY, midLengths: [10, 20, 30] }, [1000, 200], TOY_LW), "RaiseRowsMismatch");
  const noDates = { midLengths: [10, 20], catch: TOY_CATCH };
  throwsKind(() => pf.lfqRaise(noDates, [1000, 200], { ...TOY_LW, by: "year" }), "RaiseByYearWithoutDates");
  throwsKind(() => pf.lfqRaise(TOY, 1000, TOY_LW), "RaiseWrongLength", /^landings has to have one value per sample \(2\), but has 1$/);
  throwsKind(() => pf.lfqRaise(TOY, [1000, 200], { sampleWeight: [50, 40, 30] }), "RaiseWrongLength", /^sampleWeight has to have one value per sample/);
  throwsKind(() => pf.lfqRaise(TOY, [1000, NaN], TOY_LW), "RaiseNotFinite");
  throwsKind(() => pf.lfqRaise(TOY, [1000, 200]), "RaiseMissingLengthWeight");
  throwsKind(() => pf.lfqRaise(TOY, [1000, 200], { a: 0.01 }), "RaiseMissingLengthWeight");
  const empty = { ...TOY, catch: { data: [2, 0, 1, 0], shape: [2, 2] } };
  throwsKind(() => pf.lfqRaise(empty, [1000, 200], TOY_LW), "RaiseNoFish", /cannot be raised: 2021-06-01$/);
});

// ---- VPA with landings -------------------------------------------------------------------------

/** Two samples, the second twice the first, as an LfqData's arrays. */
const samples = (dates) => ({
  midLengths: MID_LENGTHS,
  dates,
  catch: { data: MID_LENGTHS.flatMap((_, i) => [CATCH[i], 2 * CATCH[i]]), shape: [10, 2] },
});

test("vpaLength: landings raise the samples of a year to a catch vector", () => {
  const arrays = samples(["2024-03-15", "2024-09-15"]);
  const lfq = pf.LfqData.fromArrays(arrays);
  try {
    // no catchColumns, and no warning for the catchUnit (the raised catch is in numbers)
    const vpa = pf.vpaLength(lfq, LENGTH_PAR, { terminalE: 0.5, landings: [3000, 9000] });
    assert.deepEqual(Object.keys(vpa).sort(), [...KEYS].sort());
    assert.deepEqual(vpa.warnings, []);
    assert.equal(vpa.raising.by, "sample");
    assert.deepEqual(vpa.raising.group, arrays.dates);
    assert.equal(vpa.raising.estimated, true);
    assert.deepEqual(Array.from(vpa.raising.landings), [3000, 9000]);
    // lfqRaise's table, and its raised catch summed over the year
    const raised = pf.lfqRaise(lfq, [3000, 9000], { a: LENGTH_PAR.a, b: LENGTH_PAR.b });
    assert.deepEqual(vpa.raising, raised.raising);
    vpa.catch_numbers.forEach((c, i) => {
      const sum = raised.catch.data[2 * i] + raised.catch.data[2 * i + 1];
      assert.ok(Math.abs(c - sum) <= 1e-15 * sum, `catch_numbers[${i}]`);
    });
    // the object's dates do the same; without them the raised samples stay columns
    assert.deepEqual(pf.vpaLength(arrays, LENGTH_PAR, { terminalE: 0.5, landings: [3000, 9000] }).FM_calc, vpa.FM_calc);
    const noDates = { midLengths: arrays.midLengths, catch: arrays.catch };
    throwsKind(() => pf.vpaLength(noDates, LENGTH_PAR, { terminalE: 0.5, landings: [3000, 9000] }), "VpaCatchMatrixWithoutColumns");
    const second = pf.vpaLength(noDates, LENGTH_PAR, { terminalE: 0.5, landings: [3000, 9000], catchColumns: 2 });
    assert.deepEqual(second.raising.group, ["1", "2"]);
    assert.deepEqual(Array.from(second.catch_numbers), MID_LENGTHS.map((_, i) => raised.catch.data[2 * i + 1]));
  } finally {
    lfq.free();
  }
});

test("vpaLength: landings by year, sampleWeight and LWUnit", () => {
  const arrays = samples(["2024-03-15", "2025-09-15"]);
  // two years: a column per year, and named landings in another order
  const byYear = pf.vpaLength(arrays, LENGTH_PAR, { terminalE: 0.5, landings: { 2025: 9000, 2024: 3000 }, raiseBy: "year", catchColumns: [1, 2] });
  assert.equal(byYear.raising.by, "year");
  assert.deepEqual(byYear.raising.group, ["2024", "2025"]);
  assert.deepEqual(Array.from(byYear.raising.landings), [3000, 9000]);
  const measured = pf.vpaLength(arrays, LENGTH_PAR, { terminalE: 0.5, landings: [3000, 9000], sampleWeight: [30, 45], catchColumns: 1 });
  assert.equal(measured.raising.estimated, false);
  assert.deepEqual(Array.from(measured.raising.factor), [100, 200]);
  assert.deepEqual(Array.from(measured.catch_numbers), CATCH.map((c) => 100 * c));
  // a in g: the weights are estimated with a in kg, as VPA's lwUnitA gives lfqRaise
  const kg = pf.vpaLength(arrays, LENGTH_PAR, { terminalE: 0.5, landings: [3000, 9000], catchColumns: 1 });
  const g = pf.vpaLength(arrays, { ...LENGTH_PAR, a: 1000 * LENGTH_PAR.a }, { terminalE: 0.5, landings: [3000, 9000], catchColumns: 1, LWUnit: "g" });
  g.raising.factor.forEach((f, i) => assert.ok(Math.abs(f - kg.raising.factor[i]) <= 1e-14 * f));
});

test("vpaAge and vpaLength: landings' stops and arguments", () => {
  const arrays = samples(["2024-03-15", "2024-09-15"]);
  throwsKind(() => pf.vpaLength(arrays, LENGTH_PAR, { terminalE: 0.5, landings: [3000, 9000], catchUnit: "kg" }), "VpaLandingsWithCatchUnit");
  throwsKind(() => pf.vpaLength(arrays, LENGTH_PAR, { terminalE: 0.5, landings: 3000 }), "RaiseWrongLength", /^landings has to have one value per sample \(2\), but has 1$/);
  throwsKind(() => pf.vpaLength(arrays, LENGTH_PAR, { terminalE: 0.5, landings: [3000, 9000], raiseBy: "month" }), "UnknownRaiseBy");
  throwsKind(() => pf.vpaLength(arrays, LENGTH_PAR, { terminalE: 0.5, landings: "3000" }), "InvalidArgument", /options\.landings must be a number/);
  throwsKind(() => pf.vpaLength(arrays, LENGTH_PAR, { terminalE: 0.5, landings: [3000, 9000], sampleWeight: { a: "x" } }), "InvalidArgument", /options\.sampleWeight\.a must be a number/);
  // landings raise length data only: age data stop, after the terminal values are checked
  throwsKind(() => pf.vpaAge(WHITING, WHITING_PAR, { terminalE: 0.5, landings: 1 }), "VpaLandingsForAges");
  throwsKind(() => pf.vpaAge(WHITING, WHITING_PAR, { landings: 1 }), "VpaNoTerminal");
  // without landings, R does not read sampleWeight and raiseBy
  const vpa = pf.vpaLength(LENGTH, LENGTH_PAR, { terminalE: 0.5 });
  const unread = pf.vpaLength(LENGTH, LENGTH_PAR, { terminalE: 0.5, landings: null, sampleWeight: "not read", raiseBy: "month" });
  assert.deepEqual(unread.FM_calc, vpa.FM_calc);
  assert.equal(unread.raising, null);
});
