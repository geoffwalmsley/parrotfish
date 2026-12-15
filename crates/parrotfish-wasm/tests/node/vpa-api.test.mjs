// The JavaScript API of vpaAge and vpaLength: the conversions, the defaults (undefined and
// null), the results, R's warnings and messages, and the kind of every error. R parity is in
// vpa.test.mjs.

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
  "warnings",
  "messages",
];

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
});
