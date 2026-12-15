// The JavaScript API of mEmpirical, catchCurve, catchCurveAge, zBevertonHolt, zBevertonHoltAge and
// powellWetherall: the conversions, the defaults (undefined and null), the options, the results'
// keys and the kind of every error. R parity is in mortality.test.mjs.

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

const MID_LENGTHS = Array.from({ length: 20 }, (_, i) => 10.5 + i);
const CATCH = MID_LENGTHS.map((l) => Math.round(1e4 * Math.exp(-0.3 * l)));
const PAR = { Linf: 40, K: 0.5 };
const DATA = { midLengths: MID_LENGTHS, catch: CATCH };
const AGES = { age: [1, 2, 3, 4, 5, 6], catch: [800, 1200, 600, 300, 140, 70] };

// ---- mEmpirical -----------------------------------------------------------------------------

test("mEmpirical: R's example", () => {
  const m = pf.mEmpirical(["Pauly_Linf", "Hoenig"], { Linf: 80, K_l: 0.5, temp: 25, tmax: 30 });
  assert.deepEqual(Object.keys(m), ["names", "M"]);
  assert.deepEqual(m.names, [
    "Hoenig (1983) - Joint Equation",
    "Hoenig (1983) - Fish Equation",
    "Pauly (1980) - Length Equation",
  ]);
  assert.ok(m.M instanceof Float64Array);
  assert.deepEqual(Array.from(m.M), [0.15, 0.139, 0.819]);
});

test("mEmpirical: a name or an array, null and NaN, duplicates, Gislason, schooling", () => {
  assert.deepEqual(pf.mEmpirical("Then_tmax", { tmax: 20 }), pf.mEmpirical(["Then_tmax"], { tmax: 20 }));
  assert.deepEqual(pf.mEmpirical([], undefined), { names: [], M: new Float64Array() });
  assert.ok(Number.isNaN(pf.mEmpirical("Then_growth", { Linf: NaN, K_l: 0.5 }).M[0]));
  throwsKind(() => pf.mEmpirical("Then_growth", { Linf: null, K_l: 0.5 }), "MissingMortalityInput", /^Then_growth requires Linf and K_l$/);
  throwsKind(() => pf.mEmpirical("Hoenig", null), "MissingMortalityInput", /Hoenig requires tmax/);
  const dup = pf.mEmpirical(["GundersonDygert", "Roff", "Roff"], { GSI: 0.08, K_l: 0.6, tm50: 2 });
  assert.deepEqual(dup.names, ["Gunderson and Dygert (1988)", "Roff (1984)", null]);
  assert.ok(Number.isNaN(dup.M[0]) && Number.isNaN(dup.M[2]));
  const g = pf.mEmpirical(["Hoenig", "Gislason"], { tmax: 10, Linf: 80, K_l: 0.5, Bl: [10, 20] });
  assert.deepEqual(Object.keys(g), ["Bl", "Ml"]);
  assert.deepEqual(Array.from(g.Ml), [11.703, 3.834]);
  assert.deepEqual(Array.from(pf.mEmpirical("Gislason", { Linf: 80, K_l: 0.5, Bl: 10 }).Ml), [11.703]);
  const plain = pf.mEmpirical("Pauly_Linf", { Linf: 80, K_l: 0.5, temp: 25 }).M[0];
  const schooling = pf.mEmpirical("Pauly_Linf", { Linf: 80, K_l: 0.5, temp: 25, schooling: true }).M[0];
  assert.equal(schooling, plain * 0.8);
});

test("mEmpirical: invalid arguments", () => {
  throwsKind(() => pf.mEmpirical("Pauly", { Linf: 80 }), "InvalidArgument", /unknown method 'Pauly'; the methods are/);
  throwsKind(() => pf.mEmpirical(["Hoenig", 3], { tmax: 10 }), "InvalidArgument", /method must be/);
  throwsKind(() => pf.mEmpirical(3, { tmax: 10 }), "InvalidArgument", /method must be/);
  throwsKind(() => pf.mEmpirical("Hoenig", { tmax: "old" }), "InvalidArgument", /tmax must be a number/);
  throwsKind(() => pf.mEmpirical("Hoenig", { Tmax: 10 }), "InvalidArgument", /has no option 'Tmax'/);
  throwsKind(() => pf.mEmpirical("Hoenig", { tmax: 10, schooling: 1 }), "InvalidArgument", /schooling must be true or false/);
});

// ---- catchCurve -----------------------------------------------------------------------------

test("catchCurve: the result", () => {
  const cc = pf.catchCurve(DATA, PAR, { regInt: [5, 15] });
  assert.deepEqual(Object.keys(cc), ["x", "y", "lines", "ogive", "rebinned"]);
  assert.ok(cc.x instanceof Float64Array && cc.y instanceof Float64Array);
  assert.equal(cc.x.length, 20);
  assert.equal(cc.ogive, null);
  assert.equal(cc.rebinned, null);
  const [line] = cc.lines;
  assert.deepEqual(Object.keys(line), [
    "regInt",
    "intercept",
    "slope",
    "seSlope",
    "rSquared",
    "dfResidual",
    "Z",
    "se",
    "confidenceInt",
    "FM",
  ]);
  assert.deepEqual(line.regInt, [5, 15]);
  assert.equal(line.dfResidual, 9);
  assert.equal(line.Z, Math.abs(line.slope));
  assert.ok(line.confidenceInt[0] < line.Z && line.Z < line.confidenceInt[1]);
  assert.equal(line.FM, null);
  // a plain object: it can be posted to a worker
  assert.deepEqual(structuredClone(cc), cc);
});

test("catchCurve: points count from 1, in either order; several lines", () => {
  const a = pf.catchCurve(DATA, PAR, { regInt: [5, 15] });
  assert.deepEqual(pf.catchCurve(DATA, PAR, { regInt: [[15, 5]] }).lines, a.lines);
  assert.deepEqual(pf.catchCurve({ midLengths: Float64Array.from(MID_LENGTHS), catch: Float64Array.from(CATCH) }, PAR, { regInt: [5, 15] }), a);
  const two = pf.catchCurve(DATA, PAR, { regInt: [[2, 7], [5, 15]] });
  assert.deepEqual(two.lines.map((l) => l.regInt), [[2, 7], [5, 15]]);
  assert.deepEqual(two.lines[1], a.lines[0]);
  throwsKind(() => pf.catchCurve(DATA, PAR, { regInt: [0, 5] }), "InvalidArgument", /counted from 1/);
  throwsKind(() => pf.catchCurve(DATA, PAR, { regInt: [2.5, 5] }), "InvalidArgument", /counted from 1/);
  throwsKind(() => pf.catchCurve(DATA, PAR, { regInt: [5, 21] }), "InvalidRegressionPoints", /between 1 and 20$/);
  throwsKind(() => pf.catchCurve(DATA, PAR, { regInt: [1, 2, 3] }), "InvalidArgument", /regInt must be/);
  throwsKind(() => pf.catchCurve(DATA, PAR, { regInt: 5 }), "InvalidArgument", /regInt must be/);
  throwsKind(() => pf.catchCurve(DATA, PAR, { regInt: [] }), "NoRegressionLine");
});

test("catchCurve: regInt or auto, not both", () => {
  for (const options of [undefined, null, {}, { regInt: null }, { auto: false }]) {
    throwsKind(() => pf.catchCurve(DATA, PAR, options), "InvalidArgument", /choose the points/);
  }
  throwsKind(() => pf.catchCurve(DATA, PAR, { regInt: [5, 15], auto: true }), "InvalidArgument", /not both/);
  assert.equal(pf.catchCurve(DATA, PAR, { auto: true }).lines.length, 1);
});

test("catchCurve: par", () => {
  const plain = pf.catchCurve(DATA, PAR, { regInt: [5, 15] }).lines;
  const fit = { Linf: 40, K: 0.5, tAnchor: 0.3, C: 0, ts: 0, phiL: 2.9 };
  assert.deepEqual(pf.catchCurve(DATA, fit, { regInt: [5, 15] }).lines, plain);
  assert.deepEqual(pf.catchCurve(DATA, { ...PAR, t0: null, C: undefined }, { regInt: [5, 15] }).lines, plain);
  throwsKind(() => pf.catchCurve(DATA, { K: 0.5 }, { regInt: [5, 15] }), "MissingGrowthParameters");
  throwsKind(() => pf.catchCurve(DATA, { Linf: 40, K: null }, { regInt: [5, 15] }), "MissingGrowthParameters");
  throwsKind(() => pf.catchCurve(DATA, { linf: 40, K: 0.5 }, { regInt: [5, 15] }), "InvalidArgument", /no parameter 'linf'/);
  throwsKind(() => pf.catchCurve(DATA, { ...PAR, D: 1 }, { regInt: [5, 15] }), "InvalidArgument", /no parameter 'D'/);
  throwsKind(() => pf.catchCurve(DATA, { Linf: 40, K: "fast" }, { regInt: [5, 15] }), "InvalidArgument", /par.K must be a number/);
  throwsKind(() => pf.catchCurve(DATA, null, { regInt: [5, 15] }), "InvalidArgument", /par must be an object/);
});

test("catchCurve: M, cumulative, the ogive", () => {
  const line = pf.catchCurve(DATA, PAR, { regInt: [5, 15], M: 0.4 }).lines[0];
  assert.equal(line.FM, line.Z - 0.4);
  const cum = pf.catchCurve(DATA, PAR, { regInt: [5, 15], cumulative: true }).lines[0];
  assert.equal(cum.Z, Math.abs(cum.slope) * 0.5);
  const selected = CATCH.map((c, i) => c / (1 + Math.exp(-(MID_LENGTHS[i] - 13))));
  const { ogive } = pf.catchCurve({ midLengths: MID_LENGTHS, catch: selected }, PAR, { regInt: [5, 15], calcOgive: true });
  assert.deepEqual(Object.keys(ogive), ["intercept", "T1", "T2", "Sobs", "ln_1_S_1", "Sest", "t50", "t75", "t95", "L50", "L75", "L95", "warning"]);
  assert.equal(ogive.warning, null);
  assert.equal(ogive.Sobs.length, 4);
  assert.equal(ogive.Sest.length, 20);
  assert.ok(0 < ogive.L50 && ogive.L50 < ogive.L75 && ogive.L75 < ogive.L95 && ogive.L95 < 40);
  throwsKind(() => pf.catchCurve(DATA, PAR, { regInt: [5, 15], calcOgive: true, cumulative: true }), "OgiveWithCumulative");
  // one point before the line: R warns that the ogive could not be estimated, and the
  // selection parameters are NaN
  const one = pf.catchCurve({ midLengths: MID_LENGTHS, catch: selected }, PAR, { regInt: [2, 15], calcOgive: true }).ogive;
  assert.match(one.warning, /^The selection ogive could not be estimated/);
  assert.ok(Number.isNaN(one.t50) && Number.isNaN(one.L50));
  throwsKind(() => pf.catchCurve(DATA, PAR, { regInt: [5, 15], cumulative: 1 }), "InvalidArgument", /cumulative must be true or false/);
  throwsKind(() => pf.catchCurve(DATA, PAR, { regInt: [5, 15], calc_ogive: true }), "InvalidArgument", /has no option 'calc_ogive'/);
});

test("catchCurve: LfqData, matrices and data frames", () => {
  const dates = ["2024-01-15", "2024-04-15", "2024-07-15"];
  const data = MID_LENGTHS.flatMap((_, i) => [CATCH[i], 2 * CATCH[i], CATCH[i] + 1]);
  const lfq = pf.LfqData.fromArrays({ midLengths: MID_LENGTHS, dates, catch: { data, shape: [20, 3] } });
  const a = pf.catchCurve(lfq, PAR, { catchColumns: 2, regInt: [5, 15] });
  assert.equal(lfq.nSamples, 3, "the LfqData is still the caller's");
  const matrix = { midLengths: MID_LENGTHS, catch: { data, shape: [20, 3] } };
  assert.deepEqual(pf.catchCurve(matrix, PAR, { catchColumns: [2], regInt: [5, 15] }), a);
  const frame = { midLengths: MID_LENGTHS, catch: { columns: [CATCH, CATCH.map((c) => 2 * c), CATCH.map((c) => c + 1)] } };
  assert.deepEqual(pf.catchCurve(frame, PAR, { catchColumns: 2, regInt: [5, 15] }), a);
  assert.deepEqual(pf.catchCurve({ midLengths: MID_LENGTHS, catch: CATCH.map((c) => 2 * c) }, PAR, { regInt: [5, 15] }), a);
  const summed = pf.catchCurve(lfq, PAR, { catchColumns: [1, 3], regInt: [5, 15] });
  assert.deepEqual(summed, pf.catchCurve({ midLengths: MID_LENGTHS, catch: CATCH.map((c) => 2 * c + 1) }, PAR, { regInt: [5, 15] }));
  throwsKind(() => pf.catchCurve(lfq, PAR, { regInt: [5, 15] }), "CatchMatrixWithoutColumns");
  throwsKind(() => pf.catchCurve(lfq, PAR, { catchColumns: 4, regInt: [5, 15] }), "InvalidCatchColumn", /catch column 4/);
  throwsKind(() => pf.catchCurve(lfq, PAR, { catchColumns: 0, regInt: [5, 15] }), "InvalidArgument", /counted from 1/);
  throwsKind(() => pf.catchCurve(lfq, PAR, { catchColumns: "1", regInt: [5, 15] }), "InvalidArgument", /catchColumns must be/);
  throwsKind(() => pf.catchCurve(DATA, PAR, { catchColumns: 1, regInt: [5, 15] }), "CatchColumnsWithVector");
  lfq.free();
  throwsKind(() => pf.catchCurve(lfq, PAR, { catchColumns: 1, regInt: [5, 15] }), "InvalidArgument", /freed/);
  throwsKind(() => pf.catchCurve({ ...frame, catch: { columns: [CATCH, [1]] } }, PAR, { catchColumns: 1, regInt: [5, 15] }), "InvalidArgument", /catch.columns\[1\] has 1 values/);
});

test("catchCurve: binSize", () => {
  const { rebinned, lines } = pf.catchCurve(DATA, PAR, { regInt: [2, 8], binSize: 2 });
  assert.deepEqual(Array.from(rebinned.midLengths), Array.from({ length: 10 }, (_, i) => 11 + 2 * i));
  assert.ok(rebinned.catch instanceof Float64Array);
  assert.equal(rebinned.catch[0], CATCH[0] + CATCH[1]);
  const matrix = { midLengths: MID_LENGTHS, catch: { data: CATCH.flatMap((c) => [c, c]), shape: [20, 2] } };
  const m = pf.catchCurve(matrix, PAR, { catchColumns: 1, regInt: [2, 8], binSize: 2 });
  assert.deepEqual(m.rebinned.catch.shape, [10, 2]);
  assert.deepEqual(m.lines, lines);
  for (const binSize of [null, NaN]) assert.equal(pf.catchCurve(DATA, PAR, { regInt: [5, 15], binSize }).rebinned, null);
  throwsKind(() => pf.catchCurve(DATA, PAR, { regInt: [5, 15], binSize: 0.5 }), "BinSizeBelowClassWidth");
});

test("catchCurve: data", () => {
  throwsKind(() => pf.catchCurve({ mid_lengths: MID_LENGTHS, catch: CATCH }, PAR, { regInt: [5, 15] }), "InvalidArgument", /no option 'mid_lengths'/);
  throwsKind(() => pf.catchCurve({ midLengths: MID_LENGTHS }, PAR, { regInt: [5, 15] }), "InvalidArgument", /data.catch is missing/);
  throwsKind(() => pf.catchCurve(MID_LENGTHS, PAR, { regInt: [5, 15] }), "InvalidArgument", /data must be an object/);
  throwsKind(() => pf.catchCurve({ ...DATA, catch: CATCH.slice(1) }, PAR, { regInt: [5, 15] }), "CatchLengthMismatch");
  throwsKind(() => pf.catchCurve({ ...DATA, catch: { data: [1, 2], shape: [3, 1] } }, PAR, { regInt: [5, 15] }), "InvalidArgument", /shape/);
  throwsKind(() => pf.catchCurve({ ...DATA, catch: "many" }, PAR, { regInt: [5, 15] }), "InvalidArgument", /catch must be/);
  throwsKind(() => pf.catchCurve({ midLengths: [], catch: [] }, PAR, { regInt: [5, 15] }), "EmptyData");
  const missing = pf.catchCurve({ ...DATA, catch: [null, ...CATCH.slice(1)] }, PAR, { regInt: [5, 15] });
  assert.ok(Number.isNaN(missing.y[0]));
});

// ---- catchCurveAge --------------------------------------------------------------------------

test("catchCurveAge: the ogive, without lengths", () => {
  // fewer of the young fish are caught: t50 to t95, but no lengths (R has no growth parameters)
  const ages = { age: [0, 1, 2, 3, 4, 5, 6, 7], catch: [100, 400, 700, 600, 300, 150, 75, 30] };
  const { ogive } = pf.catchCurveAge(ages, { regInt: [4, 7], calcOgive: true });
  assert.deepEqual([ogive.L50, ogive.L75, ogive.L95, ogive.warning], [null, null, null, null]);
  assert.equal(ogive.Sobs.length, 3);
  assert.ok(0 < ogive.t50 && ogive.t50 < ogive.t75 && ogive.t75 < ogive.t95);
  throwsKind(() => pf.catchCurveAge(ages, { regInt: [4, 7], calcOgive: true, cumulative: true }), "OgiveWithCumulative");
});

test("catchCurveAge", () => {
  const cc = pf.catchCurveAge(AGES, { regInt: [2, 6] });
  assert.deepEqual(Array.from(cc.x.slice(0, 5)), [1.5, 2.5, 3.5, 4.5, 5.5]);
  assert.ok(Number.isNaN(cc.x[5]));
  assert.equal(cc.ogive, null);
  assert.equal(cc.rebinned, null);
  const labels = pf.catchCurveAge({ ...AGES, age: ["1", "2", "3", "4", "5", "6+"] }, { regInt: [2, 6] });
  assert.deepEqual(labels.lines, cc.lines);
  throwsKind(() => pf.catchCurveAge({ ...AGES, age: ["1", "", "3", "4", "5", "6"] }, { regInt: [2, 6] }), "EmptyAgeLabel");
  throwsKind(() => pf.catchCurveAge({ ...AGES, age: ["1", 2] }, { regInt: [2, 6] }), "InvalidArgument", /data.age must be/);
  const cum = pf.catchCurveAge(AGES, { regInt: [2, 6], cumulative: true });
  assert.deepEqual(Array.from(cum.x), [1, 2, 3, 4, 5, 6]);
  const matrix = { age: AGES.age, catch: { data: AGES.catch.flatMap((c) => Array(6).fill(c)), shape: [6, 6] } };
  const constant = pf.catchCurveAge(matrix, { regInt: [2, 6] });
  assert.deepEqual(Array.from(constant.y), AGES.catch.map(Math.log));
  throwsKind(() => pf.catchCurveAge(AGES, { regInt: [2, 6], binSize: 2 }), "BinSizeWithAges");
  throwsKind(() => pf.catchCurveAge({ ...AGES, midLengths: [1] }, { regInt: [2, 6] }), "InvalidArgument", /no option 'midLengths'/);
  throwsKind(() => pf.catchCurveAge(AGES, { regInt: [2, 6], M: "high" }), "InvalidArgument", /M must be a number/);
});

// ---- zBevertonHolt --------------------------------------------------------------------------

const ZBH = { midLengths: [10, 12, 14, 16, 18], catch: [100, 80, 60, 40, 20] };
const ZBH_PAR = { Linf: 30, K: 0.5 };

test("zBevertonHolt: the result", () => {
  const z = pf.zBevertonHolt(ZBH, ZBH_PAR, { LprimeTprime: 14 });
  assert.deepEqual(Object.keys(z), ["Lmean", "Lprime", "Z"]);
  const lmean = (60 * 14 + 40 * 16 + 20 * 18) / 120;
  assert.ok(Math.abs(z.Lmean - lmean) < 1e-12);
  assert.equal(z.Lprime, 13);
  assert.ok(Math.abs(z.Z - (0.5 * (30 - lmean)) / (lmean - 13)) < 1e-12);
  // an ELEFAN fit's par, null catchColumns, NaN Linf
  const fitPar = { Linf: 30, K: 0.5, tAnchor: 0.3, C: 0, ts: 0, phiL: 2.65, t0: null };
  assert.deepEqual(pf.zBevertonHolt(ZBH, fitPar, { LprimeTprime: 14, catchColumns: null }), z);
  assert.ok(Number.isNaN(pf.zBevertonHolt(ZBH, { Linf: NaN, K: 0.5 }, { LprimeTprime: 14 }).Z));
});

test("zBevertonHolt: LfqData and catch columns", () => {
  const second = [1, 2, 3, 4, 5];
  const data = ZBH.catch.flatMap((c, i) => [c, second[i]]);
  const lfq = pf.LfqData.fromArrays({ midLengths: ZBH.midLengths, dates: ["2024-01-15", "2024-04-15"], catch: { data, shape: [5, 2] } });
  try {
    assert.deepEqual(pf.zBevertonHolt(lfq, ZBH_PAR, { LprimeTprime: 14, catchColumns: 1 }), pf.zBevertonHolt(ZBH, ZBH_PAR, { LprimeTprime: 14 }));
    const summed = { midLengths: ZBH.midLengths, catch: ZBH.catch.map((c, i) => c + second[i]) };
    assert.deepEqual(
      pf.zBevertonHolt(lfq, ZBH_PAR, { LprimeTprime: 14, catchColumns: [1, 2] }),
      pf.zBevertonHolt(summed, ZBH_PAR, { LprimeTprime: 14 }),
    );
    throwsKind(() => pf.zBevertonHolt(lfq, ZBH_PAR, { LprimeTprime: 14 }), "CatchColumnsRequired", /^Please provide numbers/);
    throwsKind(() => pf.zBevertonHolt(lfq, ZBH_PAR, { LprimeTprime: 14, catchColumns: [] }), "CatchColumnsRequired");
    throwsKind(() => pf.zBevertonHolt(lfq, ZBH_PAR, { LprimeTprime: 14, catchColumns: 3 }), "InvalidCatchColumn");
    throwsKind(() => pf.zBevertonHolt(lfq, ZBH_PAR, { LprimeTprime: 14, catchColumns: 0 }), "InvalidArgument", /counted from 1/);
    assert.equal(lfq.nSamples, 2, "the LfqData is still the caller's");
  } finally {
    lfq.free();
  }
  // a vector ignores catchColumns, as in R
  assert.deepEqual(pf.zBevertonHolt(ZBH, ZBH_PAR, { LprimeTprime: 14, catchColumns: 5 }), pf.zBevertonHolt(ZBH, ZBH_PAR, { LprimeTprime: 14 }));
});

test("zBevertonHolt: R's stops and invalid arguments", () => {
  throwsKind(() => pf.zBevertonHolt({ ...ZBH, catch: [80, 60, 40, 20] }, ZBH_PAR, { LprimeTprime: 14 }), "CatchLengthMismatch");
  throwsKind(() => pf.zBevertonHolt(ZBH, ZBH_PAR, { LprimeTprime: NaN }), "NoPrimeClass");
  throwsKind(() => pf.zBevertonHolt(ZBH, { Linf: 30 }, { LprimeTprime: 14 }), "InvalidArgument", /par needs Linf and K/);
  throwsKind(() => pf.zBevertonHolt(ZBH, { Linf: 30, K: null }, { LprimeTprime: 14 }), "InvalidArgument", /par needs Linf and K/);
  throwsKind(() => pf.zBevertonHolt(ZBH, { ...ZBH_PAR, Winf: 1 }, { LprimeTprime: 14 }), "InvalidArgument", /has no parameter 'Winf'/);
  throwsKind(() => pf.zBevertonHolt(ZBH, ZBH_PAR, {}), "InvalidArgument", /options.LprimeTprime is missing/);
  throwsKind(() => pf.zBevertonHolt(ZBH, ZBH_PAR), "InvalidArgument", /options must be an object/);
  throwsKind(() => pf.zBevertonHolt(ZBH, ZBH_PAR, { Lprime_tprime: 14 }), "InvalidArgument", /has no option 'Lprime_tprime'/);
  throwsKind(() => pf.zBevertonHolt(ZBH, ZBH_PAR, { LprimeTprime: "14" }), "InvalidArgument", /LprimeTprime must be a number/);
});

test("zBevertonHoltAge", () => {
  const z = pf.zBevertonHoltAge(AGES, { LprimeTprime: 3 });
  assert.deepEqual(Object.keys(z), ["tmean", "tprime", "Z"]);
  assert.equal(z.tprime, 2.5);
  const tmean = (3 * 600 + 4 * 300 + 5 * 140 + 6 * 70) / (600 + 300 + 140 + 70);
  assert.ok(Math.abs(z.tmean - tmean) < 1e-12);
  assert.deepEqual(pf.zBevertonHoltAge({ ...AGES, age: ["1", "2", "3", "4", "5", "6+"] }, { LprimeTprime: 3 }), z);
  const matrix = { age: AGES.age, catch: { data: AGES.catch.flatMap((c) => [c, c]), shape: [6, 2] } };
  assert.deepEqual(pf.zBevertonHoltAge(matrix, { LprimeTprime: 3, catchColumns: 2 }), z);
  throwsKind(() => pf.zBevertonHoltAge(matrix, { LprimeTprime: 3 }), "CatchColumnsRequired");
  throwsKind(() => pf.zBevertonHoltAge({ midAge: AGES.age, catch: AGES.catch }, { LprimeTprime: 3 }), "InvalidArgument", /has no option 'midAge'/);
});

// ---- powellWetherall ------------------------------------------------------------------------

test("powellWetherall: the result", () => {
  const pw = pf.powellWetherall(ZBH, { regInt: [1, 4] });
  assert.deepEqual(Object.keys(pw), [
    "Lmean_Lprime",
    "Lprime",
    "Linf_est",
    "se_Linf",
    "confidenceInt_Linf",
    "ZK",
    "se_ZK",
    "confidenceInt_ZK",
    "intercept",
    "slope",
    "rSquared",
    "dfResidual",
  ]);
  assert.ok(pw.Lmean_Lprime instanceof Float64Array && pw.Lprime instanceof Float64Array);
  assert.deepEqual(Array.from(pw.Lprime), [9, 11, 13, 15, 17]);
  assert.ok(Math.abs(pw.Linf_est - 20) < 1e-12 && Math.abs(pw.ZK - 2) < 1e-12);
  assert.ok(Math.abs(pw.slope + 1 / 3) < 1e-12);
  assert.equal(pw.dfResidual, 2);
  assert.equal(pw.confidenceInt_ZK.length, 2);
  // in either order; rows beyond the classes are missing
  assert.ok(Math.abs(pf.powellWetherall(ZBH, { regInt: [4, 1] }).Linf_est - pw.Linf_est) < 1e-12);
  assert.equal(pf.powellWetherall(ZBH, { regInt: [1, 9] }).dfResidual, 3);
});

test("powellWetherall: R's stops and invalid arguments", () => {
  throwsKind(() => pf.powellWetherall(ZBH, { regInt: [2, 2] }), "LineNotFinite");
  throwsKind(() => pf.powellWetherall(ZBH, { regInt: [7, 9] }), "RegressionNoCases");
  throwsKind(() => pf.powellWetherall({ ...ZBH, catch: [80, 60, 40, 20] }, { regInt: [1, 4] }), "CatchLengthMismatch");
  const matrix = { midLengths: ZBH.midLengths, catch: { data: ZBH.catch.flatMap((c) => [c, 1]), shape: [5, 2] } };
  throwsKind(() => pf.powellWetherall(matrix, { regInt: [1, 4] }), "CatchColumnsRequired");
  assert.deepEqual(
    Array.from(pf.powellWetherall(matrix, { regInt: [1, 4], catchColumns: 1 }).Lmean_Lprime),
    Array.from(pf.powellWetherall(ZBH, { regInt: [1, 4] }).Lmean_Lprime),
  );
  throwsKind(() => pf.powellWetherall(ZBH, {}), "InvalidArgument", /options.regInt is missing/);
  throwsKind(() => pf.powellWetherall(ZBH, { regInt: [1, 2, 3] }), "InvalidArgument", /regInt must be \[first, last\]/);
  throwsKind(() => pf.powellWetherall(ZBH, { regInt: [0, 3] }), "InvalidArgument", /counted from 1/);
  throwsKind(() => pf.powellWetherall(ZBH, { reg_int: [1, 3] }), "InvalidArgument", /has no option 'reg_int'/);
});
