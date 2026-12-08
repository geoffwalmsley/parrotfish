// The JavaScript API of elefanRsa and elefanSa: options and defaults, the result's keys (the
// Python API's, in camelCase), progress (stopping, exceptions), the time limit's clock, the
// seed and the error kinds. R parity is in elefan_rsa.test.mjs and elefan_sa.test.mjs.

import { strict as assert } from "node:assert";
import { readFileSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import { pf, reference } from "./reference.mjs";

const alba = pf.LfqData.fromCsv(
  readFileSync(join(reference, "output/elefan_ga/elefan_ga_alba/input.csv"), "utf8"),
);
const GRID = { linfRange: [12, 13, 14], kRange: [0.5, 1, 1.5], ma: 7 };
const SA = { maxit: 30, saTime: null, ma: 7 };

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

// ---- elefanRsa ------------------------------------------------------------------------------

test("elefanRsa's result", () => {
  const fit = pf.elefanRsa(alba, GRID);
  assert.deepEqual(Object.keys(fit), [
    "Linf", "K", "tAnchor", "C", "ts", "phiL", "RnMax", "par", "ncohort", "agemax", "scoreMat",
    "linfs", "ks", "linfNames", "kNames", "best", "espMat", "tAnchorMat", "cancelled",
  ]);
  assert.deepEqual(fit.scoreMat.shape, [3, 3]);
  assert.deepEqual(fit.espMat.shape, [3, 3]);
  assert.deepEqual(fit.tAnchorMat.shape, [3, 3]);
  assert.deepEqual(fit.linfs, Float64Array.of(12, 13, 14));
  assert.deepEqual(fit.ks, Float64Array.of(0.5, 1, 1.5));
  assert.deepEqual(fit.linfNames, ["12", "13", "14"]);
  assert.deepEqual(fit.kNames, ["0.5", "1", "1.5"]);
  const [row, column] = fit.best;
  assert.equal(fit.Linf, fit.linfs[column]);
  assert.equal(fit.K, fit.ks[row]);
  assert.equal(fit.RnMax, Math.max(...fit.scoreMat.data));
  assert.deepEqual(Object.keys(fit.par), ["Linf", "K", "tAnchor", "C", "ts", "phiL"]);
  assert.equal(fit.cancelled, false);
  // The estimates' curves, as lfqFitCurves draws them.
  const curves = pf.lfqFitCurves(alba, fit.par, { ma: 7 });
  assert.equal(curves.ncohort, fit.ncohort);
  assert.equal(curves.agemax, fit.agemax);
});

test("elefanRsa's defaults are TropFishR's", () => {
  // A K-scan, with the default K_range: 100 values from 0.1 to 10
  const kscan = pf.elefanRsa(alba, { linfFix: 14, ma: 7 });
  assert.deepEqual(kscan.scoreMat.shape, [100, 1]);
  assert.ok(Math.abs(kscan.ks[0] - 0.1) < 1e-15 && Math.abs(kscan.ks[99] - 10) < 1e-14);
  // The default Linf_range: the largest mid-length (14.5) plus or minus 5, by 1
  const fit = pf.elefanRsa(alba, { kRange: [1], ma: 7 });
  assert.deepEqual(fit.linfs, Float64Array.from({ length: 11 }, (_, i) => 9.5 + i));
  // null and NaN are R's NA: no Linf_fix
  assert.deepEqual(pf.elefanRsa(alba, { ...GRID, linfFix: null }), pf.elefanRsa(alba, GRID));
  assert.deepEqual(pf.elefanRsa(alba, { ...GRID, linfFix: NaN }).scoreMat.shape, [3, 3]);
});

test("elefanRsa's cross method", () => {
  const byDate = pf.elefanRsa(alba, {
    ...GRID,
    method: "cross",
    crossDate: "1976-09-19",
    crossMidLength: 4.5,
  });
  for (const t of byDate.tAnchorMat.data) assert.ok(Math.abs(t * 100 - Math.round(t * 100)) < 1e-7);
  // crossMax overrides crossDate and crossMidLength
  const byMax = pf.elefanRsa(alba, { ...GRID, method: "cross", crossMax: true });
  const byMaxWithDate = pf.elefanRsa(alba, {
    ...GRID,
    method: "cross",
    crossMax: true,
    crossDate: "2000-01-01",
  });
  assert.deepEqual(byMaxWithDate, byMax);
  // C and ts are fixed, and returned
  const seasonal = pf.elefanRsa(alba, { ...GRID, C: 0.5, ts: 0.25 });
  assert.deepEqual([seasonal.C, seasonal.ts, seasonal.par.C, seasonal.par.ts], [0.5, 0.25, 0.5, 0.25]);
});

test("elefanRsa's progress sees each cell and can stop the fit", () => {
  const seen = [];
  const whole = pf.elefanRsa(alba, { ...GRID, progress: (p) => void seen.push(p) });
  assert.deepEqual(Object.keys(seen[0]), [
    "cell", "nCells", "row", "column", "Linf", "K", "tAnchor", "ESP", "score",
  ]);
  // R's order: Linf in the outer loop, K in the inner
  assert.deepEqual(
    seen.map((p) => [p.cell, p.nCells, p.row, p.column]),
    Array.from({ length: 9 }, (_, i) => [i + 1, 9, i % 3, Math.floor(i / 3)]),
  );
  for (const p of seen) assert.equal(p.score, whole.scoreMat.data[p.row * 3 + p.column]);

  // Returning false stops: the cells scored so far, NaN elsewhere, and the best of them
  const stopped = pf.elefanRsa(alba, { ...GRID, progress: (p) => p.cell < 4 });
  assert.equal(stopped.cancelled, true);
  const reached = [0, 3, 6, 1]; // (0, 0), (1, 0), (2, 0), (0, 1), row-major indices
  stopped.scoreMat.data.forEach((v, i) => {
    if (reached.includes(i)) assert.equal(v, whole.scoreMat.data[i]);
    else assert.ok(Number.isNaN(v), `cell ${i}`);
  });
  assert.equal(stopped.RnMax, Math.max(...reached.map((i) => whole.scoreMat.data[i])));
  // Stopping at the last cell is the whole fit; only false stops
  assert.deepEqual(pf.elefanRsa(alba, { ...GRID, progress: (p) => p.cell < 9 }), whole);
  for (const value of [0, null, true, "", undefined]) {
    assert.equal(pf.elefanRsa(alba, { ...GRID, progress: () => value }).cancelled, false);
  }
  // An exception stops the fit and is rethrown as it is
  const thrown = new RangeError("stop here");
  let calls = 0;
  const progress = () => {
    calls += 1;
    if (calls === 2) throw thrown;
  };
  assert.throws(() => pf.elefanRsa(alba, { ...GRID, progress }), (e) => e === thrown);
  assert.equal(calls, 2);
});

test("elefanRsa's errors", () => {
  throwsKind(() => pf.elefanRsa(alba, { ...GRID, kRange: [] }), "EmptyElefanGrid");
  throwsKind(() => pf.elefanRsa(alba, { ...GRID, kRange: [0] }), "InvalidCohortCount", /not finite/);
  throwsKind(
    () => pf.elefanRsa(alba, { ...GRID, kRange: [-0.5], method: "cross", crossMax: true }),
    "InvalidCrossGrid",
    /negative/,
  );
  throwsKind(() => pf.elefanRsa(alba, { ...GRID, ma: 4 }), "InvalidMovingAverage");
  const noPeaks = pf.LfqData.fromCsv("length,2024-01-15,2024-04-15\n10.5,0,0\n11.5,5,0\n12.5,0,3\n");
  throwsKind(() => pf.elefanRsa(noPeaks, { linfFix: 20, kRange: [0.5, 1] }), "NoElefanScore");
  const cases = [
    [{ method: "cross" }, /Must define both 'cross.date' and 'cross.midLength'/],
    [{ method: "cross", crossDate: "1976-09-19" }, /Must define both/],
    [{ method: "optimize" }, /method must be "optimise" or "cross", got "optimize"/],
    [{ method: "cross", crossDate: "19/09/1976", crossMidLength: 4.5 }, /crossDate must be a date/],
    [{ method: "cross", crossDate: new Date(), crossMidLength: 4.5 }, /crossDate must be a string/],
    [{ Linf_range: [12] }, /no option 'Linf_range'/],
    [{ c: 0.5 }, /no option 'c'/],
    [{ kRange: ["1"] }, /kRange/],
    [{ kRange: 1 }, /kRange/],
    [{ linfFix: "14" }, /linfFix must be a number/],
    [{ crossMax: 1 }, /crossMax must be true or false/],
    [{ progress: 1 }, /progress must be a function/],
  ];
  for (const [options, message] of cases) {
    throwsKind(() => pf.elefanRsa(alba, { ...GRID, ...options }), "InvalidArgument", message);
  }
});

// ---- elefanSa -------------------------------------------------------------------------------

test("elefanSa's result", () => {
  const fit = pf.elefanSa(alba, SA);
  assert.deepEqual(Object.keys(fit), [
    "Linf", "K", "tAnchor", "C", "ts", "phiL", "RnMax", "par", "ncohort", "agemax",
    "seasonalised", "seed", "iter", "stop", "scoreTrace",
  ]);
  assert.deepEqual(Object.keys(fit.par), ["Linf", "K", "tAnchor", "phiL"]);
  assert.deepEqual([fit.C, fit.ts, fit.seasonalised], [0, 0, false]);
  assert.deepEqual([fit.seed, fit.iter, fit.stop], [100377, 30, "maxit"]);
  assert.ok(fit.scoreTrace instanceof Float64Array);
  assert.equal(fit.RnMax, pf.lfqFitCurves(alba, fit.par, { ma: 7 }).fESP);
  // within TropFishR's default bounds: Linf from the last mid-length (14.5)
  assert.ok(fit.Linf >= 7.25 && fit.Linf <= 21.75 && fit.K >= 0.01 && fit.K <= 1);
});

test("elefanSa's initPar: left out is R's default, null is R's NULL", () => {
  const trace = (options) => pf.elefanSa(alba, { ...SA, ...options }).scoreTrace;
  const rDefault = trace({});
  assert.deepEqual(trace({ initPar: { Linf: 50, K: 0.5, tAnchor: 0.5, C: 0, ts: 0 } }), rDefault);
  // null: Linf starts at the last mid-length, as an initPar without Linf does
  const rNull = trace({ initPar: null });
  assert.deepEqual(trace({ initPar: {} }), rNull);
  assert.deepEqual(trace({ initPar: { Linf: 14.5 } }), rNull);
  assert.deepEqual(trace({ initPar: { Linf: null, K: 0.5 } }), rNull);
  assert.notDeepEqual(rNull, rDefault);
  // R's default starts outside alba's bounds: GenSA's penalised start
  assert.equal(rDefault[0], pf.lfqFitCurves(alba, { Linf: 50, K: 0.5, tAnchor: 0.5 }, { ma: 7 }).fESP);
});

test("elefanSa's seed, seasonalised fit and bounds", () => {
  const other = pf.elefanSa(alba, { ...SA, seed: 1 });
  assert.equal(other.seed, 1);
  assert.deepEqual(pf.elefanSa(alba, { ...SA, seed: 1 }), other);
  assert.deepEqual(pf.elefanSa(alba, { ...SA, seed: null }), pf.elefanSa(alba, SA));
  assert.notDeepEqual(other.scoreTrace, pf.elefanSa(alba, SA).scoreTrace);
  const seasonal = pf.elefanSa(alba, {
    ...SA,
    seasonalised: true,
    initPar: { Linf: 12, K: 1, tAnchor: 0.5, C: 0.5, ts: 0.5 },
    lowPar: { Linf: 10, K: 0.5 },
    upPar: { Linf: 16, K: 2 },
  });
  assert.deepEqual(Object.keys(seasonal.par), ["Linf", "K", "tAnchor", "C", "ts", "phiL"]);
  assert.ok(seasonal.Linf >= 10 && seasonal.Linf <= 16 && seasonal.K >= 0.5 && seasonal.K <= 2);
});

test("elefanSa's time limit runs on performance.now()", () => {
  const start = performance.now();
  const fit = pf.elefanSa(alba, { ma: 7, saTime: 0.2 });
  assert.equal(fit.stop, "saTime");
  assert.ok(performance.now() - start < 10_000);
  // The default is 60 seconds: a short maxit ends first
  assert.equal(pf.elefanSa(alba, { ma: 7, maxit: 5 }).stop, "maxit");
  // Without performance, Date.now()
  const performanceDescriptor = Object.getOwnPropertyDescriptor(globalThis, "performance");
  Object.defineProperty(globalThis, "performance", { value: undefined, configurable: true });
  try {
    assert.equal(pf.elefanSa(alba, { ma: 7, saTime: 0.1 }).stop, "saTime");
  } finally {
    Object.defineProperty(globalThis, "performance", performanceDescriptor);
  }
});

test("elefanSa's progress sees each temperature step and can stop the run", () => {
  const seen = [];
  const fit = pf.elefanSa(alba, { ...SA, progress: (s) => void seen.push(s) });
  assert.deepEqual(Object.keys(seen[0]), ["iter", "maxit", "temperature", "evaluations", "RnMax", "par"]);
  // maxit steps run maxit - 1 Markov chains
  assert.deepEqual(seen.map((s) => s.iter), Array.from({ length: 29 }, (_, i) => i + 1));
  assert.ok(seen.every((s, i) => s.maxit === 30 && (i === 0 || s.temperature < seen[i - 1].temperature)));
  assert.equal(seen.at(-1).RnMax, fit.RnMax);
  assert.deepEqual(seen.at(-1).par, { Linf: fit.Linf, K: fit.K, tAnchor: fit.tAnchor });

  // Returning false stops with the best fit so far
  const stopped = pf.elefanSa(alba, { ...SA, maxit: 1000, progress: (s) => s.iter < 5 });
  assert.deepEqual([stopped.stop, stopped.iter], ["cancelled", 5]);
  const longer = pf.elefanSa(alba, { ...SA, maxit: 1000 });
  assert.deepEqual(stopped.scoreTrace, longer.scoreTrace.slice(0, stopped.scoreTrace.length));
  for (const value of [0, null, true, "", undefined]) {
    assert.equal(pf.elefanSa(alba, { ...SA, progress: () => value }).stop, "maxit");
  }
  const thrown = new RangeError("stop here");
  assert.throws(
    () =>
      pf.elefanSa(alba, {
        ...SA,
        progress: () => {
          throw thrown;
        },
      }),
    (e) => e === thrown,
  );
});

test("elefanSa's errors", () => {
  throwsKind(
    () => pf.elefanSa(alba, { ...SA, lowPar: { Linf: 20 }, upPar: { Linf: 10 } }),
    "InconsistentBounds",
  );
  throwsKind(() => pf.elefanSa(alba, { ...SA, initPar: { Linf: NaN } }), "NonFiniteStart");
  throwsKind(() => pf.elefanSa(alba, { ...SA, lowPar: { K: -Infinity } }), "InfiniteBound");
  throwsKind(() => pf.elefanSa(alba, { ...SA, ma: 4 }), "InvalidMovingAverage");
  const cases = [
    [{ SA_time: 1 }, /no option 'SA_time'/],
    [{ initPar: { linf: 10 } }, /initPar has no option 'linf'/],
    [{ initPar: { phiL: 2 } }, /initPar has no option 'phiL'/],
    [{ initPar: 3 }, /initPar must be an object/],
    [{ seed: -1 }, /seed must be a whole number from 0 to 4294967295/],
    [{ seed: 2 ** 32 }, /seed must be a whole number from 0 to 4294967295/],
    [{ maxit: 1.5 }, /maxit must be a whole number/],
    [{ nbStopImprovement: 2 ** 31 }, /nbStopImprovement must be a whole number/],
    [{ saTime: "60" }, /saTime must be a number/],
    [{ saTemp: null }, /saTemp/],
    [{ progress: {} }, /progress must be a function/],
  ];
  for (const [options, message] of cases) {
    throwsKind(() => pf.elefanSa(alba, { ...SA, ...options }), "InvalidArgument", message);
  }
});
