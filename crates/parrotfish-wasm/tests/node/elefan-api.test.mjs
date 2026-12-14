// The JavaScript API of lfqFitCurves and elefanGa: options and defaults, the parameter objects,
// the seed, progress (stopping, exceptions) and the error kinds.

import { strict as assert } from "node:assert";
import { readFileSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import { pf, reference } from "./reference.mjs";

const read = (family, name) =>
  pf.LfqData.fromCsv(readFileSync(join(reference, "output", family, name, "input.csv"), "utf8"));
const mock = read("fitcurves", "fitcurves_mock");
const alba = read("elefan_ga", "elefan_ga_alba");
const SHORT = { ma: 7, popSize: 20, maxiter: 10, seed: 3 };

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

test("lfqFitCurves scores the mock data as worked by hand", () => {
  // TECHNICAL.md, "The mock data, scored by hand"
  const fit = pf.lfqFitCurves(mock, { Linf: 20, K: 1, tAnchor: 0.5 }, { ma: 3 });
  // The keys of the Python API's fit_curves, in camelCase.
  assert.deepEqual(Object.keys(fit), [
    "ESP", "fASP", "fESP", "RnMax", "agemax", "ncohort", "curves", "anchors", "hit",
  ]);
  assert.equal(fit.agemax, 3);
  assert.equal(fit.ncohort, 4);
  assert.deepEqual(fit.anchors, new Float64Array([2020.5, 2021.5, 2022.5, 2023.5]));
  assert.ok(Math.abs(fit.ESP - 851 / 884) < 1e-15);
  assert.ok(Math.abs(fit.fASP - 851 / 1735) < 1e-15);
  assert.equal(fit.RnMax, fit.fESP);
  assert.deepEqual(fit.hit.shape, [7, 3]);
  assert.deepEqual(Object.keys(fit.curves), ["t", "Lt", "cohort", "relAge"]);
  // Cohorts from 0: the first (2020.5) has no point, the next three 3 + 1 (tmax + 0.2) each.
  assert.deepEqual(fit.curves.cohort, new Float64Array([1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3]));
  for (const column of Object.values(fit.curves)) assert.ok(column instanceof Float64Array);
  // The result can be posted to a worker.
  assert.deepEqual(structuredClone(fit), fit);
});

test("lfqFitCurves's defaults and parameters", () => {
  const par = { Linf: 20, K: 1, tAnchor: 0.5 };
  const byDefault = pf.lfqFitCurves(mock, par);
  assert.deepEqual(pf.lfqFitCurves(mock, par, {}), byDefault);
  assert.deepEqual(pf.lfqFitCurves(mock, par, null), byDefault);
  assert.deepEqual(
    pf.lfqFitCurves(mock, par, { ma: 5, addlSqrt: false, agemax: null, flaggingOut: true }),
    byDefault,
  );
  // C and ts default to 0, null is left out, and phiL is ignored.
  assert.deepEqual(pf.lfqFitCurves(mock, { ...par, C: 0, ts: 0 }), byDefault);
  assert.deepEqual(pf.lfqFitCurves(mock, { ...par, C: null, phiL: 9 }), byDefault);
  // R's default par: Linf = 100, K = 0.1, t_anchor = 0.25.
  assert.deepEqual(
    pf.lfqFitCurves(mock),
    pf.lfqFitCurves(mock, { Linf: 100, K: 0.1, tAnchor: 0.25 }),
  );
  assert.equal(pf.lfqFitCurves(mock, par, { agemax: 2 }).agemax, 2);
  // An estimate of elefanGa can be scored as it is.
  const fit = pf.elefanGa(alba, SHORT);
  assert.equal(pf.lfqFitCurves(alba, fit.par, { ma: 7 }).ncohort, fit.ncohort);
});

test("elefanGa's result", () => {
  const fit = pf.elefanGa(alba, SHORT);
  // The keys of the Python API's fit_ga, in camelCase.
  assert.deepEqual(Object.keys(fit), [
    "Linf", "K", "tAnchor", "C", "ts", "phiL", "RnMax", "par", "ncohort", "agemax",
    "seasonalised", "seed", "lowPar", "upPar", "iter", "stop", "bestFitness", "meanFitness",
    "solution", "population", "fitness",
  ]);
  // R's par: no C or ts when not seasonalised, then phiL; the flat estimates have C = ts = 0.
  assert.deepEqual(fit.par, { Linf: fit.Linf, K: fit.K, tAnchor: fit.tAnchor, phiL: fit.phiL });
  assert.equal(fit.C, 0);
  assert.equal(fit.ts, 0);
  assert.equal(fit.seasonalised, false);
  assert.equal(fit.seed, 3);
  assert.deepEqual(Object.keys(fit.lowPar), ["Linf", "K", "tAnchor"]);
  assert.equal(fit.stop, "maxiter");
  assert.equal(fit.iter, 10);
  assert.deepEqual(fit.population.shape, [20, 3]);
  assert.equal(fit.bestFitness.length, 10);
  assert.equal(fit.meanFitness.length, 10);
  assert.equal(fit.RnMax, fit.bestFitness[9]);
  assert.deepEqual(fit.solution.data.subarray(0, 3), new Float64Array([fit.Linf, fit.K, fit.tAnchor]));
  // Seasonalised: five parameters, in par too.
  const seasonal = pf.elefanGa(alba, { ...SHORT, seasonalised: true });
  assert.equal(seasonal.seasonalised, true);
  assert.deepEqual(Object.keys(seasonal.par), ["Linf", "K", "tAnchor", "C", "ts", "phiL"]);
  assert.deepEqual(Object.keys(seasonal.upPar), ["Linf", "K", "tAnchor", "C", "ts"]);
  assert.deepEqual(seasonal.population.shape, [20, 5]);
  // The same seed gives the same fit; the result can be posted to a worker.
  assert.deepEqual(pf.elefanGa(alba, SHORT), fit);
  assert.deepEqual(structuredClone(fit), fit);
});

test("elefanGa's defaults are TropFishR's", () => {
  // As elefan_ga_defaults_alba: popSize 100, maxiter 200, run 50, MA 5.
  const fit = pf.elefanGa(alba, { seed: 1 });
  assert.deepEqual(fit.population.shape, [100, 3]);
  assert.equal(fit.stop, "run");
  assert.deepEqual(
    pf.elefanGa(alba, {
      seed: 1,
      seasonalised: false,
      lowPar: null,
      upPar: {},
      popSize: 100,
      maxiter: 200,
      run: 50,
      pmutation: 0.1,
      pcrossover: 0.8,
      elitism: 5,
      ma: 5,
      addlSqrt: false,
      agemax: null,
      flaggingOut: true,
      progress: null,
    }),
    fit,
  );
  // Default bounds: Linf from the last mid-length (14.5 cm for alba).
  assert.deepEqual(fit.lowPar, { Linf: 0.5 * 14.5, K: 0.01, tAnchor: 0 });
  assert.deepEqual(fit.upPar, { Linf: 1.5 * 14.5, K: 1, tAnchor: 1 });
  const bounded = pf.elefanGa(alba, {
    ...SHORT,
    lowPar: { K: 0.5, C: null },
    upPar: { Linf: 30, ts: 0.5 },
  });
  assert.deepEqual(bounded.lowPar, { Linf: 0.5 * 14.5, K: 0.5, tAnchor: 0 });
  assert.deepEqual(bounded.upPar, { Linf: 30, K: 1, tAnchor: 1 });
});

test("without a seed, elefanGa draws one and reports it", () => {
  const { seed: _, ...unseeded } = SHORT;
  const seeds = new Set();
  for (let i = 0; i < 4; i++) {
    const fit = pf.elefanGa(alba, unseeded);
    assert.ok(Number.isInteger(fit.seed) && fit.seed >= 0 && fit.seed < 2 ** 31, `${fit.seed}`);
    assert.deepEqual(pf.elefanGa(alba, { ...unseeded, seed: fit.seed }), fit);
    seeds.add(fit.seed);
  }
  assert.ok(seeds.size > 1, "different seeds");
  assert.equal(pf.elefanGa(alba, { ...SHORT, seed: null }).seed >= 0, true);
  // Negative seeds and the extremes of R's integers.
  assert.equal(pf.elefanGa(alba, { ...SHORT, seed: -5 }).seed, -5);
  assert.equal(pf.elefanGa(alba, { ...SHORT, seed: 2147483647 }).seed, 2147483647);
  throwsKind(() => pf.elefanGa(alba, { ...SHORT, seed: -2147483648 }), "InvalidSeed");
});

test("drawSeed draws a seed as elefanGa does without one", () => {
  const seeds = new Set();
  for (let i = 0; i < 8; i++) {
    const seed = pf.drawSeed();
    assert.ok(Number.isInteger(seed) && seed >= 0 && seed < 2 ** 31, `${seed}`);
    seeds.add(seed);
  }
  assert.ok(seeds.size > 1, "different seeds");
  // Passed as the seed, it gives the fit that reports it.
  const seed = pf.drawSeed();
  assert.equal(pf.elefanGa(alba, { ...SHORT, seed }).seed, seed);
});

test("progress sees each generation and can stop the run", () => {
  const seen = [];
  const fit = pf.elefanGa(alba, { ...SHORT, progress: (g) => void seen.push(g) });
  assert.deepEqual(Object.keys(seen[0]), ["iter", "maxiter", "bestFitness", "meanFitness", "run"]);
  assert.deepEqual(seen.map((g) => g.iter), [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]);
  assert.ok(seen.every((g) => g.maxiter === 10));
  assert.deepEqual(Float64Array.from(seen, (g) => g.meanFitness), fit.meanFitness);

  // Returning false stops: the result of maxiter set to that generation.
  const stopped = pf.elefanGa(alba, { ...SHORT, progress: (g) => g.iter < 4 });
  assert.equal(stopped.stop, "cancelled");
  assert.equal(stopped.iter, 4);
  const four = pf.elefanGa(alba, { ...SHORT, maxiter: 4 });
  assert.deepEqual({ ...stopped, stop: "maxiter" }, four);
  // Only false stops, as in Python.
  for (const value of [0, null, true, "", undefined]) {
    assert.equal(pf.elefanGa(alba, { ...SHORT, progress: () => value }).iter, 10);
  }

  // An exception stops the run and is rethrown as it is.
  const thrown = new RangeError("stop here");
  let calls = 0;
  assert.throws(
    () =>
      pf.elefanGa(alba, {
        ...SHORT,
        progress: () => {
          calls += 1;
          if (calls === 2) throw thrown;
        },
      }),
    (e) => e === thrown,
  );
  assert.equal(calls, 2);
});

test("errors of the core carry their kind", () => {
  const par = { Linf: 20, K: 1, tAnchor: 0.5 };
  throwsKind(() => pf.lfqFitCurves(mock, par, { ma: 4 }), "InvalidMovingAverage");
  throwsKind(() => pf.lfqFitCurves(mock, { ...par, K: 0 }, { ma: 3 }), "InvalidCohortCount", /not finite/);
  // With agemax given (otherwise a NaN Linf gives a NaN agemax first)
  throwsKind(() => pf.lfqFitCurves(mock, { ...par, Linf: NaN }, { ma: 3, agemax: 3 }), "MissingLinf");
  const oneClass = pf.LfqData.fromCsv("length,2024-01-15,2024-02-15\n10.5,1,2\n");
  throwsKind(() => pf.lfqFitCurves(oneClass, par, { ma: 1 }), "LengthBinsUnsorted");
  throwsKind(() => pf.elefanGa(alba, { ...SHORT, maxiter: 0 }), "InvalidGaSetting", /maxiter/);
  throwsKind(() => pf.elefanGa(alba, { ...SHORT, pcrossover: 2 }), "InvalidGaSetting", /crossover/);
  throwsKind(() => pf.elefanGa(alba, { ...SHORT, ma: 4 }), "InvalidMovingAverage");
  const noPeaks = read("fitcurves", "fitcurves_no_peaks");
  throwsKind(() => pf.elefanGa(noPeaks, { ...SHORT, ma: 1 }), "NoFitness");
});

test("JavaScript arguments of the wrong type or out of range are InvalidArgument", () => {
  const par = { Linf: 20, K: 1, tAnchor: 0.5 };
  const cases = [
    [() => pf.lfqFitCurves(mock, 5), /par must be an object/],
    [() => pf.lfqFitCurves(mock, { Linf: 20, K: 1 }), /par.tAnchor is missing/],
    [() => pf.lfqFitCurves(mock, { ...par, K: null }), /par.K is missing/],
    [() => pf.lfqFitCurves(mock, { ...par, linf: 20 }), /par has no option 'linf'/],
    [() => pf.lfqFitCurves(mock, { ...par, t_anchor: 0.5 }), /no option 't_anchor'/],
    [() => pf.lfqFitCurves(mock, { ...par, K: "1" }), /par.K must be a number, got '1'/],
    [() => pf.lfqFitCurves(mock, { ...par, C: "0" }), /par.C must be a number/],
    [() => pf.lfqFitCurves(mock, par, { MA: 3 }), /no option 'MA'/],
    [() => pf.lfqFitCurves(mock, par, { flagging_out: true }), /no option 'flagging_out'/],
    [() => pf.lfqFitCurves(mock, par, { agemax: "3" }), /agemax must be a number/],
    [() => pf.lfqFitCurves(mock, par, { flaggingOut: 1 }), /flaggingOut must be true or false/],
    [() => pf.elefanGa(alba, 1), /options must be an object/],
    [() => pf.elefanGa(alba, { popsize: 20 }), /no option 'popsize'/],
    [() => pf.elefanGa(alba, { low_par: {} }), /no option 'low_par'/],
    [() => pf.elefanGa(alba, { monitor: () => {} }), /no option 'monitor'/],
    [() => pf.elefanGa(alba, { lowPar: { linf: 10 } }), /lowPar has no option 'linf'/],
    [() => pf.elefanGa(alba, { upPar: { K: "1" } }), /upPar.K must be a number/],
    [() => pf.elefanGa(alba, { lowPar: 3 }), /lowPar must be an object/],
    [() => pf.elefanGa(alba, { popSize: 20.5 }), /popSize must be a whole number/],
    [() => pf.elefanGa(alba, { maxiter: -1 }), /maxiter must be a whole number/],
    [() => pf.elefanGa(alba, { elitism: "2" }), /elitism must be a whole number/],
    [() => pf.elefanGa(alba, { pmutation: null }), /pmutation must be a number, got null/],
    [() => pf.elefanGa(alba, { seasonalised: "yes" }), /seasonalised must be true or false/],
    [() => pf.elefanGa(alba, { seed: 1.5 }), /seed must be a whole number/],
    [() => pf.elefanGa(alba, { seed: 2 ** 31 }), /seed must be a whole number/],
    [() => pf.elefanGa(alba, { seed: "1" }), /seed must be a whole number/],
    [() => pf.elefanGa(alba, { progress: true }), /progress must be a function/],
  ];
  for (const [f, message] of cases) throwsKind(f, "InvalidArgument", message);
});

test("without crypto.getRandomValues, a seed is needed", () => {
  const crypto = Object.getOwnPropertyDescriptor(globalThis, "crypto");
  Object.defineProperty(globalThis, "crypto", { value: undefined, configurable: true });
  try {
    throwsKind(
      () => pf.elefanGa(alba, { ma: 7, popSize: 20, maxiter: 2 }),
      "InvalidArgument",
      /no seed was given, and crypto.getRandomValues is not available/,
    );
    assert.equal(pf.elefanGa(alba, { ...SHORT, maxiter: 2 }).seed, 3);
  } finally {
    Object.defineProperty(globalThis, "crypto", crypto);
  }
});
