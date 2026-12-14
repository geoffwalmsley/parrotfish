// The JavaScript API of the bootstrap: elefanGaBoot and ElefanGaBootRun (options, defaults, the
// seed, progress, stopping early, a step at a time), bootSummary, bootUniSummary, lfqResample and
// catchCurveBoot (their arguments, results and error kinds). R parity is in boot.test.mjs.

import { strict as assert } from "node:assert";
import { readFileSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import { pf, reference } from "./reference.mjs";

const alba = pf.LfqData.fromCsv(
  readFileSync(join(reference, "output/elefan_ga_boot/boot_example/input.csv"), "utf8"),
);
// boot_example's settings, with fewer resamples
const EXAMPLE = {
  lowPar: { Linf: 8, K: 0.1, tAnchor: 0 },
  upPar: { Linf: 15, K: 5, tAnchor: 1 },
  popSize: 30,
  maxiter: 20,
  run: 10,
  ma: 7,
};
const SMALL = { popSize: 10, maxiter: 4, run: 3, ma: 7 };
const boot = pf.elefanGaBoot(alba, { ...EXAMPLE, seed: 1, nresamp: 8 });

/** Asserts that `f` throws a ParrotfishError of `kind` whose message matches `message`. */
function throwsKind(f, kind, message) {
  assert.throws(f, (e) => {
    assert.equal(e.name, "ParrotfishError");
    assert.equal(e.kind, kind, e.message);
    if (message) assert.match(e.message, message);
    return true;
  });
}

/** elefanGaBoot with `progress` returning false from its `n`th call on: what a stop at step `n` keeps. */
function stoppedAt(options, n) {
  let calls = 0;
  return pf.elefanGaBoot(alba, { ...options, progress: () => ++calls < n });
}

// ---- elefanGaBoot ----------------------------------------------------------------------------

test("elefanGaBoot returns the fits with R's names", () => {
  assert.deepEqual(Object.keys(boot), [
    "bootRaw", "seed", "RnMax", "seasonalised", "baseSeed", "cancelled", "ncohort", "iter", "stop",
  ]);
  assert.deepEqual(Object.keys(boot.bootRaw), ["Linf", "K", "tAnchor", "phiL", "agemax"]);
  for (const column of [...Object.values(boot.bootRaw), boot.seed, boot.RnMax, boot.iter]) {
    assert.ok(column instanceof Float64Array);
    assert.equal(column.length, 8);
  }
  // resample x uses seed + x
  assert.deepEqual([...boot.seed], [2, 3, 4, 5, 6, 7, 8, 9]);
  assert.equal(boot.baseSeed, 1);
  assert.equal(boot.cancelled, false);
  assert.equal(boot.seasonalised, false);
  assert.equal(boot.stop.length, 8);
  // boot_example's first fit, R's
  assert.equal(boot.bootRaw.Linf[0], 10.761332258582115);
  assert.equal(boot.RnMax[0], 0.50599641382153737);
});

test("elefanGaBoot takes ELEFAN_GA_boot's defaults, and seasonalised fits C and ts", () => {
  const progress = [];
  pf.elefanGaBoot(alba, { seed: 3, nresamp: 1, ma: 7, progress: (p) => void progress.push(p) });
  assert.equal(progress[0].maxiter, 50); // ELEFAN_GA_boot's default, not ELEFAN_GA's 200
  const seasonal = pf.elefanGaBoot(alba, { ...SMALL, seasonalised: true, seed: 2, nresamp: 2 });
  assert.deepEqual(Object.keys(seasonal.bootRaw), ["Linf", "K", "tAnchor", "C", "ts", "phiL", "agemax"]);
  assert.equal(seasonal.seasonalised, true);
});

test("binSize re-bins each resample; null and NaN are R's NA", () => {
  const plain = pf.elefanGaBoot(alba, { ...SMALL, seed: 5, nresamp: 2 });
  assert.deepEqual(pf.elefanGaBoot(alba, { ...SMALL, seed: 5, nresamp: 2, binSize: NaN }), plain);
  assert.deepEqual(pf.elefanGaBoot(alba, { ...SMALL, seed: 5, nresamp: 2, binSize: null }), plain);
  const rebinned = pf.elefanGaBoot(alba, { ...SMALL, seed: 5, nresamp: 2, binSize: 2 });
  assert.notDeepEqual(rebinned.bootRaw.Linf, plain.bootRaw.Linf);
});

test("without a seed, one is drawn and reported", () => {
  const drawn = pf.elefanGaBoot(alba, { ...SMALL, nresamp: 2 });
  assert.ok(Number.isInteger(drawn.baseSeed));
  assert.deepEqual(pf.elefanGaBoot(alba, { ...SMALL, nresamp: 2, seed: drawn.baseSeed }), drawn);
});

test("elefanGaBoot's errors", () => {
  throwsKind(() => pf.elefanGaBoot(alba, { ...SMALL, nresamp: 0 }), "NoResamples");
  throwsKind(() => pf.elefanGaBoot(alba, { ...SMALL, seed: 2 ** 31 - 2, nresamp: 2 }), "SeedOutOfRange");
  throwsKind(() => pf.elefanGaBoot(alba, { ...SMALL, nresamp: -1 }), "InvalidArgument", /nresamp/);
  throwsKind(() => pf.elefanGaBoot(alba, { ...SMALL, nresamps: 2 }), "InvalidArgument", /no option 'nresamps'/);
  throwsKind(() => pf.elefanGaBoot(alba, { ...SMALL, popSize: 0, nresamp: 1 }), "InvalidGaSetting");
  throwsKind(() => pf.elefanGaBoot(alba, { ...SMALL, progress: 1 }), "InvalidArgument", /progress/);
});

test("progress sees each generation, then each resample", () => {
  const progress = [];
  const b = pf.elefanGaBoot(alba, { ...SMALL, seed: 1, nresamp: 3, progress: (p) => void progress.push(p) });
  const expected = [];
  b.iter.forEach((n, i) => {
    for (let g = 0; g < n; g++) expected.push(`generation ${i + 1}`);
    expected.push(`resample ${i + 1}`);
  });
  assert.deepEqual(
    progress.map((p) => `${p.kind} ${p.resample}`),
    expected,
  );
  const generation = progress[0];
  assert.deepEqual(Object.keys(generation).sort(), [
    "bestFitness", "iter", "kind", "maxiter", "meanFitness", "nresamp", "resample", "run",
  ]);
  for (const p of progress.filter((p) => p.kind === "resample")) {
    const i = p.resample - 1;
    assert.equal(p.nresamp, 3);
    assert.equal(p.fit.Linf, b.bootRaw.Linf[i]);
    assert.equal(p.fit.seed, b.seed[i]);
    assert.equal(p.fit.RnMax, b.RnMax[i]);
    assert.equal(p.fit.stop, b.stop[i]);
    assert.equal(p.fit.C, 0);
  }
});

test("progress returning false keeps the fits so far", () => {
  const full = pf.elefanGaBoot(alba, { ...SMALL, seed: 1, nresamp: 3 });
  const afterTwo = pf.elefanGaBoot(alba, {
    ...SMALL,
    seed: 1,
    nresamp: 3,
    progress: (p) => !(p.kind === "resample" && p.resample === 2),
  });
  assert.equal(afterTwo.cancelled, true);
  assert.deepEqual([...afterTwo.seed], [2, 3]);
  assert.deepEqual([...afterTwo.bootRaw.Linf], [...full.bootRaw.Linf.slice(0, 2)]);
  // during a resample: it is dropped
  const during = pf.elefanGaBoot(alba, {
    ...SMALL,
    seed: 1,
    nresamp: 3,
    progress: (p) => !(p.kind === "generation" && p.resample === 2 && p.iter === 1),
  });
  assert.deepEqual([...during.seed], [2]);
  // at the generation that ends a resample's genetic algorithm: R's fit, kept, and no more calls
  const calls = [];
  const atEnd = pf.elefanGaBoot(alba, {
    ...SMALL,
    seed: 1,
    nresamp: 3,
    progress: (p) => {
      calls.push(p.kind);
      return !(p.kind === "generation" && p.iter === full.iter[0]);
    },
  });
  assert.deepEqual([...atEnd.seed], [2]);
  assert.equal(atEnd.cancelled, true);
  assert.equal(calls.at(-1), "generation");
});

test("an exception in progress stops the run and is rethrown", () => {
  const thrown = new Error("enough");
  assert.throws(
    () =>
      pf.elefanGaBoot(alba, {
        ...SMALL,
        seed: 1,
        nresamp: 3,
        progress: (p) => {
          if (p.kind === "resample") throw thrown;
        },
      }),
    (e) => e === thrown,
  );
});

// ---- ElefanGaBootRun -------------------------------------------------------------------------

test("ElefanGaBootRun steps through elefanGaBoot, and stops where it stops", () => {
  const options = { ...SMALL, seed: 1, nresamp: 3 };
  const progress = [];
  const full = pf.elefanGaBoot(alba, { ...options, progress: (p) => void progress.push(p) });
  const run = new pf.ElefanGaBootRun(alba, options);
  assert.equal(run.seed, 1);
  const steps = [];
  while (!run.done) steps.push(run.step());
  assert.equal(run.step(), undefined);
  assert.equal(run.fitted, 3);
  assert.deepEqual(steps, progress);
  assert.deepEqual(run.finish(), full);
  assert.throws(() => run.step(), /finished or failed/);
  run.free();
  // finished after k steps: elefanGaBoot stopped by progress at step k, for every k
  for (let k = 0; k <= progress.length; k++) {
    const r = new pf.ElefanGaBootRun(alba, options);
    for (let i = 0; i < k; i++) r.step();
    const result = r.finish();
    r.free();
    if (k === progress.length) assert.deepEqual(result, full, `k = ${k}`);
    else if (k > 0) assert.deepEqual(result, stoppedAt(options, k), `k = ${k}`);
    else assert.deepEqual([...result.seed], [], "no step");
  }
});

test("ElefanGaBootRun takes no progress, and reports errors at the step that has them", () => {
  assert.throws(() => new pf.ElefanGaBootRun(alba, { ...SMALL, progress: () => {} }), /takes no progress/);
  throwsKind(() => new pf.ElefanGaBootRun(alba, { ...SMALL, nresamp: 0 }), "NoResamples");
  const run = new pf.ElefanGaBootRun(alba, { ...SMALL, popSize: 0, nresamp: 1, seed: 1 });
  throwsKind(() => run.step(), "InvalidGaSetting");
  assert.equal(run.done, true);
  run.free();
  const drawn = new pf.ElefanGaBootRun(alba, { ...SMALL, nresamp: 1 });
  assert.ok(Number.isInteger(drawn.seed));
  drawn.free();
});

// ---- bootSummary -----------------------------------------------------------------------------

test("bootSummary of elefanGaBoot", () => {
  const s = pf.bootSummary(boot);
  assert.deepEqual(Object.keys(s), [
    "names", "RnMax", "maxDen", "median", "CI", "multiCI", "density", "warning",
  ]);
  assert.deepEqual(s.names, ["Linf", "K", "tAnchor", "phiL", "agemax"]);
  assert.deepEqual([...s.RnMax], [...boot.RnMax].map((v) => Math.round(v * 1000) / 1000));
  for (const key of ["maxDen", "median", "CI", "multiCI"]) assert.deepEqual(Object.keys(s[key]), s.names);
  const [lo, up] = s.CI.K;
  assert.ok(lo <= s.median.K && s.median.K <= up);
  assert.deepEqual(s.density.H.shape, [3, 3]);
  assert.equal(s.density.estimate.length, 8);
  assert.equal(s.density.inCi.length, 8);
  assert.equal(s.maxDen.Linf, boot.bootRaw.Linf[s.density.maxIndex]);
  assert.equal(s.warning, null);
  const narrow = pf.bootSummary(boot, { CI: 50, agemax: 4 });
  assert.ok(narrow.CI.K[0] >= lo);
  assert.equal(narrow.maxDen.agemax, 4);
});

test("bootSummary falls back with R's warning", () => {
  const few = {
    bootRaw: Object.fromEntries(Object.entries(boot.bootRaw).map(([k, v]) => [k, v.slice(0, 3)])),
    RnMax: boot.RnMax.slice(0, 3),
  };
  const s = pf.bootSummary(few);
  assert.equal(s.density, null);
  assert.match(s.warning, /^The bootstrap results cannot be summarised/);
  assert.ok(Number.isNaN(s.maxDen.Linf));
  assert.ok(!Number.isNaN(s.median.K));
});

test("bootSummary's errors", () => {
  const raw = { Linf: [1], K: [1], tAnchor: [0.1] };
  throwsKind(() => pf.bootSummary({ bootRaw: { ...raw, M: [1] }, RnMax: [0.5] }), "InvalidArgument", /unknown column 'M'/);
  throwsKind(() => pf.bootSummary({ bootRaw: { Linf: [1], K: [1] }, RnMax: [0.5] }), "InvalidArgument", /no tAnchor/);
  throwsKind(() => pf.bootSummary({ bootRaw: { ...raw, C: [0.5] }, RnMax: [0.5] }), "InvalidArgument", /both C and ts/);
  throwsKind(() => pf.bootSummary({ bootRaw: raw, RnMax: [0.5, 0.6] }), "InvalidArgument", /has 2 values, for 1 resamples/);
  throwsKind(() => pf.bootSummary({ bootRaw: raw }), "InvalidArgument", /RnMax/);
  throwsKind(() => pf.bootSummary({ RnMax: [0.5] }), "InvalidArgument", /bootRaw/);
  throwsKind(() => pf.bootSummary({ bootRaw: { Linf: [], K: [], tAnchor: [] }, RnMax: [] }), "NoResamples");
  throwsKind(() => pf.bootSummary(boot, { CI: 101 }), "InvalidCi");
  throwsKind(() => pf.bootSummary(boot, { ci: 90 }), "InvalidArgument", /no option 'ci'/);
});

// ---- bootUniSummary --------------------------------------------------------------------------

test("bootUniSummary", () => {
  assert.deepEqual(pf.bootUniSummary([NaN, 7, Infinity, null, 7]), { maxDen: 7, median: 7, CI: [7, 7] });
  const none = pf.bootUniSummary([NaN, Infinity]);
  assert.ok(Number.isNaN(none.maxDen) && Number.isNaN(none.median));
  const spread = pf.bootUniSummary(
    Array.from({ length: 50 }, (_, i) => i / 49),
    { CI: 90 },
  );
  assert.ok(Math.abs(spread.CI[0] - 0.05) < 1e-12 && Math.abs(spread.CI[1] - 0.95) < 1e-12);
  assert.equal(pf.bootUniSummary(3).median, 3);
  throwsKind(() => pf.bootUniSummary("x"), "InvalidArgument");
});

// ---- lfqResample -----------------------------------------------------------------------------

test("lfqResample with a seed or a boot object", () => {
  const one = pf.lfqResample(alba, { seed: 2 });
  assert.ok(one instanceof pf.LfqData);
  const [a, b] = [one.toArrays(), alba.toArrays()];
  assert.deepEqual(a.midLengths, b.midLengths);
  assert.deepEqual(a.dates, b.dates);
  // each sample keeps its number of fish
  const sums = (m) =>
    Array.from({ length: m.shape[1] }, (_, j) =>
      Array.from({ length: m.shape[0] }, (_, i) => m.data[i * m.shape[1] + j]).reduce((x, y) => x + y, 0),
    );
  assert.deepEqual(sums(a.catch), sums(b.catch));
  const sets = pf.lfqResample(alba, { boot });
  assert.equal(sets.length, 8);
  assert.deepEqual(sets[0].toArrays(), a); // boot's first seed is 2
  for (const s of sets) s.free();
  const ten = pf.lfqResample(alba, { seed: 1, sampSize: 10 });
  assert.deepEqual(sums(ten.toArrays().catch), Array(alba.nSamples).fill(10));
  assert.deepEqual(pf.lfqResample(alba, { seed: 1, sampSize: NaN }).toArrays(), pf.lfqResample(alba, { seed: 1 }).toArrays());
  one.free();
  ten.free();
});

test("lfqResample's errors", () => {
  throwsKind(() => pf.lfqResample(alba, {}), "InvalidArgument", /give seed .* or boot/);
  throwsKind(() => pf.lfqResample(alba), "InvalidArgument", /give seed/);
  throwsKind(() => pf.lfqResample(alba, { seed: 1, boot }), "InvalidArgument", /not both/);
  throwsKind(() => pf.lfqResample(alba, { seed: 2 ** 31 }), "InvalidArgument", /seed/);
  throwsKind(() => pf.lfqResample(alba, { seed: -(2 ** 31) }), "InvalidSeed");
  throwsKind(() => pf.lfqResample(alba, { boot: { bootRaw: {} } }), "InvalidArgument", /boot must have seed/);
  throwsKind(() => pf.lfqResample(alba, { boot: { seed: [1.5] } }), "InvalidArgument", /whole numbers/);
  throwsKind(() => pf.lfqResample(alba, { boot: { seed: [] } }), "InvalidSeed");
  throwsKind(() => pf.lfqResample(alba, { seed: 1, sampSize: -1 }), "ResampleSize");
});

// ---- catchCurveBoot --------------------------------------------------------------------------

test("catchCurveBoot's result", () => {
  const cc = pf.catchCurveBoot(alba, boot, { calcOgive: true, yearCombine: true });
  assert.deepEqual(Object.keys(cc), [
    "Z", "FM", "L50", "L75", "maxDen", "median", "CI", "intercept", "points", "knifeEdge",
    "regint", "regInt", "skip", "noOgive", "nonIntegerCatch",
  ]);
  assert.equal(cc.Z.length, 8);
  assert.equal(cc.FM, null);
  assert.ok(cc.L50 instanceof Float64Array);
  assert.deepEqual(Object.keys(cc.median), ["Z", "L50", "L75"]);
  const [lo, up] = cc.CI.Z;
  assert.ok(lo <= cc.median.Z && cc.median.Z <= up);
  assert.equal(cc.points.length, 8);
  assert.equal(cc.knifeEdge.length, 8);
  // points counted from 1, as R's
  const [first, last] = cc.regInt[0];
  assert.ok(first >= 1 && first < last);
  assert.equal(cc.points[0].x.length, last - first + 1);
  assert.deepEqual(cc.skip, Array(8).fill(null));
  assert.equal(cc.noOgive, 0);
  assert.equal(cc.nonIntegerCatch, false);
  const plain = pf.catchCurveBoot(alba, boot, { yearCombine: true });
  assert.equal(plain.L50, null);
  assert.equal(plain.knifeEdge, null);
  assert.deepEqual(Object.keys(plain.median), ["Z"]);
});

test("catchCurveBoot's natMort is a bootRaw column or values", () => {
  const m = new Float64Array(8).fill(0.5);
  const byName = pf.catchCurveBoot(alba, { ...boot, bootRaw: { ...boot.bootRaw, M: m } }, { natMort: "M", yearCombine: true });
  const byValue = pf.catchCurveBoot(alba, boot, { natMort: m, yearCombine: true });
  assert.deepEqual(byName.FM, byValue.FM);
  assert.deepEqual([...byName.FM], [...byName.Z].map((z) => z - 0.5));
  assert.deepEqual(Object.keys(byName.median), ["Z", "FM"]);
});

test("catchCurveBoot's regInt counts from 1", () => {
  const cc = pf.catchCurveBoot(alba, boot, { regInt: [5, 9], yearCombine: true });
  assert.deepEqual(cc.regInt, Array(8).fill([5, 9]));
  throwsKind(() => pf.catchCurveBoot(alba, boot, { regInt: [0, 9], yearCombine: true }), "InvalidArgument", /counted from 1/);
  throwsKind(() => pf.catchCurveBoot(alba, boot, { regInt: [1, 2, 3], yearCombine: true }), "InvalidArgument", /a pair/);
});

test("catchCurveBoot's errors", () => {
  const one = { bootRaw: { Linf: [10], K: [2] }, seed: [1] };
  throwsKind(
    () => pf.catchCurveBoot(alba, { bootRaw: { Linf: [10] }, seed: [1] }),
    "InvalidArgument",
    /The boot object requires the column\(s\) K \(in boot\$bootRaw\)/,
  );
  throwsKind(() => pf.catchCurveBoot(alba, one, { natMort: "M" }), "InvalidArgument", /requires the column\(s\) M/);
  throwsKind(() => pf.catchCurveBoot(alba, { bootRaw: { Linf: [10], K: [2] } }), "InvalidArgument", /boot must have seed/);
  throwsKind(() => pf.catchCurveBoot(alba, { bootRaw: { Linf: [10, 11], K: [2] }, seed: [1] }), "InvalidArgument", /has 2 values/);
  throwsKind(() => pf.catchCurveBoot(alba, one, { natMort: [1, 2] }), "NatMortLength");
  throwsKind(() => pf.catchCurveBoot(alba, one), "SeveralYears");
  throwsKind(() => pf.catchCurveBoot(alba, one, { calcOgive: true, cumulative: true }), "OgiveWithCumulative");
  throwsKind(() => pf.catchCurveBoot(alba, one, { yearSel: 1980 }), "YearsNotInData");
  throwsKind(() => pf.catchCurveBoot(alba, one, { yearsel: 1980 }), "InvalidArgument", /no option 'yearsel'/);
});
