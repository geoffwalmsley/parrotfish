// The JavaScript API of elefanSaBoot and ElefanSaBootRun: options, defaults, the seed, the time
// limit, progress, stopping early, a step at a time, and error kinds. R parity is in
// boot.test.mjs.

import { strict as assert } from "node:assert";
import { readFileSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import { pf, reference } from "./reference.mjs";

const alba = pf.LfqData.fromCsv(
  readFileSync(join(reference, "output/elefan_sa_boot/sa_boot_example/input.csv"), "utf8"),
);
// sa_boot_example's settings, with fewer steps
const EXAMPLE = {
  initPar: { Linf: 10, K: 1, tAnchor: 0.5 },
  lowPar: { Linf: 8, K: 0.1, tAnchor: 0 },
  upPar: { Linf: 15, K: 5, tAnchor: 1 },
  saTime: null,
  maxit: 10,
  ma: 7,
};
const boot = pf.elefanSaBoot(alba, { ...EXAMPLE, seed: 1, nresamp: 6 });

/** Asserts that `f` throws a ParrotfishError of `kind` whose message matches `message`. */
function throwsKind(f, kind, message) {
  assert.throws(f, (e) => {
    assert.equal(e.name, "ParrotfishError");
    assert.equal(e.kind, kind, e.message);
    if (message) assert.match(e.message, message);
    return true;
  });
}

/** elefanSaBoot with `progress` returning false at its `n`th call: what a stop at step `n` keeps. */
function stoppedAt(options, n) {
  let calls = 0;
  return pf.elefanSaBoot(alba, { ...options, progress: () => ++calls < n });
}

// ---- elefanSaBoot ----------------------------------------------------------------------------

test("elefanSaBoot returns the fits with R's names", () => {
  assert.deepEqual(Object.keys(boot), [
    "bootRaw", "seed", "RnMax", "seasonalised", "baseSeed", "cancelled", "ncohort", "evaluations", "iter", "stop",
  ]);
  assert.deepEqual(Object.keys(boot.bootRaw), ["Linf", "K", "tAnchor", "phiL", "agemax"]);
  for (const column of [...Object.values(boot.bootRaw), boot.seed, boot.RnMax, boot.evaluations, boot.iter]) {
    assert.ok(column instanceof Float64Array);
    assert.equal(column.length, 6);
  }
  // resample x uses seed + x
  assert.deepEqual([...boot.seed], [2, 3, 4, 5, 6, 7]);
  assert.equal(boot.baseSeed, 1);
  assert.equal(boot.cancelled, false);
  assert.equal(boot.seasonalised, false);
  assert.deepEqual([...boot.iter], [10, 10, 10, 10, 10, 10]);
  assert.deepEqual(boot.stop, ["maxit", "maxit", "maxit", "maxit", "maxit", "maxit"]);
});

test("each resample is elefanSa on lfqResample's data, with R's GenSA seed", () => {
  const datasets = pf.lfqResample(alba, { boot });
  datasets.forEach((data, i) => {
    const sa = pf.elefanSa(data, EXAMPLE);
    assert.equal(sa.Linf, boot.bootRaw.Linf[i]);
    assert.equal(sa.RnMax, boot.RnMax[i]);
    assert.equal(sa.ncohort, boot.ncohort[i]);
    assert.equal(sa.scoreTrace.length, boot.evaluations[i]);
    data.free();
  });
});

test("elefanSaBoot takes ELEFAN_SA_boot's defaults, and seasonalised fits C and ts", () => {
  const progress = [];
  const first = pf.elefanSaBoot(alba, {
    seed: 3,
    nresamp: 1,
    progress: (p) => {
      progress.push(p);
      return false;
    },
  });
  // GenSA's maxit and ELEFAN_SA's SA_temp
  assert.deepEqual([progress[0].kind, progress[0].maxit, progress[0].temperature], ["iteration", 5000, 1e5]);
  assert.equal(first.cancelled, true);
  const seasonal = pf.elefanSaBoot(alba, { seasonalised: true, seed: 2, nresamp: 2, saTime: null, maxit: 3, ma: 7 });
  assert.deepEqual(Object.keys(seasonal.bootRaw), ["Linf", "K", "tAnchor", "C", "ts", "phiL", "agemax"]);
  assert.equal(seasonal.seasonalised, true);
  assert.deepEqual(pf.bootSummary(seasonal).names, ["Linf", "K", "tAnchor", "C", "ts", "phiL", "agemax"]);
});

test("without a seed, one is drawn and reported", () => {
  const drawn = pf.elefanSaBoot(alba, { ...EXAMPLE, nresamp: 2 });
  assert.ok(Number.isInteger(drawn.baseSeed));
  assert.deepEqual(pf.elefanSaBoot(alba, { ...EXAMPLE, nresamp: 2, seed: drawn.baseSeed }), drawn);
});

test("each resample has its own time limit, measured with performance.now()", () => {
  const b = pf.elefanSaBoot(alba, { ...EXAMPLE, seed: 1, nresamp: 2, saTime: 0.05, maxit: 1e6 });
  assert.deepEqual(b.stop, ["saTime", "saTime"]);
  assert.ok([...b.iter].every((i) => i > 1));
});

test("elefanSaBoot's errors", () => {
  throwsKind(() => pf.elefanSaBoot(alba, { ...EXAMPLE, nresamp: 0 }), "NoResamples");
  throwsKind(() => pf.elefanSaBoot(alba, { ...EXAMPLE, seed: 2 ** 31 - 2, nresamp: 2 }), "SeedOutOfRange");
  throwsKind(() => pf.elefanSaBoot(alba, { ...EXAMPLE, nresamp: -1 }), "InvalidArgument", /nresamp/);
  throwsKind(() => pf.elefanSaBoot(alba, { ...EXAMPLE, ma: 4, nresamp: 1 }), "InvalidMovingAverage");
  // ELEFAN_SA_boot has no nb.stop.improvement, and its seed is the bootstrap's
  throwsKind(
    () => pf.elefanSaBoot(alba, { ...EXAMPLE, nbStopImprovement: 3 }),
    "InvalidArgument",
    /no option 'nbStopImprovement'/,
  );
  throwsKind(() => pf.elefanSaBoot(alba, { ...EXAMPLE, seed: 2 ** 31 }), "InvalidArgument", /seed/);
  throwsKind(() => pf.elefanSaBoot(alba, { ...EXAMPLE, progress: 1 }), "InvalidArgument", /progress/);
});

test("progress sees each temperature step, then each resample", () => {
  const progress = [];
  const b = pf.elefanSaBoot(alba, { ...EXAMPLE, seed: 1, nresamp: 3, progress: (p) => void progress.push(p) });
  const expected = [];
  b.iter.forEach((n, i) => {
    // every step but the one that ends the search, as elefanSa's progress
    for (let s = 1; s < n; s++) expected.push(`iteration ${i + 1}`);
    expected.push(`resample ${i + 1}`);
  });
  assert.deepEqual(
    progress.map((p) => `${p.kind} ${p.resample}`),
    expected,
  );
  assert.deepEqual(Object.keys(progress[0]), [
    "kind", "resample", "nresamp", "iter", "maxit", "temperature", "evaluations", "RnMax", "par",
  ]);
  assert.deepEqual(Object.keys(progress[0].par), ["Linf", "K", "tAnchor"]);
  for (const p of progress.filter((p) => p.kind === "resample")) {
    const i = p.resample - 1;
    assert.equal(p.nresamp, 3);
    assert.equal(p.fit.Linf, b.bootRaw.Linf[i]);
    assert.equal(p.fit.seed, b.seed[i]);
    assert.equal(p.fit.RnMax, b.RnMax[i]);
    assert.equal(p.fit.evaluations, b.evaluations[i]);
    assert.equal(p.fit.stop, b.stop[i]);
    assert.equal(p.fit.C, 0);
  }
});

test("progress returning false keeps the fits so far", () => {
  const full = pf.elefanSaBoot(alba, { ...EXAMPLE, seed: 1, nresamp: 3 });
  const afterTwo = pf.elefanSaBoot(alba, {
    ...EXAMPLE,
    seed: 1,
    nresamp: 3,
    progress: (p) => !(p.kind === "resample" && p.resample === 2),
  });
  assert.equal(afterTwo.cancelled, true);
  assert.deepEqual([...afterTwo.seed], [2, 3]);
  assert.deepEqual([...afterTwo.bootRaw.Linf], [...full.bootRaw.Linf.slice(0, 2)]);
  // during a resample's annealing: it is dropped, and progress is not called again
  const calls = [];
  const during = pf.elefanSaBoot(alba, {
    ...EXAMPLE,
    seed: 1,
    nresamp: 3,
    progress: (p) => {
      calls.push(`${p.kind} ${p.resample}`);
      return !(p.kind === "iteration" && p.resample === 2 && p.iter === 1);
    },
  });
  assert.deepEqual([...during.seed], [2]);
  assert.equal(calls.at(-1), "iteration 2");
  // after the last resample: the whole run
  const atEnd = pf.elefanSaBoot(alba, {
    ...EXAMPLE,
    seed: 1,
    nresamp: 3,
    progress: (p) => !(p.kind === "resample" && p.resample === 3),
  });
  assert.deepEqual(atEnd, full);
});

test("an exception in progress stops the run and is rethrown", () => {
  const thrown = new Error("enough");
  assert.throws(
    () =>
      pf.elefanSaBoot(alba, {
        ...EXAMPLE,
        seed: 1,
        nresamp: 3,
        progress: (p) => {
          if (p.kind === "resample") throw thrown;
        },
      }),
    (e) => e === thrown,
  );
});

// ---- ElefanSaBootRun -------------------------------------------------------------------------

test("ElefanSaBootRun steps through elefanSaBoot, and stops where it stops", () => {
  const options = { ...EXAMPLE, maxit: 5, seed: 1, nresamp: 3 };
  const progress = [];
  const full = pf.elefanSaBoot(alba, { ...options, progress: (p) => void progress.push(p) });
  const run = new pf.ElefanSaBootRun(alba, options);
  assert.equal(run.seed, 1);
  const steps = [];
  while (!run.done) steps.push(run.step());
  assert.equal(run.step(), undefined);
  assert.equal(run.fitted, 3);
  assert.deepEqual(steps, progress);
  assert.deepEqual(run.finish(), full);
  assert.throws(() => run.step(), /finished or failed/);
  run.free();
  // finished after k steps: elefanSaBoot stopped by progress at step k, for every k
  for (let k = 0; k <= progress.length; k++) {
    const r = new pf.ElefanSaBootRun(alba, options);
    for (let i = 0; i < k; i++) r.step();
    const result = r.finish();
    r.free();
    if (k === progress.length) assert.deepEqual(result, full, `k = ${k}`);
    else if (k > 0) assert.deepEqual(result, stoppedAt(options, k), `k = ${k}`);
    else assert.deepEqual([...result.seed], [], "no step");
  }
});

test("ElefanSaBootRun takes no progress, and reports errors at the step that has them", () => {
  assert.throws(() => new pf.ElefanSaBootRun(alba, { ...EXAMPLE, progress: () => {} }), /takes no progress/);
  throwsKind(() => new pf.ElefanSaBootRun(alba, { ...EXAMPLE, nresamp: 0 }), "NoResamples");
  const run = new pf.ElefanSaBootRun(alba, { ...EXAMPLE, ma: 4, nresamp: 1, seed: 1 });
  throwsKind(() => run.step(), "InvalidMovingAverage");
  assert.equal(run.done, true);
  run.free();
  const drawn = new pf.ElefanSaBootRun(alba, { ...EXAMPLE, nresamp: 1 });
  assert.ok(Number.isInteger(drawn.seed));
  drawn.free();
});

test("ElefanSaBootRun's time limit uses performance.now()", () => {
  const run = new pf.ElefanSaBootRun(alba, { ...EXAMPLE, seed: 1, nresamp: 1, saTime: 0.02, maxit: 1e6 });
  while (!run.done) run.step();
  const result = run.finish();
  run.free();
  assert.deepEqual(result.stop, ["saTime"]);
});
