// ELEFAN's fits in a worker: ElefanWorker and ElefanGaWorker (js/elefan-client.js) driving
// js/elefan-protocol.js in a Node.js worker_threads Worker, as the web app drives
// js/elefan-worker.js in a Web Worker. Progress, the result, the seed, errors, cancelling
// (terminating the worker) and stopping early (a "stop" message, #59), for elefanGa (through
// ElefanGaWorker's `fit`, its API before the worker ran the other fits), elefanRsa, elefanSa,
// elefanGaBoot and elefanSaBoot.

import { strict as assert } from "node:assert";
import { readFileSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";
import { Worker } from "node:worker_threads";

import { ElefanGaWorker, ElefanWorker } from "../../js/elefan-client.js";
import { pf, reference } from "./reference.mjs";

const workerUrl = new URL("./elefan-worker.node.mjs", import.meta.url);
const alba = readFileSync(join(reference, "output/elefan_ga/elefan_ga_alba/input.csv"), "utf8");
const lfq = pf.LfqData.fromCsv(alba);
// A short fit, and one that runs until stopped (a generation takes about a millisecond).
const SHORT = { ma: 7, popSize: 20, maxiter: 10, seed: 3 };
const ENDLESS = { ma: 7, popSize: 20, maxiter: 1e6, run: 1e6, seed: 3 };

/** An ElefanGaWorker on worker_threads, counting the workers it makes. */
function makeWorker() {
  const made = [];
  const fits = new ElefanGaWorker(() => {
    const worker = new Worker(workerUrl);
    made.push(worker);
    return worker;
  });
  return { fits, made };
}

/** Resolves after `n` progress reports, with a control that also aborts `controller`. */
function afterProgress(n, controller) {
  const seen = [];
  let resolve;
  const reached = new Promise((r) => (resolve = r));
  const onProgress = (g) => {
    seen.push(g);
    if (seen.length === n) {
      controller?.abort();
      resolve();
    }
  };
  return { seen, reached, onProgress };
}

test("a fit in a worker reports each generation and gives elefanGa's result", async () => {
  const { fits } = makeWorker();
  const seen = [];
  const result = await fits.fit(lfq, SHORT, { onProgress: (g) => seen.push(g) });
  assert.deepEqual(result, pf.elefanGa(lfq, SHORT));
  assert.deepEqual(
    seen.map((g) => g.iter),
    Array.from({ length: result.iter }, (_, i) => i + 1),
  );
  assert.deepEqual(Float64Array.from(seen, (g) => g.bestFitness), result.bestFitness);
  assert.equal(fits.busy, false);
  // The arrays of an LfqData are taken too, and the worker is reused.
  assert.deepEqual(await fits.fit(lfq.toArrays(), SHORT), result);
  fits.terminate();
});

test("without a seed, the worker draws one and reports it", async () => {
  const { fits } = makeWorker();
  const { seed: _, ...unseeded } = SHORT;
  const result = await fits.fit(lfq, unseeded);
  assert.ok(Number.isInteger(result.seed) && result.seed >= 0 && result.seed < 2 ** 31);
  // The reported seed repeats the run.
  assert.deepEqual(pf.elefanGa(lfq, { ...unseeded, seed: result.seed }), result);
  fits.terminate();
});

test("errors come back as ParrotfishErrors with their kind", async () => {
  const { fits } = makeWorker();
  await assert.rejects(fits.fit(lfq, { ...SHORT, elitism: 21 }), (e) => {
    assert.equal(e.name, "ParrotfishError");
    assert.equal(e.kind, "InvalidGaSetting");
    assert.match(e.message, /elitism \(21\) cannot be larger than the population size \(20\)/);
    return true;
  });
  await assert.rejects(fits.fit(lfq, { ...SHORT, popsize: 20 }), { kind: "InvalidArgument" });
  await assert.rejects(fits.fit({ midLengths: [1] }, SHORT), { kind: "InvalidArgument" });
  // Rejected before posting.
  await assert.rejects(fits.fit(lfq, { ...SHORT, progress: () => {} }), TypeError);
  // The worker still serves fits.
  assert.equal((await fits.fit(lfq, SHORT)).iter, 10);
  fits.terminate();
});

test("one fit at a time", async () => {
  const { fits } = makeWorker();
  const first = fits.fit(lfq, SHORT);
  assert.equal(fits.busy, true);
  await assert.rejects(fits.fit(lfq, SHORT), /already running/);
  await first;
  fits.terminate();
});

test("cancelling terminates the worker, and the next fit makes a new one", async () => {
  const { fits, made } = makeWorker();
  const controller = new AbortController();
  const { seen, reached, onProgress } = afterProgress(3, controller);
  const fit = fits.fit(lfq, ENDLESS, { onProgress, signal: controller.signal });
  await reached;
  await assert.rejects(fit, { name: "AbortError" });
  assert.equal(seen.length, 3, "no progress after the cancel");
  assert.equal(fits.busy, false);
  assert.equal(made.length, 1);
  // A signal already aborted rejects at once, without a worker.
  await assert.rejects(fits.fit(lfq, SHORT, { signal: controller.signal }), { name: "AbortError" });
  assert.equal(made.length, 1);
  // The next fit runs in a new worker.
  assert.deepEqual(await fits.fit(lfq, SHORT), pf.elefanGa(lfq, SHORT));
  assert.equal(made.length, 2);
  fits.terminate();
});

test("terminate rejects a running fit", async () => {
  const { fits } = makeWorker();
  const { reached, onProgress } = afterProgress(1);
  const fit = fits.fit(lfq, ENDLESS, { onProgress });
  await reached;
  fits.terminate();
  await assert.rejects(fit, { name: "AbortError" });
});

/** In-thread fit stopped by `progress` returning false after `n` steps: what a stop keeps. */
function stoppedAt(fit, options, n) {
  let steps = 0;
  return fit(lfq, { ...options, progress: () => ++steps < n });
}

test("stopping early keeps the result so far, without SharedArrayBuffer", async () => {
  // The main thread needs no SharedArrayBuffer (a page that is not cross-origin isolated).
  const shared = Object.getOwnPropertyDescriptor(globalThis, "SharedArrayBuffer");
  delete globalThis.SharedArrayBuffer;
  const { fits } = makeWorker();
  try {
    assert.equal(ElefanGaWorker.canStopEarly, true);
    const stop = new AbortController();
    const { seen, reached, onProgress } = afterProgress(5, stop);
    const fit = fits.fit(lfq, ENDLESS, { onProgress, stopSignal: stop.signal });
    await reached;
    const result = await fit;
    assert.equal(result.stop, "cancelled");
    assert.ok(result.iter >= 5, `${result.iter} generations`);
    assert.equal(seen.length, result.iter, "a progress report per generation run");
    // Bit for bit the fit stopped by progress at that generation, the one maxiter set to it gives.
    assert.deepEqual(result, stoppedAt(pf.elefanGa, ENDLESS, result.iter));
    const shorter = pf.elefanGa(lfq, { ...ENDLESS, maxiter: result.iter });
    assert.deepEqual({ ...result, stop: "maxiter" }, shorter);
    // A signal stopped before the fit starts stops it too, soon (at least one generation runs).
    const early = new AbortController();
    early.abort();
    const first = await fits.fit(lfq, ENDLESS, { stopSignal: early.signal });
    assert.equal(first.stop, "cancelled");
    assert.ok(first.iter < 1000, `${first.iter} generations`);
    assert.deepEqual(first, stoppedAt(pf.elefanGa, ENDLESS, first.iter));
  } finally {
    fits.terminate();
    Object.defineProperty(globalThis, "SharedArrayBuffer", shared);
  }
});

test("a worker that fails rejects the fit", async () => {
  const fits = new ElefanGaWorker(
    () => new Worker("throw new Error('cannot load')", { eval: true }),
  );
  await assert.rejects(fits.fit(lfq, SHORT), /cannot load/);
  assert.equal(fits.busy, false);
});

// ---- ElefanWorker: elefanRsa and elefanSa, and elefanGa by name -------------------------------

const GRID = { linfRange: [12, 13, 14], kRange: [0.5, 1, 1.5], ma: 7 };
const SA = { maxit: 30, saTime: null, ma: 7 };

test("ElefanGaWorker is an ElefanWorker, whose elefanGa is fit", async () => {
  const fits = new ElefanGaWorker(() => new Worker(workerUrl));
  assert.ok(fits instanceof ElefanWorker);
  assert.deepEqual(await fits.elefanGa(lfq, SHORT), await fits.fit(lfq, SHORT));
  fits.terminate();
});

test("elefanRsa and elefanSa in a worker report progress and give the main thread's result", async () => {
  const fits = new ElefanWorker(() => new Worker(workerUrl));
  const cells = [];
  const rsa = await fits.elefanRsa(lfq, GRID, { onProgress: (p) => cells.push(p) });
  assert.deepEqual(rsa, pf.elefanRsa(lfq, GRID));
  assert.deepEqual(
    cells.map((p) => p.cell),
    Array.from({ length: 9 }, (_, i) => i + 1),
  );
  const steps = [];
  const sa = await fits.elefanSa(lfq, SA, { onProgress: (p) => steps.push(p) });
  assert.deepEqual(sa, pf.elefanSa(lfq, SA));
  assert.deepEqual(
    steps.map((s) => s.iter),
    Array.from({ length: 29 }, (_, i) => i + 1),
  );
  assert.equal(steps.at(-1).RnMax, sa.RnMax);
  // the three in turn, in the same worker
  assert.deepEqual(await fits.elefanGa(lfq, SHORT), pf.elefanGa(lfq, SHORT));
  // a time limit, on the worker's performance.now()
  assert.equal((await fits.elefanSa(lfq, { ma: 7, saTime: 0.1 })).stop, "saTime");
  await assert.rejects(fits.elefanRsa(lfq, { ...GRID, kRange: [] }), {
    name: "ParrotfishError",
    kind: "EmptyElefanGrid",
  });
  await assert.rejects(fits.elefanSa(lfq, { ...SA, seed: -1 }), { kind: "InvalidArgument" });
  await assert.rejects(fits.elefanSa(lfq, { ...SA, progress: () => {} }), TypeError);
  fits.terminate();
});

test("stopping elefanRsa and elefanSa early keeps the result so far", async () => {
  const fits = new ElefanWorker(() => new Worker(workerUrl));
  // A grid of 10^6 cells, and 10^9 steps: each runs until stopped.
  const big = { ma: 7, linfRange: Array.from({ length: 1000 }, (_, i) => 10 + i / 100) };
  big.kRange = Array.from({ length: 1000 }, (_, i) => 0.1 + i / 500);
  let stop = new AbortController();
  let progress = afterProgress(5, stop);
  const rsa = await fits.elefanRsa(lfq, big, {
    onProgress: progress.onProgress,
    stopSignal: stop.signal,
  });
  assert.equal(rsa.cancelled, true);
  const scored = rsa.scoreMat.data.filter((v) => !Number.isNaN(v)).length;
  assert.ok(scored >= 5 && scored < 10 ** 6, `${scored} cells scored`);
  assert.deepEqual(rsa, stoppedAt(pf.elefanRsa, big, progress.seen.length));
  assert.ok(progress.seen.length < 10_000, `stopped after ${progress.seen.length} cells`);

  stop = new AbortController();
  progress = afterProgress(5, stop);
  const sa = await fits.elefanSa(
    lfq,
    { ...SA, maxit: 1e9 },
    { onProgress: progress.onProgress, stopSignal: stop.signal },
  );
  assert.equal(sa.stop, "cancelled");
  assert.ok(sa.iter >= 5, `${sa.iter} steps`);
  assert.equal(progress.seen.length, sa.iter);
  assert.ok(sa.iter < 10_000, `stopped after ${sa.iter} steps`);
  assert.deepEqual(sa, stoppedAt(pf.elefanSa, { ...SA, maxit: 1e9 }, sa.iter));
  fits.terminate();
});

test("cancelling elefanSa terminates the worker", async () => {
  const { made } = { made: [] };
  const fits = new ElefanWorker(() => {
    const worker = new Worker(workerUrl);
    made.push(worker);
    return worker;
  });
  const controller = new AbortController();
  const { seen, reached, onProgress } = afterProgress(3, controller);
  const fit = fits.elefanSa(lfq, { ...SA, maxit: 1e9 }, { onProgress, signal: controller.signal });
  await reached;
  await assert.rejects(fit, { name: "AbortError" });
  assert.equal(seen.length, 3, "no progress after the cancel");
  assert.equal((await fits.elefanRsa(lfq, GRID)).cancelled, false);
  assert.equal(made.length, 2);
  fits.terminate();
});

test("the worker rejects an unknown method", async () => {
  const worker = new Worker(workerUrl);
  const reply = new Promise((resolve) => worker.on("message", resolve));
  worker.postMessage({ type: "start", id: 1, method: "vpa", lfq: lfq.toArrays(), options: {} });
  const message = await reply;
  assert.equal(message.type, "error");
  assert.match(message.error.message, /unknown method 'vpa'/);
  await worker.terminate();
});

// ---- ElefanWorker: elefanGaBoot --------------------------------------------------------------

// A short bootstrap, and one that runs until stopped.
const BOOT = { ma: 7, popSize: 10, maxiter: 4, run: 3, nresamp: 3, seed: 3 };
const ENDLESS_BOOT = { ...BOOT, nresamp: 1e6 };

test("elefanGaBoot in a worker reports each step and gives the main thread's result", async () => {
  const fits = new ElefanWorker(() => new Worker(workerUrl));
  const seen = [];
  const inThread = [];
  const result = await fits.elefanGaBoot(lfq, BOOT, { onProgress: (p) => seen.push(p) });
  assert.deepEqual(result, pf.elefanGaBoot(lfq, { ...BOOT, progress: (p) => void inThread.push(p) }));
  assert.deepEqual(seen, inThread);
  assert.deepEqual(
    seen.filter((p) => p.kind === "resample").map((p) => p.resample),
    [1, 2, 3],
  );
  await assert.rejects(fits.elefanGaBoot(lfq, { ...BOOT, nresamp: 0 }), {
    name: "ParrotfishError",
    kind: "NoResamples",
  });
  await assert.rejects(fits.elefanGaBoot(lfq, { ...BOOT, progress: () => {} }), TypeError);
  fits.terminate();
});

test("stopping elefanGaBoot early keeps the resamples fitted so far", async () => {
  const fits = new ElefanWorker(() => new Worker(workerUrl));
  const stop = new AbortController();
  // past the first resample's fit
  const progress = afterProgress(12, stop);
  const boot = await fits.elefanGaBoot(lfq, ENDLESS_BOOT, {
    onProgress: progress.onProgress,
    stopSignal: stop.signal,
  });
  assert.equal(boot.cancelled, true);
  const done = progress.seen.filter((p) => p.kind === "resample").length;
  assert.ok(done >= 1 && boot.seed.length >= done, `${boot.seed.length} fits, ${done} reported`);
  assert.ok(progress.seen.length < 100_000, `stopped after ${progress.seen.length} steps`);
  // Bit for bit the run stopped by progress at that step.
  assert.deepEqual(boot, stoppedAt(pf.elefanGaBoot, ENDLESS_BOOT, progress.seen.length));
  fits.terminate();
});

// ---- ElefanWorker: elefanSaBoot --------------------------------------------------------------

// A short bootstrap (no time limit, so the worker's run is the main thread's bit for bit), and
// one that runs until stopped.
const SA_BOOT = { ma: 7, saTime: null, maxit: 5, nresamp: 3, seed: 3 };
const ENDLESS_SA_BOOT = { ...SA_BOOT, nresamp: 1e6 };

test("elefanSaBoot in a worker reports each step and gives the main thread's result", async () => {
  const fits = new ElefanWorker(() => new Worker(workerUrl));
  const seen = [];
  const inThread = [];
  const result = await fits.elefanSaBoot(lfq, SA_BOOT, { onProgress: (p) => seen.push(p) });
  assert.deepEqual(result, pf.elefanSaBoot(lfq, { ...SA_BOOT, progress: (p) => void inThread.push(p) }));
  assert.deepEqual(seen, inThread);
  assert.deepEqual(
    seen.filter((p) => p.kind === "resample").map((p) => p.resample),
    [1, 2, 3],
  );
  await assert.rejects(fits.elefanSaBoot(lfq, { ...SA_BOOT, nresamp: 0 }), {
    name: "ParrotfishError",
    kind: "NoResamples",
  });
  await assert.rejects(fits.elefanSaBoot(lfq, { ...SA_BOOT, progress: () => {} }), TypeError);
  fits.terminate();
});

test("stopping elefanSaBoot early keeps the resamples fitted so far", async () => {
  const fits = new ElefanWorker(() => new Worker(workerUrl));
  const stop = new AbortController();
  // past the first two resamples' fits (4 temperature steps and the fit each)
  const progress = afterProgress(12, stop);
  const boot = await fits.elefanSaBoot(lfq, ENDLESS_SA_BOOT, {
    onProgress: progress.onProgress,
    stopSignal: stop.signal,
  });
  assert.equal(boot.cancelled, true);
  const done = progress.seen.filter((p) => p.kind === "resample").length;
  assert.ok(done >= 2 && boot.seed.length >= done, `${boot.seed.length} fits, ${done} reported`);
  assert.ok(progress.seen.length < 100_000, `stopped after ${progress.seen.length} steps`);
  // Bit for bit the run stopped by progress at that step.
  assert.deepEqual(boot, stoppedAt(pf.elefanSaBoot, ENDLESS_SA_BOOT, progress.seen.length));
  fits.terminate();
});
