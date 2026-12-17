// Running a fit in the ELEFAN worker (DESIGN.md, Behaviour, decisions 9 and 10;
// TECHNICAL.md, "Fitting in a Web Worker"): the progress of each generation (`ELEFAN_GA`),
// temperature step (`ELEFAN_SA`) or cell (`ELEFAN`), redrawn at most once a frame; Stop
// (`stopSignal`), which keeps the result so far (for `ELEFAN_GA` the run `maxiter = g` would
// give, for `ELEFAN_SA` `maxit = k + 1`, for `ELEFAN` the cells scored); and cancel (`signal`),
// which ends the worker and keeps nothing, used only when a new run or leaving the page replaces
// the fit.

import type { GaProgress, RsaProgress, SaProgress } from "parrotfish-wasm";
import { elefanWorker } from "../wasm/elefanWorker";
import type { Parrotfish } from "../wasm/parrotfish";
import {
  GENSA_MAXIT,
  type ReadRsa,
  type ReadSa,
  type ReadSettings,
  type RsaRunOptions,
  runData,
  useFitStore,
} from "./fit";
import type { LoadedData } from "./store";
import { useWorkspaceStore } from "./workspace";

interface Active {
  stop: AbortController;
  cancel: AbortController;
  /** Whether the user pressed Stop (or Escape). */
  stopped: boolean;
}

let active: Active | null = null;

/** Whether a fit is running. */
export function fitRunning(): boolean {
  return active !== null;
}

/**
 * Starts the fit chosen in section 4 with the settings read (`readSettings`), on the data in use.
 * `ELEFAN_GA`: the seed typed, or one drawn by the package (`drawSeed`) and put in the seed field,
 * so the progress panel shows it and "Run again" repeats the run. `ELEFAN_SA`: GenSA's seed as
 * typed (100377, R's, by default); nothing is drawn.
 */
export function startFit(pf: Parrotfish, data: LoadedData, read: ReadSettings): void {
  if (!read.options) return;
  if (read.method === "ELEFAN_SA") {
    startSa(data, read);
    return;
  }
  if (read.method === "ELEFAN") {
    startRsa(pf, data, read);
    return;
  }
  cancelFit();
  const store = useFitStore.getState();
  const seed = read.seed ?? pf.drawSeed();
  store.setSettings({ seed: String(seed) });
  const options = { ...read.options, seed };
  const startedAt = performance.now();
  store.setPhase({
    phase: "running",
    method: "ELEFAN_GA",
    seed,
    maxiter: options.maxiter,
    run: options.run,
    startedAt,
    last: null,
    best: [],
    mean: [],
  });

  const me: Active = { stop: new AbortController(), cancel: new AbortController(), stopped: false };
  active = me;
  const best: number[] = [];
  const mean: number[] = [];
  let last: GaProgress | null = null;
  let frame = 0;
  const flush = () => {
    frame = 0;
    const phase = useFitStore.getState().phase;
    if (active !== me || phase.phase !== "running" || phase.method !== "ELEFAN_GA") return;
    useFitStore.getState().setPhase({ ...phase, last, best: [...best], mean: [...mean] });
  };

  elefanWorker()
    .elefanGa(data.lfq, options, {
      onProgress: (g) => {
        best.push(g.bestFitness);
        mean.push(g.meanFitness);
        last = g;
        if (!frame) frame = requestAnimationFrame(flush);
      },
      signal: me.cancel.signal,
      stopSignal: me.stop.signal,
    })
    .then(
      (fit) => {
        if (active !== me) return;
        active = null;
        cancelAnimationFrame(frame);
        const s = useFitStore.getState();
        s.addRun({
          method: "ELEFAN_GA",
          data: runData(data),
          options,
          fit,
          stoppedAt: me.stopped && fit.stop === "cancelled" ? fit.iter : null,
          kept: false,
          runCount: (last as GaProgress | null)?.run ?? 0,
          elapsedMs: performance.now() - startedAt,
        });
        s.setPhase({ phase: "idle" });
        useWorkspaceStore.getState().set({ curveSource: "fitted" });
      },
      (error: unknown) => {
        if (active !== me) return;
        active = null;
        cancelAnimationFrame(frame);
        useFitStore.getState().setPhase({
          phase: "failed",
          method: "ELEFAN_GA",
          message: error instanceof Error ? error.message : String(error),
          seed,
        });
      },
    );
}

/**
 * `elefanSa` in the worker. Each temperature step's `SaProgress` is collected (the best score so
 * far, for the chart); Stop ends the run after the step it is in, with the best fit so far
 * (`stop` `"cancelled"`), which is the run with `maxit` set to that step plus one.
 */
function startSa(data: LoadedData, read: ReadSa): void {
  const options = read.options;
  if (!options) return;
  cancelFit();
  const store = useFitStore.getState();
  const startedAt = performance.now();
  const maxit = options.maxit ?? GENSA_MAXIT;
  store.setPhase({
    phase: "running",
    method: "ELEFAN_SA",
    seed: options.seed,
    maxit,
    saTime: options.saTime,
    startedAt,
    last: null,
    best: [],
  });

  const me: Active = { stop: new AbortController(), cancel: new AbortController(), stopped: false };
  active = me;
  const best: number[] = [];
  let last: SaProgress | null = null;
  let frame = 0;
  const flush = () => {
    frame = 0;
    const phase = useFitStore.getState().phase;
    if (active !== me || phase.phase !== "running" || phase.method !== "ELEFAN_SA") return;
    useFitStore
      .getState()
      .setPhase({ ...phase, maxit: last?.maxit ?? maxit, last, best: [...best] });
  };

  elefanWorker()
    .elefanSa(data.lfq, options, {
      onProgress: (step) => {
        best.push(step.RnMax);
        last = step;
        if (!frame) frame = requestAnimationFrame(flush);
      },
      signal: me.cancel.signal,
      stopSignal: me.stop.signal,
    })
    .then(
      (fit) => {
        if (active !== me) return;
        active = null;
        cancelAnimationFrame(frame);
        const s = useFitStore.getState();
        const step = last as SaProgress | null;
        s.addRun({
          method: "ELEFAN_SA",
          data: runData(data),
          options,
          fit,
          stoppedAt: me.stopped && fit.stop === "cancelled" ? fit.iter : null,
          kept: false,
          best: [...best],
          temperature: step?.temperature ?? null,
          evaluations: fit.scoreTrace.length,
          maxit: step?.maxit ?? maxit,
          elapsedMs: performance.now() - startedAt,
        });
        s.setPhase({ phase: "idle" });
        useWorkspaceStore.getState().set({ curveSource: "fitted" });
      },
      (error: unknown) => {
        if (active !== me) return;
        active = null;
        cancelAnimationFrame(frame);
        useFitStore.getState().setPhase({
          phase: "failed",
          method: "ELEFAN_SA",
          message: error instanceof Error ? error.message : String(error),
          seed: options.seed,
        });
      },
    );
}

/**
 * `elefanRsa`'s options for a run: the grid's values from the package (`elefanGrid`, R's `seq()`
 * and `exp(seq(log(...)))` bit for bit), `linfRange` left out for R's default.
 */
export function rsaWorkerOptions(pf: Parrotfish, options: RsaRunOptions) {
  const { linfGrid, kGrid } = options;
  return {
    ma: options.ma,
    addlSqrt: options.addlSqrt,
    linfFix: options.linfFix,
    ...(linfGrid ? { linfRange: pf.elefanGrid(linfGrid.from, linfGrid.to, linfGrid.steps) } : {}),
    kRange: pf.elefanGrid(kGrid.from, kGrid.to, kGrid.steps, true),
    C: options.C,
    ts: options.ts,
    method: options.method,
    crossMax: options.crossMax,
    crossDate: options.crossDate,
    crossMidLength: options.crossMidLength,
  };
}

/**
 * `elefanRsa` in the worker, a cell at a time: its progress is the cells scored and the best
 * score so far; Stop keeps the cells scored, and the best of them (`cancelled`).
 */
function startRsa(pf: Parrotfish, data: LoadedData, read: ReadRsa): void {
  const options = read.options;
  if (!options) return;
  cancelFit();
  const store = useFitStore.getState();
  const startedAt = performance.now();
  let workerOptions: ReturnType<typeof rsaWorkerOptions>;
  try {
    workerOptions = rsaWorkerOptions(pf, options);
  } catch (error) {
    store.setPhase({
      phase: "failed",
      method: "ELEFAN",
      message: error instanceof Error ? error.message : String(error),
      seed: null,
    });
    return;
  }
  // Known before the first cell: the steps typed (the progress says it again)
  const nCells = read.cells ?? 0;
  store.setPhase({
    phase: "running",
    method: "ELEFAN",
    nCells,
    startedAt,
    last: null,
    bestRn: null,
  });

  const me: Active = { stop: new AbortController(), cancel: new AbortController(), stopped: false };
  active = me;
  let last: RsaProgress | null = null;
  let bestRn: number | null = null;
  let frame = 0;
  const flush = () => {
    frame = 0;
    const phase = useFitStore.getState().phase;
    if (active !== me || phase.phase !== "running" || phase.method !== "ELEFAN") return;
    useFitStore.getState().setPhase({ ...phase, nCells: last?.nCells ?? nCells, last, bestRn });
  };

  elefanWorker()
    .elefanRsa(data.lfq, workerOptions, {
      onProgress: (cell) => {
        // The best score so far, for reading: the scores are the package's
        if (!Number.isNaN(cell.score) && (bestRn === null || cell.score > bestRn))
          bestRn = cell.score;
        last = cell;
        if (!frame) frame = requestAnimationFrame(flush);
      },
      signal: me.cancel.signal,
      stopSignal: me.stop.signal,
    })
    .then(
      (fit) => {
        if (active !== me) return;
        active = null;
        cancelAnimationFrame(frame);
        const s = useFitStore.getState();
        const cell = last as RsaProgress | null;
        s.addRun({
          method: "ELEFAN",
          data: runData(data),
          options,
          fit,
          nCells: cell?.nCells ?? nCells,
          // Stopped before its first cell, the run scores that one (`ElefanRsaRun.finish`).
          stoppedAt: me.stopped && fit.cancelled ? Math.max(cell?.cell ?? 0, 1) : null,
          kept: false,
          elapsedMs: performance.now() - startedAt,
        });
        s.setPhase({ phase: "idle" });
        useWorkspaceStore.getState().set({ curveSource: "fitted" });
      },
      (error: unknown) => {
        if (active !== me) return;
        active = null;
        cancelAnimationFrame(frame);
        useFitStore.getState().setPhase({
          phase: "failed",
          method: "ELEFAN",
          message: error instanceof Error ? error.message : String(error),
          seed: null,
        });
      },
    );
}

/** Stop (and Escape): the fit ends after the generation, step or cell it is in; its result is kept. */
export function stopFit(): void {
  if (!active || active.stopped) return;
  active.stopped = true;
  active.stop.abort();
}

/** Cancels a running fit: the worker ends and nothing is kept (a new run, or leaving the page). */
export function cancelFit(): void {
  if (!active) return;
  const a = active;
  active = null;
  a.cancel.abort();
  if (useFitStore.getState().phase.phase === "running") {
    useFitStore.getState().setPhase({ phase: "idle" });
  }
}
