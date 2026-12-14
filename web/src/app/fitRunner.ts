// Running a fit in the ELEFAN worker (DESIGN.md, Behaviour, decisions 9 and 10;
// TECHNICAL.md, "Fitting in a Web Worker"): the progress of each generation, redrawn at most once
// a frame; Stop (`stopSignal`), which keeps the result so far, the run `maxiter` set to that
// generation would give; and cancel (`signal`), which ends the worker and keeps nothing, used
// only when a new run or leaving the page replaces the fit.

import type { GaProgress } from "parrotfish-wasm";
import { elefanWorker } from "../wasm/elefanWorker";
import type { Parrotfish } from "../wasm/parrotfish";
import { type ReadFit, runData, useFitStore } from "./fit";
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
 * Starts `elefanGa` in the worker with the settings read (`readFit`), on the data in use. The seed
 * typed, or one drawn by the package (`drawSeed`) and put in the seed field, so the progress panel
 * shows it and "Run again" repeats the run.
 */
export function startFit(pf: Parrotfish, data: LoadedData, read: ReadFit): void {
  if (!read.options) return;
  cancelFit();
  const store = useFitStore.getState();
  const seed = read.seed ?? pf.drawSeed();
  store.setSettings({ seed: String(seed) });
  const options = { ...read.options, seed };
  const startedAt = performance.now();
  store.setPhase({
    phase: "running",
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
    if (active !== me || phase.phase !== "running") return;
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
          message: error instanceof Error ? error.message : String(error),
          seed,
        });
      },
    );
}

/** Stop (and Escape): the fit ends after the generation it is in, and its result is kept. */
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
