// The fit (DESIGN.md, Behaviour, "The fit runs in the Web Worker"; boards docs/design/fit.html
// and results.html; #24): the rail's section 4 as typed, its checks before a run, the run in the
// ELEFAN worker with its progress, and this session's runs, in memory only. The numbers of a run
// (the estimates, `phiL`, `Rn`, the fitness per generation, the bounds searched) are the
// package's `GaFit`; this file reads settings and keeps state.

import type { GaFit, GaProgress, GrowthPar, LfqArrays } from "parrotfish-wasm";
import { create } from "zustand";
import { parseNumber } from "./format";
import type { LoadedData } from "./store";

/** The growth parameters ELEFAN_GA searches, by the package's keys. */
export type GaParam = "Linf" | "K" | "tAnchor" | "C" | "ts";

export const GA_PARAMS: readonly GaParam[] = ["Linf", "K", "tAnchor", "C", "ts"];

/** R's name of each parameter (`t_anchor`). */
export const R_NAME: Record<GaParam, string> = {
  Linf: "Linf",
  K: "K",
  tAnchor: "t_anchor",
  C: "C",
  ts: "ts",
};

/** The parameters searched: `Linf`, `K` and `t_anchor`, then `C` and `ts` when seasonalised. */
export function searched(seasonalised: boolean): readonly GaParam[] {
  return seasonalised ? GA_PARAMS : GA_PARAMS.slice(0, 3);
}

/** The genetic algorithm's settings, as typed. */
export interface GaSettings {
  popSize: string;
  maxiter: string;
  run: string;
  pmutation: string;
  pcrossover: string;
  /** Empty: TropFishR's default, `max(1, round(popSize * 0.05))`. */
  elitism: string;
}

export type GaField = keyof GaSettings;

/** Section 4's settings, as typed (DESIGN.md: "Settings show what the user typed"). */
export interface FitSettings {
  /** `seasonalised`. TropFishR's default is `FALSE`. */
  seasonalised: boolean;
  /**
   * `low_par` and `up_par` as typed; a parameter left out has TropFishR's default, which the
   * field shows (`defaultBounds`), and is left out of the options so the package fills it in.
   */
  low: Partial<Record<GaParam, string>>;
  up: Partial<Record<GaParam, string>>;
  ga: GaSettings;
  /** Empty: a new seed, drawn by the package when the run starts. */
  seed: string;
}

/** `ELEFAN_GA`'s defaults (`R/ELEFAN_GA.R`): `popSize = 100`, `maxiter = 200`, `run = 50`, ... */
export const GA_DEFAULTS: GaSettings = {
  popSize: "100",
  maxiter: "200",
  run: "50",
  pmutation: "0.1",
  pcrossover: "0.8",
  elitism: "",
};

export const FIT_DEFAULTS: FitSettings = {
  seasonalised: false,
  low: {},
  up: {},
  ga: GA_DEFAULTS,
  seed: "",
};

/**
 * TropFishR's default bounds (`R/ELEFAN_GA.R`, lines 185-231), shown in the fields: `Linf` 0.5
 * and 1.5 times the last mid-length (`classes[n_classes]`), `K` 0.01 to 1, the others 0 to 1. A
 * bound left at its default is not sent: the package computes it, the same multiplication.
 */
export function defaultBounds(midLengths: Float64Array): {
  low: Record<GaParam, number>;
  up: Record<GaParam, number>;
} {
  const last = midLengths[midLengths.length - 1] ?? Number.NaN;
  return {
    low: { Linf: last * 0.5, K: 0.01, tAnchor: 0, C: 0, ts: 0 },
    up: { Linf: last * 1.5, K: 1, tAnchor: 1, C: 1, ts: 1 },
  };
}

/** R's `round(x)` (IEC 60559: halves to even), for the default `elitism` shown. */
function rRound(x: number): number {
  const r = Math.round(x);
  return Math.abs(x % 1) === 0.5 ? 2 * Math.round(x / 2) : r;
}

/** `ELEFAN_GA`'s default `elitism`, `base::max(1, round(popSize*0.05))`, shown as "(auto)". */
export function defaultElitism(popSize: number): number {
  return Math.max(1, rRound(popSize * 0.05));
}

/** The options a run posts to the worker: `elefanGa`'s, without `progress`. */
export interface GaRunOptions {
  ma: number;
  addlSqrt: boolean;
  seasonalised: boolean;
  lowPar: GrowthPar;
  upPar: GrowthPar;
  popSize: number;
  maxiter: number;
  run: number;
  pmutation: number;
  pcrossover: number;
  elitism: number | null;
  seed: number;
}

/** The problems with the settings, tied to their fields; each message in the app's words. */
export interface FitErrors {
  /** A bound that is not a number, or a pair whose lower bound is above the upper. */
  bounds: Partial<Record<GaParam, { low?: boolean; up?: boolean; message: string }>>;
  ga: Partial<Record<GaField, string>>;
  seed?: string;
}

export interface ReadFit {
  /** The options, without the seed, when every setting can be used. */
  options: Omit<GaRunOptions, "seed"> | null;
  /** The seed typed, or null for a new one. */
  seed: number | null;
  errors: FitErrors;
  /** How many settings to fix, a bound pair counting once (the Run button says it). */
  count: number;
}

/** R's integers: `set.seed` takes -2^31 + 1 to 2^31 - 1 (-2^31 is R's NA). */
const INT_MAX = 2147483647;

function whole(text: string, min: number): number | null {
  const value = parseNumber(text);
  return value !== null && Number.isInteger(value) && value >= min ? value : null;
}

/**
 * The settings typed as `elefanGa`'s options, or what is wrong with them. The checks are
 * `ga()`'s (`maxiter` at least 1, `elitism` at most `popSize`, the probabilities from 0 to 1;
 * the core's `GaOptions::check`), the types the package takes (whole numbers, R's integers for
 * the seed), and one of the app's own: a lower bound above the upper, which R would pass to
 * `runif()`.
 */
export function readFit(
  settings: FitSettings,
  restructure: { ma: number | null; addlSqrt: boolean },
  midLengths: Float64Array,
): ReadFit {
  const errors: FitErrors = { bounds: {}, ga: {} };
  const defaults = defaultBounds(midLengths);
  const lowPar: GrowthPar = {};
  const upPar: GrowthPar = {};
  for (const p of searched(settings.seasonalised)) {
    const lowText = settings.low[p];
    const upText = settings.up[p];
    const low = lowText === undefined ? defaults.low[p] : parseNumber(lowText);
    const up = upText === undefined ? defaults.up[p] : parseNumber(upText);
    if (low === null || up === null) {
      errors.bounds[p] = {
        low: low === null,
        up: up === null,
        message: `Type a number for each bound of ${R_NAME[p]}.`,
      };
      continue;
    }
    if (low > up) {
      errors.bounds[p] = {
        low: true,
        up: true,
        message: `The lower bound of ${R_NAME[p]} (${lowText ?? low}) is above the upper (${upText ?? up}).`,
      };
      continue;
    }
    if (lowText !== undefined) lowPar[p] = low;
    if (upText !== undefined) upPar[p] = up;
  }

  const g = settings.ga;
  const popSize = whole(g.popSize, 1);
  if (popSize === null) errors.ga.popSize = "A whole number, 1 or more.";
  const maxiter = whole(g.maxiter, 1);
  if (maxiter === null) errors.ga.maxiter = "A whole number, 1 or more.";
  const run = whole(g.run, 0);
  if (run === null) errors.ga.run = "A whole number, 0 or more.";
  const probability = (text: string) => {
    const value = parseNumber(text);
    return value !== null && value >= 0 && value <= 1 ? value : null;
  };
  const pmutation = probability(g.pmutation);
  if (pmutation === null) errors.ga.pmutation = "A probability, from 0 to 1.";
  const pcrossover = probability(g.pcrossover);
  if (pcrossover === null) errors.ga.pcrossover = "A probability, from 0 to 1.";
  let elitism: number | null = null;
  if (g.elitism.trim() !== "") {
    elitism = whole(g.elitism, 0);
    if (elitism === null) errors.ga.elitism = "A whole number, 0 or more; empty for the default.";
    else if (popSize !== null && elitism > popSize) {
      errors.ga.elitism = `At most popSize (${popSize}).`;
      elitism = null;
    }
  }

  let seed: number | null = null;
  if (settings.seed.trim() !== "") {
    seed = whole(settings.seed, -INT_MAX);
    if (seed === null || seed > INT_MAX) {
      errors.seed = "A whole number from −2147483647 to 2147483647, or empty for a new one.";
      seed = null;
    }
  }

  const count =
    Object.keys(errors.bounds).length +
    Object.keys(errors.ga).length +
    (errors.seed ? 1 : 0) +
    (restructure.ma === null ? 1 : 0);
  const ok = count === 0;
  return {
    options:
      ok && restructure.ma !== null
        ? {
            ma: restructure.ma,
            addlSqrt: restructure.addlSqrt,
            seasonalised: settings.seasonalised,
            lowPar,
            upPar,
            popSize: popSize as number,
            maxiter: maxiter as number,
            run: run as number,
            pmutation: pmutation as number,
            pcrossover: pcrossover as number,
            elitism,
          }
        : null,
    seed,
    errors,
    count,
  };
}

/** The data a run was made on, as the exports and the R and Python calls name it. */
export interface RunData {
  fileName: string;
  example: boolean;
  sha256: string | null;
  unit: string;
  /** The samples left out, as columns of the file read (0-based) and their dates. */
  leftOut: { column: number; date: string }[];
  /** The file's sample count (the columns after the mid-lengths). */
  fileSamples: number;
}

export function runData(data: LoadedData): RunData {
  return {
    fileName: data.fileName,
    example: data.example,
    sha256: data.sha256,
    unit: data.unit,
    leftOut: data.leftOut.map((column) => ({ column, date: data.file.dates[column] ?? "" })),
    fileSamples: data.file.dates.length,
  };
}

/** A run of this session: what was asked, the package's result, and how it went. */
export interface FitRun {
  /** #1, #2, ... in this session. */
  id: number;
  data: RunData;
  /** The options posted, the seed included. */
  options: GaRunOptions;
  /** The package's result. */
  fit: GaFit;
  /** The generation the user stopped the fit at (Stop), or null if it ended by itself. */
  stoppedAt: number | null;
  /** Whether a stopped fit was kept; until then it shows Keep and Discard. */
  kept: boolean;
  /** The `run` counter of the last generation (`GaProgress.run`). */
  runCount: number;
  /** How long it took, in milliseconds (wall clock, for reading). */
  elapsedMs: number;
}

/** What section 4 and the progress panel show. */
export type FitPhase =
  | { phase: "idle" }
  | {
      phase: "running";
      seed: number;
      maxiter: number;
      run: number;
      startedAt: number;
      /** The last generation reported, if any. */
      last: GaProgress | null;
      /** Best and mean fitness per generation so far. */
      best: number[];
      mean: number[];
    }
  | { phase: "failed"; message: string; seed: number };

export interface FitState {
  settings: FitSettings;
  phase: FitPhase;
  /** This session's runs, in order (DESIGN.md, decision 4: in memory only). */
  runs: FitRun[];
  /** The run shown (its curves, estimates and progress), if any. */
  current: number | null;
  /** The data the runs were made on: other data clears them. */
  runsFor: LfqArrays | null;
  setSettings: (settings: Partial<FitSettings>) => void;
  setGa: (ga: Partial<GaSettings>) => void;
  setBound: (side: "low" | "up", param: GaParam, text: string) => void;
  /** TropFishR's default bounds again. */
  resetBounds: () => void;
  setPhase: (phase: FitPhase) => void;
  /** Adds a run and shows it. */
  addRun: (run: Omit<FitRun, "id">) => FitRun;
  /** Keeps a stopped run. */
  keep: (id: number) => void;
  /** Discards a stopped run, and shows the one shown before it. */
  discard: (id: number) => void;
  select: (id: number) => void;
  /** Forgets the runs (other data in use). */
  clearRuns: (lfq: LfqArrays | null) => void;
  reset: () => void;
}

export const useFitStore = create<FitState>()((set, get) => ({
  settings: FIT_DEFAULTS,
  phase: { phase: "idle" },
  runs: [],
  current: null,
  runsFor: null,
  setSettings: (settings) => set((s) => ({ settings: { ...s.settings, ...settings } })),
  setGa: (ga) => set((s) => ({ settings: { ...s.settings, ga: { ...s.settings.ga, ...ga } } })),
  setBound: (side, param, text) =>
    set((s) => ({
      settings: { ...s.settings, [side]: { ...s.settings[side], [param]: text } },
    })),
  resetBounds: () => set((s) => ({ settings: { ...s.settings, low: {}, up: {} } })),
  setPhase: (phase) => set({ phase }),
  addRun: (run) => {
    const id = (get().runs.at(-1)?.id ?? 0) + 1;
    const full = { ...run, id };
    set((s) => ({ runs: [...s.runs, full], current: id }));
    return full;
  },
  keep: (id) => set((s) => ({ runs: s.runs.map((r) => (r.id === id ? { ...r, kept: true } : r)) })),
  discard: (id) =>
    set((s) => {
      const runs = s.runs.filter((r) => r.id !== id);
      const kept = runs.filter((r) => r.stoppedAt === null || r.kept);
      return { runs, current: s.current === id ? (kept.at(-1)?.id ?? null) : s.current };
    }),
  select: (id) => set({ current: id }),
  clearRuns: (lfq) => set({ runs: [], current: null, runsFor: lfq, phase: { phase: "idle" } }),
  reset: () =>
    set({
      settings: FIT_DEFAULTS,
      phase: { phase: "idle" },
      runs: [],
      current: null,
      runsFor: null,
    }),
}));

/** The run shown, if any. */
export function currentRun(state: Pick<FitState, "runs" | "current">): FitRun | null {
  return state.runs.find((r) => r.id === state.current) ?? null;
}

/** Why the fit ended, in words (DESIGN.md: "Say how a fit ended"). */
export function howItEnded(run: FitRun): string {
  const { fit, options } = run;
  if (run.stoppedAt !== null) return `Stopped at generation ${run.stoppedAt} of ${options.maxiter}`;
  if (fit.stop === "run")
    return `${fit.iter} of ${options.maxiter} generations: no gain for ${options.run} (run)`;
  if (fit.stop === "maxFitness")
    return `${fit.iter} of ${options.maxiter} generations: maxFitness reached`;
  return `${fit.iter} of ${options.maxiter} generations: maxiter reached`;
}

/** Elapsed time as m:ss. */
export function clock(ms: number): string {
  const s = Math.floor(ms / 1000);
  return `${Math.floor(s / 60)}:${String(s % 60).padStart(2, "0")}`;
}

/** A duration for the finished line: "3.1 s", or "0.4 s". */
export function seconds(ms: number): string {
  return `${(ms / 1000).toFixed(1)} s`;
}
