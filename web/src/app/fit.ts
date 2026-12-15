// The fit (DESIGN.md, Behaviour, "The fit runs in the Web Worker"; boards docs/design/fit.html
// and results.html; #24, #107): the rail's section 4 as typed, for `ELEFAN_GA` and `ELEFAN_SA`,
// its checks before a run, the run in the ELEFAN worker with its progress, and this session's
// runs, in memory only. The numbers of a run (the estimates, `phiL`, `Rn`, the fitness per
// generation or step, the bounds searched) are the package's `GaFit` and `SaFit`; this file
// reads settings and keeps state.

import type { GaFit, GaProgress, GrowthPar, LfqArrays, SaFit, SaProgress } from "parrotfish-wasm";
import { create } from "zustand";
import { parseNumber } from "./format";
import type { LoadedData } from "./store";

/** The fits section 4 runs, by TropFishR's names. */
export type FitMethod = "ELEFAN_GA" | "ELEFAN_SA";

/** The growth parameters ELEFAN_GA and ELEFAN_SA search, by the package's keys. */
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

/**
 * The simulated annealing's settings, as typed (`ELEFAN_SA`'s arguments). An empty field is R's
 * `NULL`: no time limit, GenSA's 5000 steps, never stop for want of a better score.
 */
export interface SaSettings {
  /** `SA_time`, in seconds; TropFishR's default 60. */
  saTime: string;
  /** `maxit`: the most temperature steps. */
  maxit: string;
  /** `nb.stop.improvement`: stop after this many steps without a better score. */
  nbStopImprovement: string;
  /** `SA_temp`: the starting temperature; TropFishR's default 1e5. */
  saTemp: string;
  /** GenSA's seed; empty is 100377, the one R's GenSA always uses. */
  seed: string;
}

export type SaField = keyof SaSettings;

/**
 * The seed R's GenSA 1.1.15 always uses: it ignores its `seed` control and sets `idum_ =
 * -100377` (TECHNICAL.md, ELEFAN_SA, "The seed"). Only this seed's runs can be repeated in R.
 */
export const GENSA_SEED = 100377;

/** GenSA's default `maxit`, the most temperature steps when `maxit` is `NULL`. */
export const GENSA_MAXIT = 5000;

/** GenSA's R package, whose `GenSA()` the core ports (TECHNICAL.md, "GenSA::GenSA()"). */
export const GENSA_VERSION = "1.1.15";

/** `ELEFAN_SA`'s defaults (`R/ELEFAN_SA.R`): `SA_time = 60`, `maxit = NULL`, `SA_temp = 1e5`. */
export const SA_DEFAULTS: SaSettings = {
  saTime: "60",
  maxit: "",
  nbStopImprovement: "",
  saTemp: "1e5",
  seed: String(GENSA_SEED),
};

/**
 * `ELEFAN_SA`'s default `init_par` (`R/ELEFAN_SA.R`, line 152): `list(Linf = 50, K = 0.5,
 * t_anchor = 0.5, C = 0, ts = 0)`, `Linf` 50 whatever the data (TECHNICAL.md, ELEFAN_SA, R
 * behaviour reproduced on purpose, 1).
 */
export const SA_INIT: Record<GaParam, number> = { Linf: 50, K: 0.5, tAnchor: 0.5, C: 0, ts: 0 };

/** Section 4's settings, as typed (DESIGN.md: "Settings show what the user typed"). */
export interface FitSettings {
  method: FitMethod;
  /** `seasonalised`. TropFishR's default is `FALSE`. */
  seasonalised: boolean;
  /**
   * `low_par` and `up_par` as typed; a parameter left out has TropFishR's default, which the
   * field shows (`defaultBounds`), and is left out of the options so the package fills it in.
   */
  low: Partial<Record<GaParam, string>>;
  up: Partial<Record<GaParam, string>>;
  /** `ELEFAN_SA`'s `init_par` as typed; a parameter left out has R's default (`SA_INIT`). */
  init: Partial<Record<GaParam, string>>;
  ga: GaSettings;
  sa: SaSettings;
  /** `ELEFAN_GA`'s seed. Empty: a new seed, drawn by the package when the run starts. */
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
  method: "ELEFAN_GA",
  seasonalised: false,
  low: {},
  up: {},
  init: {},
  ga: GA_DEFAULTS,
  sa: SA_DEFAULTS,
  seed: "",
};

/**
 * TropFishR's default bounds (`R/ELEFAN_GA.R`, lines 185-231; `R/ELEFAN_SA.R`, lines 186-233, the
 * same), shown in the fields: `Linf` 0.5 and 1.5 times the last mid-length
 * (`classes[n_classes]`), `K` 0.01 to 1, the others 0 to 1. For `ELEFAN_GA` a bound left at its
 * default is not sent: the package computes it, the same multiplication.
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

/** The options an `ELEFAN_SA` run posts to the worker: `elefanSa`'s, without `progress`. */
export interface SaRunOptions {
  ma: number;
  addlSqrt: boolean;
  seasonalised: boolean;
  /**
   * `init_par`, `low_par` and `up_par` of every parameter searched, as shown: typed, or
   * TropFishR's default (`SaFit` does not report them, so the exports write what was sent).
   */
  initPar: GrowthPar;
  lowPar: GrowthPar;
  upPar: GrowthPar;
  /** `SA_time` in seconds, or null (R's `NULL`: no time limit). */
  saTime: number | null;
  /** `maxit`, or null for GenSA's default (5000). */
  maxit: number | null;
  /** `nb.stop.improvement`, or null (never). */
  nbStopImprovement: number | null;
  saTemp: number;
  seed: number;
}

/** The problems with the settings, tied to their fields; each message in the app's words. */
export interface FitErrors {
  /**
   * A bound or `init_par` that is not a number, or a pair whose lower bound is above the upper
   * (`ELEFAN_SA`: not below it, as GenSA requires).
   */
  bounds: Partial<
    Record<GaParam, { low?: boolean; up?: boolean; init?: boolean; message: string }>
  >;
  ga: Partial<Record<GaField, string>>;
  sa: Partial<Record<SaField, string>>;
  seed?: string;
}

export interface ReadFit {
  method: "ELEFAN_GA";
  /** The options, without the seed, when every setting can be used. */
  options: Omit<GaRunOptions, "seed"> | null;
  /** The seed typed, or null for a new one. */
  seed: number | null;
  errors: FitErrors;
  /** How many settings to fix, a bound pair counting once (the Run button says it). */
  count: number;
}

export interface ReadSa {
  method: "ELEFAN_SA";
  /** The options, the seed included, when every setting can be used. */
  options: SaRunOptions | null;
  errors: FitErrors;
  /** How many settings to fix, a parameter's row counting once. */
  count: number;
  /**
   * Starting values outside their bounds, which R allows: GenSA scores the start with its
   * penalty (TECHNICAL.md, ELEFAN_SA, R behaviour reproduced on purpose, 1).
   */
  outside: { param: GaParam; init: number; low: number; up: number }[];
}

/** Section 4 read for the method chosen. */
export type ReadSettings = ReadFit | ReadSa;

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
  const errors: FitErrors = { bounds: {}, ga: {}, sa: {} };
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
    method: "ELEFAN_GA",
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

/** GenSA's seed: a whole number from 0 to 2^32 - 1 (`ElefanSaOptions.seed`). */
const U32_MAX = 4294967295;

/**
 * `ELEFAN_SA`'s settings as `elefanSa`'s options, or what is wrong with them. The checks are
 * GenSA's (`R/GenSA.R`, lines 301-320; the core's `check_inputs`: each lower bound below its
 * upper, a finite start), the types the package takes (whole numbers for `maxit` and
 * `nb.stop.improvement`, GenSA's seed from 0 to 2^32 - 1), and the app's own: `SA_time` and
 * `SA_temp` above 0. A start outside its bounds is allowed, as in R, and listed in `outside`.
 */
export function readSa(
  settings: FitSettings,
  restructure: { ma: number | null; addlSqrt: boolean },
  midLengths: Float64Array,
): ReadSa {
  const errors: FitErrors = { bounds: {}, ga: {}, sa: {} };
  const defaults = defaultBounds(midLengths);
  const initPar: GrowthPar = {};
  const lowPar: GrowthPar = {};
  const upPar: GrowthPar = {};
  const outside: ReadSa["outside"] = [];
  for (const p of searched(settings.seasonalised)) {
    const lowText = settings.low[p];
    const upText = settings.up[p];
    const initText = settings.init[p];
    const low = lowText === undefined ? defaults.low[p] : parseNumber(lowText);
    const up = upText === undefined ? defaults.up[p] : parseNumber(upText);
    const init = initText === undefined ? SA_INIT[p] : parseNumber(initText);
    if (low === null || up === null || init === null) {
      errors.bounds[p] = {
        low: low === null,
        up: up === null,
        init: init === null,
        message: `Type a number for ${R_NAME[p]}'s start and each bound.`,
      };
      continue;
    }
    if (!(low < up)) {
      errors.bounds[p] = {
        low: true,
        up: true,
        message: `The lower bound of ${R_NAME[p]} (${lowText ?? low}) is not below the upper (${upText ?? up}).`,
      };
      continue;
    }
    initPar[p] = init;
    lowPar[p] = low;
    upPar[p] = up;
    if (init < low || init > up) outside.push({ param: p, init, low, up });
  }

  const a = settings.sa;
  const optional = (text: string) => (text.trim() === "" ? undefined : parseNumber(text));
  const saTime = optional(a.saTime);
  if (saTime === null || (saTime !== undefined && !(saTime > 0)))
    errors.sa.saTime = "Seconds, above 0; empty for no time limit.";
  const maxit = optional(a.maxit);
  if (maxit === null || (maxit !== undefined && !(Number.isInteger(maxit) && maxit >= 1)))
    errors.sa.maxit = `A whole number, 1 or more; empty for GenSA's ${GENSA_MAXIT}.`;
  const nbStop = optional(a.nbStopImprovement);
  if (nbStop === null || (nbStop !== undefined && !(Number.isInteger(nbStop) && nbStop >= 1)))
    errors.sa.nbStopImprovement = "A whole number, 1 or more; empty for never.";
  const saTemp = parseNumber(a.saTemp);
  if (saTemp === null || !(saTemp > 0)) errors.sa.saTemp = "A number above 0.";
  let seed: number | null = GENSA_SEED;
  if (a.seed.trim() !== "") {
    seed = whole(a.seed, 0);
    if (seed === null || seed > U32_MAX) {
      errors.sa.seed = `A whole number from 0 to ${U32_MAX}; empty for R's ${GENSA_SEED}.`;
      seed = null;
    }
  }

  const count =
    Object.keys(errors.bounds).length +
    Object.keys(errors.sa).length +
    (restructure.ma === null ? 1 : 0);
  return {
    method: "ELEFAN_SA",
    options:
      count === 0 && restructure.ma !== null
        ? {
            ma: restructure.ma,
            addlSqrt: restructure.addlSqrt,
            seasonalised: settings.seasonalised,
            initPar,
            lowPar,
            upPar,
            saTime: saTime ?? null,
            maxit: maxit ?? null,
            nbStopImprovement: nbStop ?? null,
            saTemp: saTemp as number,
            seed: seed as number,
          }
        : null,
    errors,
    count,
    outside,
  };
}

/** Section 4 read for the method chosen (`readFit` or `readSa`). */
export function readSettings(
  settings: FitSettings,
  restructure: { ma: number | null; addlSqrt: boolean },
  midLengths: Float64Array,
): ReadSettings {
  return settings.method === "ELEFAN_SA"
    ? readSa(settings, restructure, midLengths)
    : readFit(settings, restructure, midLengths);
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

/** What every run of this session has: what it was run on, and how it went. */
interface RunBase {
  /** #1, #2, ... in this session. */
  id: number;
  data: RunData;
  /**
   * The generation (`ELEFAN_GA`) or temperature step (`ELEFAN_SA`) the user stopped the fit at
   * (Stop), or null if it ended by itself.
   */
  stoppedAt: number | null;
  /** Whether a stopped fit was kept; until then it shows Keep and Discard. */
  kept: boolean;
  /** How long it took, in milliseconds (wall clock, for reading). */
  elapsedMs: number;
}

/** An `ELEFAN_GA` run: the options posted, the seed included, and the package's result. */
export interface GaRun extends RunBase {
  method: "ELEFAN_GA";
  options: GaRunOptions;
  fit: GaFit;
  /** The `run` counter of the last generation (`GaProgress.run`). */
  runCount: number;
}

/** An `ELEFAN_SA` run: the options posted, the package's result, and its steps. */
export interface SaRun extends RunBase {
  method: "ELEFAN_SA";
  options: SaRunOptions;
  fit: SaFit;
  /** The best score after each temperature step (`SaProgress.RnMax`), for the chart. */
  best: number[];
  /** The last step's temperature and evaluations so far (`SaProgress`), if a step ran. */
  temperature: number | null;
  evaluations: number;
  /** GenSA's `maxit` of the run: as posted, or its default. */
  maxit: number;
}

/** A run of this session. */
export type FitRun = GaRun | SaRun;

/** A run as `addRun` takes it, before it has its number. */
export type NewRun = Omit<GaRun, "id"> | Omit<SaRun, "id">;

/** What section 4 and the progress panel show. */
export type FitPhase =
  | { phase: "idle" }
  | {
      phase: "running";
      method: "ELEFAN_GA";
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
  | {
      phase: "running";
      method: "ELEFAN_SA";
      seed: number;
      /** GenSA's `maxit` (its default when not set) and `SA_time` in seconds, or null. */
      maxit: number;
      saTime: number | null;
      startedAt: number;
      /** The last step reported, if any. */
      last: SaProgress | null;
      /** The best score after each step so far. */
      best: number[];
    }
  | { phase: "failed"; method: FitMethod; message: string; seed: number };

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
  setSa: (sa: Partial<SaSettings>) => void;
  setBound: (side: "low" | "up" | "init", param: GaParam, text: string) => void;
  /** TropFishR's default bounds (and `init_par`) again. */
  resetBounds: () => void;
  setPhase: (phase: FitPhase) => void;
  /** Adds a run and shows it. */
  addRun: (run: NewRun) => FitRun;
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
  setSa: (sa) => set((s) => ({ settings: { ...s.settings, sa: { ...s.settings.sa, ...sa } } })),
  setBound: (side, param, text) =>
    set((s) => ({
      settings: { ...s.settings, [side]: { ...s.settings[side], [param]: text } },
    })),
  resetBounds: () => set((s) => ({ settings: { ...s.settings, low: {}, up: {}, init: {} } })),
  setPhase: (phase) => set({ phase }),
  addRun: (run) => {
    const id = (get().runs.at(-1)?.id ?? 0) + 1;
    const full = { ...run, id } as FitRun;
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
  if (run.method === "ELEFAN_SA") return howSaEnded(run);
  const { fit, options } = run;
  if (run.stoppedAt !== null) return `Stopped at generation ${run.stoppedAt} of ${options.maxiter}`;
  if (fit.stop === "run")
    return `${fit.iter} of ${options.maxiter} generations: no gain for ${options.run} (run)`;
  if (fit.stop === "maxFitness")
    return `${fit.iter} of ${options.maxiter} generations: maxFitness reached`;
  return `${fit.iter} of ${options.maxiter} generations: maxiter reached`;
}

/** Why an `ELEFAN_SA` run ended (`SaFit.stop`), in words. */
function howSaEnded(run: SaRun): string {
  const { fit, options, maxit } = run;
  if (run.stoppedAt !== null) return `Stopped at step ${run.stoppedAt} of ${maxit}`;
  switch (fit.stop) {
    case "saTime":
      return `${fit.iter} steps in ${options.saTime} s: SA_time reached`;
    case "nbStopImprovement":
      return `${fit.iter} of ${maxit} steps: no better score for ${options.nbStopImprovement} (nb.stop.improvement)`;
    case "maxCall":
      return `${fit.iter} of ${maxit} steps: GenSA's max.call reached`;
    default:
      return `${fit.iter} of ${maxit} steps: maxit reached`;
  }
}

/**
 * The `maxit` that repeats a run: a run stopped after step k is the run with `maxit = k + 1`,
 * since GenSA's last step runs no Markov chain (`stepRecord == maxStep_` ends the run first;
 * TECHNICAL.md, "The fit in the app"). Otherwise the `maxit` posted, or null for GenSA's default.
 */
export function saMaxitOf(run: SaRun): number | null {
  return run.stoppedAt !== null ? run.stoppedAt + 1 : run.options.maxit;
}

/**
 * Whether R's `ELEFAN_SA` gives the run's estimates: only with GenSA's seed (R's GenSA ignores
 * any other), and not for a run its time limit ended (R measures CPU time, the app the clock).
 */
export function saRepeatsInR(run: SaRun): boolean {
  return run.options.seed === GENSA_SEED && run.fit.stop !== "saTime";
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
