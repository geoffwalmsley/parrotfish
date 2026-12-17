// A run's exports and code (DESIGN.md, Behaviour, "Exports" and "Run it in R"; board
// docs/design/results.html): the estimates and settings as CSV, the settings as JSON that load
// back, and the TropFishR and Python calls that give the same estimates, for `ELEFAN_GA` (#24),
// `ELEFAN_SA` (#107) and `ELEFAN` (#108, with its score surface as CSV). Text only: the numbers
// are the package's (`GaFit`, `SaFit`, `RsaFit`) and the
// settings posted, written with every digit (the shortest text that reads back as the same
// double, in R, Python and JavaScript alike).

import type { GrowthPar, RsaFit } from "parrotfish-wasm";
import { EXAMPLES } from "../data/examples";
import {
  DEFAULT_K_GRID,
  FIT_DEFAULTS,
  type FitMethod,
  type FitRun,
  type FitSettings,
  GA_DEFAULTS,
  GA_PARAMS,
  type GaParam,
  type GaRun,
  GENSA_SEED,
  GENSA_VERSION,
  type GridSpec,
  R_NAME,
  RSA_DEFAULTS,
  type RsaRun,
  type RsaSettings,
  type RunData,
  SA_DEFAULTS,
  type SaRun,
  saMaxitOf,
  saRepeatsInR,
} from "./fit";
import { exact, fileStem } from "./format";

/** The versions an export records. */
export interface Versions {
  /** parrotfish's (the package's `version()`). */
  parrotfish: string;
  /** The TropFishR commit the port follows (reference/TROPFISHR_COMMIT). */
  tropfishr: string;
}

/** The genetic algorithm's R package, whose `ga()` the core ports (TECHNICAL.md, "GA::ga()"). */
export const GA_VERSION = "3.2.5";

/** `maxiter` as the calls and the JSON give it: a stopped run is the run with `maxiter = g`. */
function maxiterOf(run: GaRun): number {
  return run.stoppedAt ?? run.options.maxiter;
}

/** The bounds searched, as the package reports them, by R's names. */
function bounds(par: GrowthPar): [string, number][] {
  return GA_PARAMS.filter((p) => typeof par[p] === "number").map((p) => [
    R_NAME[p],
    par[p] as number,
  ]);
}

/** A string as an R, Python or JSON literal: double quotes, backslash escapes. */
function quoted(text: string): string {
  return JSON.stringify(text);
}

/** The example's CSV in parrotfish's repository, for the Python call. */
function examplePath(name: string): string | undefined {
  return EXAMPLES.find((e) => e.name === name)?.path;
}

/** The base of the exports' file names: `parrotfish-synLFQ4-ELEFAN_GA-seed1111`. */
export function exportName(run: FitRun): string {
  const stopped = run.stoppedAt !== null ? `-stopped${run.stoppedAt}` : "";
  // ELEFAN draws no random numbers: no seed
  const seed = run.method === "ELEFAN" ? "" : `-seed${run.options.seed}`;
  return `parrotfish-${fileStem(run.data.fileName)}-${run.method}${seed}${stopped}`;
}

/** The R list of the bounds, over two lines: `list(Linf = 70, K = 0.25,\n t_anchor = 0, ...)`. */
function rList(par: GrowthPar, indent: string): string {
  const items = bounds(par).map(([k, v]) => `${k} = ${exact(v)}`);
  return `list(${items.slice(0, 2).join(", ")}${items.length > 2 ? `,\n${indent}${items.slice(2).join(", ")}` : ""})`;
}

/** 1-based columns of the samples left out, for R. */
function leftOutR(data: RunData): string {
  return data.leftOut.map((s) => s.column + 1).join(", ");
}

/** The R lines that make `lfq` from the run's data: `data()` or `read.csv`, the samples left out. */
function rData(data: RunData): { lines: string[]; lfq: string } {
  const lines = ["library(TropFishR)"];
  let lfq: string;
  if (data.example) {
    lines.push(`data(${data.fileName})`);
    lfq = data.fileName;
    if (data.leftOut.length > 0) {
      lines.push(`lfq <- ${data.fileName}`);
      lfq = "lfq";
    }
  } else {
    lfq = "lfq";
    lines.push(
      `csv <- read.csv(${quoted(data.fileName)}, check.names = FALSE)`,
      "lfq <- list(midLengths = csv[[1]],",
      "  dates = as.Date(names(csv)[-1]),",
      "  catch = as.matrix(csv[-1]))",
    );
  }
  if (data.leftOut.length > 0) {
    const cols = leftOutR(data);
    lines.push(
      `# Samples left out: ${data.leftOut.map((s) => s.date).join(", ")}`,
      `lfq$dates <- lfq$dates[-c(${cols})]`,
      `lfq$catch <- lfq$catch[, -c(${cols}), drop = FALSE]`,
    );
  }
  return { lines, lfq };
}

/**
 * The TropFishR call that gives the run's estimates (DESIGN.md, decision 5): the example's
 * `data()` or a `read.csv` of the file, the samples left out, and `ELEFAN_GA` (or `ELEFAN_SA`,
 * `rCallSa`) with the settings posted. Arguments at TropFishR's defaults are left out, except
 * those the board writes (`MA`, `seasonalised`, the bounds, `popSize`, `maxiter`, `run`, `seed`).
 */
export function rCall(run: FitRun): string {
  if (run.method === "ELEFAN_SA") return rCallSa(run);
  if (run.method === "ELEFAN") return rCallRsa(run);
  const { data, options, fit } = run;
  const { lines, lfq } = rData(data);
  if (run.stoppedAt !== null) {
    lines.push(
      `# Stopped at generation ${run.stoppedAt} of ${options.maxiter}:`,
      `# the run with maxiter = ${run.stoppedAt}`,
    );
  }
  const args = [`fit <- ELEFAN_GA(${lfq}, MA = ${options.ma},`];
  if (options.addlSqrt) args.push("  addl.sqrt = TRUE,");
  args.push(
    `  seasonalised = ${options.seasonalised ? "TRUE" : "FALSE"},`,
    `  low_par = ${rList(fit.lowPar, "    ")},`,
    `  up_par = ${rList(fit.upPar, "    ")},`,
    `  popSize = ${options.popSize}, maxiter = ${maxiterOf(run)},`,
  );
  const extra: string[] = [];
  if (options.pmutation !== Number(GA_DEFAULTS.pmutation))
    extra.push(`pmutation = ${exact(options.pmutation)}`);
  if (options.pcrossover !== Number(GA_DEFAULTS.pcrossover))
    extra.push(`pcrossover = ${exact(options.pcrossover)}`);
  if (options.elitism !== null) extra.push(`elitism = ${options.elitism}`);
  if (extra.length > 0) args.push(`  ${extra.join(", ")},`);
  args.push(`  run = ${options.run}, seed = ${options.seed})`);
  return [...lines, ...args].join("\n");
}

/** The Python lines that read the run's data as `lfq`, the samples left out. */
function pyData(data: RunData): string[] {
  const file = data.example ? `${data.fileName}.csv` : data.fileName;
  const lines = ["import parrotfish", ""];
  if (data.example) {
    const path = examplePath(data.fileName);
    lines.push(`# TropFishR's ${data.fileName} as CSV${path ? `: parrotfish's ${path}` : ""}`);
  }
  lines.push(`lfq = parrotfish.LfqData.from_csv(${quoted(file)})`);
  if (data.leftOut.length > 0) {
    const cols = data.leftOut.map((s) => s.column).join(", ");
    lines.push(
      `# Samples left out: ${data.leftOut.map((s) => s.date).join(", ")}`,
      `keep = [j for j in range(${data.fileSamples}) if j not in (${cols}${data.leftOut.length === 1 ? "," : ""})]`,
      "lfq = parrotfish.LfqData(lfq.mid_lengths, lfq.dates[keep], lfq.catch[:, keep])",
    );
  }
  return lines;
}

/** A Python dict of the bounds. */
function pyDict(par: GrowthPar): string {
  return `{${bounds(par)
    .map(([k, v]) => `${quoted(k)}: ${exact(v)}`)
    .join(", ")}}`;
}

/**
 * The Python call that gives the same estimates (`parrotfish.elefan.fit_ga`; TECHNICAL.md,
 * "Python API"), on the same CSV file.
 */
export function pythonCall(run: FitRun): string {
  if (run.method === "ELEFAN_SA") return pythonCallSa(run);
  if (run.method === "ELEFAN") return pythonCallRsa(run);
  const { options, fit } = run;
  const lines = pyData(run.data);
  if (run.stoppedAt !== null) {
    lines.push(
      `# Stopped at generation ${run.stoppedAt} of ${options.maxiter}:`,
      `# the run with maxiter=${run.stoppedAt}`,
    );
  }
  const args = [`fit = parrotfish.elefan.fit_ga(lfq, ma=${options.ma},`];
  if (options.addlSqrt) args.push("    addl_sqrt=True,");
  args.push(
    `    seasonalised=${options.seasonalised ? "True" : "False"},`,
    `    low_par=${pyDict(fit.lowPar)},`,
    `    up_par=${pyDict(fit.upPar)},`,
    `    pop_size=${options.popSize}, maxiter=${maxiterOf(run)},`,
  );
  const extra: string[] = [];
  if (options.pmutation !== Number(GA_DEFAULTS.pmutation))
    extra.push(`pmutation=${exact(options.pmutation)}`);
  if (options.pcrossover !== Number(GA_DEFAULTS.pcrossover))
    extra.push(`pcrossover=${exact(options.pcrossover)}`);
  if (options.elitism !== null) extra.push(`elitism=${options.elitism}`);
  if (extra.length > 0) args.push(`    ${extra.join(", ")},`);
  args.push(`    run=${options.run}, seed=${options.seed})`);
  return [...lines, ...args, 'print(fit["par"], fit["Rn_max"])'].join("\n");
}

/** A CSV field, quoted when it needs to be. */
function field(value: string): string {
  return /[",\n\r]/.test(value) ? `"${value.replaceAll('"', '""')}"` : value;
}

/**
 * "Estimates and settings (CSV)", the primary export: one row per estimate and setting, with
 * the seed, the data file's name and SHA-256, the versions and how the fit ended; every digit,
 * ASCII minus (DESIGN.md, Behaviour, "Exports").
 */
export function estimatesCsv(run: FitRun, versions: Versions, exported: Date): string {
  if (run.method === "ELEFAN_SA") return estimatesCsvSa(run, versions, exported);
  if (run.method === "ELEFAN") return estimatesCsvRsa(run, versions, exported);
  const { data, options, fit } = run;
  const rows: [string, string][] = [
    ["method", "ELEFAN_GA"],
    [
      "result",
      run.stoppedAt !== null
        ? `stopped at generation ${run.stoppedAt} of ${options.maxiter} (the run with maxiter = ${run.stoppedAt})`
        : `finished: ${fit.stop}`,
    ],
    ["Linf", exact(fit.Linf)],
    ["K", exact(fit.K)],
    ["t_anchor", exact(fit.tAnchor)],
  ];
  if (fit.seasonalised) rows.push(["C", exact(fit.C)], ["ts", exact(fit.ts)]);
  rows.push(
    ["phiL", exact(fit.phiL)],
    ["Rn", exact(fit.RnMax)],
    ["ncohort", exact(fit.ncohort)],
    ["agemax", exact(fit.agemax)],
    ["generations", exact(fit.iter)],
    ["seed", String(options.seed)],
    ...dataRows(data),
    ["MA", String(options.ma)],
    ["addl.sqrt", options.addlSqrt ? "TRUE" : "FALSE"],
    ["seasonalised", options.seasonalised ? "TRUE" : "FALSE"],
  );
  for (const [k, v] of bounds(fit.lowPar)) rows.push([`low_par.${k}`, exact(v)]);
  for (const [k, v] of bounds(fit.upPar)) rows.push([`up_par.${k}`, exact(v)]);
  rows.push(
    ["popSize", String(options.popSize)],
    ["maxiter", String(options.maxiter)],
    ["run", String(options.run)],
    ["pmutation", exact(options.pmutation)],
    ["pcrossover", exact(options.pcrossover)],
    ["elitism", options.elitism === null ? "default" : String(options.elitism)],
    ["parrotfish_version", versions.parrotfish],
    ["tropfishr_commit", versions.tropfishr],
    ["GA_version", GA_VERSION],
    ["exported", exported.toISOString()],
  );
  return csvOf(rows);
}

/** The `name,value` rows as CSV. */
function csvOf(rows: [string, string][]): string {
  return `${["name,value", ...rows.map(([k, v]) => `${field(k)},${field(v)}`)].join("\n")}\n`;
}

/** The CSV's rows that name the data a run was made on. */
function dataRows(data: RunData): [string, string][] {
  return [
    ["data_file", data.fileName],
    ["data_example", data.example ? "TRUE" : "FALSE"],
    ["data_sha256", data.sha256 ?? "NA"],
    ["samples_left_out", data.leftOut.map((s) => s.date).join(" ")],
    ["length_unit", data.unit],
  ];
}

/** The settings file's format (`format` and `version`), so a file can be recognised. */
const FORMAT = "parrotfish settings";

/** "Settings (JSON)": the run's settings alone, which load back (`readSettingsJson`). */
export function settingsJson(run: FitRun): string {
  if (run.method === "ELEFAN_SA") return settingsJsonSa(run);
  if (run.method === "ELEFAN") return settingsJsonRsa(run);
  const { data, options, fit } = run;
  const settings = {
    format: FORMAT,
    version: 1,
    method: "ELEFAN_GA",
    data: {
      file: data.fileName,
      example: data.example,
      sha256: data.sha256,
      samplesLeftOut: data.leftOut.map((s) => s.date),
    },
    ...(run.stoppedAt !== null
      ? { stopped: { generation: run.stoppedAt, maxiter: options.maxiter } }
      : {}),
    MA: options.ma,
    "addl.sqrt": options.addlSqrt,
    seasonalised: options.seasonalised,
    low_par: Object.fromEntries(bounds(fit.lowPar)),
    up_par: Object.fromEntries(bounds(fit.upPar)),
    popSize: options.popSize,
    maxiter: maxiterOf(run),
    run: options.run,
    pmutation: options.pmutation,
    pcrossover: options.pcrossover,
    elitism: options.elitism,
    seed: options.seed,
  };
  return `${JSON.stringify(settings, null, 2)}\n`;
}

/** Settings read from a JSON file: the rail's fields as text, and the data they were saved for. */
export interface LoadedSettings {
  fit: FitSettings;
  ma: string;
  addlSqrt: boolean;
  /** The data file they name, and its SHA-256, to say whether it is the data in use. */
  data: { file: string | null; sha256: string | null };
}

const PARAM_OF: Record<string, GaParam> = Object.fromEntries(
  GA_PARAMS.map((p) => [R_NAME[p], p]),
) as Record<string, GaParam>;

/** Reads "Settings (JSON)" back into the rail, or says what is wrong with the file. */
export function readSettingsJson(text: string): { settings: LoadedSettings } | { error: string } {
  let json: unknown;
  try {
    json = JSON.parse(text);
  } catch {
    return { error: "This file is not JSON." };
  }
  const o = json as Record<string, unknown> | null;
  if (!o || typeof o !== "object" || o.format !== FORMAT) {
    return {
      error: 'This file is not parrotfish\'s settings: it has no format "parrotfish settings".',
    };
  }
  if (o.method !== "ELEFAN_GA" && o.method !== "ELEFAN_SA" && o.method !== "ELEFAN") {
    return {
      error: `These settings are for ${String(o.method)}; the app runs ELEFAN_GA, ELEFAN_SA and ELEFAN.`,
    };
  }
  const method = o.method as FitMethod;
  const text_ = (v: unknown, fallback: string) =>
    typeof v === "number" ? exact(v) : v === null || v === undefined ? fallback : String(v);
  const side = (v: unknown): Partial<Record<GaParam, string>> => {
    const out: Partial<Record<GaParam, string>> = {};
    if (v && typeof v === "object") {
      for (const [k, x] of Object.entries(v)) {
        const p = PARAM_OF[k];
        if (p && typeof x === "number") out[p] = exact(x);
      }
    }
    return out;
  };
  const data = (o.data ?? {}) as Record<string, unknown>;
  /** A setting R takes as `NULL`: empty in the field. */
  const nullable = (v: unknown, fallback: string) =>
    v === null ? "" : typeof v === "number" ? exact(v) : fallback;
  return {
    settings: {
      fit: {
        method,
        seasonalised: o.seasonalised === true,
        low: side(o.low_par),
        up: side(o.up_par),
        init: method === "ELEFAN_SA" ? side(o.init_par) : {},
        rsa: method === "ELEFAN" ? rsaSettingsOf(o) : RSA_DEFAULTS,
        sa:
          method === "ELEFAN_SA"
            ? {
                saTime: nullable(o.SA_time, SA_DEFAULTS.saTime),
                maxit: nullable(o.maxit, SA_DEFAULTS.maxit),
                nbStopImprovement: nullable(o["nb.stop.improvement"], ""),
                saTemp: text_(o.SA_temp, SA_DEFAULTS.saTemp),
                seed: text_(o.seed, SA_DEFAULTS.seed),
              }
            : SA_DEFAULTS,
        ga:
          method === "ELEFAN_GA"
            ? {
                popSize: text_(o.popSize, GA_DEFAULTS.popSize),
                maxiter: text_(o.maxiter, GA_DEFAULTS.maxiter),
                run: text_(o.run, GA_DEFAULTS.run),
                pmutation: text_(o.pmutation, GA_DEFAULTS.pmutation),
                pcrossover: text_(o.pcrossover, GA_DEFAULTS.pcrossover),
                elitism: text_(o.elitism, ""),
              }
            : GA_DEFAULTS,
        seed: method === "ELEFAN_GA" ? text_(o.seed, FIT_DEFAULTS.seed) : FIT_DEFAULTS.seed,
      },
      ma: text_(o.MA, "5"),
      addlSqrt: o["addl.sqrt"] === true,
      data: {
        file: typeof data.file === "string" ? data.file : null,
        sha256: typeof data.sha256 === "string" ? data.sha256 : null,
      },
    },
  };
}

// ELEFAN_SA (#107)

/**
 * `SA_time` as the calls give it: `NULL` unless the time limit ended the run, so that the call
 * replays the run rather than one cut short by R's slower clock; a stopped run is the run with
 * `maxit = k + 1` and no time limit.
 */
function saTimeOf(run: SaRun): number | null {
  return run.fit.stop === "saTime" && run.stoppedAt === null ? run.options.saTime : null;
}

/** The comments the R and Python calls of an `ELEFAN_SA` run carry, before the call. */
function saComments(run: SaRun, python: boolean): string[] {
  const { options, fit } = run;
  const maxit = saMaxitOf(run);
  const set = python
    ? (k: string, v: string) => `${k}=${v}`
    : (k: string, v: string) => `${k} = ${v}`;
  const lines: string[] = [];
  if (run.stoppedAt !== null) {
    lines.push(
      `# Stopped at step ${run.stoppedAt} of ${run.maxit}:`,
      `# the run with ${set("maxit", String(maxit))} and no time limit`,
    );
  } else if (fit.stop === "saTime") {
    lines.push(
      `# Ended by its time limit (${exact(options.saTime as number)} s) at step ${fit.iter}: a run with`,
      "# a time limit ends at another step on another computer. Set maxit to repeat a run.",
    );
  } else if (options.saTime !== null) {
    lines.push(
      `# No time limit: this run ended before its ${exact(options.saTime)} s (${fit.stop})`,
    );
  }
  if (!python && options.seed !== GENSA_SEED) {
    lines.push(
      `# parrotfish ran GenSA with seed ${options.seed}; R's GenSA always uses ${GENSA_SEED},`,
      "# so this call gives other estimates. The Python call gives these.",
    );
  }
  return lines;
}

/**
 * The TropFishR call for an `ELEFAN_SA` run: `MA`, `seasonalised`, `init_par`, `low_par` and
 * `up_par` of the parameters searched, `SA_time` (`saTimeOf`) and `maxit` (when set, or the
 * stopped run's), and `addl.sqrt`, `nb.stop.improvement` and `SA_temp` when not TropFishR's
 * defaults. R's `ELEFAN_SA` takes no seed: its GenSA always uses 100377 (`saComments` says so).
 */
export function rCallSa(run: SaRun): string {
  const { data, options } = run;
  const { lines, lfq } = rData(data);
  lines.push(...saComments(run, false));
  const args = [`fit <- ELEFAN_SA(${lfq}, MA = ${options.ma},`];
  if (options.addlSqrt) args.push("  addl.sqrt = TRUE,");
  args.push(
    `  seasonalised = ${options.seasonalised ? "TRUE" : "FALSE"},`,
    `  init_par = ${rList(options.initPar, "    ")},`,
    `  low_par = ${rList(options.lowPar, "    ")},`,
    `  up_par = ${rList(options.upPar, "    ")},`,
  );
  const tail: string[] = [];
  const saTime = saTimeOf(run);
  tail.push(`SA_time = ${saTime === null ? "NULL" : exact(saTime)}`);
  const maxit = saMaxitOf(run);
  if (maxit !== null) tail.push(`maxit = ${maxit}`);
  if (options.nbStopImprovement !== null)
    tail.push(`nb.stop.improvement = ${options.nbStopImprovement}`);
  if (options.saTemp !== Number(SA_DEFAULTS.saTemp))
    tail.push(`SA_temp = ${exact(options.saTemp)}`);
  args.push(`  ${tail.join(", ")})`);
  return [...lines, ...args].join("\n");
}

/** The Python call for an `ELEFAN_SA` run (`parrotfish.elefan.fit_sa`), with GenSA's seed. */
export function pythonCallSa(run: SaRun): string {
  const { options } = run;
  const lines = [...pyData(run.data), ...saComments(run, true)];
  const args = [`fit = parrotfish.elefan.fit_sa(lfq, ma=${options.ma},`];
  if (options.addlSqrt) args.push("    addl_sqrt=True,");
  args.push(
    `    seasonalised=${options.seasonalised ? "True" : "False"},`,
    `    init_par=${pyDict(options.initPar)},`,
    `    low_par=${pyDict(options.lowPar)},`,
    `    up_par=${pyDict(options.upPar)},`,
  );
  const tail: string[] = [];
  const saTime = saTimeOf(run);
  tail.push(`sa_time=${saTime === null ? "None" : exact(saTime)}`);
  const maxit = saMaxitOf(run);
  if (maxit !== null) tail.push(`maxit=${maxit}`);
  if (options.nbStopImprovement !== null)
    tail.push(`nb_stop_improvement=${options.nbStopImprovement}`);
  if (options.saTemp !== Number(SA_DEFAULTS.saTemp)) tail.push(`sa_temp=${exact(options.saTemp)}`);
  tail.push(`seed=${options.seed}`);
  args.push(`    ${tail.join(", ")})`);
  return [...lines, ...args, 'print(fit["par"], fit["Rn_max"])'].join("\n");
}

/** A setting R takes as `NULL`, in the CSV. */
function orNull(x: number | null): string {
  return x === null ? "NULL" : exact(x);
}

/** "Estimates and settings (CSV)" of an `ELEFAN_SA` run. */
function estimatesCsvSa(run: SaRun, versions: Versions, exported: Date): string {
  const { data, options, fit } = run;
  const rows: [string, string][] = [
    ["method", "ELEFAN_SA"],
    [
      "result",
      run.stoppedAt !== null
        ? `stopped at step ${run.stoppedAt} of ${run.maxit} (the run with maxit = ${run.stoppedAt + 1} and SA_time = NULL)`
        : `finished: ${fit.stop}`,
    ],
    ["Linf", exact(fit.Linf)],
    ["K", exact(fit.K)],
    ["t_anchor", exact(fit.tAnchor)],
  ];
  if (fit.seasonalised) rows.push(["C", exact(fit.C)], ["ts", exact(fit.ts)]);
  rows.push(
    ["phiL", exact(fit.phiL)],
    ["Rn", exact(fit.RnMax)],
    ["ncohort", exact(fit.ncohort)],
    ["agemax", exact(fit.agemax)],
    ["steps", exact(fit.iter)],
    ["evaluations", exact(fit.scoreTrace.length)],
    ["seed", String(options.seed)],
    ...dataRows(data),
    ["MA", String(options.ma)],
    ["addl.sqrt", options.addlSqrt ? "TRUE" : "FALSE"],
    ["seasonalised", options.seasonalised ? "TRUE" : "FALSE"],
  );
  for (const [k, v] of bounds(options.initPar)) rows.push([`init_par.${k}`, exact(v)]);
  for (const [k, v] of bounds(options.lowPar)) rows.push([`low_par.${k}`, exact(v)]);
  for (const [k, v] of bounds(options.upPar)) rows.push([`up_par.${k}`, exact(v)]);
  rows.push(
    ["SA_time", orNull(options.saTime)],
    ["maxit", orNull(options.maxit)],
    ["nb.stop.improvement", orNull(options.nbStopImprovement)],
    ["SA_temp", exact(options.saTemp)],
    ["parrotfish_version", versions.parrotfish],
    ["tropfishr_commit", versions.tropfishr],
    ["GenSA_version", GENSA_VERSION],
    ["exported", exported.toISOString()],
  );
  return csvOf(rows);
}

/** "Settings (JSON)" of an `ELEFAN_SA` run; a stopped run's say `maxit = k + 1`, no `SA_time`. */
function settingsJsonSa(run: SaRun): string {
  const { data, options } = run;
  const stopped = run.stoppedAt !== null;
  const settings = {
    format: FORMAT,
    version: 1,
    method: "ELEFAN_SA",
    data: {
      file: data.fileName,
      example: data.example,
      sha256: data.sha256,
      samplesLeftOut: data.leftOut.map((s) => s.date),
    },
    ...(stopped ? { stopped: { step: run.stoppedAt, maxit: run.maxit } } : {}),
    MA: options.ma,
    "addl.sqrt": options.addlSqrt,
    seasonalised: options.seasonalised,
    init_par: Object.fromEntries(bounds(options.initPar)),
    low_par: Object.fromEntries(bounds(options.lowPar)),
    up_par: Object.fromEntries(bounds(options.upPar)),
    SA_time: stopped ? null : options.saTime,
    maxit: saMaxitOf(run),
    "nb.stop.improvement": options.nbStopImprovement,
    SA_temp: options.saTemp,
    seed: options.seed,
  };
  return `${JSON.stringify(settings, null, 2)}\n`;
}

/**
 * The line under "Run it in R": whether TropFishR gives these estimates (`saRepeatsInR`), and
 * which versions.
 */
export function repeatNote(run: FitRun): "same" | "seed" | "time" | "cells" {
  if (run.method === "ELEFAN") return run.stoppedAt !== null ? "cells" : "same";
  if (run.method !== "ELEFAN_SA" || saRepeatsInR(run)) return "same";
  return run.options.seed !== GENSA_SEED ? "seed" : "time";
}

// ELEFAN (#108)

/** Whether a `K_range` is TropFishR's default, which the calls leave out. */
function isDefaultK(k: GridSpec): boolean {
  return (
    k.from === DEFAULT_K_GRID.from && k.to === DEFAULT_K_GRID.to && k.steps === DEFAULT_K_GRID.steps
  );
}

/** The comments the calls of an `ELEFAN` run carry: a stopped run scored only some cells. */
function rsaComments(run: RsaRun, python: boolean): string[] {
  if (run.stoppedAt === null) return [];
  return python
    ? [`# Stopped after ${run.stoppedAt} of ${run.nCells} cells: progress stops the fit there`]
    : [
        `# Stopped after ${run.stoppedAt} of ${run.nCells} cells in parrotfish: R scores every cell,`,
        "# so this call gives the whole grid's estimates. The Python call stops where the app did.",
      ];
}

/** The grid and the rest of `ELEFAN`'s arguments, as `name = value` (R) or `name=value` (Python). */
function rsaArgs(run: RsaRun, python: boolean): string[] {
  const { options } = run;
  const set = python
    ? (k: string, v: string) => `${k}=${v}`
    : (k: string, v: string) => `${k} = ${v}`;
  const grid = (g: GridSpec, log: boolean) =>
    python
      ? `parrotfish.elefan.grid(${exact(g.from)}, ${exact(g.to)}, ${g.steps}${log ? ", log=True" : ""})`
      : log
        ? `exp(seq(log(${exact(g.from)}), log(${exact(g.to)}), length.out = ${g.steps}))`
        : `seq(${exact(g.from)}, ${exact(g.to)}, length.out = ${g.steps})`;
  const args: string[] = [];
  if (options.addlSqrt)
    args.push(set(python ? "addl_sqrt" : "addl.sqrt", python ? "True" : "TRUE"));
  if (options.linfFix !== null)
    args.push(set(python ? "linf_fix" : "Linf_fix", exact(options.linfFix)));
  else if (options.linfGrid)
    args.push(set(python ? "linf_range" : "Linf_range", grid(options.linfGrid, false)));
  if (!isDefaultK(options.kGrid))
    args.push(set(python ? "k_range" : "K_range", grid(options.kGrid, true)));
  if (options.C !== 0) args.push(set("C", exact(options.C)));
  if (options.ts !== 0) args.push(set("ts", exact(options.ts)));
  if (options.method === "cross") {
    args.push(set("method", quoted("cross")));
    if (options.crossMax)
      args.push(set(python ? "cross_max" : "cross.max", python ? "True" : "TRUE"));
    else {
      const date = quoted(options.crossDate as string);
      args.push(
        set(python ? "cross_date" : "cross.date", python ? date : `as.Date(${date})`),
        set(
          python ? "cross_mid_length" : "cross.midLength",
          exact(options.crossMidLength as number),
        ),
      );
    }
  }
  return args;
}

/** The arguments, an indented line each, the last closing the call. */
function argLines(head: string, args: string[], indent: string): string[] {
  if (args.length === 0) return [`${head})`];
  return [`${head},`, ...args.map((a, i) => `${indent}${a}${i === args.length - 1 ? ")" : ","}`)];
}

/**
 * The TropFishR call for an `ELEFAN` run: `MA`, the grid as typed (`seq(...)`, `exp(seq(log
 * ...))`, left out at R's defaults), `Linf_fix` for a K-scan, `C` and `ts` when not 0, and the
 * cross method's bin.
 */
export function rCallRsa(run: RsaRun): string {
  const { lines, lfq } = rData(run.data);
  lines.push(...rsaComments(run, false));
  return [
    ...lines,
    ...argLines(`fit <- ELEFAN(${lfq}, MA = ${run.options.ma}`, rsaArgs(run, false), "  "),
  ].join("\n");
}

/**
 * The Python call for an `ELEFAN` run (`parrotfish.elefan.fit_rsa`), the grid from
 * `parrotfish.elefan.grid` (R's values; numpy's are not); a stopped run stops at the same cell.
 */
export function pythonCallRsa(run: RsaRun): string {
  const lines = [...pyData(run.data), ...rsaComments(run, true)];
  const args = rsaArgs(run, true);
  if (run.stoppedAt !== null) args.push(`progress=lambda p: p["cell"] < ${run.stoppedAt}`);
  return [
    ...lines,
    ...argLines(`fit = parrotfish.elefan.fit_rsa(lfq, ma=${run.options.ma}`, args, "    "),
    'print(fit["par"], fit["Rn_max"])',
  ].join("\n");
}

/** The grid's rows of the CSV: as typed, or `default`. */
function gridRows(name: string, g: GridSpec | null): [string, string][] {
  if (!g) return [[name, "default"]];
  return [
    [`${name}.from`, exact(g.from)],
    [`${name}.to`, exact(g.to)],
    [`${name}.length.out`, String(g.steps)],
  ];
}

/** "Estimates and settings (CSV)" of an `ELEFAN` run. */
function estimatesCsvRsa(run: RsaRun, versions: Versions, exported: Date): string {
  const { data, options, fit } = run;
  const rows: [string, string][] = [
    ["method", "ELEFAN"],
    [
      "result",
      run.stoppedAt !== null
        ? `stopped after ${run.stoppedAt} of ${run.nCells} cells (the best of those scored)`
        : `finished: ${run.nCells} cells`,
    ],
    ["Linf", exact(fit.Linf)],
    ["K", exact(fit.K)],
    ["t_anchor", exact(fit.tAnchor)],
    ["C", exact(fit.C)],
    ["ts", exact(fit.ts)],
    ["phiL", exact(fit.phiL)],
    ["Rn", exact(fit.RnMax)],
    ["ncohort", exact(fit.ncohort)],
    ["agemax", exact(fit.agemax)],
    ["cells", String(run.nCells)],
    ...dataRows(data),
    ["MA", String(options.ma)],
    ["addl.sqrt", options.addlSqrt ? "TRUE" : "FALSE"],
    ["Linf_fix", options.linfFix === null ? "NA" : exact(options.linfFix)],
  ];
  if (options.linfFix === null) rows.push(...gridRows("Linf_range", options.linfGrid));
  rows.push(...gridRows("K_range", options.kGrid), ["K_range.log", "TRUE"]);
  rows.push(
    ["method_t_anchor", options.method],
    ["cross.date", options.crossDate ?? "NULL"],
    ["cross.midLength", options.crossMidLength === null ? "NULL" : exact(options.crossMidLength)],
    ["cross.max", options.crossMax ? "TRUE" : "FALSE"],
    ["parrotfish_version", versions.parrotfish],
    ["tropfishr_commit", versions.tropfishr],
    ["exported", exported.toISOString()],
  );
  return csvOf(rows);
}

/**
 * "Score surface (CSV)": `score_mat` as R names it, a row per `K` (`rownames`, rounded to 2
 * decimals) and a column per `Linf` (`colnames`), every digit; NA for a cell not scored
 * (a stopped run), as the app's other CSVs write a missing value.
 */
export function surfaceCsv(fit: Pick<RsaFit, "scoreMat" | "kNames" | "linfNames">): string {
  const { data, shape } = fit.scoreMat;
  const [rows, cols] = shape;
  const lines = [["K", ...fit.linfNames].map(field).join(",")];
  for (let i = 0; i < rows; i++) {
    // Row-major (`Matrix`): row i is data[i * cols .. (i + 1) * cols]
    const scores = Array.from(data.subarray(i * cols, (i + 1) * cols), exact);
    lines.push([field(fit.kNames[i] ?? ""), ...scores].join(","));
  }
  return `${lines.join("\n")}\n`;
}

/** "Settings (JSON)" of an `ELEFAN` run: its arguments, the grid as typed. */
function settingsJsonRsa(run: RsaRun): string {
  const { data, options } = run;
  const grid = (g: GridSpec | null) =>
    g ? { from: g.from, to: g.to, "length.out": g.steps } : null;
  const settings = {
    format: FORMAT,
    version: 1,
    method: "ELEFAN",
    data: {
      file: data.fileName,
      example: data.example,
      sha256: data.sha256,
      samplesLeftOut: data.leftOut.map((s) => s.date),
    },
    ...(run.stoppedAt !== null ? { stopped: { cell: run.stoppedAt, cells: run.nCells } } : {}),
    MA: options.ma,
    "addl.sqrt": options.addlSqrt,
    Linf_fix: options.linfFix,
    Linf_range: options.linfFix === null ? grid(options.linfGrid) : null,
    K_range: { ...grid(options.kGrid), log: true },
    C: options.C,
    ts: options.ts,
    t_anchor: {
      method: options.method,
      "cross.date": options.crossDate,
      "cross.midLength": options.crossMidLength,
      "cross.max": options.crossMax,
    },
  };
  return `${JSON.stringify(settings, null, 2)}\n`;
}

/** `ELEFAN`'s settings read back from its JSON, as the fields' text. */
function rsaSettingsOf(o: Record<string, unknown>): RsaSettings {
  const num = (v: unknown, fallback: string) => (typeof v === "number" ? exact(v) : fallback);
  const grid = (v: unknown) => (v && typeof v === "object" ? (v as Record<string, unknown>) : {});
  const linf = grid(o.Linf_range);
  const k = grid(o.K_range);
  const t = grid(o.t_anchor);
  return {
    grid: typeof o.Linf_fix === "number" ? "kscan" : "surface",
    linfFrom: num(linf.from, ""),
    linfTo: num(linf.to, ""),
    linfSteps: num(linf["length.out"], ""),
    linfFix: num(o.Linf_fix, ""),
    kFrom: num(k.from, RSA_DEFAULTS.kFrom),
    kTo: num(k.to, RSA_DEFAULTS.kTo),
    kSteps: num(k["length.out"], RSA_DEFAULTS.kSteps),
    C: num(o.C, RSA_DEFAULTS.C),
    ts: num(o.ts, RSA_DEFAULTS.ts),
    method: t.method === "cross" ? "cross" : "optimise",
    crossMax: t["cross.max"] === true,
    crossDate: typeof t["cross.date"] === "string" ? t["cross.date"] : "",
    crossMidLength: num(t["cross.midLength"], ""),
  };
}
