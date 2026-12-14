// A run's exports and code (DESIGN.md, Behaviour, "Exports" and "Run it in R"; board
// docs/design/results.html): the estimates and settings as CSV, the settings as JSON that load
// back, and the TropFishR and Python calls that give the same estimates. Text only: the numbers
// are the package's (`GaFit`) and the settings posted, written with every digit (the shortest
// text that reads back as the same double, in R, Python and JavaScript alike).

import type { GrowthPar } from "parrotfish-wasm";
import { EXAMPLES } from "../data/examples";
import {
  FIT_DEFAULTS,
  type FitRun,
  type FitSettings,
  GA_DEFAULTS,
  GA_PARAMS,
  type GaParam,
  R_NAME,
  type RunData,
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
function maxiterOf(run: FitRun): number {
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
  return `parrotfish-${fileStem(run.data.fileName)}-ELEFAN_GA-seed${run.options.seed}${stopped}`;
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

/**
 * The TropFishR call that gives the run's estimates (DESIGN.md, decision 5): the example's
 * `data()` or a `read.csv` of the file, the samples left out, and `ELEFAN_GA` with the settings
 * posted. Arguments at TropFishR's defaults are left out, except those the board writes
 * (`MA`, `seasonalised`, the bounds, `popSize`, `maxiter`, `run`, `seed`).
 */
export function rCall(run: FitRun): string {
  const { data, options, fit } = run;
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
  const { data, options, fit } = run;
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
    ["data_file", data.fileName],
    ["data_example", data.example ? "TRUE" : "FALSE"],
    ["data_sha256", data.sha256 ?? "NA"],
    ["samples_left_out", data.leftOut.map((s) => s.date).join(" ")],
    ["length_unit", data.unit],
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
  return `${["name,value", ...rows.map(([k, v]) => `${field(k)},${field(v)}`)].join("\n")}\n`;
}

/** The settings file's format (`format` and `version`), so a file can be recognised. */
const FORMAT = "parrotfish settings";

/** "Settings (JSON)": the run's settings alone, which load back (`readSettingsJson`). */
export function settingsJson(run: FitRun): string {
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
  if (o.method !== "ELEFAN_GA") {
    return { error: `These settings are for ${String(o.method)}; the app runs ELEFAN_GA.` };
  }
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
  return {
    settings: {
      fit: {
        seasonalised: o.seasonalised === true,
        low: side(o.low_par),
        up: side(o.up_par),
        ga: {
          popSize: text_(o.popSize, GA_DEFAULTS.popSize),
          maxiter: text_(o.maxiter, GA_DEFAULTS.maxiter),
          run: text_(o.run, GA_DEFAULTS.run),
          pmutation: text_(o.pmutation, GA_DEFAULTS.pmutation),
          pcrossover: text_(o.pcrossover, GA_DEFAULTS.pcrossover),
          elitism: text_(o.elitism, ""),
        },
        seed: text_(o.seed, FIT_DEFAULTS.seed),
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
