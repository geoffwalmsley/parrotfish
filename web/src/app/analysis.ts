// The workspace's numbers, from the WebAssembly package (DESIGN.md, Principle 1): the data's
// decimal years (`date2yeardec`), the restructured scores and `ASP` (`lfqRestructure`), the
// score of the entered curves and their points (`lfqFitCurves`), and the curves as
// `plot.lfq` draws them (`VBGF`). TypeScript only reads the settings typed and lays out the
// times at which R's drawing evaluates the curves. Restructuring and scoring take well under a
// millisecond on the main thread (synLFQ4: about 1 ms), so they run here rather than in the
// ELEFAN worker, which the fits use (#24). A fit's curves are drawn the same way, from its `par`.

import type { CurveFit, LfqData, Restructured } from "parrotfish-wasm";
import type { Parrotfish } from "../wasm/parrotfish";
import { parseNumber } from "./format";
import type { LoadedData } from "./store";
import type { WorkspaceSettings } from "./workspace";

/** The growth parameters the curves are drawn with: `lfqFitCurves`' `par`. */
export interface CurvePar {
  Linf: number;
  K: number;
  tAnchor: number;
  C: number;
  ts: number;
}

/** A problem with a setting typed in the rail, tied to its field. */
export type FieldErrors = Partial<Record<"ma" | "Linf" | "K" | "tAnchor" | "C" | "ts", string>>;

/** One cohort's growth curve as `lfqFitCurves(draw = TRUE)` draws it: times and lengths. */
export interface CurveLine {
  t: Float64Array;
  L: Float64Array;
}

export interface Analysis {
  /** The sampling dates as decimal years (`date2yeardec`), from the package. */
  yearDecimals: Float64Array;
  /** `lfqRestructure(lfq, MA, addl.sqrt)`, or null when it could not run. */
  restructured: Restructured | null;
  /** The settings typed that the package cannot take, by field; the core's messages verbatim. */
  fieldErrors: FieldErrors;
  /** An error of the package that is not a setting's (an empty sample): its message, verbatim. */
  error: string | null;
  /** The curves' parameters, when curves are entered and complete, or fitted. */
  par: CurvePar | null;
  /** Where the curves drawn come from, when there are any. */
  curves: "entered" | "fitted" | null;
  /** `lfqFitCurves`, when there are curves to score. */
  fit: CurveFit | null;
  /** An error of `lfqFitCurves`, verbatim. */
  fitError: string | null;
  /** The curves to draw, a line per cohort. */
  lines: CurveLine[];
}

/** `lfqFitCurves`' `tincr`: the step, in years, at which `draw = TRUE` evaluates the curves. */
export const TINCR = 0.05;

/**
 * The smallest `K` the app draws curves for. Below it the cohorts number in the thousands
 * (`agemax` is about 3 / `K` years), too many to draw; TropFishR's `ELEFAN_GA` searches `K`
 * from 0.01.
 */
export const MIN_DRAWN_K = 0.001;

const lfqCache = new WeakMap<LoadedData, LfqData>();

/** The data in use as the package's `LfqData`, made once per data loaded. */
export function lfqOf(pf: Parrotfish, data: LoadedData): LfqData {
  let lfq = lfqCache.get(data);
  if (!lfq) {
    lfq = pf.LfqData.fromArrays(data.lfq);
    lfqCache.set(data, lfq);
  }
  return lfq;
}

function message(error: unknown): string {
  return error instanceof Error ? error.message : String(error);
}

function kind(error: unknown): string | undefined {
  return (error as { kind?: string } | null)?.kind;
}

/** The settings typed as `lfqRestructure`'s options, or the field's error. */
function readMa(text: string): { ma: number } | { error: string } {
  const ma = parseNumber(text);
  if (ma === null) return { error: "Type a number: an odd whole number, 1 or more." };
  return { ma };
}

/** The entered curves' parameters, or the fields' errors; null when there are no curves. */
export function readPar(settings: Pick<WorkspaceSettings, "curveSource" | "entered">): {
  par: CurvePar | null;
  errors: FieldErrors;
  incomplete: boolean;
} {
  if (settings.curveSource !== "entered") return { par: null, errors: {}, incomplete: false };
  const { entered } = settings;
  const errors: FieldErrors = {};
  type Field = "Linf" | "K" | "tAnchor" | "C" | "ts";
  const fields: Field[] = [
    "Linf",
    "K",
    "tAnchor",
    ...(entered.seasonal ? (["C", "ts"] as const) : []),
  ];
  const values: Partial<Record<Field, number>> = {};
  let incomplete = false;
  for (const field of fields) {
    const text = entered[field];
    if (text.trim() === "") {
      incomplete = true;
      continue;
    }
    const value = parseNumber(text);
    if (value === null) errors[field] = "Not a number.";
    else values[field] = value;
  }
  if (values.K !== undefined && values.K > 0 && values.K < MIN_DRAWN_K) {
    errors.K = `Too small to draw: use ${MIN_DRAWN_K} or more. Below it the cohorts number in the thousands.`;
  }
  if (incomplete || Object.keys(errors).length > 0) return { par: null, errors, incomplete };
  return {
    par: {
      Linf: values.Linf as number,
      K: values.K as number,
      tAnchor: values.tAnchor as number,
      C: values.C ?? 0,
      ts: values.ts ?? 0,
    },
    errors,
    incomplete,
  };
}

/**
 * The curves as `lfqFitCurves(..., draw = TRUE)` draws them: for each cohort with points, the
 * VBGF with `t_anchor` at the cohort's anchor, at `seq(tAs[ct], max(t.ct) + tincr, by = tincr)`.
 * Only the times from `from` on are evaluated (the plot's left edge: R's are clipped by the
 * plot region). The lengths come from the package's `vbgf`.
 */
export function curveLines(
  pf: Parrotfish,
  par: CurvePar,
  fit: CurveFit,
  from: number,
): CurveLine[] {
  const { t, cohort } = fit.curves;
  const last = new Map<number, number>();
  for (let i = 0; i < t.length; i++) {
    const c = cohort[i] as number;
    last.set(c, Math.max(last.get(c) ?? -Infinity, t[i] as number));
  }
  const lines: CurveLine[] = [];
  for (const [c, tMax] of last) {
    const anchor = fit.anchors[c] as number;
    // R's seq(from, to, by): from + (0:n) * by, n = floor((to - from) / by + 1e-10).
    const n = Math.floor((tMax + TINCR - anchor) / TINCR + 1e-10);
    const first = Math.max(0, Math.floor((from - anchor) / TINCR));
    if (first > n) continue;
    const times = new Float64Array(n - first + 1);
    for (let k = first; k <= n; k++) times[k - first] = anchor + k * TINCR;
    const L = pf.vbgf({ Linf: par.Linf, K: par.K, tAnchor: anchor, C: par.C, ts: par.ts }, times);
    lines.push({ t: times, L });
  }
  return lines;
}

/** The plot's left edge: half the first gap between samples before the first (R's `image()`). */
export function plotStart(yearDecimals: Float64Array): number {
  const sorted = Array.from(yearDecimals).sort((a, b) => a - b);
  const first = sorted[0] ?? 0;
  const gap = (sorted[1] ?? first + 1 / 12) - first;
  return first - gap / 2;
}

/**
 * A fit's curves (#24): its `par` and the `MA` and `addl.sqrt` it ran with, which
 * `ELEFAN_GA`'s last `lfqFitCurves(lfq, par, ...)` used (`R/ELEFAN_GA.R`, line 298).
 */
export interface FittedCurves {
  par: CurvePar;
  ma: number;
  addlSqrt: boolean;
}

/** Everything the workspace shows for the data and settings, from the package. */
export function analyse(
  pf: Parrotfish,
  data: LoadedData,
  settings: Pick<WorkspaceSettings, "ma" | "addlSqrt" | "curveSource" | "entered">,
  fitted: FittedCurves | null = null,
): Analysis {
  const lfq = lfqOf(pf, data);
  const yearDecimals = lfq.yearDecimals();
  const result: Analysis = {
    yearDecimals,
    restructured: null,
    fieldErrors: {},
    error: null,
    par: null,
    curves: null,
    fit: null,
    fitError: null,
    lines: [],
  };

  const ma = readMa(settings.ma);
  if ("error" in ma) {
    result.fieldErrors.ma = ma.error;
  } else {
    try {
      result.restructured = pf.lfqRestructure(lfq, { ma: ma.ma, addlSqrt: settings.addlSqrt });
    } catch (error) {
      const k = kind(error);
      if (k === "InvalidMovingAverage" || k === "InvalidArgument") {
        result.fieldErrors.ma = message(error);
      } else {
        result.error = message(error);
      }
    }
  }

  if (settings.curveSource === "fitted") {
    // The fit's curves, as ELEFAN_GA's own lfqFitCurves at its par draws them: with the MA it
    // ran with, whatever MA the plot shows now.
    if (!fitted) return result;
    result.par = fitted.par;
    result.curves = "fitted";
    try {
      result.fit = pf.lfqFitCurves(lfq, fitted.par, {
        ma: fitted.ma,
        addlSqrt: fitted.addlSqrt,
      });
      result.lines = curveLines(pf, fitted.par, result.fit, plotStart(yearDecimals));
    } catch (error) {
      result.fitError = message(error);
    }
    return result;
  }

  const { par, errors } = readPar(settings);
  Object.assign(result.fieldErrors, errors);
  result.par = par;
  if (par && result.restructured) {
    result.curves = "entered";
    try {
      result.fit = pf.lfqFitCurves(lfq, par, {
        ma: result.restructured.ma,
        addlSqrt: settings.addlSqrt,
      });
      result.lines = curveLines(pf, par, result.fit, plotStart(yearDecimals));
    } catch (error) {
      result.fitError = message(error);
    }
  }
  return result;
}
