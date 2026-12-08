// A compile-time test of the TypeScript types (`npm run typecheck`): each use of the API below
// must type-check, and each line after `@ts-expect-error` must not. Never run.

import {
  LfqData,
  elefanGa,
  lfqFitCurves,
  lfqRestructure,
  version,
  type CurveFit,
  type ElefanGaOptions,
  type FitCurvesOptions,
  type FittedPar,
  type GaFit,
  type GaProgress,
  type GaStop,
  type GrowthPar,
  type ScoredPar,
  type LfqArrays,
  type LfqArraysInput,
  type Matrix,
  type ParrotfishError,
  type ParrotfishErrorKind,
  type RestructureOptions,
  type Restructured,
} from "../../pkg-node/parrotfish_wasm.js";
import { ElefanGaWorker, type ElefanGaWorkerOptions } from "../../js/elefan-client.js";
import {
  serveElefanGa,
  type FromWorkerMessage,
  type StartMessage,
  type WorkerScope,
} from "../../js/elefan-protocol.js";

const v: string = version();

const lfq: LfqData = LfqData.fromCsv("length,2024-01-15\n10.5,1\n");
const mids: Float64Array = lfq.midLengths;
const dates: string[] = lfq.dates;
const counts: Matrix = lfq.catch;
const n: number = lfq.nLengths + lfq.nSamples;
const years: Float64Array = lfq.yearDecimals();
const arrays: LfqArrays = lfq.toArrays();

// What toArrays returns, plain arrays, and missing counts are all input.
LfqData.fromArrays(arrays);
const input: LfqArraysInput = {
  midLengths: [10.5, 11.5],
  dates: ["2024-01-15"],
  catch: { data: [1, null], shape: [2, 1] },
};
LfqData.fromArrays(input);
LfqData.fromArrays({ ...input, catch: { data: new Float64Array([1, NaN]), shape: [2, 1] } });

const options: RestructureOptions = { ma: 3, addlSqrt: true };
const r: Restructured = lfqRestructure(lfq, options);
lfqRestructure(lfq);
lfqRestructure(lfq, {});
lfqRestructure(lfq, { ma: 7 });
const scores: Float64Array = r.rcounts.data;
const [rows, cols]: [number, number] = r.peaksMat.shape;
const asp: number = r.asp + r.ma;
const sqrt: boolean = r.addlSqrt;

function kindOf(e: unknown): ParrotfishErrorKind | undefined {
  if (e instanceof Error && e.name === "ParrotfishError") {
    return (e as ParrotfishError).kind;
  }
  return undefined;
}
const kinds: ParrotfishErrorKind[] = ["InvalidArgument", "Csv", "InvalidMovingAverage"];

// lfqFitCurves: parameters as given, or as elefanGa estimates them; options with defaults.
const par: ScoredPar = { Linf: 20, K: 1, tAnchor: 0.5 };
const fitOptions: FitCurvesOptions = { ma: 3, addlSqrt: false, agemax: null, flaggingOut: true };
const fit: CurveFit = lfqFitCurves(lfq, par, fitOptions);
lfqFitCurves(lfq, { ...par, C: 0.5, ts: 0.2 });
lfqFitCurves(lfq);
const curveTimes: Float64Array = fit.curves.t;
const lengths: Float64Array = fit.curves.Lt;
const cohorts: Float64Array = fit.curves.cohort;
const score: number = fit.fESP + fit.ESP + fit.fASP + fit.RnMax + fit.agemax + fit.ncohort;
const hits: Matrix = fit.hit;

// elefanGa: every option, a progress callback that may stop the run, and the result.
const bounds: GrowthPar = { Linf: 10, K: 0.1 };
const gaOptions: ElefanGaOptions = {
  seasonalised: true,
  lowPar: bounds,
  upPar: { Linf: 30, C: null },
  popSize: 50,
  maxiter: 100,
  run: 20,
  pmutation: 0.2,
  pcrossover: 0.8,
  elitism: null,
  ma: 7,
  addlSqrt: false,
  agemax: null,
  flaggingOut: true,
  seed: 1,
  progress: (g: GaProgress) => g.iter < 10 || g.bestFitness < 0.5,
};
const ga: GaFit = elefanGa(lfq, gaOptions);
elefanGa(lfq);
elefanGa(lfq, { progress: null });
elefanGa(lfq, {
  progress: (g) => console.log(g.iter, g.bestFitness, g.meanFitness, g.run, g.maxiter),
});
const estimates: FittedPar = ga.par;
const phiL: number = estimates.phiL + ga.phiL + ga.RnMax + ga.seed + ga.Linf + ga.K + ga.tAnchor + ga.C + ga.ts;
const stop: GaStop = ga.stop;
const best: Float64Array = ga.bestFitness;
const solution: Matrix = ga.solution;
const searched: GrowthPar = ga.lowPar;
lfqFitCurves(lfq, ga.par, { ma: 7 });

// The worker: a Web Worker, options without a monitor, progress, cancel and stop.
const fits = new ElefanGaWorker(
  () => new Worker(new URL("./elefan-worker.js", import.meta.url), { type: "module" }),
);
const workerOptions: ElefanGaWorkerOptions = { ma: 7, seed: 1 };
const cancel = new AbortController();
const stopEarly = new AbortController();
const fitted: Promise<GaFit> = fits.fit(lfq, workerOptions, {
  onProgress: (g) => console.log(g.iter, g.bestFitness),
  signal: cancel.signal,
  stopSignal: ElefanGaWorker.canStopEarly ? stopEarly.signal : undefined,
});
fits.fit(lfq.toArrays());
const busy: boolean = fits.busy;
fits.terminate();
declare const scope: WorkerScope;
declare const api: typeof import("../../pkg-node/parrotfish_wasm.js");
serveElefanGa(api, scope);
const start: StartMessage = { type: "start", id: 1, lfq: lfq.toArrays(), options: workerOptions };
function onReply(message: FromWorkerMessage): number | undefined {
  switch (message.type) {
    case "progress":
      return message.generation.iter;
    case "result":
      return message.result.RnMax;
    case "error":
      return message.error.kind === "InvalidGaSetting" ? 1 : 0;
  }
}

lfq.free();

// @ts-expect-error: t_anchor is camelCase
lfqFitCurves(lfq, { Linf: 20, K: 1, t_anchor: 0.5 });
// @ts-expect-error: TropFishR's names (Linf, not linf)
lfqFitCurves(lfq, { linf: 20, K: 1, tAnchor: 0.5 });
// @ts-expect-error: tAnchor is required
lfqFitCurves(lfq, { Linf: 20, K: 1 });
// @ts-expect-error: R's name, not the option's
elefanGa(lfq, { popsize: 50 });
// @ts-expect-error: R's monitor is progress
elefanGa(lfq, { monitor: () => true });
// @ts-expect-error: progress returns a boolean or nothing
elefanGa(lfq, { progress: (g: GaProgress) => "stop" });
// @ts-expect-error: a progress function cannot be posted to a worker
fits.fit(lfq, { progress: () => true });
// @ts-expect-error: not a reason to stop
const notAStop: GaStop = "converged";

// @ts-expect-error: LfqData is made by fromCsv or fromArrays
new LfqData();
// @ts-expect-error: the CSV text is a string
LfqData.fromCsv(42);
// @ts-expect-error: R's name, not the option's
lfqRestructure(lfq, { MA: 3 });
// @ts-expect-error: ma is a number
lfqRestructure(lfq, { ma: "3" });
// @ts-expect-error: addlSqrt is a boolean
lfqRestructure(lfq, { addlSqrt: 1 });
// @ts-expect-error: lfqRestructure takes LfqData, not arrays
lfqRestructure(arrays);
// @ts-expect-error: catch is a matrix with its shape
LfqData.fromArrays({ ...input, catch: [1, 2] });
// @ts-expect-error: dates are strings
LfqData.fromArrays({ ...input, dates: [new Date()] });
// @ts-expect-error: the result is read-only
lfq.nLengths = 3;
// @ts-expect-error: not a kind
const notAKind: ParrotfishErrorKind = "Unknown";

export {
  v, mids, dates, counts, n, years, scores, rows, cols, asp, sqrt, kindOf, kinds, notAKind,
  curveTimes, lengths, cohorts, score, hits, phiL, stop, best, solution, searched, fitted, busy,
  start, onReply,
  notAStop,
};
