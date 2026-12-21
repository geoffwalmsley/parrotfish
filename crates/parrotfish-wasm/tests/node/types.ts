// A compile-time test of the TypeScript types (`npm run typecheck`): each use of the API below
// must type-check, and each line after `@ts-expect-error` must not. Never run.

import {
  ElefanGaBootRun,
  ElefanGaRun,
  ElefanRsaRun,
  ElefanSaBootRun,
  ElefanSaRun,
  LfqData,
  ageAtLength,
  bootSummary,
  bootUniSummary,
  catchCurve,
  catchCurveAge,
  catchCurveBoot,
  drawSeed,
  elefanGrid,
  elefanGa,
  elefanGaBoot,
  elefanRsa,
  elefanSa,
  elefanSaBoot,
  lfqCreate,
  lfqFitCurves,
  lfqModify,
  lfqRaise,
  lfqResample,
  lfqRestructure,
  mEmpirical,
  mStochThen,
  powellWetherall,
  predictModBoot,
  predictModThompBell,
  prodMod,
  predictModYpr,
  readMeasurementsCsv,
  select,
  selectOgive,
  zBevertonHolt,
  zBevertonHoltAge,
  zCpue,
  vbgf,
  version,
  vpaAge,
  vpaBoot,
  vpaLength,
  type BootFit,
  type BootSummary,
  type BootUniSummary,
  type CatchCurve,
  type CatchCurveBoot,
  type CatchCurveBootOptions,
  type CatchCurveOptions,
  type CatchCurveSkip,
  type FmVecVpa,
  type VpaBoot,
  type VpaBootOptions,
  type VpaSkip,
  type ElefanGaBootOptions,
  type ElefanSaBootOptions,
  type SaBoot,
  type SaBootFit,
  type SaBootProgress,
  type GaBoot,
  type GaBootProgress,
  type CurveFit,
  type MStochThen,
  type MStochThenOptions,
  type PredictModBoot,
  type PredictModBootOptions,
  type PredictModBootSkip,
  type PredictModThompBell,
  type PredictModYpr,
  type StockParam,
  type EmpiricalMethod,
  type MEstimates,
  type RegressionLine,
  type SelectionOgive,
  type SizeDependentM,
  type ElefanGaOptions,
  type ElefanRsaOptions,
  type ElefanSaOptions,
  type FitCurvesOptions,
  type FittedPar,
  type GaFit,
  type GaProgress,
  type GaStop,
  type GrowthPar,
  type ScoredPar,
  type LfqArrays,
  type LfqArraysInput,
  type LfqCreateOptions,
  type LfqModifyOptions,
  type Measurements,
  type MeasurementsInput,
  type VbgfPar,
  type Matrix,
  type ParrotfishError,
  type ParrotfishErrorKind,
  type ProdMod,
  type ProdModData,
  type Select,
  type SelectGillnet,
  type SelectParam,
  type SelectTrawlNet,
  type ZCpue,
  type ZCpueOptions,
  type ZMatColumn,
  type RestructureOptions,
  type Restructured,
  type RsaFit,
  type RsaProgress,
  type SaFit,
  type SaProgress,
  type SaStop,
  type PowellWetherall,
  type PowellWetherallOptions,
  type SelectionCurve,
  type SelectivityList,
  type ZBevertonHolt,
  type ZBevertonHoltAge,
  type ZBevertonHoltOptions,
  type ZBevertonHoltPar,
  type LfqRaiseData,
  type LfqRaiseOptions,
  type PerGroup,
  type Raised,
  type Raising,
  type Vpa,
  type VpaOptions,
  type VpaPar,
} from "../../pkg-node/parrotfish_wasm.js";
import {
  ElefanGaWorker,
  ElefanWorker,
  type ElefanGaBootWorkerOptions,
  type ElefanGaWorkerOptions,
  type ElefanSaBootWorkerOptions,
} from "../../js/elefan-client.js";
import {
  serveElefan,
  serveElefanGa,
  type ElefanSaWorkerOptions,
  type FromWorkerMessage,
  type StartMessage,
  type ToWorkerMessage,
  type WorkerScope,
} from "../../js/elefan-protocol.js";

const v: string = version();
const drawn: number = drawSeed();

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
function csvLine(e: ParrotfishError): number | undefined {
  return e.line;
}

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

// elefanRsa: a grid or R's default ranges, a progress callback per cell, and the result.
const rsaOptions: ElefanRsaOptions = {
  linfFix: null,
  linfRange: [18, 20, 22],
  kRange: new Float64Array([0.5, 1]),
  C: 0,
  ts: 0,
  ma: 5,
  addlSqrt: false,
  agemax: null,
  flaggingOut: true,
  method: "cross",
  crossDate: "2024-01-15",
  crossMidLength: 15.5,
  crossMax: false,
  progress: (p: RsaProgress) => p.cell < p.nCells / 2 || p.score < 0.5,
};
const rsa: RsaFit = elefanRsa(lfq, rsaOptions);
elefanRsa(lfq);
const kRange: Float64Array = elefanGrid(0.1, 4, 30, true);
elefanRsa(lfq, { linfRange: elefanGrid(7, 20, 30), kRange });
elefanRsa(lfq, { linfFix: 20, progress: (p) => console.log(p.row, p.column, p.Linf, p.K, p.tAnchor, p.ESP) });
const grid: Matrix = rsa.scoreMat;
const [bestRow, bestColumn]: [number, number] = rsa.best;
const rsaNames: string[] = [...rsa.linfNames, ...rsa.kNames];
const rsaPar: number = rsa.par.C + rsa.par.ts + rsa.RnMax + rsa.espMat.data[0] + rsa.tAnchorMat.data[0];
const rsaCancelled: boolean = rsa.cancelled;
lfqFitCurves(lfq, rsa.par);

// elefanSa: R's default start or none (null), a time limit or none, and the result.
const saOptions: ElefanSaOptions = {
  seasonalised: true,
  initPar: null,
  lowPar: { Linf: 10 },
  upPar: { C: 1 },
  saTime: null,
  maxit: 100,
  nbStopImprovement: 20,
  saTemp: 1e5,
  ma: 7,
  addlSqrt: false,
  agemax: null,
  flaggingOut: true,
  seed: 1,
  progress: (p: SaProgress) => p.iter < 10 || p.RnMax < 0.5,
};
const sa: SaFit = elefanSa(lfq, saOptions);
elefanSa(lfq);
elefanSa(lfq, { progress: (p) => console.log(p.iter, p.maxit, p.temperature, p.evaluations, p.par.Linf) });
const saStop: SaStop = sa.stop;
const trace: Float64Array = sa.scoreTrace;
const saPar: number = sa.par.phiL + sa.iter + sa.seed + sa.ncohort + sa.agemax;
lfqFitCurves(lfq, sa.par, { ma: 7 });

// The worker: a Web Worker, options without a monitor, progress, cancel and stop.
declare const scope: WorkerScope;
declare const api: typeof import("../../pkg-node/parrotfish_wasm.js");
const fits = new ElefanGaWorker(
  () => new Worker(new URL("./elefan-worker.js", import.meta.url), { type: "module" }),
);
const workerOptions: ElefanGaWorkerOptions = { ma: 7, seed: 1 };
const cancel = new AbortController();
const stopEarly = new AbortController();
const fitted: Promise<GaFit> = fits.fit(lfq, workerOptions, {
  onProgress: (g) => console.log(g.iter, g.bestFitness),
  signal: cancel.signal,
  stopSignal: stopEarly.signal,
});
fits.fit(lfq.toArrays());
const busy: boolean = fits.busy;
fits.terminate();
// ElefanWorker runs any of the three; ElefanGaWorker is one, with fit.
const anyFit = new ElefanWorker(() => new Worker(new URL("./elefan-worker.js", import.meta.url), { type: "module" }));
const asWorker: ElefanWorker = fits;
const inWorkerRsa: Promise<RsaFit> = anyFit.elefanRsa(lfq, { linfRange: [18, 20] }, {
  onProgress: (p) => console.log(p.cell, p.nCells),
  stopSignal: stopEarly.signal,
});
const saInWorker: ElefanSaWorkerOptions = { maxit: 50, saTime: null };
const inWorkerSa: Promise<SaFit> = anyFit.elefanSa(lfq, saInWorker, {
  onProgress: (p) => console.log(p.iter, p.RnMax),
  signal: cancel.signal,
});
const inWorkerGa: Promise<GaFit> = anyFit.elefanGa(lfq, workerOptions);
serveElefan(api, scope);
serveElefanGa(api, scope);
const stopMessage: ToWorkerMessage = { type: "stop", id: 1 };
const canStop: boolean = ElefanWorker.canStopEarly;

// The fits a step at a time, as the worker runs them: each step's progress, then the result.
const gaRun = new ElefanGaRun(lfq, { ma: 7, seed: 1 });
const generation: GaProgress | undefined = gaRun.step();
const gaDone: boolean = gaRun.done;
const gaSeed: number = gaRun.seed;
const gaRunFit: GaFit = gaRun.finish();
gaRun.free();
const rsaRun = new ElefanRsaRun(lfq, { linfRange: [18, 20] });
const cell: RsaProgress | undefined = rsaRun.step();
const rsaRunFit: RsaFit = rsaRun.finish();
const saRun = new ElefanSaRun(lfq, { maxit: 50, saTime: null });
const saStep: SaProgress | undefined = saRun.done ? undefined : saRun.step();
const saRunFit: SaFit = saRun.finish();
const start: StartMessage = { type: "start", id: 1, lfq: lfq.toArrays(), options: workerOptions };
const startSa: StartMessage<"sa"> = {
  type: "start",
  id: 2,
  method: "sa",
  lfq: lfq.toArrays(),
  options: saInWorker,
};
function onReply(message: FromWorkerMessage): number | undefined {
  switch (message.type) {
    case "progress":
      if ("kind" in message.progress) return message.progress.resample;
      return "iter" in message.progress ? message.progress.iter : message.progress.cell;
    case "result":
      return "bootRaw" in message.result ? message.result.RnMax[0] : message.result.RnMax;
    case "error":
      return message.error.kind === "InvalidGaSetting" ? 1 : 0;
  }
}

// The bootstrap: elefanGaBoot, a step at a time, its summary, lfqResample and catchCurveBoot.
const bootOptions: ElefanGaBootOptions = {
  ma: 7,
  nresamp: 10,
  binSize: null,
  seed: 1,
  progress: (p) => (p.kind === "resample" ? p.fit.RnMax > 0 : p.iter < 10),
};
const boot: GaBoot = elefanGaBoot(lfq, bootOptions);
const bootLinf: Float64Array = boot.bootRaw.Linf;
const bootC: Float64Array | undefined = boot.bootRaw.C;
const bootRun = new ElefanGaBootRun(lfq, { nresamp: 2 });
const bootStep: GaBootProgress | undefined = bootRun.step();
const bootFit: BootFit | undefined = bootStep?.kind === "resample" ? bootStep.fit : undefined;
const bootFitted: number = bootRun.fitted;
const bootRunResult: GaBoot = bootRun.finish();
bootRun.free();
const summary: BootSummary = bootSummary(boot, { CI: 90, agemax: null });
const maxDenK: number | undefined = summary.maxDen.K;
const multiCi: [number, number] | undefined = summary.multiCI.Linf;
const bandwidth: Matrix | undefined = summary.density?.H;
bootSummary({ bootRaw: { Linf: [1], K: [1], tAnchor: [0] }, RnMax: [0.5] });
const uni: BootUniSummary = bootUniSummary([1, 2, null], { CI: 95 });
const resampled: LfqData | LfqData[] = lfqResample(lfq, { seed: 1, sampSize: null });
lfqResample(lfq, { boot });
const ccBootOptions: CatchCurveBootOptions = {
  calcOgive: true,
  regInt: [3, 8],
  natMort: "M",
  yearSel: [2020],
  CI: 90,
};
const ccBoot: CatchCurveBoot = catchCurveBoot(lfq, boot, ccBootOptions);
const skipped: (CatchCurveSkip | null)[] = ccBoot.skip;
const ccL50: Float64Array | null = ccBoot.L50;
// VPA with boot: natMort a bootRaw column or values, FM from catchCurveBoot
const vpaBootOptions: VpaBootOptions = {
  natMort: [0.5, 0.6, null],
  FM: ccBoot.FM ?? [],
  a: 0.01,
  b: 3,
  catchCorFac: [1, 2],
  landings: { "2016": 240000 },
  raiseBy: "year",
  analysisType: "CA",
  yearSel: 2016,
  yearCombine: true,
  CI: 90,
};
const vBoot: VpaBoot = vpaBoot(lfq, { ...boot, bootRaw: { ...boot.bootRaw, M: [0.5] } }, { ...vpaBootOptions, natMort: "M" });
const vSkip: (VpaSkip | null)[] = vBoot.skip;
const vFm: FmVecVpa | null = vBoot.FMvecVPA[0];
const vMedianN: number = vBoot.median.N;
const vPlusGroup: boolean | null = vBoot.plusGroup[0];
const bootInWorker: ElefanGaBootWorkerOptions = { nresamp: 20, seed: 2 };
const inWorkerBoot: Promise<GaBoot> = anyFit.elefanGaBoot(lfq, bootInWorker, {
  onProgress: (p) => console.log(p.kind, p.resample, p.nresamp),
  stopSignal: stopEarly.signal,
});
const startBoot: StartMessage<"gaBoot"> = {
  type: "start",
  id: 3,
  method: "gaBoot",
  lfq: lfq.toArrays(),
  options: bootInWorker,
};
// @ts-expect-error: R's name, not the option's
elefanGaBoot(lfq, { bin_size: 2 });
// @ts-expect-error: a progress function cannot be posted to a worker
anyFit.elefanGaBoot(lfq, { progress: () => {} });
// @ts-expect-error: bootSummary's CI keeps R's name
bootSummary(boot, { ci: 90 });
// @ts-expect-error: catchCurveBoot's regInt is one pair
catchCurveBoot(lfq, boot, { regInt: [[2, 7]] });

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
// @ts-expect-error: R's name, not the option's
elefanRsa(lfq, { Linf_range: [18, 20] });
// @ts-expect-error: TropFishR's two methods
elefanRsa(lfq, { method: "optimize" });
// @ts-expect-error: crossDate is a string
elefanRsa(lfq, { crossDate: new Date() });
// @ts-expect-error: R's name, not the option's
elefanSa(lfq, { SA_time: 10 });
// @ts-expect-error: initPar is GrowthPar, with TropFishR's names
elefanSa(lfq, { initPar: { linf: 20 } });
// @ts-expect-error: camelCase stop names
const notASaStop: SaStop = "sa_time";
// @ts-expect-error: a progress function cannot be posted to a worker
anyFit.elefanSa(lfq, { progress: () => true });
// @ts-expect-error: elefanRsa's progress is a cell, not a temperature step
anyFit.elefanRsa(lfq, {}, { onProgress: (p) => p.iter });
// @ts-expect-error: not a method
const notAMethod: StartMessage = { type: "start", id: 3, method: "vpa", lfq: lfq.toArrays(), options: {} };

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

// lfqCreate, readMeasurementsCsv and lfqModify
const measured: Measurements = readMeasurementsCsv("date,length\n2024-01-10,10.5\n");
const measuredDates: (string | null)[] = measured.dates;
const measuredFrequencies: Float64Array | null = measured.frequencies;
const createOptions: LfqCreateOptions = {
  binSize: 2, lmin: 0, lengthUnit: "mm", plusGroup: 15.5, aggregateDates: true,
};
const created: LfqData = lfqCreate(measured, createOptions);
const fromLists: MeasurementsInput = { lengths: [10.5, null], dates: ["2024-01-10", null], frequencies: null };
lfqCreate(fromLists);
lfqCreate({ lengths: new Float64Array([10.5]), dates: ["2024-01-10"], frequencies: [2] }, { plusGroup: false });
const modifyOptions: LfqModifyOptions = {
  binSize: 2, aggregate: "quarter", plusGroup: null, minDate: "2024-01-01", maxDate: null,
  years: [2024], lmin: 10, lmax: null,
};
const modified: LfqData = lfqModify(created, modifyOptions);
lfqModify(created, { years: 2024 });
lfqModify(created);
// @ts-expect-error: the length units are cm, mm and m
lfqCreate(measured, { lengthUnit: "inch" });
// @ts-expect-error: R's interactive plus group is not ported
lfqCreate(measured, { plusGroup: true });
// @ts-expect-error: R's name, not the option's
lfqCreate(measured, { bin_size: 2 });
// @ts-expect-error: lengths are required
lfqCreate({ dates: ["2024-01-10"] });
// @ts-expect-error: not an aggregation
lfqModify(created, { aggregate: "week" });
// @ts-expect-error: dates are strings
lfqModify(created, { minDate: new Date() });

// vbgf and ageAtLength
const vbgfPar: VbgfPar = { Linf: 80, K: 0.5, t0: -0.1, tAnchor: null, C: 0.5, ts: 0, D: 1 };
const lt: Float64Array = vbgf(vbgfPar, [0, 1, 2]);
const ages: Float64Array = ageAtLength({ Linf: 80, K: 0.5 }, new Float64Array([10, 20]));
vbgf({ Linf: 80, K: 0.5 }, [1, null]);
// @ts-expect-error: t_anchor is camelCase
vbgf({ Linf: 80, K: 0.5, t_anchor: 0.25 }, [1]);
// @ts-expect-error: K is required
vbgf({ Linf: 80 }, [1]);
// @ts-expect-error: the ages are numbers
vbgf(vbgfPar, ["1"]);

// mEmpirical, catchCurve and catchCurveAge
const method: EmpiricalMethod = "Pauly_Linf";
const mEstimates: MEstimates | SizeDependentM = mEmpirical([method, "Hoenig"], { Linf: 80, K_l: 0.5, temp: 25, tmax: 30 });
const mValues: Float64Array | undefined = "M" in mEstimates ? mEstimates.M : undefined;
mEmpirical("Gislason", { Linf: 80, K_l: 0.5, Bl: [10, 20], schooling: false });
mEmpirical("Then_tmax", { tmax: null });
// @ts-expect-error: not a method
mEmpirical("Pauly", { Linf: 80 });
// @ts-expect-error: K_l keeps R's name
mEmpirical("Then_growth", { Linf: 80, Kl: 0.5 });
const ccOptions: CatchCurveOptions = { M: 0.3, catchColumns: [1, 2], regInt: [[2, 7], [9, 15]], calcOgive: true, binSize: null };
const cc: CatchCurve = catchCurve({ midLengths: [10.5, 11.5], catch: { data: [1, 2], shape: [2, 1] } }, { Linf: 40, K: 0.5 }, ccOptions);
catchCurve(lfq, { Linf: 40, K: 0.5, tAnchor: 0.2, phiL: 2.9 }, { catchColumns: 1, auto: true });
catchCurve({ midLengths: [10.5], catch: { columns: [[1], [2]] } }, { Linf: 40, K: 0.5 }, { regInt: [1, 2] });
const line: RegressionLine = cc.lines[0];
const z: number = line.Z;
const fm: number | null = line.FM;
const ci: [number, number] = line.confidenceInt;
const ogive: SelectionOgive | null = cc.ogive;
const l50: number | null | undefined = ogive?.L50;
const ogiveWarning: string | null | undefined = ogive?.warning;
const rebinnedCatch: Float64Array | Matrix | undefined = cc.rebinned?.catch;
catchCurveAge({ age: ["0", "1", "7+"], catch: [10, 5, 2] }, { cumulative: true, auto: true });
// @ts-expect-error: catchCurve's par needs K
catchCurve({ midLengths: [10.5], catch: [1] }, { Linf: 40 }, { auto: true });
// @ts-expect-error: reg_int is camelCase
catchCurve({ midLengths: [10.5], catch: [1] }, { Linf: 40, K: 0.5 }, { reg_int: [1, 2] });
// @ts-expect-error: age data has no midLengths
catchCurveAge({ midLengths: [10.5], catch: [1] }, { auto: true });

export {
  method, mValues, z, fm, ci, l50, ogiveWarning, rebinnedCatch,
  measuredDates, measuredFrequencies, modified, lt, ages,
  v, mids, dates, counts, n, years, scores, rows, cols, asp, sqrt, kindOf, kinds, csvLine, notAKind,
  curveTimes, lengths, cohorts, score, hits, phiL, stop, best, solution, searched, fitted, busy,
  start, onReply,
  notAStop, grid, bestRow, bestColumn, rsaNames, rsaPar, rsaCancelled, saStop, trace, saPar,
  asWorker, inWorkerRsa, inWorkerSa, inWorkerGa, startSa, notASaStop, notAMethod,
  bootLinf, bootC, bootFit, bootFitted, bootRunResult, maxDenK, multiCi, bandwidth, uni, resampled,
  skipped, ccL50, inWorkerBoot, startBoot,
};

// The bootstrapped ELEFAN_SA: elefanSaBoot, a step at a time, in a worker, and its summary.
const saBootOptions: ElefanSaBootOptions = {
  ma: 7,
  nresamp: 10,
  saTime: null,
  maxit: 20,
  initPar: null,
  seed: -2,
  progress: (p) => (p.kind === "resample" ? p.fit.evaluations > 0 : p.temperature > 1),
};
const saBoot: SaBoot = elefanSaBoot(lfq, saBootOptions);
const saBootEvaluations: Float64Array = saBoot.evaluations;
const saBootRun = new ElefanSaBootRun(lfq, { nresamp: 2, saTime: 1 });
const saBootStep: SaBootProgress | undefined = saBootRun.step();
const saBootFit: SaBootFit | undefined = saBootStep?.kind === "resample" ? saBootStep.fit : undefined;
const saBootRn: number | undefined = saBootStep?.kind === "iteration" ? saBootStep.RnMax : undefined;
const saBootRunResult: SaBoot = saBootRun.finish();
saBootRun.free();
const saSummary: BootSummary = bootSummary(saBoot, { agemax: null });
lfqResample(lfq, { boot: saBoot });
catchCurveBoot(lfq, saBoot);
const saBootInWorker: ElefanSaBootWorkerOptions = { nresamp: 20, seed: 2, maxit: 10 };
const inWorkerSaBoot: Promise<SaBoot> = anyFit.elefanSaBoot(lfq, saBootInWorker, {
  onProgress: (p) => console.log(p.kind, p.resample, p.nresamp),
  stopSignal: stopEarly.signal,
});
const startSaBoot: StartMessage<"saBoot"> = {
  type: "start",
  id: 4,
  method: "saBoot",
  lfq: lfq.toArrays(),
  options: saBootInWorker,
};
// @ts-expect-error: ELEFAN_SA_boot has no nb.stop.improvement
elefanSaBoot(lfq, { nbStopImprovement: 5 });
// @ts-expect-error: a progress function cannot be posted to a worker
anyFit.elefanSaBoot(lfq, { progress: () => {} });

// zBevertonHolt, zBevertonHoltAge, powellWetherall and selectOgive
const zbhPar: ZBevertonHoltPar = { Linf: 30, K: 0.5 };
const zbhOptions: ZBevertonHoltOptions = { LprimeTprime: 14, catchColumns: [1, 2] };
const zbh: ZBevertonHolt = zBevertonHolt({ midLengths: [10, 12], catch: [5, 2] }, zbhPar, { LprimeTprime: 10 });
zBevertonHolt(lfq, { Linf: 30, K: 0.5, tAnchor: 0.2, phiL: 2.9 }, zbhOptions);
const zbhLmean: number = zbh.Lmean;
const zbhAge: ZBevertonHoltAge = zBevertonHoltAge({ age: ["1", "2", "3+"], catch: [5, 3, 1] }, { LprimeTprime: 2 });
const zbhTmean: number = zbhAge.tmean;
// @ts-expect-error: zBevertonHolt needs LprimeTprime
zBevertonHolt(lfq, zbhPar, { catchColumns: 1 });
// @ts-expect-error: zBevertonHolt's par needs K
zBevertonHolt(lfq, { Linf: 30 }, zbhOptions);
const pwOptions: PowellWetherallOptions = { regInt: [2, 9], catchColumns: 1 };
const pw: PowellWetherall = powellWetherall(lfq, pwOptions);
const pwLinf: number = pw.Linf_est;
const pwPoints: Float64Array = pw.Lmean_Lprime;
const pwCi: [number, number] = pw.confidenceInt_ZK;
// @ts-expect-error: powellWetherall's regInt is one pair
powellWetherall(lfq, { regInt: [[2, 9]] });
// @ts-expect-error: powellWetherall needs regInt
powellWetherall(lfq, { catchColumns: 1 });
const curve: SelectionCurve = "trawl_ogive";
const sList: SelectivityList = { selecType: curve, L50: 30, L75: 35, tc: null };
const sel: Float64Array = selectOgive(sList, [25, 30, 35]);
selectOgive({ selecType: "lognormal", meshSizes: [60, 80], select_p1: 2.8, select_p2: 0.12 }, new Float64Array([20]), 40);
// @ts-expect-error: an unknown curve
selectOgive({ selecType: "gillnet" }, [20]);
// @ts-expect-error: meshSizes keeps R's name
selectOgive({ selecType: "lognormal", mesh_sizes: [60, 80] }, [20]);
const selectivityKinds: ParrotfishErrorKind[] = [
  "UnknownSelectionCurve",
  "MissingSelectivityParameter",
  "CatchColumnsRequired",
  "NoPrimeClass",
  "LineNotFinite",
];

export { zbhLmean, zbhTmean, pwLinf, pwPoints, pwCi, sel, selectivityKinds };

// vpaAge and vpaLength
const vpaPar: VpaPar = { M: 0.2, a: 0.00984, b: 2.926 };
const vpaOptions: VpaOptions = { terminalE: 0.5, catchColumns: [1, 2], catchUnit: "'000", analysisType: "CA", LWUnit: "g" };
const vpaA: Vpa = vpaAge({ age: ["0", "1", "2+"], catch: [599, 678, 1097] }, vpaPar, { terminalF: 0.4 });
vpaAge({ age: [0, 1, 2], catch: { data: [1, 2, 3, 4, 5, 6], shape: [3, 2] } }, { M: [0.2, 0.3, 0.4], a: 0.01, b: 3 }, vpaOptions);
const vpaL: Vpa = vpaLength(lfq, { M: 0.3, a: 1e-5, b: 3, Linf: 65, K: 0.25, tAnchor: 0.4, phiL: 2.9 }, { terminalE: 0.5, catchColumns: 1 });
vpaLength({ midLengths: [10, 15], catch: [5, 2] }, { M: 0.3, a: 1e-5, b: 3, Linf: 65, K: 0.25 });
const vpaFm: Float64Array = vpaA.FM_calc;
const vpaWeights: Float64Array | null = vpaL.meanBodyWeight;
const vpaCohort: Float64Array | null = vpaA.catchCohort;
const vpaWarnings: string[] = vpaA.warnings;
const vpaMessages: string[] = vpaL.messages;
// @ts-expect-error: analysisType takes R's values
vpaAge({ age: [1], catch: [1] }, vpaPar, { terminalE: 0.5, analysisType: "vpa" });
// @ts-expect-error: LWUnit is kg or g
vpaLength(lfq, vpaPar, { terminalE: 0.5, LWUnit: "t" });
// @ts-expect-error: par takes TropFishR's names
vpaLength(lfq, { m: 0.2 }, { terminalE: 0.5 });
const vpaKinds: ParrotfishErrorKind[] = [
  "VpaNoTerminal",
  "VpaTerminalFNotPositive",
  "VpaTerminalEOutOfRange",
  "VpaTerminalNotFinite",
  "VpaMissingLengthWeight",
  "VpaMissingM",
  "VpaCatchInWeightForAges",
  "UnknownCatchUnit",
  "VpaCatchMatrixWithoutColumns",
  "VpaMissingLinf",
  "VpaMissingK",
  "VpaNoCatch",
  "VpaOneClass",
  "VpaMissingCondition",
];

// lfqRaise, and VPA's landings
const raiseData: LfqRaiseData = { midLengths: [10, 20], catch: { data: [2, 4, 1, 0], shape: [2, 2] }, dates: ["2020-06-01", "2021-06-01"] };
const byName: PerGroup = { "2020": 1000, "2021": 200 };
const raiseOptions: LfqRaiseOptions = { sampleWeight: [50, 40], by: "year", a: 0.01, b: 3, LWUnit: "g" };
const raised: Raised = lfqRaise(raiseData, byName, raiseOptions);
lfqRaise(lfq, new Float64Array([1000, 200]), { a: 0.01, b: 3 });
lfqRaise({ midLengths: [10, 20], catch: [2, 1], dates: null }, 1000, { sampleWeight: { "2020": 50 } });
lfqRaise({ midLengths: [10, 20], catch: [2, 1] }, [1000, null]);
const raisedCatch: Float64Array | Matrix = raised.catch;
const raising: Raising = raised.raising;
const raisingBy: "sample" | "year" = raising.by;
const raisingGroup: string[] = raising.group;
const raisingFactor: Float64Array = raising.factor;
const raisingEstimated: boolean = raising.estimated;
const vpaRaised: Vpa = vpaLength(raiseData, { M: 0.3, a: 1e-5, b: 3, Linf: 65, K: 0.25 }, { terminalE: 0.5, landings: [3000, 9000], sampleWeight: null, raiseBy: "sample" });
vpaLength(lfq, { M: 0.3, a: 1e-5, b: 3, Linf: 65, K: 0.25 }, { terminalE: 0.5, landings: byName, raiseBy: "year" });
const vpaRaising: Raising | null = vpaRaised.raising;
// @ts-expect-error: by is sample or year
lfqRaise(raiseData, 1000, { by: "month" });
// @ts-expect-error: the dates are strings
lfqRaise({ midLengths: [10, 20], catch: [2, 1], dates: [new Date()] }, 1000);
// @ts-expect-error: the landings are numbers
lfqRaise(raiseData, ["1000", "200"]);
// @ts-expect-error: the options are in camelCase
lfqRaise(raiseData, 1000, { sample_weight: [50, 40] });
// @ts-expect-error: raiseBy is sample or year
vpaLength(lfq, vpaPar, { terminalE: 0.5, landings: 1000, raiseBy: "month" });
const raiseKinds: ParrotfishErrorKind[] = [
  "VpaLandingsForAges",
  "VpaLandingsWithCatchUnit",
  "UnknownRaiseBy",
  "RaiseRowsMismatch",
  "RaiseByYearWithoutDates",
  "RaiseWrongLength",
  "RaiseNamesNotYears",
  "RaiseNotFinite",
  "RaiseMissingLengthWeight",
  "RaiseNoFish",
];

export {
  vpaFm,
  vpaWeights,
  vpaCohort,
  vpaWarnings,
  vpaMessages,
  vpaKinds,
  raisedCatch,
  raisingBy,
  raisingGroup,
  raisingFactor,
  raisingEstimated,
  vpaRaising,
  raiseKinds,
};

// predictModYpr and predictModThompBell
const threadfin = { Winf: 286, K: 0.37, t0: -0.2, M: 1.1, tr: 0.4 };
const ypr: PredictModYpr = predictModYpr(threadfin, { FMChange: [0, 0.5, 1], tcChange: [0.2, 0.4] });
const yprFmax: Float64Array = ypr.df_Es.Fmax;
const yprF05: Float64Array | null = ypr.df_Es.F05;
const yprLy: Float64Array | null = ypr.list_Lc_runs[0].Ly;
const yprRel: Float64Array = ypr.list_Lc_runs[0].Y_RRel;
const yprCurrent: number | undefined = ypr.currents?.currYPRRel;
predictModYpr(
  { ...threadfin, Linf: 80, midLengths: new Float64Array([10, 20]) },
  { sList: { selecType: "trawl_ogive", L50: 30, L75: 35 }, currE: 0.5, currLc: 30, lmin: 5, lincr: 1, LWUnit: "g" },
);
// a list of one element is the knife edge
predictModYpr(threadfin, { tcChange: 0.4, sList: { selecType: "trawl_ogive" } });
// @ts-expect-error: K and M are required
predictModYpr({ Winf: 286, tr: 0.4 });
// @ts-expect-error: options in camelCase
predictModYpr(threadfin, { FM_change: [0, 1] });
const stock: StockParam = { midLengths: [10, 20, 30], Linf: 80, K: 0.3, M: 0.4, a: 0.01, b: 3, FM: [0, 0.2, 0.5], par: { Lmat: 30 } };
const tb: PredictModThompBell = predictModThompBell(stock, { FMChange: [0, 0.5, 1], LcChange: [20, 30], currE: 0.4 });
const tbGridY: number | undefined = tb.branch === "grid" ? tb.mat_FM_Lc_comY.shape[0] : undefined;
const tbFmF04: number | undefined = tb.branch === "FM_change" ? tb.df_Es.F04 : undefined;
const tbSplineError: string | null | undefined = tb.branch === "FM_change" ? tb.sprSplineError : undefined;
const tbCurrF: Float64Array | undefined = tb.currents?.currF;
predictModThompBell({ age: ["0", "1", "2+"], meanWeight: [1, 2, 3], FM: 0.5, M: 1 }, { ageUnit: "month", plusGroup: 2, stockSize1: 100 });
// @ts-expect-error: ageUnit is year or month
predictModThompBell(stock, { ageUnit: "week" });
const predictKinds: ParrotfishErrorKind[] = ["YprNoReferencePoint", "ThompBellGridWithAges", "StockSimPlusGroup", "SmoothSplineTooFewUniqueX"];
// predict_mod with boot: the selection of catchCurveBoot, or FMvecVPA of vpaBoot
const pmBootOptions: PredictModBootOptions = {
  type: "ThompBell",
  FMChange: [0, 0.5, 1],
  natMort: "M",
  a: 0.0001,
  b: 3,
  Lmat: 7,
  wmat: 2,
  stockSize1: 1000,
  binSize: 2,
  CI: 90,
};
const pmBoot: PredictModBoot = predictModBoot(lfq, boot, pmBootOptions);
const pmBootSkip: PredictModBootSkip | null = pmBoot.skip[0];
const pmBootSpr: Float64Array | undefined = pmBoot.SPR;
const pmBootF01Median: number | undefined = pmBoot.median.F01;
const pmBootTotY: Float64Array | null = pmBoot.totY[0];
predictModBoot(lfq, { ...boot, FMvecVPA: vBoot.FMvecVPA }, { ...pmBootOptions, bootSel: "VPA", natMort: [0.5] });
// @ts-expect-error: type is required
predictModBoot(lfq, boot, { FMChange: [0, 1], natMort: "M" });
const pmBootKinds: ParrotfishErrorKind[] = ["PredictModBootNoFmChange", "PredictModBootMissingLinf", "ApproxTooFewValues"];

export { yprFmax, yprF05, yprLy, yprRel, yprCurrent, tbGridY, tbFmF04, tbSplineError, tbCurrF, predictKinds };
export { pmBootSkip, pmBootSpr, pmBootF01Median, pmBootTotY, pmBootKinds };

// Z_CPUE: Z_mat (an array of columns) with the standard method, Z with the others
const zc: ZCpue = zCpue(["1983S", "1982A", "1982S"], [0.64, 1.14, 1.64], [182, 111, 67]);
const zcColumns: ZMatColumn[] | undefined = "Z_mat" in zc ? zc.Z_mat : undefined;
const zcValues: string[] | Float64Array | undefined = zcColumns?.[1].values;
const zcOptions: ZCpueOptions = { method: "RobsonChapman", omitAge1: true };
const zcZ: number | undefined = (z => ("Z" in z ? z.Z : undefined))(zCpue([], [], Float64Array.from([3, 2, 1]), zcOptions));
zCpue(["a", "b"], ["1", "2+"], [3, null]);
// @ts-expect-error: methods are R's, case-sensitive
zCpue(["a", "b"], [1, 2], [3, 1], { method: "heincke" });
// @ts-expect-error: cohort labels are strings
zCpue([2001, 2002], [1, 2], [3, 1]);
// MstochThen: the boot object of elefanGaBoot or elefanSaBoot
const msOptions: MStochThenOptions = { resid: true, seed: null, CI: 90 };
const ms: MStochThen = mStochThen(boot, msOptions);
const msM: Float64Array = ms.M_Then;
const msMedian: number = ms.median.M_Then;
const msCi: [number, number] = ms.CI.M_Then;
mStochThen({ bootRaw: { Linf: [10], K: [2] } }, { seed: 4 });
// @ts-expect-error: resid is a boolean
mStochThen(boot, { resid: 1 });
const msKinds: ParrotfishErrorKind[] = [
  "TooFewCpueAgeGroups",
  "UnknownZCpueMethod",
  "CpueLengthMismatch",
  "BootMissingColumns",
  "BootSeedCount",
  "BootRawColumnLength",
];

export { zcValues, zcZ, msM, msMedian, msCi, msKinds };

// prod_mod: f or CPUE or both; the coefficients as [a, b]
const pmData: ProdModData = { year: [2001, 2002, 2003], Y: Float64Array.from([10, 18, 23]), f: [2, 4, null] };
const pm: ProdMod = prodMod(pmData);
const pmLm: [number, number] = pm.Schaefer_lm;
const pmMsy: number = pm.Fox_MSY;
const pmLn: Float64Array = pm.ln_CPUE;
prodMod({ year: [1], Y: [1], CPUE: [2], f: null });
// @ts-expect-error: Y is required
prodMod({ year: [1], f: [1] });
// select: by type, gillnet or trawl_net
const selParam: SelectParam = {
  midLengths: ["6.5", "7.5+"],
  type: "trawl_net",
  catchPerNet: { data: [50, 1, 45, 3], shape: [2, 2] },
  meshSizes: [1, 3],
};
const sl: Select = select(selParam);
const selTrawl: SelectTrawlNet | undefined = sl.type === "trawl_net" ? sl : undefined;
const selGill: SelectGillnet | undefined = sl.type === "gillnet" ? sl : undefined;
const selL50: number | undefined = sl.type === "trawl_net" ? sl.L50 : undefined;
const selSd: number | undefined = sl.type === "gillnet" ? sl.standDev : undefined;
const selLm: [number, number] = sl.linearMod;
select({ midLengths: null, type: null, catchPerNet: { data: [1, 2], shape: [1, 2] } });
// @ts-expect-error: the types are R's, case-sensitive
select({ ...selParam, type: "Gillnet" });
// @ts-expect-error: the catch is a matrix
select({ ...selParam, catchPerNet: [1, 2] });
const pmSelKinds: ParrotfishErrorKind[] = [
  "ProdModLengthsDiffer",
  "SelectMissingMidLengths",
  "SelectMissingType",
  "UnknownSelectType",
  "SelectTooFewNets",
  "SelectLengthsDiffer",
  "SelectNoMeshSizes",
];

export { pmLm, pmMsy, pmLn, selTrawl, selGill, selL50, selSd, selLm, pmSelKinds };
