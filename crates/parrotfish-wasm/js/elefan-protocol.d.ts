// The messages between ElefanWorker (elefan-client.js) and the ELEFAN worker
// (elefan-protocol.js). The worker runs a fit a step at a time and returns to its event loop
// between steps, so it reads a "stop" message during the fit, and then posts the result so far.
// The main thread cancels at once by terminating the worker.

import type {
  ElefanGaBootOptions,
  ElefanGaOptions,
  ElefanRsaOptions,
  ElefanSaBootOptions,
  ElefanSaOptions,
  GaBoot,
  GaBootProgress,
  GaFit,
  GaProgress,
  LfqArraysInput,
  ParrotfishErrorKind,
  RsaFit,
  RsaProgress,
  SaBoot,
  SaBootProgress,
  SaFit,
  SaProgress,
} from "./parrotfish_wasm.js";

/** The options of a fit in a worker: those of `elefanRsa`, without `progress` (a function). */
export type ElefanRsaWorkerOptions = Omit<ElefanRsaOptions, "progress">;
/** The options of a fit in a worker: those of `elefanGa`, without `progress` (a function). */
export type ElefanGaWorkerOptions = Omit<ElefanGaOptions, "progress">;
/** The options of a fit in a worker: those of `elefanSa`, without `progress` (a function). */
export type ElefanSaWorkerOptions = Omit<ElefanSaOptions, "progress">;
/** The options of a fit in a worker: those of `elefanGaBoot`, without `progress` (a function). */
export type ElefanGaBootWorkerOptions = Omit<ElefanGaBootOptions, "progress">;
/** The options of a fit in a worker: those of `elefanSaBoot`, without `progress` (a function). */
export type ElefanSaBootWorkerOptions = Omit<ElefanSaBootOptions, "progress">;

/** The fits a worker runs: `elefanRsa`, `elefanGa`, `elefanSa`, `elefanGaBoot` and `elefanSaBoot`. */
export type ElefanMethod = "rsa" | "ga" | "sa" | "gaBoot" | "saBoot";

/** Each fit's options in a worker, its progress and its result. */
export interface ElefanFits {
  rsa: { options: ElefanRsaWorkerOptions; progress: RsaProgress; result: RsaFit };
  ga: { options: ElefanGaWorkerOptions; progress: GaProgress; result: GaFit };
  sa: { options: ElefanSaWorkerOptions; progress: SaProgress; result: SaFit };
  gaBoot: { options: ElefanGaBootWorkerOptions; progress: GaBootProgress; result: GaBoot };
  saBoot: { options: ElefanSaBootWorkerOptions; progress: SaBootProgress; result: SaBoot };
}

/** Main thread to worker: run `method`'s fit on `LfqData.fromArrays(lfq)` with `options`. */
export interface StartMessage<M extends ElefanMethod = ElefanMethod> {
  type: "start";
  /** Identifies the fit in the worker's replies. */
  id: number;
  /**
   * The fit: `"rsa"` (`elefanRsa`), `"ga"` (`elefanGa`, the default), `"sa"` (`elefanSa`),
   * `"gaBoot"` (`elefanGaBoot`) or `"saBoot"` (`elefanSaBoot`).
   */
  method?: M;
  lfq: LfqArraysInput;
  options: ElefanFits[M]["options"];
}

/**
 * Main thread to worker: stop the fit `id` after the step the worker is in, and post its result
 * so far (as the fit's `progress` returning `false` would give). Ignored once the fit has ended.
 */
export interface StopMessage {
  type: "stop";
  id: number;
}

/** Worker to main thread: a step of the fit is done (what its `progress` function gets). */
export interface ProgressMessage<M extends ElefanMethod = ElefanMethod> {
  type: "progress";
  id: number;
  progress: ElefanFits[M]["progress"];
}

/** Worker to main thread: the fit's result. */
export interface ResultMessage<M extends ElefanMethod = ElefanMethod> {
  type: "result";
  id: number;
  result: ElefanFits[M]["result"];
}

/** An error, posted as a plain object (a cloned Error loses `kind`). */
export interface PostedError {
  name: string;
  message: string;
  /** A ParrotfishError's kind. */
  kind?: ParrotfishErrorKind;
}

/** Worker to main thread: the fit failed. */
export interface ErrorMessage {
  type: "error";
  id: number;
  error: PostedError;
}

export type ToWorkerMessage = StartMessage | StopMessage;
export type FromWorkerMessage = ProgressMessage | ResultMessage | ErrorMessage;

/** Where the worker serves fits: a worker's global scope, or Node.js's `parentPort`. */
export interface WorkerScope {
  postMessage(message: FromWorkerMessage): void;
  addEventListener(type: "message", listener: (event: MessageEvent) => void): void;
}

/**
 * Serves fits on `scope`: every "start" message runs its method's fit once `ready` resolves, a
 * step at a time (`ElefanRsaRun`, `ElefanGaRun`, `ElefanSaRun`, `ElefanGaBootRun`,
 * `ElefanSaBootRun`), posting "progress" after each
 * step, then "result" or "error"; a "stop" message ends the fit with the result so far.
 */
export function serveElefan(
  api: typeof import("./parrotfish_wasm.js"),
  scope: WorkerScope,
  ready?: Promise<unknown>,
): void;

/** `serveElefan`, under the name it had when the worker ran `elefanGa` only. */
export const serveElefanGa: typeof serveElefan;
