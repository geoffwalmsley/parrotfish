// The messages between ElefanGaWorker (elefan-client.js) and the ELEFAN_GA worker
// (elefan-protocol.js). There is no "cancel" message: a fit is one synchronous WebAssembly call,
// so the worker reads no message until it ends. The main thread cancels by terminating the
// worker, or stops early through the shared `stop` flag.

import type {
  ElefanGaOptions,
  GaFit,
  GaProgress,
  LfqArraysInput,
  ParrotfishErrorKind,
} from "./parrotfish_wasm.js";

/** The options of a fit in a worker: those of `elefanGa`, without `progress` (a function). */
export type ElefanGaWorkerOptions = Omit<ElefanGaOptions, "progress">;

/** Main thread to worker: run `elefanGa(LfqData.fromArrays(lfq), options)`. */
export interface StartMessage {
  type: "start";
  /** Identifies the fit in the worker's replies. */
  id: number;
  lfq: LfqArraysInput;
  options: ElefanGaWorkerOptions;
  /**
   * A flag on a SharedArrayBuffer: the main thread sets element 0 to a value other than 0
   * (`Atomics.store`) to stop the fit after the current generation, keeping the result so far.
   */
  stop?: Int32Array;
}

/** Worker to main thread: a generation is done. */
export interface ProgressMessage {
  type: "progress";
  id: number;
  generation: GaProgress;
}

/** Worker to main thread: the fit's result. */
export interface ResultMessage {
  type: "result";
  id: number;
  result: GaFit;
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

export type ToWorkerMessage = StartMessage;
export type FromWorkerMessage = ProgressMessage | ResultMessage | ErrorMessage;

/** Where the worker serves fits: a worker's global scope, or Node.js's `parentPort`. */
export interface WorkerScope {
  postMessage(message: FromWorkerMessage): void;
  addEventListener(type: "message", listener: (event: MessageEvent) => void): void;
}

/**
 * Serves fits on `scope`: every "start" message runs `api.elefanGa` once `ready` resolves,
 * posting "progress" per generation, then "result" or "error".
 */
export function serveElefanGa(
  api: typeof import("./parrotfish_wasm.js"),
  scope: WorkerScope,
  ready?: Promise<unknown>,
): void;
