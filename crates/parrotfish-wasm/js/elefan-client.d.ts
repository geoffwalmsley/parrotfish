// ElefanGaWorker: runs ELEFAN_GA in a Web Worker (elefan-worker.js) from the main thread, with
// progress, cancellation and, on cross-origin isolated pages, stopping early.

import type { GaFit, GaProgress, LfqArraysInput, LfqData } from "./parrotfish_wasm.js";
import type { ElefanGaWorkerOptions } from "./elefan-protocol.js";

export type { ElefanGaWorkerOptions } from "./elefan-protocol.js";

/** A worker to post fits to: a Web Worker, or a Node.js worker_threads Worker. */
export type ElefanGaWorkerLike =
  | {
      postMessage(message: unknown): void;
      addEventListener(type: string, listener: (event: any) => void): void;
      terminate(): unknown;
    }
  | {
      postMessage(message: unknown): void;
      on(type: string, listener: (value: any) => void): unknown;
      terminate(): unknown;
    };

/** How to follow and end a fit. */
export interface FitControl {
  /** Called with each generation, as the worker finishes it. */
  onProgress?: (generation: GaProgress) => void;
  /**
   * Cancels the fit at once: the worker is terminated (and made anew for the next fit), and
   * the promise rejects with the signal's reason.
   */
  signal?: AbortSignal;
  /**
   * Stops the fit after the current generation: the promise resolves with the result so far
   * (`stop` is `"cancelled"`), the result `maxiter` set to that generation would give.
   * Needs `ElefanGaWorker.canStopEarly`; otherwise `fit` rejects.
   */
  stopSignal?: AbortSignal;
}

export declare class ElefanGaWorker {
  /**
   * Whether `stopSignal` can be used: SharedArrayBuffer is available, which a browser
   * allows only on a cross-origin isolated page (COOP and COEP headers).
   */
  static get canStopEarly(): boolean;

  /**
   * @param createWorker Makes the worker, when the first fit starts and again after a cancel:
   *   `() => new Worker(new URL("parrotfish-wasm/elefan-worker.js", import.meta.url), { type: "module" })`.
   */
  constructor(createWorker: () => ElefanGaWorkerLike);

  /** Whether a fit is running. */
  get busy(): boolean;

  /**
   * Runs `elefanGa(lfq, options)` in the worker, one fit at a time: a second `fit` while one
   * runs rejects. `lfq` is an `LfqData` (posted as `toArrays()`) or its arrays.
   */
  fit(
    lfq: LfqData | LfqArraysInput,
    options?: ElefanGaWorkerOptions,
    control?: FitControl,
  ): Promise<GaFit>;

  /** Terminates the worker; a running fit rejects with an AbortError. */
  terminate(): void;
}
