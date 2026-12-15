// ElefanWorker: runs ELEFAN's fits (elefanRsa, elefanGa, elefanSa, elefanGaBoot, elefanSaBoot) in a Web Worker
// (elefan-worker.js) from the main thread, with progress, cancellation and stopping early
// (keeping the result so far), on any static host. ElefanGaWorker is an ElefanWorker with `fit` for elefanGa.

import type {
  GaBoot,
  GaBootProgress,
  GaFit,
  GaProgress,
  LfqArraysInput,
  LfqData,
  RsaFit,
  RsaProgress,
  SaBoot,
  SaBootProgress,
  SaFit,
  SaProgress,
} from "./parrotfish_wasm.js";
import type {
  ElefanGaBootWorkerOptions,
  ElefanGaWorkerOptions,
  ElefanRsaWorkerOptions,
  ElefanSaBootWorkerOptions,
  ElefanSaWorkerOptions,
} from "./elefan-protocol.js";

export type {
  ElefanGaBootWorkerOptions,
  ElefanGaWorkerOptions,
  ElefanRsaWorkerOptions,
  ElefanSaBootWorkerOptions,
  ElefanSaWorkerOptions,
} from "./elefan-protocol.js";

/** A worker to post fits to: a Web Worker, or a Node.js worker_threads Worker. */
export type ElefanWorkerLike =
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

/** `ElefanWorkerLike`, under the name it had when the worker ran `elefanGa` only. */
export type ElefanGaWorkerLike = ElefanWorkerLike;

/** How to follow and end a fit; `P` is what its `progress` gets (a generation by default). */
export interface FitControl<P = GaProgress> {
  /** Called after each step of the fit (a cell, a generation, a temperature step), as the worker finishes it. */
  onProgress?: (progress: P) => void;
  /**
   * Cancels the fit at once: the worker is terminated (and made anew for the next fit), and
   * the promise rejects with the signal's reason.
   */
  signal?: AbortSignal;
  /**
   * Stops the fit after the current step: the promise resolves with the result so far
   * (`elefanGa`: `stop` is `"cancelled"`, the result `maxiter` set to that generation would
   * give; `elefanSa`: `stop` is `"cancelled"`, the best fit so far; `elefanRsa`: `cancelled`
   * is `true`, the cells scored so far; `elefanGaBoot` and `elefanSaBoot`: `cancelled` is
   * `true`, the resamples fitted so far). The worker reads the stop between two steps of the
   * fit: no SharedArrayBuffer or cross-origin isolation needed.
   */
  stopSignal?: AbortSignal;
}

export declare class ElefanWorker {
  /**
   * Whether `stopSignal` can be used: always `true`, as the worker reads a "stop" message
   * between steps. Kept from when stopping early needed SharedArrayBuffer (a cross-origin
   * isolated page).
   */
  static get canStopEarly(): boolean;

  /**
   * @param createWorker Makes the worker, when the first fit starts and again after a cancel:
   *   `() => new Worker(new URL("parrotfish-wasm/elefan-worker.js", import.meta.url), { type: "module" })`.
   */
  constructor(createWorker: () => ElefanWorkerLike);

  /** Whether a fit is running. */
  get busy(): boolean;

  /**
   * Runs `elefanRsa(lfq, options)` in the worker, one fit at a time: a second fit while one
   * runs rejects. `lfq` is an `LfqData` (posted as `toArrays()`) or its arrays.
   */
  elefanRsa(
    lfq: LfqData | LfqArraysInput,
    options?: ElefanRsaWorkerOptions,
    control?: FitControl<RsaProgress>,
  ): Promise<RsaFit>;

  /** Runs `elefanGa(lfq, options)` in the worker, one fit at a time. */
  elefanGa(
    lfq: LfqData | LfqArraysInput,
    options?: ElefanGaWorkerOptions,
    control?: FitControl<GaProgress>,
  ): Promise<GaFit>;

  /**
   * Runs `elefanSa(lfq, options)` in the worker, one fit at a time. Its time limit (`saTime`)
   * is measured with the worker's `performance.now()`.
   */
  elefanSa(
    lfq: LfqData | LfqArraysInput,
    options?: ElefanSaWorkerOptions,
    control?: FitControl<SaProgress>,
  ): Promise<SaFit>;

  /**
   * Runs `elefanGaBoot(lfq, options)` in the worker, one fit at a time. `onProgress` gets each
   * generation of each resample and each resample's fit; `stopSignal` keeps the resamples
   * fitted so far.
   */
  elefanGaBoot(
    lfq: LfqData | LfqArraysInput,
    options?: ElefanGaBootWorkerOptions,
    control?: FitControl<GaBootProgress>,
  ): Promise<GaBoot>;

  /**
   * Runs `elefanSaBoot(lfq, options)` in the worker, one fit at a time. `onProgress` gets each
   * temperature step of each resample and each resample's fit; `stopSignal` keeps the
   * resamples fitted so far.
   */
  elefanSaBoot(
    lfq: LfqData | LfqArraysInput,
    options?: ElefanSaBootWorkerOptions,
    control?: FitControl<SaBootProgress>,
  ): Promise<SaBoot>;

  /** Terminates the worker; a running fit rejects with an AbortError. */
  terminate(): void;
}

/** An ElefanWorker with `fit`, which runs `elefanGa`. */
export declare class ElefanGaWorker extends ElefanWorker {
  /**
   * Runs `elefanGa(lfq, options)` in the worker, one fit at a time: a second `fit` while one
   * runs rejects. `lfq` is an `LfqData` (posted as `toArrays()`) or its arrays.
   */
  fit(
    lfq: LfqData | LfqArraysInput,
    options?: ElefanGaWorkerOptions,
    control?: FitControl,
  ): Promise<GaFit>;
}
