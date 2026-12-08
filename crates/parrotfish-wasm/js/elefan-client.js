// The main-thread side of the ELEFAN Web Worker: ElefanWorker posts a fit (elefanRsa, elefanGa
// or elefanSa) to a worker that runs elefan-protocol.js, and resolves with its result;
// ElefanGaWorker is an ElefanWorker with `fit` for elefanGa, as it was before the worker ran the
// other two (types: elefan-client.d.ts; TECHNICAL.md, "Fitting in a Web Worker").
//
// Cancelling terminates the worker: a fit is one synchronous WebAssembly call, so the worker
// reads no message until it ends. Stopping early (keeping the result so far) needs a flag the
// worker can read during the call, a SharedArrayBuffer, so a cross-origin isolated page.

/** Whether `fit`'s `stopSignal` can be used: SharedArrayBuffer is available. */
function canStopEarly() {
  return typeof SharedArrayBuffer === "function" && globalThis.crossOriginIsolated !== false;
}

/** Listens to a Web Worker (an EventTarget) or a Node.js worker_threads Worker (an EventEmitter). */
function listen(worker, type, listener) {
  if (typeof worker.addEventListener === "function") {
    worker.addEventListener(type, listener);
  } else {
    worker.on(type, (value) => listener(type === "message" ? { data: value } : value));
  }
}

/** The Error a failed worker reports: a Web Worker's ErrorEvent, or Node's Error. */
function workerError(event) {
  if (event instanceof Error) return event;
  if (event?.error instanceof Error) return event.error;
  return new Error(event?.message || "the ELEFAN worker failed");
}

/** A posted error back as an Error, a ParrotfishError keeping its kind. */
function postedError({ name, message, kind }) {
  const error = new Error(message);
  error.name = name;
  if (kind !== undefined) error.kind = kind;
  return error;
}

const abortError = (message) => new DOMException(message, "AbortError");

export class ElefanWorker {
  /** Whether a fit's `stopSignal` can be used: needs SharedArrayBuffer (cross-origin isolation). */
  static get canStopEarly() {
    return canStopEarly();
  }

  #createWorker;
  #worker = undefined;
  #current = undefined;
  #lastId = 0;

  /**
   * @param createWorker Makes the worker, when the first fit starts and again after a cancel:
   *   `() => new Worker(new URL("parrotfish-wasm/elefan-worker.js", import.meta.url), { type: "module" })`.
   */
  constructor(createWorker) {
    if (typeof createWorker !== "function") {
      throw new TypeError(`${new.target.name} needs a function that makes the worker`);
    }
    this.#createWorker = createWorker;
  }

  /** Whether a fit is running. */
  get busy() {
    return this.#current !== undefined;
  }

  /** Runs `elefanRsa(lfq, options)` in the worker; see `#run`. */
  elefanRsa(lfq, options, control) {
    return this.#run("rsa", lfq, options, control);
  }

  /** Runs `elefanGa(lfq, options)` in the worker; see `#run`. */
  elefanGa(lfq, options, control) {
    return this.#run("ga", lfq, options, control);
  }

  /** Runs `elefanSa(lfq, options)` in the worker; see `#run`. */
  elefanSa(lfq, options, control) {
    return this.#run("sa", lfq, options, control);
  }

  /**
   * Runs a fit in the worker, one fit at a time.
   *
   * `onProgress` is called after each step (what the fit's `progress` gets). Aborting `signal`
   * cancels the fit at once: the worker is terminated and the promise rejects with the
   * signal's reason. Aborting `stopSignal` stops the fit after the current step, and the
   * promise resolves with the result so far; it needs `ElefanWorker.canStopEarly`.
   */
  #run(method, lfq, options = {}, { onProgress, signal, stopSignal } = {}) {
    if (this.#current !== undefined) {
      return Promise.reject(
        new Error("a fit is already running in this worker: wait for it, or cancel it"),
      );
    }
    if (options?.progress) {
      return Promise.reject(
        new TypeError("a progress function cannot be posted to a worker: use onProgress"),
      );
    }
    if (stopSignal !== undefined && !canStopEarly()) {
      return Promise.reject(
        new Error(
          "stopping early needs SharedArrayBuffer, so a cross-origin isolated page; cancel instead",
        ),
      );
    }
    if (signal?.aborted) return Promise.reject(signal.reason);

    const arrays = typeof lfq?.toArrays === "function" ? lfq.toArrays() : lfq;
    const stop = stopSignal === undefined ? undefined : new Int32Array(new SharedArrayBuffer(4));
    const id = ++this.#lastId;
    return new Promise((resolve, reject) => {
      const onAbort = () => this.#end(signal.reason, true);
      const onStop = () => Atomics.store(stop, 0, 1);
      signal?.addEventListener("abort", onAbort, { once: true });
      stopSignal?.addEventListener("abort", onStop, { once: true });
      if (stopSignal?.aborted) onStop();
      const cleanup = () => {
        signal?.removeEventListener("abort", onAbort);
        stopSignal?.removeEventListener("abort", onStop);
      };
      this.#current = {
        id,
        onProgress,
        resolve: (result) => (cleanup(), resolve(result)),
        reject: (error) => (cleanup(), reject(error)),
      };
      try {
        this.#ensureWorker().postMessage({ type: "start", id, method, lfq: arrays, options, stop });
      } catch (error) {
        this.#end(error, false);
      }
    });
  }

  /** Terminates the worker; a running fit rejects with an AbortError. */
  terminate() {
    this.#end(abortError("the ELEFAN worker was terminated"), true);
  }

  #ensureWorker() {
    if (this.#worker === undefined) {
      const worker = this.#createWorker();
      listen(worker, "message", (event) => this.#onMessage(worker, event.data));
      listen(worker, "error", (event) => this.#onFailure(worker, workerError(event)));
      listen(worker, "messageerror", () =>
        this.#onFailure(worker, new Error("a message from the ELEFAN worker could not be read")),
      );
      this.#worker = worker;
    }
    return this.#worker;
  }

  #onMessage(worker, message) {
    const current = this.#current;
    if (worker !== this.#worker || current === undefined || message?.id !== current.id) return;
    if (message.type === "progress") {
      current.onProgress?.(message.progress);
    } else if (message.type === "result") {
      this.#current = undefined;
      current.resolve(message.result);
    } else if (message.type === "error") {
      this.#current = undefined;
      current.reject(postedError(message.error));
    }
  }

  #onFailure(worker, error) {
    if (worker !== this.#worker) return;
    this.#end(error, true);
  }

  /** Rejects the running fit, if any, with `reason`; terminates the worker if asked. */
  #end(reason, terminate) {
    const current = this.#current;
    this.#current = undefined;
    if (terminate && this.#worker !== undefined) {
      const worker = this.#worker;
      this.#worker = undefined;
      worker.terminate();
    }
    current?.reject(reason);
  }
}

/**
 * An ElefanWorker with `fit`, which runs `elefanGa`: the API of the worker before it ran
 * `elefanRsa` and `elefanSa` too.
 */
export class ElefanGaWorker extends ElefanWorker {
  /**
   * Runs `elefanGa(lfq, options)` in the worker, one fit at a time.
   *
   * `onProgress` is called with each generation. Aborting `signal` cancels the fit at once:
   * the worker is terminated and the promise rejects with the signal's reason. Aborting
   * `stopSignal` stops the fit after the current generation, and the promise resolves with
   * the result so far (`stop` is `"cancelled"`); it needs `ElefanGaWorker.canStopEarly`.
   */
  fit(lfq, options, control) {
    return this.elefanGa(lfq, options, control);
  }
}
