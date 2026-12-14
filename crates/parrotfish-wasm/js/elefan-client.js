// The main-thread side of the ELEFAN Web Worker: ElefanWorker posts a fit (elefanRsa, elefanGa,
// elefanSa, elefanGaBoot or elefanSaBoot) to a worker that runs elefan-protocol.js, and resolves with its result;
// ElefanGaWorker is an ElefanWorker with `fit` for elefanGa, as it was before the worker ran the
// other two (types: elefan-client.d.ts; TECHNICAL.md, "Fitting in a Web Worker").
//
// Cancelling (`signal`) terminates the worker at once and rejects. Stopping early
// (`stopSignal`) posts a "stop" message, which the worker reads between two steps of the fit,
// as it returns to its event loop between them; it then posts the result so far. Both work on
// any static host: no SharedArrayBuffer, so no cross-origin isolation (#59).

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
  /**
   * Whether a fit's `stopSignal` can be used: always, now that the worker reads a "stop"
   * message between steps. Kept from when it needed SharedArrayBuffer.
   */
  static get canStopEarly() {
    return true;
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

  /** Runs `elefanGaBoot(lfq, options)` in the worker; see `#run`. */
  elefanGaBoot(lfq, options, control) {
    return this.#run("gaBoot", lfq, options, control);
  }

  /** Runs `elefanSaBoot(lfq, options)` in the worker; see `#run`. */
  elefanSaBoot(lfq, options, control) {
    return this.#run("saBoot", lfq, options, control);
  }

  /**
   * Runs a fit in the worker, one fit at a time.
   *
   * `onProgress` is called after each step (what the fit's `progress` gets). Aborting `signal`
   * cancels the fit at once: the worker is terminated and the promise rejects with the
   * signal's reason. Aborting `stopSignal` stops the fit after the step the worker is in, and
   * the promise resolves with the result so far.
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
    if (signal?.aborted) return Promise.reject(signal.reason);

    const arrays = typeof lfq?.toArrays === "function" ? lfq.toArrays() : lfq;
    const id = ++this.#lastId;
    return new Promise((resolve, reject) => {
      const onAbort = () => this.#end(signal.reason, true);
      // The worker reads it between two steps of the fit, then posts the result so far.
      const onStop = () => {
        if (this.#current?.id === id) this.#worker?.postMessage({ type: "stop", id });
      };
      signal?.addEventListener("abort", onAbort, { once: true });
      stopSignal?.addEventListener("abort", onStop, { once: true });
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
        this.#ensureWorker().postMessage({ type: "start", id, method, lfq: arrays, options });
        if (stopSignal?.aborted) onStop();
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
   * the result so far (`stop` is `"cancelled"`).
   */
  fit(lfq, options, control) {
    return this.elefanGa(lfq, options, control);
  }
}
