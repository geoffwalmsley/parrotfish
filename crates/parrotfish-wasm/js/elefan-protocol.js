// The worker side of the ELEFAN Web Worker: runs one of the fits, `elefanRsa`, `elefanGa`,
// `elefanSa`, `elefanGaBoot` or `elefanSaBoot`, for each "start" message, posting "progress"
// after each step of the fit (a cell of the grid, a generation, a temperature step; for a
// bootstrap, a generation or temperature step of a resample, or a resample's fit), then
// "result" or "error" (types:
// elefan-protocol.d.ts; TECHNICAL.md, "Fitting in a Web Worker").
//
// The fit runs a step at a time (ElefanRsaRun, ElefanGaRun, ElefanSaRun, ElefanGaBootRun,
// ElefanSaBootRun), returning to the event loop between steps, so the worker reads a "stop" message during the fit: it then
// posts the result so far, as the fit's `progress` returning false would give. That needs no
// SharedArrayBuffer, so it works on any static host (#59).
//
// It takes the package's module as an argument rather than importing it, so the same code
// serves a browser worker (elefan-worker.js, the `--target web` build) and a Node.js
// worker_threads worker (the tests, the `--target nodejs` build).

/** The step-wise run of each fit, by the `method` of a "start" message. */
const RUNS = {
  rsa: "ElefanRsaRun",
  ga: "ElefanGaRun",
  sa: "ElefanSaRun",
  gaBoot: "ElefanGaBootRun",
  saBoot: "ElefanSaBootRun",
};

/** How long the worker runs steps before it returns to the event loop, in milliseconds. */
const SLICE_MS = 10;

/**
 * Serves fits on `scope` (a worker's global scope, or Node's `parentPort`): every "start"
 * message runs its fit once `ready` resolves; a "stop" message with its `id` stops it after the
 * current step, with the result so far.
 *
 * @param {typeof import("./parrotfish_wasm.js")} api The package's module.
 * @param {{ postMessage(message: unknown): void; addEventListener(type: "message", listener: (event: MessageEvent) => void): void }} scope
 * @param {Promise<unknown>} [ready] Resolves when the WebAssembly module is loaded.
 */
export function serveElefan(api, scope, ready = Promise.resolve()) {
  /** The fits started and not yet ended, by id: whether each was asked to stop. */
  const fits = new Map();
  scope.addEventListener("message", (event) => {
    const message = event.data;
    if (message?.type === "stop") {
      const fit = fits.get(message.id);
      if (fit !== undefined) fit.stopped = true;
      return;
    }
    if (message?.type !== "start") return;
    // Registered at once, so a "stop" sent before the module is ready still counts.
    const fit = { stopped: false };
    fits.set(message.id, fit);
    ready
      .then(
        () => run(api, scope, message, fit),
        (error) => scope.postMessage({ type: "error", id: message.id, error: plainError(error) }),
      )
      .finally(() => fits.delete(message.id));
  });
}

/** `serveElefan`, under the name it had when the worker ran `elefanGa` only. */
export const serveElefanGa = serveElefan;

/** Runs one fit, step by step, and posts its progress and outcome. */
async function run(api, scope, { id, method = "ga", lfq, options }, fit) {
  let data;
  let stepped;
  const loop = eventLoop();
  try {
    const Run = Object.hasOwn(RUNS, method) ? api[RUNS[method]] : undefined;
    if (typeof Run !== "function") {
      throw new TypeError(`unknown method '${method}': the methods are ${Object.keys(RUNS).join(", ")}`);
    }
    data = api.LfqData.fromArrays(lfq);
    stepped = new Run(data, options);
    // Reads the messages already sent, such as a "stop" right after the "start".
    await loop.yield();
    let sliceStart = now();
    while (!fit.stopped && !stepped.done) {
      // What the fit's `progress` gets; undefined after a step that stopped an elefanSa fit.
      const progress = stepped.step();
      if (progress !== undefined) scope.postMessage({ type: "progress", id, progress });
      if (now() - sliceStart >= SLICE_MS) {
        await loop.yield();
        sliceStart = now();
      }
    }
    scope.postMessage({ type: "result", id, result: stepped.finish() });
  } catch (error) {
    scope.postMessage({ type: "error", id, error: plainError(error) });
  } finally {
    loop.close();
    stepped?.free();
    data?.free();
  }
}

/** Milliseconds, for the time slices. */
function now() {
  return globalThis.performance?.now() ?? Date.now();
}

/**
 * Returns to the event loop, so the worker reads its messages: `setImmediate` where there is
 * one (Node.js, whose MessagePort can run many of its own messages before reading another
 * port's), else a MessageChannel, which browsers do not throttle as they do nested
 * `setTimeout`s, else `setTimeout`. The order React's scheduler prefers.
 */
function eventLoop() {
  if (typeof setImmediate === "function") {
    return { yield: () => new Promise((resolve) => setImmediate(resolve)), close() {} };
  }
  if (typeof MessageChannel !== "function") {
    return { yield: () => new Promise((resolve) => setTimeout(resolve, 0)), close() {} };
  }
  const channel = new MessageChannel();
  let resume;
  channel.port1.onmessage = () => resume?.();
  return {
    yield: () =>
      new Promise((resolve) => {
        resume = resolve;
        channel.port2.postMessage(undefined);
      }),
    close: () => {
      channel.port1.close();
      channel.port2.close();
    },
  };
}

/**
 * An error as a plain object: a structured clone of an `Error` keeps its name and message but
 * not a ParrotfishError's `kind`.
 */
function plainError(error) {
  if (error instanceof Error) {
    const plain = { name: error.name, message: error.message };
    if (typeof error.kind === "string") plain.kind = error.kind;
    return plain;
  }
  return { name: "Error", message: String(error) };
}
