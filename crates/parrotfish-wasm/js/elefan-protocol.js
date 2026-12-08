// The worker side of the ELEFAN Web Worker: runs one of the three fits, `elefanRsa`,
// `elefanGa` or `elefanSa`, for each "start" message, posting "progress" after each step of the
// fit (a cell of the grid, a generation, a temperature step), then "result" or "error" (types:
// elefan-protocol.d.ts; TECHNICAL.md, "Fitting in a Web Worker").
//
// It takes the package's module as an argument rather than importing it, so the same code
// serves a browser worker (elefan-worker.js, the `--target web` build) and a Node.js
// worker_threads worker (the tests, the `--target nodejs` build).

/** The fits a worker runs, by the `method` of a "start" message. */
const FITS = { rsa: "elefanRsa", ga: "elefanGa", sa: "elefanSa" };

/**
 * Serves fits on `scope` (a worker's global scope, or Node's `parentPort`): every "start"
 * message runs its fit once `ready` resolves.
 *
 * @param {typeof import("./parrotfish_wasm.js")} api The package's module.
 * @param {{ postMessage(message: unknown): void; addEventListener(type: "message", listener: (event: MessageEvent) => void): void }} scope
 * @param {Promise<unknown>} [ready] Resolves when the WebAssembly module is loaded.
 */
export function serveElefan(api, scope, ready = Promise.resolve()) {
  scope.addEventListener("message", (event) => {
    const message = event.data;
    if (message?.type !== "start") return;
    ready.then(
      () => run(api, scope, message),
      (error) => scope.postMessage({ type: "error", id: message.id, error: plainError(error) }),
    );
  });
}

/** `serveElefan`, under the name it had when the worker ran `elefanGa` only. */
export const serveElefanGa = serveElefan;

/** Runs one fit and posts its progress and outcome. */
function run(api, scope, { id, method = "ga", lfq, options, stop }) {
  let data;
  try {
    const fit = Object.hasOwn(FITS, method) ? api[FITS[method]] : undefined;
    if (typeof fit !== "function") {
      throw new TypeError(`unknown method '${method}': the methods are rsa, ga and sa`);
    }
    data = api.LfqData.fromArrays(lfq);
    const result = fit(data, {
      ...options,
      progress: (progress) => {
        scope.postMessage({ type: "progress", id, progress });
        // Stop early (false) once the main thread sets the shared flag.
        return stop === undefined || Atomics.load(stop, 0) === 0;
      },
    });
    scope.postMessage({ type: "result", id, result });
  } catch (error) {
    scope.postMessage({ type: "error", id, error: plainError(error) });
  } finally {
    data?.free();
  }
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
