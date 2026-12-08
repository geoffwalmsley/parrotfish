// The worker side of the ELEFAN_GA Web Worker: runs `elefanGa` for each "start" message,
// posting "progress" once per generation, then "result" or "error" (types:
// elefan-protocol.d.ts; TECHNICAL.md, "Fitting in a Web Worker").
//
// It takes the package's module as an argument rather than importing it, so the same code
// serves a browser worker (elefan-worker.js, the `--target web` build) and a Node.js
// worker_threads worker (the tests, the `--target nodejs` build).

/**
 * Serves fits on `scope` (a worker's global scope, or Node's `parentPort`): every "start"
 * message runs `api.elefanGa` once `ready` resolves.
 *
 * @param {typeof import("./parrotfish_wasm.js")} api The package's module.
 * @param {{ postMessage(message: unknown): void; addEventListener(type: "message", listener: (event: MessageEvent) => void): void }} scope
 * @param {Promise<unknown>} [ready] Resolves when the WebAssembly module is loaded.
 */
export function serveElefanGa(api, scope, ready = Promise.resolve()) {
  scope.addEventListener("message", (event) => {
    const message = event.data;
    if (message?.type !== "start") return;
    ready.then(
      () => run(api, scope, message),
      (error) => scope.postMessage({ type: "error", id: message.id, error: plainError(error) }),
    );
  });
}

/** Runs one fit and posts its progress and outcome. */
function run(api, scope, { id, lfq, options, stop }) {
  let data;
  try {
    data = api.LfqData.fromArrays(lfq);
    const result = api.elefanGa(data, {
      ...options,
      progress: (generation) => {
        scope.postMessage({ type: "progress", id, generation });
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
