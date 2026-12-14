// The ELEFAN Web Worker the package ships (elefan-worker.js; TECHNICAL.md, "Fitting in a Web
// Worker"): one per page, started with the first fit. Fits (elefanGa, elefanRsa, elefanSa) run
// there, with progress, Stop (`stopSignal`, which keeps the result so far) and cancel (`signal`,
// which ends the worker and keeps nothing; DESIGN.md, decision 10).

import { ElefanWorker } from "parrotfish-wasm/elefan-client.js";

export type { FitControl } from "parrotfish-wasm/elefan-client.js";

let worker: ElefanWorker | undefined;

/** Starts the worker: Vite bundles elefan-worker.js, its glue and the .wasm file. */
function createWorker(): Worker {
  return new Worker(new URL("parrotfish-wasm/elefan-worker.js", import.meta.url), {
    type: "module",
    name: "elefan",
  });
}

/** The page's ELEFAN worker. One fit runs at a time; a second while one runs rejects. */
export function elefanWorker(): ElefanWorker {
  worker ??= new ElefanWorker(createWorker);
  return worker;
}
