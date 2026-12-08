// The ELEFAN Web Worker's entry point, for the `--target web` build: load it as a module
// worker, next to parrotfish_wasm.js in the package,
//
//   new Worker(new URL("parrotfish-wasm/elefan-worker.js", import.meta.url), { type: "module" })
//
// and drive it with ElefanWorker, or ElefanGaWorker (elefan-client.js). TECHNICAL.md, "Fitting
// in a Web Worker".

import init, * as parrotfish from "./parrotfish_wasm.js";
import { serveElefan } from "./elefan-protocol.js";

serveElefan(parrotfish, self, init());
