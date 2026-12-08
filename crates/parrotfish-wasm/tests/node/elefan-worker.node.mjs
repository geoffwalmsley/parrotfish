// The ELEFAN_GA worker for Node.js's worker_threads, as the tests run it: elefan-protocol.js
// serving the `--target nodejs` build (the browser's entry point is js/elefan-worker.js).

import { parentPort } from "node:worker_threads";

import { serveElefanGa } from "../../js/elefan-protocol.js";
import { pf } from "./reference.mjs";

serveElefanGa(pf, parentPort);
