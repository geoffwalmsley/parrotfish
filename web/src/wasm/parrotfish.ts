// The WebAssembly package (crates/parrotfish-wasm, `wasm-pack build --target web`), loaded once
// on the main thread. Every assessment number the app shows comes from it (DESIGN.md, Principle
// 1). Fits run in the worker instead (./elefanWorker.ts), so the page never freezes.

import init, * as parrotfish from "parrotfish-wasm";

export type Parrotfish = typeof parrotfish;

let ready: Promise<Parrotfish> | undefined;

/**
 * The package, once its module is compiled and instantiated. The .wasm file comes from this
 * origin, next to the page's scripts (the Content-Security-Policy allows nothing else).
 */
export function loadParrotfish(): Promise<Parrotfish> {
  ready ??= init().then(
    () => parrotfish,
    (error: unknown) => {
      ready = undefined; // let a later call try again
      throw error;
    },
  );
  return ready;
}
