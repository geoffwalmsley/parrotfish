// The WebAssembly package, for a component: null until it is loaded (src/wasm/parrotfish.ts).

import { useEffect, useState } from "react";
import { loadParrotfish, type Parrotfish } from "../wasm/parrotfish";

let loaded: Parrotfish | null = null;

export function useParrotfish(): { pf: Parrotfish | null; error: string | null } {
  const [pf, setPf] = useState<Parrotfish | null>(loaded);
  const [error, setError] = useState<string | null>(null);
  useEffect(() => {
    if (pf) return;
    let live = true;
    loadParrotfish().then(
      (module) => {
        loaded = module;
        if (live) setPf(module);
      },
      (e: unknown) => {
        if (live) setError(e instanceof Error ? e.message : String(e));
      },
    );
    return () => {
      live = false;
    };
  }, [pf]);
  return { pf, error };
}
