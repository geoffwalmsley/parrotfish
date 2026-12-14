// The samples' dates as decimal years, from the WebAssembly package (`LfqData.yearDecimals()`,
// R's `date2yeardec`), for the load page's counts plot. The workspace has them from its analysis
// (src/app/analysis.ts).

import type { LfqArrays } from "parrotfish-wasm";
import { useEffect, useState } from "react";
import { loadParrotfish } from "../wasm/parrotfish";

/** The dates of `lfq` as decimal years, or null until the package has them. */
export function useYearDecimals(lfq: LfqArrays): Float64Array | null {
  const [years, setYears] = useState<{ of: LfqArrays; years: Float64Array } | null>(null);
  useEffect(() => {
    let live = true;
    loadParrotfish()
      .then((pf) => {
        using data = pf.LfqData.fromArrays(lfq);
        const y = data.yearDecimals();
        if (live) setYears({ of: lfq, years: y });
      })
      .catch(() => {
        // Data the package rejects (no sample left in use) has no plot; the page says why.
      });
    return () => {
      live = false;
    };
  }, [lfq]);
  return years && years.of === lfq ? years.years : null;
}
