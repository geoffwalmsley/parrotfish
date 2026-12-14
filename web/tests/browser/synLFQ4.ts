// TropFishR's synLFQ4 as the load page puts it in the store (src/app/store.ts, `loadedData`),
// read by the package from R's own copy (the ELEFAN_GA example's input; the same file as the
// load page's example, reference/output/restructure/synLFQ4_ma11/input.csv).

import synLFQ4Csv from "../../../reference/output/elefan_ga/elefan_ga_example/input.csv?raw";
import { type LoadedData, loadedData } from "../../src/app/store";
import { loadParrotfish } from "../../src/wasm/parrotfish";

export async function synLFQ4(): Promise<LoadedData> {
  const pf = await loadParrotfish();
  using lfq = pf.LfqData.fromCsv(synLFQ4Csv);
  return loadedData({ fileName: "synLFQ4.csv", file: lfq.toArrays() });
}
