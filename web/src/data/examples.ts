// The example data sets on the load page (board docs/design/load.html): TropFishR's `alba`,
// `synLFQ4` and `synLFQ7` (GPL-3, like parrotfish), as the pinned TropFishR's `data()` gives them.
// The CSV files are the reference image's own writing of them (reference/run_r_reference.sh:
// `write_wide` of `data(alba)` and so on: the `input.csv` of its lfqRestructure cases), bundled
// into the page so opening one makes no request. The commit is reference/TROPFISHR_COMMIT.

import alba from "../../../reference/output/restructure/alba_ma5/input.csv?raw";
import synLFQ4 from "../../../reference/output/restructure/synLFQ4_ma11/input.csv?raw";
import synLFQ7 from "../../../reference/output/restructure/synLFQ7_ma11/input.csv?raw";

export interface Example {
  /** TropFishR's name of the data set. */
  name: string;
  /** What it is, in a few words; `italic` is printed in italics (a species name). */
  description: string;
  italic?: string;
  source?: string;
  /** Its size, as the package reads it (checked by web/tests/examples.test.ts). */
  nLengths: number;
  nSamples: number;
  /** The years it spans, as printed. */
  years: string;
  /** The CSV text. */
  csv: string;
  /** Where the CSV is in parrotfish's repository (the Python call reads it from there). */
  path: string;
}

export const EXAMPLES: readonly Example[] = [
  {
    name: "alba",
    description: "The clam",
    italic: "Abra alba",
    source: "(Brey et al. 1988)",
    nLengths: 14,
    nSamples: 7,
    years: "1976–77",
    csv: alba,
    path: "reference/output/restructure/alba_ma5/input.csv",
  },
  {
    name: "synLFQ4",
    description: "Synthetic, seasonal growth (Linf 80, K 0.5)",
    nLengths: 72,
    nSamples: 25,
    years: "2006–08",
    csv: synLFQ4,
    path: "reference/output/restructure/synLFQ4_ma11/input.csv",
  },
  {
    name: "synLFQ7",
    description: "Synthetic, seasonal growth (Linf 123, K 0.2)",
    nLengths: 64,
    nSamples: 8,
    years: "2016",
    csv: synLFQ7,
    path: "reference/output/restructure/synLFQ7_ma11/input.csv",
  },
];
