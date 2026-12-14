// The app's state, in memory only (DESIGN.md, "Privacy": nothing but the theme is stored). A
// zustand store, which the screens of #22 to #24 extend: Load puts the data read here, and the
// workspace reads it. Assessment numbers are never computed here; they come from the WebAssembly
// package (src/wasm/).

import type { LfqArrays } from "parrotfish-wasm";
import { create } from "zustand";

/** The data in use: the file read, as the package's plain arrays, and how to show it. */
export interface LoadedData {
  /** The file's name, as chosen (or the example's). */
  fileName: string;
  /** The length unit, a label only: never converted (DESIGN.md, decision 8). */
  unit: string;
  /** `LfqData.toArrays()` of the data read: posted to the worker as it is. */
  lfq: LfqArrays;
}

export interface AppState {
  data: LoadedData | null;
  /** Puts new data in use. */
  setData: (data: LoadedData) => void;
  /** Takes the data out of use (Change data). */
  clearData: () => void;
}

export const useAppStore = create<AppState>()((set) => ({
  data: null,
  setData: (data) => set({ data }),
  clearData: () => set({ data: null }),
}));

/** What the app bar says about the data in use: display arithmetic only. */
export interface DataSummary {
  fileName: string;
  nLengths: number;
  nSamples: number;
  firstDate: string;
  lastDate: string;
}

/** The app bar's line about the data: its classes, samples and date range. */
export function summarise(data: LoadedData): DataSummary {
  // Dates are YYYY-MM-DD, so their text sorts as the dates do.
  const dates = [...data.lfq.dates].sort();
  return {
    fileName: data.fileName,
    nLengths: data.lfq.midLengths.length,
    nSamples: data.lfq.dates.length,
    firstDate: dates[0] ?? "",
    lastDate: dates[dates.length - 1] ?? "",
  };
}
