// The app's state, in memory only (DESIGN.md, "Privacy": nothing but the theme is stored). A
// zustand store, which the screens of #22 to #24 extend: Load puts the data read here, and the
// workspace reads it. Assessment numbers are never computed here; they come from the WebAssembly
// package (src/wasm/).

import type { LfqArrays } from "parrotfish-wasm";
import { create } from "zustand";

/**
 * The data in use (TECHNICAL.md, "Web app", "The data in the store"): the file read on the load
 * page (#22), the samples the user left out of it, and how to show it.
 */
export interface LoadedData {
  /** The file's name, as chosen, or the example's (`"alba"`). */
  fileName: string;
  /** Whether it is one of TropFishR's example data sets rather than the user's file. */
  example: boolean;
  /**
   * The SHA-256 of the file's bytes, as 64 lowercase hex digits, for the exports (DESIGN.md,
   * "Exports"); `null` where the browser has no Web Crypto (a page not served over HTTPS).
   */
  sha256: string | null;
  /** The length unit, a label only: never converted (DESIGN.md, decision 8). */
  unit: string;
  /** The file as read: `LfqData.fromCsv(text).toArrays()`. */
  file: LfqArrays;
  /**
   * The samples left out with "Leave out <date>" (DESIGN.md, decision 6), as 0-based column
   * indices of `file`, in increasing order. The exports record them.
   */
  leftOut: number[];
  /**
   * The data in use: `file` without the samples in `leftOut`. What the analysis reads and posts
   * to the worker.
   */
  lfq: LfqArrays;
}

/** A new `LoadedData`: the file in use as read, nothing left out. */
export function loadedData(
  fields: Pick<LoadedData, "fileName" | "file"> & Partial<Omit<LoadedData, "lfq" | "leftOut">>,
): LoadedData {
  return {
    example: false,
    sha256: null,
    unit: "cm",
    ...fields,
    leftOut: [],
    lfq: fields.file,
  };
}

/** The samples of `lfq` whose column is not in `leftOut`: selection only, no arithmetic. */
export function withoutSamples(lfq: LfqArrays, leftOut: readonly number[]): LfqArrays {
  if (leftOut.length === 0) return lfq;
  const [rows, cols] = lfq.catch.shape;
  const keep = Array.from({ length: cols }, (_, j) => j).filter((j) => !leftOut.includes(j));
  const data = new Float64Array(rows * keep.length);
  for (let i = 0; i < rows; i++) {
    keep.forEach((j, k) => {
      data[i * keep.length + k] = lfq.catch.data[i * cols + j] as number;
    });
  }
  return {
    midLengths: lfq.midLengths,
    dates: keep.map((j) => lfq.dates[j] as string),
    catch: { data, shape: [rows, keep.length] },
  };
}

export interface AppState {
  data: LoadedData | null;
  /** Puts new data in use. */
  setData: (data: LoadedData) => void;
  /** Takes the data out of use. */
  clearData: () => void;
  /** Sets the length unit (a label). */
  setUnit: (unit: string) => void;
  /** Leaves a sample of the file out of the data in use, or puts it back. */
  setLeftOut: (sample: number, leftOut: boolean) => void;
}

export const useAppStore = create<AppState>()((set) => ({
  data: null,
  setData: (data) => set({ data }),
  clearData: () => set({ data: null }),
  setUnit: (unit) => set(({ data }) => (data ? { data: { ...data, unit } } : {})),
  setLeftOut: (sample, out) =>
    set(({ data }) => {
      if (!data) return {};
      const others = data.leftOut.filter((j) => j !== sample);
      const leftOut = (out ? [...others, sample] : others).sort((a, b) => a - b);
      return { data: { ...data, leftOut, lfq: withoutSamples(data.file, leftOut) } };
    }),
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

/**
 * The data in use, as the workspace reads it: the one seam between the load page (#22), which
 * puts the data in the store, and the workspace (#23, #24), which only reads it.
 */
export function useLoadedData(): LoadedData | null {
  return useAppStore((state) => state.data);
}
