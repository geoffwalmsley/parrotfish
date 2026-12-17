// A cell chosen on ELEFAN's score surface (#129), in Node.js: which cells can be drawn (scored,
// and a `K` the app draws curves for), the chosen cell of the run shown (null for the best cell,
// another run's cell or one not scored), the cell's parameters as `ELEFAN` scored them (the
// grid's `Linf` and `K`, its `t_anchor` from `tAnchorMat`, the run's `C` and `ts`), and the
// store: a choice belongs to its run, and goes with it.

import type { RsaFit } from "parrotfish-wasm";
import { beforeEach, describe, expect, test } from "vitest";
import { MIN_DRAWN_K } from "../src/app/analysis";
import {
  cellDrawable,
  cellPar,
  chosenCellOf,
  type GaRun,
  type NewRun,
  type RsaRun,
  useFitStore,
} from "../src/app/fit";

/** Three values of K by two of Linf; the best is K 0.5 (row 1), Linf 12 (column 1). */
const FIT = {
  Linf: 12,
  // R's K of the fit: the best row's name, rounded to two decimals.
  K: 0.52,
  tAnchor: 0.37,
  C: 0.4,
  ts: 0.6,
  RnMax: 0.649,
  scoreMat: { data: Float64Array.from([0.1, 0.2, 0.3, 0.649, 0.25, Number.NaN]), shape: [3, 2] },
  tAnchorMat: {
    data: Float64Array.from([0.01, 0.02, 0.03, 0.37, 0.05, Number.NaN]),
    shape: [3, 2],
  },
  linfs: Float64Array.from([11.5, 12]),
  ks: Float64Array.from([0.1, 0.5234, 2]),
  best: [1, 1],
} as unknown as RsaFit;

const RUN = { method: "ELEFAN", id: 1, fit: FIT } as unknown as RsaRun;
const NEW_RUN = { method: "ELEFAN", fit: FIT, stoppedAt: null, kept: false } as unknown as NewRun;

describe("the cells whose curves can be drawn", () => {
  test("a cell scored can; one a stopped run did not score cannot", () => {
    expect(cellDrawable(FIT, 0, 0)).toBe(true);
    expect(cellDrawable(FIT, 2, 0)).toBe(true);
    expect(cellDrawable(FIT, 2, 1)).toBe(false);
  });

  test("a cell outside the grid cannot", () => {
    expect(cellDrawable(FIT, 3, 0)).toBe(false);
    expect(cellDrawable(FIT, 0, 2)).toBe(false);
    expect(cellDrawable(FIT, -1, 0)).toBe(false);
  });

  test("a K below the smallest the app draws cannot, as for the curves entered", () => {
    const tiny = { ...FIT, ks: Float64Array.from([MIN_DRAWN_K / 2, MIN_DRAWN_K, 2]) };
    expect(cellDrawable(tiny, 0, 0)).toBe(false);
    expect(cellDrawable(tiny, 1, 0)).toBe(true);
  });
});

describe("the chosen cell of the run shown", () => {
  test("the cell chosen in this run", () => {
    expect(chosenCellOf(RUN, { run: 1, at: [0, 1] })).toEqual([0, 1]);
  });

  test("null, the best cell: nothing chosen, the best cell itself, another run's cell", () => {
    expect(chosenCellOf(RUN, null)).toBeNull();
    expect(chosenCellOf(RUN, { run: 1, at: [1, 1] })).toBeNull();
    expect(chosenCellOf(RUN, { run: 2, at: [0, 1] })).toBeNull();
    expect(chosenCellOf(null, { run: 1, at: [0, 1] })).toBeNull();
  });

  test("null for a cell that cannot be drawn, and for a run that has no surface", () => {
    expect(chosenCellOf(RUN, { run: 1, at: [2, 1] })).toBeNull();
    expect(chosenCellOf(RUN, { run: 1, at: [9, 9] })).toBeNull();
    const ga = { method: "ELEFAN_GA", id: 1 } as unknown as GaRun;
    expect(chosenCellOf(ga, { run: 1, at: [0, 1] })).toBeNull();
  });
});

test("a cell's parameters: the grid's Linf and K, its t_anchor, the run's C and ts", () => {
  expect(cellPar(RUN, [0, 1])).toEqual({ Linf: 12, K: 0.1, tAnchor: 0.02, C: 0.4, ts: 0.6 });
  expect(cellPar(RUN, [2, 0])).toEqual({ Linf: 11.5, K: 2, tAnchor: 0.05, C: 0.4, ts: 0.6 });
  // The best cell's own: the grid's K as it was scored, not the fit's rounded name.
  expect(cellPar(RUN, [1, 1])).toEqual({ Linf: 12, K: 0.5234, tAnchor: 0.37, C: 0.4, ts: 0.6 });
});

describe("the store", () => {
  beforeEach(() => useFitStore.getState().reset());
  const store = () => useFitStore.getState();

  test("a cell is chosen for a run, and one click goes back to its best cell", () => {
    const run = store().addRun(NEW_RUN);
    expect(store().cell).toBeNull();
    store().chooseCell(run.id, [0, 1]);
    expect(store().cell).toEqual({ run: 1, at: [0, 1] });
    store().chooseCell(run.id, [2, 0]);
    expect(store().cell).toEqual({ run: 1, at: [2, 0] });
    store().chooseCell(run.id, null);
    expect(store().cell).toBeNull();
  });

  test("the choice is a view: the run and its estimates are as they were", () => {
    const run = store().addRun(NEW_RUN);
    store().chooseCell(run.id, [0, 1]);
    expect(store().runs).toEqual([run]);
    expect(store().runs[0]?.fit).toBe(FIT);
    expect(store().current).toBe(1);
  });

  test("the choice stays its run's while another run is shown", () => {
    const first = store().addRun(NEW_RUN);
    store().chooseCell(first.id, [0, 1]);
    store().keep(first.id);
    const second = store().addRun(NEW_RUN);
    // A new run starts on its best cell.
    expect(store().cell).toBeNull();
    store().chooseCell(first.id, [0, 1]);
    expect(chosenCellOf(second, store().cell)).toBeNull();
    store().select(first.id);
    expect(chosenCellOf(first, store().cell)).toEqual([0, 1]);
  });

  test("a discarded run takes its choice with it: its number is used again", () => {
    const stopped = store().addRun({ ...NEW_RUN, stoppedAt: 3 } as NewRun);
    store().chooseCell(stopped.id, [0, 1]);
    store().discard(stopped.id);
    expect(store().cell).toBeNull();
    expect(store().addRun(NEW_RUN).id).toBe(1);
    expect(store().cell).toBeNull();
  });

  test("other data forgets the choice with the runs", () => {
    const run = store().addRun(NEW_RUN);
    store().chooseCell(run.id, [0, 1]);
    store().clearRuns(null);
    expect(store().cell).toBeNull();
  });
});
