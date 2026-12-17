// A cell of ELEFAN's score surface chosen to draw its curves (#129), in Chrome, on R's own run
// of the vignette's surface on alba (reference/output/elefan/elefan_vignette_cross: MA 7, 30 by
// 30 cells, curves through a bin). A click on a cell, or its score in the table by keyboard,
// draws the cell's curves on "Data and curves": `lfqFitCurves` from the package at the cell's
// `Linf`, `K` and `t_anchor` (`tAnchorMat`), whose `Rn` is the cell's `score_mat` in R's run
// (R rounds `score_mat` to 3 decimals; `lfqFitCurves`' `ESP` is the cell's, bit for bit). The
// estimates stay the fit's; one click goes back to the best cell; a K of a K-scan is chosen the
// same way; and axe in light and dark.

import axe from "axe-core";
import type { Matrix } from "parrotfish-wasm";
import { act } from "react";
import { beforeEach, describe, expect, test } from "vitest";
import { page, userEvent } from "vitest/browser";
import albaCsv from "../../reference/output/elefan/elefan_vignette_cross/input.csv?raw";
import resultCsv from "../../reference/output/elefan/elefan_vignette_cross/result.csv?raw";
import scoreMatCsv from "../../reference/output/elefan/elefan_vignette_cross/score_mat.csv?raw";
import { App } from "../src/App";
import { lfqOf } from "../src/app/analysis";
import { cellPar, currentRun, type RsaRun, useFitStore } from "../src/app/fit";
import { cancelFit } from "../src/app/fitRunner";
import { fixed } from "../src/app/format";
import { navigate } from "../src/app/routes";
import { type LoadedData, loadedData, useAppStore } from "../src/app/store";
import { useWorkspaceStore } from "../src/app/workspace";
import { CELLS_TRACE } from "../src/plot/surfaceFigure";
import { chooseTheme } from "../src/theme/theme";
import { loadParrotfish } from "../src/wasm/parrotfish";
import "../src/index.css";
import { render } from "./browser/render";

/** R's `score_mat.csv`: `K,<colnames>`, then a row per `K` with its name first. */
const R_SCORES = scoreMatCsv
  .trim()
  .split("\n")
  .slice(1)
  .map((row) => row.split(",").slice(1).map(Number));
const R_RESULT = new Map(
  resultCsv
    .trim()
    .split("\n")
    .slice(1)
    .map((line) => line.split(",") as [string, string])
    .map(([k, v]) => [k, Number(v)]),
);
const rScore = (i: number, j: number) => R_SCORES[i]?.[j] as number;

const pf = await loadParrotfish();
const ALBA: LoadedData = await (async () => {
  using lfq = pf.LfqData.fromCsv(albaCsv);
  return loadedData({ fileName: "alba", file: lfq.toArrays(), example: true });
})();

async function until<T>(get: () => T | undefined | null | false, ms = 10000): Promise<T> {
  const end = performance.now() + ms;
  for (;;) {
    const value = get();
    if (value) return value;
    if (performance.now() > end) throw new Error("timed out");
    await act(async () => new Promise((resolve) => setTimeout(resolve, 20)));
  }
}

const text = () => document.body.textContent ?? "";
const box = (name: RegExp | string) => page.getByRole("textbox", { name });
const select = (name: RegExp | string) => page.getByRole("combobox", { name });
const button = (name: string) => page.getByRole("button", { name, exact: true });
const lastRun = () => currentRun(useFitStore.getState()) as RsaRun | null;
const chosen = () => useFitStore.getState().cell?.at ?? null;
const cell = (m: Matrix, i: number, j: number) => m.data[i * m.shape[1] + j] as number;
const plotLabel = () =>
  document.querySelector(".js-plotly-plot")?.closest("[aria-label]")?.getAttribute("aria-label") ??
  "";
/** The table's button of a cell's score. */
const score = (i: number, j: number) =>
  document.querySelector<HTMLButtonElement>(`button[data-cell="${i},${j}"]`);
const focusedCell = () => (document.activeElement as HTMLElement | null)?.dataset.cell;
/** The rail's `Rn` readout of the chosen cell. */
const railRn = () =>
  [...document.querySelectorAll("output")]
    .find((o) => /score of the (cell|K) you chose/.test(o.textContent ?? ""))
    ?.querySelector("b")?.textContent;

async function open() {
  useAppStore.getState().setData(ALBA);
  useWorkspaceStore.getState().set({ ma: "7" });
  navigate("workspace");
  await new Promise((resolve) => setTimeout(resolve, 0)); // hashchange
  await render(<App />);
  await until(() => document.querySelector(".js-plotly-plot"));
  await userEvent.click(page.getByRole("button", { name: /Set up the fit/ }));
  await userEvent.selectOptions(select("Method"), "ELEFAN");
}

/** The vignette's surface: Linf 7 to 20 and K 0.1 to 4 in 30 steps each, through a bin. */
async function runVignette(): Promise<RsaRun> {
  await userEvent.fill(box("Linf_range from"), "7");
  await userEvent.fill(box("Linf_range to"), "20");
  await userEvent.fill(box("Linf_range steps"), "30");
  await userEvent.fill(box("K_range to"), "4");
  await userEvent.fill(box("K_range steps"), "30");
  await userEvent.selectOptions(select(/^method/), "cross");
  await userEvent.selectOptions(select(/^cross\.date/), "1976-09-19");
  await userEvent.selectOptions(select(/^cross\.midLength/), "5.5");
  await until(() => text().includes("900 cells."));
  await userEvent.click(page.getByRole("button", { name: /^(Run ELEFAN|Run again)$/ }));
  const run = await until(() => lastRun());
  await until(() => text().includes("900 of 900 cells scored"));
  await until(() => document.querySelector(".js-plotly-plot .heatmaplayer image"));
  return run;
}

/** The plot Plotly drew, with its traces and its own axes. */
const plotEl = () =>
  document.querySelector(".js-plotly-plot") as HTMLElement & {
    data: { type: string }[];
    _hoverdata?: { curveNumber: number; pointNumber: number | number[] }[];
    // biome-ignore lint/suspicious/noExplicitAny: Plotly's own axes, read for the point's pixels
    _fullLayout: any;
    on: (event: string, handler: (data: Record<string, unknown>) => void) => void;
  };

/**
 * Waits until Plotly has drawn the choice in the store: the cells' trace, the best cell's marks
 * and, when a cell is chosen, its ◇ (two traces on the surface, one on the K-scan).
 */
async function drawn() {
  await until(() => {
    const gd = plotEl();
    if (!gd?.data) return false;
    const kscan = gd.data[0]?.type === "scatter";
    const traces = (kscan ? 2 : 3) + (chosen() ? (kscan ? 1 : 2) : 0);
    return gd.data.length === traces;
  });
}

/** Where Plotly drew the data point (x, y) on its drag layer, in the layer's pixels. */
function pixels(x: number, y: number) {
  const { xaxis, yaxis } = plotEl()._fullLayout;
  return { x: xaxis.d2p(x), y: yaxis.d2p(y) };
}

/** Whether Plotly's hover is on the cell `[row, column]` (on a K-scan, the point `row`). */
function hovering([i, j]: readonly [number, number]): boolean {
  const point = plotEl()._hoverdata?.[0];
  if (point?.curveNumber !== CELLS_TRACE) return false;
  const at = point.pointNumber;
  return Array.isArray(at) ? at[0] === i && at[1] === j : at === i;
}

/**
 * A click on the data point (x, y), the cell `at`, as a user's: once the plot shows the choice
 * made before it, the pointer moves to the point, and clicks once Plotly's hover is on it.
 * (Plotly's click sends its last hover's point, and its hover runs at most every 50 ms: a click
 * sent at once could name the cell clicked before.)
 */
async function clickAt(x: number, y: number, at: readonly [number, number]) {
  await drawn();
  const drag = plotEl().querySelector(".nsewdrag") as SVGRectElement;
  await userEvent.hover(drag, { position: pixels(x, y) });
  await until(() => hovering(at));
  await userEvent.click(drag, { position: pixels(x, y) });
}

/** A click on the surface's cell in row `i` (a `K`) and column `j` (a `Linf`). */
const clickCell = (run: RsaRun, i: number, j: number) =>
  clickAt(run.fit.linfs[j] as number, run.fit.ks[i] as number, [i, j]);

/** The package's `lfqFitCurves` at a cell's parameters, as the app draws its curves. */
function curvesAt(run: RsaRun, i: number, j: number) {
  return pf.lfqFitCurves(lfqOf(pf, ALBA), cellPar(run, [i, j]), {
    ma: run.options.ma,
    addlSqrt: run.options.addlSqrt,
  });
}

/** What the surface says of a chosen cell: its parameters by the number rules, R's score. */
function chose(run: RsaRun, i: number, j: number, r = rScore(i, j)): string {
  const par = cellPar(run, [i, j]);
  return `You chose Linf ${fixed(par.Linf, 2)} · K ${fixed(par.K, 3)} · t_anchor ${fixed(par.tAnchor, 3)} · Rn ${fixed(r, 3)}.`;
}

beforeEach(() => {
  cancelFit();
  useFitStore.getState().reset();
  useWorkspaceStore.getState().reset();
  useAppStore.getState().clearData();
});

test("every cell's Rn from lfqFitCurves is its score_mat in R's run", async () => {
  await open();
  const run = await runVignette();
  expect(run.fit.scoreMat.shape).toEqual([30, 30]);
  expect(run.fit.RnMax).toBe(R_RESULT.get("Rn_max"));
  for (let i = 0; i < 30; i++) {
    for (let j = 0; j < 30; j++) {
      const curves = curvesAt(run, i, j);
      // The cell's own curves: the explained sum of peaks ELEFAN found in it, bit for bit.
      expect(curves.ESP, `ESP[${i + 1}, ${j + 1}]`).toBe(cell(run.fit.espMat, i, j));
      // R's score_mat is round(10^(ESP / ASP) / 10, 3): fESP is that number before rounding.
      expect(Math.abs(curves.fESP - rScore(i, j)), `Rn[${i + 1}, ${j + 1}]`).toBeLessThanOrEqual(
        5e-4 + 1e-12,
      );
    }
  }
});

test("a click on a cell draws its curves with its Rn; the estimates stay the fit's; one click goes back", async () => {
  await open();
  const run = await runVignette();
  const [bi, bj] = run.fit.best;
  expect(text()).toContain("Click a cell to draw its curves.");
  expect(text()).toContain("With the keyboard, choose its score in the table.");
  expect(text()).not.toContain("You chose");
  expect(document.body.textContent).not.toContain("Back to the best cell");

  // K 0.460 by Linf 16.41: row 13 and column 22 of R's score_mat.
  await clickCell(run, 12, 21);
  await until(() => chosen());
  expect(chosen()).toEqual([12, 21]);
  const curves = curvesAt(run, 12, 21);
  expect(fixed(curves.fESP, 3)).toBe(fixed(rScore(12, 21), 3));
  expect(rScore(12, 21)).toBe(0.147);
  await until(() => text().includes(chose(run, 12, 21)));
  expect(text()).toContain("You chose Linf 16.41 · K 0.460 · t_anchor 0.830 · Rn 0.147.");
  expect(text()).toContain("“Data and curves” draws its curves; the estimates stay the best");
  expect(plotLabel()).toContain(
    "Chosen, and drawn on Data and curves: Linf 16.41, K 0.460, t_anchor 0.830, Rn 0.147.",
  );
  // Its mark on the surface: two more traces, at the cell.
  const gd = document.querySelector(".js-plotly-plot") as HTMLElement & {
    data: { x: number[]; y: number[] }[];
  };
  await until(() => gd.data.length === 5);
  expect(gd.data[4]?.x).toEqual([run.fit.linfs[21]]);
  expect(gd.data[4]?.y).toEqual([run.fit.ks[12]]);

  // Section 3 says which cell, with its Rn from the package.
  expect(useWorkspaceStore.getState().curveSource).toBe("fitted");
  expect(text()).toContain(
    "They are those of a cell you chose on its score surface: Linf 16.41, K 0.460, t_anchor 0.830.",
  );
  expect(text()).toContain("The estimates in the right-hand column stay the best cell's.");
  expect(railRn()).toBe("0.147");

  // The estimates, the run and the R call are the fit's, as they were.
  const estimates = document.querySelector("table caption")?.closest("table");
  expect(estimates?.textContent).toContain("9.69cm");
  expect(estimates?.textContent).toContain("2.400");
  expect(estimates?.textContent).toContain("0.649");
  expect(lastRun()).toBe(run);
  expect(run.fit.Linf).toBe(R_RESULT.get("Linf"));
  expect(run.fit.K).toBe(R_RESULT.get("K"));
  expect(text()).toContain("  cross.midLength = 5.5)");
  expect(text()).toContain("#1 · ELEFANRn 0.649 · Linf 9.69 · K 2.400");

  // "Data and curves": the cell's curves, said in the legend and to screen readers.
  await userEvent.click(button("Data and curves"));
  await until(() => document.querySelector("h1")?.textContent === "Restructured data");
  await until(() =>
    text().includes("Fitted, a cell you chose: Linf 16.41, K 0.460, t_anchor 0.830; Rn 0.147"),
  );
  await until(() =>
    plotLabel().includes("Growth curves Fitted, a cell you chose: Linf 16.41, K 0.460"),
  );

  // One click goes back to the best cell, from either view.
  await userEvent.click(button("Back to the best cell").first());
  await until(() => text().includes("Fitted, the best cell: Linf 9.69, K 2.400, t_anchor 0.370"));
  expect(chosen()).toBeNull();
  expect(text()).not.toContain("Back to the best cell");
  expect(text()).toContain("MA 7, the best cell. Its estimates are in the right-hand column.");

  // A click on the best cell goes back too; None in section 3 lets a chosen cell go.
  await userEvent.click(button("Surface"));
  await until(() => document.querySelector(".js-plotly-plot .heatmaplayer image"));
  await clickCell(run, 3, 4);
  await until(() => chosen());
  expect(chosen()).toEqual([3, 4]);
  await until(() => text().includes(chose(run, 3, 4)));
  await clickCell(run, bi, bj);
  await until(() => chosen() === null);
  await clickCell(run, 20, 2);
  await until(() => chosen());
  await userEvent.click(button("None"));
  await until(() => chosen() === null);
  expect(text()).not.toContain("You chose");
  // Choosing a cell draws the Fitted curves again.
  await clickCell(run, 20, 2);
  await until(() => chosen());
  expect(useWorkspaceStore.getState().curveSource).toBe("fitted");
  await until(() => text().includes(chose(run, 20, 2)));
});

test("a double click on a cell chooses it, and the surface keeps its axes", async () => {
  await open();
  const run = await runVignette();
  const gd = plotEl();
  const ranges = () => JSON.stringify([gd._fullLayout.xaxis.range, gd._fullLayout.yaxis.range]);
  const before = ranges();
  const relayouts: Record<string, unknown>[] = [];
  gd.on("plotly_relayout", (data) => relayouts.push(data));
  // Plotly's double click zooms out to the axes' autorange; the surface's axes are fixed, as the
  // data's are, so it keeps the cells' edges, and the cell is chosen.
  const linf = run.fit.linfs[2] as number;
  const k = run.fit.ks[20] as number;
  const drag = gd.querySelector(".nsewdrag") as SVGRectElement;
  await userEvent.hover(drag, { position: pixels(linf, k) });
  await until(() => hovering([20, 2]));
  await userEvent.dblClick(drag, { position: pixels(linf, k) });
  await until(() => chosen());
  expect(chosen()).toEqual([20, 2]);
  await drawn();
  expect(relayouts.filter((r) => Object.keys(r).some((key) => /range/.test(key)))).toEqual([]);
  expect(ranges()).toBe(before);
  expect(gd._fullLayout.xaxis.fixedrange).toBe(true);
  expect(gd._fullLayout.yaxis.fixedrange).toBe(true);
});

test("by keyboard: the arrow keys move between the table's scores, Enter chooses one", async () => {
  await open();
  const run = await runVignette();
  const [bi, bj] = run.fit.best;
  await userEvent.click(button("Table"));
  await until(() => document.getElementById("surface-table-title"));
  expect(text()).toContain(
    "Choose a score to draw its curves: the arrow keys move between the scores, Enter chooses one.",
  );
  const buttons = () => [...document.querySelectorAll<HTMLButtonElement>("button[data-cell]")];
  expect(buttons()).toHaveLength(900);
  const pressed = () => buttons().filter((b) => b.getAttribute("aria-pressed") === "true");
  const stops = () => buttons().filter((b) => b.tabIndex === 0);
  // One score is pressed, the one drawn (the best), and one takes the Tab key, the same.
  expect(pressed().map((b) => b.dataset.cell)).toEqual([`${bi},${bj}`]);
  expect(stops().map((b) => b.dataset.cell)).toEqual([`${bi},${bj}`]);
  expect(score(bi, bj)?.getAttribute("aria-label")).toBe(
    "Rn 0.649 at Linf 9.69 cm, K 2.405, the best: draw its curves",
  );
  expect(score(bi, bj)?.textContent).toBe("0.649");

  score(bi, bj)?.focus();
  await userEvent.keyboard("{ArrowRight}{ArrowRight}{ArrowDown}");
  expect(focusedCell()).toBe(`${bi + 1},${bj + 2}`);
  await until(() => stops().length === 1 && stops()[0]?.dataset.cell === `${bi + 1},${bj + 2}`);
  expect(chosen()).toBeNull();
  await userEvent.keyboard("{Enter}");
  await until(() => chosen());
  expect(chosen()).toEqual([bi + 1, bj + 2]);
  expect(fixed(curvesAt(run, bi + 1, bj + 2).fESP, 3)).toBe(fixed(rScore(bi + 1, bj + 2), 3));
  await until(() => text().includes(chose(run, bi + 1, bj + 2)));
  await until(() => railRn() === fixed(rScore(bi + 1, bj + 2), 3));
  // The score chosen is the one pressed, and still has the focus.
  expect(pressed().map((b) => b.dataset.cell)).toEqual([`${bi + 1},${bj + 2}`]);
  expect(focusedCell()).toBe(`${bi + 1},${bj + 2}`);
  expect(score(bi + 1, bj + 2)?.getAttribute("aria-label")).toBe(
    `Rn ${fixed(rScore(bi + 1, bj + 2), 3)} at Linf ${fixed(run.fit.linfs[bj + 2] as number, 2)} cm, K ${fixed(run.fit.ks[bi + 1] as number, 3)}: draw its curves`,
  );
  // The estimates are the fit's.
  expect(document.querySelector("table caption")?.closest("table")?.textContent).toContain("0.649");

  // Home and End: the row's first and last score; the keys stop at the table's edges.
  await userEvent.keyboard("{Home}");
  expect(focusedCell()).toBe(`${bi + 1},0`);
  await userEvent.keyboard("{ArrowLeft}");
  expect(focusedCell()).toBe(`${bi + 1},0`);
  await userEvent.keyboard("{End}");
  expect(focusedCell()).toBe(`${bi + 1},29`);
  await userEvent.keyboard("{ArrowRight}{ArrowUp}");
  expect(focusedCell()).toBe(`${bi},29`);

  // The best cell's score, by Space: back to the best cell.
  score(bi, bj)?.focus();
  await userEvent.keyboard(" ");
  await until(() => chosen() === null);
  expect(pressed().map((b) => b.dataset.cell)).toEqual([`${bi},${bj}`]);
  expect(text()).not.toContain("You chose");
});

test("a K-scan: a click on a point of the line draws that K's curves", async () => {
  await open();
  await userEvent.click(button("K-scan"));
  await userEvent.fill(box(/^Linf_fix/), "10");
  await userEvent.fill(box("K_range to"), "2");
  await userEvent.fill(box("K_range steps"), "50");
  await until(() => text().includes("50 values of K."));
  await userEvent.click(page.getByRole("button", { name: /^(Run ELEFAN|Run again)$/ }));
  const run = await until(() => lastRun());
  await until(() => text().includes("50 of 50 values of K scored"));
  await until(() => document.querySelector(".js-plotly-plot .scatterlayer .trace"));
  expect(text()).toContain("Click a point to draw its curves.");

  const k = run.fit.ks[30] as number;
  const rn = cell(run.fit.scoreMat, 30, 0);
  await clickAt(k, rn, [30, 0]);
  await until(() => chosen());
  expect(chosen()).toEqual([30, 0]);
  const curves = curvesAt(run, 30, 0);
  expect(curves.ESP).toBe(cell(run.fit.espMat, 30, 0));
  expect(fixed(curves.fESP, 3)).toBe(fixed(rn, 3));
  const tAnchor = fixed(cell(run.fit.tAnchorMat, 30, 0), 3);
  await until(() =>
    text().includes(`You chose K ${fixed(k, 3)} · t_anchor ${tAnchor} · Rn ${fixed(rn, 3)}.`),
  );
  expect(text()).toContain("the estimates stay the best K's.");
  expect(text()).toContain(
    `They are those of a K you chose on its K-scan: Linf 10.00, K ${fixed(k, 3)}, t_anchor ${tAnchor}.`,
  );
  expect(railRn()).toBe(fixed(rn, 3));

  await userEvent.click(button("Data and curves"));
  await until(() => text().includes(`Fitted, a K you chose: Linf 10.00, K ${fixed(k, 3)}`));
  await userEvent.click(button("Back to the best K").first());
  await until(() => text().includes("Fitted, the best K: Linf 10.00"));
  expect(chosen()).toBeNull();
});

describe.each(["light", "dark"] as const)("%s theme", (theme) => {
  async function noViolations(state: string) {
    const result = await axe.run(document, {
      runOnly: {
        type: "tag",
        values: ["wcag2a", "wcag2aa", "wcag21a", "wcag21aa", "best-practice"],
      },
    });
    expect(result.passes.map((rule) => rule.id)).toContain("color-contrast");
    expect(
      result.violations.map(
        (v) => `${state}: ${v.id}: ${v.nodes.map((n) => n.target.join(" ")).join(", ")}`,
      ),
    ).toEqual([]);
  }

  test("axe finds nothing: a chosen cell on the surface, in its table, on the data, and a chosen K", async () => {
    chooseTheme(theme);
    await open();
    const run = await runVignette();
    await clickCell(run, 12, 21);
    await until(() => text().includes(chose(run, 12, 21)));
    await noViolations("surface, a cell chosen");
    await userEvent.click(button("Table"));
    await until(() => score(12, 21));
    score(12, 21)?.focus();
    await userEvent.keyboard("{ArrowDown}{Enter}");
    await until(() => text().includes(chose(run, 13, 21)));
    await noViolations("table, a cell chosen by keyboard");
    await userEvent.click(button("Data and curves"));
    await until(() => text().includes("Fitted, a cell you chose"));
    await noViolations("data and curves, a cell chosen");

    await userEvent.click(button("K-scan"));
    await userEvent.fill(box(/^Linf_fix/), "10");
    await userEvent.click(page.getByRole("button", { name: /^(Run ELEFAN|Run again)$/ }));
    await until(() => text().includes("30 of 30 values of K scored"));
    await until(() => document.querySelector("h1")?.textContent === "K-scan");
    await until(() => document.querySelector(".js-plotly-plot .scatterlayer .trace"));
    const scan = lastRun() as RsaRun;
    await clickAt(scan.fit.ks[10] as number, cell(scan.fit.scoreMat, 10, 0), [10, 0]);
    await until(() => text().includes("You chose K"));
    await noViolations("K-scan, a K chosen");
  });
});
