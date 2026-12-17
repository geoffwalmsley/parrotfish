// ELEFAN in Chrome (#108): section 4 driven as a user would, ELEFAN run in the worker, against R's
// own runs of its documented example on alba (reference/output/elefan: `elefan_example_cross`,
// curves through a bin, and `elefan_example_optimise`), `score_mat` and the estimates at their
// tiers (TECHNICAL.md, "Tolerance tiers": the names, `Linf`, `K`, `ncohort` and `agemax` EXACT;
// `score_mat`, `t_anchor`, `phiL` and `Rn_max` CLOSE); the score surface, its table and the
// view of the data with the best cell's curves; a K-scan; Stop, whose result is `elefanRsa`
// stopped by `progress` at the same cell; the checks before a run; and axe in light and dark.

import axe from "axe-core";
import type { Matrix } from "parrotfish-wasm";
import { act } from "react";
import { beforeEach, describe, expect, test } from "vitest";
import { page, userEvent } from "vitest/browser";
import albaCsv from "../../reference/output/elefan/elefan_example_cross/input.csv?raw";
import crossResultCsv from "../../reference/output/elefan/elefan_example_cross/result.csv?raw";
import crossScoreMatCsv from "../../reference/output/elefan/elefan_example_cross/score_mat.csv?raw";
import optimiseResultCsv from "../../reference/output/elefan/elefan_example_optimise/result.csv?raw";
import optimiseScoreMatCsv from "../../reference/output/elefan/elefan_example_optimise/score_mat.csv?raw";
import { App } from "../src/App";
import { surfaceCsv } from "../src/app/exports";
import { currentRun, type RsaRun, useFitStore } from "../src/app/fit";
import { cancelFit, rsaWorkerOptions } from "../src/app/fitRunner";
import { fixed } from "../src/app/format";
import { navigate } from "../src/app/routes";
import { type LoadedData, loadedData, useAppStore } from "../src/app/store";
import { useWorkspaceStore } from "../src/app/workspace";
import { chooseTheme } from "../src/theme/theme";
import { loadParrotfish } from "../src/wasm/parrotfish";
import "../src/index.css";
import { render } from "./browser/render";

/** R's `result.csv` (`name,value`), by name. */
function result(csv: string): Map<string, number> {
  return new Map(
    csv
      .trim()
      .split("\n")
      .slice(1)
      .map((line) => line.split(",") as [string, string])
      .map(([k, v]) => [k, Number(v)]),
  );
}

/** R's `score_mat.csv`: `K,<colnames>`, then a row per `K` with its name first. */
function scoreMat(csv: string) {
  const [head, ...rows] = csv.trim().split("\n") as [string, ...string[]];
  const cells = rows.map((row) => row.split(","));
  return {
    linfNames: head.split(",").slice(1),
    kNames: cells.map((row) => row[0] as string),
    scores: cells.map((row) => row.slice(1).map(Number)),
  };
}

/** CLOSE (TECHNICAL.md, "Tolerance tiers"): `|ours - r| <= 1e-12 |r| + 1e-12`. */
function expectClose(ours: number, r: number, what: string) {
  expect(Math.abs(ours - r), what).toBeLessThanOrEqual(1e-12 * Math.abs(r) + 1e-12);
}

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
const lastRun = () => currentRun(useFitStore.getState()) as RsaRun | null;
const runButton = () => page.getByRole("button", { name: /^(Run ELEFAN|Run again)$/ });
const cell = (m: Matrix, i: number, j: number) => m.data[i * m.shape[1] + j] as number;
const plotLabel = () =>
  document.querySelector(".js-plotly-plot")?.closest("[aria-label]")?.getAttribute("aria-label") ??
  "";

async function open(ma = "5") {
  useAppStore.getState().setData(ALBA);
  useWorkspaceStore.getState().set({ ma });
  navigate("workspace");
  await new Promise((resolve) => setTimeout(resolve, 0)); // hashchange
  await render(<App />);
  await until(() => document.querySelector(".js-plotly-plot"));
  await userEvent.click(page.getByRole("button", { name: /Set up the fit/ }));
  await userEvent.selectOptions(select("Method"), "ELEFAN");
}

/** The grid of R's example (`?ELEFAN`): Linf 10 to 20 in 10 steps, K 0.1 to 2 in 20. */
async function exampleGrid() {
  await userEvent.fill(box("Linf_range from"), "10");
  await userEvent.fill(box("Linf_range to"), "20");
  await userEvent.fill(box("Linf_range steps"), "10");
  await userEvent.fill(box("K_range to"), "2");
  await userEvent.fill(box("K_range steps"), "20");
}

/** The cross method through the example's bin, `lfq$dates[3]` and `lfq$midLengths[4]`. */
async function exampleBin() {
  await userEvent.selectOptions(select(/^method/), "cross");
  await userEvent.selectOptions(select(/^cross\.date/), "1976-09-19");
  await userEvent.selectOptions(select(/^cross\.midLength/), "4.5");
}

/** `score_mat`, its names and the estimates against R's run, at their tiers. */
function expectR(run: RsaRun, resultCsv: string, scoreMatCsv: string) {
  const R = result(resultCsv);
  const theirs = scoreMat(scoreMatCsv);
  const { fit } = run;
  expect(fit.linfNames).toEqual(theirs.linfNames);
  expect(fit.kNames).toEqual(theirs.kNames);
  expect(fit.scoreMat.shape).toEqual([theirs.kNames.length, theirs.linfNames.length]);
  theirs.scores.forEach((row, i) => {
    row.forEach((r, j) => {
      expectClose(cell(fit.scoreMat, i, j), r, `score_mat[${i + 1}, ${j + 1}]`);
    });
  });
  expect(fit.Linf).toBe(R.get("Linf"));
  expect(fit.K).toBe(R.get("K"));
  expect(fit.ncohort).toBe(R.get("ncohort"));
  expect(fit.agemax).toBe(R.get("agemax"));
  expect(fit.C).toBe(0);
  expect(fit.ts).toBe(0);
  expectClose(fit.tAnchor, R.get("t_anchor") as number, "t_anchor");
  expectClose(fit.phiL, R.get("phiL") as number, "phiL");
  expectClose(fit.RnMax, R.get("Rn_max") as number, "Rn_max");
  expect(fit.cancelled).toBe(false);
  expect(run.stoppedAt).toBeNull();
}

beforeEach(() => {
  cancelFit();
  useFitStore.getState().reset();
  useWorkspaceStore.getState().reset();
  useAppStore.getState().clearData();
});

test("R's ELEFAN example through a bin: score_mat and the estimates, the surface, its table and R call", async () => {
  await open();
  // TropFishR's defaults in the fields.
  expect((box("K_range from").element() as HTMLInputElement).value).toBe("0.1");
  expect((box("K_range to").element() as HTMLInputElement).value).toBe("10");
  expect((box("K_range steps").element() as HTMLInputElement).value).toBe("100");
  expect((box("Linf_range from").element() as HTMLInputElement).placeholder).toBe("9.5");
  expect((box("Linf_range to").element() as HTMLInputElement).placeholder).toBe("19.5");
  expect((select(/^method/).element() as HTMLSelectElement).value).toBe("optimise");
  expect(text()).toContain("1,100 cells.");
  await exampleGrid();
  await exampleBin();
  await until(() => text().includes("200 cells."));
  await userEvent.click(runButton());
  const run = await until(() => lastRun());
  expect(run.method).toBe("ELEFAN");
  expect(run.nCells).toBe(200);
  expectR(run, crossResultCsv, crossScoreMatCsv);

  // The score surface replaces the plot of the data: its title, its figure and what it says.
  await until(() => text().includes("200 of 200 cells scored"));
  expect(document.querySelector("h1")?.textContent).toBe("Score surface");
  expect(text()).toContain("ELEFAN, 10 × 20 cells, MA 5");
  await until(() => document.querySelector(".js-plotly-plot .heatmaplayer image"));
  expect(plotLabel()).toContain("Score surface of ELEFAN: the score Rn over 10 values of Linf");
  expect(plotLabel()).toContain(
    `The best: Linf 20.00, K 0.570, t_anchor ${fixed(run.fit.tAnchor, 3)}, Rn 0.318.`,
  );
  expect(text()).toContain("Score Rn of the best curves in each cell (viridis, 9 steps)");
  expect(text()).toContain("the best cell");
  expect(text()).toContain("parrotfish uses a perceptual scale");
  expect(text()).toContain("Click a cell to draw its curves.");

  // The estimates, the run list and the calls.
  const estimates = document.querySelector("table caption")?.closest("table");
  expect(estimates?.querySelector("caption")?.textContent).toBe("The estimates of ELEFAN");
  expect(estimates?.textContent).toContain("20.00cm");
  expect(estimates?.textContent).toContain("0.570");
  expect(estimates?.textContent).toContain("0.318");
  expect(text()).toContain("ELEFAN · alba · MA 5 · cross · run #1");
  expect(text()).toContain("fit <- ELEFAN(alba, MA = 5,");
  expect(text()).toContain("  Linf_range = seq(10, 20, length.out = 10),");
  expect(text()).toContain("  K_range = exp(seq(log(0.1), log(2), length.out = 20)),");
  expect(text()).toContain('  cross.date = as.Date("1976-09-19"),\n  cross.midLength = 4.5)');
  expect(text()).toContain("Same data and settings: the same estimates in TropFishR");
  expect(text()).toContain("#1 · ELEFAN");
  expect(page.getByRole("button", { name: "Score surface (CSV)" }).element()).toBeTruthy();

  // The table: every score, a row per K and a column per Linf, the best marked.
  await userEvent.click(page.getByRole("button", { name: "Table", exact: true }));
  const table = await until(() =>
    document.querySelector<HTMLTableElement>('[aria-labelledby="surface-table-title"] table'),
  );
  expect(document.getElementById("surface-table-title")?.textContent).toBe(
    "Scores (score_mat) by K and Linf",
  );
  expect(table.rows.length).toBe(21);
  expect(table.rows[0]?.cells.length).toBe(11);
  expect(table.rows[0]?.cells[10]?.textContent).toBe("Linf 20.00 cm");
  const bi = run.fit.best[0];
  expect(run.fit.best).toEqual([run.fit.kNames.indexOf("0.57"), 9]);
  expect(table.rows[bi + 1]?.cells[0]?.textContent).toBe(fixed(run.fit.ks[bi] as number, 3));
  expect(table.rows[bi + 1]?.cells[10]?.textContent).toContain("0.318");
  expect(
    table.rows[bi + 1]?.cells[10]?.querySelector("button")?.getAttribute("aria-label"),
  ).toContain(", the best");
  expect(table.rows[1]?.cells[1]?.textContent).toBe("0.001");
  // Its CSV is R's score_mat.csv: the same names, the same numbers.
  const csv = surfaceCsv(run.fit).trim().split("\n");
  expect(csv[0]).toBe(crossScoreMatCsv.trim().split("\n")[0]);
  expect(csv.length).toBe(21);
  await userEvent.click(page.getByRole("button", { name: "Table", exact: true }));

  // The data with the best cell's curves, and back.
  expect(useWorkspaceStore.getState().curveSource).toBe("fitted");
  await userEvent.click(page.getByRole("button", { name: "Data and curves" }));
  await until(() => document.querySelector("h1")?.textContent === "Restructured data");
  await until(() => text().includes("Fitted, the best cell: Linf 20.00, K 0.570"));
  await userEvent.click(page.getByRole("button", { name: "Surface", exact: true }));
  await until(() => document.querySelector("h1")?.textContent === "Score surface");

  // Run again: no random numbers, the same scores.
  expect(text()).toContain("The same settings give the same scores: ELEFAN draws no random");
  await userEvent.click(page.getByRole("button", { name: "Run again" }));
  await until(() => useFitStore.getState().runs.length === 2);
  expect(Array.from(lastRun()?.fit.scoreMat.data ?? [])).toEqual(Array.from(run.fit.scoreMat.data));
});

test("R's example with optimise in each cell: score_mat and the estimates", async () => {
  await open();
  await exampleGrid();
  await userEvent.click(runButton());
  const run = await until(() => lastRun());
  expectR(run, optimiseResultCsv, optimiseScoreMatCsv);
  await until(() => text().includes("200 of 200 cells scored"));
  expect(text()).toContain("ELEFAN · alba · MA 5 · optimise · run #1");
  // The call leaves out the method at its default.
  expect(text()).toContain("  K_range = exp(seq(log(0.1), log(2), length.out = 20)))");
});

test("a K-scan: Linf_fix, Rn over K as a line, and elefanRsa's fit bit for bit", async () => {
  await open();
  await userEvent.click(page.getByRole("button", { name: "K-scan" }));
  await until(() => text().includes("Fix the setting marked to run."));
  expect(text()).toContain("Type the Linf of the K-scan.");
  await userEvent.fill(box(/^Linf_fix/), "10");
  await userEvent.fill(box("K_range to"), "2");
  await userEvent.fill(box("K_range steps"), "50");
  await exampleBin();
  await until(() => text().includes("50 values of K."));
  await userEvent.click(runButton());
  const run = await until(() => lastRun());
  expect(run.fit.scoreMat.shape).toEqual([50, 1]);
  expect(run.fit.linfNames).toEqual(["10"]);
  expect(run.fit.Linf).toBe(10);

  // The same fit on the main thread, the grid from the package.
  using lfq = pf.LfqData.fromCsv(albaCsv);
  const again = pf.elefanRsa(lfq, rsaWorkerOptions(pf, run.options));
  for (const p of ["Linf", "K", "tAnchor", "phiL", "RnMax", "ncohort", "agemax"] as const) {
    expect(run.fit[p]).toBe(again[p]);
  }
  expect(Array.from(run.fit.scoreMat.data)).toEqual(Array.from(again.scoreMat.data));
  expect(run.fit.kNames).toEqual(again.kNames);

  await until(() => text().includes("50 of 50 values of K scored"));
  expect(document.querySelector("h1")?.textContent).toBe("K-scan");
  expect(text()).toContain("ELEFAN, 50 values of K at Linf_fix 10, MA 5");
  await until(() => document.querySelector(".js-plotly-plot .scatterlayer .trace"));
  expect(document.querySelector(".js-plotly-plot .heatmaplayer image")).toBeNull();
  expect(plotLabel()).toContain("K-scan of ELEFAN at Linf_fix 10");
  expect(text()).toContain("the best K");
  expect(text()).toContain("ELEFAN · alba · MA 5 · K-scan · cross · run #1");
  expect(text()).toContain("  Linf_fix = 10,");
});

test("Stop keeps the cells scored: elefanRsa stopped by progress at the same cell; Keep", async () => {
  await open();
  await userEvent.fill(box("Linf_range steps"), "200");
  await userEvent.fill(box("K_range steps"), "400");
  await until(() => text().includes("80,000 cells."));
  await userEvent.click(runButton());
  await until(() => {
    const p = useFitStore.getState().phase;
    return p.phase === "running" && p.method === "ELEFAN" && (p.last?.cell ?? 0) >= 50;
  });
  expect(text()).toMatch(/Scoring: cell [\d,]+ of 80,000/);
  expect(text()).toContain("Best Rn");
  await userEvent.click(page.getByRole("button", { name: "Stop" }));
  const run = await until(() => lastRun());
  const k = run.stoppedAt as number;
  expect(k).toBeGreaterThanOrEqual(50);
  expect(k).toBeLessThan(80000);
  expect(run.fit.cancelled).toBe(true);
  const scored = Array.from(run.fit.scoreMat.data).filter((v) => !Number.isNaN(v)).length;
  expect(scored).toBe(k);
  await until(() => text().includes("Keep the result"));
  const count = new Intl.NumberFormat("en-GB").format(k);
  expect(text()).toContain(`Fit stopped after ${count} of 80,000 cells`);
  expect(text()).toContain(`Stopped after ${count} of 80,000 cells`);
  expect(text()).toContain("Blank: not scored (the fit was stopped)");
  expect(text()).toContain(
    `# Stopped after ${k} of 80000 cells in parrotfish: R scores every cell,`,
  );
  expect(text()).toContain("R scores every cell, so it gives the whole grid's estimates.");

  // The same fit on the main thread, stopped by progress after cell k.
  using lfq = pf.LfqData.fromCsv(albaCsv);
  const again = pf.elefanRsa(lfq, {
    ...rsaWorkerOptions(pf, run.options),
    progress: (p) => p.cell < k,
  });
  expect(again.cancelled).toBe(true);
  for (const p of ["Linf", "K", "tAnchor", "phiL", "RnMax", "ncohort", "agemax"] as const) {
    expect(run.fit[p]).toBe(again[p]);
  }
  expect(run.fit.best).toEqual(again.best);
  expect(Array.from(run.fit.scoreMat.data)).toEqual(Array.from(again.scoreMat.data));

  await userEvent.click(page.getByRole("button", { name: "Keep the result" }));
  expect(lastRun()?.kept).toBe(true);
  expect(text()).not.toContain("Keep the result");
});

test("the checks before a run: marked at their fields, and the button says how many to fix", async () => {
  await open();
  await userEvent.fill(box("K_range from"), "0");
  await userEvent.fill(box("Linf_range steps"), "1.5");
  await userEvent.selectOptions(select(/^method/), "cross");
  await until(() => text().includes("Fix the 4 settings marked to run."));
  expect(text()).toContain("Linf_range's steps: a whole number, 1 or more.");
  expect(text()).toContain("K_range's from: a number above 0 (it is on a log scale).");
  expect(text()).toContain("Choose the sample, or tick cross.max.");
  expect(text()).toContain("Choose the length class, or tick cross.max.");
  expect((runButton().element() as HTMLButtonElement).disabled).toBe(true);
  expect(box("K_range from").element().getAttribute("aria-invalid")).toBe("true");
  expect(box("Linf_range steps").element().getAttribute("aria-invalid")).toBe("true");
  expect(box("K_range to").element().getAttribute("aria-invalid")).not.toBe("true");
  expect(
    select(/^cross\.date/)
      .element()
      .getAttribute("aria-invalid"),
  ).toBe("true");
  // cross.max needs no bin.
  await userEvent.click(page.getByRole("checkbox", { name: /cross\.max/ }));
  await until(() => text().includes("Fix the 2 settings marked to run."));
  expect(document.querySelector('select[aria-invalid="true"]')).toBeNull();
  await userEvent.fill(box("K_range from"), "0.1");
  await userEvent.fill(box("Linf_range steps"), "1000");
  await userEvent.fill(box("K_range steps"), "1001");
  await until(() =>
    text().includes("At most 1,000,000 cells, and these steps make 1,001,000: use fewer."),
  );
  await userEvent.fill(box("K_range steps"), "20");
  await until(() => text().includes("20,000 cells."));
  expect((runButton().element() as HTMLButtonElement).disabled).toBe(false);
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

  test("axe finds nothing: ELEFAN's settings, errors, the surface, its table, the data, a K-scan, a stopped run", async () => {
    chooseTheme(theme);
    await open("7");
    await until(() => text().includes("1,100 cells."));
    await noViolations("settings");
    await userEvent.fill(box("K_range from"), "0");
    await userEvent.selectOptions(select(/^method/), "cross");
    await until(() => text().includes("Fix the 3 settings marked to run."));
    await noViolations("errors");
    await userEvent.fill(box("K_range from"), "0.1");
    await exampleGrid();
    await exampleBin();
    await userEvent.click(runButton());
    await until(() => text().includes("200 of 200 cells scored"));
    await until(() => document.querySelector(".js-plotly-plot .heatmaplayer image"));
    await noViolations("surface");
    await userEvent.click(page.getByRole("button", { name: "Table", exact: true }));
    await until(() => document.getElementById("surface-table-title"));
    await noViolations("table");
    await userEvent.click(page.getByRole("button", { name: "Data and curves" }));
    await until(() => text().includes("Fitted, the best cell"));
    await noViolations("data and curves");

    await userEvent.click(page.getByRole("button", { name: "K-scan" }));
    await userEvent.fill(box(/^Linf_fix/), "10");
    await userEvent.click(runButton());
    await until(() => text().includes("20 of 20 values of K scored"));
    await until(() => document.querySelector("h1")?.textContent === "K-scan");
    await noViolations("K-scan");

    await userEvent.click(page.getByRole("button", { name: "Response surface" }));
    await userEvent.fill(box("Linf_range steps"), "200");
    await userEvent.fill(box("K_range steps"), "400");
    await userEvent.click(runButton());
    await until(() => {
      const p = useFitStore.getState().phase;
      return p.phase === "running" && p.method === "ELEFAN" && (p.last?.cell ?? 0) >= 50;
    });
    await noViolations("running");
    await userEvent.click(page.getByRole("button", { name: "Stop" }));
    await until(() => text().includes("Keep the result"));
    await noViolations("stopped");
  });
});
