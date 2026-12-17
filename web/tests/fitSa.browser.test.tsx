// ELEFAN_SA in Chrome (#107): section 4 driven as a user would, ELEFAN_SA run in the worker, against
// R's own runs (reference/output/elefansa: the documented example on synLFQ4, and TropFishR's
// defaults on alba, whose start is outside its bounds), each estimate and every score evaluated
// bit for bit (EXACT; GenSA's seed replays R's run); Stop, whose result is the run with
// `maxit = k + 1`; Keep; GenSA's checks before a run; and axe in light and dark.

import axe from "axe-core";
import { act } from "react";
import { beforeEach, describe, expect, test } from "vitest";
import { page, userEvent } from "vitest/browser";
import albaCsv from "../../reference/output/elefansa/sa_alba_defaults/input.csv?raw";
import albaRunsCsv from "../../reference/output/elefansa/sa_alba_defaults/runs.csv?raw";
import albaTraceCsv from "../../reference/output/elefansa/sa_alba_defaults/trace.csv?raw";
import synLFQ4Csv from "../../reference/output/elefansa/sa_synlfq4_example/input.csv?raw";
import runsCsv from "../../reference/output/elefansa/sa_synlfq4_example/runs.csv?raw";
import traceCsv from "../../reference/output/elefansa/sa_synlfq4_example/trace.csv?raw";
import { App } from "../src/App";
import { currentRun, type SaRun, useFitStore } from "../src/app/fit";
import { cancelFit } from "../src/app/fitRunner";
import { fixed } from "../src/app/format";
import { navigate } from "../src/app/routes";
import { type LoadedData, loadedData, useAppStore } from "../src/app/store";
import { useWorkspaceStore } from "../src/app/workspace";
import { chooseTheme } from "../src/theme/theme";
import { loadParrotfish } from "../src/wasm/parrotfish";
import "../src/index.css";
import { render } from "./browser/render";

/** R's one-row `runs.csv` by column; an empty cell (no `C` without seasonalised) is absent. */
function runRow(csv: string): Map<string, number> {
  const [head, values] = csv.trim().split("\n") as [string, string];
  const v = values.split(",");
  return new Map(
    head
      .split(",")
      .map((k, i) => [k, v[i] ?? ""] as const)
      .filter(([, x]) => x !== "")
      .map(([k, x]) => [k, Number(x)]),
  );
}

/** The `fESP` of every evaluation, R's `scoreTrace$score`. */
function trace(csv: string): number[] {
  const lines = csv.trim().split("\n");
  const col = (lines[0] as string).split(",").indexOf("fESP");
  return lines.slice(1).map((line) => Number(line.split(",")[col]));
}

const pf = await loadParrotfish();
async function data(csv: string, fileName: string, example: boolean): Promise<LoadedData> {
  using lfq = pf.LfqData.fromCsv(csv);
  return loadedData({ fileName, file: lfq.toArrays(), example });
}
const SYN4 = await data(synLFQ4Csv, "synLFQ4", true);
const ALBA = await data(albaCsv, "alba", true);

async function until<T>(get: () => T | undefined | null | false, ms = 20000): Promise<T> {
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
const lastRun = () => currentRun(useFitStore.getState()) as SaRun | null;
const runButton = () => page.getByRole("button", { name: /^(Run ELEFAN_SA|Run again)$/ });

async function open(lfq: LoadedData, ma: string) {
  useAppStore.getState().setData(lfq);
  useWorkspaceStore.getState().set({ ma });
  navigate("workspace");
  await new Promise((resolve) => setTimeout(resolve, 0)); // hashchange
  await render(<App />);
  await until(() => document.querySelector(".js-plotly-plot"));
  await userEvent.click(page.getByRole("button", { name: /Set up the fit/ }));
  await userEvent.selectOptions(page.getByRole("combobox", { name: "Method" }), "ELEFAN_SA");
}

/** R's documented example (`?ELEFAN_SA`): seasonalised, its start and bounds, maxit 200, no SA_time. */
async function exampleSettings() {
  await userEvent.click(page.getByRole("checkbox", { name: /seasonalised/ }));
  const set = async (side: string, values: [string, string][]) => {
    for (const [p, v] of values) await userEvent.fill(box(`${side} of ${p}`), v);
  };
  await set("init_par", [
    ["Linf", "75"],
    ["t_anchor", "0.5"],
    ["C", "0.5"],
    ["ts", "0.5"],
  ]);
  await set("low_par", [
    ["Linf", "70"],
    ["K", "0.3"],
  ]);
  await set("up_par", [
    ["Linf", "90"],
    ["K", "0.7"],
  ]);
  await userEvent.fill(box(/^SA_time/), "");
  await userEvent.fill(box(/^maxit/), "200");
}

/** Every estimate and every score evaluated, against R's run. */
function expectR(run: SaRun, runs: string, scores: string, seasonal: boolean) {
  const R = runRow(runs);
  const { fit } = run;
  expect(fit.Linf).toBe(R.get("Linf"));
  expect(fit.K).toBe(R.get("K"));
  expect(fit.tAnchor).toBe(R.get("t_anchor"));
  if (seasonal) {
    expect(fit.C).toBe(R.get("C"));
    expect(fit.ts).toBe(R.get("ts"));
  }
  expect(fit.phiL).toBe(R.get("phiL"));
  expect(fit.RnMax).toBe(R.get("Rn_max"));
  expect(fit.ncohort).toBe(R.get("ncohort"));
  expect(fit.agemax).toBe(R.get("agemax"));
  expect(fit.seed).toBe(100377);
  expect(fit.stop).toBe("maxit");
  expect(Array.from(fit.scoreTrace)).toEqual(trace(scores));
  expect(run.evaluations).toBe(R.get("evaluations"));
}

beforeEach(() => {
  cancelFit();
  useFitStore.getState().reset();
  useWorkspaceStore.getState().reset();
  useAppStore.getState().clearData();
});

test("the ELEFAN_SA example from the rail: R's run, every score bit for bit, and its R call", async () => {
  await open(SYN4, "11");
  expect((box(/^SA_time/).element() as HTMLInputElement).value).toBe("60");
  expect((box(/^seed/).element() as HTMLInputElement).value).toBe("100377");
  expect(text()).toContain("Up to 60 s or 5000 steps, whichever ends first.");
  await exampleSettings();
  expect(text()).toContain("Up to 200 steps.");
  await userEvent.click(runButton());
  const run = await until(() => lastRun());
  expect(run.method).toBe("ELEFAN_SA");
  expectR(run, runsCsv, traceCsv, true);
  expect(run.fit.iter).toBe(200);
  expect(run.best.length).toBe(199);
  expect(run.best.at(-1)).toBe(run.fit.RnMax);
  expect(run.stoppedAt).toBeNull();

  // The progress panel, the estimates and the R call.
  await until(() => text().includes("200 of 200 steps: maxit reached"));
  expect(text()).toContain("Best so far, per step");
  const estimates = document.querySelector("table caption")?.closest("table");
  expect(estimates?.querySelector("caption")?.textContent).toBe("The estimates of ELEFAN_SA");
  expect(estimates?.textContent).toContain(`${fixed(run.fit.Linf, 2)}cm`);
  expect(estimates?.textContent).toContain(fixed(run.fit.RnMax, 3));
  expect(text()).toContain("SA_time = NULL, maxit = 200)");
  expect(text()).toContain("GenSA 1.1.15");
  expect(text()).toContain("#1 · ELEFAN_SA · seed 100377");

  // Section 3 shows the fitted curves, and Run again repeats the run.
  expect(useWorkspaceStore.getState().curveSource).toBe("fitted");
  await until(() => text().includes(`Fitted: Linf ${fixed(run.fit.Linf, 2)}`));
  expect(text()).toContain("With the same seed and maxit, the same estimates.");
  await userEvent.click(page.getByRole("button", { name: "Run again" }));
  await until(() => useFitStore.getState().runs.length === 2);
  expect(lastRun()?.fit.RnMax).toBe(run.fit.RnMax);
});

test("TropFishR's defaults on alba: the start outside the bounds, noted, and R's run", async () => {
  await open(ALBA, "7");
  await until(() =>
    text().includes("init_par of Linf (50) is outside its bounds: GenSA scores the start"),
  );
  expect((box("init_par of Linf").element() as HTMLInputElement).value).toBe("50");
  expect((box("low_par of Linf").element() as HTMLInputElement).value).toBe("7.25");
  await userEvent.fill(box(/^SA_time/), "");
  await userEvent.fill(box(/^maxit/), "200");
  await userEvent.click(runButton());
  const run = await until(() => lastRun());
  expectR(run, albaRunsCsv, albaTraceCsv, false);
  expect(run.fit.seasonalised).toBe(false);
});

test("Stop keeps the best fit so far: the run with maxit set to that step plus one; Keep", async () => {
  await open(SYN4, "11");
  await exampleSettings();
  await userEvent.fill(box(/^maxit/), "");
  await userEvent.click(runButton());
  await until(() => {
    const p = useFitStore.getState().phase;
    return p.phase === "running" && p.method !== "ELEFAN" && (p.last?.iter ?? 0) >= 3;
  });
  expect(text()).toContain("Fitting ELEFAN_SA");
  expect(text()).toMatch(/Fitting: step \d+ of 5000/);
  await userEvent.click(page.getByRole("button", { name: "Stop" }));
  const run = await until(() => lastRun());
  const k = run.stoppedAt as number;
  expect(k).toBeGreaterThanOrEqual(3);
  expect(run.fit.iter).toBe(k);
  expect(run.fit.stop).toBe("cancelled");
  await until(() => text().includes(`Stopped at step ${k} of 5000`));
  expect(text()).toContain(`maxit = ${k + 1}`);
  expect(text()).toContain(`# the run with maxit = ${k + 1} and no time limit`);

  // The same run on the main thread with maxit = k + 1: the same estimates and scores.
  using lfq = pf.LfqData.fromCsv(synLFQ4Csv);
  const again = pf.elefanSa(lfq, { ...run.options, maxit: k + 1, saTime: null });
  expect(again.stop).toBe("maxit");
  for (const p of ["Linf", "K", "tAnchor", "C", "ts", "phiL", "RnMax"] as const) {
    expect(run.fit[p]).toBe(again[p]);
  }
  expect(Array.from(run.fit.scoreTrace)).toEqual(Array.from(again.scoreTrace));

  await userEvent.click(page.getByRole("button", { name: "Keep the result" }));
  expect(lastRun()?.kept).toBe(true);
  expect(text()).not.toContain("Keep the result");
});

test("GenSA's checks: marked at their fields, and the button says how many to fix", async () => {
  await open(SYN4, "11");
  await exampleSettings();
  await userEvent.fill(box("low_par of K"), "0.7");
  await userEvent.fill(box(/^seed/), "-1");
  await until(() => text().includes("Fix the 2 settings marked to run."));
  expect(text()).toContain("The lower bound of K (0.7) is not below the upper (0.7).");
  expect(text()).toContain("A whole number from 0 to 4294967295; empty for R's 100377.");
  expect((runButton().element() as HTMLButtonElement).disabled).toBe(true);
  expect(box("low_par of K").element().getAttribute("aria-invalid")).toBe("true");
  await userEvent.fill(box(/^seed/), "");
  await userEvent.fill(box("low_par of K"), "0.3");
  await until(() => text().includes("Up to 200 steps."));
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

  test("axe finds nothing: the SA's settings, a start outside, errors, the results, a stopped run", async () => {
    chooseTheme(theme);
    await open(ALBA, "7");
    await until(() => text().includes("is outside its bounds"));
    await noViolations("settings");
    await userEvent.fill(box(/^maxit/), "0");
    await until(() => text().includes("Fix the setting marked to run."));
    await noViolations("errors");
    await userEvent.fill(box(/^maxit/), "100");
    await userEvent.fill(box(/^SA_time/), "");
    await userEvent.click(runButton());
    await until(() => text().includes("maxit reached"));
    await noViolations("results");
    await userEvent.fill(box(/^maxit/), "");
    await userEvent.click(runButton());
    await until(() => {
      const p = useFitStore.getState().phase;
      return p.phase === "running" && p.method !== "ELEFAN" && (p.last?.iter ?? 0) >= 3;
    });
    await userEvent.click(page.getByRole("button", { name: "Stop" }));
    await until(() => text().includes("Keep the result"));
    await noViolations("stopped");
  });
});
