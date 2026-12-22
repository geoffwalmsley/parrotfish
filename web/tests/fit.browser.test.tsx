// The fit in Chrome (#24): section 4 driven as a user would, ELEFAN_GA run in the worker on
// TropFishR's synLFQ4 with the example's settings, against R's own result
// (reference/output/elefan_ga/elefan_ga_example: every estimate bit for bit); Stop and Escape,
// whose result is the run with `maxiter` set to the generation stopped at; Keep and Discard; the
// checks before a run; the fitted curves in section 3 and the plot; and axe in light and dark.

import axe from "axe-core";
import { act } from "react";
import { beforeEach, describe, expect, test } from "vitest";
import { page, userEvent } from "vitest/browser";
import synLFQ4Csv from "../../reference/output/elefan_ga/elefan_ga_example/input.csv?raw";
import parCsv from "../../reference/output/elefan_ga/elefan_ga_example/par.csv?raw";
import resultCsv from "../../reference/output/elefan_ga/elefan_ga_example/result.csv?raw";
import summaryCsv from "../../reference/output/elefan_ga/elefan_ga_example/summary.csv?raw";
import { App } from "../src/App";
import { currentRun, type GaRun, useFitStore } from "../src/app/fit";
import { cancelFit } from "../src/app/fitRunner";
import { fixed } from "../src/app/format";
import { navigate } from "../src/app/routes";
import { useAppStore } from "../src/app/store";
import { useWorkspaceStore } from "../src/app/workspace";
import { chooseTheme } from "../src/theme/theme";
import { loadParrotfish } from "../src/wasm/parrotfish";
import "../src/index.css";
import { render } from "./browser/render";
import { synLFQ4 } from "./browser/synLFQ4";

/** R's `name,value` CSV, the values as written (R's 17 significant digits). */
function named(csv: string): Map<string, number> {
  return new Map(
    csv
      .trim()
      .split("\n")
      .slice(1)
      .map((line) => {
        const [k, v] = line.split(",") as [string, string];
        return [k, Number(v)];
      }),
  );
}

const PAR = named(parCsv);
const RESULT = (() => {
  const [head, values] = resultCsv.trim().split("\n") as [string, string];
  const v = values.split(",").map(Number);
  return new Map(head.split(",").map((k, i) => [k, v[i] as number]));
})();
const SUMMARY = summaryCsv
  .trim()
  .split("\n")
  .slice(1)
  .map((line) => line.split(",").map(Number) as [number, number]);

const DATA = await synLFQ4();

async function until<T>(get: () => T | undefined | null | false, ms = 15000): Promise<T> {
  const end = performance.now() + ms;
  for (;;) {
    const value = get();
    if (value) return value;
    if (performance.now() > end) throw new Error("timed out");
    await act(async () => new Promise((resolve) => setTimeout(resolve, 20)));
  }
}

const text = () => document.body.textContent ?? "";
type PlotElement = HTMLElement & { _fullData?: { type: string; mode?: string }[] };
const lfqPlot = () =>
  document.querySelector(
    "[data-testid='lfq-plot'] .js-plotly-plot, .js-plotly-plot",
  ) as PlotElement | null;
const box = (name: RegExp | string) => page.getByRole("textbox", { name });
const lastRun = () => currentRun(useFitStore.getState());

async function open() {
  useAppStore.getState().setData(DATA);
  useWorkspaceStore.getState().set({ ma: "11" });
  navigate("workspace");
  await new Promise((resolve) => setTimeout(resolve, 0)); // hashchange
  const root = await render(<App />);
  await until(() => lfqPlot());
  return root;
}

/** Section 4 with the ELEFAN_GA example's settings (`?ELEFAN_GA`, R/ELEFAN_GA.R). */
async function exampleSettings() {
  await userEvent.click(page.getByRole("button", { name: /Set up the fit/ }));
  await userEvent.click(page.getByRole("checkbox", { name: /seasonalised/ }));
  await userEvent.fill(box("low_par of Linf"), "70");
  await userEvent.fill(box("up_par of Linf"), "90");
  await userEvent.fill(box("low_par of K"), "0.25");
  await userEvent.fill(box("up_par of K"), "0.7");
  await userEvent.fill(box(/^popSize/), "40");
  await userEvent.fill(box(/^maxiter/), "50");
  await userEvent.fill(box(/^run/), "20");
  await userEvent.fill(box(/^seed/), "1111");
}

/** TropFishR's GA defaults with `run = 200`: 200 generations of 100, long enough to Stop. */
async function longSettings(seed: string) {
  await userEvent.fill(box(/^popSize/), "100");
  await userEvent.fill(box(/^maxiter/), "200");
  await userEvent.fill(box(/^run/), "200");
  await userEvent.fill(box(/^seed/), seed);
}

const runButton = () => page.getByRole("button", { name: /^(Run ELEFAN_GA|Run again)$/ });

/** Starts a long fit and stops it (Stop, or Escape) once a few generations are in. */
async function runAndStop(how: "button" | "escape"): Promise<GaRun> {
  const before = useFitStore.getState().runs.length;
  await userEvent.click(runButton());
  await until(() => {
    const p = useFitStore.getState().phase;
    return p.phase === "running" && p.method !== "ELEFAN" && (p.last?.iter ?? 0) >= 3;
  });
  if (how === "button") await userEvent.click(page.getByRole("button", { name: "Stop" }));
  else await userEvent.keyboard("{Escape}");
  await until(() => useFitStore.getState().runs.length > before);
  return lastRun() as GaRun;
}

beforeEach(() => {
  cancelFit();
  useFitStore.getState().reset();
  useWorkspaceStore.getState().reset();
  useAppStore.getState().clearData();
});

test("the ELEFAN_GA example from the rail: R's estimates, bit for bit, and the fitted curves", async () => {
  await open();
  await exampleSettings();
  expect(text()).toContain("Up to 50 generations of 40.");
  await userEvent.click(page.getByRole("button", { name: "Run ELEFAN_GA" }));
  const run = (await until(() => lastRun())) as GaRun;

  const { fit } = run;
  expect(fit.Linf).toBe(PAR.get("Linf"));
  expect(fit.K).toBe(PAR.get("K"));
  expect(fit.tAnchor).toBe(PAR.get("t_anchor"));
  expect(fit.C).toBe(PAR.get("C"));
  expect(fit.ts).toBe(PAR.get("ts"));
  expect(fit.phiL).toBe(PAR.get("phiL"));
  expect(fit.RnMax).toBe(RESULT.get("Rn_max"));
  expect(fit.ncohort).toBe(RESULT.get("ncohort"));
  expect(fit.agemax).toBe(RESULT.get("agemax"));
  expect(fit.iter).toBe(RESULT.get("iter"));
  expect(fit.seed).toBe(1111);
  expect(fit.stop).toBe("maxiter");
  // The best fitness of each generation, as GA's summary.
  expect(Array.from(fit.bestFitness)).toEqual(SUMMARY.map(([max]) => max));
  // The mean of each generation is CLOSE (TECHNICAL.md, "Tolerance tiers"): R sums in long double.
  SUMMARY.forEach(([, mean], g) => {
    expect(Math.abs((fit.meanFitness[g] as number) - mean)).toBeLessThanOrEqual(
      1e-12 * Math.abs(mean) + 1e-12,
    );
  });
  expect(run.stoppedAt).toBeNull();

  // The estimates column, by the number rules.
  await until(() => text().includes("50 of 50 generations: maxiter reached"));
  const estimates = document.querySelector("table caption")?.closest("table");
  expect(estimates?.textContent).toContain(`${fixed(fit.Linf, 2)}cm`);
  expect(estimates?.textContent).toContain(fixed(fit.K, 3));
  expect(estimates?.textContent).toContain(fixed(fit.RnMax, 3));
  expect(text()).toContain("Estimates and settings (CSV)");
  expect(text()).toContain(`read.csv("synLFQ4.csv", check.names = FALSE)`);

  // Section 3 now shows the fitted curves, drawn on the plot.
  expect(useWorkspaceStore.getState().curveSource).toBe("fitted");
  expect(
    (page.getByRole("button", { name: "Fitted" }).element() as HTMLButtonElement).disabled,
  ).toBe(false);
  await until(() => text().includes("Fitted: Linf 75.54"));
  await until(() => lfqPlot()?._fullData?.some((d) => d.type === "scatter"));
  // "Run again" with the same seed gives the same estimates.
  await userEvent.click(page.getByRole("button", { name: "Run again" }));
  await until(() => useFitStore.getState().runs.length === 2);
  expect(lastRun()?.fit.Linf).toBe(PAR.get("Linf"));
  expect(text()).toContain("#2");
});

test("Stop keeps the run so far: the run with maxiter set to that generation; Keep", async () => {
  await open();
  await userEvent.click(page.getByRole("button", { name: /Set up the fit/ }));
  await longSettings("7");
  const run = await runAndStop("button");
  const g = run.stoppedAt as number;
  expect(g).toBeGreaterThanOrEqual(3);
  expect(g).toBeLessThan(200);
  expect(run.fit.iter).toBe(g);
  expect(run.fit.stop).toBe("cancelled");
  await until(() => text().includes(`Stopped at generation ${g} of 200`));
  expect(text()).toContain("Keep the result");
  expect(text()).toContain(`# the run with maxiter = ${g}`);

  // The same run on the main thread, maxiter = g: the same estimates and fitness, bit for bit.
  const pf = await loadParrotfish();
  using lfq = pf.LfqData.fromCsv(synLFQ4Csv);
  const again = pf.elefanGa(lfq, { ...run.options, maxiter: g });
  expect(again.stop).toBe("maxiter");
  for (const k of ["Linf", "K", "tAnchor", "phiL", "RnMax"] as const) {
    expect(run.fit[k]).toBe(again[k]);
  }
  expect(Array.from(run.fit.bestFitness)).toEqual(Array.from(again.bestFitness));

  await userEvent.click(page.getByRole("button", { name: "Keep the result" }));
  expect(lastRun()?.kept).toBe(true);
  expect(text()).not.toContain("Keep the result");
  expect(text()).toContain("Stopped");
});

test("with Help open, Escape closes Help and the fit goes on (#85)", async () => {
  await open();
  await userEvent.click(page.getByRole("button", { name: /Set up the fit/ }));
  await longSettings("1");
  await userEvent.click(runButton());
  const iter = () => {
    const p = useFitStore.getState().phase;
    return p.phase === "running" && p.method !== "ELEFAN" ? (p.last?.iter ?? 0) : 0;
  };
  await until(() => iter() >= 1);
  await userEvent.click(page.getByRole("button", { name: "Help" }));
  // The focus on nothing: the key goes to the window, as after a click on the panel's text.
  (document.activeElement as HTMLElement).blur();
  await userEvent.keyboard("{Escape}");
  await until(() => !document.querySelector("dialog"));
  const then = iter();
  expect(then).toBeGreaterThan(0);
  await until(() => iter() >= then + 2);
  await userEvent.keyboard("{Escape}");
  await until(() => lastRun());
});

test("Escape stops the fit too; Discard drops the stopped run", async () => {
  await open();
  await userEvent.click(page.getByRole("button", { name: /Set up the fit/ }));
  await longSettings("8");
  const run = await runAndStop("escape");
  expect(run.stoppedAt).toBe(run.fit.iter);
  await userEvent.click(page.getByRole("button", { name: "Discard" }));
  expect(useFitStore.getState().runs).toHaveLength(0);
  await until(() => text().includes("No estimates yet") || !text().includes("Keep the result"));
  expect(useWorkspaceStore.getState().curveSource).not.toBe("fitted");
});

test("the checks: marked at their fields, and the button says how many to fix", async () => {
  await open();
  await exampleSettings();
  await userEvent.fill(box("low_par of K"), "0.8");
  await userEvent.fill(box(/^elitism/), "60");
  await until(() => text().includes("Fix the 2 settings marked to run."));
  expect(text()).toContain("The lower bound of K (0.8) is above the upper (0.7).");
  expect(text()).toContain("At most popSize (40).");
  expect(
    (page.getByRole("button", { name: "Run ELEFAN_GA" }).element() as HTMLButtonElement).disabled,
  ).toBe(true);
  expect(box("low_par of K").element().getAttribute("aria-invalid")).toBe("true");
  expect(
    box(/^elitism/)
      .element()
      .getAttribute("aria-invalid"),
  ).toBe("true");
  await userEvent.fill(box(/^elitism/), "");
  expect((box(/^elitism/).element() as HTMLInputElement).placeholder).toBe("2 (auto)");
  await userEvent.fill(box("low_par of K"), "0.25");
  await until(() => text().includes("Up to 50 generations of 40."));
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

  test("axe finds nothing: folded, with errors, the results, a stopped run", async () => {
    chooseTheme(theme);
    await open();
    await noViolations("folded");
    await exampleSettings();
    await userEvent.fill(box("low_par of K"), "0.8");
    await until(() => text().includes("Fix the setting marked to run."));
    await noViolations("errors");
    await userEvent.fill(box("low_par of K"), "0.25");
    await userEvent.click(page.getByRole("button", { name: "Run ELEFAN_GA" }));
    await until(() => lastRun());
    await until(() => text().includes("maxiter reached"));
    await noViolations("results");
    await longSettings("9");
    await runAndStop("button");
    await until(() => text().includes("Keep the result"));
    await noViolations("stopped");
  });
});
