// The analysis workspace in Chrome (#23): the restructured data of synLFQ4 with the growth
// curves entered, against TropFishR's own outputs (reference/output/: lfqRestructure at MA 11
// and 15, lfqFitCurves at synLFQ4's true parameters), the rail driven as a user would, the
// plot's views, hover and table, and axe in light and dark.

import axe from "axe-core";
import { act } from "react";
import { beforeEach, describe, expect, test } from "vitest";
import { page, userEvent } from "vitest/browser";
import fitLt from "../../reference/output/fitcurves/fitcurves_synLFQ4_true_flagged/Lt.csv?raw";
import fitScores from "../../reference/output/fitcurves/fitcurves_synLFQ4_true_flagged/scores.csv?raw";
import rcounts11 from "../../reference/output/restructure/synLFQ4_ma11/rcounts.csv?raw";
import summary11 from "../../reference/output/restructure/synLFQ4_ma11/summary.csv?raw";
import summary15 from "../../reference/output/restructure/synLFQ4_ma15/summary.csv?raw";
import { App } from "../src/App";
import { analyse } from "../src/app/analysis";
import { fixed } from "../src/app/format";
import { navigate } from "../src/app/routes";
import { useAppStore } from "../src/app/store";
import { useWorkspaceStore, WORKSPACE_DEFAULTS } from "../src/app/workspace";
import { chooseTheme } from "../src/theme/theme";
import { loadParrotfish } from "../src/wasm/parrotfish";
import "../src/index.css";
import { render } from "./browser/render";
import { synLFQ4 } from "./browser/synLFQ4";

/** A one-row CSV of R's with a header, as numbers. */
function record(csv: string): Record<string, number> & { ASP: number; fESP: number } {
  const [head, row] = csv.trim().split("\n") as [string, string];
  const values = row.split(",");
  return Object.fromEntries(head.split(",").map((k, i) => [k, Number(values[i])])) as Record<
    string,
    number
  > & { ASP: number; fESP: number };
}

const DATA = await synLFQ4();
const TRUE_PAR = { Linf: "80", K: "0.5", tAnchor: "0.25", seasonal: true, C: "0.75", ts: "0.5" };

type PlotElement = HTMLElement & {
  _fullLayout?: { shapes?: { line: { color: string } }[] };
  _fullData?: { type: string; base?: number[] }[];
};

async function until<T>(get: () => T | undefined | null | false, ms = 5000): Promise<T> {
  const end = performance.now() + ms;
  for (;;) {
    const value = get();
    if (value) return value;
    if (performance.now() > end) throw new Error("timed out");
    await act(async () => new Promise((resolve) => setTimeout(resolve, 20)));
  }
}

const text = () => document.body.textContent ?? "";
const plot = () => document.querySelector(".js-plotly-plot") as PlotElement | null;

async function open(settings: Partial<typeof WORKSPACE_DEFAULTS> = {}) {
  useAppStore.getState().setData(DATA);
  useWorkspaceStore.getState().set(settings);
  navigate("workspace");
  await new Promise((resolve) => setTimeout(resolve, 0)); // hashchange
  const root = await render(<App />);
  await until(() => plot()?._fullData);
  return root;
}

beforeEach(() => {
  useWorkspaceStore.getState().reset();
  useAppStore.getState().clearData();
});

test("the numbers are R's: lfqRestructure at MA 11, lfqFitCurves at the true parameters", async () => {
  const pf = await loadParrotfish();
  const a = analyse(pf, DATA, {
    ...WORKSPACE_DEFAULTS,
    ma: "11",
    curveSource: "entered",
    entered: TRUE_PAR,
  });
  const expected = rcounts11
    .trim()
    .split("\n")
    .slice(1)
    .flatMap((row) => row.split(",").slice(1).map(Number));
  expect(Array.from(a.restructured?.rcounts.data ?? [])).toEqual(expected); // bit for bit
  expect(a.restructured?.asp).toBe(record(summary11).ASP);
  expect(a.fit?.fESP).toBe(record(fitScores).fESP);
  // The curves' points, as R's Lt.
  const lt = fitLt
    .trim()
    .split("\n")
    .slice(1)
    .map((row) => row.split(",").map(Number));
  expect(a.fit?.curves.t.length).toBe(lt.length);
  lt.forEach(([t, L], k) => {
    expect(a.fit?.curves.t[k]).toBe(t);
    expect(a.fit?.curves.Lt[k]).toBeCloseTo(L as number, 12);
  });
  // One line per cohort with points, from the package's VBGF, starting at the plot's left edge.
  expect(a.lines.length).toBe(new Set(a.fit?.curves.cohort).size);
  for (const line of a.lines) expect(line.L.every((L) => L >= 0 && L < 80)).toBe(true);
});

test("the rail: MA, addl.sqrt and the entered curves update the readouts and the plot", async () => {
  await open();
  // TropFishR's defaults: MA 5, addl.sqrt off, no curves.
  expect((page.getByRole("textbox", { name: /^MA/ }).element() as HTMLInputElement).value).toBe(
    "5",
  );
  for (let i = 0; i < 3; i++)
    await userEvent.click(page.getByRole("button", { name: "MA up by 2" }));
  await until(() => text().includes(`ASP available peaks${fixed(record(summary11).ASP, 2)}`));
  expect(text()).toContain("lfqRestructure, MA 11");
  for (let i = 0; i < 2; i++)
    await userEvent.click(page.getByRole("button", { name: "MA up by 2" }));
  await until(() => text().includes(`ASP available peaks${fixed(record(summary15).ASP, 2)}`));
  await userEvent.fill(page.getByRole("textbox", { name: /^MA/ }), "11");

  await userEvent.click(page.getByRole("button", { name: "Entered" }));
  expect(text()).toContain("to draw the curves.");
  await userEvent.fill(page.getByRole("textbox", { name: /^Linf/ }), "80");
  await userEvent.fill(page.getByRole("textbox", { name: /^K/ }), "0.5");
  await userEvent.fill(page.getByRole("textbox", { name: /^t_anchor/ }), "0.25");
  expect(text()).toContain("About 2 Apr");
  await userEvent.click(page.getByRole("checkbox", { name: /Seasonal growth/ }));
  await userEvent.fill(page.getByRole("textbox", { name: /^C/ }), "0.75");
  await userEvent.fill(page.getByRole("textbox", { name: /^ts/ }), "0.5");
  await until(() => text().includes("Rn score of these curves0.453"));
  expect(text()).toContain("Entered curves: Linf 80, K 0.5, t_anchor 0.25, C 0.75, ts 0.5");
  expect(text()).toContain("their score is Rn 0.453");
  expect(text()).toContain("with the curves you entered");
  await until(() => plot()?._fullData?.filter((d) => d.type === "scatter").length === 3);
  expect(plot()?.getAttribute("aria-label")).toContain(
    "Growth curves entered: Linf 80, K 0.5, t_anchor 0.25, C 0.75, ts 0.5; Rn 0.453.",
  );

  await userEvent.click(page.getByRole("checkbox", { name: /addl\.sqrt/ }));
  await until(() => text().includes("MA 11, addl.sqrt"));
});

test("an MA the core cannot take: its message, at the field", async () => {
  await open({ ma: "11" });
  await userEvent.fill(page.getByRole("textbox", { name: /^MA/ }), "4");
  const alert = await until(() => document.querySelector("[role='alert']"));
  expect(alert.textContent).toContain("MA must be an odd integer of at least 1, got 4");
  expect(page.getByRole("textbox", { name: /^MA/ }).element().getAttribute("aria-invalid")).toBe(
    "true",
  );
});

test("bars: one per non-zero score, positive to the left; hover outlines the bar in the focus colour", async () => {
  await open({ ma: "11" });
  const el = await until(() => plot());
  const bars = await until(() => el._fullData?.find((d) => d.type === "bar"));
  const nonZero = rcounts11
    .trim()
    .split("\n")
    .slice(1)
    .flatMap((row) => row.split(",").slice(1).map(Number))
    .filter((v) => v !== 0).length;
  expect(bars.base).toHaveLength(nonZero);
  expect(el.querySelectorAll(".barlayer .point")).toHaveLength(nonZero);

  // The pointer over the widest bar.
  const widest = [...el.querySelectorAll<SVGPathElement>(".barlayer .point path")].reduce((a, b) =>
    b.getBoundingClientRect().width > a.getBoundingClientRect().width ? b : a,
  );
  // Plotly reads the pointer on its drag layer, over the bars.
  const drag = el.querySelector(".nsewdrag") as SVGRectElement;
  const bar = widest.getBoundingClientRect();
  const layer = drag.getBoundingClientRect();
  await userEvent.hover(drag, {
    position: {
      x: bar.left + bar.width / 2 - layer.left,
      y: bar.top + bar.height / 2 - layer.top,
    },
  });
  const shapes = await until(() => (el._fullLayout?.shapes?.length ? el._fullLayout.shapes : null));
  expect(shapes[0]?.line.color).toBe("#1d5fd6"); // --color-focus, light
});

test("Show, Style and Table switch the view; the table holds the plotted matrix", async () => {
  await open({ ma: "11" });
  await userEvent.click(page.getByRole("button", { name: "Heatmap" }));
  await until(() => plot()?._fullData?.[0]?.type === "heatmap" && plot()?._fullData?.length === 1);
  expect(text()).toContain("−1 … 0 … +1 (scaled to the largest)");
  await userEvent.click(page.getByRole("button", { name: "Counts" }));
  expect(text()).toContain("the counts as read");
  await userEvent.click(page.getByRole("button", { name: "Bars" }));
  expect(text()).toContain("Count (catch)");
  expect(
    (page.getByRole("checkbox", { name: "Shading" }).element() as HTMLInputElement).disabled,
  ).toBe(true);
  await userEvent.click(page.getByRole("button", { name: "Table" }));
  // The plot's table view (section 4's bounds are a table too).
  const table = await until(() =>
    document.querySelector("[aria-labelledby='lfq-table-title'] table"),
  );
  expect(table.querySelectorAll("tbody tr")).toHaveLength(72);
  expect(table.querySelectorAll("thead th")).toHaveLength(26);
  expect(text()).toContain("Counts by length class and sample");
});

describe.each(["light", "dark"] as const)("%s theme", (theme) => {
  test("axe finds nothing on the workspace with curves, in each view, with the table", async () => {
    chooseTheme(theme);
    await open({ ma: "11", curveSource: "entered", entered: TRUE_PAR, table: true });
    await until(() => text().includes("Rn score of these curves0.453"));
    for (const view of [{}, { style: "heatmap" as const }, { show: "counts" as const }]) {
      await act(async () => useWorkspaceStore.getState().set(view));
      const result = await axe.run(document, {
        runOnly: {
          type: "tag",
          values: ["wcag2a", "wcag2aa", "wcag21a", "wcag21aa", "best-practice"],
        },
      });
      expect(result.passes.map((rule) => rule.id)).toContain("color-contrast");
      expect(
        result.violations.map(
          (v) => `${v.id}: ${v.nodes.map((n) => n.target.join(" ")).join(", ")}`,
        ),
      ).toEqual([]);
    }
  });
});
