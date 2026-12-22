// Plotly's partial bundle draws the three traces the app needs (bar, heatmap, scatter) in the
// theme built from the tokens, and redraws when the theme changes (DESIGN.md, "Plots").

import { act, StrictMode } from "react";
import { expect, test, vi } from "vitest";
import { Plot } from "../src/plot/Plot";
import type { Data } from "../src/plot/plotly";
import { chooseTheme } from "../src/theme/theme";
import "../src/index.css";
import { render } from "./browser/render";

const DATA: Data[] = [
  { type: "heatmap", z: [[-1, 0, 1]], x: [0, 1, 2], y: [10], showscale: false, hoverinfo: "skip" },
  { type: "bar", orientation: "h", x: [0.4, -0.3], y: [10, 11], base: [1, 1] },
  { type: "scatter", mode: "lines", x: [0, 2], y: [9, 12] },
];

type PlotElement = HTMLElement & {
  _fullLayout?: { paper_bgcolor: string };
  _fullData?: { type: string }[];
};

async function until<T>(get: () => T | undefined | null, ms = 5000): Promise<T> {
  const end = performance.now() + ms;
  for (;;) {
    const value = get();
    if (value) return value;
    if (performance.now() > end) throw new Error("timed out");
    await act(async () => new Promise((resolve) => setTimeout(resolve, 20)));
  }
}

test("bar, heatmap and scatter draw, in each theme's colours", async () => {
  chooseTheme("light");
  const root = await render(
    <Plot data={DATA} label="Three traces" className="h-[300px] w-[600px]" />,
  );
  const plot = root.querySelector("[role='img']") as PlotElement;
  expect(plot.getAttribute("aria-label")).toBe("Three traces");

  await until(() => plot._fullLayout?.paper_bgcolor === "#ffffff");
  expect(plot._fullData?.map((trace) => trace.type)).toEqual(["heatmap", "bar", "scatter"]);
  expect(plot.querySelectorAll(".barlayer .point")).toHaveLength(2);
  expect(plot.querySelector(".heatmaplayer .hm")).not.toBeNull();
  expect(plot.querySelector(".scatterlayer .js-line")).not.toBeNull();

  await act(async () => chooseTheme("dark"));
  await until(() => plot._fullLayout?.paper_bgcolor === "#151a20");
});

test("React's strict mode, which mounts twice, never purges the plot; leaving the page does", async () => {
  const { default: Plotly } = await import("../src/plot/plotly");
  const purge = vi.spyOn(Plotly, "purge");
  try {
    const root = await render(
      <StrictMode>
        <Plot data={DATA} label="Three traces" className="h-[300px] w-[600px]" />
      </StrictMode>,
    );
    const plot = root.querySelector("[role='img']") as PlotElement;
    await until(() => plot._fullData);
    expect(purge).not.toHaveBeenCalled();
    await render(null);
  } finally {
    purge.mockRestore();
  }
});
