// The Plotly theme comes from the tokens (DESIGN.md, "The Plotly theme").

import { expect, test } from "vitest";
import { PLOT_CONFIG, plotLayout, themedLayout } from "../src/plot/plotTheme.ts";

const reader = (name: string) => `value of ${name}`;

test("the layout's colours are the tokens'", () => {
  const layout = plotLayout(reader);
  expect(layout.paper_bgcolor).toBe("value of --color-surface");
  expect(layout.plot_bgcolor).toBe("value of --color-surface");
  expect(layout.font?.color).toBe("value of --color-text");
  expect(layout.xaxis?.linecolor).toBe("value of --color-border-strong");
  expect(layout.yaxis?.gridcolor).toBe("value of --plot-grid");
  expect(layout.xaxis?.tickfont?.color).toBe("value of --color-text-muted");
  expect(layout.hoverlabel?.bordercolor).toBe("value of --color-border-strong");
  expect(layout.showlegend).toBe(false);
});

test("no mode bar, no zoom by scrolling", () => {
  expect(PLOT_CONFIG).toMatchObject({ displayModeBar: false, scrollZoom: false });
});

test("a plot's axes are merged over the theme's", () => {
  const layout = themedLayout({ xaxis: { range: [0, 1] }, height: 300 }, reader);
  expect(layout.height).toBe(300);
  expect(layout.xaxis?.range).toEqual([0, 1]);
  expect(layout.xaxis?.linecolor).toBe("value of --color-border-strong");
  expect(layout.yaxis?.gridcolor).toBe("value of --plot-grid");
});
