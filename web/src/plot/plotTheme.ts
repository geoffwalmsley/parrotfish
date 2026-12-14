// The one Plotly theme (DESIGN.md, "The Plotly theme"): every plot's layout and config, built
// from the colour tokens at render time and rebuilt when the theme changes (src/plot/Plot.tsx).
// A plot's own layout (its axes' ranges, ticks and titles) is merged over it with themedLayout.

import type { Config, Layout } from "./plotly";

/** Reads a token's value as the page has it now (the theme in use). */
export type TokenReader = (name: string) => string;

/** The tokens' values on <html>, where tokens.css puts them. */
export function readToken(name: string): string {
  return getComputedStyle(document.documentElement).getPropertyValue(name).trim();
}

const FONT_FAMILY = "system-ui, -apple-system, 'Segoe UI', Roboto, 'Noto Sans', sans-serif";

/** The theme's layout: DESIGN.md's object, from the tokens `t` reads. */
export function plotLayout(t: TokenReader = readToken): Partial<Layout> {
  return {
    font: { family: FONT_FAMILY, size: 12, color: t("--color-text") },
    paper_bgcolor: t("--color-surface"),
    plot_bgcolor: t("--color-surface"),
    margin: { l: 52, r: 14, t: 10, b: 46 },
    showlegend: false, // the legend is HTML, under the plot
    xaxis: {
      showgrid: false,
      zeroline: false,
      mirror: true,
      showline: true,
      linecolor: t("--color-border-strong"),
      ticks: "outside",
      tickcolor: t("--color-border-strong"),
      tickfont: { size: 11, color: t("--color-text-muted") },
    },
    yaxis: {
      gridcolor: t("--plot-grid"),
      zeroline: false,
      mirror: true,
      showline: true,
      linecolor: t("--color-border-strong"),
      tickfont: { size: 11, color: t("--color-text-muted") },
      title: { text: "Length (cm)", font: { size: 12, color: t("--color-text-muted") } },
    },
    hoverlabel: {
      bgcolor: t("--color-surface"),
      bordercolor: t("--color-border-strong"),
      font: { size: 12, color: t("--color-text") },
    },
  };
}

/** The theme's config: no mode bar (the toolbar is the app's), no zoom by scrolling. */
export const PLOT_CONFIG: Partial<Config> = {
  displayModeBar: false,
  displaylogo: false,
  responsive: true,
  scrollZoom: false,
};

type Axis = NonNullable<Layout["xaxis"]>;

/**
 * A plot's layout over the theme's: its own keys win, and its `xaxis` and `yaxis` are merged
 * with the theme's (one level deep), so a plot sets its ranges and titles and keeps the theme's
 * lines, ticks and fonts.
 */
export function themedLayout(
  own: Partial<Layout> = {},
  t: TokenReader = readToken,
): Partial<Layout> {
  const theme = plotLayout(t);
  return {
    ...theme,
    ...own,
    xaxis: { ...theme.xaxis, ...own.xaxis } as Axis,
    yaxis: { ...theme.yaxis, ...own.yaxis } as Axis,
  };
}
