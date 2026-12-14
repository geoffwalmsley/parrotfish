// TropFishR's plot.lfq as Plotly traces (DESIGN.md, "Plots"; R/plot.lfq.R at the pinned commit):
// one horizontal `bar` trace on a numeric time axis (the package's decimal years), a sample's
// bar for each length class starting at the sample's date, positive values to the left and
// negative to the right (`dates[i] - score.sc[j]`), the longest half the shortest gap between
// samples (`hist.sc = 0.5`); the shading under it, `image()` of the same matrix with
// `zlim = c(-1, 1) * max(abs(catch))`; the growth curves on top. Or, as Style: Heatmap, a cell
// per sample and length class on the diverging scale. Display arithmetic only: positions, bar
// lengths on screen, axis ticks. The values plotted come from the package.

import type { Matrix } from "parrotfish-wasm";
import type { CurveLine } from "../app/analysis";
import { fixed, grouped, monthName, plain } from "../app/format";
import type { PlotShow, PlotStyle } from "../app/workspace";
import type { Data, Layout } from "./plotly";
import type { TokenReader } from "./plotTheme";

/** `hist.sc`: the longest bar is this fraction of the shortest gap between samples. */
export const HIST_SC = 0.5;

export interface LfqPlotInput {
  midLengths: Float64Array;
  /** The sampling dates, `YYYY-MM-DD`. */
  dates: readonly string[];
  /** The dates as decimal years, from the package (`date2yeardec`). */
  yearDecimals: Float64Array;
  /** `catch`: the counts read. */
  counts: Matrix;
  /** `rcounts`: the restructured scores, when restructured. */
  scores: Matrix | null;
  show: PlotShow;
  style: PlotStyle;
  shading: boolean;
  lines: readonly CurveLine[];
  /** The length unit, a label only. */
  unit: string;
  /** The plot area's width in pixels, to space the month labels. */
  width: number;
}

/** Where a sample and length class are on the plot, for the hover outline. */
export interface Cell {
  sample: number;
  length: number;
}

export interface LfqFigure {
  data: Data[];
  layout: Partial<Layout>;
  /** The bar trace's points, in order: which cell each bar is. */
  bars: Cell[];
  /** The index of the hoverable trace (the bars, or the heatmap), or -1. */
  hoverTrace: number;
  /** The rectangle to outline for a cell, in data coordinates. */
  outline: (cell: Cell) => { x0: number; x1: number; y0: number; y1: number };
  /** The sample columns in time order (the heatmap's columns). */
  order: number[];
}

/** R's `bin.lower` and `bin.upper`: each class's edges, half the gaps to its neighbours. */
export function binEdges(mids: Float64Array): { lower: number[]; upper: number[] } {
  const n = mids.length;
  const width = (j: number) => (mids[j + 1] as number) - (mids[j] as number);
  // bin.width <- diff(classes); c(bin.width[1], bin.width) below, c(bin.width, last) above.
  const fallback = 1;
  const lower: number[] = [];
  const upper: number[] = [];
  for (let j = 0; j < n; j++) {
    const below = n > 1 ? width(Math.max(j - 1, 0)) : fallback;
    const above = n > 1 ? width(Math.min(j, n - 2)) : fallback;
    lower.push((mids[j] as number) - below / 2);
    upper.push((mids[j] as number) + above / 2);
  }
  return { lower, upper };
}

/** The columns in time order, and the shortest positive gap between samples (in years). */
export function sampleOrder(yearDecimals: Float64Array): { order: number[]; minGap: number } {
  const order = Array.from(yearDecimals.keys()).sort(
    (a, b) => (yearDecimals[a] as number) - (yearDecimals[b] as number),
  );
  let minGap = Infinity;
  for (let k = 1; k < order.length; k++) {
    const gap =
      (yearDecimals[order[k] as number] as number) -
      (yearDecimals[order[k - 1] as number] as number);
    if (gap > 0 && gap < minGap) minGap = gap;
  }
  return { order, minGap: Number.isFinite(minGap) ? minGap : 1 / 12 };
}

/** The largest absolute value of a matrix, missing values left out (1 if there is none). */
export function maxAbs(m: Matrix): number {
  let max = 0;
  for (const v of m.data) if (Math.abs(v) > max) max = Math.abs(v);
  return max > 0 ? max : 1;
}

/** The decimal year of a date, as `date2yeardec` computes it: for the axis ticks only. */
export function yearDecimalOf(year: number, month: number, day = 1): number {
  const leap = (year % 4 === 0 && year % 100 !== 0) || year % 400 === 0;
  const yday = Math.round((Date.UTC(year, month, day) - Date.UTC(year, 0, 1)) / 86_400_000);
  return year + yday / (365 + (leap ? 1 : 0));
}

/**
 * The time axis as `date.axis = "traditional"`: a tick at the first of each month, labelled with
 * the month (every third when the months are narrower than 34px), and the year under January
 * and under the first tick.
 */
export function monthTicks(
  x0: number,
  x1: number,
  width: number,
): { tickvals: number[]; ticktext: string[] } {
  let year = Math.floor(x0);
  let month = 0;
  while (yearDecimalOf(year, month) < x0) {
    month++;
    if (month === 12) {
      month = 0;
      year++;
    }
  }
  const ticks: { at: number; year: number; month: number }[] = [];
  for (let at = yearDecimalOf(year, month); at <= x1; at = yearDecimalOf(year, month)) {
    ticks.push({ at, year, month });
    month++;
    if (month === 12) {
      month = 0;
      year++;
    }
  }
  const every = width / Math.max(ticks.length, 1) > 34 ? 1 : 3;
  return {
    tickvals: ticks.map((t) => t.at),
    ticktext: ticks.map((t, k) => {
      const label = t.month % every === 0 ? monthName(t.month) : "";
      const withYear = t.month === 0 || k === 0;
      return withYear ? `${label}<br><b>${t.year}</b>` : label;
    }),
  };
}

function value(m: Matrix, length: number, sample: number): number {
  return m.data[length * (m.shape[1] as number) + sample] as number;
}

/** The tooltip of a cell: the date, the length, the count and the score. */
function tooltip(input: LfqPlotInput, cell: Cell): string {
  const { sample, length } = cell;
  const date = input.dates[sample] ?? "";
  const count = value(input.counts, length, sample);
  const rows = [
    `<span style="font-family:ui-monospace,'SF Mono',Menlo,Consolas,monospace;font-weight:600">${date}</span>`,
    `Length  ${plain(input.midLengths[length] as number)} ${input.unit}`,
    `Count  ${grouped(count)}`,
  ];
  if (input.scores) rows.push(`Score  ${fixed(value(input.scores, length, sample), 3, true)}`);
  return rows.join("<br>");
}

/**
 * The heatmap's scale (DESIGN.md, "Colour"): seven steps of `--plot-div-*`, symmetric about zero
 * for the scores (a third of the largest absolute score each), zero and three steps up for the
 * counts. Zero has its own colour, the scale's middle.
 */
export function heatmapScale(t: TokenReader, symmetric: boolean): [number, string][] {
  const c = (step: string) => t(`--plot-div-${step}`);
  const zero = 1e-9;
  const band = (from: number, to: number, colour: string): [number, string][] => [
    [from, colour],
    [to, colour],
  ];
  if (!symmetric) {
    return [
      ...band(0, zero, c("0")),
      ...band(zero, 1 / 3, c("p1")),
      ...band(1 / 3, 2 / 3, c("p2")),
      ...band(2 / 3, 1, c("p3")),
    ];
  }
  return [
    ...band(0, 1 / 6, c("n3")),
    ...band(1 / 6, 2 / 6, c("n2")),
    ...band(2 / 6, 0.5 - zero, c("n1")),
    ...band(0.5 - zero, 0.5 + zero, c("0")),
    ...band(0.5 + zero, 4 / 6, c("p1")),
    ...band(4 / 6, 5 / 6, c("p2")),
    ...band(5 / 6, 1, c("p3")),
  ];
}

/** The figure: traces and layout over the theme's (`themedLayout`). */
export function lfqFigure(input: LfqPlotInput, t: TokenReader): LfqFigure {
  const { midLengths, yearDecimals } = input;
  const matrix = input.show === "scores" && input.scores ? input.scores : input.counts;
  const isScores = matrix === input.scores;
  const { lower, upper } = binEdges(midLengths);
  const { order, minGap } = sampleOrder(yearDecimals);
  const xs = order.map((i) => yearDecimals[i] as number);
  const firstGap = xs.length > 1 ? (xs[1] as number) - (xs[0] as number) : minGap;
  const lastGap =
    xs.length > 1 ? (xs[xs.length - 1] as number) - (xs[xs.length - 2] as number) : minGap;
  const x0 = (xs[0] ?? 0) - firstGap / 2;
  const x1 = (xs[xs.length - 1] ?? 0) + lastGap / 2;
  const y0 = lower[0] ?? 0;
  const y1 = upper[upper.length - 1] ?? 1;
  const max = maxAbs(matrix);
  const nLengths = midLengths.length;

  const data: Data[] = [];
  const bars: Cell[] = [];
  let hoverTrace = -1;

  // z in time order, one row per length class (Plotly's heatmap: z[row][column]).
  const z = () => Array.from({ length: nLengths }, (_, j) => order.map((i) => value(matrix, j, i)));
  const texts = () =>
    Array.from({ length: nLengths }, (_, j) =>
      order.map((i) => tooltip(input, { sample: i, length: j })),
    );

  if (input.style === "heatmap") {
    const colorscale = heatmapScale(t, isScores);
    hoverTrace = data.length;
    data.push({
      type: "heatmap",
      x: xs,
      y: Array.from(midLengths),
      z: z(),
      zmin: isScores ? -max : 0,
      zmax: max,
      colorscale,
      showscale: false,
      text: texts() as unknown as string[],
      hovertemplate: "%{text}<extra></extra>",
      xgap: 0,
      ygap: 0,
    } as Data);
  } else {
    if (isScores && input.shading) {
      data.push({
        type: "heatmap",
        x: xs,
        y: Array.from(midLengths),
        z: z(),
        zmin: -max,
        zmax: max,
        colorscale: [
          [0, t("--plot-shade-negative")],
          [0.5, t("--color-surface")],
          [1, t("--plot-shade-positive")],
        ],
        showscale: false,
        hoverinfo: "skip",
      } as Data);
    }
    const sc = (minGap * HIST_SC) / max;
    const base: number[] = [];
    const x: number[] = [];
    const y: number[] = [];
    const offset: number[] = [];
    const width: number[] = [];
    const fill: string[] = [];
    const text: string[] = [];
    const positive = t(isScores ? "--plot-positive" : "--plot-count");
    const negative = t("--color-surface");
    for (const i of order) {
      for (let j = 0; j < nLengths; j++) {
        const v = value(matrix, j, i);
        if (Number.isNaN(v) || v === 0) continue;
        bars.push({ sample: i, length: j });
        base.push(yearDecimals[i] as number);
        x.push(-v * sc);
        y.push(midLengths[j] as number);
        offset.push((lower[j] as number) - (midLengths[j] as number));
        width.push((upper[j] as number) - (lower[j] as number));
        fill.push(v > 0 ? positive : negative);
        text.push(tooltip(input, { sample: i, length: j }));
      }
    }
    hoverTrace = data.length;
    data.push({
      type: "bar",
      orientation: "h",
      base,
      x,
      y,
      offset,
      width,
      marker: {
        color: fill,
        line: { color: isScores ? t("--plot-negative-edge") : t("--plot-count"), width: 0.8 },
      },
      text,
      textposition: "none",
      hovertemplate: "%{text}<extra></extra>",
    } as Data);
    // A thin line at each sample's date.
    data.push({
      type: "scatter",
      mode: "lines",
      x: xs.flatMap((d) => [d, d, null]),
      y: xs.flatMap(() => [y0, y1, null]),
      line: { color: t("--color-border-strong"), width: 0.6 },
      hoverinfo: "skip",
    } as Data);
  }

  if (input.lines.length > 0) {
    const lx: (number | null)[] = [];
    const ly: (number | null)[] = [];
    for (const line of input.lines) {
      lx.push(...line.t, null);
      ly.push(...line.L, null);
    }
    const curve = input.style === "heatmap" ? t("--color-text") : t("--plot-curve");
    for (const [colour, w] of [
      [t("--color-surface"), 5],
      [curve, 2.2],
    ] as const) {
      data.push({
        type: "scatter",
        mode: "lines",
        x: lx,
        y: ly,
        line: { color: colour, width: w },
        hoverinfo: "skip",
        connectgaps: false,
      } as Data);
    }
  }

  // The cells' x edges: halfway between samples, as image() draws them.
  const edges = [x0, ...xs.slice(1).map((x, k) => ((xs[k] as number) + x) / 2), x1];
  const column = new Map(order.map((i, k) => [i, k]));
  const outline = (cell: Cell) => {
    const k = column.get(cell.sample) ?? 0;
    const y = { y0: lower[cell.length] as number, y1: upper[cell.length] as number };
    if (input.style === "heatmap")
      return { x0: edges[k] as number, x1: edges[k + 1] as number, ...y };
    const at = yearDecimals[cell.sample] as number;
    const end = at - value(matrix, cell.length, cell.sample) * ((minGap * HIST_SC) / max);
    return { x0: Math.min(at, end), x1: Math.max(at, end), ...y };
  };

  const ticks = monthTicks(x0, x1, input.width);
  const layout: Partial<Layout> = {
    barmode: "overlay",
    hovermode: "closest",
    margin: { l: 52, r: 14, t: 10, b: 50 },
    xaxis: {
      range: [x0, x1],
      tickmode: "array",
      tickvals: ticks.tickvals,
      ticktext: ticks.ticktext,
      tickangle: 0,
      fixedrange: true,
    },
    yaxis: {
      range: [y0, y1],
      fixedrange: true,
      title: { text: `Length (${input.unit})`, font: { size: 12, color: t("--color-text-muted") } },
    },
  };
  return { data, layout, bars, hoverTrace, outline, order };
}
