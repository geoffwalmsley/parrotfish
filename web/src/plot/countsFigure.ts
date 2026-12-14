// The counts plot of the load page's check (DESIGN.md, Plots: `plot.lfq(lfq, Fname = "catch")`,
// without the shading): one horizontal bar per length class and sample, to the left of the
// sample's date, the longest bar half the shortest gap between samples (`hist.sc = 0.5`), as
// TropFishR's plot.lfq.R draws them. The dates' positions are the package's
// (`LfqData.yearDecimals()`, R's `date2yeardec`); the rest is display arithmetic: bar lengths,
// axis ranges and ticks.

import type { LfqArrays } from "parrotfish-wasm";
import { formatAsRead, formatCount } from "../data/check";
import type { Data, Layout } from "./plotly";
import type { TokenReader } from "./plotTheme";

/** R's `date2yeardec` of a `YYYY-MM-DD` date, for the axis's ticks only (display). */
export function tickYear(date: string): number {
  const [y, m, d] = date.split("-").map(Number) as [number, number, number];
  const leap = (y % 4 === 0 && y % 100 !== 0) || y % 400 === 0;
  const yday = (Date.UTC(y, m - 1, d) - Date.UTC(y, 0, 1)) / 86_400_000;
  return y + (yday * 86400) / ((leap ? 366 : 365) * 86400);
}

const MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"];

/**
 * Ticks at the first of the months in `[from, to]` (decimal years): every month, or every 3, 6
 * or 12 as the span grows; months as `Jan`, with the year under January and under the first
 * tick (TropFishR's `date.axis = "traditional"`).
 */
export function monthTicks(from: number, to: number): { tickvals: number[]; ticktext: string[] } {
  const months = (to - from) * 12;
  const every = months <= 8 ? 1 : months <= 36 ? 3 : months <= 72 ? 6 : 12;
  const tickvals: number[] = [];
  const ticktext: string[] = [];
  let y = Math.floor(from);
  let m = 0;
  while (y + m / 12 <= to + 1) {
    const date = `${y}-${String(m + 1).padStart(2, "0")}-01`;
    const at = tickYear(date);
    if (at >= from && at <= to) {
      const first = tickvals.length === 0;
      tickvals.push(at);
      ticktext.push(m === 0 || first ? `${MONTHS[m]}<br>${y}` : (MONTHS[m] as string));
    }
    m += every;
    if (m >= 12) {
      y += Math.floor(m / 12);
      m %= 12;
    }
  }
  return { tickvals, ticktext };
}

/** The lower and upper limits of each length class: plot.lfq.R's `bin.lower` and `bin.upper`. */
export function classLimits(mids: ArrayLike<number>): { lower: number[]; upper: number[] } {
  const n = mids.length;
  const width: number[] = [];
  for (let i = 1; i < n; i++) width.push((mids[i] as number) - (mids[i - 1] as number));
  const w = width.length ? width : [1]; // one class: a width of 1, for drawing only
  const lower: number[] = [];
  const upper: number[] = [];
  for (let i = 0; i < n; i++) {
    const below = i === 0 ? (w[0] as number) : (w[i - 1] as number);
    const above = i < w.length ? (w[i] as number) : (w[w.length - 1] as number);
    lower.push((mids[i] as number) - below / 2);
    upper.push((mids[i] as number) + above / 2);
  }
  return { lower, upper };
}

export interface CountsFigure {
  data: Data[];
  layout: Partial<Layout>;
}

/** The counts plot's traces and layout, in the theme's colours. */
export function countsFigure(
  lfq: LfqArrays,
  /** The samples' dates as decimal years, from the package. */
  years: readonly number[],
  unit: string,
  t: TokenReader,
): CountsFigure {
  const [rows, cols] = lfq.catch.shape;
  const sorted = [...years].sort((a, b) => a - b);
  const gaps = sorted
    .slice(1)
    .map((y, i) => y - (sorted[i] as number))
    .filter((g) => g > 0);
  // plot.lfq.R: sc <- min(diff(dates)) * hist.sc / max(abs(catch)), with hist.sc = 0.5.
  const minGap = gaps.length ? Math.min(...gaps) : 1 / 12;
  let max = 0;
  for (const v of lfq.catch.data) if (!Number.isNaN(v) && Math.abs(v) > max) max = Math.abs(v);
  const sc = max > 0 ? (minGap * 0.5) / max : 0;

  const { lower, upper } = classLimits(lfq.midLengths);
  const x: number[] = [];
  const base: number[] = [];
  const y: number[] = [];
  const width: number[] = [];
  const customdata: [string, string, string][] = [];
  for (let j = 0; j < cols; j++) {
    for (let i = 0; i < rows; i++) {
      const v = lfq.catch.data[i * cols + j] as number;
      if (Number.isNaN(v) || v === 0) continue;
      x.push(-v * sc);
      base.push(years[j] as number);
      y.push(((lower[i] as number) + (upper[i] as number)) / 2);
      width.push((upper[i] as number) - (lower[i] as number));
      customdata.push([
        lfq.dates[j] as string,
        formatAsRead(lfq.midLengths[i] as number),
        formatCount(v),
      ]);
    }
  }

  const from = (sorted[0] ?? 0) - minGap / 2;
  const to = (sorted[sorted.length - 1] ?? 0) + minGap / 2;
  const { tickvals, ticktext } = monthTicks(from, to);
  const border = t("--color-border-strong");

  return {
    data: [
      {
        type: "bar",
        orientation: "h",
        x,
        base,
        y,
        width,
        customdata,
        marker: { color: t("--plot-count"), line: { width: 0 } },
        hovertemplate: `%{customdata[0]}<br>%{customdata[1]} ${unit}: %{customdata[2]}<extra></extra>`,
      } as Data,
    ],
    layout: {
      bargap: 0,
      xaxis: { range: [from, to], tickvals, ticktext, tickmode: "array" },
      yaxis: {
        range: [lower[0] ?? 0, upper[upper.length - 1] ?? 1],
        title: { text: `Length (${unit})`, font: { size: 12, color: t("--color-text-muted") } },
      },
      shapes: years.map((year) => ({
        type: "line",
        xref: "x",
        yref: "paper",
        x0: year,
        x1: year,
        y0: 0,
        y1: 1,
        line: { color: border, width: 1 },
        layer: "below",
      })),
    },
  };
}
