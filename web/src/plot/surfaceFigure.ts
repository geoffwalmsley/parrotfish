// ELEFAN's score surface and K-scan (DESIGN.md, "Plots"; board docs/design/surface.html; #108,
// #129): TropFishR's `image()` of `score_mat` over `Linf` and `K` as a viridis heatmap in nine
// steps, `K` on a log axis, the best cell marked ✕ and a cell chosen marked ◇; with `Linf_fix`,
// the K-scan, `Rn` over `K` as a line. The scores, the grid, each cell's `t_anchor` and the best
// cell are the package's (`RsaFit`); this only places them (the axes, the scale's nine steps,
// the ticks) and writes their hover text.

import type { Matrix, RsaFit } from "parrotfish-wasm";
import { fixed } from "../app/format";
import type { Data, Layout } from "./plotly";
import { BEST_CELL, hoverHead, type TokenReader, VIRIDIS } from "./plotTheme";

/** What the figure needs of a fit. */
export type SurfaceFit = Pick<
  RsaFit,
  "scoreMat" | "linfs" | "ks" | "best" | "tAnchorMat" | "RnMax" | "linfNames" | "kNames"
>;

export interface SurfaceFigure {
  data: Data[];
  layout: Partial<Layout>;
}

/** A matrix's value in row `i` (a `K`) and column `j` (a `Linf`): `Matrix` is row-major. */
export function cellAt(m: Matrix, i: number, j: number): number {
  return m.data[i * m.shape[1] + j] as number;
}

/**
 * Viridis in nine equal steps (the board's `min(8, int(v / vmax * 9))`), as a Plotly colour
 * scale: each colour holds over its ninth.
 */
export function viridisSteps(): [number, string][] {
  const scale: [number, string][] = [];
  VIRIDIS.forEach((colour, b) => {
    scale.push([b / VIRIDIS.length, colour], [(b + 1) / VIRIDIS.length, colour]);
  });
  return scale;
}

/**
 * Tick values for a log axis over [lo, hi]: 1, 2 and 5 times the powers of ten in it (0.1, 0.2,
 * 0.5, 1, ...), or every multiple (0.3, 0.4, ...) when those are fewer than three; and an end of
 * the range that is well beyond the last of them, to 2 significant digits (the board's 4, above
 * 2). Empty when the range has no such value: Plotly then chooses.
 */
export function logTicks(lo: number, hi: number): number[] {
  if (!(lo > 0 && hi >= lo && Number.isFinite(hi))) return [];
  const within = (multiples: readonly number[]) => {
    const ticks: number[] = [];
    for (let e = Math.floor(Math.log10(lo)); e <= Math.ceil(Math.log10(hi)); e++) {
      for (const m of multiples) {
        const v = Number(`${m}e${e}`);
        if (v >= lo * 0.999 && v <= hi * 1.001) ticks.push(v);
      }
    }
    return ticks;
  };
  const coarse = within([1, 2, 5]);
  const ticks = coarse.length >= 3 ? coarse : within([1, 2, 3, 4, 5, 6, 7, 8, 9]);
  const first = ticks[0];
  const last = ticks[ticks.length - 1];
  if (first === undefined || last === undefined) return ticks;
  const end = (v: number) => Number(v.toPrecision(2));
  if (first / lo >= 1.5) ticks.unshift(end(lo));
  if (hi / last >= 1.5) ticks.push(end(hi));
  return ticks;
}

/** The K axis's title, the board's. */
const K_TITLE = "K (per year, log scale)";

/** A cell's hover text: the board's tooltip, by DESIGN.md's number rules. */
function hoverText(fit: SurfaceFit, i: number, j: number, kscan: boolean): string {
  const k = `K ${fixed(fit.ks[i] as number, 3)}`;
  const where = hoverHead(kscan ? k : `Linf ${fixed(fit.linfs[j] as number, 2)} · ${k}`);
  const score = cellAt(fit.scoreMat, i, j);
  if (Number.isNaN(score)) return `${where}<br>not scored`;
  return `${where}<br>Rn ${fixed(score, 3)}<br>t_anchor ${fixed(cellAt(fit.tAnchorMat, i, j), 3)}`;
}

/** The K axis: a log axis, with its ticks when the range has some. */
function kAxis(ks: readonly number[], muted: { size: number; color: string }) {
  const positive = ks.filter((k) => k > 0);
  const ticks = logTicks(Math.min(...positive), Math.max(...positive));
  return {
    type: "log" as const,
    title: { text: K_TITLE, font: muted },
    ...(ticks.length > 0 ? { tickvals: ticks, ticktext: ticks.map(String) } : {}),
  };
}

/**
 * The edges of a heatmap's cells along one axis, one more than the values: each cell reaches
 * half-way to its neighbour (on the log axis, half-way in log), and a single cell is as wide as
 * a step of TropFishR's default (1 for `Linf`, a tenth of a decade for `K`). Given to Plotly as
 * the heatmap's coordinates and as the axis's range, so that a grid of one row or column is
 * drawn and the best cell's mark at the grid's edge does not widen the axis. Undefined for
 * values that are not in order (a grid from a value to itself), where Plotly chooses.
 */
export function cellEdges(values: readonly number[], log: boolean): number[] | undefined {
  const at = values.map((v) => (log ? Math.log10(v) : v));
  const n = at.length;
  if (n === 0 || at.some((v) => !Number.isFinite(v))) return undefined;
  const edges: number[] = [];
  if (n === 1) {
    const half = log ? 0.05 : 0.5;
    edges.push((at[0] as number) - half, (at[0] as number) + half);
  } else {
    const rising = (at[1] as number) > (at[0] as number);
    for (let i = 1; i < n; i++) {
      const step = (at[i] as number) - (at[i - 1] as number);
      if (step === 0 || step > 0 !== rising) return undefined;
      if (i === 1) edges.push((at[0] as number) - step / 2);
      edges.push((at[i - 1] as number) + step / 2);
      if (i === n - 1) edges.push((at[i] as number) + step / 2);
    }
  }
  return log ? edges.map((e) => 10 ** e) : edges;
}

/** An axis's range over its cells' edges (in log10 on the log axis), when they have some. */
function rangeOf(edges: readonly number[] | undefined, log: boolean) {
  if (!edges) return {};
  const at = (e: number) => (log ? Math.log10(e) : e);
  const first = at(edges[0] as number);
  const last = at(edges[edges.length - 1] as number);
  const range: [number, number] = [Math.min(first, last), Math.max(first, last)];
  return { range, autorange: false as const };
}

/**
 * The trace of the cells in a figure, which a click chooses from: its points are the cells, by
 * `[row, column]` in the surface and by row in the K-scan. The marks' traces take no pointer.
 */
export const CELLS_TRACE = 0;

// Both figures' axes are fixed (`fixedrange`), as the data's plot's are (`lfqTraces`): a click
// chooses a cell, so a drag does not zoom, and two quick clicks are not Plotly's double click,
// which would zoom the surface out to its autorange and redraw it under the second click (#129).

/**
 * The surface over `Linf` and `K`, or the K-scan when the fit has `Linf_fix`; `chosen` is the
 * cell whose curves are drawn in place of the best cell's, `[row, column]`, marked ◇.
 */
export function surfaceFigure(
  fit: SurfaceFit,
  options: { kscan: boolean; unit: string; chosen?: readonly [number, number] | null },
  t: TokenReader,
): SurfaceFigure {
  const [rows, cols] = fit.scoreMat.shape;
  const ks = Array.from(fit.ks);
  const linfs = Array.from(fit.linfs);
  const [bi, bj] = fit.best;
  const chosen = options.chosen ?? null;
  const muted = { size: 12, color: t("--color-text-muted") };
  /** NaN (a cell not scored, after Stop) is a gap. */
  const score = (i: number, j: number) => {
    const v = cellAt(fit.scoreMat, i, j);
    return Number.isNaN(v) ? null : v;
  };

  if (options.kscan) {
    return {
      data: [
        {
          type: "scatter",
          mode: rows <= 120 ? "lines+markers" : "lines",
          x: ks,
          y: ks.map((_, i) => score(i, 0)),
          text: ks.map((_, i) => hoverText(fit, i, 0, true)),
          line: { color: t("--plot-best"), width: 2 },
          marker: { color: t("--plot-best"), size: 4 },
          hovertemplate: "%{text}<extra></extra>",
        },
        {
          type: "scatter",
          mode: "markers",
          x: [ks[bi] as number],
          y: [score(bi, 0)],
          marker: {
            symbol: "x-thin",
            size: 12,
            line: { color: t("--color-text"), width: 2.5 },
          },
          hoverinfo: "skip",
        },
        ...(chosen
          ? [
              {
                type: "scatter" as const,
                mode: "markers" as const,
                x: [ks[chosen[0]] as number],
                y: [score(chosen[0], 0)],
                marker: {
                  symbol: "diamond-open" as const,
                  size: 15,
                  color: t("--color-text"),
                  line: { width: 2 },
                },
                hoverinfo: "skip" as const,
              },
            ]
          : []),
      ],
      layout: {
        margin: { l: 56, r: 14, t: 10, b: 46 },
        xaxis: { ...kAxis(ks, muted), fixedrange: true },
        yaxis: { title: { text: "Rn", font: muted }, rangemode: "tozero", fixedrange: true },
      },
    };
  }

  const z: (number | null)[][] = [];
  const text: string[][] = [];
  for (let i = 0; i < rows; i++) {
    z.push(Array.from({ length: cols }, (_, j) => score(i, j)));
    text.push(Array.from({ length: cols }, (_, j) => hoverText(fit, i, j, false)));
  }
  const best = { x: [linfs[bj] as number], y: [ks[bi] as number] };
  const linfEdges = cellEdges(linfs, false);
  const kEdges = cellEdges(ks, true);
  return {
    data: [
      {
        type: "heatmap",
        x: linfEdges ?? linfs,
        y: kEdges ?? ks,
        z,
        text,
        // Nine steps from 0 to the best score, as the board's.
        zmin: 0,
        zmax: fit.RnMax > 0 ? fit.RnMax : 1,
        colorscale: viridisSteps(),
        hoverongaps: false,
        hovertemplate: "%{text}<extra></extra>",
        colorbar: {
          title: { text: "Rn", font: muted, side: "bottom" },
          thickness: 14,
          len: 1,
          outlinecolor: t("--color-border-strong"),
          outlinewidth: 1,
          tickfont: { size: 11, color: t("--color-text-muted") },
        },
      },
      {
        type: "scatter",
        mode: "markers",
        ...best,
        marker: {
          // An open symbol's outline takes the marker's colour
          symbol: "circle-open",
          size: 18,
          opacity: 0.6,
          color: BEST_CELL.halo,
          line: { width: 1.5 },
        },
        hoverinfo: "skip",
      },
      {
        type: "scatter",
        mode: "markers",
        ...best,
        marker: { symbol: "x-thin", size: 12, line: { color: BEST_CELL.mark, width: 2.5 } },
        hoverinfo: "skip",
      },
      // The cell chosen: a diamond in the best cell's white, on its dark halo.
      ...(chosen
        ? [4.5, 2].map((width, layer) => ({
            type: "scatter" as const,
            mode: "markers" as const,
            x: [linfs[chosen[1]] as number],
            y: [ks[chosen[0]] as number],
            marker: {
              symbol: "diamond-open" as const,
              size: 15,
              opacity: layer === 0 ? 0.6 : 1,
              color: layer === 0 ? BEST_CELL.halo : BEST_CELL.mark,
              line: { width },
            },
            hoverinfo: "skip" as const,
          }))
        : []),
    ],
    layout: {
      margin: { l: 56, r: 14, t: 10, b: 46 },
      xaxis: {
        title: { text: `Linf (${options.unit})`, font: muted },
        ...rangeOf(linfEdges, false),
        fixedrange: true,
      },
      yaxis: { ...kAxis(ks, muted), showgrid: false, ...rangeOf(kEdges, true), fixedrange: true },
    },
  };
}
