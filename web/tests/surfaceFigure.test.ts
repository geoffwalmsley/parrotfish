// ELEFAN's score surface and K-scan as Plotly figures (#108; DESIGN.md, "Plots"), in Node.js:
// the package's row-major `score_mat` read by row (a `K`) and column (a `Linf`), viridis in nine
// steps from 0 to the best score, `K` on a log axis with its ticks, the cells' edges as the
// axes' ranges, the best cell's mark, a chosen cell's (#129), a gap where a stopped run scored
// nothing, and the hover text by the number rules.

import { describe, expect, test } from "vitest";
import { BEST_CELL, hoverHead, VIRIDIS } from "../src/plot/plotTheme";
import {
  CELLS_TRACE,
  cellAt,
  cellEdges,
  logTicks,
  type SurfaceFit,
  surfaceFigure,
  viridisSteps,
} from "../src/plot/surfaceFigure";

const token = (name: string) => `value of ${name}`;

/** Two values of K by three of Linf; the best is K 0.4 (row 1), Linf 12 (column 2). */
const FIT: SurfaceFit = {
  scoreMat: { data: Float64Array.from([0.1, 0.2, 0.3, 0.4, 0.5, 0.649]), shape: [2, 3] },
  tAnchorMat: { data: Float64Array.from([0, 0.1, 0.2, 0.3, 0.4, 0.37]), shape: [2, 3] },
  linfs: Float64Array.from([10, 11, 12]),
  ks: Float64Array.from([0.1, 0.4]),
  linfNames: ["10", "11", "12"],
  kNames: ["0.1", "0.4"],
  best: [1, 2],
  RnMax: 0.649,
} as SurfaceFit;

// The figures' traces and axes, loosely typed: Plotly's own types are unions of every trace.
// biome-ignore lint/suspicious/noExplicitAny: the tests read the traces' fields by name
type Loose = Record<string, any>;
const surface = (fit: SurfaceFit = FIT) =>
  surfaceFigure(fit, { kscan: false, unit: "cm" }, token) as { data: Loose[]; layout: Loose };

test("the matrix is row-major: a row per K, a column per Linf", () => {
  expect(cellAt(FIT.scoreMat, 0, 2)).toBe(0.3);
  expect(cellAt(FIT.scoreMat, 1, 0)).toBe(0.4);
  expect(cellAt(FIT.scoreMat, 1, 2)).toBe(0.649);
});

test("viridis in nine steps: each colour holds over its ninth", () => {
  const scale = viridisSteps();
  expect(VIRIDIS).toHaveLength(9);
  expect(scale).toHaveLength(18);
  expect(scale[0]).toEqual([0, "#440154"]);
  expect(scale[1]).toEqual([1 / 9, "#440154"]);
  expect(scale[2]).toEqual([1 / 9, "#472d7b"]);
  expect(scale.at(-1)).toEqual([1, "#fde725"]);
});

describe("the log axis's ticks", () => {
  test("1, 2 and 5 in each decade, and the range's end when it is well beyond the last", () => {
    // The board's: K 0.1 to 4, ticks to 2 and the 4.
    expect(logTicks(0.1, 4)).toEqual([0.1, 0.2, 0.5, 1, 2, 4]);
    expect(logTicks(0.1, 10)).toEqual([0.1, 0.2, 0.5, 1, 2, 5, 10]);
    expect(logTicks(0.1, 2)).toEqual([0.1, 0.2, 0.5, 1, 2]);
    expect(logTicks(0.03, 0.5)).toEqual([0.03, 0.05, 0.1, 0.2, 0.5]);
  });

  test("every multiple when 1, 2 and 5 are fewer than three; none for no range", () => {
    expect(logTicks(0.25, 0.9)).toEqual([0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]);
    expect(logTicks(0, 1)).toEqual([]);
    expect(logTicks(2, 1)).toEqual([]);
    expect(logTicks(Number.NaN, 1)).toEqual([]);
  });
});

describe("the cells' edges", () => {
  test("half-way to the neighbour; in log on the log axis", () => {
    expect(cellEdges([10, 11, 12], false)).toEqual([9.5, 10.5, 11.5, 12.5]);
    expect(cellEdges([20, 15, 10], false)).toEqual([22.5, 17.5, 12.5, 7.5]);
    const k = cellEdges([0.1, 1, 10], true) as number[];
    expect(k).toHaveLength(4);
    [10 ** -1.5, 10 ** -0.5, 10 ** 0.5, 10 ** 1.5].forEach((edge, i) => {
      expect(k[i]).toBeCloseTo(edge, 12);
    });
  });

  test("a single cell has a width; values not in order have no edges", () => {
    expect(cellEdges([14.5], false)).toEqual([14, 15]);
    const one = cellEdges([1], true) as number[];
    expect(one[0]).toBeCloseTo(10 ** -0.05, 12);
    expect(one[1]).toBeCloseTo(10 ** 0.05, 12);
    expect(cellEdges([10, 10, 10], false)).toBeUndefined();
    expect(cellEdges([10, 12, 11], false)).toBeUndefined();
    expect(cellEdges([], false)).toBeUndefined();
    expect(cellEdges([0, 1], true)).toBeUndefined();
  });
});

describe("the score surface", () => {
  test("a heatmap of score_mat over the cells' edges, viridis from 0 to the best score", () => {
    const { data, layout } = surface();
    const [heat] = data as [Loose];
    expect(heat.type).toBe("heatmap");
    expect(heat.z).toEqual([
      [0.1, 0.2, 0.3],
      [0.4, 0.5, 0.649],
    ]);
    expect(heat.x).toEqual([9.5, 10.5, 11.5, 12.5]);
    expect(heat.y).toHaveLength(3);
    expect(heat.y[1]).toBeCloseTo(0.2, 12); // half-way from 0.1 to 0.4 in log
    expect(heat.zmin).toBe(0);
    expect(heat.zmax).toBe(0.649);
    expect(heat.colorscale).toEqual(viridisSteps());
    expect(heat.colorbar.title.text).toBe("Rn");
    expect(layout.xaxis.title.text).toBe("Linf (cm)");
    expect(layout.xaxis.range).toEqual([9.5, 12.5]);
    expect(layout.yaxis.type).toBe("log");
    expect(layout.yaxis.title.text).toBe("K (per year, log scale)");
    expect(layout.yaxis.range[0]).toBeCloseTo(Math.log10(0.05), 12);
    expect(layout.yaxis.range[1]).toBeCloseTo(Math.log10(0.8), 12);
    // 0.1 to 0.4 has only two of 1, 2 and 5: every multiple.
    expect(layout.yaxis.tickvals).toEqual([0.1, 0.2, 0.3, 0.4]);
    expect(layout.yaxis.ticktext).toEqual(["0.1", "0.2", "0.3", "0.4"]);
  });

  test("the best cell: a white cross in a dark ring, the same in both themes", () => {
    const [, halo, mark] = surface().data as [Loose, Loose, Loose];
    for (const trace of [halo, mark]) {
      expect(trace.x).toEqual([12]);
      expect(trace.y).toEqual([0.4]);
      expect(trace.hoverinfo).toBe("skip");
    }
    expect(halo.marker).toMatchObject({ symbol: "circle-open", color: BEST_CELL.halo });
    expect(mark.marker).toMatchObject({ symbol: "x-thin", line: { color: BEST_CELL.mark } });
  });

  test("fixed axes, as the data's plot: a drag does not zoom, a double click does not autorange", () => {
    const { layout } = surface() as { layout: Loose };
    expect(layout.xaxis.fixedrange).toBe(true);
    expect(layout.yaxis.fixedrange).toBe(true);
  });

  test("a chosen cell: a white diamond on a dark one, over the best cell's marks, taking no pointer", () => {
    expect(surface().data).toHaveLength(3);
    const { data } = surfaceFigure(FIT, { kscan: false, unit: "cm", chosen: [0, 1] }, token) as {
      data: Loose[];
    };
    expect(data).toHaveLength(5);
    // A click reads the cells' trace, the heatmap: every mark is skipped by the pointer.
    expect(data[CELLS_TRACE]?.type).toBe("heatmap");
    const [, , , halo, mark] = data as [Loose, Loose, Loose, Loose, Loose];
    for (const trace of [halo, mark]) {
      expect(trace.x).toEqual([11]);
      expect(trace.y).toEqual([0.1]);
      expect(trace.hoverinfo).toBe("skip");
      expect(trace.marker.symbol).toBe("diamond-open");
    }
    expect(halo.marker.color).toBe(BEST_CELL.halo);
    expect(mark.marker.color).toBe(BEST_CELL.mark);
    expect(halo.marker.line.width).toBeGreaterThan(mark.marker.line.width);
    // The best cell's marks stay where they were.
    expect(data[2]?.x).toEqual([12]);
    expect(data[2]?.y).toEqual([0.4]);
  });

  test("the hover text: Linf to 2 decimals, K, Rn and t_anchor to 3", () => {
    const [heat] = surface().data as [Loose];
    expect(heat.text[1][2]).toBe(
      `${hoverHead("Linf 12.00 · K 0.400")}<br>Rn 0.649<br>t_anchor 0.370`,
    );
    expect(heat.text[0][0]).toBe(
      `${hoverHead("Linf 10.00 · K 0.100")}<br>Rn 0.100<br>t_anchor 0.000`,
    );
    expect(hoverHead("x")).toMatch(/^<span style="font-family:ui-monospace,[^"]*">x<\/span>$/);
    expect(heat.hovertemplate).toBe("%{text}<extra></extra>");
  });

  test("a cell not scored (a stopped run) is a gap, and says so", () => {
    const scores = Float64Array.from([0.1, 0.2, 0.3, 0.4, Number.NaN, Number.NaN]);
    const stopped = { ...FIT, scoreMat: { data: scores, shape: [2, 3] }, best: [1, 0], RnMax: 0.4 };
    const [heat] = surface(stopped as SurfaceFit).data as [Loose];
    expect(heat.z[1]).toEqual([0.4, null, null]);
    expect(heat.hoverongaps).toBe(false);
    expect(heat.text[1][1]).toBe(`${hoverHead("Linf 11.00 · K 0.400")}<br>not scored`);
    expect(heat.zmax).toBe(0.4);
  });

  test("no score above 0: the scale still has a range", () => {
    const flat = { ...FIT, scoreMat: { data: new Float64Array(6), shape: [2, 3] }, RnMax: 0 };
    expect((surface(flat as SurfaceFit).data[0] as Loose).zmax).toBe(1);
  });

  test("a grid from a value to itself: the values as they are, and Plotly's range", () => {
    const same = { ...FIT, linfs: Float64Array.from([10, 10, 10]) };
    const { data, layout } = surface(same as SurfaceFit);
    expect((data[0] as Loose).x).toEqual([10, 10, 10]);
    expect(layout.xaxis.range).toBeUndefined();
  });
});

describe("the K-scan", () => {
  /** Linf_fix 10: a column, a row per K. */
  const SCAN = {
    ...FIT,
    scoreMat: { data: Float64Array.from([0.1, 0.287, 0.2]), shape: [3, 1] },
    tAnchorMat: { data: Float64Array.from([0.5, 0.38, 0.9]), shape: [3, 1] },
    linfs: Float64Array.from([10]),
    ks: Float64Array.from([0.1, 1.77, 2]),
    best: [1, 0],
    RnMax: 0.287,
  } as SurfaceFit;
  const scan = (fit: SurfaceFit = SCAN) =>
    surfaceFigure(fit, { kscan: true, unit: "cm" }, token) as { data: Loose[]; layout: Loose };

  test("Rn over K as a line in the best curve's colour, K on a log axis, Rn from 0", () => {
    const { data, layout } = scan();
    const [line, mark] = data as [Loose, Loose];
    expect(line.type).toBe("scatter");
    expect(line.mode).toBe("lines+markers");
    expect(line.x).toEqual([0.1, 1.77, 2]);
    expect(line.y).toEqual([0.1, 0.287, 0.2]);
    expect(line.line.color).toBe("value of --plot-best");
    expect(line.text[1]).toBe(`${hoverHead("K 1.770")}<br>Rn 0.287<br>t_anchor 0.380`);
    expect(mark.x).toEqual([1.77]);
    expect(mark.y).toEqual([0.287]);
    expect(mark.marker).toMatchObject({
      symbol: "x-thin",
      line: { color: "value of --color-text" },
    });
    expect(layout.xaxis.type).toBe("log");
    expect(layout.xaxis.title.text).toBe("K (per year, log scale)");
    expect(layout.yaxis.title.text).toBe("Rn");
    expect(layout.yaxis.rangemode).toBe("tozero");
  });

  test("fixed axes, as the surface's", () => {
    const { layout } = scan() as { layout: Loose };
    expect(layout.xaxis.fixedrange).toBe(true);
    expect(layout.yaxis.fixedrange).toBe(true);
  });

  test("a chosen K: a diamond in the text colour at its point of the line", () => {
    expect(scan().data).toHaveLength(2);
    const { data } = surfaceFigure(SCAN, { kscan: true, unit: "cm", chosen: [2, 0] }, token) as {
      data: Loose[];
    };
    expect(data).toHaveLength(3);
    expect(data[CELLS_TRACE]?.x).toEqual([0.1, 1.77, 2]);
    const chosen = data[2] as Loose;
    expect(chosen.x).toEqual([2]);
    expect(chosen.y).toEqual([0.2]);
    expect(chosen.hoverinfo).toBe("skip");
    expect(chosen.marker).toMatchObject({
      symbol: "diamond-open",
      color: "value of --color-text",
    });
  });

  test("many values of K: the line alone; a value not scored breaks it", () => {
    const n = 121;
    const many = {
      ...SCAN,
      scoreMat: { data: new Float64Array(n).fill(0.1), shape: [n, 1] },
      tAnchorMat: { data: new Float64Array(n), shape: [n, 1] },
      ks: Float64Array.from({ length: n }, (_, i) => 0.1 + i / 100),
      best: [0, 0],
    };
    many.scoreMat.data[n - 1] = Number.NaN;
    const [line] = scan(many as SurfaceFit).data as [Loose];
    expect(line.mode).toBe("lines");
    expect(line.y.at(-1)).toBeNull();
    expect(line.text.at(-1)).toBe(`${hoverHead("K 1.300")}<br>not scored`);
  });
});
