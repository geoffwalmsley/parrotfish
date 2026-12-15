// The workspace's display arithmetic and formatting (#23), in Node.js: the numbers' formats
// (DESIGN.md, "Typography, names and numbers"), plot.lfq's layout as Plotly traces (R/plot.lfq.R),
// the time axis against R's date2yeardec, the settings typed, the curves' drawing grid
// (lfqFitCurves' draw = TRUE) and the CSV export.

import { readFileSync } from "node:fs";
import type { CurveFit, Matrix } from "parrotfish-wasm";
import { describe, expect, test } from "vitest";
import { curveLines, MIN_DRAWN_K, plotStart, readPar, TINCR } from "../src/app/analysis.ts";
import {
  dayOfYear,
  exact,
  fileStem,
  fixed,
  grouped,
  parseNumber,
  plain,
} from "../src/app/format.ts";
import { WORKSPACE_DEFAULTS } from "../src/app/workspace.ts";
import { matrixCsv } from "../src/components/LfqPlot.tsx";
import { stepOdd } from "../src/components/OddStepper.tsx";
import {
  binEdges,
  HIST_SC,
  heatmapScale,
  type LfqPlotInput,
  lfqFigure,
  monthTicks,
  sampleOrder,
  yearDecimalOf,
} from "../src/plot/lfqTraces.ts";
import type { Parrotfish } from "../src/wasm/parrotfish.ts";

const MINUS = "−";

describe("numbers on screen", () => {
  test("decimals, U+2212 for minus, a sign on request, no sign on a zero", () => {
    expect(fixed(113.0412, 2)).toBe("113.04");
    expect(fixed(-0.4921, 3)).toBe(`${MINUS}0.492`);
    expect(fixed(1.7129, 3, true)).toBe("+1.713");
    expect(fixed(-0.0001, 3, true)).toBe("0.000");
    expect(fixed(0, 3, true)).toBe("0.000");
    expect(fixed(Number.NaN, 2)).toBe("NA");
  });

  test("counts grouped with commas; mid-lengths as R prints them", () => {
    expect(grouped(84819)).toBe("84,819");
    expect(grouped(404)).toBe("404");
    expect(grouped(1234.5)).toBe("1,234.5");
    expect(grouped(Number.NaN)).toBe("NA");
    expect(plain(29.5)).toBe("29.5");
    expect(plain(-2)).toBe(`${MINUS}2`);
    expect(plain(-0.25)).toBe(`${MINUS}0.25`);
    expect(plain(Number.NaN)).toBe("NA");
  });

  test("exports have every digit and an ASCII minus", () => {
    expect(exact(0.1 + 0.2)).toBe("0.30000000000000004");
    expect(exact(-1.5)).toBe("-1.5");
    expect(exact(Number.NaN)).toBe("NA");
  });

  test("t_anchor as a day, as the boards read it", () => {
    expect(dayOfYear(0.25)).toBe("2 Apr");
    expect(dayOfYear(0)).toBe("1 Jan");
    expect(dayOfYear(1.25)).toBe("2 Apr");
  });

  test("typed numbers, file stems", () => {
    expect(parseNumber(" 0.5 ")).toBe(0.5);
    expect(parseNumber(`${MINUS}3`)).toBe(-3);
    expect(parseNumber("")).toBeNull();
    expect(parseNumber("abc")).toBeNull();
    expect(fileStem("synLFQ4.csv")).toBe("synLFQ4");
    expect(fileStem("data")).toBe("data");
  });

  test("MA steps by 2, odd only, at least 1", () => {
    expect(stepOdd("5", 2)).toBe("7");
    expect(stepOdd("5", -2)).toBe("3");
    expect(stepOdd("1", -2)).toBe("1");
    expect(stepOdd("4", 2)).toBe("5");
    expect(stepOdd("4", -2)).toBe("3");
    expect(stepOdd("x", 2)).toBe("5");
  });
});

describe("plot.lfq's layout", () => {
  test("bin edges are half the gaps to the neighbours (R's bin.lower, bin.upper)", () => {
    expect(binEdges(new Float64Array([1, 2, 3]))).toEqual({
      lower: [0.5, 1.5, 2.5],
      upper: [1.5, 2.5, 3.5],
    });
    // Unequal classes: c(bin.width[1], bin.width) below, c(bin.width, last) above.
    expect(binEdges(new Float64Array([1, 2, 4]))).toEqual({
      lower: [0.5, 1.5, 3],
      upper: [1.5, 3, 5],
    });
    // One class: a width of 1, for drawing only.
    expect(binEdges(new Float64Array([7]))).toEqual({ lower: [6.5], upper: [7.5] });
  });

  test("samples in time order, and the shortest gap between them", () => {
    const { order, minGap } = sampleOrder(new Float64Array([2006.5, 2006, 2006.25]));
    expect(order).toEqual([1, 2, 0]);
    expect(minGap).toBe(0.25);
  });

  test("the axis's months sit where date2yeardec puts the first of each month", () => {
    const csv = readFileSync(
      new URL(
        "../../reference/output/date2yeardec/date2yeardec_2023_2024/yeardec.csv",
        import.meta.url,
      ),
      "utf8",
    );
    const rows = csv
      .trim()
      .split("\n")
      .slice(1)
      .map((r) => r.split(","));
    let checked = 0;
    for (const [date, value] of rows) {
      const [y, m, d] = (date as string).split("-").map(Number) as [number, number, number];
      expect(yearDecimalOf(y, m - 1, d)).toBe(Number(value));
      checked++;
    }
    expect(checked).toBeGreaterThan(300);
  });

  test("months on the axis, every third when narrow, the year under January and the first", () => {
    const wide = monthTicks(2005.98, 2006.5, 900);
    expect(wide.ticktext.slice(0, 3)).toEqual(["Jan<br><b>2006</b>", "Feb", "Mar"]);
    const narrow = monthTicks(2006.1, 2008.05, 700);
    expect(narrow.ticktext[0]).toBe("<br><b>2006</b>"); // March: no label, but the year
    expect(narrow.ticktext.slice(1, 4)).toEqual(["Apr", "", ""]);
    expect(narrow.ticktext).toContain("Jan<br><b>2007</b>");
    // The first tick has the year, whichever month it is.
    const spring = monthTicks(yearDecimalOf(2024, 0, 10), yearDecimalOf(2024, 4, 10), 700);
    expect(spring.ticktext).toEqual(["Feb<br><b>2024</b>", "Mar", "Apr", "May"]);
    expect(spring.tickvals[0]).toBe(yearDecimalOf(2024, 1));
  });

  const t = (name: string) => name; // the token's name as its colour
  const expectClose = (got: Record<string, number>, want: Record<string, number>) => {
    expect(Object.keys(got).sort()).toEqual(Object.keys(want).sort());
    for (const key of Object.keys(want)) expect(got[key]).toBeCloseTo(want[key] as number, 12);
  };
  const matrix = (rows: number[][]): Matrix => ({
    data: new Float64Array(rows.flat()),
    shape: [rows.length, rows[0]?.length ?? 0],
  });
  const input = (over: Partial<LfqPlotInput> = {}): LfqPlotInput => ({
    midLengths: new Float64Array([10, 11, 12]),
    dates: ["2024-01-01", "2024-02-01"],
    yearDecimals: new Float64Array([2024, 2024.1]),
    counts: matrix([
      [1, 0],
      [4, 2],
      [Number.NaN, 8],
    ]),
    scores: matrix([
      [-0.5, 0],
      [1, 0.25],
      [0, -2],
    ]),
    show: "scores",
    style: "bars",
    shading: true,
    lines: [],
    unit: "cm",
    width: 700,
    ...over,
  });

  test("bars: positive filled to the left of the date, negative hollow to the right, zeros left out", () => {
    const fig = lfqFigure(input(), t);
    const [shade, bars, dates] = fig.data as [
      Record<string, unknown>,
      { x: number[]; base: number[]; marker: { color: string[] }; type: string },
      Record<string, unknown>,
    ];
    expect(shade.type).toBe("heatmap");
    expect(shade.zmin).toBe(-2);
    expect(shade.zmax).toBe(2); // zlim = c(-1, 1) * max(abs(catch))
    expect(bars.type).toBe("bar");
    expect(dates.type).toBe("scatter");
    expect(fig.bars).toEqual([
      { sample: 0, length: 0 },
      { sample: 0, length: 1 },
      { sample: 1, length: 1 },
      { sample: 1, length: 2 },
    ]);
    const sc = (0.1 * HIST_SC) / 2;
    const expected = [0.5 * sc, -1 * sc, -0.25 * sc, 2 * sc];
    bars.x.forEach((x, k) => {
      expect(x).toBeCloseTo(expected[k] as number, 12);
    });
    expect(bars.base).toEqual([2024, 2024, 2024.1, 2024.1]);
    expect(bars.marker.color).toEqual([
      "--color-surface",
      "--plot-positive",
      "--plot-positive",
      "--color-surface",
    ]);
    // The longest bar is half the shortest gap.
    expect(Math.max(...bars.x.map(Math.abs))).toBeCloseTo(0.05, 12);
    expectClose(fig.outline({ sample: 1, length: 2 }), {
      x0: 2024.1,
      x1: 2024.1 + 2 * sc,
      y0: 11.5,
      y1: 12.5,
    });
  });

  test("the tooltip: date, length, count and score", () => {
    const fig = lfqFigure(input(), t);
    const text = (fig.data[1] as { text: string[] }).text[1] as string;
    expect(text).toContain("2024-01-01");
    expect(text).toContain("Length  11 cm");
    expect(text).toContain("Count  4");
    expect(text).toContain("Score  +1.000");
  });

  test("no shading without Shading, and none behind the counts", () => {
    expect(lfqFigure(input({ shading: false }), t).data[0]).toMatchObject({ type: "bar" });
    const counts = lfqFigure(input({ show: "counts" }), t);
    expect(counts.data[0]).toMatchObject({ type: "bar" });
    expect((counts.data[0] as { marker: { color: string[] } }).marker.color).toEqual(
      Array(4).fill("--plot-count"),
    );
  });

  test("counts (the load page's check): bars to the left of each date, the longest half the shortest gap", () => {
    const counts = matrix([
      [2, 8],
      [4, 0],
    ]);
    const fig = lfqFigure(
      input({
        midLengths: new Float64Array([10.5, 11.5]),
        dates: ["2024-01-01", "2024-04-01"],
        yearDecimals: new Float64Array([2024, 2024.25]),
        counts,
        scores: null,
        show: "counts",
        shading: false,
        unit: "mm",
      }),
      t,
    );
    const [bars, dates] = fig.data as [
      { x: number[]; base: number[]; y: number[]; offset: number[]; width: number[] },
      { type: string; x: (number | null)[] },
    ];
    // sc = min(diff(dates)) * hist.sc / max(abs(catch)) = 0.25 * 0.5 / 8; a zero draws nothing.
    const sc = (0.25 * HIST_SC) / 8;
    expect(bars.x).toEqual([-2 * sc, -4 * sc, -8 * sc]);
    expect(Math.min(...bars.x)).toBe(-0.125);
    expect(bars.base).toEqual([2024, 2024, 2024.25]);
    expect(bars.y).toEqual([10.5, 11.5, 10.5]);
    expect(bars.offset).toEqual([-0.5, -0.5, -0.5]);
    expect(bars.width).toEqual([1, 1, 1]);
    expect(dates.type).toBe("scatter");
    expect(dates.x).toEqual([2024, 2024, null, 2024.25, 2024.25, null]);
    expect(fig.layout.yaxis?.range).toEqual([10, 12]);
    expect(fig.layout.xaxis?.range).toEqual([2024 - 0.125, 2024.25 + 0.125]);
    expect((fig.layout.yaxis?.title as { text: string } | undefined)?.text).toBe("Length (mm)");
    // A missing count draws no bar and is left out of max(abs(catch)).
    const gaps = lfqFigure(
      input({
        counts: matrix([
          [Number.NaN, 2],
          [1, 0],
          [0, 4],
        ]),
        scores: null,
        show: "counts",
      }),
      t,
    );
    expect(gaps.bars).toEqual([
      { sample: 0, length: 1 },
      { sample: 1, length: 0 },
      { sample: 1, length: 2 },
    ]);
    expect(Math.min(...(gaps.data[0] as { x: number[] }).x)).toBeCloseTo(-0.1 * HIST_SC, 12);
    // The tooltip has no score without scores.
    expect((gaps.data[0] as { text: string[] }).text[0]).not.toContain("Score");
  });

  test("heatmap: a cell per sample and class, the scale symmetric for scores", () => {
    const fig = lfqFigure(input({ style: "heatmap" }), t);
    expect(fig.data).toHaveLength(1);
    expect(fig.data[0]).toMatchObject({ type: "heatmap", zmin: -2, zmax: 2 });
    expectClose(fig.outline({ sample: 1, length: 0 }), {
      x0: 2024.05,
      x1: 2024.15,
      y0: 9.5,
      y1: 10.5,
    });
    expect(lfqFigure(input({ style: "heatmap", show: "counts" }), t).data[0]).toMatchObject({
      zmin: 0,
      zmax: 8,
    });
  });

  test("the heatmap's scale: seven steps, zero in the middle", () => {
    const scale = heatmapScale(t, true);
    const at = (u: number) => scale.findLast(([stop]) => stop <= u)?.[1];
    expect(at(0)).toBe("--plot-div-n3");
    expect(at(0.3)).toBe("--plot-div-n2");
    expect(at(0.45)).toBe("--plot-div-n1");
    expect(at(0.5)).toBe("--plot-div-0");
    expect(at(0.55)).toBe("--plot-div-p1");
    expect(at(0.7)).toBe("--plot-div-p2");
    expect(at(1)).toBe("--plot-div-p3");
    expect(heatmapScale(t, false)[0]?.[1]).toBe("--plot-div-0");
  });

  test("curves: a halo of the surface, then the curve; the text colour on the heatmap", () => {
    const lines = [{ t: new Float64Array([2024, 2024.05]), L: new Float64Array([10, 11]) }];
    const bars = lfqFigure(input({ lines }), t).data.slice(-2) as {
      line: { color: string; width: number };
    }[];
    expect(bars.map((d) => d.line)).toEqual([
      { color: "--color-surface", width: 5 },
      { color: "--plot-curve", width: 2.2 },
    ]);
    const heat = lfqFigure(input({ lines, style: "heatmap" }), t).data.slice(-1) as {
      line: { color: string };
    }[];
    expect(heat[0]?.line.color).toBe("--color-text");
  });
});

describe("the settings typed", () => {
  const entered = { ...WORKSPACE_DEFAULTS.entered, Linf: "80", K: "0.5", tAnchor: "0.25" };

  test("no curves, or curves entered", () => {
    expect(readPar({ curveSource: "none", entered })).toEqual({
      par: null,
      errors: {},
      incomplete: false,
    });
    expect(readPar({ curveSource: "entered", entered }).par).toEqual({
      Linf: 80,
      K: 0.5,
      tAnchor: 0.25,
      C: 0,
      ts: 0,
    });
    const seasonal = { ...entered, seasonal: true, C: "0.75", ts: "0.5" };
    expect(readPar({ curveSource: "entered", entered: seasonal }).par).toEqual({
      Linf: 80,
      K: 0.5,
      tAnchor: 0.25,
      C: 0.75,
      ts: 0.5,
    });
  });

  test("an empty field draws nothing; a field that is not a number says so", () => {
    expect(readPar({ curveSource: "entered", entered: { ...entered, K: "" } })).toEqual({
      par: null,
      errors: {},
      incomplete: true,
    });
    expect(
      readPar({ curveSource: "entered", entered: { ...entered, Linf: "eighty" } }).errors,
    ).toEqual({
      Linf: "Not a number.",
    });
    expect(
      readPar({ curveSource: "entered", entered: { ...entered, seasonal: true } }).incomplete,
    ).toBe(true);
  });

  test(`K below ${MIN_DRAWN_K} is not drawn`, () => {
    const result = readPar({ curveSource: "entered", entered: { ...entered, K: "0.0001" } });
    expect(result.par).toBeNull();
    expect(result.errors.K).toMatch(/^Too small to draw/);
  });
});

test("the curves are drawn as lfqFitCurves(draw = TRUE): VBGF at seq(tAs[ct], max(t.ct) + tincr, by = tincr)", () => {
  const calls: { tAnchor: number; t: number[] }[] = [];
  const pf = {
    vbgf: (param: { tAnchor: number }, t: Float64Array) => {
      calls.push({ tAnchor: param.tAnchor, t: Array.from(t) });
      return new Float64Array(t.length);
    },
  } as unknown as Parrotfish;
  const fit = {
    anchors: new Float64Array([2022.25, 2023.25]),
    curves: {
      t: new Float64Array([2024, 2024.1, 2024.3, 2024, 2024.1, 2024.3]),
      Lt: new Float64Array(6),
      cohort: new Float64Array([0, 0, 0, 1, 1, 1]),
      relAge: new Float64Array(6),
    },
  } as unknown as CurveFit;
  const par = { Linf: 80, K: 0.5, tAnchor: 0.25, C: 0, ts: 0 };
  const from = plotStart(new Float64Array([2024, 2024.1, 2024.2]));
  expect(from).toBeCloseTo(2023.95, 12);
  const lines = curveLines(pf, par, fit, from);
  expect(lines).toHaveLength(2);
  expect(calls.map((c) => c.tAnchor)).toEqual([2022.25, 2023.25]);
  for (const { tAnchor, t } of calls) {
    // On R's grid from the anchor, from just before the plot's left edge to max(t.ct) + tincr.
    for (const time of t) {
      const k = (time - tAnchor) / TINCR;
      expect(Math.abs(k - Math.round(k))).toBeLessThan(1e-6);
    }
    expect(t[0]).toBeLessThanOrEqual(from);
    expect((t[0] as number) + TINCR).toBeGreaterThan(from);
    expect(t[t.length - 1]).toBeCloseTo(2024.35, 9);
  }
});

test("the table's CSV: the wide layout, every digit, NA where missing", () => {
  const m: Matrix = { data: new Float64Array([0.1 + 0.2, -1, Number.NaN, 4]), shape: [2, 2] };
  expect(matrixCsv(new Float64Array([10.5, 11.5]), ["2024-01-01", "2024-02-01"], m)).toBe(
    "length,2024-01-01,2024-02-01\n10.5,0.30000000000000004,-1\n11.5,NA,4\n",
  );
});
