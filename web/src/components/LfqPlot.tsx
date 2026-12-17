// LfqPlot (DESIGN.md, Components and Plots; boards docs/design/restructure.html and load.html):
// TropFishR's plot.lfq and the heatmap, with the growth curves, hover and the exports. The
// toolbar (Show: Scores | Counts; Style: Bars | Heatmap; Shading; PNG, SVG, Table), the plot, its
// HTML legend and caption, and the plotted matrix as a table with its CSV. The load page's check
// (`variant="check"`) is the counts' bars alone: no toolbar, the check's legend, no caption.

import type { Matrix } from "parrotfish-wasm";
import { type ReactNode, useCallback, useEffect, useMemo, useRef, useState } from "react";
import type { CurveLine } from "../app/analysis";
import { saveText } from "../app/download";
import { exact, fixed, grouped, plain } from "../app/format";
import type { PlotShow, PlotStyle, WorkspaceSettings } from "../app/workspace";
import { type Cell, type LfqFigure, lfqFigure } from "../plot/lfqTraces";
import { type HoverPoint, Plot } from "../plot/Plot";
import type { PlotlyHTMLElement } from "../plot/plotly";
import { readToken } from "../plot/plotTheme";
import { useTheme } from "../theme/theme";
import { Button } from "./Button";
import { Checkbox } from "./Checkbox";
import { DownloadIcon, ErrorIcon } from "./icons";
import { Segmented } from "./Segmented";

export interface LfqPlotProps {
  /** Shown first in the toolbar (the workspace's Surface | Data and curves, for ELEFAN). */
  toolbarStart?: ReactNode;
  midLengths: Float64Array;
  dates: readonly string[];
  yearDecimals: Float64Array;
  counts: Matrix;
  /** The restructured scores; null when `lfqRestructure` could not run. */
  scores: Matrix | null;
  /** Why there are no scores: the core's message, verbatim. */
  scoresError?: string | null;
  lines: readonly CurveLine[];
  /** The curves' line in the legend ("Entered curves: Linf 80, K 0.5, t_anchor 0.25"). */
  curvesLabel: ReactNode | null;
  unit: string;
  /** For the exports' names: `parrotfish-<data>-<view>`. */
  dataName: string;
  /** The plot's text summary, for screen readers. */
  label: string;
  show: PlotShow;
  style: PlotStyle;
  shading: boolean;
  table: boolean;
  onChange?: (
    settings: Partial<Pick<WorkspaceSettings, "show" | "style" | "shading" | "table">>,
  ) => void;
  /**
   * `workspace` (the default): the toolbar, legend and caption of `restructure.html`. `check`:
   * the load page's counts (`load.html`, "File read: check"), `plot.lfq(Fname = "catch")`'s bars
   * with no toolbar, the check's one-line legend and no caption; give it Show: Counts and Style:
   * Bars.
   */
  variant?: "workspace" | "check";
  /** The plot's element once drawn, and null when it goes (for the results' "Plot (SVG)"). */
  onPlotElement?: (element: PlotlyHTMLElement | null) => void;
}

/** The plot's height on screen. */
const HEIGHT = 560;

function Swatch({ className, style }: { className?: string; style?: React.CSSProperties }) {
  return (
    <i
      aria-hidden="true"
      className={`mr-1.5 inline-block align-[-2px] ${className ?? ""}`}
      style={style}
    />
  );
}

const DIV_STEPS = ["n3", "n2", "n1", "0", "p1", "p2", "p3"];

function Legend({ props }: { props: LfqPlotProps }) {
  const { show, style, shading, curvesLabel } = props;
  const items: ReactNode[] = [];
  const scores = show === "scores";
  if (props.variant === "check") {
    items.push(
      <span key="count">
        <Swatch className="h-2.5 w-3.5 bg-plot-count" />
        Count, by length class, to the left of each sample's date
      </span>,
    );
  } else if (style === "bars" && scores) {
    items.push(
      <span key="pos">
        <Swatch className="h-2.5 w-3.5 bg-plot-positive" />
        Positive score
      </span>,
      <span key="neg">
        <Swatch className="h-2.5 w-3.5 border border-plot-negative-edge bg-surface" />
        Negative score
      </span>,
    );
    if (shading) {
      items.push(
        <span key="shade">
          <Swatch
            className="h-2.5 w-[22px]"
            style={{
              background:
                "linear-gradient(90deg, var(--plot-shade-negative), var(--color-surface), var(--plot-shade-positive))",
            }}
          />
          Shading: score, negative to positive
        </span>,
      );
    }
  } else if (style === "bars") {
    items.push(
      <span key="count">
        <Swatch className="h-2.5 w-3.5 bg-plot-count" />
        Count (catch)
      </span>,
      <span key="len">
        Bar length is the count; the longest is half the shortest gap between samples.
      </span>,
    );
  } else {
    const steps = scores ? DIV_STEPS : DIV_STEPS.slice(3);
    items.push(
      <span key="scale" className="inline-flex items-center gap-2">
        {scores ? "Score" : "Count"}
        <span aria-hidden="true" className="inline-flex h-2.5 w-[120px] border border-border">
          {steps.map((s) => (
            <i key={s} className="h-full flex-1" style={{ background: `var(--plot-div-${s})` }} />
          ))}
        </span>
        <span>{scores ? "−1 … 0 … +1 (scaled to the largest)" : "0 … the largest count"}</span>
      </span>,
    );
  }
  if (curvesLabel) {
    items.push(
      <span key="curves">
        <Swatch
          className="h-0 w-[22px] border-t-[2.5px]"
          style={{ borderColor: style === "heatmap" ? "var(--color-text)" : "var(--plot-curve)" }}
        />
        {curvesLabel}
        {style === "heatmap" ? " (in the text colour on the heatmap)" : ""}
      </span>,
    );
  }
  return (
    <div className="flex flex-wrap items-center gap-x-[18px] gap-y-1.5 px-1.5 pt-1.5 pb-0.5 text-xs text-text-muted">
      {items}
    </div>
  );
}

function caption(show: PlotShow, style: PlotStyle): ReactNode {
  const plotLfq = <span className="font-mono">plot.lfq</span>;
  if (style === "heatmap") {
    return show === "scores"
      ? "One cell per sample and length class, centred on its date. The scale is symmetric about zero: red for negative scores, blue for positive, as TropFishR's shading."
      : "One cell per sample and length class, centred on its date: the counts, from zero to the largest.";
  }
  return show === "scores" ? (
    <>
      Each sample's bars start at its date: positive scores to the left, negative to the right, as
      in TropFishR's {plotLfq}. Bar length is the score; the longest is half the shortest gap
      between samples.
    </>
  ) : (
    <>
      Each sample's bars start at its date and go to the left, as in TropFishR's {plotLfq} with{" "}
      <span className="font-mono">Fname = "catch"</span>.
    </>
  );
}

/** Saves a drawn plot as PNG (2×) or SVG, in the current theme (`Plotly.downloadImage`). */
export function downloadPlot(el: PlotlyHTMLElement, format: "png" | "svg", filename: string): void {
  void import("../plot/plotly").then(({ default: Plotly }) =>
    Plotly.downloadImage(el, {
      format,
      filename,
      width: el.clientWidth,
      height: el.clientHeight,
      scale: format === "png" ? 2 : 1,
    } as Parameters<typeof Plotly.downloadImage>[1]),
  );
}

/** The plotted matrix as CSV: the wide layout, every digit (DESIGN.md, Behaviour, "Exports"). */
export function matrixCsv(midLengths: Float64Array, dates: readonly string[], m: Matrix): string {
  const columns = m.shape[1];
  const rows = [["length", ...dates].join(",")];
  for (let j = 0; j < midLengths.length; j++) {
    const values = Array.from(m.data.subarray(j * columns, (j + 1) * columns), exact);
    rows.push([exact(midLengths[j] as number), ...values].join(","));
  }
  return `${rows.join("\n")}\n`;
}

function MatrixTable({
  midLengths,
  dates,
  matrix,
  scores,
  unit,
  onCsv,
}: {
  midLengths: Float64Array;
  dates: readonly string[];
  matrix: Matrix;
  scores: boolean;
  unit: string;
  onCsv: () => void;
}) {
  const columns = matrix.shape[1];
  const cell = (v: number) => (scores ? fixed(v, 3) : grouped(v));
  return (
    <div className="mt-3">
      <div className="mb-1.5 flex items-center justify-between gap-3">
        <h2 id="lfq-table-title" className="text-sm font-semibold">
          {scores ? "Scores" : "Counts"} by length class and sample
        </h2>
        <Button size="sm" icon={<DownloadIcon size={14} />} onClick={onCsv}>
          CSV
        </Button>
      </div>
      <section
        // biome-ignore lint/a11y/noNoninteractiveTabindex: a region that scrolls takes the focus, to scroll by keyboard
        tabIndex={0}
        aria-labelledby="lfq-table-title"
        className="max-h-[420px] overflow-auto rounded-panel border border-border bg-surface"
      >
        <table className="border-separate border-spacing-0 text-xs">
          <thead>
            <tr>
              <th
                scope="col"
                className="sticky top-0 left-0 z-20 border-r border-b border-border bg-surface-sunken px-2 py-1 text-left font-semibold"
              >
                Length ({unit})
              </th>
              {dates.map((d) => (
                <th
                  key={d}
                  scope="col"
                  className="sticky top-0 z-10 border-b border-border bg-surface-sunken px-2 py-1 text-right font-mono font-semibold whitespace-nowrap"
                >
                  {d}
                </th>
              ))}
            </tr>
          </thead>
          <tbody>
            {Array.from(midLengths, (mid, j) => (
              <tr key={mid}>
                <th
                  scope="row"
                  className="sticky left-0 border-r border-border bg-surface px-2 py-0.5 text-left font-semibold"
                >
                  {plain(mid)}
                </th>
                {Array.from(matrix.data.subarray(j * columns, (j + 1) * columns), (v, i) => (
                  // biome-ignore lint/suspicious/noArrayIndexKey: the columns are the samples, in order
                  <td key={i} className="px-2 py-0.5 text-right whitespace-nowrap">
                    {cell(v)}
                  </td>
                ))}
              </tr>
            ))}
          </tbody>
        </table>
      </section>
    </div>
  );
}

export function LfqPlot(props: LfqPlotProps) {
  const { show, style, shading, table, scores, counts, unit, dataName } = props;
  const onChange = props.onChange ?? (() => {});
  const check = props.variant === "check";
  const { theme } = useTheme();
  const wrap = useRef<HTMLDivElement>(null);
  const element = useRef<PlotlyHTMLElement | null>(null);
  const [width, setWidth] = useState(770);
  // The cell under the pointer, with the figure it belongs to: a new figure has other points.
  const [hover, setHover] = useState<{ figure: LfqFigure; cell: Cell } | null>(null);

  useEffect(() => {
    const node = wrap.current;
    if (!node) return;
    const observer = new ResizeObserver(([entry]) => {
      if (entry) setWidth(Math.round(entry.contentRect.width));
    });
    observer.observe(node);
    return () => observer.disconnect();
  }, []);

  const showScores = show === "scores";
  const matrix = showScores ? scores : counts;

  const figure = useMemo(() => {
    // `theme` is read so a new theme rebuilds the traces with its tokens.
    void theme;
    if (!matrix) return null;
    return lfqFigure(
      {
        midLengths: props.midLengths,
        dates: props.dates,
        yearDecimals: props.yearDecimals,
        counts,
        scores,
        show,
        style,
        shading,
        lines: props.lines,
        unit,
        width: Math.max(width - 66, 100),
      },
      readToken,
    );
  }, [
    theme,
    matrix,
    props.midLengths,
    props.dates,
    props.yearDecimals,
    counts,
    scores,
    show,
    style,
    shading,
    props.lines,
    unit,
    width,
  ]);

  const hovered = hover && hover.figure === figure ? hover.cell : null;

  const layout = useMemo(() => {
    if (!figure) return undefined;
    const shapes = hovered
      ? [
          {
            type: "rect" as const,
            xref: "x" as const,
            yref: "y" as const,
            ...figure.outline(hovered),
            line: { color: readToken("--color-focus"), width: 1.5 },
            fillcolor: "rgba(0,0,0,0)",
            layer: "above" as const,
          },
        ]
      : [];
    return { ...figure.layout, shapes };
  }, [figure, hovered]);

  const onHover = useCallback(
    (point: HoverPoint) => {
      if (!figure || point.curveNumber !== figure.hoverTrace) return;
      const p = point.pointNumber;
      if (Array.isArray(p)) {
        const [length, column] = p;
        setHover({ figure, cell: { length, sample: figure.order[column] ?? 0 } });
      } else {
        const cell = figure.bars[p];
        setHover(cell ? { figure, cell } : null);
      }
    },
    [figure],
  );

  const fileBase = `parrotfish-${dataName}-${show}-${style}`;
  const download = (format: "png" | "svg") => {
    const el = element.current;
    if (el) downloadPlot(el, format, fileBase);
  };

  const noScores = showScores && !scores;
  return (
    <div className="min-w-0">
      {check ? null : (
        <div className="mb-2.5 flex flex-wrap items-center gap-3">
          {props.toolbarStart}
          <Segmented
            label="Show"
            value={show}
            onChange={(value) => onChange({ show: value })}
            options={[
              { value: "scores", label: "Scores" },
              { value: "counts", label: "Counts" },
            ]}
          />
          <Segmented
            label="Style"
            value={style}
            onChange={(value) => onChange({ style: value })}
            options={[
              { value: "bars", label: "Bars" },
              { value: "heatmap", label: "Heatmap" },
            ]}
          />
          <Checkbox
            checked={shading && showScores && style === "bars"}
            disabled={!showScores || style !== "bars"}
            title={
              !showScores || style !== "bars"
                ? "Shading is behind the scores' bars only"
                : "The scores as a pale shading behind the bars"
            }
            onChange={(checked) => onChange({ shading: checked })}
          >
            Shading
          </Checkbox>
          {/* The exports and the table stay together when the toolbar wraps */}
          <div className="ml-auto flex items-center gap-3">
            <Button
              variant="ghost"
              size="sm"
              icon={<DownloadIcon size={14} />}
              disabled={noScores}
              onClick={() => download("png")}
              title="Save the plot as PNG"
            >
              PNG
            </Button>
            <Button
              variant="ghost"
              size="sm"
              icon={<DownloadIcon size={14} />}
              disabled={noScores}
              onClick={() => download("svg")}
              title="Save the plot as SVG"
            >
              SVG
            </Button>
            <Button
              variant="ghost"
              size="sm"
              aria-pressed={table}
              disabled={noScores}
              onClick={() => onChange({ table: !table })}
              className={table ? "bg-surface-sunken text-text" : ""}
            >
              Table
            </Button>
          </div>
        </div>
      )}
      <div
        ref={wrap}
        className="relative rounded-panel border border-border bg-surface px-2 pt-2.5 pb-1.5"
      >
        {figure && layout ? (
          <>
            <Plot
              data={figure.data}
              layout={layout}
              label={props.label}
              className="w-full"
              style={{ height: HEIGHT }}
              onHover={onHover}
              onUnhover={() => setHover(null)}
              onDrawn={(el) => {
                element.current = el;
                props.onPlotElement?.(el);
              }}
            />
            <Legend props={props} />
          </>
        ) : (
          <div
            role="alert"
            className="m-2 rounded-panel border border-danger border-l-4 bg-danger-soft px-4 py-3.5"
            style={{ minHeight: HEIGHT / 3 }}
          >
            <p className="m-0 flex items-center gap-2 text-md">
              <ErrorIcon className="text-danger" />
              <span>
                <span className="font-mono">lfqRestructure</span> stopped
              </span>
            </p>
            <p className="my-1.5 font-mono text-sm">{props.scoresError}</p>
            <p className="m-0 text-sm">
              The counts can still be shown: choose Show: Counts. A sample with only zero or missing
              counts has to be left out on the load page.
            </p>
          </div>
        )}
      </div>
      {check ? null : (
        <p className="mx-1.5 mt-1.5 text-xs text-text-muted">{caption(show, style)}</p>
      )}
      {table && matrix && !check ? (
        <MatrixTable
          midLengths={props.midLengths}
          dates={props.dates}
          matrix={matrix}
          scores={showScores}
          unit={unit}
          onCsv={() =>
            saveText(
              matrixCsv(props.midLengths, props.dates, matrix),
              `${fileBase.replace(`-${style}`, "")}.csv`,
              "text/csv",
            )
          }
        />
      ) : null}
    </div>
  );
}
