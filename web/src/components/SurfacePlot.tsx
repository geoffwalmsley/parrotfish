// SurfacePlot (DESIGN.md, Components and Plots; board docs/design/surface.html; #108, #129):
// ELEFAN's score surface over `Linf` and `K` (viridis in nine steps, `K` on a log axis, the best
// cell ✕), or the K-scan with `Linf_fix` (`Rn` over `K`), with its toolbar (PNG, SVG, Table),
// legend and caption, and the table view of `score_mat` with its CSV. A click on a cell, or its
// score in the table (by keyboard: the arrow keys, then Enter), chooses the cell whose curves
// "Data and curves" draws; it is marked ◇. The scores are the package's (`RsaFit`); this draws
// them.

import { type KeyboardEvent, type ReactNode, useMemo, useRef, useState } from "react";
import { saveText } from "../app/download";
import { surfaceCsv } from "../app/exports";
import { fixed, grouped } from "../app/format";
import { type HoverPoint, Plot } from "../plot/Plot";
import type { PlotlyHTMLElement } from "../plot/plotly";
import { readToken, VIRIDIS } from "../plot/plotTheme";
import { CELLS_TRACE, cellAt, type SurfaceFit, surfaceFigure } from "../plot/surfaceFigure";
import { useTheme } from "../theme/theme";
import { Button } from "./Button";
import { DownloadIcon } from "./icons";
import { downloadPlot } from "./LfqPlot";

/** A cell of the grid: its row (a `K`) and column (a `Linf`). */
export type Cell = [number, number];

export interface SurfacePlotProps {
  fit: SurfaceFit;
  /** A K-scan (`Linf_fix`): one `Linf`, `Rn` over `K`. */
  kscan: boolean;
  unit: string;
  /** The base of the exports' file names (`parrotfish-alba-ELEFAN`). */
  fileBase: string;
  /** The plot's text summary, for screen readers. */
  label: string;
  /** Whether the fit was stopped: the cells not scored are blank. */
  stopped?: boolean;
  /** Shown first in the toolbar: the view's Surface | Data and curves. */
  toolbarStart?: ReactNode;
  /** The cell chosen, whose curves are drawn in place of the best cell's; null: the best cell. */
  chosen?: Cell | null;
  /** The chosen cell's `Rn`, from the package's `lfqFitCurves` at its parameters. */
  chosenRn?: number | null;
  /** Whether a cell's curves can be drawn (it was scored). */
  canChoose?: (i: number, j: number) => boolean;
  /** A cell was chosen by a click or from the table; null: the best cell. */
  onChoose?: (cell: Cell | null) => void;
  table: boolean;
  onTable: (table: boolean) => void;
  onPlotElement?: (element: PlotlyHTMLElement | null) => void;
}

const HEIGHT = 540;
const KSCAN_HEIGHT = 420;

/** The most cells the table view draws; a larger surface is read from its CSV. */
export const TABLE_CELLS = 20_000;

/** The keys that move between the table's scores, as `[rows, columns]` steps. */
const ARROWS: Record<string, Cell> = {
  ArrowUp: [-1, 0],
  ArrowDown: [1, 0],
  ArrowLeft: [0, -1],
  ArrowRight: [0, 1],
};

function SurfaceTable({
  fit,
  kscan,
  unit,
  chosen,
  canChoose,
  onChoose,
  onCsv,
}: {
  fit: SurfaceFit;
  kscan: boolean;
  unit: string;
  chosen: Cell | null;
  canChoose: (i: number, j: number) => boolean;
  onChoose?: (cell: Cell | null) => void;
  onCsv: () => void;
}) {
  const [rows, cols] = fit.scoreMat.shape;
  const [bi, bj] = fit.best;
  const [di, dj] = chosen ?? fit.best;
  // One score takes the Tab key (the one last focused, else the one drawn); the arrow keys move
  // between them, so that the table is one stop on the way through the page, not hundreds.
  const [focused, setFocused] = useState<Cell | null>(null);
  const stop = useMemo<Cell | null>(() => {
    for (const cell of [focused, [di, dj] as Cell]) {
      if (cell && canChoose(cell[0], cell[1])) return cell;
    }
    for (let i = 0; i < rows; i++) {
      for (let j = 0; j < cols; j++) if (canChoose(i, j)) return [i, j];
    }
    return null;
  }, [focused, di, dj, rows, cols, canChoose]);
  const onKeyDown = (event: KeyboardEvent<HTMLTableElement>) => {
    const at = (event.target as HTMLElement).closest<HTMLElement>("button[data-cell]")?.dataset
      .cell;
    if (!at) return;
    const [i, j] = at.split(",").map(Number) as Cell;
    let step = ARROWS[event.key];
    let from: Cell = [i, j];
    // Home and End: the row's first and last score.
    if (event.key === "Home") {
      from = [i, -1];
      step = [0, 1];
    } else if (event.key === "End") {
      from = [i, cols];
      step = [0, -1];
    }
    if (!step) return;
    event.preventDefault();
    // The next score that way: the cells not scored are stepped over.
    for (
      let a = from[0] + step[0], b = from[1] + step[1];
      a >= 0 && a < rows && b >= 0 && b < cols;
      a += step[0], b += step[1]
    ) {
      if (!canChoose(a, b)) continue;
      event.currentTarget
        .querySelector<HTMLButtonElement>(`button[data-cell="${a},${b}"]`)
        ?.focus();
      return;
    }
  };
  return (
    <div className="mt-3">
      <div className="mb-1.5 flex items-center justify-between gap-3">
        <h2 id="surface-table-title" className="text-sm font-semibold">
          Scores (<span className="font-mono">score_mat</span>) by{" "}
          <span className="font-mono">K</span>
          {kscan ? null : (
            <>
              {" "}
              and <span className="font-mono">Linf</span>
            </>
          )}
        </h2>
        <Button size="sm" icon={<DownloadIcon size={14} />} onClick={onCsv}>
          CSV
        </Button>
      </div>
      {rows * cols > TABLE_CELLS ? (
        <p className="m-0 text-sm text-text-muted">
          {grouped(rows * cols)} scores are too many to list here. The CSV has every one.
        </p>
      ) : (
        <>
          {onChoose ? (
            <p id="surface-table-hint" className="mt-0 mb-1.5 text-xs text-text-muted">
              Choose a score to draw its curves: the arrow keys move between the scores, Enter
              chooses one.
            </p>
          ) : null}
          <section
            aria-labelledby="surface-table-title"
            aria-describedby={onChoose ? "surface-table-hint" : undefined}
            className="max-h-[420px] overflow-auto rounded-panel border border-border bg-surface"
          >
            <table className="border-separate border-spacing-0 text-xs" onKeyDown={onKeyDown}>
              <thead>
                <tr>
                  <th
                    scope="col"
                    className="sticky top-0 left-0 z-20 border-r border-b border-border bg-surface-sunken px-2 py-1 text-left font-semibold whitespace-nowrap"
                  >
                    <span className="font-mono">K</span> (per year)
                  </th>
                  {Array.from(fit.linfs, (linf, j) => (
                    <th
                      // biome-ignore lint/suspicious/noArrayIndexKey: the columns are the grid's Linf, in order
                      key={j}
                      scope="col"
                      className="sticky top-0 z-10 border-b border-border bg-surface-sunken px-2 py-1 text-right font-semibold whitespace-nowrap"
                    >
                      <span className="font-mono">Linf</span> {fixed(linf, 2)} {unit}
                    </th>
                  ))}
                </tr>
              </thead>
              <tbody>
                {Array.from(fit.ks, (k, i) => (
                  // biome-ignore lint/suspicious/noArrayIndexKey: the rows are the grid's K, in order (a K may repeat)
                  <tr key={i}>
                    <th
                      scope="row"
                      className="sticky left-0 border-r border-border bg-surface px-2 py-0.5 text-left font-semibold"
                    >
                      {fixed(k, 3)}
                    </th>
                    {Array.from({ length: cols }, (_, j) => {
                      const score = cellAt(fit.scoreMat, i, j);
                      const best = i === bi && j === bj;
                      const drawn = i === di && j === dj;
                      const text = Number.isNaN(score) ? "not scored" : fixed(score, 3);
                      const where = kscan
                        ? `K ${fixed(k, 3)}`
                        : `Linf ${fixed(fit.linfs[j] as number, 2)} ${unit}, K ${fixed(k, 3)}`;
                      return (
                        <td
                          // biome-ignore lint/suspicious/noArrayIndexKey: the columns are the grid's Linf, in order
                          key={j}
                          className={`px-0.5 py-0 text-right whitespace-nowrap ${drawn ? "bg-accent-soft" : ""} ${best || drawn ? "font-semibold" : ""}`}
                        >
                          {onChoose && canChoose(i, j) ? (
                            <button
                              type="button"
                              data-cell={`${i},${j}`}
                              tabIndex={stop && stop[0] === i && stop[1] === j ? 0 : -1}
                              aria-pressed={drawn}
                              aria-label={`Rn ${text} at ${where}${best ? ", the best" : ""}: draw its curves`}
                              onFocus={() => setFocused([i, j])}
                              onClick={() => onChoose(best ? null : [i, j])}
                              className="min-h-6 min-w-6 scroll-mt-8 scroll-ml-20 rounded-control px-1 font-[inherit] hover:bg-surface-sunken focus-visible:-outline-offset-2"
                            >
                              {text}
                            </button>
                          ) : (
                            <span className="px-1">{text}</span>
                          )}
                          {best ? (
                            <>
                              {" "}
                              <span aria-hidden="true">✕</span>
                              {onChoose && canChoose(i, j) ? null : (
                                <span className="sr-only">, the best</span>
                              )}
                            </>
                          ) : drawn ? (
                            <>
                              {" "}
                              <span aria-hidden="true">◇</span>
                            </>
                          ) : null}
                        </td>
                      );
                    })}
                  </tr>
                ))}
              </tbody>
            </table>
          </section>
        </>
      )}
    </div>
  );
}

const ALWAYS = () => true;

export function SurfacePlot(props: SurfacePlotProps) {
  const { fit, kscan, unit, fileBase, table, stopped = false, onChoose } = props;
  const chosen = props.chosen ?? null;
  const canChoose = props.canChoose ?? ALWAYS;
  const { theme } = useTheme();
  const element = useRef<PlotlyHTMLElement | null>(null);
  const figure = useMemo(() => {
    // `theme` is read so a new theme rebuilds the traces with its tokens.
    void theme;
    return surfaceFigure(fit, { kscan, unit, chosen }, readToken);
  }, [fit, kscan, unit, chosen, theme]);
  // Whether a cell has been chosen since the surface came up: going back to the best cell is
  // then said too, to the screen readers that heard the choice.
  const hadChosen = useRef(false);
  if (chosen) hadChosen.current = true;
  const download = (format: "png" | "svg") => {
    if (element.current)
      downloadPlot(element.current, format, `${fileBase}-${kscan ? "kscan" : "surface"}`);
  };
  const onClick = (point: HoverPoint) => {
    if (!onChoose || point.curveNumber !== CELLS_TRACE) return;
    const [i, j] = Array.isArray(point.pointNumber) ? point.pointNumber : [point.pointNumber, 0];
    if (!canChoose(i, j)) return;
    onChoose(i === fit.best[0] && j === fit.best[1] ? null : [i, j]);
  };
  const what = kscan ? <span className="font-mono">K</span> : "cell";
  return (
    <div className="min-w-0">
      <div className="mb-2.5 flex flex-wrap items-center gap-3">
        {props.toolbarStart}
        <div className="ml-auto flex items-center gap-3">
          <Button
            variant="ghost"
            size="sm"
            icon={<DownloadIcon size={14} />}
            onClick={() => download("png")}
            title="Save the plot as PNG"
          >
            PNG
          </Button>
          <Button
            variant="ghost"
            size="sm"
            icon={<DownloadIcon size={14} />}
            onClick={() => download("svg")}
            title="Save the plot as SVG"
          >
            SVG
          </Button>
          <Button
            variant="ghost"
            size="sm"
            aria-pressed={table}
            onClick={() => props.onTable(!table)}
            className={table ? "bg-surface-sunken text-text" : ""}
          >
            Table
          </Button>
        </div>
      </div>
      <div className="relative rounded-panel border border-border bg-surface px-2 pt-2.5 pb-1.5">
        <Plot
          data={figure.data}
          layout={figure.layout}
          label={props.label}
          className="w-full"
          style={{ height: kscan ? KSCAN_HEIGHT : HEIGHT }}
          onClick={onClick}
          onDrawn={(el) => {
            element.current = el;
            props.onPlotElement?.(el);
          }}
        />
        <div className="flex flex-wrap gap-x-[18px] gap-y-1.5 px-1.5 pt-1.5 pb-0.5 text-xs text-text-muted">
          {kscan ? (
            <span>
              <i
                aria-hidden="true"
                className="mr-1.5 inline-block h-0 w-[22px] border-t-2 border-plot-best align-middle"
              />
              Score <span className="font-mono">Rn</span> of the best curves at each{" "}
              <span className="font-mono">K</span>
            </span>
          ) : (
            <span>
              <i
                aria-hidden="true"
                className="mr-1.5 inline-block h-2.5 w-[36px] align-[-1px]"
                style={{
                  background: `linear-gradient(90deg, ${VIRIDIS.map((c, b) => `${c} ${(b / 9) * 100}% ${((b + 1) / 9) * 100}%`).join(", ")})`,
                }}
              />
              Score <span className="font-mono">Rn</span> of the best curves in each cell (viridis,
              9 steps)
            </span>
          )}
          <span>✕ the best {what}</span>
          {stopped ? <span>Blank: not scored (the fit was stopped)</span> : null}
        </div>
        <div role="status" className="px-1.5 text-xs">
          {chosen ? (
            <p className="mt-1 mb-0.5">
              <span aria-hidden="true">◇ </span>
              <b className="font-semibold">You chose</b>{" "}
              {kscan ? null : (
                <>
                  <span className="font-mono">Linf</span> {fixed(fit.linfs[chosen[1]] as number, 2)}{" "}
                  ·{" "}
                </>
              )}
              <span className="font-mono">K</span> {fixed(fit.ks[chosen[0]] as number, 3)} ·{" "}
              <span className="font-mono">t_anchor</span>{" "}
              {fixed(cellAt(fit.tAnchorMat, chosen[0], chosen[1]), 3)}
              {props.chosenRn != null ? (
                <>
                  {" "}
                  · <span className="font-mono">Rn</span> {fixed(props.chosenRn, 3)}
                </>
              ) : null}
              .{" "}
              <span className="text-text-muted">
                “Data and curves” draws its curves; the estimates stay the best {what}'s.
              </span>
            </p>
          ) : hadChosen.current ? (
            <p className="sr-only">
              Back to the best {kscan ? "K" : "cell"}: “Data and curves” draws its curves.
            </p>
          ) : null}
        </div>
      </div>
      <p className="mx-1.5 mt-1.5 text-xs text-text-muted">
        {kscan ? (
          <>
            TropFishR's K-scan: <span className="font-mono">ELEFAN</span> with{" "}
            <span className="font-mono">Linf_fix</span> scores each{" "}
            <span className="font-mono">K</span> of <span className="font-mono">K_range</span> at
            one <span className="font-mono">Linf</span>.
            {onChoose ? " Click a point to draw its curves." : null}
          </>
        ) : (
          <>
            TropFishR draws this with <span className="font-mono">terrain.colors</span>; parrotfish
            uses a perceptual scale that reads in greyscale and with colour-blindness.
            {onChoose ? " Click a cell to draw its curves." : null}
          </>
        )}
        {onChoose ? " With the keyboard, choose its score in the table." : null}
      </p>
      {table ? (
        <SurfaceTable
          fit={fit}
          kscan={kscan}
          unit={unit}
          chosen={chosen}
          canChoose={canChoose}
          onChoose={onChoose}
          onCsv={() => saveText(surfaceCsv(fit), `${fileBase}-score_mat.csv`, "text/csv")}
        />
      ) : null}
    </div>
  );
}
