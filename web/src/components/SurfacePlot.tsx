// SurfacePlot (DESIGN.md, Components and Plots; board docs/design/surface.html; #108): ELEFAN's
// score surface over `Linf` and `K` (viridis in nine steps, `K` on a log axis, the best cell ✕),
// or the K-scan with `Linf_fix` (`Rn` over `K`), with its toolbar (PNG, SVG, Table), legend and
// caption, and the table view of `score_mat` with its CSV. The scores are the package's
// (`RsaFit`); this draws them. Clicking a cell to draw its curves is #129.

import { type ReactNode, useMemo, useRef } from "react";
import { saveText } from "../app/download";
import { surfaceCsv } from "../app/exports";
import { fixed, grouped } from "../app/format";
import { Plot } from "../plot/Plot";
import type { PlotlyHTMLElement } from "../plot/plotly";
import { readToken, VIRIDIS } from "../plot/plotTheme";
import { cellAt, type SurfaceFit, surfaceFigure } from "../plot/surfaceFigure";
import { useTheme } from "../theme/theme";
import { Button } from "./Button";
import { DownloadIcon } from "./icons";
import { downloadPlot } from "./LfqPlot";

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
  table: boolean;
  onTable: (table: boolean) => void;
  onPlotElement?: (element: PlotlyHTMLElement | null) => void;
}

const HEIGHT = 540;
const KSCAN_HEIGHT = 420;

/** The most cells the table view draws; a larger surface is read from its CSV. */
export const TABLE_CELLS = 20_000;

function SurfaceTable({
  fit,
  kscan,
  unit,
  onCsv,
}: {
  fit: SurfaceFit;
  kscan: boolean;
  unit: string;
  onCsv: () => void;
}) {
  const [rows, cols] = fit.scoreMat.shape;
  const [bi, bj] = fit.best;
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
        <section
          // biome-ignore lint/a11y/noNoninteractiveTabindex: a region that scrolls takes the focus, to scroll by keyboard
          tabIndex={0}
          aria-labelledby="surface-table-title"
          className="max-h-[420px] overflow-auto rounded-panel border border-border bg-surface"
        >
          <table className="border-separate border-spacing-0 text-xs">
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
                    return (
                      <td
                        // biome-ignore lint/suspicious/noArrayIndexKey: the columns are the grid's Linf, in order
                        key={j}
                        className={`px-2 py-0.5 text-right whitespace-nowrap ${best ? "bg-accent-soft font-semibold" : ""}`}
                      >
                        {Number.isNaN(score) ? "not scored" : fixed(score, 3)}
                        {best ? (
                          <>
                            {" "}
                            <span aria-hidden="true">✕</span>
                            <span className="sr-only">, the best</span>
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
      )}
    </div>
  );
}

export function SurfacePlot(props: SurfacePlotProps) {
  const { fit, kscan, unit, fileBase, table, stopped = false } = props;
  const { theme } = useTheme();
  const element = useRef<PlotlyHTMLElement | null>(null);
  const figure = useMemo(() => {
    // `theme` is read so a new theme rebuilds the traces with its tokens.
    void theme;
    return surfaceFigure(fit, { kscan, unit }, readToken);
  }, [fit, kscan, unit, theme]);
  const download = (format: "png" | "svg") => {
    if (element.current)
      downloadPlot(element.current, format, `${fileBase}-${kscan ? "kscan" : "surface"}`);
  };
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
          <span>✕ the best {kscan ? <span className="font-mono">K</span> : "cell"}</span>
          {stopped ? <span>Blank: not scored (the fit was stopped)</span> : null}
        </div>
      </div>
      <p className="mx-1.5 mt-1.5 text-xs text-text-muted">
        {kscan ? (
          <>
            TropFishR's K-scan: <span className="font-mono">ELEFAN</span> with{" "}
            <span className="font-mono">Linf_fix</span> scores each{" "}
            <span className="font-mono">K</span> of <span className="font-mono">K_range</span> at
            one <span className="font-mono">Linf</span>.
          </>
        ) : (
          <>
            TropFishR draws this with <span className="font-mono">terrain.colors</span>; parrotfish
            uses a perceptual scale that reads in greyscale and with colour-blindness.
          </>
        )}
      </p>
      {table ? (
        <SurfaceTable
          fit={fit}
          kscan={kscan}
          unit={unit}
          onCsv={() => saveText(surfaceCsv(fit), `${fileBase}-score_mat.csv`, "text/csv")}
        />
      ) : null}
    </div>
  );
}
