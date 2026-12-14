// The load page's plot of the counts (DESIGN.md, Plots: `plot.lfq(lfq, Fname = "catch")`), in
// its panel with the HTML legend. The samples' positions come from the WebAssembly package
// (`LfqData.yearDecimals()`); the figure is built in ./countsFigure.ts.

import type { LfqArrays } from "parrotfish-wasm";
import { useEffect, useMemo, useState } from "react";
import { formatAsRead } from "../data/check";
import { useTheme } from "../theme/theme";
import { loadParrotfish } from "../wasm/parrotfish";
import { countsFigure } from "./countsFigure";
import { Plot } from "./Plot";
import { readToken } from "./plotTheme";

export interface CountsPlotProps {
  /** The data in use. */
  lfq: LfqArrays;
  /** What the data is called (the file's name), for the plot's label. */
  name: string;
  /** The length unit, a label. */
  unit: string;
  /** The plot's height in pixels. */
  height?: number;
}

/** The samples' dates as decimal years, from the package (R's `date2yeardec`). */
function useYearDecimals(lfq: LfqArrays): number[] | null {
  const [years, setYears] = useState<{ of: LfqArrays; years: number[] } | null>(null);
  useEffect(() => {
    let live = true;
    loadParrotfish()
      .then((pf) => {
        using data = pf.LfqData.fromArrays(lfq);
        const y = data.yearDecimals();
        if (live) setYears({ of: lfq, years: Array.from(y) });
      })
      .catch(() => {
        // Data the package rejects (no sample left in use) has no plot; the page says why.
      });
    return () => {
      live = false;
    };
  }, [lfq]);
  return years && years.of === lfq ? years.years : null;
}

export function CountsPlot({ lfq, name, unit, height = 560 }: CountsPlotProps) {
  const { theme } = useTheme();
  const years = useYearDecimals(lfq);
  // biome-ignore lint/correctness/useExhaustiveDependencies: a new theme gives new token values.
  const figure = useMemo(() => {
    if (!years) return null;
    const fig = countsFigure(lfq, years, unit, readToken);
    return { data: fig.data, layout: { ...fig.layout, height } };
  }, [lfq, years, unit, height, theme]);
  const [rows, cols] = lfq.catch.shape;
  const dates = [...lfq.dates].sort();
  const label =
    `Counts of ${name} by sample, as TropFishR's plot.lfq draws them with Fname = "catch": ` +
    `${rows} length classes from ${formatAsRead(lfq.midLengths[0] as number)} to ` +
    `${formatAsRead(lfq.midLengths[rows - 1] as number)} ${unit}, ${cols} samples from ` +
    `${dates[0]} to ${dates[dates.length - 1]}. Each bar is the count of a length class, to the ` +
    "left of its sample's date. The table beside it holds the same counts.";
  return (
    <figure className="m-0 min-w-0 rounded-panel border border-border bg-surface px-2 pt-2.5 pb-1.5">
      {figure ? (
        <Plot data={figure.data} layout={figure.layout} label={label} className="w-full" />
      ) : (
        <div role="img" aria-label={label} style={{ height }} />
      )}
      <figcaption className="flex flex-wrap items-center gap-x-[18px] gap-y-1.5 px-1.5 pt-1.5 pb-0.5 text-xs text-text-muted">
        <span>
          <i className="mr-1.5 inline-block h-2.5 w-3.5 bg-plot-count align-[-2px]" />
          Count, by length class, to the left of each sample's date
        </span>
      </figcaption>
    </figure>
  );
}
