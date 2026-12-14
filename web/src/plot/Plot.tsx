// A Plotly plot in the app's theme (DESIGN.md, "Plots"): the one theme from the tokens, redrawn
// when the theme changes. The plots of #23 and #24 (LfqPlot, the fitness chart) are built on it.
// It loads Plotly's partial bundle on first use, so the pages without a plot do not.

import { useEffect, useRef } from "react";
import { useTheme } from "../theme/theme";
import type { Data, Layout } from "./plotly";
import { PLOT_CONFIG, themedLayout } from "./plotTheme";

export interface PlotProps {
  /** The traces. */
  data: Data[];
  /** The plot's own layout, merged over the theme's (`themedLayout`). */
  layout?: Partial<Layout>;
  /**
   * What the plot shows, for screen readers: what, how many, the curves' parameters (Plotly's
   * plots are not accessible on their own; DESIGN.md, "Rules for every plot").
   */
  label: string;
  className?: string;
}

export function Plot({ data, layout, label, className }: PlotProps) {
  const ref = useRef<HTMLDivElement>(null);
  const { theme } = useTheme();

  useEffect(() => {
    const element = ref.current;
    if (!element) return;
    let live = true;
    // `theme` is read so that a new theme redraws with its tokens.
    element.dataset.plotTheme = theme;
    void import("./plotly").then(({ default: Plotly }) => {
      if (live) void Plotly.react(element, data, themedLayout(layout), PLOT_CONFIG);
    });
    return () => {
      live = false;
    };
  }, [data, layout, theme]);

  useEffect(() => {
    const element = ref.current;
    return () => {
      if (element) void import("./plotly").then(({ default: Plotly }) => Plotly.purge(element));
    };
  }, []);

  return <div ref={ref} role="img" aria-label={label} className={className} />;
}
