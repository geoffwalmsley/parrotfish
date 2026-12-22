// A Plotly plot in the app's theme (DESIGN.md, "Plots"): the one theme from the tokens, redrawn
// when the theme changes. The plots of #23 and #24 (LfqPlot, the fitness chart) are built on it.
// It loads Plotly's partial bundle on first use, so the pages without a plot do not.

import { type CSSProperties, useEffect, useRef } from "react";
import { useTheme } from "../theme/theme";
import type { Data, Layout, PlotlyHTMLElement } from "./plotly";
import { PLOT_CONFIG, themedLayout } from "./plotTheme";

/** The point under the pointer: its trace and its index (`[row, column]` in a heatmap). */
export interface HoverPoint {
  curveNumber: number;
  pointNumber: number | [number, number];
}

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
  style?: CSSProperties;
  /** The pointer moved onto a point. */
  onHover?: (point: HoverPoint) => void;
  /** The pointer left the points. */
  onUnhover?: () => void;
  /** A point was clicked (a click, not a drag). */
  onClick?: (point: HoverPoint) => void;
  /** The plot's element once Plotly has drawn it (for exports), and null when it goes. */
  onDrawn?: (element: PlotlyHTMLElement | null) => void;
}

type Listening = PlotlyHTMLElement & {
  on: (event: string, handler: (event: { points?: HoverPoint[] }) => void) => void;
  removeAllListeners?: (event: string) => void;
};

export function Plot({
  data,
  layout,
  label,
  className,
  style,
  onHover,
  onUnhover,
  onClick,
  onDrawn,
}: PlotProps) {
  const ref = useRef<HTMLDivElement>(null);
  const { theme } = useTheme();
  // The latest handlers, so that Plotly's listeners, bound once, call them.
  const handlers = useRef({ onHover, onUnhover, onClick, onDrawn });
  handlers.current = { onHover, onUnhover, onClick, onDrawn };
  const bound = useRef(false);

  useEffect(() => {
    const element = ref.current;
    if (!element) return;
    let live = true;
    // `theme` is read so that a new theme redraws with its tokens.
    element.dataset.plotTheme = theme;
    void import("./plotly").then(async ({ default: Plotly }) => {
      if (!live) return;
      const plot = (await Plotly.react(
        element,
        data,
        themedLayout(layout),
        PLOT_CONFIG,
      )) as Listening;
      if (!live) return;
      if (!bound.current) {
        bound.current = true;
        plot.on("plotly_hover", (event) => {
          const point = event.points?.[0];
          if (point) handlers.current.onHover?.(point);
        });
        plot.on("plotly_unhover", () => handlers.current.onUnhover?.());
        plot.on("plotly_click", (event) => {
          const point = event.points?.[0];
          if (point) handlers.current.onClick?.(point);
        });
      }
      handlers.current.onDrawn?.(plot);
    });
    return () => {
      live = false;
    };
  }, [data, layout, theme]);

  const mounted = useRef(false);
  useEffect(() => {
    const element = ref.current;
    mounted.current = true;
    return () => {
      mounted.current = false;
      handlers.current.onDrawn?.(null);
      if (!element) return;
      void import("./plotly").then(({ default: Plotly }) => {
        // Not when it is mounted again: React's strict mode (the dev server) unmounts and mounts
        // once at the start, and a purge that came after the second mount's plot would wipe it.
        if (!mounted.current) Plotly.purge(element);
      });
    };
  }, []);

  return <div ref={ref} role="img" aria-label={label} className={className} style={style} />;
}
