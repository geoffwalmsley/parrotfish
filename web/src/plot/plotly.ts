// Plotly.js as a partial bundle (DESIGN.md, "Plots"): the core and the three traces the app
// draws, `bar` (plot.lfq's bars), `heatmap` (the shading, the Heatmap style, the score surface)
// and `scatter` (growth curves, the fitness per generation). Not the full build of about 3.5 MB.
// Import Plotly from here only, so no other trace is ever bundled.

import bar from "plotly.js/lib/bar";
import Plotly from "plotly.js/lib/core";
import heatmap from "plotly.js/lib/heatmap";
import scatter from "plotly.js/lib/scatter";

Plotly.register([bar, heatmap, scatter]);

export default Plotly;
export type { Config, Data, Layout, PlotlyHTMLElement } from "plotly.js/lib/core";
