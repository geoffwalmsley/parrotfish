// The analysis workspace's settings (DESIGN.md, "The flow and the screens"; #23): the rail's
// Restructure and Growth curves sections and the plot's toolbar. In memory only, like the data
// (src/app/store.ts, which the load page fills); kept apart from it so the load page and the
// workspace each own their slice. The settings are what the user typed: the numbers they give
// come from the WebAssembly package (src/app/analysis.ts).

import { create } from "zustand";

/** Where the plot's growth curves come from: none, entered by hand, or a fit (#24). */
export type CurveSource = "none" | "entered" | "fitted";

/** The growth parameters typed in the rail, as typed (DESIGN.md: "Settings show what the user typed"). */
export interface EnteredCurves {
  Linf: string;
  K: string;
  tAnchor: string;
  /** Whether the seasonal parameters `C` and `ts` are used. */
  seasonal: boolean;
  C: string;
  ts: string;
}

export type PlotShow = "scores" | "counts";
export type PlotStyle = "bars" | "heatmap";

export interface WorkspaceSettings {
  /** `MA`, as typed: an odd whole number for `lfqRestructure`. TropFishR's default is 5. */
  ma: string;
  /** `addl.sqrt`. TropFishR's default is `FALSE`. */
  addlSqrt: boolean;
  curveSource: CurveSource;
  entered: EnteredCurves;
  /** Show: the restructured scores (`rcounts`) or the counts read (`catch`). */
  show: PlotShow;
  /** Style: `plot.lfq`'s bars, or a heatmap. */
  style: PlotStyle;
  /** The shading of the scores behind the bars (`plot.lfq`'s `image()`). */
  shading: boolean;
  /** The plotted matrix as a table, under the plot. */
  table: boolean;
}

export interface WorkspaceState extends WorkspaceSettings {
  set: (settings: Partial<WorkspaceSettings>) => void;
  setEntered: (entered: Partial<EnteredCurves>) => void;
  /** Back to the defaults. */
  reset: () => void;
}

/** TropFishR's defaults (`MA = 5`, `addl.sqrt = FALSE`), no curves, the scores as bars, shaded. */
export const WORKSPACE_DEFAULTS: WorkspaceSettings = {
  ma: "5",
  addlSqrt: false,
  curveSource: "none",
  entered: { Linf: "", K: "", tAnchor: "", seasonal: false, C: "", ts: "" },
  show: "scores",
  style: "bars",
  shading: true,
  table: false,
};

export const useWorkspaceStore = create<WorkspaceState>()((set) => ({
  ...WORKSPACE_DEFAULTS,
  set: (settings) => set(settings),
  setEntered: (entered) => set((state) => ({ entered: { ...state.entered, ...entered } })),
  reset: () => set(WORKSPACE_DEFAULTS),
}));
