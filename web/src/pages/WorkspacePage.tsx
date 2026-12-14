// The analysis workspace (DESIGN.md, "Layout"; board docs/design/restructure.html): the app bar,
// then three columns that stay put: the settings rail (304px), the plot (the rest, at least
// 640px) and the estimates (320px). Below 1024px they stack, in the same order. #23 builds the
// rail's sections 1 Data, 2 Restructure and 3 Growth curves, the plot of the restructured data
// with the curves, and the estimates' empty state; section 4 Fit and the results are #24's.

import { type ReactNode, useMemo } from "react";
import { type Analysis, analyse, type CurvePar } from "../app/analysis";
import { fileStem, fixed, plain } from "../app/format";
import { hrefOf, navigate } from "../app/routes";
import { type LoadedData, summarise, useLoadedData } from "../app/store";
import { useWorkspaceStore, type WorkspaceSettings } from "../app/workspace";
import { AppBar, LfqPlot } from "../components";
import { useDebounced } from "../hooks/useDebounced";
import { useParrotfish } from "../hooks/useParrotfish";
import { Rail } from "./workspace/Rail";

function Name({ children }: { children: string }) {
  return <span className="font-mono">{children}</span>;
}

/** The curves' parameters as the legend and the summary say them: as typed, R's names. */
function parList(par: CurvePar, seasonal: boolean): string {
  const items = [`Linf ${plain(par.Linf)}`, `K ${plain(par.K)}`, `t_anchor ${plain(par.tAnchor)}`];
  if (seasonal) items.push(`C ${plain(par.C)}`, `ts ${plain(par.ts)}`);
  return items.join(", ");
}

/** The plot's text summary for screen readers (DESIGN.md, "Rules for every plot"). */
function plotLabel(
  data: LoadedData,
  analysis: Analysis,
  settings: Pick<WorkspaceSettings, "show" | "style" | "shading" | "entered">,
  ma: number | undefined,
): string {
  const s = summarise(data);
  const what =
    settings.show === "scores"
      ? `Restructured scores of ${fileStem(s.fileName)} (lfqRestructure, MA ${ma})`
      : `Counts of ${fileStem(s.fileName)}`;
  const how =
    settings.style === "heatmap"
      ? "as a heatmap"
      : settings.show === "scores" && settings.shading
        ? "as bars over a shading of the scores"
        : "as bars";
  let text = `${what}: ${s.nLengths} length classes by ${s.nSamples} samples, ${s.firstDate} to ${s.lastDate}, ${how}.`;
  if (analysis.par && analysis.fit) {
    text += ` Growth curves entered: ${parList(analysis.par, settings.entered.seasonal)}; Rn ${fixed(analysis.fit.fESP, 3)}.`;
  }
  return text;
}

function Estimates({ analysis }: { analysis: Analysis | null }) {
  const fit = analysis?.fit;
  return (
    <aside
      aria-labelledby="estimates-title"
      className="border-border bg-surface px-4 pt-4 pb-6 max-lg:border-t lg:border-l"
    >
      <h2 id="estimates-title" className="text-md">
        Estimates
      </h2>
      <div className="mt-3 rounded-panel border border-dashed border-border-strong p-4 text-sm text-text-muted">
        <p className="m-0">
          No fit yet.
          {fit ? (
            <>
              {" "}
              The curves on the plot are the ones you entered; their score is{" "}
              <b className="text-text">
                <Name>Rn</Name> {fixed(fit.fESP, 3)}
              </b>
              .
            </>
          ) : null}
        </p>
        <p className="mt-3 mb-0">
          Set up the fit in step 4 and run it to estimate <Name>Linf</Name>, <Name>K</Name> and{" "}
          <Name>t_anchor</Name>.
        </p>
      </div>
    </aside>
  );
}

function Workspace({ data }: { data: LoadedData }) {
  const { pf, error } = useParrotfish();
  const ma = useWorkspaceStore((s) => s.ma);
  const addlSqrt = useWorkspaceStore((s) => s.addlSqrt);
  const curveSource = useWorkspaceStore((s) => s.curveSource);
  const entered = useWorkspaceStore((s) => s.entered);
  const show = useWorkspaceStore((s) => s.show);
  const style = useWorkspaceStore((s) => s.style);
  const shading = useWorkspaceStore((s) => s.shading);
  const table = useWorkspaceStore((s) => s.table);
  const set = useWorkspaceStore((s) => s.set);

  // Live, no Apply: the numbers follow the settings 150 ms after the last change.
  const settings = useDebounced(
    useMemo(() => ({ ma, addlSqrt, curveSource, entered }), [ma, addlSqrt, curveSource, entered]),
  );
  const analysis = useMemo(() => (pf ? analyse(pf, data, settings) : null), [pf, data, settings]);
  const restructuredMa = analysis?.restructured?.ma;

  let subtitle: ReactNode;
  if (show === "counts") subtitle = <>the counts as read</>;
  else if (restructuredMa !== undefined)
    subtitle = (
      <>
        <Name>lfqRestructure</Name>, <Name>MA</Name> {restructuredMa}
        {analysis?.restructured?.addlSqrt ? (
          <>
            , <Name>addl.sqrt</Name>
          </>
        ) : null}
      </>
    );
  if (analysis?.fit && subtitle) subtitle = <>{subtitle}, with the curves you entered</>;

  let plot: ReactNode;
  if (error) {
    plot = (
      <p role="alert" className="text-danger">
        The WebAssembly package did not load: {error}
      </p>
    );
  } else if (!analysis) {
    plot = (
      <p className="text-sm text-text-muted" aria-live="polite">
        Loading…
      </p>
    );
  } else {
    plot = (
      <LfqPlot
        midLengths={data.lfq.midLengths}
        dates={data.lfq.dates}
        yearDecimals={analysis.yearDecimals}
        counts={data.lfq.catch}
        scores={analysis.restructured?.rcounts ?? null}
        scoresError={analysis.error ?? analysis.fieldErrors.ma ?? null}
        lines={analysis.lines}
        curvesLabel={
          analysis.par && analysis.fit
            ? `Entered curves: ${parList(analysis.par, entered.seasonal)}`
            : null
        }
        unit={data.unit}
        dataName={fileStem(data.fileName)}
        label={plotLabel(data, analysis, { show, style, shading, entered }, restructuredMa)}
        show={show}
        style={style}
        shading={shading}
        table={table}
        onChange={set}
      />
    );
  }

  return (
    <>
      <aside
        aria-label="Settings"
        className="border-border bg-surface pt-1 pb-6 max-lg:border-b lg:overflow-y-auto lg:border-r"
      >
        <Rail data={data} analysis={analysis} onChangeData={() => navigate("load")} />
      </aside>
      <main className="min-w-0 px-5 pt-4 pb-6">
        <div className="mb-2.5 flex flex-wrap items-baseline gap-x-3 gap-y-1">
          <h1 className="text-xl" style={{ letterSpacing: "-0.01em" }}>
            Restructured data
          </h1>
          {subtitle ? <span className="text-sm text-text-muted">{subtitle}</span> : null}
        </div>
        {plot}
      </main>
      <Estimates analysis={analysis} />
    </>
  );
}

export function WorkspacePage() {
  const data = useLoadedData();
  return (
    <>
      <AppBar
        homeHref={hrefOf("load")}
        data={data ? summarise(data) : null}
        onChangeData={() => navigate("load")}
      />
      <div className="grid min-h-[calc(100vh-3rem)] grid-cols-1 content-start lg:content-stretch lg:grid-cols-[304px_minmax(640px,1fr)_320px]">
        {data ? (
          <Workspace data={data} />
        ) : (
          <>
            <aside
              aria-label="Settings"
              className="border-border bg-surface max-lg:border-b lg:overflow-y-auto lg:border-r"
            />
            <main className="min-w-0 px-5 pt-4 pb-6">
              <h1 className="text-xl">Restructured data</h1>
              <p className="mt-2 text-sm text-text-muted">
                No data loaded. <a href={hrefOf("load")}>Load length-frequency data</a> to start.
              </p>
            </main>
            <Estimates analysis={null} />
          </>
        )}
      </div>
    </>
  );
}
