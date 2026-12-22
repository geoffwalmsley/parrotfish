// The analysis workspace (DESIGN.md, "Layout"; boards docs/design/restructure.html, fit.html,
// results.html and surface.html): the app bar, then three columns that stay put: the settings rail (304px), the
// plot (the rest, at least 640px) and the estimates (320px). Below 1024px they stack, in the same
// order. #23 built the rail's sections 1 Data, 2 Restructure and 3 Growth curves, the plot of the
// restructured data with the curves, and the estimates' empty state; #24 the rail's section 4 Fit,
// the progress panel under the plot, and the results in the estimates column; #107 the same for
// ELEFAN_SA; #108 ELEFAN, whose score surface (or K-scan) the middle column shows, with "Data and
// curves" to go back to the data and the best cell's curves; #129 the curves of a cell chosen on
// the surface, in place of the best cell's (a view: the estimates stay the fit's).

import { type ReactNode, useEffect, useMemo, useRef, useState } from "react";
import tropfishrCommit from "../../../reference/TROPFISHR_COMMIT?raw";
import { type Analysis, analyse, type CurvePar, type FittedCurves } from "../app/analysis";
import { exportName } from "../app/exports";
import {
  cellDrawable,
  cellPar,
  chosenCellOf,
  clock,
  currentRun,
  type FitRun,
  howItEnded,
  type RsaRun,
  type SaRun,
  seasonalOf,
  seconds,
  seedOf,
  unitOf,
  useFitStore,
} from "../app/fit";
import { cancelFit, stopFit } from "../app/fitRunner";
import { fileStem, fixed, grouped, plain } from "../app/format";
import { hrefOf, navigate } from "../app/routes";
import { type LoadedData, summarise, useLoadedData } from "../app/store";
import { useWorkspaceStore, type WorkspaceSettings } from "../app/workspace";
import {
  AppBar,
  Badge,
  Button,
  ChevronRightIcon,
  downloadPlot,
  Estimates as EstimatesTable,
  ExportPanel,
  FitProgress,
  LfqPlot,
  RunList,
  Segmented,
  SurfacePlot,
} from "../components";
import { useDebounced } from "../hooks/useDebounced";
import { useParrotfish } from "../hooks/useParrotfish";
import type { PlotlyHTMLElement } from "../plot/plotly";
import type { Parrotfish } from "../wasm/parrotfish";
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

/** The fitted curves' parameters, rounded by the number rules (DESIGN.md). */
function fittedList(run: FitRun): string {
  const f = run.fit;
  const items = [
    `Linf ${fixed(f.Linf, 2)}`,
    `K ${fixed(f.K, 3)}`,
    `t_anchor ${fixed(f.tAnchor, 3)}`,
  ];
  if (seasonalOf(run)) items.push(`C ${fixed(f.C, 2)}`, `ts ${fixed(f.ts, 2)}`);
  return items.join(", ");
}

/** A chosen cell's parameters, rounded by the number rules, and its score from the package. */
function cellList(par: CurvePar, rn: number, seasonal: boolean): string {
  const items = [
    `Linf ${fixed(par.Linf, 2)}`,
    `K ${fixed(par.K, 3)}`,
    `t_anchor ${fixed(par.tAnchor, 3)}`,
  ];
  if (seasonal) items.push(`C ${fixed(par.C, 2)}`, `ts ${fixed(par.ts, 2)}`);
  return `${items.join(", ")}; Rn ${fixed(rn, 3)}`;
}

/**
 * The legend's line for the curves drawn; `cellDrawn` when they are those of a cell chosen on
 * `ELEFAN`'s surface, not the fit's.
 */
function curvesLabel(
  analysis: Analysis,
  run: FitRun | null,
  seasonal: boolean,
  fitting: boolean,
  cellDrawn: boolean,
): string | null {
  if (fitting || !analysis.par || !analysis.fit) return null;
  if (analysis.curves === "fitted" && run) {
    const stopped =
      run.stoppedAt === null
        ? ""
        : run.method === "ELEFAN"
          ? ` (stopped after ${grouped(run.stoppedAt)} cells)`
          : ` (stopped at ${unitOf(run)} ${run.stoppedAt})`;
    if (cellDrawn && run.method === "ELEFAN") {
      const what = run.options.linfFix !== null ? "K" : "cell";
      return `Fitted${stopped}, a ${what} you chose: ${cellList(analysis.par, analysis.fit.fESP, seasonalOf(run))}`;
    }
    const best =
      run.method === "ELEFAN" ? `, the best ${run.options.linfFix !== null ? "K" : "cell"}` : "";
    return `Fitted${stopped}${best}: ${fittedList(run)}`;
  }
  return `Entered curves: ${parList(analysis.par, seasonal)}`;
}

/** The plot's text summary for screen readers (DESIGN.md, "Rules for every plot"). */
function plotLabel(
  data: LoadedData,
  analysis: Analysis,
  settings: Pick<WorkspaceSettings, "show" | "style" | "shading" | "entered">,
  ma: number | undefined,
  curves: string | null,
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
  if (curves && analysis.curves === "entered" && analysis.fit) {
    text += ` Growth curves entered: ${parList(analysis.par as CurvePar, settings.entered.seasonal)}; Rn ${fixed(analysis.fit.fESP, 3)}.`;
  } else if (curves) {
    text += ` Growth curves ${curves}.`;
  }
  return text;
}

/** The surface's subtitle: `ELEFAN`, the grid, `MA` (board: "ELEFAN, 30 × 30 cells, MA 7"). */
function surfaceSubtitle(run: RsaRun): ReactNode {
  const [rows, cols] = run.fit.scoreMat.shape;
  return (
    <>
      <Name>ELEFAN</Name>,{" "}
      {run.options.linfFix !== null ? (
        <>
          {grouped(rows)} values of <Name>K</Name> at <Name>Linf_fix</Name>{" "}
          {plain(run.options.linfFix)}
        </>
      ) : (
        <>
          {grouped(cols)} × {grouped(rows)} cells
        </>
      )}
      , <Name>MA</Name> {run.options.ma}
    </>
  );
}

/**
 * The surface's text summary for screen readers (DESIGN.md, "Rules for every plot"); `chosen`
 * is the cell whose curves are drawn in place of the best cell's, and `rn` its score.
 */
function surfaceLabel(run: RsaRun, chosen: [number, number] | null, rn: number | null): string {
  const [rows, cols] = run.fit.scoreMat.shape;
  const f = run.fit;
  const ks = `${rows} values of K, ${fixed(f.ks[0] as number, 3)} to ${fixed(f.ks[rows - 1] as number, 3)} on a log scale`;
  const what =
    run.options.linfFix !== null
      ? `K-scan of ELEFAN at Linf_fix ${plain(run.options.linfFix)}: the score Rn over ${ks}`
      : `Score surface of ELEFAN: the score Rn over ${cols} values of Linf, ${fixed(f.linfs[0] as number, 2)} to ${fixed(f.linfs[cols - 1] as number, 2)}, by ${ks}`;
  const stopped =
    run.stoppedAt !== null
      ? ` Stopped after ${grouped(run.stoppedAt)} of ${grouped(run.nCells)} cells.`
      : "";
  let drawn = "";
  if (chosen) {
    const par = cellPar(run, chosen);
    drawn = ` Chosen, and drawn on Data and curves: Linf ${fixed(par.Linf, 2)}, K ${fixed(par.K, 3)}, t_anchor ${fixed(par.tAnchor, 3)}${rn === null ? "" : `, Rn ${fixed(rn, 3)}`}.`;
  }
  return `${what}; MA ${run.options.ma}.${stopped} The best: Linf ${fixed(f.Linf, 2)}, K ${fixed(f.K, 3)}, t_anchor ${fixed(f.tAnchor, 3)}, Rn ${fixed(f.RnMax, 3)}.${drawn} The table lists every score, and chooses the one whose curves are drawn.`;
}

function EstimatesEmpty({ analysis }: { analysis: Analysis | null }) {
  const fit = analysis?.curves === "entered" ? analysis.fit : null;
  return (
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
  );
}

/** The versions the exports record: the package's, and the TropFishR commit the port follows. */
function versionsOf(pf: Parrotfish | null) {
  return { parrotfish: pf?.version() ?? "unknown", tropfishr: tropfishrCommit.trim() };
}

function Estimates({
  analysis,
  pf,
  plotElement,
}: {
  analysis: Analysis | null;
  pf?: Parrotfish | null;
  plotElement?: () => PlotlyHTMLElement | null;
}) {
  const phase = useFitStore((s) => s.phase.phase);
  const run = useFitStore(currentRun);
  const maxOf = (r: FitRun) =>
    r.method === "ELEFAN_SA" ? r.maxit : r.method === "ELEFAN" ? r.nCells : r.options.maxiter;
  const runs = useFitStore((s) => s.runs);
  const select = useFitStore((s) => s.select);
  let body: ReactNode;
  if (phase === "running") {
    body = (
      <div className="mt-3 flex items-start gap-2 rounded-panel bg-accent-soft p-3 text-sm text-text">
        <ChevronRightIcon size={12} className="mt-1 flex-none text-accent" />
        <span>
          Fitting. The estimates and the fitted curves appear when the fit ends, or when you stop
          it.
        </span>
      </div>
    );
  } else if (run) {
    const element = plotElement?.() ?? null;
    body = (
      <>
        <p className="mt-1 mb-0 text-xs text-text-muted">
          <Name>{run.method}</Name> · {run.data.fileName} · <Name>MA</Name> {run.options.ma}
          {run.method === "ELEFAN" ? (
            <>
              {run.options.linfFix !== null ? " · K-scan" : ""} · {run.options.method}
            </>
          ) : (
            <>
              {" "}
              · seed <span className="font-mono">{seedOf(run)}</span>
            </>
          )}{" "}
          · run #{run.id}
        </p>
        {run.stoppedAt !== null ? (
          <p className="mt-1.5 mb-0">
            <Badge tone="warning">
              {run.method === "ELEFAN"
                ? `Stopped after ${grouped(run.stoppedAt)} of ${grouped(maxOf(run))} cells`
                : `Stopped at ${unitOf(run)} ${run.stoppedAt} of ${maxOf(run)}`}
            </Badge>
          </p>
        ) : null}
        <EstimatesTable
          fit={{ ...run.fit, seasonalised: seasonalOf(run) }}
          unit={run.data.unit}
          method={run.method}
        />
        <ExportPanel
          run={run}
          versions={versionsOf(pf ?? null)}
          onSvg={element ? (fileName) => downloadPlot(element, "svg", fileName) : null}
        />
        <hr className="my-4 border-0 border-t border-border" />
        <RunList runs={runs} current={run.id} onSelect={select} />
      </>
    );
  } else {
    body = <EstimatesEmpty analysis={analysis} />;
  }
  return (
    <aside
      aria-labelledby="estimates-title"
      className="border-border bg-surface px-4 pt-4 pb-6 max-lg:border-t lg:border-l"
    >
      <h2 id="estimates-title" className="text-md">
        Estimates
      </h2>
      {body}
    </aside>
  );
}

/** Re-renders every quarter second while `on`, for the elapsed time. */
function useTicking(on: boolean): void {
  const [, setTick] = useState(0);
  useEffect(() => {
    if (!on) return;
    const id = setInterval(() => setTick((t) => t + 1), 250);
    return () => clearInterval(id);
  }, [on]);
}

/** The progress panel of a finished or stopped `ELEFAN_SA` run. */
function SaProgressPanel({ run }: { run: SaRun }) {
  const { keep, discard } = useFitStore.getState();
  const stopped = run.stoppedAt !== null;
  return (
    <FitProgress
      method="ELEFAN_SA"
      state={stopped ? "stopped" : "finished"}
      pending={stopped && !run.kept}
      iter={run.fit.iter}
      maxiter={run.maxit}
      best={run.best}
      temperature={run.temperature}
      evaluations={run.evaluations}
      saTime={run.options.saTime}
      elapsedMs={run.elapsedMs}
      seed={run.options.seed}
      time={seconds(run.elapsedMs)}
      ended={howItEnded(run)}
      onKeep={() => keep(run.id)}
      onDiscard={() => discard(run.id)}
    />
  );
}

/** The progress panel of a finished or stopped `ELEFAN` run. */
function RsaProgressPanel({ run }: { run: RsaRun }) {
  const { keep, discard } = useFitStore.getState();
  const stopped = run.stoppedAt !== null;
  return (
    <FitProgress
      method="ELEFAN"
      state={stopped ? "stopped" : "finished"}
      pending={stopped && !run.kept}
      iter={run.stoppedAt ?? run.nCells}
      maxiter={run.nCells}
      best={[run.fit.RnMax]}
      cell={null}
      seed={null}
      time={seconds(run.elapsedMs)}
      ended={howItEnded(run)}
      onKeep={() => keep(run.id)}
      onDiscard={() => discard(run.id)}
    />
  );
}

/** The progress panel under the plot: the fit running, or the run shown, or a failure. */
function Progress({ run }: { run: FitRun | null }) {
  const phase = useFitStore((s) => s.phase);
  const { keep, discard } = useFitStore.getState();
  useTicking(phase.phase === "running");
  if (phase.phase === "running" && phase.method === "ELEFAN_SA") {
    const elapsedMs = performance.now() - phase.startedAt;
    return (
      <FitProgress
        method="ELEFAN_SA"
        state="running"
        iter={phase.last?.iter ?? 0}
        maxiter={phase.maxit}
        best={phase.best}
        temperature={phase.last?.temperature ?? null}
        evaluations={phase.last?.evaluations ?? 0}
        saTime={phase.saTime}
        elapsedMs={elapsedMs}
        seed={phase.seed}
        time={clock(elapsedMs)}
        onStop={stopFit}
      />
    );
  }
  if (phase.phase === "running" && phase.method === "ELEFAN") {
    return (
      <FitProgress
        method="ELEFAN"
        state="running"
        iter={phase.last?.cell ?? 0}
        maxiter={phase.nCells}
        best={phase.bestRn === null ? [] : [phase.bestRn]}
        cell={phase.last ? { Linf: phase.last.Linf, K: phase.last.K } : null}
        seed={null}
        time={clock(performance.now() - phase.startedAt)}
        onStop={stopFit}
      />
    );
  }
  if (phase.phase === "running") {
    return (
      <FitProgress
        state="running"
        iter={phase.last?.iter ?? 0}
        maxiter={phase.maxiter}
        best={phase.best}
        mean={phase.mean}
        runCount={phase.last?.run ?? 0}
        run={phase.run}
        seed={phase.seed}
        time={clock(performance.now() - phase.startedAt)}
        onStop={stopFit}
      />
    );
  }
  if (phase.phase === "failed") {
    return (
      <FitProgress
        state="failed"
        iter={0}
        maxiter={0}
        best={[]}
        mean={[]}
        runCount={0}
        run={0}
        seed={phase.seed}
        time=""
        message={phase.message}
      />
    );
  }
  if (!run) return null;
  if (run.method === "ELEFAN_SA") return <SaProgressPanel run={run} />;
  if (run.method === "ELEFAN") return <RsaProgressPanel run={run} />;
  const stopped = run.stoppedAt !== null;
  return (
    <FitProgress
      state={stopped ? "stopped" : "finished"}
      pending={stopped && !run.kept}
      iter={run.fit.iter}
      maxiter={run.options.maxiter}
      best={Array.from(run.fit.bestFitness)}
      mean={Array.from(run.fit.meanFitness)}
      runCount={run.runCount}
      run={run.options.run}
      seed={run.options.seed}
      time={seconds(run.elapsedMs)}
      ended={howItEnded(run)}
      onKeep={() => keep(run.id)}
      onDiscard={() => discard(run.id)}
    />
  );
}

function Workspace({ data }: { data: LoadedData }) {
  const { pf, error } = useParrotfish();
  const run = useFitStore(currentRun);
  const fitting = useFitStore((s) => s.phase.phase === "running");
  const fittingMethod = useFitStore((s) => (s.phase.phase === "running" ? s.phase.method : null));
  const plotElement = useRef<PlotlyHTMLElement | null>(null);
  const ma = useWorkspaceStore((s) => s.ma);
  const addlSqrt = useWorkspaceStore((s) => s.addlSqrt);
  const curveSource = useWorkspaceStore((s) => s.curveSource);
  const entered = useWorkspaceStore((s) => s.entered);
  const show = useWorkspaceStore((s) => s.show);
  const style = useWorkspaceStore((s) => s.style);
  const shading = useWorkspaceStore((s) => s.shading);
  const table = useWorkspaceStore((s) => s.table);
  const set = useWorkspaceStore((s) => s.set);
  // ELEFAN's run shows its score surface first; "Data and curves" goes back to the data. The
  // choice belongs to the run it was made for: another run starts on its surface again.
  const [viewOf, setViewOf] = useState<{ run: number; view: "surface" | "data" } | null>(null);
  const [surfaceTable, setSurfaceTable] = useState(false);
  const rsa: RsaRun | null = run?.method === "ELEFAN" && !fitting ? run : null;
  const view = rsa && viewOf?.run === rsa.id ? viewOf.view : "surface";
  const showSurface = rsa !== null && view === "surface";
  // A cell chosen on the surface (#129): its curves are drawn in place of the best cell's. A
  // view, not an estimate: the estimates, the exports and the run list stay the fit's.
  const cell = useFitStore((s) => s.cell);
  const chooseCell = useFitStore((s) => s.chooseCell);
  const chosen = useMemo(() => chosenCellOf(run, cell), [run, cell]);
  const canChoose = useMemo(
    () => (rsa ? (i: number, j: number) => cellDrawable(rsa.fit, i, j) : () => false),
    [rsa],
  );
  const choose = (at: [number, number] | null) => {
    if (!rsa || (at && !cellDrawable(rsa.fit, at[0], at[1]))) return;
    chooseCell(rsa.id, at);
    // Its curves are the ones to draw, whatever section 3 showed.
    if (curveSource !== "fitted") set({ curveSource: "fitted" });
  };
  const viewToggle = rsa ? (
    <>
      <Segmented
        label="View"
        value={view}
        onChange={(v) => setViewOf({ run: rsa.id, view: v })}
        options={[
          { value: "surface", label: "Surface" },
          { value: "data", label: "Data and curves" },
        ]}
      />
      {chosen ? (
        <Button size="sm" onClick={() => choose(null)}>
          Back to the best {rsa.options.linfFix !== null ? "K" : "cell"}
        </Button>
      ) : null}
    </>
  ) : null;

  // Live, no Apply: the numbers follow the settings 150 ms after the last change.
  const settings = useDebounced(
    useMemo(() => ({ ma, addlSqrt, curveSource, entered }), [ma, addlSqrt, curveSource, entered]),
  );
  const fitted = useMemo<FittedCurves | null>(
    () =>
      run
        ? {
            par:
              chosen && run.method === "ELEFAN"
                ? cellPar(run, chosen)
                : {
                    Linf: run.fit.Linf,
                    K: run.fit.K,
                    tAnchor: run.fit.tAnchor,
                    C: run.fit.C,
                    ts: run.fit.ts,
                  },
            ma: run.options.ma,
            addlSqrt: run.options.addlSqrt,
          }
        : null,
    [run, chosen],
  );
  const analysis = useMemo(
    () => (pf ? analyse(pf, data, settings, fitted) : null),
    [pf, data, settings, fitted],
  );

  // The runs belong to the data they were made on: other data (another file, a sample left out)
  // forgets them. Leaving the workspace cancels a running fit (DESIGN.md, decision 10).
  useEffect(() => {
    const store = useFitStore.getState();
    if (store.runsFor !== data.lfq) {
      cancelFit();
      store.clearRuns(data.lfq);
    }
  }, [data.lfq]);
  useEffect(() => () => cancelFit(), []);
  // Fitted needs a run: back to none when the last one is discarded.
  useEffect(() => {
    if (!run && curveSource === "fitted") set({ curveSource: "none" });
  }, [run, curveSource, set]);
  // A chosen cell is the Fitted curves' cell: None or Entered in section 3 lets it go.
  useEffect(() => {
    if (cell && curveSource !== "fitted") chooseCell(cell.run, null);
  }, [cell, curveSource, chooseCell]);
  // Escape stops a running fit, keeping the result so far, as Stop does; with Help open, it
  // closes Help and the fit goes on.
  useEffect(() => {
    if (!fitting) return;
    const onKey = (event: KeyboardEvent) => {
      if (event.key === "Escape" && !document.querySelector("dialog[open]")) stopFit();
    };
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, [fitting]);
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
  if (analysis?.curves === "entered" && analysis.fit && subtitle && !fitting)
    subtitle = <>{subtitle}, with the curves you entered</>;
  // The curves drawn are the chosen cell's once the analysis is of its parameters; its `Rn` is
  // then `lfqFitCurves`' at them.
  const cellDrawn =
    chosen !== null && analysis?.curves === "fitted" && analysis.par === fitted?.par;
  const chosenRn = cellDrawn ? (analysis.fit?.fESP ?? null) : null;
  const legend = analysis ? curvesLabel(analysis, run, entered.seasonal, fitting, cellDrawn) : null;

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
  } else if (showSurface && rsa) {
    plot = (
      <SurfacePlot
        fit={rsa.fit}
        kscan={rsa.options.linfFix !== null}
        unit={data.unit}
        fileBase={exportName(rsa)}
        label={surfaceLabel(rsa, chosen, chosenRn)}
        stopped={rsa.stoppedAt !== null}
        toolbarStart={viewToggle}
        chosen={chosen}
        chosenRn={chosenRn}
        canChoose={canChoose}
        onChoose={choose}
        table={surfaceTable}
        onTable={setSurfaceTable}
        onPlotElement={(el) => {
          plotElement.current = el;
        }}
      />
    );
  } else {
    plot = (
      <LfqPlot
        toolbarStart={viewToggle}
        midLengths={data.lfq.midLengths}
        dates={data.lfq.dates}
        yearDecimals={analysis.yearDecimals}
        counts={data.lfq.catch}
        scores={analysis.restructured?.rcounts ?? null}
        scoresError={analysis.error ?? analysis.fieldErrors.ma ?? null}
        lines={fitting ? [] : analysis.lines}
        curvesLabel={legend}
        unit={data.unit}
        dataName={fileStem(data.fileName)}
        label={plotLabel(data, analysis, { show, style, shading, entered }, restructuredMa, legend)}
        show={show}
        style={style}
        shading={shading}
        table={table}
        onChange={set}
        onPlotElement={(el) => {
          plotElement.current = el;
        }}
      />
    );
  }

  return (
    <>
      <aside
        aria-label="Settings"
        className="border-border bg-surface pt-1 pb-6 max-lg:border-b lg:overflow-y-auto lg:border-r"
      >
        <Rail data={data} analysis={analysis} pf={pf} onChangeData={() => navigate("load")} />
      </aside>
      <main className="min-w-0 px-5 pt-4 pb-6">
        <div className="mb-2.5 flex flex-wrap items-baseline gap-x-3 gap-y-1">
          <h1 className="text-xl" style={{ letterSpacing: "-0.01em" }}>
            {fittingMethod
              ? `Fitting ${fittingMethod}`
              : showSurface
                ? rsa?.options.linfFix !== null
                  ? "K-scan"
                  : "Score surface"
                : "Restructured data"}
          </h1>
          {showSurface && rsa ? (
            <span className="text-sm text-text-muted">{surfaceSubtitle(rsa)}</span>
          ) : subtitle ? (
            <span className="text-sm text-text-muted">{subtitle}</span>
          ) : null}
        </div>
        {plot}
        <Progress run={run} />
      </main>
      <Estimates analysis={analysis} pf={pf} plotElement={() => plotElement.current} />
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
