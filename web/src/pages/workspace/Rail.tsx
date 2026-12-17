// The settings rail's sections 1 Data, 2 Restructure, 3 Growth curves (DESIGN.md, Layout;
// board docs/design/restructure.html) and 4 Fit (./FitSection.tsx; boards fit.html and
// results.html). Fields keep what the user typed; the readouts (`ASP`, `Rn`) come from the
// package. While a fit runs, the settings are locked: readable, not editable.

import { useState } from "react";
import type { Analysis } from "../../app/analysis";
import { cellPar, chosenCellOf, currentRun, seedOf, unitOf, useFitStore } from "../../app/fit";
import { dayOfYear, fileStem, fixed, grouped, parseNumber, plain } from "../../app/format";
import { type LoadedData, summarise } from "../../app/store";
import { useWorkspaceStore } from "../../app/workspace";
import {
  Checkbox,
  ErrorIcon,
  OddStepper,
  RailSection,
  Readout,
  RField,
  Segmented,
} from "../../components";
import type { Parrotfish } from "../../wasm/parrotfish";
import { FitSection } from "./FitSection";

function Name({ children }: { children: string }) {
  return <span className="font-mono">{children}</span>;
}

function DataSection({ data, onChangeData }: { data: LoadedData; onChangeData: () => void }) {
  const [open, setOpen] = useState(false);
  const s = summarise(data);
  const mids = data.lfq.midLengths;
  return (
    <RailSection
      step={1}
      title="Data"
      open={open}
      onToggle={() => setOpen(!open)}
      done
      summary={`${fileStem(s.fileName)} · ${s.nLengths} × ${s.nSamples} · ${data.unit}`}
      aside={`${s.nLengths} × ${s.nSamples} · ${data.unit}`}
    >
      <dl className="m-0 grid grid-cols-[auto_minmax(0,1fr)] gap-x-3 gap-y-1 text-sm">
        <dt className="text-text-muted">File</dt>
        <dd className="m-0 truncate font-mono">{s.fileName}</dd>
        <dt className="text-text-muted">Length classes</dt>
        <dd className="m-0">
          {grouped(s.nLengths)}, {plain(mids[0] ?? Number.NaN)} to{" "}
          {plain(mids[mids.length - 1] ?? Number.NaN)} {data.unit}
        </dd>
        <dt className="text-text-muted">Samples</dt>
        <dd className="m-0">
          {grouped(s.nSamples)}, <span className="font-mono">{s.firstDate}</span> to{" "}
          <span className="font-mono">{s.lastDate}</span>
        </dd>
      </dl>
      <button
        type="button"
        onClick={onChangeData}
        className="mt-2 min-h-6 rounded-control px-1 text-sm text-accent underline underline-offset-2 hover:text-accent-hover"
      >
        Change data
      </button>
    </RailSection>
  );
}

function RestructureSection({ analysis, locked }: { analysis: Analysis | null; locked: boolean }) {
  const [open, setOpen] = useState(true);
  const ma = useWorkspaceStore((s) => s.ma);
  const addlSqrt = useWorkspaceStore((s) => s.addlSqrt);
  const set = useWorkspaceStore((s) => s.set);
  const r = analysis?.restructured;
  const asp = r ? fixed(r.asp, 2) : "—";
  return (
    <RailSection
      step={2}
      title="Restructure"
      open={open}
      onToggle={() => setOpen(!open)}
      done={Boolean(r)}
      aside={<Name>lfqRestructure</Name>}
      summary={
        <span>
          <Name>MA</Name> {ma} · <Name>addl.sqrt</Name> {addlSqrt ? "on" : "off"} · <Name>ASP</Name>{" "}
          {asp}
        </span>
      }
    >
      <OddStepper
        r="MA"
        label="Moving average"
        value={ma}
        onChange={(value) => set({ ma: value })}
        hint="Length classes, odd. 5 is TropFishR's default."
        error={analysis?.fieldErrors.ma}
        readOnly={locked}
      />
      <Checkbox
        checked={addlSqrt}
        disabled={locked}
        onChange={(checked) => set({ addlSqrt: checked })}
      >
        <b className="font-mono font-semibold">addl.sqrt</b>{" "}
        <span className="text-text-muted">Square root of counts first</span>
      </Checkbox>
      <Readout r="ASP" label="available peaks" value={asp} />
    </RailSection>
  );
}

function CurvesSection({
  analysis,
  unit,
  locked,
}: {
  analysis: Analysis | null;
  unit: string;
  locked: boolean;
}) {
  const [open, setOpen] = useState(true);
  const run = useFitStore(currentRun);
  const source = useWorkspaceStore((s) => s.curveSource);
  const entered = useWorkspaceStore((s) => s.entered);
  const set = useWorkspaceStore((s) => s.set);
  const setEntered = useWorkspaceStore((s) => s.setEntered);
  const errors = analysis?.fieldErrors ?? {};
  const fit = analysis?.fit;
  // A cell chosen on ELEFAN's surface (#129): its curves are the Fitted ones, in place of the
  // best cell's, once the analysis is of its parameters.
  const chooseCell = useFitStore((s) => s.chooseCell);
  const chosen = chosenCellOf(
    run,
    useFitStore((s) => s.cell),
  );
  const cellName = run?.method === "ELEFAN" && run.options.linfFix !== null ? "K" : "cell";
  const chosenPar = chosen && run?.method === "ELEFAN" ? cellPar(run, chosen) : null;
  const cellDrawn =
    chosenPar !== null &&
    source === "fitted" &&
    analysis?.curves === "fitted" &&
    analysis.par?.Linf === chosenPar.Linf &&
    analysis.par.K === chosenPar.K &&
    analysis.par.tAnchor === chosenPar.tAnchor;
  const tAnchor = parseNumber(entered.tAnchor);
  const incomplete =
    source === "entered" &&
    [
      entered.Linf,
      entered.K,
      entered.tAnchor,
      ...(entered.seasonal ? [entered.C, entered.ts] : []),
    ].some((text) => text.trim() === "");
  return (
    <RailSection
      step={3}
      title="Growth curves"
      open={open}
      onToggle={() => setOpen(!open)}
      done={Boolean(fit)}
      aside={<Name>lfqFitCurves</Name>}
      summary={
        locked
          ? "Drawn when the fit ends"
          : source === "entered"
            ? "Entered"
            : source === "fitted"
              ? `Fitted (${run?.method ?? "ELEFAN_GA"})${cellDrawn ? `, a ${cellName} you chose` : ""}`
              : "None"
      }
    >
      <Segmented
        label="Curves"
        full
        value={source}
        onChange={(value) => set({ curveSource: value })}
        options={[
          { value: "none", label: "None", disabled: locked },
          { value: "entered", label: "Entered", disabled: locked },
          {
            value: "fitted",
            label: "Fitted",
            disabled: locked || !run,
            title: run ? `The curves of run #${run.id}` : "No fit has run yet",
          },
        ]}
      />
      {locked ? (
        <p className="mt-2 mb-0 text-xs text-text-muted">
          The fitted curves are drawn when the fit ends, or when you stop it.
        </p>
      ) : null}
      {source === "fitted" && run && !locked ? (
        <>
          <p className="mt-2 mb-0 text-xs text-text-muted">
            The curves of run #{run.id}: <Name>{run.method}</Name>
            {seedOf(run) !== null ? (
              <>
                , seed <span className="font-mono">{seedOf(run)}</span>
              </>
            ) : null}
            , <Name>MA</Name> {run.options.ma}
            {run.method === "ELEFAN" && !chosenPar ? `, the best ${cellName}` : ""}
            {run.stoppedAt !== null ? `, stopped at ${unitOf(run)} ${run.stoppedAt}` : ""}
            {chosenPar ? (
              <>
                . They are those of a {cellName} you chose on its{" "}
                {cellName === "K" ? "K-scan" : "score surface"}: <Name>Linf</Name>{" "}
                {fixed(chosenPar.Linf, 2)}, <Name>K</Name> {fixed(chosenPar.K, 3)},{" "}
                <Name>t_anchor</Name> {fixed(chosenPar.tAnchor, 3)}. The estimates in the right-hand
                column stay the best {cellName}'s.
              </>
            ) : (
              ". Its estimates are in the right-hand column."
            )}
          </p>
          {analysis?.fitError ? (
            <p role="alert" className="mt-2 mb-0 flex items-start gap-1 text-xs text-danger">
              <ErrorIcon size={14} className="mt-px flex-none" />
              <span className="font-mono">{analysis.fitError}</span>
            </p>
          ) : null}
          {chosenPar ? (
            <>
              <Readout
                r="Rn"
                label={`score of the ${cellName} you chose`}
                value={cellDrawn && analysis?.fit ? fixed(analysis.fit.fESP, 3) : "—"}
              />
              <button
                type="button"
                onClick={() => chooseCell(run.id, null)}
                className="mt-2 min-h-6 rounded-control px-1 text-sm text-accent underline underline-offset-2 hover:text-accent-hover"
              >
                Back to the best {cellName}
              </button>
            </>
          ) : (
            <Readout r="Rn" label="score of the fit" value={fixed(run.fit.RnMax, 3)} />
          )}
        </>
      ) : null}
      {source === "entered" ? (
        <>
          <RField
            r="Linf"
            label="Asymptotic length"
            unit={unit}
            value={entered.Linf}
            onChange={(Linf) => setEntered({ Linf })}
            readOnly={locked}
            error={errors.Linf}
          />
          <RField
            r="K"
            label="Growth rate"
            unit="per year"
            value={entered.K}
            onChange={(K) => setEntered({ K })}
            readOnly={locked}
            error={errors.K}
          />
          <RField
            r="t_anchor"
            label="Recruitment peak"
            unit="of a year"
            value={entered.tAnchor}
            onChange={(value) => setEntered({ tAnchor: value })}
            hint={tAnchor === null ? undefined : `About ${dayOfYear(tAnchor)}`}
            readOnly={locked}
            error={errors.tAnchor}
          />
          <Checkbox
            className="my-2"
            checked={entered.seasonal}
            disabled={locked}
            onChange={(seasonal) => setEntered({ seasonal })}
          >
            Seasonal growth{" "}
            <span className="text-text-muted">
              (<Name>C</Name>, <Name>ts</Name>)
            </span>
          </Checkbox>
          {entered.seasonal ? (
            <div className="grid grid-cols-2 gap-x-3">
              <RField
                stacked
                r="C"
                label="Amplitude"
                value={entered.C}
                onChange={(C) => setEntered({ C })}
                readOnly={locked}
                error={errors.C}
              />
              <RField
                stacked
                r="ts"
                label="Summer point"
                value={entered.ts}
                onChange={(ts) => setEntered({ ts })}
                readOnly={locked}
                error={errors.ts}
              />
            </div>
          ) : null}
          {incomplete ? (
            <p className="mt-2 mb-0 text-xs text-text-muted">
              Enter <Name>Linf</Name>, <Name>K</Name> and <Name>t_anchor</Name>
              {entered.seasonal ? (
                <>
                  {" "}
                  (and <Name>C</Name> and <Name>ts</Name>)
                </>
              ) : null}{" "}
              to draw the curves.
            </p>
          ) : null}
          {analysis?.fitError ? (
            <p role="alert" className="mt-2 mb-0 flex items-start gap-1 text-xs text-danger">
              <ErrorIcon size={14} className="mt-px flex-none" />
              <span className="font-mono">{analysis.fitError}</span>
            </p>
          ) : null}
          <Readout r="Rn" label="score of these curves" value={fit ? fixed(fit.fESP, 3) : "—"} />
        </>
      ) : null}
    </RailSection>
  );
}

export function Rail({
  data,
  analysis,
  pf,
  onChangeData,
}: {
  data: LoadedData;
  analysis: Analysis | null;
  pf: Parrotfish | null;
  onChangeData: () => void;
}) {
  const locked = useFitStore((s) => s.phase.phase === "running");
  return (
    <>
      <DataSection data={data} onChangeData={onChangeData} />
      <RestructureSection analysis={analysis} locked={locked} />
      <CurvesSection analysis={analysis} unit={data.unit} locked={locked} />
      <FitSection data={data} analysis={analysis} pf={pf} />
    </>
  );
}
