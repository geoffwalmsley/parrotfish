// The settings rail's sections 1 Data, 2 Restructure and 3 Growth curves (DESIGN.md, Layout;
// board docs/design/restructure.html). Section 4 Fit comes with #24. Fields keep what the user
// typed; the readouts (`ASP`, `Rn`) come from the package.

import { useState } from "react";
import type { Analysis } from "../../app/analysis";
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
        className="mt-2 rounded-control text-sm text-accent underline-offset-2 hover:underline"
      >
        Change data
      </button>
    </RailSection>
  );
}

function RestructureSection({ analysis }: { analysis: Analysis | null }) {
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
      />
      <Checkbox checked={addlSqrt} onChange={(checked) => set({ addlSqrt: checked })}>
        <b className="font-mono font-semibold">addl.sqrt</b>{" "}
        <span className="text-text-muted">Square root of counts first</span>
      </Checkbox>
      <Readout r="ASP" label="available peaks" value={asp} />
    </RailSection>
  );
}

function CurvesSection({ analysis, unit }: { analysis: Analysis | null; unit: string }) {
  const [open, setOpen] = useState(true);
  const source = useWorkspaceStore((s) => s.curveSource);
  const entered = useWorkspaceStore((s) => s.entered);
  const set = useWorkspaceStore((s) => s.set);
  const setEntered = useWorkspaceStore((s) => s.setEntered);
  const errors = analysis?.fieldErrors ?? {};
  const fit = analysis?.fit;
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
      summary={source === "entered" ? "Entered" : source === "fitted" ? "Fitted" : "None"}
    >
      <Segmented
        label="Curves"
        full
        value={source}
        onChange={(value) => set({ curveSource: value })}
        options={[
          { value: "none", label: "None" },
          { value: "entered", label: "Entered" },
          { value: "fitted", label: "Fitted", disabled: true, title: "No fit has run yet" },
        ]}
      />
      {source === "entered" ? (
        <>
          <RField
            r="Linf"
            label="Asymptotic length"
            unit={unit}
            value={entered.Linf}
            onChange={(Linf) => setEntered({ Linf })}
            error={errors.Linf}
          />
          <RField
            r="K"
            label="Growth rate"
            unit="per year"
            value={entered.K}
            onChange={(K) => setEntered({ K })}
            error={errors.K}
          />
          <RField
            r="t_anchor"
            label="Recruitment peak"
            unit="of a year"
            value={entered.tAnchor}
            onChange={(value) => setEntered({ tAnchor: value })}
            hint={tAnchor === null ? undefined : `About ${dayOfYear(tAnchor)}`}
            error={errors.tAnchor}
          />
          <Checkbox
            className="my-2"
            checked={entered.seasonal}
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
                error={errors.C}
              />
              <RField
                stacked
                r="ts"
                label="Summer point"
                value={entered.ts}
                onChange={(ts) => setEntered({ ts })}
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
  onChangeData,
}: {
  data: LoadedData;
  analysis: Analysis | null;
  onChangeData: () => void;
}) {
  return (
    <>
      <DataSection data={data} onChangeData={onChangeData} />
      <RestructureSection analysis={analysis} />
      <CurvesSection analysis={analysis} unit={data.unit} />
    </>
  );
}
