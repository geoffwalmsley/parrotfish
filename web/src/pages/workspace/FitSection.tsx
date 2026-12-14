// The rail's section 4 Fit (DESIGN.md, Layout and Behaviour; boards docs/design/fit.html and
// results.html; #24): the method, `seasonalised`, the bounds (`low_par`, `up_par`, TropFishR's
// defaults filled in, Reset), the genetic algorithm's settings (`popSize`, `maxiter`, `run`,
// `pmutation`, `pcrossover`, `elitism` with its automatic value), the `seed`, and "Run ELEFAN_GA".
// A setting the GA would reject is marked at its field, and the button says how many to fix.
// While the fit runs the fields are locked (read-only, still readable).

import { useEffect, useId, useRef, useState } from "react";
import type { Analysis } from "../../app/analysis";
import { readSettingsJson } from "../../app/exports";
import {
  currentRun,
  defaultBounds,
  defaultElitism,
  type GaField,
  type GaParam,
  R_NAME,
  readFit,
  searched,
  useFitStore,
} from "../../app/fit";
import { startFit } from "../../app/fitRunner";
import { fixed, parseNumber, plain } from "../../app/format";
import type { LoadedData } from "../../app/store";
import { useWorkspaceStore } from "../../app/workspace";
import {
  BoundsTable,
  Button,
  Checkbox,
  ChevronDownIcon,
  RailSection,
  RField,
} from "../../components";
import type { Parrotfish } from "../../wasm/parrotfish";

function Name({ children }: { children: string }) {
  return <span className="font-mono">{children}</span>;
}

/** A fold inside the section ("Bounds", "Genetic algorithm"). */
function Disclosure({ title, children }: { title: string; children: React.ReactNode }) {
  const [open, setOpen] = useState(true);
  const id = useId();
  return (
    <div className="mt-3">
      <button
        type="button"
        aria-expanded={open}
        aria-controls={id}
        onClick={() => setOpen(!open)}
        className="-mx-1 flex items-center gap-1 rounded-control px-1 text-sm font-semibold hover:bg-surface-sunken"
      >
        <ChevronDownIcon size={12} className={open ? "" : "-rotate-90"} />
        {title}
      </button>
      <div id={id} hidden={!open} className="mt-1">
        {children}
      </div>
    </div>
  );
}

const GA_FIELDS: { field: GaField; label: string }[] = [
  { field: "popSize", label: "Population" },
  { field: "maxiter", label: "Generations" },
  { field: "run", label: "Stop after" },
  { field: "pmutation", label: "Mutation" },
  { field: "pcrossover", label: "Crossover" },
  { field: "elitism", label: "Elites" },
];

export function FitSection({
  data,
  analysis,
  pf,
}: {
  data: LoadedData;
  analysis: Analysis | null;
  pf: Parrotfish | null;
}) {
  const settings = useFitStore((s) => s.settings);
  const phase = useFitStore((s) => s.phase);
  const run = useFitStore(currentRun);
  const nRuns = useFitStore((s) => s.runs.length);
  const { setSettings, setGa, setBound, resetBounds } = useFitStore.getState();
  const ma = useWorkspaceStore((s) => s.ma);
  const addlSqrt = useWorkspaceStore((s) => s.addlSqrt);
  const running = phase.phase === "running";
  const [open, setOpen] = useState(false);
  const [loaded, setLoaded] = useState<{ text: string; error: boolean } | null>(null);
  const fileInput = useRef<HTMLInputElement>(null);

  useEffect(() => {
    if (running) setOpen(true);
  }, [running]);

  const mids = data.lfq.midLengths;
  const defaults = defaultBounds(mids);
  const maValue = analysis?.fieldErrors.ma ? null : parseNumber(ma);
  const read = readFit(settings, { ma: maValue, addlSqrt }, mids);
  const rows = searched(settings.seasonalised).map((p: GaParam) => ({
    key: p,
    r: R_NAME[p],
    low: settings.low[p] ?? String(defaults.low[p]),
    up: settings.up[p] ?? String(defaults.up[p]),
    error: read.errors.bounds[p],
  }));
  const popSize = parseNumber(settings.ga.popSize);
  const last = mids[mids.length - 1] ?? Number.NaN;

  const summary = running
    ? "ELEFAN_GA · fitting"
    : run
      ? `ELEFAN_GA · run #${run.id}, Rn ${fixed(run.fit.RnMax, 3)}`
      : "ELEFAN_GA · not run";

  const onRun = () => {
    if (pf && read.options) startFit(pf, data, read);
  };

  const onLoad = async (file: File) => {
    const result = readSettingsJson(await file.text());
    if ("error" in result) {
      setLoaded({ text: `${file.name}: ${result.error}`, error: true });
      return;
    }
    const s = result.settings;
    setSettings(s.fit);
    useWorkspaceStore.getState().set({ ma: s.ma, addlSqrt: s.addlSqrt });
    const other =
      s.data.sha256 && data.sha256 && s.data.sha256 !== data.sha256
        ? ` They were saved for ${s.data.file ?? "other data"}, not ${data.fileName}.`
        : "";
    setLoaded({ text: `Settings loaded from ${file.name}.${other}`, error: false });
  };

  let action: React.ReactNode;
  if (running) {
    action = (
      <p className="mt-2.5 mb-0 text-xs text-text-muted">Settings are locked while the fit runs.</p>
    );
  } else {
    const blocked = read.count > 0 || !pf;
    const again = nRuns > 0;
    action = (
      <>
        <Button
          variant={again ? "secondary" : "primary"}
          size={again ? "md" : "lg"}
          block
          className="mt-3"
          disabled={blocked}
          onClick={onRun}
        >
          {again ? "Run again" : "Run ELEFAN_GA"}
        </Button>
        <p className="mt-1.5 mb-0 text-xs text-text-muted" aria-live="polite">
          {read.count > 0
            ? `Fix the ${read.count === 1 ? "setting" : `${read.count} settings`} marked to run.`
            : again
              ? "With the same seed, the same estimates. Clear the seed for a new run."
              : `Up to ${settings.ga.maxiter} generations of ${settings.ga.popSize}.`}
        </p>
      </>
    );
  }

  return (
    <RailSection
      step={4}
      title="Fit"
      open={open}
      onToggle={() => setOpen(!open)}
      done={Boolean(run)}
      aside={<Name>ELEFAN_GA</Name>}
      summary={summary}
      folded={
        <>
          <p className="m-0 text-xs text-text-muted">
            Set the bounds and the GA settings, then run.
          </p>
          <Button block className="mt-2" onClick={() => setOpen(true)}>
            Set up the fit <ChevronDownIcon size={12} />
          </Button>
        </>
      }
    >
      <div className="my-2 grid grid-cols-[88px_minmax(0,1fr)] items-center gap-x-2.5">
        <label htmlFor="fit-method" className="font-mono text-sm font-semibold">
          Method
        </label>
        <select
          id="fit-method"
          value="ELEFAN_GA"
          disabled={running}
          onChange={() => {}}
          className="h-[30px] min-w-0 rounded-control border border-border-strong bg-surface px-1.5 text-base text-text"
        >
          <option value="ELEFAN_GA">ELEFAN_GA</option>
          <option value="ELEFAN" disabled>
            ELEFAN (not in the app yet)
          </option>
          <option value="ELEFAN_SA" disabled>
            ELEFAN_SA (not in the app yet)
          </option>
        </select>
      </div>
      <Checkbox
        checked={settings.seasonalised}
        disabled={running}
        onChange={(seasonalised) => setSettings({ seasonalised })}
      >
        <b className="font-mono font-semibold">seasonalised</b>{" "}
        <span className="text-text-muted">
          Fit <Name>C</Name> and <Name>ts</Name>
        </span>
      </Checkbox>

      <Disclosure title="Bounds">
        <BoundsTable
          rows={rows}
          readOnly={running}
          onChange={(side, key, text) => setBound(side, key as GaParam, text)}
        />
        <p className="mt-1.5 mb-0 text-xs text-text-muted">
          TropFishR's defaults: <Name>Linf</Name> 0.5 to 1.5 × the largest mid-length (
          {plain(last * 0.5)} to {plain(last * 1.5)}), <Name>K</Name> 0.01 to 1, the rest 0 to 1.{" "}
          <button
            type="button"
            disabled={running}
            onClick={resetBounds}
            className="rounded-control text-accent underline underline-offset-2 disabled:cursor-not-allowed disabled:opacity-60"
          >
            Reset
          </button>
        </p>
      </Disclosure>

      <Disclosure title="Genetic algorithm">
        <div className="grid grid-cols-2 gap-x-3">
          {GA_FIELDS.map(({ field, label }) => (
            <RField
              key={field}
              stacked
              r={field}
              label={label}
              value={settings.ga[field]}
              onChange={(text) => setGa({ [field]: text })}
              readOnly={running}
              error={read.errors.ga[field]}
              placeholder={
                field === "elitism"
                  ? `${popSize !== null && Number.isInteger(popSize) && popSize > 0 ? defaultElitism(popSize) : ""} (auto)`.trim()
                  : undefined
              }
            />
          ))}
        </div>
      </Disclosure>

      <RField
        r="seed"
        label="Random seed"
        value={settings.seed}
        onChange={(seed) => setSettings({ seed })}
        readOnly={running}
        hint="Empty: a new seed, reported with the result."
        error={read.errors.seed}
      />

      {action}

      {running ? null : (
        <p className="mt-3 mb-0 text-xs">
          <button
            type="button"
            onClick={() => fileInput.current?.click()}
            className="rounded-control text-accent underline underline-offset-2"
          >
            Load settings (JSON)
          </button>
          <input
            ref={fileInput}
            type="file"
            accept=".json,application/json"
            className="hidden"
            aria-label="Settings file (JSON)"
            onChange={(event) => {
              const file = event.target.files?.[0];
              event.target.value = "";
              if (file) void onLoad(file);
            }}
          />
        </p>
      )}
      {loaded ? (
        <p
          role={loaded.error ? "alert" : "status"}
          className={`mt-1 mb-0 text-xs ${loaded.error ? "text-danger" : "text-text-muted"}`}
        >
          {loaded.text}
        </p>
      ) : null}
    </RailSection>
  );
}
