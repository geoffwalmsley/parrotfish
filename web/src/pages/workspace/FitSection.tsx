// The rail's section 4 Fit (DESIGN.md, Layout and Behaviour; boards docs/design/fit.html,
// results.html and surface.html; #24, #107, #108): the method, `seasonalised`, the bounds
// (`low_par`, `up_par`, TropFishR's defaults filled in, Reset), then for `ELEFAN_GA` the genetic
// algorithm's settings (`popSize`, `maxiter`, `run`, `pmutation`, `pcrossover`, `elitism` with its
// automatic value) and the `seed`; for `ELEFAN_SA` the starting values (`init_par`) beside the
// bounds, the simulated annealing's settings (`SA_time`, `maxit`, `nb.stop.improvement`,
// `SA_temp`) and GenSA's seed; for `ELEFAN` the grid (`Linf_range` and `K_range` as from, to and
// steps, or `Linf_fix` for a K-scan), how `t_anchor` is found in each cell (`method`, with the
// cross method's bin: `cross.max`, or `cross.date` and `cross.midLength`) and the fixed `C` and
// `ts`; and "Run ELEFAN_GA", "Run ELEFAN_SA" or "Run ELEFAN". A setting the fit would reject is
// marked at its field, and the button says how many to fix. While the fit runs the fields are
// locked (read-only, still readable).

import { useEffect, useId, useRef, useState } from "react";
import type { Analysis } from "../../app/analysis";
import { readSettingsJson } from "../../app/exports";
import {
  currentRun,
  defaultBounds,
  defaultElitism,
  defaultLinfGrid,
  type FitMethod,
  type GaField,
  type GaParam,
  GENSA_MAXIT,
  GENSA_SEED,
  R_NAME,
  type RsaField,
  readSettings,
  SA_INIT,
  type SaField,
  searched,
  type TAnchorMethod,
  useFitStore,
} from "../../app/fit";
import { startFit } from "../../app/fitRunner";
import { fixed, grouped, parseNumber, plain } from "../../app/format";
import type { LoadedData } from "../../app/store";
import { useWorkspaceStore } from "../../app/workspace";
import {
  BoundsTable,
  Button,
  Checkbox,
  ChevronDownIcon,
  ErrorIcon,
  GridTable,
  RailSection,
  RField,
  Segmented,
  WarnIcon,
} from "../../components";
import type { Parrotfish } from "../../wasm/parrotfish";

function Name({ children }: { children: string }) {
  return <span className="font-mono">{children}</span>;
}

/**
 * A fold inside the section ("Bounds", "Genetic algorithm"). `hidden` keeps it (and whether it
 * is open) while another method is chosen.
 */
function Disclosure({
  title,
  hidden = false,
  children,
}: {
  title: string;
  hidden?: boolean;
  children: React.ReactNode;
}) {
  const [open, setOpen] = useState(true);
  const id = useId();
  return (
    <div className="mt-3" hidden={hidden}>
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

/** `ELEFAN_SA`'s settings, by R's names (the seed has a field of its own). */
const SA_FIELDS: {
  field: Exclude<SaField, "seed">;
  r: string;
  label: string;
  unit?: string;
  /** Across both columns: R's name is too long for one. */
  wide?: boolean;
}[] = [
  { field: "saTime", r: "SA_time", label: "Time limit", unit: "s" },
  { field: "maxit", r: "maxit", label: "Steps" },
  { field: "saTemp", r: "SA_temp", label: "Start temperature" },
  {
    field: "nbStopImprovement",
    r: "nb.stop.improvement",
    label: "Stop after no gain for",
    unit: "steps",
    wide: true,
  },
];

/** What an empty SA field means (R's `NULL`), shown in it. */
const SA_EMPTY: Partial<Record<SaField, string>> = {
  saTime: "none",
  maxit: `${GENSA_MAXIT} (GenSA)`,
  nbStopImprovement: "never",
};

/** The line under "Run ELEFAN_SA": how long it runs, and when the same seed repeats a run. */
function saNote(saTime: string, maxit: string, again: boolean): string {
  const steps = maxit.trim() === "" ? String(GENSA_MAXIT) : maxit.trim();
  const timed = saTime.trim() !== "";
  if (again)
    return timed
      ? "Stops by time (SA_time): the same seed gives the same estimates only if as many steps run. Clear SA_time and set maxit to repeat a run."
      : "With the same seed and maxit, the same estimates.";
  return timed
    ? `Up to ${saTime.trim()} s or ${steps} steps, whichever ends first.`
    : `Up to ${steps} steps.`;
}

/**
 * A setting chosen from a list (`method`, the cross method's bin): R's name in mono and a plain
 * label, as `RField`, with a select.
 */
function SelectField({
  r,
  label,
  value,
  options,
  onChange,
  disabled = false,
  stacked = false,
  error,
}: {
  r: string;
  label: string;
  value: string;
  options: readonly { value: string; label: string }[];
  onChange: (value: string) => void;
  disabled?: boolean;
  /** Label above the select, for two fields side by side. */
  stacked?: boolean;
  error?: string;
}) {
  const id = useId();
  return (
    <div
      className={`my-2 grid items-center gap-x-2.5 gap-y-1 ${stacked ? "grid-cols-1 content-start gap-y-0.5" : "grid-cols-[88px_minmax(0,1fr)]"}`}
    >
      <label htmlFor={id} className="text-sm leading-tight">
        <span className="block font-mono text-sm font-semibold">{r}</span>
        <span className="block text-xs text-text-muted">{label}</span>
      </label>
      <select
        id={id}
        value={value}
        disabled={disabled}
        onChange={(event) => onChange(event.target.value)}
        aria-invalid={error ? true : undefined}
        aria-describedby={error ? `${id}-error` : undefined}
        className={`h-[30px] min-w-0 rounded-control border bg-surface px-1.5 text-base text-text ${error ? "border-danger shadow-[inset_0_0_0_1px_var(--color-danger)]" : "border-border-strong"}`}
      >
        {options.map((option) => (
          <option key={option.value} value={option.value}>
            {option.label}
          </option>
        ))}
      </select>
      {error ? (
        <span
          id={`${id}-error`}
          role="alert"
          className="col-span-full flex items-start gap-1 text-xs text-danger"
        >
          <ErrorIcon size={14} className="mt-px flex-none" />
          {error}
        </span>
      ) : null}
    </div>
  );
}

/** A grid row's error for `GridTable`: which of its fields, and their messages. */
function gridError(
  errors: Partial<Record<RsaField, string>>,
  fields: { from: RsaField; to: RsaField; steps: RsaField },
) {
  const messages = [errors[fields.from], errors[fields.to], errors[fields.steps]].filter(
    (m): m is string => m !== undefined,
  );
  if (messages.length === 0) return undefined;
  return {
    from: errors[fields.from] !== undefined,
    to: errors[fields.to] !== undefined,
    steps: errors[fields.steps] !== undefined,
    message: [...new Set(messages)].join(" "),
  };
}

const LINF_FIELDS = { from: "linfFrom", to: "linfTo", steps: "linfSteps" } as const;
const K_FIELDS = { from: "kFrom", to: "kTo", steps: "kSteps" } as const;

/** The options of a select whose value may be none of them (settings loaded for other data). */
function withValue(
  options: { value: string; label: string }[],
  value: string,
  choose: string,
  other: string,
): { value: string; label: string }[] {
  if (value === "") return [{ value: "", label: choose }, ...options];
  return options.some((o) => o.value === value)
    ? options
    : [{ value, label: `${value} (${other})` }, ...options];
}

/** The line under "Run ELEFAN": the cells to score, and that the same settings repeat a run. */
function rsaNote(cells: number | null, kscan: boolean, again: boolean): string {
  const size =
    cells === null ? "" : kscan ? `${grouped(cells)} values of K. ` : `${grouped(cells)} cells. `;
  return again
    ? `${size}The same settings give the same scores: ELEFAN draws no random numbers.`
    : size.trim();
}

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
  const { setSettings, setGa, setSa, setRsa, setBound, resetBounds } = useFitStore.getState();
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
  const read = readSettings(settings, { ma: maValue, addlSqrt }, mids);
  const method = settings.method;
  const sa = method === "ELEFAN_SA";
  const rsa = method === "ELEFAN";
  const grid = settings.rsa;
  const kscan = grid.grid === "kscan";
  const linfDefault = defaultLinfGrid(mids);
  const gridRows = [
    ...(kscan
      ? []
      : [
          {
            key: "linf",
            r: "Linf_range",
            from: grid.linfFrom,
            to: grid.linfTo,
            steps: grid.linfSteps,
            placeholder: {
              from: plain(linfDefault.from),
              to: plain(linfDefault.to),
              steps: String(linfDefault.steps),
            },
            error: gridError(read.errors.rsa, LINF_FIELDS),
          },
        ]),
    {
      key: "k",
      r: "K_range",
      from: grid.kFrom,
      to: grid.kTo,
      steps: grid.kSteps,
      placeholder: { from: "0.1", to: "10", steps: "100" },
      error: gridError(read.errors.rsa, K_FIELDS),
    },
  ];
  const sampleOptions = withValue(
    [...new Set(data.lfq.dates)].map((date) => ({ value: date, label: date })),
    grid.crossDate,
    "Choose a sample",
    "not a sample",
  );
  const lengthOptions = withValue(
    Array.from(mids, (m) => ({ value: String(m), label: `${plain(m)} ${data.unit}` })),
    grid.crossMidLength,
    "Choose a length class",
    "not a mid-length",
  );
  const rows = searched(settings.seasonalised).map((p: GaParam) => ({
    key: p,
    r: R_NAME[p],
    low: settings.low[p] ?? String(defaults.low[p]),
    up: settings.up[p] ?? String(defaults.up[p]),
    init: sa ? (settings.init[p] ?? String(SA_INIT[p])) : undefined,
    error: read.errors.bounds[p],
  }));
  const popSize = parseNumber(settings.ga.popSize);
  const last = mids[mids.length - 1] ?? Number.NaN;

  const summary = running
    ? `${method} · fitting`
    : run
      ? `${run.method} · run #${run.id}, Rn ${fixed(run.fit.RnMax, 3)}`
      : `${method} · not run`;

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
          {again ? "Run again" : `Run ${method}`}
        </Button>
        <p className="mt-1.5 mb-0 text-xs text-text-muted" aria-live="polite">
          {read.count > 0
            ? `Fix the ${read.count === 1 ? "setting" : `${read.count} settings`} marked to run.`
            : read.method === "ELEFAN"
              ? rsaNote(read.cells, kscan, again)
              : sa
                ? saNote(settings.sa.saTime, settings.sa.maxit, again)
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
      aside={<Name>{method}</Name>}
      summary={summary}
      folded={
        <>
          <p className="m-0 text-xs text-text-muted">
            {rsa
              ? "Set the grid and how t_anchor is found, then run."
              : sa
                ? "Set the start, the bounds and the annealing, then run."
                : "Set the bounds and the GA settings, then run."}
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
          value={method}
          disabled={running}
          onChange={(event) => setSettings({ method: event.target.value as FitMethod })}
          className="h-[30px] min-w-0 rounded-control border border-border-strong bg-surface px-1.5 text-base text-text"
        >
          <option value="ELEFAN_GA">ELEFAN_GA</option>
          <option value="ELEFAN_SA">ELEFAN_SA</option>
          <option value="ELEFAN">ELEFAN</option>
        </select>
      </div>
      {rsa ? (
        <>
          <Disclosure title="Grid">
            <Segmented
              label="Grid"
              full
              value={grid.grid}
              onChange={(value) => setRsa({ grid: value })}
              options={[
                { value: "surface", label: "Response surface", disabled: running },
                { value: "kscan", label: "K-scan", disabled: running },
              ]}
            />
            {kscan ? (
              <RField
                r="Linf_fix"
                label="Asymptotic length, fixed"
                unit={data.unit}
                value={grid.linfFix}
                onChange={(linfFix) => setRsa({ linfFix })}
                readOnly={running}
                error={read.errors.rsa.linfFix}
              />
            ) : null}
            <div className="mt-1.5">
              <GridTable
                rows={gridRows}
                readOnly={running}
                onChange={(key, part, text) =>
                  setRsa({ [(key === "linf" ? LINF_FIELDS : K_FIELDS)[part]]: text })
                }
              />
            </div>
            <p className="mt-1.5 mb-0 text-xs text-text-muted">
              <Name>K_range</Name> is spaced evenly on a log scale.
              {kscan ? (
                <>
                  {" "}
                  A K-scan scores each <Name>K</Name> at one <Name>Linf</Name>.
                </>
              ) : (
                <>
                  {" "}
                  An empty <Name>Linf_range</Name> is TropFishR's default: the largest mid-length −5
                  to +5, by 1 ({plain(linfDefault.from)} to {plain(linfDefault.to)}).
                </>
              )}
            </p>
          </Disclosure>
          <SelectField
            r="method"
            label="of t_anchor"
            value={grid.method}
            disabled={running}
            onChange={(value) => setRsa({ method: value as TAnchorMethod })}
            options={[
              { value: "optimise", label: "optimise (search each cell)" },
              { value: "cross", label: "cross (through a bin)" },
            ]}
          />
          {grid.method === "cross" ? (
            <>
              <Checkbox
                checked={grid.crossMax}
                disabled={running}
                onChange={(crossMax) => setRsa({ crossMax })}
              >
                <b className="font-mono font-semibold">cross.max</b>{" "}
                <span className="text-text-muted">The bin with the highest score</span>
              </Checkbox>
              {grid.crossMax ? null : (
                <div className="grid grid-cols-2 gap-x-3">
                  <SelectField
                    stacked
                    r="cross.date"
                    label="Sample"
                    value={grid.crossDate}
                    disabled={running}
                    onChange={(crossDate) => setRsa({ crossDate })}
                    options={sampleOptions}
                    error={read.errors.rsa.crossDate}
                  />
                  <SelectField
                    stacked
                    r="cross.midLength"
                    label="Length class"
                    value={grid.crossMidLength}
                    disabled={running}
                    onChange={(crossMidLength) => setRsa({ crossMidLength })}
                    options={lengthOptions}
                    error={read.errors.rsa.crossMidLength}
                  />
                </div>
              )}
            </>
          ) : null}
          <Disclosure title="Seasonal growth">
            <div className="grid grid-cols-2 gap-x-3">
              <RField
                stacked
                r="C"
                label="Amplitude, fixed"
                value={grid.C}
                onChange={(C) => setRsa({ C })}
                readOnly={running}
                error={read.errors.rsa.C}
                placeholder="0"
              />
              <RField
                stacked
                r="ts"
                label="Summer point, fixed"
                value={grid.ts}
                onChange={(ts) => setRsa({ ts })}
                readOnly={running}
                error={read.errors.rsa.ts}
                placeholder="0"
              />
            </div>
            <p className="mt-1.5 mb-0 text-xs text-text-muted">
              <Name>ELEFAN</Name> does not fit <Name>C</Name> and <Name>ts</Name>: every cell is
              scored with these. 0 is no seasonal growth.
            </p>
          </Disclosure>
        </>
      ) : (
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
      )}

      <Disclosure title={sa ? "Start and bounds" : "Bounds"} hidden={rsa}>
        <BoundsTable
          rows={rows}
          readOnly={running}
          withInit={sa}
          onChange={(side, key, text) => setBound(side, key as GaParam, text)}
        />
        {read.method === "ELEFAN_SA"
          ? read.outside.map((o) => (
              <p
                key={o.param}
                className="mt-1 mb-0 flex items-start gap-1 text-xs text-text-muted"
                role="status"
              >
                <WarnIcon size={14} className="mt-px flex-none text-warning" />
                <span>
                  <Name>init_par</Name> of <Name>{R_NAME[o.param]}</Name> ({plain(o.init)}) is
                  outside its bounds: GenSA scores the start with a penalty, as in R.
                </span>
              </p>
            ))
          : null}
        <p className="mt-1.5 mb-0 text-xs text-text-muted">
          TropFishR's defaults:{" "}
          {sa ? (
            <>
              <Name>init_par</Name> <Name>Linf</Name> 50 whatever the data, <Name>K</Name> and{" "}
              <Name>t_anchor</Name> 0.5, <Name>C</Name> and <Name>ts</Name> 0; bounds{" "}
            </>
          ) : null}
          <Name>Linf</Name> 0.5 to 1.5 × the largest mid-length ({plain(last * 0.5)} to{" "}
          {plain(last * 1.5)}), <Name>K</Name> 0.01 to 1, the rest 0 to 1.{" "}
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

      {sa ? (
        <Disclosure title="Simulated annealing">
          <div className="grid grid-cols-2 gap-x-3">
            {SA_FIELDS.map(({ field, r, label, unit, wide }) => (
              <div key={field} className={wide ? "col-span-2" : undefined}>
                <RField
                  stacked
                  r={r}
                  label={label}
                  unit={unit}
                  value={settings.sa[field]}
                  onChange={(text) => setSa({ [field]: text })}
                  readOnly={running}
                  error={read.errors.sa[field]}
                  placeholder={SA_EMPTY[field]}
                />
              </div>
            ))}
          </div>
          <p className="mt-1.5 mb-0 text-xs text-text-muted">
            Empty is R's <Name>NULL</Name>: no time limit, GenSA's {GENSA_MAXIT} steps, never stop
            early.
          </p>
        </Disclosure>
      ) : null}

      <Disclosure title="Genetic algorithm" hidden={sa || rsa}>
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

      {rsa ? null : sa ? (
        <RField
          r="seed"
          label="GenSA's seed"
          value={settings.sa.seed}
          onChange={(seed) => setSa({ seed })}
          readOnly={running}
          placeholder={String(GENSA_SEED)}
          hint={`R's GenSA always uses ${GENSA_SEED}; another seed runs here and in Python only.`}
          error={read.errors.sa.seed}
        />
      ) : (
        <RField
          r="seed"
          label="Random seed"
          value={settings.seed}
          onChange={(seed) => setSettings({ seed })}
          readOnly={running}
          hint="Empty: a new seed, reported with the result."
          error={read.errors.seed}
        />
      )}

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
