// FitProgress (DESIGN.md, Components and Behaviour; board docs/design/fit.html and
// results.html): the progress panel under the plot. Running `ELEFAN_GA`: generation g of
// `maxiter`, a bar, the best and mean `Rn`, the `run` counter, the seed, the time, the fitness
// chart (`GA::plot`'s best and mean per generation) and Stop. Running `ELEFAN_SA` (#107): step k
// of `maxit`, the bar against `maxit` and the clock against `SA_time`, the best `Rn`, the
// temperature, the evaluations, the seed, the best `Rn` per temperature step and Stop. Running
// `ELEFAN` (#108): cell k of the grid, a bar, the best `Rn` so far and the cell just scored, and
// Stop; no chart (the score surface is the plot). Then finished, stopped (with Keep and Discard)
// or failed. The values are the package's (`GaProgress`, `GaFit.bestFitness`, `meanFitness`;
// `SaProgress`; `RsaProgress`).

import { useMemo } from "react";
import { fixed, grouped } from "../app/format";
import { Plot } from "../plot/Plot";
import type { Data } from "../plot/plotly";
import { readToken } from "../plot/plotTheme";
import { useTheme } from "../theme/theme";
import { Badge } from "./Badge";
import { Button } from "./Button";
import { ErrorIcon } from "./icons";

export type FitProgressState = "running" | "finished" | "stopped" | "failed";

interface Common {
  state: FitProgressState;
  /** The generations (temperature steps, cells) run so far, or in all. */
  iter: number;
  /** `maxiter` (`ELEFAN_GA`), `maxit` (`ELEFAN_SA`) or the cells of the grid (`ELEFAN`). */
  maxiter: number;
  /** Best fitness (`Rn`) per generation or step; for `ELEFAN` the best so far alone. */
  best: readonly number[];
  /** The seed; `ELEFAN` has none (null). */
  seed: number | null;
  /** Elapsed time, formatted ("0:02 elapsed", or "3.1 s" once ended). */
  time: string;
  /** How it ended, for finished and stopped ("50 of 50 generations: maxiter reached"). */
  ended?: string;
  /** A stopped fit not yet kept: Keep and Discard. */
  pending?: boolean;
  /** The core's message, for a failed fit. */
  message?: string;
  onStop?: () => void;
  onKeep?: () => void;
  onDiscard?: () => void;
}

interface GaDetail {
  method?: "ELEFAN_GA";
  /** Mean fitness per generation. */
  mean: readonly number[];
  /** The GA's `run` counter at the last generation, and the `run` setting it stops at. */
  runCount: number;
  run: number;
}

interface SaDetail {
  method: "ELEFAN_SA";
  /** The last step's temperature, and the evaluations of the score so far. */
  temperature: number | null;
  evaluations: number;
  /** `SA_time` in seconds, or null; and the time so far, for the bar while running. */
  saTime: number | null;
  elapsedMs: number;
}

interface RsaDetail {
  method: "ELEFAN";
  /** The cell just scored (its `Linf` and `K`), while running. */
  cell: { Linf: number; K: number } | null;
}

export type FitProgressProps = Common & (GaDetail | SaDetail | RsaDetail);

/** The unit of a fit's progress: a generation of the GA, a temperature step of GenSA, a cell. */
function unitOf(p: FitProgressProps): string {
  return p.method === "ELEFAN_SA" ? "step" : p.method === "ELEFAN" ? "cell" : "generation";
}

/** A temperature to 3 significant digits, as R prints it short (`1e+05` as `100000`). */
function temperatureText(t: number | null): string {
  if (t === null || !Number.isFinite(t)) return "—";
  return String(Number(t.toPrecision(3)));
}

function Name({ children }: { children: string }) {
  return <span className="font-mono">{children}</span>;
}

/**
 * `GA::plot(fit)`: best (solid, with points) and mean (dashed) fitness per generation; for
 * `ELEFAN_SA` (no `mean`), the best score after each temperature step. Its x axis runs to
 * `maxiter` for the GA; GenSA's `maxit` (5000 by default) is mostly cut short by `SA_time`, so
 * the SA's axis follows the steps run.
 */
function FitnessChart({
  best,
  mean,
  maxiter,
}: {
  best: readonly number[];
  mean: readonly number[] | null;
  maxiter: number;
}) {
  const { theme } = useTheme();
  const unit = mean ? "Generation" : "Temperature step";
  const { data, layout } = useMemo(() => {
    void theme;
    const x = best.map((_, i) => i + 1);
    const traces: Data[] = [];
    if (mean)
      traces.push({
        type: "scatter",
        mode: "lines",
        x,
        y: [...mean],
        line: { color: readToken("--plot-mean"), width: 1.5, dash: "dash" },
        hoverinfo: "skip",
      });
    traces.push({
      type: "scatter",
      mode: mean || best.length <= 200 ? "lines+markers" : "lines",
      x,
      y: [...best],
      line: { color: readToken("--plot-best"), width: 2 },
      marker: { color: readToken("--plot-best"), size: 4 },
      hovertemplate: `${unit} %{x}<br>Best Rn %{y:.4f}<extra></extra>`,
    });
    return {
      data: traces,
      layout: {
        margin: { l: 52, r: 14, t: 8, b: 40 },
        xaxis: {
          range: mean
            ? ([0.5, Math.max(maxiter, 2) + 0.5] as [number, number])
            : ([0.5, Math.max(best.length, 2) + 0.5] as [number, number]),
          title: { text: unit, font: { size: 12, color: readToken("--color-text-muted") } },
        },
        yaxis: {
          title: { text: "Rn", font: { size: 12, color: readToken("--color-text-muted") } },
          rangemode: "tozero" as const,
        },
      },
    };
  }, [best, mean, maxiter, theme, unit]);
  const units = mean ? "generations" : "steps";
  const label =
    best.length > 0
      ? `Fitness per ${unit.toLowerCase()}: ${best.length} of ${maxiter} ${units}, best Rn ${fixed(best[best.length - 1] as number, 4)}.`
      : `Fitness per ${unit.toLowerCase()}: no ${mean ? "generation" : "step"} yet, of ${maxiter}.`;
  return (
    <div className="flex flex-wrap items-end gap-4">
      <Plot
        data={data}
        layout={layout}
        label={label}
        className="min-w-0 flex-1"
        style={{ height: 170 }}
      />
      <div className="flex flex-col gap-1.5 pb-2 text-xs text-text-muted">
        <span>
          <i
            aria-hidden="true"
            className="mr-1.5 inline-block h-0 w-[22px] border-t-2 border-plot-best align-middle"
          />
          {mean ? "Best of the generation" : "Best so far, per step"}
        </span>
        {mean ? (
          <span>
            <i
              aria-hidden="true"
              className="mr-1.5 inline-block h-0 w-[22px] border-t-2 border-dashed border-plot-mean align-middle"
            />
            Mean of the generation
          </span>
        ) : null}
      </div>
    </div>
  );
}

function Stat({ label, children }: { label: string; children: React.ReactNode }) {
  return (
    <div>
      <dt className="text-xs text-text-muted">{label}</dt>
      <dd className="m-0 text-lg font-semibold">{children}</dd>
    </div>
  );
}

/** What the screen reader hears: every 10 generations and at the end (DESIGN.md, Accessibility). */
function announcement(p: FitProgressProps): string {
  const best = p.best.at(-1);
  const rn = best === undefined ? "" : `, best Rn ${fixed(best, 4)}`;
  const unit = unitOf(p);
  switch (p.state) {
    case "running": {
      // ELEFAN's cells are many and quick: every tenth of the grid
      const every = p.method === "ELEFAN" ? Math.max(10, Math.ceil(p.maxiter / 10)) : 10;
      const tens = Math.floor(p.iter / every) * every;
      if (p.method === "ELEFAN")
        return tens > 0
          ? `Scoring: cell ${grouped(tens)} of ${grouped(p.maxiter)}${rn}.`
          : "Scoring started.";
      return tens > 0 ? `Fitting: ${unit} ${tens} of ${p.maxiter}${rn}.` : "Fitting started.";
    }
    case "finished":
      return `Fit finished: ${p.ended}${rn}.`;
    case "stopped":
      return p.method === "ELEFAN"
        ? `Fit stopped after ${grouped(p.iter)} of ${grouped(p.maxiter)} cells${rn}.`
        : `Fit stopped at ${unit} ${p.iter} of ${p.maxiter}${rn}.`;
    case "failed":
      return `The fit failed: ${p.message}`;
  }
}

/** The progress bar's share: generations of `maxiter`; for `ELEFAN_SA`, steps of `maxit` or time of `SA_time`, whichever is further. */
function share(p: FitProgressProps): number {
  if (p.state === "finished") return 1;
  const steps = p.maxiter > 0 ? p.iter / p.maxiter : 0;
  if (p.method !== "ELEFAN_SA" || p.saTime === null) return Math.min(1, steps);
  return Math.min(1, Math.max(steps, p.elapsedMs / 1000 / p.saTime));
}

/** `SA_time` as the clock shows it: `1:00`. */
function limitClock(seconds: number): string {
  const s = Math.round(seconds);
  return `${Math.floor(s / 60)}:${String(s % 60).padStart(2, "0")}`;
}

export function FitProgress(props: FitProgressProps) {
  const { state, iter, maxiter, best, seed, time, pending } = props;
  const sa = props.method === "ELEFAN_SA" ? props : null;
  const rsa = props.method === "ELEFAN" ? props : null;
  const ga = props.method === "ELEFAN_SA" || props.method === "ELEFAN" ? null : props;
  const unit = unitOf(props);
  const last = best.length;
  let head: React.ReactNode;
  if (state === "running") {
    head = (
      <>
        <h2 className="text-md">
          {rsa
            ? `Scoring: cell ${grouped(iter)} of ${grouped(maxiter)}`
            : `Fitting: ${unit} ${iter} of ${maxiter}`}
        </h2>
        <Badge tone="accent">Running</Badge>
        <span className="flex-1" />
        <span className="text-sm text-text-muted">
          {sa && sa.saTime !== null
            ? `${time} of ${limitClock(sa.saTime)} (SA_time)`
            : `${time} elapsed`}
        </span>
        <Button
          onClick={props.onStop}
          title={`Stop after this ${unit} and keep the result (Escape)`}
        >
          Stop
        </Button>
      </>
    );
  } else if (state === "stopped" && pending) {
    head = (
      <>
        <h2 className="text-md">
          {rsa
            ? `Fit stopped after ${grouped(iter)} of ${grouped(maxiter)} cells`
            : `Fit stopped at ${unit} ${iter} of ${maxiter}`}
        </h2>
        <Badge tone="warning">Stopped</Badge>
      </>
    );
  } else if (state === "failed") {
    head = (
      <>
        <h2 className="text-md">Fit failed</h2>
        <Badge tone="danger">Failed</Badge>
      </>
    );
  } else {
    head = (
      <>
        <h2 className="text-md">Fit progress</h2>
        {state === "stopped" ? (
          <Badge tone="warning">Stopped</Badge>
        ) : (
          <Badge tone="success">Finished</Badge>
        )}
        <span className="text-sm text-text-muted">
          {props.ended} · {time}
        </span>
      </>
    );
  }

  return (
    <section
      aria-label="Fit progress"
      className="mt-3 rounded-panel border border-border bg-surface px-4 pt-3 pb-3.5"
    >
      <p className="sr-only" aria-live="polite">
        {announcement(props)}
      </p>
      <header className="flex flex-wrap items-center gap-x-2.5 gap-y-1.5">{head}</header>
      {state === "stopped" && pending ? (
        <>
          <p className="mt-2 mb-0 text-sm">
            {rsa ? (
              <>
                The result is the best of the {grouped(iter)} cells scored, of {grouped(maxiter)}. R
                scores every cell, so its call gives the whole grid's estimates; Python's stops here
                too.
              </>
            ) : sa ? (
              <>
                The result is the best of the {iter} steps run: the same as a run with{" "}
                <Name>{`maxit = ${iter + 1}`}</Name> and no <Name>SA_time</Name> (GenSA's last step
                only ends the run).
              </>
            ) : (
              <>
                The result is the best of the {iter} generations run: the same as a run with{" "}
                <Name>{`maxiter = ${iter}`}</Name>.
              </>
            )}{" "}
            It is shown and exported as stopped. Keep it, or discard it.
          </p>
          <div className="mt-2.5 flex gap-2">
            <Button variant="primary" onClick={props.onKeep}>
              Keep the result
            </Button>
            <Button onClick={props.onDiscard}>Discard</Button>
          </div>
        </>
      ) : state === "failed" ? (
        <>
          <p className="mt-2 mb-0 flex items-start gap-1.5 font-mono text-sm">
            <ErrorIcon size={16} className="mt-0.5 flex-none text-danger" />
            {props.message}
          </p>
          <p className="mt-1.5 mb-0 text-sm text-text-muted">
            Nothing was kept. Change the settings, or the data, and run it again.
          </p>
        </>
      ) : (
        <>
          {sa ? (
            <div
              role="progressbar"
              aria-label={sa.saTime !== null ? "Steps and time" : "Steps"}
              aria-valuemin={0}
              aria-valuemax={100}
              aria-valuenow={Math.round(share(props) * 100)}
              aria-valuetext={`Step ${iter} of ${maxiter}${sa.saTime !== null && state === "running" ? `, ${time} of ${limitClock(sa.saTime)}` : ""}`}
              className="mt-2.5 h-1.5 overflow-hidden rounded-full bg-surface-sunken"
            >
              <i className="block h-full bg-accent" style={{ width: `${share(props) * 100}%` }} />
            </div>
          ) : rsa ? (
            <div
              role="progressbar"
              aria-label="Cells"
              aria-valuemin={0}
              aria-valuemax={maxiter}
              aria-valuenow={iter}
              aria-valuetext={`Cell ${iter} of ${maxiter}`}
              className="mt-2.5 h-1.5 overflow-hidden rounded-full bg-surface-sunken"
            >
              <i className="block h-full bg-accent" style={{ width: `${share(props) * 100}%` }} />
            </div>
          ) : (
            <div
              role="progressbar"
              aria-label="Generations"
              aria-valuemin={0}
              aria-valuemax={maxiter}
              aria-valuenow={iter}
              className="mt-2.5 h-1.5 overflow-hidden rounded-full bg-surface-sunken"
            >
              <i className="block h-full bg-accent" style={{ width: `${share(props) * 100}%` }} />
            </div>
          )}
          <dl className="mt-3 mb-1 flex flex-wrap gap-x-6 gap-y-2">
            <Stat label="Best Rn">{last ? fixed(best[last - 1] as number, 4) : "—"}</Stat>
            {ga ? (
              <>
                <Stat label="Mean Rn">{last ? fixed(ga.mean[last - 1] as number, 4) : "—"}</Stat>
                <Stat label="No gain for">
                  {ga.runCount} of {ga.run}{" "}
                  <span className="text-xs font-normal text-text-muted">
                    (<Name>run</Name>)
                  </span>
                </Stat>
              </>
            ) : null}
            {sa ? (
              <>
                <Stat label="Temperature">{temperatureText(sa.temperature)}</Stat>
                <Stat label="Evaluations">{grouped(sa.evaluations)}</Stat>
              </>
            ) : null}
            {rsa ? (
              <>
                <Stat label="Cells">
                  {grouped(iter)} of {grouped(maxiter)}
                </Stat>
                {rsa.cell && state === "running" ? (
                  <Stat label="Scoring">
                    <span className="font-mono text-base">
                      Linf {fixed(rsa.cell.Linf, 2)} · K {fixed(rsa.cell.K, 3)}
                    </span>
                  </Stat>
                ) : null}
              </>
            ) : null}
            {seed !== null ? (
              <Stat label="Seed">
                <span className="font-mono">{seed}</span>
              </Stat>
            ) : null}
          </dl>
          {rsa ? null : <FitnessChart best={best} mean={ga ? ga.mean : null} maxiter={maxiter} />}
        </>
      )}
    </section>
  );
}
