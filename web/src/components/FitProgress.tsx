// FitProgress (DESIGN.md, Components and Behaviour; board docs/design/fit.html and
// results.html): the progress panel under the plot. Running: generation g of `maxiter`, a bar, the
// best and mean `Rn`, the `run` counter, the seed, the time, the fitness chart (`GA::plot`'s best
// and mean per generation) and Stop. Then finished, stopped (with Keep and Discard) or failed.
// The fitness values are the package's (`GaProgress`, `GaFit.bestFitness`, `meanFitness`).

import { useMemo } from "react";
import { fixed } from "../app/format";
import { Plot } from "../plot/Plot";
import type { Data } from "../plot/plotly";
import { readToken } from "../plot/plotTheme";
import { useTheme } from "../theme/theme";
import { Badge } from "./Badge";
import { Button } from "./Button";
import { ErrorIcon } from "./icons";

export type FitProgressState = "running" | "finished" | "stopped" | "failed";

export interface FitProgressProps {
  state: FitProgressState;
  /** The generations run so far, or in all. */
  iter: number;
  maxiter: number;
  /** Best and mean fitness (`Rn`) per generation. */
  best: readonly number[];
  mean: readonly number[];
  /** The GA's `run` counter at the last generation, and the `run` setting it stops at. */
  runCount: number;
  run: number;
  seed: number;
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

function Name({ children }: { children: string }) {
  return <span className="font-mono">{children}</span>;
}

/** `GA::plot(fit)`: best (solid, with points) and mean (dashed) fitness per generation. */
function FitnessChart({
  best,
  mean,
  maxiter,
}: {
  best: readonly number[];
  mean: readonly number[];
  maxiter: number;
}) {
  const { theme } = useTheme();
  const { data, layout } = useMemo(() => {
    void theme;
    const x = best.map((_, i) => i + 1);
    const traces: Data[] = [
      {
        type: "scatter",
        mode: "lines",
        x,
        y: [...mean],
        line: { color: readToken("--plot-mean"), width: 1.5, dash: "dash" },
        hoverinfo: "skip",
      },
      {
        type: "scatter",
        mode: "lines+markers",
        x,
        y: [...best],
        line: { color: readToken("--plot-best"), width: 2 },
        marker: { color: readToken("--plot-best"), size: 4 },
        hovertemplate: "Generation %{x}<br>Best Rn %{y:.4f}<extra></extra>",
      },
    ];
    return {
      data: traces,
      layout: {
        margin: { l: 52, r: 14, t: 8, b: 40 },
        xaxis: {
          range: [0.5, Math.max(maxiter, 2) + 0.5] as [number, number],
          title: { text: "Generation", font: { size: 12, color: readToken("--color-text-muted") } },
        },
        yaxis: {
          title: { text: "Rn", font: { size: 12, color: readToken("--color-text-muted") } },
          rangemode: "tozero" as const,
        },
      },
    };
  }, [best, mean, maxiter, theme]);
  const label =
    best.length > 0
      ? `Fitness per generation: ${best.length} of ${maxiter} generations, best Rn ${fixed(best[best.length - 1] as number, 4)}.`
      : `Fitness per generation: no generation yet, of ${maxiter}.`;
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
          Best of the generation
        </span>
        <span>
          <i
            aria-hidden="true"
            className="mr-1.5 inline-block h-0 w-[22px] border-t-2 border-dashed border-plot-mean align-middle"
          />
          Mean of the generation
        </span>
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
  switch (p.state) {
    case "running": {
      const tens = Math.floor(p.iter / 10) * 10;
      return tens > 0 ? `Fitting: generation ${tens} of ${p.maxiter}${rn}.` : "Fitting started.";
    }
    case "finished":
      return `Fit finished: ${p.ended}${rn}.`;
    case "stopped":
      return `Fit stopped at generation ${p.iter} of ${p.maxiter}${rn}.`;
    case "failed":
      return `The fit failed: ${p.message}`;
  }
}

export function FitProgress(props: FitProgressProps) {
  const { state, iter, maxiter, best, mean, runCount, run, seed, time, pending } = props;
  const last = best.length;
  let head: React.ReactNode;
  if (state === "running") {
    head = (
      <>
        <h2 className="text-md">
          Fitting: generation {iter} of {maxiter}
        </h2>
        <Badge tone="accent">Running</Badge>
        <span className="flex-1" />
        <span className="text-sm text-text-muted">{time} elapsed</span>
        <Button
          onClick={props.onStop}
          title="Stop after this generation and keep the result (Escape)"
        >
          Stop
        </Button>
      </>
    );
  } else if (state === "stopped" && pending) {
    head = (
      <>
        <h2 className="text-md">
          Fit stopped at generation {iter} of {maxiter}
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
            The result is the best of the {iter} generations run: the same as a run with{" "}
            <Name>{`maxiter = ${iter}`}</Name>. It is shown and exported as stopped. Keep it, or
            discard it.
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
          <div
            role="progressbar"
            aria-label="Generations"
            aria-valuemin={0}
            aria-valuemax={maxiter}
            aria-valuenow={iter}
            className="mt-2.5 h-1.5 overflow-hidden rounded-full bg-surface-sunken"
          >
            <i
              className="block h-full bg-accent"
              style={{ width: `${state === "finished" ? 100 : (iter / maxiter) * 100}%` }}
            />
          </div>
          <dl className="mt-3 mb-1 flex flex-wrap gap-x-6 gap-y-2">
            <Stat label="Best Rn">{last ? fixed(best[last - 1] as number, 4) : "—"}</Stat>
            <Stat label="Mean Rn">{last ? fixed(mean[last - 1] as number, 4) : "—"}</Stat>
            <Stat label="No gain for">
              {runCount} of {run}{" "}
              <span className="text-xs font-normal text-text-muted">
                (<Name>run</Name>)
              </span>
            </Stat>
            <Stat label="Seed">
              <span className="font-mono">{seed}</span>
            </Stat>
          </dl>
          <FitnessChart best={best} mean={mean} maxiter={maxiter} />
        </>
      )}
    </section>
  );
}
