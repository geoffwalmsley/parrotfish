// RunList (DESIGN.md, Components and decision 4; board docs/design/results.html): this
// session's runs (method, seed, `Rn`, `Linf`, `K`), in memory only. Choosing one shows it: its curves,
// estimates, progress and exports.

import { type FitRun, seedOf } from "../app/fit";
import { fixed } from "../app/format";

export interface RunListProps {
  runs: readonly FitRun[];
  current: number | null;
  onSelect: (id: number) => void;
}

export function RunList({ runs, current, onSelect }: RunListProps) {
  return (
    <div>
      <h3 className="text-base font-semibold">This session</h3>
      <ul className="mt-1 mb-0 list-none p-0 text-xs">
        {runs.map((run) => {
          const on = run.id === current;
          return (
            <li key={run.id}>
              <button
                type="button"
                aria-current={on ? "true" : undefined}
                onClick={() => onSelect(run.id)}
                className={`flex w-full flex-wrap items-baseline justify-between gap-x-2 rounded-control px-1 py-1.5 text-left hover:bg-surface-sunken ${on ? "font-semibold text-text" : "text-text-muted"}`}
              >
                <span className="font-mono whitespace-nowrap">
                  #{run.id} · {run.method}
                  {seedOf(run) !== null ? ` · seed ${seedOf(run)}` : ""}
                  {run.stoppedAt !== null ? ` · stopped at ${run.stoppedAt}` : ""}
                </span>
                <span className="ml-auto text-right whitespace-nowrap">
                  Rn {fixed(run.fit.RnMax, 3)} · Linf {fixed(run.fit.Linf, 2)} · K{" "}
                  {fixed(run.fit.K, 3)}
                </span>
              </button>
            </li>
          );
        })}
      </ul>
      <p className="mt-1 mb-0 text-xs text-text-muted">
        Kept in memory only, until the page is closed.
      </p>
    </div>
  );
}
