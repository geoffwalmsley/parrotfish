// BoundsTable (DESIGN.md, Components; board docs/design/fit.html): `low_par` and `up_par` per
// parameter searched, TropFishR's defaults filled in. A pair that cannot be used is marked at
// both fields, with the message under the table, tied to them (`aria-describedby`).

import { useId } from "react";
import { ErrorIcon } from "./icons";

export interface BoundsRow {
  /** The package's key (`tAnchor`). */
  key: string;
  /** R's name (`t_anchor`). */
  r: string;
  low: string;
  up: string;
  /** What is wrong with the pair, and at which field. */
  error?: { low?: boolean; up?: boolean; message: string };
}

export interface BoundsTableProps {
  rows: readonly BoundsRow[];
  onChange: (side: "low" | "up", key: string, text: string) => void;
  /** Locked while a fit runs. */
  readOnly?: boolean;
}

export function BoundsTable({ rows, onChange, readOnly = false }: BoundsTableProps) {
  const id = useId();
  const input = (row: BoundsRow, side: "low" | "up") => {
    const invalid = side === "low" ? row.error?.low : row.error?.up;
    return (
      <input
        type="text"
        inputMode="decimal"
        autoComplete="off"
        spellCheck={false}
        aria-label={`${side === "low" ? "low_par" : "up_par"} of ${row.r}`}
        value={side === "low" ? row.low : row.up}
        readOnly={readOnly}
        onChange={(event) => onChange(side, row.key, event.target.value)}
        aria-invalid={invalid ? true : undefined}
        aria-describedby={row.error ? `${id}-${row.key}` : undefined}
        className={`h-[26px] w-full min-w-0 rounded-control border px-2 text-sm text-text outline-none focus-visible:outline-2 focus-visible:outline-offset-2 focus-visible:outline-focus ${invalid ? "border-danger shadow-[inset_0_0_0_1px_var(--color-danger)]" : "border-border-strong"} ${readOnly ? "bg-surface-sunken" : "bg-surface"}`}
      />
    );
  };
  const errors = rows.filter((row) => row.error);
  return (
    <div>
      <table className="w-full border-separate border-spacing-x-1.5 border-spacing-y-1 text-sm">
        <thead>
          <tr>
            <td className="w-[72px]" />
            <th scope="col" className="text-left text-xs font-semibold text-text-muted">
              <span className="font-mono">low_par</span>
            </th>
            <th scope="col" className="text-left text-xs font-semibold text-text-muted">
              <span className="font-mono">up_par</span>
            </th>
          </tr>
        </thead>
        <tbody>
          {rows.map((row) => (
            <tr key={row.key}>
              <th scope="row" className="text-left font-mono font-semibold">
                {row.r}
              </th>
              <td>{input(row, "low")}</td>
              <td>{input(row, "up")}</td>
            </tr>
          ))}
        </tbody>
      </table>
      {errors.map((row) => (
        <p
          key={row.key}
          id={`${id}-${row.key}`}
          role="alert"
          className="mt-1 mb-0 flex items-start gap-1 text-xs text-danger"
        >
          <ErrorIcon size={14} className="mt-px flex-none" />
          <span>{row.error?.message}</span>
        </p>
      ))}
    </div>
  );
}
