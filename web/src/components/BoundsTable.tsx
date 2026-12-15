// BoundsTable (DESIGN.md, Components; board docs/design/fit.html): `low_par` and `up_par` per
// parameter searched, TropFishR's defaults filled in; for `ELEFAN_SA`, `init_par` first (#107).
// A pair that cannot be used is marked at both fields, with the message under the table, tied
// to them (`aria-describedby`).

import { useId } from "react";
import { ErrorIcon } from "./icons";

export interface BoundsRow {
  /** The package's key (`tAnchor`). */
  key: string;
  /** R's name (`t_anchor`). */
  r: string;
  low: string;
  up: string;
  /** `init_par`, when the table has its column. */
  init?: string;
  /** What is wrong with the pair, and at which field. */
  error?: { low?: boolean; up?: boolean; init?: boolean; message: string };
}

type Side = "low" | "up" | "init";

const R_SIDE: Record<Side, string> = { low: "low_par", up: "up_par", init: "init_par" };

export interface BoundsTableProps {
  rows: readonly BoundsRow[];
  onChange: (side: Side, key: string, text: string) => void;
  /** Locked while a fit runs. */
  readOnly?: boolean;
  /** Shows `init_par`, the starting values (`ELEFAN_SA`). */
  withInit?: boolean;
}

export function BoundsTable({
  rows,
  onChange,
  readOnly = false,
  withInit = false,
}: BoundsTableProps) {
  const id = useId();
  const input = (row: BoundsRow, side: Side) => {
    const invalid = row.error?.[side];
    return (
      <input
        type="text"
        inputMode="decimal"
        autoComplete="off"
        spellCheck={false}
        aria-label={`${R_SIDE[side]} of ${row.r}`}
        value={(side === "init" ? row.init : side === "low" ? row.low : row.up) ?? ""}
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
            <td className={withInit ? "w-[64px]" : "w-[72px]"} />
            {withInit ? (
              <th scope="col" className="text-left text-xs font-semibold text-text-muted">
                <span className="font-mono">init_par</span>
              </th>
            ) : null}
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
              {withInit ? <td>{input(row, "init")}</td> : null}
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
