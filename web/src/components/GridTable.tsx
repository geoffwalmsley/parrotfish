// GridTable (DESIGN.md, Components; board docs/design/surface.html; #108): `ELEFAN`'s grid as
// TropFishR's default, examples and vignette write it, a row per range (`Linf_range`, `K_range`)
// with its from, to and steps. An empty field shows the default it stands for. A field that
// cannot be used is marked, with the row's message under the table, tied to it
// (`aria-describedby`).

import { useId } from "react";
import { ErrorIcon } from "./icons";

type Part = "from" | "to" | "steps";

const PARTS: readonly Part[] = ["from", "to", "steps"];

export interface GridRow {
  /** The row's key, passed back to `onChange`. */
  key: string;
  /** R's name (`Linf_range`). */
  r: string;
  from: string;
  to: string;
  steps: string;
  /** What an empty field stands for: TropFishR's default. */
  placeholder?: Partial<Record<Part, string>>;
  /** What is wrong with the row, and at which fields. */
  error?: Partial<Record<Part, boolean>> & { message: string };
}

export interface GridTableProps {
  rows: readonly GridRow[];
  onChange: (key: string, part: Part, text: string) => void;
  /** Locked while a fit runs. */
  readOnly?: boolean;
}

export function GridTable({ rows, onChange, readOnly = false }: GridTableProps) {
  const id = useId();
  const input = (row: GridRow, part: Part) => {
    const invalid = row.error?.[part];
    return (
      <input
        type="text"
        inputMode="decimal"
        autoComplete="off"
        spellCheck={false}
        aria-label={`${row.r} ${part}`}
        value={row[part]}
        placeholder={row.placeholder?.[part]}
        readOnly={readOnly}
        onChange={(event) => onChange(row.key, part, event.target.value)}
        aria-invalid={invalid ? true : undefined}
        aria-describedby={row.error ? `${id}-${row.key}` : undefined}
        className={`h-[26px] w-full min-w-0 rounded-control border px-2 text-sm text-text outline-none placeholder:text-text-muted focus-visible:outline-2 focus-visible:outline-offset-2 focus-visible:outline-focus ${invalid ? "border-danger shadow-[inset_0_0_0_1px_var(--color-danger)]" : "border-border-strong"} ${readOnly ? "bg-surface-sunken" : "bg-surface"}`}
      />
    );
  };
  const errors = rows.filter((row) => row.error);
  return (
    <div>
      <table className="w-full border-separate border-spacing-x-1.5 border-spacing-y-1 text-sm">
        <thead>
          <tr>
            <td className="w-[84px]" />
            {PARTS.map((part) => (
              <th
                key={part}
                scope="col"
                className="text-left text-xs font-semibold text-text-muted"
              >
                {part}
              </th>
            ))}
          </tr>
        </thead>
        <tbody>
          {rows.map((row) => (
            <tr key={row.key}>
              <th scope="row" className="text-left font-mono font-semibold">
                {row.r}
              </th>
              {PARTS.map((part) => (
                <td key={part}>{input(row, part)}</td>
              ))}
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
