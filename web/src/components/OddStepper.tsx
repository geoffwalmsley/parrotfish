// OddStepper (DESIGN.md, Components): `MA`, − and + by 2, odd only, at least 1. The middle is a
// text field too, so any value can be typed; the core's message says what is wrong with one it
// cannot take, at the field.

import { useId } from "react";
import { parseNumber } from "../app/format";
import { ErrorIcon } from "./icons";

export interface OddStepperProps {
  r: string;
  label: string;
  value: string;
  onChange: (value: string) => void;
  hint?: string;
  error?: string;
  /** Locked while a fit runs: readable, not editable. */
  readOnly?: boolean;
}

/** The next odd number up or down by 2 from what is typed, at least 1. */
export function stepOdd(text: string, by: 2 | -2): string {
  const n = parseNumber(text);
  if (n === null) return "5";
  const odd = Math.round(n) % 2 === 0 ? Math.round(n) + (by > 0 ? 1 : -1) : Math.round(n) + by;
  return String(Math.max(1, odd));
}

export function OddStepper({
  r,
  label,
  value,
  onChange,
  hint,
  error,
  readOnly = false,
}: OddStepperProps) {
  const id = useId();
  const n = parseNumber(value);
  const describedBy = [hint ? `${id}-hint` : "", error ? `${id}-error` : ""]
    .filter(Boolean)
    .join(" ");
  const button =
    "grid w-[30px] place-items-center bg-surface-sunken text-text-muted enabled:hover:text-text disabled:cursor-not-allowed disabled:opacity-50 focus-visible:-outline-offset-2";
  return (
    <div className="my-2 grid grid-cols-[88px_minmax(0,1fr)] items-center gap-x-2.5 gap-y-1">
      <label htmlFor={id} className="text-sm leading-tight">
        <span className="block font-mono text-sm font-semibold">{r}</span>
        <span className="block text-xs text-text-muted">{label}</span>
      </label>
      <span
        className={`inline-flex h-[30px] w-fit items-stretch overflow-hidden rounded-control border ${error ? "border-danger" : "border-border-strong"}`}
      >
        <button
          type="button"
          aria-label={`${r} down by 2`}
          disabled={readOnly || (n !== null && n <= 1)}
          onClick={() => onChange(stepOdd(value, -2))}
          className={button}
        >
          −
        </button>
        <input
          id={id}
          type="text"
          inputMode="numeric"
          autoComplete="off"
          value={value}
          readOnly={readOnly}
          onChange={(event) => onChange(event.target.value)}
          onKeyDown={(event) => {
            if (readOnly) return;
            if (event.key === "ArrowUp" || event.key === "ArrowDown") {
              event.preventDefault();
              onChange(stepOdd(value, event.key === "ArrowUp" ? 2 : -2));
            }
          }}
          aria-invalid={error ? true : undefined}
          aria-describedby={describedBy || undefined}
          className={`w-11 border-x border-border text-center text-base font-semibold outline-none ${readOnly ? "bg-surface-sunken" : "bg-surface"}`}
        />
        <button
          type="button"
          aria-label={`${r} up by 2`}
          disabled={readOnly}
          onClick={() => onChange(stepOdd(value, 2))}
          className={button}
        >
          +
        </button>
      </span>
      {hint ? (
        <span id={`${id}-hint`} className="col-start-2 text-xs text-text-muted">
          {hint}
        </span>
      ) : null}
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
