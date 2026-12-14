// RField (DESIGN.md, Components): a setting, with R's name in mono and a plain label, the input,
// its unit, a hint and an error tied to it (`aria-describedby`, announced). The value is the
// text typed (DESIGN.md: "Settings show what the user typed").

import { useId } from "react";
import { ErrorIcon } from "./icons";

export interface RFieldProps {
  /** R's name: `Linf`. */
  r: string;
  /** The plain label: "Asymptotic length". */
  label: string;
  value: string;
  onChange: (value: string) => void;
  unit?: string;
  hint?: string;
  error?: string;
  /** Label above the input, for two fields side by side. */
  stacked?: boolean;
  placeholder?: string;
  /** Locked while a fit runs: readable, not editable (DESIGN.md, Behaviour). */
  readOnly?: boolean;
}

export function RField({
  r,
  label,
  value,
  onChange,
  unit,
  hint,
  error,
  stacked = false,
  placeholder,
  readOnly = false,
}: RFieldProps) {
  const id = useId();
  const hintId = `${id}-hint`;
  const errorId = `${id}-error`;
  const describedBy = [hint ? hintId : "", error ? errorId : ""].filter(Boolean).join(" ");
  return (
    <div
      className={`my-2 grid items-center gap-x-2.5 gap-y-1 ${stacked ? "grid-cols-1 content-start gap-y-0.5" : "grid-cols-[88px_minmax(0,1fr)]"}`}
    >
      <label htmlFor={id} className="text-sm leading-tight">
        <span className="block font-mono text-sm font-semibold">{r}</span>
        <span className="block text-xs text-text-muted">{label}</span>
      </label>
      <div
        className={`flex h-[30px] min-w-0 items-center rounded-control border focus-within:outline-2 focus-within:outline-offset-2 focus-within:outline-focus ${error ? "border-danger shadow-[inset_0_0_0_1px_var(--color-danger)]" : "border-border-strong"} ${readOnly ? "bg-surface-sunken" : "bg-surface"}`}
      >
        <input
          id={id}
          type="text"
          inputMode="decimal"
          autoComplete="off"
          spellCheck={false}
          value={value}
          placeholder={placeholder}
          readOnly={readOnly}
          onChange={(event) => onChange(event.target.value)}
          aria-invalid={error ? true : undefined}
          aria-describedby={describedBy || undefined}
          className="h-full min-w-0 flex-1 bg-transparent px-2 text-base outline-none placeholder:text-text-muted"
        />
        {unit ? <span className="pr-2 pl-1.5 text-xs text-text-muted">{unit}</span> : null}
      </div>
      {hint ? (
        <span id={hintId} className={`text-xs text-text-muted ${stacked ? "" : "col-start-2"}`}>
          {hint}
        </span>
      ) : null}
      {error ? (
        <span
          id={errorId}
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
