// Checkbox (DESIGN.md, Components): a setting that is on or off (`addl.sqrt`, seasonal growth,
// Shading). A native checkbox in the accent, with its label beside it.

import type { ReactNode } from "react";

export interface CheckboxProps {
  checked: boolean;
  onChange: (checked: boolean) => void;
  /** The label: R's name in mono and the plain words. */
  children: ReactNode;
  disabled?: boolean;
  /** Why it is disabled, or what it does. */
  title?: string;
  className?: string;
}

export function Checkbox({
  checked,
  onChange,
  children,
  disabled = false,
  title,
  className = "",
}: CheckboxProps) {
  return (
    <label
      title={title}
      className={`flex min-h-6 items-center gap-2 text-sm ${disabled ? "cursor-not-allowed text-text-muted" : "cursor-pointer"} ${className}`}
    >
      <input
        type="checkbox"
        checked={checked}
        disabled={disabled}
        onChange={(event) => onChange(event.target.checked)}
        className="size-4 flex-none cursor-[inherit]"
        style={{ accentColor: "var(--color-accent)" }}
      />
      <span>{children}</span>
    </label>
  );
}
