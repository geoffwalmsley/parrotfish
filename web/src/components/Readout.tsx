// Readout (DESIGN.md, Components): one computed value in the rail (`ASP`, `Rn` of the entered
// curves), from the package, on the sunken surface.

import type { ReactNode } from "react";

export interface ReadoutProps {
  /** R's name: `ASP`. */
  r: string;
  /** The plain label: "available peaks". */
  label: string;
  /** The value, formatted; a dash when there is none. */
  value: ReactNode;
}

export function Readout({ r, label, value }: ReadoutProps) {
  return (
    <output className="mt-2 flex items-baseline justify-between gap-2 rounded-control bg-surface-sunken px-2 py-1.5 text-sm">
      <span>
        <span className="font-mono">{r}</span> <span className="text-text-muted">{label}</span>
      </span>
      <b className="font-semibold">{value}</b>
    </output>
  );
}
