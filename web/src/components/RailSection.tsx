// RailSection (DESIGN.md, Components): a numbered step of the settings rail. Open, it shows its
// fields; folded, a one-line summary (`MA 11 · addl.sqrt off · ASP 113.04`). Done: the step has
// what it needs, and its number is in the accent.

import { type ReactNode, useId } from "react";

export interface RailSectionProps {
  step: number;
  title: string;
  open: boolean;
  onToggle: () => void;
  /** The one-line summary when folded. */
  summary: ReactNode;
  /** What the header says when open (the R function: `lfqRestructure`). */
  aside?: ReactNode;
  done?: boolean;
  /** What shows under the heading when folded (section 4's "Set up the fit"). */
  folded?: ReactNode;
  children?: ReactNode;
}

export function RailSection({
  step,
  title,
  open,
  onToggle,
  summary,
  aside,
  done = false,
  folded,
  children,
}: RailSectionProps) {
  const id = useId();
  return (
    <section aria-labelledby={`${id}-title`} className="border-b border-border px-4 pt-3 pb-3.5">
      <h2 className="m-0">
        <button
          type="button"
          id={`${id}-title`}
          aria-expanded={open}
          aria-controls={`${id}-body`}
          onClick={onToggle}
          className="-mx-1 flex w-[calc(100%+0.5rem)] flex-wrap items-baseline justify-between gap-x-2 gap-y-0.5 rounded-control px-1 text-left hover:bg-surface-sunken"
        >
          <span className="inline-flex items-center whitespace-nowrap text-sm font-[650] tracking-[0.05em] uppercase">
            <span
              className={`mr-1.5 inline-grid size-[18px] place-items-center rounded-full text-tick font-bold tracking-normal ${done ? "bg-accent-soft text-accent" : "bg-surface-sunken text-text-muted"}`}
            >
              {step}
            </span>
            {title}
          </span>
          <span className="inline-flex min-w-0 items-center gap-1 text-xs font-normal text-text-muted">
            {open ? aside : summary}
          </span>
        </button>
      </h2>
      {!open && folded ? <div className="pt-2">{folded}</div> : null}
      <div id={`${id}-body`} hidden={!open} className="pt-2.5">
        {children}
      </div>
    </section>
  );
}
