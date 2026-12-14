// Segmented (DESIGN.md, Components): a choice of two to four views (Scores | Counts), buttons
// with `aria-pressed` on the current one, in a group named for screen readers.

export interface SegmentedOption<T extends string> {
  value: T;
  label: string;
  /** Not available now; `title` says why. */
  disabled?: boolean;
  title?: string;
}

export interface SegmentedProps<T extends string> {
  /** The group's name, for screen readers ("Show"). */
  label: string;
  options: readonly SegmentedOption<T>[];
  value: T;
  onChange: (value: T) => void;
  /** Takes the width of its container, the options sharing it. */
  full?: boolean;
}

export function Segmented<T extends string>({
  label,
  options,
  value,
  onChange,
  full = false,
}: SegmentedProps<T>) {
  return (
    // biome-ignore lint/a11y/useSemanticElements: a group of toggle buttons, not a fieldset of inputs
    <div
      role="group"
      aria-label={label}
      className={`${full ? "flex" : "inline-flex"} h-[30px] overflow-hidden rounded-control border border-border-strong`}
    >
      {options.map((option, k) => {
        const on = option.value === value;
        return (
          <button
            key={option.value}
            type="button"
            aria-pressed={on}
            disabled={option.disabled}
            title={option.title}
            onClick={() => onChange(option.value)}
            className={[
              "px-2.5 text-sm whitespace-nowrap focus-visible:-outline-offset-2",
              full ? "flex-1" : "",
              k > 0 ? "border-l border-border" : "",
              on
                ? "bg-accent-soft font-semibold text-accent"
                : "bg-surface text-text-muted enabled:hover:bg-surface-sunken enabled:hover:text-text",
              "disabled:cursor-not-allowed disabled:opacity-60",
            ].join(" ")}
          >
            {option.label}
          </button>
        );
      })}
    </div>
  );
}
