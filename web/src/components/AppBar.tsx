// AppBar (DESIGN.md, Layout and Components): 48px; the logo; the data in use (the file name in
// mono, its length classes, samples and date range, "Change data"); the privacy line, on every
// screen in the same words; Help (HelpPanel, #85); the theme toggle. On the load page, the file just read or that could
// not be read ("synLFQ4.csv read just now"), or nothing.

import { useState } from "react";
import type { DataSummary } from "../app/store";
import { useTheme } from "../theme/theme";
import { HelpPanel } from "./HelpPanel";
import { LockIcon, Logo, MoonIcon, SunIcon } from "./icons";

/** The privacy line (DESIGN.md, Principle 4): the same words on every screen. */
export const PRIVACY_LINE = "Runs in your browser. Nothing is uploaded.";

export interface AppBarProps {
  /** The data in use; none on the load page. */
  data?: DataSummary | null;
  /** On the load page: the file just read, or that could not be read, and what happened. */
  file?: { name: string; note: string } | null;
  /** Where the logo leads: Home. */
  homeHref: string;
  /** Opens the load page to choose other data. */
  onChangeData?: () => void;
}

const grouped = new Intl.NumberFormat("en-GB");

export function AppBar({ data, file, homeHref, onChangeData }: AppBarProps) {
  const { theme, toggle } = useTheme();
  const [help, setHelp] = useState(false);
  const other = theme === "dark" ? "light" : "dark";
  return (
    <header className="flex min-h-12 flex-wrap items-center gap-x-4 gap-y-1 border-b border-border bg-surface px-4 py-2 lg:h-12 lg:flex-nowrap lg:py-0">
      <a
        href={homeHref}
        className="flex items-center gap-2 rounded-control text-md text-text no-underline"
        style={{ letterSpacing: "-0.01em" }}
      >
        <Logo />
        <span>parrotfish</span>
      </a>
      {data ? (
        <div className="flex min-w-0 flex-wrap items-baseline gap-x-2.5 border-l border-border pl-4 lg:h-6 lg:flex-nowrap lg:leading-6">
          <span className="min-w-[8ch] truncate font-mono text-[0.92em] font-semibold">
            {data.fileName}
          </span>
          <span className="text-sm text-text-muted lg:whitespace-nowrap">
            {grouped.format(data.nLengths)} length classes · {grouped.format(data.nSamples)} samples
            · <span className="whitespace-nowrap font-mono">{data.firstDate}</span> to{" "}
            <span className="whitespace-nowrap font-mono">{data.lastDate}</span>
          </span>
          {onChangeData ? (
            <button
              type="button"
              onClick={onChangeData}
              className="whitespace-nowrap rounded-control text-sm text-text-muted hover:text-text hover:underline"
            >
              Change data
            </button>
          ) : null}
        </div>
      ) : file ? (
        <div className="flex min-w-0 flex-wrap items-baseline gap-x-2.5 border-l border-border pl-4 lg:h-6 lg:flex-nowrap lg:leading-6">
          <span className="min-w-[8ch] truncate font-mono text-[0.92em] font-semibold">
            {file.name}
          </span>
          <span className="text-sm text-text-muted lg:whitespace-nowrap">{file.note}</span>
        </div>
      ) : null}
      <div className="flex-1" />
      <span className="inline-flex items-center gap-1.5 whitespace-nowrap text-sm text-text-muted">
        <LockIcon size={14} className="text-success" />
        {PRIVACY_LINE}
      </span>
      <a
        href="./docs/"
        target={data ? "_blank" : undefined}
        rel={data ? "noopener noreferrer" : undefined}
        className="inline-flex min-h-6 items-center whitespace-nowrap rounded-control text-sm text-text-muted no-underline hover:text-text hover:underline"
      >
        Docs
        {data ? <span className="sr-only"> (opens in a new tab)</span> : null}
      </a>
      <button
        type="button"
        aria-haspopup="dialog"
        onClick={() => setHelp(true)}
        className="min-h-6 rounded-control text-sm text-text-muted hover:text-text hover:underline"
      >
        Help
      </button>
      <button
        type="button"
        onClick={toggle}
        aria-label={`Switch to the ${other} theme`}
        title={`Switch to the ${other} theme`}
        className="inline-grid size-8 place-items-center rounded-control border border-transparent text-text-muted hover:bg-surface-sunken hover:text-text"
      >
        {theme === "dark" ? <SunIcon /> : <MoonIcon />}
      </button>
      {help ? <HelpPanel onClose={() => setHelp(false)} /> : null}
    </header>
  );
}
