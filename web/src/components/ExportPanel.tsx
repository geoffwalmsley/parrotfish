// ExportPanel (DESIGN.md, Components; board docs/design/results.html): a run's exports and code.
// "Estimates and settings (CSV)" (the primary action), "Settings (JSON)" and "Plot (SVG)"; then
// "Run it in R", the TropFishR call that gives the same estimates, with Copy, and the Python call
// to copy (DESIGN.md, decision 5).

import { useState } from "react";
import { copyText, saveText } from "../app/download";
import {
  estimatesCsv,
  exportName,
  GA_VERSION,
  pythonCall,
  rCall,
  settingsJson,
  type Versions,
} from "../app/exports";
import type { FitRun } from "../app/fit";
import { Button } from "./Button";
import { CopyIcon, DownloadIcon } from "./icons";

export interface ExportPanelProps {
  run: FitRun;
  versions: Versions;
  /** Saves the plot as SVG; null while there is no plot to save. */
  onSvg: ((fileName: string) => void) | null;
}

export function ExportPanel({ run, versions, onSvg }: ExportPanelProps) {
  const [copied, setCopied] = useState("");
  const name = exportName(run);
  const r = rCall(run);
  const copy = async (text: string, what: string) => {
    const ok = await copyText(text);
    setCopied(ok ? `Copied the ${what} call.` : `Could not copy: select the ${what} code instead.`);
  };
  return (
    <div>
      <div className="mt-3 flex flex-col gap-1.5">
        <Button
          variant="primary"
          block
          icon={<DownloadIcon size={14} />}
          onClick={() =>
            saveText(estimatesCsv(run, versions, new Date()), `${name}.csv`, "text/csv")
          }
        >
          Estimates and settings (CSV)
        </Button>
        <div className="grid grid-cols-2 gap-1.5">
          <Button
            size="sm"
            icon={<DownloadIcon size={14} />}
            onClick={() => saveText(settingsJson(run), `${name}-settings.json`, "application/json")}
          >
            Settings (JSON)
          </Button>
          <Button
            size="sm"
            icon={<DownloadIcon size={14} />}
            disabled={!onSvg}
            onClick={() => onSvg?.(name)}
          >
            Plot (SVG)
          </Button>
        </div>
      </div>
      <hr className="my-4 border-0 border-t border-border" />
      <div className="flex items-center justify-between">
        <h3 className="text-base font-semibold">Run it in R</h3>
        <Button
          variant="ghost"
          size="sm"
          icon={<CopyIcon size={14} />}
          onClick={() => void copy(r, "R")}
          aria-label="Copy the R call"
        >
          Copy
        </Button>
      </div>
      <section
        // biome-ignore lint/a11y/noNoninteractiveTabindex: a region that scrolls takes the focus, to scroll by keyboard
        tabIndex={0}
        aria-label="The TropFishR call"
        className="mt-1.5 overflow-x-auto rounded-panel bg-surface-sunken px-3 py-2.5"
      >
        <pre className="m-0 font-mono text-xs leading-normal whitespace-pre">{r}</pre>
      </section>
      <p className="mt-2 mb-0 text-xs text-text-muted">
        Same data, settings and seed: the same estimates in TropFishR (commit{" "}
        <span className="font-mono">{versions.tropfishr.slice(0, 7)}</span>, GA {GA_VERSION}).
        Python:{" "}
        <button
          type="button"
          onClick={() => void copy(pythonCall(run), "Python")}
          aria-label="Copy the Python call"
          className="rounded-control text-accent underline underline-offset-2"
        >
          copy
        </button>
        .
      </p>
      <p className="m-0 text-xs text-text-muted" aria-live="polite">
        {copied}
      </p>
    </div>
  );
}
