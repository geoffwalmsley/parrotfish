// ExportPanel (DESIGN.md, Components; board docs/design/results.html): a run's exports and code.
// "Estimates and settings (CSV)" (the primary action), "Settings (JSON)" and "Plot (SVG)"; then
// "Run it in R", the TropFishR call that gives the same estimates, with Copy, and the Python call
// to copy (DESIGN.md, decision 5). For an `ELEFAN_SA` run R repeats only GenSA's seed and a run
// its time limit did not end; for `ELEFAN` (#108) R scores every cell, so not a stopped run; the
// line under the call says so. `ELEFAN` adds "Score surface (CSV)" (board docs/design/surface.html).

import { useState } from "react";
import { copyText, saveText } from "../app/download";
import {
  estimatesCsv,
  exportName,
  GA_VERSION,
  pythonCall,
  rCall,
  repeatNote,
  settingsJson,
  surfaceCsv,
  type Versions,
} from "../app/exports";
import { type FitRun, GENSA_SEED, GENSA_VERSION } from "../app/fit";
import { grouped } from "../app/format";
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
  const note = repeatNote(run);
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
        {run.method === "ELEFAN" ? (
          <Button
            size="sm"
            block
            icon={<DownloadIcon size={14} />}
            onClick={() => saveText(surfaceCsv(run.fit), `${name}-score_mat.csv`, "text/csv")}
          >
            Score surface (CSV)
          </Button>
        ) : null}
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
        {note === "cells" && run.method === "ELEFAN" ? (
          <>
            This run stopped after {grouped(run.stoppedAt ?? 0)} of {grouped(run.nCells)} cells: R
            scores every cell, so it gives the whole grid's estimates. Python stops where the app
            did.
          </>
        ) : note === "seed" && run.method !== "ELEFAN" ? (
          <>
            TropFishR's GenSA always uses seed <span className="font-mono">{GENSA_SEED}</span>, so R
            gives other estimates for seed <span className="font-mono">{run.options.seed}</span>.
            Python gives these.
          </>
        ) : note === "time" ? (
          <>
            The time limit (<span className="font-mono">SA_time</span>) ended this run: another
            computer, or R, stops at another step. Set <span className="font-mono">maxit</span> to
            repeat a run.
          </>
        ) : run.method === "ELEFAN" ? (
          <>
            Same data and settings: the same estimates in TropFishR (commit{" "}
            <span className="font-mono">{versions.tropfishr.slice(0, 7)}</span>).
          </>
        ) : (
          <>
            Same data, settings and seed: the same estimates in TropFishR (commit{" "}
            <span className="font-mono">{versions.tropfishr.slice(0, 7)}</span>,{" "}
            {run.method === "ELEFAN_SA" ? `GenSA ${GENSA_VERSION}` : `GA ${GA_VERSION}`}).
          </>
        )}{" "}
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
