// The load page (DESIGN.md, "The flow and the screens"; board docs/design/load.html), in three
// states: nothing loaded (the drop zone, the format, the examples, the privacy note); a file read,
// to check (the summary and checks, the counts, the file as a table, "Continue to analysis"); and
// a file that can't be read (the core's message, help, the file's lines). Files are read by the
// WebAssembly package (src/data/read.ts) and stay in this tab.

import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import tropfishrCommit from "../../../reference/TROPFISHR_COMMIT?raw";
import { fileStem, plain } from "../app/format";
import { hrefOf, navigate } from "../app/routes";
import { type LoadedData, useAppStore } from "../app/store";
import {
  AppBar,
  Button,
  ChevronDownIcon,
  DataCheck,
  DataTable,
  DropZone,
  FileError,
  FileWarning,
  LfqPlot,
  LockIcon,
  useFileDrop,
} from "../components";
import { checkData } from "../data/check";
import { EXAMPLES, type Example } from "../data/examples";
import type { ReadFailure } from "../data/fileError";
import { type ReadResult, readExample, readFile } from "../data/read";
import { useYearDecimals } from "../hooks/useYearDecimals";
import { loadParrotfish } from "../wasm/parrotfish";

/** The page's view: the start (drop zone and examples) or the check of the data in use. */
type View = "start" | "check";

/** The repository, for the footer's links. */
const REPOSITORY = "https://github.com/geoffwalmsley/parrotfish";

export function LoadPage() {
  const data = useAppStore((s) => s.data);
  const setData = useAppStore((s) => s.setData);
  const [view, setView] = useState<View>(data ? "check" : "start");
  const [failure, setFailure] = useState<ReadFailure | null>(null);
  const [reading, setReading] = useState<string | null>(null);
  const [justRead, setJustRead] = useState(false);
  const [formatOpen, setFormatOpen] = useState(false);
  const [focus, setFocus] = useState<"check" | "error" | "format" | null>(null);
  const picker = useRef<HTMLInputElement>(null);

  const accept = useCallback(
    async (name: string, read: () => Promise<ReadResult>) => {
      setReading(name);
      let result: ReadResult;
      try {
        result = await read();
      } catch (error) {
        const message = error instanceof Error ? error.message : String(error);
        result = { failure: { fileName: name, kind: null, message, line: null, text: "" } };
      }
      setReading(null);
      if ("data" in result) {
        setData(result.data);
        setFailure(null);
        setView("check");
        setJustRead(true);
        setFocus("check");
      } else {
        setFailure(result.failure);
        setFocus("error");
      }
    },
    [setData],
  );

  const unit = data?.unit;
  const onFile = useCallback(
    (file: File) => void accept(file.name, () => readFile(file, unit)),
    [accept, unit],
  );
  const onExample = (example: Example) =>
    void accept(example.name, () => readExample(example.name, example.csv, unit));
  const choose = () => picker.current?.click();
  const { dragging, handlers } = useFileDrop(onFile);

  // Move the focus to what changed: the check's heading, the error, or the format.
  useEffect(() => {
    if (!focus) return;
    const id = { check: "check-title", error: "file-error-title", format: "format-title" }[focus];
    const element = document.getElementById(id);
    element?.focus();
    element?.scrollIntoView?.({ block: "nearest" });
    setFocus(null);
  }, [focus]);

  const showStart = () => {
    setFailure(null);
    setView("start");
  };

  const file = failure
    ? { name: failure.fileName, note: "could not be read" }
    : view === "check" && data
      ? {
          name: data.fileName,
          note: data.example ? "example data" : justRead ? "read just now" : "in use",
        }
      : null;

  return (
    <div {...handlers} className="flex min-h-screen flex-col">
      <AppBar homeHref={hrefOf("load")} file={file} onHome={showStart} />
      <input
        ref={picker}
        type="file"
        accept=".csv,text/csv,text/plain"
        className="hidden"
        tabIndex={-1}
        aria-hidden="true"
        onChange={(event) => {
          const chosen = event.target.files?.[0];
          event.target.value = ""; // the same file can be chosen again
          if (chosen) onFile(chosen);
        }}
      />
      {failure ? (
        <main className="mx-auto w-full max-w-[1120px] flex-1 px-6 pt-7 pb-8">
          <h1 className="sr-only">Load length-frequency data</h1>
          <FileError failure={failure}>
            <Button variant="primary" onClick={choose} disabled={reading !== null}>
              Choose another file
            </Button>
            <Button
              onClick={() => {
                showStart();
                setFormatOpen(true);
                setFocus("format");
              }}
            >
              Show the format
            </Button>
          </FileError>
        </main>
      ) : view === "check" && data ? (
        <CheckView data={data} reading={reading} dragging={dragging} onChoose={choose} />
      ) : (
        <StartView
          reading={reading}
          dragging={dragging}
          onChoose={choose}
          onExample={onExample}
          formatOpen={formatOpen}
          onToggleFormat={() => setFormatOpen((open) => !open)}
        />
      )}
      {view === "start" && !failure ? <Footer /> : null}
    </div>
  );
}

interface StartViewProps {
  reading: string | null;
  dragging: boolean;
  onChoose: () => void;
  onExample: (example: Example) => void;
  formatOpen: boolean;
  onToggleFormat: () => void;
}

/** Nothing loaded: the drop zone, the format, the examples and the privacy note. */
function StartView({
  reading,
  dragging,
  onChoose,
  onExample,
  formatOpen,
  onToggleFormat,
}: StartViewProps) {
  return (
    <main className="mx-auto w-full max-w-[1120px] flex-1 px-6 pt-10 pb-8">
      <h1 className="text-2xl" style={{ letterSpacing: "-0.01em" }}>
        Length-frequency analysis, in your browser
      </h1>
      <p className="mt-1.5 max-w-[44rem] text-md font-normal text-text-muted">
        TropFishR's ELEFAN, ported to Rust and run in this tab. Load length-frequency data to start.
      </p>
      <div className="mt-6 grid gap-6 md:grid-cols-[minmax(0,1.25fr)_minmax(0,1fr)]">
        <div>
          <DropZone
            state={reading ? "reading" : dragging ? "dragging" : "idle"}
            readingName={reading ?? undefined}
            onChoose={onChoose}
          />
          <div className="mt-4">
            <h2 id="format-title" tabIndex={-1} className="group-label m-0 mb-2 focus:outline-none">
              The format
            </h2>
            <pre className="m-0 overflow-x-auto rounded-control border border-border bg-surface-sunken px-2.5 py-2 font-mono text-[12.5px] leading-normal text-text">
              {"length,2024-01-15,2024-02-15\n10.5,0,3\n11.5,2,NA"}
            </pre>
            <p className="m-0 mt-1.5 text-xs text-text-muted">
              Mid-lengths in the first column, increasing. Dates as{" "}
              <span className="font-mono">YYYY-MM-DD</span>. Empty cells,{" "}
              <span className="font-mono">NA</span> and <span className="font-mono">NaN</span> are
              missing. Comma-separated, UTF-8.{" "}
              <button
                type="button"
                aria-expanded={formatOpen}
                aria-controls="format-more"
                onClick={onToggleFormat}
                className="min-h-6 rounded-control text-accent underline underline-offset-2 hover:text-accent-hover"
              >
                {formatOpen ? "Less about the format" : "More about the format"}
              </button>
            </p>
            {formatOpen ? <FormatMore /> : null}
          </div>
        </div>
        <div>
          <h2 className="group-label m-0 mb-2">Or try an example</h2>
          <ul className="m-0 grid list-none gap-2 p-0">
            {EXAMPLES.map((example) => (
              <li
                key={example.name}
                className="grid grid-cols-[1fr_auto] items-center gap-x-3 gap-y-0.5 rounded-panel border border-border bg-surface px-3 py-2.5"
              >
                <span className="font-mono font-semibold">{example.name}</span>
                <span className="col-start-1 text-xs text-text-muted">
                  {example.description}
                  {example.italic ? (
                    <>
                      {" "}
                      <i>{example.italic}</i>
                    </>
                  ) : null}
                  {example.source ? ` ${example.source}` : ""}
                  <br />
                  {example.nLengths} length classes · {example.nSamples} samples · {example.years}
                </span>
                <Button
                  size="sm"
                  className="col-start-2 row-span-2 row-start-1"
                  aria-label={`Open ${example.name}`}
                  disabled={reading !== null}
                  onClick={() => onExample(example)}
                >
                  Open
                </Button>
              </li>
            ))}
          </ul>
          <p className="m-0 mt-1.5 text-xs text-text-muted">TropFishR's data sets, GPL-3.</p>
        </div>
      </div>
      <div className="mt-6 flex items-start gap-3 rounded-panel bg-surface-sunken px-3.5 py-3 text-sm">
        <LockIcon size={18} className="mt-px flex-none text-success" />
        <p className="m-0">
          <b>Your data stays on this computer.</b> The file is read by this page and never sent
          anywhere: there is no server. Closing the tab discards it.
        </p>
      </div>
    </main>
  );
}

/** "More about the format": the wide layout in full. */
function FormatMore() {
  return (
    <ul id="format-more" className="m-0 mt-2 list-disc space-y-1 pl-5 text-xs text-text-muted">
      <li>
        The first line is the header: a label for the length column (any text, such as{" "}
        <span className="font-mono">length</span>), then one sampling date per column, as{" "}
        <span className="font-mono">YYYY-MM-DD</span>. The dates need not be in order.
      </li>
      <li>
        Each further line is one length class: its mid-length, then one count per date. The
        mid-lengths increase down the file.
      </li>
      <li>
        A missing count is an empty cell, <span className="font-mono">NA</span> or{" "}
        <span className="font-mono">NaN</span>; <span className="font-mono">lfqRestructure</span>{" "}
        reads it as 0.
      </li>
      <li>Use a point for decimals (12.5) and no thousands separator.</li>
      <li>
        This is TropFishR's <span className="font-mono">lfq</span> data:{" "}
        <span className="font-mono">midLengths</span> down the side,{" "}
        <span className="font-mono">dates</span> across the top and{" "}
        <span className="font-mono">catch</span> in the cells. A file of single measurements, one
        fish per row, can't be read yet.
      </li>
    </ul>
  );
}

interface CheckViewProps {
  data: LoadedData;
  reading: string | null;
  dragging: boolean;
  onChoose: () => void;
}

/** A file read: its summary and checks, the counts, the table, and the way on. */
function CheckView({ data, reading, dragging, onChoose }: CheckViewProps) {
  const setLeftOut = useAppStore((s) => s.setLeftOut);
  const check = useMemo(() => checkData(data.lfq), [data.lfq]);
  const fileCheck = useMemo(() => checkData(data.file), [data.file]);
  const emptyInUse = fileCheck.emptySamples.filter((e) => !data.leftOut.includes(e.index));
  const leftOut = data.leftOut.map((index) => ({ index, date: data.file.dates[index] as string }));
  const noSamples = data.lfq.dates.length === 0;
  const blocked = emptyInUse.length > 0 || noSamples;

  return (
    <main
      className={`flex-1 px-6 pt-5 pb-7 ${dragging ? "outline-2 -outline-offset-8 outline-dashed outline-accent" : ""}`}
    >
      <div className="flex flex-wrap items-start gap-4">
        <div className="min-w-0 flex-1 basis-[36rem]">
          <h1
            id="check-title"
            tabIndex={-1}
            className="text-2xl focus:outline-none"
            style={{ letterSpacing: "-0.01em" }}
          >
            Check the data
          </h1>
          <DataCheck
            fileName={data.fileName}
            check={{ ...check, emptySamples: emptyInUse }}
            leftOut={leftOut}
            onPutBack={(index) => setLeftOut(index, false)}
          />
        </div>
        <div className="flex flex-col items-end gap-1.5">
          <div className="flex flex-wrap items-center justify-end gap-2">
            <UnitField />
            <Button size="lg" onClick={onChoose} disabled={reading !== null}>
              Choose another file
            </Button>
            <Button
              variant="primary"
              size="lg"
              disabled={blocked}
              aria-describedby={blocked ? "continue-note" : undefined}
              onClick={() => navigate("workspace")}
            >
              Continue to analysis
            </Button>
          </div>
          {blocked ? (
            <p id="continue-note" className="m-0 max-w-[30rem] text-right text-sm text-text-muted">
              {noSamples
                ? "No sample is left in use."
                : "Leave out the empty samples first: ELEFAN stops on them."}
            </p>
          ) : null}
        </div>
      </div>
      {reading ? (
        <p className="m-0 mt-3 text-sm text-text-muted" aria-live="polite">
          Reading {reading}…
        </p>
      ) : null}
      {emptyInUse.length > 0 ? (
        <div className="mt-4 grid gap-3">
          {emptyInUse.map(({ index, date }) => (
            <FileWarning
              key={index}
              title={
                <>
                  Sample {index + 1} (<span className="font-mono">{date}</span>) has no fish
                </>
              }
              actions={
                <>
                  <Button variant="primary" onClick={() => setLeftOut(index, true)}>
                    Leave out {date}
                  </Button>
                  <Button onClick={onChoose}>Choose another file</Button>
                </>
              }
            >
              ELEFAN stops on an empty sample (<span className="font-mono">lfqRestructure</span>).
              Leave it out to go on; the file is not changed.
            </FileWarning>
          ))}
        </div>
      ) : null}
      <div className="mt-4 grid gap-5 lg:grid-cols-[minmax(0,1fr)_520px]">
        {noSamples ? (
          <p className="m-0 rounded-panel border border-border bg-surface p-4 text-text-muted">
            No sample is left in use: put one back to see the counts.
          </p>
        ) : (
          <CountsCheck data={data} />
        )}
        <DataTable lfq={data.file} leftOut={data.leftOut} height={560} />
      </div>
    </main>
  );
}

/** The plot's height, the same as the table's beside it. */
const CHECK_HEIGHT = 560;

/**
 * The check's counts (`load.html`, "File read: check"): `plot.lfq(lfq, Fname = "catch")`'s bars
 * without the shading, drawn by `LfqPlot` (`variant="check"`) at the package's decimal years.
 */
function CountsCheck({ data }: { data: LoadedData }) {
  const { lfq, fileName, unit } = data;
  const years = useYearDecimals(lfq);
  const [rows, cols] = lfq.catch.shape;
  const dates = [...lfq.dates].sort();
  const label =
    `Counts of ${fileName} by sample, as TropFishR's plot.lfq draws them with Fname = "catch": ` +
    `${rows} length classes from ${plain(lfq.midLengths[0] as number)} to ` +
    `${plain(lfq.midLengths[rows - 1] as number)} ${unit}, ${cols} samples from ` +
    `${dates[0]} to ${dates[dates.length - 1]}. Each bar is the count of a length class, to the ` +
    "left of its sample's date. The table beside it holds the same counts.";
  if (!years) {
    return (
      <div
        role="img"
        aria-label={label}
        className="min-w-0 rounded-panel border border-border bg-surface"
        style={{ height: CHECK_HEIGHT }}
      />
    );
  }
  return (
    <LfqPlot
      variant="check"
      midLengths={lfq.midLengths}
      dates={lfq.dates}
      yearDecimals={years}
      counts={lfq.catch}
      scores={null}
      lines={NO_LINES}
      curvesLabel={null}
      unit={unit}
      dataName={fileStem(fileName)}
      label={label}
      show="counts"
      style="bars"
      shading={false}
      table={false}
    />
  );
}

const NO_LINES: readonly never[] = [];

const UNITS = ["cm", "mm"];

/** "Lengths in": the unit, a label only (DESIGN.md, decision 8): cm, mm or another word. */
function UnitField() {
  const unit = useAppStore((s) => s.data?.unit ?? "cm");
  const setUnit = useAppStore((s) => s.setUnit);
  const [other, setOther] = useState(!UNITS.includes(unit));
  const [text, setText] = useState(UNITS.includes(unit) ? "" : unit);
  return (
    <div className="mr-2 flex items-center gap-2">
      <label htmlFor="unit" className="text-sm">
        Lengths in
      </label>
      <span className="relative inline-flex">
        <select
          id="unit"
          value={other ? "other" : unit}
          onChange={(event) => {
            const value = event.target.value;
            if (value === "other") {
              setOther(true);
              if (text.trim()) setUnit(text.trim());
            } else {
              setOther(false);
              setUnit(value);
            }
          }}
          className="h-8 appearance-none rounded-control border border-border-strong bg-surface pr-7 pl-2.5 text-base text-text"
        >
          {UNITS.map((u) => (
            <option key={u} value={u}>
              {u}
            </option>
          ))}
          <option value="other">other…</option>
        </select>
        <ChevronDownIcon
          size={12}
          className="pointer-events-none absolute top-1/2 right-2.5 -translate-y-1/2 text-text-muted"
        />
      </span>
      {other ? (
        <input
          aria-label="Length unit"
          value={text}
          placeholder="unit"
          size={6}
          onChange={(event) => {
            setText(event.target.value);
            if (event.target.value.trim()) setUnit(event.target.value.trim());
          }}
          className="h-8 rounded-control border border-border-strong bg-surface px-2.5 text-base text-text"
        />
      ) : null}
    </div>
  );
}

/** The footer of the start: the version, the TropFishR commit, and the source. */
function Footer() {
  const [version, setVersion] = useState<string | null>(null);
  useEffect(() => {
    let live = true;
    loadParrotfish()
      .then((pf) => live && setVersion(pf.version()))
      .catch(() => {});
    return () => {
      live = false;
    };
  }, []);
  return (
    <footer className="flex flex-wrap justify-center gap-x-4 gap-y-1 border-t border-border p-4 text-xs text-text-muted">
      <span>parrotfish{version ? ` ${version}` : ""}</span>
      <span>
        TropFishR <span className="font-mono">{tropfishrCommit.trim().slice(0, 7)}</span>
      </span>
      <a className="text-text-muted no-underline hover:underline" href={REPOSITORY}>
        Source and licence (GPL-3)
      </a>
      <a
        className="text-text-muted no-underline hover:underline"
        href={`${REPOSITORY}/blob/main/TECHNICAL.md`}
      >
        How it matches R
      </a>
    </footer>
  );
}
