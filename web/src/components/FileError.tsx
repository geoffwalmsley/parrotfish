// FileError (DESIGN.md, Components; board docs/design/load.html, "File can't be read"): a file
// that can't be read, with the core's message verbatim, the app's help, and the file's lines
// around the error with the cell marked; or a warning about the data with an action
// (`FileWarning`: an empty sample, "Leave out <date>").

import type { ReactNode } from "react";
import { excerpt, helpFor, type ReadFailure } from "../data/fileError";
import { ErrorIcon, WarnIcon } from "./icons";

export interface FileErrorProps {
  failure: ReadFailure;
  /** The actions: "Choose another file", "Show the format". */
  children?: ReactNode;
}

export function FileError({ failure, children }: FileErrorProps) {
  const help = helpFor(failure);
  const lines = excerpt(failure);
  return (
    <section
      role="alert"
      aria-labelledby="file-error-title"
      className="rounded-panel border border-l-4 border-danger bg-danger-soft px-4 py-3.5"
    >
      <h2
        id="file-error-title"
        tabIndex={-1}
        className="m-0 mb-1 flex items-center gap-2 text-md focus:outline-none"
      >
        <ErrorIcon className="flex-none text-danger" />
        This file can't be read
      </h2>
      <p className="my-1.5 font-mono text-sm">{failure.message}</p>
      {help ? <p className="m-0 mt-1.5 text-base">{help}</p> : null}
      {lines.length > 0 ? (
        <figure className="m-0 mt-3 overflow-x-auto rounded-control border border-border bg-surface font-mono text-[12.5px]">
          <figcaption className="sr-only">
            The file, lines {lines[0]?.number} to {lines[lines.length - 1]?.number}
          </figcaption>
          {lines.map((line) => (
            <div
              key={line.number}
              className={`grid min-w-max grid-cols-[48px_1fr] leading-6 ${line.hit ? "bg-danger-soft" : ""}`}
            >
              <span className="border-r border-border bg-surface-sunken pr-2.5 text-right text-text-muted">
                {line.number}
              </span>
              <span className="whitespace-pre pl-2.5 pr-2.5">
                {line.mark ? (
                  <>
                    {line.text.slice(0, line.mark[0])}
                    <mark className="bg-transparent font-bold text-danger underline decoration-wavy underline-offset-[3px]">
                      {line.text.slice(line.mark[0], line.mark[1])}
                    </mark>
                    {line.text.slice(line.mark[1])}
                  </>
                ) : (
                  line.text
                )}
              </span>
            </div>
          ))}
        </figure>
      ) : null}
      {children ? <div className="mt-3.5 flex flex-wrap gap-2">{children}</div> : null}
    </section>
  );
}

export interface FileWarningProps {
  title: ReactNode;
  children: ReactNode;
  /** The way on: "Leave out <date>", "Choose another file". */
  actions: ReactNode;
}

/** A problem that would stop a later step, with a way on (DESIGN.md, Behaviour, "Errors"). */
export function FileWarning({ title, children, actions }: FileWarningProps) {
  return (
    <section className="rounded-panel border border-l-4 border-warning bg-warning-soft px-4 py-3">
      <h2 className="m-0 mb-1 flex items-center gap-2 text-[15px] font-[650]">
        <WarnIcon className="flex-none text-warning" />
        <span>{title}</span>
      </h2>
      <div className="m-0 mt-1 text-base">{children}</div>
      <div className="mt-2.5 flex flex-wrap gap-2">{actions}</div>
    </section>
  );
}
