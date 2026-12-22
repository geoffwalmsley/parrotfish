// Help (DESIGN.md, Components; #85): a panel over the right of the page, opened from the app
// bar on every screen. A modal <dialog>, so the browser keeps the focus inside, closes it on
// Escape and gives the focus back to the Help button; the page behind keeps its state. All of it
// is in the app: no request, and other sites are named as text, not linked. A modal dialog is on
// top whatever its z-index; it has one for axe, which does not know that and would leave the
// contrast of the text unchecked.

import { type ReactNode, useEffect, useRef } from "react";
import tropfishrCommit from "../../../reference/TROPFISHR_COMMIT?raw";
import { GENSA_SEED } from "../app/fit";
import { FormatExample, FormatRules } from "./FormatNotes";
import { CloseIcon } from "./icons";

function Name({ children }: { children: string }) {
  return <span className="font-mono">{children}</span>;
}

function Section({ title, children }: { title: string; children: ReactNode }) {
  return (
    <section className="border-t border-border px-5 py-4">
      <h3 className="m-0 mb-2 text-base font-[650]">{title}</h3>
      <div className="grid gap-2">{children}</div>
    </section>
  );
}

/** A step of the rail: its number, title and TropFishR function, as the rail heads it. */
function Step({
  n,
  title,
  r,
  children,
}: {
  n: number;
  title: string;
  r?: string;
  children: ReactNode;
}) {
  return (
    <div>
      <h4 className="m-0 flex items-baseline gap-2 text-sm font-semibold">
        <span>
          {n} {title}
        </span>
        {r ? <span className="font-mono text-xs font-normal text-text-muted">{r}</span> : null}
      </h4>
      <div className="mt-0.5 grid gap-1.5">{children}</div>
    </div>
  );
}

/** R's names and what each one is. */
function Terms({ items }: { items: [string, ReactNode][] }) {
  return (
    <dl className="m-0 grid grid-cols-[auto_minmax(0,1fr)] gap-x-3 gap-y-1">
      {items.map(([r, text]) => (
        <div key={r} className="contents">
          <dt className="font-mono font-semibold">{r}</dt>
          <dd className="m-0 text-text-muted">{text}</dd>
        </div>
      ))}
    </dl>
  );
}

function P({ children }: { children: ReactNode }) {
  return <p className="m-0 text-text-muted">{children}</p>;
}

export function HelpPanel({ onClose }: { onClose: () => void }) {
  const dialog = useRef<HTMLDialogElement>(null);
  // No cleanup: unmounting removes the dialog. Closing it there would tell the page it closed, and
  // React's strict mode (the dev server) would shut it as it opens.
  useEffect(() => dialog.current?.showModal(), []);
  return (
    // biome-ignore lint/a11y/useKeyWithClickEvents: the click is the backdrop's; Escape closes it from the keyboard.
    <dialog
      ref={dialog}
      aria-labelledby="help-title"
      onClose={onClose}
      onClick={(event) => {
        // Only the backdrop is the dialog itself: the panel's content fills the rest.
        if (event.target === event.currentTarget) event.currentTarget.close();
      }}
      className="z-10 m-0 ml-auto h-dvh max-h-none w-[520px] max-w-full border-0 border-l border-border bg-surface p-0 text-text shadow-overlay"
    >
      <div className="flex h-full flex-col">
        <div className="flex items-center justify-between py-2 pr-3 pl-5">
          <h2 id="help-title" className="m-0 text-md">
            Help
          </h2>
          <button
            type="button"
            onClick={() => dialog.current?.close()}
            aria-label="Close help"
            title="Close help (Escape)"
            className="inline-grid size-8 place-items-center rounded-control border border-transparent text-text-muted hover:bg-surface-sunken hover:text-text"
          >
            <CloseIcon />
          </button>
        </div>
        <section
          aria-label="Help text"
          // biome-ignore lint/a11y/noNoninteractiveTabindex: a region that scrolls takes the focus, to scroll by keyboard
          tabIndex={0}
          className="min-h-0 flex-1 overflow-y-auto overscroll-contain text-sm -outline-offset-2"
        >
          <div className="px-5 pb-4">
            <P>
              This page runs TropFishR's ELEFAN: it estimates how fish grow from length-frequency
              data. Settings and results keep TropFishR's names, so you can repeat a run in R.
            </P>
          </div>

          <Section title="The data file">
            <P>A CSV file (comma-separated, UTF-8), one row per length class:</P>
            <FormatExample />
            <FormatRules />
          </Section>

          <Section title="The steps">
            <Step n={1} title="Data">
              <P>The file in use. "Change data" goes back to the load page.</P>
            </Step>
            <Step n={2} title="Restructure" r="lfqRestructure">
              <P>
                Compares each count with the average of the length classes around it. A positive
                score is a peak, which may be a cohort; a negative score is a gap.
              </P>
              <Terms
                items={[
                  [
                    "MA",
                    "How many length classes to average over, an odd number. TropFishR's rule of thumb: about as many classes as the youngest cohort covers. It can change the result a lot, so try more than one.",
                  ],
                  [
                    "addl.sqrt",
                    "Takes one more square root. It helps when many counts are low (under 10).",
                  ],
                  ["ASP", "Available sum of peaks: the most that growth curves could score."],
                ]}
              />
            </Step>
            <Step n={3} title="Growth curves" r="lfqFitCurves">
              <P>
                Draws von Bertalanffy growth curves over the data and scores them. Enter your own,
                or see the fitted ones after a run.
              </P>
              <Terms
                items={[
                  ["Linf", "Asymptotic length: the mean length of very old fish."],
                  ["K", "Growth rate, per year: how fast fish approach Linf."],
                  [
                    "t_anchor",
                    "The time of year when the curves start at length 0, from 0 to 1. 0.25 is about 1 April.",
                  ],
                  ["C", "How seasonal growth is: 0 is not at all; at 1 it stops once a year."],
                  ["ts", "Summer point: the time of year when growth is fastest, from 0 to 1."],
                  [
                    "Rn",
                    "The score: higher is better, 1 is the most. Compare it only between runs with the same data, MA and addl.sqrt.",
                  ],
                ]}
              />
            </Step>
            <Step n={4} title="Fit" r="ELEFAN, ELEFAN_GA, ELEFAN_SA">
              <P>Searches for the growth parameters with the highest score. Three methods:</P>
              <Terms
                items={[
                  [
                    "ELEFAN",
                    "Scores every cell of a grid of Linf and K, and shows the whole surface. Nothing is random.",
                  ],
                  [
                    "ELEFAN_GA",
                    "A genetic algorithm. It searches Linf, K and t_anchor, and C and ts if you ask.",
                  ],
                  [
                    "ELEFAN_SA",
                    "Simulated annealing. It searches the same parameters, for a set time or number of steps.",
                  ],
                ]}
              />
              <P>
                Stop, or Escape, ends a run and keeps the best result so far. The estimates also
                give <Name>phiL</Name> (φ′), which compares growth between studies and species.
              </P>
            </Step>
          </Section>

          <Section title="Before you trust a fit">
            <ul className="m-0 list-disc space-y-1 pl-5 text-text-muted">
              <li>
                Run <Name>ELEFAN_GA</Name> or <Name>ELEFAN_SA</Name> again with other seeds. Keep
                the run with the highest <Name>Rn</Name>.
              </li>
              <li>
                Look at <Name>ELEFAN</Name>'s score surface. Often many pairs of <Name>Linf</Name>{" "}
                and <Name>K</Name> score almost the same.
              </li>
              <li>
                Check the bounds. The default upper bound of <Name>K</Name> (1) is too low for
                fast-growing species.
              </li>
              <li>
                The highest score is not always the true growth. With few fish, few samples or slow
                growth it can be far off: compare it with what is known about the species.
              </li>
            </ul>
          </Section>

          <Section title="How the results match R">
            <P>
              The calculations are TropFishR's, rewritten in Rust and tested against TropFishR's own
              output (version <Name>{tropfishrCommit.trim().slice(0, 7)}</Name> from GitHub). In
              these tests, the restructured scores, the curves' scores and the estimates of all
              three methods are the same as R's to the last digit.
            </P>
            <P>
              "Run it in R", beside the results, gives the TropFishR call that repeats a run. An
              older TropFishR, such as the one on CRAN, may give other results. R also gives other
              estimates for:
            </P>
            <ul className="m-0 list-disc space-y-1 pl-5 text-text-muted">
              <li>
                an <Name>ELEFAN_SA</Name> run that its time limit ended: how far it gets depends on
                the computer. Clear <Name>SA_time</Name> and set <Name>maxit</Name> to repeat a run;
              </li>
              <li>
                an <Name>ELEFAN_SA</Name> run with a seed other than {GENSA_SEED}, the only one R's
                GenSA uses;
              </li>
              <li>
                an <Name>ELEFAN</Name> run you stopped: R always scores the whole grid.
              </li>
            </ul>
          </Section>

          <Section title="TropFishR's documentation">
            <P>To read more, outside this app:</P>
            <Terms
              items={[
                ["In R", <Name key="r">?ELEFAN_GA, browseVignettes("TropFishR")</Name>],
                [
                  "Online",
                  <span key="web" className="font-mono break-all">
                    github.com/tokami/TropFishR
                  </span>,
                ],
              ]}
            />
            <P>
              If you publish results, cite TropFishR: Mildenberger, Taylor and Wolff (2017),
              "TropFishR: an R package for fisheries analysis with length-frequency data",{" "}
              <i>Methods in Ecology and Evolution</i> 8(11), 1520–1527.
            </P>
          </Section>
        </section>
      </div>
    </dialog>
  );
}
