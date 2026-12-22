// Home (DESIGN.md, "The flow and the screens"; #180): what parrotfish does, shown with pictures of
// the app, and the quickest way in: TropFishR's example data sets as demos, each opened in the
// workspace with one click. Its sections follow the users' five questions (DESIGN.md, "Who it is
// for"). The demos are read by the WebAssembly package as the load page's examples are
// (src/data/read.ts); the pictures are the app itself (./landingShots.ts). Nothing is requested
// from another site.

import { type ReactNode, useState } from "react";
import { hrefOf, navigate } from "../app/routes";
import { useAppStore } from "../app/store";
import { AppBar, Button, Footer, PrivacyNote, REPOSITORY, TROPFISHR_COMMIT } from "../components";
import { EXAMPLES, type Example } from "../data/examples";
import { readExample } from "../data/read";
import { useTheme } from "../theme/theme";
import { SHOTS, type ShotName } from "./landingShots";

/** The demo the page leads with: `?ELEFAN_GA`'s example data. */
const FIRST_DEMO = "synLFQ4";

/**
 * What to try with each demo, in the app's own words (the rail's sections and buttons). The facts
 * are the pinned TropFishR's: `R/synLFQ4.R` and `R/synLFQ7.R` (the parameters the data were made
 * with), `R/ELEFAN_GA.R`'s example (`MA = 11`, `seasonalised`) and `R/alba.R`.
 */
const DEMOS: Record<string, { about: ReactNode; steps: ReactNode[] }> = {
  alba: {
    about: (
      <>
        A small, real data set: the clam <i>Abra alba</i> (Brey et al. 1988). A good first look at
        the score surface.
      </>
    ),
    steps: [
      <>
        In <b>4 Fit</b>, choose the method <Name>ELEFAN</Name> and run it.
      </>,
      <>
        Read the score surface: <Name>Rn</Name> for each pair of <Name>Linf</Name> and{" "}
        <Name>K</Name>.
      </>,
      <>Click a cell to draw its growth curves on the data.</>,
    ],
  },
  synLFQ4: {
    about: (
      <>
        Synthetic data with seasonal growth, made with <Name>Linf</Name> 80 and <Name>K</Name> 0.5.
        You know the answer, so you can see how close a fit gets.
      </>
    ),
    steps: [
      <>
        In <b>2 Restructure</b>, set <Name>MA</Name> to 11 and watch the plot follow.
      </>,
      <>
        In <b>4 Fit</b>, tick <Name>seasonalised</Name> and run <Name>ELEFAN_GA</Name>.
      </>,
      <>
        Compare the estimates of <Name>Linf</Name> and <Name>K</Name> with 80 and 0.5.
      </>,
    ],
  },
  synLFQ7: {
    about: (
      <>
        Synthetic data from one year of sampling, made with <Name>Linf</Name> 123 and <Name>K</Name>{" "}
        0.2. Few samples: a harder fit.
      </>
    ),
    steps: [
      <>
        In <b>4 Fit</b>, run <Name>ELEFAN_GA</Name>.
      </>,
      <>Clear the seed and run it again.</>,
      <>Compare the two runs in the list: do they agree?</>,
    ],
  },
};

/** The demos in the page's order: the first demo, then the rest as the load page lists them. */
const ORDERED = [...EXAMPLES].sort(
  (a, b) => Number(b.name === FIRST_DEMO) - Number(a.name === FIRST_DEMO),
);

function Name({ children }: { children: string }) {
  return <span className="font-mono">{children}</span>;
}

/** A picture of the app, in the theme in use: only that theme's file is requested. */
function Screenshot({ name, alt, eager }: { name: ShotName; alt: string; eager?: boolean }) {
  const { theme } = useTheme();
  const shot = SHOTS[name];
  return (
    <img
      src={shot[theme]}
      width={shot.width}
      height={shot.height}
      alt={alt}
      loading={eager ? "eager" : "lazy"}
      decoding="async"
      data-shot={name}
      style={{ maxWidth: shot.width }}
      className="block h-auto w-full rounded-panel border border-border bg-surface"
    />
  );
}

/** One thing the app does: its number in the flow, what it is, and a picture of it. */
function Feature({
  n,
  title,
  shot,
  alt,
  children,
}: {
  n: number;
  title: string;
  shot: ShotName;
  alt: string;
  children: ReactNode;
}) {
  return (
    <li className="grid items-start gap-x-10 gap-y-4 border-t border-border py-8 lg:grid-cols-[minmax(0,4fr)_minmax(0,8fr)]">
      <div>
        <h3 className="m-0 flex items-baseline gap-2.5 text-lg">
          <span
            aria-hidden="true"
            className="inline-grid size-6 flex-none place-items-center self-center rounded-full bg-accent-soft text-xs font-semibold text-accent"
          >
            {n}
          </span>
          {title}
        </h3>
        <div className="mt-2 grid gap-2 text-base text-text-muted">{children}</div>
      </div>
      <div className="flex justify-center lg:justify-start">
        <Screenshot name={shot} alt={alt} />
      </div>
    </li>
  );
}

export interface LandingPageProps {
  /** Called when "Load your own data" is followed: the load page opens on its drop zone. */
  onLoadOwn?: () => void;
}

export function LandingPage({ onLoadOwn }: LandingPageProps) {
  const setData = useAppStore((s) => s.setData);
  const [opening, setOpening] = useState<string | null>(null);
  const [failed, setFailed] = useState<string | null>(null);

  /** Reads a demo as the load page reads its example, and opens the workspace on it. */
  const open = async (example: Example) => {
    setOpening(example.name);
    setFailed(null);
    let message: string;
    try {
      const result = await readExample(example.name, example.csv);
      if ("data" in result) {
        setData(result.data);
        navigate("workspace");
        return;
      }
      message = result.failure.message;
    } catch (error) {
      message = error instanceof Error ? error.message : String(error);
    }
    setOpening(null);
    setFailed(`${example.name} could not be opened: ${message}`);
  };

  const first = ORDERED[0] as Example;
  const loadOwn = (
    <a
      href={hrefOf("load")}
      onClick={onLoadOwn}
      className="inline-flex h-10 items-center justify-center whitespace-nowrap rounded-control border border-border-strong bg-surface px-[18px] text-[15px] font-medium text-text no-underline hover:bg-surface-sunken"
    >
      Load your own data
    </a>
  );

  return (
    <div className="flex min-h-screen flex-col">
      <AppBar homeHref={hrefOf("home")} />
      <main className="mx-auto w-full max-w-[1120px] flex-1 px-6 pt-12 pb-10">
        <h1 className="max-w-[46rem] text-3xl" style={{ letterSpacing: "-0.02em" }}>
          Estimate fish growth from length-frequency data, in your browser
        </h1>
        <p className="mt-3 max-w-[44rem] text-md font-normal text-text-muted">
          parrotfish runs TropFishR's ELEFAN in this tab and gives the same results as R. There is
          nothing to install, and your data is not uploaded. Start with a demo: it opens in one
          click.
        </p>
        <div className="mt-6 flex flex-wrap items-center gap-3">
          <Button
            variant="primary"
            size="lg"
            disabled={opening !== null}
            onClick={() => void open(first)}
          >
            Open the {first.name} demo
          </Button>
          {loadOwn}
        </div>
        <p className="m-0 mt-2 min-h-5 text-sm text-text-muted" aria-live="polite">
          {opening ? `Opening ${opening}…` : ""}
        </p>
        {failed ? (
          <p role="alert" className="m-0 mt-1 text-sm text-danger">
            {failed}
          </p>
        ) : null}

        <div className="mt-6">
          <Screenshot
            name="workspace"
            eager
            alt={
              "The parrotfish workspace with the synLFQ4 demo. On the left, the settings: MA 11, " +
              "the growth curves and the ELEFAN_GA fit. In the middle, the restructured data of " +
              "25 samples with the fitted growth curves drawn through the peaks. On the right, " +
              "the estimates: Linf 75.54 cm, K 0.589 per year, Rn 0.417, with the exports and " +
              "the TropFishR call that repeats the run."
            }
          />
        </div>

        <section aria-labelledby="demos-title" className="mt-12">
          <h2 id="demos-title" className="m-0 text-xl">
            Start with a demo
          </h2>
          <p className="m-0 mt-1.5 max-w-[44rem] text-base text-text-muted">
            Three of TropFishR's example data sets are part of this page. A demo opens in the
            workspace, with TropFishR's default settings. Here is what to try with each.
          </p>
          <ul className="m-0 mt-5 grid list-none gap-4 p-0 md:grid-cols-3">
            {ORDERED.map((example) => {
              const demo = DEMOS[example.name];
              return (
                <li
                  key={example.name}
                  className="flex flex-col rounded-panel border border-border bg-surface p-4"
                >
                  <h3 className="m-0 font-mono text-md">{example.name}</h3>
                  <p className="m-0 mt-0.5 text-xs text-text-muted">
                    {example.nLengths} length classes · {example.nSamples} samples · {example.years}
                  </p>
                  {demo ? (
                    <>
                      <p className="m-0 mt-2.5 text-sm">{demo.about}</p>
                      <p className="group-label m-0 mt-3">Try</p>
                      <ol className="m-0 mt-1 mb-4 grid list-decimal gap-1 pl-5 text-sm text-text-muted">
                        {demo.steps.map((step, i) => (
                          // biome-ignore lint/suspicious/noArrayIndexKey: a fixed list
                          <li key={i}>{step}</li>
                        ))}
                      </ol>
                    </>
                  ) : (
                    <p className="m-0 mt-2.5 mb-4 text-sm">{example.description}</p>
                  )}
                  <Button
                    block
                    className="mt-auto"
                    disabled={opening !== null}
                    onClick={() => void open(example)}
                  >
                    Open {example.name}
                  </Button>
                </li>
              );
            })}
          </ul>
          <p className="m-0 mt-2 text-xs text-text-muted">TropFishR's data sets, GPL-3.</p>
        </section>

        <section aria-labelledby="features-title" className="mt-14">
          <h2 id="features-title" className="m-0 text-xl">
            What you can do
          </h2>
          <p className="m-0 mt-1.5 mb-6 max-w-[44rem] text-base text-text-muted">
            The work goes in five steps, and the plot of your data stays in view through all of
            them. Settings and results keep TropFishR's names, so the app, R and the papers read the
            same.
          </p>
          <ol className="m-0 list-none border-b border-border p-0">
            <Feature
              n={1}
              title="Check that your file was read right"
              shot="check"
              alt={
                "The check of a file: its length classes, samples, dates and number of fish, " +
                "five checks passed, and the counts of each sample drawn against length, with " +
                "Continue to analysis."
              }
            >
              <p className="m-0">
                Drop a CSV file on the page: a row per length class, a column per sampling date.
              </p>
              <p className="m-0">
                parrotfish shows the classes, the samples and the counts as it read them. It marks
                what is worth a look: uneven steps, dates out of order, missing counts, empty
                samples.
              </p>
            </Feature>
            <Feature
              n={2}
              title="See the cohorts in the restructured data"
              shot="restructure"
              alt={
                "The workspace's settings and plot. MA is 11. Each sample's scores are bars " +
                "against length, filled for peaks and hollow for gaps, over two years. Growth " +
                "curves entered by hand, Linf 80 and K 0.5, run through the peaks; their score Rn " +
                "is 0.453."
              }
            >
              <p className="m-0">
                <Name>lfqRestructure</Name> scores each count against its neighbours. Peaks, which
                may be cohorts, are filled bars; gaps are hollow.
              </p>
              <p className="m-0">
                Change <Name>MA</Name> and the plot follows at once. Enter growth curves by hand to
                see where they run and how they score (<Name>Rn</Name>).
              </p>
            </Feature>
            <Feature
              n={3}
              title="Fit growth curves"
              shot="fit"
              alt={
                "The progress of a finished ELEFAN_GA fit: generation 50 of 50, the best and the " +
                "mean Rn of each generation as two lines that rise and level off, and the seed."
              }
            >
              <p className="m-0">
                Three of TropFishR's methods: <Name>ELEFAN_GA</Name> (a genetic algorithm),{" "}
                <Name>ELEFAN_SA</Name> (simulated annealing) and <Name>ELEFAN</Name> (every pair of{" "}
                <Name>Linf</Name> and <Name>K</Name> on a grid). Seasonal growth is one tick box.
              </p>
              <p className="m-0">
                The fit runs on your computer. You watch the score rise, and you can stop it and
                keep the result so far.
              </p>
            </Feature>
            <Feature
              n={4}
              title="See how sure the fit is"
              shot="surface"
              alt={
                "The score surface of the alba demo: Rn as colour for 30 values of Linf by 30 of " +
                "K. A narrow band of high scores runs from high K at small Linf to low K at large " +
                "Linf; the best cell is marked with a cross."
              }
            >
              <p className="m-0">
                The highest score is not always the true growth. <Name>ELEFAN</Name>'s score surface
                shows <Name>Rn</Name> for every pair of <Name>Linf</Name> and <Name>K</Name>: does
                the best one stand alone, or is it one of a band?
              </p>
              <p className="m-0">
                Click a cell to draw its curves. Run a fit again with another seed; the runs of this
                session are listed side by side.
              </p>
            </Feature>
            <Feature
              n={5}
              title="Report it, and repeat it in R"
              shot="report"
              alt={
                "The exports beside the estimates: Estimates and settings (CSV), Settings (JSON), " +
                "Plot (SVG), and Run it in R with the ELEFAN_GA call that gives the same " +
                "estimates, MA, bounds and seed included."
              }
            >
              <p className="m-0">
                Every result has its seed and its settings. Export them with the estimates as CSV,
                the settings as JSON to load back later, and the plot as SVG or PNG.
              </p>
              <p className="m-0">
                "Run it in R" is the TropFishR call that gives the same estimates. There is a Python
                call too.
              </p>
            </Feature>
          </ol>
        </section>

        <section aria-labelledby="r-title" className="mt-12 max-w-[44rem]">
          <h2 id="r-title" className="m-0 text-xl">
            The same results as R
          </h2>
          <p className="m-0 mt-1.5 text-base text-text-muted">
            The calculations are TropFishR's, rewritten in Rust and tested against TropFishR's own
            output (version <Name>{TROPFISHR_COMMIT}</Name> from GitHub). In these tests the
            restructured scores, the curves' scores and the estimates of all three methods are the
            same as R's to the last digit.{" "}
            <a
              className="underline hover:text-accent-hover"
              href={`${REPOSITORY}/blob/main/TECHNICAL.md`}
            >
              How it matches R
            </a>
          </p>
        </section>

        <PrivacyNote className="mt-8" />

        <section aria-labelledby="docs-title" className="mt-12">
          <h2 id="docs-title" className="m-0 text-xl">
            Documentation
          </h2>
          <p className="m-0 mt-1.5 max-w-[44rem] text-base text-text-muted">
            Plain-English guides cover preparing CSV files, choosing <Name>MA</Name> and search
            bounds, checking whether a fit is reliable, and repeating runs in R or Python.{" "}
            <a className="underline hover:text-accent-hover" href="./docs/">
              Browse all docs
            </a>
          </p>
          <ul className="m-0 mt-4 grid list-none gap-2 p-0 sm:grid-cols-2 lg:grid-cols-4">
            {[
              { href: "./docs/getting-started/", label: "Getting started" },
              { href: "./docs/data-format/", label: "Data format & CSV prep" },
              { href: "./docs/fitting-methods/", label: "Fitting methods" },
              { href: "./docs/interpreting-results/", label: "Interpreting results" },
              { href: "./docs/python-and-api/", label: "Python, WASM & Rust APIs" },
              { href: "./docs/reproducibility-and-exports/", label: "Reproducibility & exports" },
              { href: "./docs/glossary/", label: "Glossary" },
              { href: "./docs/faq/", label: "FAQ" },
            ].map((item) => (
              <li key={item.href}>
                <a
                  href={item.href}
                  className="flex h-full items-center rounded-panel border border-border bg-surface px-3.5 py-2.5 text-sm font-medium text-text no-underline hover:bg-surface-sunken hover:text-accent"
                >
                  {item.label}
                </a>
              </li>
            ))}
          </ul>
        </section>

        <section aria-labelledby="start-title" className="mt-12">
          <h2 id="start-title" className="m-0 text-xl">
            Try it now
          </h2>
          <p className="m-0 mt-1.5 text-base text-text-muted">
            A demo is the quickest way to see what parrotfish does.
          </p>
          <div className="mt-4 flex flex-wrap items-center gap-3">
            <Button size="lg" disabled={opening !== null} onClick={() => void open(first)}>
              Open the {first.name} demo
            </Button>
            {loadOwn}
          </div>
        </section>
      </main>
      <Footer />
    </div>
  );
}
