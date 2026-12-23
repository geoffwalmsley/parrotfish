// Getting started (/docs/getting-started/): plain-English intro + synLFQ4 & alba walkthrough.

import {
  BulletList,
  Callout,
  Code,
  DocLink,
  DocShot,
  DocTable,
  P,
  RName,
  SectionHeading,
  StepList,
} from "../components";
import type { DocPage } from "../types";

const SECTIONS = [
  { id: "what-length-based-assessment-is", title: "What length-based stock assessment is" },
  { id: "what-elefan-does", title: "What ELEFAN does in four steps" },
  { id: "walkthrough-synlfq4", title: "Walkthrough: open and fit synLFQ4" },
  { id: "walkthrough-alba", title: "Check the score surface with alba" },
  { id: "where-your-data-goes", title: "Where your data runs" },
  { id: "next-steps", title: "Where to go next" },
] as const;

export const gettingStartedPage: DocPage = {
  slug: "getting-started",
  group: "Start here",
  navTitle: "Getting started",
  title: "Getting started with parrotfish",
  metaTitle: "Getting started — parrotfish documentation",
  description:
    "Plain-English introduction to length-based fish stock assessment and ELEFAN, with a step-by-step walkthrough of the synLFQ4 and alba demo datasets in parrotfish.",
  lead: "If you have fish length measurements from several dates and want to know how fast the stock grows, ELEFAN can estimate growth parameters without reading ear bones or scales. This walkthrough covers the basics and runs through two built-in demos.",
  sections: SECTIONS,
  render: (ctx) => (
    <>
      <SectionHeading id="what-length-based-assessment-is">
        What length-based stock assessment is
      </SectionHeading>
      <P>
        Fisheries scientists normally estimate how fast a species grows by measuring length and age
        on the same fish, often by counting annual rings in ear bones (otoliths) or scales. In many
        tropical, small-scale, or data-poor fisheries, rings are faint or laboratories are not
        available to read hundreds of otoliths each year.
      </P>
      <P>
        Length-frequency data offers a practical alternative. When fish spawn mainly in one season
        each year, a new group of young fish (called a <strong>cohort</strong>) enters the catch at
        roughly the same size. If you measure a random sample of the catch every month or two, that
        cohort appears as a bump in a histogram of lengths. As the months pass, the bump shifts
        toward larger lengths because the fish are growing.
      </P>
      <P>
        <strong>ELEFAN</strong> (Electronic LEngth Frequency ANalysis, introduced by Pauly and David
        in 1981 and implemented in the R package TropFishR) tracks those moving bumps across time.
        It fits a mathematical growth curve (the von Bertalanffy growth function) through the peaks
        so you can estimate asymptotic length (<Code>Linf</Code>) and growth rate (<Code>K</Code>).
        Those growth parameters feed into later stock assessment steps such as natural mortality,
        catch curves, yield-per-recruit, and virtual population analysis.
      </P>

      <SectionHeading id="what-elefan-does">What ELEFAN does in four steps</SectionHeading>
      <P>
        The parrotfish analysis workspace keeps one plot in the middle of the screen and puts four
        numbered steps in the left-hand rail. Every setting keeps its exact TropFishR name in
        monospace beside a short plain label, so you can move between the browser app, R, and
        published papers without translating vocabulary.
      </P>
      <DocTable
        caption="The four steps in the parrotfish workspace"
        headers={["Step", "TropFishR function", "What you do"]}
        rows={[
          [
            "1 Data",
            <RName key="f1">lfq</RName>,
            "Confirm which file is loaded, its length range, sample dates, and unit label. Click Change data to load another CSV.",
          ],
          [
            "2 Restructure",
            <RName key="f2">lfqRestructure</RName>,
            <>
              Score each count against its neighbours using an odd moving average (<Code>MA</Code>).
              Peaks turn into positive filled bars; troughs turn into negative hollow bars.
            </>,
          ],
          [
            "3 Growth curves",
            <RName key="f3">lfqFitCurves</RName>,
            "Overlay von Bertalanffy growth curves on the plot. Type in known parameters to test them by hand, or inspect the fitted curves after a run.",
          ],
          [
            "4 Fit",
            <>
              <RName>ELEFAN_GA</RName>, <RName>ELEFAN_SA</RName>, <RName>ELEFAN</RName>
            </>,
            <>
              Search for parameters that maximise the score <Code>Rn</Code>. Inspect the estimates,
              export CSV/JSON/SVG/PNG files, and copy the matching R or Python command.
            </>,
          ],
        ]}
      />

      <SectionHeading id="walkthrough-synlfq4">Walkthrough: open and fit synLFQ4</SectionHeading>
      <P>
        The fastest way to see how the workspace behaves is to open <Code>synLFQ4</Code>, a
        synthetic dataset bundled from TropFishR. Because it was simulated from known seasonal
        growth parameters (<Code>Linf = 80</Code>, <Code>K = 0.5</Code>,{" "}
        <Code>t_anchor = 0.25</Code>, <Code>C = 0.75</Code>, <Code>ts = 0.5</Code>), you can compare
        what ELEFAN finds against the true answer.
      </P>

      <StepList>
        <li>
          Go to the{" "}
          <a className="underline hover:text-accent-hover" href={ctx.rootHref}>
            parrotfish home page
          </a>{" "}
          and click <strong>Open the synLFQ4 demo</strong>. The dataset opens directly in the
          workspace with TropFishR&apos;s defaults (<Code>MA = 5</Code>, <Code>addl.sqrt</Code>{" "}
          off). If you load your own CSV from{" "}
          <a className="underline hover:text-accent-hover" href={`${ctx.rootHref}#/load`}>
            Load data
          </a>
          , parrotfish first shows a check screen so you can inspect bin spacing, dates, missing
          counts, and empty samples.
        </li>
        <li>
          In <strong>2 Restructure</strong>, change <Code>MA</Code> from <Code>5</Code> to{" "}
          <Code>11</Code>. The plot updates automatically about 150 ms after you stop typing. Notice
          how two clear cohorts run diagonally across the two years of monthly samples.
        </li>
        <li>
          In <strong>3 Growth curves</strong>, select <strong>Entered</strong>, tick{" "}
          <strong>Seasonal growth</strong>, and type <Code>Linf = 80</Code>, <Code>K = 0.5</Code>,{" "}
          <Code>t_anchor = 0.25</Code>, <Code>C = 0.75</Code>, and <Code>ts = 0.5</Code>. The true
          curves draw over the peaks and show a score of <Code>Rn = 0.453</Code>.
        </li>
        <li>
          Open <strong>4 Fit</strong>, leave Method as <Code>ELEFAN_GA</Code>, tick{" "}
          <Code>seasonalised</Code>, set <Code>Linf</Code> bounds to <Code>70</Code>–<Code>90</Code>{" "}
          and <Code>K</Code> bounds to <Code>0.25</Code>–<Code>0.7</Code>, then set{" "}
          <Code>popSize = 40</Code>, <Code>maxiter = 50</Code>, <Code>run = 20</Code>, and{" "}
          <Code>seed = 1111</Code>. Click <strong>Run ELEFAN_GA</strong>.
        </li>
        <li>
          Watch the progress panel below the plot. When the run finishes, the fitted curves replace
          the entered ones and the right-hand column displays the estimates (<Code>Linf 75.54</Code>{" "}
          cm, <Code>K 0.589</Code> / year, <Code>Rn 0.417</Code>), export buttons, and the exact R
          call that reproduces those numbers.
        </li>
      </StepList>

      <DocShot
        ctx={ctx}
        name="check"
        alt="The check screen for synLFQ4 showing 72 length classes, 25 samples, five passing checks, and raw count bars drawn against length."
        caption={
          <>
            When you upload your own file (or open an example from the Load page), parrotfish checks
            mid-length spacing, date order, missing values, and empty samples before you enter the
            workspace.
          </>
        }
      />

      <DocShot
        ctx={ctx}
        name="restructure"
        alt="The workspace with synLFQ4 restructured at MA 11 and the true seasonal growth curves (Linf 80, K 0.5) drawn over positive filled peaks and negative hollow troughs."
        caption={
          <>
            <Code>synLFQ4</Code> restructured with <Code>MA = 11</Code>. Filled bars are positive
            scores (peaks); hollow bars are negative scores (troughs). The entered true curves score{" "}
            <Code>Rn = 0.453</Code>.
          </>
        }
      />

      <DocShot
        ctx={ctx}
        name="workspace"
        alt="The full parrotfish workspace after running ELEFAN_GA on synLFQ4 with seed 1111, showing fitted curves, Linf 75.54 cm, K 0.589 per year, Rn 0.417, exports, and the R call."
        caption={
          <>
            Completed <Code>ELEFAN_GA</Code> fit on <Code>synLFQ4</Code> (TropFishR&apos;s example
            settings, <Code>seed = 1111</Code>). Notice that the true curve (<Code>0.453</Code>)
            actually outscored this small 50-generation run (<Code>0.417</Code>), which is why
            checking multiple seeds and higher <Code>popSize</Code>/<Code>maxiter</Code> matters.
          </>
        }
      />

      <Callout tone="tip" title="Try clearing the seed">
        In step 4, clear the <Code>seed</Code> box and press <strong>Run again</strong>. parrotfish
        draws a fresh random seed and adds the new run to the list at the bottom of the right-hand
        column. Click between runs to compare how consistent <Code>Linf</Code>, <Code>K</Code>, and{" "}
        <Code>Rn</Code> are across searches.
      </Callout>

      <SectionHeading id="walkthrough-alba">Check the score surface with alba</SectionHeading>
      <P>
        A single best estimate hides whether the score sits on a sharp peak or a long flat ridge.
        Open the <Code>alba</Code> demo (real sampling data for the clam <em>Abra alba</em> from
        Brey et al. 1988; 14 length classes, 7 samples) to see the full grid:
      </P>
      <StepList>
        <li>
          In <strong>2 Restructure</strong>, set <Code>MA</Code> to <Code>7</Code>.
        </li>
        <li>
          In <strong>4 Fit</strong>, switch Method to <Code>ELEFAN</Code>. Set{" "}
          <Code>Linf_range</Code> from <Code>7</Code> to <Code>20</Code> in <Code>30</Code> steps,
          and <Code>K_range</Code> from <Code>0.1</Code> to <Code>4</Code> in <Code>30</Code> steps.
        </li>
        <li>
          Under <Code>method</Code> of <Code>t_anchor</Code>, choose{" "}
          <Code>cross (through a bin)</Code>, pick sample <Code>1976-09-19</Code> and length class{" "}
          <Code>5.5 cm</Code>, and click <strong>Run ELEFAN</strong>.
        </li>
        <li>
          Examine the coloured surface. A narrow diagonal band of yellow and green cells runs from
          high <Code>K</Code> at small <Code>Linf</Code> to low <Code>K</Code> at large{" "}
          <Code>Linf</Code>. Click any cell (or pick one with the keyboard in the score table), then
          switch the toolbar from <strong>Surface</strong> to <strong>Data and curves</strong> to
          compare its fit against the best cell.
        </li>
      </StepList>

      <DocShot
        ctx={ctx}
        name="surface"
        alt="ELEFAN score surface for alba (30 by 30 cells, MA 7), showing a narrow diagonal ridge of high Rn values from small Linf and high K to large Linf and low K, with the best cell marked with a cross."
        caption={
          <>
            The <Code>ELEFAN</Code> score surface for <Code>alba</Code> (<Code>MA = 7</Code>, 30 ×
            30 cells, <Code>method = &quot;cross&quot;</Code>). The cross marks the best cell;
            clicking any other cell marks it with a diamond and draws its curves on the data.
          </>
        }
      />

      <SectionHeading id="where-your-data-goes">Where your data runs</SectionHeading>
      <P>
        When you open a CSV file in parrotfish, the browser reads it into JavaScript memory and
        passes it directly to a WebAssembly build of Rust running in your tab. Long searches run in
        a background Web Worker so the interface stays responsive and you can press{" "}
        <strong>Stop</strong> or <Code>Escape</Code> at any time.
      </P>
      <P>
        There is no backend server, no upload endpoint, no analytics script, and no third-party font
        or CDN request. The browser&apos;s Content-Security-Policy restricts network connections to
        this origin alone. If you close the tab, your data is discarded; only your light/dark theme
        choice is saved in <Code>localStorage</Code>.
      </P>

      <SectionHeading id="next-steps">Where to go next</SectionHeading>
      <BulletList>
        <li>
          Preparing your own spreadsheet? Read{" "}
          <DocLink ctx={ctx} slug="data-format">
            Data format &amp; CSV prep
          </DocLink>{" "}
          for the exact layout, Excel tips, and error fixes.
        </li>
        <li>
          Unsure which moving average or search bounds to use? See{" "}
          <DocLink ctx={ctx} slug="restructuring">
            Data restructuring
          </DocLink>{" "}
          and{" "}
          <DocLink ctx={ctx} slug="fitting-methods">
            Fitting methods
          </DocLink>
          .
        </li>
        <li>
          Ready to go beyond growth fitting to mortality, selectivity, VPA, or yield per recruit?
          Use the Python package documented in{" "}
          <DocLink ctx={ctx} slug="python-and-api">
            Python, WASM &amp; Rust APIs
          </DocLink>
          .
        </li>
      </BulletList>
    </>
  ),
};
