// Data restructuring (/docs/restructuring/): lfqRestructure, MA, addl.sqrt, ASP, and plots.

import {
  BulletList,
  Callout,
  Code,
  DocLink,
  DocTable,
  Formula,
  P,
  SectionHeading,
  StepList,
  SubHeading,
} from "../components";
import { RestructureDiagram } from "../diagrams";
import type { DocPage } from "../types";

const SECTIONS = [
  { id: "why-restructure", title: "Why raw counts are restructured first" },
  { id: "how-lfqrestructure-works", title: "How lfqRestructure calculates scores" },
  { id: "choosing-ma", title: "Choosing MA (moving average)" },
  { id: "addl-sqrt", title: "When to turn on addl.sqrt" },
  { id: "understanding-asp", title: "What ASP measures" },
  { id: "reading-the-plot", title: "Reading and exporting the workspace plot" },
] as const;

export const restructuringPage: DocPage = {
  slug: "restructuring",
  group: "Using the browser app",
  navTitle: "Data restructuring",
  title: "Data restructuring (lfqRestructure)",
  metaTitle: "Data restructuring, MA, addl.sqrt & ASP — parrotfish documentation",
  description:
    "How TropFishR's lfqRestructure converts raw fish counts into peak and trough scores for ELEFAN, how to choose an odd moving average (MA), when addl.sqrt helps, and how to read parrotfish plots.",
  lead: "Before ELEFAN searches for growth curves, it rescales each sampling date so both abundant young cohorts and sparser older cohorts stand out as clear positive peaks and negative troughs.",
  sections: SECTIONS,
  render: (ctx) => (
    <>
      <SectionHeading id="why-restructure">Why raw counts are restructured first</SectionHeading>
      <P>
        In any real fish stock, young fish greatly outnumber old fish because of natural and fishing
        mortality. If you scored a growth curve directly on raw counts, it would chase only the
        tallest juvenile bump and almost ignore older cohorts further along the curve. Worse, a
        single date with 2,000 measured fish would drown out a date with 150 fish.
      </P>
      <P>
        <Code>lfqRestructure</Code> removes those scale differences inside each sample separately.
        It compares every length bin against the average count of its neighbouring bins. Bins higher
        than their local neighbourhood turn positive (a <strong>peak</strong>, likely the centre of
        a cohort); bins lower than their neighbourhood turn negative (a <strong>trough</strong>, a
        gap between cohorts).
      </P>

      <RestructureDiagram />

      <SectionHeading id="how-lfqrestructure-works">
        How lfqRestructure calculates scores
      </SectionHeading>
      <P>
        parrotfish reproduces TropFishR&apos;s <Code>lfqRestructure</Code> (following Gayanilo 1997,
        steps A–F) bit for bit, column by column. First, missing counts (<Code>NA</Code> or{" "}
        <Code>NaN</Code>) are treated as zero. For each sample date that has at least one non-zero
        count, it takes the slice from the first non-zero length bin to the last non-zero bin and
        runs these steps:
      </P>
      <StepList>
        <li>
          <strong>Moving average (Steps A &amp; B):</strong> For each bin <Code>j</Code>, sum the
          counts across <Code>MA</Code> centred bins (<Code>j − (MA−1)/2</Code> through{" "}
          <Code>j + (MA−1)/2</Code>) and divide by <Code>MA</Code> (always dividing by{" "}
          <Code>MA</Code>, even at edges). Compute the quotient <Code>AF[j] = count[j] / MA.j</Code>
          , replacing <Code>Inf</Code> or <Code>NaN</Code> with <Code>0</Code>.
        </li>
        <li>
          <strong>Centre around zero (Step C):</strong> Compute the mean quotient{" "}
          <Code>m&apos; = mean(AF)</Code>, then set <Code>Fs = AF / m&apos; − 1</Code>. Values above
          the local average are positive; values below are negative.
        </li>
        <li>
          <strong>Down-weight isolated peaks and tail edges (Steps D &amp; E):</strong> Count how
          many neighbouring positions in the window are zero (<Code>nz</Code>, including
          out-of-range edge slots). Positive scores are multiplied by <Code>0.5^nz</Code>, so a
          single-fish blip surrounded by zeros shrinks sharply. If the last bin is negative it is
          set to <Code>0</Code>, and if the second-to-last bin is negative it is halved.
        </li>
        <li>
          <strong>Balance positive and negative sums (Step F):</strong> Set bins where{" "}
          <Code>1 + Fs &lt; 1e-8</Code> (exact zero counts, originally <Code>−1</Code>) to{" "}
          <Code>0</Code>. Then rescale all remaining negative values by <Code>SPV / (−SNV)</Code>,
          where <Code>SPV</Code> is the sum of positive scores and <Code>SNV</Code> is the sum of
          negative scores, so the sample balances overall.
        </li>
        <li>
          <strong>Optional square-root adjustment (addl.sqrt):</strong> If <Code>addl.sqrt</Code> is
          enabled, divide each positive score by <Code>sqrt(1 + 2 / count)</Code>, dampening spikes
          caused by very small raw counts.
        </li>
      </StepList>
      <P>
        Note one deliberate R quirk preserved in parrotfish: bins below the first non-zero count and
        above the last non-zero count remain <Code>0</Code> in <Code>rcounts</Code>.
      </P>

      <SectionHeading id="choosing-ma">Choosing MA (moving average)</SectionHeading>
      <P>
        <Code>MA</Code> is the number of consecutive length bins averaged around each class. It must
        be an odd whole number of at least <Code>1</Code> so the window centres symmetrically on the
        bin being scored. TropFishR&apos;s default is <Code>MA = 5</Code> (matching FiSAT II, which
        averages 2 bins below, the bin itself, and 2 bins above).
      </P>
      <P>
        As Taylor and Mildenberger (2017) demonstrated,{" "}
        <strong>
          <Code>MA</Code> can change your fitted growth parameters more than the choice of
          optimisation algorithm
        </strong>
        . The rule of thumb from TropFishR&apos;s documentation is simple:
      </P>
      <Callout tone="tip" title="Rule of thumb for MA">
        Count how many length classes span the width of the youngest (narrowest) clear cohort peak,
        and pick the nearest odd integer.
      </Callout>
      <DocTable
        caption="Example MA settings across TropFishR datasets"
        headers={["Dataset", "Bin width", "Typical MA", "Why"]}
        rows={[
          [
            <Code key="d1">alba</Code>,
            "1 cm (14 classes)",
            <Code key="m1">7</Code>,
            "The September cohort fills roughly 6 core bins, so MA = 7 (odd) isolates it cleanly.",
          ],
          [
            <Code key="d2">synLFQ4</Code>,
            "1 cm (72 classes)",
            <Code key="m2">11</Code>,
            "Recruit cohorts span ~10–11 bins across 1 cm classes; MA = 5 breaks broad cohorts into noisy sub-peaks.",
          ],
          [
            "Slow-growing stock, wide bins",
            "2 cm",
            <Code key="m3">5</Code>,
            "When each cohort spans only 4–5 wide bins, a larger MA merges adjacent older cohorts together.",
          ],
        ]}
      />
      <P>
        In parrotfish&apos;s workspace, the <Code>MA</Code> stepper jumps by 2 (odd numbers only)
        and redraws the plot immediately. Try two or three plausible <Code>MA</Code> values side by
        side on your data before fitting: if a small cohort splits into ragged teeth with positive
        and negative stripes inside one bump, <Code>MA</Code> is too small; if separate cohorts blur
        into one flat band, <Code>MA</Code> is too large.
      </P>

      <SectionHeading id="addl-sqrt">When to turn on addl.sqrt</SectionHeading>
      <P>
        When <Code>addl.sqrt</Code> is ticked, positive restructured scores are divided by{" "}
        <Code>sqrt(1 + 2 / count)</Code> (Brey et al. 1988). For a count of <Code>1</Code>, the
        score is reduced by a factor of <Code>√3 ≈ 1.73</Code>; for a count of <Code>2</Code>, by{" "}
        <Code>√2 ≈ 1.41</Code>; for a count of <Code>200</Code>, by only <Code>1.005</Code>.
      </P>
      <BulletList>
        <li>
          <strong>
            Leave <Code>addl.sqrt</Code> off
          </strong>{" "}
          when most non-zero bins have plenty of fish (roughly 10 or more per bin). That matches
          TropFishR&apos;s default.
        </li>
        <li>
          <strong>
            Try <Code>addl.sqrt</Code> on
          </strong>{" "}
          when your dataset has many low counts (under 10 fish per cell), especially among older or
          rarer length classes, so isolated counts of 1 or 2 do not create oversized peaks.
        </li>
      </BulletList>
      <P>
        Because <Code>addl.sqrt</Code> alters <Code>rcounts</Code> and <Code>ASP</Code>, keep it
        identical across runs whose <Code>Rn</Code> scores you compare.
      </P>

      <SectionHeading id="understanding-asp">What ASP measures</SectionHeading>
      <P>
        After scoring every sample, <Code>lfqRestructure</Code> finds every contiguous run of
        positive scores in each column (a <strong>peak</strong>) and takes the single highest score
        inside that run. The sum of those maximum values across all samples is{" "}
        <strong>ASP (Available Sum of Peaks)</strong>.
      </P>
      <Formula
        label="Rn score definition"
        expression="Rn = 10^(ESP / ASP) / 10"
        note="ASP is the theoretical ceiling if curves hit every positive peak once and zero negative troughs (ESP = ASP gives Rn = 1.0)."
      />
      <Callout tone="warning" title="Never compare Rn across different MA or addl.sqrt settings">
        Changing <Code>MA</Code> or toggling <Code>addl.sqrt</Code> changes both{" "}
        <Code>rcounts</Code> and <Code>ASP</Code>. A higher <Code>Rn</Code> at <Code>MA = 11</Code>{" "}
        than at <Code>MA = 5</Code> does not automatically mean the curve fits the fish better: it
        means the restructured peaks are shaped differently. See{" "}
        <DocLink ctx={ctx} slug="interpreting-results">
          Interpreting results
        </DocLink>{" "}
        for reliable ways to compare settings.
      </Callout>

      <SectionHeading id="reading-the-plot">
        Reading and exporting the workspace plot
      </SectionHeading>
      <P>The toolbar above the main workspace plot gives you three views and direct exports:</P>
      <DocTable
        caption="Workspace plot toolbar controls"
        headers={["Control", "Options", "When to use it"]}
        rows={[
          [
            "Show",
            <>
              <Code>Scores</Code> | <Code>Counts</Code>
            </>,
            "Scores displays restructured rcounts (default); Counts shows the raw counts read from your CSV so you can check whether a restructured peak reflects real fish.",
          ],
          [
            "Style",
            <>
              <Code>Bars</Code> | <Code>Heatmap</Code>
            </>,
            "Bars mirrors TropFishR's plot.lfq histograms. Heatmap draws one coloured cell per sample and length class (symmetric red-to-blue scale), which makes dense multi-year datasets easier to scan.",
          ],
          [
            "Shading",
            "On / Off (Scores + Bars only)",
            "Draws pale blue shading behind positive scores and pale red behind negative scores, matching TropFishR's image() background. Disabled under Counts and Heatmap.",
          ],
          [
            "Exports",
            <>
              <Code>PNG</Code>, <Code>SVG</Code>, <Code>Table</Code>
            </>,
            "Saves a 2× PNG or vector SVG in your active light/dark theme, or opens the exact plotted matrix as a scrollable table with a full-precision CSV download.",
          ],
        ]}
      />

      <SubHeading>Why positive bars point to the left of each date</SubHeading>
      <P>
        In Bars view, a vertical hairline marks each sampling date. Positive scores are drawn as{" "}
        <strong>filled bars to the left</strong> of the line; negative scores are drawn as{" "}
        <strong>hollow outlined bars to the right</strong>. Using filled versus hollow shapes means
        the sign stays readable in greyscale printouts, dark mode, and for colour-blind readers. The
        bar orientation matches TropFishR&apos;s <Code>plot.lfq</Code> polygon convention on
        purpose.
      </P>
      <P>
        Hover over any bar or cell to inspect its exact date, length class, raw count, and
        restructured score. Every bar width and date position uses TropFishR&apos;s decimal year
        conversion (<Code>date2yeardec</Code>), computed inside the WebAssembly package.
      </P>
    </>
  ),
};
