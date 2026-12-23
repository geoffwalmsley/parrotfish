// Growth curves and scoring (/docs/growth-curves/): VBGF, soVBGF, parameters, ESP/Rn, lfqFitCurves.

import {
  BulletList,
  Callout,
  Code,
  DefList,
  DocLink,
  DocTable,
  Formula,
  P,
  SectionHeading,
  SubHeading,
} from "../components";
import { SeasonalVbgfDiagram, VbgfDiagram } from "../diagrams";
import type { DocPage } from "../types";

const SECTIONS = [
  { id: "standard-vbgf", title: "The standard von Bertalanffy curve (VBGF)" },
  { id: "seasonal-vbgf", title: "Seasonal growth (soVBGF)" },
  { id: "parameter-reference", title: "Parameter reference and typical ranges" },
  { id: "how-curves-are-scored", title: "How lfqFitCurves scores a curve (ESP and Rn)" },
  { id: "testing-curves-by-hand", title: "Testing your own curves in step 3" },
] as const;

export const growthCurvesPage: DocPage = {
  slug: "growth-curves",
  group: "Using the browser app",
  navTitle: "Growth curves & scoring",
  title: "Growth curves and scoring (VBGF & lfqFitCurves)",
  metaTitle: "VBGF, seasonal growth & Rn scoring — parrotfish documentation",
  description:
    "Plain-English guide to the von Bertalanffy growth function (VBGF), seasonally oscillating growth (soVBGF), Linf, K, t_anchor vs t0, C, ts, phiL, ASP, ESP, and Rn scoring in TropFishR and parrotfish.",
  lead: "ELEFAN describes fish growth with the von Bertalanffy equation. This page explains what every parameter means biologically, how seasonality bends the curve, and how parrotfish calculates the Rn score.",
  sections: SECTIONS,
  render: (ctx) => (
    <>
      <SectionHeading id="standard-vbgf">The standard von Bertalanffy curve (VBGF)</SectionHeading>
      <P>
        Most fish grow rapidly when young and gradually slow down as they approach their adult size.
        The standard (special) von Bertalanffy growth function captures that curve with three
        parameters: <Code>Linf</Code>, <Code>K</Code>, and <Code>t0</Code>.
      </P>
      <Formula
        label="Standard von Bertalanffy growth function"
        expression="L(t) = Linf * (1 - exp(-K * (t - t0)))"
        note="L(t) is mean length at age t. TropFishR's VBGF() also supports generalised (D) and weight-based (Winf) forms in Python and R."
      />

      <VbgfDiagram />

      <P>
        Notice the difference between size and speed: <Code>Linf</Code> sets the ceiling (how big
        very old fish get on average), while <Code>K</Code> controls how quickly the curve bends
        toward that ceiling. Two fish species can both reach 80 cm, yet a fast-growing tropical fish
        (<Code>K = 1.2</Code>) reaches 70 cm in under two years, while a slower temperate species (
        <Code>K = 0.3</Code>) takes nearly seven.
      </P>

      <SectionHeading id="seasonal-vbgf">Seasonal growth (soVBGF)</SectionHeading>
      <P>
        In temperate waters, or tropical areas with strong wet/dry or upwelling seasons, fish often
        grow quickly in warm, food-rich months and slowly (or stop completely) in cold or lean
        months. TropFishR implements Somers&apos; (1988) seasonally oscillating VBGF (
        <strong>soVBGF</strong>), adding two parameters: <Code>C</Code> and <Code>ts</Code>.
      </P>
      <Formula
        label="Seasonally oscillating von Bertalanffy growth function"
        expression={`L(t) = Linf * (1 - exp(-(K * (t - t0) + S(t) - S(t0))))
where S(t) = (C * K / (2 * pi)) * sin(2 * pi * (t - ts))`}
        note="When C = 0, S(t) is 0 and the equation reduces to the standard VBGF."
      />

      <SeasonalVbgfDiagram />

      <P>
        Taking the derivative shows why <Code>ts</Code> is called the <strong>summer point</strong>:
        growth rate at time <Code>t</Code> is <Code>K * (1 + C * cos(2π(t − ts)))</Code>. Growth is
        fastest at <Code>t = ts</Code> and slowest half a year later at the{" "}
        <strong>winter point</strong> (<Code>WP</Code>), where <Code>ts = WP − 0.5</Code> (modulo
        1). At <Code>C = 0.5</Code>, peak summer growth is three times faster than winter growth; at{" "}
        <Code>C = 1.0</Code>, growth pauses briefly once a year; values above <Code>1.0</Code> imply
        shrinkage in winter, which is biologically rare.
      </P>

      <SectionHeading id="parameter-reference">
        Parameter reference and typical ranges
      </SectionHeading>
      <DefList
        items={[
          {
            id: "param-linf",
            term: "Linf",
            detail: (
              <>
                <strong>Asymptotic length</strong> (same unit as your CSV: cm, mm, etc.). The mean
                length fish would reach if they lived forever. Individual fish can exceed{" "}
                <Code>Linf</Code> slightly because it is an average. A common first check from
                Froese &amp; Binohlan (2000) links the largest observed fish (<Code>Lmax</Code>) to{" "}
                <Code>Linf</Code>: <Code>log10(Linf) ≈ 0.044 + 0.9841 × log10(Lmax)</Code>, though
                heavily fished stocks often lack their largest individuals.
              </>
            ),
          },
          {
            id: "param-k",
            term: "K",
            detail: (
              <>
                <strong>Growth coefficient</strong> (per year, <Code>year⁻¹</Code>). Not a linear
                cm/year speed, but the exponential rate of approach to <Code>Linf</Code>. Rough
                guide: long-lived sharks and deep groundfish often have <Code>K = 0.05–0.25</Code>.
                Medium reef and demersal fish sit around <Code>K = 0.25–0.8</Code>, and short-lived
                pelagics, shrimp, and small clams reach <Code>K = 0.8–3.0+</Code>.
              </>
            ),
          },
          {
            id: "param-t-anchor",
            term: "t_anchor vs. t0",
            detail: (
              <>
                <strong>Anchor time</strong> (fraction of a calendar year, <Code>0</Code> to{" "}
                <Code>1</Code>). Length-frequency data alone cannot tell the absolute age of fish,
                so ELEFAN works in calendar time instead of age and cannot estimate <Code>t0</Code>.{" "}
                <Code>t_anchor</Code> marks the time of year when the repeating growth curve crosses
                length 0: <Code>0</Code> is 1 January, <Code>0.25</Code> is roughly 1 April,{" "}
                <Code>0.5</Code> is roughly 1 July, and <Code>0.75</Code> is roughly 1 October. It
                often aligns loosely with peak spawning, though larval growth differs from adult
                VBGF curves.
              </>
            ),
          },
          {
            id: "param-c",
            term: "C",
            detail: (
              <>
                <strong>Seasonal oscillation amplitude</strong> (dimensionless, typically{" "}
                <Code>0</Code> to <Code>1</Code>). <Code>0</Code> means constant year-round growth;{" "}
                <Code>1</Code> means growth stops once a year.
              </>
            ),
          },
          {
            id: "param-ts",
            term: "ts (and WP)",
            detail: (
              <>
                <strong>Summer point</strong> (fraction of a year, <Code>0</Code> to <Code>1</Code>
                ). The time of year when growth is fastest, related to the winter point by{" "}
                <Code>WP = ts + 0.5</Code> (wrapped into <Code>[0, 1)</Code>). Ignored when{" "}
                <Code>C = 0</Code>.
              </>
            ),
          },
          {
            id: "param-phil",
            term: "phiL (φ′)",
            detail: (
              <>
                <strong>Growth performance index</strong> (Pauly and Munro 1984):{" "}
                <Code>log10(K) + 2 × log10(Linf)</Code> (using <Code>cm</Code> and{" "}
                <Code>year⁻¹</Code>). Because <Code>Linf</Code> and <Code>K</Code> trade off
                inversely, <Code>φ′</Code> stays fairly consistent within a species and genus,
                making it handy for checking estimates against FishBase or published studies. Note:
                if your CSV is in <Code>mm</Code>, convert <Code>Linf</Code> to <Code>cm</Code>{" "}
                before comparing <Code>φ′</Code> against cm-based literature values.
              </>
            ),
          },
          {
            id: "param-agemax",
            term: "agemax & ncohort",
            detail: (
              <>
                <strong>Maximum age</strong> (years) and <strong>number of cohorts</strong> drawn
                across the data span. By default, <Code>lfqFitCurves</Code> estimates{" "}
                <Code>agemax</Code> as the age at 95% of <Code>Linf</Code> (roughly{" "}
                <Code>3 / K</Code> for standard VBGF) and lays out <Code>ncohort</Code> yearly
                curves to cover the entire sampling window.
              </>
            ),
          },
        ]}
      />

      <SectionHeading id="how-curves-are-scored">
        How lfqFitCurves scores a curve (ESP and Rn)
      </SectionHeading>
      <P>
        Given a set of growth parameters, <Code>lfqFitCurves</Code> draws one repeating VBGF curve
        per year across your restructured matrix (<Code>rcounts</Code>). Whenever a curve passes
        through a sampling date at a particular length class, it adds that bin&apos;s restructured
        score, following FiSAT II and Pauly (1985):
      </P>
      <BulletList>
        <li>
          <strong>Positive peaks are flagged out:</strong> each contiguous run of positive scores in
          a sample counts only once per run, using the peak value (the largest score inside that
          run), even if two cohorts cross the same peak. This prevents a curve from inflating its
          score by hitting one huge bump twice.
        </li>
        <li>
          <strong>Negative troughs count every time:</strong> whenever a curve crosses a negative
          bin, that negative value is added to the running total every time it is hit.
        </li>
        <li>
          The total accumulated score is <strong>ESP (Estimated Sum of Peaks)</strong>. Dividing by{" "}
          <strong>ASP</strong> (the sum of all available positive peaks) produces the normalised
          goodness-of-fit score <Code>Rn</Code>:
        </li>
      </BulletList>
      <Formula
        label="ESP to Rn formula"
        expression="Rn = 10^(ESP / ASP) / 10"
        note="If ESP = 0, Rn = 0.1. Negative ESP pushes Rn below 0.1 toward 0. If ESP = ASP, Rn = 1.0."
      />

      <Callout tone="note" title="Why Rn = 0.1 is neutral and 1.0 is rarely reached">
        Notice the base-10 transformation: a curve scoring <Code>ESP = 0</Code> gets{" "}
        <Code>Rn = 0.1</Code>, not <Code>0</Code>. Real datasets almost always have scattered length
        distributions and sampling noise, so good fits commonly land anywhere from{" "}
        <Code>Rn ≈ 0.2</Code> to <Code>0.6</Code> rather than near <Code>1.0</Code>. A curve that
        achieves <Code>Rn = 0.9</Code> is suspicious unless the dataset is tiny or noiseless.
      </Callout>

      <SubHeading>Example benchmarks (cm, year⁻¹)</SubHeading>
      <DocTable
        caption="Illustrative growth parameter ranges across common species groups"
        headers={[
          "Life-history type",
          "Example",
          "Typical Linf (cm)",
          "Typical K (/yr)",
          "φ′ (cm)",
        ]}
        rows={[
          [
            "Small short-lived bivalve / shrimp",
            "Abra alba, Penaeus",
            "1–20",
            "1.0–3.0",
            "1.0–2.8",
          ],
          ["Small pelagic fish", "Anchovy, sardine", "12–28", "0.7–1.8", "2.0–3.0"],
          [
            "Medium reef / demersal fish",
            "Snapper, bream, goatfish",
            "25–80",
            "0.2–0.7",
            "2.3–3.5",
          ],
          ["Large slow-growing predator", "Grouper, shark, cod", "80–250+", "0.05–0.25", "2.8–4.0"],
        ]}
      />

      <SectionHeading id="testing-curves-by-hand">Testing your own curves in step 3</SectionHeading>
      <P>
        You do not have to jump straight into an automated search. Open{" "}
        <strong>3 Growth curves</strong> and switch from <strong>None</strong> to{" "}
        <strong>Entered</strong>. Enter published <Code>Linf</Code>, <Code>K</Code>, and{" "}
        <Code>t_anchor</Code> values (for instance from FishBase or an earlier survey), and toggle{" "}
        <strong>Seasonal growth</strong> to test <Code>C</Code> and <Code>ts</Code>.
      </P>
      <P>
        parrotfish calls <Code>lfqFitCurves</Code> live about 150 ms after each keystroke and shows{" "}
        <Code>Rn</Code> right beneath the fields. Try nudging <Code>t_anchor</Code> in steps of{" "}
        <Code>0.05</Code> to line up a curve with the earliest clear cohort: the hint underneath
        translates your decimal into an approximate calendar date (for example, <Code>0.25</Code> →
        about 1 April).
      </P>
      <P>
        One browser safety limit applies: curves are not drawn for <Code>K &lt; 0.001</Code>,
        because <Code>agemax</Code> grows as <Code>3 / K</Code> and would generate tens of thousands
        of cohort lines across the chart. TropFishR&apos;s automated searches start at{" "}
        <Code>K = 0.01</Code> by default. Once your eye understands where the cohorts sit, move on
        to{" "}
        <DocLink ctx={ctx} slug="fitting-methods">
          Fitting methods
        </DocLink>{" "}
        to optimise all parameters.
      </P>
    </>
  ),
};
