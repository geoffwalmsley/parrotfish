// Interpreting results and limitations (/docs/interpreting-results/).

import {
  BulletList,
  Callout,
  Code,
  DocLink,
  DocTable,
  P,
  SectionHeading,
  StepList,
} from "../components";
import { RidgeDiagram } from "../diagrams";
import type { DocPage } from "../types";

const SECTIONS = [
  { id: "five-checks", title: "Five checks before trusting a fit" },
  { id: "linf-k-tradeoff", title: "Why Linf and K trade off along a ridge" },
  { id: "seasonal-vs-standard", title: "Choosing between seasonal and standard VBGF" },
  { id: "known-limitations", title: "Known limitations of ELEFAN" },
  { id: "reporting-checklist", title: "What to report in a paper or assessment" },
] as const;

export const interpretingResultsPage: DocPage = {
  slug: "interpreting-results",
  group: "Using the browser app",
  navTitle: "Interpreting results",
  title: "Interpreting results and known limitations",
  metaTitle: "Interpreting ELEFAN results & limitations — parrotfish documentation",
  description:
    "How to tell whether an ELEFAN growth fit is biologically reliable, understand the Linf–K ridge along phi prime, avoid harmonics and MA traps, and know when ELEFAN cannot recover true growth.",
  lead: "A high Rn score does not prove that ELEFAN found true fish growth. Before putting Linf and K into mortality or yield calculations, run through these practical checks and understand where the method breaks down.",
  sections: SECTIONS,
  render: (ctx) => (
    <>
      <SectionHeading id="five-checks">Five checks before trusting a fit</SectionHeading>
      <StepList>
        <li>
          <strong>Look at the plot visually.</strong> Do the fitted orange curves actually follow
          diagonal cohort bumps forward through time, or do they cut vertically across unrelated
          peaks (too high <Code>K</Code>) or lazily link year 1 of one cohort to year 2 of the next
          (a <em>harmonic</em>, too low <Code>K</Code>)? Switch <strong>Show</strong> to{" "}
          <strong>Counts</strong> briefly to confirm the peaks represent real fish rather than
          isolated single-fish noise.
        </li>
        <li>
          <strong>Run multiple seeds.</strong> Because <Code>Rn</Code> changes in sharp steps
          whenever a curve clips or misses a bin edge, a single <Code>ELEFAN_GA</Code> or{" "}
          <Code>ELEFAN_SA</Code> run can stall on a local maximum. Clear the seed field and run at
          least three to five searches. If different seeds give very different scores, raise{" "}
          <Code>popSize</Code>, <Code>maxiter</Code>, or <Code>run</Code> and keep the highest-
          <Code>Rn</Code> run. If they give the same <Code>Rn</Code> with different{" "}
          <Code>Linf</Code> and <Code>K</Code>, the data sit on a plateau.
        </li>
        <li>
          <strong>Check the ELEFAN score surface.</strong> Run a 30 × 30 grid in <Code>ELEFAN</Code>{" "}
          and inspect whether the best cell stands on an isolated island or sits anywhere along a
          long curved band of nearly equal colours. Click cells at both ends of the band to see how
          much the fitted curves actually differ on the data.
        </li>
        <li>
          <strong>Check whether estimates hit a bound.</strong> If <Code>Linf</Code> or{" "}
          <Code>K</Code> lands directly on <Code>low_par</Code> or <Code>up_par</Code> (especially
          the default <Code>K = 1</Code> ceiling), the optimiser was blocked from going further.
          Widen the bound and re-run.
        </li>
        <li>
          <strong>Compare with biology and literature.</strong> Compare <Code>Linf</Code> against
          your largest observed fish (<Code>Lmax</Code>), and compare <Code>phiL</Code> (φ′) against
          published values for the same species or genus (for example on FishBase, remembering to
          convert <Code>Linf</Code> to cm first). Check whether <Code>t_anchor</Code> makes rough
          sense relative to known spawning seasons and whether <Code>ts</Code> lines up with the
          warm or productive season.
        </li>
      </StepList>

      <SectionHeading id="linf-k-tradeoff">Why Linf and K trade off along a ridge</SectionHeading>
      <P>
        On almost every length-frequency dataset, the score surface forms a banana-shaped diagonal
        band running from small <Code>Linf</Code> with high <Code>K</Code> to large{" "}
        <Code>Linf</Code> with low <Code>K</Code>. Those pairs share nearly the same growth
        performance index (<Code>phiL = log10(K) + 2 × log10(Linf)</Code>).
      </P>

      <RidgeDiagram />

      <P>
        The reason is straightforward: young cohorts are abundant and anchor the steep early slope
        of the curve, whereas old fish approaching <Code>Linf</Code> are scarce and blur together.
        Without clear older peaks, the data determine the early growth speed (<Code>Linf × K</Code>)
        far better than they separate <Code>Linf</Code> from <Code>K</Code> individually.
      </P>
      <P>
        When you see a wide ridge, do not blindly pick whichever grid cell happens to sit 0.002
        higher in <Code>Rn</Code>. Narrow <Code>Linf</Code> using outside evidence: otolith or scale
        readings, tagging studies, a Powell-Wetherall plot (<Code>powell_wetherall</Code> in Python
        or R), or maximum length from unfished or lightly fished surveys.
      </P>

      <SectionHeading id="seasonal-vs-standard">
        Choosing between seasonal and standard VBGF
      </SectionHeading>
      <P>
        Enabling <Code>seasonalised</Code> adds two extra parameters (<Code>C</Code> and{" "}
        <Code>ts</Code>), which always gives the optimiser at least as much flexibility to match
        random bumps as the standard three-parameter model. There is no formal statistical test
        (like AIC) inside ELEFAN to penalise extra parameters, so judge seasonality carefully:
      </P>
      <DocTable
        caption="Comparing standard and seasonal VBGF fits"
        headers={["Observation", "Likely interpretation", "Suggested choice"]}
        rows={[
          [
            "alba: seasonal fit barely improves Rn over non-seasonal fit",
            "No strong seasonal growth arrest shows up in the 7 samples.",
            "Keep the simpler non-seasonal VBGF (3 parameters).",
          ],
          [
            "synLFQ4: seasonal fit jumps clearly in Rn and curves visibly flatten every winter across 2 years",
            "Cohorts visibly slow down at the same calendar season each year.",
            "Keep seasonal VBGF (5 parameters) and verify ts matches the local warm/productive season.",
          ],
          [
            "Only 4–6 noisy samples in one year; seasonal fit sets C ≈ 1.0 to dodge a single bad month",
            "Overfitting sampling noise rather than real seasonal biology.",
            "Prefer non-seasonal VBGF or collect more regular samples.",
          ],
        ]}
      />

      <SectionHeading id="known-limitations">Known limitations of ELEFAN</SectionHeading>
      <P>
        TropFishR&apos;s own vignette (<em>Using the TropFishR ELEFAN functions</em>) reports
        controlled simulations testing what ELEFAN can and cannot recover when true growth is known.
        Those findings apply identically to parrotfish:
      </P>
      <BulletList>
        <li>
          <strong>The highest Rn is rarely the exact true growth:</strong> in 23 of 24 simulated
          datasets, the true parameters scored lower than the highest <Code>Rn</Code> found by the
          optimiser. A better search algorithm cannot remove bias baked into the scoring objective
          itself.
        </li>
        <li>
          <strong>Sparse sampling produces harmonics:</strong> with quarterly samples of 200 fish,
          the highest-scoring curves often dropped <Code>K</Code> from true values of{" "}
          <Code>0.5</Code> or <Code>1.0</Code> down to <Code>0.08–0.26</Code>, threading across
          multiple cohorts instead of following one.
        </li>
        <li>
          <strong>Slow-growing species flatten the ridge:</strong> for a simulated slow stock (
          <Code>K = 0.2</Code>, <Code>Linf = 120</Code>), large fish overlapped without distinct
          peaks and top scores spread across <Code>Linf = 88–194</Code> and{" "}
          <Code>K = 0.04–0.34</Code>.
        </li>
        <li>
          <strong>MA alone can dominate the answer:</strong> in the same simulation,{" "}
          <Code>MA = 11</Code> recovered fast and medium growth on 0.5–1 cm bins while{" "}
          <Code>MA = 5</Code> missed <Code>K</Code> by roughly 90%. On the slow stock with 2 cm
          bins, the opposite happened: <Code>MA = 5</Code> stayed within 10% while{" "}
          <Code>MA = 11</Code> failed.
        </li>
        <li>
          <strong>Bootstrapping does not cure bias:</strong> <Code>ELEFAN_GA_boot</Code> and{" "}
          <Code>ELEFAN_SA_boot</Code> (available in Python and R) resample measured fish to show how
          noisy the data are, not how biased ELEFAN is. In the simulation, bootstrap intervals were
          either very wide or missed the true <Code>K</Code> altogether on sparse quarterly data.
        </li>
      </BulletList>

      <Callout tone="warning" title="Propagate uncertainty into stock status">
        Because downstream mortality (<Code>M</Code>, <Code>Z</Code>, <Code>F</Code>) and yield
        models depend heavily on <Code>Linf</Code> and <Code>K</Code>, test sensitivity with at
        least two plausible (<Code>Linf</Code>, <Code>K</Code>) pairs from the ridge rather than
        relying on a single point estimate.
      </Callout>

      <SectionHeading id="reporting-checklist">
        What to report in a paper or assessment
      </SectionHeading>
      <P>
        So a reviewer or colleague can audit and reproduce your analysis, record these items (all of
        them are included automatically in parrotfish&apos;s{" "}
        <DocLink ctx={ctx} slug="reproducibility-and-exports">
          Estimates and settings CSV
        </DocLink>
        ):
      </P>
      <BulletList>
        <li>
          Length type (total, fork, or standard), measurement unit, bin width, sample count, date
          span, total fish measured, and any excluded empty samples.
        </li>
        <li>
          Restructuring settings: <Code>MA</Code>, <Code>addl.sqrt</Code>, and resulting{" "}
          <Code>ASP</Code>.
        </li>
        <li>
          Fitting method (<Code>ELEFAN_GA</Code>, <Code>ELEFAN_SA</Code>, or <Code>ELEFAN</Code>),
          whether <Code>seasonalised</Code> was enabled, exact bounds (<Code>low_par</Code>,{" "}
          <Code>up_par</Code>) or grid ranges, optimiser settings (<Code>popSize</Code>,{" "}
          <Code>maxiter</Code>, <Code>run</Code>, etc.), how the run ended, and <Code>seed</Code>.
        </li>
        <li>
          Estimates (<Code>Linf</Code>, <Code>K</Code>, <Code>t_anchor</Code>, <Code>C</Code>,{" "}
          <Code>ts</Code>, <Code>phiL</Code>, <Code>Rn</Code>) alongside the number of seeds or
          sensitivity checks you compared.
        </li>
        <li>
          Software versions: parrotfish version, TropFishR commit (
          <Code>{ctx.tropfishrCommit}</Code>
          ), and citations for TropFishR and any empirical methods used.
        </li>
      </BulletList>
    </>
  ),
};
