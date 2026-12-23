// Fitting methods (/docs/fitting-methods/): ELEFAN_GA, ELEFAN_SA, ELEFAN (RSA & K-scan), bounds.

import {
  BulletList,
  Callout,
  Code,
  DocLink,
  DocShot,
  DocTable,
  P,
  SectionHeading,
  SubHeading,
} from "../components";
import type { DocPage } from "../types";

const SECTIONS = [
  { id: "which-method", title: "Which fitting method should I choose?" },
  { id: "search-bounds", title: "Setting search bounds (low_par and up_par)" },
  { id: "elefan-ga", title: "ELEFAN_GA (genetic algorithm)" },
  { id: "elefan-sa", title: "ELEFAN_SA (simulated annealing)" },
  { id: "elefan-rsa", title: "ELEFAN (response surface analysis & K-scan)" },
  { id: "stopping-and-session-runs", title: "Stopping early and comparing session runs" },
] as const;

export const fittingMethodsPage: DocPage = {
  slug: "fitting-methods",
  group: "Using the browser app",
  navTitle: "Fitting methods",
  title: "Fitting methods: ELEFAN_GA, ELEFAN_SA, and ELEFAN",
  metaTitle: "ELEFAN_GA, ELEFAN_SA & ELEFAN RSA guide — parrotfish documentation",
  description:
    "How to choose and configure ELEFAN_GA (genetic algorithm), ELEFAN_SA (simulated annealing), and ELEFAN (response surface analysis & K-scan) in parrotfish, including every TropFishR default, seed rule, and bound tip.",
  lead: "parrotfish runs all three of TropFishR's ELEFAN search methods inside a background Web Worker. Use ELEFAN to map the score surface, then refine continuously (including seasonal growth) with ELEFAN_GA or ELEFAN_SA.",
  sections: SECTIONS,
  render: (ctx) => (
    <>
      <SectionHeading id="which-method">Which fitting method should I choose?</SectionHeading>
      <P>
        All three methods maximise the exact same <Code>Rn</Code> score from{" "}
        <Code>lfqFitCurves</Code>, but they explore the parameter space differently:
      </P>
      <DocTable
        caption="Comparison of ELEFAN_GA, ELEFAN_SA, and ELEFAN"
        headers={["Method", "How it searches", "Fits C & ts?", "Random?", "Best use"]}
        rows={[
          [
            <Code key="m1">ELEFAN_GA</Code>,
            "Genetic algorithm (population of candidate curves evolving over generations)",
            "Yes (when seasonalised)",
            "Yes (seed)",
            "Recommended first optimiser. Fast, repeatable with a seed, handles 3 or 5 continuous parameters cleanly.",
          ],
          [
            <Code key="m2">ELEFAN_SA</Code>,
            "Simulated annealing (single trajectory cooling from high temperature to local refinement)",
            "Yes (when seasonalised)",
            "Yes (GenSA seed)",
            "Independent cross-check against ELEFAN_GA or reproducing a TropFishR ELEFAN_SA script.",
          ],
          [
            <Code key="m3">ELEFAN</Code>,
            "Grid search (Response Surface Analysis over Linf × K, or 1D K-scan at Linf_fix)",
            "No (C and ts fixed)",
            "No (deterministic)",
            "Visualising ridges, plateaus, and competing (Linf, K) combinations before narrowing bounds.",
          ],
        ]}
      />
      <P>
        A solid workflow for any new dataset is: run <Code>ELEFAN</Code> on a wide coarse grid first
        to inspect whether scores form a sharp peak or a diagonal ridge; pick sensible{" "}
        <Code>low_par</Code> and <Code>up_par</Code> bounds around the plausible region; then run{" "}
        <Code>ELEFAN_GA</Code> with three or more different seeds (and optionally compare with{" "}
        <Code>ELEFAN_SA</Code>) and keep the highest-<Code>Rn</Code> biologically sensible fit.
      </P>

      <SectionHeading id="search-bounds">Setting search bounds (low_par and up_par)</SectionHeading>
      <P>
        Both <Code>ELEFAN_GA</Code> and <Code>ELEFAN_SA</Code> search strictly inside the lower (
        <Code>low_par</Code>) and upper (<Code>up_par</Code>) bounds you set. By default, parrotfish
        fills in TropFishR&apos;s defaults:
      </P>
      <BulletList>
        <li>
          <Code>Linf</Code>: <Code>0.5 ×</Code> to <Code>1.5 ×</Code> the largest mid-length in your
          file.
        </li>
        <li>
          <Code>K</Code>: <Code>0.01</Code> to <Code>1</Code> per year.
        </li>
        <li>
          <Code>t_anchor</Code>, <Code>C</Code>, and <Code>ts</Code>: <Code>0</Code> to{" "}
          <Code>1</Code> (<Code>C</Code> and <Code>ts</Code> are shown and searched only when{" "}
          <Code>seasonalised</Code> is ticked).
        </li>
      </BulletList>
      <Callout tone="warning" title="Watch the default upper limit of K (1.0)">
        TropFishR&apos;s default upper bound <Code>K = 1</Code> is too low for many fast-growing
        tropical fish, shrimp, squid, and small clams (for example, <Code>alba</Code> fits best
        above <Code>K = 2</Code>). If an estimate finishes jammed against <Code>up_par</Code> or{" "}
        <Code>low_par</Code>, widen that bound and run again.
      </Callout>
      <P>
        For <Code>Linf</Code>, a reasonable starting interval brackets your largest observed fish
        (or a Powell-Wetherall estimate from{" "}
        <DocLink ctx={ctx} slug="python-and-api">
          parrotfish in Python
        </DocLink>
        ). Use <strong>Reset</strong> under the bounds table to restore TropFishR&apos;s defaults.
        Note that <Code>ELEFAN_SA</Code> requires every lower bound to be strictly less than its
        upper bound (<Code>low &lt; up</Code>), whereas <Code>ELEFAN_GA</Code> allows equality.
      </P>

      <SectionHeading id="elefan-ga">ELEFAN_GA (genetic algorithm)</SectionHeading>
      <P>
        <Code>ELEFAN_GA</Code> ports TropFishR&apos;s wrapper around R&apos;s <Code>GA::ga()</Code>{" "}
        (version 3.2.5). It creates a random population of candidate growth parameter vectors inside
        your bounds, scores each with <Code>Rn</Code>, keeps the top performers (elitism), mixes
        pairs of parents (crossover), and applies small random tweaks (mutation) each generation.
      </P>
      <DocTable
        caption="ELEFAN_GA settings and TropFishR defaults"
        headers={["Setting", "Default", "What it controls"]}
        rows={[
          [
            <Code key="g1">seasonalised</Code>,
            "Off",
            "Tick to search C and ts in addition to Linf, K, and t_anchor.",
          ],
          [
            <Code key="g2">popSize</Code>,
            <Code key="gd2">100</Code>,
            "Number of candidate solutions evaluated per generation. Higher values explore wide bounds better.",
          ],
          [
            <Code key="g3">maxiter</Code>,
            <Code key="gd3">200</Code>,
            "Maximum number of generations before stopping.",
          ],
          [
            <Code key="g4">run</Code>,
            <Code key="gd4">50</Code>,
            "Early-stop limit: stop if best Rn does not improve for this many consecutive generations. Set to 0 to disable.",
          ],
          [
            <Code key="g5">pmutation</Code>,
            <Code key="gd5">0.1</Code>,
            "Probability (0 to 1) of mutating an individual. Slightly higher values (e.g. 0.2) escape flat plateaus.",
          ],
          [
            <Code key="g6">pcrossover</Code>,
            <Code key="gd6">0.8</Code>,
            "Probability (0 to 1) of recombining two parent parameter sets.",
          ],
          [
            <Code key="g7">elitism</Code>,
            "auto",
            <>
              Number of best individuals copied unchanged into the next generation. Empty uses
              TropFishR&apos;s formula <Code>max(1, round(popSize × 0.05))</Code> with
              round-half-to-even.
            </>,
          ],
          [
            <Code key="g8">seed</Code>,
            "Random",
            "R integer seed (−2,147,483,647 to 2,147,483,647). Leaving it empty draws a new seed and writes it into the field so the run can be repeated.",
          ],
        ]}
      />

      <DocShot
        ctx={ctx}
        name="fit"
        alt="Progress panel of a finished ELEFAN_GA run showing generation 50 of 50, best and mean Rn lines rising and levelling off, no-gain counter, elapsed time, and seed 1111."
        caption={
          <>
            The <Code>ELEFAN_GA</Code> progress chart plots best <Code>Rn</Code> (solid line) and
            mean <Code>Rn</Code> (dashed line) per generation. If the best line is still climbing
            steeply at <Code>maxiter</Code>, increase <Code>maxiter</Code> or <Code>run</Code>.
          </>
        }
      />

      <P>
        In TropFishR&apos;s simulation tests, the current defaults (<Code>popSize = 100</Code>,{" "}
        <Code>maxiter = 200</Code>, <Code>run = 50</Code>) keeping the best of three seeds
        consistently outperformed the older defaults (<Code>popSize = 50</Code>,{" "}
        <Code>maxiter = 100</Code>) on noisy length-frequency datasets.
      </P>

      <SectionHeading id="elefan-sa">ELEFAN_SA (simulated annealing)</SectionHeading>
      <P>
        <Code>ELEFAN_SA</Code> ports TropFishR&apos;s wrapper around <Code>GenSA::GenSA()</Code>{" "}
        (version 1.1.15). Unlike a population search, it walks a single trajectory starting from{" "}
        <Code>init_par</Code>. Early on, when the artificial temperature is high, it occasionally
        accepts worse <Code>Rn</Code> values so it can climb out of local peaks; as temperature
        falls, it settles into local refinement.
      </P>
      <DocTable
        caption="ELEFAN_SA settings and TropFishR defaults"
        headers={["Setting", "Default", "What it controls"]}
        rows={[
          [
            <Code key="s1">init_par</Code>,
            <>
              <Code>Linf=50</Code>, <Code>K=0.5</Code>, <Code>t_anchor=0.5</Code>, <Code>C=0</Code>,{" "}
              <Code>ts=0</Code>
            </>,
            <>
              Starting point. TropFishR always defaults <Code>Linf</Code> to <Code>50</Code>{" "}
              regardless of your data size (on <Code>alba</Code>, 50 lies outside the default
              bounds). parrotfish warns you when a start sits outside its bounds, because GenSA
              applies a penalty, matching R.
            </>,
          ],
          [
            <Code key="s2">SA_time</Code>,
            <Code key="sd2">60 s</Code>,
            "Wall-clock time limit in seconds. Empty is R's NULL (no time limit).",
          ],
          [
            <Code key="s3">maxit</Code>,
            "empty (5000)",
            "Maximum temperature steps. Empty uses GenSA's default of 5,000 steps.",
          ],
          [
            <Code key="s4">nb.stop.improvement</Code>,
            "empty (never)",
            "Stop early after this many steps without improving the best Rn.",
          ],
          [
            <Code key="s5">SA_temp</Code>,
            <Code key="sd5">1e5</Code>,
            "Initial annealing temperature. Higher values make the early search roam more widely.",
          ],
          [
            <Code key="s6">seed</Code>,
            <Code key="sd6">100377</Code>,
            "GenSA's internal seed. R's GenSA 1.1.15 always hard-codes 100377 and ignores user seeds; other seeds work in parrotfish and Python only.",
          ],
        ]}
      />
      <Callout tone="note" title="Making ELEFAN_SA runs repeatable">
        A run stopped by <Code>SA_time</Code> finishes at different steps on different computers
        (and R checks CPU time while the browser checks wall-clock time). For reproducible runs
        across machines and R, clear <Code>SA_time</Code>, set a fixed <Code>maxit</Code> (for
        example <Code>200</Code> or <Code>500</Code>), and keep seed <Code>100377</Code>.
      </Callout>

      <SectionHeading id="elefan-rsa">
        ELEFAN (response surface analysis &amp; K-scan)
      </SectionHeading>
      <P>
        Classic <Code>ELEFAN</Code> evaluates every combination on a fixed grid of <Code>Linf</Code>{" "}
        and <Code>K</Code> (or a 1D <strong>K-scan</strong> at one fixed <Code>Linf_fix</Code>). It
        uses no random numbers: the same settings always return the exact same surface and
        estimates.
      </P>
      <DocTable
        caption="ELEFAN grid and t_anchor settings"
        headers={["Setting", "Default", "What it controls"]}
        rows={[
          [
            <Code key="r1">Linf_range</Code>,
            "Last mid-length −5 to +5, step 1",
            <>
              Evenly spaced sequence (<Code>seq(from, to, length.out = steps)</Code>). Left empty,
              parrotfish uses TropFishR&apos;s default shown as placeholders.
            </>,
          ],
          [
            <Code key="r2">K_range</Code>,
            "0.1 to 10, 100 steps",
            <>
              Always spaced evenly on a logarithmic scale (
              <Code>exp(seq(log(from), log(to), length.out = steps))</Code>). Both ends must be
              strictly above 0.
            </>,
          ],
          [
            <Code key="r3">Linf_fix</Code>,
            "— (K-scan mode)",
            "Fixes one Linf value and plots Rn as a line over K instead of a 2D heatmap.",
          ],
          [
            <Code key="r4">method</Code>,
            <Code key="rd4">optimise</Code>,
            <>
              How <Code>t_anchor</Code> is found in each cell: <Code>optimise</Code> searches for
              the best <Code>t_anchor</Code> in every cell (slower, thorough); <Code>cross</Code>{" "}
              forces curves through one prominent peak bin (<Code>cross.max</Code> for the highest
              score, or a chosen <Code>cross.date</Code> and <Code>cross.midLength</Code>), which is
              much faster for wide grids.
            </>,
          ],
          [
            <>
              <Code>C</Code>, <Code>ts</Code>
            </>,
            <Code key="rd5">0, 0</Code>,
            "Fixed for the entire grid; ELEFAN does not optimise seasonality automatically.",
          ],
        ]}
      />
      <P>
        The browser app enforces a limit of <Code>1,000,000</Code> cells per run (a 30 × 30 grid has
        900 cells; TropFishR&apos;s default 11 × 100 grid has 1,100 cells). The score table under
        the plot renders directly for grids up to 20,000 cells; larger grids export cleanly through{" "}
        <strong>Score surface (CSV)</strong>.
      </P>

      <SubHeading>Inspecting individual cells on the score surface</SubHeading>
      <P>
        The score surface uses the colour-blind-safe viridis palette from 0 to <Code>RnMax</Code>,
        with <Code>K</Code> on a log axis. A cross (<strong>✕</strong>) marks the highest-scoring
        cell. Click any cell (or click a point on a K-scan, or focus the score table and move with
        arrow keys then press Enter) to mark it with a diamond (<strong>◇</strong>) and draw its
        growth curves under <strong>Data and curves</strong>.
      </P>
      <P>
        Choosing a cell is a visual inspection only: the estimates column, exports, R/Python calls,
        and session run list remain those of the best cell. Click{" "}
        <strong>Back to the best cell</strong> (or click the best cell again) to clear your
        selection.
      </P>

      <SectionHeading id="stopping-and-session-runs">
        Stopping early and comparing session runs
      </SectionHeading>
      <P>
        While any fit runs, sections 2, 3, and 4 lock as read-only and the progress panel shows a{" "}
        <strong>Stop</strong> button (also bound to <Code>Escape</Code>; if the Help drawer is open,{" "}
        <Code>Escape</Code> closes Help without stopping the fit). Stopping keeps the best result
        computed so far and offers <strong>Keep</strong> or <strong>Discard</strong>:
      </P>
      <BulletList>
        <li>
          Stopping <Code>ELEFAN_GA</Code> at generation <Code>g</Code> produces the exact same
          result as running with <Code>maxiter = g</Code>; exported R/Python calls and JSON record{" "}
          <Code>maxiter = g</Code>.
        </li>
        <li>
          Stopping <Code>ELEFAN_SA</Code> after temperature step <Code>k</Code> produces the exact
          same result as <Code>maxit = k + 1</Code> with <Code>SA_time = NULL</Code>.
        </li>
        <li>
          Stopping <Code>ELEFAN</Code> after <Code>k</Code> of <Code>n</Code> cells leaves unscored
          cells blank (<Code>NA</Code> in the CSV) and returns the best scored cell. R cannot stop{" "}
          <Code>ELEFAN</Code> midway, so the R call scores the whole grid while the Python call
          includes a <Code>progress</Code> callback stopping at cell <Code>k</Code>.
        </li>
      </BulletList>
      <P>
        Every completed or kept run stays in the session run list at the bottom of the right-hand
        column (in memory only; loading different data clears the list). Click any row to view its
        curves, estimates, exports, and calls.
      </P>
    </>
  ),
};
