// Documentation home (/docs/): task-based finder and complete index of all guides.

import { BulletList, Code, DocLink, DocTable, P, RName, SectionHeading } from "../components";
import type { DocPage, DocRenderContext } from "../types";

const SECTIONS = [
  { id: "find-a-guide", title: "Find the guide you need" },
  { id: "browser-and-libraries", title: "Browser app vs. Python and WebAssembly" },
  { id: "all-pages", title: "All documentation pages" },
] as const;

function GuideCard({
  ctx,
  slug,
  question,
  title,
  summary,
}: {
  ctx: DocRenderContext;
  slug: string;
  question: string;
  title: string;
  summary: string;
}) {
  return (
    <li className="flex flex-col rounded-panel border border-border bg-surface p-4">
      <p className="m-0 text-xs text-text-muted">{question}</p>
      <h3 className="m-0 mt-1 text-md">
        <a
          className="text-accent no-underline hover:text-accent-hover hover:underline"
          href={ctx.docsHref(slug)}
        >
          {title}
        </a>
      </h3>
      <p className="m-0 mt-1.5 text-sm leading-relaxed text-text-muted">{summary}</p>
    </li>
  );
}

export const docsHomePage: DocPage = {
  slug: "",
  group: "Start here",
  navTitle: "Documentation home",
  title: "parrotfish documentation",
  metaTitle: "Documentation — parrotfish",
  description:
    "Plain-English guides for length-based fish stock assessment with parrotfish and TropFishR: CSV preparation, ELEFAN, ELEFAN_GA, ELEFAN_SA, VBGF parameters, Python API, glossary, and FAQ.",
  lead: "Learn how to estimate fish growth from length-frequency data in your browser, check whether the fitted curves make biological sense, repeat runs in R or Python, and run the rest of the TropFishR stock assessment workflow.",
  sections: SECTIONS,
  render: (ctx) => (
    <>
      <P>
        parrotfish is a Rust port of the length-based stock assessment package{" "}
        <a className="underline hover:text-accent-hover" href="https://github.com/tokami/TropFishR">
          TropFishR
        </a>
        . Every calculation is tested against TropFishR&apos;s own output at commit{" "}
        <Code>{ctx.tropfishrCommit}</Code>, so numbers from the browser app, Python package, and R
        agree to the last digit on nearly every case. You do not need to install R or write code to
        run ELEFAN growth fitting on your own data.
      </P>

      <SectionHeading id="find-a-guide">Find the guide you need</SectionHeading>
      <P>
        If this is your first time working with length-frequency data, start with{" "}
        <DocLink ctx={ctx} slug="getting-started">
          Getting started
        </DocLink>{" "}
        and open the built-in <Code>synLFQ4</Code> demo. Otherwise jump directly to the question you
        are trying to answer:
      </P>

      <ul className="m-0 my-5 grid list-none gap-3 p-0 sm:grid-cols-2">
        <GuideCard
          ctx={ctx}
          slug="getting-started"
          question="New to ELEFAN or parrotfish?"
          title="Getting started"
          summary="What length-based growth estimation does, how the four workspace steps fit together, and a walkthrough using synLFQ4 and alba."
        />
        <GuideCard
          ctx={ctx}
          slug="data-format"
          question="File will not load, or starting in Excel?"
          title="Data format & CSV prep"
          summary="The exact wide CSV layout, fixing spreadsheet dates and decimal marks, every parser error message, and converting single-fish measurements."
        />
        <GuideCard
          ctx={ctx}
          slug="restructuring"
          question="What should MA and addl.sqrt be?"
          title="Data restructuring"
          summary="How lfqRestructure turns raw length counts into peak and trough scores, picking an odd MA, and reading the workspace plots."
        />
        <GuideCard
          ctx={ctx}
          slug="growth-curves"
          question="What do Linf, K, t_anchor, C, and Rn mean?"
          title="Growth curves & scoring"
          summary="Plain explanations of the standard and seasonal von Bertalanffy models, typical parameter ranges, φ′, ASP, ESP, and Rn."
        />
        <GuideCard
          ctx={ctx}
          slug="fitting-methods"
          question="ELEFAN_GA, ELEFAN_SA, or grid search?"
          title="Fitting methods"
          summary="Side-by-side comparison of genetic algorithm, simulated annealing, response surface analysis, K-scan, bounds, and seeds."
        />
        <GuideCard
          ctx={ctx}
          slug="interpreting-results"
          question="Can I trust these estimates?"
          title="Interpreting results"
          summary="Five checks before accepting a fit, the Linf–K ridge trade-off, seasonal vs. non-seasonal curves, and known ELEFAN limits."
        />
        <GuideCard
          ctx={ctx}
          slug="reproducibility-and-exports"
          question="How do I cite, save, or repeat a run in R?"
          title="Reproducibility & exports"
          summary="Every CSV and JSON export field, reloading settings, reproducing browser runs in TropFishR or Python, and local privacy guarantees."
        />
        <GuideCard
          ctx={ctx}
          slug="python-and-api"
          question="Need M, catch curves, VPA, or YPR?"
          title="Python, WASM & Rust APIs"
          summary="Working code for mortality (M_empirical, catchCurve), selectivity, VPA, raising landings, Thompson and Bell, surplus production, and bootstrap."
        />
      </ul>

      <SectionHeading id="browser-and-libraries">
        Browser app vs. Python and WebAssembly
      </SectionHeading>
      <P>
        The browser app focuses on preparing and checking length-frequency data, restructuring it,
        drawing growth curves, and running the three ELEFAN fitting methods. The underlying Rust
        library and its Python (<Code>pip install parrotfish</Code>) and WebAssembly bindings
        already cover many more TropFishR functions.
      </P>

      <DocTable
        caption="Features available in the browser app compared with Python and WebAssembly"
        headers={["Task", "TropFishR functions", "Browser app", "Python / WASM"]}
        rows={[
          [
            "Wide CSV input & data checks",
            <RName key="r">lfq</RName>,
            "Yes (local, in memory)",
            "Yes",
          ],
          [
            "Convert individual fish lengths & re-bin",
            <>
              <RName>lfqCreate</RName>, <RName>lfqModify</RName>
            </>,
            "Not yet",
            "Yes",
          ],
          [
            "Restructure frequencies & score curves",
            <>
              <RName>lfqRestructure</RName>, <RName>lfqFitCurves</RName>, <RName>VBGF</RName>
            </>,
            "Yes (live preview)",
            "Yes",
          ],
          [
            "Fit growth parameters",
            <>
              <RName>ELEFAN</RName>, <RName>ELEFAN_GA</RName>, <RName>ELEFAN_SA</RName>
            </>,
            "Yes (in Web Worker)",
            "Yes",
          ],
          [
            "Bootstrapped growth uncertainty",
            <>
              <RName>lfqResample</RName>, <RName>ELEFAN_GA_boot</RName>,{" "}
              <RName>ELEFAN_SA_boot</RName>
            </>,
            "Not yet",
            "Yes",
          ],
          [
            "Natural & total mortality",
            <>
              <RName>M_empirical</RName>, <RName>MstochThen</RName>, <RName>catchCurve</RName>,{" "}
              <RName>Z_BevertonHolt</RName>, <RName>Z_CPUE</RName>, <RName>powell_wetherall</RName>
            </>,
            "Not yet",
            "Yes",
          ],
          [
            "Gear selectivity",
            <>
              <RName>select_ogive</RName>, <RName>select</RName>
            </>,
            "Not yet",
            "Yes",
          ],
          [
            "Raise samples & cohort/VPA analysis",
            <>
              <RName>lfqRaise</RName>, <RName>VPA</RName>
            </>,
            "Not yet",
            "Yes",
          ],
          [
            "Yield per recruit & surplus production",
            <>
              <RName>predict_mod</RName>, <RName>prod_mod</RName>
            </>,
            "Not yet",
            "Yes",
          ],
        ]}
      />

      <SectionHeading id="all-pages">All documentation pages</SectionHeading>
      <P>
        Looking up a single term or checking a quick question? These two reference pages collect
        short answers across the whole workflow:
      </P>
      <BulletList>
        <li>
          <DocLink ctx={ctx} slug="glossary">
            Glossary
          </DocLink>{" "}
          defines fisheries stock assessment terms, growth symbols, mortality rates, and TropFishR
          function names from A to Z.
        </li>
        <li>
          <DocLink ctx={ctx} slug="faq">
            FAQ
          </DocLink>{" "}
          answers common practical questions about sample size, CSV errors, moving averages,
          seasonal growth, privacy, R parity, and next steps after fitting.
        </li>
      </BulletList>
      <P>
        For line-by-line porting notes, floating-point comparisons, and the exact list of R quirks
        reproduced on purpose, see{" "}
        <a
          className="underline hover:text-accent-hover"
          href="https://github.com/geoffwalmsley/parrotfish/blob/main/TECHNICAL.md"
        >
          TECHNICAL.md on GitHub
        </a>
        .
      </P>
    </>
  ),
};
