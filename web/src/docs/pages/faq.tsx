// Frequently asked questions (/docs/faq/): 20 plain answers backed by FAQPage JSON-LD.

import { Code, DocLink, P, SectionHeading, SubHeading } from "../components";
import type { DocPage, FaqItem } from "../types";

const FAQ_GROUPS = [
  {
    id: "getting-started",
    title: "Getting started",
    items: [
      {
        id: "faq-what-is-parrotfish",
        question: "What is parrotfish?",
        answerText:
          "parrotfish is a free, open-source port of the R package TropFishR rewritten in Rust. It runs directly in your browser (via WebAssembly), from Python (pip install parrotfish), or from Rust, so you can perform length-based fish stock assessments without installing R.",
      },
      {
        id: "faq-need-r",
        question: "Do I need R, RStudio, or coding skills to use it?",
        answerText:
          "No. For ELEFAN growth estimation you only need a web browser and a CSV file of length-frequency counts. Exported results include the matching R and Python calls if you later want to script or verify the run.",
      },
      {
        id: "faq-free",
        question: "Is parrotfish free for academic, NGO, and government use?",
        answerText:
          "Yes. parrotfish is released under the GPL-3.0 licence, the same licence as TropFishR. Please cite TropFishR (Mildenberger, Taylor and Wolff 2017) if you publish results.",
      },
      {
        id: "faq-fisat-diff",
        question: "How does it compare with FiSAT II?",
        answerText:
          "parrotfish follows TropFishR, which implements the FiSAT II restructuring and scoring rules (Gayanilo 1997) while adding an adjustable moving average (MA), seasonalised optimisation (ELEFAN_GA and ELEFAN_SA), modern reproducibility with seeds, and full cross-platform support.",
      },
    ],
  },
  {
    id: "data-files",
    title: "Data and CSV files",
    items: [
      {
        id: "faq-single-fish",
        question: "My spreadsheet has one row per fish measured. Can I upload it?",
        answerText:
          "Not in the browser app yet. The Load page expects the wide format (mid-lengths down column 1, YYYY-MM-DD dates across row 1, counts inside). You can pivot it in Excel/LibreOffice or bin it with parrotfish.lfq_create in Python or TropFishR::lfqCreate in R.",
      },
      {
        id: "faq-excel-dates",
        question: "Why does parrotfish reject my header dates?",
        answerText:
          "Headers must use strict ISO format YYYY-MM-DD (such as 2024-01-15). Spreadsheets frequently rewrite dates to DD/MM/YYYY or Mon-YY on CSV export. Format the header cells as text or yyyy-mm-dd before saving.",
      },
      {
        id: "faq-european-csv",
        question: "My CSV uses semicolons and decimal commas. What should I do?",
        answerText:
          "parrotfish expects commas between columns and a period (dot) for decimals, with no thousands separators. Export from LibreOffice Calc with comma delimiter and UTF-8 encoding, or replace decimal commas with dots and semicolons with commas in a text editor.",
      },
      {
        id: "faq-empty-sample",
        question: "What should I do if one sampling date has no fish caught?",
        answerText:
          "TropFishR's lfqRestructure stops on an empty sample. On the check screen, click Leave out <date> beside the warning. Your file is never altered, and every export records which columns were skipped.",
      },
      {
        id: "faq-sample-size",
        question: "How many fish and sampling dates do I need?",
        answerText:
          "Roughly 50 or more fish per month across a full year (ideally 12 or more regular samples, or multiple years) is a common starting target. Larger samples (hundreds per month) covering small young fish down near 25% of Linf produce much clearer cohorts.",
      },
    ],
  },
  {
    id: "methods-settings",
    title: "Settings and methods",
    items: [
      {
        id: "faq-choose-ma",
        question: "How do I pick the moving average (MA)?",
        answerText:
          "Pick an odd number roughly equal to the number of length bins spanned by the youngest (narrowest) clear cohort peak. Start with 5 (TropFishR's default) and compare neighbours such as 7, 9, or 11; on finely binned data like synLFQ4, MA = 11 works much better than 5.",
      },
      {
        id: "faq-ga-vs-sa",
        question: "Should I use ELEFAN_GA, ELEFAN_SA, or ELEFAN?",
        answerText:
          "Start with ELEFAN to view the 2D Linf × K score surface and spot ridges or plateaus. Then run ELEFAN_GA with three or more different seeds inside sensible bounds (it is fast and repeatable). Use ELEFAN_SA as an independent check or to mirror an R ELEFAN_SA workflow.",
      },
      {
        id: "faq-k-hit-one",
        question: "Why did my fitted K stop right at 1.000?",
        answerText:
          "TropFishR's default upper bound for K is 1.0 per year, which is too low for fast-growing tropical fish, shrimp, squid, and small clams. Increase up_par for K (for example to 3, 4, or 5) and run the fit again.",
      },
      {
        id: "faq-addl-sqrt",
        question: "When should I tick addl.sqrt?",
        answerText:
          "Leave addl.sqrt off by default when most non-zero bins hold plenty of fish. Turn it on when many length bins have low counts (under 10 fish) so isolated counts of 1 or 2 do not produce exaggerated peaks.",
      },
      {
        id: "faq-sa-repeat",
        question: "Why does ELEFAN_SA give slightly different answers when repeated?",
        answerText:
          "By default, SA_time stops the search after 60 seconds, which reaches a different step count on faster or slower computers. Clear SA_time, set a fixed maxit (such as 200 or 500), and keep seed 100377 to reproduce runs identically across machines and R.",
      },
    ],
  },
  {
    id: "results-accuracy",
    title: "Results and accuracy",
    items: [
      {
        id: "faq-compare-rn",
        question: "Can I compare Rn between runs with different MA values?",
        answerText:
          "No. Changing MA or addl.sqrt changes the restructured scores and the denominator ASP. Compare Rn only across runs made with the exact same data, MA, and addl.sqrt.",
      },
      {
        id: "faq-rn-low",
        question: "My best Rn is 0.35. Is that a bad fit?",
        answerText:
          "Not necessarily. Because Rn = 10^(ESP / ASP) / 10, a score of 0.1 is neutral (ESP = 0), and noisy real-world datasets typically land between 0.2 and 0.6. Judge a fit visually on the cohort peaks, check multi-seed agreement, and compare phiL and Linf with known biology.",
      },
      {
        id: "faq-missing-t0",
        question: "Why does parrotfish report t_anchor instead of t0?",
        answerText:
          "Length-frequency data has no absolute ages, so ELEFAN cannot estimate t0 (theoretical age at length 0). Instead, t_anchor gives the fraction of a calendar year (0 to 1) when repeating growth curves cross length 0. Traditional downstream methods like catchCurve and YPR are not sensitive to t0.",
      },
      {
        id: "faq-negative-left",
        question: "Why do positive bars point to the left of the date line?",
        answerText:
          "That matches TropFishR's plot.lfq convention. Positive peaks are filled bars to the left of each sample date; negative troughs are hollow outlined bars to the right. Filled versus hollow shapes keep sign readable in dark mode, greyscale printing, and with colour blindness.",
      },
    ],
  },
  {
    id: "privacy-beyond",
    title: "Privacy, R parity, and further analyses",
    items: [
      {
        id: "faq-privacy",
        question: "Is my data uploaded anywhere?",
        answerText:
          "No. Everything runs locally in your browser via WebAssembly and Web Workers. There is no server upload, no analytics, and no third-party requests. Closing the tab discards your data; only your light/dark theme preference is saved in localStorage.",
      },
      {
        id: "faq-downstream",
        question: "How do I run natural mortality, catch curves, VPA, or YPR next?",
        answerText:
          "Those methods are not in the browser workspace yet, but they are already built and tested against TropFishR in the Python package (pip install parrotfish) and WebAssembly library. See the Python, WASM & Rust APIs page for ready-to-run examples.",
      },
    ],
  },
] as const;

const ALL_FAQ_ITEMS: readonly FaqItem[] = FAQ_GROUPS.flatMap((group) =>
  group.items.map((item) => ({ question: item.question, answerText: item.answerText })),
);

const SECTIONS = FAQ_GROUPS.map((group) => ({ id: group.id, title: group.title }));

export const faqPage: DocPage = {
  slug: "faq",
  group: "Reference & code",
  navTitle: "FAQ",
  title: "Frequently asked questions",
  metaTitle: "FAQ — parrotfish documentation",
  description:
    "Answers to 20 common questions about parrotfish, ELEFAN, TropFishR parity, CSV formatting, MA selection, K bounds, t_anchor, privacy, and running mortality or VPA analyses.",
  lead: "Direct answers to the questions users ask most often when loading data, choosing ELEFAN settings, checking fits, and moving results into R or Python.",
  sections: SECTIONS,
  faqItems: ALL_FAQ_ITEMS,
  render: (ctx) => (
    <>
      {FAQ_GROUPS.map((group) => (
        <section key={group.id} aria-labelledby={group.id}>
          <SectionHeading id={group.id}>{group.title}</SectionHeading>
          {group.items.map((item) => (
            <div key={item.id} className="mt-4">
              <SubHeading id={item.id}>{item.question}</SubHeading>
              <P>{item.answerText}</P>
            </div>
          ))}
        </section>
      ))}
      <P>
        Still stuck? Check the exact parser messages in{" "}
        <DocLink ctx={ctx} slug="data-format" hash="error-messages">
          Data format &amp; CSV prep
        </DocLink>
        , look up unfamiliar symbols in the{" "}
        <DocLink ctx={ctx} slug="glossary">
          Glossary
        </DocLink>
        , or open an issue on{" "}
        <a
          className="underline hover:text-accent-hover"
          href="https://github.com/geoffwalmsley/parrotfish/issues"
        >
          GitHub
        </a>{" "}
        with the error text and a minimal example. Notice that parrotfish follows TropFishR commit{" "}
        <Code>{ctx.tropfishrCommit}</Code> closely, so comparing against the pinned commit helps
        diagnose any R mismatch quickly.
      </P>
    </>
  ),
};
