// Reproducibility, exports, privacy, and R parity (/docs/reproducibility-and-exports/).

import {
  BulletList,
  Callout,
  Code,
  CodeBlock,
  DocShot,
  DocTable,
  P,
  SectionHeading,
} from "../components";
import type { DocPage } from "../types";

const SECTIONS = [
  { id: "exports", title: "Every export file explained" },
  { id: "reloading-settings", title: "Saving and reloading settings (JSON)" },
  { id: "repeat-in-r-and-python", title: "Repeating browser runs in R and Python" },
  { id: "when-r-differs", title: "When R gives different numbers" },
  { id: "privacy-and-security", title: "Privacy, local execution, and CSP" },
  { id: "citing", title: "How to cite parrotfish and TropFishR" },
] as const;

const INSTALL_PINNED_R = `install.packages("remotes")
remotes::install_github("tokami/TropFishR", ref = "f64e2c1d7524df498ace0eaf46c34b324242761a")
library(TropFishR)`;

export const reproducibilityPage: DocPage = {
  slug: "reproducibility-and-exports",
  group: "Using the browser app",
  navTitle: "Reproducibility & exports",
  title: "Reproducibility, exports, and privacy",
  metaTitle: "Exports, R parity & privacy — parrotfish documentation",
  description:
    "Reference for parrotfish CSV, JSON, SVG, PNG, and score_mat exports, reproducing browser fits in R (TropFishR) and Python, exact R-parity exceptions, privacy guarantees, and citations.",
  lead: "Every finished fit keeps the exact seed, data fingerprint, settings, and versions needed to repeat the result months later in the browser, Python, or R, without rounding values or uploading data.",
  sections: SECTIONS,
  render: (ctx) => (
    <>
      <SectionHeading id="exports">Every export file explained</SectionHeading>
      <P>
        On screen, estimates follow fixed decimal rounding for clean reading (<Code>Linf</Code> to 2
        decimals, <Code>K</Code> and <Code>Rn</Code> to 3). In exports, numbers are written at full
        double precision (the shortest decimal string that parses back to the exact same IEEE 754
        floating-point number in R, Python, and JavaScript), with an ASCII hyphen minus sign.
      </P>

      <DocShot
        ctx={ctx}
        name="report"
        alt="The right-hand estimates panel showing export buttons for Estimates and settings CSV, Settings JSON, Plot SVG, and the copyable Run it in R call with Python copy link."
        caption={
          <>
            The export controls beside a finished fit. Clicking <strong>Copy</strong> grabs the
            exact TropFishR call; the <strong>copy</strong> link below it copies the matching Python
            script.
          </>
        }
      />

      <DocTable
        caption="Files exported by the parrotfish browser app"
        headers={["Export button", "Filename pattern", "Contents"]}
        rows={[
          [
            "Estimates and settings (CSV)",
            <Code key="f1">
              parrotfish-&lt;data&gt;-&lt;method&gt;[-seed&lt;s&gt;][-stopped&lt;k&gt;].csv
            </Code>,
            <>
              Two-column <Code>name,value</Code> table: method, how the fit ended (
              <Code>result</Code>
              ), <Code>Linf</Code>, <Code>K</Code>, <Code>t_anchor</Code> (plus <Code>C</Code>,{" "}
              <Code>ts</Code> when seasonal), <Code>phiL</Code>, <Code>Rn</Code>,{" "}
              <Code>ncohort</Code>, <Code>agemax</Code>, generations or steps/evaluations,{" "}
              <Code>seed</Code> (omitted for <Code>ELEFAN</Code>), <Code>data_file</Code>,{" "}
              <Code>data_example</Code>, <Code>data_sha256</Code>, <Code>samples_left_out</Code>,{" "}
              <Code>length_unit</Code>, <Code>MA</Code>, <Code>addl.sqrt</Code>, bounds/grid,
              optimiser settings, <Code>parrotfish_version</Code>, <Code>tropfishr_commit</Code>,{" "}
              <Code>GA_version</Code> (3.2.5) or <Code>GenSA_version</Code> (1.1.15), and ISO export
              timestamp.
            </>,
          ],
          [
            "Settings (JSON)",
            <Code key="f2">...-settings.json</Code>,
            <>
              Portable settings snapshot (<Code>format: &quot;parrotfish settings&quot;</Code>,{" "}
              <Code>version: 1</Code>) using R argument names, plus data filename and SHA-256 hash.
              Reloads directly into sections 2 and 4.
            </>,
          ],
          [
            "Score surface (CSV) — ELEFAN only",
            <Code key="f3">...-score_mat.csv</Code>,
            <>
              Full <Code>score_mat</Code> matrix: rows are <Code>K</Code> (2-decimal names, matching
              R), columns are <Code>Linf</Code>, unscored cells in a stopped run are <Code>NA</Code>
              . Also available under the surface table.
            </>,
          ],
          [
            "Plot (SVG) & toolbar PNG",
            <Code key="f4">parrotfish-&lt;data&gt;-&lt;show&gt;-&lt;style&gt;.png/.svg</Code>,
            "Vector SVG or 2× raster PNG of the plot currently on screen (data/curves or score surface/K-scan) in your active light or dark theme.",
          ],
          [
            "Plot Table CSV",
            <Code key="f5">parrotfish-&lt;data&gt;-&lt;show&gt;.csv</Code>,
            "Opens via the Table button in the plot toolbar. Exports the exact matrix of raw counts or restructured scores drawn on the chart.",
          ],
        ]}
      />

      <P>
        Notice <Code>data_sha256</Code> in both the CSV and JSON exports. It is computed locally
        using the browser&apos;s Web Crypto API (<Code>crypto.subtle.digest</Code>) over your raw
        file bytes (or UTF-8 text for bundled examples). If you reload a settings JSON later on a
        modified version of your CSV, parrotfish warns you that the SHA-256 differs. (When served
        over plain HTTP on a non-localhost address without Web Crypto, <Code>data_sha256</Code> is{" "}
        <Code>NA</Code>.)
      </P>

      <SectionHeading id="reloading-settings">Saving and reloading settings (JSON)</SectionHeading>
      <P>
        To archive a run&apos;s configuration or share settings with a colleague without sharing a
        confidential catch file, export <strong>Settings (JSON)</strong>. Anyone can open their own
        copy of the CSV, expand <strong>4 Fit</strong>, and click{" "}
        <strong>Load settings (JSON)</strong> to populate <Code>MA</Code>, <Code>addl.sqrt</Code>,
        the method, bounds or grid, optimiser parameters, and seed.
      </P>

      <SectionHeading id="repeat-in-r-and-python">
        Repeating browser runs in R and Python
      </SectionHeading>
      <P>
        Under <strong>Run it in R</strong>, parrotfish generates a self-contained TropFishR script:
        it loads the example via <Code>data()</Code> or reads your CSV via{" "}
        <Code>read.csv(..., check.names = FALSE)</Code>, drops any excluded empty samples, and calls{" "}
        <Code>ELEFAN_GA</Code>, <Code>ELEFAN_SA</Code>, or <Code>ELEFAN</Code> with the exact
        arguments used. For <Code>ELEFAN</Code>, it prints R&apos;s <Code>seq(...)</Code> and{" "}
        <Code>exp(seq(log(...)))</Code> formulas verbatim; the Python call uses{" "}
        <Code>parrotfish.elefan.grid(...)</Code> instead of <Code>numpy.linspace</Code> so the
        floating-point grid matches R bit for bit.
      </P>
      <P>
        parrotfish tracks TropFishR&apos;s development branch on GitHub at commit{" "}
        <Code>{ctx.tropfishrCommit}</Code>, not the older CRAN release. To reproduce results exactly
        in R, install that pinned commit:
      </P>
      <CodeBlock
        lang="r"
        label="Install the pinned TropFishR commit in R"
        code={INSTALL_PINNED_R}
      />

      <SectionHeading id="when-r-differs">When R gives different numbers</SectionHeading>
      <P>
        In parrotfish&apos;s automated parity test suite (comparing Rust, Python, and WebAssembly
        against R in Docker on Linux x86_64), restructured scores, curve scores, and estimates of
        all three ELEFAN methods match R to the last bit. There are exactly three situations where a
        browser run will not match R&apos;s generated script, and parrotfish labels each one
        directly below the R code:
      </P>
      <BulletList>
        <li>
          <strong>
            <Code>ELEFAN_SA</Code> ended by <Code>SA_time</Code>:
          </strong>{" "}
          R checks CPU time while the browser checks wall-clock time, so different machines stop at
          different steps. Clear <Code>SA_time</Code> and set a fixed <Code>maxit</Code> to repeat a
          run. (If a run finished before <Code>SA_time</Code> or was stopped by hand, parrotfish
          writes <Code>SA_time = NULL</Code> and <Code>maxit = k + 1</Code> so R matches it.)
        </li>
        <li>
          <strong>
            <Code>ELEFAN_SA</Code> with a seed other than <Code>100377</Code>:
          </strong>{" "}
          R&apos;s <Code>GenSA</Code> 1.1.15 ignores user seeds and always uses <Code>100377</Code>.
          parrotfish and Python accept custom seeds, so use the Python call to reproduce non-default
          SA seeds.
        </li>
        <li>
          <strong>
            <Code>ELEFAN</Code> stopped early:
          </strong>{" "}
          R has no way to halt a grid search midway, so the R call scores every cell. The Python
          call includes a <Code>progress</Code> callback that stops at the exact same cell count.
        </li>
      </BulletList>
      <P>
        A small number of downstream Python/Rust functions (for example, certain Thompson and Bell
        yields and 33 VBGF lengths on macOS ARM math libraries) differ in the last few bits; every
        single measured difference is catalogued in{" "}
        <a
          className="underline hover:text-accent-hover"
          href="https://github.com/geoffwalmsley/parrotfish/blob/main/TECHNICAL.md"
        >
          TECHNICAL.md
        </a>
        .
      </P>

      <SectionHeading id="privacy-and-security">Privacy, local execution, and CSP</SectionHeading>
      <P>
        Fisheries catch logs and survey sheets are often confidential or embargoed by national
        agencies. parrotfish is built so your data never leaves the browser tab:
      </P>
      <BulletList>
        <li>
          All parsing, restructuring, curve scoring, fitting, SHA-256 hashing, and CSV/JSON/SVG/PNG
          generation happen locally inside your browser using WebAssembly and Web Workers.
        </li>
        <li>
          There is no server-side database, no file upload, no cookies, no user accounts, and no
          third-party fonts, scripts, or analytics.
        </li>
        <li>
          The strict <Code>Content-Security-Policy</Code> header sets{" "}
          <Code>connect-src &apos;self&apos;</Code>, <Code>default-src &apos;self&apos;</Code>,{" "}
          <Code>worker-src &apos;self&apos;</Code>, and{" "}
          <Code>frame-ancestors &apos;none&apos;</Code>, enforced both as a meta tag and as an HTTP
          response header.
        </li>
        <li>
          The only value written to browser storage is <Code>parrotfish-theme</Code> (
          <Code>&quot;light&quot;</Code> or <Code>&quot;dark&quot;</Code>) when you toggle the
          theme. Closing the tab discards all loaded data and session runs.
        </li>
      </BulletList>

      <Callout tone="tip" title="Checking offline behaviour yourself">
        Open your browser&apos;s Developer Tools, select the Network tab, load a CSV, and run a fit.
        You will see zero outgoing requests carrying file data and zero requests to other domains.
      </Callout>

      <SectionHeading id="citing">How to cite parrotfish and TropFishR</SectionHeading>
      <P>
        parrotfish is a derivative work of TropFishR, licensed under <Code>GPL-3.0-only</Code>. If
        you publish results produced with parrotfish, please cite TropFishR (and Taylor &amp;
        Mildenberger 2017 when using <Code>ELEFAN_GA</Code> or <Code>ELEFAN_SA</Code>):
      </P>
      <BulletList>
        <li>
          Mildenberger, T. K., Taylor, M. H., &amp; Wolff, M. (2017). TropFishR: an R package for
          fisheries analysis with length-frequency data. <em>Methods in Ecology and Evolution</em>,
          8(11), 1520–1527.{" "}
          <a
            className="underline hover:text-accent-hover"
            href="https://doi.org/10.1111/2041-210X.12791"
          >
            doi:10.1111/2041-210X.12791
          </a>
        </li>
        <li>
          Taylor, M. H., &amp; Mildenberger, T. K. (2017). Extending electronic length frequency
          analysis in R. <em>Fisheries Management and Ecology</em>, 24(4), 330–338.
        </li>
        <li>
          Pauly, D., &amp; David, N. (1981). ELEFAN I, a BASIC program for the objective extraction
          of growth parameters from length-frequency data. <em>Meeresforschung</em>, 28(4), 205–211.
        </li>
        <li>
          Gayanilo, F. C., Sparre, P., &amp; Pauly, D. (2005).{" "}
          <em>FAO-ICLARM Stock Assessment Tools II (FiSAT II): User&apos;s Guide</em>. FAO, Rome.
        </li>
      </BulletList>
      <P>
        You can also record the exact parrotfish version (<Code>{ctx.version}</Code>), TropFishR
        commit (<Code>{ctx.tropfishrCommitFull}</Code>), and repository link (
        <a
          className="underline hover:text-accent-hover"
          href="https://github.com/geoffwalmsley/parrotfish"
        >
          github.com/geoffwalmsley/parrotfish
        </a>
        ) in your methods section or supplementary materials.
      </P>
    </>
  ),
};
