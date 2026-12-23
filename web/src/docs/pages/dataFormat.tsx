// Data format & CSV preparation (/docs/data-format/).

import {
  BulletList,
  Callout,
  Code,
  CodeBlock,
  DocLink,
  DocTable,
  P,
  SectionHeading,
  SubHeading,
} from "../components";
import type { DocPage } from "../types";

const SECTIONS = [
  { id: "measuring-fish", title: "Measuring fish consistently" },
  { id: "wide-csv-layout", title: "The wide CSV format" },
  { id: "bin-widths-mid-lengths", title: "Bin widths and mid-lengths" },
  { id: "spreadsheet-tips", title: "Preparing files in Excel, Sheets, or Calc" },
  { id: "data-check-screen", title: "Understanding the check screen" },
  { id: "error-messages", title: "Parser error messages and fixes" },
  { id: "individual-measurements", title: "Converting individual fish measurements" },
  { id: "sampling-guidelines", title: "Sampling guidelines and multi-year files" },
] as const;

const WIDE_EXAMPLE = `length,2024-01-15,2024-02-15,2024-03-15
10.5,0,3,1
11.5,2,NA,5
12.5,8,14,9
13.5,12,11,`;

const LONG_TO_WIDE_PY = `import parrotfish

# CSV columns: date,length (and optional frequency)
measurements = parrotfish.read_measurements_csv("measurements.csv")
lfq = parrotfish.lfq_create(
    measurements["lengths"],
    measurements["dates"],
    measurements["frequencies"],
    bin_size=1.0,
    length_unit="cm",
    aggregate_dates=True,
)
print(lfq)  # LfqData(... length classes ..., ... samples ...)`;

const LONG_TO_WIDE_R = `library(TropFishR)

df <- read.csv("measurements.csv")
df$date <- as.Date(df$date, format = "%Y-%m-%d")
lfq <- lfqCreate(df, Lname = "length", Dname = "date", Fname = "frequency",
                 bin_size = 1, length_unit = "cm")

# Export as wide CSV for parrotfish in the browser
wide <- data.frame(length = lfq$midLengths, lfq$catch, check.names = FALSE)
names(wide)[-1] <- format(lfq$dates, "%Y-%m-%d")
write.csv(wide, "lfq_wide.csv", row.names = FALSE)`;

export const dataFormatPage: DocPage = {
  slug: "data-format",
  group: "Using the browser app",
  navTitle: "Data format & CSV prep",
  title: "Data format and CSV preparation",
  metaTitle: "CSV data format & preparation — parrotfish documentation",
  description:
    "Exact wide CSV layout for parrotfish, mid-length calculations, Excel/LibreOffice formatting fixes, every CSV error message explained, and converting individual fish measurements with lfqCreate.",
  lead: "parrotfish reads a wide CSV table: one row per length class, one column per sampling date, and fish counts in the cells. This page shows how to prepare that table cleanly and fix the spreadsheet issues that trip people up.",
  sections: SECTIONS,
  render: (ctx) => (
    <>
      <SectionHeading id="measuring-fish">Measuring fish consistently</SectionHeading>
      <P>
        Fish lengths are usually recorded in one of three ways: total length (tip of snout to tip of
        tail), fork length (tip of snout to the fork of the tail), or standard length (tip of snout
        to the base of the tail fin). Pick one definition for the whole dataset and stick to it; do
        not mix total and fork lengths in the same file.
      </P>
      <P>
        On the parrotfish check screen, the <strong>Lengths in</strong> dropdown (<Code>cm</Code>,{" "}
        <Code>mm</Code>, or a custom label via <Code>other…</Code>) is purely a display label. It
        never converts numbers. If your mid-lengths are in millimetres, choose <Code>mm</Code>; your
        fitted <Code>Linf</Code> will then be reported in millimetres too.
      </P>

      <SectionHeading id="wide-csv-layout">The wide CSV format</SectionHeading>
      <P>
        In TropFishR, a length-frequency object (<Code>lfq</Code>) holds three pieces:{" "}
        <Code>midLengths</Code> (rows), <Code>dates</Code> (columns), and <Code>catch</Code> (counts
        inside the matrix). parrotfish&apos;s browser app reads that same table as a UTF-8,
        comma-separated CSV file:
      </P>

      <CodeBlock lang="csv" label="Wide CSV layout example" code={WIDE_EXAMPLE} />

      <DocTable
        caption="Rules for the wide CSV format"
        headers={["Part", "Rule", "Accepted examples"]}
        rows={[
          [
            "Encoding & separator",
            "UTF-8 text (a byte-order mark is stripped automatically). Commas between columns. LF or CRLF line endings.",
            "Standard Comma Separated Values (.csv)",
          ],
          [
            "Header row, column 1",
            "Any non-empty or empty label for the length column.",
            <>
              <Code>length</Code>, <Code>midLength</Code>, <Code>Length_cm</Code>
            </>,
          ],
          [
            "Header row, columns 2+",
            <>
              One sampling date per column in strict ISO format <Code>YYYY-MM-DD</Code>. Dates do
              not have to be sorted chronologically, and repeated dates are accepted (though flagged
              on the check screen).
            </>,
            <>
              <Code>2024-01-15</Code>, <Code>2024-02-15</Code>
            </>,
          ],
          [
            "First column (rows 2+)",
            "Numeric mid-length of each length class, strictly increasing down the file, finite, no duplicates.",
            <>
              <Code>10.5</Code>, <Code>11.5</Code>, <Code>12.5</Code>
            </>,
          ],
          [
            "Count cells",
            <>
              Zero or positive finite numbers (integers or decimals using a dot, no thousands
              separators). Missing counts may be empty, <Code>NA</Code>, or <Code>NaN</Code>.
            </>,
            <>
              <Code>0</Code>, <Code>14</Code>, <Code>12.5</Code>, empty cell, <Code>NA</Code>,{" "}
              <Code>NaN</Code>
            </>,
          ],
        ]}
      />

      <Callout tone="note" title="Single-fish measurement files are not read in the browser yet">
        If your file has one row per fish (<Code>date,length</Code> or{" "}
        <Code>date,length,frequency</Code>), the browser upload page cannot bin it yet. Use a
        spreadsheet pivot table, Python&apos;s <Code>parrotfish.lfq_create</Code>, or R&apos;s{" "}
        <Code>TropFishR::lfqCreate</Code> to aggregate it first (examples below).
      </Callout>

      <SectionHeading id="bin-widths-mid-lengths">Bin widths and mid-lengths</SectionHeading>
      <P>
        ELEFAN groups raw fish lengths into equal-width classes (bins) and identifies each class by
        its midpoint (the <strong>mid-length</strong>). For example:
      </P>
      <BulletList>
        <li>
          1 cm bins covering <Code>10.0</Code> to <Code>10.99</Code> cm, <Code>11.0</Code> to{" "}
          <Code>11.99</Code> cm, and so on have mid-lengths <Code>10.5</Code>, <Code>11.5</Code>,{" "}
          <Code>12.5</Code>.
        </li>
        <li>
          2 cm bins covering <Code>20</Code>–<Code>22</Code> cm, <Code>22</Code>–<Code>24</Code> cm
          have mid-lengths <Code>21</Code>, <Code>23</Code>, <Code>25</Code>.
        </li>
        <li>
          0.5 cm bins (common for clams, shrimp, or small reef fish) covering <Code>3.0</Code>–
          <Code>3.5</Code> cm, <Code>3.5</Code>–<Code>4.0</Code> cm have mid-lengths{" "}
          <Code>3.25</Code>, <Code>3.75</Code>, <Code>4.25</Code>.
        </li>
      </BulletList>
      <P>
        Keep bins narrow enough that a growing cohort spans several bins (so growth curves can
        follow its peak cleanly), but wide enough that you do not have rows of alternating zeros and
        ones. As a practical starting point, aim for roughly 20 to 60 length classes between the
        smallest and largest fish caught, and include zeros for empty classes in the middle of the
        range so spacing stays uniform.
      </P>

      <SectionHeading id="spreadsheet-tips">
        Preparing files in Excel, Sheets, or Calc
      </SectionHeading>
      <P>
        Most failed uploads come from spreadsheet defaults rather than bad fisheries data. Check
        these four items before exporting to CSV:
      </P>
      <DocTable
        caption="Common spreadsheet pitfalls and how to fix them"
        headers={["Problem", "What happens on export", "How to fix it"]}
        rows={[
          [
            "Dates rewritten",
            <>
              Excel displays <Code>2024-01-15</Code> as <Code>15/01/2024</Code> or{" "}
              <Code>Jan-24</Code> and writes that text to the CSV.
            </>,
            <>
              Format the header date row with custom format <Code>yyyy-mm-dd</Code> (or prefix cells
              with an apostrophe as text) before saving as CSV.
            </>,
          ],
          [
            "European locales",
            <>
              CSV uses semicolons (<Code>;</Code>) between columns and commas (<Code>,</Code>) for
              decimals like <Code>10,5</Code>.
            </>,
            "In LibreOffice Calc, Save As CSV with Edit filter settings enabled, choose Field delimiter comma and UTF-8. Or replace decimal commas with dots and semicolons with commas in a plain text editor.",
          ],
          [
            "Custom missing symbols",
            <>
              Cells contain <Code>-</Code>, <Code>N/A</Code>, <Code>null</Code>, or <Code>.</Code>.
            </>,
            <>
              Find-and-replace those cells with empty strings, <Code>NA</Code>, or <Code>NaN</Code>.
            </>,
          ],
          [
            "Thousands separators or trailing blanks",
            <>
              Counts like <Code>1,250</Code> break column counts; blank columns to the right produce
              extra commas in the header.
            </>,
            "Format numbers as General or 0 (no commas). Delete unused columns to the right of the last date and inspect the CSV in a text editor.",
          ],
        ]}
      />

      <SectionHeading id="data-check-screen">Understanding the check screen</SectionHeading>
      <P>
        After you drop or pick a CSV file on the Load page, parrotfish parses it and shows a summary
        alongside a plot of raw counts and a scrollable data table. Each automated check reports
        either a tick (passed) or a warning triangle (worth a look):
      </P>
      <BulletList>
        <li>
          <strong>Mid-length spacing:</strong> checks whether consecutive steps between mid-lengths
          are equal (compared to 12 significant digits so <Code>0.1</Code> steps count as even).
          Uneven steps do not block analysis, though standard ELEFAN workflows usually assume equal
          bin widths.
        </li>
        <li>
          <strong>Dates in order, none repeated:</strong> flags out-of-order dates or duplicate
          column dates. Neither blocks analysis, because <Code>lfqRestructure</Code> works with the
          exact sample date vector. Still, double-check repeated dates in case two columns were
          meant to be combined or mislabelled.
        </li>
        <li>
          <strong>Missing counts:</strong> counts empty cells, <Code>NA</Code>, and <Code>NaN</Code>
          . TropFishR&apos;s <Code>lfqRestructure</Code> replaces missing counts with <Code>0</Code>
          .
        </li>
        <li>
          <strong>Smallest sample:</strong> shows the smallest non-empty sample total so you can
          spot tiny samples (for instance, a month with only 5 fish) that may add noise.
        </li>
        <li>
          <strong>Empty samples:</strong> a column containing only zeros or missing values causes{" "}
          <Code>lfqRestructure</Code> to stop with an error. parrotfish highlights each empty sample
          with a <strong>Leave out &lt;date&gt;</strong> button and disables{" "}
          <strong>Continue to analysis</strong> until none remain in use. Your original file is not
          modified; you can click <strong>Put it back</strong> later, and every export records the
          columns left out (plus exact R and Python lines to drop the same columns).
        </li>
      </BulletList>

      <SectionHeading id="error-messages">Parser error messages and fixes</SectionHeading>
      <P>
        When parrotfish rejects a file, it quotes the exact core error message (the same text Rust
        and Python return), highlights the offending line and cell when a line number is known, and
        shows a short hint. Every wide-CSV error message is listed below:
      </P>
      <DocTable
        caption="Wide CSV and data validation error messages"
        headers={["Error message (pattern)", "Cause", "How to fix"]}
        rows={[
          [
            <Code key="e1">
              CSV line 1: the header needs a label for the length column and at least one date
            </Code>,
            "Header has fewer than 2 comma-separated columns (often caused by semicolon delimiters).",
            "Confirm the separator is a comma and include a length label plus at least one YYYY-MM-DD date.",
          ],
          [
            <Code key="e2">
              CSV line 1: &apos;15/01/2024&apos; is not a date in the form YYYY-MM-DD
            </Code>,
            "A column header after column 1 is not a valid calendar date in ISO format.",
            "Rewrite all header dates as YYYY-MM-DD (e.g., 2024-01-15) and check for invalid dates like 2024-02-30 or blank trailing headers.",
          ],
          [
            <Code key="e3">CSV line N: &apos;...&apos; is not a mid-length</Code>,
            "First column contains text, NA, NaN, or an empty cell instead of a number.",
            "Enter a numeric mid-length for every row, and delete footer rows such as Totals or empty trailing rows with commas.",
          ],
          [
            <Code key="e4">CSV line N: &apos;...&apos; is not a number</Code>,
            <>
              A count cell is text or an unrecognised missing symbol such as <Code>N/A</Code>,{" "}
              <Code>-</Code>, or <Code>null</Code>.
            </>,
            <>
              Replace with a plain number (dot for decimals, no thousands commas), empty cell,{" "}
              <Code>NA</Code>, or <Code>NaN</Code>.
            </>,
          ],
          [
            <Code key="e5">CSV line N: X cells, but the header has Y</Code>,
            "Row has fewer or more commas than the header line.",
            "Check for a missing value without its comma, a decimal comma inside a number, or extra trailing commas on the header or row.",
          ],
          [
            <Code key="e6">
              length-frequency data needs at least one length class and one sample
            </Code>,
            "File has a header only (no data rows) or all samples were removed.",
            "Include at least one length class row (ELEFAN curve scoring requires at least two length classes).",
          ],
          [
            <Code key="e7">
              mid-lengths must be finite and strictly increasing, but length class k is v
            </Code>,
            "Two rows share the same mid-length or a row is smaller than the row above it.",
            "Sort rows by ascending mid-length and merge or remove duplicate length classes.",
          ],
          [
            <Code key="e8">
              the count for length L on D is v; counts must be finite and non-negative, or missing
            </Code>,
            "A count cell is negative (for instance, already restructured scores were uploaded) or infinite.",
            "Upload raw non-negative fish counts, not negative scores. Let parrotfish run lfqRestructure itself.",
          ],
        ]}
      />

      <SectionHeading id="individual-measurements">
        Converting individual fish measurements
      </SectionHeading>
      <P>
        Field sheets normally list one row per fish measured (<Code>date,length</Code>) or one row
        per date-and-length tally (<Code>date,length,frequency</Code>). You can turn either format
        into a wide CSV in three ways:
      </P>

      <SubHeading>In a spreadsheet (no coding)</SubHeading>
      <P>
        Add a helper column calculating each fish&apos;s bin midpoint (for 1 cm bins:{" "}
        <Code>=INT(length)+0.5</Code>), then create a Pivot Table with bin midpoint as Rows, ISO
        date (<Code>YYYY-MM-DD</Code>) as Columns, and Count of fish (or Sum of frequency) as
        Values. Copy the pivoted values into a new sheet, fill any skipped intermediate length bins
        with <Code>0</Code>, remove grand total rows and columns, and export as CSV (UTF-8).
      </P>

      <SubHeading>In Python (parrotfish)</SubHeading>
      <P>
        See{" "}
        <DocLink ctx={ctx} slug="python-and-api">
          Python, WASM &amp; Rust APIs
        </DocLink>{" "}
        for installation and re-binning with <Code>lfq_modify</Code>.
      </P>
      <CodeBlock
        lang="python"
        label="Convert individual measurements with parrotfish in Python"
        code={LONG_TO_WIDE_PY}
      />

      <SubHeading>In R (TropFishR)</SubHeading>
      <CodeBlock
        lang="r"
        label="Convert individual measurements with TropFishR in R"
        code={LONG_TO_WIDE_R}
      />

      <SectionHeading id="sampling-guidelines">
        Sampling guidelines and multi-year files
      </SectionHeading>
      <P>
        ELEFAN works with one year or many years of samples. Multi-year files simply add more date
        columns to the right; following cohorts across two or more years gives growth fitting more
        information than a single year. Practical guidance from TropFishR&apos;s documentation:
      </P>
      <BulletList>
        <li>
          <strong>Sample size:</strong> roughly 50 or more fish per month is a common starting
          minimum; larger samples (hundreds to 1,000 fish per month) produce much clearer peaks.
        </li>
        <li>
          <strong>Timing:</strong> sample at roughly regular intervals throughout the year with
          consistent gear and effort, so seasonal shifts reflect growth rather than changing gear
          selectivity.
        </li>
        <li>
          <strong>Small fish matter:</strong> young cohorts grow fastest and separate most cleanly
          on the plot. As a rule of thumb, try to cover lengths down to at least 25% of{" "}
          <Code>Linf</Code>.
        </li>
        <li>
          <strong>Later methods:</strong> while ELEFAN uses all columns together, catch curves and
          VPA assume a representative annual catch. You can aggregate samples by year later using{" "}
          <Code>lfq_modify(lfq, aggregate=&quot;year&quot;)</Code> in Python or{" "}
          <Code>lfqModify(lfq, vectorise_catch = TRUE)</Code> in R.
        </li>
      </BulletList>
    </>
  ),
};
