// The load page in Chrome (#22; board docs/design/load.html): reading a file chosen, dropped or
// opened from the examples, with the WebAssembly package; the check (summary, checks, plot,
// table); the errors, with the package's message verbatim, the line and the marked cell; an
// empty sample and "Leave out <date>"; "Continue to analysis"; axe in each state and theme.

import axe from "axe-core";
import { act } from "react";
import { afterEach, describe, expect, test } from "vitest";
import { page } from "vitest/browser";
import synLFQ4 from "../../reference/output/restructure/synLFQ4_ma11/input.csv?raw";
import zeroSample from "../../reference/output/restructure/zero_sample/error.txt?raw";
import zeroSampleCsv from "../../reference/output/restructure/zero_sample/input.csv?raw";
import { App } from "../src/App";
import { navigate } from "../src/app/routes";
import { useAppStore } from "../src/app/store";
import { EXAMPLES } from "../src/data/examples";
import { loadParrotfish } from "../src/wasm/parrotfish";
import "../src/index.css";
import { render } from "./browser/render";

/** `shasum -a 256 reference/output/restructure/synLFQ4_ma11/input.csv` */
const SYN4_SHA256 = "f6e64865c84ec84d7a1f2cd33d774662a95958154995a54fde0feec5fad56f97";

const BAD_DATE = "length,15/01/2024,15/02/2024,15/03/2024\n10.5,0,3,1\n11.5,2,NA,4\n12.5,7,5,6\n";

afterEach(() => useAppStore.getState().clearData());

async function until(condition: () => boolean, what: string) {
  for (let i = 0; i < 200; i++) {
    if (condition()) return;
    await act(async () => new Promise((resolve) => setTimeout(resolve, 10)));
  }
  throw new Error(`timed out waiting for ${what}`);
}

async function start(theme: "light" | "dark" = "light") {
  document.documentElement.dataset.theme = theme;
  navigate("load");
  await new Promise((resolve) => setTimeout(resolve, 0));
  return render(<App />);
}

/** Chooses a file with the page's file picker. */
async function choose(name: string, text: string) {
  const input = document.querySelector("input[type=file]") as HTMLInputElement;
  const files = new DataTransfer();
  files.items.add(new File([text], name, { type: "text/csv" }));
  input.files = files.files;
  await act(async () => {
    input.dispatchEvent(new Event("change", { bubbles: true }));
  });
}

const text = () => document.body.textContent ?? "";
const checked = () => document.getElementById("check-title") !== null;
const failed = () => document.querySelector("[role=alert]") !== null;
const button = (label: string) =>
  Array.from(document.querySelectorAll("button")).find(
    (b) => b.textContent?.trim() === label || b.getAttribute("aria-label") === label,
  ) as HTMLButtonElement;

async function violations() {
  const result = await axe.run(document, {
    runOnly: { type: "tag", values: ["wcag2a", "wcag2aa", "wcag21a", "wcag21aa", "best-practice"] },
  });
  expect(result.passes.map((rule) => rule.id)).toContain("color-contrast");
  return result.violations.map(
    (v) => `${v.id}: ${v.nodes.map((n) => n.target.join(" ")).join(", ")}`,
  );
}

test("a chosen file is read by the package and checked, with its SHA-256", async () => {
  await start();
  await choose("synLFQ4.csv", synLFQ4);
  await until(checked, "the check");
  const data = useAppStore.getState().data;
  expect(data).toMatchObject({
    fileName: "synLFQ4.csv",
    example: false,
    sha256: SYN4_SHA256,
    unit: "cm",
    leftOut: [],
  });
  // The data is the package's reading of the file.
  const pf = await loadParrotfish();
  using lfq = pf.LfqData.fromCsv(synLFQ4);
  expect(data?.file).toEqual(lfq.toArrays());
  expect(data?.lfq).toBe(data?.file);

  const page = text();
  expect(page).toContain(
    "synLFQ4.csv · 72 length classes, 20.5 to 91.5 · 25 samples, 2006-01-01 to 2008-01-01 · 84,819 fish",
  );
  for (const check of [
    "Mid-lengths increase in steps of 1",
    "Dates in order, none repeated",
    "No missing counts",
    "No empty samples",
    "Smallest sample: 2,185 fish (2007-07-03)",
  ]) {
    expect(page).toContain(check);
  }
  expect(document.querySelector("header")?.textContent).toContain("synLFQ4.csvread just now");
  // The table: 72 rows, 25 dates, and each sample's total.
  const table = document.querySelector("table") as HTMLTableElement;
  expect(table.tBodies[0]?.rows).toHaveLength(72);
  expect(table.tHead?.rows[0]?.cells).toHaveLength(26);
  expect(table.tFoot?.textContent).toContain("3,712");
  // The plot: Plotly drew one bar per non-zero count.
  await until(() => document.querySelector(".plot-container .bars") !== null, "the plot");
  const points = document.querySelectorAll(".plot-container .bars .point").length;
  const nonZero = lfq.toArrays().catch.data.filter((v) => v > 0).length;
  expect(points).toBe(nonZero);
  // LfqPlot's check variant (#91): no toolbar, the check's one-line legend, no caption.
  const buttons = [...document.querySelectorAll("button")].map((b) => b.textContent?.trim());
  for (const tool of ["Scores", "Counts", "Bars", "Heatmap", "PNG", "SVG", "Table"]) {
    expect(buttons).not.toContain(tool);
  }
  expect(text()).not.toContain("Shading");
  expect(text()).toContain("Count, by length class, to the left of each sample's date");
});

test("a file dropped on the page is read", async () => {
  await start();
  const files = new DataTransfer();
  files.items.add(new File([zeroSampleCsv], "dropped.csv", { type: "text/csv" }));
  const target = document.querySelector("main") as HTMLElement;
  await act(async () => {
    target.dispatchEvent(new DragEvent("dragenter", { bubbles: true, dataTransfer: files }));
  });
  expect(text()).toContain("Drop the file to read it");
  await act(async () => {
    target.dispatchEvent(new DragEvent("drop", { bubbles: true, dataTransfer: files }));
  });
  await until(checked, "the check");
  expect(useAppStore.getState().data?.fileName).toBe("dropped.csv");
});

test("each example opens as the package reads it, with the size the page shows", async () => {
  const pf = await loadParrotfish();
  for (const example of EXAMPLES) {
    using lfq = pf.LfqData.fromCsv(example.csv);
    expect([lfq.nLengths, lfq.nSamples]).toEqual([example.nLengths, example.nSamples]);
    const years = [...new Set(lfq.dates.map((d) => d.slice(0, 4)))];
    const span = years.length === 1 ? years[0] : `${years[0]}–${years[years.length - 1]?.slice(2)}`;
    expect(example.years).toBe(span);
  }
  await start();
  await act(async () => button("Open alba").click());
  await until(checked, "the check");
  expect(useAppStore.getState().data).toMatchObject({ fileName: "alba", example: true });
  expect(document.querySelector("header")?.textContent).toContain("albaexample data");
});

test("a file that can't be read shows the package's message, help, and its lines", async () => {
  await start();
  await choose("catch_2024.csv", BAD_DATE);
  await until(failed, "the error");
  const pf = await loadParrotfish();
  let message = "";
  try {
    pf.LfqData.fromCsv(BAD_DATE);
  } catch (e) {
    message = (e as Error).message;
  }
  expect(message).toBe("CSV line 1: '15/01/2024' is not a date in the form YYYY-MM-DD");
  const alert = document.querySelector("[role=alert]") as HTMLElement;
  expect(alert.textContent).toContain("This file can't be read");
  expect(alert.textContent).toContain(message);
  expect(alert.textContent).toContain("Spreadsheets often rewrite dates");
  expect(alert.querySelector("mark")?.textContent).toBe("15/01/2024");
  expect(alert.querySelector("figcaption")?.textContent).toBe("The file, lines 1 to 4");
  expect(document.activeElement?.id).toBe("file-error-title");
  expect(document.querySelector("header")?.textContent).toContain(
    "catch_2024.csvcould not be read",
  );
  expect(useAppStore.getState().data).toBeNull();

  // A count that isn't a number: its line from the error's `line`, the cell marked.
  const rows = Array.from({ length: 40 }, (_, i) => `${i + 10.5},1,2`);
  rows[36] = "46.5,n/a,2";
  await choose("survey.csv", `length,2024-01-15,2024-02-15\n${rows.join("\n")}\n`);
  await until(() => text().includes("CSV line 38: 'n/a' is not a number"), "the second error");
  expect(text()).toContain("A missing count must be empty, NA or NaN.");
  expect(document.querySelector("[role=alert] mark")?.textContent).toBe("n/a");

  // CRLF line ends and a blank line (#90): the file's line, marked in the excerpt.
  await choose(
    "excel.csv",
    "length,2024-01-15,2024-02-15\r\n10.5,1,2\r\n\r\n11.5,x,2\r\n12.5,1,1\r\n",
  );
  await until(() => text().includes("CSV line 4: 'x' is not a number"), "the CRLF error");
  const mark = document.querySelector("[role=alert] mark");
  expect(mark?.textContent).toBe("x");
  expect(mark?.closest("div")?.firstElementChild?.textContent).toBe("4");
  expect(document.querySelector("[role=alert] figcaption")?.textContent).toBe(
    "The file, lines 3 to 5",
  );

  // "Show the format" goes back to the start, with the format open and in focus.
  await act(async () => button("Show the format").click());
  expect(failed()).toBe(false);
  expect(document.activeElement?.id).toBe("format-title");
  expect(document.getElementById("format-more")).not.toBeNull();
});

test("an empty sample is a warning; leaving it out lets the analysis go on", async () => {
  await start();
  await choose("zero_sample.csv", zeroSampleCsv);
  await until(checked, "the check");
  // R stops here: the same sample.
  expect(zeroSample).toContain("Sample 2 (Date: 2024-02-15) contains only zeros");
  expect(text()).toContain("Sample 2 (2024-02-15) has no fish");
  expect(text()).toContain("1 missing count; lfqRestructure reads them as 0");
  const go = button("Continue to analysis");
  expect(go.disabled).toBe(true);
  expect(go.getAttribute("aria-describedby")).toBe("continue-note");

  await act(async () => button("Leave out 2024-02-15").click());
  const data = useAppStore.getState().data;
  expect(data?.leftOut).toEqual([1]);
  expect(data?.lfq.dates).toEqual(["2024-01-15"]);
  expect(data?.file.dates).toEqual(["2024-01-15", "2024-02-15"]);
  expect(text()).toContain("Left out: sample 2 (2024-02-15), no fish");
  expect(text()).toContain("1 sample, 2024-01-15 to 2024-01-15 (1 left out)");
  // The data in use restructures in the package, as R would once the sample is removed.
  const pf = await loadParrotfish();
  using lfq = pf.LfqData.fromArrays(
    data?.lfq ?? { midLengths: [], dates: [], catch: { data: [], shape: [0, 0] } },
  );
  expect(() => pf.lfqRestructure(lfq)).not.toThrow();

  await act(async () => button("Put it back").click());
  expect(useAppStore.getState().data?.leftOut).toEqual([]);
  await act(async () => button("Leave out 2024-02-15").click());

  expect(button("Continue to analysis").disabled).toBe(false);
  await act(async () => button("Continue to analysis").click());
  await until(() => window.location.hash === "#/analysis", "the workspace");
  await until(() => document.getElementById("check-title") === null, "the workspace page");
  expect(document.querySelector("header")?.textContent).toContain(
    "3 length classes · 1 samples · 2024-01-15 to 2024-01-15",
  );
});

test("the workspace without data sends the user to the load page", async () => {
  navigate("workspace");
  await new Promise((resolve) => setTimeout(resolve, 0));
  await render(<App />);
  expect(window.location.hash).toBe("#/load");
  expect(text()).toContain("Drop a CSV file here");
});

test("the unit is a label: cm by default, mm or another word", async () => {
  await start();
  await choose("synLFQ4.csv", synLFQ4);
  await until(checked, "the check");
  const select = document.getElementById("unit") as HTMLSelectElement;
  expect(select.value).toBe("cm");
  await act(async () => {
    select.value = "mm";
    select.dispatchEvent(new Event("change", { bubbles: true }));
  });
  expect(useAppStore.getState().data?.unit).toBe("mm");
  await until(
    () => document.querySelector(".plot-container .ytitle")?.textContent === "Length (mm)",
    "the axis title",
  );
});

describe.each(["light", "dark"] as const)("%s theme", (theme) => {
  test("axe finds nothing on the check, the error and the empty-sample warning", async () => {
    await start(theme);
    await choose("synLFQ4.csv", synLFQ4);
    await until(checked, "the check");
    await until(() => document.querySelector(".plot-container .bars") !== null, "the plot");
    expect(await violations()).toEqual([]);

    await choose("zero_sample.csv", zeroSampleCsv);
    await until(() => text().includes("has no fish"), "the warning");
    expect(await violations()).toEqual([]);

    await choose("catch_2024.csv", BAD_DATE);
    await until(failed, "the error");
    expect(await violations()).toEqual([]);

    await act(async () => button("Show the format").click());
    expect(await violations()).toEqual([]);
  });
});

test("at 400px the check stacks without sideways scroll", async () => {
  try {
    await page.viewport(400, 900);
    await start();
    await choose("synLFQ4.csv", synLFQ4);
    await until(checked, "the check");
    expect(document.documentElement.scrollWidth).toBe(400);
  } finally {
    await page.viewport(1440, 900);
  }
});
