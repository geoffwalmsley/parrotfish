// The app's shell in Chrome: axe (WCAG 2.1 A and AA, and best practice) on each page in light
// and dark (DESIGN.md, "Accessibility"), the tokens reaching the page in each theme, the theme
// toggle and its memory, and the workspace's three columns.

import axe from "axe-core";
import { act } from "react";
import { describe, expect, test } from "vitest";
import { page } from "vitest/browser";
import { App } from "../src/App";
import { navigate } from "../src/app/routes";
import { loadedData, useAppStore } from "../src/app/store";
import { PRIVACY_LINE } from "../src/components";
import { THEME_STORAGE_KEY } from "../src/theme/theme";
import "../src/index.css";
import { render } from "./browser/render";

const THEMES = ["light", "dark"] as const;

/** synLFQ4's shape, for the app bar's summary (the data itself is #22's). */
const SAMPLE_DATA = loadedData({
  fileName: "synLFQ4.csv",
  file: {
    midLengths: new Float64Array(72),
    dates: Array.from({ length: 25 }, (_, i) => `20${i < 12 ? "06" : "07"}-01-01`),
    catch: { data: new Float64Array(72 * 25), shape: [72, 25] as [number, number] },
  },
});
SAMPLE_DATA.lfq.dates[0] = "2006-01-01";
SAMPLE_DATA.lfq.dates[24] = "2008-01-01";

const PAGES = {
  load: () => navigate("load"),
  "workspace, no data": () => navigate("workspace"),
  "workspace, with data": () => {
    useAppStore.getState().setData(SAMPLE_DATA);
    navigate("workspace");
  },
};

async function show(page: keyof typeof PAGES, theme: (typeof THEMES)[number]) {
  useAppStore.getState().clearData();
  document.documentElement.dataset.theme = theme;
  PAGES[page]();
  await new Promise((resolve) => setTimeout(resolve, 0)); // hashchange
  return render(<App />);
}

async function violations() {
  const result = await axe.run(document, {
    runOnly: { type: "tag", values: ["wcag2a", "wcag2aa", "wcag21a", "wcag21aa", "best-practice"] },
  });
  // The contrast of the text drawn is checked too (Chrome computes it; jsdom could not).
  expect(result.passes.map((rule) => rule.id)).toContain("color-contrast");
  return result.violations.map(
    (v) => `${v.id}: ${v.nodes.map((n) => n.target.join(" ")).join(", ")}`,
  );
}

describe.each(THEMES)("%s theme", (theme) => {
  test.each(Object.keys(PAGES) as (keyof typeof PAGES)[])(
    "axe finds nothing on %s",
    async (page) => {
      await show(page, theme);
      expect(await violations()).toEqual([]);
    },
  );

  test("the page and the bar take the theme's tokens", async () => {
    await show("load", theme);
    const page = { light: "rgb(244, 246, 247)", dark: "rgb(13, 17, 21)" }[theme];
    const surface = { light: "rgb(255, 255, 255)", dark: "rgb(21, 26, 32)" }[theme];
    expect(getComputedStyle(document.body).backgroundColor).toBe(page);
    expect(getComputedStyle(document.querySelector("header") as Element).backgroundColor).toBe(
      surface,
    );
  });
});

test("the privacy line is on every page", async () => {
  for (const page of Object.keys(PAGES) as (keyof typeof PAGES)[]) {
    const root = await show(page, "light");
    expect(root.textContent).toContain(PRIVACY_LINE);
    root.remove();
  }
});

test("the theme toggle switches the theme and remembers it", async () => {
  delete document.documentElement.dataset.theme;
  const root = await render(<App />);
  const toggle = () =>
    root.querySelector("header button[aria-label^='Switch to']") as HTMLButtonElement;
  const system = window.matchMedia("(prefers-color-scheme: dark)").matches ? "dark" : "light";
  const other = system === "dark" ? "light" : "dark";
  expect(localStorage.getItem(THEME_STORAGE_KEY)).toBeNull();
  expect(toggle().getAttribute("aria-label")).toBe(`Switch to the ${other} theme`);

  await act(async () => toggle().click());
  expect(document.documentElement.dataset.theme).toBe(other);
  expect(localStorage.getItem(THEME_STORAGE_KEY)).toBe(other);
  expect(toggle().getAttribute("aria-label")).toBe(`Switch to the ${system} theme`);

  await act(async () => toggle().click());
  expect(document.documentElement.dataset.theme).toBe(system);
  expect(localStorage.getItem(THEME_STORAGE_KEY)).toBe(system);
});

test("the workspace has its three columns at 1440px: 304, the rest, 320", async () => {
  await show("workspace, with data", "light");
  const rail = document.querySelector("aside[aria-label='Settings']") as HTMLElement;
  const main = document.querySelector("main") as HTMLElement;
  const estimates = document.querySelector(
    "aside[aria-labelledby='estimates-title']",
  ) as HTMLElement;
  expect(rail.getBoundingClientRect().width).toBe(304);
  expect(estimates.getBoundingClientRect().width).toBe(320);
  expect(main.getBoundingClientRect().width).toBe(window.innerWidth - 304 - 320);
  expect(document.querySelector("header")?.getBoundingClientRect().height).toBe(48);
  const bar = document.querySelector("header")?.textContent ?? "";
  expect(bar).toContain("synLFQ4.csv");
  expect(bar).toContain("72 length classes · 25 samples · 2006-01-01 to 2008-01-01");
});

test("below 1024px the columns stack and nothing scrolls sideways", async () => {
  try {
    for (const width of [900, 400]) {
      await page.viewport(width, 900);
      const root = await show("workspace, with data", "light");
      const rail = document.querySelector("aside[aria-label='Settings']") as HTMLElement;
      const estimates = document.querySelector(
        "aside[aria-labelledby='estimates-title']",
      ) as HTMLElement;
      expect(rail.getBoundingClientRect().width).toBe(width);
      expect(estimates.getBoundingClientRect().top).toBeGreaterThan(
        rail.getBoundingClientRect().top,
      );
      expect(document.documentElement.scrollWidth).toBe(width);
      expect(document.querySelector("header")?.textContent).toContain("2006-01-01 to 2008-01-01");
      root.remove();
    }
  } finally {
    await page.viewport(1440, 900);
  }
});
