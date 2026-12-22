// Home in Chrome (#180): the demos open in the workspace as the load page's examples are read;
// "Load your own data" opens the load page on its drop zone; the screenshots are the theme's, with
// their text and size; axe in light and dark; nothing from another site but the links to the
// repository; no sideways scroll on a narrow screen.

import axe from "axe-core";
import { act } from "react";
import { describe, expect, test } from "vitest";
import { page } from "vitest/browser";
import { App } from "../src/App";
import { navigate } from "../src/app/routes";
import { useAppStore } from "../src/app/store";
import { PRIVACY_LINE } from "../src/components";
import { EXAMPLES } from "../src/data/examples";
import { SHOTS } from "../src/pages/landingShots";
import { chooseTheme } from "../src/theme/theme";
import { loadParrotfish } from "../src/wasm/parrotfish";
import "../src/index.css";
import { render } from "./browser/render";

const THEMES = ["light", "dark"] as const;

async function until(condition: () => boolean, what: string) {
  for (let i = 0; i < 300; i++) {
    if (condition()) return;
    await act(async () => new Promise((resolve) => setTimeout(resolve, 10)));
  }
  throw new Error(`timed out waiting for ${what}`);
}

async function home(theme: (typeof THEMES)[number] = "light") {
  useAppStore.getState().clearData();
  document.documentElement.dataset.theme = theme;
  navigate("home");
  await new Promise((resolve) => setTimeout(resolve, 0)); // hashchange
  return render(<App />);
}

const text = () => document.body.textContent ?? "";
const button = (name: string) =>
  [...document.querySelectorAll("main button")].find(
    (b) => b.textContent?.trim() === name,
  ) as HTMLButtonElement;
const shots = () => [...document.querySelectorAll<HTMLImageElement>("img[data-shot]")];

test("Home is the page of an empty or unknown hash, with the privacy line", async () => {
  for (const hash of ["", "#/", "#/nowhere"]) {
    useAppStore.getState().clearData();
    window.location.hash = hash;
    await new Promise((resolve) => setTimeout(resolve, 0));
    const root = await render(<App />);
    expect(root.querySelector("h1")?.textContent).toBe(
      "Estimate fish growth from length-frequency data, in your browser",
    );
    expect(root.textContent).toContain(PRIVACY_LINE);
    await act(async () => root.remove());
  }
});

test.each(EXAMPLES.map((e) => e.name))("the %s demo opens in the workspace", async (name) => {
  await home();
  const example = EXAMPLES.find((e) => e.name === name);
  // Each demo says what it is and what to try.
  const card = button(`Open ${name}`).closest("li") as HTMLElement;
  expect(card.querySelector("h3")?.textContent).toBe(name);
  expect(card.textContent).toContain(
    `${example?.nLengths} length classes · ${example?.nSamples} samples · ${example?.years}`,
  );
  expect(card.querySelectorAll("ol li").length).toBe(3);

  await act(async () => button(`Open ${name}`).click());
  await until(() => window.location.hash === "#/analysis", "the workspace");
  await until(() => document.querySelector("aside[aria-label='Settings']") !== null, "the rail");
  const data = useAppStore.getState().data;
  expect(data).toMatchObject({ fileName: name, example: true });
  // The data is the package's reading of the example, as on the load page.
  const pf = await loadParrotfish();
  using lfq = pf.LfqData.fromCsv(example?.csv ?? "");
  expect(data?.file).toEqual(lfq.toArrays());
  expect(document.querySelector("header")?.textContent).toContain(
    `${example?.nLengths} length classes · ${example?.nSamples} samples`,
  );
});

test("the first action opens synLFQ4, and is the page's one primary button", async () => {
  await home();
  const primary = [...document.querySelectorAll("main button")].filter((b) =>
    b.className.includes("bg-accent "),
  );
  expect(primary.map((b) => b.textContent)).toEqual(["Open the synLFQ4 demo"]);
  await act(async () => (primary[0] as HTMLButtonElement).click());
  await until(() => window.location.hash === "#/analysis", "the workspace");
  expect(useAppStore.getState().data?.fileName).toBe("synLFQ4");
});

test("'Load your own data' opens the load page on its drop zone, even with data in use", async () => {
  await home();
  await act(async () => button("Open alba").click());
  await until(() => window.location.hash === "#/analysis", "the workspace");
  // The logo leads Home from the workspace; the data stays in memory.
  const logo = document.querySelector("header a") as HTMLAnchorElement;
  expect(logo.getAttribute("href")).toBe("#/");
  await act(async () => logo.click());
  await until(() => document.querySelector("img[data-shot]") !== null, "Home");
  expect(useAppStore.getState().data?.fileName).toBe("alba");

  const link = [...document.querySelectorAll("main a")].find(
    (a) => a.textContent === "Load your own data",
  ) as HTMLAnchorElement;
  expect(link.getAttribute("href")).toBe("#/load");
  await act(async () => link.click());
  await until(() => text().includes("Drop a CSV file here"), "the drop zone");
  expect(window.location.hash).toBe("#/load");
  // Back to the workspace and to Load again: the data in use is checked, as before.
  await act(async () => navigate("workspace"));
  await until(() => document.querySelector("aside[aria-label='Settings']") !== null, "the rail");
  await act(async () => navigate("load"));
  await until(() => document.getElementById("check-title") !== null, "the check");
});

test("the screenshots are the theme's, with their text and size, and lazy below the first", async () => {
  await home("light");
  expect(shots().map((img) => img.dataset.shot)).toEqual([
    "workspace",
    "check",
    "restructure",
    "fit",
    "surface",
    "report",
  ]);
  for (const theme of ["light", "dark", "light"] as const) {
    await act(async () => chooseTheme(theme));
    for (const img of shots()) {
      const shot = SHOTS[img.dataset.shot as keyof typeof SHOTS];
      expect(img.getAttribute("src")).toBe(shot[theme]);
      expect(new URL(img.src).origin).toBe(window.location.origin);
      expect([img.width > 0, img.getAttribute("width"), img.getAttribute("height")]).toEqual([
        true,
        String(shot.width),
        String(shot.height),
      ]);
      expect(img.alt.length).toBeGreaterThan(60);
    }
  }
  expect(shots().map((img) => img.loading)).toEqual([
    "eager",
    "lazy",
    "lazy",
    "lazy",
    "lazy",
    "lazy",
  ]);
  // The first one is drawn: the file is a picture of its stated shape.
  const first = shots()[0] as HTMLImageElement;
  await first.decode();
  expect(first.naturalWidth / first.naturalHeight).toBeCloseTo(
    SHOTS.workspace.width / SHOTS.workspace.height,
    2,
  );
});

test("the page links to the repository only, and loads nothing from another site", async () => {
  await home();
  const outside = [...document.querySelectorAll<HTMLAnchorElement>("a[href]")]
    .map((a) => a.href)
    .filter((href) => new URL(href).origin !== window.location.origin);
  expect(outside.length).toBeGreaterThan(0);
  for (const href of outside) {
    expect(href.startsWith("https://github.com/geoffwalmsley/parrotfish")).toBe(true);
  }
  const requested = performance
    .getEntriesByType("resource")
    .map((entry) => new URL(entry.name).origin)
    .filter((origin) => origin !== window.location.origin);
  expect(requested).toEqual([]);
});

describe.each(THEMES)("%s theme", (theme) => {
  test("axe finds nothing on Home", async () => {
    await home(theme);
    const result = await axe.run(document, {
      runOnly: {
        type: "tag",
        values: ["wcag2a", "wcag2aa", "wcag21a", "wcag21aa", "best-practice"],
      },
    });
    expect(result.passes.map((rule) => rule.id)).toContain("color-contrast");
    expect(
      result.violations.map((v) => `${v.id}: ${v.nodes.map((n) => n.target.join(" ")).join(", ")}`),
    ).toEqual([]);
  });
});

test("on a narrow screen nothing scrolls sideways", async () => {
  try {
    for (const width of [900, 400]) {
      await page.viewport(width, 900);
      const root = await home();
      expect(document.documentElement.scrollWidth).toBe(width);
      await act(async () => root.remove());
    }
  } finally {
    await page.viewport(1440, 900);
  }
});
