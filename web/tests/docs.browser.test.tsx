// Browser tests for all 11 static documentation pages in Chrome:
// axe (WCAG 2.1 A/AA + best practice, light and dark), narrow viewport reflow, and docs-ui.js.

import axe from "axe-core";
import { afterEach, describe, expect, test } from "vitest";
import { page } from "vitest/browser";
import { DocShell } from "../src/docs/layout";
import { DOCS_PAGES, docRelativeHref } from "../src/docs/registry";
import type { ShotAsset, ShotName } from "../src/docs/types";
import "../src/index.css";
import { render } from "./browser/render";

const THEMES = ["light", "dark"] as const;

const SHOTS: Record<ShotName, ShotAsset> = {
  check: {
    light: "data:image/gif;base64,R0lGODlhAQABAIAAAAAAAP///ywAAAAAAQABAAACAUwAOw==",
    dark: "data:image/gif;base64,R0lGODlhAQABAIAAAAAAAP///ywAAAAAAQABAAACAUwAOw==",
    width: 900,
    height: 800,
  },
  restructure: {
    light: "data:image/gif;base64,R0lGODlhAQABAIAAAAAAAP///ywAAAAAAQABAAACAUwAOw==",
    dark: "data:image/gif;base64,R0lGODlhAQABAIAAAAAAAP///ywAAAAAAQABAAACAUwAOw==",
    width: 960,
    height: 800,
  },
  workspace: {
    light: "data:image/gif;base64,R0lGODlhAQABAIAAAAAAAP///ywAAAAAAQABAAACAUwAOw==",
    dark: "data:image/gif;base64,R0lGODlhAQABAIAAAAAAAP///ywAAAAAAQABAAACAUwAOw==",
    width: 1280,
    height: 800,
  },
  fit: {
    light: "data:image/gif;base64,R0lGODlhAQABAIAAAAAAAP///ywAAAAAAQABAAACAUwAOw==",
    dark: "data:image/gif;base64,R0lGODlhAQABAIAAAAAAAP///ywAAAAAAQABAAACAUwAOw==",
    width: 640,
    height: 320,
  },
  report: {
    light: "data:image/gif;base64,R0lGODlhAQABAIAAAAAAAP///ywAAAAAAQABAAACAUwAOw==",
    dark: "data:image/gif;base64,R0lGODlhAQABAIAAAAAAAP///ywAAAAAAQABAAACAUwAOw==",
    width: 320,
    height: 420,
  },
  surface: {
    light: "data:image/gif;base64,R0lGODlhAQABAIAAAAAAAP///ywAAAAAAQABAAACAUwAOw==",
    dark: "data:image/gif;base64,R0lGODlhAQABAIAAAAAAAP///ywAAAAAAQABAAACAUwAOw==",
    width: 640,
    height: 600,
  },
};

function renderDoc(slug: string, theme: (typeof THEMES)[number]) {
  const docPage = DOCS_PAGES.find((p) => p.slug === slug);
  if (!docPage) throw new Error(`unknown doc slug: ${slug}`);
  document.documentElement.dataset.theme = theme;
  return render(
    <DocShell
      page={docPage}
      ctx={{
        rootHref: "/",
        docsHref: (to, hash) => docRelativeHref(slug, to, hash),
        shots: SHOTS,
        version: "0.1.0",
        tropfishrCommit: "f64e2c1",
        tropfishrCommitFull: "f64e2c1d7524df498ace0eaf46c34b324242761a",
      }}
    />,
  );
}

afterEach(() => {
  localStorage.removeItem("parrotfish-theme");
  delete document.documentElement.dataset.theme;
});

describe.each(THEMES)("%s theme", (theme) => {
  test.each(DOCS_PAGES.map((p) => p.slug || "(index)"))(
    "axe finds nothing on docs/%s",
    async (label) => {
      const slug = label === "(index)" ? "" : label;
      const root = await renderDoc(slug, theme);
      const result = await axe.run(document, {
        runOnly: {
          type: "tag",
          values: ["wcag2a", "wcag2aa", "wcag21a", "wcag21aa", "best-practice"],
        },
      });
      expect(result.passes.map((r) => r.id)).toContain("color-contrast");
      expect(
        result.violations.map(
          (v) => `${v.id}: ${v.nodes.map((n) => n.target.join(" ")).join(", ")}`,
        ),
      ).toEqual([]);
      root.remove();
    },
  );
});

test.each(["data-format", "fitting-methods", "python-and-api", "glossary"])(
  "docs/%s has no horizontal page overflow at 900px and 400px",
  async (slug) => {
    try {
      for (const width of [900, 400]) {
        await page.viewport(width, 900);
        const root = await renderDoc(slug, "light");
        expect(document.documentElement.scrollWidth, `${slug} at ${width}px`).toBe(width);
        root.remove();
      }
    } finally {
      await page.viewport(1440, 900);
    }
  },
);

test("docs-ui.js handles theme toggle, mobile nav toggle, Escape, and copy button", async () => {
  await page.viewport(400, 800);
  try {
    const root = await renderDoc("data-format", "light");
    // Execute the exact docs-ui.js progressive-enhancement script against the rendered DOM.
    const docsUiSource = await (await fetch("/docs-ui.js")).text();
    const runScript = new Function(docsUiSource) as () => void;
    runScript();

    // Theme toggle persists to localStorage and switches data-theme
    const themeBtn = root.querySelector("[data-theme-toggle]") as HTMLButtonElement;
    themeBtn.click();
    expect(document.documentElement.dataset.theme).toBe("dark");
    expect(localStorage.getItem("parrotfish-theme")).toBe("dark");
    expect(themeBtn.getAttribute("aria-label")).toBe("Switch to the light theme");

    // Mobile nav toggle opens, Escape closes and restores focus
    const navBtn = root.querySelector("[data-nav-toggle]") as HTMLButtonElement;
    const navPanel = root.querySelector("[data-nav-panel]") as HTMLElement;
    expect(navPanel.classList.contains("hidden")).toBe(true);
    navBtn.click();
    expect(navPanel.classList.contains("hidden")).toBe(false);
    expect(navBtn.getAttribute("aria-expanded")).toBe("true");
    document.dispatchEvent(new KeyboardEvent("keydown", { key: "Escape" }));
    expect(navPanel.classList.contains("hidden")).toBe(true);
    expect(navBtn.getAttribute("aria-expanded")).toBe("false");
    expect(document.activeElement).toBe(navBtn);

    // Copy button triggers feedback (status element exists and button stays interactive)
    const copyBtn = root.querySelector("[data-copy-code]") as HTMLButtonElement;
    const status = copyBtn.parentElement?.querySelector("[data-copy-status]") as HTMLElement;
    expect(copyBtn).not.toBeNull();
    expect(status).not.toBeNull();
    copyBtn.click();
    await new Promise((resolve) => setTimeout(resolve, 50));
    expect(status.textContent?.length ?? 0).toBeGreaterThan(0);
    root.remove();
  } finally {
    await page.viewport(1440, 900);
  }
});
