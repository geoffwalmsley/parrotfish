// Help in Chrome (#85): in the app bar of every screen, opened and closed with the mouse and the
// keyboard, axe in light and dark, and nothing that leaves the app. That Escape closes it without
// stopping a running fit is in fit.browser.test.tsx.

import axe from "axe-core";
import { act, StrictMode } from "react";
import { beforeEach, describe, expect, test } from "vitest";
import { page, userEvent } from "vitest/browser";
import { App } from "../src/App";
import { navigate } from "../src/app/routes";
import { useAppStore } from "../src/app/store";
import "../src/index.css";
import { render } from "./browser/render";
import { synLFQ4 } from "./browser/synLFQ4";

const THEMES = ["light", "dark"] as const;
const SCREENS = ["home", "load", "check", "workspace"] as const;
const DATA = await synLFQ4();

async function show(screen: (typeof SCREENS)[number]) {
  if (screen === "check" || screen === "workspace") useAppStore.getState().setData(DATA);
  navigate(screen === "check" ? "load" : screen);
  await new Promise((resolve) => setTimeout(resolve, 0)); // hashchange
  return render(<App />);
}

const helpButton = () =>
  [...document.querySelectorAll("header button")].find(
    (b) => b.textContent === "Help",
  ) as HTMLButtonElement;
const dialog = () => document.querySelector("dialog");
/** The browser tells the page of a close in a later task. */
const closed = () =>
  act(async () => {
    await expect.poll(dialog).toBeNull();
  });
const openHelp = () => act(async () => helpButton().click());

beforeEach(() => {
  useAppStore.getState().clearData();
});

describe.each(THEMES)("%s theme", (theme) => {
  test.each(SCREENS)("axe finds nothing on Help over %s", async (screen) => {
    document.documentElement.dataset.theme = theme;
    await show(screen);
    await openHelp();
    expect(dialog()?.open).toBe(true);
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

test("Help opens from the keyboard, keeps the focus, and gives it back on Escape", async () => {
  await show("load");
  helpButton().focus();
  await act(async () => userEvent.keyboard("{Enter}"));
  expect(dialog()?.open).toBe(true);
  expect(dialog()?.contains(document.activeElement)).toBe(true);
  await act(async () => userEvent.keyboard("{Escape}"));
  await closed();
  expect(document.activeElement).toBe(helpButton());
});

test("it opens under React's strict mode too, as main.tsx renders the app", async () => {
  navigate("load");
  await render(
    <StrictMode>
      <App />
    </StrictMode>,
  );
  await openHelp();
  await new Promise((resolve) => setTimeout(resolve, 50)); // a close would come in a later task
  expect(dialog()?.open).toBe(true);
});

test("its close button and a click beside the panel close it; a click in it does not", async () => {
  await show("workspace");
  await openHelp();
  await act(async () => document.querySelector<HTMLElement>("dialog h3")?.click());
  expect(dialog()?.open).toBe(true);
  await act(async () =>
    (document.querySelector("button[aria-label='Close help']") as HTMLButtonElement).click(),
  );
  await closed();

  await openHelp();
  await act(async () =>
    page
      .elementLocator(document.documentElement)
      .click({ position: { x: 100, y: 400 }, force: true }),
  );
  await closed();
});

test("it links to no other site and asks for nothing", async () => {
  await show("load");
  await new Promise((resolve) => setTimeout(resolve, 200)); // the package loads with the page
  const before = performance.getEntriesByType("resource").length;
  await openHelp();
  expect(dialog()?.querySelectorAll("a, img, iframe, form")).toHaveLength(0);
  expect(performance.getEntriesByType("resource").length).toBe(before);
});

test("its steps are the rail's, with the same titles", async () => {
  const root = await show("workspace");
  const rail = [...root.querySelectorAll("aside[aria-label='Settings'] h2")].map((h) =>
    (h.textContent ?? "").replace(/\s+/g, " "),
  );
  expect(rail).toHaveLength(4);
  await openHelp();
  const steps = [...(dialog()?.querySelectorAll("h4 > span:first-child") ?? [])].map(
    (h) => h.textContent ?? "",
  );
  expect(steps).toHaveLength(4);
  steps.forEach((step, i) => {
    const [, n, title] = step.match(/^(\d) (.+)$/) as RegExpMatchArray;
    expect(rail[i]).toContain(n);
    expect(rail[i]).toContain(title);
  });
});

test("on a narrow screen the panel fits, and nothing scrolls sideways", async () => {
  try {
    await page.viewport(400, 800);
    await show("load");
    await openHelp();
    const panel = dialog() as HTMLElement;
    expect(panel.getBoundingClientRect().left).toBe(0);
    expect(panel.getBoundingClientRect().width).toBe(400);
    const text = panel.querySelector("section[aria-label='Help text']") as HTMLElement;
    expect(text.scrollWidth).toBe(text.clientWidth);
  } finally {
    await page.viewport(1440, 900);
  }
});
