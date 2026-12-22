// Home's screenshots (src/pages/LandingPage.tsx, #180): the app as built, in light and dark, driven
// as a user would with TropFishR's own examples, so they can be made again when a screen changes.
//
//   npm run screenshots
//
// It starts the dev server (whose `?example=` and `window.parrotfishDev` are src/dev/devData.ts),
// opens the Chrome installed on the machine through Playwright (as the browser tests do), and
// writes src/assets/landing/<name>-<theme>.webp and shots.json (each picture's size in CSS
// pixels). The pictures are 2x, encoded as WebP by Chrome itself: no other tool is needed.
//
// The settings are R's: `?ELEFAN_GA`'s example on synLFQ4 (reference case
// elefan_ga/elefan_ga_example) and the ELEFAN vignette's surface on alba
// (elefan/elefan_vignette_cross).

import { mkdir, writeFile } from "node:fs/promises";
import { fileURLToPath } from "node:url";
import { chromium } from "playwright";
import { createServer } from "vite";

const root = fileURLToPath(new URL("..", import.meta.url));
const out = fileURLToPath(new URL("../src/assets/landing/", import.meta.url));

const WIDTH = 1280;
const HEIGHT = 800;
const THEMES = ["light", "dark"];
/** WebP's quality: text stays sharp, and a picture is about 100 kB. */
const QUALITY = 0.82;

const server = await createServer({ root, logLevel: "warn", server: { port: 5187 } });
await server.listen();
const base = server.resolvedUrls?.local[0];
if (!base) throw new Error("the dev server has no URL");

const browser = await chromium.launch({ channel: "chrome" });
const context = await browser.newContext({
  viewport: { width: WIDTH, height: HEIGHT },
  deviceScaleFactor: 2,
  reducedMotion: "reduce",
});
const page = await context.newPage();
const encoder = await context.newPage();
/** @type {Record<string, { width: number, height: number }>} */
const sizes = {};

/** A PNG as WebP, encoded by Chrome. */
async function webp(png) {
  const base64 = await encoder.evaluate(
    async ({ data, quality }) => {
      const image = new Image();
      image.src = `data:image/png;base64,${data}`;
      await image.decode();
      const canvas = document.createElement("canvas");
      canvas.width = image.naturalWidth;
      canvas.height = image.naturalHeight;
      canvas.getContext("2d")?.drawImage(image, 0, 0);
      return canvas.toDataURL("image/webp", quality).split(",")[1];
    },
    { data: png.toString("base64"), quality: QUALITY },
  );
  return Buffer.from(base64, "base64");
}

/** The page as it is, in each theme: the whole window, or the box `clip()` gives. */
async function shoot(name, clip) {
  for (const theme of THEMES) {
    await page.evaluate((t) => window.parrotfishDev.chooseTheme(t), theme);
    await page.mouse.move(0, 0);
    await page.evaluate(() => document.activeElement?.blur?.());
    await page.waitForTimeout(400); // Plotly redraws in the theme's colours
    const height = page.viewportSize()?.height ?? HEIGHT;
    const cut = clip ? await clip() : { x: 0, y: 0, width: WIDTH, height };
    // Whole CSS pixels, so the file is exactly twice the size shots.json gives the page.
    const box = {
      x: Math.round(cut.x),
      y: Math.round(cut.y),
      width: Math.round(cut.width),
      height: Math.round(cut.height),
    };
    const png = await page.screenshot({ clip: box });
    await writeFile(`${out}${name}-${theme}.webp`, await webp(png));
    sizes[name] = { width: box.width, height: box.height };
  }
  console.log(`${name}: ${sizes[name].width} x ${sizes[name].height}`);
}

async function boxOf(selector) {
  const box = await page.locator(selector).first().boundingBox();
  if (!box) throw new Error(`nothing matches ${selector}`);
  return box;
}

/**
 * The box around the elements of some selectors, cut to the window, and to end 12px above the
 * element of `until` (the next panel), if given.
 */
async function around(selectors, until) {
  const boxes = await Promise.all(selectors.map(boxOf));
  const height = page.viewportSize()?.height ?? HEIGHT;
  const x = Math.max(0, Math.min(...boxes.map((b) => b.x)));
  const y = Math.max(0, Math.min(...boxes.map((b) => b.y)));
  const right = Math.min(WIDTH, Math.max(...boxes.map((b) => b.x + b.width)));
  let bottom = Math.min(height, Math.max(...boxes.map((b) => b.y + b.height)));
  if (until) bottom = Math.min(bottom, (await boxOf(until)).y - 12);
  return { x, y, width: right - x, height: bottom - y };
}

/** The window's height, for a shot of more (or less) than the first screen. */
async function tall(height) {
  await page.setViewportSize({ width: WIDTH, height });
  await page.waitForTimeout(300);
}

async function open(example, hash) {
  await page.goto(`${base}?example=${example}${hash}`);
  // A reload, not only another hash: every store starts again.
  await page.reload();
}

async function workspace(example, ma) {
  await open(example, "#/analysis");
  await page.locator(".js-plotly-plot").first().waitFor();
  await page.evaluate((value) => window.parrotfishDev.workspace.getState().set({ ma: value }), ma);
  await page.waitForTimeout(500);
}

const box = (name) => page.getByRole("textbox", { name });
const runs = () => page.evaluate(() => window.parrotfishDev.fit.getState().runs.length);

async function finished() {
  for (let i = 0; i < 600; i++) {
    if ((await runs()) > 0) return page.waitForTimeout(600);
    await page.waitForTimeout(100);
  }
  throw new Error("the fit did not finish in a minute");
}

try {
  await mkdir(out, { recursive: true });

  // 1. The load page's check of synLFQ4.
  await open("synLFQ4", "#/load");
  await page.getByRole("button", { name: "Open synLFQ4" }).click();
  await page.locator(".js-plotly-plot").first().waitFor();
  await page.waitForTimeout(500);
  // In a narrower window, where the table goes under the counts: the summary, the checks and
  // the counts, without the app bar.
  await page.setViewportSize({ width: 900, height: 860 });
  await page.waitForTimeout(500);
  await shoot("check", async () => {
    const bar = await boxOf("header");
    const top = bar.y + bar.height;
    return { x: 0, y: top, width: 900, height: 860 - top };
  });
  await tall(HEIGHT);

  // 2. The workspace: synLFQ4 restructured with MA = 11, the true curves entered.
  await workspace("synLFQ4", "11");
  await page.getByRole("button", { name: "Entered" }).click();
  await box(/^Linf/).fill("80");
  await box(/^K/).fill("0.5");
  await box(/^t_anchor/).fill("0.25");
  await page.getByRole("checkbox", { name: /Seasonal/i }).check();
  await box(/^C\b/).fill("0.75");
  await box(/^ts/).fill("0.5");
  await tall(860);
  await shoot("restructure", () => around(["aside[aria-label='Settings']", "main"]));
  await tall(HEIGHT);

  // 3. `?ELEFAN_GA`'s example, finished: the whole workspace (the hero), then the
  // progress panel alone, then the estimates column.
  await workspace("synLFQ4", "11");
  await page.getByRole("button", { name: /Set up the fit/ }).click();
  await page.getByRole("checkbox", { name: /seasonalised/ }).check();
  await box("low_par of Linf").fill("70");
  await box("up_par of Linf").fill("90");
  await box("low_par of K").fill("0.25");
  await box("up_par of K").fill("0.7");
  await box(/^popSize/).fill("40");
  await box(/^maxiter/).fill("50");
  await box(/^run/).fill("20");
  await box(/^seed/).fill("1111");
  await page.getByRole("button", { name: "Run ELEFAN_GA" }).click();
  await finished();
  await page.evaluate(() => window.scrollTo(0, 0));
  await shoot("workspace");
  await tall(1500);
  await shoot("fit", () => around(["section[aria-label='Fit progress']"]));
  await tall(1500);
  // The exports and "Run it in R", across the estimates column.
  await shoot("report", async () => {
    const column = await boxOf("aside[aria-labelledby='estimates-title']");
    const part = await around([
      "button:has-text('Estimates and settings (CSV)')",
      "[aria-label='Copy the Python call']",
    ]);
    return { x: column.x, y: part.y - 12, width: column.width, height: part.height + 24 };
  });
  await tall(HEIGHT);

  // 4. The ELEFAN vignette's score surface on alba (MA = 7, 30 x 30 cells, through a bin).
  await workspace("alba", "7");
  await page.getByRole("button", { name: /Set up the fit/ }).click();
  await page.getByRole("combobox", { name: "Method" }).selectOption("ELEFAN");
  await box("Linf_range from").fill("7");
  await box("Linf_range to").fill("20");
  await box("Linf_range steps").fill("30");
  await box("K_range to").fill("4");
  await box("K_range steps").fill("30");
  await page.getByRole("combobox", { name: /^method/ }).selectOption("cross");
  await page.getByRole("combobox", { name: /^cross\.date/ }).selectOption("1976-09-19");
  await page.getByRole("combobox", { name: /^cross\.midLength/ }).selectOption("5.5");
  await page.getByRole("button", { name: "Run ELEFAN" }).click();
  await finished();
  await page.evaluate(() => window.scrollTo(0, 0));
  await tall(1000);
  await shoot("surface", () => around(["main"], "section[aria-label='Fit progress']"));

  await writeFile(`${out}shots.json`, `${JSON.stringify(sizes, null, 2)}\n`);
} finally {
  await browser.close();
  await server.close();
}
