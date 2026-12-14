// The colour tokens and their contrast (DESIGN.md, "Colour"; #21 moves this check from
// docs/design/build_boards.py into the web app's tests). The values in src/styles/tokens.css must
// be DESIGN.md's, light and dark, and the boards' (build_boards.py's TOKENS); every contrast pair
// of DESIGN.md's table must reach its minimum (WCAG 2.1 AA: 4.5:1 text, 3:1 UI and graphics)
// with the CSS's values, and the ratios the table prints must be the ones these values give.

import { readFileSync } from "node:fs";
import { describe, expect, test } from "vitest";

const read = (path: string) => readFileSync(new URL(path, import.meta.url), "utf8");
const design = read("../../DESIGN.md");
const css = read("../src/styles/tokens.css");
const boards = read("../../docs/design/build_boards.py");

type Tokens = Map<string, string>;

/** DESIGN.md's colour table: token, light, dark. */
function designTokens(): { light: Tokens; dark: Tokens } {
  const light: Tokens = new Map();
  const dark: Tokens = new Map();
  for (const m of design.matchAll(
    /^\| `(--[a-z0-9-]+)` \| `(#[0-9a-f]{6})` \| `(#[0-9a-f]{6})` \|/gm,
  )) {
    light.set(m[1] as string, m[2] as string);
    dark.set(m[1] as string, m[3] as string);
  }
  return { light, dark };
}

/** The declarations of the CSS rule whose selector is `selector` (exactly). */
function cssBlock(selector: string): Tokens {
  const start = css.indexOf(`${selector} {`);
  expect(start, `tokens.css has no rule for ${selector}`).toBeGreaterThanOrEqual(0);
  const body = css.slice(start + selector.length + 2, css.indexOf("}", start));
  const tokens: Tokens = new Map();
  for (const m of body.matchAll(/(--[a-z0-9-]+):\s*(#[0-9a-f]{6});/g)) {
    tokens.set(m[1] as string, m[2] as string);
  }
  return tokens;
}

/** build_boards.py's TOKENS, light or dark. */
function boardTokens(theme: "light" | "dark"): Tokens {
  const start = boards.indexOf(`"${theme}": {`, boards.indexOf("TOKENS = {"));
  const body = boards.slice(start, boards.indexOf("}", start));
  const tokens: Tokens = new Map();
  for (const m of body.matchAll(/"(--[a-z0-9-]+)": "(#[0-9a-f]{6})"/g)) {
    tokens.set(m[1] as string, m[2] as string);
  }
  return tokens;
}

const sorted = (tokens: Tokens) => Object.fromEntries([...tokens].sort());

function luminance(hex: string): number {
  const [r, g, b] = [1, 3, 5].map((i) => {
    const c = Number.parseInt(hex.slice(i, i + 2), 16) / 255;
    return c <= 0.03928 ? c / 12.92 : ((c + 0.055) / 1.055) ** 2.4;
  }) as [number, number, number];
  return 0.2126 * r + 0.7152 * g + 0.0722 * b;
}

/** WCAG 2.1's contrast ratio. */
function contrast(a: string, b: string): number {
  const [hi, lo] = [luminance(a), luminance(b)].sort((x, y) => y - x) as [number, number];
  return (hi + 0.05) / (lo + 0.05);
}

const tokens = designTokens();
const light = cssBlock(':root,\n[data-theme="light"]');
const dark = cssBlock('[data-theme="dark"]');
const systemDark = cssBlock('  :root:not([data-theme="light"])');

describe("tokens.css", () => {
  test("has DESIGN.md's 34 tokens", () => {
    expect(tokens.light.size).toBe(34);
  });

  test("light (:root) is DESIGN.md's light column", () => {
    expect(sorted(light)).toEqual(sorted(tokens.light));
  });

  test('dark ([data-theme="dark"]) is DESIGN.md\'s dark column', () => {
    expect(sorted(dark)).toEqual(sorted(tokens.dark));
  });

  test("the system's dark theme (prefers-color-scheme) has the same values", () => {
    expect(css).toMatch(
      /@media \(prefers-color-scheme: dark\) \{\s*:root:not\(\[data-theme="light"\]\)/,
    );
    expect(sorted(systemDark)).toEqual(sorted(tokens.dark));
  });

  test("the boards (build_boards.py's TOKENS) have the same values", () => {
    expect(sorted(boardTokens("light"))).toEqual(sorted(tokens.light));
    expect(sorted(boardTokens("dark"))).toEqual(sorted(tokens.dark));
  });
});

/** DESIGN.md's contrast table: foreground, background, the minimum, and the ratios it states. */
const pairs = [
  ...design.matchAll(
    /^\| `(--[a-z0-9-]+)` \| `(--[a-z0-9-]+)` \| ([0-9.]+):1 \| ([0-9.]+) \| ([0-9.]+) \| (.+?) \|$/gm,
  ),
].map((m) => ({
  fg: m[1] as string,
  bg: m[2] as string,
  need: Number(m[3]),
  stated: { light: m[4] as string, dark: m[5] as string },
  role: m[6] as string,
}));

describe("contrast", () => {
  test("DESIGN.md lists the 29 pairs", () => {
    expect(pairs).toHaveLength(29);
  });

  for (const { fg, bg, need, stated, role } of pairs) {
    for (const [theme, values] of [
      ["light", light],
      ["dark", dark],
    ] as const) {
      test(`${role}: ${fg} on ${bg}, ${theme}, at least ${need}:1`, () => {
        const ratio = contrast(values.get(fg) as string, values.get(bg) as string);
        expect(ratio).toBeGreaterThanOrEqual(need);
        // DESIGN.md's figure is this ratio to 2 decimals.
        expect(ratio.toFixed(2)).toBe(stated[theme]);
      });
    }
  }
});
