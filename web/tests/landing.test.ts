// Home's screenshots (#180): each one is there in light and dark, and is twice the size that
// shots.json gives the page (scripts/screenshots.mjs writes both).

import { readFileSync } from "node:fs";
import { expect, test } from "vitest";
import sizes from "../src/assets/landing/shots.json" with { type: "json" };

/** The canvas size of a WebP file in the extended format (VP8X), which Chrome writes. */
function webpSize(bytes: Uint8Array): { width: number; height: number } {
  const text = (at: number) => String.fromCharCode(...bytes.subarray(at, at + 4));
  expect([text(0), text(8), text(12)]).toEqual(["RIFF", "WEBP", "VP8X"]);
  const uint24 = (at: number) =>
    (bytes[at] as number) | ((bytes[at + 1] as number) << 8) | ((bytes[at + 2] as number) << 16);
  return { width: uint24(24) + 1, height: uint24(27) + 1 };
}

test.each(Object.entries(sizes))(
  "the %s screenshot is there in both themes, at 2x",
  (name, size) => {
    for (const theme of ["light", "dark"]) {
      const file = new URL(`../src/assets/landing/${name}-${theme}.webp`, import.meta.url);
      const bytes = readFileSync(file);
      expect(webpSize(bytes)).toEqual({ width: size.width * 2, height: size.height * 2 });
      // Small enough for a slow connection.
      expect(bytes.length).toBeLessThan(300_000);
    }
  },
);

test("the page has the six screenshots it shows", () => {
  expect(Object.keys(sizes).sort()).toEqual([
    "check",
    "fit",
    "report",
    "restructure",
    "surface",
    "workspace",
  ]);
});
