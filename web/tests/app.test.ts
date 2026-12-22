// The pages' routes, the data summary of the app bar, and the theme key shared with
// public/theme-init.js.

import { readFileSync } from "node:fs";
import { expect, test } from "vitest";
import { hrefOf, routeOf } from "../src/app/routes.ts";
import { loadedData, summarise } from "../src/app/store.ts";
import { THEME_STORAGE_KEY } from "../src/theme/theme.ts";

test("the hash names the page; anything else is Home", () => {
  expect(routeOf("#/analysis")).toBe("workspace");
  expect(routeOf("#/load")).toBe("load");
  expect(routeOf("")).toBe("home");
  expect(routeOf("#/")).toBe("home");
  expect(routeOf("#/nowhere")).toBe("home");
  expect(routeOf(hrefOf("workspace"))).toBe("workspace");
  expect(routeOf(hrefOf("load"))).toBe("load");
  expect(routeOf(hrefOf("home"))).toBe("home");
});

test("the summary counts classes and samples, and spans the dates in any order", () => {
  const data = loadedData({
    fileName: "x.csv",
    file: {
      midLengths: new Float64Array([1.5, 2.5, 3.5]),
      dates: ["2024-03-01", "2023-12-31", "2024-01-15"],
      catch: { data: new Float64Array(9), shape: [3, 3] },
    },
  });
  expect(summarise(data)).toEqual({
    fileName: "x.csv",
    nLengths: 3,
    nSamples: 3,
    firstDate: "2023-12-31",
    lastDate: "2024-03-01",
  });
});

test("public/theme-init.js reads the key the toggle writes", () => {
  const script = readFileSync(new URL("../public/theme-init.js", import.meta.url), "utf8");
  expect(script).toContain(`localStorage.getItem("${THEME_STORAGE_KEY}")`);
});
