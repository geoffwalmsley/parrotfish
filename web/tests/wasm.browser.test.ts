// The WebAssembly package in Chrome, as the app loads it: on the main thread (src/wasm/
// parrotfish.ts) and in the ELEFAN worker (src/wasm/elefanWorker.ts), against TropFishR's own
// outputs in reference/output/ (bit for bit, as on wasm32 in Node.js: TECHNICAL.md, "WebAssembly
// API"). Also that nothing is requested from another origin.

import type { GaProgress } from "parrotfish-wasm";
import { expect, test } from "vitest";
import albaArgs from "../../reference/output/elefan_ga/elefan_ga_defaults_alba/args.csv?raw";
import albaInput from "../../reference/output/elefan_ga/elefan_ga_defaults_alba/input.csv?raw";
import albaPar from "../../reference/output/elefan_ga/elefan_ga_defaults_alba/par.csv?raw";
import albaResult from "../../reference/output/elefan_ga/elefan_ga_defaults_alba/result.csv?raw";
import exampleArgs from "../../reference/output/elefan_ga/elefan_ga_example/args.csv?raw";
import exampleInput from "../../reference/output/elefan_ga/elefan_ga_example/input.csv?raw";
import synInput from "../../reference/output/restructure/synLFQ4_ma11/input.csv?raw";
import synRcounts from "../../reference/output/restructure/synLFQ4_ma11/rcounts.csv?raw";
import synSummary from "../../reference/output/restructure/synLFQ4_ma11/summary.csv?raw";
import { elefanWorker } from "../src/wasm/elefanWorker";
import { loadParrotfish } from "../src/wasm/parrotfish";

/** A two-column `name,value` CSV of R's, as numbers. */
function named(csv: string): Record<string, number> {
  const rows = csv.trim().split("\n").slice(1);
  return Object.fromEntries(rows.map((row) => row.split(",")).map(([k, v]) => [k, Number(v)]));
}

/** A one-row CSV of R's with a header, as numbers. */
function record(csv: string): Record<string, number> {
  const [head, row] = csv.trim().split("\n") as [string, string];
  const values = row.split(",");
  return Object.fromEntries(head.split(",").map((k, i) => [k, Number(values[i])]));
}

test("the package loads on the main thread and restructures synLFQ4 as R does", async () => {
  const pf = await loadParrotfish();
  expect(pf.version()).toMatch(/^\d+\.\d+\.\d+/);
  using lfq = pf.LfqData.fromCsv(synInput);
  expect([lfq.nLengths, lfq.nSamples]).toEqual([72, 25]);

  const r = pf.lfqRestructure(lfq, { ma: 11 });
  const expected = synRcounts
    .trim()
    .split("\n")
    .slice(1)
    .flatMap((row) => row.split(",").slice(1).map(Number));
  expect(Array.from(r.rcounts.data)).toEqual(expected); // every score, bit for bit
  expect(r.asp).toBe(record(synSummary).ASP);
});

test("the worker fits ELEFAN_GA on alba as R does (TropFishR's defaults, seed 1)", async () => {
  const pf = await loadParrotfish();
  using lfq = pf.LfqData.fromCsv(albaInput);
  const generations: GaProgress[] = [];
  const fit = await elefanWorker().elefanGa(
    lfq,
    { seed: named(albaArgs).seed as number },
    { onProgress: (g) => generations.push(g) },
  );
  const par = named(albaPar);
  expect([fit.Linf, fit.K, fit.tAnchor]).toEqual([par.Linf, par.K, par.t_anchor]);
  expect(fit.phiL).toBeCloseTo(par.phiL as number, 12);
  expect(fit.iter).toBe(record(albaResult).iter);
  expect(generations).toHaveLength(fit.iter);
});

test("Stop in the worker keeps the fit so far (stopSignal, read between generations)", async () => {
  const pf = await loadParrotfish();
  const args = named(exampleArgs);
  using lfq = pf.LfqData.fromCsv(exampleInput);
  const stop = new AbortController();
  let last: GaProgress | undefined;
  const fit = await elefanWorker().elefanGa(
    lfq,
    { seasonalised: true, popSize: 40, maxiter: 50, run: 50, ma: 11, seed: args.seed as number },
    {
      onProgress: (g) => {
        last = g;
        if (g.iter === 3) stop.abort();
      },
      stopSignal: stop.signal,
    },
  );
  expect(fit.stop).toBe("cancelled");
  expect(fit.iter).toBeGreaterThanOrEqual(3);
  expect(fit.iter).toBeLessThan(50);
  expect(fit.iter).toBe(last?.iter);
});

test("nothing was requested from another origin", () => {
  const origins = performance
    .getEntriesByType("resource")
    .map((entry) => new URL(entry.name).origin)
    .filter((origin) => origin !== window.location.origin);
  expect(origins).toEqual([]);
});
