// ELEFAN's settings, checks and exports (#108), in Node.js: TropFishR's defaults (`K_range` 0.1 to
// 10 in 100 steps on a log scale, `Linf_range` the last mid-length plus or minus 5), the grid as
// typed, the checks before a run, the TropFishR and Python calls for R's documented example
// (`elefan/elefan_example_cross`), what they say for a stopped run (R scores every cell), the CSV
// with every digit, `score_mat` as R writes it, and the settings JSON that loads back.

import type { RsaFit } from "parrotfish-wasm";
import { describe, expect, test } from "vitest";
import argsCsv from "../../reference/output/elefan/elefan_example_cross/args.csv?raw";
import resultCsv from "../../reference/output/elefan/elefan_example_cross/result.csv?raw";
import scoreMatCsv from "../../reference/output/elefan/elefan_example_cross/score_mat.csv?raw";
import {
  estimatesCsv,
  exportName,
  pythonCall,
  rCall,
  readSettingsJson,
  repeatNote,
  settingsJson,
  surfaceCsv,
} from "../src/app/exports";
import {
  DEFAULT_K_GRID,
  defaultLinfGrid,
  FIT_DEFAULTS,
  type FitSettings,
  howItEnded,
  MAX_CELLS,
  type RsaRun,
  type RsaSettings,
  readRsa,
  readSettings,
  seasonalOf,
  seedOf,
  unitOf,
} from "../src/app/fit";

/** R's `name,value` files: every value of a name, in order. */
function values(csv: string, name: string): string[] {
  return csv
    .trim()
    .split("\n")
    .slice(1)
    .map((line) => line.split(",") as [string, string])
    .filter(([k]) => k === name)
    .map(([, v]) => v);
}
const R = (name: string) => Number(values(resultCsv, name)[0]);

/** R's `score_mat.csv`: `K,<colnames>` and a row per `K`, its name first. */
const SCORE_MAT = (() => {
  const [head, ...rows] = scoreMatCsv.trim().split("\n") as [string, ...string[]];
  const linfNames = head.split(",").slice(1);
  const cells = rows.map((row) => row.split(","));
  return {
    linfNames,
    kNames: cells.map((row) => row[0] as string),
    scores: cells.map((row) => row.slice(1).map(Number)),
  };
})();

const ALBA_MIDS = Float64Array.from({ length: 14 }, (_, i) => 1.5 + i);
const RESTRUCTURE = { ma: 5, addlSqrt: false };

/** The rail's settings for R's example (`?ELEFAN`, fit1): alba, the grid, cross through a bin. */
const EXAMPLE: FitSettings = {
  ...FIT_DEFAULTS,
  method: "ELEFAN",
  rsa: {
    ...FIT_DEFAULTS.rsa,
    linfFrom: "10",
    linfTo: "20",
    linfSteps: "10",
    kTo: "2",
    kSteps: "20",
    method: "cross",
    crossDate: "1976-09-19",
    crossMidLength: "4.5",
  },
};

const rsa = (patch: Partial<RsaSettings>, base: FitSettings = EXAMPLE) =>
  readRsa({ ...base, rsa: { ...base.rsa, ...patch } }, RESTRUCTURE, ALBA_MIDS);

/** R's example as the package returns it (`elefanRsa`): R's numbers. */
function exampleRun(overrides: Partial<RsaRun> = {}, settings: FitSettings = EXAMPLE): RsaRun {
  const read = readRsa(settings, RESTRUCTURE, ALBA_MIDS);
  if (!read.options || read.cells === null) throw new Error("settings");
  const { linfNames, kNames, scores } = SCORE_MAT;
  const fit = {
    Linf: R("Linf"),
    K: R("K"),
    tAnchor: R("t_anchor"),
    C: R("C"),
    ts: R("ts"),
    phiL: R("phiL"),
    RnMax: R("Rn_max"),
    par: {},
    ncohort: R("ncohort"),
    agemax: R("agemax"),
    scoreMat: { data: Float64Array.from(scores.flat()), shape: [kNames.length, linfNames.length] },
    linfs: Float64Array.from(values(argsCsv, "Linf_range"), Number),
    ks: Float64Array.from(values(argsCsv, "K_range"), Number),
    linfNames,
    kNames,
    best: [kNames.indexOf("0.57"), linfNames.indexOf("20")],
    cancelled: false,
  } as unknown as RsaFit;
  return {
    method: "ELEFAN",
    id: 1,
    data: {
      fileName: "alba",
      example: true,
      sha256: "ab".repeat(32),
      unit: "cm",
      leftOut: [],
      fileSamples: 7,
    },
    options: read.options,
    fit,
    nCells: read.cells,
    stoppedAt: null,
    kept: false,
    elapsedMs: 300,
    ...overrides,
  };
}

describe("TropFishR's defaults and the checks before a run", () => {
  test("ELEFAN's defaults: K_range 0.1 to 10 in 100 steps, Linf_range left to R, optimise", () => {
    const read = readSettings({ ...FIT_DEFAULTS, method: "ELEFAN" }, RESTRUCTURE, ALBA_MIDS);
    expect(read.method).toBe("ELEFAN");
    expect(read.count).toBe(0);
    expect(read.options).toEqual({
      ma: 5,
      addlSqrt: false,
      linfFix: null,
      linfGrid: null,
      kGrid: { from: 0.1, to: 10, steps: 100 },
      C: 0,
      ts: 0,
      method: "optimise",
      crossMax: false,
      crossDate: null,
      crossMidLength: null,
    });
    // R's default Linf_range: seq(14.5 - 5, 14.5 + 5, 1), 11 values, by 100 of K.
    expect(defaultLinfGrid(ALBA_MIDS)).toEqual({ from: 9.5, to: 19.5, steps: 11 });
    expect(DEFAULT_K_GRID).toEqual({ from: 0.1, to: 10, steps: 100 });
    expect(read.method === "ELEFAN" && read.cells).toBe(1100);
  });

  test("the grid as typed; a Linf_range field left empty keeps the default's value", () => {
    const read = rsa({});
    expect(read.count).toBe(0);
    expect(read.options?.linfGrid).toEqual({ from: 10, to: 20, steps: 10 });
    expect(read.options?.kGrid).toEqual({ from: 0.1, to: 2, steps: 20 });
    expect(read.options).toMatchObject({
      method: "cross",
      crossMax: false,
      crossDate: "1976-09-19",
      crossMidLength: 4.5,
    });
    expect(read.cells).toBe(200);
    const steps = rsa({ linfFrom: "", linfTo: "", linfSteps: "30" });
    expect(steps.options?.linfGrid).toEqual({ from: 9.5, to: 19.5, steps: 30 });
    // A grid may run downwards, as R's seq() does.
    expect(rsa({ linfFrom: "20", linfTo: "10" }).options?.linfGrid).toEqual({
      from: 20,
      to: 10,
      steps: 10,
    });
    expect(rsa({ kFrom: "", kTo: "", kSteps: "" }).options?.kGrid).toEqual(DEFAULT_K_GRID);
  });

  test("each field's check, in words that stand alone", () => {
    expect(rsa({ linfFrom: "x" }).errors.rsa).toEqual({
      linfFrom: "Linf_range's from is not a number.",
    });
    expect(rsa({ linfTo: "1e" }).errors.rsa.linfTo).toBe("Linf_range's to is not a number.");
    expect(rsa({ linfSteps: "1.5" }).errors.rsa.linfSteps).toBe(
      "Linf_range's steps: a whole number, 1 or more.",
    );
    expect(rsa({ linfSteps: "0" }).count).toBe(1);
    expect(rsa({ kFrom: "0" }).errors.rsa.kFrom).toBe(
      "K_range's from: a number above 0 (it is on a log scale).",
    );
    expect(rsa({ kTo: "-2" }).errors.rsa.kTo).toBe(
      "K_range's to: a number above 0 (it is on a log scale).",
    );
    expect(rsa({ kSteps: "many" }).errors.rsa.kSteps).toBe(
      "K_range's steps: a whole number, 1 or more.",
    );
    expect(rsa({ C: "x" }).errors.rsa.C).toBe("A number; 0 for no seasonal growth.");
    expect(rsa({ ts: "x" }).errors.rsa.ts).toBe("A number; 0 for no seasonal growth.");
    expect(rsa({ C: "", ts: "" }).options).toMatchObject({ C: 0, ts: 0 });
    expect(rsa({ C: "0.5", ts: "0.25" }).options).toMatchObject({ C: 0.5, ts: 0.25 });
    const several = rsa({ linfSteps: "0", kFrom: "0", C: "x" });
    expect(several.count).toBe(3);
    expect(several.options).toBeNull();
    // No MA (section 2's field is wrong): one more to fix.
    expect(readRsa(EXAMPLE, { ma: null, addlSqrt: false }, ALBA_MIDS).count).toBe(1);
  });

  test("a K-scan needs Linf_fix, and its cells are K_range's steps", () => {
    const empty = rsa({ grid: "kscan" });
    expect(empty.errors.rsa).toEqual({ linfFix: "Type the Linf of the K-scan." });
    const scan = rsa({ grid: "kscan", linfFix: "10", linfSteps: "x" });
    expect(scan.count).toBe(0);
    expect(scan.options).toMatchObject({ linfFix: 10, linfGrid: null });
    expect(scan.cells).toBe(20);
  });

  test("the cross method needs its bin, or cross.max", () => {
    const none = rsa({ crossDate: "", crossMidLength: "" });
    expect(none.errors.rsa).toEqual({
      crossDate: "Choose the sample, or tick cross.max.",
      crossMidLength: "Choose the length class, or tick cross.max.",
    });
    const max = rsa({ crossDate: "", crossMidLength: "", crossMax: true });
    expect(max.count).toBe(0);
    expect(max.options).toMatchObject({ crossMax: true, crossDate: null, crossMidLength: null });
    // optimise takes no bin: what was chosen for cross is not posted.
    const optimise = rsa({ method: "optimise", crossMax: true });
    expect(optimise.options).toMatchObject({
      method: "optimise",
      crossMax: false,
      crossDate: null,
      crossMidLength: null,
    });
  });

  test("the app's own limit: at most a million cells", () => {
    expect(MAX_CELLS).toBe(1_000_000);
    expect(rsa({ linfSteps: "1000", kSteps: "1000" }).count).toBe(0);
    const over = rsa({ linfSteps: "1000", kSteps: "1001" });
    expect(over.errors.rsa).toEqual({
      kSteps: "At most 1,000,000 cells, and these steps make 1,001,000: use fewer.",
    });
    expect(over.cells).toBe(1_001_000);
  });
});

describe("the TropFishR and Python calls", () => {
  test("R's example, word for word: the grid as seq() and exp(seq(log())), the bin", () => {
    expect(rCall(exampleRun())).toBe(
      [
        "library(TropFishR)",
        "data(alba)",
        "fit <- ELEFAN(alba, MA = 5,",
        "  Linf_range = seq(10, 20, length.out = 10),",
        "  K_range = exp(seq(log(0.1), log(2), length.out = 20)),",
        '  method = "cross",',
        '  cross.date = as.Date("1976-09-19"),',
        "  cross.midLength = 4.5)",
      ].join("\n"),
    );
    expect(pythonCall(exampleRun())).toBe(
      [
        "import parrotfish",
        "",
        "# TropFishR's alba as CSV: parrotfish's reference/output/restructure/alba_ma5/input.csv",
        'lfq = parrotfish.LfqData.from_csv("alba.csv")',
        "fit = parrotfish.elefan.fit_rsa(lfq, ma=5,",
        "    linf_range=parrotfish.elefan.grid(10, 20, 10),",
        "    k_range=parrotfish.elefan.grid(0.1, 2, 20, log=True),",
        '    method="cross",',
        '    cross_date="1976-09-19",',
        "    cross_mid_length=4.5)",
        'print(fit["par"], fit["Rn_max"])',
      ].join("\n"),
    );
    expect(repeatNote(exampleRun())).toBe("same");
  });

  test("TropFishR's defaults are left out: ELEFAN(alba, MA = 5)", () => {
    const run = exampleRun({}, { ...FIT_DEFAULTS, method: "ELEFAN" });
    expect(rCall(run).split("\n").at(-1)).toBe("fit <- ELEFAN(alba, MA = 5)");
    expect(pythonCall(run)).toContain("fit = parrotfish.elefan.fit_rsa(lfq, ma=5)\n");
  });

  test("a K-scan, cross.max, C and ts, addl.sqrt", () => {
    const settings: FitSettings = {
      ...EXAMPLE,
      rsa: { ...EXAMPLE.rsa, grid: "kscan", linfFix: "10", crossMax: true, C: "0.5", ts: "0.25" },
    };
    const run = exampleRun({}, settings);
    run.options = { ...run.options, addlSqrt: true };
    run.fit = { ...run.fit, C: 0.5, ts: 0.25 };
    expect(rCall(run).split("\n").slice(2)).toEqual([
      "fit <- ELEFAN(alba, MA = 5,",
      "  addl.sqrt = TRUE,",
      "  Linf_fix = 10,",
      "  K_range = exp(seq(log(0.1), log(2), length.out = 20)),",
      "  C = 0.5,",
      "  ts = 0.25,",
      '  method = "cross",',
      "  cross.max = TRUE)",
    ]);
    expect(pythonCall(run).split("\n").slice(4, -1)).toEqual([
      "fit = parrotfish.elefan.fit_rsa(lfq, ma=5,",
      "    addl_sqrt=True,",
      "    linf_fix=10,",
      "    k_range=parrotfish.elefan.grid(0.1, 2, 20, log=True),",
      "    C=0.5,",
      "    ts=0.25,",
      '    method="cross",',
      "    cross_max=True)",
    ]);
    expect(seasonalOf(run)).toBe(true);
    expect(seasonalOf(exampleRun())).toBe(false);
    expect(howItEnded(run)).toBe("20 of 20 values of K scored");
  });

  test("a stopped run: R scores every cell and says so; Python stops at the same cell", () => {
    const run = exampleRun({ stoppedAt: 57 });
    expect(rCall(run)).toContain(
      [
        "# Stopped after 57 of 200 cells in parrotfish: R scores every cell,",
        "# so this call gives the whole grid's estimates. The Python call stops where the app did.",
        "fit <- ELEFAN(alba, MA = 5,",
      ].join("\n"),
    );
    const py = pythonCall(run);
    expect(py).toContain("# Stopped after 57 of 200 cells: progress stops the fit there");
    expect(py).toContain('    cross_mid_length=4.5,\n    progress=lambda p: p["cell"] < 57)');
    expect(repeatNote(run)).toBe("cells");
    expect(howItEnded(run)).toBe("Stopped after 57 of 200 cells");
    expect(howItEnded(exampleRun())).toBe("200 of 200 cells scored");
    expect(exportName(run)).toBe("parrotfish-alba-ELEFAN-stopped57");
  });

  test("ELEFAN draws no random numbers: no seed in the names, cells as its unit", () => {
    expect(exportName(exampleRun())).toBe("parrotfish-alba-ELEFAN");
    expect(seedOf(exampleRun())).toBeNull();
    expect(unitOf(exampleRun())).toBe("cell");
  });
});

describe("the exports", () => {
  const csvRows = (run: RsaRun) =>
    new Map(
      estimatesCsv(
        run,
        { parrotfish: "0.1.0", tropfishr: "f64e2c1d7524df498ace0eaf46c34b324242761a" },
        new Date("2026-12-17T00:00:00Z"),
      )
        .trim()
        .split("\n")
        .slice(1)
        .map((line) => line.split(",") as [string, string]),
    );

  test("the CSV has every digit, and the grid as typed", () => {
    const rows = csvRows(exampleRun());
    expect(rows.get("method")).toBe("ELEFAN");
    expect(rows.get("result")).toBe("finished: 200 cells");
    expect(Number(rows.get("Linf"))).toBe(R("Linf"));
    expect(Number(rows.get("K"))).toBe(R("K"));
    expect(Number(rows.get("t_anchor"))).toBe(R("t_anchor"));
    expect(Number(rows.get("phiL"))).toBe(R("phiL"));
    expect(Number(rows.get("Rn"))).toBe(R("Rn_max"));
    expect(rows.get("ncohort")).toBe("9");
    expect(rows.get("agemax")).toBe("6");
    expect(rows.get("cells")).toBe("200");
    expect(rows.get("MA")).toBe("5");
    expect(rows.get("Linf_fix")).toBe("NA");
    expect(rows.get("Linf_range.from")).toBe("10");
    expect(rows.get("Linf_range.to")).toBe("20");
    expect(rows.get("Linf_range.length.out")).toBe("10");
    expect(rows.get("K_range.from")).toBe("0.1");
    expect(rows.get("K_range.to")).toBe("2");
    expect(rows.get("K_range.length.out")).toBe("20");
    expect(rows.get("K_range.log")).toBe("TRUE");
    expect(rows.get("method_t_anchor")).toBe("cross");
    expect(rows.get("cross.date")).toBe("1976-09-19");
    expect(rows.get("cross.midLength")).toBe("4.5");
    expect(rows.get("cross.max")).toBe("FALSE");
    expect(rows.get("tropfishr_commit")).toBe("f64e2c1d7524df498ace0eaf46c34b324242761a");
    expect(rows.has("seed")).toBe(false);
  });

  test("the CSV of R's defaults, a K-scan and a stopped run", () => {
    const defaults = csvRows(exampleRun({}, { ...FIT_DEFAULTS, method: "ELEFAN" }));
    expect(defaults.get("Linf_range")).toBe("default");
    expect(defaults.get("K_range.length.out")).toBe("100");
    expect(defaults.get("method_t_anchor")).toBe("optimise");
    expect(defaults.get("cross.date")).toBe("NULL");
    expect(defaults.get("cross.midLength")).toBe("NULL");
    const scan = csvRows(
      exampleRun({}, { ...EXAMPLE, rsa: { ...EXAMPLE.rsa, grid: "kscan", linfFix: "10" } }),
    );
    expect(scan.get("Linf_fix")).toBe("10");
    expect(scan.has("Linf_range")).toBe(false);
    expect(scan.has("Linf_range.from")).toBe(false);
    expect(csvRows(exampleRun({ stoppedAt: 57 })).get("result")).toBe(
      "stopped after 57 of 200 cells (the best of those scored)",
    );
  });

  test("the score surface's CSV is R's score_mat: its names, a row per K, every digit", () => {
    const run = exampleRun();
    const lines = surfaceCsv(run.fit).trimEnd().split("\n");
    const theirs = scoreMatCsv.trim().split("\n");
    expect(lines.length).toBe(theirs.length);
    expect(lines[0]).toBe(theirs[0]);
    lines.slice(1).forEach((line, i) => {
      const [name, ...scores] = line.split(",");
      const [rName, ...rScores] = (theirs[i + 1] as string).split(",");
      expect(name).toBe(rName);
      expect(scores.map(Number)).toEqual(rScores.map(Number));
    });
    // A cell not scored (a stopped run; NaN from the package) is NA, as in the app's other CSVs.
    const stopped = exampleRun({ stoppedAt: 199 });
    stopped.fit.scoreMat.data[199] = Number.NaN;
    expect(surfaceCsv(stopped.fit).trimEnd().split("\n").at(-1)?.split(",").at(-1)).toBe("NA");
  });

  test("the settings JSON loads back into the rail as the run's settings", () => {
    const read = readSettingsJson(settingsJson(exampleRun()));
    if ("error" in read) throw new Error(read.error);
    expect(read.settings.ma).toBe("5");
    expect(read.settings.fit.method).toBe("ELEFAN");
    expect(read.settings.fit.rsa).toEqual(EXAMPLE.rsa);
    const again = readRsa(read.settings.fit, RESTRUCTURE, ALBA_MIDS);
    expect(again.options).toEqual(exampleRun().options);

    // R's defaults (no Linf_range), a K-scan with cross.max, and a stopped run.
    const defaults = readSettingsJson(
      settingsJson(exampleRun({}, { ...FIT_DEFAULTS, method: "ELEFAN" })),
    );
    if ("error" in defaults) throw new Error(defaults.error);
    expect(defaults.settings.fit.rsa).toEqual(FIT_DEFAULTS.rsa);
    const kscan: FitSettings = {
      ...EXAMPLE,
      rsa: { ...EXAMPLE.rsa, grid: "kscan", linfFix: "10", crossMax: true, C: "0.5" },
    };
    const scan = readSettingsJson(settingsJson(exampleRun({}, kscan)));
    if ("error" in scan) throw new Error(scan.error);
    expect(scan.settings.fit.rsa).toMatchObject({
      grid: "kscan",
      linfFix: "10",
      crossMax: true,
      C: "0.5",
      kTo: "2",
      kSteps: "20",
    });
    expect(readRsa(scan.settings.fit, RESTRUCTURE, ALBA_MIDS).options).toEqual(
      exampleRun({}, kscan).options,
    );
    const stopped = JSON.parse(settingsJson(exampleRun({ stoppedAt: 57 })));
    expect(stopped.method).toBe("ELEFAN");
    expect(stopped.stopped).toEqual({ cell: 57, cells: 200 });
    expect(stopped.K_range).toEqual({ from: 0.1, to: 2, "length.out": 20, log: true });
  });
});
