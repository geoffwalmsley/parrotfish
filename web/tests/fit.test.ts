// The fit's settings, checks and exports (#24), in Node.js: TropFishR's defaults, the checks
// before a run, the TropFishR and Python calls (the board's R call, word for word, for
// ELEFAN_GA's example), the CSV with every digit, and the settings JSON that loads back.

import type { GaFit } from "parrotfish-wasm";
import { describe, expect, test } from "vitest";
import argsCsv from "../../reference/output/elefan_ga/elefan_ga_example/args.csv?raw";
import parCsv from "../../reference/output/elefan_ga/elefan_ga_example/par.csv?raw";
import resultCsv from "../../reference/output/elefan_ga/elefan_ga_example/result.csv?raw";
import {
  estimatesCsv,
  exportName,
  pythonCall,
  rCall,
  readSettingsJson,
  settingsJson,
} from "../src/app/exports";
import {
  defaultBounds,
  defaultElitism,
  FIT_DEFAULTS,
  type FitSettings,
  type GaRun,
  howItEnded,
  readFit,
} from "../src/app/fit";

/** A `name,value` CSV of R's as numbers, read by name (an unknown name throws). */
function named(csv: string): (name: string) => number {
  const values = new Map(
    csv
      .trim()
      .split("\n")
      .slice(1)
      .map((line) => {
        const [k, v] = line.split(",") as [string, string];
        return [k, v === "TRUE" ? 1 : Number(v)];
      }),
  );
  return (name) => {
    const value = values.get(name);
    if (value === undefined) throw new Error(`no ${name}`);
    return value;
  };
}

/** A one-row CSV with a header, as `named`. */
function row(csv: string): (name: string) => number {
  const [head, values] = csv.trim().split("\n") as [string, string];
  const v = values.split(",");
  return named(["name,value", ...head.split(",").map((k, i) => `${k},${v[i]}`)].join("\n"));
}

const ARGS = named(argsCsv);
const PAR = named(parCsv);
const RESULT = row(resultCsv);

const SYN4_MIDS = Float64Array.from({ length: 72 }, (_, i) => 20.5 + i);

/** ELEFAN_GA's example on synLFQ4 (seed 1111), as the package returns it: R's numbers. */
function exampleRun(overrides: Partial<GaRun> = {}): GaRun {
  const fit = {
    Linf: PAR("Linf"),
    K: PAR("K"),
    tAnchor: PAR("t_anchor"),
    C: PAR("C"),
    ts: PAR("ts"),
    phiL: PAR("phiL"),
    RnMax: RESULT("Rn_max"),
    par: {},
    ncohort: RESULT("ncohort"),
    agemax: RESULT("agemax"),
    seasonalised: true,
    seed: 1111,
    lowPar: { Linf: 70, K: 0.25, tAnchor: 0, C: 0, ts: 0 },
    upPar: { Linf: 90, K: 0.7, tAnchor: 1, C: 1, ts: 1 },
    iter: RESULT("iter"),
    stop: "maxiter",
    bestFitness: new Float64Array(50),
    meanFitness: new Float64Array(50),
  } as unknown as GaFit;
  return {
    method: "ELEFAN_GA",
    id: 1,
    data: {
      fileName: "synLFQ4",
      example: true,
      sha256: "ab".repeat(32),
      unit: "cm",
      leftOut: [],
      fileSamples: 25,
    },
    options: {
      ma: ARGS("MA"),
      addlSqrt: false,
      seasonalised: true,
      lowPar: { Linf: 70, K: 0.25 },
      upPar: { Linf: 90, K: 0.7 },
      popSize: ARGS("popSize"),
      maxiter: ARGS("maxiter"),
      run: ARGS("run"),
      pmutation: 0.1,
      pcrossover: 0.8,
      elitism: null,
      seed: ARGS("seed"),
    },
    fit,
    stoppedAt: null,
    kept: false,
    runCount: 3,
    elapsedMs: 120,
    ...overrides,
  };
}

const EXAMPLE_SETTINGS: FitSettings = {
  ...FIT_DEFAULTS,
  seasonalised: true,
  low: { Linf: "70", K: "0.25" },
  up: { Linf: "90", K: "0.7" },
  ga: { ...FIT_DEFAULTS.ga, popSize: "40", maxiter: "50", run: "20" },
  seed: "1111",
};

describe("TropFishR's defaults", () => {
  test("the bounds: Linf 0.5 and 1.5 times the last mid-length, K 0.01 to 1, the rest 0 to 1", () => {
    const { low, up } = defaultBounds(SYN4_MIDS);
    expect(low).toEqual({ Linf: 45.75, K: 0.01, tAnchor: 0, C: 0, ts: 0 });
    expect(up).toEqual({ Linf: 137.25, K: 1, tAnchor: 1, C: 1, ts: 1 });
  });

  test("elitism: max(1, round(popSize * 0.05)), R's rounding (halves to even)", () => {
    expect(defaultElitism(100)).toBe(5);
    expect(defaultElitism(40)).toBe(2);
    expect(defaultElitism(50)).toBe(2); // round(2.5) is 2 in R
    expect(defaultElitism(70)).toBe(4); // round(3.5) is 4
    expect(defaultElitism(30)).toBe(2); // round(1.5) is 2
    expect(defaultElitism(10)).toBe(1); // round(0.5) is 0, then max(1, 0)
  });

  test("the GA's settings are ELEFAN_GA's defaults, and nothing is sent for a bound left alone", () => {
    const read = readFit(FIT_DEFAULTS, { ma: 5, addlSqrt: false }, SYN4_MIDS);
    expect(read.count).toBe(0);
    expect(read.seed).toBeNull();
    expect(read.options).toEqual({
      ma: 5,
      addlSqrt: false,
      seasonalised: false,
      lowPar: {},
      upPar: {},
      popSize: 100,
      maxiter: 200,
      run: 50,
      pmutation: 0.1,
      pcrossover: 0.8,
      elitism: null,
    });
  });
});

describe("the checks before a run", () => {
  test("the example's settings are read as ELEFAN_GA's arguments", () => {
    const read = readFit(EXAMPLE_SETTINGS, { ma: 11, addlSqrt: false }, SYN4_MIDS);
    expect(read.count).toBe(0);
    expect(read.seed).toBe(1111);
    expect(read.options).toMatchObject({
      seasonalised: true,
      lowPar: { Linf: 70, K: 0.25 },
      upPar: { Linf: 90, K: 0.7 },
      popSize: 40,
      maxiter: 50,
      run: 20,
    });
  });

  test("the board's case: a lower bound above the upper, and elitism above popSize", () => {
    const read = readFit(
      {
        ...EXAMPLE_SETTINGS,
        low: { ...EXAMPLE_SETTINGS.low, K: "0.8" },
        ga: { ...EXAMPLE_SETTINGS.ga, elitism: "60" },
      },
      { ma: 11, addlSqrt: false },
      SYN4_MIDS,
    );
    expect(read.options).toBeNull();
    expect(read.count).toBe(2);
    expect(read.errors.bounds.K).toEqual({
      low: true,
      up: true,
      message: "The lower bound of K (0.8) is above the upper (0.7).",
    });
    expect(read.errors.ga.elitism).toBe("At most popSize (40).");
  });

  test("each setting's type and range", () => {
    const bad = readFit(
      {
        ...FIT_DEFAULTS,
        low: { Linf: "abc" },
        ga: {
          popSize: "0",
          maxiter: "0",
          run: "-1",
          pmutation: "1.5",
          pcrossover: "x",
          elitism: "2.5",
        },
        seed: "2147483648",
      },
      { ma: null, addlSqrt: false },
      SYN4_MIDS,
    );
    expect(bad.errors.bounds.Linf?.low).toBe(true);
    expect(Object.keys(bad.errors.ga).sort()).toEqual(
      ["elitism", "maxiter", "pcrossover", "pmutation", "popSize", "run"].sort(),
    );
    expect(bad.errors.seed).toBeDefined();
    // The bounds, six GA settings, the seed and MA (section 2).
    expect(bad.count).toBe(9);
    // run = 0 is R's (stops after the first generation); seeds are R's integers.
    const ok = readFit(
      { ...FIT_DEFAULTS, ga: { ...FIT_DEFAULTS.ga, run: "0" }, seed: "-2147483647" },
      { ma: 5, addlSqrt: false },
      SYN4_MIDS,
    );
    expect(ok.count).toBe(0);
    expect(ok.seed).toBe(-2147483647);
  });

  test("without seasonalised, C and ts are not searched, nor checked", () => {
    const read = readFit(
      { ...FIT_DEFAULTS, low: { C: "2" }, up: { C: "1" } },
      { ma: 5, addlSqrt: false },
      SYN4_MIDS,
    );
    expect(read.count).toBe(0);
    expect(read.options?.lowPar).toEqual({});
  });
});

describe("the TropFishR and Python calls", () => {
  test("the board's R call for ELEFAN_GA's example, word for word", () => {
    expect(rCall(exampleRun())).toBe(
      [
        "library(TropFishR)",
        "data(synLFQ4)",
        "fit <- ELEFAN_GA(synLFQ4, MA = 11,",
        "  seasonalised = TRUE,",
        "  low_par = list(Linf = 70, K = 0.25,",
        "    t_anchor = 0, C = 0, ts = 0),",
        "  up_par = list(Linf = 90, K = 0.7,",
        "    t_anchor = 1, C = 1, ts = 1),",
        "  popSize = 40, maxiter = 50,",
        "  run = 20, seed = 1111)",
      ].join("\n"),
    );
  });

  test("a file read with read.csv, samples left out, other settings, a stopped run", () => {
    const run = exampleRun({
      data: {
        fileName: "catch 2024.csv",
        example: false,
        sha256: null,
        unit: "cm",
        leftOut: [
          { column: 3, date: "2006-04-03" },
          { column: 8, date: "2006-09-02" },
        ],
        fileSamples: 25,
      },
      stoppedAt: 18,
    });
    run.options = { ...run.options, addlSqrt: true, pmutation: 0.2, elitism: 3 };
    expect(rCall(run)).toBe(
      [
        "library(TropFishR)",
        'csv <- read.csv("catch 2024.csv", check.names = FALSE)',
        "lfq <- list(midLengths = csv[[1]],",
        "  dates = as.Date(names(csv)[-1]),",
        "  catch = as.matrix(csv[-1]))",
        "# Samples left out: 2006-04-03, 2006-09-02",
        "lfq$dates <- lfq$dates[-c(4, 9)]",
        "lfq$catch <- lfq$catch[, -c(4, 9), drop = FALSE]",
        "# Stopped at generation 18 of 50:",
        "# the run with maxiter = 18",
        "fit <- ELEFAN_GA(lfq, MA = 11,",
        "  addl.sqrt = TRUE,",
        "  seasonalised = TRUE,",
        "  low_par = list(Linf = 70, K = 0.25,",
        "    t_anchor = 0, C = 0, ts = 0),",
        "  up_par = list(Linf = 90, K = 0.7,",
        "    t_anchor = 1, C = 1, ts = 1),",
        "  popSize = 40, maxiter = 18,",
        "  pmutation = 0.2, elitism = 3,",
        "  run = 20, seed = 1111)",
      ].join("\n"),
    );
    expect(pythonCall(run)).toBe(
      [
        "import parrotfish",
        "",
        'lfq = parrotfish.LfqData.from_csv("catch 2024.csv")',
        "# Samples left out: 2006-04-03, 2006-09-02",
        "keep = [j for j in range(25) if j not in (3, 8)]",
        "lfq = parrotfish.LfqData(lfq.mid_lengths, lfq.dates[keep], lfq.catch[:, keep])",
        "# Stopped at generation 18 of 50:",
        "# the run with maxiter=18",
        "fit = parrotfish.elefan.fit_ga(lfq, ma=11,",
        "    addl_sqrt=True,",
        "    seasonalised=True,",
        '    low_par={"Linf": 70, "K": 0.25, "t_anchor": 0, "C": 0, "ts": 0},',
        '    up_par={"Linf": 90, "K": 0.7, "t_anchor": 1, "C": 1, "ts": 1},',
        "    pop_size=40, maxiter=18,",
        "    pmutation=0.2, elitism=3,",
        "    run=20, seed=1111)",
        'print(fit["par"], fit["Rn_max"])',
      ].join("\n"),
    );
  });

  test("the Python call for an example names its CSV in the repository", () => {
    const py = pythonCall(exampleRun());
    expect(py).toContain(
      "# TropFishR's synLFQ4 as CSV: parrotfish's reference/output/restructure/synLFQ4_ma11/input.csv",
    );
    expect(py).toContain('lfq = parrotfish.LfqData.from_csv("synLFQ4.csv")');
    expect(py).not.toContain("keep");
  });

  test("not seasonalised: three bounds, seasonalised = FALSE", () => {
    const run = exampleRun();
    run.options = { ...run.options, seasonalised: false };
    run.fit = {
      ...run.fit,
      seasonalised: false,
      lowPar: { Linf: 70, K: 0.25, tAnchor: 0 },
      upPar: { Linf: 90, K: 0.7, tAnchor: 1 },
    };
    const r = rCall(run);
    expect(r).toContain(
      "  seasonalised = FALSE,\n  low_par = list(Linf = 70, K = 0.25,\n    t_anchor = 0),",
    );
  });
});

describe("the exports", () => {
  test("the CSV: every estimate and setting with every digit, the seed, the file and versions", () => {
    const csv = estimatesCsv(
      exampleRun(),
      { parrotfish: "0.1.0", tropfishr: "f64e2c1d7524df498ace0eaf46c34b324242761a" },
      new Date("2026-12-15T00:00:00Z"),
    );
    const rows = new Map(
      csv
        .trim()
        .split("\n")
        .slice(1)
        .map((line) => line.split(",") as [string, string]),
    );
    for (const k of ["Linf", "K", "t_anchor", "C", "ts", "phiL"]) {
      expect(Number(rows.get(k))).toBe(PAR(k));
    }
    expect(Number(rows.get("Rn"))).toBe(RESULT("Rn_max"));
    expect(rows.get("seed")).toBe("1111");
    expect(rows.get("data_file")).toBe("synLFQ4");
    expect(rows.get("data_sha256")).toBe("ab".repeat(32));
    expect(rows.get("result")).toBe("finished: maxiter");
    expect(rows.get("low_par.K")).toBe("0.25");
    expect(rows.get("up_par.t_anchor")).toBe("1");
    expect(rows.get("elitism")).toBe("default");
    expect(rows.get("tropfishr_commit")).toBe("f64e2c1d7524df498ace0eaf46c34b324242761a");
    expect(rows.get("GA_version")).toBe("3.2.5");
    expect(csv).not.toContain("−");
    const stopped = estimatesCsv(
      exampleRun({ stoppedAt: 18 }),
      { parrotfish: "0", tropfishr: "x" },
      new Date(),
    );
    expect(stopped).toContain("result,stopped at generation 18 of 50 (the run with maxiter = 18)");
  });

  test("the file names carry the data, the method, the seed, and a stop", () => {
    expect(exportName(exampleRun())).toBe("parrotfish-synLFQ4-ELEFAN_GA-seed1111");
    expect(exportName(exampleRun({ stoppedAt: 18 }))).toBe(
      "parrotfish-synLFQ4-ELEFAN_GA-seed1111-stopped18",
    );
  });

  test("the settings JSON loads back into the rail as the run's settings", () => {
    const json = settingsJson(exampleRun());
    const read = readSettingsJson(json);
    if ("error" in read) throw new Error(read.error);
    expect(read.settings.ma).toBe("11");
    expect(read.settings.addlSqrt).toBe(false);
    expect(read.settings.fit).toEqual({
      ...FIT_DEFAULTS,
      method: "ELEFAN_GA",
      seasonalised: true,
      low: { Linf: "70", K: "0.25", tAnchor: "0", C: "0", ts: "0" },
      up: { Linf: "90", K: "0.7", tAnchor: "1", C: "1", ts: "1" },
      ga: {
        popSize: "40",
        maxiter: "50",
        run: "20",
        pmutation: "0.1",
        pcrossover: "0.8",
        elitism: "",
      },
      seed: "1111",
    });
    // Loaded, they give the run's options again.
    const again = readFit(read.settings.fit, { ma: 11, addlSqrt: false }, SYN4_MIDS);
    expect(again.seed).toBe(1111);
    expect(again.options).toMatchObject({ popSize: 40, maxiter: 50, run: 20, seasonalised: true });
    // A stopped run's settings are the run with maxiter = g.
    const stopped = JSON.parse(settingsJson(exampleRun({ stoppedAt: 18 })));
    expect(stopped.maxiter).toBe(18);
    expect(stopped.stopped).toEqual({ generation: 18, maxiter: 50 });
  });

  test("a file that is not the settings says so", () => {
    expect(readSettingsJson("{")).toEqual({ error: "This file is not JSON." });
    expect("error" in readSettingsJson('{"a": 1}')).toBe(true);
    expect(
      readSettingsJson('{"format": "parrotfish settings", "method": "ELEFAN_GA_boot"}'),
    ).toEqual({
      error: "These settings are for ELEFAN_GA_boot; the app runs ELEFAN_GA, ELEFAN_SA and ELEFAN.",
    });
  });

  test("how a fit ended, in words", () => {
    expect(howItEnded(exampleRun())).toBe("50 of 50 generations: maxiter reached");
    const byRun = exampleRun();
    byRun.fit = { ...byRun.fit, stop: "run", iter: 37 };
    expect(howItEnded(byRun)).toBe("37 of 50 generations: no gain for 20 (run)");
    expect(howItEnded(exampleRun({ stoppedAt: 18 }))).toBe("Stopped at generation 18 of 50");
  });
});
