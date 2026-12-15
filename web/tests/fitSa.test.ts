// ELEFAN_SA's settings, checks and exports (#107), in Node.js: TropFishR's defaults (`init_par`
// with `Linf = 50` whatever the data), GenSA's checks before a run, the TropFishR and Python calls
// for R's documented example (`elefansa/sa_synlfq4_example`), what they say when R cannot repeat
// a run (another seed, a run its time limit ended), a stopped run as `maxit = k + 1`, the CSV with
// every digit, and the settings JSON that loads back.

import type { SaFit } from "parrotfish-wasm";
import { describe, expect, test } from "vitest";
import runsCsv from "../../reference/output/elefansa/sa_synlfq4_example/runs.csv?raw";
import {
  estimatesCsv,
  exportName,
  pythonCall,
  rCall,
  readSettingsJson,
  repeatNote,
  settingsJson,
} from "../src/app/exports";
import {
  FIT_DEFAULTS,
  type FitSettings,
  GENSA_SEED,
  howItEnded,
  readSa,
  readSettings,
  type SaRun,
  saMaxitOf,
} from "../src/app/fit";

/** R's one-row `runs.csv`, by column name. */
const RUN = (() => {
  const [head, values] = runsCsv.trim().split("\n") as [string, string];
  const v = values.split(",");
  return new Map(head.split(",").map((k, i) => [k, Number(v[i])]));
})();
const R = (name: string) => {
  const value = RUN.get(name);
  if (value === undefined) throw new Error(`no ${name}`);
  return value;
};

const SYN4_MIDS = Float64Array.from({ length: 72 }, (_, i) => 20.5 + i);
const ALBA_MIDS = Float64Array.from({ length: 14 }, (_, i) => 1.5 + i);

/** The rail's settings for R's example: synLFQ4, seasonalised, its start and bounds, maxit 200. */
const EXAMPLE: FitSettings = {
  ...FIT_DEFAULTS,
  method: "ELEFAN_SA",
  seasonalised: true,
  init: { Linf: "75", K: "0.5", tAnchor: "0.5", C: "0.5", ts: "0.5" },
  low: { Linf: "70", K: "0.3", tAnchor: "0", C: "0", ts: "0" },
  up: { Linf: "90", K: "0.7", tAnchor: "1", C: "1", ts: "1" },
  sa: { ...FIT_DEFAULTS.sa, saTime: "", maxit: "200" },
};

const RESTRUCTURE = { ma: 11, addlSqrt: false };

/** R's example as the package returns it (`elefanSa`): R's numbers. */
function exampleRun(overrides: Partial<SaRun> = {}): SaRun {
  const read = readSa(EXAMPLE, RESTRUCTURE, SYN4_MIDS);
  if (!read.options) throw new Error("settings");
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
    seasonalised: true,
    seed: GENSA_SEED,
    iter: 200,
    stop: "maxit",
    scoreTrace: new Float64Array(R("evaluations")),
  } as unknown as SaFit;
  return {
    method: "ELEFAN_SA",
    id: 1,
    data: {
      fileName: "synLFQ4",
      example: true,
      sha256: "ab".repeat(32),
      unit: "cm",
      leftOut: [],
      fileSamples: 25,
    },
    options: read.options,
    fit,
    stoppedAt: null,
    kept: false,
    best: [0.1, 0.2],
    temperature: 12.5,
    evaluations: R("evaluations"),
    maxit: 200,
    elapsedMs: 300,
    ...overrides,
  };
}

describe("TropFishR's defaults and GenSA's checks", () => {
  test("ELEFAN_SA's defaults: init_par Linf 50 whatever the data, SA_time 60, GenSA's seed", () => {
    const read = readSa(
      { ...FIT_DEFAULTS, method: "ELEFAN_SA" },
      { ma: 7, addlSqrt: false },
      ALBA_MIDS,
    );
    expect(read.count).toBe(0);
    expect(read.options).toEqual({
      ma: 7,
      addlSqrt: false,
      seasonalised: false,
      initPar: { Linf: 50, K: 0.5, tAnchor: 0.5 },
      lowPar: { Linf: 14.5 * 0.5, K: 0.01, tAnchor: 0 },
      upPar: { Linf: 14.5 * 1.5, K: 1, tAnchor: 1 },
      saTime: 60,
      maxit: null,
      nbStopImprovement: null,
      saTemp: 1e5,
      seed: 100377,
    });
    // alba's bounds are 7.25 to 21.75: R's start is outside them, which R allows.
    expect(read.outside).toEqual([{ param: "Linf", init: 50, low: 7.25, up: 21.75 }]);
  });

  test("the example's settings as elefanSa's options; readSettings follows the method", () => {
    const read = readSettings(EXAMPLE, RESTRUCTURE, SYN4_MIDS);
    expect(read.method).toBe("ELEFAN_SA");
    expect(read.options).toMatchObject({
      seasonalised: true,
      initPar: { Linf: 75, K: 0.5, tAnchor: 0.5, C: 0.5, ts: 0.5 },
      lowPar: { Linf: 70, K: 0.3, tAnchor: 0, C: 0, ts: 0 },
      upPar: { Linf: 90, K: 0.7, tAnchor: 1, C: 1, ts: 1 },
      saTime: null,
      maxit: 200,
    });
    expect(readSettings({ ...EXAMPLE, method: "ELEFAN_GA" }, RESTRUCTURE, SYN4_MIDS).method).toBe(
      "ELEFAN_GA",
    );
  });

  test("a lower bound not below the upper fails, as in GenSA; C and ts only when seasonalised", () => {
    const equal = readSa({ ...EXAMPLE, low: { ...EXAMPLE.low, K: "0.7" } }, RESTRUCTURE, SYN4_MIDS);
    expect(equal.options).toBeNull();
    expect(equal.count).toBe(1);
    expect(equal.errors.bounds.K?.message).toBe(
      "The lower bound of K (0.7) is not below the upper (0.7).",
    );
    const start = readSa({ ...EXAMPLE, init: { Linf: "x" } }, RESTRUCTURE, SYN4_MIDS);
    expect(start.errors.bounds.Linf).toMatchObject({ init: true, low: false, up: false });
    const plain = readSa(
      { ...EXAMPLE, seasonalised: false, low: { C: "1" }, up: { C: "0" } },
      RESTRUCTURE,
      SYN4_MIDS,
    );
    expect(plain.count).toBe(0);
    expect(Object.keys(plain.options?.initPar ?? {})).toEqual(["Linf", "K", "tAnchor"]);
  });

  test("each setting's type and range; empty is R's NULL", () => {
    const sa = (patch: Partial<FitSettings["sa"]>) =>
      readSa({ ...EXAMPLE, sa: { ...EXAMPLE.sa, ...patch } }, RESTRUCTURE, SYN4_MIDS);
    expect(sa({ saTime: "0" }).errors.sa.saTime).toBe("Seconds, above 0; empty for no time limit.");
    expect(sa({ saTime: "2.5" }).options?.saTime).toBe(2.5);
    expect(sa({ maxit: "0" }).errors.sa.maxit).toBe(
      "A whole number, 1 or more; empty for GenSA's 5000.",
    );
    expect(sa({ maxit: "" }).options?.maxit).toBeNull();
    expect(sa({ nbStopImprovement: "2.5" }).errors.sa.nbStopImprovement).toBeDefined();
    expect(sa({ nbStopImprovement: "7" }).options?.nbStopImprovement).toBe(7);
    expect(sa({ saTemp: "0" }).errors.sa.saTemp).toBe("A number above 0.");
    expect(sa({ seed: "" }).options?.seed).toBe(100377);
    expect(sa({ seed: "4294967295" }).options?.seed).toBe(4294967295);
    expect(sa({ seed: "4294967296" }).errors.sa.seed).toBe(
      "A whole number from 0 to 4294967295; empty for R's 100377.",
    );
    expect(sa({ seed: "-1" }).count).toBe(1);
    expect(readSa(EXAMPLE, { ma: null, addlSqrt: false }, SYN4_MIDS).count).toBe(1);
  });
});

describe("the TropFishR and Python calls", () => {
  test("R's example, which R repeats: SA_time = NULL and maxit, no seed", () => {
    expect(rCall(exampleRun())).toBe(
      [
        "library(TropFishR)",
        "data(synLFQ4)",
        "fit <- ELEFAN_SA(synLFQ4, MA = 11,",
        "  seasonalised = TRUE,",
        "  init_par = list(Linf = 75, K = 0.5,",
        "    t_anchor = 0.5, C = 0.5, ts = 0.5),",
        "  low_par = list(Linf = 70, K = 0.3,",
        "    t_anchor = 0, C = 0, ts = 0),",
        "  up_par = list(Linf = 90, K = 0.7,",
        "    t_anchor = 1, C = 1, ts = 1),",
        "  SA_time = NULL, maxit = 200)",
      ].join("\n"),
    );
    expect(pythonCall(exampleRun())).toBe(
      [
        "import parrotfish",
        "",
        "# TropFishR's synLFQ4 as CSV: parrotfish's reference/output/restructure/synLFQ4_ma11/input.csv",
        'lfq = parrotfish.LfqData.from_csv("synLFQ4.csv")',
        "fit = parrotfish.elefan.fit_sa(lfq, ma=11,",
        "    seasonalised=True,",
        '    init_par={"Linf": 75, "K": 0.5, "t_anchor": 0.5, "C": 0.5, "ts": 0.5},',
        '    low_par={"Linf": 70, "K": 0.3, "t_anchor": 0, "C": 0, "ts": 0},',
        '    up_par={"Linf": 90, "K": 0.7, "t_anchor": 1, "C": 1, "ts": 1},',
        "    sa_time=None, maxit=200, seed=100377)",
        'print(fit["par"], fit["Rn_max"])',
      ].join("\n"),
    );
    expect(repeatNote(exampleRun())).toBe("same");
  });

  test("a run that ended before its time limit: the calls drop SA_time and say why", () => {
    const run = exampleRun();
    run.options = { ...run.options, saTime: 60, nbStopImprovement: 7, saTemp: 1, addlSqrt: true };
    run.fit = { ...run.fit, stop: "nbStopImprovement", iter: 31 };
    const r = rCall(run);
    expect(r).toContain("# No time limit: this run ended before its 60 s (nbStopImprovement)");
    expect(r).toContain("  addl.sqrt = TRUE,");
    expect(r).toContain("  SA_time = NULL, maxit = 200, nb.stop.improvement = 7, SA_temp = 1)");
    expect(pythonCall(run)).toContain(
      "    sa_time=None, maxit=200, nb_stop_improvement=7, sa_temp=1, seed=100377)",
    );
    expect(howItEnded(run)).toBe("31 of 200 steps: no better score for 7 (nb.stop.improvement)");
  });

  test("a run its time limit ended, and another seed: R cannot repeat them, and the calls say so", () => {
    const timed = exampleRun();
    timed.options = { ...timed.options, saTime: 60, maxit: null };
    timed.fit = { ...timed.fit, stop: "saTime", iter: 812 };
    timed.maxit = 5000;
    const r = rCall(timed);
    expect(r).toContain("# Ended by its time limit (60 s) at step 812: a run with");
    expect(r).toContain("  SA_time = 60)");
    expect(repeatNote(timed)).toBe("time");
    expect(howItEnded(timed)).toBe("812 steps in 60 s: SA_time reached");

    const seeded = exampleRun();
    seeded.options = { ...seeded.options, seed: 42 };
    expect(rCall(seeded)).toContain(
      "# parrotfish ran GenSA with seed 42; R's GenSA always uses 100377,",
    );
    expect(pythonCall(seeded)).toContain("seed=42)");
    expect(pythonCall(seeded)).not.toContain("always uses");
    expect(repeatNote(seeded)).toBe("seed");
  });

  test("a stopped run is the run with maxit = k + 1 and no time limit", () => {
    const run = exampleRun({ stoppedAt: 5 });
    run.options = { ...run.options, saTime: 60 };
    run.fit = { ...run.fit, stop: "cancelled", iter: 5 };
    expect(saMaxitOf(run)).toBe(6);
    expect(rCall(run)).toContain(
      "# Stopped at step 5 of 200:\n# the run with maxit = 6 and no time limit",
    );
    expect(rCall(run)).toContain("  SA_time = NULL, maxit = 6)");
    expect(pythonCall(run)).toContain("sa_time=None, maxit=6, seed=100377)");
    expect(howItEnded(run)).toBe("Stopped at step 5 of 200");
    expect(exportName(run)).toBe("parrotfish-synLFQ4-ELEFAN_SA-seed100377-stopped5");
  });
});

describe("the exports", () => {
  test("the CSV has every digit, the settings, GenSA's version, and NULL for what was not set", () => {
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
    expect(rows.get("method")).toBe("ELEFAN_SA");
    expect(rows.get("result")).toBe("finished: maxit");
    expect(Number(rows.get("Linf"))).toBe(R("Linf"));
    expect(Number(rows.get("K"))).toBe(R("K"));
    expect(Number(rows.get("t_anchor"))).toBe(R("t_anchor"));
    expect(Number(rows.get("C"))).toBe(R("C"));
    expect(Number(rows.get("Rn"))).toBe(R("Rn_max"));
    expect(rows.get("evaluations")).toBe("2123");
    expect(rows.get("steps")).toBe("200");
    expect(rows.get("seed")).toBe("100377");
    expect(rows.get("init_par.Linf")).toBe("75");
    expect(rows.get("low_par.K")).toBe("0.3");
    expect(rows.get("SA_time")).toBe("NULL");
    expect(rows.get("maxit")).toBe("200");
    expect(rows.get("nb.stop.improvement")).toBe("NULL");
    expect(rows.get("SA_temp")).toBe("100000");
    expect(rows.get("GenSA_version")).toBe("1.1.15");
    expect(rows.has("popSize")).toBe(false);
  });

  test("the settings JSON loads back into the rail as the run's settings", () => {
    const read = readSettingsJson(settingsJson(exampleRun()));
    if ("error" in read) throw new Error(read.error);
    expect(read.settings.ma).toBe("11");
    expect(read.settings.fit).toEqual({
      ...EXAMPLE,
      init: { Linf: "75", K: "0.5", tAnchor: "0.5", C: "0.5", ts: "0.5" },
      sa: { saTime: "", maxit: "200", nbStopImprovement: "", saTemp: "100000", seed: "100377" },
    });
    const again = readSa(read.settings.fit, RESTRUCTURE, SYN4_MIDS);
    expect(again.options).toEqual(exampleRun().options);
    // A stopped run's settings are the run with maxit = k + 1 and no time limit.
    const stopped = JSON.parse(settingsJson(exampleRun({ stoppedAt: 5 })));
    expect(stopped.maxit).toBe(6);
    expect(stopped.SA_time).toBeNull();
    expect(stopped.stopped).toEqual({ step: 5, maxit: 200 });
  });
});
