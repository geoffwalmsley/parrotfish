// The bootstrap through the JavaScript API: lfqResample, elefanGaBoot and elefanSaBoot (and
// ElefanGaBootRun and ElefanSaBootRun, a step at a time), bootSummary, bootUniSummary and
// catchCurveBoot, against TropFishR's outputs in reference/output/{lfqresample, elefan_ga_boot,
// elefan_sa_boot, bootsummary, bootunisummary, catchcurve_boot}/, at the tiers of the Rust parity
// tests (crates/parrotfish-core/tests/parity/boot.rs, sa_boot.rs, boot_summary.rs,
// boot_uni_summary.rs, catchcurve_boot.rs; TECHNICAL.md, "Tolerance tiers"):
// - EXACT, bit for bit: the resampled counts; each resample's seed, Linf, K, tAnchor, C, ts,
//   agemax, generations and ncohort, and its data (lfqResample with the result as boot); the
//   rounded Rn_max, maxDen and multiCI of the parameters and agemax, and R's warning;
//   bootUniSummary's maxDen; each resample's regression points, skip reason and knife-edge
//   selection, and the number of failed ogives; R's stops as their kinds.
// - CLOSE: phiL and Rn_max of each resample; median and CI, and phiL's maxDen and multiCI; Z,
//   FM, L50, L75, the intercepts and the regression points; the catch curve's medians, CIs and
//   regint.
// - KDE (1e-9 relative; H_ij relative to sqrt(H_ii H_jj)): bootSummary's bandwidth matrix and
//   densities.
// - elefanSaBoot at elefanSa's tier through JavaScript, PATH (elefan_sa.test.mjs): each
//   resample's Linf, K, tAnchor, C, ts, phiL and Rn_max within |js - r| <= 1e-6 |r| + 1e-12, and
//   the scores of the first resample's search identical up to the first that differs; EXACT:
//   each resample's seed, agemax, evaluations, ncohort and data. Its summary at bootSummary's
//   tiers, of JavaScript's fits, or of R's where they are not R's to the bit, as in Rust.
// As in Rust, catchCurveBoot's maxDen (a point of ks::kde's grid, which moves with the last bits
// of the values) is compared with bootUniSummary of R's values where this platform's are not R's
// to the bit. What the API does not expose (the generator's state, the unwrapped times of the year,
// bootUniSummary's density) the Rust tests compare.
//
// A debug build runs far slower than native code, so by default (and in CI) the cases in
// SLOW are skipped; PARROTFISH_FULL_PARITY=1 runs all of them.
//
// Needs the Node.js build: `npm run build:node` in crates/parrotfish-wasm, then `npm test`.

import { strict as assert } from "node:assert";
import { existsSync, readFileSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import {
  close,
  identical,
  pf,
  rError,
  readCases,
  reference,
  rNumber,
  sameError,
  stepped,
} from "./reference.mjs";

const outputs = join(reference, "output");
const FULL = process.env.PARROTFISH_FULL_PARITY === "1";
const KDE_REL = 1e-9;
const PATH_REL = 1e-6;
const PATH_ABS = 1e-12;
const SUMMARY_WARNING = "The bootstrap results cannot be summarised";

// Skipped by default: ks's binned density of 1100 resamples (bootsummary_binned3: 3 seconds in a
// debug build, which the Rust and Python tests run; bootsummary_binned3_blocks: kdde.binned.nd's
// blocks, 90 fft()s of 128^3 points, which they run only with PARROTFISH_FULL_PARITY=1 and
// pytest -m slow).
const SLOW = new Set(["bootsummary_binned3", "bootsummary_binned3_blocks"]);

/** The rows of a CSV file R wrote, below its header, split at commas. */
const rows = (path) =>
  readFileSync(path, "utf8")
    .split("\n")
    .slice(1)
    .filter((line) => line !== "")
    .map((line) => line.split(","));

/** The header of a CSV file. */
const header = (path) => readFileSync(path, "utf8").split("\n")[0].split(",");

/** R's names of the estimates, and JavaScript's (t_anchor in camelCase). */
const js = (name) => (name === "t_anchor" ? "tAnchor" : name);

/** Values compared per family, and those bit-identical to R's, for the summary test. */
const tally = {};

/** Comparisons at their tiers, collecting the problems. */
class Count {
  problems = [];

  constructor(family) {
    this.family = tally[family] ??= { values: 0, identical: 0 };
  }

  #seen(a, r) {
    this.family.values += 1;
    if (identical(a, r)) this.family.identical += 1;
  }

  exact(what, a, r) {
    this.#seen(a, r);
    if (!identical(a, r)) this.problems.push(`${what}: ${a} vs R ${r} (EXACT)`);
  }

  close(what, a, r) {
    this.#seen(a, r);
    if (identical(a, r)) return;
    if (!(Number.isFinite(a) && Number.isFinite(r) && close(a, r))) {
      this.problems.push(`${what}: ${a} vs R ${r}`);
    }
  }

  /** elefanSa's tier through JavaScript (PATH). */
  path(what, a, r) {
    this.#seen(a, r);
    if (identical(a, r)) return;
    if (!(Math.abs(a - r) <= PATH_REL * Math.abs(r) + PATH_ABS)) this.problems.push(`${what}: ${a} vs R ${r} (PATH)`);
  }

  kde(what, a, r, scale) {
    this.#seen(a, r);
    if (a === r) return;
    const rel = Math.abs(a - r) / scale;
    if (!(rel <= KDE_REL)) this.problems.push(`${what}: ${a} vs R ${r} (rel ${rel.toExponential(1)})`);
  }

  check(what, condition) {
    if (!condition) this.problems.push(what);
  }

  assertOk() {
    assert.deepEqual(this.problems.slice(0, 10), []);
  }
}

/** The length-frequency data of a case. */
const readLfq = (dir, file = "input.csv") => pf.LfqData.fromCsv(readFileSync(join(dir, file), "utf8"));

/** Resampled data against R's, bit for bit. */
function compareLfq(count, what, data, path) {
  const r = pf.LfqData.fromCsv(readFileSync(path, "utf8"));
  try {
    const [a, b] = [data.toArrays(), r.toArrays()];
    count.check(`${what}: mid-lengths`, a.midLengths.every((v, i) => identical(v, b.midLengths[i])));
    count.check(`${what}: dates`, a.dates.join() === b.dates.join());
    count.check(`${what}: the catch's shape`, a.catch.shape.join() === b.catch.shape.join());
    b.catch.data.forEach((r, i) => count.exact(`${what}: catch[${i}]`, a.catch.data[i], r));
  } finally {
    r.free();
  }
}

/** Throws as R stops. */
function throwsLikeR(call, rMessage) {
  assert.throws(call, (e) => sameError(e, rMessage) || assert.fail(`${e.kind}: ${e.message} / R: ${rMessage}`));
}

// ---- lfqResample ---------------------------------------------------------------------------

for (const c of readCases("lfqresample")) {
  test(`lfqResample ${c.case}`, () => {
    const dir = join(outputs, "lfqresample", c.case);
    const lfq = readLfq(dir);
    let seed;
    let sampSize = null;
    const bootSeeds = [];
    for (const [name, value] of rows(join(dir, "options.csv"))) {
      if (name === "seed") seed = Number(value);
      else if (name === "sampSize") sampSize = rNumber(value);
      else if (name === "boot_seed") bootSeeds.push(Number(value));
      else assert.fail(`options.csv: ${name}`);
    }
    const run = () =>
      bootSeeds.length > 0
        ? pf.lfqResample(lfq, { sampSize, boot: { seed: bootSeeds } })
        : [pf.lfqResample(lfq, { sampSize, seed })];
    const rMessage = rError(dir);
    if (rMessage !== undefined) {
      throwsLikeR(run, rMessage);
      return;
    }
    const count = new Count("lfqResample");
    run().forEach((data, i) => {
      const file = bootSeeds.length > 0 ? `catch_${i + 1}.csv` : "catch.csv";
      compareLfq(count, file, data, join(dir, file));
      data.free();
    });
    lfq.free();
    count.assertOk();
  });
}

// ---- ELEFAN_GA_boot ------------------------------------------------------------------------

const GA_ARGS = {
  popSize: "popSize",
  maxiter: "maxiter",
  run: "run",
  elitism: "elitism",
  MA: "ma",
  nresamp: "nresamp",
  seed: "seed",
};

/** R's arguments (`args.csv`) as elefanGaBoot's options. */
function bootOptions(dir) {
  const options = {};
  for (const [name, value] of rows(join(dir, "args.csv"))) {
    if (Object.hasOwn(GA_ARGS, name)) options[GA_ARGS[name]] = rNumber(value);
    else if (name === "seasonalised") options.seasonalised = value === "TRUE";
    else if (name === "addl.sqrt") options.addlSqrt = value === "TRUE";
    else if (name === "flagging.out") options.flaggingOut = value === "TRUE";
    else if (["pmutation", "pcrossover", "agemax"].includes(name)) options[name] = rNumber(value);
    else if (name === "bin_size") options.binSize = rNumber(value);
    else if (name === "parallel") {
      // R's parallel run gives the serial run's fits
    } else if (name.startsWith("low_")) (options.lowPar ??= {})[js(name.slice(4))] = rNumber(value);
    else if (name.startsWith("up_")) (options.upPar ??= {})[js(name.slice(3))] = rNumber(value);
    else assert.fail(`args.csv: ${name}`);
  }
  return options;
}

/** bootSummary's warning, word for word (warnings.txt can hold others before it). */
function rSummaryWarning(dir) {
  const path = join(dir, "warnings.txt");
  const lines = existsSync(path) ? readFileSync(path, "utf8").split("\n") : [];
  return lines.find((line) => line.startsWith(SUMMARY_WARNING)) ?? null;
}

/** A summary against R's `boot.csv`, `warnings.txt` and (`withKde`) `kde.csv`. */
function compareSummary(count, s, dir, withKde) {
  let seen = 0;
  const rn = [];
  const columns = {
    maxDen: s.maxDen,
    median: s.median,
    CI_lo: Object.fromEntries(Object.entries(s.CI).map(([n, v]) => [n, v[0]])),
    CI_up: Object.fromEntries(Object.entries(s.CI).map(([n, v]) => [n, v[1]])),
    multiCI_lo: Object.fromEntries(Object.entries(s.multiCI).map(([n, v]) => [n, v[0]])),
    multiCI_up: Object.fromEntries(Object.entries(s.multiCI).map(([n, v]) => [n, v[1]])),
  };
  for (const [what, rName, value] of rows(join(dir, "boot.csv"))) {
    const r = rNumber(value);
    if (what === "Rn_max") {
      rn.push(r);
      continue;
    }
    const name = js(rName);
    if (!s.names.includes(name)) {
      count.check(`boot.csv: R has ${what} ${name}, JavaScript ${s.names}`, false);
      continue;
    }
    seen += 1;
    const label = `${what} ${name}`;
    if (["median", "CI_lo", "CI_up"].includes(what) || name === "phiL") {
      count.close(label, columns[what][name], r);
    } else count.exact(label, columns[what][name], r);
  }
  count.check(`${seen} values, JavaScript ${6 * s.names.length}`, seen === 6 * s.names.length);
  count.check("Rn_max", rn.length === s.RnMax.length);
  rn.forEach((r, i) => count.exact(`Rn_max ${i + 1}`, s.RnMax[i], r));
  const rWarning = rSummaryWarning(dir);
  count.check(`warning: ${s.warning}, R ${rWarning}`, s.warning === rWarning);
  if (!withKde) return;
  const kde = join(dir, "kde.csv");
  const density = s.density;
  count.check("the density is estimated where R estimates it", (density === null) !== existsSync(kde));
  if (density === null || !existsSync(kde)) return;
  const kdeRows = rows(kde);
  const rH = kdeRows.filter(([what]) => what === "H").map(([, , v]) => rNumber(v));
  const rEstimate = kdeRows.filter(([what]) => what === "estimate").map(([, , v]) => rNumber(v));
  const [d] = density.H.shape;
  count.check("H's size", rH.length === d * d);
  count.check("the densities", rEstimate.length === density.estimate.length);
  // R writes H by column; the Matrix is row-major
  rH.forEach((r, k) => {
    const [i, j] = [k % d, Math.floor(k / d)];
    const scale = Math.sqrt(Math.abs(rH[i * d + i] * rH[j * d + j]));
    count.kde(`H ${k + 1}`, density.H.data[i * d + j], r, scale);
  });
  rEstimate.forEach((r, k) => count.kde(`estimate ${k + 1}`, density.estimate[k], r, Math.abs(r)));
}

/** Two results of elefanGaBoot, bit for bit (a one-shot and a step-wise run). */
function sameBoot(a, b) {
  const arrays = (x) => [
    ...Object.entries(x.bootRaw),
    ["seed", x.seed],
    ["RnMax", x.RnMax],
    ["ncohort", x.ncohort],
    ["iter", x.iter],
  ];
  const [as, bs] = [arrays(a), arrays(b)];
  assert.deepEqual(
    as.map(([n]) => n),
    bs.map(([n]) => n),
  );
  as.forEach(([name, values], i) => {
    assert.ok(
      values.length === bs[i][1].length && values.every((v, j) => Object.is(v, bs[i][1][j])),
      name,
    );
  });
  assert.deepEqual(
    [a.stop, a.seasonalised, a.baseSeed, a.cancelled],
    [b.stop, b.seasonalised, b.baseSeed, b.cancelled],
  );
}

for (const c of readCases("elefan_ga_boot")) {
  test(`elefanGaBoot ${c.case}`, () => {
    const dir = join(outputs, "elefan_ga_boot", c.case);
    const lfq = readLfq(dir);
    const options = bootOptions(dir);
    const rMessage = rError(dir);
    if (rMessage !== undefined) {
      throwsLikeR(() => pf.elefanGaBoot(lfq, options), rMessage);
      throwsLikeR(() => stepped(pf.ElefanGaBootRun, lfq, options), rMessage);
      lfq.free();
      return;
    }
    const progress = [];
    const boot = pf.elefanGaBoot(lfq, { ...options, progress: (p) => void progress.push(p) });
    const count = new Count("ELEFAN_GA_boot");
    const resamples = join(dir, "resamples.csv");
    const rRows = rows(resamples);
    const names = header(resamples);
    count.check(`${boot.seed.length} resamples, R ${rRows.length}`, rRows.length === boot.seed.length);
    const expected = ["x", "Linf", "K", "t_anchor", "phiL", "agemax", "seed", "Rn_max"];
    if (boot.seasonalised) expected.splice(4, 0, "C", "ts");
    count.check(`resamples.csv columns ${names}`, names.join() === expected.join());
    const raw = boot.bootRaw;
    count.check(
      `bootRaw's keys ${Object.keys(raw)}`,
      Object.keys(raw).join() ===
        expected
          .filter((n) => !["x", "seed", "Rn_max"].includes(n))
          .map(js)
          .join(),
    );
    rRows.forEach((row, i) => {
      names.forEach((name, j) => {
        const r = rNumber(row[j]);
        const what = `resample ${i + 1}: ${name}`;
        if (name === "x") count.exact(what, i + 1, r);
        else if (name === "seed") count.exact(what, boot.seed[i], r);
        else if (name === "Rn_max") count.close(what, boot.RnMax[i], r);
        else if (name === "phiL") count.close(what, raw.phiL[i], r);
        else count.exact(what, raw[js(name)][i], r);
      });
    });
    const fits = join(dir, "fits.csv");
    if (existsSync(fits)) {
      const datasets = pf.lfqResample(lfq, { boot });
      for (const [x, iterations, , ncohort] of rows(fits)) {
        const i = Number(x) - 1;
        count.exact(`resample ${x}: generations`, boot.iter[i], Number(iterations));
        count.exact(`resample ${x}: ncohort`, boot.ncohort[i], Number(ncohort));
        compareLfq(count, `resample ${x}`, datasets[i], join(dir, `resample_${x}.csv`));
      }
      for (const data of datasets) data.free();
    }
    // progress: every generation of every resample, then the resample's fit
    const done = progress.filter((p) => p.kind === "resample");
    count.check(
      "progress saw each resample",
      done.map((p) => p.resample).join() === rRows.map((_, i) => i + 1).join(),
    );
    count.check(
      "progress saw each generation",
      progress.filter((p) => p.kind === "generation").length === boot.iter.reduce((a, b) => a + b, 0),
    );
    for (const p of done) count.check(`progress's fit ${p.resample}`, p.fit.RnMax === boot.RnMax[p.resample - 1]);
    // step-wise (ElefanGaBootRun, as the worker runs it): the same result, and the same progress
    const s = stepped(pf.ElefanGaBootRun, lfq, options);
    sameBoot(s.result, boot);
    assert.deepEqual(s.steps, progress);
    compareSummary(count, pf.bootSummary(boot, { agemax: options.agemax ?? null }), dir, false);
    lfq.free();
    count.assertOk();
  });
}

// ---- ELEFAN_SA_boot ------------------------------------------------------------------------

/** R's arguments (`args.csv`) as elefanSaBoot's options; every case runs with `SA_time = NULL`. */
function saBootOptions(dir) {
  const options = { saTime: null };
  for (const [name, value] of rows(join(dir, "args.csv"))) {
    if (["maxit", "nresamp", "seed"].includes(name)) options[name] = rNumber(value);
    else if (name === "MA") options.ma = rNumber(value);
    else if (name === "SA_temp") options.saTemp = rNumber(value);
    else if (name === "agemax") options.agemax = rNumber(value);
    else if (name === "seasonalised") options.seasonalised = value === "TRUE";
    else if (name === "addl.sqrt") options.addlSqrt = value === "TRUE";
    else if (name === "flagging.out") options.flaggingOut = value === "TRUE";
    else if (name === "parallel") {
      // R's parallel run gives the serial run's fits
    } else if (name === "init_par" && value === "NULL") options.initPar = null;
    else if (name.startsWith("init_")) (options.initPar ??= {})[js(name.slice(5))] = rNumber(value);
    else if (name.startsWith("low_")) (options.lowPar ??= {})[js(name.slice(4))] = rNumber(value);
    else if (name.startsWith("up_")) (options.upPar ??= {})[js(name.slice(3))] = rNumber(value);
    else assert.fail(`args.csv: ${name}`);
  }
  return options;
}

/** Two results of elefanSaBoot, bit for bit (a one-shot and a step-wise run). */
function sameSaBoot(a, b) {
  const arrays = (x) => [
    ...Object.entries(x.bootRaw),
    ["seed", x.seed],
    ["RnMax", x.RnMax],
    ["ncohort", x.ncohort],
    ["evaluations", x.evaluations],
    ["iter", x.iter],
  ];
  const [as, bs] = [arrays(a), arrays(b)];
  assert.deepEqual(
    as.map(([n]) => n),
    bs.map(([n]) => n),
  );
  as.forEach(([name, values], i) => {
    assert.ok(
      values.length === bs[i][1].length && values.every((v, j) => Object.is(v, bs[i][1][j])),
      name,
    );
  });
  assert.deepEqual(
    [a.stop, a.seasonalised, a.baseSeed, a.cancelled],
    [b.stop, b.seasonalised, b.baseSeed, b.cancelled],
  );
}

for (const c of readCases("elefan_sa_boot")) {
  test(`elefanSaBoot ${c.case}`, () => {
    const dir = join(outputs, "elefan_sa_boot", c.case);
    const lfq = readLfq(dir);
    const options = saBootOptions(dir);
    const rMessage = rError(dir);
    if (rMessage !== undefined) {
      throwsLikeR(() => pf.elefanSaBoot(lfq, options), rMessage);
      throwsLikeR(() => stepped(pf.ElefanSaBootRun, lfq, options), rMessage);
      lfq.free();
      return;
    }
    const progress = [];
    const boot = pf.elefanSaBoot(lfq, { ...options, progress: (p) => void progress.push(p) });
    const count = new Count("ELEFAN_SA_boot");
    const resamples = join(dir, "resamples.csv");
    const rRows = rows(resamples);
    const names = header(resamples);
    count.check(`${boot.seed.length} resamples, R ${rRows.length}`, rRows.length === boot.seed.length);
    const expected = ["x", "Linf", "K", "t_anchor", "phiL", "agemax", "seed", "Rn_max"];
    if (boot.seasonalised) expected.splice(4, 0, "C", "ts");
    count.check(`resamples.csv columns ${names}`, names.join() === expected.join());
    const raw = boot.bootRaw;
    count.check(
      `bootRaw's keys ${Object.keys(raw)}`,
      Object.keys(raw).join() ===
        expected
          .filter((n) => !["x", "seed", "Rn_max"].includes(n))
          .map(js)
          .join(),
    );
    // R's fits, for the summary where JavaScript's are not R's to the bit
    const rRaw = {};
    const rRnMax = [];
    let allSame = true;
    rRows.forEach((row, i) => {
      names.forEach((name, j) => {
        const r = rNumber(row[j]);
        const what = `resample ${i + 1}: ${name}`;
        if (name === "x") count.exact(what, i + 1, r);
        else if (name === "seed") count.exact(what, boot.seed[i], r);
        else if (name === "agemax") count.exact(what, raw.agemax[i], r);
        else {
          const value = name === "Rn_max" ? boot.RnMax[i] : raw[js(name)][i];
          count.path(what, value, r);
          if (name === "Rn_max") rRnMax.push(r);
          else if (name !== "phiL") (rRaw[js(name)] ??= []).push(r);
          if (name !== "phiL") allSame &&= identical(value, r);
        }
      });
    });
    const fits = join(dir, "fits.csv");
    if (existsSync(fits)) {
      const datasets = pf.lfqResample(lfq, { boot });
      for (const [x, evaluations, ncohort] of rows(fits)) {
        const i = Number(x) - 1;
        count.exact(`resample ${x}: evaluations`, boot.evaluations[i], Number(evaluations));
        count.exact(`resample ${x}: ncohort`, boot.ncohort[i], Number(ncohort));
        compareLfq(count, `resample ${x}`, datasets[i], join(dir, `resample_${x}.csv`));
      }
      // the first resample's search, score by score: elefanSa on its data is elefanSaBoot's
      const { nresamp, seed, ...saOptions } = options;
      const sa = pf.elefanSa(datasets[0], saOptions);
      count.check(
        "resample 1: elefanSaBoot differs from elefanSa on its data",
        Object.is(sa.Linf, raw.Linf[0]) && Object.is(sa.RnMax, boot.RnMax[0]),
      );
      const rTrace = rows(join(dir, "trace_1.csv")).map(([v]) => rNumber(v));
      count.check(`trace: ${sa.scoreTrace.length} scores, R ${rTrace.length}`, sa.scoreTrace.length === rTrace.length);
      const differ = rTrace.findIndex((r, k) => !identical(sa.scoreTrace[k], r));
      // identical up to the first that differs (PATH): count them as Rust does
      const upTo = differ === -1 ? rTrace.length : differ;
      for (let k = 0; k < upTo; k++) count.exact(`trace ${k + 1}`, sa.scoreTrace[k], rTrace[k]);
      for (const data of datasets) data.free();
    }
    // progress: each resample's temperature steps (but the one that ends its search), then its fit
    const done = progress.filter((p) => p.kind === "resample");
    count.check(
      "progress saw each resample",
      done.map((p) => p.resample).join() === rRows.map((_, i) => i + 1).join(),
    );
    let x = 1;
    for (const p of progress) {
      count.check(`progress: ${p.kind} of resample ${p.resample}`, p.resample === x);
      if (p.kind === "resample") x += 1;
      else count.check("progress: a step's evaluations", p.evaluations <= boot.evaluations[x - 1]);
    }
    for (const p of done) count.check(`progress's fit ${p.resample}`, p.fit.RnMax === boot.RnMax[p.resample - 1]);
    // step-wise (ElefanSaBootRun, as the worker runs it): the same result, and the same progress
    const s = stepped(pf.ElefanSaBootRun, lfq, options);
    sameSaBoot(s.result, boot);
    assert.deepEqual(s.steps, progress);
    const summaryOf = allSame ? boot : { bootRaw: rRaw, RnMax: rRnMax };
    compareSummary(count, pf.bootSummary(summaryOf, { agemax: options.agemax ?? null }), dir, false);
    lfq.free();
    count.assertOk();
  });
}

// ---- bootSummary ---------------------------------------------------------------------------

for (const c of readCases("bootsummary")) {
  const skip = !FULL && SLOW.has(c.case) && "a slow case: PARROTFISH_FULL_PARITY=1 runs it";
  test(`bootSummary ${c.case}`, { skip }, () => {
    const dir = join(outputs, "bootsummary", c.case);
    const input = join(dir, "input.csv");
    const names = header(input);
    const values = rows(input).map((row) => row.map(rNumber));
    const bootRaw = {};
    names.forEach((name, j) => {
      if (name !== "seed" && name !== "Rn_max") bootRaw[js(name)] = values.map((row) => row[j]);
    });
    const boot = { bootRaw, RnMax: values.map((row) => row[names.indexOf("Rn_max")]) };
    const options = {};
    for (const [name, value] of rows(join(dir, "args.csv"))) {
      assert.ok(name === "CI" || name === "agemax", name);
      options[name] = rNumber(value);
    }
    const rMessage = rError(dir);
    if (rMessage !== undefined) {
      throwsLikeR(() => pf.bootSummary(boot, options), rMessage);
      return;
    }
    const count = new Count("bootSummary");
    compareSummary(count, pf.bootSummary(boot, options), dir, true);
    count.assertOk();
  });
}

// ---- bootUniSummary ------------------------------------------------------------------------

for (const c of readCases("bootunisummary")) {
  test(`bootUniSummary ${c.case}`, () => {
    const dir = join(outputs, "bootunisummary", c.case);
    const x = rows(join(dir, "input.csv")).map(([v]) => rNumber(v));
    const options = {};
    for (const [name, value] of rows(join(dir, "args.csv"))) {
      assert.equal(name, "CI");
      options.CI = rNumber(value);
    }
    const s = pf.bootUniSummary(x, options);
    const r = Object.fromEntries(rows(join(dir, "summary.csv")).map(([what, v]) => [what, rNumber(v)]));
    const count = new Count("bootUniSummary");
    count.exact(`${c.case} maxDen`, s.maxDen, r.maxDen);
    count.close("median", s.median, r.median);
    count.close("CI_lo", s.CI[0], r.CI_lo);
    count.close("CI_up", s.CI[1], r.CI_up);
    count.assertOk();
  });
}

// ---- catchCurve(boot = ) -------------------------------------------------------------------

/** The boot object (`boot.csv`) and catchCurveBoot's options (`options.csv`). */
function ccInputs(dir) {
  const options = {};
  let seasonal = false;
  let natMort = false;
  for (const [name, value] of rows(join(dir, "options.csv"))) {
    if (value === "") continue;
    if (name === "cumulative") options.cumulative = value === "TRUE";
    else if (name === "calc_ogive") options.calcOgive = value === "TRUE";
    else if (name === "robustReg") options.robustReg = value === "TRUE";
    else if (name === "yearCombine") options.yearCombine = value === "TRUE";
    else if (name === "reg_int") options.regInt = value.split(" ").map(rNumber);
    else if (name === "agerange") options.agerange = value.split(" ").map(rNumber);
    else if (name === "natMort") natMort = true;
    else if (name === "yearSel") (options.yearSel ??= []).push(rNumber(value));
    else if (name === "binSize") options.binSize = rNumber(value);
    else if (name === "CI") options.CI = rNumber(value);
    else if (name === "seasonal") seasonal = value === "TRUE";
    else assert.fail(`options.csv: ${name}`);
  }
  const bootRows = rows(join(dir, "boot.csv"));
  const column = (j) => bootRows.map((row) => rNumber(row[j]));
  const bootRaw = { Linf: column(2), K: column(3) };
  if (seasonal) [bootRaw.C, bootRaw.ts] = [column(4), column(5)];
  if (natMort) {
    // R's natMort names a column of bootRaw: here "M"
    bootRaw.M = column(6);
    options.natMort = "M";
  }
  return { boot: { bootRaw, seed: column(1) }, options };
}

for (const c of readCases("catchcurve_boot")) {
  test(`catchCurveBoot ${c.case}`, () => {
    const dir = join(outputs, "catchcurve_boot", c.case);
    const lfq = readLfq(dir);
    const { boot, options } = ccInputs(dir);
    const rMessage = rError(dir);
    if (rMessage !== undefined) {
      throwsLikeR(() => pf.catchCurveBoot(lfq, boot, options), rMessage);
      lfq.free();
      return;
    }
    const cc = pf.catchCurveBoot(lfq, boot, options);
    lfq.free();
    const count = new Count("catchCurve(boot = )");
    const rRows = rows(join(dir, "resamples.csv"));
    count.check(`${cc.Z.length} resamples, R ${rRows.length}`, rRows.length === cc.Z.length);
    const names = ["Z", "FM", "L50", "L75"];
    const rColumns = Object.fromEntries(names.map((n) => [n, []]));
    const sameBits = Object.fromEntries(names.map((n) => [n, true]));
    rRows.forEach(([, z, fm, l50, l75, intercept, knife, skip, start, end], i) => {
      const what = `resample ${i + 1}`;
      count.check(`${what}: skipped ${cc.skip[i]}, R ${skip}`, (cc.skip[i] ?? "NA") === skip);
      const rReg = start === "NA" ? null : [Number(start), Number(end)];
      count.check(
        `${what}: points ${cc.regInt[i]}, R ${rReg}`,
        JSON.stringify(cc.regInt[i]) === JSON.stringify(rReg),
      );
      const knifeEdge = cc.knifeEdge !== null ? cc.knifeEdge[i] : false;
      count.check(`${what}: knife-edge`, String(knifeEdge).toUpperCase() === knife);
      names.forEach((name, j) => {
        const value = cc[name] !== null ? cc[name][i] : NaN;
        const r = rNumber([z, fm, l50, l75][j]);
        count.close(`${what} ${name}`, value, r);
        rColumns[name].push(r);
        sameBits[name] &&= identical(value, r);
      });
      count.close(`${what} intercept`, cc.intercept[i], rNumber(intercept));
    });
    // misc$datcc: x, i, px, py
    const points = cc.points.flatMap((p, x) => [...p.x].map((px, k) => [x + 1, px, p.y[k]]));
    const datcc = rows(join(dir, "datcc.csv"));
    count.check(`${points.length} regression points, R ${datcc.length}`, points.length === datcc.length);
    points.forEach(([x, px, py], k) => {
      const [rx, i, rpx, rpy] = datcc[k] ?? [];
      count.check(`datcc: a point of resample ${x}, R ${rx}`, String(x) === rx);
      count.close(`datcc ${x} x[${i}]`, px, rNumber(rpx));
      count.close(`datcc ${x} y[${i}]`, py, rNumber(rpy));
    });
    let compared = 0;
    for (const [what, name, value] of rows(join(dir, "summary.csv"))) {
      const r = rNumber(value);
      if (what === "regint") count.close(`regint ${name}`, cc.regint[name === "lo" ? 0 : 1], r);
      else if (what === "noOgive") count.check(`noOgive ${cc.noOgive}, R ${value}`, String(cc.noOgive) === value);
      else if (!Object.hasOwn(cc.median, name)) count.check(`summary.csv: R has ${what} of ${name}`, false);
      else {
        compared += 1;
        if (what === "maxDen") {
          // a point of ks::kde's grid, EXACT; of R's values where ours differ in the last bits
          const value = sameBits[name]
            ? cc.maxDen[name]
            : pf.bootUniSummary(rColumns[name], { CI: options.CI ?? 95 }).maxDen;
          count.exact(`${c.case} maxDen ${name}`, value, r);
        } else if (what === "median") count.close(`median ${name}`, cc.median[name], r);
        else count.close(`${what} ${name}`, cc.CI[name][what === "CI_lo" ? 0 : 1], r);
      }
    }
    count.check(`${compared} summary values`, compared === 4 * Object.keys(cc.median).length);
    count.assertOk();
  });
}

test("the values bit-identical to R", (t) => {
  for (const [family, { identical: same, values }] of Object.entries(tally)) {
    t.diagnostic(`${family}: ${same}/${values} values bit-identical`);
  }
});

test("the slow cases are bootsummary cases", () => {
  const cases = new Set(readCases("bootsummary").map((c) => c.case));
  for (const name of SLOW) assert.ok(cases.has(name), name);
});
