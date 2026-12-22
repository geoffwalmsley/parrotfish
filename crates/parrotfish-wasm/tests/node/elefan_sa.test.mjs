// elefanSa through the JavaScript API, against TropFishR's ELEFAN_SA outputs in
// reference/output/elefansa/ (TECHNICAL.md, "Tolerance tiers"; as
// crates/parrotfish-core/tests/parity/elefansa.rs). R's GenSA always uses the seed 100377,
// elefanSa's default, so each run replays R's. Since #68 the C library's exp, log, sin, pow and
// log10 are glibc's, ported to Rust (TECHNICAL.md, "Maths library"), so WebAssembly rounds them
// as R's platform does, and every case must be EXACT (#104): every score evaluated (scoreTrace),
// the estimates, phiL, Rn_max, the number of evaluations, ncohort and agemax, bit for bit.
//
// And R's stops as ParrotfishErrors.
//
// The cases with starts (20 R runs from random starting values) replay the first start, as
// the Rust parity test does. A debug build runs a fit far slower than native code, so by
// default (and in CI) the cases in SLOW are skipped; PARROTFISH_FULL_PARITY=1 runs all of them.
//
// Needs the Node.js build: `npm run build:node` in crates/parrotfish-wasm, then `npm test`.

import { strict as assert } from "node:assert";
import { readFileSync, readdirSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import {
  pf,
  rError,
  readCases,
  readRows,
  reference,
  rNumber,
  sameError,
  stepped,
} from "./reference.mjs";

const outputs = join(reference, "output/elefansa");
const cases = readCases("elefansa");
const FULL = process.env.PARROTFISH_FULL_PARITY === "1";

// Skipped by default: the replays of a start on synLFQ5 and synLFQ4 run 1000 steps on 1750 and
// 3000 cells, seconds each in a debug build; sa_alba_starts covers the replay of a start.
const SLOW = new Set(["sa_synlfq5_starts", "sa_synlfq4_starts"]);
const total = { cases: 0, identical: 0, values: 0 };

// R's names of the growth parameters, and JavaScript's (t_anchor in camelCase)
const PAR = { Linf: "Linf", K: "K", t_anchor: "tAnchor", C: "C", ts: "ts" };

/** R's number; the empty cell of a parameter not fitted is NaN. */
const cell = (s) => (s === "" ? NaN : rNumber(s));

/** ELEFAN_SA's arguments (`options.csv`, `par.csv`), as elefanSa's options; no time limit. */
function readOptions(c, dir) {
  const o = Object.fromEntries(readRows(join(dir, "options.csv")).map((r) => [r.name, r.value]));
  const options = { saTime: null, ma: Number(o.MA) };
  const flags = { addl_sqrt: "addlSqrt", seasonalised: "seasonalised", flagging_out: "flaggingOut" };
  for (const [r, js] of Object.entries(flags)) if (o[r]) options[js] = o[r] === "TRUE";
  const numbers = {
    maxit: "maxit",
    nb_stop_improvement: "nbStopImprovement",
    SA_temp: "saTemp",
    agemax: "agemax",
  };
  for (const [r, js] of Object.entries(numbers)) if (o[r]) options[js] = rNumber(o[r]);
  if (c.init_par === "NULL") options.initPar = null;
  for (const row of readRows(join(dir, "par.csv"))) {
    const par = {};
    for (const [r, js] of Object.entries(PAR)) if (row[r] !== "") par[js] = rNumber(row[r]);
    options[{ init_par: "initPar", low_par: "lowPar", up_par: "upPar" }[row.which]] = par;
  }
  return options;
}

/** The comparison of a run with R's, bit for bit; returns the problems and the counts. */
function compare(rust, run, trace) {
  const problems = [];
  let identical = 0;
  let values = 0;
  const same = (a, r) => Object.is(a, r) || (Number.isNaN(a) && Number.isNaN(r));
  let parted;
  if (trace !== undefined) {
    if (rust.scoreTrace.length !== trace.length) {
      problems.push(`${rust.scoreTrace.length} evaluations, R ${trace.length}`);
    }
    trace.forEach((r, i) => {
      values += 1;
      if (same(rust.scoreTrace[i], r)) identical += 1;
      else parted ??= `evaluation ${i + 1}: ${rust.scoreTrace[i]} vs R ${r}`;
    });
    // the first alone: a search that leaves R's path differs from there on
    if (parted !== undefined) problems.push(parted);
  }
  const exact = (what, a, r) => {
    values += 1;
    if (same(a, r)) identical += 1;
    else problems.push(`${what}: ${a} vs R ${r}`);
  };
  for (const [r, js] of Object.entries(PAR)) {
    const value = cell(run[r]);
    if (Number.isNaN(value)) {
      // not fitted: 0, and not in par
      assert.equal(rust[js], 0);
      assert.ok(!(js in rust.par), `par has ${js}`);
    } else {
      exact(r, rust[js], value);
      assert.equal(rust.par[js], rust[js]);
    }
  }
  exact("phiL", rust.phiL, rNumber(run.phiL));
  exact("Rn_max", rust.RnMax, rNumber(run.Rn_max));
  exact("ncohort", rust.ncohort, Number(run.ncohort));
  exact("agemax", rust.agemax, rNumber(run.agemax));
  exact("evaluations", rust.scoreTrace.length, Number(run.evaluations));
  assert.equal(rust.par.phiL, rust.phiL);
  return { problems, identical, values };
}

// Run step-wise too (ElefanSaRun, #59) unless they are among the slower: bit for bit the fit
// and the progress of one call (no time limit: saTime is null).
const NOT_STEPPED = new Set(["sa_synlfq5_defaults", "sa_synlfq4_example", "sa_alba_starts"]);

for (const c of cases) {
  const skip = !FULL && SLOW.has(c.case) && "a slow case: PARROTFISH_FULL_PARITY=1 runs it";
  test(`elefanSa ${c.case}`, { skip }, (t) => {
    const dir = join(outputs, c.case);
    const lfq = pf.LfqData.fromCsv(readFileSync(join(dir, "input.csv"), "utf8"));
    const options = readOptions(c, dir);
    const steps = [];
    const progress = (s) => {
      steps.push(s);
    };

    const rMessage = rError(dir);
    if (rMessage !== undefined) {
      assert.throws(() => pf.elefanSa(lfq, { ...options, progress }), (e) => sameError(e, rMessage));
      assert.throws(() => stepped(pf.ElefanSaRun, lfq, options), (e) => sameError(e, rMessage));
      t.diagnostic(`both stop: ${rMessage}`);
      lfq.free();
      return;
    }
    const [run] = readRows(join(dir, "runs.csv"));
    const starts = c.starts !== "";
    if (starts) {
      // R's first start
      const fitted = options.seasonalised ? Object.entries(PAR) : Object.entries(PAR).slice(0, 3);
      options.initPar = Object.fromEntries(fitted.map(([r, js]) => [js, rNumber(run[`init_${r}`])]));
    }
    const rust = pf.elefanSa(lfq, { ...options, progress });
    assert.equal(rust.seed, 100377);
    if (!NOT_STEPPED.has(c.case)) {
      assert.deepEqual(stepped(pf.ElefanSaRun, lfq, options), { result: rust, steps });
    }
    assert.equal(rust.seasonalised, options.seasonalised ?? false);
    assert.ok(["maxit", "nbStopImprovement"].includes(rust.stop), rust.stop);
    const trace = starts
      ? undefined
      : readRows(join(dir, "trace.csv")).map((r) => rNumber(r.fESP));
    const { problems, identical, values } = compare(rust, run, trace);
    assert.deepEqual(problems, [], "EXACT");

    // progress saw each temperature step, with the best fit so far
    const iters = steps.map((s) => s.iter);
    assert.deepEqual(iters, [...new Set(iters)].sort((a, b) => a - b));
    if (steps.length > 0) assert.ok(iters[0] === 1 && iters.at(-1) <= rust.iter);
    for (const s of steps) {
      assert.equal(s.maxit, options.maxit);
      assert.ok(s.evaluations <= rust.scoreTrace.length);
      assert.deepEqual(Object.keys(s.par), Object.keys(rust.par).slice(0, -1));
    }
    if (rust.stop === "maxit" && steps.length > 0) assert.equal(steps.at(-1).RnMax, rust.RnMax);

    total.cases += 1;
    total.identical += identical;
    total.values += values;
    t.diagnostic(
      `Rn_max ${rust.RnMax.toFixed(4)} (R ${rNumber(run.Rn_max).toFixed(4)}), ` +
        `${rust.scoreTrace.length} evaluations (R ${run.evaluations}): ` +
        `${identical}/${values} values identical`,
    );
    lfq.free();
  });
}

test("the slow cases are elefansa cases", () => {
  const names = new Set(cases.map((c) => c.case));
  for (const name of SLOW) assert.ok(names.has(name), name);
});

test("elefansa summary", (t) => {
  t.diagnostic(
    `ELEFAN_SA through JavaScript: ${total.cases} runs match R; ` +
      `${total.identical}/${total.values} values bit-identical`,
  );
});

test("every elefansa output folder is a case", () => {
  const names = new Set(cases.map((c) => c.case));
  for (const dir of readdirSync(outputs)) assert.ok(names.has(dir), dir);
});
