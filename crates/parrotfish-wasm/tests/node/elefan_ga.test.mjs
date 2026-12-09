// elefanGa through the JavaScript API, against TropFishR's ELEFAN_GA outputs in
// reference/output/elefan_ga/, at the tiers of the Rust parity tests (TECHNICAL.md, "Tolerance
// tiers"): the bounds, the estimates, ncohort, agemax, the generations run, the solutions and
// the last population EXACT (bit for bit); phiL, Rn_max, the best and mean fitness of each
// generation and the last generation's fitness CLOSE; R's stops as ParrotfishErrors. The
// generator's state after the run, which the JavaScript API does not expose, is compared by
// the Rust tests only.
//
// A debug build runs a fit far slower than native code, so by default (and in CI) the cases
// in SLOW are skipped: every case but one runs, in about 2 seconds. PARROTFISH_FULL_PARITY=1
// runs all of them (about 5 seconds on an M-series Mac).
//
// Needs the Node.js build: `npm run build:node` in crates/parrotfish-wasm, then `npm test`.

import { strict as assert } from "node:assert";
import { readFileSync, readdirSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import {
  CloseCount,
  pf,
  rError,
  readCases,
  readRows,
  reference,
  rNumber,
  sameBits,
  sameError,
  stepped,
} from "./reference.mjs";

const outputs = join(reference, "output/elefan_ga");
const cases = readCases("elefan_ga");
const FULL = process.env.PARROTFISH_FULL_PARITY === "1";

// Skipped by default: TropFishR's defaults on synLFQ5 (88 generations of 100) take 3 seconds,
// and elefan_ga_defaults_alba covers the defaults.
const SLOW = new Set(["elefan_ga_defaults_synLFQ5"]);
// Run step-wise too (ElefanGaRun, #59) unless they are among the slower: bit for bit the fit
// and the progress of one call.
const NOT_STEPPED = new Set(["elefan_ga_example", "elefan_ga_synLFQ4_vignette", "elefan_ga_defaults_alba"]);
const total = { cases: 0, identical: 0, values: 0 };

// R's names of the growth parameters, and JavaScript's (t_anchor in camelCase)
const PAR = { Linf: "Linf", K: "K", t_anchor: "tAnchor", C: "C", ts: "ts" };
const NAMES = Object.values(PAR);

/** The arguments R passed (`args.csv`), as elefanGa's options. */
function readOptions(dir) {
  const options = {};
  const flag = (v) => {
    assert.ok(v === "TRUE" || v === "FALSE", v);
    return v === "TRUE";
  };
  for (const { name, value } of readRows(join(dir, "args.csv"))) {
    const bound = name.match(/^(low|up)_(.+)$/);
    if (bound) {
      const key = `${bound[1]}Par`;
      options[key] ??= {};
      options[key][PAR[bound[2]]] = rNumber(value);
      continue;
    }
    const option = {
      seasonalised: ["seasonalised", flag],
      "addl.sqrt": ["addlSqrt", flag],
      "flagging.out": ["flaggingOut", flag],
      popSize: ["popSize", rNumber],
      maxiter: ["maxiter", rNumber],
      run: ["run", rNumber],
      elitism: ["elitism", rNumber],
      MA: ["ma", rNumber],
      pmutation: ["pmutation", rNumber],
      pcrossover: ["pcrossover", rNumber],
      agemax: ["agemax", rNumber],
      seed: ["seed", rNumber],
    }[name];
    assert.ok(option, `args.csv: unknown argument ${name}`);
    options[option[0]] = option[1](value);
  }
  assert.ok(Number.isInteger(options.seed), "a case has a seed");
  return options;
}

/** The rows of a matrix R wrote, a header and then a row each. */
const readMatrix = (path) =>
  readFileSync(path, "utf8").trimEnd().split("\n").slice(1).map((l) => l.split(",").map(rNumber));

/** Compares a result with R's; returns the problems and the counts. */
function compare(rust, generations, dir) {
  const problems = [];
  let exact = 0;
  const closeCount = new CloseCount();
  const same = (what, a, r) => {
    exact += 1;
    if (!sameBits(a, r)) problems.push(`${what}: ${a} vs R ${r}`);
  };
  const near = (what, a, r) => {
    const p = closeCount.check(what, a, r);
    if (p) problems.push(p);
  };

  const bounds = readRows(join(dir, "bounds.csv"));
  assert.deepEqual(Object.keys(rust.lowPar), NAMES.slice(0, bounds.length), "lowPar");
  assert.deepEqual(Object.keys(rust.upPar), NAMES.slice(0, bounds.length), "upPar");
  for (const b of bounds) {
    same(`lower ${b.name}`, rust.lowPar[PAR[b.name]], rNumber(b.lower));
    same(`upper ${b.name}`, rust.upPar[PAR[b.name]], rNumber(b.upper));
  }

  // par.csv is R's par: the flat estimates, and par with R's names in camelCase
  const rPar = readRows(join(dir, "par.csv"));
  const names = rPar.map((p) => (p.name === "phiL" ? "phiL" : PAR[p.name]));
  assert.deepEqual(Object.keys(rust.par), names, "par's names");
  for (const { name, value } of rPar) {
    if (name === "phiL") {
      near("phiL", rust.phiL, rNumber(value));
      assert.equal(rust.par.phiL, rust.phiL);
    } else {
      same(name, rust[PAR[name]], rNumber(value));
      assert.equal(rust.par[PAR[name]], rust[PAR[name]]);
    }
  }
  assert.deepEqual(
    names,
    rust.seasonalised ? [...NAMES, "phiL"] : ["Linf", "K", "tAnchor", "phiL"],
    "par.csv names",
  );
  if (!rust.seasonalised) assert.ok(rust.C === 0 && rust.ts === 0, "C = ts = 0");

  const [result] = readRows(join(dir, "result.csv"));
  near("Rn_max", rust.RnMax, rNumber(result.Rn_max));
  same("agemax", rust.agemax, rNumber(result.agemax));
  same("ncohort", rust.ncohort, Number(result.ncohort));
  same("iter", rust.iter, Number(result.iter));

  const summary = readRows(join(dir, "summary.csv"));
  if (summary.length !== rust.bestFitness.length) {
    problems.push(`${rust.bestFitness.length} generations summarised, R ${summary.length}`);
  }
  summary.forEach((s, g) => {
    near(`generation ${g + 1}: max`, rust.bestFitness[g], rNumber(s.max));
    near(`generation ${g + 1}: mean`, rust.meanFitness[g], rNumber(s.mean));
  });
  // progress saw each generation, with the result's best and mean fitness.
  assert.deepEqual(
    generations.map((g) => g.iter),
    Array.from({ length: rust.iter }, (_, i) => i + 1),
  );
  assert.deepEqual(Float64Array.from(generations, (g) => g.bestFitness), rust.bestFitness);
  assert.deepEqual(Float64Array.from(generations, (g) => g.meanFitness), rust.meanFitness);

  for (const what of ["solution", "population"]) {
    const r = readMatrix(join(dir, `${what}.csv`));
    const { data, shape } = rust[what];
    if (shape[0] !== r.length || r.some((row) => row.length !== shape[1])) {
      problems.push(`${what}: ${shape} vs R ${r.length} rows`);
      continue;
    }
    r.forEach((row, i) => row.forEach((v, j) => same(`${what}[${i}, ${j}]`, data[i * shape[1] + j], v)));
  }
  const fitness = readRows(join(dir, "fitness.csv")).map((f) => rNumber(f.fitness));
  if (fitness.length !== rust.fitness.length) problems.push(`${rust.fitness.length} fitness values`);
  fitness.forEach((f, i) => near(`fitness[${i}]`, rust.fitness[i], f));

  return { problems, exact, closeCount };
}

for (const c of cases) {
  const skip = !FULL && SLOW.has(c.case) && "a slow case: PARROTFISH_FULL_PARITY=1 runs it";
  test(`elefanGa ${c.case}`, { skip }, (t) => {
    const dir = join(outputs, c.case);
    const lfq = pf.LfqData.fromCsv(readFileSync(join(dir, "input.csv"), "utf8"));
    const options = readOptions(dir);
    const generations = [];
    const progress = (g) => {
      generations.push(g);
    };

    const rMessage = rError(dir);
    if (rMessage !== undefined) {
      assert.throws(() => pf.elefanGa(lfq, { ...options, progress }), (e) => sameError(e, rMessage));
      assert.throws(() => stepped(pf.ElefanGaRun, lfq, options), (e) => sameError(e, rMessage));
      t.diagnostic(`both stop: ${rMessage}`);
      lfq.free();
      return;
    }
    const rust = pf.elefanGa(lfq, { ...options, progress });
    assert.equal(rust.seed, options.seed);
    if (!NOT_STEPPED.has(c.case)) {
      assert.deepEqual(stepped(pf.ElefanGaRun, lfq, options), { result: rust, steps: generations });
    }
    const { problems, exact, closeCount } = compare(rust, generations, dir);
    assert.deepEqual(problems.slice(0, 10), []);
    total.cases += 1;
    total.identical += exact + closeCount.identical;
    total.values += exact + closeCount.values;
    t.diagnostic(
      `${rust.iter} generations (${rust.stop}), ${rust.solution.shape[0]} solution(s): ` +
        `${exact} values identical; Rn_max, phiL and fitness ${closeCount}`,
    );
    lfq.free();
  });
}

test("the slow cases are elefan_ga cases", () => {
  const names = new Set(cases.map((c) => c.case));
  for (const name of SLOW) assert.ok(names.has(name), name);
});

test("elefan_ga summary", (t) => {
  t.diagnostic(
    `ELEFAN_GA through JavaScript: ${total.cases} runs match R; ` +
      `${total.identical}/${total.values} values bit-identical`,
  );
});

test("every elefan_ga output folder is a case", () => {
  const names = new Set(cases.map((c) => c.case));
  for (const dir of readdirSync(outputs)) assert.ok(names.has(dir), dir);
});
