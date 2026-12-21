// zCpue (TropFishR's Z_CPUE) and mStochThen (MstochThen) through the JavaScript API, against
// TropFishR's outputs in reference/output/zcpue/ and mstochthen/, at the tiers of the Rust
// parity tests (TECHNICAL.md, "Tolerance tiers"; crates/parrotfish-core/tests/parity/z_cpue.rs
// and m_stoch_then.rs):
// - CLOSE: every Z of Z_mat and Heincke's and Robson and Chapman's Z; each resample's M_Then,
//   its median and confidence interval;
// - EXACT: the names and kinds of Z_mat's columns and the cohort labels; maxDen of M_Then (a
//   point of ks::kde's grid), bit for bit, of R's values where this platform's differ in the
//   last bits; R's stops, by their kinds.
//
// The inputs the core rejects (TECHNICAL.md, "Differences between Rust and R") are checked
// against what R does with them, as in Rust: NULL for an unknown method, NA or a stop for too
// few age groups, a stop or a result for vectors of different lengths. mstochthen_then_boot,
// the embedded thenBoot against R's, has no binding: the core's parity test checks it.
//
// Needs the Node.js build: `npm run build:node` in crates/parrotfish-wasm, then `npm test`.

import { strict as assert } from "node:assert";
import { existsSync, readFileSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import { CloseCount, pf, rError, readCases, readNameValues, readRows, reference, rNumber, sameBits } from "./reference.mjs";

const outputs = join(reference, "output");
const zTally = new CloseCount();
const mTally = new CloseCount();

test("every zcpue and mstochthen case has an output folder", () => {
  assert.equal(readCases("zcpue").length, 44);
  assert.equal(readCases("mstochthen").length, 20);
  for (const family of ["zcpue", "mstochthen"]) {
    for (const c of readCases(family)) assert.ok(existsSync(join(outputs, family, c.case)), c.case);
  }
});

// ---- Z_CPUE ---------------------------------------------------------------------------------

/** R's param$cohort, param$age (numbers, or labels), param$CPUE and zCpue's options. */
function zCpueInputs(dir) {
  const cohort = readRows(join(dir, "cohort.csv")).map((r) => r.cohort);
  const ages = readRows(join(dir, "ages.csv"));
  const age = "age" in (ages[0] ?? { age: "" }) ? ages.map((r) => rNumber(r.age)) : ages.map((r) => r.label);
  const CPUE = readRows(join(dir, "cpue.csv")).map((r) => rNumber(r.CPUE));
  const options = {};
  for (const [name, value] of readNameValues(join(dir, "param.csv"))) {
    if (name === "method") options.method = value;
    else if (name === "omit_age1") options.omitAge1 = value === "TRUE";
    else assert.fail(`param.csv: ${name}`);
  }
  return { cohort, age, CPUE, options };
}

/** R's Z (`result.csv`). */
function rZ(dir) {
  const values = readNameValues(join(dir, "result.csv"));
  assert.equal(values.length, 1);
  assert.equal(values[0][0], "Z");
  return rNumber(values[0][1]);
}

/** An input the core rejects, against what R does with it. */
function rejectedAsR(e, dir, rMessage) {
  assert.equal(e.name, "ParrotfishError");
  switch (e.kind) {
    case "UnknownZCpueMethod":
      assert.ok(existsSync(join(dir, "null.txt")), `${e.message}; R does not return NULL`);
      return;
    case "TooFewCpueAgeGroups":
      if (rMessage !== undefined) assert.ok(rMessage.includes("attempt to select less than one element"), rMessage);
      else assert.ok(Number.isNaN(rZ(dir)), `${e.message}; R gives ${rZ(dir)}`);
      return;
    case "CpueLengthMismatch":
      if (rMessage !== undefined) assert.ok(rMessage.includes("replacement has"), rMessage);
      else assert.ok(existsSync(join(dir, "Z_mat.csv")), `${e.message}; R gives no Z_mat`);
      return;
    default:
      assert.fail(`${e.kind}: ${e.message} / R: ${rMessage}`);
  }
}

for (const c of readCases("zcpue")) {
  test(`zCpue ${c.case}`, () => {
    const dir = join(outputs, "zcpue", c.case);
    const { cohort, age, CPUE, options } = zCpueInputs(dir);
    const rMessage = rError(dir);
    let z;
    try {
      z = pf.zCpue(cohort, age, CPUE, options);
    } catch (e) {
      rejectedAsR(e, dir, rMessage);
      return;
    }
    assert.equal(rMessage, undefined, `R stops (${rMessage}), JavaScript does not`);
    const problems = [];
    const note = (x) => x && problems.push(x);
    if ("Z" in z) {
      assert.deepEqual(Object.keys(z), ["Z"]);
      note(zTally.check("Z", z.Z, rZ(dir)));
    } else {
      assert.deepEqual(Object.keys(z), ["Z_mat"]);
      const kinds = readNameValues(join(dir, "columns.csv"));
      const [header, ...lines] = readFileSync(join(dir, "Z_mat.csv"), "utf8").trimEnd().split("\n");
      const rows = lines.map((l) => l.split(","));
      assert.deepEqual(header.split(","), kinds.map(([name]) => name));
      assert.deepEqual(z.Z_mat.map((col) => col.name), kinds.map(([name]) => name));
      kinds.forEach(([name, kind], j) => {
        const values = z.Z_mat[j].values;
        const r = rows.map((row) => row[j]);
        if (kind === "label") {
          assert.ok(Array.isArray(values), name);
          assert.deepEqual(values, r, name);
          return;
        }
        assert.equal(kind, "Z");
        assert.ok(values instanceof Float64Array, name);
        assert.equal(values.length, r.length, `${name}: rows`);
        r.forEach((v, k) => note(zTally.check(`${name}[${k + 1}]`, values[k], rNumber(v))));
      });
    }
    assert.deepEqual(problems, []);
  });
}

test("zCpue reads ages as numbers or labels, and its options", () => {
  const cohort = ["a", "b", "c"];
  const CPUE = [800, 200, 50];
  const numeric = pf.zCpue(cohort, [1, 2, 4], CPUE);
  const labels = pf.zCpue(cohort, ["1", "2", "4+"], Float64Array.from(CPUE), { method: "standard" });
  assert.deepEqual(numeric, labels);
  assert.deepEqual(numeric.Z_mat[0], { name: "cohort", values: ["a", "b"] });
  assert.deepEqual(numeric.Z_mat[1].values, Float64Array.from([1.39, NaN]));
  // integer labels keep R's order
  const years = pf.zCpue(["2002", "2001", "10"], [1, 2, 3], CPUE);
  assert.deepEqual(years.Z_mat.map((col) => col.name), ["cohort", "2001", "10"]);
  const heincke = pf.zCpue([], [], [100, 50, 30, 20], { method: "Heincke", omitAge1: true });
  assert.equal(heincke.Z, -Math.log(0.5));
});

test("zCpue throws where R has no defined result, by kind", () => {
  const kind = (k) => (e) => e.name === "ParrotfishError" && e.kind === k;
  assert.throws(() => pf.zCpue(["a", "b"], [1, 2], [2, 1], { method: "heincke" }), kind("UnknownZCpueMethod"));
  assert.throws(() => pf.zCpue([], [], [2, 1], { method: "RobsonChapman", omitAge1: true }), kind("TooFewCpueAgeGroups"));
  assert.throws(() => pf.zCpue(["a", "b", "c"], [1, 2, 3], [2, 1]), kind("CpueLengthMismatch"));
  assert.throws(() => pf.zCpue(["a", "b"], ["1", ""], [2, 1]), kind("EmptyAgeLabel"));
  assert.throws(() => pf.zCpue([2001, 2002], [1, 2], [2, 1]), kind("InvalidArgument"));
  assert.throws(() => pf.zCpue(["a", "b"], [1, 2], [2, 1], { omit_age1: true }), kind("InvalidArgument"));
});

// ---- MstochThen -----------------------------------------------------------------------------

/** R's boot (`bootraw.csv`, `seed.csv`; no seed is R's NULL) and mStochThen's options. */
function mStochThenInputs(dir) {
  const [header, ...lines] = readFileSync(join(dir, "bootraw.csv"), "utf8").trimEnd().split("\n");
  const names = header.split(",");
  const rows = lines.map((l) => l.split(","));
  const bootRaw = Object.fromEntries(names.map((name, j) => [name, Float64Array.from(rows.map((r) => rNumber(r[j])))]));
  const boot = { bootRaw };
  const seeds = readRows(join(dir, "seed.csv")).map((r) => rNumber(r.seed));
  if (seeds.length > 0) boot.seed = seeds;
  const options = {};
  for (const [name, value] of readNameValues(join(dir, "args.csv"))) {
    if (name === "resid") options.resid = value === "TRUE";
    else if (name === "seed") options.seed = value === "" ? null : rNumber(value);
    else if (name === "CI") options.CI = rNumber(value);
    else assert.fail(`args.csv: ${name}`);
  }
  return { boot, options };
}

/** Whether mStochThen threw as R stopped: checkBoot's and the seed count's messages are R's. */
function sameStochError(e, rMessage) {
  if (!(e instanceof Error) || e.name !== "ParrotfishError") return false;
  switch (e.kind) {
    case "BootMissingColumns":
    case "BootSeedCount":
      return e.message === rMessage;
    case "SeedOutOfRange":
    case "InvalidSeed":
      return rMessage === "supplied seed is not a valid integer";
    default:
      return false;
  }
}

for (const c of readCases("mstochthen")) {
  // the embedded thenBoot: no binding reads it
  if (c.case === "mstochthen_then_boot") continue;
  test(`mStochThen ${c.case}`, () => {
    const dir = join(outputs, "mstochthen", c.case);
    const { boot, options } = mStochThenInputs(dir);
    const rMessage = rError(dir);
    if (rMessage !== undefined) {
      assert.throws(
        () => pf.mStochThen(boot, options),
        (e) => sameStochError(e, rMessage) || assert.fail(`${e.kind}: ${e.message} / R: ${rMessage}`),
      );
      return;
    }
    const m = pf.mStochThen(boot, options);
    assert.deepEqual(Object.keys(m), ["M_Then", "maxDen", "median", "CI"]);
    assert.ok(m.M_Then instanceof Float64Array);
    const problems = [];
    const note = (x) => x && problems.push(x);
    const rows = readRows(join(dir, "resamples.csv"));
    assert.equal(m.M_Then.length, rows.length, "resamples");
    const rM = rows.map((row) => rNumber(row.M_Then));
    rM.forEach((r, x) => note(mTally.check(`resample ${x + 1} M_Then`, m.M_Then[x], r)));
    const bits = rM.every((r, x) => sameBits(m.M_Then[x], r));
    let compared = 0;
    for (const [what, value] of readNameValues(join(dir, "summary.csv"))) {
      const r = rNumber(value);
      compared += 1;
      if (what === "maxDen") {
        // a point of ks::kde's grid, EXACT; of R's values where ours differ in the last bits
        const v = bits ? m.maxDen.M_Then : pf.bootUniSummary(rM, { CI: options.CI ?? 95 }).maxDen;
        assert.ok(sameBits(v, r), `maxDen: ${v} vs R ${r}`);
      } else if (what === "median") note(mTally.check("median", m.median.M_Then, r));
      else note(mTally.check(what, m.CI.M_Then[what === "CI_lo" ? 0 : 1], r));
    }
    assert.equal(compared, 4, "summary values");
    assert.deepEqual(problems, []);
  });
}

test("mStochThen uses options.seed without boot.seed, and throws by kind", () => {
  const kind = (k) => (e) => e.name === "ParrotfishError" && e.kind === k;
  const bootRaw = { Linf: [10, 11, 12], K: [2, 2, 2] };
  assert.throws(() => pf.mStochThen({ bootRaw }), kind("BootSeedCount"));
  const given = pf.mStochThen({ bootRaw, seed: [1, 2, 3] });
  assert.deepEqual(pf.mStochThen({ bootRaw, seed: null }, { seed: 0 }).M_Then, given.M_Then);
  assert.deepEqual(pf.mStochThen({ bootRaw }, { seed: 0, resid: false, CI: 95 }).M_Then, given.M_Then);
  assert.throws(() => pf.mStochThen({ bootRaw: { Linf: [10] }, seed: [1] }), kind("BootMissingColumns"));
  assert.throws(() => pf.mStochThen({ bootRaw: { Linf: [10, 11], K: [2] }, seed: [1, 2] }), kind("BootRawColumnLength"));
  assert.throws(() => pf.mStochThen({ bootRaw }, { seed: 2147483646 }), kind("SeedOutOfRange"));
  assert.throws(() => pf.mStochThen({ bootRaw }, { seed: 1.5 }), kind("InvalidArgument"));
  assert.throws(() => pf.mStochThen({ bootRaw }, { CIs: 90 }), kind("InvalidArgument"));
  assert.throws(() => pf.mStochThen({ seed: [1] }), kind("InvalidArgument"));
});

test("zCpue and mStochThen: the values bit-identical to R", (t) => {
  t.diagnostic(`Z_CPUE: ${zTally}`);
  t.diagnostic(`MstochThen: ${mTally}`);
});
