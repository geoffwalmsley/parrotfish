// prodMod (TropFishR's prod_mod) and select (select) through the JavaScript API, against
// TropFishR's outputs in reference/output/prodmod/ and select/, at the tiers of the Rust parity
// tests (TECHNICAL.md, "Tolerance tiers"; crates/parrotfish-core/tests/parity/prod_mod.rs and
// select.rs):
// - CLOSE: prodMod's year, Y, f, CPUE, ln_CPUE, both regressions' a and b, MSY, fMSY and
//   virgin biomass; select's vectors, regression coefficients and scalars of both experiments;
// - EXACT: R's stops, by their kinds.
//
// The inputs the core rejects (TECHNICAL.md, "Differences between Rust and R") are checked
// against what R does with them, as in Rust: lm()'s "variable lengths differ" for prod_mod
// vectors of different lengths and for an empty mid-length label; results of length 0 for
// select without mesh sizes.
//
// Needs the Node.js build: `npm run build:node` in crates/parrotfish-wasm, then `npm test`.

import { strict as assert } from "node:assert";
import { existsSync, readFileSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import { CloseCount, pf, rError, readCases, readNameValues, reference, rNumber, sameError } from "./reference.mjs";

const outputs = join(reference, "output");
const pTally = new CloseCount();
const sTally = new CloseCount();

test("every prodmod and select case has an output folder", () => {
  assert.equal(readCases("prodmod").length, 18);
  assert.equal(readCases("select").length, 32);
  for (const family of ["prodmod", "select"]) {
    for (const c of readCases(family)) assert.ok(existsSync(join(outputs, family, c.case)), c.case);
  }
});

/** The lines of a CSV file R wrote, split at commas (no field here holds one), header first. */
function readLines(path) {
  return readFileSync(path, "utf8")
    .replace(/\n$/, "")
    .split("\n")
    .map((line) => line.split(","));
}

/** `vectors.csv`, a column per vector by its R name, against `result[key]`. */
function compareVectors(tally, dir, result, names, note) {
  const [header, ...rows] = readLines(join(dir, "vectors.csv"));
  assert.deepEqual(header, names.map(([r]) => r));
  names.forEach(([rName, key], j) => {
    const values = result[key];
    assert.ok(values instanceof Float64Array, key);
    if (values.length !== rows.length) {
      note(`${rName}: ${values.length} values vs R ${rows.length}`);
      return;
    }
    rows.forEach((row, i) => note(tally.check(`${rName}[${i + 1}]`, values[i], rNumber(row[j]))));
  });
}

/** `result.csv`, `name,value` in this order, against `scalars`. */
function compareScalars(tally, dir, scalars, note) {
  const r = readNameValues(join(dir, "result.csv"));
  assert.deepEqual(r.map(([n]) => n), scalars.map(([n]) => n));
  scalars.forEach(([name, v], i) => note(tally.check(name, v, rNumber(r[i][1]))));
}

/** The error of the core for an input it rejects where R stops later (or not at all). */
function rejectedAsR(e, dir, rMessage) {
  switch (e.kind) {
    case "ProdModLengthsDiffer":
      assert.equal(rMessage, "variable lengths differ (found for 'f')", e.message);
      return true;
    case "EmptyAgeLabel":
      assert.equal(rMessage, "variable lengths differ (found for 'classes.num')", e.message);
      return true;
    case "SelectNoMeshSizes":
      // R computes with NULL: results of length 0
      assert.ok(existsSync(join(dir, "lengths.csv")), `${e.message}; R gives results`);
      return true;
    default:
      return false;
  }
}

/** Runs `call` and checks a ParrotfishError against what R does; true when it threw. */
function threwAsR(call, dir) {
  const rMessage = rError(dir);
  try {
    return [false, call()];
  } catch (e) {
    assert.equal(e.name, "ParrotfishError", e.message);
    if (rejectedAsR(e, dir, rMessage)) return [true];
    assert.notEqual(rMessage, undefined, `${e.kind}: ${e.message}; R does not stop`);
    assert.ok(sameError(e, rMessage), `R stops with '${rMessage}', JavaScript with ${e.kind}: ${e.message}`);
    return [true];
  }
}

// ---- prod_mod -------------------------------------------------------------------------------

/** R's data: input.csv, `name,value`, a column repeating its name. */
function prodModData(dir) {
  const data = {};
  for (const [name, value] of readNameValues(join(dir, "input.csv"))) (data[name] ??= []).push(rNumber(value));
  return data;
}

for (const c of readCases("prodmod")) {
  test(`prodMod ${c.case}`, () => {
    const dir = join(outputs, "prodmod", c.case);
    const [threw, p] = threwAsR(() => pf.prodMod(prodModData(dir)), dir);
    if (threw) return;
    assert.equal(rError(dir), undefined, "R stops, JavaScript does not");
    assert.deepEqual(Object.keys(p), [
      "year",
      "Y",
      "f",
      "CPUE",
      "Schaefer_lm",
      "Fox_lm",
      "Schaefer_MSY",
      "Schaefer_fMSY",
      "Schaefer_Bv",
      "ln_CPUE",
      "Fox_MSY",
      "Fox_fMSY",
      "Fox_Bv",
    ]);
    const problems = [];
    const note = (x) => x && problems.push(x);
    const vectors = ["year", "Y", "f", "CPUE", "ln_CPUE"];
    compareVectors(pTally, dir, p, vectors.map((n) => [n, n]), note);
    compareScalars(
      pTally,
      dir,
      [
        ["Schaefer_a", p.Schaefer_lm[0]],
        ["Schaefer_b", p.Schaefer_lm[1]],
        ["Fox_a", p.Fox_lm[0]],
        ["Fox_b", p.Fox_lm[1]],
        ...["Schaefer_MSY", "Schaefer_fMSY", "Schaefer_Bv", "Fox_MSY", "Fox_fMSY", "Fox_Bv"].map((k) => [k, p[k]]),
      ],
      note,
    );
    assert.deepEqual(problems, []);
  });
}

test("prodMod takes f or CPUE or both, and null for one left out", () => {
  const year = [2001, 2002, 2003];
  const Y = [10, 18, 23];
  const fromF = pf.prodMod({ year, Y, f: Float64Array.from([2, 4, 6]) });
  const fromCpue = pf.prodMod({ year, Y, f: null, CPUE: fromF.CPUE });
  assert.deepEqual(fromCpue.f, Float64Array.from([2, 4, 6]));
  const both = pf.prodMod({ year, Y: [null, null, null], f: [2, 4, 6], CPUE: fromF.CPUE });
  assert.deepEqual(both.Schaefer_lm, fromF.Schaefer_lm);
  assert.ok(Array.isArray(fromF.Fox_lm));
  assert.equal(fromF.Schaefer_Bv, fromF.Schaefer_lm[0]);
});

test("prodMod throws where R stops or has no defined result, by kind", () => {
  const kind = (k) => (e) => e.name === "ParrotfishError" && e.kind === k;
  assert.throws(() => pf.prodMod({ year: [1, 2, 3], Y: [1, 2, 3], f: [1, 2] }), kind("ProdModLengthsDiffer"));
  assert.throws(() => pf.prodMod({ year: [1, 2, 3], Y: [1, 2, 3] }), kind("RegressionNoCases"));
  assert.throws(() => pf.prodMod({ year: [1, 2, 3], Y: [1, 2, 3], f: [0, 2, 3] }), kind("RegressionNotFinite"));
  assert.throws(() => pf.prodMod({ year: [1], f: [1] }), kind("InvalidArgument"));
  assert.throws(() => pf.prodMod({ year: [1], Y: [1], F: [1] }), kind("InvalidArgument"));
  assert.throws(() => pf.prodMod([1, 2]), kind("InvalidArgument"));
});

// ---- select ---------------------------------------------------------------------------------

/** R's param: midlengths.csv (numbers or labels; no file for NULL), catch.csv, param.csv. */
function selectParam(dir) {
  const param = {};
  const ml = join(dir, "midlengths.csv");
  if (existsSync(ml)) {
    const [[header], ...rows] = readLines(ml);
    if (header === "length") param.midLengths = rows.map(([v]) => rNumber(v));
    else {
      assert.equal(header, "label");
      param.midLengths = rows.map(([v]) => v);
    }
  }
  const [, ...rows] = readLines(join(dir, "catch.csv"));
  const ncol = rows.length > 0 ? rows[0].length : 0;
  param.catchPerNet = { data: Float64Array.from(rows.flat().map(rNumber)), shape: [rows.length, ncol] };
  for (const [name, value] of readNameValues(join(dir, "param.csv"))) {
    if (name === "type") param.type = value;
    else if (name === "meshSizes") param.meshSizes = value.split(" ").map(rNumber);
    else assert.fail(`param.csv: ${name}`);
  }
  return param;
}

const GILLNET = [
  ["classes.num", "classesNum"],
  ["SNet1", "SNet1"],
  ["SNet2", "SNet2"],
  ["lnNet2_Net1", "lnNet2_Net1"],
];
const TRAWL = [
  ["classes.num", "classesNum"],
  ["SLobs", "SLobs"],
  ["SLest", "SLest"],
  ["lnSL", "lnSL"],
];

for (const c of readCases("select")) {
  test(`select ${c.case}`, () => {
    const dir = join(outputs, "select", c.case);
    const [threw, s] = threwAsR(() => pf.select(selectParam(dir)), dir);
    if (threw) return;
    assert.equal(rError(dir), undefined, "R stops, JavaScript does not");
    const problems = [];
    const note = (x) => x && problems.push(x);
    const coefficients = [
      ["lm_a", s.linearMod[0]],
      ["lm_b", s.linearMod[1]],
    ];
    if (s.type === "gillnet") {
      const scalars = ["LmNet1", "LmNet2", "SF", "standDev"];
      assert.deepEqual(Object.keys(s), ["type", ...GILLNET.map(([, k]) => k), "linearMod", ...scalars]);
      compareVectors(sTally, dir, s, GILLNET, note);
      const named = scalars.map((k) => [k === "standDev" ? "stand.dev" : k, s[k]]);
      compareScalars(sTally, dir, [...coefficients, ...named], note);
    } else {
      assert.equal(s.type, "trawl_net");
      const scalars = ["S1", "S2", "L25", "L50", "L75", "SF"];
      assert.deepEqual(Object.keys(s), ["type", ...TRAWL.map(([, k]) => k), "linearMod", ...scalars]);
      compareVectors(sTally, dir, s, TRAWL, note);
      compareScalars(sTally, dir, [...coefficients, ...scalars.map((k) => [k, s[k]])], note);
    }
    assert.deepEqual(problems, []);
  });
}

test("select reads mid-lengths as numbers or labels", () => {
  const catchPerNet = { data: [50, 1, 45, 3, 40, 8, 30, 15], shape: [4, 2] };
  const numeric = pf.select({ midLengths: [6.5, 7.5, 8.5, 9.5], type: "trawl_net", catchPerNet, meshSizes: [1, 3] });
  const labels = pf.select({
    midLengths: ["6.5", "7.5", "8.5", "9.5+"],
    type: "trawl_net",
    catchPerNet,
    meshSizes: Float64Array.from([1, 3]),
  });
  assert.deepEqual(numeric, labels);
  assert.deepEqual(labels.classesNum, Float64Array.from([6.5, 7.5, 8.5, 9.5]));
  assert.ok(Array.isArray(numeric.linearMod));
});

test("select throws where R stops or has no defined result, by kind", () => {
  const kind = (k) => (e) => e.name === "ParrotfishError" && e.kind === k;
  const catchPerNet = { data: [5, 1, 4, 3, 2, 6], shape: [3, 2] };
  const param = { midLengths: [10, 12, 14], type: "gillnet", catchPerNet, meshSizes: [4, 5] };
  assert.throws(() => pf.select({ ...param, midLengths: null }), kind("SelectMissingMidLengths"));
  assert.throws(() => pf.select({ ...param, type: undefined }), kind("SelectMissingType"));
  assert.throws(() => pf.select({ ...param, type: "Gillnet" }), kind("UnknownSelectType"));
  assert.throws(() => pf.select({ ...param, catchPerNet: { data: [5, 4, 2], shape: [3, 1] } }), kind("SelectTooFewNets"));
  assert.throws(() => pf.select({ ...param, midLengths: [10, 12] }), kind("SelectLengthsDiffer"));
  assert.throws(() => pf.select({ ...param, midLengths: ["10", "", "14"] }), kind("EmptyAgeLabel"));
  assert.throws(() => pf.select({ ...param, meshSizes: null }), kind("SelectNoMeshSizes"));
  assert.throws(() => pf.select({ ...param, meshSizes: [] }), kind("SelectNoMeshSizes"));
  const noRatio = { data: [0, 1, 0, 6, 0, 9], shape: [3, 2] };
  assert.throws(() => pf.select({ ...param, catchPerNet: noRatio }), kind("RegressionNoCases"));
  assert.throws(() => pf.select({ ...param, midLengths: [10, Infinity, 14] }), kind("RegressionNotFinite"));
  assert.throws(() => pf.select({ ...param, CatchPerNet_mat: catchPerNet }), kind("InvalidArgument"));
  assert.throws(() => pf.select({ ...param, catchPerNet: [5, 1] }), kind("InvalidArgument"));
  assert.throws(() => pf.select({ ...param, type: 1 }), kind("InvalidArgument"));
});

test("prodMod and select: the values bit-identical to R", (t) => {
  t.diagnostic(`prod_mod: ${pTally}`);
  t.diagnostic(`select: ${sTally}`);
});
