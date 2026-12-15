// mEmpirical, catchCurve, catchCurveAge, zBevertonHolt, zBevertonHoltAge and powellWetherall
// through the JavaScript API, against TropFishR's outputs in reference/output/mempirical/,
// catchcurve/, zbevertonholt/ and powellwetherall/, at the tiers of the Rust parity tests
// (TECHNICAL.md, "Tolerance tiers"; crates/parrotfish-core/tests/parity.rs):
// - CLOSE: M_empirical's estimates; catchCurve's re-binned classes and catch, points, lines and
//   selection ogive; Z_BevertonHolt's three values; powell_wetherall's points and estimates
//   (bit-identical where the maths library is R's, see "Maths library");
// - EXACT: M_empirical's row names and body lengths, each line's first and last point and its
//   residual degrees of freedom; whether there is a selection ogive, whether it has L50 to L95
//   (not for age data), R's names of its values, and whether it warns that the ogive could not
//   be estimated; R's stops as their kinds.
//
// Needs the Node.js build: `npm run build:node` in crates/parrotfish-wasm, then `npm test`.

import { strict as assert } from "node:assert";
import { existsSync, readFileSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import { CloseCount, pf, rError, readCases, reference, rNumber, sameError } from "./reference.mjs";

const outputs = join(reference, "output");

/** R's warning when the selection ogive cannot be estimated, word for word. */
const OGIVE_NOT_ESTIMATED =
  "The selection ogive could not be estimated: fewer than two length or age classes below the " +
  "regression interval have an observed selectivity between 0 and 1. The selection parameters " +
  "(t50, L50, ...) are NA. Try a regression interval (reg_int) that starts at a larger length or age.";

/** The rows of a CSV file R wrote, below its header, split at commas. */
const rows = (path) =>
  readFileSync(path, "utf8")
    .split("\n")
    .slice(1)
    .filter((line) => line !== "")
    .map((line) => line.split(","));

// ---- M_empirical ---------------------------------------------------------------------------

{
  const counts = new CloseCount();
  for (const c of readCases("mempirical")) {
    test(`mempirical ${c.case}`, (t) => {
      const dir = join(outputs, "mempirical", c.case);
      const inputs = {};
      for (const [name, value] of rows(join(dir, "inputs.csv"))) {
        inputs[name] = name === "schooling" ? value === "TRUE" : rNumber(value);
      }
      if (existsSync(join(dir, "Bl.csv"))) inputs.Bl = rows(join(dir, "Bl.csv")).map(([b]) => rNumber(b));
      const method = rows(join(dir, "method.csv")).map(([m]) => m);
      const rMessage = rError(dir);
      if (rMessage !== undefined) {
        assert.throws(() => pf.mEmpirical(method, inputs), (e) => sameError(e, rMessage));
        t.diagnostic(`both stop: ${rMessage}`);
        return;
      }
      const m = pf.mEmpirical(method, inputs);
      const problems = [];
      if (existsSync(join(dir, "Ml.csv"))) {
        const r = rows(join(dir, "Ml.csv"));
        assert.ok(m.Ml instanceof Float64Array);
        assert.equal(m.Ml.length, r.length);
        r.forEach(([b, ml], i) => {
          assert.equal(m.Bl[i], rNumber(b));
          const problem = counts.check(`Ml[${i}]`, m.Ml[i], rNumber(ml));
          if (problem) problems.push(problem);
        });
      } else {
        const r = readFileSync(join(dir, "M.csv"), "utf8")
          .split("\n")
          .slice(1)
          .filter((line) => line !== "")
          .map((line) => [line.slice(0, line.lastIndexOf(",")), line.slice(line.lastIndexOf(",") + 1)]);
        assert.ok(m.M instanceof Float64Array);
        assert.deepEqual(
          m.names,
          r.map(([name]) => (name === "NA" ? null : name)),
        );
        r.forEach(([name, value], i) => {
          const problem = counts.check(name, m.M[i], rNumber(value));
          if (problem) problems.push(problem);
        });
      }
      assert.deepEqual(problems.slice(0, 10), []);
    });
  }
  test("mempirical: values compared", (t) => t.diagnostic(`${counts}`));
}

// ---- catchCurve ----------------------------------------------------------------------------

/** R's data (`catch.csv` with `midlengths.csv` or `ages.csv`) as the API takes it. */
function readData(dir) {
  const [header, ...lines] = readFileSync(join(dir, "catch.csv"), "utf8").trimEnd().split("\n");
  const names = header.split(",");
  const values = lines.map((line) => line.split(",").map(rNumber));
  let catchArg;
  if (header === "catch") catchArg = Float64Array.from(values.map(([v]) => v));
  else if (names[0].startsWith("frame")) catchArg = { columns: names.map((_, j) => values.map((row) => row[j])) };
  else catchArg = { data: Float64Array.from(values.flat()), shape: [values.length, names.length] };

  const agesFile = join(dir, "ages.csv");
  const isAge = existsSync(agesFile);
  let data;
  if (isAge) {
    const [kind, ...ages] = readFileSync(agesFile, "utf8").replace(/\n$/, "").split("\n");
    data = { age: kind === "age" ? ages.map(rNumber) : ages, catch: catchArg };
  } else {
    data = { midLengths: rows(join(dir, "midlengths.csv")).map(([v]) => rNumber(v)), catch: catchArg };
  }
  return { data, isAge };
}

/** R's data, growth parameters and options, as the API takes them; and whether they are ages. */
function inputs(dir) {
  const { data, isAge } = readData(dir);
  const par = {};
  const options = {};
  for (const [name, value] of rows(join(dir, "param.csv"))) {
    if (name === "M") options.M = rNumber(value);
    else par[name] = rNumber(value);
  }
  for (const [name, value] of rows(join(dir, "options.csv"))) {
    if (name === "catch_columns" && value !== "NA") options.catchColumns = value.split(" ").map(Number);
    else if (name === "cumulative") options.cumulative = value === "TRUE";
    else if (name === "calc_ogive") options.calcOgive = value === "TRUE";
    else if (name === "auto") options.auto = value === "TRUE";
    else if (name === "reg_int" && value !== "") {
      options.regInt = value.split(";").map((pair) => pair.split(" ").map(Number));
    } else if (name === "binSize") options.binSize = rNumber(value);
  }
  return { data, par, options, isAge };
}

function compare(cc, dir, counts) {
  const problems = [];
  const check = (what, a, r) => {
    const problem = counts.check(what, a, r);
    if (problem) problems.push(problem);
  };

  const rebinned = join(dir, "rebinned.csv");
  assert.equal(cc.rebinned !== null, existsSync(rebinned));
  if (cc.rebinned !== null) {
    const r = rows(rebinned);
    const catchOf =
      cc.rebinned.catch instanceof Float64Array
        ? (i) => [cc.rebinned.catch[i]]
        : (i) => Array.from(cc.rebinned.catch.data.slice(i * cc.rebinned.catch.shape[1], (i + 1) * cc.rebinned.catch.shape[1]));
    assert.equal(cc.rebinned.midLengths.length, r.length);
    r.forEach(([ml, ...catches], i) => {
      check(`midLengths[${i}]`, cc.rebinned.midLengths[i], rNumber(ml));
      const row = catchOf(i);
      assert.equal(row.length, catches.length);
      catches.forEach((v, j) => check(`catch[${i}, ${j}]`, row[j], rNumber(v)));
    });
  }

  const points = rows(join(dir, "points.csv"));
  assert.ok(cc.x instanceof Float64Array && cc.y instanceof Float64Array);
  assert.equal(cc.x.length, points.length);
  points.forEach(([x, y], i) => {
    check(`x[${i}]`, cc.x[i], rNumber(x));
    check(`y[${i}]`, cc.y[i], rNumber(y));
  });

  const lines = rows(join(dir, "lines.csv"));
  assert.equal(cc.lines.length, lines.length);
  cc.lines.forEach((line, i) => {
    const r = lines[i];
    // from, to and df: EXACT
    assert.deepEqual(line.regInt.slice(0, 2).map(String), r.slice(0, 2), `line ${i}`);
    assert.equal(String(line.dfResidual), r[6], `line ${i}`);
    const values = [
      ["intercept", line.intercept, r[2]],
      ["slope", line.slope, r[3]],
      ["seSlope", line.seSlope, r[4]],
      ["rSquared", line.rSquared, r[5]],
      ["Z", line.Z, r[7]],
      ["se", line.se, r[8]],
      ["ciLow", line.confidenceInt[0], r[9]],
      ["ciHigh", line.confidenceInt[1], r[10]],
      ["FM", line.FM ?? NaN, r[11]],
    ];
    for (const [what, a, b] of values) check(`line ${i} ${what}`, a, rNumber(b));
  });

  const ogive = join(dir, "ogive.csv");
  assert.equal(cc.ogive !== null, existsSync(ogive));
  if (cc.ogive !== null) {
    const o = cc.ogive;
    const names = ["intercept", "T1", "T2", "t50", "t75", "t95"];
    // age data has no L50, L75 or L95, and R's result no element of that name
    const lengths = [o.L50, o.L75, o.L95].map((v) => v !== null);
    assert.ok(lengths.every((l) => l === lengths[0]));
    if (o.L50 !== null) names.push("L50", "L75", "L95");
    const r = rows(ogive);
    assert.deepEqual(
      r.map(([name]) => name),
      names,
    );
    // R's names for its values (T1 and T2 are not in its result)
    for (const [name, , rName] of r) if (name !== "T1" && name !== "T2") assert.equal(rName, name);
    r.forEach(([name, value]) => check(name, o[name], rNumber(value)));
    // R's warning that the ogive could not be estimated, and parrotfish's
    const warnings = join(dir, "warnings.txt");
    const rWarns = existsSync(warnings) && readFileSync(warnings, "utf8").includes(OGIVE_NOT_ESTIMATED);
    assert.equal(o.warning, rWarns ? OGIVE_NOT_ESTIMATED : null);
    const sobs = rows(join(dir, "sobs.csv"));
    assert.equal(o.Sobs.length, sobs.length);
    sobs.forEach(([s, ln], i) => {
      check(`Sobs[${i}]`, o.Sobs[i], rNumber(s));
      check(`ln_1_S_1[${i}]`, o.ln_1_S_1[i], rNumber(ln));
    });
    const sest = rows(join(dir, "sest.csv"));
    assert.equal(o.Sest.length, sest.length);
    sest.forEach(([s], i) => check(`Sest[${i}]`, o.Sest[i], rNumber(s)));
  }
  assert.deepEqual(problems.slice(0, 10), []);
}

{
  const counts = new CloseCount();
  for (const c of readCases("catchcurve")) {
    test(`catchcurve ${c.case}`, (t) => {
      const dir = join(outputs, "catchcurve", c.case);
      const { data, par, options, isAge } = inputs(dir);
      const run = isAge ? () => pf.catchCurveAge(data, options) : () => pf.catchCurve(data, par, options);
      const rMessage = rError(dir);
      if (rMessage !== undefined) {
        assert.throws(run, (e) => sameError(e, rMessage));
        t.diagnostic(`both stop: ${rMessage}`);
        return;
      }
      compare(run(), dir, counts);
    });
  }
  test("catchcurve: values compared", (t) => t.diagnostic(`${counts}`));
}

// ---- Z_BevertonHolt and powell_wetherall ------------------------------------------------------

/** `param.csv`: the growth parameters, and the options as the API takes them. */
function paramInputs(dir) {
  const par = {};
  const options = {};
  for (const [name, value] of rows(join(dir, "param.csv"))) {
    if (name === "Linf" || name === "K") par[name] = rNumber(value);
    else if (name === "Lprime_tprime") options.LprimeTprime = rNumber(value);
    // R's NA: none; empty: numeric(0)
    else if (name === "catch_columns" && value !== "NA") {
      options.catchColumns = value === "" ? [] : value.split(" ").map(Number);
    } else if (name === "reg_int") options.regInt = value.split(" ").map(Number);
  }
  return { par, options };
}

{
  const counts = new CloseCount();
  for (const c of readCases("zbevertonholt")) {
    test(`zbevertonholt ${c.case}`, (t) => {
      const dir = join(outputs, "zbevertonholt", c.case);
      const { data, isAge } = readData(dir);
      const { par, options } = paramInputs(dir);
      const run = isAge ? () => pf.zBevertonHoltAge(data, options) : () => pf.zBevertonHolt(data, par, options);
      const rMessage = rError(dir);
      if (rMessage !== undefined) {
        assert.throws(run, (e) => sameError(e, rMessage));
        t.diagnostic(`both stop: ${rMessage}`);
        return;
      }
      const z = run();
      const r = rows(join(dir, "result.csv"));
      assert.deepEqual(
        Object.keys(z),
        r.map(([name]) => name),
      );
      const problems = [];
      for (const [name, value] of r) {
        const problem = counts.check(name, z[name], rNumber(value));
        if (problem) problems.push(problem);
      }
      assert.deepEqual(problems, []);
    });
  }
  test("zbevertonholt: values compared", (t) => t.diagnostic(`${counts}`));
}

{
  const counts = new CloseCount();
  for (const c of readCases("powellwetherall")) {
    test(`powellwetherall ${c.case}`, (t) => {
      const dir = join(outputs, "powellwetherall", c.case);
      const { data, isAge } = readData(dir);
      assert.ok(!isAge);
      const { par, options } = paramInputs(dir);
      assert.deepEqual(par, {});
      const run = () => pf.powellWetherall(data, options);
      const rMessage = rError(dir);
      if (rMessage !== undefined) {
        assert.throws(run, (e) => sameError(e, rMessage));
        t.diagnostic(`both stop: ${rMessage}`);
        return;
      }
      const pw = run();
      const problems = [];
      const check = (what, a, r) => {
        const problem = counts.check(what, a, r);
        if (problem) problems.push(problem);
      };
      const points = rows(join(dir, "points.csv"));
      assert.ok(pw.Lprime instanceof Float64Array && pw.Lmean_Lprime instanceof Float64Array);
      assert.equal(pw.Lprime.length, points.length);
      assert.equal(pw.Lmean_Lprime.length, points.length);
      points.forEach(([lprime, lmeanLprime], i) => {
        check(`Lprime[${i}]`, pw.Lprime[i], rNumber(lprime));
        check(`Lmean_Lprime[${i}]`, pw.Lmean_Lprime[i], rNumber(lmeanLprime));
      });
      const values = {
        Linf_est: pw.Linf_est,
        se_Linf: pw.se_Linf,
        confidenceInt_Linf_lo: pw.confidenceInt_Linf[0],
        confidenceInt_Linf_up: pw.confidenceInt_Linf[1],
        ZK: pw.ZK,
        se_ZK: pw.se_ZK,
        confidenceInt_ZK_lo: pw.confidenceInt_ZK[0],
        confidenceInt_ZK_up: pw.confidenceInt_ZK[1],
      };
      const r = rows(join(dir, "result.csv"));
      assert.deepEqual(
        r.map(([name]) => name),
        Object.keys(values),
      );
      for (const [name, value] of r) check(name, values[name], rNumber(value));
      assert.deepEqual(problems.slice(0, 10), []);
    });
  }
  test("powellwetherall: values compared", (t) => t.diagnostic(`${counts}`));
}
