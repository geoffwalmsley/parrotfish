// vpaAge and vpaLength through the JavaScript API, against TropFishR's outputs in
// reference/output/vpa/, at the tiers of the Rust parity tests (TECHNICAL.md, "Tolerance
// tiers"; crates/parrotfish-core/tests/parity/vpa.rs):
// - CLOSE: every output (`classes.num`, `catch.cohort`, `catch_numbers`, `FM_calc`, `Z`,
//   `survivors_L1`, `survivors_L2`, `annualMeanNr`, `natLoss`, `meanBodyWeight`,
//   `meanBiomassTon`, `yieldTon`) and the raising table's landings, sample weights and factors,
//   bit-identical on x86_64 Linux and aarch64 macOS;
// - EXACT: which outputs R's result has; R's warnings and printed messages, word for word and in
//   order; the raising table's first column's name, its groups and `estimated`; R's stops as
//   their kinds.
//
// The 25 cases with `landings` (#134) pass R's `landings`, `sampleWeight` and `raiseBy` in the
// options, named vectors as objects, and the data's dates in `data.dates`.
//
// Needs the Node.js build: `npm run build:node` in crates/parrotfish-wasm, then `npm test`.

import { strict as assert } from "node:assert";
import { existsSync, readFileSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import {
  CloseCount,
  compareRaising,
  pf,
  rError,
  rNumber,
  readCases,
  readCatch,
  readDates,
  readNameValues,
  readPerGroup,
  reference,
  sameError,
} from "./reference.mjs";

const outputs = join(reference, "output", "vpa");

/** R's names of the outputs, and the API's. */
const OUTPUTS = {
  "classes.num": "classesNum",
  "catch.cohort": "catchCohort",
  catch_numbers: "catch_numbers",
  FM_calc: "FM_calc",
  Z: "Z",
  survivors_L1: "survivors_L1",
  survivors_L2: "survivors_L2",
  annualMeanNr: "annualMeanNr",
  natLoss: "natLoss",
  meanBodyWeight: "meanBodyWeight",
  meanBiomassTon: "meanBiomassTon",
  yieldTon: "yieldTon",
};

/** R's arguments, and the API's options. */
const OPTIONS = {
  catch_unit: "catchUnit",
  catch_corFac: "catchCorFac",
  terminalF: "terminalF",
  terminalE: "terminalE",
  analysis_type: "analysisType",
  algorithm: "algorithm",
  LW_unit: "LWUnit",
};

const lines = (path) => readFileSync(path, "utf8").split("\n").slice(1).filter((l) => l !== "");
const nameValues = readNameValues;
const linesOf = (path) => (existsSync(path) ? readFileSync(path, "utf8").split("\n").filter((l) => l !== "") : []);

/** Whether the data are ages, and R's data, parameters and options as the API takes them. */
function inputs(dir) {
  const catchArg = readCatch(join(dir, "catch.csv")).arg;

  const agesFile = join(dir, "ages.csv");
  const isAge = existsSync(agesFile);
  let data;
  if (isAge) {
    const [ageHeader, ...ages] = readFileSync(agesFile, "utf8").split("\n").filter((l) => l !== "");
    data = { age: ageHeader === "age" ? ages.map(rNumber) : ages, catch: catchArg };
  } else {
    data = { midLengths: Float64Array.from(lines(join(dir, "midlengths.csv")).map(rNumber)), catch: catchArg };
    const dates = readDates(dir);
    if (dates !== undefined) data.dates = dates;
  }

  const par = {};
  for (const [name, value] of nameValues(join(dir, "param.csv"))) {
    if (name === "M") (par.M ??= []).push(rNumber(value));
    else par[name] = rNumber(value);
  }

  const options = {};
  for (const [name, value] of nameValues(join(dir, "options.csv"))) {
    if (name === "catch_columns") {
      if (value !== "NA") options.catchColumns = value.split(" ").map(Number);
    } else if (name === "catch_unit") {
      options.catchUnit = value === "NA" ? null : value;
    } else if (name === "plus_group") {
      options.plusGroup = value === "TRUE";
    } else if (name in OPTIONS) {
      const numeric = ["catch_corFac", "terminalF", "terminalE"].includes(name);
      options[OPTIONS[name]] = numeric ? rNumber(value) : value;
    } else {
      throw new Error(`options.csv: unknown argument ${name}`);
    }
  }
  // landings, sampleWeight and raiseBy, when the case has landings
  if (existsSync(join(dir, "landings.csv"))) {
    options.landings = readPerGroup(join(dir, "landings.csv"));
    const weight = join(dir, "sampleweight.csv");
    if (existsSync(weight)) options.sampleWeight = readPerGroup(weight);
    for (const [name, value] of nameValues(join(dir, "raise.csv"))) {
      assert.equal(name, "raiseBy");
      options.raiseBy = value;
    }
  }
  return { isAge, data, par, options };
}

/** R's outputs, by R's names. */
function rResults(dir) {
  const results = {};
  for (const line of lines(join(dir, "results.csv"))) {
    const [output, , value] = line.split(",");
    (results[output] ??= []).push(rNumber(value));
  }
  return results;
}

{
  const cases = readCases("vpa");
  test("vpa: 114 cases, 25 with landings", () => {
    assert.equal(cases.length, 114);
    assert.equal(cases.filter((c) => c.landings !== "").length, 25);
  });
  const counts = new CloseCount();
  for (const c of cases) {
    test(`vpa ${c.case}`, (t) => {
      const dir = join(outputs, c.case);
      const { isAge, data, par, options } = inputs(dir);
      const run = () => (isAge ? pf.vpaAge(data, par, options) : pf.vpaLength(data, par, options));
      const rMessage = rError(dir);
      if (rMessage !== undefined) {
        assert.throws(run, (e) => {
          assert.ok(sameError(e, rMessage), `R: ${rMessage}; parrotfish: ${e.kind}: ${e.message}`);
          return true;
        });
        t.diagnostic(`both stop: ${rMessage}`);
        return;
      }
      const vpa = run();
      // EXACT: R's warnings and printed messages, in order
      assert.deepEqual(vpa.warnings, linesOf(join(dir, "warnings.txt")));
      assert.deepEqual(
        vpa.messages.flatMap((m) => m.split("\n")),
        linesOf(join(dir, "messages.txt")),
      );
      // CLOSE: every output R's result has, and none it does not
      const r = rResults(dir);
      for (const name of Object.keys(r)) assert.ok(name in OUTPUTS, `results.csv: unknown output ${name}`);
      const problems = [];
      for (const [rName, key] of Object.entries(OUTPUTS)) {
        const values = vpa[key];
        if (!(rName in r)) {
          assert.equal(values, null, `${key}: R has none`);
          continue;
        }
        assert.ok(values instanceof Float64Array, `${key}: parrotfish has none`);
        assert.equal(values.length, r[rName].length, key);
        r[rName].forEach((rv, i) => {
          const problem = counts.check(`${rName}[${i + 1}]`, values[i], rv);
          if (problem) problems.push(problem);
        });
      }
      // the raising table, when R's result has one
      const raising = join(dir, "raising.csv");
      if (existsSync(raising)) {
        assert.ok(vpa.raising, "raising: parrotfish has none");
        problems.push(...compareRaising(vpa.raising, raising, counts));
      } else {
        assert.equal(vpa.raising, null, "raising: R has none");
      }
      assert.deepEqual(problems.slice(0, 10), []);
    });
  }
  test("vpa: values compared", (t) => t.diagnostic(`${counts}`));
}
