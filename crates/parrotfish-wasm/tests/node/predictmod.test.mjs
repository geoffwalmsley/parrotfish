// predict_mod through the JavaScript API (predictModYpr, predictModThompBell), against
// TropFishR's outputs in reference/output/predictmod_ypr/, predictmod_tb_grid/ and
// predictmod_tb_fm/, at the tiers of the Rust parity tests (TECHNICAL.md, "Tolerance tiers";
// crates/parrotfish-core/tests/parity/prediction.rs and thomp_bell.rs):
// - CLOSE: every value of the result; bit-identical on x86_64 Linux, but one yield of
//   predictmod_tb_grid and one value of predictmod_tb_fm (TECHNICAL.md, "Summation");
// - EXACT: the Thompson and Bell reference points F01, Fmax, F05 and F04; which columns R has,
//   the shapes, and where R keeps the error of the spline of the SPR; R's stops as their kinds
//   (an LW_unit R rejects is the API's InvalidArgument).
//
// R's param lists go in as objects by R's names, R's s_list as selectOgive takes it (a list
// of one element as an object of one entry, the knife edge). Every case runs.
//
// Needs the Node.js build: `npm run build:node` in crates/parrotfish-wasm, then `npm test`.

import { strict as assert } from "node:assert";
import { existsSync, readFileSync, readdirSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import { CloseCount, identical, pf, rError, rNumber, readCases, readNameValues, reference, sameError } from "./reference.mjs";

const FAMILIES = ["predictmod_ypr", "predictmod_tb_grid", "predictmod_tb_fm"];
const SCALARS = new Set(["Linf", "Winf", "K", "t0", "tr", "Lr", "tc", "Lc", "Lmat", "wmat", "a", "b"]);
const S_LIST_SCALARS = new Set(["Lc", "L50", "L75", "select_p1", "select_p2", "tc"]);

const numbers = (value) => value.split(/\s+/).filter((v) => v !== "").map(rNumber);

/** param.csv, par.csv or s_list.csv as an object by R's names. */
function readList(path, scalars) {
  const list = {};
  for (const [name, value] of readNameValues(path)) {
    if (name === "selecType") list[name] = value;
    else if (scalars.has(name)) list[name] = rNumber(value);
    else list[name] = Float64Array.from(numbers(value));
  }
  return list;
}

function readParam(dir, family) {
  if (family === "predictmod_ypr") return readList(join(dir, "param.csv"), new Set([...SCALARS, "M"]));
  const param = readList(join(dir, "param.csv"), SCALARS);
  const ages = join(dir, "ages.csv");
  if (existsSync(ages)) {
    const [header, ...rows] = readFileSync(ages, "utf8").trimEnd().split("\n");
    param.age = header === "label" ? rows : Float64Array.from(rows.map(rNumber));
  } else {
    param.midLengths = Float64Array.from(numbers(readFileSync(join(dir, "midlengths.csv"), "utf8").split("\n").slice(1).join(" ")));
  }
  if (existsSync(join(dir, "par.csv"))) {
    const par = readList(join(dir, "par.csv"), SCALARS);
    // R reads neither from par
    delete par.meanWeight;
    delete par.meanValue;
    param.par = par;
  }
  return param;
}

/** R's arguments, and the API's options. */
const OPTIONS = {
  FM_change: "FMChange",
  E_change: "EChange",
  Lc_change: "LcChange",
  tc_change: "tcChange",
  "curr.E": "currE",
  "curr.Lc": "currLc",
  Lmin: "lmin",
  Lincr: "lincr",
  stock_size_1: "stockSize1",
};

function readOptions(dir) {
  const options = {};
  for (const [name, value] of readNameValues(join(dir, "args.csv"))) {
    if (["FM_change", "E_change", "Lc_change", "tc_change"].includes(name)) options[OPTIONS[name]] = numbers(value);
    else if (name in OPTIONS) options[OPTIONS[name]] = rNumber(value);
    else if (name === "FM_relative") options.FMRelative = value === "TRUE";
    else if (name === "plus_group") options.plusGroup = Number(value);
    else if (name === "age_unit") options.ageUnit = value;
    else if (name === "LW_unit") options.LWUnit = value;
    else if (name === "s_list_length") {
      options.sList = readList(join(dir, "s_list.csv"), S_LIST_SCALARS);
      assert.equal(Object.keys(options.sList).length, Number(value));
    } else assert.fail(`args.csv: ${name}`);
  }
  return options;
}

function readFrame(path) {
  const [header, ...rows] = readFileSync(path, "utf8").trimEnd().split("\n");
  return { header: header.split(","), rows: rows.map((row) => row.split(",")) };
}

/** CLOSE (or EXACT) comparisons, collecting the problems. */
class Compare {
  count = new CloseCount();
  problems = [];

  value(what, a, r, exact = false) {
    if (exact) {
      if (!identical(a, r)) this.problems.push(`${what}: ${a} vs R ${r}`);
      return;
    }
    const problem = this.count.check(what, a, r);
    if (problem !== undefined) this.problems.push(problem);
  }

  vector(what, a, r) {
    assert.ok(a instanceof Float64Array, what);
    if (a.length !== r.length) {
      this.problems.push(`${what}: ${a.length} values vs R ${r.length}`);
      return;
    }
    a.forEach((v, i) => this.value(`${what}[${i + 1}]`, v, r[i]));
  }

  /** A vector R has only when its file is there: `null` here otherwise. */
  file(what, a, path) {
    if (!existsSync(path)) {
      if (a !== null) this.problems.push(`${what}: JavaScript has it, R's is NULL`);
      return;
    }
    this.vector(what, a, readFileSync(path, "utf8").split("\n").slice(1).filter((l) => l !== "").map(rNumber));
  }

  /** A data frame R wrote, against an object of columns (`null` for those R lacks), by R's names. */
  columns(what, columns, path, exact = new Set()) {
    const { header, rows } = readFrame(path);
    const names = Object.keys(columns).filter((name) => columns[name] !== null);
    if (names.join() !== header.join()) {
      this.problems.push(`${what}: columns ${names} vs R ${header}`);
      return;
    }
    header.forEach((name, c) => {
      const values = typeof columns[name] === "number" ? [columns[name]] : Array.from(columns[name]);
      if (values.length !== rows.length) {
        this.problems.push(`${what} ${name}: ${values.length} values vs R ${rows.length}`);
        return;
      }
      values.forEach((v, i) => this.value(`${what} ${name}[${i + 1}]`, v, rNumber(rows[i][c]), exact.has(name)));
    });
  }
}

function currents(compare, values, dir, rNames) {
  const path = join(dir, "currents.csv");
  if (values === null || !existsSync(path)) {
    if ((values === null) === existsSync(path)) compare.problems.push(`currents: JavaScript ${values !== null}, R ${existsSync(path)}`);
    return;
  }
  // a row per curr.F, the other columns repeated
  const rows = typeof values.currF === "number" ? 1 : values.currF.length;
  const columns = {};
  for (const [key, name] of rNames) columns[name] = key === "currF" ? values.currF : Array(rows).fill(values[key]);
  compare.columns("currents", columns, path);
}

const YPR_CURRENTS = [
  ["currLc", "curr.Lc"],
  ["currTc", "curr.tc"],
  ["currE", "curr.E"],
  ["currF", "curr.F"],
  ["currYPR", "curr.YPR"],
  ["currYPRRel", "curr.YPR.rel"],
  ["currBPR", "curr.BPR"],
  ["currBPRRel", "curr.BPR.rel"],
];
const TB_CURRENTS = [
  ["currLc", "curr.Lc"],
  ["currTc", "curr.tc"],
  ["currE", "curr.E"],
  ["currF", "curr.F"],
  ["currC", "curr.C"],
  ["currY", "curr.Y"],
  ["currV", "curr.V"],
  ["currB", "curr.B"],
  ["currSSB", "curr.SSB"],
  ["currSPR", "curr.SPR"],
];
const RUN_COLUMNS = { Y_RRel: "Y_R.rel", B_RRel: "B_R.rel", B_RPercent: "B_R.percent" };

function compareYpr(result, dir) {
  const compare = new Compare();
  for (const name of ["FM_change", "Lc", "tc"]) compare.file(name, result[name], join(dir, `${name}.csv`));
  const { header, rows } = readFrame(join(dir, "runs.csv"));
  result.list_Lc_runs.forEach((run, i) => {
    const rRows = rows.filter((row) => Number(row[0]) === i + 1).map((row) => row.slice(1));
    const present = Object.keys(run).filter((k) => run[k] !== null);
    if (present.map((k) => RUN_COLUMNS[k] ?? k).join() !== header.slice(1).join()) {
      compare.problems.push(`run ${i + 1}: columns ${present} vs R ${header.slice(1)}`);
      return;
    }
    present.forEach((k, c) => compare.vector(`run ${i + 1} ${k}`, run[k], rRows.map((r) => rNumber(r[c]))));
  });
  assert.equal(rows.length, result.list_Lc_runs.reduce((n, run) => n + run.FM.length, 0));
  compare.columns("df_Es", result.df_Es, join(dir, "df_Es.csv"));
  currents(compare, result.currents, dir, YPR_CURRENTS);
  return compare;
}

function compareGrid(result, dir) {
  const compare = new Compare();
  assert.equal(result.branch, "grid");
  for (const name of ["FM_change", "E_change", "Lt", "sel", "Lc_change", "tc_change"]) compare.file(name, result[name], join(dir, `${name}.csv`));
  for (const name of ["C", "Y", "V", "B", "SSB", "SPR"]) {
    const { data, shape } = result[`mat_FM_Lc_com${name}`];
    const { header, rows } = readFrame(join(dir, `mat_${name}.csv`));
    assert.deepEqual(shape, [rows.length, header.length], name);
    assert.equal(result.Lc.length, shape[1]);
    data.forEach((v, k) => {
      const [i, j] = [Math.floor(k / shape[1]), k % shape[1]];
      compare.value(`mat_${name}[${i + 1}, ${j + 1}]`, v, rNumber(rows[i][j]));
    });
  }
  compare.columns("df_Es", result.df_Es, join(dir, "df_Es.csv"), new Set(["F01", "Fmax", "F05"]));
  currents(compare, result.currents, dir, TB_CURRENTS);
  return compare;
}

function compareFm(result, dir) {
  const compare = new Compare();
  assert.equal(result.branch, "FM_change");
  const totals = {};
  for (const name of ["totC", "totY", "totV", "meanB", "meanSSB", "SPR", "FM_change", "E_change"]) totals[name] = result[name];
  compare.columns("totals", totals, join(dir, "totals.csv"));
  const { header, rows } = readFrame(join(dir, "df_Es.csv"));
  const dfEs = Object.fromEntries(Object.entries(result.df_Es).filter(([, v]) => v !== null));
  if (Object.keys(dfEs).join() !== header.join() || rows.length !== 1) {
    compare.problems.push(`df_Es: columns ${Object.keys(dfEs)} vs R ${header}`);
    return compare;
  }
  header.forEach((name, c) => {
    const r = rows[0][c];
    if (r === "try-error") {
      // R's character error object: NaN here, and the spline's error
      if (!Number.isNaN(dfEs[name]) || result.sprSplineError === null) compare.problems.push(`df_Es ${name}: ${dfEs[name]} vs R's try-error`);
      return;
    }
    compare.value(`df_Es ${name}`, dfEs[name], rNumber(r), ["F01", "Fmax", "F05", "F04"].includes(name));
  });
  currents(compare, result.currents, dir, TB_CURRENTS);
  return compare;
}

const COMPARE = { predictmod_ypr: compareYpr, predictmod_tb_grid: compareGrid, predictmod_tb_fm: compareFm };

for (const family of FAMILIES) {
  const outputs = join(reference, "output", family);
  const cases = readCases(family);

  test(`${family}: every case has an output folder and back`, () => {
    assert.deepEqual(cases.map((c) => c.case).sort(), readdirSync(outputs).sort());
  });

  for (const c of cases) {
    test(`${family} ${c.case}`, () => {
      const dir = join(outputs, c.case);
      const param = readParam(dir, family);
      const options = readOptions(dir);
      const run = () => (family === "predictmod_ypr" ? pf.predictModYpr(param, options) : pf.predictModThompBell(param, options));
      const rMessage = rError(dir);
      if (rMessage !== undefined) {
        assert.throws(run, (error) => {
          if (!["kg", "g", undefined].includes(options.LWUnit)) {
            // an LW_unit R rejects (match.arg): the API's own error
            assert.equal(error.kind, "InvalidArgument");
            assert.ok(error.message.startsWith("options.LWUnit must be"), error.message);
            return true;
          }
          assert.ok(sameError(error, rMessage), `R: ${rMessage}; JavaScript: ${error.kind}: ${error.message}`);
          return true;
        });
        return;
      }
      const compare = COMPARE[family](run(), dir);
      assert.deepEqual(compare.problems.slice(0, 10), []);
    });
  }
}
