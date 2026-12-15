// elefanRsa through the JavaScript API, against TropFishR's ELEFAN outputs in
// reference/output/elefan/, at the tiers of the Rust parity tests (TECHNICAL.md, "Tolerance
// tiers"; crates/parrotfish-core/tests/parity/elefan.rs): the names of score_mat and the
// estimates' Linf, K, C, ts, ncohort and agemax EXACT; score_mat, the estimates' t_anchor, phiL
// and Rn_max, and each cell's t_anchor and ESP (against R's last evaluation of that cell)
// CLOSE; R's stops as ParrotfishErrors. The Rust test also compares every evaluation of the
// score, which the JavaScript API does not return. `progress` must see every cell, with the
// values of the result.
//
// Needs the Node.js build: `npm run build:node` in crates/parrotfish-wasm, then `npm test`.

import { strict as assert } from "node:assert";
import { readFileSync, readdirSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import {
  CloseCount,
  csvFields,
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

const outputs = join(reference, "output/elefan");
const cases = readCases("elefan");
const total = { cases: 0, identical: 0, values: 0 };

/** `name,value` rows; a vector repeats its name. */
function readNamed(path) {
  const named = {};
  for (const { name, value } of readRows(path)) (named[name] ??= []).push(value);
  return named;
}

/** The arguments R used (`args.csv` and the case's columns), as elefanRsa's options. */
function readOptions(c, dir) {
  const args = readNamed(join(dir, "args.csv"));
  const options = {
    ma: Number(c.MA),
    addlSqrt: c.addl_sqrt === "TRUE",
    flaggingOut: c.flagging_out === "TRUE",
    method: c.method,
    crossMax: c.cross_max === "TRUE",
  };
  const one = (name) => (args[name] === undefined ? undefined : rNumber(args[name][0]));
  for (const [r, js] of [["Linf_fix", "linfFix"], ["C", "C"], ["ts", "ts"], ["agemax", "agemax"]]) {
    if (args[r] !== undefined) options[js] = one(r);
  }
  if (args.Linf_range) options.linfRange = Float64Array.from(args.Linf_range, rNumber);
  if (args.K_range) options.kRange = args.K_range.map(rNumber);
  if (args.cross_date) {
    options.crossDate = args.cross_date[0];
    options.crossMidLength = one("cross_midLength");
  }
  return options;
}

/** Compares a result with R's; returns the problems and the counts. */
function compare(rust, cells, dir) {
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

  // score_mat: its names EXACT, its scores CLOSE
  const [header, ...rows] = readFileSync(join(dir, "score_mat.csv"), "utf8").trimEnd().split("\n");
  assert.deepEqual(rust.linfNames, csvFields(header).slice(1), "Linf names");
  assert.deepEqual(rust.kNames, rows.map((r) => r.split(",")[0]), "K names");
  exact += rust.linfNames.length + rust.kNames.length;
  const [nK, nLinf] = rust.scoreMat.shape;
  assert.deepEqual([nK, nLinf], [rows.length, header.split(",").length - 1], "score_mat's shape");
  assert.deepEqual(rust.espMat.shape, rust.scoreMat.shape);
  assert.deepEqual(rust.tAnchorMat.shape, rust.scoreMat.shape);
  assert.equal(rust.linfs.length, nLinf);
  assert.equal(rust.ks.length, nK);
  rows.forEach((row, ki) =>
    row.split(",").slice(1).forEach((v, li) => {
      near(`score_mat[${ki + 1}, ${li + 1}]`, rust.scoreMat.data[ki * nLinf + li], rNumber(v));
    }),
  );
  assert.equal(rust.scoreMat.data[rust.best[0] * nLinf + rust.best[1]], rust.RnMax);

  // the estimates
  const r = Object.fromEntries(
    Object.entries(readNamed(join(dir, "result.csv"))).map(([k, v]) => [k, rNumber(v[0])]),
  );
  for (const name of ["Linf", "K", "C", "ts"]) {
    same(name, rust[name], r[name]);
    assert.equal(rust.par[name], rust[name]);
  }
  same("agemax", rust.agemax, r.agemax);
  same("ncohort", rust.ncohort, r.ncohort);
  near("t_anchor", rust.tAnchor, r.t_anchor);
  near("phiL", rust.phiL, r.phiL);
  near("Rn_max", rust.RnMax, r.Rn_max);
  near("fESP", rust.RnMax, r.fESP);
  assert.deepEqual(Object.keys(rust.par), ["Linf", "K", "tAnchor", "C", "ts", "phiL"]);
  assert.equal(rust.par.tAnchor, rust.tAnchor);
  assert.equal(rust.par.phiL, rust.phiL);

  // Each cell's t_anchor and ESP: R's last evaluation of the cell, by its Linf and K, where no
  // other cell has the same (the last row of evals.csv is the fit of the estimates)
  const key = (linf, k) => `${linf} ${k.toPrecision(12)}`;
  const last = new Map();
  for (const e of readRows(join(dir, "evals.csv")).slice(0, -1)) {
    last.set(key(rNumber(e.Linf), rNumber(e.K)), e);
  }
  const count = new Map();
  for (const linf of rust.linfs) for (const k of rust.ks) {
    count.set(key(linf, k), (count.get(key(linf, k)) ?? 0) + 1);
  }
  let compared = 0;
  rust.ks.forEach((k, ki) =>
    rust.linfs.forEach((linf, li) => {
      if (count.get(key(linf, k)) > 1) return; // a K repeated in K_range
      const e = last.get(key(linf, k));
      near(`t_anchor ${key(linf, k)}`, rust.tAnchorMat.data[ki * nLinf + li], rNumber(e.t_anchor));
      near(`ESP ${key(linf, k)}`, rust.espMat.data[ki * nLinf + li], rNumber(e.ESP));
      compared += 1;
    }),
  );
  assert.ok(compared > 0);

  // progress saw every cell, in R's order (Linf outer, K inner), with the result's values
  assert.deepEqual(
    cells.map((p) => [p.cell, p.nCells, p.row, p.column]),
    Array.from({ length: nK * nLinf }, (_, i) => [i + 1, nK * nLinf, i % nK, Math.floor(i / nK)]),
  );
  for (const p of cells) {
    const i = p.row * nLinf + p.column;
    assert.ok(sameBits(p.score, rust.scoreMat.data[i]), "progress score");
    assert.ok(sameBits(p.ESP, rust.espMat.data[i]), "progress ESP");
    assert.ok(sameBits(p.tAnchor, rust.tAnchorMat.data[i]), "progress tAnchor");
    assert.equal(p.Linf, rust.linfs[p.column]);
    assert.equal(p.K, rust.ks[p.row]);
  }
  return { problems, exact, closeCount };
}

// Run step-wise too (ElefanRsaRun, #59) unless they are among the slower: bit for bit the fit
// and the progress of one call.
const NOT_STEPPED = new Set(["elefan_vignette_cross", "elefan_default_k"]);

for (const c of cases) {
  test(`elefanRsa ${c.case}`, (t) => {
    const dir = join(outputs, c.case);
    const lfq = pf.LfqData.fromCsv(readFileSync(join(dir, "input.csv"), "utf8"));
    const options = readOptions(c, dir);
    const cells = [];
    const progress = (p) => {
      cells.push(p);
    };

    const rMessage = rError(dir);
    if (rMessage !== undefined) {
      assert.throws(() => pf.elefanRsa(lfq, { ...options, progress }), (e) => sameError(e, rMessage));
      assert.throws(() => stepped(pf.ElefanRsaRun, lfq, options), (e) => sameError(e, rMessage));
      t.diagnostic(`both stop: ${rMessage}`);
      lfq.free();
      return;
    }
    const rust = pf.elefanRsa(lfq, { ...options, progress });
    assert.equal(rust.cancelled, false);
    if (!NOT_STEPPED.has(c.case)) {
      assert.deepEqual(stepped(pf.ElefanRsaRun, lfq, options), { result: rust, steps: cells });
    }
    const { problems, exact, closeCount } = compare(rust, cells, dir);
    assert.deepEqual(problems.slice(0, 10), []);
    total.cases += 1;
    total.identical += exact + closeCount.identical;
    total.values += exact + closeCount.values;
    t.diagnostic(
      `${rust.linfs.length} x ${rust.ks.length} grid: ${exact} values identical; ` +
        `score_mat, t_anchor and ESP ${closeCount}`,
    );
    lfq.free();
  });
}

/** A case's `Linf_range` or `K_range` written as "from, to, steps", as `elefanGrid`'s arguments. */
function gridExpr(expr) {
  const e = expr.replace(/\s/g, "");
  const m =
    /^exp\(seq\((?:from=)?log\(([^()]+)\),(?:to=)?log\(([^()]+)\),length\.out=(\d+)\)\)$/.exec(e) ??
    /^seq\((?:from=)?([^(),]+),(?:to=)?([^(),]+),length\.out=(\d+)\)$/.exec(e);
  return m && [Number(m[1]), Number(m[2]), Number(m[3]), e.startsWith("exp(")];
}

test("elefanGrid gives R's Linf_range and K_range, bit for bit (#128)", (t) => {
  let n = 0;
  for (const c of cases) {
    const args = readNamed(join(outputs, c.case, "args.csv"));
    for (const name of ["Linf_range", "K_range"]) {
      const grid = gridExpr(c[name]);
      if (!grid || !args[name]) continue;
      const r = args[name].map(rNumber);
      const x = pf.elefanGrid(...grid);
      assert.ok(x instanceof Float64Array);
      assert.equal(x.length, r.length, `${c.case} ${name}`);
      x.forEach((v, i) => assert.ok(sameBits(v, r[i]), `${c.case} ${name}[${i + 1}]: ${v} vs R ${r[i]}`));
      n += x.length;
    }
  }
  assert.ok(n >= 160);
  t.diagnostic(`${n}/${n} grid values identical`);
  assert.deepEqual([...pf.elefanGrid(3, 9, 2)], [3, 9]);
  assert.deepEqual([...pf.elefanGrid(3, 9, 1, true)], [...pf.elefanGrid(3, 3, 1, true)]);
  assert.throws(() => pf.elefanGrid(0, 4, 30, true), (e) => sameError(e, "'from' must be a finite number"));
  assert.throws(() => pf.elefanGrid(1, Number.NaN, 3), (e) => sameError(e, "'to' must be a finite number"));
  assert.throws(() => pf.elefanGrid(1, 2, 2.5), /lengthOut must be a whole number/);
});

test("elefan summary", (t) => {
  t.diagnostic(
    `ELEFAN through JavaScript: ${total.cases} fits match R; ` +
      `${total.identical}/${total.values} values bit-identical`,
  );
});

test("every elefan output folder is a case", () => {
  const names = new Set(cases.map((c) => c.case));
  for (const dir of readdirSync(outputs)) assert.ok(names.has(dir), dir);
});
