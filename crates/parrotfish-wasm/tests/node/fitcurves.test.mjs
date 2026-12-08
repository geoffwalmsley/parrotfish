// lfqFitCurves through the JavaScript API, against TropFishR's outputs in
// reference/output/fitcurves/, at the tiers of the Rust parity tests (TECHNICAL.md, "Tolerance
// tiers"): agemax, ncohort, the number of curve points, the cells hit, and the curves' times
// and cohorts EXACT; ESP, fASP, fESP, the lengths and relative ages CLOSE; R's stops as
// ParrotfishErrors.
//
// Needs the Node.js build: `npm run build:node` in crates/parrotfish-wasm, then `npm test`.

import { strict as assert } from "node:assert";
import { readFileSync, readdirSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import {
  CloseCount,
  identical,
  pf,
  rError,
  readCases,
  readRows,
  reference,
  rNumber,
  sameError,
} from "./reference.mjs";

const outputs = join(reference, "output/fitcurves");
const cases = readCases("fitcurves");
const total = { cases: 0, identical: 0, values: 0 };

/** The parameter sets R scored (`par.csv`); an empty `C` or `ts` is left out (0). */
function readPars(dir) {
  return readRows(join(dir, "par.csv")).map((row) => {
    const par = { Linf: rNumber(row.Linf), K: rNumber(row.K), tAnchor: rNumber(row.t_anchor) };
    if (row.C !== "") par.C = rNumber(row.C);
    if (row.ts !== "") par.ts = rNumber(row.ts);
    return par;
  });
}

/** The cells hit, as R writes them: `cell:count`, 1-based and column-major. */
function hitString({ data, shape: [rows, cols] }) {
  const cells = [];
  for (let j = 0; j < cols; j++) {
    for (let i = 0; i < rows; i++) {
      const h = data[i * cols + j];
      if (h !== 0) cells.push(`${1 + i + j * rows}:${h}`);
    }
  }
  return cells.join(" ");
}

for (const c of cases) {
  test(`lfqFitCurves ${c.case}`, (t) => {
    const dir = join(outputs, c.case);
    const lfq = pf.LfqData.fromCsv(readFileSync(join(dir, "input.csv"), "utf8"));
    const options = {
      ma: Number(c.MA),
      addlSqrt: c.addl_sqrt === "TRUE",
      agemax: c.agemax === "" ? null : rNumber(c.agemax),
      flaggingOut: c.flagging_out === "TRUE",
    };
    const pars = readPars(dir);

    const rMessage = rError(dir);
    if (rMessage !== undefined) {
      assert.equal(pars.length, 1, "a case where R stops has one parameter set");
      assert.throws(() => pf.lfqFitCurves(lfq, pars[0], options), (e) => sameError(e, rMessage));
      t.diagnostic(`both stop: ${rMessage}`);
      lfq.free();
      return;
    }

    const fits = pars.map((par) => pf.lfqFitCurves(lfq, par, options));
    const rows = readRows(join(dir, "scores.csv"));
    assert.equal(fits.length, rows.length, "parameter sets");
    const problems = [];
    const scores = new CloseCount();
    fits.forEach((fit, k) => {
      const r = rows[k];
      const set = `set ${k + 1}`;
      if (!identical(fit.agemax, rNumber(r.agemax))) problems.push(`${set}: agemax ${fit.agemax} vs R ${r.agemax}`);
      if (fit.ncohort !== Number(r.ncohort)) problems.push(`${set}: ncohort ${fit.ncohort} vs R ${r.ncohort}`);
      if (fit.anchors.length !== fit.ncohort) problems.push(`${set}: ${fit.anchors.length} anchors`);
      if (fit.curves.t.length !== Number(r.n_points)) problems.push(`${set}: ${fit.curves.t.length} points vs R ${r.n_points}`);
      if (hitString(fit.hit) !== r.hit) problems.push(`${set}: hit ${hitString(fit.hit)} vs R ${r.hit}`);
      for (const [what, a, rv] of [
        ["ESP", fit.ESP, r.ESP],
        ["fASP", fit.fASP, r.fASP],
        ["fESP", fit.fESP, r.fESP],
      ]) {
        const p = scores.check(`${set}: ${what}`, a, rNumber(rv));
        if (p) problems.push(p);
      }
      if (!identical(fit.RnMax, fit.fESP)) problems.push(`${set}: RnMax is not fESP`);
    });

    // The curve points, for a case with one parameter set
    const curves = new CloseCount();
    if (fits.length === 1) {
      const lt = fits[0].curves;
      const points = readRows(join(dir, "Lt.csv"));
      assert.equal(lt.t.length, points.length, "curve points");
      points.forEach((p, k) => {
        if (lt.t[k] !== rNumber(p.t) || lt.cohort[k] + 1 !== Number(p.ct)) {
          problems.push(`Lt[${k}]: t ${lt.t[k]} cohort ${lt.cohort[k]} vs R ${p.t} ct ${p.ct}`);
        }
        for (const p2 of [
          curves.check(`Lt[${k}]`, lt.Lt[k], rNumber(p.Lt)),
          curves.check(`rel.age[${k}]`, lt.relAge[k], rNumber(p.rel_age)),
        ]) {
          if (p2) problems.push(p2);
        }
      });
    }
    assert.deepEqual(problems.slice(0, 10), []);
    total.cases += 1;
    total.identical += scores.identical + curves.identical;
    total.values += scores.values + curves.values;
    const points = fits.length === 1 ? `, Lt and rel.age ${curves}` : "";
    t.diagnostic(`${fits.length} set(s): cells hit identical, ESP/fASP/fESP ${scores}${points}`);
    lfq.free();
  });
}

test("lfqFitCurves summary", (t) => {
  t.diagnostic(
    `lfqFitCurves through JavaScript: ${total.cases} cases score as R; ` +
      `${total.identical}/${total.values} scores, lengths and relative ages bit-identical`,
  );
});

test("every fitcurves output folder is a case", () => {
  const names = new Set(cases.map((c) => c.case));
  for (const dir of readdirSync(outputs)) assert.ok(names.has(dir), dir);
});
