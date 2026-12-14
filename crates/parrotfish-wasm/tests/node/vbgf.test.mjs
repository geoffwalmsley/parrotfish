// vbgf and ageAtLength through the JavaScript API, against TropFishR's outputs in
// reference/output/vbgf/ and ageatlength/, at the tiers of the Rust parity tests (TECHNICAL.md,
// "Tolerance tiers"): the lengths and ages CLOSE (bit-identical: exp, sin and pow are glibc's
// on every platform, see "Maths library"); R's stops as their kinds.
//
// Needs the Node.js build: `npm run build:node` in crates/parrotfish-wasm, then `npm test`.

import { strict as assert } from "node:assert";
import { join } from "node:path";
import { test } from "node:test";

import { CloseCount, pf, rError, readCases, readColumn, readRows, reference, rNumber, sameError } from "./reference.mjs";

const outputs = join(reference, "output");
const NAMES = { Linf: "Linf", K: "K", t0: "t0", t_anchor: "tAnchor", C: "C", ts: "ts", D: "D" };

/** The param list R passed to VBGF (`param.csv`), keyed by the API's names. */
function readParam(dir) {
  const param = {};
  for (const { name, value } of readRows(join(dir, "param.csv"))) param[NAMES[name]] = rNumber(value);
  return param;
}

for (const [family, f, input, output] of [
  ["vbgf", pf.vbgf, "t.csv", "Lt.csv"],
  ["ageatlength", pf.ageAtLength, "L.csv", "t.csv"],
]) {
  const counts = new CloseCount();
  for (const c of readCases(family)) {
    test(`${family} ${c.case}`, (t) => {
      const dir = join(outputs, family, c.case);
      const param = readParam(dir);
      const values = readColumn(join(dir, input));
      const rMessage = rError(dir);
      if (rMessage !== undefined) {
        assert.throws(() => f(param, values), (e) => sameError(e, rMessage));
        t.diagnostic(`both stop: ${rMessage}`);
        return;
      }
      const out = f(param, Float64Array.from(values));
      assert.ok(out instanceof Float64Array);
      const r = readColumn(join(dir, output));
      assert.equal(out.length, r.length);
      const problems = [];
      out.forEach((v, i) => {
        const problem = counts.check(`[${i}] (${values[i]})`, v, r[i]);
        if (problem) problems.push(problem);
      });
      assert.deepEqual(problems.slice(0, 10), []);
      // A plain array, with null for NaN, gives the same values.
      const plain = f(param, values.map((v) => (Number.isNaN(v) ? null : v)));
      assert.deepEqual(Array.from(plain), Array.from(out));
    });
  }
  test(`${family}: values compared`, (t) => t.diagnostic(`${counts}`));
}
