// selectOgive through the JavaScript API, against TropFishR's outputs in
// reference/output/selectogive/, at the tiers of the Rust parity tests (TECHNICAL.md,
// "Tolerance tiers"; crates/parrotfish-core/tests/parity/selectivity.rs):
// - CLOSE: the selection of each length (bit-identical where the maths library is R's, see
//   "Maths library"; the knife edge's 0 and 1 are close only when identical: EXACT);
// - EXACT: which values are NaN; R's stops as their kinds. Where `s_list` lacks a parameter of
//   the curve, R returns an empty selection (all zeros for the knife edge) and parrotfish throws
//   (kind "MissingSelectivityParameter"; TECHNICAL.md, "Input validation").
//
// Needs the Node.js build: `npm run build:node` in crates/parrotfish-wasm, then `npm test`.

import { strict as assert } from "node:assert";
import { existsSync, readFileSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import { CloseCount, pf, rError, readCases, readColumn, reference } from "./reference.mjs";

const outputs = join(reference, "output", "selectogive");

/** R's `s_list` (as the API takes it, `tc` too), `Lt` and `Lc`. */
function inputs(dir) {
  const sList = {};
  const lines = readFileSync(join(dir, "s_list.csv"), "utf8").trimEnd().split("\n").slice(1);
  for (const line of lines) {
    const comma = line.indexOf(",");
    const [name, value] = [line.slice(0, comma), line.slice(comma + 1)];
    if (name === "selecType") sList[name] = value;
    else if (name === "meshSizes") sList[name] = value.split(" ").map((v) => readNumber(v));
    else sList[name] = readNumber(value);
  }
  const Lt = Float64Array.from(readColumn(join(dir, "Lt.csv")));
  const lcFile = join(dir, "Lc.csv");
  const Lc = existsSync(lcFile) ? readColumn(lcFile)[0] : undefined;
  return { sList, Lt, Lc };
}

/** A number as R writes it (`NA` and `NaN` are NaN). */
function readNumber(s) {
  if (s === "NA" || s === "NaN") return NaN;
  if (s === "Inf") return Infinity;
  if (s === "-Inf") return -Infinity;
  return Number(s);
}

{
  const counts = new CloseCount();
  for (const c of readCases("selectogive")) {
    test(`selectogive ${c.case}`, (t) => {
      const dir = join(outputs, c.case);
      const { sList, Lt, Lc } = inputs(dir);
      const run = () => pf.selectOgive(sList, Lt, Lc);
      const rMessage = rError(dir);
      if (rMessage !== undefined) {
        assert.throws(run, (e) => {
          assert.equal(e.name, "ParrotfishError");
          assert.equal(e.kind, "UnknownSelectionCurve");
          assert.ok(rMessage.includes(`${sList.selecType} not recognised, possible curve types are`));
          return true;
        });
        t.diagnostic(`both stop: ${rMessage}`);
        return;
      }
      const rSel = readColumn(join(dir, "sel.csv"));
      let sel;
      try {
        sel = run();
      } catch (e) {
        // R computes with NULL: an empty selection, or the knife edge's zeros
        assert.equal(e.kind, "MissingSelectivityParameter", e.message);
        assert.ok(
          rSel.length === 0 || (sList.selecType === "knife_edge" && rSel.every((v) => v === 0)),
          `parrotfish throws (${e.message}), R returns ${rSel.slice(0, 5)}`,
        );
        t.diagnostic(`parrotfish throws (${e.message}); R returns ${rSel.length ? "zeros" : "no values"}`);
        return;
      }
      assert.ok(sel instanceof Float64Array);
      assert.equal(sel.length, rSel.length);
      const problems = [];
      rSel.forEach((r, i) => {
        const problem = counts.check(`sel[${i}] of Lt ${Lt[i]}`, sel[i], r);
        if (problem) problems.push(problem);
      });
      assert.deepEqual(problems.slice(0, 10), []);
    });
  }
  test("selectogive: values compared", (t) => t.diagnostic(`${counts}`));
}
