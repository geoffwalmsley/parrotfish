// lfqRaise through the JavaScript API, against TropFishR's outputs in
// reference/output/lfqraise/, at the tiers of the Rust parity tests (TECHNICAL.md, "Tolerance
// tiers"; crates/parrotfish-core/tests/parity/lfqraise.rs):
// - CLOSE: the raised catch and the raising table's landings, sample weights and factors,
//   bit-identical on x86_64 Linux and aarch64 macOS;
// - EXACT: whether the raised catch is a vector or a matrix, and its shape; the raising table's
//   first column's name, its groups and `estimated`; R's stops as their kinds, with R's names,
//   numbers, years and samples.
//
// Named landings and sample weights (R's `c("2016" = 240000)`) go in as objects, a data frame
// catch as `{ columns }`; where the data makes an `LfqData`, the case runs through it too.
//
// Needs the Node.js build: `npm run build:node` in crates/parrotfish-wasm, then `npm test`.

import { strict as assert } from "node:assert";
import { existsSync } from "node:fs";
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
  readColumn,
  readDates,
  readNameValues,
  readPerGroup,
  reference,
  sameError,
} from "./reference.mjs";

const outputs = join(reference, "output", "lfqraise");

/** R's arguments, and the API's options. */
const OPTIONS = { by: "by", LW_unit: "LWUnit" };

/** R's data, landings and other arguments as the API takes them. */
function inputs(dir) {
  const data = { midLengths: Float64Array.from(readColumn(join(dir, "midlengths.csv"))), catch: readCatch(join(dir, "catch.csv")).arg };
  const dates = readDates(dir);
  if (dates !== undefined) data.dates = dates;
  const options = {};
  const weight = join(dir, "sampleweight.csv");
  if (existsSync(weight)) options.sampleWeight = readPerGroup(weight);
  for (const [name, value] of readNameValues(join(dir, "lw.csv"))) {
    assert.ok(name === "a" || name === "b", `lw.csv: unknown parameter ${name}`);
    options[name] = rNumber(value);
  }
  for (const [name, value] of readNameValues(join(dir, "options.csv"))) {
    assert.ok(name in OPTIONS, `options.csv: unknown argument ${name}`);
    options[OPTIONS[name]] = value;
  }
  return { data, landings: readPerGroup(join(dir, "landings.csv")), options };
}

/** The data as an `LfqData`, where it is one: a catch matrix with a date per sample. */
function asLfqData(data) {
  if (!("shape" in data.catch) || data.dates === undefined) return undefined;
  try {
    return pf.LfqData.fromArrays(data);
  } catch {
    return undefined;
  }
}

{
  const cases = readCases("lfqraise");
  test("lfqraise: 38 cases", () => assert.equal(cases.length, 38));
  const counts = new CloseCount();
  let throughLfqData = 0;
  for (const c of cases) {
    test(`lfqraise ${c.case}`, (t) => {
      const dir = join(outputs, c.case);
      const { data, landings, options } = inputs(dir);
      const lfq = asLfqData(data);
      try {
        if (lfq !== undefined) throughLfqData += 1;
        const rMessage = rError(dir);
        if (rMessage !== undefined) {
          for (const d of [data, lfq]) {
            if (d === undefined) continue;
            assert.throws(
              () => pf.lfqRaise(d, landings, options),
              (e) => {
                assert.ok(sameError(e, rMessage), `R: ${rMessage}; parrotfish: ${e.kind}: ${e.message}`);
                return true;
              },
            );
          }
          t.diagnostic(`both stop: ${rMessage}`);
          return;
        }
        const raised = pf.lfqRaise(data, landings, options);
        // EXACT: a vector stays a vector, a matrix or data frame becomes a matrix
        const r = readCatch(join(dir, "raised.csv"));
        const problems = [];
        let values;
        if (r.kind === "vector") {
          assert.ok(raised.catch instanceof Float64Array, "raised: R has a vector");
          values = raised.catch;
        } else {
          assert.equal(r.kind, "matrix");
          assert.ok(raised.catch.data instanceof Float64Array, "raised: R has a matrix");
          assert.deepEqual(raised.catch.shape, [r.rows.length, r.rows[0].length]);
          values = raised.catch.data;
        }
        const rValues = r.rows.flat();
        assert.equal(values.length, rValues.length);
        rValues.forEach((rv, i) => {
          const problem = counts.check(`catch[${i + 1}]`, values[i], rv);
          if (problem) problems.push(problem);
        });
        problems.push(...compareRaising(raised.raising, join(dir, "raising.csv"), counts));
        assert.deepEqual(problems.slice(0, 10), []);
        if (lfq !== undefined) assert.deepEqual(pf.lfqRaise(lfq, landings, options), raised);
      } finally {
        lfq?.free();
      }
    });
  }
  test("lfqraise: values compared", (t) => {
    assert.equal(throughLfqData, 30);
    t.diagnostic(`${counts}; ${throughLfqData} cases through an LfqData too`);
  });
}
