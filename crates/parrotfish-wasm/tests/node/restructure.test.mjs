// lfqRestructure through the JavaScript API, against TropFishR's outputs in
// reference/output/restructure/, at the tiers of the Rust parity tests (TECHNICAL.md,
// "Tolerance tiers"): rcounts and ASP CLOSE, peaks_mat and the signs of rcounts EXACT.
//
// Needs the Node.js build: `npm run build:node` (wasm-pack, --target nodejs) in
// crates/parrotfish-wasm, then `npm test`.

import { strict as assert } from "node:assert";
import { readFileSync, readdirSync, existsSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import { close, pf, readCases, readWide, reference, sameError } from "./reference.mjs";

const outputs = join(reference, "output/restructure");

// The cases of #16 (the three it names) must be among those run.
const REQUIRED = ["mock_ma3", "alba_ma7", "synLFQ5_ma11"];

/** The cases file: case, source, MA, addl_sqrt, covers. */
const readRestructureCases = () =>
  readCases("restructure").map((c) => ({
    name: c.case,
    ma: Number(c.MA),
    addlSqrt: c.addl_sqrt === "TRUE",
  }));

/** Compares a result with R's at the tiers; returns the number of bit-identical rcounts. */
function compare(rust, dir) {
  const rcounts = readWide(join(dir, "rcounts.csv"));
  const peaks = readWide(join(dir, "peaks_mat.csv"));
  const asp = Number(readFileSync(join(dir, "summary.csv"), "utf8").split("\n")[1].split(",")[0]);

  assert.deepEqual(rust.rcounts.shape, [rcounts.rows, rcounts.cols], "rcounts shape");
  assert.deepEqual(rust.peaksMat.shape, [peaks.rows, peaks.cols], "peaksMat shape");
  assert.ok(rust.rcounts.data instanceof Float64Array);
  assert.ok(rust.peaksMat.data instanceof Float64Array);

  let identical = 0;
  rcounts.data.forEach((r, i) => {
    const a = rust.rcounts.data[i];
    if (a === r) identical += 1;
    assert.equal(Math.sign(a) || 0, Math.sign(r) || 0, `rcounts[${i}] sign: ${a} vs R ${r}`);
    assert.ok(close(a, r), `rcounts[${i}]: ${a} vs R ${r}`);
  });
  peaks.data.forEach((r, i) => assert.equal(rust.peaksMat.data[i], r, `peaksMat[${i}]`));
  assert.ok(close(rust.asp, asp), `ASP: ${rust.asp} vs R ${asp}`);
  return { identical, values: rcounts.data.length, aspDiff: Math.abs(rust.asp - asp) };
}

const cases = readRestructureCases();

test("the cases of #16 are reference cases", () => {
  for (const name of REQUIRED) assert.ok(cases.some((c) => c.name === name), name);
});

for (const c of cases) {
  test(`lfqRestructure ${c.name}`, (t) => {
    const dir = join(outputs, c.name);
    const lfq = pf.LfqData.fromCsv(readFileSync(join(dir, "input.csv"), "utf8"));
    const options = { ma: c.ma, addlSqrt: c.addlSqrt };
    const errorFile = join(dir, "error.txt");
    if (existsSync(errorFile)) {
      const rMessage = readFileSync(errorFile, "utf8").trim();
      assert.throws(
        () => pf.lfqRestructure(lfq, options),
        (e) => e instanceof Error && e.name === "ParrotfishError" && sameError(e, rMessage),
      );
      t.diagnostic(`both stop: ${rMessage}`);
      return;
    }
    const rust = pf.lfqRestructure(lfq, options);
    assert.equal(rust.ma, c.ma);
    assert.equal(rust.addlSqrt, c.addlSqrt);
    const { identical, values, aspDiff } = compare(rust, dir);
    t.diagnostic(`rcounts ${identical}/${values} identical, ASP |diff| ${aspDiff.toExponential(1)}`);

    // The same data through fromArrays gives the same result.
    const again = pf.lfqRestructure(pf.LfqData.fromArrays(lfq.toArrays()), options);
    assert.deepEqual(again, rust);
    lfq.free();
  });
}

test("every output folder is a case", () => {
  const names = new Set(cases.map((c) => c.name));
  for (const dir of readdirSync(outputs)) assert.ok(names.has(dir), dir);
});
