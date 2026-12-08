// lfqRestructure through the JavaScript API, against TropFishR's outputs in
// reference/output/restructure/, at the tiers of the Rust parity tests (TECHNICAL.md,
// "Tolerance tiers"): rcounts and ASP CLOSE, peaks_mat and the signs of rcounts EXACT.
//
// Needs the Node.js build: `npm run build:node` (wasm-pack, --target nodejs) in
// crates/parrotfish-wasm, then `npm test`.

import { strict as assert } from "node:assert";
import { readFileSync, readdirSync, existsSync } from "node:fs";
import { createRequire } from "node:module";
import { dirname, join } from "node:path";
import { test } from "node:test";
import { fileURLToPath } from "node:url";

const here = dirname(fileURLToPath(import.meta.url));
const pf = createRequire(import.meta.url)(join(here, "../../pkg-node/parrotfish_wasm.js"));
const reference = join(here, "../../../../reference");
const outputs = join(reference, "output/restructure");

const CLOSE_REL = 1e-12;
const CLOSE_ABS = 1e-12;
const close = (a, r) => Math.abs(a - r) <= CLOSE_REL * Math.abs(r) + CLOSE_ABS;

// The cases of #16 (the three it names) must be among those run.
const REQUIRED = ["mock_ma3", "alba_ma7", "synLFQ5_ma11"];

/** The cases file: case, source, MA, addl_sqrt (the quoted `covers` column comes last). */
function readCases() {
  const lines = readFileSync(join(reference, "cases/restructure.csv"), "utf8").trim().split("\n");
  return lines.slice(1).map((line) => {
    const [name, , ma, addlSqrt] = line.split(",");
    return { name, ma: Number(ma), addlSqrt: addlSqrt === "TRUE" };
  });
}

/** A table R wrote in the wide layout, as { rows, cols, data (row-major) }. */
function readWide(path) {
  const lines = readFileSync(path, "utf8").trim().split("\n");
  const cols = lines[0].split(",").length - 1;
  const data = [];
  for (const line of lines.slice(1)) {
    for (const cell of line.split(",").slice(1)) {
      data.push(cell === "NA" ? NaN : Number(cell));
    }
  }
  return { rows: lines.length - 1, cols, data };
}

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

/** Whether a thrown error is the one R stopped with. */
function sameError(error, rMessage) {
  switch (error.kind) {
    case "InvalidMovingAverage":
      return rMessage.includes("MA must be an odd integer");
    case "EmptySample": {
      const [, index, date] = error.message.match(/^sample (\d+) \(date (\S+)\)/) ?? [];
      return rMessage.includes(`Sample ${index} (Date: ${date}) contains only zeros`);
    }
    default:
      return false;
  }
}

const cases = readCases();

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
