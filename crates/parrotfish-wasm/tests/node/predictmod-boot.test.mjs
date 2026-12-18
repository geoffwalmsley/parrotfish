// predictModBoot (TropFishR's predict_mod with boot) through the JavaScript API, against
// TropFishR's outputs in reference/output/predictmod_boot/, at the tiers of the Rust parity
// tests (TECHNICAL.md, "Tolerance tiers"; crates/parrotfish-core/tests/parity/predict_mod_boot.rs):
// - EXACT: each resample's skip reason; the names of the added columns; R's warnings, word for
//   word and in order; which resamples have a yield and biomass curve (misc$totY, misc$meanB);
//   maxDen of each added column (a point of ks::kde's grid), bit for bit; R's stops (the core's
//   message is R's, but for a missing Linf: R's if (NA));
// - CLOSE: each resample's FMcurr and added columns (SPR, F01, ..., FF04); the medians and
//   confidence intervals; misc$FM_change and the curves.
//
// As in Rust, maxDen (which moves with the last bits of the values) is compared with
// bootUniSummary of R's values where this platform's resamples are not R's to the bit.
//
// Needs the Node.js build: `npm run build:node` in crates/parrotfish-wasm, then `npm test`.

import { strict as assert } from "node:assert";
import { existsSync, readFileSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import { CloseCount, pf, rError, rNumber, readCases, readNameValues, readRows, reference, sameBits } from "./reference.mjs";

const outputs = join(reference, "output", "predictmod_boot");

/** The boot object (`boot.csv`, `fmvec.csv`) and predictModBoot's options (`param.csv`,
 * `options.csv`). */
function inputs(dir) {
  const rows = readRows(join(dir, "boot.csv"));
  const column = (name) => Float64Array.from(rows.map((row) => rNumber(row[name])));
  const bootRaw = { Linf: column("Linf"), K: column("K"), FM: column("FM"), L50: column("L50"), L75: column("L75") };
  const boot = { bootRaw, seed: rows.map((row) => Number(row.seed)) };
  const options = {};
  for (const [name, value] of readNameValues(join(dir, "param.csv"))) options[name] = rNumber(value);
  for (const [name, value] of readNameValues(join(dir, "options.csv"))) {
    switch (name) {
      case "natMort":
        // R's natMort names a column of bootRaw
        bootRaw[value] = column("M");
        options.natMort = value;
        break;
      case "type":
        options.type = value;
        break;
      case "FM_change": {
        const fm = value.split(" ").filter((v) => v !== "").map(rNumber);
        // R's default NA is left out here
        if (!(fm.length === 1 && Number.isNaN(fm[0]))) options.FMChange = fm;
        break;
      }
      case "bootSel":
        options.bootSel = value;
        if (value === "VPA") {
          const fmVec = rows.map(() => null);
          for (const { x, midLength, FM } of readRows(join(dir, "fmvec.csv"))) {
            const f = (fmVec[Number(x) - 1] ??= { midLengths: [], FM: [] });
            f.midLengths.push(rNumber(midLength));
            f.FM.push(rNumber(FM));
          }
          boot.FMvecVPA = fmVec;
        }
        break;
      case "LW_unit":
        options.LWUnit = value;
        break;
      case "age_unit":
        options.ageUnit = value;
        break;
      case "stock_size_1":
        if (value !== "") options.stockSize1 = rNumber(value);
        break;
      case "binSize":
        if (value !== "") options.binSize = rNumber(value);
        break;
      case "CI":
        options.CI = rNumber(value);
        break;
      default:
        assert.fail(`options.csv: ${name}`);
    }
  }
  return { boot, options };
}

/** Whether predictModBoot threw as R stopped. */
const sameBootError = (e, rMessage) =>
  e instanceof Error &&
  e.name === "ParrotfishError" &&
  (e.kind === "PredictModBootMissingLinf" ? rMessage === "missing value where TRUE/FALSE needed" : e.message === rMessage);

const readLfq = (dir) => pf.LfqData.fromCsv(readFileSync(join(dir, "input.csv"), "utf8"));
const lines = (path) => (existsSync(path) ? readFileSync(path, "utf8").split("\n").filter((l) => l !== "") : []);
const tally = new CloseCount();

for (const c of readCases("predictmod_boot")) {
  test(`predictModBoot ${c.case}`, () => {
    const dir = join(outputs, c.case);
    const lfq = readLfq(dir);
    const { boot, options } = inputs(dir);
    const rMessage = rError(dir);
    try {
      if (rMessage !== undefined) {
        assert.throws(
          () => pf.predictModBoot(lfq, boot, options),
          (e) => sameBootError(e, rMessage) || assert.fail(`${e.kind}: ${e.message} / R: ${rMessage}`),
        );
        return;
      }
      const p = pf.predictModBoot(lfq, boot, options);
      const problems = [];
      const note = (x) => x && problems.push(x);

      // EXACT: the warnings, in order
      assert.deepEqual(p.warnings, lines(join(dir, "warnings.txt")));

      // resamples.csv: x,skip,FMcurr,<added columns>
      const names = readFileSync(join(dir, "resamples.csv"), "utf8").split("\n")[0].split(",").slice(3);
      assert.deepEqual(p.columns, names);
      for (const name of ["SPR", "F01", "Fmax", "F05", "F04", "FF01", "FFmax", "FF05", "FF04"]) {
        assert.equal(name in p, names.includes(name), `${name} in the result`);
      }
      const rows = readRows(join(dir, "resamples.csv"));
      assert.equal(p.FMcurr.length, rows.length);
      const rColumns = Object.fromEntries(names.map((n) => [n, []]));
      const bits = Object.fromEntries(names.map((n) => [n, true]));
      rows.forEach((row, x) => {
        assert.equal(p.skip[x] ?? "NA", row.skip, `resample ${x + 1}: skip`);
        note(tally.check(`resample ${x + 1} FMcurr`, p.FMcurr[x], rNumber(row.FMcurr)));
        for (const name of names) {
          const r = rNumber(row[name]);
          note(tally.check(`resample ${x + 1} ${name}`, p[name][x], r));
          rColumns[name].push(r);
          bits[name] &&= sameBits(p[name][x], r);
        }
      });

      // summary.csv: what,name,value
      let compared = 0;
      for (const { what, name, value } of readRows(join(dir, "summary.csv"))) {
        const r = rNumber(value);
        compared += 1;
        if (what === "maxDen") {
          // a point of ks::kde's grid, EXACT; of R's values where ours differ in the last bits
          const m = bits[name] ? p.maxDen[name] : pf.bootUniSummary(rColumns[name], { CI: options.CI ?? 95 }).maxDen;
          assert.ok(sameBits(m, r), `maxDen ${name}: ${m} vs R ${r}`);
        } else if (what === "median") note(tally.check(`median ${name}`, p.median[name], r));
        else note(tally.check(`${what} ${name}`, p.CI[name][what === "CI_lo" ? 0 : 1], r));
      }
      assert.equal(compared, 4 * names.length, "summary values of the added columns");

      // fm_change.csv: misc$FM_change, when not NULL
      const fmPath = join(dir, "fm_change.csv");
      assert.equal(p.FM_change !== null, existsSync(fmPath), "misc$FM_change");
      if (p.FM_change !== null) {
        const rGrid = readRows(fmPath).map((row) => rNumber(row.value));
        assert.equal(p.FM_change.length, rGrid.length, "FM_change");
        rGrid.forEach((r, i) => note(tally.check(`FM_change[${i + 1}]`, p.FM_change[i], r)));
      }

      // curves.csv: what,pos,i,value; pos is the resample (no element of R's list is dropped)
      const curves = readRows(join(dir, "curves.csv"));
      for (const what of ["totY", "meanB"]) {
        let rCurves = [];
        for (const row of curves) {
          if (row.what !== what) continue;
          if (row.pos === "length") {
            assert.equal(Number(row.i), p[what].length, `misc$${what} elements`);
            rCurves = Array.from({ length: Number(row.i) }, () => []);
          } else rCurves[Number(row.pos) - 1].push(rNumber(row.value));
        }
        rCurves.forEach((rCurve, x) => {
          const curve = p[what][x] ?? [];
          assert.equal(curve.length, rCurve.length, `${what}[[${x + 1}]]`);
          rCurve.forEach((r, i) => note(tally.check(`${what}[[${x + 1}]][${i + 1}]`, curve[i], r)));
        });
      }
      assert.equal(p.predType, options.type);
      assert.deepEqual(problems, []);
    } finally {
      lfq.free();
    }
  });
}

test("predictModBoot takes natMort as values", () => {
  const dir = join(outputs, "pmboot_tb");
  const lfq = readLfq(dir);
  const { boot, options } = inputs(dir);
  const expected = pf.predictModBoot(lfq, boot, options);
  const values = pf.predictModBoot(lfq, boot, { ...options, natMort: boot.bootRaw[options.natMort] });
  assert.deepEqual(values.F01, expected.F01);
  assert.deepEqual(values.skip, expected.skip);
  lfq.free();
});

test("predictModBoot throws as R stops, and for columns of another length", () => {
  const dir = join(outputs, "pmboot_tb");
  const lfq = readLfq(dir);
  const { boot, options } = inputs(dir);
  assert.throws(() => pf.predictModBoot(lfq, boot, { ...options, natMort: null }), /natMort/);
  assert.throws(() => pf.predictModBoot(lfq, boot, { ...options, type: "YPR" }), /type has to be either/);
  const { L50: _, ...withoutL50 } = boot.bootRaw;
  assert.throws(
    () => pf.predictModBoot(lfq, { ...boot, bootRaw: withoutL50 }, options),
    /requires selectivity .* \(L50, L75, FM\)/,
  );
  assert.throws(() => pf.predictModBoot(lfq, boot, { ...options, bootSel: "V" }), /run VPA with boot first/);
  assert.throws(
    () => pf.predictModBoot(lfq, boot, { ...options, natMort: [0.5, 0.5] }),
    (e) => e.kind === "PredictModBootColumnLength",
  );
  lfq.free();
});

test("predictModBoot: the values bit-identical to R", (t) => {
  t.diagnostic(`predict_mod(boot = ): ${tally}`);
});
