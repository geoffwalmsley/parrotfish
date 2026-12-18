// vpaBoot (TropFishR's VPA with boot) through the JavaScript API, against TropFishR's outputs in
// reference/output/vpa_boot/, at the tiers of the Rust parity tests (TECHNICAL.md, "Tolerance
// tiers"; crates/parrotfish-core/tests/parity/vpa_boot.rs):
// - EXACT: each resample's skip reason, whether it got a plus group, and the number of its
//   length classes (FMvecVPA); R's warnings, word for word and in order; maxDen of N and B (a
//   point of ks::kde's grid), bit for bit; R's stops, as their kinds;
// - CLOSE: each resample's N and B, its mid-lengths and fishing mortality at length; the
//   medians and confidence intervals.
//
// As in Rust, maxDen (which moves with the last bits of the values) is compared with
// bootUniSummary of R's values where this platform's resamples are not R's to the bit.
//
// Needs the Node.js build: `npm run build:node` in crates/parrotfish-wasm, then `npm test`.

import { strict as assert } from "node:assert";
import { existsSync, readFileSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import {
  CloseCount,
  pf,
  rError,
  rNumber,
  readCases,
  readNameValues,
  readPerGroup,
  readRows,
  reference,
  sameBits,
  sameError,
} from "./reference.mjs";

const outputs = join(reference, "output", "vpa_boot");

/** The boot object (`boot.csv`) and vpaBoot's options (`options.csv`, and with landings
 * `landings.csv`, `sampleweight.csv` and `raise.csv`). */
function inputs(dir) {
  const rows = readRows(join(dir, "boot.csv"));
  const column = (name) => Float64Array.from(rows.map((row) => rNumber(row[name])));
  const bootRaw = { Linf: column("Linf"), K: column("K"), FM: column("FM") };
  const options = {};
  for (const [name, value] of readNameValues(join(dir, "options.csv"))) {
    if (value === "" && name !== "catch_unit") continue;
    switch (name) {
      case "natMort":
        // R's natMort names a column of bootRaw
        bootRaw[value] = column("M");
        options.natMort = value;
        break;
      case "a":
      case "b":
      case "CI":
        options[name] = rNumber(value);
        break;
      case "catch_unit":
        options.catchUnit = value === "" ? null : value;
        break;
      case "catch_corFac":
        options.catchCorFac = value.split(" ").map(rNumber);
        break;
      case "LW_unit":
        options.LWUnit = value;
        break;
      case "analysis_type":
        options.analysisType = value;
        break;
      case "algorithm":
        options.algorithm = value;
        break;
      case "yearSel":
        options.yearSel = rNumber(value);
        break;
      case "yearCombine":
        options.yearCombine = value === "TRUE";
        break;
      case "binSize":
        options.binSize = rNumber(value);
        break;
      default:
        assert.fail(`options.csv: ${name}`);
    }
  }
  if (existsSync(join(dir, "landings.csv"))) {
    options.landings = readPerGroup(join(dir, "landings.csv"));
    const weight = join(dir, "sampleweight.csv");
    if (existsSync(weight)) options.sampleWeight = readPerGroup(weight);
    for (const [name, value] of readNameValues(join(dir, "raise.csv"))) {
      assert.equal(name, "raiseBy", `raise.csv: ${name}`);
      options.raiseBy = value;
    }
  }
  return { boot: { bootRaw, seed: rows.map((row) => Number(row.seed)) }, options };
}

const readLfq = (dir) => pf.LfqData.fromCsv(readFileSync(join(dir, "input.csv"), "utf8"));
const lines = (path) => (existsSync(path) ? readFileSync(path, "utf8").split("\n").filter((l) => l !== "") : []);
const tally = new CloseCount();

for (const c of readCases("vpa_boot")) {
  test(`vpaBoot ${c.case}`, () => {
    const dir = join(outputs, c.case);
    const lfq = readLfq(dir);
    const { boot, options } = inputs(dir);
    const rMessage = rError(dir);
    try {
      if (rMessage !== undefined) {
        assert.throws(
          () => pf.vpaBoot(lfq, boot, options),
          (e) => sameError(e, rMessage) || assert.fail(`${e.kind}: ${e.message} / R: ${rMessage}`),
        );
        return;
      }
      const v = pf.vpaBoot(lfq, boot, options);
      const problems = [];
      const note = (p) => p && problems.push(p);

      // EXACT: the warnings, in order
      assert.deepEqual(v.warnings, lines(join(dir, "warnings.txt")));

      // resamples.csv: x,N,B,plus_group,skip
      const rows = readRows(join(dir, "resamples.csv"));
      assert.equal(v.N.length, rows.length);
      const rColumns = { N: [], B: [] };
      const bits = { N: true, B: true };
      rows.forEach((row, i) => {
        assert.equal(v.skip[i] ?? "NA", row.skip, `resample ${i + 1}: skip`);
        const pg = v.plusGroup[i] === null ? "NA" : v.plusGroup[i] ? "TRUE" : "FALSE";
        assert.equal(pg, row.plus_group, `resample ${i + 1}: plus group`);
        for (const name of ["N", "B"]) {
          const r = rNumber(row[name]);
          note(tally.check(`resample ${i + 1} ${name}`, v[name][i], r));
          rColumns[name].push(r);
          bits[name] &&= sameBits(v[name][i], r);
        }
      });

      // fmvec.csv: x,i,midLength,FM
      const classes = v.FMvecVPA.flatMap((f, x) =>
        f === null ? [] : Array.from(f.midLengths, (l, i) => [x + 1, l, f.FM[i]]),
      );
      const fmvec = readRows(join(dir, "fmvec.csv"));
      assert.equal(classes.length, fmvec.length, "length classes in FMvecVPA");
      classes.forEach(([x, l, fm], j) => {
        const r = fmvec[j];
        assert.equal(String(x), r.x, `FMvecVPA: a class of resample ${x}`);
        note(tally.check(`FMvecVPA ${x} midLengths[${r.i}]`, l, rNumber(r.midLength)));
        note(tally.check(`FMvecVPA ${x} FM[${r.i}]`, fm, rNumber(r.FM)));
      });

      // summary.csv: what,name,value
      let compared = 0;
      for (const { what, name, value } of readRows(join(dir, "summary.csv"))) {
        const r = rNumber(value);
        compared += 1;
        if (what === "maxDen") {
          // a point of ks::kde's grid, EXACT; of R's values where ours differ in the last bits
          const m = bits[name] ? v.maxDen[name] : pf.bootUniSummary(rColumns[name], { CI: options.CI ?? 95 }).maxDen;
          assert.ok(sameBits(m, r), `maxDen ${name}: ${m} vs R ${r}`);
        } else if (what === "median") note(tally.check(`median ${name}`, v.median[name], r));
        else note(tally.check(`${what} ${name}`, v.CI[name][what === "CI_lo" ? 0 : 1], r));
      }
      assert.equal(compared, 8, "summary values of N and B");
      assert.deepEqual(problems, []);
    } finally {
      lfq.free();
    }
  });
}

test("vpaBoot takes natMort and FM as values", () => {
  const dir = join(outputs, "vpaboot_alba");
  const lfq = readLfq(dir);
  const { boot, options } = inputs(dir);
  const expected = pf.vpaBoot(lfq, boot, options);
  const { Linf, K, FM } = boot.bootRaw;
  const values = pf.vpaBoot(
    lfq,
    { seed: boot.seed, bootRaw: { Linf, K } },
    { ...options, natMort: boot.bootRaw[options.natMort], FM },
  );
  assert.deepEqual(values.N, expected.N);
  assert.deepEqual(values.B, expected.B);
  lfq.free();
});

test("vpaBoot throws as R stops, and for mortalities of another length", () => {
  const dir = join(outputs, "vpaboot_alba");
  const lfq = readLfq(dir);
  const { boot, options } = inputs(dir);
  assert.throws(() => pf.vpaBoot(lfq, boot, { ...options, natMort: null }), /natMort/);
  const { FM: _, ...withoutFm } = boot.bootRaw;
  assert.throws(() => pf.vpaBoot(lfq, { ...boot, bootRaw: withoutFm }, options), /requires the column\(s\) FM/);
  assert.throws(
    () => pf.vpaBoot(lfq, boot, { ...options, natMort: [0.5, 0.5] }),
    (e) => e.kind === "NatMortLength",
  );
  assert.throws(
    () => pf.vpaBoot(lfq, boot, { ...options, FM: [0.5] }),
    (e) => e.kind === "BootFmLength",
  );
  lfq.free();
});

test("vpaBoot: the values bit-identical to R", (t) => {
  t.diagnostic(`VPA(boot = ): ${tally}`);
});
