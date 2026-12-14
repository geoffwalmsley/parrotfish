// The statistical acceptance of ELEFAN_SA (#10, option C; TECHNICAL.md, "ELEFAN_SA",
// "Acceptance") through the JavaScript API, on WebAssembly. Before #68 WebAssembly's maths
// library was not glibc's, and a run left R's path within tens of evaluations; since #68 the C
// library's functions are glibc's, ported to Rust, and the replays of R's runs (rule 1) hold:
// 20 of 20 for each data set within PATH (measured 2026-12-15). They are reported, not
// asserted. Rules 2 and 3, on the outcome, must hold, as in
// crates/parrotfish-core/tests/parity/elefansa.rs:
//
// 2. From R's 20 starting values with seeds 1 to 100 (five per start), the median Rn_max is at
//    least R's median less 0.01.
// 3. Those runs' Linf and K lie within R's range, widened by 10% of its width on each side, at
//    least as often as R's own algorithm from 100 other starts, less 10 points. That share was
//    measured by the Rust test on x86_64 Linux, where Rust is R's algorithm bit for bit
//    (CONTROL below), and is not recomputed here.
//
// 360 runs of 1000 steps per data set: about a minute in a release build (62 s, measured
// 2026-12-09), so it runs only with PARROTFISH_SA_STATISTICS=1, on a release build for Node.js:
//
//   wasm-pack build --release --target nodejs --out-dir pkg-node
//   PARROTFISH_SA_STATISTICS=1 node --test tests/node/elefan_sa_statistics.test.mjs

import { strict as assert } from "node:assert";
import { readFileSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import { pf, readCases, readRows, reference, rNumber } from "./reference.mjs";

const RUN = process.env.PARROTFISH_SA_STATISTICS === "1";
const SEEDS_PER_START = 5;
const PATH_REL = 1e-6;
const PATH_ABS = 1e-12;
// Rule 3's control: R's own algorithm from 100 other starts, within R's widened range
// (TECHNICAL.md, "ELEFAN_SA", "Acceptance"; x86_64 Linux).
const CONTROL = { sa_synlfq5_starts: 98, sa_alba_starts: 96, sa_synlfq4_starts: 77 };
const PAR = { Linf: "Linf", K: "K", t_anchor: "tAnchor", C: "C", ts: "ts" };

const median = (v) => {
  const s = [...v].sort((a, b) => a - b);
  const n = s.length;
  return n % 2 === 1 ? s[(n - 1) / 2] : (s[n / 2 - 1] + s[n / 2]) / 2;
};

for (const c of readCases("elefansa").filter((c) => c.starts !== "")) {
  test(`ELEFAN_SA's statistical acceptance on WebAssembly: ${c.case}`, { skip: !RUN }, (t) => {
    const dir = join(reference, "output/elefansa", c.case);
    const lfq = pf.LfqData.fromCsv(readFileSync(join(dir, "input.csv"), "utf8"));
    const o = Object.fromEntries(readRows(join(dir, "options.csv")).map((r) => [r.name, r.value]));
    const seasonalised = o.seasonalised === "TRUE";
    const options = {
      saTime: null,
      ma: Number(o.MA),
      maxit: Number(o.maxit),
      seasonalised,
    };
    for (const row of readRows(join(dir, "par.csv"))) {
      const par = {};
      for (const [r, js] of Object.entries(PAR)) if (row[r] !== "") par[js] = rNumber(row[r]);
      options[{ low_par: "lowPar", up_par: "upPar" }[row.which]] = par;
    }
    const fitted = Object.entries(PAR).slice(0, seasonalised ? 5 : 3);
    const runs = readRows(join(dir, "runs.csv"));
    const start = (run) =>
      Object.fromEntries(fitted.map(([r, js]) => [js, rNumber(run[`init_${r}`])]));

    // 1. the replays, with GenSA's seed: how many stay within PATH (not a rule here)
    let replayed = 0;
    for (const run of runs) {
      const fit = pf.elefanSa(lfq, { ...options, initPar: start(run) });
      const within = ["Linf", "K", "tAnchor", "Rn_max"].every((k) => {
        const r = rNumber(run[k === "tAnchor" ? "t_anchor" : k]);
        const a = k === "Rn_max" ? fit.RnMax : fit[k];
        return Math.abs(a - r) <= PATH_REL * Math.abs(r) + PATH_ABS;
      });
      if (within && fit.scoreTrace.length === Number(run.evaluations)) replayed += 1;
    }

    // 2. the median Rn_max, from R's starts with seeds 1 to 100
    const others = runs.flatMap((run, i) =>
      Array.from({ length: SEEDS_PER_START }, (_, j) =>
        pf.elefanSa(lfq, { ...options, initPar: start(run), seed: i * SEEDS_PER_START + j + 1 }),
      ),
    );
    const rMedian = median(runs.map((r) => rNumber(r.Rn_max)));
    const jsMedian = median(others.map((f) => f.RnMax));

    // 3. Linf and K within R's range, widened by 10%
    const range = (name) => {
      const v = runs.map((r) => rNumber(r[name]));
      const [lo, hi] = [Math.min(...v), Math.max(...v)];
      return [lo - 0.1 * (hi - lo), hi + 0.1 * (hi - lo)];
    };
    const [[l0, l1], [k0, k1]] = [range("Linf"), range("K")];
    const inside = others.filter((f) => f.Linf >= l0 && f.Linf <= l1 && f.K >= k0 && f.K <= k1);

    t.diagnostic(
      `1. replays within PATH: ${replayed}/${runs.length}; ` +
        `2. median Rn_max ${jsMedian.toFixed(4)} (${others.length} runs), R ${rMedian.toFixed(4)}, ` +
        `rule >= ${(rMedian - 0.01).toFixed(4)}; ` +
        `3. within R's widened range ${inside.length}/${others.length}, ` +
        `R's algorithm from other starts ${CONTROL[c.case]}/100`,
    );
    assert.ok(jsMedian >= rMedian - 0.01, `median Rn_max ${jsMedian}, R ${rMedian}`);
    assert.ok(
      inside.length / others.length >= CONTROL[c.case] / 100 - 0.1,
      `${inside.length}/${others.length} within the range, control ${CONTROL[c.case]}/100`,
    );
    lfq.free();
  });
}
