// The JavaScript API of selectOgive: the conversions, the defaults (undefined and null), the
// results and the kind of every error. R parity is in selectivity.test.mjs.

import { strict as assert } from "node:assert";
import { test } from "node:test";

import { pf } from "./reference.mjs";

/** Asserts that `f` throws a ParrotfishError of `kind` whose message matches `message`. */
function throwsKind(f, kind, message) {
  assert.throws(f, (e) => {
    assert.equal(e.name, "ParrotfishError");
    assert.equal(e.kind, kind, e.message);
    if (message) assert.match(e.message, message);
    return true;
  });
}

const TRAWL = { selecType: "trawl_ogive", L50: 30, L75: 35 };
const close = (a, b) => a.length === b.length && a.every((v, i) => Math.abs(v - b[i]) < 1e-12);

test("selectOgive: the trawl ogive, Lc and the lengths", () => {
  const sel = pf.selectOgive(TRAWL, [25, 30, 35]);
  assert.ok(sel instanceof Float64Array);
  assert.ok(close(Array.from(sel), [0.25, 0.5, 0.75]));
  assert.ok(close(Array.from(pf.selectOgive(TRAWL, [40, (35 * 40) / 30], 40)), [0.5, 0.75]));
  // undefined, null and NaN are R's default NA
  for (const Lc of [undefined, null, NaN]) assert.deepEqual(pf.selectOgive(TRAWL, [30], Lc), new Float64Array([0.5]));
  assert.deepEqual(pf.selectOgive(TRAWL, new Float64Array()), new Float64Array());
  // null and undefined lengths are missing (NaN)
  assert.ok(Number.isNaN(pf.selectOgive(TRAWL, [null])[0]));
});

test("selectOgive: the knife edge and the gillnet curves", () => {
  const knife = { selecType: "knife_edge", L50: 30 };
  assert.deepEqual(Array.from(pf.selectOgive(knife, [29, 30, 31, NaN])), [0, 1, 1, 0]);
  assert.deepEqual(Array.from(pf.selectOgive({ selecType: "knife_edge", Lc: 20 }, [19, 20])), [0, 1]);
  assert.deepEqual(Array.from(pf.selectOgive(knife, [29, 30, 31], 31)), [0, 0, 1]);
  const gill = { selecType: "lognormal", meshSizes: [60, 80], select_p1: 2.7977, select_p2: 0.1175, tc: 5 };
  const sel = pf.selectOgive(gill, [10, 20, 30]);
  assert.equal(sel.length, 3);
  assert.deepEqual(pf.selectOgive(gill, [10, 20, 30], 40), sel);
  const normal = { selecType: "normal_fixed", meshSizes: 60, select_p1: 0.2, select_p2: 1.5 };
  assert.deepEqual(Array.from(pf.selectOgive(normal, [12])), [1]);
});

test("selectOgive: R's stops and invalid arguments", () => {
  throwsKind(() => pf.selectOgive({ selecType: "foo" }, [1]), "UnknownSelectionCurve", /^foo not recognised, possible curve types are/);
  throwsKind(() => pf.selectOgive({ selecType: "trawl_ogive", L50: 30, L75: null }, [1]), "MissingSelectivityParameter", /trawl_ogive selection curve needs L75/);
  throwsKind(() => pf.selectOgive({ selecType: "knife_edge" }, [1]), "MissingSelectivityParameter");
  throwsKind(() => pf.selectOgive({ L50: 30 }, [1]), "InvalidArgument", /selecType is missing/);
  throwsKind(() => pf.selectOgive({ selec_type: "knife_edge" }, [1]), "InvalidArgument", /has no option 'selec_type'/);
  throwsKind(() => pf.selectOgive({ selecType: 1 }, [1]), "InvalidArgument", /selecType must be a string/);
  throwsKind(() => pf.selectOgive({ selecType: "knife_edge", L50: "30" }, [1]), "InvalidArgument", /L50 must be a number/);
  throwsKind(() => pf.selectOgive(["knife_edge"], [1]), "InvalidArgument", /sList must be an object/);
  throwsKind(() => pf.selectOgive(TRAWL, ["30"]), "InvalidArgument", /Lt\[0\] must be a number/);
});
