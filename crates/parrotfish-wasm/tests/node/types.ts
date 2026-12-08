// A compile-time test of the TypeScript types (`npm run typecheck`): each use of the API below
// must type-check, and each line after `@ts-expect-error` must not. Never run.

import {
  LfqData,
  lfqRestructure,
  version,
  type LfqArrays,
  type LfqArraysInput,
  type Matrix,
  type ParrotfishError,
  type ParrotfishErrorKind,
  type RestructureOptions,
  type Restructured,
} from "../../pkg-node/parrotfish_wasm.js";

const v: string = version();

const lfq: LfqData = LfqData.fromCsv("length,2024-01-15\n10.5,1\n");
const mids: Float64Array = lfq.midLengths;
const dates: string[] = lfq.dates;
const counts: Matrix = lfq.catch;
const n: number = lfq.nLengths + lfq.nSamples;
const years: Float64Array = lfq.yearDecimals();
const arrays: LfqArrays = lfq.toArrays();

// What toArrays returns, plain arrays, and missing counts are all input.
LfqData.fromArrays(arrays);
const input: LfqArraysInput = {
  midLengths: [10.5, 11.5],
  dates: ["2024-01-15"],
  catch: { data: [1, null], shape: [2, 1] },
};
LfqData.fromArrays(input);
LfqData.fromArrays({ ...input, catch: { data: new Float64Array([1, NaN]), shape: [2, 1] } });

const options: RestructureOptions = { ma: 3, addlSqrt: true };
const r: Restructured = lfqRestructure(lfq, options);
lfqRestructure(lfq);
lfqRestructure(lfq, {});
lfqRestructure(lfq, { ma: 7 });
const scores: Float64Array = r.rcounts.data;
const [rows, cols]: [number, number] = r.peaksMat.shape;
const asp: number = r.asp + r.ma;
const sqrt: boolean = r.addlSqrt;

function kindOf(e: unknown): ParrotfishErrorKind | undefined {
  if (e instanceof Error && e.name === "ParrotfishError") {
    return (e as ParrotfishError).kind;
  }
  return undefined;
}
const kinds: ParrotfishErrorKind[] = ["InvalidArgument", "Csv", "InvalidMovingAverage"];

lfq.free();

// @ts-expect-error: LfqData is made by fromCsv or fromArrays
new LfqData();
// @ts-expect-error: the CSV text is a string
LfqData.fromCsv(42);
// @ts-expect-error: R's name, not the option's
lfqRestructure(lfq, { MA: 3 });
// @ts-expect-error: ma is a number
lfqRestructure(lfq, { ma: "3" });
// @ts-expect-error: addlSqrt is a boolean
lfqRestructure(lfq, { addlSqrt: 1 });
// @ts-expect-error: lfqRestructure takes LfqData, not arrays
lfqRestructure(arrays);
// @ts-expect-error: catch is a matrix with its shape
LfqData.fromArrays({ ...input, catch: [1, 2] });
// @ts-expect-error: dates are strings
LfqData.fromArrays({ ...input, dates: [new Date()] });
// @ts-expect-error: the result is read-only
lfq.nLengths = 3;
// @ts-expect-error: not a kind
const notAKind: ParrotfishErrorKind = "Unknown";

export { v, mids, dates, counts, n, years, scores, rows, cols, asp, sqrt, kindOf, kinds, notAKind };
