// Reading TropFishR's reference outputs (reference/output/) and comparing at the tiers of the
// Rust parity tests (TECHNICAL.md, "Tolerance tiers"; crates/parrotfish-core/tests/parity.rs).

import { strict as assert } from "node:assert";
import { readFileSync, existsSync } from "node:fs";
import { createRequire } from "node:module";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";

const here = dirname(fileURLToPath(import.meta.url));

/** The Node.js build of the package (`npm run build:node`). */
export const pkgNode = join(here, "../../pkg-node/parrotfish_wasm.js");
export const pf = createRequire(import.meta.url)(pkgNode);
export const reference = join(here, "../../../../reference");

const CLOSE_REL = 1e-12;
const CLOSE_ABS = 1e-12;

/** `CLOSE`: |rust - r| <= 1e-12 |r| + 1e-12. */
export const close = (a, r) => Math.abs(a - r) <= CLOSE_REL * Math.abs(r) + CLOSE_ABS;

/** Equal, NaN (R's NA and NaN) equal to NaN: what the parity summary counts as identical. */
export const identical = (a, r) => a === r || (Number.isNaN(a) && Number.isNaN(r));

/** Bit for bit, -0 apart from 0 (NaN equal to NaN): `EXACT` for `ELEFAN_GA`'s values. */
export const sameBits = (a, r) => Object.is(a, r);

/** A number as R writes it: `%.17g`, `NA`, `NaN`, `Inf`, `-Inf`. */
export function rNumber(s) {
  if (s === "NA" || s === "NaN") return NaN;
  if (s === "Inf") return Infinity;
  if (s === "-Inf") return -Infinity;
  const v = Number(s);
  if (s.trim() === "" || Number.isNaN(v)) throw new Error(`not a number: '${s}'`);
  return v;
}

/** The fields of a CSV line, with double-quoted fields (which may hold commas). */
export function csvFields(line) {
  const fields = [];
  let field = "";
  let quoted = false;
  for (let i = 0; i < line.length; i++) {
    const c = line[i];
    if (quoted) {
      if (c === '"' && line[i + 1] === '"') {
        field += '"';
        i++;
      } else if (c === '"') quoted = false;
      else field += c;
    } else if (c === '"') quoted = true;
    else if (c === ",") {
      fields.push(field);
      field = "";
    } else field += c;
  }
  fields.push(field);
  return fields;
}

/** The rows of a CSV file as objects keyed by its header. */
export function readRows(path) {
  const [header, ...lines] = readFileSync(path, "utf8").trimEnd().split("\n");
  const names = csvFields(header);
  return lines.map((line) => {
    const fields = csvFields(line);
    return Object.fromEntries(names.map((name, i) => [name, fields[i] ?? ""]));
  });
}

/** A cases file, `reference/cases/<family>.csv`. */
export const readCases = (family) => readRows(join(reference, "cases", `${family}.csv`));

/** A file of one column under a header, R's numbers (`NA`, `NaN`, `Inf`). */
export function readColumn(path) {
  return readFileSync(path, "utf8")
    .split("\n")
    .slice(1)
    .filter((line) => line !== "")
    .map(rNumber);
}

/** A table R wrote in the wide layout, as { rows, cols, data (row-major) }. */
export function readWide(path) {
  const lines = readFileSync(path, "utf8").trim().split("\n");
  const cols = lines[0].split(",").length - 1;
  const data = [];
  for (const line of lines.slice(1)) {
    for (const cell of line.split(",").slice(1)) data.push(rNumber(cell));
  }
  return { rows: lines.length - 1, cols, data };
}

/** R's error message, if R stopped. */
export function rError(dir) {
  const file = join(dir, "error.txt");
  return existsSync(file) ? readFileSync(file, "utf8").trim() : undefined;
}

/** Whether a ParrotfishError is the one R stopped with (as `same_error` in parity.rs). */
export function sameError(error, rMessage) {
  if (!(error instanceof Error) || error.name !== "ParrotfishError") return false;
  const m = error.message;
  const rSays = (s) => rMessage.includes(s);
  switch (error.kind) {
    case "InvalidMovingAverage":
      return rSays("MA must be an odd integer");
    case "EmptySample": {
      const [, index, date] = m.match(/^sample (\d+) \(date (\S+)\)/) ?? [];
      return rSays(`Sample ${index} (Date: ${date}) contains only zeros`);
    }
    case "MissingLinf":
      return rSays("You have to provide either Linf or Winf");
    case "InvalidCohortCount":
    case "InvalidCrossGrid":
      if (m.endsWith("the number is not finite")) return rSays("'from' must be a finite number");
      if (m.endsWith("the number is negative")) return rSays("wrong sign in 'by' argument");
      if (m.endsWith("the number is above 2^31 - 1")) return rSays("'by' argument is much too small");
      return false;
    case "LengthBinsUnsorted":
      return rSays("'vec' must be sorted non-decreasingly and not contain NAs");
    case "InvalidGaSetting":
      if (m.includes("maxiter must be at least 1")) {
        return rSays("The maximum number of iterations must be at least 1.");
      }
      if (m.includes("cannot be larger than the population size")) {
        return rSays("The elitism cannot be larger that population size.");
      }
      if (m.includes("probability of crossover")) {
        return rSays("Probability of crossover must be between 0 and 1.");
      }
      if (m.includes("probability of mutation")) {
        return rSays("If numeric probability of mutation must be between 0 and 1.");
      }
      return false;
    case "SeqNotFinite":
      return rSays(m);
    case "NoElefanScore":
      return rMessage === "subscript out of bounds";
    case "InconsistentBounds":
      return rSays("Lower and upper bounds are not consistent (lower >= upper)");
    case "NonFiniteStart":
      return rSays("par contains NA, NAN or Inf");
    // lfqCreate and lfqModify
    case "InvalidLmin":
      return rSays("'from' must be a finite number");
    case "NoMeasurements":
    case "InfiniteLength":
      return rSays("'to' must be a finite number");
    case "LminAboveLengths":
      return rSays("wrong sign in 'by' argument");
    case "TooManyLengthClasses":
      return rSays("'by' argument is much too small") || rSays("invalid '(to - from)/by'");
    case "InvalidBinSize":
      return (
        rSays("invalid '(to - from)/by'") ||
        rSays("wrong sign in 'by' argument") ||
        rSays("'to' must be a finite number")
      );
    case "LengthBelowLmin":
    case "DuplicateSampleDate":
      return rSays("arguments must have same length");
    case "PlusGroupNotMidLength":
      return rSays("argument of length 0") || rSays(" is not an element of midLengths");
    // lfqModify's bin_size, catchCurve's binSize
    case "BinSizeBelowClassWidth":
      return (
        rSays("The specified bin_size is smaller than the bin size") ||
        rSays("The specified binSize is smaller than the bin size")
      );
    case "NonFiniteMidLength":
      return rSays("missing value where TRUE/FALSE needed") || rSays("'to' must be a finite number");
    case "SingleLengthClass":
    case "AggregatedCountsMissing":
      return rSays("missing value where TRUE/FALSE needed");
    case "NegativeMidLength":
      return (
        rSays("arguments must have same length") ||
        rSays("wrong sign in 'by' argument") ||
        rSays("number of items to replace is not a multiple of replacement length")
      );
    case "CatchIsVector":
      return (
        rSays("incorrect number of dimensions") ||
        rSays("'x' must be an array of at least two dimensions")
      );
    case "EmptySelection":
      return rSays("missing value where TRUE/FALSE needed") || rSays("no rows to aggregate");
    // VBGF
    case "MissingFirstAge":
    case "MissingFirstLength":
      return rSays("Either length L or age t has to be provided");
    case "MissingVbgfParameter":
      return rSays("missing value where TRUE/FALSE needed");
    case "InvalidLookupTable":
      if (m.endsWith("the first age is not finite")) return rSays("'from' must be a finite number");
      if (m.endsWith("the last age is below the first")) return rSays("wrong sign in 'by' argument");
      if (m.endsWith("more than 10000000 ages")) {
        return rSays("'by' argument is much too small") || rSays("invalid '(to - from)/by'");
      }
      return false;
    case "LookupTableUnsorted":
      return rSays("'vec' must be sorted non-decreasingly and not contain NAs");
    // M_empirical: R's message, two of which the core corrects (TECHNICAL.md, "Errors")
    case "MissingMortalityInput":
      if (m === "RikhterEfanov requires tm50") return rMessage === "RikhterEfanov requires K_l and tm50";
      if (m === "Then_tmax requires tmax") return rMessage === "Then_max requires tmax";
      return rMessage === m;
    // catchCurve
    case "RegressionNoCases":
      return rSays("0 (non-NA) cases");
    case "RegressionNotFinite": {
      const [, variable] = m.match(/infinite (\w+)$/) ?? [];
      return rSays(`NA/NaN/Inf in '${variable}'`);
    }
    // catchCurve's message; R's indexing in VPA
    case "CatchColumnsWithVector":
      return (
        rSays("catch_columns selects columns of a catch matrix, but the catch is a vector") ||
        rMessage === "incorrect number of dimensions"
      );
    // catchCurve's message; R's indexing in Z_BevertonHolt and powell_wetherall
    case "InvalidCatchColumn": {
      const [, ncol] = m.match(/which has (\d+) columns$/) ?? [];
      return (
        rSays(`catch_columns has to contain column numbers of the catch matrix (between 1 and ${ncol}).`) ||
        rMessage === "subscript out of bounds" ||
        rMessage === "undefined columns selected"
      );
    }
    case "CatchMatrixWithoutColumns":
      return rSays("The catch curve with constant time interval is not applicable to length-frequency data");
    case "CatchLengthMismatch":
      return (
        rSays("Age/length classes and catch vector do not have the same length!") ||
        rSays("incorrect length for 'group'") ||
        rSays("Ages and catch do not have the same length!") ||
        rSays("Age/length classes and catch do not have the same length!") ||
        rSays("Midlengths and catch do not have the same length!")
      );
    case "MissingGrowthParameters":
      return rSays("You need to assign values to Linf and K");
    case "InvalidRegressionPoints": {
      const [, points] = m.match(/between 1 and (\d+)$/) ?? [];
      return rSays(
        `reg_int has to contain the numbers of the first and last point used for the regression line (whole numbers between 1 and ${points},`,
      );
    }
    case "NoRegressionLine":
      return rSays("subscript out of bounds");
    case "AutoRegressionFailed":
      return rSays("NA/NaN argument");
    case "OgiveWithCumulative":
      return rSays("It is not possible to estimate the selection ogive for the cumulative");
    case "OgiveLengthsDiffer":
      return rSays("variable lengths differ");
    case "BinSizeWithAges":
      return rSays("binSize requires length-frequency data (midLengths).");
    case "CohortLongerThanAges":
      return rSays("invalid 'times' argument");
    // lfqResample's sample() and hist(), and ELEFAN_GA_boot's set.seed() and bootSummary
    case "NonFiniteProbability":
      return rSays("NA in probability vector");
    case "TooFewPositiveProbabilities":
      return rSays("too few positive probabilities");
    case "ResampleSize":
      return rSays("invalid 'size' argument");
    case "ResampleSingleLengthClass":
      return rSays("invalid number of 'breaks'") || rSays("incorrect number of probabilities");
    case "ResampleBins":
      return rSays("number of items to replace is not a multiple of replacement length");
    case "InvalidSeed":
    case "SeedOutOfRange":
      return rSays("supplied seed is not a valid integer");
    // Rust rejects nresamp = 0; R fits nothing and stops in bootSummary
    case "NoResamples":
      return rSays("undefined columns selected");
    // catchCurve(boot = )
    case "YearsNotInData":
      return rSays("are not in the lfq data!");
    case "SeveralYears":
      return rSays("The lfq data spans several years");
    case "VectoriseCatchNotMatrix":
      return rSays("Catch is not of class matrix");
    case "RobustRegressionNoPoints":
      return rSays("missing value where TRUE/FALSE needed");
    // select_ogive
    case "UnknownSelectionCurve": {
      const [, name] = m.match(/^(.*) not recognised/) ?? [];
      return rSays(`${name} not recognised, possible curve types are`);
    }
    // Z_BevertonHolt's message; powell_wetherall stops in its plot
    case "CatchColumnsRequired":
      return (
        rSays("Please provide numbers indicating which column of the catch matrix should be analysed!") ||
        rSays("'x' and 'y' lengths differ")
      );
    case "LineNotFinite":
      return rSays("'a' and 'b' must be finite");
    case "NoPrimeClass":
      return rSays("argument of length 0");
    // VPA
    case "VpaNoTerminal":
      return rSays("Please provide either the terminal exploitation rate (terminalE) or the terminal fishing mortality rate (terminalF)!");
    case "VpaTerminalFNotPositive":
      return rMessage === "'terminalF' has to be > 0.";
    case "VpaTerminalEOutOfRange":
      return rMessage === "'terminalE' has to be > 0 and < 1.";
    case "VpaTerminalNotFinite": {
      const [, name] = m.match(/^(terminal[FE]) has to be a finite number$/) ?? [];
      return rMessage === `'${name}' has to be a finite number.`;
    }
    case "VpaMissingLengthWeight":
      return rSays("VPA requires information about the length-weight relationship. Please provide 'a' and 'b' estimates in res.");
    case "VpaMissingM":
      return rSays("Please provide a natural mortality estimate 'M' in res.");
    case "VpaCatchInWeightForAges":
      return rSays("The age-based VPA/CA is not applicable to catch in weight.");
    case "UnknownCatchUnit": {
      const [, unit] = m.match(/^catch_unit (.*) is not known$/) ?? [];
      return rMessage.startsWith(`${unit} not known. Please use either `);
    }
    case "VpaCatchMatrixWithoutColumns":
      return rSays("The length-based Cohort analysis is not applicable to length frequency data.");
    case "VpaMissingLinf":
      return rMessage === "replacement has length zero" || rMessage === "argument is of length zero";
    case "VpaNoCatch":
      return rMessage === "result would be too long a vector";
    case "VpaOneClass":
      return rMessage === "invalid function value in 'optimize'" || rMessage === "argument is of length zero";
    case "VpaMissingCondition":
      return rMessage === "missing value where TRUE/FALSE needed";
    default:
      return false;
  }
}

/** Counts values compared at `CLOSE`, and the bit-identical ones. */
export class CloseCount {
  identical = 0;
  values = 0;
  maxAbs = 0;

  /** Records a value; returns a problem, or undefined. */
  check(what, a, r) {
    this.values += 1;
    if (identical(a, r)) {
      this.identical += 1;
      return undefined;
    }
    if (Number.isFinite(a) && Number.isFinite(r) && close(a, r)) {
      this.maxAbs = Math.max(this.maxAbs, Math.abs(a - r));
      return undefined;
    }
    return `${what}: ${a} vs R ${r}`;
  }

  toString() {
    return `${this.identical}/${this.values} identical (max |diff| ${this.maxAbs.toExponential(1)})`;
  }
}

/**
 * A fit run a step at a time (`pf.ElefanRsaRun`, `pf.ElefanGaRun` or `pf.ElefanSaRun`, as the
 * worker runs it, #59): its result, and what each step returned (what `progress` would see).
 */
export function stepped(Run, lfq, options) {
  const run = new Run(lfq, options);
  try {
    const steps = [];
    while (!run.done) {
      const step = run.step();
      if (step !== undefined) steps.push(step);
    }
    assert.equal(run.step(), undefined, "a step after the end");
    return { result: run.finish(), steps };
  } finally {
    run.free();
  }
}
