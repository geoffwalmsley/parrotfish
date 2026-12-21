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
    // select
    case "SelectMissingMidLengths":
      return rSays("The method requires midpoints of length classes (midLengths).");
    case "SelectMissingType":
      return rSays("Please indicate if a gillnet or trawl selectivity experiment was peroformed");
    case "UnknownSelectType":
      return rSays("object 'res2' not found");
    case "SelectTooFewNets":
      return rSays("subscript out of bounds");
    case "SelectLengthsDiffer":
      return rSays("variable lengths differ (found for 'classes.num')");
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
      // VPA's says "in res.", VPA_boot's "in param."
      return /^VPA requires information about the length-weight relationship\. Please provide 'a' and 'b' estimates in (res|param)\.$/.test(rMessage);
    // VPA_boot
    case "CatchCorFacLength":
      return rMessage === "catch_corFac has to be a single value or one value per sample.";
    case "VpaBootPlusGroup":
      return rMessage === "missing value where TRUE/FALSE needed";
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
    // lfqRaise, and VPA's landings: the core's messages keep R's names, numbers, years and samples
    case "VpaLandingsForAges":
      return rMessage === "'landings' is only available for the length-based VPA/CA.";
    case "VpaLandingsWithCatchUnit":
      return rMessage === "With 'landings', the catch is raised to numbers of fish: please leave catch_unit = NA.";
    case "RaiseRowsMismatch":
      return rMessage === "The number of rows of the catch matrix does not match the number of length classes.";
    case "RaiseByYearWithoutDates":
      return rMessage === "by = 'year' requires the dates of the samples (lfq$dates).";
    case "RaiseWrongLength": {
      const [, name, by, groups, len] = m.match(/^(\w+) has to have one value per (\w+) \((\d+)\), but has (\d+)$/) ?? [];
      return rMessage === `'${name}' has to have one value per ${by} (${groups}), but has ${len}.`;
    }
    case "RaiseNamesNotYears": {
      const [, name, years] = m.match(/^the names of (\w+) do not match the years of the data \((.*)\)$/) ?? [];
      return rMessage === `The names of '${name}' do not match the years of the lfq data (${years}).`;
    }
    case "RaiseNotFinite": {
      const [, name] = m.match(/^(\w+) has to be finite and >= 0$/) ?? [];
      return rMessage === `'${name}' has to be finite and >= 0.`;
    }
    case "RaiseMissingLengthWeight":
      return rMessage === "Please provide the sample weight (sampleWeight) or the parameters of the length-weight relationship (a and b).";
    case "RaiseNoFish": {
      const [, groups] = m.match(/ and cannot be raised: (.*)$/) ?? [];
      return rMessage === `The following samples have no fish (or weight) but positive landings and cannot be raised: ${groups}.`;
    }
    // predict_mod and stock_sim, as same_error pairs them: R computes with NULL, or stops
    // building a data frame or indexing past its end
    case "YprRelativeFishingMortality":
      return rSays("ypr does not work with relative changes in FM");
    case "MissingRecruitment":
      return rSays("Either the age or the length at recruitment (tr or Lr)");
    case "MissingFirstCapture":
      return rSays("replacement has 0 rows") || rSays("argument is of length zero");
    case "YprMissingParameter":
      return (
        rSays("replacement has length zero") ||
        rSays("arguments imply differing number of rows") ||
        rSays("'to' must be of length 1")
      );
    case "TooFewLengthClasses":
      return rSays("replacement has length zero");
    case "InvalidOgiveLengths":
      return (
        rSays("wrong sign in 'by' argument") ||
        rSays("'by' argument is much too small") ||
        rSays("must be a finite number") ||
        rSays("invalid '(to - from)/by'")
      );
    case "YprNoReferencePoint":
      return (
        rSays("argument of length 0") ||
        rSays("arguments imply differing number of rows") ||
        rSays("replacement has 0 rows") ||
        rSays("replacement has length zero")
      );
    case "StockSimTooFewClasses":
    case "StockSimMissingFm":
      return rSays("replacement has length zero");
    case "StockSimMissingMortality":
      return rSays("invalid argument to unary operator") || rSays("replacement has length zero");
    case "StockSimPlusGroup":
      return rSays("incorrect number of dimensions") || rSays("subscript out of bounds");
    case "StockSimPlusGroupMissing":
      return rSays("subscript out of bounds");
    case "ThompBellMissingMortality":
      return rSays("Either M or Z has to be provided (in 'param$par' or 'param')!");
    case "ThompBellMissingFirstCapture":
      return rSays("argument is of length zero");
    case "ThompBellGridWithAges":
      return rSays("undefined columns selected");
    case "ThompBellTooFewFishingMortalities":
    case "ThompBellNoFishingMortality":
      return rSays("subscript out of bounds");
    case "ThompBellSingleFirstCapture":
      return rSays("subscript out of bounds") || rSays("NA/NaN argument");
    case "ThompBellFirstCaptureRows":
    case "ThompBellCurrentsWithAges":
      return rSays("arguments imply differing number of rows");
    case "ThompBellMissingSelection":
      return rSays("Please provide either fishing mortality FM (in 'param') per length class or a Lc value!");
    case "ThompBellExploitationRows": {
      const [, eChange, fmChange] = m.match(/^(\d+) exploitation rates \(E_change\) for (\d+) /) ?? [];
      return rSays(`replacement has ${eChange} rows, data has ${fmChange}`);
    }
    case "ThompBellMissingParameter":
      return rSays("replacement has length zero") || rSays("arguments imply differing number of rows");
    // smooth.spline and predict() of it: R's messages word for word
    case "SmoothSplineNotFinite":
      return rMessage === "missing or infinite values in inputs are not allowed";
    case "SmoothSplineTolNotPositive":
      return rMessage === "'tol' must be strictly positive and finite";
    case "SmoothSplineTooFewUniqueX":
      return rMessage === "need at least four unique 'x' values";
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

/** The rows of a `name,value` file R wrote, as `[name, value]` (the value as text). */
export function readNameValues(path) {
  return readFileSync(path, "utf8")
    .split("\n")
    .slice(1)
    .filter((line) => line !== "")
    .map((line) => {
      const comma = line.indexOf(",");
      return [line.slice(0, comma), line.slice(comma + 1)];
    });
}

/**
 * A catch R wrote (`write_catch`): a header of `catch` (a vector), `catch1`, ... (a matrix) or
 * `frame1`, ... (a data frame), then a row per class. `arg` is the catch as the API takes it (a
 * `Float64Array`, a matrix `{ data, shape }` or `{ columns }`), `kind` which of them, `rows`
 * the values, a row per class.
 */
export function readCatch(path) {
  const [header, ...lines] = readFileSync(path, "utf8").trimEnd().split("\n");
  const names = header.split(",");
  const rows = lines.map((line) => line.split(",").map(rNumber));
  if (names.length === 1 && names[0] === "catch") {
    return { kind: "vector", rows, arg: Float64Array.from(rows.map((r) => r[0])) };
  }
  if (names[0].startsWith("frame")) {
    return { kind: "frame", rows, arg: { columns: names.map((_, j) => rows.map((row) => row[j])) } };
  }
  return { kind: "matrix", rows, arg: { data: Float64Array.from(rows.flat()), shape: [rows.length, names.length] } };
}

/**
 * landings.csv or sampleweight.csv: a column `value` (an array), or `name,value` for R's named
 * vector, an object of numbers by name here.
 */
export function readPerGroup(path) {
  const header = readFileSync(path, "utf8").split("\n")[0];
  if (header === "value") return readColumn(path);
  assert.equal(header, "name,value", path);
  return Object.fromEntries(readNameValues(path).map(([name, value]) => [name, rNumber(value)]));
}

/** dates.csv, if R wrote one (the data has dates): `YYYY-MM-DD` strings. */
export function readDates(dir) {
  const file = join(dir, "dates.csv");
  if (!existsSync(file)) return undefined;
  return readFileSync(file, "utf8").split("\n").slice(1).filter((line) => line !== "");
}

/**
 * Compares a raising table with R's raising.csv, as `compare_raising` in
 * crates/parrotfish-core/tests/parity/lfqraise.rs: the first column's name, the groups and
 * `estimated` `EXACT`, the landings, sample weights and factors `CLOSE`. Returns the problems.
 */
export function compareRaising(raising, path, counts) {
  const [header, ...rows] = readFileSync(path, "utf8").trimEnd().split("\n");
  assert.equal(header, `${raising.by},landings,sampleWeight,estimated,factor`);
  const cells = rows.map((row) => row.split(","));
  assert.deepEqual(raising.group, cells.map((row) => row[0]));
  assert.deepEqual([...new Set(cells.map((row) => row[3]))], [raising.estimated ? "TRUE" : "FALSE"]);
  const problems = [];
  for (const [column, key] of [[1, "landings"], [2, "sampleWeight"], [4, "factor"]]) {
    assert.ok(raising[key] instanceof Float64Array, key);
    assert.equal(raising[key].length, cells.length, key);
    cells.forEach((row, i) => {
      const problem = counts.check(`raising ${key}[${i + 1}]`, raising[key][i], rNumber(row[column]));
      if (problem) problems.push(problem);
    });
  }
  return problems;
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
