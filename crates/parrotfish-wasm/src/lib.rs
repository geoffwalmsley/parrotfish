//! WebAssembly bindings of parrotfish-core, for the web app (`wasm-pack build crates/parrotfish-wasm`).
//!
//! The JavaScript API, with TropFishR's names in camelCase (TECHNICAL.md, "WebAssembly API"):
//!
//! - [`LfqData`]: length-frequency data, read from CSV text in the wide layout
//!   (`LfqData.fromCsv`) or from arrays (`LfqData.fromArrays`), and back to arrays.
//! - `lfqCreate(measurements, options)` ([`lfq::create::lfq_create`]): TropFishR's `lfqCreate`,
//!   length-frequency data from individual measurements, which `readMeasurementsCsv`
//!   ([`lfq::create::read_measurements_csv`]) reads from CSV text in the long layout.
//! - `lfqModify(lfq, options)` ([`lfq::modify::lfq_modify`]): `lfqModify`, re-binning, subsets,
//!   aggregation and a plus group.
//! - `vbgf(param, t)` and `ageAtLength(param, L)` ([`growth::vbgf`], [`growth::age_at_length`]):
//!   `VBGF`, length at age and age at length.
//! - `lfqRestructure(lfq, { ma, addlSqrt })` ([`elefan::restructure::lfq_restructure`]):
//!   TropFishR's `lfqRestructure`.
//! - `lfqFitCurves(lfq, par, options)` ([`elefan::fit_curves::lfq_fit_curves`]): the score of a
//!   set of growth parameters (`lfqFitCurves`), with the curves' points for plotting.
//! - `elefanRsa(lfq, options)` ([`elefan::rsa::elefan_rsa`]): `ELEFAN`, the response surface
//!   analysis and K-scan, with a `progress` callback after each cell that can stop the fit.
//! - `elefanGa(lfq, options)` ([`elefan::ga::elefan_ga`]): `ELEFAN_GA`, with a `progress`
//!   callback that can stop the run, and a seed drawn when none is given.
//! - `elefanSa(lfq, options)` ([`elefan::sa::elefan_sa`]): `ELEFAN_SA`, with a `progress`
//!   callback that can stop the run, and `performance.now()` as the clock of its time limit.
//!
//! - `ElefanRsaRun`, `ElefanGaRun` and `ElefanSaRun` ([`elefan::rsa::RsaRun`],
//!   [`elefan::ga::GaRun`], [`elefan::sa::SaRun`]): the three fits a step at a time, for a
//!   worker that reads messages between steps (#59).
//!
//! The package also ships a Web Worker that runs the three fits off the main thread, step by
//! step, so a fit can be cancelled or stopped early with its result so far on any host
//! (`js/elefan-worker.js`, `js/elefan-client.js`; TECHNICAL.md, "Fitting in a Web Worker").
//!
//! Results are plain objects of numbers and `Float64Array`s, matrices as `{ data, shape }` in
//! row-major order, so they can be posted to and from a Web Worker. Errors are JavaScript
//! `Error`s named `ParrotfishError`, with the Rust message and a machine-readable `kind`
//! ([`error`]). The TypeScript types of the whole API are in the `.d.ts` file wasm-bindgen
//! writes, from the declarations below and the `typescript_type`s of the functions.
//!
//! Keep this crate thin: conversions between JavaScript and Rust only, no arithmetic, which
//! belongs in parrotfish-core.

use wasm_bindgen::prelude::*;

mod convert;
pub mod elefan;
pub mod error;
pub mod growth;
pub mod lfq;

pub use lfq::LfqData;

/// The version of the parrotfish crates.
#[wasm_bindgen]
pub fn version() -> String {
    env!("CARGO_PKG_VERSION").to_owned()
}

#[wasm_bindgen(typescript_custom_section)]
const TYPES: &'static str = r#"
/**
 * A matrix: its values in row-major order and its shape, `[rows, columns]`. The value in row
 * `i` and column `j` is `data[i * shape[1] + j]`.
 */
export interface Matrix {
  data: Float64Array;
  shape: [number, number];
}

/** A matrix as `LfqData.fromArrays` takes it: a `Matrix`, or its data as an array. */
export interface MatrixInput {
  /** The values in row-major order; `NaN`, `null` or `undefined` where missing. */
  data: Float64Array | readonly (number | null | undefined)[];
  shape: readonly [number, number];
}

/** Length-frequency data as plain arrays, as `LfqData.toArrays` returns it. */
export interface LfqArrays {
  /** Mid-lengths of the length classes, strictly increasing (R: `midLengths`). */
  midLengths: Float64Array;
  /** Sampling dates, as `YYYY-MM-DD` (R: `dates`). */
  dates: string[];
  /** Counts, one row per length class and one column per sample; `NaN` where missing (R: `catch`). */
  catch: Matrix;
}

/** Length-frequency data as `LfqData.fromArrays` takes it. */
export interface LfqArraysInput {
  /** Mid-lengths of the length classes, strictly increasing (R: `midLengths`). */
  midLengths: Float64Array | readonly number[];
  /** Sampling dates, as `YYYY-MM-DD` (R: `dates`). They need not be ordered or unique. */
  dates: readonly string[];
  /**
   * Counts, one row per length class and one column per sample, so of shape
   * `[midLengths.length, dates.length]`; missing counts as `NaN`, `null` or `undefined` (R: `catch`).
   */
  catch: MatrixInput;
}

/**
 * Individual length measurements as `lfqCreate` takes them: the columns of R's `data`, one
 * element per measurement.
 */
export interface MeasurementsInput {
  /** The lengths, in `lengthUnit` (R: the `Lname` column); `NaN`, `null` or `undefined` where missing. */
  lengths: Float64Array | readonly (number | null | undefined)[];
  /** The sampling dates, as `YYYY-MM-DD` (R: the `Dname` column); `null` or `undefined` where missing. */
  dates: readonly (string | null | undefined)[];
  /**
   * How many fish each measurement stands for (R: the `Fname` column); `NaN`, `null` or
   * `undefined` where missing. Left out or `null`: each counts once.
   */
  frequencies?: Float64Array | readonly (number | null | undefined)[] | null;
}

/** Individual length measurements as `readMeasurementsCsv` returns them. */
export interface Measurements {
  /** The lengths; `NaN` where missing. */
  lengths: Float64Array;
  /** The sampling dates, as `YYYY-MM-DD`; `null` where missing. */
  dates: (string | null)[];
  /** The frequencies (`NaN` where missing), or `null` without a `frequency` column. */
  frequencies: Float64Array | null;
}

/** Options of `lfqCreate`: the arguments of TropFishR's `lfqCreate`, with its defaults. */
export interface LfqCreateOptions {
  /** `bin_size`: the width of the length classes, in cm. Default 1. */
  binSize?: number;
  /** `Lmin`: the lower end of the first length class, in cm. Default 0. */
  lmin?: number;
  /** `length_unit`: the unit of the lengths, converted to cm. Default `"cm"`. */
  lengthUnit?: "cm" | "mm" | "m";
  /**
   * `plus_group = c(TRUE, <mid-length>)`: the mid-length of a plus group, which collects its
   * own and every larger class. Default none (`false` or `null`).
   */
  plusGroup?: number | false | null;
  /** `aggregate_dates`: lump the samples of each month into one, dated the 15th. Default `false`. */
  aggregateDates?: boolean;
}

/**
 * Options of `lfqModify`: the arguments of TropFishR's `lfqModify`. Each defaults to R's `NA`
 * (`null` or left out): no change.
 */
export interface LfqModifyOptions {
  /** `bin_size`: the width of the new length classes, from 0; at least the width of the classes. */
  binSize?: number | null;
  /** `aggregate`: sum the samples per year (1 January), quarter (15 February, May, August, November) or month (the 15th). */
  aggregate?: "year" | "quarter" | "month" | null;
  /** `plus_group`: the mid-length of a plus group, which collects its own and every larger class. */
  plusGroup?: number | false | null;
  /** `minDate`: keep the samples from this date, `YYYY-MM-DD`. */
  minDate?: string | null;
  /** `maxDate`: keep the samples up to this date, `YYYY-MM-DD`. */
  maxDate?: string | null;
  /** `years`: keep the samples of these years. */
  years?: number | Float64Array | readonly number[] | null;
  /** `Lmin`: keep the length classes from this mid-length. */
  lmin?: number | null;
  /** `Lmax`: keep the length classes up to this mid-length. */
  lmax?: number | null;
}

/**
 * The parameters of the VBGF, keyed by TropFishR's names (`t_anchor` in camelCase), as R's
 * `param` list of `VBGF`. `Linf` and `K` are required; `null` leaves a parameter out.
 */
export interface VbgfPar {
  /** `Linf`: the asymptotic length. */
  Linf: number | null;
  /** `K`: the growth coefficient, per year. */
  K: number | null;
  /** `t0`: the theoretical age at length 0. Default 0. */
  t0?: number | null;
  /** `t_anchor`: ELEFAN's anchor, the time of year a cohort has length 0; replaces `t0`. */
  tAnchor?: number | null;
  /** `C`: the amplitude of the seasonal oscillation. Default 0 (none). */
  C?: number | null;
  /** `ts`: the onset of the seasonal oscillation, relative to `t0`. Default 0. */
  ts?: number | null;
  /** `D`: the surface factor. Default 1. */
  D?: number | null;
  /** `phiL`: ignored, so that the `par` of an ELEFAN fit can be passed as it is. */
  phiL?: number;
}

/** Options of `lfqRestructure`, with TropFishR's defaults. */
export interface RestructureOptions {
  /** `MA`: how many length classes the moving average spans; odd. Default 5. */
  ma?: number;
  /** `addl.sqrt`: divide the positive scores by `sqrt(1 + 2 / count)`. Default `false`. */
  addlSqrt?: boolean;
}

/** What `lfqRestructure` adds to the length-frequency data (R: the `lfq` list it returns). */
export interface Restructured {
  /** `rcounts`: the restructured scores, shaped like the catch matrix. */
  rcounts: Matrix;
  /** `peaks_mat`: each run of positive scores numbered uniquely over the matrix; 0 elsewhere. */
  peaksMat: Matrix;
  /** `ASP`: the available sum of peaks. */
  asp: number;
  /** `MA`: the moving average used. */
  ma: number;
  /** `addl.sqrt`: whether the square-root adjustment was made. */
  addlSqrt: boolean;
}

/**
 * Growth parameters of the seasonalised VBGF, keyed by TropFishR's names (`t_anchor` in
 * camelCase), as R's `par` list and the Python API's dicts: what `lfqFitCurves` scores, and the
 * bounds of `elefanGa`.
 */
export interface GrowthPar {
  /** `Linf`: the asymptotic length. */
  Linf?: number | null;
  /** `K`: the growth coefficient, per year. */
  K?: number | null;
  /** `t_anchor`: the time of year (0 to 1) at which the cohorts have length 0. */
  tAnchor?: number | null;
  /** `C`: the amplitude of the seasonal oscillation. Default 0 (none). */
  C?: number | null;
  /** `ts`: the onset of the seasonal oscillation. Default 0. */
  ts?: number | null;
}

/** The parameters `lfqFitCurves` scores: `Linf`, `K` and `tAnchor` required. */
export interface ScoredPar extends GrowthPar {
  Linf: number;
  K: number;
  tAnchor: number;
  /** `phiL`: ignored, so that `GaFit.par` can be scored as it is. */
  phiL?: number;
}

/**
 * R's `par` of `ELEFAN_GA` and `ELEFAN_SA`: the parameters fitted (`C` and `ts` when
 * seasonalised), and `phiL`. `ELEFAN`'s has all five, and `phiL`.
 */
export interface FittedPar {
  Linf: number;
  K: number;
  tAnchor: number;
  C?: number;
  ts?: number;
  /** `phiL`: the growth performance index, `log10(K) + 2 * log10(Linf)`. */
  phiL: number;
}

/** Options of `lfqFitCurves`, with TropFishR's defaults. */
export interface FitCurvesOptions extends RestructureOptions {
  /** `agemax`: the oldest relative age drawn, in years. Default: the age at 95% of `Linf`. */
  agemax?: number | null;
  /** `flagging.out`: count each positive peak at most once. Default `true`. */
  flaggingOut?: boolean;
}

/**
 * The points of the growth curves (R: `Lt`), a column each: one point per cohort at each
 * sampling time and at the last one plus 0.2 years, cohort by cohort; negative lengths dropped.
 */
export interface Curves {
  /** `t`: the time, as a decimal year. */
  t: Float64Array;
  /** `Lt`: the length at that time. */
  Lt: Float64Array;
  /** The cohort, an index into `anchors` (from 0; R's `ct` counts from 1). */
  cohort: Float64Array;
  /** `rel.age`: the time since the cohort's anchor. */
  relAge: Float64Array;
}

/** The score of a set of growth parameters (R: what `lfqFitCurves` adds to `lfq`). */
export interface CurveFit {
  /** `ESP`: the explained sum of peaks. */
  ESP: number;
  /** `fASP`: `ESP / ASP`. */
  fASP: number;
  /** `fESP`: `10^(ESP / ASP) / 10`, the score ELEFAN maximises. */
  fESP: number;
  /** `Rn_max`: the same as `fESP`. */
  RnMax: number;
  /** `agemax`: the oldest relative age drawn. */
  agemax: number;
  /** `ncohort`: the number of cohorts. */
  ncohort: number;
  /** `Lt`: the curves' points, for plotting. */
  curves: Curves;
  /** The anchor times of the cohorts, as decimal years (R: `tAs`, internal). */
  anchors: Float64Array;
  /** The cells scored, and how often, shaped like the catch matrix (R: `hit`, internal). */
  hit: Matrix;
}

/** A generation of the genetic algorithm, as `progress` sees it. */
export interface GaProgress {
  /** The generation, from 1. */
  iter: number;
  /** `maxiter`. */
  maxiter: number;
  /** The best fitness (score) of the generation. */
  bestFitness: number;
  /** The mean fitness of the generation. */
  meanFitness: number;
  /** How many generations so far had the best fitness so far; the run stops when it reaches `run`. */
  run: number;
}

/**
 * Called once per generation, before the stopping rules. Returning `false` (exactly) stops the
 * run there (`stop` is `"cancelled"`), with the result `maxiter` set to that generation would
 * give; anything else goes on. An exception stops the run and is rethrown.
 */
export type GaProgressCallback = (generation: GaProgress) => boolean | void;

/** Options of `elefanGa`: the arguments of TropFishR's `ELEFAN_GA`, with its defaults. */
export interface ElefanGaOptions extends FitCurvesOptions {
  /** `seasonalised`: fit `C` and `ts` too. Default `false`. */
  seasonalised?: boolean;
  /**
   * `low_par`: lower bounds. Defaults: `Linf` half the last mid-length, `K` 0.01, `tAnchor`,
   * `C` and `ts` 0.
   */
  lowPar?: GrowthPar | null;
  /** `up_par`: upper bounds. Defaults: `Linf` 1.5 times the last mid-length, the rest 1. */
  upPar?: GrowthPar | null;
  /** `popSize`: default 100. */
  popSize?: number;
  /** `maxiter`: default 200. */
  maxiter?: number;
  /** `run`: stop after this many generations without improvement. Default 50. */
  run?: number;
  /** `pmutation`: default 0.1. */
  pmutation?: number;
  /** `pcrossover`: default 0.8. */
  pcrossover?: number;
  /** `elitism`: default `max(1, round(popSize * 0.05))`, R's rounding. */
  elitism?: number | null;
  /**
   * `seed`: a whole number from -2147483648 to 2147483647 (R's `set.seed`); the same seed
   * gives TropFishR's result. Default: drawn with `crypto.getRandomValues`, and reported.
   */
  seed?: number | null;
  /** Called with each generation; can stop the run (R's `monitor` can only watch). */
  progress?: GaProgressCallback | null;
}

/** Why the genetic algorithm stopped: the option that stopped it, or `progress`. */
export type GaStop = "run" | "maxFitness" | "maxiter" | "cancelled";

/**
 * What `elefanGa` returns: TropFishR's `ELEFAN_GA` estimates, flat and as R's `par`, and the
 * genetic algorithm's run, which R does not return. The keys of the Python API's `fit_ga`.
 */
export interface GaFit {
  /** `Linf`: the asymptotic length. */
  Linf: number;
  /** `K`: the growth coefficient, per year. */
  K: number;
  /** `t_anchor`. */
  tAnchor: number;
  /** `C`; 0 when not seasonalised. */
  C: number;
  /** `ts`; 0 when not seasonalised. */
  ts: number;
  /** `phiL`: the growth performance index, `log10(K) + 2 * log10(Linf)`. */
  phiL: number;
  /** `Rn_max`: the best score (`fESP`). */
  RnMax: number;
  /** R's `par`, which `lfqFitCurves` takes as it is. */
  par: FittedPar;
  /** `ncohort`, from `lfqFitCurves` at `par`. */
  ncohort: number;
  /** `agemax`, from `lfqFitCurves` at `par`. */
  agemax: number;
  /** Whether `C` and `ts` were fitted. */
  seasonalised: boolean;
  /** The seed the run started from: the one given, or the one drawn. */
  seed: number;
  /** The lower bounds searched. */
  lowPar: GrowthPar;
  /** The upper bounds searched. */
  upPar: GrowthPar;
  /** The generations run. */
  iter: number;
  /** Why the run stopped. */
  stop: GaStop;
  /** The best score of each generation (R: `fit@summary[, "max"]`). */
  bestFitness: Float64Array;
  /** The mean score of each generation (R: `fit@summary[, "mean"]`). */
  meanFitness: Float64Array;
  /** The best individuals of the last generation, a row each (`Linf`, `K`, `tAnchor`, then `C`, `ts`); `par` is the first. */
  solution: Matrix;
  /** The last generation, a row per individual. */
  population: Matrix;
  /** The last generation's scores (`NaN` where missing). */
  fitness: Float64Array;
}

/** A cell of `ELEFAN`'s grid, as `progress` sees it after scoring it (R's progress bar). */
export interface RsaProgress {
  /** The cells done, from 1. */
  cell: number;
  /** The cells of the grid. */
  nCells: number;
  /** The cell's row in `scoreMat` (its `K`), from 0. */
  row: number;
  /** The cell's column in `scoreMat` (its `Linf`), from 0. */
  column: number;
  /** The cell's `Linf`. */
  Linf: number;
  /** The cell's `K`. */
  K: number;
  /** The cell's `t_anchor`. */
  tAnchor: number;
  /** The cell's explained sum of peaks. */
  ESP: number;
  /** The cell's score, as in `scoreMat`. */
  score: number;
}

/**
 * Called after each cell of the grid. Returning `false` (exactly) stops the fit there, with the
 * cells scored so far (`cancelled` is `true`); anything else goes on. An exception stops the
 * fit and is rethrown.
 */
export type RsaProgressCallback = (cell: RsaProgress) => boolean | void;

/** Options of `elefanRsa`: the arguments of TropFishR's `ELEFAN`, with its defaults. */
export interface ElefanRsaOptions extends FitCurvesOptions {
  /** `Linf_fix`: a K-scan at this `Linf`. Default `null` (R's `NA`; `NaN` is too). */
  linfFix?: number | null;
  /**
   * `Linf_range`: the `Linf` values. Default: the largest mid-length plus or minus 5, by 1 (also
   * when the first value is `NaN`). Ignored with `linfFix`.
   */
  linfRange?: Float64Array | readonly number[] | null;
  /** `K_range`: the `K` values. Default `exp(seq(log(0.1), log(10), length.out = 100))`. */
  kRange?: Float64Array | readonly number[] | null;
  /** `C`: the amplitude of the seasonal oscillation, fixed. Default 0. */
  C?: number;
  /** `ts`: the onset of the seasonal oscillation, fixed. Default 0. */
  ts?: number;
  /**
   * `method`: how `t_anchor` is found in each cell: by R's `optimise` (default), or that of the
   * curve through a length bin (`"cross"`, as FiSAT II).
   */
  method?: "optimise" | "cross";
  /** `cross.date`, as `YYYY-MM-DD`: the date of the bin; with `"cross"`. */
  crossDate?: string | null;
  /** `cross.midLength`: the length of the bin; with `"cross"`. */
  crossMidLength?: number | null;
  /** `cross.max`: through the bin with the highest restructured score instead. Default `false`. */
  crossMax?: boolean;
  /** Called after each cell; can stop the fit (R's progress bar can only watch). */
  progress?: RsaProgressCallback | null;
}

/**
 * What `elefanRsa` returns: TropFishR's `ELEFAN` estimates, flat and as R's `par`, and the score
 * surface. The keys of the Python API's `fit_rsa`.
 */
export interface RsaFit {
  /** `Linf`: the best cell's, as R reads it back from `linfNames`. */
  Linf: number;
  /** `K`: the best cell's, as R reads it back from `kNames` (2 decimals). */
  K: number;
  /** `t_anchor`: the best cell's, to 15 significant digits. */
  tAnchor: number;
  /** `C`, as given. */
  C: number;
  /** `ts`, as given. */
  ts: number;
  /** `phiL`: the growth performance index, `log10(K) + 2 * log10(Linf)`. */
  phiL: number;
  /** `Rn_max`: the best score in `scoreMat`. */
  RnMax: number;
  /** R's `par`: all five parameters and `phiL`. */
  par: FittedPar & { C: number; ts: number };
  /** `ncohort`, from `lfqFitCurves` at `par`. */
  ncohort: number;
  /** `agemax`, from `lfqFitCurves` at `par`. */
  agemax: number;
  /** `score_mat`: each cell's score, `round(10^(ESP/ASP) / 10, 3)`; a row per `K`, a column per `Linf`. */
  scoreMat: Matrix;
  /** The `Linf` of each column. */
  linfs: Float64Array;
  /** The `K` of each row. */
  ks: Float64Array;
  /** R's `colnames(score_mat)`: `as.character(Linfs)`. */
  linfNames: string[];
  /** R's `rownames(score_mat)`: the `K` values rounded to 2 decimals. */
  kNames: string[];
  /** The best cell, `[row, column]` from 0: the first in column-major order of the ties. */
  best: [number, number];
  /** Each cell's explained sum of peaks (R's internal `ESP_list_L`). */
  espMat: Matrix;
  /** Each cell's `t_anchor` (R's internal `ESP_tanch_L`). */
  tAnchorMat: Matrix;
  /** Whether `progress` stopped the fit: the cells not reached are `NaN`. */
  cancelled: boolean;
}

/** A temperature step of the simulated annealing, as `progress` sees it. */
export interface SaProgress {
  /** GenSA's step, from 1. */
  iter: number;
  /** `maxit`. */
  maxit: number;
  /** The temperature of the step. */
  temperature: number;
  /** Evaluations of the score so far. */
  evaluations: number;
  /** The best score so far. */
  RnMax: number;
  /** Its parameters: `Linf`, `K`, `tAnchor`, and `C` and `ts` when seasonalised. */
  par: GrowthPar;
}

/**
 * Called after each temperature step. Returning `false` (exactly) stops the run there, with
 * the best fit so far (`stop` is `"cancelled"`); anything else goes on. An exception stops the
 * run and is rethrown.
 */
export type SaProgressCallback = (step: SaProgress) => boolean | void;

/** Options of `elefanSa`: the arguments of TropFishR's `ELEFAN_SA`, with its defaults. */
export interface ElefanSaOptions extends FitCurvesOptions {
  /** `seasonalised`: fit `C` and `ts` too. Default `false`. */
  seasonalised?: boolean;
  /**
   * `init_par`: the starting values. Left out, R's default `{ Linf: 50, K: 0.5, tAnchor: 0.5,
   * C: 0, ts: 0 }`, whatever the data. A parameter left out of the object, and every parameter
   * with `null` (R's `NULL`), starts at its default: `Linf` the last mid-length, `K` and
   * `tAnchor` 0.5, `C` and `ts` 0.
   */
  initPar?: GrowthPar | null;
  /** `low_par`: lower bounds. Defaults: `Linf` half the last mid-length, `K` 0.01, the rest 0. */
  lowPar?: GrowthPar | null;
  /** `up_par`: upper bounds. Defaults: `Linf` 1.5 times the last mid-length, the rest 1. */
  upPar?: GrowthPar | null;
  /**
   * `SA_time`: stop after this many seconds, measured with `performance.now()` (R measures CPU
   * time). Default 60; `null` for no limit.
   */
  saTime?: number | null;
  /** `maxit`: the most temperature steps. Default GenSA's, 5000. */
  maxit?: number | null;
  /** `nb.stop.improvement`: stop after this many steps without a better score. Default: never. */
  nbStopImprovement?: number | null;
  /** `SA_temp`: the starting temperature. Default 1e5. */
  saTemp?: number;
  /**
   * The seed of GenSA's generator, a whole number from 0 to 4294967295. Default 100377, the
   * seed R's GenSA always uses (it ignores its `seed` control), so the default run is R's.
   */
  seed?: number | null;
  /** Called after each temperature step; can stop the run (R's `verbose` can only watch). */
  progress?: SaProgressCallback | null;
}

/** Why the simulated annealing stopped: the option that stopped it, or `progress`. */
export type SaStop = "maxit" | "saTime" | "nbStopImprovement" | "maxCall" | "cancelled";

/**
 * What `elefanSa` returns: TropFishR's `ELEFAN_SA` estimates, flat and as R's `par`, and the
 * run, which R does not return. The keys of the Python API's `fit_sa`.
 */
export interface SaFit {
  /** `Linf`: the asymptotic length. */
  Linf: number;
  /** `K`: the growth coefficient, per year. */
  K: number;
  /** `t_anchor`. */
  tAnchor: number;
  /** `C`; 0 when not seasonalised. */
  C: number;
  /** `ts`; 0 when not seasonalised. */
  ts: number;
  /** `phiL`: the growth performance index, `log10(K) + 2 * log10(Linf)`. */
  phiL: number;
  /** `Rn_max`: the best score (`fESP`). */
  RnMax: number;
  /** R's `par`, which `lfqFitCurves` takes as it is. */
  par: FittedPar;
  /** `ncohort`, from `lfqFitCurves` at `par`. */
  ncohort: number;
  /** `agemax`, from `lfqFitCurves` at `par`. */
  agemax: number;
  /** Whether `C` and `ts` were fitted. */
  seasonalised: boolean;
  /** The seed of GenSA's generator. */
  seed: number;
  /** GenSA's step when the run stopped. */
  iter: number;
  /** Why the run stopped. */
  stop: SaStop;
  /** The score of every evaluation, in order: the data of R's score graph (`plot.score`). */
  scoreTrace: Float64Array;
}

/**
 * What went wrong, by the name of the Rust error (`parrotfish_core::Error`), or
 * `"InvalidArgument"` for a JavaScript argument of the wrong type or out of range.
 */
export type ParrotfishErrorKind =
  | "InvalidArgument"
  | "Csv"
  | "EmptyData"
  | "ShapeMismatch"
  | "InvalidMidLength"
  | "InvalidCount"
  | "InvalidMovingAverage"
  | "EmptySample"
  | "MissingLinf"
  | "InvalidCohortCount"
  | "LengthBinsUnsorted"
  | "InvalidSeed"
  | "InvalidGaSetting"
  | "NoFitness"
  | "TooFewPositiveProbabilities"
  | "InvalidCrossGrid"
  | "EmptyElefanGrid"
  | "NoElefanScore"
  | "InconsistentBounds"
  | "InfiniteBound"
  | "NonFiniteStart"
  | "MeasurementsMismatch"
  | "InvalidBinSize"
  | "InvalidFrequency"
  | "InvalidLmin"
  | "NoMeasurements"
  | "InfiniteLength"
  | "LminAboveLengths"
  | "TooManyLengthClasses"
  | "LengthBelowLmin"
  | "PlusGroupNotMidLength"
  | "BinSizeBelowClassWidth"
  | "SingleLengthClass"
  | "NegativeMidLength"
  | "NonFiniteMidLength"
  | "DuplicateSampleDate"
  | "CatchIsVector"
  | "AggregatedCountsMissing"
  | "EmptySelection"
  | "PlusGroupAcrossSamples"
  | "MissingFirstAge"
  | "MissingFirstLength"
  | "MissingVbgfParameter"
  | "InvalidLookupTable"
  | "LookupTableUnsorted"
  | "MissingLengthNonMonotonic";

/**
 * The `Error` every function of parrotfish throws: `name` is `"ParrotfishError"`, `message`
 * the Rust message and `kind` what went wrong.
 */
export interface ParrotfishError extends Error {
  name: "ParrotfishError";
  kind: ParrotfishErrorKind;
  /**
   * For kind `"Csv"` only: the line of the file the error is on (1-based; 0 when unknown), as in
   * the message's `CSV line N:`.
   */
  line?: number;
}
"#;
