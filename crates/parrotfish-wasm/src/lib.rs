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
//! - `mEmpirical(method, inputs)` ([`mortality::m_empirical`]): TropFishR's `M_empirical`,
//!   natural mortality from empirical formulas.
//! - `catchCurve(data, par, options)` and `catchCurveAge(data, options)`
//!   ([`mortality::catch_curve`], [`mortality::catch_curve_age`]): `catchCurve`, total
//!   mortality from the catch curve of length and of age data (with the selection ogive).
//! - `zBevertonHolt(data, par, options)` and `zBevertonHoltAge(data, options)`
//!   ([`mortality::beverton_holt::z_beverton_holt`],
//!   [`mortality::beverton_holt::z_beverton_holt_age`]): `Z_BevertonHolt`, total mortality
//!   from the mean length or age.
//! - `powellWetherall(data, options)` ([`mortality::powell_wetherall::powell_wetherall`]):
//!   `powell_wetherall`, `Linf` and Z/K from the mean length above each length.
//! - `zCpue(cohort, age, CPUE, options)` ([`mortality::z_cpue::z_cpue`]): `Z_CPUE`, total
//!   mortality from catch per unit of effort by age.
//! - `selectOgive(sList, Lt, Lc)` ([`selectivity::select_ogive`]): `select_ogive`, the
//!   fraction of each length the gear retains.
//! - `select(param)` ([`selectivity::select`]): `select`, selectivity from a gillnet or
//!   covered codend experiment.
//! - `prodMod(data)` ([`production::prod_mod`]): `prod_mod`, Schaefer's and Fox's
//!   equilibrium surplus production models.
//! - `vpaAge(data, par, options)` and `vpaLength(data, par, options)` ([`vpa::vpa_age`],
//!   [`vpa::vpa_length`]): `VPA`, virtual population analysis and cohort analysis of age and
//!   of length data, with R's warnings and printed messages; with `landings`, the samples
//!   are raised to the landings first.
//! - `vpaBoot(lfq, boot, options)` ([`vpa::boot::vpa_boot`]): `VPA` with `boot`, the
//!   length-based VPA of each resample of a bootstrapped assessment.
//! - `lfqRaise(data, landings, options)` ([`vpa::raise::lfq_raise`]): `lfqRaise`, the sampled
//!   numbers of fish raised to the total landings.
//! - `predictModYpr(param, options)` and `predictModThompBell(param, options)`
//!   ([`prediction::predict_mod_ypr`], [`prediction::predict_mod_thomp_bell`]): `predict_mod`,
//!   Beverton and Holt's yield per recruit and Thompson and Bell's model.
//! - `predictModBoot(lfq, boot, options)` ([`prediction::boot::predict_mod_boot`]):
//!   `predict_mod` with `boot`, either model on each resample of a bootstrapped assessment.
//! - `lfqRestructure(lfq, { ma, addlSqrt })` ([`elefan::restructure::lfq_restructure`]):
//!   TropFishR's `lfqRestructure`.
//! - `lfqFitCurves(lfq, par, options)` ([`elefan::fit_curves::lfq_fit_curves`]): the score of a
//!   set of growth parameters (`lfqFitCurves`), with the curves' points for plotting.
//! - `elefanRsa(lfq, options)` ([`elefan::rsa::elefan_rsa`]): `ELEFAN`, the response surface
//!   analysis and K-scan, with a `progress` callback after each cell that can stop the fit.
//! - `elefanGa(lfq, options)` ([`elefan::ga::elefan_ga`]): `ELEFAN_GA`, with a `progress`
//!   callback that can stop the run, and a seed drawn when none is given; `drawSeed()`
//!   ([`elefan::ga::draw_seed`]) draws one the same way, for a caller that shows it first.
//! - `elefanSa(lfq, options)` ([`elefan::sa::elefan_sa`]): `ELEFAN_SA`, with a `progress`
//!   callback that can stop the run, and `performance.now()` as the clock of its time limit.
//!
//! - `elefanGaBoot(lfq, options)` and `bootSummary(boot, options)`
//!   ([`elefan::boot::elefan_ga_boot`], [`elefan::boot::boot_summary`]): `ELEFAN_GA_boot`, the
//!   bootstrapped `ELEFAN_GA`, with a `progress` callback that can stop the run and keep the
//!   fits so far, and its summary `bootSummary`.
//! - `elefanSaBoot(lfq, options)` ([`elefan::sa_boot::elefan_sa_boot`]): `ELEFAN_SA_boot`,
//!   the bootstrapped `ELEFAN_SA`, with a `progress` callback that can stop the run and keep
//!   the fits so far, and `performance.now()` as the clock of each resample's time limit.
//! - `lfqResample(lfq, options)` ([`lfq::resample::lfq_resample`]): `lfqResample`, the data
//!   resampled as the bootstrap does.
//! - `catchCurveBoot(lfq, boot, options)` ([`mortality::boot::catch_curve_boot`]):
//!   `catchCurve(boot = )`, the catch curve of each resample of a bootstrap.
//! - `mStochThen(boot, options)` ([`mortality::stoch_then::m_stoch_then`]): `MstochThen`,
//!   natural mortality of Then et al.'s growth-based model for each resample of a bootstrap.
//! - `bootUniSummary(x, options)` ([`boot::boot_uni_summary`]): `bootUniSummary`, the
//!   univariate summary of bootstrapped estimates.
//!
//! - `ElefanRsaRun`, `ElefanGaRun`, `ElefanSaRun`, `ElefanGaBootRun` and `ElefanSaBootRun`
//!   ([`elefan::rsa::RsaRun`], [`elefan::ga::GaRun`], [`elefan::sa::SaRun`],
//!   [`elefan::boot::GaBootRun`], [`elefan::sa_boot::SaBootRun`]): the fits a step at a time,
//!   for a worker that reads messages between steps (#59).
//!
//! The package also ships a Web Worker that runs the fits off the main thread, step by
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

pub mod boot;
mod convert;
pub mod elefan;
pub mod error;
pub mod growth;
pub mod lfq;
pub mod mortality;
pub mod prediction;
pub mod production;
pub mod selectivity;
pub mod vpa;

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

/** A method of `mEmpirical`, by TropFishR's name (R: `method`). */
export type EmpiricalMethod =
  | "AlversonCarney"
  | "Gislason"
  | "GundersonDygert"
  | "Hoenig"
  | "Lorenzen"
  | "Pauly_Linf"
  | "Pauly_Winf"
  | "PetersonWroblewski"
  | "RikhterEfanov"
  | "Roff"
  | "Then_growth"
  | "Then_tmax";

/**
 * The inputs of `mEmpirical`, by TropFishR's names (the arguments of `M_empirical`). Left out
 * or `null`: not given (R's `NULL`), which a method that needs it rejects; `NaN` is R's `NA`.
 */
export interface MEmpiricalInputs {
  /** `Linf`: the asymptotic total length, cm. */
  Linf?: number | null;
  /** `Winf`: the asymptotic wet weight, g. */
  Winf?: number | null;
  /** `K_l`: the growth coefficient of the VBGF for length, per year. */
  K_l?: number | null;
  /** `K_w`: the growth coefficient of the VBGF for weight, per year. */
  K_w?: number | null;
  /** `temp`: the mean annual surface temperature, degrees Celsius. */
  temp?: number | null;
  /** `tmax`: the oldest age observed, years. */
  tmax?: number | null;
  /** `tm50`: the age at which 50% of the population is mature, years. */
  tm50?: number | null;
  /** `GSI`: the gonadosomatic index. */
  GSI?: number | null;
  /** `Wdry`: the total dry weight, g. */
  Wdry?: number | null;
  /** `Wwet`: the total wet weight at mean length, g. */
  Wwet?: number | null;
  /** `Bl`: body lengths, cm, for Gislason's size-dependent estimates. */
  Bl?: number | Float64Array | readonly (number | null | undefined)[] | null;
  /** `schooling`: multiply Pauly's estimates by 0.8. Default `false`. */
  schooling?: boolean;
}

/** What `mEmpirical` returns without `"Gislason"`: R's one-column matrix `M`. */
export interface MEstimates {
  /** The row names, such as `"Pauly (1980) - Length Equation"`; `null` for the rows of duplicated methods. */
  names: (string | null)[];
  /** The estimates of M, per year; `NaN` where R's is `NA`. */
  M: Float64Array;
}

/** What `mEmpirical` returns with `"Gislason"`: R's data frame, M at each body length. */
export interface SizeDependentM {
  /** `Bl`: the body lengths, as given. */
  Bl: Float64Array;
  /** `Ml`: M at each body length, per year. */
  Ml: Float64Array;
}

/**
 * The catch of `catchCurve` and `catchCurveAge` (R: `catch`): a vector (one catch per class),
 * a `MatrixInput` (R's matrix: a row per class, a column per sample or year) or `{ columns }`
 * (R's data frame, a column each), which differs from a matrix only in the cumulative catch
 * curve with constant parameter system of age data.
 */
export type CatchCurveCatch =
  | Float64Array
  | readonly (number | null | undefined)[]
  | MatrixInput
  | { columns: readonly (Float64Array | readonly (number | null | undefined)[])[] };

/** Length-frequency data as `catchCurve` takes it (R's `param`): mid-lengths and a catch. */
export interface CatchCurveData {
  /** `midLengths`: the mid-lengths of the length classes. */
  midLengths: Float64Array | readonly (number | null | undefined)[];
  /** `catch`: one catch per length class, or a matrix of them. */
  catch: CatchCurveCatch;
}

/** Age composition data as `catchCurveAge` takes it (R's `param` with `age`). */
export interface CatchCurveAgeData {
  /** `age`: the ages, numbers or text (`"7+"`: R reads the text up to a `+`). */
  age: Float64Array | readonly (number | null | undefined)[] | readonly string[];
  /** `catch`: one catch per age, or a matrix (a row per age, a column per year). */
  catch: CatchCurveCatch;
}

/**
 * The growth parameters of `catchCurve`, by TropFishR's names (R: `param$par`). `Linf` and `K`
 * are required; `null` leaves a parameter out.
 */
export interface CatchCurvePar {
  /** `Linf`: the asymptotic length. */
  Linf: number | null;
  /** `K`: the growth coefficient, per year. */
  K: number | null;
  /** `t0`: the theoretical age at length 0. Default 0. */
  t0?: number | null;
  /** `C`: the amplitude of the seasonal oscillation. Default 0 (none). */
  C?: number | null;
  /** `ts`: the onset of the seasonal oscillation. Default 0. */
  ts?: number | null;
  /** Ignored, as by R's `catchCurve`, so that the `par` of an ELEFAN fit can be passed as it is. */
  tAnchor?: number | null;
  /** Ignored. */
  phiL?: number;
}

/** Options of `catchCurve` and `catchCurveAge`: the arguments of TropFishR's `catchCurve`. */
export interface CatchCurveOptions {
  /** `param$M`: natural mortality; each line's fishing mortality is then `Z - M`. */
  M?: number | null;
  /**
   * `catch_columns`: the columns of a catch matrix to use, counted from 1 as in R; several are
   * summed. Needed for a catch matrix of length data. Default none (R's `NA`).
   */
  catchColumns?: number | readonly number[] | null;
  /** `cumulative`: the cumulative catch curve. Default `false`. */
  cumulative?: boolean;
  /** `calc_ogive`: also estimate the selection ogive. Default `false`. */
  calcOgive?: boolean;
  /**
   * `reg_int`: the first and last point of the regression line, counted from 1 as in R (the
   * numbers R's plot shows), in either order; or an array of them, a line each (R's `reg_num`).
   */
  regInt?: readonly [number, number] | readonly (readonly [number, number])[] | null;
  /** `auto`: one line, from the point after the highest to the last above 0.2. Default `false`. */
  auto?: boolean;
  /** `binSize`: re-bin the length classes into classes this wide, from 0, first. Default none. */
  binSize?: number | null;
}

/** A regression line of the catch curve and the mortality it gives. */
export interface RegressionLine {
  /** `reg_int`: the points of the line, counted from 1 (more than two for `auto` on ties). */
  regInt: number[];
  /** `summary(lm)$coefficients[1]`: the intercept. */
  intercept: number;
  /** `summary(lm)$coefficients[2]`: the slope. */
  slope: number;
  /** `summary(lm)$coefficients[4]`: the slope's standard error. */
  seSlope: number;
  /** `summary(lm)$r.squared`. */
  rSquared: number;
  /** The residual degrees of freedom. */
  dfResidual: number;
  /** `Z`: total mortality, per year. */
  Z: number;
  /** `se`: the standard error of `Z`. */
  se: number;
  /** `confidenceInt`: the 95% confidence interval of `Z` (not times `K`, as in R). */
  confidenceInt: [number, number];
  /** `FM`: fishing mortality `Z - M`, with `M`; else `null`. */
  FM: number | null;
}

/** The selection ogive (`calcOgive`), from the points before the regression line. */
export interface SelectionOgive {
  /** `intercept`: the intercept of the last regression line. */
  intercept: number;
  /** `T1`: the intercept of the regression of `ln_1_S_1` on the ages. */
  T1: number;
  /** `T2`: the absolute value of its slope. */
  T2: number;
  /** `Sobs`: the observed selection of each point before the line. */
  Sobs: Float64Array;
  /** `ln_1_S_1`: `log(1/Sobs - 1)`, `NaN` where not finite. */
  ln_1_S_1: Float64Array;
  /** `Sest`: the estimated selection of each point. */
  Sest: Float64Array;
  /** `t50`: the age at first capture. */
  t50: number;
  /** `t75`. */
  t75: number;
  /** `t95`. */
  t95: number;
  /** `L50`: the length at first capture; `null` for age data (R has no growth parameters). */
  L50: number | null;
  /** `L75`; `null` for age data. */
  L75: number | null;
  /** `L95`; `null` for age data. */
  L95: number | null;
  /**
   * R's warning when the ogive could not be estimated (fewer than two classes for its
   * regression): the selection parameters are then `NaN`. Else `null`.
   */
  warning: string | null;
}

/** What `catchCurve` and `catchCurveAge` return. */
export interface CatchCurve {
  /** The points' x: R's `t_midL` or `ln_Linf_L` (ages: `tplusdt_2` or `classes.num`). */
  x: Float64Array;
  /** The points' y: R's `lnC_dt` or `lnC`. */
  y: Float64Array;
  /** The regression lines, in the order given. */
  lines: RegressionLine[];
  /** The selection ogive, with `calcOgive`; else `null`. */
  ogive: SelectionOgive | null;
  /** The re-binned classes and catch (a `Float64Array` if the catch was a vector), with `binSize`; else `null`. */
  rebinned: { midLengths: Float64Array; catch: Float64Array | Matrix } | null;
}

/**
 * The growth parameters of `zBevertonHolt` (R: `param$Linf` and `param$K`), both required;
 * `NaN` is R's `NA`. The others are ignored, so the `par` of an ELEFAN fit can be passed as it is.
 */
export interface ZBevertonHoltPar {
  /** `Linf`: the asymptotic length. */
  Linf: number;
  /** `K`: the growth coefficient, per year. */
  K: number;
  /** Ignored. */
  t0?: number | null;
  /** Ignored. */
  C?: number | null;
  /** Ignored. */
  ts?: number | null;
  /** Ignored. */
  tAnchor?: number | null;
  /** Ignored. */
  phiL?: number;
}

/** Options of `zBevertonHolt` and `zBevertonHoltAge`: the arguments of TropFishR's `Z_BevertonHolt`. */
export interface ZBevertonHoltOptions {
  /**
   * `Lprime_tprime`: the length (or age) from which all fish are fully exploited, as a
   * mid-length (or age); the mean starts at the class nearest it (the first on a tie).
   */
  LprimeTprime: number;
  /**
   * `catch_columns`: the columns of a catch matrix to use, counted from 1 as in R; several are
   * summed. Needed for a catch matrix; ignored for a vector. Default none (R's `NA`).
   */
  catchColumns?: number | readonly number[] | null;
}

/** What `zBevertonHolt` returns: the values TropFishR's `Z_BevertonHolt` adds to `param`. */
export interface ZBevertonHolt {
  /** `Lmean`: the mean length of the catch from the class nearest `LprimeTprime` on. */
  Lmean: number;
  /** `Lprime`: `LprimeTprime` less half the width of the first class. */
  Lprime: number;
  /** `Z`: total mortality, per year. */
  Z: number;
}

/** What `zBevertonHoltAge` returns. */
export interface ZBevertonHoltAge {
  /** `tmean`: the mean age of the catch from the age nearest `LprimeTprime` on. */
  tmean: number;
  /** `tprime`: `LprimeTprime` less half the step of the first age. */
  tprime: number;
  /** `Z`: total mortality, per year. */
  Z: number;
}

/** Options of `powellWetherall`: the arguments of TropFishR's `powell_wetherall`. */
export interface PowellWetherallOptions {
  /**
   * `reg_int`: the first and the last length class of the regression, counted from 1 as in R,
   * in either order; classes beyond the last are missing, and left out.
   */
  regInt: readonly [number, number];
  /**
   * `catch_columns`: the columns of a catch matrix to use, counted from 1 as in R; several are
   * summed. Without them a catch matrix of several columns throws. Default none (R's `NA`).
   */
  catchColumns?: number | readonly number[] | null;
}

/** What `powellWetherall` returns: the values TropFishR's `powell_wetherall` adds to `param`, and its line. */
export interface PowellWetherall {
  /** `Lmean_Lprime`: the mean length from each class on, less `Lprime`; `NaN` where missing. */
  Lmean_Lprime: Float64Array;
  /** `Lprime`: each mid-length less half the width of the first class. */
  Lprime: Float64Array;
  /** `Linf_est`: `-a/b`, from the line's intercept `a` and slope `b`. */
  Linf_est: number;
  /** `se_Linf`: its standard error. */
  se_Linf: number;
  /** `confidenceInt_Linf`: its 95% confidence interval. */
  confidenceInt_Linf: [number, number];
  /** `ZK`: Z/K, `-(1 + b)/b`. */
  ZK: number;
  /** `se_ZK`: its standard error, the slope's. */
  se_ZK: number;
  /** `confidenceInt_ZK`: its 95% confidence interval. */
  confidenceInt_ZK: [number, number];
  /** `summary(lm)$coefficients[1]`: the line's intercept. */
  intercept: number;
  /** `summary(lm)$coefficients[2]`: the line's slope. */
  slope: number;
  /** `summary(lm)$r.squared`. */
  rSquared: number;
  /** The residual degrees of freedom. */
  dfResidual: number;
}

/** Options of `zCpue`: the arguments of TropFishR's `Z_CPUE`, with its defaults. */
export interface ZCpueOptions {
  /** `method`: `"standard"` (the default), `"Heincke"` or `"RobsonChapman"`, case-sensitive as R's `switch()`. */
  method?: "standard" | "Heincke" | "RobsonChapman";
  /** `omit_age1`: leave out the first CPUE (Heincke's and Robson and Chapman's methods only). Default `false`. */
  omitAge1?: boolean;
}

/** A column of `Z_mat`: its name, as R's data frame has it, and its values, a row per age group but the last. */
export interface ZMatColumn {
  /** `"cohort"`, or a cohort label. */
  name: string;
  /** The cohort labels of the rows (the column `cohort`), or Z, `NaN` below the diagonal. */
  values: string[] | Float64Array;
}

/** What `zCpue` returns with the standard method: R's `Z_mat`. */
export interface ZCpueMatrix {
  /** R's data frame, its columns in R's order (an array: an object would put labels that are integers first): `cohort`, then Z per cohort from the second, named by its label. A label met twice overwrites its column, and a label `"cohort"` the cohort column (with Z), as in R. */
  Z_mat: ZMatColumn[];
}

/** What `zCpue` returns with Heincke's or Robson and Chapman's method. */
export interface ZCpueZ {
  /** Total mortality, per year. */
  Z: number;
}

/** What `zCpue` returns: `Z_mat` with the standard method, else `Z`. */
export type ZCpue = ZCpueMatrix | ZCpueZ;

/** A selection curve of `selectOgive`, by TropFishR's name (R: `s_list$selecType`). */
export type SelectionCurve = "knife_edge" | "trawl_ogive" | "lognormal" | "normal_fixed";

/**
 * The selectivity parameters of `selectOgive`: R's `s_list`, by R's names. Each curve reads
 * only its own; left out or `null` is missing from R's list, `NaN` is R's `NA`.
 */
export interface SelectivityList {
  /** `selecType`: the curve. */
  selecType: SelectionCurve;
  /** `Lc`: the length at first capture, `L50` when there is no `L50`. */
  Lc?: number | null;
  /** `L50`: the length at 50% retention (knife edge, trawl ogive). */
  L50?: number | null;
  /** `L75`: the length at 75% retention (trawl ogive). */
  L75?: number | null;
  /** `meshSizes`: the mesh sizes (gillnet curves). */
  meshSizes?: number | Float64Array | readonly (number | null | undefined)[] | null;
  /** `select_p1`: mu of the lognormal curve, the selection factor of the normal curve. */
  select_p1?: number | null;
  /** `select_p2`: sigma of either gillnet curve. */
  select_p2?: number | null;
  /** `tc`: ignored, as by R's `select_ogive`. */
  tc?: number | null;
}

/** The data of `prodMod`: R's `data`, `{ year, Y }` and `f` or `CPUE` or both (`NaN`, `null` or `undefined` is R's `NA`). */
export interface ProdModData {
  /** `year`: returned as it is. */
  year: Float64Array | readonly (number | null | undefined)[];
  /** `Y`: the catch in weight of each year. */
  Y: Float64Array | readonly (number | null | undefined)[];
  /** `f`: the fishing effort of each year. Without it, `Y/CPUE`. */
  f?: Float64Array | readonly (number | null | undefined)[] | null;
  /** `CPUE`: the catch per unit of effort of each year. Without it, `Y/f`. */
  CPUE?: Float64Array | readonly (number | null | undefined)[] | null;
}

/** What `prodMod` returns: TropFishR's list of class `prod_mod`, by R's names, without the plot. */
export interface ProdMod {
  /** `year`: `data$year`. */
  year: Float64Array;
  /** `Y`: `data$Y`. */
  Y: Float64Array;
  /** `f`: `data$f`, or `Y/CPUE`. */
  f: Float64Array;
  /** `CPUE`: `data$CPUE`, or `Y/f`. */
  CPUE: Float64Array;
  /** `Schaefer_lm`: `[a, b]` of `lm(CPUE ~ f)`, read from `summary(lm)$coefficients` (`b` the intercept's standard error when the slope cannot be estimated). */
  Schaefer_lm: [number, number];
  /** `Fox_lm`: `[a, b]` of `lm(log(CPUE) ~ f)`, read as `Schaefer_lm`. */
  Fox_lm: [number, number];
  /** `Schaefer_MSY`: `-0.25 a^2/b`. */
  Schaefer_MSY: number;
  /** `Schaefer_fMSY`: `-0.5 a/b`. */
  Schaefer_fMSY: number;
  /** `Schaefer_Bv`: Schaefer's `a`, the CPUE at no effort. */
  Schaefer_Bv: number;
  /** `ln_CPUE`: `log(CPUE)`, `NaN` for a negative CPUE. */
  ln_CPUE: Float64Array;
  /** `Fox_MSY`: `-(1/b) exp(a - 1)`. */
  Fox_MSY: number;
  /** `Fox_fMSY`: `-1/b`. */
  Fox_fMSY: number;
  /** `Fox_Bv`: `exp(a)` of Fox's `a`, the CPUE at no effort. */
  Fox_Bv: number;
}

/** The experiment of `select` (R: `param$type`). */
export type SelectType = "gillnet" | "trawl_net";

/** The parameters of `select`: R's `param`, by R's names (`catchPerNet` for `CatchPerNet_mat`). */
export interface SelectParam {
  /** `midLengths`: numbers, or strings read up to a `+`. Left out or `null` is R's `NULL`, which R stops on. */
  midLengths?: Float64Array | readonly (number | null | undefined)[] | readonly string[] | null;
  /** `type`: the experiment, case-sensitive. Left out or `null` is R's `NULL`, which R stops on. */
  type?: SelectType | null;
  /** `CatchPerNet_mat`: a row per length class, a column per net (gillnets: net 1 and net 2; trawl nets: the cover and the codend); further columns are not used. */
  catchPerNet: MatrixInput;
  /** `meshSizes`: in the order of the columns. Gillnets read the first two, trawl nets the second. */
  meshSizes?: Float64Array | readonly (number | null | undefined)[] | null;
}

/** What `select` returns for gillnets: what TropFishR's `select` adds to `param`. */
export interface SelectGillnet {
  /** `param$type`. */
  type: "gillnet";
  /** `classes.num`: the mid-lengths as numbers. */
  classesNum: Float64Array;
  /** `SNet1`: the selection curve of net 1 at each length. */
  SNet1: Float64Array;
  /** `SNet2`: the selection curve of net 2. */
  SNet2: Float64Array;
  /** `lnNet2_Net1`: `log(net 2 / net 1)`, `NaN` where either catch is 0. */
  lnNet2_Net1: Float64Array;
  /** `linear_mod`: `[intercept, slope]` of `lm(lnNet2_Net1 ~ classes.num)` (R returns the model). */
  linearMod: [number, number];
  /** `LmNet1`: the optimum length of net 1. */
  LmNet1: number;
  /** `LmNet2`: the optimum length of net 2. */
  LmNet2: number;
  /** `SF`: the selection factor, `-2a / (b (m1 + m2))`. */
  SF: number;
  /** `stand.dev`: the common spread, `NaN` when its square is negative. */
  standDev: number;
}

/** What `select` returns for trawl nets: what TropFishR's `select` adds to `param`. */
export interface SelectTrawlNet {
  /** `param$type`. */
  type: "trawl_net";
  /** `classes.num`: the mid-lengths as numbers. */
  classesNum: Float64Array;
  /** `SLobs`: the fraction retained in the codend. */
  SLobs: Float64Array;
  /** `SLest`: the fitted logistic curve. */
  SLest: Float64Array;
  /** `lnSL`: `log(1/SLobs - 1)`, `NaN` from the first length retained in full on, and where infinite. */
  lnSL: Float64Array;
  /** `linear_mod`: `[intercept, slope]` of `lm(lnSL ~ classes.num)` (R returns the model). */
  linearMod: [number, number];
  /** `S1`: the intercept. */
  S1: number;
  /** `S2`: `abs()` of the slope. */
  S2: number;
  /** `L25`: `(S1 - log(3)) / S2`. */
  L25: number;
  /** `L50`: `S1 / S2`. */
  L50: number;
  /** `L75`: `(S1 + log(3)) / S2`. */
  L75: number;
  /** `SF`: the selection factor, `L50` over the codend's mesh size. */
  SF: number;
}

/** What `select` returns: by `type`. */
export type Select = SelectGillnet | SelectTrawlNet;

/**
 * The parameters of `vpaAge` and `vpaLength` (R: `param$par`, or `param`), by TropFishR's
 * names. Left out or `null` is R's `NULL`: VPA stops without `M`, `a` and `b` (for age data
 * too), the length-based VPA without `Linf` and `K`. `NaN` is R's `NA`.
 */
export interface VpaPar {
  /** `M`: natural mortality, per year; one per class, or one for all (else the first, with R's message). */
  M?: number | Float64Array | readonly (number | null | undefined)[] | null;
  /** `a`: the length-weight relationship `W = a L^b`, in kg (or g with `LWUnit: "g"`). */
  a?: number | null;
  /** `b`: the length-weight relationship's exponent. */
  b?: number | null;
  /** `Linf`: the asymptotic length (length data; read but not used for age data). */
  Linf?: number | null;
  /** `K`: the growth coefficient, per year (length data; read but not used for age data). */
  K?: number | null;
  /** Ignored: R reads it but does not use it. */
  t0?: number | null;
  /** Ignored, as `t0`. */
  C?: number | null;
  /** Ignored, as `t0`. */
  ts?: number | null;
  /** Ignored, so that the `par` of an ELEFAN fit can be passed as it is. */
  tAnchor?: number | null;
  /** Ignored. */
  phiL?: number;
}

/**
 * One value per sample or year (R: `landings`, `sampleWeight`), in kg: a number (one value), a
 * vector (R's unnamed vector), or an object of numbers by name (R's named vector, such as
 * `{ "2016": 240000 }`). Raising by year, named values are matched to the years by name and
 * unnamed ones taken in the order of the years; by sample the names are ignored, as in R, and
 * the values taken in the order JavaScript lists the keys (whole numbers first, ascending):
 * pass an array there. `null` and `undefined` values are missing (R's `NA`).
 */
export type PerGroup =
  | number
  | Float64Array
  | readonly (number | null | undefined)[]
  | Readonly<Record<string, number | null | undefined>>;

/**
 * Length-frequency data as `lfqRaise` and `vpaLength` take it (R's `lfq` list): mid-lengths, a
 * catch and, optionally, the sampling dates.
 */
export interface LfqRaiseData extends CatchCurveData {
  /**
   * `dates`: the sampling date of each column of the catch, as `YYYY-MM-DD`. They name the
   * samples and give the years; unless there is one per sample they are not used, as in R.
   * Left out or `null` is R's `NULL`.
   */
  dates?: readonly string[] | null;
}

/** Options of `lfqRaise`: the arguments of TropFishR's `lfqRaise`, with its defaults. */
export interface LfqRaiseOptions {
  /**
   * `sampleWeight`: the measured weight of the samples in kg, one value per sample or year.
   * Default `null` (R's `NULL`): estimated from `a` and `b`, the sum of `catch * a * midLengths^b`.
   */
  sampleWeight?: PerGroup | null;
  /**
   * `by`: raise each sample (column of the catch) by itself, or all the samples of a year with
   * one factor. Default `"sample"`.
   */
  by?: "sample" | "year";
  /** `a`: the length-weight relationship `W = a L^b`, used only to estimate the sample weights. */
  a?: number | null;
  /** `b`: the length-weight relationship's exponent. */
  b?: number | null;
  /** `LW_unit`: the unit of the weight in the length-weight relationship. Default `"kg"`. */
  LWUnit?: "kg" | "g";
}

/** The raising table (R: `lfq$raising`, a data frame): one value per sample or year. */
export interface Raising {
  /** What the rows are: the name of R's first column. */
  by: "sample" | "year";
  /**
   * R's first column: the samples' dates (`YYYY-MM-DD`; their numbers `"1"`, `"2"`, ... when
   * the data has no date for each sample), or the years, sorted.
   */
  group: string[];
  /** `landings`, kg. */
  landings: Float64Array;
  /** `sampleWeight`: the weight of the sample(s), kg, measured or estimated. */
  sampleWeight: Float64Array;
  /** `estimated`: whether the sample weights were estimated (R's column repeats it in every row). */
  estimated: boolean;
  /** `factor`: `landings / sampleWeight`; 0 where the sample has no weight. */
  factor: Float64Array;
}

/** What `lfqRaise` returns: the raised catch and the raising table. */
export interface Raised {
  /**
   * `catch`, raised to numbers of fish: a `Float64Array` for a catch vector, else a `Matrix`
   * (a row per length class, a column per sample); NaN where missing.
   */
  catch: Float64Array | Matrix;
  /** `raising`: the landings, sample weights and raising factors. */
  raising: Raising;
}

/** Options of `vpaAge` and `vpaLength`: the arguments of TropFishR's `VPA`, with its defaults. */
export interface VpaOptions {
  /**
   * `catch_columns`: the columns of a catch matrix to use, counted from 1 as in R; several are
   * summed. Needed for a catch matrix of length data; for age data, without them a matrix is
   * followed as the real cohort on its diagonal. Default none (R's `NA`).
   */
  catchColumns?: number | readonly number[] | null;
  /**
   * `catch_unit`, as R spells it: `null` (R's `NA`, numbers, with R's warning), `"'000"`
   * (thousands), `"'000000"` (millions), or for length data the catch in weight of each class,
   * `"kg"` or `"tons"`; R's other spellings too. Default `null`.
   */
  catchUnit?: string | null;
  /** `catch_corFac`: a raising factor for the catch. Default none. */
  catchCorFac?: number | null;
  /** `terminalF`: the fishing mortality of the last class, above 0. Wins over `terminalE`. */
  terminalF?: number | null;
  /** `terminalE`: the exploitation rate of the last class, between 0 and 1. */
  terminalE?: number | null;
  /** `analysis_type`: the VPA, or the cohort analysis (Pope's for ages, Jones' for lengths). Default `"VPA"`. */
  analysisType?: "VPA" | "CA";
  /** `algorithm`: R's `optimise()` (`"new"`, the default) or Sparre and Venema's trial and error. */
  algorithm?: "new" | "old";
  /** `plus_group`: the last class is a plus group. Default `true`. */
  plusGroup?: boolean;
  /** `LW_unit`: the unit of the weight in the length-weight relationship. Default `"kg"`. */
  LWUnit?: "kg" | "g";
  /**
   * `landings` (length data only: `vpaAge` throws, as R stops): the total landings of the stock
   * in kg, one value per sample or year. The catch is then the sampled numbers of fish, raised
   * to the landings as `lfqRaise` does, with `par`'s `a` and `b` unless `sampleWeight` is given;
   * `catchUnit` has to be `null`. A raised catch matrix with a date per column is summed per
   * year: one year gives a catch vector (no `catchColumns`), several a column per year, sorted.
   * Default `null` (R's `NULL`): no raising.
   */
  landings?: PerGroup | null;
  /** `sampleWeight`: with `landings`, the measured weight of the samples in kg. Default `null`: estimated. */
  sampleWeight?: PerGroup | null;
  /** `raiseBy`: with `landings`, one raising factor per sample or per year. Default `"sample"`. */
  raiseBy?: "sample" | "year";
}

/**
 * What `vpaAge` and `vpaLength` return: the outputs TropFishR's `VPA` adds to `param`, one
 * value per class, by R's names, and R's warnings and printed messages.
 */
export interface Vpa {
  /** `classes.num`: the ages or mid-lengths as numbers (the text up to a `+`). */
  classesNum: Float64Array;
  /** `catch.cohort` (age data): the catch used, before `catchCorFac` and `catchUnit`; `null` for length data. */
  catchCohort: Float64Array | null;
  /** `catch_numbers`: the catch in numbers. */
  catch_numbers: Float64Array;
  /** `FM_calc`: the fishing mortality, per year. */
  FM_calc: Float64Array;
  /** `Z`: total mortality, `M + FM_calc`. */
  Z: Float64Array;
  /** `survivors_L1`: the numbers entering each class. */
  survivors_L1: Float64Array;
  /** `survivors_L2`: the numbers leaving each class (0 for the last). */
  survivors_L2: Float64Array;
  /** `annualMeanNr`: the mean number in each class over the year. */
  annualMeanNr: Float64Array;
  /** `natLoss`: the numbers dying of natural causes. */
  natLoss: Float64Array;
  /** `meanBodyWeight`: the mean body weight, kg (length data; else `null`). */
  meanBodyWeight: Float64Array | null;
  /** `meanBiomassTon`: the mean biomass, tonnes (length data; else `null`). */
  meanBiomassTon: Float64Array | null;
  /** `yieldTon`: the yield, tonnes (length data; else `null`). */
  yieldTon: Float64Array | null;
  /** `raising`: with `landings`, the raising table; else `null`. */
  raising: Raising | null;
  /** R's warnings, word for word and in R's order. */
  warnings: string[];
  /** What R prints (`writeLines`), word for word and in R's order; two have two lines. */
  messages: string[];
}

/** Options of `vpaBoot`: the arguments of TropFishR's `VPA` with `boot`, with its defaults. */
export interface VpaBootOptions {
  /** `natMort`: the natural mortality of each resample, the name of a `bootRaw` column (R's) or a value per resample. Required, as R stops without it. */
  natMort?: string | Float64Array | readonly (number | null | undefined)[] | null;
  /** The fishing mortality of each resample, its terminal F. Default `null`: `bootRaw.FM`, as R reads it. */
  FM?: Float64Array | readonly (number | null | undefined)[] | null;
  /** `a` of the length-weight relationship `W = a L^b` (R: `param$par$a` or `param$a`), in kg (or g with `LWUnit: "g"`). Required, as R stops without it. */
  a?: number | null;
  /** `b` of the length-weight relationship. Required, as `a`. */
  b?: number | null;
  /** `catch_unit`, as `vpaLength`'s. Default `null` (R's `NA`): numbers of fish, without R's warning. */
  catchUnit?: string | null;
  /** `catch_corFac`: a raising factor for every sample, or one per sample of the selected years. Default `null` (R's `NA`): none. */
  catchCorFac?: number | Float64Array | readonly (number | null | undefined)[] | null;
  /** `LW_unit`: the unit of the weight in the length-weight relationship. Default `"kg"`. */
  LWUnit?: "kg" | "g";
  /** `landings`, as `vpaLength`'s: every resample is raised to the landings before its years are selected and summed; `catchUnit` has to be `null`. Default `null`. */
  landings?: PerGroup | null;
  /** `sampleWeight`: with `landings`, the measured weight of the samples in kg. Default `null`: estimated from each resample. */
  sampleWeight?: PerGroup | null;
  /** `raiseBy`: with `landings`, one raising factor per sample or per year. Default `"sample"`. */
  raiseBy?: "sample" | "year";
  /** `analysis_type`: the VPA, or Jones' length-based cohort analysis. Default `"VPA"`. */
  analysisType?: "VPA" | "CA";
  /** `algorithm`: R's `optimise()` (`"new"`, the default) or Sparre and Venema's trial and error. */
  algorithm?: "new" | "old";
  /** `yearSel`: the years of the samples to use. Default `null` (R's `NA`): every sample. */
  yearSel?: number | Float64Array | readonly number[] | null;
  /** `yearCombine`: sum the catches of several years. Default `false`: data of several years throws, as R stops. */
  yearCombine?: boolean;
  /** `binSize`: re-bin each resample. Default `null` (R's `NA`). */
  binSize?: number | null;
  /** `CI`: the confidence level of the intervals, in percent. Default 95. */
  CI?: number;
}

/** Why `vpaBoot` skipped a resample, R's text. */
export type VpaSkip = "M not available" | "FM not available or <= 0" | "VPA failed";

/** The fishing mortality at length of one resample of `vpaBoot` (an element of R's `misc$FMvecVPA`). */
export interface FmVecVpa {
  /** The length classes of the resample's VPA, the last one its plus group. */
  midLengths: Float64Array;
  /** `FM_calc` of each class, per year. */
  FM: Float64Array;
}

/** What `vpaBoot` returns: what TropFishR's `VPA(boot = )` adds to the boot object, and R's warnings. */
export interface VpaBoot {
  /** `bootRaw$N`: each resample's stock numbers, the sum of its `annualMeanNr`; `NaN` where skipped. */
  N: Float64Array;
  /** `bootRaw$B`: each resample's stock biomass in tonnes, the sum of its `meanBiomassTon`; `NaN` where skipped. */
  B: Float64Array;
  /** `maxDen` of `N` and `B`: the mode of the kernel density. */
  maxDen: Record<"N" | "B", number>;
  /** `median`. */
  median: Record<"N" | "B", number>;
  /** `CI`: `[lo, up]`. */
  CI: Record<"N" | "B", [number, number]>;
  /** `misc$FMvecVPA`: each resample's fishing mortality at length; `null` where skipped. */
  FMvecVPA: (FmVecVpa | null)[];
  /** Whether each resample's last class became a plus group at its `Linf`; `null` when skipped before its data was made. */
  plusGroup: (boolean | null)[];
  /** Why each resample was skipped (R warns how many), or `null`. */
  skip: (VpaSkip | null)[];
  /** Whether the catch has counts that are not whole numbers (R warns). */
  nonIntegerCatch: boolean;
  /** R's warnings, word for word and in R's order: `checkSampledLfq`'s, each resample's `VPA` warnings, the skipped resamples. */
  warnings: string[];
}

/** Options of `predictModBoot`: the arguments of TropFishR's `predict_mod` with `boot`, and the elements of `param` it reads, with R's defaults. */
export interface PredictModBootOptions {
  /** `type`: the prediction model. Required. */
  type: "ypr" | "ThompBell";
  /** `FM_change`: the fishing mortalities. Required, as R stops without it. */
  FMChange?: NumberOrValues | null;
  /** `natMort`: the natural mortality of each resample, the name of a `bootRaw` column (R's) or a value per resample. Required, as R stops without it. */
  natMort?: string | Float64Array | readonly (number | null | undefined)[] | null;
  /** `bootSel`: the selection of each resample, the ogive of `bootRaw`'s `L50` and `L75` with its `FM` (`"catchCurve"`, the default), or `boot.FMvecVPA` (`"VPA"`, Thompson and Bell only). R's prefixes too. */
  bootSel?: "catchCurve" | "VPA";
  /** `a` of the length-weight relationship `W = a L^b` (R: `param$par$a` or `param$a`), in kg (or g with `LWUnit: "g"`). Thompson and Bell needs it. */
  a?: number | null;
  /** `b` of the length-weight relationship. */
  b?: number | null;
  /** `Lmat`: with `wmat`, Thompson and Bell's spawning stock biomass, the SPR and `F04`. */
  Lmat?: number | null;
  /** `wmat`: the width of the maturity ogive. */
  wmat?: number | null;
  /** `Lr`: the length at recruitment; ypr needs it or `tr`. */
  Lr?: number | null;
  /** `tr`: the age at recruitment. */
  tr?: number | null;
  /** `stock_size_1`: the number in the first class, for Thompson and Bell. Default (`null`, `NaN`): 1000. */
  stockSize1?: number | null;
  /** `age_unit`. Default `"year"`. */
  ageUnit?: "year" | "month";
  /** `plus_group`, counted from 1 as R's row index. */
  plusGroup?: number | null;
  /** `LW_unit`. Default `"kg"`. */
  LWUnit?: "kg" | "g";
  /** `binSize`: the mid-lengths of `lfqModify(lfq, { binSize })` instead of `lfq`'s (not with `"VPA"`). Default `null` (R's `NA`). */
  binSize?: number | null;
  /** `CI`: the confidence level of the intervals, in percent. Default 95. */
  CI?: number;
}

/** Why `predictModBoot` skipped a resample, R's text. */
export type PredictModBootSkip =
  | "FM not available or <= 0"
  | "M not available"
  | "prediction model failed"
  | "selectivity not available or invalid"
  | "VPA estimates not available";

/** The names of the columns `predictModBoot` adds to `bootRaw`. */
export type PredictModBootColumn = "SPR" | "F01" | "Fmax" | "F05" | "F04" | "FF01" | "FFmax" | "FF05" | "FF04";

/** What `predictModBoot` returns: what TropFishR's `predict_mod(boot = )` adds to the boot object (the `bootRaw` columns, their `maxDen`, `median` and `CI`, and `misc`), and R's warnings. */
export interface PredictModBoot {
  /** `bootRaw$SPR`: each resample's spawning potential ratio at its current fishing mortality; Thompson and Bell with `Lmat` and `wmat` only. */
  SPR?: Float64Array;
  /** `bootRaw$F01`; `NaN` where skipped. */
  F01: Float64Array;
  Fmax: Float64Array;
  /** `NaN` for ypr without `a` and `b`. */
  F05: Float64Array;
  /** As `SPR`. */
  F04?: Float64Array;
  /** `FMcurr / F01`. */
  FF01: Float64Array;
  FFmax: Float64Array;
  FF05: Float64Array;
  /** As `SPR`. */
  FF04?: Float64Array;
  /** The names of the added columns, in R's order. */
  columns: PredictModBootColumn[];
  /** `maxDen` of each added column: the mode of the kernel density. */
  maxDen: Partial<Record<PredictModBootColumn, number>>;
  /** `median`. */
  median: Partial<Record<PredictModBootColumn, number>>;
  /** `CI`: `[lo, up]`. */
  CI: Partial<Record<PredictModBootColumn, [number, number]>>;
  /** Each resample's current fishing mortality (its `FM`, or the largest finite fishing mortality at length of its VPA); `NaN` when skipped before it was set. */
  FMcurr: Float64Array;
  /** Why each resample was skipped (R warns how many), or `null`. */
  skip: (PredictModBootSkip | null)[];
  /** `misc$FM_change`: the fishing mortalities of the last resample not skipped; `null` (R's `NULL`) when every one was. */
  FM_change: Float64Array | null;
  /** `misc$totY`: each resample's yield at each fishing mortality; `null` where skipped. */
  totY: (Float64Array | null)[];
  /** `misc$meanB`: each resample's biomass at each fishing mortality; `null` where skipped. */
  meanB: (Float64Array | null)[];
  /** `misc$predType`. */
  predType: "ypr" | "ThompBell";
  /** R's warnings, word for word and in R's order: `approx()`'s collapsed ties, the skipped resamples. */
  warnings: string[];
}

/** Options of `mStochThen`: the arguments of TropFishR's `MstochThen`, with its defaults. */
export interface MStochThenOptions {
  /** `resid`: multiply each M by `exp()` of a residual drawn from those of the fit. Default `false`. */
  resid?: boolean;
  /** `seed`: resample `x` (from 1) uses `set.seed(seed + x)`. Default `null` (R's `NULL`): the resamples' own seeds, `boot.seed`. */
  seed?: number | null;
  /** `CI`: the confidence level of the interval, in percent. Default 95. */
  CI?: number;
}

/** What `mStochThen` returns: what TropFishR's `MstochThen` adds to the boot object. */
export interface MStochThen {
  /** `bootRaw$M_Then`: each resample's natural mortality; `NaN` where its `Linf` or `K` is. */
  M_Then: Float64Array;
  /** `maxDen` of `M_Then`: the mode of the kernel density. */
  maxDen: Record<"M_Then", number>;
  /** `median`. */
  median: Record<"M_Then", number>;
  /** `CI`: `[lo, up]`. */
  CI: Record<"M_Then", [number, number]>;
}

/** Options of `elefanGaBoot`: the arguments of TropFishR's `ELEFAN_GA_boot`, with its defaults. */
export interface ElefanGaBootOptions extends Omit<ElefanGaOptions, "progress"> {
  /** `popSize`: default 60. */
  popSize?: number;
  /** `maxiter`: default 50. */
  maxiter?: number;
  /** `run`: default 10. */
  run?: number;
  /** `pmutation`: default 0.2. */
  pmutation?: number;
  /** `nresamp`: the number of resamples. Default 200. */
  nresamp?: number;
  /** `bin_size`: re-bin each resample with `lfqModify` before its fit. Default `null` (R's `NA`; `NaN` is too): no re-binning. */
  binSize?: number | null;
  /**
   * `seed`: resample `x` uses `set.seed(seed + x)`; a whole number from -2147483648 to
   * 2147483647. Default: drawn with `crypto.getRandomValues`, and reported as `baseSeed`.
   */
  seed?: number | null;
  /** Called with each generation of each resample, and each resample's fit; can stop the run (R's `outfile` can only watch). */
  progress?: GaBootProgressCallback | null;
}

/** A generation of a resample's genetic algorithm, as `progress` sees it. */
export interface GaBootGenerationProgress extends GaProgress {
  kind: "generation";
  /** The resample, from 1 (R's `x`). */
  resample: number;
  /** `nresamp`. */
  nresamp: number;
}

/** One resample's fit: a row of `bootRaw`, with its seed, score and run. */
export interface BootFit {
  Linf: number;
  K: number;
  tAnchor: number;
  /** `C`; 0 when not seasonalised. */
  C: number;
  /** `ts`; 0 when not seasonalised. */
  ts: number;
  phiL: number;
  agemax: number;
  /** Its seed, `seed + x`. */
  seed: number;
  /** Its score, unrounded. */
  RnMax: number;
  ncohort: number;
  /** The generations its genetic algorithm ran. */
  iter: number;
  /** Why its genetic algorithm stopped. */
  stop: Exclude<GaStop, "cancelled">;
}

/** A resample is done (where R writes "resamp x completed" to its `outfile`), as `progress` sees it. */
export interface GaBootResampleProgress {
  kind: "resample";
  /** The resample, from 1. */
  resample: number;
  /** `nresamp`. */
  nresamp: number;
  /** Its fit. */
  fit: BootFit;
}

/** What `elefanGaBoot`'s `progress` gets, and `ElefanGaBootRun.step()` returns. */
export type GaBootProgress = GaBootGenerationProgress | GaBootResampleProgress;

/**
 * Called after each generation and each resample. Returning `false` (exactly) stops the run
 * there, with the fits so far (`cancelled` is `true`); anything else goes on. An exception
 * stops the run and is rethrown.
 */
export type GaBootProgressCallback = (progress: GaBootProgress) => boolean | void;

/** `bootRaw`: an estimate per resample. A type, not an interface, so that it is a `BootObject`'s. */
export type GaBootRaw = {
  Linf: Float64Array;
  K: Float64Array;
  tAnchor: Float64Array;
  /** When seasonalised. */
  C?: Float64Array;
  /** When seasonalised. */
  ts?: Float64Array;
  phiL: Float64Array;
  agemax: Float64Array;
};

/**
 * What `elefanGaBoot` returns: TropFishR's `ELEFAN_GA_boot` fits (its `bootRaw`, `seed` and
 * `Rn_max`) without their summary (`bootSummary`), and the run, which R does not return.
 * The keys of the Python API's `fit_ga_boot`, in camelCase.
 */
export interface GaBoot {
  /** `bootRaw`: the estimates of each resample. */
  bootRaw: GaBootRaw;
  /** `seed`: each resample's seed, `seed + x`. */
  seed: Float64Array;
  /** `Rn_max`: each fit's score, unrounded (`bootSummary` rounds it to 3 decimals, as R returns it). */
  RnMax: Float64Array;
  /** Whether `C` and `ts` were fitted. */
  seasonalised: boolean;
  /** The seed given, or the one drawn. */
  baseSeed: number;
  /** Whether the run stopped before its last resample. */
  cancelled: boolean;
  /** Each fit's `ncohort`. */
  ncohort: Float64Array;
  /** The generations each resample's genetic algorithm ran. */
  iter: Float64Array;
  /** Why each resample's genetic algorithm stopped. */
  stop: Exclude<GaStop, "cancelled">[];
}

/**
 * Options of `elefanSaBoot`: the arguments of TropFishR's `ELEFAN_SA_boot`, with its defaults:
 * `elefanSa`'s (`saTime` is per resample) but `nbStopImprovement` and GenSA's `seed`, which
 * `ELEFAN_SA_boot` does not have.
 */
export interface ElefanSaBootOptions extends Omit<ElefanSaOptions, "nbStopImprovement" | "seed" | "progress"> {
  /** `nresamp`: the number of resamples. Default 200. */
  nresamp?: number;
  /**
   * `seed`: resample `x` uses `set.seed(seed + x)`; a whole number from -2147483648 to
   * 2147483647. GenSA's own generator is always seeded as R's is. Default: drawn with
   * `crypto.getRandomValues`, and reported as `baseSeed`.
   */
  seed?: number | null;
  /** Called with each temperature step of each resample, and each resample's fit; can stop the run (R's `outfile` can only watch). */
  progress?: SaBootProgressCallback | null;
}

/** A temperature step of a resample's annealing, as `progress` sees it. */
export interface SaBootIterationProgress extends SaProgress {
  kind: "iteration";
  /** The resample, from 1 (R's `x`). */
  resample: number;
  /** `nresamp`. */
  nresamp: number;
}

/** One resample's fit: a row of `bootRaw`, with its seed, score and annealing. */
export interface SaBootFit {
  Linf: number;
  K: number;
  tAnchor: number;
  /** `C`; 0 when not seasonalised. */
  C: number;
  /** `ts`; 0 when not seasonalised. */
  ts: number;
  phiL: number;
  agemax: number;
  /** Its seed, `seed + x`. */
  seed: number;
  /** Its score, unrounded. */
  RnMax: number;
  ncohort: number;
  /** The evaluations of the score in its annealing. */
  evaluations: number;
  /** GenSA's step when its annealing stopped. */
  iter: number;
  /** Why its annealing stopped. */
  stop: Exclude<SaStop, "nbStopImprovement" | "cancelled">;
}

/** A resample is done (where R writes "resamp x completed" to its `outfile`), as `progress` sees it. */
export interface SaBootResampleProgress {
  kind: "resample";
  /** The resample, from 1. */
  resample: number;
  /** `nresamp`. */
  nresamp: number;
  /** Its fit. */
  fit: SaBootFit;
}

/** What `elefanSaBoot`'s `progress` gets, and `ElefanSaBootRun.step()` returns. */
export type SaBootProgress = SaBootIterationProgress | SaBootResampleProgress;

/**
 * Called after each temperature step (but the one that ends a resample's annealing) and each
 * resample. Returning `false` (exactly) stops the run there, with the fits so far (`cancelled`
 * is `true`); anything else goes on. An exception stops the run and is rethrown.
 */
export type SaBootProgressCallback = (progress: SaBootProgress) => boolean | void;

/**
 * What `elefanSaBoot` returns: TropFishR's `ELEFAN_SA_boot` fits (its `bootRaw`, `seed` and
 * `Rn_max`) without their summary (`bootSummary`), and the runs, which R does not return.
 * The keys of the Python API's `fit_sa_boot`, in camelCase.
 */
export interface SaBoot {
  /** `bootRaw`: the estimates of each resample. */
  bootRaw: GaBootRaw;
  /** `seed`: each resample's seed, `seed + x`. */
  seed: Float64Array;
  /** `Rn_max`: each fit's score, unrounded (`bootSummary` rounds it to 3 decimals, as R returns it). */
  RnMax: Float64Array;
  /** Whether `C` and `ts` were fitted. */
  seasonalised: boolean;
  /** The seed given, or the one drawn. */
  baseSeed: number;
  /** Whether the run stopped before its last resample. */
  cancelled: boolean;
  /** Each fit's `ncohort`. */
  ncohort: Float64Array;
  /** The evaluations of the score in each resample's annealing. */
  evaluations: Float64Array;
  /** GenSA's step when each resample's annealing stopped. */
  iter: Float64Array;
  /** Why each resample's annealing stopped. */
  stop: Exclude<SaStop, "nbStopImprovement" | "cancelled">[];
}

/** A boot object, as the bootstrap functions take it: what `elefanGaBoot` or `elefanSaBoot` returns, or its parts. */
export interface BootObject {
  /** The estimates of each resample, a column each; `NaN`, `null` or `undefined` is R's `NA`. */
  bootRaw?: { readonly [column: string]: Float64Array | readonly (number | null | undefined)[] | undefined };
  /** Each resample's seed (`catchCurveBoot`, `lfqResample`). */
  seed?: Float64Array | readonly number[];
  /** Each resample's score (`bootSummary`). */
  RnMax?: Float64Array | readonly (number | null | undefined)[];
  /** R's `misc$FMvecVPA`, each resample's fishing mortality at length as `vpaBoot` returns it, `null` where it has none (`predictModBoot` with `bootSel: "VPA"`). */
  FMvecVPA?: readonly ({
    midLengths: Float64Array | readonly (number | null | undefined)[];
    FM: Float64Array | readonly (number | null | undefined)[];
  } | null)[] | null;
}

/** Options of `bootSummary`: its arguments, with `ELEFAN_GA_boot`'s defaults. */
export interface BootSummaryOptions {
  /** `CI`: the confidence level of the intervals, in percent. Default 95. */
  CI?: number;
  /** `agemax`: the one given to `elefanGaBoot` or `elefanSaBoot`. Default `null` (R's `NULL`): from `K`. */
  agemax?: number | null;
}

/** The multivariate kernel density of the estimates, at each resample. */
export interface BootDensity {
  /** The bandwidth matrix, `ks::Hpi(x, nstage = 1)`. */
  H: Matrix;
  /** The density at each resample. */
  estimate: Float64Array;
  /** The resample of `maxDen`, from 0. */
  maxIndex: number;
  /** Whether each resample is in the multivariate confidence region. */
  inCi: boolean[];
}

/**
 * What `bootSummary` returns: TropFishR's summary of an `ELEFAN_GA_boot` run. The estimates
 * are keyed by `names`: `Linf`, `K`, `tAnchor`, `C` and `ts` when seasonalised, `phiL` and
 * `agemax`.
 */
export interface BootSummary {
  names: string[];
  /** `Rn_max`, rounded to 3 decimals, as R returns it. */
  RnMax: Float64Array;
  /** `maxDen`: the estimates of the resample of highest density (`tAnchor` and `ts` in [0, 1)); `NaN` when the density could not be estimated. */
  maxDen: Record<string, number>;
  /** `median`. */
  median: Record<string, number>;
  /** `CI`: the univariate confidence intervals, `[lo, up]`. */
  CI: Record<string, [number, number]>;
  /** `multiCI`: the multivariate confidence intervals, `[lo, up]`; `NaN` when the density could not be estimated. */
  multiCI: Record<string, [number, number]>;
  /** The density, or `null` when it could not be estimated. */
  density: BootDensity | null;
  /** R's warning, word for word, when the density could not be estimated; else `null`. */
  warning: string | null;
}

/** Options of `bootUniSummary`. */
export interface BootUniSummaryOptions {
  /** `CI`: the confidence level of the interval, in percent. Default 95. */
  CI?: number;
}

/** What `bootUniSummary` returns: TropFishR's univariate summary of bootstrapped estimates. */
export interface BootUniSummary {
  /** `maxDen`: the mode of the kernel density; `NaN` without a finite value. */
  maxDen: number;
  median: number;
  /** `CI`: `[lo, up]`. */
  CI: [number, number];
}

/** Options of `lfqResample`: give exactly one of `seed` and `boot`. */
export interface LfqResampleOptions {
  /** `sampSize`: the fish to draw for each sample. Default `null` (R's `NA`; `NaN` is too): as many as it has. */
  sampSize?: number | null;
  /** `set.seed(seed)` before the resampling; returns one `LfqData`. */
  seed?: number | null;
  /** A boot object's `seed`: returns an `LfqData` per resample, the data sets the bootstrap fitted. */
  boot?: BootObject | null;
}

/** Options of `catchCurveBoot`: the arguments of TropFishR's `catchCurve` with `boot`. */
export interface CatchCurveBootOptions {
  /** `cumulative`: the cumulative catch curve. Default `false`. */
  cumulative?: boolean;
  /** `calc_ogive`: also estimate `L50` and `L75`. Default `false`. */
  calcOgive?: boolean;
  /** `reg_int`: the first and last point of every resample's regression, counted from 1. Default `null` (R's `NULL`): chosen per resample. */
  regInt?: readonly [number, number] | null;
  /** `agerange`: limit the automatic regression to the points nearest these two ages. */
  agerange?: readonly [number, number] | null;
  /** `natMort`: natural mortality, for `FM = Z - M`: the name of a `bootRaw` column (R's), or a value per resample. */
  natMort?: string | Float64Array | readonly (number | null | undefined)[] | null;
  /** `robustReg`: drop the last point of the automatic regression when the last three are much flatter. Default `false`. */
  robustReg?: boolean;
  /** `yearSel`: the years of the samples to use. Default `null` (R's `NA`): every sample. */
  yearSel?: number | Float64Array | readonly number[] | null;
  /** `yearCombine`: sum the catches of several years. Default `false`: data of several years throws, as R stops. */
  yearCombine?: boolean;
  /** `binSize`: re-bin each resample first. Default `null` (R's `NA`). */
  binSize?: number | null;
  /** `CI`: the confidence level of the intervals, in percent. Default 95. */
  CI?: number;
}

/** Why `catchCurveBoot` skipped a resample, R's text. */
export type CatchCurveSkip =
  | "catch curve failed"
  | "no descending limb found"
  | "regression failed"
  | "positive slope";

/** What `catchCurveBoot` returns: what TropFishR's `catchCurve(boot = )` adds to the boot object. */
export interface CatchCurveBoot {
  /** `bootRaw$Z`: each resample's total mortality; `NaN` where skipped. */
  Z: Float64Array;
  /** `bootRaw$FM`, `Z - M`, with `natMort`; else `null`. */
  FM: Float64Array | null;
  /** `bootRaw$L50`, with `calcOgive`; else `null`. */
  L50: Float64Array | null;
  /** `bootRaw$L75`, with `calcOgive`; else `null`. */
  L75: Float64Array | null;
  /** `maxDen` of `Z` (and `FM`, `L50`, `L75`): the mode of the kernel density. */
  maxDen: Record<string, number>;
  /** `median`. */
  median: Record<string, number>;
  /** `CI`: `[lo, up]`. */
  CI: Record<string, [number, number]>;
  /** `misc$intsCC`: each regression's intercept. */
  intercept: Float64Array;
  /** `misc$datcc`: each resample's regression points; empty when skipped. */
  points: { x: Float64Array; y: Float64Array }[];
  /** `misc$knifeEdge`, with `calcOgive`; else `null`. */
  knifeEdge: boolean[] | null;
  /** `misc$regint`: the range of every regression's x, `[lo, up]`; `NaN` without any. */
  regint: [number, number];
  /** Each resample's first and last regression point, counted from 1; `null` when skipped before they were chosen. */
  regInt: ([number, number] | null)[];
  /** Why each resample was skipped (R warns how many), or `null`. */
  skip: (CatchCurveSkip | null)[];
  /** The resamples whose selection ogive could not be estimated (R warns). */
  noOgive: number;
  /** Whether the catch has counts that are not whole numbers (R warns). */
  nonIntegerCatch: boolean;
}

/** A number, or one per class (`NaN`, `null` or `undefined` where missing). */
export type NumberOrValues = number | Float64Array | readonly (number | null | undefined)[];

/**
 * `param` of `predictModYpr` (R: `param`), by TropFishR's names. `K` and `M` are required;
 * left out or `null` is R's `NULL`, `NaN` is R's `NA`. `C`, `ts`, `tAnchor` and `phiL` are
 * ignored, so the `par` of an ELEFAN fit can be passed with `M` added.
 */
export interface YprParam {
  /** `K`: the growth coefficient, per year. */
  K: number;
  /** `M`: natural mortality, per year. */
  M: number;
  /** `Linf`: the asymptotic length. */
  Linf?: number | null;
  /** `Winf`: the asymptotic weight (`a * Linf^b` when `Linf`, `a` and `b` are given). */
  Winf?: number | null;
  /** `t0`: the age at length 0. */
  t0?: number | null;
  /** `a`: the length-weight relationship `W = a L^b`, in kg (or g with `LWUnit: "g"`). */
  a?: number | null;
  /** `b`: the length-weight relationship's exponent. */
  b?: number | null;
  /** `tr`: the age at recruitment. */
  tr?: number | null;
  /** `Lr`: the length at recruitment. */
  Lr?: number | null;
  /** `tc`: an age at first capture, before those of `tcChange`. */
  tc?: number | null;
  /** `Lc`: a length at first capture, before those of `LcChange`. */
  Lc?: number | null;
  /** `midLengths`: the length classes of the selection ogive. */
  midLengths?: NumberOrValues | null;
  C?: number | null;
  ts?: number | null;
  tAnchor?: number | null;
  phiL?: number | null;
}

/** The options both `predictModYpr` and `predictModThompBell` take: R's, with its defaults. */
export interface PredictModOptions {
  /** `FM_change`: the fishing mortalities. Default (with `EChange` too): `seq(0, 10, 0.1)`. */
  FMChange?: NumberOrValues | null;
  /**
   * `E_change`: exploitation rates, used without `FMChange`: those above 0.9 are dropped and the
   * others turned into `FM = E M / (1 - E)`. A single rate is not used, as in R.
   */
  EChange?: NumberOrValues | null;
  /** `FM_relative`: factors of `param`'s `FM` (`predictModYpr` throws, as R stops). Default `false`. */
  FMRelative?: boolean;
  /** `Lc_change`: lengths at first capture. */
  LcChange?: NumberOrValues | null;
  /** `tc_change`: ages at first capture. */
  tcChange?: NumberOrValues | null;
  /**
   * `s_list`: the selection ogive, as `selectOgive` takes it. Left out, `null` (R's `NA`) or an
   * object of one entry (R's list of length 1, such as `{ selecType: "trawl_ogive" }`) is
   * knife-edge selection, as in R.
   */
  sList?: SelectivityList | Partial<SelectivityList> | null;
  /** `curr.E`: the current exploitation rate. */
  currE?: number | null;
  /** `curr.Lc`: the current length at first capture. */
  currLc?: number | null;
  /** `LW_unit`: the unit of the weight in the length-weight relationship. Default `"kg"`. */
  LWUnit?: "kg" | "g";
}

/** Options of `predictModYpr`. */
export interface PredictModYprOptions extends PredictModOptions {
  /** `Lmin`: without `midLengths`, the ogive's length classes start here. Default 1. */
  lmin?: number | null;
  /** `Lincr`: and go up by this to `Linf * 0.98`. Default 2. */
  lincr?: number | null;
}

/** A run of `predictModYpr`: a column per name, one value per fishing mortality; `null` for a column R's data frame lacks. */
export interface YprRun {
  FM: Float64Array;
  E: Float64Array;
  Ty: Float64Array | null;
  Ly: Float64Array | null;
  Wy: Float64Array | null;
  /** `Y_R.rel`. */
  Y_RRel: Float64Array;
  /** `B_R.rel`. */
  B_RRel: Float64Array;
  Y_R: Float64Array | null;
  B_R: Float64Array | null;
  /** `B_R.percent`. */
  B_RPercent: Float64Array | null;
}

/** `df_Es` of `predictModYpr`: a column per name, a row per run. */
export interface YprRefPoints {
  Lc: Float64Array;
  tc: Float64Array;
  F01: Float64Array;
  Fmax: Float64Array;
  /** `null` where R has no biomass (no `Winf`). */
  F05: Float64Array | null;
  E01: Float64Array;
  Emax: Float64Array;
  E05: Float64Array | null;
}

/** `currents` of `predictModYpr` (R: `curr.Lc`, ..., `curr.BPR.rel`). */
export interface YprCurrents {
  currLc: number;
  currTc: number;
  currE: number;
  currF: number;
  currYPR: number;
  currYPRRel: number;
  currBPR: number;
  currBPRRel: number;
}

/** What `predictModYpr` returns: what R's `predict_mod` adds to `param`. */
export interface PredictModYpr {
  /** The fishing mortalities used (from `EChange`, or the default). */
  FM_change: Float64Array;
  /** The lengths at first capture of the runs. */
  Lc: Float64Array;
  /** The ages at first capture of the runs. */
  tc: Float64Array;
  /** A run per length or age at first capture. */
  list_Lc_runs: YprRun[];
  /** The reference points of each run. */
  df_Es: YprRefPoints;
  /** The current state, with `currE` and `currLc`. */
  currents: YprCurrents | null;
}

/** `param$par` of `predictModThompBell`: read before `param`'s elements. */
export interface StockPar {
  FM?: NumberOrValues | null;
  Z?: NumberOrValues | null;
  M?: NumberOrValues | null;
  Linf?: number | null;
  K?: number | null;
  t0?: number | null;
  tc?: number | null;
  Lc?: number | null;
  Lmat?: number | null;
  wmat?: number | null;
  a?: number | null;
  b?: number | null;
}

/**
 * `param` of `predictModThompBell`: the stock, by TropFishR's names. One of `age` and
 * `midLengths` is required; left out or `null` is R's `NULL`, `NaN` is R's `NA`.
 */
export interface StockParam {
  /** `age`: the age classes, numbers or strings such as `"7+"` (the text up to a `+`). */
  age?: Float64Array | readonly (number | null | undefined)[] | readonly string[] | null;
  /** `midLengths`: the mid-lengths of the length classes. */
  midLengths?: NumberOrValues | null;
  /** `meanWeight`: the mean weight of each age class. */
  meanWeight?: NumberOrValues | null;
  /** `meanValue`: the value per weight of each class. */
  meanValue?: NumberOrValues | null;
  /** `FM`: the fishing mortality of each class. */
  FM?: NumberOrValues | null;
  /** `Z`: the total mortality of each class, read when `M` is missing. */
  Z?: NumberOrValues | null;
  /** `M`: natural mortality, one value or one per class. */
  M?: NumberOrValues | null;
  Linf?: number | null;
  K?: number | null;
  t0?: number | null;
  /** `tc`: an age at first capture, before those of `tcChange`. */
  tc?: number | null;
  /** `Lc`: a length at first capture, before those of `LcChange`. */
  Lc?: number | null;
  /** `Lmat`: the length at 50% maturity. */
  Lmat?: number | null;
  /** `wmat`: the width of the maturity ogive (`L75 - L25`). */
  wmat?: number | null;
  a?: number | null;
  b?: number | null;
  /** `par`: R's `param$par`. */
  par?: StockPar | null;
  C?: number | null;
  ts?: number | null;
  tAnchor?: number | null;
  phiL?: number | null;
}

/** Options of `predictModThompBell`. */
export interface PredictModThompBellOptions extends PredictModOptions {
  /** `stock_size_1`: the number in the first class. Default (`null`, `NaN`): 1000. */
  stockSize1?: number | null;
  /** `age_unit`: the unit of the ages, for age data. Default `"year"`. */
  ageUnit?: "year" | "month";
  /** `plus_group`: for age data, the age class to turn into a plus group, counted from 1 as R's row index. */
  plusGroup?: number | null;
}

/** `currents` of `predictModThompBell`: R's data frame has a row per value of `currF`, the other columns repeated. */
export interface ThompBellCurrents {
  currLc: number;
  currTc: number;
  currE: number;
  /** `curr.F`: `M currE / (1 - currE)`, one per value of `M`. */
  currF: Float64Array;
  currC: number;
  currY: number;
  currV: number;
  currB: number;
  currSSB: number;
  currSPR: number;
}

/** `df_Es` of the grid: a column per name, a row per length at first capture. */
export interface ThompBellRefPoints {
  Lc: Float64Array;
  tc: Float64Array;
  F01: Float64Array;
  Fmax: Float64Array;
  F05: Float64Array;
  E01: Float64Array;
  Emax: Float64Array;
  E05: Float64Array;
}

/**
 * What `predictModThompBell` returns with `LcChange` or `tcChange`. The matrices have a row per
 * fishing mortality and a column per length at first capture (R: `mat_FM_Lc_com.C`, ...).
 */
export interface PredictModThompBellGrid {
  branch: "grid";
  FM_change: Float64Array;
  E_change: Float64Array;
  Lc_change: Float64Array | null;
  tc_change: Float64Array | null;
  /** The lengths at first capture of the matrices' columns (their names in R). */
  Lc: Float64Array;
  Lt: Float64Array;
  sel: Float64Array;
  mat_FM_Lc_comC: Matrix;
  mat_FM_Lc_comY: Matrix;
  mat_FM_Lc_comV: Matrix;
  mat_FM_Lc_comB: Matrix;
  mat_FM_Lc_comSSB: Matrix;
  mat_FM_Lc_comSPR: Matrix;
  df_Es: ThompBellRefPoints;
  currents: ThompBellCurrents | null;
}

/** `df_Es` with `FMChange` only: a single row. `Lc` and `tc` are `null` where R's data frame lacks them; `NaN` is R's `NA`. */
export interface ThompBellFmRefPoints {
  Lc: number | null;
  tc: number | null;
  F01: number;
  Fmax: number;
  F05: number;
  F04: number;
  E01: number;
  Emax: number;
  E05: number;
  E04: number;
  YPR_F01: number;
  YPR_Fmax: number;
  YPR_F05: number;
  YPR_F04: number;
  BPR_F01: number;
  BPR_Fmax: number;
  BPR_F05: number;
  BPR_F04: number;
  SPR_F01: number;
  SPR_Fmax: number;
  SPR_F05: number;
  SPR_F04: number;
}

/** What `predictModThompBell` returns without `LcChange` or `tcChange`: the totals of each fishing mortality. */
export interface PredictModThompBellFm {
  branch: "FM_change";
  FM_change: Float64Array;
  E_change: Float64Array;
  totC: Float64Array;
  totY: Float64Array;
  totV: Float64Array;
  meanB: Float64Array;
  /** For length data; `null` for age data. */
  meanSSB: Float64Array | null;
  /** For length data; `null` for age data. */
  SPR: Float64Array | null;
  df_Es: ThompBellFmRefPoints;
  /** The message of the error R's `try()` keeps from the spline of the SPR (R's `SPR_F*` then `NaN` here), or `null`. */
  sprSplineError: string | null;
  currents: ThompBellCurrents | null;
}

/** What `predictModThompBell` returns: `branch` says which of R's two lists. */
export type PredictModThompBell = PredictModThompBellGrid | PredictModThompBellFm;

/**
 * What went wrong, by the name of the Rust error (`parrotfish_core::Error`), or
 * `"InvalidArgument"` for a JavaScript argument of the wrong type or out of range.
 */
export type ParrotfishErrorKind =
  | "ApproxTooFewValues"
  | "BootMissingColumns"
  | "BootRawColumnLength"
  | "BootSeedCount"
  | "CpueLengthMismatch"
  | "InvalidArgument"
  | "Csv"
  | "EmptyData"
  | "PredictModBootColumnLength"
  | "PredictModBootMissingLengthWeight"
  | "PredictModBootMissingLinf"
  | "PredictModBootMissingRecruitment"
  | "PredictModBootNoFmChange"
  | "PredictModBootVpaWithYpr"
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
  | "SeqNotFinite"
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
  | "MissingLengthNonMonotonic"
  | "MissingMortalityInput"
  | "RegressionNoCases"
  | "RegressionNotFinite"
  | "CatchColumnsWithVector"
  | "InvalidCatchColumn"
  | "CatchMatrixWithoutColumns"
  | "CatchLengthMismatch"
  | "BinSizeWithAges"
  | "EmptyAgeLabel"
  | "CohortLongerThanAges"
  | "MissingGrowthParameters"
  | "InvalidRegressionPoints"
  | "NoRegressionLine"
  | "AutoRegressionFailed"
  | "OgiveWithCumulative"
  | "OgiveLengthsDiffer"
  | "NonFiniteProbability"
  | "ResampleSingleLengthClass"
  | "ResampleSize"
  | "ResampleBins"
  | "SeedOutOfRange"
  | "NoResamples"
  | "InvalidCi"
  | "YearsNotInData"
  | "SeveralYears"
  | "VectoriseCatchNotMatrix"
  | "NatMortLength"
  | "RobustRegressionNoPoints"
  | "UnknownSelectionCurve"
  | "SelectMissingMidLengths"
  | "SelectMissingType"
  | "UnknownSelectType"
  | "SelectTooFewNets"
  | "SelectLengthsDiffer"
  | "SelectNoMeshSizes"
  | "ProdModLengthsDiffer"
  | "MissingSelectivityParameter"
  | "CatchColumnsRequired"
  | "NoPrimeClass"
  | "LineNotFinite"
  | "VpaNoTerminal"
  | "VpaTerminalFNotPositive"
  | "VpaTerminalEOutOfRange"
  | "VpaTerminalNotFinite"
  | "VpaMissingLengthWeight"
  | "VpaMissingM"
  | "VpaCatchInWeightForAges"
  | "UnknownCatchUnit"
  | "VpaCatchMatrixWithoutColumns"
  | "VpaMissingLinf"
  | "VpaMissingK"
  | "VpaNoCatch"
  | "VpaOneClass"
  | "VpaMissingCondition"
  | "VpaLandingsForAges"
  | "VpaLandingsWithCatchUnit"
  | "CatchCorFacLength"
  | "BootFmLength"
  | "VpaBootPlusGroup"
  | "UnknownRaiseBy"
  | "RaiseRowsMismatch"
  | "RaiseByYearWithoutDates"
  | "RaiseWrongLength"
  | "RaiseNamesNotYears"
  | "RaiseNotFinite"
  | "RaiseMissingLengthWeight"
  | "RaiseNoFish"
  | "InvalidOgiveLengths"
  | "MissingFirstCapture"
  | "MissingRecruitment"
  | "SmoothSplineArgumentNotFinite"
  | "SmoothSplineEndOutsideRange"
  | "SmoothSplineLengthsDiffer"
  | "SmoothSplineLeveragesMissing"
  | "SmoothSplineNotFinite"
  | "SmoothSplinePredictMissing"
  | "SmoothSplineSparTooSmall"
  | "SmoothSplineTolNotPositive"
  | "SmoothSplineTooFewUniqueX"
  | "StockSimLengthMismatch"
  | "StockSimMissingFm"
  | "StockSimMissingMortality"
  | "StockSimPlusGroup"
  | "StockSimPlusGroupMissing"
  | "StockSimTooFewClasses"
  | "ThompBellCurrentsWithAges"
  | "ThompBellExploitationRows"
  | "ThompBellFirstCaptureRows"
  | "ThompBellGridWithAges"
  | "ThompBellMissingFirstCapture"
  | "ThompBellMissingMortality"
  | "ThompBellMissingParameter"
  | "ThompBellMissingSelection"
  | "ThompBellNoFishingMortality"
  | "ThompBellSingleFirstCapture"
  | "ThompBellTooFewFishingMortalities"
  | "TooFewCpueAgeGroups"
  | "TooFewLengthClasses"
  | "UnknownZCpueMethod"
  | "UnknownAgeUnit"
  | "YprMissingParameter"
  | "YprNoReferencePoint"
  | "YprRelativeFishingMortality";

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
