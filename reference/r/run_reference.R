# Runs TropFishR on the reference cases and writes the inputs and outputs at full precision,
# for the Rust parity tests (crates/parrotfish-core/tests/parity.rs). Run it through
# reference/run_r_reference.sh, which mounts reference/ at /reference.
#
#   Rscript run_reference.R [case ...]     every case, or the named ones
#
# The cases come in families, one per TropFishR function: /reference/cases/<family>.csv lists a
# family's cases (one per row, with the function's arguments as columns), RUNNERS below has its
# runner, and each case writes /reference/output/<family>/<case>/. Case names are unique across
# families, so a case is named on the command line without its family.
#
# Every case folder can hold, besides the family's files:
#   error.txt      R's message, instead of the results, when the function stops
#   warnings.txt   only when the function warns
#
# restructure (lfqRestructure):
#   input.csv      the length-frequency data passed to lfqRestructure (wide format, NA kept)
#   rcounts.csv    restructured scores (lfq$rcounts)
#   peaks_mat.csv  numbered positive peaks (lfq$peaks_mat)
#   summary.csv    ASP, MA, addl_sqrt
# vbgf (VBGF, length at age):
#   param.csv      the param list passed to VBGF (name,value)
#   t.csv          the ages passed to VBGF
#   Lt.csv         the lengths at age
# date2yeardec:
#   yeardec.csv    the dates (YYYY-MM-DD) and their decimal years
# mempirical (M_empirical):
#   method.csv     the methods passed to M_empirical
#   inputs.csv     the scalar inputs passed (name,value; schooling as TRUE or FALSE)
#   Bl.csv         the body lengths passed, if any
#   M.csv          the matrix of estimates (name,M; the row names, NA for an unnamed row)
#   Ml.csv         instead of M.csv, Gislason's data frame (Bl,Ml)
# rrandom (R's random number generator, sample(), and the draws of GA::ga()):
#   input.csv      the arguments R used (name,value; a vector repeats its name)
#   state.csv      .Random.seed[-1] after the call: the position, then the 624 words
#   values.csv     the draws of runif, the samples, the GA's selected rows
#   parents.csv    the population the GA operators start from (a row per individual)
#   population.csv, children.csv, mutants.csv   the GA operators' results (a row each)
#   result.csv, summary_max.csv, fitness.csv, solution.csv, population.csv   a ga() run
# fitcurves (lfqRestructure, then lfqFitCurves, once per parameter set):
#   input.csv      the length-frequency data passed to lfqRestructure (wide format, NA kept)
#   par.csv        the parameter sets passed to lfqFitCurves, one per row (empty: not given)
#   scores.csv     per set: agemax, ncohort, the curve points kept, ESP, fASP, fESP, and the cells
#                  hit (lfqFitCurves's internal hit, after flagging out: cell:count, 1-based,
#                  column-major)
#   Lt.csv         the curve points (lfq$Lt: t, Lt, ct, rel.age), for a case with one set
# lfqcreate (lfqCreate):
#   measurements.csv  the measurements passed to lfqCreate (long format, NA kept)
#   options.csv       its other arguments, R's defaults included (name,value)
#   catch.csv         the lfq data it made (wide format: midLengths, dates, catch)
# elefan_ga (ELEFAN_GA with GA 3.2.5; parallel, monitor, plot and plot.score off):
#   input.csv      the length-frequency data passed to ELEFAN_GA (wide format, NA kept)
#   args.csv       the arguments passed (name,value): low_<par> and up_<par> for the entries of
#                  low_par and up_par, then the other arguments given; the rest are R's defaults
#   bounds.csv     the bounds ga() searched (name,lower,upper), read from ELEFAN_GA's frame
#   par.csv        output$par (name,value)
#   result.csv     Rn_max, ncohort, agemax and ga()'s generations (iter)
#   summary.csv    per generation: the best and mean fitness (fit@summary)
#   solution.csv   fit@solution, a row per solution; population.csv, fitness.csv: the last
#                  generation's population and fitness
#   state.csv      .Random.seed[-1] after the call
# optimise (R's optimize(), on the functions in OPTIMISE_FUNCTIONS):
#   input.csv      lower, upper, tol and maximum (name,value)
#   evals.csv      every point optimize() evaluated the function at, in order (the last is the
#                  extra call for the objective)
#   result.csv     minimum (or maximum) and objective (name,value)
# ascharacter (as.character() of doubles, and as.numeric() of the strings):
#   values.csv     x, as.character(x), as.numeric(as.character(x))
# elefan (ELEFAN):
#   input.csv      the length-frequency data passed to ELEFAN (wide format, NA kept)
#   args.csv       the arguments given (name,value; a vector repeats its name; dates YYYY-MM-DD)
#   evals.csv      every call of lfqFitCurves, read by a trace on exit: par$Linf, par$K,
#                  par$t_anchor, agemax, ESP (the last is the final fit with the estimates)
#   score_mat.csv  score_mat, with R's dimnames (K down, Linf across)
#   result.csv     par (Linf, K, t_anchor, C, ts, phiL), Rn_max, fESP, ncohort, agemax, ASP
# lfqmodify (lfqModify):
#   input.csv      the length-frequency data passed to lfqModify (wide format, NA kept)
#   options.csv    its other arguments, R's defaults included (name,value; years repeats its name)
#   catch.csv      the lfq data it returned (wide format; a vector catch as one column, or as
#                  one row when one length class is left)
#   shape.txt      instead of catch.csv, when the result has no samples or no length classes,
#                  or a catch that fits neither: the number of counts, mid-lengths and dates
# ageatlength (VBGF, age at length):
#   param.csv      the param list passed to VBGF (name,value)
#   L.csv          the lengths passed to VBGF
#   t.csv          the ages at length
# catchcurve (catchCurve, for length-frequency or age data):
#   midlengths.csv the mid-lengths, for length-frequency data
#   ages.csv       instead of midlengths.csv, for age data (param$age): a column age for
#                  numeric ages, or label for character ones (as given, e.g. 7+)
#   catch.csv      the catch: a column catch for a vector, catch1, catch2, ... for a matrix,
#                  frame1, frame2, ... for a data frame
#   param.csv      the growth parameters catchCurve takes from length-frequency data (Linf, K,
#                  t0, C, ts; NA when missing; none for age data) and M, if the data has one
#   options.csv    the other arguments (name,value; catch_columns and reg_int as R gives them;
#                  binSize only when the case gives one)
#   points.csv     the points of the catch curve (x, y: t_midL and lnC_dt, or ln_Linf_L and lnC)
#   lines.csv      per regression line: its first and last point, the intercept, slope and
#                  slope's standard error (summary.lm's coefficients[1], [2] and [4]), r.squared,
#                  the residual degrees of freedom, Z, se, the confidence interval, and FM
#   ogive.csv      with calc_ogive: intercept, T1, T2, t50, t75, t95, and for length data L50,
#                  L75, L95 (name,value, and the name R's result gives the value)
#   sobs.csv       with calc_ogive: Sobs and ln_1_S_1
#   sest.csv       with calc_ogive: Sest
#   rebinned.csv   with binSize: the result's re-binned midLengths and catch (length, then
#                  catch for a vector or catch1, catch2, ... for a matrix)
# gensa (GenSA 1.1.15, which ELEFAN_SA calls, on test functions of + - * / and floor):
#   input.csv      the arguments (name,value; par, lower and upper repeat their name)
#   trace.csv      every evaluation of fn: the parameters passed (x1, x2, ...) and the value
#   result.csv     GenSA's value and counts; par.csv its par
# elefansa (ELEFAN_SA, with maxit and SA_time = NULL):
#   input.csv      the length-frequency data passed to ELEFAN_SA (wide format, NA kept)
#   options.csv    its other arguments (name,value; an empty value was not passed)
#   par.csv        init_par, low_par and up_par as passed (which,Linf,K,t_anchor,C,ts; an empty
#                  cell is not in the list; a list passed as NULL, or not passed, has no row:
#                  the case's init_par column says which)
#   runs.csv       a row per run: the start (the seed of a random start, or empty), the
#                  starting values used, the parameters found, phiL, Rn_max, ncohort, agemax
#                  and the number of evaluations of the score
#   trace.csv      for a case with one run: every evaluation of the score in order
#                  (Linf,K,t_anchor,C,ts,fESP), the score graph's data
# lfqresample (lfqResample, after set.seed(seed); or with boot = list(seed = <seeds>)):
#   input.csv      the length-frequency data passed to lfqResample (wide format, NA kept)
#   options.csv    seed, sampSize (NA for R's default) and the boot seeds (boot_seed, repeated)
#   catch.csv      the resampled data (wide format); catch_<I>.csv, one per boot seed
#   state.csv      .Random.seed[-1] after the call
# elefan_ga_boot (ELEFAN_GA_boot; plots off):
#   input.csv      the length-frequency data passed to ELEFAN_GA_boot (wide format, NA kept)
#   args.csv       the arguments passed (name,value), as for elefan_ga, with nresamp, bin_size
#                  and parallel (no_cores = 2 with parallel = TRUE)
#   resamples.csv  a row per resample, as fitOne returns it (bootSummary's res, unrounded):
#                  x, Linf, K, t_anchor, (C, ts,) phiL, agemax, seed, Rn_max
#   resample_<x>.csv  resample x's data, lfqResample's result (wide format; parallel = FALSE)
#   fits.csv       per resample: ga()'s generations, solutions, and ELEFAN_GA's ncohort
#                  (parallel = FALSE)
#   state.csv      per resample: .Random.seed[-1] after its ELEFAN_GA (x,state; parallel =
#                  FALSE)
#   boot.csv       the rest of ELEFAN_GA_boot's result (what,name,value): the rounded Rn_max,
#                  maxDen, median, CI and multiCI
# elefan_sa_boot (ELEFAN_SA_boot with maxit and SA_time = NULL; plots off):
#   input.csv      the length-frequency data passed to ELEFAN_SA_boot (wide format, NA kept)
#   args.csv       the arguments passed (name,value): init_, low_ and up_ entries of the lists
#                  (init_par,NULL for init_par = NULL; no row for a list not passed), the
#                  others as for elefan_ga_boot (no_cores = 2 with parallel = TRUE)
#   resamples.csv  a row per resample, as fitOne returns it, as for elefan_ga_boot
#   resample_<x>.csv  resample x's data (parallel = FALSE)
#   fits.csv       per resample: the evaluations of the score in its GenSA search and
#                  ELEFAN_SA's ncohort (parallel = FALSE)
#   state.csv      per resample: .Random.seed[-1] after its ELEFAN_SA (x,state; parallel =
#                  FALSE)
#   trace_1.csv    the first resample's scores (fESP), in the order GenSA evaluated them
#   boot.csv       the rest of ELEFAN_SA_boot's result, as for elefan_ga_boot
# tdist (R's pt, qt and pbeta, on every combination of the arguments' values):
#   values.csv     x, a, b and the result (x is q for pt and p for qt; a is df for pt and qt,
#                  shape1 for pbeta; b is shape2 for pbeta, NA for pt and qt)
# bootsummary (TropFishR's internal bootSummary on given estimates; its kernel density from
#              ks::Hpi(x, nstage = 1) and ks::kde, ks 1.15.3):
#   input.csv      the estimates, a row per resample as bootSummary's res holds them: Linf, K,
#                  t_anchor, (C, ts,) phiL, agemax, seed, Rn_max
#   args.csv       CI and agemax, when given (name,value)
#   boot.csv       bootSummary's result besides bootRaw and seed, as for elefan_ga_boot
#   unwrapped.csv  the estimates the density is of (unwrapTimes: t_anchor and ts unwrapped)
#   kde.csv        when bootKde succeeds: the bandwidth matrix (H, by column) and the density
#                  at each resample (estimate), as what,index,value
# catchcurve_boot (catchCurve with boot: catchCurve_boot and ccAutoRegInt; plot off):
#   input.csv      the length-frequency data passed as param (wide format, NA kept)
#   boot.csv       the columns of boot$bootRaw catchCurve_boot reads, a row per resample: x,
#                  seed (boot$seed), Linf, K, C and ts (NA unless bootRaw has both), and M (the
#                  natMort column, NA without natMort)
#   options.csv    the other arguments (name,value; reg_int and agerange as "a b", yearSel
#                  repeated, an empty value is R's default NULL or NA)
#   resamples.csv  a row per resample: x, Z, FM, L50, L75 (bootRaw's new columns, NA when not
#                  computed), intercept (misc$intsCC), knifeEdge, skip (the reason it was
#                  skipped, NA if not; read by a trace on exit of catchCurve_boot), and from, to:
#                  the points of the regression (ccAutoRegInt's result, read by a trace on its
#                  exit, or reg_int; NA when the resample did not get there)
#   datcc.csv      misc$datcc: per resample, the points of its regression (x,i,px,py)
#   summary.csv    what,name,value: maxDen, median and CI (lo, up) of Z, FM, L50 and L75,
#                  misc$regint (lo, up), and noOgive
# bootunisummary (TropFishR's internal bootUniSummary on a given vector; its kernel density
#                 ks::kde(xx), ks 1.15.3, with KernSmooth 2.23-26's dpik bandwidth):
#   input.csv      x, the vector (non-finite values kept)
#   args.csv       CI, when given (name,value)
#   summary.csv    what,value: maxDen, median, CI_lo, CI_up
#   kde.csv        when ks::kde(xx) of the finite values xx succeeds: the bandwidth (h,1,value),
#                  the grid (eval.points) and the density on it (estimate), as what,index,value;
#                  kde_error.txt instead when it stops (its message)
#
# mstochthen (MstochThen; its coefficients and residuals are TropFishR's internal thenBoot):
#   the case with an empty boot (mstochthen_then_boot) writes thenBoot instead:
#   coef.csv       thenBoot$coef: the 2000 bootstrapped coefficient sets (a,b,c), in order
#   logres.csv     thenBoot$logres: the residuals of the fit to all data, on the log scale
#   info.csv       thenBoot$coefFull (coefFull_a, coefFull_b, coefFull_c) and nobs (name,value)
#   reference.txt  thenBoot$reference
# every other case:
#   bootraw.csv    boot$bootRaw: its columns, with R's names as the header, a row per resample
#   seed.csv       boot$seed (seed; no rows when NULL)
#   args.csv       resid (TRUE or FALSE), seed (empty for R's default NULL) and CI (name,value)
#   resamples.csv  a row per resample: x, seed (set.seed's), row (the row of thenBoot$coef
#                  drawn), res (the element of thenBoot$logres drawn, NA without resid), and
#                  M_Then (bootRaw's new column); row and res are drawn again from the seed, and
#                  checked to give M_Then
#   summary.csv    what,value: maxDen, median, CI_lo and CI_up of M_Then
#
# selectogive (select_ogive):
#   s_list.csv     the parameter list passed (name,value; a vector's values separated by blanks,
#                  selecType as text); an element missing from the list has no row
#   Lt.csv         the lengths passed
#   Lc.csv         the Lc argument, when the case gives one (else R's default NA)
#   sel.csv        the selection of each length
# zbevertonholt (Z_BevertonHolt, for length-frequency or age data):
#   midlengths.csv the mid-lengths (length data), or ages.csv the ages (age data: age, else
#                  midAge; numeric as age, text as label)
#   catch.csv      the catch: a column (catch), or the matrix (catch1, ...) or data frame (frame1, ...)
#   param.csv      Linf and K (length data), Lprime_tprime and catch_columns (name,value; columns
#                  separated by blanks, empty for R's default NA)
#   result.csv     Lmean and Lprime (or tmean and tprime) and Z (name,value)
#
# zcpue (Z_CPUE):
#   cohort.csv     the cohort labels, as paste() writes them (cohort)
#   ages.csv       the ages: a column age for numeric ages, or label for any other (as
#                  as.character() writes them, e.g. 5+)
#   cpue.csv       the CPUE (CPUE)
#   param.csv      method (R's default standard when the case leaves it empty) and omit_age1
#                  (TRUE or FALSE) (name,value)
#   Z_mat.csv      method standard: the data frame Z_mat, with R's column names as its header
#   columns.csv    method standard: each column of Z_mat (name) and its kind, Z (a name that
#                  paste(cohort[-1]) gives, so Z_CPUE wrote it) or label (the cohort column)
#   result.csv     methods Heincke and RobsonChapman: Z (name,value)
#   null.txt       when Z_CPUE returns NULL (a method switch() does not know)
#
# powellwetherall (powell_wetherall, with reg_int; not the interactive identify() choice):
#   midlengths.csv the mid-lengths
#   catch.csv      the catch, as for zbevertonholt
#   param.csv      catch_columns and reg_int (name,value; numbers separated by blanks,
#                  catch_columns empty for R's default NA)
#   points.csv     Lprime and Lmean_Lprime, a row per length class (NA where R has none)
#   result.csv     Linf_est, se_Linf, confidenceInt_Linf (lo, up), ZK, se_ZK and
#                  confidenceInt_ZK (lo, up) (name,value)
#
# vpa (VPA, without boot; plot off):
#   ages.csv       for age data (param$age): a column age for numeric ages, or label for
#                  character ones (as given, e.g. 7+)
#   midlengths.csv instead of ages.csv, for length-frequency data
#   catch.csv      the catch, as for catchcurve (catch, catch1, ..., or frame1, ...)
#   landings.csv   with landings only: the landings, as for lfqraise; sampleweight.csv the
#                  sampleWeight, when given; dates.csv the dates (param$dates), when the data
#                  has them; raise.csv raiseBy (name,value); raising.csv res$raising, as for
#                  lfqraise
#   param.csv      the parameters as VPA reads them (lines 278-300: from par if the data has
#                  it, else from the data; a, b and M from the data if par lacks them): M (a
#                  vector repeats its name), a (before LW_unit), b, Linf, K; a missing one has no
#                  row
#   options.csv    the other arguments (name,value; NA when not given; catch_columns as "a b")
#   messages.txt   what VPA prints (writeLines), when it prints
#   results.csv    output,i,value: classes.num, catch.cohort (age data), catch_numbers (for age
#                  data plot_mat's catch row), FM_calc, Z, survivors_L1, survivors_L2,
#                  annualMeanNr, natLoss, and for length data meanBodyWeight, meanBiomassTon,
#                  yieldTon (plot_mat holds these rearranged: checked, not written)
#
# predictmod_ypr (predict_mod with type = "ypr": Beverton and Holt's yield per recruit):
#   param.csv      the elements of param that the ypr model reads (name,value; Linf, Winf, K, t0,
#                  M, a, b, tr, Lr, tc, Lc, midLengths; a vector's values separated by blanks); an
#                  element missing from the list has no row
#   args.csv       the other arguments given (name,value; FM_change, E_change, Lc_change,
#                  tc_change, curr.E, curr.Lc, Lmin, Lincr, LW_unit, FM_relative; vectors
#                  separated by blanks), and s_list_length, the length of s_list when given
#   s_list.csv     s_list, when given, as for selectogive
#   FM_change.csv, Lc.csv, tc.csv   the result's FM_change, Lc and tc (predict_mod's: the
#                  result also has param's Lc and tc, first, where $Lc and $tc find them)
#   runs.csv       list_Lc_runs: the run (1-based), then the data frame's columns (FM, E, Ty,
#                  Ly, Wy, Y_R.rel, B_R.rel, Y_R, B_R, B_R.percent, as R has them)
#   df_Es.csv      df_Es, R's columns
#   currents.csv   the currents data frame, when R returns one
#
# stocksim (stock_sim):
#   ages.csv       for age data (param$age): a column age for numeric ages, or label for
#                  character ones (as given, e.g. 13+)
#   midlengths.csv instead of ages.csv, for length data
#   param.csv      the elements of param that stock_sim and predict_mod's Thompson and Bell model
#                  read (name,value; meanWeight, meanValue, FM, Z, M, Linf, K, t0, tc, Lc, Lmat,
#                  wmat, a, b; a vector's values separated by blanks); a missing one has no row
#   par.csv        the same elements of param$par, when param has par
#   args.csv       the other arguments given (name,value; age_unit, stock_size_1, plus_group)
#   shape.csv      the length of each vector of the result (name,length; dt, N, dead, C, Y, B,
#                  SSB, V, as R has them: dt for age data, SSB for length data)
#   results.csv    output,i,value: those vectors (one of length 0 has no row)
#   totals.csv     the totals data frame (name,value; totC, totY, totV, meanB, and meanSSB for
#                  length data)
#
# predictmod_tb_grid (predict_mod with type = "ThompBell" and Lc_change or tc_change):
#   ages.csv or midlengths.csv, param.csv, par.csv   as for stocksim
#   args.csv       the other arguments given (name,value; FM_change, E_change, Lc_change,
#                  tc_change, curr.E, curr.Lc, FM_relative, stock_size_1, age_unit, plus_group,
#                  LW_unit; vectors separated by blanks), and s_list_length, the length of s_list
#                  when given
#   s_list.csv     s_list, when given, as for selectogive
#   FM_change.csv, E_change.csv, Lt.csv, sel.csv   the result's vectors of those names
#   Lc_change.csv, tc_change.csv   the result's, when not NULL (after VBGF's conversion)
#   mat_C.csv, mat_Y.csv, mat_V.csv, mat_B.csv, mat_SSB.csv, mat_SPR.csv   mat_FM_Lc_com.C and
#                  the others: a row per fishing mortality, a column per Lc (header lc1, ...)
#   df_Es.csv      df_Es, R's columns
#   currents.csv   the currents data frame, when R returns one
#
# predictmod_tb_fm (predict_mod with type = "ThompBell" and FM_change only):
#   ages.csv or midlengths.csv, param.csv, par.csv   as for stocksim
#   args.csv       the other arguments given (name,value; FM_change, E_change, curr.E, curr.Lc,
#                  FM_relative, stock_size_1, age_unit, plus_group, LW_unit; vectors separated
#                  by blanks), and s_list_length, the length of s_list when given
#   s_list.csv     s_list, when given, as for selectogive
#   totals.csv     the per-FM_change columns of res2: totC, totY, totV, meanB, (meanSSB, SPR
#                  for length data,) FM_change, E_change
#   df_Es.csv      df_Es, R's columns (try-error for a character error object in SPR_F*)
#   currents.csv   the currents data frame, when R returns one
#
# lfqraise (lfqRaise):
#   midlengths.csv the mid-lengths (length)
#   dates.csv      the dates (date, YYYY-MM-DD), when lfq has them (of any length)
#   catch.csv      the catch, as for vpa (catch for a vector, catch1, ... for a matrix, frame1,
#                  ... for a data frame)
#   landings.csv   the landings: a column value, or name,value for a named vector;
#                  sampleweight.csv the sampleWeight, likewise, when given
#   lw.csv         a and b as lfqRaise takes them (the argument, else lfq$par$a, else lfq$a;
#                  before LW_unit; name,value, no row when NULL)
#   options.csv    by and LW_unit (name,value)
#   raised.csv     the raised catch, as catch.csv (catch for a vector, catch1, ... otherwise)
#   raising.csv    lfq$raising: sample (or year), landings, sampleWeight, estimated, factor
#
# smoothspline (R's smooth.spline(x, y, spar = ) and predict() of it, stats, R 4.6.1):
#   x.csv, y.csv   the x and y of the fit, as xy.coords() makes them: for y = NULL, the index
#                  1, 2, ... and the x given
#   args.csv       spar (name,value)
#   fit.csv        per unique x: x, y (the fitted value), w, yin and lev
#   scalars.csv    n, tol, df, lambda, ratio, spar, cv.crit, pen.crit, crit, the fit's nk, min
#                  and range, and iparms' errorI (NA unless dpbfa failed) (name,value)
#   knot.csv, coef.csv   the fit's knots and B-spline coefficients
#   newx.csv       the points predicted at
#   predict.csv    x, then predict(fit, x, deriv = 0), ..., deriv = 4, as d0, ..., d4
#   predict_error.txt   R's message, instead of predict.csv, when predict() stops
#
# vpa_boot (VPA with boot: VPA_boot, with bootLfq, lfqRaise and lfqModify's plus group; plot off):
#   input.csv      the length-frequency data passed as param (wide format, NA kept)
#   boot.csv       the columns of boot$bootRaw VPA_boot reads, a row per resample: x, seed
#                  (boot$seed), Linf, K, M (the natMort column) and FM
#   options.csv    the other arguments (name,value): natMort (the column's name), a and b as
#                  VPA_boot reads them (param$par's, else param's; before LW_unit; no row when
#                  NULL), catch_unit and binSize (empty for R's default NA), catch_corFac (its
#                  values separated by blanks, empty for NA), LW_unit, analysis_type, algorithm,
#                  yearSel (repeated; empty for NA), yearCombine, CI
#   landings.csv   with landings only: the landings, as for lfqraise; sampleweight.csv the
#                  sampleWeight, when given; raise.csv raiseBy (name,value)
#   resamples.csv  a row per resample: x, N, B (bootRaw's new columns), plus_group (the
#                  plus_group VPA_boot passed to VPA, read by a trace on VPA; NA when the
#                  resample was skipped before) and skip (the reason it was skipped, NA if not;
#                  read by a trace on exit of VPA_boot)
#   fmvec.csv      misc$FMvecVPA: per resample, the mid-lengths and the fishing mortality at
#                  length (x,i,midLength,FM)
#   summary.csv    what,name,value: maxDen, median and CI (lo, up) of N and B
#   messages.txt   what VPA prints (writeLines) for the resamples, when it prints
#
# predictmod_boot (predict_mod with boot: predict_mod_boot, plot off):
#   input.csv      the length-frequency data passed as param (wide format, NA kept)
#   boot.csv       the columns of boot$bootRaw predict_mod_boot reads, a row per resample: x,
#                  seed, Linf, K, M (the natMort column), FM, L50 and L75 (NA where bootRaw has
#                  no such column)
#   fmvec.csv      with bootSel = "VPA": boot$misc$FMvecVPA, the mid-lengths and the fishing
#                  mortality at length of each resample (x,i,midLength,FM; no rows for NULL)
#   param.csv      a, b, Lmat, wmat, Lr and tr as predict_mod_boot reads them (param$par's, else
#                  param's; no row when NULL) (name,value)
#   options.csv    natMort, type, FM_change (its values separated by blanks), bootSel, LW_unit,
#                  stock_size_1 and binSize (empty for NA), age_unit, CI (name,value)
#   resamples.csv  a row per resample: x, skip (the reason it was skipped, NA if not), FMcurr
#                  (both read by a trace on exit of predict_mod_boot), then the columns
#                  predict_mod_boot adds to bootRaw, in R's order
#   summary.csv    what,name,value: maxDen, median and CI (lo, up) of each added column
#   fm_change.csv  misc$FM_change (value), when not NULL
#   curves.csv     misc$totY and misc$meanB (what,pos,i,value): a row what,length,<n>,NA with
#                  the list's length, then the values of each element that is not NULL, by its
#                  position in the list
#
# prodmod (prod_mod; plot off):
#   input.csv      the data passed (name,value; a column repeats its name, in R's order of
#                  year, Y, f and CPUE; a column the data lack has no row)
#   vectors.csv    year, Y, f, CPUE and ln_CPUE of the result, a row per year
#   result.csv     Schaefer_lm and Fox_lm (Schaefer_a, Schaefer_b, Fox_a, Fox_b), Schaefer_MSY,
#                  Schaefer_fMSY, Schaefer_Bv, Fox_MSY, Fox_fMSY and Fox_Bv (name,value)
#
# select (select, gillnet and trawl experiments; plot off):
#   midlengths.csv param$midLengths: a column length for numbers, or label for any other (as
#                  as.character() writes them, e.g. 25.5+); no file when NULL
#   catch.csv      param$CatchPerNet_mat: catch1, catch2, ..., a row per length class
#   param.csv      type and meshSizes (separated by blanks) (name,value); no row when NULL
#   vectors.csv    gillnet: classes.num, SNet1, SNet2, lnNet2_Net1; trawl_net: classes.num,
#                  SLobs, SLest, lnSL; a row per length class
#   result.csv     gillnet: coef(linear_mod) (lm_a, lm_b), LmNet1, LmNet2, SF, stand.dev;
#                  trawl_net: lm_a, lm_b, S1, S2, L25, L50, L75, SF (name,value)
#   lengths.csv    instead of the two, when the results are not one value per length class and
#                  one per scalar (no meshSizes): the length of each (name,length)
#
# recruitment (recruitment; plot off):
#   param.csv      Linf, K, t0, D, C and ts as the param list has them (name,value; several
#                  values separated by blanks); no row for one it lacks
#   midlengths.csv param$midLengths: a column length for numbers, or label for any other
#   catch.csv      param$catch, as write_catch writes it (catch, catch1, ... or frame1, ...)
#   tsample.csv    tsample (a column value)
#   args.csv       catch_column (name,value; values separated by blanks); no row for R's NA
#   shape.csv      vectors (TRUE when ti, tS_frac, cor_months and all_recruits are vectors, one
#                  catch set) and months_abb (TRUE when the result has it) (name,value)
#   ti.csv, ts_frac.csv, cor_months.csv  ti, tS_frac and cor_months: set1, set2, ..., a row per
#                  catch (one column set1 for vectors)
#   months.csv     a row per month: month, months_abb (when given), all1, all2, ... (all_recruits
#                  of each set), mean_recruits and per_recruits
#
# Numbers are written with %.17g, which round-trips every double exactly, missing values as NA
# and computed NaN as NaN.

suppressPackageStartupMessages(library(TropFishR))

REF <- "/reference"
OUT <- file.path(REF, "output")

num <- function(x) ifelse(is.nan(x), "NaN", ifelse(is.na(x), "NA", sprintf("%.17g", x)))

write_wide <- function(path, mid_lengths, dates, mat) {
  stopifnot(is.matrix(mat), nrow(mat) == length(mid_lengths), ncol(mat) == length(dates))
  header <- paste(c("length", format(dates, "%Y-%m-%d")), collapse = ",")
  rows <- vapply(seq_len(nrow(mat)),
                 function(i) paste(c(num(mid_lengths[i]), num(mat[i, ])), collapse = ","), "")
  writeLines(c(header, rows), path)
}

# The wide CSV format of parrotfish-core's LfqData::from_csv: a header of a label and the sampling
# dates (YYYY-MM-DD), then one row per length class: its mid-length and the counts.
# Empty cells, NA and NaN are missing values.
read_wide <- function(path) {
  raw <- read.csv(path, check.names = FALSE, colClasses = "character",
                  na.strings = character(0), strip.white = TRUE)
  to_num <- function(x) { x[x %in% c("", "NA", "NaN")] <- NA; as.numeric(x) }
  catch <- do.call(cbind, lapply(raw[-1], to_num))
  dimnames(catch) <- NULL
  structure(list(midLengths = to_num(raw[[1]]), dates = as.Date(names(raw)[-1]), catch = catch),
            class = "lfq")
}

load_lfq <- function(source) {
  kind <- sub(":.*$", "", source)
  name <- sub("^[^:]*:", "", source)
  if (kind == "data") {
    env <- new.env()
    data(list = name, package = "TropFishR", envir = env)
    lfq <- env[[name]]
    stopifnot(inherits(lfq$dates, "Date"), is.matrix(lfq$catch))
    return(lfq)
  }
  if (kind == "csv") return(read_wide(file.path(REF, "input", name)))
  if (kind == "expr") {
    lfq <- eval_r(name)
    stopifnot(inherits(lfq$dates, "Date"), is.matrix(lfq$catch))
    return(lfq)
  }
  stop("unknown source: ", source)
}

# An R expression from a cases file (ages, dates), evaluated with TropFishR attached, so its
# data sets can be used.
eval_r <- function(text) eval(str2lang(text), new.env(parent = globalenv()))

# An empty output folder for the case.
case_dir <- function(family, case) {
  dir <- file.path(OUT, family, case)
  unlink(dir, recursive = TRUE)
  dir.create(dir, recursive = TRUE)
  dir
}

# A catch vector, matrix or data frame as catch.csv: a header of catch (a vector), catch1, ...
# (a matrix) or frame1, ... (a data frame), then a row per length or age class.
write_catch <- function(path, catch) {
  if (is.matrix(catch) || is.data.frame(catch)) {
    header <- paste0(if (is.data.frame(catch)) "frame" else "catch", seq_len(ncol(catch)))
    catch <- as.matrix(catch)
  } else {
    stopifnot(is.numeric(catch))
    catch <- matrix(catch, ncol = 1)
    header <- "catch"
  }
  writeLines(c(paste(header, collapse = ","),
               vapply(seq_len(nrow(catch)), function(i) paste(num(catch[i, ]), collapse = ","), "")),
             path)
}

# A numeric vector, with its names if it has them: a column value, or name,value.
write_named <- function(path, x) {
  stopifnot(is.numeric(x) || all(is.na(x)))
  if (is.null(names(x))) {
    writeLines(c("value", num(as.numeric(x))), path)
  } else {
    stopifnot(!any(grepl(",", names(x))))
    writeLines(c("name,value", paste(names(x), num(as.numeric(x)), sep = ",")), path)
  }
}

# lfqRaise's raising table: sample (or year), landings, sampleWeight, estimated, factor.
write_raising <- function(path, raising) {
  stopifnot(identical(names(raising)[-1], c("landings", "sampleWeight", "estimated", "factor")))
  writeLines(c(paste(names(raising), collapse = ","),
               paste(raising[[1]], num(raising$landings), num(raising$sampleWeight),
                     toupper(raising$estimated), num(raising$factor), sep = ",")),
             path)
}

# A data frame of numbers as CSV lines: its names, then a row per row; with first, a leading
# column run holding it.
write_frame <- function(df, path, first = NULL) {
  rows <- vapply(seq_len(nrow(df)), function(j) paste(num(unlist(df[j, ])), collapse = ","), "")
  if (!is.null(first)) rows <- paste(first, rows, sep = ",")
  c(paste(c(if (!is.null(first)) "run", names(df)), collapse = ","), rows)
}

# Calls f(), writing its warnings to <dir>/warnings.txt and, if it stops, its message to
# <dir>/error.txt. Returns what f() returns, or NULL if it stopped.
call_r <- function(dir, case, f) {
  warns <- character(0)
  res <- tryCatch(
    withCallingHandlers(
      f(),
      warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") }
    ),
    error = function(e) e
  )
  if (length(warns) > 0) writeLines(warns, file.path(dir, "warnings.txt"))
  if (inherits(res, "error")) {
    writeLines(conditionMessage(res), file.path(dir, "error.txt"))
    cat(sprintf("%-26s error: %s\n", case, conditionMessage(res)))
    return(NULL)
  }
  res
}

run_restructure <- function(case) {
  dir <- case_dir("restructure", case$case)
  lfq <- load_lfq(case$source)
  write_wide(file.path(dir, "input.csv"), lfq$midLengths, lfq$dates, lfq$catch)

  res <- call_r(dir, case$case, function()
    lfqRestructure(lfq, MA = as.numeric(case$MA), addl.sqrt = as.logical(case$addl_sqrt)))
  if (is.null(res)) return(invisible())
  write_wide(file.path(dir, "rcounts.csv"), res$midLengths, res$dates, res$rcounts)
  write_wide(file.path(dir, "peaks_mat.csv"), res$midLengths, res$dates, res$peaks_mat)
  writeLines(c("ASP,MA,addl_sqrt",
               paste(num(res$ASP), res$MA, toupper(case$addl_sqrt), sep = ",")),
             file.path(dir, "summary.csv"))
  cat(sprintf("%-26s %d x %d, ASP %.6f\n", case$case, nrow(res$rcounts), ncol(res$rcounts), res$ASP))
}

# VBGF's param list holds only the parameters given in the case (non-empty cells), so R's
# defaults apply to the others. "NA" passes NA.
VBGF_PARAMS <- c("Linf", "K", "t0", "t_anchor", "C", "ts", "D")

run_vbgf <- function(case) {
  dir <- case_dir("vbgf", case$case)
  param <- list()
  for (name in VBGF_PARAMS) {
    if (is.na(case[[name]]) || nzchar(case[[name]])) param[[name]] <- as.numeric(case[[name]])
  }
  t <- eval_r(case$t)
  stopifnot(is.numeric(t))
  writeLines(c("name,value", paste(names(param), num(unlist(param)), sep = ",")),
             file.path(dir, "param.csv"))
  writeLines(c("t", num(t)), file.path(dir, "t.csv"))

  Lt <- call_r(dir, case$case, function() VBGF(param, t = t))
  if (is.null(Lt)) return(invisible())
  stopifnot(is.numeric(Lt), length(Lt) == length(t))
  writeLines(c("Lt", num(Lt)), file.path(dir, "Lt.csv"))
  cat(sprintf("%-26s %d ages\n", case$case, length(t)))
}

run_date2yeardec <- function(case) {
  dir <- case_dir("date2yeardec", case$case)
  dates <- eval_r(case$dates)
  stopifnot(inherits(dates, "Date"))

  yeardec <- call_r(dir, case$case, function() date2yeardec(dates))
  if (is.null(yeardec)) return(invisible())
  stopifnot(is.numeric(yeardec), length(yeardec) == length(dates))
  writeLines(c("date,yeardec", paste(format(dates, "%Y-%m-%d"), num(yeardec), sep = ",")),
             file.path(dir, "yeardec.csv"))
  cat(sprintf("%-26s %d dates\n", case$case, length(dates)))
}

# M_empirical's inputs: an empty cell leaves the argument NULL, "NA" passes NA, anything else
# is an R expression. method and Bl are R expressions too.
MEMPIRICAL_INPUTS <- c("Linf", "Winf", "K_l", "K_w", "temp", "tmax", "tm50", "GSI", "Wdry", "Wwet")

run_mempirical <- function(case) {
  dir <- case_dir("mempirical", case$case)
  args <- list()
  for (name in MEMPIRICAL_INPUTS) {
    cell <- case[[name]]
    if (is.na(cell)) args[[name]] <- NA_real_
    else if (nzchar(cell)) args[[name]] <- eval_r(cell)
    stopifnot(is.null(args[[name]]) || (is.numeric(args[[name]]) && length(args[[name]]) == 1))
  }
  args$schooling <- if (nzchar(case$schooling)) as.logical(case$schooling) else FALSE
  method <- eval_r(case$method)
  stopifnot(is.character(method))
  if (nzchar(case$Bl)) {
    args$Bl <- eval_r(case$Bl)
    stopifnot(is.numeric(args$Bl))
    writeLines(c("Bl", num(args$Bl)), file.path(dir, "Bl.csv"))
  }
  scalars <- args[MEMPIRICAL_INPUTS[MEMPIRICAL_INPUTS %in% names(args)]]
  writeLines(c("name,value", paste(names(scalars), num(unlist(scalars)), sep = ","),
               paste0("schooling,", args$schooling)),
             file.path(dir, "inputs.csv"))
  writeLines(c("method", method), file.path(dir, "method.csv"))

  res <- call_r(dir, case$case, function() do.call(M_empirical, c(args, list(method = method))))
  if (is.null(res)) return(invisible())
  if (is.data.frame(res)) {
    stopifnot(identical(names(res), c("Bl", "Ml")))
    writeLines(c("Bl,Ml", paste(num(res$Bl), num(res$Ml), sep = ",")), file.path(dir, "Ml.csv"))
    cat(sprintf("%-26s %d body lengths\n", case$case, nrow(res)))
  } else {
    stopifnot(is.matrix(res), ncol(res) == 1)
    rn <- rownames(res)
    stopifnot(!any(grepl(",", rn)))
    writeLines(c("name,M", paste(ifelse(is.na(rn), "NA", rn), num(as.numeric(res[, 1])), sep = ",")),
               file.path(dir, "M.csv"))
    cat(sprintf("%-26s %d estimates\n", case$case, nrow(res)))
  }
}

# rrandom: R's random number generator (RNGkind's defaults: Mersenne-Twister, Inversion,
# Rejection), R's sample(), and the draws of GA::ga() (GA 3.2.5), which ELEFAN_GA calls. Each
# case calls set.seed(seed), then one function, and writes what it returned and the generator's
# state after it.

# The fitness functions of the ga() cases: + - * / and floor only, so that the Rust replay
# computes the same fitness bit for bit. fit_tie3 and fit_tie5 have plateaus of equal fitness, as
# ELEFAN's score has (ties in order(), in the selection probabilities and in the solution).
RRANDOM_FITNESS <- list(
  fit_tie3 = function(x) {
    -floor(20 * (((x[1] - 80) / 20) * ((x[1] - 80) / 20) +
                 ((x[2] - 0.5) / 0.4) * ((x[2] - 0.5) / 0.4) +
                 (x[3] - 0.25) * (x[3] - 0.25))) / 20
  },
  fit_tie5 = function(x) {
    -floor(10 * (((x[1] - 80) / 10) * ((x[1] - 80) / 10) +
                 ((x[2] - 0.5) / 0.2) * ((x[2] - 0.5) / 0.2) +
                 (x[3] - 0.25) * (x[3] - 0.25) +
                 (x[4] - 0.75) * (x[4] - 0.75) +
                 (x[5] - 0.5) * (x[5] - 0.5))) / 10
  },
  fit_smooth3 = function(x) {
    -(((x[1] - 80) / 20) * ((x[1] - 80) / 20) +
      ((x[2] - 0.5) / 0.4) * ((x[2] - 0.5) / 0.4) +
      (x[3] - 0.25) * (x[3] - 0.25))
  }
)

# A matrix, a row per individual: a header x1, x2, ..., then the rows.
write_rows <- function(path, m) {
  m <- as.matrix(m)
  writeLines(c(paste0("x", seq_len(ncol(m)), collapse = ","),
               vapply(seq_len(nrow(m)), function(i) paste(num(as.numeric(m[i, ])), collapse = ","), "")),
             path)
}

write_values <- function(path, x) writeLines(c("value", num(as.numeric(x))), path)

# A ga object, as the GA operators take it: ga() with a constant fitness, stopped after the
# first population (drawn with seed 1).
rrandom_ga_object <- function(lower, upper, popSize) {
  GA::ga("real-valued", fitness = function(x) 0, lower = lower, upper = upper,
         popSize = popSize, maxiter = 1, seed = 1, monitor = FALSE)
}

run_rrandom <- function(case) {
  dir <- case_dir("rrandom", case$case)
  input <- list(seed = as.numeric(case$seed))
  for (name in c("n", "size", "replace", "min", "max", "popSize", "maxiter", "run", "pmutation")) {
    if (nzchar(case[[name]])) {
      input[[name]] <- if (name == "replace") as.logical(case[[name]]) else as.numeric(case[[name]])
    }
  }
  for (name in c("prob", "lower", "upper")) {
    if (nzchar(case[[name]])) input[[name]] <- as.numeric(eval_r(case[[name]]))
  }
  # fitness: a function's name for ga(), the fitness values for the selection
  if (nzchar(case$fitness)) {
    input$fitness <- if (case$call == "ga") case$fitness else as.numeric(eval_r(case$fitness))
  }

  obj <- NULL
  if (case$call %in% c("ga_population", "ga_crossover", "ga_mutation")) {
    obj <- rrandom_ga_object(input$lower, input$upper, input$popSize)
    if (case$call != "ga_population") write_rows(file.path(dir, "parents.csv"), obj@population)
    if (case$call == "ga_crossover") input$mates <- c(3, 7)
  }
  if (case$call == "ga_selection") {
    # Row i of the population is (i, i, i), so a selected row shows its index.
    popSize <- length(input$fitness)
    obj <- rrandom_ga_object(c(35, 0.01, 0), c(105, 1, 1), popSize)
    obj@population <- matrix(as.double(rep(seq_len(popSize), 3)), ncol = 3)
    obj@fitness <- input$fitness
  }

  text <- function(v) if (is.character(v)) v else if (is.logical(v)) toupper(as.character(v)) else num(v)
  writeLines(c("name,value", unlist(lapply(names(input), function(nm) paste(nm, text(input[[nm]]), sep = ",")))),
             file.path(dir, "input.csv"))

  res <- call_r(dir, case$case, function() {
    if (case$call != "ga") set.seed(input$seed)
    out <- switch(case$call,
      set.seed = list(),
      runif = list(values = runif(input$n, input$min %||% 0, input$max %||% 1)),
      rnorm = { rnorm(input$n); list() },
      sample = list(values = sample.int(input$n, input$size, replace = input$replace)),
      sample_prob = list(values = sample.int(length(input$prob), input$size, replace = input$replace,
                                             prob = input$prob)),
      ga_population = list(population = GA:::gareal_Population_Rcpp(obj)),
      ga_crossover = list(children = GA:::gareal_laCrossover_Rcpp(obj, as.integer(input$mates))$children),
      ga_mutation = list(mutants = t(vapply(seq_len(input$popSize),
                                            function(i) GA:::gareal_raMutation_Rcpp(obj, i),
                                            numeric(ncol(obj@population))))),
      ga_selection = list(values = GA:::gareal_lsSelection_Rcpp(obj)$population[, 1]),
      ga = {
        g <- GA::ga("real-valued", fitness = RRANDOM_FITNESS[[input$fitness]],
                    lower = input$lower, upper = input$upper, popSize = input$popSize,
                    maxiter = input$maxiter, run = input$run, pmutation = input$pmutation,
                    pcrossover = 0.8, elitism = base::max(1, round(input$popSize * 0.05)),
                    seed = input$seed, monitor = FALSE)
        list(ga = g)
      },
      stop("unknown rrandom call: ", case$call))
    out$state <- .Random.seed[-1]
    out
  })
  if (is.null(res)) return(invisible())

  writeLines(c("state", sprintf("%d", res$state)), file.path(dir, "state.csv"))
  if (!is.null(res$values)) write_values(file.path(dir, "values.csv"), res$values)
  for (name in c("population", "children", "mutants")) {
    if (!is.null(res[[name]])) write_rows(file.path(dir, paste0(name, ".csv")), res[[name]])
  }
  if (!is.null(res$ga)) {
    g <- res$ga
    writeLines(c("iter,fitnessValue", paste(g@iter, num(g@fitnessValue), sep = ",")),
               file.path(dir, "result.csv"))
    writeLines(c("max", num(g@summary[, "max"])), file.path(dir, "summary_max.csv"))
    write_rows(file.path(dir, "population.csv"), g@population)
    writeLines(c("fitness", num(g@fitness)), file.path(dir, "fitness.csv"))
    write_rows(file.path(dir, "solution.csv"), g@solution)
  }
  cat(sprintf("%-26s %s, generator at %d\n", case$case, case$call, res$state[1]))
}

# lfqFitCurves's par, as TropFishR's tests draw it ("lfqFitCurves score equals a
# straightforward implementation", test-lfq.R): n sets for the data set lfq, from the seed.
random_par <- function(lfq, n, seed) {
  set.seed(seed)
  Lmax <- max(lfq$midLengths)
  lapply(seq_len(n), function(i)
    list(Linf = runif(1, 0.8, 1.4) * Lmax, K = runif(1, 0.2, 1.5),
         t_anchor = runif(1), C = runif(1), ts = runif(1)))
}

FITCURVES_PARAMS <- c("Linf", "K", "t_anchor", "C", "ts")

# The hit vector lfqFitCurves scores with (after flagging out), read from inside the function
# by a trace on exit. The traced call must give the same scores as the plain one.
fit_hit <- function(rs, par, agemax, flagging.out, plain) {
  capture.output(suppressMessages(trace("lfqFitCurves", print = FALSE,
        exit = quote(assign(".parrotfish_hit", hit, envir = globalenv())))))
  on.exit(suppressMessages(untrace("lfqFitCurves")))
  traced <- suppressMessages(lfqFitCurves(rs, par = par, agemax = agemax, flagging.out = flagging.out))
  stopifnot(identical(traced[c("Lt", "ESP", "fESP")], plain[c("Lt", "ESP", "fESP")]))
  get(".parrotfish_hit", envir = globalenv())
}

run_fitcurves <- function(case) {
  dir <- case_dir("fitcurves", case$case)
  lfq <- load_lfq(case$source)
  write_wide(file.path(dir, "input.csv"), lfq$midLengths, lfq$dates, lfq$catch)

  # par: an R expression, evaluated with the data as lfq, giving one list or a list of lists
  pars <- eval(str2lang(case$par), list(lfq = lfq), globalenv())
  if (!is.null(names(pars))) pars <- list(pars)
  stopifnot(all(unlist(lapply(pars, names)) %in% FITCURVES_PARAMS))
  cell <- function(p, name) if (is.null(p[[name]])) "" else num(p[[name]])
  writeLines(c(paste(FITCURVES_PARAMS, collapse = ","),
               vapply(pars, function(p) paste(vapply(FITCURVES_PARAMS, function(n) cell(p, n), ""),
                                              collapse = ","), "")),
             file.path(dir, "par.csv"))
  agemax <- if (nzchar(case$agemax)) as.numeric(case$agemax) else NULL
  flagging.out <- as.logical(case$flagging_out)

  rs <- lfqRestructure(lfq, MA = as.numeric(case$MA), addl.sqrt = as.logical(case$addl_sqrt))
  fits <- lapply(pars, function(p) call_r(dir, case$case, function()
    lfqFitCurves(rs, par = p, agemax = agemax, flagging.out = flagging.out)))
  if (any(vapply(fits, is.null, TRUE))) {
    stopifnot(length(pars) == 1) # a case that stops has one parameter set
    return(invisible())
  }
  rows <- vapply(seq_along(pars), function(i) {
    fit <- fits[[i]]
    hit <- fit_hit(rs, pars[[i]], agemax, flagging.out, fit)
    cells <- which(hit != 0)
    paste(num(fit$agemax), fit$ncohort, nrow(fit$Lt), num(fit$ESP), num(fit$fASP), num(fit$fESP),
          if (length(cells) == 0) "" else paste(paste0(cells, ":", num(hit[cells])), collapse = " "),
          sep = ",")
  }, "")
  writeLines(c("agemax,ncohort,n_points,ESP,fASP,fESP,hit", rows), file.path(dir, "scores.csv"))
  if (length(pars) == 1) {
    Lt <- fits[[1]]$Lt
    lines <- if (nrow(Lt) == 0) character(0) else
      paste(num(Lt$t), num(Lt$Lt), Lt$ct, num(Lt$rel.age), sep = ",")
    writeLines(c("t,Lt,ct,rel_age", lines), file.path(dir, "Lt.csv"))
  }
  cat(sprintf("%-26s %d parameter set(s), ESP %.6f\n", case$case, length(pars), fits[[1]]$ESP))
}

# The long CSV format of parrotfish-core's Measurements: a header naming the columns date
# (YYYY-MM-DD), length and, optionally, frequency; one row per measurement. Empty cells, NA
# and NaN are missing values.
read_long <- function(path) {
  raw <- read.csv(path, colClasses = "character", na.strings = character(0), strip.white = TRUE)
  to_num <- function(x) { x[x %in% c("", "NA", "NaN")] <- NA; as.numeric(x) }
  date <- raw$date
  date[date %in% c("", "NA")] <- NA
  data <- data.frame(date = as.Date(date), length = to_num(raw$length))
  if (!is.null(raw$frequency)) data$frequency <- to_num(raw$frequency)
  data
}

# Measurements: csv:<file> in input/ (long format), or extdata:<file>, an example file of
# TropFishR's vignette "Length-frequency data", read as the vignette reads it.
load_measurements <- function(source) {
  kind <- sub(":.*$", "", source)
  name <- sub("^[^:]*:", "", source)
  if (kind == "csv") return(read_long(file.path(REF, "input", name)))
  if (kind == "extdata") {
    path <- system.file("extdata", name, package = "TropFishR")
    if (name == "lfq1.csv") {
      raw <- read.csv(path)
      return(data.frame(date = as.Date(raw$date, format = "%d.%m.%Y"), length = raw$length))
    }
    if (name == "lfq2.csv") {
      raw <- read.csv2(path)
      return(data.frame(date = as.Date(raw$DATE, format = "%d/%m/%y"),
                        length = raw$Length_CM, frequency = raw$Frequency))
    }
  }
  stop("unknown source: ", source)
}

# lfqCreate's arguments are left out where the case's cell is empty, so R's defaults apply;
# options.csv records the values R used. plus_group is c(TRUE, <mid-length>), or left out.
run_lfqcreate <- function(case) {
  dir <- case_dir("lfqcreate", case$case)
  data <- load_measurements(case$source)
  use_freq <- as.logical(case$frequency)
  stopifnot(!is.na(use_freq), !use_freq || !is.null(data$frequency))
  if (!use_freq) data$frequency <- NULL
  cols <- list(date = ifelse(is.na(data$date), "NA", format(data$date, "%Y-%m-%d")),
               length = num(data$length))
  if (use_freq) cols$frequency <- num(data$frequency)
  writeLines(c(paste(names(cols), collapse = ","), do.call(paste, c(cols, sep = ","))),
             file.path(dir, "measurements.csv"))

  args <- list(data = data, Lname = "length", Dname = "date")
  if (use_freq) args$Fname <- "frequency"
  if (nzchar(case$bin_size)) args$bin_size <- as.numeric(case$bin_size)
  if (nzchar(case$Lmin)) args$Lmin <- as.numeric(case$Lmin)
  if (nzchar(case$length_unit)) args$length_unit <- case$length_unit
  if (nzchar(case$aggregate_dates)) args$aggregate_dates <- as.logical(case$aggregate_dates)
  if (nzchar(case$plus_group)) args$plus_group <- c(TRUE, as.numeric(case$plus_group))
  used <- function(name) if (is.null(args[[name]])) eval(formals(lfqCreate)[[name]]) else args[[name]]
  pg <- used("plus_group")
  writeLines(c("name,value",
               paste0("bin_size,", num(used("bin_size"))),
               paste0("Lmin,", num(used("Lmin"))),
               paste0("length_unit,", used("length_unit")),
               paste0("aggregate_dates,", toupper(used("aggregate_dates"))),
               paste0("plus_group,", if (isTRUE(as.logical(pg[1]))) num(pg[2]) else "FALSE")),
             file.path(dir, "options.csv"))

  res <- call_r(dir, case$case, function() do.call(lfqCreate, args))
  if (is.null(res)) return(invisible())
  stopifnot(inherits(res$dates, "Date"), is.matrix(res$catch))
  write_wide(file.path(dir, "catch.csv"), res$midLengths, res$dates, res$catch)
  cat(sprintf("%-26s %d x %d, %g fish\n", case$case, nrow(res$catch), ncol(res$catch),
              sum(res$catch)))
}

ELEFAN_GA_PARAMS <- c("Linf", "K", "t_anchor", "C", "ts")

run_elefan_ga <- function(case) {
  dir <- case_dir("elefan_ga", case$case)
  lfq <- load_lfq(case$source)
  write_wide(file.path(dir, "input.csv"), lfq$midLengths, lfq$dates, lfq$catch)

  # low_par, up_par: R expressions, evaluated with the data as lfq (powell_wetherall's plot
  # goes to a null device)
  bounds_arg <- function(text) {
    if (!nzchar(text)) return(NULL)
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    p <- eval(str2lang(text), list(lfq = lfq), globalenv())
    stopifnot(all(names(p) %in% ELEFAN_GA_PARAMS))
    lapply(p, as.numeric)
  }
  args <- list(low_par = bounds_arg(case$low_par), up_par = bounds_arg(case$up_par))
  args <- args[!vapply(args, is.null, TRUE)]
  for (name in c("seasonalised", "addl_sqrt", "flagging_out")) {
    if (nzchar(case[[name]])) args[[sub("_", ".", name)]] <- as.logical(case[[name]])
  }
  for (name in c("popSize", "maxiter", "run", "pmutation", "pcrossover", "elitism", "MA",
                 "agemax", "seed")) {
    if (nzchar(case[[name]])) args[[name]] <- as.numeric(case[[name]])
  }
  arg_rows <- unlist(lapply(names(args), function(nm) {
    v <- args[[nm]]
    if (is.list(v)) paste0(sub("_par$", "", nm), "_", names(v), ",", num(unlist(v)))
    else paste(nm, if (is.logical(v)) toupper(as.character(v)) else num(v), sep = ",")
  }))
  writeLines(c("name,value", arg_rows), file.path(dir, "args.csv"))

  # ga()'s result and the bounds, read from ELEFAN_GA's frame by a trace on exit
  if (exists(".parrotfish_ga", envir = globalenv())) rm(".parrotfish_ga", envir = globalenv())
  capture.output(suppressMessages(trace("ELEFAN_GA", print = FALSE,
        exit = quote(if (exists("fit", inherits = FALSE))
          assign(".parrotfish_ga", list(fit = fit, lower = min, upper = max), envir = globalenv())))))
  on.exit(suppressMessages(untrace("ELEFAN_GA")))
  time <- system.time(res <- call_r(dir, case$case, function() {
    out <- NULL
    capture.output(out <- do.call(ELEFAN_GA, c(list(lfq = lfq), args,
      list(parallel = FALSE, monitor = FALSE, plot = FALSE, plot.score = FALSE))))
    list(out = out, state = .Random.seed[-1])
  }))[["elapsed"]]
  if (is.null(res)) return(invisible())
  out <- res$out
  ga <- get(".parrotfish_ga", envir = globalenv())
  fit <- ga$fit

  writeLines(c("state", sprintf("%d", res$state)), file.path(dir, "state.csv"))
  nvars <- length(ga$lower)
  writeLines(c("name,lower,upper", paste(ELEFAN_GA_PARAMS[seq_len(nvars)], num(ga$lower), num(ga$upper),
                                         sep = ",")),
             file.path(dir, "bounds.csv"))
  writeLines(c("name,value", paste(names(out$par), num(unlist(out$par)), sep = ",")),
             file.path(dir, "par.csv"))
  writeLines(c("Rn_max,ncohort,agemax,iter",
               paste(num(out$Rn_max), out$ncohort, num(out$agemax), fit@iter, sep = ",")),
             file.path(dir, "result.csv"))
  writeLines(c("max,mean", paste(num(fit@summary[, "max"]), num(fit@summary[, "mean"]), sep = ",")),
             file.path(dir, "summary.csv"))
  write_rows(file.path(dir, "solution.csv"), fit@solution)
  write_rows(file.path(dir, "population.csv"), fit@population)
  writeLines(c("fitness", num(fit@fitness)), file.path(dir, "fitness.csv"))
  cat(sprintf("%-26s %d generations, %d solution(s), Rn_max %.6f, %.1f s\n", case$case, fit@iter,
              nrow(fit@solution), out$Rn_max, time))
}

# optimise: R's optimize() (stats, R 4.6.1: Brent_fmin in src/library/stats/src/optimize.c),
# which ELEFAN calls with maximum = TRUE and tol = 0.001. The functions use + - * /, abs and
# floor only, so the Rust test computes the same values bit for bit; each returns Inf, NaN or a
# finite value as the case needs.
OPTIMISE_FUNCTIONS <- list(
  quad = function(x) (x - 1/3) * (x - 1/3),
  quad_max = function(x) -(x - 0.7) * (x - 0.7) + 2,
  abs_kink = function(x) abs(x - 0.3),
  cubic = function(x) x * x * x - 2 * x,
  steps = function(x) floor(7 * x),
  steps_max = function(x) -abs(floor(10 * x) - 6),
  flat = function(x) 0 * x,
  edge = function(x) x,
  wiggle = function(x) (x - 0.2) * (x - 0.5) * (x - 0.9) * (x - 0.3) + floor(50 * x) / 1000,
  inf_right = function(x) if (x > 0.5) Inf else (x - 0.2) * (x - 0.2),
  nan_left = function(x) if (x < 0.3) NaN else (x - 0.6) * (x - 0.6),
  neg_inf = function(x) if (x > 0.9) -Inf else (x - 0.4) * (x - 0.4)
)

run_optimise <- function(case) {
  dir <- case_dir("optimise", case$case)
  f <- OPTIMISE_FUNCTIONS[[case$f]]
  stopifnot(is.function(f))
  lower <- eval_r(case$lower)
  upper <- eval_r(case$upper)
  maximum <- as.logical(case$maximum)
  tol <- if (nzchar(case$tol)) eval_r(case$tol) else .Machine$double.eps^0.25
  writeLines(c("name,value", paste0("lower,", num(lower)), paste0("upper,", num(upper)),
               paste0("tol,", num(tol)), paste0("maximum,", maximum)),
             file.path(dir, "input.csv"))
  xs <- numeric(0)
  g <- function(x) { xs <<- c(xs, x); f(x) }
  res <- call_r(dir, case$case, function()
    optimize(g, lower = lower, upper = upper, maximum = maximum, tol = tol))
  if (is.null(res)) return(invisible())
  writeLines(c("x", num(xs)), file.path(dir, "evals.csv"))
  writeLines(c("name,value", paste(names(res), num(unlist(res)), sep = ",")),
             file.path(dir, "result.csv"))
  cat(sprintf("%-26s %d evaluations, %s %.10g\n", case$case, length(xs), names(res)[1], res[[1]]))
}

# ascharacter: R's as.character() of doubles (StringFromReal, src/main/printutils.c, with
# formatReal at 15 digits) and as.numeric() of the strings (R_strtod, src/main/util.c), which
# ELEFAN goes through when it takes Linf, K and t_anchor from the dimnames of its score matrix.
run_ascharacter <- function(case) {
  dir <- case_dir("ascharacter", case$case)
  x <- eval_r(case$x)
  stopifnot(is.double(x))
  chr <- as.character(x)
  stopifnot(!any(grepl(",", chr[!is.na(chr)])))
  back <- as.numeric(chr)
  writeLines(c("x,chr,num", paste(num(x), ifelse(is.na(chr), "NA", chr), num(back), sep = ",")),
             file.path(dir, "values.csv"))
  cat(sprintf("%-26s %d values\n", case$case, length(x)))
}

# elefan: ELEFAN(), the response surface analysis and K-scan. The arguments: an empty cell takes
# R's default; Linf_fix, Linf_range, K_range, cross_date and cross_midLength are R expressions,
# evaluated with the data as lfq. Every call of lfqFitCurves (every evaluation of optimise's
# objective, and the final fit) is read by a trace on exit, and the traced run must give the same
# results as the plain one.
ELEFAN_ARGS <- c("Linf_fix", "Linf_range", "K_range", "C", "ts", "agemax", "cross_date",
                 "cross_midLength")

run_elefan <- function(case) {
  dir <- case_dir("elefan", case$case)
  lfq <- load_lfq(case$source)
  write_wide(file.path(dir, "input.csv"), lfq$midLengths, lfq$dates, lfq$catch)

  ev <- function(text) eval(str2lang(text), list(lfq = lfq), globalenv())
  args <- list(lfq = lfq, MA = as.numeric(case$MA), addl.sqrt = as.logical(case$addl_sqrt),
               flagging.out = as.logical(case$flagging_out), method = case$method,
               cross.max = as.logical(case$cross_max),
               hide.progressbar = TRUE, plot = FALSE, plot.score = FALSE)
  given <- character(0)
  for (name in ELEFAN_ARGS) {
    if (!nzchar(case[[name]])) next
    value <- ev(case[[name]])
    args[[switch(name, cross_date = "cross.date", cross_midLength = "cross.midLength", name)]] <- value
    given <- c(given, paste(name, if (inherits(value, "Date")) format(value, "%Y-%m-%d") else num(value),
                            sep = ","))
  }
  writeLines(c("name,value", given), file.path(dir, "args.csv"))

  # ELEFAN prints a message on stdout; the progress bar is hidden and nothing is plotted
  run <- function() { capture.output(res <- do.call(ELEFAN, args)); res }
  plain <- call_r(dir, case$case, run)
  if (is.null(plain)) return(invisible())

  pf <- new.env()
  pf$rows <- list()
  capture.output(suppressMessages(trace("lfqFitCurves", where = asNamespace("TropFishR"), print = FALSE,
        exit = quote({
          e <- get(".parrotfish_elefan", envir = globalenv())
          e$rows[[length(e$rows) + 1L]] <- c(par$Linf, par$K, par$t_anchor, agemax, ESP)
        }))))
  assign(".parrotfish_elefan", pf, envir = globalenv())
  traced <- tryCatch(suppressWarnings(run()),
                     finally = suppressMessages(untrace("lfqFitCurves", where = asNamespace("TropFishR"))))
  stopifnot(identical(traced[c("score_mat", "par", "Rn_max", "ncohort", "agemax")],
                      plain[c("score_mat", "par", "Rn_max", "ncohort", "agemax")]))
  rows <- do.call(rbind, pf$rows)
  writeLines(c("Linf,K,t_anchor,agemax,ESP",
               apply(rows, 1, function(r) paste(num(r), collapse = ","))),
             file.path(dir, "evals.csv"))

  sm <- plain$score_mat
  writeLines(c(paste(c("K", colnames(sm)), collapse = ","),
               vapply(seq_len(nrow(sm)), function(i) paste(c(rownames(sm)[i], num(sm[i, ])), collapse = ","), "")),
             file.path(dir, "score_mat.csv"))
  p <- plain$par
  writeLines(c("name,value",
               paste0(c("Linf", "K", "t_anchor", "C", "ts", "phiL"), ",",
                      num(c(p$Linf, p$K, p$t_anchor, p$C, p$ts, p$phiL))),
               paste0("Rn_max,", num(plain$Rn_max)), paste0("fESP,", num(plain$fESP)),
               paste0("ncohort,", num(plain$ncohort)), paste0("agemax,", num(plain$agemax)),
               paste0("ASP,", num(plain$ASP))),
             file.path(dir, "result.csv"))
  cat(sprintf("%-26s %d x %d grid, %d fits, Rn_max %.3f at Linf %g, K %g\n", case$case,
              ncol(sm), nrow(sm), nrow(rows), plain$Rn_max, p$Linf, p$K))
}

# lfqModify's arguments are left out where the case's cell is empty, so R's defaults apply;
# options.csv records the values R used. years is an R expression.
run_lfqmodify <- function(case) {
  dir <- case_dir("lfqmodify", case$case)
  lfq <- load_lfq(case$source)
  write_wide(file.path(dir, "input.csv"), lfq$midLengths, lfq$dates, lfq$catch)

  args <- list(lfq = lfq)
  if (nzchar(case$bin_size)) args$bin_size <- as.numeric(case$bin_size)
  if (nzchar(case$aggregate)) args$aggregate <- case$aggregate
  if (nzchar(case$plus_group)) args$plus_group <- as.numeric(case$plus_group)
  if (nzchar(case$minDate)) args$minDate <- as.Date(case$minDate)
  if (nzchar(case$maxDate)) args$maxDate <- as.Date(case$maxDate)
  if (nzchar(case$years)) args$years <- eval_r(case$years)
  if (nzchar(case$Lmin)) args$Lmin <- as.numeric(case$Lmin)
  if (nzchar(case$Lmax)) args$Lmax <- as.numeric(case$Lmax)
  used <- function(name) if (is.null(args[[name]])) eval(formals(lfqModify)[[name]]) else args[[name]]
  date_or_na <- function(d) if (is.na(d)) "NA" else format(d, "%Y-%m-%d")
  pg <- used("plus_group")
  writeLines(c("name,value",
               paste0("bin_size,", num(used("bin_size"))),
               paste0("aggregate,", used("aggregate")),
               paste0("plus_group,", if (isFALSE(pg)) "FALSE" else num(pg)),
               paste0("minDate,", date_or_na(used("minDate"))),
               paste0("maxDate,", date_or_na(used("maxDate"))),
               paste0("years,", num(used("years"))),
               paste0("Lmin,", num(used("Lmin"))),
               paste0("Lmax,", num(used("Lmax")))),
             file.path(dir, "options.csv"))

  res <- call_r(dir, case$case, function() do.call(lfqModify, args))
  if (is.null(res)) return(invisible())
  stopifnot(inherits(res$dates, "Date"))
  catch <- res$catch
  nl <- length(res$midLengths)
  nd <- length(res$dates)
  if (!is.matrix(catch)) {
    if (nd == 1 && length(catch) == nl) catch <- matrix(catch, ncol = 1)
    else if (nl == 1 && length(catch) == nd) catch <- matrix(catch, nrow = 1)
  }
  if (nl == 0 || nd == 0 || !is.matrix(catch)) {
    shape <- sprintf("%d counts, %d mid-lengths, %d dates", length(catch), nl, nd)
    writeLines(shape, file.path(dir, "shape.txt"))
    cat(sprintf("%-26s %s\n", case$case, shape))
    return(invisible())
  }
  write_wide(file.path(dir, "catch.csv"), res$midLengths, res$dates, catch)
  cat(sprintf("%-26s %d x %d (%s), %g fish\n", case$case, nrow(catch), ncol(catch),
              class(res$catch)[1], sum(catch, na.rm = TRUE)))
}

# VBGF(param, L = L): the param list as for run_vbgf, and the lengths.
run_ageatlength <- function(case) {
  dir <- case_dir("ageatlength", case$case)
  param <- list()
  for (name in VBGF_PARAMS) {
    if (is.na(case[[name]]) || nzchar(case[[name]])) param[[name]] <- as.numeric(case[[name]])
  }
  L <- eval_r(case$L)
  stopifnot(is.numeric(L))
  writeLines(c("name,value", paste(names(param), num(unlist(param)), sep = ",")),
             file.path(dir, "param.csv"))
  writeLines(c("L", num(L)), file.path(dir, "L.csv"))

  t <- call_r(dir, case$case, function() VBGF(param, L = L))
  if (is.null(t)) return(invisible())
  stopifnot(is.numeric(t), length(t) == length(L))
  writeLines(c("t", num(t)), file.path(dir, "t.csv"))
  cat(sprintf("%-26s %d lengths\n", case$case, length(L)))
}

# catchCurve's data sets, as TropFishR's tests and vignette make them.
# test-mortality.R: length classes of 2 cm with the numbers dying in each class for a known Z.
make_length_catch <- function(Z = 0.8, Linf = 60, K = 0.4) {
  ml <- seq(5, 55, 2)
  t_low <- -log(1 - (ml - 1) / Linf) / K
  t_up <- -log(1 - (ml + 1) / Linf) / K
  list(midLengths = ml, Linf = Linf, K = K,
       catch = 1e5 * (exp(-Z * t_low) - exp(-Z * t_up)))
}
# test-mortality.R: synLFQ7 with growth parameters and a plus group.
cc_lfq7 <- function() {
  lfq <- synLFQ7
  lfq$par <- list(Linf = 123, K = 0.2, t0 = 0)
  lfqModify(lfq, plus_group = lfq$midLengths[max(which(lfq$midLengths < 123))])
}
# The tutorial vignette: synLFQ7 in 2 cm classes, with the parameters of its lfqFitCurves
# example in place of ELEFAN_GA's, a plus group, and the catch summed per year.
cc_vignette <- function() {
  lfq_bin2 <- lfqModify(synLFQ7, bin_size = 2)
  lfq_bin2 <- lfqModify(lfq_bin2, par = list(Linf = 123, K = 0.2, t_anchor = 0.25, C = 0.3, ts = 0))
  plus_group <- lfq_bin2$midLengths[max(which(lfq_bin2$midLengths < lfq_bin2$par$Linf))]
  lfqModify(lfq_bin2, vectorise_catch = TRUE, plus_group = plus_group)
}

# catchCurve for length-frequency or age data. source is an R expression giving the param
# list; the other columns are catchCurve's arguments (empty: R's default).
run_catchcurve <- function(case) {
  dir <- case_dir("catchcurve", case$case)
  param <- eval_r(case$source)
  age <- "age" %in% names(param)
  catch <- param$catch
  if (is.matrix(catch) || is.data.frame(catch)) {
    # catchCurve treats a data frame as a matrix, except in the cumulative catch curve with
    # constant parameter system (age data)
    header <- paste0(if (is.data.frame(catch)) "frame" else "catch", seq_len(ncol(catch)))
    catch <- as.matrix(catch)
  } else {
    stopifnot(is.numeric(catch))
    catch <- matrix(catch, ncol = 1)
    header <- "catch"
  }
  # Two files, as the catch can have another length than the classes.
  if (age) {
    # catchCurve takes the ages as text (as.character): numeric ages at full precision, for
    # Rust to convert as R does, character ones as given
    stopifnot(!("midLengths" %in% names(param)))
    if (is.character(param$age)) {
      stopifnot(!any(grepl(",", param$age)))
      writeLines(c("label", ifelse(is.na(param$age), "NA", param$age)), file.path(dir, "ages.csv"))
    } else {
      writeLines(c("age", num(param$age)), file.path(dir, "ages.csv"))
    }
  } else {
    stopifnot(is.numeric(param$midLengths))
    writeLines(c("length", num(param$midLengths)), file.path(dir, "midlengths.csv"))
  }
  writeLines(c(paste(header, collapse = ","),
               vapply(seq_len(nrow(catch)), function(i) paste(num(catch[i, ]), collapse = ","), "")),
             file.path(dir, "catch.csv"))

  # The growth parameters as catchCurve takes them (lines 345-357): from par if the data has
  # it, else from the data; t0, C and ts default to 0.
  src <- if ("par" %in% names(param)) param$par else param
  val <- function(name, default) {
    v <- if (name %in% names(src)) src[[name]] else default
    if (is.null(v)) NA_real_ else as.numeric(v[1])
  }
  growth <- c(Linf = val("Linf", NULL), K = val("K", NULL), t0 = val("t0", 0),
              C = val("C", 0), ts = val("ts", 0))
  # catchCurve does not read them for age data
  lines <- if (age) character(0) else paste(names(growth), num(growth), sep = ",")
  if ("M" %in% names(param) && length(param$M) == 1) lines <- c(lines, paste0("M,", num(param$M)))
  writeLines(c("name,value", lines), file.path(dir, "param.csv"))

  catch_columns <- if (nzchar(case$catch_columns)) eval_r(case$catch_columns) else NA
  reg_int <- if (nzchar(case$reg_int)) eval_r(case$reg_int) else NULL
  reg_num <- if (nzchar(case$reg_num)) as.numeric(case$reg_num) else 1
  cumulative <- as.logical(case$cumulative)
  calc_ogive <- as.logical(case$calc_ogive)
  auto <- as.logical(case$auto)
  # binSize: R's default NA when the case leaves it empty (and then not in options.csv)
  binSize <- if (nzchar(case$binSize)) eval_r(case$binSize) else NA
  ri <- if (is.null(reg_int)) "" else if (is.list(reg_int))
    paste(vapply(reg_int, function(x) paste(num(x), collapse = " "), ""), collapse = ";") else
    paste(num(reg_int), collapse = " ")
  writeLines(c("name,value",
               paste0("catch_columns,", paste(num(catch_columns), collapse = " ")),
               paste0("cumulative,", toupper(cumulative)),
               paste0("calc_ogive,", toupper(calc_ogive)),
               paste0("reg_int,", ri),
               paste0("reg_num,", num(reg_num)),
               paste0("auto,", toupper(auto)),
               if (nzchar(case$binSize)) paste0("binSize,", num(binSize))),
             file.path(dir, "options.csv"))

  res <- call_r(dir, case$case, function()
    catchCurve(param, catch_columns = catch_columns, cumulative = cumulative,
               calc_ogive = calc_ogive, reg_int = reg_int, reg_num = reg_num, auto = auto,
               binSize = binSize, plot = FALSE))
  if (is.null(res)) return(invisible())

  if (!is.na(binSize)) {
    rb <- if (is.matrix(res$catch)) res$catch else matrix(res$catch, ncol = 1)
    head <- if (is.matrix(res$catch)) paste0("catch", seq_len(ncol(rb))) else "catch"
    writeLines(c(paste(c("length", head), collapse = ","),
                 vapply(seq_len(nrow(rb)), function(i)
                   paste(num(c(res$midLengths[i], rb[i, ])), collapse = ","), "")),
               file.path(dir, "rebinned.csv"))
  }

  if (age) {
    # lines 437-462: the constant parameter system (a catch matrix without catch_columns)
    # takes ln C against the ages, as the cumulative catch curve does
    constant <- is.na(catch_columns[1]) && (is.matrix(param$catch) || is.data.frame(param$catch))
    xname <- if (constant && !cumulative) "classes.num" else "tplusdt_2"
    yname <- if (constant || cumulative) "lnC" else "lnC_dt"
  } else {
    xname <- if (cumulative) "ln_Linf_L" else "t_midL"
    yname <- if (cumulative) "lnC" else "lnC_dt"
  }
  writeLines(c("x,y", paste(num(res[[xname]]), num(res[[yname]]), sep = ",")),
             file.path(dir, "points.csv"))

  # The results are read by position, after linear_mod (an lm object or a list), as up to
  # TropFishR 15cf896 catchCurve renamed every element of its result equal to L50, L75 or L95.
  several <- reg_num > 1
  at <- match("linear_mod", names(res))
  mods <- if (several) res$linear_mod else list(res$linear_mod)
  cutters <- if (several) res$reg_int else list(res$reg_int)
  get_i <- function(x, i) if (several) x[[i]] else x
  res_Z <- res[[at + 1]]; res_se <- res[[at + 2]]; res_ci <- res[[at + 3]]
  rows <- vapply(seq_len(reg_num), function(i) {
    s <- suppressWarnings(summary(mods[[i]]))
    co <- s$coefficients
    fm <- if (is.null(res$FM)) NA else res$FM[[i]]
    paste(num(cutters[[i]][1]), num(cutters[[i]][2]), num(co[1]), num(co[2]), num(co[4]),
          num(s$r.squared), s$df[2], num(get_i(res_Z, i)), num(get_i(res_se, i)),
          num(get_i(res_ci, i)[1]), num(get_i(res_ci, i)[2]), num(fm),
          sep = ",")
  }, "")
  writeLines(c("from,to,intercept,slope,se_slope,r_squared,df,Z,se,ci_low,ci_high,FM", rows),
             file.path(dir, "lines.csv"))

  if (calc_ogive) {
    # intercept, linear_mod_sel, Sobs, ln_1_S_1, Sest, t50, t75, t95 and, for length data,
    # L50, L75, L95 (lines 674-685), by position; r_name records the names R gives them.
    sel <- match("linear_mod_sel", names(res))
    lengths <- !age
    stopifnot(length(res) == sel + if (lengths) 9 else 6)
    co <- suppressWarnings(summary(res[[sel]]))$coefficients
    pos <- c(intercept = sel - 1, t50 = sel + 4, t75 = sel + 5, t95 = sel + 6,
             if (lengths) c(L50 = sel + 7, L75 = sel + 8, L95 = sel + 9))
    rows <- c(paste0("intercept,", num(res[[pos[["intercept"]]]]), ",", names(res)[pos[["intercept"]]]),
              paste0("T1,", num(co[1]), ","), paste0("T2,", num(abs(co[2])), ","),
              vapply(names(pos)[-1], function(n)
                paste(n, num(res[[pos[[n]]]]), names(res)[pos[[n]]], sep = ","), ""))
    writeLines(c("name,value,r_name", rows), file.path(dir, "ogive.csv"))
    writeLines(c("Sobs,ln_1_S_1", paste(num(res[[sel + 1]]), num(res[[sel + 2]]), sep = ",")),
               file.path(dir, "sobs.csv"))
    writeLines(c("Sest", num(res[[sel + 3]])), file.path(dir, "sest.csv"))
  }
  cat(sprintf("%-26s %d points, Z %s\n", case$case, length(res[[xname]]),
              paste(format(unlist(res_Z), digits = 6), collapse = " ")))
}

# gensa: GenSA::GenSA on test functions, to check the Rust port of GenSA's engine and its
# L-BFGS-B. GenSA 1.1.15 ignores control$seed (Engine::initialize resets the seed to -100377),
# so every run is deterministic. The functions use + - * / and floor only, so the Rust side
# computes the same values bit for bit.
GENSA_FN <- list(
  quad2 = function(x) (x[1] - 0.3) * (x[1] - 0.3) + 2 * (x[2] + 1.2) * (x[2] + 1.2),
  quad5 = function(x) {
    s <- 0
    for (i in 1:5) s <- s + i * (x[i] - i / 10) * (x[i] - i / 10)
    s
  },
  rosen3 = function(x) {
    100 * (x[2] - x[1] * x[1]) * (x[2] - x[1] * x[1]) + (1 - x[1]) * (1 - x[1]) +
      100 * (x[3] - x[2] * x[2]) * (x[3] - x[2] * x[2]) + (1 - x[2]) * (1 - x[2])
  },
  # the minimum is outside the box: L-BFGS-B ends on the bounds
  quad_out = function(x) (x[1] - 6) * (x[1] - 6) + (x[2] + 7) * (x[2] + 7) + x[1] * x[2],
  # piecewise constant, like ELEFAN's score: the gradient is 0 almost everywhere
  step2 = function(x) floor(3 * x[1]) * floor(3 * x[1]) / 9 + floor(2 * x[2] + 0.5) * floor(2 * x[2] + 0.5) / 4
)

run_gensa <- function(case) {
  dir <- case_dir("gensa", case$case)
  par <- as.numeric(eval_r(case$par))
  lower <- as.numeric(eval_r(case$lower))
  upper <- as.numeric(eval_r(case$upper))
  control <- list(maxit = as.numeric(case$maxit))
  for (name in c("temperature", "nb.stop.improvement", "max.call")) {
    col <- gsub(".", "_", name, fixed = TRUE)
    if (nzchar(case[[col]])) control[[name]] <- as.numeric(case[[col]])
  }
  writeLines(c("name,value", paste0("fn,", case$fn), paste0("par,", num(par)),
               paste0("lower,", num(lower)), paste0("upper,", num(upper)),
               paste0(names(control), ",", num(unlist(control)))),
             file.path(dir, "input.csv"))
  f <- GENSA_FN[[case$fn]]
  calls <- new.env()
  calls$rows <- list()
  fn <- function(x) {
    v <- f(x)
    calls$rows[[length(calls$rows) + 1]] <- c(x, v)
    v
  }
  res <- call_r(dir, case$case, function() GenSA::GenSA(par = par, fn = fn, lower = lower,
                                                        upper = upper, control = control))
  if (is.null(res)) return(invisible())
  rows <- do.call(rbind, calls$rows)
  writeLines(c(paste(c(paste0("x", seq_along(par)), "f"), collapse = ","),
               apply(rows, 1, function(r) paste(num(r), collapse = ","))),
             file.path(dir, "trace.csv"))
  writeLines(c("value,counts", paste(num(res$value), res$counts, sep = ",")),
             file.path(dir, "result.csv"))
  writeLines(c("par", num(res$par)), file.path(dir, "par.csv"))
  cat(sprintf("%-26s %d evaluations, value %.6g\n", case$case, res$counts, res$value))
}

# elefansa: ELEFAN_SA with maxit and SA_time = NULL, so that the run is reproducible (GenSA's
# own seed is fixed, see gensa). A case with starts = "a:b" runs once per seed s in a:b from a
# random start: set.seed(s), then each parameter drawn uniformly between its bounds (in the
# order Linf, K, t_anchor, C, ts), passed as init_par. The evaluations of the score are read
# by a trace on lfqFitCurves's exit (the last call, after GenSA, is ELEFAN_SA's final fit).
SA_PARAMS <- c("Linf", "K", "t_anchor", "C", "ts")

# ELEFAN_SA's bounds (lines 192-233): the list's entry, or the default.
sa_bounds <- function(lfq, low_par, up_par) {
  Linf_est <- lfq$midLengths[length(lfq$midLengths)]
  low_all <- list(Linf = Linf_est * 0.5, K = 0.01, t_anchor = 0, C = 0, ts = 0)
  up_all <- list(Linf = Linf_est * 1.5, K = 1, t_anchor = 1, C = 1, ts = 1)
  pick <- function(l, all, p) if (p %in% names(l)) l[[p]] else all[[p]]
  list(low = vapply(SA_PARAMS, function(p) pick(low_par, low_all, p), 0),
       up = vapply(SA_PARAMS, function(p) pick(up_par, up_all, p), 0))
}

run_elefansa <- function(case) {
  dir <- case_dir("elefansa", case$case)
  lfq <- load_lfq(case$source)
  write_wide(file.path(dir, "input.csv"), lfq$midLengths, lfq$dates, lfq$catch)

  args <- list(lfq = lfq, MA = as.numeric(case$MA), addl.sqrt = as.logical(case$addl_sqrt),
               seasonalised = as.logical(case$seasonalised), SA_time = NULL,
               maxit = as.numeric(case$maxit), verbose = FALSE, plot.score = FALSE)
  opt <- function(col, name, conv) if (nzchar(case[[col]])) args[[name]] <<- conv(case[[col]])
  opt("nb_stop_improvement", "nb.stop.improvement", as.numeric)
  opt("SA_temp", "SA_temp", as.numeric)
  opt("agemax", "agemax", as.numeric)
  opt("flagging_out", "flagging.out", as.logical)
  lists <- list()
  for (which in c("init_par", "low_par", "up_par")) {
    if (nzchar(case[[which]])) {
      lists[[which]] <- eval_r(case[[which]])
      args[which] <- list(lists[[which]])
    }
  }
  writeLines(c("name,value",
               paste0("MA,", case$MA), paste0("addl_sqrt,", toupper(case$addl_sqrt)),
               paste0("seasonalised,", toupper(case$seasonalised)), paste0("maxit,", case$maxit),
               paste0("nb_stop_improvement,", case$nb_stop_improvement),
               paste0("SA_temp,", case$SA_temp), paste0("agemax,", case$agemax),
               paste0("flagging_out,", toupper(case$flagging_out))),
             file.path(dir, "options.csv"))
  par_row <- function(which) {
    if (!which %in% names(lists)) return(NULL)
    l <- lists[[which]]
    if (is.null(l)) return(paste0(which, ",NULL,,,,"))
    paste(c(which, vapply(SA_PARAMS, function(p) if (p %in% names(l)) num(l[[p]]) else "", "")),
          collapse = ",")
  }
  writeLines(c(paste(c("which", SA_PARAMS), collapse = ","),
               unlist(lapply(c("init_par", "low_par", "up_par"), par_row))),
             file.path(dir, "par.csv"))

  starts <- if (nzchar(case$starts)) eval_r(case$starts) else NA
  bounds <- sa_bounds(lfq, lists$low_par, lists$up_par)
  rows <- character(0)
  rn <- numeric(0)
  for (s in starts) {
    run_args <- args
    if (!is.na(s)) {
      set.seed(s)
      n <- if (as.logical(case$seasonalised)) 5 else 3
      init <- vapply(seq_len(n), function(i) runif(1, bounds$low[i], bounds$up[i]), 0)
      run_args$init_par <- as.list(setNames(init, SA_PARAMS[seq_len(n)]))
    }
    evals <- new.env()
    evals$rows <- list()
    rec <- function(par, fESP) {
      v <- function(p) if (is.null(par[[p]])) NA_real_ else par[[p]]
      evals$rows[[length(evals$rows) + 1]] <- c(vapply(SA_PARAMS, v, 0), fESP)
    }
    assign(".parrotfish_sa_rec", rec, envir = globalenv())
    capture.output(suppressMessages(trace("lfqFitCurves", print = FALSE,
          exit = quote(.parrotfish_sa_rec(par, fESP)), where = asNamespace("TropFishR"))))
    res <- call_r(dir, case$case, function() {
      capture.output(r <- do.call(ELEFAN_SA, run_args))
      r
    })
    suppressMessages(untrace("lfqFitCurves", where = asNamespace("TropFishR")))
    if (is.null(res)) return(invisible())
    trace_rows <- evals$rows[-length(evals$rows)]  # the last call is ELEFAN_SA's final fit
    # the starting values ELEFAN_SA used (lines 173-189): the list's entry, or the default
    ip <- if ("init_par" %in% names(run_args)) run_args$init_par else eval(formals(ELEFAN_SA)$init_par)
    init_all <- list(Linf = lfq$midLengths[length(lfq$midLengths)], K = 0.5, t_anchor = 0.5,
                     C = 0, ts = 0)
    init_used <- vapply(SA_PARAMS, function(p) if (p %in% names(ip)) ip[[p]] else init_all[[p]], 0)
    pv <- function(p) if (is.null(res$par[[p]])) "" else num(res$par[[p]])
    rn <- c(rn, res$Rn_max)
    rows <- c(rows, paste(c(if (is.na(s)) "" else s, num(init_used),
                            vapply(c(SA_PARAMS, "phiL"), pv, ""), num(res$Rn_max), res$ncohort,
                            num(res$agemax), length(trace_rows)), collapse = ","))
    if (is.na(s)) {
      tr <- do.call(rbind, trace_rows)
      writeLines(c(paste(c(SA_PARAMS, "fESP"), collapse = ","),
                   apply(tr, 1, function(r) paste(num(r), collapse = ","))),
                 file.path(dir, "trace.csv"))
    }
  }
  writeLines(c(paste(c("start", paste0("init_", SA_PARAMS), SA_PARAMS, "phiL", "Rn_max", "ncohort",
                       "agemax", "evaluations"), collapse = ","), rows),
             file.path(dir, "runs.csv"))
  cat(sprintf("%-26s %d run(s), Rn_max %s\n", case$case, length(rows),
              paste(sprintf("%.4f", rn), collapse = " ")))
}

# lfqresample (lfqResample): set.seed(seed), then lfqResample(lfq, sampSize); or, with
# boot_seeds, lfqResample(lfq, boot = list(seed = <seeds>)), which sets each seed itself.
run_lfqresample <- function(case) {
  dir <- case_dir("lfqresample", case$case)
  lfq <- load_lfq(case$source)
  write_wide(file.path(dir, "input.csv"), lfq$midLengths, lfq$dates, lfq$catch)

  args <- list(lfq = lfq)
  if (nzchar(case$sampSize)) args$sampSize <- as.numeric(case$sampSize)
  seeds <- if (nzchar(case$boot_seeds)) eval_r(case$boot_seeds) else NULL
  if (!is.null(seeds)) args$boot <- list(seed = seeds)
  writeLines(c("name,value",
               if (nzchar(case$seed)) paste0("seed,", num(as.numeric(case$seed))),
               paste0("sampSize,", num(if (is.null(args$sampSize)) NA else args$sampSize)),
               if (!is.null(seeds)) paste0("boot_seed,", num(seeds))),
             file.path(dir, "options.csv"))

  res <- call_r(dir, case$case, function() {
    if (nzchar(case$seed)) set.seed(as.numeric(case$seed))
    out <- do.call(lfqResample, args)
    list(out = out, state = .Random.seed[-1])
  })
  if (is.null(res)) return(invisible())
  writeLines(c("state", sprintf("%d", res$state)), file.path(dir, "state.csv"))
  out <- if (is.null(seeds)) list(res$out) else res$out
  for (I in seq_along(out)) {
    o <- out[[I]]
    stopifnot(is.matrix(o$catch), identical(o$midLengths, lfq$midLengths))
    write_wide(file.path(dir, if (is.null(seeds)) "catch.csv" else sprintf("catch_%d.csv", I)),
               o$midLengths, o$dates, o$catch)
  }
  cat(sprintf("%-26s %d data set(s), %g fish in the first\n", case$case, length(out),
              sum(out[[1]]$catch)))
}

# elefan_ga_boot (ELEFAN_GA_boot): the resamples' fits, read from bootSummary's argument (res,
# unrounded) by a trace on entry; with parallel = FALSE, each resample's data (lfqResample's
# result), generations and generator state, read by traces on exit of lfqResample and
# ELEFAN_GA; and what ELEFAN_GA_boot returns.
run_elefan_ga_boot <- function(case) {
  dir <- case_dir("elefan_ga_boot", case$case)
  lfq <- load_lfq(case$source)
  write_wide(file.path(dir, "input.csv"), lfq$midLengths, lfq$dates, lfq$catch)

  bounds_arg <- function(text) {
    if (!nzchar(text)) return(NULL)
    p <- eval(str2lang(text), list(lfq = lfq), globalenv())
    stopifnot(all(names(p) %in% ELEFAN_GA_PARAMS))
    lapply(p, as.numeric)
  }
  args <- list(low_par = bounds_arg(case$low_par), up_par = bounds_arg(case$up_par))
  args <- args[!vapply(args, is.null, TRUE)]
  for (name in c("seasonalised", "addl_sqrt", "flagging_out", "parallel")) {
    if (nzchar(case[[name]])) args[[sub("_", ".", name)]] <- as.logical(case[[name]])
  }
  for (name in c("popSize", "maxiter", "run", "pmutation", "pcrossover", "elitism", "MA",
                 "agemax", "seed", "nresamp", "bin_size")) {
    if (nzchar(case[[name]])) args[[name]] <- as.numeric(case[[name]])
  }
  arg_rows <- unlist(lapply(names(args), function(nm) {
    v <- args[[nm]]
    if (is.list(v)) paste0(sub("_par$", "", nm), "_", names(v), ",", num(unlist(v)))
    else paste(nm, if (is.logical(v)) toupper(as.character(v)) else num(v), sep = ",")
  }))
  writeLines(c("name,value", arg_rows), file.path(dir, "args.csv"))
  parallel <- isTRUE(args$parallel)
  if (parallel) args$no_cores <- 2

  for (v in c(".parrotfish_res", ".parrotfish_fits", ".parrotfish_lfqb")) {
    if (exists(v, envir = globalenv())) rm(list = v, envir = globalenv())
  }
  assign(".parrotfish_fits", list(), envir = globalenv())
  assign(".parrotfish_lfqb", list(), envir = globalenv())
  ns <- asNamespace("TropFishR")
  capture.output(suppressMessages({
    trace("bootSummary", where = ns, print = FALSE,
          tracer = quote(assign(".parrotfish_res", res, envir = globalenv())))
    trace("ELEFAN_GA", print = FALSE, exit = quote(if (exists("fit", inherits = FALSE))
      assign(".parrotfish_fits", c(get(".parrotfish_fits", envir = globalenv()),
        list(list(iter = fit@iter, nsol = nrow(fit@solution), ncohort = lfq$ncohort,
                  state = .Random.seed[-1]))), envir = globalenv())))
    trace("lfqResample", print = FALSE, exit = quote(if (!is.null(lfqList$midLengths))
      assign(".parrotfish_lfqb", c(get(".parrotfish_lfqb", envir = globalenv()),
        list(lfqList)), envir = globalenv())))
  }))
  on.exit(suppressMessages({
    untrace("bootSummary", where = ns)
    untrace("ELEFAN_GA")
    untrace("lfqResample")
  }))
  time <- system.time(res <- call_r(dir, case$case, function() {
    out <- NULL
    capture.output(out <- do.call(ELEFAN_GA_boot, c(list(lfq = lfq), args)))
    out
  }))[["elapsed"]]

  # the fits R made before it stopped (or all of them)
  fits <- get(".parrotfish_fits", envir = globalenv())
  lfqbs <- get(".parrotfish_lfqb", envir = globalenv())
  if (!parallel) {
    for (x in seq_along(lfqbs)) {
      write_wide(file.path(dir, sprintf("resample_%d.csv", x)), lfqbs[[x]]$midLengths,
                 lfqbs[[x]]$dates, lfqbs[[x]]$catch)
    }
    if (length(fits) > 0) {
      writeLines(c("x,iter,n_solutions,ncohort", vapply(seq_along(fits), function(x)
        paste(x, fits[[x]]$iter, fits[[x]]$nsol, fits[[x]]$ncohort, sep = ","), "")),
        file.path(dir, "fits.csv"))
      writeLines(c("x,state", unlist(lapply(seq_along(fits), function(x)
        paste(x, sprintf("%d", fits[[x]]$state), sep = ",")))),
        file.path(dir, "state.csv"))
    }
  }
  if (is.null(res)) return(invisible())

  raw <- do.call(rbind, get(".parrotfish_res", envir = globalenv()))
  nc <- ncol(raw)
  colnames(raw)[c(nc - 1, nc)] <- c("seed", "Rn_max")
  writeLines(c(paste(c("x", colnames(raw)), collapse = ","),
               vapply(seq_len(nrow(raw)), function(x) paste(c(x, num(raw[x, ])), collapse = ","), "")),
             file.path(dir, "resamples.csv"))
  # what ELEFAN_GA_boot returns besides bootRaw and seed (which resamples.csv has): the
  # summary (not ported yet, #30's follow-up), as what,name,value rows
  vec_rows <- function(what, v) paste(what, names(v), num(unname(v)), sep = ",")
  mat_rows <- function(what, m) unlist(lapply(rownames(m), function(r)
    paste(paste0(what, "_", r), colnames(m), num(m[r, ]), sep = ",")))
  writeLines(c("what,name,value",
               paste("Rn_max", seq_along(res$Rn_max), num(res$Rn_max), sep = ","),
               vec_rows("maxDen", res$maxDen), vec_rows("median", res$median),
               mat_rows("CI", res$CI), mat_rows("multiCI", res$multiCI)),
             file.path(dir, "boot.csv"))
  cat(sprintf("%-26s %d resamples, Rn_max %s, %.1f s\n", case$case, nrow(raw),
              paste(sprintf("%.3f", raw[, nc]), collapse = " "), time))
}

# elefan_sa_boot (ELEFAN_SA_boot, with maxit and SA_time = NULL, so that each resample's
# ELEFAN_SA is reproducible: GenSA's own seed is fixed, see gensa): the resamples' fits, read
# from bootSummary's argument (res, unrounded) by a trace on entry; with parallel = FALSE, each
# resample's data (lfqResample's result), the scores of its search and the generator's state,
# read by traces on exit of lfqResample, lfqFitCurves and ELEFAN_SA; and what ELEFAN_SA_boot
# returns.
run_elefan_sa_boot <- function(case) {
  dir <- case_dir("elefan_sa_boot", case$case)
  lfq <- load_lfq(case$source)
  write_wide(file.path(dir, "input.csv"), lfq$midLengths, lfq$dates, lfq$catch)

  par_arg <- function(text) {
    p <- eval(str2lang(text), list(lfq = lfq), globalenv())
    stopifnot(all(names(p) %in% SA_PARAMS))
    lapply(p, as.numeric)
  }
  args <- list(SA_time = NULL)
  init_null <- case$init_par == "NULL"
  if (init_null) args["init_par"] <- list(NULL)
  else if (nzchar(case$init_par)) args$init_par <- par_arg(case$init_par)
  if (nzchar(case$low_par)) args$low_par <- par_arg(case$low_par)
  if (nzchar(case$up_par)) args$up_par <- par_arg(case$up_par)
  for (name in c("seasonalised", "addl_sqrt", "flagging_out", "parallel")) {
    if (nzchar(case[[name]])) args[[sub("_", ".", name)]] <- as.logical(case[[name]])
  }
  for (name in c("maxit", "SA_temp", "MA", "agemax", "seed", "nresamp")) {
    if (nzchar(case[[name]])) args[[name]] <- as.numeric(case[[name]])
  }
  arg_rows <- unlist(lapply(setdiff(names(args), "SA_time"), function(nm) {
    v <- args[[nm]]
    if (is.null(v)) paste0(nm, ",NULL")
    else if (is.list(v)) paste0(sub("_par$", "", nm), "_", names(v), ",", num(unlist(v)))
    else paste(nm, if (is.logical(v)) toupper(as.character(v)) else num(v), sep = ",")
  }))
  writeLines(c("name,value", arg_rows), file.path(dir, "args.csv"))
  parallel <- isTRUE(args$parallel)
  if (parallel) args$no_cores <- 2

  for (v in c(".parrotfish_res", ".parrotfish_fits", ".parrotfish_lfqb", ".parrotfish_scores")) {
    if (exists(v, envir = globalenv())) rm(list = v, envir = globalenv())
  }
  assign(".parrotfish_fits", list(), envir = globalenv())
  assign(".parrotfish_lfqb", list(), envir = globalenv())
  assign(".parrotfish_scores", numeric(0), envir = globalenv())
  ns <- asNamespace("TropFishR")
  capture.output(suppressMessages({
    trace("bootSummary", where = ns, print = FALSE,
          tracer = quote(assign(".parrotfish_res", res, envir = globalenv())))
    trace("lfqFitCurves", where = ns, print = FALSE, exit = quote(
      assign(".parrotfish_scores", c(get(".parrotfish_scores", envir = globalenv()), fESP),
             envir = globalenv())))
    # the last call of lfqFitCurves is ELEFAN_SA's final fit, after GenSA
    trace("ELEFAN_SA", where = ns, print = FALSE, exit = quote(if (!is.null(res$Rn_max)) {
      s <- get(".parrotfish_scores", envir = globalenv())
      assign(".parrotfish_fits", c(get(".parrotfish_fits", envir = globalenv()),
        list(list(scores = s[-length(s)], ncohort = res$ncohort, state = .Random.seed[-1]))),
        envir = globalenv())
      assign(".parrotfish_scores", numeric(0), envir = globalenv())
    }))
    trace("lfqResample", where = ns, print = FALSE, exit = quote(if (!is.null(lfqList$midLengths))
      assign(".parrotfish_lfqb", c(get(".parrotfish_lfqb", envir = globalenv()),
        list(lfqList)), envir = globalenv())))
  }))
  on.exit(suppressMessages({
    untrace("bootSummary", where = ns)
    untrace("lfqFitCurves", where = ns)
    untrace("ELEFAN_SA", where = ns)
    untrace("lfqResample", where = ns)
  }))
  time <- system.time(res <- call_r(dir, case$case, function() {
    out <- NULL
    capture.output(out <- do.call(ELEFAN_SA_boot, c(list(lfq = lfq), args)))
    out
  }))[["elapsed"]]

  # the fits R made before it stopped (or all of them)
  fits <- get(".parrotfish_fits", envir = globalenv())
  lfqbs <- get(".parrotfish_lfqb", envir = globalenv())
  if (!parallel) {
    for (x in seq_along(lfqbs)) {
      write_wide(file.path(dir, sprintf("resample_%d.csv", x)), lfqbs[[x]]$midLengths,
                 lfqbs[[x]]$dates, lfqbs[[x]]$catch)
    }
    if (length(fits) > 0) {
      writeLines(c("x,evaluations,ncohort", vapply(seq_along(fits), function(x)
        paste(x, length(fits[[x]]$scores), fits[[x]]$ncohort, sep = ","), "")),
        file.path(dir, "fits.csv"))
      writeLines(c("x,state", unlist(lapply(seq_along(fits), function(x)
        paste(x, sprintf("%d", fits[[x]]$state), sep = ",")))),
        file.path(dir, "state.csv"))
      writeLines(c("fESP", num(fits[[1]]$scores)), file.path(dir, "trace_1.csv"))
    }
  }
  if (is.null(res)) return(invisible())

  raw <- do.call(rbind, get(".parrotfish_res", envir = globalenv()))
  nc <- ncol(raw)
  colnames(raw)[c(nc - 1, nc)] <- c("seed", "Rn_max")
  writeLines(c(paste(c("x", colnames(raw)), collapse = ","),
               vapply(seq_len(nrow(raw)), function(x) paste(c(x, num(raw[x, ])), collapse = ","), "")),
             file.path(dir, "resamples.csv"))
  vec_rows <- function(what, v) paste(what, names(v), num(unname(v)), sep = ",")
  mat_rows <- function(what, m) unlist(lapply(rownames(m), function(r)
    paste(paste0(what, "_", r), colnames(m), num(m[r, ]), sep = ",")))
  writeLines(c("what,name,value",
               paste("Rn_max", seq_along(res$Rn_max), num(res$Rn_max), sep = ","),
               vec_rows("maxDen", res$maxDen), vec_rows("median", res$median),
               mat_rows("CI", res$CI), mat_rows("multiCI", res$multiCI)),
             file.path(dir, "boot.csv"))
  cat(sprintf("%-26s %d resamples, Rn_max %s, %.1f s\n", case$case, nrow(raw),
              paste(sprintf("%.3f", raw[, nc]), collapse = " "), time))
}

# tdist: R's Student's t distribution function pt() and quantile qt() (src/nmath/pt.c, qt.c),
# and pbeta() (pbeta.c, TOMS 708's bratio in toms708.c), which pt() calls. Every combination of
# the values of x, a and b (expand.grid, x varying fastest).
run_tdist <- function(case) {
  dir <- case_dir("tdist", case$case)
  lower <- as.logical(case$lower_tail)
  log_p <- as.logical(case$log_p)
  b <- if (nzchar(case$b)) eval_r(case$b) else NA_real_
  g <- expand.grid(x = as.numeric(eval_r(case$x)), a = as.numeric(eval_r(case$a)),
                   b = as.numeric(b))
  res <- call_r(dir, case$case, function()
    switch(case$fun,
           pt = pt(g$x, g$a, lower.tail = lower, log.p = log_p),
           qt = qt(g$x, g$a, lower.tail = lower, log.p = log_p),
           pbeta = pbeta(g$x, g$a, g$b, lower.tail = lower, log.p = log_p),
           stop("unknown function ", case$fun)))
  if (is.null(res)) return(invisible())
  writeLines(c("x,a,b,value", paste(num(g$x), num(g$a), num(g$b), num(res), sep = ",")),
             file.path(dir, "values.csv"))
  cat(sprintf("%-26s %s, %d values\n", case$case, case$fun, length(res)))
}

# A bootSummary input from estimates: phiL and agemax derived as ELEFAN_GA does (agemax from
# K alone: Linf cancels in lfqFitCurves's formula), seeds 1, 2, ..., and scores drawn after
# the estimates.
make_boot_raw <- function(par) {
  par <- as.data.frame(par)
  n <- nrow(par)
  cbind(par, phiL = log10(par$K) + 2 * log10(par$Linf), agemax = ceiling(-log(0.05) / par$K),
        seed = seq_len(n), Rn_max = round(runif(n, 0.2, 0.8), 6))
}

run_bootsummary <- function(case) {
  dir <- case_dir("bootsummary", case$case)
  if (case$source == "data:alba_boot") {
    env <- new.env()
    data(list = "alba_boot", package = "TropFishR", envir = env)
    b <- env$alba_boot
    raw <- cbind(b$bootRaw, seed = b$seed, Rn_max = b$Rn_max)
  } else {
    raw <- eval_r(sub("^expr:", "", case$source))
  }
  raw <- as.data.frame(raw)
  writeLines(c(paste(names(raw), collapse = ","),
               vapply(seq_len(nrow(raw)), function(i) paste(num(unlist(raw[i, ])), collapse = ","), "")),
             file.path(dir, "input.csv"))
  args <- list()
  for (name in c("CI", "agemax")) {
    if (nzchar(case[[name]])) args[[name]] <- as.numeric(case[[name]])
  }
  writeLines(c("name,value", if (length(args) > 0) paste(names(args), num(unlist(args)), sep = ",")),
             file.path(dir, "args.csv"))
  res <- lapply(seq_len(nrow(raw)), function(i) unlist(raw[i, ]))
  time <- system.time(out <- call_r(dir, case$case, function()
    do.call(TropFishR:::bootSummary, c(list(res = res), args))))[["elapsed"]]
  if (is.null(out)) return(invisible())
  vec_rows <- function(what, v) paste(what, names(v), num(unname(v)), sep = ",")
  mat_rows <- function(what, m) unlist(lapply(rownames(m), function(r)
    paste(paste0(what, "_", r), colnames(m), num(m[r, ]), sep = ",")))
  writeLines(c("what,name,value",
               paste("Rn_max", seq_along(out$Rn_max), num(out$Rn_max), sep = ","),
               vec_rows("maxDen", out$maxDen), vec_rows("median", out$median),
               mat_rows("CI", out$CI), mat_rows("multiCI", out$multiCI)),
             file.path(dir, "boot.csv"))
  # the estimates bootSummary takes the density of, and the density (bootKde again: it draws
  # no random numbers)
  x <- out$bootRaw[, !(names(out$bootRaw) %in% c("phiL", "agemax")), drop = FALSE]
  x <- TropFishR:::unwrapTimes(x)
  writeLines(c(paste(names(x), collapse = ","),
               vapply(seq_len(nrow(x)), function(i) paste(num(unlist(x[i, ])), collapse = ","), "")),
             file.path(dir, "unwrapped.csv"))
  fhat <- tryCatch(TropFishR:::bootKde(x), error = function(e) NULL)
  if (!is.null(fhat)) {
    writeLines(c("what,index,value",
                 paste("H", seq_along(fhat$H), num(as.vector(fhat$H)), sep = ","),
                 paste("estimate", seq_along(fhat$estimate), num(fhat$estimate), sep = ",")),
               file.path(dir, "kde.csv"))
  }
  cat(sprintf("%-26s %d resamples, %s, %.1f s\n", case$case, nrow(raw),
              if (is.null(fhat)) "no density" else "density", time))
}

# catchcurve_boot: catchCurve(param, boot = boot, ...), which calls catchCurve_boot. source is
# the lfq data (as for elefan_ga_boot), boot an R expression giving the lfqBoot object (cc_boot
# below helps); the other columns are catchCurve's arguments (empty: R's default).
cc_boot <- function(boot, rows = NULL) {
  if (!is.null(rows)) {
    boot$bootRaw <- boot$bootRaw[rows, , drop = FALSE]
    boot$seed <- boot$seed[rows]
    boot$Rn_max <- boot$Rn_max[rows]
  }
  rownames(boot$bootRaw) <- NULL
  boot
}
run_catchcurve_boot <- function(case) {
  dir <- case_dir("catchcurve_boot", case$case)
  lfq <- load_lfq(case$source)
  write_wide(file.path(dir, "input.csv"), lfq$midLengths, lfq$dates, lfq$catch)
  boot <- eval_r(case$boot)
  br <- boot$bootRaw
  arg <- function(name, f = eval_r) if (nzchar(case[[name]])) f(case[[name]]) else NULL
  natMort <- arg("natMort", identity)
  seasonal <- all(c("C", "ts") %in% names(br))
  col <- function(v) if (is.null(v)) rep(NA_real_, nrow(br)) else as.numeric(v)
  writeLines(c("x,seed,Linf,K,C,ts,M", vapply(seq_len(nrow(br)), function(x)
    paste(c(x, num(c(boot$seed[x], br$Linf[x], br$K[x],
                     if (seasonal) c(br$C[x], br$ts[x]) else c(NA, NA),
                     if (is.null(natMort)) NA else br[[natMort]][x]))), collapse = ","), "")),
    file.path(dir, "boot.csv"))

  args <- list(cumulative = as.logical(arg("cumulative", identity) %||% "FALSE"),
               calc_ogive = as.logical(arg("calc_ogive", identity) %||% "FALSE"),
               reg_int = arg("reg_int"), agerange = arg("agerange"), natMort = natMort,
               robustReg = as.logical(arg("robustReg", identity) %||% "FALSE"),
               yearSel = arg("yearSel") %||% NA,
               yearCombine = as.logical(arg("yearCombine", identity) %||% "FALSE"),
               binSize = arg("binSize") %||% NA, CI = arg("CI") %||% 95)
  vals <- function(v) if (is.null(v)) "" else paste(num(v), collapse = " ")
  writeLines(c("name,value",
               paste0("cumulative,", toupper(args$cumulative)),
               paste0("calc_ogive,", toupper(args$calc_ogive)),
               paste0("reg_int,", vals(args$reg_int)),
               paste0("agerange,", vals(args$agerange)),
               paste0("natMort,", if (is.null(natMort)) "" else natMort),
               paste0("robustReg,", toupper(args$robustReg)),
               if (is.na(args$yearSel[1])) "yearSel," else paste0("yearSel,", num(args$yearSel)),
               paste0("yearCombine,", toupper(args$yearCombine)),
               paste0("binSize,", if (is.na(args$binSize)) "" else num(args$binSize)),
               paste0("CI,", num(args$CI)),
               paste0("seasonal,", toupper(seasonal))),
             file.path(dir, "options.csv"))

  # ccAutoRegInt's result per resample (x, from catchCurve_boot's frame), and catchCurve_boot's
  # locals on exit (skip, noOgive)
  for (v in c(".parrotfish_ri", ".parrotfish_ccb")) {
    if (exists(v, envir = globalenv())) rm(list = v, envir = globalenv())
  }
  assign(".parrotfish_ri", list(), envir = globalenv())
  ns <- asNamespace("TropFishR")
  capture.output(suppressMessages({
    trace("ccAutoRegInt", where = ns, print = FALSE, exit = quote({
      fr <- Filter(function(e) exists("knifeEdge", envir = e, inherits = FALSE), sys.frames())
      assign(".parrotfish_ri", c(get(".parrotfish_ri", envir = globalenv()),
        list(c(get("x", envir = fr[[length(fr)]]), returnValue()))), envir = globalenv())
    }))
    trace("catchCurve_boot", where = ns, print = FALSE, exit = quote(if (exists("noOgive", inherits = FALSE))
      assign(".parrotfish_ccb", list(skip = skip, noOgive = noOgive), envir = globalenv())))
  }))
  on.exit(suppressMessages({
    untrace("ccAutoRegInt", where = ns)
    untrace("catchCurve_boot", where = ns)
  }))
  res <- call_r(dir, case$case, function() suppressMessages(
    do.call(catchCurve, c(list(param = lfq, boot = boot, plot = FALSE), args))))
  if (is.null(res)) return(invisible())

  n <- nrow(br)
  ccb <- get(".parrotfish_ccb", envir = globalenv())
  ri <- matrix(NA_real_, n, 2)
  if (is.null(args$reg_int)) {
    for (r in get(".parrotfish_ri", envir = globalenv())) ri[r[1], ] <- r[2:3]
  } else {
    # catchCurve_boot uses reg_int for every resample whose catch curve it gets
    for (x in seq_len(n)) {
      if (is.na(ccb$skip[x]) || ccb$skip[x] != "catch curve failed") ri[x, ] <- args$reg_int
    }
  }
  rb <- res$bootRaw
  get_col <- function(nm) if (nm %in% names(rb)) rb[[nm]] else rep(NA_real_, n)
  ke <- if (is.null(res$misc$knifeEdge)) rep(FALSE, n) else res$misc$knifeEdge
  writeLines(c("x,Z,FM,L50,L75,intercept,knifeEdge,skip,from,to", vapply(seq_len(n), function(x)
    paste(x, num(get_col("Z")[x]), num(get_col("FM")[x]), num(get_col("L50")[x]),
          num(get_col("L75")[x]), num(res$misc$intsCC[x]), toupper(ke[x]),
          if (is.na(ccb$skip[x])) "NA" else ccb$skip[x], num(ri[x, 1]), num(ri[x, 2]),
          sep = ","), "")),
    file.path(dir, "resamples.csv"))
  dat <- unlist(lapply(seq_len(n), function(x) {
    d <- res$misc$datcc[[x]]
    if (is.null(d)) character(0) else
      paste(x, seq_len(nrow(d)), num(d$x), num(d$y), sep = ",")
  }))
  writeLines(c("x,i,px,py", dat), file.path(dir, "datcc.csv"))
  pars <- intersect(c("Z", "FM", "L50", "L75"), names(rb))
  writeLines(c("what,name,value",
               paste("median", pars, num(res$median[pars]), sep = ","),
               paste("CI_lo", pars, num(res$CI["lo", pars]), sep = ","),
               paste("CI_up", pars, num(res$CI["up", pars]), sep = ","),
               paste("maxDen", pars, num(res$maxDen[pars]), sep = ","),
               paste0("regint,lo,", num(res$misc$regint[1])),
               paste0("regint,up,", num(res$misc$regint[2])),
               paste0("noOgive,,", ccb$noOgive)),
             file.path(dir, "summary.csv"))
  cat(sprintf("%-26s %d resamples, %d skipped, median Z %s\n", case$case, n,
              sum(!is.na(ccb$skip)), format(res$median[["Z"]], digits = 6)))
}

# bootunisummary: TropFishR:::bootUniSummary(x, CI) of the vector the R expression x gives.
run_bootunisummary <- function(case) {
  dir <- case_dir("bootunisummary", case$case)
  x <- as.numeric(eval_r(case$x))
  writeLines(c("x", num(x)), file.path(dir, "input.csv"))
  args <- list()
  if (nzchar(case$CI)) args$CI <- as.numeric(case$CI)
  writeLines(c("name,value", if (length(args) > 0) paste(names(args), num(unlist(args)), sep = ",")),
             file.path(dir, "args.csv"))
  out <- call_r(dir, case$case, function() do.call(TropFishR:::bootUniSummary, c(list(x = x), args)))
  if (is.null(out)) return(invisible())
  writeLines(c("what,value", paste0("maxDen,", num(out$maxDen)), paste0("median,", num(out$median)),
               paste0("CI_lo,", num(out$CI[1])), paste0("CI_up,", num(out$CI[2]))),
             file.path(dir, "summary.csv"))
  # the density bootUniSummary takes the mode of (ks::kde again: it draws no random numbers)
  xx <- x[is.finite(x)]
  dens <- "no density"
  if (length(unique(xx)) > 1) {
    k <- tryCatch(ks::kde(xx), error = function(e) e)
    if (inherits(k, "error")) {
      writeLines(conditionMessage(k), file.path(dir, "kde_error.txt"))
      dens <- paste("kde stops:", conditionMessage(k))
    } else {
      writeLines(c("what,index,value", paste0("h,1,", num(k$h)),
                   paste("eval.points", seq_along(k$eval.points), num(k$eval.points), sep = ","),
                   paste("estimate", seq_along(k$estimate), num(k$estimate), sep = ",")),
                 file.path(dir, "kde.csv"))
      dens <- sprintf("h %s", format(k$h, digits = 6))
    }
  }
  cat(sprintf("%-26s %d values, %d finite, maxDen %s, %s\n", case$case, length(x), length(xx),
              format(out$maxDen, digits = 8), dens))
}

# select_ogive: s_list and Lt are R expressions; Lc is one too, or empty for R's default NA.
run_selectogive <- function(case) {
  dir <- case_dir("selectogive", case$case)
  s_list <- eval_r(case$s_list)
  stopifnot(is.list(s_list), !any(vapply(s_list, is.null, TRUE)))
  value <- function(v) if (is.character(v)) paste(v, collapse = " ") else paste(num(v), collapse = " ")
  writeLines(c("name,value", paste(names(s_list), vapply(s_list, value, ""), sep = ",")),
               file.path(dir, "s_list.csv"))
  Lt <- eval_r(case$Lt)
  stopifnot(is.numeric(Lt))
  writeLines(c("Lt", num(Lt)), file.path(dir, "Lt.csv"))
  args <- list(s_list, Lt)
  if (nzchar(case$Lc)) {
    args$Lc <- eval_r(case$Lc)
    stopifnot(length(args$Lc) == 1)
    writeLines(c("Lc", num(as.numeric(args$Lc))), file.path(dir, "Lc.csv"))
  }
  sel <- call_r(dir, case$case, function() do.call(select_ogive, args))
  if (is.null(sel)) return(invisible())
  stopifnot(is.numeric(sel), is.null(dim(sel)))
  writeLines(c("sel", num(sel)), file.path(dir, "sel.csv"))
  cat(sprintf("%-26s %d lengths, %d selections\n", case$case, length(Lt), length(sel)))
}

# The classes and catch of a param list, in the files of catchCurve's runner:
# midlengths.csv or ages.csv (the ages as text when R has them as text), and catch.csv.
write_classes_catch <- function(dir, param, ages) {
  if (is.null(ages)) {
    stopifnot(is.numeric(param$midLengths))
    writeLines(c("length", num(param$midLengths)), file.path(dir, "midlengths.csv"))
  } else if (is.character(ages)) {
    stopifnot(!any(grepl(",", ages)))
    writeLines(c("label", ifelse(is.na(ages), "NA", ages)), file.path(dir, "ages.csv"))
  } else {
    writeLines(c("age", num(ages)), file.path(dir, "ages.csv"))
  }
  catch <- param$catch
  if (is.matrix(catch) || is.data.frame(catch)) {
    header <- paste0(if (is.data.frame(catch)) "frame" else "catch", seq_len(ncol(catch)))
    catch <- as.matrix(catch)
  } else {
    stopifnot(is.numeric(catch))
    catch <- matrix(catch, ncol = 1)
    header <- "catch"
  }
  writeLines(c(paste(header, collapse = ","),
               vapply(seq_len(nrow(catch)), function(i) paste(num(catch[i, ]), collapse = ","), "")),
             file.path(dir, "catch.csv"))
}

# Z_BevertonHolt: source is an R expression giving the param list; catch_columns and
# Lprime_tprime are R expressions (catch_columns empty: R's default NA).
run_zbevertonholt <- function(case) {
  dir <- case_dir("zbevertonholt", case$case)
  param <- eval_r(case$source)
  is_length <- "midLengths" %in% names(param)
  # Z_BevertonHolt's choice (lines 110-111): age if the list has it, else midAge
  ages <- if (is_length) NULL else if ("age" %in% names(param)) param$age else param$midAge
  write_classes_catch(dir, param, ages)
  catch_columns <- if (nzchar(case$catch_columns)) eval_r(case$catch_columns) else NA
  Lprime_tprime <- eval_r(case$Lprime_tprime)
  growth <- if (is_length) c(paste0("Linf,", num(param$Linf)), paste0("K,", num(param$K)))
  writeLines(c("name,value", growth,
               paste0("Lprime_tprime,", num(Lprime_tprime)),
               paste0("catch_columns,", if (length(catch_columns) == 0) "" else
                 paste(num(catch_columns), collapse = " "))),
             file.path(dir, "param.csv"))

  res <- call_r(dir, case$case, function()
    Z_BevertonHolt(param, catch_columns = catch_columns, Lprime_tprime = Lprime_tprime))
  if (is.null(res)) return(invisible())
  names_out <- if (is_length) c("Lmean", "Lprime", "Z") else c("tmean", "tprime", "Z")
  # the results are the last three elements (param's own come first)
  out <- tail(res, 3)
  stopifnot(identical(names(out), names_out), all(lengths(out) == 1))
  writeLines(c("name,value", paste(names_out, num(unlist(out)), sep = ",")),
             file.path(dir, "result.csv"))
  cat(sprintf("%-26s Z %s\n", case$case, format(out$Z, digits = 8)))
}

# Z_CPUE: source is an R expression giving the param list (cohort, age, CPUE); method and
# omit_age1 are Z_CPUE's arguments (empty: R's defaults, "standard" and FALSE).
run_zcpue <- function(case) {
  dir <- case_dir("zcpue", case$case)
  param <- eval_r(case$source)
  cohort <- paste(param$cohort)
  stopifnot(!any(grepl(",", cohort)))
  writeLines(c("cohort", cohort), file.path(dir, "cohort.csv"))
  if (is.numeric(param$age)) {
    writeLines(c("age", num(param$age)), file.path(dir, "ages.csv"))
  } else {
    labels <- as.character(param$age)
    stopifnot(!anyNA(labels), !any(grepl(",", labels)))
    writeLines(c("label", labels), file.path(dir, "ages.csv"))
  }
  stopifnot(is.numeric(param$CPUE))
  writeLines(c("CPUE", num(param$CPUE)), file.path(dir, "cpue.csv"))
  method <- if (nzchar(case$method)) case$method else "standard"
  omit_age1 <- if (nzchar(case$omit_age1)) eval_r(case$omit_age1) else FALSE
  writeLines(c("name,value", paste0("method,", method), paste0("omit_age1,", omit_age1)),
             file.path(dir, "param.csv"))

  res <- call_r(dir, case$case, function()
    if (nzchar(case$method)) Z_CPUE(param, method = method, omit_age1 = omit_age1)
    else if (nzchar(case$omit_age1)) Z_CPUE(param, omit_age1 = omit_age1)
    else Z_CPUE(param))
  if (inherits(res, "error")) return(invisible())
  if (is.null(res)) {
    # call_r returns NULL when R stops; error.txt says so
    if (!file.exists(file.path(dir, "error.txt"))) {
      writeLines("NULL", file.path(dir, "null.txt"))
      cat(sprintf("%-26s NULL\n", case$case))
    }
    return(invisible())
  }
  if (method == "standard") {
    zmat <- res$Z_mat
    stopifnot(is.data.frame(zmat), !any(grepl(",", names(zmat))))
    kind <- ifelse(names(zmat) %in% paste(param$cohort[-1]), "Z", "label")
    cols <- lapply(seq_along(zmat), function(j)
      if (kind[j] == "Z") num(zmat[[j]]) else ifelse(is.na(zmat[[j]]), "NA", as.character(zmat[[j]])))
    rows <- vapply(seq_len(nrow(zmat)), function(i)
      paste(vapply(cols, `[`, "", i), collapse = ","), "")
    writeLines(c(paste(names(zmat), collapse = ","), rows), file.path(dir, "Z_mat.csv"))
    writeLines(c("name,kind", paste(names(zmat), kind, sep = ",")), file.path(dir, "columns.csv"))
    cat(sprintf("%-26s Z_mat %d x %d\n", case$case, nrow(zmat), ncol(zmat)))
  } else {
    stopifnot(length(res$Z) == 1)
    writeLines(c("name,value", paste0("Z,", num(res$Z))), file.path(dir, "result.csv"))
    cat(sprintf("%-26s Z %s\n", case$case, format(res$Z, digits = 8)))
  }
}

# mstochthen: MstochThen(boot, resid, seed, CI). boot is an R expression giving the lfqBoot
# object (cc_boot above helps), resid, seed and CI are MstochThen's arguments (empty: R's
# defaults). The case with an empty boot writes TropFishR's internal thenBoot instead.
run_mstochthen <- function(case) {
  dir <- case_dir("mstochthen", case$case)
  tb <- TropFishR:::thenBoot
  if (!nzchar(case$boot)) {
    stopifnot(is.matrix(tb$coef), identical(colnames(tb$coef), c("a", "b", "c")))
    writeLines(c("a,b,c", vapply(seq_len(nrow(tb$coef)), function(i)
      paste(num(tb$coef[i, ]), collapse = ","), "")), file.path(dir, "coef.csv"))
    writeLines(c("logres", num(tb$logres)), file.path(dir, "logres.csv"))
    writeLines(c("name,value", paste0("coefFull_", names(tb$coefFull), ",", num(tb$coefFull)),
                 paste0("nobs,", tb$nobs)), file.path(dir, "info.csv"))
    writeLines(tb$reference, file.path(dir, "reference.txt"))
    cat(sprintf("%-26s thenBoot: %d coefficient sets, %d residuals\n", case$case,
                nrow(tb$coef), length(tb$logres)))
    return(invisible())
  }
  boot <- eval_r(case$boot)
  br <- boot$bootRaw
  stopifnot(!any(grepl(",", names(br))))
  writeLines(c(paste(names(br), collapse = ","), if (ncol(br) > 0)
    vapply(seq_len(nrow(br)), function(i) paste(num(unlist(br[i, ])), collapse = ","), "")),
    file.path(dir, "bootraw.csv"))
  writeLines(c("seed", num(as.numeric(boot$seed))), file.path(dir, "seed.csv"))
  args <- list()
  if (nzchar(case$resid)) args$resid <- as.logical(case$resid)
  if (nzchar(case$seed)) args$seed <- eval_r(case$seed)
  if (nzchar(case$CI)) args$CI <- eval_r(case$CI)
  resid <- if (is.null(args$resid)) FALSE else args$resid
  writeLines(c("name,value", paste0("resid,", toupper(resid)),
               paste0("seed,", if (is.null(args$seed)) "" else num(args$seed)),
               paste0("CI,", num(if (is.null(args$CI)) 95 else args$CI))),
             file.path(dir, "args.csv"))

  res <- call_r(dir, case$case, function() do.call(MstochThen, c(list(boot = boot), args)))
  if (is.null(res)) return(invisible())

  # the draws again, from each resample's seed, as MstochThen makes them
  n <- nrow(br)
  seeds <- if (is.null(args$seed)) boot$seed else args$seed + seq_len(n)
  m <- res$bootRaw$M_Then
  rows <- vapply(seq_len(n), function(x) {
    set.seed(seeds[x])
    i <- sample(nrow(tb$coef), 1)
    j <- if (resid) sample(length(tb$logres), 1) else NA_integer_
    co <- tb$coef[i, ]
    mx <- co[["a"]] * br$K[x]^co[["b"]] * br$Linf[x]^co[["c"]]
    if (resid) mx <- mx * exp(tb$logres[j])
    stopifnot(identical(mx, m[x]))
    paste(x, num(seeds[x]), i, if (is.na(j)) "NA" else j, num(m[x]), sep = ",")
  }, "")
  writeLines(c("x,seed,row,res,M_Then", rows), file.path(dir, "resamples.csv"))
  writeLines(c("what,value", paste0("maxDen,", num(res$maxDen[["M_Then"]])),
               paste0("median,", num(res$median[["M_Then"]])),
               paste0("CI_lo,", num(res$CI["lo", "M_Then"])),
               paste0("CI_up,", num(res$CI["up", "M_Then"]))),
             file.path(dir, "summary.csv"))
  cat(sprintf("%-26s %d resamples, median M_Then %s\n", case$case, n,
              format(res$median[["M_Then"]], digits = 8)))
}

# powell_wetherall: source is an R expression giving the param list (with midLengths);
# catch_columns and reg_int are R expressions (catch_columns empty: R's default NA). The plot
# goes to the null device; R stops in it where the points or the line cannot be drawn.
run_powellwetherall <- function(case) {
  dir <- case_dir("powellwetherall", case$case)
  param <- eval_r(case$source)
  stopifnot("midLengths" %in% names(param))
  write_classes_catch(dir, param, NULL)
  catch_columns <- if (nzchar(case$catch_columns)) eval_r(case$catch_columns) else NA
  reg_int <- eval_r(case$reg_int)
  writeLines(c("name,value",
               paste0("catch_columns,", if (length(catch_columns) == 0) "" else
                 paste(num(catch_columns), collapse = " ")),
               paste0("reg_int,", paste(num(reg_int), collapse = " "))),
             file.path(dir, "param.csv"))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  res <- call_r(dir, case$case, function() {
    capture.output(r <- powell_wetherall(param, catch_columns = catch_columns, reg_int = reg_int))
    r
  })
  if (is.null(res)) return(invisible())
  stopifnot(length(res$Lprime) == length(param$midLengths),
            length(res$Lmean_Lprime) == length(param$midLengths))
  writeLines(c("Lprime,Lmean_Lprime", paste(num(res$Lprime), num(res$Lmean_Lprime), sep = ",")),
             file.path(dir, "points.csv"))
  values <- c(Linf_est = res$Linf_est, se_Linf = res$se_Linf,
              confidenceInt_Linf_lo = res$confidenceInt_Linf[1],
              confidenceInt_Linf_up = res$confidenceInt_Linf[2],
              ZK = res$ZK, se_ZK = res$se_ZK,
              confidenceInt_ZK_lo = res$confidenceInt_ZK[1],
              confidenceInt_ZK_up = res$confidenceInt_ZK[2])
  writeLines(c("name,value", paste(names(values), num(values), sep = ",")),
             file.path(dir, "result.csv"))
  cat(sprintf("%-26s Linf %s, ZK %s\n", case$case, format(res$Linf_est, digits = 8),
              format(res$ZK, digits = 8)))
}

# vpa: VPA(param, ...) for age or length-frequency data. source is an R expression giving the
# param list; the other columns are VPA's arguments (empty: R's default).
run_vpa <- function(case) {
  dir <- case_dir("vpa", case$case)
  param <- eval_r(case$source)
  age <- "age" %in% names(param)
  catch <- param$catch
  if (age) {
    stopifnot(!("midLengths" %in% names(param)))
    if (is.character(param$age)) {
      stopifnot(!any(grepl(",", param$age)))
      writeLines(c("label", ifelse(is.na(param$age), "NA", param$age)), file.path(dir, "ages.csv"))
    } else {
      writeLines(c("age", num(param$age)), file.path(dir, "ages.csv"))
    }
  } else {
    stopifnot(is.numeric(param$midLengths))
    writeLines(c("length", num(param$midLengths)), file.path(dir, "midlengths.csv"))
  }
  write_catch(file.path(dir, "catch.csv"), catch)

  # the parameters as VPA reads them (lines 278-300)
  if ("par" %in% names(param)) {
    M <- param$par$M; Linf <- param$par$Linf; K <- param$par$K; a <- param$par$a; b <- param$par$b
  } else {
    M <- param$M; Linf <- param$Linf; K <- param$K; a <- param$a; b <- param$b
  }
  if (is.null(a)) a <- param$a
  if (is.null(b)) b <- param$b
  if (is.null(M)) M <- param$M
  # R's $ matches partially: without a, param$a can be param$age (or par$agemax), which VPA
  # takes as a (not NULL) and, for age data, does not use; such a value is written as NA
  rows <- function(name, v) if (is.null(v)) character(0) else
    paste(name, if (is.numeric(v)) num(v) else "NA", sep = ",")
  writeLines(c("name,value", rows("M", M), rows("a", a), rows("b", b), rows("Linf", Linf),
               rows("K", K)), file.path(dir, "param.csv"))

  arg <- function(name, default) if (nzchar(case[[name]])) eval_r(case[[name]]) else default
  args <- list(catch_columns = arg("catch_columns", NA), catch_unit = arg("catch_unit", NA),
               catch_corFac = arg("catch_corFac", NA), terminalF = arg("terminalF", NA),
               terminalE = arg("terminalE", NA), analysis_type = arg("analysis_type", "VPA"),
               algorithm = arg("algorithm", "new"), plus_group = arg("plus_group", TRUE),
               LW_unit = arg("LW_unit", "kg"))
  txt <- function(v) if (is.character(v)) v else if (is.logical(v) && !is.na(v)) toupper(v) else num(v)
  writeLines(c("name,value", vapply(names(args), function(n)
    paste0(n, ",", paste(vapply(args[[n]], txt, ""), collapse = " ")), "")),
    file.path(dir, "options.csv"))

  # landings (lines 249-265): only when given, so the cases without them write what they did
  landings <- arg("landings", NULL)
  raise_args <- NULL
  if (!is.null(landings)) {
    raise_args <- list(landings = landings, sampleWeight = arg("sampleWeight", NULL),
                       raiseBy = arg("raiseBy", "sample"))
    write_named(file.path(dir, "landings.csv"), landings)
    if (!is.null(raise_args$sampleWeight))
      write_named(file.path(dir, "sampleweight.csv"), raise_args$sampleWeight)
    if (!is.null(param$dates))
      writeLines(c("date", format(param$dates, "%Y-%m-%d")), file.path(dir, "dates.csv"))
    writeLines(c("name,value", paste0("raiseBy,", raise_args$raiseBy)), file.path(dir, "raise.csv"))
  }

  msgs <- character(0)
  res <- call_r(dir, case$case, function() {
    tc <- textConnection(NULL, "w")
    sink(tc)
    on.exit({ sink(); msgs <<- textConnectionValue(tc); close(tc) })
    do.call(VPA, c(list(param = param, plot = FALSE), args, raise_args))
  })
  if (length(msgs) > 0) writeLines(msgs, file.path(dir, "messages.txt"))
  if (is.null(res)) return(invisible())

  outs <- c("classes.num", if (age) "catch.cohort", "catch_numbers", "FM_calc", "Z",
            "survivors_L1", "survivors_L2", "annualMeanNr", "natLoss",
            if (!age) c("meanBodyWeight", "meanBiomassTon", "yieldTon"))
  pm <- res$plot_mat
  # VPA returns the input and these, plot_mat their rearrangement
  stopifnot(setequal(setdiff(names(res), names(param)),
                     c(setdiff(outs, if (age) "catch_numbers"), "plot_mat",
                       if (!is.null(landings)) "raising")))
  if (!is.null(landings)) write_raising(file.path(dir, "raising.csv"), res$raising)
  if (age) res$catch_numbers <- unname(pm["catch", ])
  stopifnot(
            identical(unname(pm["survivors", ]), res$survivors_L2),
            identical(unname(pm["nat.losses", ]), res$natLoss),
            identical(unname(pm["FM_calc", ]), res$FM_calc),
            identical(colnames(pm), as.character(res$classes.num)),
            age || identical(unname(pm["catch", ]), res$catch_numbers),
            age || identical(unname(pm["meanBodyWeight", ]), res$meanBodyWeight),
            age || identical(unname(pm["meanBiomassTon", ]), res$meanBiomassTon))
  writeLines(c("output,i,value", unlist(lapply(outs, function(o) {
    v <- as.numeric(res[[o]])
    if (length(v) == 0) character(0) else paste(o, seq_along(v), num(v), sep = ",")
  }))), file.path(dir, "results.csv"))
  cat(sprintf("%-26s %d classes, FM %s\n", case$case, length(res$classes.num),
              paste(format(res$FM_calc, digits = 4), collapse = " ")))
}

# predict_mod(type = "ypr"): param is an R expression giving the param list; the other columns
# are R expressions for the arguments of the same name (curr_E and curr_Lc for curr.E and
# curr.Lc), empty for R's default.
run_predictmod_ypr <- function(case) {
  dir <- case_dir("predictmod_ypr", case$case)
  param <- eval_r(case$param)
  stopifnot(is.list(param))
  value <- function(v) if (is.character(v) || is.logical(v)) paste(v, collapse = " ") else
    paste(num(v), collapse = " ")
  read <- c("Linf", "Winf", "K", "t0", "M", "a", "b", "tr", "Lr", "tc", "Lc", "midLengths")
  p <- param[names(param) %in% read]
  stopifnot(all(vapply(p, is.numeric, TRUE)))
  writeLines(c("name,value", paste(names(p), vapply(p, value, ""), sep = ",")),
             file.path(dir, "param.csv"))
  args <- list(param = param, type = "ypr")
  columns <- c(FM_change = "FM_change", E_change = "E_change", Lc_change = "Lc_change",
               tc_change = "tc_change", curr_E = "curr.E", curr_Lc = "curr.Lc", Lmin = "Lmin",
               Lincr = "Lincr", LW_unit = "LW_unit", FM_relative = "FM_relative")
  rows <- character(0)
  for (column in names(columns)) {
    if (!nzchar(case[[column]])) next
    v <- eval_r(case[[column]])
    args[[columns[[column]]]] <- v
    rows <- c(rows, paste0(columns[[column]], ",", value(v)))
  }
  if (nzchar(case$s_list)) {
    s_list <- eval_r(case$s_list)
    stopifnot(is.list(s_list))
    args$s_list <- s_list
    rows <- c(rows, paste0("s_list_length,", length(s_list)))
    writeLines(c("name,value", paste(names(s_list), vapply(s_list, value, ""), sep = ",")),
               file.path(dir, "s_list.csv"))
  }
  writeLines(c("name,value", rows), file.path(dir, "args.csv"))

  res <- call_r(dir, case$case, function() do.call(predict_mod, args))
  if (is.null(res)) return(invisible())
  # ret <- c(res, list(FM_change, Lc, tc, ...)) keeps param's Lc and tc first, where res$Lc
  # finds them: write predict_mod's own, the last of each name
  last <- function(name) rev(res[names(res) == name])[[1]]
  writeLines(c("FM_change", num(last("FM_change"))), file.path(dir, "FM_change.csv"))
  writeLines(c("Lc", num(last("Lc"))), file.path(dir, "Lc.csv"))
  writeLines(c("tc", num(last("tc"))), file.path(dir, "tc.csv"))
  runs <- res$list_Lc_runs
  stopifnot(length(runs) > 0, all(vapply(runs, function(r) identical(names(r), names(runs[[1]])), TRUE)))
  lines <- unlist(lapply(seq_along(runs), function(i) write_frame(runs[[i]], NULL, i)[-1]))
  writeLines(c(write_frame(runs[[1]], NULL, 1)[1], lines), file.path(dir, "runs.csv"))
  writeLines(write_frame(res$df_Es), file.path(dir, "df_Es.csv"))
  if (!is.null(res$currents)) writeLines(write_frame(res$currents), file.path(dir, "currents.csv"))
  cat(sprintf("%-26s %d runs of %d FM, Fmax %s\n", case$case, length(runs), length(res$FM_change),
              paste(format(res$df_Es$Fmax, digits = 6), collapse = " ")))
}

# The lfq data of test-lfqRaise.R: two samples in two years, length classes 10 and 20 cm;
# W = 0.01 * L^3 kg gives 10 kg and 80 kg per fish.
lfq_toy <- function() {
  structure(list(midLengths = c(10, 20),
                 dates = as.Date(c("2020-06-01", "2021-06-01")),
                 catch = matrix(c(2, 1,
                                  4, 0), nrow = 2),
                 par = list(a = 0.01, b = 3)),
            class = "lfq")
}

# The lfq data of VPA's example with landings (and test-lfqRaise.R): synLFQ7 with the growth,
# mortality and length-weight parameters (a in g), and a plus group below Linf.
vpa_synlfq7 <- function() {
  lfq <- synLFQ7
  lfq$par <- list(Linf = 123, K = 0.2, t0 = 0, M = 0.2, a = 0.015, b = 3)
  pg <- lfq$midLengths[max(which(lfq$midLengths < lfq$par$Linf))]
  lfqModify(lfq, plus_group = pg)
}

# lfqraise: lfqRaise(lfq, ...). source is an R expression giving the lfq list; landings,
# sampleWeight, a and b R expressions (empty: R's default NULL); by and LW_unit (empty: R's
# defaults).
run_lfqraise <- function(case) {
  dir <- case_dir("lfqraise", case$case)
  lfq <- eval_r(case$source)
  arg <- function(name, default) if (nzchar(case[[name]])) eval_r(case[[name]]) else default
  landings <- eval_r(case$landings)
  sampleWeight <- arg("sampleWeight", NULL)
  a <- arg("a", NULL)
  b <- arg("b", NULL)
  by <- arg("by", "sample")
  LW_unit <- arg("LW_unit", "kg")

  stopifnot(is.numeric(lfq$midLengths))
  writeLines(c("length", num(lfq$midLengths)), file.path(dir, "midlengths.csv"))
  if (!is.null(lfq$dates))
    writeLines(c("date", format(lfq$dates, "%Y-%m-%d")), file.path(dir, "dates.csv"))
  write_catch(file.path(dir, "catch.csv"), lfq$catch)
  write_named(file.path(dir, "landings.csv"), landings)
  if (!is.null(sampleWeight)) write_named(file.path(dir, "sampleweight.csv"), sampleWeight)
  # a and b as lfqRaise takes them: the argument, else lfq$par's, else lfq's
  la <- if (!is.null(a)) a else if (!is.null(lfq$par$a)) lfq$par$a else lfq$a
  lb <- if (!is.null(b)) b else if (!is.null(lfq$par$b)) lfq$par$b else lfq$b
  writeLines(c("name,value", if (!is.null(la)) paste0("a,", num(la)),
               if (!is.null(lb)) paste0("b,", num(lb))), file.path(dir, "lw.csv"))
  writeLines(c("name,value", paste0("by,", by), paste0("LW_unit,", LW_unit)),
             file.path(dir, "options.csv"))

  res <- call_r(dir, case$case, function()
    lfqRaise(lfq, landings = landings, sampleWeight = sampleWeight, by = by, a = a, b = b,
             LW_unit = LW_unit))
  if (is.null(res)) return(invisible())
  write_catch(file.path(dir, "raised.csv"), res$catch)
  write_raising(file.path(dir, "raising.csv"), res$raising)
  cat(sprintf("%-26s %d groups, factor %s\n", case$case, nrow(res$raising),
              paste(format(res$raising$factor, digits = 6), collapse = " ")))
}

# smoothspline: R's smooth.spline(x, y, spar = ) and predict.smooth.spline (stats, R 4.6.1:
# src/library/stats/R/smspline.R, with sbart.c, sslvrg.f, sgram.f, stxwx.f, sinerp.f, bsplvd.f,
# bvalue.f, and LINPACK's dpbfa and dpbsl), as predict_mod's Thompson and Bell model calls them
# for its reference points (R/predict_mod.R, lines 758-768). x and spar are R expressions; y is
# one evaluated with x; newx, the points predicted at, is one evaluated with the x of the fit,
# and empty for predict_mod's own, seq(0, max(FM_change, na.rm = TRUE), length.out = 500).
#
# ss_tb(run): the Thompson and Bell output of a predict_mod run with FM_change alone (its
# totY, meanB and SPR are what predict_mod smooths), computed once.
SS_TB <- new.env()
ss_tb <- function(run) {
  if (is.null(SS_TB[[run]])) {
    hake_mat <- hake
    hake_mat$Lmat <- 40
    hake_mat$wmat <- 8
    utils::capture.output(SS_TB[[run]] <- switch(
      run,
      shrimps = predict_mod(param = shrimps, FM_change = seq(0.1, 20, 0.1), type = "ThompBell",
                            age_unit = "month", plot = FALSE),
      shrimps30 = predict_mod(param = shrimps, FM_change = seq(0.1, 3, 0.1), type = "ThompBell",
                              age_unit = "month", plot = FALSE),
      hake = predict_mod(param = hake, FM_change = seq(0.1, 3, 0.05), type = "ThompBell",
                         plot = FALSE),
      hake_mat = predict_mod(param = hake_mat, FM_change = seq(0.1, 3, 0.05),
                             type = "ThompBell", plot = FALSE),
      hake_ogive = predict_mod(param = hake, FM_change = seq(0, 2, 0.1), type = "ThompBell",
                               s_list = list(selecType = "trawl_ogive", L50 = 50, L75 = 55),
                               plot = FALSE),
      stop("unknown Thompson and Bell run ", run)))
  }
  SS_TB[[run]]
}

run_smoothspline <- function(case) {
  dir <- case_dir("smoothspline", case$case)
  x <- eval_r(case$x)
  y <- eval(str2lang(case$y), list(x = x), globalenv())
  spar <- eval_r(case$spar)
  stopifnot(is.numeric(x), is.null(y) || is.numeric(y), is.numeric(spar), length(spar) == 1)
  # xy.coords(x, NULL): y is x and x its index, which is what the port is given
  fit_x <- if (is.null(y)) seq_along(x) else x
  fit_y <- if (is.null(y)) x else y
  write_values(file.path(dir, "x.csv"), fit_x)
  write_values(file.path(dir, "y.csv"), fit_y)
  writeLines(c("name,value", paste0("spar,", num(spar))), file.path(dir, "args.csv"))

  fit <- call_r(dir, case$case, function() smooth.spline(x = x, y = y, spar = spar))
  if (is.null(fit)) return(invisible())
  stopifnot(identical(fit$data$x, as.double(fit_x)), identical(fit$data$y, as.double(fit_y)))
  writeLines(c("x,y,w,yin,lev",
               paste(num(fit$x), num(fit$y), num(fit$w), num(fit$yin), num(fit$lev), sep = ",")),
             file.path(dir, "fit.csv"))
  scalars <- c(n = fit$n, tol = fit$tol, df = fit$df, lambda = fit$lambda, ratio = fit$ratio,
               spar = fit$spar, cv.crit = fit$cv.crit, pen.crit = fit$pen.crit, crit = fit$crit,
               nk = fit$fit$nk, min = fit$fit$min, range = fit$fit$range,
               errorI = fit$iparms[["errorI"]])
  writeLines(c("name,value", paste(names(scalars), num(scalars), sep = ",")),
             file.path(dir, "scalars.csv"))
  write_values(file.path(dir, "knot.csv"), fit$fit$knot)
  write_values(file.path(dir, "coef.csv"), fit$fit$coef)

  newx <- if (nzchar(case$newx)) eval(str2lang(case$newx), list(x = fit_x), globalenv()) else
    seq(0, max(x, na.rm = TRUE), length.out = 500)
  newx <- as.numeric(newx)
  write_values(file.path(dir, "newx.csv"), newx)
  pred <- tryCatch(lapply(0:4, function(d) predict(fit, x = newx, deriv = d)$y),
                   error = function(e) e)
  if (inherits(pred, "error")) {
    writeLines(conditionMessage(pred), file.path(dir, "predict_error.txt"))
    cat(sprintf("%-26s predict error: %s\n", case$case, conditionMessage(pred)))
    return(invisible())
  }
  stopifnot(all(lengths(pred) == length(newx)))
  writeLines(c("x,d0,d1,d2,d3,d4",
               if (length(newx) > 0) do.call(paste, c(list(num(newx)), lapply(pred, num), sep = ","))),
             file.path(dir, "predict.csv"))
  cat(sprintf("%-26s %d points, %d unique, nk %d, lambda %.6g, df %.6g\n", case$case, fit$n,
              length(fit$x), as.integer(fit$fit$nk), fit$lambda, fit$df))
}

# test-predict_mod.R's length-based stock: constant F, length classes past Linf, no meanValue.
lb_stock <- function(Linf = 60) {
  ml <- seq(5, 79, 2)
  list(midLengths = ml, Linf = Linf, K = 0.3, t0 = 0, M = 0.3,
       FM = rep(0.5, length(ml)), a = 0.01, b = 3)
}

# hake with its growth, mortality, maturity and length-weight parameters in par, as an lfq list
# carries them after ELEFAN; ... changes or adds elements (par = list(...) those of par).
hake_par <- function(...) {
  p <- list(midLengths = hake$midLengths, meanValue = hake$meanValue, FM = hake$FM,
            par = list(Linf = 130, K = 0.1, M = 0.28, a = 1e-05, b = 3, Lmat = 45, wmat = 9))
  modifyList(p, list(...))
}

# The elements of a param list that stock_sim and predict_mod's Thompson and Bell model read:
# ages.csv or midlengths.csv, param.csv and, when param has par, par.csv.
STOCK_PARAM <- c("meanWeight", "meanValue", "FM", "Z", "M", "Linf", "K", "t0", "tc", "Lc", "Lmat",
                 "wmat", "a", "b")
write_stock_param <- function(dir, param) {
  stopifnot(is.list(param))
  age <- "age" %in% names(param)
  stopifnot(xor(age, "midLengths" %in% names(param)))
  if (!age) {
    stopifnot(is.numeric(param$midLengths))
    writeLines(c("length", num(param$midLengths)), file.path(dir, "midlengths.csv"))
  } else if (is.character(param$age)) {
    stopifnot(!any(grepl(",", param$age)))
    writeLines(c("label", ifelse(is.na(param$age), "NA", param$age)), file.path(dir, "ages.csv"))
  } else {
    writeLines(c("age", num(param$age)), file.path(dir, "ages.csv"))
  }
  rows <- function(l) {
    # R's $ matches partially: an element that is missing must not be found under a longer
    # name (res$M as MA, res$a as age for length data), which the Rust types cannot hold
    for (r in setdiff(STOCK_PARAM, c(names(l), if (age) "a")))
      if (any(startsWith(names(l), r))) stop("param: $", r, " would match partially")
    p <- l[names(l) %in% STOCK_PARAM]
    stopifnot(all(vapply(p, is.numeric, TRUE)), !anyDuplicated(names(p)))
    c("name,value", if (length(p) > 0) paste(names(p), vapply(p, function(v) paste(num(v), collapse = " "), ""), sep = ","))
  }
  writeLines(rows(param), file.path(dir, "param.csv"))
  if ("par" %in% names(param)) {
    stopifnot(is.list(param$par))
    writeLines(rows(param$par), file.path(dir, "par.csv"))
  }
}

# stock_sim: param is an R expression giving the param list; age_unit, stock_size_1 and
# plus_group R expressions (empty: R's default).
run_stocksim <- function(case) {
  dir <- case_dir("stocksim", case$case)
  param <- eval_r(case$param)
  write_stock_param(dir, param)
  args <- list(param = param)
  rows <- character(0)
  for (name in c("age_unit", "stock_size_1", "plus_group")) {
    if (!nzchar(case[[name]])) next
    v <- eval_r(case[[name]])
    stopifnot(length(v) == 1)
    args[[name]] <- v
    rows <- c(rows, paste0(name, ",", if (is.character(v)) v else num(v)))
  }
  writeLines(c("name,value", rows), file.path(dir, "args.csv"))

  res <- call_r(dir, case$case, function() do.call(stock_sim, args))
  if (is.null(res)) return(invisible())
  # ret <- c(res, res2): stock_sim's own are the last of each name
  last <- function(name) rev(res[names(res) == name])[[1]]
  outs <- intersect(c("dt", "N", "dead", "C", "Y", "B", "SSB", "V"), names(res))
  stopifnot(identical(outs, if ("age" %in% names(param)) c("dt", "N", "dead", "C", "Y", "B", "V")
                            else c("N", "dead", "C", "Y", "B", "SSB", "V")))
  values <- lapply(setNames(nm = outs), function(o) as.numeric(last(o)))
  writeLines(c("name,length", paste(outs, lengths(values), sep = ",")), file.path(dir, "shape.csv"))
  writeLines(c("output,i,value", unlist(lapply(outs, function(o)
    if (length(values[[o]]) == 0) character(0) else
      paste(o, seq_along(values[[o]]), num(values[[o]]), sep = ",")))),
    file.path(dir, "results.csv"))
  totals <- last("totals")
  stopifnot(is.data.frame(totals), nrow(totals) == 1)
  writeLines(c("name,value", paste(names(totals), num(unlist(totals)), sep = ",")),
             file.path(dir, "totals.csv"))
  cat(sprintf("%-26s %d classes, totals %s\n", case$case, length(values$N),
              paste(format(unlist(totals), digits = 6), collapse = " ")))
}

# predict_mod(type = "ThompBell") with Lc_change or tc_change: param is an R expression giving
# the param list; the other columns are R expressions for the arguments of the same name
# (curr_E and curr_Lc for curr.E and curr.Lc), empty for R's default.
run_predictmod_tb_grid <- function(case) {
  dir <- case_dir("predictmod_tb_grid", case$case)
  param <- eval_r(case$param)
  write_stock_param(dir, param)
  value <- function(v) if (is.character(v) || is.logical(v)) paste(v, collapse = " ") else
    paste(num(v), collapse = " ")
  args <- list(param = param, type = "ThompBell", hide.progressbar = TRUE)
  columns <- c(FM_change = "FM_change", E_change = "E_change", Lc_change = "Lc_change",
               tc_change = "tc_change", curr_E = "curr.E", curr_Lc = "curr.Lc",
               FM_relative = "FM_relative", stock_size_1 = "stock_size_1", age_unit = "age_unit",
               plus_group = "plus_group", LW_unit = "LW_unit")
  rows <- character(0)
  for (column in names(columns)) {
    if (!nzchar(case[[column]])) next
    v <- eval_r(case[[column]])
    args[[columns[[column]]]] <- v
    rows <- c(rows, paste0(columns[[column]], ",", value(v)))
  }
  stopifnot(!is.null(args$Lc_change) || !is.null(args$tc_change))
  if (nzchar(case$s_list)) {
    s_list <- eval_r(case$s_list)
    stopifnot(is.list(s_list))
    args$s_list <- s_list
    rows <- c(rows, paste0("s_list_length,", length(s_list)))
    writeLines(c("name,value", paste(names(s_list), vapply(s_list, value, ""), sep = ",")),
               file.path(dir, "s_list.csv"))
  }
  writeLines(c("name,value", rows), file.path(dir, "args.csv"))

  res <- call_r(dir, case$case, function() {
    capture.output(r <- do.call(predict_mod, args))
    r
  })
  if (is.null(res)) return(invisible())
  # ret <- c(res, list(FM_change, ...)): predict_mod's own are the last of each name
  last <- function(name) rev(res[names(res) == name])[[1]]
  vec <- function(name) {
    v <- last(name)
    stopifnot(is.numeric(v), is.null(dim(v)))
    writeLines(c(name, num(v)), file.path(dir, paste0(name, ".csv")))
  }
  for (name in c("FM_change", "E_change", "Lt", "sel")) vec(name)
  for (name in c("Lc_change", "tc_change")) if (!is.null(last(name))) vec(name)
  nfm <- length(last("FM_change"))
  nlc <- nrow(res$df_Es)
  for (m in c("C", "Y", "V", "B", "SSB", "SPR")) {
    mat <- last(paste0("mat_FM_Lc_com.", m))
    stopifnot(is.matrix(mat), nrow(mat) == nfm, nlc %% ncol(mat) == 0)
    writeLines(c(paste0("lc", seq_len(ncol(mat)), collapse = ","),
                 vapply(seq_len(nrow(mat)), function(i) paste(num(mat[i, ]), collapse = ","), "")),
               file.path(dir, paste0("mat_", m, ".csv")))
  }
  writeLines(write_frame(res$df_Es), file.path(dir, "df_Es.csv"))
  if (!is.null(res$currents)) writeLines(write_frame(res$currents), file.path(dir, "currents.csv"))
  cat(sprintf("%-26s %d FM x %d Lc, Fmax %s\n", case$case, nfm, ncol(res$mat_FM_Lc_com.Y),
              paste(format(res$df_Es$Fmax, digits = 6), collapse = " ")))
}

# vpa_boot: VPA(param, boot = boot, ...), which calls VPA_boot. source is the lfq data (as for
# catchcurve_boot), with a and b (R expressions; empty: none) added as param$a and param$b; boot
# an R expression giving the lfqBoot object (vb_chain and vb_hand below help); natMort the name
# of its column; catch_corFac, landings, sampleWeight, yearSel, binSize and CI R expressions,
# and catch_unit, LW_unit, raiseBy, analysis_type, algorithm and yearCombine as they are (empty:
# R's default).
#
# vb_chain(rows): the assessment chain of test-bootstrap-assessment.R on the resamples `rows`
# of alba_boot: M_empirical's Then_growth, a third of it as M_low (Then's M is above Z for
# alba), and catchCurve with the selection ogive and natMort = "M_low", alba's two years
# combined. Computed once per `rows`.
VB_CHAIN <- new.env()
vb_chain <- function(rows = 1:15) {
  key <- paste(c(range(rows), length(rows)), collapse = "_")
  if (is.null(VB_CHAIN[[key]])) {
    lfq <- alba
    lfq$a <- 0.0001
    lfq$b <- 3
    m <- M_empirical(method = "Then_growth", boot = cc_boot(alba_boot, rows))
    m$bootRaw$M_low <- m$bootRaw$M_Then / 3
    VB_CHAIN[[key]] <- suppressWarnings(suppressMessages(
      catchCurve(lfq, boot = m, calc_ogive = TRUE, natMort = "M_low", yearCombine = TRUE,
                 plot = FALSE)))
  }
  VB_CHAIN[[key]]
}
# vb_hand(Linf, K, M, FM): an lfqBoot object made by hand, with the seeds 1, 2, ...
vb_hand <- function(Linf, K = 2, M = 0.8, FM = 1.2) {
  br <- data.frame(Linf = Linf, K = K, M = M, FM = FM)
  structure(list(bootRaw = br, seed = seq_len(nrow(br))), class = "lfqBoot")
}
run_vpa_boot <- function(case) {
  dir <- case_dir("vpa_boot", case$case)
  lfq <- load_lfq(case$source)
  arg <- function(name, default = NULL, f = eval_r)
    if (nzchar(case[[name]])) f(case[[name]]) else default
  if (nzchar(case$a)) lfq$a <- eval_r(case$a)
  if (nzchar(case$b)) lfq$b <- eval_r(case$b)
  write_wide(file.path(dir, "input.csv"), lfq$midLengths, lfq$dates, lfq$catch)
  boot <- eval_r(case$boot)
  br <- boot$bootRaw
  natMort <- case$natMort
  stopifnot(nzchar(natMort), all(c("Linf", "K", "FM", natMort) %in% names(br)))
  n <- nrow(br)
  writeLines(c("x,seed,Linf,K,M,FM", vapply(seq_len(n), function(x)
    paste(c(x, num(c(boot$seed[x], br$Linf[x], br$K[x], br[[natMort]][x], br$FM[x]))),
          collapse = ","), "")),
    file.path(dir, "boot.csv"))

  args <- list(natMort = natMort, catch_unit = arg("catch_unit", NA, identity),
               catch_corFac = arg("catch_corFac", NA), LW_unit = arg("LW_unit", "kg", identity),
               analysis_type = arg("analysis_type", "VPA", identity),
               algorithm = arg("algorithm", "new", identity),
               yearSel = arg("yearSel", NA),
               yearCombine = as.logical(arg("yearCombine", "FALSE", identity)),
               binSize = arg("binSize", NA), CI = arg("CI", 95))
  # a and b as VPA_boot reads them (lines 18-19)
  a <- if (!is.null(lfq$par$a)) lfq$par$a else lfq$a
  b <- if (!is.null(lfq$par$b)) lfq$par$b else lfq$b
  writeLines(c("name,value",
               paste0("natMort,", natMort),
               if (!is.null(a)) paste0("a,", num(a)),
               if (!is.null(b)) paste0("b,", num(b)),
               paste0("catch_unit,", if (is.na(args$catch_unit)) "" else args$catch_unit),
               paste0("catch_corFac,", if (is.na(args$catch_corFac[1])) "" else
                 paste(num(args$catch_corFac), collapse = " ")),
               paste0("LW_unit,", args$LW_unit),
               paste0("analysis_type,", args$analysis_type),
               paste0("algorithm,", args$algorithm),
               if (is.na(args$yearSel[1])) "yearSel," else paste0("yearSel,", num(args$yearSel)),
               paste0("yearCombine,", toupper(args$yearCombine)),
               paste0("binSize,", if (is.na(args$binSize)) "" else num(args$binSize)),
               paste0("CI,", num(args$CI))),
             file.path(dir, "options.csv"))
  landings <- arg("landings")
  if (!is.null(landings)) {
    args <- c(args, list(landings = landings, sampleWeight = arg("sampleWeight"),
                         raiseBy = arg("raiseBy", "sample", identity)))
    write_named(file.path(dir, "landings.csv"), landings)
    if (!is.null(args$sampleWeight))
      write_named(file.path(dir, "sampleweight.csv"), args$sampleWeight)
    writeLines(c("name,value", paste0("raiseBy,", args$raiseBy)), file.path(dir, "raise.csv"))
  }

  # the plus_group VPA_boot passes to VPA for each resample (x, from VPA_boot's frame), and
  # VPA_boot's skip on exit
  for (v in c(".parrotfish_pg", ".parrotfish_vb")) {
    if (exists(v, envir = globalenv())) rm(list = v, envir = globalenv())
  }
  assign(".parrotfish_pg", list(), envir = globalenv())
  ns <- asNamespace("TropFishR")
  capture.output(suppressMessages({
    trace("VPA", where = ns, print = FALSE, tracer = quote({
      .pf <- Filter(function(e) exists("FMvecVPA", envir = e, inherits = FALSE), sys.frames())
      if (is.null(boot) && length(.pf) > 0)
        assign(".parrotfish_pg", c(get(".parrotfish_pg", envir = globalenv()),
          list(c(get("x", envir = .pf[[length(.pf)]]), plus_group))), envir = globalenv())
    }))
    trace("VPA_boot", where = ns, print = FALSE, exit = quote(if (exists("FMvecVPA", inherits = FALSE))
      assign(".parrotfish_vb", list(skip = skip), envir = globalenv())))
  }))
  on.exit(suppressMessages({
    untrace("VPA", where = ns)
    untrace("VPA_boot", where = ns)
  }))
  msgs <- character(0)
  res <- call_r(dir, case$case, function() {
    tc <- textConnection(NULL, "w")
    sink(tc)
    on.exit({ sink(); msgs <<- textConnectionValue(tc); close(tc) })
    do.call(TropFishR::VPA, c(list(param = lfq, boot = boot, plot = FALSE), args))
  })
  if (length(msgs) > 0) writeLines(msgs, file.path(dir, "messages.txt"))
  if (is.null(res)) return(invisible())

  # VPA_boot adds N and B to bootRaw, maxDen, median and CI, and FMvecVPA to misc
  stopifnot(inherits(res, "lfqBoot"), identical(res$seed, boot$seed),
            identical(res$bootRaw[names(br)], br),
            identical(setdiff(names(res$bootRaw), names(br)), c("N", "B")),
            identical(setdiff(names(res$misc), names(boot$misc)), "FMvecVPA"),
            length(res$misc$FMvecVPA) == n)
  skip <- get(".parrotfish_vb", envir = globalenv())$skip
  pg <- rep(NA, n)
  for (r in get(".parrotfish_pg", envir = globalenv())) pg[r[1]] <- as.logical(r[2])
  writeLines(c("x,N,B,plus_group,skip", vapply(seq_len(n), function(x)
    paste(x, num(res$bootRaw$N[x]), num(res$bootRaw$B[x]),
          if (is.na(pg[x])) "NA" else toupper(pg[x]),
          if (is.na(skip[x])) "NA" else skip[x], sep = ","), "")),
    file.path(dir, "resamples.csv"))
  fm <- unlist(lapply(seq_len(n), function(x) {
    d <- res$misc$FMvecVPA[[x]]
    if (is.null(d)) character(0) else
      paste(x, seq_len(nrow(d)), num(d$midLengths), num(d$FM), sep = ",")
  }))
  writeLines(c("x,i,midLength,FM", fm), file.path(dir, "fmvec.csv"))
  pars <- c("N", "B")
  writeLines(c("what,name,value",
               paste("median", pars, num(res$median[pars]), sep = ","),
               paste("CI_lo", pars, num(res$CI["lo", pars]), sep = ","),
               paste("CI_up", pars, num(res$CI["up", pars]), sep = ","),
               paste("maxDen", pars, num(res$maxDen[pars]), sep = ",")),
             file.path(dir, "summary.csv"))
  cat(sprintf("%-26s %d resamples, %d skipped, median N %s, B %s\n", case$case, n,
              sum(!is.na(skip)), format(res$median[["N"]], digits = 6),
              format(res$median[["B"]], digits = 6)))
}

# predict_mod(type = "ThompBell") with FM_change only (no Lc_change or tc_change): param is an
# R expression giving the param list; the other columns are R expressions for the arguments of
# the same name (curr_E and curr_Lc for curr.E and curr.Lc), empty for R's default.
run_predictmod_tb_fm <- function(case) {
  dir <- case_dir("predictmod_tb_fm", case$case)
  param <- eval_r(case$param)
  write_stock_param(dir, param)
  value <- function(v) if (is.character(v) || is.logical(v)) paste(v, collapse = " ") else
    paste(num(v), collapse = " ")
  args <- list(param = param, type = "ThompBell", hide.progressbar = TRUE)
  columns <- c(FM_change = "FM_change", E_change = "E_change", curr_E = "curr.E",
               curr_Lc = "curr.Lc", FM_relative = "FM_relative", stock_size_1 = "stock_size_1",
               age_unit = "age_unit", plus_group = "plus_group", LW_unit = "LW_unit")
  rows <- character(0)
  for (column in names(columns)) {
    if (!nzchar(case[[column]])) next
    v <- eval_r(case[[column]])
    args[[columns[[column]]]] <- v
    rows <- c(rows, paste0(columns[[column]], ",", value(v)))
  }
  if (nzchar(case$s_list)) {
    s_list <- eval_r(case$s_list)
    stopifnot(is.list(s_list))
    args$s_list <- s_list
    rows <- c(rows, paste0("s_list_length,", length(s_list)))
    writeLines(c("name,value", paste(names(s_list), vapply(s_list, value, ""), sep = ",")),
               file.path(dir, "s_list.csv"))
  }
  writeLines(c("name,value", rows), file.path(dir, "args.csv"))

  res <- call_r(dir, case$case, function() {
    capture.output(r <- do.call(predict_mod, args))
    r
  })
  if (is.null(res)) return(invisible())
  # ret <- c(res, res2, list(df_Es = df_Es)): predict_mod's own are the last of each name
  last <- function(name) rev(res[names(res) == name])[[1]]
  age <- "age" %in% names(param)
  cols <- if (age) c("totC", "totY", "totV", "meanB", "FM_change", "E_change")
          else c("totC", "totY", "totV", "meanB", "meanSSB", "SPR", "FM_change", "E_change")
  for (c_name in cols) stopifnot(c_name %in% names(res))
  if (age) stopifnot(!("meanSSB" %in% names(res)), !("SPR" %in% names(res)))
  totals <- as.data.frame(lapply(setNames(nm = cols), last), check.names = FALSE)
  writeLines(write_frame(totals), file.path(dir, "totals.csv"))

  df_es <- res$df_Es
  stopifnot(is.data.frame(df_es), nrow(df_es) == 1)
  cell <- function(col) {
    v <- col[1]
    if (is.character(v)) {
      stopifnot(startsWith(v, "Error "))
      "try-error"
    } else {
      num(as.numeric(v))
    }
  }
  writeLines(c(paste(names(df_es), collapse = ","),
               paste(vapply(df_es, cell, ""), collapse = ",")),
             file.path(dir, "df_Es.csv"))
  if (!is.null(res$currents)) writeLines(write_frame(res$currents), file.path(dir, "currents.csv"))
  cat(sprintf("%-26s %d FM, Fmax %s, F01 %s, F05 %s, F04 %s\n", case$case, nrow(totals),
              format(df_es$Fmax, digits = 6), format(df_es$F01, digits = 6),
              format(df_es$F05, digits = 6), format(df_es$F04, digits = 6)))
}

# predictmod_boot: predict_mod(param, boot = boot, ...), which calls predict_mod_boot. source is
# the lfq data (as for vpa_boot), with a, b, Lmat, wmat, Lr and tr (R expressions; empty: none)
# added to param; boot an R expression giving the lfqBoot object (vb_chain, pm_vpa and pm_hand
# below help); natMort the name of its column; type, bootSel, LW_unit and age_unit as they are,
# FM_change, stock_size_1, binSize and CI R expressions (empty: R's default).
#
# pm_vpa(rows): vb_chain(rows) after VPA with boot (alba with a = 0.0001, b = 3), for
# misc$FMvecVPA. Computed once per `rows`.
PM_VPA <- new.env()
pm_vpa <- function(rows = 1:15) {
  key <- paste(c(range(rows), length(rows)), collapse = "_")
  if (is.null(PM_VPA[[key]])) {
    lfq <- alba
    lfq$a <- 0.0001
    lfq$b <- 3
    PM_VPA[[key]] <- suppressWarnings(suppressMessages(
      VPA(lfq, boot = vb_chain(rows), natMort = "M_low", yearCombine = TRUE, plot = FALSE)))
  }
  PM_VPA[[key]]
}
# pm_hand(Linf, K, M, FM, L50, L75, fmvec): an lfqBoot object made by hand, with the seeds 1,
# 2, ...; fmvec, a list of data frames (midLengths, FM) or NULLs, becomes misc$FMvecVPA
pm_hand <- function(Linf, K = 2, M = 0.8, FM = 1.2, L50 = 5, L75 = 6, fmvec = NULL) {
  br <- data.frame(Linf = Linf, K = K, M = M, FM = FM, L50 = L50, L75 = L75)
  b <- structure(list(bootRaw = br, seed = seq_len(nrow(br))), class = "lfqBoot")
  if (!is.null(fmvec)) b$misc <- list(FMvecVPA = fmvec)
  b
}
run_predictmod_boot <- function(case) {
  dir <- case_dir("predictmod_boot", case$case)
  lfq <- load_lfq(case$source)
  for (p in c("a", "b", "Lmat", "wmat", "Lr", "tr")) {
    if (nzchar(case[[p]])) lfq[[p]] <- eval_r(case[[p]])
  }
  write_wide(file.path(dir, "input.csv"), lfq$midLengths, lfq$dates, lfq$catch)
  boot <- eval_r(case$boot)
  br <- boot$bootRaw
  natMort <- case$natMort
  n <- nrow(br)
  col <- function(name) if (name %in% names(br)) as.numeric(br[[name]]) else rep(NA_real_, n)
  writeLines(c("x,seed,Linf,K,M,FM,L50,L75", vapply(seq_len(n), function(x)
    paste(c(x, num(c(boot$seed[x], br$Linf[x], br$K[x], col(natMort)[x], col("FM")[x],
                     col("L50")[x], col("L75")[x]))), collapse = ","), "")),
    file.path(dir, "boot.csv"))
  if (!is.null(boot$misc$FMvecVPA)) {
    fm <- unlist(lapply(seq_len(n), function(x) {
      d <- boot$misc$FMvecVPA[[x]]
      if (is.null(d)) character(0) else
        paste(x, seq_len(nrow(d)), num(d$midLengths), num(d$FM), sep = ",")
    }))
    writeLines(c("x,i,midLength,FM", fm), file.path(dir, "fmvec.csv"))
  }
  # a, b, ... as predict_mod_boot reads them (getPar)
  getPar <- function(name) if (!is.null(lfq$par[[name]])) lfq$par[[name]] else lfq[[name]]
  pars <- c("a", "b", "Lmat", "wmat", "Lr", "tr")
  writeLines(c("name,value", unlist(lapply(pars, function(p)
    if (!is.null(getPar(p))) paste0(p, ",", num(getPar(p)))))),
    file.path(dir, "param.csv"))

  arg <- function(name, default = NULL, f = eval_r)
    if (nzchar(case[[name]])) f(case[[name]]) else default
  args <- list(type = case$type, FM_change = arg("FM_change", NA), natMort = natMort,
               bootSel = arg("bootSel", "catchCurve", identity),
               LW_unit = arg("LW_unit", "kg", identity),
               stock_size_1 = arg("stock_size_1", NA),
               age_unit = arg("age_unit", "year", identity),
               binSize = arg("binSize", NA), CI = arg("CI", 95))
  blank_na <- function(v) if (length(v) == 1 && is.na(v)) "" else paste(num(v), collapse = " ")
  writeLines(c("name,value",
               paste0("natMort,", natMort),
               paste0("type,", args$type),
               paste0("FM_change,", if (length(args$FM_change) == 1 && is.na(args$FM_change))
                 "NA" else paste(num(args$FM_change), collapse = " ")),
               paste0("bootSel,", args$bootSel),
               paste0("LW_unit,", args$LW_unit),
               paste0("stock_size_1,", blank_na(args$stock_size_1)),
               paste0("age_unit,", args$age_unit),
               paste0("binSize,", blank_na(args$binSize)),
               paste0("CI,", num(args$CI))),
             file.path(dir, "options.csv"))

  # predict_mod_boot's skip and FMcurr on exit
  if (exists(".parrotfish_pmb", envir = globalenv())) rm(".parrotfish_pmb", envir = globalenv())
  ns <- asNamespace("TropFishR")
  capture.output(suppressMessages(
    trace("predict_mod_boot", where = ns, print = FALSE, exit = quote(
      if (exists("skip", inherits = FALSE) && exists("FMcurr", inherits = FALSE))
        assign(".parrotfish_pmb", list(skip = skip, FMcurr = FMcurr), envir = globalenv())))))
  on.exit(suppressMessages(untrace("predict_mod_boot", where = ns)))
  res <- call_r(dir, case$case, function()
    do.call(TropFishR::predict_mod, c(list(param = lfq, boot = boot), args)))
  if (is.null(res)) return(invisible())

  stopifnot(inherits(res, "lfqBoot"), identical(res$seed, boot$seed),
            identical(res$bootRaw[names(br)], br))
  added <- setdiff(names(res$bootRaw), names(br))
  tr <- get(".parrotfish_pmb", envir = globalenv())
  writeLines(c(paste(c("x", "skip", "FMcurr", added), collapse = ","),
               vapply(seq_len(n), function(x)
                 paste(c(x, if (is.na(tr$skip[x])) "NA" else tr$skip[x], num(tr$FMcurr[x]),
                         num(vapply(added, function(a) res$bootRaw[[a]][x], 0))),
                       collapse = ","), "")),
             file.path(dir, "resamples.csv"))
  writeLines(c("what,name,value",
               paste("median", added, num(res$median[added]), sep = ","),
               paste("CI_lo", added, num(res$CI["lo", added]), sep = ","),
               paste("CI_up", added, num(res$CI["up", added]), sep = ","),
               paste("maxDen", added, num(res$maxDen[added]), sep = ",")),
             file.path(dir, "summary.csv"))
  stopifnot(identical(res$misc$predType, case$type))
  if (!is.null(res$misc$FM_change))
    writeLines(c("value", num(res$misc$FM_change)), file.path(dir, "fm_change.csv"))
  curves <- unlist(lapply(c("totY", "meanB"), function(what) {
    l <- res$misc[[what]]
    c(paste(what, "length", length(l), "NA", sep = ","),
      unlist(lapply(seq_along(l), function(pos) if (!is.null(l[[pos]]))
        paste(what, pos, seq_along(l[[pos]]), num(l[[pos]]), sep = ","))))
  }))
  writeLines(c("what,pos,i,value", curves), file.path(dir, "curves.csv"))
  cat(sprintf("%-26s %d resamples, %d skipped, median %s\n", case$case, n,
              sum(!is.na(tr$skip)),
              paste(added, format(res$median[added], digits = 6), collapse = " ")))
}

# prod_mod: source is an R expression giving the data (a data frame or a list).
run_prodmod <- function(case) {
  dir <- case_dir("prodmod", case$case)
  data <- eval_r(case$source)
  cols <- intersect(c("year", "Y", "f", "CPUE"), names(data))
  stopifnot(all(vapply(cols, function(n) is.numeric(data[[n]]), TRUE)))
  writeLines(c("name,value", unlist(lapply(cols, function(n) paste(n, num(data[[n]]), sep = ",")))),
             file.path(dir, "input.csv"))
  res <- call_r(dir, case$case, function() prod_mod(data, plot = FALSE))
  if (is.null(res)) return(invisible())
  vec <- res[c("year", "Y", "f", "CPUE", "ln_CPUE")]
  stopifnot(length(unique(lengths(vec))) == 1)
  writeLines(c(paste(names(vec), collapse = ","),
               vapply(seq_along(vec$year), function(i)
                 paste(vapply(vec, function(v) num(v[i]), ""), collapse = ","), "")),
             file.path(dir, "vectors.csv"))
  stopifnot(length(res$Schaefer_lm) == 2, length(res$Fox_lm) == 2)
  out <- c(Schaefer_a = res$Schaefer_lm[1], Schaefer_b = res$Schaefer_lm[2],
           Fox_a = res$Fox_lm[1], Fox_b = res$Fox_lm[2],
           Schaefer_MSY = res$Schaefer_MSY, Schaefer_fMSY = res$Schaefer_fMSY,
           Schaefer_Bv = res$Schaefer_Bv, Fox_MSY = res$Fox_MSY, Fox_fMSY = res$Fox_fMSY,
           Fox_Bv = res$Fox_Bv)
  stopifnot(length(out) == 10)
  writeLines(c("name,value", paste(c("Schaefer_a", "Schaefer_b", "Fox_a", "Fox_b", "Schaefer_MSY",
                                     "Schaefer_fMSY", "Schaefer_Bv", "Fox_MSY", "Fox_fMSY", "Fox_Bv"),
                                   num(unname(out)), sep = ",")),
             file.path(dir, "result.csv"))
  cat(sprintf("%-26s Schaefer MSY %s, Fox MSY %s\n", case$case,
              format(res$Schaefer_MSY, digits = 8), format(res$Fox_MSY, digits = 8)))
}

# select: source is an R expression giving param.
run_select <- function(case) {
  dir <- case_dir("select", case$case)
  param <- eval_r(case$source)
  ml <- param$midLengths
  if (!is.null(ml)) {
    if (is.numeric(ml)) {
      writeLines(c("length", num(ml)), file.path(dir, "midlengths.csv"))
    } else {
      labels <- as.character(ml)
      stopifnot(!anyNA(labels), !any(grepl(",", labels)))
      writeLines(c("label", labels), file.path(dir, "midlengths.csv"))
    }
  }
  catch <- as.matrix(param$CatchPerNet_mat)
  writeLines(c(paste0("catch", seq_len(ncol(catch)), collapse = ","),
               vapply(seq_len(nrow(catch)), function(i) paste(num(catch[i, ]), collapse = ","), "")),
             file.path(dir, "catch.csv"))
  writeLines(c("name,value",
               if (!is.null(param$type)) paste0("type,", param$type),
               if (!is.null(param$meshSizes)) paste0("meshSizes,", paste(num(param$meshSizes), collapse = " "))),
             file.path(dir, "param.csv"))
  res <- call_r(dir, case$case, function() select(param, plot = FALSE))
  if (is.null(res)) return(invisible())
  gillnet <- param$type == "gillnet"
  # the results are the last elements of c(res, res2) (param's own come first)
  out <- tail(unclass(res), if (gillnet) 9 else 11)
  vec_names <- if (gillnet) c("classes.num", "SNet1", "SNet2", "lnNet2_Net1") else
    c("classes.num", "SLobs", "SLest", "lnSL")
  scalar_names <- if (gillnet) c("LmNet1", "LmNet2", "SF", "stand.dev") else
    c("S1", "S2", "L25", "L50", "L75", "SF")
  stopifnot(all(c(vec_names, scalar_names, "linear_mod") %in% names(out)))
  if (length(unique(lengths(out[vec_names]))) != 1 || any(lengths(out[scalar_names]) != 1)) {
    # without meshSizes: results of length 0 (Rust rejects)
    writeLines(c("name,length", paste(c(vec_names, scalar_names),
                                      lengths(out[c(vec_names, scalar_names)]), sep = ",")),
               file.path(dir, "lengths.csv"))
    cat(sprintf("%-26s results of unequal lengths\n", case$case))
    return(invisible())
  }
  vec <- out[vec_names]
  writeLines(c(paste(vec_names, collapse = ","),
               vapply(seq_along(vec[[1]]), function(i)
                 paste(vapply(vec, function(v) num(v[i]), ""), collapse = ","), "")),
             file.path(dir, "vectors.csv"))
  co <- coef(out$linear_mod)
  stopifnot(length(co) == 2)
  writeLines(c("name,value", paste0("lm_a,", num(unname(co[1]))), paste0("lm_b,", num(unname(co[2]))),
               paste(scalar_names, num(unlist(unname(out[scalar_names]))), sep = ",")),
             file.path(dir, "result.csv"))
  cat(sprintf("%-26s %s SF %s\n", case$case, param$type, format(out$SF, digits = 8)))
}

# recruitment: source is an R expression giving param, tsample one giving the sampling times,
# catch_column one giving catch_column (empty for R's default NA).
rec_dat <- function() list(midLengths = seq(2, 98, 4),
  catch = c(0.6, 17.6, 93, 83.2, 12.6, 0.3, 0, 0, 0, 1, 17.1, 51.4, 26.1, 2.2, 0.2, 4.5, 21.6, 17.6,
            3.7, 8.7, 10.6, 6.3, 5.6, 2.9, 0.8),
  Linf = 100, K = 0.5, t0 = 0)
# recruitment's second example: synLFQ4 with Linf 80, K 0.5 and t0 0.25
rec_syn4 <- function() { p <- synLFQ4; p$Linf <- 80; p$K <- 0.5; p$t0 <- 0.25; p }
# recruitment's example: the sampling times of an lfq object, as its day of the year / 365
rec_yday <- function(lfq) as.POSIXlt(lfq$dates, format = "%d.%m.%Y")$yday / 365
run_recruitment <- function(case) {
  dir <- case_dir("recruitment", case$case)
  param <- eval_r(case$source)
  tsample <- eval_r(case$tsample)
  catch_column <- if (nzchar(case$catch_column)) eval_r(case$catch_column) else NA
  pars <- intersect(c("Linf", "K", "t0", "D", "C", "ts"), names(param))
  stopifnot(all(vapply(pars, function(n) is.numeric(param[[n]]), TRUE)))
  writeLines(c("name,value", vapply(pars, function(n)
    paste0(n, ",", paste(num(param[[n]]), collapse = " ")), "")), file.path(dir, "param.csv"))
  ml <- param$midLengths
  if (is.numeric(ml)) {
    writeLines(c("length", num(ml)), file.path(dir, "midlengths.csv"))
  } else {
    labels <- as.character(ml)
    stopifnot(!anyNA(labels), !any(grepl(",", labels)))
    writeLines(c("label", labels), file.path(dir, "midlengths.csv"))
  }
  write_catch(file.path(dir, "catch.csv"), param$catch)
  writeLines(c("value", num(as.numeric(tsample))), file.path(dir, "tsample.csv"))
  writeLines(c("name,value", if (!all(is.na(catch_column)))
    paste0("catch_column,", paste(num(catch_column), collapse = " "))), file.path(dir, "args.csv"))
  res <- call_r(dir, case$case, function()
    recruitment(param, tsample = tsample, catch_column = catch_column, plot = FALSE))
  if (is.null(res)) return(invisible())
  vectors <- !is.matrix(res$ti)
  stopifnot(vectors == !is.matrix(res$all_recruits), vectors == !is.matrix(res$cor_months))
  has_abb <- "months_abb" %in% names(res)
  writeLines(c("name,value", paste0("vectors,", vectors), paste0("months_abb,", has_abb)),
             file.path(dir, "shape.csv"))
  sets <- function(x) {
    m <- if (is.matrix(x)) x else matrix(x, ncol = 1)
    c(paste0("set", seq_len(ncol(m)), collapse = ","),
      vapply(seq_len(nrow(m)), function(i) paste(num(m[i, ]), collapse = ","), ""))
  }
  writeLines(sets(res$ti), file.path(dir, "ti.csv"))
  writeLines(sets(res$tS_frac), file.path(dir, "ts_frac.csv"))
  writeLines(sets(res$cor_months), file.path(dir, "cor_months.csv"))
  all <- if (vectors) matrix(res$all_recruits, ncol = 1) else res$all_recruits
  stopifnot(identical(res$months, 1:12), nrow(all) == 12, length(res$mean_recruits) == 12,
            length(res$per_recruits) == 12)
  writeLines(c(paste(c("month", if (has_abb) "months_abb", paste0("all", seq_len(ncol(all))),
                       "mean_recruits", "per_recruits"), collapse = ","),
               vapply(1:12, function(m) paste(c(res$months[m], if (has_abb) res$months_abb[m],
                                                num(all[m, ]), num(res$mean_recruits[m]),
                                                num(res$per_recruits[m])), collapse = ","), "")),
             file.path(dir, "months.csv"))
  cat(sprintf("%-26s %d set(s), peak month %s\n", case$case, ncol(all),
              paste(which(res$mean_recruits == max(res$mean_recruits)), collapse = " ")))
}

# One runner per family, run in this order; each family has its cases file.
RUNNERS <- list(
  restructure = run_restructure,
  vbgf = run_vbgf,
  date2yeardec = run_date2yeardec,
  mempirical = run_mempirical,
  rrandom = run_rrandom,
  fitcurves = run_fitcurves,
  lfqcreate = run_lfqcreate,
  elefan_ga = run_elefan_ga,
  optimise = run_optimise,
  ascharacter = run_ascharacter,
  elefan = run_elefan,
  lfqmodify = run_lfqmodify,
  ageatlength = run_ageatlength,
  catchcurve = run_catchcurve,
  gensa = run_gensa,
  elefansa = run_elefansa,
  lfqresample = run_lfqresample,
  elefan_ga_boot = run_elefan_ga_boot,
  elefan_sa_boot = run_elefan_sa_boot,
  tdist = run_tdist,
  bootsummary = run_bootsummary,
  catchcurve_boot = run_catchcurve_boot,
  bootunisummary = run_bootunisummary,
  selectogive = run_selectogive,
  zbevertonholt = run_zbevertonholt,
  zcpue = run_zcpue,
  mstochthen = run_mstochthen,
  powellwetherall = run_powellwetherall,
  vpa = run_vpa,
  predictmod_ypr = run_predictmod_ypr,
  lfqraise = run_lfqraise,
  smoothspline = run_smoothspline,
  stocksim = run_stocksim,
  predictmod_tb_grid = run_predictmod_tb_grid,
  vpa_boot = run_vpa_boot,
  predictmod_tb_fm = run_predictmod_tb_fm,
  predictmod_boot = run_predictmod_boot,
  prodmod = run_prodmod,
  select = run_select,
  recruitment = run_recruitment
)

files <- sub("\\.csv$", "", list.files(file.path(REF, "cases"), pattern = "\\.csv$"))
if (!setequal(files, names(RUNNERS))) {
  stop("cases/*.csv (", paste(files, collapse = ", "), ") and RUNNERS (",
       paste(names(RUNNERS), collapse = ", "), ") must name the same families")
}
cases <- lapply(setNames(nm = names(RUNNERS)), function(family)
  read.csv(file.path(REF, "cases", paste0(family, ".csv")), colClasses = "character"))
all_names <- unlist(lapply(cases, `[[`, "case"), use.names = FALSE)
dups <- unique(all_names[duplicated(all_names)])
if (length(dups) > 0) stop("case names must be unique across families: ", paste(dups, collapse = ", "))

args <- commandArgs(trailingOnly = TRUE)
unknown <- setdiff(args, all_names)
if (length(unknown) > 0) stop("unknown case(s): ", paste(unknown, collapse = ", "))

for (family in names(RUNNERS)) {
  family_cases <- cases[[family]]
  if (length(args) > 0) family_cases <- family_cases[family_cases$case %in% args, , drop = FALSE]
  for (i in seq_len(nrow(family_cases))) RUNNERS[[family]](family_cases[i, ])
}

writeLines(c(R.version.string,
             paste("platform", R.version$platform),
             paste("TropFishR", as.character(packageVersion("TropFishR")),
                   "at commit", readLines("/opt/tropfishr-commit.txt")),
             paste("CRAN", getOption("repos")[["CRAN"]]),
             paste("BLAS", sessionInfo()$BLAS),
             paste("LAPACK", sessionInfo()$LAPACK)),
           file.path(OUT, "provenance.txt"))
file.copy("/opt/r-package-versions.csv", file.path(OUT, "r-package-versions.csv"), overwrite = TRUE)
