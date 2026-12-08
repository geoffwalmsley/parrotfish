# Times TropFishR on the calls crates/parrotfish-core/benches/elefan.rs times in Rust (#14),
# for the Rust-vs-R table of TECHNICAL.md, "Performance". Run by ../bench_r.sh in the reference
# image; it reads the parameter sets of the fitcurves_*_bulk cases from reference/output/ and
# writes nothing. Each call is timed `reps` times (elapsed seconds); the table takes the fastest.
# system.time() counts milliseconds, so restructure is timed over `inner` calls and divided.
suppressPackageStartupMessages(library(TropFishR))

reps_fast <- as.integer(Sys.getenv("BENCH_REPS_FAST", "20"))
reps_slow <- as.integer(Sys.getenv("BENCH_REPS_SLOW", "3"))
only <- Sys.getenv("BENCH_ONLY", "") # a regular expression: time only the labels it matches

time_it <- function(label, reps, f, inner = 1) {
  if (nzchar(only) && !grepl(only, label)) return(invisible())
  f() # once untimed, as divan's warm-up
  t <- vapply(seq_len(reps), function(i) {
    gc(FALSE)
    unname(system.time(for (j in seq_len(inner)) f(), gcFirst = FALSE)["elapsed"]) / inner
  }, 0)
  cat(sprintf("%-28s fastest %10.3f ms   median %10.3f ms   (%d runs)\n",
              label, 1000 * min(t), 1000 * stats::median(t), reps))
  invisible(t)
}

par_sets <- function(case) {
  p <- read.csv(file.path("/reference/output/fitcurves", case, "par.csv"))
  lapply(seq_len(nrow(p)), function(i) as.list(p[i, ]))
}

data(alba); data(synLFQ4); data(synLFQ5)
sets <- list(
  alba = list(lfq = alba, ma = 7, case = "fitcurves_alba_bulk"),
  synLFQ4 = list(lfq = synLFQ4, ma = 11, case = "fitcurves_synLFQ4_bulk"),
  synLFQ5 = list(lfq = synLFQ5, ma = 11, case = "fitcurves_synLFQ5_bulk")
)

cat(R.version.string, "|", R.version$platform, "| TropFishR",
    as.character(packageVersion("TropFishR")), "\n\n")

for (name in names(sets)) {
  s <- sets[[name]]
  time_it(paste0("restructure/", name), reps_fast,
          function() lfqRestructure(s$lfq, MA = s$ma, addl.sqrt = FALSE), inner = 100)
}
for (name in names(sets)) {
  s <- sets[[name]]
  rs <- lfqRestructure(s$lfq, MA = s$ma, addl.sqrt = FALSE)
  pars <- par_sets(s$case)
  time_it(paste0("fit_50/", name), reps_fast,
          function() for (p in pars) lfqFitCurves(rs, par = p, agemax = NULL, flagging.out = TRUE))
}

# ELEFAN_GA: elefan_ga_defaults_alba, elefan_ga_example (synLFQ4), elefan_ga_defaults_synLFQ5
time_it("elefan_ga_run/alba", reps_slow, function() ELEFAN_GA(alba, seed = 1))
time_it("elefan_ga_run/synLFQ4", reps_slow, function() ELEFAN_GA(
  synLFQ4, seasonalised = TRUE,
  low_par = list(Linf = 70, K = 0.25, t_anchor = 0, C = 0, ts = 0),
  up_par = list(Linf = 90, K = 0.7, t_anchor = 1, C = 1, ts = 1),
  popSize = 40, maxiter = 50, run = 20, MA = 11, seed = 1111))
time_it("elefan_ga_run/synLFQ5", reps_slow, function() ELEFAN_GA(synLFQ5, seed = 2024))

# ELEFAN: elefan_example_optimise (alba), elefan_seasonal (synLFQ4), elefan_default_k (synLFQ5)
time_it("elefan_rsa/alba", reps_slow, function() ELEFAN(
  alba, MA = 5, Linf_range = seq(from = 10, to = 20, length.out = 10),
  K_range = exp(seq(from = log(0.1), to = log(2), length.out = 20)), hide.progressbar = TRUE))
time_it("elefan_rsa/synLFQ4", reps_slow, function() ELEFAN(
  synLFQ4, MA = 11, Linf_range = c(75, 80, 85), K_range = c(0.4, 0.5, 0.6), C = 0.75, ts = 0.5,
  hide.progressbar = TRUE))
time_it("elefan_rsa/synLFQ5", reps_slow, function() ELEFAN(
  synLFQ5, MA = 11, Linf_fix = 80, hide.progressbar = TRUE))
