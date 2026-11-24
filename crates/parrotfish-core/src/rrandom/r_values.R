## R's random numbers, for the tests of parrotfish_core::rrandom (spike for #10).
##
## Writes one line per value set: a key, then the values at %.17g. Run it in the R reference
## image, from the repository root:
##
##   docker run --rm --platform linux/amd64 \
##     -v "$PWD/crates/parrotfish-core/src/rrandom:/w:ro" --entrypoint Rscript \
##     parrotfish-r-ref:15cf896-amd64 /w/r_values.R > crates/parrotfish-core/src/rrandom/r_values.txt
##
## Everything uses R's defaults: RNGkind("Mersenne-Twister", "Inversion", "Rejection").

suppressPackageStartupMessages(library(GA))

out <- function(key, x) cat(key, sprintf("%.17g", as.numeric(x)), "\n")

cat("# R", paste(R.version$major, R.version$minor, sep = "."),
    "GA", as.character(packageVersion("GA")),
    "Rcpp", as.character(packageVersion("Rcpp")),
    "RNGkind", RNGkind(), "\n")

## 1. set.seed and runif ---------------------------------------------------------------------

set.seed(1)
out("seed1_runif5", runif(5))
out("seed1_sample100_10", sample(100, 10))

seeds <- c(1, 1111, 42, 0, -1, 123456789, 2147483647, -2147483647)
for (s in seeds) {
    set.seed(s)
    out(paste0("runif3_seed_", s), runif(3))
}

## The generator's state after set.seed: .Random.seed without its first element (the kind).
set.seed(1111)
out("state_seed_1111", .Random.seed[-1])

## Across the regeneration of the 624-word state.
set.seed(1111)
u <- runif(2000)
out("seed1111_runif2000_at", u[c(1, 623, 624, 625, 1248, 1249, 2000)])

## runif with bounds is a + (b - a) * u; runif(1, a, a) draws nothing.
set.seed(5)
out("runif_bounds", c(runif(3, 35, 105), runif(2, 0.01, 1), runif(1, 2, 2), runif(1)))

## rnorm (Inversion) draws two uniforms per value: ga() calls rnorm(10) after set.seed.
set.seed(1111)
invisible(rnorm(10))
out("after_rnorm10", runif(2))

## 2. sample, uniform (R_unif_index, rejection sampling) --------------------------------------

set.seed(1111)
out("sample_replace_10", sample(10, 20, replace = TRUE))
out("sample_replace_100", sample(100, 20, replace = TRUE))
out("sample_replace_1e6", sample(1e6, 10, replace = TRUE))
out("sample_replace_intmax", sample.int(2147483647, 5, replace = TRUE))
out("sample_replace_3e9", sample.int(3e9, 5, replace = TRUE))
out("sample_replace_1", sample.int(1, 3, replace = TRUE))
out("after_sample_replace", runif(1))

set.seed(1111)
out("sample_perm_100", sample(100))
out("sample_perm_40", sample(1:40, size = 40))
out("sample_noreplace_50_7", sample(50, 7))
out("after_sample_noreplace", runif(1))

## 3. sample with prob, replace = TRUE (ProbSampleReplace with revsort; Walker's alias when
## more than 200 probabilities are large) ------------------------------------------------------

probs <- list(
    p5 = c(3, 1, 4, 1, 5),
    p40 = (1:40 %% 7),                               # zeros and ties
    p100 = floor((1:100 * 37) %% 11) + 0.5,          # ties
    catch = c(0, 0, 1, 4, 9, 15, 20, 18, 11, 5, 2, 1, 0, 1, 0),
    p300 = rep(c(1, 2, 3), 100)                      # Walker's alias (n * p > 0.1 for 300)
)
set.seed(1111)
for (nm in names(probs)) {
    p <- probs[[nm]]
    out(paste0("prob_", nm, "_p"), p)
    out(paste0("prob_", nm, "_sample"), sample(length(p), 60, replace = TRUE, prob = p))
}
out("after_prob", runif(1))

## 4. GA's C++ operators, which draw through Rcpp ---------------------------------------------

## A ga object with row i of the population equal to (i, i, i), so a selected row shows its
## index.
gaobj <- function(popSize, fitness) {
    obj <- ga("real-valued", fitness = function(x) 0, lower = c(35, 0.01, 0),
              upper = c(105, 1, 1), popSize = popSize, maxiter = 1, seed = 1,
              monitor = FALSE)
    obj@population <- matrix(as.double(rep(seq_len(popSize), 3)), ncol = 3)
    obj@fitness <- fitness
    obj
}

fits <- list(
    f40 = rep(c(-0.3, -0.1, -0.1, 0, -0.5), 8),         # negative values and ties
    f100 = ((1:100) %% 13) / 13 + 0.2,                  # positive, ties
    f40equal = rep(0.7, 40),                            # all equal: the scaling divides by 0
    f250 = ((1:250) %% 17) + 1                          # Walker's alias in Rcpp's sample
)
for (nm in names(fits)) {
    f <- fits[[nm]]
    obj <- gaobj(length(f), f)
    set.seed(2024)
    sel <- GA:::gareal_lsSelection_Rcpp(obj)
    out(paste0("lssel_", nm, "_fitness"), f)
    out(paste0("lssel_", nm, "_rows"), sel$population[, 1])
    out(paste0("lssel_", nm, "_after"), runif(1))
}

obj <- ga("real-valued", fitness = function(x) 0, lower = c(35, 0.01, 0, 0, 0),
          upper = c(105, 1, 1, 1, 1), popSize = 10, maxiter = 1, seed = 1, monitor = FALSE)
out("op_population", obj@population)                     # column-major
set.seed(99)
out("op_population_rcpp", GA:::gareal_Population_Rcpp(obj))
out("op_crossover_3_7", GA:::gareal_laCrossover_Rcpp(obj, c(3L, 7L))$children)
mut <- sapply(1:10, function(i) GA:::gareal_raMutation_Rcpp(obj, i))
out("op_mutation", mut)                                  # one column per parent
out("op_after", runif(1))

## 5. Whole ga() runs, with fitness functions of + - * / and floor only, so that the Rust
## replay computes the same fitness bit for bit. --------------------------------------------

## Plateaus of equal fitness, as ELEFAN's score has: ties in order(), in the selection
## probabilities and among the best solutions.
fit_tie3 <- function(x) {
    -floor(20 * (((x[1] - 80) / 20) * ((x[1] - 80) / 20) +
                 ((x[2] - 0.5) / 0.4) * ((x[2] - 0.5) / 0.4) +
                 (x[3] - 0.25) * (x[3] - 0.25))) / 20
}
fit_tie5 <- function(x) {
    -floor(10 * (((x[1] - 80) / 10) * ((x[1] - 80) / 10) +
                 ((x[2] - 0.5) / 0.2) * ((x[2] - 0.5) / 0.2) +
                 (x[3] - 0.25) * (x[3] - 0.25) +
                 (x[4] - 0.75) * (x[4] - 0.75) +
                 (x[5] - 0.5) * (x[5] - 0.5))) / 10
}
## No plateaus: every individual has its own fitness.
fit_smooth3 <- function(x) {
    -(((x[1] - 80) / 20) * ((x[1] - 80) / 20) +
      ((x[2] - 0.5) / 0.4) * ((x[2] - 0.5) / 0.4) +
      (x[3] - 0.25) * (x[3] - 0.25))
}

runs <- list(
    ## ELEFAN_GA's example: seasonalised, popSize 40, maxiter 50, run 20, seed 1111
    ex5 = list(fit = fit_tie5, lower = c(70, 0.25, 0, 0, 0), upper = c(90, 0.7, 1, 1, 1),
               popSize = 40, maxiter = 50, run = 20, pmutation = 0.1, seed = 1111),
    ## ELEFAN_GA's defaults: popSize 100, maxiter 200, run 50
    def3 = list(fit = fit_tie3, lower = c(35, 0.01, 0), upper = c(105, 1, 1),
                popSize = 100, maxiter = 200, run = 50, pmutation = 0.1, seed = 1),
    smooth3 = list(fit = fit_smooth3, lower = c(35, 0.01, 0), upper = c(105, 1, 1),
                   popSize = 100, maxiter = 200, run = 50, pmutation = 0.1, seed = 7),
    ## ELEFAN_GA_boot's defaults: popSize 60, maxiter 50, run 10, pmutation 0.2
    boot3 = list(fit = fit_tie3, lower = c(35, 0.01, 0), upper = c(105, 1, 1),
                 popSize = 60, maxiter = 50, run = 10, pmutation = 0.2, seed = 31)
)
for (nm in names(runs)) {
    a <- runs[[nm]]
    g <- ga("real-valued", fitness = a$fit, lower = a$lower, upper = a$upper,
            popSize = a$popSize, maxiter = a$maxiter, run = a$run,
            pmutation = a$pmutation, pcrossover = 0.8,
            elitism = base::max(1, round(a$popSize * 0.05)),
            seed = a$seed, monitor = FALSE)
    out(paste0("ga_", nm, "_iter"), g@iter)
    out(paste0("ga_", nm, "_fitnessValue"), g@fitnessValue)
    out(paste0("ga_", nm, "_solution"), t(g@solution))   # row by row
    out(paste0("ga_", nm, "_summary_max"), g@summary[, "max"])
    out(paste0("ga_", nm, "_population"), g@population)  # column-major
    out(paste0("ga_", nm, "_fitness"), g@fitness)
    out(paste0("ga_", nm, "_state"), .Random.seed[-1])
}
