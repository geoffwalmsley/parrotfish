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

# One runner per family, run in this order; each family has its cases file.
RUNNERS <- list(
  restructure = run_restructure,
  vbgf = run_vbgf,
  date2yeardec = run_date2yeardec,
  mempirical = run_mempirical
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
             paste("CRAN", getOption("repos")[["CRAN"]])),
           file.path(OUT, "provenance.txt"))
file.copy("/opt/r-package-versions.csv", file.path(OUT, "r-package-versions.csv"), overwrite = TRUE)
