# Runs TropFishR on the reference cases and writes the inputs and outputs at full precision,
# for the Rust parity tests (crates/parrotfish-core/tests/parity.rs). Run it through
# reference/run_r_reference.sh, which mounts reference/ at /reference.
#
#   Rscript run_reference.R [case ...]     every case in /reference/cases.csv, or the named ones
#
# Each case writes /reference/output/restructure/<case>/:
#   input.csv      the length-frequency data passed to lfqRestructure (wide format, NA kept)
#   rcounts.csv    restructured scores (lfq$rcounts)
#   peaks_mat.csv  numbered positive peaks (lfq$peaks_mat)
#   summary.csv    ASP, MA, addl_sqrt
#   error.txt      instead of the three files above, when lfqRestructure stops
#   warnings.txt   only when lfqRestructure warns
# Numbers are written with %.17g, which round-trips every double exactly.

suppressPackageStartupMessages(library(TropFishR))

REF <- "/reference"
OUT <- file.path(REF, "output")

num <- function(x) ifelse(is.na(x), "NA", sprintf("%.17g", x))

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

run_restructure <- function(case) {
  dir <- file.path(OUT, "restructure", case$case)
  unlink(dir, recursive = TRUE)
  dir.create(dir, recursive = TRUE)

  lfq <- load_lfq(case$source)
  write_wide(file.path(dir, "input.csv"), lfq$midLengths, lfq$dates, lfq$catch)

  warns <- character(0)
  res <- tryCatch(
    withCallingHandlers(
      lfqRestructure(lfq, MA = as.numeric(case$MA), addl.sqrt = as.logical(case$addl_sqrt)),
      warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") }
    ),
    error = function(e) e
  )
  if (length(warns) > 0) writeLines(warns, file.path(dir, "warnings.txt"))
  if (inherits(res, "error")) {
    writeLines(conditionMessage(res), file.path(dir, "error.txt"))
    cat(sprintf("%-22s error: %s\n", case$case, conditionMessage(res)))
    return(invisible())
  }
  write_wide(file.path(dir, "rcounts.csv"), res$midLengths, res$dates, res$rcounts)
  write_wide(file.path(dir, "peaks_mat.csv"), res$midLengths, res$dates, res$peaks_mat)
  writeLines(c("ASP,MA,addl_sqrt",
               paste(num(res$ASP), res$MA, toupper(case$addl_sqrt), sep = ",")),
             file.path(dir, "summary.csv"))
  cat(sprintf("%-22s %d x %d, ASP %.6f\n", case$case, nrow(res$rcounts), ncol(res$rcounts), res$ASP))
}

cases <- read.csv(file.path(REF, "cases.csv"), colClasses = "character")
args <- commandArgs(trailingOnly = TRUE)
unknown <- setdiff(args, cases$case)
if (length(unknown) > 0) stop("unknown case(s): ", paste(unknown, collapse = ", "))
if (length(args) > 0) cases <- cases[cases$case %in% args, ]

for (i in seq_len(nrow(cases))) run_restructure(cases[i, ])

writeLines(c(R.version.string,
             paste("platform", R.version$platform),
             paste("TropFishR", as.character(packageVersion("TropFishR")),
                   "at commit", readLines("/opt/tropfishr-commit.txt")),
             paste("CRAN", getOption("repos")[["CRAN"]])),
           file.path(OUT, "provenance.txt"))
file.copy("/opt/r-package-versions.csv", file.path(OUT, "r-package-versions.csv"), overwrite = TRUE)
