# Simulates the individual length measurements of the lfqCreate reference cases with fixed
# seeds, and writes them to /reference/input/ in the long CSV layout (date,length[,frequency]),
# where the lfqcreate cases read them (cases/lfqcreate.csv). Run it through
# reference/simulate_measurements.sh, which mounts reference/input/ at /reference/input.
#
# The files are committed: rerun this only to add or change a data set, never to make a test
# pass. Numbers are written with %.17g, so the files hold R's doubles exactly; dates as
# YYYY-MM-DD and missing values as NA.

OUT <- "/reference/input"

num <- function(x) ifelse(is.nan(x), "NaN", ifelse(is.na(x), "NA", sprintf("%.17g", x)))

write_long <- function(file, date, length, frequency = NULL) {
  date <- ifelse(is.na(date), "NA", format(date, "%Y-%m-%d"))
  cols <- list(date = date, length = num(length))
  if (!is.null(frequency)) cols$frequency <- num(frequency)
  writeLines(c(paste(names(cols), collapse = ","), do.call(paste, c(cols, sep = ","))),
             file.path(OUT, file))
  cat(sprintf("%-32s %d measurements\n", file, length(length)))
}

# The example of lfqCreate.R (roxygen @examples): lengths in mm from three Poisson modes, on
# 1000 dates evenly spread between two days. seq.Date gives fractional days there; they are
# written as the day they fall on (format() drops the fraction), the dates the example's
# aggregate_dates = TRUE lumps by month.
set.seed(1)
data <- data.frame(length.mm. = sample(c(rpois(300, lambda = 60),
                                         rpois(200, lambda = 100), rpois(100, lambda = 150)),
                                       size = 1000, replace = TRUE),
                   dates = seq.Date(as.Date("2015-10-02"), as.Date("2016-08-28"),
                                    length.out = 1000))
write_long("lfqcreate_example.csv", data$dates, data$length.mm.)

# The raw data of TropFishR's tests (tests/testthat/test-lfq.R), and the test's mm and m
# versions of it (len * 10 and len / 100).
raw <- data.frame(len = c(1.2, 1.7, 2.5, 3.1, 3.3, 4.9, 5.5, 2.2),
                  date = as.Date(c(rep("2020-01-10", 4), rep("2020-02-10", 4))),
                  n = c(1, 2, 3, 4, 5, 6, 7, 8))
write_long("lfqcreate_tests.csv", raw$date, raw$len, raw$n)
write_long("lfqcreate_tests_mm.csv", raw$date, raw$len * 10)
write_long("lfqcreate_tests_m.csv", raw$date, raw$len / 100)

# Cohorts growing by a VBGF (Linf 60 cm, K 0.5, born at 0.25 of each year), sampled on 40 random
# days over three years, 30 to 120 fish each, lengths rounded to 1 decimal (mm precision) with
# a count per length. Lengths of fish under 5 cm are not measured. Rows are shuffled, and a few
# zero lengths, missing lengths and missing dates added, which lfqCreate drops.
simulate_cohorts <- function(seed, digits, scale) {
  set.seed(seed)
  dates <- sort(as.Date("2020-01-01") + sample(0:1095, 40))
  rows <- lapply(dates, function(d) {
    n <- sample(30:120, 1)
    yd <- as.numeric(format(d, "%Y")) + (as.numeric(format(d, "%j")) - 1) / 365
    age <- (yd - 0.25) %% 1 + sample(0:3, n, replace = TRUE, prob = c(0.4, 0.3, 0.2, 0.1))
    len <- 60 * (1 - exp(-0.5 * age)) + rnorm(n, 0, 2)
    len <- len[len >= 5]
    data.frame(date = rep(d, length(len)), length = round(len * scale, digits),
               frequency = sample(1:4, length(len), replace = TRUE,
                                  prob = c(0.7, 0.15, 0.1, 0.05)))
  })
  data <- do.call(rbind, rows)
  extra <- data.frame(date = c(dates[c(3, 3, 17, 30, 30)], as.Date(NA), as.Date(NA)),
                      length = c(0, 0, NA, 0, NA, 20 * scale, 31.5 * scale),
                      frequency = c(1, 2, 1, 1, 3, 2, 1))
  data <- rbind(data, extra)
  data[sample(nrow(data)), ]
}
d <- simulate_cohorts(26, 1, 1)
write_long("lfqcreate_cohorts.csv", d$date, d$length, d$frequency)
# The same in metres, to the mm (3 decimals).
d <- simulate_cohorts(2026, 3, 1 / 100)
write_long("lfqcreate_cohorts_m.csv", d$date, d$length, d$frequency)
