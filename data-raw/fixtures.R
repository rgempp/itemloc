# Builds the test fixtures of the package from the `science` data, so that
# the tests of the factor-analytic route run without 'lavaan'. Run from the
# package root, after data-raw/datasets.R:
#   Rscript data-raw/fixtures.R
#
# Files written to tests/testthat/fixtures:
#   science_cfa_partable.csv     ordinal factor model: lhs, op, rhs, free, est
#   science_cfa_vcov.csv         covariance matrix of its free parameters
#   science_linear_partable.csv  linear factor model with a mean structure
#   science_linear_vcov.csv      covariance matrix of its free parameters
#   science_locations.csv        reference locations of the four items
#
# The reference locations are computed here from the loadings, thresholds and
# intercepts with the formulas of the indices, without calling any function
# of 'itemloc', so that the tests compare two independent computations.

stopifnot(requireNamespace("lavaan", quietly = TRUE))
load(file.path("data", "science.rda"))
items <- names(science)
model <- paste("attitude =~", paste(items, collapse = " + "))
out <- file.path("tests", "testthat", "fixtures")

export <- function(fit, stem) {
  stopifnot(lavaan::lavInspect(fit, "converged"))
  pt <- as.data.frame(lavaan::parTable(fit))[, c("lhs", "op", "rhs", "free",
                                                 "est")]
  pt$est <- signif(pt$est, 12)
  v <- signif(unclass(lavaan::vcov(fit)), 12)
  utils::write.csv(pt, file.path(out, paste0(stem, "_partable.csv")),
                   row.names = FALSE)
  utils::write.csv(v, file.path(out, paste0(stem, "_vcov.csv")))
  pt
}

# ordinal factor model: WLSMV, delta parameterization, factor variance 1
fit_cfa <- lavaan::cfa(model, data = science, ordered = TRUE, std.lv = TRUE,
                       estimator = "WLSMV", parameterization = "delta")
pt <- export(fit_cfa, "science_cfa")

# linear factor model on the scores from 1 to 4
fit_lin <- lavaan::cfa(model, data = science, std.lv = TRUE,
                       meanstructure = TRUE, estimator = "MLMV")
pl <- export(fit_lin, "science_linear")

# reference locations
ref <- do.call(rbind, lapply(items, function(j) {
  lambda <- pt$est[pt$op == "=~" & pt$rhs == j]
  tau <- pt$est[pt$op == "|" & pt$lhs == j]
  a <- lambda / sqrt(1 - lambda^2)
  b <- tau / lambda
  m <- length(b)
  expected <- function(theta) sum(stats::pnorm(a * (theta - b))) - m / 2
  nu <- pl$est[pl$op == "~1" & pl$lhs == j]
  lambda_lin <- pl$est[pl$op == "=~" & pl$rhs == j]
  data.frame(
    item = j, lambda = lambda, a = a, b1 = b[1], b2 = b[2], b3 = b[3],
    theta_l = (b[1] + b[m]) / 2,
    LImean = mean(b),
    LImedian = stats::median(b),
    LItrimmed = mean(sort(b)[-c(1, m)]),
    LIIRF = stats::uniroot(expected, c(-10, 10), tol = 1e-12)$root,
    bF = ((1 + 4) / 2 - nu) / lambda_lin
  )
}))
ref <- ref[order(ref$theta_l), ]
ref[-1] <- lapply(ref[-1], round, 6)
utils::write.csv(ref, file.path(out, "science_locations.csv"),
                 row.names = FALSE)

cat("lavaan", as.character(utils::packageVersion("lavaan")),
    "| n =", lavaan::lavInspect(fit_cfa, "nobs"), "\n")
print(ref, row.names = FALSE)
