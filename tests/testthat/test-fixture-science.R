# Reference results for the `science` data: a factor model for the four items
# as ordinal indicators (WLSMV, delta parameterization, latent variance fixed
# at 1). data-raw/fixtures.R writes the parameter table, the covariance
# matrix and the reference locations, which it computes from the loadings and
# the thresholds without calling the package. The reference has six decimals.

read_science <- function() {
  utils::read.csv(testthat::test_path("fixtures", "science_locations.csv"))
}

test_that("the science fixture has the expected layout", {
  fx <- read_science()
  expect_named(
    fx,
    c("item", "lambda", "a", "b1", "b2", "b3", "theta_l", "LImean",
      "LImedian", "LItrimmed", "LIIRF", "bF")
  )
  expect_equal(nrow(fx), 4L)
  expect_setequal(fx$item, names(science))
})

test_that("the science fixture is internally consistent", {
  fx <- read_science()

  # theta_l is the midpoint of the first and last thresholds
  expect_true(all(abs(fx$theta_l - (fx$b1 + fx$b3) / 2) < 2e-6))

  # delta parameterization with unit latent variance
  expect_true(all(abs(fx$a - fx$lambda / sqrt(1 - fx$lambda^2)) < 1e-5))

  # every threshold-based whole-item index lies between the extreme thresholds
  for (index in c("theta_l", "LImean", "LImedian", "LItrimmed", "LIIRF")) {
    expect_true(all(fx[[index]] > fx$b1 & fx[[index]] < fx$b3))
  }
})

read_science_cfa <- function() {
  pt <- utils::read.csv(
    testthat::test_path("fixtures", "science_cfa_partable.csv"),
    stringsAsFactors = FALSE
  )
  pt$rhs[is.na(pt$rhs)] <- ""
  v <- as.matrix(utils::read.csv(
    testthat::test_path("fixtures", "science_cfa_vcov.csv"),
    row.names = 1, check.names = FALSE
  ))
  .itempars_from_partable(
    pt = pt, parameterization = "delta", ordered = names(science),
    latent = "attitude", vcov = v
  )
}

test_that("item_locations() reproduces the reference whole-item locations", {
  fx <- read_science()
  ip <- read_science_cfa()
  expect_equal(ip$items$ncat, rep(4L, 4))

  cf <- coef(ip)[fx$item, ]
  expect_true(all(abs(cf[, "a"] - fx$a) < 1e-5))
  for (k in 1:3) {
    expect_true(all(abs(cf[, paste0("b", k)] - fx[[paste0("b", k)]]) < 1e-5))
  }

  loc <- coef(item_locations(ip))[fx$item, ]
  reference <- c(raykov_pusic = "theta_l", li_mean = "LImean",
                 li_median = "LImedian", li_trimmed = "LItrimmed",
                 li_irf = "LIIRF")
  for (index in names(reference)) {
    expect_true(
      all(abs(loc[, index] - fx[[reference[[index]]]]) < 1e-5),
      info = index
    )
  }
})

test_that("the stored covariance matrix matches the parameter table", {
  ip <- read_science_cfa()
  expect_equal(dim(ip$vcov), rep(length(ip$par), 2))
  expect_equal(sum(diag(ip$vcov) > 0), 16L)
  expect_true(isSymmetric(ip$vcov, tol = 1e-10))
})

test_that("the fixtures are those of the model fitted to the data", {
  skip_if_not_installed("lavaan")
  fit <- lavaan::cfa("attitude =~ Comfort + Work + Future + Benefit",
                     data = science, ordered = TRUE, std.lv = TRUE)
  # versions of 'lavaan' may differ in the last digits of the estimates
  expect_equal(coef(as_itempars(fit)), coef(read_science_cfa()),
               tolerance = 1e-4)
})
