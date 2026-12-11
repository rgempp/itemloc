lin_table <- function() {
  data.frame(item = c("x1", "x2", "x3"), lambda = c(0.9, 1.2, 0.5),
             nu = c(5.6, 4.1, 3.0), min = c(1, 1, 0), max = c(7, 7, 10))
}

test_that("itempars(\"linear\") gives the difficulty index of Ferrando (2009)", {
  ip <- itempars("linear", lin_table())
  expect_s3_class(ip, "itempars")
  expect_equal(ip$family, "linear")
  expect_true(all(is.na(ip$items$ncat)))
  cf <- coef(ip)
  expect_equal(colnames(cf), c("a", "b"))
  # midpoint of the response format minus the intercept, over the loading
  expect_equal(unname(cf[, "b"]),
               (c(4, 4, 5) - c(5.6, 4.1, 3.0)) / c(0.9, 1.2, 0.5))
  # slope of the expected score rescaled to 0-1
  expect_equal(unname(cf[, "a"]), c(0.9, 1.2, 0.5) / c(6, 6, 10))

  loc <- item_locations(ip)
  expect_equal(colnames(coef(loc)), "ferrando")
  expect_equal(unname(coef(loc)[, 1]), unname(cf[, "b"]))
  expect_equal(coef(item_locations(ip, index = "ferrando")), coef(loc))
  expect_error(item_locations(ip, index = "li_mean"),
               "Available for this model: ferrando")
  expect_output(print(ip), "linear in the latent variable")
  expect_output(print(loc), "whole-item locations of 3 items")
})

test_that("with 0-1 scores and a standardized factor it is (1/2 - nu) / lambda", {
  # Ferrando (2009), Equation 3
  nu <- c(0.62, 0.35)
  lambda <- c(0.15, 0.21)
  ip <- itempars("linear", data.frame(lambda = lambda, nu = nu, min = 0,
                                      max = 1))
  expect_equal(unname(coef(item_locations(ip))[, 1]), (0.5 - nu) / lambda)
  # Equation 4: E(X | theta) = 1/2 + lambda (theta - b)
  expect_equal(unname(coef(ip)[, "a"]), lambda)
})

test_that("the linear location does not depend on the scale of the response", {
  # rescaling the scores to 0-1 changes nu and lambda, not the location
  tab <- lin_table()
  resc <- data.frame(item = tab$item,
                     lambda = tab$lambda / (tab$max - tab$min),
                     nu = (tab$nu - tab$min) / (tab$max - tab$min),
                     min = 0, max = 1)
  expect_equal(coef(itempars("linear", resc)), coef(itempars("linear", tab)))
})

test_that("the linear location is reported for the standardized factor", {
  # eta with mean kappa and variance psi: theta = (eta - kappa) / sqrt(psi)
  tab <- lin_table()
  kappa <- 0.4
  psi <- 2.25
  ip <- itempars("linear", tab, lv_mean = kappa, lv_var = psi)
  mid <- (tab$min + tab$max) / 2
  expect_equal(unname(coef(ip)[, "b"]),
               (mid - tab$nu - tab$lambda * kappa) / (tab$lambda * sqrt(psi)))
})

test_that("itempars(\"linear\") validates the table", {
  tab <- lin_table()
  expect_error(itempars("linear", tab[, c("item", "lambda", "nu")]),
               "lower limit of the response format")
  bad <- tab
  bad$max[2] <- 1
  expect_error(itempars("linear", bad), "lower limit below the upper one")
  bad <- tab
  bad$lambda[1] <- 0
  expect_error(itempars("linear", bad), "non-zero loading")
  expect_error(itempars("linear", tab, prob = function(theta, pars) 1),
               "only used by model")
})

test_that("the science linear fixture reproduces the reference locations", {
  pt <- utils::read.csv(test_path("fixtures", "science_linear_partable.csv"),
                        stringsAsFactors = FALSE)
  pt$rhs[is.na(pt$rhs)] <- ""
  v <- as.matrix(utils::read.csv(
    test_path("fixtures", "science_linear_vcov.csv"), row.names = 1
  ))
  ip <- .itempars_from_partable(pt, parameterization = "delta",
                                ordered = character(0), latent = "attitude",
                                vcov = v, limits = c(1, 4))
  expect_equal(ip$model, "linear")
  expect_equal(dim(ip$vcov), rep(length(ip$par), 2))
  fx <- utils::read.csv(test_path("fixtures", "science_locations.csv"))
  est <- coef(item_locations(ip))[, "ferrando"]
  # the reference has six decimals
  expect_true(all(abs(est[fx$item] - fx$bF) < 1e-5))
})

skip_if_not_installed("lavaan")

# Scores on a 1-7 format from a linear factor model, rounded to one decimal
# and kept inside the format.
simulate_linear <- function(n = 1500, seed = 20261211) {
  set.seed(seed)
  lambda <- c(0.9, 0.7, 1.1, 0.6)
  nu <- c(4.6, 3.8, 4.1, 5.0)
  eta <- stats::rnorm(n)
  d <- lapply(seq_along(lambda), function(j) {
    y <- nu[j] + lambda[j] * eta + stats::rnorm(n, sd = 0.8)
    pmin(pmax(round(y, 1), 1), 7)
  })
  names(d) <- paste0("x", seq_along(lambda))
  as.data.frame(d)
}
lin_model <- "f =~ x1 + x2 + x3 + x4"

test_that("a linear CFA from lavaan is read as the linear factor model", {
  d <- simulate_linear()
  fit <- lavaan::cfa(lin_model, data = d, std.lv = TRUE, meanstructure = TRUE)
  ip <- as_itempars(fit, limits = c(1, 7))
  expect_equal(ip$model, "linear")
  expect_equal(ip$source, "lavaan")
  expect_equal(ip$items$factor, rep("f", 4))
  pe <- lavaan::parameterEstimates(fit)
  lam <- pe$est[pe$op == "=~"]
  nu <- pe$est[pe$op == "~1" & pe$lhs %in% names(d)]
  expect_equal(unname(coef(item_locations(ip))[, "ferrando"]),
               (4 - nu) / lam, tolerance = 1e-10)
  expect_equal(dim(ip$vcov), rep(length(ip$par), 2))
  expect_equal(coef(as_itempars(fit, family = "linear", limits = c(1, 7))),
               coef(ip))

  # Ferrando's own route: scores rescaled to 0-1 before fitting
  d01 <- as.data.frame(lapply(d, function(v) (v - 1) / 6))
  fit01 <- lavaan::cfa(lin_model, data = d01, std.lv = TRUE,
                       meanstructure = TRUE)
  pe01 <- lavaan::parameterEstimates(fit01)
  b_ferrando <- (0.5 - pe01$est[pe01$op == "~1" & pe01$lhs %in% names(d)]) /
    pe01$est[pe01$op == "=~"]
  expect_equal(unname(coef(item_locations(ip))[, "ferrando"]), b_ferrando,
               tolerance = 1e-4)
  expect_equal(coef(item_locations(as_itempars(fit01, limits = c(0, 1)))),
               coef(item_locations(ip)), tolerance = 1e-4)
})

test_that("the linear location is invariant to the identification", {
  d <- simulate_linear()
  fits <- list(
    variance = lavaan::cfa(lin_model, data = d, std.lv = TRUE,
                           meanstructure = TRUE),
    marker = lavaan::cfa(lin_model, data = d, meanstructure = TRUE),
    effects = lavaan::cfa(lin_model, data = d, effect.coding = TRUE,
                          meanstructure = TRUE),
    # marker loading and marker intercept, latent mean free
    marker_mean = lavaan::cfa(
      paste(lin_model, "x1 ~ 0 * 1", "f ~ NA * 1", sep = "\n"),
      data = d, meanstructure = TRUE
    )
  )
  # the identifications differ in the parameters
  psi <- vapply(fits, function(f) {
    pe <- lavaan::parameterEstimates(f)
    pe$est[pe$op == "~~" & pe$lhs == "f"]
  }, numeric(1))
  expect_gt(max(psi) - min(psi), 0.1)
  kappa <- lavaan::parameterEstimates(fits$marker_mean)
  expect_gt(abs(kappa$est[kappa$op == "~1" & kappa$lhs == "f"]), 1)

  ref <- coef(item_locations(as_itempars(fits$variance, limits = c(1, 7))))
  for (f in fits[-1]) {
    expect_equal(coef(item_locations(as_itempars(f, limits = c(1, 7)))), ref,
                 tolerance = 1e-4)
  }
})

test_that("limits are required and may differ between items", {
  d <- simulate_linear()
  fit <- lavaan::cfa(lin_model, data = d, std.lv = TRUE, meanstructure = TRUE)
  expect_error(as_itempars(fit), "needs the limits of the response format")
  expect_error(as_itempars(fit, limits = 7), "lowest and the highest")
  expect_error(as_itempars(fit, limits = c(7, 1)), "lower limit below")
  expect_error(as_itempars(fit, limits = "a"), "must be numeric")
  expect_error(as_itempars(fit, limits = matrix(1:6, ncol = 2)),
               "one row per item")

  lim <- cbind(min = c(1, 1, 0, 1), max = c(7, 7, 10, 7))
  rownames(lim) <- paste0("x", c(1, 2, 3, 4))
  by_item <- coef(item_locations(as_itempars(fit, limits = lim)))
  same <- coef(item_locations(as_itempars(fit, limits = c(1, 7))))
  expect_equal(by_item[c(1, 2, 4), ], same[c(1, 2, 4), ])
  expect_false(isTRUE(all.equal(by_item[3, ], same[3, ])))
  # rows are matched by item name
  shuffled <- coef(item_locations(as_itempars(fit, limits = lim[4:1, ])))
  expect_equal(shuffled, by_item)
  bad <- lim
  rownames(bad)[1] <- "zz"
  expect_error(as_itempars(fit, limits = bad), "must be the item names")

  no_means <- lavaan::cfa(lin_model, data = d, std.lv = TRUE)
  expect_error(as_itempars(no_means, limits = c(1, 7)), "no item intercepts")
})
