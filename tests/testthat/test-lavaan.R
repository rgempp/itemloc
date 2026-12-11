skip_if_not_installed("lavaan")

# Ordinal data from a one-factor model with known parameters.
simulate_ordinal <- function(n = 2000, seed = 20261209) {
  set.seed(seed)
  lambda <- c(0.80, 0.70, 0.60, 0.75, 0.50)
  tau <- list(
    c(-1.2, -0.3, 0.6, 1.4),
    c(-0.9, 0.0, 0.8, 1.6),
    c(-1.5, -0.6, 0.2, 1.0),
    c(-0.4, 0.3, 1.1, 1.9),
    c(-1.0, -0.1, 0.9, 1.5)
  )
  eta <- stats::rnorm(n)
  d <- lapply(seq_along(lambda), function(j) {
    ystar <- lambda[j] * eta + stats::rnorm(n, sd = sqrt(1 - lambda[j]^2))
    as.integer(cut(ystar, c(-Inf, tau[[j]], Inf)))
  })
  names(d) <- paste0("y", seq_along(lambda))
  as.data.frame(d)
}

model <- "f =~ y1 + y2 + y3 + y4 + y5"
fit_ordinal <- function(data, model, ...) {
  lavaan::cfa(model, data = data, ordered = TRUE, estimator = "WLSMV", ...)
}

test_that("an ordinal CFA with unit variance and delta gives a = l/sqrt(1-l^2), b = tau/l", {
  d <- simulate_ordinal()
  fit <- fit_ordinal(d, model, std.lv = TRUE, parameterization = "delta")
  ip <- as_itempars(fit)
  expect_s3_class(ip, "itempars")
  expect_equal(ip$model, "cfa_delta")
  expect_equal(ip$link, "probit")
  expect_equal(ip$items$ncat, rep(5L, 5))
  expect_equal(ip$items$factor, rep("f", 5))

  pe <- lavaan::parameterEstimates(fit)
  lam <- pe$est[pe$op == "=~"]
  cf <- coef(ip)
  expect_equal(unname(cf[, "a"]), lam / sqrt(1 - lam^2), tolerance = 1e-8)
  for (j in 1:5) {
    tau <- pe$est[pe$op == "|" & pe$lhs == paste0("y", j)]
    expect_equal(unname(cf[j, paste0("b", 1:4)]), tau / lam[j],
                 tolerance = 1e-8)
  }
  # the simulated values are recovered
  expect_equal(unname(cf[, "b1"]),
               c(-1.2, -0.9, -1.5, -0.4, -1.0) / c(0.8, 0.7, 0.6, 0.75, 0.5),
               tolerance = 0.15)
})

test_that("locations do not depend on the parameterization or the identification", {
  d <- simulate_ordinal()
  effects <- paste(
    "f =~ NA*y1 + l1*y1 + l2*y2 + l3*y3 + l4*y4 + l5*y5",
    "f ~~ f",
    "l1 == 5 - l2 - l3 - l4 - l5",
    sep = "\n"
  )
  fits <- list(
    unit_delta = fit_ordinal(d, model, std.lv = TRUE,
                             parameterization = "delta"),
    unit_theta = fit_ordinal(d, model, std.lv = TRUE,
                             parameterization = "theta"),
    marker_delta = fit_ordinal(d, model, parameterization = "delta"),
    marker_theta = fit_ordinal(d, model, parameterization = "theta"),
    effects_delta = fit_ordinal(d, effects, parameterization = "delta"),
    effects_theta = fit_ordinal(d, effects, parameterization = "theta")
  )
  ref <- coef(as_itempars(fits$unit_delta))
  ref_loc <- coef(item_locations(as_itempars(fits$unit_delta)))
  for (nm in names(fits)[-1]) {
    ip <- as_itempars(fits[[nm]])
    expect_equal(coef(ip), ref, tolerance = 1e-3, info = nm)
    expect_equal(coef(item_locations(ip)), ref_loc, tolerance = 1e-3,
                 info = nm)
  }
})

test_that("the canonical parameters reproduce the observed category proportions", {
  # Independent of any conversion formula: with theta standard normal,
  # P(X >= k) = integral of Phi(a (theta - b_k)) = Phi(-a b_k / sqrt(1 + a^2)),
  # and an ordinal CFA reproduces the univariate proportions exactly.
  d <- simulate_ordinal()
  observed <- sapply(d, function(y) {
    vapply(2:5, function(k) mean(y >= k), numeric(1))
  })
  for (param in c("delta", "theta")) {
    for (std in c(TRUE, FALSE)) {
      cf <- coef(as_itempars(
        fit_ordinal(d, model, std.lv = std, parameterization = param)
      ))
      implied <- sapply(1:5, function(j) {
        stats::pnorm(-cf[j, "a"] * cf[j, paste0("b", 1:4)] /
                       sqrt(1 + cf[j, "a"]^2))
      })
      expect_equal(unname(implied), unname(observed), tolerance = 1e-4,
                   info = paste(param, std))
    }
  }
})

test_that("the built-in effects coding of lavaan gives the same locations", {
  d <- simulate_ordinal()
  fit <- tryCatch(
    fit_ordinal(d, model, effect.coding = "loadings",
                parameterization = "delta"),
    error = function(e) NULL
  )
  skip_if(is.null(fit), "effect.coding is not available for ordinal data")
  ref <- coef(as_itempars(fit_ordinal(d, model, std.lv = TRUE)))
  expect_equal(coef(as_itempars(fit)), ref, tolerance = 1e-3)
})

test_that("the covariance matrix of the native parameters is stored", {
  d <- simulate_ordinal()
  fit <- fit_ordinal(d, model, std.lv = TRUE)
  ip <- as_itempars(fit)
  expect_equal(dim(ip$vcov), rep(length(ip$par), 2))
  # free parameters keep their sampling variances; fixed ones have none
  v <- unclass(lavaan::vcov(fit))
  expect_equal(ip$vcov["f=~y1", "f=~y1"], v[1, 1])
  expect_equal(ip$vcov["y3|t2", "f=~y2"], v["y3|t2", "f=~y2"])
  expect_equal(ip$vcov["f~~f", "f~~f"], 0)
  expect_equal(sum(diag(ip$vcov) > 0), nrow(v))
})

test_that("several factors with simple structure are located on their own factor", {
  d <- simulate_ordinal()
  two <- "f1 =~ y1 + y2 + y3\nf2 =~ y4 + y5"
  # The data follow a one-factor model, so lavaan warns that the estimated
  # factor correlation is out of range; only the layout is tested here.
  fit <- suppressWarnings(fit_ordinal(d, two, std.lv = TRUE))
  ip <- as_itempars(fit)
  expect_equal(ip$items$factor, c("f1", "f1", "f1", "f2", "f2"))
  expect_equal(dim(coef(item_locations(ip))), c(5L, 5L))
})

test_that("unsupported lavaan models are rejected with a clear message", {
  d <- simulate_ordinal()
  fit_ord <- fit_ordinal(d, model, std.lv = TRUE)
  expect_error(as_itempars(fit_ord, family = "crm"),
               "needs continuous indicators")
  expect_error(as_itempars(fit_ord, family = "grm"), "`family` must be")
  expect_error(as_itempars(fit_ord, limits = c(1, 5)),
               "only used by the linear factor model")
  d$g <- rep(c("a", "b"), length.out = nrow(d))
  fit_mg <- lavaan::cfa(model, data = d, ordered = paste0("y", 1:5),
                        group = "g", std.lv = TRUE)
  expect_error(as_itempars(fit_mg), "Multiple-group")

  cross <- "f1 =~ y1 + y2 + y3\nf2 =~ y3 + y4 + y5"
  fit_cross <- suppressWarnings(fit_ordinal(d, cross, std.lv = TRUE))
  expect_error(as_itempars(fit_cross), "cross-loadings")

  fit_lin <- lavaan::cfa("f =~ x1 + x2 + x3",
                         data = lavaan::HolzingerSwineford1939)
  expect_error(as_itempars(fit_lin, limits = c(0, 10)),
               "no item intercepts")

  expect_error(as_itempars(1:3), "No `as_itempars\\(\\)` method")
})
