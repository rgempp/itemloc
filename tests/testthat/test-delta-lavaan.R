# Standard errors from fitted lavaan models: invariance to the identification
# and to the parameterization, and agreement with lavaan's own delta method.

skip_if_not_installed("lavaan")

simulate_ordinal <- function(n = 1500, seed = 20261213) {
  set.seed(seed)
  lambda <- c(0.8, 0.7, 0.6, 0.75)
  cuts <- list(c(-1.2, -0.3, 0.6), c(-0.8, 0.1, 1.0), c(-1.5, -0.6, 0.2),
               c(-0.4, 0.4, 1.3))
  eta <- stats::rnorm(n)
  d <- lapply(seq_along(lambda), function(j) {
    y <- lambda[j] * eta + stats::rnorm(n, sd = sqrt(1 - lambda[j]^2))
    as.integer(cut(y, c(-Inf, cuts[[j]], Inf)))
  })
  names(d) <- paste0("y", seq_along(lambda))
  as.data.frame(d)
}
ord_model <- "f =~ y1 + y2 + y3 + y4"
all_locations <- function(ip) {
  rbind(
    as.data.frame(item_locations(ip))[, c("estimate", "se")],
    as.data.frame(rp_locations(ip))[, c("estimate", "se")],
    as.data.frame(category_locations(ip))[, c("estimate", "se")]
  )
}

test_that("standard errors of an ordinal CFA do not depend on the identification", {
  d <- simulate_ordinal()
  fit <- function(...) {
    lavaan::cfa(ord_model, data = d, ordered = TRUE, ...)
  }
  # effects coding: the loadings average 1 and the factor variance is free
  effects <- paste(
    "f =~ NA * y1 + l1 * y1 + l2 * y2 + l3 * y3 + l4 * y4",
    "f ~~ f",
    "l1 == 4 - l2 - l3 - l4",
    sep = "\n"
  )
  fit_effects <- function(...) {
    lavaan::cfa(effects, data = d, ordered = TRUE, ...)
  }
  fits <- list(
    variance_delta = fit(std.lv = TRUE),
    variance_theta = fit(std.lv = TRUE, parameterization = "theta"),
    marker_delta = fit(),
    marker_theta = fit(parameterization = "theta"),
    effects_delta = fit_effects(),
    effects_theta = fit_effects(parameterization = "theta")
  )
  ref <- all_locations(as_itempars(fits$variance_delta))
  expect_true(all(is.finite(ref$se)) && all(ref$se > 0))
  for (nm in names(fits)[-1]) {
    loc <- all_locations(as_itempars(fits[[nm]]))
    expect_equal(loc$estimate, ref$estimate, tolerance = 1e-3, info = nm)
    expect_equal(loc$se, ref$se, tolerance = 5e-3, info = nm)
  }
  # the standard errors of the original parameters do change: the loading of
  # the first item is fixed under the marker identification
  se_loading <- function(f) {
    pe <- lavaan::parameterEstimates(f)
    pe$se[pe$op == "=~"][1]
  }
  expect_gt(se_loading(fits$variance_delta), 0)
  expect_equal(se_loading(fits$marker_delta), 0)
  # with effects coding the covariance matrix is singular
  v <- as_itempars(fits$effects_delta)$vcov
  free <- diag(v) > 0
  expect_lt(qr(v[free, free])$rank, sum(free))
})

test_that("threshold standard errors agree with lavaan's own delta method", {
  d <- simulate_ordinal()
  model <- paste(
    "f =~ l1 * y1 + l2 * y2 + y3 + y4",
    "y1 | t11 * t1 + t12 * t2 + t13 * t3",
    "y2 | t21 * t1 + t22 * t2 + t23 * t3",
    "b11 := t11 / l1", "b13 := t13 / l1", "b22 := t22 / l2",
    "mid := (t11 + t13) / (2 * l1)",
    sep = "\n"
  )
  fit <- lavaan::cfa(model, data = d, ordered = TRUE, std.lv = TRUE)
  pe <- lavaan::parameterEstimates(fit)
  def <- pe[pe$op == ":=", ]
  ip <- as_itempars(fit)
  cl <- as.data.frame(category_locations(ip, type = "parameter"))
  pick <- function(item, k) cl[cl$item == item & cl$category == k, ]
  expect_equal(pick("y1", 1)$estimate, def$est[def$lhs == "b11"],
               tolerance = 1e-8)
  expect_equal(pick("y1", 1)$se, def$se[def$lhs == "b11"], tolerance = 1e-6)
  expect_equal(pick("y1", 3)$se, def$se[def$lhs == "b13"], tolerance = 1e-6)
  expect_equal(pick("y2", 2)$se, def$se[def$lhs == "b22"], tolerance = 1e-6)
  rk <- as.data.frame(item_locations(ip, "raykov_pusic"))
  expect_equal(rk$estimate[1], def$est[def$lhs == "mid"], tolerance = 1e-8)
  expect_equal(rk$se[1], def$se[def$lhs == "mid"], tolerance = 1e-6)
})

test_that("standard errors of a linear CFA do not depend on the identification", {
  set.seed(20261214)
  n <- 1200
  eta <- stats::rnorm(n)
  lambda <- c(0.9, 0.7, 1.1, 0.6)
  nu <- c(4.6, 3.8, 4.1, 5.0)
  d <- as.data.frame(lapply(seq_along(lambda), function(j) {
    nu[j] + lambda[j] * eta + stats::rnorm(n, sd = 0.8)
  }))
  names(d) <- paste0("x", 1:4)
  model <- "f =~ x1 + x2 + x3 + x4"
  fits <- list(
    variance = lavaan::cfa(model, data = d, std.lv = TRUE,
                           meanstructure = TRUE),
    marker = lavaan::cfa(model, data = d, meanstructure = TRUE),
    effects = lavaan::cfa(model, data = d, effect.coding = TRUE,
                          meanstructure = TRUE),
    marker_mean = lavaan::cfa(paste(model, "x1 ~ 0 * 1", "f ~ NA * 1",
                                    sep = "\n"),
                              data = d, meanstructure = TRUE)
  )
  loc <- lapply(fits, function(f) {
    as.data.frame(item_locations(as_itempars(f, limits = c(1, 7))))
  })
  expect_true(all(loc$variance$se > 0))
  for (nm in names(fits)[-1]) {
    expect_equal(loc[[nm]]$estimate, loc$variance$estimate, tolerance = 1e-4,
                 info = nm)
    expect_equal(loc[[nm]]$se, loc$variance$se, tolerance = 1e-3, info = nm)
  }
  # with a fixed variance the location is (c - nu) / lambda: lavaan's delta
  # method on the same function
  def <- lavaan::cfa(paste("f =~ l1 * x1 + x2 + x3 + x4", "x1 ~ n1 * 1",
                           "b1 := (4 - n1) / l1", sep = "\n"),
                     data = d, std.lv = TRUE, meanstructure = TRUE)
  pe <- lavaan::parameterEstimates(def)
  expect_equal(loc$variance$se[1], pe$se[pe$op == ":="], tolerance = 1e-6)

  # the CRM reading of a linear model has the same invariance
  crm <- lapply(fits[c("variance", "marker", "effects")], function(f) {
    as.data.frame(item_locations(as_itempars(f, family = "crm")))
  })
  expect_equal(crm$marker$se, crm$variance$se, tolerance = 1e-3)
  expect_equal(crm$effects$se, crm$variance$se, tolerance = 1e-3)
})

test_that("a fit without standard errors gives a message and no standard errors", {
  d <- simulate_ordinal(n = 400)
  fit <- lavaan::cfa(ord_model, data = d, ordered = TRUE, std.lv = TRUE,
                     se = "none")
  ip <- as_itempars(fit)
  expect_null(ip$vcov)
  expect_message(loc <- item_locations(ip), "not available")
  expect_true(all(is.na(as.data.frame(loc)$se)))
})
