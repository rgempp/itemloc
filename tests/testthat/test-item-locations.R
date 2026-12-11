one_item <- function(a, b, ..., model = "grm") {
  pars <- data.frame(item = "i1", a = a, t(b))
  names(pars)[-(1:2)] <- paste0("b", seq_along(b))
  itempars(model, pars, ...)
}

test_that("each index follows its definition", {
  b <- c(-2.1, -0.4, 0.3, 0.9, 2.6)
  loc <- coef(item_locations(one_item(1.3, b)))
  expect_equal(loc[1, "raykov_pusic"], (b[1] + b[5]) / 2)
  expect_equal(loc[1, "li_mean"], mean(b))
  expect_equal(loc[1, "li_median"], 0.3)
  expect_equal(loc[1, "li_trimmed"], mean(b[2:4]))
  # li_irf solves E(X | theta) = m / 2
  expected_score <- sum(plogis(1.3 * (loc[1, "li_irf"] - b)))
  expect_equal(expected_score, 5 / 2, tolerance = 1e-9)
})

test_that("li_irf uses the link and the scaling constant of the object", {
  b <- c(-1.8, -0.2, 0.1, 2.9)
  th <- coef(item_locations(one_item(0.9, b, link = "probit"), "li_irf"))[1, 1]
  expect_equal(sum(pnorm(0.9 * (th - b))), 2, tolerance = 1e-9)
  th <- coef(item_locations(one_item(0.9, b, D = 1.702), "li_irf"))[1, 1]
  expect_equal(sum(plogis(1.702 * 0.9 * (th - b))), 2, tolerance = 1e-9)
})

test_that("all indices coincide when the thresholds are symmetric", {
  b <- 0.7 + c(-2, -0.5, 0.5, 2)
  for (link in c("logit", "probit")) {
    loc <- coef(item_locations(one_item(1.1, b, link = link)))
    expect_equal(unname(loc[1, ]), rep(0.7, 5), tolerance = 1e-8)
  }
})

test_that("items with one or two thresholds are handled", {
  # dichotomous: every index is the difficulty
  loc <- coef(item_locations(one_item(1.5, 0.4)))
  expect_equal(unname(loc[1, ]), rep(0.4, 5), tolerance = 1e-8)
  # three categories: the indices of Ali et al. (2015) coincide
  loc <- coef(item_locations(one_item(1.5, c(-1, 0.6))))
  expect_equal(unname(loc[1, ]), rep(-0.2, 5), tolerance = 1e-8)
})

test_that("the indices reproduce Table 2 of Ali et al. (2015)", {
  # GPCM parameters and location indices of Table 2 (p. 10). The table prints
  # three decimals; the LI_IRF of items 1 to 5 is rounded to two. It agrees
  # with Equation 16 for a GPCM without scaling constant (D = 1). Rows whose
  # printed LI_mean is not the mean of the printed step parameters (items 5,
  # 7 and 8) are left out of the comparison of means, and item 6 is left out
  # for the median, which is printed as -2.022 while the median of its
  # printed step parameters is 2.022.
  ali <- list(
    list(a = 0.600, b = c(-0.490, 0.810, 1.770), mean = 0.700,
         trimmed = 0.810, median = 0.810, irf = 0.720),
    list(a = 0.680, b = c(-0.300, 0.900, 1.830), mean = 0.810,
         trimmed = 0.900, median = 0.900, irf = 0.830),
    list(a = 0.620, b = c(-0.390, -0.590, 0.230), mean = -0.250,
         trimmed = -0.390, median = -0.390, irf = -0.290),
    list(a = 1.170, b = c(0.360, 1.210, 1.640), mean = 1.070,
         trimmed = 1.210, median = 1.210, irf = 1.100),
    list(a = 0.640, b = c(-0.170, -0.200, 0.610), mean = NA,
         trimmed = -0.170, median = -0.170, irf = 0.050),
    list(a = 0.164, b = c(13.407, -7.203, -1.454, 2.022, 4.858),
         mean = 2.326, trimmed = 1.809, median = NA, irf = 1.468),
    list(a = 0.465, b = c(-4.274, -0.21, 0.611, -0.343, 0.478), mean = NA,
         trimmed = -0.025, median = -0.210, irf = -0.305),
    list(a = 0.296, b = c(-0.287, -1.432, 0.905, -2.970, -1.414), mean = NA,
         trimmed = -1.044, median = -1.414, irf = -1.029)
  )
  for (i in seq_along(ali)) {
    row <- ali[[i]]
    loc <- coef(item_locations(one_item(row$a, row$b, model = "gpcm")))
    if (!is.na(row$mean)) {
      expect_lt(abs(loc[1, "li_mean"] - row$mean), 0.005)
    }
    expect_lt(abs(loc[1, "li_trimmed"] - row$trimmed), 0.0006)
    if (!is.na(row$median)) {
      expect_lt(abs(loc[1, "li_median"] - row$median), 0.0006)
    }
    expect_lt(abs(loc[1, "li_irf"] - row$irf), if (i <= 5) 0.006 else 0.0006)
    # in adjacent-category models the extreme categories intersect at the
    # mean of the step parameters (Ali et al., 2015, Table 1)
    expect_equal(loc[1, "raykov_pusic"], mean(row$b))
  }
})

test_that("the intersection of the extreme categories is where their curves cross", {
  b <- c(-1.4, -0.2, 0.3, 1.9)
  for (model in c("grm", "gpcm")) {
    ip <- one_item(1.3, b, model = model)
    th <- coef(item_locations(ip, "raykov_pusic"))[1, 1]
    p <- .item_probs(ip, th)[[1]]
    expect_equal(unname(p[1, 1]), unname(p[1, 5]), tolerance = 1e-8,
                 info = model)
  }
})

test_that("in the rating scale model it is Equation 4 of Raykov and Pusic (2025)", {
  # P(X = k) proportional to exp(k a theta + k b + d_k), d_0 = 0, with
  # location -(K b + d_K) / (K a)
  a <- 1.248
  d <- c(1.1, 0.9, -0.4, -2.3)
  K <- length(d)
  for (b in c(-0.6, 0.2, 1.5)) {
    pars <- data.frame(a = a, t(stats::setNames(seq_len(K) * b + d,
                                                paste0("d", seq_len(K)))))
    ip <- itempars("gpcm", pars, form = "slope_intercept")
    loc <- coef(item_locations(ip, "raykov_pusic"))[1, 1]
    expect_equal(unname(loc), -(K * b + d[K]) / (K * a))
    p <- .item_probs(ip, loc)[[1]]
    expect_equal(unname(p[1, 1]), unname(p[1, K + 1]), tolerance = 1e-10)
  }
})

test_that("raykov_pusic is offered for cumulative and adjacent models only", {
  b <- c(-1.4, -0.2, 0.3, 1.9)
  sq <- one_item(1.3, b, model = "sequential")
  expect_equal(colnames(coef(item_locations(sq))),
               c("li_mean", "li_median", "li_trimmed", "li_irf"))
  expect_error(item_locations(sq, "raykov_pusic"), "Unknown or unavailable")
  for (model in c("grm", "gpcm")) {
    expect_true("raykov_pusic" %in%
                  colnames(coef(item_locations(one_item(1.3, b, model = model)))))
  }
})

test_that("li_irf solves the expected-score equation in every family", {
  b <- c(-1.4, -0.2, 0.3, 1.9)
  for (model in c("grm", "gpcm", "sequential")) {
    ip <- one_item(0.8, b, model = model)
    th <- coef(item_locations(ip, "li_irf"))[1, 1]
    p <- .item_probs(ip, th)[[1]]
    expect_equal(sum(p[1, ] * 0:4), 2, tolerance = 1e-8, info = model)
  }
})

test_that("a dichotomous item is located at its difficulty, with or without guessing", {
  for (model in c("2pl", "3pl")) {
    pars <- data.frame(item = "mc", a = 1.4, b = 0.35, c = 0.2)
    loc <- coef(item_locations(itempars(model, pars)))
    expect_equal(unname(loc[1, ]), rep(0.35, 5), tolerance = 1e-8)
  }
})

test_that("item_locations() returns a tidy itemloc object", {
  pars <- data.frame(item = c("u", "v"), a = c(1, 2),
                     b1 = c(-1, 0), b2 = c(0, 0.5), b3 = c(2, 3))
  loc <- item_locations(itempars("grm", pars), c("li_mean", "raykov_pusic"))
  expect_s3_class(loc, "itemloc")
  long <- as.data.frame(loc)
  expect_named(long, c("item", "index", "estimate", "se", "lower", "upper"))
  expect_equal(nrow(long), 4L)
  expect_true(all(is.na(long$se)))
  wide <- as.data.frame(loc, format = "wide")
  expect_named(wide, c("item", "li_mean", "raykov_pusic"))
  expect_equal(wide$li_mean, c(1 / 3, 3.5 / 3))
  expect_equal(wide$raykov_pusic, c(0.5, 1.5))
  expect_equal(dim(coef(loc)), c(2L, 2L))
})

test_that("item_locations() validates its arguments", {
  ip <- one_item(1, c(-1, 0, 1))
  expect_error(item_locations(list()), "itempars object")
  expect_error(item_locations(ip, "ferrando"), "Unknown or unavailable")
  expect_error(item_locations(ip, se = "bootstrap"), "`se` must be")
  expect_error(item_locations(ip, level = 1.2), "between 0 and 1")
  expect_error(item_locations(ip, theta_metric = "raw"))
})

test_that("a negative discrimination does not break the numerical index", {
  b <- c(1.9, 0.2, -0.3, -2.2)
  loc <- coef(item_locations(one_item(-1.1, b)))
  expect_equal(sum(plogis(-1.1 * (loc[1, "li_irf"] - b))), 2,
               tolerance = 1e-9)
  expect_equal(loc[1, "raykov_pusic"], (1.9 - 2.2) / 2)
})
