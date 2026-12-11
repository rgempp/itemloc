grm_pars <- function() {
  data.frame(item = c("g1", "g2"), a = c(1.2, 0.8),
             b1 = c(-1.5, -0.5), b2 = c(0, 0.4), b3 = c(1.1, 2.3))
}
pcm_pars <- function() {
  data.frame(item = c("u", "v"), a = c(1, 1.4),
             b1 = c(-0.9, 0.6), b2 = c(0.4, 0.1), b3 = c(1.0, NA))
}

test_that("category_locations() returns one row per item, category and type", {
  ip <- itempars("grm", grm_pars())
  loc <- category_locations(ip)
  expect_s3_class(loc, "itemloc")
  expect_equal(loc$type, "category")
  df <- as.data.frame(loc)
  expect_named(df, c("item", "category", "type", "estimate", "se", "lower",
                     "upper"))
  expect_equal(nrow(df), 2 * 3 * 4)
  cf <- coef(loc)
  expect_equal(dim(cf), c(6L, 4L))
  expect_equal(colnames(cf), c("parameter", "mode", "median", "mean"))
  expect_equal(rownames(cf)[1:3], c("g1:1", "g1:2", "g1:3"))
  wide <- as.data.frame(loc, format = "wide")
  expect_named(wide, c("item", "category", "parameter", "mode", "median",
                       "mean"))
  expect_equal(wide$median, as.vector(t(cf))[seq(3, 24, by = 4)])
  expect_output(print(loc), "category locations of 2 items")

  one <- category_locations(ip, type = c("mean", "mode"))
  expect_equal(colnames(coef(one)), c("mean", "mode"))
  expect_equal(coef(one)[, "mean"], cf[, "mean"])
})

test_that("in a cumulative model parameter and median are the thresholds", {
  for (link in c("logit", "probit")) {
    ip <- itempars("grm", grm_pars(), link = link)
    cf <- coef(category_locations(ip))
    expect_equal(unname(cf[, "parameter"]), c(-1.5, 0, 1.1, -0.5, 0.4, 2.3))
    expect_equal(cf[, "median"], cf[, "parameter"])
    expect_equal(unname(cf[, "median"]),
                 unname(coef(rp_locations(ip, p = 1 / 2))[, 1]))
  }
})

test_that("in adjacent-category models the mode is the step parameter", {
  # P(X = k) / P(X = k - 1) = exp(D a (theta - b_k))
  for (D in c(1, 1.7)) {
    ip <- itempars("gpcm", pcm_pars(), D = D)
    cf <- suppressWarnings(coef(category_locations(ip)))
    expect_equal(unname(cf[, "mode"]), c(-0.9, 0.4, 1.0, 0.6, 0.1))
    expect_equal(cf[, "mode"], cf[, "parameter"])
  }
})

test_that("every location solves the equation that defines it", {
  cases <- list(
    itempars("grm", grm_pars()),
    itempars("grm", grm_pars(), link = "probit"),
    itempars("gpcm", pcm_pars()),
    itempars("gpcm", pcm_pars(), D = 1.7),
    itempars("sequential", data.frame(item = "s", a = 1.3, b1 = -0.5,
                                      b2 = 0.1, b3 = 0.9)),
    itempars("sequential", data.frame(item = "s", a = 0.9, b1 = -0.5,
                                      b2 = 0.1, b3 = 0.9), link = "probit")
  )
  for (ip in cases) {
    df <- as.data.frame(category_locations(ip))
    for (r in seq_len(nrow(df))) {
      if (identical(df$type[r], "parameter")) next
      k <- df$category[r]
      p <- .item_probs(ip, df$estimate[r])[[df$item[r]]][1, ]
      m <- length(p) - 1
      if (identical(df$type[r], "mode")) {
        expect_equal(unname(p[k + 1]), unname(p[k]), tolerance = 1e-8)
      } else if (identical(df$type[r], "median")) {
        expect_equal(sum(p[(k + 1):(m + 1)]), 0.5, tolerance = 1e-8)
      } else {
        expect_equal(sum((0:m) * p), k - 0.5, tolerance = 1e-8)
      }
    }
  }
})

test_that("median and mean locations are ordered even when steps are not", {
  ip <- itempars("pcm", data.frame(item = "v", b1 = 0.6, b2 = 0.1, b3 = -0.2))
  cf <- coef(category_locations(ip))
  expect_true(is.unsorted(cf[, "mode"]))
  expect_false(is.unsorted(cf[, "median"]))
  expect_false(is.unsorted(cf[, "mean"]))
})

test_that("a mode location that does not exist is NA, with a warning", {
  # Logistic graded response model: P(X = 1) / P(X = 0) increases to
  # exp(a (b_2 - b_1)) - 1, which is below 1 when category 1 is narrow.
  narrow <- itempars("grm", data.frame(item = "n", a = 1, b1 = -1, b2 = -0.9,
                                       b3 = 4))
  expect_lt(exp(1 * (-0.9 - -1)) - 1, 1)
  expect_warning(loc <- category_locations(narrow), "do not exist")
  cf <- coef(loc)
  expect_true(is.na(cf["n:1", "mode"]))
  expect_false(anyNA(cf[, c("parameter", "median", "mean")]))

  # Continuation-ratio model: P(X = k) / P(X = k - 1) stays below
  # exp(a (b_{k+1} - b_k)) for k < m, so there is no intersection when the
  # next step is easier.
  sq <- itempars("sequential", data.frame(item = "s", a = 1.3, b1 = -0.5,
                                          b2 = 0.3, b3 = 0.1))
  expect_warning(cf <- coef(category_locations(sq)), "do not exist")
  expect_true(is.na(cf["s:2", "mode"]))
  expect_false(is.na(cf["s:1", "mode"]))
  expect_equal(unname(cf["s:3", "mode"]), 0.1)

  # a wide category that is modal somewhere always has both intersections
  expect_silent(category_locations(itempars("grm", grm_pars()[1, ]),
                                   se = "none"))
})

test_that("for a dichotomous item the four locations are its difficulty", {
  for (model in c("1pl", "2pl", "3pl")) {
    pars <- data.frame(item = "d", a = 1.3, b = 0.4, c = 0.2)
    cf <- coef(category_locations(itempars(model, pars)))
    expect_equal(unname(cf[1, ]), rep(0.4, 4), tolerance = 1e-8)
  }
  cf <- coef(category_locations(itempars("2pl", data.frame(a = 1.3, b = 0.4),
                                         link = "probit")))
  expect_equal(unname(cf[1, ]), rep(0.4, 4), tolerance = 1e-8)
})

test_that("category locations follow the metric of the latent variable", {
  native <- itempars("gpcm", pcm_pars()[1, ])
  shifted <- itempars("gpcm", pcm_pars()[1, ], lv_mean = 0.5, lv_var = 4)
  expect_equal(coef(category_locations(shifted)),
               (coef(category_locations(native)) - 0.5) / 2,
               tolerance = 1e-8)
})

test_that("category_locations() checks its arguments", {
  ip <- itempars("grm", grm_pars())
  expect_error(category_locations(1), "itempars object")
  expect_error(category_locations(ip, type = "modal"), "Unknown or unavailable")
  expect_error(category_locations(ip, type = 1), "character vector")
  expect_error(category_locations(ip, se = "bootstrap"), "`se` must be")
  expect_error(category_locations(ip, level = 2), "between 0 and 1")
  lin <- itempars("linear", data.frame(lambda = 1, nu = 4, min = 1, max = 7))
  expect_error(category_locations(lin), "not defined for the continuous")
  expect_error(rp_locations(lin), "not defined for the continuous")
})
