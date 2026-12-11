# Models written as functions of theta and of the parameters of one item.
grm_fun <- function(theta, pars) {
  b <- pars[grep("^b", names(pars))]
  cum <- cbind(1, stats::plogis(outer(theta, b, function(t, b) {
    pars[["a"]] * (t - b)
  })), 0)
  cum[, -ncol(cum), drop = FALSE] - cum[, -1, drop = FALSE]
}
gpcm_fun <- function(theta, pars) {
  b <- pars[grep("^b", names(pars))]
  z <- cbind(0, t(apply(outer(theta, b, function(t, b) pars[["a"]] * (t - b)),
                        1, cumsum)))
  if (length(b) == 1L) {
    z <- cbind(0, pars[["a"]] * (theta - b))
  }
  e <- exp(z - apply(z, 1, max))
  e / rowSums(e)
}
poly_pars <- function() {
  data.frame(item = c("p1", "p2"), a = c(1.3, 0.7),
             b1 = c(-0.5, -1.1), b2 = c(0.8, 0.2), b3 = c(1.4, NA))
}

test_that("a graded response model given as a function is located as the native one", {
  native <- itempars("grm", poly_pars())
  custom <- itempars("custom", poly_pars(), prob = grm_fun)
  expect_s3_class(custom, "itempars")
  expect_equal(custom$family, "custom")
  expect_equal(custom$items$ncat, c(4L, 3L))

  # the Thurstonian thresholds of a graded response model are its thresholds
  expect_equal(coef(custom), coef(native)[, -1], tolerance = 1e-6)
  # the intersection of the extreme categories is not offered for generic
  # models
  ali <- c("li_mean", "li_median", "li_trimmed", "li_irf")
  expect_equal(colnames(coef(item_locations(custom))), ali)
  expect_equal(coef(item_locations(custom)),
               coef(item_locations(native, index = ali)), tolerance = 1e-6)
  expect_error(item_locations(custom, index = "raykov_pusic"),
               "Unknown or unavailable")
  p <- c(1 / 2, 2 / 3, 4 / 5)
  expect_equal(coef(rp_locations(custom, p = p)),
               coef(rp_locations(native, p = p)), tolerance = 1e-6)
  expect_equal(coef(rp_locations(custom, event = "category")),
               coef(rp_locations(native, event = "category")),
               tolerance = 1e-6)
  types <- c("mode", "median", "mean")
  expect_equal(coef(category_locations(custom)),
               coef(category_locations(native, type = types)),
               tolerance = 1e-6)
  expect_output(print(custom), "supplied by the user")
})

test_that("a generalized partial credit model given as a function is located as the native one", {
  native <- itempars("gpcm", poly_pars())
  custom <- itempars("custom", poly_pars(), prob = gpcm_fun)
  expect_equal(.item_probs(custom, c(-1, 0.4, 2)),
               .item_probs(native, c(-1, 0.4, 2)), tolerance = 1e-10)
  p <- c(1 / 2, 2 / 3)
  expect_equal(coef(rp_locations(custom, p = p)),
               coef(rp_locations(native, p = p)), tolerance = 1e-6)
  types <- c("mode", "median", "mean")
  expect_equal(coef(category_locations(custom)),
               coef(category_locations(native, type = types)),
               tolerance = 1e-6)
  expect_equal(coef(item_locations(custom, index = "li_irf")),
               coef(item_locations(native, index = "li_irf")),
               tolerance = 1e-6)

  # a generic model has no step parameters: the indices based on category
  # parameters use its Thurstonian thresholds
  thurstone <- coef(category_locations(native, type = "median"))[, 1]
  expect_equal(unname(coef(item_locations(custom, index = "li_mean"))[, 1]),
               c(mean(thurstone[1:3]), mean(thurstone[4:5])),
               tolerance = 1e-6)
  expect_error(category_locations(custom, type = "parameter"),
               "Available for this model: mode, median, mean")
})

test_that("the generic route follows the metric of the latent variable", {
  native <- itempars("grm", poly_pars(), lv_mean = -0.3, lv_var = 2.25)
  custom <- itempars("custom", poly_pars(), prob = grm_fun, lv_mean = -0.3,
                     lv_var = 2.25)
  expect_equal(coef(rp_locations(custom)), coef(rp_locations(native)),
               tolerance = 1e-6)
  expect_equal(coef(item_locations(custom)),
               coef(item_locations(native, index = colnames(coef(
                 item_locations(custom)
               )))), tolerance = 1e-6)
})

test_that("a dichotomous model works through the generic route", {
  two_pl <- function(theta, pars) {
    p <- stats::plogis(pars[["a"]] * (theta - pars[["b"]]))
    cbind(1 - p, p)
  }
  custom <- itempars("custom", data.frame(item = "d", a = 1.1, b = 0.3),
                     prob = two_pl)
  expect_equal(unname(coef(rp_locations(custom))[1, 1]), 0.3 + log(2) / 1.1,
               tolerance = 1e-6)
  expect_equal(unname(coef(item_locations(custom))[1, ]), rep(0.3, 4),
               tolerance = 1e-6)
  expect_equal(unname(coef(category_locations(custom))[1, ]), rep(0.3, 3),
               tolerance = 1e-6)
})

test_that("non-monotone models are rejected", {
  # an unfolding item: endorsement is most likely near delta
  unfolding <- function(theta, pars) {
    p <- exp(-(theta - pars[["delta"]])^2)
    cbind(1 - p, p)
  }
  expect_error(itempars("custom", data.frame(item = "u", delta = 0.5),
                        prob = unfolding), "is not monotone")
  # a decreasing item must be reverse scored
  decreasing <- function(theta, pars) {
    p <- stats::plogis(-(theta - pars[["b"]]))
    cbind(1 - p, p)
  }
  expect_error(itempars("custom", data.frame(item = "r", b = 0),
                        prob = decreasing), "reverse scored")
  # an item that does not depend on theta
  flat <- function(theta, pars) cbind(rep(0.5, length(theta)), 0.5)
  expect_error(itempars("custom", data.frame(item = "f", b = 0), prob = flat),
               "is not monotone")
})

test_that("the function of the generic route is checked", {
  pars <- poly_pars()
  expect_error(itempars("custom", pars), "needs `prob`")
  expect_error(itempars("grm", pars, prob = grm_fun), "only used by model")
  expect_error(itempars("custom", pars, prob = grm_fun, form = "steps"),
               "`form` is not used")
  expect_error(itempars("custom", pars, prob = function(theta, pars) 0.5),
               "must return a numeric matrix")
  expect_error(
    itempars("custom", pars, prob = function(theta, pars) {
      cbind(rep(0.7, length(theta)), 0.7)
    }),
    "add up to 1"
  )
  expect_error(itempars("custom", pars, prob = function(theta, pars) stop("x")),
               "`prob` failed")
  chr <- data.frame(item = "a", key = "B")
  expect_error(itempars("custom", chr, prob = grm_fun), "must be numeric")
  # the upper asymptote stays below 1/2: no Thurstonian threshold
  low <- function(theta, pars) {
    p <- 0.4 * stats::plogis(theta)
    cbind(1 - p, p)
  }
  expect_error(itempars("custom", data.frame(item = "l", b = 0), prob = low),
               "does not cross 1/2")
})
