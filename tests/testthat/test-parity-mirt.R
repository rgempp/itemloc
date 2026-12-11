skip_if_not_installed("mirt")

# mirt::gen.difficulty() implements the four indices of Ali et al. (2015) for
# unidimensional mirt models. The model is fitted without standard errors:
# with SE = TRUE, gen.difficulty() returns wrong values for the threshold-based
# indices (seen in mirt 1.41 and 1.48; see dev/01-verificaciones.md).
test_that("the indices of Ali et al. (2015) agree with mirt::gen.difficulty()", {
  mod <- mirt::mirt(mirt::Science, 1, itemtype = "graded", verbose = FALSE)
  pars <- mirt::coef(mod, IRTpars = TRUE, simplify = TRUE)$items
  loc <- coef(item_locations(itempars("grm", pars)))

  expect_equal(loc[, "li_mean"], mirt::gen.difficulty(mod, type = "mean"),
               tolerance = 1e-8)
  expect_equal(loc[, "li_median"], mirt::gen.difficulty(mod, type = "median"),
               tolerance = 1e-8)
  expect_equal(loc[, "li_trimmed"],
               mirt::gen.difficulty(mod, type = "trimmed"), tolerance = 1e-8)
  expect_equal(loc[, "li_irf"],
               mirt::gen.difficulty(mod, type = "IRF", tol = 1e-12),
               tolerance = 1e-6)
})

test_that("li_irf agrees with mirt::gen.difficulty() in the generalized partial credit model", {
  mod <- mirt::mirt(mirt::Science, 1, itemtype = "gpcm", verbose = FALSE)
  pars <- mirt::coef(mod, simplify = TRUE)$items
  ip <- itempars("gpcm", pars[, c("a1", "d1", "d2", "d3")],
                 form = "slope_intercept")
  expect_equal(coef(item_locations(ip, "li_irf"))[, 1],
               mirt::gen.difficulty(mod, type = "IRF", tol = 1e-12),
               tolerance = 1e-6)
})

# The category probabilities of mirt, obtained with probtrace(), check at once
# the response function of each family and the reading of mirt's
# slope-intercept parameters (conventions recorded in dev/01-verificaciones.md).
mirt_probs <- function(mod, theta) {
  lapply(seq_len(mirt::extract.mirt(mod, "nitems")), function(i) {
    unname(mirt::probtrace(mirt::extract.item(mod, i), matrix(theta)))
  })
}
our_probs <- function(ip, theta) {
  unname(lapply(.item_probs(ip, theta), unname))
}
theta <- c(-2.5, -1, 0, 0.8, 2)

test_that("graded, generalized partial credit and sequential models agree with mirt", {
  for (type in c("graded", "gpcm", "sequential")) {
    mod <- mirt::mirt(mirt::Science, 1, itemtype = type, verbose = FALSE)
    pars <- mirt::coef(mod, simplify = TRUE)$items
    model <- switch(type, graded = "grm", gpcm = "gpcm",
                    sequential = "sequential")
    ip <- itempars(model, pars[, c("a1", "d1", "d2", "d3")],
                   form = "slope_intercept")
    expect_equal(our_probs(ip, theta), mirt_probs(mod, theta),
                 tolerance = 1e-8, info = type)
  }
})

test_that("dichotomous models agree with mirt", {
  set.seed(11)
  th <- stats::rnorm(600)
  d <- sapply(c(-0.5, 0.2, 0.9, 0, -1), function(b) {
    as.integer(stats::runif(600) < 0.15 + 0.85 * stats::plogis(1.2 * (th - b)))
  })
  colnames(d) <- paste0("x", 1:5)
  for (type in c("2PL", "3PL")) {
    mod <- suppressWarnings(
      mirt::mirt(d, 1, itemtype = type, verbose = FALSE)
    )
    pars <- mirt::coef(mod, simplify = TRUE)$items
    ip <- itempars(tolower(type), pars[, c("a1", "d", "g")],
                   form = "slope_intercept")
    expect_equal(our_probs(ip, theta), mirt_probs(mod, theta),
                 tolerance = 1e-8, info = type)
  }
})

test_that("rating scale parameterizations of mirt map to location plus thresholds", {
  # mirt 'grsm': P(X >= k) = logistic(a (theta + b_k + c)), so the item
  # location is -c and the thresholds are -b_k.
  mod <- mirt::mirt(mirt::Science, 1, itemtype = "grsm", verbose = FALSE)
  pars <- as.data.frame(mirt::coef(mod, simplify = TRUE)$items)
  ip <- itempars("grsm", data.frame(item = rownames(pars), a = pars$a1,
                                    b = -pars$c, t1 = -pars$b1,
                                    t2 = -pars$b2, t3 = -pars$b3))
  expect_equal(our_probs(ip, theta), mirt_probs(mod, theta), tolerance = 1e-8)

  # mirt 'rsm': steps b_k - c with unit slope and an estimated latent
  # variance, so the item location is -c and the thresholds are b_k.
  mod <- mirt::mirt(mirt::Science, 1, itemtype = "rsm", verbose = FALSE)
  pars <- as.data.frame(mirt::coef(mod, simplify = TRUE)$items)
  psi <- mirt::coef(mod, simplify = TRUE)$cov[1, 1]
  ip <- itempars("rsm", data.frame(item = rownames(pars), b = -pars$c,
                                   t1 = pars$b1, t2 = pars$b2, t3 = pars$b3),
                 lv_var = psi)
  # itemloc works with the standardized latent variable
  expect_equal(our_probs(ip, theta / sqrt(psi)), mirt_probs(mod, theta),
               tolerance = 1e-8)
})

test_that("standard errors of thresholds and steps agree with mirt's delta method", {
  # mirt estimates slopes and intercepts and reports the standard errors of
  # the IRT parameters by the delta method; the same covariance matrix given
  # to itempars() must lead to the same standard errors.
  #
  # The reference is the delta method written out here from mirt's covariance
  # matrix, with analytic gradients: b_k = -d_k / a in the graded model and
  # b_k = -(d_k - d_{k-1}) / a, d_0 = 0, in the generalized partial credit
  # model. mirt's own standard errors, coef(IRTpars = TRUE, printSE = TRUE),
  # are compared as well, except for the first step of the GPCM: from mirt
  # 1.43.6 (commit 8ae49d16, released in 1.44.0; still so in 1.48.7) that
  # standard error is computed for b2 with the derivatives taken with
  # respect to (a, d1) only, so it is not the standard error of b1. See
  # dev/avisos-mantenedores.md.
  hand_se <- function(a, d, v, type) {
    m <- length(d)
    vapply(seq_len(m), function(k) {
      g <- numeric(m + 1L)
      if (type == "graded" || k == 1L) {
        g[1L] <- d[k] / a^2
        g[k + 1L] <- -1 / a
      } else {
        g[1L] <- (d[k] - d[k - 1L]) / a^2
        g[k + 1L] <- -1 / a
        g[k] <- 1 / a
      }
      sqrt(drop(g %*% v %*% g))
    }, numeric(1))
  }
  for (type in c("graded", "gpcm")) {
    mod <- mirt::mirt(mirt::Science, 1, itemtype = type, SE = TRUE,
                      verbose = FALSE)
    val <- mirt::mod2values(mod)
    val <- val[val$name %in% c("a1", "d1", "d2", "d3") &
                 val$item != "GROUP", ]
    pars <- data.frame(item = unique(val$item), stringsAsFactors = FALSE)
    for (nm in c("a1", "d1", "d2", "d3")) {
      pars[[sub("^a1$", "a", nm)]] <- val$value[val$name == nm]
    }
    v <- mirt::vcov(mod)
    key <- paste0(val$name, ".", val$parnum)
    expect_true(all(rownames(v) %in% key))
    v <- v[key, key]
    dimnames(v) <- rep(list(paste0(val$item, ".", sub("^a1$", "a", val$name))),
                       2)
    ip <- itempars(if (type == "graded") "grm" else "gpcm", pars,
                   form = "slope_intercept", vcov = v)
    ours <- as.data.frame(category_locations(ip, type = "parameter"))
    theirs <- mirt::coef(mod, IRTpars = TRUE, printSE = TRUE)
    with_mirt <- if (type == "graded") 1:3 else 2:3
    for (item in pars$item) {
      ref <- theirs[[item]]
      mine <- ours[ours$item == item, ]
      own <- paste0(item, ".", c("a", "d1", "d2", "d3"))
      by_hand <- hand_se(pars$a[pars$item == item],
                         unlist(pars[pars$item == item, c("d1", "d2", "d3")]),
                         v[own, own], type)
      expect_equal(mine$estimate, unname(ref["par", c("b1", "b2", "b3")]),
                   tolerance = 1e-6, info = paste(type, item))
      expect_equal(mine$se, by_hand, tolerance = 1e-6,
                   info = paste(type, item))
      expect_equal(mine$se[with_mirt],
                   unname(ref["SE", c("b1", "b2", "b3")])[with_mirt],
                   tolerance = 1e-5, info = paste(type, item))
    }
  }
})
