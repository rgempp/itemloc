# Standard errors by the delta method.

# A covariance matrix for all the parameters named in `nm`: positive definite,
# with correlated parameters.
make_vcov <- function(nm, seed = 1) {
  set.seed(seed)
  a <- matrix(stats::rnorm(length(nm)^2, sd = 0.05), length(nm))
  v <- crossprod(a) + diag(0.002, length(nm))
  dimnames(v) <- list(nm, nm)
  v
}

# Standard error of g(par) with the gradient taken by brute force: the whole
# location is computed again at par + h and par - h. Independent of the
# implicit differentiation used by the package.
brute_se <- function(x, fun, h = 1e-5) {
  est <- function(par) {
    y <- x
    y$par <- par
    as.data.frame(fun(y))$estimate
  }
  free <- which(diag(x$vcov) > 0)
  jac <- vapply(free, function(i) {
    up <- down <- x$par
    up[i] <- up[i] + h
    down[i] <- down[i] - h
    (est(up) - est(down)) / (2 * h)
  }, numeric(length(est(x$par))))
  jac <- matrix(jac, ncol = length(free))
  sqrt(rowSums((jac %*% x$vcov[free, free]) * jac))
}

se_of <- function(loc) as.data.frame(loc)$se

test_that("closed-form locations have the analytic delta-method standard error", {
  # 2PL: theta = b + ln(2) / a at p = 2/3
  v <- make_vcov(c("i.a", "i.b"))
  ip <- itempars("2pl", data.frame(item = "i", a = 1.3, b = 0.4), vcov = v)
  g <- c(-log(2) / 1.3^2, 1)
  expect_equal(se_of(rp_locations(ip)), sqrt(drop(g %*% v %*% g)),
               tolerance = 1e-8)
  expect_equal(se_of(item_locations(ip)), rep(sqrt(v[2, 2]), 5),
               tolerance = 1e-8)
  expect_equal(se_of(category_locations(ip)), rep(sqrt(v[2, 2]), 4),
               tolerance = 1e-8)

  # slope-intercept form: b = -d / a
  v <- make_vcov(c("i.a", "i.d"), seed = 2)
  ip <- itempars("2pl", data.frame(item = "i", a = 1.3, d = -0.6),
                 form = "slope_intercept", vcov = v)
  g <- c(-0.6 / 1.3^2, -1 / 1.3)
  expect_equal(se_of(item_locations(ip, "li_mean")),
               sqrt(drop(g %*% v %*% g)), tolerance = 1e-8)

  # 3PL with p applied to the observed probability:
  # theta = b + logit((p - c) / (1 - c)) / a
  v <- make_vcov(c("i.a", "i.b", "i.c"), seed = 3)
  a <- 1.1
  cc <- 0.2
  p <- 0.75
  ip <- itempars("3pl", data.frame(item = "i", a = a, b = 0.3, c = cc),
                 vcov = v)
  u <- (p - cc) / (1 - cc)
  du_dc <- (p - 1) / (1 - cc)^2
  g <- c(-stats::qlogis(u) / a^2, 1, du_dc / (u * (1 - u)) / a)
  expect_equal(se_of(rp_locations(ip, p = p, guessing = "raw")),
               sqrt(drop(g %*% v %*% g)), tolerance = 1e-8)
  # without guessing the location does not depend on c
  g0 <- c(-stats::qlogis(p) / a^2, 1)
  expect_equal(se_of(rp_locations(ip, p = p)),
               sqrt(drop(g0 %*% v[1:2, 1:2] %*% g0)), tolerance = 1e-8)
})

test_that("indices that are linear in the thresholds have the analytic standard error", {
  b <- c(-1.5, -0.2, 0.3, 1.9)
  nm <- c("i.a", paste0("i.b", 1:4))
  v <- make_vcov(nm, seed = 4)
  ip <- itempars("grm", data.frame(item = "i", a = 1.2, t(stats::setNames(
    b, paste0("b", 1:4)
  ))), vcov = v)
  vb <- v[-1, -1]
  quad <- function(w) sqrt(drop(w %*% vb %*% w))
  se <- stats::setNames(se_of(item_locations(ip)),
                        as.data.frame(item_locations(ip))$index)
  expect_equal(unname(se["raykov_pusic"]), quad(c(0.5, 0, 0, 0.5)),
               tolerance = 1e-8)
  expect_equal(unname(se["li_mean"]), quad(rep(0.25, 4)), tolerance = 1e-8)
  expect_equal(unname(se["li_median"]), quad(c(0, 0.5, 0.5, 0)),
               tolerance = 1e-8)
  expect_equal(unname(se["li_trimmed"]), quad(c(0, 0.5, 0.5, 0)),
               tolerance = 1e-8)
  cat_se <- as.data.frame(category_locations(ip, type = c("parameter",
                                                           "median")))$se
  expect_equal(cat_se, rep(unname(sqrt(diag(vb))), 2), tolerance = 1e-8)
  expect_equal(se_of(rp_locations(ip, p = 0.5)), sqrt(diag(vb)),
               tolerance = 1e-8, ignore_attr = TRUE)

  # partial credit model: the intersection of the extremes is the mean step
  vs <- make_vcov(paste0("u.b", 1:3), seed = 5)
  pc <- itempars("pcm", data.frame(item = "u", b1 = -0.9, b2 = 0.4, b3 = 0.1),
                 vcov = vs)
  se <- se_of(item_locations(pc, c("raykov_pusic", "li_mean")))
  expect_equal(se, rep(sqrt(sum(vs) / 9), 2), tolerance = 1e-8)
  # mode = step parameter
  expect_equal(se_of(category_locations(pc, type = "mode")), sqrt(diag(vs)),
               tolerance = 1e-8, ignore_attr = TRUE)
})

test_that("an ordinal factor model has the analytic standard error of its thresholds", {
  # b_k = (tau_k - nu - lambda kappa) / (lambda sqrt(psi)), with a free factor
  # variance and mean
  lambda <- 0.8
  tau <- c(-0.9, 0.2, 1.1)
  psi <- 1.4
  kappa <- 0.3
  nm <- c("lv_mean", "lv_var", "y.lambda", paste0("y.tau", 1:3))
  v <- make_vcov(nm, seed = 6)
  ip <- itempars("cfa_delta", data.frame(item = "y", lambda = lambda,
                                         tau1 = tau[1], tau2 = tau[2],
                                         tau3 = tau[3], scale = 0.7),
                 lv_mean = kappa, lv_var = psi, vcov = v)
  s <- lambda * sqrt(psi)
  b <- (tau - lambda * kappa) / s
  for (k in 1:3) {
    g <- c(-1 / sqrt(psi), -b[k] / (2 * psi), -tau[k] / (lambda * s), 0, 0, 0)
    g[3 + k] <- 1 / s
    expect_equal(as.data.frame(category_locations(ip, type = "parameter"))$se[k],
                 sqrt(drop(g %*% v %*% g)), tolerance = 1e-8)
  }
})

test_that("the linear factor model and the CRM have analytic standard errors", {
  # b = (c - nu - lambda kappa) / (lambda sqrt(psi))
  lambda <- 0.9
  nu <- 5.2
  psi <- 1.3
  kappa <- -0.2
  nm <- c("lv_mean", "lv_var", "x.lambda", "x.nu")
  v <- make_vcov(nm, seed = 7)
  ip <- itempars("linear", data.frame(item = "x", lambda = lambda, nu = nu,
                                      min = 1, max = 7),
                 lv_mean = kappa, lv_var = psi, vcov = v)
  s <- lambda * sqrt(psi)
  b <- (4 - nu - lambda * kappa) / s
  g <- c(-1 / sqrt(psi), -b / (2 * psi), -(4 - nu) / (lambda * s), -1 / s)
  expect_equal(se_of(item_locations(ip)), sqrt(drop(g %*% v %*% g)),
               tolerance = 1e-8)

  # CRM in the a, b, alpha form: the location is b itself
  vc <- make_vcov(c("z.a", "z.b", "z.alpha"), seed = 8)
  cr <- itempars("crm", data.frame(item = "z", a = 1.2, b = 0.4, alpha = 0.9),
                 vcov = vc)
  expect_equal(se_of(item_locations(cr)), sqrt(vc[2, 2]), tolerance = 1e-10)
  # CRM as a factor model of the transformed score: b = -nu / lambda
  vf <- make_vcov(c("z.lambda", "z.nu", "z.theta"), seed = 9)
  cf <- itempars("crm", data.frame(item = "z", lambda = 0.9, nu = -0.36,
                                   theta = 0.5), vcov = vf)
  # d(-nu / lambda) / dlambda = nu / lambda^2, with nu = -0.36
  g <- c(-0.36 / 0.9^2, -1 / 0.9, 0)
  expect_equal(se_of(item_locations(cf)), sqrt(drop(g %*% vf %*% g)),
               tolerance = 1e-8)
})

test_that("implicit differentiation agrees with differentiating the solved location", {
  poly <- data.frame(item = c("p1", "p2"), a = c(1.3, 0.7),
                     b1 = c(-0.5, -1.1), b2 = c(0.8, 0.2), b3 = c(1.4, NA))
  nm <- c("p1.a", "p1.b1", "p1.b2", "p1.b3", "p2.a", "p2.b1", "p2.b2")
  v <- make_vcov(nm, seed = 10)
  cases <- list(
    itempars("grm", poly, vcov = v),
    itempars("grm", poly, link = "probit", vcov = v),
    itempars("gpcm", poly, vcov = v),
    itempars("gpcm", poly, D = 1.7, vcov = v),
    itempars("sequential", poly, vcov = v),
    itempars("sequential", poly, link = "probit", vcov = v)
  )
  funs <- list(
    function(x) item_locations(x, se = "none"),
    function(x) rp_locations(x, p = c(1 / 2, 2 / 3), se = "none"),
    function(x) rp_locations(x, p = 0.2, event = "category", se = "none"),
    function(x) suppressWarnings(category_locations(x, se = "none"))
  )
  full <- list(
    function(x) item_locations(x),
    function(x) rp_locations(x, p = c(1 / 2, 2 / 3)),
    function(x) rp_locations(x, p = 0.2, event = "category"),
    function(x) suppressWarnings(category_locations(x))
  )
  for (ip in cases) {
    for (f in seq_along(funs)) {
      loc <- as.data.frame(full[[f]](ip))
      ok <- !is.na(loc$se)
      expect_true(all(loc$se[ok] > 0))
      expect_equal(loc$se[ok], brute_se(ip, funs[[f]])[ok], tolerance = 1e-5)
    }
  }
})

test_that("the generic route has the standard errors of the native model", {
  grm_fun <- function(theta, pars) {
    b <- pars[grep("^b", names(pars))]
    cum <- cbind(1, stats::plogis(outer(theta, b, function(t, b) {
      pars[["a"]] * (t - b)
    })), 0)
    cum[, -ncol(cum), drop = FALSE] - cum[, -1, drop = FALSE]
  }
  poly <- data.frame(item = c("p1", "p2"), a = c(1.3, 0.7),
                     b1 = c(-0.5, -1.1), b2 = c(0.8, 0.2), b3 = c(1.4, NA))
  nm <- c("p1.a", "p1.b1", "p1.b2", "p1.b3", "p2.a", "p2.b1", "p2.b2")
  v <- make_vcov(nm, seed = 11)
  native <- itempars("grm", poly, vcov = v)
  custom <- itempars("custom", poly, prob = grm_fun, vcov = v)
  ali <- c("li_mean", "li_median", "li_trimmed", "li_irf")
  expect_equal(se_of(item_locations(custom)),
               se_of(item_locations(native, index = ali)), tolerance = 1e-6)
  expect_equal(se_of(rp_locations(custom)), se_of(rp_locations(native)),
               tolerance = 1e-6)
  expect_equal(se_of(category_locations(custom)),
               se_of(category_locations(native, type = c("mode", "median",
                                                          "mean"))),
               tolerance = 1e-6)
})

test_that("locations without a solution or without a gradient have no standard error", {
  v <- make_vcov(c("n.a", "n.b1", "n.b2", "n.b3"), seed = 12)
  narrow <- itempars("grm", data.frame(item = "n", a = 1, b1 = -1, b2 = -0.9,
                                       b3 = 4), vcov = v)
  loc <- as.data.frame(suppressWarnings(category_locations(narrow)))
  expect_true(is.na(loc$se[loc$type == "mode" & loc$category == 1]))
  expect_false(anyNA(loc$se[loc$type != "mode"]))
  # the narrow category never reaches p = 0.5: its peak has no standard error
  peak <- as.data.frame(rp_locations(narrow, p = 0.5, event = "category"))
  expect_true(all(is.na(peak$se[peak$side == "peak"])))
  expect_false(anyNA(peak$se[peak$side != "peak"]))
  # p below the lower asymptote
  v3 <- make_vcov(c("m.a", "m.b", "m.c"), seed = 13)
  mc <- itempars("3pl", data.frame(item = "m", a = 1.1, b = 0.3, c = 0.25),
                 vcov = v3)
  low <- as.data.frame(suppressWarnings(rp_locations(mc, p = 0.2,
                                                     guessing = "raw")))
  expect_true(is.na(low$estimate) && is.na(low$se) && is.na(low$lower))
})

test_that("standard errors need a covariance matrix and can be switched off", {
  pars <- data.frame(item = "i", a = 1.3, b = 0.4)
  ip <- itempars("2pl", pars)
  expect_message(loc <- rp_locations(ip), "Standard errors are not available")
  expect_true(is.na(se_of(loc)))
  expect_equal(loc$se, "none")
  expect_message(item_locations(ip), "not available")
  expect_message(category_locations(ip), "not available")
  expect_no_message(rp_locations(ip, se = "none"))

  v <- make_vcov(c("i.a", "i.b"))
  wv <- itempars("2pl", pars, vcov = v)
  expect_no_message(loc <- rp_locations(wv))
  expect_equal(loc$se, "delta")
  d <- as.data.frame(loc)
  expect_equal(d$lower, d$estimate - stats::qnorm(0.975) * d$se)
  expect_equal(d$upper, d$estimate + stats::qnorm(0.975) * d$se)
  d90 <- as.data.frame(rp_locations(wv, level = 0.90))
  expect_equal(d90$upper - d90$lower, 2 * stats::qnorm(0.95) * d90$se)
  off <- as.data.frame(rp_locations(wv, se = "none"))
  expect_true(is.na(off$se) && is.na(off$lower) && is.na(off$upper))
  expect_equal(off$estimate, d$estimate)
})

test_that("the covariance matrix given by the user is checked", {
  pars <- data.frame(item = c("i", "j"), a = c(1.3, 0.8), b = c(0.4, -0.2))
  v <- make_vcov(c("i.a", "i.b"))
  # parameters that are not in the matrix are taken as fixed; an item without
  # any parameter in it is named, and its locations have no standard error
  expect_message(ip <- itempars("2pl", pars, vcov = v),
                 "no parameter of item j: their locations have no standard")
  expect_equal(dim(ip$vcov), c(6L, 6L))
  d <- as.data.frame(item_locations(ip, "li_mean"))
  expect_equal(d$se, c(sqrt(v[2, 2]), NA_real_))
  expect_true(all(is.na(d[d$item == "j", c("lower", "upper")])))
  expect_true(all(is.na(as.data.frame(rp_locations(ip))$se[2])))
  # an item with some of its parameters in the matrix keeps its standard
  # error, with the others taken as fixed
  expect_no_message(some <- itempars("2pl", pars,
                                     vcov = make_vcov(c("i.a", "i.b", "j.b"))))
  expect_true(all(se_of(item_locations(some, "li_mean")) > 0))

  bad <- v
  rownames(bad)[1] <- "i.zz"
  expect_error(itempars("2pl", pars, vcov = bad), "same, unique")
  dimnames(bad) <- list(c("i.zz", "i.b"), c("i.zz", "i.b"))
  expect_error(itempars("2pl", pars, vcov = bad),
               "not parameters of the model: i.zz")
  expect_error(itempars("2pl", pars, vcov = unname(v)), "parameter names")
  asym <- v
  asym[1, 2] <- 1
  expect_error(itempars("2pl", pars, vcov = asym), "symmetric")
  neg <- v
  neg[1, 1] <- -1
  expect_error(itempars("2pl", pars, vcov = neg), "non-negative")
})

test_that("quantities implied by the parameterization are not accepted as parameters", {
  # Under the delta parameterization the residual variance is not a
  # parameter, and under the theta parameterization the scaling factor is
  # not: a variance given for them would be ignored.
  delta <- data.frame(item = "y", lambda = 0.8, tau1 = -0.3, tau2 = 0.6)
  theta <- cbind(delta, theta = 0.7)
  expect_error(itempars("cfa_delta", delta,
                        vcov = make_vcov(c("y.lambda", "y.tau1", "y.theta"))),
               "not parameters under the parameterization of the model: y.theta")
  expect_error(itempars("cfa_theta", theta,
                        vcov = make_vcov(c("y.lambda", "y.tau1", "y.scale"))),
               "not parameters under the parameterization of the model: y.scale")
  expect_no_error(itempars("cfa_theta", theta,
                           vcov = make_vcov(c("y.lambda", "y.tau1", "y.theta"))))
  expect_no_error(itempars("cfa_delta", cbind(delta, scale = 0.9),
                           vcov = make_vcov(c("y.lambda", "y.tau1", "y.scale"))))
  # the same for the columns of the table
  expect_error(itempars("cfa_delta", theta), "Column `theta` is not a parameter")
  expect_error(itempars("cfa_theta", cbind(theta, scale = 1)),
               "Column `scale` is not a parameter")
  # the names that are not parameters are not offered as such
  msg <- tryCatch(itempars("cfa_delta", delta, vcov = make_vcov("y.zz")),
                  error = conditionMessage)
  expect_match(msg, "y.lambda", fixed = TRUE)
  expect_false(grepl("y.theta", msg, fixed = TRUE))
})

test_that("standard errors are computed near the boundary of the delta parameterization", {
  # With almost no residual variance, the usual step of the numerical
  # derivative in the loading would leave the parameter space. The reference
  # is the analytic gradient of theta_p = b_k + q / a, with
  # 1 / a = sqrt(1 / lambda^2 - 1).
  q <- stats::qnorm(2 / 3)
  tau <- c(-0.3, 0.6)
  v <- diag(c(1e-10, 0.01, 0.01))
  dimnames(v) <- rep(list(c("y.lambda", "y.tau1", "y.tau2")), 2)
  for (lambda in c(0.99, 0.9999, 0.99999)) {
    ip <- itempars("cfa_delta",
                   data.frame(item = "y", lambda = lambda, tau1 = tau[1],
                              tau2 = tau[2]), vcov = v)
    a <- lambda / sqrt(1 - lambda^2)
    expect_no_warning(d <- as.data.frame(rp_locations(ip)))
    by_hand <- vapply(1:2, function(k) {
      g <- c(-tau[k] / lambda^2 - q * a / lambda^3, 1 / lambda)
      sqrt(drop(g %*% v[c(1, k + 1), c(1, k + 1)] %*% g))
    }, numeric(1))
    expect_equal(d$se, by_hand, tolerance = 1e-5,
                 info = paste("lambda =", lambda))
  }
})

test_that("a standard error that cannot be computed is reported", {
  # With a discrimination this high the expected score is flat around its
  # midpoint: the location is not determined and its gradient is 0 / 0.
  v <- diag(0.01, 3)
  dimnames(v) <- rep(list(c("y.lambda", "y.tau1", "y.tau2")), 2)
  ip <- itempars("cfa_delta",
                 data.frame(item = "y", lambda = 0.9999, tau1 = -0.3,
                            tau2 = 0.6), vcov = v)
  expect_warning(d <- as.data.frame(item_locations(ip, "li_irf")),
                 "Item \"y\": some standard errors could not be computed")
  expect_true(is.na(d$se))
})

test_that("the science fixtures give standard errors for every location", {
  pt <- utils::read.csv(test_path("fixtures", "science_cfa_partable.csv"),
                        stringsAsFactors = FALSE)
  pt$rhs[is.na(pt$rhs)] <- ""
  v <- as.matrix(utils::read.csv(test_path("fixtures", "science_cfa_vcov.csv"),
                                 row.names = 1))
  ip <- .itempars_from_partable(pt, parameterization = "delta",
                                ordered = names(science),
                                latent = "attitude", vcov = v)
  for (loc in list(item_locations(ip), rp_locations(ip),
                   category_locations(ip))) {
    d <- as.data.frame(loc)
    expect_true(all(is.finite(d$se)) && all(d$se > 0))
    expect_true(all(d$lower < d$estimate & d$estimate < d$upper))
  }
  # a threshold b = tau / lambda, with the factor variance fixed
  d <- as.data.frame(category_locations(ip, type = "parameter"))
  lam <- pt$est[pt$op == "=~" & pt$rhs == "Comfort"]
  tau <- pt$est[pt$op == "|" & pt$lhs == "Comfort" & pt$rhs == "t1"]
  il <- pt$free[pt$op == "=~" & pt$rhs == "Comfort"]
  it <- pt$free[pt$op == "|" & pt$lhs == "Comfort" & pt$rhs == "t1"]
  g <- c(-tau / lam^2, 1 / lam)
  expect_equal(d$se[d$item == "Comfort" & d$category == 1],
               sqrt(drop(g %*% v[c(il, it), c(il, it)] %*% g)),
               tolerance = 1e-8)
})
