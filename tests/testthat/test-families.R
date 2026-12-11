theta_grid <- c(-3, -1.2, 0, 0.7, 2.5)

# category probabilities written out independently of the package
grm_probs <- function(theta, a, b, cdf = plogis) {
  -diff(c(1, cdf(a * (theta - b)), 0))
}
gpcm_probs <- function(theta, a, b, D = 1) {
  e <- exp(cumsum(c(0, D * a * (theta - b))))
  e / sum(e)
}
seq_probs <- function(theta, a, b, cdf = plogis) {
  -diff(c(1, cumprod(cdf(a * (theta - b))), 0))
}

test_that("category probabilities follow the definition of each family", {
  a <- 1.3
  b <- c(-1.1, 0.2, 0.9)
  pars <- data.frame(item = "i1", a = a, b1 = b[1], b2 = b[2], b3 = b[3])
  for (th in theta_grid) {
    expect_equal(unname(.item_probs(itempars("grm", pars), th)[[1]][1, ]),
                 grm_probs(th, a, b))
    expect_equal(unname(.item_probs(itempars("grm", pars, link = "probit"),
                                    th)[[1]][1, ]),
                 grm_probs(th, a, b, pnorm))
    expect_equal(unname(.item_probs(itempars("gpcm", pars), th)[[1]][1, ]),
                 gpcm_probs(th, a, b))
    expect_equal(unname(.item_probs(itempars("gpcm", pars, D = 1.7),
                                    th)[[1]][1, ]),
                 gpcm_probs(th, a, b, D = 1.7))
    expect_equal(unname(.item_probs(itempars("sequential", pars),
                                    th)[[1]][1, ]),
                 seq_probs(th, a, b))
  }
})

test_that("category probabilities are positive and sum to one", {
  pars <- data.frame(item = c("u", "v"), a = c(0.7, 1.9),
                     b1 = c(-2, -0.3), b2 = c(-0.5, 0.1), b3 = c(1.4, NA))
  for (model in c("grm", "gpcm", "sequential")) {
    pr <- .item_probs(itempars(model, pars), theta_grid)
    expect_equal(dim(pr$u), c(5L, 4L))
    expect_equal(dim(pr$v), c(5L, 3L))
    for (m in pr) {
      expect_true(all(m > 0))
      expect_equal(unname(rowSums(m)), rep(1, 5))
    }
  }
})

test_that("dichotomous models are cumulative models with one threshold", {
  th <- 0.4
  p2 <- .item_probs(itempars("2pl", data.frame(a = 1.5, b = -0.2)), th)[[1]]
  expect_equal(unname(p2[1, 2]), plogis(1.5 * (th + 0.2)))
  p1 <- .item_probs(itempars("1pl", data.frame(b = -0.2)), th)[[1]]
  expect_equal(unname(p1[1, 2]), plogis(th + 0.2))
  p3 <- .item_probs(itempars("3pl", data.frame(a = 1.5, b = -0.2, c = 0.25)),
                    th)[[1]]
  expect_equal(unname(p3[1, 2]), 0.25 + 0.75 * plogis(1.5 * (th + 0.2)))
  expect_equal(colnames(coef(itempars("3pl", data.frame(a = 1, b = 0,
                                                        c = 0.2)))),
               c("a", "b1", "c"))
  expect_error(itempars("3pl", data.frame(a = 1, b = 0)), "guessing")
  expect_error(itempars("3pl", data.frame(a = 1, b = 0, c = 1.2)),
               "Guessing parameters")
})

test_that("equivalent forms of the adjacent-category models give the same probabilities", {
  a <- c(0.9, 1.6)
  steps <- rbind(c(-1.2, 0.1, 0.8), c(-0.4, 0.6, 1.5))
  ref <- itempars("gpcm", data.frame(item = c("u", "v"), a = a,
                                     b1 = steps[, 1], b2 = steps[, 2],
                                     b3 = steps[, 3]))
  # location plus thresholds: b_k = b + t_k
  loc <- rowMeans(steps)
  lt <- itempars("gpcm",
                 data.frame(item = c("u", "v"), a = a, b = loc,
                            t1 = steps[, 1] - loc, t2 = steps[, 2] - loc,
                            t3 = steps[, 3] - loc),
                 form = "location_thresholds")
  # slope-intercept: exp(a k theta + d_k), d_k = -a (b_1 + ... + b_k)
  d <- -a * t(apply(steps, 1, cumsum))
  si <- itempars("gpcm",
                 data.frame(item = c("u", "v"), a = a, d1 = d[, 1],
                            d2 = d[, 2], d3 = d[, 3]),
                 form = "slope_intercept")
  expect_equal(coef(lt), coef(ref))
  expect_equal(coef(si), coef(ref))
  expect_equal(.item_probs(si, theta_grid), .item_probs(ref, theta_grid))
})

test_that("pcm and rsm are gpcm with unit discrimination", {
  steps <- data.frame(item = c("u", "v"), b1 = c(-1, 0.2), b2 = c(0.4, 1.1))
  pcm <- itempars("pcm", steps)
  expect_equal(unname(coef(pcm)[, "a"]), c(1, 1))
  expect_equal(.item_probs(pcm, 0.3)$u[1, ],
               .item_probs(itempars("gpcm", cbind(steps, a = 1)), 0.3)$u[1, ])
  # rating scale model: item location plus common thresholds
  rsm <- itempars("rsm", data.frame(item = c("u", "v"), b = c(-0.3, 0.65),
                                    t1 = c(-0.7, -0.7), t2 = c(0.7, 0.7)))
  expect_equal(unname(coef(rsm)[, c("b1", "b2")]),
               rbind(c(-1, 0.4), c(-0.05, 1.35)))
})

test_that("the slope-intercept form of cumulative and sequential models gives b = -d / a", {
  a <- 1.4
  b <- c(-0.8, 0.3, 1.2)
  for (model in c("grm", "sequential")) {
    ref <- itempars(model, data.frame(a = a, b1 = b[1], b2 = b[2], b3 = b[3]))
    si <- itempars(model, data.frame(a = a, d1 = -a * b[1], d2 = -a * b[2],
                                     d3 = -a * b[3]),
                   form = "slope_intercept")
    expect_equal(coef(si), coef(ref), info = model)
  }
  si <- itempars("3pl", data.frame(a1 = a, d = 0.7, g = 0.2),
                 form = "slope_intercept")
  expect_equal(unname(coef(si)[1, ]), c(a, -0.7 / a, 0.2))
})

test_that("the graded rating scale model is a graded model with b_k = b + t_k", {
  grsm <- itempars("grsm", data.frame(item = c("u", "v"), a = c(1.1, 0.8),
                                      b = c(-0.2, 0.5), t1 = c(-1, -1),
                                      t2 = c(0.1, 0.1), t3 = c(1.3, 1.3)))
  expect_equal(unname(coef(grsm)["v", c("b1", "b2", "b3")]),
               0.5 + c(-1, 0.1, 1.3))
  expect_equal(grsm$family, "cumulative")
})

test_that("re-expressing for a standardized latent variable leaves the probabilities unchanged", {
  pars <- data.frame(a = 1.2, b1 = -0.6, b2 = 0.4, b3 = 1.7)
  mu <- 0.4
  sigma <- 1.8
  theta_native <- 1.1
  theta_std <- (theta_native - mu) / sigma
  for (model in c("grm", "gpcm", "sequential")) {
    native <- .item_probs(itempars(model, pars), theta_native)[[1]]
    std <- .item_probs(itempars(model, pars, lv_mean = mu, lv_var = sigma^2),
                       theta_std)[[1]]
    expect_equal(std, native, info = model)
  }
})

test_that("ordinal factor parameters given as a table follow the general formula", {
  lambda <- c(0.9, 0.5)
  tau <- rbind(c(-0.8, 0.1, 1.0), c(0.2, 0.9, 1.6))
  nu <- c(0.3, -0.1)
  psi <- 0.6
  kappa <- 0.25
  tab <- data.frame(item = c("u", "v"), lambda = lambda, nu = nu,
                    tau1 = tau[, 1], tau2 = tau[, 2], tau3 = tau[, 3])
  s <- lambda * sqrt(psi)
  b <- (tau - nu - lambda * kappa) / s

  delta <- itempars("cfa_delta", cbind(tab, scale = c(0.9, 1.2)),
                    lv_mean = kappa, lv_var = psi)
  resid <- 1 / c(0.9, 1.2)^2 - lambda^2 * psi
  expect_equal(unname(coef(delta)[, "a"]), s / sqrt(resid))
  expect_equal(unname(coef(delta)[, c("b1", "b2", "b3")]), b)

  theta <- itempars("cfa_theta", cbind(tab, theta = c(1, 0.7)),
                    lv_mean = kappa, lv_var = psi)
  expect_equal(unname(coef(theta)[, "a"]), s / sqrt(c(1, 0.7)))
  expect_equal(unname(coef(theta)[, c("b1", "b2", "b3")]), b)
  expect_equal(theta$link, "probit")

  # the reduced form with unit variance, no intercepts and unit scales
  simple <- itempars("cfa_delta", tab[, c("item", "lambda", "tau1", "tau2",
                                          "tau3")])
  expect_equal(unname(coef(simple)[, "a"]), lambda / sqrt(1 - lambda^2))
  expect_equal(unname(coef(simple)[, "b1"]), tau[, 1] / lambda)

  expect_error(itempars("cfa_delta", cbind(tab, scale = c(0.9, 3)),
                        lv_var = 2), "residual variance")
})

test_that("cumulative category probabilities keep their precision in the tails", {
  # P(X = 1) = F(z_1) - F(z_2) with both terms next to 1: the difference of
  # the complements is used instead
  ip <- itempars("grm", data.frame(a = 2, b1 = -1, b2 = 0, b3 = 1),
                 link = "probit")
  p <- .item_probs(ip, 6)[[1]][1, ]
  expect_equal(unname(p[2]), stats::pnorm(-12) - stats::pnorm(-14),
               tolerance = 1e-10)
  expect_equal(unname(p[1]), stats::pnorm(-14), tolerance = 1e-10)
  expect_true(all(p > 0))
  expect_equal(sum(p), 1)
  lg <- .item_probs(itempars("grm", data.frame(a = 2, b1 = -1, b2 = 0,
                                               b3 = 1)), 25)[[1]][1, ]
  expect_equal(unname(lg[2]), stats::plogis(-50) - stats::plogis(-52),
               tolerance = 1e-10)
})
