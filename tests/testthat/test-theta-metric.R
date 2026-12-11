# theta_metric = "model": locations for the latent variable as identified.

make_vcov <- function(nm, seed = 1) {
  set.seed(seed)
  a <- matrix(stats::rnorm(length(nm)^2, sd = 0.05), length(nm))
  v <- crossprod(a) + diag(0.002, length(nm))
  dimnames(v) <- list(nm, nm)
  v
}

test_that("in the model metric an ordinal factor model is located at (tau - nu) / lambda", {
  # eta = kappa + sqrt(psi) theta, so kappa + sqrt(psi) b_k = (tau_k - nu) /
  # lambda: the mean and the variance of the factor cancel
  lambda <- 0.8
  tau <- c(-0.9, 0.2, 1.1)
  psi <- 1.4
  kappa <- 0.3
  nm <- c("lv_mean", "lv_var", "y.lambda", paste0("y.tau", 1:3))
  v <- make_vcov(nm, seed = 21)
  ip <- itempars("cfa_delta", data.frame(item = "y", lambda = lambda,
                                         tau1 = tau[1], tau2 = tau[2],
                                         tau3 = tau[3], scale = 0.7),
                 lv_mean = kappa, lv_var = psi, vcov = v)
  std <- as.data.frame(item_locations(ip))
  mod <- as.data.frame(item_locations(ip, theta_metric = "model"))
  expect_equal(mod$estimate, kappa + sqrt(psi) * std$estimate)
  li_mean <- mod[mod$index == "li_mean", ]
  expect_equal(li_mean$estimate, mean(tau) / lambda)
  # gradient over lambda and the thresholds only
  g <- c(0, 0, -mean(tau) / lambda^2, rep(1 / (3 * lambda), 3))
  expect_equal(li_mean$se, sqrt(drop(g %*% v %*% g)), tolerance = 1e-8)
  rk <- mod[mod$index == "raykov_pusic", ]
  g <- c(0, 0, -(tau[1] + tau[3]) / (2 * lambda^2), 1 / (2 * lambda), 0,
         1 / (2 * lambda))
  expect_equal(rk$estimate, (tau[1] + tau[3]) / (2 * lambda))
  expect_equal(rk$se, sqrt(drop(g %*% v %*% g)), tolerance = 1e-8)
  # the standardized location does depend on psi and kappa
  expect_false(isTRUE(all.equal(mod$se, std$se)))
  expect_output(print(item_locations(ip, theta_metric = "model")),
                "as identified in the model")
  expect_equal(item_locations(ip, theta_metric = "model")$metric, "model")
})

test_that("in the model metric the linear index is (c - nu) / lambda", {
  nm <- c("lv_mean", "lv_var", "x.lambda", "x.nu")
  v <- make_vcov(nm, seed = 22)
  ip <- itempars("linear", data.frame(item = "x", lambda = 0.9, nu = 5.2,
                                      min = 1, max = 7),
                 lv_mean = -0.2, lv_var = 1.3, vcov = v)
  mod <- as.data.frame(item_locations(ip, theta_metric = "model"))
  expect_equal(mod$estimate, (4 - 5.2) / 0.9)
  g <- c(0, 0, -(4 - 5.2) / 0.9^2, -1 / 0.9)
  expect_equal(mod$se, sqrt(drop(g %*% v %*% g)), tolerance = 1e-8)
})

test_that("for IRT parameters the model metric is the calibration metric", {
  b <- c(-1.5, -0.2, 0.3, 1.9)
  nm <- c("lv_mean", "lv_var", "i.a", paste0("i.b", 1:4))
  v <- make_vcov(nm, seed = 23)
  pars <- data.frame(item = "i", a = 1.2,
                     t(stats::setNames(b, paste0("b", 1:4))))
  ip <- itempars("grm", pars, lv_mean = 0.5, lv_var = 4, vcov = v)
  mod <- as.data.frame(item_locations(ip, theta_metric = "model"))
  std <- as.data.frame(item_locations(ip))
  expect_equal(mod$estimate[mod$index == "li_mean"], mean(b))
  expect_equal(mod$estimate[mod$index == "raykov_pusic"], (b[1] + b[4]) / 2)
  expect_equal(std$estimate[std$index == "li_mean"], (mean(b) - 0.5) / 2)
  # the thresholds themselves: no contribution of the latent mean or variance
  vb <- v[4:7, 4:7]
  expect_equal(mod$se[mod$index == "li_mean"], sqrt(sum(vb) / 16),
               tolerance = 1e-8)
  # li_irf is found numerically; its model-metric standard error agrees with
  # the gradient of the transformed location taken by brute force
  est <- function(par) {
    y <- ip
    y$par <- par
    as.data.frame(item_locations(y, "li_irf", theta_metric = "model",
                                 se = "none"))$estimate
  }
  h <- 1e-5
  g <- vapply(seq_along(ip$par), function(i) {
    up <- down <- ip$par
    up[i] <- up[i] + h
    down[i] <- down[i] - h
    (est(up) - est(down)) / (2 * h)
  }, numeric(1))
  expect_equal(mod$se[mod$index == "li_irf"],
               sqrt(drop(g %*% ip$vcov %*% g)), tolerance = 1e-5)
  # with mean 0 and variance 1 both metrics coincide
  unit <- itempars("grm", pars, vcov = v[3:7, 3:7])
  expect_equal(as.data.frame(item_locations(unit, theta_metric = "model")),
               as.data.frame(item_locations(unit)))
  expect_error(item_locations(unit, theta_metric = "raw"),
               "must be \"standardized\" or \"model\"")
})

skip_if_not_installed("lavaan")

test_that("the model metric depends on the identification and agrees with lavaan", {
  set.seed(20261215)
  n <- 1500
  lambda <- c(0.8, 0.7, 0.6, 0.75)
  cuts <- list(c(-1.2, -0.3, 0.6), c(-0.8, 0.1, 1.0), c(-1.5, -0.6, 0.2),
               c(-0.4, 0.4, 1.3))
  eta <- stats::rnorm(n)
  d <- as.data.frame(lapply(seq_along(lambda), function(j) {
    y <- lambda[j] * eta + stats::rnorm(n, sd = sqrt(1 - lambda[j]^2))
    as.integer(cut(y, c(-Inf, cuts[[j]], Inf)))
  }))
  names(d) <- paste0("y", 1:4)
  # marker identification, with lavaan's delta method for (t1 + t3) / (2 l)
  marker <- lavaan::cfa(paste(
    "f =~ y1 + l2 * y2 + y3 + y4",
    "y2 | t21 * t1 + t22 * t2 + t23 * t3",
    "mid := (t21 + t23) / (2 * l2)",
    sep = "\n"
  ), data = d, ordered = TRUE)
  pe <- lavaan::parameterEstimates(marker)
  def <- pe[pe$op == ":=", ]
  mod <- as.data.frame(item_locations(as_itempars(marker), "raykov_pusic",
                                      theta_metric = "model"))
  expect_equal(mod$estimate[2], def$est, tolerance = 1e-8)
  expect_equal(mod$se[2], def$se, tolerance = 1e-6)

  fixed <- lavaan::cfa("f =~ y1 + y2 + y3 + y4", data = d, ordered = TRUE,
                       std.lv = TRUE)
  ip_fixed <- as_itempars(fixed)
  # with a fixed variance the two metrics are the same
  expect_equal(as.data.frame(item_locations(ip_fixed, theta_metric = "model")),
               as.data.frame(item_locations(ip_fixed)))
  # under the marker identification they are not, and the model metric is
  # the standardized one times the factor standard deviation
  std <- as.data.frame(item_locations(as_itempars(marker), "raykov_pusic"))
  psi <- pe$est[pe$op == "~~" & pe$lhs == "f"]
  expect_gt(abs(psi - 1), 0.1)
  expect_equal(mod$estimate, sqrt(psi) * std$estimate, tolerance = 1e-8)
  expect_equal(std$estimate,
               as.data.frame(item_locations(ip_fixed, "raykov_pusic"))$estimate,
               tolerance = 1e-3)
})
