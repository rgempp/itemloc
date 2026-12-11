test_that("crm_transform() applies the logit transformation", {
  x <- c(10, 50, 99.5)
  expect_equal(crm_transform(x, min = 0, max = 100), log(x / (100 - x)))
  expect_equal(crm_transform(50, 0, 100), 0)
  # limits other than 0
  y <- c(1.5, 4, 6.9)
  expect_equal(crm_transform(y, min = 1, max = 7), log((y - 1) / (7 - y)))
  # the inverse recovers the scores
  z <- crm_transform(y, 1, 7)
  expect_equal(1 + 6 * stats::plogis(z), y)

  d <- data.frame(v1 = c(12, 55, NA, 97), v2 = c(3, 4.1, 6.6, 9))
  out <- crm_transform(d, min = c(0, 0), max = c(100, 10))
  expect_s3_class(out, "data.frame")
  expect_named(out, c("v1", "v2"))
  expect_equal(out$v1, log(d$v1 / (100 - d$v1)))
  expect_equal(out$v2, log(d$v2 / (10 - d$v2)))
  expect_true(is.na(out$v1[3]))

  m <- as.matrix(d)
  expect_equal(crm_transform(m, c(0, 0), c(100, 10)), as.matrix(out))
  expect_equal(crm_transform(c(a = 20, b = 80), 0, 100),
               c(a = log(0.25), b = log(4)))
})

test_that("crm_transform() does not adjust the limits unless asked", {
  d <- data.frame(v1 = c(0, 55, 80, 100), v2 = c(30, 41, 66, 100))
  expect_error(crm_transform(d, 0, 100), "Column v1 has 2 scores at the limits")
  out <- crm_transform(d, 0, 100, adjust = 0.01)
  expect_equal(out$v1, log(c(0.01, 55, 80, 99.99) /
                             (100 - c(0.01, 55, 80, 99.99))))
  expect_equal(out$v2[4], log(99.99 / 0.01))
  # scores inside the limits are not touched by `adjust`
  expect_equal(out$v1[2:3], crm_transform(c(55, 80), 0, 100))

  expect_error(crm_transform(c(5, 101), 0, 100), "outside the limits")
  expect_error(crm_transform(c(5, 101), 0, 100, adjust = 0.5),
               "outside the limits")
  expect_error(crm_transform(d, 0, 100, adjust = 0), "single positive number")
  expect_error(crm_transform(d, 0, 100, adjust = 60), "single positive number")
  expect_error(crm_transform(d, 100, 0), "must be below")
  expect_error(crm_transform(d, c(0, 0, 0), 100), "one number per column")
  expect_error(crm_transform(d, 0), "are needed")
  expect_error(crm_transform("a", 0, 1), "numeric vector, matrix or data frame")
  expect_error(crm_transform(data.frame(a = "x"), 0, 1), "must be numeric")
})

test_that("itempars(\"crm\") accepts both parameterizations", {
  a <- c(1.5, 0.8)
  b <- c(-0.3, 0.6)
  alpha <- c(1.1, 0.9)
  ip <- itempars("crm", data.frame(item = c("c1", "c2"), a = a, b = b,
                                   alpha = alpha))
  expect_equal(ip$family, "crm")
  expect_equal(unname(coef(ip)), unname(cbind(a, b, alpha)))
  expect_equal(colnames(coef(ip)), c("a", "b", "alpha"))
  loc <- item_locations(ip)
  expect_equal(colnames(coef(loc)), "crm")
  expect_equal(unname(coef(loc)[, 1]), b)
  expect_error(item_locations(ip, index = "ferrando"),
               "Available for this model: crm")

  # Z | theta ~ N(alpha (theta - b), alpha^2 / a^2): linear factor model with
  # loading alpha, intercept -alpha b and residual variance (alpha / a)^2
  fa <- itempars("crm", data.frame(item = c("c1", "c2"), lambda = alpha,
                                   nu = -alpha * b, theta = (alpha / a)^2))
  expect_equal(coef(fa), coef(ip))

  # latent variable with mean mu and variance sigma^2 in the calibration
  sh <- itempars("crm", data.frame(item = c("c1", "c2"), a = a, b = b,
                                   alpha = alpha), lv_mean = 0.5, lv_var = 4)
  expect_equal(unname(coef(sh)), unname(cbind(a * 2, (b - 0.5) / 2, alpha * 2)))
  fa_sh <- itempars("crm", data.frame(item = c("c1", "c2"), lambda = alpha,
                                      nu = -alpha * b, theta = (alpha / a)^2),
                    lv_mean = 0.5, lv_var = 4)
  expect_equal(coef(fa_sh), coef(sh))

  expect_error(itempars("crm", data.frame(a = 1, b = 0)), "scaling parameter")
  expect_error(itempars("crm", data.frame(lambda = 1, nu = 0)),
               "residual variance")
  expect_error(itempars("crm", data.frame(lambda = 1, nu = 0, theta = -1)),
               "must be positive")
  expect_error(itempars("crm", data.frame(a = 1, b = 0, alpha = 1, lambda = 1)),
               "not both")
  expect_output(print(ip), "continuous and bounded")
})

skip_if_not_installed("lavaan")

# Scores from the continuous response model as defined by Wang and Zeng
# (1998): Z = ln(X / (k - X)) is normal given theta with mean
# alpha (theta - b) and standard deviation alpha / a.
crm_true <- function() {
  list(a = c(0.8, 1.2, 1.6, 1.0, 2.0),
       b = c(-1.0, -0.4, 0.0, 0.5, 1.0),
       alpha = c(1.0, 0.8, 1.4, 0.9, 1.2),
       max = c(30, 30, 100, 100, 10))
}
simulate_crm <- function(n = 4000, seed = 20261212) {
  set.seed(seed)
  tp <- crm_true()
  theta <- stats::rnorm(n)
  d <- lapply(seq_along(tp$a), function(j) {
    z <- stats::rnorm(n, tp$alpha[j] * (theta - tp$b[j]), tp$alpha[j] / tp$a[j])
    tp$max[j] * stats::plogis(z)
  })
  names(d) <- paste0("v", seq_along(tp$a))
  as.data.frame(d)
}
crm_model <- "f =~ v1 + v2 + v3 + v4 + v5"

test_that("a linear CFA on transformed scores recovers the CRM parameters", {
  tp <- crm_true()
  d <- simulate_crm()
  z <- crm_transform(d, min = 0, max = tp$max)
  fit <- lavaan::cfa(crm_model, data = z, std.lv = TRUE, meanstructure = TRUE)
  ip <- as_itempars(fit, family = "crm")
  expect_equal(ip$model, "crm")
  cf <- coef(ip)

  # exact relation with the factor-analytic parameters
  pe <- lavaan::parameterEstimates(fit)
  lam <- pe$est[pe$op == "=~"]
  nu <- pe$est[pe$op == "~1" & pe$lhs %in% names(d)]
  res <- pe$est[pe$op == "~~" & pe$lhs %in% names(d)]
  expect_equal(unname(cf[, "alpha"]), lam, tolerance = 1e-10)
  expect_equal(unname(cf[, "b"]), -nu / lam, tolerance = 1e-10)
  expect_equal(unname(cf[, "a"]), lam / sqrt(res), tolerance = 1e-10)

  # recovery of the generating parameters
  expect_equal(unname(cf[, "b"]), tp$b, tolerance = 0.08)
  expect_equal(unname(cf[, "alpha"]), tp$alpha, tolerance = 0.08)
  expect_equal(unname(cf[, "a"]), tp$a, tolerance = 0.12)
  expect_equal(unname(coef(item_locations(ip))[, "crm"]), unname(cf[, "b"]))

  # invariant to the identification
  marker <- lavaan::cfa(crm_model, data = z, meanstructure = TRUE)
  expect_equal(coef(as_itempars(marker, family = "crm")), cf,
               tolerance = 1e-4)

  expect_error(as_itempars(fit, family = "crm", limits = c(0, 30)),
               "not used with `family = \"crm\"`")
})

test_that("the CRM parameters are close to those of EstCRM", {
  skip_if_not_installed("EstCRM")
  env <- new.env()
  utils::data("EPIA", package = "EstCRM", envir = env)
  epia <- as.data.frame(env$EPIA)
  # the columns are named "Item 1", ..., which lavaan syntax does not accept
  names(epia) <- paste0("v", seq_along(epia))
  k <- ncol(epia)
  # EstCRMitem() itself warns "NaNs produced" on these data
  ref <- suppressWarnings(
    EstCRM::EstCRMitem(epia, max.item = rep(112, k), min.item = rep(0, k),
                       max.EMCycle = 2000, converge = 1e-6)
  )$param
  # EstCRM moves the scores at the limits by 0.01 before transforming them
  z <- crm_transform(epia, min = 0, max = 112, adjust = 0.01)
  fit <- lavaan::cfa(paste("f =~", paste(names(z), collapse = " + ")),
                     data = z, std.lv = TRUE, meanstructure = TRUE)
  cf <- coef(as_itempars(fit, family = "crm"))
  # same model, different estimation algorithms: closeness, not identity
  expect_equal(unname(cf[, "b"]), unname(ref[, 2]), tolerance = 0.05)
  expect_equal(unname(cf[, "a"]), unname(ref[, 1]), tolerance = 0.05)
  expect_equal(unname(cf[, "alpha"]), unname(ref[, 3]), tolerance = 0.05)
})
