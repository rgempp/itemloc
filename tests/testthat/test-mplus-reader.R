# The reader of Mplus output is tested in two ways. First, with objects built
# here with the elements of MplusAutomation::readModels() that the reader
# uses, so that every model it reads is covered wherever the tests run.
# Second, with real output of Mplus 9 kept in fixtures/mplus/ (inputs and data
# in dev/mplus/), read with MplusAutomation itself.

# An object with the elements of readModels() that as_itempars() uses.
# `pars` has the columns paramHeader, param, est and number (the number of the
# parameter in TECH1, 0 if fixed); `v` is the covariance matrix of the free
# parameters. As in the real object, only the lower triangle is kept.
fake_mplus <- function(pars, v = NULL, estimator = "WLSMV",
                       summary_lines = character(0)) {
  spec <- list()
  put <- function(name, row, col, number) {
    m <- spec[[name]]
    rows <- union(rownames(m), row)
    cols <- union(colnames(m), col)
    new <- matrix(0, length(rows), length(cols), dimnames = list(rows, cols))
    if (!is.null(m)) {
      new[rownames(m), colnames(m)] <- m
    }
    new[row, col] <- number
    spec[[name]] <<- new
  }
  for (i in seq_len(nrow(pars))) {
    h <- pars$paramHeader[i]
    p <- pars$param[i]
    n <- pars$number[i]
    if (grepl("\\.BY$", h)) {
      put("lambda", p, sub("\\.BY$", "", h), n)
    } else {
      switch(h,
             Thresholds = put("tau", "1", p, n),
             Intercepts = put("nu", "1", p, n),
             Means = put("alpha", "1", p, n),
             Variances = put("psi", p, p, n),
             Residual.Variances = put("theta", p, p, n),
             Scales = put("delta", "1", p, n))
    }
  }
  out <- list(
    parameters = list(unstandardized = pars[, c("paramHeader", "param",
                                                "est")]),
    summaries = data.frame(Estimator = estimator, NGroups = 1L,
                           stringsAsFactors = FALSE),
    output = c("SUMMARY OF ANALYSIS", summary_lines)
  )
  if (!is.null(v)) {
    v[upper.tri(v)] <- NA_real_
    dimnames(v) <- list(seq_len(nrow(v)), seq_len(nrow(v)))
    out$tech1 <- list(parameterSpecification = spec)
    out$tech3 <- list(paramCov = v)
  }
  class(out) <- c("mplus.model", "list")
  out
}
random_v <- function(n, seed = 1) {
  set.seed(seed)
  a <- matrix(stats::rnorm(n^2, sd = 0.05), n)
  crossprod(a) + diag(0.002, n)
}
row_of <- function(header, param, est, number) {
  data.frame(paramHeader = header, param = param, est = est, number = number,
             stringsAsFactors = FALSE)
}
se_of <- function(loc) as.data.frame(loc)$se

# Two ordinal items with three categories, variance of the factor fixed.
ordinal_pars <- function(fix_variance = TRUE) {
  rbind(
    row_of("F.BY", c("Y1", "Y2"), c(0.8, 0.6), if (fix_variance) 5:6 else c(0L, 5L)),
    row_of("Thresholds", c("Y1$1", "Y1$2", "Y2$1", "Y2$2"),
           c(-0.5, 0.7, -0.2, 0.9), 1:4),
    row_of("Variances", "F", if (fix_variance) 1 else 0.9,
           if (fix_variance) 0L else 6L)
  )
}

test_that("an ordinal factor model under the delta parameterization is read", {
  v <- random_v(6)
  x <- fake_mplus(ordinal_pars(), v,
                  summary_lines = c("Parameterization       DELTA",
                                    "Link                  PROBIT"))
  ip <- as_itempars(x)
  expect_equal(c(ip$model, ip$family, ip$link, ip$source),
               c("cfa_delta", "cumulative", "probit", "mplus"))
  expect_equal(ip$items$item, c("Y1", "Y2"))
  expect_equal(ip$items$ncat, c(3L, 3L))
  # b = tau / lambda and a = lambda / sqrt(1 - lambda^2)
  cf <- coef(ip)
  expect_equal(unname(cf["Y1", c("a", "b1", "b2")]),
               c(0.8 / 0.6, -0.5 / 0.8, 0.7 / 0.8), tolerance = 1e-10)
  # delta method by hand for b_11 = tau_11 / lambda_1 (numbers 1 and 5)
  g <- c(1 / 0.8, 0.5 / 0.8^2)
  d <- as.data.frame(category_locations(ip, type = "parameter"))
  expect_equal(d$se[1], sqrt(drop(g %*% v[c(1, 5), c(1, 5)] %*% g)),
               tolerance = 1e-6)
})

test_that("the theta parameterization and a marker loading are read", {
  v <- random_v(6, seed = 2)
  x <- fake_mplus(ordinal_pars(fix_variance = FALSE), v,
                  summary_lines = c("Parameterization       THETA",
                                    "Link                  PROBIT"))
  ip <- as_itempars(x)
  expect_equal(ip$model, "cfa_theta")
  # residual variance 1: a = lambda sqrt(psi), b = tau / (lambda sqrt(psi))
  cf <- coef(ip)
  expect_equal(unname(cf["Y2", c("a", "b1", "b2")]),
               c(0.6 * sqrt(0.9), -0.2 / (0.6 * sqrt(0.9)),
                 0.9 / (0.6 * sqrt(0.9))), tolerance = 1e-10)
  # b_21 depends on tau_21 (3), lambda_2 (5) and psi (6)
  s <- 0.6 * sqrt(0.9)
  g <- c(1 / s, 0.2 / (0.6 * s), 0.2 / (2 * 0.9 * s))
  d <- as.data.frame(category_locations(ip, type = "parameter"))
  expect_equal(d$se[d$item == "Y2"][1],
               sqrt(drop(g %*% v[c(3, 5, 6), c(3, 5, 6)] %*% g)),
               tolerance = 1e-6)
  # the fixed loading of the marker has no variance
  expect_equal(unname(diag(ip$vcov)[["F=~Y1"]]), 0)
})

test_that("a graded response model estimated by maximum likelihood is read", {
  # Mplus: P(X >= k | eta) = F(lambda eta - tau_k)
  v <- random_v(6, seed = 3)
  theta <- c(-1.5, 0, 0.4, 2)
  for (link in c("LOGIT", "PROBIT")) {
    x <- fake_mplus(ordinal_pars(), v, estimator = "MLR",
                    summary_lines = paste("Link                  ", link))
    ip <- as_itempars(x)
    expect_equal(c(ip$model, ip$family, ip$link, ip$source),
                 c("grm", "cumulative", tolower(link), "mplus"))
    cdf <- if (link == "LOGIT") stats::plogis else stats::pnorm
    p <- .item_probs(ip, theta)[[1]]
    expect_equal(unname(p[, 2] + p[, 3]), cdf(0.8 * theta + 0.5),
                 tolerance = 1e-10, info = link)
    expect_equal(unname(p[, 3]), cdf(0.8 * theta - 0.7), tolerance = 1e-10,
                 info = link)
    # b_11 = tau_11 / lambda_1: the same gradient as in the factor model
    g <- c(1 / 0.8, 0.5 / 0.8^2)
    d <- as.data.frame(category_locations(ip, type = "parameter"))
    expect_equal(d$estimate[1], -0.5 / 0.8, tolerance = 1e-10)
    expect_equal(d$se[1], sqrt(drop(g %*% v[c(1, 5), c(1, 5)] %*% g)),
                 tolerance = 1e-6, info = link)
  }
  # without the lines of the summary, the logit link of Mplus is assumed
  expect_equal(as_itempars(fake_mplus(ordinal_pars(), v,
                                      estimator = "ML"))$link, "logit")
  # a marker loading and an estimated variance of the factor
  x <- fake_mplus(ordinal_pars(fix_variance = FALSE), v, estimator = "ML")
  cf <- coef(as_itempars(x))
  expect_equal(unname(cf["Y2", c("a", "b1")]),
               c(0.6 * sqrt(0.9), -0.2 / (0.6 * sqrt(0.9))),
               tolerance = 1e-10)
})

linear_pars <- function() {
  rbind(
    row_of("F.BY", c("X1", "X2"), c(1, 0.7), c(0L, 1L)),
    row_of("Intercepts", c("X1", "X2"), c(0, 1.1), c(0L, 2L)),
    row_of("Means", "F", 2.9, 3L),
    row_of("Variances", "F", 0.6, 4L),
    row_of("Residual.Variances", c("X1", "X2"), c(0.5, 0.8), 5:6)
  )
}

test_that("a linear factor model with a free factor mean is read", {
  v <- random_v(6, seed = 4)
  x <- fake_mplus(linear_pars(), v, estimator = "MLR")
  expect_error(as_itempars(x), "limits of the response format")
  ip <- as_itempars(x, limits = c(1, 5))
  expect_equal(c(ip$model, ip$family, ip$source),
               c("linear", "linear", "mplus"))
  # Ferrando: b = (c - nu - lambda kappa) / (lambda sqrt(psi)), c = 3
  loc <- as.data.frame(item_locations(ip))
  expect_equal(loc$estimate,
               c((3 - 0 - 2.9) / sqrt(0.6),
                 (3 - 1.1 - 0.7 * 2.9) / (0.7 * sqrt(0.6))),
               tolerance = 1e-10)
  # item X2: lambda (1), nu (2), kappa (3), psi (4)
  s <- 0.7 * sqrt(0.6)
  b <- (3 - 1.1 - 0.7 * 2.9) / s
  g <- c(-(3 - 1.1) / (0.7 * s), -1 / s, -1 / sqrt(0.6), -b / (2 * 0.6))
  expect_equal(loc$se[2], sqrt(drop(g %*% v[1:4, 1:4] %*% g)),
               tolerance = 1e-6)
  # the same model on transformed scores is the continuous response model
  crm <- as_itempars(x, family = "crm")
  expect_equal(crm$model, "crm")
  expect_equal(as.data.frame(item_locations(crm))$estimate[2],
               -(1.1 + 0.7 * 2.9) / s, tolerance = 1e-10)
})

test_that("parameters held equal in Mplus share their covariances", {
  pars <- ordinal_pars()
  pars$number[pars$paramHeader == "F.BY"] <- 5L
  pars$est[pars$paramHeader == "F.BY"] <- 0.7
  v <- random_v(5, seed = 5)
  ip <- as_itempars(fake_mplus(pars, v,
                               summary_lines = "Parameterization   DELTA"))
  expect_equal(ip$vcov["F=~Y1", "F=~Y2"], v[5, 5])
  expect_equal(ip$vcov["F=~Y1", "F=~Y1"], v[5, 5])
})

test_that("without TECH1 and TECH3 there are no standard errors", {
  x <- fake_mplus(ordinal_pars(),
                  summary_lines = "Parameterization   DELTA")
  expect_message(ip <- as_itempars(x), "OUTPUT: TECH1 TECH3;")
  expect_null(ip$vcov)
  expect_equal(unname(coef(ip)["Y1", "b1"]), -0.5 / 0.8, tolerance = 1e-10)
})

test_that("output that is not read is rejected with a reason", {
  x <- fake_mplus(ordinal_pars(), random_v(6))
  expect_error(as_itempars(x, family = "grm"), "`family` must be NULL")
  expect_error(as_itempars(x, limits = c(1, 3)), "only used by the linear")
  two <- x
  two$summaries$NGroups <- 2L
  expect_error(as_itempars(two), "single-group")
  bayes <- x
  bayes$summaries$Estimator <- "BAYES"
  expect_error(as_itempars(bayes), "Bayes estimator")
  reg <- x
  reg$parameters$unstandardized <- rbind(
    reg$parameters$unstandardized,
    data.frame(paramHeader = "F.ON", param = "W", est = 0.3)
  )
  expect_error(as_itempars(reg), "regressions")
  empty <- x
  empty$parameters <- list()
  expect_error(as_itempars(empty), "no unstandardized parameter estimates")
  ml <- fake_mplus(ordinal_pars(), random_v(6), estimator = "ML")
  expect_error(as_itempars(ml, family = "crm"), "continuous indicators")
})

# Real output of Mplus 9 ------------------------------------------------------

read_out <- function(file) {
  path <- test_path("fixtures", "mplus", file)
  skip_if_not(file.exists(path), paste("no Mplus output", file))
  skip_if_not_installed("MplusAutomation")
  suppressWarnings(suppressMessages(
    MplusAutomation::readModels(path, quiet = TRUE)
  ))
}
# The estimates of the output have three decimals, so the comparisons between
# programs and between identifications cannot be closer than that allows.
close_to <- function(x, y, tol_est, tol_se) {
  x <- as.data.frame(x)
  y <- as.data.frame(y)
  expect_equal(nrow(x), nrow(y))
  expect_lt(max(abs(x$estimate - y$estimate)), tol_est)
  expect_lt(max(abs(x$se - y$se)), tol_se)
}
science <- function() {
  d <- mirt::Science
  names(d) <- paste0("Y", 1:4)
  d
}

test_that("real output of an ordinal factor model is read with its covariance matrix", {
  out <- read_out("a-varianza-fija.out")
  ip <- as_itempars(out)
  expect_equal(c(ip$model, ip$source), c("cfa_delta", "mplus"))
  expect_equal(ip$items$item, paste0("Y", 1:4))
  expect_equal(ip$items$ncat, rep(4L, 4))
  # estimates printed in the output
  expect_equal(unname(ip$par[c("F=~Y1", "Y1|t1", "F~~F")]),
               c(0.515, -2.234, 1))
  # threshold 1 of Y1 has number 1 in TECH1 and its loading number 13
  cov <- out$tech3$paramCov
  v <- matrix(c(cov[1, 1], cov[13, 1], cov[13, 1], cov[13, 13]), 2)
  g <- c(1 / 0.515, 2.234 / 0.515^2)
  d <- as.data.frame(category_locations(ip, type = "parameter"))
  expect_equal(d$estimate[1], -2.234 / 0.515, tolerance = 1e-10)
  expect_equal(d$se[1], sqrt(drop(g %*% v %*% g)), tolerance = 1e-6)
  for (loc in list(item_locations(ip), rp_locations(ip),
                   category_locations(ip))) {
    se <- se_of(loc)
    expect_true(all(is.finite(se)) && all(se > 0))
  }
})

test_that("locations from Mplus do not depend on the identification", {
  fixed <- as_itempars(read_out("a-varianza-fija.out"))
  # effects coding written in MODEL CONSTRAINT: TECH3 has the 17 parameters
  # and is singular in the direction of the constraint
  coded <- as_itempars(read_out("b-effects-coding.out"))
  expect_equal(unname(coded$par[["F~~F"]]), 0.345)
  expect_gt(coded$vcov["F~~F", "F~~F"], 0)
  close_to(item_locations(fixed), item_locations(coded), 5e-3, 2e-3)
  close_to(rp_locations(fixed), rp_locations(coded), 5e-3, 2e-3)
  close_to(category_locations(fixed), category_locations(coded), 5e-3, 2e-3)
})

test_that("locations and standard errors from Mplus agree with lavaan", {
  skip_if_not_installed("lavaan")
  skip_if_not_installed("mirt")
  from_mplus <- as_itempars(read_out("a-varianza-fija.out"))
  # From version 0.7-3, lavaan uses the observed information in the bread of
  # the sandwich with categorical data; Mplus reports the classical standard
  # errors (dev/04-etapa4.md).
  args <- list(model = "F =~ Y1 + Y2 + Y3 + Y4", data = science(),
               ordered = TRUE, std.lv = TRUE)
  if (utils::packageVersion("lavaan") >= "0.7.3") {
    args$information_bread <- "expected"
  }
  from_lavaan <- as_itempars(do.call(lavaan::cfa, args))
  close_to(item_locations(from_mplus), item_locations(from_lavaan),
           5e-3, 2e-3)
  close_to(rp_locations(from_mplus), rp_locations(from_lavaan), 5e-3, 2e-3)
  close_to(category_locations(from_mplus), category_locations(from_lavaan),
           5e-3, 2e-3)
})

test_that("the theta parameterization with a marker loading gives the same locations", {
  delta <- as_itempars(read_out("a-varianza-fija.out"))
  theta <- as_itempars(read_out("e-theta-marker.out"))
  expect_equal(theta$model, "cfa_theta")
  # a fixed marker loading and a free variance of the factor
  expect_equal(unname(theta$par[["F=~Y1"]]), 1)
  expect_gt(theta$vcov["F~~F", "F~~F"], 0)
  close_to(item_locations(delta), item_locations(theta), 2e-2, 1e-2)
  close_to(rp_locations(delta), rp_locations(theta), 2e-2, 1e-2)
})

test_that("a graded response model of Mplus agrees with the one of mirt", {
  skip_if_not_installed("mirt")
  from_mplus <- as_itempars(read_out("c-grm-ml-logit.out"))
  expect_equal(c(from_mplus$model, from_mplus$link), c("grm", "logit"))
  mod <- mirt::mirt(science(), 1, itemtype = "graded", SE = TRUE,
                    verbose = FALSE)
  from_mirt <- as_itempars(mod)
  # Two maximum likelihood estimates with different numerical integration and
  # different estimators of the covariance matrix: the estimates are compared
  # in absolute terms and the standard errors in relative terms.
  for (f in list(item_locations, rp_locations)) {
    x <- as.data.frame(f(from_mplus))
    y <- as.data.frame(f(from_mirt))
    # observed with Mplus 9 and mirt 1.48: 0.012 and 0.5 %
    expect_lt(max(abs(x$estimate - y$estimate)), 0.05)
    expect_lt(max(abs(x$se / y$se - 1)), 0.05)
  }

  probit <- as_itempars(read_out("d-grm-ml-probit.out"))
  expect_equal(c(probit$model, probit$link), c("grm", "probit"))
  se <- se_of(item_locations(probit))
  expect_true(all(is.finite(se)) && all(se > 0))
  # the logistic and the normal ogive models locate the thresholds alike
  both <- cbind(as.data.frame(category_locations(from_mplus, "parameter")),
                probit = as.data.frame(
                  category_locations(probit, "parameter")
                )$estimate)
  expect_gt(stats::cor(both$estimate, both$probit), 0.99)
})

test_that("a linear factor model of Mplus agrees with the one of lavaan", {
  skip_if_not_installed("lavaan")
  skip_if_not_installed("mirt")
  from_mplus <- as_itempars(read_out("g-linear-marker-mean.out"),
                            limits = c(1, 4))
  expect_equal(from_mplus$model, "linear")
  # the mean of the factor is a parameter of this model
  expect_gt(from_mplus$vcov["F~1", "F~1"], 0)
  fit <- lavaan::cfa("F =~ Y1 + Y2 + Y3 + Y4", data = science(),
                     std.lv = TRUE, meanstructure = TRUE, estimator = "MLR")
  from_lavaan <- as_itempars(fit, limits = c(1, 4))
  close_to(item_locations(from_mplus), item_locations(from_lavaan),
           2e-2, 2e-2)
})
