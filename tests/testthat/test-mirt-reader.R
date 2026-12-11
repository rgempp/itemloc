skip_if_not_installed("mirt")

# The reader is checked against mirt itself: the category probabilities of
# mirt::probtrace() for the item parameters, and the delta method written out
# here from mirt::vcov() for the standard errors. The standard errors that
# mirt reports for IRT parameters are not used as a reference (see
# test-parity-mirt.R).
mirt_probs <- function(mod, theta, items = NULL) {
  if (is.null(items)) {
    items <- seq_len(mirt::extract.mirt(mod, "nitems"))
  }
  lapply(items, function(i) {
    unname(mirt::probtrace(mirt::extract.item(mod, i), matrix(theta)))
  })
}
our_probs <- function(ip, theta) {
  unname(lapply(.item_probs(ip, theta), unname))
}
# Covariance matrix of mirt with one name per parameter number.
mirt_v <- function(mod) {
  v <- mirt::vcov(mod)
  list(v = v, row = function(parnum) {
    hit <- vapply(strsplit(rownames(v), ".", fixed = TRUE), function(p) {
      as.character(parnum) %in% p[-1L]
    }, logical(1))
    which(hit)
  })
}
parnum <- function(mod, item, name) {
  val <- mirt::mod2values(mod)
  val$parnum[val$item == item & val$name == name]
}
value <- function(mod, item, name) {
  val <- mirt::mod2values(mod)
  val$value[val$item == item & val$name == name]
}
se_of <- function(loc) as.data.frame(loc)$se
theta <- c(-2.5, -1, 0, 0.8, 2)
# The fits are only a source of parameters to read: a warning of mirt about
# the convergence of one of them does not concern the reader.
quiet_mirt <- function(...) suppressWarnings(mirt::mirt(...))

dich_data <- function() {
  set.seed(11)
  th <- stats::rnorm(1000)
  d <- sapply(c(-0.5, 0.2, 0.9, 0, -1), function(b) {
    as.integer(stats::runif(1000) < 0.2 + 0.8 * stats::plogis(1.5 * (th - b)))
  })
  colnames(d) <- paste0("x", 1:5)
  d
}

test_that("polytomous item types of mirt are read with the probabilities of mirt", {
  expected <- list(
    graded = c("grm", "cumulative"), gpcm = c("gpcm", "adjacent"),
    sequential = c("sequential", "sequential"), grsm = c("grsm", "cumulative"),
    rsm = c("rsm", "adjacent"), Rasch = c("pcm", "adjacent"),
    Tutz = c("sequential", "sequential"), gpcmIRT = c("gpcm", "adjacent")
  )
  for (type in names(expected)) {
    mod <- quiet_mirt(mirt::Science, 1, itemtype = type, verbose = FALSE)
    expect_message(ip <- as_itempars(mod), NA)
    expect_s3_class(ip, "itempars")
    expect_equal(c(ip$model, ip$family), expected[[type]], info = type)
    expect_equal(ip$source, "mirt")
    expect_equal(ip$items$item, colnames(mirt::Science))
    expect_equal(ip$items$ncat, rep(4L, 4))
    # itemloc works with the standardized latent variable; mirt estimates the
    # latent variance in the Rasch-type models
    psi <- mirt::coef(mod, simplify = TRUE)$cov[1, 1]
    expect_equal(ip$par[["lv_var"]], psi)
    expect_equal(our_probs(ip, theta / sqrt(psi)), mirt_probs(mod, theta),
                 tolerance = 1e-10, info = type)
    expect_null(ip$vcov)
  }
})

test_that("dichotomous item types of mirt are read with the probabilities of mirt", {
  d <- dich_data()
  types <- list("2PL", "Rasch", c("2PL", "3PL", "2PL", "2PL", "2PL"))
  labels <- c("2pl", "1pl", "2pl+3pl")
  for (i in seq_along(types)) {
    mod <- suppressWarnings(
      quiet_mirt(d, 1, itemtype = types[[i]], verbose = FALSE, TOL = 1e-3)
    )
    ip <- as_itempars(mod)
    expect_equal(ip$model, labels[i])
    expect_equal(ip$family, "cumulative")
    expect_equal(ip$items$ncat, rep(2L, 5))
    psi <- ip$par[["lv_var"]]
    expect_equal(our_probs(ip, theta / sqrt(psi)), mirt_probs(mod, theta),
                 tolerance = 1e-10, info = labels[i])
  }
  # the lower asymptote is kept only where it is a parameter
  expect_equal(grep("\\.c$", names(ip$par), value = TRUE), "x2.c")
})

test_that("dichotomous items are read together with polytomous items of any family", {
  d <- cbind(mirt::Science, bin = as.integer(mirt::Science[, 1] > 2))
  for (type in c("graded", "gpcm", "sequential")) {
    mod <- quiet_mirt(d, 1, itemtype = c(rep(type, 4), "2PL"),
                      verbose = FALSE)
    ip <- as_itempars(mod)
    expect_equal(ip$items$ncat, c(4L, 4L, 4L, 4L, 2L))
    expect_equal(our_probs(ip, theta), mirt_probs(mod, theta),
                 tolerance = 1e-10, info = type)
  }
})

test_that("items of different families are read apart", {
  mod <- quiet_mirt(mirt::Science, 1,
                    itemtype = c("graded", "graded", "gpcm", "gpcm"),
                    verbose = FALSE)
  expect_error(as_itempars(mod), "different families of models")
  ip <- as_itempars(mod, items = c("Future", "Benefit"))
  expect_equal(ip$family, "adjacent")
  expect_equal(ip$items$item, c("Future", "Benefit"))
  expect_equal(our_probs(ip, theta), mirt_probs(mod, theta, 3:4),
               tolerance = 1e-10)
  expect_equal(as_itempars(mod, items = 1:2)$items$item, c("Comfort", "Work"))
  expect_error(as_itempars(mod, items = "zz"), "not items of the model: zz")
  expect_error(as_itempars(mod, items = 9), "positions between 1 and 4")
  expect_error(as_itempars(mod, items = c(1, 1)), "different item names")

  # an item with a lower asymptote is a cumulative item
  d <- cbind(mirt::Science, dich_data()[seq_len(nrow(mirt::Science)), 1:2])
  mod <- suppressWarnings(
    quiet_mirt(d, 1, itemtype = c(rep("gpcm", 4), "3PL", "2PL"),
               verbose = FALSE, TOL = 1e-2)
  )
  expect_error(as_itempars(mod), "different families of models")
  expect_equal(as_itempars(mod, items = 5:6)$family, "cumulative")
})

test_that("models that are not read are rejected with a reason", {
  mod <- quiet_mirt(mirt::Science, 1, verbose = FALSE)
  expect_error(as_itempars(mod, family = "crm"), "`family` is not used")
  two <- suppressWarnings(
    quiet_mirt(mirt::Science, 2, verbose = FALSE, TOL = 1e-1)
  )
  expect_error(as_itempars(two), "unidimensional")
  nominal <- quiet_mirt(mirt::Science, 1, itemtype = "nominal",
                        verbose = FALSE, TOL = 1e-2)
  expect_error(as_itempars(nominal), "this item type has no reader")
  upper <- suppressWarnings(
    quiet_mirt(dich_data(), 1, itemtype = c("2PL", "4PL", "2PL", "2PL", "2PL"),
               verbose = FALSE, TOL = 1e-2)
  )
  expect_error(as_itempars(upper), "upper asymptote")
})

test_that("without standard errors in mirt there is no covariance matrix", {
  mod <- quiet_mirt(mirt::Science, 1, verbose = FALSE)
  ip <- as_itempars(mod)
  expect_null(ip$vcov)
  expect_message(loc <- item_locations(ip), "no covariance matrix")
  expect_true(all(is.na(se_of(loc))))
})

test_that("the covariance matrix of mirt is carried to the parameters read", {
  # graded: b_k = -d_k / a; gpcm: b_k = -(d_k - d_{k-1}) / a, d_0 = 0
  for (type in c("graded", "gpcm", "sequential")) {
    mod <- quiet_mirt(mirt::Science, 1, itemtype = type, SE = TRUE,
                      verbose = FALSE)
    ip <- as_itempars(mod)
    mv <- mirt_v(mod)
    ours <- as.data.frame(category_locations(ip, type = "parameter"))
    for (item in colnames(mirt::Science)) {
      a <- value(mod, item, "a1")
      d <- vapply(paste0("d", 1:3), function(nm) value(mod, item, nm),
                  numeric(1))
      rows <- vapply(c("a1", paste0("d", 1:3)), function(nm) {
        mv$row(parnum(mod, item, nm))
      }, integer(1))
      by_hand <- vapply(1:3, function(k) {
        g <- numeric(4)
        if (type != "gpcm" || k == 1L) {
          g[1] <- d[k] / a^2
          g[k + 1L] <- -1 / a
        } else {
          g[1] <- (d[k] - d[k - 1L]) / a^2
          g[k + 1L] <- -1 / a
          g[k] <- 1 / a
        }
        sqrt(drop(g %*% mv$v[rows, rows] %*% g))
      }, numeric(1))
      expect_equal(ours$se[ours$item == item], by_hand, tolerance = 1e-6,
                   info = paste(type, item))
    }
  }
})

test_that("parameters that mirt constrains to be equal share their covariances", {
  # grsm: b_jk = -c_j - b_k, with the b_k common to the items and c_1 = 0
  mod <- quiet_mirt(mirt::Science, 1, itemtype = "grsm", SE = TRUE,
                    verbose = FALSE)
  ip <- as_itempars(mod)
  mv <- mirt_v(mod)
  expect_equal(ip$vcov["Comfort.t1", "Work.t1"],
               ip$vcov["Comfort.t1", "Comfort.t1"])
  expect_equal(ip$vcov["Comfort.b", "Comfort.b"], 0)
  ours <- as.data.frame(category_locations(ip, type = "parameter"))
  for (item in c("Comfort", "Work")) {
    rc <- mv$row(parnum(mod, item, "c"))
    by_hand <- vapply(1:3, function(k) {
      rb <- mv$row(parnum(mod, item, paste0("b", k)))
      rows <- c(rb, rc)
      g <- rep(-1, length(rows))
      sqrt(drop(g %*% mv$v[rows, rows, drop = FALSE] %*% g))
    }, numeric(1))
    expect_equal(ours$se[ours$item == item], by_hand, tolerance = 1e-6,
                 info = item)
  }

  # rsm: step_jk = b_k - c_j, with unit slope and an estimated latent
  # variance psi. In the metric of the model the step is that difference; for
  # the standardized latent variable it is divided by sqrt(psi).
  mod <- quiet_mirt(mirt::Science, 1, itemtype = "rsm", SE = TRUE,
                    verbose = FALSE)
  ip <- as_itempars(mod)
  mv <- mirt_v(mod)
  psi <- ip$par[["lv_var"]]
  rp <- mv$row(parnum(mod, "GROUP", "COV_11"))
  ours <- as.data.frame(category_locations(ip, type = "parameter"))
  item <- "Future"
  rc <- mv$row(parnum(mod, item, "c"))
  by_hand <- vapply(1:3, function(k) {
    rb <- mv$row(parnum(mod, item, paste0("b", k)))
    step <- value(mod, item, paste0("b", k)) - value(mod, item, "c")
    rows <- c(rb, rc, rp)
    g <- c(1 / sqrt(psi), -1 / sqrt(psi), -step / (2 * psi^1.5))
    sqrt(drop(g %*% mv$v[rows, rows] %*% g))
  }, numeric(1))
  expect_equal(ours$se[ours$item == item], by_hand, tolerance = 1e-6)
  # mean of the steps in the metric of the model: mean(b_k) - c_j
  rows <- c(vapply(1:3, function(k) mv$row(parnum(mod, item, paste0("b", k))),
                   integer(1)), rc)
  g <- c(1, 1, 1, -3) / 3
  model_metric <- as.data.frame(
    item_locations(ip, "li_mean", theta_metric = "model")
  )
  expect_equal(model_metric$estimate[model_metric$item == item],
               mean(vapply(1:3, function(k) value(mod, item, paste0("b", k)),
                           numeric(1))) - value(mod, item, "c"),
               tolerance = 1e-8)
  expect_equal(model_metric$se[model_metric$item == item],
               sqrt(drop(g %*% mv$v[rows, rows] %*% g)), tolerance = 1e-6)
})

test_that("the difficulty of a Rasch item keeps the standard error of mirt in its metric", {
  mod <- quiet_mirt(dich_data(), 1, itemtype = "Rasch", SE = TRUE,
                    verbose = FALSE)
  ip <- as_itempars(mod)
  mv <- mirt_v(mod)
  loc <- as.data.frame(item_locations(ip, "li_mean", theta_metric = "model"))
  d <- vapply(colnames(dich_data()), function(i) value(mod, i, "d"),
              numeric(1))
  rows <- vapply(colnames(dich_data()), function(i) mv$row(parnum(mod, i, "d")),
                 integer(1))
  expect_equal(loc$estimate, unname(-d), tolerance = 1e-8)
  expect_equal(loc$se, unname(sqrt(diag(mv$v)[rows])), tolerance = 1e-6)
  # standardized latent variable: -d / sqrt(psi)
  psi <- ip$par[["lv_var"]]
  rp <- mv$row(parnum(mod, "GROUP", "COV_11"))
  std <- as.data.frame(item_locations(ip, "li_mean"))
  g <- c(-1 / sqrt(psi), d[[1]] / (2 * psi^1.5))
  expect_equal(std$se[1],
               sqrt(drop(g %*% mv$v[c(rows[1], rp), c(rows[1], rp)] %*% g)),
               tolerance = 1e-6)
})

test_that("the covariances of the lower asymptote are carried from the logit", {
  mod <- suppressWarnings(
    quiet_mirt(dich_data(), 1, itemtype = c("2PL", "3PL", "2PL", "2PL", "2PL"),
               SE = TRUE, verbose = FALSE, TOL = 1e-3)
  )
  ip <- as_itempars(mod)
  mv <- mirt_v(mod)
  a <- value(mod, "x2", "a1")
  d <- value(mod, "x2", "d")
  g <- value(mod, "x2", "g")
  rows <- vapply(c("a1", "d", "g"), function(nm) mv$row(parnum(mod, "x2", nm)),
                 integer(1))
  v <- mv$v[rows, rows]
  expect_equal(ip$par[["x2.c"]], g)
  expect_equal(sqrt(ip$vcov["x2.c", "x2.c"]), g * (1 - g) * sqrt(v[3, 3]),
               tolerance = 1e-10)
  # P(X = 1) = p, with the guessing parameter in the probability:
  # theta = (logit(L) - d) / a, L = (p - g) / (1 - g)
  p <- 0.8
  big_l <- (p - g) / (1 - g)
  dl_dg <- (p - 1) / (1 - g)^2
  grad <- c(-(stats::qlogis(big_l) - d) / a^2, -1 / a,
            dl_dg / (big_l * (1 - big_l)) / a * g * (1 - g))
  raw <- as.data.frame(rp_locations(ip, p = p, guessing = "raw"))
  expect_equal(raw$estimate[raw$item == "x2"], (stats::qlogis(big_l) - d) / a,
               tolerance = 1e-8)
  expect_equal(raw$se[raw$item == "x2"], sqrt(drop(grad %*% v %*% grad)),
               tolerance = 1e-6)
})
