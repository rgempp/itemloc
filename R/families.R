# Response functions of the families of ordered models -------------------------
#
# An item is described by its canonical parameters (see .canonical()):
# discrimination a, category parameters b_1, ..., b_m and lower asymptote c,
# for scores 0, ..., m and a standardized latent variable theta. `cdf` is the
# response function F given by .link_cdf().
#
#   cumulative  P(X >= k | theta) = c + (1 - c) F(a (theta - b_k))
#               (Samejima, 1969; with c > 0 only for dichotomous items)
#   sequential  P(X >= k | theta) = prod_{h <= k} F(a (theta - b_h))
#               (Tutz, 1990)
#   adjacent    P(X = k | theta) proportional to
#               exp(sum_{h <= k} D a (theta - b_h))
#               (Masters, 1982; Muraki, 1992)
#
# The linear factor model and the continuous response model have no category
# probabilities; their only location is the canonical b (see .canonical()).

.link_cdf <- function(link, D = 1) {
  if (identical(link, "probit")) {
    stats::pnorm
  } else {
    function(z) stats::plogis(D * z)
  }
}

.link_quantile <- function(link, D = 1) {
  if (identical(link, "probit")) {
    stats::qnorm
  } else {
    function(p) stats::qlogis(p) / D
  }
}

# P(X = k | theta) for k = 0, ..., m and a single value of theta.
.cat_probs <- function(family, a, b, c, theta, cdf, D = 1) {
  if (identical(family, "adjacent")) {
    z <- cumsum(c(0, D * a * (theta - b)))
    e <- exp(z - max(z))
    return(e / sum(e))
  }
  if (identical(family, "cumulative")) {
    # P(X = k) = F(z_k) - F(z_{k+1}) with z_0 = Inf and z_{m+1} = -Inf. When
    # both terms are close to 1 the difference loses precision, so it is
    # taken between the complements, 1 - F(z) = F(-z): both response
    # functions are symmetric.
    z <- a * (theta - b)
    upper <- c(1, cdf(z), 0)
    lower <- c(0, cdf(-z), 1)
    k <- seq_len(length(b) + 1L)
    p <- ifelse(upper[k + 1L] > 0.5, lower[k + 1L] - lower[k],
                upper[k] - upper[k + 1L])
    p <- (1 - c) * p
    p[length(p)] <- p[length(p)] + c
    return(p)
  }
  -diff(c(1, .cum_probs(family, a, b, c, theta, cdf, D), 0))
}

# P(X >= k | theta) for k = 1, ..., m and a single value of theta.
.cum_probs <- function(family, a, b, c, theta, cdf, D = 1) {
  switch(
    family,
    cumulative = c + (1 - c) * cdf(a * (theta - b)),
    sequential = cumprod(cdf(a * (theta - b))),
    adjacent = {
      p <- .cat_probs(family, a, b, c, theta, cdf, D)
      rev(cumsum(rev(p)))[-1L]
    },
    stop("Internal error: unknown family \"", family, "\".", call. = FALSE)
  )
}

# E(X | theta) = sum_k P(X >= k | theta).
.expected_score <- function(family, a, b, c, theta, cdf, D = 1) {
  sum(.cum_probs(family, a, b, c, theta, cdf, D))
}

# Category probabilities of every item of an itempars object at one or more
# values of theta: a list with one matrix per item, rows = theta, columns =
# scores 0, ..., m. Used in the tests.
.item_probs <- function(x, theta) {
  models <- .item_models(x)
  out <- lapply(models, function(it) {
    p <- t(vapply(theta, it$probs, numeric(it$m + 1L)))
    colnames(p) <- seq_len(ncol(p)) - 1L
    p
  })
  names(out) <- names(models)
  out
}

# Root of an increasing or decreasing function of theta, starting from an
# interval that is extended when it does not bracket the root.
.solve_theta <- function(f, lower, upper) {
  stats::uniroot(f, lower = lower, upper = upper, extendInt = "yes",
                 tol = 1e-12, maxiter = 10000)$root
}

# Item models ------------------------------------------------------------------
#
# What a locator needs to know about one item, whatever its family: the
# category probabilities as a function of theta, the number of categories and
# an interval where the search for a location starts. For the parametric
# families the probabilities come from the canonical parameters; for the
# generic route (family "custom") they come from the function supplied by the
# user, and `b` holds the Thurstonian thresholds, P(X >= k | theta) = 1/2.
#
# `c` is the lower asymptote used in the probabilities: the locators that
# leave guessing out build the model with c = 0.
.item_model <- function(family, a, b, c = 0, cdf = NULL, D = 1, probs = NULL,
                        link = "logit") {
  if (is.null(probs)) {
    probs <- function(theta) .cat_probs(family, a, b, c, theta, cdf, D)
  }
  # Half-width, beyond the category parameters, of the region where the
  # response function is not yet at its asymptotes: F(-8) = 0.0003 for the
  # logistic and F(-5) = 0.0000003 for the normal distribution function.
  span <- if (is.na(a)) {
    8
  } else if (identical(link, "probit")) {
    5 / abs(a)
  } else {
    8 / (abs(a) * D)
  }
  list(
    family = family, a = a, b = b, c = c, m = length(b), cdf = cdf, D = D,
    probs = probs,
    lower = min(b) - 1,
    upper = max(b) + 1,
    span = span
  )
}

# The item models of an itempars object. With `guessing = FALSE` the lower
# asymptotes are set to 0.
.item_models <- function(x, par = x$par, guessing = TRUE) {
  out <- lapply(seq_len(nrow(x$items)), function(j) {
    .item_model_at(x, j, par, guessing)
  })
  names(out) <- x$items$item
  out
}

# P(X >= k | theta), k = 1, ..., m.
.im_cum <- function(it, theta) {
  if (it$family %in% c("cumulative", "sequential")) {
    return(.cum_probs(it$family, it$a, it$b, it$c, theta, it$cdf, it$D))
  }
  rev(cumsum(rev(it$probs(theta))))[-1L]
}

# E(X | theta).
.im_score <- function(it, theta) {
  sum(.im_cum(it, theta))
}

# Generic route ----------------------------------------------------------------

# Category probabilities of a "custom" item as a function of a single value of
# the standardized latent variable.
.custom_probs <- function(ix, par) {
  prob <- ix$prob
  p_item <- par[ix$pars]
  names(p_item) <- ix$par_names
  mu <- par[[ix$mu]]
  sigma <- sqrt(par[[ix$sigma2]])
  function(theta) {
    p <- prob(mu + sigma * theta, p_item)
    as.numeric(if (is.matrix(p)) p[1L, ] else p)
  }
}

# Thurstonian thresholds of a model given by its category probabilities:
# theta with P(X >= k | theta) = 1/2, k = 1, ..., m.
.thurstonian <- function(probs, m) {
  vapply(seq_len(m), function(k) {
    f <- function(theta) sum(probs(theta)[(k + 1L):(m + 1L)]) - 0.5
    tryCatch(
      .solve_theta(f, -4, 4),
      error = function(e) NA_real_
    )
  }, numeric(1))
}
