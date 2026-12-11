# The itempars class ----------------------------------------------------------
#
# An itempars object keeps the item parameters in the metric and in the form in
# which they were estimated ("native" parameters) together with a layout that
# says where each item's parameters are in that vector. Every location is a
# function of the native parameters, computed through .canonical(), so that
# standard errors can later be obtained by the delta method from the covariance
# matrix of the native parameters, whatever the parameterization or the
# identification of the latent variable.

#' Low-level constructor of `itempars` objects
#'
#' @param items A data frame with one row per item and the columns `item`,
#'   `factor` and `ncat`.
#' @param par Named numeric vector with the native parameters, free or fixed.
#' @param layout A list with the element `item`, itself a list with one element
#'   per item. Each element has `kind` (`"cumulative"`, `"adjacent"`,
#'   `"sequential"`, `"cfa"`, `"linear"`, `"crm"` or `"custom"`), `form`, and
#'   the positions in `par` of the parameters of the item.
#' @param model Model label.
#' @param family `"cumulative"`, `"adjacent"`, `"sequential"`, `"linear"`,
#'   `"crm"` or `"custom"`.
#' @param link `"logit"` or `"probit"`.
#' @param D Scaling constant of the logistic link.
#' @param vcov Covariance matrix of `par`, or `NULL`.
#' @param source Where the parameters come from.
#'
#' @return An object of class `itempars`.
#' @keywords internal
#' @noRd
new_itempars <- function(items, par, layout, model, family, link, D = 1,
                         vcov = NULL, source = "user") {
  x <- list(
    items = items,
    par = par,
    vcov = vcov,
    layout = layout,
    model = model,
    family = family,
    link = link,
    D = D,
    metric = "standardized",
    source = source,
    # the mean and the variance of the latent variable of a fitted model are
    # those of the sample; itempars() sets this for parameters given by hand
    latent_known = !identical(source, "user")
  )
  class(x) <- "itempars"
  validate_itempars(x)
}

validate_itempars <- function(x) {
  n <- nrow(x$items)
  if (n < 1L) {
    stop("An itempars object needs at least one item.", call. = FALSE)
  }
  if (anyDuplicated(x$items$item)) {
    stop("Item names must be unique.", call. = FALSE)
  }
  if (length(x$layout$item) != n) {
    stop("Internal error: the layout does not match the items.", call. = FALSE)
  }
  if (!is.numeric(x$par) || anyNA(x$par)) {
    stop("Item parameters must be numeric and not missing.", call. = FALSE)
  }
  if (!is.null(x$vcov)) {
    if (!is.matrix(x$vcov) || any(dim(x$vcov) != length(x$par))) {
      stop("Internal error: `vcov` does not match the parameters.",
           call. = FALSE)
    }
  }
  if (identical(x$family, "adjacent") && !identical(x$link, "logit")) {
    stop("Adjacent-category models are only defined with the logit link.",
         call. = FALSE)
  }
  cp <- .canonical(x)
  if (identical(x$family, "custom")) {
    bad <- vapply(cp$b, anyNA, logical(1))
    if (any(bad)) {
      stop("Item \"", x$items$item[which(bad)[1L]], "\": the probability of ",
           "reaching some category does not cross 1/2, so the item cannot ",
           "be located.", call. = FALSE)
    }
    return(x)
  }
  if (any(!is.finite(cp$a)) || any(cp$a == 0)) {
    stop(if (x$family %in% c("linear", "crm")) {
      "Every item needs a finite, non-zero loading."
    } else {
      "Every item needs a finite, non-zero discrimination."
    }, call. = FALSE)
  }
  if (any(!is.finite(unlist(cp$b)))) {
    stop("Item thresholds must be finite.", call. = FALSE)
  }
  if (any(!is.finite(cp$c)) || any(cp$c < 0) || any(cp$c >= 1)) {
    stop("Guessing parameters must be at least 0 and less than 1.",
         call. = FALSE)
  }
  if (identical(x$family, "cumulative")) {
    for (j in seq_len(n)) {
      if (any(sign(cp$a[[j]]) * diff(cp$b[[j]]) < 0)) {
        stop("Item \"", x$items$item[j], "\": the thresholds of a cumulative ",
             "model must be ordered.", call. = FALSE)
      }
    }
  }
  x
}

# Canonical parameters ---------------------------------------------------------
#
# For every item the canonical parameters are a discrimination a, a vector b of
# category parameters and a lower asymptote c, all for the standardized latent
# variable theta. Their meaning depends on the family (see R/families.R):
#
#   cumulative  P(X >= k | theta) = c + (1 - c) F(a (theta - b_k))
#   sequential  P(X >= k | X >= k - 1, theta) = F(a (theta - b_k))
#   adjacent    P(X = k | theta) proportional to exp(sum_{h <= k} D a (theta - b_h))
#
# Native forms of the item response models:
#
#   "ab", "steps"          a and b as above
#   "location_thresholds"  b_k = location + t_k
#   "slope_intercept"      cumulative, sequential: F(a theta + d_k), b_k = -d_k / a
#                          adjacent: exp(a k theta + d_k) with d_0 = 0,
#                          b_k = -(d_k - d_{k-1}) / a
#
# With a latent variable of mean mu and variance sigma^2 in the calibration,
# a = a* sigma and b = (b* - mu) / sigma.
#
# Kind "cfa": latent response y*_j = nu_j + lambda_j eta + eps_j, with
# E(eta) = kappa, Var(eta) = psi, Var(eps_j) = theta_jj and thresholds tau_jk:
#
#   a_j  = lambda_j sqrt(psi) / sqrt(theta_jj)
#   b_jk = (tau_jk - nu_j - lambda_j kappa) / (lambda_j sqrt(psi))
#
# Under the delta parameterization theta_jj is not a parameter but the function
# 1 / Delta_j^2 - lambda_j^2 psi of the scaling factor Delta_j; under the theta
# parameterization theta_jj is itself a parameter.
#
# Kind "linear": linear factor model X_j = nu_j + lambda_j eta + eps_j for a
# response format with limits [lo_j, hi_j]. With the response rescaled to 0-1
# and theta standardized, E(X_j | theta) = 1/2 + a_j (theta - b_j) (Ferrando,
# 2009, Equation 4), where
#
#   a_j = lambda_j sqrt(psi) / (hi_j - lo_j)
#   b_j = ((lo_j + hi_j) / 2 - nu_j - lambda_j kappa) / (lambda_j sqrt(psi))
#
# b_j is the difficulty index of Ferrando (2009, Equation 3), written for any
# identification of the latent variable; with kappa = 0, psi = 1 and a 0-1
# response it is (1/2 - nu_j) / lambda_j.
#
# Kind "crm": continuous response model (Samejima, 1973) in the
# parameterization of Wang and Zeng (1998), in which the transformed response
# Z = ln[(X - lo) / (hi - X)] is normal given theta, with mean
# alpha (theta - b) and variance alpha^2 / a^2. Form "cfa" holds the linear
# factor model of Z, Z_j = nu_j + lambda_j eta + eps_j:
#
#   alpha_j = lambda_j sqrt(psi)
#   b_j     = -(nu_j + lambda_j kappa) / (lambda_j sqrt(psi))
#   a_j     = lambda_j sqrt(psi) / sqrt(theta_jj)
#
# Form "ab" holds a, b and alpha themselves, as estimated for a latent variable
# of mean mu and variance sigma^2: a = a* sigma, b = (b* - mu) / sigma and
# alpha = alpha* sigma.
#
# Kind "custom": a is not defined and b holds the Thurstonian thresholds.
.canonical <- function(x, par = x$par) {
  lay <- x$layout$item
  n <- length(lay)
  a <- numeric(n)
  cc <- numeric(n)
  alpha <- rep(NA_real_, n)
  b <- vector("list", n)
  for (j in seq_len(n)) {
    cj <- .canonical_item(lay[[j]], par)
    a[j] <- cj$a
    b[[j]] <- cj$b
    cc[j] <- cj$c
    if (!is.null(cj$alpha)) {
      alpha[j] <- cj$alpha
    }
  }
  names(a) <- names(b) <- names(cc) <- names(alpha) <- x$items$item
  list(a = a, b = b, c = cc, alpha = alpha)
}

.canonical_item <- function(ix, par) {
  if (identical(ix$kind, "cfa")) {
    lambda <- par[[ix$lambda]]
    psi <- par[[ix$psi]]
    resid <- if (identical(ix$parameterization, "delta")) {
      1 / par[[ix$scale]]^2 - lambda^2 * psi
    } else {
      par[[ix$resid]]
    }
    s <- lambda * sqrt(psi)
    return(list(
      a = s / sqrt(resid),
      b = unname((par[ix$tau] - par[[ix$nu]] - lambda * par[[ix$kappa]]) / s),
      c = 0
    ))
  }
  if (identical(ix$kind, "linear") ||
      (identical(ix$kind, "crm") && identical(ix$form, "cfa"))) {
    lambda <- par[[ix$lambda]]
    s <- lambda * sqrt(par[[ix$psi]])
    b <- (ix$midpoint - par[[ix$nu]] - lambda * par[[ix$kappa]]) / s
    if (identical(ix$kind, "crm")) {
      return(list(a = s / sqrt(par[[ix$resid]]), b = b, c = 0, alpha = s))
    }
    return(list(a = s / ix$width, b = b, c = 0))
  }
  if (identical(ix$kind, "crm")) {
    sigma <- sqrt(par[[ix$sigma2]])
    return(list(
      a = par[[ix$a]] * sigma,
      b = (par[[ix$b]] - par[[ix$mu]]) / sigma,
      c = 0,
      alpha = par[[ix$alpha]] * sigma
    ))
  }
  if (identical(ix$kind, "custom")) {
    return(list(
      a = NA_real_,
      b = .thurstonian(.custom_probs(ix, par), ix$m),
      c = 0
    ))
  }
  a <- par[[ix$a]]
  raw <- unname(par[ix$b])
  b <- switch(
    ix$form,
    ab = ,
    steps = raw,
    location_thresholds = par[[ix$location]] + raw,
    slope_intercept = if (identical(ix$kind, "adjacent")) {
      -diff(c(0, raw)) / a
    } else {
      -raw / a
    },
    stop("Internal error: unknown form \"", ix$form, "\".", call. = FALSE)
  )
  sigma <- sqrt(par[[ix$sigma2]])
  list(
    a = a * sigma,
    b = (b - par[[ix$mu]]) / sigma,
    c = if (is.null(ix$c)) 0 else par[[ix$c]]
  )
}

# User-level constructor -------------------------------------------------------

#' Item parameters supplied by the user
#'
#' Builds an `itempars` object from a table of item parameters, so that items
#' calibrated with any program can be located with [item_locations()],
#' [rp_locations()] and [category_locations()].
#'
#' @param model Model of the items: `"1pl"`, `"2pl"`, `"3pl"`, `"grm"`,
#'   `"grsm"`, `"pcm"`, `"gpcm"`, `"rsm"`, `"sequential"`, `"cfa_delta"`,
#'   `"cfa_theta"`, `"linear"`, `"crm"` or `"custom"`; see Details.
#' @param pars A data frame or matrix with one row per item; see Details for
#'   the columns of each model. Item names are taken from a column named `item`
#'   or, failing that, from the row names. Items with fewer categories have
#'   `NA` in their last category columns.
#' @param form Form in which the parameters are given: `"steps"`,
#'   `"location_thresholds"` or `"slope_intercept"`. `NULL` (default) takes the
#'   usual form of the model.
#' @param prob Only for `model = "custom"`: a function `prob(theta, pars)`
#'   that returns the category probabilities of one item; see Details.
#' @param link `"logit"` (default) or `"probit"`. Adjacent-category models
#'   only admit `"logit"`; the factor-analytic models always use `"probit"`.
#' @param D Scaling constant of the logistic link, so that the response
#'   function is \eqn{\mathrm{logistic}(D a (\theta - b))}. Use `1.702` for
#'   parameters reported in the normal metric.
#' @param lv_mean,lv_var Mean and variance of the latent variable in the
#'   calibration. Locations are reported for the standardized latent variable.
#' @param vcov Covariance matrix of the estimated item parameters, needed for
#'   standard errors; `NULL` (default) if it is not available. A symmetric
#'   matrix whose row and column names identify the parameters as
#'   `<item>.<column>`, with the item name and the column of `pars` (for
#'   example `i1.a`, `i1.b2`, `i1.d1`, `i1.lambda`, `i1.tau3`), plus `lv_mean`
#'   and `lv_var` if the mean and the variance of the latent variable were
#'   estimated. The discrimination is always `<item>.a`, also when its column
#'   is `a1`, and the guessing parameter is always `<item>.c`. Parameters that
#'   are not in the matrix are taken as fixed. An item without any parameter
#'   in the matrix is named in a message, and its locations have no standard
#'   errors (`NA`). The covariances must refer to
#'   the parameterization in which `pars` is given: those of slopes and
#'   intercepts cannot be used with parameters in the usual form.
#'
#' @details
#' Scores run from 0 to \eqn{m}. \eqn{F} is the logistic or the standard
#' normal distribution function, according to `link`. With the logit link the
#' discrimination \eqn{a} is multiplied by the scaling constant `D` in every
#' model; the formulas below omit it.
#'
#' **Cumulative models.** \eqn{P(X \ge k \mid \theta) = F(a (\theta - b_k))}.
#' The \eqn{b_k} are thresholds.
#'
#' * `"grm"`, graded response model (Samejima, 1969): columns `a`, `b1`,
#'   `b2`, ...
#' * `"grsm"`, graded rating scale model (Muraki, 1990): columns `a`, `b` (item
#'   location) and `t1`, `t2`, ... (category thresholds), with
#'   \eqn{b_k = b + t_k}.
#' * `"2pl"`: columns `a` and `b`. `"1pl"`: column `b`; `a` is 1 unless given.
#'   `"3pl"`: columns `a`, `b` and `c`, with
#'   \eqn{P(X = 1 \mid \theta) = c + (1 - c) F(a (\theta - b))}.
#'
#' **Adjacent-category models.**
#' \eqn{P(X = k \mid \theta) \propto \exp \sum_{h \le k} a (\theta - b_h)}.
#' The \eqn{b_k} are step parameters.
#'
#' * `"gpcm"`, generalized partial credit model (Muraki, 1992): columns `a`,
#'   `b1`, `b2`, ...
#' * `"pcm"`, partial credit model (Masters, 1982): columns `b1`, `b2`, ...;
#'   `a` is 1 unless given.
#' * `"rsm"`, rating scale model (Andrich, 1978): columns `b` (item location)
#'   and `t1`, `t2`, ..., with \eqn{b_k = b + t_k}; `a` is 1 unless given.
#'
#' **Continuation-ratio model.** `"sequential"` (Tutz, 1990):
#' \eqn{P(X \ge k \mid X \ge k - 1, \theta) = F(a (\theta - b_k))}, columns
#' `a`, `b1`, `b2`, ... The \eqn{b_k} are step parameters.
#'
#' Thresholds and step parameters are different kinds of location; see the
#' paragraph on kinds of category parameter in [item_locations()].
#'
#' **Forms.** With `form = "location_thresholds"` any polytomous model takes
#' the columns `b` and `t1`, `t2`, ... in place of `b1`, `b2`, ... With
#' `form = "slope_intercept"` the columns are `a` and `d1`, `d2`, ... (`d` for
#' dichotomous models). In cumulative and continuation-ratio models the
#' response function is then \eqn{F(a \theta + d_k)}, so that
#' \eqn{b_k = -d_k / a}; in adjacent-category models
#' \eqn{P(X = k \mid \theta) \propto \exp(a k \theta + d_k)} with
#' \eqn{d_0 = 0}, so that \eqn{b_k = -(d_k - d_{k-1}) / a}. These are the
#' forms reported by the package 'mirt', whose discrimination column `a1` is
#' also accepted.
#'
#' **Factor-analytic models.** `"cfa_delta"` and `"cfa_theta"` take the
#' parameters of an ordinal factor model: columns `lambda` (loading), `tau1`,
#' `tau2`, ... (thresholds) and, optionally, `nu` (intercept of the latent
#' response, 0 by default), `scale` (scaling factor, only under the delta
#' parameterization, 1 by default) and `theta` (residual variance, only under
#' the theta parameterization, 1 by default). `lv_mean` and `lv_var` are the mean
#' and the variance of the factor. See [as_itempars()] for the conversion.
#'
#' **Linear factor model.** `"linear"` takes the parameters of a factor model
#' for item scores treated as continuous,
#' \eqn{X_j = \nu_j + \lambda_j \eta + \varepsilon_j}: columns `lambda`, `nu`,
#' and `min` and `max`, the limits of the response format (for example 1 and 7
#' for a seven-point item), which are not estimated. `lv_mean` and `lv_var` are
#' the mean and the variance of the factor. The item is located where its
#' expected score equals the midpoint of the response format (Ferrando, 2009);
#' see [item_locations()].
#'
#' **Continuous response model.** `"crm"` takes the parameters of the
#' continuous response model (Samejima, 1973) in the parameterization of Wang
#' and Zeng (1998), used by the package 'EstCRM': columns `a`, `b` and
#' `alpha`. For a response \eqn{X} with limits \eqn{m} and \eqn{M}, the
#' transformed response \eqn{Z = \ln[(X - m) / (M - X)]} is normal given
#' \eqn{\theta}, with mean \eqn{\alpha (\theta - b)} and variance
#' \eqn{\alpha^2 / a^2}. Alternatively, the columns `lambda`, `nu` and `theta`
#' give the loading, the intercept and the residual variance of a linear
#' factor model fitted to \eqn{Z} (see [crm_transform()]), from which
#' \eqn{\alpha = \lambda \sqrt{\psi}},
#' \eqn{b = -(\nu + \lambda \kappa) / (\lambda \sqrt{\psi})} and
#' \eqn{a = \lambda \sqrt{\psi} / \sqrt{\theta}}, with \eqn{\kappa} and
#' \eqn{\psi} the mean and the variance of the factor.
#'
#' **Generic route.** `"custom"` takes any monotone model for ordered
#' categories through `prob`, a function of two arguments: `theta`, a numeric
#' vector of values of the latent variable, and `pars`, the named numeric
#' vector with the parameters of one item (its row of `pars`, without missing
#' values). It must return a matrix with one row per value of `theta` and one
#' column per category, from the lowest to the highest, with the category
#' probabilities. The function is evaluated on a grid of the standardized
#' latent variable from -6 to 6, and the item is rejected unless every
#' \eqn{P(X \ge k \mid \theta)} is non-decreasing and the expected score
#' increases, so that non-monotone models, such as unfolding models, are not
#' accepted. All locations are then found numerically. A generic model has no
#' category parameters of its own: the whole-item indices based on category
#' parameters use its Thurstonian thresholds, the points where
#' \eqn{P(X \ge k \mid \theta) = 1/2}. `link` and `D` are not used.
#'
#' @return An object of class `itempars`.
#'
#' @references
#' Andrich, D. (1978). A rating formulation for ordered response categories.
#' *Psychometrika, 43*(4), 561-573. \doi{10.1007/BF02293814}
#'
#' Ferrando, P. J. (2009). Difficulty, discrimination, and information indices
#' in the linear factor analysis model for continuous item responses. *Applied
#' Psychological Measurement, 33*(1), 9-24. \doi{10.1177/0146621608314608}
#'
#' Masters, G. N. (1982). A Rasch model for partial credit scoring.
#' *Psychometrika, 47*(2), 149-174. \doi{10.1007/BF02296272}
#'
#' Muraki, E. (1990). Fitting a polytomous item response model to Likert-type
#' data. *Applied Psychological Measurement, 14*(1), 59-71.
#' \doi{10.1177/014662169001400106}
#'
#' Muraki, E. (1992). A generalized partial credit model: Application of an EM
#' algorithm. *Applied Psychological Measurement, 16*(2), 159-176.
#' \doi{10.1177/014662169201600206}
#'
#' Samejima, F. (1969). *Estimation of latent ability using a response pattern
#' of graded scores* (Psychometrika Monograph No. 17). Psychometric Society.
#' \doi{10.1007/BF03372160}
#'
#' Samejima, F. (1973). Homogeneous case of the continuous response model.
#' *Psychometrika, 38*(2), 203-219. \doi{10.1007/BF02291114}
#'
#' Tutz, G. (1990). Sequential item response models with an ordered response.
#' *British Journal of Mathematical and Statistical Psychology, 43*, 39-55.
#'
#' Wang, T., & Zeng, L. (1998). Item parameter estimation for a continuous
#' response model using an EM algorithm. *Applied Psychological Measurement,
#' 22*(4), 333-344. \doi{10.1177/014662169802200402}
#'
#' @examples
#' pars <- data.frame(
#'   item = c("i1", "i2"),
#'   a = c(1.2, 0.8),
#'   b1 = c(-1.5, -0.5), b2 = c(0, 0.4), b3 = c(1.1, NA)
#' )
#' ip <- itempars("grm", pars)
#' ip
#' item_locations(ip)
#'
#' # partial credit steps estimated with another program
#' steps <- data.frame(item = c("u", "v"), b1 = c(-0.9, 0.1), b2 = c(0.4, 1.3))
#' rp_locations(itempars("pcm", steps))
#'
#' # a linear factor model for seven-point items
#' lin <- data.frame(item = c("x1", "x2"), lambda = c(0.9, 1.2),
#'                   nu = c(5.6, 4.1), min = 1, max = 7)
#' item_locations(itempars("linear", lin))
#'
#' # the generic route: a graded response model written as a function
#' grm <- function(theta, pars) {
#'   b <- pars[c("b1", "b2")]
#'   z <- outer(theta, b, function(theta, b) pars[["a"]] * (theta - b))
#'   cum <- cbind(1, plogis(z), 0)                  # P(X >= 0), ..., P(X >= 3)
#'   cum[, 1:3, drop = FALSE] - cum[, 2:4, drop = FALSE]
#' }
#' gen <- itempars("custom", prob = grm,
#'                 pars = data.frame(item = "g1", a = 1.3, b1 = -0.5, b2 = 0.8))
#' rp_locations(gen)
#' @export
itempars <- function(model, pars, form = NULL, prob = NULL, link = "logit",
                     D = 1, lv_mean = 0, lv_var = 1, vcov = NULL) {
  # Whether the distribution of the latent variable was stated: item_map()
  # draws the distribution implied by the model only when it is known.
  stated <- !missing(lv_mean) || !missing(lv_var)
  x <- .itempars_build(model, pars, form, prob, link, D, lv_mean, lv_var, vcov)
  x$latent_known <- stated
  x
}

.itempars_build <- function(model, pars, form, prob, link, D, lv_mean, lv_var,
                            vcov) {
  planned <- c("1pl", "2pl", "3pl", "grm", "grsm", "pcm", "gpcm", "rsm",
               "sequential", "cfa_delta", "cfa_theta", "linear", "crm",
               "custom")
  if (!is.character(model) || length(model) != 1L || !model %in% planned) {
    stop("`model` must be one of: ", paste(planned, collapse = ", "), ".",
         call. = FALSE)
  }
  if (!is.null(prob) && !identical(model, "custom")) {
    stop("`prob` is only used by model \"custom\".", call. = FALSE)
  }
  link <- match.arg(link, c("logit", "probit"))
  .check_number(D, "D", positive = TRUE)
  .check_number(lv_mean, "lv_mean")
  .check_number(lv_var, "lv_var", positive = TRUE)
  tab <- .as_par_table(pars)

  if (model %in% c("linear", "crm", "custom")) {
    if (!is.null(form)) {
      stop("`form` is not used by model \"", model, "\".", call. = FALSE)
    }
    if (identical(model, "custom")) {
      return(.attach_vcov(.itempars_custom(tab, prob, lv_mean, lv_var),
                          vcov))
    }
    return(.attach_vcov(.itempars_linear_table(tab, model, lv_mean, lv_var),
                        vcov))
  }

  if (model %in% c("cfa_delta", "cfa_theta")) {
    if (!is.null(form)) {
      stop("`form` is not used by the factor-analytic models.", call. = FALSE)
    }
    return(.attach_vcov(.itempars_cfa_table(tab, model, lv_mean, lv_var),
                        vcov))
  }

  family <- switch(model,
                   pcm = , gpcm = , rsm = "adjacent",
                   sequential = "sequential",
                   "cumulative")
  dichotomous <- model %in% c("1pl", "2pl", "3pl")
  default_form <- if (model %in% c("grsm", "rsm")) {
    "location_thresholds"
  } else if (identical(family, "adjacent")) {
    "steps"
  } else {
    "ab"
  }
  if (is.null(form)) {
    form <- default_form
  } else {
    form <- match.arg(form, c("steps", "location_thresholds",
                              "slope_intercept"))
    if (identical(form, "steps") && !identical(family, "adjacent")) {
      form <- "ab"
    }
    if (dichotomous && identical(form, "location_thresholds")) {
      stop("`form = \"location_thresholds\"` needs a polytomous model.",
           call. = FALSE)
    }
  }
  if (identical(family, "adjacent") && identical(link, "probit")) {
    stop("Adjacent-category models are only defined with the logit link.",
         call. = FALSE)
  }

  a <- .get_discrimination(tab, model)
  cat_cols <- switch(
    form,
    location_thresholds = .get_columns(tab, "t", single = FALSE),
    slope_intercept = .get_columns(tab, "d", single = dichotomous),
    .get_columns(tab, "b", single = dichotomous)
  )
  location <- if (identical(form, "location_thresholds")) {
    .get_single(tab, "b", "item location")
  } else {
    NULL
  }
  guess <- if (identical(model, "3pl")) {
    .get_single(tab, intersect(c("c", "g"), names(tab$data))[1L], "guessing")
  } else {
    NULL
  }

  n <- length(tab$item)
  par <- c(lv_mean = lv_mean, lv_var = lv_var)
  item_layout <- vector("list", n)
  for (j in seq_len(n)) {
    bj <- cat_cols[j, ]
    bj <- bj[!is.na(bj)]
    if (dichotomous && length(bj) != 1L) {
      stop("Item \"", tab$item[j], "\": a dichotomous model has a single ",
           "threshold.", call. = FALSE)
    }
    prefix <- if (identical(form, "location_thresholds")) {
      ".t"
    } else if (identical(form, "slope_intercept")) {
      ".d"
    } else {
      ".b"
    }
    new <- c(a[j], bj)
    names(new) <- c(paste0(tab$item[j], ".a"),
                    paste0(tab$item[j], prefix,
                           if (dichotomous) "" else seq_along(bj)))
    ix <- list(kind = family, form = form, mu = 1L, sigma2 = 2L)
    ix$a <- length(par) + 1L
    ix$b <- length(par) + 1L + seq_along(bj)
    par <- c(par, new)
    if (!is.null(location)) {
      par[[paste0(tab$item[j], ".b")]] <- location[j]
      ix$location <- length(par)
    }
    if (!is.null(guess)) {
      par[[paste0(tab$item[j], ".c")]] <- guess[j]
      ix$c <- length(par)
    }
    item_layout[[j]] <- ix
  }
  items <- data.frame(
    item = tab$item,
    factor = NA_character_,
    ncat = vapply(item_layout, function(ix) length(ix$b) + 1L, integer(1)),
    stringsAsFactors = FALSE
  )
  out <- new_itempars(
    items = items, par = par, layout = list(item = item_layout),
    model = model, family = family, link = link,
    D = if (identical(link, "logit")) D else 1,
    vcov = NULL, source = "user"
  )
  .attach_vcov(out, vcov)
}

# Ordinal factor model parameters given as a table.
.itempars_cfa_table <- function(tab, model, lv_mean, lv_var) {
  parameterization <- sub("^cfa_", "", model)
  lambda <- .get_single(tab, "lambda", "loading")
  tau <- .get_columns(tab, "tau", single = FALSE)
  optional <- function(name, default) {
    if (name %in% names(tab$data)) {
      .get_single(tab, name, name)
    } else {
      rep(default, length(tab$item))
    }
  }
  # A column that is not a parameter under the parameterization would be
  # ignored without notice, and it usually means that `model` is not the
  # parameterization in which the model was estimated.
  other <- if (identical(parameterization, "delta")) "theta" else "scale"
  if (other %in% names(tab$data)) {
    stop("Column `", other, "` is not a parameter of the \"", model,
         "\" model: ",
         if (identical(other, "theta")) {
           paste0("under the delta parameterization the residual variance ",
                  "follows from the loading, the scaling factor and the ",
                  "variance of the factor. Use model = \"cfa_theta\" if the ",
                  "model was estimated under the theta parameterization, or ",
                  "drop the column.")
         } else {
           paste0("under the theta parameterization the scaling factor ",
                  "follows from the loading and the two variances. Use ",
                  "model = \"cfa_delta\" if the model was estimated under ",
                  "the delta parameterization, or drop the column.")
         }, call. = FALSE)
  }
  nu <- optional("nu", 0)
  scale <- optional("scale", 1)
  theta <- optional("theta", 1)
  n <- length(tab$item)
  par <- c(lv_mean = lv_mean, lv_var = lv_var)
  item_layout <- vector("list", n)
  for (j in seq_len(n)) {
    tj <- tau[j, ]
    tj <- tj[!is.na(tj)]
    resid <- if (identical(parameterization, "delta")) {
      1 / scale[j]^2 - lambda[j]^2 * lv_var
    } else {
      theta[j]
    }
    if (!is.finite(resid) || resid <= 0) {
      stop("Item \"", tab$item[j], "\": the residual variance of the latent ",
           "response is not positive.", call. = FALSE)
    }
    new <- c(lambda[j], nu[j], scale[j], resid, tj)
    names(new) <- paste0(tab$item[j],
                         c(".lambda", ".nu", ".scale", ".theta",
                           paste0(".tau", seq_along(tj))))
    pos <- length(par) + seq_along(new)
    par <- c(par, new)
    item_layout[[j]] <- list(
      kind = "cfa", form = "cfa", parameterization = parameterization,
      lambda = pos[1L], nu = pos[2L], scale = pos[3L], resid = pos[4L],
      tau = pos[-(1:4)], psi = 2L, kappa = 1L
    )
  }
  items <- data.frame(
    item = tab$item,
    factor = NA_character_,
    ncat = vapply(item_layout, function(ix) length(ix$tau) + 1L, integer(1)),
    stringsAsFactors = FALSE
  )
  new_itempars(
    items = items, par = par, layout = list(item = item_layout),
    model = model, family = "cumulative", link = "probit", D = 1,
    vcov = NULL, source = "user"
  )
}

# Linear factor model and continuous response model given as a table.
.itempars_linear_table <- function(tab, model, lv_mean, lv_var) {
  nms <- names(tab$data)
  n <- length(tab$item)
  par <- c(lv_mean = lv_mean, lv_var = lv_var)
  item_layout <- vector("list", n)
  crm_ab <- identical(model, "crm") && all(c("a", "b") %in% nms)
  if (crm_ab) {
    if (any(c("lambda", "nu") %in% nms)) {
      stop("Give either the columns `a`, `b` and `alpha` or the columns ",
           "`lambda`, `nu` and `theta`, not both.", call. = FALSE)
    }
    a <- .get_single(tab, "a", "discrimination")
    b <- .get_single(tab, "b", "difficulty")
    alpha <- .get_single(tab, "alpha", "scaling parameter")
    for (j in seq_len(n)) {
      new <- c(a[j], b[j], alpha[j])
      names(new) <- paste0(tab$item[j], c(".a", ".b", ".alpha"))
      pos <- length(par) + 1:3
      par <- c(par, new)
      item_layout[[j]] <- list(kind = "crm", form = "ab", a = pos[1L],
                               b = pos[2L], alpha = pos[3L],
                               mu = 1L, sigma2 = 2L)
    }
  } else {
    lambda <- .get_single(tab, "lambda", "loading")
    nu <- .get_single(tab, "nu", "intercept")
    if (identical(model, "crm")) {
      resid <- .get_single(tab, "theta", "residual variance")
      if (any(resid <= 0)) {
        stop("Residual variances must be positive.", call. = FALSE)
      }
      midpoint <- rep(0, n)
      width <- rep(NA_real_, n)
    } else {
      lo <- .get_single(tab, "min", "lower limit of the response format")
      hi <- .get_single(tab, "max", "upper limit of the response format")
      .check_limits(lo, hi, tab$item)
      midpoint <- (lo + hi) / 2
      width <- hi - lo
    }
    for (j in seq_len(n)) {
      new <- c(lambda[j], nu[j])
      names(new) <- paste0(tab$item[j], c(".lambda", ".nu"))
      pos <- length(par) + 1:2
      par <- c(par, new)
      ix <- list(kind = model, form = "cfa", lambda = pos[1L], nu = pos[2L],
                 psi = 2L, kappa = 1L, midpoint = midpoint[j],
                 width = width[j])
      if (identical(model, "crm")) {
        par[[paste0(tab$item[j], ".theta")]] <- resid[j]
        ix$resid <- length(par)
      }
      item_layout[[j]] <- ix
    }
  }
  items <- data.frame(item = tab$item, factor = NA_character_,
                      ncat = NA_integer_, stringsAsFactors = FALSE)
  new_itempars(
    items = items, par = par, layout = list(item = item_layout),
    model = model, family = model,
    link = if (identical(model, "crm")) "probit" else "identity", D = 1,
    vcov = NULL, source = "user"
  )
}

.check_limits <- function(lo, hi, item) {
  bad <- !is.finite(lo) | !is.finite(hi) | lo >= hi
  if (any(bad)) {
    stop("Item \"", item[which(bad)[1L]], "\": the limits of the response ",
         "format must be finite, with the lower limit below the upper one.",
         call. = FALSE)
  }
  invisible(TRUE)
}

# Generic route: a model given by its category probabilities.
.itempars_custom <- function(tab, prob, lv_mean, lv_var) {
  if (!is.function(prob)) {
    stop("Model \"custom\" needs `prob`, a function of `theta` and `pars` ",
         "that returns the category probabilities of an item.", call. = FALSE)
  }
  numeric_cols <- vapply(tab$data, is.numeric, logical(1))
  if (!all(numeric_cols)) {
    stop("The parameter columns of `pars` must be numeric; found otherwise: ",
         paste(names(tab$data)[!numeric_cols], collapse = ", "), ".",
         call. = FALSE)
  }
  n <- length(tab$item)
  par <- c(lv_mean = lv_mean, lv_var = lv_var)
  item_layout <- vector("list", n)
  ncat <- integer(n)
  for (j in seq_len(n)) {
    pj <- unlist(tab$data[j, , drop = FALSE])
    pj <- pj[!is.na(pj)]
    ncat[j] <- .custom_check(prob, pj, lv_mean, sqrt(lv_var), tab$item[j])
    new <- pj
    names(new) <- if (length(pj) > 0L) {
      paste0(tab$item[j], ".", names(pj))
    } else {
      character(0)
    }
    item_layout[[j]] <- list(
      kind = "custom", form = "custom", prob = prob,
      pars = length(par) + seq_along(pj), par_names = names(pj),
      mu = 1L, sigma2 = 2L, m = ncat[j] - 1L
    )
    par <- c(par, new)
  }
  items <- data.frame(item = tab$item, factor = NA_character_, ncat = ncat,
                      stringsAsFactors = FALSE)
  new_itempars(
    items = items, par = par, layout = list(item = item_layout),
    model = "custom", family = "custom", link = "custom", D = 1,
    vcov = NULL, source = "user"
  )
}

# Checks the category probabilities of a generic item on a grid of the
# standardized latent variable and returns its number of categories. The item
# is accepted when every P(X >= k | theta) is non-decreasing in theta and the
# expected score increases; unfolding models fail both conditions.
.custom_check <- function(prob, pars, mu, sigma, item) {
  grid <- seq(-6, 6, by = 0.1)
  p <- tryCatch(prob(mu + sigma * grid, pars), error = function(e) e)
  if (inherits(p, "error")) {
    stop("Item \"", item, "\": `prob` failed with the message: ",
         conditionMessage(p), call. = FALSE)
  }
  if (!is.matrix(p) || !is.numeric(p) || nrow(p) != length(grid) ||
      ncol(p) < 2L) {
    stop("Item \"", item, "\": `prob(theta, pars)` must return a numeric ",
         "matrix with one row per value of `theta` and one column per ",
         "category (at least two).", call. = FALSE)
  }
  if (anyNA(p) || any(p < -1e-10) || any(p > 1 + 1e-10) ||
      any(abs(rowSums(p) - 1) > 1e-8)) {
    stop("Item \"", item, "\": `prob` must return probabilities that add up ",
         "to 1 for every value of `theta`.", call. = FALSE)
  }
  m <- ncol(p) - 1L
  # P(X >= k | theta), k = 1, ..., m
  cum <- vapply(seq_len(m), function(k) {
    rowSums(p[, (k + 1L):(m + 1L), drop = FALSE])
  }, numeric(length(grid)))
  score <- rowSums(cum)
  if (any(diff(cum) < -1e-10) || score[length(grid)] - score[1L] < 1e-8) {
    stop("Item \"", item, "\" is not monotone: the probability of reaching ",
         "a category, or the expected score, does not increase with the ",
         "latent variable. Non-monotone models, such as unfolding models, ",
         "are not supported; a reverse-keyed item must be reverse scored.",
         call. = FALSE)
  }
  ncol(p)
}

# Reading the parameter table --------------------------------------------------

.as_par_table <- function(pars) {
  if (is.matrix(pars)) {
    pars <- as.data.frame(pars, stringsAsFactors = FALSE)
  }
  if (!is.data.frame(pars) || nrow(pars) < 1L) {
    stop("`pars` must be a data frame or matrix with one row per item.",
         call. = FALSE)
  }
  item <- if ("item" %in% names(pars)) {
    as.character(pars$item)
  } else {
    rn <- rownames(pars)
    if (is.null(rn)) paste0("item", seq_len(nrow(pars))) else rn
  }
  list(item = item, data = pars[, setdiff(names(pars), "item"), drop = FALSE])
}

.get_discrimination <- function(tab, model) {
  a_col <- intersect(c("a", "a1"), names(tab$data))
  if (length(a_col) > 1L) {
    stop("`pars` has two discrimination columns, `a` and `a1`.", call. = FALSE)
  }
  if (length(a_col) == 0L) {
    if (model %in% c("1pl", "pcm", "rsm")) {
      return(rep(1, length(tab$item)))
    }
    stop("`pars` needs a discrimination column named `a` (or `a1`).",
         call. = FALSE)
  }
  .get_single(tab, a_col, "discrimination")
}

.get_single <- function(tab, name, what) {
  if (is.na(name) || !name %in% names(tab$data)) {
    stop("`pars` needs a column for the ", what,
         if (!is.na(name)) paste0(", named `", name, "`"), ".", call. = FALSE)
  }
  v <- tab$data[[name]]
  if (!is.numeric(v) || anyNA(v)) {
    stop("Column `", name, "` of `pars` must be numeric and not missing.",
         call. = FALSE)
  }
  as.numeric(v)
}

# Category columns `<prefix>1`, `<prefix>2`, ... as a matrix; a bare `<prefix>`
# column is accepted when the item has a single category parameter.
.get_columns <- function(tab, prefix, single) {
  nms <- names(tab$data)
  cols <- grep(paste0("^", prefix, "[0-9]+$"), nms, value = TRUE)
  if (length(cols) == 0L && single && prefix %in% nms) {
    cols <- prefix
  }
  if (length(cols) == 0L) {
    stop("`pars` needs category columns named `", prefix, "1`, `", prefix,
         "2`, ...", if (single) paste0(" (or `", prefix, "`)"), ".",
         call. = FALSE)
  }
  ord <- order(suppressWarnings(as.integer(sub(prefix, "", cols))),
               na.last = FALSE)
  m <- as.matrix(tab$data[, cols[ord], drop = FALSE])
  if (!is.numeric(m)) {
    stop("Category parameters must be numeric.", call. = FALSE)
  }
  for (j in seq_len(nrow(m))) {
    miss <- is.na(m[j, ])
    if (all(miss)) {
      stop("Item \"", tab$item[j], "\" has no category parameters.",
           call. = FALSE)
    }
    if (any(diff(miss) < 0)) {
      stop("Item \"", tab$item[j], "\": missing category parameters are only ",
           "allowed in the last columns.", call. = FALSE)
    }
  }
  unname(m)
}

.check_number <- function(x, name, positive = FALSE) {
  ok <- is.numeric(x) && length(x) == 1L && is.finite(x) &&
    (!positive || x > 0)
  if (!ok) {
    stop("`", name, "` must be a single ", if (positive) "positive ",
         "number.", call. = FALSE)
  }
  invisible(TRUE)
}

# Methods ----------------------------------------------------------------------

#' Methods for `itempars` objects
#'
#' `coef()` and `as.data.frame()` return the item parameters for the
#' standardized latent variable: the discrimination `a`, the category
#' parameters `b1`, `b2`, ... and, when some item has one, the lower asymptote
#' `c`. The category parameters are thresholds in cumulative models and step
#' parameters in adjacent-category and continuation-ratio models; see
#' [itempars()].
#'
#' For the linear factor model the columns are `a`, the slope of the expected
#' item score on the latent variable when the score is rescaled to run from 0
#' to 1, and `b`, the difficulty index of Ferrando (2009). For the continuous
#' response model they are `a`, `b` and `alpha`. A generic model has only its
#' Thurstonian thresholds `b1`, `b2`, ...
#'
#' @param x,object An `itempars` object.
#' @param digits Number of decimals to print.
#' @param row.names,optional Ignored.
#' @param ... Ignored.
#'
#' @return `coef()` returns a numeric matrix with one row per item;
#'   `as.data.frame()` returns the same values with the item identification in
#'   columns; `print()` returns `x` invisibly. `summary()` returns a list of
#'   class `summary.itempars` with the model, the number of items and of
#'   score categories, the mean and the variance of each latent variable, and
#'   the number of parameters with a variance in the covariance matrix.
#' @examples
#' pars <- data.frame(
#'   item = c("i1", "i2"),
#'   a = c(1.2, 0.8),
#'   b1 = c(-1.5, -0.5), b2 = c(0, 0.4), b3 = c(1.1, 2.3)
#' )
#' ip <- itempars("grm", pars)
#' ip
#' summary(ip)
#' coef(ip)
#' as.data.frame(ip)
#' @name itempars-methods
NULL

#' @rdname itempars-methods
#' @export
summary.itempars <- function(object, ...) {
  lv <- unique(do.call(rbind, lapply(seq_along(object$layout$item),
                                     function(j) {
    pos <- .lv_positions(object$layout$item[[j]])
    data.frame(factor = object$items$factor[j],
               mean = object$par[[pos$mean]],
               variance = object$par[[pos$var]], stringsAsFactors = FALSE)
  })))
  rownames(lv) <- NULL
  ncat <- object$items$ncat
  out <- list(
    model = object$model, family = object$family, link = object$link,
    D = object$D, source = object$source, items = nrow(object$items),
    categories = if (all(is.na(ncat))) NULL else table(categories = ncat),
    latent = lv,
    vcov = !is.null(object$vcov),
    estimated = if (is.null(object$vcov)) NA_integer_ else
      sum(diag(object$vcov) > 0),
    parameters = length(object$par)
  )
  class(out) <- "summary.itempars"
  out
}

#' @rdname itempars-methods
#' @export
print.summary.itempars <- function(x, digits = 3, ...) {
  cat("<itempars> ", x$items, if (x$items == 1L) " item" else " items",
      "\n", sep = "")
  cat("  model:  ", x$model, " (", x$family, " family; source: ", x$source,
      ")\n", sep = "")
  if (x$link %in% c("logit", "probit") &&
      !x$family %in% c("linear", "crm")) {
    cat("  link:   ", x$link,
        if (identical(x$link, "logit") && x$D != 1) paste0(", D = ", x$D),
        "\n", sep = "")
  }
  if (!is.null(x$categories)) {
    cat("  score categories: ",
        paste0(x$categories,
               ifelse(x$categories == 1L, " item with ", " items with "),
               names(x$categories), collapse = "; "), "\n", sep = "")
  }
  cat("  latent variable", if (nrow(x$latent) > 1L) "s", " in the model:\n",
      sep = "")
  for (i in seq_len(nrow(x$latent))) {
    cat("    ", if (is.na(x$latent$factor[i])) "" else
      paste0(x$latent$factor[i], ": "),
      "mean ", round(x$latent$mean[i], digits), ", variance ",
      round(x$latent$variance[i], digits), "\n", sep = "")
  }
  cat("  locations are reported for the standardized latent variable\n")
  if (x$vcov) {
    cat("  covariance matrix: ", x$estimated,
        " parameters with a variance\n", sep = "")
  } else {
    cat("  covariance matrix: none, so standard errors are not available\n")
  }
  invisible(x)
}

#' @rdname itempars-methods
#' @export
coef.itempars <- function(object, ...) {
  cp <- .canonical(object)
  if (object$family %in% c("linear", "crm")) {
    out <- cbind(a = cp$a, b = unlist(cp$b))
    if (identical(object$family, "crm")) {
      out <- cbind(out, alpha = cp$alpha)
    }
    rownames(out) <- names(cp$a)
    return(out)
  }
  m <- max(lengths(cp$b))
  out <- matrix(NA_real_, nrow = length(cp$a), ncol = m + 1L,
                dimnames = list(names(cp$a), c("a", paste0("b", seq_len(m)))))
  out[, 1L] <- cp$a
  for (j in seq_along(cp$b)) {
    out[j, 1L + seq_along(cp$b[[j]])] <- cp$b[[j]]
  }
  if (identical(object$family, "custom")) {
    return(out[, -1L, drop = FALSE])
  }
  if (any(cp$c != 0)) {
    out <- cbind(out, c = cp$c)
  }
  out
}

#' @rdname itempars-methods
#' @export
as.data.frame.itempars <- function(x, row.names = NULL, optional = FALSE,
                                   ...) {
  out <- data.frame(x$items, coef(x), stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}

#' @rdname itempars-methods
#' @export
print.itempars <- function(x, digits = 3, ...) {
  n <- nrow(x$items)
  cat("<itempars> ", n, if (n == 1L) " item" else " items", "\n", sep = "")
  cat("  model:  ", x$model, " (", x$family, " family; source: ", x$source,
      ")\n", sep = "")
  cat(switch(
    x$family,
    linear = "  scores: continuous, linear in the latent variable\n",
    crm = "  scores: continuous and bounded, normal ogive\n",
    custom = "  link:   category probabilities supplied by the user\n",
    paste0("  link:   ", x$link,
           if (identical(x$link, "logit") && x$D != 1) paste0(", D = ", x$D),
           "\n")
  ))
  cat("  metric: standardized latent variable\n\n")
  print(round(coef(x), digits), na.print = "")
  invisible(x)
}
