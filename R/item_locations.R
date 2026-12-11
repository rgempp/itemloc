#' Whole-item locations
#'
#' Summarizes each item by a single location on the latent continuum, with its
#' standard error and confidence interval.
#'
#' @param x An `itempars` object, from [as_itempars()] or [itempars()].
#' @param index Indices to compute: `"all"` (default), every index available
#'   for the model of `x`, or any of them by name. For models with ordered
#'   categories they are `"raykov_pusic"` (cumulative and adjacent-category
#'   models only), `"li_mean"`, `"li_median"`, `"li_trimmed"` and `"li_irf"`;
#'   for the linear factor model, `"ferrando"`; for the continuous response
#'   model, `"crm"`. See Details.
#' @param theta_metric Metric of the latent variable in which the locations
#'   are reported: `"standardized"` (default), with mean 0 and variance 1, or
#'   `"model"`, the metric in which the model was identified. See the section
#'   on the metric.
#' @param se Standard errors: `"delta"` (default), by the delta method, or
#'   `"none"`. See the section on standard errors.
#' @param level Confidence level of the intervals.
#'
#' @section Metric of the latent variable:
#' With `theta_metric = "standardized"` a location \eqn{\theta} refers to the
#' latent variable with mean 0 and variance 1, whatever the way in which the
#' model was identified, so that neither the estimate nor its standard error
#' depend on the identification.
#'
#' With `theta_metric = "model"` the location is reported for the latent
#' variable as the model identified it, \eqn{\eta = \kappa + \sqrt{\psi}\,
#' \theta}, with \eqn{\kappa} and \eqn{\psi} its mean and variance:
#' \eqn{\kappa + \sqrt{\psi}\, \theta}. These locations and their standard
#' errors do depend on the identification: with a marker loading or effects
#' coding they are in the units of the marker item or of the average item.
#' Both metrics coincide when the latent variable has mean 0 and variance 1.
#' For item parameters given to [itempars()] with `lv_mean` and `lv_var`, the
#' model metric is the one in which the parameters were estimated. With
#' several factors, each item is located on its own factor.
#'
#' @section Standard errors:
#' Every location is reported with a standard error and a confidence interval.
#' A location is a function of estimated item parameters and inherits their
#' sampling error, so that the difference between the locations of two items,
#' or the order of the items in a map, should be read against that error.
#' Raykov and Pusic (2023) obtained the standard error of their index by the
#' delta method; the same method is applied here to every whole-item index, to
#' the category locations of [category_locations()] and to the
#' response-probability locations of [rp_locations()], such as RP50 and RP67.
#'
#' The standard error is obtained from the covariance matrix of the item
#' parameters: the one of the fitted model read by [as_itempars()], or the one
#' given in `vcov` to [itempars()]. Without a covariance matrix the standard
#' errors are `NA`, and a message says so.
#'
#' The gradient is taken with respect to all the parameters on which the
#' location depends, including the mean and the variance of the latent
#' variable when they were estimated. Because the locations refer to the
#' standardized latent variable, the standard errors, like the estimates, do
#' not depend on the way in which the model was identified (a fixed latent
#' variance, a marker loading or effects coding) or parameterized. For the
#' locations found numerically, the gradient follows from the implicit
#' function theorem applied to the equation that defines the location. The
#' confidence intervals are symmetric Wald intervals.
#'
#' The median and the trimmed mean of the category parameters are not smooth
#' where two parameters are tied; their standard errors assume that the order
#' of the estimated parameters is the true one.
#'
#' @details
#' **Models with ordered categories.** Let \eqn{b_1, \dots, b_m} be the
#' category parameters of an item with scores \eqn{0, \dots, m}: the
#' thresholds of a cumulative model or the step parameters of an
#' adjacent-category or continuation-ratio model (see [itempars()]).
#'
#' * `"raykov_pusic"`: the point \eqn{\theta_\ell} where the response curves
#'   of the lowest and the highest categories intersect,
#'   \eqn{P(X = 0 \mid \theta_\ell) = P(X = m \mid \theta_\ell)}. In the
#'   graded response model it is \eqn{(b_1 + b_m) / 2} (Raykov & Pusic, 2023).
#'   In the rating scale model it is the mean of the step parameters, which
#'   is Equation 4 of Raykov and Pusic (2025) written with step parameters.
#'   The same definition gives the mean of the step parameters in the partial
#'   credit and generalized partial credit models (see Ali et al., 2015, Table
#'   1), which Raykov and Pusic did not consider. The index is not offered for
#'   the continuation-ratio model or for generic models.
#' * `"li_mean"`: the mean of the category parameters (Ali et al., 2015,
#'   Equation 12).
#' * `"li_median"`: their median (Ali et al., 2015, Equation 13).
#' * `"li_trimmed"`: their mean without the lowest and the highest one (Ali et
#'   al., 2015, Equation 14). With one or two category parameters the equation
#'   is undefined and their mean is returned, because the indices of Ali et
#'   al. coincide for items with three categories.
#' * `"li_irf"`: the point where the expected item score equals half the
#'   maximum score, \eqn{E(X \mid \theta) = m / 2} (Ali et al., 2015,
#'   Equation 16). It is found numerically and depends on the discrimination
#'   and on the link.
#'
#' Ali et al. (2015) derived the three indices based on category parameters
#' for the partial credit and generalized partial credit models, and
#' `"li_irf"` for those models and for the graded response model. Applying the
#' three indices to the thresholds of cumulative models and to the step
#' parameters of the continuation-ratio model extends their definition. For a
#' generic model (`model = "custom"`) the category parameters are its
#' Thurstonian thresholds, and every index is found numerically.
#'
#' **Kinds of category parameter.** The category parameters are not the same
#' kind of location in every model (García-Pérez, 2017). The
#' thresholds of a cumulative model are the points where reaching category
#' \eqn{k} has probability one half, \eqn{P(X \ge k \mid \theta) = 1/2},
#' often called Thurstone or Thurstonian thresholds (Linacre, 2003). The step parameters of
#' an adjacent-category model are the points where two adjacent categories are
#' equally probable, \eqn{P(X = k \mid \theta) = P(X = k - 1 \mid \theta)},
#' and those of the continuation-ratio model the points where
#' \eqn{P(X \ge k \mid X \ge k - 1, \theta) = 1/2}; neither is a
#' Thurstonian threshold. `"li_mean"`, `"li_median"` and `"li_trimmed"` are
#' computed from the parameters of the fitted model, as Ali et al. defined
#' them, so they summarize Thurstonian thresholds in cumulative models and
#' step parameters in the others, and are not comparable across the two.
#' `"raykov_pusic"` and `"li_irf"` are defined on the response curves and have
#' the same meaning in every model for which they are offered. The Thurstonian thresholds of any model
#' are the `"median"` locations of [category_locations()], which are also
#' `rp_locations(x, p = 1/2)` and the category locations that [item_map()]
#' draws by default.
#'
#' In cumulative models all the indices coincide when the thresholds are
#' symmetric around their mean. For a dichotomous item every index is its
#' difficulty \eqn{b}; with a lower asymptote (3PL) the indices refer to the
#' response function without guessing.
#'
#' **Linear factor model.** `"ferrando"` is the point where the expected item
#' score equals the midpoint of the response format (Ferrando, 2009, Equation
#' 3). With the item score \eqn{X_j = \nu_j + \lambda_j \eta + \varepsilon_j},
#' response limits \eqn{m_j} and \eqn{M_j}, and a factor of mean \eqn{\kappa}
#' and variance \eqn{\psi},
#' \deqn{b_j = \frac{(m_j + M_j) / 2 - \nu_j - \lambda_j \kappa}
#'   {\lambda_j \sqrt{\psi}}.}
#' With scores rescaled to run from 0 to 1 and a standardized factor this is
#' \eqn{(1/2 - \nu_j) / \lambda_j}, as Ferrando wrote it; the general form
#' gives the same location under any identification of the factor.
#'
#' **Continuous response model.** `"crm"` is the difficulty \eqn{b} of the
#' continuous response model (Samejima, 1973) in the parameterization of Wang
#' and Zeng (1998): the point where the median response is the midpoint of the
#' response format. See [itempars()] and [crm_transform()].
#'
#' @return An object of class `itemloc`. Use [as.data.frame()] to obtain the
#'   locations as a data frame and [coef()] to obtain them as a matrix.
#'
#' @references
#' Ali, U. S., Chang, H.-H., & Anderson, C. J. (2015). *Location indices for
#' ordinal polytomous items based on item response theory* (Research Report
#' No. RR-15-20). Educational Testing Service. \doi{10.1002/ets2.12065}
#'
#' Ferrando, P. J. (2009). Difficulty, discrimination, and information indices
#' in the linear factor analysis model for continuous item responses. *Applied
#' Psychological Measurement, 33*(1), 9-24. \doi{10.1177/0146621608314608}
#'
#' García-Pérez, M. A. (2017). An analysis of (dis)ordered categories,
#' thresholds, and crossings in difference and divide-by-total IRT models for
#' ordered responses. *The Spanish Journal of Psychology, 20*, Article E10.
#' \doi{10.1017/sjp.2017.11}
#'
#' Linacre, J. M. (2003). Estimating 50% cumulative probability
#' (Rasch-Thurstone) thresholds. *Rasch Measurement Transactions, 16*(4), 901.
#' <https://www.rasch.org/rmt/rmt164e.htm>
#'
#' Raykov, T., & Pusic, M. (2023). Evaluation of polytomous item locations in
#' multicomponent measuring instruments: A note on a latent variable modeling
#' procedure. *Educational and Psychological Measurement, 83*(3), 630-641.
#' \doi{10.1177/00131644211072829}
#'
#' Raykov, T., & Pusic, M. (2025). A note on evaluation of polytomous item
#' locations with the rating scale model and testing its fit. *Educational and
#' Psychological Measurement, 85*(3), 527-538.
#' \doi{10.1177/00131644241259026}
#'
#' Samejima, F. (1973). Homogeneous case of the continuous response model.
#' *Psychometrika, 38*(2), 203-219. \doi{10.1007/BF02291114}
#'
#' Wang, T., & Zeng, L. (1998). Item parameter estimation for a continuous
#' response model using an EM algorithm. *Applied Psychological Measurement,
#' 22*(4), 333-344. \doi{10.1177/014662169802200402}
#'
#' @examples
#' pars <- data.frame(
#'   item = c("i1", "i2"),
#'   a = c(1.2, 0.8),
#'   b1 = c(-1.5, -0.5), b2 = c(0, 0.4), b3 = c(1.1, 2.3)
#' )
#' loc <- item_locations(itempars("grm", pars))
#' loc
#' as.data.frame(loc)
#'
#' @examplesIf requireNamespace("lavaan", quietly = TRUE)
#' # a fitted model carries the covariance matrix of its parameters, so the
#' # locations have standard errors and confidence intervals
#' fit <- lavaan::cfa("attitude =~ Comfort + Work + Future + Benefit",
#'                    data = science, ordered = TRUE, std.lv = TRUE)
#' loc_fit <- item_locations(as_itempars(fit),
#'                           index = c("raykov_pusic", "li_irf"))
#' as.data.frame(loc_fit)
#' @export
item_locations <- function(x, index = "all", theta_metric = "standardized",
                           se = "delta", level = 0.95) {
  .check_itempars(x)
  available <- .item_indices(x$family)
  if (!is.character(index) || length(index) < 1L) {
    stop("`index` must be a character vector.", call. = FALSE)
  }
  if (identical(index, "all")) {
    index <- available
  } else {
    unknown <- setdiff(index, available)
    if (length(unknown) > 0L) {
      stop("Unknown or unavailable `index`: ",
           paste(unknown, collapse = ", "), ". Available for this model: ",
           paste(available, collapse = ", "), ".", call. = FALSE)
    }
    index <- unique(index)
  }
  if (!is.character(theta_metric) || length(theta_metric) != 1L ||
      !theta_metric %in% c("standardized", "model")) {
    stop("`theta_metric` must be \"standardized\" or \"model\".",
         call. = FALSE)
  }
  model_metric <- identical(theta_metric, "model")
  se <- .check_se(se)
  .check_level(level)

  delta <- .use_delta(x, se)
  items <- x$items$item
  est <- matrix(NA_real_, nrow = length(items), ncol = length(index),
                dimnames = list(items, index))
  err <- est
  if (x$family %in% c("linear", "crm")) {
    # the only location of these models is their canonical b
    est[, 1L] <- unlist(.canonical(x)$b)
    if (delta) {
      for (j in seq_along(items)) {
        err[j, 1L] <- .delta_se(x, j, list(.spec_linear(1)),
                                model_metric = model_metric,
                                standardized = est[j, 1L])
      }
    }
  } else {
    models <- .item_models(x, guessing = FALSE)
    for (j in seq_along(items)) {
      for (i in index) {
        est[j, i] <- .item_locator(i, models[[j]])
      }
      if (delta) {
        specs <- lapply(index, function(i) {
          .item_spec(i, models[[j]], est[j, i])
        })
        err[j, ] <- .delta_se(x, j, specs, guessing = FALSE,
                              model_metric = model_metric,
                              standardized = est[j, ])
      }
    }
  }
  if (model_metric) {
    # eta = kappa + sqrt(psi) theta, item by item
    lv <- .lv_moments(x)
    est <- lv$mean + lv$sd * est
  }
  locations <- data.frame(
    item = rep(items, times = length(index)),
    index = rep(index, each = length(items)),
    estimate = as.vector(est),
    stringsAsFactors = FALSE
  )
  locations <- .add_intervals(locations, as.vector(err), level)
  .new_itemloc(locations, type = "item", x = x,
               se = if (delta) "delta" else "none", level = level,
               metric = theta_metric)
}

# How each whole-item index depends on the parameters, for the delta method:
# a linear combination of the category parameters or the root of an equation.
.item_spec <- function(index, it, estimate) {
  b <- it$b
  m <- it$m
  w <- numeric(m)
  ord <- order(b)
  switch(
    index,
    raykov_pusic = if (identical(it$family, "cumulative")) {
      w[1L] <- 1 / 2
      w[m] <- w[m] + 1 / 2
    } else {
      w[] <- 1 / m
    },
    li_mean = w[] <- 1 / m,
    li_median = if (m %% 2L == 1L) {
      w[ord[(m + 1L) / 2L]] <- 1
    } else {
      w[ord[m / 2L + 0:1]] <- 1 / 2
    },
    li_trimmed = if (m < 3L) {
      w[] <- 1 / m
    } else {
      w[ord[-c(1L, m)]] <- 1 / (m - 2L)
    },
    li_irf = return(.spec_root(.eq_score(m / 2), estimate)),
    stop("Internal error: unknown index \"", index, "\".", call. = FALSE)
  )
  .spec_linear(w)
}

.item_indices <- function(family) {
  switch(
    family,
    linear = "ferrando",
    crm = "crm",
    cumulative = ,
    adjacent = c("raykov_pusic", "li_mean", "li_median", "li_trimmed",
                 "li_irf"),
    # the intersection of the extreme categories is published for cumulative
    # and adjacent-category models only
    c("li_mean", "li_median", "li_trimmed", "li_irf")
  )
}

# One whole-item locator for an item model built without lower asymptote: the
# indices refer to the response function without guessing.
.item_locator <- function(index, it) {
  b <- it$b
  m <- it$m
  switch(
    index,
    raykov_pusic = .extremes_intersection(it),
    li_mean = mean(b),
    li_median = stats::median(b),
    li_trimmed = if (m < 3L) mean(b) else mean(sort(b)[-c(1L, m)]),
    li_irf = .li_irf(it),
    stop("Internal error: unknown index \"", index, "\".", call. = FALSE)
  )
}

# theta where P(X = 0 | theta) = P(X = m | theta).
# Cumulative model with a symmetric response function F:
#   1 - F(a (theta - b_1)) = F(a (theta - b_m))  =>  theta = (b_1 + b_m) / 2
#   (Raykov & Pusic, 2023).
# Adjacent-category model: P(X = m) / P(X = 0) = exp(D a (m theta - sum b)),
#   which equals 1 at theta = mean(b). For the rating scale model written as
#   P(X = k) proportional to exp(k a theta + k b + d_k), the steps are
#   -(b + d_k - d_{k-1}) / a and their mean is -(m b + d_m) / (m a), Equation
#   4 of Raykov and Pusic (2025).
.extremes_intersection <- function(it) {
  switch(
    it$family,
    cumulative = (it$b[1L] + it$b[it$m]) / 2,
    adjacent = mean(it$b),
    stop("Internal error: the intersection of the extreme categories is ",
         "not offered for the ", it$family, " family.", call. = FALSE)
  )
}

# Ali et al. (2015), Equation 16: theta such that E(X | theta) = m / 2, with
# E(X | theta) = sum_k P(X >= k | theta) for scores 0, ..., m. In a cumulative
# model the root lies between the lowest and the highest threshold: at the
# lowest threshold no term exceeds 1/2 and at the highest none is below 1/2.
.li_irf <- function(it) {
  b <- it$b
  m <- it$m
  lo <- min(b)
  hi <- max(b)
  if (hi - lo < sqrt(.Machine$double.eps) &&
      (identical(it$family, "cumulative") || identical(it$family, "adjacent") ||
         (m == 1L && identical(it$family, "sequential")))) {
    return(mean(b))
  }
  f <- function(theta) .im_score(it, theta) - m / 2
  if (identical(it$family, "cumulative")) {
    return(stats::uniroot(f, lower = lo, upper = hi, tol = 1e-12)$root)
  }
  .solve_theta(f, it$lower, it$upper)
}

# Argument checks shared by the locators ---------------------------------------

.check_itempars <- function(x) {
  if (!inherits(x, "itempars")) {
    stop("`x` must be an itempars object; see `as_itempars()` and ",
         "`itempars()`.", call. = FALSE)
  }
  invisible(TRUE)
}

# Locations defined on category probabilities do not exist for continuous
# responses.
.check_categorical <- function(x, what) {
  if (x$family %in% c("linear", "crm")) {
    stop(what, " is not defined for the continuous responses of model \"",
         x$model, "\"; see `item_locations()`.", call. = FALSE)
  }
  invisible(TRUE)
}

.check_se <- function(se) {
  if (!is.character(se) || length(se) != 1L || !se %in% c("delta", "none")) {
    stop("`se` must be \"delta\" or \"none\".", call. = FALSE)
  }
  se
}

.check_level <- function(level) {
  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
      level <= 0 || level >= 1) {
    stop("`level` must be a single number between 0 and 1.", call. = FALSE)
  }
  invisible(TRUE)
}
