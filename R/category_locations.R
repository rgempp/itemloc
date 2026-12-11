#' Category locations
#'
#' Locates each score category of an item in four ways: by the parameter of
#' the model and by the three kinds of threshold that the package
#' 'psychotools' calls `"mode"`, `"median"` and `"mean"`. Here they are
#' computed for every model with ordered categories, each with its standard
#' error and confidence interval.
#'
#' @param x An `itempars` object, from [as_itempars()] or [itempars()], for a
#'   model with ordered categories.
#' @param type Locations to compute: `"all"` (default) or any of
#'   `"parameter"`, `"mode"`, `"median"` and `"mean"`. See Details.
#' @param se Standard errors: `"delta"` (default), by the delta method, or
#'   `"none"`; see [item_locations()].
#' @param level Confidence level of the intervals.
#'
#' @details
#' For an item with scores \eqn{0, \dots, m} there is one location of each
#' type for every category \eqn{k = 1, \dots, m}.
#'
#' * `"parameter"`: the category parameter of the model for the standardized
#'   latent variable, that is, the threshold \eqn{b_k} of a cumulative model
#'   or the step parameter of an adjacent-category or continuation-ratio
#'   model (see [itempars()]). A generic model (`model = "custom"`) has none.
#' * `"mode"`: the point where the curves of two adjacent categories
#'   intersect, \eqn{P(X = k \mid \theta) = P(X = k - 1 \mid \theta)}. In
#'   adjacent-category models it is the step parameter. In the other models
#'   it is found numerically and may not exist, because a category can be
#'   less probable than its neighbor at every level of the latent variable, or
#'   at every level where either of them has a non-negligible probability; the
#'   location is then `NA`. Like step parameters, these locations need not be
#'   ordered.
#' * `"median"`: the point where reaching category \eqn{k} or a higher one
#'   has probability one half, \eqn{P(X \ge k \mid \theta) = 1/2}, often
#'   called the Thurstone or Thurstonian threshold (Linacre, 2003). In
#'   cumulative models it is the threshold \eqn{b_k}; in adjacent-category and
#'   continuation-ratio models it is found numerically and differs from the
#'   step parameter (García-Pérez, 2017). It is the same location as
#'   `rp_locations(x, p = 1/2)`, and the one that [item_map()] draws by
#'   default.
#' * `"mean"`: the point where the expected item score is halfway between two
#'   adjacent scores, \eqn{E(X \mid \theta) = k - 1/2}.
#'
#' All the locations refer to the standardized latent variable, with mean 0
#' and variance 1, whatever the way in which the fitted model was identified;
#' see the section on the metric of [item_locations()].
#'
#' The `"median"` and `"mean"` locations are always ordered. For a
#' dichotomous item the four locations coincide with its difficulty; with a
#' lower asymptote (3PL) they refer to the response function without
#' guessing.
#'
#' @return An object of class `itemloc`. [as.data.frame()] gives one row per
#'   item, category and type, with the columns `item`, `category`, `type`,
#'   `estimate`, `se`, `lower` and `upper`; [coef()] gives a matrix with one
#'   row per item category and one column per type.
#'
#' @references
#' García-Pérez, M. A. (2017). An analysis of (dis)ordered categories,
#' thresholds, and crossings in difference and divide-by-total IRT models for
#' ordered responses. *The Spanish Journal of Psychology, 20*, Article E10.
#' \doi{10.1017/sjp.2017.11}
#'
#' Linacre, J. M. (2003). Estimating 50% cumulative probability
#' (Rasch-Thurstone) thresholds. *Rasch Measurement Transactions, 16*(4), 901.
#' <https://www.rasch.org/rmt/rmt164e.htm>
#'
#' @seealso [rp_locations()] for response-probability locations at any
#'   probability, [item_locations()] for whole-item locations and for the
#'   standard errors.
#'
#' @examples
#' steps <- data.frame(item = c("u", "v"), b1 = c(-0.9, 0.6), b2 = c(0.4, 0.1))
#' category_locations(itempars("pcm", steps))
#'
#' pars <- data.frame(item = "i1", a = 1.2, b1 = -1.5, b2 = 0, b3 = 1.1)
#' as.data.frame(category_locations(itempars("grm", pars), type = "mean"))
#'
#' @examplesIf requireNamespace("lavaan", quietly = TRUE)
#' # Thurstonian thresholds of a fitted model, with standard errors and
#' # confidence intervals
#' fit <- lavaan::cfa("attitude =~ Comfort + Work + Future + Benefit",
#'                    data = science, ordered = TRUE, std.lv = TRUE)
#' as.data.frame(category_locations(as_itempars(fit), type = "median"))
#' @export
category_locations <- function(x, type = "all", se = "delta", level = 0.95) {
  .check_itempars(x)
  .check_categorical(x, "A category location")
  available <- c("parameter", "mode", "median", "mean")
  if (identical(x$family, "custom")) {
    available <- setdiff(available, "parameter")
  }
  if (!is.character(type) || length(type) < 1L) {
    stop("`type` must be a character vector.", call. = FALSE)
  }
  if (identical(type, "all")) {
    type <- available
  } else {
    unknown <- setdiff(type, available)
    if (length(unknown) > 0L) {
      stop("Unknown or unavailable `type`: ", paste(unknown, collapse = ", "),
           ". Available for this model: ", paste(available, collapse = ", "),
           ".", call. = FALSE)
    }
    type <- unique(type)
  }
  se <- .check_se(se)
  .check_level(level)

  delta <- .use_delta(x, se)
  models <- .item_models(x, guessing = FALSE)
  qf <- .link_quantile(x$link, x$D)
  rows <- vector("list", length(models))
  for (j in seq_along(models)) {
    it <- models[[j]]
    est <- vapply(type, function(tp) {
      vapply(seq_len(it$m), function(k) .category_locator(tp, it, k, qf),
             numeric(1))
    }, numeric(it$m))
    rows[[j]] <- data.frame(
      item = names(models)[j],
      category = rep(seq_len(it$m), times = length(type)),
      type = rep(type, each = it$m),
      estimate = as.vector(est),
      stringsAsFactors = FALSE
    )
    rows[[j]]$se <- if (delta) {
      specs <- lapply(seq_len(nrow(rows[[j]])), function(r) {
        .category_spec(rows[[j]]$type[r], it, rows[[j]]$category[r],
                       rows[[j]]$estimate[r])
      })
      .delta_se(x, j, specs, guessing = FALSE)
    } else {
      NA_real_
    }
  }
  locations <- do.call(rbind, rows)
  if (anyNA(locations$estimate)) {
    warning("Some \"mode\" locations do not exist: the curves of those ",
            "adjacent categories do not intersect; they are NA.",
            call. = FALSE)
  }
  locations <- .add_intervals(locations, locations$se, level)
  rownames(locations) <- NULL
  .new_itemloc(locations, type = "category", x = x,
               se = if (delta) "delta" else "none", level = level)
}

# How each category location depends on the parameters, for the delta method.
.category_spec <- function(type, it, k, estimate) {
  if (is.na(estimate)) {
    return(.spec_none())
  }
  unit <- numeric(it$m)
  unit[k] <- 1
  closed_mode <- identical(it$family, "adjacent") ||
    (it$m == 1L && identical(it$family, "cumulative"))
  switch(
    type,
    parameter = .spec_linear(unit),
    mode = if (closed_mode) {
      .spec_linear(unit)
    } else {
      .spec_root(.eq_mode(k), estimate)
    },
    median = .spec_root(.eq_cumulative(k, 0.5), estimate),
    mean = .spec_root(.eq_score(k - 0.5), estimate),
    stop("Internal error: unknown type \"", type, "\".", call. = FALSE)
  )
}

# One category location of category k = 1, ..., m of an item model built
# without lower asymptote.
.category_locator <- function(type, it, k, qf) {
  switch(
    type,
    parameter = it$b[k],
    mode = .category_mode(it, k),
    median = .rp_cumulative(it, k, 0.5, qf)$estimate,
    mean = .solve_theta(function(theta) .im_score(it, theta) - (k - 0.5),
                        it$lower, it$upper),
    stop("Internal error: unknown type \"", type, "\".", call. = FALSE)
  )
}

# theta with P(X = k | theta) = P(X = k - 1 | theta).
#
# Adjacent-category models: P(X = k) / P(X = k - 1) = exp(D a (theta - b_k)),
# which equals 1 at the step parameter b_k.
#
# Other models: root of g(theta) = log P(X = k) - log P(X = k - 1). In a
# cumulative model with a log-concave response density (logistic, normal) g is
# monotone, so the root is unique when it exists. It need not exist: in the
# logistic graded response model g tends to finite limits at both ends, which
# have the same sign when one of the two categories is too narrow, and in the
# continuation-ratio model g(theta) < D a (b_{k+1} - b_k) for k < m. The root
# is searched where the response function is away from its asymptotes; a
# change of sign outside that region has no practical meaning and is reported
# as no solution.
.category_mode <- function(it, k) {
  if (identical(it$family, "adjacent")) {
    return(it$b[k])
  }
  if (it$m == 1L && identical(it$family, "cumulative")) {
    return(it$b[1L])
  }
  g <- function(theta) {
    p <- it$probs(theta)
    log(p[k + 1L]) - log(p[k])
  }
  # In a cumulative model the two categories depend on the thresholds k - 1,
  # k and k + 1 only; elsewhere every category parameter may matter.
  near <- if (identical(it$family, "cumulative")) {
    it$b[max(k - 1L, 1L):min(k + 1L, it$m)]
  } else {
    it$b
  }
  lo <- min(near) - it$span
  hi <- max(near) + it$span
  mid <- (lo + hi) / 2
  lo <- .first_finite(g, lo, mid)
  hi <- .first_finite(g, hi, mid)
  if (is.na(lo) || is.na(hi) || g(lo) * g(hi) > 0) {
    return(NA_real_)
  }
  stats::uniroot(g, lower = lo, upper = hi, tol = 1e-12)$root
}

# Moves `from` towards `to` until g is finite: far in the tails a category
# probability can underflow to zero.
.first_finite <- function(g, from, to) {
  for (i in seq_len(40L)) {
    if (is.finite(g(from))) {
      return(from)
    }
    from <- (from + to) / 2
  }
  NA_real_
}
