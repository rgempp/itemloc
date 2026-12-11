#' Response-probability locations
#'
#' Locates each score category at the point of the latent continuum where a
#' response has a given probability, as in item mapping and in the Bookmark
#' standard-setting procedure. Each location, such as an RP50 or an RP67, is
#' reported with its standard error and confidence interval.
#'
#' @param x An `itempars` object, from [as_itempars()] or [itempars()], for a
#'   model with ordered categories.
#' @param p Response probabilities, each strictly between 0 and 1. The default
#'   is 2/3 (RP67). A vector gives one set of locations per probability.
#' @param event `"cumulative"` (default) locates reaching category \eqn{k} or
#'   a higher one, \eqn{P(X \ge k \mid \theta) = p}; in a dichotomous item
#'   this is the correct response. `"category"` locates each single category,
#'   \eqn{P(X = k \mid \theta) = p}; see Details.
#' @param guessing Only for items with a lower asymptote \eqn{c} (3PL).
#'   `"adjusted"` (default) applies `p` to the response function without
#'   guessing, \eqn{F(a (\theta - b)) = p}, so that the observed probability
#'   at the location is \eqn{c + (1 - c) p}. `"raw"` applies `p` to the
#'   observed probability, \eqn{c + (1 - c) F(a (\theta - b)) = p}, which has
#'   no solution when \eqn{p \le c}.
#' @param se Standard errors: `"delta"` (default), by the delta method, or
#'   `"none"`; see [item_locations()]. With `event = "category"`, the peak of
#'   a category curve that does not reach `p` has no standard error.
#' @param level Confidence level of the intervals.
#'
#' @details
#' **Cumulative event.** In cumulative models the location has the closed
#' form \eqn{b_k + F^{-1}(p) / a}; with the logistic response function,
#' \eqn{b_k + \ln[p / (1 - p)] / (D a)} (Beretvas, 2004). With `p = 1/2` the
#' locations are the thresholds \eqn{b_k}. With `p = 2/3` and
#' `guessing = "adjusted"` the location of a dichotomous item is
#' \eqn{b + \ln 2 / (D a)}, the point where the information of the correct
#' response is maximal (Huynh, 1998). In adjacent-category and
#' continuation-ratio models the location is found numerically; \eqn{P(X \ge
#' k \mid \theta)} is monotone in \eqn{\theta}, so it is unique. In these
#' models the locations with `p = 1/2` are the Thurstonian thresholds of the
#' item and not its step parameters, which are the points where two adjacent
#' categories are equally probable; see [category_locations()].
#'
#' **Category event.** The curve of the lowest category decreases and that of
#' the highest category increases with \eqn{\theta} (for a positive
#' discrimination), so each has a single location. The curve of an
#' intermediate category has an interior maximum: when the maximum reaches
#' `p` there are two locations, reported with `side = "rising"` (the curve
#' goes up through `p` as \eqn{\theta} increases) and `side = "falling"`;
#' when it does not, the point of the maximum is reported with
#' `side = "peak"`.
#'
#' **Metric.** The locations refer to the standardized latent variable, with
#' mean 0 and variance 1, whatever the way in which the fitted model was
#' identified; see the section on the metric of [item_locations()].
#'
#' **Standard errors.** A response-probability location is a function of the
#' estimated item parameters, with `p` fixed, and its standard error is
#' obtained by the delta method from their covariance matrix. The gradient
#' follows from the implicit function theorem applied to the equation that
#' defines the location, \eqn{P(X \ge k \mid \theta) = p} or
#' \eqn{P(X = k \mid \theta) = p}. See the section on standard errors of
#' [item_locations()].
#'
#' @return An object of class `itemloc`. [as.data.frame()] gives one row per
#'   item, category, probability and side, with the columns `item`,
#'   `category`, `p`, `event`, `side`, `estimate`, `se`, `lower` and `upper`.
#'   Locations without solution are `NA`.
#'
#' @references
#' Beretvas, S. N. (2004). Comparison of bookmark difficulty locations under
#' different item response models. *Applied Psychological Measurement, 28*(1),
#' 25-47. \doi{10.1177/0146621603259903}
#'
#' Huynh, H. (1998). On score locations of binary and partial credit items and
#' their applications to item mapping and criterion-referenced interpretation.
#' *Journal of Educational and Behavioral Statistics, 23*(1), 35-56.
#' \doi{10.3102/10769986023001035}
#'
#' @examples
#' pars <- data.frame(
#'   item = c("i1", "i2"),
#'   a = c(1.2, 0.8),
#'   b1 = c(-1.5, -0.5), b2 = c(0, 0.4), b3 = c(1.1, 2.3)
#' )
#' ip <- itempars("grm", pars)
#' rp_locations(ip)
#' as.data.frame(rp_locations(ip, p = c(1/2, 2/3, 4/5)))
#'
#' # a multiple-choice item under the 3PL model
#' mc <- itempars("3pl", data.frame(item = "mc1", a = 1.1, b = 0.3, c = 0.2))
#' rp_locations(mc)                     # 0.3 + log(2) / 1.1
#' rp_locations(mc, guessing = "raw")
#'
#' @examplesIf requireNamespace("lavaan", quietly = TRUE)
#' # RP67 locations of a fitted model, with standard errors and confidence
#' # intervals
#' fit <- lavaan::cfa("attitude =~ Comfort + Work + Future + Benefit",
#'                    data = science, ordered = TRUE, std.lv = TRUE)
#' as.data.frame(rp_locations(as_itempars(fit), p = 2/3))
#' @export
rp_locations <- function(x, p = 2 / 3, event = "cumulative",
                         guessing = "adjusted", se = "delta", level = 0.95) {
  .check_itempars(x)
  .check_categorical(x, "A response-probability location")
  if (!is.numeric(p) || length(p) < 1L || anyNA(p) || any(p <= 0) ||
      any(p >= 1)) {
    stop("`p` must contain probabilities strictly between 0 and 1.",
         call. = FALSE)
  }
  p <- unique(p)
  event <- match.arg(event, c("cumulative", "category"))
  guessing <- match.arg(guessing, c("adjusted", "raw"))
  se <- .check_se(se)
  .check_level(level)

  delta <- .use_delta(x, se)
  raw <- identical(guessing, "raw")
  models <- .item_models(x, guessing = raw)
  qf <- .link_quantile(x$link, x$D)
  rows <- list()
  err <- list()
  no_solution <- FALSE
  for (j in seq_along(models)) {
    it <- models[[j]]
    categories <- if (identical(event, "cumulative")) seq_len(it$m) else 0:it$m
    specs <- list()
    for (k in categories) {
      for (pp in p) {
        if (identical(event, "cumulative")) {
          sol <- .rp_cumulative(it, k, pp, qf)
          eq <- .eq_cumulative(k, pp)
        } else {
          sol <- .rp_category(it, k, pp)
          eq <- .eq_category(k, pp)
        }
        no_solution <- no_solution || anyNA(sol$estimate)
        rows[[length(rows) + 1L]] <- data.frame(
          item = names(models)[j], category = k, p = pp, event = event,
          side = sol$side, estimate = sol$estimate,
          stringsAsFactors = FALSE
        )
        for (r in seq_along(sol$estimate)) {
          # the peak of a curve that does not reach p is not a root of eq
          specs[[length(specs) + 1L]] <- if (identical(sol$side[r], "peak")) {
            .spec_none()
          } else {
            .spec_root(eq, sol$estimate[r])
          }
        }
      }
    }
    err[[j]] <- if (delta) {
      .delta_se(x, j, specs, guessing = raw)
    } else {
      rep(NA_real_, length(specs))
    }
  }
  if (no_solution) {
    warning("Some locations have no solution because `p` does not exceed the ",
            "lower asymptote of the item; they are NA. See `guessing`.",
            call. = FALSE)
  }
  locations <- .add_intervals(do.call(rbind, rows), unlist(err), level)
  rownames(locations) <- NULL
  .new_itemloc(locations, type = "rp", x = x,
               se = if (delta) "delta" else "none", level = level,
               extra = list(event = event, guessing = guessing, p = p))
}

# theta with P(X >= k | theta) = p, for an item model `it`.
.rp_cumulative <- function(it, k, p, qf) {
  side <- NA_character_
  if (identical(it$family, "cumulative")) {
    if (p <= it$c) {
      return(list(estimate = NA_real_, side = side))
    }
    # c + (1 - c) F(a (theta - b_k)) = p
    return(list(
      estimate = it$b[k] + qf((p - it$c) / (1 - it$c)) / it$a,
      side = side
    ))
  }
  f <- function(theta) .im_cum(it, theta)[k] - p
  list(estimate = .solve_theta(f, it$lower, it$upper), side = side)
}

# theta with P(X = k | theta) = p, for k = 0, ..., m.
.rp_category <- function(it, k, p) {
  m <- it$m
  f <- function(theta) it$probs(theta)[k + 1L] - p
  increasing <- is.na(it$a) || it$a > 0
  rising <- if (increasing) "rising" else "falling"
  falling <- if (increasing) "falling" else "rising"
  if (k == m || k == 0L) {
    # monotone curves; with a lower asymptote the correct response never
    # falls below c and the incorrect one never exceeds 1 - c
    if ((k == m && p <= it$c) || (k == 0L && p >= 1 - it$c)) {
      return(list(estimate = NA_real_, side = if (k == m) rising else falling))
    }
    return(list(estimate = .solve_theta(f, it$lower, it$upper),
                side = if (k == m) rising else falling))
  }
  # intermediate category: unimodal curve
  span <- 1.25 * it$span
  peak <- stats::optimize(f, lower = min(it$b) - span,
                          upper = max(it$b) + span,
                          maximum = TRUE, tol = 1e-10)
  if (peak$objective < 0) {
    return(list(estimate = peak$maximum, side = "peak"))
  }
  left <- .solve_side(f, peak$maximum, -1)
  right <- .solve_side(f, peak$maximum, 1)
  list(estimate = c(left, right), side = c("rising", "falling"))
}

# Root of f on one side of a point where f is non-negative; f goes to -p far
# from the peak, so the interval is doubled until the sign changes.
.solve_side <- function(f, peak, direction) {
  step <- 1
  repeat {
    end <- peak + direction * step
    if (f(end) < 0) {
      break
    }
    step <- step * 2
    if (step > 1e6) {
      return(NA_real_)
    }
  }
  stats::uniroot(f, lower = min(peak, end), upper = max(peak, end),
                 tol = 1e-12)$root
}
