#' Transform bounded continuous scores for the continuous response model
#'
#' Applies the logit transformation under which the continuous response model
#' (Samejima, 1973) becomes a linear factor model, so that it can be fitted
#' with any program for factor analysis and read with [as_itempars()].
#'
#' @param x A numeric vector, matrix or data frame with the item scores, one
#'   column per item.
#' @param min,max Limits of the response format: the lowest and the highest
#'   possible score, not the lowest and the highest observed score. A single
#'   number each when all the items share the format, or one value per column
#'   of `x`.
#' @param adjust What to do with scores equal to `min` or `max`, whose
#'   transformation is not finite. `NULL` (default) stops with an error when
#'   there are any. A positive number moves those scores inward by that
#'   amount, in the units of the score, before transforming them: `min`
#'   becomes `min + adjust` and `max` becomes `max - adjust`.
#'
#' @details
#' For a score \eqn{X} with limits \eqn{m} and \eqn{M}, the transformed score
#' is \deqn{Z = \ln\left(\frac{X - m}{M - X}\right).}
#' Under the continuous response model in the parameterization of Wang and
#' Zeng (1998), \eqn{Z} given \eqn{\theta} is normal with mean
#' \eqn{\alpha (\theta - b)} and variance \eqn{\alpha^2 / a^2}, which is a
#' linear factor model with loading \eqn{\alpha}, intercept \eqn{-\alpha b}
#' and residual standard deviation \eqn{\alpha / a}. \eqn{Z = 0} corresponds to
#' the midpoint of the response format.
#'
#' The model is defined for scores strictly between the limits. Moving the
#' scores at the limits inward is arbitrary, and the amount chosen affects the
#' estimates, more so the more responses there are at the limits; for that
#' reason no adjustment is made unless `adjust` is given. The package
#' 'EstCRM' moves them by 0.01, which is `adjust = 0.01` here.
#'
#' @return An object like `x` with the transformed scores. Missing values are
#'   kept.
#'
#' @references
#' Samejima, F. (1973). Homogeneous case of the continuous response model.
#' *Psychometrika, 38*(2), 203-219. \doi{10.1007/BF02291114}
#'
#' Wang, T., & Zeng, L. (1998). Item parameter estimation for a continuous
#' response model using an EM algorithm. *Applied Psychological Measurement,
#' 22*(4), 333-344. \doi{10.1177/014662169802200402}
#'
#' @seealso [as_itempars()] with `family = "crm"`, and [itempars()] with
#'   `model = "crm"`.
#'
#' @examples
#' # visual analogue items scored from 0 to 100
#' vas <- data.frame(v1 = c(12, 55, 80.5, 97), v2 = c(30, 41, 66, 100))
#' try(crm_transform(vas, min = 0, max = 100))    # a response at the limit
#' crm_transform(vas, min = 0, max = 100, adjust = 0.5)
#' @export
crm_transform <- function(x, min, max, adjust = NULL) {
  if (missing(min) || missing(max)) {
    stop("`min` and `max`, the limits of the response format, are needed.",
         call. = FALSE)
  }
  lo <- min
  hi <- max
  is_df <- is.data.frame(x)
  is_vec <- is.null(dim(x))
  if (is_df) {
    if (!all(vapply(x, is.numeric, logical(1)))) {
      stop("All the columns of `x` must be numeric.", call. = FALSE)
    }
    z <- as.matrix(x)
  } else if (is.numeric(x)) {
    z <- if (is_vec) matrix(x, ncol = 1L) else x
  } else {
    stop("`x` must be a numeric vector, matrix or data frame.", call. = FALSE)
  }
  p <- ncol(z)
  expand <- function(v, name) {
    if (!is.numeric(v) || anyNA(v) || !length(v) %in% c(1L, p)) {
      stop("`", name, "` must be a single number or one number per column ",
           "of `x`.", call. = FALSE)
    }
    rep_len(v, p)
  }
  lo <- expand(lo, "min")
  hi <- expand(hi, "max")
  if (any(lo >= hi)) {
    stop("`min` must be below `max`.", call. = FALSE)
  }
  if (!is.null(adjust)) {
    if (!is.numeric(adjust) || length(adjust) != 1L || is.na(adjust) ||
        adjust <= 0 || any(adjust >= (hi - lo) / 2)) {
      stop("`adjust` must be a single positive number, smaller than half the ",
           "width of the response format.", call. = FALSE)
    }
  }
  labels <- colnames(z)
  if (is.null(labels)) {
    labels <- as.character(seq_len(p))
  }
  for (j in seq_len(p)) {
    v <- z[, j]
    if (any(v < lo[j] | v > hi[j], na.rm = TRUE)) {
      stop("Column ", labels[j], " has scores outside the limits of the ",
           "response format (", lo[j], ", ", hi[j], ").", call. = FALSE)
    }
    at_lo <- !is.na(v) & v == lo[j]
    at_hi <- !is.na(v) & v == hi[j]
    if (any(at_lo) || any(at_hi)) {
      if (is.null(adjust)) {
        stop("Column ", labels[j], " has ", sum(at_lo) + sum(at_hi),
             " scores at the limits of the response format, whose ",
             "transformation is not finite. The continuous response model ",
             "is defined for scores strictly between the limits; see ",
             "`adjust` to move them inward.", call. = FALSE)
      }
      v[at_lo] <- lo[j] + adjust
      v[at_hi] <- hi[j] - adjust
    }
    z[, j] <- log((v - lo[j]) / (hi[j] - v))
  }
  if (is_df) {
    out <- x
    out[] <- as.data.frame(z)
    out
  } else if (is_vec) {
    out <- as.vector(z)
    names(out) <- names(x)
    out
  } else {
    z
  }
}
