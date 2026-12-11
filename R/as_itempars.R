#' Read item parameters from a fitted model
#'
#' `as_itempars()` extracts from a fitted model the parameters needed to locate
#' its items and returns them as an `itempars` object. No model is re-estimated.
#'
#' @param x A fitted model: a single-group 'lavaan' fit whose indicators are
#'   all ordinal or all continuous; a unidimensional 'mirt' model (class
#'   `SingleGroupClass`); the output of a single-group 'Mplus' model read with
#'   `MplusAutomation::readModels()`; or a data frame or matrix of item
#'   parameters, which is passed to [itempars()].
#' @param family For 'lavaan' and 'Mplus' models that cannot be recognized
#'   from the fitted object. `NULL` (default) reads a model with ordinal
#'   indicators as an ordinal factor model and one with continuous indicators
#'   as a linear factor model. `"crm"` declares that the continuous indicators
#'   are scores transformed with [crm_transform()], so that the model is the
#'   continuous response model.
#' @param limits For the linear factor model, the limits of the response
#'   format of the items, which are not estimated: a numeric vector with the
#'   lowest and the highest possible score, such as `c(1, 7)`, when they are
#'   the same for all the items, or a matrix with two columns and one row per
#'   item, with the item names as row names.
#' @param ... For a table of parameters, further arguments of [itempars()];
#'   otherwise not used.
#'
#' @details
#' **Standard errors.** The locations have standard errors when the covariance
#' matrix of the estimated parameters can be read with the model. A 'lavaan'
#' fit carries it unless its standard errors were turned off (`se = "none"`).
#' A 'mirt' model must have been estimated with `SE = TRUE`. An 'Mplus' output must have been produced with
#' `OUTPUT: TECH1 TECH3;`. A table of parameters needs the argument `vcov` of
#' [itempars()]. Otherwise the locations are computed without standard
#' errors, and a message says so.
#'
#' **lavaan, ordinal indicators.** With the latent response
#' \eqn{y^*_j = \nu_j + \lambda_j \eta + \varepsilon_j}, thresholds
#' \eqn{\tau_{jk}}, \eqn{E(\eta) = \kappa}, \eqn{Var(\eta) = \psi} and
#' \eqn{Var(\varepsilon_j) = \theta_{jj}}, the model is a normal-ogive graded
#' response model for the standardized latent variable (Takane & de Leeuw,
#' 1987), with
#' \deqn{a_j = \frac{\lambda_j \sqrt{\psi}}{\sqrt{\theta_{jj}}}, \qquad
#'   b_{jk} = \frac{\tau_{jk} - \nu_j - \lambda_j \kappa}
#'   {\lambda_j \sqrt{\psi}}.}
#' Under the delta parameterization
#' \eqn{\theta_{jj} = \Delta_j^{-2} - \lambda_j^2 \psi}, with \eqn{\Delta_j}
#' the scaling factor of the item; under the theta parameterization
#' \eqn{\theta_{jj}} is a model parameter. No assumption is made about the
#' intercepts, the scaling factors or the way in which the latent variable was
#' identified, so the same locations are obtained with a fixed latent variance,
#' a marker loading or effects coding.
#'
#' **lavaan, continuous indicators.** The model is read as the linear factor
#' model \eqn{X_j = \nu_j + \lambda_j \eta + \varepsilon_j}, whose items are
#' located where the expected score equals the midpoint of the response format
#' (Ferrando, 2009); see [item_locations()]. The intercepts are needed, so the
#' model must have been fitted with a mean structure (`meanstructure = TRUE`
#' in 'lavaan'), and `limits` must give the response format, because the range
#' of the observed scores need not be the range of the format. Again, the
#' location does not depend on how the factor was identified.
#'
#' With `family = "crm"` the indicators are taken to be scores transformed
#' with [crm_transform()], and the linear factor model is read as the
#' continuous response model (Samejima, 1973) in the parameterization of Wang
#' and Zeng (1998): \eqn{\alpha_j = \lambda_j \sqrt{\psi}},
#' \eqn{b_j = -(\nu_j + \lambda_j \kappa) / (\lambda_j \sqrt{\psi})} and
#' \eqn{a_j = \lambda_j \sqrt{\psi} / \sqrt{\theta_{jj}}}. `limits` is not
#' used, because the midpoint of the response format is 0 on the transformed
#' scale.
#'
#' Models with several factors are accepted when every item loads on a single
#' factor; each item is then located on its own factor.
#'
#' **mirt.** The item types read are the dichotomous ones with an upper
#' asymptote of 1 (`"Rasch"`, `"2PL"`, `"3PL"`), `"graded"`, `"grsm"`,
#' `"gpcm"`, `"gpcmIRT"`, `"rsm"`, polytomous `"Rasch"`, `"sequential"` and
#' `"Tutz"`. An `itempars` object holds a single family of models, so
#' cumulative, adjacent-category and continuation-ratio items of the same
#' test are read apart with `items`; dichotomous items without a lower
#' asymptote are the two-category case of every family and are read with any
#' of them. The mean and the variance of the latent variable are read as
#' well, so that models in which 'mirt' estimates the latent variance (the
#' Rasch-type item types) are located for the standardized latent variable
#' like the others. The covariance matrix is the one of `vcov()`, available
#' when the model was estimated with `SE = TRUE`; it refers to the parameters
#' that 'mirt' estimates (slopes and intercepts, and the logit of the lower
#' asymptote), and it is carried to the parameters kept in the object with
#' their linear transformation and, for the lower asymptote, with the
#' Jacobian \eqn{g (1 - g)}. Parameters constrained to be equal share their
#' covariances. Other ordered item types can be located with
#' `itempars(model = "custom")`.
#'
#' **Mplus.** The output is read with `MplusAutomation::readModels()`, and
#' the models read are those of 'lavaan' above (ordinal indicators with a
#' limited-information estimator such as WLSMV, under the delta or the theta
#' parameterization, and continuous indicators) plus the graded response
#' model estimated by maximum likelihood with ordinal indicators, with the
#' logit or the probit link, in which
#' \eqn{P(X_j \ge k \mid \eta) = F(\lambda_j \eta - \tau_{jk})} (Asparouhov &
#' Muthén, 2020, Equations 1 to 3 and 7 to 9). Standard
#' errors need `OUTPUT: TECH1 TECH3;` in the input: TECH1 numbers the free
#' parameters and TECH3 holds their covariance matrix, which is used as
#' printed, also when a constraint of `MODEL CONSTRAINT` (effects coding, for
#' example) makes it singular. Item and factor names are those of the output,
#' in upper case. The estimates are read as printed, with three decimals, so
#' locations computed from 'Mplus' output can differ in the third decimal
#' from those of another program for the same model.
#'
#' @return An object of class `itempars`.
#'
#' @references
#' Asparouhov, T., & Muthén, B. (2020). *IRT in Mplus* (Version 4). Muthén &
#' Muthén. <https://www.statmodel.com/download/MplusIRT.pdf>
#'
#' Ferrando, P. J. (2009). Difficulty, discrimination, and information indices
#' in the linear factor analysis model for continuous item responses. *Applied
#' Psychological Measurement, 33*(1), 9-24. \doi{10.1177/0146621608314608}
#'
#' Samejima, F. (1973). Homogeneous case of the continuous response model.
#' *Psychometrika, 38*(2), 203-219. \doi{10.1007/BF02291114}
#'
#' Takane, Y., & de Leeuw, J. (1987). On the relationship between item response
#' theory and factor analysis of discretized variables. *Psychometrika, 52*(3),
#' 393-408. \doi{10.1007/BF02294363}
#'
#' Wang, T., & Zeng, L. (1998). Item parameter estimation for a continuous
#' response model using an EM algorithm. *Applied Psychological Measurement,
#' 22*(4), 333-344. \doi{10.1177/014662169802200402}
#'
#' @examplesIf requireNamespace("lavaan", quietly = TRUE)
#' # polytomous items: a factor model for ordinal indicators
#' fit <- lavaan::cfa("attitude =~ Comfort + Work + Future + Benefit",
#'                    data = science, ordered = TRUE, std.lv = TRUE)
#' ip <- as_itempars(fit)
#' ip
#' item_locations(ip)
#'
#' # the same items treated as continuous: linear factor model
#' fit_lin <- lavaan::cfa("attitude =~ Comfort + Work + Future + Benefit",
#'                        data = science, std.lv = TRUE, meanstructure = TRUE)
#' item_locations(as_itempars(fit_lin, limits = c(1, 4)))
#'
#' @examplesIf requireNamespace("mirt", quietly = TRUE)
#' # dichotomous items: a two-parameter logistic model
#' fit_2pl <- mirt::mirt(lsat7, 1, itemtype = "2PL", SE = TRUE,
#'                       verbose = FALSE)
#' rp_locations(as_itempars(fit_2pl))
#' @export
as_itempars <- function(x, family = NULL, ...) {
  UseMethod("as_itempars")
}

#' @export
as_itempars.default <- function(x, family = NULL, ...) {
  stop("No `as_itempars()` method for objects of class \"", class(x)[1L],
       "\". It reads fits of 'lavaan' and 'mirt', 'Mplus' output read with ",
       "MplusAutomation::readModels(), and tables of parameters; see also ",
       "`itempars()`.", call. = FALSE)
}

#' @rdname as_itempars
#' @param model For a table of parameters, the model to which they belong;
#'   see [itempars()], which receives the table and the arguments in `...`.
#' @export
as_itempars.data.frame <- function(x, family = NULL, model, ...) {
  if (!is.null(family)) {
    stop("`family` is not used with a table of parameters; give `model`.",
         call. = FALSE)
  }
  if (missing(model)) {
    stop("`model` is needed to read a table of parameters; see `itempars()`.",
         call. = FALSE)
  }
  itempars(model = model, pars = x, ...)
}

#' @rdname as_itempars
#' @export
as_itempars.matrix <- as_itempars.data.frame

#' @export
as_itempars.itempars <- function(x, family = NULL, ...) {
  x
}

#' @rdname as_itempars
#' @export
as_itempars.lavaan <- function(x, family = NULL, limits = NULL, ...) {
  if (!requireNamespace("lavaan", quietly = TRUE)) {
    stop("Package \"lavaan\" is needed to read a lavaan fit.", call. = FALSE)
  }
  if (!is.null(family)) {
    if (!is.character(family) || length(family) != 1L ||
        !family %in% c("linear", "crm")) {
      stop("`family` must be NULL, \"linear\" or \"crm\".", call. = FALSE)
    }
  }
  if (lavaan::lavInspect(x, "ngroups") > 1L) {
    stop("Multiple-group models are not implemented yet.", call. = FALSE)
  }
  if (lavaan::lavInspect(x, "nlevels") > 1L) {
    stop("Multilevel models are not supported.", call. = FALSE)
  }
  if (!isTRUE(lavaan::lavInspect(x, "converged"))) {
    warning("The lavaan model did not converge; locations may be meaningless.",
            call. = FALSE)
  }
  pt <- as.data.frame(lavaan::parTable(x), stringsAsFactors = FALSE)
  pt <- pt[, c("lhs", "op", "rhs", "free", "est")]
  v <- tryCatch(unclass(lavaan::vcov(x)), error = function(e) NULL)
  if (!is.null(v) && (anyNA(v) || nrow(v) != max(pt$free))) {
    v <- NULL
  }
  .itempars_from_partable(
    pt = pt,
    parameterization = lavaan::lavInspect(x, "options")$parameterization,
    ordered = lavaan::lavNames(x, "ov.ord"),
    latent = lavaan::lavNames(x, "lv"),
    vcov = v,
    family = family,
    limits = limits
  )
}

# Assembles an itempars object from a lavaan parameter table. Kept apart from
# the lavaan method so that it can be tested with stored parameter tables; the
# reader of Mplus output writes its parameters as such a table and uses it too.
# Parameters with the same number in `free` share their covariances.
#
# pt: data frame with the columns lhs, op, rhs, free, est.
# vcov: covariance matrix of the free parameters, in the order of `free`.
# family: NULL, "linear" or "crm" (see as_itempars()).
# limits: limits of the response format, for the linear factor model.
.itempars_from_partable <- function(pt, parameterization, ordered, latent,
                                    vcov = NULL, family = NULL,
                                    limits = NULL, source = "lavaan") {
  if (any(pt$op == "~")) {
    stop("Models with regressions are not supported: the latent variables ",
         "must be exogenous, as in a confirmatory factor model.",
         call. = FALSE)
  }
  load <- pt[pt$op == "=~", , drop = FALSE]
  if (nrow(load) < 1L) {
    stop("The model has no factor loadings.", call. = FALSE)
  }
  if (any(load$rhs %in% latent)) {
    stop("Higher-order factor models are not supported.", call. = FALSE)
  }
  if (anyDuplicated(load$rhs)) {
    stop("Every item must load on a single factor; cross-loadings found for: ",
         paste(unique(load$rhs[duplicated(load$rhs)]), collapse = ", "), ".",
         call. = FALSE)
  }
  not_ordered <- setdiff(load$rhs, ordered)
  continuous <- length(not_ordered) == length(load$rhs)
  if (!continuous && length(not_ordered) > 0L) {
    stop("Models that mix ordinal and continuous indicators are not ",
         "implemented yet. Continuous indicators: ",
         paste(not_ordered, collapse = ", "), ".", call. = FALSE)
  }
  if (continuous) {
    if (is.null(family)) {
      family <- "linear"
    }
  } else {
    if (!is.null(family)) {
      stop("`family = \"", family, "\"` needs continuous indicators, and ",
           "those of this model are ordinal.", call. = FALSE)
    }
    if (!is.null(limits)) {
      stop("`limits` is only used by the linear factor model.", call. = FALSE)
    }
    if (!parameterization %in% c("delta", "theta")) {
      stop("Unknown parameterization: \"", parameterization, "\".",
           call. = FALSE)
    }
  }

  par <- numeric(0)
  free <- integer(0)
  add <- function(name, value, free_index = 0L) {
    hit <- match(name, names(par))
    if (!is.na(hit)) {
      return(hit)
    }
    par[[name]] <<- value
    free <<- c(free, as.integer(free_index))
    length(par)
  }
  pick <- function(lhs, op, rhs, default = NULL) {
    row <- pt[pt$lhs == lhs & pt$op == op & pt$rhs == rhs, , drop = FALSE]
    name <- paste0(lhs, op, rhs)
    if (nrow(row) == 1L) {
      return(add(name, row$est, row$free))
    }
    if (nrow(row) == 0L && !is.null(default)) {
      return(add(name, default))
    }
    stop("Internal error: parameter \"", name, "\" was expected once in the ",
         "parameter table and was found ", nrow(row), " times.", call. = FALSE)
  }

  n <- nrow(load)
  item_layout <- vector("list", n)
  if (continuous) {
    if (!any(pt$op == "~1" & pt$lhs %in% load$rhs)) {
      stop("The model has no item intercepts, which are needed to locate the ",
           "items of a linear factor model; fit it with a mean structure ",
           "(`meanstructure = TRUE` in lavaan).", call. = FALSE)
    }
    if (identical(family, "crm")) {
      if (!is.null(limits)) {
        stop("`limits` is not used with `family = \"crm\"`: the limits of ",
             "the response format enter through `crm_transform()`.",
             call. = FALSE)
      }
      midpoint <- rep(0, n)
      width <- rep(NA_real_, n)
    } else {
      lim <- .item_limits(limits, load$rhs)
      midpoint <- (lim[, 1L] + lim[, 2L]) / 2
      width <- lim[, 2L] - lim[, 1L]
    }
    for (j in seq_len(n)) {
      item <- load$rhs[j]
      fac <- load$lhs[j]
      item_layout[[j]] <- list(
        kind = family, form = "cfa",
        lambda = pick(fac, "=~", item),
        nu = pick(item, "~1", ""),
        resid = pick(item, "~~", item),
        psi = pick(fac, "~~", fac),
        kappa = pick(fac, "~1", "", default = 0),
        midpoint = midpoint[j], width = width[j]
      )
    }
  } else {
    for (j in seq_len(n)) {
      item <- load$rhs[j]
      fac <- load$lhs[j]
      thr <- pt[pt$op == "|" & pt$lhs == item, , drop = FALSE]
      if (nrow(thr) < 1L) {
        stop("Item \"", item, "\" has no thresholds.", call. = FALSE)
      }
      thr <- thr[order(as.integer(sub("^t", "", thr$rhs))), , drop = FALSE]
      item_layout[[j]] <- list(
        kind = "cfa", form = "cfa", parameterization = parameterization,
        lambda = pick(fac, "=~", item),
        nu = pick(item, "~1", "", default = 0),
        scale = pick(item, "~*~", item, default = 1),
        resid = pick(item, "~~", item),
        tau = vapply(thr$rhs, function(t) pick(item, "|", t), integer(1),
                     USE.NAMES = FALSE),
        psi = pick(fac, "~~", fac),
        kappa = pick(fac, "~1", "", default = 0)
      )
    }
  }

  # The residual variance implied by the delta parameterization must agree
  # with the one reported by lavaan; a disagreement means that the model is
  # outside what this reader understands.
  if (!continuous && identical(parameterization, "delta")) {
    for (ix in item_layout) {
      implied <- 1 / par[[ix$scale]]^2 - par[[ix$lambda]]^2 * par[[ix$psi]]
      if (abs(implied - par[[ix$resid]]) > 1e-5) {
        stop("Internal error: the residual variance implied by the delta ",
             "parameterization (", format(implied), ") differs from the one ",
             "reported by the program (", format(par[[ix$resid]]), ").",
             call. = FALSE)
      }
    }
  }
  negative <- load$rhs[load$est < 0]
  if (length(negative) > 0L) {
    warning("Negative loadings: ", paste(negative, collapse = ", "),
            ". The responses to these items decrease with the latent ",
            "variable; consider reverse scoring them.", call. = FALSE)
  }

  full_vcov <- NULL
  if (!is.null(vcov)) {
    sel <- matrix(0, nrow = length(par), ncol = ncol(vcov))
    is_free <- free > 0L
    sel[cbind(which(is_free), free[is_free])] <- 1
    full_vcov <- sel %*% vcov %*% t(sel)
    dimnames(full_vcov) <- list(names(par), names(par))
  }

  items <- data.frame(
    item = load$rhs,
    factor = load$lhs,
    ncat = if (continuous) {
      NA_integer_
    } else {
      vapply(item_layout, function(ix) length(ix$tau) + 1L, integer(1))
    },
    stringsAsFactors = FALSE
  )
  if (continuous) {
    return(new_itempars(
      items = items, par = par, layout = list(item = item_layout),
      model = family, family = family,
      link = if (identical(family, "crm")) "probit" else "identity", D = 1,
      vcov = full_vcov, source = source
    ))
  }
  new_itempars(
    items = items, par = par,
    layout = list(item = item_layout),
    model = paste0("cfa_", parameterization), family = "cumulative",
    link = "probit", D = 1,
    vcov = full_vcov, source = source
  )
}

# Limits of the response format of each item as a two-column matrix.
.item_limits <- function(limits, items) {
  if (is.null(limits)) {
    stop("The linear factor model needs the limits of the response format ",
         "of the items, for example `limits = c(1, 7)`. If the indicators ",
         "are scores transformed with `crm_transform()`, use ",
         "`family = \"crm\"`.", call. = FALSE)
  }
  if (is.data.frame(limits)) {
    limits <- as.matrix(limits)
  }
  if (!is.numeric(limits)) {
    stop("`limits` must be numeric.", call. = FALSE)
  }
  if (is.matrix(limits)) {
    if (ncol(limits) != 2L || nrow(limits) != length(items)) {
      stop("As a matrix, `limits` must have two columns and one row per item.",
           call. = FALSE)
    }
    if (!is.null(rownames(limits))) {
      if (!setequal(rownames(limits), items)) {
        stop("The row names of `limits` must be the item names: ",
             paste(items, collapse = ", "), ".", call. = FALSE)
      }
      limits <- limits[items, , drop = FALSE]
    }
    out <- unname(limits)
  } else {
    if (length(limits) != 2L) {
      stop("`limits` must be a vector with the lowest and the highest ",
           "possible score, or a matrix with one row per item.", call. = FALSE)
    }
    out <- matrix(limits, nrow = length(items), ncol = 2L, byrow = TRUE)
  }
  .check_limits(out[, 1L], out[, 2L], items)
  out
}
