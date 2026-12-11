# Reader for 'Mplus' output read with MplusAutomation::readModels().
#
# What is used from the object (structure recorded in
# dev/01-verificaciones.md and read in the source of MplusAutomation 1.4):
#
#   parameters$unstandardized   data frame with paramHeader, param, est:
#                               "F.BY" (loadings), "Thresholds" ("Y1$1"),
#                               "Intercepts", "Means", "Variances",
#                               "Residual.Variances" and "Scales"
#   tech1$parameterSpecification  matrices tau, nu, lambda, theta, alpha, psi
#                               and delta with the number of each free
#                               parameter (0 = fixed)
#   tech3$paramCov              covariance matrix of the free parameters in
#                               that numbering; only the lower triangle is
#                               filled
#   summaries$Estimator, output the estimator, and the lines "Parameterization"
#                               and "Link" of the summary of the analysis
#
# Parameters that Mplus constrains to be equal share a number in TECH1, and a
# constraint written in MODEL CONSTRAINT (effects coding, for example) comes
# inside TECH3, which is then singular in its direction. In both cases the
# covariance matrix is used as it is.

#' @rdname as_itempars
#' @export
as_itempars.mplus.model <- function(x, family = NULL, limits = NULL, ...) {
  if (!is.null(family)) {
    if (!is.character(family) || length(family) != 1L ||
        !family %in% c("linear", "crm")) {
      stop("`family` must be NULL, \"linear\" or \"crm\".", call. = FALSE)
    }
  }
  pars <- x$parameters$unstandardized
  if (is.null(pars) || !is.data.frame(pars) || nrow(pars) < 1L ||
      !all(c("paramHeader", "param", "est") %in% names(pars))) {
    stop("The 'Mplus' output has no unstandardized parameter estimates; ",
         "check that the model was estimated.", call. = FALSE)
  }
  groups <- x$summaries$NGroups
  if ((length(groups) == 1L && !is.na(groups) && groups > 1L) ||
      any(c("Group", "LatentClass", "BetweenWithin") %in% names(pars))) {
    stop("Only single-group, single-level models without latent classes ",
         "are read.", call. = FALSE)
  }
  header <- as.character(pars$paramHeader)
  param <- as.character(pars$param)
  est <- as.numeric(pars$est)
  if (any(grepl("\\.ON$", header))) {
    stop("Models with regressions are not supported: the latent variables ",
         "must be exogenous, as in a confirmatory factor model.",
         call. = FALSE)
  }

  spec <- x$tech1$parameterSpecification
  number <- function(matrix_name, row, col) {
    m <- spec[[matrix_name]]
    if (is.null(m) || !is.matrix(m)) {
      return(0L)
    }
    i <- if (is.null(row)) 1L else match(row, rownames(m))
    j <- match(col, colnames(m))
    if (is.na(i) || is.na(j) || is.na(m[i, j])) {
      return(0L)
    }
    as.integer(m[i, j])
  }

  is_by <- grepl("\\.BY$", header)
  if (!any(is_by)) {
    stop("The model has no factor loadings.", call. = FALSE)
  }
  factor_of <- sub("\\.BY$", "", header[is_by])
  rows <- list()
  add <- function(lhs, op, rhs, free, value) {
    rows[[length(rows) + 1L]] <<- data.frame(
      lhs = lhs, op = op, rhs = rhs, free = free, est = value,
      stringsAsFactors = FALSE
    )
  }
  for (i in which(is_by)) {
    fac <- sub("\\.BY$", "", header[i])
    add(fac, "=~", param[i], number("lambda", param[i], fac), est[i])
  }
  thresholds <- which(header == "Thresholds")
  tau_names <- colnames(spec$tau)
  for (pos in seq_along(thresholds)) {
    i <- thresholds[pos]
    item <- sub("\\$[0-9]+$", "", param[i])
    k <- sub("^.*\\$", "", param[i])
    # TECH1 prints at most eight characters of a name: if the names do not
    # match, the thresholds are taken in their order
    free <- number("tau", NULL, param[i])
    if (free == 0L && !is.null(tau_names) && !param[i] %in% tau_names &&
        length(tau_names) == length(thresholds)) {
      free <- as.integer(spec$tau[1L, pos])
    }
    add(item, "|", paste0("t", k), free, est[i])
  }
  for (i in which(header == "Intercepts")) {
    add(param[i], "~1", "", number("nu", NULL, param[i]), est[i])
  }
  for (i in which(header == "Means")) {
    add(param[i], "~1", "", number("alpha", NULL, param[i]), est[i])
  }
  for (i in which(header == "Variances")) {
    add(param[i], "~~", param[i], number("psi", param[i], param[i]), est[i])
  }
  for (i in which(header == "Residual.Variances")) {
    add(param[i], "~~", param[i], number("theta", param[i], param[i]), est[i])
  }
  for (i in which(header == "Scales")) {
    add(param[i], "~*~", param[i], number("delta", NULL, param[i]), est[i])
  }
  pt <- do.call(rbind, rows)
  latent <- unique(factor_of)
  items <- pt$rhs[pt$op == "=~"]
  ordered <- intersect(items, unique(pt$lhs[pt$op == "|"]))
  vcov <- .mplus_vcov(x, max(pt$free))

  estimator <- toupper(as.character(x$summaries$Estimator)[1L])
  if (is.na(estimator)) {
    estimator <- ""
  }
  if (grepl("BAYES", estimator)) {
    stop("Models estimated with the Bayes estimator are not read.",
         call. = FALSE)
  }
  categorical <- length(ordered) > 0L
  if (categorical && grepl("^ML", estimator)) {
    if (length(ordered) < length(items)) {
      stop("Models that mix ordinal and continuous indicators are not ",
           "implemented yet.", call. = FALSE)
    }
    if (!is.null(family) || !is.null(limits)) {
      stop("`family` and `limits` are only used with continuous indicators.",
           call. = FALSE)
    }
    link <- .mplus_setting(x, "Link", c("LOGIT", "PROBIT"), "LOGIT")
    return(.itempars_mplus_grm(pt, tolower(link), vcov))
  }

  parameterization <- NA_character_
  if (categorical) {
    parameterization <- tolower(
      .mplus_setting(x, "Parameterization", c("DELTA", "THETA"), "DELTA")
    )
    # Mplus does not print the residual variances of the latent responses
    # that it does not estimate: 1 under the theta parameterization, and the
    # value implied by the other parameters under the delta parameterization.
    for (item in ordered) {
      if (any(pt$op == "~~" & pt$lhs == item)) {
        next
      }
      resid <- 1
      if (identical(parameterization, "delta")) {
        fac <- pt$lhs[pt$op == "=~" & pt$rhs == item]
        lambda <- pt$est[pt$op == "=~" & pt$rhs == item]
        psi <- pt$est[pt$op == "~~" & pt$lhs == fac[1L]]
        scale <- pt$est[pt$op == "~*~" & pt$lhs == item]
        if (length(psi) != 1L || length(lambda) != 1L) {
          next
        }
        resid <- 1 / (if (length(scale) == 1L) scale else 1)^2 -
          lambda^2 * psi
      }
      pt <- rbind(pt, data.frame(lhs = item, op = "~~", rhs = item, free = 0L,
                                 est = resid, stringsAsFactors = FALSE))
    }
  }
  .itempars_from_partable(
    pt = pt, parameterization = parameterization, ordered = ordered,
    latent = latent, vcov = vcov, family = family, limits = limits,
    source = "mplus"
  )
}

# Value of a line of the summary of the analysis, such as
# "Parameterization    DELTA". The summary is read from the text of the
# output, which readModels() keeps; without it, from the input instructions.
.mplus_setting <- function(x, label, values, default) {
  text <- x$output
  if (is.character(text) && length(text) > 0L) {
    hit <- grep(paste0("^\\s*", label, "\\s+(", paste(values, collapse = "|"),
                       ")\\s*$"), text, ignore.case = TRUE, value = TRUE)
    if (length(hit) > 0L) {
      return(toupper(sub("^.*\\s(\\S+)\\s*$", "\\1", hit[1L])))
    }
  }
  given <- x$input$analysis[[tolower(label)]]
  if (is.character(given) && length(given) == 1L &&
      toupper(trimws(given)) %in% values) {
    return(toupper(trimws(given)))
  }
  default
}

# Covariance matrix of the free parameters, in the numbering of TECH1. Mplus
# prints the lower triangle.
.mplus_vcov <- function(x, n_free) {
  v <- x$tech3$paramCov
  if (is.null(v) || !is.matrix(v) || nrow(v) != ncol(v) || nrow(v) < 1L ||
      n_free < 1L) {
    message("The 'Mplus' output has no TECH1 and TECH3 sections, so standard ",
            "errors will not be available; add `OUTPUT: TECH1 TECH3;` to ",
            "the input to obtain them.")
    return(NULL)
  }
  v <- unclass(v)
  attr(v, "sig") <- NULL
  upper <- upper.tri(v)
  v[upper] <- t(v)[upper]
  if (anyNA(v) || nrow(v) < n_free) {
    warning("The covariance matrix of the parameters in TECH3 is incomplete ",
            "or does not match TECH1; standard errors will not be available.",
            call. = FALSE)
    return(NULL)
  }
  dimnames(v) <- NULL
  v
}

# Graded response model estimated by maximum likelihood. Mplus writes the
# probability of the first category as F(tau_1 - lambda eta), so that
# P(X >= k | eta) = F(lambda eta - tau_k), with F the logistic or the normal
# distribution function (Asparouhov & Muthen, 2020, IRT in Mplus, version 4,
# equations 1 to 3 and 7 to 9): a slope-intercept form with intercepts -tau_k.
.itempars_mplus_grm <- function(pt, link, vcov) {
  load <- pt[pt$op == "=~", , drop = FALSE]
  if (anyDuplicated(load$rhs)) {
    stop("Every item must load on a single factor; cross-loadings found for: ",
         paste(unique(load$rhs[duplicated(load$rhs)]), collapse = ", "), ".",
         call. = FALSE)
  }
  par <- numeric(0)
  free <- integer(0)
  mult <- numeric(0)
  add <- function(name, value, free_index = 0L, multiplier = 1) {
    hit <- match(name, names(par))
    if (!is.na(hit)) {
      return(hit)
    }
    par[[name]] <<- multiplier * value
    free <<- c(free, as.integer(free_index))
    mult <<- c(mult, multiplier)
    length(par)
  }
  latent_par <- function(fac, op, default) {
    rhs <- if (identical(op, "~~")) fac else ""
    row <- pt[pt$lhs == fac & pt$op == op & pt$rhs == rhs, , drop = FALSE]
    name <- paste0(fac, op, rhs)
    if (nrow(row) == 1L) add(name, row$est, row$free) else add(name, default)
  }
  n <- nrow(load)
  item_layout <- vector("list", n)
  for (j in seq_len(n)) {
    item <- load$rhs[j]
    fac <- load$lhs[j]
    thr <- pt[pt$op == "|" & pt$lhs == item, , drop = FALSE]
    thr <- thr[order(as.integer(sub("^t", "", thr$rhs))), , drop = FALSE]
    mu <- latent_par(fac, "~1", 0)
    sigma2 <- latent_par(fac, "~~", 1)
    a <- add(paste0(item, ".a"), load$est[j], load$free[j])
    d <- vapply(seq_len(nrow(thr)), function(k) {
      add(paste0(item, ".d", k), thr$est[k], thr$free[k], multiplier = -1)
    }, integer(1))
    item_layout[[j]] <- list(kind = "cumulative", form = "slope_intercept",
                             mu = mu, sigma2 = sigma2, a = a, b = d)
  }
  negative <- load$rhs[load$est < 0]
  if (length(negative) > 0L) {
    warning("Negative loadings: ", paste(negative, collapse = ", "),
            ". The responses to these items decrease with the latent ",
            "variable; consider reverse scoring them.", call. = FALSE)
  }
  full_vcov <- NULL
  if (!is.null(vcov)) {
    tr <- matrix(0, nrow = length(par), ncol = ncol(vcov))
    is_free <- free > 0L
    tr[cbind(which(is_free), free[is_free])] <- mult[is_free]
    full_vcov <- tr %*% vcov %*% t(tr)
    dimnames(full_vcov) <- list(names(par), names(par))
  }
  new_itempars(
    items = data.frame(
      item = load$rhs, factor = load$lhs,
      ncat = vapply(item_layout, function(ix) length(ix$b) + 1L, integer(1)),
      stringsAsFactors = FALSE
    ),
    par = par, layout = list(item = item_layout), model = "grm",
    family = "cumulative", link = link, D = 1, vcov = full_vcov,
    source = "mplus"
  )
}
