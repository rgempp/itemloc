# Standard errors by the delta method ------------------------------------------
#
# Every location is a function g of the parameter vector `par` of an itempars
# object. Its covariance matrix V is stored in full, with zero variance for
# the parameters that were fixed, so that the variance of a location is
#
#   Var(g) = J V J',   J = dg / dpar.
#
# Nothing here depends on how the latent variable was identified: with a
# marker loading or effects coding the factor variance (and mean) are free
# parameters, they enter `par` and V like any other, and the gradient of the
# location for the standardized latent variable includes them. With effects
# coding V is singular in the direction of the constraint, which the quadratic
# form handles without any special treatment.
#
# An item uses few parameters, so J is computed item by item over the
# parameters that the item uses and that have a non-zero variance. There are
# three kinds of location:
#
#   "linear"  A linear combination w'b of the canonical category parameters of
#             the item, such as a threshold, their mean or their median.
#             J = w' (db / dpar), with db / dpar by differentiation of the
#             closed form of .canonical_item().
#
#   "root"    The solution of an equation F(theta, par) = 0, such as
#             P(X >= k | theta) = p or E(X | theta) = m / 2. By the implicit
#             function theorem,
#
#               dtheta / dpar = -(dF / dpar) / (dF / dtheta),
#
#             both evaluated at the solution. The root is not solved again:
#             the derivatives of F are those of the category probabilities at
#             a fixed theta, which are smooth functions of the parameters.
#
#   "none"    No standard error (a location that does not exist, or the peak
#             of a category curve that does not reach p, whose gradient would
#             need second derivatives).
#
# The derivatives are numerical: central differences with one step of
# Richardson extrapolation, whose error is of the order of 1e-10 or less for
# functions of this kind. They are checked against analytic gradients in the tests.

# Derivative of f at x; f may return a vector.
#
# Near the boundary of the parameter space (for example a loading that leaves
# almost no residual variance under the delta parameterization) the step can
# leave the space, and f is then not finite. The step is reduced until the
# four evaluations are finite; if that never happens, the first step is kept
# and the caller reports the standard error as missing.
.num_deriv <- function(f, x) {
  h <- 1e-4 * max(abs(x), 1)
  first <- NULL
  for (i in 1:8) {
    v <- suppressWarnings(list(f(x + h), f(x - h),
                               f(x + h / 2), f(x - h / 2)))
    if (is.null(first)) {
      first <- list(v = v, h = h)
    }
    if (all(is.finite(unlist(v, use.names = FALSE)))) {
      break
    }
    h <- h / 4
  }
  if (!all(is.finite(unlist(v, use.names = FALSE)))) {
    v <- first$v
    h <- first$h
  }
  d1 <- (v[[1L]] - v[[2L]]) / (2 * h)
  d2 <- (v[[3L]] - v[[4L]]) / h
  (4 * d2 - d1) / 3
}

# Positions in `par` of the parameters that item j uses and that have a
# non-zero variance.
.active_positions <- function(x, j) {
  ix <- x$layout$item[[j]]
  fields <- c("lambda", "nu", "scale", "resid", "tau", "psi", "kappa",
              "a", "b", "c", "alpha", "location", "mu", "sigma2", "pars")
  pos <- unique(unlist(ix[intersect(names(ix), fields)], use.names = FALSE))
  pos[diag(x$vcov)[pos] > 0]
}

# Item model of item j at a given parameter vector. Building the Thurstonian
# thresholds of a generic item needs root finding; `need_b = FALSE` skips it
# when only the category probabilities are used.
.item_model_at <- function(x, j, par = x$par, guessing = TRUE,
                           need_b = TRUE) {
  ix <- x$layout$item[[j]]
  if (identical(x$family, "custom")) {
    probs <- .custom_probs(ix, par)
    b <- if (need_b) .thurstonian(probs, ix$m) else rep(0, ix$m)
    return(.item_model("custom", NA_real_, b, 0, NULL, 1, probs, x$link))
  }
  cj <- .canonical_item(ix, par)
  .item_model(x$family, cj$a, cj$b, if (guessing) cj$c else 0,
              .link_cdf(x$link, x$D), x$D, NULL, x$link)
}

# Equations F(item model, theta) = 0 that define the numerical locations. The
# arguments are forced because the equations are built inside loops and used
# later.
.eq_cumulative <- function(k, p) {
  force(k)
  force(p)
  function(it, theta) .im_cum(it, theta)[k] - p
}
.eq_category <- function(k, p) {
  force(k)
  force(p)
  function(it, theta) it$probs(theta)[k + 1L] - p
}
.eq_score <- function(target) {
  force(target)
  function(it, theta) .im_score(it, theta) - target
}
.eq_mode <- function(k) {
  force(k)
  function(it, theta) {
    p <- it$probs(theta)
    log(p[k + 1L]) - log(p[k])
  }
}

# Specifications of a location for the delta method.
.spec_linear <- function(w) list(type = "linear", w = w)
.spec_root <- function(eq, theta) {
  force(eq)
  if (is.na(theta)) {
    return(.spec_none())
  }
  list(type = "root", eq = eq, theta = theta)
}
.spec_none <- function() list(type = "none")

# db / dpar: one row per category parameter, one column per position.
.grad_b <- function(x, j, pos, guessing) {
  ix <- x$layout$item[[j]]
  if (identical(x$family, "custom")) {
    # Thurstonian thresholds: implicit derivative of P(X >= k | theta) = 1/2
    b <- .item_model_at(x, j)$b
    out <- vapply(seq_along(b), function(k) {
      .grad_root(x, j, pos, .eq_cumulative(k, 0.5), b[k], guessing)
    }, numeric(length(pos)))
    return(matrix(out, nrow = length(b), ncol = length(pos), byrow = TRUE))
  }
  m <- length(.canonical_item(ix, x$par)$b)
  out <- vapply(pos, function(i) {
    .num_deriv(function(v) {
      par <- x$par
      par[i] <- v
      .canonical_item(ix, par)$b
    }, x$par[[i]])
  }, numeric(m))
  matrix(out, nrow = m, ncol = length(pos))
}

# dtheta / dpar of the solution of eq(item model, theta) = 0.
.grad_root <- function(x, j, pos, eq, theta, guessing) {
  it <- .item_model_at(x, j, x$par, guessing, need_b = FALSE)
  f_theta <- .num_deriv(function(t) eq(it, t), theta)
  f_par <- vapply(pos, function(i) {
    .num_deriv(function(v) {
      par <- x$par
      par[i] <- v
      eq(.item_model_at(x, j, par, guessing, need_b = FALSE), theta)
    }, x$par[[i]])
  }, numeric(1))
  -f_par / f_theta
}

# Positions in `par` of the mean and the variance of the latent variable on
# which item j is located.
.lv_positions <- function(ix) {
  list(
    mean = if (is.null(ix$kappa)) ix$mu else ix$kappa,
    var = if (is.null(ix$psi)) ix$sigma2 else ix$psi
  )
}

# Mean and standard deviation of the latent variable of every item.
.lv_moments <- function(x) {
  lv <- lapply(x$layout$item, .lv_positions)
  list(
    mean = vapply(lv, function(p) x$par[[p$mean]], numeric(1)),
    sd = vapply(lv, function(p) sqrt(x$par[[p$var]]), numeric(1))
  )
}

# Standard errors of the locations of item j, given their specifications.
#
# With `model_metric = TRUE` the location is reported for the latent variable
# as it was identified, eta = kappa + sqrt(psi) theta, that is,
# g_model = kappa + sqrt(psi) g, with g the location for the standardized
# latent variable (`standardized`). Its gradient is
#
#   dg_model / dpar = sqrt(psi) dg / dpar + e_kappa + g / (2 sqrt(psi)) e_psi,
#
# where e_kappa and e_psi are the unit vectors of the two parameters.
.delta_se <- function(x, j, specs, guessing = TRUE, model_metric = FALSE,
                      standardized = NULL) {
  type <- vapply(specs, function(s) s$type, character(1))
  se <- rep(NA_real_, length(specs))
  # an item without any parameter in the covariance matrix that the user
  # gave: its uncertainty is unknown, not zero
  if (x$items$item[j] %in% x$no_vcov) {
    return(se)
  }
  pos <- .active_positions(x, j)
  if (length(pos) == 0L) {
    se[type != "none"] <- 0
    return(se)
  }
  gb <- if (any(type == "linear")) .grad_b(x, j, pos, guessing) else NULL
  v <- x$vcov[pos, pos, drop = FALSE]
  lv <- .lv_positions(x$layout$item[[j]])
  sd_lv <- sqrt(x$par[[lv$var]])
  for (r in which(type != "none")) {
    s <- specs[[r]]
    g <- if (identical(s$type, "linear")) {
      drop(s$w %*% gb)
    } else {
      .grad_root(x, j, pos, s$eq, s$theta, guessing)
    }
    if (model_metric) {
      g <- sd_lv * g
      g[pos == lv$mean] <- g[pos == lv$mean] + 1
      g[pos == lv$var] <- g[pos == lv$var] + standardized[r] / (2 * sd_lv)
    }
    se[r] <- sqrt(max(drop(g %*% v %*% g), 0))
  }
  if (anyNA(se[type != "none"])) {
    warning("Item \"", x$items$item[j], "\": some standard errors could not ",
            "be computed, because a parameter is too close to the boundary ",
            "of its space (for example, a residual variance near zero).",
            call. = FALSE)
  }
  se
}

# Whether standard errors can be computed; tells the user when they cannot.
.use_delta <- function(x, se) {
  if (!identical(se, "delta")) {
    return(FALSE)
  }
  if (is.null(x$vcov)) {
    message("Standard errors are not available: the item parameters have no ",
            "covariance matrix (see `vcov` in `itempars()`).")
    return(FALSE)
  }
  TRUE
}

# Fills the standard errors and the Wald confidence limits of a table of
# locations.
.add_intervals <- function(locations, se, level) {
  z <- stats::qnorm(1 - (1 - level) / 2)
  locations$se <- se
  locations$lower <- locations$estimate - z * se
  locations$upper <- locations$estimate + z * se
  locations
}

# Covariance matrix supplied by the user for a table of item parameters.
.attach_vcov <- function(x, vcov) {
  if (is.null(vcov)) {
    return(x)
  }
  if (is.data.frame(vcov)) {
    vcov <- as.matrix(vcov)
  }
  nm <- rownames(vcov)
  if (!is.matrix(vcov) || !is.numeric(vcov) || nrow(vcov) != ncol(vcov) ||
      is.null(nm) || !identical(nm, colnames(vcov)) || anyDuplicated(nm) > 0L) {
    stop("`vcov` must be a square numeric matrix with the same, unique ",
         "parameter names in rows and columns.", call. = FALSE)
  }
  if (anyNA(vcov) || any(abs(vcov - t(vcov)) > 1e-8 * max(abs(vcov), 1)) ||
      any(diag(vcov) < 0)) {
    stop("`vcov` must be symmetric, without missing values and with ",
         "non-negative variances.", call. = FALSE)
  }
  implied <- names(x$par)[.implied_positions(x)]
  not_free <- intersect(nm, implied)
  if (length(not_free) > 0L) {
    stop("`vcov` has names that are not parameters under the ",
         "parameterization of the model: ", paste(not_free, collapse = ", "),
         ". Under the delta parameterization the residual variance follows ",
         "from the loading, the scaling factor and the variance of the ",
         "factor; under the theta parameterization the scaling factor ",
         "follows from the loading and the two variances. Check that ",
         "`model` is the parameterization in which the model was estimated.",
         call. = FALSE)
  }
  unknown <- setdiff(nm, names(x$par))
  if (length(unknown) > 0L) {
    stop("`vcov` has names that are not parameters of the model: ",
         paste(unknown, collapse = ", "), ". The parameters are: ",
         paste(setdiff(names(x$par), implied), collapse = ", "), ".",
         call. = FALSE)
  }
  full <- matrix(0, nrow = length(x$par), ncol = length(x$par),
                 dimnames = list(names(x$par), names(x$par)))
  full[nm, nm] <- vcov
  x$vcov <- full
  fixed <- vapply(seq_along(x$layout$item), function(j) {
    all(diag(full)[.own_positions(x, j)] == 0)
  }, logical(1))
  if (any(fixed)) {
    x$no_vcov <- x$items$item[fixed]
    message("`vcov` has no parameter of ",
            if (sum(fixed) == 1L) "item " else "items ",
            paste(x$no_vcov, collapse = ", "),
            ": their locations have no standard errors.")
  }
  validate_itempars(x)
}

# Positions in `par` of the quantities that are kept there but are not
# parameters under the parameterization of the model: the residual variance
# of an ordinal factor model under the delta parameterization and its scaling
# factor under the theta parameterization.
.implied_positions <- function(x) {
  unlist(lapply(x$layout$item, function(ix) {
    if (!identical(ix$kind, "cfa")) {
      return(NULL)
    }
    if (identical(ix$parameterization, "delta")) ix$resid else ix$scale
  }), use.names = FALSE)
}

# Positions in `par` of the parameters of item j alone, without those of the
# latent variable.
.own_positions <- function(x, j) {
  ix <- x$layout$item[[j]]
  fields <- c("lambda", "nu", "scale", "resid", "tau", "a", "b", "c", "alpha",
              "location", "pars")
  unique(unlist(ix[intersect(names(ix), fields)], use.names = FALSE))
}
