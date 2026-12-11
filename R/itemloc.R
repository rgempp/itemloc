# The itemloc class: locations returned by item_locations(), rp_locations()
# and category_locations().

.new_itemloc <- function(locations, type, x, se, level, extra = list(),
                         metric = "standardized") {
  structure(
    c(
      list(
        locations = locations,
        type = type,
        model = x$model,
        family = x$family,
        link = x$link,
        metric = metric,
        se = se,
        level = level
      ),
      extra
    ),
    class = "itemloc"
  )
}

#' Methods for `itemloc` objects
#'
#' `print()`, `summary()`, `coef()` and `as.data.frame()` for the objects that
#' hold locations. `coef()` gives the estimates as a matrix, and
#' `as.data.frame()` gives them with their standard errors and confidence
#' intervals.
#'
#' @param x,object An `itemloc` object, from [item_locations()],
#'   [rp_locations()] or [category_locations()].
#' @param format `"long"` (default), one row per location, or `"wide"`, one
#'   row per item (whole-item locations) or per item and category
#'   (response-probability and category locations) and one column of
#'   estimates per index, probability or type.
#' @param digits Number of decimals to print.
#' @param row.names,optional Ignored.
#' @param ... Ignored.
#'
#' @return `as.data.frame()` returns a data frame. In the long format the
#'   columns are `item`, `index`, `estimate`, `se`, `lower` and `upper` for
#'   whole-item locations; `item`, `category`, `p`, `event`, `side`,
#'   `estimate`, `se`, `lower` and `upper` for response-probability locations;
#'   and `item`, `category`, `type`, `estimate`, `se`, `lower` and `upper` for
#'   category locations. `coef()` returns the estimates as a numeric matrix:
#'   items by indices, item categories by probabilities, or item categories by
#'   types. `print()` returns `x` invisibly. `summary()` returns a list of
#'   class `summary.itemloc` with, for each column of `coef()`, the number of
#'   locations, how many do not exist, and their lowest, mean and highest
#'   value; for whole-item locations it also holds the items in the order
#'   given by each index, from the lowest location.
#' @examples
#' pars <- data.frame(
#'   item = c("i1", "i2"),
#'   a = c(1.2, 0.8),
#'   b1 = c(-1.5, -0.5), b2 = c(0, 0.4), b3 = c(1.1, 2.3)
#' )
#' loc <- item_locations(itempars("grm", pars), se = "none")
#' loc
#' summary(loc)
#' coef(loc)
#' as.data.frame(loc, format = "wide")
#' @name itemloc-methods
NULL

#' @rdname itemloc-methods
#' @export
summary.itemloc <- function(object, ...) {
  est <- coef(object)
  stats <- data.frame(
    n = colSums(!is.na(est)),
    missing = colSums(is.na(est)),
    lowest = apply(est, 2L, function(v) {
      if (all(is.na(v))) NA_real_ else min(v, na.rm = TRUE)
    }),
    mean = colMeans(est, na.rm = TRUE),
    highest = apply(est, 2L, function(v) {
      if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE)
    })
  )
  rownames(stats) <- colnames(est)
  ordering <- NULL
  if (identical(object$type, "item")) {
    ordering <- lapply(stats::setNames(colnames(est), colnames(est)),
                       function(col) {
      rownames(est)[order(est[, col], na.last = NA)]
    })
  }
  out <- list(type = object$type, model = object$model, link = object$link,
              family = object$family, metric = object$metric,
              se = object$se, level = object$level,
              items = length(unique(object$locations$item)),
              statistics = stats, ordering = ordering)
  class(out) <- "summary.itemloc"
  out
}

#' @rdname itemloc-methods
#' @export
print.summary.itemloc <- function(x, digits = 3, ...) {
  what <- switch(x$type, item = "whole-item locations",
                 category = "category locations",
                 "response-probability locations")
  cat("<itemloc> ", what, " of ", x$items,
      if (x$items == 1L) " item" else " items", "\n", sep = "")
  cat("  model:  ", x$model, "\n", sep = "")
  cat("  metric: ", if (identical(x$metric, "model")) {
    "latent variable as identified in the model"
  } else {
    "standardized latent variable"
  }, "\n", sep = "")
  cat("  standard errors: ", if (identical(x$se, "delta")) {
    paste0("delta method, ", format(100 * x$level), "% intervals")
  } else {
    "none"
  }, "\n\n", sep = "")
  print(round(x$statistics, digits))
  if (!is.null(x$ordering)) {
    cat("\nItems from the lowest to the highest location:\n")
    for (index in names(x$ordering)) {
      cat("  ", format(index, width = max(nchar(names(x$ordering)))), "  ",
          paste(x$ordering[[index]], collapse = " < "), "\n", sep = "")
    }
  }
  invisible(x)
}

#' @rdname itemloc-methods
#' @export
coef.itemloc <- function(object, ...) {
  loc <- object$locations
  if (identical(object$type, "item")) {
    rows <- loc$item
    cols <- loc$index
  } else if (identical(object$type, "category")) {
    rows <- paste0(loc$item, ":", loc$category)
    cols <- loc$type
  } else {
    rows <- paste0(loc$item, ":", loc$category,
                   ifelse(is.na(loc$side), "", paste0(":", loc$side)))
    cols <- paste0("p", format(round(loc$p, 3), nsmall = 3))
  }
  rn <- unique(rows)
  cn <- unique(cols)
  out <- matrix(NA_real_, nrow = length(rn), ncol = length(cn),
                dimnames = list(rn, cn))
  out[cbind(match(rows, rn), match(cols, cn))] <- loc$estimate
  out
}

#' @rdname itemloc-methods
#' @export
as.data.frame.itemloc <- function(x, row.names = NULL, optional = FALSE,
                                  format = c("long", "wide"), ...) {
  format <- match.arg(format)
  if (identical(format, "long")) {
    out <- x$locations
  } else if (identical(x$type, "item")) {
    est <- coef(x)
    out <- data.frame(item = rownames(est), est, stringsAsFactors = FALSE)
  } else {
    loc <- x$locations
    key_cols <- if (identical(x$type, "category")) {
      c("item", "category")
    } else {
      c("item", "category", "side")
    }
    key <- unique(loc[, key_cols])
    est <- coef(x)
    out <- data.frame(key, est, stringsAsFactors = FALSE)
  }
  rownames(out) <- NULL
  out
}

#' @rdname itemloc-methods
#' @export
print.itemloc <- function(x, digits = 3, ...) {
  est <- coef(x)
  n <- length(unique(x$locations$item))
  items <- if (n == 1L) " item" else " items"
  if (identical(x$type, "item")) {
    cat("<itemloc> whole-item locations of ", n, items, "\n", sep = "")
  } else if (identical(x$type, "category")) {
    cat("<itemloc> category locations of ", n, items, "\n", sep = "")
    cat("  rows are item:category\n")
  } else {
    cat("<itemloc> response-probability locations of ", n, items, "\n",
        sep = "")
    cat("  event:  ", if (identical(x$event, "cumulative")) {
      "P(X >= k) = p"
    } else {
      "P(X = k) = p"
    }, "; rows are item:category\n", sep = "")
  }
  cat("  model:  ", x$model,
      if (x$link %in% c("logit", "probit") &&
          !x$family %in% c("linear", "crm")) {
        paste0(" (", x$link, " link)")
      }, "\n", sep = "")
  cat("  metric: ", if (identical(x$metric, "model")) {
    "latent variable as identified in the model"
  } else {
    "standardized latent variable"
  }, "\n\n", sep = "")
  print(round(est, digits))
  invisible(x)
}
