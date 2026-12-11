#' Compare the whole-item locations of a set of items
#'
#' `compare_locators()` puts side by side all the whole-item locations that
#' [item_locations()] offers for a model, and measures how much the orderings
#' of the items that they produce agree.
#'
#' @param x An `itempars` object, from [as_itempars()] or [itempars()].
#' @param digits Number of decimals to print.
#' @param ... Ignored.
#'
#' @details
#' The agreement between two locators is Kendall's rank correlation between
#' the locations that they give to the items (\eqn{\tau_b}, which allows for
#' ties): 1 when both order the items in the same way and -1 when the orders
#' are opposite. With fewer than two items, or for a model with a single
#' locator, there is nothing to compare and the agreement is not computed.
#'
#' The column `range` is, for each item, the difference between the highest
#' and the lowest of its locations: how far apart the locators place it.
#'
#' The table holds estimates only. The differences between locators and the
#' order of the items should be read against the standard errors of the
#' locations, which [item_locations()] gives.
#'
#' @return A data frame of class `itemloc_comparison` with one row per item:
#'   the column `item`, one column per locator and the column `range`. The
#'   attribute `"concordance"` holds the matrix of rank correlations between
#'   the locators, or `NULL`. `print()` returns its argument invisibly.
#'
#' @seealso [item_locations()] for the definition of each locator and for
#'   standard errors; [item_map()] to draw the locations.
#'
#' @examples
#' pars <- data.frame(
#'   item = c("i1", "i2", "i3"),
#'   a = c(1.2, 0.8, 1.5),
#'   b1 = c(-1.0, -0.5, 0.2), b2 = c(0.0, 0.4, 0.9), b3 = c(1.1, 1.6, 1.4)
#' )
#' compare_locators(itempars("grm", pars))
#' @export
compare_locators <- function(x) {
  .check_itempars(x)
  est <- coef(item_locations(x, index = "all", se = "none"))
  out <- data.frame(item = rownames(est), est, stringsAsFactors = FALSE,
                    check.names = FALSE)
  rownames(out) <- NULL
  out$range <- apply(est, 1L, function(v) {
    if (all(is.na(v))) NA_real_ else diff(range(v, na.rm = TRUE))
  })
  concordance <- NULL
  if (nrow(est) >= 2L && ncol(est) >= 2L) {
    concordance <- suppressWarnings(
      stats::cor(est, method = "kendall", use = "pairwise.complete.obs")
    )
  }
  attr(out, "concordance") <- concordance
  class(out) <- c("itemloc_comparison", "data.frame")
  out
}

#' @rdname compare_locators
#' @export
print.itemloc_comparison <- function(x, digits = 3, ...) {
  n <- nrow(x)
  cat("<itemloc_comparison> whole-item locations of ", n,
      if (n == 1L) " item" else " items", "\n\n", sep = "")
  values <- as.matrix(x[, setdiff(names(x), "item"), drop = FALSE])
  rownames(values) <- x$item
  print(round(values, digits))
  concordance <- attr(x, "concordance")
  if (!is.null(concordance)) {
    cat("\nAgreement between the orderings (Kendall's tau-b):\n")
    print(round(concordance, digits))
  }
  invisible(x)
}
