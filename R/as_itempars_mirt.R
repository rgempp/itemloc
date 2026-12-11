# Reader for unidimensional models fitted with 'mirt'.
#
# mirt estimates every item in slope-intercept form or, for the rating scale
# item types, with thresholds shared by the items and an item shift. The
# conventions were checked against mirt::probtrace() (dev/01-verificaciones.md
# and tests/testthat/test-mirt-reader.R):
#
#   dich        P(X = 1) = g + (u - g) logistic(a theta + d)
#   graded      P(X >= k) = logistic(a theta + d_k)
#   grsmIRT     P(X >= k) = logistic(a (theta + b_k + c))
#   gpcm        P(X = k) proportional to exp(a ak_k theta + d_k), ak_k = k
#   gpcmIRT     adjacent categories with steps b_k - c
#   sequential  P(X >= k | X >= k - 1) = logistic(a theta + d_k)
#
# The item parameters are kept in the form in which mirt estimates them, up to
# a change of sign, so that the covariance matrix of mirt applies to them
# after a linear transformation. The lower asymptote is the exception: mirt
# estimates logit(g), and its covariances are carried to g with the Jacobian
# g (1 - g).

#' @rdname as_itempars
#' @param items For 'mirt' models, the items to read: a character vector of
#'   item names or a numeric vector of positions. `NULL` (default) reads all
#'   the items.
#' @export
as_itempars.SingleGroupClass <- function(x, family = NULL, items = NULL, ...) {
  if (!requireNamespace("mirt", quietly = TRUE)) {
    stop("Package \"mirt\" is needed to read a mirt model.", call. = FALSE)
  }
  if (!is.null(family)) {
    stop("`family` is not used with 'mirt' models: the item types are read ",
         "from the fitted model.", call. = FALSE)
  }
  if (mirt::extract.mirt(x, "nfact") != 1L) {
    stop("Only unidimensional 'mirt' models are read.", call. = FALSE)
  }
  values <- as.data.frame(mirt::mod2values(x), stringsAsFactors = FALSE)
  values$item <- as.character(values$item)
  values$class <- as.character(values$class)
  values$name <- as.character(values$name)
  group <- values[values$class == "GroupPars", , drop = FALSE]
  values <- values[values$class != "GroupPars", , drop = FALSE]
  all_items <- unique(values$item)
  keep <- .select_items(items, all_items)

  read <- lapply(keep, function(item) {
    .mirt_item(item, values[values$item == item, , drop = FALSE])
  })
  families <- unique(unlist(lapply(read, function(r) r$family)))
  families <- setdiff(families, "any")
  if (length(families) > 1L) {
    stop("The items belong to different families of models (",
         paste(families, collapse = ", "), "), and an `itempars` object ",
         "holds a single one. Read each family apart with `items`.",
         call. = FALSE)
  }
  # Dichotomous items without a lower asymptote are the two-category case of
  # every family; with a lower asymptote they are cumulative items.
  family <- if (length(families) == 0L) "cumulative" else families

  one <- function(name) {
    row <- group[group$name == name, , drop = FALSE]
    if (nrow(row) != 1L) {
      stop("Internal error: parameter ", name, " not found in the 'mirt' ",
           "model.", call. = FALSE)
    }
    list(value = row$value, parnum = row$parnum, mult = 1)
  }
  entries <- list(lv_mean = one("MEAN_1"), lv_var = one("COV_11"))
  item_layout <- vector("list", length(keep))
  for (j in seq_along(keep)) {
    r <- read[[j]]
    names(r$entries) <- paste0(keep[j], ".", names(r$entries))
    first <- length(entries)
    entries <- c(entries, r$entries)
    nb <- length(r$b)
    ix <- list(kind = family, form = r$form, mu = 1L, sigma2 = 2L,
               a = first + 1L, b = first + 1L + seq_len(nb))
    at <- first + 1L + nb
    if (identical(r$form, "location_thresholds")) {
      at <- at + 1L
      ix$location <- at
    }
    if (!is.null(r$c)) {
      at <- at + 1L
      ix$c <- at
    }
    item_layout[[j]] <- ix
  }
  par <- vapply(entries, function(e) e$value, numeric(1))

  labels <- unique(vapply(read, function(r) r$model, character(1)))
  out <- new_itempars(
    items = data.frame(
      item = keep,
      factor = NA_character_,
      ncat = vapply(item_layout, function(ix) length(ix$b) + 1L, integer(1)),
      stringsAsFactors = FALSE
    ),
    par = par, layout = list(item = item_layout),
    model = paste(labels, collapse = "+"), family = family, link = "logit",
    D = 1, vcov = NULL, source = "mirt"
  )
  out$vcov <- .mirt_vcov(x, entries)
  validate_itempars(out)
}

# Items to read, given by name or by position.
.select_items <- function(items, all_items) {
  if (is.null(items)) {
    return(all_items)
  }
  if (is.numeric(items)) {
    if (anyNA(items) || any(items < 1) || any(items > length(all_items)) ||
        any(items != round(items))) {
      stop("`items` must be positions between 1 and ", length(all_items),
           ".", call. = FALSE)
    }
    items <- all_items[items]
  }
  if (!is.character(items) || length(items) == 0L || anyDuplicated(items)) {
    stop("`items` must be a vector of different item names or positions.",
         call. = FALSE)
  }
  unknown <- setdiff(items, all_items)
  if (length(unknown) > 0L) {
    stop("`items` has names that are not items of the model: ",
         paste(unknown, collapse = ", "), ".", call. = FALSE)
  }
  items
}

# Parameters of one mirt item. Returns the family, the form, the label of the
# model and one entry per parameter of the itempars object, in the order
# a, category parameters, item location, lower asymptote. An entry holds the
# value, the number of the mirt parameter it comes from and the multiplier
# that carries the covariances of mirt to it.
.mirt_item <- function(item, rows) {
  class <- rows$class[1L]
  get <- function(name) {
    row <- rows[rows$name == name, , drop = FALSE]
    if (nrow(row) != 1L) {
      stop("Item \"", item, "\": parameter ", name, " not found in the ",
           "'mirt' model.", call. = FALSE)
    }
    row
  }
  entry <- function(name, mult = 1) {
    row <- get(name)
    list(value = mult * row$value, parnum = row$parnum, mult = mult)
  }
  numbered <- function(prefix) {
    nm <- rows$name[grepl(paste0("^", prefix, "[0-9]+$"), rows$name)]
    nm[order(as.integer(sub(prefix, "", nm)))]
  }
  free <- function(name) isTRUE(get(name)$est)
  unsupported <- function(why) {
    stop("Item \"", item, "\" (", class, "): ", why, " Use ",
         "`itempars(model = \"custom\")` with its category probabilities.",
         call. = FALSE)
  }
  a <- entry("a1")
  unit_slope <- !free("a1") && isTRUE(all.equal(a$value, 1))

  if (identical(class, "dich")) {
    if (free("u") || !isTRUE(all.equal(get("u")$value, 1))) {
      unsupported("models with an upper asymptote below 1 are not read.")
    }
    g <- get("g")$value
    entries <- list(a = a, d = entry("d"))
    has_c <- free("g") || g != 0
    if (has_c) {
      # mirt estimates logit(g)
      entries$c <- list(value = g, parnum = get("g")$parnum,
                        mult = g * (1 - g))
    }
    return(list(
      family = if (has_c) "cumulative" else "any", form = "slope_intercept",
      model = if (has_c) "3pl" else if (unit_slope) "1pl" else "2pl",
      b = "d", c = if (has_c) "c" else NULL, entries = entries
    ))
  }

  if (class %in% c("graded", "sequential")) {
    d <- numbered("d")
    entries <- c(list(a = a), stats::setNames(lapply(d, entry), d))
    return(list(
      family = if (identical(class, "graded")) "cumulative" else "sequential",
      form = "slope_intercept",
      model = if (identical(class, "graded")) "grm" else "sequential",
      b = d, c = NULL, entries = entries
    ))
  }

  if (identical(class, "gpcm")) {
    ak <- numbered("ak")
    scoring <- vapply(ak, function(nm) get(nm)$value, numeric(1))
    fixed <- !any(vapply(c(ak, "d0"), free, logical(1)))
    if (!fixed || !isTRUE(all.equal(unname(scoring), seq_along(ak) - 1)) ||
        get("d0")$value != 0) {
      unsupported("only the scoring 0, 1, 2, ... of the categories is read.")
    }
    d <- setdiff(numbered("d"), "d0")
    entries <- c(list(a = a), stats::setNames(lapply(d, entry), d))
    return(list(
      family = "adjacent", form = "slope_intercept",
      model = if (unit_slope) "pcm" else "gpcm",
      b = d, c = NULL, entries = entries
    ))
  }

  if (class %in% c("grsmIRT", "gpcmIRT")) {
    # grsmIRT: b_jk = -c_j - b_k. gpcmIRT: step_jk = -c_j + b_k.
    graded <- identical(class, "grsmIRT")
    b <- numbered("b")
    thresholds <- lapply(b, entry, mult = if (graded) -1 else 1)
    names(thresholds) <- paste0("t", seq_along(b))
    entries <- c(list(a = a), thresholds, list(b = entry("c", mult = -1)))
    return(list(
      family = if (graded) "cumulative" else "adjacent",
      form = "location_thresholds",
      model = if (graded) "grsm" else if (unit_slope) "rsm" else "gpcm",
      b = names(thresholds), c = NULL, entries = entries
    ))
  }

  unsupported("this item type has no reader.")
}

# Covariance matrix of the parameters of the itempars object, from the one of
# mirt. Parameters that mirt constrained to be equal share a row of its
# matrix, named with the numbers of all of them.
.mirt_vcov <- function(x, entries) {
  v <- tryCatch(mirt::vcov(x), error = function(e) NULL)
  if (is.null(v) || !is.matrix(v) || anyNA(v) || is.null(rownames(v)) ||
      nrow(v) != ncol(v)) {
    return(NULL)
  }
  parts <- strsplit(rownames(v), ".", fixed = TRUE)
  numbers <- lapply(parts, function(p) suppressWarnings(as.integer(p[-1L])))
  if (any(vapply(numbers, function(n) length(n) == 0L || anyNA(n),
                 logical(1)))) {
    warning("The names of the covariance matrix of the 'mirt' model were ",
            "not understood; standard errors will not be available.",
            call. = FALSE)
    return(NULL)
  }
  row_of <- rep(seq_along(numbers), lengths(numbers))
  names(row_of) <- unlist(numbers)
  # transformation from the parameters of mirt to those of the object
  tr <- matrix(0, nrow = length(entries), ncol = nrow(v))
  for (i in seq_along(entries)) {
    r <- row_of[as.character(entries[[i]]$parnum)]
    if (!is.na(r)) {
      tr[i, r] <- entries[[i]]$mult
    }
  }
  full <- tr %*% unclass(v) %*% t(tr)
  full <- (full + t(full)) / 2
  dimnames(full) <- list(names(entries), names(entries))
  full
}
