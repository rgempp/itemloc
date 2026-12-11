#' Item map
#'
#' `item_map()` draws the items along the latent continuum, with the
#' locations of their score categories, their whole-item locations and, if
#' wanted, the distribution of the persons. Five templates cover the usual
#' kinds of item map, and their elements can be combined and changed. The
#' result is a `ggplot` object, so that scales, labels and theme can still be
#' changed with the tools of 'ggplot2'.
#'
#' @param x An `itempars` object, from [as_itempars()] or [itempars()], or an
#'   `itemloc` object, from [item_locations()], [rp_locations()] or
#'   [category_locations()].
#' @param persons The distribution of the persons. A numeric vector of person
#'   estimates (ability estimates or factor scores of any kind: EAP, MAP,
#'   maximum likelihood, ...) is drawn as a histogram; see `persons_metric`.
#'   `NULL` (default) draws the
#'   distribution implied by the model, the standard normal for the
#'   standardized latent variable, only when the distribution of the latent
#'   variable is known: for a fitted model, or when `lv_mean` or `lv_var`
#'   were given to [itempars()]; otherwise it draws none. `"normal"` asks for
#'   the distribution implied by the model, and is an error when it is not
#'   known; `c(mean = , sd = )` draws a normal distribution with that mean
#'   and standard deviation; `"none"` draws no persons.
#' @param by `"item"` (default) draws one row per item; `"category"` draws
#'   one row per score category, as in an ordered list of the steps of the
#'   items.
#' @param order If `TRUE` (default) the items are ordered by location, from
#'   the lowest (at the top of a horizontal map and at the left of a vertical
#'   one): by the first whole-item location drawn or, without one, by the
#'   mean of their category locations. If `FALSE` they keep the order of the
#'   object.
#' @param ... Arguments of the methods.
#' @param template The kind of map; see Details. One of `"points"` (default),
#'   `"intervals"`, `"regions"`, `"wright"` and `"wright_line"`.
#' @param orientation `"horizontal"` (the latent variable on the horizontal
#'   axis and the persons above the items) or `"vertical"` (the latent
#'   variable on the vertical axis and the persons at the left, as in the
#'   classical Wright map). `NULL` (default) takes the one of the template.
#' @param show What is drawn for each item: `"both"` the locations of its
#'   score categories and its whole-item locations, `"categories"` only the
#'   former, or `"items"` only the latter. `NULL` (default) takes the one of
#'   the template.
#' @param index The whole-item locations to draw; see [item_locations()]. By
#'   default one: the location of Raykov and Pusic (2023) when the model has
#'   it, and otherwise the first that [item_locations()] offers for the
#'   model.
#' @param p The probability of the response-probability locations of the
#'   score categories, \eqn{P(X \ge k \mid \theta) = p}; a single number. The
#'   default, 1/2, draws the Thurstonian thresholds: the thresholds of a
#'   cumulative model and, in adjacent-category and continuation-ratio models,
#'   the points found numerically, which are not the step parameters. See
#'   [rp_locations()] and [category_locations()].
#' @param labels Labels of the items: a character vector with the item names
#'   as names. Items without a label keep their name, which is the default.
#' @param category_labels Labels of the response options, from the lowest: a
#'   character vector with one label per score category. `NULL` (default)
#'   draws no labels. With labels, the location of category `k` is marked
#'   with the label of the response option that is reached there, and the
#'   regions of the `"regions"` template take them in the legend.
#' @param palette The colour palette of the map: one of `"okabe_ito"`
#'   (default), `"classic"`, `"grey"`, `"warm"`, `"teal"`, `"purple"`,
#'   `"tol"`, `"viridis"` and `"brown_teal"`; see the section on colours.
#' @param colours Colours to change in the palette: a named character vector
#'   or a named list. The names can be those of the whole-item locations
#'   (`"raykov_pusic"`, `"li_mean"`, ...), `"categories"` (the symbols of the
#'   category locations), `"persons"` (the distribution of the persons) and
#'   `"regions"` (the colours of the regions of the `"regions"` template,
#'   from the lowest response option: one colour per response option, or two
#'   or more colours between which the others are interpolated).
#'   `"regions_low"` and `"regions_high"` change only the ends of the ramp
#'   of the regions.
#' @param single_line For a vertical map that shows only whole-item
#'   locations: if `TRUE`, the items are drawn on a single line with their
#'   labels beside them. `NULL` (default) takes the one of the template.
#' @param persons_metric The metric of the person estimates. `"model"`
#'   (default): that of the latent variable as identified in the model, which
#'   is the one of the scores that the program that estimated the model
#'   computes; they are standardized with the mean and the variance of the
#'   latent variable kept in the object. `"standardized"`: the estimates are
#'   already in the metric of the map and are drawn as they are.
#' @param bins Number of bins of the histogram of the persons. `NULL`
#'   (default) uses the rule of Freedman and Diaconis.
#' @param level Confidence level of the intervals of the `"intervals"`
#'   template.
#'
#' @details
#' **Templates.** A template sets how the items are drawn and the defaults of
#' `orientation`, `show` and `single_line`, which can then be changed one by
#' one:
#'
#' * `"points"`: horizontal; the category locations as open circles and the
#'   whole-item locations as filled symbols on the row of each item.
#' * `"intervals"`: horizontal; each item is a line from its lowest to its
#'   highest category location, with a mark at each of them, and the
#'   whole-item locations are drawn with their confidence intervals, which
#'   need the covariance matrix of the parameters.
#' * `"regions"`: horizontal; each item is a bar divided at its category
#'   locations, so that each segment is the region of the latent variable in
#'   which a score category is reached but not the next one. With `p = 1/2`
#'   it is the region in which that category is the median response, in every
#'   model, because the bar is divided at the Thurstonian thresholds.
#' * `"wright"`: vertical, with the persons at the left and one column per
#'   item; otherwise as `"points"`.
#' * `"wright_line"`: vertical, with the whole-item locations of all the
#'   items on a single line and their labels beside it.
#'
#' Models without score categories (the linear factor model and the
#' continuous response model) show the whole-item location only.
#'
#' **Persons.** The map of an `itempars` object is in the metric of the
#' standardized latent variable. Person estimates computed by the program
#' that estimated the model (for example `mirt::fscores()`,
#' `lavaan::lavPredict()` or the factor scores saved by 'Mplus') are in the
#' metric of the latent variable of that model, with mean \eqn{\kappa} and
#' variance \eqn{\psi}; with `persons_metric = "model"` each estimate
#' \eqn{s} is drawn at \eqn{(s - \kappa) / \sqrt{\psi}}, which changes
#' nothing when the model was identified with \eqn{\kappa = 0} and
#' \eqn{\psi = 1}. Estimates that are not finite, such as the maximum
#' likelihood estimates of the lowest and the highest response patterns, are
#' left out with a message. Observed sum scores are not in the metric of the
#' latent variable and are not drawn.
#'
#' **`itemloc` objects.** The map shows the locations that the object holds,
#' as points; `template`, `show`, `index` and `p` do not apply. An object
#' with response-probability locations must hold a single probability, and
#' one with category locations a single type.
#'
#' Locations that do not exist (see [rp_locations()] and
#' [category_locations()]) are left out, with a message.
#'
#' @section Colours:
#' A palette sets the colours of the whole-item locations, of the category
#' locations, of the distribution of the persons and of the regions of the
#' `"regions"` template. The whole-item locations are also told apart by the
#' shape of their symbols, so that every palette can be read without colour.
#'
#' * `"okabe_ito"` (default): the Okabe-Ito colours, which remain distinct
#'   under the common forms of colour-vision deficiency, with blue regions.
#' * `"classic"`: dark red and blue symbols, with blue regions.
#' * `"grey"`: black and grey, for print without colour.
#' * `"warm"`: navy and orange symbols, with orange regions and persons.
#' * `"teal"` and `"purple"`: regions and persons in a single hue.
#' * `"tol"`: the bright qualitative scheme of Paul Tol, also designed for
#'   colour-vision deficiency, with blue regions.
#' * `"viridis"`: regions from dark purple to yellow, with a strong contrast
#'   between adjacent response options.
#' * `"brown_teal"`: a diverging palette for the regions, brown for the lower
#'   half of the response options and teal for the upper half.
#'
#' The other palettes are sequential: the regions go from light to dark with
#' the response options. A diverging palette suits a bipolar response format,
#' such as one that runs from disagreement to agreement. With an even number
#' of response options the two hues split them in halves; with an odd number
#' the middle option takes a neutral colour. It does not suit items whose
#' categories are levels of performance, such as the scores of a
#' partial-credit item, where there is no midpoint between two poles.
#'
#' `colours` changes single colours of the palette, for example
#' `colours = c(raykov_pusic = "black")`, and gives the regions any set of
#' colours, for example
#' `colours = list(regions = c("#FEE6CE", "#FDAE6B", "#E6550D"))`.
#'
#' @return A `ggplot` object.
#'
#' @seealso [compare_locators()] for the table of the whole-item locations and
#'   the agreement between the orderings that they produce.
#'
#' @examples
#' pars <- data.frame(
#'   item = c("i1", "i2", "i3"),
#'   a = c(1.2, 0.8, 1.5),
#'   b1 = c(-1.0, -0.5, 0.2), b2 = c(0.0, 0.4, 0.9), b3 = c(1.1, 1.6, 1.4)
#' )
#' ip <- itempars("grm", pars)
#' item_map(ip)
#'
#' # person estimates as a histogram, and labels for the items
#' set.seed(1)
#' scores <- rnorm(300, mean = 0.3)
#' item_map(ip, persons = scores, labels = c(i1 = "First item"))
#'
#' # regions of the response options
#' item_map(ip, template = "regions",
#'          category_labels = c("Never", "Seldom", "Often", "Always"))
#'
#' # classical Wright map, and its version with one line for all the items
#' item_map(ip, persons = scores, template = "wright")
#' item_map(ip, persons = scores, template = "wright_line", index = "li_mean")
#'
#' @examplesIf requireNamespace("lavaan", quietly = TRUE)
#' # a fitted model, with the factor scores of the respondents
#' fit <- lavaan::cfa("attitude =~ Comfort + Work + Future + Benefit",
#'                    data = science, ordered = TRUE, std.lv = TRUE)
#' item_map(as_itempars(fit), persons = as.numeric(lavaan::lavPredict(fit)),
#'          category_labels = c("Strongly disagree", "Disagree", "Agree",
#'                              "Strongly agree"))
#'
#' # the whole-item locations with their confidence intervals
#' item_map(as_itempars(fit), template = "intervals")
#' @export
item_map <- function(x, persons = NULL, by = "item", order = TRUE, ...) {
  UseMethod("item_map")
}

#' @export
item_map.default <- function(x, persons = NULL, by = "item", order = TRUE,
                             ...) {
  stop("`x` must be an `itempars` or an `itemloc` object; see ",
       "`as_itempars()`, `itempars()` and `item_locations()`.", call. = FALSE)
}

# What each template sets.
.map_templates <- list(
  points = list(geometry = "points", orientation = "horizontal",
                show = "both", single_line = FALSE),
  intervals = list(geometry = "intervals", orientation = "horizontal",
                   show = "both", single_line = FALSE),
  regions = list(geometry = "regions", orientation = "horizontal",
                 show = "both", single_line = FALSE),
  wright = list(geometry = "points", orientation = "vertical",
                show = "both", single_line = FALSE),
  wright_line = list(geometry = "points", orientation = "vertical",
                     show = "items", single_line = TRUE)
)

.one_of <- function(value, choices, name) {
  if (!is.character(value) || length(value) != 1L || !value %in% choices) {
    stop("`", name, "` must be one of: ",
         paste0("\"", choices, "\"", collapse = ", "), ".", call. = FALSE)
  }
  value
}

#' @rdname item_map
#' @export
item_map.itempars <- function(x, persons = NULL, by = "item", order = TRUE,
                              template = "points", orientation = NULL,
                              show = NULL, index = NULL, p = 1 / 2,
                              labels = NULL, category_labels = NULL,
                              palette = "okabe_ito", colours = NULL,
                              single_line = NULL,
                              persons_metric = "model", bins = NULL,
                              level = 0.95, ...) {
  by <- .one_of(by, c("item", "category"), "by")
  opt <- .map_templates[[.one_of(template, names(.map_templates),
                                 "template")]]
  if (!is.null(orientation)) {
    opt$orientation <- .one_of(orientation, c("horizontal", "vertical"),
                               "orientation")
  }
  continuous <- x$family %in% c("linear", "crm")
  if (!is.null(show)) {
    opt$show <- .one_of(show, c("both", "categories", "items"), "show")
    if (continuous && identical(opt$show, "categories")) {
      stop("Model \"", x$model, "\" has no score categories to show.",
           call. = FALSE)
    }
  }
  if (!is.null(single_line)) {
    if (!is.logical(single_line) || length(single_line) != 1L ||
        is.na(single_line)) {
      stop("`single_line` must be TRUE or FALSE.", call. = FALSE)
    }
    opt$single_line <- single_line
  }
  if (continuous) {
    if (identical(by, "category")) {
      stop("`by = \"category\"` needs a model with score categories; model \"",
           x$model, "\" has none.", call. = FALSE)
    }
    opt$show <- "items"
    opt$geometry <- if (identical(opt$geometry, "regions")) {
      "points"
    } else {
      opt$geometry
    }
  }
  if (identical(by, "category")) {
    if (!identical(opt$geometry, "points") ||
        !identical(opt$orientation, "horizontal")) {
      stop("`by = \"category\"` is drawn with the \"points\" template in a ",
           "horizontal map.", call. = FALSE)
    }
    opt$show <- "categories"
  }

  categories <- NULL
  if (!identical(opt$show, "items")) {
    if (!is.numeric(p) || length(p) != 1L) {
      stop("`p` must be a single probability; for several, map the result ",
           "of `rp_locations()` one at a time.", call. = FALSE)
    }
    loc <- as.data.frame(rp_locations(x, p = p, se = "none"))
    categories <- data.frame(
      item = loc$item, category = loc$category, estimate = loc$estimate,
      label = paste0(loc$item, ":", loc$category), stringsAsFactors = FALSE
    )
  }
  whole <- NULL
  if (!identical(opt$show, "categories")) {
    if (is.null(index)) {
      available <- .item_indices(x$family)
      index <- intersect("raykov_pusic", available)
      if (length(index) == 0L) {
        index <- available[1L]
      }
    }
    intervals <- identical(opt$geometry, "intervals") && !is.null(x$vcov)
    if (identical(opt$geometry, "intervals") && is.null(x$vcov)) {
      message("The object has no covariance matrix of the parameters, so ",
              "the whole-item locations are drawn without intervals.")
    }
    whole <- as.data.frame(item_locations(
      x, index = index, se = if (intervals) "delta" else "none",
      level = level
    ))
    whole <- whole[, c("item", "index", "estimate", "lower", "upper")]
  }
  persons_metric <- .one_of(persons_metric, c("model", "standardized"),
                            "persons_metric")
  persons <- .persons_spec(persons, known = isTRUE(x$latent_known),
                           metric = "standardized", bins = bins)
  if (identical(persons$kind, "histogram") &&
      identical(persons_metric, "model")) {
    latent <- summary(x)$latent
    if (nrow(latent) > 1L) {
      stop("The object has several latent variables, so the person ",
           "estimates cannot be standardized: give those of the latent ",
           "variable of the items mapped, standardized, with ",
           "`persons_metric = \"standardized\"`.", call. = FALSE)
    }
    persons$values <- (persons$values - latent$mean) / sqrt(latent$variance)
  }
  .draw_item_map(categories, whole, items = x$items$item, persons = persons,
                 by = by, order = order, labels = labels,
                 category_labels = category_labels, palette = palette,
                 colours = colours, metric = "standardized", opt = opt)
}

#' @rdname item_map
#' @export
item_map.itemloc <- function(x, persons = NULL, by = "item", order = TRUE,
                             orientation = "horizontal", labels = NULL,
                             category_labels = NULL, palette = "okabe_ito",
                             colours = NULL, bins = NULL, ...) {
  by <- .one_of(by, c("item", "category"), "by")
  opt <- .map_templates$points
  opt$orientation <- .one_of(orientation, c("horizontal", "vertical"),
                             "orientation")
  loc <- x$locations
  items <- unique(loc$item)
  persons <- .persons_spec(persons, known = FALSE, metric = x$metric,
                           bins = bins)
  categories <- NULL
  whole <- NULL
  if (identical(x$type, "item")) {
    if (identical(by, "category")) {
      stop("`by = \"category\"` needs locations of score categories, and ",
           "these are whole-item locations.", call. = FALSE)
    }
    opt$show <- "items"
    whole <- loc[, c("item", "index", "estimate")]
    whole$lower <- NA_real_
    whole$upper <- NA_real_
  } else {
    several <- if (identical(x$type, "category")) {
      length(unique(loc$type)) > 1L
    } else {
      length(unique(loc$p)) > 1L
    }
    if (several) {
      stop("The map draws one kind of category location: compute a single ",
           if (identical(x$type, "category")) "`type`" else "probability `p`",
           ".", call. = FALSE)
    }
    opt$show <- "categories"
    side <- if (is.null(loc$side) || all(is.na(loc$side))) {
      ""
    } else {
      ifelse(is.na(loc$side), "", paste0(":", loc$side))
    }
    categories <- data.frame(
      item = loc$item, category = loc$category, estimate = loc$estimate,
      label = paste0(loc$item, ":", loc$category, side),
      stringsAsFactors = FALSE
    )
  }
  if (identical(by, "category") &&
      !identical(opt$orientation, "horizontal")) {
    stop("`by = \"category\"` is drawn in a horizontal map.", call. = FALSE)
  }
  .draw_item_map(categories, whole, items = items, persons = persons, by = by,
                 order = order, labels = labels,
                 category_labels = category_labels, palette = palette,
                 colours = colours, metric = x$metric, opt = opt)
}

# Symbols of the whole-item locations, in the order in which they are drawn.
# The symbols made of lines are drawn thicker.
.map_symbols <- list(
  shape = c(18, 4, 17, 15, 3, 8, 16),
  open = c(23, 4, 24, 22, 3, 8, 21),
  size = c(3.4, 2.6, 2.6, 2.6, 2.6, 2.6, 2.6),
  stroke = c(0.5, 1.1, 0.5, 0.5, 1.1, 1.1, 0.5)
)

# Colour palettes. `indices`: the colours of the whole-item locations, in the
# order in which they are drawn. `regions`: the colours between which those
# of the regions are interpolated, from the lowest response option; a
# diverging palette gives the two halves and the colour of the middle option.
.map_palettes <- list(
  okabe_ito = list(
    indices = c("#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00",
                "#000000", "#56B4E9"),
    categories = "grey35", persons = "grey82",
    regions = c("#E3EEF6", "#0072B2")
  ),
  classic = list(
    indices = c("#B2182B", "#2166AC", "#1B7837", "#762A83", "#E08214",
                "#4D4D4D", "#01665E"),
    categories = "grey45", persons = "grey80",
    regions = c("#DFE8F0", "#2B5C8A")
  ),
  grey = list(
    indices = c("black", "grey45", "black", "grey45", "black", "grey45",
                "black"),
    categories = "grey40", persons = "grey85",
    regions = c("grey92", "grey35")
  ),
  warm = list(
    indices = c("#08306B", "#D94801", "#7F2704", "#2171B5", "#A63603",
                "#4D4D4D", "#6BAED6"),
    categories = "grey40", persons = "#FDD0A2",
    regions = c("#FEE6CE", "#D94801")
  ),
  teal = list(
    indices = c("#01665E", "#8E0152", "#35978F", "#C51B7D", "#003C30",
                "#4D4D4D", "#DE77AE"),
    categories = "grey35", persons = "#CFE5E1",
    regions = c("#D2EEEA", "#99CFD1", "#67A9B6", "#3B809A", "#2A5676")
  ),
  purple = list(
    indices = c("#54278F", "#E08214", "#807DBA", "#B35806", "#3F007D",
                "#4D4D4D", "#FDB863"),
    categories = "grey35", persons = "#DEDAEB",
    regions = c("#DAD6FA", "#A79FE1", "#6D60BB", "#312271")
  ),
  tol = list(
    indices = c("#4477AA", "#EE6677", "#228833", "#AA3377", "#66CCEE",
                "#CCBB44", "#BBBBBB"),
    categories = "grey35", persons = "grey82",
    regions = c("#C3DBFD", "#79ABE2", "#0072B4", "#00366C")
  ),
  viridis = list(
    indices = c("#4B0055", "#009B95", "#353E7C", "#00BE7D", "#007094",
                "#4D4D4D", "#96D84B"),
    categories = "grey35", persons = "grey82",
    regions = c("#4B0055", "#353E7C", "#007094", "#009B95", "#00BE7D",
                "#96D84B", "#FDE333")
  ),
  brown_teal = list(
    indices = c("#000000", "#8C510A", "#01665E", "#4D4D4D", "#BF812D",
                "#35978F", "#543005"),
    categories = "grey35", persons = "grey82",
    regions = list(low = c("#A6611A", "#DFC27D"), mid = "#F5F5F5",
                   high = c("#80CDC1", "#018571"))
  )
)

# The colours of `n` regions, from the lowest response option.
.region_colours <- function(regions, n) {
  ramp <- function(cols, k) grDevices::colorRampPalette(cols)(k)
  if (is.list(regions)) {
    half <- n %/% 2L
    low <- if (half == 1L) regions$low[1L] else ramp(regions$low, half)
    high <- if (half == 1L) regions$high[2L] else ramp(regions$high, half)
    return(c(low, if (n %% 2L == 1L) regions$mid, high))
  }
  if (length(regions) == n) regions else ramp(regions, n)
}

# The palette with the changes asked in `colours`: a list with the colour of
# each whole-item location in `indices` (by name) and the other elements of
# a palette.
.map_colours <- function(palette, colours, indices, regions) {
  cols <- .map_palettes[[.one_of(palette, names(.map_palettes), "palette")]]
  cols$indices <- stats::setNames(
    if (regions) rep("black", length(indices)) else
      cols$indices[seq_along(indices)], indices
  )
  if (is.null(colours)) {
    return(cols)
  }
  valid <- unique(c("categories", "persons", "regions", "regions_low",
                    "regions_high", names(.index_labels), indices))
  wrong <- paste0("`colours` must be a named character vector or list with ",
                  "names among: ", paste(valid, collapse = ", "), ".")
  if (is.character(colours) && !is.null(names(colours))) {
    colours <- split(unname(colours), names(colours))
  }
  if (!is.list(colours) || is.null(names(colours)) ||
      !all(names(colours) %in% valid) ||
      !all(vapply(colours, is.character, logical(1)))) {
    stop(wrong, call. = FALSE)
  }
  known <- tryCatch({
    grDevices::col2rgb(unlist(colours))
    TRUE
  }, error = function(e) FALSE)
  if (!known) {
    stop("`colours` has a value that is not a colour.", call. = FALSE)
  }
  single <- setdiff(names(colours), "regions")
  if (any(lengths(colours[single]) != 1L)) {
    stop("`colours` takes one colour for each name, except for ",
         "\"regions\".", call. = FALSE)
  }
  if (!is.null(colours[["regions"]])) {
    if (length(colours[["regions"]]) < 2L) {
      stop("`colours`: \"regions\" needs two or more colours.", call. = FALSE)
    }
    cols$regions <- colours[["regions"]]
  }
  ends <- intersect(c("regions_low", "regions_high"), names(colours))
  if (length(ends) > 0L) {
    current <- .region_colours(cols$regions, 2L)
    if ("regions_low" %in% ends) current[1L] <- colours[["regions_low"]]
    if ("regions_high" %in% ends) current[2L] <- colours[["regions_high"]]
    cols$regions <- current
  }
  for (name in intersect(c("categories", "persons"), names(colours))) {
    cols[[name]] <- colours[[name]]
  }
  for (name in intersect(names(cols$indices), names(colours))) {
    cols$indices[[name]] <- colours[[name]]
  }
  cols
}

# Legend labels of the indices, as plotmath expressions.
.index_labels <- c(
  raykov_pusic = "theta[l]", li_mean = "LI[mean]", li_median = "LI[median]",
  li_trimmed = "LI[trimmed]", li_irf = "LI[IRF]", ferrando = "b[F]",
  crm = "b"
)

# What to draw for the persons: NULL, a normal distribution or a histogram.
.persons_spec <- function(persons, known, metric, bins) {
  if (!is.null(bins) && (!is.numeric(bins) || length(bins) != 1L ||
                         is.na(bins) || bins < 1)) {
    stop("`bins` must be a positive number.", call. = FALSE)
  }
  standardized <- identical(metric, "standardized")
  if (is.null(persons)) {
    if (known && standardized) {
      return(list(kind = "normal", mean = 0, sd = 1))
    }
    return(NULL)
  }
  wrong <- paste0("`persons` must be NULL, \"normal\", \"none\", ",
                  "`c(mean = , sd = )` or a numeric vector of person ",
                  "estimates.")
  if (is.character(persons)) {
    if (length(persons) != 1L || !persons %in% c("normal", "none")) {
      stop(wrong, call. = FALSE)
    }
    if (identical(persons, "none")) {
      return(NULL)
    }
    if (!standardized) {
      stop("`persons = \"normal\"` is the distribution of the standardized ",
           "latent variable, and these locations are in the metric of the ",
           "model. Give the person estimates, or `c(mean = , sd = )`.",
           call. = FALSE)
    }
    if (!known) {
      stop("The distribution of the latent variable is not known for these ",
           "parameters, so the one implied by the model is not drawn. Give ",
           "the person estimates, `c(mean = , sd = )`, or state `lv_mean` ",
           "and `lv_var` in `itempars()`.", call. = FALSE)
    }
    return(list(kind = "normal", mean = 0, sd = 1))
  }
  if (!is.numeric(persons)) {
    stop(wrong, call. = FALSE)
  }
  if (length(persons) == 2L && setequal(names(persons), c("mean", "sd"))) {
    if (anyNA(persons) || persons[["sd"]] <= 0) {
      stop("`persons = c(mean = , sd = )` needs a positive `sd`.",
           call. = FALSE)
    }
    return(list(kind = "normal", mean = persons[["mean"]],
                sd = persons[["sd"]]))
  }
  values <- persons[is.finite(persons)]
  dropped <- length(persons) - length(values)
  if (dropped > 0L) {
    message(dropped, if (dropped == 1L) " person estimate that is"
            else " person estimates that are",
            " missing or not finite (as the maximum likelihood estimates ",
            "of extreme response patterns) ",
            if (dropped == 1L) "is" else "are", " not drawn.")
  }
  if (length(values) < 2L) {
    stop("`persons` needs at least two person estimates.", call. = FALSE)
  }
  list(kind = "histogram", values = values, bins = bins)
}

# Draws the map from the locations of the categories (item, category,
# estimate, label) and the whole-item locations (item, index, estimate, lower,
# upper); either can be NULL. Every layer is built with the latent variable
# in `theta` and the place of the item in `pos`, and `.orient()` turns them
# into x and y for the orientation of the map.
.draw_item_map <- function(categories, whole, items, persons, by, order,
                           labels, category_labels, palette, colours, metric,
                           opt) {
  if (!is.logical(order) || length(order) != 1L || is.na(order)) {
    stop("`order` must be TRUE or FALSE.", call. = FALSE)
  }
  horizontal <- identical(opt$orientation, "horizontal")
  drop_missing <- function(d) {
    if (is.null(d)) {
      return(NULL)
    }
    missing <- is.na(d$estimate)
    if (any(missing)) {
      message(sum(missing), if (sum(missing) == 1L) " location" else
        " locations", " that do not exist are not drawn.")
    }
    d[!missing, , drop = FALSE]
  }
  categories <- drop_missing(categories)
  whole <- drop_missing(whole)
  if (sum(nrow(categories), nrow(whole)) == 0L) {
    stop("There are no locations to draw.", call. = FALSE)
  }
  if (opt$single_line && (horizontal || !identical(opt$show, "items"))) {
    stop("`single_line = TRUE` needs a vertical map that shows only ",
         "whole-item locations (`show = \"items\"`).", call. = FALSE)
  }
  if (opt$single_line && length(unique(whole$index)) > 1L) {
    stop("`single_line = TRUE` draws a single whole-item location; choose ",
         "one with `index`.", call. = FALSE)
  }

  # labels and colours
  item_labels <- stats::setNames(items, items)
  if (!is.null(labels)) {
    if (!is.character(labels) || is.null(names(labels)) ||
        !all(names(labels) %in% items)) {
      stop("`labels` must be a character vector named with item names: ",
           paste(items, collapse = ", "), ".", call. = FALSE)
    }
    item_labels[names(labels)] <- labels
  }
  indices <- if (is.null(whole)) character(0) else unique(whole$index)
  if (length(indices) > length(.map_symbols$shape)) {
    stop("At most ", length(.map_symbols$shape), " whole-item locations ",
         "can be drawn.", call. = FALSE)
  }
  regions <- identical(opt$geometry, "regions") &&
    !identical(opt$show, "items")
  cols <- .map_colours(palette, colours, indices, regions)
  n_cat <- if (is.null(categories) || nrow(categories) == 0L) {
    0L
  } else {
    max(categories$category)
  }
  if (!is.null(category_labels)) {
    if (!is.character(category_labels) ||
        (n_cat > 0L && length(category_labels) != n_cat + 1L)) {
      stop("`category_labels` must be a character vector with one label per ",
           "response option", if (n_cat > 0L) paste0(" (", n_cat + 1L, ")"),
           ", from the lowest.", call. = FALSE)
    }
  }

  # place of each row
  if (identical(by, "item")) {
    key <- if (!is.null(whole) && nrow(whole) > 0L) {
      first <- whole[whole$index == indices[1L], , drop = FALSE]
      stats::setNames(first$estimate, first$item)
    } else {
      tapply(categories$estimate, categories$item, mean)
    }
    rows <- items[items %in% c(categories$item, whole$item)]
    if (order) {
      rows <- rows[base::order(key[rows], na.last = TRUE)]
    }
    row_labels <- unname(item_labels[rows])
    if (!is.null(categories)) {
      categories$row <- categories$item
    }
    if (!is.null(whole)) {
      whole$row <- whole$item
    }
  } else {
    rows <- categories$label
    if (order) {
      rows <- rows[base::order(categories$estimate)]
    }
    row_labels <- rows
    relabel <- item_labels[item_labels != names(item_labels)]
    for (nm in names(relabel)) {
      mine <- startsWith(row_labels, paste0(nm, ":"))
      row_labels[mine] <- paste0(relabel[[nm]],
                                 substring(row_labels[mine], nchar(nm) + 1L))
    }
    categories$row <- categories$label
    whole <- NULL
  }
  n <- length(rows)
  # the first row at the top of a horizontal map and at the left of a
  # vertical one
  place <- stats::setNames(if (horizontal) rev(seq_len(n)) else seq_len(n),
                           rows)
  if (opt$single_line) {
    place[] <- 1
  }
  if (!is.null(categories)) {
    categories$pos <- unname(place[categories$row])
  }
  if (!is.null(whole)) {
    whole$pos <- unname(place[whole$row])
    whole$index <- factor(whole$index, levels = indices)
  }

  # range of the latent variable
  shown <- c(categories$estimate, whole$estimate, whole$lower, whole$upper)
  shown <- shown[is.finite(shown)]
  around <- if (is.null(persons)) {
    NULL
  } else if (identical(persons$kind, "normal")) {
    persons$mean + c(-3, 3) * persons$sd
  } else {
    range(persons$values)
  }
  limits <- range(c(shown, around))
  if (diff(limits) == 0) {
    limits <- limits + c(-1, 1)
  }

  # panels: the persons and the items
  items_panel <- " "
  panels <- c("Persons", items_panel)
  in_items <- function(d) {
    d$panel <- factor(items_panel, levels = panels)
    d
  }
  extent <- if (opt$single_line) c(0.6, 3.4) else c(1, n)
  layers <- list()
  add <- function(layer) {
    layers[[length(layers) + 1L]] <<- layer
  }
  point_aes <- ggplot2::aes(x = .data$x, y = .data$y)

  # guide lines of the rows and the origin of the standardized metric
  if (opt$single_line) {
    add(ggplot2::geom_segment(
      data = .orient(in_items(data.frame(theta = limits[1L], pos = 1,
                                         theta_end = limits[2L],
                                         pos_end = 1)), horizontal),
      mapping = ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend,
                             yend = .data$yend),
      colour = "grey70", linewidth = 0.4
    ))
  } else {
    guide <- in_items(data.frame(pos = seq_len(n)))
    add(if (horizontal) {
      ggplot2::geom_hline(data = guide,
                          mapping = ggplot2::aes(yintercept = .data$pos),
                          colour = "grey92")
    } else {
      ggplot2::geom_vline(data = guide,
                          mapping = ggplot2::aes(xintercept = .data$pos),
                          colour = "grey92")
    })
  }
  if (identical(metric, "standardized") && !regions) {
    zero <- in_items(data.frame(theta = 0))
    add(if (horizontal) {
      ggplot2::geom_vline(data = zero,
                          mapping = ggplot2::aes(xintercept = .data$theta),
                          linetype = 2, colour = "grey60")
    } else {
      ggplot2::geom_hline(data = zero,
                          mapping = ggplot2::aes(yintercept = .data$theta),
                          linetype = 2, colour = "grey60")
    })
  }

  # score categories
  fill_scale <- NULL
  if (!is.null(categories) && nrow(categories) > 0L) {
    categories$text <- if (is.null(category_labels)) {
      NA_character_
    } else {
      category_labels[categories$category + 1L]
    }
    cat_data <- .orient(in_items(data.frame(
      theta = categories$estimate, pos = categories$pos,
      text = categories$text, item = categories$item,
      estimate = categories$estimate, stringsAsFactors = FALSE
    )), horizontal)
    if (identical(opt$geometry, "regions")) {
      bands <- do.call(rbind, lapply(split(categories, categories$item),
                                     function(d) {
        d <- d[base::order(d$category), , drop = FALSE]
        # a region needs every category location of the item, in order
        if (!identical(as.integer(d$category), seq_len(nrow(d))) ||
            is.unsorted(d$estimate)) {
          return(NULL)
        }
        cuts <- c(-Inf, d$estimate, Inf)
        k <- nrow(d) + 1L
        data.frame(item = d$item[1L], theta = cuts[seq_len(k)],
                   theta_end = cuts[seq_len(k) + 1L],
                   pos = d$pos[1L] - 0.3, pos_end = d$pos[1L] + 0.3,
                   category = seq_len(k) - 1L, stringsAsFactors = FALSE)
      }))
      skipped <- setdiff(unique(categories$item), bands$item)
      if (length(skipped) > 0L) {
        message("The regions of ", paste(skipped, collapse = ", "),
                " are not drawn: some of their category locations do not ",
                "exist or are not ordered.")
      }
      if (is.null(bands)) {
        stop("There are no regions to draw.", call. = FALSE)
      }
      levels_k <- seq_len(n_cat + 1L) - 1L
      bands$category <- factor(bands$category, levels = levels_k)
      add(ggplot2::geom_rect(
        data = .orient(in_items(bands), horizontal),
        mapping = ggplot2::aes(xmin = .data$x, xmax = .data$xend,
                               ymin = .data$y, ymax = .data$yend,
                               fill = .data$category),
        colour = "white", linewidth = 0.3
      ))
      fill_scale <- ggplot2::scale_fill_manual(
        values = stats::setNames(
          .region_colours(cols$regions, length(levels_k)), levels_k
        ),
        labels = if (is.null(category_labels)) levels_k else category_labels,
        name = if (is.null(category_labels)) "Score category" else NULL,
        drop = FALSE
      )
    } else if (identical(opt$geometry, "intervals")) {
      span <- do.call(rbind, lapply(split(categories, categories$item),
                                    function(d) {
        data.frame(theta = min(d$estimate), theta_end = max(d$estimate),
                   pos = d$pos[1L], pos_end = d$pos[1L])
      }))
      marks <- data.frame(theta = categories$estimate,
                          theta_end = categories$estimate,
                          pos = categories$pos - 0.13,
                          pos_end = categories$pos + 0.13)
      segment_aes <- ggplot2::aes(x = .data$x, y = .data$y,
                                  xend = .data$xend, yend = .data$yend)
      add(ggplot2::geom_segment(data = .orient(in_items(span), horizontal),
                                mapping = segment_aes, colour = "grey75",
                                linewidth = 0.5))
      add(ggplot2::geom_segment(data = .orient(in_items(marks), horizontal),
                                mapping = segment_aes,
                                colour = cols$categories,
                                linewidth = 0.5))
      if (!is.null(category_labels)) {
        text <- cat_data
        text$pos <- categories$pos - 0.3
        text <- .orient(text, horizontal)
        add(ggplot2::geom_text(data = text, mapping = ggplot2::aes(
          x = .data$x, y = .data$y, label = .data$text
        ), size = 2.6, colour = "grey30"))
      }
    } else if (is.null(category_labels)) {
      add(ggplot2::geom_point(data = cat_data, mapping = point_aes,
                              shape = 21, fill = "white",
                              colour = cols$categories, size = 2))
    } else {
      add(ggplot2::geom_text(data = cat_data, mapping = ggplot2::aes(
        x = .data$x, y = .data$y, label = .data$text
      ), size = 2.9, colour = cols$categories))
    }
  }

  # whole-item locations
  index_scales <- list()
  if (!is.null(whole) && nrow(whole) > 0L) {
    k <- seq_along(indices)
    offset <- rep(0, length(indices))
    if (identical(opt$geometry, "intervals") &&
        !identical(opt$show, "items")) {
      offset <- if (length(indices) == 1L) {
        0.24
      } else {
        seq(0.26, -0.26, length.out = length(indices))
      }
    } else if (!horizontal && !opt$single_line &&
               !identical(opt$show, "items")) {
      # beside the column of the categories
      offset <- seq(0.3, -0.3, length.out = max(2L, length(indices)))[k]
    }
    whole$stroke <- .map_symbols$stroke[as.integer(whole$index)]
    whole_data <- in_items(data.frame(
      theta = whole$estimate,
      pos = whole$pos + offset[as.integer(whole$index)],
      index = whole$index, stroke = whole$stroke, item = whole$item,
      estimate = whole$estimate, stringsAsFactors = FALSE
    ))
    if (any(is.finite(whole$lower))) {
      bars <- in_items(data.frame(
        theta = whole$lower, theta_end = whole$upper,
        pos = whole_data$pos, pos_end = whole_data$pos, index = whole$index
      ))
      add(ggplot2::geom_segment(
        data = .orient(bars, horizontal),
        mapping = ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend,
                               yend = .data$yend, colour = .data$index),
        linewidth = 0.6, show.legend = FALSE
      ))
    }
    add(ggplot2::geom_point(
      data = .orient(whole_data, horizontal),
      mapping = ggplot2::aes(x = .data$x, y = .data$y,
                             colour = .data$index, shape = .data$index,
                             size = .data$index, stroke = .data$stroke),
      fill = "white"
    ))
    known <- indices %in% names(.index_labels)
    legend <- parse(text = unname(
      ifelse(known, .index_labels[indices], paste0("\"", indices, "\""))
    ))
    shapes <- if (regions) .map_symbols$open[k] else .map_symbols$shape[k]
    strokes <- if (regions) rep(1, length(k)) else .map_symbols$stroke[k]
    index_scales <- list(
      ggplot2::scale_colour_manual(
        values = cols$indices[indices], labels = legend, name = NULL
      ),
      ggplot2::scale_shape_manual(
        values = stats::setNames(shapes, indices), labels = legend,
        name = NULL
      ),
      ggplot2::scale_size_manual(
        values = stats::setNames(
          if (regions) rep(2.8, length(k)) else .map_symbols$size[k], indices
        ), labels = legend, name = NULL
      ),
      ggplot2::scale_continuous_identity(aesthetics = "stroke"),
      ggplot2::guides(colour = ggplot2::guide_legend(
        override.aes = list(stroke = strokes), order = 2
      ), shape = ggplot2::guide_legend(order = 2),
      size = ggplot2::guide_legend(order = 2))
    )
    if (opt$single_line) {
      beside <- whole[base::order(whole$estimate), , drop = FALSE]
      spread <- .spread_labels(beside$estimate, 0.045 * diff(limits))
      lines <- in_items(data.frame(theta = beside$estimate, pos = 1.06,
                                   theta_end = spread, pos_end = 1.3))
      add(ggplot2::geom_segment(
        data = .orient(lines, horizontal),
        mapping = ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend,
                               yend = .data$yend),
        colour = "grey70", linewidth = 0.3
      ))
      names_data <- .orient(in_items(data.frame(
        theta = spread, pos = 1.36,
        text = unname(item_labels[beside$item]), stringsAsFactors = FALSE
      )), horizontal)
      add(ggplot2::geom_text(data = names_data, mapping = ggplot2::aes(
        x = .data$x, y = .data$y, label = .data$text
      ), hjust = 0, size = 3.1, colour = "grey20"))
    }
  }

  # persons
  band <- .person_layers(persons, extent, limits, horizontal, cols$persons,
                         panels)

  plot <- ggplot2::ggplot()
  for (layer in c(band$under, layers, band$over)) {
    plot <- plot + layer
  }
  for (scale in c(index_scales, list(fill_scale))) {
    plot <- plot + scale
  }
  breaks <- if (opt$single_line) numeric(0) else seq_len(n)
  break_labels <- if (opt$single_line) {
    character(0)
  } else if (horizontal) {
    rev(row_labels)
  } else {
    row_labels
  }
  room <- ggplot2::expansion(add = c(0.6, 0.6))
  title <- if (identical(metric, "standardized")) {
    expression(theta ~ " (standardized latent variable)")
  } else {
    expression(eta ~ " (latent variable as identified in the model)")
  }
  if (horizontal) {
    plot <- plot +
      ggplot2::scale_y_continuous(breaks = breaks, labels = break_labels,
                                  expand = room) +
      ggplot2::coord_cartesian(xlim = limits) +
      ggplot2::labs(x = title, y = NULL)
    if (!is.null(persons)) {
      plot <- plot + ggplot2::facet_grid(panel ~ ., scales = "free_y",
                                         space = "free_y", switch = "y")
    }
  } else {
    plot <- plot +
      ggplot2::scale_x_continuous(breaks = breaks, labels = break_labels,
                                  expand = room) +
      ggplot2::coord_cartesian(ylim = limits) +
      ggplot2::labs(y = title, x = NULL)
    if (!is.null(persons)) {
      plot <- plot + ggplot2::facet_grid(. ~ panel, scales = "free_x",
                                         space = "free_x")
    }
  }
  no_grid <- ggplot2::element_blank()
  plot +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      legend.position = "bottom",
      legend.box = "horizontal",
      panel.grid.minor = no_grid,
      panel.grid.major.y = if (horizontal) no_grid else NULL,
      panel.grid.major.x = if (horizontal) NULL else no_grid,
      strip.placement = "outside",
      strip.text = ggplot2::element_text(size = 11),
      strip.text.y.left = ggplot2::element_text(angle = 90),
      panel.spacing = ggplot2::unit(6, "pt")
    )
}

# x and y of a layer from the latent variable (`theta`, `theta_end`) and the
# place of the item (`pos`, `pos_end`).
.orient <- function(d, horizontal) {
  if (horizontal) {
    d$x <- d$theta
    d$y <- d$pos
    d$xend <- d$theta_end
    d$yend <- d$pos_end
  } else {
    d$x <- d$pos
    d$y <- d$theta
    d$xend <- d$pos_end
    d$yend <- d$theta_end
  }
  d
}

# Places for labels that are at least `gap` apart, as near as possible to
# the sorted values `at`.
.spread_labels <- function(at, gap) {
  out <- at
  for (i in seq_along(out)[-1L]) {
    out[i] <- max(out[i], out[i - 1L] + gap)
  }
  out - mean(out - at)
}

# Layers of the panel of the persons. The panel lies far from the places of
# the items on the same scale, so that it takes none of their breaks, and it
# is a third as wide as their panel. In a horizontal map the distribution
# rises from the bottom of the panel; in a vertical one it grows to the left,
# away from the items.
.person_layers <- function(persons, extent, limits, horizontal, fill,
                           panels) {
  if (is.null(persons)) {
    return(list(under = list(), over = list()))
  }
  tall <- max(0.8, (diff(extent) + 1.2) / 3 - 1.2)
  base <- 1000
  in_persons <- function(d) {
    d$panel <- factor("Persons", levels = panels)
    d
  }
  from_base <- function(height) {
    if (horizontal) base + tall * height else base + tall - tall * height
  }
  origin <- if (horizontal) base else base + tall
  frame <- .orient(in_persons(data.frame(theta = limits[1L],
                                         pos = c(base, base + tall))),
                   horizontal)
  under <- list(
    ggplot2::geom_rect(
      data = in_persons(data.frame(a = 1)),
      mapping = ggplot2::aes(xmin = -Inf, xmax = Inf, ymin = -Inf,
                             ymax = Inf),
      fill = "white", colour = NA
    ),
    ggplot2::geom_blank(data = frame,
                        mapping = ggplot2::aes(x = .data$x, y = .data$y))
  )
  if (identical(persons$kind, "normal")) {
    grid <- seq(limits[1L], limits[2L], length.out = 401L)
    density <- stats::dnorm(grid, persons$mean, persons$sd)
    outline <- .orient(in_persons(data.frame(
      theta = c(grid[1L], grid, grid[length(grid)]),
      pos = c(origin, from_base(density / max(density)), origin)
    )), horizontal)
    over <- list(ggplot2::geom_polygon(
      data = outline, mapping = ggplot2::aes(x = .data$x, y = .data$y),
      fill = fill, colour = "grey55", linewidth = 0.4
    ))
  } else {
    h <- graphics::hist(
      persons$values, plot = FALSE,
      breaks = if (is.null(persons$bins)) "FD" else
        seq(min(persons$values), max(persons$values),
            length.out = round(persons$bins) + 1L)
    )
    bars <- .orient(in_persons(data.frame(
      theta = h$breaks[-length(h$breaks)], theta_end = h$breaks[-1L],
      pos = origin, pos_end = from_base(h$counts / max(h$counts))
    )), horizontal)
    over <- list(ggplot2::geom_rect(
      data = bars,
      mapping = ggplot2::aes(xmin = .data$x, xmax = .data$xend,
                             ymin = .data$y, ymax = .data$yend),
      fill = fill, colour = "white", linewidth = 0.15
    ))
  }
  list(under = under, over = over)
}

#' Plot methods
#'
#' `plot()` and `autoplot()` draw the item map of an `itempars` or an
#' `itemloc` object; see [item_map()], which receives the arguments in `...`.
#'
#' @param x,object An `itempars` or an `itemloc` object.
#' @param ... Arguments of [item_map()].
#' @return `autoplot()` returns the `ggplot` object; `plot()` prints it and
#'   returns it invisibly.
#' @examples
#' pars <- data.frame(
#'   item = c("i1", "i2"),
#'   a = c(1.2, 0.8),
#'   b1 = c(-1.5, -0.5), b2 = c(0, 0.4), b3 = c(1.1, 2.3)
#' )
#' ip <- itempars("grm", pars)
#' plot(ip)
#' plot(rp_locations(ip, p = 2/3, se = "none"))
#' ggplot2::autoplot(ip, template = "regions")
#' @name plot-methods
NULL

#' @rdname plot-methods
#' @export
plot.itempars <- function(x, ...) {
  map <- item_map(x, ...)
  print(map)
  invisible(map)
}

#' @rdname plot-methods
#' @export
plot.itemloc <- plot.itempars

#' @rdname plot-methods
#' @exportS3Method ggplot2::autoplot
autoplot.itempars <- function(object, ...) {
  item_map(object, ...)
}

#' @rdname plot-methods
#' @exportS3Method ggplot2::autoplot
autoplot.itemloc <- autoplot.itempars
