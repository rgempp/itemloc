# The item map is checked through the data of its layers. The reference is
# the factor model for the `science` items as ordinal indicators (see
# test-fixture-science.R): the map has the thresholds of each item, its
# Raykov-Pusic location and the mean of its thresholds, the items ordered by
# the first of the two and the distribution of the persons above them.
science_cfa <- function(vcov = FALSE) {
  pt <- utils::read.csv(test_path("fixtures", "science_cfa_partable.csv"),
                        stringsAsFactors = FALSE)
  pt$rhs[is.na(pt$rhs)] <- ""
  v <- NULL
  if (vcov) {
    v <- as.matrix(utils::read.csv(test_path("fixtures",
                                             "science_cfa_vcov.csv"),
                                   row.names = 1))
  }
  .itempars_from_partable(pt, parameterization = "delta",
                          ordered = names(science), latent = "attitude",
                          vcov = v)
}
reference <- function() {
  fx <- utils::read.csv(test_path("fixtures", "science_locations.csv"),
                        stringsAsFactors = FALSE)
  fx$label <- paste("Statement on", tolower(fx$item))
  fx
}
layers_of <- function(map, geom) {
  Filter(function(l) inherits(l$geom, geom), map$layers)
}
data_of <- function(map, geom) lapply(layers_of(map, geom), function(l) l$data)
points_of <- function(map) data_of(map, "GeomPoint")
axis_labels <- function(map, axis = "y") {
  built <- ggplot2::ggplot_build(map)
  panel <- length(built$layout$panel_params)
  built$layout$panel_params[[panel]][[axis]]$get_labels()
}
grm <- function(...) {
  itempars("grm", data.frame(
    item = c("i1", "i2", "i3"), a = c(1.2, 0.8, 1.5),
    b1 = c(-1.0, -0.5, 0.2), b2 = c(0.0, 0.4, 0.9), b3 = c(1.1, 1.6, 1.4)
  ), ...)
}

test_that("item_map() draws the reference locations of the science items", {
  ip <- science_cfa()
  fx <- reference()
  labs <- stats::setNames(fx$label, fx$item)
  map <- item_map(ip, index = c("raykov_pusic", "li_mean"), labels = labs)
  expect_true(inherits(map, "ggplot"))
  pts <- points_of(map)
  expect_length(pts, 2L)

  # open circles: the three thresholds of each item
  thresholds <- pts[[1]]
  expect_equal(nrow(thresholds), 12L)
  b <- coef(ip)[, paste0("b", 1:3)]
  for (item in rownames(b)) {
    expect_equal(sort(thresholds$estimate[thresholds$item == item]),
                 unname(b[item, ]), tolerance = 1e-8)
  }
  expect_equal(thresholds$x, thresholds$estimate)
  # filled symbols: two whole-item locations, whose values have six
  # decimals in the reference
  whole <- pts[[2]]
  expect_equal(levels(whole$index), c("raykov_pusic", "li_mean"))
  for (i in seq_len(nrow(fx))) {
    mine <- whole[whole$item == fx$item[i], ]
    expect_lt(abs(mine$estimate[mine$index == "raykov_pusic"] -
                    fx$theta_l[i]), 1e-5)
    expect_lt(abs(mine$estimate[mine$index == "li_mean"] - fx$LImean[i]),
              1e-5)
  }
  # rows ordered by the Raykov-Pusic location, the lowest at the top; the
  # reference lists the items in that order
  first <- whole[whole$index == "raykov_pusic", ]
  expect_equal(first$item[order(-first$pos)], fx$item)
  expect_equal(axis_labels(map), rev(fx$label))
  # the latent distribution of a fitted model is known: the persons are the
  # standard normal distribution, in a panel of their own
  curve <- data_of(map, "GeomPolygon")
  expect_length(curve, 1L)
  expect_equal(range(curve[[1]]$theta), range(c(thresholds$estimate, -3, 3)))
  expect_equal(levels(curve[[1]]$panel)[1], "Persons")
  inner <- curve[[1]][-c(1, nrow(curve[[1]])), ]
  expect_equal(inner$theta[which.max(inner$pos)], 0, tolerance = 0.02)
})

test_that("by default the map shows the thresholds and one whole-item location", {
  ip <- grm()
  pts <- points_of(item_map(ip))
  expect_equal(pts[[1]]$estimate,
               as.data.frame(rp_locations(ip, p = 1 / 2, se = "none"))$estimate)
  expect_equal(levels(pts[[2]]$index), "raykov_pusic")
  at67 <- points_of(item_map(ip, p = 2 / 3))[[1]]
  expect_equal(at67$estimate,
               as.data.frame(rp_locations(ip, se = "none"))$estimate)
  expect_error(item_map(ip, p = c(0.5, 0.8)), "single probability")
  seq_ip <- itempars("sequential", data.frame(item = c("s1", "s2"),
                                              a = c(1, 1.2), b1 = c(-1, 0),
                                              b2 = c(0.5, 1)))
  expect_equal(levels(points_of(item_map(seq_ip))[[2]]$index), "li_mean")
})

test_that("the persons are drawn only when their distribution is known or given", {
  # parameters given by hand: the latent distribution is not known
  ip <- grm()
  expect_length(data_of(item_map(ip), "GeomPolygon"), 0L)
  expect_error(item_map(ip, persons = "normal"), "is not known")
  # stated in itempars(): the standardized latent variable is N(0, 1)
  stated <- grm(lv_mean = 0.3, lv_var = 1.4)
  curve <- data_of(item_map(stated), "GeomPolygon")
  expect_length(curve, 1L)
  expect_length(data_of(item_map(stated, persons = "none"), "GeomPolygon"),
                0L)
  # a normal distribution chosen by the user
  shifted <- data_of(item_map(ip, persons = c(mean = 0.5, sd = 0.8)),
                     "GeomPolygon")[[1]]
  inner <- shifted[-c(1, nrow(shifted)), ]
  expect_equal(inner$theta[which.max(inner$pos)], 0.5, tolerance = 0.02)
  # person estimates: a histogram, over the range of the estimates
  set.seed(3)
  scores <- stats::rnorm(200, mean = 0.4)
  map <- item_map(stated, persons = scores, bins = 12)
  expect_length(data_of(map, "GeomPolygon"), 0L)
  rects <- data_of(map, "GeomRect")
  bars <- rects[[length(rects)]]
  expect_equal(nrow(bars), 12L)
  # scores computed by the program are in the metric of the model: with a
  # latent mean of 0.3 and a latent variance of 1.4 they are standardized
  expect_equal(range(c(bars$theta, bars$theta_end)),
               range((scores - 0.3) / sqrt(1.4)))
  as_given <- data_of(item_map(stated, persons = scores, bins = 12,
                               persons_metric = "standardized"), "GeomRect")
  as_given <- as_given[[length(as_given)]]
  expect_equal(range(c(as_given$theta, as_given$theta_end)), range(scores))
  expect_error(item_map(stated, persons = scores, persons_metric = "raw"),
               "`persons_metric` must be one of")
  # estimates that are not finite, as maximum likelihood ones can be
  expect_message(item_map(ip, persons = c(scores, Inf, -Inf, NA)),
                 "3 person estimates that are missing or not finite")
  expect_error(item_map(ip, persons = "uniform"), "`persons` must be NULL")
  expect_error(item_map(ip, persons = TRUE), "`persons` must be NULL")
  expect_error(item_map(ip, persons = 1), "at least two")
  expect_error(item_map(ip, persons = c(mean = 0, sd = -1)), "positive `sd`")
  expect_error(item_map(ip, persons = scores, bins = 0), "`bins`")
})

test_that("the rows can keep the order of the object", {
  rev_ip <- itempars("grm", data.frame(
    item = c("z", "y"), a = c(1, 1), b1 = c(1, -1), b2 = c(2, 0)
  ))
  kept <- points_of(item_map(rev_ip, order = FALSE))[[2]]
  expect_equal(kept$pos[kept$item == "z"], 2)
  sorted <- points_of(item_map(rev_ip))[[2]]
  expect_equal(sorted$pos[sorted$item == "z"], 1)
})

test_that("show chooses categories, whole-item locations or both", {
  ip <- grm()
  only_cat <- points_of(item_map(ip, show = "categories"))
  expect_length(only_cat, 1L)
  expect_equal(nrow(only_cat[[1]]), 9L)
  only_items <- points_of(item_map(ip, show = "items",
                                   index = c("li_mean", "li_irf")))
  expect_length(only_items, 1L)
  expect_equal(levels(only_items[[1]]$index), c("li_mean", "li_irf"))
  expect_error(item_map(ip, show = "all"), "`show` must be one of")
})

test_that("a vertical map has the latent variable on the vertical axis", {
  ip <- grm(lv_mean = 0, lv_var = 1)
  map <- item_map(ip, template = "wright")
  pts <- points_of(map)
  expect_equal(pts[[1]]$y, pts[[1]]$estimate)
  # the items from the lowest location at the left
  whole <- pts[[2]]
  expect_equal(whole$item[order(whole$pos)], c("i1", "i2", "i3"))
  expect_equal(axis_labels(map, "x"), c("i1", "i2", "i3"))
  # the distribution of the persons grows to the left of its base line
  curve <- data_of(map, "GeomPolygon")[[1]]
  base <- curve$pos[1]
  expect_true(all(curve$pos <= base + 1e-12))
  expect_lt(min(curve$pos), base)
  expect_equal(curve$x, curve$pos)
  # the same orientation asked for directly
  turned <- item_map(ip, orientation = "vertical", persons = "none")
  expect_equal(points_of(turned)[[1]]$y, points_of(turned)[[1]]$estimate)
  expect_error(item_map(ip, orientation = "diagonal"), "`orientation`")
})

test_that("the items can be drawn on a single line with their labels", {
  ip <- grm()
  map <- item_map(ip, template = "wright_line", labels = c(i2 = "Second"))
  pts <- points_of(map)
  expect_length(pts, 1L)
  expect_equal(unique(pts[[1]]$pos), 1)
  text <- data_of(map, "GeomText")[[1]]
  expect_setequal(text$text, c("i1", "Second", "i3"))
  # the labels keep the order of the locations and do not overlap
  expect_false(is.unsorted(text$theta))
  expect_true(all(diff(text$theta) > 0))
  expect_error(item_map(ip, single_line = TRUE), "needs a vertical map")
  expect_error(item_map(ip, template = "wright", single_line = TRUE),
               "needs a vertical map")
  expect_error(item_map(ip, template = "wright_line",
                        index = c("li_mean", "li_irf")),
               "single whole-item location")
  expect_equal(.spread_labels(c(0, 0.01, 0.02), 0.1), c(-0.09, 0.01, 0.11))
})

test_that("the intervals template draws the range of the item and confidence intervals", {
  ip <- science_cfa(vcov = TRUE)
  map <- item_map(ip, template = "intervals", persons = "none")
  segments <- data_of(map, "GeomSegment")
  expect_length(segments, 3L)
  b <- coef(ip)[, paste0("b", 1:3)]
  span <- segments[[1]]
  expect_equal(sort(span$theta), sort(unname(b[, 1])), tolerance = 1e-8)
  expect_equal(sort(span$theta_end), sort(unname(b[, 3])), tolerance = 1e-8)
  expect_equal(nrow(segments[[2]]), 12L)
  loc <- as.data.frame(item_locations(ip, "raykov_pusic", level = 0.9))
  bars <- data_of(item_map(ip, template = "intervals", persons = "none",
                           level = 0.9), "GeomSegment")[[3]]
  expect_equal(sort(bars$theta), sort(loc$lower), tolerance = 1e-8)
  expect_equal(sort(bars$theta_end), sort(loc$upper), tolerance = 1e-8)
  # without a covariance matrix there are no intervals
  expect_message(plain <- item_map(grm(), template = "intervals"),
                 "without intervals")
  expect_length(data_of(plain, "GeomSegment"), 2L)
})

test_that("the regions template divides each item at its category locations", {
  ip <- grm()
  map <- item_map(ip, template = "regions",
                  category_labels = c("Never", "Seldom", "Often", "Always"))
  rects <- data_of(map, "GeomRect")
  bands <- rects[[1]]
  expect_equal(nrow(bands), 12L)
  first <- bands[bands$item == "i1", ]
  expect_equal(first$theta, c(-Inf, -1, 0, 1.1))
  expect_equal(first$theta_end, c(-1, 0, 1.1, Inf))
  expect_equal(levels(bands$category), as.character(0:3))
  built <- ggplot2::ggplot_build(map)
  fill <- built$plot$scales$get_scales("fill")
  expect_equal(fill$get_labels(), c("Never", "Seldom", "Often", "Always"))
  expect_error(item_map(ip, template = "regions",
                        category_labels = c("a", "b")),
               "one label per response option \\(4\\)")
})

test_that("the response options can label the category locations", {
  ip <- grm()
  map <- item_map(ip, category_labels = c("Never", "Seldom", "Often",
                                          "Always"))
  # the locations are drawn as text: category k has the label of the option
  # reached there
  expect_length(points_of(map), 1L)
  text <- data_of(map, "GeomText")[[1]]
  expect_equal(text$text[text$item == "i1"], c("Seldom", "Often", "Always"))
  expect_error(item_map(ip, category_labels = 1:4), "`category_labels`")
})

test_that("colours can be changed", {
  ip <- grm()
  map <- item_map(ip, colours = c(raykov_pusic = "black",
                                  categories = "orange"))
  built <- ggplot2::ggplot_build(map)
  colour <- built$plot$scales$get_scales("colour")
  expect_equal(unname(colour$palette(1)), "black")
  open <- layers_of(map, "GeomPoint")[[1]]
  expect_equal(open$aes_params$colour, "orange")
  expect_error(item_map(ip, colours = c(items = "red")),
               "`colours` must be a named character vector or list")
  expect_error(item_map(ip, colours = "red"), "`colours` must be")
  expect_error(item_map(ip, colours = c(persons = "not-a-colour")),
               "not a colour")
  expect_error(item_map(ip, colours = list(persons = c("red", "blue"))),
               "one colour for each name")
  expect_error(item_map(ip, template = "regions",
                        colours = list(regions = "red")),
               "two or more colours")
})

fill_of <- function(map, n) {
  scale <- ggplot2::ggplot_build(map)$plot$scales$get_scales("fill")
  unname(scale$palette(n))
}
index_colours <- function(map, n) {
  scale <- ggplot2::ggplot_build(map)$plot$scales$get_scales("colour")
  unname(scale$palette(n))
}

test_that("the palettes set the colours of the map", {
  ip <- grm()
  expect_setequal(names(.map_palettes),
                  c("okabe_ito", "classic", "grey", "warm", "teal", "purple",
                    "tol", "viridis", "brown_teal"))
  for (name in names(.map_palettes)) {
    pal <- .map_palettes[[name]]
    expect_length(pal$indices, length(.map_symbols$shape))
    # every colour of every palette is one that R knows
    expect_silent(grDevices::col2rgb(unlist(pal)))
    map <- item_map(ip, palette = name, index = c("raykov_pusic", "li_mean"),
                    persons = c(mean = 0, sd = 1))
    expect_true(inherits(map, "ggplot"), info = name)
    expect_equal(index_colours(map, 2), pal$indices[1:2], info = name)
    expect_equal(layers_of(map, "GeomPoint")[[1]]$aes_params$colour,
                 pal$categories, info = name)
    expect_equal(layers_of(map, "GeomPolygon")[[1]]$aes_params$fill,
                 pal$persons, info = name)
    expect_true(inherits(item_map(ip, palette = name, template = "regions"),
                         "ggplot"), info = name)
  }
  # the default palette
  expect_equal(index_colours(item_map(ip), 1), "#D55E00")
  expect_equal(index_colours(item_map(ip, palette = "classic"), 1), "#B2182B")
  expect_error(item_map(ip, palette = "rainbow"), "`palette` must be one of")
  expect_error(item_map(ip, palette = c("grey", "warm")), "`palette`")
  # an itemloc object takes the palette as well
  rp <- rp_locations(ip, se = "none")
  expect_equal(layers_of(item_map(rp, palette = "grey"),
                         "GeomPoint")[[1]]$aes_params$colour, "grey40")
  # the colours asked are changed in the palette chosen
  map <- item_map(ip, palette = "grey", colours = c(raykov_pusic = "red"))
  expect_equal(index_colours(map, 1), "red")
})

test_that("the regions take a sequential or a diverging ramp", {
  # sequential: from the first colour of the palette to the last
  expect_equal(.region_colours(c("#FFFFFF", "#000000"), 2),
               c("#FFFFFF", "#000000"))
  three <- .region_colours(c("#FFFFFF", "#000000"), 3)
  expect_equal(three[c(1, 3)], c("#FFFFFF", "#000000"))
  expect_equal(.region_colours(.map_palettes$teal$regions, 5),
               .map_palettes$teal$regions)
  # diverging: two halves, with the neutral colour for an odd number
  div <- .map_palettes$brown_teal$regions
  expect_equal(.region_colours(div, 2), c(div$low[1], div$high[2]))
  expect_equal(.region_colours(div, 4), c(div$low, div$high))
  five <- .region_colours(div, 5)
  expect_equal(five, c(div$low, div$mid, div$high))
  seven <- .region_colours(div, 7)
  expect_length(seven, 7L)
  expect_equal(seven[c(1, 4, 7)], c(div$low[1], div$mid, div$high[2]))

  ip <- grm()
  expect_equal(fill_of(item_map(ip, template = "regions",
                                palette = "brown_teal"), 4),
               c(div$low, div$high))
  # one colour per response option, as given
  mine <- c("#111111", "#555555", "#999999", "#DDDDDD")
  expect_equal(fill_of(item_map(ip, template = "regions",
                                colours = list(regions = mine)), 4), mine)
  # two colours: the ends of a ramp, also as a character vector
  ends <- fill_of(item_map(ip, template = "regions",
                           colours = c(regions = "#FFFFFF",
                                       regions = "#000000")), 4)
  expect_equal(ends[c(1, 4)], c("#FFFFFF", "#000000"))
  # the ends alone
  low <- fill_of(item_map(ip, template = "regions", palette = "brown_teal",
                          colours = c(regions_low = "#FFFFFF")), 4)
  expect_equal(low[c(1, 4)], c("#FFFFFF", div$high[2]))
  # on the regions the whole-item location is black in every palette
  expect_equal(index_colours(item_map(ip, template = "regions",
                                      palette = "warm"), 1), "black")
})

test_that("a map by category has one ordered row per score category", {
  ip <- grm()
  map <- item_map(ip, by = "category", labels = c(i2 = "Second"))
  pts <- points_of(map)
  expect_length(pts, 1L)
  d <- pts[[1]]
  expect_equal(nrow(d), 9L)
  expect_equal(sort(d$pos), 1:9)
  # the lowest location at the top
  expect_equal(order(d$estimate), order(-d$pos))
  y_labels <- axis_labels(map)
  expect_true("Second:2" %in% y_labels)
  expect_false(any(grepl("^i2:", y_labels)))
  expect_error(item_map(ip, by = "category", template = "wright"),
               "horizontal map")
  expect_error(item_map(ip, by = "step"), "`by` must be one of")
})

test_that("the locations of an itemloc object are mapped as they are", {
  ip <- grm()
  whole <- points_of(item_map(item_locations(ip, se = "none")))
  expect_length(whole, 1L)
  expect_equal(nlevels(whole[[1]]$index), 5L)
  expect_error(item_map(item_locations(ip, se = "none"), by = "category"),
               "whole-item locations")
  med <- category_locations(ip, type = "median", se = "none")
  expect_equal(points_of(item_map(med))[[1]]$estimate,
               as.data.frame(med)$estimate)
  expect_error(item_map(category_locations(ip, se = "none")), "single `type`")
  expect_error(item_map(rp_locations(ip, p = c(0.5, 0.8), se = "none")),
               "single probability")
  expect_equal(nrow(points_of(item_map(rp_locations(ip, se = "none"),
                                       by = "category"))[[1]]), 9L)
  vertical <- points_of(item_map(med, orientation = "vertical"))[[1]]
  expect_equal(vertical$y, vertical$estimate)
  # the latent distribution is not known from the locations alone
  expect_error(item_map(med, persons = "normal"), "is not known")
  expect_length(data_of(item_map(med, persons = c(mean = 0, sd = 1)),
                        "GeomPolygon"), 1L)
})

test_that("models without score categories show the whole-item location", {
  lin <- itempars("linear", data.frame(item = c("x1", "x2"),
                                       lambda = c(0.8, 0.6), nu = c(3.2, 2.5),
                                       min = 1, max = 5))
  pts <- points_of(item_map(lin))
  expect_length(pts, 1L)
  expect_equal(levels(pts[[1]]$index), "ferrando")
  expect_length(points_of(item_map(lin, template = "regions")), 1L)
  expect_error(item_map(lin, by = "category"), "needs a model with score")
  expect_error(item_map(lin, show = "categories"), "no score categories")
})

test_that("the map of locations in the metric of the model has no normal curve", {
  ip <- grm(lv_mean = 0.4, lv_var = 1.6)
  loc <- item_locations(ip, theta_metric = "model", se = "none")
  expect_true(inherits(item_map(loc), "ggplot"))
  expect_error(item_map(loc, persons = "normal"), "metric of the model")
})

test_that("arguments are checked", {
  ip <- grm()
  expect_error(item_map(ip, template = "bars"), "`template` must be one of")
  expect_error(item_map(ip, order = NA), "`order` must be TRUE or FALSE")
  expect_error(item_map(ip, labels = c("a", "b")), "named with item names")
  expect_error(item_map(ip, labels = c(zz = "a")), "named with item names")
  expect_error(item_map(1:3), "`itempars` or an `itemloc` object")
})

test_that("plot() and autoplot() draw the item map", {
  ip <- grm()
  expect_true(inherits(ggplot2::autoplot(ip), "ggplot"))
  expect_true(inherits(ggplot2::autoplot(item_locations(ip, se = "none")),
                       "ggplot"))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  set.seed(4)
  scores <- stats::rnorm(100)
  for (template in c("points", "intervals", "regions", "wright",
                     "wright_line")) {
    out <- withVisible(suppressMessages(
      plot(ip, persons = scores, template = template)
    ))
    expect_false(out$visible)
    expect_true(inherits(out$value, "ggplot"), info = template)
  }
  expect_true(inherits(plot(rp_locations(ip, se = "none")), "ggplot"))
})

test_that("compare_locators() tabulates the locations and their agreement", {
  ip <- science_cfa()
  fx <- reference()
  cmp <- compare_locators(ip)
  expect_s3_class(cmp, c("itemloc_comparison", "data.frame"))
  expect_named(cmp, c("item", "raykov_pusic", "li_mean", "li_median",
                      "li_trimmed", "li_irf", "range"))
  m <- match(fx$item, cmp$item)
  expect_lt(max(abs(cmp$raykov_pusic[m] - fx$theta_l)), 1e-5)
  expect_lt(max(abs(cmp$li_irf[m] - fx$LIIRF)), 1e-5)
  expect_equal(cmp$range, cmp$raykov_pusic - cmp$li_median, tolerance = 1e-10)
  tau <- attr(cmp, "concordance")
  expect_equal(dim(tau), c(5L, 5L))
  expect_equal(unname(tau["raykov_pusic", "li_mean"]),
               stats::cor(cmp$raykov_pusic, cmp$li_mean, method = "kendall"))
  # in these data the four indices of Ali et al. order the items alike
  expect_equal(unname(tau["li_mean", "li_irf"]), 1)
  expect_output(print(cmp), "Kendall's tau-b")

  lin <- itempars("linear", data.frame(item = c("x1", "x2"),
                                       lambda = c(0.8, 0.6), nu = c(3.2, 2.5),
                                       min = 1, max = 5))
  single <- compare_locators(lin)
  expect_named(single, c("item", "ferrando", "range"))
  expect_null(attr(single, "concordance"))
  expect_equal(single$range, c(0, 0))
  expect_error(compare_locators(1:3))
})

test_that("summary() describes the parameters and the locations", {
  ip <- grm()
  s <- summary(ip)
  expect_s3_class(s, "summary.itempars")
  expect_equal(s$items, 3L)
  expect_equal(unname(c(s$categories)), 3L)
  expect_false(s$vcov)
  expect_output(print(s), "3 items with 4")
  expect_output(print(s), "standard errors are not available")
  v <- diag(0.01, 2)
  dimnames(v) <- rep(list(c("i1.a", "i1.b1")), 2)
  with_v <- suppressMessages(itempars("grm", data.frame(
    item = "i1", a = 1.2, b1 = -1, b2 = 0.5
  ), vcov = v))
  expect_equal(summary(with_v)$estimated, 2L)
  expect_output(print(summary(with_v)), "2 parameters with a variance")

  loc <- item_locations(ip, se = "none")
  sl <- summary(loc)
  expect_s3_class(sl, "summary.itemloc")
  expect_equal(rownames(sl$statistics), colnames(coef(loc)))
  expect_equal(sl$statistics["li_mean", "mean"], mean(coef(loc)[, "li_mean"]))
  expect_equal(sl$ordering$raykov_pusic, c("i1", "i2", "i3"))
  expect_output(print(sl), "i1 < i2 < i3")
  rp <- summary(rp_locations(ip, se = "none"))
  expect_null(rp$ordering)
  expect_equal(rp$statistics$n, 9)
  expect_output(print(rp), "response-probability locations")
})
