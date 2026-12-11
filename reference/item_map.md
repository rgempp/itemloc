# Item map

`item_map()` draws the items along the latent continuum, with the
locations of their score categories, their whole-item locations and, if
wanted, the distribution of the persons. Five templates cover the usual
kinds of item map, and their elements can be combined and changed. The
result is a `ggplot` object, so that scales, labels and theme can still
be changed with the tools of 'ggplot2'.

## Usage

``` r
item_map(x, persons = NULL, by = "item", order = TRUE, ...)

# S3 method for class 'itempars'
item_map(
  x,
  persons = NULL,
  by = "item",
  order = TRUE,
  template = "points",
  orientation = NULL,
  show = NULL,
  index = NULL,
  p = 1/2,
  labels = NULL,
  category_labels = NULL,
  palette = "okabe_ito",
  colours = NULL,
  single_line = NULL,
  persons_metric = "model",
  bins = NULL,
  level = 0.95,
  ...
)

# S3 method for class 'itemloc'
item_map(
  x,
  persons = NULL,
  by = "item",
  order = TRUE,
  orientation = "horizontal",
  labels = NULL,
  category_labels = NULL,
  palette = "okabe_ito",
  colours = NULL,
  bins = NULL,
  ...
)
```

## Arguments

- x:

  An `itempars` object, from
  [`as_itempars()`](https://gempp.cl/itemloc/reference/as_itempars.md)
  or [`itempars()`](https://gempp.cl/itemloc/reference/itempars.md), or
  an `itemloc` object, from
  [`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md),
  [`rp_locations()`](https://gempp.cl/itemloc/reference/rp_locations.md)
  or
  [`category_locations()`](https://gempp.cl/itemloc/reference/category_locations.md).

- persons:

  The distribution of the persons. A numeric vector of person estimates
  (ability estimates or factor scores of any kind: EAP, MAP, maximum
  likelihood, ...) is drawn as a histogram; see `persons_metric`. `NULL`
  (default) draws the distribution implied by the model, the standard
  normal for the standardized latent variable, only when the
  distribution of the latent variable is known: for a fitted model, or
  when `lv_mean` or `lv_var` were given to
  [`itempars()`](https://gempp.cl/itemloc/reference/itempars.md);
  otherwise it draws none. `"normal"` asks for the distribution implied
  by the model, and is an error when it is not known;
  `c(mean = , sd = )` draws a normal distribution with that mean and
  standard deviation; `"none"` draws no persons.

- by:

  `"item"` (default) draws one row per item; `"category"` draws one row
  per score category, as in an ordered list of the steps of the items.

- order:

  If `TRUE` (default) the items are ordered by location, from the lowest
  (at the top of a horizontal map and at the left of a vertical one): by
  the first whole-item location drawn or, without one, by the mean of
  their category locations. If `FALSE` they keep the order of the
  object.

- ...:

  Arguments of the methods.

- template:

  The kind of map; see Details. One of `"points"` (default),
  `"intervals"`, `"regions"`, `"wright"` and `"wright_line"`.

- orientation:

  `"horizontal"` (the latent variable on the horizontal axis and the
  persons above the items) or `"vertical"` (the latent variable on the
  vertical axis and the persons at the left, as in the classical Wright
  map). `NULL` (default) takes the one of the template.

- show:

  What is drawn for each item: `"both"` the locations of its score
  categories and its whole-item locations, `"categories"` only the
  former, or `"items"` only the latter. `NULL` (default) takes the one
  of the template.

- index:

  The whole-item locations to draw; see
  [`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md).
  By default one: the location of Raykov and Pusic (2023) when the model
  has it, and otherwise the first that
  [`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md)
  offers for the model.

- p:

  The probability of the response-probability locations of the score
  categories, \\P(X \ge k \mid \theta) = p\\; a single number. The
  default, 1/2, draws the Thurstonian thresholds: the thresholds of a
  cumulative model and, in adjacent-category and continuation-ratio
  models, the points found numerically, which are not the step
  parameters. See
  [`rp_locations()`](https://gempp.cl/itemloc/reference/rp_locations.md)
  and
  [`category_locations()`](https://gempp.cl/itemloc/reference/category_locations.md).

- labels:

  Labels of the items: a character vector with the item names as names.
  Items without a label keep their name, which is the default.

- category_labels:

  Labels of the response options, from the lowest: a character vector
  with one label per score category. `NULL` (default) draws no labels.
  With labels, the location of category `k` is marked with the label of
  the response option that is reached there, and the regions of the
  `"regions"` template take them in the legend.

- palette:

  The colour palette of the map: one of `"okabe_ito"` (default),
  `"classic"`, `"grey"`, `"warm"`, `"teal"`, `"purple"`, `"tol"`,
  `"viridis"` and `"brown_teal"`; see the section on colours.

- colours:

  Colours to change in the palette: a named character vector or a named
  list. The names can be those of the whole-item locations
  (`"raykov_pusic"`, `"li_mean"`, ...), `"categories"` (the symbols of
  the category locations), `"persons"` (the distribution of the persons)
  and `"regions"` (the colours of the regions of the `"regions"`
  template, from the lowest response option: one colour per response
  option, or two or more colours between which the others are
  interpolated). `"regions_low"` and `"regions_high"` change only the
  ends of the ramp of the regions.

- single_line:

  For a vertical map that shows only whole-item locations: if `TRUE`,
  the items are drawn on a single line with their labels beside them.
  `NULL` (default) takes the one of the template.

- persons_metric:

  The metric of the person estimates. `"model"` (default): that of the
  latent variable as identified in the model, which is the one of the
  scores that the program that estimated the model computes; they are
  standardized with the mean and the variance of the latent variable
  kept in the object. `"standardized"`: the estimates are already in the
  metric of the map and are drawn as they are.

- bins:

  Number of bins of the histogram of the persons. `NULL` (default) uses
  the rule of Freedman and Diaconis.

- level:

  Confidence level of the intervals of the `"intervals"` template.

## Value

A `ggplot` object.

## Details

**Templates.** A template sets how the items are drawn and the defaults
of `orientation`, `show` and `single_line`, which can then be changed
one by one:

- `"points"`: horizontal; the category locations as open circles and the
  whole-item locations as filled symbols on the row of each item.

- `"intervals"`: horizontal; each item is a line from its lowest to its
  highest category location, with a mark at each of them, and the
  whole-item locations are drawn with their confidence intervals, which
  need the covariance matrix of the parameters.

- `"regions"`: horizontal; each item is a bar divided at its category
  locations, so that each segment is the region of the latent variable
  in which a score category is reached but not the next one. With
  `p = 1/2` it is the region in which that category is the median
  response, in every model, because the bar is divided at the
  Thurstonian thresholds.

- `"wright"`: vertical, with the persons at the left and one column per
  item; otherwise as `"points"`.

- `"wright_line"`: vertical, with the whole-item locations of all the
  items on a single line and their labels beside it.

Models without score categories (the linear factor model and the
continuous response model) show the whole-item location only.

**Persons.** The map of an `itempars` object is in the metric of the
standardized latent variable. Person estimates computed by the program
that estimated the model (for example
[`mirt::fscores()`](https://philchalmers.github.io/mirt/reference/fscores.html),
[`lavaan::lavPredict()`](https://rdrr.io/pkg/lavaan/man/lavPredict.html)
or the factor scores saved by 'Mplus') are in the metric of the latent
variable of that model, with mean \\\kappa\\ and variance \\\psi\\; with
`persons_metric = "model"` each estimate \\s\\ is drawn at \\(s -
\kappa) / \sqrt{\psi}\\, which changes nothing when the model was
identified with \\\kappa = 0\\ and \\\psi = 1\\. Estimates that are not
finite, such as the maximum likelihood estimates of the lowest and the
highest response patterns, are left out with a message. Observed sum
scores are not in the metric of the latent variable and are not drawn.

**`itemloc` objects.** The map shows the locations that the object
holds, as points; `template`, `show`, `index` and `p` do not apply. An
object with response-probability locations must hold a single
probability, and one with category locations a single type.

Locations that do not exist (see
[`rp_locations()`](https://gempp.cl/itemloc/reference/rp_locations.md)
and
[`category_locations()`](https://gempp.cl/itemloc/reference/category_locations.md))
are left out, with a message.

## Colours

A palette sets the colours of the whole-item locations, of the category
locations, of the distribution of the persons and of the regions of the
`"regions"` template. The whole-item locations are also told apart by
the shape of their symbols, so that every palette can be read without
colour.

- `"okabe_ito"` (default): the Okabe-Ito colours, which remain distinct
  under the common forms of colour-vision deficiency, with blue regions.

- `"classic"`: dark red and blue symbols, with blue regions.

- `"grey"`: black and grey, for print without colour.

- `"warm"`: navy and orange symbols, with orange regions and persons.

- `"teal"` and `"purple"`: regions and persons in a single hue.

- `"tol"`: the bright qualitative scheme of Paul Tol, also designed for
  colour-vision deficiency, with blue regions.

- `"viridis"`: regions from dark purple to yellow, with a strong
  contrast between adjacent response options.

- `"brown_teal"`: a diverging palette for the regions, brown for the
  lower half of the response options and teal for the upper half.

The other palettes are sequential: the regions go from light to dark
with the response options. A diverging palette suits a bipolar response
format, such as one that runs from disagreement to agreement. With an
even number of response options the two hues split them in halves; with
an odd number the middle option takes a neutral colour. It does not suit
items whose categories are levels of performance, such as the scores of
a partial-credit item, where there is no midpoint between two poles.

`colours` changes single colours of the palette, for example
`colours = c(raykov_pusic = "black")`, and gives the regions any set of
colours, for example
`colours = list(regions = c("#FEE6CE", "#FDAE6B", "#E6550D"))`.

## See also

[`compare_locators()`](https://gempp.cl/itemloc/reference/compare_locators.md)
for the table of the whole-item locations and the agreement between the
orderings that they produce.

## Examples

``` r
pars <- data.frame(
  item = c("i1", "i2", "i3"),
  a = c(1.2, 0.8, 1.5),
  b1 = c(-1.0, -0.5, 0.2), b2 = c(0.0, 0.4, 0.9), b3 = c(1.1, 1.6, 1.4)
)
ip <- itempars("grm", pars)
item_map(ip)


# person estimates as a histogram, and labels for the items
set.seed(1)
scores <- rnorm(300, mean = 0.3)
item_map(ip, persons = scores, labels = c(i1 = "First item"))


# regions of the response options
item_map(ip, template = "regions",
         category_labels = c("Never", "Seldom", "Often", "Always"))


# classical Wright map, and its version with one line for all the items
item_map(ip, persons = scores, template = "wright")

item_map(ip, persons = scores, template = "wright_line", index = "li_mean")


# a fitted model, with the factor scores of the respondents
fit <- lavaan::cfa("attitude =~ Comfort + Work + Future + Benefit",
                   data = science, ordered = TRUE, std.lv = TRUE)
item_map(as_itempars(fit), persons = as.numeric(lavaan::lavPredict(fit)),
         category_labels = c("Strongly disagree", "Disagree", "Agree",
                             "Strongly agree"))


# the whole-item locations with their confidence intervals
item_map(as_itempars(fit), template = "intervals")
```
