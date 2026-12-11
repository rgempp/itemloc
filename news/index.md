# Changelog

## itemloc 0.1.0

First release.

- Every location has a standard error and a confidence interval by the
  delta method: whole-item locations, category locations and
  response-probability locations such as RP50 and RP67. They use the
  covariance matrix of the fitted model or the one given in the argument
  `vcov` of
  [`itempars()`](https://gempp.cl/itemloc/reference/itempars.md). The
  gradient of the locations found numerically follows from the implicit
  function theorem. Estimates and standard errors do not depend on the
  identification of the latent variable.
- An item without any parameter in the covariance matrix given to
  [`itempars()`](https://gempp.cl/itemloc/reference/itempars.md) has no
  standard errors (`NA`) for its locations.
- The package has a website, <https://gempp.cl/itemloc/>, a logo and a
  `CITATION` file.
- [`item_map()`](https://gempp.cl/itemloc/reference/item_map.md) has a
  `palette` argument with nine colour palettes: `"okabe_ito"` (the
  default, legible under colour-vision deficiency), `"classic"`,
  `"grey"`, `"warm"`, `"teal"`, `"purple"`, `"tol"`, `"viridis"` and the
  diverging `"brown_teal"`. `colours` changes single colours of the
  palette and accepts `regions`, the colours of the regions of the
  `"regions"` template, one per response option or the ends of a ramp.
- Two example data sets: `science`, four polytomous items on attitudes
  to science and technology, and `lsat7`, five dichotomous items of the
  Law School Admission Test. The examples of the help pages use them.
- A vignette,
  [`vignette("itemloc")`](https://gempp.cl/itemloc/articles/itemloc.md),
  goes from a fitted model to the item map with polytomous and with
  dichotomous items.
- [`as_itempars()`](https://gempp.cl/itemloc/reference/as_itempars.md)
  reads single-group `lavaan` fits with ordinal indicators, under the
  delta or theta parameterization, and with continuous indicators, as
  the linear factor model or, with `family = "crm"`, as the continuous
  response model; in every case under any identification of the latent
  variable.
- [`item_map()`](https://gempp.cl/itemloc/reference/item_map.md) draws
  the items along the latent continuum, one row per item or per score
  category, ordered by location and with the distribution of the persons
  above them if wanted; it returns a `ggplot` object.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  `autoplot()` call it.
- [`compare_locators()`](https://gempp.cl/itemloc/reference/compare_locators.md)
  tabulates all the whole-item locations of a model and the agreement
  between the orderings of the items that they produce.
- [`summary()`](https://rdrr.io/r/base/summary.html) methods for
  `itempars` and `itemloc` objects.
- [`as_itempars()`](https://gempp.cl/itemloc/reference/as_itempars.md)
  reads unidimensional `mirt` models (dichotomous, graded, graded rating
  scale, generalized partial credit, rating scale, Rasch and sequential
  item types), with the covariance matrix of
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) carried to the
  parameters it keeps, and the items of a test can be chosen with
  `items`.
- [`as_itempars()`](https://gempp.cl/itemloc/reference/as_itempars.md)
  reads Mplus output loaded with
  [`MplusAutomation::readModels()`](https://michaelhallquist.github.io/MplusAutomation/reference/readModels.html):
  ordinal factor models under the delta or theta parameterization,
  linear factor models, and graded response models estimated by maximum
  likelihood with the logit or the probit link. Standard errors use the
  covariance matrix of the TECH3 output.
- [`as_itempars()`](https://gempp.cl/itemloc/reference/as_itempars.md)
  passes a data frame or matrix of parameters to
  [`itempars()`](https://gempp.cl/itemloc/reference/itempars.md).
- [`itempars()`](https://gempp.cl/itemloc/reference/itempars.md) builds
  an item parameter object from parameters supplied by the user:
  dichotomous (1PL, 2PL, 3PL), cumulative (graded response, graded
  rating scale), adjacent-category (partial credit, generalized partial
  credit, rating scale) and continuation-ratio (sequential) models, in
  their usual form, as item location plus thresholds, or in
  slope-intercept form; ordinal factor models given by loadings and
  thresholds; the linear factor model; the continuous response model;
  and, with `model = "custom"`, any monotone model for ordered
  categories given by a function that returns its category
  probabilities.
- [`crm_transform()`](https://gempp.cl/itemloc/reference/crm_transform.md)
  transforms bounded continuous scores to the scale on which the
  continuous response model is a linear factor model. Scores at the
  limits of the response format are not adjusted unless the user asks
  for it.
- [`rp_locations()`](https://gempp.cl/itemloc/reference/rp_locations.md)
  computes response-probability locations for any probability (2/3 by
  default), for reaching a category or for a single category, with or
  without the guessing parameter.
- [`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md)
  computes the whole-item location of Raykov and Pusic (2023, 2025) for
  cumulative and adjacent-category models and the four location indices
  of Ali, Chang and Anderson (2015) for models with ordered categories,
  the difficulty index of Ferrando (2009) for the linear factor model,
  and the difficulty of the continuous response model.
- [`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md)
  can also report the locations in the metric in which the latent
  variable was identified (`theta_metric = "model"`).
- [`category_locations()`](https://gempp.cl/itemloc/reference/category_locations.md)
  gives, for each score category, the parameter of the model, the
  intersection of adjacent category curves, the point where reaching the
  category has probability one half, and the point where the expected
  score is halfway between two scores.
