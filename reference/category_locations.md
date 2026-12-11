# Category locations

Locates each score category of an item in four ways: by the parameter of
the model and by the three kinds of threshold that the package
'psychotools' calls `"mode"`, `"median"` and `"mean"`. Here they are
computed for every model with ordered categories, each with its standard
error and confidence interval.

## Usage

``` r
category_locations(x, type = "all", se = "delta", level = 0.95)
```

## Arguments

- x:

  An `itempars` object, from
  [`as_itempars()`](https://gempp.cl/itemloc/reference/as_itempars.md)
  or [`itempars()`](https://gempp.cl/itemloc/reference/itempars.md), for
  a model with ordered categories.

- type:

  Locations to compute: `"all"` (default) or any of `"parameter"`,
  `"mode"`, `"median"` and `"mean"`. See Details.

- se:

  Standard errors: `"delta"` (default), by the delta method, or
  `"none"`; see
  [`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md).

- level:

  Confidence level of the intervals.

## Value

An object of class `itemloc`.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives one
row per item, category and type, with the columns `item`, `category`,
`type`, `estimate`, `se`, `lower` and `upper`;
[`coef()`](https://rdrr.io/r/stats/coef.html) gives a matrix with one
row per item category and one column per type.

## Details

For an item with scores \\0, \dots, m\\ there is one location of each
type for every category \\k = 1, \dots, m\\.

- `"parameter"`: the category parameter of the model for the
  standardized latent variable, that is, the threshold \\b_k\\ of a
  cumulative model or the step parameter of an adjacent-category or
  continuation-ratio model (see
  [`itempars()`](https://gempp.cl/itemloc/reference/itempars.md)). A
  generic model (`model = "custom"`) has none.

- `"mode"`: the point where the curves of two adjacent categories
  intersect, \\P(X = k \mid \theta) = P(X = k - 1 \mid \theta)\\. In
  adjacent-category models it is the step parameter. In the other models
  it is found numerically and may not exist, because a category can be
  less probable than its neighbor at every level of the latent variable,
  or at every level where either of them has a non-negligible
  probability; the location is then `NA`. Like step parameters, these
  locations need not be ordered.

- `"median"`: the point where reaching category \\k\\ or a higher one
  has probability one half, \\P(X \ge k \mid \theta) = 1/2\\, often
  called the Thurstone or Thurstonian threshold (Linacre, 2003). In
  cumulative models it is the threshold \\b_k\\; in adjacent-category
  and continuation-ratio models it is found numerically and differs from
  the step parameter (García-Pérez, 2017). It is the same location as
  `rp_locations(x, p = 1/2)`, and the one that
  [`item_map()`](https://gempp.cl/itemloc/reference/item_map.md) draws
  by default.

- `"mean"`: the point where the expected item score is halfway between
  two adjacent scores, \\E(X \mid \theta) = k - 1/2\\.

All the locations refer to the standardized latent variable, with mean 0
and variance 1, whatever the way in which the fitted model was
identified; see the section on the metric of
[`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md).

The `"median"` and `"mean"` locations are always ordered. For a
dichotomous item the four locations coincide with its difficulty; with a
lower asymptote (3PL) they refer to the response function without
guessing.

## References

García-Pérez, M. A. (2017). An analysis of (dis)ordered categories,
thresholds, and crossings in difference and divide-by-total IRT models
for ordered responses. *The Spanish Journal of Psychology, 20*, Article
E10. [doi:10.1017/sjp.2017.11](https://doi.org/10.1017/sjp.2017.11)

Linacre, J. M. (2003). Estimating 50% cumulative probability
(Rasch-Thurstone) thresholds. *Rasch Measurement Transactions, 16*(4),
901. <https://www.rasch.org/rmt/rmt164e.htm>

## See also

[`rp_locations()`](https://gempp.cl/itemloc/reference/rp_locations.md)
for response-probability locations at any probability,
[`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md)
for whole-item locations and for the standard errors.

## Examples

``` r
steps <- data.frame(item = c("u", "v"), b1 = c(-0.9, 0.6), b2 = c(0.4, 0.1))
category_locations(itempars("pcm", steps))
#> Standard errors are not available: the item parameters have no covariance matrix (see `vcov` in `itempars()`).
#> <itemloc> category locations of 2 items
#>   rows are item:category
#>   model:  pcm (logit link)
#>   metric: standardized latent variable
#> 
#>     parameter mode median   mean
#> u:1      -0.9 -0.9 -1.101 -1.327
#> u:2       0.4  0.4  0.601  0.827
#> v:1       0.6  0.6 -0.030 -0.422
#> v:2       0.1  0.1  0.730  1.122

pars <- data.frame(item = "i1", a = 1.2, b1 = -1.5, b2 = 0, b3 = 1.1)
as.data.frame(category_locations(itempars("grm", pars), type = "mean"))
#> Standard errors are not available: the item parameters have no covariance matrix (see `vcov` in `itempars()`).
#>   item category type   estimate se lower upper
#> 1   i1        1 mean -1.9039566 NA    NA    NA
#> 2   i1        2 mean -0.1069704 NA    NA    NA
#> 3   i1        3 mean  1.6135031 NA    NA    NA

# Thurstonian thresholds of a fitted model, with standard errors and
# confidence intervals
fit <- lavaan::cfa("attitude =~ Comfort + Work + Future + Benefit",
                   data = science, ordered = TRUE, std.lv = TRUE)
as.data.frame(category_locations(as_itempars(fit), type = "median"))
#>       item category   type   estimate        se      lower      upper
#> 1  Comfort        1 median -4.3344783 0.6601295 -5.6283083 -3.0406483
#> 2  Comfort        2 median -2.5503430 0.3701860 -3.2758943 -1.8247917
#> 3  Comfort        3 median  1.4527794 0.2273023  1.0072752  1.8982837
#> 4     Work        1 median -2.6192249 0.3213630 -3.2490847 -1.9893651
#> 5     Work        2 median -0.8145732 0.1490111 -1.1066296 -0.5225169
#> 6     Work        3 median  2.0515888 0.2552333  1.5513408  2.5518368
#> 7   Future        1 median -2.3193025 0.2249077 -2.7601135 -1.8784915
#> 8   Future        2 median -0.9961204 0.1178387 -1.2270801 -0.7651607
#> 9   Future        3 median  0.8885281 0.1125156  0.6680015  1.1090547
#> 10 Benefit        1 median -3.0356677 0.4011970 -3.8219995 -2.2493359
#> 11 Benefit        2 median -0.9413424 0.1614438 -1.2577664 -0.6249184
#> 12 Benefit        3 median  1.5926098 0.2301212  1.1415806  2.0436391
```
