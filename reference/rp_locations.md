# Response-probability locations

Locates each score category at the point of the latent continuum where a
response has a given probability, as in item mapping and in the Bookmark
standard-setting procedure. Each location, such as an RP50 or an RP67,
is reported with its standard error and confidence interval.

## Usage

``` r
rp_locations(
  x,
  p = 2/3,
  event = "cumulative",
  guessing = "adjusted",
  se = "delta",
  level = 0.95
)
```

## Arguments

- x:

  An `itempars` object, from
  [`as_itempars()`](https://gempp.cl/itemloc/reference/as_itempars.md)
  or [`itempars()`](https://gempp.cl/itemloc/reference/itempars.md), for
  a model with ordered categories.

- p:

  Response probabilities, each strictly between 0 and 1. The default is
  2/3 (RP67). A vector gives one set of locations per probability.

- event:

  `"cumulative"` (default) locates reaching category \\k\\ or a higher
  one, \\P(X \ge k \mid \theta) = p\\; in a dichotomous item this is the
  correct response. `"category"` locates each single category, \\P(X = k
  \mid \theta) = p\\; see Details.

- guessing:

  Only for items with a lower asymptote \\c\\ (3PL). `"adjusted"`
  (default) applies `p` to the response function without guessing, \\F(a
  (\theta - b)) = p\\, so that the observed probability at the location
  is \\c + (1 - c) p\\. `"raw"` applies `p` to the observed probability,
  \\c + (1 - c) F(a (\theta - b)) = p\\, which has no solution when \\p
  \le c\\.

- se:

  Standard errors: `"delta"` (default), by the delta method, or
  `"none"`; see
  [`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md).
  With `event = "category"`, the peak of a category curve that does not
  reach `p` has no standard error.

- level:

  Confidence level of the intervals.

## Value

An object of class `itemloc`.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives one
row per item, category, probability and side, with the columns `item`,
`category`, `p`, `event`, `side`, `estimate`, `se`, `lower` and `upper`.
Locations without solution are `NA`.

## Details

**Cumulative event.** In cumulative models the location has the closed
form \\b_k + F^{-1}(p) / a\\; with the logistic response function,
\\b_k + \ln\[p / (1 - p)\] / (D a)\\ (Beretvas, 2004). With `p = 1/2`
the locations are the thresholds \\b_k\\. With `p = 2/3` and
`guessing = "adjusted"` the location of a dichotomous item is \\b + \ln
2 / (D a)\\, the point where the information of the correct response is
maximal (Huynh, 1998). In adjacent-category and continuation-ratio
models the location is found numerically; \\P(X \ge k \mid \theta)\\ is
monotone in \\\theta\\, so it is unique. In these models the locations
with `p = 1/2` are the Thurstonian thresholds of the item and not its
step parameters, which are the points where two adjacent categories are
equally probable; see
[`category_locations()`](https://gempp.cl/itemloc/reference/category_locations.md).

**Category event.** The curve of the lowest category decreases and that
of the highest category increases with \\\theta\\ (for a positive
discrimination), so each has a single location. The curve of an
intermediate category has an interior maximum: when the maximum reaches
`p` there are two locations, reported with `side = "rising"` (the curve
goes up through `p` as \\\theta\\ increases) and `side = "falling"`;
when it does not, the point of the maximum is reported with
`side = "peak"`.

**Metric.** The locations refer to the standardized latent variable,
with mean 0 and variance 1, whatever the way in which the fitted model
was identified; see the section on the metric of
[`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md).

**Standard errors.** A response-probability location is a function of
the estimated item parameters, with `p` fixed, and its standard error is
obtained by the delta method from their covariance matrix. The gradient
follows from the implicit function theorem applied to the equation that
defines the location, \\P(X \ge k \mid \theta) = p\\ or \\P(X = k \mid
\theta) = p\\. See the section on standard errors of
[`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md).

## References

Beretvas, S. N. (2004). Comparison of bookmark difficulty locations
under different item response models. *Applied Psychological
Measurement, 28*(1), 25-47.
[doi:10.1177/0146621603259903](https://doi.org/10.1177/0146621603259903)

Huynh, H. (1998). On score locations of binary and partial credit items
and their applications to item mapping and criterion-referenced
interpretation. *Journal of Educational and Behavioral Statistics,
23*(1), 35-56.
[doi:10.3102/10769986023001035](https://doi.org/10.3102/10769986023001035)

## Examples

``` r
pars <- data.frame(
  item = c("i1", "i2"),
  a = c(1.2, 0.8),
  b1 = c(-1.5, -0.5), b2 = c(0, 0.4), b3 = c(1.1, 2.3)
)
ip <- itempars("grm", pars)
rp_locations(ip)
#> Standard errors are not available: the item parameters have no covariance matrix (see `vcov` in `itempars()`).
#> <itemloc> response-probability locations of 2 items
#>   event:  P(X >= k) = p; rows are item:category
#>   model:  grm (logit link)
#>   metric: standardized latent variable
#> 
#>      p0.667
#> i1:1 -0.922
#> i1:2  0.578
#> i1:3  1.678
#> i2:1  0.366
#> i2:2  1.266
#> i2:3  3.166
as.data.frame(rp_locations(ip, p = c(1/2, 2/3, 4/5)))
#> Standard errors are not available: the item parameters have no covariance matrix (see `vcov` in `itempars()`).
#>    item category         p      event side   estimate se lower upper
#> 1    i1        1 0.5000000 cumulative <NA> -1.5000000 NA    NA    NA
#> 2    i1        1 0.6666667 cumulative <NA> -0.9223773 NA    NA    NA
#> 3    i1        1 0.8000000 cumulative <NA> -0.3447547 NA    NA    NA
#> 4    i1        2 0.5000000 cumulative <NA>  0.0000000 NA    NA    NA
#> 5    i1        2 0.6666667 cumulative <NA>  0.5776227 NA    NA    NA
#> 6    i1        2 0.8000000 cumulative <NA>  1.1552453 NA    NA    NA
#> 7    i1        3 0.5000000 cumulative <NA>  1.1000000 NA    NA    NA
#> 8    i1        3 0.6666667 cumulative <NA>  1.6776227 NA    NA    NA
#> 9    i1        3 0.8000000 cumulative <NA>  2.2552453 NA    NA    NA
#> 10   i2        1 0.5000000 cumulative <NA> -0.5000000 NA    NA    NA
#> 11   i2        1 0.6666667 cumulative <NA>  0.3664340 NA    NA    NA
#> 12   i2        1 0.8000000 cumulative <NA>  1.2328680 NA    NA    NA
#> 13   i2        2 0.5000000 cumulative <NA>  0.4000000 NA    NA    NA
#> 14   i2        2 0.6666667 cumulative <NA>  1.2664340 NA    NA    NA
#> 15   i2        2 0.8000000 cumulative <NA>  2.1328680 NA    NA    NA
#> 16   i2        3 0.5000000 cumulative <NA>  2.3000000 NA    NA    NA
#> 17   i2        3 0.6666667 cumulative <NA>  3.1664340 NA    NA    NA
#> 18   i2        3 0.8000000 cumulative <NA>  4.0328680 NA    NA    NA

# a multiple-choice item under the 3PL model
mc <- itempars("3pl", data.frame(item = "mc1", a = 1.1, b = 0.3, c = 0.2))
rp_locations(mc)                     # 0.3 + log(2) / 1.1
#> Standard errors are not available: the item parameters have no covariance matrix (see `vcov` in `itempars()`).
#> <itemloc> response-probability locations of 1 item
#>   event:  P(X >= k) = p; rows are item:category
#>   model:  3pl (logit link)
#>   metric: standardized latent variable
#> 
#>       p0.667
#> mc1:1   0.93
rp_locations(mc, guessing = "raw")
#> Standard errors are not available: the item parameters have no covariance matrix (see `vcov` in `itempars()`).
#> <itemloc> response-probability locations of 1 item
#>   event:  P(X >= k) = p; rows are item:category
#>   model:  3pl (logit link)
#>   metric: standardized latent variable
#> 
#>       p0.667
#> mc1:1  0.606

# RP67 locations of a fitted model, with standard errors and confidence
# intervals
fit <- lavaan::cfa("attitude =~ Comfort + Work + Future + Benefit",
                   data = science, ordered = TRUE, std.lv = TRUE)
as.data.frame(rp_locations(as_itempars(fit), p = 2/3))
#>       item category         p      event side   estimate         se      lower
#> 1  Comfort        1 0.6666667 cumulative <NA> -3.6181373 0.56174448 -4.7191362
#> 2  Comfort        2 0.6666667 cumulative <NA> -1.8340020 0.27122596 -2.3655951
#> 3  Comfort        3 0.6666667 cumulative <NA>  2.1691205 0.32879107  1.5247018
#> 4     Work        1 0.6666667 cumulative <NA> -1.9226157 0.25146676 -2.4154815
#> 5     Work        2 0.6666667 cumulative <NA> -0.1179640 0.12483970 -0.3626454
#> 6     Work        3 0.6666667 cumulative <NA>  2.7481980 0.33013494  2.1011454
#> 7   Future        1 0.6666667 cumulative <NA> -1.9706562 0.18673469 -2.3366495
#> 8   Future        2 0.6666667 cumulative <NA> -0.6474741 0.09240069 -0.8285761
#> 9   Future        3 0.6666667 cumulative <NA>  1.2371744 0.15525149  0.9328871
#> 10 Benefit        1 0.6666667 cumulative <NA> -2.3478538 0.31697976 -2.9691227
#> 11 Benefit        2 0.6666667 cumulative <NA> -0.2535285 0.12529255 -0.4990974
#> 12 Benefit        3 0.6666667 cumulative <NA>  2.2804238 0.31713400  1.6588526
#>           upper
#> 1  -2.517138334
#> 2  -1.302408884
#> 3   2.813539137
#> 4  -1.429749937
#> 5   0.126717262
#> 6   3.395250617
#> 7  -1.604662926
#> 8  -0.466372074
#> 9   1.541461766
#> 10 -1.726584847
#> 11 -0.007959615
#> 12  2.901995001
```
