# Methods for `itemloc` objects

[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html),
[`coef()`](https://rdrr.io/r/stats/coef.html) and
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) for the
objects that hold locations.
[`coef()`](https://rdrr.io/r/stats/coef.html) gives the estimates as a
matrix, and
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives
them with their standard errors and confidence intervals.

## Usage

``` r
# S3 method for class 'itemloc'
summary(object, ...)

# S3 method for class 'summary.itemloc'
print(x, digits = 3, ...)

# S3 method for class 'itemloc'
coef(object, ...)

# S3 method for class 'itemloc'
as.data.frame(
  x,
  row.names = NULL,
  optional = FALSE,
  format = c("long", "wide"),
  ...
)

# S3 method for class 'itemloc'
print(x, digits = 3, ...)
```

## Arguments

- ...:

  Ignored.

- x, object:

  An `itemloc` object, from
  [`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md),
  [`rp_locations()`](https://gempp.cl/itemloc/reference/rp_locations.md)
  or
  [`category_locations()`](https://gempp.cl/itemloc/reference/category_locations.md).

- digits:

  Number of decimals to print.

- row.names, optional:

  Ignored.

- format:

  `"long"` (default), one row per location, or `"wide"`, one row per
  item (whole-item locations) or per item and category
  (response-probability and category locations) and one column of
  estimates per index, probability or type.

## Value

[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) returns a
data frame. In the long format the columns are `item`, `index`,
`estimate`, `se`, `lower` and `upper` for whole-item locations; `item`,
`category`, `p`, `event`, `side`, `estimate`, `se`, `lower` and `upper`
for response-probability locations; and `item`, `category`, `type`,
`estimate`, `se`, `lower` and `upper` for category locations.
[`coef()`](https://rdrr.io/r/stats/coef.html) returns the estimates as a
numeric matrix: items by indices, item categories by probabilities, or
item categories by types. [`print()`](https://rdrr.io/r/base/print.html)
returns `x` invisibly.
[`summary()`](https://rdrr.io/r/base/summary.html) returns a list of
class `summary.itemloc` with, for each column of
[`coef()`](https://rdrr.io/r/stats/coef.html), the number of locations,
how many do not exist, and their lowest, mean and highest value; for
whole-item locations it also holds the items in the order given by each
index, from the lowest location.

## Examples

``` r
pars <- data.frame(
  item = c("i1", "i2"),
  a = c(1.2, 0.8),
  b1 = c(-1.5, -0.5), b2 = c(0, 0.4), b3 = c(1.1, 2.3)
)
loc <- item_locations(itempars("grm", pars), se = "none")
loc
#> <itemloc> whole-item locations of 2 items
#>   model:  grm (logit link)
#>   metric: standardized latent variable
#> 
#>    raykov_pusic li_mean li_median li_trimmed li_irf
#> i1         -0.2  -0.133       0.0        0.0 -0.107
#> i2          0.9   0.733       0.4        0.4  0.699
summary(loc)
#> <itemloc> whole-item locations of 2 items
#>   model:  grm
#>   metric: standardized latent variable
#>   standard errors: none
#> 
#>              n missing lowest  mean highest
#> raykov_pusic 2       0 -0.200 0.350   0.900
#> li_mean      2       0 -0.133 0.300   0.733
#> li_median    2       0  0.000 0.200   0.400
#> li_trimmed   2       0  0.000 0.200   0.400
#> li_irf       2       0 -0.107 0.296   0.699
#> 
#> Items from the lowest to the highest location:
#>   raykov_pusic  i1 < i2
#>   li_mean       i1 < i2
#>   li_median     i1 < i2
#>   li_trimmed    i1 < i2
#>   li_irf        i1 < i2
coef(loc)
#>    raykov_pusic    li_mean li_median li_trimmed     li_irf
#> i1         -0.2 -0.1333333       0.0        0.0 -0.1069704
#> i2          0.9  0.7333333       0.4        0.4  0.6992185
as.data.frame(loc, format = "wide")
#>   item raykov_pusic    li_mean li_median li_trimmed     li_irf
#> 1   i1         -0.2 -0.1333333       0.0        0.0 -0.1069704
#> 2   i2          0.9  0.7333333       0.4        0.4  0.6992185
```
