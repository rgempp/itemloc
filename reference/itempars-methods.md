# Methods for `itempars` objects

[`coef()`](https://rdrr.io/r/stats/coef.html) and
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) return
the item parameters for the standardized latent variable: the
discrimination `a`, the category parameters `b1`, `b2`, ... and, when
some item has one, the lower asymptote `c`. The category parameters are
thresholds in cumulative models and step parameters in adjacent-category
and continuation-ratio models; see
[`itempars()`](https://gempp.cl/itemloc/reference/itempars.md).

## Usage

``` r
# S3 method for class 'itempars'
summary(object, ...)

# S3 method for class 'summary.itempars'
print(x, digits = 3, ...)

# S3 method for class 'itempars'
coef(object, ...)

# S3 method for class 'itempars'
as.data.frame(x, row.names = NULL, optional = FALSE, ...)

# S3 method for class 'itempars'
print(x, digits = 3, ...)
```

## Arguments

- ...:

  Ignored.

- x, object:

  An `itempars` object.

- digits:

  Number of decimals to print.

- row.names, optional:

  Ignored.

## Value

[`coef()`](https://rdrr.io/r/stats/coef.html) returns a numeric matrix
with one row per item;
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) returns
the same values with the item identification in columns;
[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly.
[`summary()`](https://rdrr.io/r/base/summary.html) returns a list of
class `summary.itempars` with the model, the number of items and of
score categories, the mean and the variance of each latent variable, and
the number of parameters with a variance in the covariance matrix.

## Details

For the linear factor model the columns are `a`, the slope of the
expected item score on the latent variable when the score is rescaled to
run from 0 to 1, and `b`, the difficulty index of Ferrando (2009). For
the continuous response model they are `a`, `b` and `alpha`. A generic
model has only its Thurstonian thresholds `b1`, `b2`, ...

## Examples

``` r
pars <- data.frame(
  item = c("i1", "i2"),
  a = c(1.2, 0.8),
  b1 = c(-1.5, -0.5), b2 = c(0, 0.4), b3 = c(1.1, 2.3)
)
ip <- itempars("grm", pars)
ip
#> <itempars> 2 items
#>   model:  grm (cumulative family; source: user)
#>   link:   logit
#>   metric: standardized latent variable
#> 
#>      a   b1  b2  b3
#> i1 1.2 -1.5 0.0 1.1
#> i2 0.8 -0.5 0.4 2.3
summary(ip)
#> <itempars> 2 items
#>   model:  grm (cumulative family; source: user)
#>   link:   logit
#>   score categories: 2 items with 4
#>   latent variable in the model:
#>     mean 0, variance 1
#>   locations are reported for the standardized latent variable
#>   covariance matrix: none, so standard errors are not available
coef(ip)
#>      a   b1  b2  b3
#> i1 1.2 -1.5 0.0 1.1
#> i2 0.8 -0.5 0.4 2.3
as.data.frame(ip)
#>   item factor ncat   a   b1  b2  b3
#> 1   i1   <NA>    4 1.2 -1.5 0.0 1.1
#> 2   i2   <NA>    4 0.8 -0.5 0.4 2.3
```
