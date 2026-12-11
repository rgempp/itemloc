# Transform bounded continuous scores for the continuous response model

Applies the logit transformation under which the continuous response
model (Samejima, 1973) becomes a linear factor model, so that it can be
fitted with any program for factor analysis and read with
[`as_itempars()`](https://gempp.cl/itemloc/reference/as_itempars.md).

## Usage

``` r
crm_transform(x, min, max, adjust = NULL)
```

## Arguments

- x:

  A numeric vector, matrix or data frame with the item scores, one
  column per item.

- min, max:

  Limits of the response format: the lowest and the highest possible
  score, not the lowest and the highest observed score. A single number
  each when all the items share the format, or one value per column of
  `x`.

- adjust:

  What to do with scores equal to `min` or `max`, whose transformation
  is not finite. `NULL` (default) stops with an error when there are
  any. A positive number moves those scores inward by that amount, in
  the units of the score, before transforming them: `min` becomes
  `min + adjust` and `max` becomes `max - adjust`.

## Value

An object like `x` with the transformed scores. Missing values are kept.

## Details

For a score \\X\\ with limits \\m\\ and \\M\\, the transformed score is
\$\$Z = \ln\left(\frac{X - m}{M - X}\right).\$\$ Under the continuous
response model in the parameterization of Wang and Zeng (1998), \\Z\\
given \\\theta\\ is normal with mean \\\alpha (\theta - b)\\ and
variance \\\alpha^2 / a^2\\, which is a linear factor model with loading
\\\alpha\\, intercept \\-\alpha b\\ and residual standard deviation
\\\alpha / a\\. \\Z = 0\\ corresponds to the midpoint of the response
format.

The model is defined for scores strictly between the limits. Moving the
scores at the limits inward is arbitrary, and the amount chosen affects
the estimates, more so the more responses there are at the limits; for
that reason no adjustment is made unless `adjust` is given. The package
'EstCRM' moves them by 0.01, which is `adjust = 0.01` here.

## References

Samejima, F. (1973). Homogeneous case of the continuous response model.
*Psychometrika, 38*(2), 203-219.
[doi:10.1007/BF02291114](https://doi.org/10.1007/BF02291114)

Wang, T., & Zeng, L. (1998). Item parameter estimation for a continuous
response model using an EM algorithm. *Applied Psychological
Measurement, 22*(4), 333-344.
[doi:10.1177/014662169802200402](https://doi.org/10.1177/014662169802200402)

## See also

[`as_itempars()`](https://gempp.cl/itemloc/reference/as_itempars.md)
with `family = "crm"`, and
[`itempars()`](https://gempp.cl/itemloc/reference/itempars.md) with
`model = "crm"`.

## Examples

``` r
# visual analogue items scored from 0 to 100
vas <- data.frame(v1 = c(12, 55, 80.5, 97), v2 = c(30, 41, 66, 100))
try(crm_transform(vas, min = 0, max = 100))    # a response at the limit
#> Error : Column v2 has 1 scores at the limits of the response format, whose transformation is not finite. The continuous response model is defined for scores strictly between the limits; see `adjust` to move them inward.
crm_transform(vas, min = 0, max = 100, adjust = 0.5)
#>           v1         v2
#> 1 -1.9924302 -0.8472979
#> 2  0.2006707 -0.3639654
#> 3  1.4178427  0.6632942
#> 4  3.4760987  5.2933048
```
