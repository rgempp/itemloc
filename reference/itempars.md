# Item parameters supplied by the user

Builds an `itempars` object from a table of item parameters, so that
items calibrated with any program can be located with
[`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md),
[`rp_locations()`](https://gempp.cl/itemloc/reference/rp_locations.md)
and
[`category_locations()`](https://gempp.cl/itemloc/reference/category_locations.md).

## Usage

``` r
itempars(
  model,
  pars,
  form = NULL,
  prob = NULL,
  link = "logit",
  D = 1,
  lv_mean = 0,
  lv_var = 1,
  vcov = NULL
)
```

## Arguments

- model:

  Model of the items: `"1pl"`, `"2pl"`, `"3pl"`, `"grm"`, `"grsm"`,
  `"pcm"`, `"gpcm"`, `"rsm"`, `"sequential"`, `"cfa_delta"`,
  `"cfa_theta"`, `"linear"`, `"crm"` or `"custom"`; see Details.

- pars:

  A data frame or matrix with one row per item; see Details for the
  columns of each model. Item names are taken from a column named `item`
  or, failing that, from the row names. Items with fewer categories have
  `NA` in their last category columns.

- form:

  Form in which the parameters are given: `"steps"`,
  `"location_thresholds"` or `"slope_intercept"`. `NULL` (default) takes
  the usual form of the model.

- prob:

  Only for `model = "custom"`: a function `prob(theta, pars)` that
  returns the category probabilities of one item; see Details.

- link:

  `"logit"` (default) or `"probit"`. Adjacent-category models only admit
  `"logit"`; the factor-analytic models always use `"probit"`.

- D:

  Scaling constant of the logistic link, so that the response function
  is \\\mathrm{logistic}(D a (\theta - b))\\. Use `1.702` for parameters
  reported in the normal metric.

- lv_mean, lv_var:

  Mean and variance of the latent variable in the calibration. Locations
  are reported for the standardized latent variable.

- vcov:

  Covariance matrix of the estimated item parameters, needed for
  standard errors; `NULL` (default) if it is not available. A symmetric
  matrix whose row and column names identify the parameters as
  `<item>.<column>`, with the item name and the column of `pars` (for
  example `i1.a`, `i1.b2`, `i1.d1`, `i1.lambda`, `i1.tau3`), plus
  `lv_mean` and `lv_var` if the mean and the variance of the latent
  variable were estimated. The discrimination is always `<item>.a`, also
  when its column is `a1`, and the guessing parameter is always
  `<item>.c`. Parameters that are not in the matrix are taken as fixed.
  An item without any parameter in the matrix is named in a message, and
  its locations have no standard errors (`NA`). The covariances must
  refer to the parameterization in which `pars` is given: those of
  slopes and intercepts cannot be used with parameters in the usual
  form.

## Value

An object of class `itempars`.

## Details

Scores run from 0 to \\m\\. \\F\\ is the logistic or the standard normal
distribution function, according to `link`. With the logit link the
discrimination \\a\\ is multiplied by the scaling constant `D` in every
model; the formulas below omit it.

**Cumulative models.** \\P(X \ge k \mid \theta) = F(a (\theta - b_k))\\.
The \\b_k\\ are thresholds.

- `"grm"`, graded response model (Samejima, 1969): columns `a`, `b1`,
  `b2`, ...

- `"grsm"`, graded rating scale model (Muraki, 1990): columns `a`, `b`
  (item location) and `t1`, `t2`, ... (category thresholds), with \\b_k
  = b + t_k\\.

- `"2pl"`: columns `a` and `b`. `"1pl"`: column `b`; `a` is 1 unless
  given. `"3pl"`: columns `a`, `b` and `c`, with \\P(X = 1 \mid \theta)
  = c + (1 - c) F(a (\theta - b))\\.

**Adjacent-category models.** \\P(X = k \mid \theta) \propto \exp
\sum\_{h \le k} a (\theta - b_h)\\. The \\b_k\\ are step parameters.

- `"gpcm"`, generalized partial credit model (Muraki, 1992): columns
  `a`, `b1`, `b2`, ...

- `"pcm"`, partial credit model (Masters, 1982): columns `b1`, `b2`,
  ...; `a` is 1 unless given.

- `"rsm"`, rating scale model (Andrich, 1978): columns `b` (item
  location) and `t1`, `t2`, ..., with \\b_k = b + t_k\\; `a` is 1 unless
  given.

**Continuation-ratio model.** `"sequential"` (Tutz, 1990): \\P(X \ge k
\mid X \ge k - 1, \theta) = F(a (\theta - b_k))\\, columns `a`, `b1`,
`b2`, ... The \\b_k\\ are step parameters.

Thresholds and step parameters are different kinds of location; see the
paragraph on kinds of category parameter in
[`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md).

**Forms.** With `form = "location_thresholds"` any polytomous model
takes the columns `b` and `t1`, `t2`, ... in place of `b1`, `b2`, ...
With `form = "slope_intercept"` the columns are `a` and `d1`, `d2`, ...
(`d` for dichotomous models). In cumulative and continuation-ratio
models the response function is then \\F(a \theta + d_k)\\, so that
\\b_k = -d_k / a\\; in adjacent-category models \\P(X = k \mid \theta)
\propto \exp(a k \theta + d_k)\\ with \\d_0 = 0\\, so that \\b_k =
-(d_k - d\_{k-1}) / a\\. These are the forms reported by the package
'mirt', whose discrimination column `a1` is also accepted.

**Factor-analytic models.** `"cfa_delta"` and `"cfa_theta"` take the
parameters of an ordinal factor model: columns `lambda` (loading),
`tau1`, `tau2`, ... (thresholds) and, optionally, `nu` (intercept of the
latent response, 0 by default), `scale` (scaling factor, only under the
delta parameterization, 1 by default) and `theta` (residual variance,
only under the theta parameterization, 1 by default). `lv_mean` and
`lv_var` are the mean and the variance of the factor. See
[`as_itempars()`](https://gempp.cl/itemloc/reference/as_itempars.md) for
the conversion.

**Linear factor model.** `"linear"` takes the parameters of a factor
model for item scores treated as continuous, \\X_j = \nu_j + \lambda_j
\eta + \varepsilon_j\\: columns `lambda`, `nu`, and `min` and `max`, the
limits of the response format (for example 1 and 7 for a seven-point
item), which are not estimated. `lv_mean` and `lv_var` are the mean and
the variance of the factor. The item is located where its expected score
equals the midpoint of the response format (Ferrando, 2009); see
[`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md).

**Continuous response model.** `"crm"` takes the parameters of the
continuous response model (Samejima, 1973) in the parameterization of
Wang and Zeng (1998), used by the package 'EstCRM': columns `a`, `b` and
`alpha`. For a response \\X\\ with limits \\m\\ and \\M\\, the
transformed response \\Z = \ln\[(X - m) / (M - X)\]\\ is normal given
\\\theta\\, with mean \\\alpha (\theta - b)\\ and variance \\\alpha^2 /
a^2\\. Alternatively, the columns `lambda`, `nu` and `theta` give the
loading, the intercept and the residual variance of a linear factor
model fitted to \\Z\\ (see
[`crm_transform()`](https://gempp.cl/itemloc/reference/crm_transform.md)),
from which \\\alpha = \lambda \sqrt{\psi}\\, \\b = -(\nu + \lambda
\kappa) / (\lambda \sqrt{\psi})\\ and \\a = \lambda \sqrt{\psi} /
\sqrt{\theta}\\, with \\\kappa\\ and \\\psi\\ the mean and the variance
of the factor.

**Generic route.** `"custom"` takes any monotone model for ordered
categories through `prob`, a function of two arguments: `theta`, a
numeric vector of values of the latent variable, and `pars`, the named
numeric vector with the parameters of one item (its row of `pars`,
without missing values). It must return a matrix with one row per value
of `theta` and one column per category, from the lowest to the highest,
with the category probabilities. The function is evaluated on a grid of
the standardized latent variable from -6 to 6, and the item is rejected
unless every \\P(X \ge k \mid \theta)\\ is non-decreasing and the
expected score increases, so that non-monotone models, such as unfolding
models, are not accepted. All locations are then found numerically. A
generic model has no category parameters of its own: the whole-item
indices based on category parameters use its Thurstonian thresholds, the
points where \\P(X \ge k \mid \theta) = 1/2\\. `link` and `D` are not
used.

## References

Andrich, D. (1978). A rating formulation for ordered response
categories. *Psychometrika, 43*(4), 561-573.
[doi:10.1007/BF02293814](https://doi.org/10.1007/BF02293814)

Ferrando, P. J. (2009). Difficulty, discrimination, and information
indices in the linear factor analysis model for continuous item
responses. *Applied Psychological Measurement, 33*(1), 9-24.
[doi:10.1177/0146621608314608](https://doi.org/10.1177/0146621608314608)

Masters, G. N. (1982). A Rasch model for partial credit scoring.
*Psychometrika, 47*(2), 149-174.
[doi:10.1007/BF02296272](https://doi.org/10.1007/BF02296272)

Muraki, E. (1990). Fitting a polytomous item response model to
Likert-type data. *Applied Psychological Measurement, 14*(1), 59-71.
[doi:10.1177/014662169001400106](https://doi.org/10.1177/014662169001400106)

Muraki, E. (1992). A generalized partial credit model: Application of an
EM algorithm. *Applied Psychological Measurement, 16*(2), 159-176.
[doi:10.1177/014662169201600206](https://doi.org/10.1177/014662169201600206)

Samejima, F. (1969). *Estimation of latent ability using a response
pattern of graded scores* (Psychometrika Monograph No. 17). Psychometric
Society. [doi:10.1007/BF03372160](https://doi.org/10.1007/BF03372160)

Samejima, F. (1973). Homogeneous case of the continuous response model.
*Psychometrika, 38*(2), 203-219.
[doi:10.1007/BF02291114](https://doi.org/10.1007/BF02291114)

Tutz, G. (1990). Sequential item response models with an ordered
response. *British Journal of Mathematical and Statistical Psychology,
43*, 39-55.

Wang, T., & Zeng, L. (1998). Item parameter estimation for a continuous
response model using an EM algorithm. *Applied Psychological
Measurement, 22*(4), 333-344.
[doi:10.1177/014662169802200402](https://doi.org/10.1177/014662169802200402)

## Examples

``` r
pars <- data.frame(
  item = c("i1", "i2"),
  a = c(1.2, 0.8),
  b1 = c(-1.5, -0.5), b2 = c(0, 0.4), b3 = c(1.1, NA)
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
#> i2 0.8 -0.5 0.4    
item_locations(ip)
#> Standard errors are not available: the item parameters have no covariance matrix (see `vcov` in `itempars()`).
#> <itemloc> whole-item locations of 2 items
#>   model:  grm (logit link)
#>   metric: standardized latent variable
#> 
#>    raykov_pusic li_mean li_median li_trimmed li_irf
#> i1        -0.20  -0.133      0.00       0.00 -0.107
#> i2        -0.05  -0.050     -0.05      -0.05 -0.050

# partial credit steps estimated with another program
steps <- data.frame(item = c("u", "v"), b1 = c(-0.9, 0.1), b2 = c(0.4, 1.3))
rp_locations(itempars("pcm", steps))
#> Standard errors are not available: the item parameters have no covariance matrix (see `vcov` in `itempars()`).
#> <itemloc> response-probability locations of 2 items
#>   event:  P(X >= k) = p; rows are item:category
#>   model:  pcm (logit link)
#>   metric: standardized latent variable
#> 
#>     p0.667
#> u:1 -0.537
#> u:2  1.208
#> v:1  0.440
#> v:2  2.118

# a linear factor model for seven-point items
lin <- data.frame(item = c("x1", "x2"), lambda = c(0.9, 1.2),
                  nu = c(5.6, 4.1), min = 1, max = 7)
item_locations(itempars("linear", lin))
#> Standard errors are not available: the item parameters have no covariance matrix (see `vcov` in `itempars()`).
#> <itemloc> whole-item locations of 2 items
#>   model:  linear
#>   metric: standardized latent variable
#> 
#>    ferrando
#> x1   -1.778
#> x2   -0.083

# the generic route: a graded response model written as a function
grm <- function(theta, pars) {
  b <- pars[c("b1", "b2")]
  z <- outer(theta, b, function(theta, b) pars[["a"]] * (theta - b))
  cum <- cbind(1, plogis(z), 0)                  # P(X >= 0), ..., P(X >= 3)
  cum[, 1:3, drop = FALSE] - cum[, 2:4, drop = FALSE]
}
gen <- itempars("custom", prob = grm,
                pars = data.frame(item = "g1", a = 1.3, b1 = -0.5, b2 = 0.8))
rp_locations(gen)
#> Standard errors are not available: the item parameters have no covariance matrix (see `vcov` in `itempars()`).
#> <itemloc> response-probability locations of 1 item
#>   event:  P(X >= k) = p; rows are item:category
#>   model:  custom
#>   metric: standardized latent variable
#> 
#>      p0.667
#> g1:1  0.033
#> g1:2  1.333
```
