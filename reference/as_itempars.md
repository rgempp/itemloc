# Read item parameters from a fitted model

`as_itempars()` extracts from a fitted model the parameters needed to
locate its items and returns them as an `itempars` object. No model is
re-estimated.

## Usage

``` r
as_itempars(x, family = NULL, ...)

# S3 method for class 'data.frame'
as_itempars(x, family = NULL, model, ...)

# S3 method for class 'matrix'
as_itempars(x, family = NULL, model, ...)

# S3 method for class 'lavaan'
as_itempars(x, family = NULL, limits = NULL, ...)

# S3 method for class 'SingleGroupClass'
as_itempars(x, family = NULL, items = NULL, ...)

# S3 method for class 'mplus.model'
as_itempars(x, family = NULL, limits = NULL, ...)
```

## Arguments

- x:

  A fitted model: a single-group 'lavaan' fit whose indicators are all
  ordinal or all continuous; a unidimensional 'mirt' model (class
  `SingleGroupClass`); the output of a single-group 'Mplus' model read
  with
  [`MplusAutomation::readModels()`](https://michaelhallquist.github.io/MplusAutomation/reference/readModels.html);
  or a data frame or matrix of item parameters, which is passed to
  [`itempars()`](https://gempp.cl/itemloc/reference/itempars.md).

- family:

  For 'lavaan' and 'Mplus' models that cannot be recognized from the
  fitted object. `NULL` (default) reads a model with ordinal indicators
  as an ordinal factor model and one with continuous indicators as a
  linear factor model. `"crm"` declares that the continuous indicators
  are scores transformed with
  [`crm_transform()`](https://gempp.cl/itemloc/reference/crm_transform.md),
  so that the model is the continuous response model.

- ...:

  For a table of parameters, further arguments of
  [`itempars()`](https://gempp.cl/itemloc/reference/itempars.md);
  otherwise not used.

- model:

  For a table of parameters, the model to which they belong; see
  [`itempars()`](https://gempp.cl/itemloc/reference/itempars.md), which
  receives the table and the arguments in `...`.

- limits:

  For the linear factor model, the limits of the response format of the
  items, which are not estimated: a numeric vector with the lowest and
  the highest possible score, such as `c(1, 7)`, when they are the same
  for all the items, or a matrix with two columns and one row per item,
  with the item names as row names.

- items:

  For 'mirt' models, the items to read: a character vector of item names
  or a numeric vector of positions. `NULL` (default) reads all the
  items.

## Value

An object of class `itempars`.

## Details

**Standard errors.** The locations have standard errors when the
covariance matrix of the estimated parameters can be read with the
model. A 'lavaan' fit carries it unless its standard errors were turned
off (`se = "none"`). A 'mirt' model must have been estimated with
`SE = TRUE`. An 'Mplus' output must have been produced with
`OUTPUT: TECH1 TECH3;`. A table of parameters needs the argument `vcov`
of [`itempars()`](https://gempp.cl/itemloc/reference/itempars.md).
Otherwise the locations are computed without standard errors, and a
message says so.

**lavaan, ordinal indicators.** With the latent response \\y^\*\_j =
\nu_j + \lambda_j \eta + \varepsilon_j\\, thresholds \\\tau\_{jk}\\,
\\E(\eta) = \kappa\\, \\Var(\eta) = \psi\\ and \\Var(\varepsilon_j) =
\theta\_{jj}\\, the model is a normal-ogive graded response model for
the standardized latent variable (Takane & de Leeuw, 1987), with \$\$a_j
= \frac{\lambda_j \sqrt{\psi}}{\sqrt{\theta\_{jj}}}, \qquad b\_{jk} =
\frac{\tau\_{jk} - \nu_j - \lambda_j \kappa} {\lambda_j
\sqrt{\psi}}.\$\$ Under the delta parameterization \\\theta\_{jj} =
\Delta_j^{-2} - \lambda_j^2 \psi\\, with \\\Delta_j\\ the scaling factor
of the item; under the theta parameterization \\\theta\_{jj}\\ is a
model parameter. No assumption is made about the intercepts, the scaling
factors or the way in which the latent variable was identified, so the
same locations are obtained with a fixed latent variance, a marker
loading or effects coding.

**lavaan, continuous indicators.** The model is read as the linear
factor model \\X_j = \nu_j + \lambda_j \eta + \varepsilon_j\\, whose
items are located where the expected score equals the midpoint of the
response format (Ferrando, 2009); see
[`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md).
The intercepts are needed, so the model must have been fitted with a
mean structure (`meanstructure = TRUE` in 'lavaan'), and `limits` must
give the response format, because the range of the observed scores need
not be the range of the format. Again, the location does not depend on
how the factor was identified.

With `family = "crm"` the indicators are taken to be scores transformed
with
[`crm_transform()`](https://gempp.cl/itemloc/reference/crm_transform.md),
and the linear factor model is read as the continuous response model
(Samejima, 1973) in the parameterization of Wang and Zeng (1998):
\\\alpha_j = \lambda_j \sqrt{\psi}\\, \\b_j = -(\nu_j + \lambda_j
\kappa) / (\lambda_j \sqrt{\psi})\\ and \\a_j = \lambda_j \sqrt{\psi} /
\sqrt{\theta\_{jj}}\\. `limits` is not used, because the midpoint of the
response format is 0 on the transformed scale.

Models with several factors are accepted when every item loads on a
single factor; each item is then located on its own factor.

**mirt.** The item types read are the dichotomous ones with an upper
asymptote of 1 (`"Rasch"`, `"2PL"`, `"3PL"`), `"graded"`, `"grsm"`,
`"gpcm"`, `"gpcmIRT"`, `"rsm"`, polytomous `"Rasch"`, `"sequential"` and
`"Tutz"`. An `itempars` object holds a single family of models, so
cumulative, adjacent-category and continuation-ratio items of the same
test are read apart with `items`; dichotomous items without a lower
asymptote are the two-category case of every family and are read with
any of them. The mean and the variance of the latent variable are read
as well, so that models in which 'mirt' estimates the latent variance
(the Rasch-type item types) are located for the standardized latent
variable like the others. The covariance matrix is the one of
[`vcov()`](https://rdrr.io/r/stats/vcov.html), available when the model
was estimated with `SE = TRUE`; it refers to the parameters that 'mirt'
estimates (slopes and intercepts, and the logit of the lower asymptote),
and it is carried to the parameters kept in the object with their linear
transformation and, for the lower asymptote, with the Jacobian \\g (1 -
g)\\. Parameters constrained to be equal share their covariances. Other
ordered item types can be located with `itempars(model = "custom")`.

**Mplus.** The output is read with
[`MplusAutomation::readModels()`](https://michaelhallquist.github.io/MplusAutomation/reference/readModels.html),
and the models read are those of 'lavaan' above (ordinal indicators with
a limited-information estimator such as WLSMV, under the delta or the
theta parameterization, and continuous indicators) plus the graded
response model estimated by maximum likelihood with ordinal indicators,
with the logit or the probit link, in which \\P(X_j \ge k \mid \eta) =
F(\lambda_j \eta - \tau\_{jk})\\ (Asparouhov & Muthén, 2020, Equations 1
to 3 and 7 to 9). Standard errors need `OUTPUT: TECH1 TECH3;` in the
input: TECH1 numbers the free parameters and TECH3 holds their
covariance matrix, which is used as printed, also when a constraint of
`MODEL CONSTRAINT` (effects coding, for example) makes it singular. Item
and factor names are those of the output, in upper case. The estimates
are read as printed, with three decimals, so locations computed from
'Mplus' output can differ in the third decimal from those of another
program for the same model.

## References

Asparouhov, T., & Muthén, B. (2020). *IRT in Mplus* (Version 4). Muthén
& Muthén. <https://www.statmodel.com/download/MplusIRT.pdf>

Ferrando, P. J. (2009). Difficulty, discrimination, and information
indices in the linear factor analysis model for continuous item
responses. *Applied Psychological Measurement, 33*(1), 9-24.
[doi:10.1177/0146621608314608](https://doi.org/10.1177/0146621608314608)

Samejima, F. (1973). Homogeneous case of the continuous response model.
*Psychometrika, 38*(2), 203-219.
[doi:10.1007/BF02291114](https://doi.org/10.1007/BF02291114)

Takane, Y., & de Leeuw, J. (1987). On the relationship between item
response theory and factor analysis of discretized variables.
*Psychometrika, 52*(3), 393-408.
[doi:10.1007/BF02294363](https://doi.org/10.1007/BF02294363)

Wang, T., & Zeng, L. (1998). Item parameter estimation for a continuous
response model using an EM algorithm. *Applied Psychological
Measurement, 22*(4), 333-344.
[doi:10.1177/014662169802200402](https://doi.org/10.1177/014662169802200402)

## Examples

``` r
# polytomous items: a factor model for ordinal indicators
fit <- lavaan::cfa("attitude =~ Comfort + Work + Future + Benefit",
                   data = science, ordered = TRUE, std.lv = TRUE)
ip <- as_itempars(fit)
ip
#> <itempars> 4 items
#>   model:  cfa_delta (cumulative family; source: lavaan)
#>   link:   probit
#>   metric: standardized latent variable
#> 
#>             a     b1     b2    b3
#> Comfort 0.601 -4.334 -2.550 1.453
#> Work    0.618 -2.619 -0.815 2.052
#> Future  1.235 -2.319 -0.996 0.889
#> Benefit 0.626 -3.036 -0.941 1.593
item_locations(ip)
#> <itemloc> whole-item locations of 4 items
#>   model:  cfa_delta (probit link)
#>   metric: standardized latent variable
#> 
#>         raykov_pusic li_mean li_median li_trimmed li_irf
#> Comfort       -1.441  -1.811    -2.550     -2.550 -2.194
#> Work          -0.284  -0.461    -0.815     -0.815 -0.594
#> Future        -0.715  -0.809    -0.996     -0.996 -0.933
#> Benefit       -0.722  -0.795    -0.941     -0.941 -0.851

# the same items treated as continuous: linear factor model
fit_lin <- lavaan::cfa("attitude =~ Comfort + Work + Future + Benefit",
                       data = science, std.lv = TRUE, meanstructure = TRUE)
item_locations(as_itempars(fit_lin, limits = c(1, 4)))
#> <itemloc> whole-item locations of 4 items
#>   model:  linear
#>   metric: standardized latent variable
#> 
#>         ferrando
#> Comfort   -2.479
#> Work      -0.559
#> Future    -0.886
#> Benefit   -0.918
# dichotomous items: a two-parameter logistic model
fit_2pl <- mirt::mirt(lsat7, 1, itemtype = "2PL", SE = TRUE,
                      verbose = FALSE)
rp_locations(as_itempars(fit_2pl))
#> <itemloc> response-probability locations of 5 items
#>   event:  P(X >= k) = p; rows are item:category
#>   model:  2pl (logit link)
#>   metric: standardized latent variable
#> 
#>         p0.667
#> item1:1 -1.177
#> item2:1 -0.106
#> item3:1 -0.651
#> item4:1  0.271
#> item5:1 -1.578
```
