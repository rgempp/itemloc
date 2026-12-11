# Whole-item locations

Summarizes each item by a single location on the latent continuum, with
its standard error and confidence interval.

## Usage

``` r
item_locations(
  x,
  index = "all",
  theta_metric = "standardized",
  se = "delta",
  level = 0.95
)
```

## Arguments

- x:

  An `itempars` object, from
  [`as_itempars()`](https://gempp.cl/itemloc/reference/as_itempars.md)
  or [`itempars()`](https://gempp.cl/itemloc/reference/itempars.md).

- index:

  Indices to compute: `"all"` (default), every index available for the
  model of `x`, or any of them by name. For models with ordered
  categories they are `"raykov_pusic"` (cumulative and adjacent-category
  models only), `"li_mean"`, `"li_median"`, `"li_trimmed"` and
  `"li_irf"`; for the linear factor model, `"ferrando"`; for the
  continuous response model, `"crm"`. See Details.

- theta_metric:

  Metric of the latent variable in which the locations are reported:
  `"standardized"` (default), with mean 0 and variance 1, or `"model"`,
  the metric in which the model was identified. See the section on the
  metric.

- se:

  Standard errors: `"delta"` (default), by the delta method, or
  `"none"`. See the section on standard errors.

- level:

  Confidence level of the intervals.

## Value

An object of class `itemloc`. Use
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) to obtain
the locations as a data frame and
[`coef()`](https://rdrr.io/r/stats/coef.html) to obtain them as a
matrix.

## Details

**Models with ordered categories.** Let \\b_1, \dots, b_m\\ be the
category parameters of an item with scores \\0, \dots, m\\: the
thresholds of a cumulative model or the step parameters of an
adjacent-category or continuation-ratio model (see
[`itempars()`](https://gempp.cl/itemloc/reference/itempars.md)).

- `"raykov_pusic"`: the point \\\theta\_\ell\\ where the response curves
  of the lowest and the highest categories intersect, \\P(X = 0 \mid
  \theta\_\ell) = P(X = m \mid \theta\_\ell)\\. In the graded response
  model it is \\(b_1 + b_m) / 2\\ (Raykov & Pusic, 2023). In the rating
  scale model it is the mean of the step parameters, which is Equation 4
  of Raykov and Pusic (2025) written with step parameters. The same
  definition gives the mean of the step parameters in the partial credit
  and generalized partial credit models (see Ali et al., 2015, Table 1),
  which Raykov and Pusic did not consider. The index is not offered for
  the continuation-ratio model or for generic models.

- `"li_mean"`: the mean of the category parameters (Ali et al., 2015,
  Equation 12).

- `"li_median"`: their median (Ali et al., 2015, Equation 13).

- `"li_trimmed"`: their mean without the lowest and the highest one (Ali
  et al., 2015, Equation 14). With one or two category parameters the
  equation is undefined and their mean is returned, because the indices
  of Ali et al. coincide for items with three categories.

- `"li_irf"`: the point where the expected item score equals half the
  maximum score, \\E(X \mid \theta) = m / 2\\ (Ali et al., 2015,
  Equation 16). It is found numerically and depends on the
  discrimination and on the link.

Ali et al. (2015) derived the three indices based on category parameters
for the partial credit and generalized partial credit models, and
`"li_irf"` for those models and for the graded response model. Applying
the three indices to the thresholds of cumulative models and to the step
parameters of the continuation-ratio model extends their definition. For
a generic model (`model = "custom"`) the category parameters are its
Thurstonian thresholds, and every index is found numerically.

**Kinds of category parameter.** The category parameters are not the
same kind of location in every model (García-Pérez, 2017). The
thresholds of a cumulative model are the points where reaching category
\\k\\ has probability one half, \\P(X \ge k \mid \theta) = 1/2\\, often
called Thurstone or Thurstonian thresholds (Linacre, 2003). The step
parameters of an adjacent-category model are the points where two
adjacent categories are equally probable, \\P(X = k \mid \theta) = P(X =
k - 1 \mid \theta)\\, and those of the continuation-ratio model the
points where \\P(X \ge k \mid X \ge k - 1, \theta) = 1/2\\; neither is a
Thurstonian threshold. `"li_mean"`, `"li_median"` and `"li_trimmed"` are
computed from the parameters of the fitted model, as Ali et al. defined
them, so they summarize Thurstonian thresholds in cumulative models and
step parameters in the others, and are not comparable across the two.
`"raykov_pusic"` and `"li_irf"` are defined on the response curves and
have the same meaning in every model for which they are offered. The
Thurstonian thresholds of any model are the `"median"` locations of
[`category_locations()`](https://gempp.cl/itemloc/reference/category_locations.md),
which are also `rp_locations(x, p = 1/2)` and the category locations
that [`item_map()`](https://gempp.cl/itemloc/reference/item_map.md)
draws by default.

In cumulative models all the indices coincide when the thresholds are
symmetric around their mean. For a dichotomous item every index is its
difficulty \\b\\; with a lower asymptote (3PL) the indices refer to the
response function without guessing.

**Linear factor model.** `"ferrando"` is the point where the expected
item score equals the midpoint of the response format (Ferrando, 2009,
Equation 3). With the item score \\X_j = \nu_j + \lambda_j \eta +
\varepsilon_j\\, response limits \\m_j\\ and \\M_j\\, and a factor of
mean \\\kappa\\ and variance \\\psi\\, \$\$b_j = \frac{(m_j + M_j) / 2 -
\nu_j - \lambda_j \kappa} {\lambda_j \sqrt{\psi}}.\$\$ With scores
rescaled to run from 0 to 1 and a standardized factor this is \\(1/2 -
\nu_j) / \lambda_j\\, as Ferrando wrote it; the general form gives the
same location under any identification of the factor.

**Continuous response model.** `"crm"` is the difficulty \\b\\ of the
continuous response model (Samejima, 1973) in the parameterization of
Wang and Zeng (1998): the point where the median response is the
midpoint of the response format. See
[`itempars()`](https://gempp.cl/itemloc/reference/itempars.md) and
[`crm_transform()`](https://gempp.cl/itemloc/reference/crm_transform.md).

## Metric of the latent variable

With `theta_metric = "standardized"` a location \\\theta\\ refers to the
latent variable with mean 0 and variance 1, whatever the way in which
the model was identified, so that neither the estimate nor its standard
error depend on the identification.

With `theta_metric = "model"` the location is reported for the latent
variable as the model identified it, \\\eta = \kappa + \sqrt{\psi}\\
\theta\\, with \\\kappa\\ and \\\psi\\ its mean and variance: \\\kappa +
\sqrt{\psi}\\ \theta\\. These locations and their standard errors do
depend on the identification: with a marker loading or effects coding
they are in the units of the marker item or of the average item. Both
metrics coincide when the latent variable has mean 0 and variance 1. For
item parameters given to
[`itempars()`](https://gempp.cl/itemloc/reference/itempars.md) with
`lv_mean` and `lv_var`, the model metric is the one in which the
parameters were estimated. With several factors, each item is located on
its own factor.

## Standard errors

Every location is reported with a standard error and a confidence
interval. A location is a function of estimated item parameters and
inherits their sampling error, so that the difference between the
locations of two items, or the order of the items in a map, should be
read against that error. Raykov and Pusic (2023) obtained the standard
error of their index by the delta method; the same method is applied
here to every whole-item index, to the category locations of
[`category_locations()`](https://gempp.cl/itemloc/reference/category_locations.md)
and to the response-probability locations of
[`rp_locations()`](https://gempp.cl/itemloc/reference/rp_locations.md),
such as RP50 and RP67.

The standard error is obtained from the covariance matrix of the item
parameters: the one of the fitted model read by
[`as_itempars()`](https://gempp.cl/itemloc/reference/as_itempars.md), or
the one given in `vcov` to
[`itempars()`](https://gempp.cl/itemloc/reference/itempars.md). Without
a covariance matrix the standard errors are `NA`, and a message says so.

The gradient is taken with respect to all the parameters on which the
location depends, including the mean and the variance of the latent
variable when they were estimated. Because the locations refer to the
standardized latent variable, the standard errors, like the estimates,
do not depend on the way in which the model was identified (a fixed
latent variance, a marker loading or effects coding) or parameterized.
For the locations found numerically, the gradient follows from the
implicit function theorem applied to the equation that defines the
location. The confidence intervals are symmetric Wald intervals.

The median and the trimmed mean of the category parameters are not
smooth where two parameters are tied; their standard errors assume that
the order of the estimated parameters is the true one.

## References

Ali, U. S., Chang, H.-H., & Anderson, C. J. (2015). *Location indices
for ordinal polytomous items based on item response theory* (Research
Report No. RR-15-20). Educational Testing Service.
[doi:10.1002/ets2.12065](https://doi.org/10.1002/ets2.12065)

Ferrando, P. J. (2009). Difficulty, discrimination, and information
indices in the linear factor analysis model for continuous item
responses. *Applied Psychological Measurement, 33*(1), 9-24.
[doi:10.1177/0146621608314608](https://doi.org/10.1177/0146621608314608)

García-Pérez, M. A. (2017). An analysis of (dis)ordered categories,
thresholds, and crossings in difference and divide-by-total IRT models
for ordered responses. *The Spanish Journal of Psychology, 20*, Article
E10. [doi:10.1017/sjp.2017.11](https://doi.org/10.1017/sjp.2017.11)

Linacre, J. M. (2003). Estimating 50% cumulative probability
(Rasch-Thurstone) thresholds. *Rasch Measurement Transactions, 16*(4),
901. <https://www.rasch.org/rmt/rmt164e.htm>

Raykov, T., & Pusic, M. (2023). Evaluation of polytomous item locations
in multicomponent measuring instruments: A note on a latent variable
modeling procedure. *Educational and Psychological Measurement, 83*(3),
630-641.
[doi:10.1177/00131644211072829](https://doi.org/10.1177/00131644211072829)

Raykov, T., & Pusic, M. (2025). A note on evaluation of polytomous item
locations with the rating scale model and testing its fit. *Educational
and Psychological Measurement, 85*(3), 527-538.
[doi:10.1177/00131644241259026](https://doi.org/10.1177/00131644241259026)

Samejima, F. (1973). Homogeneous case of the continuous response model.
*Psychometrika, 38*(2), 203-219.
[doi:10.1007/BF02291114](https://doi.org/10.1007/BF02291114)

Wang, T., & Zeng, L. (1998). Item parameter estimation for a continuous
response model using an EM algorithm. *Applied Psychological
Measurement, 22*(4), 333-344.
[doi:10.1177/014662169802200402](https://doi.org/10.1177/014662169802200402)

## Examples

``` r
pars <- data.frame(
  item = c("i1", "i2"),
  a = c(1.2, 0.8),
  b1 = c(-1.5, -0.5), b2 = c(0, 0.4), b3 = c(1.1, 2.3)
)
loc <- item_locations(itempars("grm", pars))
#> Standard errors are not available: the item parameters have no covariance matrix (see `vcov` in `itempars()`).
loc
#> <itemloc> whole-item locations of 2 items
#>   model:  grm (logit link)
#>   metric: standardized latent variable
#> 
#>    raykov_pusic li_mean li_median li_trimmed li_irf
#> i1         -0.2  -0.133       0.0        0.0 -0.107
#> i2          0.9   0.733       0.4        0.4  0.699
as.data.frame(loc)
#>    item        index   estimate se lower upper
#> 1    i1 raykov_pusic -0.2000000 NA    NA    NA
#> 2    i2 raykov_pusic  0.9000000 NA    NA    NA
#> 3    i1      li_mean -0.1333333 NA    NA    NA
#> 4    i2      li_mean  0.7333333 NA    NA    NA
#> 5    i1    li_median  0.0000000 NA    NA    NA
#> 6    i2    li_median  0.4000000 NA    NA    NA
#> 7    i1   li_trimmed  0.0000000 NA    NA    NA
#> 8    i2   li_trimmed  0.4000000 NA    NA    NA
#> 9    i1       li_irf -0.1069704 NA    NA    NA
#> 10   i2       li_irf  0.6992185 NA    NA    NA

# a fitted model carries the covariance matrix of its parameters, so the
# locations have standard errors and confidence intervals
fit <- lavaan::cfa("attitude =~ Comfort + Work + Future + Benefit",
                   data = science, ordered = TRUE, std.lv = TRUE)
loc_fit <- item_locations(as_itempars(fit),
                          index = c("raykov_pusic", "li_irf"))
as.data.frame(loc_fit)
#>      item        index   estimate         se      lower       upper
#> 1 Comfort raykov_pusic -1.4408494 0.26755387 -1.9652454 -0.91645349
#> 2    Work raykov_pusic -0.2838181 0.12555557 -0.5299024 -0.03773366
#> 3  Future raykov_pusic -0.7153872 0.10454801 -0.9202975 -0.51047687
#> 4 Benefit raykov_pusic -0.7215289 0.15080697 -1.0171052 -0.42595269
#> 5 Comfort       li_irf -2.1938681 0.31490715 -2.8110748 -1.57666145
#> 6    Work       li_irf -0.5938537 0.12228415 -0.8335262 -0.35418113
#> 7  Future       li_irf -0.9328527 0.09925324 -1.1273855 -0.73831994
#> 8 Benefit       li_irf -0.8507510 0.14184524 -1.1287626 -0.57273942
```
