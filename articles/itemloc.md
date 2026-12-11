# Locating items on the latent trait continuum with itemloc

## Item location

Item response theory (IRT) places persons and items on the same
continuum, the latent trait \theta. In the two-parameter logistic model
for a dichotomous item j,

P(X_j = 1 \mid \theta) = \frac{1}{1 + \exp\[-a_j (\theta - b_j)\]},

the parameter b_j is the point of the continuum where the keyed response
has probability 1/2, i.e., P = .50. Educational measurement calls it the
*difficulty* of the item; more generally it is its *location*. Because
it is expressed in the metric of the trait, the location of an item says
which persons the item separates: those below it are more likely to
fail, or to disagree, than to succeed, and those above it the reverse.
Figure 1 shows the response functions of three items and their
locations.

![Three logistic curves; a dashed line at probability .50 crosses them
at the locations -1.5, 0 and 1.5, which are marked on the horizontal
axis.](itemloc_files/figure-html/fig-2pl-1.png)

Figure 1. Response functions of three hypothetical items under the
two-parameter logistic model. The location of each item is the point
where its curve crosses P = .50. Items 1 and 3 have discrimination 1.5
and item 2 has discrimination 0.8.

Item locations guide the construction and the analysis of tests, in
particular under the Rasch model, the special case of the equation above
in which every item has the same discrimination (a_j = 1), so that the
items differ only in their location. There it is customary to draw the
items and the persons along the continuum in an item map. In that
tradition the display is called a Wright map, a term that Wilson (2005)
introduced in honour of Benjamin D. Wright, the main promoter of the
Rasch model in the United States.

Three extensions of this idea are less familiar, and `itemloc` brings
them together.

**Polytomous items.** An item with ordered scores 0, \dots, m_j has m_j
category parameters, and each of them is a location on the continuum.
What the location of a category means depends on the model. In the
graded response model (Samejima, 1969) the parameters are thresholds,

P(X_j \ge k \mid \theta) = \frac{1}{1 + \exp\[-a_j (\theta -
b\_{jk})\]}, \qquad k = 1, \dots, m_j,

so that b\_{jk} is the point where a response in category k or in a
higher one has probability .50. In the generalized partial credit model
(Muraki, 1992), a divide-by-total model in the taxonomy of Thissen and
Steinberg (1986), they are step parameters,

P(X_j = k \mid \theta) = \frac{\exp \sum\_{h=1}^{k} a_j (\theta -
b\_{jh})} {\sum\_{c=0}^{m_j} \exp \sum\_{h=1}^{c} a_j (\theta -
b\_{jh})},

with the empty sum for k = 0 equal to zero, so that b\_{jk} is the point
where the categories k - 1 and k are equally probable, P(X_j = k - 1
\mid \theta) = P(X_j = k \mid \theta). These are two different locations
of the same category (García-Pérez, 2017): the first refers to the
probability of reaching the category, and the second to the probability
of the category against the one below it. They coincide only in a
dichotomous item. The first kind, often called a Thurstone or
Thurstonian threshold (Linacre, 2003), is not tied to the graded
response model: the point where P(X_j \ge k \mid \theta) = .50 can be
computed in any model with ordered categories, and in the generalized
partial credit model it differs from the step parameter b\_{jk}.

It is less well known that an ordinal item as a whole can be given a
location. Raykov and Pusic (2023) proposed the point \theta\_\ell where
the lowest and the highest categories are equally probable, P(X_j = 0
\mid \theta\_\ell) = P(X_j = m_j \mid \theta\_\ell), which in the graded
response model is (b\_{j1} + b\_{jm_j}) / 2. Ali et al. (2015) proposed
the mean, the median and the trimmed mean of the category parameters,
and the point where the expected item score is half the maximum score,
E(X_j \mid \theta) = m_j / 2.

**Factor-analytic models.** Locations can also be obtained from a
confirmatory factor analysis (CFA). For ordinal indicators the model
assumes a continuous latent response, y^\*\_j = \lambda_j \eta +
\varepsilon_j, that is observed as the score k when it lies between the
thresholds \tau\_{jk} and \tau\_{j,k+1}. With normal errors of variance
\theta\_{jj},

P(X_j \ge k \mid \eta) = \Phi\\\left(\frac{\lambda_j \eta -
\tau\_{jk}}{\sqrt{\theta\_{jj}}}\right),

which is a graded response model with the normal ogive \Phi in the place
of the logistic function (Takane & de Leeuw, 1987). It follows from this
equation that, for a factor with mean 0 and variance 1, the location of
a dichotomous item is

b_j = \frac{\tau_j}{\lambda_j},

the point where \lambda_j \eta = \tau_j and the probability is .50; that
an ordinal item has one such location for each threshold,

b\_{jk} = \frac{\tau\_{jk}}{\lambda_j}, \qquad k = 1, \dots, m_j;

and that its whole-item locations are functions of them, for example
\theta\_\ell = (\tau\_{j1} + \tau\_{jm_j}) / (2 \lambda_j). The
discrimination is a_j = \lambda_j / \sqrt{\theta\_{jj}}.

The loadings and the thresholds that a program reports depend on the way
in which the factor model was identified (a fixed factor variance, a
marker loading or effects coding) and parameterized, so the expressions
above cannot be applied to them directly in every case. For a factor
with mean \kappa and variance \psi and latent responses with intercept
\nu_j,

b\_{jk} = \frac{\tau\_{jk} - \nu_j - \lambda_j \kappa} {\lambda_j
\sqrt{\psi}}, \qquad a_j = \frac{\lambda_j
\sqrt{\psi}}{\sqrt{\theta\_{jj}}},

which are the locations and the discrimination for the standardized
latent variable, \theta = (\eta - \kappa) / \sqrt{\psi}, and do not
depend on the identification. `itemloc` applies these general
expressions.

For items treated as continuous the model is the linear factor model,
X_j = \nu_j + \lambda_j \eta + \varepsilon_j, and Ferrando (2009)
defined the location of an item as the point where its expected score
equals the midpoint of the response format. For a format that runs from
m to M,

b_j = \frac{(m + M) / 2 - \nu_j - \lambda_j \kappa} {\lambda_j
\sqrt{\psi}},

which for a standardized factor is \[(m + M) / 2 - \nu_j\] / \lambda_j.

**Locations at a given response probability.** The location of an item,
or of each of its categories, need not be defined at P = .50. For any
probability p it is the point \theta\_{jk}(p) where P(X_j \ge k \mid
\theta) = p. In the two-parameter logistic model and in the graded
response model it has a closed form,

\theta\_{jk}(p) = b\_{jk} + \frac{\ln\[p / (1 - p)\]}{a_j},

and in the other models it is found numerically. These
response-probability (RP) locations, usually with p = .50 (RP50) or p =
2/3 (RP67), are the basis of item mapping (Huynh, 1998) and of the
Bookmark standard-setting procedure, in which the items are ordered by
their RP locations (Beretvas, 2004).

## What the package does

`itemloc` is a post-estimation tool: it reads the parameters of a model
that has already been fitted and estimates no model itself. The work has
three steps.

1.  Read the item parameters:
    [`as_itempars()`](https://gempp.cl/itemloc/reference/as_itempars.md)
    for a model fitted with ‘lavaan’ or ‘mirt’ or for ‘Mplus’ output,
    and [`itempars()`](https://gempp.cl/itemloc/reference/itempars.md)
    for parameters typed by the user, for example those of a
    publication.
2.  Compute locations:
    [`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md)
    for the item as a whole,
    [`category_locations()`](https://gempp.cl/itemloc/reference/category_locations.md)
    and
    [`rp_locations()`](https://gempp.cl/itemloc/reference/rp_locations.md)
    for its score categories.
3.  Compare and draw:
    [`compare_locators()`](https://gempp.cl/itemloc/reference/compare_locators.md)
    and [`item_map()`](https://gempp.cl/itemloc/reference/item_map.md).

Two features of the package concern every result below.

**Standard errors.** A location is an estimate: it is a function of
estimated item parameters and inherits their sampling error. `itemloc`
reports a standard error and a confidence interval for every location,
whether a whole-item index, a category location or a
response-probability location such as RP50 or RP67. Raykov and Pusic
(2023) obtained the standard error of their index by the delta method,
and the package applies the same method to all the other locations, with
the covariance matrix of the parameters of the fitted model. The
difference between the locations of two items, or the order of the items
in a map, can then be read against the precision of the estimates.

**Thresholds of polytomous items.** The functions do not all use the
same kind of category location. The difference matters outside
cumulative models (the graded response model and the ordinal factor
model), whose thresholds are Thurstonian thresholds.

- The indices of Ali et al. (2015) based on category parameters
  (`li_mean`, `li_median` and `li_trimmed`) use the parameters of the
  fitted model: thresholds in cumulative models and step parameters in
  adjacent-category and continuation-ratio models. Ali et al. derived
  them for the partial credit models, so with step parameters they are
  the original indices and with thresholds an extension of them.
- The index of Raykov and Pusic (2023) and `li_irf` are defined on the
  response curves, and mean the same in every model for which they are
  offered.
- [`rp_locations()`](https://gempp.cl/itemloc/reference/rp_locations.md)
  and [`item_map()`](https://gempp.cl/itemloc/reference/item_map.md)
  locate the event of reaching a category, P(X_j \ge k \mid \theta) = p,
  in every model. With p = 1/2 the categories of a partial credit item
  are therefore placed at its Thurstonian thresholds, not at its step
  parameters.
- [`category_locations()`](https://gempp.cl/itemloc/reference/category_locations.md)
  reports both kinds, and two more.

Every location refers to the standardized latent variable, with mean 0
and variance 1, whatever the identification or the parameterization of
the fitted model, so that locations obtained from different programs and
models are on a common scale.

``` r

library(itemloc)
```

## Dichotomous items

`lsat7` holds the responses of 1000 examinees to five items of the Law
School Admission Test, scored 0 (incorrect) and 1 (correct).

### A model fitted with mirt

A two-parameter logistic model is fitted with ‘mirt’; `SE = TRUE` asks
for the covariance matrix of the parameters, which the standard errors
of the locations need.

``` r

fit_2pl <- mirt::mirt(lsat7, 1, itemtype = "2PL", SE = TRUE, verbose = FALSE)
ip_2pl <- as_itempars(fit_2pl)
ip_2pl
#> <itempars> 5 items
#>   model:  2pl (cumulative family; source: mirt)
#>   link:   logit
#>   metric: standardized latent variable
#> 
#>           a     b1
#> item1 0.988 -1.879
#> item2 1.081 -0.748
#> item3 1.706 -1.058
#> item4 0.765 -0.635
#> item5 0.736 -2.520
```

A dichotomous item has a single threshold, and every whole-item location
coincides with it. What can be chosen is the response probability.

``` r

rp_2pl <- rp_locations(ip_2pl, p = c(1/2, 2/3))
print(as.data.frame(rp_2pl)[, c("item", "p", "estimate", "se")], digits = 3)
#>     item     p estimate     se
#> 1  item1 0.500   -1.879 0.2638
#> 2  item1 0.667   -1.177 0.1538
#> 3  item2 0.500   -0.748 0.1093
#> 4  item2 0.667   -0.106 0.0784
#> 5  item3 0.500   -1.058 0.1154
#> 6  item3 0.667   -0.651 0.0662
#> 7  item4 0.500   -0.635 0.1301
#> 8  item4 0.667    0.271 0.1183
#> 9  item5 0.500   -2.520 0.4462
#> 10 item5 0.667   -1.578 0.2664
```

The RP67 location of an item is above its difficulty by \ln 2 / a_j, a
distance that grows as the discrimination decreases. The table gives the
standard error of each location. That of an RP67 location differs from
that of the difficulty, because the location depends on the
discrimination as well; for these five easy items the RP67 locations are
the more precisely estimated.

### The same model fitted with lavaan

A one-factor model for the five items as ordinal indicators is the
normal-ogive version of the same model, and
[`as_itempars()`](https://gempp.cl/itemloc/reference/as_itempars.md)
reads it in the same way.

``` r

fit_cfa2 <- lavaan::cfa("ability =~ item1 + item2 + item3 + item4 + item5",
                        data = lsat7, ordered = TRUE, std.lv = TRUE)
ip_cfa2 <- as_itempars(fit_cfa2)
rp50 <- function(x) coef(rp_locations(x, p = 1/2, se = "none"))[, 1]
round(cbind(mirt = rp50(ip_2pl), lavaan = rp50(ip_cfa2)), 3)
#>           mirt lavaan
#> item1:1 -1.879 -1.868
#> item2:1 -0.748 -0.766
#> item3:1 -1.058 -1.066
#> item4:1 -0.635 -0.622
#> item5:1 -2.520 -2.619
```

The two programs use different links and estimators, and the locations
agree to a few hundredths except for the easiest item, whose location is
the least precisely estimated.

### Parameters typed by the user

Parameters estimated with any other program are typed into a data frame
and given to
[`itempars()`](https://gempp.cl/itemloc/reference/itempars.md) with the
name of the model. The three multiple-choice items below are
hypothetical and follow the three-parameter logistic model, with a lower
asymptote `c`.

``` r

mc <- data.frame(item = c("mc1", "mc2", "mc3"),
                 a = c(1.1, 0.6, 1.6),
                 b = c(-0.4, 0.3, 0.9),
                 c = c(0.20, 0.25, 0.15))
ip_mc <- itempars("3pl", mc)
rp_locations(ip_mc, p = c(1/2, 2/3), se = "none")
#> <itemloc> response-probability locations of 3 items
#>   event:  P(X >= k) = p; rows are item:category
#>   model:  3pl (logit link)
#>   metric: standardized latent variable
#> 
#>       p0.500 p0.667
#> mc1:1   -0.4  0.230
#> mc2:1    0.3  1.455
#> mc3:1    0.9  1.333
```

By difficulty the order of the items is mc1, mc2, mc3; at RP67 the
weakly discriminating mc2 is located above mc3. An ordering of items for
a Bookmark booklet therefore depends on the response probability that is
adopted. With a lower asymptote the probability is applied by default to
the response function without guessing; `guessing = "raw"` applies it to
the observed probability of a correct response. The covariance matrix of
the estimates can be given to
[`itempars()`](https://gempp.cl/itemloc/reference/itempars.md) in
`vcov`; without it, as here, the locations have no standard errors.

### The item map

The classical Wright map has the latent variable on the vertical axis
and the persons at the left. The `"wright_line"` template puts all the
items on a single line. The person estimates given in `persons` are
drawn as a histogram; here they are the expected a posteriori scores of
‘mirt’.

``` r

theta <- as.numeric(mirt::fscores(fit_2pl))
item_map(ip_2pl, persons = theta, template = "wright_line", bins = 12)
```

![Wright map of the five LSAT items with the histogram of the person
estimates at the left.](itemloc_files/figure-html/map-wright-1.png)

The five items are located below the mean of the examinees: the test is
easy for this group and is most informative at low levels of the latent
variable.

An object with locations can be drawn as well. The map of the RP67
locations is obtained from the object that holds them, here in the
horizontal orientation.

``` r

item_map(rp_locations(ip_2pl, p = 2/3), persons = theta, bins = 12)
```

![Item map of the five LSAT items located where a correct response has
probability two thirds.](itemloc_files/figure-html/map-rp-1.png)

## Polytomous items

`science` holds the responses of 392 people to four statements about
science and technology, scored from 1 (strongly disagree) to 4 (strongly
agree).

``` r

sapply(science, table)
#>   Comfort Work Future Benefit
#> 1       5   33     14      21
#> 2      32   98     72     100
#> 3     266  206    210     193
#> 4      89   55     96      78
```

### Four models for the same items

The items are analysed with four models: the graded response model and
the generalized partial credit model, fitted with ‘mirt’, and the factor
model for ordinal indicators and the linear factor model, fitted with
‘lavaan’. The fit of the models is not examined here, because the data
only serve to show the functions. The linear model is included to
complete the comparison; with four response options it is a rough
approximation (Ferrando, 2009).

``` r

fit_grm <- mirt::mirt(science, 1, itemtype = "graded", SE = TRUE,
                      verbose = FALSE)
fit_gpcm <- mirt::mirt(science, 1, itemtype = "gpcm", SE = TRUE,
                       verbose = FALSE)
model <- "attitude =~ Comfort + Work + Future + Benefit"
fit_cfa <- lavaan::cfa(model, data = science, ordered = TRUE, std.lv = TRUE)
fit_lin <- lavaan::cfa(model, data = science, std.lv = TRUE,
                       meanstructure = TRUE)

ip_grm <- as_itempars(fit_grm)
ip_gpcm <- as_itempars(fit_gpcm)
ip_cfa <- as_itempars(fit_cfa)
ip_lin <- as_itempars(fit_lin, limits = c(1, 4))
```

The linear factor model needs the limits of the response format, which
are not estimated. The objects keep the parameters in the form of each
model: thresholds for the graded response model and the ordinal factor
model, step parameters for the generalized partial credit model.

``` r

ip_grm
#> <itempars> 4 items
#>   model:  grm (cumulative family; source: mirt)
#>   link:   logit
#>   metric: standardized latent variable
#> 
#>             a     b1     b2    b3
#> Comfort 1.042 -4.669 -2.534 1.407
#> Work    1.226 -2.385 -0.735 1.849
#> Future  2.293 -2.282 -0.965 0.856
#> Benefit 1.095 -3.058 -0.906 1.542
ip_gpcm
#> <itempars> 4 items
#>   model:  gpcm (adjacent family; source: mirt)
#>   link:   logit
#>   metric: standardized latent variable
#> 
#>             a     b1     b2    b3
#> Comfort 0.865 -3.271 -2.882 1.533
#> Work    0.841 -2.034 -1.032 2.058
#> Future  2.204 -2.087 -0.979 0.835
#> Benefit 0.724 -2.900 -1.105 1.627
ip_cfa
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
```

The same discriminations and thresholds would be obtained from the
factor model had it been identified with a marker loading or with
effects coding, or estimated under the theta parameterization.

### Whole-item locations

[`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md)
computes the indices that exist for each model. For the graded response
model:

``` r

loc_grm <- item_locations(ip_grm)
loc_grm
#> <itemloc> whole-item locations of 4 items
#>   model:  grm (logit link)
#>   metric: standardized latent variable
#> 
#>         raykov_pusic li_mean li_median li_trimmed li_irf
#> Comfort       -1.631  -1.932    -2.534     -2.534 -2.309
#> Work          -0.268  -0.424    -0.735     -0.735 -0.574
#> Future        -0.713  -0.797    -0.965     -0.965 -0.921
#> Benefit       -0.758  -0.807    -0.906     -0.906 -0.853
```

Each index has its standard error. The data frame of the object holds
them with the confidence intervals.

``` r

print(head(as.data.frame(loc_grm), 8), digits = 3)
#>      item        index estimate    se  lower   upper
#> 1 Comfort raykov_pusic   -1.631 0.342 -2.301 -0.9606
#> 2    Work raykov_pusic   -0.268 0.121 -0.506 -0.0303
#> 3  Future raykov_pusic   -0.713 0.116 -0.941 -0.4849
#> 4 Benefit raykov_pusic   -0.758 0.170 -1.092 -0.4241
#> 5 Comfort      li_mean   -1.932 0.338 -2.595 -1.2692
#> 6    Work      li_mean   -0.424 0.111 -0.641 -0.2063
#> 7  Future      li_mean   -0.797 0.107 -1.007 -0.5872
#> 8 Benefit      li_mean   -0.807 0.155 -1.111 -0.5036
```

The indices coincide when the thresholds of an item are symmetric around
their mean, and they differ most for Comfort, whose third threshold is
far above the other two.
[`compare_locators()`](https://gempp.cl/itemloc/reference/compare_locators.md)
puts the indices side by side, with the range of the locations of each
item and the agreement between the orderings of the items that the
indices produce.

``` r

compare_locators(ip_grm)
#> <itemloc_comparison> whole-item locations of 4 items
#> 
#>         raykov_pusic li_mean li_median li_trimmed li_irf range
#> Comfort       -1.631  -1.932    -2.534     -2.534 -2.309 0.903
#> Work          -0.268  -0.424    -0.735     -0.735 -0.574 0.467
#> Future        -0.713  -0.797    -0.965     -0.965 -0.921 0.252
#> Benefit       -0.758  -0.807    -0.906     -0.906 -0.853 0.148
#> 
#> Agreement between the orderings (Kendall's tau-b):
#>              raykov_pusic li_mean li_median li_trimmed li_irf
#> raykov_pusic        1.000   1.000     0.667      0.667  0.667
#> li_mean             1.000   1.000     0.667      0.667  0.667
#> li_median           0.667   0.667     1.000      1.000  1.000
#> li_trimmed          0.667   0.667     1.000      1.000  1.000
#> li_irf              0.667   0.667     1.000      1.000  1.000
```

Future and Benefit are less than a tenth apart under every index, which
is less than the standard errors of their locations, and their order
changes with the index. An ordering of items should be read together
with the standard errors of the locations.

The index based on the expected score, `li_irf`, has the same definition
as the location of Ferrando (2009) for the linear model, the point where
the expected score is at the middle of the response format, so the four
models can be compared with it.

``` r

irf <- function(x) coef(item_locations(x, index = "li_irf", se = "none"))[, 1]
round(cbind(
  grm = irf(ip_grm),
  gpcm = irf(ip_gpcm),
  cfa = irf(ip_cfa),
  linear = coef(item_locations(ip_lin, se = "none"))[, "ferrando"]
), 3)
#>            grm   gpcm    cfa linear
#> Comfort -2.309 -2.143 -2.194 -2.479
#> Work    -0.574 -0.600 -0.594 -0.559
#> Future  -0.921 -0.914 -0.933 -0.886
#> Benefit -0.853 -0.906 -0.851 -0.918
```

The four models give the same picture: Comfort is by far the easiest
statement to agree with, and the other three are within half a standard
deviation of each other, with Work the highest.

### Category locations

The category parameters of the models are not comparable: a threshold is
the point where reaching a category has probability 1/2, and a step
parameter is the point where two adjacent categories are equally
probable.
[`category_locations()`](https://gempp.cl/itemloc/reference/category_locations.md)
computes four kinds of location for any model with ordered categories:
the parameter of the model, the point where two adjacent categories are
equally probable (`mode`), the point where reaching the category has
probability 1/2 (`median`), and the point where the expected score is
halfway between two adjacent scores (`mean`).

``` r

category_locations(ip_gpcm)
#> <itemloc> category locations of 4 items
#>   rows are item:category
#>   model:  gpcm (logit link)
#>   metric: standardized latent variable
#> 
#>           parameter   mode median   mean
#> Comfort:1    -3.271 -3.271 -3.729 -4.104
#> Comfort:2    -2.882 -2.882 -2.454 -2.143
#> Comfort:3     1.533  1.533  1.558  1.604
#> Work:1       -2.034 -2.034 -2.375 -2.705
#> Work:2       -1.032 -1.032 -0.781 -0.600
#> Work:3        2.058  2.058  2.140  2.270
#> Future:1     -2.087 -2.087 -2.122 -2.176
#> Future:2     -0.979 -0.979 -0.952 -0.914
#> Future:3      0.835  0.835  0.843  0.858
#> Benefit:1    -2.900 -2.900 -3.184 -3.505
#> Benefit:2    -1.105 -1.105 -0.990 -0.906
#> Benefit:3     1.627  1.627  1.792  2.018
```

In the generalized partial credit model the `mode` locations are the
step parameters, and the `median` locations are the Thurstonian
thresholds, which are found numerically and have their own standard
errors. The `median` locations exist for every model and are those to
compare across models.

``` r

med <- function(x) {
  coef(category_locations(x, type = "median", se = "none"))[, 1]
}
round(cbind(grm = med(ip_grm), gpcm = med(ip_gpcm), cfa = med(ip_cfa)), 3)
#>              grm   gpcm    cfa
#> Comfort:1 -4.669 -3.729 -4.334
#> Comfort:2 -2.534 -2.454 -2.550
#> Comfort:3  1.407  1.558  1.453
#> Work:1    -2.385 -2.375 -2.619
#> Work:2    -0.735 -0.781 -0.815
#> Work:3     1.849  2.140  2.052
#> Future:1  -2.282 -2.122 -2.319
#> Future:2  -0.965 -0.952 -0.996
#> Future:3   0.856  0.843  0.889
#> Benefit:1 -3.058 -3.184 -3.036
#> Benefit:2 -0.906 -0.990 -0.941
#> Benefit:3  1.542  1.792  1.593
```

Response-probability locations are computed for the three families of
polytomous models: with thresholds in closed form, and numerically for
adjacent-category models, such as the generalized partial credit model,
and for continuation-ratio models, such as the sequential model of Tutz
(1990).

``` r

rp_gpcm <- rp_locations(ip_gpcm, p = c(1/2, 2/3))
print(as.data.frame(rp_gpcm)[1:6, c("item", "category", "p", "estimate",
                                    "se")], digits = 3)
#>      item category     p estimate    se
#> 1 Comfort        1 0.500    -3.73 0.612
#> 2 Comfort        1 0.667    -3.15 0.515
#> 3 Comfort        2 0.500    -2.45 0.358
#> 4 Comfort        2 0.667    -1.85 0.270
#> 5 Comfort        3 0.500     1.56 0.279
#> 6 Comfort        3 0.667     2.35 0.418
```

### Item maps

By default each row of the map is an item, with its category locations
at `p = 1/2`, the Thurstonian thresholds, as open circles and one
whole-item location as a filled symbol, and the items are ordered by
location. The person estimates are the factor scores computed by
‘lavaan’.

``` r

scores <- as.numeric(lavaan::lavPredict(fit_cfa))
item_map(ip_cfa, persons = scores)
```

![Item map of the four science items with the histogram of the factor
scores above them.](itemloc_files/figure-html/map-points-1.png)

The `"regions"` template draws each item as a bar divided at its
category locations, and `category_labels` names the response options.

``` r

item_map(ip_cfa, persons = scores, template = "regions",
         category_labels = c("Strongly disagree", "Disagree", "Agree",
                             "Strongly agree"))
```

![Item map with one bar per item divided into the regions of the four
response options.](itemloc_files/figure-html/map-regions-1.png)

For every item, most respondents are located in the region in which the
median response is to agree.

The `"intervals"` template draws the whole-item locations with their
confidence intervals. More than one index can be requested.

``` r

item_map(ip_cfa, persons = "none", template = "intervals",
         index = c("raykov_pusic", "li_mean"))
```

![Item map with the confidence intervals of two whole-item locations for
each item.](itemloc_files/figure-html/map-intervals-1.png)

The linear factor model has no score categories, and its map shows the
location of Ferrando (2009) for each item.

``` r

item_map(ip_lin, persons = as.numeric(lavaan::lavPredict(fit_lin)))
```

![Item map of the four science items under the linear factor
model.](itemloc_files/figure-html/map-linear-1.png)

`palette` chooses among nine colour palettes. The default,
`"okabe_ito"`, remains legible under the common forms of colour-vision
deficiency, and `"grey"` is meant for print without colour.
`"brown_teal"` is a diverging palette, suited to a response format that
runs from disagreement to agreement, as the one of these items.

``` r

item_map(ip_cfa, persons = scores, template = "regions",
         palette = "brown_teal",
         category_labels = c("Strongly disagree", "Disagree", "Agree",
                             "Strongly agree"))
```

![Item map with one bar per item divided into regions, brown for the two
options of disagreement and teal for the two of
agreement.](itemloc_files/figure-html/map-palette-1.png)

Single colours are changed with `colours`, which also gives the regions
any set of colours. The result of
[`item_map()`](https://gempp.cl/itemloc/reference/item_map.md) is a
`ggplot` object, so titles, scales and theme can be changed with the
tools of ‘ggplot2’. Other arguments set the orientation, the elements
that are drawn, the probability of the category locations and the labels
of the items; see
[`?item_map`](https://gempp.cl/itemloc/reference/item_map.md).

## Parameters taken from publications

Published item parameters are enough to locate the items of an
instrument and to draw its map, without access to the data.

### Polytomous items of an educational assessment

Table 2 of Ali et al. (2015) reports the parameters of the generalized
partial credit model for items of the National Assessment of Educational
Progress, with the location indices that the authors computed. The first
four items, with four score categories, are typed here.

``` r

naep <- data.frame(
  item = paste0("item", 1:4),
  a  = c(0.600, 0.680, 0.620, 1.170),
  b1 = c(-0.490, -0.300, -0.390, 0.360),
  b2 = c(0.810, 0.900, -0.590, 1.210),
  b3 = c(1.770, 1.830, 0.230, 1.640)
)
ip_naep <- itempars("gpcm", naep)
round(coef(item_locations(ip_naep, se = "none")), 3)
#>       raykov_pusic li_mean li_median li_trimmed li_irf
#> item1        0.697   0.697      0.81       0.81  0.717
#> item2        0.810   0.810      0.90       0.90  0.827
#> item3       -0.250  -0.250     -0.39      -0.39 -0.290
#> item4        1.070   1.070      1.21       1.21  1.097
```

The table of Ali et al. prints, for these four items, 0.700, 0.810,
-0.250 and 1.070 for the mean; 0.810, 0.900, -0.390 and 1.210 for the
median and the trimmed mean; and 0.720, 0.830, -0.290 and 1.100 for the
index based on the expected score. The values computed from the
published parameters agree with them to the second decimal. The step
parameters of item 3 are not ordered; the category locations of the map
are the points where reaching each category has probability 1/2, which
are always ordered.

``` r

item_map(ip_naep, index = "li_irf")
```

![Item map of four NAEP items from published generalized partial credit
parameters.](itemloc_files/figure-html/map-naep-1.png)

No distribution of persons is drawn, because the mean and the variance
of the latent variable in the calibration were not given to
[`itempars()`](https://gempp.cl/itemloc/reference/itempars.md); see the
arguments `lv_mean` and `lv_var`.

### Personality items treated as continuous

Table 1 of Ferrando (2009) reports the intercepts and the loadings of a
linear factor model for seven impulsivity items answered by 1,042
undergraduate students on a line segment, with scores rescaled to run
from 0 to 1 and a standardized factor.

``` r

impulsivity <- data.frame(
  item = paste0("item", 1:7),
  nu = c(0.56, 0.62, 0.33, 0.29, 0.38, 0.43, 0.44),
  lambda = c(0.07, 0.08, 0.18, 0.09, 0.23, 0.14, 0.13),
  min = 0, max = 1
)
ip_imp <- itempars("linear", impulsivity, lv_mean = 0, lv_var = 1)
round(coef(item_locations(ip_imp, se = "none"))[, 1], 2)
#> item1 item2 item3 item4 item5 item6 item7 
#> -0.86 -1.50  0.94  2.33  0.52  0.50  0.46
```

The locations printed in that table are -0.80, -1.63, 0.96, 2.30, 0.53,
0.49 and 0.46. The differences come from the two decimals of the
published intercepts and loadings, which matter for loadings this small.
Because the mean and the variance of the factor are stated, the map
includes the distribution of the persons implied by the model.

``` r

item_map(ip_imp)
```

![Item map of seven impulsivity items from published linear factor model
parameters.](itemloc_files/figure-html/map-impulsivity-1.png)

Five of the seven items are located above the mean of the respondents,
and item 4 more than two standard deviations above it.

## Other sources

[`itempars()`](https://gempp.cl/itemloc/reference/itempars.md) accepts
dichotomous, cumulative, adjacent-category and continuation-ratio
models, factor models for ordinal indicators, the linear factor model,
the continuous response model and, with `model = "custom"`, any monotone
model for ordered categories given by its category probabilities; see
[`?itempars`](https://gempp.cl/itemloc/reference/itempars.md).

‘Mplus’ output is read after loading it with ‘MplusAutomation’:

``` r

out <- MplusAutomation::readModels("model.out")
ip_mplus <- as_itempars(out)
```

The standard errors need `OUTPUT: TECH1 TECH3;` in the ‘Mplus’ input;
see [`?as_itempars`](https://gempp.cl/itemloc/reference/as_itempars.md).

## References

Ali, U. S., Chang, H.-H., & Anderson, C. J. (2015). *Location indices
for ordinal polytomous items based on item response theory* (Research
Report No. RR-15-20). Educational Testing Service.
<https://doi.org/10.1002/ets2.12065>

Beretvas, S. N. (2004). Comparison of bookmark difficulty locations
under different item response models. *Applied Psychological
Measurement, 28*(1), 25-47. <https://doi.org/10.1177/0146621603259903>

Ferrando, P. J. (2009). Difficulty, discrimination, and information
indices in the linear factor analysis model for continuous item
responses. *Applied Psychological Measurement, 33*(1), 9-24.
<https://doi.org/10.1177/0146621608314608>

García-Pérez, M. A. (2017). An analysis of (dis)ordered categories,
thresholds, and crossings in difference and divide-by-total IRT models
for ordered responses. *The Spanish Journal of Psychology, 20*, Article
E10. <https://doi.org/10.1017/sjp.2017.11>

Huynh, H. (1998). On score locations of binary and partial credit items
and their applications to item mapping and criterion-referenced
interpretation. *Journal of Educational and Behavioral Statistics,
23*(1), 35-56. <https://doi.org/10.3102/10769986023001035>

Linacre, J. M. (2003). Estimating 50% cumulative probability
(Rasch-Thurstone) thresholds. *Rasch Measurement Transactions, 16*(4),
901. <https://www.rasch.org/rmt/rmt164e.htm>

Muraki, E. (1992). A generalized partial credit model: Application of an
EM algorithm. *Applied Psychological Measurement, 16*(2), 159-176.
<https://doi.org/10.1177/014662169201600206>

Raykov, T., & Pusic, M. (2023). Evaluation of polytomous item locations
in multicomponent measuring instruments: A note on a latent variable
modeling procedure. *Educational and Psychological Measurement, 83*(3),
630-641. <https://doi.org/10.1177/00131644211072829>

Samejima, F. (1969). *Estimation of latent ability using a response
pattern of graded scores* (Psychometrika Monograph No. 17). Psychometric
Society. <https://doi.org/10.1007/BF03372160>

Takane, Y., & de Leeuw, J. (1987). On the relationship between item
response theory and factor analysis of discretized variables.
*Psychometrika, 52*(3), 393-408. <https://doi.org/10.1007/BF02294363>

Thissen, D., & Steinberg, L. (1986). A taxonomy of item response models.
*Psychometrika, 51*(4), 567-577. <https://doi.org/10.1007/BF02295596>

Tutz, G. (1990). Sequential item response models with an ordered
response. *British Journal of Mathematical and Statistical Psychology,
43*, 39-55.

Wilson, M. (2005). *Constructing measures: An item response modeling
approach*. Lawrence Erlbaum Associates.
