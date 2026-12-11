
<!-- README.md is generated from README.Rmd. Please edit that file. -->

# itemloc <img src="man/figures/logo.png" align="right" height="139" alt="itemloc logo" />

<!-- badges: start -->

[![R-CMD-check](https://github.com/rgempp/itemloc/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/rgempp/itemloc/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/rgempp/itemloc/branch/main/graph/badge.svg)](https://app.codecov.io/gh/rgempp/itemloc?branch=main)
[![CRAN
status](https://www.r-pkg.org/badges/version/itemloc)](https://CRAN.R-project.org/package=itemloc)
[![Lifecycle: stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
<!-- badges: end -->

The goal of `itemloc` is to locate items and their score categories on
the latent trait continuum, and to draw the item map, from models that
have already been fitted. It is a post-estimation tool: it reads the
parameters of item response and factor-analytic models and estimates no
model itself. It was created and is maintained by [René
Gempp](https://gempp.cl/). The documentation and the vignette are on the
package website, <https://gempp.cl/itemloc/>.

The location of a dichotomous item is its difficulty. `itemloc` extends
the idea in three directions: to polytomous items, with the whole-item
location indices of Ali, Chang and Anderson (2015) and of Raykov and
Pusic (2023); to factor-analytic models, for ordinal indicators and,
following Ferrando (2009), for items treated as continuous; and to any
response probability, such as the RP67 locations of item mapping (Huynh,
1998). Every location refers to the standardized latent variable. Every
location, RP locations included, is also reported with a delta-method
standard error and a confidence interval when the covariance matrix of
the parameters is available.

Parameters are read from models fitted with ‘lavaan’ or ‘mirt’, from
‘Mplus’ output, or from a table typed by the user, for example with the
estimates of a publication.

## Installation

You can install the development version of `itemloc` from
[GitHub](https://github.com/rgempp/itemloc) with:

``` r
# Development installation
pak::pak("rgempp/itemloc")
# or
remotes::install_github("rgempp/itemloc", build_vignettes = TRUE)
```

Once on CRAN:

``` r
install.packages("itemloc")
```

## Example

The `science` data have four statements about science and technology
with four response options. A factor model for ordinal indicators is
fitted with ‘lavaan’, its parameters are read, and the items are
located.

``` r
library(itemloc)

fit <- lavaan::cfa("attitude =~ Comfort + Work + Future + Benefit",
                   data = science, ordered = TRUE, std.lv = TRUE)
pars <- as_itempars(fit)
item_locations(pars)
#> <itemloc> whole-item locations of 4 items
#>   model:  cfa_delta (probit link)
#>   metric: standardized latent variable
#> 
#>         raykov_pusic li_mean li_median li_trimmed li_irf
#> Comfort       -1.441  -1.811    -2.550     -2.550 -2.194
#> Work          -0.284  -0.461    -0.815     -0.815 -0.594
#> Future        -0.715  -0.809    -0.996     -0.996 -0.933
#> Benefit       -0.722  -0.795    -0.941     -0.941 -0.851
```

The item map shows the regions of the response options along the latent
continuum, the whole-item location of each item and the distribution of
the respondents.

``` r
item_map(pars, persons = as.numeric(lavaan::lavPredict(fit)),
         template = "regions",
         category_labels = c("Strongly disagree", "Disagree", "Agree",
                             "Strongly agree"))
```

<img src="man/figures/README-map-1.png" alt="Item map of the four science items: one bar per item divided into the regions of the four response options, with the distribution of the respondents above." width="100%" />

Other functions give the locations of the score categories
(`category_locations()`), the locations at a response probability
(`rp_locations()`) and the comparison of the indices
(`compare_locators()`). The
[vignette](https://gempp.cl/itemloc/articles/itemloc.html) goes through
dichotomous and polytomous items, four models for the same data and
parameters taken from publications.

## Citation

If you use `itemloc` in published work, please cite it as:

> Gempp, R. (2026). *itemloc: Item and Category Locations on the Latent
> Continuum*. R package version 0.1.0. <https://gempp.cl/itemloc/>

## References

Ali, U. S., Chang, H.-H., & Anderson, C. J. (2015). *Location indices
for ordinal polytomous items based on item response theory* (Research
Report No. RR-15-20). Educational Testing Service.
<https://doi.org/10.1002/ets2.12065>

Ferrando, P. J. (2009). Difficulty, discrimination, and information
indices in the linear factor analysis model for continuous item
responses. *Applied Psychological Measurement*, *33*(1), 9–24.
<https://doi.org/10.1177/0146621608314608>

Huynh, H. (1998). On score locations of binary and partial credit items
and their applications to item mapping and criterion-referenced
interpretation. *Journal of Educational and Behavioral Statistics*,
*23*(1), 35–56. <https://doi.org/10.3102/10769986023001035>

Raykov, T., & Pusic, M. (2023). Evaluation of polytomous item locations
in multicomponent measuring instruments: A note on a latent variable
modeling procedure. *Educational and Psychological Measurement*,
*83*(3), 630–641. <https://doi.org/10.1177/00131644211072829>
