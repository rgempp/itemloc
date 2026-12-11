# Attitudes to science and technology: four polytomous items

Responses of 392 people to four items on attitudes to science and
technology, each with four ordered response options. The items belong to
the section on perceptions of science and technology of the
Euro-barometer 38.1 survey of November 1992 (Reif & Melich, 2015);
according to the documentation of the 'ltm' package (Rizopoulos, 2006),
where the data set has seven items, the respondents are a sample from
Great Britain. The four items kept here are those that the 'mirt'
package (Chalmers, 2012) distributes as `Science`.

## Usage

``` r
science
```

## Format

A data frame with 392 rows and 4 integer variables, scored 1 (strongly
disagree), 2 (disagree to some extent), 3 (agree to some extent) and 4
(strongly agree). All four statements are favourable to science and
technology:

- Comfort:

  their contribution to a healthier, easier and more comfortable life.

- Work:

  whether new technology will make work more interesting.

- Future:

  the opportunities that they open for future generations.

- Benefit:

  whether the benefits of science outweigh its harmful effects.

The wording of the statements is in the documentation of the `Science`
data of 'ltm'. There are no missing responses.

## Source

The `Science` data of the 'mirt' package, version 1.41, which took them
from the 'ltm' package; both packages are distributed under the GNU
General Public License. The script that builds the data set is in the
`data-raw` directory of the source repository of the package.

## Details

The data are the example of ordered polytomous items of the package:
they can be analysed with a factor model for ordinal indicators or with
a polytomous item response model, and the items and their score
categories located afterwards.

## References

Chalmers, R. P. (2012). mirt: A multidimensional item response theory
package for the R environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

Reif, K., & Melich, A. (2015). *Euro-barometer 38.1: Consumer protection
and perceptions of science and technology, November 1992* (ICPSR 6045;
Version V2) \[Data set\]. Inter-university Consortium for Political and
Social Research.
[doi:10.3886/ICPSR06045.v2](https://doi.org/10.3886/ICPSR06045.v2)

Rizopoulos, D. (2006). ltm: An R package for latent variable modeling
and item response theory analyses. *Journal of Statistical Software,
17*(5), 1-25.
[doi:10.18637/jss.v017.i05](https://doi.org/10.18637/jss.v017.i05)

## See also

[lsat7](https://gempp.cl/itemloc/reference/lsat7.md) for dichotomous
items.

## Examples

``` r
sapply(science, table)
#>   Comfort Work Future Benefit
#> 1       5   33     14      21
#> 2      32   98     72     100
#> 3     266  206    210     193
#> 4      89   55     96      78

# a factor model for ordinal indicators, and the locations of its items
fit <- lavaan::cfa("attitude =~ Comfort + Work + Future + Benefit",
                   data = science, ordered = TRUE, std.lv = TRUE)
ip <- as_itempars(fit)
item_locations(ip, index = c("raykov_pusic", "li_mean"))
#> <itemloc> whole-item locations of 4 items
#>   model:  cfa_delta (probit link)
#>   metric: standardized latent variable
#> 
#>         raykov_pusic li_mean
#> Comfort       -1.441  -1.811
#> Work          -0.284  -0.461
#> Future        -0.715  -0.809
#> Benefit       -0.722  -0.795
item_map(ip)
```
