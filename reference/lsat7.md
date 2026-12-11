# Law School Admission Test, section 7: five dichotomous items

Responses of 1000 examinees to five items of section 7 of the Law School
Admission Test, scored as incorrect or correct. The 'mirt' package
(Chalmers, 2012) distributes the data as `LSAT7`, a table of the 32
response patterns with their frequencies, and attributes them to Bock
and Lieberman (1970). Here the table is expanded to one row per
examinee.

## Usage

``` r
lsat7
```

## Format

A data frame with 1000 rows and 5 integer variables, `item1` to `item5`,
scored 0 (incorrect) and 1 (correct); they are `Item.1` to `Item.5` of
the `LSAT7` data of 'mirt'. The rows follow the order of the response
patterns of that table, not the order of the examinees. There are no
missing responses.

## Source

The `LSAT7` data of the 'mirt' package, version 1.41, distributed under
the GNU General Public License. The script that builds the data set is
in the `data-raw` directory of the source repository of the package.

## Details

The data are the example of dichotomous items of the package. For a
dichotomous item the whole-item locations of
[`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md)
coincide with the difficulty of the item, so that the locations of
interest are the response-probability locations of
[`rp_locations()`](https://gempp.cl/itemloc/reference/rp_locations.md).

## References

Bock, R. D., & Lieberman, M. (1970). Fitting a response model for *n*
dichotomously scored items. *Psychometrika, 35*(2), 179-197.
[doi:10.1007/BF02291262](https://doi.org/10.1007/BF02291262)

Chalmers, R. P. (2012). mirt: A multidimensional item response theory
package for the R environment. *Journal of Statistical Software, 48*(6),
1-29. [doi:10.18637/jss.v048.i06](https://doi.org/10.18637/jss.v048.i06)

## See also

[science](https://gempp.cl/itemloc/reference/science.md) for polytomous
items.

## Examples

``` r
colMeans(lsat7)
#> item1 item2 item3 item4 item5 
#> 0.828 0.658 0.772 0.606 0.843 

# a two-parameter logistic model, and where a correct response has
# probability 1/2 and 2/3
fit <- mirt::mirt(lsat7, 1, itemtype = "2PL", SE = TRUE, verbose = FALSE)
ip <- as_itempars(fit)
as.data.frame(rp_locations(ip, p = c(1/2, 2/3)))
#>     item category         p      event side   estimate         se       lower
#> 1  item1        1 0.5000000 cumulative <NA> -1.8787456 0.26382653 -2.39583607
#> 2  item1        1 0.6666667 cumulative <NA> -1.1771266 0.15375967 -1.47849002
#> 3  item2        1 0.5000000 cumulative <NA> -0.7475160 0.10925739 -0.96165658
#> 4  item2        1 0.6666667 cumulative <NA> -0.1062384 0.07841791 -0.25993468
#> 5  item3        1 0.5000000 cumulative <NA> -1.0576962 0.11539756 -1.28387121
#> 6  item3        1 0.6666667 cumulative <NA> -0.6513490 0.06618028 -0.78105999
#> 7  item4        1 0.5000000 cumulative <NA> -0.6351358 0.13008028 -0.89008850
#> 8  item4        1 0.6666667 cumulative <NA>  0.2707195 0.11830650  0.03884302
#> 9  item5        1 0.5000000 cumulative <NA> -2.5204102 0.44615651 -3.39486093
#> 10 item5        1 0.6666667 cumulative <NA> -1.5783756 0.26635558 -2.10042293
#>          upper
#> 1  -1.36165505
#> 2  -0.87576320
#> 3  -0.53337548
#> 4   0.04745788
#> 5  -0.83152110
#> 6  -0.52163806
#> 7  -0.38018317
#> 8   0.50259597
#> 9  -1.64595955
#> 10 -1.05632824
```
