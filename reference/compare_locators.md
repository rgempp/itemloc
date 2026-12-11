# Compare the whole-item locations of a set of items

`compare_locators()` puts side by side all the whole-item locations that
[`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md)
offers for a model, and measures how much the orderings of the items
that they produce agree.

## Usage

``` r
compare_locators(x)

# S3 method for class 'itemloc_comparison'
print(x, digits = 3, ...)
```

## Arguments

- x:

  An `itempars` object, from
  [`as_itempars()`](https://gempp.cl/itemloc/reference/as_itempars.md)
  or [`itempars()`](https://gempp.cl/itemloc/reference/itempars.md).

- digits:

  Number of decimals to print.

- ...:

  Ignored.

## Value

A data frame of class `itemloc_comparison` with one row per item: the
column `item`, one column per locator and the column `range`. The
attribute `"concordance"` holds the matrix of rank correlations between
the locators, or `NULL`. [`print()`](https://rdrr.io/r/base/print.html)
returns its argument invisibly.

## Details

The agreement between two locators is Kendall's rank correlation between
the locations that they give to the items (\\\tau_b\\, which allows for
ties): 1 when both order the items in the same way and -1 when the
orders are opposite. With fewer than two items, or for a model with a
single locator, there is nothing to compare and the agreement is not
computed.

The column `range` is, for each item, the difference between the highest
and the lowest of its locations: how far apart the locators place it.

The table holds estimates only. The differences between locators and the
order of the items should be read against the standard errors of the
locations, which
[`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md)
gives.

## See also

[`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md)
for the definition of each locator and for standard errors;
[`item_map()`](https://gempp.cl/itemloc/reference/item_map.md) to draw
the locations.

## Examples

``` r
pars <- data.frame(
  item = c("i1", "i2", "i3"),
  a = c(1.2, 0.8, 1.5),
  b1 = c(-1.0, -0.5, 0.2), b2 = c(0.0, 0.4, 0.9), b3 = c(1.1, 1.6, 1.4)
)
compare_locators(itempars("grm", pars))
#> <itemloc_comparison> whole-item locations of 3 items
#> 
#>    raykov_pusic li_mean li_median li_trimmed li_irf range
#> i1         0.05   0.033       0.0        0.0  0.029  0.05
#> i2         0.55   0.500       0.4        0.4  0.494  0.15
#> i3         0.80   0.833       0.9        0.9  0.838  0.10
#> 
#> Agreement between the orderings (Kendall's tau-b):
#>              raykov_pusic li_mean li_median li_trimmed li_irf
#> raykov_pusic            1       1         1          1      1
#> li_mean                 1       1         1          1      1
#> li_median               1       1         1          1      1
#> li_trimmed              1       1         1          1      1
#> li_irf                  1       1         1          1      1
```
