# Plot methods

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
`autoplot()` draw the item map of an `itempars` or an `itemloc` object;
see [`item_map()`](https://gempp.cl/itemloc/reference/item_map.md),
which receives the arguments in `...`.

## Usage

``` r
# S3 method for class 'itempars'
plot(x, ...)

# S3 method for class 'itemloc'
plot(x, ...)

# S3 method for class 'itempars'
autoplot(object, ...)

# S3 method for class 'itemloc'
autoplot(object, ...)
```

## Arguments

- x, object:

  An `itempars` or an `itemloc` object.

- ...:

  Arguments of
  [`item_map()`](https://gempp.cl/itemloc/reference/item_map.md).

## Value

`autoplot()` returns the `ggplot` object;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) prints it and
returns it invisibly.

## Examples

``` r
pars <- data.frame(
  item = c("i1", "i2"),
  a = c(1.2, 0.8),
  b1 = c(-1.5, -0.5), b2 = c(0, 0.4), b3 = c(1.1, 2.3)
)
ip <- itempars("grm", pars)
plot(ip)

plot(rp_locations(ip, p = 2/3, se = "none"))

ggplot2::autoplot(ip, template = "regions")
```
