# itemloc: Item and Category Locations on the Latent Continuum

Locates items and score categories on the latent continuum from fitted
item response theory and factor-analytic models. The package is a
post-estimation tool: it reads parameter estimates and does not fit
models.

## Details

[`as_itempars()`](https://gempp.cl/itemloc/reference/as_itempars.md)
reads models fitted with 'lavaan' and 'mirt' and 'Mplus' output, and
[`itempars()`](https://gempp.cl/itemloc/reference/itempars.md) takes
parameters supplied by the user.
[`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md),
[`rp_locations()`](https://gempp.cl/itemloc/reference/rp_locations.md)
and
[`category_locations()`](https://gempp.cl/itemloc/reference/category_locations.md)
compute whole-item, response-probability and category locations.
[`compare_locators()`](https://gempp.cl/itemloc/reference/compare_locators.md)
puts the whole-item locations side by side and
[`item_map()`](https://gempp.cl/itemloc/reference/item_map.md) draws the
items along the latent continuum.

Every location is reported with a standard error and a confidence
interval, obtained by the delta method from the covariance matrix of the
item parameters; see the section on standard errors of
[`item_locations()`](https://gempp.cl/itemloc/reference/item_locations.md).

## See also

Useful links:

- <https://github.com/rgempp/itemloc>

- <https://gempp.cl/itemloc/>

- Report bugs at <https://github.com/rgempp/itemloc/issues>

## Author

**Maintainer**: René Gempp <rene.gempp@udp.cl>
([ORCID](https://orcid.org/0000-0002-0427-6894)) \[copyright holder\]

Authors:

- René Gempp <rene.gempp@udp.cl>
  ([ORCID](https://orcid.org/0000-0002-0427-6894)) \[copyright holder\]
