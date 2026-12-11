#' itemloc: Item and Category Locations on the Latent Continuum
#'
#' Locates items and score categories on the latent continuum from fitted
#' item response theory and factor-analytic models. The package is a
#' post-estimation tool: it reads parameter estimates and does not fit models.
#'
#' [as_itempars()] reads models fitted with 'lavaan' and 'mirt' and 'Mplus'
#' output, and [itempars()] takes parameters supplied by the user.
#' [item_locations()], [rp_locations()] and [category_locations()] compute
#' whole-item, response-probability and category locations.
#' [compare_locators()] puts the whole-item locations side by side and
#' [item_map()] draws the items along the latent continuum.
#'
#' Every location is reported with a standard error and a confidence interval,
#' obtained by the delta method from the covariance matrix of the item
#' parameters; see the section on standard errors of [item_locations()].
#'
#' @importFrom stats coef
#' @importFrom ggplot2 .data
#' @keywords internal
"_PACKAGE"
