#' Attitudes to science and technology: four polytomous items
#'
#' Responses of 392 people to four items on attitudes to science and
#' technology, each with four ordered response options. The items belong to
#' the section on perceptions of science and technology of the Euro-barometer
#' 38.1 survey of November 1992 (Reif & Melich, 2015); according to the
#' documentation of the 'ltm' package (Rizopoulos, 2006), where the data set
#' has seven items, the respondents are a sample from Great Britain. The four
#' items kept here are those that the 'mirt' package (Chalmers, 2012)
#' distributes as `Science`.
#'
#' The data are the example of ordered polytomous items of the package: they
#' can be analysed with a factor model for ordinal indicators or with a
#' polytomous item response model, and the items and their score categories
#' located afterwards.
#'
#' @format A data frame with 392 rows and 4 integer variables, scored 1
#'   (strongly disagree), 2 (disagree to some extent), 3 (agree to some
#'   extent) and 4 (strongly agree). All four statements are favourable to
#'   science and technology:
#' \describe{
#'   \item{Comfort}{their contribution to a healthier, easier and more
#'     comfortable life.}
#'   \item{Work}{whether new technology will make work more interesting.}
#'   \item{Future}{the opportunities that they open for future generations.}
#'   \item{Benefit}{whether the benefits of science outweigh its harmful
#'     effects.}
#' }
#'   The wording of the statements is in the documentation of the `Science`
#'   data of 'ltm'. There are no missing responses.
#'
#' @source The `Science` data of the 'mirt' package, version 1.41, which took
#'   them from the 'ltm' package; both packages are distributed under the GNU
#'   General Public License. The script that builds the data set is in the
#'   `data-raw` directory of the source repository of the package.
#'
#' @references
#' Chalmers, R. P. (2012). mirt: A multidimensional item response theory
#' package for the R environment. *Journal of Statistical Software, 48*(6),
#' 1-29. \doi{10.18637/jss.v048.i06}
#'
#' Reif, K., & Melich, A. (2015). *Euro-barometer 38.1: Consumer protection
#' and perceptions of science and technology, November 1992* (ICPSR 6045;
#' Version V2) \[Data set\]. Inter-university Consortium for Political and
#' Social Research. \doi{10.3886/ICPSR06045.v2}
#'
#' Rizopoulos, D. (2006). ltm: An R package for latent variable modeling and
#' item response theory analyses. *Journal of Statistical Software, 17*(5),
#' 1-25. \doi{10.18637/jss.v017.i05}
#'
#' @seealso [lsat7] for dichotomous items.
#'
#' @examples
#' sapply(science, table)
#'
#' @examplesIf requireNamespace("lavaan", quietly = TRUE)
#' # a factor model for ordinal indicators, and the locations of its items
#' fit <- lavaan::cfa("attitude =~ Comfort + Work + Future + Benefit",
#'                    data = science, ordered = TRUE, std.lv = TRUE)
#' ip <- as_itempars(fit)
#' item_locations(ip, index = c("raykov_pusic", "li_mean"))
#' item_map(ip)
"science"

#' Law School Admission Test, section 7: five dichotomous items
#'
#' Responses of 1000 examinees to five items of section 7 of the Law School
#' Admission Test, scored as incorrect or correct. The 'mirt' package
#' (Chalmers, 2012) distributes the data as `LSAT7`, a table of the 32
#' response patterns with their frequencies, and attributes them to Bock and
#' Lieberman (1970). Here the table is expanded to one row per examinee.
#'
#' The data are the example of dichotomous items of the package. For a
#' dichotomous item the whole-item locations of [item_locations()] coincide
#' with the difficulty of the item, so that the locations of interest are the
#' response-probability locations of [rp_locations()].
#'
#' @format A data frame with 1000 rows and 5 integer variables, `item1` to
#'   `item5`, scored 0 (incorrect) and 1 (correct); they are `Item.1` to
#'   `Item.5` of the `LSAT7` data of 'mirt'. The rows follow the order of the
#'   response patterns of that table, not the order of the examinees. There
#'   are no missing responses.
#'
#' @source The `LSAT7` data of the 'mirt' package, version 1.41, distributed
#'   under the GNU General Public License. The script that builds the data
#'   set is in the `data-raw` directory of the source repository of the
#'   package.
#'
#' @references
#' Bock, R. D., & Lieberman, M. (1970). Fitting a response model for *n*
#' dichotomously scored items. *Psychometrika, 35*(2), 179-197.
#' \doi{10.1007/BF02291262}
#'
#' Chalmers, R. P. (2012). mirt: A multidimensional item response theory
#' package for the R environment. *Journal of Statistical Software, 48*(6),
#' 1-29. \doi{10.18637/jss.v048.i06}
#'
#' @seealso [science] for polytomous items.
#'
#' @examples
#' colMeans(lsat7)
#'
#' @examplesIf requireNamespace("mirt", quietly = TRUE)
#' # a two-parameter logistic model, and where a correct response has
#' # probability 1/2 and 2/3
#' fit <- mirt::mirt(lsat7, 1, itemtype = "2PL", SE = TRUE, verbose = FALSE)
#' ip <- as_itempars(fit)
#' as.data.frame(rp_locations(ip, p = c(1/2, 2/3)))
"lsat7"
