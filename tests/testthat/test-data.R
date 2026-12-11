# The two example data sets: their shape and their margins, which are those
# of the copies in 'mirt' from which data-raw/datasets.R builds them.

test_that("science has four items with four ordered options", {
  expect_s3_class(science, "data.frame")
  expect_identical(dim(science), c(392L, 4L))
  expect_identical(names(science), c("Comfort", "Work", "Future", "Benefit"))
  expect_true(all(vapply(science, is.integer, logical(1))))
  expect_false(anyNA(science))
  counts <- vapply(science, function(v) tabulate(v, nbins = 4L), integer(4))
  expect_identical(unname(counts[, "Comfort"]), c(5L, 32L, 266L, 89L))
  expect_identical(unname(counts[, "Work"]), c(33L, 98L, 206L, 55L))
  expect_identical(unname(counts[, "Future"]), c(14L, 72L, 210L, 96L))
  expect_identical(unname(counts[, "Benefit"]), c(21L, 100L, 193L, 78L))
})

test_that("lsat7 has five dichotomous items", {
  expect_s3_class(lsat7, "data.frame")
  expect_identical(dim(lsat7), c(1000L, 5L))
  expect_identical(names(lsat7), paste0("item", 1:5))
  expect_true(all(vapply(lsat7, is.integer, logical(1))))
  expect_true(all(unlist(lsat7) %in% 0:1))
  expect_identical(unname(vapply(lsat7, sum, integer(1))),
                   c(828L, 658L, 772L, 606L, 843L))
  expect_identical(as.integer(table(rowSums(lsat7))),
                   c(12L, 40L, 114L, 205L, 321L, 308L))
})

test_that("the data sets are those of mirt", {
  skip_if_not_installed("mirt")
  expect_equal(science, mirt::Science, ignore_attr = TRUE)
  expanded <- mirt::expand.table(mirt::LSAT7)
  expect_equal(unname(as.matrix(lsat7)), unname(as.matrix(expanded)))
})

test_that("a model fitted to each data set can be read and located", {
  skip_if_not_installed("lavaan")
  fit <- lavaan::cfa("attitude =~ Comfort + Work + Future + Benefit",
                     data = science, ordered = TRUE, std.lv = TRUE)
  ip <- as_itempars(fit)
  expect_identical(ip$items$item, names(science))
  loc <- coef(item_locations(ip, se = "none"))
  expect_identical(dim(loc), c(4L, 5L))
  expect_true(all(is.finite(loc)))

  fit2 <- lavaan::cfa("ability =~ item1 + item2 + item3 + item4 + item5",
                      data = lsat7, ordered = TRUE, std.lv = TRUE)
  ip2 <- as_itempars(fit2)
  loc2 <- coef(item_locations(ip2, se = "none"))
  # one threshold per item: every whole-item location is the threshold
  expect_equal(unname(loc2[, "raykov_pusic"]), unname(loc2[, "li_mean"]))
  rp <- as.data.frame(rp_locations(ip2, p = 1 / 2))
  expect_equal(rp$estimate, unname(loc2[, "raykov_pusic"]))
})
