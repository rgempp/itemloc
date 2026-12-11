grm_table <- function() {
  data.frame(
    item = c("i1", "i2", "i3"),
    a = c(1.2, 0.8, 2),
    b1 = c(-1.5, -0.5, 0.3),
    b2 = c(0, 0.4, NA),
    b3 = c(1.1, NA, NA)
  )
}

test_that("itempars() stores graded response parameters", {
  ip <- itempars("grm", grm_table())
  expect_s3_class(ip, "itempars")
  expect_equal(ip$items$item, c("i1", "i2", "i3"))
  expect_equal(ip$items$ncat, c(4L, 3L, 2L))
  cf <- coef(ip)
  expect_equal(unname(cf[, "a"]), c(1.2, 0.8, 2))
  expect_equal(unname(cf["i1", c("b1", "b2", "b3")]), c(-1.5, 0, 1.1))
  expect_true(is.na(cf["i3", "b2"]))
  df <- as.data.frame(ip)
  expect_named(df, c("item", "factor", "ncat", "a", "b1", "b2", "b3"))
})

test_that("itempars() accepts a matrix with row names, as returned by mirt", {
  m <- matrix(c(1.2, 0.8, -1, -0.5, 0.2, 0.9), nrow = 2,
              dimnames = list(c("x", "y"), c("a", "b1", "b2")))
  ip <- itempars("grm", m)
  expect_equal(rownames(coef(ip)), c("x", "y"))
  expect_equal(unname(coef(ip)["y", ]), c(0.8, -0.5, 0.9))
})

test_that("parameters are re-expressed for the standardized latent variable", {
  ip <- itempars("grm", grm_table(), lv_mean = 0.5, lv_var = 4)
  cf <- coef(ip)
  expect_equal(unname(cf[, "a"]), c(1.2, 0.8, 2) * 2)
  expect_equal(unname(cf["i1", c("b1", "b2", "b3")]),
               (c(-1.5, 0, 1.1) - 0.5) / 2)
  # the response probabilities are unchanged: a (theta - b) is invariant
  theta_native <- 1.3
  theta_std <- (theta_native - 0.5) / 2
  expect_equal(cf["i1", "a"] * (theta_std - cf["i1", "b1"]),
               1.2 * (theta_native - (-1.5)))
})

test_that("itempars() rejects what it cannot read", {
  expect_error(itempars("foo", grm_table()), "must be one of")
  expect_error(itempars("crm", grm_table()), "column for the loading")
  expect_error(itempars("linear", grm_table()), "column for the loading")
  expect_error(itempars("linear", grm_table(), form = "steps"),
               "`form` is not used")
  expect_error(itempars("grm", grm_table(), prob = function(theta) 1),
               "only used by model")
  expect_error(itempars("grm", grm_table(), vcov = diag(3)),
               "unique parameter names")
  expect_error(itempars("grm", grm_table()[, c("item", "b1")]),
               "discrimination column")
  expect_error(itempars("grm", grm_table()[, c("item", "a")]),
               "category columns")
  bad <- grm_table()
  bad$b2[1] <- -2
  expect_error(itempars("grm", bad), "must be ordered")
  expect_error(itempars("gpcm", grm_table(), link = "probit"),
               "only defined with the logit link")
  expect_error(itempars("2pl", grm_table()), "single threshold")
  bad <- grm_table()
  bad$b1[2] <- NA
  expect_error(itempars("grm", bad), "last columns")
  bad <- grm_table()
  bad$a[1] <- 0
  expect_error(itempars("grm", bad), "non-zero discrimination")
  bad <- grm_table()
  bad$item[2] <- "i1"
  expect_error(itempars("grm", bad), "unique")
  expect_error(itempars("grm", grm_table(), lv_var = 0), "positive")
  expect_error(itempars("grm", grm_table(), D = -1), "positive")
})

test_that("print methods run and return their argument", {
  ip <- itempars("grm", grm_table(), D = 1.702)
  expect_output(out <- print(ip), "itempars")
  expect_identical(out, ip)
  loc <- item_locations(ip)
  expect_output(out <- print(loc), "itemloc")
  expect_identical(out, loc)
})

test_that("as_itempars() passes a table of parameters to itempars()", {
  pars <- data.frame(item = c("i", "j"), a = c(1.2, 0.8), b1 = c(-1, -0.5),
                     b2 = c(0.3, 0.9))
  expect_equal(as_itempars(pars, model = "grm"), itempars("grm", pars))
  m <- as.matrix(pars[, -1])
  rownames(m) <- pars$item
  expect_equal(coef(as_itempars(m, model = "gpcm", D = 1.7)),
               coef(itempars("gpcm", m, D = 1.7)))
  expect_error(as_itempars(pars), "`model` is needed")
  expect_error(as_itempars(pars, family = "crm", model = "grm"),
               "`family` is not used")
  expect_error(as_itempars(1:3), "No `as_itempars\\(\\)` method")
})
