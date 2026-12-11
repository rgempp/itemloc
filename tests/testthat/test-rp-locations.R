grm3 <- function(...) {
  itempars("grm", data.frame(item = c("u", "v"), a = c(1.2, 0.7),
                             b1 = c(-1.5, -0.4), b2 = c(0.1, 0.6),
                             b3 = c(1.3, 2.2)), ...)
}

test_that("cumulative models have the closed form b_k + F^-1(p) / a", {
  loc <- as.data.frame(rp_locations(grm3(), p = 0.8))
  expect_named(loc, c("item", "category", "p", "event", "side", "estimate",
                      "se", "lower", "upper"))
  expect_equal(nrow(loc), 6L)
  a <- rep(c(1.2, 0.7), each = 3)
  b <- c(-1.5, 0.1, 1.3, -0.4, 0.6, 2.2)
  expect_equal(loc$estimate, b + qlogis(0.8) / a)

  loc <- as.data.frame(rp_locations(grm3(link = "probit"), p = 0.8))
  expect_equal(loc$estimate, b + qnorm(0.8) / a)
  loc <- as.data.frame(rp_locations(grm3(D = 1.702), p = 0.8))
  expect_equal(loc$estimate, b + qlogis(0.8) / (1.702 * a))
})

test_that("p = 1/2 gives the thresholds and the default is two thirds", {
  half <- as.data.frame(rp_locations(grm3(), p = 1 / 2))
  expect_equal(half$estimate, c(-1.5, 0.1, 1.3, -0.4, 0.6, 2.2))
  default <- as.data.frame(rp_locations(grm3()))
  expect_equal(unique(default$p), 2 / 3)
  expect_equal(default$estimate[1], -1.5 + log(2) / 1.2)
})

test_that("a vector of probabilities gives one location per probability", {
  rp <- rp_locations(grm3(), p = c(1 / 2, 2 / 3, 4 / 5))
  expect_equal(nrow(as.data.frame(rp)), 18L)
  wide <- as.data.frame(rp, format = "wide")
  expect_named(wide, c("item", "category", "side", "p0.500", "p0.667",
                       "p0.800"))
  expect_equal(nrow(wide), 6L)
  expect_true(all(wide$p0.500 < wide$p0.667 & wide$p0.667 < wide$p0.800))
  expect_equal(dim(coef(rp)), c(6L, 3L))
  expect_output(print(rp), "response-probability locations")
})

test_that("the 1PL location is b + ln[p / (1 - p)] (Beretvas, 2004, Equation A4)", {
  rasch <- itempars("1pl", data.frame(item = c("x", "y"), b = c(-0.4, 1.1)))
  for (p in c(1 / 2, 2 / 3, 4 / 5)) {
    expect_equal(as.data.frame(rp_locations(rasch, p = p))$estimate,
                 c(-0.4, 1.1) + log(p / (1 - p)))
  }
})

test_that("with guessing removed the 3PL location is b + ln 2 / (D a) (Huynh, 1998)", {
  # the location of maximum information of the correct response does not
  # depend on the lower asymptote
  for (c0 in c(0, 0.15, 0.3)) {
    mc <- itempars("3pl", data.frame(a = 1.3, b = 0.4, c = c0), D = 1.7)
    th <- as.data.frame(rp_locations(mc))$estimate
    expect_equal(th, 0.4 + log(2) / (1.7 * 1.3))
    # the observed probability at that point is (c + 2) / 3
    expect_equal(unname(.item_probs(mc, th)[[1]][1, 2]), (c0 + 2) / 3)
  }
})

test_that("guessing = \"raw\" applies p to the observed probability", {
  mc <- itempars("3pl", data.frame(a = 1.3, b = 0.4, c = 0.2))
  th <- as.data.frame(rp_locations(mc, guessing = "raw"))$estimate
  expect_equal(th, 0.4 + log((2 / 3 - 0.2) / (1 / 3)) / 1.3)
  expect_equal(unname(.item_probs(mc, th)[[1]][1, 2]), 2 / 3)
  expect_lt(th, as.data.frame(rp_locations(mc))$estimate)
  # no solution when p does not exceed the lower asymptote
  expect_warning(out <- rp_locations(mc, p = c(0.15, 0.5), guessing = "raw"),
                 "no solution")
  expect_equal(is.na(as.data.frame(out)$estimate), c(TRUE, FALSE))
  # without guessing both options coincide
  two <- itempars("2pl", data.frame(a = 1.3, b = 0.4))
  expect_equal(as.data.frame(rp_locations(two, guessing = "raw"))$estimate,
               as.data.frame(rp_locations(two))$estimate)
})

test_that("a three-category GPCM item has the closed form of Beretvas (2004, Appendix C)", {
  # With Y = exp(D a theta), u = exp(D a b_1) and v = exp(D a b_2),
  # P(X >= 1) = x gives Y^2 + v Y - u v x / (1 - x) = 0, and
  # P(X >= 2) = x gives (1 - x) Y^2 - x v Y - x u v = 0. For x = 2/3 the first
  # is Equation C of the appendix, Y^2 + v Y - 2 u v = 0.
  a <- 0.9
  b <- c(-0.3, 0.8)
  D <- 1.7
  item <- itempars("gpcm", data.frame(a = a, b1 = b[1], b2 = b[2]), D = D)
  u <- exp(D * a * b[1])
  v <- exp(D * a * b[2])
  for (x in c(1 / 2, 2 / 3, 4 / 5)) {
    y1 <- (-v + sqrt(v^2 + 4 * u * v * x / (1 - x))) / 2
    y2 <- (x * v + sqrt(x^2 * v^2 + 4 * (1 - x) * x * u * v)) / (2 * (1 - x))
    expect_equal(as.data.frame(rp_locations(item, p = x))$estimate,
                 log(c(y1, y2)) / (D * a), tolerance = 1e-9)
  }
})

test_that("numerical locations solve P(X >= k) = p in every family", {
  pars <- data.frame(item = c("u", "v"), a = c(0.8, 1.5),
                     b1 = c(-1.2, 0.3), b2 = c(-0.9, 0.1), b3 = c(1.4, 1.0))
  for (model in c("pcm", "gpcm", "sequential")) {
    ip <- itempars(model, pars)
    cp <- coef(ip)
    for (p in c(0.25, 2 / 3, 0.9)) {
      loc <- as.data.frame(rp_locations(ip, p = p))
      for (r in seq_len(nrow(loc))) {
        probs <- .item_probs(ip, loc$estimate[r])[[loc$item[r]]][1, ]
        reached <- sum(probs[(loc$category[r] + 1):4])
        expect_equal(reached, p, tolerance = 1e-9, info = model)
      }
    }
  }
})

test_that("locations increase with the category and with p", {
  pars <- data.frame(a = 1.1, b1 = 0.6, b2 = -0.4, b3 = 0.2)  # disordered
  for (model in c("gpcm", "sequential")) {
    loc <- as.data.frame(rp_locations(itempars(model, pars),
                                      p = c(0.5, 2 / 3)))
    expect_true(all(diff(loc$estimate[loc$p == 0.5]) > 0), info = model)
    expect_true(all(loc$estimate[loc$p > 0.5] > loc$estimate[loc$p == 0.5]),
                info = model)
  }
})

test_that("the category event locates single categories", {
  ip <- grm3()
  cum <- as.data.frame(rp_locations(ip, p = 0.6))
  cat <- as.data.frame(rp_locations(ip, p = 0.6, event = "category"))
  # highest category: P(X = m) = P(X >= m)
  expect_equal(cat$estimate[cat$item == "u" & cat$category == 3],
               cum$estimate[cum$item == "u" & cum$category == 3])
  expect_equal(cat$side[cat$item == "u" & cat$category == 3], "rising")
  # lowest category: P(X = 0) = p is P(X >= 1) = 1 - p
  low <- as.data.frame(rp_locations(ip, p = 0.4))
  expect_equal(cat$estimate[cat$item == "u" & cat$category == 0],
               low$estimate[low$item == "u" & low$category == 1])
  expect_equal(cat$side[cat$item == "u" & cat$category == 0], "falling")
})

test_that("intermediate categories give two crossings or the peak", {
  ip <- itempars("grm", data.frame(a = 2, b1 = -1.5, b2 = 1.5))
  # the middle category reaches about 0.9: two crossings at p = 0.5
  loc <- as.data.frame(rp_locations(ip, p = 0.5, event = "category"))
  mid <- loc[loc$category == 1, ]
  expect_equal(mid$side, c("rising", "falling"))
  expect_lt(mid$estimate[1], mid$estimate[2])
  for (th in mid$estimate) {
    expect_equal(unname(.item_probs(ip, th)[[1]][1, 2]), 0.5,
                 tolerance = 1e-9)
  }
  # symmetric thresholds: crossings symmetric around zero
  expect_equal(sum(mid$estimate), 0, tolerance = 1e-8)

  # a category that never reaches p: the peak is reported
  narrow <- itempars("grm", data.frame(a = 1, b1 = -0.2, b2 = 0.2))
  loc <- as.data.frame(rp_locations(narrow, p = 0.5, event = "category"))
  mid <- loc[loc$category == 1, ]
  expect_equal(mid$side, "peak")
  expect_equal(mid$estimate, 0, tolerance = 1e-6)
})

test_that("rp_locations() works on a lavaan-type parameterization", {
  tab <- data.frame(item = c("u", "v"), lambda = c(0.8, 0.6),
                    tau1 = c(-0.9, -0.2), tau2 = c(0.4, 0.7))
  ip <- itempars("cfa_delta", tab)
  loc <- as.data.frame(rp_locations(ip, p = 2 / 3))
  a <- rep(c(0.8, 0.6) / sqrt(1 - c(0.8, 0.6)^2), each = 2)
  b <- c(-0.9, 0.4, -0.2, 0.7) / rep(c(0.8, 0.6), each = 2)
  expect_equal(loc$estimate, b + qnorm(2 / 3) / a)
})

test_that("rp_locations() validates its arguments", {
  ip <- grm3()
  expect_error(rp_locations(list()), "itempars object")
  expect_error(rp_locations(ip, p = 1), "strictly between 0 and 1")
  expect_error(rp_locations(ip, p = c(0.5, NA)), "strictly between 0 and 1")
  expect_error(rp_locations(ip, event = "nominal"))
  expect_error(rp_locations(ip, guessing = "none"))
  expect_error(rp_locations(ip, se = TRUE), "`se` must be")
  expect_error(rp_locations(ip, level = 0), "between 0 and 1")
})
