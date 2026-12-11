skip_if_not_installed("psychotools")

# A partial credit model fitted with psychotools. Its "mode" thresholds are
# the step parameters. Its "median" and "mean" thresholds are not used as a
# reference (see dev/01-verificaciones.md); those two locations are checked
# against the category probabilities that psychotools itself predicts.
fit_pcm <- function() {
  set.seed(20261210)
  n <- 800
  theta <- stats::rnorm(n)
  steps <- rbind(c(-1.2, 0.1, 0.9), c(-0.4, -0.6, 1.1), c(0.2, 0.8, 0.3),
                 c(-1.0, 0.0, 1.5))
  resp <- vapply(seq_len(nrow(steps)), function(j) {
    vapply(theta, function(t) {
      z <- cumsum(c(0, t - steps[j, ]))
      sample(0:3, 1L, prob = exp(z) / sum(exp(z)))
    }, integer(1))
  }, integer(n))
  colnames(resp) <- paste0("i", 1:4)
  psychotools::pcmodel(resp)
}

test_that("mode locations coincide with psychotools::threshpar(type = \"mode\")", {
  fit <- fit_pcm()
  mode_pt <- do.call(rbind, lapply(unclass(
    psychotools::threshpar(fit, type = "mode")
  ), as.numeric))
  ip <- itempars("pcm", data.frame(item = paste0("i", 1:4), b1 = mode_pt[, 1],
                                   b2 = mode_pt[, 2], b3 = mode_pt[, 3]))

  # the same response function: category probabilities coincide
  theta <- c(-2, -0.7, 0.3, 1.8)
  p_pt <- stats::predict(fit, newdata = theta, type = "probability")
  p_il <- do.call(cbind, .item_probs(ip, theta))
  expect_equal(unname(p_il), unname(as.matrix(p_pt)), tolerance = 1e-8)

  cf <- coef(category_locations(ip))
  expect_equal(unname(cf[, "mode"]), as.vector(t(mode_pt)), tolerance = 1e-10)

  # median and mean, checked on the probabilities predicted by psychotools
  df <- as.data.frame(category_locations(ip, type = c("median", "mean")))
  for (r in seq_len(nrow(df))) {
    j <- match(df$item[r], paste0("i", 1:4))
    k <- df$category[r]
    p <- as.numeric(stats::predict(fit, newdata = df$estimate[r],
                                   type = "probability"))[(j - 1) * 4 + 1:4]
    if (identical(df$type[r], "median")) {
      expect_equal(sum(p[(k + 1):4]), 0.5, tolerance = 1e-7)
    } else {
      expect_equal(sum((0:3) * p), k - 0.5, tolerance = 1e-7)
    }
  }
})
