skip_if_not_installed("TAM")
skip_if_not_installed("mirt")  # only for the Science data

# TAM::tam.threshold() returns, for a partial credit model, the points where
# P(X >= k) equals prob.lvl, on the metric of TAM's latent variable. TAM finds
# them with a search of limited precision, hence the tolerance.
test_that("response-probability locations agree with TAM::tam.threshold()", {
  resp <- as.matrix(mirt::Science) - 1
  mod <- TAM::tam.mml(resp, verbose = FALSE)
  steps <- matrix(mod$xsi$xsi, ncol = 3, byrow = TRUE,
                  dimnames = list(colnames(resp), paste0("b", 1:3)))
  ip <- itempars("pcm", steps)
  for (p in c(0.5, 0.67)) {
    ours <- matrix(as.data.frame(rp_locations(ip, p = p))$estimate, ncol = 3,
                   byrow = TRUE)
    theirs <- unname(as.matrix(TAM::tam.threshold(mod, prob.lvl = p)))
    expect_lt(max(abs(ours - theirs)), 0.002)
  }
})
