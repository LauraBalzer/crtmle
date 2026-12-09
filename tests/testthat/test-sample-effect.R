# stage2_tmle(sample_effect = FALSE): population-effect (PATE) inference (Q6).
# Parity with the analysis code's get.IC.variance(sample.effect = FALSE) is checked outside the package;
# these tests pin the package's own behaviour.

test_that("sample_effect = FALSE keeps the estimate and adds the centering term to the IC", {
  d <- get_cluster_input()$data
  sate <- stage2_tmle(d, effect = "difference", outcome_adj = "X1.c", pscore_adj = "U", return_ic = TRUE)
  pate <- stage2_tmle(d, effect = "difference", outcome_adj = "X1.c", pscore_adj = "U", return_ic = TRUE, sample_effect = FALSE)
  expect_identical(pate$est$est, sate$est$est)
  # by hand: IC_a = alpha * (H_a (Y - Q*_a) + Q*_a - psi_a), here on the [0, 1] working scale
  tr <- pate$ic$train
  dy1 <- tr$alpha * (tr$H.1W * (tr$Y - tr$Qbar1W.star) + tr$Qbar1W.star - pate$ic$psi1)
  dy0 <- tr$alpha * (tr$H.0W * (tr$Y - tr$Qbar0W.star) + tr$Qbar0W.star - pate$ic$psi0)
  J <- length(unique(tr$id))
  expect_equal(pate$est$se, sqrt(var(dy1 - dy0) / J), tolerance = 1e-12)
  expect_false(isTRUE(all.equal(pate$est$se, sate$est$se)))
})

test_that("with an unadjusted outcome model the population and sample effects coincide", {
  d <- get_cluster_input()$data
  sate <- stage2_tmle(d, effect = "ratio", outcome_adj = "U", pscore_adj = "U")
  pate <- stage2_tmle(d, effect = "ratio", outcome_adj = "U", pscore_adj = "U", sample_effect = FALSE)
  expect_equal(pate$se, sate$se, tolerance = 1e-10)
})

test_that("rescaled outcomes: the population term is centered on the working scale", {
  d <- get_cluster_input()$data
  # two affine versions of the same outcome, both outside [0, 1]: the same working scale after rescaling,
  # so the population-effect estimate and SE scale exactly (centering on the original scale would not)
  d1 <- data.table::copy(d)[, Y := 10 + 40 * Y]
  d2 <- data.table::copy(d)[, Y := 20 + 80 * Y]
  for (w in list(NULL, "unequal")) {
    if (!is.null(w)) { d1[, alpha := nIndv / mean(nIndv)]; d2[, alpha := nIndv / mean(nIndv)] }
    p1 <- stage2_tmle(d1, effect = "difference", outcome_adj = "X1.c", pscore_adj = "U", sample_effect = FALSE)
    p2 <- stage2_tmle(d2, effect = "difference", outcome_adj = "X1.c", pscore_adj = "U", sample_effect = FALSE)
    expect_equal(p2$est, 2 * p1$est, tolerance = 1e-8)
    expect_equal(p2$se, 2 * p1$se, tolerance = 1e-8)
  }
})

test_that("pair-matched variance does not depend on the order of the rows", {
  set.seed(3); J <- 20
  d <- data.table::data.table(id = sample(1:J), U = 1, alpha = 1)
  d[, pair := (id + 1) %/% 2]; d[, A := as.integer(id %% 2 == 0)]; d[, W := rnorm(J)]
  d[, Y := plogis(0.3 * A + W + rnorm(J, 0, 0.3))]
  s <- stage2_tmle(d, effect = "difference", outcome_adj = "W", break_match = FALSE)
  s2 <- stage2_tmle(d[order(id)], effect = "difference", outcome_adj = "W", break_match = FALSE)
  expect_equal(s$se, s2$se, tolerance = 1e-12)
  expect_equal(s$est, s2$est, tolerance = 1e-12)
})
