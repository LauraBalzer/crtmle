# stage2_tmle(targeting = FALSE): the initial plug-in estimator (Q3); the IC mean check (Q4).

test_that("targeting = FALSE skips the update: eps = 0, plug-in estimate", {
  d <- get_cluster_input()$data
  expect_message(u <- stage2_tmle(d, effect = "difference", outcome_adj = "X1.c", pscore_adj = "X2.c",
                                  targeting = FALSE, return_ic = TRUE),
                 "pscore_adj.*ignored")
  expect_identical(u$ic$g_adj, "U")   # the propensity score is unadjusted without targeting
  expect_true(all(u$ic$eps == 0))
  tr <- u$ic$train
  expect_equal(tr$Qbar1W.star, tr$Qbar1W, tolerance = 1e-12)   # eps = 0: same up to plogis(qlogis()) rounding
  # plug-in: weighted mean of the initial predictions (outcome here in [0, 1], not rescaled)
  expect_equal(u$est$est, mean(tr$alpha * tr$Qbar1W) - mean(tr$alpha * tr$Qbar0W), tolerance = 1e-12)
  t <- stage2_tmle(d, effect = "difference", outcome_adj = "X1.c", pscore_adj = "X2.c", return_ic = TRUE)
  expect_false(all(t$ic$eps == 0))
  expect_false(isTRUE(all.equal(u$est$est, t$est$est)))
})

test_that("targeting = FALSE also applies inside Adaptive Pre-specification", {
  d <- get_cluster_input()$data
  expect_message(a <- stage2_tmle(d, effect = "ratio", aps = TRUE, targeting = FALSE,
                                  outcome_adj = c("X1.c", "X2.c"), pscore_adj = c("X1.c", "X2.c")),
                 "ignored")
  expect_true(is.finite(a$est))
  expect_identical(a$g_adj, -99L)    # no propensity-score selection
  # no message with the default propensity score, and no warning: the IC has mean zero
  expect_no_message(expect_no_warning(stage2_tmle(d, effect = "ratio", outcome_adj = "X1.c", targeting = FALSE)))
})

test_that("the IC mean check: error after targeting, warning without", {
  ic_ok <- c(-1, 1, -2, 2, 0.5, -0.5)
  expect_silent(check_ic_mean(ic_ok, targeted = TRUE))
  ic_bad <- c(1, 2, 3, 1.5, 2.5, 2)
  expect_error(check_ic_mean(ic_bad, targeted = TRUE), "targeting step ran.*should not happen")
  expect_warning(check_ic_mean(ic_bad, targeted = FALSE), "targeting step was not run.*may not be valid")
  # the bound: |mean| <= sd / (sqrt(n) log(n))
  n <- 6; b <- stats::sd(ic_bad) / (sqrt(n) * log(n))
  expect_silent(check_ic_mean(ic_bad - mean(ic_bad) + 0.99 * b, targeted = TRUE))
  expect_error(check_ic_mean(ic_bad - mean(ic_bad) + 1.01 * b * (stats::sd(ic_bad) / stats::sd(ic_bad)), targeted = TRUE))
})

test_that("targeted fits pass the IC mean check (goals, levels, rescaled outcomes, PATE)", {
  d <- get_cluster_input()$data
  for (effect in c("difference", "ratio", "odds_ratio")) for (se in c(TRUE, FALSE)) {
    expect_no_error(stage2_tmle(d, effect = effect, outcome_adj = "X1.c", pscore_adj = "X2.c", sample_effect = se))
  }
  d2 <- data.table::copy(d)[, Y := -10 + 30 * Y]
  expect_no_error(stage2_tmle(d2, effect = "difference", outcome_adj = c("X1.c", "X2.c"), sample_effect = FALSE))
  d3 <- data.table::copy(d)[, c("alpha") := NULL][, n_indv := nIndv]
  expect_no_error(stage2_tmle(d3, effect = "ratio", level = "individual", outcome_adj = "X1.c", pscore_adj = "X2.c"))
})
