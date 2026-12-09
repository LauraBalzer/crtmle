# Tests for get_inference: CI / p-value / coverage / one-sided variant.

test_that("Two-sided RD with df > 40 uses normal", {
  # psi_hat = 0.05, se = 0.025 -> CI roughly [0.001, 0.099], excludes 0.
  inf <- crtmle:::get_inference(
    goal = "RD", psi_hat = 0.05, se = 0.025, df = 100
  )
  z <- stats::qnorm(0.975)
  expect_equal(inf$ci_lo, 0.05 - z * 0.025)
  expect_equal(inf$ci_hi, 0.05 + z * 0.025)
  expect_equal(inf$pval, 2 * stats::pnorm(2, lower.tail = FALSE), tolerance = 1e-8)
})

test_that("Two-sided RD with df <= 40 uses t", {
  inf <- crtmle:::get_inference(
    goal = "RD", psi_hat = 0.05, se = 0.025, df = 28
  )
  t_crit <- stats::qt(0.975, df = 28)
  expect_equal(inf$ci_lo, 0.05 - t_crit * 0.025)
  expect_equal(inf$ci_hi, 0.05 + t_crit * 0.025)
})

test_that("aRR / OR are back-transformed via exp()", {
  inf_rr <- crtmle:::get_inference(
    goal = "aRR", psi_hat = log(1.2), se = 0.1, df = 28
  )
  expect_equal(inf_rr$est, 1.2)
  t_crit <- stats::qt(0.975, df = 28)
  expect_equal(inf_rr$ci_lo, exp(log(1.2) - t_crit * 0.1))
  expect_equal(inf_rr$ci_hi, exp(log(1.2) + t_crit * 0.1))
})

test_that("One-sided test requires alt_smaller", {
  expect_error(
    crtmle:::get_inference(
      goal = "RD", psi_hat = -0.1, se = 0.04, df = 28,
      one_sided = TRUE
    ),
    "alt_smaller"
  )
})

test_that("One-sided alt_smaller = TRUE matches pt() lower-tail", {
  inf <- crtmle:::get_inference(
    goal = "RD", psi_hat = -0.1, se = 0.04, df = 28,
    one_sided = TRUE, alt_smaller = TRUE
  )
  expect_equal(inf$pval, stats::pt(-2.5, df = 28, lower.tail = TRUE),
               tolerance = 1e-8)
})


test_that("near-zero ratio denominators are detected and warned about (Q13)", {
  expect_identical(crtmle:::near_zero_den(c(1e-10, 0.2, 1e-7, NA), c(0.3, 0.3, 0.3, 0.3)),
                   c(TRUE, FALSE, TRUE, FALSE))
  expect_identical(crtmle:::near_zero_den(2e-3, 5e3), TRUE)          # relative to the numerator
  expect_identical(crtmle:::near_zero_den(1e-3, 5e2), FALSE)
  # stage2_tmle, aRR with a control arm of (about) zero
  d <- data.table::data.table(id = 1:10, U = 1, alpha = 1, A = rep(0:1, 5),
                              Y = c(1e-12, 0.30, 0, 0.25, 0, 0.35, 0, 0.28, 0, 0.31))
  expect_warning(stage2_tmle(d, effect = "ratio"), "control-arm estimate.*near\\) zero")
  expect_no_warning(stage2_tmle(d, effect = "difference"))
})

