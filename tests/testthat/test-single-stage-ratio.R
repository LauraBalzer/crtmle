# single_stage_ratio(): each arm's ratio of two TMLE means, their difference and ratio, by the delta method on the
# log scale from the influence curves of the four means. Checked against an independent calculation from two
# single_stage_tmle() fits.

ratio_data <- function(seed, J = 12) {
  set.seed(seed)
  d <- sim_crt_ratio(J = J, n_mean = 80, n_sd = 8)
  d$Y1_obs <- ifelse(d$M == 1, d$Y1, NA)
  d
}

test_that("single_stage_ratio equals an independent delta-method calculation", {
  for (id_col in list("id", NULL)) {
    d <- ratio_data(1)
    r <- single_stage_ratio(d, "Y2", "Y1_obs", den_adj = c("W1", "W2", "W3"), id_col = id_col, return_ic = TRUE)
    fn <- single_stage_tmle(d, "Y2", arm_col = "A", id_col = id_col)
    fd <- suppressWarnings(single_stage_tmle(d, "Y1_obs", arm_col = "A", adj = c("W1", "W2", "W3"), id_col = id_col))
    n <- fn$ics$n; q <- stats::qt(0.975, n - 2)
    m_n <- fn$ics$est; m_d <- fd$ics$est
    psi1 <- m_n[["treatment"]] / m_d[["treatment"]]; psi0 <- m_n[["control"]] / m_d[["control"]]
    l1 <- fn$ics$ic_means[, "treatment"] / m_n[["treatment"]] - fd$ics$ic_means[, "treatment"] / m_d[["treatment"]]
    l0 <- fn$ics$ic_means[, "control"] / m_n[["control"]] - fd$ics$ic_means[, "control"] / m_d[["control"]]
    se <- function(ic) sqrt(var(ic) / n)
    e <- r$ests
    expect_equal(e$txt_est, psi1, tolerance = 1e-12)
    expect_equal(e$con_est, psi0, tolerance = 1e-12)
    expect_equal(e$txt_ci_lo, exp(log(psi1) - q * se(l1)), tolerance = 1e-12)
    expect_equal(e$con_ci_hi, exp(log(psi0) + q * se(l0)), tolerance = 1e-12)
    ic_d <- psi1 * l1 - psi0 * l0
    expect_equal(e$abs_est, psi1 - psi0, tolerance = 1e-12)
    expect_equal(e$abs_ci_lo, psi1 - psi0 - q * se(ic_d), tolerance = 1e-12)
    expect_equal(e$abs_pval, 2 * stats::pt(abs((psi1 - psi0) / se(ic_d)), n - 2, lower.tail = FALSE), tolerance = 1e-12)
    ic_r <- l1 - l0
    expect_equal(e$rel_est, psi1 / psi0, tolerance = 1e-12)
    expect_equal(e$rel_ci_hi, exp(log(psi1 / psi0) + q * se(ic_r)), tolerance = 1e-12)
    expect_equal(e$rel_pval, 2 * stats::pt(abs(log(psi1 / psi0) / se(ic_r)), n - 2, lower.tail = FALSE), tolerance = 1e-12)
    # the returned ICs: of each arm's ratio
    expect_equal(unname(r$ics$ic_means[, "treatment"]), unname(psi1 * l1), tolerance = 1e-12)
    expect_identical(r$ics$n, n)
    # the default output is the data.frame
    expect_identical(single_stage_ratio(d, "Y2", "Y1_obs", den_adj = c("W1", "W2", "W3"), id_col = id_col), e)
  }
})

test_that("single_stage_ratio fits feed ic_contrast(), and the ratio of a mean by 1 is the mean", {
  d <- ratio_data(2)
  g <- d$W3 == 1
  r1 <- single_stage_ratio(d[g], "Y2", "Y1_obs", den_adj = c("W1", "W2"), id_col = "id", return_ic = TRUE)
  r0 <- single_stage_ratio(d[!g], "Y2", "Y1_obs", den_adj = c("W1", "W2"), id_col = "id", return_ic = TRUE)
  h <- ic_contrast(r1, r0)
  expect_identical(rownames(h), c("diff_diff", "ratio_ratio"))
  expect_equal(h["diff_diff", "est"], (r1$ests$txt_est - r1$ests$con_est) - (r0$ests$txt_est - r0$ests$con_est),
               tolerance = 1e-12)
  # denominator identically 1: the arm ratios are the arm means of single_stage_tmle()
  d$one <- 1
  r <- suppressWarnings(single_stage_ratio(d, "Y2", "one", id_col = "id"))
  f <- single_stage_tmle(d, "Y2", arm_col = "A", id_col = "id")
  expect_equal(r$txt_est, f$ests$txt_est, tolerance = 1e-10)
  expect_equal(r$abs_est, f$ests$abs_est, tolerance = 1e-10)
})
