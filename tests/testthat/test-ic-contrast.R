# ic_contrast() on stage2_tmle(return_ic = TRUE), single_stage_tmle() and single_stage_mean() fits:
# agreement with Laura Balzer's get.var.delta() and get.var.delta.RR() (with the same quantile), the
# returned influence curves, and the stop for fits on different clusters.

# Laura's functions, as she wrote them, with the quantile as an argument instead of qnorm(alpha / 2)
get.var.delta <- function(mu1, mu0 = NULL, IC1, IC0 = NULL, cutoff) {
  mu1 <- unlist(mu1)
  if (is.null(mu0)) { psi <- mu1; IC <- IC1; log <- FALSE
  } else { mu0 <- unlist(mu0)
    psi <- log(mu1 / mu0); IC <- 1 / mu1 * (IC1) - 1 / mu0 * IC0; log <- TRUE }
  se <- sqrt(var(IC) / length(IC))
  CI.lo <- psi - cutoff * se; CI.hi <- psi + cutoff * se
  est <- if (log) data.frame(pt = exp(psi), CI.lo = exp(CI.lo), CI.hi = exp(CI.hi)) else
    data.frame(pt = psi, CI.lo = CI.lo, CI.hi = CI.hi)
  list(est = est, IC = IC)
}
get.var.delta.RR <- function(mu0, mu1, mu2, mu3, IC0, IC1, IC2, IC3, cutoff) {
  mu3 <- unlist(mu3); mu2 <- unlist(mu2); mu1 <- unlist(mu1); mu0 <- unlist(mu0)
  psi <- log((mu1 / mu0) / (mu3 / mu2))
  IC <- (-1 / mu0) * IC0 + (1 / mu1) * IC1 + (1 / mu2) * IC2 - (1 / mu3) * IC3
  se <- sqrt(var(IC) / length(IC))
  CI.lo <- psi - cutoff * se; CI.hi <- psi + cutoff * se
  list(est = data.frame(pt = exp(psi), CI.lo = exp(CI.lo), CI.hi = exp(CI.hi)), IC = IC)
}

# two Stage 2 fits: one effect in two subgroups of participants within the same clusters
two_stage2_fits <- function(seed, goal = "difference", J = 12) {
  set.seed(seed)
  J_ <- J; m <- 80
  id <- rep(seq_len(J_), each = m)
  A <- rep(as.vector(replicate(J_ / 2, sample(0:1))), each = m)
  W <- rnorm(J_)[id]; X <- rnorm(J_ * m)
  d <- data.table::data.table(id = id, A = A, W.c = W, X = X,
                              Y = rbinom(J_ * m, 1, plogis(-0.3 + 0.4 * A + 0.5 * W + 0.3 * X)))
  sub <- function(rows) {
    s <- d[rows, .(Y = mean(Y), A = A[1], W.c = W.c[1], U = 1, n_indv = .N), by = id]
    add_weights(s, level = "cluster")
  }
  g <- d$X > 0
  list(stage2_tmle(sub(g), effect = goal, outcome_adj = "W.c", return_ic = TRUE),
       stage2_tmle(sub(!g), effect = goal, outcome_adj = "W.c", return_ic = TRUE))
}

test_that("stage2_tmle(return_ic = TRUE) returns per-cluster ICs that reproduce its SEs", {
  for (goal in c("difference", "ratio")) {
    f <- two_stage2_fits(1, goal)[[1]]
    expect_named(f, c("est", "ic", "ics"))
    ics <- f$ics
    expect_identical(colnames(ics$ic_means), c("control", "treatment"))
    expect_identical(rownames(ics$ic_means), as.character(1:12))
    expect_identical(names(ics$ic_effect), as.character(1:12))
    expect_equal(unname(ics$est), c(f$est$con_est, f$est$txt_est))
    expect_equal(sqrt(var(ics$ic_means[, "treatment"]) / ics$n), f$est$txt_se, tolerance = 1e-12)
    expect_equal(sqrt(var(ics$ic_means[, "control"]) / ics$n), f$est$con_se, tolerance = 1e-12)
    expect_equal(sqrt(var(ics$ic_effect) / ics$n), f$est$se, tolerance = 1e-12)
  }
  # the estimate itself is unchanged by return_ic
  set.seed(3)
  d <- data.table::data.table(id = 1:10, A = rep(0:1, 5), W = rnorm(10), U = 1, alpha = 1)
  d[, Y := plogis(0.3 * A + W)]
  expect_identical(stage2_tmle(d, effect = "difference", outcome_adj = "W", return_ic = TRUE)$est,
                   stage2_tmle(d, effect = "difference", outcome_adj = "W"))
})

test_that("individual-level stage2 data: one IC row per cluster, in sorted-id order", {
  set.seed(4)
  d <- data.table::data.table(id = rep(c(5, 2, 9, 1, 7, 3), each = 20), A = rep(c(0, 1), each = 20, times = 3))
  d[, `:=`(U = 1, Y = rbinom(.N, 1, 0.4 + 0.1 * A))][, n_indv := .N, by = id]
  d <- add_weights(d, level = "cluster")
  f <- stage2_tmle(d, effect = "difference", level = "cluster", return_ic = TRUE)
  expect_identical(rownames(f$ics$ic_means), c("1", "2", "3", "5", "7", "9"))
  expect_equal(sqrt(var(f$ics$ic_effect) / 6), f$est$se, tolerance = 1e-12)
})

test_that("ic_contrast on stage2 fits equals Laura's get.var.delta.RR() and get.var.delta()", {
  for (goal in c("difference", "ratio")) {
    f <- two_stage2_fits(2, goal)
    a <- f[[1]]$ics; b <- f[[2]]$ics
    q <- stats::qt(0.975, a$n - 2)
    r <- ic_contrast(f[[1]], f[[2]], return_ic = TRUE)
    # each fit's own effect: one row
    expect_identical(rownames(r$est), c(difference = "diff_diff", ratio = "ratio_ratio")[[goal]])
    if (goal == "ratio") {
      L <- get.var.delta.RR(a$est["control"], a$est["treatment"], b$est["control"], b$est["treatment"],
                            a$ic_means[, "control"], a$ic_means[, "treatment"],
                            b$ic_means[, "control"], b$ic_means[, "treatment"], q)
      expect_equal(unlist(r$est["ratio_ratio", c("est", "ci_lo", "ci_hi")]), unlist(L$est), ignore_attr = TRUE,
                   tolerance = 1e-12)
      expect_equal(unname(r$ic[, "ratio_ratio"]), unname(L$IC), tolerance = 1e-12)
      expect_equal(unname(r$ic[, "ratio_ratio"]), unname(a$ic_effect - b$ic_effect), tolerance = 0)
    } else {
      # the difference in differences
      dd_ic <- (a$ic_means[, "treatment"] - a$ic_means[, "control"]) - (b$ic_means[, "treatment"] - b$ic_means[, "control"])
      dd <- (a$est[["treatment"]] - a$est[["control"]]) - (b$est[["treatment"]] - b$est[["control"]])
      expect_equal(r$est["diff_diff", "ci_lo"], dd - q * sqrt(var(dd_ic) / a$n), tolerance = 1e-12)
      expect_identical(unname(r$ic[, "diff_diff"]), unname(dd_ic))
    }
    # two single estimates: their ratio is get.var.delta(); their difference
    r2 <- ic_contrast(f[[1]], f[[2]], estimate = "treatment", return_ic = TRUE)
    L2 <- get.var.delta(a$est["treatment"], b$est["treatment"], a$ic_means[, "treatment"], b$ic_means[, "treatment"],
                        cutoff = q)
    expect_equal(unlist(r2$est["ratio", c("est", "ci_lo", "ci_hi")]), unlist(L2$est), ignore_attr = TRUE,
                 tolerance = 1e-12)
    expect_identical(unname(r2$ic[, "ratio"]), unname(L2$IC))
    expect_equal(r2$est["difference", "est"], a$est[["treatment"]] - b$est[["treatment"]])
    # one estimate alone: get.var.delta() with mu0 = NULL
    r3 <- ic_contrast(f[[1]], estimate = "control", return_ic = TRUE)
    L3 <- get.var.delta(a$est["control"], NULL, a$ic_means[, "control"], NULL, cutoff = q)
    expect_equal(unlist(r3$est["estimate", c("est", "ci_lo", "ci_hi")]), unlist(L3$est), ignore_attr = TRUE,
                 tolerance = 1e-12)
    expect_identical(unname(r3$ic[, "estimate"]), unname(L3$IC))
    # two estimates of the same fit: treatment vs control, the fit's own relative effect
    r4 <- ic_contrast(f[[1]], estimate = c("treatment", "control"))
    expect_equal(r4["ratio", "est"], a$est[["treatment"]] / a$est[["control"]])
  }
})

test_that("ic_contrast: t with n - 2 df, rows aligned by cluster id, return shape", {
  f <- two_stage2_fits(5)
  r <- ic_contrast(f[[1]], f[[2]])
  expect_identical(rownames(r), "diff_diff")
  expect_named(r, c("est", "ci_lo", "ci_hi", "pval"))
  ri <- ic_contrast(f[[1]], f[[2]], return_ic = TRUE)
  expect_identical(ri$est, r)
  dd_ic <- ri$ic[, "diff_diff"]
  se <- sqrt(var(dd_ic) / 12)
  expect_equal(r["diff_diff", "pval"], 2 * stats::pt(abs(r["diff_diff", "est"] / se), 10, lower.tail = FALSE),
               tolerance = 1e-12)
  # reordering the clusters of fit2 changes nothing
  g <- f[[2]]; g$ics$ic_means <- g$ics$ic_means[rev(rownames(g$ics$ic_means)), ]
  g$ics$ic_effect <- rev(g$ics$ic_effect)
  expect_identical(ic_contrast(f[[1]], g), r)
})

test_that("ic_contrast on single_stage_mean(return_ic = TRUE) fits", {
  set.seed(6)
  J <- 12; m <- 60; id <- rep(seq_len(J), each = m)
  d <- data.frame(id = id, W = rnorm(J * m), X = rnorm(J * m))
  d$Y <- rbinom(J * m, 1, plogis(0.2 + 0.5 * d$W))
  d$Y[runif(J * m) < plogis(-1 + 0.5 * d$W)] <- NA
  m1 <- single_stage_mean(d[d$X > 0, ], "Y", adj = "W", id_col = "id", return_ic = TRUE)
  m0 <- single_stage_mean(d[d$X <= 0, ], "Y", adj = "W", id_col = "id", return_ic = TRUE)
  expect_identical(m1$est, single_stage_mean(d[d$X > 0, ], "Y", adj = "W", id_col = "id"))
  expect_identical(colnames(m1$ics$ic_means), "mean")
  expect_identical(rownames(m1$ics$ic_means), as.character(1:12))
  r <- ic_contrast(m1, m0, estimate = "mean", return_ic = TRUE)
  L <- get.var.delta(m1$ics$est["mean"], m0$ics$est["mean"], m1$ics$ic_means[, 1], m0$ics$ic_means[, 1],
                     cutoff = stats::qt(0.975, 10))
  expect_equal(unlist(r$est["ratio", c("est", "ci_lo", "ci_hi")]), unlist(L$est), ignore_attr = TRUE, tolerance = 1e-12)
  expect_identical(unname(r$ic[, "ratio"]), unname(L$IC))
  # the IC is on the original scale: it reproduces the SE behind single_stage_mean()'s CI
  one <- ic_contrast(m1, estimate = "mean")
  expect_equal(one["estimate", "est"], m1$est$prev_est, tolerance = 1e-12)
  expect_equal(one["estimate", "ci_lo"], m1$est$prev_ci_lo, tolerance = 1e-10)
  # a mean is not an effect
  expect_error(ic_contrast(m1, m0), "not an effect")
})

test_that("ic_contrast stops for fits on different clusters, saying what is not supported", {
  f <- two_stage2_fits(7)
  g <- f[[2]]; keep <- setdiff(rownames(g$ics$ic_means), "4")
  g$ics$ic_means <- g$ics$ic_means[keep, ]
  g$ics$ic_effect <- g$ics$ic_effect[keep]
  expect_error(ic_contrast(f[[1]], g), "only in fit1: 4; only in fit2: none")
  expect_error(ic_contrast(f[[1]], g),
               "different clusters \\(e\\.g\\. Kenya vs Uganda\\) are not supported in crtmle 1\\.0\\.0")
  expect_error(ic_contrast(f[[1]], g), "Cluster ids must be the true ids")
  expect_error(ic_contrast(f[[1]], g, estimate = "treatment"), "not supported in crtmle 1\\.0\\.0")
  expect_error(ic_contrast(g, f[[1]]), "only in fit1: none; only in fit2: 4")
  # disjoint fits stop too (no contrast over the union in this version); long id lists are shortened
  h <- f[[2]]
  ids <- rownames(h$ics$ic_means)
  rownames(h$ics$ic_means) <- names(h$ics$ic_effect) <- paste0("x", ids)
  expect_error(ic_contrast(f[[1]], h), "only in fit1: 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, \\.\\.\\. \\(")
  expect_error(ic_contrast(f[[1]], h, estimate = "control"), "not supported in crtmle 1\\.0\\.0")
  # inputs without influence curves
  expect_error(ic_contrast(f[[1]]$est, f[[2]]), "no influence curves")
  expect_error(ic_contrast(f[[1]]), "needs `fit2`")
  expect_error(ic_contrast(f[[1]], f[[2]], estimate = "mean"), "no estimate \"mean\"")
})

test_that("stage2_tmle returns its df; ic_contrast uses the fits' df", {
  f <- two_stage2_fits(8)                                  # J = 12
  expect_identical(f[[1]]$est$df, 10)
  expect_identical(f[[1]]$ics$df, 10)
  r <- ic_contrast(f[[1]], f[[2]], return_ic = TRUE)
  se <- sqrt(var(r$ic[, "diff_diff"]) / 12)
  expect_equal(r$est["diff_diff", "ci_hi"], r$est["diff_diff", "est"] + stats::qt(0.975, 10) * se, tolerance = 1e-12)
  # more than 42 clusters: the normal, in the fit and in the contrast
  g <- two_stage2_fits(9, J = 50)
  expect_identical(g[[1]]$est$df, Inf)
  rg <- ic_contrast(g[[1]], g[[2]], return_ic = TRUE)
  seg <- sqrt(var(rg$ic[, "diff_diff"]) / 50)
  expect_equal(rg$est["diff_diff", "ci_hi"], rg$est["diff_diff", "est"] + stats::qnorm(0.975) * seg, tolerance = 1e-12)
  # pairs kept: pairs - 1
  set.seed(10); J <- 12
  d <- data.table::data.table(id = 1:J, pair = rep(1:(J / 2), each = 2), A = rep(0:1, J / 2), W = rnorm(J))
  d[, Y := plogis(0.3 * A + W + rnorm(J, 0, 0.3))]
  expect_identical(stage2_tmle(d, effect = "difference", break_match = FALSE)$df, 5)
})

test_that("ic_contrast: odds-ratio fits, and fits of different effects", {
  f <- two_stage2_fits(11, "odds_ratio")
  r <- ic_contrast(f[[1]], f[[2]], return_ic = TRUE)
  a <- f[[1]]$ics$est; b <- f[[2]]$ics$est
  or <- function(e) (e[["treatment"]] / (1 - e[["treatment"]])) / (e[["control"]] / (1 - e[["control"]]))
  expect_identical(rownames(r$est), "or_ratio")
  expect_equal(r$est["or_ratio", "est"], or(a) / or(b), tolerance = 1e-12)
  g <- two_stage2_fits(11, "ratio")
  expect_error(ic_contrast(f[[1]], g[[2]]), "different effects \\(fit1: odds_ratio, fit2: ratio\\)")
  # single estimates do not depend on the effect
  expect_equal(ic_contrast(f[[1]], g[[2]], estimate = "treatment")["difference", "est"],
               a[["treatment"]] - g[[2]]$ics$est[["treatment"]], tolerance = 1e-12)
})
