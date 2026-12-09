# single_stage_tmle(), single_stage_mean(), ic_contrast().
# Parity with the analysis code's singlestage.R / ltmle_ic_hack.R / opal_aim2 single_stage_tmle()
# on simulated data is checked outside the package (bit-identical); these tests pin the package's
# own behaviour.

sim_crt <- function(seed, J = 16, m = 40) {
  set.seed(seed)
  cc <- sprintf("c%02d", seq_len(J))
  d <- data.frame(community_code = rep(cc, each = m), studyarm = rep(rep(c(1, 0), J / 2), each = m))
  n <- nrow(d); u <- rep(rnorm(J, 0, 0.3), each = m)
  d$male <- rbinom(n, 1, 0.5); d$age <- round(runif(n, 15, 70))
  lp <- -0.5 + 0.5 * d$studyarm + 0.3 * d$male - 0.01 * (d$age - 40) + u
  d$y <- rbinom(n, 1, plogis(lp))
  d$y[runif(n) < 0.15] <- NA
  d$y_cont <- round(120 + 8 * lp + rnorm(n, 0, 10), 1)
  d
}

test_that("single_stage_tmle returns ltmle's estimates and per-community ICs", {
  d <- sim_crt(1)
  f <- single_stage_tmle(d, "y", arm_col = "studyarm", adj = c("male", "age"), id_col = "community_code")
  expect_named(f$ests, c("txt_est", "txt_ci_lo", "txt_ci_hi", "con_est", "con_ci_lo", "con_ci_hi",
                         "abs_est", "abs_ci_lo", "abs_ci_hi", "abs_pval",
                         "rel_est", "rel_ci_lo", "rel_ci_hi", "rel_pval"))
  # same as calling ltmle directly
  dd <- data.table::data.table(male = d$male, age = d$age, A = d$studyarm,
                               C = ltmle::BinaryToCensoring(is.censored = is.na(d$y)), Y = d$y)
  fit <- suppressMessages(ltmle::ltmle(dd, Anodes = "A", Cnodes = "C", Ynodes = "Y", abar = list(1, 0),
                                       variance.method = "ic", id = d$community_code, estimate.time = FALSE))
  s <- summary(fit)$effect.measures
  # estimates: ltmle's, unchanged
  expect_identical(f$ests$txt_est, unname(s$treatment$estimate))
  expect_identical(f$ests$con_est, unname(s$control$estimate))
  expect_identical(f$ests$abs_est, unname(s$ATE$estimate))
  expect_identical(f$ests$rel_est, unname(s$RR$estimate))
  # one IC row per community, named and in sorted id order; they reproduce ltmle's SE of the means
  expect_identical(rownames(f$ics$ic_means), sort(unique(d$community_code)))
  expect_equal(sqrt(stats::var(f$ics$ic_means[, "treatment"]) / f$ics$n), s$treatment$std.dev, tolerance = 1e-12)
})

# independent delta-method RR from the ltmle fit itself: gradient of log(M1 / M0) in the MSM
# coefficients (b0, b1), with M_a on the original scale of Y, applied to ltmle's fit$IC
direct_rr <- function(fit) {
  b <- as.numeric(fit$beta); IC <- as.matrix(fit$IC); n <- nrow(IC)
  yr <- if (isTRUE(fit$transformOutcome)) attr(fit$transformOutcome, "Yrange") else c(0, 1)
  y0 <- plogis(b[1]); y1 <- plogis(b[1] + b[2])
  m0 <- min(yr) + diff(yr) * y0; m1 <- min(yr) + diff(yr) * y1
  g <- c(diff(yr) * (y1 * (1 - y1) / m1 - y0 * (1 - y0) / m0), diff(yr) * y1 * (1 - y1) / m1)
  se <- sqrt(drop(t(g) %*% stats::var(IC) %*% g) / n)
  q <- qt(0.975, n - 2); pfun <- function(z) pt(z, n - 2)     # t with n - 2 df, always
  c(rel_est = m1 / m0, rel_ci_lo = exp(log(m1 / m0) - q * se), rel_ci_hi = exp(log(m1 / m0) + q * se),
    rel_pval = 2 * pfun(-abs(log(m1 / m0) / se)))
}

test_that("non-binary outcomes: RR from the original-scale ICs equals a direct delta-method calculation", {
  d <- sim_crt(2)
  d$y_prop <- plogis((d$y_cont - 120) / 10)          # proportion in (0, 1): ltmle does not rescale
  for (y in c("y_cont", "y_prop")) for (id in list("community_code", NULL)) {
    expect_no_warning(f <- single_stage_tmle(d, y, arm_col = "studyarm", adj = "male", id_col = id,
                                             return_fit = TRUE))
    expect_false(f$fit$binaryOutcome)
    expect_null(summary(f$fit)$effect.measures$RR)
    expect_false(anyNA(f$ests))
    expect_equal(unlist(f$ests[c("rel_est", "rel_ci_lo", "rel_ci_hi", "rel_pval")]), direct_rr(f$fit),
                 tolerance = 1e-10)
    expect_equal(f$ests$rel_est, f$ests$txt_est / f$ests$con_est, tolerance = 1e-12)
  }
  # outcome outside [0, 1] is rescaled by ltmle; means and additive effect still from ltmle's summary
  f <- single_stage_tmle(d, "y_cont", arm_col = "studyarm", id_col = "community_code")
  expect_equal(f$ests$txt_est, unname(f$ics$est["treatment"]), tolerance = 1e-12)
  expect_equal(f$ests$abs_est, unname(f$ics$est["ATE"]), tolerance = 1e-12)
})

test_that("binary outcomes: ltmle's RR estimate; CI and p-value from the ICs with t(n - 2)", {
  d <- sim_crt(4)
  for (id in list("community_code", NULL)) {
    f <- single_stage_tmle(d, "y", arm_col = "studyarm", adj = c("male", "age"), id_col = id, return_fit = TRUE)
    rr <- summary(f$fit)$effect.measures$RR
    expect_identical(f$ests$rel_est, unname(rr$estimate))
    expect_equal(unlist(f$ests[c("rel_est", "rel_ci_lo", "rel_ci_hi", "rel_pval")]), direct_rr(f$fit),
                 tolerance = 1e-10)
    # the SE is ltmle's (to rounding); only the reference distribution differs
    n <- nrow(as.matrix(f$fit$IC))
    expect_equal((log(f$ests$rel_ci_hi) - log(f$ests$rel_est)) / qt(0.975, n - 2), rr$std.dev, tolerance = 1e-10)
  }
})

test_that("means and additive effect: ltmle's estimates, CIs with t(n - 2) from the ICs, bounded", {
  d <- sim_crt(5)
  for (id in list("community_code", NULL)) {                       # J = 16 clusters; or n > 100 rows
    f <- single_stage_tmle(d, "y", arm_col = "studyarm", adj = "male", id_col = id, return_fit = TRUE)
    s <- summary(f$fit)$effect.measures
    n <- f$ics$n; q <- qt(0.975, n - 2)
    if (is.null(id)) expect_gt(n, 100)                              # t also where ltmle would use the normal
    for (k in c("treatment", "control")) {
      pre <- c(treatment = "txt", control = "con")[[k]]
      se <- sqrt(var(f$ics$ic_means[, k]) / n)
      expect_equal(se, s[[k]]$std.dev, tolerance = 1e-10)
      ci <- pmin(pmax(s[[k]]$estimate + c(-1, 1) * q * se, 0), 1)
      expect_equal(unname(unlist(f$ests[paste0(pre, c("_ci_lo", "_ci_hi"))])), unname(ci), tolerance = 1e-12)
    }
    se <- sqrt(var(f$ics$ic_means[, "treatment"] - f$ics$ic_means[, "control"]) / n)
    expect_equal(f$ests$abs_ci_hi, min(1, unname(s$ATE$estimate) + q * se), tolerance = 1e-12)
    expect_equal(f$ests$abs_pval, 2 * pt(-abs(unname(s$ATE$estimate) / se), n - 2), tolerance = 1e-12)
  }
})

test_that("non-binary outcome with a mean <= 0: rel_* NA with a warning", {
  d <- sim_crt(2)
  d$y_neg <- d$y_cont - 200
  expect_warning(expect_warning(f <- single_stage_tmle(d, "y_neg", arm_col = "studyarm", id_col = "community_code"),
                                "relative effect undefined"),
                 "single_stage_tmle\\(\\) returned NA for: rel_est, rel_ci_lo, rel_ci_hi, rel_pval")
  expect_true(all(is.na(f$ests[c("rel_est", "rel_ci_lo", "rel_ci_hi", "rel_pval")])))
  expect_false(anyNA(f$ests[c("txt_est", "con_est", "abs_est", "abs_ci_lo", "abs_pval")]))
})

test_that("binary outcomes return no NA and no warning", {
  d <- sim_crt(7)
  expect_no_warning(f <- single_stage_tmle(d, "y", arm_col = "studyarm", id_col = "community_code"))
  expect_false(anyNA(f$ests))
  expect_no_warning(m <- single_stage_mean(d, "y", id_col = "community_code"))
})

test_that("single_stage_mean matches ltmle without a treatment node", {
  d <- sim_crt(3)
  m <- single_stage_mean(d, "y", adj = "male", id_col = "community_code")
  dd <- data.table::data.table(male = d$male, C = ltmle::BinaryToCensoring(is.censored = is.na(d$y)), Y = d$y)
  fit <- suppressMessages(ltmle::ltmle(dd, Anodes = NULL, abar = NULL, Cnodes = "C", Ynodes = "Y",
                                       variance.method = "ic", id = d$community_code, estimate.time = FALSE))
  expect_named(m, c("prev_est", "prev_ci_lo", "prev_ci_hi"))
  sm <- summary(fit)$treatment
  expect_identical(m$prev_est, unname(sm$estimate))
  n <- length(fit$IC$tmle)                                         # 16 communities
  expect_equal(c(m$prev_ci_lo, m$prev_ci_hi),
               pmin(pmax(unname(sm$estimate) + c(-1, 1) * qt(0.975, n - 2) * sm$std.dev, 0), 1), tolerance = 1e-12)
})

test_that("cnode = FALSE needs complete outcomes; reserved names are rejected", {
  d <- sim_crt(4)
  expect_error(single_stage_tmle(d, "y", arm_col = "studyarm", cnode = FALSE), "without missing")
  d$A <- 1
  expect_error(single_stage_tmle(d, "y", arm_col = "studyarm", adj = "A"), "reserved")
})

two_fits <- function(d, keep1 = NULL, keep0 = NULL) {
  d1 <- d[d$male == 1, ]; d0 <- d[d$male == 0, ]
  if (!is.null(keep1)) d1 <- d1[d1$community_code %in% keep1, ]
  if (!is.null(keep0)) d0 <- d0[d0$community_code %in% keep0, ]
  list(single_stage_tmle(d1, "y", arm_col = "studyarm", id_col = "community_code"),
       single_stage_tmle(d0, "y", arm_col = "studyarm", id_col = "community_code"))
}

test_that("ic_contrast gives the analysis code's result when the community sets are equal", {
  d <- sim_crt(5)
  f <- two_fits(d)
  h <- ic_contrast(f[[1]], f[[2]])
  expect_identical(rownames(h), c("diff_diff", "ratio_ratio"))
  expect_named(h, c("est", "ci_lo", "ci_hi", "pval"))
  # the computation of the analysis code's single_stage_heterogeneity() / get_inference_ratio()
  i1 <- f[[1]]$ics; i2 <- f[[2]]$ics
  rd_est <- as.numeric(i1$est["treatment"] - i1$est["control"] - (i2$est["treatment"] - i2$est["control"]))
  rd_ic <- as.numeric(i1$ic_means[, 2] - i1$ic_means[, 1] - (i2$ic_means[, 2] - i2$ic_means[, 1]))
  n <- length(rd_ic); se <- sqrt(stats::var(rd_ic) / n); q <- stats::qt(0.975, n - 2)
  expect_identical(h["diff_diff", "est"], rd_est)
  expect_identical(h["diff_diff", "ci_lo"], rd_est - q * se)
  expect_identical(h["diff_diff", "pval"], 2 * stats::pt(abs(rd_est / se), n - 2, lower.tail = FALSE))
  mu <- c(i1$est[c("control", "treatment")], i2$est[c("control", "treatment")])
  ic <- (-1 / mu[[1]]) * i1$ic_means[, 1] + (1 / mu[[2]]) * i1$ic_means[, 2] +
        (1 / mu[[3]]) * i2$ic_means[, 1] - (1 / mu[[4]]) * i2$ic_means[, 2]
  expect_identical(h["ratio_ratio", "est"], exp(log((mu[[2]] / mu[[1]]) / (mu[[4]] / mu[[3]]))))
  expect_identical(h["ratio_ratio", "ci_hi"],
                   exp(log((mu[[2]] / mu[[1]]) / (mu[[4]] / mu[[3]])) + q * sqrt(stats::var(ic) / n)))
  # rows are aligned by community id, not by position
  f2 <- f[[2]]; f2$ics$ic_means <- f2$ics$ic_means[rev(rownames(f2$ics$ic_means)), ]
  expect_identical(ic_contrast(f[[1]], f2), h)
})

test_that("ic_contrast uses t with J - 2 df also for more than 40 clusters", {
  d <- sim_crt(6, J = 50, m = 30)
  f <- two_fits(d)
  h <- ic_contrast(f[[1]], f[[2]])
  i1 <- f[[1]]$ics; i2 <- f[[2]]$ics
  rd_ic <- as.numeric(i1$ic_means[, 2] - i1$ic_means[, 1] - (i2$ic_means[, 2] - i2$ic_means[, 1]))
  n <- length(rd_ic); se <- sqrt(stats::var(rd_ic) / n)
  expect_equal(n, 50L)
  expect_equal(h["diff_diff", "ci_hi"], h["diff_diff", "est"] + stats::qt(0.975, n - 2) * se, tolerance = 1e-12)
  expect_equal(h["diff_diff", "pval"], 2 * stats::pt(abs(h["diff_diff", "est"] / se), n - 2, lower.tail = FALSE),
               tolerance = 1e-12)
})

test_that("ic_contrast stops when the community sets differ", {
  d <- sim_crt(6)
  cc <- sort(unique(d$community_code))
  # one fit missing a community
  f <- two_fits(d, keep1 = setdiff(cc, "c03"))
  expect_error(ic_contrast(f[[1]], f[[2]]), "different clusters.*only in fit2: c03")
  # each missing a different one (same number of rows, different sets)
  f <- two_fits(d, keep1 = setdiff(cc, "c03"), keep0 = setdiff(cc, "c07"))
  expect_error(ic_contrast(f[[1]], f[[2]]), "only in fit1: c07; only in fit2: c03")
  # fits without cluster ids
  g <- single_stage_tmle(d, "y", arm_col = "studyarm")
  expect_error(ic_contrast(g, g), "id_col")
})

test_that("return_fit = TRUE adds the ltmle fit and changes nothing else", {
  d <- sim_crt(8)
  a <- single_stage_tmle(d, "y", arm_col = "studyarm", id_col = "community_code")
  b <- single_stage_tmle(d, "y", arm_col = "studyarm", id_col = "community_code", return_fit = TRUE)
  expect_identical(b[c("ests", "ics")], a)
  expect_s3_class(b$fit, "ltmleEffectMeasures")
  expect_null(a$fit)
})
