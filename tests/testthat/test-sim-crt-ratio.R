# Tests for sim_crt_ratio() and sim_crt_ratio_truth(), the port of generate_data.R from
# github.com/jznakato/multi-level-mediation-missingness. The reference numbers below were computed
# with the original code (get_full_data(), get_truth() at commit 0a65624), same seeds and arguments.

test_that("sim_crt_ratio: shape, columns and coding", {
  set.seed(1)
  d <- sim_crt_ratio(J = 6, n_mean = 40, n_sd = 4)
  expect_s3_class(d, "data.table")
  expect_identical(names(d), c("id", "n", "E1", "E2", "W1", "W2", "W3", "A", "M", "Y1", "Y2"))
  expect_identical(sort(unique(d$id)), as.numeric(1:6))
  expect_true(all(d[, .N, by = id]$N == d[, n[1], by = id]$V1))
  # half the clusters per arm, A constant within cluster, cluster covariates constant within cluster
  cl <- d[, .(A = unique(A), E1 = length(unique(E1)), E2 = length(unique(E2))), by = id]
  expect_identical(nrow(cl), 6L)
  expect_identical(sum(cl$A), 3)
  expect_true(all(cl$E1 == 1 & cl$E2 == 1))
  expect_true(all(d$M %in% 0:1) && all(d$Y1 %in% 0:1) && all(d$Y2 %in% 0:1))
  expect_true(all(d$Y1 <= d$M))                     # risk status seen only among the screened
  expect_true(all(d$Y2 <= d$Y1))                    # outcome only among the screened at risk
  expect_error(sim_crt_ratio(J = 5), "even")
})

test_that("sim_crt_ratio: counterfactual columns agree with the observed ones", {
  set.seed(2)
  d <- sim_crt_ratio(J = 4, n_mean = 50, n_sd = 5, counterfactuals = TRUE)
  expect_identical(names(d), c("id", "n", "E1", "E2", "W1", "W2", "W3", "M_1", "M_0", "Y1_star",
                               "Y2_1", "Y2_0", "A", "M", "Y1", "Y2"))
  expect_identical(d$M, ifelse(d$A == 1, d$M_1, d$M_0))
  expect_identical(d$Y1, d$Y1_star * d$M)
  expect_identical(d$Y2, ifelse(d$A == 1, d$Y2_1, d$Y2_0))
  # the same draws without the counterfactual columns
  set.seed(2)
  d0 <- sim_crt_ratio(J = 4, n_mean = 50, n_sd = 5)
  expect_identical(d0, d[, names(d0), with = FALSE])
})

test_that("sim_crt_ratio: reproducible with a seed", {
  set.seed(11); a <- sim_crt_ratio(J = 4, n_mean = 30, n_sd = 3, effect = FALSE)
  set.seed(11); b <- sim_crt_ratio(J = 4, n_mean = 30, n_sd = 3, effect = FALSE)
  expect_identical(a, b)
})

test_that("sim_crt_ratio: agrees with the original code (seed 2026)", {
  set.seed(2026)
  d <- sim_crt_ratio(J = 4, n_mean = 30, n_sd = 3, counterfactuals = TRUE)
  expect_identical(nrow(d), 119L)
  expect_identical(c(sum(d$n), sum(d$A), sum(d$M), sum(d$Y1), sum(d$Y2), sum(d$Y1_star), sum(d$Y2_1), sum(d$Y2_0)),
                   c(3553, 62, 59, 31, 26, 55, 27, 23))
  expect_equal(c(sum(d$E1), sum(d$W1), sum(d$W2)),
               c(-66.61091971216921, 3.80320608248454, -1.80063685454388), tolerance = 1e-12)
})

test_that("sim_crt_ratio_truth: agrees with the original code; no effect under the null", {
  set.seed(7)
  tr <- sim_crt_ratio_truth(J = 30, n_mean = 40, n_sd = 4)
  expect_identical(names(tr), c("EYc_1", "EYc_0", "RD"))
  expect_equal(unlist(tr[1:2]), c(EYc_1 = 0.410646214752611, EYc_0 = 0.365515286834565), tolerance = 1e-12)
  expect_identical(tr$RD, tr$EYc_1 - tr$EYc_0)
  set.seed(7)
  tr0 <- sim_crt_ratio_truth(J = 30, n_mean = 40, n_sd = 4, effect = FALSE)
  expect_equal(tr0$EYc_1, 0.218188214580024, tolerance = 1e-12)
  expect_identical(tr0$RD, 0)
})

test_that("sim_crt_ratio: reproduces the paper's datasets (Nakato et al. 2026, J = 50, both designs)", {
  # The code used for the paper: set.seed(423), then for each trial sim_crt_ratio(J = 50) and one sample(50)
  # (its Stage 2 fold draw). The reference numbers are the first two trials' unadjusted Stage 2 estimates
  # (Stage 1 "screened", "eligible", unadjusted ratio) stored in main_J50_rep1000.Rdata and
  # null_J50_rep1000.Rdata of github.com/jznakato/multi-level-mediation-missingness. The outcome model uses E2
  # for both cluster covariates (E1 = E2) and the null design drops the W3 terms from screening and flips W3's
  # sign in the outcome, as in that code.
  dm <- function(y) mean(y$v[y$A == 1]) - mean(y$v[y$A == 0])
  ests <- function(d) c(dm(d[M == 1, .(v = mean(Y2), A = A[1]), by = id]),
                        dm(d[Y1 == 1, .(v = mean(Y2), A = A[1]), by = id]),
                        dm(d[, .(v = mean(Y2) / mean(Y1[M == 1]), A = A[1]), by = id]))
  ref <- list(main = rbind(c(-0.0308825222404278, -0.0514932861637265, 0.0112676462056578),
                           c(0.0120832880476966, -0.00316973315313107, 0.0348862941880237)),
              null = rbind(c(-0.00741072431741277, 0.00167565125156843, -0.00271488389634952),
                           c(-0.00131364366817216, 0.00191246093637448, 0.00452431893070443)))
  for (g in names(ref)) {
    set.seed(423)
    for (r in 1:2) {
      d <- sim_crt_ratio(J = 50, effect = g == "main")
      expect_equal(ests(d), ref[[g]][r, ], tolerance = 1e-12)
      invisible(sample(50))
    }
  }
})

test_that("sim_crt_ratio_truth: reproduces the paper's true values (seed 423, 5000 clusters)", {
  skip_on_cran()
  set.seed(423)
  expect_equal(unlist(sim_crt_ratio_truth(J = 5000)[1:2]),
               c(EYc_1 = 0.367913659322444, EYc_0 = 0.325074878359639), tolerance = 1e-12)
  set.seed(423)
  expect_equal(unlist(sim_crt_ratio_truth(J = 5000, effect = FALSE)[1:2]),
               c(EYc_1 = 0.176506135315705, EYc_0 = 0.176506135315705), tolerance = 1e-12)
})
