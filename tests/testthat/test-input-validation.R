# Tests for input validation messages.

test_that("Stage 2 errors on missing required columns", {
  setup <- get_cluster_input()
  d <- setup$data
  d_no <- data.table::copy(d); d_no[, Y := NULL]
  expect_error(stage2_tmle(data = d_no, effect = "difference"), "missing required columns.*Y")
})

test_that("Stage 2 errors when U is not all 1", {
  setup <- get_cluster_input()
  d <- setup$data
  d[1, U := 2]
  expect_error(stage2_tmle(data = d, effect = "difference"),
               "U.*must equal 1")
})

test_that("Stage 2 errors on non-binary A", {
  setup <- get_cluster_input()
  d <- setup$data
  d[1, A := 2]
  expect_error(stage2_tmle(data = d, effect = "difference"),
               "A.*binary")
})

test_that("Stage 2 errors on break_match = FALSE without pair column", {
  setup <- get_cluster_input()
  d <- setup$data
  d[, pair := NULL]
  expect_error(stage2_tmle(data = d, effect = "difference", break_match = FALSE),
               "pair.*column")
})

test_that("Stage 1 errors on missing covariate column", {
  expect_error(stage1_tmle(
    data = data.table::data.table(id = 1:5, A = 0, Delta = 1, Y = 0),
    ind_cov = c("nonexistent"), clust_cov = character(0)
  ), "missing required columns")
})

test_that("stage2_tmle computes missing weights and U, and checks supplied weights", {
  setup <- get_cluster_input()
  d <- setup$data
  full <- stage2_tmle(d, effect = "difference")
  d_min <- data.table::copy(d)[, c("alpha", "U") := NULL]
  expect_identical(stage2_tmle(d_min, effect = "difference"), full)          # alpha = 1, U = 1 added
  expect_identical(names(d_min), setdiff(names(d), c("alpha", "U")))        # the input is not changed
  d_bad <- data.table::copy(d)[, alpha := 2]
  expect_error(stage2_tmle(d_bad, effect = "difference"), "sum to 60, not to the number of clusters \\(30\\)")
  # cluster-level data at the individual level: n_indv
  d_i <- data.table::copy(d)[, alpha := NULL]
  expect_error(stage2_tmle(d_i, effect = "difference", level = "individual"), "n_indv")
  d_i[, n_indv := nIndv]
  expect_equal(stage2_tmle(d_i, effect = "difference", level = "individual")$est,
               stage2_tmle(add_weights(d_i, level = "individual"), effect = "difference", level = "individual")$est)
})

test_that("add_weights: individual-level data at the individual level give alpha = 1 and correct arm means", {
  set.seed(1)
  J <- 20; m <- sample(20:80, J, replace = TRUE); id <- rep(seq_len(J), m)
  d <- data.table::data.table(id = id, A = rep(rep(0:1, J / 2), m))
  d[, Y := rbinom(.N, 1, 0.3 + 0.2 * A)]
  w <- add_weights(d, level = "individual")
  expect_true(all(w$alpha == 1))
  r <- stage2_tmle(d, effect = "difference", level = "individual")
  expect_equal(c(r$con_est, r$txt_est), d[, mean(Y), keyby = A]$V1, tolerance = 1e-8)
  # at the cluster level: the mean of the cluster means
  rc <- stage2_tmle(d, effect = "difference", level = "cluster")
  expect_equal(rc$txt_est, d[A == 1, mean(Y), by = id][, mean(V1)], tolerance = 1e-8)
  expect_identical(add_weights(d, level = "cluster")$alpha, 1 / m[id])
})
