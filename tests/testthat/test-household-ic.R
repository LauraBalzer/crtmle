# Tests for household_ic(): cluster totals of observation-level IC values, times
# (number of clusters / number of observations), one row per cluster in sorted-id order.

test_that("household_ic: NULL id is a pass-through", {
  m <- matrix(rnorm(20), ncol = 2)
  expect_identical(crtmle:::household_ic(m, id = NULL), m)
})

test_that("household_ic: sums within cluster and scales by n_clusters/n_rows", {
  # 4 records in 2 clusters; sums within cluster, then * 2/4 = 1/2.
  ic <- matrix(c(1, 2, 3, 4), ncol = 1)
  ids <- c(1, 1, 2, 2)
  out <- crtmle:::household_ic(ic, ids)
  expect_equal(unname(as.vector(out)), c(3 * 0.5, 7 * 0.5))
})

test_that("household_ic: errors when id length mismatches", {
  ic <- matrix(1:6, ncol = 2)
  expect_error(
    crtmle:::household_ic(ic, id = c(1, 2)),
    "must equal the number of rows"
  )
})

test_that("household_ic: coerces a vector to a 1-column matrix", {
  ic <- c(1, 2, 3, 4)
  ids <- c(1, 1, 2, 2)
  out <- crtmle:::household_ic(ic, ids)
  expect_true(is.matrix(out))
  expect_equal(ncol(out), 1)
  expect_equal(unname(as.vector(out)), c(3 * 0.5, 7 * 0.5))
})

test_that("household_ic: clusters in sorted-id order, several columns, character ids", {
  ic <- cbind(a = c(1, 10, 2, 20, 3), b = c(-1, 0.5, 4, 0, 2))
  ids <- c("z", "b", "z", "b", "m")              # 3 clusters, 5 observations
  out <- crtmle:::household_ic(ic, ids)
  expect_identical(dim(out), c(3L, 2L))
  expect_identical(colnames(out), c("a", "b"))
  # sorted ids: b, m, z
  expect_equal(out[, "a"], c(30, 3, 3) * 3 / 5)
  expect_equal(out[, "b"], c(0.5, 2, 3) * 3 / 5)
})

test_that("household_ic: unnamed columns are named V1, V2, ...; one observation per cluster", {
  ic <- matrix(c(1, 2, 3, 4, 5, 6), ncol = 2)
  out <- crtmle:::household_ic(ic, c(3, 1, 2))
  expect_identical(colnames(out), c("V1", "V2"))
  expect_equal(unname(out), unname(ic[c(2, 3, 1), ]))   # J / N = 1
})
