# sim_study_balzer2023(), sim_study_nakato2026(): shape and reproducibility (quick runs). Agreement with the
# reproduce-paper vignette's loop at 306fd15 is checked outside the package.

test_that("sim_study_balzer2023: one row per estimator, reproducible", {
  skip_if_not_installed("nbpMatching")
  a <- sim_study_balzer2023(reps = 2, J = 10, n = 60, truth_J = 100, sl_library = "SL.glm", seed = 1)
  expect_identical(a$estimator, c("TMLE, pairs broken", "TMLE, pairs kept"))
  expect_named(a, c("estimator", "effect", "truth", "pt", "bias", "sd", "se", "se_over_sd", "coverage", "power"))
  expect_equal(nrow(attr(a, "reps")$difference), 2L)
  expect_identical(sim_study_balzer2023(reps = 2, J = 10, n = 60, truth_J = 100, sl_library = "SL.glm", seed = 1), a)
})

test_that("sim_study_nakato2026: one row per estimator, reproducible", {
  b <- sim_study_nakato2026(reps = 2, J = 10, n_mean = 60, n_sd = 5, truth_J = 200, seed = 1)
  expect_equal(nrow(b), 6L)
  expect_true(all(b$effect == "difference"))
  expect_true(all(is.finite(b$pt)))
  expect_identical(sim_study_nakato2026(reps = 2, J = 10, n_mean = 60, n_sd = 5, truth_J = 200, seed = 1), b)
})

test_that("sim_study_*(seed = 1) gives the results of the earlier default (seed = 1)", {
  skip_if_not_installed("nbpMatching")
  # fixtures/sim_study_seed1.rds: the same calls with the earlier default seed = 1 (computed before the seed
  # change; identical() on the machine that made it, a tolerance here for other platforms)
  ref <- readRDS(fixture_path("sim_study_seed1.rds"))
  b <- sim_study_balzer2023(reps = 2, J = 10, n = 60, truth_J = 100, sl_library = "SL.glm", seed = 1)
  n <- sim_study_nakato2026(reps = 2, J = 10, n_mean = 60, n_sd = 5, truth_J = 200, seed = 1)
  expect_equal(b, ref$b, tolerance = 1e-8)
  expect_equal(n, ref$n, tolerance = 1e-8)
})

test_that("sim_study_*() with a seed leave the caller's random-number state unchanged", {
  skip_if_not_installed("nbpMatching")
  run_b <- function(seed) sim_study_balzer2023(reps = 1, J = 10, n = 60, truth_J = 50, sl_library = "SL.glm", seed = seed)
  run_n <- function(seed) sim_study_nakato2026(reps = 1, J = 10, n_mean = 40, n_sd = 5, truth_J = 50, seed = seed)
  for (run in list(run_b, run_n)) {
    set.seed(7)
    before <- .Random.seed
    run(3)
    expect_identical(.Random.seed, before)
    # also when there was no .Random.seed before the call
    rm(".Random.seed", envir = globalenv())
    run(3)
    expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
    # the same seed gives the same results, whatever the caller's state
    set.seed(1); a1 <- run(3)
    set.seed(2); a2 <- run(3)
    expect_identical(a1, a2)
  }
})

test_that("sim_study_*(seed = NULL) sets no seed: results follow the caller's stream", {
  skip_if_not_installed("nbpMatching")
  run_b <- function(seed) sim_study_balzer2023(reps = 1, J = 10, n = 60, truth_J = 50, sl_library = "SL.glm", seed = seed)
  run_n <- function(seed) sim_study_nakato2026(reps = 1, J = 10, n_mean = 40, n_sd = 5, truth_J = 50, seed = seed)
  for (run in list(run_b, run_n)) {
    # seed = NULL after set.seed(s) equals seed = s
    set.seed(5); a <- run(NULL); after_null <- .Random.seed
    b <- run(5)
    expect_identical(a, b)
    # the stream advances by the simulation alone: the same end state every time from set.seed(5), and not the
    # start state (nothing restores it)
    set.seed(5); before <- .Random.seed
    run(NULL)
    expect_identical(.Random.seed, after_null)
    expect_false(identical(.Random.seed, before))
    # a different stream gives different results
    set.seed(6); expect_false(identical(run(NULL), a))
  }
})
