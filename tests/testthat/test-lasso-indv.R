# q_form / g_form = "lasso" and individual-level Stage 2 data.
# Parity with the analysis code's Stage2() (stage2.R/tmle.R/aps.R) on simulated data is checked
# outside the package (bit-identical for individual-level targets, V = 10, APS with
# glm/step/lasso candidates, forced multi-covariate adjustment, and fixed lasso Q/g); these tests
# pin the package's own behaviour.

sim_indv <- function(seed, J = 40, m = 25) {
  set.seed(seed)
  id <- rep(seq_len(J), each = m)
  A  <- rep(rep(c(1L, 0L), J / 2), each = m)
  u  <- rep(rnorm(J, 0, 0.3), each = m)
  n  <- J * m
  d  <- data.frame(id = id, A = A, U = 1, alpha = 1,
                   age = round(runif(n, 15, 60)), male = rbinom(n, 1, 0.5),
                   audit = rpois(n, 3))
  d$Y <- rbinom(n, 1, plogis(-0.6 + 0.4 * d$A + 0.3 * d$male - 0.02 * (d$age - 35) + 0.1 * d$audit + u))
  d
}

test_that("q_form = 'lasso' fits a glm on the screened columns", {
  skip_if_not_installed("glmnet")
  skip_if_not_installed("SuperLearner")
  d <- sim_indv(1)
  W <- c("age", "male", "audit")
  set.seed(11)
  fit <- crtmle:::do_init_qbar(d, q_adj = W, q_form = "lasso")
  # same screen by hand, same random-number stream
  set.seed(11)
  tt <- d[, c(W, "A", "Y")]
  X <- subset(tt, select = -Y)
  keep <- SuperLearner::screen.glmnet(Y = tt$Y, X = X, family = list(family = "binomial"))
  cols <- names(X)[keep | names(X) == "A"]                         # A always kept
  ref <- suppressWarnings(stats::glm(Y ~ ., family = "binomial",
                                     data = d[, c(cols, "Y")], weights = d$alpha))
  expect_equal(unname(coef(fit$glm_out)), unname(coef(ref)), tolerance = 0)
  expect_equal(fit$train$QbarAW, unname(stats::predict(ref, type = "response")), tolerance = 0)
  expect_equal(fit$q_form, "lasso")
})

test_that("q_form = 'lasso' always keeps A, and keeps a single screened column", {
  skip_if_not_installed("glmnet")
  skip_if_not_installed("SuperLearner")
  # no treatment effect: the screen alone tends to drop A
  set.seed(3)
  n <- 600
  d <- data.frame(A = rbinom(n, 1, 0.5), x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n), alpha = 1)
  d$Y <- rbinom(n, 1, plogis(1.5 * d$x1))
  dropped_A <- 0
  for (s in 1:20) {
    set.seed(s)
    tt <- d[, c("x1", "x2", "x3", "A", "Y")]
    by_screen <- crtmle:::screen_lasso(tt)
    if (!"A" %in% by_screen) dropped_A <- dropped_A + 1
    set.seed(s)
    fit <- crtmle:::do_init_qbar(d, q_adj = c("x1", "x2", "x3"), q_form = "lasso")
    expect_true("A" %in% names(coef(fit$glm_out)))
    # every screened column is in the model, also when only one passes
    expect_true(all(setdiff(by_screen, "A") %in% names(coef(fit$glm_out))))
  }
  expect_gt(dropped_A, 0)                    # the case the change is about did occur
})

test_that("g_form = 'lasso' predicts from glmnet at the smallest lambda", {
  skip_if_not_installed("glmnet")
  d <- sim_indv(2)
  W <- c("age", "male", "audit")
  fit <- crtmle:::get_clever_cov(d, g_adj = W, g_form = "lasso")
  Xl <- stats::model.matrix(~ -1 + ., d[, W])
  ref <- glmnet::glmnet(x = Xl, y = d$A, weights = d$alpha, family = "binomial", alpha = 1, nlambda = 100)
  ps <- pmin(pmax(as.vector(stats::predict(ref, newx = Xl, type = "response", s = min(ref$lambda))), 0.025), 0.975)
  expect_equal(fit$train$pscore, ps, tolerance = 0)
  expect_true(inherits(fit$p_out, "glmnet"))
})

test_that("stage2_tmle accepts individual-level data with id clusters and lasso APS candidates", {
  skip_if_not_installed("glmnet")
  skip_if_not_installed("SuperLearner")
  d <- sim_indv(3)
  covs <- c("age", "male", "audit"); forms <- c("glm", "step", "lasso")
  run <- function() {
    set.seed(5)
    suppressWarnings(stage2_tmle(d, effect = "ratio", level = "individual", aps = TRUE,
                                 outcome_adj = covs, outcome_form = forms,
                                 pscore_adj = covs, pscore_form = forms, V = 10))
  }
  r1 <- run(); r2 <- run()
  expect_identical(r1, r2)                       # reproducible given the seed
  expect_true(is.finite(r1$est) && is.finite(r1$se))
  expect_true(r1$q_form %in% c("glm", "step", "lasso"))
  # no nIndv column is needed for individual-level data (as in the analysis code)
  expect_false("nIndv" %in% names(d))
})

test_that("unknown q_form / g_form values are rejected", {
  d <- sim_indv(4)
  expect_error(crtmle:::do_init_qbar(d, q_adj = "age", q_form = "mars.corP"))
  expect_error(crtmle:::get_clever_cov(d, g_adj = "age", g_form = "nonsense"))
})

test_that("mars: earth with the SL.earth settings, for the outcome regression and the propensity score", {
  skip_if_not_installed("earth")
  d <- sim_indv(6)
  q <- crtmle:::do_init_qbar(d, q_adj = c("age", "male"), q_form = "mars")
  X <- as.data.frame(d[, c("age", "male", "A")])
  ref <- earth::earth(x = X, y = d$Y, weights = d$alpha, degree = 2, penalty = 3, nk = max(21, 2 * 3 + 1),
                      pmethod = "backward", nfold = 0, ncross = 1, minspan = 0, endspan = 0,
                      glm = list(family = binomial))
  expect_identical(q$train$QbarAW, as.numeric(predict(ref, newdata = X, type = "response")))
  X1 <- X; X1$A <- 1
  expect_identical(q$train$Qbar1W, as.numeric(predict(ref, newdata = X1, type = "response")))
  g <- crtmle:::get_clever_cov(d, g_adj = c("age", "male"), g_form = "mars")
  expect_true(inherits(g$p_out, "earth"))
  expect_true(all(g$train$pscore >= 0.025 & g$train$pscore <= 0.975))
  r <- suppressWarnings(stage2_tmle(d, effect = "ratio", level = "individual", outcome_adj = c("age", "male"),
                                    outcome_form = "mars", pscore_adj = c("age", "audit"), pscore_form = "mars"))
  expect_true(is.finite(r$est) && is.finite(r$se))
  expect_identical(r$q_form, "mars")
})

test_that("mars: A is always a main term of the outcome regression", {
  skip_if_not_installed("earth")
  n_refit <- 0
  for (s in 1:20) {
    set.seed(s); J <- 30
    d <- data.frame(id = 1:J, U = 1, alpha = 1, A = rep(0:1, J / 2), W1 = rnorm(J), W2 = rnorm(J))
    d$Y <- plogis(-0.3 + 0.05 * d$A + 0.8 * d$W1 + rnorm(J, 0, 0.3))   # a weak arm effect: MARS tends to drop A
    q <- crtmle:::do_init_qbar(d, q_adj = c("W1", "W2"), q_form = "mars")
    if (inherits(q$glm_out, "crtmle_mars_A")) {
      n_refit <- n_refit + 1
      expect_false(is.na(stats::coef(q$glm_out$glm)[["A"]]))
      # the refit is a glm on A and MARS's selected basis functions
      expect_equal(unname(q$train$Qbar1W - q$train$Qbar0W) != 0, rep(TRUE, J))
    } else {
      dirs <- q$glm_out$dirs[q$glm_out$selected.terms, , drop = FALSE]
      expect_true(any(dirs[, "A"] != 0 & rowSums(dirs != 0) == 1))
    }
  }
  expect_gt(n_refit, 0)
})
