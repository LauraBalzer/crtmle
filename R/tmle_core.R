# Core TMLE machinery for Stage 2: initial outcome regression, propensity
# score, fluctuation parameter, targeting step, and the do_tmle() wrapper.
#
# These functions assume the input data has already been normalised:
#   - column 'Y' for the (cluster-level or individual-level) outcome
#   - column 'A' for the treatment indicator
#   - column 'alpha' for analysis weights
#   - column 'U' = 1 as a dummy adjustment variable for the unadjusted estimator
#   - column 'id' for cluster identity
#
# Outputs are returned with augmented columns rather than mutated in place;
# data.table copies are used at entry to keep semantics clear.


#' Initial estimation of E(Y | A, W)
#'
#' Fits a regression of `Y` on `A` and the chosen adjustment variables and
#' returns predicted Qbar(A,W), Qbar(1,W), Qbar(0,W). The form of the
#' regression is controlled by `q_form`:
#'
#' * `"glm"` — main-terms logistic GLM (Stage 2 outcome is scaled to `[0,1]`)
#' * `"step"` — `stats::step()` on the main-terms GLM
#' * `"step.interaction"` — `step()` with full pairwise interactions
#' * `"lasso"` — main-terms logistic GLM on `A` and the `q_adj` columns kept by
#'   a LASSO screen, `SuperLearner::screen.glmnet()` (10-fold
#'   `glmnet::cv.glmnet()`, so it draws random numbers). **`A` is always in
#'   the model**, unpenalized, whatever the screen keeps (in the original
#'   analysis code the screen could drop `A`, and a single kept column was
#'   lost, giving an intercept-only fit). Needs the suggested packages
#'   `glmnet` and `SuperLearner`.
#'
#' * `"mars"` — multivariate adaptive regression splines, `earth::earth()`
#'   with the settings of `SuperLearner::SL.earth()` (degree 2, penalty 3,
#'   backward pruning), on `A` and the `q_adj` columns, as in the analysis
#'   code's `tmle.R` (binomial for a 0/1 outcome, gaussian otherwise). **`A`
#'   is always a main term:** MARS can prune `A` (or keep it only in
#'   interactions); then the final regression is refitted as a glm on `A` and
#'   the basis functions MARS selected (the analysis code kept MARS's fit, so
#'   `A` could be dropped). When MARS keeps `A` as a main term, the fit is
#'   MARS's own, as in the analysis code. Needs the suggested package `earth`.
#'
#' The analysis code's `"mars.corP"` (MARS after a correlation screen) is not
#' included.
#'
#' @param train Data with `Y`, `A`, `alpha`, and the columns named in `q_adj`.
#' @param q_adj Character vector of adjustment-variable column names, or `'U'`.
#' @param q_form One of `"glm"`, `"step"`, `"step.interaction"`, `"lasso"`,
#'   `"mars"`. Default `"glm"`.
#' @param q_out Pre-fit regression object, e.g., from a previous training fold.
#'   If supplied, no new fit is performed.
#' @param verbose Logical.
#'
#' @return A list with `q_adj`, `q_form`, `glm_out` (the fit), and a
#'   `data.table` `train` augmented with columns `QbarAW`, `Qbar1W`, `Qbar0W`.
#' @keywords internal
do_init_qbar <- function(train, q_adj, q_form = "glm", q_out = NULL,
                         verbose = FALSE) {
  q_form <- match.arg(q_form, c("glm", "step", "step.interaction", "lasso", "mars"))
  if (q_form == "mars") need_suggested("earth", "q_form = \"mars\"")
  train <- as_dt_copy(train)
  if (is.null(q_adj)) q_adj <- "U"

  train_temp <- as.data.frame(train[, c(q_adj, "A", "Y"), with = FALSE])
  X1 <- X0 <- train_temp
  X1$A <- 1; X0$A <- 0

  if (is.null(q_out)) {
    q_out <- suppressWarnings(stats::glm(
      Y ~ ., family = "binomial", data = train_temp, weights = train$alpha
    ))
    if (q_form == "step") {
      q_out <- stats::step(q_out, direction = "both", trace = 0, k = 2)
    } else if (q_form == "step.interaction") {
      q_out <- stats::step(q_out, scope = Y ~ .^2, direction = "both",
                           trace = 0, k = 2)
    } else if (q_form == "lasso") {
      # the screen selects among A and q_adj; A always stays in the (unpenalized) glm
      kept <- union("A", screen_lasso(train_temp))
      keep <- setdiff(names(train_temp), "Y")
      keep <- keep[keep %in% kept]
      train_temp <- as.data.frame(train[, c(keep, "Y"), with = FALSE])
      q_out <- suppressWarnings(stats::glm(
        Y ~ ., family = "binomial", data = train_temp, weights = train$alpha
      ))
    } else if (q_form == "mars") {
      q_out <- fit_mars(subset(train_temp, select = -Y), train$Y, train$alpha,
                        binary = sum(unique(train_temp$Y)) <= 2)
      q_out <- mars_keep_A(q_out, train_temp, train$alpha, binary = sum(unique(train_temp$Y)) <= 2)
    }
    vmsg(verbose, "do_init_qbar: %s fit complete", q_form)
  }

  pred <- if (inherits(q_out, "crtmle_mars_A")) predict_mars_A else stats::predict
  QbarAW <- as.numeric(pred(q_out, newdata = train_temp, type = "response"))
  Qbar1W <- as.numeric(pred(q_out, newdata = X1, type = "response"))
  Qbar0W <- as.numeric(pred(q_out, newdata = X0, type = "response"))

  train[, `:=`(QbarAW = QbarAW, Qbar1W = Qbar1W, Qbar0W = Qbar0W)]
  list(q_adj = q_adj, q_form = q_form, glm_out = q_out, train = train)
}


#' Propensity-score estimation and clever covariate construction
#'
#' Fits P(A = 1 | W) using the adjustment variables in `g_adj` and the
#' algorithm `g_form`, bounds the predicted pscore to `[0.025, 0.975]`, and
#' adds the clever covariates `H.1W = I(A=1)/g(1|W)`, `H.0W = I(A=0)/g(0|W)`,
#' `H.AW = H.1W - H.0W` to `train`.
#'
#' The bounding is a safety net; for a randomized trial with the correct
#' design g(1|W) = 0.5 and the bound never bites.
#'
#' @inheritParams do_init_qbar
#' @param g_adj Character vector of adjustment variables for the pscore.
#' @param g_form One of `"glm"`, `"step"`, `"step.interaction"`, `"lasso"`,
#'   `"mars"` (`earth::earth()`, binomial, the settings of
#'   `SuperLearner::SL.earth()`, as in the analysis code). `"lasso"` fits `glmnet::glmnet()` (binomial, `alpha = 1`, 100 lambdas)
#'   on the model matrix of `g_adj` and predicts at the smallest lambda; it
#'   needs at least two adjustment columns.
#' @param p_out Pre-fit pscore object. If supplied, no new fit is performed.
#' @param targeting If `FALSE`, the propensity score is unadjusted (`g_adj` and
#'   `g_form` are ignored): without the targeting step it enters only the
#'   influence curve, not the estimate.
#'
#' @return A list with `g_adj`, `g_form`, `p_out`, and `train` augmented with
#'   columns `pscore`, `H.1W`, `H.0W`, `H.AW`.
#' @keywords internal
get_clever_cov <- function(train, g_adj, g_form = "glm", p_out = NULL,
                           targeting = TRUE, verbose = FALSE) {
  if (!isTRUE(targeting)) { g_adj <- "U"; g_form <- "glm" }
  g_form <- match.arg(g_form, c("glm", "step", "step.interaction", "lasso", "mars"))
  if (g_form == "mars") need_suggested("earth", "g_form = \"mars\"")
  train <- as_dt_copy(train)
  if (is.null(g_adj)) g_adj <- "U"

  train_temp <- as.data.frame(train[, c(g_adj, "A"), with = FALSE])
  if (g_form == "lasso") {
    need_suggested("glmnet", "g_form = \"lasso\"")
    Xl <- stats::model.matrix(~ -1 + ., subset(train_temp, select = -A))
  }

  if (is.null(p_out)) {
    p_out <- suppressWarnings(stats::glm(
      A ~ ., family = "binomial", data = train_temp, weights = train$alpha
    ))
    if (g_form == "step") {
      p_out <- stats::step(p_out, direction = "both", trace = 0, k = 2)
    } else if (g_form == "step.interaction") {
      p_out <- stats::step(p_out, scope = A ~ .^2, direction = "both",
                           trace = 0, k = 2)
    } else if (g_form == "lasso") {
      p_out <- glmnet::glmnet(x = Xl, y = train$A, weights = train$alpha,
                              family = "binomial", alpha = 1, nlambda = 100)
    } else if (g_form == "mars") {
      p_out <- fit_mars(subset(train_temp, select = -A), train$A, train$alpha, binary = TRUE)
    }
    vmsg(verbose, "get_clever_cov: %s pscore fit complete", g_form)
  }

  pscore <- if (g_form == "lasso") {
    as.vector(stats::predict(p_out, newx = Xl, type = "response",
                             s = min(p_out$lambda)))
  } else {
    as.numeric(stats::predict(p_out, newdata = train_temp, type = "response"))
  }
  pscore <- pmin(pmax(pscore, 0.025), 0.975)
  A.train <- train$A
  H.1W <- A.train / pscore
  H.0W <- (1 - A.train) / (1 - pscore)
  H.AW <- H.1W - H.0W

  train[, `:=`(pscore = pscore, H.1W = H.1W, H.0W = H.0W, H.AW = H.AW)]
  list(g_adj = g_adj, g_form = g_form, p_out = p_out, train = train)
}


#' Fluctuation coefficient (TMLE targeting step)
#'
#' One-dimensional clever covariate is used for `goal = "RD"`; a two-
#' dimensional clever covariate is used for `"aRR"` and `"OR"` so that
#' relative effects can be targeted via the Delta method.
#'
#' Skips the update when within-arm variance is below `1e-4` (as in the
#' original analysis code).
#'
#' @param train Data augmented by `do_init_qbar()` and `get_clever_cov()`.
#' @param goal One of `"RD"`, `"aRR"`, `"OR"`.
#' @param verbose Logical.
#' @return A named numeric vector of fluctuation coefficients.
#' @keywords internal
get_epsilon <- function(train, goal, targeting = TRUE, verbose = FALSE) {
  goal <- match.arg(goal, c("RD", "aRR", "OR"))
  A <- train$A
  Y <- train$Y

  # no update (eps = 0) when targeting is switched off, or when an arm's outcome is (nearly) constant
  skip <- !targeting || (stats::var(Y[A == 1]) < 1e-4) | (stats::var(Y[A == 0]) < 1e-4)

  if (goal == "RD") {
    if (!skip) {
      fit <- suppressWarnings(stats::glm(
        Y ~ -1 + offset(stats::qlogis(train$QbarAW)) + train$H.AW,
        family = "binomial", weights = train$alpha
      ))
      eps <- fit$coefficients
    } else {
      eps <- 0
    }
    names(eps) <- "H.AW"
  } else {
    if (!skip) {
      fit <- suppressWarnings(stats::glm(
        Y ~ -1 + offset(stats::qlogis(train$QbarAW)) + train$H.0W + train$H.1W,
        family = "binomial", weights = train$alpha
      ))
      eps <- fit$coefficients
    } else {
      eps <- c(0, 0)
    }
    names(eps) <- c("H.0W", "H.1W")
  }
  vmsg(verbose, "get_epsilon: eps = %s", paste(round(eps, 6), collapse = ", "))
  eps
}


#' Targeted predictions Qbar*(A,W), Qbar*(1,W), Qbar*(0,W)
#'
#' Updates the initial Qbar predictions using the fluctuation coefficient
#' `eps`. For `goal = "RD"`, the one-dimensional update is applied; otherwise
#' the two-dimensional update.
#'
#' @inheritParams get_epsilon
#' @param eps Output of [get_epsilon()].
#' @return `train` augmented with columns `QbarAW.star`, `Qbar1W.star`, `Qbar0W.star`.
#' @keywords internal
do_targeting <- function(train, eps, goal) {
  goal <- match.arg(goal, c("RD", "aRR", "OR"))
  train <- as_dt_copy(train)

  g1W <- train$pscore
  g0W <- 1 - g1W

  if (goal == "RD") {
    QbarAW_star <- stats::plogis(stats::qlogis(train$QbarAW) + eps * train$H.AW)
    Qbar1W_star <- stats::plogis(stats::qlogis(train$Qbar1W) + eps / g1W)
    Qbar0W_star <- stats::plogis(stats::qlogis(train$Qbar0W) - eps / g0W)
  } else {
    QbarAW_star <- stats::plogis(
      stats::qlogis(train$QbarAW) + eps["H.0W"] * train$H.0W + eps["H.1W"] * train$H.1W
    )
    Qbar1W_star <- stats::plogis(stats::qlogis(train$Qbar1W) + eps["H.1W"] / g1W)
    Qbar0W_star <- stats::plogis(stats::qlogis(train$Qbar0W) + eps["H.0W"] / g0W)
  }
  train[, `:=`(QbarAW.star = QbarAW_star,
               Qbar1W.star = Qbar1W_star,
               Qbar0W.star = Qbar0W_star)]
  train
}


#' Master Stage 2 TMLE point estimator
#'
#' Runs the four-step TMLE: (1) initial Qbar, (2) clever covariate, (3)
#' fluctuation, (4) targeted predictions; the treatment-specific means and
#' their influence curves come from [get_ic_variance()], on the original
#' outcome scale (`scale_min`, `scale_max`).
#'
#' @param train Data already including `Y` (scaled to `[0,1]`), `A`, `alpha`,
#'   `id`, `U`, and any adjustment columns.
#' @param goal,target,q_adj,q_form,g_adj,g_form,q_out,p_out,scale_min,scale_max,doing_cv,verbose
#'   See the corresponding arguments of [stage2_tmle()].
#' @param return_ic Passed to [get_ic_variance()].
#' @return A list with the full fit metadata plus `psi1`, `psi0`, `ic` (the
#'   effect's IC), `var_psi1`, `var_psi0`, `var_pair`, `var_break`, `ics` (with
#'   `return_ic = TRUE`), and the augmented training data.
#' @keywords internal
do_tmle <- function(train, goal, target = "clust",
                    q_adj, q_form = "glm",
                    g_adj = NULL, g_form = "glm",
                    q_out = NULL, p_out = NULL,
                    scale_min = 0, scale_max = 1,
                    sample_effect = TRUE, targeting = TRUE, return_ic = FALSE,
                    doing_cv = FALSE, verbose = FALSE) {
  goal <- match.arg(goal, c("RD", "aRR", "OR"))
  target <- match.arg(target, c("clust", "indv"))

  q <- do_init_qbar(train = train, q_adj = q_adj, q_form = q_form,
                    q_out = q_out, verbose = verbose)
  train <- q$train

  g <- get_clever_cov(train = train, g_adj = g_adj, g_form = g_form,
                      p_out = p_out, targeting = targeting, verbose = verbose)
  train <- g$train

  eps <- get_epsilon(train = train, goal = goal, targeting = targeting, verbose = verbose)
  train <- do_targeting(train = train, eps = eps, goal = goal)

  variance_out <- get_ic_variance(
    goal = goal, target = target, vdata = train, sample_effect = sample_effect,
    scale_min = scale_min, scale_max = scale_max, return_ic = return_ic,
    doing_cv = doing_cv, verbose = verbose
  )

  list(
    train = train,
    q_adj = q$q_adj, q_form = q$q_form, q_out = q$glm_out,
    g_adj = g$g_adj, g_form = g$g_form, p_out = g$p_out,
    eps = eps, psi1 = variance_out$psi1, psi0 = variance_out$psi0, ic = variance_out$ic,
    var_psi1 = variance_out$var_psi1, var_psi0 = variance_out$var_psi0,
    var_pair = variance_out$var_pair, var_break = variance_out$var_break,
    ics = variance_out$ics
  )
}


#' Internal: MARS fit with the settings of `SuperLearner::SL.earth()`
#'
#' As the analysis code's `tmle.R`: `earth::earth(x, y, weights, degree = 2,
#' penalty = 3, nk = max(21, 2 * ncol(x) + 1), pmethod = "backward",
#' nfold = 0, ncross = 1, minspan = 0, endspan = 0)` with a binomial glm for a
#' 0/1 outcome and gaussian otherwise.
#' @keywords internal
fit_mars <- function(x, y, weights, binary) {
  earth::earth(x = x, y = y, weights = weights,
               degree = 2, penalty = 3,
               nk = max(21, 2 * ncol(x) + 1), pmethod = "backward", nfold = 0,
               ncross = 1, minspan = 0, endspan = 0,
               glm = list(family = if (binary) stats::binomial else stats::gaussian))
}


#' Internal: keep `A` as a main term in a MARS outcome regression
#'
#' If the MARS fit `fit` has a selected term in `A` alone, it is returned
#' unchanged. Otherwise (`A` pruned, or only in interactions) the final
#' regression is refitted as a glm (binomial for a 0/1 outcome, gaussian
#' otherwise; weights `alpha`) on `A` and the basis functions MARS selected,
#' returned with class `crtmle_mars_A` (predicted with [predict_mars_A()]).
#' @param fit An `earth` fit on the columns of `train_temp` other than `Y`.
#' @param train_temp The data: `A`, the adjustment columns and `Y`.
#' @keywords internal
mars_keep_A <- function(fit, train_temp, alpha, binary) {
  dirs <- fit$dirs[fit$selected.terms, , drop = FALSE]
  main_A <- any(dirs[, "A"] != 0 & rowSums(dirs != 0) == 1)
  if (main_A) return(fit)
  bx <- mars_basis(fit, train_temp)
  d <- data.frame(Y = train_temp$Y, A = train_temp$A, bx)
  g <- suppressWarnings(stats::glm(Y ~ ., family = if (binary) "binomial" else "gaussian", data = d,
                                   weights = alpha))
  structure(list(earth = fit, glm = g), class = "crtmle_mars_A")
}

#' Internal: the selected MARS basis functions (without the intercept) at `newdata`
#' @keywords internal
mars_basis <- function(fit, newdata) {
  x <- newdata[, colnames(fit$dirs), drop = FALSE]
  bx <- stats::model.matrix(fit, x = x)   # earth's model.matrix method
  bx <- bx[, colnames(bx) != "(Intercept)", drop = FALSE]
  if (ncol(bx)) colnames(bx) <- paste0("bx", seq_len(ncol(bx)))   # (paste0 of a zero-length index is "bx")
  bx
}

#' Internal: predictions of a `crtmle_mars_A` fit (MARS basis plus `A` as a main term)
#' @keywords internal
predict_mars_A <- function(object, newdata, type = "response") {
  d <- data.frame(A = newdata$A, mars_basis(object$earth, newdata))
  stats::predict(object$glm, newdata = d, type = type)
}
