#' Stage 2: cluster-level TMLE for the intervention effect
#'
#' Estimates the intervention effect given a cluster-level (or
#' individual-level) dataset whose outcome has already been adjusted for
#' missingness (e.g., by [stage1_mean()] in a Two-Stage workflow, or by the
#' user directly). Supports the additive effect (difference), the relative
#' effect (ratio) and the odds ratio; pair-matched and unmatched designs; cluster-level and
#' individual-level target effects.
#'
#' The TMLE is implemented as in Balzer et al. (2023) (step by step in the
#' paper's Supplementary Material): an initial
#' outcome regression updated with a two-dimensional (or one-dimensional for
#' RD) clever covariate. Adaptive Pre-specification (Balzer et al. 2016) is
#' available via `aps = TRUE` and selects the adjustment set that
#' minimizes the CV variance of the resulting TMLE.
#'
#' For `effect = "ratio"` and `"odds_ratio"`, warns when a ratio's denominator
#' is (near) zero: below 1e-6 times max(1, |numerator|).
#'
#' **Degrees of freedom.** Inference uses a t-distribution with \eqn{J - 2}
#' degrees of freedom (\eqn{J} independent units; with `break_match = FALSE`,
#' the number of pairs minus 1) when that is at most 40, and the normal
#' distribution above. This deliberately differs from Balzer et al. (2023) and
#' Nakato et al. (2026), which use the t-distribution with \eqn{N - 2} df
#' throughout: the package keeps the rule of the SEARCH analysis code, because
#' Stage 2 is used beyond the trials in those papers, including analyses with
#' many independent units. Above 40 df the two differ little (the 97.5%
#' quantile is 2.02 for t with 41 df, 1.96 for the normal). The single-stage
#' functions and [ic_contrast()] use t with \eqn{n - 2} df always; see
#' [single_stage_tmle()].
#'
#' @param data A `data.frame` / `data.table` with at least the columns `id`
#'   (cluster id), `A` (treatment, 0/1) and `Y` (outcome), the adjustment
#'   columns, and `pair` if the design is pair-matched and
#'   `break_match = FALSE`. The analysis weights `alpha` are computed with
#'   [add_weights()] when there is no `alpha` column; otherwise they must sum
#'   to the number of clusters (to the number of rows for individual-level
#'   data at the individual level; see [add_weights()]). Cluster-level data with
#'   `level = "individual"` and no `alpha` need the cluster sizes in a column
#'   `n_indv`. `U` (= 1, for the unadjusted estimator) is added if missing.
#'   The data are not changed in place.
#' @param effect The effect: `"ratio"` (the relative effect, the ratio of the
#'   two arm means; the default), `"difference"` (the additive effect) or
#'   `"odds_ratio"`. (Formerly `goal`:
#'   `"aRR"`, `"RD"`, `"OR"`.)
#' @param level The level of the effect: `"cluster"` (each cluster weighted
#'   equally, the default) or `"individual"` (each participant weighted
#'   equally). (Formerly `target`: `"clust"`, `"indv"`.)
#' @param aps If `TRUE`, run Adaptive Pre-specification: `outcome_adj` /
#'   `outcome_form` and `pscore_adj` / `pscore_form` then list the candidates
#'   (see below). (Formerly `do_data_adapt`.)
#' @param outcome_adj,outcome_form Adjustment for the outcome regression
#'   (formerly `q_adj`, `q_form`). With `aps = FALSE`: one set of column names
#'   (`"U"`, the default, for no adjustment) and one algorithm (`"glm"`,
#'   `"step"`, `"step.interaction"`, `"lasso"`, `"mars"`). With `aps = TRUE`: the
#'   candidate covariates and algorithms. The candidates are the unadjusted
#'   estimator, each covariate alone in a main-terms glm, and, when
#'   `outcome_form` is not just `"glm"`, all the covariates together with
#'   each algorithm in `outcome_form` (formerly built with `cand_adj()`).
#' @param pscore_adj,pscore_form The same for the propensity score (formerly
#'   `g_adj`, `g_form`, and the `cand_g_*` arguments). With `aps = TRUE` and
#'   `pscore_adj = "U"` (the default), the propensity score is not selected:
#'   it stays unadjusted. Ignored, with a message, when `targeting = FALSE`.
#' @param V Integer. CV folds for APS. Defaults to `5`; ignored if there are
#'   fewer than 41 independent units (LOO is used).
#' @param break_match If `TRUE` (default), treat clusters as independent
#'   units; otherwise treat pairs as independent units (variance over the
#'   N/2 pair sums; t-distribution with N/2 - 1 df, normal above 40 df; see
#'   "Degrees of freedom" in Details).
#' @param one_sided If `TRUE`, the reported p-value is one-sided. Must
#'   supply `alt_smaller`.
#' @param alt_smaller Direction of the one-sided alternative. `TRUE` means
#'   the intervention is hypothesized to *decrease* the mean outcome.
#' @param verbose Logical.
#' @param return_ic If `TRUE`, also return the influence curves: the
#'   per-cluster ICs of the two arm-specific means and of the effect (element
#'   `ics`, the input [ic_contrast()] uses) and the full TMLE fit (element
#'   `ic`).
#' @param targeting If `TRUE` (default), the initial outcome regression is
#'   updated by the TMLE targeting step (skipped automatically when the outcome
#'   is nearly constant within an arm: within-arm variance below 1e-4). If
#'   `FALSE`, the targeting step is never run: the estimate is the initial
#'   plug-in (G-computation) estimator from the outcome regression, also inside
#'   Adaptive Pre-specification's cross-validation. The same influence-curve
#'   based SE, CI and p-value are returned. The unadjusted estimator is
#'   `outcome_adj = "U"` with `targeting = FALSE` (there is no separate
#'   shortcut any more).
#' @param sample_effect If `TRUE` (default), inference is for the **sample**
#'   average effect (SATE: the effect among the clusters in the trial). If
#'   `FALSE`, it is for the **population** average effect (PATE: the effect in
#'   the population the clusters were drawn from); the point estimate is the
#'   same, and the influence curve gains the centering term
#'   \eqn{\bar{Q}^*_a(W) - R_a} (see the Stage 2 causal effects discussed in
#'   the Supplementary Material of Balzer et al. 2023), so the SE is
#'   typically larger. Adaptive Pre-specification selects by the sample-effect
#'   CV variance either way.
#'
#' @return A one-row `data.table` with the arm-specific means (`txt_*`,
#'   `con_*`), the effect's point estimate, 95% CI, SE, p-value and degrees of
#'   freedom (`df`: \eqn{J - 2}, the number of pairs minus 1, or `Inf` for the
#'   normal above 40), and the chosen adjustment indices for Q and g. With `aps = TRUE`, also the
#'   inference from the cross-validated variance of the selected TMLE
#'   (columns `cv_est`, `cv_ci_lo`, `cv_ci_hi`, `cv_se`, `cv_pval`), which also
#'   accounts for the selection. When `return_ic = TRUE`, the return value is a list with
#'   the data.table in `est`, the full fit in `ic`, and in `ics` the
#'   influence curves on the original outcome scale, one row per cluster
#'   (rownames: the cluster ids), from which the standard errors are computed:
#'   * `ic_means`: matrix with columns `control`, `treatment` (the ICs of the
#'     two arm-specific means);
#'   * `ic_effect`: the IC of the effect on the scale of `effect` (log scale
#'     for `"ratio"` and `"odds_ratio"`), named by cluster id;
#'   * `est`: the two arm-specific means (`control`, `treatment`);
#'   * `n`: the number of clusters;
#'   * `df`: the degrees of freedom of the fit (as `est$df`), which
#'     [ic_contrast()] uses.
#'
#'   The ICs are per cluster also when `break_match = FALSE` (the pair-level
#'   variance sums them by pair).
#'
#' @references
#' Balzer L.B., van der Laan M., Ayieko J., Kamya M., Chamie G., Schwab J.,
#' Havlir D.V., Petersen M.L. (2023). Two-Stage TMLE to reduce bias and improve efficiency in cluster randomized
#' trials. *Biostatistics* 24(2):502-517. \doi{10.1093/biostatistics/kxab043}
#'
#' Balzer L.B., van der Laan M., Petersen M., SEARCH Consortium (2016).
#' Adaptive pre-specification in randomized trials with and without
#' pair-matching. *Statistics in Medicine* 35(10):4528-4545.
#'
#' @examplesIf requireNamespace("nbpMatching", quietly = TRUE)
#' set.seed(1)
#' d <- sim_crt_mean(J = 10, n = 50)
#' # Stage 1: measurement-adjusted cluster means; Stage 2 uses them as the outcome
#' s1 <- stage1_mean(d, "Y", adj_covars = c("X1", "X2", "M"), clust_cov = c("X1.c", "X2.c"))
#' s1$Y <- s1$est
#' s1 <- add_weights(s1, level = "cluster")
#' # additive effect (difference), no adjustment
#' stage2_tmle(s1, effect = "difference")[, c("est", "ci_lo", "ci_hi", "pval")]
#' # relative effect (ratio), Adaptive Pre-specification over X1.c and X2.c, matched pairs kept
#' stage2_tmle(s1, effect = "ratio", break_match = FALSE, aps = TRUE,
#'             outcome_adj = c("X1.c", "X2.c"), pscore_adj = c("X1.c", "X2.c"))
#' @export
stage2_tmle <- function(data,
                        effect = c("ratio", "difference", "odds_ratio"),
                        level = c("cluster", "individual"),
                        sample_effect = TRUE,
                        break_match = TRUE,
                        targeting = TRUE,
                        aps = FALSE,
                        outcome_adj = "U", outcome_form = "glm",
                        pscore_adj = "U", pscore_form = "glm",
                        V = 5, one_sided = FALSE, alt_smaller = NULL,
                        return_ic = FALSE, verbose = FALSE) {
  effect <- match.arg(effect)
  level <- match.arg(level)
  if (!isTRUE(targeting) && (!identical(pscore_adj, "U") || !identical(pscore_form, "glm"))) {
    message("stage2_tmle(targeting = FALSE): the propensity score is not used for the estimate, ",
            "so `pscore_adj` / `pscore_form` are ignored (unadjusted propensity score).")
    pscore_adj <- "U"; pscore_form <- "glm"
  }
  goal <- c(ratio = "aRR", difference = "RD", odds_ratio = "OR")[[effect]]
  target <- c(cluster = "clust", individual = "indv")[[level]]

  if (aps) {
    cq <- stage2_candidates(outcome_adj, outcome_form, "outcome")
    # pscore: a fixed unadjusted propensity score unless candidates are given
    if (all(unlist(pscore_adj) == "U")) {
      g_adj <- "U"; cg <- list(adj = NULL, form = "glm")
    } else {
      g_adj <- NULL; cg <- stage2_candidates(pscore_adj, pscore_form, "pscore")
    }
    stage2_fit(data, goal = goal, target = target,
               q_adj = NULL, q_form = "glm", g_adj = g_adj, g_form = "glm",
               do_data_adapt = TRUE,
               cand_q_adj = cq$adj, cand_q_form = cq$form, cand_g_adj = cg$adj, cand_g_form = cg$form,
               V = V, do_cv_variance = TRUE,
               break_match = break_match, one_sided = one_sided, alt_smaller = alt_smaller,
               verbose = verbose, return_ic = return_ic,
               sample_effect = sample_effect, targeting = targeting)
  } else {
    one_spec(outcome_adj, outcome_form, "outcome")
    one_spec(pscore_adj, pscore_form, "pscore")
    stage2_fit(data, goal = goal, target = target,
               q_adj = outcome_adj, q_form = outcome_form, g_adj = pscore_adj, g_form = pscore_form,
               do_data_adapt = FALSE, V = V, break_match = break_match,
               one_sided = one_sided, alt_smaller = alt_smaller, verbose = verbose,
               return_ic = return_ic, sample_effect = sample_effect, targeting = targeting)
  }
}


#' Internal: Adaptive Pre-specification candidates from `outcome_adj` / `outcome_form`
#'
#' The unadjusted estimator (`"U"`), each covariate alone with a main-terms
#' glm, and, unless `form` is just `"glm"`, all covariates together with each
#' algorithm in `form` (what `cand_adj()` builds).
#' @return A list with `adj` (list of column-name sets) and `form` (algorithms).
#' @keywords internal
stage2_candidates <- function(adj, form, what) {
  if (is.list(adj)) stopf("`%s_adj` must be a character vector of covariate names.", what)
  covs <- setdiff(as.character(adj), "U")
  fancy <- if (identical(as.character(form), "glm")) NULL else as.character(form)
  if (!is.null(fancy) && !length(covs)) stopf("`%s_form` other than \"glm\" needs covariates in `%s_adj`.", what, what)
  c_all <- cand_adj(covs, cand_q_form_fancy = fancy)
  list(adj = c_all$cand_q_adj, form = c_all$cand_q_form)
}

#' Internal: check that a fixed (non-APS) adjustment is one set and one algorithm
#' @keywords internal
one_spec <- function(adj, form, what) {
  if (is.list(adj) || !is.character(adj) || !length(adj)) {
    stopf("With `aps = FALSE`, `%s_adj` must be one set of column names (a character vector), not a list.", what)
  }
  if (length(form) != 1L) {
    stopf("With `aps = FALSE`, `%s_form` must be one algorithm.", what)
  }
  invisible(TRUE)
}


#' Internal: Stage 2 TMLE with the internal argument names
#'
#' The engine of [stage2_tmle()], with explicit candidate lists, as the
#' replication of the 2021 simulations needs (no `"U"`), and `remove_pscore`
#' (internal only): with `TRUE`, the variable selected for the outcome
#' regression is dropped from the propensity-score candidates, as the 2021
#' code always does.
#' `goal` is `"RD"`, `"aRR"` or `"OR"`; `target` is `"clust"` or `"indv"`.
#' @keywords internal
stage2_fit <- function(data,
                       goal = c("aRR", "RD", "OR"),
                       target = c("clust", "indv"),
                       q_adj = NULL, q_form = "glm",
                       g_adj = NULL, g_form = "glm",
                       do_data_adapt = FALSE,
                       cand_q_adj = NULL, cand_q_form = "glm",
                       cand_g_adj = NULL, cand_g_form = "glm",
                       V = 5, remove_pscore = FALSE,
                       do_cv_variance = FALSE,
                       break_match = TRUE,
                       one_sided = FALSE, alt_smaller = NULL,
                       verbose = FALSE,
                       return_ic = FALSE, sample_effect = TRUE,
                       targeting = TRUE) {

  goal <- match.arg(goal)
  target <- match.arg(target)
  # as_dt_copy(): the caller's data are never changed in place
  data <- as_dt_copy(data)

  data <- prepare_stage2_input(data, target, break_match)
  # Rescale Y to `[0, 1]` (no-op for already-bounded outcomes).
  rescale <- scale_outcome(data$Y)
  data[, Y := rescale$y]
  scale_min <- rescale$scale_min
  scale_max <- rescale$scale_max

  if (do_data_adapt) {
    select <- adaptive_prespec(
      goal = goal, target = target, break_match = break_match,
      data = data, V = V,
      cand_q_adj = cand_q_adj, cand_q_form = cand_q_form,
      cand_g_adj = cand_g_adj, cand_g_form = cand_g_form,
      remove_pscore = remove_pscore,
      q_adj = q_adj, g_adj = g_adj,
      scale_min = scale_min, scale_max = scale_max, targeting = targeting, verbose = verbose
    )
    q_index <- select$q_index; q_adj <- select$q_adj; q_form <- select$q_form
    g_index <- select$g_index; g_adj <- select$g_adj; g_form <- select$g_form
  } else {
    q_index <- 1L; g_index <- 1L
    select <- NULL
  }

  est <- do_tmle(
    train = data, goal = goal, target = target,
    q_adj = q_adj, q_form = q_form,
    g_adj = g_adj, g_form = g_form,
    scale_min = scale_min, scale_max = scale_max,
    sample_effect = sample_effect, targeting = targeting, return_ic = return_ic,
    doing_cv = FALSE, verbose = verbose
  )

  check_ic_mean(est$ic, targeted = isTRUE(targeting) && any(est$eps != 0))

  n_clust <- length(unique(data$id))
  vmsg(verbose, "Independent units: %d", n_clust)

  psi1 <- est$psi1; psi0 <- est$psi0
  if (goal == "aRR" && near_zero_den(psi0, psi1)) warn_near_zero("stage2_tmle", "the control-arm estimate (ratio denominator)")
  if (goal == "OR" && (near_zero_den(psi0, psi1) || near_zero_den(1 - psi1, 1 - psi0)))
    warn_near_zero("stage2_tmle", "an OR denominator (control-arm odds or 1 - treatment-arm estimate)")
  Txt <- get_inference(psi_hat = psi1, se = sqrt(est$var_psi1),
                       df = n_clust - 2L)[, .(est, ci_lo, ci_hi, se)]
  Con <- get_inference(psi_hat = psi0, se = sqrt(est$var_psi0),
                       df = n_clust - 2L)[, .(est, ci_lo, ci_hi, se)]

  psi_hat <- switch(goal,
    aRR = log(psi1 / psi0),
    RD  = psi1 - psi0,
    OR  = log(psi1 / (1 - psi1) * (1 - psi0) / psi0)
  )

  if (break_match) {
    df <- n_clust - 2L
    var_hat <- est$var_break
  } else {
    df <- length(unique(data$pair)) - 1L
    var_hat <- est$var_pair
  }

  if (return_ic) est$ics$df <- if (df > 40) Inf else as.numeric(df)   # the df ic_contrast() uses
  inference <- get_inference(goal = goal, psi_hat = psi_hat,
                             se = sqrt(var_hat), df = df,
                             one_sided = one_sided, alt_smaller = alt_smaller)

  est_dt <- data.table::data.table(
    txt_est = Txt$est, txt_ci_lo = Txt$ci_lo, txt_ci_hi = Txt$ci_hi, txt_se = Txt$se,
    con_est = Con$est, con_ci_lo = Con$ci_lo, con_ci_hi = Con$ci_hi, con_se = Con$se
  )
  est_dt <- cbind(est_dt, inference)
  # Pull these out before assigning into est_dt to avoid NSE collision with
  # the column `est_dt$est`.
  q_form_val <- est$q_form
  g_form_val <- est$g_form
  est_dt[, `:=`(q_adj = q_index, q_form = q_form_val,
                g_adj = g_index, g_form = g_form_val)]

  if (do_cv_variance && do_data_adapt) {
    inference_cv <- get_inference(
      goal = goal, psi_hat = psi_hat,
      se = sqrt(select$var_cv), df = df,
      one_sided = one_sided, alt_smaller = alt_smaller
    )
    data.table::setnames(inference_cv,
                         old = names(inference_cv),
                         new = paste0("cv_", names(inference_cv)))
    est_dt <- cbind(est_dt, inference_cv)
  }

  data.table::setattr(est_dt, "crtmle", list(
    effect = c(RD = "difference", aRR = "ratio", OR = "odds_ratio")[[goal]],
    level = c(clust = "cluster", indv = "individual")[[target]],
    n_clusters = n_clust, break_match = break_match, n_pairs = if (break_match) NA_integer_ else df + 1L,
    aps = do_data_adapt, sample_effect = sample_effect, targeting = targeting,
    outcome_adj = est$q_adj, outcome_form = est$q_form, pscore_adj = est$g_adj, pscore_form = est$g_form))
  data.table::setattr(est_dt, "class", c("crtmle_stage2", class(est_dt)))

  if (return_ic) {
    list(est = est_dt, ic = est, ics = est$ics)
  } else {
    est_dt
  }
}


#' Internal: check and complete the Stage 2 input
#'
#' Requires `id`, `A` (0/1) and `Y`, and `pair` when `break_match = FALSE`.
#' Adds `U = 1` if missing; computes the weights `alpha` with [add_weights()]
#' if missing, and otherwise checks that they sum to the number of clusters.
#' @return The completed data (a data.table).
#' @keywords internal
prepare_stage2_input <- function(data, target, break_match) {
  required <- c("id", "A", "Y")
  missing_cols <- setdiff(required, names(data))
  if (length(missing_cols)) {
    stopf("Stage 2 input is missing required columns: %s.",
          paste(missing_cols, collapse = ", "))
  }
  if (!"U" %in% names(data)) data[, U := 1]
  if (!all(data$U == 1)) {
    stopf("Column 'U' must equal 1 for every row.")
  }
  if (!all(data$A %in% c(0, 1))) {
    stopf("Column 'A' must be binary (0/1).")
  }
  if (!break_match && !"pair" %in% names(data)) {
    stopf("`break_match = FALSE` requires a `pair` column in `data`.")
  }
  J <- length(unique(data$id))
  if (!"alpha" %in% names(data)) {
    data <- add_weights(data, level = c(clust = "cluster", indv = "individual")[[target]])
  } else {
    # the weights sum to J; to the number of rows for individual-level data at the individual level
    indv_indv <- nrow(data) > J && target == "indv"
    total <- if (indv_indv) nrow(data) else J
    if (abs(sum(data$alpha) - total) > 1e-8 * total) {
      stopf(paste0("The weights `alpha` sum to %s, not to %s (%d). Leave out `alpha` to have ",
                   "stage2_tmle() compute them (add_weights())."), format(sum(data$alpha)),
            if (indv_indv) "the number of rows" else "the number of clusters", total)
    }
  }
  data
}


#' Internal: check that the influence curve has mean (about) zero
#'
#' A TMLE solves the efficient influence-curve equation, so its IC has mean
#' zero up to the targeting fit's convergence. The check is
#' \eqn{|mean(IC)| \le sd(IC) / (\sqrt{n} \log n)}, \eqn{n} the number of IC
#' values (clusters). Failing it is an **error** when the targeting step ran
#' (that would be a bug) and a **warning** when it did not (`targeting = FALSE`,
#' or the update skipped because an arm's outcome is (nearly) constant): the
#' IC-based SE, CI and p-value may then not be valid.
#' @param ic The IC of the effect (one value per cluster).
#' @param targeted Did the targeting step run?
#' @keywords internal
check_ic_mean <- function(ic, targeted) {
  n <- length(ic)
  if (n < 2L) return(invisible(TRUE))
  m <- abs(mean(ic)); bound <- stats::sd(ic) / (sqrt(n) * log(n))
  if (is.finite(m) && is.finite(bound) && m > bound) {
    msg <- sprintf("the influence curve has mean %s, above sd / (sqrt(n) log(n)) = %s (n = %d)",
                   format(signif(m, 3)), format(signif(bound, 3)), n)
    if (targeted) {
      stopf("stage2_tmle(): %s although the targeting step ran. This should not happen; please report it.", msg)
    }
    warning(sprintf(paste0("stage2_tmle(): the targeting step was not run (targeting = FALSE, or skipped because ",
                           "an arm's outcome is nearly constant), and %s. The IC-based SE, CI and p-value may not ",
                           "be valid."), msg), call. = FALSE)
  }
  invisible(TRUE)
}


#' Print a Stage 2 TMLE result
#'
#' Prints the effect's estimate, CI, p-value and degrees of freedom, the
#' arm-specific means, and the adjustment used for the outcome regression and
#' the propensity score (and whether Adaptive Pre-specification selected
#' them). The result itself is a one-row `data.table`; `as.data.frame()` or
#' `[` give the plain columns.
#' @param x A result of [stage2_tmle()].
#' @param digits Significant digits. Default 3.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @examplesIf requireNamespace("nbpMatching", quietly = TRUE)
#' set.seed(1)
#' d <- sim_crt_mean(J = 10, n = 50)
#' s1 <- stage1_mean(d, "Y", clust_cov = "X1.c")
#' s1$Y <- s1$est
#' stage2_tmle(s1, effect = "difference", aps = TRUE, outcome_adj = "X1.c")
#' @export
print.crtmle_stage2 <- function(x, digits = 3, ...) {
  m <- attr(x, "crtmle")
  needed <- c("est", "ci_lo", "ci_hi", "pval", "df", "txt_est", "txt_ci_lo", "txt_ci_hi", "con_est", "con_ci_lo",
              "con_ci_hi")
  if (is.null(m) || nrow(x) != 1L || !all(needed %in% names(x))) {
    # e.g. a subset of the columns: print as a data.table
    print(data.table::setattr(data.table::copy(x), "class", setdiff(class(x), "crtmle_stage2")))
    return(invisible(x))
  }
  f <- function(v) format(signif(v, digits))
  eff <- c(difference = "difference", ratio = "ratio", odds_ratio = "odds ratio")[[m$effect]]
  design <- if (isTRUE(m$break_match)) "" else sprintf(", %d pairs kept", m$n_pairs)
  cat(sprintf("Stage 2 TMLE: %s (%s level), %d clusters%s; %s effect%s\n", eff, m$level, m$n_clusters, design,
              if (isTRUE(m$sample_effect)) "sample" else "population",
              if (isTRUE(m$targeting)) "" else ", no targeting step"))
  dist <- if (is.infinite(x$df)) "normal" else sprintf("t, %s df", format(x$df))
  cat(sprintf("  estimate %s  95%% CI (%s, %s)  p = %s  [%s]\n", f(x$est), f(x$ci_lo), f(x$ci_hi),
              format.pval(x$pval, digits = digits), dist))
  if ("cv_est" %in% names(x)) {
    cat(sprintf("  with the cross-validated variance: 95%% CI (%s, %s)  p = %s\n", f(x$cv_ci_lo), f(x$cv_ci_hi),
                format.pval(x$cv_pval, digits = digits)))
  }
  cat(sprintf("  arm means: treatment %s (%s, %s); control %s (%s, %s)\n", f(x$txt_est), f(x$txt_ci_lo),
              f(x$txt_ci_hi), f(x$con_est), f(x$con_ci_lo), f(x$con_ci_hi)))
  adj <- function(a, form) {
    a <- unlist(a)
    if (all(a == "U")) "none" else sprintf("%s (%s)", paste(a, collapse = ", "), form)
  }
  cat(sprintf("  outcome regression: %s; propensity score: %s%s\n", adj(m$outcome_adj, m$outcome_form),
              adj(m$pscore_adj, m$pscore_form), if (isTRUE(m$aps)) "  [selected by APS]" else ""))
  invisible(x)
}
