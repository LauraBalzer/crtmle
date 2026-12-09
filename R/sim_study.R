# Simulation studies of the two papers, as exported wrappers: each runs the paper's simulation (a few
# replications by default, the full number as an argument) and returns the bias, SE / SD and coverage of each
# estimator.


#' Simulation study of Balzer et al. (2023), Table 2
#'
#' Runs the main simulation of Balzer et al. (2023, Section 4): `reps` trials
#' from [sim_crt_mean()]; Stage 1 a TMLE of each cluster's mean adjusting the
#' measurement for `X1`, `X2`, `M` ([stage1_mean()]); Stage 2 a cluster-level
#' TMLE with Adaptive Pre-specification for the risk difference (pairs
#' broken) and the risk ratio (pairs kept). As the 2021 simulation code, the
#' APS candidates are `X1.c` and `X2.c` without the unadjusted estimator, and
#' the variable selected for the outcome regression is removed from the
#' propensity-score candidates. With `reps = 500`, `truth_J = 5000` and
#' `seed = 1` it gives the Two-Stage TMLE rows of the paper's Table 2 (up to
#' Monte Carlo error); see `vignette("reproduce-paper", package = "crtmle")`.
#'
#' @param reps Number of simulated trials. Default 3, for a quick run; the
#'   paper used 500.
#' @param J Number of clusters per trial. Default 30.
#' @param n Possible cluster sizes. Default `c(100, 150, 200)`.
#' @param effect If `TRUE` (default), the intervention has an effect.
#' @param truth_J Number of clusters of the counterfactual population for the
#'   true effects (the internal `sim_crt_mean_truth()`). Default 500, for speed; the paper used
#'   5000.
#' @param sl_library Super Learner library of Stage 1. Default
#'   `c("SL.mean", "SL.glm", "SL.gam")`, the paper's.
#' @param seed Random seed, set once, before the truth. `NULL` (default):
#'   no seed is set, and the results follow the current random stream. When a
#'   seed is given, the caller's random-number state is restored on exit, so
#'   the call does not change it. `seed = 1` gives the results of earlier
#'   versions' default.
#' @return A `data.frame` with one row per estimator (`estimator`, `effect`)
#'   and the true value (`truth`), the average estimate (`pt`), the bias
#'   (`bias`), the standard deviation of the estimates (`sd`; on the log scale
#'   for the risk ratio), the average standard error (`se`, idem), `se_over_sd`,
#'   the CI coverage (`coverage`) and the proportion of p-values below 0.05
#'   (`power`). The replicate-level estimates are in the attribute `"reps"`.
#' @references Balzer L.B., van der Laan M., Ayieko J., Kamya M., Chamie G.,
#'   Schwab J., Havlir D.V., Petersen M.L. (2023). Two-Stage TMLE to reduce
#'   bias and improve efficiency in cluster randomized trials.
#'   *Biostatistics* 24(2):502-517. \doi{10.1093/biostatistics/kxab043}
#' @seealso [sim_crt_mean()], [sim_study_nakato2026()]
#' @examplesIf requireNamespace("nbpMatching", quietly = TRUE)
#' sim_study_balzer2023(reps = 2, J = 10, n = 60, truth_J = 100, sl_library = "SL.glm", seed = 1)
#' @export
sim_study_balzer2023 <- function(reps = 3, J = 30, n = c(100, 150, 200), effect = TRUE, truth_J = 500,
                                 sl_library = c("SL.mean", "SL.glm", "SL.gam"), seed = NULL) {
  if (!is.null(seed)) {
    restore <- rng_restorer()
    on.exit(restore(), add = TRUE)
    set.seed(seed)
  }
  truth <- sim_crt_mean_truth(J = truth_J, n = n, effect = effect)
  clust_cov <- c("X1.c", "X2.c")
  cand <- list(adj = as.list(clust_cov), form = rep("glm", length(clust_cov)))
  rd <- rr <- vector("list", reps)
  for (r in seq_len(reps)) {
    d <- sim_crt_mean(J = J, n = n, effect = effect)
    s1 <- stage1_mean(d, "Y", adj_covars = c("X1", "X2", "M"), sl_library = sl_library, clust_cov = clust_cov)
    s1[, Y := est]
    s1 <- add_weights(s1, level = "cluster")
    fit <- function(goal, break_match) {
      stage2_fit(data = s1, goal = goal, target = "clust", break_match = break_match,
                 do_data_adapt = TRUE, remove_pscore = TRUE,
                 cand_q_adj = cand$adj, cand_q_form = cand$form, cand_g_adj = cand$adj, cand_g_form = cand$form)
    }
    rd[[r]] <- fit("RD", TRUE)
    rr[[r]] <- fit("aRR", FALSE)
  }
  rd <- data.table::rbindlist(rd); rr <- data.table::rbindlist(rr)
  out <- rbind(
    sim_summary("TMLE, pairs broken", "difference", rd, truth$RD),
    sim_summary("TMLE, pairs kept", "ratio", rr, truth$aRR, log_scale = TRUE)
  )
  attr(out, "reps") <- list(difference = rd, ratio = rr)
  out
}


#' Simulation study of Nakato et al. (2026), Table 1
#'
#' Runs the simulation of Nakato et al. (2026, Section 4): `reps` trials from
#' [sim_crt_ratio()] and the estimators of its Table 1 (except the
#' single-stage GEE, which needs a package crtmle does not use):
#' * the single-stage TMLE among the eligible (`Y1 = 1`), adjusting for
#'   `W1`, `W2`, `W3`, `E1`, `E2`, with cluster ICs ([single_stage_tmle()]);
#' * two-stage, with Stage 1 per cluster ("screened", `P(Y2 | M = 1)`;
#'   "eligible", `P(Y2 | Y1 = 1)`; the unadjusted ratio; the TMLE ratio, as
#'   her `getYc()`) and an unadjusted Stage 2;
#' * the TMLE ratio with a TMLE in Stage 2: Adaptive Pre-specification over
#'   the unadjusted estimator, `E1` and `E2` (main-terms glm), inference from
#'   the cross-validated variance.
#'
#' As her simulation code, Stage 2 is for the population effect
#' (`sample_effect = FALSE`) at the cluster level, the Stage 1 TMLE uses
#' ltmle's main-terms glm (`sl_library = NULL`), and the true effect is the
#' difference in the expected cluster-level outcomes among those at risk
#' (the internal `sim_crt_ratio_truth()`). The unadjusted Stage 2 is the TMLE without
#' adjustment or targeting (her code used a separate unadjusted shortcut;
#' results agree to the last digits).
#'
#' The paper's own simulated datasets at 50 clusters (1000 trials with an
#' effect and 1000 under the null) are archived on Zenodo,
#' \doi{10.5281/zenodo.24989584}, and can be regenerated with [sim_crt_ratio()]
#' and the seeds in the manifest there (see [sim_crt_ratio()], section "Simulated datasets").
#' `seed = 423` is the seed of the paper's code, but `sim_study_nakato2026()`
#' sets its seed before computing the true value (the paper's code computed it
#' separately), so even with `seed = 423` its trials are not those datasets.
#' For the paper's exact datasets, use the Zenodo record.
#'
#' @inheritParams sim_crt_ratio
#' @param reps Number of simulated trials. Default 3, for a quick run; the
#'   paper used 1000.
#' @param J Number of clusters per trial. Default 20 (the paper: 20, 30, 50,
#'   70).
#' @param truth_J Number of clusters for the true effect. Default 5000, as
#'   the paper.
#' @param sl_library Super Learner library of Stage 1. Default `NULL`
#'   (ltmle's main-terms glm), as her code.
#' @param seed Random seed, set once, before the truth. `NULL` (default):
#'   no seed is set, and the results follow the current random stream. When a
#'   seed is given, the caller's random-number state is restored on exit, so
#'   the call does not change it. `seed = 1` gives the results of earlier
#'   versions' default; `seed = 423` is the seed of the paper's code (see
#'   Details).
#' @return A `data.frame` with one row per estimator and the true value
#'   (`truth`), the average estimate (`pt`), the bias (`bias`), the standard
#'   deviation of the estimates (`sd`), the average standard error (`se`),
#'   `se_over_sd`, the CI coverage (`coverage`) and the proportion of p-values
#'   below 0.05 (`power`). The replicate-level estimates are in the attribute
#'   `"reps"`.
#' @inherit sim_crt_ratio references
#' @seealso [sim_crt_ratio()], [single_stage_ratio()],
#'   [sim_study_balzer2023()]
#' @examples
#' sim_study_nakato2026(reps = 2, J = 10, n_mean = 60, n_sd = 5, truth_J = 200, seed = 1)
#' @export
sim_study_nakato2026 <- function(reps = 3, J = 20, n_mean = 200, n_sd = 10, effect = TRUE, truth_J = 5000,
                                 sl_library = NULL, seed = NULL) {
  if (!is.null(seed)) {
    restore <- rng_restorer()
    on.exit(restore(), add = TRUE)
    set.seed(seed)
  }
  truth <- sim_crt_ratio_truth(J = truth_J, n_mean = n_mean, n_sd = n_sd, effect = effect)$RD
  est_names <- c(single_eligible = "Single-stage TMLE among eligible (Y1 = 1)",
                 screened = "Screened in Stage 1, unadjusted Stage 2",
                 eligible = "Eligible in Stage 1, unadjusted Stage 2",
                 unadj = "Unadjusted ratio in Stage 1, unadjusted Stage 2",
                 tmle = "TMLE ratio in Stage 1, unadjusted Stage 2",
                 tmle_tmle = "TMLE ratio in Stage 1, TMLE in Stage 2 (APS, CV variance)")
  res <- lapply(names(est_names), function(k) vector("list", reps)); names(res) <- names(est_names)
  for (r in seq_len(reps)) {
    d <- sim_crt_ratio(J = J, n_mean = n_mean, n_sd = n_sd, effect = effect)
    # single stage, among the eligible, cluster ICs
    ss <- suppressWarnings(single_stage_tmle(d[Y1 == 1], "Y2", arm_col = "A",
                                             adj = c("W1", "W2", "W3", "E1", "E2"), id_col = "id"))
    res$single_eligible[[r]] <- data.table::data.table(
      est = ss$ests$abs_est, ci_lo = ss$ests$abs_ci_lo, ci_hi = ss$ests$abs_ci_hi,
      se = sqrt(stats::var(ss$ics$ic_means[, "treatment"] - ss$ics$ic_means[, "control"]) / ss$ics$n),
      pval = ss$ests$abs_pval)
    # Stage 1: the four cluster endpoints
    s1 <- suppressWarnings(stage1_mediated(d, ind_cov = c("W1", "W2", "W3"), clust_cov = c("E1", "E2"),
                                           sl_library = sl_library))
    for (k in c("screened", "eligible", "unadj", "tmle")) {
      s2 <- data.table::copy(s1)[, Y := get(k)]
      f <- suppressWarnings(stage2_tmle(s2, effect = "difference", level = "cluster", targeting = FALSE,
                                        sample_effect = FALSE))
      res[[k]][[r]] <- f[, c("est", "ci_lo", "ci_hi", "se", "pval")]
    }
    s2 <- data.table::copy(s1)[, Y := tmle]
    f <- suppressWarnings(stage2_tmle(s2, effect = "difference", level = "cluster", aps = TRUE,
                                      outcome_adj = c("E1", "E2"), pscore_adj = c("E1", "E2"),
                                      sample_effect = FALSE))
    res$tmle_tmle[[r]] <- data.table::data.table(est = f$est, ci_lo = f$cv_ci_lo, ci_hi = f$cv_ci_hi,
                                                 se = f$cv_se, pval = f$cv_pval)
  }
  res <- lapply(res, data.table::rbindlist)
  out <- do.call(rbind, lapply(names(est_names), function(k) sim_summary(est_names[[k]], "difference", res[[k]], truth)))
  attr(out, "reps") <- res
  out
}


#' Internal: bias, SD, SE, coverage and power of an estimator across simulated trials
#' @param res Replicates: `est`, `ci_lo`, `ci_hi`, `se`, `pval` (ratios: `est` on the ratio scale, `se` on the log
#'   scale).
#' @keywords internal
sim_summary <- function(estimator, effect, res, truth, log_scale = FALSE) {
  sd_mc <- if (log_scale) stats::sd(log(res$est)) else stats::sd(res$est)
  se_avg <- mean(res$se)
  data.frame(estimator = estimator, effect = effect, truth = truth, pt = mean(res$est),
             bias = mean(res$est - truth), sd = sd_mc, se = se_avg, se_over_sd = se_avg / sd_mc,
             coverage = mean(res$ci_lo <= truth & truth <= res$ci_hi), power = mean(res$pval < 0.05),
             stringsAsFactors = FALSE)
}


#' Internal: a function that restores the caller's random-number state
#'
#' Records `.Random.seed` in the global environment (or that it does not
#' exist) and returns a function that puts it back (or removes it), for
#' `on.exit()` in functions that call `set.seed()`.
#' @keywords internal
rng_restorer <- function() {
  env <- globalenv()
  if (exists(".Random.seed", envir = env, inherits = FALSE)) {
    old <- get(".Random.seed", envir = env, inherits = FALSE)
    function() assign(".Random.seed", old, envir = env)
  } else {
    function() if (exists(".Random.seed", envir = env, inherits = FALSE)) rm(".Random.seed", envir = env)
  }
}
