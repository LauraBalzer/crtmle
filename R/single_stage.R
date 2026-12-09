# Single-stage TMLE with ltmle: treatment-specific means and effects from
# individual-level data (optionally clustered by `id`), a single censored mean,
# and contrasts of two fits through their influence curves.


#' Single-stage TMLE of treatment-specific means and effects
#'
#' Fits [ltmle::ltmle()] with treatment node `A` (from `arm_col`), an
#' optional censoring node `C` for missing outcomes, and outcome `Y`
#' (from `y_col`), adjusting for `adj`. With `id_col`, observations are
#' clustered (e.g. by community) and the influence curves are per cluster.
#'
#' **Estimates** are taken from `summary()` of the fit, as reported by ltmle,
#' on the original scale of `Y`: the treatment-specific means, the additive
#' effect and, for binary outcomes (ltmle's `binaryOutcome`: `Y` only 0 and 1),
#' the relative effect (the ratio of the two means; ltmle's relative risk). For non-binary outcomes (a proportion in `[0, 1]`, or any
#' outcome outside `[0, 1]`, which ltmle rescales internally) ltmle reports no
#' relative effect, and it is \eqn{M_1/M_0}, the ratio of the original-scale
#' means.
#'
#' **Inference** (all outcome types) is computed here from the original-scale
#' influence curves of the two means (`ics$ic_means`), not taken from ltmle:
#' * standard errors \eqn{\sqrt{var(IC)/n}}, with \eqn{n} the number of rows
#'   of the IC (clusters with `id_col`, otherwise observations);
#' * the additive effect uses \eqn{IC_{M_1} - IC_{M_0}}; the relative effect the
#'   delta method on the log scale, \eqn{IC_{M_1}/M_1 - IC_{M_0}/M_0}, with the
#'   CI computed for its log and exponentiated;
#' * CIs and two-sided p-values use a **t-distribution with \eqn{n - 2}
#'   degrees of freedom**, whatever \eqn{n} (as [ic_contrast()]; Stage 2 keeps
#'   its own rule, see [stage2_tmle()]);
#' * CIs of the means are bounded to the range of `Y`, and of the additive
#'   effect to plus/minus that range, as ltmle bounds them.
#'
#' Warns when the control-arm mean is (near) zero: below 1e-6 times
#' max(1, treatment mean), i.e. a relative effect above one million.
#'
#' If a mean is \eqn{\le 0}, the relative effect is undefined: `rel_*` are `NA`
#' and the function warns. No odds ratio is returned.
#'
#' The function warns, naming the columns, whenever a returned value is `NA`.
#' The influence-curve based quantities in `ics`, and so [ic_contrast()], use
#' the original-scale means for every outcome type.
#'
#' @param data A `data.frame` or `data.table` of individual-level data.
#' @param y_col Name of the outcome column (binary or continuous; `NA` =
#'   missing outcome).
#' @param arm_col Name of the 0/1 treatment column. Default `"A"`.
#' @param adj Character vector of adjustment covariates, or `NULL` for none.
#' @param id_col Optional name of the cluster id column.
#' @param sl_library SuperLearner library passed to `ltmle(SL.library = )`;
#'   `NULL` (default) uses ltmle's main-terms glm.
#' @param cnode If `TRUE` (default), add a censoring node for missing
#'   outcomes. If `FALSE`, there must be no missing outcomes.
#' @param return_fit If `TRUE`, also return the `ltmle` fit (element `fit`).
#'   Default `FALSE`.
#'
#' @return A list with
#' * `ests`: a one-row `data.frame` with `txt_est`, `txt_ci_lo`, `txt_ci_hi`,
#'   `con_est`, `con_ci_lo`, `con_ci_hi` (treatment-specific means),
#'   `abs_est`, `abs_ci_lo`, `abs_ci_hi`, `abs_pval` (additive effect) and
#'   `rel_est`, `rel_ci_lo`, `rel_ci_hi`, `rel_pval` (relative effect); see
#'   above for how estimates and inference are obtained;
#' * `ics`: influence curves of the two means on the original scale
#'   (`ic_means`, columns `control`, `treatment`; one row per cluster, with
#'   the cluster ids as row names, when `id_col` is given), the means `est`,
#'   and `n`, the number of rows of `ic_means`;
#' * `fit`: the `ltmle` fit, only with `return_fit = TRUE`.
#' @examplesIf requireNamespace("nbpMatching", quietly = TRUE)
#' set.seed(1)
#' d <- sim_crt_mean(J = 10, n = 50)
#' # binary outcome with missing values; clustered by `id`
#' f <- single_stage_tmle(d, "Y", arm_col = "A", adj = c("X1", "X2"), id_col = "id")
#' f$ests
#' # a non-binary outcome: the relative effect is computed from the influence curves
#' d$score <- 10 + 2 * d$X1 + d$A + stats::rnorm(nrow(d))
#' single_stage_tmle(d, "score", arm_col = "A", adj = "X2", id_col = "id")$ests
#' @export
single_stage_tmle <- function(data, y_col, arm_col = "A", adj = NULL,
                              id_col = NULL, sl_library = NULL, cnode = TRUE,
                              return_fit = FALSE) {
  d <- single_stage_data(data, y_col, arm_col, adj, cnode)
  id <- if (is.null(id_col)) NULL else as_dt_copy(data)[[id_col]]
  fit <- suppressMessages(ltmle::ltmle(
    d$data, Anodes = "A", Cnodes = d$cnodes, Ynodes = "Y", abar = list(1, 0),
    SL.library = sl_library, variance.method = "ic", id = id,
    estimate.time = FALSE
  ))
  s <- summary(fit)$effect.measures
  ics <- ltmle_ics(fit, id)
  # estimates as reported by ltmle; SEs from the original-scale ICs; CIs and p-values with
  # t(n - 2) (single_stage_ci()), bounded as ltmle bounds them
  n <- ics$n; yr <- ltmle_yrange(fit); w <- diff(yr)
  ic1 <- ics$ic_means[, "treatment"]; ic0 <- ics$ic_means[, "control"]
  se <- function(ic) sqrt(stats::var(ic) / n)
  ests <- data.frame(
    single_stage_ci(s$treatment$estimate, se(ic1), n, "txt", bounds = yr),
    single_stage_ci(s$control$estimate, se(ic0), n, "con", bounds = yr),
    single_stage_ci(s$ATE$estimate, se(ic1 - ic0), n, "abs", bounds = c(-w, w), pval = TRUE),
    single_stage_rr(ics, if (isTRUE(fit$binaryOutcome)) s$RR$estimate else NULL)
  )
  warn_na_columns(ests, "single_stage_tmle")
  out <- list(ests = ests, ics = ics)
  if (return_fit) out$fit <- fit
  out
}


#' Single-stage TMLE of a ratio of two means, by arm
#'
#' For each arm, the ratio of two treatment-specific means,
#' \eqn{\psi_a = E[Y_{num}(a)] / E[Y_{den}(a)]}, from two single-stage TMLE
#' fits ([ltmle::ltmle()], as [single_stage_tmle()]): one for the numerator
#' outcome `num_col` and one for the denominator outcome `den_col`, each with
#' its own adjustment and a censoring node for missing values. For example,
#' with a denominator observed only among those screened: the prevalence of
#' an outcome divided by the prevalence of eligibility (the single-stage
#' counterpart of [stage1_ratio()] followed by [stage2_tmle()]).
#'
#' **Inference** is from the influence curves (ICs) of the four means (per
#' cluster with `id_col`, otherwise per observation), by the delta method on
#' the log scale: \eqn{IC_{\log\psi_a} = IC_{num,a}/E[Y_{num}(a)] -
#' IC_{den,a}/E[Y_{den}(a)]}. Each arm's ratio, the **difference**
#' \eqn{\psi_1 - \psi_0} (IC \eqn{\psi_1 IC_{\log\psi_1} - \psi_0
#' IC_{\log\psi_0}}) and the **ratio** \eqn{\psi_1 / \psi_0} (IC
#' \eqn{IC_{\log\psi_1} - IC_{\log\psi_0}}) get a 95% CI (on the log scale
#' for the ratios, then exponentiated) and, for the difference and the ratio,
#' a two-sided p-value, with a t-distribution with \eqn{n - 2} degrees of
#' freedom, as the other single-stage functions. Warns when a denominator mean
#' is (near) zero.
#'
#' @inheritParams single_stage_tmle
#' @param num_col,den_col Names of the numerator and denominator outcome
#'   columns (`NA` = missing).
#' @param num_adj,den_adj Adjustment covariates for the numerator and the
#'   denominator fits, or `NULL` for none.
#' @param return_ic If `TRUE`, return a list with the result in `ests` and the
#'   ICs in `ics` (the arm-specific ratios' ICs, columns `control` and
#'   `treatment`, as [single_stage_tmle()]'s; the input [ic_contrast()] uses).
#'   Default `FALSE`.
#' @return A one-row `data.frame` with `txt_est`, `txt_ci_lo`, `txt_ci_hi`,
#'   `con_est`, `con_ci_lo`, `con_ci_hi` (the arm-specific ratios),
#'   `abs_est`, `abs_ci_lo`, `abs_ci_hi`, `abs_pval` (their difference) and
#'   `rel_est`, `rel_ci_lo`, `rel_ci_hi`, `rel_pval` (their ratio); with
#'   `return_ic = TRUE`, a list (see `return_ic`).
#' @references Nakato J.Z., Litunya J., Beesiga B., Kabami J., Ayieko J.,
#'   Kamya M.R., Chamie G., Balzer L.B. (2026). A Causal Framework for
#'   Evaluating the Total Effect of Strategies Aiming to Expand Screening and
#'   to Improve Outcomes. *Statistics in Medicine* 45(15-17):e70648.
#'   \doi{10.1002/sim.70648}
#' @seealso [stage1_ratio()] for the two-stage version; [single_stage_tmle()].
#' @examples
#' set.seed(1)
#' d <- sim_crt_ratio(J = 10, n_mean = 100, n_sd = 10)
#' d$Y1_obs <- ifelse(d$M == 1, d$Y1, NA)    # eligibility seen only among the screened
#' # uptake divided by the (adjusted) prevalence of eligibility, by arm; clustered by id
#' single_stage_ratio(d, num_col = "Y2", den_col = "Y1_obs", den_adj = c("W1", "W2", "W3"),
#'                    id_col = "id")
#' @export
single_stage_ratio <- function(data, num_col, den_col, arm_col = "A", num_adj = NULL, den_adj = NULL,
                               id_col = NULL, sl_library = NULL, cnode = TRUE, return_ic = FALSE) {
  fit_ics <- function(y_col, adj) {
    d <- single_stage_data(data, y_col, arm_col, adj, cnode)
    id <- if (is.null(id_col)) NULL else as_dt_copy(data)[[id_col]]
    fit <- suppressMessages(ltmle::ltmle(
      d$data, Anodes = "A", Cnodes = d$cnodes, Ynodes = "Y", abar = list(1, 0),
      SL.library = sl_library, variance.method = "ic", id = id, estimate.time = FALSE
    ))
    ltmle_ics(fit, id)
  }
  num <- fit_ics(num_col, num_adj)
  den <- fit_ics(den_col, den_adj)
  n <- num$n
  arms <- c("control", "treatment")
  if (any(near_zero_den(den$est[arms], num$est[arms]))) {
    warn_near_zero("single_stage_ratio", "a denominator mean")
  }
  psi <- num$est[arms] / den$est[arms]
  # IC of log(psi_a), and of psi_a, per arm
  log_ic <- num$ic_means[, arms, drop = FALSE] / rep(num$est[arms], each = n) -
    den$ic_means[, arms, drop = FALSE] / rep(den$est[arms], each = n)
  ic_psi <- log_ic * rep(psi, each = n)
  se <- function(ic) sqrt(stats::var(as.numeric(ic)) / n)
  ests <- data.frame(
    single_stage_ci(psi[["treatment"]], se(log_ic[, "treatment"]), n, "txt", log = TRUE),
    single_stage_ci(psi[["control"]], se(log_ic[, "control"]), n, "con", log = TRUE),
    single_stage_ci(psi[["treatment"]] - psi[["control"]], se(ic_psi[, "treatment"] - ic_psi[, "control"]), n,
                    "abs", pval = TRUE),
    single_stage_ci(psi[["treatment"]] / psi[["control"]], se(log_ic[, "treatment"] - log_ic[, "control"]), n,
                    "rel", pval = TRUE, log = TRUE)
  )
  warn_na_columns(ests, "single_stage_ratio")
  if (!return_ic) return(ests)
  ic_means <- ic_psi
  rownames(ic_means) <- rownames(num$ic_means)
  list(ests = ests, ics = list(ic_means = ic_means, est = psi, n = n, df = single_stage_df(n)))
}


#' Single-stage TMLE of a mean with missing outcomes
#'
#' Fits [ltmle::ltmle()] without a treatment node: the mean of `y_col`,
#' adjusting for missingness on `adj` through a censoring node. The estimate
#' and its influence-curve standard error are ltmle's; the CI uses a
#' t-distribution with \eqn{n - 2} degrees of freedom (\eqn{n} = clusters with
#' `id_col`, otherwise observations), bounded to the range of `Y`, as in
#' [single_stage_tmle()].
#'
#' @inheritParams single_stage_tmle
#' @param return_ic If `TRUE`, return a list with the result in `est` and the
#'   influence curve of the mean in `ics` (the input [ic_contrast()] uses):
#'   `ic_means`, a one-column matrix (`mean`) on the original scale of `Y`,
#'   one row per cluster with `id_col` (rownames: the cluster ids), otherwise
#'   one row per observation; `est` (`mean`); and `n`. Default `FALSE`.
#' @return A one-row `data.frame` with `prev_est`, `prev_ci_lo`,
#'   `prev_ci_hi`; with `return_ic = TRUE`, a list (see `return_ic`).
#' @examplesIf requireNamespace("nbpMatching", quietly = TRUE)
#' set.seed(1)
#' d <- sim_crt_mean(J = 10, n = 50)
#' single_stage_mean(d, "Y", adj = c("X1", "X2"), id_col = "id")
#' @export
single_stage_mean <- function(data, y_col, adj = NULL, id_col = NULL,
                              sl_library = NULL, cnode = TRUE, return_ic = FALSE) {
  d <- single_stage_data(data, y_col, NULL, adj, cnode)
  id <- if (is.null(id_col)) NULL else as_dt_copy(data)[[id_col]]
  fit <- suppressMessages(ltmle::ltmle(
    d$data, Anodes = NULL, abar = NULL, Cnodes = d$cnodes, Ynodes = "Y",
    SL.library = sl_library, variance.method = "ic", id = id,
    estimate.time = FALSE
  ))
  # estimate and IC-based SE as reported by ltmle; CI with t(n - 2), n = IC rows (clusters or rows)
  sm <- summary(fit)$treatment
  out <- data.frame(single_stage_ci(sm$estimate, sm$std.dev, length(fit$IC$tmle), "prev",
                                    bounds = ltmle_yrange(fit)))
  warn_na_columns(out, "single_stage_mean")
  if (!return_ic) return(out)
  # ltmle's IC is on its internal [0, 1] scale: multiply by the range of Y
  ic <- matrix(as.numeric(fit$IC$tmle) * diff(ltmle_yrange(fit)), ncol = 1, dimnames = list(NULL, "mean"))
  if (!is.null(id)) {
    ids <- sort(unique(id))
    if (length(ids) != nrow(ic)) stopf("Expected one influence-curve row per id (%d ids, %d rows).", length(ids), nrow(ic))
    rownames(ic) <- as.character(ids)
  }
  list(est = out, ics = list(ic_means = ic, est = c(mean = unname(sm$estimate)), n = nrow(ic),
                             df = single_stage_df(nrow(ic))))
}


#' Contrasts between fits that share clusters, from their influence curves
#'
#' Compares estimates from two fits on the **same clusters** (for example one
#' effect in two subgroups of participants within the same communities), with
#' inference from the per-cluster influence curves (ICs). Accepts the results
#' of [stage2_tmle()] with `return_ic = TRUE`, [single_stage_tmle()] with
#' `id_col`, and [single_stage_mean()] with `id_col` and `return_ic = TRUE`.
#'
#' **Effects** (`estimate = NULL`, the default). For [stage2_tmle()] fits,
#' the contrast of each fit's own effect, from the effect's IC: the difference
#' in differences (`diff_diff`) for `effect = "difference"` fits, the ratio of
#' ratios (`ratio_ratio`) for `"ratio"` fits, and the ratio of odds ratios
#' (`or_ratio`) for `"odds_ratio"` fits; it stops if the two fits' effects
#' differ. For single-stage fits (which estimate both), both:
#' * `diff_diff`: (treatment - control in `fit1`) - (treatment - control in
#'   `fit2`), and
#' * `ratio_ratio`: (treatment / control in `fit1`) / (treatment / control in
#'   `fit2`).
#'
#' **Single estimates** (`estimate` given): the named estimate of each fit,
#' `"treatment"` or `"control"` (an arm-specific mean) or `"mean"` (from
#' [single_stage_mean()]); one name for both fits, or two (for `fit1`, then
#' `fit2`). Returns `difference` (estimate 1 - estimate 2) and `ratio`
#' (estimate 1 / estimate 2). With `fit2 = NULL`, two names compare two
#' estimates of `fit1` (e.g. its treatment and control means), and one name
#' gives that estimate alone (row `estimate`).
#'
#' The IC of a difference is the difference of the ICs; ratios use the delta
#' method on the log scale (IC1 / estimate 1 - IC2 / estimate 2). The variance
#' is `var(IC) / J` over the `J` clusters, and the CI and p-value use the
#' fits' degrees of freedom (the smaller if they differ): for
#' [stage2_tmle()] fits their `df` (\eqn{J - 2}, pairs minus 1, or the normal
#' above 40); for single-stage fits \eqn{J - 2}, whatever `J`. Rows are matched by cluster id. Pair
#' matching is not used: the contrast treats clusters as the independent
#' units, also for `stage2_tmle(break_match = FALSE)` fits. Warns when a ratio
#' denominator is (near) zero: below 1e-6 times max(1, the matching
#' numerator).
#'
#' **Clusters.** The two fits' influence curves are matched **by cluster id**
#' (the row names of each fit's `ics$ic_means`, i.e. the `id` / `id_col`
#' values), not by position or by their number. Both fits must cover exactly
#' the same set of cluster ids; otherwise the function stops. Contrasts between
#' subgroups made of *different* clusters (e.g. Kenya vs Uganda) are not
#' supported in this version (crtmle 1.0.0).
#'
#' **The ids must be the true cluster ids.** If the clusters are renumbered
#' within each subgroup (e.g. 1 to 8 in both), different clusters get the same
#' ids, `ic_contrast()` treats them as the same clusters, and the variance is
#' wrong. This cannot be detected from the influence curves.
#'
#' @param fit1,fit2 Fits with influence curves (see above). `fit2` may be
#'   `NULL` only with `estimate`.
#' @param estimate `NULL` (default) to contrast effects; otherwise one or two
#'   of `"treatment"`, `"control"`, `"mean"` to contrast single estimates.
#' @param sig_level Significance level for the CI and test. Default 0.05.
#' @param return_ic If `TRUE`, return a list with the result in `est` and the
#'   per-cluster ICs of each row in `ic` (a matrix, one column per row of
#'   `est`; ratios on the log scale). Default `FALSE`.
#' @return A `data.frame` with columns `est`, `ci_lo`, `ci_hi`, `pval`
#'   (two-sided) and rows `diff_diff`, `ratio_ratio`, `or_ratio` (effects), `difference`,
#'   `ratio` (two estimates) or `estimate` (one). With `return_ic = TRUE`, a
#'   list (see `return_ic`); the standard error of a row is
#'   `sqrt(var(ic[, row]) / nrow(ic))` (log scale for the ratios).
#' @examplesIf requireNamespace("nbpMatching", quietly = TRUE)
#' set.seed(1)
#' d <- sim_crt_mean(J = 10, n = 200)
#' # two subgroups of participants within the same clusters: X2 above / below its cluster median
#' upper <- d$X2 > ave(d$X2, d$id, FUN = median)
#' sub <- function(rows) {
#'   s1 <- stage1_mean(d[rows], "Y", clust_cov = "X1.c")  # Stage 1: mean among the measured
#'   s1$Y <- s1$est
#'   add_weights(s1, level = "cluster")
#' }
#' f1 <- stage2_tmle(sub(upper), effect = "difference", outcome_adj = "X1.c", return_ic = TRUE)
#' f0 <- stage2_tmle(sub(!upper), effect = "difference", outcome_adj = "X1.c", return_ic = TRUE)
#' # effect modification: difference in differences and ratio of ratios
#' ic_contrast(f1, f0)
#' # the treatment-arm means of the two subgroups
#' ic_contrast(f1, f0, estimate = "treatment")
#' @export
ic_contrast <- function(fit1, fit2 = NULL, estimate = NULL, sig_level = 0.05, return_ic = FALSE) {
  if (is.null(estimate)) {
    if (is.null(fit2)) stopf("ic_contrast() needs `fit2` to contrast effects (or give `estimate`).")
    p1 <- ic_parts(fit1, "fit1"); p2 <- ic_parts(fit2, "fit2")
    if (is.null(p1$effect) && is.null(p2$effect)) {
      # single-stage fits: both the difference in differences and the ratio of ratios
      out <- ic_contrast_effects(p1, p2, sig_level)
    } else if (!identical(p1$effect, p2$effect)) {
      stopf(paste0("The two fits estimate different effects (fit1: %s, fit2: %s); ic_contrast() contrasts ",
                   "fits of the same effect (or give `estimate`)."),
            if (is.null(p1$effect)) "none (single-stage)" else p1$effect,
            if (is.null(p2$effect)) "none (single-stage)" else p2$effect)
    } else {
      out <- ic_contrast_own(p1, p2, sig_level)
    }
  } else {
    if (!length(estimate) %in% 1:2) stopf("`estimate` must be one or two names.")
    est_names <- rep_len(estimate, 2)
    p1 <- ic_parts(fit1, "fit1")
    p2 <- if (is.null(fit2)) p1 else ic_parts(fit2, "fit2")
    a <- ic_pick(p1, est_names[1], "fit1")
    if (is.null(fit2) && length(estimate) == 1L) {
      out <- ic_contrast_one(a, sig_level)
    } else {
      b <- ic_pick(p2, est_names[2], if (is.null(fit2)) "fit1" else "fit2")
      out <- ic_contrast_two(a, b, sig_level)
    }
  }
  if (return_ic) out else out$est
}


# ---- ic_contrast() internals -------------------------------------------------------------

#' Internal: the influence-curve parts of a fit for [ic_contrast()]
#'
#' Accepts a fit with an `ics` element ([single_stage_tmle()],
#' `stage2_tmle(return_ic = TRUE)`, `single_stage_mean(return_ic = TRUE)`) or
#' such an `ics` list itself.
#' @keywords internal
ic_parts <- function(fit, label) {
  ics <- if (is.list(fit) && !is.null(fit$ics)) fit$ics else fit
  if (!is.list(ics) || is.null(ics$ic_means) || is.null(ics$est)) {
    stopf(paste0("%s has no influence curves: use stage2_tmle(return_ic = TRUE), single_stage_tmle(), ",
                 "or single_stage_mean(return_ic = TRUE)."), label)
  }
  if (is.null(rownames(ics$ic_means))) {
    stopf("ic_contrast() needs fits with cluster ids: call single_stage_tmle() or single_stage_mean() with `id_col`.")
  }
  ics
}

#' Internal: one estimate and its per-cluster IC from [ic_parts()]
#' @keywords internal
ic_pick <- function(parts, name, label) {
  if (!name %in% colnames(parts$ic_means) || !name %in% names(parts$est)) {
    stopf("%s has no estimate \"%s\" (it has: %s).", label, name, paste(colnames(parts$ic_means), collapse = ", "))
  }
  list(est = unname(parts$est[name]), ic = parts$ic_means[, name], ids = rownames(parts$ic_means),
       df = ic_df(parts))
}

#' Internal: stop unless two fits cover the same clusters; return the order aligning `ids2` to `ids1`
#' @keywords internal
ic_align <- function(ids1, ids2) {
  only1 <- setdiff(ids1, ids2)
  only2 <- setdiff(ids2, ids1)
  if (length(only1) || length(only2)) {
    show <- function(x) {
      if (!length(x)) return("none")
      if (length(x) > 10) paste0(paste(x[1:10], collapse = ", "), ", ... (", length(x), " in all)")
      else paste(x, collapse = ", ")
    }
    stopf(paste0("The two fits have different clusters (only in fit1: %s; only in fit2: %s). ",
                 "Contrasts between fits on different clusters (e.g. Kenya vs Uganda) are not supported ",
                 "in crtmle 1.0.0; ic_contrast() compares fits on the same clusters (e.g. subgroups of ",
                 "participants within the same communities). Cluster ids must be the true ids ",
                 "(renumbering within subgroups makes different clusters look the same)."),
          show(only1), show(only2))
  }
  match(ids1, ids2)
}

#' Internal: the [ic_contrast()] result: rows (one-row data.tables from [ic_row()]) as a
#' data.frame with row names, and the IC matrix with the cluster ids as row names
#' @keywords internal
ic_result <- function(rows, ic, ids) {
  est <- as.data.frame(do.call(rbind, rows))
  rownames(est) <- names(rows)
  rownames(ic) <- ids
  list(est = est, ic = ic)
}

#' Internal: inference for one IC-based estimate, as a one-row data.table
#'
#' t with `df` degrees of freedom (the fits' df; `Inf` gives the normal).
#' @keywords internal
ic_row <- function(psi_hat, ic, log, sig_level, df) {
  n <- length(ic)
  r <- get_inference(goal = if (log) "aRR" else "RD", psi_hat = psi_hat, se = sqrt(stats::var(ic) / n),
                     df = df, sig_level = sig_level, t_always = TRUE)
  r[, c("est", "ci_lo", "ci_hi", "pval")]
}

#' Internal: the degrees of freedom of a contrast: the fits' df (the smaller if they differ; n - 2 for
#' influence curves without a df)
#' @keywords internal
ic_df <- function(...) {
  dfs <- vapply(list(...), function(p) if (is.null(p$df)) single_stage_df(nrow(p$ic_means)) else p$df, numeric(1))
  min(dfs)
}

#' Internal: difference in differences and ratio of ratios of two effects
#' @keywords internal
ic_contrast_effects <- function(p1, p2, sig_level) {
  ic1 <- p1$ic_means; ic2 <- p2$ic_means
  for (k in list(list(ic1, "fit1"), list(ic2, "fit2"))) {
    if (!all(c("control", "treatment") %in% colnames(k[[1]]))) {
      stopf("%s is not an effect (no control and treatment means): give `estimate` to contrast single estimates.", k[[2]])
    }
  }
  ic1 <- ic1[, c("control", "treatment"), drop = FALSE]
  ic2 <- ic2[, c("control", "treatment"), drop = FALSE]
  ic2 <- ic2[ic_align(rownames(ic1), rownames(ic2)), , drop = FALSE]
  e1 <- p1$est; e2 <- p2$est

  # difference scale: mu1 - mu0 - (mu3 - mu2)
  rd_est <- as.numeric(e1["treatment"] - e1["control"] - (e2["treatment"] - e2["control"]))
  rd_ic  <- as.numeric(ic1[, 2] - ic1[, 1] - (ic2[, 2] - ic2[, 1]))

  # ratio of ratios, log scale: (mu1 / mu0) / (mu3 / mu2)
  mu0 <- as.numeric(e1["control"]); mu1 <- as.numeric(e1["treatment"])
  mu2 <- as.numeric(e2["control"]); mu3 <- as.numeric(e2["treatment"])
  if (near_zero_den(mu0, mu1) || near_zero_den(mu3, mu2))
    warn_near_zero("ic_contrast", "a ratio-of-ratios denominator (fit1 control or fit2 treatment mean)")
  rr_est <- log((mu1 / mu0) / (mu3 / mu2))
  rr_ic  <- as.numeric((-1 / mu0) * ic1[, 1] + (1 / mu1) * ic1[, 2] + (1 / mu2) * ic2[, 1] - (1 / mu3) * ic2[, 2])

  df <- ic_df(p1, p2)
  ic_result(list(diff_diff = ic_row(rd_est, rd_ic, FALSE, sig_level, df),
                 ratio_ratio = ic_row(rr_est, rr_ic, TRUE, sig_level, df)),
            cbind(diff_diff = rd_ic, ratio_ratio = rr_ic), rownames(ic1))
}

#' Internal: contrast of two Stage 2 fits' own effects, from the effects' ICs
#'
#' Difference fits: the difference in differences; ratio fits: the ratio of
#' ratios; odds-ratio fits: the ratio of odds ratios (both on the log scale,
#' where the effects' ICs are).
#' @keywords internal
ic_contrast_own <- function(p1, p2, sig_level) {
  ids1 <- names(p1$ic_effect)
  ord <- ic_align(ids1, names(p2$ic_effect))
  ic <- as.numeric(p1$ic_effect - p2$ic_effect[ord])
  eff <- function(e) {
    t <- e[["treatment"]]; c0 <- e[["control"]]
    switch(p1$effect, difference = t - c0, ratio = log(t / c0), odds_ratio = log((t / (1 - t)) / (c0 / (1 - c0))))
  }
  if (p1$effect != "difference" &&
      (near_zero_den(p1$est[["control"]], p1$est[["treatment"]]) || near_zero_den(p2$est[["treatment"]], p2$est[["control"]])))
    warn_near_zero("ic_contrast", "a ratio-of-ratios denominator (fit1 control or fit2 treatment mean)")
  row <- c(difference = "diff_diff", ratio = "ratio_ratio", odds_ratio = "or_ratio")[[p1$effect]]
  df <- ic_df(p1, p2)
  ic_result(stats::setNames(list(ic_row(eff(p1$est) - eff(p2$est), ic, p1$effect != "difference", sig_level, df)), row),
            matrix(ic, ncol = 1, dimnames = list(NULL, row)), ids1)
}

#' Internal: difference and ratio of two single estimates
#' @keywords internal
ic_contrast_two <- function(a, b, sig_level) {
  ord <- ic_align(a$ids, b$ids)
  ic_b <- b$ic[ord]
  if (near_zero_den(b$est, a$est)) warn_near_zero("ic_contrast", "the ratio denominator (estimate 2)")
  d_ic <- as.numeric(a$ic - ic_b)
  r_ic <- as.numeric(1 / a$est * a$ic - 1 / b$est * ic_b)
  df <- min(a$df, b$df)
  ic_result(list(difference = ic_row(a$est - b$est, d_ic, FALSE, sig_level, df),
                 ratio = ic_row(log(a$est / b$est), r_ic, TRUE, sig_level, df)),
            cbind(difference = d_ic, ratio = r_ic), a$ids)
}

#' Internal: one estimate with its IC-based CI
#' @keywords internal
ic_contrast_one <- function(a, sig_level) {
  ic_result(list(estimate = ic_row(a$est, as.numeric(a$ic), FALSE, sig_level, a$df)),
            cbind(estimate = as.numeric(a$ic)), a$ids)
}


# ---- internal helpers --------------------------------------------------------------------

#' Internal: warn when a returned value is NA, naming the columns
#' @keywords internal
warn_na_columns <- function(x, fun) {
  na <- names(x)[vapply(x, function(v) any(is.na(v)), logical(1))]
  if (length(na)) warning(sprintf("%s() returned NA for: %s", fun, paste(na, collapse = ", ")), call. = FALSE)
  invisible(na)
}

#' Internal: build the ltmle data for the single-stage estimators
#'
#' Columns `c(adj, "A", "C", "Y")` in that order (`A` only if `arm_col` is
#' given, `C` only if `cnode`), as a `data.table`, the form the analysis code
#' passes to ltmle.
#' @keywords internal
single_stage_data <- function(data, y_col, arm_col, adj, cnode) {
  d <- as_dt_copy(data)
  reserved <- intersect(adj, c("A", "C", "Y"))
  if (length(reserved)) stopf("`adj` must not contain the reserved names: %s", paste(reserved, collapse = ", "))
  for (v in c(y_col, arm_col, adj)) if (!v %in% names(d)) stopf("Column '%s' is not in `data`.", v)
  if (!is.null(arm_col)) data.table::set(d, j = "A", value = d[[arm_col]])
  data.table::set(d, j = "Y", value = d[[y_col]])
  if (cnode) {
    data.table::set(d, j = "C", value = ltmle::BinaryToCensoring(is.censored = is.na(d[["Y"]])))
  } else if (anyNA(d[["Y"]])) {
    stopf("`cnode = FALSE` needs an outcome without missing values.")
  }
  cols <- c(adj, if (!is.null(arm_col)) "A", if (cnode) "C", "Y")
  list(data = d[, .SD, .SDcols = cols], cnodes = if (cnode) "C" else NULL)
}


#' Internal: degrees of freedom of the single-stage t-distribution
#'
#' `n - 2`, with `n` the number of rows of the influence curve: clusters when
#' an `id` is given, otherwise observations. Used by [single_stage_tmle()],
#' [single_stage_mean()] and [ic_contrast()] (t always; see [get_inference()]).
#' @keywords internal
single_stage_df <- function(n) n - 2L

#' Internal: one single-stage estimate with its CI (and p-value)
#'
#' The estimate is passed through unchanged. The CI is `est +/- t(n - 2) * se`
#' ([get_inference()] with `t_always = TRUE`), on the log scale when `log =
#' TRUE` (then exponentiated), and bounded to `bounds` (as ltmle bounds the
#' treatment-specific means to the range of `Y` and the additive effect to
#' plus/minus that range). The p-value is two-sided for 0 (log scale: log 1).
#' @return A one-row `data.frame` with `<prefix>_est`, `_ci_lo`, `_ci_hi`
#'   (and `_pval`).
#' @keywords internal
single_stage_ci <- function(est, se, n, prefix, bounds = NULL, pval = FALSE, log = FALSE) {
  est <- unname(as.numeric(est))
  if (is.na(est) || is.na(se) || n < 3) {
    r <- list(est = est, ci_lo = NA_real_, ci_hi = NA_real_)
  } else {
    inf <- get_inference(goal = if (log) "aRR" else "RD", psi_hat = if (log) log(est) else est,
                         se = se, df = single_stage_df(n), t_always = TRUE)
    ci <- c(inf$ci_lo, inf$ci_hi)
    if (!is.null(bounds)) ci <- pmin(pmax(ci, min(bounds)), max(bounds))
    r <- list(est = est, ci_lo = ci[1], ci_hi = ci[2], pval = inf$pval)
  }
  if (!pval) {
    r$pval <- NULL
  } else if (is.null(r$pval)) {
    r$pval <- NA_real_
  }
  names(r) <- paste(prefix, names(r), sep = "_")
  as.data.frame(r)
}

#' Internal: relative effect M1 / M0 from the influence curves of the two means
#'
#' Delta method on the log scale: IC `IC_M1 / M1 - IC_M0 / M0`, SE
#' `sqrt(var(IC) / n)`, CI and p-value from [single_stage_ci()] (t with
#' `n - 2` df), CI exponentiated. The estimate is `rr_est` when given (ltmle's
#' relative risk for binary outcomes), otherwise `M1 / M0`. `NA` (with a warning) if a
#' mean is `<= 0`.
#' @param ics The result of [ltmle_ics()].
#' @param rr_est Optional estimate to report (ltmle's, for binary outcomes).
#' @return A one-row `data.frame` with `rel_est`, `rel_ci_lo`, `rel_ci_hi`,
#'   `rel_pval`.
#' @keywords internal
single_stage_rr <- function(ics, rr_est = NULL) {
  m0 <- unname(ics$est["control"]); m1 <- unname(ics$est["treatment"])
  if (!isTRUE(m0 > 0 && m1 > 0)) {
    warning(sprintf("single_stage_tmle(): relative effect undefined (a treatment-specific mean <= 0: control %g, treatment %g).",
                    m0, m1), call. = FALSE)
    return(data.frame(rel_est = NA_real_, rel_ci_lo = NA_real_, rel_ci_hi = NA_real_, rel_pval = NA_real_))
  }
  if (near_zero_den(m0, m1)) warn_near_zero("single_stage_tmle", "the control-arm mean (relative-effect denominator)")
  ic <- ics$ic_means[, "treatment"] / m1 - ics$ic_means[, "control"] / m0
  n <- length(ic)
  est <- if (is.null(rr_est)) m1 / m0 else rr_est
  single_stage_ci(est, sqrt(stats::var(ic) / n), n, "rel", pval = TRUE, log = TRUE)
}

#' Internal: the range of `Y` ltmle used (its `[0, 1]` transform), or `c(0, 1)`
#' @keywords internal
ltmle_yrange <- function(fit) {
  if (isTRUE(fit$transformOutcome)) attr(fit$transformOutcome, "Yrange") else c(0, 1)
}

#' Internal: influence curves of the treatment-specific means from an ltmle fit
#'
#' For `ltmle(..., abar = list(1, 0), variance.method = "ic")`, the TMLE
#' estimate and IC of the saturated logistic MSM are `fit$beta` and `fit$IC`
#' (one row per `id` when `id` is given: ltmle sums the IC within `id`, times
#' J/N, rows in `sort(unique(id))` order). They are transformed to the two
#' treatment-specific means, first on ltmle's internal `[0, 1]` scale and then
#' on the original scale of `Y` (means shift by `min(Y)`; ICs scale by
#' `diff(range(Y))`). Same computation as the analysis code's
#' `get_ltmle_ICs()`, except that it does not warn when RR or OR is undefined on
#' the original scale (a mean <= 0; Y outside `[0, 1]`): those entries of `est`
#' are then `NA`.
#' @param fit An `ltmleEffectMeasures` fit.
#' @param id The cluster ids passed to ltmle, or `NULL`.
#' @return A list with `ic_means` (columns `control`, `treatment`), `est`
#'   (named: `control`, `treatment`, `ATE`, `RR`, `OR`) and `n`.
#' @keywords internal
ltmle_ics <- function(fit, id = NULL) {
  stopifnot(inherits(fit, "ltmleEffectMeasures"))
  b    <- as.numeric(fit$beta)
  IC.b <- as.matrix(fit$IC)
  n    <- nrow(IC.b)
  Yrange <- if (isTRUE(fit$transformOutcome)) attr(fit$transformOutcome, "Yrange") else c(0, 1)
  lo <- min(Yrange)
  w  <- diff(Yrange)

  y0 <- stats::plogis(b[1])
  y1 <- stats::plogis(b[1] + b[2])
  d0 <- y0 * (1 - y0)
  d1 <- y1 * (1 - y1)
  IC.y0 <- d0 * IC.b[, 1]
  IC.y1 <- d1 * (IC.b[, 1] + IC.b[, 2])

  M0 <- lo + w * y0
  M1 <- lo + w * y1
  IC.M0 <- w * IC.y0
  IC.M1 <- w * IC.y1
  ok.RR <- M0 > 0 && M1 > 0
  ok.OR <- Yrange[1] >= 0 && Yrange[2] <= 1

  ic_means <- cbind(control = IC.M0, treatment = IC.M1)
  if (!is.null(id)) {
    ids <- sort(unique(id))
    if (length(ids) != n) stopf("Expected one influence-curve row per id (%d ids, %d rows).", length(ids), n)
    rownames(ic_means) <- as.character(ids)
  }
  est <- c(control = M0, treatment = M1, ATE = M1 - M0,
           RR = if (ok.RR) M1 / M0 else NA_real_,
           OR = if (ok.OR) (M1 / (1 - M1)) / (M0 / (1 - M0)) else NA_real_)
  list(ic_means = ic_means, est = est, n = n, df = single_stage_df(n))
}
