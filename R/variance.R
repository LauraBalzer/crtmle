#' Influence-curve-based variance estimator for Stage 2 TMLE
#'
#' Computes the arm-specific means \eqn{\psi_1}, \eqn{\psi_0} (unless given),
#' the influence curves (ICs) of the two means, `ic1` and `ic0`, and the IC of
#' the effect, `ic`, all on the original outcome scale and one value per
#' cluster, and from them the variances. For pair-matched designs, also the
#' variance treating each pair as the independent unit.
#'
#' **Scale.** The IC of the effect is on the scale of `goal`: the difference
#' for `"RD"`, and the **log scale** for `"aRR"` and `"OR"` (delta method:
#' \eqn{IC_1/\psi_1 - IC_0/\psi_0} for the log ratio). So the variances
#' `var_break` and `var_pair` of relative effects are those of the log ratio,
#' and their CIs are built on the log scale and exponentiated.
#'
#' **Unscaling.** The ICs of the means are computed on the working `[0, 1]`
#' scale of the outcome and multiplied by `(scale_max - scale_min)`. They are
#' residual-type terms (`alpha * H * (Y - Q*)`, plus `Q* - psi` for the
#' population effect), so unscaling is a multiplication only; no shift. (The
#' analysis code added `scale_min`, which left the variance unchanged.)
#'
#' @param goal One of `"RD"`, `"aRR"`, `"OR"`.
#' @param target One of `"clust"`, `"indv"`.
#' @param vdata Data augmented with `alpha`, `H.1W`, `H.0W`, `Y` (working
#'   scale), `Qbar1W.star`, `Qbar0W.star`, `id`, and (for pair-matched) `pair`.
#' @param psi1,psi0 The arm-specific means on the original outcome scale; if
#'   `NULL` (default), computed from `vdata` (the weighted mean of
#'   `Qbar*_a`, by cluster first for individual-level data at the cluster
#'   level). Cross-validation passes the training fit's.
#' @param sample_effect Logical. `TRUE` (default) uses the sample-effect IC
#'   (no centering term); `FALSE` adds the centering term
#'   \eqn{\bar{Q}^*_a - \psi_a} for the population effect. The centering is done
#'   on the working `[0, 1]` scale of \eqn{\bar{Q}^*} (\eqn{\psi_a} rescaled
#'   with `scale_min`, `scale_max`) and then unscaled like the other terms. (The
#'   analysis code's `get.IC.variance(sample.effect = FALSE)` centered on the
#'   original-scale \eqn{\psi_a}, which is the same only when the outcome is not
#'   rescaled.)
#' @param scale_min,scale_max Outcome-rescaling parameters.
#' @param return_ic If `TRUE`, also return `ics`, the per-cluster ICs in the
#'   form [stage2_tmle()] returns them (see its `return_ic`).
#' @param doing_cv Logical. Suppresses some print/verbose output when called
#'   from inside cross-validation.
#' @param verbose Logical.
#'
#' @return A list with `psi1`, `psi0`, `ic1`, `var_psi1`, `ic0`, `var_psi0`,
#'   `ic`, `var_break`, `ic_paired`, `var_pair`, `ids` (the cluster ids of the
#'   IC values), and `ics` with `return_ic = TRUE`.
#'
#' @keywords internal
get_ic_variance <- function(goal, target = "clust", vdata,
                            psi1 = NULL, psi0 = NULL,
                            sample_effect = TRUE,
                            scale_min = 0, scale_max = 1,
                            return_ic = FALSE,
                            doing_cv = FALSE, verbose = FALSE) {
  goal <- match.arg(goal, c("RD", "aRR", "OR"))
  target <- match.arg(target, c("clust", "indv"))

  J <- length(unique(vdata$id))
  indv_data <- nrow(vdata) > J

  # arm-specific means, on the original outcome scale
  if (is.null(psi1) || is.null(psi0)) {
    if (indv_data && target == "clust") {
      if (!doing_cv) vmsg(verbose, "data=indv; target=clust")
      psi1 <- mean(stats::aggregate(data.frame(x = vdata$alpha * vdata$Qbar1W.star),
                                    by = list(vdata$id), FUN = sum)$x)
      psi0 <- mean(stats::aggregate(data.frame(x = vdata$alpha * vdata$Qbar0W.star),
                                    by = list(vdata$id), FUN = sum)$x)
    } else {
      psi1 <- mean(vdata$alpha * vdata$Qbar1W.star)
      psi0 <- mean(vdata$alpha * vdata$Qbar0W.star)
    }
    psi1 <- psi1 * (scale_max - scale_min) + scale_min
    psi0 <- psi0 * (scale_max - scale_min) + scale_min
  }

  # ICs of the two means, on the working [0, 1] scale
  if (sample_effect) {
    ic1 <- vdata$alpha * vdata$H.1W * (vdata$Y - vdata$Qbar1W.star)
    ic0 <- vdata$alpha * vdata$H.0W * (vdata$Y - vdata$Qbar0W.star)
  } else {
    # center on the working [0, 1] scale of Qbar*, where psi1, psi0 are on the original scale
    r1 <- (psi1 - scale_min) / (scale_max - scale_min)
    r0 <- (psi0 - scale_min) / (scale_max - scale_min)
    ic1 <- vdata$alpha * (
      vdata$H.1W * (vdata$Y - vdata$Qbar1W.star) + vdata$Qbar1W.star - r1
    )
    ic0 <- vdata$alpha * (
      vdata$H.0W * (vdata$Y - vdata$Qbar0W.star) + vdata$Qbar0W.star - r0
    )
  }

  # Unscale: multiplication only (see Details)
  ic1 <- ic1 * (scale_max - scale_min)
  ic0 <- ic0 * (scale_max - scale_min)

  # one value per cluster: summed by cluster (sorted-id order) for individual-level data
  ids <- vdata$id
  if (indv_data) {
    if (target == "clust") {
      if (!doing_cv) vmsg(verbose, "data=indv; target=clust")
      ic1 <- stats::aggregate(ic1, by = list(vdata$id), FUN = sum)[, -1]
      ic0 <- stats::aggregate(ic0, by = list(vdata$id), FUN = sum)[, -1]
    } else {
      if (!doing_cv) vmsg(verbose, "data=indv; target=indv")
      ic1 <- c(household_ic(as.matrix(ic1), id = vdata$id))
      ic0 <- c(household_ic(as.matrix(ic0), id = vdata$id))
    }
    ids <- levels(factor(vdata$id))
  }

  # the IC of the effect: the difference, or the log ratio (delta method)
  ic <- switch(goal,
    RD  = ic1 - ic0,
    aRR = (1 / psi1) * ic1 - (1 / psi0) * ic0,
    OR  = (1 / psi1) * ic1 + (1 / (1 - psi1)) * ic1
        - (1 / (1 - psi0)) * ic0 - (1 / psi0) * ic0
  )

  var_psi1 <- stats::var(ic1) / J
  var_psi0 <- stats::var(ic0) / J
  var_break <- stats::var(ic) / J

  # pair-matched: the IC of each pair is half the sum of its two clusters'; each cluster's pair is
  # matched to its IC value by id (the ICs are in row order for cluster-level data)
  if ("pair" %in% names(vdata)) {
    pair_of <- vdata$pair[match(as.character(ids), as.character(vdata$id))]
    pairs <- unique(pair_of)
    ic_paired <- vapply(pairs, function(p) 0.5 * sum(ic[pair_of %in% p]), numeric(1))
    var_pair <- stats::var(ic_paired) / length(pairs)
  } else {
    ic_paired <- NA_real_
    var_pair <- NA_real_
  }

  out <- list(psi1 = psi1, psi0 = psi0,
              ic1 = ic1, var_psi1 = var_psi1,
              ic0 = ic0, var_psi0 = var_psi0,
              ic = ic, var_break = var_break,
              ic_paired = ic_paired, var_pair = var_pair, ids = ids)
  if (return_ic) {
    ids_chr <- as.character(ids)
    ic_means <- cbind(control = as.numeric(ic0), treatment = as.numeric(ic1))
    rownames(ic_means) <- ids_chr
    out$ics <- list(ic_means = ic_means, ic_effect = stats::setNames(as.numeric(ic), ids_chr),
                    effect = c(RD = "difference", aRR = "ratio", OR = "odds_ratio")[[goal]],
                    est = c(control = psi0, treatment = psi1), n = nrow(ic_means))
  }
  out
}
