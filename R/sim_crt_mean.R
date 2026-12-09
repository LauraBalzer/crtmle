# Exported simulation helpers: one cluster randomized trial from the main simulation of
# Balzer et al. (2023), as an analyst would see it, and its population truth. Thin wrappers over
# the internal generators in sim_data.R (gen_data_complex(), get_obs(), get_truth_pop()).


#' Simulate a cluster randomized trial (Balzer et al. 2023 design)
#'
#' Generates one pair-matched cluster randomized trial from the main
#' simulation of Balzer et al. (2023, Section 4): individual covariates `X1`,
#' `X2`, a post-baseline covariate `M` affected by the intervention, and a
#' binary outcome `Y` that is measured differentially by arm and by `M`.
#' Intended for examples, vignettes and simulation studies. Needs the
#' `nbpMatching` package (in Suggests) for the pair matching.
#'
#' @param J Number of clusters (even; clusters are pair-matched). Default 30.
#' @param n Possible cluster sizes; each cluster's size is drawn from them.
#'   Default `c(100, 150, 200)`.
#' @param effect If `TRUE` (default), the intervention has an effect;
#'   `FALSE` simulates under the null.
#' @param counterfactuals If `TRUE`, also return the counterfactual outcomes
#'   `Y.1`, `Y.0` and the fully observed outcome. Default `FALSE`.
#'
#' @return A `data.table` with one row per participant:
#' * `id` (cluster), `pair` (matched pair), `U` (= 1), `n_indv` (cluster size), `A` (cluster-level
#'   treatment, 0/1);
#' * `X1`, `X2` (baseline covariates), `M` (post-baseline covariate),
#'   `X1.c`, `X2.c` (cluster means of `X1`, `X2`);
#' * `Delta` (1 = outcome measured) and `Y` (the outcome; `NA` when not
#'   measured, the form [stage1_mean()] expects);
#' * with `counterfactuals = TRUE`: `Y_full` (the outcome before masking),
#'   `Y.1`, `Y.0`.
#'
#' @references Balzer L.B., van der Laan M., Ayieko J., Kamya M., Chamie G., Schwab J.,
#'   Havlir D.V., Petersen M.L. (2023). Two-Stage TMLE to reduce bias and improve efficiency in cluster randomized
#'   trials. *Biostatistics* 24(2):502-517. \doi{10.1093/biostatistics/kxab043}
#' @seealso [sim_study_balzer2023()] for the simulation study of this design;
#'   [sim_crt_ratio()].
#' @examplesIf requireNamespace("nbpMatching", quietly = TRUE)
#' set.seed(1)
#' d <- sim_crt_mean(J = 10, n = 50)
#' head(d)
#' d[, .(n = .N, measured = mean(Delta)), by = .(id, A)]
#' @export
sim_crt_mean <- function(J = 30, n = c(100, 150, 200), effect = TRUE, counterfactuals = FALSE) {
  if (!is.numeric(J) || length(J) != 1 || J < 2 || J %% 2 != 0) stopf("`J` must be an even number >= 2.")
  X <- gen_data_complex(effect = effect, n = n, J = J)
  O <- data.table::as.data.table(get_obs(X, exclude = FALSE))
  O[, Y := ifelse(Delta == 1, Y, NA_real_)]
  if (counterfactuals) {
    O[, `:=`(Y_full = X$Y, Y.1 = X$Y.1, Y.0 = X$Y.0)]
  }
  O[]
}


#' Internal: population effects of the simulated trial design
#'
#' The true cluster-level treatment-specific means, their difference and
#' their ratio of the [sim_crt_mean()] design (used by
#' [sim_study_balzer2023()]), from a large counterfactual sample
#' of clusters. Needs the `nbpMatching` package, as [sim_crt_mean()].
#'
#' @inheritParams sim_crt_mean
#' @param J Number of clusters in the counterfactual sample. Default 5000
#'   (as in the paper); smaller values are faster but noisier.
#'
#' @return A one-row `data.frame` with `Risk1.C`, `Risk0.C` (cluster-level
#'   treatment-specific means), `RD`, `aRR`, and the coefficients of
#'   variation `k.con`, `k.txt`, `km`.
#' @seealso [sim_crt_mean()]
#' @keywords internal
sim_crt_mean_truth <- function(J = 5000, n = c(100, 150, 200), effect = TRUE) {
  if (!is.numeric(J) || length(J) != 1 || J < 2 || J %% 2 != 0) stopf("`J` must be an even number >= 2.")
  get_truth_pop(do_complex = TRUE, effect = effect, n = n, J = J)
}
