#' Add an `alpha` column of analysis weights
#'
#' Computes the weight `alpha` for each row of the input data per the
#' weighting scheme of Benitez et al. (2023). The scheme depends on
#' (i) whether the data are at the individual or cluster level, and
#' (ii) whether the effect is at the cluster or individual level.
#' [stage2_tmle()] calls it when its data have no `alpha` column.
#'
#' Let `J` denote the number of clusters, `N_j` the number of individuals in
#' cluster `j`, and `N_tot = sum_j N_j`. Then:
#'
#' | Data level | level = "cluster" | level = "individual" |
#' |------------|-------------------|----------------------|
#' | individual | `alpha = 1 / N_j`   | `alpha = 1`           |
#' | cluster    | `alpha = 1`         | `alpha = N_j * J / N_tot` |
#'
#' The weights sum to `J` (to `N_tot`, the number of rows, for
#' individual-level data at the individual level), which is what
#' [stage2_tmle()] expects: it averages `alpha * Q` over the rows (summing by
#' cluster first for individual-level data at the cluster level), and scales
#' the individual-level influence curve by `J / N_tot` itself. (Earlier
#' versions gave `alpha = J / N_tot` for individual-level data at the
#' individual level, which made [stage2_tmle()] return the arm means scaled by
#' `J / N_tot`.)
#'
#' **The number of individuals.** For individual-level data (more rows than
#' clusters) `N_j` is the number of rows of cluster `j`. For cluster-level data
#' (one row per cluster) and `level = "individual"`, it must be given in a
#' column `n_indv` (it need not be a row count: e.g. the number of cards
#' distributed in OPAL); cluster-level data and `level = "cluster"` need no
#' sizes.
#'
#' @param data A data frame / data.table with an `id` column (cluster id), and
#'   `n_indv` for cluster-level data with `level = "individual"`.
#' @param level One of `"cluster"` (cluster-level effect, the default) or
#'   `"individual"` (individual-level effect). (Formerly `target`: `"clust"`,
#'   `"indv"`.)
#'
#' @return A `data.table` (copy) with an added or overwritten `alpha` column.
#'
#' @examplesIf requireNamespace("nbpMatching", quietly = TRUE)
#' set.seed(1)
#' d <- sim_crt_mean(J = 10, n = 50)
#' s1 <- stage1_mean(d, "Y", adj_covars = c("X1", "X2", "M"))
#' add_weights(s1, level = "cluster")$alpha       # each cluster weighted equally
#' add_weights(s1, level = "individual")$alpha    # each participant weighted equally (uses n_indv)
#' @export
add_weights <- function(data, level = c("cluster", "individual")) {
  level <- match.arg(level)
  # as_dt_copy(): the caller's data are never changed in place
  data <- as_dt_copy(data)
  if (!"id" %in% names(data)) stopf("`data` must have an `id` column (cluster id).")
  J <- length(unique(data$id))
  if (nrow(data) > J) {
    # individual-level data: the cluster sizes are the row counts
    if (level == "cluster") {
      data[, alpha := 1 / .N, by = id]
    } else {
      data[, alpha := 1]
    }
  } else if (level == "cluster") {
    data[, alpha := 1]
  } else {
    if (!"n_indv" %in% names(data)) {
      stopf(paste0("Cluster-level data with level = \"individual\" need the number of individuals per ",
                   "cluster in a column `n_indv`."))
    }
    N_tot <- sum(data$n_indv)
    data[, alpha := n_indv * J / N_tot]
  }
  data[]
}
