#' Collapse observation-level influence-curve values to one row per cluster
#'
#' For a cluster randomized trial analyzed at the individual level, the
#' variance of an estimator is based on the cluster totals of its
#' observation-level influence curve. This function forms those totals: for
#' each cluster it adds up the rows of `record_ic` that belong to it, and
#' multiplies the totals by \eqn{J / N}, where \eqn{J} is the number of
#' clusters and \eqn{N} the number of observations. The factor keeps the
#' result on the per-cluster scale, so that its variance divided by \eqn{J}
#' is the variance of the estimator.
#'
#' @param record_ic Numeric matrix (or vector) of influence-curve values with
#'   one row per observation.
#' @param id Vector of cluster ids, one per row of `record_ic`. If `NULL`,
#'   `record_ic` is returned unchanged.
#'
#' @return A numeric matrix with one row per cluster, in the order of the
#'   sorted unique ids, and one column per column of `record_ic` (a vector
#'   gives a one-column matrix). Columns keep the names of `record_ic`, or are
#'   named `V1`, `V2`, ... when it has none.
#'
#' @keywords internal
household_ic <- function(record_ic, id) {
  if (is.null(id)) {
    return(record_ic)
  }
  values <- if (is.matrix(record_ic)) record_ic else as.matrix(record_ic)
  n_obs <- nrow(values)
  if (length(id) != n_obs) {
    stop("`id` length must equal the number of rows of `record_ic`.")
  }
  # Rows of each cluster, clusters in sorted-id order
  rows_by_cluster <- split(seq_len(n_obs), factor(id))
  n_clusters <- length(rows_by_cluster)
  totals <- matrix(0, nrow = n_clusters, ncol = ncol(values))
  for (k in seq_len(n_clusters)) {
    totals[k, ] <- colSums(values[rows_by_cluster[[k]], , drop = FALSE])
  }
  colnames(totals) <- if (is.null(colnames(values))) {
    paste0("V", seq_len(ncol(values)))
  } else {
    colnames(values)
  }
  totals * n_clusters / n_obs
}
