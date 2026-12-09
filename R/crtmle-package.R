#' crtmle: TMLE for Cluster Randomized Trials
#'
#' Implements the Two-Stage Targeted Minimum Loss-Based Estimator of
#' Balzer et al. (2023) \doi{10.1093/biostatistics/kxab043} for cluster
#' randomized trials.
#' Stage 1 uses an individual-level TMLE within each cluster separately to
#' adjust for differential outcome measurement. Stage 2 uses a
#' cluster-level TMLE with Adaptive Pre-specification to select adjustment
#' variables that optimize precision while preserving Type-I error control.
#'
#' The package exposes general, composable building blocks rather than
#' paper-specific drivers. Specific published methods (Balzer et al. 2023;
#' Nakato et al. 2026) are documented in the vignettes as compositions of these
#' blocks (and kept as internal reference implementations for verification).
#'
#' @section Main functions:
#' Stage 1 (cluster-specific endpoints):
#' * [stage1_mean()] — one measurement-adjusted cluster mean.
#' * [stage1_ratio()] — ratio of two cluster means.
#' * [stage1_apply()] — general engine: map any per-cluster estimator over clusters.
#'
#' Stage 2 and helpers:
#' * [stage2_tmle()] — cluster-level TMLE with Adaptive Pre-specification.
#' * [add_weights()] — analysis weights.
#' * [as_stage2_list()], [flatten_stage2()] — list-based result helpers.
#' * [single_stage_tmle()], [single_stage_mean()], [single_stage_ratio()] —
#'   single-stage TMLE (ltmle) of treatment-specific means and effects, of one
#'   mean, or of a ratio of two means by arm.
#' * [ic_contrast()] — contrasts between fits on the same clusters (e.g. an
#'   effect in two subgroups), from their influence curves.
#'
#' Simulation:
#' * [sim_crt_mean()] — a trial with a mean-type endpoint (the design of
#'   Balzer et al. 2023).
#' * [sim_crt_ratio()] — a trial with a ratio-type endpoint (the design of
#'   Nakato et al. 2026).
#' * [sim_study_balzer2023()], [sim_study_nakato2026()] — the two papers'
#'   simulation studies.
#'
#' @keywords internal
"_PACKAGE"

#' @importFrom data.table data.table as.data.table copy is.data.table setDT
#'   setnames := .SD .N .I
#' @importFrom stats glm predict plogis qlogis qt qnorm pt pnorm var model.matrix
#'   step binomial gaussian
NULL
