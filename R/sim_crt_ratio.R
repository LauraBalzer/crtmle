# Adapted from github.com/jznakato/multi-level-mediation-missingness (Joy Zora Nakato). Included under
# GPL-3 with the author's permission (email to Joshua Schwab, 2026-11-04).
#
# Original header: "Code by Joy Nakato & Laura B. Balzer". Ported from generate_data.R at commit
# 0a65624f84d74ed199ee8ccb7b8ff451cb3f9e91: get_full_data(), generate_cluster(), get_delta(), get_Y2()
# and get_truth(). Changes in the port, none of which changes a simulated value for a given seed:
# * the screening indicator `Delta` (and `Delta_1`, `Delta_0`) is named `M` (`M_1`, `M_0`), as in
#   the package's mediated-outcome methods;
# * `dplyr::case_when()` is replaced by base R; the clusters are bound once instead of one by one;
# * the truth takes the cluster-level counterfactual means by splitting instead of a loop over
#   clusters (same values);
# * the `verbose` summaries and histograms are left out;
# * the result is a data.table; by default without the counterfactual columns.
# As in the original, the outcome model is called with `E1 = E2`, so both of its cluster-covariate
# terms use E2 (kept, so that the simulated data match the original code).
# Exported as sim_crt_ratio() (developed as sim_crt_mediated()); the truth, sim_crt_ratio_truth(), is internal.


#' Simulate a cluster randomized trial with screening-dependent eligibility (Nakato et al. 2026)
#'
#' Generates one cluster randomized trial from the simulation of Nakato et
#' al. (2026), the design behind the package's methods for outcomes measured
#' only among those reached (the "mediated, missing outcomes" vignette). In
#' each cluster, individuals have baseline covariates `W1`, `W2`, `W3` and a
#' risk status `Y1_star`; the intervention `A` (randomized at the cluster
#' level, half the clusters per arm, unmatched) raises the probability of
#' being screened (`M`). Risk status is observed only among the screened
#' (`Y1 = M * Y1_star`), and the outcome `Y2` (e.g. uptake of prevention) can
#' be 1 only among the screened at risk.
#'
#' The data-generating process, for cluster \eqn{j} of size
#' \eqn{N_j \sim \mathrm{round}(N(\mu_N, \sigma_N^2))}:
#' * \eqn{U_{E1}, U_{E2} \sim U(-1, 1)}; cluster covariates
#'   \eqn{E_1 \sim N(U_{E1}, 0.5^2)}, \eqn{E_2 \sim N(U_{E2}, 0.5^2)};
#' * \eqn{W_1, W_2 \sim N(0, 0.5^2)}, \eqn{W_3 \sim \mathrm{Bernoulli}(0.5)};
#' * \eqn{P(Y_1^* = 1) = \mathrm{expit}(0.5 + W_1 + W_2 - W_3 + 0.25 E_1 + 0.25 E_2)};
#' * with an effect, \eqn{P(M = 1) = \mathrm{expit}(-0.5 + 0.6 A + 0.5 W_1 + 0.4 W_2 - 0.4 A W_3
#'   + 0.4 (1 - A) W_3 + 0.1 U_{E1} + 0.1 U_{E2})}; under the null,
#'   \eqn{\mathrm{expit}(-0.5 + 0.5 W_1 + 0.4 W_2 + 0.1 U_{E1} + 0.1 U_{E2})}
#'   (the arm's term and both arm-by-\eqn{W_3} terms dropped);
#' * among the screened at risk (\eqn{M = 1}, \eqn{Y_1^* = 1}), with an effect,
#'   \eqn{P(Y_2 = 1) = \mathrm{expit}(0.2 + 0.1 A + W_1 + 0.5 W_2 + 2 W_3 + 0.4 E_2)};
#'   under the null, \eqn{\mathrm{expit}(0.2 + W_1 + 0.5 W_2 - 2 W_3 + 0.4 E_2)}
#'   (the arm's term dropped and the sign of \eqn{W_3} flipped);
#'   \eqn{Y_2 = 0} otherwise. (The original code passes \eqn{E_2} for both
#'   cluster covariates of this model; kept as in the original.)
#'
#' Here \eqn{N(m, s^2)} is the normal distribution with mean \eqn{m} and
#' standard deviation \eqn{s} (as `rnorm(mean = m, sd = s)`).
#'
#' The null design is that of the original code. Nakato et al. (2026, Section
#' 4.1) simulate the null "by setting the coefficients for" the arm "to be
#' zero". The null screening model is consistent with that, reading
#' \eqn{-0.4 A W_3 + 0.4 (1 - A) W_3} as the arm's interaction terms. The
#' sign flip of \eqn{W_3} in the outcome (\eqn{-2 W_3} instead of
#' \eqn{+2 W_3}) is the one difference from the paper's text; it is kept, so
#' that the simulated data match the code used for the paper.
#'
#' The counterfactuals under \eqn{A = 1} and \eqn{A = 0} share the same
#' uniform draws, so they are coupled within individuals.
#'
#' @param J Number of clusters (even; half are randomized to each arm).
#'   Default 50.
#' @param n_mean,n_sd Mean and standard deviation of the cluster sizes
#'   (rounded normal). Defaults 200 and 10.
#' @param effect If `TRUE` (default), the intervention affects screening and
#'   the outcome; `FALSE` simulates under the null (`"null"` in the original
#'   code).
#' @param counterfactuals If `TRUE`, also return the counterfactual columns.
#'   Default `FALSE`.
#'
#' @return A `data.table` with one row per individual:
#' * `id` (cluster), `n` (cluster size), `E1`, `E2` (cluster covariates),
#'   `W1`, `W2`, `W3` (individual covariates), `A` (cluster-level treatment,
#'   0/1);
#' * `M` (1 = screened), `Y1` (observed risk status, `M * Y1_star`: 0 when
#'   not screened), `Y2` (outcome);
#' * with `counterfactuals = TRUE`, also `M_1`, `M_0` (screening under each
#'   arm), `Y1_star` (risk status) and `Y2_1`, `Y2_0` (the outcome under each
#'   arm).
#'
#' `Y1` follows the convention of the original code (0 when not screened).
#' For [stage1_ratio()], set it to `NA` when `M = 0`, as in the "mediated,
#' missing outcomes" vignette.
#'
#' @section Simulated datasets of Nakato et al. (2026):
#' The simulated datasets of the paper's simulation study at its settings (50
#' clusters, mean cluster size 200; 1000 trials with an effect and 1000 under
#' the null), with the true values, a manifest and the code that produced and
#' checks them, are archived on Zenodo, \doi{10.5281/zenodo.24989584}. They are
#' the datasets used for the paper, and they can be regenerated with
#' `sim_crt_ratio()` and the seeds in the manifest: for each design, `set.seed(423)`, then for each trial in
#' turn `sim_crt_ratio(J = 50, effect = ...)` followed by one `sample(50)`
#' (the draw of the cross-validation folds in the paper's Stage 2), as in the
#' code used for the paper.
#'
#' @references Nakato J.Z., Litunya J., Beesiga B., Kabami J., Ayieko J., Kamya M.R.,
#'   Chamie G., Balzer L.B. (2026). A Causal Framework for Evaluating the Total Effect of Strategies Aiming to
#'   Expand Screening and to Improve Outcomes. *Statistics in Medicine* 45(15-17):e70648. \doi{10.1002/sim.70648}
#'
#'   Simulation code adapted from
#'   <https://github.com/jznakato/multi-level-mediation-missingness> (Joy Zora
#'   Nakato), with permission.
#' @seealso [sim_study_nakato2026()] for the simulation study of this design;
#'   [sim_crt_mean()]; [stage1_ratio()], [single_stage_ratio()].
#' @examples
#' set.seed(1)
#' d <- sim_crt_ratio(J = 6, n_mean = 50, n_sd = 5)
#' head(d)
#' d[, .(n = .N, screened = mean(M), at_risk_seen = mean(Y1), Y2 = mean(Y2)), by = .(id, A)]
#' @export
sim_crt_ratio <- function(J = 50, n_mean = 200, n_sd = 10, effect = TRUE, counterfactuals = FALSE) {
  if (!is.numeric(J) || length(J) != 1 || J < 2 || J %% 2 != 0) stopf("`J` must be an even number >= 2.")
  d <- med_full_data(effect = effect, J = J, n_mean = n_mean, n_sd = n_sd)
  if (!counterfactuals) d[, c("M_1", "M_0", "Y1_star", "Y2_1", "Y2_0") := NULL]
  d[]
}


#' Internal: true effect of the simulated screening design (Nakato et al. 2026)
#'
#' The expected cluster-level counterfactual outcomes of the
#' [sim_crt_ratio()] design (used by [sim_study_nakato2026()]), from a large counterfactual sample of
#' clusters: for each cluster, the share with \eqn{Y_2 = 1} among those at
#' risk (\eqn{Y_1^* = 1}) under each arm, averaged over clusters.
#'
#' @inheritParams sim_crt_ratio
#' @param J Number of clusters in the counterfactual sample. Default 5000 (as
#'   in the original code); smaller values are faster but noisier.
#'
#' @return A one-row `data.frame` with `EYc_1`, `EYc_0` (the expected
#'   cluster-level counterfactual outcomes under treatment and control) and
#'   `RD` (`EYc_1 - EYc_0`, the effect estimated in the paper's simulation).
#' @inherit sim_crt_ratio references
#' @seealso [sim_crt_ratio()]
#' @keywords internal
sim_crt_ratio_truth <- function(J = 5000, n_mean = 200, n_sd = 10, effect = TRUE) {
  if (!is.numeric(J) || length(J) != 1 || J < 2 || J %% 2 != 0) stopf("`J` must be an even number >= 2.")
  d <- med_full_data(effect = effect, J = J, n_mean = n_mean, n_sd = n_sd)
  # each cluster's counterfactual means among those at risk (base mean(), as in the original; a cluster
  # with nobody at risk gives NaN, as there), then their average over clusters
  at_risk <- d$Y1_star == 1
  cl <- factor(d$id[at_risk], levels = seq_len(J))
  yc_1 <- vapply(split(d$Y2_1[at_risk], cl), mean, numeric(1))
  yc_0 <- vapply(split(d$Y2_0[at_risk], cl), mean, numeric(1))
  out <- data.frame(EYc_1 = mean(yc_1), EYc_0 = mean(yc_0))
  out$RD <- out$EYc_1 - out$EYc_0
  out
}


# ---- internal: the original code's generators ------------------------------------------------------

#' Internal: full data (with counterfactuals) of the Nakato et al. (2026) simulation
#'
#' Port of `get_full_data()`: cluster sizes, then each cluster's data
#' ([med_cluster()]), then the randomization and the observed `M`, `Y1`, `Y2`.
#' @keywords internal
med_full_data <- function(effect, J, n_mean, n_sd) {
  n_j <- round(stats::rnorm(J, n_mean, n_sd))
  d <- data.table::rbindlist(lapply(seq_len(J), function(j) med_cluster(effect, n_j[j], j)))
  arm <- sample(c(rep(1, J / 2), rep(0, J / 2)))
  d[, A := arm[id]]
  d[, M := ifelse(A == 1, M_1, M_0)]
  d[, Y1 := Y1_star * M]
  d[, Y2 := ifelse(A == 1, Y2_1, Y2_0)]
  d
}

#' Internal: one cluster of the Nakato et al. (2026) simulation
#'
#' Port of `generate_cluster()`, with `get_delta()` and `get_Y2()`; the
#' random draws in the original order.
#' @keywords internal
med_cluster <- function(effect, N, j) {
  UE1 <- rep(stats::runif(1, -1, 1), N)
  UE2 <- rep(stats::runif(1, -1, 1), N)
  E1 <- rep(stats::rnorm(1, UE1, 0.5), N)
  E2 <- rep(stats::rnorm(1, UE2, 0.5), N)
  W1 <- stats::rnorm(N, 0, 0.5)
  W2 <- stats::rnorm(N, 0, 0.5)
  W3 <- stats::rbinom(N, 1, 0.5)
  # risk status (in OPAL, HIV risk)
  UY1_star <- stats::runif(N, 0, 1)
  Y1_star <- as.numeric(UY1_star < stats::plogis(0.5 + 1 * W1 + 1 * W2 - 1 * W3 + 0.25 * E1 + 0.25 * E2))
  # screening under each arm, from the same uniforms
  UM <- stats::runif(N, 0, 1)
  p_screen <- function(A) {
    if (effect) {
      stats::plogis(-.5 + .6 * A + 0.5 * W1 + 0.4 * W2 - 0.4 * A * W3 + 0.4 * (1 - A) * W3 + 0.1 * UE1 + 0.1 * UE2)
    } else {
      stats::plogis(-.5 + 0.5 * W1 + 0.4 * W2 + 0.1 * UE1 + 0.1 * UE2)
    }
  }
  M_1 <- as.numeric(UM < p_screen(1))
  M_0 <- as.numeric(UM < p_screen(0))
  # outcome under each arm (in OPAL, PrEP/PEP uptake); 1 only among the screened at risk.
  # As in the original, E2 is used for both cluster-covariate terms.
  UY2 <- stats::runif(N, 0, 1)
  y2 <- function(A, M) {
    p <- if (effect) {
      stats::plogis(0.2 + 0.1 * A + 1 * W1 + 0.5 * W2 + 2 * W3 + 0.2 * E2 + 0.2 * E2)
    } else {
      stats::plogis(0.2 + 1 * W1 + 0.5 * W2 - 2 * W3 + 0.2 * E2 + 0.2 * E2)
    }
    ifelse(Y1_star == 1 & M == 1, as.numeric(UY2 < p), 0)
  }
  Y2_0 <- y2(0, M_0)
  Y2_1 <- y2(1, M_1)
  data.table::data.table(id = as.numeric(j), n = as.numeric(N), E1 = E1, E2 = E2, W1 = W1, W2 = W2,
                         W3 = as.numeric(W3), M_1 = M_1, M_0 = M_0, Y1_star = Y1_star,
                         Y2_1 = Y2_1, Y2_0 = Y2_0)
}
