#' Wald-type confidence intervals and hypothesis test
#'
#' Returns point estimate, two-sided 100*(1 - sig_level)% confidence interval,
#' and p-value given a point estimate on a
#' (possibly transformed) scale together with its standard error. For
#' `goal = "aRR"` and `goal = "OR"` the input `psi_hat` and `se` are assumed
#' to be on the log scale; the returned estimate and confidence interval are
#' back-transformed to the original scale via `exp()`.
#'
#' Reference distribution: Student's t with `df` degrees of freedom when
#' `df <= 40` and the normal otherwise (Stage 2, as in the original `Stage2()`);
#' with `t_always = TRUE`, Student's t with `df` always (the single-stage
#' functions and [ic_contrast()], with `df = n - 2`). This is the one place
#' where the reference distribution is chosen.
#'
#' @param goal One of `"RD"`, `"aRR"`, `"OR"`.
#' @param psi_hat Point estimate. For `aRR`/`OR` this must be on the log scale.
#' @param se Standard error of `psi_hat` on the (possibly transformed) scale.
#' @param df Degrees of freedom for the t-distribution. If `df > 40` and
#'   `t_always = FALSE`, the normal approximation is used.
#' @param sig_level Significance level. Default `0.05`.
#' @param one_sided Logical. If `TRUE`, a one-sided p-value is reported.
#' @param alt_smaller Logical. If `one_sided = TRUE`, `TRUE` means the
#'   alternative is that the intervention *decreases* the mean outcome.
#' @param t_always If `TRUE`, always use the t-distribution with `df` degrees
#'   of freedom (no normal approximation). Default `FALSE`.
#'
#' @return A one-row `data.table` with columns `est`, `ci_lo`, `ci_hi`, `se`,
#'   `pval`, `df` (the degrees of freedom of the t-distribution used, `Inf`
#'   for the normal).
#'
#' @keywords internal
get_inference <- function(goal = "RD", psi_hat, se,
                          df = 99, sig_level = 0.05,
                          one_sided = FALSE, alt_smaller = NULL,
                          t_always = FALSE) {
  goal <- match.arg(goal, c("RD", "aRR", "OR"))
  if (one_sided && is.null(alt_smaller)) {
    stop("`one_sided = TRUE` requires `alt_smaller` to be TRUE or FALSE.")
  }

  tstat <- psi_hat / se

  normal <- !t_always && df > 40
  if (normal) {
    cutoff <- stats::qnorm(sig_level / 2, lower.tail = FALSE)
    pval <- if (one_sided) {
      stats::pnorm(tstat, lower.tail = alt_smaller)
    } else {
      2 * stats::pnorm(abs(tstat), lower.tail = FALSE)
    }
  } else {
    cutoff <- stats::qt(sig_level / 2, df = df, lower.tail = FALSE)
    pval <- if (one_sided) {
      stats::pt(tstat, df = df, lower.tail = alt_smaller)
    } else {
      2 * stats::pt(abs(tstat), df = df, lower.tail = FALSE)
    }
  }

  ci_lo <- psi_hat - cutoff * se
  ci_hi <- psi_hat + cutoff * se

  if (goal != "RD") {
    psi_hat <- exp(psi_hat)
    ci_lo <- exp(ci_lo)
    ci_hi <- exp(ci_hi)
  }

  data.table::data.table(
    est = psi_hat, ci_lo = ci_lo, ci_hi = ci_hi, se = se,
    pval = pval, df = if (normal) Inf else as.numeric(df)
  )
}
