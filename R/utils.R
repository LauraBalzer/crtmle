#' Linearly rescale a numeric outcome to `[0, 1]`
#'
#' Returns the rescaled vector together with the `scale_max` and `scale_min`
#' used so they can be passed downstream to the variance-unscaling step.
#' If `min(y) >= 0` then `scale_min = 0`; if `max(y) <= 1` then `scale_max = 1`.
#' These shortcuts mean that binary or already-bounded outcomes are passed
#' through unchanged.
#'
#' @param y Numeric vector.
#'
#' @return A list with components `y` (rescaled vector), `scale_min`, `scale_max`.
#'
#' @keywords internal
scale_outcome <- function(y) {
  scale_max <- if (max(y) > 1) max(y) else 1
  scale_min <- if (min(y) < 0) min(y) else 0
  y_scaled <- (y - scale_min) / (scale_max - scale_min)
  list(y = y_scaled, scale_min = scale_min, scale_max = scale_max)
}

#' Coerce a data argument to a data.table copy without mutating the caller's input
#'
#' @param data A data.frame, data.table, or tibble.
#' @keywords internal
as_dt_copy <- function(data) {
  if (data.table::is.data.table(data)) {
    data.table::copy(data)
  } else {
    data.table::as.data.table(data)
  }
}

#' Internal: stop with a formatted message
#' @keywords internal
stopf <- function(fmt, ...) stop(sprintf(fmt, ...), call. = FALSE)

#' Internal: emit a message gated by `verbose`
#' @keywords internal
vmsg <- function(verbose, fmt, ...) {
  if (isTRUE(verbose)) message(sprintf(fmt, ...))
}

#' Internal: stop unless a suggested package is installed
#' @keywords internal
need_suggested <- function(pkg, what) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stopf("%s needs the suggested package '%s'; install it first.", what, pkg)
  }
}

#' Internal: LASSO screen used by `q_form = "lasso"`
#'
#' Same rule as the analysis code's `do_screening(screener = "lasso")`: screens
#' the non-`Y` columns of `train_temp` with `SuperLearner::screen.glmnet()`
#' (gaussian family when `Y` is not 0/1) and returns the names of the kept
#' columns. Subsetting a data.frame to a single column drops it to a vector, so
#' exactly one kept column gives `NULL`, as in the analysis code.
#' @keywords internal
screen_lasso <- function(train_temp) {
  need_suggested("glmnet", "q_form = \"lasso\"")
  need_suggested("SuperLearner", "q_form = \"lasso\"")
  X <- subset(train_temp, select = -Y)
  family <- list(family = ifelse(sum(unique(train_temp$Y)) > 2, "gaussian", "binomial"))
  X <- X[, SuperLearner::screen.glmnet(Y = train_temp$Y, X = X, family = family) == TRUE, drop = FALSE]
  names(X)
}


#' Internal: is a ratio's denominator (near) zero?
#'
#' `TRUE` where `|den| < 1e-6 * max(1, |num|)`: the denominator is at most a
#' millionth of the numerator (or of 1), so the ratio exceeds one million in
#' magnitude and its estimate and inference are unstable (e.g. a control-arm
#' estimate of about zero). Used by [stage2_tmle()], [single_stage_tmle()],
#' [ic_contrast()] and [stage1_ratio()], which then warn ([warn_near_zero()]).
#' @param den,num Denominator and numerator (vectors of the same length).
#' @keywords internal
near_zero_den <- function(den, num) {
  !is.na(den) & !is.na(num) & abs(den) < 1e-6 * pmax(1, abs(num))
}

#' Internal: warn that a ratio's denominator is (near) zero
#' @param fun Name of the calling function.
#' @param what What is near zero (e.g. "the control-arm estimate").
#' @keywords internal
warn_near_zero <- function(fun, what) {
  warning(sprintf(paste0("%s(): %s is (near) zero (below 1e-6 times max(1, |numerator|)), so the ratio ",
                         "is extreme and its estimate and inference are unstable."), fun, what),
          call. = FALSE)
}

