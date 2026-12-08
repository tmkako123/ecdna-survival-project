# Training-only inverse-probability-of-censoring-weighted survival metrics.
# Higher risk predicts an earlier event. All comparisons exclude equal observed
# times; equal risk scores (absolute difference <= 1e-8) receive half credit.
# G(t-) is used for event weights and G(t) for subjects observed beyond t.
# The censoring KM treats event and censor times as simultaneous risk-set exits;
# censoring decrements are applied after scoring events at that same time.
# Marginal KM IPCW assumes non-informative censoring independent of covariates.
# It does not correct covariate-dependent censoring. Histology-specific reporting
# does not itself remove that assumption when the pooled training KM is used.
# References:
# Uno et al. (2011), Statistics in Medicine, doi:10.1002/sim.4154.
# Graf et al. (1999), Statistics in Medicine, doi:10.1002/(SICI)1097-0258(19990915/30)18:17/18<2529::AID-SIM274>3.0.CO;2-5.
# https://scikit-survival.readthedocs.io/en/stable/api/generated/sksurv.metrics.concordance_index_ipcw.html
# https://scikit-survival.readthedocs.io/en/stable/api/generated/sksurv.metrics.brier_score.html
# We implement the explicit left-limit and strict-time conventions above rather
# than promise exact equivalence to packages that handle tied times differently.

validate_survival_outcomes <- function(x, label = "data", allow_empty = FALSE) {
  if (!is.data.frame(x) || !all(c("time", "event") %in% names(x))) {
    stop(label, " must be a data.frame with time and event columns.")
  }
  if (!allow_empty && nrow(x) == 0L) stop(label, " contains no observations.")
  if (!is.numeric(x$time) || any(!is.finite(x$time)) || any(x$time <= 0)) {
    stop(label, "$time must contain finite, strictly positive values.")
  }
  if (!(is.numeric(x$event) || is.logical(x$event)) ||
      anyNA(x$event) || any(!x$event %in% c(0, 1))) {
    stop(label, "$event must contain only 0 (censored) and 1 (event).")
  }
  invisible(TRUE)
}

censoring_km <- function(train) {
  validate_survival_outcomes(train, "train")
  knots <- sort(unique(train$time))
  exits <- tabulate(match(train$time, knots), nbins = length(knots))
  censor_exits <- tabulate(match(train$time[train$event == 0L], knots),
                           nbins = length(knots))
  at_risk <- nrow(train) - c(0L, head(cumsum(exits), -1L))
  g <- cumprod(1 - censor_exits / at_risk)
  structure(list(time = knots, surv = g, n_risk = at_risk,
                 n_censored = censor_exits, n_train = nrow(train),
                 max_time = max(train$time)), class = "training_censoring_km")
}

eval_censoring <- function(km, t, left = FALSE) {
  if (!inherits(km, "training_censoring_km")) {
    stop("km must be returned by censoring_km().")
  }
  if (!is.numeric(t) || any(!is.finite(t)) || any(t < 0)) {
    stop("Censoring evaluation times must be finite and nonnegative.")
  }
  if (!is.logical(left) || length(left) != 1L || is.na(left)) {
    stop("left must be TRUE or FALSE.")
  }
  # Step evaluation beyond max_time is deliberately not forbidden here: the
  # metric callers enforce their supported horizon before requesting weights.
  # This low-level function returns the mathematical constant step extension.
  idx <- findInterval(t, km$time)
  if (left && length(t)) {
    at_knot <- idx > 0L & t == km$time[pmax(idx, 1L)]
    idx[at_knot] <- idx[at_knot] - 1L
  }
  c(1, km$surv)[idx + 1L]
}

make_eval_grid <- function(train, cfg) {
  validate_survival_outcomes(train, "train")
  e <- cfg$evaluation
  required <- c("event_quantile", "min_censor_survival", "grid_points")
  if (!is.list(e) || !all(required %in% names(e))) {
    stop("cfg$evaluation must define ", paste(required, collapse = ", "), ".")
  }
  if (length(e$event_quantile) != 1L || !is.finite(e$event_quantile) ||
      e$event_quantile <= 0 || e$event_quantile > 1) {
    stop("event_quantile must be in (0, 1].")
  }
  if (length(e$min_censor_survival) != 1L ||
      !is.finite(e$min_censor_survival) ||
      e$min_censor_survival <= 0 || e$min_censor_survival > 1) {
    stop("min_censor_survival must be in (0, 1].")
  }
  if (length(e$grid_points) != 1L || !is.finite(e$grid_points) ||
      e$grid_points < 2 || e$grid_points != as.integer(e$grid_points)) {
    stop("grid_points must be an integer >= 2.")
  }
  event_times <- train$time[train$event == 1L]
  if (!length(event_times)) stop("No training events: evaluation horizon undefined.")
  km <- censoring_km(train)
  candidate_tau <- unname(stats::quantile(event_times, e$event_quantile,
                                        type = 8, names = FALSE))
  tau <- min(candidate_tau, km$max_time)
  bad <- which(km$surv < e$min_censor_survival)
  if (length(bad) && km$time[bad[1L]] <= tau) {
    unsupported_from <- km$time[bad[1L]]
    # End immediately before the first unsupported censoring decrement, never
    # by clipping G upward. The offset is deterministic and training-only.
    tau <- unsupported_from - max(1e-8, abs(unsupported_from) * 1e-8)
  }
  if (!is.finite(tau) || tau <= 0) stop("No positive supported evaluation interval.")
  times <- seq(0, tau, length.out = as.integer(e$grid_points))
  g <- eval_censoring(km, times)
  if (any(g < e$min_censor_survival)) stop("Internal error: unsupported grid.")
  list(times = times, tau = tau, g_min = min(g),
       candidate_tau = candidate_tau, g_tau = tail(g, 1L),
       n_train = nrow(train), n_train_events = sum(train$event == 1L),
       support_capped = tau < candidate_tau,
       horizon_rule = "training_event_quantile_with_training_KM_support")
}

validate_prediction_grid <- function(pred, n, times, label = "survival") {
  if (!is.numeric(times) || length(times) < 2L ||
      any(!is.finite(times)) || times[1L] != 0 || any(diff(times) <= 0)) {
    stop("times must increase strictly, start at 0, and contain at least two points.")
  }
  if (!is.matrix(pred) || !is.numeric(pred) ||
      nrow(pred) != n || ncol(pred) != length(times)) {
    stop(label, " must be a numeric matrix: observations x length(times).")
  }
  if (any(!is.finite(pred)) || any(pred < -1e-10 | pred > 1 + 1e-10)) {
    stop(label, " must contain finite probabilities in [0, 1].")
  }
  if (n && any(pred[, -1L, drop = FALSE] -
               pred[, -ncol(pred), drop = FALSE] > 1e-8)) {
    stop(label, " must be nonincreasing over time for each observation.")
  }
  invisible(TRUE)
}

trapezoid_integral <- function(y, times) {
  if (length(y) != length(times) || length(times) < 2L) {
    stop("Integration requires equally sized vectors with at least two points.")
  }
  sum(diff(times) * (head(y, -1L) + tail(y, -1L)) / 2)
}

brier_curve_ipcw <- function(km, test, survival, times) {
  # Inputs and support are checked by evaluate_predictions(). Exposing this
  # helper also makes the event/survivor weights directly unit-testable.
  g_times <- eval_censoring(km, times)
  g_events <- rep(NA_real_, nrow(test))
  relevant <- test$event == 1L & test$time <= max(times)
  g_events[relevant] <- eval_censoring(km, test$time[relevant], left = TRUE)
  vapply(seq_along(times), function(j) {
    is_event <- test$event == 1L & test$time <= times[j]
    observed_after <- test$time > times[j]
    event_error <- sum(survival[is_event, j]^2 / g_events[is_event])
    survivor_error <- sum((1 - survival[observed_after, j])^2 / g_times[j])
    # Censored by t contribute zero; divide by ALL test observations, not just
    # the observed subset and not the sum of inverse weights.
    (event_error + survivor_error) / nrow(test)
  }, numeric(1L))
}

evaluate_predictions <- function(train, test, risk, survival, times, tau,
                                 min_g = 0.1) {
  validate_survival_outcomes(train, "train")
  validate_survival_outcomes(test, "test", allow_empty = TRUE)
  validate_prediction_grid(survival, nrow(test), times)
  if (!is.numeric(risk) || length(risk) != nrow(test) || any(!is.finite(risk))) {
    stop("risk must be one finite numeric value per test observation.")
  }
  if (length(tau) != 1L || !is.finite(tau) || tau <= 0 ||
      abs(tau - max(times)) > 1e-10 * max(1, abs(tau))) {
    stop("tau must be positive and equal the final evaluation time.")
  }
  if (length(min_g) != 1L || !is.finite(min_g) || min_g <= 0 || min_g > 1) {
    stop("min_g must be in (0, 1].")
  }
  km <- censoring_km(train)
  if (tau > km$max_time) {
    stop("Evaluation horizon exceeds training follow-up support.")
  }
  g_at_tau <- eval_censoring(km, tau)
  if (g_at_tau < min_g) {
    stop("Training censoring survival below min_g at tau; shorten the horizon.")
  }
  result <- list(uno_c = NA_real_, ibs = NA_real_, comparable_pairs = 0L,
                 weighted_pairs = 0, n_test = nrow(test),
                 n_events = sum(test$event == 1L), tau = tau,
                 censor_survival_tau = g_at_tau, status = "empty_test_set")
  if (!nrow(test)) return(result)
  early_events <- which(test$event == 1L & test$time <= tau)
  numerator <- 0
  denominator <- 0
  pairs <- 0L
  for (i in early_events) {
    later <- which(test$time > test$time[i])
    if (!length(later)) next
    gi <- eval_censoring(km, test$time[i], left = TRUE)
    if (!is.finite(gi) || gi <= 0) stop("Nonpositive event censoring weight.")
    w <- 1 / gi^2
    delta <- risk[i] - risk[later]
    credit <- as.numeric(delta > 1e-8) + 0.5 * as.numeric(abs(delta) <= 1e-8)
    numerator <- numerator + w * sum(credit)
    denominator <- denominator + w * length(later)
    pairs <- pairs + length(later)
  }
  result$uno_c <- if (denominator > 0) numerator / denominator else NA_real_
  result$comparable_pairs <- pairs
  result$weighted_pairs <- denominator
  brier <- brier_curve_ipcw(km, test, survival, times)
  result$ibs <- trapezoid_integral(brier, times) / tau
  result$status <- if (denominator > 0) "ok" else "no_comparable_pairs"
  result
}

oracle_survival_error <- function(pred_survival, true_survival, times) {
  if (!is.matrix(pred_survival)) stop("pred_survival must be a matrix.")
  validate_prediction_grid(pred_survival, nrow(pred_survival), times,
                           "pred_survival")
  validate_prediction_grid(true_survival, nrow(pred_survival), times,
                           "true_survival")
  if (!nrow(pred_survival)) return(NA_real_)
  mse <- colMeans((pred_survival - true_survival)^2)
  trapezoid_integral(mse, times) / max(times)
}
