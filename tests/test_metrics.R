# Base-R unit tests; source src/metrics.R before calling run_metrics_tests().
run_metrics_tests <- function() {
  eq <- function(x, y, tol = 1e-10) {
    stopifnot(isTRUE(all.equal(unname(x), unname(y), tolerance = tol,
                               check.attributes = FALSE)))
  }
  fails <- function(expr) stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
  uncensored <- data.frame(time = 1:4, event = rep(1L, 4))
  times <- c(0, 1, 2, 3)
  p <- matrix(c(1, .8, .5, .2), nrow = 4, ncol = 4, byrow = TRUE)
  perfect <- evaluate_predictions(uncensored, uncensored, 4:1, p, times, 3)
  reversed <- evaluate_predictions(uncensored, uncensored, 1:4, p, times, 3)
  tied <- evaluate_predictions(uncensored, uncensored, rep(1, 4), p, times, 3)
  eq(perfect$uno_c, 1)
  eq(reversed$uno_c, 0)
  eq(tied$uno_c, .5)
  eq(perfect$comparable_pairs, 6)
  eq(perfect$weighted_pairs, 6)
  # No censoring: compare against ordinary Brier mean squared errors directly.
  truth <- outer(uncensored$time, times, `>`)
  expected_brier <- colMeans((truth - p)^2)
  eq(perfect$ibs, trapezoid_integral(expected_brier, times) / 3)

  tied_times <- data.frame(time = c(1, 1, 2), event = c(1L, 0L, 1L))
  tied_result <- evaluate_predictions(uncensored, tied_times, c(3, 2, 1),
                                      p[1:3, ], times, 3)
  eq(tied_result$comparable_pairs, 1)
  eq(tied_result$uno_c, 1)

  # KM: at time 1, 1 censor among 4 at risk; at time 3, the last subject censors.
  censored_train <- data.frame(time = c(1, 1, 2, 3), event = c(1L, 0L, 1L, 0L))
  km <- censoring_km(censored_train)
  eq(eval_censoring(km, c(0, .5, 1, 1.5, 2, 3)), c(1, 1, .75, .75, .75, 0))
  eq(eval_censoring(km, c(0, 1, 2, 3), left = TRUE), c(1, 1, .75, .75))
  # Independent check against survival::survfit's ordinary censoring KM.
  if (requireNamespace("survival", quietly = TRUE)) {
    ref <- survival::survfit(survival::Surv(time, 1 - event) ~ 1, data = censored_train)
    eq(km$time, ref$time)
    eq(km$surv, ref$surv)
  }

  # Hand-checked IPCW example at t=2: event at 1 weighted by 1/G(1-)=1;
  # event at 2 by 1/G(2-)=4/3; surviving subject by 1/G(2)=4/3;
  # censored at 1 contributes zero. All four subjects remain in denominator.
  test <- data.frame(time = c(1, 1, 2, 4), event = c(1L, 0L, 1L, 0L))
  t2 <- c(0, 2)
  p2 <- cbind(rep(1, 4), rep(.5, 4))
  b2 <- brier_curve_ipcw(km, test, p2, t2)
  eq(b2, c(0, (.25 + .25 / .75 + .25 / .75) / 4))
  score <- evaluate_predictions(censored_train, test, c(2, 4, 1, 3), p2, t2, 2)
  # Earlier event at time 1: 2 pairs, 1 concordant; event at time 2:
  # one discordant pair with weight 16/9. Weighted C = 1/(2+16/9).
  eq(score$uno_c, 1 / (2 + 16 / 9))
  eq(score$comparable_pairs, 3)
  eq(score$weighted_pairs, 2 + 16 / 9)
  eq(score$ibs, tail(b2, 1L) / 2)

  cfg <- list(evaluation = list(event_quantile = .8,
                                min_censor_survival = .1, grid_points = 50L))
  grid <- make_eval_grid(censored_train, cfg)
  stopifnot(length(grid$times) == 50L, grid$times[1] == 0,
            grid$tau <= 2, grid$g_min >= .1)
  # A low G threshold caps the requested event-time quantile before a drop.
  support_train <- data.frame(time = c(1, 1, 1, 1, 10),
                              event = c(0L, 0L, 0L, 0L, 1L))
  cfg$evaluation$min_censor_survival <- .3
  capped <- make_eval_grid(support_train, cfg)
  stopifnot(capped$tau < 1, capped$support_capped, capped$g_min == 1)

  eq(oracle_survival_error(p, p, times), 0)
  q <- p
  q[, 2:4] <- p[, 2:4] / 2
  eq(oracle_survival_error(q, p, times),
     trapezoid_integral(colMeans((q - p)^2), times) / 3)

  all_censored <- data.frame(time = c(1, 2), event = c(0L, 0L))
  no_pairs <- evaluate_predictions(uncensored, all_censored, c(2, 1),
                                   p[1:2, ], times, 3)
  stopifnot(is.na(no_pairs$uno_c), no_pairs$status == "no_comparable_pairs",
            is.finite(no_pairs$ibs))
  empty <- evaluate_predictions(uncensored, all_censored[FALSE, ], numeric(),
                                 p[FALSE, ], times, 3)
  stopifnot(empty$status == "empty_test_set", is.na(empty$ibs))

  fails(evaluate_predictions(censored_train, test, 1:4, p, times, 3))
  fails(evaluate_predictions(uncensored, test, 1:4, t(p2), t2, 2))
  fails(evaluate_predictions(uncensored, test, 1:4, p, times, 2))
  fails(evaluate_predictions(uncensored, test, c(NA, 1, 2, 3), p, times, 3))
  fails(evaluate_predictions(uncensored, test, 1:4, p, times + 1, 4))
  fails(evaluate_predictions(uncensored, test, 1:4,
                             matrix(1.1, 4, 4), times, 3))
  fails(censoring_km(data.frame(time = c(0, 1), event = c(1, 0))))
  fails(make_eval_grid(all_censored, cfg))
  message("Metric unit tests passed (KM, Uno C, IPCW Brier, oracle error, guards).")
  invisible(TRUE)
}
