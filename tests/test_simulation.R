# Run after sourcing src/simulation.R. Uses only base R assertions.
run_simulation_tests <- function() {
  toy <- data.frame(
    id = paste0("sim_", seq_len(24)), time = seq_len(24), event = 1L,
    age = seq(25, 71, length.out = 24),
    sex = factor(rep(c("female", "male"), 12)),
    histology = factor(rep(c("A-Cancer", "Skin-Melanoma", "Z-Cancer"), 8)),
    log_cn = rep(c(0, 0.5, 1, 2), 6)
  )
  cfg <- list(simulation = list(calibration_n = 2000L, calibration_seed = 910L))
  set.seed(123)
  rng_before <- .Random.seed
  spec <- build_simulation_spec(toy, cfg)
  stopifnot(identical(rng_before, .Random.seed),
            all(spec$censoring_rates > 0),
            all(abs(spec$calibration$pilot_expected_censoring - 0.37) < 1e-6))

  # Scaling and calibration must be invariant to the actual observed outcomes.
  changed_outcomes <- toy
  changed_outcomes$time <- rev(toy$time) * 100
  changed_outcomes$event <- 0L
  stopifnot(identical(spec, build_simulation_spec(changed_outcomes, cfg)))

  times <- c(0, 100, 500, 1000, 2000)
  changed_cn <- toy
  changed_cn$log_cn <- toy$log_cn + 3
  s_null <- true_survival(toy, times, "null", spec)
  stopifnot(identical(s_null, true_survival(changed_cn, times, "null", spec)),
            all(s_null[, 1] == 1), all(s_null >= 0 & s_null <= 1),
            all(apply(s_null, 1, function(z) all(diff(z) <= 0))))
  s_smooth <- true_survival(toy, times, "smooth", spec)
  stopifnot(all(s_smooth <= s_null + 1e-14),
            any(s_smooth[, -1] < s_null[, -1]),
            all(s_smooth[toy$log_cn == 0, ] == s_null[toy$log_cn == 0, ]))
  s_context <- true_survival(toy, times, "context", spec)
  outside <- as.character(toy$histology) != spec$context_histology
  stopifnot(identical(s_context[outside, ], s_null[outside, ]),
            any(s_context[!outside, -1] < s_null[!outside, -1]))
  stopifnot(identical(dim(true_survival(toy[1, ], 100, "null", spec)), c(1L, 1L)))

  sim <- simulate_survival(toy, "smooth", spec, 432L)
  stopifnot(identical(rng_before, .Random.seed),
            identical(sim, simulate_survival(toy, "smooth", spec, 432L)),
            !identical(sim$data$time,
                       simulate_survival(toy, "smooth", spec, 433L)$data$time),
            all(sim$data$time > 0),
            all(sim$data$time == pmin(sim$data$true_event_time, sim$data$censoring_time)),
            identical(sim$data$event,
                      as.integer(sim$data$true_event_time <= sim$data$censoring_time)),
            identical(sim$data[c("age", "sex", "histology", "log_cn")],
                      toy[c("age", "sex", "histology", "log_cn")]))

  # Mechanisms share latent uniforms when supplied the same seed, while the
  # censoring rate is fixed from the independent pilot rather than the sample.
  null_sim <- simulate_survival(toy, "null", spec, 432L)
  stopifnot(isTRUE(all.equal(
    null_sim$data$censoring_time * spec$censoring_rates[["null"]],
    sim$data$censoring_time * spec$censoring_rates[["smooth"]], tolerance = 1e-12)))
  changed_real_outcome_sim <- simulate_survival(changed_outcomes, "smooth", spec, 432L)
  stopifnot(identical(sim$data$time, changed_real_outcome_sim$data$time),
            identical(sim$data$event, changed_real_outcome_sim$data$event))

  errors <- list(
    quote(build_simulation_spec(toy, list(simulation = list(context_histology = "Absent")))),
    quote(build_simulation_spec(toy, list(simulation = list(target_censoring = 1)))),
    quote(true_survival(toy, -1, "null", spec)),
    quote(simulate_survival(toy, "smooth", spec, -1))
  )
  for (expr in errors) {
    stopifnot(inherits(try(eval(expr), silent = TRUE), "try-error"))
  }
  message("Simulation tests passed.")
  invisible(TRUE)
}
