# Summary tests use synthetic temporary fixtures only; no production run is read.
run_summarize_tests <- function() {
  fixture <- tempfile("rsf_summary_tests_")
  dir.create(fixture, recursive = TRUE)
  on.exit(unlink(fixture, recursive = TRUE), add = TRUE)
  close_to <- function(x, y, tolerance = 1e-10) {
    isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance = tolerance))
  }
  expect_error <- function(expr, pattern) {
    result <- tryCatch({ force(expr); NULL }, error = function(e) e)
    if (!inherits(result, "error") || !grepl(pattern, conditionMessage(result))) {
      stop("Expected summary-validation error was not raised: ", pattern)
    }
  }

  # Explicit frontier cases: dominated points, tied coordinates, invalid values.
  stopifnot(identical(.summary_pareto(c(1, 2, 3, 4), c(4, 2, 3, 1)),
                      c(TRUE, TRUE, FALSE, TRUE)),
            identical(.summary_pareto(c(1, 1, 2, NA), c(1, 1, 2, 0)),
                      c(TRUE, TRUE, FALSE, FALSE)),
            identical(.summary_pareto(c(1, 2, 1), c(2, 2, 3)),
                      c(TRUE, FALSE, FALSE)),
            identical(.summary_pareto(numeric(), numeric()), logical()))

  sim <- expand.grid(mechanism = c("null", "smooth", "context"),
                     replicate = 1:3, feature_set = "clinical_ecdna",
                     nodesize = c(5, 20, 60), mtry = c(1, 2, 4),
                     nsplit = c(1, 10), stringsAsFactors = FALSE)
  # Replicate interactions produce nonzero contrast variances with exact answers.
  sim$oracle_ise <- 0.1 + match(sim$mechanism, c("null", "smooth", "context")) * 0.01 +
    sim$nodesize * (0.001 + sim$replicate * 0.0001) +
    sim$mtry * (0.01 + sim$replicate * 0.001) +
    sim$nsplit * (0.001 + sim$replicate * 0.0001)
  complete <- file.path(fixture, "complete")
  dir.create(complete)
  stopifnot(isTRUE(.summary_simulation_contrasts(sim, complete, "unit_test")))
  contrasts <- utils::read.csv(file.path(complete, "simulation_parameter_contrasts.csv"))
  replicates <- utils::read.csv(file.path(complete, "simulation_parameter_contrast_replicates.csv"))
  status <- utils::read.csv(file.path(complete, "simulation_parameter_contrast_status.csv"))
  stopifnot(nrow(contrasts) == 15L, nrow(replicates) == 45L,
            identical(as.character(status$status), "complete"),
            all(contrasts$n_independent_outcome_replicates == 3L),
            all(is.finite(contrasts$p_value)),
            all(contrasts$p_holm_15 >= contrasts$p_value),
            close_to(contrasts$p_holm_15, stats::p.adjust(contrasts$p_value, method = "holm", n = 15)))

  # Check within-replicate marginal contrasts, not differences of unpaired runs.
  definitions <- list(nodesize_5_minus_60 = c(-55, 0.001, 0.0001),
                      nodesize_20_minus_60 = c(-40, 0.001, 0.0001),
                      mtry_1_minus_4 = c(-3, 0.01, 0.001),
                      mtry_2_minus_4 = c(-2, 0.01, 0.001),
                      nsplit_10_minus_1 = c(9, 0.001, 0.0001))
  for (contrast in names(definitions)) {
    d <- replicates[replicates$contrast == contrast, , drop = FALSE]
    coef <- definitions[[contrast]]
    expected <- coef[1] * (coef[2] + d$replicate * coef[3])
    stopifnot(close_to(d$difference_oracle_ise, expected))
    ref <- expected[d$mechanism == "null"]
    selected <- contrasts[contrasts$contrast == contrast & contrasts$mechanism == "null", ]
    half_width <- stats::qt(0.975, df = 2) * stats::sd(ref) / sqrt(3)
    p <- 2 * stats::pt(-abs(mean(ref) / (stats::sd(ref) / sqrt(3))), df = 2)
    stopifnot(close_to(selected$mean_difference_oracle_ise, mean(ref)),
              close_to(selected$ci95_lower, mean(ref) - half_width),
              close_to(selected$ci95_upper, mean(ref) + half_width),
              close_to(selected$p_value, p))
  }

  incomplete <- file.path(fixture, "incomplete")
  dir.create(incomplete)
  stopifnot(identical(.summary_simulation_contrasts(sim[-1, ], incomplete, "smoke"), FALSE))
  skipped <- utils::read.csv(file.path(incomplete, "simulation_parameter_contrast_status.csv"))
  stopifnot(identical(as.character(skipped$status), "not_run"),
            grepl("Incomplete full factorial", skipped$reason),
            !file.exists(file.path(incomplete, "simulation_parameter_contrasts.csv")))

  too_few <- file.path(fixture, "too_few_replicates")
  dir.create(too_few)
  .summary_simulation_contrasts(sim[sim$replicate <= 2, ], too_few, "unit_test")
  few <- utils::read.csv(file.path(too_few, "simulation_parameter_contrasts.csv"))
  stopifnot(nrow(few) == 15L, all(is.na(few$p_value)),
            all(is.na(few$ci95_lower)), all(few$inference_status == "insufficient_replicates"))

  # Real comparisons join by fold identity, never by incidental CSV row order.
  outer_dir <- file.path(fixture, "outer")
  dir.create(outer_dir)
  clinical <- data.frame(feature_set = "clinical", outer_fold = 1:3,
                         uno_c = c(0.61, 0.65, 0.7), ibs = c(0.21, 0.19, 0.2),
                         tau = c(100, 200, 300))
  full <- clinical
  full$feature_set <- "clinical_ecdna"
  full$uno_c <- full$uno_c + 0.05
  full$ibs <- full$ibs - 0.02
  outer <- rbind(full[3:1, ], clinical[c(2, 3, 1), ])
  utils::write.csv(outer, file.path(outer_dir, "real_outer_metrics.csv"), row.names = FALSE)
  # With no inner/simulation input this call writes tables only, not plot PNGs.
  summarize_run(fixture, outer_dir, "unit_test")
  paired <- utils::read.csv(file.path(outer_dir, "real_outer_paired_differences.csv"))
  overview <- utils::read.csv(file.path(outer_dir, "real_outer_paired_summary.csv"))
  stopifnot(nrow(paired) == 3L, close_to(paired$delta_uno_c, rep(0.05, 3)),
            close_to(paired$delta_ibs, rep(-0.02, 3)),
            overview$n_paired_folds == 3L, close_to(overview$mean_delta_uno_c, 0.05),
            close_to(overview$mean_delta_ibs, -0.02),
            !any(grepl("p_value", names(overview))),
            length(list.files(file.path(fixture, "figures"), pattern = "[.]png$", recursive = TRUE)) == 0L)
  outer$tau[1] <- outer$tau[1] + 1
  utils::write.csv(outer, file.path(outer_dir, "real_outer_metrics.csv"), row.names = FALSE)
  expect_error(summarize_run(fixture, outer_dir, "unit_test"), "different evaluation horizons")
  outer$tau[1] <- outer$tau[1] - 1
  outer <- rbind(outer, outer[1, ])
  utils::write.csv(outer, file.path(outer_dir, "real_outer_metrics.csv"), row.names = FALSE)
  expect_error(summarize_run(fixture, outer_dir, "unit_test"), "duplicated feature-set/fold")
  invisible(TRUE)
}
