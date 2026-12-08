#!/usr/bin/env Rscript
# Additional, read-only production-result QA. Never fits or selects a new model.
# Run AFTER all four runs and the frozen summary script have completed:
# Rscript src/validate_result_integrity.R --root . --report results/validation/result_integrity_report.csv

integrity_table <- function(actual, expected, keys, label, tolerance = 1e-9) {
  qa_require(setequal(names(actual), names(expected)), paste(label, "columns differ"))
  qa_require(nrow(actual) == nrow(expected), paste(label, "row counts differ"))
  qa_require(!anyDuplicated(actual[, keys, drop = FALSE]) &&
    !anyDuplicated(expected[, keys, drop = FALSE]), paste(label, "duplicate keys"))
  actual <- actual[do.call(order, actual[keys]), names(expected), drop = FALSE]
  expected <- expected[do.call(order, expected[keys]), , drop = FALSE]
  for (column in names(expected))
    qa_equal(actual[[column]], expected[[column]], paste(label, column), tolerance)
  invisible(TRUE)
}

# Independent metric calculation: survival::survfit for censoring KM, a full
# pair matrix for concordance, and direct matrix integration for Brier score.
# This intentionally does not call the production metric helpers.
integrity_metrics <- function(train, test, risk, survival, times) {
  km <- survival::survfit(survival::Surv(time, 1 - event) ~ 1, data = train)
  G <- function(t, left = FALSE) vapply(t, function(z) {
    index <- which(if (left) km$time < z else km$time <= z)
    if (length(index)) km$surv[max(index)] else 1
  }, numeric(1))
  tau <- max(times)
  early <- test$event == 1L & test$time <= tau
  valid <- outer(test$time, test$time, "<") & early
  weights <- ifelse(early, 1 / G(test$time, TRUE)^2, 0)
  risk_difference <- outer(risk, risk, "-")
  credit <- (risk_difference > 1e-8) + 0.5 * (abs(risk_difference) <= 1e-8)
  denominator <- sum(valid * weights)
  c_index <- if (denominator > 0) sum(valid * weights * credit) / denominator else NA_real_
  brier <- vapply(seq_along(times), function(j) {
    event <- test$event == 1L & test$time <= times[j]
    alive <- test$time > times[j]
    sum(c(survival[event, j]^2 / G(test$time[event], TRUE),
      (1 - survival[alive, j])^2 / G(times[j]))) / nrow(test)
  }, numeric(1))
  list(uno_c = c_index,
    ibs = sum(diff(times) * (brier[-1L] + brier[-length(brier)]) / 2) / tau,
    comparable_pairs = sum(valid), weighted_pairs = denominator,
    n_test = nrow(test), n_events = sum(test$event), tau = tau,
    censor_survival_tau = G(tau))
}

integrity_metric_row <- function(observed, independent, label) {
  qa_require(nrow(observed) == 1L, paste(label, "requires one row"))
  for (column in names(independent))
    qa_equal(observed[[column]], independent[[column]], paste(label, column))
}

validate_result_integrity <- function(root) {
  root <- normalizePath(root, mustWork = TRUE)
  source(file.path(root, "src/validate_expansion.R"), local = TRUE)
  # Make the common QA assertion helpers visible to file-level helpers.
  environment(integrity_table) <- environment()
  environment(integrity_metric_row) <- environment()
  api <- new.env(parent = globalenv())
  for (file in c("src/vendor/core.R", "src/vendor/metrics.R",
                 "config/analysis_config.R", "config/extension_config.R"))
    sys.source(file.path(root, file), envir = api)
  cfg <- api$extension_config()
  options(rf.cores = as.integer(cfg$forest$threads))
  d <- qa_read_cohort(file.path(root, "data/processed/analysis_cohort.csv"), cfg)
  ds <- qa_read_cohort(file.path(root, "data/processed/endpoint_sensitivity_cohort.csv"), cfg)
  qa_require(nrow(d) == 656L && sum(d$event) == 414L && sum(d$raw_cn > 0) == 148L,
    "Primary cohort counts differ from protocol")
  qa_require(sum(d$endpoint_discordant) == 10L, "Expected ten discordant endpoints")
  integrity_table(ds, d[!d$endpoint_discordant, ], "id", "Sensitivity subset")
  qa_equal(d$log_enhancer_density, log2(1 + d$direct_enhancer_density_model_per_mb),
    "Enhancer density transform")
  manifest <- qa_read_csv(file.path(root, "data/manifest.csv"))
  runs <- data.frame(mode = c(rep("primary", 3), "sensitivity"), repeat_id = c(1:3, 1L))
  expected_paths <- file.path(root, "results", runs$mode, sprintf("repeat%02d", runs$repeat_id))
  found <- list.files(file.path(root, "results"), "^COMPLETED[.]csv$", recursive = TRUE, full.names = TRUE)
  found <- found[!grepl("/smoke/", found)]
  qa_require(setequal(dirname(found), expected_paths), "Exactly four production completion records required")
  outer_all <- inner_all <- adaptive_all <- within_all <- list()
  records <- list()
  for (j in seq_len(nrow(runs))) {
    mode <- runs$mode[j]; r <- runs$repeat_id[j]; out <- expected_paths[j]
    data <- if (mode == "primary") d else ds
    run_cfg <- cfg; run_cfg$seed <- cfg$repeat_seeds[r]
    sig <- readRDS(file.path(out, "signature.rds"))
    qa_require(identical(sig$config, run_cfg) && identical(sig$mode, mode) &&
      identical(sig$repeat_id, as.integer(r)) && identical(sig$ids, data$id) &&
      identical(sig$manifest, manifest), paste(out, "signature differs"))
    qa_require(identical(readRDS(file.path(out, "config.rds")), run_cfg), "Saved configuration differs")
    qa_equal(sig$environment, api$check_environment(), "Runtime environment changed")
    integrity_table(qa_read_csv(file.path(out, "files_md5.csv")), manifest, "path", "Run manifest")
    source_rows <- grepl("^(src|config)/", manifest$path)
    qa_equal(unname(tools::md5sum(file.path(out, "source_snapshot", manifest$path[source_rows]))),
      manifest$md5[source_rows], "Saved source snapshot hashes")
    completion <- qa_read_csv(file.path(out, "COMPLETED.csv"))
    qa_require(nrow(completion) == 1L && completion$mode == mode && completion$repeat_id == r &&
      completion$n == nrow(data) && completion$events == sum(data$event), "Invalid completion record")
    inner <- qa_read_csv(file.path(out, "real_inner_scores.csv"))
    outer <- qa_read_csv(file.path(out, "real_outer_metrics.csv"))
    adaptive <- qa_read_csv(file.path(out, "inner_selected_family_metrics.csv"))
    common <- qa_read_csv(file.path(out, "real_outer_common_horizon_metrics.csv"))
    within <- qa_read_csv(file.path(out, "real_within_histology_common_horizon_metrics.csv"))
    qa_require(nrow(inner) == 1350L && nrow(outer) == 25L && nrow(adaptive) == 5L &&
      nrow(common) == 25L && nrow(within) == 150L, "Incomplete production tables")
    qa_require(all(is.finite(inner$ibs)) && all(inner$ibs >= 0) &&
      all(inner$uno_c >= 0 & inner$uno_c <= 1), "Invalid inner evaluation metrics")
    expected_inner <- sprintf("inner_%s_o%d_i%d_%s.rds", inner$feature_set,
      inner$outer_fold, inner$inner_fold, inner$config_id)
    checkpoint_dir <- file.path(out, "checkpoints")
    qa_require(!anyDuplicated(expected_inner) && setequal(expected_inner,
      list.files(checkpoint_dir, "^inner_.*[.]rds$")), "Inner checkpoint inventory mismatch")
    qa_require(!length(list.files(checkpoint_dir, "[.]partial$")), "Unfinalized checkpoint remains")
    inner_saved <- do.call(rbind, lapply(file.path(checkpoint_dir, expected_inner), readRDS))
    integrity_table(inner_saved, inner, c("feature_set", "outer_fold", "inner_fold", "config_id"),
      "Inner checkpoint/table agreement")
    expected_outer <- sprintf("outer_%s_%d.rds", outer$feature_set, outer$outer_fold)
    qa_require(!anyDuplicated(expected_outer) && setequal(expected_outer,
      list.files(checkpoint_dir, "^outer_.*[.]rds$")), "Outer checkpoint inventory mismatch")
    folds <- api$make_folds(data, 5L, run_cfg$seed)
    for (f in 1:5) {
      tr <- data[folds != f, , drop = FALSE]; te <- data[folds == f, , drop = FALSE]
      candidates <- outer[outer$outer_fold == f, ]
      selected <- candidates[order(-candidates$inner_selected_uno_c,
        match(candidates$feature_set, names(cfg$feature_sets))), ][1L, ]
      selected$selected_feature_set <- selected$feature_set; selected$feature_set <- "InnerSelected"
      integrity_table(adaptive[adaptive$outer_fold == f, ], selected, "outer_fold", "Adaptive selection")
      overall_grid <- api$make_eval_grid(tr, run_cfg)
      horizons <- vapply(sort(unique(as.character(tr$histology))), function(h)
        api$make_eval_grid(tr[tr$histology == h, ], run_cfg)$tau, numeric(1))
      common_tau <- min(c(overall_grid$tau, horizons))
      common_times <- seq(0, common_tau, length.out = cfg$evaluation$grid_points)
      for (model in names(cfg$feature_sets)) {
        bundle <- readRDS(file.path(checkpoint_dir, sprintf("outer_%s_%d.rds", model, f)))
        row <- candidates[candidates$feature_set == model, ]
        integrity_table(bundle$metrics, row, c("feature_set", "outer_fold"), "Outer bundle/table agreement")
        for (p in c("mtry", "nodesize", "nsplit"))
          qa_equal(bundle$fit$model[[p]], row[[p]], paste("Actual forest parameter", p))
        qa_require(bundle$fit$model$splitrule == "logrank" &&
          bundle$fit$model$forest$bootstrap == "by.root" &&
          bundle$fit$model$forest$samptype == "swor", "Forest sampling/split rule mismatch")
        qa_equal(bundle$fit$model$forest$sampsize(nrow(tr)), floor(nrow(tr) * 0.632), "Forest sample size")
        qa_equal(bundle$fit$seed, run_cfg$seed + f * 1000L + 999L, "Outer forest seed")
        integrity_metric_row(row, integrity_metrics(tr, te, bundle$predictions$risk,
          bundle$predictions$survival, bundle$predictions$times), "Independent primary metrics")
        apparent <- api$predict_rsf(bundle$fit, tr, overall_grid$times)
        apparent_metrics <- integrity_metrics(tr, tr, apparent$risk, apparent$survival, overall_grid$times)
        qa_equal(row$apparent_uno_c, apparent_metrics$uno_c, "Apparent C")
        qa_equal(row$optimism_gap, apparent_metrics$uno_c - row$uno_c, "Optimism gap")
        cp <- bundle$common_predictions
        qa_equal(cp$times, common_times, "Common prediction grid")
        qa_equal(cp$tau, common_tau, "Common training-only horizon")
        qa_equal(cp$training_histology_horizons, horizons, "Training histology horizons")
        qa_equal(cp$id, te$id, "Common prediction patient order")
        fresh <- api$predict_rsf(bundle$fit, te, common_times)
        qa_equal(cp$risk, fresh$risk, "Common risk reproduction")
        qa_equal(cp$survival, fresh$survival, "Common survival reproduction")
        common_row <- common[common$outer_fold == f & common$feature_set == model, ]
        integrity_table(bundle$common_overall, common_row, c("feature_set", "outer_fold"), "Common overall bundle")
        integrity_metric_row(common_row, integrity_metrics(tr, te, cp$risk, cp$survival, common_times),
          "Independent common overall metrics")
        within_rows <- within[within$outer_fold == f & within$feature_set == model, ]
        integrity_table(bundle$common_within, within_rows, c("feature_set", "outer_fold", "histology"),
          "Common within bundle")
        for (h in levels(data$histology)) {
          th <- te$histology == h
          integrity_metric_row(within_rows[within_rows$histology == h, ],
            integrity_metrics(tr[tr$histology == h, ], te[th, ], cp$risk[th],
              cp$survival[th, , drop = FALSE], common_times), "Independent within-histology metrics")
        }
      }
    }
    outer_all[[j]] <- cbind(mode = mode, repeat_id = r, outer)
    inner_all[[j]] <- cbind(mode = mode, repeat_id = r, inner)
    adaptive_all[[j]] <- cbind(mode = mode, repeat_id = r, adaptive)
    within_all[[j]] <- cbind(mode = mode, repeat_id = r, within)
    records[[j]] <- data.frame(mode, repeat_id = r, status = "pass", patients = nrow(data),
      inner_checkpoints = length(expected_inner), outer_forests = length(expected_outer),
      independent_primary_metric_checks = nrow(outer), independent_common_metric_checks = nrow(common) + nrow(within))
    message("PASS: supplemental integrity checks ", mode, " repeat ", r)
  }
  all_outer <- do.call(rbind, outer_all); all_inner <- do.call(rbind, inner_all)
  all_adaptive <- do.call(rbind, adaptive_all); all_within <- do.call(rbind, within_all)
  summary_dir <- file.path(root, "results/summary")
  read_summary <- function(name) qa_read_csv(file.path(summary_dir, name))
  keys <- c("mode", "repeat_id", "feature_set", "outer_fold")
  integrity_table(read_summary("all_outer_metrics.csv"), all_outer, keys, "Summary outer copy")
  integrity_table(read_summary("all_inner_scores.csv"), all_inner, c(keys, "inner_fold", "config_id"), "Summary inner copy")
  integrity_table(read_summary("inner_selected_family_outer_metrics.csv"), all_adaptive, keys, "Summary adaptive copy")
  integrity_table(read_summary("all_within_histology_common_metrics.csv"), all_within, c(keys, "histology"), "Summary within copy")
  cols <- c(keys, "uno_c", "ibs", "optimism_gap")
  combined <- rbind(all_outer[cols], all_adaptive[cols])
  group_keys <- c("mode", "repeat_id", "feature_set")
  groups <- split(combined, interaction(combined[group_keys], drop = TRUE))
  expected_repeats <- do.call(rbind, lapply(groups, function(x) {
    qa_require(nrow(x) == 5L && setequal(x$outer_fold, 1:5), "Repeat average lacks five folds")
    cbind(x[1L, group_keys, drop = FALSE], as.data.frame(lapply(x[c("uno_c", "ibs", "optimism_gap")], function(v) sum(v) / 5)))
  }))
  integrity_table(read_summary("model_performance_by_repeat.csv"), expected_repeats, group_keys, "Repeat means")
  groups <- split(expected_repeats, interaction(expected_repeats[c("mode", "feature_set")], drop = TRUE))
  expected_model_summary <- do.call(rbind, lapply(groups, function(x)
    data.frame(mode = x$mode[1], feature_set = x$feature_set[1], repeats = nrow(x),
      mean_uno_c = sum(x$uno_c) / nrow(x), min_repeat_uno_c = min(x$uno_c), max_repeat_uno_c = max(x$uno_c),
      mean_ibs = sum(x$ibs) / nrow(x), min_repeat_ibs = min(x$ibs), max_repeat_ibs = max(x$ibs),
      mean_optimism_gap = sum(x$optimism_gap) / nrow(x))))
  integrity_table(read_summary("model_performance_summary.csv"), expected_model_summary,
    c("mode", "feature_set"), "Final model summary")
  differences <- list(); k <- 0L
  for (pair in cfg$comparisons) for (j in seq_len(nrow(runs))) for (f in 1:5) {
    x <- all_outer[all_outer$mode == runs$mode[j] & all_outer$repeat_id == runs$repeat_id[j] & all_outer$outer_fold == f, ]
    added <- x[x$feature_set == pair[1], ]; reference <- x[x$feature_set == pair[2], ]
    qa_equal(added$tau, reference$tau, "Paired horizon")
    k <- k + 1L
    differences[[k]] <- data.frame(mode = runs$mode[j], repeat_id = runs$repeat_id[j], outer_fold = f,
      comparison = paste(pair, collapse = "-"), reference = pair[2], added = pair[1],
      reference_c = reference$uno_c, added_c = added$uno_c,
      delta_c = added$uno_c - reference$uno_c, delta_ibs = added$ibs - reference$ibs)
  }
  expected_diffs <- do.call(rbind, differences)
  integrity_table(read_summary("paired_differences_by_fold.csv"), expected_diffs,
    c("mode", "repeat_id", "outer_fold", "comparison"), "Paired fold differences")
  diff_keys <- c("mode", "repeat_id", "comparison", "reference", "added")
  groups <- split(expected_diffs, interaction(expected_diffs[diff_keys], drop = TRUE))
  expected_diff_repeats <- do.call(rbind, lapply(groups, function(x)
    cbind(x[1L, diff_keys, drop = FALSE], as.data.frame(lapply(x[c("reference_c", "added_c", "delta_c", "delta_ibs")], function(v) sum(v) / 5)))))
  integrity_table(read_summary("paired_differences_by_repeat.csv"), expected_diff_repeats,
    diff_keys, "Paired repeat differences")
  groups <- split(expected_diff_repeats, interaction(expected_diff_repeats[c("mode", "comparison")], drop = TRUE))
  expected_diff_summary <- do.call(rbind, lapply(groups, function(x)
    data.frame(mode = x$mode[1], comparison = x$comparison[1], repeats = nrow(x),
      mean_delta_c = sum(x$delta_c) / nrow(x), min_repeat_delta_c = min(x$delta_c),
      max_repeat_delta_c = max(x$delta_c), repeats_c_improved = sum(x$delta_c > 0),
      mean_delta_ibs = sum(x$delta_ibs) / nrow(x), repeats_ibs_improved = sum(x$delta_ibs < 0))))
  integrity_table(read_summary("paired_difference_summary.csv"), expected_diff_summary,
    c("mode", "comparison"), "Final paired summary")
  report <- do.call(rbind, records)
  qa_require(sum(report$inner_checkpoints) == 5400L && sum(report$outer_forests) == 100L,
    "Expected 5,500 production fits")
  report$summary_tables_checked <- TRUE
  report$completed_at <- as.character(Sys.time())
  message("PASS: 5,500 fit records; 100 independently recalculated outer evaluations; 700 common-horizon evaluations; summary table consistency.")
  report
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  get_arg <- function(key, default = NULL) {
    i <- match(key, args)
    if (is.na(i)) default else args[i + 1L]
  }
  root <- get_arg("--root", getwd())
  checked <- validate_result_integrity(root)
  report <- get_arg("--report", file.path(root, "results/validation/result_integrity_report.csv"))
  dir.create(dirname(report), recursive = TRUE, showWarnings = FALSE)
  write.csv(checked, report, row.names = FALSE)
  message("Saved supplemental validation record: ", report)
}
