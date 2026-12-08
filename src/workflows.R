# Shared splits and training-only selection. A completed fit is checkpointed.
run_nested_cv <- function(data, cfg, out, smoke = FALSE) {
  outer <- make_folds(data, cfg$cv$outer_folds, cfg$seed)
  write_csv(data.frame(id = data$id, outer_fold = outer, histology = data$histology,
    event = data$event), file.path(out, "outer_fold_assignments.csv"))
  inner_rows <- outer_rows <- within_rows <- list()
  common_overall_rows <- common_within_rows <- list()
  ni <- no <- nw <- 0L
  for (fold in seq_len(cfg$cv$outer_folds)) {
    train <- data[outer != fold, , drop = FALSE]
    test <- data[outer == fold, , drop = FALSE]
    inner <- make_folds(train, cfg$cv$inner_folds, cfg$seed + fold * 100L)
    write_csv(data.frame(id = train$id, inner_fold = inner),
      file.path(out, "splits", sprintf("outer_%02d_inner.csv", fold)))
    for (feature_set in names(cfg$feature_sets)) {
      predictors <- cfg$feature_sets[[feature_set]]
      pars <- parameter_grid(length(predictors), cfg, smoke)
      scores <- list()
      z <- 0L
      for (j in seq_len(nrow(pars))) {
        for (k in seq_len(cfg$cv$inner_folds)) {
          file <- file.path(out, "checkpoints", sprintf("inner_%s_o%d_i%d_%s.rds",
                                feature_set, fold, k, pars$config_id[j]))
          row <- checkpoint(file, {
            tr <- train[inner != k, , drop = FALSE]
            va <- train[inner == k, , drop = FALSE]
            grid <- make_eval_grid(tr, cfg)
            fit <- fit_rsf(tr, predictors, pars[j, ], cfg,
                          cfg$seed + fold * 1000L + k * 10L)
            measured <- measure_fit(fit, tr, va, grid, cfg)
            cbind(data.frame(feature_set, outer_fold = fold, inner_fold = k,
              pars[j, ], fit_seconds = fit$seconds), as.data.frame(measured$metrics))
          })
          z <- z + 1L; scores[[z]] <- row
          ni <- ni + 1L; inner_rows[[ni]] <- row
        }
      }
      score_table <- do.call(rbind, scores)
      if (any(!is.finite(score_table$uno_c)))
        stop("An inner C-index is undefined. Inspect support; do not tune on an incomplete grid.")
      mean_scores <- aggregate(uno_c ~ config_id, score_table, mean)
      selection <- merge(pars, mean_scores, by = "config_id")
      # Deterministic exact-tie rule: larger nodes, then smaller mtry/nsplit.
      selection <- selection[order(-selection$uno_c, -selection$nodesize,
                                    selection$mtry, selection$nsplit), ]
      best <- selection[1, ]
      write_csv(selection, file.path(out, "selection",
        sprintf("outer_%02d_%s.csv", fold, feature_set)))
      bundle <- checkpoint(file.path(out, "checkpoints",
        sprintf("outer_%s_%d.rds", feature_set, fold)), {
        grid <- make_eval_grid(train, cfg)
        fit <- fit_rsf(train, predictors, best, cfg, cfg$seed + fold * 1000L + 999L)
        test_eval <- measure_fit(fit, train, test, grid, cfg)
        apparent <- measure_fit(fit, train, train, grid, cfg)
        row <- cbind(data.frame(feature_set, outer_fold = fold,
          best[, c("config_id", "nodesize", "mtry", "nsplit")],
          inner_selected_uno_c = best$uno_c, fit_seconds = fit$seconds,
          apparent_uno_c = apparent$metrics$uno_c,
          optimism_gap = apparent$metrics$uno_c - test_eval$metrics$uno_c),
          as.data.frame(test_eval$metrics))
        within <- lapply(sort(unique(as.character(test$histology))), function(h) {
          trh <- train[train$histology == h, , drop = FALSE]
          teh <- test[test$histology == h, , drop = FALSE]
          if (sum(trh$event) == 0L) return(data.frame(feature_set, outer_fold = fold,
            histology = h, uno_c = NA_real_, ibs = NA_real_, comparable_pairs = 0,
            weighted_pairs = 0, n_test = nrow(teh), n_events = sum(teh$event),
            tau = NA_real_, censor_survival_tau = NA_real_, status = "no_training_events"))
          gh <- make_eval_grid(trh, cfg)
          mh <- measure_fit(fit, trh, teh, gh, cfg)$metrics
          cbind(data.frame(feature_set, outer_fold = fold, histology = h), as.data.frame(mh))
        })
        # Secondary comparison on one shared interval per outer fold. Its end
        # is the most conservative overall/histology training-only horizon.
        # The primary metrics above remain unchanged. Shared horizons remove
        # unequal truncation times from pooled-vs-within comparisons, but do
        # not equate their patient-pair populations or censoring estimators.
        training_histologies <- sort(unique(as.character(train$histology)))
        histology_horizons <- vapply(training_histologies, function(h) {
          trh <- train[train$histology == h, , drop = FALSE]
          if (sum(trh$event) == 0L) return(NA_real_)
          make_eval_grid(trh, cfg)$tau
        }, numeric(1))
        common_tau <- min(c(grid$tau, histology_horizons), na.rm = TRUE)
        common_grid <- list(tau = common_tau,
          times = seq(0, common_tau, length.out = cfg$evaluation$grid_points))
        common_eval <- measure_fit(fit, train, test, common_grid, cfg)
        common_rule <- "minimum_overall_and_histology_training_horizons"
        common_overall <- cbind(data.frame(feature_set, outer_fold = fold,
          best[, c("config_id", "nodesize", "mtry", "nsplit")],
          horizon_rule = common_rule, censoring_reference = "overall_training"),
          as.data.frame(common_eval$metrics))
        common_within <- lapply(sort(unique(as.character(test$histology))), function(h) {
          trh <- train[train$histology == h, , drop = FALSE]
          is_h <- test$histology == h
          teh <- test[is_h, , drop = FALSE]
          if (sum(trh$event) == 0L) {
            mh <- list(uno_c = NA_real_, ibs = NA_real_, comparable_pairs = 0,
              weighted_pairs = 0, n_test = nrow(teh), n_events = sum(teh$event),
              tau = common_tau, censor_survival_tau = NA_real_, status = "no_training_events")
          } else {
            # Reuse predictions from the same selected forest; no subgroup
            # refitting and no use of held-out outcomes to choose the horizon.
            mh <- evaluate_predictions(trh, teh,
              common_eval$prediction$risk[is_h],
              common_eval$prediction$survival[is_h, , drop = FALSE],
              common_grid$times, common_tau,
              min_g = cfg$evaluation$min_censor_survival)
          }
          cbind(data.frame(feature_set, outer_fold = fold, histology = h,
            horizon_rule = common_rule, censoring_reference = "histology_training"),
            as.data.frame(mh))
        })
        list(metrics = row, within = do.call(rbind, within),
          common_overall = common_overall,
          common_within = do.call(rbind, common_within),
          common_predictions = list(id = test$id,
            risk = common_eval$prediction$risk,
            survival = common_eval$prediction$survival,
            times = common_grid$times, tau = common_tau,
            training_histology_horizons = histology_horizons),
          predictions = list(id = test$id, time = test$time, event = test$event,
            risk = test_eval$prediction$risk, survival = test_eval$prediction$survival,
            times = grid$times, tau = grid$tau),
          fit = if (isTRUE(cfg$save_selected_models)) fit else NULL)
      })
      no <- no + 1L; outer_rows[[no]] <- bundle$metrics
      nw <- nw + 1L; within_rows[[nw]] <- bundle$within
      common_overall_rows[[no]] <- bundle$common_overall
      common_within_rows[[nw]] <- bundle$common_within
      write_csv(data.frame(id = bundle$predictions$id, time = bundle$predictions$time,
        event = bundle$predictions$event, risk = bundle$predictions$risk),
        file.path(out, "predictions", sprintf("outer_%02d_%s.csv", fold, feature_set)))
      write_csv(do.call(rbind, inner_rows), file.path(out, "real_inner_scores.csv"))
      write_csv(do.call(rbind, outer_rows), file.path(out, "real_outer_metrics.csv"))
      write_csv(do.call(rbind, within_rows), file.path(out, "real_within_histology_metrics.csv"))
      write_csv(do.call(rbind, common_overall_rows),
        file.path(out, "real_outer_common_horizon_metrics.csv"))
      write_csv(do.call(rbind, common_within_rows),
        file.path(out, "real_within_histology_common_horizon_metrics.csv"))
      message("Completed outer fold ", fold, "/", cfg$cv$outer_folds, ": ", feature_set)
    }
  }
  invisible(do.call(rbind, outer_rows))
}

run_simulation_grid <- function(data, cfg, out, smoke = FALSE) {
  spec <- build_simulation_spec(data, cfg)
  saveRDS(spec, file.path(out, "simulation_spec.rds"))
  write_csv(spec$calibration, file.path(out, "simulation_censoring_calibration.csv"))
  tr_idx <- simulation_split(data, cfg$simulation$train_fraction, cfg$seed + 61000L)
  write_csv(data.frame(id = data$id, partition = ifelse(seq_len(nrow(data)) %in% tr_idx,
    "train", "test")), file.path(out, "simulation_split.csv"))
  grid <- parameter_grid(length(cfg$feature_sets$clinical_ecdna), cfg, smoke)
  # A fixed clinical reference is a comparator, NOT a separately tuned winner.
  reference <- data.frame(config_id = "clinical_reference", nodesize = 20L,
    mtry = length(cfg$feature_sets$clinical), nsplit = 10L)
  all_rows <- diagnostics <- list(); i <- q <- 0L
  for (replicate in seq_len(cfg$simulation$replicates)) {
    seed <- cfg$seed + 100000L + replicate * 100L
    for (mechanism in cfg$simulation$mechanisms) {
      generated <- simulate_survival(data, mechanism, spec, seed)
      q <- q + 1L
      diagnostics[[q]] <- cbind(data.frame(replicate),
                                as.data.frame(generated$diagnostics))
      tr <- generated$data[tr_idx, , drop = FALSE]
      te <- generated$data[-tr_idx, , drop = FALSE]
      times <- make_eval_grid(tr, cfg)
      truth <- true_survival(te, times$times, mechanism, spec)
      for (j in seq_len(nrow(grid) + 1L)) {
        baseline <- j > nrow(grid)
        params <- if (baseline) reference else grid[j, ]
        feature_set <- if (baseline) "clinical_reference" else "clinical_ecdna"
        predictors <- cfg$feature_sets[[if (baseline) "clinical" else "clinical_ecdna"]]
        row <- checkpoint(file.path(out, "checkpoints", sprintf("sim_%s_r%02d_%s.rds",
          mechanism, replicate, params$config_id)), {
          fit <- fit_rsf(tr, predictors, params, cfg, seed + 1L)
          measured <- measure_fit(fit, tr, te, times, cfg)
          cbind(data.frame(mechanism, replicate, feature_set, params,
            fit_seconds = fit$seconds,
            oracle_ise = oracle_survival_error(measured$prediction$survival, truth, times$times)),
            as.data.frame(measured$metrics))
        })
        i <- i + 1L; all_rows[[i]] <- row
      }
      write_csv(do.call(rbind, all_rows), file.path(out, "simulation_metrics.csv"))
      write_csv(do.call(rbind, diagnostics), file.path(out, "simulation_outcome_diagnostics.csv"))
      message("Completed simulation ", mechanism, ", replicate ", replicate,
              "/", cfg$simulation$replicates)
    }
  }
  invisible(do.call(rbind, all_rows))
}

run_tree_pilot <- function(data, cfg, out, root) {
  # Entirely synthetic outcomes: tree-count selection never sees real validation outcomes.
  spec <- build_simulation_spec(data, cfg)
  sim <- simulate_survival(data, "smooth", spec, cfg$seed + 40000L)$data
  tr_idx <- simulation_split(data, cfg$simulation$train_fraction, cfg$seed + 41000L)
  tr <- sim[tr_idx, ]; te <- sim[-tr_idx, ]
  eval_grid <- make_eval_grid(tr, cfg)
  pars <- data.frame(nodesize = 20L, mtry = 4L, nsplit = 10L)
  rows <- list(); predictions <- list(); k <- 0L
  for (s in cfg$pilot$seeds) for (trees in cfg$pilot$trees) {
    cc <- cfg; cc$forest$ntree <- trees
    result <- checkpoint(file.path(out, "checkpoints", sprintf("pilot_t%d_s%d.rds", trees, s)), {
      fit <- fit_rsf(tr, cfg$feature_sets$clinical_ecdna, pars, cc, s)
      measured <- measure_fit(fit, tr, te, eval_grid, cc)
      list(row = cbind(data.frame(ntree = trees, seed = s, fit_seconds = fit$seconds),
        as.data.frame(measured$metrics)), survival = measured$prediction$survival)
    })
    k <- k + 1L; rows[[k]] <- result$row
    predictions[[paste(trees, s)]] <- result$survival
    message("Pilot: ", trees, " trees, seed ", s)
  }
  tab <- do.call(rbind, rows)
  maximum <- max(cfg$pilot$trees)
  tab$survival_rmse_to_largest <- vapply(seq_len(nrow(tab)), function(i) {
    sqrt(mean((predictions[[paste(tab$ntree[i], tab$seed[i])]] -
                predictions[[paste(maximum, tab$seed[i])]])^2))
  }, numeric(1))
  summary <- aggregate(cbind(fit_seconds, uno_c, ibs, survival_rmse_to_largest) ~ ntree,
                       tab, mean)
  chosen <- min(summary$ntree[summary$survival_rmse_to_largest <= cfg$pilot$survival_rmse_tolerance])
  recommendation <- list(ntree = chosen, reference_ntree = maximum,
    tolerance = cfg$pilot$survival_rmse_tolerance,
    basis = "mean survival-curve RMSE to largest forest on synthetic pilot only",
    limitations = "one smooth mechanism and one reference parameter setting; not proof of convergence")
  write_csv(tab, file.path(out, "tree_pilot_metrics.csv"))
  write_csv(summary, file.path(out, "tree_pilot_summary.csv"))
  jsonlite::write_json(recommendation, file.path(out, "tree_count_recommendation.json"),
                       pretty = TRUE, auto_unbox = TRUE)
  figdir <- file.path(root, "figures", basename(out))
  dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
  p <- ggplot2::ggplot(tab, ggplot2::aes(ntree, survival_rmse_to_largest,
    group = factor(seed), colour = factor(seed))) + ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::geom_hline(yintercept = cfg$pilot$survival_rmse_tolerance, linetype = 2, colour = "grey40") +
    ggplot2::theme_classic(base_size = 12) + ggplot2::labs(x = "Trees per forest",
      y = "Survival-curve RMSE to largest forest", colour = "Seed",
      title = "Tree-count pilot with synthetic outcomes",
      subtitle = "Pilot diagnostic; not an estimate of real ecDNA prognostic value")
  ggplot2::ggsave(file.path(figdir, "tree_count_stability.png"), p, width = 8, height = 5, dpi = 180)
  # Conservative fit-budget estimate, not a measured total runtime.
  seconds <- summary$fit_seconds[summary$ntree == chosen]
  budget <- data.frame(stage = c("primary_nested_cv", "simulation_with_clinical_reference", "endpoint_sensitivity"),
    fits = c(2L * 5L * 3L * 18L + 2L * 5L, 20L * 3L * 19L, 550L))
  budget$estimated_fit_minutes <- budget$fits * seconds / 60
  budget$note <- "Pilot per-fit extrapolation only; excludes prediction, IO and parameter-specific cost differences"
  write_csv(budget, file.path(out, "runtime_budget.csv"))
  invisible(recommendation)
}
