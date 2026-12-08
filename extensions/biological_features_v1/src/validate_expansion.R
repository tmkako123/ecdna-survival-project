#!/usr/bin/env Rscript
# Read-only input/result verification. This script never fits a forest.
# Usage: Rscript src/validate_expansion.R --root . [--results] [--manifest PATH]
# Optional generated audit record: --report results/validation/qa_report.csv
# Sourceable API: validate_expansion(root, cfg = NULL, check_results = FALSE).

qa_require <- function(condition, message) {
  if (!isTRUE(condition)) stop("VALIDATION FAILED: ", message, call. = FALSE)
}

qa_equal <- function(a, b, message, tolerance = 1e-9) {
  qa_require(isTRUE(all.equal(a, b, tolerance = tolerance, check.attributes = FALSE)),
             message)
}

qa_read_csv <- function(path) {
  qa_require(file.exists(path), paste("Missing file:", path))
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

qa_resolve <- function(paths, root) {
  absolute <- grepl("^(/|[A-Za-z]:[/\\\\])", paths)
  ifelse(absolute, paths, file.path(root, paths))
}

validate_expansion_manifest <- function(root, manifest_file) {
  manifest <- qa_read_csv(manifest_file)
  qa_require(all(c("path", "md5") %in% names(manifest)),
             "Manifest must have path and md5 columns.")
  qa_require(nrow(manifest) > 0L && !anyNA(manifest[, c("path", "md5")]),
             "Manifest is empty or has missing entries.")
  qa_require(!anyDuplicated(manifest$path), "Manifest has duplicate paths.")
  paths <- qa_resolve(manifest$path, root)
  qa_require(all(file.exists(paths)), paste("Manifest files missing:",
    paste(manifest$path[!file.exists(paths)], collapse = ", ")))
  actual <- unname(tools::md5sum(paths))
  qa_require(all(tolower(actual) == tolower(manifest$md5)),
    paste("Hash mismatch:", paste(manifest$path[tolower(actual) !=
      tolower(manifest$md5)], collapse = ", ")))
  invisible(nrow(manifest))
}

qa_read_cohort <- function(path, cfg) {
  d <- qa_read_csv(path)
  predictors <- unique(unlist(cfg$feature_sets, use.names = FALSE))
  required <- c("id", "time", "event", "raw_cn", predictors)
  qa_require(all(required %in% names(d)), paste("Missing cohort fields:",
    paste(setdiff(required, names(d)), collapse = ", ")))
  qa_require(!anyNA(d[, required, drop = FALSE]),
             "Cohort contains missing model/identifier/outcome values.")
  qa_require(!anyDuplicated(d$id) && all(nzchar(d$id)), "Invalid/duplicate patient IDs.")
  qa_require(all(d$sex %in% c("female", "male")), "Unexpected sex encoding.")
  d$sex <- factor(d$sex, levels = c("female", "male"))
  d$histology <- factor(d$histology)
  numeric_predictors <- setdiff(predictors, c("sex", "histology"))
  qa_require(all(vapply(d[, numeric_predictors, drop = FALSE], function(x)
    is.numeric(x) && all(is.finite(x)), logical(1))), "Nonfinite/nonnumeric predictors.")
  qa_require(is.numeric(d$raw_cn) && all(is.finite(d$raw_cn)) && all(d$raw_cn >= 0),
             "Copy number must be finite and nonnegative.")
  qa_require(all(d$log_cn >= 0) && all(d$log_cn[d$raw_cn == 0] == 0),
             "Invalid log CN or nonzero ecDNA-negative CN feature.")
  qa_equal(d$log_cn, log2(1 + d$raw_cn), "log_cn is not log2(1 + maximum ecDNA CN).")
  for (column in intersect(c("log_cgc_oncogenes", "log_enhancer_density"), names(d))) {
    qa_require(all(d[[column]] >= 0), paste("Negative feature:", column))
    qa_require(all(d[[column]][d$raw_cn == 0] == 0),
               paste("ecDNA-negative structural zero violated:", column))
  }
  if ("cgc_oncogene_n" %in% names(d))
    qa_equal(d$log_cgc_oncogenes, log2(1 + d$cgc_oncogene_n),
             "CGC oncogene-count transformation differs from protocol.")
  d
}

qa_expected_feature_sets <- function() {
  clinical <- c("age", "sex", "histology")
  cn <- c(clinical, "log_cn")
  list(clinical, cn, c(cn, "log_cgc_oncogenes"),
       c(cn, "log_enhancer_density"), c(cn, "log_cgc_oncogenes", "log_enhancer_density"))
}

validate_expansion_config <- function(cfg, api) {
  qa_require(length(cfg$feature_sets) == 5L &&
    !anyDuplicated(names(cfg$feature_sets)) && all(nzchar(names(cfg$feature_sets))),
    "Exactly five uniquely named feature sets are required.")
  expected <- qa_expected_feature_sets()
  for (i in seq_along(expected)) {
    qa_require(sum(vapply(cfg$feature_sets, setequal, logical(1), expected[[i]])) == 1L,
               paste("Expected model feature set missing or duplicated:", i))
  }
  qa_require(cfg$cv$outer_folds == 5L && cfg$cv$inner_folds == 3L,
             "Protocol requires 5 outer and 3 inner folds.")
  qa_require(cfg$forest$ntree == 500L, "Protocol fixes 500 trees.")
  qa_require(isTRUE(cfg$save_selected_models), "Save outer forests for prediction QA.")
  for (p in 3:6) {
    g <- api$parameter_grid(p, cfg)
    qa_require(nrow(g) == 18L && !anyDuplicated(g$config_id) &&
      !anyDuplicated(g[, c("nodesize", "mtry", "nsplit")]), "Invalid 18-setting grid.")
    qa_require(setequal(g$nodesize, c(5L, 20L, 60L)) &&
      setequal(g$mtry, c(1L, 2L, p)) && setequal(g$nsplit, c(1L, 10L)),
      paste("Parameter grid differs from protocol at p =", p))
  }
  invisible(TRUE)
}

validate_expansion_folds <- function(d, cfg, api) {
  api$validate_survival_outcomes(d)
  outer <- api$make_folds(d, 5L, cfg$seed)
  qa_require(identical(outer, api$make_folds(d, 5L, cfg$seed)),
             "Outer folds are not reproducible.")
  qa_require(!identical(outer, api$make_folds(d, 5L, cfg$seed + 1L)),
             "Different seeds unexpectedly give identical outer folds.")
  qa_require(max(tabulate(outer, 5L)) - min(tabulate(outer, 5L)) <= 1L,
             "Unbalanced outer-fold sizes.")
  strata <- interaction(d$histology, d$event, drop = TRUE)
  for (s in levels(strata)) {
    n <- tabulate(outer[strata == s], 5L)
    qa_require(max(n) - min(n) <= 1L, paste("Unbalanced stratum:", s))
  }
  for (f in 1:5) {
    tr <- d[outer != f, , drop = FALSE]
    te <- d[outer == f, , drop = FALSE]
    qa_require(!length(intersect(tr$id, te$id)), "Outer train/test ID overlap.")
    qa_require(setequal(unique(as.character(tr$histology)), levels(d$histology)),
               "A histology category is absent from an outer training fold.")
    inner <- api$make_folds(tr, 3L, cfg$seed + f * 100L)
    for (k in 1:3) {
      tri <- tr[inner != k, , drop = FALSE]
      vai <- tr[inner == k, , drop = FALSE]
      qa_require(!length(intersect(tri$id, vai$id)) &&
        !length(intersect(c(tri$id, vai$id), te$id)), "Inner/outer ID leakage.")
      qa_require(setequal(unique(as.character(tri$histology)), levels(d$histology)),
                 "A histology category is absent from an inner training fold.")
      # The evaluation horizon must be supported by this training partition.
      g <- api$make_eval_grid(tri, cfg)
      qa_require(is.finite(g$tau) && g$tau > 0 &&
        g$g_min >= cfg$evaluation$min_censor_survival, "Unsupported evaluation grid.")
    }
  }
  invisible(outer)
}

validate_expansion_run <- function(out, d, api) {
  qa_require(file.exists(file.path(out, "config.rds")), "Repeat config.rds missing.")
  cfg <- readRDS(file.path(out, "config.rds"))
  validate_expansion_config(cfg, api)
  folds <- validate_expansion_folds(d, cfg, api)
  assigned <- qa_read_csv(file.path(out, "outer_fold_assignments.csv"))
  qa_require(!anyDuplicated(assigned$id) && setequal(assigned$id, d$id),
             "Saved outer assignments omit/duplicate patients.")
  assigned <- assigned[match(d$id, assigned$id), ]
  qa_equal(as.integer(assigned$outer_fold), folds, "Saved folds disagree with repeat seed.")
  scores <- qa_read_csv(file.path(out, "real_inner_scores.csv"))
  metrics <- qa_read_csv(file.path(out, "real_outer_metrics.csv"))
  qa_require(nrow(scores) == 5L * 5L * 3L * 18L,
             "Inner results incomplete or duplicated (expected 1,350 rows/repeat).")
  qa_require(nrow(metrics) == 25L &&
    !anyDuplicated(metrics[, c("feature_set", "outer_fold")]),
    "Outer results incomplete or duplicated (expected 25 rows/repeat).")
  qa_require(all(is.finite(scores$uno_c)) && all(is.finite(metrics$uno_c)) &&
    all(is.finite(metrics$ibs)), "Undefined primary evaluation metrics.")
  options(rf.cores = as.integer(cfg$forest$threads))
  qa_require(requireNamespace("randomForestSRC", quietly = TRUE),
             "randomForestSRC is needed to verify saved predictions.")
  for (f in 1:5) {
    tr <- d[folds != f, , drop = FALSE]
    te <- d[folds == f, , drop = FALSE]
    inner <- api$make_folds(tr, 3L, cfg$seed + f * 100L)
    saved_inner <- qa_read_csv(file.path(out, "splits", sprintf("outer_%02d_inner.csv", f)))
    qa_require(!anyDuplicated(saved_inner$id) && setequal(saved_inner$id, tr$id),
               "Saved inner split does not match outer training cohort.")
    qa_equal(as.integer(saved_inner$inner_fold[match(tr$id, saved_inner$id)]), inner,
             "Saved inner folds disagree with repeat seed.")
    grid <- api$make_eval_grid(tr, cfg)
    fold_metrics <- metrics[metrics$outer_fold == f, ]
    qa_require(length(unique(fold_metrics$tau)) == 1L,
               "Competing models do not share the evaluation horizon.")
    for (model in names(cfg$feature_sets)) {
      predictors <- cfg$feature_sets[[model]]
      s <- scores[scores$feature_set == model & scores$outer_fold == f, ]
      pars <- api$parameter_grid(length(predictors), cfg)
      qa_require(nrow(s) == 54L &&
        !anyDuplicated(s[, c("config_id", "inner_fold")]) &&
        setequal(s$config_id, pars$config_id) && setequal(s$inner_fold, 1:3),
        "Incomplete or duplicated inner tuning grid.")
      means <- stats::aggregate(uno_c ~ config_id, s, mean)
      selection <- merge(pars, means, by = "config_id")
      selection <- selection[order(-selection$uno_c, -selection$nodesize,
                                   selection$mtry, selection$nsplit), ]
      best <- selection[1L, ]
      observed <- metrics[metrics$feature_set == model & metrics$outer_fold == f, ]
      qa_require(nrow(observed) == 1L && observed$config_id == best$config_id,
                 "Selected configuration differs from inner-only selection rule.")
      for (p in c("nodesize", "mtry", "nsplit"))
        qa_equal(observed[[p]], best[[p]], paste("Selected parameter differs:", p))
      qa_equal(observed$inner_selected_uno_c, best$uno_c, "Selected inner score differs.")
      path <- file.path(out, "checkpoints", sprintf("outer_%s_%d.rds", model, f))
      qa_require(file.exists(path), paste("Missing saved outer bundle:", path))
      bundle <- readRDS(path)
      fit <- bundle$fit
      qa_require(!is.null(fit) && setequal(fit$predictors, predictors) &&
        setequal(fit$model$xvar.names, predictors), "Fitted predictor set differs from config.")
      qa_require(fit$model$n == nrow(tr) && fit$model$ntree == 500L,
                 "Fitted patient/tree count differs from protocol.")
      qa_require(!is.null(fit$model$xvar) && !is.null(fit$model$yvar),
                 "Saved forest lacks training matrices required for leakage audit.")
      for (column in predictors) {
        fitted <- fit$model$xvar[[column]]
        intended <- tr[[column]]
        if (is.factor(fitted)) fitted <- as.character(fitted)
        if (is.factor(intended)) intended <- as.character(intended)
        qa_equal(fitted, intended, paste("Forest training data differ:", column))
      }
      for (column in c("time", "event"))
        qa_equal(fit$model$yvar[[column]], tr[[column]],
                 paste("Forest training outcomes differ:", column))
      qa_equal(as.character(bundle$predictions$id), as.character(te$id),
               "Saved predictions do not match held-out patient order.")
      qa_equal(bundle$predictions$times, grid$times, "Saved prediction time grid differs.")
      qa_equal(bundle$predictions$tau, grid$tau, "Saved evaluation horizon differs.")
      predicted <- api$predict_rsf(fit, te, grid$times)
      qa_equal(predicted$risk, bundle$predictions$risk, "Saved risk cannot be reproduced.")
      qa_equal(predicted$survival, bundle$predictions$survival,
               "Saved survival curves cannot be reproduced.")
      changed <- te
      changed$time <- rev(te$time) * 2 + 1
      changed$event <- 1L - te$event
      changed$id <- paste0("perturbed_", seq_len(nrow(te)))
      changed_prediction <- api$predict_rsf(fit, changed, grid$times)
      predictors_only <- api$predict_rsf(fit, te[, predictors, drop = FALSE], grid$times)
      qa_equal(predicted$risk, changed_prediction$risk, "Prediction depends on held-out outcomes/IDs.")
      qa_equal(predicted$survival, changed_prediction$survival,
               "Survival prediction depends on held-out outcomes/IDs.")
      qa_equal(predicted$risk, predictors_only$risk, "Prediction depends on undeclared columns.")
      qa_equal(predicted$survival, predictors_only$survival,
               "Survival prediction depends on undeclared columns.")
      evaluated <- api$evaluate_predictions(tr, te, predicted$risk, predicted$survival,
        grid$times, grid$tau, min_g = cfg$evaluation$min_censor_survival)
      qa_equal(evaluated$uno_c, observed$uno_c, "Saved outer C-index cannot be reproduced.")
      qa_equal(evaluated$ibs, observed$ibs, "Saved outer IBS cannot be reproduced.")
    }
  }
  message("PASS: completed repeat ", out)
  invisible(cfg$seed)
}

validate_expansion <- function(root, cfg = NULL, check_results = FALSE,
                               expected_n = 656L,
                               manifest_file = file.path(root, "data", "manifest.csv")) {
  root <- normalizePath(root, mustWork = TRUE)
  api <- new.env(parent = globalenv())
  for (file in c("core.R", "metrics.R")) {
    path <- file.path(root, "src", "vendor", file)
    qa_require(file.exists(path), paste("Frozen source missing:", path))
    sys.source(path, envir = api)
  }
  if (is.null(cfg)) {
    for (file in c("analysis_config.R", "extension_config.R"))
      sys.source(file.path(root, "config", file), envir = api)
    arguments <- if ("root" %in% names(formals(api$extension_config))) list(root = root) else list()
    cfg <- do.call(api$extension_config, arguments)
  }
  n_hashes <- validate_expansion_manifest(root, manifest_file)
  validate_expansion_config(cfg, api)
  d <- qa_read_cohort(file.path(root, "data", "processed", "analysis_cohort.csv"), cfg)
  qa_require(nrow(d) == expected_n, paste("Unexpected primary cohort size:", nrow(d)))
  base <- qa_read_csv(file.path(root, "data", "raw", "base", "analysis_cohort.csv"))
  qa_require(!anyDuplicated(base$id) && setequal(base$id, d$id),
             "Expanded cohort does not preserve the original patient set.")
  base <- base[match(d$id, base$id), ]
  for (column in c("time", "event", "age", "sex", "histology", "raw_cn", "log_cn"))
    qa_equal(if (is.factor(d[[column]])) as.character(d[[column]]) else d[[column]],
             base[[column]], paste("Original input changed:", column))
  validate_expansion_folds(d, cfg, api)
  message("PASS: ", n_hashes, " frozen hashes; ", nrow(d),
          " patients; five feature sets; complete 18-setting grids; nested split isolation.")
  seeds <- list()
  checked_runs <- character()
  if (isTRUE(check_results)) {
    files <- list.files(file.path(root, "results"), pattern = "^real_outer_metrics\\.csv$",
                        full.names = TRUE, recursive = TRUE)
    # Smoke checks deliberately use 2 folds / 2 settings / 20 trees, not the
    # production protocol. They are not estimates to include in this audit.
    files <- files[!grepl("/smoke/", gsub("\\\\", "/", files))]
    qa_require(length(files) > 0L, "No nested-CV results found.")
    for (out in dirname(files)) {
      run_data <- d
      is_sensitivity <- grepl("/sensitivity/", gsub("\\\\", "/", out))
      if (is_sensitivity) {
        run_data <- qa_read_cohort(file.path(root, "data", "processed",
                                            "endpoint_sensitivity_cohort.csv"), cfg)
        qa_require(nrow(run_data) == 646L && all(run_data$id %in% d$id),
                   "Endpoint sensitivity cohort is not the expected 646-patient subset.")
      }
      seed <- validate_expansion_run(out, run_data, api)
      checked_runs <- c(checked_runs, out)
      if (!is_sensitivity) seeds[[out]] <- seed
    }
    qa_require(!anyDuplicated(unlist(seeds)), "Primary repeats reuse a random seed.")
  }
  invisible(list(status = "pass", patients = nrow(d), manifest_entries = n_hashes,
                 checked_primary_repeat_seeds = seeds, checked_runs = checked_runs))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  get_arg <- function(key, default = NULL) {
    i <- match(key, args)
    if (is.na(i)) return(default)
    qa_require(i < length(args), paste("Missing argument after", key))
    args[i + 1L]
  }
  root <- get_arg("--root", getwd())
  manifest <- get_arg("--manifest", file.path(root, "data", "manifest.csv"))
  checked <- validate_expansion(root, check_results = "--results" %in% args,
                                manifest_file = manifest)
  report <- get_arg("--report")
  if (!is.null(report)) {
    dir.create(dirname(report), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(data.frame(status = checked$status, patients = checked$patients,
      manifest_entries = checked$manifest_entries,
      checked_primary_repeats = length(checked$checked_primary_repeat_seeds),
      checked_completed_runs = length(checked$checked_runs),
      checked_run_paths = paste(checked$checked_runs, collapse = ";"),
      validation_mode = if ("--results" %in% args) "inputs_and_results" else "inputs_only",
      completed_at = as.character(Sys.time())), report, row.names = FALSE)
    message("Saved validation record: ", report)
  }
}
