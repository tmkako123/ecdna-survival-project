#!/usr/bin/env Rscript
# Read-only audit of completed original copy-number runs. No forest is fitted.
# Rscript validation/validate_saved_core_results.R --root /path/to/full/project \
#   --report /path/to/audit.csv
# The full project must contain data/, results/full_v1, results/sensitivity_v1,
# and their saved models/source snapshots. The source-only submission omits them.

validate_saved_core_results <- function(root, report = NULL, full_run_id = "full_v1",
                                        sensitivity_run_id = "sensitivity_v1") {
  root <- normalizePath(root, mustWork = TRUE)
  records <- list()
  check <- function(name, ok, detail = "") {
    records[[length(records) + 1L]] <<- data.frame(
      check = name, passed = isTRUE(ok), detail = detail, stringsAsFactors = FALSE)
    if (!isTRUE(ok)) stop("Saved-result audit failed: ", name, "; ", detail)
  }
  same <- function(a, b, tolerance = 1e-10) isTRUE(all.equal(
    a, b, tolerance = tolerance, check.attributes = FALSE))
  read <- function(path) utils::read.csv(path, stringsAsFactors = FALSE,
                                        check.names = FALSE)
  on.exit({
    if (!is.null(report) && length(records)) {
      dir.create(dirname(report), recursive = TRUE, showWarnings = FALSE)
      utils::write.csv(do.call(rbind, records), report, row.names = FALSE)
    }
  }, add = TRUE)
  # macOS may expose iCloud placeholders as existing files. Reject them before
  # opening results, rather than hanging while attempting an implicit download.
  if (identical(Sys.info()[["sysname"]], "Darwin")) {
    files <- unlist(lapply(c(full_run_id, sensitivity_run_id), function(run)
      list.files(file.path(root, "results", run), full.names = TRUE, recursive = TRUE)))
    if (length(files)) {
      groups <- split(files, ceiling(seq_along(files) / 100L))
      flags <- unlist(lapply(groups, function(paths)
        system2("/usr/bin/stat", c("-f", "%Sf", shQuote(paths)), stdout = TRUE)))
      check("result files locally downloaded", !any(grepl("dataless", flags)),
        paste(sum(grepl("dataless", flags)), "iCloud-only files; download run folders before auditing."))
    }
  }
  check("required packages", all(vapply(c("survival", "randomForestSRC", "jsonlite"),
                                         requireNamespace, logical(1), quietly = TRUE)))

  # This implementation uses survival::survfit for the censoring KM and direct
  # pair/error enumeration. It does not call the project's metric functions.
  independent_metrics <- function(train, test, risk, survival, times, tau) {
    sf <- survival::survfit(survival::Surv(time, 1 - event) ~ 1, data = train)
    G <- function(t, left = FALSE) vapply(t, function(z) {
      at <- if (left) which(sf$time < z) else which(sf$time <= z)
      if (length(at)) sf$surv[max(at)] else 1
    }, numeric(1))
    num <- den <- 0
    for (i in which(test$event == 1L & test$time <= tau)) {
      later <- which(test$time > test$time[i])
      if (!length(later)) next
      weight <- 1 / G(test$time[i], TRUE)^2
      contrast <- risk[i] - risk[later]
      num <- num + weight * sum((contrast > 1e-8) + .5 * (abs(contrast) <= 1e-8))
      den <- den + weight * length(later)
    }
    brier <- vapply(seq_along(times), function(j) {
      z <- times[j]
      deaths <- which(test$time <= z & test$event == 1L)
      beyond <- which(test$time > z)
      (sum(survival[deaths, j]^2 / G(test$time[deaths], TRUE)) +
         sum((1 - survival[beyond, j])^2 / G(z))) / nrow(test)
    }, numeric(1))
    c(uno_c = if (den) num / den else NA_real_,
      ibs = sum(diff(times) * (head(brier, -1) + tail(brier, -1)) / 2) / tau)
  }

  for (run in c(full_run_id, sensitivity_run_id)) {
    out <- file.path(root, "results", run)
    signature <- readRDS(file.path(out, "run_signature.rds"))
    cfg <- signature$config
    check(paste(run, "completed"),
      identical(jsonlite::read_json(file.path(out, "run_status.json"))$status, "complete"))
    recorded <- read(file.path(out, "run_files_md5.csv"))
    for (i in seq_len(nrow(recorded))) {
      relative <- recorded$path[i]
      target <- if (grepl("^(src|tests|config)/", relative))
        file.path(out, "source_snapshot", relative) else file.path(root, relative)
      check(paste(run, "frozen file", relative),
        file.exists(target) && identical(unname(tools::md5sum(target)), recorded$md5[i]))
    }
    api <- new.env(parent = globalenv())
    for (module in c("core", "data", "metrics", "simulation", "summarize"))
      sys.source(file.path(out, "source_snapshot/src", paste0(module, ".R")), envir = api)
    cohort_file <- if (run == full_run_id) "analysis_cohort.csv" else "endpoint_sensitivity_cohort.csv"
    # Production fits use the in-memory raw-derived cohort. write.csv rounds
    # derived log_cn values; at a tree threshold that can change routing even
    # when numbers agree to many decimal places. Rebuild without writing files.
    master <- utils::read.csv(file.path(root, cfg$paths$master),
      check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA"))
    cohorts <- api$.data_transform_master(master)
    d <- if (run == full_run_id) cohorts$primary else cohorts$sensitivity
    csv_cohort <- read(file.path(root, "data/processed", cohort_file))
    check(paste(run, "CSV cohort preserves patient identity"), identical(d$id, csv_cohort$id))
    check(paste(run, "cohort identity"), identical(d$id, signature$ids))
    folds <- api$make_folds(d, cfg$cv$outer_folds, cfg$seed)
    assigned <- read(file.path(out, "outer_fold_assignments.csv"))
    check(paste(run, "outer partitions"), same(folds, assigned$outer_fold[match(d$id, assigned$id)]))
    inner <- read(file.path(out, "real_inner_scores.csv"))
    outer <- read(file.path(out, "real_outer_metrics.csv"))
    check(paste(run, "complete inner grid"), nrow(inner) == 540L &&
      !anyDuplicated(inner[c("feature_set", "outer_fold", "inner_fold", "config_id")]))
    check(paste(run, "complete outer results"), nrow(outer) == 10L &&
      !anyDuplicated(outer[c("feature_set", "outer_fold")]))
    options(rf.cores = as.integer(cfg$forest$threads))
    for (f in 1:5) {
      train <- d[folds != f, , drop = FALSE]; test <- d[folds == f, , drop = FALSE]
      ii <- api$make_folds(train, 3L, cfg$seed + f * 100L)
      saved_ii <- read(file.path(out, "splits", sprintf("outer_%02d_inner.csv", f)))
      check(paste(run, f, "inner partitions"),
        same(ii, saved_ii$inner_fold[match(train$id, saved_ii$id)]) &&
        !length(intersect(saved_ii$id, test$id)))
      grid <- api$make_eval_grid(train, cfg)
      for (model in names(cfg$feature_sets)) {
        prefix <- paste(run, f, model)
        predictors <- cfg$feature_sets[[model]]
        scores <- subset(inner, outer_fold == f & feature_set == model)
        pars <- api$parameter_grid(length(predictors), cfg)
        check(paste(prefix, "54 tuning rows"), nrow(scores) == 54L &&
          setequal(scores$config_id, pars$config_id) && setequal(scores$inner_fold, 1:3))
        ranks <- merge(pars, stats::aggregate(uno_c ~ config_id, scores, mean), by = "config_id")
        ranks <- ranks[order(-ranks$uno_c, -ranks$nodesize, ranks$mtry, ranks$nsplit), ]
        recorded_outer <- subset(outer, outer_fold == f & feature_set == model)
        check(paste(prefix, "inner-only model choice"),
          nrow(recorded_outer) == 1L && ranks$config_id[1] == recorded_outer$config_id &&
          same(ranks$uno_c[1], recorded_outer$inner_selected_uno_c))
        bundle <- readRDS(file.path(out, "checkpoints", sprintf("outer_%s_%d.rds", model, f)))
        check(paste(prefix, "forest size and predictors"),
          bundle$fit$model$n == nrow(train) && bundle$fit$model$ntree == cfg$forest$ntree &&
          setequal(bundle$fit$model$xvar.names, predictors))
        for (column in predictors) {
          a <- bundle$fit$model$xvar[[column]]; b <- train[[column]]
          if (is.factor(a)) a <- as.character(a)
          if (is.factor(b)) b <- as.character(b)
          check(paste(prefix, "exact training", column), same(a, b, tolerance = 0))
        }
        check(paste(prefix, "training outcomes"),
          same(bundle$fit$model$yvar$time, train$time) &&
          same(bundle$fit$model$yvar$event, train$event))
        p <- api$predict_rsf(bundle$fit, test, grid$times)
        check(paste(prefix, "saved predictions"),
          same(p$risk, bundle$predictions$risk) && same(p$survival, bundle$predictions$survival) &&
          identical(bundle$predictions$id, test$id) && same(bundle$predictions$times, grid$times))
        perturbed <- test
        perturbed$id <- paste0("audit", seq_len(nrow(test)))
        perturbed$event <- 1L - test$event; perturbed$time <- rev(test$time) * 2 + 1
        q <- api$predict_rsf(bundle$fit, perturbed, grid$times)
        r <- api$predict_rsf(bundle$fit, test[, predictors, drop = FALSE], grid$times)
        check(paste(prefix, "outcome and ID isolation"), same(p, q) && same(p, r))
        metric <- independent_metrics(train, test, p$risk, p$survival, grid$times, grid$tau)
        check(paste(prefix, "independent C-index and IBS"),
          same(unname(metric), c(recorded_outer$uno_c, recorded_outer$ibs)))
        apparent <- api$predict_rsf(bundle$fit, train, grid$times)
        apparent_metric <- independent_metrics(train, train, apparent$risk,
                                               apparent$survival, grid$times, grid$tau)
        check(paste(prefix, "apparent C and optimism"),
          same(apparent_metric[[1]], recorded_outer$apparent_uno_c) &&
          same(apparent_metric[[1]] - metric[[1]], recorded_outer$optimism_gap))
      }
    }
  }
  full <- file.path(root, "results", full_run_id)
  sim <- read(file.path(full, "simulation_metrics.csv"))
  check("simulation complete unique 1140 fits", nrow(sim) == 1140L &&
    !anyDuplicated(sim[c("mechanism", "replicate", "config_id")]))
  for (i in seq_len(nrow(sim))) {
    row <- sim[i, ]
    saved <- readRDS(file.path(full, "checkpoints", sprintf("sim_%s_r%02d_%s.rds",
      row$mechanism, row$replicate, row$config_id)))
    check(paste("simulation checkpoint", row$mechanism, row$replicate, row$config_id),
      same(as.numeric(saved[1, c("uno_c", "ibs", "oracle_ise", "tau")]),
           as.numeric(row[1, c("uno_c", "ibs", "oracle_ise", "tau")])) )
  }
  # The full source is needed only for generating assumed endpoints, not fitting.
  sim_api <- new.env(parent = globalenv())
  for (module in c("data", "metrics", "simulation"))
    sys.source(file.path(full, "source_snapshot/src", paste0(module, ".R")), envir = sim_api)
  spec <- readRDS(file.path(full, "simulation_spec.rds"))
  full_cfg <- readRDS(file.path(full, "run_signature.rds"))$config
  master <- utils::read.csv(file.path(root, full_cfg$paths$master),
    check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA"))
  d <- sim_api$.data_transform_master(master)$primary
  partition <- read(file.path(full, "simulation_split.csv"))
  check("simulation partition covers raw-derived cohort", !anyDuplicated(partition$id) &&
          setequal(partition$id, d$id))
  training <- partition$partition[match(d$id, partition$id)] == "train"
  diag <- read(file.path(full, "simulation_outcome_diagnostics.csv"))
  check("simulation complete 60 outcome realizations", nrow(diag) == 60L &&
    !anyDuplicated(diag[c("mechanism", "replicate")]))
  for (i in seq_len(nrow(diag))) {
    row <- diag[i, ]; generated <- sim_api$simulate_survival(d, row$mechanism, spec, row$seed)
    check(paste("reconstructed endpoints", row$mechanism, row$replicate),
      generated$diagnostics$events == row$events &&
      generated$diagnostics$censored == row$censored && nrow(generated$data) == row$n)
    horizon <- sim_api$make_eval_grid(generated$data[training, , drop = FALSE], full_cfg)$tau
    observed_horizons <- unique(subset(sim, mechanism == row$mechanism &
      replicate == row$replicate)$tau)
    check(paste("reconstructed horizon", row$mechanism, row$replicate),
      length(observed_horizons) == 1L && same(horizon, observed_horizons))
  }
  message("Saved core results: ", length(records), " checks passed; 20 selected forests and 1140 simulation checkpoints verified.")
  invisible(do.call(rbind, records))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) %% 2L || (length(args) && any(!args[seq(1L, length(args), by = 2L)] %in%
      c("--root", "--report", "--full-run-id", "--sensitivity-run-id"))))
    stop("Use --root PATH [--report PATH] [--full-run-id ID] [--sensitivity-run-id ID].")
  options <- list(root = getwd(), report = NULL, full_run_id = "full_v1", sensitivity_run_id = "sensitivity_v1")
  if (length(args)) for (i in seq(1L, length(args), by = 2L))
    options[[gsub("-", "_", sub("^--", "", args[i]))]] <- args[i + 1L]
  validate_saved_core_results(options$root, options$report, options$full_run_id, options$sensitivity_run_id)
}
