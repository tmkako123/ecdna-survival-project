#!/usr/bin/env Rscript
# CLI: Rscript src/run_analysis.R --mode smoke --run-id smoke_v1
# RStudio: setwd(your_project_folder); source("src/run_analysis.R")
# Sourcing without command-line arguments performs preparation only.

parse_arguments <- function(args) {
  opts <- list(mode = "prepare", run_id = NULL, pilot_run_id = "pilot_verified", root = NULL)
  if (length(args) %% 2L) stop("Use --mode VALUE --run-id VALUE --pilot-run-id VALUE --root VALUE.")
  if (length(args)) for (i in seq(1L, length(args), by = 2L)) {
    key <- switch(args[i], "--mode" = "mode", "--run-id" = "run_id",
      "--pilot-run-id" = "pilot_run_id", "--root" = "root", NA_character_)
    if (is.na(key)) stop("Unknown argument: ", args[i])
    opts[[key]] <- args[i + 1L]
  }
  opts
}

main <- function(args = commandArgs(trailingOnly = TRUE)) {
  opts <- parse_arguments(args)
  allowed <- c("prepare", "test", "smoke", "pilot", "real", "simulate", "full", "sensitivity")
  if (!opts$mode %in% allowed) stop("Mode must be: ", paste(allowed, collapse = ", "))
  root <- opts$root
  if (is.null(root)) {
    argfile <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    root <- if (length(argfile)) dirname(dirname(normalizePath(sub("^--file=", "", argfile[1])))) else getwd()
  }
  root <- normalizePath(root, mustWork = TRUE)
  if (!file.exists(file.path(root, "config", "analysis_config.R")))
    stop("Set your working directory to the project folder, or use --root.")
  source(file.path(root, "config", "analysis_config.R"), local = environment())
  for (module in c("core", "data", "metrics", "simulation", "workflows", "summarize"))
    source(file.path(root, "src", paste0(module, ".R")), local = environment())
  cfg <- project_config()
  environment_table <- check_environment()
  cohort <- prepare_cohort(root, cfg)
  dir.create(file.path(root, "logs"), recursive = TRUE, showWarnings = FALSE)
  write_csv(environment_table, file.path(root, "logs", "environment.csv"))
  if (opts$mode == "prepare") {
    message("Prepared ", nrow(cohort$primary), " patients; see results/data_qc.")
    return(invisible(cohort))
  }
  for (module in c("data", "metrics", "simulation", "core", "summarize"))
    source(file.path(root, "tests", paste0("test_", module, ".R")), local = environment())
  run_data_tests(root, cfg)
  run_metrics_tests()
  run_simulation_tests()
  run_core_tests(root, cfg)
  run_summarize_tests()
  writeLines(c("PASS: data, metrics, simulation, forest integration and summary tests",
               paste("Completed:", format(Sys.time(), tz = "UTC", usetz = TRUE))),
             file.path(root, "logs", "test_status.txt"))
  if (opts$mode == "test") return(invisible(TRUE))
  smoke <- opts$mode == "smoke"
  if (smoke) {
    cfg$forest$ntree <- 30L
    cfg$cv$outer_folds <- 2L; cfg$cv$inner_folds <- 2L
    cfg$simulation$replicates <- 1L
    cfg$simulation$calibration_n <- 5000L
    cfg$save_selected_models <- FALSE
  } else if (opts$mode != "pilot") {
    pilot_path <- file.path(root, "results", opts$pilot_run_id, "tree_count_recommendation.json")
    if (!file.exists(pilot_path)) stop("Run --mode pilot first, then supply its --pilot-run-id.")
    pilot_signature_path <- file.path(dirname(pilot_path), "run_signature.rds")
    if (!file.exists(pilot_signature_path)) stop("Pilot provenance signature is missing.")
    pilot_signature <- readRDS(pilot_signature_path)
    if (!identical(pilot_signature$config, cfg))
      stop("Pilot configuration differs from current config. Run a new pilot first.")
    if (!identical(pilot_signature$input_md5, unname(tools::md5sum(file.path(root, unlist(cfg$paths))))))
      stop("Pilot input files differ from current data. Run a new pilot first.")
    if (!identical(pilot_signature$code_md5, unname(tools::md5sum(analysis_source_files(root)))))
      stop("Analysis code or tests changed since the pilot. Run a new pilot first.")
    if (!identical(pilot_signature$environment, environment_table))
      stop("R/package versions changed since the pilot. Run a new pilot first.")
    recommendation <- jsonlite::read_json(pilot_path, simplifyVector = TRUE)
    cfg$forest$ntree <- as.integer(recommendation$ntree)
    cfg$pilot_selection <- list(run_id = opts$pilot_run_id,
      recommendation_md5 = unname(tools::md5sum(pilot_path)))
  }
  run_id <- if (is.null(opts$run_id)) paste0(opts$mode, "_v1") else opts$run_id
  data <- if (opts$mode == "sensitivity") cohort$sensitivity else cohort$primary
  out <- initialize_run(root, run_id, cfg, opts$mode, data)
  status_file <- file.path(out, "run_status.json")
  set_status <- function(status, detail = "") jsonlite::write_json(list(status = status,
    mode = opts$mode, run_id = run_id, ntree = cfg$forest$ntree,
    timestamp_utc = format(Sys.time(), tz = "UTC", usetz = TRUE), detail = detail),
    status_file, pretty = TRUE, auto_unbox = TRUE)
  set_status("running")
  tryCatch({
    if (opts$mode == "pilot") run_tree_pilot(data, cfg, out, root)
    if (opts$mode %in% c("smoke", "real", "full", "sensitivity"))
      run_nested_cv(data, cfg, out, smoke)
    if (opts$mode %in% c("smoke", "simulate", "full"))
      run_simulation_grid(data, cfg, out, smoke)
    if (opts$mode != "pilot") summarize_run(root, out, opts$mode)
    set_status("complete", if (smoke) "Engineering smoke test only; not final scientific results." else "")
  }, error = function(e) { set_status("failed", conditionMessage(e)); stop(e) })
  message("Completed ", opts$mode, "; outputs: ", out)
  invisible(out)
}

main()
