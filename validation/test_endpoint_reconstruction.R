#!/usr/bin/env Rscript
# Integration regression test for the submission's endpoint-export precision fix.
# Usage: Rscript validation/test_endpoint_reconstruction.R /complete/project/root
# Requires complete canonical full_v1 and sensitivity_v1 results and raw inputs.
# Copies small data tables into a temporary fixture; result archives are read-only
# symlinks. No forest is fitted. Temporary tables and plots are removed on exit.

test_endpoint_reconstruction <- function(root, package_root) {
  root <- normalizePath(root, mustWork = TRUE)
  package_root <- normalizePath(package_root, mustWork = TRUE)
  temporary <- tempfile("endpoint_reconstruction_test_")
  dir.create(temporary, recursive = TRUE)
  on.exit(unlink(temporary, recursive = TRUE), add = TRUE)
  dir.create(file.path(temporary, "data"))
  dir.create(file.path(temporary, "results"))
  stopifnot(file.copy(file.path(root, "data", c("raw", "processed")),
                     file.path(temporary, "data"), recursive = TRUE))
  for (run in c("full_v1", "sensitivity_v1")) {
    source <- normalizePath(file.path(root, "results", run), mustWork = TRUE)
    if (identical(Sys.info()[["sysname"]], "Darwin")) {
      files <- list.files(source, recursive = TRUE, full.names = TRUE)
      groups <- split(files, ceiling(seq_along(files) / 100L))
      flags <- unlist(lapply(groups, function(paths)
        system2("/usr/bin/stat", c("-f", "%Sf", shQuote(paths)), stdout = TRUE)))
      if (any(grepl("dataless", flags))) stop("Download all archived run files first: ", run)
    }
    if (!file.symlink(source, file.path(temporary, "results", run)))
      stop("This test requires permission to create directory symlinks.")
  }
  api <- new.env(parent = globalenv())
  script <- file.path(package_root, "src/postprocessing/summarize_completed_runs.R")
  sys.source(script, envir = api)
  api$summarize_completed_runs(temporary, script)
  export <- file.path(temporary, "data/simulated/full_v1/simulated_endpoints_long.csv.gz")
  read_gzip_text <- function(path) {
    con <- gzfile(path, "rt"); on.exit(close(con), add = TRUE)
    readLines(con)
  }
  baseline <- read_gzip_text(export)

  # Independently build the expected export using the exact raw-derived input.
  full <- file.path(temporary, "results/full_v1")
  frozen <- new.env(parent = globalenv())
  for (module in c("data", "simulation"))
    sys.source(file.path(full, "source_snapshot/src", paste0(module, ".R")), envir = frozen)
  cfg <- readRDS(file.path(full, "run_signature.rds"))$config
  master <- utils::read.csv(file.path(temporary, cfg$paths$master), check.names = FALSE,
    stringsAsFactors = FALSE, na.strings = c("", "NA"))
  data <- frozen$.data_transform_master(master)$primary
  specification <- readRDS(file.path(full, "simulation_spec.rds"))
  diagnostic <- utils::read.csv(file.path(full, "simulation_outcome_diagnostics.csv"))
  split <- utils::read.csv(file.path(full, "simulation_split.csv"))
  partition <- split$partition[match(data$id, split$id)]
  expected <- lapply(seq_len(nrow(diagnostic)), function(i) {
    row <- diagnostic[i, ]
    x <- frozen$simulate_survival(data, row$mechanism, specification, row$seed)$data
    data.frame(id = x$id, mechanism = row$mechanism, replicate = row$replicate,
      seed = row$seed, partition = partition, time = x$time, event = x$event,
      true_event_time = x$true_event_time, censoring_time = x$censoring_time)
  })
  expected_file <- file.path(temporary, "expected.csv")
  utils::write.csv(do.call(rbind, expected), expected_file, row.names = FALSE, na = "")
  stopifnot(identical(baseline, readLines(expected_file)))

  # Alter only the temporary processed predictor. A regression to the old CSV-
  # based generator would change endpoints or fail the event-count checks.
  processed_file <- file.path(temporary, "data/processed/analysis_cohort.csv")
  processed <- utils::read.csv(processed_file)
  processed$log_cn <- processed$log_cn + 0.125
  utils::write.csv(processed, processed_file, row.names = FALSE)
  api$summarize_completed_runs(temporary, script)
  stopifnot(identical(baseline, read_gzip_text(export)))
  audit <- utils::read.csv(file.path(temporary, "results/combined_review/integrity_audit.csv"))
  stopifnot(nrow(audit) == 153L, all(audit$passed))
  message("PASS: endpoint export matches the raw generator exactly as CSV text; ",
          "processed-CSV perturbation leaves it unchanged; 153 integrity checks pass.")
  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L) stop("Supply the complete project root as the sole argument.")
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  package_root <- dirname(dirname(normalizePath(sub("^--file=", "", file_arg[1L]))))
  test_endpoint_reconstruction(args[1L], package_root)
}
