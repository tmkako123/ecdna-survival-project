#!/usr/bin/env Rscript
# Runs existing metric, simulation and summary tests using synthetic fixtures.
# No patient dataset, saved result, forest fitting or network access is needed.
# Usage: Rscript validation/run_algorithm_unit_tests.R [--root PATH] [--report PATH]

run_algorithm_unit_tests <- function(root, report = NULL) {
  root <- normalizePath(root, mustWork = TRUE)
  required <- c("survival", "ggplot2")
  absent <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(absent)) stop("Install required R packages: ", paste(absent, collapse = ", "))
  env <- new.env(parent = globalenv())
  records <- list()
  on.exit({
    if (!is.null(report) && length(records)) {
      dir.create(dirname(report), recursive = TRUE, showWarnings = FALSE)
      utils::write.csv(do.call(rbind, records), report, row.names = FALSE)
    }
  }, add = TRUE)
  for (module in c("metrics", "simulation", "summarize")) {
    sys.source(file.path(root, "src", paste0(module, ".R")), envir = env)
    sys.source(file.path(root, "tests", paste0("test_", module, ".R")), envir = env)
    failure <- tryCatch({
      env[[paste0("run_", module, "_tests")]]()
      NULL
    }, error = function(e) e)
    records[[length(records) + 1L]] <- data.frame(
      suite = module, passed = is.null(failure),
      detail = if (is.null(failure)) "Synthetic fixtures; no patient data" else conditionMessage(failure),
      stringsAsFactors = FALSE)
    if (!is.null(failure)) stop("Unit suite failed: ", module, "; ", conditionMessage(failure))
  }
  message("PASS: 3 data-free algorithm test suites (metrics, simulation, summaries).")
  invisible(do.call(rbind, records))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) %% 2L || (length(args) &&
      any(!args[seq(1L, length(args), by = 2L)] %in% c("--root", "--report"))))
    stop("Use [--root PATH] [--report PATH].")
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  default_root <- if (length(file_arg))
    dirname(dirname(normalizePath(sub("^--file=", "", file_arg[1L])))) else getwd()
  opts <- list(root = default_root, report = NULL)
  if (length(args)) for (i in seq(1L, length(args), by = 2L))
    opts[[sub("^--", "", args[i])]] <- args[i + 1L]
  run_algorithm_unit_tests(opts$root, opts$report)
}
