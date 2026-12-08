# Infrastructure and explicit RSF fitting/prediction. No input file is modified.
write_csv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(x, path, row.names = FALSE, na = "")
}

check_environment <- function() {
  packages <- c("randomForestSRC", "survival", "jsonlite", "ggplot2")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install these R packages before running: ",
                            paste(missing, collapse = ", "))
  data.frame(package = packages,
    version = vapply(packages, function(p) as.character(packageVersion(p)), character(1)),
    R_version = R.version.string)
}

make_folds <- function(data, k, seed) {
  stopifnot(k >= 2L, nrow(data) >= k, !anyDuplicated(data$id))
  set.seed(seed)
  strata <- interaction(data$histology, data$event, drop = TRUE)
  folds <- integer(nrow(data))
  # A running offset prevents every small stratum from starting in fold 1.
  offset <- 0L
  for (s in levels(strata)) {
    idx <- which(strata == s)
    idx <- idx[sample.int(length(idx))]
    assigned <- ((seq_along(idx) - 1L + offset) %% k) + 1L
    folds[idx] <- assigned
    offset <- (offset + length(idx)) %% k
  }
  stopifnot(all(tabulate(folds, nbins = k) > 0L))
  for (f in seq_len(k)) {
    if (!any(data$event[folds == f] == 1L) || !any(data$event[folds != f] == 1L))
      stop("A split has no events; change the prespecified fold design.")
  }
  folds
}

simulation_split <- function(data, fraction, seed) {
  # Only observed covariates, not real or synthetic outcomes, define this split.
  set.seed(seed)
  strata <- interaction(data$histology, data$raw_cn > 0, drop = TRUE)
  train <- unlist(lapply(split(seq_len(nrow(data)), strata), function(idx) {
    n <- length(idx)
    if (n < 2L) return(idx)
    idx[sample.int(n, size = max(1L, min(n - 1L, floor(n * fraction))))]
  }), use.names = FALSE)
  sort(train)
}

parameter_grid <- function(p, cfg, smoke = FALSE) {
  if (smoke) return(data.frame(config_id = c("smoke_small", "smoke_large"),
    nodesize = c(5L, 20L), mtry = c(1L, p), nsplit = c(1L, 10L)))
  m <- ifelse(cfg$forest$mtry == "all", p, suppressWarnings(as.integer(cfg$forest$mtry)))
  g <- expand.grid(nodesize = cfg$forest$nodesize, mtry = unique(m),
    nsplit = cfg$forest$nsplit, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  stopifnot(all(g$mtry >= 1L & g$mtry <= p))
  g$config_id <- sprintf("node%d_mtry%d_split%d", g$nodesize, g$mtry, g$nsplit)
  g[, c("config_id", "nodesize", "mtry", "nsplit")]
}

fit_rsf <- function(train, predictors, parameters, cfg, seed) {
  fields <- c("time", "event", predictors)
  if (anyNA(train[, fields, drop = FALSE])) stop("Missing model input; no implicit imputation allowed.")
  if (!all(c("age", "sex", "histology") %in% predictors)) stop("Unexpected feature specification.")
  options(rf.cores = as.integer(cfg$forest$threads))
  set.seed(seed)
  # randomForestSRC parses the literal response name and requires Surv(),
  # not survival::Surv(), in the formula. Bind it locally without attaching packages.
  Surv <- survival::Surv
  formula <- stats::as.formula(paste("Surv(time, event) ~",
                                     paste(predictors, collapse = " + ")), env = environment())
  elapsed <- system.time(model <- randomForestSRC::rfsrc(
    formula = formula, data = train[, fields, drop = FALSE],
    ntree = as.integer(cfg$forest$ntree), mtry = as.integer(parameters$mtry),
    nodesize = as.integer(parameters$nodesize), nsplit = as.integer(parameters$nsplit),
    splitrule = cfg$forest$splitrule, bootstrap = "by.root", samptype = "swor",
    sampsize = floor(nrow(train) * cfg$forest$sample_fraction),
    importance = "none", na.action = "na.omit", ntime = 0,
    forest = TRUE, seed = -as.integer(seed), do.trace = FALSE
  ))[["elapsed"]]
  if (model$n != nrow(train)) stop("The forest silently dropped observations.")
  list(model = model, predictors = predictors, seconds = unname(elapsed), seed = seed)
}

step_survival <- function(surv, source_times, times) {
  surv <- as.matrix(surv)
  if (ncol(surv) != length(source_times)) stop("Forest survival-time dimensions differ.")
  ix <- findInterval(times, source_times)
  out <- matrix(1, nrow = nrow(surv), ncol = length(times))
  ok <- ix > 0L
  out[, ok] <- surv[, ix[ok], drop = FALSE]
  out
}

predict_rsf <- function(fit, newdata, times) {
  # Deliberately supply predictors only. Test outcomes never enter prediction.
  pred <- predict(fit$model, newdata = newdata[, fit$predictors, drop = FALSE],
                  outcome = "train", importance = "none", seed = -fit$seed)
  survival <- step_survival(pred$survival, pred$time.interest, times)
  risk <- as.numeric(pred$predicted)
  if (length(risk) != nrow(newdata) || any(!is.finite(risk))) stop("Invalid risk prediction.")
  if (any(!is.finite(survival)) || any(survival < -1e-8 | survival > 1 + 1e-8))
    stop("Invalid survival prediction.")
  if (any(apply(survival, 1, function(s) any(diff(s) > 1e-8))))
    stop("Survival predictions are not non-increasing.")
  list(risk = risk, survival = survival)
}

measure_fit <- function(fit, train, test, grid, cfg) {
  p <- predict_rsf(fit, test, grid$times)
  metrics <- evaluate_predictions(train, test, p$risk, p$survival,
    grid$times, grid$tau, min_g = cfg$evaluation$min_censor_survival)
  list(metrics = metrics, prediction = p)
}

checkpoint <- function(path, expression) {
  if (file.exists(path)) return(readRDS(path))
  value <- force(expression)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary <- paste0(path, ".partial")
  saveRDS(value, temporary)
  if (!file.rename(temporary, path)) stop("Cannot finalize checkpoint: ", path)
  value
}

analysis_source_files <- function(root) {
  sort(c(list.files(file.path(root, "src"), pattern = "[.]R$", full.names = TRUE),
         list.files(file.path(root, "tests"), pattern = "[.]R$", full.names = TRUE),
         file.path(root, "config", "analysis_config.R")))
}

initialize_run <- function(root, run_id, cfg, mode, data) {
  if (!grepl("^[A-Za-z0-9_-]+$", run_id)) stop("Use letters, numbers, underscores or hyphens for run-id.")
  out <- file.path(root, "results", run_id)
  if (dir.exists(out) && length(list.files(out, all.files = TRUE, no.. = TRUE)) &&
      !file.exists(file.path(out, "run_signature.rds")))
    stop("Nonempty run directory has no provenance signature. Use a new --run-id.")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  input_files <- file.path(root, unlist(cfg$paths))
  code_files <- analysis_source_files(root)
  signature <- list(config = cfg, mode = mode, ids = data$id,
    input_md5 = unname(tools::md5sum(input_files)),
    code_md5 = unname(tools::md5sum(code_files)), environment = check_environment())
  sigfile <- file.path(out, "run_signature.rds")
  if (file.exists(sigfile) && !identical(readRDS(sigfile), signature))
    stop("This run-id belongs to different data, code, settings or package versions. Use a NEW --run-id.")
  saveRDS(signature, sigfile)
  # Keep the actual code with each run, not only hashes of later-editable files.
  for (f in code_files) {
    relative <- sub(paste0(root, "/"), "", f, fixed = TRUE)
    snapshot <- file.path(out, "source_snapshot", relative)
    dir.create(dirname(snapshot), recursive = TRUE, showWarnings = FALSE)
    if (!file.copy(f, snapshot, overwrite = TRUE)) stop("Cannot save code snapshot: ", f)
  }
  jsonlite::write_json(cfg, file.path(out, "resolved_config.json"), pretty = TRUE, auto_unbox = TRUE)
  writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
  write_csv(signature$environment, file.path(out, "package_versions.csv"))
  write_csv(data.frame(path = sub(paste0(root, "/"), "", c(input_files, code_files), fixed = TRUE),
    md5 = unname(tools::md5sum(c(input_files, code_files)))), file.path(out, "run_files_md5.csv"))
  out
}
