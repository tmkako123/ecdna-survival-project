# Immutable source validation and deterministic PCAWG cohort preparation.
# This module performs no imputation, outcome-driven selection or model fitting.

.data_required_columns <- function(x, required, label) {
  missing <- setdiff(required, names(x))
  if (length(missing)) stop(label, " is missing columns: ", paste(missing, collapse = ", "))
}

.data_valid_ids <- function(x, label) {
  ids <- as.character(x)
  if (anyNA(ids) || any(!nzchar(trimws(ids)))) stop(label, " contains missing donor IDs.")
  if (anyDuplicated(ids)) stop(label, " contains duplicate donor IDs; no automatic deduplication is allowed.")
  invisible(TRUE)
}

.data_numeric <- function(x, label) {
  text <- trimws(as.character(x))
  missing <- is.na(x) | text %in% c("", "NA", "NaN")
  out <- suppressWarnings(as.numeric(text))
  if (any(!missing & is.na(out))) stop(label, " contains non-numeric values.")
  out[missing] <- NA_real_
  out
}

.data_same_numeric <- function(a, b, tolerance = 1e-8) {
  both_missing <- is.na(a) & is.na(b)
  both_observed <- !is.na(a) & !is.na(b)
  equal <- both_missing
  equal[both_observed] <- abs(a[both_observed] - b[both_observed]) <= tolerance
  equal
}

.data_same_character <- function(a, b) {
  a <- as.character(a)
  b <- as.character(b)
  (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b)
}

.data_map_event <- function(x, label) {
  x <- tolower(trimws(as.character(x)))
  if (anyNA(x) || any(!x %in% c("alive", "deceased"))) {
    stop(label, " must contain only alive/deceased annotations for matched donors.")
  }
  as.integer(x == "deceased")
}

.data_transform_master <- function(master) {
  required <- c("icgc_donor_id", "donor_survival_time", "death_event",
                "donor_age_at_diagnosis", "donor_sex", "histology_abbreviation",
                "Feature_max_max_copy_number", "_TIME_TO_EVENT")
  .data_required_columns(master, required, "PCAWG master")
  .data_valid_ids(master$icgc_donor_id, "PCAWG master")
  time <- .data_numeric(master$donor_survival_time, "donor_survival_time")
  event <- .data_numeric(master$death_event, "death_event")
  age <- .data_numeric(master$donor_age_at_diagnosis, "donor_age_at_diagnosis")
  cn <- .data_numeric(master$Feature_max_max_copy_number, "Feature_max_max_copy_number")
  alternate <- .data_numeric(master[["_TIME_TO_EVENT"]], "_TIME_TO_EVENT")
  sex <- tolower(trimws(as.character(master$donor_sex)))
  histology <- trimws(as.character(master$histology_abbreviation))

  # Structural invalidity is not equivalent to a missing measurement.
  if (any(!is.na(event) & (!is.finite(event) | !event %in% c(0, 1)))) {
    stop("death_event contains an invalid event code; expected 0 or 1.")
  }
  if (any(!is.na(cn) & (!is.finite(cn) | cn < 0))) {
    stop("Copy number must be finite and nonnegative.")
  }
  if (any(!is.na(age) & (!is.finite(age) | age < 0))) {
    stop("Age must be finite and nonnegative.")
  }
  if (any(!is.na(time) & (!is.finite(time) | time < 0))) {
    stop("Survival time must be finite and nonnegative before zero-time exclusion.")
  }
  if (any(!is.na(sex) & nzchar(sex) & !sex %in% c("female", "male"))) {
    stop("Unexpected donor_sex category; update the protocol before proceeding.")
  }

  reason <- rep("", nrow(master))
  add_reason <- function(condition, label) {
    condition[is.na(condition)] <- FALSE
    reason[condition] <<- ifelse(nzchar(reason[condition]),
                                paste(reason[condition], label, sep = ";"), label)
  }
  add_reason(is.na(time), "missing_survival_time")
  add_reason(!is.na(time) & time == 0, "zero_survival_time")
  add_reason(is.na(event), "missing_event")
  add_reason(is.na(age), "missing_age")
  add_reason(is.na(cn), "missing_copy_number")
  add_reason(is.na(sex) | !nzchar(sex), "missing_sex")
  add_reason(is.na(histology) | !nzchar(histology), "missing_histology")
  included <- !nzchar(reason)
  discordant <- !is.na(time) & !is.na(alternate) &
    !.data_same_numeric(time, alternate)

  # Factors are declared from observed labels, not from outcome associations.
  # No encoding, scaling or imputation is learned globally.
  all_data <- data.frame(
    id = as.character(master$icgc_donor_id), time = time, event = as.integer(event),
    age = age, sex = factor(sex, levels = c("female", "male")),
    histology = factor(histology), log_cn = log2(1 + cn), raw_cn = cn,
    endpoint_discordant = discordant, stringsAsFactors = FALSE
  )
  primary <- all_data[included, , drop = FALSE]
  sensitivity <- primary[!primary$endpoint_discordant, , drop = FALSE]
  rownames(primary) <- rownames(sensitivity) <- NULL
  exclusions <- data.frame(id = all_data$id[!included], reason = reason[!included],
                           source_time = time[!included], source_event = event[!included],
                           stringsAsFactors = FALSE)
  endpoint_discrepancies <- data.frame(
    id = all_data$id[discordant], primary_time = time[discordant],
    alternate_time = alternate[discordant], event = event[discordant],
    included_primary = included[discordant], stringsAsFactors = FALSE
  )
  if ("donor_interval_of_last_followup" %in% names(master)) {
    followup <- .data_numeric(master$donor_interval_of_last_followup,
                             "donor_interval_of_last_followup")
    endpoint_discrepancies$last_followup_time <- followup[discordant]
    endpoint_discrepancies$alternate_equals_last_followup <-
      .data_same_numeric(alternate[discordant], followup[discordant])
  }
  endpoint_discrepancies$interpretation <- rep(
    "Source annotations disagree; retain primary endpoint and exclude donor in sensitivity analysis.",
    nrow(endpoint_discrepancies)
  )
  list(primary = primary, sensitivity = sensitivity, exclusions = exclusions,
       endpoint_discrepancies = endpoint_discrepancies, raw_n = nrow(master))
}

.data_compare_provenance <- function(master, survival_source, clinical_source) {
  .data_required_columns(survival_source,
                        c("icgc_donor_id", "donor_survival_time", "_TIME_TO_EVENT", "_EVENT"),
                        "Original survival source")
  .data_required_columns(clinical_source,
                        c("icgc_donor_id", "donor_age_at_diagnosis", "donor_sex"),
                        "Original clinical source")
  .data_valid_ids(survival_source$icgc_donor_id, "Original survival source")
  .data_valid_ids(clinical_source$icgc_donor_id, "Original clinical source")
  si <- match(master$icgc_donor_id, survival_source$icgc_donor_id)
  ci <- match(master$icgc_donor_id, clinical_source$icgc_donor_id)
  if (anyNA(si) || anyNA(ci)) stop("At least one master donor has no matched original source record.")
  snum <- function(x, label) .data_numeric(x, label)
  source_time <- snum(survival_source$donor_survival_time[si], "Original source time")
  source_alternate <- snum(survival_source[["_TIME_TO_EVENT"]][si], "Original alternate time")
  source_event <- .data_map_event(survival_source[["_EVENT"]][si], "Original _EVENT")
  result <- data.frame(
    id = as.character(master$icgc_donor_id),
    time_matches_source = .data_same_numeric(snum(master$donor_survival_time, "Master time"), source_time),
    alternate_time_matches_source = .data_same_numeric(snum(master[["_TIME_TO_EVENT"]], "Master alternate"), source_alternate),
    event_matches_source = .data_same_numeric(snum(master$death_event, "Master event"), source_event),
    age_matches_clinical = .data_same_numeric(snum(master$donor_age_at_diagnosis, "Master age"),
                                             snum(clinical_source$donor_age_at_diagnosis[ci], "Source age")),
    sex_matches_clinical = .data_same_character(tolower(trimws(master$donor_sex)),
                                                tolower(trimws(clinical_source$donor_sex[ci]))),
    stringsAsFactors = FALSE
  )
  if ("_EVENT" %in% names(master)) {
    result$alternate_event_matches_primary <-
      .data_map_event(master[["_EVENT"]], "Master _EVENT") == snum(master$death_event, "Master event")
  }
  if ("donor_survival_time" %in% names(clinical_source)) {
    result$time_matches_clinical <- .data_same_numeric(
      snum(master$donor_survival_time, "Master time"),
      snum(clinical_source$donor_survival_time[ci], "Clinical source time"))
  }
  if ("donor_vital_status" %in% names(clinical_source)) {
    result$event_matches_clinical_vital_status <- .data_same_numeric(
      snum(master$death_event, "Master event"),
      .data_map_event(clinical_source$donor_vital_status[ci], "Clinical vital status"))
  }
  if ("donor_vital_status" %in% names(survival_source)) {
    result$event_matches_survival_vital_status <- .data_same_numeric(
      snum(master$death_event, "Master event"),
      .data_map_event(survival_source$donor_vital_status[si], "Survival-source vital status"))
  }
  checks <- result[setdiff(names(result), "id")]
  if (anyNA(checks) || !all(as.matrix(checks))) {
    stop("Master/source provenance checks failed. No processed cohort has been written.")
  }
  result
}

.data_write_csv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(x, path, row.names = FALSE, na = "")
}

prepare_cohort <- function(project_root, cfg) {
  path_or <- function(name, default) {
    value <- cfg$paths[[name]]
    if (is.null(value)) value <- default
    file.path(project_root, value)
  }
  paths <- c(
    master = path_or("master", "data/raw/pcawg_ecdna_master.csv"),
    survival = path_or("survival_source", "data/raw/survival_donor.tsv"),
    clinical = path_or("clinical_source", "data/raw/pcawg_donor_clinical.tsv")
  )
  if (any(!file.exists(paths))) stop("Missing input file(s): ", paste(paths[!file.exists(paths)], collapse = ", "))
  master <- utils::read.csv(paths[["master"]], check.names = FALSE,
                           stringsAsFactors = FALSE, na.strings = c("", "NA"))
  survival_source <- utils::read.delim(paths[["survival"]], check.names = FALSE,
                                      stringsAsFactors = FALSE, na.strings = c("", "NA"))
  clinical_source <- utils::read.delim(paths[["clinical"]], check.names = FALSE,
                                      stringsAsFactors = FALSE, na.strings = c("", "NA"))
  cohort <- .data_transform_master(master)
  audit <- .data_compare_provenance(master, survival_source, clinical_source)
  observed <- c(raw_n = nrow(master), primary_n = nrow(cohort$primary),
                deaths = sum(cohort$primary$event == 1), censored = sum(cohort$primary$event == 0),
                sensitivity_n = nrow(cohort$sensitivity),
                endpoint_discordant_n = nrow(cohort$endpoint_discrepancies))
  expected <- cfg$data$expected_counts
  if (is.null(expected)) {
    expected <- c(raw_n = 658, primary_n = 656, deaths = 414, censored = 242,
                  sensitivity_n = 646, endpoint_discordant_n = 10)
  }
  expected <- unlist(expected)
  if (is.null(names(expected)) || any(!names(expected) %in% names(observed))) {
    stop("cfg$data$expected_counts must be named using supported cohort count fields.")
  }
  if (any(observed[names(expected)] != expected)) {
    stop("Frozen cohort counts changed; review raw inputs and protocol before analysis. Observed: ",
         paste(names(observed), observed, sep = "=", collapse = ", "))
  }
  counts <- data.frame(metric = names(observed), value = as.integer(observed), stringsAsFactors = FALSE)
  by_histology <- do.call(rbind, lapply(levels(cohort$primary$histology), function(h) {
    x <- cohort$primary[cohort$primary$histology == h, , drop = FALSE]
    data.frame(histology = h, n = nrow(x), deaths = sum(x$event == 1),
               censored = sum(x$event == 0), ecDNA_copy_number_positive = sum(x$raw_cn > 0),
               endpoint_discordant_n = sum(x$endpoint_discordant), stringsAsFactors = FALSE)
  }))
  dictionary <- data.frame(
    column = names(cohort$primary),
    role = c("identifier", "outcome", "outcome", "predictor", "predictor", "predictor", "predictor", "QC only", "QC only"),
    description = c("Original PCAWG donor ID; never a model predictor",
                    "donor_survival_time; source-reported units; original time-unit dictionary not independently verified",
                    "death_event: 1 death, 0 right censored",
                    "Age at diagnosis in years; no global imputation",
                    "Reported donor sex, factor with female/male levels",
                    "Cancer histology, categorical factor",
                    "log2(1 + maximum ecDNA copy number); fixed deterministic transform",
                    "Untransformed maximum ecDNA copy number; not included alongside log_cn",
                    "TRUE if observed primary and alternative endpoint times differ"),
    stringsAsFactors = FALSE
  )
  # Write only after all validation passes; source files are never changed.
  .data_write_csv(cohort$primary, file.path(project_root, "data/processed/analysis_cohort.csv"))
  .data_write_csv(cohort$sensitivity, file.path(project_root, "data/processed/endpoint_sensitivity_cohort.csv"))
  .data_write_csv(dictionary, file.path(project_root, "data/processed/data_dictionary.csv"))
  qc <- file.path(project_root, "results/data_qc")
  .data_write_csv(cohort$exclusions, file.path(qc, "exclusions.csv"))
  .data_write_csv(cohort$endpoint_discrepancies, file.path(qc, "endpoint_discrepancies.csv"))
  .data_write_csv(audit, file.path(qc, "source_provenance_checks.csv"))
  .data_write_csv(counts, file.path(qc, "cohort_counts.csv"))
  .data_write_csv(by_histology, file.path(qc, "cohort_by_histology.csv"))
  c(cohort, list(audit = audit, counts = counts, by_histology = by_histology))
}
