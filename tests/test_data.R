# Base-R tests; no testthat dependency required.
run_data_tests <- function(project_root, cfg) {
  cohort <- prepare_cohort(project_root, cfg)
  x <- cohort$primary
  stopifnot(nrow(x) == 656L, sum(x$event) == 414L,
            sum(x$event == 0) == 242L, nlevels(x$histology) == 6L,
            !anyDuplicated(x$id), all(x$time > 0), all(x$raw_cn >= 0),
            all(is.finite(x$age)), all(is.finite(x$log_cn)),
            is.factor(x$sex), is.factor(x$histology),
            isTRUE(all.equal(x$log_cn, log2(1 + x$raw_cn))),
            nrow(cohort$exclusions) == 2L,
            setequal(cohort$exclusions$reason, c("missing_age", "zero_survival_time")),
            sum(x$endpoint_discordant) == 10L,
            nrow(cohort$endpoint_discrepancies) == 10L,
            all(cohort$endpoint_discrepancies$included_primary),
            all(cohort$endpoint_discrepancies$event == 1L),
            all(cohort$endpoint_discrepancies$alternate_equals_last_followup),
            nrow(cohort$sensitivity) == 646L,
            sum(cohort$sensitivity$event) == 404L,
            all(as.matrix(cohort$audit[setdiff(names(cohort$audit), "id")])))

  # Malformed source records must fail loudly, not be silently repaired.
  example <- data.frame(icgc_donor_id = c("a", "b"),
                        donor_survival_time = c(10, 20), death_event = c(1, 0),
                        donor_age_at_diagnosis = c(50, 60), donor_sex = c("male", "female"),
                        histology_abbreviation = c("X", "X"),
                        Feature_max_max_copy_number = c(0, 4), check.names = FALSE)
  example[["_TIME_TO_EVENT"]] <- c(10, 20)
  expect_error <- function(expr) {
    failed <- inherits(try(force(expr), silent = TRUE), "try-error")
    if (!failed) stop("Expected invalid-data error was not raised.")
  }
  duplicate <- example
  duplicate$icgc_donor_id[2] <- "a"
  expect_error(.data_transform_master(duplicate))
  invalid_cn <- example
  invalid_cn$Feature_max_max_copy_number[1] <- -1
  expect_error(.data_transform_master(invalid_cn))
  invalid_event <- example
  invalid_event$death_event[1] <- 2
  expect_error(.data_transform_master(invalid_event))
  nonnumeric <- example
  nonnumeric$donor_age_at_diagnosis[1] <- "unparsed_age"
  expect_error(.data_transform_master(nonnumeric))
  stopifnot(nrow(.data_transform_master(example)$primary) == 2L,
            identical(.data_same_numeric(c(1, NA, 2), c(1, NA, NA)), c(TRUE, TRUE, FALSE)))
  invisible(TRUE)
}
