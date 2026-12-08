# ============================================================
# Apply histology/cancer-type eligibility filters
#
# Input:
#   master_rsf_dataset_with_Feature_max_max_copy_number.csv
#
# The ONLY eligibility cutoffs are:
#   ecDNA_positive_n >= 10
#   ecDNA_positive_rate >= 0.10
#
# No CN > 5 filter is applied.
#
# Outputs:
#   master_rsf_dataset_histology_filtered_top10_only.csv
#   histology_eligibility_summary_top10_only.csv
# ============================================================

library(data.table)

# ------------------------------------------------------------
# 1. Load data
# ------------------------------------------------------------

dat <- fread(
  "master_rsf_dataset_with_Feature_max_max_copy_number.csv"
)

required_columns <- c(
  "histology_abbreviation",
  "ecDNA_status"
)

missing_columns <- setdiff(required_columns, names(dat))

if (length(missing_columns) > 0) {
  stop(
    "Missing required columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

# ------------------------------------------------------------
# 2. Convert ecDNA status to 0/1
# ------------------------------------------------------------

status_char <- trimws(
  tolower(as.character(dat$ecDNA_status))
)

dat[, ecDNA_positive := NA_integer_]

dat[
  status_char %in% c(
    "1",
    "true",
    "t",
    "yes",
    "y",
    "positive",
    "ecdna-positive",
    "ecdna_positive"
  ),
  ecDNA_positive := 1L
]

dat[
  status_char %in% c(
    "0",
    "false",
    "f",
    "no",
    "n",
    "negative",
    "ecdna-negative",
    "ecdna_negative"
  ),
  ecDNA_positive := 0L
]

status_numeric <- suppressWarnings(
  as.numeric(status_char)
)

dat[
  is.na(ecDNA_positive) &
    status_numeric %in% c(0, 1),
  ecDNA_positive := as.integer(status_numeric)
]

if (any(is.na(dat$ecDNA_positive))) {
  bad_values <- unique(
    dat$ecDNA_status[is.na(dat$ecDNA_positive)]
  )
  
  stop(
    "Unrecognized ecDNA_status values: ",
    paste(bad_values, collapse = ", ")
  )
}

# ------------------------------------------------------------
# 3. Clean histology labels
# ------------------------------------------------------------

dat[, histology_abbreviation := trimws(
  as.character(histology_abbreviation)
)]

dat <- dat[
  !is.na(histology_abbreviation) &
    histology_abbreviation != ""
]

# ------------------------------------------------------------
# 4. Calculate histology-level eligibility
# ------------------------------------------------------------

histology_summary <- dat[
  ,
  .(
    total_n = .N,
    ecDNA_positive_n = sum(ecDNA_positive == 1L),
    ecDNA_positive_rate = mean(ecDNA_positive == 1L)
  ),
  by = histology_abbreviation
]

histology_summary[
  ,
  eligible := (
    ecDNA_positive_n >= 10 &
      ecDNA_positive_rate >= 0.10
  )
]

setorder(
  histology_summary,
  -eligible,
  -ecDNA_positive_n,
  -ecDNA_positive_rate,
  histology_abbreviation
)

# ------------------------------------------------------------
# 5. Keep only eligible histologies
# ------------------------------------------------------------

eligible_histologies <- histology_summary[
  eligible == TRUE,
  histology_abbreviation
]

filtered_dat <- dat[
  histology_abbreviation %in% eligible_histologies
]

# Remove helper column before saving.
filtered_dat[, ecDNA_positive := NULL]

# ------------------------------------------------------------
# 6. Save outputs
# ------------------------------------------------------------

fwrite(
  filtered_dat,
  "master_rsf_dataset_histology_filtered_top10_only.csv"
)

fwrite(
  histology_summary,
  "histology_eligibility_summary_top10_only.csv"
)

# ------------------------------------------------------------
# 7. Report results
# ------------------------------------------------------------

cat("\nInput patients:", nrow(dat), "\n")
cat("Filtered patients:", nrow(filtered_dat), "\n")
cat("Eligible histologies:", length(eligible_histologies), "\n\n")

cat("Eligible histologies:\n")
print(
  histology_summary[
    eligible == TRUE,
    .(
      histology_abbreviation,
      total_n,
      ecDNA_positive_n,
      ecDNA_positive_rate
    )
  ]
)

cat("\necDNA status counts after filtering:\n")
print(
  table(
    filtered_dat$ecDNA_status,
    useNA = "ifany"
  )
)

cat("\nSaved:\n")
cat("master_rsf_dataset_histology_filtered_top10_only.csv\n")
cat("histology_eligibility_summary_top10_only.csv\n")