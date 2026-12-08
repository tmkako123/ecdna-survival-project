# One-time import audit. Absolute source locations are provenance only;
# analysis execution depends only on the copied, project-relative files.
record_imports <- function(root = getwd()) {
  base <- "/Users/twilightsparkle/Desktop/project_ecDNA/Project_PCAWG"
  files <- data.frame(
    local_file = c("data/raw/pcawg_ecdna_master.csv", "data/raw/survival_donor.tsv",
      "data/raw/pcawg_donor_clinical.tsv",
      "data/provenance/reference_code/pan_cancer_rsf_enhancer_density.R",
      "data/provenance/reference_code/rsf_three_model_antioverfitting_grid.R"),
    original_file = file.path(base, c(
      "random_survival_forest/rsf_100seeds_with_enhancer_density/master_rsf_dataset_feature_max_max_filtered_top10_only_with_enhancers.csv",
      "src_file/survival_donor", "src_file/pcawg_donor_clinical_August2016_v9",
      "random_survival_forest/rsf_100seeds_with_enhancer_density/pan_cancer_rsf_enhancer_density.R",
      "random_survival_forest/rsf_model_overfitting_diagnostic_pancancer/rsf_three_model_antioverfitting_grid.R")),
    role = c("Frozen predictor/outcome master", "Original survival annotation for audit",
      "Original clinical annotation for audit", "Historical code, not executed",
      "Historical code, not executed"))
  files$local_md5 <- unname(tools::md5sum(file.path(root, files$local_file)))
  files$original_md5 <- unname(tools::md5sum(files$original_file))
  files$identical_copy <- files$local_md5 == files$original_md5
  stopifnot(all(files$identical_copy), !anyNA(files$identical_copy))
  files$bytes <- file.info(file.path(root, files$local_file))$size
  files$imported_utc <- format(Sys.time(), tz = "UTC", usetz = TRUE)
  write.csv(files, file.path(root, "data/provenance/source_manifest.csv"), row.names = FALSE)
  invisible(files)
}
