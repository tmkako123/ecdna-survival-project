# All input/output paths are relative to the project folder.
# Changing this file creates a new analysis specification; use a new --run-id.
project_config <- function() {
  list(
    protocol_version = "1.0.0",
    seed = 20261103L,
    paths = list(master = "data/raw/pcawg_ecdna_master.csv",
                 survival_source = "data/raw/survival_donor.tsv",
                 clinical_source = "data/raw/pcawg_donor_clinical.tsv"),
    data = list(expected_counts = list(raw_n = 658L, primary_n = 656L,
      deaths = 414L, censored = 242L, sensitivity_n = 646L,
      endpoint_discordant_n = 10L)),
    feature_sets = list(clinical = c("age", "sex", "histology"),
      clinical_ecdna = c("age", "sex", "histology", "log_cn")),
    forest = list(ntree = 500L, threads = 2L, sample_fraction = 0.632,
      nodesize = c(5L, 20L, 60L), mtry = c("1", "2", "all"),
      nsplit = c(1L, 10L), splitrule = "logrank"),
    cv = list(outer_folds = 5L, inner_folds = 3L),
    evaluation = list(event_quantile = 0.8, min_censor_survival = 0.1,
      grid_points = 50L, time_units = "source-reported time units"),
    pilot = list(trees = c(100L, 500L, 1000L), seeds = c(5101L, 5102L, 5103L),
      survival_rmse_tolerance = 0.015),
    simulation = list(mechanisms = c("null", "smooth", "context"),
      replicates = 20L, shape = 1.3, scale = 1000,
      target_censoring = 0.37, smooth_log_hr = log(1.6),
      context_log_hr = log(2), context_histology = "Skin-Melanoma",
      calibration_n = 50000L, calibration_seed = 76231L,
      train_fraction = 0.7),
    # Excluding the ten discordant endpoint annotations repeats nested CV.
    # Run separately with --mode sensitivity; do not silently redefine primary data.
    save_selected_models = TRUE
  )
}
