# Frozen before evaluation of the expanded feature models.
extension_config <- function() {
  cfg <- project_config()
  cfg$protocol_version <- "biological-features-1.0.0-exploratory"
  cfg$seed <- 20261113L
  cfg$repeat_seeds <- c(20261113L, 20271113L, 20281113L)
  clinical <- c("age", "sex", "histology")
  cn <- c(clinical, "log_cn")
  cfg$feature_sets <- list(M1 = clinical, M2 = cn,
    M3 = c(cn, "log_cgc_oncogenes"),
    M4 = c(cn, "log_enhancer_density"),
    M5 = c(cn, "log_cgc_oncogenes", "log_enhancer_density"))
  cfg$forest$ntree <- 500L
  cfg$forest$threads <- 2L
  cfg$save_selected_models <- TRUE
  cfg$model_labels <- c(M1="Clinical", M2="Clinical + ecDNA CN",
    M3="CN + oncogene cargo", M4="CN + enhancer density",
    M5="CN + cargo + enhancers")
  cfg$comparisons <- list(c("M2","M1"),c("M3","M2"),
    c("M4","M2"),c("M5","M2"))
  cfg
}
