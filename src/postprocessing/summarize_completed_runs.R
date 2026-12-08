#!/usr/bin/env Rscript
# Supplemental summaries only. Never fits models or changes original run outputs.
# Usage: Rscript summarize_completed_runs.R /absolute/path/to/Project_2_2026

review_mean <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
review_min <- function(x) if (any(is.finite(x))) min(x[is.finite(x)]) else NA_real_
review_max <- function(x) if (any(is.finite(x))) max(x[is.finite(x)]) else NA_real_
review_groups <- function(d, keys, fun) {
  groups <- split(seq_len(nrow(d)), interaction(d[keys], drop = TRUE, lex.order = TRUE))
  out <- lapply(groups, function(i) cbind(d[i[1], keys, drop = FALSE], fun(d[i, , drop = FALSE])))
  ans <- do.call(rbind, out); rownames(ans) <- NULL; ans
}
review_mc <- function(x) {
  x <- x[is.finite(x)]; n <- length(x)
  avg <- if (n) mean(x) else NA_real_
  se <- if (n >= 2L) stats::sd(x) / sqrt(n) else NA_real_
  half <- if (n >= 2L) stats::qt(.975, n - 1L) * se else NA_real_
  data.frame(n_replicates = n, mean_delta = avg,
             mc_ci95_lower = avg - half, mc_ci95_upper = avg + half,
             min_delta = review_min(x), max_delta = review_max(x),
             n_positive = sum(x > 0), n_negative = sum(x < 0), n_zero = sum(x == 0))
}

summarize_completed_runs <- function(root, script_file = NULL) {
  root <- normalizePath(root, mustWork = TRUE)
  stopifnot(requireNamespace("ggplot2", quietly = TRUE), requireNamespace("jsonlite", quietly = TRUE))
  input_paths <- character()
  register <- function(path) {
    path <- normalizePath(path, mustWork = TRUE)
    input_paths <<- unique(c(input_paths, path)); path
  }
  read_csv <- function(path) utils::read.csv(register(path), stringsAsFactors = FALSE, check.names = FALSE)
  read_json <- function(path) jsonlite::read_json(register(path), simplifyVector = TRUE)
  runs <- c(primary = "full_v1", sensitivity = "sensitivity_v1")
  for (name in names(runs)) {
    status <- read_json(file.path(root, "results", runs[[name]], "run_status.json"))
    if (!identical(status$status, "complete")) stop(runs[[name]], " is not complete; no summaries written.")
  }
  out <- file.path(root, "results", "combined_review")
  fig <- file.path(root, "figures", "combined_review")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  dir.create(fig, recursive = TRUE, showWarnings = FALSE)
  save_csv <- function(d, name) utils::write.csv(d, file.path(out, name), row.names = FALSE, na = "")
  audit <- list(); ai <- 0L
  check <- function(run, test, passed, observed, expected, note = "") {
    ai <<- ai + 1L
    audit[[ai]] <<- data.frame(run, test, passed = isTRUE(passed),
      observed = as.character(observed), expected = as.character(expected), note)
  }
  cohorts <- list(primary = read_csv(file.path(root, "data/processed/analysis_cohort.csv")),
    sensitivity = read_csv(file.path(root, "data/processed/endpoint_sensitivity_cohort.csv")))
  tables <- list()
  files <- c(outer = "real_outer_metrics.csv", inner = "real_inner_scores.csv",
    common = "real_outer_common_horizon_metrics.csv",
    within_common = "real_within_histology_common_horizon_metrics.csv",
    within = "real_within_histology_metrics.csv", folds = "outer_fold_assignments.csv")
  for (run in names(runs)) {
    path <- file.path(root, "results", runs[[run]])
    d <- lapply(files, function(f) read_csv(file.path(path, f)))
    cohort <- cohorts[[run]]
    for (name in names(d)) d[[name]]$analysis <- run
    check(run, "inner_fit_rows", nrow(d$inner) == 540L, nrow(d$inner), 540L)
    check(run, "outer_fit_rows", nrow(d$outer) == 10L, nrow(d$outer), 10L)
    check(run, "common_horizon_rows", nrow(d$common) == 10L, nrow(d$common), 10L)
    check(run, "within_histology_rows", nrow(d$within_common) == 60L, nrow(d$within_common), 60L)
    check(run, "unique_inner_keys", !anyDuplicated(d$inner[c("feature_set","outer_fold","inner_fold","config_id")]),
      nrow(unique(d$inner[c("feature_set","outer_fold","inner_fold","config_id")])), 540L)
    check(run, "unique_outer_keys", !anyDuplicated(d$outer[c("feature_set","outer_fold")]),
      nrow(unique(d$outer[c("feature_set","outer_fold")])), 10L)
    grid_counts <- table(d$inner$feature_set, d$inner$outer_fold, d$inner$inner_fold)
    check(run, "inner_grid_complete", all(grid_counts == 18L), paste(range(grid_counts), collapse = ":"), "18 per group")
    checkpoints <- list.files(file.path(path, "checkpoints"))
    check(run, "inner_checkpoints", sum(grepl("^inner_.*[.]rds$", checkpoints)) == 540L,
      sum(grepl("^inner_.*[.]rds$", checkpoints)), 540L)
    check(run, "outer_checkpoints", sum(grepl("^outer_.*[.]rds$", checkpoints)) == 10L,
      sum(grepl("^outer_.*[.]rds$", checkpoints)), 10L)
    check(run, "fold_ids_cover_cohort_once", !anyDuplicated(d$folds$id) && setequal(d$folds$id, cohort$id),
      length(unique(d$folds$id)), nrow(cohort))
    check(run, "five_outer_folds", setequal(d$folds$outer_fold, 1:5),
      paste(sort(unique(d$folds$outer_fold)), collapse = ","), "1,2,3,4,5")
    for (set in c("clinical", "clinical_ecdna")) {
      all_ids <- character()
      for (f in 1:5) {
        p <- read_csv(file.path(path, "predictions", sprintf("outer_%02d_%s.csv", f, set)))
        expected_ids <- d$folds$id[d$folds$outer_fold == f]
        check(run, paste0("prediction_ids_", set, "_fold", f),
          !anyDuplicated(p$id) && setequal(p$id, expected_ids), nrow(p), length(expected_ids))
        match_index <- match(p$id, cohort$id)
        check(run, paste0("prediction_outcomes_", set, "_fold", f),
          !anyNA(match_index) && all(p$time == cohort$time[match_index]) && all(p$event == cohort$event[match_index]),
          "matched by donor ID", "same time/event as frozen cohort")
        all_ids <- c(all_ids, p$id)
      }
      check(run, paste0("once_per_model_", set),
        !anyDuplicated(all_ids) && setequal(all_ids, cohort$id), length(all_ids), nrow(cohort))
    }
    for (table in c("outer", "inner", "common")) {
      metrics <- c("uno_c", "ibs", "tau", "weighted_pairs")
      nonfinite <- sum(!is.finite(as.matrix(d[[table]][metrics])))
      check(run, paste0(table, "_finite_metrics"), nonfinite == 0L, nonfinite, 0L)
    }
    for (table in c("within", "within_common")) {
      x <- d[[table]]
      bad <- !is.finite(x$uno_c) & !x$status %in% c("no_comparable_pairs", "no_training_events", "empty_test_set")
      check(run, paste0(table, "_explained_missing_concordance"), !any(bad), sum(bad), 0L,
        paste("Undefined C values:", sum(!is.finite(x$uno_c))))
    }
    for (f in 1:5) {
      tau <- c(d$common$tau[d$common$outer_fold == f], d$within_common$tau[d$within_common$outer_fold == f])
      check(run, paste0("common_tau_fold", f), all(is.finite(tau)) && diff(range(tau)) < 1e-8,
        paste(range(tau), collapse = ":"), "identical across models and histologies")
    }
    tables[[run]] <- d
  }
  sim <- read_csv(file.path(root, "results/full_v1/simulation_metrics.csv"))
  check("simulation", "total_fit_rows", nrow(sim) == 1140L, nrow(sim), 1140L)
  check("simulation", "unique_fit_keys", !anyDuplicated(sim[c("mechanism","replicate","config_id")]),
    nrow(unique(sim[c("mechanism","replicate","config_id")])), 1140L)
  sim_counts <- table(sim$mechanism, sim$replicate)
  check("simulation", "mechanism_replicate_grid", identical(dim(sim_counts), c(3L,20L)) && all(sim_counts == 19L),
    paste(dim(sim_counts), paste(range(sim_counts), collapse = ":"), collapse = ";"), "3 x 20; 19 each")
  check("simulation", "mechanism_labels", setequal(sim$mechanism,c("null","smooth","context")),
    paste(sort(unique(sim$mechanism)),collapse=","), "context,null,smooth")
  check("simulation", "replicate_labels", setequal(sim$replicate,1:20), paste(range(sim$replicate),collapse=":"), "1:20")
  sim_bad <- sum(!is.finite(as.matrix(sim[c("uno_c","ibs","oracle_ise","tau","fit_seconds")])) )
  check("simulation", "finite_metrics", sim_bad == 0L, sim_bad, 0L)
  expected_grid <- expand.grid(nodesize=c(5L,20L,60L),mtry=c(1L,2L,4L),nsplit=c(1L,10L))
  key <- function(x) paste(x$nodesize,x$mtry,x$nsplit,sep=":")
  for (group in split(sim, interaction(sim$mechanism,sim$replicate,drop=TRUE))) {
    full <- group[group$feature_set == "clinical_ecdna",]
    ref <- group[group$feature_set == "clinical_reference",]
    check("simulation", paste0("grid_",group$mechanism[1],"_",group$replicate[1]),
      nrow(full)==18L && setequal(key(full),key(expected_grid)) && nrow(ref)==1L &&
        ref$nodesize==20L && ref$mtry==3L && ref$nsplit==10L,
      nrow(group), "18 full + one fixed clinical reference")
  }
  n_sim_checkpoints <- length(list.files(file.path(root,"results/full_v1/checkpoints"), pattern="^sim_.*[.]rds$"))
  check("simulation","simulation_checkpoints",n_sim_checkpoints==1140L,n_sim_checkpoints,1140L)
  audit <- do.call(rbind,audit); save_csv(audit,"integrity_audit.csv")
  if (!all(audit$passed)) stop("Integrity checks failed; see results/combined_review/integrity_audit.csv")

  runtime_parts <- list(
    primary_inner = tables$primary$inner$fit_seconds,
    primary_outer = tables$primary$outer$fit_seconds,
    simulations = sim$fit_seconds,
    sensitivity_inner = tables$sensitivity$inner$fit_seconds,
    sensitivity_outer = tables$sensitivity$outer$fit_seconds)
  runtime_inventory <- do.call(rbind,lapply(names(runtime_parts),function(stage){
    x<-runtime_parts[[stage]]
    data.frame(stage=stage,n_fits=length(x),sum_fit_seconds=sum(x),
      mean_fit_seconds=mean(x),min_fit_seconds=min(x),max_fit_seconds=max(x))
  }))
  all_fit_times<-unlist(runtime_parts,use.names=FALSE)
  runtime_inventory<-rbind(runtime_inventory,data.frame(stage="total",n_fits=length(all_fit_times),
    sum_fit_seconds=sum(all_fit_times),mean_fit_seconds=mean(all_fit_times),
    min_fit_seconds=min(all_fit_times),max_fit_seconds=max(all_fit_times)))
  runtime_inventory$sum_fit_minutes<-runtime_inventory$sum_fit_seconds/60
  runtime_inventory$definition<-"Sum of per-forest elapsed fitting times; not CPU time or end-to-end wall-clock duration. Excludes preprocessing, prediction, evaluation, plots, IO and tests."
  save_csv(runtime_inventory,"runtime_inventory.csv")
  pipeline_hashes<-do.call(rbind,lapply(names(runs),function(run){
    x<-read_csv(file.path(root,"results",runs[[run]],"run_files_md5.csv"))
    x$analysis<-run;x$run_id<-runs[[run]];x
  }))
  save_csv(pipeline_hashes,"pipeline_recorded_input_code_hashes.csv")

  outer <- do.call(rbind,lapply(tables,`[[`,"outer")); rownames(outer)<-NULL
  summary <- review_groups(outer,c("analysis","feature_set"),function(x) data.frame(
    n_folds=nrow(x), n_patients=sum(x$n_test), n_events=sum(x$n_events),
    mean_uno_c=review_mean(x$uno_c),min_uno_c=review_min(x$uno_c),max_uno_c=review_max(x$uno_c),
    mean_ibs=review_mean(x$ibs), min_ibs=review_min(x$ibs),max_ibs=review_max(x$ibs),
    mean_apparent_uno_c=review_mean(x$apparent_uno_c),mean_optimism_gap=review_mean(x$optimism_gap),
    min_tau=review_min(x$tau),max_tau=review_max(x$tau),
    interpretation="Descriptive unweighted mean of outer folds; folds are not independent cohorts."))
  save_csv(summary,"heldout_performance_summary.csv")
  paired <- merge(outer[outer$feature_set=="clinical",],outer[outer$feature_set=="clinical_ecdna",],
    by=c("analysis","outer_fold"),suffixes=c("_clinical","_ecdna"))
  stopifnot(nrow(paired)==10L,all(abs(paired$tau_clinical-paired$tau_ecdna)<1e-8))
  paired$delta_uno_c<-paired$uno_c_ecdna-paired$uno_c_clinical
  paired$delta_ibs<-paired$ibs_ecdna-paired$ibs_clinical
  paired$interpretation<-"ecDNA minus clinical. Positive C and negative IBS favor ecDNA. No paired comparison across primary/sensitivity cohorts."
  save_csv(paired,"paired_model_differences.csv")
  deltas<-review_groups(paired,"analysis",function(x) data.frame(n_folds=nrow(x),
    mean_delta_uno_c=mean(x$delta_uno_c),min_delta_uno_c=min(x$delta_uno_c),max_delta_uno_c=max(x$delta_uno_c),
    n_c_improved=sum(x$delta_uno_c>0),n_c_worse=sum(x$delta_uno_c<0),n_c_tied=sum(x$delta_uno_c==0),
    mean_delta_ibs=mean(x$delta_ibs),min_delta_ibs=min(x$delta_ibs),max_delta_ibs=max(x$delta_ibs),
    n_ibs_improved=sum(x$delta_ibs<0),n_ibs_worse=sum(x$delta_ibs>0),n_ibs_tied=sum(x$delta_ibs==0)))
  save_csv(deltas,"added_value_summary.csv")

  common<-do.call(rbind,lapply(tables,`[[`,"common"))
  within<-do.call(rbind,lapply(tables,`[[`,"within_common"))
  stratified<-review_groups(within,c("analysis","feature_set","outer_fold"),function(x){
    valid<-is.finite(x$uno_c)&is.finite(x$weighted_pairs)&x$weighted_pairs>0
    denominator<-sum(x$weighted_pairs[valid]); all_weights<-sum(x$weighted_pairs[is.finite(x$weighted_pairs)])
    data.frame(stratified_within_c=if(denominator>0) sum(x$uno_c[valid]*x$weighted_pairs[valid])/denominator else NA_real_,
      n_histologies=nrow(x),n_histologies_with_pairs=sum(valid),n_histologies_undefined=sum(!valid),
      included_weighted_pairs=denominator,all_recorded_weighted_pairs=all_weights,
      included_unweighted_pairs=sum(x$comparable_pairs[valid]),all_recorded_unweighted_pairs=sum(x$comparable_pairs),
      recorded_pair_weight_coverage=if(all_weights>0)denominator/all_weights else NA_real_,
      tau=unique(x$tau), interpretation="Within-histology C combines subgroup numerators/denominators using recorded histology-specific IPCW weights. Its pair population differs from pooled C.")
  })
  pooled<-common[,c("analysis","feature_set","outer_fold","uno_c","weighted_pairs","comparable_pairs","tau")]
  names(pooled)[4:7]<-c("pooled_uno_c","pooled_weighted_pairs","pooled_comparable_pairs","pooled_tau")
  comparison<-merge(stratified,pooled,by=c("analysis","feature_set","outer_fold"))
  stopifnot(all(abs(comparison$tau-comparison$pooled_tau)<1e-8))
  comparison$pooled_minus_within_c<-comparison$pooled_uno_c-comparison$stratified_within_c
  comparison$within_fraction_of_pooled_unweighted_pairs<-ifelse(comparison$pooled_comparable_pairs>0,
    comparison$included_unweighted_pairs/comparison$pooled_comparable_pairs,NA_real_)
  save_csv(comparison,"common_horizon_pooled_vs_within.csv")
  common_summary<-review_groups(comparison,c("analysis","feature_set"),function(x) data.frame(
    n_folds=nrow(x),n_defined_within=sum(is.finite(x$stratified_within_c)),
    mean_pooled_c=review_mean(x$pooled_uno_c),mean_stratified_within_c=review_mean(x$stratified_within_c),
    mean_pooled_minus_within=review_mean(x$pooled_minus_within_c),
    min_tau=min(x$tau),max_tau=max(x$tau),min_pair_weight_coverage=review_min(x$recorded_pair_weight_coverage),
    mean_within_fraction_of_pooled_unweighted_pairs=review_mean(x$within_fraction_of_pooled_unweighted_pairs)))
  save_csv(common_summary,"common_horizon_summary.csv")
  histology_summary<-review_groups(within,c("analysis","feature_set","histology"),function(x)data.frame(
    n_patients=sum(x$n_test),n_events=sum(x$n_events),n_folds=nrow(x),n_defined_c=sum(is.finite(x$uno_c)),
    mean_uno_c=review_mean(x$uno_c),min_uno_c=review_min(x$uno_c),max_uno_c=review_max(x$uno_c),
    mean_ibs=review_mean(x$ibs),total_comparable_pairs=sum(x$comparable_pairs),
    min_tau=min(x$tau),max_tau=max(x$tau)))
  save_csv(histology_summary,"histology_common_horizon_summary.csv")
  selected<-review_groups(outer,c("analysis","feature_set","nodesize","mtry","nsplit"),function(x)data.frame(n_selected=nrow(x)))
  save_csv(selected,"selected_parameter_frequencies.csv")
  save_csv(outer[,c("analysis","feature_set","outer_fold","apparent_uno_c","uno_c","optimism_gap")],"training_optimism_by_fold.csv")
  inner<-do.call(rbind,lapply(tables,`[[`,"inner"))
  inner_summary<-review_groups(inner,c("analysis","feature_set","nodesize","mtry","nsplit"),function(x)data.frame(
    n_inner_fits=nrow(x),mean_uno_c=mean(x$uno_c),mean_ibs=mean(x$ibs),mean_fit_seconds=mean(x$fit_seconds),
    interpretation="Inner tuning performance, not final held-out performance."))
  save_csv(inner_summary,"inner_grid_means.csv")

  full<-sim[sim$feature_set=="clinical_ecdna"&sim$nodesize==20L&sim$mtry==4L&sim$nsplit==10L,]
  ref<-sim[sim$feature_set=="clinical_reference"&sim$nodesize==20L&sim$mtry==3L&sim$nsplit==10L,]
  matched<-merge(full,ref,by=c("mechanism","replicate"),suffixes=c("_ecdna","_clinical"))
  stopifnot(nrow(matched)==60L,!anyDuplicated(matched[c("mechanism","replicate")]),all(abs(matched$tau_ecdna-matched$tau_clinical)<1e-8))
  for(metric in c("uno_c","ibs","oracle_ise"))matched[[paste0("delta_",metric)]]<-matched[[paste0(metric,"_ecdna")]]-matched[[paste0(metric,"_clinical")]]
  matched$comparison<-"Prespecified matched all-predictor settings: nodesize20, nsplit10. mtry4 full versus mtry3 clinical."
  save_csv(matched,"simulation_matched_model_differences.csv")
  mc<-do.call(rbind,lapply(c("uno_c","ibs","oracle_ise"),function(metric){
    tab<-review_groups(matched,"mechanism",function(x)review_mc(x[[paste0("delta_",metric)]]))
    tab$metric<-metric;tab$interpretation<-"Unadjusted descriptive Monte Carlo 95% t interval for ecDNA-minus-clinical change; conditional on fixed covariates and synthetic mechanism. Not clinical inference.";tab
  }))
  save_csv(mc,"simulation_matched_model_summary.csv")

  # Reconstruct the exact synthetic endpoint realizations from frozen run inputs.
  # This is reproducibility packaging, not a new simulation design or model fit.
  frozen_generator<-register(file.path(root,"results/full_v1/source_snapshot/src/simulation.R"))
  frozen_preparation<-register(file.path(root,"results/full_v1/source_snapshot/src/data.R"))
  frozen_environment<-new.env(parent=baseenv())
  source(frozen_generator,local=frozen_environment)
  source(frozen_preparation,local=frozen_environment)
  frozen_signature<-readRDS(register(file.path(root,"results/full_v1/run_signature.rds")))
  # Production used raw-derived covariates in memory. A write.csv/read.csv
  # round trip can round log_cn at the final digits; reconstruct from the
  # frozen raw master rather than treating the processed CSV as lossless.
  frozen_master<-read_csv(file.path(root,frozen_signature$config$paths$master))
  frozen_covariates<-frozen_environment$.data_transform_master(frozen_master)$primary
  stopifnot(identical(frozen_covariates$id,cohorts$primary$id))
  frozen_spec<-readRDS(register(file.path(root,"results/full_v1/simulation_spec.rds")))
  frozen_diagnostics<-read_csv(file.path(root,"results/full_v1/simulation_outcome_diagnostics.csv"))
  frozen_split<-read_csv(file.path(root,"results/full_v1/simulation_split.csv"))
  stopifnot(nrow(frozen_diagnostics)==60L,!anyDuplicated(frozen_diagnostics[c("mechanism","replicate")]),
    !anyDuplicated(frozen_split$id),setequal(frozen_split$id,cohorts$primary$id))
  split_index<-match(cohorts$primary$id,frozen_split$id)
  stopifnot(!anyNA(split_index))
  endpoints<-vector("list",nrow(frozen_diagnostics));reconstruction_checks<-vector("list",nrow(frozen_diagnostics))
  for(i in seq_len(nrow(frozen_diagnostics))){
    original<-frozen_diagnostics[i,]
    reconstructed<-frozen_environment$simulate_survival(frozen_covariates,original$mechanism,
      frozen_spec,as.integer(original$seed))$data
    events<-sum(reconstructed$event==1L);censored<-sum(reconstructed$event==0L)
    valid<-nrow(reconstructed)==original$n && events==original$events && censored==original$censored &&
      all(reconstructed$time==pmin(reconstructed$true_event_time,reconstructed$censoring_time)) &&
      all(reconstructed$event==as.integer(reconstructed$true_event_time<=reconstructed$censoring_time))
    reconstruction_checks[[i]]<-data.frame(mechanism=original$mechanism,replicate=original$replicate,
      seed=original$seed,n=nrow(reconstructed),events=events,censored=censored,
      original_events=original$events,original_censored=original$censored,passed=valid)
    if(!valid)stop("Synthetic endpoint reconstruction does not match saved diagnostics.")
    endpoints[[i]]<-data.frame(id=reconstructed$id,mechanism=original$mechanism,
      replicate=original$replicate,seed=original$seed,
      partition=frozen_split$partition[split_index],time=reconstructed$time,event=reconstructed$event,
      true_event_time=reconstructed$true_event_time,censoring_time=reconstructed$censoring_time)
  }
  endpoints<-do.call(rbind,endpoints)
  stopifnot(nrow(endpoints)==39360L,!anyDuplicated(endpoints[c("id","mechanism","replicate")]))
  endpoint_dir<-file.path(root,"data/simulated/full_v1")
  dir.create(endpoint_dir,recursive=TRUE,showWarnings=FALSE)
  endpoint_file<-file.path(endpoint_dir,"simulated_endpoints_long.csv.gz")
  connection<-gzfile(endpoint_file,open="wt",compression=9)
  tryCatch(utils::write.csv(endpoints,connection,row.names=FALSE,na=""),finally=close(connection))
  save_csv(do.call(rbind,reconstruction_checks),"simulation_endpoint_reconstruction_checks.csv")
  save_csv(data.frame(generated_file="data/simulated/full_v1/simulated_endpoints_long.csv.gz",
    rows=nrow(endpoints),realizations=nrow(frozen_diagnostics),patients_per_realization=nrow(cohorts$primary),
    md5=unname(tools::md5sum(endpoint_file)),bytes=file.info(endpoint_file)$size,
    validation="Frozen raw-derived covariates, stored seeds/specification and frozen generator; all event/censor counts match. CSV export uses normal decimal rounding."),
    "simulation_endpoint_export_manifest.csv")

  # Plots preserve fold and realization identities; no false fold-level intervals.
  labels<-c(primary="Primary cohort (656 patients)",sensitivity="Endpoint sensitivity (646 patients)")
  theme<-ggplot2::theme_classic(base_size=12)+ggplot2::theme(
    plot.title=ggplot2::element_text(face="bold",size=16),
    plot.subtitle=ggplot2::element_text(size=11),plot.caption=ggplot2::element_text(size=10,hjust=0),
    legend.position="bottom",strip.background=ggplot2::element_rect(fill="#F3F4F6",colour=NA),
    strip.text=ggplot2::element_text(face="bold"),plot.margin=ggplot2::margin(12,14,12,12))
  save_plot<-function(p,name,width=9,height=5.5)ggplot2::ggsave(file.path(fig,name),p,width=width,height=height,dpi=200,bg="white")
  plot_data<-outer[,c("analysis","feature_set","outer_fold","uno_c","ibs")]
  plot_data$model<-factor(plot_data$feature_set,levels=c("clinical","clinical_ecdna"),labels=c("Clinical","Clinical + ecDNA"))
  save_csv(plot_data,"figure01_heldout_source.csv")
  p<-ggplot2::ggplot(plot_data,ggplot2::aes(model,uno_c,group=factor(outer_fold)))+
    ggplot2::geom_line(colour="#9CA3AF",linewidth=.6)+ggplot2::geom_point(ggplot2::aes(colour=model),size=3)+
    ggplot2::facet_wrap(~analysis,labeller=ggplot2::as_labeller(labels))+
    ggplot2::scale_colour_manual(values=c("#355C7D","#B85C38"),guide="none")+
    ggplot2::labs(title="Survival ranking on held-out patients",subtitle="Each connecting line compares the two models in the same outer test fold.",
      x=NULL,y="Uno-style C-index (higher is better)",caption="Five folds per cohort. Folds share training data and are not independent cohorts.\nPrimary and sensitivity folds are not directly paired; evaluation horizons differ between folds.")+theme
  save_plot(p,"01_heldout_model_comparison.png")
  delta_plot<-paired[,c("analysis","outer_fold","delta_uno_c","delta_ibs")]
  save_csv(delta_plot,"figure02_added_value_source.csv")
  p<-ggplot2::ggplot(delta_plot,ggplot2::aes(factor(outer_fold),delta_uno_c))+
    ggplot2::geom_hline(yintercept=0,colour="#5D6269",linetype=2)+
    ggplot2::geom_segment(ggplot2::aes(xend=factor(outer_fold),y=0,yend=delta_uno_c),colour="#8A939C")+
    ggplot2::geom_point(size=3,colour="#355C7D")+
    ggplot2::facet_wrap(~analysis,labeller=ggplot2::as_labeller(labels))+
    ggplot2::labs(title="Change in ranking after adding ecDNA copy number",subtitle="Above zero favors the ecDNA model; below zero favors the clinical model.",
      x="Outer test fold",y="C-index difference (ecDNA minus clinical)",
      caption="Descriptive paired comparisons within each cohort. No fold-wise significance test is used.")+theme
  save_plot(p,"02_ecdna_added_value_by_fold.png")
  oracle_plot<-matched[,c("mechanism","replicate","delta_oracle_ise")]
  oracle_summary<-mc[mc$metric=="oracle_ise",]
  save_csv(oracle_plot,"figure03_simulation_matched_source.csv")
  save_csv(oracle_summary,"figure03_simulation_matched_summary_source.csv")
  oracle_plot$mechanism<-factor(oracle_plot$mechanism,levels=c("null","smooth","context"))
  oracle_summary$mechanism<-factor(oracle_summary$mechanism,levels=c("null","smooth","context"))
  p<-ggplot2::ggplot(oracle_plot,ggplot2::aes(mechanism,delta_oracle_ise))+
    ggplot2::geom_hline(yintercept=0,colour="#5D6269",linetype=2)+
    ggplot2::geom_point(position=ggplot2::position_jitter(width=.10,height=0,seed=981),colour="#8A939C",alpha=.65,size=2)+
    ggplot2::geom_errorbar(data=oracle_summary,ggplot2::aes(x=mechanism,ymin=mc_ci95_lower,ymax=mc_ci95_upper),inherit.aes=FALSE,width=.12,colour="#355C7D",linewidth=.8)+
    ggplot2::geom_point(data=oracle_summary,ggplot2::aes(x=mechanism,y=mean_delta),inherit.aes=FALSE,shape=18,size=4,colour="#355C7D")+
    ggplot2::scale_x_discrete(labels=c(null="No added CN effect",smooth="Smooth CN effect",context="Context-specific effect"))+
    ggplot2::labs(title="Adding ecDNA information when the true survival mechanism is known",subtitle="Matched parameter setting. Negative differences mean smaller survival-curve error.",
      x=NULL,y="Oracle error difference (ecDNA minus clinical)",
      caption="Dots: 20 outcome realizations per mechanism. Diamonds and bars: mean and unadjusted Monte Carlo 95% CI.\nIntervals are conditional on synthetic assumptions, not evidence about real patients.")+theme
  save_plot(p,"03_simulation_matched_added_value.png",width=10,height=5.8)
  common_plot<-rbind(
    data.frame(comparison[,c("analysis","feature_set","outer_fold")],comparison_type="Across all patients",c_index=comparison$pooled_uno_c),
    data.frame(comparison[,c("analysis","feature_set","outer_fold")],comparison_type="Within the same cancer type",c_index=comparison$stratified_within_c))
  common_plot$comparison_type<-factor(common_plot$comparison_type,
    levels=c("Across all patients","Within the same cancer type"))
  common_plot$model<-factor(common_plot$feature_set,levels=c("clinical","clinical_ecdna"),
    labels=c("Clinical","Clinical + ecDNA"))
  save_csv(common_plot,"figure04_common_horizon_source.csv")
  p<-ggplot2::ggplot(common_plot,ggplot2::aes(comparison_type,c_index,group=factor(outer_fold)))+
    ggplot2::geom_line(colour="#9CA3AF",linewidth=.6)+
    ggplot2::geom_point(colour="#355C7D",size=2.5)+
    ggplot2::facet_grid(model~analysis,labeller=ggplot2::labeller(analysis=labels))+
    ggplot2::labs(title="Overall ranking versus ranking within a cancer type",
      subtitle="The same evaluation horizon is used for both comparisons within each fold.",
      x=NULL,y="Concordance (higher is better)",
      caption="Within-cancer C combines subgroup numerators and denominators using histology-specific censoring weights.\nThe comparisons use different patient pairs; this is not a decomposition of cancer-type effects. Five folds per cohort.")+theme
  save_plot(p,"04_common_horizon_pooled_vs_within.png",width=11,height=7)
  if(!is.null(script_file)&&file.exists(script_file)){
    script_file<-normalizePath(script_file);input_paths<-unique(c(input_paths,script_file))
    dir.create(file.path(out,"source_snapshot"),showWarnings=FALSE)
    destination<-file.path(out,"source_snapshot",basename(script_file))
    if(normalizePath(destination,mustWork=FALSE)!=script_file)file.copy(script_file,destination,overwrite=TRUE)
  }
  manifest<-data.frame(source_path=input_paths,md5=unname(tools::md5sum(input_paths)),
    bytes=file.info(input_paths)$size,read_utc=format(Sys.time(),tz="UTC",usetz=TRUE))
  save_csv(manifest,"source_manifest.csv")
  writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
  jsonlite::write_json(list(status="complete",primary_run="full_v1",sensitivity_run="sensitivity_v1",
    check_count=nrow(audit),all_checks_passed=all(audit$passed),
    completed_utc=format(Sys.time(),tz="UTC",usetz=TRUE),
    note="Supplemental descriptive postprocessing. Original model outputs are unchanged."),
    file.path(out,"review_status.json"),pretty=TRUE,auto_unbox=TRUE)
  message("Combined review complete: ",out)
  invisible(list(performance=summary,added_value=deltas,common_horizon=common_summary,simulation=mc))
}

if(sys.nframe()==0L){
  args<-commandArgs(trailingOnly=TRUE)
  root<-if(length(args))args[1]else getwd()
  file_arg<-grep("^--file=",commandArgs(FALSE),value=TRUE)
  script<-if(length(file_arg))sub("^--file=","",file_arg[1])else NULL
  summarize_completed_runs(root,script)
}
