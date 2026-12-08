#!/usr/bin/env Rscript
# Re-render completed results only. No fitting, endpoint changes, or retuning.
# Usage from project root: Rscript src/postprocessing/render_presentation_figures.R .
# Optional arguments 2/3 override figure/audit directories for isolated review.
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[1] else ".", mustWork = TRUE)
out <- if (length(args) >= 2) args[2] else file.path(root, "figures/presentation_v2")
audit <- if (length(args) >= 3) args[3] else file.path(root, "results/figure_redesign_v2")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(audit, "source_data"), recursive = TRUE, showWarnings = FALSE)
inputs <- character(); input_hashes <- character(); checks <- list(); plots <- list(); metadata <- list()
read_source <- function(relative) {
  path <- normalizePath(file.path(root, relative), mustWork = TRUE)
  inputs <<- c(inputs, path); input_hashes <<- c(input_hashes, unname(tools::md5sum(path)))
  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}
check <- function(name, passed, detail = "") {
  checks[[length(checks) + 1]] <<- data.frame(check = name, passed = isTRUE(passed), detail = detail)
  if (!isTRUE(passed)) stop("Figure validation failed: ", name)
}
source_table <- function(d, name) write.csv(d, file.path(audit, "source_data", paste0(name, ".csv")), row.names = FALSE, na = "")
COL <- c(clinical = "#245F86", clinical_ecdna = "#CB6842")
INK <- "#23313E"; MUTED <- "#63727E"; GRID <- "#E7ECF0"; LINK <- "#AAB6BF"
NODE <- c("5" = "#526B9A", "20" = "#1C8478", "60" = "#B27635")
MODEL <- c(clinical = "Clinical", clinical_ecdna = "Clinical + ecDNA CN")
ANALYSIS <- c(primary = "Primary cohort", sensitivity = "Endpoint sensitivity")
MECH <- c(null = "No added CN effect", smooth = "Broad CN effect", context = "Melanoma-specific CN effect")
HIST <- c("CNS-GBM" = "Glioblastoma", "CNS-Medullo" = "Medulloblastoma",
  "Eso-AdenoCA" = "Esophageal", "Ovary-AdenoCA" = "Ovarian",
  "Panc-AdenoCA" = "Pancreatic", "Skin-Melanoma" = "Melanoma")
base_theme <- function() theme_minimal(base_size = 14, base_family = "Helvetica") + theme(
  text = element_text(colour = INK), panel.grid.minor = element_blank(),
  panel.grid.major = element_line(colour = GRID, linewidth = .35),
  axis.title = element_text(size = 13, colour = INK), axis.text = element_text(size = 12, colour = INK),
  axis.title.x = element_text(margin = margin(t = 10)),
  axis.title.y = element_text(margin = margin(r = 10)),
  plot.title = element_text(size = 16, face = "bold", margin = margin(b = 6)),
  plot.subtitle = element_text(size = 12, colour = MUTED, margin = margin(b = 14)),
  legend.position = "bottom", legend.title = element_text(size = 12, face = "bold"),
  legend.text = element_text(size = 12), legend.key.width = grid::unit(17, "pt"),
  legend.margin = margin(t = 5, b = 3),
  strip.text = element_text(size = 12, face = "bold", colour = INK),
  strip.background = element_rect(fill = "#F0F3F5", colour = NA),
  strip.text.y = element_text(angle = 0), panel.spacing = grid::unit(18, "pt"),
  plot.margin = margin(8, 12, 8, 8), plot.background = element_rect(fill = "white", colour = NA))
theme_set(base_theme())
model_scales <- function() list(
  scale_colour_manual(values = COL, breaks = names(MODEL), labels = MODEL),
  scale_shape_manual(values = c(clinical = 1, clinical_ecdna = 18), breaks = names(MODEL), labels = MODEL))
page <- function(body, title, subtitle, caption, number, guides = "collect") {
  body + plot_layout(guides = guides) + plot_annotation(
    title = title, subtitle = subtitle,
    caption = paste0(caption, "\n", sprintf("FIGURE %02d", number), "   PCAWG ecDNA / random survival forests"),
    theme = theme(plot.title = element_text(family = "Helvetica", size = 22, face = "bold", colour = INK, margin = margin(b = 5)),
      plot.subtitle = element_text(family = "Helvetica", size = 13, colour = MUTED, margin = margin(b = 13)),
      plot.caption = element_text(family = "Helvetica", size = 10, colour = MUTED, hjust = 0, lineheight = 1.22, margin = margin(t = 12)),
      plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin(19, 23, 16, 23))) &
    theme(legend.position = "bottom")
}
add_plot <- function(name, p, source, caption) {
  plots[[name]] <<- p
  metadata[[name]] <<- list(figure = name, source = source, caption = caption, width_in = 40/3, height_in = 7.5)
}
paired <- read_source("results/combined_review/paired_model_differences.csv")
summary <- read_source("results/combined_review/heldout_performance_summary.csv")
check("paired rows", nrow(paired) == 10 && !anyDuplicated(paired[c("analysis", "outer_fold")]))
check("paired horizons", all(abs(paired$tau_clinical - paired$tau_ecdna) < 1e-8))
for (a in names(ANALYSIS)) for (m in names(MODEL)) for (metric in c("uno_c", "ibs")) {
  observed <- mean(paired[[paste0(metric, if (m == "clinical") "_clinical" else "_ecdna")]][paired$analysis == a])
  expected <- summary[[paste0("mean_", metric)]][summary$analysis == a & summary$feature_set == m]
  check(paste(a, m, metric, "mean matches frozen summary"), length(expected) == 1 && abs(observed - expected) < 1e-12)
}

# Genuine horizontal dumbbells: endpoints retain their exact x coordinates.
# Hollow clinical circles remain visible when the filled ecDNA diamond overlaps.
dumbbell_panel <- function(a, metric, limits, ticks, delta_x, title, letter) {
  d <- paired[paired$analysis == a, ]; d <- d[order(d$outer_fold), ]
  d <- data.frame(label = paste("Fold", d$outer_fold), y = 7 - d$outer_fold,
                  clinical = d[[paste0(metric, "_clinical")]], ecdna = d[[paste0(metric, "_ecdna")]])
  d <- rbind(d, data.frame(label = "Mean", y = .65, clinical = mean(d$clinical), ecdna = mean(d$ecdna)))
  d$delta <- d$ecdna - d$clinical
  d$delta_label <- sprintf(if (metric == "ibs") "%+.5f" else "%+.4f", d$delta)
  check(paste("dumbbell no clipped values", a, metric), all(is.finite(c(d$clinical,d$ecdna))) && min(d$clinical,d$ecdna) > limits[1] && max(d$clinical,d$ecdna) < limits[2])
  source_table(cbind(analysis = a, metric = metric, d), paste0("dumbbell_", a, "_", metric))
  long <- rbind(data.frame(d, model = "clinical", value = d$clinical), data.frame(d, model = "clinical_ecdna", value = d$ecdna))
  long$model <- factor(long$model, levels = names(MODEL))
  grid <- data.frame(x = ticks)
  meanrow <- d[d$label == "Mean", ]
  p <- ggplot() +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = .12, ymax = 1.18, fill = "#F0F4F7") +
    geom_segment(data = grid, aes(x = x, xend = x), y = .12, yend = 6.45, colour = GRID, linewidth = .35) +
    geom_segment(data = d, aes(x = clinical, xend = ecdna, y = y, yend = y), colour = LINK, linewidth = 1.15) +
    geom_point(data = long, aes(x = value, y = y, colour = model, shape = model), size = 3.8, stroke = 1.2) +
    geom_point(data = long[long$label == "Mean", ], aes(x = value, y = y, colour = model, shape = model), size = 5, stroke = 1.5) +
    geom_text(data = d, aes(x = delta_x, y = y, label = delta_label), hjust = .5, size = 4, colour = INK) +
    annotate("text", x = delta_x, y = 6.8, label = "Change", size = 4, fontface = "bold", colour = INK) +
    scale_y_continuous(breaks = d$y, labels = d$label, limits = c(.05, 7.1), expand = expansion(0)) +
    scale_x_continuous(breaks = ticks, labels = if (metric == "uno_c") scales::label_number(accuracy = .01) else scales::label_number(accuracy = .01), limits = limits, expand = expansion(0)) +
    model_scales() + labs(title = paste0(letter, "   ", title),
      subtitle = sprintf(if (metric == "ibs") "Mean: clinical %.5f; + ecDNA %.5f" else "Mean: clinical %.4f; + ecDNA %.4f", meanrow$clinical, meanrow$ecdna),
      x = if (metric == "uno_c") "Uno-style C-index (higher is better)" else "Integrated Brier score (lower is better)", y = NULL, colour = NULL, shape = NULL) +
    theme(panel.grid = element_blank(), panel.grid.major = element_blank(), axis.text.y = element_text(size = 13), axis.ticks = element_blank())
  p
}
cap <- "Each line pairs models evaluated on the same held-out fold. Mean rows are descriptive; folds are not independent cohorts.\nChange = ecDNA model minus clinical. Primary and sensitivity folds were generated separately; no fold-based confidence intervals are shown."
p1 <- dumbbell_panel("primary", "uno_c", c(.60,.768), seq(.60,.72,.04), .752, "Primary: 656 patients", "A")
p2 <- dumbbell_panel("sensitivity", "uno_c", c(.60,.768), seq(.60,.72,.04), .752, "Sensitivity: 646 patients", "B")
add_plot("01_dumbbell_heldout_discrimination", page(p1 | p2, "Held-out survival discrimination", "Clinical baseline versus the same predictors plus maximum ecDNA copy number", cap, 1), "paired_model_differences.csv", cap)
p1 <- dumbbell_panel("primary", "ibs", c(.14,.218), seq(.14,.19,.01), .207, "Primary: 656 patients", "A")
p2 <- dumbbell_panel("sensitivity", "ibs", c(.14,.218), seq(.14,.19,.01), .207, "Sensitivity: 646 patients", "B")
add_plot("02_dumbbell_heldout_prediction_error", page(p1 | p2, "Held-out survival prediction error", "Integrated Brier score evaluates predicted survival probabilities, not only patient ranking", cap, 2), "paired_model_differences.csv", cap)

# Known-mechanism simulations: descriptive Monte Carlo intervals, never patient CIs.
sim <- read_source("results/combined_review/simulation_matched_model_differences.csv")
sim_summary <- read_source("results/combined_review/simulation_matched_model_summary.csv")
check("simulation pairs", nrow(sim) == 60 && all(table(sim$mechanism) == 20) && !anyDuplicated(sim[c("mechanism", "replicate")]))
sim_panel <- function(metric, title, xlabel, limits, breaks) {
  d <- sim; d$y <- match(d$mechanism, c("context", "smooth", "null"))
  d$value <- d[[paste0("delta_", metric)]]
  d$y_jitter <- d$y + (((d$replicate * 7L) %% 20L) - 9.5) / 54
  s <- sim_summary[sim_summary$metric == metric, ]; s$y <- match(s$mechanism, c("context", "smooth", "null"))
  check(paste("simulation no clipped points or intervals", metric), min(d$value,s$mc_ci95_lower) > limits[1] && max(d$value,s$mc_ci95_upper) < limits[2])
  for (m in unique(d$mechanism)) check(paste("simulation mean", metric, m), abs(mean(d$value[d$mechanism == m]) - s$mean_delta[s$mechanism == m]) < 1e-12)
  ggplot() + geom_vline(xintercept = 0, linetype = "dashed", colour = MUTED, linewidth = .5) +
    geom_point(data = d, aes(value, y_jitter), colour = "#BAC5CE", alpha = .85, size = 2.3) +
    geom_segment(data = s, aes(x = mc_ci95_lower, xend = mc_ci95_upper, y = y, yend = y), linewidth = 1.3, colour = COL[1]) +
    geom_point(data = s, aes(mean_delta, y), shape = 18, size = 4.5, colour = COL[1]) +
    geom_text(data = s, aes(mean_delta, y + .37, label = sprintf("Mean %+.4f", mean_delta)), size = 3.7, colour = COL[1], fontface = "bold") +
    scale_y_continuous(breaks = 1:3, labels = MECH[c("context", "smooth", "null")], limits = c(.55, 3.55)) +
    scale_x_continuous(limits = limits, breaks = breaks, labels = scales::label_number(accuracy = if (metric == "uno_c") .02 else .005)) +
    labs(title = title, x = xlabel, y = NULL) + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(size = 11.5))
}
cap3 <- "Dots: 20 synthetic outcome realizations per mechanism. Diamonds/bars: mean and unadjusted 95% Monte Carlo interval.\nMatched settings: node size 20, 10 cut-points, all predictors. Intervals describe synthetic variability, not uncertainty in a patient effect."
p3 <- sim_panel("uno_c", "A   Change in discrimination", "C-index change (positive favors ecDNA)", c(-.025,.115), c(-.02,0,.02,.04,.06,.08,.10)) |
      sim_panel("oracle_ise", "B   Change in known-curve error", "Oracle error change (negative favors ecDNA)", c(-.018,.006), seq(-.015,.005,.005))
source_table(sim, "03_simulation_paired_effects"); source_table(sim_summary, "03_simulation_interval_summary")
add_plot("03_simulation_matched_effects", page(p3, "Signal recovery under known survival mechanisms", "The same observed covariates are paired with simulated outcomes; these are not additional patient findings", cap3, 3), "simulation_matched_model_differences.csv; simulation_matched_model_summary.csv", cap3)

# Shared horizon comparison. Different pair populations are not a causal decomposition.
common <- read_source("results/combined_review/common_horizon_pooled_vs_within.csv")
check("common-horizon records", nrow(common) == 20 && all(abs(common$tau - common$pooled_tau) < 1e-8))
common_long <- rbind(data.frame(common, comparison = "Across all patients", value = common$pooled_uno_c),
                     data.frame(common, comparison = "Within the same cancer", value = common$stratified_within_c))
common_long$position <- ifelse(common_long$comparison == "Across all patients", 2, 1)
common_long$offset <- (common_long$outer_fold - 3) * .065
common_means <- aggregate(value ~ analysis + feature_set + comparison + position, common_long, mean)
common_pair <- merge(common_means[common_means$feature_set == "clinical", ], common_means[common_means$feature_set == "clinical_ecdna", ], by = c("analysis", "comparison", "position"), suffixes = c("_clinical", "_ecdna"))
common_panel <- function(a, letter) {
  d <- common_long[common_long$analysis == a, ]; s <- common_means[common_means$analysis == a, ]; z <- common_pair[common_pair$analysis == a, ]
  ggplot() + geom_vline(xintercept = .5, linetype = "dashed", colour = LINK) +
    geom_point(data = d, aes(value, position + offset, colour = feature_set, shape = feature_set), alpha = .35, size = 2) +
    geom_segment(data = z, aes(x = value_clinical, xend = value_ecdna, y = position, yend = position), colour = LINK, linewidth = 1.2) +
    geom_point(data = s, aes(value, position, colour = feature_set, shape = feature_set), size = 4.7, stroke = 1.3) +
    geom_text(data = z, aes(x = .55, y = position + .34, label = sprintf("Mean %.3f / %.3f", value_clinical, value_ecdna)), hjust = .5, colour = MUTED, size = 3.7) +
    model_scales() + scale_x_continuous(limits = c(.45,.73), breaks = seq(.45,.70,.05)) +
    scale_y_continuous(breaks = 1:2, labels = c("Within cancer", "All patient pairs"), limits = c(.6,2.6)) +
    labs(title = paste0(letter, "   ", ANALYSIS[a]), subtitle = "Large symbols: means; faint symbols: individual folds", x = "Uno-style C-index (higher is better)", y = NULL, colour = NULL, shape = NULL) +
    theme(panel.grid.major.y = element_blank())
}
cap4 <- "Within-cancer concordance combines subgroup pair weights using histology-specific censoring estimates. Shared horizons apply within each fold.\nThe two rows compare different patient-pair populations and censoring weights; their gap is not a decomposition of a cancer-type effect."
source_table(common_long, "04_common_horizon_fold_values"); source_table(common_means, "04_common_horizon_means")
add_plot("04_common_horizon_comparison", page(common_panel("primary", "A") | common_panel("sensitivity", "B"), "Overall ranking and within-cancer ranking", "A shared evaluation horizon makes the comparisons more interpretable, but does not make their estimands identical", cap4, 4), "common_horizon_pooled_vs_within.csv", cap4)

# Exploratory subgroup scores and their sample support.
hist <- read_source("results/combined_review/histology_common_horizon_summary.csv")
cohort <- read_source("data/processed/analysis_cohort.csv")
sensitivity <- read_source("data/processed/endpoint_sensitivity_cohort.csv")
check("cohort sizes and CN", nrow(cohort) == 656 && nrow(sensitivity) == 646 && sum(cohort$raw_cn > 0) == 148 && !anyNA(cohort$raw_cn))
histpair <- merge(hist[hist$feature_set == "clinical", ], hist[hist$feature_set == "clinical_ecdna", ], by = c("analysis", "histology"), suffixes = c("_clinical", "_ecdna"))
check("histology pairs", nrow(histpair) == 12 && all(histpair$n_defined_c_clinical == 5) && all(histpair$n_defined_c_ecdna == 5))
hist_panel <- function(a, letter) {
  d <- histpair[histpair$analysis == a, ]; d$y <- 7 - match(d$histology, names(HIST)); d$delta <- d$mean_uno_c_ecdna - d$mean_uno_c_clinical
  cc <- if (a == "primary") cohort else sensitivity
  d$n_pos <- vapply(d$histology, function(h) sum(cc$histology == h & cc$raw_cn > 0), integer(1))
  labels <- sprintf("%s\nn = %d; CN+ = %d", HIST[d$histology], d$n_patients_clinical, d$n_pos)
  long <- rbind(data.frame(d, model = "clinical", value = d$mean_uno_c_clinical), data.frame(d, model = "clinical_ecdna", value = d$mean_uno_c_ecdna))
  source_table(d, paste0("05_histology_dumbbell_", a))
  ggplot() + geom_vline(xintercept = .5, linetype = "dashed", colour = LINK) +
    geom_segment(data = d, aes(x = mean_uno_c_clinical, xend = mean_uno_c_ecdna, y = y, yend = y), colour = LINK, linewidth = 1.2) +
    geom_point(data = long, aes(value, y, colour = model, shape = model), size = 4.1, stroke = 1.2) +
    geom_text(data = d, aes(x = .72, y = y, label = ifelse(abs(delta) < .0005, "~0.000", sprintf("%+.3f", delta))), size = 3.8, colour = INK) +
    annotate("text", x = .72, y = 6.75, label = "Change", size = 3.8, fontface = "bold") +
    scale_x_continuous(limits = c(.30,.77), breaks = seq(.3,.65,.1)) +
    scale_y_continuous(breaks = d$y, labels = labels, limits = c(.4,7.05)) + model_scales() +
    labs(title = paste0(letter, "   ", ANALYSIS[a]), x = "Mean within-cancer C-index", y = NULL, colour = NULL, shape = NULL) +
    theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(size = 10.7, lineheight = 1.12))
}
cap5 <- "Exploratory means over five folds at common fold-specific horizons. These are pooled-forest predictions evaluated within each cancer.\nThey are not separately trained cancer models. Sample sizes, event counts and comparable-pair support differ; no subgroup significance is claimed."
add_plot("05_dumbbell_within_cancer", page(hist_panel("primary", "A") | hist_panel("sensitivity", "B"), "Within-cancer prediction is heterogeneous", "Exploratory subgroup comparison with sample support shown alongside each cancer", cap5, 5), "histology_common_horizon_summary.csv; frozen processed cohorts", cap5)

# Context for the model: sample balance and measured positive CN distribution.
comp <- aggregate(id ~ histology, cohort, length); names(comp)[2] <- "n"
pos <- aggregate(as.integer(cohort$raw_cn > 0), list(histology = cohort$histology), sum); names(pos)[2] <- "positive"
comp <- merge(comp, pos, by = "histology"); comp$negative <- comp$n - comp$positive
comp$histology <- factor(comp$histology, levels = rev(names(HIST)))
comp_long <- rbind(data.frame(comp, status = "Recorded negative", count = comp$negative), data.frame(comp, status = "Recorded positive", count = comp$positive))
comp_long$status <- factor(comp_long$status, levels = c("Recorded positive", "Recorded negative"))
cn <- cohort[cohort$raw_cn > 0, c("histology", "raw_cn")]; cn$histology <- factor(cn$histology, levels = rev(names(HIST)))
pa <- ggplot(comp_long, aes(count, histology, fill = status)) + geom_col(width = .61) +
  geom_text(data = comp, inherit.aes = FALSE, mapping = aes(x = n + 6, y = histology, label = paste0(positive, "/", n)), hjust = 0, size = 3.9, colour = INK) +
  scale_fill_manual(values = c("Recorded negative" = "#CDD6DD", "Recorded positive" = unname(COL[2]))) +
  scale_y_discrete(labels = HIST) + scale_x_continuous(limits = c(0,290), breaks = seq(0,250,50), expand = expansion(0)) +
  labs(title = "A   Patients by cancer type", subtitle = "Labels show CN-positive / total patients", x = "Number of patients", y = NULL, fill = NULL) +
  theme(panel.grid.major.y = element_blank())
pb <- ggplot(cn, aes(raw_cn, histology)) +
  geom_boxplot(width = .45, outlier.shape = NA, fill = "#F9EAE3", colour = COL[2], linewidth = .65) +
  geom_point(position = position_jitter(width = 0, height = .12, seed = 81), size = 1.7, alpha = .5, colour = COL[2]) +
  scale_x_continuous(trans = "log2", breaks = c(5,10,20,50,100,200,500), labels = scales::label_number(), limits = c(4,650)) +
  scale_y_discrete(labels = HIST) + labs(title = "B   CN among 148 positive patients", subtitle = "Dots are patients; boxes show the median and interquartile range", x = "Maximum ecDNA copy number (logarithmic axis)", y = NULL) +
  theme(panel.grid.major.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank())
cap6 <- "656 patients; 414 deaths. Models use age, sex, cancer type and, in the extended model, log2(1 + maximum ecDNA CN).\nStatus follows the frozen master file. Zero-call provenance remains a separate QC issue; these plots do not reclassify patients."
source_table(comp, "06_cohort_composition"); source_table(cn, "06_positive_cn_distribution")
add_plot("06_cohort_and_copy_number", page(pa | pb, "The cohort is uneven across cancer types", "The primary analysis contains 148 recorded ecDNA-positive and 508 recorded ecDNA-negative patients", cap6, 6), "analysis_cohort.csv", cap6)

# Inner-tuning surfaces use a common scale and the same 1/2/All mtry labels.
inner <- read_source("results/combined_review/inner_grid_means.csv")
check("complete inner grid", nrow(inner) == 72 && all(inner$n_inner_fits == 15))
inner$mtry_label <- factor(ifelse(inner$mtry > 2, "All", as.character(inner$mtry)), levels = c("1","2","All"))
inner$model_label <- factor(MODEL[inner$feature_set], levels = MODEL)
inner$split_label <- factor(ifelse(inner$nsplit == 1, "1 candidate cut-point", "10 candidate cut-points"), levels = c("1 candidate cut-point", "10 candidate cut-points"))
inner$node <- factor(inner$nodesize, levels = c(60,20,5))
heat_fill <- scale_fill_gradientn(colours = c("#F1F5F7", "#B6CDD9", "#6E9BB4", "#245F86"), limits = range(inner$mean_uno_c), name = "Mean C-index", labels = scales::label_number(accuracy = .01))
for (a in names(ANALYSIS)) {
  d <- inner[inner$analysis == a, ]; d$text_colour <- ifelse(d$mean_uno_c > .645, "white", INK)
  p <- ggplot(d, aes(mtry_label, node, fill = mean_uno_c)) + geom_tile(colour = "white", linewidth = 1.4) +
    geom_text(aes(label = sprintf("%.3f", mean_uno_c), colour = text_colour), size = 5, fontface = "bold") + scale_colour_identity() + heat_fill +
    facet_grid(model_label ~ split_label) +
    scale_x_discrete(expand = expansion(0)) + scale_y_discrete(expand = expansion(0)) +
    labs(x = "Candidate predictors per split (mtry)", y = "Minimum terminal node size") +
    theme(panel.grid = element_blank(), strip.text.y = element_text(angle = 0, size = 11), legend.position = "right") +
    guides(fill = guide_colourbar(title.position = "top", barwidth = grid::unit(180,"pt"), barheight = grid::unit(9,"pt")))
  num <- if (a == "primary") 7 else 8
  cap7 <- "Each cell averages 15 inner-validation fits (five outer folds x three inner folds). These are tuning scores, not final held-out estimates.\nAll = 3 clinical predictors or 4 predictors with ecDNA CN. Both cohorts share the same color scale; no fold-based confidence intervals are implied."
  source_table(d, paste0(sprintf("%02d",num), "_inner_grid_", a))
  add_plot(paste0(sprintf("%02d",num), "_tuning_", a), page(wrap_plots(p), paste0("RSF tuning: ", tolower(ANALYSIS[a])), "Larger values indicate better inner-validation discrimination; each cell shows the observed mean", cap7, num), "inner_grid_means.csv", cap7)
}

# Simulated parameter grids and measured fit-time tradeoff.
surface <- read_source("results/full_v1/figure03_accuracy_runtime_source.csv")
check("simulation configuration grid", nrow(surface) == 54 && all(surface$n_rows == 20))
surface$mechanism_label <- factor(MECH[surface$mechanism], levels = MECH)
surface$mtry_label <- factor(ifelse(surface$mtry == 4, "All", as.character(surface$mtry)), levels = c("1","2","All"))
surface$node <- factor(surface$nodesize, levels = c(60,20,5))
surface$split_label <- factor(ifelse(surface$nsplit == 1, "1 cut-point", "10 cut-points"), levels = c("1 cut-point", "10 cut-points"))
surface$text_colour <- ifelse(surface$mean_oracle_ise > mean(range(surface$mean_oracle_ise)), "white", INK)
p9 <- ggplot(surface, aes(mtry_label, node, fill = mean_oracle_ise)) + geom_tile(colour = "white", linewidth = 1.5) +
  geom_text(aes(label = sprintf("%.3f", mean_oracle_ise), colour = text_colour), size = 4.4, fontface = "bold") + scale_colour_identity() +
  scale_fill_gradientn(colours = c("#F0F5F4", "#ACCFC7", "#5E9E91", "#216B60"), name = "Mean oracle error", labels = scales::label_number(accuracy = .005)) +
  facet_grid(split_label ~ mechanism_label) + scale_x_discrete(expand = expansion(0)) + scale_y_discrete(expand = expansion(0)) +
  labs(x = "Candidate predictors per split (mtry; All = 4)", y = "Minimum terminal node size") + theme(panel.grid = element_blank()) +
  guides(fill = guide_colourbar(title.position = "top", barwidth = grid::unit(180,"pt"), barheight = grid::unit(9,"pt")))
cap9 <- "Mean over 20 synthetic outcome realizations per cell. Oracle error is normalized integrated squared error against known survival curves.\nLower is better. A common color scale is used across all mechanisms; these values do not estimate a biological ecDNA effect."
source_table(surface, "09_10_simulation_grid")
add_plot("09_simulation_tuning_surface", page(wrap_plots(p9), "Recovery of the known survival curves", "Lower error is better. Tuning effects depend on the generating mechanism", cap9, 9), "figure03_accuracy_runtime_source.csv", cap9)
front <- surface[surface$is_pareto, ]; front <- front[order(front$mechanism, front$mean_fit_seconds), ]
p10 <- ggplot(surface, aes(mean_fit_seconds, mean_oracle_ise)) +
  geom_line(data = front, aes(group = mechanism), colour = "#798994", linewidth = .65, linetype = "dashed") +
  geom_point(aes(colour = factor(nodesize), shape = factor(nsplit), size = mtry_label), alpha = .85) +
  facet_wrap(~mechanism_label, nrow = 1) +
  scale_colour_manual(values = NODE, name = "Node size") + scale_shape_manual(values = c("1" = 16, "10" = 17), name = "Cut-points") +
  scale_size_manual(values = c("1" = 2.2, "2" = 3.4, "All" = 4.8), name = "mtry") +
  scale_x_continuous(limits = c(0,max(surface$mean_fit_seconds) * 1.08), labels = scales::label_number(accuracy = .1)) +
  scale_y_continuous(limits = c(0,max(surface$mean_oracle_ise) * 1.12), labels = scales::label_number(accuracy = .005)) +
  labs(x = "Mean forest-fit time (seconds)", y = "Mean oracle error (lower is better)") +
  guides(colour = guide_legend(order = 1, override.aes = list(size = 3.5)), shape = guide_legend(order = 2, override.aes = list(size = 3.5)), size = guide_legend(order = 3))
cap10 <- "Each point is one of 18 configurations, averaged over 20 synthetic realizations. Dashed segments join the empirical lower-time/lower-error frontier.\nAxes are shared across panels. Time covers forest fitting only on this machine; the frontier is descriptive, not an independently validated optimum."
add_plot("10_accuracy_runtime_tradeoff", page(wrap_plots(p10), "Accuracy and computational cost", "Node size, candidate predictors and cut-point search jointly affect the simulated accuracy-runtime tradeoff", cap10, 10), "figure03_accuracy_runtime_source.csv", cap10)

# Tree-count pilot: retain the reference-by-definition and limited scope.
pilot <- read_source("results/pilot_verified/tree_pilot_metrics.csv")
pilot_summary <- aggregate(cbind(survival_rmse_to_largest, fit_seconds) ~ ntree, pilot, mean)
check("tree pilot grid", nrow(pilot) == 9 && setequal(pilot$ntree, c(100,500,1000)) && all(pilot$survival_rmse_to_largest[pilot$ntree == 1000] == 0))
pilot_panel <- function(metric, title, ylabel) {
  p <- ggplot(pilot, aes(ntree, .data[[metric]])) +
    geom_line(aes(group = seed), colour = "#B5C1CB", linewidth = .65) + geom_point(colour = "#B5C1CB", size = 2) +
    geom_line(data = pilot_summary, colour = COL[1], linewidth = 1.05) + geom_point(data = pilot_summary, colour = COL[1], size = 3.6) +
    scale_x_continuous(breaks = c(100,500,1000), labels = c("100","500","1,000"), limits = c(45,1060)) +
    labs(title = title, x = "Trees per forest", y = ylabel)
  if (metric == "survival_rmse_to_largest") p <- p + geom_hline(yintercept = .015, linetype = "dashed", colour = COL[2]) +
    annotate("text", x = 1035, y = .0158, label = "Prespecified tolerance: 0.015", hjust = 1, colour = COL[2], size = 3.8) +
    scale_y_continuous(limits = c(0,.018), breaks = c(0,.005,.01,.015), labels = scales::label_number(accuracy = .005))
  else p <- p + scale_y_continuous(limits = c(0, max(pilot$fit_seconds) * 1.1), labels = scales::label_number(accuracy = .5))
  p
}
cap11 <- "Light lines show three seeds; the dark line is their mean. The 1,000-tree discrepancy is zero by definition because it is the reference.\nThe 100-tree mean met the stated tolerance. This pilot used one parameter setting and one synthetic mechanism, not every tuning configuration."
source_table(pilot, "11_tree_pilot_values"); source_table(pilot_summary, "11_tree_pilot_means")
add_plot("11_tree_count_pilot", page(pilot_panel("survival_rmse_to_largest", "A   Prediction stability", "Survival-probability RMSE vs 1,000 trees") | pilot_panel("fit_seconds", "B   Forest-fit cost", "Elapsed fitting time (seconds)"), "Tree-count stability and cost", "A small pilot determined the production tree count before evaluation on real held-out outcomes", cap11, 11), "tree_pilot_metrics.csv", cap11)

# Prespecified simulation contrasts, including nonsignificant comparisons.
contrasts <- read_source("results/full_v1/simulation_parameter_contrasts.csv")
check("complete contrast family", nrow(contrasts) == 15 && sum(contrasts$p_holm_15 < .05) == 10)
contrast_labels <- c(nodesize_5_minus_60 = "Node size: 5 vs 60", nodesize_20_minus_60 = "Node size: 20 vs 60", mtry_1_minus_4 = "mtry: 1 vs 4", mtry_2_minus_4 = "mtry: 2 vs 4", nsplit_10_minus_1 = "Cut-points: 10 vs 1")
contrasts$contrast_label <- factor(contrast_labels[contrasts$contrast], levels = rev(contrast_labels))
contrasts$mechanism_label <- factor(MECH[contrasts$mechanism], levels = MECH)
contrasts$family_result <- ifelse(contrasts$p_holm_15 < .05, "Holm-adjusted p < 0.05", "Holm-adjusted p >= 0.05")
p12 <- ggplot(contrasts, aes(mean_difference_oracle_ise, contrast_label)) +
  geom_vline(xintercept = 0, colour = LINK, linetype = "dashed") +
  geom_segment(aes(x = ci95_lower, xend = ci95_upper, yend = contrast_label), colour = "#80949F", linewidth = .75) +
  geom_point(aes(shape = family_result), colour = COL[1], size = 3.8, stroke = 1.1) +
  scale_shape_manual(values = c("Holm-adjusted p < 0.05" = 16, "Holm-adjusted p >= 0.05" = 1), name = NULL) +
  facet_wrap(~mechanism_label, nrow = 1) +
  scale_x_continuous(labels = scales::label_number(accuracy = .001), breaks = scales::breaks_pretty(4)) +
  labs(x = "Oracle-error difference: first setting minus reference", y = NULL) + theme(panel.grid.major.y = element_blank())
cap12 <- "Negative values favor the first setting; positive values favor the reference. Each contrast averages over the other tuning factors within realization.\nBars are unadjusted 95% Monte Carlo intervals; symbol fill uses Holm adjustment across all 15 tests. Results concern simulations, not patient effects."
source_table(contrasts, "12_parameter_contrasts")
add_plot("12_simulation_parameter_contrasts", page(wrap_plots(p12), "Which tuning changes alter recovery?", "All 15 prespecified parameter contrasts are shown, including those that do not pass multiplicity correction", cap12, 12), "simulation_parameter_contrasts.csv", cap12)

check("figure inventory", length(plots) == 12)
vector_pdf <- function(filename, width, height, bg = "white", ...) {
  # Quartz embeds the actual fonts on macOS, avoiding PDF-viewer substitutions.
  if (identical(Sys.info()[["sysname"]], "Darwin")) {
    grDevices::quartz(type = "pdf", file = filename, width = width, height = height, family = "Helvetica", bg = bg)
  } else {
    grDevices::cairo_pdf(filename, width = width, height = height, family = "Helvetica", bg = bg, onefile = TRUE)
  }
}
for (name in names(plots)) {
  message("Rendering ", name)
  withCallingHandlers({
    ggsave(file.path(out, paste0(name, ".pdf")), plots[[name]], width = 40/3, height = 7.5, device = vector_pdf, bg = "white")
    ggsave(file.path(out, paste0(name, ".png")), plots[[name]], width = 40/3, height = 7.5, dpi = 300, bg = "white")
  }, warning = function(w) {
    if (grepl("Removed|outside.*scale", conditionMessage(w))) stop(name, ": unexpected dropped plotting data: ", conditionMessage(w))
  })
  check(paste(name, "exported without dropped-data warnings"), TRUE)
}
vector_pdf(file.path(out, "RSF_figures_presentation_v2.pdf"), width = 40/3, height = 7.5)
for (p in plots) print(p)
grDevices::dev.off()
current_hashes <- unname(tools::md5sum(inputs))
check("all source files unchanged", identical(input_hashes, current_hashes))
write.csv(data.frame(file = inputs, md5_before = input_hashes, md5_after = current_hashes), file.path(audit, "input_integrity.csv"), row.names = FALSE)
write.csv(do.call(rbind, checks), file.path(audit, "figure_validation.csv"), row.names = FALSE)
jsonlite::write_json(metadata, file.path(audit, "figure_manifest.json"), pretty = TRUE, auto_unbox = TRUE)
capture.output(sessionInfo(), file = file.path(audit, "sessionInfo.txt"))
message("Complete: 12 figures, 12 individual vector PDFs, 12 high-resolution PNGs, one 12-page figure book.")
