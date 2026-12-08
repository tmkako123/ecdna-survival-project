#!/usr/bin/env Rscript
# Render completed, frozen results only. No fitting or outcome-driven selection.
# Usage: Rscript src/render_expansion_figures.R /path/to/expansion
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[1] else getwd(), mustWork = TRUE)
out <- file.path(root, "figures")
source_dir <- file.path(out, "source_data")
audit <- file.path(root, "results/figure_qc")
invisible(lapply(c(out, source_dir, audit), dir.create, recursive = TRUE, showWarnings = FALSE))
inputs <- hashes <- character(); plots <- list(); checks <- list()
read_source <- function(name) {
  path <- normalizePath(file.path(root, name), mustWork = TRUE)
  inputs <<- c(inputs, path); hashes <<- c(hashes, unname(tools::md5sum(path)))
  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}
source_table <- function(x, name) write.csv(x, file.path(source_dir, paste0(name, ".csv")), row.names = FALSE, na = "")
check <- function(name, condition) {
  checks[[length(checks) + 1L]] <<- data.frame(check = name, passed = isTRUE(condition))
  if (!isTRUE(condition)) stop("Figure check failed: ", name)
}
INK <- "#243440"; MUTED <- "#5D6F7D"; GRID <- "#E4EBEF"; LINK <- "#BAC7D0"
COL <- c(M1 = "#286487", M2 = "#CC6C3D", M3 = "#8161A0", M4 = "#238B84", M5 = "#33566E", InnerSelected = "#303A45")
MODEL <- c(M1 = "M1  Clinical", M2 = "M2  Clinical + ecDNA CN",
           M3 = "M3  CN + oncogene cargo", M4 = "M4  CN + enhancer density",
           M5 = "M5  CN + cargo + enhancers", InnerSelected = "Inner-selected model family")
SHORT <- c(M1 = "M1\nClinical", M2 = "M2\n+ CN", M3 = "M3\n+ Cargo", M4 = "M4\n+ Enhancers", M5 = "M5\n+ Both")
HIST <- c("CNS-GBM" = "Glioblastoma", "CNS-Medullo" = "Medulloblastoma",
          "Eso-AdenoCA" = "Esophageal", "Ovary-AdenoCA" = "Ovarian",
          "Panc-AdenoCA" = "Pancreatic", "Skin-Melanoma" = "Melanoma")
HCOL <- setNames(c("#286487", "#8161A0", "#CC6C3D", "#238B84", "#AD8353", "#61727F"), names(HIST))
theme_set(theme_minimal(base_size = 14, base_family = "Helvetica") + theme(
  text = element_text(colour = INK), panel.grid.minor = element_blank(),
  panel.grid.major = element_line(colour = GRID, linewidth = .35),
  axis.text = element_text(size = 11.5, colour = INK),
  axis.title = element_text(size = 12.5), axis.title.x = element_text(margin = margin(t = 9)),
  axis.title.y = element_text(margin = margin(r = 10)),
  plot.title = element_text(size = 15, face = "bold", margin = margin(b = 5)),
  plot.subtitle = element_text(size = 11.5, colour = MUTED, margin = margin(b = 10)),
  legend.position = "bottom", legend.title = element_text(size = 11.5),
  legend.text = element_text(size = 11.5), legend.key.width = grid::unit(18, "pt"),
  strip.background = element_rect(fill = "#EEF3F6", colour = NA),
  strip.text = element_text(size = 11.5, face = "bold", colour = INK, margin = margin(6, 5, 6, 5)),
  panel.spacing = grid::unit(15, "pt"), plot.margin = margin(6, 8, 5, 6),
  plot.background = element_rect(fill = "white", colour = NA)))
page <- function(p, title, subtitle, caption, number, guides = "collect") {
  p + plot_layout(guides = guides) + plot_annotation(title = title, subtitle = subtitle,
    caption = paste0(caption, "\n", sprintf("FIGURE %02d", number), "   PCAWG / biological-feature RSF expansion"),
    theme = theme(plot.title = element_text(family = "Helvetica", size = 22, face = "bold", colour = INK, margin = margin(b = 5)),
      plot.subtitle = element_text(family = "Helvetica", size = 13, colour = MUTED, margin = margin(b = 13)),
      plot.caption = element_text(family = "Helvetica", size = 10, colour = MUTED, hjust = 0, lineheight = 1.17, margin = margin(t = 10)),
      plot.margin = margin(18, 22, 15, 22), plot.background = element_rect(fill = "white", colour = NA))) &
    theme(legend.position = "bottom")
}
expand_range <- function(x, fraction = .15, minimum = .004) {
  r <- range(x[is.finite(x)]); pad <- max(diff(r) * fraction, minimum)
  r + c(-pad, pad)
}
model_y <- function(model, models = names(MODEL)) length(models) + 1 - match(model, models)

repeats <- read_source("results/summary/model_performance_by_repeat.csv")
paired <- read_source("results/summary/paired_differences_by_repeat.csv")
tuning <- read_source("results/summary/inner_tuning_grid_summary.csv")
within <- read_source("results/summary/within_histology_performance_by_repeat.csv")
cohort <- read_source("data/processed/analysis_cohort.csv")
sensitivity <- read_source("data/processed/endpoint_sensitivity_cohort.csv")
check("primary cohort and annotation coverage", nrow(cohort) == 656 && sum(cohort$raw_cn > 0) == 148 &&
        !anyNA(cohort$log_cgc_oncogenes) && !anyNA(cohort$log_enhancer_density))
check("three primary repeat values for six model policies", all(table(repeats$feature_set[repeats$mode == "primary"]) == 3L) &&
        setequal(repeats$feature_set, names(MODEL)))
check("one endpoint sensitivity repeat for each policy", all(table(repeats$feature_set[repeats$mode == "sensitivity"]) == 1L))
check("no duplicate repeat metrics", !anyDuplicated(repeats[c("mode", "repeat_id", "feature_set")]))
check("finite held-out metrics", all(is.finite(repeats$uno_c)) && all(is.finite(repeats$ibs)))
means <- aggregate(cbind(uno_c, ibs) ~ mode + feature_set, repeats, mean)

# 1. Show all repeated held-out scores and descriptive means without intervals.
performance_panel <- function(d, s, metric, title, limits, show_labels = TRUE, show_repeat = TRUE) {
  d$y <- model_y(d$feature_set) + (d$repeat_id - 2) * .105
  s$y <- model_y(s$feature_set)
  label_x <- limits[2] + diff(limits) * .045
  ticks <- pretty(limits, n = 4); ticks <- ticks[ticks >= limits[1] & ticks <= limits[2]]
  p <- ggplot() +
    geom_hline(yintercept = seq(1, 6), colour = GRID, linewidth = .35)
  if (show_repeat) p <- p + geom_point(data = d,
    aes(x = .data[[metric]], y = y, colour = feature_set), size = 2.5, alpha = .55)
  p + geom_point(data = s, aes(x = .data[[metric]], y = y, colour = feature_set), shape = 18, size = 4.8) +
    geom_text(data = s, aes(x = label_x, y = y, label = sprintf("%.3f", .data[[metric]])),
              hjust = 0, size = 3.7, colour = INK) +
    scale_colour_manual(values = COL, guide = "none") +
    scale_y_continuous(breaks = 6:1, labels = if (show_labels) MODEL else rep("", 6), limits = c(.55, 6.45)) +
    scale_x_continuous(breaks = ticks, labels = scales::label_number(accuracy = .001),
                       limits = c(limits[1], label_x + diff(limits) * .25), expand = expansion(0)) +
    labs(title = title, x = if (metric == "uno_c") "Uno-style C-index (higher is better)" else "Integrated Brier score (lower is better)", y = NULL) +
    theme(panel.grid = element_blank(), axis.text.y = element_text(size = 12), axis.ticks.y = element_blank())
}
primary <- repeats[repeats$mode == "primary", ]; primary_mean <- means[means$mode == "primary", ]
pc <- performance_panel(primary, primary_mean, "uno_c", "A   Survival discrimination", expand_range(primary$uno_c))
pi <- performance_panel(primary, primary_mean, "ibs", "B   Survival probability error", expand_range(primary$ibs), FALSE)
plots[["01_heldout_performance"]] <- page(pc | pi, "Held-out performance across biological feature sets",
  "Nested five-fold evaluation repeated three times in the same 656-patient cohort",
  "Small dots: three repeat-level means across outer folds. Diamonds and labels: mean across repeats. These are not confidence intervals.\nAll models contain age, sex and cancer type. Inner-selected policy chooses the feature set using inner validation only.", 1)
source_table(primary, "01_heldout_repeat_values"); source_table(primary_mean, "01_heldout_means")

# 2. Exact endpoint positions, including very small changes; no fake spacing.
pp <- paired[paired$mode == "primary", ]
comparisons <- c("M2-M1", "M3-M2", "M4-M2", "M5-M2")
titles <- c("A   Add ecDNA copy number", "B   Add oncogene cargo beyond CN",
            "C   Add enhancer density beyond CN", "D   Add both features beyond CN")
check("four paired comparisons and three repeats", setequal(pp$comparison, comparisons) && all(table(pp$comparison) == 3L))
limits <- expand_range(c(pp$reference_c, pp$added_c), .12)
delta_x <- limits[2] + diff(limits) * .17
paired_ticks <- pretty(limits, n = 4)
paired_ticks <- paired_ticks[paired_ticks >= limits[1] & paired_ticks <= limits[2]]
panel_list <- lapply(seq_along(comparisons), function(i) {
  d <- pp[pp$comparison == comparisons[i], ]; d <- d[order(d$repeat_id), ]
  d$y <- 4.5 - d$repeat_id; d$label <- paste("Repeat", d$repeat_id)
  z <- d[1, ]; z$reference_c <- mean(d$reference_c); z$added_c <- mean(d$added_c)
  z$delta_c <- mean(d$delta_c); z$delta_ibs <- mean(d$delta_ibs); z$repeat_id <- NA
  z$y <- .25; z$label <- "Mean"; d <- rbind(d, z)
  source_table(d, paste0("02_dumbbell_", comparisons[i]))
  ggplot(d) + annotate("rect", xmin = -Inf, xmax = Inf, ymin = -.12, ymax = .63, fill = "#F0F4F7") +
    geom_segment(aes(x = reference_c, xend = added_c, y = y, yend = y), colour = LINK, linewidth = 1.1) +
    geom_point(aes(reference_c, y, colour = reference), shape = 1, size = 3.6, stroke = 1.2) +
    geom_point(aes(added_c, y, colour = added), shape = 18, size = 4) +
    geom_text(aes(x = delta_x, y = y, label = sprintf("%+.4f", delta_c)), size = 3.7, colour = INK) +
    annotate("text", x = delta_x, y = 4.05, label = "Change", size = 3.5, fontface = "bold", colour = MUTED) +
    scale_colour_manual(values = COL, guide = "none") +
    scale_y_continuous(breaks = d$y, labels = d$label, limits = c(-.15, 4.25), expand = expansion(0)) +
    scale_x_continuous(breaks = paired_ticks, labels = scales::label_number(accuracy = .001),
      limits = c(limits[1], delta_x + diff(limits) * .23), expand = expansion(0)) +
    labs(title = titles[i], subtitle = paste(MODEL[d$added[1]], "versus", MODEL[d$reference[1]]),
         x = "Held-out C-index", y = NULL) + theme(panel.grid.major.y = element_blank(),
          plot.subtitle = element_text(size = 10.5), plot.title = element_text(size = 14), axis.text.y = element_text(size = 11))
})
plots[["02_paired_dumbbell_comparisons"]] <- page(wrap_plots(panel_list, ncol = 2),
  "Does each biological addition improve the same held-out patients?",
  "Within-repeat comparisons use identical outer folds and evaluation horizons",
  "Open circle: reference model. Filled diamond: expanded model. Change = expanded minus reference C-index.\nThe mean row summarizes three overlapping-cohort repetitions; it is descriptive, not an independent-replicate significance test.", 2)

# 3. Raw biological measurements, not survival associations or functional claims.
bio <- cohort[cohort$raw_cn > 0, c("id", "histology", "raw_cn", "cgc_oncogene_n", "direct_enhancer_density_per_mb", "direct_ecdna_union_bp")]
bio$x <- log2(bio$raw_cn); bio$density_y <- log2(1 + bio$direct_enhancer_density_per_mb)
check("biology plot complete", nrow(bio) == 148 && all(is.finite(bio$density_y)) && all(is.finite(bio$cgc_oncogene_n)))
cn_breaks <- c(5, 10, 20, 50, 100, 200, 500)
bio_scales <- list(scale_colour_manual(values = HCOL, breaks = names(HIST), labels = HIST, name = NULL),
  scale_x_continuous(breaks = log2(cn_breaks), labels = cn_breaks, expand = expansion(mult = .06)),
  guides(colour = guide_legend(nrow = 2, override.aes = list(alpha = 1, size = 3))))
bg <- ggplot(bio, aes(x, cgc_oncogene_n, colour = histology)) +
  geom_point(position = position_jitter(width = 0, height = .10, seed = 771), size = 2.6, alpha = .7) + bio_scales +
  scale_y_continuous(breaks = scales::breaks_pretty(5), expand = expansion(mult = c(.06, .10))) +
  labs(title = "A   Oncogene cargo", subtitle = "Unique CGC oncogenes carried by reconstructed ecDNA",
    x = "Maximum ecDNA copy number (logarithmic scale)", y = "Number of CGC oncogenes")
density_breaks <- c(0, 5, 10, 25, 50, 100, 250)
be <- ggplot(bio, aes(x, density_y, colour = histology)) + geom_point(size = 2.6, alpha = .7) + bio_scales +
  scale_y_continuous(breaks = log2(1 + density_breaks), labels = density_breaks, expand = expansion(mult = .07)) +
  labs(title = "B   Reference enhancer density", subtitle = "FANTOM5 overlaps within the union of ecDNA intervals",
    x = "Maximum ecDNA copy number (logarithmic scale)", y = "Enhancers per Mb (log2[1 + density] scale)")
plots[["03_biological_feature_distributions"]] <- page(bg | be,
  "Copy number, oncogene cargo and enhancer architecture",
  "One point per recorded ecDNA-positive patient (n = 148); both annotations use GRCh37 coordinates",
  "CGC = COSMIC Cancer Gene Census. Enhancer density counts unique FANTOM5 intervals per Mb of nonduplicated ecDNA genomic span.\nCargo points are jittered vertically by at most 0.10 for visibility. Reference overlap does not demonstrate tumour-specific enhancer activity.", 3)
source_table(bio, "03_carrier_biological_measurements")

# 4. One scale across all 90 cells; tuning scores are not outer-test scores.
grid <- tuning[tuning$mode == "primary", ]
check("complete primary tuning grid", nrow(grid) == 90L && all(is.finite(grid$uno_c)))
grid$model <- factor(SHORT[grid$feature_set], levels = SHORT)
grid$mtry_label <- factor(ifelse(grid$mtry_rule == "all", "All", grid$mtry_rule), levels = c("1", "2", "All"))
grid$node <- factor(grid$nodesize, levels = c(60, 20, 5))
grid$split <- factor(paste0(grid$nsplit, " candidate\ncut-point", ifelse(grid$nsplit == 1, "", "s")),
                     levels = c("1 candidate\ncut-point", "10 candidate\ncut-points"))
heat_limits <- range(grid$uno_c); threshold <- heat_limits[1] + .6 * diff(heat_limits)
grid$text_colour <- ifelse(grid$uno_c > threshold, "white", INK)
gh <- ggplot(grid, aes(mtry_label, node, fill = uno_c)) + geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%.3f", uno_c), colour = text_colour), size = 3.55, fontface = "bold") +
  scale_colour_identity() +
  scale_fill_gradientn(colours = c("#F0F5F8", "#B8CEDB", "#719CB4", "#245F86"), limits = heat_limits,
    labels = scales::label_number(accuracy = .001), name = "Mean inner C-index") +
  facet_grid(split ~ model) + scale_x_discrete(expand = expansion(0)) + scale_y_discrete(expand = expansion(0)) +
  labs(x = "Candidate predictors at each split (mtry)", y = "Minimum terminal node size") +
  theme(panel.grid = element_blank(), panel.spacing = grid::unit(10, "pt"),
    strip.text.y = element_text(angle = 0, size = 11), axis.text = element_text(size = 11)) +
  guides(fill = guide_colourbar(title.position = "top", barwidth = grid::unit(180, "pt"), barheight = grid::unit(8, "pt")))
plots[["04_inner_validation_tuning_surface"]] <- page(wrap_plots(gh),
  "How tree settings interact with biological feature content",
  "Each tile averages inner-validation C-index; the same color scale applies across models and settings",
  "Each setting is evaluated in 45 inner folds (3 repetitions x 5 outer folds x 3 inner folds). These are tuning scores, not final test performance.\nAll means all available predictors: 3 / 4 / 5 / 5 / 6 for M1 / M2 / M3 / M4 / M5. Each forest uses 500 trees.", 4)
source_table(grid, "04_inner_tuning_scores")

# 5. Within-histology scores retain repeat-level values and their sample support.
wh <- within[within$mode == "primary", ]
check("within-histology model inventory", setequal(wh$feature_set, names(MODEL)[1:5]) && setequal(wh$histology, names(HIST)))
hist_counts <- do.call(rbind, lapply(names(HIST), function(h) {
  z <- cohort[cohort$histology == h, ]
  data.frame(histology = h, patients = nrow(z), deaths = sum(z$event), positive = sum(z$raw_cn > 0))
}))
hist_counts$panel <- sprintf("%s\nn = %d; deaths = %d; ecDNA+ = %d", HIST[hist_counts$histology],
                             hist_counts$patients, hist_counts$deaths, hist_counts$positive)
wh <- merge(wh, hist_counts, by = "histology", all.x = TRUE)
wh$panel <- factor(wh$panel, levels = hist_counts$panel)
wh$y <- model_y(wh$feature_set, names(MODEL)[1:5]) + (wh$repeat_id - 2) * .11
wm <- do.call(rbind, lapply(split(wh, interaction(wh$histology, wh$feature_set, drop = TRUE)), function(z) {
  data.frame(histology = z$histology[1], feature_set = z$feature_set[1], panel = as.character(z$panel[1]),
    uno_c = if (any(is.finite(z$uno_c))) mean(z$uno_c[is.finite(z$uno_c)]) else NA_real_,
    evaluable_repeats = sum(is.finite(z$uno_c)), min_evaluable_folds = min(z$evaluable_folds))
}))
wm$panel <- factor(wm$panel, levels = hist_counts$panel); wm$y <- model_y(wm$feature_set, names(MODEL)[1:5])
wx <- expand_range(c(wh$uno_c, .5), .08, .03)
ph <- ggplot() + geom_vline(xintercept = .5, colour = LINK, linetype = "dashed", linewidth = .4) +
  geom_point(data = wh[is.finite(wh$uno_c), ], aes(uno_c, y, colour = feature_set), size = 1.75, alpha = .40) +
  geom_point(data = wm[is.finite(wm$uno_c), ], aes(uno_c, y, colour = feature_set), shape = 18, size = 3.6) +
  facet_wrap(~panel, ncol = 3) + scale_colour_manual(values = COL, guide = "none") +
  scale_y_continuous(breaks = 5:1, labels = names(MODEL)[1:5], limits = c(.6, 5.4)) +
  scale_x_continuous(limits = wx, breaks = scales::breaks_pretty(4), labels = scales::label_number(accuracy = .01)) +
  labs(x = "Within-cancer C-index at a common fold-specific horizon", y = NULL) +
  theme(panel.grid.major.y = element_blank(), strip.text = element_text(size = 11, lineheight = 1.15), axis.text = element_text(size = 10.7))
plots[["05_within_cancer_performance"]] <- page(wrap_plots(ph),
  "Within-cancer performance needs cautious interpretation",
  "Exploratory subgroup evaluation: the smaller cancers have limited patient and comparable-pair support",
  "Dots: repeat-level scores; diamonds: means. Fold scores use comparable-pair weights within each cancer. No subgroup confidence intervals are implied.\nMedulloblastoma: 4/5 evaluable folds in repeats 1-2 and 5/5 in repeat 3; only 8, 7 and 8 deaths contribute comparable pairs.\nThese are pooled-forest predictions, not cancer-specific models. M1 clinical; M2 + CN; M3 + cargo; M4 + enhancers; M5 + both.", 5)
source_table(wh, "05_within_cancer_repeat_values"); source_table(wm, "05_within_cancer_means"); source_table(hist_counts, "05_within_cancer_patient_support")

# 6. Distinct panels and no connecting lines: these cohorts are not paired runs.
sens <- repeats[repeats$mode == "sensitivity", ]; sens_mean <- means[means$mode == "sensitivity", ]
endpoint_limits <- expand_range(repeats$uno_c)
ep <- performance_panel(primary, primary_mean, "uno_c", sprintf("A   Primary: %d patients; %d deaths", nrow(cohort), sum(cohort$event)), endpoint_limits)
es <- performance_panel(sens, sens_mean, "uno_c", sprintf("B   Endpoint sensitivity: %d patients; %d deaths", nrow(sensitivity), sum(sensitivity$event)), endpoint_limits, FALSE, FALSE)
plots[["06_endpoint_sensitivity"]] <- page(ep | es,
  "Endpoint sensitivity in a separately evaluated cohort",
  sprintf("Sensitivity analysis excludes %d patients with discordant endpoint fields; both panels use the same C-index scale", nrow(cohort) - nrow(sensitivity)),
  "Primary: three repeated five-fold evaluations (small dots) and their mean (diamond). Sensitivity: one five-fold evaluation (diamond).\nCohorts and splits differ. The panels are descriptive robustness checks, not paired effect estimates or independent replication.", 6)
source_table(repeats, "06_endpoint_comparison_repeat_values"); source_table(means, "06_endpoint_comparison_means")

# The main agent performs visual QA after this renderer finishes.
check("six planned figures", length(plots) == 6L)
vector_pdf <- function(filename, width, height, bg = "white", ...) {
  if (identical(Sys.info()[["sysname"]], "Darwin")) {
    grDevices::quartz(type = "pdf", file = filename, width = width, height = height, family = "Helvetica", bg = bg)
  } else {
    grDevices::pdf(file = filename, width = width, height = height, family = "Helvetica", bg = bg, onefile = TRUE, useDingbats = FALSE)
  }
}
highres_png <- function(filename, width, height, bg = "white", ...) {
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(filename, width = 4000, height = 2250, units = "px", res = 300, background = bg)
  } else {
    grDevices::png(filename, width = 4000, height = 2250, units = "px", res = 300,
                   type = if (identical(Sys.info()[["sysname"]], "Darwin")) "quartz" else getOption("bitmapType"), bg = bg)
  }
}
for (name in names(plots)) {
  message("Rendering ", name)
  withCallingHandlers({
    ggsave(file.path(out, paste0(name, ".pdf")), plots[[name]], width = 40/3, height = 7.5, device = vector_pdf, bg = "white")
    ggsave(file.path(out, paste0(name, ".png")), plots[[name]], width = 40/3, height = 7.5, device = highres_png, bg = "white")
  }, warning = function(w) {
    if (grepl("Removed|outside.*scale", conditionMessage(w))) stop(name, ": unexpectedly dropped plotting data: ", conditionMessage(w))
  })
  check(paste(name, "exported without dropped-data warnings"), TRUE)
}
vector_pdf(file.path(out, "RSF_biological_expansion_figure_book.pdf"), width = 40/3, height = 7.5)
for (p in plots) print(p)
grDevices::dev.off()
current_hashes <- unname(tools::md5sum(inputs))
check("all statistical inputs unchanged", identical(hashes, current_hashes))
write.csv(data.frame(path = inputs, md5_before = hashes, md5_after = current_hashes), file.path(audit, "input_integrity.csv"), row.names = FALSE)
write.csv(do.call(rbind, checks), file.path(audit, "figure_validation.csv"), row.names = FALSE)
write.csv(data.frame(figure = names(plots), width_in = 40/3, height_in = 7.5, png_width = 4000, png_height = 2250),
          file.path(audit, "figure_manifest.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(audit, "sessionInfo.txt"))
message("Complete: six vector PDFs, six 4000 x 2250 PNGs, one six-page vector PDF book, and source-data tables.")
