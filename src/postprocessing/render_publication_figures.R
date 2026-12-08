#!/usr/bin/env Rscript
# Publication-style figures drawn from completed results only.
# No model is fitted, tuned or re-evaluated here, and no input file is changed.
# Usage from the project root:
#   Rscript src/postprocessing/render_publication_figures.R .
# Optional arguments 2 and 3 override the figure and source-data directories.
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[1] else ".", mustWork = TRUE)
out <- if (length(args) >= 2) args[2] else file.path(root, "figures/publication_v1")
audit <- if (length(args) >= 3) args[3] else file.path(root, "results/figure_publication_v1")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(audit, "source_data"), recursive = TRUE, showWarnings = FALSE)

inputs <- character(); input_hashes <- character(); checks <- list(); figures <- list()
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

# ---------------------------------------------------------------- style ------
# Sizes follow common journal specifications: 183 mm full width, Helvetica,
# 6-7 pt text, 9 pt bold lower-case panel letters, hairline axes.
FULL_WIDTH_MM <- 183
INK <- "#191919"; INK2 <- "#666666"; GRID <- "#e7e7e7"; AXIS <- "#c2c2c2"; LINK <- "#c2c2c2"
MODEL_COL <- c(clinical = "#257de0", clinical_ecdna = "#f47230")   # validated pair (colour-vision safe)
MODEL_SHAPE <- c(clinical = 21, clinical_ecdna = 23)                # shape repeats the colour coding
MODEL_SIZE <- c(clinical = 2.5, clinical_ecdna = 1.75)              # a coincident pair stays visible: diamond inside circle
MODEL_LAB <- c(clinical = "Clinical", clinical_ecdna = "Clinical + ecDNA CN")
RAMP3 <- c("#84b9f3", "#257de0", "#0e3d7e")                         # one-hue ordinal ramp, light to dark
RAMP_SHAPE <- c(21, 24, 22)
ONE <- "#257de0"; QUIET <- "#d4d4d4"
PT <- 1 / ggplot2::.pt                # text size in points -> ggplot text size
lw <- function(points) points / 2.134 # line width in points -> ggplot linewidth
MECH <- c(null = "No added CN effect", smooth = "Broad CN effect", context = "Melanoma-specific CN effect")
HIST <- c("CNS-GBM" = "Glioblastoma", "CNS-Medullo" = "Medulloblastoma", "Eso-AdenoCA" = "Esophageal",
          "Ovary-AdenoCA" = "Ovarian", "Panc-AdenoCA" = "Pancreatic", "Skin-Melanoma" = "Melanoma")
N_PREDICTORS <- c(clinical = 3L, clinical_ecdna = 4L)

theme_pub <- function(grid = c("y", "x", "none")) {
  grid <- match.arg(grid)
  t <- theme_minimal(base_size = 7, base_family = "Helvetica") + theme(
    text = element_text(colour = INK),
    axis.title = element_text(size = 7, colour = INK),
    axis.title.x = element_text(margin = margin(t = 3)), axis.title.y = element_text(margin = margin(r = 3)),
    axis.text = element_text(size = 6, colour = INK2),
    axis.line = element_line(colour = AXIS, linewidth = lw(0.5)),
    axis.ticks = element_line(colour = AXIS, linewidth = lw(0.5)), axis.ticks.length = grid::unit(1.5, "pt"),
    panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID, linewidth = lw(0.4)),
    strip.text = element_text(size = 7, colour = INK, hjust = 0, margin = margin(b = 3)),
    strip.text.y = element_text(size = 7, colour = INK, angle = 270, hjust = 0.5, margin = margin(l = 3)),
    strip.background = element_blank(), panel.spacing = grid::unit(9, "pt"),
    legend.position = "top", legend.justification = "left", legend.direction = "horizontal",
    legend.title = element_text(size = 6.5, colour = INK2), legend.text = element_text(size = 6.5, colour = INK),
    legend.key.height = grid::unit(8, "pt"), legend.key.width = grid::unit(13, "pt"),
    legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 0, 0), legend.box.spacing = grid::unit(3, "pt"),
    plot.tag = element_text(size = 9, face = "bold", colour = INK), plot.tag.position = c(0.005, 0.995),
    plot.margin = margin(5, 5, 3, 5), plot.background = element_rect(fill = "white", colour = NA))
  if (grid == "y") t <- t + theme(panel.grid.major.x = element_blank())
  if (grid == "x") t <- t + theme(panel.grid.major.y = element_blank())
  if (grid == "none") t <- t + theme(panel.grid.major = element_blank())
  t
}
tag <- function(letter) labs(tag = letter)
NO_Y <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
MINUS <- function(x) sub("-", "\u2212", x, fixed = TRUE)
E3 <- function(x) MINUS(format(x * 1000, trim = TRUE))   # axis labels in units of 10^-3
NUM <- function(x) MINUS(format(x, trim = TRUE))
mean_ci <- function(v) { m <- mean(v); h <- stats::qt(.975, length(v) - 1) * stats::sd(v) / sqrt(length(v)); c(mean = m, lo = m - h, hi = m + h) }
mtry_label <- function(mtry, feature_set) ifelse(mtry == N_PREDICTORS[feature_set], "all", as.character(mtry))
flatten <- function(a) { d <- do.call(data.frame, a); names(d) <- sub("^.*[.]", "", names(d)); d }

# Factorial "interaction plot": one line per mtry level across nodesize.
interaction_panel <- function(d, ylab, range_note = TRUE) {
  d$nodesize <- factor(d$nodesize, levels = c(5, 20, 60)); d$mtry_lab <- factor(d$mtry_lab, levels = c("1", "2", "all"))
  pd <- position_dodge(width = 0.38)
  ggplot(d, aes(nodesize, mean, group = mtry_lab)) +
    geom_linerange(aes(ymin = lo, ymax = hi, colour = mtry_lab), position = pd, linewidth = lw(0.5), alpha = .45, show.legend = FALSE) +
    geom_line(aes(colour = mtry_lab), position = pd, linewidth = lw(1)) +
    geom_point(aes(fill = mtry_lab, shape = mtry_lab), position = pd, colour = "white", size = 1.9, stroke = .35) +
    scale_colour_manual(values = setNames(RAMP3, c("1", "2", "all")), name = "Candidate predictors per split (mtry)") +
    scale_fill_manual(values = setNames(RAMP3, c("1", "2", "all")), name = "Candidate predictors per split (mtry)") +
    scale_shape_manual(values = setNames(RAMP_SHAPE, c("1", "2", "all")), name = "Candidate predictors per split (mtry)") +
    labs(x = "nodesize", y = ylab) + theme_pub("y")
}

# Paired horizontal "dumbbell" rows: clinical versus clinical + ecDNA CN.
dumbbell_panel <- function(d, xlab, breaks, digits = 2) {
  long <- rbind(data.frame(d[c("panel", "row")], model = "clinical", value = d$clinical),
                data.frame(d[c("panel", "row")], model = "clinical_ecdna", value = d$ecdna))
  long$model <- factor(long$model, levels = names(MODEL_LAB))
  ggplot() +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.5, ymax = 1.5, fill = "#f4f4f4") +
    geom_segment(data = d, aes(x = clinical, xend = ecdna, y = row, yend = row), colour = LINK, linewidth = lw(1.1)) +
    geom_point(data = long, aes(value, row, fill = model, shape = model, size = model), colour = "white", stroke = .35) +
    scale_fill_manual(values = MODEL_COL, labels = MODEL_LAB, name = NULL) +
    scale_shape_manual(values = MODEL_SHAPE, labels = MODEL_LAB, name = NULL) +
    scale_size_manual(values = MODEL_SIZE, labels = MODEL_LAB, name = NULL) +
    scale_x_continuous(labels = scales::label_number(accuracy = 10^-digits), breaks = breaks) +
    facet_wrap(~panel, nrow = 1) + labs(x = xlab, y = NULL) + theme_pub("x") + theme(panel.spacing = grid::unit(12, "pt"))
}

# --------------------------------------------------------------- figure 1 ----
cohort <- read_source("data/processed/analysis_cohort.csv")
check("cohort size", nrow(cohort) == 656 && sum(cohort$event) == 414)
cohort$cancer <- unname(HIST[cohort$histology]); check("histology labels", !anyNA(cohort$cancer))
ord <- names(sort(table(cohort$cancer)))
cohort$cancer <- factor(cohort$cancer, levels = ord)
f1a <- as.data.frame(table(cancer = cohort$cancer, status = ifelse(cohort$event == 1, "Died", "Censored")))
f1a$status <- factor(f1a$status, levels = c("Censored", "Died"))
f1tot <- as.data.frame(table(cancer = cohort$cancer)); names(f1tot)[2] <- "n"
p1a <- ggplot(f1a, aes(Freq, cancer)) +
  geom_col(aes(fill = status), width = .44, colour = "white", linewidth = lw(0.8)) +
  geom_text(data = f1tot, aes(n, cancer, label = n), hjust = -0.3, size = 6 * PT, colour = INK) +
  scale_fill_manual(values = c(Died = ONE, Censored = QUIET), breaks = c("Died", "Censored"), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, .14)), breaks = seq(0, 250, 50)) +
  labs(x = "Patients", y = NULL) + tag("a") + theme_pub("x") + theme(legend.key.width = grid::unit(8, "pt"))
f1b <- aggregate(cbind(positive = cohort$raw_cn > 0, n = 1) ~ cancer, cohort, sum); f1b$share <- f1b$positive / f1b$n
check("ecDNA-positive count", sum(f1b$positive) == 148)
p1b <- ggplot(f1b, aes(share, cancer)) + geom_col(width = .44, fill = ONE) +
  geom_text(aes(label = sprintf("%d/%d", positive, n)), hjust = -0.18, size = 6 * PT, colour = INK) +
  scale_x_continuous(labels = scales::label_percent(), limits = c(0, 1.02), breaks = seq(0, 1, .25), expand = expansion(0)) +
  labs(x = "ecDNA-positive patients", y = NULL) + tag("b") + theme_pub("x") + NO_Y
f1c <- cohort[cohort$raw_cn > 0, c("cancer", "raw_cn")]
f1med <- aggregate(raw_cn ~ cancer, f1c, median)
p1c <- ggplot(f1c, aes(raw_cn, cancer)) +
  geom_point(position = position_jitter(height = .17, width = 0, seed = 7), shape = 21, fill = ONE, colour = "white", stroke = .25, size = 1.35, alpha = .85) +
  geom_segment(data = f1med, aes(x = raw_cn, xend = raw_cn, y = as.numeric(cancer) - .33, yend = as.numeric(cancer) + .33), colour = INK, linewidth = lw(1)) +
  scale_x_log10(breaks = c(5, 10, 20, 50, 100, 200, 500)) +
  labs(x = "Maximum ecDNA copy number (log scale)", y = NULL) + tag("c") + theme_pub("x") + NO_Y
source_table(f1a, "fig1a_patients_by_outcome"); source_table(f1b, "fig1b_ecdna_positive_share"); source_table(f1c, "fig1c_copy_number_positive_patients")
figures[["Figure_1_cohort"]] <- list(plot = p1a + p1b + p1c + plot_layout(widths = c(1.2, .95, 1.25)), height = 56)

# --------------------------------------------------------------- figure 2 ----
inner_summary <- function(relative) {
  inner <- read_source(relative)
  check(paste("complete inner grid", relative), nrow(inner) == 540 && all(inner$status == "ok"))
  inner$mtry_lab <- mtry_label(inner$mtry, inner$feature_set)
  fold <- aggregate(uno_c ~ feature_set + outer_fold + nodesize + mtry_lab + nsplit, inner, mean)
  s <- flatten(aggregate(uno_c ~ feature_set + nodesize + mtry_lab + nsplit, fold, function(v) c(mean = mean(v), lo = min(v), hi = max(v))))
  s$model <- factor(MODEL_LAB[s$feature_set], levels = MODEL_LAB)
  s$nsplit_lab <- factor(paste("nsplit =", s$nsplit), levels = c("nsplit = 1", "nsplit = 10"))
  s
}
f2a <- inner_summary("results/full_v1/real_inner_scores.csv")
grid_means <- read_source("results/combined_review/inner_grid_means.csv")
check("inner means match the frozen grid table", {
  g <- grid_means[grid_means$analysis == "primary", ]
  k1 <- paste(f2a$feature_set, f2a$nodesize, ifelse(f2a$mtry_lab == "all", N_PREDICTORS[f2a$feature_set], f2a$mtry_lab), f2a$nsplit)
  k2 <- paste(g$feature_set, g$nodesize, g$mtry, g$nsplit); mcol <- intersect(c("mean_uno_c", "mean_inner_uno_c", "uno_c"), names(g))[1]
  length(mcol) == 1 && !is.na(mcol) && all(k1 %in% k2) && max(abs(f2a$mean - g[[mcol]][match(k1, k2)])) < 1e-12 })
c_limits <- c(floor(min(f2a$lo) * 100) / 100, ceiling(max(f2a$hi) * 100) / 100)
p2a <- interaction_panel(f2a, "Inner-validation C-index") + facet_grid(model ~ nsplit_lab) +
  scale_y_continuous(limits = c_limits, breaks = scales::breaks_pretty(5), labels = scales::label_number(accuracy = .01)) + tag("a")
outer <- read_source("results/full_v1/real_outer_metrics.csv"); check("ten outer models", nrow(outer) == 10 && all(outer$status == "ok"))
outer$setting <- sprintf("%d / %s / %d", outer$nodesize, mtry_label(outer$mtry, outer$feature_set), outer$nsplit)
f2b <- as.data.frame(table(setting = outer$setting, feature_set = outer$feature_set), stringsAsFactors = FALSE)
f2b$model <- factor(MODEL_LAB[f2b$feature_set], levels = MODEL_LAB)
f2b$setting <- factor(f2b$setting, levels = names(sort(tapply(f2b$Freq, f2b$setting, sum))))
p2b <- ggplot(f2b, aes(Freq, setting)) + geom_col(width = .36, fill = "#9a9a9a") +
  geom_text(aes(label = Freq), hjust = -0.6, size = 6 * PT, colour = INK) +
  scale_x_continuous(limits = c(0, 5.6), breaks = 0:5, expand = expansion(0)) + facet_wrap(~model, nrow = 1) +
  labs(x = "Outer folds selecting the setting (of 5)", y = "nodesize / mtry / nsplit") + tag("b") + theme_pub("x")
opt <- read_source("results/combined_review/training_optimism_by_fold.csv"); opt <- opt[opt$analysis == "primary", ]
check("optimism rows", nrow(opt) == 10)
f2c <- rbind(data.frame(feature_set = opt$feature_set, row = paste("Fold", opt$outer_fold), training = opt$apparent_uno_c, heldout = opt$uno_c),
  flatten(aggregate(cbind(training = apparent_uno_c, heldout = uno_c) ~ feature_set, opt, mean)) |> transform(row = "Mean"))
f2c$model <- factor(MODEL_LAB[f2c$feature_set], levels = MODEL_LAB)
f2c$row <- factor(f2c$row, levels = c("Mean", paste("Fold", 5:1)))
f2c_long <- rbind(data.frame(f2c[c("model", "row")], data = "Training patients", value = f2c$training),
                  data.frame(f2c[c("model", "row")], data = "Held-out fold", value = f2c$heldout))
f2c_long$data <- factor(f2c_long$data, levels = c("Held-out fold", "Training patients"))
p2c <- ggplot() + annotate("rect", xmin = -Inf, xmax = Inf, ymin = .5, ymax = 1.5, fill = "#f4f4f4") +
  geom_segment(data = f2c, aes(x = heldout, xend = training, y = row, yend = row), colour = LINK, linewidth = lw(1.1)) +
  geom_point(data = f2c_long, aes(value, row, fill = data), shape = 21, colour = INK2, size = 1.9, stroke = .45) +
  scale_fill_manual(values = c("Held-out fold" = INK2, "Training patients" = "white"), name = NULL) +
  scale_x_continuous(breaks = scales::breaks_pretty(4), labels = scales::label_number(accuracy = .01)) + facet_wrap(~model, nrow = 1) +
  labs(x = "C-index of the selected forest", y = NULL) + tag("c") + theme_pub("x")
source_table(f2a, "fig2a_inner_validation_by_setting"); source_table(f2b, "fig2b_selected_settings"); source_table(f2c, "fig2c_training_vs_heldout")
figures[["Figure_2_tuning_patient_data"]] <- list(plot = (p2a | (p2b / p2c + plot_layout(heights = c(.8, 1.25)))) + plot_layout(widths = c(1.22, 1)), height = 112)

# --------------------------------------------------------------- figure 3 ----
sim <- read_source("results/full_v1/simulation_metrics.csv")
check("complete simulation grid", nrow(sim) == 1140 && all(sim$status == "ok"))
full <- sim[sim$feature_set == "clinical_ecdna", ]; full$mtry_lab <- mtry_label(full$mtry, full$feature_set)
f3a <- flatten(aggregate(oracle_ise ~ mechanism + nodesize + mtry_lab + nsplit, full, mean_ci))
f3a$mech <- factor(MECH[f3a$mechanism], levels = MECH); f3a$nsplit_lab <- factor(paste("nsplit =", f3a$nsplit), levels = c("nsplit = 1", "nsplit = 10"))
p3a <- interaction_panel(f3a, expression("Error against the true survival curves (" %*% 10^-3 * ")")) + facet_grid(nsplit_lab ~ mech) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, .05)), breaks = seq(0, .025, .005), labels = E3) + tag("a")
contrasts <- read_source("results/full_v1/simulation_parameter_contrasts.csv"); check("fifteen contrasts", nrow(contrasts) == 15)
CON <- c(nodesize_5_minus_60 = "nodesize 5 vs 60", nodesize_20_minus_60 = "nodesize 20 vs 60", mtry_1_minus_4 = "mtry 1 vs all",
         mtry_2_minus_4 = "mtry 2 vs all", nsplit_10_minus_1 = "nsplit 10 vs 1")
check("contrast labels", all(contrasts$contrast %in% names(CON)))
contrasts$label <- factor(CON[contrasts$contrast], levels = rev(CON)); contrasts$mech <- factor(MECH[contrasts$mechanism], levels = MECH)
contrasts$family <- factor(ifelse(contrasts$p_holm_15 < .05, "Holm-adjusted P < 0.05", "Holm-adjusted P \u2265 0.05"), levels = c("Holm-adjusted P < 0.05", "Holm-adjusted P \u2265 0.05"))
check("ten contrasts pass Holm", sum(contrasts$p_holm_15 < .05) == 10)
p3b <- ggplot(contrasts, aes(mean_difference_oracle_ise, label)) + geom_vline(xintercept = 0, colour = AXIS, linewidth = lw(0.6)) +
  geom_linerange(aes(xmin = ci95_lower, xmax = ci95_upper), colour = INK, linewidth = lw(0.7)) +
  geom_point(aes(fill = family), shape = 21, colour = INK, size = 1.9, stroke = .45) +
  scale_fill_manual(values = c(INK, "white"), name = NULL, drop = FALSE) + facet_wrap(~mech, nrow = 1, labeller = label_wrap_gen(width = 19)) +
  scale_x_continuous(breaks = c(-.004, 0, .004, .008), labels = E3, limits = c(-.0048, .0092)) +
  labs(x = expression("Difference in error (" %*% 10^-3 * "), first setting " - " second"), y = NULL) + tag("b") + theme_pub("x") +
  theme(panel.spacing = grid::unit(11, "pt"), strip.text = element_text(vjust = 0))
f3c <- flatten(aggregate(fit_seconds ~ nodesize + mtry_lab + nsplit, full, mean_ci))
f3c$nsplit_lab <- factor(paste("nsplit =", f3c$nsplit), levels = c("nsplit = 1", "nsplit = 10"))
p3c <- interaction_panel(f3c, "Time to fit one forest (s)") + facet_wrap(~nsplit_lab, nrow = 1) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, .06)), labels = scales::label_number(accuracy = .1)) + tag("c") + theme(legend.position = "none")
source_table(f3a, "fig3a_simulation_error_by_setting"); source_table(contrasts, "fig3b_parameter_contrasts"); source_table(f3c, "fig3c_fit_time_by_setting")
figures[["Figure_3_tuning_simulations"]] <- list(plot = p3a / ((p3b | p3c) + plot_layout(widths = c(1.75, 1))) + plot_layout(heights = c(1.55, 1)), height = 150)

# --------------------------------------------------------------- figure 4 ----
paired <- read_source("results/combined_review/paired_model_differences.csv")
check("paired rows", nrow(paired) == 10 && !anyDuplicated(paired[c("analysis", "outer_fold")]))
COHORT <- c(primary = "Primary cohort (n = 656)", sensitivity = "Endpoint sensitivity (n = 646)")
dumbbell_data <- function(metric) {
  d <- data.frame(analysis = paired$analysis, row = paste("Fold", paired$outer_fold),
                  clinical = paired[[paste0(metric, "_clinical")]], ecdna = paired[[paste0(metric, "_ecdna")]])
  d <- rbind(d, transform(flatten(aggregate(cbind(clinical, ecdna) ~ analysis, d, mean)), row = "Mean")[names(d)])
  d$panel <- factor(COHORT[d$analysis], levels = COHORT); d$row <- factor(d$row, levels = c("Mean", paste("Fold", 5:1))); d
}
f4a <- dumbbell_data("uno_c"); f4b <- dumbbell_data("ibs")
frozen <- read_source("results/combined_review/heldout_performance_summary.csv")
check("dumbbell means match the frozen summary", all(vapply(seq_len(nrow(frozen)), function(i) {
  m <- f4a[f4a$analysis == frozen$analysis[i] & f4a$row == "Mean", if (frozen$feature_set[i] == "clinical") "clinical" else "ecdna"]
  abs(m - frozen$mean_uno_c[i]) < 1e-12 }, logical(1))))
p4a <- dumbbell_panel(f4a, "Held-out C-index", seq(.62, .70, .02)) + tag("a")
p4b <- dumbbell_panel(f4b, "Held-out integrated Brier score", c(.15, .16, .17)) + tag("b") + NO_Y
matched <- read_source("results/combined_review/simulation_matched_model_differences.csv"); check("matched rows", nrow(matched) == 60)
matched$mech <- factor(MECH[matched$mechanism], levels = rev(MECH))
METRIC <- c("'C-index'", "'Error ('%*%10^-3*')'")       # facet strips are parsed as plotmath
f4c <- rbind(data.frame(mechanism = matched$mechanism, mech = matched$mech, replicate = matched$replicate, metric = METRIC[1], value = matched$delta_uno_c),
             data.frame(mechanism = matched$mechanism, mech = matched$mech, replicate = matched$replicate, metric = METRIC[2], value = matched$delta_oracle_ise * 1000))
f4c$metric <- factor(f4c$metric, levels = METRIC)
s4c <- flatten(aggregate(value ~ mech + metric, f4c, mean_ci))
p4c <- ggplot(f4c, aes(value, mech)) + geom_vline(xintercept = 0, colour = AXIS, linewidth = lw(0.6)) +
  geom_point(position = position_jitter(height = .16, width = 0, seed = 11), shape = 21, fill = "#b8b8b8", colour = "white", stroke = .25, size = 1.3) +
  geom_linerange(data = s4c, aes(x = mean, xmin = lo, xmax = hi, y = mech), colour = INK, linewidth = lw(0.9)) +
  geom_point(data = s4c, aes(mean, mech), shape = 23, fill = INK, colour = "white", size = 2.1, stroke = .35) +
  facet_wrap(~metric, nrow = 1, scales = "free_x", labeller = label_parsed) + scale_x_continuous(breaks = scales::breaks_pretty(4), labels = NUM) +
  labs(x = "Change after adding ecDNA CN, simulated outcomes", y = NULL) + tag("c") + theme_pub("x") + theme(panel.spacing = grid::unit(12, "pt"))
common <- read_source("results/combined_review/common_horizon_pooled_vs_within.csv"); common <- common[common$analysis == "primary", ]
check("common-horizon rows", nrow(common) == 10)
f4d <- rbind(data.frame(feature_set = common$feature_set, outer_fold = common$outer_fold, pairs = "All patient pairs", value = common$pooled_uno_c),
             data.frame(feature_set = common$feature_set, outer_fold = common$outer_fold, pairs = "Same cancer type", value = common$stratified_within_c))
f4d$model <- factor(f4d$feature_set, levels = names(MODEL_LAB)); f4d$pairs <- factor(f4d$pairs, levels = c("Same cancer type", "All patient pairs"))
f4d_mean <- aggregate(value ~ model + pairs, f4d, mean); pdv <- position_dodge(width = .5)
p4d <- ggplot(f4d, aes(value, pairs, group = model)) + geom_vline(xintercept = .5, colour = AXIS, linewidth = lw(0.6)) +
  geom_point(aes(fill = model, shape = model), position = pdv, colour = "white", size = 1.3, stroke = .2, alpha = .5) +
  geom_point(data = f4d_mean, aes(fill = model, shape = model), position = pdv, colour = "white", size = 2.4, stroke = .35) +
  scale_fill_manual(values = MODEL_COL, labels = MODEL_LAB, name = NULL) + scale_shape_manual(values = MODEL_SHAPE, labels = MODEL_LAB, name = NULL) +
  scale_x_continuous(breaks = seq(.5, .65, .05), labels = scales::label_number(accuracy = .01)) +
  labs(x = "C-index at a shared horizon", y = NULL) + tag("d") + theme_pub("x") + theme(legend.position = "none")
source_table(f4a, "fig4a_heldout_c_index"); source_table(f4b, "fig4b_heldout_brier")
source_table(f4c[c("mechanism", "replicate", "metric", "value")], "fig4c_simulation_changes"); source_table(s4c, "fig4c_summary"); source_table(f4d, "fig4d_pooled_vs_within")
top4 <- (p4a | p4b) + plot_layout(guides = "collect", widths = c(1.12, 1)) & theme(legend.position = "top", legend.justification = "left")
figures[["Figure_4_added_value_ecDNA"]] <- list(plot = wrap_elements(full = top4) / ((p4c | p4d) + plot_layout(widths = c(1.75, 1))) + plot_layout(heights = c(1.25, 1)), height = 114)

# ----------------------------------------------------- supplementary figures --
pilot <- read_source("results/pilot_verified/tree_pilot_metrics.csv"); check("pilot rows", nrow(pilot) == 9)
pilot_mean <- aggregate(cbind(survival_rmse_to_largest, fit_seconds) ~ ntree, pilot, mean)
tolerance <- 0.015
pilot_panel <- function(column, ylab) ggplot(pilot, aes(ntree, .data[[column]])) +
  geom_line(aes(group = seed), colour = QUIET, linewidth = lw(0.8)) + geom_point(shape = 21, fill = "#b8b8b8", colour = "white", size = 1.4, stroke = .25) +
  geom_line(data = pilot_mean, colour = ONE, linewidth = lw(1.1)) + geom_point(data = pilot_mean, shape = 21, fill = ONE, colour = "white", size = 2.1, stroke = .35) +
  scale_x_continuous(breaks = c(100, 500, 1000), labels = scales::label_comma()) + labs(x = "Trees per forest", y = ylab) + theme_pub("y")
ps1a <- pilot_panel("survival_rmse_to_largest", "RMSE vs 1,000-tree forest") +
  geom_hline(yintercept = tolerance, colour = INK2, linewidth = lw(0.6)) +
  annotate("text", x = 1000, y = tolerance, label = "Tolerance 0.015", hjust = 1, vjust = -0.6, size = 6 * PT, colour = INK2) +
  scale_y_continuous(limits = c(0, .0165), expand = expansion(mult = c(0, 0)), breaks = seq(0, .015, .005), labels = scales::label_number(accuracy = .001)) + tag("a")
ps1b <- pilot_panel("fit_seconds", "Time to fit one forest (s)") + scale_y_continuous(limits = c(0, NA), breaks = 0:3, expand = expansion(mult = c(0, .06))) + tag("b")
source_table(pilot, "figS1_tree_count_pilot")
figures[["Figure_S1_tree_count_pilot"]] <- list(plot = (ps1a | ps1b) & theme(plot.margin = margin(9, 6, 3, 9)), height = 62, width = 120)

fs2 <- inner_summary("results/sensitivity_v1/real_inner_scores.csv")
ps2 <- interaction_panel(fs2, "Inner-validation C-index") + facet_grid(model ~ nsplit_lab) +
  scale_y_continuous(limits = c(floor(min(fs2$lo, f2a$lo) * 100) / 100, ceiling(max(fs2$hi, f2a$hi) * 100) / 100), breaks = scales::breaks_pretty(5), labels = scales::label_number(accuracy = .01))
source_table(fs2, "figS2_inner_validation_sensitivity_cohort")
figures[["Figure_S2_tuning_sensitivity_cohort"]] <- list(plot = ps2, height = 100, width = 120)

hist_sum <- read_source("results/combined_review/histology_common_horizon_summary.csv"); check("histology summary rows", nrow(hist_sum) == 24)
fs3 <- reshape(hist_sum[c("analysis", "feature_set", "histology", "n_patients", "n_events", "mean_uno_c")], idvar = c("analysis", "histology", "n_patients", "n_events"), timevar = "feature_set", direction = "wide")
names(fs3) <- sub("mean_uno_c[.]clinical_ecdna", "ecdna", sub("mean_uno_c[.]clinical$", "clinical", names(fs3)))
fs3$panel <- factor(COHORT[fs3$analysis], levels = COHORT)
fs3$row <- factor(HIST[fs3$histology], levels = rev(HIST[order(-tapply(hist_sum$n_patients, hist_sum$histology, max)[names(HIST)])]))
long3 <- rbind(data.frame(fs3[c("panel", "row")], model = "clinical", value = fs3$clinical), data.frame(fs3[c("panel", "row")], model = "clinical_ecdna", value = fs3$ecdna))
long3$model <- factor(long3$model, levels = names(MODEL_LAB))
ps3 <- ggplot() + geom_vline(xintercept = .5, colour = AXIS, linewidth = lw(0.6)) +
  geom_segment(data = fs3, aes(x = clinical, xend = ecdna, y = row, yend = row), colour = LINK, linewidth = lw(1.1)) +
  geom_point(data = long3, aes(value, row, fill = model, shape = model, size = model), colour = "white", stroke = .35) +
  scale_fill_manual(values = MODEL_COL, labels = MODEL_LAB, name = NULL) + scale_shape_manual(values = MODEL_SHAPE, labels = MODEL_LAB, name = NULL) +
  scale_size_manual(values = MODEL_SIZE, labels = MODEL_LAB, name = NULL) +
  scale_x_continuous(breaks = seq(.35, .60, .05), labels = scales::label_number(accuracy = .01)) + facet_wrap(~panel, nrow = 1) +
  labs(x = "Within-cancer C-index at a shared horizon (mean of five folds)", y = NULL) + theme_pub("x")
source_table(fs3, "figS3_within_cancer_c_index")
figures[["Figure_S3_within_cancer"]] <- list(plot = ps3, height = 62, width = 150)

# ------------------------------------------------------------------ export ----
vector_pdf <- function(filename, width, height, bg = "white", ...) {
  # Quartz embeds the real fonts on macOS; Cairo is the fallback elsewhere.
  if (identical(Sys.info()[["sysname"]], "Darwin")) grDevices::quartz(type = "pdf", file = filename, width = width, height = height, family = "Helvetica", bg = bg)
  else grDevices::cairo_pdf(filename, width = width, height = height, family = "Helvetica", bg = bg)
}
manifest <- list()
for (name in names(figures)) {
  f <- figures[[name]]; w <- (if (is.null(f$width)) FULL_WIDTH_MM else f$width) / 25.4; h <- f$height / 25.4
  message("Rendering ", name)
  withCallingHandlers({
    ggsave(file.path(out, paste0(name, ".pdf")), f$plot, width = w, height = h, device = vector_pdf, bg = "white")
    ggsave(file.path(out, paste0(name, ".png")), f$plot, width = w, height = h, dpi = 600, bg = "white")
  }, warning = function(wn) if (grepl("Removed|outside.*scale", conditionMessage(wn))) stop(name, ": unexpected dropped plotting data: ", conditionMessage(wn)))
  manifest[[name]] <- data.frame(figure = name, width_mm = round(w * 25.4), height_mm = f$height, pdf = paste0(name, ".pdf"), png_600dpi = paste0(name, ".png"))
}
check("all source files unchanged", identical(input_hashes, unname(tools::md5sum(inputs))))
write.csv(do.call(rbind, manifest), file.path(audit, "figure_manifest.csv"), row.names = FALSE)
write.csv(data.frame(file = sub(paste0(root, "/"), "", inputs, fixed = TRUE), md5 = input_hashes), file.path(audit, "input_integrity.csv"), row.names = FALSE)
write.csv(do.call(rbind, checks), file.path(audit, "figure_validation.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(audit, "sessionInfo.txt"))
message("Complete: ", length(figures), " figures as vector PDF and 600-dpi PNG in ", out)
