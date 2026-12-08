#!/usr/bin/env Rscript
# Supplementary Figure S1 (combined): the tree-count pilot (a,b), tuning after endpoint exclusions (c) and the
# within-cancer results of the original copy-number study (d), drawn as one figure. Until 2026-12-07 these were the
# separate Figures S1, S2 and S3. The panels come from the project's src/postprocessing/render_publication_figures.R
# (same data, checks, colours and theme): that script is run up to its export step, with its own figure and audit
# outputs sent to a temporary folder, so the publication figures in figures/publication_v1 are not rewritten.
# Only the layout is new. No model is fitted and no input file is changed.
# Needs the full project (it reads the result tables under results/), not just this LaTeX package.
# usage, from the project root: Rscript figure_plotting/latex/figure_code/render_supplementary_figure.R .
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
proj <- normalizePath(if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else ".", mustWork = TRUE)
fig_dir <- file.path(proj, "figure_plotting", "latex", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
scratch <- file.path(tempdir(), "supplementary_figure")

# ---- panels and checks of the publication script, without its export step
pub <- readLines(file.path(proj, "src/postprocessing/render_publication_figures.R"))
stop_at <- grep("export ----", pub, fixed = TRUE)
stopifnot(length(stop_at) == 1)
code <- sub("commandArgs(trailingOnly = TRUE)", "PUB_ARGS", pub[seq_len(stop_at - 1)], fixed = TRUE)
PUB_ARGS <- c(proj, file.path(scratch, "figures"), file.path(scratch, "audit"))
eval(parse(text = code), envir = globalenv())
message("publication panels rebuilt; ", length(checks), " data checks passed")

# ---- one figure: a,b (tree-count pilot) stacked on the left, c (tuning after endpoint exclusions) on the right,
# d (within-cancer results) across the bottom. wrap_elements keeps each block's own axes and margins.
left <- wrap_elements(full = (ps1a / ps1b) & theme(plot.margin = margin(7, 6, 3, 7)))
right <- wrap_elements(full = ps2 + tag("c") + theme(plot.margin = margin(7, 5, 3, 7)))
bottom <- wrap_elements(full = ps3 + tag("d") + theme(plot.margin = margin(7, 5, 3, 7)))
figS1 <- (left | right) + plot_layout(widths = c(0.36, 0.64))
figS1 <- wrap_elements(full = figS1) / bottom + plot_layout(heights = c(96, 52))
WIDTH_MM <- 183; HEIGHT_MM <- 148

vector_pdf <- function(filename, width, height, bg = "white", ...) {
  if (identical(Sys.info()[["sysname"]], "Darwin")) grDevices::quartz(type = "pdf", file = filename, width = width, height = height, family = "Helvetica", bg = bg)
  else grDevices::cairo_pdf(filename, width = width, height = height, family = "Helvetica", bg = bg)
}
name <- "Figure_S1_supplementary"
withCallingHandlers({
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), figS1, width = WIDTH_MM / 25.4, height = HEIGHT_MM / 25.4,
         device = vector_pdf, bg = "white")
  ggsave(file.path(fig_dir, paste0(name, ".png")), figS1, width = WIDTH_MM / 25.4, height = HEIGHT_MM / 25.4,
         dpi = 600, bg = "white")
}, warning = function(wn) if (grepl("Removed|outside.*scale", conditionMessage(wn))) stop(name, ": dropped plotting data: ", conditionMessage(wn)))
check("all source files unchanged", identical(input_hashes, unname(tools::md5sum(inputs))))
qa_dir <- file.path(proj, "figure_plotting", "latex", "figure_code")
write.csv(do.call(rbind, checks), file.path(qa_dir, "supplementary_validation.csv"), row.names = FALSE)
write.csv(data.frame(file = sub(paste0(proj, "/"), "", inputs, fixed = TRUE), md5 = input_hashes),
          file.path(qa_dir, "supplementary_input_integrity.csv"), row.names = FALSE)
message("Complete: ", name, " (", WIDTH_MM, " x ", HEIGHT_MM, " mm) in ", fig_dir, "; ", length(checks), " checks passed")
