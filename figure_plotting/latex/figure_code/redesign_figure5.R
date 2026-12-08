# Figure 5: paired comparisons, with one row per repeat and a separate mean row.
# The driver supplies the frozen aggregate tables and the shared figure helpers.

f5_comparisons <- data.frame(
  comparison = c("M2-M1", "M3-M2", "M4-M2", "M5-M2"),
  reference = c("M1", "M2", "M2", "M2"),
  added = c("M2", "M3", "M4", "M5"),
  reference_name = c("Clinical", rep("Clinical + copy number", 3)),
  added_name = c("Clinical + copy number",
                 "Clinical + copy number + oncogenes",
                 "Clinical + copy number + enhancer density",
                 "Clinical + copy number + oncogenes + enhancer density"),
  block = c("Add copy number\nReference: clinical",
            "Add oncogenes\nReference: clinical + copy number",
            "Add enhancer density\nReference: clinical + copy number",
            "Add both biological features\nReference: clinical + copy number"),
  stringsAsFactors = FALSE
)
f5_metrics <- c(uno_c = "a  Discrimination (C-index)\nHigher is better",
                ibs = "b  Prediction error (IBS)\nLower is better")
f5_rows <- list()
for (f5_i in seq_len(nrow(f5_comparisons))) {
  f5_cmp <- f5_comparisons[f5_i, ]
  for (f5_metric in names(f5_metrics)) {
    for (f5_repeat in 1:3) {
      f5_reference <- subset(perf, mode == "primary" &
                               repeat_id == f5_repeat &
                               feature_set == f5_cmp$reference)
      f5_added <- subset(perf, mode == "primary" &
                           repeat_id == f5_repeat &
                           feature_set == f5_cmp$added)
      check(paste("Figure 5 one paired row", f5_cmp$comparison,
                  f5_metric, f5_repeat),
            nrow(f5_reference) == 1 && nrow(f5_added) == 1)
      f5_rows[[length(f5_rows) + 1]] <- data.frame(
        mode = "primary", comparison = f5_cmp$comparison,
        reference = f5_cmp$reference, added = f5_cmp$added,
        reference_name = f5_cmp$reference_name,
        added_name = f5_cmp$added_name, block = f5_cmp$block,
        metric = f5_metric, repeat_id = f5_repeat,
        row_label = paste("Repeat", f5_repeat), row_y = 5 - f5_repeat,
        reference_value = f5_reference[[f5_metric]],
        added_value = f5_added[[f5_metric]], stringsAsFactors = FALSE
      )
    }
    f5_reference_mean <- subset(means, mode == "primary" &
                                 feature_set == f5_cmp$reference)
    f5_added_mean <- subset(means, mode == "primary" &
                             feature_set == f5_cmp$added)
    f5_mean_column <- paste0("mean_", f5_metric)
    f5_mean_row <- data.frame(
      mode = "primary", comparison = f5_cmp$comparison,
      reference = f5_cmp$reference, added = f5_cmp$added,
      reference_name = f5_cmp$reference_name,
      added_name = f5_cmp$added_name, block = f5_cmp$block,
      metric = f5_metric, repeat_id = NA_integer_,
      row_label = "Mean", row_y = 1,
      reference_value = f5_reference_mean[[f5_mean_column]],
      added_value = f5_added_mean[[f5_mean_column]],
      stringsAsFactors = FALSE
    )
    f5_rows[[length(f5_rows) + 1]] <- f5_mean_row
  }
}
f5_pairs <- do.call(rbind, f5_rows)
f5_pairs$change <- f5_pairs$added_value - f5_pairs$reference_value
check("Figure 5 has 32 pairs", nrow(f5_pairs) == 32)
check("Figure 5 includes all five models",
      setequal(unique(c(f5_pairs$reference, f5_pairs$added)), paste0("M", 1:5)))

# Check every mean against both its repeat estimates and the frozen summary.
for (f5_i in seq_len(nrow(f5_comparisons))) {
  for (f5_metric in names(f5_metrics)) {
    f5_sub <- subset(f5_pairs, comparison == f5_comparisons$comparison[f5_i] &
                       metric == f5_metric)
    f5_repeats <- subset(f5_sub, !is.na(repeat_id))
    f5_mean <- subset(f5_sub, is.na(repeat_id))
    f5_frozen_delta <- subset(delta_summary, mode == "primary" &
                               comparison == f5_comparisons$comparison[f5_i])
    f5_delta_column <- if (f5_metric == "uno_c") "mean_delta_c" else "mean_delta_ibs"
    check(paste("Figure 5 mean preserved", f5_comparisons$comparison[f5_i], f5_metric),
          nrow(f5_repeats) == 3 && nrow(f5_mean) == 1 &&
          near(mean(f5_repeats$reference_value), f5_mean$reference_value) &&
          near(mean(f5_repeats$added_value), f5_mean$added_value) &&
          near(f5_mean$change, f5_frozen_delta[[f5_delta_column]]))
  }
}
save_source(f5_pairs, "fig5_v2_pairs")

f5_pairs$block <- factor(f5_pairs$block, levels = f5_comparisons$block)
f5_pairs$metric_label <- factor(unname(f5_metrics[f5_pairs$metric]),
                                levels = unname(f5_metrics))
f5_reference_points <- f5_pairs
f5_reference_points$value <- f5_reference_points$reference_value
f5_reference_points$role <- "Reference model"
f5_added_points <- f5_pairs
f5_added_points$value <- f5_added_points$added_value
f5_added_points$role <- "With added feature(s)"
f5_points <- rbind(f5_reference_points, f5_added_points)
f5_points$role <- factor(f5_points$role,
                         levels = c("Reference model", "With added feature(s)"))
f5_points$is_mean <- is.na(f5_points$repeat_id)

fig5 <- ggplot(f5_pairs, aes(y = row_y)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.54, ymax = 1.46,
           fill = "#f0f0f0", colour = NA) +
  geom_segment(aes(x = reference_value, xend = added_value, yend = row_y),
               colour = "#b5b5b5", linewidth = lw(0.8)) +
  geom_point(data = f5_points,
             aes(x = value, fill = role, shape = role, size = role),
             colour = "white", stroke = 0.3) +
  facet_grid(block ~ metric_label, scales = "free_x", switch = "y") +
  scale_fill_manual(values = c("Reference model" = "#257de0",
                                "With added feature(s)" = "#f47230"), name = NULL) +
  scale_shape_manual(values = c("Reference model" = 21,
                                 "With added feature(s)" = 23), name = NULL) +
  scale_size_manual(values = c("Reference model" = 2.7,
                                "With added feature(s)" = 2.1), name = NULL) +
  scale_x_continuous(labels = function(x) sprintf("%.3f", x),
                     breaks = function(x) pretty(x, n = 4),
                     expand = expansion(mult = 0.09)) +
  scale_y_continuous(breaks = 1:4,
                     labels = c("Mean", "Repeat 3", "Repeat 2", "Repeat 1"),
                     limits = c(0.45, 4.55), expand = expansion(mult = 0)) +
  labs(x = NULL, y = NULL,
        caption = "Each row pairs models from the same repeat. Shaded rows show the mean of three repeats.") +
  theme_pub("x") +
  theme(
    axis.text.x = element_text(size = 7.5, colour = "#555555"),
    axis.text.y = element_text(size = 8, colour = "#333333"),
    axis.ticks.y = element_blank(), axis.line.y = element_blank(),
    panel.spacing.x = grid::unit(10, "pt"),
    panel.spacing.y = grid::unit(5, "pt"),
    strip.placement = "outside",
    strip.text.x = element_text(size = 8.5, face = "bold", hjust = 0,
                                lineheight = 1.15, margin = margin(b = 6)),
    strip.text.y.left = element_text(size = 8, angle = 0, hjust = 1,
                                     lineheight = 1.2, margin = margin(r = 7)),
    legend.position = "top", legend.justification = "left",
    legend.text = element_text(size = 8),
    legend.key.height = grid::unit(10, "pt"),
    legend.key.width = grid::unit(14, "pt"),
    legend.box.spacing = grid::unit(5, "pt"),
    plot.caption = element_text(size = 8, colour = "#555555", hjust = 0,
                                margin = margin(t = 6)),
    plot.margin = margin(5, 5, 4, 5)
  )

height5 <- 138  # millimetres at the report's native 183 mm figure width
