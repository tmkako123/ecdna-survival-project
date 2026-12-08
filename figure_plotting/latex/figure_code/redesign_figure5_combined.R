# Figure 5 (combined): draft v2's Figures 5 and 6 as one five-panel figure, set tighter so it fits on one
# page. Panels a,b = the paired overall comparisons (old Figure 5); c,d,e = the within-cancer comparisons, the
# medulloblastoma runs and the endpoint-exclusion table (old Figure 6a-c). It re-uses the data, checks and plots
# built by redesign_figure5.R and redesign_figure6.R; only the layout changes. One legend, at the top, serves
# every panel (blue circle = reference model, orange diamond = with added feature(s)); in c-e the reference is
# clinical + CN (M2), as the caption says.
title_left <- theme(plot.title.position = "plot",
                    plot.title = element_text(size = 8.5, face = "bold", colour = INK, hjust = 0,
                                              margin = margin(b = 3)))
fig5_tight <- fig5 +
  labs(caption = NULL) +
  theme(panel.spacing.y = grid::unit(2.5, "pt"),
        strip.text.x = element_text(size = 8.5, face = "bold", hjust = 0, lineheight = 1.1,
                                    margin = margin(b = 4)),
        legend.box.spacing = grid::unit(3, "pt"),
        plot.margin = margin(3, 5, 2, 5))
f6a_tight <- f6a + labs(tag = NULL, title = "c  Within-cancer C-index, by cancer type") + title_left +
  theme(legend.position = "none", strip.text = element_text(size = 8, face = "bold", margin = margin(b = 2)),
        plot.margin = margin(7, 4, 2, 4))
f6b_tight <- f6b + labs(tag = NULL, title = "d  Medulloblastoma: adding oncogenes") + title_left +
  theme(legend.position = "none", plot.margin = margin(7, 10, 2, 4))
f6c_tight <- ggplot() +
  annotate("segment", x = 0, xend = 1.6, y = 3.55, yend = 3.55, colour = AXIS, linewidth = lw(.7)) +
  annotate("segment", x = 0, xend = 1.6, y = c(2.55, 1.65, .75), yend = c(2.55, 1.65, .75), colour = GRID,
           linewidth = lw(.5)) +
  annotate("text", x = c(1.04, 1.46), y = 4.05, label = c("C-index", "IBS"),
           family = "Helvetica", size = 7.5 * PT, fontface = "bold", colour = INK) +
  annotate("text", x = .01, y = c(3, 2.1, 1.2), label = f6_sens$label, hjust = 0,
           family = "Helvetica", size = 7.6 * PT, colour = INK) +
  annotate("text", x = 1.04, y = c(3, 2.1, 1.2), label = MINUS(f6_sens$c_label),
           family = "Helvetica", size = 8.6 * PT, colour = INK) +
  annotate("text", x = 1.46, y = c(3, 2.1, 1.2), label = MINUS(f6_sens$ibs_label),
           family = "Helvetica", size = 8.6 * PT, colour = INK) +
  annotate("text", x = .01, y = .3, label = f6_ref_note, hjust = 0,
           family = "Helvetica", size = 6.8 * PT, colour = INK2) +
  coord_cartesian(xlim = c(0, 1.65), ylim = c(0, 4.5), clip = "off", expand = FALSE) +
  labs(title = "e  After endpoint exclusions", subtitle = "Overall change from clinical + CN, one run;\nhigher C-index and lower IBS are better") +
  theme_void(base_family = "Helvetica", base_size = 8) + title_left +
  theme(plot.subtitle = element_text(size = 7, colour = INK2, lineheight = 1.1, margin = margin(b = 3)),
        plot.margin = margin(7, 6, 2, 10), plot.background = element_rect(fill = "white", colour = NA))
check("Figure 5 combined table rows match the sensitivity changes",
      identical(f6_sens$label, c("Add oncogenes", "Add enhancer density", "Add both")))
# wrap_elements keeps each row's own left edge, so rows c-e are not pushed right by the long row labels of a,b
fig5_combined <- wrap_elements(full = fig5_tight) /
  wrap_elements(full = f6a_tight) /
  wrap_elements(full = (f6b_tight | f6c_tight) + plot_layout(widths = c(1.25, 1))) +
  plot_layout(heights = c(97, 47, 40))
height5_combined <- 184   # millimetres at the 183 mm native width
