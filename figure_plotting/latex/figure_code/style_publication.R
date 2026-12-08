# Reused from the original publication_v1 figure style.
INK <- "#191919"; INK2 <- "#666666"; GRID <- "#e7e7e7"; AXIS <- "#c2c2c2"; LINK <- "#c2c2c2"
PT <- 1 / ggplot2::.pt
lw <- function(points) points / 2.134
theme_pub <- function(grid = c("y", "x", "none")) {
  grid <- match.arg(grid)
  t <- theme_minimal(base_size = 8, base_family = "Helvetica") + theme(
    text = element_text(colour = INK),
    axis.title = element_text(size = 8, colour = INK),
    axis.title.x = element_text(margin = margin(t = 3)), axis.title.y = element_text(margin = margin(r = 3)),
    axis.text = element_text(size = 7, colour = INK2),
    axis.line = element_line(colour = AXIS, linewidth = lw(0.5)),
    axis.ticks = element_line(colour = AXIS, linewidth = lw(0.5)), axis.ticks.length = grid::unit(1.5, "pt"),
    panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID, linewidth = lw(0.4)),
    strip.text = element_text(size = 8, colour = INK, hjust = 0, margin = margin(b = 3)),
    strip.text.y = element_text(size = 8, colour = INK, angle = 270, hjust = 0.5, margin = margin(l = 3)),
    strip.background = element_blank(), panel.spacing = grid::unit(9, "pt"),
    legend.position = "top", legend.justification = "left", legend.direction = "horizontal",
    legend.title = element_text(size = 7.5, colour = INK2), legend.text = element_text(size = 7.5, colour = INK),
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

