# ======================================================================
# FYND | Grey title strips and number of patients contributing
# Run AFTER FYND_GoF_cummax_Sahlgrenska.R, in the same R session.
# Plot-only changes: no model fitting, prevalence calculation or
# recency/absence calculation is repeated.
# ======================================================================

library(ggplot2)
library(patchwork)

stopifnot(
  exists("p_prev"),
  exists("p_recency"),
  exists("p_unassessed"),
  exists("p_gof"),
  exists("prev_cummax"),
  exists("times"),
  exists("max_years"),
  exists("common_x"),
  exists("theme_common")
)

# 17. Apply consistent grey title strips -------------------------------
# The original theme already requests Aptos. Specify it here explicitly
# as well. The font must be installed and accessible to the graphics device.
if (requireNamespace("systemfonts", quietly = TRUE)) {
  if (!any(tolower(systemfonts::system_fonts()$family) == "aptos")) {
    warning("Aptos was not found by systemfonts; the graphics device may substitute another font.")
  }
}

grey_strips <- theme(
  text = element_text(family = "Aptos"),
  strip.background = element_rect(
    fill = "#E6E6E6",
    colour = "#BDBDBD",
    linewidth = 0.5
  ),
  strip.text = element_text(
    family = "Aptos",
    face = "bold",
    colour = "#333333",
    size = 11,
    margin = margin(t = 5, b = 5)
  )
)

# Give the full-width panels identical x-axis padding so that the first
# and last table entries fit within the panel without shifting alignment.
# The displayed tick marks remain at integer years.
gof_full_x <- scale_x_continuous(
  breaks = 0:max_years,
  limits = c(0, max_years),
  expand = expansion(add = 0.25)
)

# Convert the two ascertainment titles into facet strips.
# Work on copies of the existing plots, keeping their data, layers,
# scales, axis labels, and other styling unchanged.
p_recency_grey <- p_recency
p_recency_grey$data$panel_title <- paste0(
  "Recency of CAV ascertainment\n",
  "Median, IQR and 10th\u201390th percentiles"
)
p_recency_grey <- p_recency_grey +
  facet_wrap(~ panel_title) +
  gof_full_x +
  labs(title = NULL, subtitle = NULL)

p_unassessed_grey <- p_unassessed
p_unassessed_grey$data$panel_title <- "Absence of CAV ascertainment"
p_unassessed_grey <- p_unassessed_grey +
  facet_wrap(~ panel_title) +
  gof_full_x +
  labs(title = NULL, subtitle = NULL, x = NULL)

# 18. Number of patients contributing and final figure -----------------
# Use the existing prevalence output. The first denominator includes
# patients in the absorbing state while still administratively eligible.
# The second is restricted to living, re-HTx-free patients under follow-up.
# These are denominators, not a conventional survival risk set.

table_years <- 0:max_years
table_idx <- match(table_years, times)

stopifnot(
  !anyNA(table_idx),
  nrow(prev_cummax$Observed) == length(times),
  "Total" %in% colnames(prev_cummax$Observed),
  ncol(prev_cummax$Observed) >= 5L
)

n_contributing <- as.numeric(prev_cummax$Observed[table_idx, "Total"])
n_alive <- as.numeric(rowSums(
  prev_cummax$Observed[table_idx, 1:3, drop = FALSE]
))

stopifnot(
  all(is.finite(n_contributing)),
  all(is.finite(n_alive)),
  all(n_alive >= 0 & n_alive <= n_contributing),
  all(n_contributing == floor(n_contributing)),
  all(n_alive == floor(n_alive))
)

# Numerical check against the denominator of the ascertainment panels.
# If no living patients remain at a time, the recency summary may omit it.
if (exists("recency_summary")) {
  rec_idx <- match(table_years, recency_summary$years)
  has_rec <- !is.na(rec_idx)
  stopifnot(
    all(n_alive[has_rec] == recency_summary$n_alive[rec_idx[has_rec]]),
    all(n_alive[!has_rec] == 0)
  )
}

gof_denominators <- data.frame(
  years = table_years,
  n_contributing = n_contributing,
  n_alive = n_alive
)
print(gof_denominators, row.names = FALSE)

gof_denominator_long <- rbind(
  data.frame(years = table_years, row = 2, n = n_contributing),
  data.frame(years = table_years, row = 1, n = n_alive)
)
gof_denominator_long$panel_title <- "Number of patients contributing to estimates"

# Plot the table on the same x scale as the full-width ascertainment
# panels. patchwork aligns the plot panels, and hence the yearly counts.
# Short row labels avoid widening the shared left-hand plot margin.
# All = denominator of prevalence; Event-free = denominator of ascertainment
# (alive, re-HTx-free and still under observation).
p_denominators <- ggplot(
  gof_denominator_long,
  aes(x = years, y = row, label = n)
) +
  geom_hline(yintercept = 1.5, colour = "#E8E8E8", linewidth = 0.35) +
  geom_text(family = "Aptos", colour = "#333333", size = 3.2) +
  facet_wrap(~ panel_title) +
  gof_full_x +
  scale_y_continuous(
    breaks = c(1, 2),
    labels = c("Event-\nfree", "All"),
    limits = c(0.5, 2.5),
    expand = expansion(mult = 0)
  ) +
  coord_cartesian(clip = "on") +
  labs(x = "Years since HTx", y = NULL) +
  theme_common +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(
      family = "Aptos", colour = "#333333",
      size = 10, lineheight = 0.85, hjust = 0.5,
      margin = margin(r = 4)
    ),
    axis.ticks.y = element_blank(),
    plot.margin = margin(6, 8, 6, 8)
  )

# Collect the identical y-axis titles within the 2-by-2 prevalence block
# only. This centres one shared "Prevalence (%)" label across both rows,
# while preserving all four individual y-axis tick scales.
# Axis-title collection requires a sufficiently recent patchwork version.
p_prev_shared <- p_prev
if ("axis_titles" %in% names(formals(patchwork::plot_layout))) {
  p_prev_shared <- p_prev + patchwork::plot_layout(axis_titles = "collect_y")
} else {
  warning("This patchwork version does not support axis-title collection; retaining the original prevalence labels.")
}

# Preserve the relative heights of the original six panels and add
# a compact fourth row for the two denominator series.
p_gof <- patchwork::wrap_plots(
  p_prev_shared,
  p_recency_grey,
  p_unassessed_grey,
  p_denominators,
  ncol = 1,
  heights = c(3.2, 1.3, 1, 0.75)
) & grey_strips

print(p_gof)

# Save the revised figure (replace the earlier local PNG).
# Use ragg when already installed for system-font rendering.
# Otherwise retain the usual ggsave PNG device.
if (requireNamespace("ragg", quietly = TRUE)) {
  ggsave(
    "FYND_prevalence_GoF_cummax_Sahlgrenska.png",
    plot = p_gof, device = ragg::agg_png,
    width = 10, height = 11.4, units = "in", dpi = 400, bg = "white"
  )
} else {
  ggsave(
    "FYND_prevalence_GoF_cummax_Sahlgrenska.png",
    plot = p_gof,
    width = 10, height = 11.4, units = "in", dpi = 400, bg = "white"
  )
}
