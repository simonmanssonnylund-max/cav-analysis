# ======================================================================
# FYND | Apply consistent grey title strips to the existing GoF figure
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
  exists("p_gof")
)

# 1. Common strip styling ----------------------------------------------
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

# 2. Convert the two ascertainment titles into facet strips ------------
# Work on copies of the existing plots, keeping their data, layers,
# scales, axis labels, and other styling unchanged.
p_recency_grey <- p_recency
p_recency_grey$data$panel_title <- paste0(
  "Recency of CAV ascertainment\n",
  "Median, IQR and 10th\u201390th percentiles"
)
p_recency_grey <- p_recency_grey +
  facet_wrap(~ panel_title) +
  labs(title = NULL, subtitle = NULL)

p_unassessed_grey <- p_unassessed
p_unassessed_grey$data$panel_title <- "Absence of CAV ascertainment"
p_unassessed_grey <- p_unassessed_grey +
  facet_wrap(~ panel_title) +
  labs(title = NULL, subtitle = NULL)

# 3. Reassemble and apply theme recursively to all six panels -----------
p_gof <- patchwork::wrap_plots(
  p_prev,
  p_recency_grey,
  p_unassessed_grey,
  ncol = 1,
  heights = c(3.2, 1.3, 1)
) & grey_strips

print(p_gof)

# 4. Save the revised figure (replace the earlier local PNG) ------------
# Use ragg when already installed for system-font rendering.
# Otherwise retain the usual ggsave PNG device.
if (requireNamespace("ragg", quietly = TRUE)) {
  ggsave(
    "FYND_prevalence_GoF_cummax_Sahlgrenska.png",
    plot = p_gof, device = ragg::agg_png,
    width = 10, height = 10, units = "in", dpi = 400, bg = "white"
  )
} else {
  ggsave(
    "FYND_prevalence_GoF_cummax_Sahlgrenska.png",
    plot = p_gof,
    width = 10, height = 10, units = "in", dpi = 400, bg = "white"
  )
}
