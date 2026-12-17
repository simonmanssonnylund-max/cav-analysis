# ======================================================================
# Observed progression to FYND >= 3 by centre and time since HTx
# Source after constructing msm_dat_final3_monthly (pooled dataset).
# No model fitting or bootstrapping. Outputs stay in projroot/Output.
# ======================================================================

library(dplyr)
library(ggplot2)

trans_to3 <- msm_dat_final3_monthly %>%
  filter(state %in% 1:3) %>%
  group_by(lopnr) %>%
  arrange(years, .by_group = TRUE) %>%
  mutate(from = lag(state), tstart = lag(years), tstop = years) %>%
  ungroup() %>%
  filter(state == 3, from %in% 1:2) %>%
  mutate(
    transition = factor(paste0(from, " -> 3"),
                        levels = c("1 -> 3", "2 -> 3")),
    unit = factor(unit, levels = c("Sahlgrenska", "Lund", "Stockholm"))
  ) %>%
  group_by(unit, transition) %>%
  arrange(tstop, tstart, .by_group = TRUE) %>%
  mutate(patient = row_number()) %>%
  ungroup()

stopifnot(
  !anyNA(trans_to3$unit),
  all(trans_to3$tstop >= trans_to3$tstart),
  all(trans_to3$tstart >= 0),
  all(trans_to3$tstop <= 7 + 1e-8),
  all(trans_to3$tstop[trans_to3$unit != "Sahlgrenska"] <= 2 + 1e-8)
)

# Include all six panels, even those with no observed intervals.
# Keep the two columns vertically aligned within each centre.
trans_to3_counts <- trans_to3 %>%
  count(unit, transition, .drop = FALSE)

print(trans_to3_counts, n = Inf)

panel_counts <- trans_to3_counts %>%
  mutate(label = paste0("n = ", n))

# Mark the end of retained follow-up for Lund and Stockholm.
# Beyond two years there are no observations in these centres by design.
truncated <- expand.grid(
  unit = factor(c("Lund", "Stockholm"),
                levels = levels(trans_to3$unit)),
  transition = factor(c("1 -> 3", "2 -> 3"),
                      levels = levels(trans_to3$transition))
)

p_trans_to3 <- ggplot(trans_to3, aes(y = patient)) +
  geom_rect(data = truncated,
            aes(xmin = 2, xmax = 7, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = "grey90", alpha = 0.6) +
  geom_segment(aes(x = tstart, xend = tstop, yend = patient),
               linewidth = 0.9, colour = "#405C5B") +
  geom_point(aes(x = tstart), shape = 1, size = 2.5,
             colour = "#405C5B") +
  geom_point(aes(x = tstop), size = 2.5, colour = "#405C5B") +
  geom_text(data = panel_counts,
            aes(x = 6.85, y = 0, label = label),
            inherit.aes = FALSE, hjust = 1, size = 3.5) +
  facet_grid(unit ~ transition, scales = "free_y", drop = FALSE) +
  scale_x_continuous(breaks = 0:7, limits = c(0, 7),
                     expand = expansion(add = 0.1)) +
  scale_y_reverse(expand = expansion(add = c(0.6, 0.6))) +
  labs(
    x = "Years since HTx", y = NULL,
    caption = paste(
      "Hollow: preceding documented grade (or assigned baseline). Filled: first detection of FYND >= 3.",
      "Grey shading: follow-up excluded by design. Intervals are not exact progression times.",
      sep = "\n"
    )
  ) +
  theme_minimal(base_size = 12, base_family = "Aptos") +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(colour = "grey75", fill = NA,
                                linewidth = 0.4),
    strip.background = element_rect(fill = "grey90", colour = "grey75"),
    strip.text = element_text(face = "bold"),
    plot.caption = element_text(hjust = 0, size = 9)
  )

print(p_trans_to3)

output_dir <- file.path(projroot, "Output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

plot_args <- list(
  filename = file.path(output_dir, "FYND_transitions_to3_by_centre.png"),
  plot = p_trans_to3, width = 10, height = 7, units = "in",
  dpi = 400, bg = "white"
)
if (requireNamespace("ragg", quietly = TRUE)) {
  plot_args$device <- ragg::agg_png
}
do.call(ggsave, plot_args)
