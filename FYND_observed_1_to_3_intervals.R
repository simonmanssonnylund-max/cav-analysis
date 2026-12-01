# =====================================================================
# FYND / CAV: timing of observed 1 -> 3 transitions
# =====================================================================
# Run after M1, or in a fresh session using its saved fit bundle.
# 99 identifies unknown-living observations, including artificial rows.
# No artificial flag is required.
# A 1 -> 3 observation pair brackets two latent transitions under M1.
# Patient-level data and figures must remain outside the public repo.
# =====================================================================

library(dplyr)
library(ggplot2)

private_dir <- file.path(path.expand("~"), "cav_private")

if (!exists("msm_dat_m1")) {
  msm_dat_m1 <- readRDS(
    file.path(private_dir, "FYND_M1_year1_fit.rds")
  )$msm_dat_m1
}

stopifnot(
  all(c("lopnr", "unit", "years", "statemax") %in% names(msm_dat_m1)),
  all(msm_dat_m1$statemax %in% c(1:4, 99))
)

# 1. Identify observed 1 -> 3 intervals --------------------------------
# Retain baseline state 1; skip all state-99 observations.
trans_13 <- msm_dat_m1 %>%
  filter(statemax %in% 1:3) %>%
  arrange(lopnr, years) %>%
  group_by(lopnr) %>%
  mutate(
    from = lag(statemax),
    to = statemax,
    tstart = lag(years),
    tstop = years
  ) %>%
  ungroup() %>%
  filter(from == 1, to == 3) %>%
  mutate(interval_length = tstop - tstart) %>%
  select(lopnr, unit, tstart, tstop, interval_length) %>%
  arrange(tstop, tstart)

print(trans_13, n = Inf)

# 2. Plot the progression intervals -----------------------------------
# Order from earliest to latest detection (top to bottom).
# Open endpoint = last observed FYND 1; filled endpoint = first FYND 3.
# Neither endpoint is an estimated exact progression time.
trans_13 <- trans_13 %>%
  mutate(patient = factor(row_number(), levels = rev(seq_len(n()))))

p_trans_13 <- ggplot(trans_13, aes(y = patient, colour = unit)) +
  geom_vline(
    xintercept = c(1, 3, 6),
    linetype = "dashed",
    colour = "grey70"
  ) +
  geom_segment(
    aes(x = tstart, xend = tstop, yend = patient),
    linewidth = 1
  ) +
  geom_point(aes(x = tstart), shape = 1, size = 3) +
  geom_point(aes(x = tstop), size = 3) +
  scale_x_continuous(breaks = 0:7) +
  labs(
    x = "Years since HTx",
    y = "Patient",
    colour = "Centre",
    title = "Observed transitions from FYND = 1 to FYND >= 3"
  ) +
  theme_minimal(base_family = "Aptos")

print(p_trans_13)

# Save the figure only on the data server, outside the public repository.
ggsave(
  file.path(private_dir, "FYND_observed_1_to_3_intervals.png"),
  plot = p_trans_13,
  width = 8, height = 6, units = "in", dpi = 400, bg = "white"
)
