# =====================================================================
# FYND / CAV: timing of observed 1 -> 2, 1 -> 3 and 2 -> 3 transitions
# =====================================================================
# Run after M1, or in a fresh session using its saved fit bundle.
# 99 identifies unknown-living observations, including artificial rows.
# No artificial flag is required.
# A 1 -> 3 observation pair brackets two latent transitions under M1.
# Patient-level data, counts and figures must remain outside public Git.
# =====================================================================

library(dplyr)
library(ggplot2)
library(patchwork)

private_dir <- file.path(path.expand("~"), "cav_private")
dir.create(private_dir, recursive = TRUE, showWarnings = FALSE)

if (!exists("msm_dat_m1")) {
  msm_dat_m1 <- readRDS(
    file.path(private_dir, "FYND_M1_year1_fit.rds")
  )$msm_dat_m1
}

required <- c("lopnr", "unit", "years", "statemax", "tx_era")
stopifnot(
  all(required %in% names(msm_dat_m1)),
  !anyNA(msm_dat_m1[, required]),
  all(msm_dat_m1$statemax %in% c(1:4, 99)),
  is.numeric(msm_dat_m1$years),
  all(is.finite(msm_dat_m1$years)),
  all(msm_dat_m1$years >= 0)
)

# 1. Cohort and ascertainment information -----------------------------
# One record per fitted transplant/patient identifier (lopnr).
# Baseline is assigned FYND 1; it is not counted as an angiography.
# Use the full retained M1 population, including those never examined.
diag_data <- msm_dat_m1 %>%
  mutate(unit = as.character(unit), tx_era = as.character(tx_era)) %>%
  arrange(lopnr, years)

history_check <- diag_data %>%
  group_by(lopnr) %>%
  summarise(
    baseline_ok = first(years) == 0 & first(statemax) == 1,
    monotone = all(diff(statemax[statemax %in% 1:4]) >= 0),
    centre_constant = n_distinct(unit) == 1L,
    era_constant = n_distinct(tx_era) == 1L,
    death_terminal = !any(statemax == 4) |
      (sum(statemax == 4) == 1L & last(statemax) == 4),
    .groups = "drop"
  )
stopifnot(all(history_check$baseline_ok),
          all(history_check$monotone),
          all(history_check$centre_constant),
          all(history_check$era_constant),
          all(history_check$death_terminal))

cohort_patients <- diag_data %>%
  group_by(lopnr, unit, tx_era) %>%
  summarise(
    n_exam = n_distinct(years[years > 0 & statemax %in% 1:3]),
    last_exam = if (any(years > 0 & statemax %in% 1:3)) {
      max(years[years > 0 & statemax %in% 1:3])
    } else NA_real_,
    last_followup = max(years),
    .groups = "drop"
  )

# 2. Construct consecutive conclusive living observation pairs --------
# Unknown living observations (99) do not narrow the intervals for
# disease progression. Death/re-HTx (4) is excluded from these pairs.
# Retain baseline so first-examination progressions are included.
# Repeated identical grades contribute to the comparison denominators.
observed_pairs <- diag_data %>%
  filter(statemax %in% 1:3) %>%
  group_by(lopnr) %>%
  mutate(
    from = lag(statemax),
    to = statemax,
    tstart = lag(years),
    tstop = years
  ) %>%
  ungroup() %>%
  filter(!is.na(from)) %>%
  mutate(interval_length = tstop - tstart) %>%
  select(lopnr, unit, tx_era, from, to, tstart, tstop, interval_length)

stopifnot(all(observed_pairs$interval_length >= 0),
          all(observed_pairs$from <= observed_pairs$to))
if (any(observed_pairs$interval_length == 0 &
        observed_pairs$from != observed_pairs$to)) {
  warning("Some observed progression intervals have zero length; inspect tied observations.")
}

# Assign a common anonymous plotting index across all panels so that a
# patient with both a 1->2 and a 2->3 interval can be identified visually.
# The displayed index is not lopnr. No actual patient IDs on the figure.
patient_index <- observed_pairs %>%
  filter(from < to) %>%
  group_by(lopnr) %>%
  summarise(first_progression_detection = min(tstop), .groups = "drop") %>%
  arrange(first_progression_detection, lopnr) %>%
  mutate(plot_index = row_number()) %>%
  select(lopnr, plot_index)

make_intervals <- function(r, s) {
  observed_pairs %>%
    filter(from == r, to == s) %>%
    left_join(patient_index, by = "lopnr") %>%
    arrange(tstop, tstart, lopnr) %>%
    mutate(
      patient = factor(plot_index, levels = rev(plot_index))
    )
}

trans_12 <- make_intervals(1, 2)
trans_13 <- make_intervals(1, 3)
trans_23 <- make_intervals(2, 3)
stopifnot(!anyDuplicated(trans_12$lopnr),
          !anyDuplicated(trans_13$lopnr),
          !anyDuplicated(trans_23$lopnr))

message("Observed 1 -> 2 intervals:")
print(trans_12, n = Inf)
message("Observed 1 -> 3 intervals:")
print(trans_13, n = Inf)
message("Observed 2 -> 3 intervals:")
print(trans_23, n = Inf)

# 3. Denominators and descriptive counts -------------------------------
# Report both full centre and centre-by-era summaries.
# The same patient can contribute multiple observation pairs.
# Patients starting in state 2 and having a subsequent angiography
# are especially relevant for interpreting the sparse observed 2->3 pairs.
# These are descriptive counts, NOT event rates or time-at-risk estimates.
summarise_coverage <- function(x, groups) {
  x %>%
    group_by(across(all_of(groups))) %>%
    summarise(
      n_patients = n(),
      n_examined = sum(n_exam > 0),
      pct_examined = 100 * mean(n_exam > 0),
      n_angiographies = sum(n_exam),
      median_n_exam_among_examined = if (any(n_exam > 0)) {
        median(n_exam[n_exam > 0])
      } else NA_real_,
      median_last_exam_yrs = if (any(n_exam > 0)) {
        median(last_exam[n_exam > 0])
      } else NA_real_,
      median_last_followup_yrs = median(last_followup),
      .groups = "drop"
    )
}

summarise_pairs <- function(x, groups) {
  x %>%
    group_by(across(all_of(groups))) %>%
    summarise(
      n_pairs_from_1 = sum(from == 1),
      n_patients_from_1 = n_distinct(lopnr[from == 1]),
      n_pairs_from_2 = sum(from == 2),
      n_patients_from_2 = n_distinct(lopnr[from == 2]),
      n_12 = sum(from == 1 & to == 2),
      n_13 = sum(from == 1 & to == 3),
      n_23 = sum(from == 2 & to == 3),
      .groups = "drop"
    )
}

pair_columns <- c("n_pairs_from_1", "n_patients_from_1",
                  "n_pairs_from_2", "n_patients_from_2",
                  "n_12", "n_13", "n_23")

make_summary <- function(groups) {
  left_join(summarise_coverage(cohort_patients, groups),
            summarise_pairs(observed_pairs, groups), by = groups) %>%
    mutate(across(all_of(pair_columns), ~ coalesce(.x, 0L)))
}

centre_summary <- make_summary("unit") %>% arrange(unit)
centre_era_summary <- make_summary(c("unit", "tx_era")) %>%
  arrange(unit, tx_era)

message("Centre-specific cohort sizes, ascertainment and progression counts:")
print(centre_summary, n = Inf, width = Inf)
message("Centre-by-transplantation-era summaries:")
print(centre_era_summary, n = Inf, width = Inf)

stopifnot(
  sum(centre_summary$n_patients) == nrow(cohort_patients),
  sum(centre_summary$n_12) == nrow(trans_12),
  sum(centre_summary$n_13) == nrow(trans_13),
  sum(centre_summary$n_23) == nrow(trans_23)
)

write.csv(centre_summary,
          file.path(private_dir, "FYND_progression_by_centre.csv"),
          row.names = FALSE)
write.csv(centre_era_summary,
          file.path(private_dir, "FYND_progression_by_centre_and_era.csv"),
          row.names = FALSE)

# 4. Plot progression intervals ---------------------------------------
# Same centre colours and x-axis across all three panels.
# Each y-axis label shows the anonymous patient index and tx era.
# Hollow endpoint = preceding known grade (or assigned baseline).
# Filled endpoint = first observed higher grade, not exact event time.
# Panel header: number of observed intervals and counts by centre.
# Shared legend: full cohort and number ever examined per centre.
centres <- centre_summary$unit
known_cols <- c("Lund" = "#F8766D",
                "Sahlgrenska" = "#00BA38",
                "Stockholm" = "#619CFF")
centre_colours <- setNames(scales::hue_pal()(length(centres)), centres)
centre_colours[intersect(names(known_cols), centres)] <-
  known_cols[intersect(names(known_cols), centres)]
legend_labels <- setNames(
  paste0(centres, " (N = ", centre_summary$n_patients,
         "; examined = ", centre_summary$n_examined, ")"),
  centres
)

xmax <- max(7, ceiling(max(c(0, trans_12$tstop, trans_13$tstop,
                            trans_23$tstop))))
make_interval_plot <- function(d, r, s) {
  grade_names <- c("FYND = 1", "FYND = 2", "FYND >= 3")
  centre_events <- as.integer(table(factor(d$unit, levels = centres)))
  panel_title <- paste0(
    grade_names[r], " \u2192 ", grade_names[s],
    "  (n = ", nrow(d), ")\n",
    paste(paste0(centres, ": ", centre_events), collapse = "   |   ")
  )
  y_labels <- setNames(
    paste0(d$plot_index, "  |  ", d$tx_era),
    as.character(d$patient)
  )
  # Preserve an explicitly labelled empty panel if a future dataset has
  # no intervals of this type. Use a placeholder solely for the facet.
  d$panel_title <- rep(panel_title, nrow(d))
  facet_data <- data.frame(panel_title = panel_title)
  p <- ggplot(d, aes(y = patient, colour = unit)) +
    geom_blank(data = facet_data, inherit.aes = FALSE) +
    geom_vline(
      xintercept = c(1, 3, 6),
      linetype = "dashed", colour = "grey70"
    ) +
    geom_segment(
      aes(x = tstart, xend = tstop, yend = patient),
      linewidth = 0.9, show.legend = TRUE
    ) +
    geom_point(aes(x = tstart), shape = 1, size = 2.5,
               show.legend = FALSE) +
    geom_point(aes(x = tstop), size = 2.5, show.legend = FALSE) +
    facet_wrap(~ panel_title) +
    scale_colour_manual(values = centre_colours, limits = centres,
                        breaks = centres, labels = legend_labels,
                        drop = FALSE) +
    scale_y_discrete(labels = y_labels) +
    scale_x_continuous(breaks = 0:xmax, limits = c(0, xmax),
                       expand = expansion(add = 0.10)) +
    labs(
      x = "Years since HTx",
      y = "Patient index | Tx era",
      colour = NULL
    ) +
    theme_minimal(base_family = "Aptos", base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#E8E8E8", linewidth = 0.35),
      panel.border = element_rect(colour = "#BDBDBD", fill = NA,
                                  linewidth = 0.5),
      strip.background = element_rect(fill = "#E6E6E6",
                                      colour = "#BDBDBD", linewidth = 0.5),
      strip.text = element_text(face = "bold", size = 10,
                                margin = margin(t = 5, b = 5)),
      axis.text.y = element_text(size = 9),
      legend.position = "bottom",
      plot.margin = margin(6, 8, 6, 8)
    )
  if (!nrow(d)) {
    p <- p + annotate("text", x = xmax / 2, y = 1,
                      label = "No observed intervals")
  }
  p
}

p_trans_12 <- make_interval_plot(trans_12, 1, 2)
p_trans_13 <- make_interval_plot(trans_13, 1, 3)
p_trans_23 <- make_interval_plot(trans_23, 2, 3)

# 5. One combined figure -----------------------------------------------
# Give the 40-ish 1->2 intervals proportionally more space than the
# less common 1->3 and 2->3 intervals, without shrinking the labels.
# Hide redundant x-axis titles/ticks in upper panels, but retain gridlines.
hide_x <- theme(axis.title.x = element_blank(), axis.text.x = element_blank(),
                axis.ticks.x = element_blank())
n_rows <- c(nrow(trans_12), nrow(trans_13), nrow(trans_23))
panel_heights <- 1.0 + 0.20 * pmax(n_rows, 2)

p_trans_all <- patchwork::wrap_plots(
  p_trans_12 + hide_x,
  p_trans_13 + hide_x,
  p_trans_23,
  ncol = 1, heights = panel_heights, guides = "collect"
)
if ("axis_titles" %in% names(formals(patchwork::plot_layout))) {
  p_trans_all <- p_trans_all + patchwork::plot_layout(axis_titles = "collect_y")
}
p_trans_all <- (p_trans_all +
  patchwork::plot_annotation(
    title = "Observed CAV progression intervals",
    caption = paste0(
      "Hollow: preceding known grade (or assigned baseline); filled: detection of higher grade. ",
      "Dashed lines: surveillance years 1, 3 and 6.\n",
      "Patient indices are consistent across panels; legend denominators refer to the full retained cohort, ",
      "not transition-specific risk sets. Examined = at least one post-HTx conclusive assessment."
    ),
    theme = theme(
      text = element_text(family = "Aptos"),
      plot.title = element_text(face = "bold", size = 13),
      plot.caption = element_text(hjust = 0, size = 9)
    )
  )) & theme(legend.position = "bottom")

print(p_trans_all)

args <- list(
  filename = file.path(private_dir, "FYND_observed_progression_intervals.png"),
  plot = p_trans_all, width = 11,
  height = max(8, sum(panel_heights) + 1.4),
  units = "in", dpi = 400, bg = "white"
)
if (requireNamespace("ragg", quietly = TRUE)) args$device <- ragg::agg_png
do.call(ggsave, args)

# Caveat: follow-up and angiographic surveillance differ by centre and
# era. Raw observed progression counts divided by cohort size are not
# estimates of transition intensities. Use the actual observation-pair
# likelihood for model comparisons.
