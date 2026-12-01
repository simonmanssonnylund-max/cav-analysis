# 19. Sensitivity of observed prevalence to Viterbi imputation ----------
# Run independently after the updated LOCF GoF calculation (sections 1-16).
# prev_cummax must contain the primary LOCF observed counts.
# No model refitting, expected-prevalence calculation or changes to p_gof.
# Compare Viterbi with the last known cumulative maximum (LOCF) at every
# state-99 row, then apply identical interp = "start" and censoring rules.
# LOCF describes documented disease history, NOT an unbiased estimate
# of underlying disease prevalence between angiographies.
# Patient-level objects below must remain on the data server.

library(msm)
library(dplyr)
library(tidyr)
library(ggplot2)

stopifnot(
  inherits(fit_cummax, "msm"),
  !fit_cummax$emodel$misc,
  is.null(fit_cummax$pci),
  exists("prev_cummax"),
  exists("ids_sahl"),
  exists("patient_dat"),
  exists("assessment_dat"),
  exists("times"),
  nrow(prev_cummax$Observed) == length(times),
  !is.unsorted(times),
  !anyDuplicated(times)
)

# 19a. Compare assignments at the actual fitted observation times -------
# Use the model frame to analyse precisely the rows used by msm.
vit_mf <- fit_cummax$data$mf
vit_num <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  as.numeric(x)
}

vit_cummax <- msm::viterbi.msm(fit_cummax)
stopifnot(
  all(c("subject", "time", "observed", "fitted") %in% names(vit_cummax)),
  nrow(vit_cummax) == nrow(vit_mf),
  identical(as.character(vit_cummax$subject),
            as.character(vit_mf[["(subject)"]])),
  identical(vit_num(vit_cummax$time), vit_num(vit_mf[["(time)"]])),
  identical(vit_num(vit_cummax$observed), vit_num(vit_mf[["(state)"]]))
)

vit_history <- tibble(
  lopnr = as.character(vit_mf[["(subject)"]]),
  years = vit_num(vit_mf[["(time)"]]),
  observed = vit_num(vit_mf[["(state)"]]),
  viterbi = vit_num(vit_cummax$fitted),
  row_order = seq_len(nrow(vit_mf))
) %>%
  filter(lopnr %in% as.character(ids_sahl)) %>%
  arrange(lopnr, years, row_order) %>%
  group_by(lopnr) %>%
  mutate(
    # Baseline is 1. Carry forward conclusive grades and exact death;
    # state 99 adds no new information. Cummax and LOCF coincide for
    # monotone conclusive observations.
    locf = cummax(if_else(observed %in% 1:4, observed, 0)),
    next_grade = if_else(observed %in% 1:3, observed, NA_real_)
  ) %>%
  tidyr::fill(next_grade, .direction = "up") %>%
  ungroup()

stopifnot(
  all(vit_history$observed %in% c(1:4, 99)),
  all(vit_history$viterbi %in% 1:4),
  all(vit_history$locf %in% 1:4),
  all(vit_history$viterbi[vit_history$observed != 99] ==
        vit_history$observed[vit_history$observed != 99]),
  all(vit_history$viterbi[vit_history$observed == 99] %in% 1:3),
  all(vit_history$viterbi >= vit_history$locf),
  setequal(unique(vit_history$lopnr), as.character(ids_sahl))
)

vit_checks <- vit_history %>%
  group_by(lopnr) %>%
  summarise(baseline_ok = first(years) == 0 & first(observed) == 1,
            monotone = all(diff(viterbi) >= 0),
            .groups = "drop")
stopifnot(all(vit_checks$baseline_ok), all(vit_checks$monotone))

# A preceding grade 3, or identical known grades before and after a
# censored observation, uniquely identifies its state under monotonicity.
# Stratify by whether a genuine angiography occurred before/after it.
vit_assessments <- assessment_dat %>%
  transmute(lopnr = as.character(lopnr), years = as.numeric(years)) %>%
  distinct() %>%
  group_by(lopnr) %>%
  summarise(first_assessment = min(years), last_assessment = max(years),
            n_assessments = n(), .groups = "drop")

vit_unknown <- vit_history %>%
  filter(observed == 99) %>%
  left_join(vit_assessments, by = "lopnr") %>%
  mutate(
    n_assessments = coalesce(n_assessments, 0L),
    assessment_pattern = case_when(
      n_assessments == 0L ~ "Never examined",
      years < first_assessment ~ "Before first examination",
      years > last_assessment ~ "After last examination",
      TRUE ~ "Between examinations / same time"
    ),
    grade_identified = locf == 3 |
      (!is.na(next_grade) & next_grade == locf),
    changed = viterbi != locf
  )

stopifnot(!any(vit_unknown$grade_identified & vit_unknown$changed))

vit_locf_table <- with(vit_unknown,
  table(LOCF = factor(locf, levels = 1:3),
        Viterbi = factor(viterbi, levels = 1:3)))
print(addmargins(vit_locf_table))

# Overall and stratified summaries: report observation and patient
# denominators separately, and distinguish logically determined states.
summarise_vit <- function(dat) {
  dat %>%
    summarise(
      n_unknown_rows = n(),
      n_rows_changed = sum(changed),
      pct_rows_changed = 100 * mean(changed),
      n_patients_with_unknown = n_distinct(lopnr),
      n_patients_changed = n_distinct(lopnr[changed]),
      pct_patients_changed = if (n_distinct(lopnr) > 0) {
        100 * n_distinct(lopnr[changed]) / n_distinct(lopnr)
      } else NA_real_,
      n_identified_rows = sum(grade_identified),
      n_ambiguous_rows = sum(!grade_identified),
      pct_ambiguous_changed = if (any(!grade_identified)) {
        100 * mean(changed[!grade_identified])
      } else NA_real_,
      .groups = "drop"
    )
}

vit_locf_overall <- summarise_vit(vit_unknown)
vit_locf_by_pattern <- summarise_vit(
  group_by(vit_unknown, assessment_pattern)
)
print(vit_locf_overall, width = Inf)
print(vit_locf_by_pattern, n = Inf, width = Inf)

# Patients may contribute to several information-pattern groups.
# Keep discordant rows for local inspection; do not export patient IDs.
vit_locf_discordant <- vit_unknown %>%
  filter(changed) %>%
  select(lopnr, years, locf, viterbi, next_grade, assessment_pattern)

# 19b. Compare the entire observed prevalence curves -------------------
# Reproduce msm 1.8.2 observed.msm() with interp = "start" and our
# administrative-censoring correction. Both methods have identical
# observation rows, evaluation times and eligible patients.
# Do NOT delete terminal state-99 rows (would shorten follow-up).
vit_ids <- as.character(ids_sahl)
vit_pat <- patient_dat[match(vit_ids, as.character(patient_dat$lopnr)), ]
stopifnot(
  identical(as.character(vit_pat$lopnr), vit_ids),
  !anyNA(vit_pat$obs_yrs)
)
vit_split <- split(vit_history, vit_history$lopnr)

vit_grid <- matrix(NA_integer_, nrow = length(vit_ids), ncol = length(times))
locf_grid <- vit_grid

for (i in seq_along(vit_ids)) {
  h <- vit_split[[vit_ids[i]]]
  stopifnot(
    nrow(h) > 0L,
    !is.unsorted(h$years),
    max(h$years) == vit_pat$last_time[i],
    min(h$years) == vit_pat$first_time[i]
  )

  # Last observation at or before t (last fitted row at tied times).
  j <- findInterval(times, h$years)
  eligible <- j > 0L & (
    times <= max(h$years) |
      (tail(h$observed, 1) == 4 & times <= vit_pat$obs_yrs[i])
  )

  vit_grid[i, eligible] <- h$viterbi[j[eligible]]
  locf_grid[i, eligible] <- h$locf[j[eligible]]
}

stopifnot(
  identical(is.na(vit_grid), is.na(locf_grid)),
  identical(vit_grid == 4, locf_grid == 4),
  all(vit_grid >= locf_grid, na.rm = TRUE)
)

grid_counts <- function(x) {
  out <- vapply(1:4, function(k) colSums(x == k, na.rm = TRUE),
                numeric(ncol(x)))
  colnames(out) <- paste("State", 1:4)
  cbind(out, Total = rowSums(out))
}

vit_counts <- grid_counts(vit_grid)
locf_counts <- grid_counts(locf_grid)
stored_counts <- prev_cummax$Observed[, c(1:4, match("Total", colnames(prev_cummax$Observed)))]

# CRITICAL: reproduce the primary LOCF observed counts at EVERY grid time.
# Stop if not identical, rather than silently compare different samples.
stopifnot(
  isTRUE(all.equal(unname(locf_counts), unname(stored_counts),
                   tolerance = 0, check.attributes = FALSE)),
  all(vit_counts[, "Total"] == locf_counts[, "Total"]),
  all(vit_counts[, 4] == locf_counts[, 4])
)

grid_percent <- function(counts) {
  denom <- counts[, "Total"]
  100 * counts[, 1:4, drop = FALSE] /
    ifelse(denom > 0, denom, NA_real_)
}

vit_pct <- grid_percent(vit_counts)
locf_pct <- grid_percent(locf_counts)
stored_pct <- as.matrix(prev_cummax[["Observed percentages"]])
nonempty_locf <- locf_counts[, "Total"] > 0
stopifnot(isTRUE(all.equal(
  unname(locf_pct[nonempty_locf, , drop = FALSE]),
  unname(stored_pct[nonempty_locf, , drop = FALSE]),
  tolerance = 1e-8, check.attributes = FALSE
)))

# Positive differences mean more patients in that state under Viterbi.
vit_delta_pp <- vit_pct - locf_pct
stopifnot(
  all(vit_delta_pp[, 1] <= 1e-8, na.rm = TRUE),
  all(vit_delta_pp[, 3] >= -1e-8, na.rm = TRUE),
  all(abs(vit_delta_pp[, 4]) <= 1e-8, na.rm = TRUE)
)

vit_grid_summary <- tibble(
  years = times,
  n_contributing = vit_counts[, "Total"],
  n_event_free = rowSums(vit_counts[, 1:3, drop = FALSE]),
  n_different = colSums(vit_grid != locf_grid, na.rm = TRUE)
) %>%
  mutate(
    pct_all_different = if_else(n_contributing > 0,
                               100 * n_different / n_contributing, NA_real_),
    pct_event_free_different = if_else(n_event_free > 0,
                                      100 * n_different / n_event_free, NA_real_)
  )

vit_annual <- vit_grid_summary %>% filter(years %in% 0:max_years)
print(vit_annual, n = Inf, width = Inf)

# Compare percentages and differences in percentage points at all times.
# The annual table includes the protocol years 1, 3 and 6.
vit_prev_comparison <- bind_rows(lapply(1:4, function(k) {
  tibble(
    years = times,
    state = state_labels[k],
    viterbi = vit_pct[, k],
    locf = locf_pct[, k],
    modelled = prev_cummax[["Expected percentages"]][, k],
    difference_pp = vit_delta_pp[, k]
  )
})) %>%
  mutate(state = factor(state, levels = state_labels))

vit_annual_prevalence <- vit_prev_comparison %>%
  filter(years %in% 0:max_years) %>%
  arrange(years, state) %>%
  mutate(across(c(viterbi, locf, modelled, difference_pp), ~ round(.x, 2)))
print(vit_annual_prevalence, n = Inf, width = Inf)

vit_max_difference <- vit_prev_comparison %>%
  filter(is.finite(difference_pp)) %>%
  group_by(state) %>%
  slice_max(abs(difference_pp), n = 1, with_ties = FALSE) %>%
  transmute(years, viterbi, locf, difference_pp,
            max_abs_difference_pp = abs(difference_pp)) %>%
  ungroup()
print(vit_max_difference, n = Inf, width = Inf)

# 19c. Separate diagnostic figure, without overwriting the main GoF ----
# Show all three curves to judge practical impact on informal GoF.
# No fixed 0-20% upper limit: do not hide possible differences.
vit_plot_data <- vit_prev_comparison %>%
  select(years, state, viterbi, locf, modelled) %>%
  pivot_longer(cols = c(viterbi, locf, modelled),
               names_to = "method", values_to = "prevalence") %>%
  mutate(method = factor(method,
                         levels = c("viterbi", "locf", "modelled"),
                         labels = c("Viterbi", "LOCF", "Modelled")))

p_vit_locf <- ggplot(vit_plot_data,
                     aes(years, prevalence, colour = method, linetype = method)) +
  geom_line(linewidth = 0.9, na.rm = TRUE) +
  facet_wrap(~ state, ncol = 2, scales = "free_y") +
  common_x +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  scale_colour_manual(values = c("Viterbi" = col_obs,
                                 "LOCF" = "#333333",
                                 "Modelled" = col_pred)) +
  scale_linetype_manual(values = c("Viterbi" = "solid", "LOCF" = "dotted",
                                   "Modelled" = "dashed")) +
  labs(x = "Years since HTx", y = "Prevalence (%)") +
  theme_common +
  theme(strip.background = element_rect(fill = "#E6E6E6", colour = "#BDBDBD",
                                        linewidth = 0.5))

print(p_vit_locf)
ggsave("FYND_Viterbi_vs_LOCF_Sahlgrenska.png", plot = p_vit_locf,
       width = 10, height = 6.5, units = "in", dpi = 400, bg = "white")

# Isolate the difference even when the prevalence curves overlap.
p_vit_difference <- ggplot(vit_prev_comparison, aes(years, difference_pp)) +
  geom_hline(yintercept = 0, colour = "#BDBDBD", linetype = "dashed") +
  geom_line(colour = col_rec, linewidth = 0.9, na.rm = TRUE) +
  facet_wrap(~ state, ncol = 2) +
  common_x +
  labs(x = "Years since HTx", y = "Viterbi minus LOCF (percentage points)") +
  theme_common +
  theme(strip.background = element_rect(fill = "#E6E6E6", colour = "#BDBDBD",
                                        linewidth = 0.5))
print(p_vit_difference)

# Similar curves imply little numerical influence from Viterbi relative
# to LOCF. They do NOT establish that either curve is unbiased. LOCF can
# underestimate progression between genuine assessments. Death/Re-HTx
# and all time-specific denominators must be identical.
