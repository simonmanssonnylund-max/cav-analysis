# =====================================================================
# FYND / CAV: temporary code snippets for the year-1 effect on q12
# Copy the relevant blocks into the existing scripts, then discard this
# file. This is a collection of replacement snippets, NOT a sourceable
# analysis script. The other model specifications remain unchanged.
# =====================================================================

# =====================================================================
# A. FYND_cummax_model.R
# =====================================================================

# A1. Insert immediately before section 5 (model fitting).
# 4.6. Introduce the progression intensity cutoff ----------------------

progress_cutoff <- 1

msm_dat_cummax <- msm_dat_cummax %>%
  group_by(lopnr) %>%
  group_modify(~ {
    d <- arrange(.x, years)

    # Insert an unknown-living row at the cutoff only where necessary.
    # Copy the preceding covariate profile to preserve the original
    # piecewise-constant covariate histories.
    if (
      min(d$years) < progress_cutoff &&
      max(d$years) > progress_cutoff &&
      !any(d$years == progress_cutoff)
    ) {
      j <- tail(which(d$years < progress_cutoff), 1)
      new_row <- d[j, , drop = FALSE]
      new_row$years <- progress_cutoff
      new_row$state <- 99
      new_row$statemax <- 99

      if ("artificial" %in% names(d)) {
        new_row$artificial <- TRUE
      }

      d <- bind_rows(d, new_row)
    }

    d %>%
      arrange(years) %>%
      mutate(progress_late = as.numeric(years >= progress_cutoff))
  }) %>%
  ungroup() %>%
  arrange(lopnr, years)

# A2. Replace the covariates argument in msm() with the following.
# Keep your current constraint argument unchanged.
# The block is commented because it belongs INSIDE the msm() call.
#
# covariates = list(
#   "1-2" = ~ sex + age + tx_era + progress_late,
#   "1-4" = ~ sex + age + tx_era + post_cut,
#   "2-3" = ~ sex + age + tx_era,
#   "2-4" = ~ sex + age + tx_era,
#   "3-4" = ~ sex + age + tx_era
# ),

# A3. Section 6: replace the old parameter-count check.
# Assumes your latest M0 has 13 free parameters (separate era effects
# for q12 and q23). M1 has one additional parameter.

stopifnot(length(pd_cummax$optpars) == 14L)

# A4. Section 7: extract the new period HR and its confidence interval.

hazard.msm(fit_cummax)[["progress_late"]]

# =====================================================================
# B. FYND_GoF_cummax_Sahlgrenska.R
# =====================================================================

# B1. Section 1: replace q_names and define the progression cutoff.

q_names <- c("sex", "age", "tx_era", "post_cut", "progress_late")
progress_cutoff <- 1

# B2. Section 2: replace the definition of times.
# Keep the existing definition and checks of cut_time (mortality cutoff).

times <- sort(unique(c(
  seq(0, max_years, by = 0.05),
  cut_time,
  progress_cutoff
)))

# Optional validation: place after mf is defined in section 2.
stopifnot(
  all(mf$progress_late == as.numeric(mf[["(time)"]] >= progress_cutoff))
)

# B3. Section 5: replace complete_covhist() with this full definition.
# Retain the original deterministic age and early mortality corrections.
# Also extend progress_late beyond the last observed time (including
# after death) when computing modelled occupancy probabilities.

complete_covhist <- function(dat, horizon, cutoff) {
  dat <- dat[order(dat$time), , drop = FALSE]
  dat <- dat[!duplicated(dat$time, fromLast = TRUE), , drop = FALSE]
  original_times <- dat$time

  stopifnot(
    length(original_times) >= 1L,
    abs(original_times[1]) < 1e-10,
    !anyNA(dat[, q_names, drop = FALSE])
  )

  last_time <- max(original_times)
  age_at_tx <- dat$age[1] - original_times[1]
  annual <- seq(0, ceiling(horizon), by = 1)
  future_age <- annual[annual > last_time & annual <= horizon]

  new_times <- sort(unique(c(
    original_times,
    future_age,
    if (cutoff <= horizon) cutoff,
    if (progress_cutoff <= horizon) progress_cutoff
  )))

  ind <- findInterval(new_times, original_times)
  out <- dat[ind, , drop = FALSE]
  out$time <- new_times
  inserted <- !new_times %in% original_times

  out$age[inserted] <- age_at_tx + new_times[inserted]

  early_late <- ifelse(new_times < cutoff, "Before", "After")
  out$post_cut <- if (is.factor(dat$post_cut)) {
    factor(early_late, levels = levels(dat$post_cut))
  } else {
    early_late
  }

  out$progress_late <- as.numeric(out$time >= progress_cutoff)

  stopifnot(!anyNA(out$post_cut), !anyDuplicated(out$time))
  out
}

# B4. Section 8: add this alongside the existing patch_env assignments.
patch_env$progress_cutoff <- progress_cutoff

# Optional validation: add after h_check has been constructed in section 8.
stopifnot(
  progress_cutoff %in% h_check$time,
  all(h_check$progress_late == as.numeric(h_check$time >= progress_cutoff))
)

# =====================================================================
# C. Rerun the updated model and GoF scripts, followed by grey strips.
# The LOCF observed prevalence, recency/absence and denominator logic
# need no modification. Keep your local plot limits and formatting.
# =====================================================================
