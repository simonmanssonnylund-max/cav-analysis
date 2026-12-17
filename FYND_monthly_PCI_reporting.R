# ======================================================================
# CAV: POST-ESTIMATION FOR THE MONTHLY LOG-TIME + PCI MODEL
# ======================================================================
# Source AFTER the existing transition summaries, add_time_updates(),
# and model fits. This replaces the old downstream reporting sections.
# Required objects (from your current local analysis):
#   fit_cummax_pci_tvti_monthly, msm_dat_final3_monthly, cens_time, projroot
# No refitting or changes to the existing model/data objects.
# For a Sahlgrenska-only refit, set options(cav.analysis.cohort = "Sahlgrenska").
# All generated files go to file.path(projroot, "Output").
# Keep this Output directory and clinical results out of public Git.
#
# Model: irreversible states 1,2,3; exact absorbing death/re-HTx (4);
# unknown living state 99; separate log_time coefficients on 1->2,2->3;
# previous PCI on 2->3; age and early mortality as fitted.
# For the GoF plot, use the actual fitted covariate histories and
# propagate probabilities from baseline without conditioning on later
# states. Beyond last observation, extend deterministic covariates and
# freeze PCI status. This is a fixed-history plug-in prediction, not a
# marginal prediction from a joint model of PCI and CAV.
# ======================================================================

library(msm)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

# Write all generated files to the project's Output directory.
stopifnot(exists("projroot"), is.character(projroot),
          length(projroot) == 1L, !is.na(projroot), nzchar(projroot))
output_dir <- file.path(projroot, "Output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(output_dir))

# 1. Select model and validate inputs -----------------------------------
# Default remains the pooled model; select the separately fitted Sahl
# model using options(cav.analysis.cohort = "Sahlgrenska").
analysis_cohort <- getOption("cav.analysis.cohort", "Pooled")
stopifnot(is.character(analysis_cohort), length(analysis_cohort) == 1L,
          analysis_cohort %in% c("Pooled", "Sahlgrenska"))
if (analysis_cohort == "Sahlgrenska") {
  fit_final <- fit_cummax_pci_tvti_monthly_sahl
  dat_final <- msm_dat_final3_monthly_sahl
  stopifnot(all(as.character(dat_final$unit) == "Sahlgrenska"))
} else {
  fit_final <- fit_cummax_pci_tvti_monthly
  dat_final <- msm_dat_final3_monthly
}
# Preserve pooled outputs; append a suffix for the centre-only refit.
output_name <- function(filename) {
  if (analysis_cohort == "Sahlgrenska")
    sub("(\\.[^.]+)$", "_Sahl_only\\1", filename)
  else filename
}
message("Fitted cohort: ", analysis_cohort)
max_years <- 7
q_names <- c("sex", "age", "tx_era", "post_cut",
             "has_had_pci", "log_time")
col_obs <- "#9EB8B7"
col_pred <- "#651220"
col_rec <- "#405C5B"
state_labels <- c("FYND = 1", "FYND = 2", "FYND >= 3", "Death/Re-HTx")

stopifnot(inherits(fit_final, "msm"),
          identical(fit_final$center, FALSE),
          is.null(fit_final$pci), !fit_final$emodel$misc,
          fit_final$qmodel$nstates == 4,
          isTRUE(fit_final$paramdata$opt$convergence == 0))
if (!isTRUE(fit_final$foundse)) {
  stop("The selected model did not obtain valid standard errors.")
}
mf <- model.frame(fit_final)
stopifnot(all(q_names %in% names(mf)),
          setequal(q_names, attr(mf, "covnames")),
          all(c("lopnr", "years", "state", "unit", q_names) %in% names(dat_final)),
          all(c("lopnr", "obs_yrs") %in% names(cens_time)),
          !anyDuplicated(cens_time$lopnr),
          is.numeric(cens_time$obs_yrs))

same <- function(a, b, tol = 1e-10) {
  isTRUE(all.equal(a, b, tolerance = tol, check.attributes = FALSE))
}
# The fitted frame is authoritative for times, grades and covariates.
# The local dataset is used only for centre labels; verify row linkage.
fit_ids <- mf[["(subject)"]]
fit_times <- mf[["(time)"]]
fit_states <- as.numeric(as.character(mf[["(state)"]]))
dat_sorted <- dat_final %>%
  arrange(lopnr, years)
stopifnot(nrow(mf) == nrow(dat_sorted),
          same(as.character(fit_ids), as.character(dat_sorted$lopnr)),
          same(fit_times, dat_sorted$years),
          same(fit_states, as.numeric(as.character(dat_sorted$state))))
for (nm in q_names) {
  stopifnot(same(as.character(mf[[nm]]), as.character(dat_sorted[[nm]])))
}
stopifnot(all(fit_states %in% c(1:4, 99)), !anyNA(mf[, q_names]),
          same(mf$log_time, log1p(fit_times)),
          setequal(unique(as.character(mf$post_cut)), c("Before", "After")),
          all(as.character(mf$has_had_pci) %in% c("FALSE", "TRUE")))

cut_time <- min(fit_times[as.character(mf$post_cut) == "After"])
stopifnot(is.finite(cut_time), cut_time > 0, cut_time < max_years)
away <- abs(fit_times - cut_time) > 1e-8
stopifnot(all(as.character(mf$post_cut)[away] ==
                ifelse(fit_times[away] < cut_time, "Before", "After")))
message("Inferred early mortality cutoff (days): ", cut_time * 365.25)

mf_dat <- data.frame(lopnr = as.character(fit_ids),
                     years = fit_times, state = fit_states,
                     unit = as.character(dat_sorted$unit),
                     mf[, q_names, drop = FALSE],
                     check.names = FALSE)
histories <- split(mf_dat, mf_dat$lopnr)
stopifnot(all(vapply(histories, function(h) {
  pci <- as.character(h$has_had_pci) == "TRUE"
  h$years[1] == 0 && h$state[1] == 1 &&
    !is.unsorted(h$years) && length(unique(h$unit)) == 1L &&
    all(diff(h$state[h$state %in% 1:4]) >= 0) &&
    all(diff(as.integer(pci)) >= 0) &&
    sum(h$state == 4) <= 1L &&
    (!any(h$state == 4) || tail(h$state, 1) == 4) &&
    max(h$years) <= if (h$unit[1] == "Sahlgrenska") 7 + 1e-8 else 2 + 1e-8
}, logical(1))))

# 2. Encode covariates exactly as in the fitted model -------------------
# Preserve fitted factor levels and contrast coding, rather than relying
# on dummy-variable names hard-coded for an earlier model.
mm_fit <- model.matrix(fit_final)
covlabs <- fit_final$qcmodel$covlabels
stopifnot(length(covlabs) > 0L,
          all(covlabs %in% colnames(mm_fit)),
          nrow(mm_fit) == nrow(mf))
cov_formula <- reformulate(q_names)
contrasts_fit <- attr(mm_fit, "contrasts")

encode_covariates <- function(d) {
  d <- as.data.frame(d)
  for (nm in q_names) {
    if (is.factor(mf[[nm]])) {
      d[[nm]] <- factor(as.character(d[[nm]]), levels = levels(mf[[nm]]),
                         ordered = is.ordered(mf[[nm]]))
    } else if (is.logical(mf[[nm]])) {
      d[[nm]] <- as.logical(d[[nm]])
    } else if (is.character(mf[[nm]])) {
      d[[nm]] <- factor(as.character(d[[nm]]),
                         levels = sort(unique(mf[[nm]])))
    }
  }
  mm <- model.matrix(cov_formula, data = d, contrasts.arg = contrasts_fit)
  stopifnot(nrow(mm) == nrow(d), all(covlabs %in% colnames(mm)))
  mm[, covlabs, drop = FALSE]
}
stopifnot(same(encode_covariates(mf), mm_fit[, covlabs, drop = FALSE]))

Qpos <- cbind(c(1,1,2,2,3), c(2,4,3,4,4))

# Always strip the special msm.est class and dimnames before numerical
# comparisons. Use the public API to obtain both baseline and covariate
# coefficients; no assumption about the ordering of internal Qmatrices.
api_Q <- function(z) {
  stopifnot(length(z) == length(covlabs))
  z <- as.list(setNames(as.numeric(z), covlabs))
  q <- qmatrix.msm(fit_final, covariates = z, ci = "none")
  stopifnot(length(q) == 16L)
  matrix(as.numeric(q), nrow = 4, ncol = 4)
}
zero_covs <- setNames(numeric(length(covlabs)), covlabs)
Q0 <- api_Q(zero_covs)
allowed <- matrix(FALSE, 4, 4)
allowed[Qpos] <- TRUE
stopifnot(all(Q0[allowed] > 0),
          all(Q0[!allowed & row(Q0) != col(Q0)] == 0))
log_q0 <- log(Q0[Qpos])

# In this log-linear model the log-rate difference at a unit contrast
# versus zero is the coefficient of that contrast, including constraints.
beta <- vapply(covlabs, function(nm) {
  z <- zero_covs
  z[nm] <- 1
  log(api_Q(z)[Qpos]) - log_q0
}, numeric(nrow(Qpos)))
stopifnot(all(is.finite(beta)))

Q_from_rates <- function(rates) {
  q <- matrix(0, 4, 4)
  q[Qpos] <- rates
  diag(q) <- -rowSums(q)
  q
}
rates_from_data <- function(d) {
  mm <- encode_covariates(d)
  exp(sweep(mm %*% t(beta), 2, log_q0, "+"))
}

# Validate the actual numerical rates against msm, using fitted profiles
# including different PCI statuses and time/mortality covariates.
idx <- unique(c(
  round(seq(1, nrow(mf), length.out = 12)),
  which(as.character(mf$has_had_pci) == "TRUE")[1L],
  which(as.character(mf$post_cut) == "Before")[1L]
))
idx <- idx[!is.na(idx)]
rates_check <- rates_from_data(mf[idx, , drop = FALSE])
max_q_error <- 0
for (j in seq_along(idx)) {
  q_api <- api_Q(mm_fit[idx[j], covlabs])
  q_fast <- Q_from_rates(rates_check[j, ])
  err <- max(abs(q_fast - q_api))
  max_q_error <- max(max_q_error, err)
  if (!isTRUE(all.equal(as.numeric(q_fast), as.numeric(q_api),
                        tolerance = 1e-8))) {
    print(q_fast)
    print(q_api)
    stop("Reconstructed intensity matrix differs numerically from msm: ",
         "fitted row ", idx[j], "; maximum absolute difference = ",
         format(err, digits = 12))
  }
}
message("Intensity reconstruction validated; maximum absolute difference: ",
        format(max_q_error, scientific = TRUE, digits = 4))

# 3. HELPERS / REPRESENTATIVE COVARIATE PROFILE -------------------------
mode1 <- function(x) names(which.max(table(x)))
baseline_df <- mf_dat %>% filter(!duplicated(lopnr))
age_ref <- mean(baseline_df$age)
sex_ref <- mode1(baseline_df$sex)
era_ref <- mode1(baseline_df$tx_era)

# Representative profile (pooled baseline mean age/modal sex and era).
# 'age_value' is attained age at the evaluation time, not baseline age.
# No centre dummy: the final model does not include centre.
make_covlist <- function(age_value, sex_value = sex_ref,
                         era_value = era_ref, period_value = "After",
                         time_value = 0, pci_value = FALSE) {
  nd <- data.frame(sex = sex_value, age = age_value, tx_era = era_value,
                   post_cut = period_value, has_had_pci = pci_value,
                   log_time = log1p(time_value))
  z <- encode_covariates(nd)[1, ]
  as.list(setNames(as.numeric(z), covlabs))
}

# Hypothetical reference history with monthly log_time updates, annual
# age updates, early mortality cutoff, and optional specified first PCI.
# Age is also updated at the early mortality cutoff (as in the earlier
# reference-profile helper); otherwise monthly rows do not update age.
make_piecewise_profile <- function(tmax, age0 = age_ref,
                                   sex0 = sex_ref, era0 = era_ref,
                                   pci_time = Inf) {
  stopifnot(length(tmax) == 1L, is.finite(tmax), tmax > 0,
            length(pci_time) == 1L, !is.na(pci_time), pci_time >= 0)
  monthly <- seq(0, ceiling(tmax), by = 1/12)
  cuts <- sort(unique(c(monthly, cut_time, pci_time)))
  cuts <- cuts[is.finite(cuts) & cuts > 0 & cuts < tmax]
  starts <- c(0, cuts)
  age_times <- sort(unique(c(0:ceiling(tmax), cut_time)))
  covs <- lapply(starts, function(t) {
    make_covlist(age0 + age_times[findInterval(t, age_times)],
                 sex_value = sex0, era_value = era0,
                 period_value = ifelse(t < cut_time, "Before", "After"),
                 time_value = t, pci_value = t >= pci_time)
  })
  list(times = cuts, covariates = covs)
}

label_msm_matrix <- function(x) {
  x %>% mutate(from_state = state_labels[as.integer(as.character(state))],
               to_state = state_labels[as.integer(as.character(tostate))],
               transition = paste0(from_state, " -> ", to_state))
}

# 4. TRANSITION INTENSITIES / HR TABLE ----------------------------------
# A single table of time-invariant adjusted intensities is no longer
# appropriate. Report landmark intensities at 1,3,6 years, for both PCI
# statuses. These are instantaneous rates per person-year, not risks.
# At each landmark, other covariates are held at the representative
# profile with attained age = mean age at HTx + landmark year.
extract_q <- function(fit, covs) {
  qmatrix.msm(fit, covariates = covs, ci = "delta") %>%
    generics::tidy() %>%
    filter(state != tostate) %>%
    label_msm_matrix() %>%
    filter(estimate > 0)
}

transition_intensities <- bind_rows(lapply(c(1,3,6), function(t) {
  bind_rows(lapply(c(FALSE, TRUE), function(pci) {
    extract_q(fit_final, make_covlist(age_ref + t, time_value = t,
                                     pci_value = pci)) %>%
      mutate(year = t, has_had_pci = pci, .before = 1)
  }))
}))
print(transition_intensities, n = Inf)

# Compare the early and later 1->4 rates at the SAME reference covariates.
q14_early_after <- bind_rows(lapply(c("Before", "After"), function(period) {
  extract_q(fit_final, make_covlist(age_ref + cut_time,
    time_value = cut_time, period_value = period)) %>%
    filter(state == 1, tostate == 4) %>%
    mutate(period = period, .before = 1)
}))
print(q14_early_after)

covariate_HRs <- generics::tidy(fit_final) %>%
  filter(parclass == "hr") %>%
  label_msm_matrix() %>%
  transmute(transition, covariate = term, HR = estimate,
            LCL = conf.low, UCL = conf.high, p_value = p.value)
print(covariate_HRs, n = Inf)
# log_time HR is per one-unit increase in log(1+t), not per year.
# The PCI HR is an association conditional on other fitted covariates.
model_fit_stats <- data.frame(model = "Monthly log-time + PCI",
                             cohort = analysis_cohort,
                             n_parameters = length(fit_final$paramdata$optpars),
                             minus2loglik = fit_final$minus2loglik,
                             AIC = AIC(fit_final))
print(model_fit_stats)

# 5. Complete prediction histories -------------------------------------
# Keep every fitted row (including nonmonthly observations) through
# terminal follow-up. At duplicate times, use the last fitted profile
# for the following interval. After terminal observation, carry PCI
# forward and insert monthly log_time updates, annual age updates, and
# the early mortality cutoff if it is still ahead.
# IMPORTANT: at newly inserted MONTHLY rows, carry age from the previous
# completed row; do NOT inadvertently revert to the last observed age
# after a future annual age update.
complete_covhist <- function(h, horizon, cutoff = cut_time) {
  h <- h[order(h$years, seq_len(nrow(h))), , drop = FALSE]
  h <- h[!duplicated(h$years, fromLast = TRUE), , drop = FALSE]
  last_time <- max(h$years)
  stopifnot(h$years[1] == 0, !anyNA(h[, q_names]))
  if (horizon <= last_time) return(h)
  monthly <- seq(0, ceiling(horizon), by = 1/12)
  future <- sort(unique(c(monthly, cutoff)))
  future <- future[future > last_time & future <= horizon]
  if (!length(future)) return(h)

  age0 <- h$age[1]
  prev <- h[nrow(h), , drop = FALSE]
  added <- lapply(future, function(t) {
    new <- prev
    new$years <- t
    new$state <- 99  # placeholder for a covariate update, not observed
    new$log_time <- log1p(t)
    if (abs(t - round(t)) < 1e-10 || abs(t - cutoff) < 1e-10) {
      new$age <- age0 + t
    }
    new$post_cut[] <- ifelse(t < cutoff, "Before", "After")
    # Keep sex, era and last observed PCI status unchanged.
    prev <<- new
    new
  })
  bind_rows(h, bind_rows(added))
}

# Verify the extrapolation on one baseline-only history.
h_check <- complete_covhist(histories[[1]][1, , drop = FALSE], max_years)
stopifnot(all(seq(0, max_years, by = 1/12) %in% h_check$years),
          same(h_check$log_time, log1p(h_check$years)),
          all(as.character(h_check$post_cut) ==
                ifelse(h_check$years < cut_time, "Before", "After")),
          same(h_check$age[match(1:max_years, h_check$years)],
               h_check$age[1] + 1:max_years))

# 6. SAHLGRENSKA: OBSERVED VS MODELLED PREVALENCE -------------------------
# Instead of patching msm's private prevalence functions again, compute
# the same kind of population-average occupancy directly from the
# chronological product of interval transition matrices. This retains
# all fitted covariate updates, including PCI, and avoids aggregation
# of histories or accidental changes to age at inserted monthly rows.
# No conditioning on observed death/state for the modelled probabilities.
# Eligible population at t includes deceased patients up to their
# potential administrative end of follow-up.

ids_sahl <- unique(mf_dat$lopnr[mf_dat$unit == "Sahlgrenska"])
stopifnot(length(ids_sahl) > 0L)
times <- sort(unique(c(seq(0, max_years, by = 0.05), cut_time)))
nt <- length(times)
n <- length(ids_sahl)
censtime_vec <- cens_time$obs_yrs[match(ids_sahl, as.character(cens_time$lopnr))]
stopifnot(!anyNA(censtime_vec), all(censtime_vec >= 0),
          all(censtime_vec <= max_years + 1e-8))

obs_count <- matrix(0, nt, 4)
exp_count <- matrix(0, nt, 4)
n_contrib <- integer(nt)
recency_list <- vector("list", n)

for (i in seq_len(n)) {
  h <- histories[[ids_sahl[i]]]
  last_time <- max(h$years)
  death_time <- if (any(h$state == 4)) min(h$years[h$state == 4]) else Inf
  admin <- censtime_vec[i]
  stopifnot(admin + 1e-8 >= last_time)
  # No extension for living patients lost before administrative end.
  eligible <- times <= admin &
    (times <= last_time | is.finite(death_time))
  at <- which(eligible)
  if (!length(at)) next
  t_eval <- times[at]
  n_contrib[at] <- n_contrib[at] + 1L

  # Observed: cumulative maximum LOCF; the state at a PCI-only or
  # artificial observation is unknown, not a new conclusive assessment.
  obs_state <- cummax(ifelse(h$state == 99, 1, h$state))
  stopifnot(all(obs_state[h$state != 99] == h$state[h$state != 99]))
  observed_at <- obs_state[findInterval(t_eval, h$years)]
  obs_count[cbind(at, observed_at)] <-
    obs_count[cbind(at, observed_at)] + 1

  # Expected: integrate P over exactly the covariate grid used in fitting
  # and extrapolate only beyond terminal observation where required.
  # Plotting times split integration intervals without changing Q.
  full_h <- complete_covhist(h, max(t_eval))
  full_h <- full_h[!duplicated(full_h$years, fromLast = TRUE), , drop = FALSE]
  rate_mat <- rates_from_data(full_h)
  stopifnot(all(is.finite(rate_mat)), all(rate_mat > 0))
  grid <- sort(unique(c(full_h$years[full_h$years <= max(t_eval)], t_eval)))
  eval_idx <- match(t_eval, grid)
  stopifnot(!anyNA(eval_idx), grid[1] == 0)
  p <- c(1,0,0,0)
  probs <- matrix(NA_real_, length(grid), 4)
  probs[1, ] <- p
  for (j in seq_len(length(grid) - 1L)) {
    k <- findInterval(grid[j], full_h$years)
    q <- Q_from_rates(rate_mat[k, ])
    p <- drop(p %*% MatrixExp(q, t = grid[j+1L] - grid[j]))
    probs[j+1L, ] <- p
  }
  pp <- probs[eval_idx, , drop = FALSE]
  stopifnot(all(is.finite(pp)), all(pp >= -1e-8), all(pp <= 1+1e-8),
            max(abs(rowSums(pp) - 1)) < 1e-7)
  exp_count[at, ] <- exp_count[at, , drop = FALSE] + pp

  # Ascertainment: only actual post-baseline conclusive angiographies
  # (states 1:3). State 99 rows, including monthly updates, never count.
  alive_at <- at[times[at] < death_time & times[at] <= last_time]
  if (length(alive_at)) {
    a_times <- sort(unique(h$years[h$years > 0 & h$state %in% 1:3]))
    a_idx <- findInterval(times[alive_at], a_times)
    assessed <- a_idx > 0L
    recency <- rep(NA_real_, length(alive_at))
    recency[assessed] <- times[alive_at][assessed] - a_times[a_idx[assessed]]
    recency_list[[i]] <- data.frame(years = times[alive_at],
                                   assessed = assessed, recency = recency)
  }
  if (i %% 50L == 0L || i == n) message("Predicted ", i, " / ", n, " patients.")
}
stopifnot(all(rowSums(obs_count) == n_contrib),
          all(abs(rowSums(exp_count) - n_contrib) < 1e-5))

state_cols <- paste("State", 1:4)
colnames(obs_count) <- colnames(exp_count) <- state_cols
den <- ifelse(n_contrib > 0, n_contrib, NA_real_)
# Keep the familiar prevalence.msm-like object structure for plotting.
prev_cummax <- list(
  Observed = cbind(obs_count, Total = n_contrib),
  Expected = cbind(exp_count, Total = n_contrib),
  `Observed percentages` = 100 * sweep(obs_count, 1, den, "/"),
  `Expected percentages` = 100 * sweep(exp_count, 1, den, "/")
)
attr(prev_cummax, "observed_method") <- "LOCF"
attr(prev_cummax, "prediction_method") <- "Monthly fixed-history plug-in; PCI frozen after terminal observation"
prev_monthly <- prev_cummax

safe_quantile <- function(z, p) {
  if (all(is.na(z))) return(NA_real_)
  as.numeric(quantile(z, probs = p, na.rm = TRUE))
}
recency_summary <- bind_rows(recency_list) %>%
  group_by(years) %>%
  summarise(n_alive = n(), n_assessed = sum(assessed),
            n_unassessed = sum(!assessed),
            pct_unassessed = 100 * n_unassessed / n_alive,
            median = safe_quantile(recency, 0.50),
            q10 = safe_quantile(recency, 0.10),
            q25 = safe_quantile(recency, 0.25),
            q75 = safe_quantile(recency, 0.75),
            q90 = safe_quantile(recency, 0.90), .groups = "drop")
rec_check <- match(recency_summary$years, times)
stopifnot(all(recency_summary$n_alive == rowSums(obs_count[, 1:3, drop = FALSE])[rec_check]))

# 12. Prepare four-panel prevalence data -------------------------------
obs <- as.data.frame(prev_cummax$`Observed percentages`)
pred <- as.data.frame(prev_cummax$`Expected percentages`)
stopifnot(ncol(obs) == 4, ncol(pred) == 4)
names(obs) <- names(pred) <- paste("State", 1:4)
prev_df <- bind_rows(mutate(obs, years = times, type = "Observed"),
                     mutate(pred, years = times, type = "Modelled")) %>%
  pivot_longer(cols = starts_with("State"), names_to = "state", values_to = "prevalence") %>%
  mutate(state = factor(state, levels = paste("State", 1:4), labels = state_labels),
         type = factor(type, levels = c("Observed", "Modelled")))

# 13. Common plotting theme --------------------------------------------
theme_common <- theme_minimal(base_size = 11, base_family = "Aptos") +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = "#E8E8E8", linewidth = 0.35),
        panel.grid.major.y = element_line(colour = "#E8E8E8", linewidth = 0.35),
        panel.border = element_rect(colour = "#BDBDBD", fill = NA, linewidth = 0.5),
        strip.text = element_text(face = "bold", size = 11),
        axis.text = element_text(colour = "#333333"),
        plot.title = element_text(face = "bold", size = 11),
        legend.position = "bottom", legend.title = element_blank(),
        legend.key.width = grid::unit(1.3, "cm"), plot.margin = margin(6, 8, 6, 8))
common_x <- scale_x_continuous(breaks = 0:max_years, limits = c(0, max_years),
                               expand = expansion(mult = c(0.01, 0.01)))

# Individual panels avoid requiring ggh4x on the offline server.
# The FYND 2 and >=3 panels display 0-10%; FYND 1 and death 0-100%.
# coord_cartesian zooms without discarding data.
make_prev_panel <- function(label, upper) {
  dat <- prev_df %>% filter(state == label)
  if (any(dat$prevalence > upper + 1e-8, na.rm = TRUE)) {
    warning(label, ": prevalence exceeds plotted upper limit of ", upper,
            "%; inspect prev_df or increase the display limit.")
  }
  ggplot(dat, aes(years, prevalence, colour = type, linetype = type)) +
    geom_line(linewidth = 1, na.rm = TRUE) +
    facet_wrap(~ state) +
    scale_colour_manual(values = c("Observed" = col_obs, "Modelled" = col_pred),
                        limits = c("Observed", "Modelled")) +
    scale_linetype_manual(values = c("Observed" = "solid", "Modelled" = "dashed"),
                          limits = c("Observed", "Modelled")) +
    common_x +
    scale_y_continuous(breaks = seq(0, upper, length.out = 5),
                       expand = expansion(mult = c(0, 0))) +
    coord_cartesian(ylim = c(0, upper), expand = FALSE) +
    labs(x = NULL, y = "Prevalence (%)") + theme_common
}

p_prev <- patchwork::wrap_plots(
  make_prev_panel(state_labels[1], 100),
  make_prev_panel(state_labels[2], 10),
  make_prev_panel(state_labels[3], 10),
  make_prev_panel(state_labels[4], 100),
  ncol = 2, guides = "collect"
) & theme(legend.position = "bottom")

# 14. Recency: median, IQR and 10th-90th percentiles --------------------
p_recency <- ggplot(recency_summary, aes(x = years)) +
  geom_ribbon(aes(ymin = q10, ymax = q90), fill = col_obs, alpha = 0.20, na.rm = TRUE) +
  geom_ribbon(aes(ymin = q25, ymax = q75), fill = col_obs, alpha = 0.55, na.rm = TRUE) +
  geom_line(aes(y = median), colour = col_rec, linewidth = 0.9, na.rm = TRUE) +
  common_x + scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +
  labs(title = "Recency of CAV ascertainment", subtitle = "Median, IQR and 10th-90th percentiles",
       x = NULL, y = "Time since last\nassessment (years)") + theme_common

# 15. Absence of ascertainment -----------------------------------------
p_unassessed <- ggplot(recency_summary, aes(years, pct_unassessed)) +
  geom_area(fill = col_obs, alpha = 0.25, na.rm = TRUE) +
  geom_line(colour = col_rec, linewidth = 0.9, na.rm = TRUE) + common_x +
  scale_y_continuous(breaks = seq(0, 100, by = 25), limits = c(0, 100),
                     expand = expansion(mult = c(0, 0.03))) +
  labs(title = "Absence of CAV ascertainment", x = "Years since HTx",
       y = "Patients without prior\nassessment (%)") + theme_common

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


# 7. Save project outputs ------------------------------------------------
out_png <- file.path(output_dir, output_name("FYND_prevalence_GoF_monthly_PCI_Sahlgrenska.png"))
args <- list(filename = out_png, plot = p_gof, width = 10, height = 11.4,
             units = "in", dpi = 400, bg = "white")
if (requireNamespace("ragg", quietly = TRUE)) args$device <- ragg::agg_png
do.call(ggsave, args)

saveRDS(list(prevalence = prev_monthly, times = times,
             recency_summary = recency_summary, denominators = gof_denominators,
             transition_intensities = transition_intensities,
             covariate_HRs = covariate_HRs, q14_early_after = q14_early_after,
             model_fit_stats = model_fit_stats),
        file.path(output_dir, output_name("FYND_monthly_PCI_reporting.rds")))
message("Saved ", out_png)
