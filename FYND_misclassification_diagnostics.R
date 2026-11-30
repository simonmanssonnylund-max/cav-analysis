# =====================================================================
# FYND / CAV: misclassification diagnostics and sensitivity analysis
# =====================================================================
# Purpose
#   1. Describe observed FYND reversals and their relation to PCI.
#   2. Examine whether fitted e31 and e32 are negligible over the observed
#      misclassification covariate support (not just at prior_pci = 0).
#   3. Compare full and restricted emission matrices, with constant and
#      time-dependent PCI effects, using identical fitted observations.
#
# Required objects: fit_adj_alt, msm_dat_final4.
# Optional: fit_adj (previous solution, for comparison).
# Designed for msm 1.8.2 and the model specification in fit_adj_alt.
# No model or data object is overwritten. No files are written by this script.
# Patient-level tables contain IDs: do NOT commit their outputs to Git.
# =====================================================================

library(msm)
library(dplyr)
library(tidyr)

stopifnot(packageVersion("msm") == "1.8.2")
stopifnot(inherits(fit_adj_alt, "msm"))

run_refits <- TRUE          # FALSE: run descriptive diagnostics only
recent_pci_days <- 90       # descriptive cutoff, not a model parameter
# A PCI on the same recorded day as the previous angiography cannot be
# ordered relative to that assessment without finer timestamp information.
tol <- 1e-8                # years; numerical tolerance, not a clinical window
# In our previous GoF script, artificial == TRUE meant inserted observation.
# Change this if your data encode the flag differently.
exclude_artificial <- TRUE
# Numerical description only, not a clinical threshold or a formal test.
small_probability <- 0.001 # 0.1%

# =====================================================================
# 1. EXACT ANALYSIS SAMPLE AND OBSERVATION HISTORY
# =====================================================================
# Use the model frame to avoid inadvertently counting observations excluded
# from the likelihood. Obtain supplementary PCI timing and centre variables
# from the source data. The original, non-monotonised observed FYND is needed.

mf <- model.frame(fit_adj_alt)
needed_mf <- c("(subject)", "(time)", "(state)", "prior_pci", "pci_logtime")
stopifnot(all(needed_mf %in% names(mf)))
needed_src <- c("lopnr", "years", "state", "years_since_last_pci", "unit")
stopifnot(all(needed_src %in% names(msm_dat_final4)))

as_num <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  if (is.logical(x)) return(as.numeric(x))
  as.numeric(x)
}

fitted_rows <- tibble(
  lopnr = as.character(mf[["(subject)"]]),
  years = as_num(mf[["(time)"]]),
  state = as_num(mf[["(state)"]]),
  prior_pci = as_num(mf$prior_pci),
  pci_logtime = as_num(mf$pci_logtime)
)
stopifnot(all(fitted_rows$state %in% c(1:4, 99)),
          all(fitted_rows$prior_pci %in% 0:1),
          all(is.finite(fitted_rows$pci_logtime)))

has_flag <- "artificial" %in% names(msm_dat_final4)
if (!has_flag && exclude_artificial) {
  warning("No artificial flag found: treating post-baseline states 1:3 as genuine assessments.")
}
source_rows <- msm_dat_final4 %>%
  transmute(lopnr = as.character(lopnr), years = as_num(years),
            state = as_num(state), unit = as.character(unit),
            years_since_last_pci = as_num(years_since_last_pci),
            artificial = if (has_flag) as.logical(artificial) else FALSE) %>%
  semi_join(fitted_rows, by = c("lopnr", "years", "state")) %>%
  distinct()
# Do not silently duplicate rows if source observations have conflicting
# timing/centre/flag metadata. Resolve such conflicts in the source first.
stopifnot(!anyDuplicated(source_rows[c("lopnr", "years", "state")]))
stopifnot(nrow(anti_join(fitted_rows, source_rows,
                        by = c("lopnr", "years", "state"))) == 0L)

history <- fitted_rows %>%
  left_join(source_rows, by = c("lopnr", "years", "state")) %>%
  arrange(lopnr, years)
stopifnot(!anyNA(history$unit))
stopifnot(all((history %>% distinct(lopnr, unit) %>% count(lopnr))$n == 1L))

# PCI time is inferred from the recorded time since last PCI. Never use a
# placeholder zero for patients without prior PCI as if it were a PCI date.
# Treat missing or invalid post-PCI durations as unknown, not as no PCI.
history <- history %>%
  mutate(last_pci_time = case_when(
    prior_pci == 1 & is.finite(years_since_last_pci) &
      years_since_last_pci >= -tol ~ years - pmax(years_since_last_pci, 0),
    TRUE ~ NA_real_
  ))

print(history %>% group_by(unit) %>% summarise(
  n_patients = n_distinct(lopnr), n_rows = n(),
  n_state99 = sum(state == 99),
  n_post_pci_missing_time = sum(prior_pci == 1 & is.na(last_pci_time)),
  .groups = "drop"))

# Sanity check: the source time-since-PCI variable should refer to a time
# at/before the row; prior_pci should be nondecreasing. These warnings do
# not silently repair the history.
pci_history_issues <- history %>%
  group_by(lopnr) %>%
  mutate(prior_decreased = prior_pci < lag(prior_pci),
         last_pci_moved_back = last_pci_time < lag(last_pci_time) - tol) %>%
  ungroup() %>%
  filter(prior_decreased %in% TRUE | last_pci_moved_back %in% TRUE)
if (nrow(pci_history_issues)) warning("Check pci_history_issues: inconsistent PCI history.")

# =====================================================================
# 2. CONSECUTIVE CONCLUSIVE ANGIOGRAPHIES
# =====================================================================
# Remove state 99 BEFORE using lag(), otherwise artificial covariate-update
# rows interrupt observed transitions. Death and baseline are not genuine
# angiograms. This is NOT a count of instantaneous latent transitions.
# Keep all centres for diagnostics of the model fitted to all centres.
# Also report Sahlgrenska and the other centres separately below.

assessments <- history %>% filter(years > 0, state %in% 1:3)
if (has_flag && exclude_artificial) {
  print(assessments %>% count(artificial, name = "n_rows"))
  if (anyNA(assessments$artificial)) {
    stop("Missing artificial flag among candidate angiograms: resolve before proceeding.")
  }
  assessments <- assessments %>% filter(!artificial)
}

# Same-time duplicate angiograms require a clinical rule (e.g. pre/post PCI
# order). Do not arbitrarily order different observations at the same time.
assessment_duplicates <- assessments %>% count(lopnr, years) %>% filter(n > 1L)
if (nrow(assessment_duplicates)) {
  stop("Multiple conclusive observations at the same time: inspect assessment_duplicates.")
}

# Check that the retained ascertainment policy is reflected in the data.
if (any(assessments$unit %in% c("Lund", "Stockholm") &
        assessments$years > 2 + tol)) {
  warning("Some Lund/Stockholm angiograms remain after 2 years. Check source data.")
}

observed_pairs <- assessments %>%
  group_by(lopnr) %>% arrange(years, .by_group = TRUE) %>%
  mutate(from = lag(state), to = state,
         t_from = lag(years), t_to = years,
         gap_years = t_to - t_from,
         pci_from = lag(prior_pci), pci_to = prior_pci,
         pci_time_from = lag(last_pci_time), pci_time_to = last_pci_time,
         pci_logtime_from = lag(pci_logtime),
         pci_logtime_to = pci_logtime) %>%
  ungroup() %>% filter(!is.na(from)) %>%
  mutate(
    pair = paste(from, to, sep = " -> "),
    reversal = to < from,
    # Status at both endpoints: not equivalent to intervention in interval.
    pci_status = case_when(
      pci_from == 0 & pci_to == 0 ~ "No prior PCI at either assessment",
      pci_from == 0 & pci_to == 1 ~ "First recorded PCI by second assessment",
      pci_from == 1 & pci_to == 1 ~ "Prior PCI at both assessments",
      TRUE ~ "Inconsistent / unknown"
    ),
    # Latest PCI in (t_from, t_to] detects at least one PCI in the interval,
    # including repeat PCI. We cannot count all procedures from this variable.
    pci_interval = case_when(
      pci_from > pci_to ~ "Unknown / inconsistent",
      pci_to == 0 ~ "No interval PCI",
      !is.finite(pci_time_to) | pci_time_to > t_to + tol ~ "Unknown / inconsistent",
      pci_from == 1 & is.finite(pci_time_from) &
        pci_time_to < pci_time_from - tol ~ "Unknown / inconsistent",
      pci_time_to > t_from + tol ~ "PCI in interval",
      abs(pci_time_to - t_from) <= tol ~ "PCI at first assessment (order unclear)",
      pci_from == 0 ~ "Unknown / inconsistent",
      TRUE ~ "No interval PCI"
    ),
    pci_same_day_to = pci_to == 1 & is.finite(pci_time_to) &
      abs(pci_time_to - t_to) <= tol,
    days_since_pci_to = if_else(pci_to == 1 & is.finite(pci_time_to),
                                (t_to - pci_time_to) * 365.25, NA_real_),
    pci_recency_to = case_when(
      pci_to == 0 ~ "No prior PCI",
      is.na(days_since_pci_to) | days_since_pci_to < -tol ~ "Unknown",
      days_since_pci_to <= tol ~ "Same recorded time",
      days_since_pci_to <= recent_pci_days ~ paste0("1-", recent_pci_days, " days (approx.)"),
      TRUE ~ paste0(">", recent_pci_days, " days")
    )
  )

# 2a. Overall observed transition count matrix. Row denominators consist
# exclusively of conclusive assessments followed by another conclusive one.
# Patients dying / lost before another assessment contribute no such pair.
transition_counts <- with(observed_pairs,
                          table(from = factor(from, levels = 1:3),
                                to = factor(to, levels = 1:3)))
print(transition_counts)
print(round(100 * prop.table(transition_counts, margin = 1), 2))

# 2b. All observed reversals and patient counts, including 2 -> 1 as a
# useful comparator. 3 -> 3 pairs supply the denominator for state 3.
reversal_counts <- observed_pairs %>%
  filter(from %in% 2:3) %>% group_by(from, to) %>%
  summarise(n_pairs = n(), n_patients = n_distinct(lopnr), .groups = "drop") %>%
  group_by(from) %>% mutate(pct_pairs = 100 * n_pairs / sum(n_pairs)) %>% ungroup()
print(reversal_counts, n = Inf)

# 2c. PCI-specific denominator tables. Include stable and upward outcomes
# in the denominators, not just reversals. These are descriptive proportions
# per observed pair, not independent binomial observations or causal effects.
summarise_pairs <- function(dat, ...) {
  dat %>% filter(from %in% 2:3) %>% group_by(from, ...) %>%
    summarise(n_pairs = n(), n_patients = n_distinct(lopnr),
              n_to1 = sum(to == 1), n_to2 = sum(to == 2), n_to3 = sum(to == 3),
              n_reversals = sum(reversal),
              n_patients_reversed = n_distinct(lopnr[reversal]),
              pct_to1 = 100 * n_to1 / n_pairs,
              pct_to2 = 100 * n_to2 / n_pairs,
              pct_to3 = 100 * n_to3 / n_pairs,
              pct_reversals = 100 * n_reversals / n_pairs,
              .groups = "drop")
}
by_pci_status <- summarise_pairs(observed_pairs, pci_status)
by_pci_interval <- summarise_pairs(observed_pairs, pci_interval)
by_pci_recency <- summarise_pairs(observed_pairs, pci_recency_to)
by_centre_pci <- summarise_pairs(observed_pairs, unit, pci_interval)
print(by_pci_status, n = Inf, width = Inf)
print(by_pci_interval, n = Inf, width = Inf)
print(by_pci_recency, n = Inf, width = Inf)
print(by_centre_pci, n = Inf, width = Inf)

# 2d. Timing and interval length for each observed outcome; no adjustment
# for surveillance frequency, centre, severity or repeated measures.
q_safe <- function(z, p) {
  if (!any(is.finite(z))) return(NA_real_)
  unname(quantile(z[is.finite(z)], p))
}
reversal_timing <- observed_pairs %>% filter(from %in% 2:3) %>%
  group_by(pair) %>% summarise(
    n_pairs = n(), n_patients = n_distinct(lopnr),
    n_interval_pci = sum(pci_interval == "PCI in interval"),
    n_pci_same_time_as_second = sum(pci_same_day_to),
    n_post_pci_known_time = sum(is.finite(days_since_pci_to)),
    gap_median = q_safe(gap_years, .5), gap_q25 = q_safe(gap_years, .25),
    gap_q75 = q_safe(gap_years, .75),
    days_pci_median = q_safe(days_since_pci_to, .5),
    days_pci_q25 = q_safe(days_since_pci_to, .25),
    days_pci_q75 = q_safe(days_since_pci_to, .75), .groups = "drop")
print(reversal_timing, n = Inf, width = Inf)

# 2e. Patient-level audit tables. Inspect the prior and subsequent observed
# grades: isolated 3's followed by lower grades may suggest an earlier
# overclassification, rather than a later underclassification of true 3.
# Keep these objects local (patient IDs).
reversal_3 <- observed_pairs %>% filter(from == 3, to %in% 1:2) %>%
  select(lopnr, unit, pair, t_from, t_to, gap_years, pci_from, pci_to,
         pci_time_from, pci_time_to, pci_interval, pci_same_day_to,
         days_since_pci_to, pci_logtime_from, pci_logtime_to)
reversal_3_histories <- history %>% semi_join(reversal_3, by = "lopnr")
# View(reversal_3)
# View(reversal_3_histories)
# Do not export these to a Git-tracked directory.

# =====================================================================
# 3. FITTED MISCLASSIFICATION PROBABILITIES OVER OBSERVED SUPPORT
# =====================================================================
# e_rs = Pr(observed state s | true state r, covariates).
# An observed 3 -> 2 pair need not involve e32: true state 2 could have
# been overclassified as 3 (e23) at the first assessment. Likewise, an
# observed 3 -> 1 could result from e23 followed by e21, without latent
# regression. The numbers in Section 2 are not estimates of e31/e32.

# Use actual combinations of prior_pci and pci_logtime rather than a
# Cartesian product that includes clinically impossible profiles.
profile_data <- history %>% count(prior_pci, pci_logtime, name = "n_model_rows") %>%
  left_join(assessments %>% count(prior_pci, pci_logtime, name = "n_assessments"),
            by = c("prior_pci", "pci_logtime")) %>%
  mutate(n_assessments = coalesce(n_assessments, 0L))

get_E <- function(fit, p, logtime = NULL) {
  cv <- list(prior_pci = p)
  if (!is.null(logtime)) cv$pci_logtime <- logtime
  E <- ematrix.msm(fit, covariates = cv, ci = "none")
  # msm 1.8.2 returns a matrix for ci = "none".
  stopifnot(is.matrix(E), identical(dim(E), c(4L, 4L)),
            all(is.finite(E)), max(abs(rowSums(E) - 1)) < 1e-8)
  E
}

E_baseline <- get_E(fit_adj_alt, 0, 0)
print(E_baseline, digits = 10)

prob_profile <- t(vapply(seq_len(nrow(profile_data)), function(i) {
  E <- get_E(fit_adj_alt, profile_data$prior_pci[i], profile_data$pci_logtime[i])
  c(e12 = E[1, 2], e21 = E[2, 1], e23 = E[2, 3],
    e31 = E[3, 1], e32 = E[3, 2], e3_down = sum(E[3, 1:2]))
}, numeric(6)))
# vapply with an unnamed template may not retain result names on all versions.
colnames(prob_profile) <- c("e12", "e21", "e23", "e31", "e32", "e3_down")
misc_profiles <- bind_cols(profile_data, as.data.frame(prob_profile))

profile_long <- misc_profiles %>%
  pivot_longer(cols = c(e12, e21, e23, e31, e32, e3_down),
               names_to = "probability", values_to = "estimate")

# Separate maxima over all model rows and actual assessment profiles.
# State 99 profiles do not directly identify the emission distribution.
probability_summary <- bind_rows(
  profile_long %>% mutate(support = "All fitted rows", weight = n_model_rows),
  profile_long %>% filter(n_assessments > 0) %>%
    mutate(support = "Conclusive assessments", weight = n_assessments)
) %>% group_by(support, prior_pci, probability) %>%
  summarise(n_profiles = n(), n_rows = sum(weight),
            min = min(estimate), max = max(estimate),
            row_weighted_mean = weighted.mean(estimate, weight),
            n_rows_above_threshold = sum(weight[estimate > small_probability]),
            .groups = "drop")
print(probability_summary, n = Inf, width = Inf)
max_e31 <- max(misc_profiles$e31)
max_e32 <- max(misc_profiles$e32)
max_down <- max(misc_profiles$e3_down)
print(c(max_e31 = max_e31, max_e32 = max_e32, max_e3_down = max_down))
print(misc_profiles %>% slice_max(e3_down, n = 10, with_ties = FALSE), width = Inf)

# A small fitted maximum does not constitute a narrow confidence bound.
# The likelihood/Hessian and the clinical plausibility of structural zeros
# must also be assessed. The restricted model is a sensitivity analysis.

# =====================================================================
# 4. HESSIAN / OPTIMISATION DIAGNOSTICS
# =====================================================================
fit_diagnostics <- function(fit) {
  pd <- fit$paramdata
  H <- pd$opt$hessian
  ev <- if (is.matrix(H) && all(is.finite(H))) {
    eigen((H + t(H))/2, symmetric = TRUE, only.values = TRUE)$values
  } else NA_real_
  code <- pd$opt$convergence
  if (is.null(code)) code <- NA_integer_
  k <- length(pd$optpars)
  tibble(minus2loglik = fit$minus2loglik, n_free = k,
         AIC = fit$minus2loglik + 2*k, convergence = as.integer(code),
         foundse = isTRUE(fit$foundse),
         lambda_min = tail(ev, 1),
         lambda_second_min = if (length(ev) > 1) tail(ev, 2)[1] else NA_real_,
         lambda_max = ev[1],
         positive_definite = all(is.finite(ev)) && all(ev > 0))
}

hessian_directions <- function(fit, n_directions = 2L) {
  pd <- fit$paramdata
  H <- pd$opt$hessian
  if (!is.matrix(H) || !all(is.finite(H))) return(NULL)
  stopifnot(nrow(H) == length(pd$optpars))
  ev <- eigen((H + t(H))/2, symmetric = TRUE)
  # Map free emission logits to the off-diagonal entries in row-major order.
  emission_positions <- which(t(fit$emodel$imatrix) == 1, arr.ind = TRUE)
  p_ind <- which(pd$plabs == "p")
  labels <- pd$plabs
  if (length(p_ind) == nrow(emission_positions)) {
    labels[p_ind] <- paste0("e", emission_positions[, 2], emission_positions[, 1])
  }
  bind_rows(lapply(tail(seq_along(ev$values), n_directions), function(j) {
    tibble(eigenvalue = ev$values[j], opt_index = seq_along(pd$optpars),
           param_index = pd$optpars, parameter = labels[pd$optpars],
           estimate = as.numeric(pd$opt$par), loading = ev$vectors[, j]) %>%
      arrange(desc(abs(loading)))
  }))
}
print(fit_diagnostics(fit_adj_alt))
print(hessian_directions(fit_adj_alt), n = Inf, width = Inf)

# =====================================================================
# 5. RESTRICTED EMISSION MATRIX AND CONSTANT PCI SENSITIVITY ANALYSIS
# =====================================================================
# Model A: full E, prior_pci + pci_logtime (fit_adj_alt).
# Model B: restricted E, prior_pci + pci_logtime.
# Model C: full E, prior_pci only.
# Model D: restricted E, prior_pci only.
# All use the SAME data, Q structure, intensity covariates/constraints,
# early cutoff, exact death specification and censoring scheme.
#
# Original E off-diagonal order: 12, 21, 23, 31, 32.
# Restricted E order: 12, 21, 23.
# PCI affects only log(e21/e22), log(e31/e33), log(e32/e33) in full E.
# In restricted E, only log(e21/e22) can be affected by PCI.
# NOTE: an unchanged upward log-odds does not imply an unchanged upward
# probability in a multinomial logit model.

fix_E_diag <- function(E) {
  diag(E) <- 0
  diag(E) <- 1 - rowSums(E)
  stopifnot(all(E >= 0), all(diag(E) > 0))
  E
}
E_restricted <- E_baseline
E_restricted[3, 1:2] <- 0
E_restricted <- fix_E_diag(E_restricted)
print(E_restricted)

# The user-facing fixedpars index UNIQUE parameters after constraints and
# after excluding transition-specific covariate effects absent from the model.
# In THIS specification: 12 free Q parameters + 5 (or 3) emission logits,
# followed by upward PCI effects (one for each misclassification covariate),
# then downward PCI effects. Therefore:
#   full + time-dependent:       fixedpars = c(18,19), n_free = 19
#   restricted + time-dependent: fixedpars = c(16,17), n_free = 17
#   full + constant:             fixedpars = 18,       n_free = 18
#   restricted + constant:       fixedpars = 16,       n_free = 16
# These numbers are NOT portable to arbitrary model specifications.
# Guard against unintended constraints by inspecting internal fixed flags.

q_nfree <- sum(fit_adj_alt$paramdata$plabs[fit_adj_alt$paramdata$optpars] %in%
                 c("qbase", "qcov"))
stopifnot(q_nfree == 12L, length(fit_adj_alt$paramdata$optpars) == 19L)
stopifnot(identical(as.integer(eval(fit_adj_alt$call$fixedpars)), c(18L, 19L)))
E_allowed <- E_baseline > 0; diag(E_allowed) <- FALSE
E_pattern <- matrix(FALSE, 4, 4)
E_pattern[cbind(c(1,2,2,3,3), c(2,1,3,1,2))] <- TRUE
stopifnot(all(E_allowed == E_pattern))

# Verify the actual parameter flags even if a Hessian is unavailable.
# The source of msm 1.8.2 maps hcov parameters in covariate-within-emission
# order; use that mapping to verify fixed upward and free downward effects.
check_emission_constraints <- function(fit, restricted, time_effect) {
  pd <- fit$paramdata
  k <- if (time_effect) 2L else 1L
  p <- if (restricted) 3L else 5L
  h <- which(pd$plabs == "hcov")
  stopifnot(length(h) == p*k)
  fixed <- matrix(pd$constr[h] %in% pd$constr[pd$fixedpars], nrow = p, byrow = TRUE)
  target <- matrix(rep(c(TRUE, FALSE, TRUE, if (!restricted) c(FALSE,FALSE)),
                       each = k), nrow = p, byrow = TRUE)
  stopifnot(all(fixed == target))
  # Verify constrained effects themselves (log-odds coefficients).
  covnames <- if (time_effect) c("prior_pci", "pci_logtime") else "prior_pci"
  for (nm in covnames) {
    B <- fit$Ematrices[[nm]]
    stopifnot(is.matrix(B), max(abs(c(B[1,2], B[2,3]))) < 1e-10)
    if (!restricted) stopifnot(max(abs(B[3,1:2] - B[2,1])) < 1e-8)
  }
  expected_n <- 12L + p + k
  stopifnot(length(pd$optpars) == expected_n)
  invisible(TRUE)
}
check_emission_constraints(fit_adj_alt, FALSE, TRUE)

# Warm-start Q and its covariate coefficients from the better solution.
# For transition-specific covariates, supply only coefficients for
# transitions where the covariate appears (in row-major transition order).
Q_start <- qmatrix.msm(fit_adj_alt, covariates = 0, ci = "none")
stopifnot(is.matrix(Q_start), identical(dim(Q_start), c(4L,4L)))
Q_pos <- cbind(c(1,1,2,2,3), c(2,4,3,4,4))
Q_cov_start <- lapply(c("sexFemale", "age", "tx_era2012-2024", "post_cutBefore"),
                     function(nm) {
  B <- fit_adj_alt$Qmatrices[[nm]]
  if (!is.matrix(B)) stop("Unexpected Q covariate: ", nm)
  if (nm == "post_cutBefore") as.numeric(B[1,4]) else as.numeric(B[Q_pos])
})
names(Q_cov_start) <- c("sexFemale", "age", "tx_era2012-2024", "post_cutBefore")

# Use the fitted observation frame to check equality after each refit.
check_same_data <- function(fit) {
  newmf <- model.frame(fit)
  for (nm in c("(subject)", "(time)", "(state)", "(obstype)", "(obstrue)",
               "sex", "age", "tx_era", "post_cut", "prior_pci")) {
    if (nm %in% names(mf)) {
      stopifnot(nm %in% names(newmf),
                isTRUE(all.equal(newmf[[nm]], mf[[nm]], check.attributes = FALSE)))
    }
  }
  if ("pci_logtime" %in% names(newmf)) {
    stopifnot(isTRUE(all.equal(newmf$pci_logtime, mf$pci_logtime,
                               check.attributes = FALSE)))
  }
  invisible(TRUE)
}

# Build an explicit update call with literal initial values embedded, so
# subsequent update() calls do not depend on temporary local variables.
# Inherit the same data/censoring/transition-specific formulae from the
# original call, rather than reconstructing them from scratch.
fit_candidate <- function(restricted, time_effect, E, pci_start, decay_start) {
  E <- fix_E_diag(E)
  group <- if (restricted) c(1,2,1) else c(1,2,1,2,2)
  covn <- if (time_effect) c("prior_pci", "pci_logtime") else "prior_pci"
  constraint_e <- setNames(rep(list(group), length(covn)), covn)
  init_e <- list(prior_pci = ifelse(group == 2, pci_start, 0))
  if (time_effect) init_e$pci_logtime <- ifelse(group == 2, decay_start, 0)
  fixed <- 12L + length(group) + seq_along(covn)

  cl <- update(fit_adj_alt, evaluate = FALSE)
  cl$qmatrix <- Q_start
  cl$ematrix <- E
  cl$covinits <- Q_cov_start
  cl$misccovariates <- if (time_effect) ~ prior_pci + pci_logtime else ~ prior_pci
  cl$miscconstraint <- constraint_e
  cl$misccovinits <- init_e
  cl$fixedpars <- fixed
  cl$method <- "BFGS"
  cl$control <- list(trace = 0, maxit = 2000, reltol = 1e-12)
  cl$hessian <- TRUE
  fit <- eval(cl, envir = .GlobalEnv)
  check_same_data(fit)
  check_emission_constraints(fit, restricted, time_effect)
  fit
}

# Starting values: retain the successful baseline matrix, plus alternative
# starts away from zero. Never set an allowed entry to exactly zero in a
# full model: msm interprets this as a structural zero.
E_full_away <- E_baseline
E_full_away[3, 1:2] <- 0.02
E_full_away <- fix_E_diag(E_full_away)
E_full_small <- E_baseline
E_full_small[3, 1:2] <- 0.001
E_full_small <- fix_E_diag(E_full_small)
E_restricted_alt <- E_restricted
E_restricted_alt[1,2] <- 0.04
E_restricted_alt[2,1] <- 0.20
E_restricted_alt[2,3] <- 0.10
E_restricted_alt <- fix_E_diag(E_restricted_alt)

b_pci <- fit_adj_alt$Ematrices$prior_pci[2,1]
b_decay <- fit_adj_alt$Ematrices$pci_logtime[2,1]
# Three deterministic starts per specification; increase if solutions differ.
starts <- list(
  warm = list(full = E_full_small, restricted = E_restricted,
              pci = b_pci, decay = b_decay),
  away = list(full = E_full_away, restricted = E_restricted_alt,
              pci = 0, decay = 0),
  neutral = list(full = E_baseline, restricted = E_restricted,
                 pci = log(0.25), decay = 0)
)

candidate_fits <- list(full_time = list(existing = fit_adj_alt),
                       restricted_time = list(), full_constant = list(),
                       restricted_constant = list())
fit_errors <- list()

if (run_refits) {
  for (model_name in names(candidate_fits)) {
    restricted <- startsWith(model_name, "restricted")
    time_effect <- endsWith(model_name, "_time")
    for (start_name in names(starts)) {
      message("Fitting ", model_name, " / ", start_name)
      s <- starts[[start_name]]
      result <- tryCatch(fit_candidate(restricted, time_effect,
                                      if (restricted) s$restricted else s$full,
                                      s$pci, s$decay), error = function(e) e)
      if (inherits(result, "error")) {
        fit_errors[[paste(model_name, start_name, sep = "/")]] <- conditionMessage(result)
        warning(model_name, "/", start_name, ": ", conditionMessage(result))
      } else {
        candidate_fits[[model_name]][[start_name]] <- result
      }
    }
  }
}

# =====================================================================
# 6. COMPARE OPTIMISATION, LIKELIHOOD AND AIC
# =====================================================================
# Select best optim-reported converged solution by likelihood, not by whether
# a standard error could be computed. A non-PD Hessian remains a warning.
# Do not substitute a failed optimiser run as the preferred solution.
all_start_results <- bind_rows(lapply(names(candidate_fits), function(nm) {
  fs <- candidate_fits[[nm]]
  bind_rows(lapply(names(fs), function(st) {
    fit_diagnostics(fs[[st]]) %>% mutate(model = nm, start = st, .before = 1)
  }))
})) %>% arrange(model, minus2loglik)
print(all_start_results, n = Inf, width = Inf)
print(fit_errors)

best_start_results <- all_start_results %>%
  filter(convergence == 0, is.finite(minus2loglik)) %>%
  group_by(model) %>% slice_min(minus2loglik, n = 1, with_ties = FALSE) %>%
  ungroup() %>% mutate(delta_AIC = AIC - min(AIC)) %>% arrange(AIC)
print(best_start_results, n = Inf, width = Inf)

best_fits <- setNames(lapply(seq_len(nrow(best_start_results)), function(i) {
  candidate_fits[[best_start_results$model[i]]][[best_start_results$start[i]]]
}), best_start_results$model)

if (run_refits && length(best_fits) < 4L) {
  warning("One or more specifications lack an optim-reported converged fit. Check fit_errors.")
}

# For nested models the unrestricted likelihood should be at least as high.
# A violation suggests local optima or a coding mismatch; it is not evidence
# favouring the restricted model in a likelihood ratio test.
compare_nested <- function(full, restricted, label) {
  if (is.null(full) || is.null(restricted)) return(NULL)
  d <- restricted$minus2loglik - full$minus2loglik
  out <- tibble(comparison = label,
                loss_minus2loglik = d,
                df_difference = length(full$paramdata$optpars) -
                  length(restricted$paramdata$optpars),
                delta_AIC_restricted_minus_full = d + 2*(
                  length(restricted$paramdata$optpars) - length(full$paramdata$optpars)))
  if (d < -1e-4) warning("Restricted likelihood exceeds full likelihood: ", label)
  out
}
model_comparisons <- bind_rows(
  compare_nested(best_fits$full_time, best_fits$restricted_time, "Remove e31/e32, time PCI"),
  compare_nested(best_fits$full_constant, best_fits$restricted_constant, "Remove e31/e32, constant PCI"),
  compare_nested(best_fits$full_time, best_fits$full_constant, "Remove pci_logtime, full E"),
  compare_nested(best_fits$restricted_time, best_fits$restricted_constant, "Remove pci_logtime, restricted E")
)
print(model_comparisons, n = Inf)
# No ordinary chi-square LRT for structural-zero comparisons: the null is
# on the boundary and the usual regularity assumptions fail. Also be cautious
# with Wald intervals and AIC where parameters are near the boundary.

# Inspect the best-fit probabilities and early mortality HR, plus Hessian
# directions, under all four specifications. This checks whether changes in
# the observation process are accompanied by changes in latent progression.
for (nm in names(best_fits)) {
  f <- best_fits[[nm]]
  cat("\n--- ", nm, " ---\n", sep = "")
  print(get_E(f, 0, if (endsWith(nm, "_time")) 0 else NULL), digits = 8)
  print(qmatrix.msm(f, covariates = "mean", ci = "none"))
  print(c(early_HR_1_to_4 = exp(f$Qmatrices$post_cutBefore[1,4])))
  dirs <- hessian_directions(f)
  if (!is.null(dirs)) {
    print(dirs %>% group_by(eigenvalue) %>% slice_head(n = 4) %>% ungroup())
  }
}

# Convenient named output objects (do not overwrite existing fit_constant).
fit_full_time_diag <- best_fits$full_time
fit_restricted_time_diag <- best_fits$restricted_time
fit_full_constant_diag <- best_fits$full_constant
fit_restricted_constant_diag <- best_fits$restricted_constant

# =====================================================================
# 7. INTERPRETATION / NEXT STEPS
# =====================================================================
# - Compare 3 -> 1 and 3 -> 2 reversals with 3 -> 3 pairs, within PCI strata.
# - Inspect individual sequences (locally) for isolated grade-3 readings,
#   timing of PCI and repeated lower findings. Same-day PCI timing can be
#   ambiguous; the recorded latest PCI alone does not establish causality.
# - Small e31/e32 at all observed profiles and negligible likelihood loss
#   support exploring the restricted model. They do not prove that advanced
#   CAV can never be underestimated clinically.
# - Compare constant/time-dependent PCI models on identical observations.
# - Check Hessian eigenvalues, repeated-start agreement and clinical validity
#   before choosing a model. Prefer transparent sensitivity analysis to
#   eliminating parameters solely because their Hessian is ill-conditioned.
# - Repeat the Sahlgrenska prevalence GoF with the selected model, adapting
#   post_cut to the actual new cutoff and the "Before" reference contrast.
#   Do not reuse the old hard-coded 45-day diagnostic without adjustment.
# - No formal inference is made from the observed pair percentages because
#   repeated pairs are dependent and observation/PCI timing is informative.
#
# References (msm 1.8.2):
# https://raw.githubusercontent.com/cran/msm/1.8.2/R/msm.R
# https://raw.githubusercontent.com/cran/msm/1.8.2/R/hmm.R
# https://search.r-project.org/CRAN/refmans/msm/help/msm.html
# =====================================================================
