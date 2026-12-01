# =====================================================================
# FYND / CAV: CUMULATIVE MAXIMUM MULTI-STATE MODEL
# =====================================================================
# Input: msm_dat_final4 (the existing analysis dataset).
# Optional starting values: fit_restricted_constant or fit_adj_alt.
# Output: msm_dat_cummax, fit_cummax, cummax_diagnostics.
#
# Rationale:
# Carry the highest previously observed conclusive FYND grade forward
# to subsequent conclusive angiographies. A lower grade after PCI or
# another source of disagreement is not treated as disease regression.
# This is a conservative classification of the observed disease history,
# not a formal upper bound on latent disease prevalence.
#
# Retain known-alive observations with unknown FYND (state 99), and
# treat progression as interval-censored. Death/Re-HTx (state 4) is
# exact and absorbing. Retain the current early mortality cutoff and
# all existing transition-intensity covariates and constraints.
# No misclassification matrix or PCI-dependent emission effects.
# No modification of the original data or fitted HMM objects.
# =====================================================================

library(dplyr)
library(msm)

# ---------------------------------------------------------------------
# 1. Check the existing analysis dataset
# ---------------------------------------------------------------------

stopifnot(exists("msm_dat_final4"))

required <- c("lopnr", "years", "state", "sex", "age", "tx_era", "post_cut")
stopifnot(all(required %in% names(msm_dat_final4)))

if (anyNA(msm_dat_final4[, required])) {
  stop("Missing required model variables: check the affected rows before fitting.")
}

stopifnot(
  is.numeric(msm_dat_final4$years),
  all(is.finite(msm_dat_final4$years)),
  all(msm_dat_final4$years >= 0),
  is.numeric(msm_dat_final4$state),
  all(msm_dat_final4$state %in% c(1:4, 99))
)

# Keep the latest mortality-period coding (After is the reference).
# Do not recreate post_cut or change its cutoff in this script.
stopifnot(all(as.character(msm_dat_final4$post_cut) %in% c("After", "Before")))

# ---------------------------------------------------------------------
# 2. Construct the cumulative maximum FYND category
# ---------------------------------------------------------------------

msm_dat_cummax <- msm_dat_final4 %>%
  arrange(lopnr, years) %>%
  group_by(lopnr) %>%
  mutate(
    # States 99 and 4 do not enter the running maximum.
    # Baseline is state 1, so a neutral value of 1 is appropriate.
    statemax = cummax(if_else(state %in% 1:3, as.numeric(state), 1)),

    # Preserve the observation scheme:
    # - 99 = known alive, unknown FYND, NOT an observed cumulative grade
    # - 4  = death/Re-HTx
    # - 1:3 = cumulative maximum at conclusive observations
    statemax = case_when(
      state == 99 ~ 99,
      state == 4  ~ 4,
      TRUE        ~ statemax
    )
  ) %>%
  ungroup() %>%
  mutate(post_cut = factor(as.character(post_cut), levels = c("After", "Before")))

# Example: state    = 1, 99, 2, 99, 1, 3, 2, 99, 4
#          statemax = 1, 99, 2, 99, 2, 3, 3, 99, 4

# ---------------------------------------------------------------------
# 3. Validate the transformation
# ---------------------------------------------------------------------

stopifnot(
  nrow(msm_dat_cummax) == nrow(msm_dat_final4),
  identical(msm_dat_cummax$statemax == 99, msm_dat_cummax$state == 99),
  identical(msm_dat_cummax$statemax == 4, msm_dat_cummax$state == 4),
  all(msm_dat_cummax$statemax[msm_dat_cummax$state %in% 1:3] >=
        msm_dat_cummax$state[msm_dat_cummax$state %in% 1:3])
)

history_checks <- msm_dat_cummax %>%
  group_by(lopnr) %>%
  summarise(
    baseline_ok = first(years) == 0 & first(state) == 1,
    monotone = all(diff(statemax[statemax %in% 1:3]) >= 0),
    n_deaths = sum(state == 4),
    death_terminal = !any(state == 4) || last(state) == 4,
    .groups = "drop"
  )

stopifnot(
  all(history_checks$baseline_ok),
  all(history_checks$monotone),
  all(history_checks$n_deaths <= 1),
  all(history_checks$death_terminal)
)

# Conflicting conclusive grades at the same time may require adjudication.
tied_grades <- msm_dat_cummax %>%
  filter(state %in% 1:3) %>%
  group_by(lopnr, years) %>%
  summarise(n_grades = n_distinct(state), .groups = "drop") %>%
  filter(n_grades > 1)

if (nrow(tied_grades) > 0) {
  warning("Different conclusive FYND grades at identical times; review tied_grades.")
}

# Cross-tabulation, including censored and death observations.
cummax_cross_tab <- with(msm_dat_cummax,
  table(state = factor(state, levels = c(1:4, 99)),
        statemax = factor(statemax, levels = c(1:4, 99))))
print(cummax_cross_tab)

# Descriptive summary among conclusive post-HTx observations only.
cummax_changes <- msm_dat_cummax %>%
  filter(years > 0, state %in% 1:3) %>%
  summarise(
    n_assessments = n(),
    n_changed = sum(state != statemax),
    n_patients_changed = n_distinct(lopnr[state != statemax]),
    pct_changed = 100 * n_changed / n_assessments
  )
print(cummax_changes)

# Full histories of affected patients (kept in memory, not exported).
cummax_affected <- msm_dat_cummax %>%
  group_by(lopnr) %>%
  filter(any(state != statemax)) %>%
  ungroup() %>%
  select(any_of(c("lopnr", "years", "unit", "state", "statemax",
                  "prior_pci", "years_since_last_pci", "post_cut")))
print(cummax_affected, n = Inf)

# ---------------------------------------------------------------------
# 4. Initial transition intensity matrix
# ---------------------------------------------------------------------
# Permitted instantaneous transitions: 1->2, 1->4, 2->3, 2->4, 3->4.
# Observed 1->3 changes are possible via an unobserved intermediate state.
# Use the latest HMM's baseline Q only for optimisation starting values.
# The cumulative maximum model estimates its own parameters.

reference_fit <- if (exists("fit_restricted_constant")) {
  fit_restricted_constant
} else if (exists("fit_adj_alt")) {
  fit_adj_alt
} else {
  NULL
}

if (!is.null(reference_fit)) {
  Q_cummax <- qmatrix.msm(reference_fit, covariates = 0, ci = "none")
} else if (exists("Q")) {
  Q_cummax <- Q
} else {
  stop("Provide the existing Q matrix or a fitted HMM for initial intensities.")
}

# Convert to a plain numeric matrix, stripping msm-specific attributes.
Q_cummax <- matrix(as.numeric(Q_cummax), 4, 4,
                   dimnames = dimnames(Q_cummax))
Q_pos <- cbind(c(1, 1, 2, 2, 3), c(2, 4, 3, 4, 4))
allowed <- matrix(FALSE, 4, 4)
allowed[Q_pos] <- TRUE
stopifnot(all(is.finite(Q_cummax)), all(Q_cummax[allowed] > 0),
          all(Q_cummax[!allowed & row(Q_cummax) != col(Q_cummax)] == 0))
diag(Q_cummax) <- 0
diag(Q_cummax) <- -rowSums(Q_cummax)
print(Q_cummax)

# ---------------------------------------------------------------------
# 5. Fit the cumulative maximum multi-state model
# ---------------------------------------------------------------------
# No ematrix, obstrue, misccovariates, miscconstraint or fixedpars.
# Sex, age and era each have a shared progression effect and a separate
# shared mortality effect. The early mortality effect applies to 1->4.
# The same original observation times, including age/post_cut updates,
# are used. State 99 is retained even after a prior conclusive grade.

fit_cummax <- msm(
  statemax ~ years,
  subject = lopnr,
  data = msm_dat_cummax,
  center = FALSE,
  qmatrix = Q_cummax,
  deathexact = 4,
  covariates = list(
    "1-2" = ~ sex + age + tx_era,
    "1-4" = ~ sex + age + tx_era + post_cut,
    "2-3" = ~ sex + age + tx_era,
    "2-4" = ~ sex + age + tx_era,
    "3-4" = ~ sex + age + tx_era
  ),
  constraint = list(
    sexFemale = c(1, 2, 1, 2, 2),
    age = c(1, 2, 1, 2, 2),
    "tx_era2012-2024" = c(1, 2, 1, 2, 2)
  ),
  censor = 99,
  censor.states = 1:3,
  method = "BFGS",
  hessian = TRUE,
  control = list(
    trace = 1,
    REPORT = 1,
    maxit = 2000,
    reltol = 1e-12
  )
)

print(fit_cummax)

# ---------------------------------------------------------------------
# 6. Convergence and specification checks
# ---------------------------------------------------------------------

pd_cummax <- fit_cummax$paramdata
stopifnot(length(pd_cummax$optpars) == 12L)

H_cummax <- pd_cummax$opt$hessian
stopifnot(is.matrix(H_cummax), all(is.finite(H_cummax)))

ev_cummax <- eigen(H_cummax, symmetric = TRUE, only.values = TRUE)$values
print(ev_cummax)

cummax_diagnostics <- data.frame(
  n_parameters = length(pd_cummax$optpars),
  minus2loglik = fit_cummax$minus2loglik,
  AIC = AIC(fit_cummax),
  convergence = pd_cummax$opt$convergence,
  foundse = fit_cummax$foundse,
  min_eigenvalue = min(ev_cummax),
  second_min_eigenvalue = sort(ev_cummax)[2],
  max_eigenvalue = max(ev_cummax),
  positive_definite = all(ev_cummax > 0),
  condition_number = if (all(ev_cummax > 0)) {
    max(ev_cummax) / min(ev_cummax)
  } else {
    NA_real_
  }
)
print(cummax_diagnostics)

if (!isTRUE(fit_cummax$foundse) || !all(ev_cummax > 0) ||
    !isTRUE(pd_cummax$opt$convergence == 0)) {
  warning("Inspect optimisation and Hessian before interpreting estimates.")
}

# Check that the fitted analysis retains all rows supplied.
mf_cummax <- model.frame(fit_cummax)
if (nrow(mf_cummax) != nrow(msm_dat_cummax)) {
  warning("The model frame has a different number of rows than msm_dat_cummax; investigate.")
}

# ---------------------------------------------------------------------
# 7. Principal estimates
# ---------------------------------------------------------------------

# Baseline transition intensities (covariates set to zero).
print(qmatrix.msm(fit_cummax, covariates = 0, ci = "none"))

# Regression HRs, including post_cutBefore.
print(hazard.msm(fit_cummax))

# Compare the early mortality effect with the reference HMM, if available.
# Both models must use the same cutoff for the comparison to be meaningful.
if (!is.null(reference_fit)) {
  early_HR <- c(
    HMM = exp(reference_fit$Qmatrices$post_cutBefore[1, 4]),
    cummax = exp(fit_cummax$Qmatrices$post_cutBefore[1, 4])
  )
  print(early_HR)
}

# Do not compare AIC directly with the HMM: the observed response has
# been transformed. Instead compare substantive transition estimates and
# state occupancy probabilities at identical covariate histories.
# The HMM and cummax model need not estimate exactly the same quantity.
# For the subsequent prevalence diagnostic, use the same Sahlgrenska
# subset and aligned patient-specific censtime as before. The correction
# for deterministic post_cut/age trajectories remains relevant even
# though the HMM misclassification component is no longer needed.
