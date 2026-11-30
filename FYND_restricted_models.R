# =====================================================================
# FYND / CAV: RESTRICTED MISCLASSIFICATION MODELS
# =====================================================================
# Starting model: fit_adj_alt (msm 1.8.2).
# 1. Remove e31 and e32 (structural zeros).
# 2. Additionally remove pci_logtime from the misclassification model.
# 3. Compare likelihoods, AIC, Hessians and substantive estimates.
# All models retain the original data, Q specification, intensity
# covariates, constraints, early mortality cutoff and observation scheme.
# No existing fit is overwritten. No patient-level data are exported.
# =====================================================================

library(msm)
library(dplyr)

stopifnot(packageVersion("msm") == "1.8.2", exists("fit_adj_alt"))

# ---------------------------------------------------------------------
# 1. Initialise from the best full model
# ---------------------------------------------------------------------

mf_original <- model.frame(fit_adj_alt)
pd_original <- fit_adj_alt$paramdata
stopifnot(
  length(pd_original$optpars) == 19L,
  sum(pd_original$plabs[pd_original$optpars] %in% c("qbase", "qcov")) == 12L,
  isTRUE(fit_adj_alt$foundse)
)

Q_start <- qmatrix.msm(fit_adj_alt, covariates = 0, ci = "none")
Q_pos <- cbind(c(1, 1, 2, 2, 3), c(2, 4, 3, 4, 4))
q_names <- c("sexFemale", "age", "tx_era2012-2024", "post_cutBefore")

# Supply initial coefficients only for transitions to which the
# corresponding covariate applies, in the original transition order.
covinits_start <- setNames(lapply(q_names, function(nm) {
  B <- fit_adj_alt$Qmatrices[[nm]]
  stopifnot(is.matrix(B))
  if (nm == "post_cutBefore") as.numeric(B[1, 4]) else as.numeric(B[Q_pos])
}), q_names)

E_full <- ematrix.msm(
  fit_adj_alt,
  covariates = list(prior_pci = 0, pci_logtime = 0),
  ci = "none"
)

# The zero pattern is part of the msm model specification. Check that
# the original matrix has the five expected allowed misclassifications.
allowed <- E_full > 0
diag(allowed) <- FALSE
expected_allowed <- matrix(FALSE, 4, 4)
expected_allowed[cbind(c(1, 2, 2, 3, 3), c(2, 1, 3, 1, 2))] <- TRUE
stopifnot(all(allowed == expected_allowed))

E_restricted <- E_full
E_restricted[3, 1:2] <- 0
# Recompute the diagonal entries so each row sums to one.
diag(E_restricted) <- 0
diag(E_restricted) <- 1 - rowSums(E_restricted)
stopifnot(all(E_restricted >= 0), all(abs(rowSums(E_restricted) - 1) < 1e-10))
print(E_restricted)

b_pci <- as.numeric(fit_adj_alt$Ematrices$prior_pci[2, 1])
b_logtime <- as.numeric(fit_adj_alt$Ematrices$pci_logtime[2, 1])
stopifnot(all(is.finite(c(b_pci, b_logtime))))

# ---------------------------------------------------------------------
# 2. Fit restricted E with both PCI covariates (17 free parameters)
# ---------------------------------------------------------------------
# Permitted emission logits: e12, e21, e23 (in that order).
# Group 1: upward log-odds effects fixed at zero.
# Group 2: downward log-odds effect freely estimated.
# Note that fixing an upward LOG-ODDS effect to zero does not necessarily
# fix its probability, because the multinomial denominator can change.
# fixedpars indices are specific to this model's parameter ordering.

fit_restricted_time <- update(
  fit_adj_alt,
  qmatrix = Q_start,
  ematrix = E_restricted,
  covinits = covinits_start,
  misccovariates = ~ prior_pci + pci_logtime,
  miscconstraint = list(
    prior_pci = c(1, 2, 1),
    pci_logtime = c(1, 2, 1)
  ),
  misccovinits = list(
    prior_pci = c(0, b_pci, 0),
    pci_logtime = c(0, b_logtime, 0)
  ),
  fixedpars = c(16, 17),
  method = "BFGS",
  hessian = TRUE,
  control = list(trace = 1, REPORT = 1, maxit = 2000, reltol = 1e-12)
)

print(fit_restricted_time)

# ---------------------------------------------------------------------
# 3. Fit restricted E with a constant PCI effect (16 free parameters)
# ---------------------------------------------------------------------
# Retain the same starting Q and E and drop only pci_logtime.

fit_restricted_constant <- update(
  fit_restricted_time,
  misccovariates = ~ prior_pci,
  miscconstraint = list(prior_pci = c(1, 2, 1)),
  misccovinits = list(prior_pci = c(0, b_pci, 0)),
  fixedpars = 16,
  method = "BFGS",
  hessian = TRUE,
  control = list(trace = 1, REPORT = 1, maxit = 2000, reltol = 1e-12)
)

print(fit_restricted_constant)

# ---------------------------------------------------------------------
# 4. Verify the model specifications and observations
# ---------------------------------------------------------------------

check_restricted_fit <- function(f, time_effect) {
  pd <- f$paramdata
  covn <- if (time_effect) c("prior_pci", "pci_logtime") else "prior_pci"
  k <- length(covn)
  stopifnot(length(pd$optpars) == 15L + k)

  # Confirm actual fixed/free flags, not merely the number of parameters.
  h <- which(pd$plabs == "hcov")
  stopifnot(length(h) == 3L * k)
  fixed <- matrix(pd$constr[h] %in% pd$constr[pd$fixedpars],
                  nrow = 3L, byrow = TRUE)
  target <- matrix(rep(c(TRUE, FALSE, TRUE), each = k),
                   nrow = 3L, byrow = TRUE)
  stopifnot(all(fixed == target))

  for (nm in covn) {
    B <- f$Ematrices[[nm]]
    stopifnot(is.matrix(B), max(abs(c(B[1, 2], B[2, 3]))) < 1e-10)
  }
  covs <- if (time_effect) list(prior_pci = 1, pci_logtime = 1) else list(prior_pci = 1)
  E <- ematrix.msm(f, covariates = covs, ci = "none")
  stopifnot(all(E[3, 1:2] == 0), abs(E[3, 3] - 1) < 1e-10)
  print(E)

  # Dropping pci_logtime must not introduce additional observations.
  mf_new <- model.frame(f)
  for (v in c("(subject)", "(time)", "(state)", "(obstype)",
              "(obstrue)", "sex", "age", "tx_era", "post_cut", "prior_pci")) {
    if (v %in% names(mf_original)) {
      stopifnot(v %in% names(mf_new),
                isTRUE(all.equal(mf_original[[v]], mf_new[[v]], check.attributes = FALSE)))
    }
  }
  if (time_effect) {
    stopifnot(isTRUE(all.equal(mf_original$pci_logtime, mf_new$pci_logtime,
                               check.attributes = FALSE)))
  }
  invisible(TRUE)
}

check_restricted_fit(fit_restricted_time, TRUE)
check_restricted_fit(fit_restricted_constant, FALSE)

# ---------------------------------------------------------------------
# 5. Compare model fits and Hessians
# ---------------------------------------------------------------------

fits <- list(
  full_time = fit_adj_alt,
  restricted_time = fit_restricted_time,
  restricted_constant = fit_restricted_constant
)

hessian_eigenvalues <- function(f) {
  H <- f$paramdata$opt$hessian
  if (!is.matrix(H) || !all(is.finite(H))) return(NA_real_)
  eigen((H + t(H)) / 2, symmetric = TRUE, only.values = TRUE)$values
}

comparison <- bind_rows(lapply(names(fits), function(nm) {
  f <- fits[[nm]]
  ev <- hessian_eigenvalues(f)
  k <- length(f$paramdata$optpars)
  positive <- all(is.finite(ev)) && all(ev > 0)
  code <- f$paramdata$opt$convergence
  if (is.null(code)) code <- NA_integer_
  tibble(
    model = nm,
    n_parameters = k,
    minus2loglik = f$minus2loglik,
    AIC = f$minus2loglik + 2 * k,
    convergence = as.integer(code),
    foundse = isTRUE(f$foundse),
    min_eigenvalue = min(ev),
    second_min_eigenvalue = if (length(ev) > 1L) sort(ev)[2] else NA_real_,
    max_eigenvalue = max(ev),
    positive_definite = positive,
    condition_number = if (positive) max(ev) / min(ev) else NA_real_
  )
})) %>% mutate(delta_AIC = AIC - min(AIC)) %>% arrange(AIC)

print(comparison, width = Inf)

hessian_spectra <- lapply(fits, hessian_eigenvalues)
print(hessian_spectra)

# Nested likelihood ordering should hold if both optima are reached.
# A restricted model with a better likelihood indicates optimisation
# difficulties in at least one of the fits (apart from rounding error).
if (fit_restricted_time$minus2loglik < fit_adj_alt$minus2loglik - 1e-6 ||
    fit_restricted_constant$minus2loglik < fit_restricted_time$minus2loglik - 1e-6) {
  warning("Unexpected nested likelihood ordering: investigate alternative starting values.")
}

# ---------------------------------------------------------------------
# 6. Likelihood ratio test for removing pci_logtime
# ---------------------------------------------------------------------
# Conditional on the structural-zero specification, removing pci_logtime
# sets a regression coefficient to zero, not a boundary probability.
# The usual chi-square approximation requires adequate identification,
# convergence and regularity. A positive Hessian alone does not ensure this.
# Do NOT use an ordinary chi-square LRT for imposing e31=e32=0.

LR <- fit_restricted_constant$minus2loglik - fit_restricted_time$minus2loglik
lrt_df <- length(fit_restricted_time$paramdata$optpars) -
          length(fit_restricted_constant$paramdata$optpars)
stopifnot(lrt_df == 1L)

lrt_pci_logtime <- NULL
restricted_diag <- comparison %>% filter(model != "full_time")
if (LR >= -1e-6 && all(!is.na(restricted_diag$convergence) & restricted_diag$convergence == 0L) &&
    all(restricted_diag$positive_definite) && all(restricted_diag$foundse)) {
  lrt_pci_logtime <- tibble(LR = max(0, LR), df = lrt_df,
                           p_value = pchisq(max(0, LR), df = lrt_df, lower.tail = FALSE))
  print(lrt_pci_logtime)
} else {
  warning("LRT not reported: check convergence, Hessians and likelihood ordering.")
}

# ---------------------------------------------------------------------
# 7. Substantive parameter estimates
# ---------------------------------------------------------------------

# Baseline transition intensity matrices (all covariates zero).
Q_comparison <- lapply(fits, function(f) qmatrix.msm(f, covariates = 0, ci = "none"))
print(Q_comparison)

# Early mortality HR on latent state 1 -> death/re-HTx.
early_HR <- sapply(fits, function(f) exp(f$Qmatrices$post_cutBefore[1, 4]))
print(early_HR)

# Constant PCI model: baseline and post-PCI emission matrices.
E_no_pci <- ematrix.msm(fit_restricted_constant,
                         covariates = list(prior_pci = 0), ci = "none")
E_post_pci <- ematrix.msm(fit_restricted_constant,
                           covariates = list(prior_pci = 1), ci = "none")
print(round(100 * E_no_pci, 3))
print(round(100 * E_post_pci, 3))

print(fit_restricted_time)
print(fit_restricted_constant)

# Interpretation: compare loss of likelihood, AIC and Hessian curvature;
# check the impact on progression rates and early mortality HR.
# Refit the preferred specification from alternative starting values before
# finalising it. Structural zeros are a modelling assumption, not proof
# that downward misclassification from latent state 3 is impossible.
