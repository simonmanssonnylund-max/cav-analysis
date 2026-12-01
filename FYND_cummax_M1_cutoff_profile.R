# =====================================================================
# FYND / CAV: PROFILE A SINGLE CHANGE POINT IN q12 (M1)
# =====================================================================
# Run in a fresh R session after saving the input bundle on the server:
#
# private_dir <- file.path(path.expand("~"), "cav_private")
# dir.create(private_dir, recursive = TRUE, showWarnings = FALSE)
# saveRDS(list(
#   fit_cummax = fit_cummax,
#   msm_dat_cummax = msm_dat_cummax,
#   covariates = eval(fit_cummax$call$covariates),
#   constraint = eval(fit_cummax$call$constraint),
#   contrasts = getOption("contrasts"),
#   msm_version = as.character(packageVersion("msm"))
# ), file.path(private_dir, "FYND_M1_input.rds"))
#
# Input and outputs contain clinical data/estimates. Keep them outside
# the public Git repository. This script never modifies the original fit.
# =====================================================================

library(msm)
library(dplyr)
library(ggplot2)

# 1. Settings and saved model ------------------------------------------
private_dir <- file.path(path.expand("~"), "cav_private")
input <- readRDS(file.path(private_dir, "FYND_M1_input.rds"))
fit0 <- input$fit_cummax
options(contrasts = input$contrasts)
stopifnot(
  inherits(fit0, "msm"),
  as.character(packageVersion("msm")) == input$msm_version,
  input$msm_version == "1.8.2",
  !fit0$emodel$misc, is.null(fit0$pci),
  isTRUE(fit0$paramdata$opt$convergence == 0),
  isTRUE(fit0$foundse)
)

cutoffs <- seq(0.5, 5, by = 0.25)
min_each_side <- 10L   # heuristic; change only after inspecting screen
lik_tol <- 1e-5       # absolute tolerance on -2 log likelihood
# If desired, change min_each_side to 5 or 15 and rerun. Never interpret
# the maximised profile's ordinary chi-square p-value as confirmatory.

dat <- as.data.frame(input$msm_dat_cummax)
cov0 <- input$covariates
con0 <- input$constraint
required <- c("lopnr", "years", "statemax", "sex", "age", "tx_era", "post_cut")
stopifnot(all(required %in% names(dat)), !anyNA(dat[, required]),
          is.list(cov0), "1-2" %in% names(cov0),
          !"progress_late" %in% names(dat),
          all(dat$statemax %in% c(1:4, 99)))

# This script is specific to the current non-hidden model. Stop if its
# original specification changes in a way this script does not handle.
cl0 <- fit0$call
stopifnot(
  identical(eval(cl0$center), FALSE),
  identical(as.numeric(eval(cl0$deathexact)), 4),
  identical(as.numeric(eval(cl0$censor)), 99),
  identical(as.numeric(eval(cl0$censor.states)), as.numeric(1:3)),
  is.null(cl0$fixedpars), is.null(cl0$obstype),
  is.null(cl0$subject.weights), is.null(cl0$qconstraint)
)
cov_names <- unique(unlist(lapply(cov0, all.vars)))
stopifnot(setequal(cov_names, c("sex", "age", "tx_era", "post_cut")))
# Preserve the actual fitted row order and all existing covariate updates.
dat <- dat[order(dat$lopnr, dat$years, seq_len(nrow(dat))), , drop = FALSE]
rownames(dat) <- NULL
mf0 <- fit0$data$mf
same <- function(a, b) isTRUE(all.equal(a, b, check.attributes = FALSE))
stopifnot(
  nrow(dat) == nrow(mf0),
  same(as.character(dat$lopnr), as.character(mf0[["(subject)"]])),
  same(dat$years, mf0[["(time)"]]),
  same(dat$statemax, mf0[["(state)"]])
)
for (nm in cov_names) {
  stopifnot(same(as.character(dat[[nm]]), as.character(mf0[[nm]])))
}
histories <- split(dat, dat$lopnr, drop = TRUE)
stopifnot(all(vapply(histories, function(h) {
  h$years[1] == 0 && h$statemax[1] == 1 &&
    !is.unsorted(h$years) &&
    all(diff(h$statemax[h$statemax %in% 1:4]) >= 0) &&
    (!any(h$statemax == 4) || tail(h$statemax, 1) == 4)
}, logical(1))))

Qpos <- cbind(c(1,1,2,2,3), c(2,4,3,4,4))
Q0 <- qmatrix.msm(fit0, covariates = 0, ci = "none")
Q0 <- matrix(as.numeric(Q0), 4, 4)
allow <- matrix(FALSE, 4, 4)
allow[Qpos] <- TRUE
stopifnot(all(is.finite(Q0)), all(Q0[allow] > 0),
          all(Q0[!allow & row(Q0) != col(Q0)] == 0))
covlabs <- fit0$qcmodel$covlabels
stopifnot(length(covlabs) > 0L,
          all(covlabs %in% names(fit0$Qmatrices)))
# Starting values: coefficients at the M0 maximum, including actual
# fitted era constraints, rather than the older repository defaults.
ci0 <- setNames(lapply(covlabs, function(nm) {
  a <- as.numeric(fit0$Qmatrices[[nm]][Qpos])
  stopifnot(length(a) == 5L, all(is.finite(a)))
  # With transition-specific formulae, msm requires a SHORT vector
  # containing only the transitions on which this coefficient occurs.
  # post_cutBefore is present exclusively on 1->4 (second Qpos entry).
  if (nm == "post_cutBefore") a[2L] else a
}), covlabs)
stopifnot("post_cutBefore" %in% names(ci0),
          length(ci0[["post_cutBefore"]]) == 1L)
npar0 <- length(fit0$paramdata$optpars)
dev0 <- fit0$minus2loglik
stopifnot(is.finite(dev0))

# 2. Screening: one observed q12 progression interval per patient -------
# A first documented 2 OR 3 implies a 1->2 transition before that
# examination. A state-99 row gives no information about its timing
# within the living states; death alone is not proof of progression.
# This is a conservative screening count, not the fitted event count.
assess <- dat %>% filter(statemax %in% 1:3)
if ("artificial" %in% names(assess)) {
  stopifnot(!anyNA(assess$artificial[assess$years > 0]))
  assess <- assess %>% filter(years == 0 | !as.logical(artificial))
}
intervals_q12 <- assess %>%
  group_by(lopnr) %>%
  filter(any(statemax >= 2)) %>%
  summarise(
    R = min(years[statemax >= 2]),
    L = max(years[statemax == 1]),
    .groups = "drop"
  )
stopifnot(all(intervals_q12$L < intervals_q12$R))

screen <- bind_rows(lapply(cutoffs, function(tau) {
  # An interval (L,R] is wholly early if R <= tau and wholly late
  # if L >= tau (the exact boundary has probability zero).
  before <- intervals_q12$R <= tau
  after <- intervals_q12$L >= tau
  tibble(cutoff = tau,
         n_before = sum(before),
         n_straddling = sum(!before & !after),
         n_after = sum(after),
         n_total = nrow(intervals_q12))
})) %>% mutate(admissible = n_before >= min_each_side &
                            n_after >= min_each_side)
print(screen, n = Inf)
write.csv(screen, file.path(private_dir, "FYND_M1_cutoff_screen.csv"),
          row.names = FALSE)
candidate <- screen$cutoff[screen$admissible]
if (!length(candidate)) {
  stop("No admissible cutoffs. Inspect screen; a relaxed threshold is exploratory.")
}

# 3. Add deterministic cutoff rows, without changing old covariates ----
# At tau insert an unknown-living observation only if the patient is
# still under observation and there is no existing row at tau.
# Copy the preceding row's covariates, NOT the following row's and NOT
# an interpolated age. The original model uses left-endpoint covariates.
# Never add rows after last observed follow-up or after death/Re-HTx.
# This restriction to 1:3 is redundant given later survival/death and
# the absorbing death state. We numerically verify likelihood invariance.
augment <- function(tau) {
  out <- lapply(histories, function(h) {
    if (tau > min(h$years) && tau < max(h$years) &&
        !any(h$years == tau)) {
      j <- tail(which(h$years < tau), 1)
      new <- h[j, , drop = FALSE]
      stopifnot(new$statemax != 4)
      new$years <- tau
      new$statemax <- 99
      if ("state" %in% names(new)) new$state <- 99
      if ("artificial" %in% names(new)) new$artificial <- TRUE
      h <- bind_rows(h, new)
      h <- h[order(h$years, seq_len(nrow(h))), , drop = FALSE]
    }
    h$progress_late <- as.numeric(h$years >= tau)
    h
  })
  out <- bind_rows(out)
  out <- out[order(out$lopnr, out$years, seq_len(nrow(out))), , drop = FALSE]
  rownames(out) <- NULL
  out
}

cov1 <- cov0
cov1[["1-2"]] <- update(cov0[["1-2"]], ~ . + progress_late)
ci1 <- c(ci0, list(progress_late = 0))

# 4. Model fitting -----------------------------------------------------
fit_m1 <- function(d, fixed = FALSE, start = ci1, qstart = Q0) {
  msm(
    statemax ~ years, subject = lopnr, data = d,
    qmatrix = qstart, center = FALSE,
    deathexact = 4, censor = 99, censor.states = 1:3,
    covariates = cov1, constraint = con0, covinits = start,
    fixedpars = if (fixed) TRUE else NULL,
    hessian = !fixed, method = "BFGS",
    control = list(trace = 0, maxit = 2000, reltol = 1e-12),
    na.action = na.fail
  )
}

fits <- setNames(vector("list", length(candidate)), as.character(candidate))
rows <- vector("list", length(candidate))
for (i in seq_along(candidate)) {
  tau <- candidate[i]
  message(sprintf("M1 cutoff %.2f years (%d/%d)", tau, i, length(candidate)))
  d <- augment(tau)

  # Evaluate augmented M1 with ALL parameters fixed at M0 estimates,
  # including progress_late = 0. This verifies the nested likelihood
  # on each augmented dataset without optimising the null again.
  null_check <- fit_m1(d, fixed = TRUE)
  null_dev <- null_check$minus2loglik
  if (!is.finite(null_dev) || abs(null_dev - dev0) > lik_tol) {
    stop(sprintf("Null likelihood mismatch at %.2f: original %.9f, augmented %.9f",
                 tau, dev0, null_dev))
  }
  rm(null_check)

  warn <- character()
  f <- tryCatch(
    withCallingHandlers(fit_m1(d), warning = function(w) {
      warn <<- c(warn, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) e
  )
  if (inherits(f, "error")) {
    rows[[i]] <- tibble(cutoff = tau, minus2loglik = NA_real_,
                       convergence = NA_integer_, foundse = FALSE,
                       min_eigen = NA_real_, valid = FALSE,
                       HR = NA_real_, lower = NA_real_, upper = NA_real_,
                       LR = NA_real_, p_fixed = NA_real_,
                       AIC = NA_real_, delta_AIC = NA_real_,
                       null_difference = null_dev - dev0,
                       notes = conditionMessage(f))
    next
  }

  stopifnot(length(f$paramdata$optpars) == npar0 + 1L,
            nrow(f$data$mf) == nrow(d))
  beta <- f$Qmatrices[["progress_late"]]
  stopifnot(is.matrix(beta),
            all(abs(beta[Qpos][-1]) < 1e-10))
  gamma <- beta[1, 2]
  ev <- tryCatch(eigen(f$paramdata$opt$hessian, symmetric = TRUE,
                       only.values = TRUE)$values,
                 error = function(e) NA_real_)
  conv <- f$paramdata$opt$convergence
  valid <- isTRUE(conv == 0) && isTRUE(f$foundse) &&
    all(is.finite(ev)) && all(ev > 0) &&
    is.finite(f$minus2loglik) && is.finite(gamma) &&
    f$minus2loglik <= dev0 + lik_tol
  LR <- if (valid) max(0, dev0 - f$minus2loglik) else NA_real_

  # hazard.msm reports the per-transition HR and Wald limits; q12 is
  # the first allowed transition in the row-wise ordering.
  ci <- c(NA_real_, NA_real_)
  if (valid) {
    hm <- tryCatch(hazard.msm(f)[["progress_late"]],
                   error = function(e) NULL)
    if (!is.null(hm) && ncol(hm) >= 3L &&
        isTRUE(all.equal(as.numeric(hm[1, 1]), exp(gamma),
                         tolerance = 1e-7))) {
      ci <- as.numeric(hm[1, 2:3])
    }
  }

  rows[[i]] <- tibble(
    cutoff = tau, minus2loglik = f$minus2loglik,
    convergence = as.integer(conv), foundse = isTRUE(f$foundse),
    min_eigen = if (all(is.finite(ev))) min(ev) else NA_real_,
    valid = valid,
    HR = exp(gamma), lower = ci[1], upper = ci[2],
    LR = LR,
    # ONLY valid as a test for a prespecified single cutoff.
    p_fixed = pchisq(LR, df = 1, lower.tail = FALSE),
    AIC = f$minus2loglik + 2 * (npar0 + 1),
    delta_AIC = f$minus2loglik + 2 * (npar0 + 1) - (dev0 + 2*npar0),
    null_difference = null_dev - dev0,
    notes = paste(unique(warn), collapse = "; ")
  )
  fits[[i]] <- f
}

profile_m1 <- left_join(screen, bind_rows(rows), by = "cutoff")
print(profile_m1, n = Inf, width = Inf)
write.csv(profile_m1, file.path(private_dir, "FYND_M1_profile.csv"),
          row.names = FALSE)
# Save locally, including failed diagnostic fits, for later examination.
saveRDS(list(profile = profile_m1, fits = fits, screen = screen,
             M0_deviance = dev0, M0_npar = npar0),
        file.path(private_dir, "FYND_M1_profile_results.rds"))

ok <- profile_m1 %>% filter(!is.na(valid), valid)
if (!nrow(ok)) stop("No acceptable M1 fits; inspect profile and warnings.")
best_m1 <- ok %>% slice_min(minus2loglik, n = 1, with_ties = FALSE)
best_cutoff <- best_m1$cutoff
fit_m1_best <- fits[[as.character(best_cutoff)]]
print(best_m1, width = Inf)
if (any(is.na(profile_m1$valid[profile_m1$admissible]) |
        !profile_m1$valid[profile_m1$admissible])) {
  warning("Some admissible fits failed checks; the reported best is only best among valid fits.")
}
message("Exploratory best cutoff: ", best_cutoff, " years; max LR among valid fits: ",
        signif(best_m1$LR, 5))
message("The selected-cutoff p_fixed is NOT a valid global search-adjusted p-value.")

# 5. Profile plots -----------------------------------------------------
# Plot the likelihood gain versus M0, not just the location of the max.
# Failed/excluded candidates appear as gaps; no interpolation over them.
plot_dat <- profile_m1 %>%
  mutate(LR_plot = if_else(!is.na(valid) & valid, LR, NA_real_),
         HR_plot = if_else(!is.na(valid) & valid, HR, NA_real_),
         lo_plot = if_else(!is.na(valid) & valid, lower, NA_real_),
         hi_plot = if_else(!is.na(valid) & valid, upper, NA_real_))
theme_prof <- theme_minimal(base_family = "Aptos", base_size = 12) +
  theme(panel.grid.minor = element_blank())
p_m1_profile <- ggplot(plot_dat, aes(cutoff, LR_plot)) +
  geom_line(colour = "#651220", linewidth = 0.8) +
  geom_point(colour = "#651220", size = 2, na.rm = TRUE) +
  geom_hline(yintercept = 0, colour = "#BDBDBD") +
  labs(x = "Cutoff (years since HTx)", y = "Likelihood ratio statistic vs M0") +
  theme_prof
p_m1_hr <- ggplot(plot_dat, aes(cutoff, HR_plot)) +
  geom_hline(yintercept = 1, colour = "#BDBDBD", linetype = "dashed") +
  geom_line(colour = "#405C5B", linewidth = 0.8) +
  geom_errorbar(aes(ymin = lo_plot, ymax = hi_plot),
                width = 0.07, colour = "#405C5B", na.rm = TRUE) +
  geom_point(colour = "#405C5B", size = 2, na.rm = TRUE) +
  scale_y_log10() +
  labs(x = "Cutoff (years since HTx)",
       y = "q12 HR (later vs earlier)",
       subtitle = "Pointwise Wald intervals at fixed cutoffs") +
  theme_prof
print(p_m1_profile)
print(p_m1_hr)
ggsave(file.path(private_dir, "FYND_M1_likelihood_profile.png"),
       p_m1_profile, width = 7, height = 4.5, dpi = 400, bg = "white")
ggsave(file.path(private_dir, "FYND_M1_period_HR.png"),
       p_m1_hr, width = 7, height = 4.5, dpi = 400, bg = "white")

# For a formal test after searching, repeat this complete prespecified
# selection procedure under M0 in a parametric bootstrap. No bootstrap
# is performed here. The selected model/HR/CI are exploratory.
