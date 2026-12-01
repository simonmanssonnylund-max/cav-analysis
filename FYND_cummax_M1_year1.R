# =====================================================================
# FYND / CAV: selected M1, year-1 effect on q12 + prevalence diagnostics
# =====================================================================
# Standalone continuation of M0 and the exploratory cutoff profile.
# Before running, save FYND_M0_results.rds from the ORIGINAL M0 session:
# private_dir <- file.path(path.expand("~"), "cav_private")
# dir.create(private_dir, recursive = TRUE, showWarnings = FALSE)
# saveRDS(list(fit_cummax = fit_cummax,
#   msm_dat_cummax = msm_dat_cummax, cens_time = cens_time,
#   prev_cummax = prev_cummax, times = times,
#   covariates = eval(fit_cummax$call$covariates),
#   constraint = eval(fit_cummax$call$constraint),
#   contrasts = getOption("contrasts"),
#   msm_version = as.character(packageVersion("msm"))),
#   file.path(private_dir, "FYND_M0_results.rds"))
#
# Run in a fresh session. Original M0 objects and files are unchanged.
# All clinical inputs, fits, results and figures stay outside Git.
# =====================================================================

library(msm)
library(dplyr)
library(ggplot2)

# 1. Settings and saved model ------------------------------------------
private_dir <- file.path(path.expand("~"), "cav_private")
input <- readRDS(file.path(private_dir, "FYND_M0_results.rds"))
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

progress_cutoff <- 1
lik_tol <- 1e-5
stopifnot(
  all(c("cens_time", "prev_cummax", "times") %in% names(input)),
  length(input$times) == nrow(input$prev_cummax$Observed),
  progress_cutoff %in% input$times
)
if (!identical(attr(input$prev_cummax, "observed_method"), "LOCF")) {
  warning("Saved M0 prevalence is not explicitly marked LOCF. Exact observed-count equality will be checked against M1 before plotting.")
}
prev_m0 <- input$prev_cummax
times_m0 <- input$times
cens_time <- input$cens_time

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
fit_m1_at_cutoff <- function(d, fixed = FALSE, start = ci1, qstart = Q0) {
  msm(
    statemax ~ years, subject = lopnr, data = d,
    qmatrix = qstart, center = FALSE,
    deathexact = 4, censor = 99, censor.states = 1:3,
    covariates = cov1, constraint = con0, covinits = start,
    fixedpars = if (fixed) TRUE else NULL,
    hessian = !fixed, method = "BFGS",
    control = list(trace = if (fixed) 0 else 1, REPORT = 1, maxit = 2000, reltol = 1e-12),
    na.action = na.fail
  )
}


# 5. Fit the selected M1; do not repeat the cutoff search -------------
msm_dat_m1 <- augment(progress_cutoff)
message("Additional state-99 rows inserted: ", nrow(msm_dat_m1) - nrow(dat))
null_check <- fit_m1_at_cutoff(msm_dat_m1, fixed = TRUE)
stopifnot(is.finite(null_check$minus2loglik))
if (abs(null_check$minus2loglik - dev0) > lik_tol) {
  stop(sprintf("Null likelihood mismatch: original %.9f, augmented %.9f",
               dev0, null_check$minus2loglik))
}
rm(null_check)
message("Fitting M1 at year 1...")
fit_m1 <- fit_m1_at_cutoff(msm_dat_m1)

pd_m1 <- fit_m1$paramdata
stopifnot(length(pd_m1$optpars) == npar0 + 1L,
          nrow(fit_m1$data$mf) == nrow(msm_dat_m1))
beta <- fit_m1$Qmatrices[["progress_late"]]
stopifnot(is.matrix(beta),
          all(abs(beta[Qpos][-1]) < 1e-10))
ev <- eigen(pd_m1$opt$hessian, symmetric = TRUE, only.values = TRUE)$values
stopifnot(isTRUE(pd_m1$opt$convergence == 0),
          isTRUE(fit_m1$foundse), all(is.finite(ev)), all(ev > 0),
          is.finite(fit_m1$minus2loglik),
          fit_m1$minus2loglik <= dev0 + lik_tol)
LR <- max(0, dev0 - fit_m1$minus2loglik)
m1_comparison <- data.frame(
  model = c("M0", "M1 (year 1)"),
  n_parameters = c(npar0, length(pd_m1$optpars)),
  minus2loglik = c(dev0, fit_m1$minus2loglik),
  AIC = c(AIC(fit0), AIC(fit_m1))
)
print(m1_comparison, row.names = FALSE)
m1_LRT <- data.frame(LR = LR, df = 1,
                     p_fixed_cutoff = pchisq(LR, 1, lower.tail = FALSE))
print(m1_LRT)
message("Exploratory fixed-cutoff comparison only; cutoff chosen after inspection/profile.")
m1_period_HR <- hazard.msm(fit_m1)[["progress_late"]]
print(m1_period_HR)
print(hazard.msm(fit_m1))
saveRDS(list(fit_m1 = fit_m1, msm_dat_m1 = msm_dat_m1,
             comparison = m1_comparison, LRT = m1_LRT,
             period_HR = m1_period_HR, cutoff = progress_cutoff,
             covariates = cov1, constraint = con0,
             contrasts = input$contrasts, msm_version = input$msm_version),
        file.path(private_dir, "FYND_M1_year1_fit.rds"))


# ---- M1 prevalence analysis (adapted from original GoF) --------------
library(msm)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

stopifnot(packageVersion("msm") == "1.8.2")
stopifnot(inherits(fit_m1, "msm"))

# 1. Settings ----------------------------------------------------------
max_years <- 7
q_names <- c("sex", "age", "tx_era", "post_cut", "progress_late")
col_obs <- "#9EB8B7"
col_pred <- "#651220"
col_rec <- "#405C5B"
state_labels <- c("FYND = 1", "FYND = 2", "FYND >= 3", "Death/Re-HTx")

# 2. Identify Sahlgrenska subjects in the fitted model's order -----------
mf <- fit_m1$data$mf
stopifnot(all(q_names %in% attr(mf, "covnames")),
          all(q_names %in% names(mf)),
          fit_m1$qmodel$nstates == 4,
          !fit_m1$emodel$misc,
          is.null(fit_m1$pci),
          setequal(unique(as.character(mf$post_cut)), c("Before", "After")))

# Infer the cutoff from the first recorded After row, rather than silently
# reuse the earlier HMM's 45-day cutoff. This assumes a row was inserted
# exactly at the cutoff for patients followed across it.
# Override cut_time below if the original cutoff differs.
cut_time <- min(mf[["(time)"]][as.character(mf$post_cut) == "After"])
stopifnot(is.finite(cut_time), cut_time > 0, cut_time < max_years)
message("Inferred early mortality cutoff (days): ", cut_time * 365.25)
# Use exactly the saved M0 evaluation grid; it includes year 1.
times <- times_m0
stopifnot(is.numeric(times), !is.unsorted(times), !anyDuplicated(times),
          all(0:max_years %in% times), cut_time %in% times,
          min(times) == 0, max(times) == max_years,
          all(mf$progress_late == as.numeric(mf[["(time)"]] >= progress_cutoff)))

mf_dat <- data.frame(lopnr = mf[["(subject)"]],
                     years = mf[["(time)"]], state = mf[["(state)"]])
ids_all <- unique(mf_dat$lopnr)

centres <- msm_dat_m1 %>%
  filter(lopnr %in% ids_all) %>%
  distinct(lopnr, unit)
stopifnot(!anyDuplicated(centres$lopnr), !anyNA(centres$unit),
          all(ids_all %in% centres$lopnr))
ids_sahl <- ids_all[centres$unit[match(ids_all, centres$lopnr)] == "Sahlgrenska"]
stopifnot(length(ids_sahl) > 0L)

stopifnot(all(c("lopnr", "obs_yrs") %in% names(cens_time)),
          !anyDuplicated(cens_time$lopnr))
censtime_vec <- cens_time$obs_yrs[match(ids_sahl, cens_time$lopnr)]
stopifnot(is.numeric(censtime_vec), !anyNA(censtime_vec), all(censtime_vec >= 0))

patient_dat <- mf_dat %>%
  filter(lopnr %in% ids_sahl) %>%
  group_by(lopnr) %>%
  summarise(first_time = min(years), last_time = max(years),
            death_time = if (any(state == 4)) min(years[state == 4]) else Inf,
            .groups = "drop") %>%
  slice(match(ids_sahl, lopnr)) %>%
  mutate(obs_yrs = censtime_vec)
stopifnot(identical(as.character(patient_dat$lopnr), as.character(ids_sahl)),
          all(abs(patient_dat$first_time) < 1e-10))
if (any(patient_dat$obs_yrs + 1e-8 < patient_dat$last_time)) {
  stop("Some obs_yrs values precede actual fitted observations. Check cens_time.")
}
message("Sahlgrenska patients in diagnostic: ", length(ids_sahl),
        " (of ", length(ids_all), " in fitted model)")

# Check that the selected cutoff agrees with actual recorded coding.
# At exactly the cutoff allow either coding (floating-point/calendar ties).
away_from_cut <- abs(mf[["(time)"]] - cut_time) > 1e-8
expected_cut <- ifelse(mf[["(time)"]] < cut_time, "Before", "After")
if (any(as.character(mf$post_cut)[away_from_cut] != expected_cut[away_from_cut])) {
  stop("Recorded post_cut does not agree with cut_time. Check the original coding before running.")
}

# 3. Local copies of original prevalence functions ----------------------
ns <- asNamespace("msm")
patch_env <- new.env(parent = ns)
expected_fixed <- get("expected.msm", envir = ns)
observed_fixed <- get("observed.msm", envir = ns)
covhist_fixed <- get("get.covhist", envir = ns)
prevalence_fixed <- msm::prevalence.msm

# Patch complete R statements, not individual deparsed lines.
# Only traverse statement positions, not arbitrary function arguments.
# Every change must match exactly once; otherwise stop with an error.
patch_statement <- function(fun, old, new) {
  n <- 0L
  walk <- function(node) {
    if (identical(node, old, ignore.srcref = TRUE)) {
      n <<- n + 1L
      return(new)
    }
    if (!is.call(node)) return(node)
    h <- node[[1L]]
    inds <- if (identical(h, quote(`{`))) {
      seq_along(node)[-1L]
    } else if (identical(h, quote(`if`))) {
      seq.int(3L, length(node))
    } else if (identical(h, quote(`for`))) {
      4L
    } else if (identical(h, quote(`while`))) {
      3L
    } else integer(0)
    for (k in inds) node[[k]] <- walk(node[[k]])
    node
  }
  body(fun) <- walk(body(fun))
  if (n != 1L) stop("Patch matched ", n, " statements: ",
                    paste(deparse(old), collapse = " "))
  fun
}

# 4. Correct grouping of distinct covariate histories -------------------
# Keep a list entry per subject, including subjects with no changes.
# Include the final observation time in the key: otherwise subjects with
# different terminal times may be grouped although their future age updates
# would differ. The original grouping/representative-row logic is retained.
covhist_fixed <- patch_statement(
  covhist_fixed,
  old = quote(change.times <- split(change.times[keep & (!(first | last))],
                                    subj[keep & (!(first | last))])),
  new = quote(change.times <- split(mf[["(time)"]][keep & !first],
                                    factor(subj[keep & !first], levels = unique(subj)),
                                    drop = FALSE))
)

# 5. Complete deterministic covariate histories -------------------------
# Preserve actual covariate updates; add the fitted mortality-period switch
# and annual age updates beyond final observation, even after early deaths.
complete_covhist <- function(dat, horizon, cutoff) {
  dat <- dat[order(dat$time), , drop = FALSE]
  # At duplicate times use the last recorded covariate profile.
  dat <- dat[!duplicated(dat$time, fromLast = TRUE), , drop = FALSE]
  original_times <- dat$time
  stopifnot(length(original_times) >= 1L, abs(original_times[1]) < 1e-10,
            !anyNA(dat[, q_names, drop = FALSE]))
  last_time <- max(original_times)
  age_at_tx <- dat$age[1] - original_times[1]
  annual <- seq(0, ceiling(horizon), by = 1)
  future_age <- annual[annual > last_time & annual <= horizon]
  new_times <- sort(unique(c(original_times, future_age,
                             if (cutoff <= horizon) cutoff,
                             if (progress_cutoff <= horizon) progress_cutoff)))
  ind <- findInterval(new_times, original_times)
  out <- dat[ind, , drop = FALSE]
  out$time <- new_times
  inserted <- !new_times %in% original_times
  out$age[inserted] <- age_at_tx + new_times[inserted]
  early_late <- ifelse(new_times < cutoff, "Before", "After")
  out$post_cut <- if (is.factor(dat$post_cut)) {
    factor(early_late, levels = levels(dat$post_cut))
  } else early_late
  out$progress_late <- as.numeric(out$time >= progress_cutoff)
  stopifnot(!anyNA(out$post_cut), !anyDuplicated(out$time))
  out
}

# 6. Correct expected.msm() --------------------------------------------
# Retain the package's population weighting and piecewise transition
# probability computation. Replace only covariate-history preparation.
# No emission profile or misclassification-covariate patch is needed.
expected_fixed <- patch_statement(
  expected_fixed,
  old = quote(ctimes <- covmat$time[covmat$subject == subji][-c(1, ni)]),
  new = quote({
    hist_i <- complete_covhist(covmat[covmat$subject == subji, , drop = FALSE],
                               horizon = max(times), cutoff = cut_time)
    ctimes <- hist_i$time[-1L]
  })
)
expected_fixed <- patch_statement(
  expected_fixed,
  old = quote(covs <- covmat[covmat$subject == subji,
                            attr(x$data$mf, "covnames"), drop = FALSE][-ni, , drop = FALSE]),
  new = quote(covs <- hist_i[, attr(x$data$mf, "covnames"), drop = FALSE])
)

# 7. Administrative censoring and LOCF in observed.msm() ----------------
# Prevent death/re-HTx from being carried beyond potential observation time.
# The original function otherwise retains the absorbing state at every
# subsequent grid point after checking censtime at only the first one.
observed_fixed <- patch_statement(
  observed_fixed,
  old = quote(states.expand[i, j:(length(times))] <- state.i[length(time.i)]),
  new = quote(states.expand[i, j:(length(times))] <-
                ifelse(times[j:length(times)] <= censtime[i],
                       state.i[length(time.i)], NA))
)

# Replace the Viterbi branch for this non-hidden, monotone model only.
# Keep every fitted observation time (including artificial age/cutoff
# updates and the final follow-up row). Only state 99 is filled using
# the most recent known cumulative maximum, starting at FYND = 1.
# Death/Re-HTx and all conclusive states remain unchanged.
# This is a descriptive documented-history curve, not an unbiased
# estimate of unobserved progression between examinations.
# msm's expected prevalences use the same initial state distribution
# and time-specific risk counts, which are unaffected by this change.
observed_fixed <- patch_statement(
  observed_fixed,
  old = quote(state <- viterbi.msm(x)$fitted),
  new = quote({
    state_raw <- x$data$mf[["(state)"]]
    subject_id <- x$data$mf[["(subject)"]]
    observation_time <- x$data$mf[["(time)"]]
    if (is.factor(state_raw)) state_raw <- as.character(state_raw)
    state_raw <- as.numeric(state_raw)

    stopifnot(
      !x$emodel$misc, is.null(x$pci),
      !anyNA(subject_id), !anyNA(observation_time),
      all(state_raw %in% c(1:4, 99)),
      all(state_raw[!duplicated(subject_id)] == 1),
      all(observation_time[!duplicated(subject_id)] == 0),
      all(vapply(split(observation_time, subject_id),
                 function(t) !is.unsorted(t), logical(1)))
    )

    state <- stats::ave(
      state_raw, subject_id,
      FUN = function(s) cummax(ifelse(s == 99, 0, s))
    )
    stopifnot(
      all(state %in% 1:4),
      all(state[state_raw != 99] == state_raw[state_raw != 99]),
      all(state[state_raw == 99] %in% 1:3)
    )
  })
)

# 8. Link local functions and check patched history construction --------
patch_env$complete_covhist <- complete_covhist
patch_env$cut_time <- cut_time
patch_env$q_names <- q_names
patch_env$progress_cutoff <- progress_cutoff

environment(covhist_fixed) <- patch_env
environment(observed_fixed) <- patch_env
environment(expected_fixed) <- patch_env
environment(prevalence_fixed) <- patch_env
patch_env$get.covhist <- covhist_fixed
patch_env$observed.msm <- observed_fixed
patch_env$expected.msm <- expected_fixed

ch <- covhist_fixed(fit_m1, subset = ids_sahl)
stopifnot(length(ch$hist) == length(ids_sahl),
          length(unique(ch$example$subject)) == length(unique(ch$hist)))
# Verify the extrapolation on a truncated history (baseline only).
h0 <- ch$example[ch$example$subject == ch$example$subject[1], , drop = FALSE]
h0 <- h0[h0$time == 0, , drop = FALSE]
h0 <- h0[1, , drop = FALSE]
h_check <- complete_covhist(h0, horizon = max_years, cutoff = cut_time)
stopifnot(all(as.character(h_check$post_cut[h_check$time >= cut_time]) == "After"),
          all(as.character(h_check$post_cut[h_check$time < cut_time]) == "Before"),
          all(1:max_years %in% h_check$time),
          all(h_check$progress_late == as.numeric(h_check$time >= progress_cutoff)))

# 9. prevalence.msm() with LOCF and local corrections --------------------
message("Calculating LOCF observed and modelled cumulative maximum prevalences...")
# Observed: last known cumulative maximum carried forward at state 99
# and between observations (interp = "start"), with exact death/Re-HTx.
# Expected: unchanged msm population-weighted predictions using the
# fitted transition intensities and completed covariate histories.
prev_m1 <- prevalence_fixed(fit_m1,
                                  times = times, timezero = 0,
                                  covariates = "population", interp = "start",
                                  subset = ids_sahl, censtime = censtime_vec,
                                  ci = "none", plot = FALSE)

attr(prev_m1, "observed_method") <- "LOCF"

# LOCF counts MUST remain exactly identical, including all denominators.
if (!isTRUE(all.equal(unname(as.matrix(prev_m1$Observed)),
                      unname(as.matrix(prev_m0$Observed)),
                      tolerance = 0, check.attributes = FALSE))) {
  stop("M0 and M1 observed counts differ. Check the saved M0 used LOCF and identical data/grid/subset.")
}
stopifnot(isTRUE(all.equal(unname(as.matrix(prev_m1[["Observed percentages"]])),
                           unname(as.matrix(prev_m0[["Observed percentages"]])),
                           tolerance = 1e-8, check.attributes = FALSE)))

obs_n <- prev_m1$Observed[, "Total"]
exp_n <- prev_m1$Expected[, "Total"]
stopifnot(isTRUE(all.equal(as.numeric(obs_n), as.numeric(exp_n), tolerance = 1e-8)))
nonempty <- obs_n > 0
stopifnot(all(abs(rowSums(prev_m1$`Expected percentages`)[nonempty] - 100) < 1e-6),
          all(abs(rowSums(prev_m1$`Observed percentages`)[nonempty] - 100) < 1e-6))
# Independent check of denominators against fitted observation times and
# potential administrative follow-up (including patients who died).
expected_n <- vapply(times, function(t) {
  sum(t <= patient_dat$last_time |
        (is.finite(patient_dat$death_time) & t <= patient_dat$obs_yrs))
}, integer(1))
stopifnot(all(as.numeric(obs_n) == expected_n))
print(head(prev_m1$`Observed percentages`))
print(head(prev_m1$`Expected percentages`))

# 10. Identify genuine conclusive angiographies -------------------------
# Use only retained model observations; look up the artificial flag in
# the original data when available. Baseline and state 99 never count.
rec_source <- msm_dat_m1 %>% filter(lopnr %in% ids_sahl)
stopifnot(all(c("state", "statemax") %in% names(rec_source)))
if ("artificial" %in% names(rec_source)) {
  assessment_dat <- rec_source %>%
    filter(years > 0, state %in% 1:3)
  stopifnot(!anyNA(assessment_dat$artificial))
  assessment_dat <- assessment_dat %>% filter(!as.logical(artificial))
} else {
  warning("No artificial flag in msm_dat_m1: assuming post-baseline states 1-3 are genuine assessments.")
  assessment_dat <- rec_source %>% filter(years > 0, state %in% 1:3)
}
assessment_dat <- assessment_dat %>%
  transmute(lopnr, years, state = statemax) %>%
  distinct(lopnr, years, state) %>%
  semi_join(mf_dat, by = c("lopnr", "years", "state")) %>%
  distinct(lopnr, years)
assessment_list <- split(assessment_dat$years, as.character(assessment_dat$lopnr))

# 11. Descriptive recency and absence ----------------------------------
# At each t: alive, re-HTx-free, and under observation.
# Recency percentiles: only those with at least one prior assessment.
# Absence percentage: denominator includes everyone eligible/alive.
recency_patient_times <- bind_rows(lapply(seq_len(nrow(patient_dat)), function(i) {
  pat <- patient_dat[i, ]
  eval_times <- times[times <= min(pat$obs_yrs, pat$last_time) & times < pat$death_time]
  if (!length(eval_times)) return(NULL)
  a_times <- sort(unique(as.numeric(assessment_list[[as.character(pat$lopnr)]])))
  idx <- findInterval(eval_times, a_times)
  assessed <- idx > 0L
  recency <- rep(NA_real_, length(eval_times))
  recency[assessed] <- eval_times[assessed] - a_times[idx[assessed]]
  data.frame(lopnr = pat$lopnr, years = eval_times, assessed = assessed, recency = recency)
}))

safe_quantile <- function(z, p) {
  if (all(is.na(z))) return(NA_real_)
  as.numeric(quantile(z, probs = p, na.rm = TRUE))
}
recency_summary <- recency_patient_times %>%
  group_by(years) %>%
  summarise(n_alive = n(), n_assessed = sum(assessed), n_unassessed = sum(!assessed),
            pct_unassessed = 100 * n_unassessed / n_alive,
            median = safe_quantile(recency, 0.50),
            q10 = safe_quantile(recency, 0.10), q25 = safe_quantile(recency, 0.25),
            q75 = safe_quantile(recency, 0.75), q90 = safe_quantile(recency, 0.90),
            .groups = "drop")
# Validate the descriptive denominator against observed nonabsorbing states.
rec_check <- match(recency_summary$years, times)
stopifnot(all(recency_summary$n_alive == rowSums(prev_m1$Observed[, 1:3, drop = FALSE])[rec_check]))

# 12. Prepare four-panel prevalence data -------------------------------
obs <- as.data.frame(prev_m1$`Observed percentages`)
pred <- as.data.frame(prev_m1$`Expected percentages`)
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
  nrow(prev_m1$Observed) == length(times),
  "Total" %in% colnames(prev_m1$Observed),
  ncol(prev_m1$Observed) >= 5L
)

n_contributing <- as.numeric(prev_m1$Observed[table_idx, "Total"])
n_alive <- as.numeric(rowSums(
  prev_m1$Observed[table_idx, 1:3, drop = FALSE]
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
p_gof_m1 <- patchwork::wrap_plots(
  p_prev_shared,
  p_recency_grey,
  p_unassessed_grey,
  p_denominators,
  ncol = 1,
  heights = c(3.2, 1.3, 1, 0.75)
) & grey_strips

print(p_gof_m1)


# Export separate M1 and comparative figures; never overwrite M0 -------
save_gof <- function(plot, filename) {
  args <- list(filename = file.path(private_dir, filename), plot = plot,
               width = 10, height = 11.4, units = "in", dpi = 400, bg = "white")
  if (requireNamespace("ragg", quietly = TRUE)) args$device <- ragg::agg_png
  do.call(ggsave, args)
}
save_gof(p_gof_m1, "FYND_prevalence_GoF_M1_year1_Sahlgrenska.png")

# M0 and M1 share exactly the same observed LOCF curve. M0 modelled
# percentages are taken from the saved analysis; no M0 recalculation.
m0_pred <- as.data.frame(prev_m0[["Expected percentages"]])
stopifnot(nrow(m0_pred) == length(times), ncol(m0_pred) == 4)
names(m0_pred) <- paste("State", 1:4)
m0_long <- mutate(m0_pred, years = times, type = "Modelled (M0)") %>%
  pivot_longer(cols = starts_with("State"), names_to = "state",
               values_to = "prevalence") %>%
  mutate(state = factor(state, levels = paste("State", 1:4),
                        labels = state_labels))
comparison_levels <- c("Observed", "Modelled (M0)", "Modelled (M1)")
prev_comparison <- bind_rows(
  prev_df %>% mutate(type = if_else(as.character(type) == "Modelled",
                                    "Modelled (M1)", "Observed")),
  m0_long
) %>% mutate(type = factor(type, levels = comparison_levels))

make_comparison_panel <- function(label, upper) {
  d <- prev_comparison %>% filter(state == label)
  if (any(d$prevalence > upper + 1e-8, na.rm = TRUE)) {
    warning(label, ": prevalence exceeds displayed upper limit ", upper,
            "%; increase limit to inspect the whole curve.")
  }
  ggplot(d, aes(years, prevalence, colour = type, linetype = type)) +
    geom_line(linewidth = 1, na.rm = TRUE) +
    facet_wrap(~ state) +
    scale_colour_manual(values = c("Observed" = col_obs,
                                   "Modelled (M0)" = "#777777",
                                   "Modelled (M1)" = col_pred),
                        limits = comparison_levels) +
    scale_linetype_manual(values = c("Observed" = "solid",
                                     "Modelled (M0)" = "dotted",
                                     "Modelled (M1)" = "dashed"),
                          limits = comparison_levels) +
    common_x +
    scale_y_continuous(breaks = seq(0, upper, length.out = 5),
                       expand = expansion(mult = c(0, 0))) +
    coord_cartesian(ylim = c(0, upper), expand = FALSE) +
    labs(x = NULL, y = "Prevalence (%)") + theme_common
}
p_prev_comparison <- patchwork::wrap_plots(
  make_comparison_panel(state_labels[1], 100),
  make_comparison_panel(state_labels[2], 10),
  make_comparison_panel(state_labels[3], 10),
  make_comparison_panel(state_labels[4], 100),
  ncol = 2, guides = "collect"
) & theme(legend.position = "bottom")
if ("axis_titles" %in% names(formals(patchwork::plot_layout))) {
  p_prev_comparison <- p_prev_comparison +
    patchwork::plot_layout(axis_titles = "collect_y")
}
p_gof_comparison <- patchwork::wrap_plots(
  p_prev_comparison, p_recency_grey, p_unassessed_grey, p_denominators,
  ncol = 1, heights = c(3.2, 1.3, 1, 0.75)
) & grey_strips
print(p_gof_comparison)
save_gof(p_gof_comparison, "FYND_prevalence_GoF_M0_vs_M1_Sahlgrenska.png")

saveRDS(list(prev_m1 = prev_m1, prev_m0 = prev_m0, times = times,
             recency_summary = recency_summary,
             denominators = gof_denominators, comparison = prev_comparison),
        file.path(private_dir, "FYND_M1_year1_prevalence.rds"))
message("M1 fit and both GoF figures saved under ", private_dir)
