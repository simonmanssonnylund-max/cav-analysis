# ======================================================================
# CAV: ONE OMNIBUS PEARSON-TYPE CALIBRATION TEST
# ======================================================================
# Source after fitting fit_cummax_pci_tvti_monthly, with
# msm_dat_final3_monthly and projroot in the current R session.
# Does NOT require sourcing the reporting script first.
# No change to the original fit. Outputs: projroot/Output.
#
# Inspired by pearson.msm, NOT the identical Titman-Sharples procedure.
# Living-state marks at actual conclusive examinations are compared
# with filtered probabilities conditional on survival. Exact death
# counts are compared with their integrated filtered death hazard
# (compensator). Intermediate 99 rows update the covariate history and
# ascertain survival without supplying a disease grade.
#
# One global statistic, pooled by last documented FYND category and
# destination. The diagonal Pearson weights are fixed at observed E.
# Calibrate with a centred, centre-stratified patient pairs bootstrap,
# refitting in each replicate. Not a parametric bootstrap: no invented
# PCI or post-death angiography schedule.
#
# Null requires correct conditional calibration given observed histories,
# predictable covariate updates, and ignorable examination / censoring
# mechanisms conditional on available history. Internal PCI depending on
# unobserved disease may violate this. This test is exploratory with
# sparse cells; it is not a universal validation of the joint process.
#
# Optional settings BEFORE sourcing:
# options(cav.gof.B = 499L, cav.gof.cores = 4L, cav.gof.seed = 271828L)
# Default: 199 replicates, up to 4 PSOCK workers; use 999 for final work.
# Progress: first completion, then every 10 completions, and the final one.
# Set options(cav.gof.progress_every = 1L) for every replicate.
# All data / outputs remain on clinical server.
# ======================================================================

library(msm)
library(dplyr)

gof_result <- local({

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
          TRUE)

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


# 3. Set up exactly the fitted model for bootstrap refitting ------------
B <- as.integer(getOption("cav.gof.B", 199L))
detected <- parallel::detectCores(logical = FALSE)
if (is.na(detected)) detected <- 1L
workers <- as.integer(getOption("cav.gof.cores", min(4L, max(1L, detected - 1L))))
seed <- as.integer(getOption("cav.gof.seed", 271828L))
stopifnot(length(B) == 1L, !is.na(B), B >= 1L,
          length(workers) == 1L, !is.na(workers), workers >= 1L,
          length(seed) == 1L, !is.na(seed))
workers <- min(workers, B)

cl0 <- fit_final$call
call_value <- function(nm, default = NULL) {
  if (is.null(cl0[[nm]])) default else eval(cl0[[nm]], envir = .GlobalEnv)
}
stopifnot(identical(call_value("center", TRUE), FALSE),
          identical(as.numeric(call_value("deathexact")), 4),
          identical(as.numeric(call_value("censor")), 99),
          identical(as.numeric(unlist(call_value("censor.states"))), as.numeric(1:3)),
          !isTRUE(call_value("exacttimes", FALSE)),
          is.null(cl0$obstype), is.null(cl0$fixedpars),
          is.null(cl0$qconstraint), is.null(cl0$subject.weights),
          is.null(cl0$hmodel), is.null(cl0$ematrix))
cov_spec <- call_value("covariates")
con_spec <- call_value("constraint")
stopifnot(is.list(cov_spec),
          setequal(names(cov_spec), c("1-2","1-4","2-3","2-4","3-4")))
# These are the active transition masks for the current model.
# msm covinits must be SHORT vectors for transition-specific formulas.
rate_names <- paste(Qpos[,1], Qpos[,2], sep = "-")
active <- vapply(covlabs, function(nm) {
  v <- q_names[startsWith(nm, q_names)]
  stopifnot(length(v) == 1L)
  vapply(rate_names, function(rs) v %in% all.vars(cov_spec[[rs]]), logical(1))
}, logical(5))
stopifnot(all(abs(beta[!active]) < 1e-8))
cov_start <- setNames(lapply(seq_along(covlabs), function(j) {
  as.numeric(beta[active[,j], j])
}), covlabs)
npar <- length(fit_final$paramdata$optpars)
subject_data <- lapply(histories, function(h) {
  # Only columns needed by the likelihood; no IDs in output files.
  d <- h[, c("state", "years", q_names), drop = FALSE]
  list(data = d, mm = encode_covariates(d), unit = h$unit[1])
})
Nsub <- length(subject_data)
centre_indices <- split(seq_len(Nsub),
                        vapply(subject_data, function(x) x$unit, character(1)))
stopifnot(Nsub > 1L, sum(lengths(centre_indices)) == Nsub)

# Keep these functions self-contained for serialization to PSOCK workers.
# The same engine is used for original and bootstrap data.
# Each individual contributes a vector of counts and expectations.
gof_engine <- function(sub, rate_mat, Qpos) {
  # Cells: conditional marks at living examinations, plus death
  # counting-process increments, stratified by last observed grade.
  cells <- c("1->1","1->2","1->3","2->2","2->3","3->3",
             "1->Death","2->Death","3->Death")
  O <- E <- stats::setNames(numeric(length(cells)), cells)
  d <- sub$data
  p <- c(1,0,0)
  r <- 1L
  ll <- 0
  if (nrow(d) < 2L) return(list(O = O, E = E, ll = ll))
  for (j in seq_len(nrow(d) - 1L)) {
    dt <- d$years[j+1L] - d$years[j]
    stopifnot(is.finite(dt), dt >= 0)
    q <- matrix(0, 4, 4)
    q[Qpos] <- rate_mat[j, ]
    diag(q) <- -rowSums(q)
    # P uses the left-endpoint covariate profile. Alive-state filter:
    # condition on surviving to the next observed time, but NOT on
    # its disease grade. Under the null, -log(S) is the accumulated
    # conditional death hazard over this at-risk segment.
    if (dt > 0) {
      P <- msm::MatrixExp(q, t = dt)
      w <- drop(p %*% P[1:3, 1:3, drop = FALSE])
    } else w <- p
    if (any(!is.finite(w)) || any(w < -1e-9)) stop("Invalid filtered probabilities")
    w <- pmax(w, 0)
    S <- sum(w)
    if (!is.finite(S) || S <= 0 || S > 1 + 1e-8) stop("Invalid survival probability")
    S <- min(S, 1)
    p <- w / sum(w)
    death_cell <- paste0(r, "->Death")
    E[death_cell] <- E[death_cell] - log(S)
    ll <- ll + log(S)
    s <- d$state[j+1L]
    if (s == 4) {
      # Exact death: density = survival * filtered death intensity.
      h <- sum(p * q[1:3,4])
      if (!is.finite(h) || h <= 0) stop("Invalid exact death density")
      O[death_cell] <- O[death_cell] + 1
      ll <- ll + log(h)
      stopifnot(j + 1L == nrow(d))
      break
    } else if (s %in% 1:3) {
      # A conclusive grade is a mark at an examination conditional
      # on being alive; compare observed and expected destinations.
      stopifnot(s >= r, all(abs(p[seq_len(3L) < r]) < 1e-8), p[s] > 0)
      for (k in r:3) {
        cell <- paste0(r, "->", k)
        E[cell] <- E[cell] + p[k]
      }
      cell <- paste0(r, "->", s)
      O[cell] <- O[cell] + 1
      ll <- ll + log(p[s])
      # Update filter only AFTER scoring the observed destination.
      p <- as.numeric(seq_len(3L) == s)
      r <- s
    } else {
      stopifnot(s == 99)
      # No observed grade. Keep the filtered living-state distribution.
    }
  }
  list(O = O, E = E, ll = ll)
}
environment(gof_engine) <- baseenv()

# Public msm API -> baseline and coefficient matrices for each refit.
gof_rates <- function(fit, covlabs, Qpos) {
  q_at <- function(z) {
    q <- msm::qmatrix.msm(fit, covariates = as.list(setNames(z, covlabs)),
                          ci = "none")
    matrix(as.numeric(q), 4, 4)
  }
  stopifnot(identical(as.character(fit$qcmodel$covlabels),
                      as.character(covlabs)))
  z0 <- numeric(length(covlabs))
  lq <- log(q_at(z0)[Qpos])
  b <- vapply(seq_along(z0), function(j) {
    z <- z0
    z[j] <- 1
    log(q_at(z)[Qpos]) - lq
  }, numeric(nrow(Qpos)))
  stopifnot(all(is.finite(lq)), all(is.finite(b)))
  list(lq = lq, beta = b)
}
environment(gof_rates) <- asNamespace("stats")

gof_aggregate <- function(cfg, par, weights) {
  O <- E <- NULL
  ll <- 0
  for (i in which(weights > 0L)) {
    sub <- cfg$subject_data[[i]]
    rates <- exp(sweep(sub$mm %*% t(par$beta), 2, par$lq, "+"))
    stopifnot(all(is.finite(rates)), all(rates > 0))
    val <- cfg$engine(sub, rates, cfg$Qpos)
    if (is.null(O)) {
      O <- val$O * weights[i]
      E <- val$E * weights[i]
    } else {
      O <- O + val$O * weights[i]
      E <- E + val$E * weights[i]
    }
    ll <- ll + val$ll * weights[i]
  }
  list(O = O, E = E, ll = ll, R = O - E)
}
environment(gof_aggregate) <- baseenv()

gof_refit <- function(cfg, ids, fixed = FALSE) {
  old <- options(contrasts = cfg$contrasts)
  on.exit(options(old), add = TRUE)
  dat <- do.call(rbind, lapply(seq_along(ids), function(j) {
    d <- cfg$subject_data[[ids[j]]]$data
    d$gof_id <- j  # duplicate sampled individuals get distinct IDs
    d
  }))
  msm::msm(state ~ years, subject = gof_id, data = dat,
           qmatrix = cfg$Q0, center = FALSE,
           covariates = cfg$cov_spec, constraint = cfg$con_spec,
           covinits = cfg$cov_start,
           deathexact = 4, censor = 99, censor.states = 1:3,
           fixedpars = if (fixed) TRUE else NULL,
           hessian = FALSE, method = "BFGS", na.action = stats::na.fail,
           control = list(maxit = 2000, reltol = 1e-11, trace = 0))
}
environment(gof_refit) <- asNamespace("stats")

cfg <- list(subject_data = subject_data, Qpos = Qpos, Q0 = Q0,
            covlabs = covlabs, cov_spec = cov_spec, con_spec = con_spec,
            cov_start = cov_start, contrasts = getOption("contrasts"),
            npar = npar, engine = gof_engine, rates = gof_rates,
            aggregate = gof_aggregate, refit = gof_refit)

# 4. Validate the filtering likelihood and the bootstrap starting model --
obs <- cfg$aggregate(cfg, list(lq = log_q0, beta = beta), rep(1L, Nsub))
dev_ref <- fit_final$minus2loglik
dev_filter <- -2 * obs$ll
message("Original -2 log likelihood: ", format(dev_ref, digits = 12))
message("Filtered -2 log likelihood: ", format(dev_filter, digits = 12))
if (abs(dev_filter - dev_ref) > 1e-5) {
  stop("Filtering likelihood does not reproduce the fitted model. ",
       "No bootstrap run; inspect the difference above.")
}
fixed_check <- cfg$refit(cfg, seq_len(Nsub), fixed = TRUE)
if (abs(fixed_check$minus2loglik - dev_ref) > 1e-5) {
  stop("Fixed-parameter bootstrap model does not reproduce the fitted likelihood.")
}
rm(fixed_check)
stopifnot(all(obs$E >= 0), all(obs$O[obs$E == 0] == 0),
          sum(obs$O[grepl("Death", names(obs$O))]) == sum(fit_states == 4))
# Use fixed observed denominators in all replicates, to calibrate the
# quadratic form of the centred, refitted residual vector. Zero
# expectation cells contain no information and are not included.
keep <- obs$E > 0
stopifnot(any(keep))
T_obs <- sum(obs$R[keep]^2 / obs$E[keep])
cells <- data.frame(cell = names(obs$O), observed = as.numeric(obs$O),
                    expected = as.numeric(obs$E), residual = as.numeric(obs$R),
                    O_over_E = ifelse(keep, obs$O / obs$E, NA_real_),
                    contribution = ifelse(keep, obs$R^2 / obs$E, 0),
                    row.names = NULL)
print(cells, row.names = FALSE)
message("Observed Pearson-type statistic: ", signif(T_obs, 7))
if (any(obs$E[keep] < 5)) {
  warning("Some expected counts are below 5. Treat sparse-cell calibration cautiously.")
}
cfg$R_obs <- obs$R
cfg$E_obs <- obs$E
cfg$keep <- keep
# Only aggregate cells are exported, not patient histories.
write.csv(cells, file.path(output_dir, output_name("FYND_Pearson_GoF_cells.csv")),
          row.names = FALSE)

# 5. Centred patient-level pairs bootstrap, refitting each replicate -----
# Within each centre, sample whole patient histories with replacement.
# For R_n = O_n - E_n(theta_hat), the centred bootstrap approximates
# the distribution of R_n under the zero-mean calibration null:
# use R_n^* - R_n, NOT R_n^* itself.
# Resampling paired histories avoids inventing future PCI exposure.
# This is an asymptotic calibration, not an exact finite-sample test.
set.seed(seed)
jobs <- lapply(seq_len(B), function(b) {
  ids <- unlist(lapply(centre_indices, function(g) {
    g[sample.int(length(g), size = length(g), replace = TRUE)]
  }), use.names = FALSE)
  list(b = b, ids = ids)
})

gof_worker <- function(job, cfg) {
  warns <- character()
  ans <- tryCatch(withCallingHandlers({
    fit <- cfg$refit(cfg, job$ids)
    if (!isTRUE(fit$paramdata$opt$convergence == 0) ||
        !is.finite(fit$minus2loglik) ||
        length(fit$paramdata$optpars) != cfg$npar) {
      stop("Nonconvergent fit or changed parameter count")
    }
    if (!all(is.finite(fit$paramdata$opt$par))) stop("Non-finite fitted parameters")
    par <- cfg$rates(fit, cfg$covlabs, cfg$Qpos)
    weights <- tabulate(job$ids, nbins = length(cfg$subject_data))
    agg <- cfg$aggregate(cfg, par, weights)
    if (abs(-2 * agg$ll - fit$minus2loglik) > 1e-4) {
      stop("Bootstrap filter likelihood mismatch")
    }
    Rstar <- agg$R - cfg$R_obs
    Tstar <- sum(Rstar[cfg$keep]^2 / cfg$E_obs[cfg$keep])
    stopifnot(is.finite(Tstar))
    list(replicate = job$b, statistic = Tstar,
         convergence = fit$paramdata$opt$convergence,
         error = NA_character_, n_warnings = length(warns))
  }, warning = function(w) {
    warns <<- c(warns, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) {
    # Never export package errors that might contain subject identifiers.
    # Retain only the type of failure, plus aggregate warning count.
    msg <- conditionMessage(e)
    code <- if (grepl("Nonconvergent", msg)) "nonconvergence_or_parameter_count"
            else if (grepl("likelihood mismatch", msg)) "likelihood_mismatch"
            else if (grepl("Non-finite", msg)) "nonfinite_parameters"
            else "other_refit_or_calculation_error"
    list(replicate = job$b, statistic = NA_real_,
         convergence = NA_integer_, error = code, n_warnings = length(warns))
  })
  ans
}
environment(gof_worker) <- baseenv()

# PSOCK works on the server without relying on fork support in RStudio.
# Dynamic load balancing with completion-driven progress on the MAIN R
# process. This follows the sendCall/recvOneResult pattern documented in
# the parallel package vignette (R 4.5). No new packages are required.
run_jobs <- function(jobs, cfg, workers, output_dir) {
  total <- length(jobs)
  every <- as.integer(getOption("cav.gof.progress_every", 10L))
  stopifnot(length(every) == 1L, !is.na(every), every >= 1L)
  out <- vector("list", total)
  finished <- logical(total)
  n_done <- n_ok <- 0L
  start <- proc.time()[["elapsed"]]
  checkpoint <- file.path(output_dir, output_name("FYND_Pearson_GoF_bootstrap.csv"))

  # Keep old completed runs separate from the new checkpoint.
  if (file.exists(checkpoint)) {
    backup <- paste0(checkpoint, ".previous")
    if (!file.copy(checkpoint, backup, overwrite = TRUE))
      stop("Could not back up previous bootstrap results.")
    if (!file.remove(checkpoint))
      stop("Could not clear previous bootstrap checkpoint.")
  }

  # Save a checkpoint and report every N completions, plus first/last.
  # Replicates can finish out of order; always retain their original IDs.
  record <- function(value, index) {
    stopifnot(is.list(value), !is.null(value$replicate),
              identical(as.integer(value$replicate), as.integer(index)),
              !finished[index])
    out[[index]] <<- value
    finished[index] <<- TRUE
    n_done <<- n_done + 1L
    n_ok <<- n_ok + as.integer(is.finite(value$statistic))
    if (n_done == 1L || n_done %% every == 0L || n_done == total) {
      sofar <- do.call(rbind, lapply(out[finished], as.data.frame))
      utils::write.csv(sofar, checkpoint, row.names = FALSE)
      elapsed <- proc.time()[["elapsed"]] - start
      message(sprintf(
        "Bootstrap %d/%d (%.1f%%); successful = %d; failed = %d; elapsed = %.1f min",
        n_done, total, 100 * n_done / total, n_ok, n_done - n_ok,
        elapsed / 60
      ))
      flush.console()
    }
  }

  if (workers == 1L) {
    message("Running sequentially.")
    for (j in seq_len(total)) record(gof_worker(jobs[[j]], cfg), j)
  } else {
    # Restrict BLAS threads BEFORE the workers start. Restore the main
    # process's original environment variables when this function exits.
    thread_vars <- c("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS",
                     "MKL_NUM_THREADS", "BLIS_NUM_THREADS")
    old_threads <- Sys.getenv(thread_vars, unset = NA_character_)
    on.exit({
      for (nm in thread_vars) {
        if (is.na(old_threads[[nm]])) Sys.unsetenv(nm)
        else do.call(Sys.setenv, setNames(list(old_threads[[nm]]), nm))
      }
    }, add = TRUE)
    do.call(Sys.setenv, setNames(as.list(rep("1", length(thread_vars))),
                                thread_vars))

    message("Starting ", workers, " PSOCK workers (one BLAS thread each)...")
    flush.console()
    cl <- parallel::makeCluster(workers)
    on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
    parallel::clusterEvalQ(cl, { library(msm); NULL })
    parallel::clusterExport(cl, c("cfg", "gof_worker"), envir = environment())
    runner <- function(job) gof_worker(job, cfg)
    environment(runner) <- .GlobalEnv

    # These are internal functions of parallel, but their use for dynamic
    # scheduling is illustrated in its official vignette. Check that they
    # exist rather than silently reverting to blocking batches.
    ns <- asNamespace("parallel")
    send_call <- get("sendCall", envir = ns, inherits = FALSE)
    recv_one <- get("recvOneResult", envir = ns, inherits = FALSE)
    submit <- function(node, index) {
      send_call(cl[[node]], runner, list(jobs[[index]]), tag = index)
    }

    initial <- min(workers, total)
    for (j in seq_len(initial)) submit(j, j)
    next_index <- initial + 1L
    message("Workers initialised; first ", initial, " replicates dispatched.")
    flush.console()

    for (i in seq_len(total)) {
      d <- recv_one(cl)
      index <- as.integer(d$tag)
      stopifnot(length(index) == 1L, !is.na(index),
                index >= 1L, index <= total, !finished[index])
      if (inherits(d$value, "try-error")) {
        stop("Unexpected worker-level error at replicate ", index,
             ". Completed checkpoints remain in Output.")
      }
      # Refill the freed worker immediately, before writing progress.
      if (next_index <= total) {
        submit(d$node, next_index)
        next_index <- next_index + 1L
      }
      record(d$value, index)
    }
  }
  stopifnot(all(finished))
  do.call(rbind, lapply(out, as.data.frame))
}

message("Running ", B, " centred patient bootstrap replicates on ",
        workers, " worker(s).")
boot <- run_jobs(jobs, cfg, workers, output_dir)
ok <- is.finite(boot$statistic)
n_ok <- sum(ok)
n_fail <- B - n_ok
n_exceed <- sum(boot$statistic[ok] >= T_obs)
# The +1 correction avoids reporting zero; for a centred pairs bootstrap
# it is a finite Monte Carlo convention, not an exact exchangeability test.
p_success <- if (n_ok > 0L) (1 + n_exceed) / (1 + n_ok) else NA_real_
# Bounds show the impact of all failed replicates, without assuming
# failure is independent of the test statistic.
p_lower <- (1 + n_exceed) / (B + 1)
p_upper <- (1 + n_exceed + n_fail) / (B + 1)
result <- data.frame(
  statistic = T_obs,
  p_value = if (n_fail == 0L) p_success else NA_real_,
  p_successful_only = p_success,
  p_lower_including_failures = p_lower,
  p_upper_including_failures = p_upper,
  B_requested = B, B_successful = n_ok, B_failed = n_fail,
  n_patients = Nsub, n_workers = workers, seed = seed,
  cohort = analysis_cohort,
  method = "Pearson-type mark/death residuals; centred stratified patient bootstrap"
)
print(result, row.names = FALSE)
if (n_fail > 0L) {
  warning("Bootstrap failures: no unconditional p-value reported. ",
          "Inspect the bounds and failure codes before interpretation.")
}
write.csv(result, file.path(output_dir, output_name("FYND_Pearson_GoF_result.csv")),
          row.names = FALSE)
out <- list(test = result, cells = cells, bootstrap = boot,
            validation = c(fitted_deviance = dev_ref,
                           filtered_deviance = dev_filter),
            assumptions = paste(
              "Conditional calibration given observed history;",
              "predictable covariates, ignorable visits/censoring;",
              "no joint PCI or angiography process model;",
              "centred pairs bootstrap, asymptotic rather than exact."
            ))
saveRDS(out, file.path(output_dir, output_name("FYND_Pearson_GoF.rds")))
out
})
