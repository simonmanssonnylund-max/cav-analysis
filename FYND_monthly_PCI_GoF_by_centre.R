# ======================================================================
# CAV: CENTRE-, TIME- AND INTERVAL-SPECIFIC PEARSON-TYPE RESIDUAL TABLES
# ======================================================================
# Run after fitting fit_cummax_pci_tvti_monthly, with
# msm_dat_final3_monthly and projroot in the current R session.
# Sourceable independently of the reporting and bootstrap scripts.
# NO model refitting, NO bootstrapping, NO additional hypothesis tests.
# Set options(cav.analysis.cohort = "Sahlgrenska") to use the Sahl-only fit.
# Additional descriptive progression tables: by end of observation interval
# and by length of interval (separate marginal groupings, not cross-products).
# Also inspect individual observation pairs starting in FYND 2, especially
# those longer than 2 years. Anonymous indices only in printed/saved tables.
# Uses the identical pooled model and filtering engine from
# FYND_monthly_PCI_Pearson_GoF.R (reviewed version 225508ae...).
# Each subject contributes to their recorded centre only.
#
# Living cells: observed vs survival-conditional expected angiographic
# marks by last documented FYND category.
# Death cells: exact counts vs integrated filtered mortality hazard,
# stratified by last documented FYND (NOT latent state just before death).
# This is a descriptive subdivision of our custom calibration diagnostic;
# centre-specific Pearson contributions use centre-specific denominators
# and do not add up to the pooled Pearson statistic.
# ======================================================================

library(msm)
library(dplyr)
library(tidyr)

gof_by_centre <- local({

# Write all generated files to the project's Output directory.
stopifnot(exists("projroot"), is.character(projroot),
          length(projroot) == 1L, !is.na(projroot), nzchar(projroot))
output_dir <- file.path(projroot, "Output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(output_dir))

# 1. Select model and validate inputs -----------------------------------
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
  # Record every living observation pair, not just progression events.
  # p3 is evaluated before incorporating the observed destination grade.
  marks <- data.frame(from = integer(), to = integer(),
                      tstart = numeric(), tstop = numeric(),
                      p3 = numeric(),
                      start_row = integer(), end_row = integer())
  last_exam <- d$years[1L]
  last_exam_row <- 1L
  if (nrow(d) < 2L) return(list(O = O, E = E, ll = ll, marks = marks))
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
      marks[nrow(marks) + 1L, ] <- list(r, s, last_exam, d$years[j+1L], p[3],
                                           last_exam_row, j+1L)
      last_exam <- d$years[j+1L]
      last_exam_row <- j+1L
      # Update filter only AFTER scoring the observed destination.
      p <- as.numeric(seq_len(3L) == s)
      r <- s
    } else {
      stopifnot(s == 99)
      # No observed grade. Keep the filtered living-state distribution.
    }
  }
  list(O = O, E = E, ll = ll, marks = marks)
}
environment(gof_engine) <- baseenv()


# 3. Calculate once, using the selected fitted parameter estimates ------
# Do not condition on future grades, PCI or survival beyond each pair.
# Assign anonymous indices using the full pooled cohort, so an individual
# has the same index in the pooled and Sahlgrenska-only diagnostics.
# Actual lopnr values never appear in the printed or exported tables.
pooled_ids <- sort(unique(as.character(msm_dat_final3_monthly$lopnr)))
stopifnot(!anyNA(pooled_ids), all(names(histories) %in% pooled_ids))

# Detail all consecutive conclusive pairs starting in FYND 2.
# First recorded PCI status is obtained from the model's covariate
# history; it is not assumed to be a complete procedural history.
# If PCI first changes at the endpoint, that change contributes zero
# exposure time to the just-completed interval, as in the fitted model.
detail_state2 <- function(h, m) {
  m <- m[m$from == 2L, , drop = FALSE]
  a <- m$start_row
  b <- m$end_row
  stopifnot(all(h$state[a] == 2L),
            all(h$state[b] == m$to),
            all(h$years[a] == m$tstart),
            all(h$years[b] == m$tstop))
  pci <- as.character(h$has_had_pci) == "TRUE"
  first_pci <- which(pci)[1L]
  first_2 <- which(h$state == 2L)[1L]
  # Integrate the fitted left-endpoint PCI covariate over time.
  pci_cum <- c(0, cumsum(diff(h$years) * as.numeric(head(pci, -1L))))
  exposure <- pci_cum[b] - pci_cum[a]
  interval <- m$tstop - m$tstart
  stopifnot(all(exposure >= -1e-8), all(exposure <= interval + 1e-8))
  # Do not use any PCI information recorded after the second observation.
  pci_first_time <- rep(NA_real_, nrow(m))
  if (!is.na(first_pci)) {
    known <- first_pci <= b
    pci_first_time[known] <- h$years[first_pci]
  }
  timing <- ifelse(pci[a], "Before/at start",
                   ifelse(!pci[b], "None by end",
                          ifelse(pci_first_time == m$tstop, "At end",
                                 ifelse(pci_first_time == m$tstart,
                                        "At start (later row)", "During"))))
  data.frame(
    patient = rep(match(as.character(h$lopnr[1L]), pooled_ids), nrow(m)),
    unit = rep(as.character(h$unit[1L]), nrow(m)),
    era = as.character(h$tx_era[a]),
    from = m$from, to = m$to,
    tstart = m$tstart, tstop = m$tstop, interval_years = interval,
    first_documented_2 = rep(h$years[first_2], nrow(m)),
    years_since_first_2_at_start = m$tstart - h$years[first_2],
    p3 = m$p3, observed_3 = as.integer(m$to == 3L),
    pci_at_start = pci[a], pci_at_end = pci[b],
    first_pci_status_year = pci_first_time, pci_timing = as.character(timing),
    pci_exposure_years = pmax(exposure, 0),
    row.names = NULL
  )
}

individual <- lapply(histories, function(h) {
  sub <- list(data = h[, c("state", "years", q_names), drop = FALSE])
  z <- gof_engine(sub, rates_from_data(h), Qpos)
  list(unit = h$unit[1], O = z$O, E = z$E, ll = z$ll, marks = z$marks,
       state2_detail = detail_state2(h, z$marks),
       n_angio = sum(h$state[-1L] %in% 1:3),
       n_death = sum(h$state == 4))
})
units <- vapply(individual, function(x) x$unit, character(1))
groups <- split(seq_along(individual), units)
# Clinical reporting order; retain any unexpected centres at the end.
preferred_order <- c("Sahlgrenska", "Lund", "Stockholm")
centre_order <- c(intersect(preferred_order, names(groups)),
                  setdiff(names(groups), preferred_order))
groups <- groups[centre_order]
display_order <- if (analysis_cohort == "Sahlgrenska") centre_order else c(centre_order, "Pooled")
cells <- names(individual[[1]]$O)
sum_vectors <- function(ix, name) {
  Reduce("+", lapply(individual[ix], function(x) x[[name]]))
}

make_table <- function(ix, unit) {
  O <- sum_vectors(ix, "O")
  E <- sum_vectors(ix, "E")
  stopifnot(all(is.finite(O)), all(is.finite(E)), all(E >= 0),
            all(O[E == 0] == 0))
  resid <- O - E
  use <- E > 0
  oe <- pearson <- contribution <- rep(NA_real_, length(E))
  oe[use] <- O[use] / E[use]
  pearson[use] <- resid[use] / sqrt(E[use])
  contribution[use] <- pearson[use]^2
  data.frame(unit = unit, cell = cells,
             observed = as.numeric(O), expected = as.numeric(E),
             residual = as.numeric(resid), O_over_E = oe,
             pearson_residual = pearson, contribution = contribution,
             expected_below_5 = E > 0 & E < 5,
             row.names = NULL)
}

centre_cells <- bind_rows(lapply(names(groups), function(u) {
  make_table(groups[[u]], u)
}))
pooled <- make_table(seq_along(individual), "Pooled")

# 4. Verify that centre-specific counts reproduce the pooled results ---
recombined <- centre_cells %>%
  group_by(cell) %>%
  summarise(observed = sum(observed), expected = sum(expected),
            .groups = "drop")
recombined <- recombined[match(pooled$cell, recombined$cell), ]
stopifnot(same(recombined$observed, pooled$observed),
          same(recombined$expected, pooled$expected))

dev_filter <- -2 * sum(vapply(individual, function(x) x$ll, numeric(1)))
dev_ref <- fit_final$minus2loglik
message("Original -2 log likelihood: ", format(dev_ref, digits = 12))
message("Filtered -2 log likelihood: ", format(dev_filter, digits = 12))
stopifnot(abs(dev_filter - dev_ref) < 1e-5)
T_pooled <- sum(pooled$contribution, na.rm = TRUE)
message("Overall Pearson-type statistic (", analysis_cohort, "): ", format(T_pooled, digits = 12))
saved_file <- file.path(output_dir, output_name("FYND_Pearson_GoF_cells.csv"))
if (file.exists(saved_file)) {
  old <- read.csv(saved_file, stringsAsFactors = FALSE)
  if (all(c("cell", "observed", "expected") %in% names(old)) &&
      setequal(old$cell, pooled$cell)) {
    old <- old[match(pooled$cell, old$cell), ]
    if (same(old$observed, pooled$observed) &&
        same(old$expected, pooled$expected, tol = 1e-8)) {
      message("Pooled counts match the saved bootstrap diagnostic.")
    } else {
      warning("Saved pooled counts differ. Check whether the prior CSV used the same fitted model.")
    }
  }
}

centre_summary <- bind_rows(lapply(names(groups), function(u) {
  ii <- groups[[u]]
  data.frame(unit = u, n_patients = length(ii),
             n_angio = sum(vapply(individual[ii], function(x) x$n_angio, numeric(1))),
             n_death = sum(vapply(individual[ii], function(x) x$n_death, numeric(1))),
             n_cells_E_below_5 = sum(centre_cells$expected_below_5[centre_cells$unit == u]))
}))
stopifnot(sum(centre_summary$n_patients) == length(histories),
          sum(centre_summary$n_angio) == sum(pooled$observed[!grepl("Death", pooled$cell)]),
          sum(centre_summary$n_death) == sum(pooled$observed[grepl("Death", pooled$cell)]))

# 5. Display and save --------------------------------------------------
# The most informative comparison here is the signed count discrepancy
# O-E, not a ranking of O/E ratios in cells with tiny expectations.
# For example, centre-specific O-E sums exactly to pooled O-E.
focus <- c("1->2", "1->3", "2->2", "2->3")
focus_table <- bind_rows(centre_cells, pooled) %>%
  filter(cell %in% focus) %>%
  select(unit, cell, observed, expected, residual, O_over_E,
         expected_below_5) %>%
  arrange(match(unit, display_order), match(cell, focus))

# Wide observed/expected strings for a quick console comparison.
wide <- bind_rows(centre_cells, pooled) %>%
  mutate(O_E = sprintf("%d / %.2f", as.integer(observed), expected)) %>%
  select(cell, unit, O_E) %>%
  pivot_wider(names_from = unit, values_from = O_E) %>%
  arrange(match(cell, cells))
# Print complete tables one centre at a time; keep numeric data at
# full precision in the returned object and CSV. Console only is rounded.
cat("\nObserved versus expected transitions (", analysis_cohort, " fitted model)\n", sep = "")
cat("Death denotes death/re-HTx; starting state is last documented FYND.\n")
cat("O-E = signed count discrepancy; O/E = observed-to-expected ratio.\n")
cat("* indicates an expected count greater than zero but below 5.\n")
for (u in display_order) {
  tab <- if (u == "Pooled") pooled else centre_cells[centre_cells$unit == u, ]
  tab <- tab[match(cells, tab$cell), ]
  ss <- if (u == "Pooled") {
    summarise(centre_summary, n_patients = sum(n_patients),
              n_angio = sum(n_angio), n_death = sum(n_death))
  } else centre_summary[centre_summary$unit == u, ]
  cat("\n", strrep("=", 76), "\n", sep = "")
  cat(u, " | N = ", ss$n_patients, " | Angiographies = ", ss$n_angio,
      " | Death/Re-HTx = ", ss$n_death, "\n", sep = "")
  cat(strrep("-", 76), "\n", sep = "")
  fmt <- function(x) ifelse(is.na(x), "-", sprintf("%.2f", x))
  display <- data.frame(
    Transition = gsub("->", " -> ", tab$cell, fixed = TRUE),
    Observed = as.integer(tab$observed),
    Expected = fmt(tab$expected),
    "O-E" = fmt(tab$residual),
    "O/E" = fmt(tab$O_over_E),
    "Pearson contrib." = fmt(tab$contribution),
    Sparse = ifelse(tab$expected_below_5, "*", ""),
    check.names = FALSE
  )
  print(display, row.names = FALSE, right = TRUE)
}
cat("\n", strrep("=", 76), "\n", sep = "")
cat("Overall Pearson-type statistic: ", sprintf("%.4f", T_pooled), "\n", sep = "")
cat("Centre-specific contributions are descriptive, not separate tests.\n")

# 6. Progression to FYND >= 3 by examination time and interval length ---
# Use the same filter probabilities as the omnibus calibration test.
# For each conclusive pair starting in r=1 or 2, the expected
# contribution to r->3 is P(X(tstop)=3 | history, alive, examined).
# Include pairs that did NOT progress: all such pairs belong in E.
# The bins below are descriptive; no new tests or bootstrap p-values.
marks <- bind_rows(lapply(individual, function(x) {
  m <- x$marks
  m$unit <- rep(x$unit, nrow(m))
  m
}))
stopifnot(nrow(marks) == sum(centre_summary$n_angio),
          all(marks$tstop >= marks$tstart),
          all(marks$tstart >= 0),
          all(marks$tstop <= max_years + 1e-8),
          all(marks$from <= marks$to),
          all(is.finite(marks$p3)),
          all(marks$p3 >= 0 & marks$p3 <= 1 + 1e-8))

# Keep the time of detection distinct from the (unknown) progression
# time. Exact cutpoints belong to the interval on their left.
# Include zero-length same-grade pairs in the first interval if present.
progression_marks <- marks %>%
  filter(from %in% 1:2) %>%
  mutate(
    end_period = cut(pmin(tstop, max_years),
                     breaks = c(0, 1, 2, 4, 7),
                     labels = c("0-1", ">1-2", ">2-4", ">4-7"),
                     right = TRUE, include.lowest = TRUE),
    interval_period = cut(pmin(tstop - tstart, max_years),
                          breaks = c(0, 0.5, 1, 2, 7),
                          labels = c("0-0.5", ">0.5-1", ">1-2", ">2-7"),
                          right = TRUE, include.lowest = TRUE)
  )
stopifnot(!anyNA(progression_marks$end_period),
          !anyNA(progression_marks$interval_period))

# All centres and all bands, including bands without eligible pairs.
# A zero-pair band is not evidence that the underlying rate is zero.
make_progression_table <- function(band_col, grouping) {
  levels_band <- levels(progression_marks[[band_col]])
  bind_rows(lapply(display_order, function(u) {
    m <- if (u == "Pooled") progression_marks else
      progression_marks[progression_marks$unit == u, , drop = FALSE]
    bind_rows(lapply(levels_band, function(b) {
      bind_rows(lapply(1:2, function(r) {
        z <- m[m[[band_col]] == b & m$from == r, , drop = FALSE]
        O <- sum(z$to == 3)
        E <- sum(z$p3)
        data.frame(cohort = analysis_cohort, unit = u, grouping = grouping,
                   period = b, from = r, transition = paste0(r, "->3"),
                   n_pairs = nrow(z), observed = O, expected = E,
                   residual = O - E,
                   O_over_E = if (E > 0) O / E else NA_real_)
      }))
    }))
  }))
}
by_time <- make_progression_table("end_period", "Examination time")
by_length <- make_progression_table("interval_period", "Interval length")

# Validate that each grouping recovers the original 1->3, 2->3 cells.
# Also verify the number of eligible pairs using ALL living cells from r.
for (tab in list(by_time, by_length)) {
  for (u in display_order) {
    ref <- if (u == "Pooled") pooled else centre_cells[centre_cells$unit == u, ]
    for (r in 1:2) {
      z <- tab[tab$unit == u & tab$from == r, ]
      dest <- ref[ref$cell == paste0(r, "->3"), ]
      live <- ref[grepl(paste0("^", r, "->[123]$"), ref$cell), ]
      stopifnot(nrow(dest) == 1L, sum(z$observed) == dest$observed,
                same(sum(z$expected), dest$expected, tol = 1e-8),
                sum(z$n_pairs) == sum(live$observed))
    }
  }
}

# Compact tables: one row per time band, both transitions side by side.
# Print counts of eligible pairs alongside O/E and signed residuals.
# For the non-Sahl centres, later examination-time bins have no
# observations by design. Use "-" for O/E and residual when n_pairs=0.
display_progression <- function(tab, title) {
  cat("\n", strrep("=", 76), "\n", title, "\n", sep = "")
  for (u in display_order) {
    z <- tab[tab$unit == u, ]
    a <- z[z$from == 1L, ]
    b <- z[z$from == 2L, ]
    stopifnot(identical(a$period, b$period))
    oe <- function(d) ifelse(d$n_pairs == 0L, "-",
                            sprintf("%d / %.2f", d$observed, d$expected))
    resid <- function(d) ifelse(d$n_pairs == 0L, "-", sprintf("%+.2f", d$residual))
    display <- data.frame(
      Period = a$period,
      "1->3 pairs" = a$n_pairs,
      "1->3 O/E" = oe(a),
      "1->3 O-E" = resid(a),
      "2->3 pairs" = b$n_pairs,
      "2->3 O/E" = oe(b),
      "2->3 O-E" = resid(b), check.names = FALSE
    )
    cat("\n", u, "\n", sep = "")
    print(display, row.names = FALSE, right = TRUE)
  }
}
cat("\nProgression tables: O/E shows observed / expected COUNTS, not a ratio.\n")
cat("Pairs = consecutive conclusive observations starting in the indicated state.\n")
cat("Examination time = time of second observation, not true progression time.\n")
display_progression(by_time, "PROGRESSION TO FYND >= 3 BY EXAMINATION TIME (years)")
display_progression(by_length, "PROGRESSION TO FYND >= 3 BY OBSERVATION-INTERVAL LENGTH (years)")
write.csv(by_time, file.path(output_dir, output_name("FYND_Pearson_GoF_by_examination_time.csv")),
          row.names = FALSE)
write.csv(by_length, file.path(output_dir, output_name("FYND_Pearson_GoF_by_interval_length.csv")),
          row.names = FALSE)

# 7. Inspect individual intervals starting in documented FYND 2 --------
# Include both 2->2 and 2->3 in the comparison. With the current data
# all of the >2-year pairs happen to end in state 2.
state2_intervals <- bind_rows(lapply(individual, function(x) x$state2_detail)) %>%
  mutate(cohort = analysis_cohort, .before = 1) %>%
  arrange(match(unit, centre_order), patient, tstart, tstop)
long_state2 <- state2_intervals %>%
  filter(interval_years > 2) %>%
  arrange(match(unit, centre_order), desc(p3), patient, tstart)
stopifnot(all(state2_intervals$years_since_first_2_at_start >= 0),
          all(is.finite(state2_intervals$p3)),
          nrow(state2_intervals) == sum(marks$from == 2L))

# Reconcile the detailed tables with the existing summary (each centre).
for (u in centre_order) {
  x <- state2_intervals[state2_intervals$unit == u, ]
  y <- long_state2[long_state2$unit == u, ]
  ref <- centre_cells[centre_cells$unit == u & centre_cells$cell == "2->3", ]
  ref_long <- by_length[by_length$unit == u & by_length$from == 2L &
                          by_length$period == ">2-7", ]
  stopifnot(sum(x$observed_3) == ref$observed,
            same(sum(x$p3), ref$expected, tol = 1e-8),
            nrow(y) == ref_long$n_pairs,
            sum(y$observed_3) == ref_long$observed,
            same(sum(y$p3), ref_long$expected, tol = 1e-8))
}

cat("\n", strrep("=", 76), "\n", sep = "")
cat("INDIVIDUAL OBSERVATION PAIRS STARTING IN FYND 2 (>2 YEARS)\n")
cat("All times in years since HTx unless stated otherwise.\n")
cat("P(3) = fitted probability of FYND >= 3 conditional on being alive\n")
cat("       at the next conclusive observation and the fitted covariate path.\n")
cat("Since 2 = years since first documented FYND 2 at interval start.\n")
cat("PCI timing refers to the first recorded TRUE covariate status,\n")
cat("not all PCI procedures. PCI yrs = fitted exposure time within interval.\n")
cat("Patient = anonymous pooled-cohort index, not lopnr.\n")
fmt2 <- function(x) ifelse(is.na(x), "-", sprintf("%.2f", x))
for (u in centre_order) {
  z <- long_state2[long_state2$unit == u, ]
  cat("\n", u, " | ", nrow(z), " pairs; ",
      sum(z$observed_3), " observed / ", sprintf("%.2f", sum(z$p3)),
      " expected progressions\n", sep = "")
  if (!nrow(z)) next
  display <- data.frame(
    Patient = z$patient, Era = z$era,
    Start = fmt2(z$tstart), End = fmt2(z$tstop),
    Length = fmt2(z$interval_years),
    "First 2" = fmt2(z$first_documented_2),
    "Since 2" = fmt2(z$years_since_first_2_at_start),
    "End state" = z$to,
    "P(3)" = sprintf("%.1f%%", 100 * z$p3),
    "PCI timing" = z$pci_timing,
    "First PCI" = fmt2(z$first_pci_status_year),
    "PCI yrs" = fmt2(z$pci_exposure_years),
    check.names = FALSE
  )
  print(display, row.names = FALSE, right = TRUE)
}
# Retain the short intervals as a reference, rather than conditioning
# only on having no progression in the long intervals.
write.csv(state2_intervals,
          file.path(output_dir, output_name("FYND_GoF_state2_intervals.csv")),
          row.names = FALSE)
write.csv(long_state2,
          file.path(output_dir, output_name("FYND_GoF_state2_long_intervals.csv")),
          row.names = FALSE)

write.csv(centre_cells, file.path(output_dir, output_name("FYND_Pearson_GoF_by_centre.csv")),
          row.names = FALSE)
write.csv(centre_summary, file.path(output_dir, output_name("FYND_Pearson_GoF_centre_summary.csv")),
          row.names = FALSE)
out <- list(cells = centre_cells, pooled = pooled, focus = focus_table,
            wide = wide, summary = centre_summary, pooled_statistic = T_pooled,
            by_time = by_time, by_length = by_length, cohort = analysis_cohort,
            state2_intervals = state2_intervals, long_state2 = long_state2,
            validation = c(fitted_deviance = dev_ref, filtered_deviance = dev_filter))
saveRDS(out, file.path(output_dir, output_name("FYND_Pearson_GoF_by_centre.rds")))
# Keep the lookup only in the live R object, never in the exported files.
used_indices <- sort(unique(state2_intervals$patient))
out$state2_patient_key <- data.frame(patient = used_indices,
                                      lopnr = pooled_ids[used_indices])
message("Centre diagnostic saved to ", output_dir,
        ". No refitting or new p-values.")
out
})
