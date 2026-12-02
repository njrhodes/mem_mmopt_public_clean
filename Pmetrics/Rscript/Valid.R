# =============================================================================
# MEM_mmopt_public :: independent validation (per-sample holdout cohort)
# VERSION 0.8.0
#
# Analysis data (Decision 6, 2026-10-28): EVERY real sample of every
# independent validation subject, each judged at the time it was drawn:
#   - exclude the sample if CRRT/effluent is active at that time
#   - exclude the sample if HD status is ON at any point in the 72 h before it
#   - CrCl is not an exclusion (Decision 13a, 2026-10-29): model development
#     (Run 21) included CrCl >120, so no cap is applied
#   Excluded samples stay in the record as OUT = -99 (missing), so dose and
#   covariate history (including CRRT/HD periods) is kept intact; OUT = -99
#   (adjudicated missing) rows are never samples. A subject is analysed if it
#   keeps >=1 sample; the record is kept through its last kept sample.
#
# Run 22:
#   Bayesian validation using final Run 21 as prior, cycles = 0.
#   No loq= transformation; row-wise CENS in MEM_VALID.csv is retained.
#   Error model fixed at the prior run's final gamma (read from its
#   cycles.csv); verified against the output run's cycles.csv after the fit.
#   Adjudicated artifacts are set to OUT=-99 (missing) in Prepare_Valid_Data.R;
#   any remaining ELF value >1000 is a hard stop before fitting.
# =============================================================================

source("Pmetrics/Rscript/Analysis.R")

VERSION <- "0.8.0"
ELF_ARTIFACT_MAX <- 1000

VALID_DATA_FILE <- file.path(PATHS$src, "MEM_VALID.csv")
VALID_RUN <- 22
HD_LOOKBACK_HR <- 72
OCCASION_SPAN_HR <- 24  # Decision 9b: an occasion = samples < 24 h after its first sample
OCCASIONS_FIT <- 1:3     # Decision 10: one cycles = 0 fit per occasion 1-3 (66 / 20 / 9 subjects)
CONDITION_ON <- 1:2      # Decision 12b (superseded by Decision 15 for reporting): 1st / 2nd sample time, either matrix
# Decision 15 (2026-11-08): forecasting is plasma-conditioned only. ELF is never
# a conditioning observation, and only concentrations drawn AFTER the
# conditioning concentrations are forecast within occasion 1.
#   x21  p1   first occasion-1 plasma            -> later occasion-1 plasma
#   x22  p12  first two occasion-1 plasma        -> later occasion-1 plasma
#   x31  pall all occasion-1 plasma              -> occasion-1 ELF (plasma -> ELF)
#                                                 and occasion-2 plasma (occasion 1 -> 2)
# min_plasma = occasion-1 plasma concentrations a patient needs to enter the fit
# (p1/p12 need at least one plasma concentration after the conditioning ones).
PLASMA_DESIGNS <- list(
  p1   = list(offset = 21L, n_cond = 1L,  min_plasma = 2L, label = "first occasion-1 plasma"),
  p12  = list(offset = 22L, n_cond = 2L,  min_plasma = 3L, label = "first two occasion-1 plasma"),
  pall = list(offset = 31L, n_cond = Inf, min_plasma = 1L, label = "all occasion-1 plasma"))

VALID_ANALYSIS_DIR <- file.path(PATHS$generated, "validation_analysis")
VALID_ANALYSIS_FILE <- file.path(
  VALID_ANALYSIS_DIR, "MEM_VALID_samples_noncrrt_nohd72h.csv"
)
VALID_COHORT_AUDIT_FILE <- file.path(
  VALID_ANALYSIS_DIR, "validation_sample_eligibility_audit.csv"
)


assert_valid_packages <- function() {
  load_packages()

  needed <- c("dplyr", "tidyr", "readr")
  missing <- needed[
    !vapply(needed, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing)) {
    stop(
      "Missing R packages: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }

  suppressPackageStartupMessages({
    library(tidyr)
    library(readr)
  })

  invisible(TRUE)
}


load_validation_source <- function() {
  assert_valid_packages()

  if (!file.exists(VALID_DATA_FILE)) {
    stop("Missing validation data: ", VALID_DATA_FILE, call. = FALSE)
  }

  PM_data$new(VALID_DATA_FILE)
}


# Per-sample eligibility. One row per real sample time (id, time); plasma and
# ELF drawn at the same time share the row. HD is a running-state indicator
# (interp "none" step carry): ON at a row until a later row turns it OFF, so
# the 72 h window [t - 72, t] is ON if any row inside it has hd = 1, or the
# last row at/before t - 72 has hd = 1 (an OFF row exactly at t - 72 wins).
sample_eligibility <- function(df) {
  num <- function(x) dplyr::coalesce(as.numeric(x), 0)
  samples <- df %>%
    dplyr::filter(evid == 0, is.finite(out), out != -99, outeq %in% c(1, 2)) %>%
    dplyr::mutate(sample_time = as.numeric(time)) %>%
    dplyr::arrange(id, sample_time, outeq) %>%
    dplyr::group_by(id, sample_time) %>%
    dplyr::summarise(
      outeqs = paste(sort(unique(outeq)), collapse = "+"),
      crcl = as.numeric(crcl[1]),
      crrt_on = num(crrt[1]) == 1 | num(cvvh[1]) == 1 | num(cvvhd[1]) == 1 |
        num(cvvhdf[1]) == 1 | num(flow[1]) > 0,
      .groups = "drop")
  if (any(!is.finite(samples$crcl))) {
    stop("Non-finite CrCl at sample(s) for ID(s): ",
         paste(unique(samples$id[!is.finite(samples$crcl)]), collapse = ", "), call. = FALSE)
  }
  rows <- df %>% dplyr::transmute(id, row_time = as.numeric(time), hd_on = num(hd) == 1)
  pairs <- dplyr::inner_join(samples %>% dplyr::select(id, sample_time), rows,
                             by = "id", relationship = "many-to-many")
  in_win <- pairs %>%
    dplyr::filter(row_time >= sample_time - HD_LOOKBACK_HR, row_time <= sample_time + 1e-8) %>%
    dplyr::group_by(id, sample_time) %>%
    dplyr::summarise(any_hd_in_window = any(hd_on), .groups = "drop")
  entering <- pairs %>%
    dplyr::filter(row_time <= sample_time - HD_LOOKBACK_HR + 1e-8) %>%
    dplyr::arrange(id, sample_time, dplyr::desc(row_time)) %>%
    dplyr::group_by(id, sample_time) %>%
    dplyr::slice(1L) %>%
    dplyr::ungroup() %>%
    dplyr::transmute(id, sample_time, hd_entering_window = hd_on)
  samples %>%
    dplyr::left_join(in_win, by = c("id", "sample_time")) %>%
    dplyr::left_join(entering, by = c("id", "sample_time")) %>%
    dplyr::mutate(
      any_hd_in_window = dplyr::coalesce(any_hd_in_window, FALSE),
      hd_entering_window = dplyr::coalesce(hd_entering_window, FALSE),
      exclude_crrt = crrt_on,
      exclude_hd = any_hd_in_window | hd_entering_window,
      include = !exclude_crrt & !exclude_hd,
      reason = dplyr::case_when(
        include ~ "included",
        TRUE ~ paste0(
          ifelse(exclude_crrt, "CRRT/effluent; ", ""),
          ifelse(exclude_hd, "HD in prior 72 h; ", "")))
    ) %>%
    dplyr::mutate(reason = sub("; $", "", reason)) %>%
    dplyr::arrange(id, sample_time)
}


select_validation_samples <- function(dat = NULL, write_outputs = FALSE) {
  assert_valid_packages()
  if (is.null(dat)) dat <- load_validation_source()
  df <- dat$standard_data

  elig <- sample_eligibility(df)
  keep <- elig %>% dplyr::filter(include)
  last_keep <- keep %>% dplyr::group_by(id) %>%
    dplyr::summarise(last_sample_time = max(sample_time), n_samples = dplyr::n(), .groups = "drop")

  rec <- df %>%
    dplyr::inner_join(last_keep, by = "id") %>%
    dplyr::filter(as.numeric(time) >= 0, as.numeric(time) <= last_sample_time + 1e-8)
  # Kept samples matched by (id, numeric time): sample_time is as.numeric(time)
  # of these same rows, so equality is exact.
  kept_times <- keep %>% dplyr::transmute(id, .time = sample_time, .kept = TRUE)
  selected <- rec %>%
    dplyr::filter(evid == 1 | evid == 0) %>%
    dplyr::mutate(.time = as.numeric(time)) %>%
    dplyr::left_join(kept_times, by = c("id", ".time")) %>%
    dplyr::mutate(
      .excluded = evid == 0 & is.finite(out) & out != -99 & is.na(.kept),
      out = dplyr::if_else(.excluded, -99, as.numeric(out)),
      cens = dplyr::if_else(.excluded, "none", as.character(cens))
    ) %>%
    dplyr::filter(evid == 1 | is.finite(out)) %>%
    dplyr::select(-.time, -.kept, -.excluded, -last_sample_time, -n_samples) %>%
    dplyr::arrange(
      id, time,
      dplyr::case_when(
        evid == 1 & dplyr::coalesce(dose, 0) > 0 ~ 1L,
        evid == 1 ~ 2L,
        evid == 0 ~ 3L,
        TRUE ~ 4L))

  # Adjudicated artifacts must already be OUT=-99 from data preparation.
  artifact <- selected %>%
    dplyr::filter(evid == 0, outeq == 2, is.finite(as.numeric(out)), as.numeric(out) != -99,
                  as.numeric(out) > ELF_ARTIFACT_MAX)
  if (nrow(artifact)) {
    stop(nrow(artifact), " selected ELF observation(s) > ", ELF_ARTIFACT_MAX,
         " remain (IDs: ", paste(unique(artifact$id), collapse = ", "), "). ",
         "Adjudicate in Pmetrics/private/adjudication/ and rerun Prepare_Valid_Data.R.", call. = FALSE)
  }
  # Every kept sample time must still carry its real observation(s).
  kept_rows <- selected %>% dplyr::filter(evid == 0, is.finite(out), out != -99, outeq %in% c(1, 2))
  n_times_kept <- nrow(dplyr::distinct(kept_rows, id, time))
  if (n_times_kept != nrow(keep)) {
    stop("Kept sample times in the analysis data (", n_times_kept, ") != included sample times (",
         nrow(keep), ").", call. = FALSE)
  }

  if (write_outputs) {
    dir.create(VALID_ANALYSIS_DIR, recursive = TRUE, showWarnings = FALSE)
    readr::write_csv(selected, VALID_ANALYSIS_FILE, na = "")
    readr::write_csv(elig, VALID_COHORT_AUDIT_FILE, na = "")
  }
  list(source = dat, data_frame = selected, data = PM_data$new(selected),
       audit = elig, samples = keep)
}


check_validation <- function() {
  x <- select_validation_samples(write_outputs = TRUE)
  a <- x$audit
  obs <- x$data$standard_data %>% dplyr::filter(evid == 0, is.finite(out), out != -99, outeq %in% c(1, 2))
  cens_tab <- table(factor(obs$cens, levels = c("none", "bloq", "aloq")))
  cat("MEM independent validation: per-sample eligibility\n")
  cat("  version:                       ", VERSION, "\n", sep = "")
  cat("  source subjects:               ", dplyr::n_distinct(x$source$standard_data$id), "\n", sep = "")
  cat("  subjects with a real sample:   ", dplyr::n_distinct(a$id), "\n", sep = "")
  cat("  real sample times:             ", nrow(a), "\n", sep = "")
  cat("    excluded CRRT/effluent:      ", sum(a$exclude_crrt), "\n", sep = "")
  cat("    excluded HD in prior 72 h:   ", sum(a$exclude_hd), "\n", sep = "")
  cat("    excluded, both reasons:      ", sum(a$exclude_crrt & a$exclude_hd), "\n", sep = "")
  cat("    included, CrCl >120:         ", sum(a$include & a$crcl > 120), "\n", sep = "")
  cat("    included sample times:       ", sum(a$include), "\n", sep = "")
  cat("  analysis subjects:             ", dplyr::n_distinct(x$samples$id), "\n", sep = "")
  cat("  sample times per subject:      ", paste(names(table(table(x$samples$id))),
                                               table(table(x$samples$id)), sep = ":", collapse = "  "), "\n", sep = "")
  cat("  plasma / ELF observations:     ", sum(obs$outeq == 1), " / ", sum(obs$outeq == 2), "\n", sep = "")
  cat("  CENS none/bloq/aloq:           ", paste(cens_tab, collapse = " / "), "\n", sep = "")
  cat("  analysis data:                 ", VALID_ANALYSIS_FILE, "\n", sep = "")
  cat("  sample audit:                  ", VALID_COHORT_AUDIT_FILE, "\n", sep = "")
  assert_validation_anchors(x)
  invisible(x)
}


# After a cycles = 0 fit, the output run's gamma must equal the prior run's.
verify_validation_gamma <- function(prior_run, out_run, tol = 1e-5) {
  g_prior <- read_final_gamma(prior_run)
  g_out <- read_final_gamma(out_run)
  cat("  gamma prior Run ", prior_run, ": ", paste(names(g_prior), g_prior, sep = "=", collapse = ", "),
      "\n  gamma output Run ", out_run, ": ", paste(names(g_out), g_out, sep = "=", collapse = ", "),
      "\n", sep = "")
  if (any(abs(g_prior - g_out[names(g_prior)]) > tol)) {
    stop("Run ", out_run, " gamma does not match prior Run ", prior_run, ".", call. = FALSE)
  }
  invisible(TRUE)
}

# Canonical validation runs: output run -> population prior run + structure.
VALID_PAIRS <- list(
  `22` = list(prior = 21L, structure = "2cmt"),
  `24` = list(prior = 23L, structure = "2cmt"),
  `26` = list(prior = 25L, structure = "3cmt"),
  # Legacy Run 15 (Decision 14b): 23-point support from the legacy fit as a
  # CSV prior, one gamma fixed for both outputs; occasion/conditioning fits
  # only (15xx). Run 15 itself is protected and never refit.
  `15` = list(prior = 15L, structure = "2cmt", legacy = TRUE)
)

# Cohort anchors shared by every validation run (identical data selection).
# Decision 13a per-sample selection (CRRT, HD 72 h; no CrCl exclusion), reviewed 2026-10-29.
VALID_ANCHORS <- c(source_subjects = 94, analysis_subjects = 66, sample_times = 187,
                   plasma = 166, elf = 21)

assert_validation_anchors <- function(x) {
  obs <- x$data$standard_data %>% dplyr::filter(evid == 0, is.finite(out), out != -99, outeq %in% c(1, 2))
  got <- c(
    source_subjects = dplyr::n_distinct(x$source$standard_data$id),
    analysis_subjects = dplyr::n_distinct(x$samples$id),
    sample_times = nrow(x$samples),
    plasma = sum(obs$outeq == 1),
    elf = sum(obs$outeq == 2)
  )
  if (is.null(VALID_ANCHORS)) {
    stop("Validation anchors not set. Observed: ",
         paste(names(got), got, sep = "=", collapse = ", "),
         ". Review and set VALID_ANCHORS in Valid.R.", call. = FALSE)
  }
  if (!identical(as.integer(got), as.integer(VALID_ANCHORS)) ||
      !identical(names(got), names(VALID_ANCHORS))) {
    stop("Validation anchors differ: observed ",
         paste(names(got), got, sep = "=", collapse = ", "), "; expected ",
         paste(names(VALID_ANCHORS), VALID_ANCHORS, sep = "=", collapse = ", "),
         call. = FALSE)
  }
  invisible(got)
}

# On Windows/Dropbox, Pmetrics' own unlink-and-recreate on overwrite can fail;
# remove an existing run directory explicitly and verify before fitting.
PROTECTED_RUNS <- c(15L, 21L, 23L, 25L)   # population / legacy fits: never deleted here
prepare_validation_run_dir <- function(run, overwrite = FALSE) {
  if (as.integer(run) %in% PROTECTED_RUNS) stop("Run ", run, " is protected.", call. = FALSE)
  runs <- normalizePath(PATHS$runs, winslash = "/", mustWork = TRUE)
  run_dir <- file.path(runs, as.character(run))
  if (dir.exists(run_dir)) {
    if (!overwrite) stop("Run ", run, " exists; use --overwrite: ", run_dir, call. = FALSE)
    status <- unlink(run_dir, recursive = TRUE, force = TRUE)
    if (status != 0L || dir.exists(run_dir)) {
      stop("Could not fully remove Run ", run, " directory: ", run_dir,
           "\nCheck Dropbox sync/Windows locks and retry.", call. = FALSE)
    }
  }
  runs
}

fit_validation_run <- function(out_run, overwrite = FALSE) {
  key <- as.character(out_run)
  if (!key %in% names(VALID_PAIRS)) {
    stop("Validation runs: ", paste(names(VALID_PAIRS), collapse = ", "), call. = FALSE)
  }
  pair <- VALID_PAIRS[[key]]
  x <- select_validation_samples(write_outputs = TRUE)
  assert_validation_anchors(x)
  if (!dir.exists(file.path(PATHS$runs, as.character(pair$prior)))) {
    stop("Prior Run ", pair$prior, " does not exist.", call. = FALSE)
  }
  fit_cycles0(pair, x$data, out_run, overwrite)
}

# One cycles = 0 Bayesian fit: prior run's support, gamma fixed at its final value.
fit_cycles0 <- function(pair, data, out_run, overwrite = FALSE, label = NULL) {
  legacy <- isTRUE(pair$legacy)
  gamma <- if (legacy) read_run15_gamma() else read_final_gamma(pair$prior)
  prior_arg <- if (legacy) normalizePath(RUN15_PRIOR_FILE, winslash = "/", mustWork = TRUE) else pair$prior
  mod <- build_model(pair$structure, gamma = gamma, fix_gamma = TRUE)
  runs <- prepare_validation_run_dir(out_run, overwrite)

  cat("\nVALIDATION FIT", if (!is.null(label)) paste0(" (", label, ")"), "\n", sep = "")
  cat("  run:       ", out_run, " (", pair$structure, ")\n", sep = "")
  cat("  prior:     Run ", pair$prior, "\n", sep = "")
  cat("  gamma:     fixed at Run ", pair$prior, " final: ",
      paste(names(gamma), gamma, sep = "=", collapse = ", "), "\n", sep = "")
  cat("  cycles:    0\n\n")

  fit <- mod$fit(
    data = data,
    path = runs,
    run = as.integer(out_run),
    cycles = 0,
    prior = prior_arg,
    idelta = FIT_IDELTA,
    overwrite = FALSE,
    algorithm = FIT_ALGORITHM,
    report = "plotly"
  )
  if (legacy) {
    g_out <- read_final_gamma(out_run)
    cat("  gamma Run 15 (both outputs): ", signif(gamma[["1"]], 6), "; output Run ", out_run, ": ",
        paste(names(g_out), signif(g_out, 6), sep = "=", collapse = ", "), "\n", sep = "")
    if (any(abs(g_out - gamma) > 1e-5)) stop("Run ", out_run, " gamma differs from Run 15's.", call. = FALSE)
  } else {
    verify_validation_gamma(pair$prior, out_run)
  }
  invisible(fit)
}

# Validation metrics for one cycles = 0 run from its native op$data:
# posterior median predictions (icen = "median", pred.type = "post"),
# uncensored observations only (MDV rows are absent from op$data).
validation_metrics <- function(run) {
  assert_valid_packages()
  p <- PM_load(run, path = PATHS$runs)$op$data
  needed <- c("id", "time", "outeq", "obs", "pred", "icen", "pred.type", "cens", "wd")
  if (is.null(p) || length(setdiff(needed, names(p)))) {
    stop("Run ", run, " op$data missing columns: ", paste(setdiff(needed, names(p)), collapse = ", "),
         call. = FALSE)
  }
  z <- p %>%
    dplyr::filter(tolower(as.character(icen)) == "median",
                  tolower(as.character(pred.type)) == "post",
                  outeq %in% c(1, 2),
                  tolower(as.character(cens)) == "none") %>%
    dplyr::transmute(outeq = as.numeric(outeq), obs = as.numeric(obs),
                     pred = as.numeric(pred), iwres = as.numeric(wd)) %>%
    dplyr::mutate(e = pred - obs,
                  sr_e = 200 * (pred - obs) / (abs(pred) + abs(obs)),
                  rpe = dplyr::if_else(obs != 0, 100 * (pred - obs) / obs, NA_real_))
  z %>%
    dplyr::group_by(outeq) %>%
    dplyr::summarise(
      run = as.integer(run),
      compartment = dplyr::if_else(dplyr::first(outeq) == 1, "Plasma", "ELF"),
      n = dplyr::n(),
      bias = mean(-e),                 # observed - predicted, as in earlier reports
      rmse = sqrt(mean(e^2)),
      srMPE = mean(sr_e, na.rm = TRUE),
      srMAPE = mean(abs(sr_e), na.rm = TRUE),
      srRMSE = sqrt(mean(sr_e^2, na.rm = TRUE)),
      op_slope = stats::coef(stats::lm(obs ~ pred))[[2]],
      op_intercept = stats::coef(stats::lm(obs ~ pred))[[1]],
      op_r2 = summary(stats::lm(obs ~ pred))$r.squared,
      mean_iwres = mean(iwres),
      f20 = 100 * mean(abs(rpe) < 20, na.rm = TRUE),
      f30 = 100 * mean(abs(rpe) < 30, na.rm = TRUE),
      .groups = "drop"
    )
}

fit_validation <- function(overwrite = FALSE) {
  fit <- fit_validation_run(VALID_RUN, overwrite = overwrite)
  # Build publication-ready Bayesian fit diagnostics after a successful fit.
  build_validation_fit_figure()
  invisible(fit)
}

load_validation_run <- function() {
  load_packages()
  PM_load(VALID_RUN, path = PATHS$runs)
}


VALID_FIGURE_DIR <- file.path(PATHS$generated, "validation_analysis")
VALID_FIT_SVG <- file.path(
  VALID_FIGURE_DIR, "Figure_validation_bayesian_fit.svg"
)
VALID_FIT_TIFF <- file.path(
  VALID_FIGURE_DIR, "Figure_validation_bayesian_fit.tiff"
)
VALID_FIT_DATA <- file.path(
  VALID_FIGURE_DIR, "validation_bayesian_fit_data.csv"
)
VALID_FIT_SUMMARY <- file.path(
  VALID_FIGURE_DIR, "validation_bayesian_fit_summary.csv"
)


assert_valid_figure_packages <- function() {
  assert_valid_packages()

  needed <- c("ggplot2", "patchwork")
  missing <- needed[
    !vapply(needed, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing)) {
    stop(
      "Missing R packages: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }

  invisible(TRUE)
}


add_time_after_last_dose <- function(post) {
  # Time-after-last-dose is derived from the exact validation dosing history.
  # This is not prediction/observation rematching: run22$op$data remains the
  # sole source of posterior prediction and residual quantities.
  vd <- select_validation_samples(write_outputs = FALSE)$data$standard_data

  doses <- vd %>%
    dplyr::filter(
      evid == 1,
      is.finite(as.numeric(dose)),
      as.numeric(dose) > 0,
      is.finite(as.numeric(time)),
      as.numeric(time) >= 0
    ) %>%
    dplyr::transmute(
      id = as.numeric(id),
      dose_time = as.numeric(time)
    ) %>%
    dplyr::arrange(id, dose_time) %>%
    split(.$id)

  last_dose <- vapply(
    seq_len(nrow(post)),
    function(i) {
      key <- as.character(post$id[[i]])
      z <- doses[[key]]
      if (is.null(z) || !nrow(z)) return(NA_real_)
      eligible <- z$dose_time[z$dose_time <= post$time[[i]] + 1e-8]
      if (!length(eligible)) return(NA_real_)
      max(eligible)
    },
    numeric(1)
  )

  post %>%
    dplyr::mutate(
      last_dose_time = last_dose,
      tad = time - last_dose_time
    )
}


extract_validation_bayes <- function() {
  assert_valid_figure_packages()

  run22 <- load_validation_run()
  if (is.null(run22$op$data)) {
    stop("Run 22 does not contain run22$op$data.", call. = FALSE)
  }

  p <- run22$op$data

  needed <- c(
    "id", "time", "outeq", "obs", "pred", "icen", "pred.type",
    "cens", "obsSD", "d", "wd"
  )
  missing <- setdiff(needed, names(p))
  if (length(missing)) {
    stop(
      "Run 22 posterior output missing column(s): ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }

  # Pmetrics PM_op documentation:
  #   d  = pred - obs
  #   wd = d / obsSD
  # plot.PM_op labels weighted residuals as IWRES when pred.type="post"
  # and PWRES when pred.type="pop". Therefore wd on posterior rows is IWRES.
  post <- p %>%
    dplyr::filter(
      tolower(as.character(icen)) == "median",
      tolower(as.character(pred.type)) == "post",
      outeq %in% c(1, 2),
      is.finite(as.numeric(pred)),
      is.finite(as.numeric(wd))
    ) %>%
    dplyr::transmute(
      id = as.numeric(id),
      time = as.numeric(time),
      outeq = as.numeric(outeq),
      compartment = dplyr::if_else(outeq == 1, "Plasma", "ELF"),
      observed = as.numeric(obs),
      predicted = as.numeric(pred),
      obsSD = as.numeric(obsSD),
      d = as.numeric(d),
      iwres = as.numeric(wd),
      cens = as.character(cens),
      rpe_pct = dplyr::if_else(
        is.finite(as.numeric(obs)) & as.numeric(obs) != 0,
        100 * (as.numeric(pred) - as.numeric(obs)) / as.numeric(obs),
        NA_real_
      )
    )

  add_time_after_last_dose(post)
}


prepare_validation_fit_data <- function() {
  x <- extract_validation_bayes()

  # Restrict to uncensored observations throughout: figure data, scatter plots,
  # and all reported metrics. MDV rows (OUT=-99, including adjudicated
  # artifacts) are absent from op$data by Pmetrics design.
  x <- x %>% dplyr::filter(cens == "none")

  summary <- x %>%
    dplyr::group_by(outeq, compartment) %>%
    dplyr::summarise(
      n = dplyr::n(),
      n_f20_f30 = sum(is.finite(rpe_pct)),
      mean_iwres = mean(iwres),
      sd_iwres = stats::sd(iwres),
      f20_pct = 100 * mean(abs(rpe_pct[is.finite(rpe_pct)]) < 20),
      f30_pct = 100 * mean(abs(rpe_pct[is.finite(rpe_pct)]) < 30),
      .groups = "drop"
    )

  list(data = x, summary = summary)
}


build_validation_fit_figure <- function() {
  assert_valid_figure_packages()

  z <- prepare_validation_fit_data()
  d <- z$data

  plasma <- d %>% dplyr::filter(compartment == "Plasma")
  elf <- d %>% dplyr::filter(compartment == "ELF")

  if (!nrow(plasma) || !nrow(elf)) {
    stop(
      "Need both plasma and ELF posterior observations for the 2x2 figure.",
      call. = FALSE
    )
  }

  common_theme <- ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold"),
      aspect.ratio = 1
    )

  pA <- ggplot2::ggplot(
    plasma,
    ggplot2::aes(x = predicted, y = iwres)
  ) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
    ggplot2::geom_point(
      shape = 21, fill = "indianred3", color = "black",
      size = 2.4, alpha = 0.85
    ) +
    ggplot2::labs(
      title = "Plasma",
      x = "Bayesian posterior prediction",
      y = "IWRES"
    ) +
    common_theme

  pB <- ggplot2::ggplot(
    plasma,
    ggplot2::aes(x = tad, y = iwres)
  ) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
    ggplot2::geom_point(
      shape = 21, fill = "indianred3", color = "black",
      size = 2.4, alpha = 0.85
    ) +
    ggplot2::labs(
      title = "Plasma",
      x = "Time after last dose (h)",
      y = "IWRES"
    ) +
    common_theme

  pC <- ggplot2::ggplot(
    elf,
    ggplot2::aes(x = predicted, y = iwres)
  ) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
    ggplot2::geom_point(
      shape = 21, fill = "dodgerblue3", color = "black",
      size = 2.4, alpha = 0.85
    ) +
    ggplot2::labs(
      title = "ELF",
      x = "Bayesian posterior prediction",
      y = "IWRES"
    ) +
    common_theme

  pD <- ggplot2::ggplot(
    elf,
    ggplot2::aes(x = tad, y = iwres)
  ) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
    ggplot2::geom_point(
      shape = 21, fill = "dodgerblue3", color = "black",
      size = 2.4, alpha = 0.85
    ) +
    ggplot2::labs(
      title = "ELF",
      x = "Time after last dose (h)",
      y = "IWRES"
    ) +
    common_theme

  panel <- (pA | pB) / (pC | pD) +
    patchwork::plot_annotation(tag_levels = "A") &
    ggplot2::theme(
      plot.tag = ggplot2::element_text(face = "bold", size = 14)
    )

  dir.create(
    VALID_FIGURE_DIR,
    recursive = TRUE,
    showWarnings = FALSE
  )

  readr::write_csv(d, VALID_FIT_DATA, na = "")
  readr::write_csv(z$summary, VALID_FIT_SUMMARY, na = "")

  ggplot2::ggsave(
    VALID_FIT_SVG,
    panel,
    width = 8,
    height = 8,
    units = "in",
    device = "svg",
    bg = "white"
  )

  ggplot2::ggsave(
    VALID_FIT_TIFF,
    panel,
    width = 8,
    height = 8,
    units = "in",
    dpi = 1200,
    device = "tiff",
    compression = "lzw",
    bg = "white"
  )

  cat("\nBayesian validation fit diagnostics\n")
  cat("  Run:       ", VALID_RUN, " (cycles = 0)\n", sep = "")
  cat("  source:    run22$op$data\n")
  cat("  subset:    icen=median, pred.type=post\n")
  cat("  IWRES:     run22$op$data$wd on pred.type=post rows\n")
  cat("  time axis:  time after last positive dose\n")
  cat("  F20/F30:    abs((pred - obs) / obs * 100) < 20% / 30%\n")
  cat("  eligibility: uncensored observations only (cens='none'); MDV absent from op$data\n")
  print(z$summary, n = Inf)
  cat("\n  SVG:     ", VALID_FIT_SVG, "\n", sep = "")
  cat("  TIFF:    ", VALID_FIT_TIFF, "\n", sep = "")
  cat("  data:    ", VALID_FIT_DATA, "\n", sep = "")
  cat("  summary: ", VALID_FIT_SUMMARY, "\n", sep = "")

  invisible(list(
    figure = panel,
    data = d,
    summary = z$summary
  ))
}


test_hd_eligibility <- function() {
  # Ten boundary test cases for the HD 72-hour lookback rule.
  # All subjects: dose at t=0, plasma TDM at t=100.
  # Window lower bound: 100 - 72 = 28.
  #
  # Subject 1:  hd=1 at t=28 (exactly at lower bound)       \u2192 EXCLUDED
  # Subject 2:  hd=1 at t=50 (inside window)                \u2192 EXCLUDED
  # Subject 3:  hd=1 at t=10, hd=0 at t=27 (explicit       \u2192 INCLUDED
  #               turnoff row before window start)
  # Subject 4:  hd=1 at t=100 (at TDM upper bound)          \u2192 EXCLUDED
  # Subject 5:  hd=1 at t=101 (after TDM)                   \u2192 INCLUDED
  # Subject 6:  no HD rows at all                            \u2192 INCLUDED
  # Subject 7:  crrt=1 at the sample                        \u2192 EXCLUDED
  # Subject 8:  crcl=130 at TDM (no CrCl exclusion, D13a)   \u2192 INCLUDED
  # Subject 9:  hd=1 at t=20, no explicit turnoff before    \u2192 EXCLUDED
  #               window (step-function carry: HD active entering window)
  # Subject 10: hd=1 at t=10, hd=0 exactly at t=28         \u2192 INCLUDED
  #               (OFF at window lower bound neutralizes pre-window carry)

  make_dose <- function(id, crcl = 90, crrt = 0, hd = 0) {
    data.frame(
      id = id, evid = 1, time = 0, dose = 1000, out = NA_real_,
      outeq = 1, crcl = crcl, crrt = crrt, cvvh = 0, cvvhd = 0, cvvhdf = 0,
      flow = 0, hd = hd, stringsAsFactors = FALSE
    )
  }

  make_obs <- function(id, time = 100, crcl = 90, crrt = 0, hd = 0) {
    data.frame(
      id = id, evid = 0, time = time, dose = NA_real_, out = 5,
      outeq = 1, crcl = crcl, crrt = crrt, cvvh = 0, cvvhd = 0, cvvhdf = 0,
      flow = 0, hd = hd, stringsAsFactors = FALSE
    )
  }

  make_hd_row <- function(id, time, hd_val) {
    data.frame(
      id = id, evid = 1, time = time, dose = 0, out = NA_real_,
      outeq = 1, crcl = 90, crrt = 0, cvvh = 0, cvvhd = 0, cvvhdf = 0,
      flow = 0, hd = hd_val, stringsAsFactors = FALSE
    )
  }

  s1 <- dplyr::bind_rows(make_dose(1), make_hd_row(1, 28, 1), make_obs(1))
  s2 <- dplyr::bind_rows(make_dose(2), make_hd_row(2, 50, 1), make_obs(2))
  s3 <- dplyr::bind_rows(
    make_dose(3), make_hd_row(3, 10, 1), make_hd_row(3, 27, 0), make_obs(3)
  )
  s4 <- dplyr::bind_rows(make_dose(4), make_obs(4, hd = 1))
  s5 <- dplyr::bind_rows(make_dose(5), make_obs(5), make_hd_row(5, 101, 1))
  s6 <- dplyr::bind_rows(make_dose(6), make_obs(6))
  s7 <- dplyr::bind_rows(make_dose(7), make_obs(7, crrt = 1))
  s8 <- dplyr::bind_rows(make_dose(8), make_obs(8, crcl = 130))
  s9  <- dplyr::bind_rows(make_dose(9), make_hd_row(9, 20, 1), make_obs(9))
  s10 <- dplyr::bind_rows(
    make_dose(10), make_hd_row(10, 10, 1), make_hd_row(10, 28, 0), make_obs(10)
  )

  df <- dplyr::bind_rows(s1, s2, s3, s4, s5, s6, s7, s8, s9, s10)

  expected <- c(
    `1`  = FALSE, `2`  = FALSE, `3`  = TRUE,  `4`  = FALSE,
    `5`  = TRUE,  `6`  = TRUE,  `7`  = FALSE, `8`  = TRUE,
    `9`  = FALSE, `10` = TRUE
  )

  elig <- sample_eligibility(df)
  result <- setNames(elig$include, as.character(elig$id))

  pass <- TRUE
  for (sid in names(expected)) {
    got  <- result[[sid]]
    want <- expected[[sid]]
    ok   <- isTRUE(got == want)
    cat(
      sprintf(
        "  subject %s: include=%s (expected %s) %s\n",
        sid,
        got, want,
        if (ok) "PASS" else "FAIL"
      )
    )
    if (!ok) pass <- FALSE
  }

  if (!pass) {
    stop("test_hd_eligibility: one or more cases failed.", call. = FALSE)
  }

  cat("test_hd_eligibility: all 10 cases passed.\n")
  invisible(TRUE)
}


# Occasions (Decisions 8/9b): per subject, eligible sample times in order. An
# occasion starts at a sample and holds every sample < OCCASION_SPAN_HR after
# it; the first sample at/after that starts the next occasion, so no occasion
# spans >= 24 h. Read-only report + local CSV; no fitting.
occasion_index <- function(t) {
  o <- integer(length(t)); k <- 1L; start <- t[1]
  for (i in seq_along(t)) {
    if (t[i] - start >= OCCASION_SPAN_HR) { k <- k + 1L; start <- t[i] }
    o[i] <- k
  }
  o
}

assign_occasions <- function(samples) {
  samples %>%
    dplyr::arrange(id, sample_time) %>%
    dplyr::group_by(id) %>%
    dplyr::mutate(occasion = occasion_index(sample_time)) %>%
    dplyr::ungroup()
}

report_occasions <- function() {
  x <- select_validation_samples(write_outputs = FALSE)
  assert_validation_anchors(x)
  occ <- assign_occasions(x$samples)
  per_occ <- occ %>%
    dplyr::group_by(id, occasion) %>%
    dplyr::summarise(n_times = dplyr::n(), n_plasma = sum(grepl("1", outeqs)), n_elf = sum(grepl("2", outeqs)),
                     start_h = min(sample_time), span_h = max(sample_time) - min(sample_time), .groups = "drop")
  out_file <- file.path(VALID_ANALYSIS_DIR, "validation_occasions.csv")
  dir.create(VALID_ANALYSIS_DIR, recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(occ, out_file, na = "")
  cat("Occasions: samples < ", OCCASION_SPAN_HR, " h after the occasion's first sample\n", sep = "")
  cat("  subjects / sample times / occasions: ", dplyr::n_distinct(occ$id), " / ", nrow(occ), " / ",
      nrow(per_occ), "\n", sep = "")
  cat("\nOccasions per subject (n occasions : n subjects):\n")
  print(table(dplyr::count(per_occ, id)$n))
  cat("\nBy occasion number (one validation fit each):\n")
  print(as.data.frame(per_occ %>% dplyr::group_by(occasion) %>%
    dplyr::summarise(subjects = dplyr::n(), sample_times = sum(n_times), plasma = sum(n_plasma),
                     elf = sum(n_elf), with_2plus_times = sum(n_times >= 2),
                     max_span_h = round(max(span_h), 1), .groups = "drop")), row.names = FALSE)
  cat("\nSample times per occasion (n times : n occasions):\n")
  print(table(per_occ$n_times))
  cat("  written: ", out_file, "\n", sep = "")
  invisible(occ)
}


# Occasion-k data (Decisions 8a/10): the subjects that have an occasion k,
# each with the complete analysis record (no rows removed). Only occasion k's
# samples are real; every other eligible sample of that subject is set to
# OUT = -99, so nothing from earlier or later occasions is seen.
occasion_data <- function(x, k) {
  occ <- assign_occasions(x$samples)
  real <- occ %>% dplyr::filter(occasion == k) %>% dplyr::transmute(id, .time = sample_time, .real = TRUE)
  d <- x$data_frame %>%
    dplyr::filter(id %in% real$id) %>%
    dplyr::mutate(.time = as.numeric(time)) %>%
    dplyr::left_join(real, by = c("id", ".time")) %>%
    dplyr::mutate(
      .mask = evid == 0 & is.finite(out) & out != -99 & is.na(.real),
      out = dplyr::if_else(.mask, -99, as.numeric(out)),
      cens = dplyr::if_else(.mask, "none", as.character(cens))) %>%
    dplyr::select(-.time, -.real, -.mask)
  # Leakage guard: the real observations are exactly occasion k's samples.
  got <- d %>% dplyr::filter(evid == 0, is.finite(out), out != -99) %>%
    dplyr::distinct(id, time) %>% dplyr::transmute(id, t = as.numeric(time))
  want <- real %>% dplyr::transmute(id, t = .time)
  if (nrow(dplyr::anti_join(got, want, by = c("id", "t"))) || nrow(dplyr::anti_join(want, got, by = c("id", "t")))) {
    stop("Occasion ", k, ": real observations do not match occasion ", k, "'s samples.", call. = FALSE)
  }
  d
}

occasion_run <- function(out_run, k) as.integer(out_run) * 100L + as.integer(k)

# Read-only: what each occasion fit would see (writes the occasion data files).
check_occasion_data <- function() {
  x <- select_validation_samples(write_outputs = FALSE)
  assert_validation_anchors(x)
  dir <- file.path(VALID_ANALYSIS_DIR, "occasions")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  for (k in OCCASIONS_FIT) {
    d <- occasion_data(x, k)
    o <- d %>% dplyr::filter(evid == 0, outeq %in% c(1, 2), is.finite(out))
    f <- file.path(dir, sprintf("MEM_VALID_occasion%d.csv", k))
    readr::write_csv(d, f, na = "")
    cat(sprintf("Occasion %d -> Runs %s: %d subjects; real obs %d (plasma %d, ELF %d); masked -99 %d; doses %d\n",
                k, paste(occasion_run(c(22, 24, 26), k), collapse = "/"), dplyr::n_distinct(d$id),
                sum(o$out != -99), sum(o$out != -99 & o$outeq == 1), sum(o$out != -99 & o$outeq == 2),
                sum(o$out == -99), sum(d$evid == 1 & is.finite(d$dose) & d$dose > 0)))
    ex <- o %>% dplyr::group_by(id) %>% dplyr::filter(any(out == -99)) %>% dplyr::ungroup()
    if (nrow(ex)) {
      i1 <- ex$id[1]
      cat("  example ID ", i1, ": ", paste(sprintf("%.1fh%s", as.numeric(ex$time[ex$id == i1]),
          ifelse(ex$out[ex$id == i1] == -99, "[masked]", "[real]")), collapse = "  "), "\n", sep = "")
    }
    cat("  data: ", f, "\n", sep = "")
  }
  invisible(TRUE)
}

# Conditioning data (Decision 12b, within-occasion prediction): occasion-1
# occasions with >= 2 sample times. Record = the complete analysis record; only
# the j-th sample time of occasion 1 is real, every other sample is -99, so the
# fit's posterior predictions at the other occasion-1 times are out-of-sample.
# Fit j has each subject once (no duplicated records in the weight update).
conditioning_data <- function(x, j) {
  occ <- assign_occasions(x$samples) %>% dplyr::filter(occasion == 1L) %>%
    dplyr::group_by(id) %>% dplyr::filter(dplyr::n() >= 2L) %>%
    dplyr::mutate(idx = dplyr::row_number()) %>% dplyr::ungroup()
  real <- occ %>% dplyr::filter(idx == j) %>% dplyr::transmute(id, .time = sample_time, .real = TRUE)
  d <- x$data_frame %>%
    dplyr::filter(id %in% real$id) %>%
    dplyr::mutate(.time = as.numeric(time)) %>%
    dplyr::left_join(real, by = c("id", ".time")) %>%
    dplyr::mutate(
      .mask = evid == 0 & is.finite(out) & out != -99 & is.na(.real),
      out = dplyr::if_else(.mask, -99, as.numeric(out)),
      cens = dplyr::if_else(.mask, "none", as.character(cens))) %>%
    dplyr::select(-.time, -.real, -.mask)
  got <- d %>% dplyr::filter(evid == 0, is.finite(out), out != -99) %>%
    dplyr::distinct(id, time) %>% dplyr::transmute(id, t = as.numeric(time))
  want <- real %>% dplyr::transmute(id, t = .time)
  if (nrow(dplyr::anti_join(got, want, by = c("id", "t"))) || nrow(dplyr::anti_join(want, got, by = c("id", "t")))) {
    stop("Conditioning set ", j, ": real observations are not exactly the conditioning samples.", call. = FALSE)
  }
  d
}

conditioning_run <- function(out_run, j) as.integer(out_run) * 100L + 10L + as.integer(j)

fit_conditioning <- function(out_run, overwrite = FALSE) {
  key <- as.character(out_run)
  if (!key %in% names(VALID_PAIRS)) {
    stop("Conditioning fits for validation runs: ", paste(names(VALID_PAIRS), collapse = ", "), call. = FALSE)
  }
  pair <- VALID_PAIRS[[key]]
  x <- select_validation_samples(write_outputs = TRUE)
  assert_validation_anchors(x)
  dir <- file.path(VALID_ANALYSIS_DIR, "occasions")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  for (j in CONDITION_ON) {
    d <- conditioning_data(x, j)
    readr::write_csv(d, file.path(dir, sprintf("MEM_VALID_occasion1_condition%d.csv", j)), na = "")
    fit_cycles0(pair, PM_data$new(d), conditioning_run(out_run, j), overwrite,
                label = paste0("occasion 1 conditioned on sample ", j, ", ", dplyr::n_distinct(d$id), " subjects"))
  }
  invisible(TRUE)
}

# Decision 15: plasma-conditioned data. Complete analysis record; the only real
# observations are the design's occasion-1 PLASMA concentrations (matched on
# time AND outeq = 1, so an ELF drawn at the same time stays masked).
plasma_run <- function(out_run, design) as.integer(out_run) * 100L + PLASMA_DESIGNS[[design]]$offset

plasma_design_file <- function(design) {
  file.path(VALID_ANALYSIS_DIR, "occasions", sprintf("MEM_VALID_occasion1_plasma_%s.csv", design))
}

occasion1_plasma <- function(x) {
  occ1 <- assign_occasions(x$samples) %>% dplyr::filter(occasion == 1L) %>%
    dplyr::transmute(id, t = sample_time)
  x$data_frame %>%
    dplyr::filter(evid == 0, as.numeric(outeq) == 1, is.finite(out), out != -99) %>%
    dplyr::transmute(id, t = as.numeric(time)) %>%
    dplyr::semi_join(occ1, by = c("id", "t")) %>%
    dplyr::distinct(id, t) %>%
    dplyr::arrange(id, t) %>%
    dplyr::group_by(id) %>%
    dplyr::mutate(k = dplyr::row_number(), n_plasma = dplyr::n()) %>%
    dplyr::ungroup()
}

plasma_conditioning_data <- function(x, design) {
  ds <- PLASMA_DESIGNS[[design]]
  real <- occasion1_plasma(x) %>%
    dplyr::filter(n_plasma >= ds$min_plasma, k <= ds$n_cond) %>%
    dplyr::transmute(id, .time = t, .real = TRUE)
  d <- x$data_frame %>%
    dplyr::filter(id %in% real$id) %>%
    dplyr::mutate(.time = as.numeric(time)) %>%
    dplyr::left_join(real, by = c("id", ".time")) %>%
    dplyr::mutate(
      .real = dplyr::coalesce(.real, FALSE) & dplyr::coalesce(as.numeric(outeq) == 1, FALSE),
      .mask = evid == 0 & is.finite(out) & out != -99 & !.real,
      out = dplyr::if_else(.mask, -99, as.numeric(out)),
      cens = dplyr::if_else(.mask, "none", as.character(cens))) %>%
    dplyr::select(-.time, -.real, -.mask)
  # Leakage guard: real observations are exactly the design's plasma concentrations.
  got <- d %>% dplyr::filter(evid == 0, is.finite(out), out != -99)
  if (any(as.numeric(got$outeq) != 1)) stop("Design ", design, ": a non-plasma observation is real.", call. = FALSE)
  got <- got %>% dplyr::transmute(id, t = as.numeric(time))
  want <- real %>% dplyr::transmute(id, t = .time)
  if (nrow(dplyr::anti_join(got, want, by = c("id", "t"))) || nrow(dplyr::anti_join(want, got, by = c("id", "t")))) {
    stop("Design ", design, ": real observations are not exactly the conditioning plasma concentrations.", call. = FALSE)
  }
  d
}

fit_plasma_conditioning <- function(out_run, overwrite = FALSE) {
  key <- as.character(out_run)
  if (!key %in% names(VALID_PAIRS)) {
    stop("Plasma conditioning fits for validation runs: ", paste(names(VALID_PAIRS), collapse = ", "), call. = FALSE)
  }
  pair <- VALID_PAIRS[[key]]
  x <- select_validation_samples(write_outputs = TRUE)
  assert_validation_anchors(x)
  dir.create(file.path(VALID_ANALYSIS_DIR, "occasions"), recursive = TRUE, showWarnings = FALSE)
  for (design in names(PLASMA_DESIGNS)) {
    d <- plasma_conditioning_data(x, design)
    readr::write_csv(d, plasma_design_file(design), na = "")
    o <- d %>% dplyr::filter(evid == 0, is.finite(out), out != -99)
    lab <- paste0(PLASMA_DESIGNS[[design]]$label, ", ", dplyr::n_distinct(d$id), " subjects, ", nrow(o), " plasma")
    fit_cycles0(pair, PM_data$new(d), plasma_run(out_run, design), overwrite, label = lab)
  }
  invisible(TRUE)
}

# Read-only: what each plasma-conditioned fit would see (no fitting, no files).
check_plasma_conditioning <- function() {
  x <- select_validation_samples(write_outputs = FALSE)
  assert_validation_anchors(x)
  for (design in names(PLASMA_DESIGNS)) {
    d <- plasma_conditioning_data(x, design)
    o <- d %>% dplyr::filter(evid == 0, outeq %in% c(1, 2), is.finite(out))
    cat(sprintf("%-4s -> Runs %s: %s; %d subjects; real plasma %d; real ELF %d; masked -99 %d\n",
                design, paste(plasma_run(c(15, 22, 24, 26), design), collapse = "/"),
                PLASMA_DESIGNS[[design]]$label, dplyr::n_distinct(d$id),
                sum(o$out != -99 & o$outeq == 1), sum(o$out != -99 & o$outeq == 2), sum(o$out == -99)))
  }
  invisible(TRUE)
}

fit_occasions <- function(out_run, overwrite = FALSE) {
  key <- as.character(out_run)
  if (!key %in% names(VALID_PAIRS)) {
    stop("Occasion fits for validation runs: ", paste(names(VALID_PAIRS), collapse = ", "), call. = FALSE)
  }
  pair <- VALID_PAIRS[[key]]
  x <- select_validation_samples(write_outputs = TRUE)
  assert_validation_anchors(x)
  for (k in OCCASIONS_FIT) {
    d <- occasion_data(x, k)
    fit_cycles0(pair, PM_data$new(d), occasion_run(out_run, k), overwrite,
                label = paste0("occasion ", k, ", ", dplyr::n_distinct(d$id), " subjects"))
  }
  invisible(TRUE)
}


run_cli <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  command <- if (length(args)) tolower(args[[1L]]) else "check"
  overwrite <- "--overwrite" %in% args

  if (command == "check") {
    check_validation()
  } else if (command == "test") {
    assert_valid_packages()
    test_hd_eligibility()
  } else if (command == "fit") {
    fit_validation(overwrite = overwrite)
  } else if (command == "fit26") {
    fit_validation_run(26, overwrite = overwrite)
  } else if (command == "figures") {
    build_validation_fit_figure()
  } else if (command == "occasions") {
    report_occasions()
  } else if (command == "occcheck") {
    check_occasion_data()
  } else if (command == "fitcond") {
    pa <- grep("^--pair=", args, value = TRUE)
    if (length(pa) != 1L) stop("fitcond needs --pair=22|24|26|15", call. = FALSE)
    fit_conditioning(as.integer(sub("^--pair=", "", pa)), overwrite = overwrite)
  } else if (command == "fitplasma") {
    pa <- grep("^--pair=", args, value = TRUE)
    if (length(pa) != 1L) stop("fitplasma needs --pair=22|24|26|15", call. = FALSE)
    fit_plasma_conditioning(as.integer(sub("^--pair=", "", pa)), overwrite = overwrite)
  } else if (command == "plasmacheck") {
    check_plasma_conditioning()
  } else if (command == "fitocc") {
    pa <- grep("^--pair=", args, value = TRUE)
    if (length(pa) != 1L) stop("fitocc needs --pair=22|24|26|15", call. = FALSE)
    fit_occasions(as.integer(sub("^--pair=", "", pa)), overwrite = overwrite)
  } else {
    stop(
      "Usage: Valid.R [check | test | occasions | occcheck | fitocc --pair=22|24|26|15 [--overwrite] | fitcond --pair=22|24|26|15 [--overwrite] | fitplasma --pair=22|24|26|15 [--overwrite] | plasmacheck | fit [--overwrite] | fit26 [--overwrite] | figures]",
      call. = FALSE
    )
  }
}


if (sys.nframe() == 0L) run_cli()
