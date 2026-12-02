# =============================================================================
# MEM_mmopt_public :: source-censoring sensitivity external validation
# Run 24 = exact same restricted validation data/selection as Run 22,
# cycles = 0, using Run 23 as the population prior.
# =============================================================================

source("Pmetrics/Rscript/Valid.R")

CENS_VALID_VERSION <- "0.6.0"
CENS_PARENT_RUN <- 23
CENS_VALID_RUN <- 24
CENS_COMPARE_RUN <- 22
CENS_VALID_DIR <- file.path(PATHS$generated, "cens_validation_analysis")
CENS_PAIR_FILE <- file.path(CENS_VALID_DIR, "run22_vs_run24_bayesian_pairs.csv")
CENS_SUMMARY_FILE <- file.path(CENS_VALID_DIR, "run22_vs_run24_bayesian_summary.csv")

check_cens_validation <- function() {
  x <- select_validation_samples(write_outputs = FALSE)
  anchors <- assert_validation_anchors(x)
  PM_load(CENS_PARENT_RUN, path = PATHS$runs)

  cat("MEM censoring-sensitivity validation check\n")
  cat("  version:             ", CENS_VALID_VERSION, "\n", sep = "")
  cat("  data selection:      identical Valid.R per-sample selection\n")
  cat("  source subjects:     ", anchors[["source_subjects"]], "\n", sep = "")
  cat("  analysis subjects:   ", anchors[["analysis_subjects"]], "\n", sep = "")
  cat("  sample times:        ", anchors[["sample_times"]], "\n", sep = "")
  cat("  plasma / ELF:        ", anchors[["plasma"]], " / ", anchors[["elf"]], "\n", sep = "")
  cat("  prior run:           ", CENS_PARENT_RUN, "\n", sep = "")
  cat("  output run:          ", CENS_VALID_RUN, "\n", sep = "")
  cat("  cycles:              0\n")
  invisible(x)
}

fit_cens_validation <- function(overwrite = FALSE) {
  check_cens_validation()
  fit <- fit_validation_run(CENS_VALID_RUN, overwrite = overwrite)
  compare_cens_validation()
  invisible(fit)
}

extract_post_median <- function(run, label) {
  if (is.null(run$op$data)) stop(label, " has no op$data.", call. = FALSE)
  p <- run$op$data
  needed <- c("id", "time", "outeq", "obs", "pred", "icen", "pred.type", "cens", "wd")
  missing <- setdiff(needed, names(p))
  if (length(missing)) {
    stop(label, " op$data missing column(s): ", paste(missing, collapse = ", "), call. = FALSE)
  }

  z <- p %>%
    dplyr::filter(
      tolower(as.character(icen)) == "median",
      tolower(as.character(pred.type)) == "post",
      outeq %in% c(1, 2)
    ) %>%
    dplyr::transmute(
      id = as.numeric(id),
      time = as.numeric(time),
      outeq = as.numeric(outeq),
      obs = as.numeric(obs),
      pred = as.numeric(pred),
      cens = tolower(as.character(cens)),
      iwres = as.numeric(wd)
    )

  key <- paste(z$id, sprintf("%.10f", z$time), z$outeq, sep = "|")
  if (anyDuplicated(key)) {
    stop(label, " posterior median output is not unique by id/time/outeq.", call. = FALSE)
  }
  z
}

compare_cens_validation <- function() {
  assert_valid_packages()
  run22 <- PM_load(CENS_COMPARE_RUN, path = PATHS$runs)
  run24 <- PM_load(CENS_VALID_RUN, path = PATHS$runs)

  a <- extract_post_median(run22, "Run 22") %>%
    dplyr::rename(pred22 = pred, iwres22 = iwres, obs22 = obs, cens22 = cens)
  b <- extract_post_median(run24, "Run 24") %>%
    dplyr::rename(pred24 = pred, iwres24 = iwres, obs24 = obs, cens24 = cens)

  paired <- dplyr::full_join(a, b, by = c("id", "time", "outeq"))
  if (nrow(paired) != nrow(a) || nrow(paired) != nrow(b)) {
    stop("Run 22 and Run 24 posterior rows are not the same validation observations.", call. = FALSE)
  }
  if (any(abs(paired$obs22 - paired$obs24) > 1e-8, na.rm = TRUE)) {
    stop("Observed values differ between Run 22 and Run 24.", call. = FALSE)
  }
  if (any(paired$cens22 != paired$cens24, na.rm = TRUE)) {
    stop("Censor states differ between Run 22 and Run 24.", call. = FALSE)
  }

  paired <- paired %>%
    dplyr::mutate(
      compartment = dplyr::if_else(outeq == 1, "Plasma", "ELF"),
      obs = obs22,
      cens = cens22,
      residual22 = obs - pred22,
      residual24 = obs - pred24,
      rpe22 = dplyr::if_else(is.finite(obs) & obs != 0, 100 * (pred22 - obs) / obs, NA_real_),
      rpe24 = dplyr::if_else(is.finite(obs) & obs != 0, 100 * (pred24 - obs) / obs, NA_real_),
      # Symmetric relative error: e = 200*(pred-obs)/(|pred|+|obs|).
      # Bounded in [-200, 200]; well-defined when |pred|+|obs| > 0.
      sr_e22 = dplyr::if_else(
        is.finite(obs) & is.finite(pred22) & (abs(pred22) + abs(obs)) > 0,
        200 * (pred22 - obs) / (abs(pred22) + abs(obs)), NA_real_
      ),
      sr_e24 = dplyr::if_else(
        is.finite(obs) & is.finite(pred24) & (abs(pred24) + abs(obs)) > 0,
        200 * (pred24 - obs) / (abs(pred24) + abs(obs)), NA_real_
      )
    )

  # All metrics exclude censored observations (MDV rows are already absent from
  # op$data; cens=="none" excludes BLOQ/ALOQ censored rows).
  unc <- paired %>% dplyr::filter(cens == "none")

  summary <- unc %>%
    dplyr::group_by(outeq, compartment) %>%
    dplyr::summarise(
      n = dplyr::n(),
      bias_run22 = mean(residual22),
      rmse_run22 = sqrt(mean(residual22^2)),
      bias_run24 = mean(residual24),
      rmse_run24 = sqrt(mean(residual24^2)),
      delta_rmse_run24_minus_run22 = rmse_run24 - rmse_run22,
      srMPE_run22  = mean(sr_e22[is.finite(sr_e22)]),
      srMAPE_run22 = mean(abs(sr_e22[is.finite(sr_e22)])),
      srRMSE_run22 = sqrt(mean(sr_e22[is.finite(sr_e22)]^2)),
      srMPE_run24  = mean(sr_e24[is.finite(sr_e24)]),
      srMAPE_run24 = mean(abs(sr_e24[is.finite(sr_e24)])),
      srRMSE_run24 = sqrt(mean(sr_e24[is.finite(sr_e24)]^2)),
      op_slope_22     = stats::coef(stats::lm(obs ~ pred22))[[2]],
      op_intercept_22 = stats::coef(stats::lm(obs ~ pred22))[[1]],
      op_r2_22        = summary(stats::lm(obs ~ pred22))$r.squared,
      op_slope_24     = stats::coef(stats::lm(obs ~ pred24))[[2]],
      op_intercept_24 = stats::coef(stats::lm(obs ~ pred24))[[1]],
      op_r2_24        = summary(stats::lm(obs ~ pred24))$r.squared,
      mean_iwres_run22 = mean(iwres22),
      mean_iwres_run24 = mean(iwres24),
      f20_run22 = 100 * mean(abs(rpe22[is.finite(rpe22)]) < 20),
      f20_run24 = 100 * mean(abs(rpe24[is.finite(rpe24)]) < 20),
      f30_run22 = 100 * mean(abs(rpe22[is.finite(rpe22)]) < 30),
      f30_run24 = 100 * mean(abs(rpe24[is.finite(rpe24)]) < 30),
      .groups = "drop"
    )

  dir.create(CENS_VALID_DIR, recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(paired, CENS_PAIR_FILE, na = "")
  readr::write_csv(summary, CENS_SUMMARY_FILE, na = "")

  cat("\nRun 22 vs Run 24 Bayesian validation comparison\n")
  print(summary, n = Inf)
  cat("  paired data: ", CENS_PAIR_FILE, "\n", sep = "")
  cat("  summary:     ", CENS_SUMMARY_FILE, "\n", sep = "")
  invisible(list(data = paired, summary = summary))
}

load_cens_validation_run <- function() {
  load_packages()
  PM_load(CENS_VALID_RUN, path = PATHS$runs)
}

run_cens_valid_cli <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  command <- if (length(args)) tolower(args[[1L]]) else "check"
  overwrite <- "--overwrite" %in% args

  if (command == "check") check_cens_validation()
  else if (command == "fit") fit_cens_validation(overwrite = overwrite)
  else if (command == "compare") compare_cens_validation()
  else stop("Usage: Cens_Valid.R [check | fit --overwrite | compare]", call. = FALSE)
}

if (sys.nframe() == 0L) run_cens_valid_cli()
