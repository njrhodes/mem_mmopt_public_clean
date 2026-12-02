# =============================================================================
# MEM_mmopt_public :: Tables (sole owner of tables; no fitting/optimization)
# VERSION 1.0.0
#
# Reads generated results only:
#   - Pmetrics/generated/mmopt/mmopt_global_run{21,23,25}.csv   (MMopt.R)
#   - native op$data of validation runs 22/24/26 via Valid.R validation_metrics()
#   - Pmetrics/generated/validation_opt_run*_*/valid_occasion_error_{summary,tests}.csv (Valid_opt.R errors)
#   - Pmetrics/generated/run15/run15_vs_run21_summary.csv (Valid_opt.R compare15)
#   - Pmetrics/generated/simulation/run*/stingray_*.csv (SIM.R)
# Writes CSV tables to Pmetrics/generated/tables/.
#
# CLI: Rscript --vanilla Pmetrics/Rscript/Tables.R [all | models | mmopt | validation | timing | stingray
#                                                  | cohort | occasion | forecast | inside | sens | noise | manuscript]
# =============================================================================

source("Pmetrics/Rscript/Valid.R")   # validation_metrics(); sourcing computes nothing

TABLES_VERSION <- "1.4.1"
TABLES_DIR <- file.path(PATHS$generated, "tables")
MMOPT_RESULT_PATTERN <- file.path(PATHS$generated, "mmopt", "mmopt_global_run%d.csv")
TABLE_POP_RUNS <- c(21L, 23L, 25L)        # NPAG fits (model comparison table)
TABLE_MMOPT_MAIN <- 1500L                 # primary model: published Run 15 (as Run 1500)
TABLE_MMOPT_SENS <- c(21L, 23L, 25L)      # sensitivity: translation, censoring, structure
TABLE_VAL_RUNS <- c(22L, 24L, 26L)
WINDOW <- c(8, 24)
NEAR_COINCIDENT_H <- 0.5

fmt_h <- function(x) ifelse(is.na(x), "", sub("\\.0$", "", sprintf("%.1f", x)))
boundary_flag <- function(t) {
  ifelse(is.na(t), "", ifelse(abs(t - WINDOW[1]) < 0.06, "B8",
                       ifelse(abs(t - WINDOW[2]) < 0.06, "B24", "")))
}

read_mmopt <- function(run) {
  f <- sprintf(MMOPT_RESULT_PATTERN, run)
  if (!file.exists(f)) return(NULL)
  x <- utils::read.csv(f, stringsAsFactors = FALSE)
  if (nrow(x) != 48L) stop(f, ": expected 48 rows, found ", nrow(x), call. = FALSE)
  x
}

# One row per scenario x compartment: 1-sample and 2-sample designs side by side.
wide_mmopt <- function(x) {
  one <- x[x$nsamp == 1, c("scenario", "crcl", "nmh_band", "intensity", "strategy", "regimen",
                           "compartment", "sample1", "bayes_risk")]
  names(one)[names(one) %in% c("sample1", "bayes_risk")] <- c("t1", "risk_1sample")
  two <- x[x$nsamp == 2, c("scenario", "compartment", "sample1", "sample2", "bayes_risk")]
  names(two) <- c("scenario", "compartment", "t2a", "t2b", "risk_2sample")
  w <- merge(one, two, by = c("scenario", "compartment"))
  w$near_coincident <- (w$t2b - w$t2a) < NEAR_COINCIDENT_H
  w$one_sample_h <- paste0(fmt_h(w$t1), ifelse(boundary_flag(w$t1) == "", "", paste0(" (", boundary_flag(w$t1), ")")))
  w$two_sample_h <- paste0(fmt_h(w$t2a), ", ", fmt_h(w$t2b), ifelse(w$near_coincident, " \u2020", ""))
  w[order(-w$crcl, w$intensity != "standard", w$strategy != "EI",
          w$compartment != "plasma"), , drop = FALSE]
}

build_mmopt_tables <- function() {
  m0 <- TABLE_MMOPT_MAIN
  r0 <- read_mmopt(m0)
  if (is.null(r0)) stop("Run ", m0, " MMopt results missing: run `mmopt global --run=", m0, "`", call. = FALSE)
  dir.create(TABLES_DIR, recursive = TRUE, showWarnings = FALSE)

  main <- wide_mmopt(r0)
  out <- main[, c("crcl", "nmh_band", "intensity", "strategy", "regimen", "compartment",
                  "one_sample_h", "risk_1sample", "two_sample_h", "risk_2sample")]
  names(out) <- c("CrCl (mL/min)", "NMH CrCl band", "Intensity", "Strategy", "Regimen",
                  "Compartment", "1-sample optimal time (h)", "Bayes risk (1)",
                  "2-sample optimal times (h)", "Bayes risk (2)")
  f0 <- sprintf("Table_mmopt_main_run%d.csv", m0)
  utils::write.csv(out, file.path(TABLES_DIR, f0), row.names = FALSE)
  cat(f0, ": ", nrow(out), " rows (B8/B24 = window boundary; \u2020 = 2-sample spacing < ",
      NEAR_COINCIDENT_H, " h)\n", sep = "")

  s0 <- paste0("_", m0)
  for (run in TABLE_MMOPT_SENS) {
    rx <- read_mmopt(run)
    if (is.null(rx)) { cat("  Run ", run, " MMopt results absent; sensitivity table skipped.\n", sep = ""); next }
    a <- wide_mmopt(r0); b <- wide_mmopt(rx)
    keep <- c("scenario", "compartment", "t1", "t2a", "t2b", "risk_1sample", "risk_2sample", "near_coincident")
    m <- merge(a[, c("scenario", "crcl", "intensity", "strategy", "compartment", keep[-(1:2)])],
               b[, keep], by = c("scenario", "compartment"), suffixes = c(s0, paste0("_", run)))
    m[[paste0("delta_1sample_h_", run, "_minus", s0)]] <- m[[paste0("t1_", run)]] - m[[paste0("t1", s0)]]
    m[[paste0("delta_2sample_first_h_", run, "_minus", s0)]] <- m[[paste0("t2a_", run)]] - m[[paste0("t2a", s0)]]
    m[[paste0("delta_2sample_second_h_", run, "_minus", s0)]] <- m[[paste0("t2b_", run)]] - m[[paste0("t2b", s0)]]
    m <- m[order(-m$crcl, m$intensity != "standard", m$strategy != "EI", m$compartment != "plasma"), ]
    f <- file.path(TABLES_DIR, sprintf("Table_mmopt_sensitivity_run%d_vs_run%d.csv", run, m0))
    utils::write.csv(m, f, row.names = FALSE)
    cat(basename(f), ": ", nrow(m), " rows\n", sep = "")
  }
  invisible(main)
}

build_validation_table <- function() {
  present <- TABLE_VAL_RUNS[dir.exists(file.path(PATHS$runs, TABLE_VAL_RUNS))]
  if (!length(present)) stop("No validation runs (22/24/26) found.", call. = FALSE)
  tab <- do.call(rbind, lapply(present, function(r) as.data.frame(validation_metrics(r))))
  dir.create(TABLES_DIR, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(TABLES_DIR, "Table_validation_metrics.csv")
  utils::write.csv(tab, f, row.names = FALSE)
  cat(basename(f), " (runs ", paste(present, collapse = ", "), "):\n", sep = "")
  print(tab[, c("run", "compartment", "n", "bias", "rmse", "srMAPE", "op_r2", "mean_iwres", "f20", "f30")],
        row.names = FALSE, digits = 4)
  invisible(tab)
}

# Timing / error tables: copies of the files Valid_opt.R already wrote (no
# new computation). One row set per pair; Run 15 vs Run 21 if present.
build_timing_table <- function() {
  dirs <- list.files(PATHS$generated, pattern = "^validation_opt_run[0-9]+_[0-9]+$", full.names = TRUE)
  read_all <- function(name) {
    f <- file.path(dirs, name); f <- f[file.exists(f)]
    if (!length(f)) return(NULL)
    do.call(rbind, lapply(f, utils::read.csv, stringsAsFactors = FALSE, check.names = FALSE))
  }
  summ <- read_all("valid_occasion_error_summary.csv")
  tests <- read_all("valid_occasion_error_tests.csv")
  if (is.null(summ) || is.null(tests)) {
    stop("No valid_occasion_error_*.csv; run `valid-opt errors --pair=...` first.", call. = FALSE)
  }
  dir.create(TABLES_DIR, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(summ, file.path(TABLES_DIR, "Table_timing_error_summary.csv"), row.names = FALSE)
  utils::write.csv(tests, file.path(TABLES_DIR, "Table_timing_error_tests.csv"), row.names = FALSE)
  cat("Table_timing_error_summary.csv / Table_timing_error_tests.csv (pairs ",
      paste(unique(tests$pair), collapse = ", "), ")\n", sep = "")
  print(tests[, c("pair", "endpoint", "compartment", "n_optimal", "n_nonoptimal",
                  "srMAPE_diff", "srMAPE_diff_lo", "srMAPE_diff_hi")], row.names = FALSE, digits = 3)
  f15 <- file.path(PATHS$generated, "run15", "run15_vs_run21_summary.csv")
  if (file.exists(f15)) {
    r15 <- utils::read.csv(f15, stringsAsFactors = FALSE)
    utils::write.csv(r15, file.path(TABLES_DIR, "Table_run15_vs_run21.csv"), row.names = FALSE)
    cat("Table_run15_vs_run21.csv\n")
    print(r15, row.names = FALSE, digits = 3)
  }
  invisible(list(summary = summ, tests = tests))
}

# Population model comparison (Runs 21, 23, 25) from native PM_load objects.
# Likelihoods are comparable only between runs fitted to the same data and
# censoring specification (21 vs 25); Run 23 changes 17 ELF observations.
build_model_table <- function() {
  runs <- TABLE_POP_RUNS[dir.exists(file.path(PATHS$runs, TABLE_POP_RUNS))]
  if (!length(runs)) stop("No population runs found.", call. = FALSE)
  rows <- list(); pars <- list()
  for (r in runs) {
    res <- PM_load(r, path = PATHS$runs)
    obj <- tryCatch(res$cycle$objective, error = function(e) NULL)
    if (is.null(obj)) obj <- tryCatch(res$cycle$data$objective, error = function(e) NULL)
    if (is.null(obj)) stop("Run ", r, ": no cycle objective in PM_load result.", call. = FALSE)
    obj <- as.data.frame(obj)
    nm <- tolower(names(obj))
    col <- function(x) { j <- which(nm == x); if (length(j) != 1L) stop("Run ", r, ": objective lacks ", x, call. = FALSE); obj[[j]] }
    last <- nrow(obj)
    cyc <- utils::read.csv(file.path(PATHS$runs, r, "outputs", "cycles.csv"), check.names = FALSE)
    pp <- as.data.frame(res$final$popPoints); names(pp) <- tolower(names(pp))
    w <- pp$prob / sum(pp$prob); p_names <- setdiff(names(pp), "prob")
    g <- read_final_gamma(r)
    rows[[length(rows) + 1L]] <- data.frame(
      run = r, structure = if (r == 25L) "3cmt" else "2cmt",
      data = if (r == 23L) "Run 21 data + 17 ELF rows censored" else "Run 21 data",
      cycles = col("cycle")[last], converged = as.character(cyc$converged[nrow(cyc)]),
      neg2ll = col("neg2ll")[last], aic = col("aic")[last], bic = col("bic")[last],
      n_parameters = length(p_names), n_support = nrow(pp),
      gamma_plasma = g[["1"]], gamma_elf = g[["2"]])
    pars[[length(pars) + 1L]] <- data.frame(run = r, parameter = p_names,
      weighted_mean = vapply(p_names, function(v) sum(w * pp[[v]]), numeric(1)),
      weighted_sd = vapply(p_names, function(v) sqrt(sum(w * (pp[[v]] - sum(w * pp[[v]]))^2)), numeric(1)),
      row.names = NULL)
  }
  tab <- do.call(rbind, rows); par_tab <- do.call(rbind, pars)
  if (all(c(21L, 25L) %in% tab$run)) {
    d <- tab[tab$run == 25L, c("neg2ll", "aic", "bic")] - tab[tab$run == 21L, c("neg2ll", "aic", "bic")]
    cat(sprintf("Run 25 - Run 21 (same data): d(-2LL) = %.3f, dAIC = %.3f, dBIC = %.3f\n", d$neg2ll, d$aic, d$bic))
  }
  dir.create(TABLES_DIR, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(tab, file.path(TABLES_DIR, "Table_model_comparison.csv"), row.names = FALSE)
  utils::write.csv(par_tab, file.path(TABLES_DIR, "Table_model_parameters.csv"), row.names = FALSE)
  print(tab, row.names = FALSE, digits = 6)
  cat("Note: likelihoods comparable only for runs on the same data (21 vs 25).\n")
  invisible(list(models = tab, parameters = par_tab))
}

# -----------------------------------------------------------------------------
# Stingray by occasion (single definition; Figures.R uses it). Reads SIM.R
# outputs only. Panels: a-c plasma, occasions 1-3; d ELF, occasion 1 only
# (ELF in later occasions is too sparse to draw; still in the coverage table).
# Figure distribution = native PM_sim draws without assay error ("no_error",
# as in the FEP script), pooled over the panel's observations. Coverage shown
# on the figure = per-observation 95% PI WITH assay error (SIM.R primary):
# each observation against its own subject's simulated distribution.
# -----------------------------------------------------------------------------
STINGRAY_MODELS <- c("15", "21", "23", "25")
STINGRAY_LABELS <- c(`21` = "Run 21", `23` = "Run 23", `25` = "Run 25", `15` = "Run 15")
STINGRAY_PANELS <- data.frame(
  panel = c("a", "b", "c", "d"),
  compartment = c("plasma", "plasma", "plasma", "ELF"),
  occasion = c(1L, 2L, 3L, 1L),
  title = c("a  Plasma, occasion 1", "b  Plasma, occasion 2", "c  Plasma, occasion 3",
            "d  ELF, occasion 1 only"),
  stringsAsFactors = FALSE)

stingray_files <- function(model) {
  d <- file.path(PATHS$generated, "simulation", paste0("run", model))
  c(draws = file.path(d, "stingray_draws.csv"), intervals = file.path(d, "stingray_intervals.csv"),
    coverage = file.path(d, "stingray_coverage.csv"))
}

stingray_panel_data <- function(model) {
  f <- stingray_files(model)
  if (!all(file.exists(f))) return(NULL)
  iv <- utils::read.csv(f[["intervals"]], stringsAsFactors = FALSE)
  if (!all(c("occasion", "post_pred") %in% names(iv))) {
    stop("Run ", model, ": ", f[["intervals"]], " predates the occasion design; rerun `sim run --run=",
         model, " --overwrite`.", call. = FALSE)
  }
  iv <- merge(iv, STINGRAY_PANELS, by = c("compartment", "occasion"))
  draws <- utils::read.csv(f[["draws"]], stringsAsFactors = FALSE)
  draws <- draws[draws$type == "no_error", c("id", "obs_time", "outeq", "conc")]
  if (any(!is.finite(draws$conc))) {
    stop("Run ", model, ": ", sum(!is.finite(draws$conc)), " non-finite native PM_sim concentrations.", call. = FALSE)
  }
  draws <- merge(draws, iv[, c("id", "obs_time", "outeq", "panel", "title")], by = c("id", "obs_time", "outeq"))
  panels <- do.call(rbind, lapply(split(iv, iv$panel), function(d) {
    data.frame(model = model, panel = d$panel[1], title = d$title[1], n_obs = nrow(d),
               n_subjects = length(unique(d$id)), covered_err = sum(d$covered_err),
               pct_err = 100 * sum(d$covered_err) / nrow(d), covered = sum(d$covered), pct = 100 * sum(d$covered) / nrow(d),
               n_draws_le0 = sum(draws$conc[draws$panel == d$panel[1]] <= 0))
  }))
  list(intervals = iv, draws = draws, panels = panels)
}

build_stingray_table <- function() {
  required_coverage <- c("model", "compartment", "occasion", "n", "n_subjects",
                         "covered", "pct", "covered_err", "pct_err")
  required_intervals <- c("model", "id", "obs_time", "compartment", "occasion",
                          "out", "post_pred", "post_run", "pi_err_lo", "pi_err_hi",
                          "covered_err", "pi_lo", "pi_hi", "covered", "n_draws")
  coverage_rows <- list()
  observation_rows <- list()
  for (model in STINGRAY_MODELS) {
    f <- stingray_files(model)
    if (!any(file.exists(f))) {
      cat("  Run ", model, ": no simulation output; skipped.\n", sep = "")
      next
    }
    if (!all(file.exists(f))) {
      cat("  Run ", model, ": incomplete simulation output; skipped (rerun sim run --run=",
          model, " --overwrite).\n", sep = "")
      next
    }
    cov <- utils::read.csv(f[["coverage"]], stringsAsFactors = FALSE)
    iv <- utils::read.csv(f[["intervals"]], stringsAsFactors = FALSE)
    missing_cov <- setdiff(required_coverage, names(cov))
    missing_iv <- setdiff(required_intervals, names(iv))
    if (length(missing_cov) || length(missing_iv)) {
      cat("  Run ", model, ": old/incompatible occasion output; skipped. ",
          "Rerun `bash mem.sh sim run --run=", model, " --overwrite`.\n", sep = "")
      next
    }
    if (!nrow(cov) || !nrow(iv) || any(!is.finite(cov$pct)) ||
        any(!is.finite(cov$pct_err)) || any(cov$pct < 0 | cov$pct > 100) ||
        any(cov$pct_err < 0 | cov$pct_err > 100)) {
      stop("Run ", model, ": empty or invalid stingray results; rerun simulation.", call. = FALSE)
    }
    cov <- cov[, required_coverage, drop = FALSE]
    iv <- iv[, required_intervals, drop = FALSE]
    coverage_rows[[model]] <- cov
    observation_rows[[model]] <- iv
  }
  if (!length(coverage_rows)) {
    stop("No compatible occasion SIM outputs; run `bash mem.sh sim run --run=21 --overwrite` first.",
         call. = FALSE)
  }
  tab <- do.call(rbind, coverage_rows)
  tab$label <- unname(STINGRAY_LABELS[as.character(tab$model)])
  obs <- do.call(rbind, observation_rows)
  obs <- obs[order(match(as.character(obs$model), STINGRAY_MODELS),
                   obs$compartment, obs$occasion, obs$id, obs$obs_time), , drop = FALSE]
  dir.create(TABLES_DIR, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(tab, file.path(TABLES_DIR, "Table_stingray_coverage.csv"), row.names = FALSE)
  utils::write.csv(obs, file.path(TABLES_DIR, "Table_stingray_observations.csv"), row.names = FALSE)
  cat("Table_stingray_observations.csv: ", nrow(obs),
      " observation rows (per-observation 95% PI and coverage)\n", sep = "")
  cat("Table_stingray_coverage.csv (all eligible occasions, including ELF occasion 2; 95% PI, pct_err includes assay error)\n")
  print(tab[, c("label", "compartment", "occasion", "n", "n_subjects", "pct", "pct_err")],
        row.names = FALSE, digits = 4)
  invisible(tab)
}

# =============================================================================
# Manuscript tables (2026-11-05). Read-only: existing fits and error files.
#   cohort   R1  training (Run 15 data, as fitted in Run 1500) vs holdout
#                (subjects scored in occasions 1-3) baseline covariates
#   occasion R4  rMPE / rMAPE by occasion 1-3, population (prior) and
#                individual (posterior) predictions, plasma and ELF (Run 15xx)
#   forecast R5  plasma-conditioned forecasts (Valid.R Decision 15): what was
#                used for the individual prediction -> what was predicted;
#                individual vs population prediction on the same concentrations
#   sens     S2  Runs 1500/21/23/25: method, parameters, -2LL/AIC in training,
#                holdout rMPE / rMAPE by endpoint
# rMPE = mean(sr_e), rMAPE = mean(|sr_e|), sr_e = 200 (pred - obs)/(|pred| + |obs|);
# 95% CI from a subject-cluster bootstrap (2000 draws, seed 1234).
# =============================================================================
MS_PAIRS <- c(`1500` = "validation_opt_run1500_15", `21` = "validation_opt_run21_22",
              `23` = "validation_opt_run23_24", `25` = "validation_opt_run25_26")
MS_BOOT_R <- 2000L
MS_CYCLES0_RUNS <- 1500L   # runs fitted with cycles = 0 (NPMAP)
MS_MIN_N <- 3L        # cells with fewer samples are omitted (footnoted)
MS_COV_LABELS <- c(age = "Age (y)", wt = "Weight (kg)", ht = "Height (cm)", bsa = "BSA (m2)",
                   scr = "Serum creatinine (mg/dL)", crcl = "CrCl (mL/min)")
MS_ENDPOINTS <- c(in_sample = "Same occasion (in sample)",
                  fwd_plasma1 = "Within occasion 1: first plasma -> later plasma",
                  fwd_plasma2 = "Within occasion 1: first two plasma -> later plasma",
                  plasma_to_elf = "Occasion 1: plasma -> ELF",
                  occ1_to_occ2 = "Occasion 1 plasma -> occasion 2 plasma")
# Table 3: concentrations used for the individual prediction, and those predicted.
MS_FORECASTS <- data.frame(
  endpoint = c("fwd_plasma1", "fwd_plasma2", "plasma_to_elf", "occ1_to_occ2"),
  used = c("First occasion-1 plasma concentration", "First two occasion-1 plasma concentrations",
           "All occasion-1 plasma concentrations", "All occasion-1 plasma concentrations"),
  predicted = c("Later occasion-1 plasma concentrations", "Later occasion-1 plasma concentrations",
                "Occasion-1 ELF concentrations", "Occasion-2 plasma concentrations"),
  stringsAsFactors = FALSE)

ms_errors <- function(pop = "1500") {
  f <- file.path(PATHS$generated, MS_PAIRS[[pop]], "valid_occasion_errors.csv")
  if (!file.exists(f)) stop("Missing ", f, "; run `valid-opt errors --pair=...`.", call. = FALSE)
  e <- utils::read.csv(f, stringsAsFactors = FALSE)
  need <- c("id", "outeq", "compartment", "obs_time", "out", "occasion", "endpoint", "fit_run", "pred", "sr_e")
  miss <- setdiff(need, names(e))
  if (length(miss)) stop(f, " lacks: ", paste(miss, collapse = ", "), call. = FALSE)
  e
}

ms_sr <- function(pred, obs) 200 * (pred - obs) / (abs(pred) + abs(obs))

ms_boot <- function(id, v, stat) {
  idx <- split(seq_along(v), id)
  if (length(idx) < 2L) return(c(NA_real_, NA_real_))
  set.seed(1234L)
  s <- replicate(MS_BOOT_R, stat(v[unlist(idx[sample.int(length(idx), replace = TRUE)], use.names = FALSE)]))
  as.numeric(stats::quantile(s, c(0.025, 0.975), na.rm = TRUE))
}

ms_metrics <- function(id, sr) {
  a <- ms_boot(id, sr, mean); b <- ms_boot(id, abs(sr), mean)
  data.frame(n = length(sr), subjects = length(unique(id)),
             rMPE = mean(sr), rMPE_lo = a[1], rMPE_hi = a[2],
             rMAPE = mean(abs(sr)), rMAPE_lo = b[1], rMAPE_hi = b[2])
}

# Population median prediction at each scored sample (pred.type "pop"), from the
# cycles = 0 fit that contains it. pred.type "pop" is the prediction from that
# run's own prior distribution: support points are shared across fits, but the
# probabilities are re-estimated on each fit's data (NPMAP), so population
# predictions differ between fits (e.g. Runs 1502 vs 1531 at the same occasion-2
# concentrations). Tables 2 and 3 therefore take each concentration's population
# prediction from its occasion fit (1501-1503).
ms_pop_pred <- function(d, run) {
  op <- as.data.frame(PM_load(run, path = PATHS$runs)$op$data)
  op <- op[tolower(as.character(op$icen)) == "median" & tolower(as.character(op$pred.type)) == "pop", ]
  op <- data.frame(id = as.numeric(op$id), outeq = as.numeric(op$outeq),
                   ptime = as.numeric(op$time), pop_pred = as.numeric(op$pred))
  m <- merge(d, op, by = c("id", "outeq"))
  m <- m[abs(m$ptime - m$obs_time) < 1e-6, , drop = FALSE]
  m <- m[!duplicated(m[c("id", "outeq", "obs_time", "cond_time")]), , drop = FALSE]
  if (nrow(m) != nrow(d)) stop("Run ", run, ": ", nrow(d) - nrow(m), " sample(s) without a population prediction.", call. = FALSE)
  m$ptime <- NULL
  m
}

ms_write <- function(tab, name) {
  dir.create(TABLES_DIR, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(tab, file.path(TABLES_DIR, name), row.names = FALSE, na = "")
  cat("\n", name, "\n", sep = ""); print(tab, row.names = FALSE, digits = 3)
}

build_occasion_table <- function() {
  e <- ms_errors("1500")
  e$cond_time[is.na(e$cond_time)] <- e$obs_time[is.na(e$cond_time)]
  s <- e[e$endpoint == "in_sample", , drop = FALSE]
  rows <- list()
  for (k in sort(unique(s$occasion))) {
    d <- ms_pop_pred(s[s$occasion == k, , drop = FALSE], occasion_run(15L, k))
    for (cm in c("plasma", "ELF")) {
      z <- d[d$compartment == cm, , drop = FALSE]
      if (nrow(z) < MS_MIN_N) { if (nrow(z)) cat("Omitted (n < ", MS_MIN_N, "): occasion ", k, " ", cm, ", n = ", nrow(z), "\n", sep = ""); next }
      rows[[length(rows) + 1L]] <- cbind(data.frame(occasion = k, compartment = cm, prediction = "Population (prior)"),
                                         ms_metrics(z$id, ms_sr(z$pop_pred, z$out)))
      rows[[length(rows) + 1L]] <- cbind(data.frame(occasion = k, compartment = cm, prediction = "Individual (posterior)"),
                                         ms_metrics(z$id, z$sr_e))
    }
  }
  tab <- do.call(rbind, rows)
  tab$note <- ""
  tab$note[1] <- paste0("rMPE = mean sr_e, rMAPE = mean |sr_e|, sr_e = 200(pred - obs)/(|pred| + |obs|); 95% CI subject-cluster bootstrap. ",
                        "Population = prior-only prediction; individual = posterior from the same occasion's levels (in sample). Cells with n < ", MS_MIN_N, " omitted.")
  ms_write(tab, "Table_R4_occasion_errors.csv")
}

build_forecast_table <- function() {
  e <- ms_errors("1500")
  e$cond_time[is.na(e$cond_time)] <- e$obs_time[is.na(e$cond_time)]
  f0 <- e[e$endpoint %in% MS_FORECASTS$endpoint, , drop = FALSE]
  # Population prediction of each concentration: the occasion fit that contains it
  # (prior only; the same values as Table 2).
  f <- do.call(rbind, lapply(sort(unique(f0$occasion)), function(k)
    ms_pop_pred(f0[f0$occasion == k, , drop = FALSE], occasion_run(15L, k))))
  if (nrow(f) != nrow(f0)) stop("Forecast rows lost when attaching population predictions.", call. = FALSE)
  rows <- list()
  for (i in seq_len(nrow(MS_FORECASTS))) {
    ep <- MS_FORECASTS$endpoint[i]
    z <- f[f$endpoint == ep, , drop = FALSE]
    if (length(unique(z$compartment)) > 1L) stop(ep, ": mixed matrices among predicted concentrations.", call. = FALSE)
    if (nrow(z) < MS_MIN_N) { cat("Omitted (n < ", MS_MIN_N, "): ", ep, ", n = ", nrow(z), "\n", sep = ""); next }
    head <- data.frame(forecast = MS_ENDPOINTS[[ep]], used_for_individual = MS_FORECASTS$used[i],
                       predicted = MS_FORECASTS$predicted[i], fit_run = unique(z$fit_run), compartment = z$compartment[1])
    rows[[length(rows) + 1L]] <- cbind(head, prediction = "Population (prior)", ms_metrics(z$id, ms_sr(z$pop_pred, z$out)))
    rows[[length(rows) + 1L]] <- cbind(head, prediction = "Individual (posterior)", ms_metrics(z$id, z$sr_e))
  }
  tab <- do.call(rbind, rows)
  tab$note <- ""
  tab$note[1] <- paste0("Individual = posterior from the plasma concentrations in used_for_individual only (ELF never used); ",
                        "within occasion 1 only concentrations drawn after them are predicted. Population = prior-only prediction ",
                        "of the same concentrations. Cells with n < ", MS_MIN_N, " omitted.")
  ms_write(tab, "Table_R5_sequential_forecast.csv")
}

ms_cov_summary <- function(sd, ids, label) {
  sd <- as.data.frame(sd); names(sd) <- tolower(names(sd))
  sd <- sd[sd$id %in% ids, , drop = FALSE]
  base <- sd[!duplicated(sd$id), , drop = FALSE]     # first record per subject
  obs <- sd[sd$evid == 0 & !is.na(sd$out) & sd$out != -99, , drop = FALSE]
  q <- function(v) { v <- as.numeric(v); v <- v[is.finite(v)]
    if (!length(v)) return("not recorded")
    sprintf("%.1f (%.1f-%.1f) [%.1f-%.1f]", stats::median(v), stats::quantile(v, 0.25), stats::quantile(v, 0.75), min(v), max(v)) }
  ever <- function(v) { if (is.null(sd[[v]])) return("not recorded")
    k <- sum(tapply(as.numeric(sd[[v]]) > 0, sd$id, any), na.rm = TRUE)
    sprintf("%d (%.0f%%)", k, 100 * k / length(unique(sd$id))) }
  cont <- intersect(c("age", "wt", "ht", "bsa", "scr", "crcl"), names(base))
  out <- data.frame(item = c("Subjects", "Plasma levels", "ELF levels"),
                    value = c(length(unique(sd$id)), sum(obs$outeq == 1), sum(obs$outeq == 2)),
                    stringsAsFactors = FALSE)
  out <- rbind(out,
    data.frame(item = paste0(MS_COV_LABELS[cont], ", median (IQR) [range]"), value = vapply(cont, function(v) q(base[[v]]), "")),
    data.frame(item = "Male, n (%)", value = if (is.null(base$male)) "not recorded" else
      sprintf("%d (%.0f%%)", sum(base$male == 1, na.rm = TRUE), 100 * mean(base$male == 1, na.rm = TRUE))),
    data.frame(item = c("ECMO, n (%)", "Intermittent HD, n (%)", "CRRT, n (%)"), value = vapply(c("ecmo", "hd", "crrt"), ever, "")))
  names(out)[2] <- label
  rownames(out) <- NULL
  out
}

build_cohort_table <- function() {
  tr <- PM_load(RUN15_REPRO_RUN, path = PATHS$runs)$data$standard_data
  e <- ms_errors("1500")
  v_ids <- unique(e$id[e$endpoint == "in_sample"])
  va <- PM_load(occasion_run(15L, 1L), path = PATHS$runs)$data$standard_data
  a <- ms_cov_summary(tr, unique(tr$id), "Training (Run 15 data)")
  b <- ms_cov_summary(va, v_ids, "Holdout (scored, occasions 1-3)")
  b[b$item == "Plasma levels", 2] <- sum(e$endpoint == "in_sample" & e$compartment == "plasma")
  b[b$item == "ELF levels", 2] <- sum(e$endpoint == "in_sample" & e$compartment == "ELF")
  tab <- merge(a, b, by = "item", all = TRUE, sort = FALSE)
  tab <- tab[match(unique(c(a$item, b$item)), tab$item), , drop = FALSE]
  ms_write(tab, "Table_R1_cohort.csv")
  cat("Holdout levels are those scored in occasions 1-3 (uncensored); covariates are each subject's first record;",
      "ECMO/HD/CRRT = any record during the data.\n")
}

ms_neg2ll <- function(run) {
  f <- file.path(PATHS$runs, run, "outputs", "cycles.csv")
  if (!file.exists(f)) return(NA_real_)
  cyc <- utils::read.csv(f, check.names = FALSE)
  j <- grep("^neg2ll$|^-2ll$|^objective$", names(cyc), ignore.case = TRUE)
  if (length(j) != 1L) { message("Run ", run, ": no -2LL column in cycles.csv (", paste(names(cyc), collapse = ", "), ")"); return(NA_real_) }
  v <- as.numeric(cyc[nrow(cyc), j])
  # pmcore 0.28 NPMAP (cycles = 0; Run 1500) writes the log-likelihood in the
  # neg2ll column (npmap.rs), NPAG writes -2LL (npag.rs). Convert to -2LL.
  if (as.integer(run) %in% MS_CYCLES0_RUNS) v <- -2 * v
  v
}

ms_aic <- function(run) {
  res <- tryCatch(PM_load(run, path = PATHS$runs), error = function(e) NULL)
  obj <- tryCatch(as.data.frame(res$cycle$objective), error = function(e) NULL)
  if (is.null(obj) || !nrow(obj)) obj <- tryCatch(as.data.frame(res$cycle$data$objective), error = function(e) NULL)
  if (is.null(obj) || !nrow(obj)) return(NA_real_)
  j <- which(tolower(names(obj)) == "aic"); if (length(j) != 1L) return(NA_real_)
  as.numeric(obj[[j]][nrow(obj)])
}

build_sensitivity_model_table <- function() {
  meta <- data.frame(
    run = c(1500L, 21L, 23L, 25L),
    role = c("Primary: published model (Run 15)", "Translation (Pmetrics 3.2.6 refit)", "ELF censoring", "Structure (third compartment)"),
    method = c("Run 15 support points and weights evaluated in Pmetrics 3.2.6, cycles = 0, one shared gamma fixed",
               "NPAG from 5000 Sobol points, 2000 cycles, separate plasma/ELF gammas",
               "As Run 21; 17 low ELF levels censored (below limit) instead of missing",
               "As Run 21 plus K13/K31; start = Run 21 support x Sobol K13/K31"),
    training_data = c("Run 15 data file", "Run 21 data", "Run 21 data + 17 censored ELF rows", "Run 21 data"),
    stringsAsFactors = FALSE)
  rows <- list()
  for (i in seq_len(nrow(meta))) {
    r <- meta$run[i]
    if (!dir.exists(file.path(PATHS$runs, r))) { message("Run ", r, " absent; skipped."); next }
    pp <- as.data.frame(PM_load(r, path = PATHS$runs)$final$popPoints); names(pp) <- tolower(names(pp))
    g <- read_final_gamma(r)
    row <- cbind(meta[i, ], data.frame(n_parameters = ncol(pp) - 1L, n_support = nrow(pp),
                                        gamma_plasma = g[["1"]], gamma_elf = g[["2"]],
                                        neg2ll_training = ms_neg2ll(r), aic_training = ms_aic(r)))
    # Pmetrics reports no AIC for a cycles = 0 run: same convention as NPAG runs,
    # AIC = -2LL + 2 x (number of model parameters).
    if (r %in% MS_CYCLES0_RUNS && !is.finite(row$aic_training)) row$aic_training <- row$neg2ll_training + 2 * row$n_parameters
    e <- tryCatch(ms_errors(as.character(r)), error = function(err) NULL)
    for (ep in names(MS_ENDPOINTS)) for (cm in c("plasma", "ELF")) {
      z <- if (is.null(e)) NULL else e[e$endpoint == ep & e$compartment == cm, , drop = FALSE]
      if (!is.null(z) && nrow(z) < MS_MIN_N) next      # e.g. ELF occasion 1 -> 2 (n = 1): column omitted
      nm <- paste0(cm, "_", ep)
      if (is.null(z) || nrow(z) < 2L) { row[[paste0(nm, "_n")]] <- if (is.null(z)) NA else nrow(z); row[[paste0(nm, "_rMPE")]] <- NA; row[[paste0(nm, "_rMAPE")]] <- NA; next }
      row[[paste0(nm, "_n")]] <- nrow(z)
      row[[paste0(nm, "_rMPE")]] <- mean(z$sr_e)
      row[[paste0(nm, "_rMAPE")]] <- mean(abs(z$sr_e))
    }
    rows[[length(rows) + 1L]] <- row
  }
  tab <- do.call(rbind, rows)
  tab$note <- ""
  tab$note[tab$run == 1500L] <- "Run 15 support and gamma fixed, probabilities re-estimated (cycles = 0); -2LL = -2 x log-likelihood written by NPMAP; AIC = -2LL + 2 x parameters."
  tab$note[tab$run == 23L] <- "-2LL includes censored ELF terms; not comparable with Runs 1500/21/25."
  tab$note[tab$run == 25L] <- "-2LL/AIC comparable with Runs 1500 and 21 (same 126 concentrations)."
  ms_write(tab, "Table_S_sensitivity_models.csv")
  cat("-2LL/AIC comparable between Runs 1500, 21 and 25 (same 126 development concentrations); Run 23 adds censored terms.\n")
}

# Table 4 (investigator, 2026-11-10): plasma-conditioned forecasting only, by the
# timing of the CONDITIONING plasma concentrations (Valid_opt.R): Inside = at least
# one within +/-0.5 h of its cycle's nearest optimal time; Outside = every one
# > 2 h from its nearest optimal time; Between = neither (counted, not compared).
# In-sample errors are in Figure S2; first-two-plasma (no outside forecasts) and
# ELF-conditioned forecasts are not included. Group n, patients, rMPE/rMAPE (95%
# subject-cluster bootstrap CI) from valid_occasion_error_summary.csv; Welch t
# (e, |e|) and F test p-values from valid_occasion_error_tests.csv. No
# outside-minus-inside differences (investigator, 2026-11-10).
TABLE4_ENDPOINTS <- c("fwd_plasma1", "occ1_to_occ2", "plasma_to_elf")
build_inside_table <- function() {
  d <- file.path(PATHS$generated, MS_PAIRS[["1500"]])
  f <- file.path(d, c("valid_occasion_error_tests.csv", "valid_occasion_error_summary.csv"))
  if (!all(file.exists(f))) stop("Missing ", paste(f[!file.exists(f)], collapse = ", "), "; run `valid-opt errors --pair=1500-15`.", call. = FALSE)
  cat("Source: ", f[1], " (", format(file.mtime(f[1]), "%Y-%m-%d %H:%M"), ")\n", sep = "")
  t <- utils::read.csv(f[1], stringsAsFactors = FALSE, check.names = FALSE)
  s <- utils::read.csv(f[2], stringsAsFactors = FALSE, check.names = FALSE)
  if (!"n_between" %in% names(t)) stop(f[1], " predates the Inside/Between/Outside groups; rerun `valid-opt errors --pair=1500-15`.", call. = FALSE)
  t <- t[t$endpoint %in% TABLE4_ENDPOINTS, , drop = FALSE]
  s <- s[s$grouping == "timing" & s$endpoint %in% TABLE4_ENDPOINTS, , drop = FALSE]
  grp <- function(g) {
    z <- s[s$group == g, c("endpoint", "compartment", "n_obs", "n_subjects", "srMPE", "srMPE_lo", "srMPE_hi",
                           "srMAPE", "srMAPE_lo", "srMAPE_hi")]
    names(z)[-(1:2)] <- paste0(c("n", "patients", "rMPE", "rMPE_lo", "rMPE_hi", "rMAPE", "rMAPE_lo", "rMAPE_hi"), "_", tolower(g))
    z
  }
  tab <- merge(merge(t, grp("Inside"), by = c("endpoint", "compartment"), all.x = TRUE),
               grp("Outside"), by = c("endpoint", "compartment"), all.x = TRUE)
  if (nrow(tab) != length(TABLE4_ENDPOINTS)) stop("Table 4: expected ", length(TABLE4_ENDPOINTS), " endpoints, found ", nrow(tab), call. = FALSE)
  if (any(tab$n_optimal != tab$n_inside | tab$n_nonoptimal != tab$n_outside, na.rm = TRUE)) stop("Table 4: tests and summary group sizes disagree.", call. = FALSE)
  tab <- tab[match(TABLE4_ENDPOINTS, tab$endpoint), , drop = FALSE]
  tab$used <- MS_FORECASTS$used[match(tab$endpoint, MS_FORECASTS$endpoint)]
  tab$predicted <- MS_FORECASTS$predicted[match(tab$endpoint, MS_FORECASTS$endpoint)]
  tab$endpoint <- MS_ENDPOINTS[tab$endpoint]
  tab <- tab[c("endpoint", "used", "predicted", "compartment",
               "n_inside", "patients_inside", "rMPE_inside", "rMPE_lo_inside", "rMPE_hi_inside", "rMAPE_inside", "rMAPE_lo_inside", "rMAPE_hi_inside",
               "n_outside", "patients_outside", "rMPE_outside", "rMPE_lo_outside", "rMPE_hi_outside", "rMAPE_outside", "rMAPE_lo_outside", "rMAPE_hi_outside",
               "srMPE_welch_p", "srMAPE_welch_p", "var_F_p")]
  names(tab) <- sub("^srMPE", "rMPE", sub("^srMAPE", "rMAPE", names(tab)))
  tab$note <- ""
  tab$note[1] <- paste0("Timing group from the plasma concentrations used to condition the forecast: inside = at least one within +/-0.5 h ",
                        "of its dosing cycle's nearest individual MMopt time; outside = every one > 2 h from its nearest MMopt time; ",
                        "forecasts meeting neither definition are excluded. rMPE/rMAPE 95% CI subject-cluster bootstrap. P values, outside ",
                        "vs inside: Welch t test on e (rMPE) and |e| (rMAPE); F test on the variance of e; computed where both groups have n >= 2.")
  rownames(tab) <- NULL
  ms_write(tab, "Table_R6_inside_outside.csv")
}

# Table S1: observed error vs the error expected from the model's own error model
# (Run 1500, SD = gamma (1 + 0.15 C), truncated > 0; 2000 replicates, seed 1234).
MS_NOISE_R <- 2000L
build_noise_table <- function() {
  e <- ms_errors("1500")
  g <- read_final_gamma(RUN15_REPRO_RUN)
  rt <- function(m, s) { x <- stats::rnorm(length(m), m, s); b <- x <= 0
    while (any(b)) { x[b] <- stats::rnorm(sum(b), m[b], s[b]); b <- x <= 0 }; x }
  rows <- list()
  for (ep in names(MS_ENDPOINTS)) for (cm in c("plasma", "ELF")) {
    z <- e[e$endpoint == ep & e$compartment == cm & is.finite(e$pred) & e$pred > 0, , drop = FALSE]
    if (nrow(z) < MS_MIN_N) next
    sd_i <- g[[if (cm == "plasma") "1" else "2"]] * (1 + 0.15 * z$pred)
    set.seed(1234L)
    floor_mape <- mean(replicate(MS_NOISE_R, mean(abs(ms_sr(z$pred, rt(z$pred, sd_i))))))
    obs <- mean(abs(z$sr_e))
    rows[[length(rows) + 1L]] <- data.frame(endpoint = MS_ENDPOINTS[[ep]], compartment = cm, n = nrow(z),
      gamma = g[[if (cm == "plasma") "1" else "2"]], observed_rMAPE = obs, expected_rMAPE = floor_mape,
      ratio = obs / floor_mape, pct_within_2SD = 100 * mean(abs(z$pred - z$out) <= 2 * sd_i))
  }
  tab <- do.call(rbind, rows)
  tab$note <- ""
  tab$note[1] <- "Expected rMAPE: model prediction taken as true, 2000 noisy observations simulated from the model's error model; ratio ~1 = error explained by the model's residual error."
  ms_write(tab, "Table_S_noise_floor.csv")
}

tables_cli <- function(args = commandArgs(trailingOnly = TRUE)) {
  cmd <- if (length(args)) tolower(args[[1L]]) else "all"
  assert_valid_packages()
  if (cmd == "mmopt") build_mmopt_tables()
  else if (cmd == "validation") build_validation_table()
  else if (cmd == "timing") build_timing_table()
  else if (cmd == "stingray") build_stingray_table()
  else if (cmd == "models") build_model_table()
  else if (cmd == "cohort") build_cohort_table()
  else if (cmd == "occasion") build_occasion_table()
  else if (cmd == "forecast") build_forecast_table()
  else if (cmd == "sens") build_sensitivity_model_table()
  else if (cmd == "inside") build_inside_table()
  else if (cmd == "noise") build_noise_table()
  else if (cmd == "manuscript") { build_cohort_table(); build_occasion_table(); build_forecast_table(); build_inside_table()
                                  build_sensitivity_model_table(); build_noise_table() }
  else if (cmd == "all") {
    build_model_table()
    build_mmopt_tables()
    build_validation_table()
    tryCatch(build_timing_table(), error = function(e) message("Timing tables skipped: ", conditionMessage(e)))
    tryCatch(build_stingray_table(), error = function(e) message("Stingray table skipped: ", conditionMessage(e)))
  }
  else stop("Usage: Tables.R [all | models | mmopt | validation | timing | stingray | cohort | occasion | forecast | inside | sens | noise | manuscript]", call. = FALSE)
}

if (sys.nframe() == 0L) tables_cli()
