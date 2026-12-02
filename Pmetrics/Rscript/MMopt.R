# =============================================================================
# MEM_mmopt_public :: MMopt (sole owner of optimal-sampling computation)
# R 4.6.1 / Pmetrics 3.2.6
# VERSION 1.0.0
#
# Global population MMopt (Decisions 4, 5, 9; 2026-10-27)
#   - Prior: the run's own final NPAG distribution, passed natively as
#     poppar = PM_load(run). Pmetrics PM_opt then uses popPoints$prob as the
#     Bayesian prior weights (R/PM_opt.R case 3; pH = prob).
#   - Scenarios: 12 = CrCl {85, 40, 20} (midpoints of NMH bands >50 [capped at
#     120], 31-50, 10-30) x intensity {standard, severe} (NMH renal dosing
#     table, Aug 2026, meropenem 3 h infusion rows) x strategy {EI, CI}.
#       EI : bolus (per-dose amount over 0.5 h) at t = 0, then 3 h infusions
#            at t = 0.5 + k*tau.
#       CI : same bolus, then back-to-back 3 h bags of TDD/8 starting at
#            t = 0.5 (rate = TDD/24), TDD isometric to the EI regimen.
#     Built in memory as Pmetrics event rows; no scenario CSV input.
#   - Covariates: crcl per stratum; hd = crrt = flow = 0. Remaining declared
#     covariates are fixed reference values and do not enter the model
#     equations (see Analysis.R sec block).
#   - Design: outeq {1 plasma, 2 ELF} x nsamp {1, 2}; mmInt = c(8, 24) h since
#     the start of the loading dose (early TDM; investigator, 2026-11-05, after
#     testing a one-interval window at 24.5 h); predInt = 0.1; weight =
#     list(none = 1). sampleN = h since start of the first dose; tadN = h since
#     the start of the last dose (EI only; NA for CI). One PM_opt call per scenario
#     x outeq x nsamp (PM_opt averages across subjects if given several).
#
# CLI (from repo root):
#   Rscript --vanilla Pmetrics/Rscript/MMopt.R scenarios
#   Rscript --vanilla Pmetrics/Rscript/MMopt.R test   --run=21
#   Rscript --vanilla Pmetrics/Rscript/MMopt.R global --run=1500|21|23|25 [--overwrite]
#   Rscript --vanilla Pmetrics/Rscript/MMopt.R scan   --run=1500 [--test] [--overwrite]
#
# CrCl scan (investigator, 2026-11-05): every global regimen (NMH standard and
# severe, EI and CI) re-run at each integer CrCl in its band (>50: 51-120;
# 31-50; 10-30), outeq 1/2 x nsamp 1/2, one single-subject PM_opt call each
# (PM_opt returns the MEAN of per-subject times when given several subjects,
# so subjects are never pooled). Times are hours since the start of the first
# (loading) dose. Results append to a partial file so an interrupted scan
# resumes; --test times the first 4 calls and writes nothing.
# Sourcing this file performs no computation.
# =============================================================================

source("Pmetrics/Rscript/Analysis.R")

MMOPT_VERSION <- "1.3.0"
MMOPT_DIR <- file.path(PATHS$generated, "mmopt")
MMOPT_RUNS <- c(1500L, 21L, 23L, 25L)   # 1500 = published Run 15 model (primary); 21/23/25 sensitivity
MMOPT_INT <- c(8, 24)
MMOPT_PREDINT <- 0.1
MMOPT_NSAMP <- c(1L, 2L)
MMOPT_OUTEQ <- c(1L, 2L)
MMOPT_HORIZON <- 24
BOLUS_DUR_H <- 0.5
MAINT_DUR_H <- 3
CI_BAG_H <- 3
MMOPT_SCAN_BANDS <- list(">50" = 51:120, "31-50" = 31:50, "10-30" = 10:30)

# Reference values for covariates that do not enter the model equations.
REFERENCE_COVARIATES <- list(
  age = 60, male = 1, ht = 170, wt = 80, scr = 1, bsa = 1.94,
  ecmo = 0, hd = 0, crrt = 0, cvvh = 0, cvvhd = 0, cvvhdf = 0, flow = 0, qb = 0
)


# -----------------------------------------------------------------------------
# Scenario registry (NMH renal dosing table, meropenem, 3 h infusion rows)
# -----------------------------------------------------------------------------
global_scenarios <- function() {
  nmh <- data.frame(
    crcl      = c(85, 85, 40, 40, 20, 20),
    nmh_band  = c(">50", ">50", "31-50", "31-50", "10-30", "10-30"),
    intensity = c("standard", "severe", "standard", "severe", "standard", "severe"),
    dose_mg   = c(1000, 2000, 1000, 2000, 500, 1000),
    tau_h     = c(8, 8, 12, 12, 12, 12),
    stringsAsFactors = FALSE
  )
  x <- rbind(transform(nmh, strategy = "EI"), transform(nmh, strategy = "CI"))
  x <- x[order(-x$crcl, x$intensity != "standard", x$strategy != "EI"), , drop = FALSE]
  x$tdd_mg <- x$dose_mg * 24 / x$tau_h
  x$bolus_mg <- x$dose_mg
  x$ci_rate_mg_h <- ifelse(x$strategy == "CI", x$tdd_mg / 24, NA_real_)
  x$ci_bag_mg <- ifelse(x$strategy == "CI", x$tdd_mg / (24 / CI_BAG_H), NA_real_)
  x$regimen <- ifelse(
    x$strategy == "EI",
    sprintf("%g mg q%gh over %g h", x$dose_mg, x$tau_h, MAINT_DUR_H),
    sprintf("CI %.1f mg/h (%g mg/day; %g mg bag q%gh)",
            x$ci_rate_mg_h, x$tdd_mg, x$ci_bag_mg, CI_BAG_H)
  )
  x$scenario <- seq_len(nrow(x))
  rownames(x) <- NULL
  x[, c("scenario", "crcl", "nmh_band", "intensity", "strategy", "dose_mg",
        "tau_h", "tdd_mg", "bolus_mg", "ci_rate_mg_h", "ci_bag_mg", "regimen")]
}

# Search window (same for every scenario) and dose start times.
scenario_window <- function(s) MMOPT_INT

# Time since the start of the last dose (loading or maintenance) at t; EI only.
time_after_dose <- function(s, t) {
  if (s$strategy != "EI") return(rep(NA_real_, length(t)))
  starts <- c(0, BOLUS_DUR_H + s$tau_h * (0:100))
  vapply(t, function(x) if (is.na(x)) NA_real_ else x - max(starts[starts <= x + 1e-9]), numeric(1))
}

# Pmetrics event rows for one scenario (single subject, id = scenario).
scenario_events <- function(s) {
  stopifnot(nrow(s) == 1L)
  horizon <- MMOPT_HORIZON
  if (s$strategy == "EI") {
    starts <- BOLUS_DUR_H + s$tau_h * (0:100)
    starts <- starts[starts < horizon]
    m_dose <- rep(s$dose_mg, length(starts))
  } else {
    starts <- BOLUS_DUR_H + CI_BAG_H * (0:100)
    starts <- starts[starts < horizon]
    m_dose <- rep(s$ci_bag_mg, length(starts))
  }
  doses <- data.frame(
    id = s$scenario, evid = 1,
    time = c(0, starts),
    dur = c(BOLUS_DUR_H, rep(MAINT_DUR_H, length(starts))),
    dose = c(s$bolus_mg, m_dose),
    addl = NA_real_, ii = NA_real_, input = 1, out = NA_real_, outeq = NA_real_
  )
  obs <- data.frame(
    id = s$scenario, evid = 0, time = horizon, dur = NA_real_,
    dose = NA_real_, addl = NA_real_, ii = NA_real_, input = NA_real_,
    out = -1, outeq = MMOPT_OUTEQ
  )
  ev <- rbind(doses, obs)
  covs <- REFERENCE_COVARIATES
  covs$crcl <- s$crcl
  covs$crcl_bsa <- s$crcl
  for (nm in names(covs)) ev[[nm]] <- covs[[nm]]
  ev
}

all_scenario_events <- function(sc = global_scenarios()) {
  do.call(rbind, lapply(seq_len(nrow(sc)), function(i) scenario_events(sc[i, , drop = FALSE])))
}

# Integrity of generated dosing: total dose in [0, 24) matches the design.
check_scenarios <- function(sc = global_scenarios()) {
  for (i in seq_len(nrow(sc))) {
    s <- sc[i, , drop = FALSE]
    ev <- scenario_events(s)
    d <- ev[ev$evid == 1, , drop = FALSE]
    if (any(diff(d$time) <= 0)) stop("Scenario ", s$scenario, ": dose times not increasing.", call. = FALSE)
    if (s$strategy == "CI") {
      bags <- d[-1, , drop = FALSE]
      bags <- bags[bags$time < BOLUS_DUR_H + 24, , drop = FALSE]   # first 24 h of bags
      if (abs(sum(bags$dose) - s$tdd_mg) > 1e-6) {
        stop("Scenario ", s$scenario, ": CI bags deliver ", sum(bags$dose),
             " mg over 24 h; expected TDD ", s$tdd_mg, ".", call. = FALSE)
      }
      if (any(abs(diff(bags$time) - CI_BAG_H) > 1e-9)) stop("Scenario ", s$scenario, ": CI bags not back-to-back.", call. = FALSE)
    }
    if (!all(ev$crcl == s$crcl) || any(ev$hd != 0) || any(ev$crrt != 0) || any(ev$flow != 0)) {
      stop("Scenario ", s$scenario, ": covariate state wrong.", call. = FALSE)
    }
  }
  invisible(TRUE)
}


# -----------------------------------------------------------------------------
# Native PM_opt with the run's NPAG prior weights
# -----------------------------------------------------------------------------
load_mmopt_prior_run <- function(run_no) {
  load_packages()
  run_no <- as.integer(run_no)
  if (!run_no %in% MMOPT_RUNS) stop("MMopt runs: ", paste(MMOPT_RUNS, collapse = ", "), call. = FALSE)
  if (!dir.exists(file.path(PATHS$runs, as.character(run_no)))) {
    stop("Run ", run_no, " does not exist under ", PATHS$runs, call. = FALSE)
  }
  run <- PM_load(run_no, path = PATHS$runs)
  pp <- as.data.frame(run$final$popPoints)
  if (!"prob" %in% names(pp)) stop("Run ", run_no, " popPoints lacks prob.", call. = FALSE)
  if (abs(sum(pp$prob) - 1) > 1e-6 || any(pp$prob < 0)) {
    stop("Run ", run_no, " prob does not form a distribution (sum = ", sum(pp$prob), ").", call. = FALSE)
  }
  cat("Run ", run_no, ": ", nrow(pp), " support points; prob sum = ",
      format(sum(pp$prob), digits = 10), "\n", sep = "")
  run
}

# Native weighted PM_opt on ONE subject/scenario PM_data (poppar = PM_load(run)).
# Returns sample1..sampleN (N = max(2, nsamp); unused = NA) and bayes_risk.
# allow_ties = TRUE: times are sorted and repeated times are returned as-is
# (the caller removes redundant points); otherwise times must be increasing.
opt_data <- function(run, dat, outeq, nsamp, label = "", mmInt = MMOPT_INT, allow_ties = FALSE,
                     predInt = MMOPT_PREDINT) {
  if (length(unique(dat$standard_data$id)) != 1L) {
    stop("opt_data requires exactly one subject (PM_opt averages across subjects). ", label, call. = FALSE)
  }
  opt <- PM_opt$new(
    poppar = run, data = dat, nsamp = nsamp, weight = list(none = 1),
    predInt = predInt, mmInt = mmInt, outeq = outeq
  )
  tt <- as.numeric(opt$sampleTime)
  if (allow_ties) tt <- sort(tt)
  br <- as.numeric(opt$bayesRisk)
  if (length(tt) != nsamp || any(!is.finite(tt)) ||
      any(tt < mmInt[1] - 1e-8) || any(tt > mmInt[2] + 1e-8) ||
      (nsamp > 1L && !allow_ties && any(diff(tt) <= 0))) {
    stop("Invalid sampleTime ", label, " outeq ", outeq, " nsamp ", nsamp, ": ",
         paste(tt, collapse = ", "), call. = FALSE)
  }
  if (length(br) != 1L || !is.finite(br)) stop("Invalid bayesRisk ", label, call. = FALSE)
  times <- c(tt, rep(NA_real_, max(0L, 2L - nsamp)))
  out <- as.data.frame(as.list(stats::setNames(times, paste0("sample", seq_along(times)))))
  out$bayes_risk <- br
  out
}

opt_one <- function(run, s, outeq, nsamp) {
  dat <- PM_data$new(scenario_events(s), quiet = TRUE)
  w <- scenario_window(s)
  r <- opt_data(run, dat, outeq, nsamp, label = paste0("scenario ", s$scenario), mmInt = w)
  r$win_start <- w[1]
  r$win_end <- w[2]
  r$tad1 <- time_after_dose(s, r$sample1)
  r$tad2 <- time_after_dose(s, r$sample2)
  r
}

run_global_mmopt <- function(run_no, overwrite = FALSE) {
  run_no <- as.integer(run_no)
  out_file <- file.path(MMOPT_DIR, sprintf("mmopt_global_run%d.csv", run_no))
  if (file.exists(out_file) && !overwrite) stop("Output exists; use --overwrite: ", out_file, call. = FALSE)
  sc <- global_scenarios()
  check_scenarios(sc)
  run <- load_mmopt_prior_run(run_no)

  grid <- expand.grid(scenario = sc$scenario, outeq = MMOPT_OUTEQ, nsamp = MMOPT_NSAMP)
  rows <- vector("list", nrow(grid))
  for (k in seq_len(nrow(grid))) {
    s <- sc[sc$scenario == grid$scenario[k], , drop = FALSE]
    cat(sprintf("[%2d/%d] Run %d  scenario %2d  CrCl %g  %-8s %s  outeq %d  nsamp %d\n",
                k, nrow(grid), run_no, s$scenario, s$crcl, s$intensity, s$strategy,
                grid$outeq[k], grid$nsamp[k]))
    r <- opt_one(run, s, grid$outeq[k], grid$nsamp[k])
    rows[[k]] <- cbind(
      data.frame(run = run_no, scenario = s$scenario, crcl = s$crcl, nmh_band = s$nmh_band,
                 intensity = s$intensity, strategy = s$strategy, regimen = s$regimen,
                 outeq = grid$outeq[k],
                 compartment = ifelse(grid$outeq[k] == 1, "plasma", "ELF"),
                 nsamp = grid$nsamp[k], stringsAsFactors = FALSE),
      r
    )
  }
  res <- do.call(rbind, rows)
  res <- res[order(res$scenario, res$outeq, res$nsamp), , drop = FALSE]
  res$prior_weights <- "NPAG popPoints prob (poppar = PM_load(run))"
  res$time_origin <- "sampleN: h since start of first dose; tadN: h since start of last dose (EI)"
  res$predInt <- MMOPT_PREDINT
  res$pmetrics <- as.character(utils::packageVersion("Pmetrics"))
  res$mmopt_version <- MMOPT_VERSION

  if (nrow(res) != nrow(sc) * length(MMOPT_OUTEQ) * length(MMOPT_NSAMP)) {
    stop("Result grid incomplete: ", nrow(res), " rows.", call. = FALSE)
  }
  dir.create(MMOPT_DIR, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(res, out_file, row.names = FALSE, na = "")
  utils::write.csv(sc, file.path(MMOPT_DIR, "mmopt_global_scenarios.csv"), row.names = FALSE, na = "")
  utils::write.csv(all_scenario_events(sc), file.path(MMOPT_DIR, "mmopt_global_events.csv"),
                   row.names = FALSE, na = "")
  cat("\nRun ", run_no, " global MMopt complete: ", nrow(res), " rows -> ", out_file, "\n", sep = "")
  print(res[, c("scenario", "crcl", "intensity", "strategy", "compartment", "nsamp",
                "win_start", "win_end", "sample1", "sample2", "tad1", "tad2", "bayes_risk")],
        row.names = FALSE)
  invisible(res)
}

test_mmopt <- function(run_no) {
  sc <- global_scenarios()
  check_scenarios(sc)
  run <- load_mmopt_prior_run(run_no)
  s <- sc[1, , drop = FALSE]
  cat("Test (writes nothing): scenario 1 = CrCl ", s$crcl, ", ", s$intensity, " ", s$strategy,
      ", ", s$regimen, "\n", sep = "")
  for (eq in MMOPT_OUTEQ) {
    r <- opt_one(run, s, eq, 1L)
    cat(sprintf("  outeq %d  window %g-%g h  sample1 = %g (%g h after dose)  bayesRisk = %g\n",
                eq, r$win_start, r$win_end, r$sample1, r$tad1, r$bayes_risk))
  }
  invisible(TRUE)
}

print_scenarios <- function() {
  sc <- global_scenarios()
  check_scenarios(sc)
  cat("Global MMopt scenarios (NMH renal dosing, meropenem 3 h rows; CI isometric TDD)\n")
  print(sc, row.names = FALSE)
  cat("\nGenerated dosing events (evid = 1):\n")
  ev <- all_scenario_events(sc)
  print(ev[ev$evid == 1, c("id", "time", "dur", "dose", "crcl")], row.names = FALSE)
  cat("\nObservation placeholders at t = ", MMOPT_HORIZON, " h for outeq ",
      paste(MMOPT_OUTEQ, collapse = ", "), "; mmInt = ",
      paste(MMOPT_INT, collapse = "-"), " h; predInt = ", MMOPT_PREDINT, " h\n", sep = "")
  invisible(sc)
}



# -----------------------------------------------------------------------------
# CrCl scan: each global regimen at every integer CrCl in its NMH band
# -----------------------------------------------------------------------------
scan_grid <- function(sc = global_scenarios()) {
  rows <- lapply(seq_len(nrow(sc)), function(i) {
    s <- sc[i, , drop = FALSE]
    cr <- MMOPT_SCAN_BANDS[[s$nmh_band]]
    if (is.null(cr)) stop("No scan band for ", s$nmh_band, call. = FALSE)
    g <- s[rep(1L, length(cr)), , drop = FALSE]
    g$base_scenario <- s$scenario
    g$crcl <- cr
    g
  })
  g <- do.call(rbind, rows)
  g$scenario <- seq_len(nrow(g))   # unique subject id per call
  rownames(g) <- NULL
  g
}

scan_files <- function(run_no) {
  list(
    partial = file.path(MMOPT_DIR, sprintf("mmopt_scan_run%d_partial.csv", run_no)),
    final   = file.path(MMOPT_DIR, sprintf("mmopt_scan_run%d.csv", run_no)),
    summary = file.path(MMOPT_DIR, sprintf("mmopt_scan_summary_run%d.csv", run_no)),
    by_reg  = file.path(MMOPT_DIR, sprintf("mmopt_scan_summary_by_regimen_run%d.csv", run_no))
  )
}

scan_key <- function(d) paste(d$nmh_band, d$crcl, d$intensity, d$strategy, d$outeq, d$nsamp, sep = "|")

# Long format: one row per optimal time (sample_index 1..nsamp).
scan_long <- function(res) {
  out <- lapply(c(1L, 2L), function(k) {
    d <- res[res$nsamp >= k, , drop = FALSE]
    if (!nrow(d)) return(NULL)
    d$sample_index <- k
    d$time_h <- d[[paste0("sample", k)]]
    d$tad_h <- d[[paste0("tad", k)]]
    d
  })
  do.call(rbind, out)
}

summarise_scan <- function(res, by) {
  L <- scan_long(res)
  grp <- interaction(L[by], drop = TRUE, lex.order = TRUE)
  out <- do.call(rbind, lapply(split(L, grp), function(d) {
    cbind(d[1L, by, drop = FALSE],
          data.frame(n = nrow(d), mean_h = mean(d$time_h), sd_h = stats::sd(d$time_h),
                     median_h = stats::median(d$time_h), min_h = min(d$time_h),
                     max_h = max(d$time_h), mean_tad_h = mean(d$tad_h, na.rm = TRUE), sd_tad_h = stats::sd(d$tad_h, na.rm = TRUE),   # EI only (CI has no tad)
                     n_at_window_edge = sum(abs(d$time_h - d$win_start) < 1e-6 | abs(d$time_h - d$win_end) < 1e-6),
                     mean_bayes_risk = mean(d$bayes_risk)))
  }))
  band_order <- match(out$nmh_band, names(MMOPT_SCAN_BANDS))
  out <- out[do.call(order, c(list(band_order), out[setdiff(by, "nmh_band")])), , drop = FALSE]
  rownames(out) <- NULL
  out
}

run_scan_mmopt <- function(run_no, overwrite = FALSE, test = FALSE) {
  run_no <- as.integer(run_no)
  f <- scan_files(run_no)
  if (file.exists(f$final) && !overwrite && !test) {
    stop("Output exists; use --overwrite: ", f$final, call. = FALSE)
  }
  sc <- global_scenarios()
  check_scenarios(sc)
  g <- scan_grid(sc)
  grid <- merge(g, expand.grid(outeq = MMOPT_OUTEQ, nsamp = MMOPT_NSAMP), by = NULL)
  grid <- grid[order(match(grid$nmh_band, names(MMOPT_SCAN_BANDS)), grid$crcl,
                     grid$intensity, grid$strategy, grid$outeq, grid$nsamp), , drop = FALSE]
  n_expected <- sum(lengths(MMOPT_SCAN_BANDS)) * 4L * length(MMOPT_OUTEQ) * length(MMOPT_NSAMP)
  if (nrow(grid) != n_expected) stop("Scan grid has ", nrow(grid), " calls; expected ", n_expected, call. = FALSE)
  run <- load_mmopt_prior_run(run_no)

  if (test) {
    grid <- grid[seq_len(4L), , drop = FALSE]
    cat("Scan test (writes nothing): first 4 of ", n_expected, " calls\n", sep = "")
  } else {
    dir.create(MMOPT_DIR, recursive = TRUE, showWarnings = FALSE)
    if (overwrite && file.exists(f$partial)) file.remove(f$partial)
    if (file.exists(f$partial)) {
      done <- utils::read.csv(f$partial, stringsAsFactors = FALSE, check.names = FALSE)
      grid <- grid[!scan_key(grid) %in% scan_key(done), , drop = FALSE]
      cat("Resuming: ", nrow(done), " calls already in ", f$partial, "; ", nrow(grid), " left\n", sep = "")
    }
  }

  t0 <- Sys.time()
  for (k in seq_len(nrow(grid))) {
    s <- grid[k, , drop = FALSE]
    r <- opt_one(run, s, s$outeq, s$nsamp)
    row <- cbind(
      data.frame(run = run_no, base_scenario = s$base_scenario, nmh_band = s$nmh_band,
                 crcl = s$crcl, intensity = s$intensity, strategy = s$strategy,
                 regimen = s$regimen, outeq = s$outeq,
                 compartment = ifelse(s$outeq == 1, "plasma", "ELF"),
                 nsamp = s$nsamp, stringsAsFactors = FALSE),
      r
    )
    el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    cat(sprintf("[%4d/%d] %-5s CrCl %3d %-8s %s %-6s nsamp %d  t = %s  (%.1f s/call; ETA %.0f min)\n",
                k, nrow(grid), s$nmh_band, s$crcl, s$intensity, s$strategy, row$compartment,
                s$nsamp, paste(stats::na.omit(c(r$sample1, r$sample2)), collapse = ", "),
                el / k, el / k * (nrow(grid) - k) / 60))
    if (!test) {
      utils::write.table(row, f$partial, sep = ",", row.names = FALSE, na = "",
                         col.names = !file.exists(f$partial), append = file.exists(f$partial))
    }
  }
  if (test) {
    per <- as.numeric(difftime(Sys.time(), t0, units = "secs")) / nrow(grid)
    cat(sprintf("\n%.1f s per call; full scan of %d calls is about %.1f h\n", per, n_expected, per * n_expected / 3600))
    return(invisible(TRUE))
  }

  res <- utils::read.csv(f$partial, stringsAsFactors = FALSE, check.names = FALSE)
  if (nrow(res) != n_expected || anyDuplicated(scan_key(res))) {
    stop("Scan incomplete or duplicated: ", nrow(res), " rows (expected ", n_expected, ").", call. = FALSE)
  }
  res$prior_weights <- "NPAG popPoints prob (poppar = PM_load(run))"
  res$time_origin <- "sampleN: h since start of first dose; tadN: h since start of last dose (EI)"
  res$predInt <- MMOPT_PREDINT
  res$pmetrics <- as.character(utils::packageVersion("Pmetrics"))
  res$mmopt_version <- MMOPT_VERSION
  utils::write.csv(res, f$final, row.names = FALSE, na = "")
  file.remove(f$partial)

  s_all <- summarise_scan(res, c("nmh_band", "compartment", "nsamp", "sample_index"))
  s_reg <- summarise_scan(res, c("nmh_band", "intensity", "strategy", "compartment", "nsamp", "sample_index"))
  utils::write.csv(s_all, f$summary, row.names = FALSE, na = "")
  utils::write.csv(s_reg, f$by_reg, row.names = FALSE, na = "")
  cat("\nRun ", run_no, " CrCl scan complete: ", nrow(res), " calls -> ", f$final, "\n", sep = "")
  cat("Optimal time (h since first dose) by band, across all regimens (standard/severe x EI/CI):\n")
  print(s_all, row.names = FALSE, digits = 3)
  invisible(res)
}

# Rebuild the two scan summaries from the final scan file (no PM_opt).
rebuild_scan_summary <- function(run_no) {
  f <- scan_files(as.integer(run_no))
  if (!file.exists(f$final)) stop("Missing ", f$final, call. = FALSE)
  res <- utils::read.csv(f$final, stringsAsFactors = FALSE, check.names = FALSE)
  s_all <- summarise_scan(res, c("nmh_band", "compartment", "nsamp", "sample_index"))
  s_reg <- summarise_scan(res, c("nmh_band", "intensity", "strategy", "compartment", "nsamp", "sample_index"))
  utils::write.csv(s_all, f$summary, row.names = FALSE, na = "")
  utils::write.csv(s_reg, f$by_reg, row.names = FALSE, na = "")
  print(s_reg[s_reg$intensity == "standard", ], row.names = FALSE, digits = 3)
  invisible(list(all = s_all, by_regimen = s_reg))
}

# -----------------------------------------------------------------------------
# CLI
# -----------------------------------------------------------------------------
mmopt_cli <- function(args = commandArgs(trailingOnly = TRUE)) {
  cmd <- if (length(args)) tolower(args[[1L]]) else "scenarios"
  run_arg <- grep("^--run=", args, value = TRUE)
  run_no <- if (length(run_arg) == 1L) as.integer(sub("^--run=", "", run_arg)) else NA_integer_
  overwrite <- "--overwrite" %in% args
  need_run <- function() if (is.na(run_no)) stop("Specify --run=1500|21|23|25", call. = FALSE)
  if (cmd == "scenarios") print_scenarios()
  else if (cmd == "test") { need_run(); test_mmopt(run_no) }
  else if (cmd == "global") { need_run(); run_global_mmopt(run_no, overwrite = overwrite) }
  else if (cmd == "scan") { need_run(); run_scan_mmopt(run_no, overwrite = overwrite, test = "--test" %in% args) }
  else if (cmd == "scan-summary") { need_run(); rebuild_scan_summary(run_no) }
  else stop("Usage: MMopt.R scenarios | test --run=N | global --run=N [--overwrite] | scan --run=N [--test] [--overwrite]", call. = FALSE)
}

if (sys.nframe() == 0L) mmopt_cli()
