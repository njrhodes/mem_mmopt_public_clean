# =============================================================================
# MEM_mmopt_public :: subject-specific validation MMopt timing analysis
# VERSION 1.5.0
#
# Pair-driven (--pair=1500-15 | 21-22 | 23-24 | 25-26). One script for all models.
# 1500-15 = published Run 15 model (primary): MMopt from Run 1500, Bayesian
# predictions from the 15xx occasion/conditioning fits.
#
# Purpose
#   1) Validation samples (Valid.R select_validation_samples, Decision 6): every
#      real sample, excluded if CRRT at the sample or HD in the prior 72 h (no
#      CrCl exclusion, Decision 13a); doses and covariates as actually recorded.
#   2) 3-sample MMopt per real dosing cycle, occasions 1-3 (Decisions 5b/9b/10):
#      native PM_opt (population
#      run's NPAG prior weights; MMopt.R opt_data; one subject per call) on
#      the subject's own record, searched over that sample's REAL dosing cycle
#      (last dose given before it -> next dose given after it). Redundant
#      (repeated) optimum times are removed.
#   3) Each optimum gets a phase from the actual cycle: during infusion; peak
#      (<=30 min after the infusion ends); trough (<=30 min before the next
#      dose); mid-interval (otherwise). Loading-dose (LD) cycles -- the cycle
#      starts with a dose infused over 0.5 h; an LD can follow any pause --
#      have no trough: a late sample in an LD cycle is mid-interval. Troughs
#      occur only in maintenance-dose cycles (investigator rule, 2026-11-02).
#   4) Timing groups, one definition throughout (investigator, 2026-11-10;
#      cefepime MMopt TDM style; replaces Decision 11b), distance = real clock
#      time to the NEAREST of the sample's own cycle optima:
#        plasma: inside <= 0.5 h; between 0.5-2 h; outside > 2 h
#        ELF:    inside <= 2 h;   outside > 2 h (no between group)
#      Between samples stay in every file but are not part of the inside vs
#      outside comparison. Forecasts are grouped by their conditioning plasma
#      concentrations (see build_error_rows()).
#   5) Error comparisons (Decisions 11b/11c/12b): see build_error_comparisons().
#
# IMPORTANT
#   - The population run (1500/21/23/25), not the validation run, determines optimal times.
#   - Observation VALUES never enter MMopt; only the sample times locate the
#     real dosing cycle searched.
#   - No loq= transformation is used here.
#   - WT is carried because it is a declared model covariate, but WT does not
#     enter the structural clearance equation and is not used for matching.
#   - Censored observations remain eligible for TIMING analysis. They should
#     not later be treated as exact concentrations for residual/RMSE analyses.
# =============================================================================

source("Pmetrics/Rscript/MMopt.R")
source("Pmetrics/Rscript/Valid.R")

VERSION <- "1.5.0"

# Population run (MMopt target) -> validation run (Bayesian predictions).
VALID_OPT_PAIRS <- list(
  `1500-15` = c(pop = 1500L, val = 15L),
  `21-22` = c(pop = 21L, val = 22L),
  `23-24` = c(pop = 23L, val = 24L),
  `25-26` = c(pop = 25L, val = 26L)
)
VALID_OPT_REFERENCE_PAIR <- "21-22"

# Sets all pair-specific globals (run numbers and output paths).
configure_pair <- function(pair = VALID_OPT_REFERENCE_PAIR) {
  if (!pair %in% names(VALID_OPT_PAIRS)) {
    stop("--pair must be one of: ", paste(names(VALID_OPT_PAIRS), collapse = ", "), call. = FALSE)
  }
  r <- VALID_OPT_PAIRS[[pair]]
  dir <- file.path(PATHS$generated, paste0("validation_opt_run", r[["pop"]], "_", r[["val"]]))
  g <- list(
    VALID_OPT_PAIR = pair,
    VALID_OPT_POP_RUN = r[["pop"]],
    VALID_OPT_VAL_RUN = r[["val"]],
    VALID_OPT_DIR = dir,
    REGIMEN_FILE = file.path(dir, "valid_subject_regimens.csv"),
    MMOPT_INPUT_FILE = file.path(dir, "valid_subject_mmopt_input.csv"),
    MMOPT_RESULT_FILE = file.path(dir, "valid_subject_mmopt.csv"),
    TIMING_FILE = file.path(dir, "valid_observed_timing.csv"),
    TIMING_SUMMARY_FILE = file.path(dir, "valid_timing_group_summary.csv"),
    ERR_FILE = file.path(dir, "valid_occasion_errors.csv"),
    ERR_SUMMARY_FILE = file.path(dir, "valid_occasion_error_summary.csv"),
    ERR_TESTS_FILE = file.path(dir, "valid_occasion_error_tests.csv")
  )
  for (nm in names(g)) assign(nm, g[[nm]], envir = globalenv())
  invisible(g)
}
configure_pair(VALID_OPT_REFERENCE_PAIR)

assert_mmopt_packages <- function() {
  load_packages()
  needed <- c("dplyr", "tidyr", "purrr", "readr", "tibble")
  missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "), call. = FALSE)
  suppressPackageStartupMessages({ library(tidyr); library(purrr); library(readr) })
  invisible(TRUE)
}

VALID_OPT_NSAMP <- 3L          # 3-sample MMopt per real dosing cycle (occasions 1-3)
OPT_INSIDE_HR <- c(`1` = 0.5, `2` = 2)   # inside: within this of the nearest cycle optimum (plasma / ELF)
OPT_OUTSIDE_HR <- 2                       # outside: more than 2 h from every cycle optimum
PHASE_LEVELS <- c("During infusion", "Peak", "Mid-interval", "Trough")
PHASE_BAND_HR <- 0.5           # peak: <=30 min after infusion end; trough: <=30 min before next dose
LD_DUR_H <- 0.5                # loading dose = infusion over 0.5 h (holdout data); its cycle has no trough
ALLOWED_INTERVALS <- c(6, 8, 12, 24)
INTERVAL_SNAP_TOL_HR <- 1.25


# Explicit clinical adjudications for subjects whose exported dose history does
# not contain enough maintenance doses to infer the intended interval reliably.
# These are deliberately narrow, auditable overrides -- no global heuristic.
REGIMEN_OVERRIDES <- read.csv(
  "Pmetrics/private/adjudication/valid_opt_regimen_overrides.csv",
  stringsAsFactors = FALSE
)
stopifnot(nrow(REGIMEN_OVERRIDES) == 6L)
# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------

mode_num <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  tab <- sort(table(x), decreasing = TRUE)
  as.numeric(names(tab)[1L])
}

round_interval_vec <- function(x, allowed = ALLOWED_INTERVALS) {
  x <- as.numeric(x)
  if (!length(x)) return(numeric())
  vapply(
    x,
    function(z) {
      if (!is.finite(z)) return(NA_real_)
      allowed[which.min(abs(allowed - z))]
    },
    numeric(1)
  )
}

fmt_regimen <- function(dose_mg, interval_h, dur_h) {
  ifelse(
    is.finite(dose_mg) & is.finite(interval_h) & is.finite(dur_h),
    paste0(
      format(dose_mg / 1000, trim = TRUE, scientific = FALSE),
      "g q",
      format(interval_h, trim = TRUE, scientific = FALSE),
      "h over ",
      format(dur_h, trim = TRUE, scientific = FALSE),
      "h"
    ),
    NA_character_
  )
}

load_validation_data <- function(scope = c("analysis", "source")) {
  scope <- match.arg(scope)
  assert_mmopt_packages()
  src <- load_validation_source()
  if (scope == "source") return(src)
  # Read-only here: Valid.R owns the analysis files (written by its check/fits),
  # so concurrent valid-opt runs never write the same file.
  select_validation_samples(dat = src, write_outputs = FALSE)$data
}


# -----------------------------------------------------------------------------
# Clinically aligned meropenem maintenance-regimen classification
# -----------------------------------------------------------------------------
# Meropenem commonly has a loading dose / short infusion followed by a different
# maintenance infusion schedule. Therefore we DO NOT infer tau from every raw
# dose gap and we DO NOT force a q24 fallback when only one pre-TDM dose exists.
#
# We identify a maintenance interval from a repeated dosing pattern around the
# first TDM:
#   1) preferred: two consecutive real doses with the same dose AND duration;
#   2) fallback: two consecutive real doses with the same duration, allowing a
#      dose change but still excluding a loading-dose duration transition;
#   3) the observed gap must be plausibly close to 6/8/12/24 h;
#   4) choose the qualifying pair closest to / bracketing first TDM;
#   5) if no defensible pair exists, leave the regimen unclassified.
#
# This intentionally favors "unknown" over inventing a maintenance interval.

nearest_allowed_interval <- function(x) {
  if (!is.finite(x)) return(NA_real_)
  ALLOWED_INTERVALS[which.min(abs(ALLOWED_INTERVALS - x))]
}

infer_maintenance_regimen <- function(d, t1) {
  # Use the subject's full positive-dose history. The first-TDM regimen is
  # identified from repeated maintenance-pattern pairs; a loading-dose
  # transition is excluded because adjacent doses must share infusion duration.
  d <- d[order(d$dose_start), , drop = FALSE]

  n_pre24 <- sum(d$dose_start > (t1 - 24) & d$dose_start <= t1)
  n_total <- nrow(d)

  empty <- data.frame(
    n_doses_win = n_pre24,
    n_doses_near = n_total,
    dose_mg = NA_real_,
    dur_h = NA_real_,
    interval_raw_h = NA_real_,
    interval_h = NA_real_,
    interval_method = NA_character_,
    pair_start = NA_real_,
    pair_end = NA_real_,
    n_supporting_gaps = 0L,
    stringsAsFactors = FALSE
  )

  if (n_total < 2L) return(empty)

  d$dose_key <- round(d$dose_mg, 3)
  d$dur_key <- round(d$dur_h, 3)

  # Candidate consecutive pairs. Same-duration is mandatory so that a short
  # loading infusion cannot define the maintenance interval.
  i <- seq_len(n_total - 1L)
  j <- i + 1L
  pair <- data.frame(
    i = i,
    j = j,
    start = d$dose_start[i],
    end = d$dose_start[j],
    gap = d$dose_start[j] - d$dose_start[i],
    dose1 = d$dose_mg[i],
    dose2 = d$dose_mg[j],
    dur1 = d$dur_h[i],
    dur2 = d$dur_h[j],
    stringsAsFactors = FALSE
  )

  pair$same_dur <-
    is.finite(pair$dur1) & is.finite(pair$dur2) &
    abs(round(pair$dur1, 3) - round(pair$dur2, 3)) < 1e-8
  pair$same_dose <-
    is.finite(pair$dose1) & is.finite(pair$dose2) &
    abs(round(pair$dose1, 3) - round(pair$dose2, 3)) < 1e-8
  pair$mid <- (pair$start + pair$end) / 2
  pair$dist_t1 <- abs(pair$mid - t1)

  pair <- pair[
    pair$same_dur &
      is.finite(pair$gap) &
      pair$gap > 0 &
      pair$gap <= max(ALLOWED_INTERVALS) + INTERVAL_SNAP_TOL_HR,
    ,
    drop = FALSE
  ]

  if (!nrow(pair)) return(empty)

  # First prefer the active dose+duration pattern at/around first TDM.
  # If a same-dose/same-duration pair brackets t1, that pattern wins.
  bracket <- pair[
    pair$same_dose & pair$start <= t1 & pair$end >= t1,
    ,
    drop = FALSE
  ]

  if (nrow(bracket)) {
    bracket <- bracket[order(bracket$dist_t1), , drop = FALSE]
    active_dose <- bracket$dose2[[1]]
    active_dur <- bracket$dur2[[1]]
    method <- "bracketing_same_dose_duration"
  } else {
    # Otherwise identify the closest repeated maintenance dose+duration pattern
    # to first TDM. This can use post-TDM doses and avoids inventing q24 when
    # only one pre-TDM maintenance dose is present.
    same <- pair[pair$same_dose, , drop = FALSE]

    if (nrow(same)) {
      same$pattern <- paste(round(same$dose2, 3), round(same$dur2, 3), sep = "|")

      pattern_summary <- same %>%
        dplyr::group_by(pattern) %>%
        dplyr::summarise(
          n_pairs = dplyr::n(),
          nearest_t1 = min(dist_t1),
          .groups = "drop"
        ) %>%
        dplyr::arrange(nearest_t1, dplyr::desc(n_pairs))

      chosen <- pattern_summary$pattern[[1]]
      zz <- strsplit(chosen, "\\|")[[1]]
      active_dose <- as.numeric(zz[[1]])
      active_dur <- as.numeric(zz[[2]])
      method <- "nearest_repeated_same_dose_duration"
    } else {
      # Rare fallback: stable infusion duration with a dose change. The interval
      # may still be clinically interpretable, but loading-duration transitions
      # remain excluded.
      pair$dur_pattern <- as.character(round(pair$dur2, 3))
      dur_summary <- pair %>%
        dplyr::group_by(dur_pattern) %>%
        dplyr::summarise(
          n_pairs = dplyr::n(),
          nearest_t1 = min(dist_t1),
          .groups = "drop"
        ) %>%
        dplyr::arrange(nearest_t1, dplyr::desc(n_pairs))

      active_dur <- as.numeric(dur_summary$dur_pattern[[1]])

      idx <- which(
        d$dose_start <= t1 &
          is.finite(d$dur_h) &
          abs(round(d$dur_h, 3) - round(active_dur, 3)) < 1e-8
      )
      if (!length(idx)) {
        idx <- which(
          is.finite(d$dur_h) &
            abs(round(d$dur_h, 3) - round(active_dur, 3)) < 1e-8
        )
      }
      active_dose <- d$dose_mg[idx[which.min(abs(d$dose_start[idx] - t1))]]
      method <- "nearest_repeated_duration"
    }
  }

  # All supporting gaps from the selected maintenance pattern.
  support <- pair[
    abs(round(pair$dur2, 3) - round(active_dur, 3)) < 1e-8,
    ,
    drop = FALSE
  ]

  same_active_dose <- support[
    support$same_dose &
      abs(round(support$dose2, 3) - round(active_dose, 3)) < 1e-8,
    ,
    drop = FALSE
  ]
  if (nrow(same_active_dose)) support <- same_active_dose

  # Use several gaps closest to first TDM rather than one possibly irregular
  # administration interval. Median is robust to a delayed/early single dose.
  support <- support[order(support$dist_t1), , drop = FALSE]
  support_local <- head(support, 5L)

  interval_raw <- stats::median(support_local$gap, na.rm = TRUE)
  interval_h <- nearest_allowed_interval(interval_raw)

  if (!is.finite(interval_raw) ||
      !is.finite(interval_h) ||
      abs(interval_raw - interval_h) > INTERVAL_SNAP_TOL_HR) {
    # If the median is distorted by mixed eras, use the modal canonical interval
    # among the closest supporting gaps, provided each gap itself is plausible.
    support_local$canonical <- vapply(
      support_local$gap,
      nearest_allowed_interval,
      numeric(1)
    )
    support_local$snap_error <- abs(support_local$gap - support_local$canonical)
    plausible <- support_local[
      is.finite(support_local$canonical) &
        support_local$snap_error <= INTERVAL_SNAP_TOL_HR,
      ,
      drop = FALSE
    ]

    if (!nrow(plausible)) return(empty)

    interval_h <- mode_num(plausible$canonical)
    chosen_gaps <- plausible$gap[plausible$canonical == interval_h]
    interval_raw <- stats::median(chosen_gaps, na.rm = TRUE)
    method <- paste0(method, "_modal_tau")
  }

  # Representative pair is the closest supporting gap assigned to final tau.
  support$canonical <- vapply(support$gap, nearest_allowed_interval, numeric(1))
  support$snap_error <- abs(support$gap - support$canonical)
  rep_pair <- support[
    support$canonical == interval_h &
      support$snap_error <= INTERVAL_SNAP_TOL_HR,
    ,
    drop = FALSE
  ]
  if (!nrow(rep_pair)) rep_pair <- support
  rep_pair <- rep_pair[order(rep_pair$dist_t1), , drop = FALSE]
  rep_pair <- rep_pair[1, , drop = FALSE]

  data.frame(
    n_doses_win = n_pre24,
    n_doses_near = n_total,
    dose_mg = active_dose,
    dur_h = active_dur,
    interval_raw_h = interval_raw,
    interval_h = interval_h,
    interval_method = method,
    pair_start = rep_pair$start[[1]],
    pair_end = rep_pair$end[[1]],
    n_supporting_gaps = nrow(support_local),
    stringsAsFactors = FALSE
  )
}

derive_subject_regimens <- function(dat) {
  df <- dat$standard_data

  first_tdm <- df %>%
    dplyr::filter(evid == 0, is.finite(out)) %>%
    dplyr::group_by(id) %>%
    dplyr::summarise(
      t1 = min(as.numeric(time)),
      .groups = "drop"
    )

  all_doses <- df %>%
    dplyr::filter(evid == 1, is.finite(dose), dose > 0) %>%
    dplyr::transmute(
      id,
      dose_start = as.numeric(time),
      dur_h = as.numeric(dplyr::coalesce(dur, 0)),
      dose_mg = as.numeric(dose)
    ) %>%
    dplyr::inner_join(first_tdm, by = "id") %>%
    dplyr::arrange(id, dose_start)

  regimen_list <- lapply(split(all_doses, all_doses$id), function(d) {
    t1 <- unique(d$t1)
    if (length(t1) != 1L || !is.finite(t1)) {
      stop("Could not identify one first-TDM time for ID ", unique(d$id), call. = FALSE)
    }
    ans <- infer_maintenance_regimen(d, t1)
    ans$id <- unique(d$id)
    ans
  })

  regimen_core <- if (length(regimen_list)) {
    dplyr::bind_rows(regimen_list) %>%
      dplyr::select(
        id, n_doses_win, n_doses_near, dose_mg, dur_h,
        interval_raw_h, interval_h, interval_method, pair_start, pair_end,
        n_supporting_gaps
      )
  } else {
    data.frame(id = numeric())
  }

  # Ensure subjects with observations but no nearby positive doses are retained
  # as explicitly unclassified rather than silently disappearing.
  regimen_core <- first_tdm %>%
    dplyr::select(id) %>%
    dplyr::left_join(regimen_core, by = "id")

  # Covariate/support state at the first TDM event.
  # Same-time conflicts should already have been resolved by validation prep.
  first_state <- df %>%
    dplyr::inner_join(first_tdm %>% dplyr::select(id, t1), by = "id") %>%
    dplyr::filter(evid == 0, abs(as.numeric(time) - t1) < 1e-8) %>%
    dplyr::arrange(id, outeq) %>%
    dplyr::group_by(id) %>%
    dplyr::slice(1L) %>%
    dplyr::ungroup() %>%
    dplyr::transmute(
      id,
      age = as.numeric(age),
      male = as.numeric(male),
      ht = as.numeric(ht),
      wt = as.numeric(wt),
      scr = as.numeric(scr),
      crcl = as.numeric(crcl),
      bsa = as.numeric(bsa),
      crcl_bsa = as.numeric(crcl_bsa),
      ecmo = as.numeric(ecmo),
      hd = as.numeric(hd),
      crrt = as.numeric(crrt),
      cvvh = as.numeric(cvvh),
      cvvhd = as.numeric(cvvhd),
      cvvhdf = as.numeric(cvvhdf),
      flow = as.numeric(flow),
      qb = as.numeric(qb)
    )

  obs_profile <- df %>%
    dplyr::filter(evid == 0, is.finite(out), outeq %in% c(1, 2)) %>%
    dplyr::group_by(id) %>%
    dplyr::summarise(
      n_plasma = sum(outeq == 1),
      n_elf = sum(outeq == 2),
      .groups = "drop"
    )

  out <- first_tdm %>%
    dplyr::select(id, t1) %>%
    dplyr::left_join(regimen_core, by = "id") %>%
    dplyr::left_join(first_state, by = "id") %>%
    dplyr::left_join(obs_profile, by = "id") %>%
    dplyr::left_join(REGIMEN_OVERRIDES, by = "id") %>%
    dplyr::mutate(
      n_doses_win = dplyr::coalesce(n_doses_win, 0L),
      n_doses_near = dplyr::coalesce(n_doses_near, 0L),
      n_plasma = dplyr::coalesce(n_plasma, 0L),
      n_elf = dplyr::coalesce(n_elf, 0L),

      regimen_override = !is.na(interval_h_override),

      # Clinical overrides are intentionally complete for dose, duration, and
      # interval so sparse exported histories cannot leave a partial regimen.
      dose_mg = dplyr::if_else(
        regimen_override, dose_mg_override, dose_mg
      ),
      dur_h = dplyr::if_else(
        regimen_override, dur_h_override, dur_h
      ),
      interval_h = dplyr::if_else(
        regimen_override, interval_h_override, interval_h
      ),
      interval_raw_h = dplyr::if_else(
        regimen_override, interval_h_override, interval_raw_h
      ),
      interval_method = dplyr::if_else(
        regimen_override, "clinical_override", interval_method
      ),

      regimen = fmt_regimen(dose_mg, interval_h, dur_h),
      eligible_mmopt =
        !is.na(interval_method) &
        is.finite(dose_mg) &
        dose_mg > 0 &
        is.finite(interval_h) &
        interval_h > 0 &
        is.finite(dur_h) &
        is.finite(crcl) &
        is.finite(hd) &
        is.finite(crrt) &
        is.finite(flow)
    ) %>%
    dplyr::select(
      -dose_mg_override, -dur_h_override, -interval_h_override
    ) %>%
    dplyr::arrange(id)

  out
}


# -----------------------------------------------------------------------------
# Per-sample design: the sample's own REAL dosing cycle (Decision 3a/5b)
#   From the last dose actually started at/before the sample to the next dose
#   actually started after it (full source record). Only if no later dose is
#   recorded does the cycle end at last dose + classified tau.
#   Template = the subject's analysis record (doses actually received, as
#   recorded); a placeholder row (out = -1) extends it to the cycle end when
#   needed, carrying the covariates in force at that time.
# -----------------------------------------------------------------------------
sample_opt_design <- function(sd, src_dose, obs_time, outeq, tau_fallback) {
  id <- sd$id[[1]]
  dose_t <- sort(unique(as.numeric(sd$time[sd$evid == 1 & is.finite(sd$dose) & sd$dose > 0])))
  prior <- dose_t[dose_t <= obs_time + 1e-9]
  if (!length(prior)) stop("ID ", id, ": no dose received before the sample at ", obs_time, " h.", call. = FALSE)
  c0 <- max(prior)
  nxt <- src_dose[src_dose > obs_time + 1e-9]
  if (length(nxt)) {
    w_end <- min(nxt); end_source <- "next dose given"
  } else {
    if (!is.finite(tau_fallback)) {
      stop("ID ", id, ": no dose recorded after the sample at ", obs_time,
           " h and no classified regimen interval to close the cycle.", call. = FALSE)
    }
    w_end <- max(obs_time, c0 + tau_fallback); end_source <- "no later dose recorded: last dose + tau"
  }
  if (!is.finite(w_end) || w_end - c0 < 2 * MMOPT_PREDINT) {
    stop("ID ", id, ": dosing cycle [", c0, ", ", w_end, "] h around the sample at ", obs_time,
         " h is too short to search.", call. = FALSE)
  }
  x <- as.data.frame(sd)
  last_eq <- max(c(-Inf, as.numeric(x$time[x$evid == 0 & x$outeq %in% outeq & x$out != -99])))
  if (w_end > last_eq) {
    ph <- x[x$evid == 0 & x$outeq %in% outeq, , drop = FALSE][1, , drop = FALSE]
    if (!nrow(ph)) stop("ID ", id, ": no outeq ", outeq, " row in the subject record.", call. = FALSE)
    ph$time <- w_end; ph$out <- -1; ph$cens <- "none"
    # Covariates on the placeholder = the record's values in force at w_end
    # (last row at or before w_end), so no row at that time disagrees.
    cov_cols <- setdiff(names(x), c("id", "evid", "time", "dur", "dose", "addl", "ii", "input",
                                    "out", "outeq", "cens", "c0", "c1", "c2", "c3"))
    src_row <- x[as.numeric(x$time) <= w_end + 1e-9, , drop = FALSE]
    src_row <- src_row[which.max(as.numeric(src_row$time)), , drop = FALSE]
    ph[, cov_cols] <- src_row[, cov_cols]
    x <- rbind(x, ph)
    x <- x[order(x$time, -x$evid), , drop = FALSE]
  }
  dose_row <- sd[sd$evid == 1 & abs(as.numeric(sd$time) - c0) < 1e-9 & is.finite(sd$dose) & sd$dose > 0, , drop = FALSE][1, ]
  list(data = x, window = c(c0, w_end), end_source = end_source,
       cycle_dose_mg = as.numeric(dose_row$dose), cycle_dur_h = as.numeric(dose_row$dur))
}


# Phase of a time within its real cycle (actual dose start, infusion length,
# next dose). Precedence: during > peak > trough > mid. A loading-dose cycle
# (dur = LD_DUR_H) has no trough (investigator rule, 2026-11-02): a peak is
# allowed (<=30 min after the 0.5 h infusion); later samples are mid-interval.
is_ld_cycle <- function(dur) is.finite(dur) & abs(dur - LD_DUR_H) < 1e-6

phase_in_cycle <- function(t, c0, dur, c_end) {
  end_inf <- c0 + dur
  dplyr::case_when(
    t < end_inf - 1e-9 ~ "During infusion",
    t <= end_inf + PHASE_BAND_HR + 1e-9 ~ "Peak",
    !is_ld_cycle(dur) & t >= c_end - PHASE_BAND_HR - 1e-9 ~ "Trough",
    TRUE ~ "Mid-interval")
}


# -----------------------------------------------------------------------------
# Population run -> 3-sample MMopt per real dosing cycle (native PM_opt)
# One row per unique optimum: id, outeq, obs_time, opt_rank, opt_time, phase.
# -----------------------------------------------------------------------------

run_subject_mmopt <- function(overwrite = FALSE) {
  assert_mmopt_packages()
  source_dat <- load_validation_data("source")
  analysis_dat <- load_validation_data("analysis")
  analysis_ids <- sort(unique(analysis_dat$standard_data$id))

  # The classified regimen supplies the label and the tau fallback only.
  reg <- derive_subject_regimens(source_dat) %>% dplyr::filter(id %in% analysis_ids)
  dir.create(VALID_OPT_DIR, recursive = TRUE, showWarnings = FALSE)
  if (file.exists(MMOPT_RESULT_FILE) && !overwrite) {
    stop("Per-sample MMopt output exists; rerun with --overwrite: ", MMOPT_RESULT_FILE, call. = FALSE)
  }
  readr::write_csv(reg, REGIMEN_FILE, na = "")

  ad <- as.data.frame(analysis_dat$standard_data)
  src_doses <- as.data.frame(source_dat$standard_data) %>%
    dplyr::filter(evid == 1, is.finite(dose), dose > 0)
  targets <- ad %>%
    dplyr::filter(evid == 0, is.finite(out), out != -99, outeq %in% c(1, 2)) %>%
    dplyr::distinct(id, outeq, time) %>%
    dplyr::transmute(id, outeq = as.numeric(outeq), obs_time = as.numeric(time),
                     compartment = dplyr::if_else(outeq == 1, "plasma", "ELF")) %>%
    dplyr::left_join(reg %>% dplyr::select(id, regimen, interval_classified_h = interval_h), by = "id") %>%
    dplyr::arrange(id, obs_time, outeq)
  # Occasions 1-3 only (Valid.R assign_occasions; Decisions 9b/10).
  occ <- assign_occasions(select_validation_samples(write_outputs = FALSE)$samples) %>%
    dplyr::select(id, sample_time, occasion)
  targets <- targets %>%
    dplyr::inner_join(occ, by = "id", relationship = "many-to-many") %>%
    dplyr::filter(abs(obs_time - sample_time) < 1e-6) %>%
    dplyr::select(-sample_time)
  n_all <- nrow(targets)
  targets <- targets %>% dplyr::filter(occasion %in% OCCASIONS_FIT)
  cat("Samples in occasions ", paste(range(OCCASIONS_FIT), collapse = "-"), ": ", nrow(targets),
      " of ", n_all, " (later occasions not optimized)\n", sep = "")

  pop_run <- load_mmopt_prior_run(VALID_OPT_POP_RUN)
  results <- vector("list", nrow(targets)); inputs <- list()
  n_redundant <- 0L; cache <- list()
  for (i in seq_len(nrow(targets))) {
    tg <- targets[i, , drop = FALSE]
    des <- sample_opt_design(ad[ad$id == tg$id, , drop = FALSE],
                             sort(unique(as.numeric(src_doses$time[src_doses$id == tg$id]))),
                             tg$obs_time, tg$outeq, tg$interval_classified_h)
    # one design per (subject, output, real dosing cycle); samples in the same
    # cycle share it
    key <- paste(tg$id, tg$outeq, format(des$window, digits = 15), collapse = "|")
    cat(sprintf("Validation MMopt %d/%d  ID=%s  OUTEQ=%d  occasion %d  sample=%.2f h  cycle %.2f-%.2f h%s\n",
                i, nrow(targets), tg$id, as.integer(tg$outeq), as.integer(tg$occasion), tg$obs_time,
                des$window[1], des$window[2], if (is.null(cache[[key]])) "" else "  (shared design)"))
    if (is.null(cache[[key]])) {
      inputs[[length(inputs) + 1L]] <- cbind(des$data, mmopt_outeq = tg$outeq, mmopt_cycle_start = des$window[1])
      cache[[key]] <- opt_data(pop_run, PM_data$new(des$data, quiet = TRUE), outeq = tg$outeq,
                               nsamp = VALID_OPT_NSAMP, allow_ties = TRUE,
                               label = paste0("validation ID ", tg$id, " cycle ", round(des$window[1], 2)),
                               mmInt = des$window)
    }
    opt <- cache[[key]]
    tt <- as.numeric(unlist(opt[paste0("sample", seq_len(VALID_OPT_NSAMP))]))
    keep <- c(TRUE, diff(tt) > MMOPT_PREDINT / 2)       # remove redundant (repeated) points
    n_redundant <- n_redundant + sum(!keep)
    tt <- tt[keep]
    results[[i]] <- data.frame(
      as.data.frame(tg)[rep(1L, length(tt)), , drop = FALSE], cycle_dose_start = des$window[1], cycle_end = des$window[2],
      cycle_end_source = des$end_source, cycle_length_h = des$window[2] - des$window[1],
      cycle_dose_mg = des$cycle_dose_mg, cycle_dur_h = des$cycle_dur_h,
      phase_bands_overlap = des$window[1] + des$cycle_dur_h + PHASE_BAND_HR >
        des$window[2] - PHASE_BAND_HR,
      opt_rank = seq_along(tt), opt_time = tt, opt_tad = tt - des$window[1],
      opt_phase = phase_in_cycle(tt, des$window[1], des$cycle_dur_h, des$window[2]),
      n_unique_optima = length(tt), bayes_risk = opt$bayes_risk,
      pop_run = VALID_OPT_POP_RUN, stringsAsFactors = FALSE)
  }
  out <- dplyr::bind_rows(results) %>% dplyr::arrange(id, obs_time, outeq, opt_rank)
  readr::write_csv(dplyr::bind_rows(inputs), MMOPT_INPUT_FILE, na = "")
  readr::write_csv(out, MMOPT_RESULT_FILE, na = "")

  per_sample <- dplyr::distinct(out, id, outeq, obs_time, .keep_all = TRUE)
  cat("\nPer-sample ", VALID_OPT_NSAMP, "-sample MMopt complete (pair ", VALID_OPT_PAIR, ")\n", sep = "")
  cat("  subjects / samples:        ", dplyr::n_distinct(out$id), " / ", nrow(per_sample), "\n", sep = "")
  cat("  designs (PM_opt calls):    ", length(cache), "\n", sep = "")
  cat("  plasma / ELF samples:      ", sum(per_sample$outeq == 1), " / ", sum(per_sample$outeq == 2), "\n", sep = "")
  cat("  cycle end = next dose:     ", sum(per_sample$cycle_end_source == "next dose given"), "\n", sep = "")
  cat("  cycle end = tau fallback:  ", sum(per_sample$cycle_end_source != "next dose given"), "\n", sep = "")
  cat("  redundant optima removed:  ", n_redundant, "\n", sep = "")
  cat("  unique optima:             ", nrow(out), "\n", sep = "")
  cat("  peak/trough bands overlap: ", sum(per_sample$phase_bands_overlap), " sample cycle(s) (LD transition; deferred)\n", sep = "")
  cat("\nOptimum phases (unique optima):\n")
  print(table(compartment = out$compartment, factor(out$opt_phase, levels = PHASE_LEVELS)))
  cat("  output: ", MMOPT_RESULT_FILE, "\n", sep = "")
  invisible(out)
}


# -----------------------------------------------------------------------------
# Observed samples vs their cycle's optima (real clock time)
#   nearest optimum; timing_window = Inside / Between / Outside (timing_group_of);
#   optimal = Inside; timing_group adds the optimum's phase for Inside samples.
#   The sample's own phase (same rule) is kept alongside.
# -----------------------------------------------------------------------------

build_timing_analysis <- function() {
  assert_mmopt_packages()
  if (!file.exists(MMOPT_RESULT_FILE)) {
    stop("Missing MMopt results. Run Valid_opt.R opt --overwrite first.", call. = FALSE)
  }
  df <- load_validation_data("analysis")$standard_data
  opt <- readr::read_csv(MMOPT_RESULT_FILE, show_col_types = FALSE) %>%
    # optimum phases re-derived with the current phase rule (no PM_opt rerun)
    dplyr::mutate(opt_phase = phase_in_cycle(opt_time, cycle_dose_start, cycle_dur_h, cycle_end))
  obs <- df %>%
    dplyr::filter(evid == 0, is.finite(out), out != -99, outeq %in% c(1, 2)) %>%
    dplyr::transmute(id, obs_time = as.numeric(time), out = as.numeric(out),
                     outeq = as.numeric(outeq), cens = as.character(cens))
  nearest <- opt %>%
    dplyr::mutate(diff_h = obs_time - opt_time) %>%
    dplyr::group_by(id, outeq, obs_time) %>%
    dplyr::slice_min(abs(diff_h), n = 1, with_ties = FALSE) %>%
    dplyr::ungroup()
  n_obs_all <- nrow(obs)
  timing <- obs %>%
    dplyr::inner_join(nearest, by = c("id", "outeq", "obs_time")) %>%
    dplyr::mutate(
      # downstream contract: interval_h / dur_h / dose_mg = the ACTUAL cycle
      interval_h = cycle_length_h, dur_h = cycle_dur_h, dose_mg = cycle_dose_mg,
      TAD = obs_time - cycle_dose_start,
      cycle_is_ld = is_ld_cycle(cycle_dur_h),
      sample_phase = phase_in_cycle(obs_time, cycle_dose_start, cycle_dur_h, cycle_end),
      sample_time_abs = opt_time, TAD_opt = opt_tad,
      timing_bias_h = diff_h, abs_timing_diff_h = abs(diff_h),
      timing_window = timing_group_of(abs_timing_diff_h, outeq),
      optimal = timing_window == GROUP_OPT,                 # single timing definition
      timing_group = dplyr::if_else(optimal, paste0(GROUP_OPT, ": ", tolower(opt_phase)), timing_window)
    ) %>%
    dplyr::arrange(id, obs_time, outeq)
  n_expected <- dplyr::n_distinct(paste(opt$id, opt$outeq, opt$obs_time))
  if (nrow(timing) != n_expected) {
    stop("Timing rows ", nrow(timing), " != optimized samples ", n_expected,
         " (rerun Valid_opt.R opt --overwrite).", call. = FALSE)
  }
  cat("Samples with optima (occasions ", paste(range(OCCASIONS_FIT), collapse = "-"), "): ", nrow(timing),
      " of ", n_obs_all, "\n", sep = "")
  summary <- timing %>%
    dplyr::count(occasion, compartment, timing_group, name = "n_obs") %>%
    dplyr::arrange(occasion, compartment, timing_group)
  by_phase <- timing %>% dplyr::count(occasion, compartment, sample_phase, optimal)
  dir.create(VALID_OPT_DIR, recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(timing, TIMING_FILE, na = "")
  readr::write_csv(summary, TIMING_SUMMARY_FILE, na = "")
  cat("\nTiming groups (real clock time to the nearest cycle optimum): plasma inside <= ", OPT_INSIDE_HR[["1"]],
      " h, ELF inside <= ", OPT_INSIDE_HR[["2"]], " h; outside > ", OPT_OUTSIDE_HR, " h; between otherwise\n", sep = "")
  print(as.data.frame(summary), row.names = FALSE)
  cat("\nSample's own phase x inside:\n")
  print(as.data.frame(by_phase), row.names = FALSE)
  cat("\nDistance to nearest optimum (h), by compartment:\n")
  print(timing %>% dplyr::group_by(occasion, compartment) %>%
          dplyr::summarise(n = dplyr::n(), median = stats::median(abs_timing_diff_h),
                           within_15min = sum(abs_timing_diff_h <= 0.25),
                           within_30min = sum(abs_timing_diff_h <= 0.5),
                           within_1h = sum(abs_timing_diff_h <= 1),
                           over_2h = sum(abs_timing_diff_h > OPT_OUTSIDE_HR), .groups = "drop"))
  cat("  timing rows: ", TIMING_FILE, "\n", sep = "")
  invisible(list(timing = timing, summary = summary))
}


# -----------------------------------------------------------------------------
# Error comparisons by sampling group (Decisions 11b/11c, 12b)
#   Groups (from valid_observed_timing.csv, occasions 1-3):
#     timing: Inside / Between / Outside (timing_group_of; header item 4)
#     phase:  the sample's own phase in its real cycle (Decision 11c)
#   Endpoints (posterior median, native $post of each cycles = 0 fit; only
#   uncensored, eligible samples are scored):
#     in_sample   - fit of occasion k (runs x01-x03) at that occasion's samples;
#                   group = the scored sample's own group
#   Forecast endpoints (Valid.R Decision 15; plasma-conditioned fits only). The
#   conditioning concentrations are read from each fit's own data file, so the
#   scored rows cannot disagree with what the fit saw:
#     fwd_plasma1   - run x21: first occasion-1 plasma -> LATER occasion-1 plasma
#     fwd_plasma2   - run x22: first two occasion-1 plasma -> LATER occasion-1 plasma
#     plasma_to_elf - run x31: all occasion-1 plasma -> occasion-1 ELF
#     occ1_to_occ2  - run x31: all occasion-1 plasma -> occasion-2 plasma
#   Group = Inside if ANY conditioning plasma concentration was inside (<= 0.5 h),
#   Outside if EVERY one was > 2 h from its nearest optimum, else Between;
#   phase = the conditioning phase if all share it, else "Multiple phases".
#   Error: sr_e = 200 (pred - obs) / (|pred| + |obs|); srMPE, srMAPE, srRMSE.
#   CIs: subject-cluster bootstrap. Timing groups: Outside - Inside with
#   Welch t (sr_e, |sr_e|) and F test on var(sr_e); Between counted (n_between),
#   not compared. Phase groups: descriptive.
# -----------------------------------------------------------------------------
GROUP_OPT <- "Inside"
GROUP_MID <- "Between"
GROUP_NONOPT <- "Outside"
timing_group_of <- function(d, outeq) {
  inside_hr <- unname(OPT_INSIDE_HR[as.character(outeq)])
  if (anyNA(inside_hr)) stop("timing_group_of: outeq must be 1 or 2.", call. = FALSE)
  dplyr::case_when(d <= inside_hr + 1e-9 ~ GROUP_OPT,
                   d > OPT_OUTSIDE_HR + 1e-9 ~ GROUP_NONOPT,
                   TRUE ~ GROUP_MID)
}
ERR_BOOT_R <- 2000L          # same as Tables.R MS_BOOT_R (one bootstrap for the paper)

post_median <- function(run) {
  p <- PM_load(run, path = PATHS$runs)$post$data
  if (is.null(p)) stop("Run ", run, " has no $post data.", call. = FALSE)
  as.data.frame(p) %>%
    dplyr::filter(tolower(as.character(icen)) == "median") %>%
    dplyr::transmute(id = as.numeric(id), ptime = as.numeric(time), outeq = as.numeric(outeq),
                     pred = as.numeric(pred))
}

# Attach the prediction at (id, time, outeq); every scored row must find one.
attach_pred <- function(d, run) {
  p <- post_median(run)
  out <- d %>% dplyr::left_join(p, by = c("id", "outeq"), relationship = "many-to-many") %>%
    dplyr::filter(abs(ptime - obs_time) < 1e-6) %>% dplyr::select(-ptime) %>%
    dplyr::distinct(id, outeq, obs_time, .keep_all = TRUE)
  if (nrow(out) != nrow(d)) {
    stop("Run ", run, ": ", nrow(d) - nrow(out), " scored sample(s) without a posterior prediction.", call. = FALSE)
  }
  out
}

build_error_rows <- function(base = VALID_OPT_VAL_RUN) {
  if (!file.exists(TIMING_FILE)) stop("Missing ", TIMING_FILE, ": run Valid_opt.R all first.", call. = FALSE)
  tm <- readr::read_csv(TIMING_FILE, show_col_types = FALSE) %>%
    dplyr::mutate(id = as.numeric(id), outeq = as.numeric(outeq),
                  grp_timing = timing_group_of(abs_timing_diff_h, outeq),
                  grp_phase = sample_phase)
  scored <- tm %>% dplyr::filter(cens == "none")
  rows <- list()
  # in-sample, occasions 1-3
  for (k in OCCASIONS_FIT) {
    d <- scored %>% dplyr::filter(occasion == k) %>%
      dplyr::select(id, outeq, compartment, obs_time, out, occasion, grp_timing, grp_phase)
    if (!nrow(d)) next
    rows[[length(rows) + 1L]] <- attach_pred(d, occasion_run(base, k)) %>%
      dplyr::mutate(endpoint = "in_sample", fit_run = occasion_run(base, k), cond_time = obs_time)
  }
  # Plasma-conditioned forecasts (Decision 15).
  cond_summary <- function(design) {
    f <- plasma_design_file(design)
    if (!file.exists(f)) stop("Missing ", f, ": run `valid fitplasma --pair=...` first.", call. = FALSE)
    fd <- readr::read_csv(f, show_col_types = FALSE)
    names(fd) <- tolower(names(fd))
    cd <- fd %>% dplyr::filter(evid == 0, is.finite(out), out != -99) %>%
      dplyr::transmute(id = as.numeric(id), outeq = as.numeric(outeq), cond_t = as.numeric(time))
    if (any(cd$outeq != 1)) stop(f, ": a conditioning observation is not plasma.", call. = FALSE)
    m <- cd %>% dplyr::inner_join(tm %>% dplyr::filter(occasion == 1, outeq == 1) %>%
                                    dplyr::select(id, outeq, obs_time, grp_timing, grp_phase),
                                  by = c("id", "outeq"), relationship = "many-to-many") %>%
      dplyr::filter(abs(obs_time - cond_t) < 1e-6) %>% dplyr::distinct(id, cond_t, .keep_all = TRUE)
    if (nrow(m) != nrow(cd)) stop(f, ": ", nrow(cd) - nrow(m), " conditioning concentration(s) not in occasion-1 plasma timing rows.", call. = FALSE)
    m %>% dplyr::group_by(id) %>%
      dplyr::summarise(cond_time = max(obs_time), n_cond = dplyr::n(),
                       grp_timing = if (any(grp_timing == GROUP_OPT)) GROUP_OPT
                                    else if (all(grp_timing == GROUP_NONOPT)) GROUP_NONOPT else GROUP_MID,
                       grp_phase = if (dplyr::n_distinct(grp_phase) == 1L) grp_phase[1] else "Multiple phases",
                       .groups = "drop")
  }
  add_rows <- function(d, run, ep) {
    if (!nrow(d)) return(invisible(NULL))
    rows[[length(rows) + 1L]] <<- attach_pred(d, run) %>% dplyr::mutate(endpoint = ep, fit_run = run)
  }
  pick <- function(occ, cmp, cs, later_only) {
    d <- scored %>% dplyr::filter(occasion == occ, compartment == cmp, id %in% cs$id) %>%
      dplyr::select(id, outeq, compartment, obs_time, out, occasion) %>%
      dplyr::inner_join(cs, by = "id")
    if (later_only) d <- d %>% dplyr::filter(obs_time > cond_time + 1e-6)
    d
  }
  for (ds in c("p1", "p12")) {
    cs <- cond_summary(ds)
    add_rows(pick(1, "plasma", cs, later_only = TRUE), plasma_run(base, ds),
             if (ds == "p1") "fwd_plasma1" else "fwd_plasma2")
  }
  cs <- cond_summary("pall")
  add_rows(pick(1, "ELF", cs, later_only = FALSE), plasma_run(base, "pall"), "plasma_to_elf")
  add_rows(pick(2, "plasma", cs, later_only = FALSE), plasma_run(base, "pall"), "occ1_to_occ2")
  dplyr::bind_rows(rows) %>%
    dplyr::mutate(sr_e = 200 * (pred - out) / (abs(pred) + abs(out)), pair = VALID_OPT_PAIR) %>%
    dplyr::filter(is.finite(sr_e))
}

boot_ci <- function(d, stat, R = ERR_BOOT_R, seed = 1234) {
  d <- as.data.frame(d)
  idx <- split(seq_len(nrow(d)), d$id)
  if (length(idx) < 2L) return(c(NA_real_, NA_real_))
  set.seed(seed)
  v <- replicate(R, stat(d[unlist(idx[sample.int(length(idx), replace = TRUE)], use.names = FALSE), , drop = FALSE]))
  as.numeric(stats::quantile(v, c(0.025, 0.975), na.rm = TRUE))
}

summarise_groups <- function(e, grouping) {
  col <- if (grouping == "timing") "grp_timing" else "grp_phase"
  e %>% dplyr::group_by(endpoint, compartment, group = .data[[col]]) %>%
    dplyr::group_modify(function(d, key) {
      ci_mpe <- boot_ci(d, function(z) mean(z$sr_e))
      ci_mape <- boot_ci(d, function(z) mean(abs(z$sr_e)))
      tibble::tibble(n_obs = nrow(d), n_subjects = dplyr::n_distinct(d$id),
                     srMPE = mean(d$sr_e), srMPE_lo = ci_mpe[1], srMPE_hi = ci_mpe[2],
                     srMAPE = mean(abs(d$sr_e)), srMAPE_lo = ci_mape[1], srMAPE_hi = ci_mape[2],
                     srRMSE = sqrt(mean(d$sr_e^2)))
    }) %>% dplyr::ungroup() %>% dplyr::mutate(grouping = grouping, pair = VALID_OPT_PAIR)
}

test_timing_groups <- function(e) {
  e %>% dplyr::group_by(endpoint, compartment) %>%
    dplyr::group_modify(function(d, key) {
      o <- d$sr_e[d$grp_timing == GROUP_OPT]; n <- d$sr_e[d$grp_timing == GROUP_NONOPT]
      ok <- length(o) >= 2 && length(n) >= 2
      p <- function(f) if (is.null(f)) NA_real_ else f$p.value
      tw <- if (ok) tryCatch(stats::t.test(n, o), error = function(e) NULL) else NULL
      ta <- if (ok) tryCatch(stats::t.test(abs(n), abs(o)), error = function(e) NULL) else NULL
      fv <- if (ok) tryCatch(stats::var.test(n, o), error = function(e) NULL) else NULL
      diff <- function(z, f) {
        a <- z$sr_e[z$grp_timing == GROUP_OPT]; b <- z$sr_e[z$grp_timing == GROUP_NONOPT]
        if (!length(a) || !length(b)) NA_real_ else f(b) - f(a)
      }
      ci1 <- if (ok) boot_ci(d, function(z) diff(z, mean)) else c(NA_real_, NA_real_)
      ci2 <- if (ok) boot_ci(d, function(z) diff(z, function(x) mean(abs(x)))) else c(NA_real_, NA_real_)
      tibble::tibble(n_optimal = length(o), n_nonoptimal = length(n), n_between = sum(d$grp_timing == GROUP_MID),
                     srMPE_diff = if (ok) mean(n) - mean(o) else NA_real_, srMPE_diff_lo = ci1[1], srMPE_diff_hi = ci1[2],
                     srMPE_welch_p = p(tw),
                     srMAPE_diff = if (ok) mean(abs(n)) - mean(abs(o)) else NA_real_, srMAPE_diff_lo = ci2[1],
                     srMAPE_diff_hi = ci2[2], srMAPE_welch_p = p(ta),
                     var_ratio_non_over_opt = if (ok) stats::var(n) / stats::var(o) else NA_real_, var_F_p = p(fv))
    }) %>% dplyr::ungroup() %>% dplyr::mutate(pair = VALID_OPT_PAIR)
}

# Legacy Run 15 vs Run 21 (R1-M3; Decision 14b): the same samples and
# endpoints scored with the 15xx and 22xx occasion/conditioning fits. Pair
# 21-22's timing file fixes the sample set; groups are not used here.
# Paired difference per sample: |sr_e| Run 15 - |sr_e| Run 21 (positive =
# Run 15 worse); patient-bootstrap 95% CI.
compare_run15_run21 <- function() {
  assert_mmopt_packages()
  configure_pair("21-22")
  a <- build_error_rows(22L); b <- build_error_rows(15L)
  key <- c("endpoint", "id", "outeq", "obs_time", "cond_time")
  m <- dplyr::inner_join(
    a %>% dplyr::select(dplyr::all_of(key), compartment, out, pred21 = pred, sr21 = sr_e),
    b %>% dplyr::select(dplyr::all_of(key), pred15 = pred, sr15 = sr_e), by = key)
  if (nrow(m) != nrow(a) || nrow(m) != nrow(b)) {
    stop("Run 15 and Run 21 scored different samples (", nrow(a), " vs ", nrow(b), ").", call. = FALSE)
  }
  m <- m %>% dplyr::mutate(d_abs = abs(sr15) - abs(sr21))
  out <- m %>% dplyr::group_by(endpoint, compartment) %>%
    dplyr::group_modify(function(d, k) {
      ci <- boot_ci(d, function(z) mean(z$d_abs))
      tibble::tibble(n_obs = nrow(d), n_subjects = dplyr::n_distinct(d$id),
                     srMPE_21 = mean(d$sr21), srMPE_15 = mean(d$sr15),
                     srMAPE_21 = mean(abs(d$sr21)), srMAPE_15 = mean(abs(d$sr15)),
                     srMAPE_diff_15_minus_21 = mean(d$d_abs), diff_lo = ci[1], diff_hi = ci[2])
    }) %>% dplyr::ungroup()
  f <- file.path(PATHS$generated, "run15", "run15_vs_run21_errors.csv")
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(m, f, na = "")
  readr::write_csv(out, sub("errors.csv$", "summary.csv", f), na = "")
  cat("\nRun 15 (legacy support) vs Run 21: same samples, same occasion design\n")
  cat("  srMAPE difference = Run 15 - Run 21 (positive = Run 15 worse); patient-bootstrap 95% CI\n")
  print(as.data.frame(out), row.names = FALSE, digits = 3)
  cat("  written: ", f, "\n", sep = "")
  invisible(out)
}

build_error_comparisons <- function() {
  assert_mmopt_packages()
  e <- build_error_rows()
  summ <- dplyr::bind_rows(summarise_groups(e, "timing"), summarise_groups(e, "phase"))
  tests <- test_timing_groups(e)
  dir.create(VALID_OPT_DIR, recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(e, ERR_FILE, na = "")
  readr::write_csv(summ, ERR_SUMMARY_FILE, na = "")
  readr::write_csv(tests, ERR_TESTS_FILE, na = "")
  cat("\nScored observations by endpoint (pair ", VALID_OPT_PAIR, ")\n", sep = "")
  print(as.data.frame(dplyr::count(e, endpoint, compartment)), row.names = FALSE)
  cat("\nTiming groups (Inside / Between / Outside): sr errors with subject-bootstrap 95% CI\n")
  print(as.data.frame(summ %>% dplyr::filter(grouping == "timing") %>% dplyr::select(-grouping, -pair)),
        row.names = FALSE, digits = 3)
  cat("\nOutside - Inside (Welch t; F test; subject-bootstrap CI; Between not compared)\n")
  print(as.data.frame(tests %>% dplyr::select(-pair)), row.names = FALSE, digits = 3)
  cat("\nPhase groups (descriptive)\n")
  print(as.data.frame(summ %>% dplyr::filter(grouping == "phase") %>% dplyr::select(-grouping, -pair)),
        row.names = FALSE, digits = 3)
  cat("  written: ", ERR_FILE, "\n           ", ERR_SUMMARY_FILE, "\n           ", ERR_TESTS_FILE, "\n", sep = "")
  invisible(list(errors = e, summary = summ, tests = tests))
}


# -----------------------------------------------------------------------------
# Checks / audit
# -----------------------------------------------------------------------------

check_valid_opt <- function() {
  source_dat <- load_validation_data("source")
  ids <- sort(unique(load_validation_data("analysis")$standard_data$id))
  reg <- derive_subject_regimens(source_dat) %>% dplyr::filter(id %in% ids)
  cat("MEM validation per-sample MMopt check\n")
  cat("  version:                    ", VERSION, "\n", sep = "")
  cat("  analysis subjects:          ", length(ids), "\n", sep = "")
  cat("  samples:                    Valid.R per-sample eligibility (CRRT, HD 72 h)\n")
  cat("  design:                     ", VALID_OPT_NSAMP, "-sample MMopt per sample's real dosing cycle\n", sep = "")
  cat("  timing groups:              inside plasma <= ", OPT_INSIDE_HR[["1"]], " h, ELF <= ", OPT_INSIDE_HR[["2"]],
      " h; outside > ", OPT_OUTSIDE_HR, " h; phase bands ", PHASE_BAND_HR * 60, " min\n", sep = "")
  cat("  regimen classified:         ", sum(!is.na(reg$regimen)), " (label and tau fallback only)\n", sep = "")
  cat("  pair ", VALID_OPT_PAIR, ": Run ", VALID_OPT_POP_RUN, " supplies MMopt (prior-weighted); Run ",
      VALID_OPT_VAL_RUN, " supplies Bayesian predictions.\n", sep = "")
  invisible(reg)
}


# -----------------------------------------------------------------------------
# CLI   (--pair=1500-15 | 21-22 | 23-24 | 25-26; default 21-22)
# -----------------------------------------------------------------------------

run_cli <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  command <- if (length(args)) tolower(args[[1L]]) else "check"
  overwrite <- "--overwrite" %in% args
  pair_arg <- grep("^--pair=", args, value = TRUE)
  configure_pair(if (length(pair_arg) == 1L) sub("^--pair=", "", pair_arg) else VALID_OPT_REFERENCE_PAIR)
  cat("Valid_opt pair ", VALID_OPT_PAIR, " -> ", VALID_OPT_DIR, "\n", sep = "")

  if (command == "check") {
    check_valid_opt()
  } else if (command == "opt") {
    run_subject_mmopt(overwrite = overwrite)
  } else if (command == "timing") {
    build_timing_analysis()
  } else if (command == "errors") {
    build_error_comparisons()
  } else if (command == "compare15") {
    compare_run15_run21()
  } else if (command == "all") {
    check_valid_opt()
    run_subject_mmopt(overwrite = overwrite)
    build_timing_analysis()
  } else {
    stop(
      paste0(
        "Usage: Valid_opt.R [check | opt --overwrite | timing | all --overwrite | errors | compare15] ",
        "[--pair=1500-15|21-22|23-24|25-26]"
      ),
      call. = FALSE
    )
  }
}


if (sys.nframe() == 0L) run_cli()
