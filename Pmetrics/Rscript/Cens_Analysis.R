# =============================================================================
# MEM_mmopt_public :: source-censoring sensitivity analysis
# Run 23 = fresh NPAG refit of the exact Run 21 model/data, with audited ELF
# rows patched from the current pipeline and CENS=1 (Pmetrics "bloq").
# Fit controls intentionally match Run 21 exactly: 5000 initial points,
# 2000 cycles, seed 1234. Run 21 is the reference/parent analysis, NOT a
# Pmetrics prior, because prior=21 would initialize from Run 21 support points
# rather than the required 5000 initial points.
# =============================================================================

source("Pmetrics/Rscript/Analysis.R")

CENS_VERSION <- "0.1.1"
CENS_PARENT_RUN <- 21
CENS_RUN <- 23
CENS_PIPELINE_FILE <- file.path("Pmetrics", "private", "raw", "old_mem_export.csv")
CENS_PREP_SCRIPT <- file.path("Pmetrics", "private", "Prepare_Local_Data.R")
CENS_OUTPUT_DIR <- file.path(PATHS$generated, "cens_analysis")
CENS_PATCH_AUDIT <- file.path(CENS_OUTPUT_DIR, "run23_censor_patch_audit.csv")
TIME_TOL <- 1e-5

# Cross-checked against mem1_outeq2_minus99_audit.csv and the current
# old_mem_export.csv. The pipeline OUT is re-read at runtime and must match the
# audited value. Four audited BAL-BLQ rows belong to IDs excluded by the exact
# Run 21 Prepare_Local_Data.R rules and therefore are intentionally not patched.
CENS_TARGETS_FILE <- file.path("Pmetrics", "private", "adjudication", "cens_run23_patch_targets.csv")
CENS_EXCLUDED_FILE <- file.path("Pmetrics", "private", "adjudication", "cens_run23_expected_excluded.csv")
read_cens_adjudications <- function() {
  if (!file.exists(CENS_TARGETS_FILE) || !file.exists(CENS_EXCLUDED_FILE)) {
    stop("Missing local Run 23 censor adjudication sidecars under Pmetrics/private/adjudication/", call. = FALSE)
  }
  targets <- utils::read.csv(CENS_TARGETS_FILE, stringsAsFactors = FALSE)
  expected <- c("original_id", "time", "reason", "expected_pipeline_out", "expected_urea_cens")
  if (!identical(names(targets), expected) || nrow(targets) != 21L ||
      anyNA(targets) || anyDuplicated(targets[c("original_id", "time")])) {
    stop("Invalid local Run 23 censor adjudication sidecar", call. = FALSE)
  }
  excluded <- utils::read.csv(CENS_EXCLUDED_FILE, stringsAsFactors = FALSE)
  if (!identical(names(excluded), "original_id") || nrow(excluded) != 4L ||
      anyNA(excluded$original_id) || anyDuplicated(excluded$original_id)) {
    stop("Invalid local Run 23 excluded-ID sidecar", call. = FALSE)
  }
  list(targets = targets, excluded = as.integer(excluded$original_id))
}

num <- function(x) suppressWarnings(as.numeric(x))

load_prepare_local_env <- function() {
  if (!file.exists(CENS_PREP_SCRIPT)) {
    stop("Missing canonical local-preparation script: ", CENS_PREP_SCRIPT, call. = FALSE)
  }
  e <- new.env(parent = globalenv())
  sys.source(CENS_PREP_SCRIPT, envir = e)
  needed <- c("RAW_FILE", "EXCLUDE_IDS", "read_mem1")
  missing <- needed[!vapply(needed, exists, logical(1), envir = e, inherits = FALSE)]
  if (length(missing)) {
    stop("Prepare_Local_Data.R missing object(s): ", paste(missing, collapse = ", "), call. = FALSE)
  }
  e
}

build_run21_id_map <- function() {
  e <- load_prepare_local_env()
  x <- e$read_mem1(e$RAW_FILE)
  x$ID <- suppressWarnings(as.integer(x$ID))
  x$OUT <- num(x$OUT)
  x$TIME <- num(x$TIME)

  # Exact rules from Prepare_Local_Data.R, used only to recover the original-ID
  # -> synthetic-ID mapping for the already-prepared Run 21 dataset.
  x <- x[!x$ID %in% e$EXCLUDE_IDS, , drop = FALSE]
  by_id <- split(seq_len(nrow(x)), x$ID)
  keep <- vapply(
    by_id,
    function(ii) !all(x$OUT[ii] == -99, na.rm = FALSE),
    logical(1L)
  )
  keep_ids <- as.integer(names(keep)[keep])
  x <- x[x$ID %in% keep_ids, , drop = FALSE]

  old_ids <- sort(unique(x$ID))
  data.frame(
    original_id = old_ids,
    synthetic_id = seq_along(old_ids),
    stringsAsFactors = FALSE
  )
}

read_pipeline_elf <- function() {
  if (!file.exists(CENS_PIPELINE_FILE)) {
    stop("Missing pipeline MEM export: ", CENS_PIPELINE_FILE, call. = FALSE)
  }
  x <- utils::read.csv(
    CENS_PIPELINE_FILE,
    na.strings = c(".", "", "NA"),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  required <- c("ID", "EVID", "TIME_HR_RELATIVE", "OUT", "OUTEQ", "UREA_CENS")
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    stop("Pipeline MEM export missing column(s): ", paste(missing, collapse = ", "), call. = FALSE)
  }
  for (nm in required) x[[nm]] <- num(x[[nm]])
  x
}

build_cens_run23_data <- function(write_audit = TRUE) {
  load_packages()

  # Start from the exact data object used by Analysis.R / Run 21.
  base <- load_model_data()
  df <- base$standard_data
  required <- c("id", "evid", "time", "out", "outeq", "cens")
  missing <- setdiff(required, names(df))
  if (length(missing)) {
    stop("Run 21 standardized data missing column(s): ", paste(missing, collapse = ", "), call. = FALSE)
  }

  id_map <- build_run21_id_map()
  adjudications <- read_cens_adjudications()
  targets <- merge(adjudications$targets, id_map, by = "original_id", all.x = TRUE, sort = FALSE)

  excluded_targets <- targets$original_id[is.na(targets$synthetic_id)]
  expected_excluded <- adjudications$excluded
  if (!identical(sort(unique(as.integer(excluded_targets))), expected_excluded)) {
    stop(
      "Unexpected audited target exclusion set. Expected: ",
      paste(expected_excluded, collapse = ", "),
      "; observed: ",
      paste(sort(unique(excluded_targets)), collapse = ", "),
      call. = FALSE
    )
  }

  targets <- targets[!is.na(targets$synthetic_id), , drop = FALSE]
  if (nrow(targets) != 17L) {
    stop("Expected 17 Run-21-eligible censor patches; found ", nrow(targets), ".", call. = FALSE)
  }

  pipe <- read_pipeline_elf()
  audit <- vector("list", nrow(targets))

  for (i in seq_len(nrow(targets))) {
    t <- targets[i, , drop = FALSE]

    pidx <- which(
      pipe$ID == t$original_id &
      pipe$EVID == 0 &
      pipe$OUTEQ == 5 &
      abs(pipe$TIME_HR_RELATIVE - t$time) <= TIME_TOL
    )
    if (length(pidx) != 1L) {
      stop(
        "Expected exactly one pipeline ELF match for original ID ", t$original_id,
        " at time ", t$time, "; found ", length(pidx), ".",
        call. = FALSE
      )
    }

    pout <- pipe$OUT[pidx]
    puc <- pipe$UREA_CENS[pidx]
    if (!is.finite(pout)) {
      stop("Pipeline ELF OUT is non-finite for original ID ", t$original_id, ".", call. = FALSE)
    }
    if (abs(pout - t$expected_pipeline_out) > 1e-8) {
      stop(
        "Pipeline ELF value drift for original ID ", t$original_id,
        " at time ", t$time, ": expected ", t$expected_pipeline_out,
        ", observed ", pout, ".",
        call. = FALSE
      )
    }
    if (!isTRUE(all.equal(as.numeric(puc), as.numeric(t$expected_urea_cens)))) {
      stop(
        "UREA_CENS drift for original ID ", t$original_id,
        " at time ", t$time, ".",
        call. = FALSE
      )
    }

    didx <- which(
      num(df$id) == t$synthetic_id &
      num(df$evid) == 0 &
      num(df$outeq) == 2 &
      abs(num(df$time) - t$time) <= TIME_TOL
    )
    if (length(didx) != 1L) {
      stop(
        "Expected exactly one Run 21 ELF row for synthetic ID ", t$synthetic_id,
        " (original ID ", t$original_id, ") at time ", t$time,
        "; found ", length(didx), ".",
        call. = FALSE
      )
    }
    if (!isTRUE(all.equal(num(df$out[didx]), -99))) {
      stop(
        "Run 21 target OUT is not -99 for original ID ", t$original_id,
        " at time ", t$time, ".",
        call. = FALSE
      )
    }

    old_cens <- as.character(df$cens[didx])
    df$out[didx] <- pout
    df$cens[didx] <- "bloq"  # numeric CENS=+1 in Pmetrics standardized form

    audit[[i]] <- data.frame(
      original_id = t$original_id,
      synthetic_id = t$synthetic_id,
      time = t$time,
      reason = t$reason,
      old_out = -99,
      pipeline_elf_out = pout,
      pipeline_urea_cens = puc,
      old_cens = old_cens,
      new_cens = "bloq",
      stringsAsFactors = FALSE
    )
  }

  audit <- do.call(rbind, audit)
  if (nrow(audit) != 17L || sum(audit$reason == "BAL_BLQ") != 15L || sum(audit$reason == "UREA_CENS") != 2L) {
    stop("Run 23 patch composition is not 15 BAL_BLQ + 2 UREA_CENS rows.", call. = FALSE)
  }

  if (write_audit) {
    dir.create(CENS_OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(audit, CENS_PATCH_AUDIT, row.names = FALSE, na = "")
  }

  list(
    data = PM_data$new(df),
    data_frame = df,
    audit = audit,
    excluded_audited_targets = expected_excluded
  )
}

check_cens_analysis <- function() {
  x <- build_cens_run23_data(write_audit = TRUE)
  PM_load(CENS_PARENT_RUN, path = PATHS$runs)

  cat("MEM source-censoring sensitivity check\n")
  cat("  version:                 ", CENS_VERSION, "\n", sep = "")
  cat("  reference Run21:         ", CENS_PARENT_RUN, "\n", sep = "")
  cat("  initialization:          fresh NPAG, 5000 points (no prior=21)\n")
  cat("  output run:              ", CENS_RUN, "\n", sep = "")
  cat("  Run 21 eligible patches: ", nrow(x$audit), "\n", sep = "")
  cat("    BAL BLQ:                ", sum(x$audit$reason == "BAL_BLQ"), "\n", sep = "")
  cat("    UREA_CENS=1:            ", sum(x$audit$reason == "UREA_CENS"), "\n", sep = "")
  cat("  audited but Run21-excluded IDs: ",
      paste(x$excluded_audited_targets, collapse = ", "), "\n", sep = "")
  cat("  patch audit:             ", CENS_PATCH_AUDIT, "\n", sep = "")
  invisible(x)
}

fit_cens_analysis <- function(overwrite = FALSE) {
  x <- build_cens_run23_data(write_audit = TRUE)
  mod <- build_model()
  PM_load(CENS_PARENT_RUN, path = PATHS$runs)
  dir.create(PATHS$runs, recursive = TRUE, showWarnings = FALSE)

  cat("\nRUN 23 SOURCE-CENSORING SENSITIVITY FIT\n")
  cat("  reference: Run ", CENS_PARENT_RUN, " (same model/settings; not used as prior)\n", sep = "")
  cat("  output:    Run ", CENS_RUN, "\n", sep = "")
  cat("  patches:   ", nrow(x$audit), " ELF observations -> CENS=1/bloq\n", sep = "")
  cat("  cycles:    ", FIT_CYCLES, "\n", sep = "")
  cat("  points:    ", FIT_POINTS, "\n", sep = "")
  cat("  seed:      ", FIT_SEED, "\n", sep = "")
  cat("  algorithm: ", FIT_ALGORITHM, "\n\n", sep = "")

  mod$fit(
    data = x$data,
    path = PATHS$runs,
    run = CENS_RUN,
    cycles = FIT_CYCLES,
    points = FIT_POINTS,
    seed = FIT_SEED,
    algorithm = FIT_ALGORITHM,
    idelta = FIT_IDELTA,
    overwrite = overwrite
  )
}

# -----------------------------------------------------------------------------
# Run 27 (investigator, 2026-11-04): the published Run 15 model with V2 replaced
# by PEN = K12*V/(K21*V2), the steady-state ELF:plasma ratio, bounded [0, 2.5]
# (investigator: widened from 1.5 so all Run 15 points start inside; max 2.4)
# (build_model("pen")). Data = Run 23 (17 ELF rows censored). Initial support =
# Run 15's 23 points with PEN computed from each point's K12, K21, V, V2. NPAG,
# 2000 cycles; gamma estimated from the default start, as in Runs 21/23.
# -----------------------------------------------------------------------------
RUN27 <- 27L
RUN27_PRIOR_FILE <- file.path(PATHS$generated, "run27_prior", "run27_initial_support.csv")
RUN27_PEN_RANGE <- c(0, 2.5)
RUN27_K12_MIN <- 0.01
RUN27_PARAMS <- c("CL1", "CL2", "CL3", "V", "K12", "K21", "PEN", "pwr")

build_run27_prior <- function(write = TRUE) {
  load_packages()
  if (!file.exists(RUN15_PRIOR_FILE)) {
    stop("Missing ", RUN15_PRIOR_FILE, ": run `bash mem.sh analysis export15` first.", call. = FALSE)
  }
  th <- utils::read.csv(RUN15_PRIOR_FILE)
  if (!all(MODEL_PARAMS_2CMT %in% names(th))) stop("Run 15 prior lacks 2cmt parameters.", call. = FALSE)
  th$PEN <- th$K12 * th$V / (th$K21 * th$V2)
  bad <- !is.finite(th$PEN) | th$PEN < RUN27_PEN_RANGE[1] | th$PEN > RUN27_PEN_RANGE[2] | th$K12 < RUN27_K12_MIN
  cat("Run 27 initial support from Run 15: ", nrow(th), " points; PEN ",
      signif(min(th$PEN), 3), "-", signif(max(th$PEN), 3), "; K12 min ", signif(min(th$K12), 3), "\n", sep = "")
  if (any(bad)) {
    stop(sum(bad), " Run 15 point(s) fall outside the Run 27 box (PEN ", RUN27_PEN_RANGE[1], "-",
         RUN27_PEN_RANGE[2], ", K12 >= ", RUN27_K12_MIN, "): PEN = ",
         paste(signif(th$PEN[bad], 3), collapse = ", "), "; K12 = ", paste(signif(th$K12[bad], 3), collapse = ", "),
         ". Decide how to handle them before fitting.", call. = FALSE)
  }
  out <- th[, RUN27_PARAMS]
  if (write) {
    dir.create(dirname(RUN27_PRIOR_FILE), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(out, RUN27_PRIOR_FILE, row.names = FALSE)
    cat("  prior file: ", RUN27_PRIOR_FILE, "\n", sep = "")
  }
  invisible(out)
}

check_run27 <- function() {
  x <- build_cens_run23_data(write_audit = FALSE)
  build_run27_prior(write = TRUE)
  build_model("pen")
  d <- x$data_frame
  cat("  data: Run 23 (", length(unique(d$id)), " subjects; ", sum(x$audit$new_cens == "bloq"),
      " censored ELF rows patched)\n", sep = "")
  cat("  fit: NPAG, ", FIT_CYCLES, " cycles, seed ", FIT_SEED, ", idelta ", FIT_IDELTA,
      "; gamma estimated (start 2)\n", sep = "")
  cat("  run 27 exists: ", dir.exists(file.path(PATHS$runs, RUN27)), "\n", sep = "")
  invisible(TRUE)
}

fit_run27 <- function(overwrite = FALSE) {
  if (dir.exists(file.path(PATHS$runs, RUN27)) && !overwrite) {
    stop("Run 27 exists; use --overwrite.", call. = FALSE)
  }
  x <- build_cens_run23_data(write_audit = FALSE)
  build_run27_prior(write = TRUE)
  mod <- build_model("pen")
  prior_abs <- normalizePath(RUN27_PRIOR_FILE, winslash = "/", mustWork = TRUE)
  cat("\nRUN 27 FIT (Run 15 model, PEN replaces V2; Run 23 data)\n")
  cat("  prior file: ", prior_abs, "\n", sep = "")
  cat("  cycles ", FIT_CYCLES, ", seed ", FIT_SEED, ", idelta ", FIT_IDELTA, ", ", FIT_ALGORITHM, "\n\n", sep = "")
  mod$fit(
    data = x$data,
    path = PATHS$runs,
    run = RUN27,
    cycles = FIT_CYCLES,
    prior = prior_abs,
    seed = FIT_SEED,
    algorithm = FIT_ALGORITHM,
    idelta = FIT_IDELTA,
    overwrite = overwrite
  )
}

load_cens_run <- function() {
  load_packages()
  PM_load(CENS_RUN, path = PATHS$runs)
}

run_cens_analysis_cli <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  command <- if (length(args)) tolower(args[[1L]]) else "check"
  overwrite <- "--overwrite" %in% args

  if (command == "check") check_cens_analysis()
  else if (command == "fit") fit_cens_analysis(overwrite = overwrite)
  else if (command == "check27") check_run27()
  else if (command == "fit27") fit_run27(overwrite = overwrite)
  else stop("Usage: Cens_Analysis.R [check | fit --overwrite | check27 | fit27 [--overwrite]]", call. = FALSE)
}

if (sys.nframe() == 0L) run_cens_analysis_cli()
