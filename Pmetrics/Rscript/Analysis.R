# =============================================================================
# MEM_mmopt_public :: manuscript model refit
# R 4.6.1 / Pmetrics 3.2.6
# =============================================================================

VERSION <- "0.5.0"
REQUIRED_R_VERSION <- "4.6.1"
REQUIRED_PMETRICS_VERSION <- "3.2.6"

PATHS <- list(
  src = "Pmetrics/src",
  sim = "Pmetrics/Sim",
  runs = "Pmetrics/Runs",
  generated = "Pmetrics/generated",
  tables = "Manuscript/Tables",
  figures = "Manuscript/Figures"
)

DATA_FILE <- file.path(PATHS$src, "MEM1.csv")
FIT_RUN <- 21
FIT_ALGORITHM <- "NPAG"
FIT_SEED <- 1234
FIT_CYCLES <- 2000
FIT_POINTS <- 5000
FIT_IDELTA <- 0.5

stopifnot(
  FIT_SEED == 1234,
  FIT_CYCLES >= 2000,
  FIT_POINTS >= 2000
)

assert_environment <- function() {
  r_version <- paste(R.version$major, R.version$minor, sep = ".")
  if (!identical(r_version, REQUIRED_R_VERSION)) {
    stop("Requires R ", REQUIRED_R_VERSION, "; running ", r_version, ".", call. = FALSE)
  }
  if (!requireNamespace("Pmetrics", quietly = TRUE)) stop("Pmetrics is not installed.", call. = FALSE)
  pmetrics_version <- as.character(utils::packageVersion("Pmetrics"))
  if (!identical(pmetrics_version, REQUIRED_PMETRICS_VERSION)) {
    stop("Requires Pmetrics ", REQUIRED_PMETRICS_VERSION, "; running ", pmetrics_version, ".", call. = FALSE)
  }
  invisible(TRUE)
}

load_packages <- function() {
  assert_environment()
  suppressPackageStartupMessages({
    library(Pmetrics)
    library(dplyr)
  })
  invisible(TRUE)
}

load_model_data <- function() {
  load_packages()
  if (!file.exists(DATA_FILE)) stop("Missing prepared model data: ", DATA_FILE, call. = FALSE)
  dat <- PM_data$new(DATA_FILE)
  PM_data$new(dat$standard_data, loq = c(0, 0))
}

# Final fitted gamma per output equation of an existing run, read from that
# run's native outputs/cycles.csv (last row; columns gamlam.0 = outeq 1,
# gamlam.1 = outeq 2). Returns c(`1` = ..., `2` = ...).
read_final_gamma <- function(run) {
  f <- file.path(PATHS$runs, as.character(run), "outputs", "cycles.csv")
  if (!file.exists(f)) stop("Missing cycles.csv for Run ", run, ": ", f, call. = FALSE)
  cyc <- utils::read.csv(f, check.names = FALSE)
  cols <- c("gamlam.0", "gamlam.1")
  if (!nrow(cyc) || !all(cols %in% names(cyc))) {
    stop("Run ", run, " cycles.csv lacks columns ", paste(cols, collapse = ", "),
         "; found: ", paste(names(cyc), collapse = ", "), call. = FALSE)
  }
  g <- as.numeric(unlist(cyc[nrow(cyc), cols]))
  if (length(g) != 2L || any(!is.finite(g)) || any(g <= 0)) {
    stop("Run ", run, " final gamma is not two finite positive values: ",
         paste(g, collapse = ", "), call. = FALSE)
  }
  stats::setNames(g, c("1", "2"))
}

# Model structures (identical CLT/Ke, outputs and error polynomial):
#   "2cmt": Runs 21/23 (and validations 22/24).
#   "pen" : Run 27 = 2cmt with V2 replaced by PEN, the steady-state ELF:plasma
#           ratio (PEN = K12*V/(K21*V2), so ELF = X2*K21*PEN/(K12*V)). PEN in
#           [0, 2.5] (covers all Run 15 points, max 2.4); K12 >= 0.01 so the ELF output is always defined.
#   "3cmt": Run 25 (and validation 26) = 2cmt + one additional peripheral
#           exchange compartment X[3] with K13, K31 ~ ab(0, 10). X[3] is not an
#           output and has no volume; it only allows an additional exponential
#           phase in the central (plasma) disposition.
# gamma = NULL      : error model starts at 2 and is estimated (Runs 21/23).
# gamma = c(`1`, `2`), fix_gamma = TRUE : fixed at those values (cycles = 0
#   validation runs; Pmetrics 3.2.6 POSTPROB never estimates gamma).
# gamma = c(`1`, `2`), fix_gamma = FALSE: estimated, starting there (Run 25).
MODEL_STRUCTURES <- c("2cmt", "3cmt", "pen")

build_model <- function(structure = "2cmt", gamma = NULL, fix_gamma = FALSE) {
  load_packages()
  structure <- match.arg(structure, MODEL_STRUCTURES)

  if (!is.null(gamma)) {
    if (!identical(sort(names(gamma)), c("1", "2")) ||
        any(!is.finite(gamma)) || any(gamma <= 0)) {
      stop("gamma must be c(`1` = <plasma>, `2` = <ELF>), finite and > 0.", call. = FALSE)
    }
  } else if (isTRUE(fix_gamma)) {
    stop("fix_gamma = TRUE requires gamma.", call. = FALSE)
  }
  err_initial <- if (is.null(gamma)) c(`1` = 2, `2` = 2) else gamma
  err_fixed <- isTRUE(fix_gamma)

  pri <- list(
    CL1 = ab(0.1, 20),
    CL2 = ab(0.1, 20),
    CL3 = ab(0.1, 10),
    V   = ab(0.01, 100),
    V2  = ab(0.01, 150),
    K12 = ab(0, 10),
    K21 = ab(0, 20),
    pwr = ab(0, 2)
  )
  eqn <- function() {
    dX[1] = b[1] + R[1] - Ke*X[1] - K12*X[1] + K21*X[2]
    dX[2] = K12*X[1] - K21*X[2]
  }
  out_fn <- function() {
    Y[1] = X[1] / V
    Y[2] = X[2] / V2
  }
  if (structure == "pen") {
    pri$V2 <- NULL
    pri$K12 <- ab(0.01, 10)
    pri$PEN <- ab(0, 2.5)
    out_fn <- function() {
      Y[1] = X[1] / V
      Y[2] = X[2] * K21 * PEN / (K12 * V)
    }
  }
  if (structure == "3cmt") {
    pri$K13 <- ab(0, 10)
    pri$K31 <- ab(0, 10)
    eqn <- function() {
      dX[1] = b[1] + R[1] - Ke*X[1] - K12*X[1] + K21*X[2] - K13*X[1] + K31*X[3]
      dX[2] = K12*X[1] - K21*X[2]
      dX[3] = K13*X[1] - K31*X[3]
    }
  }

  PM_model$new(
    solver = "TSIT45",
    pri = pri,
    cov = list(
      age      = interp(),
      male     = interp("none"),
      ht       = interp(),
      wt       = interp(),
      scr      = interp(),
      crcl     = interp(),
      bsa      = interp(),
      crcl_bsa = interp(),
      ecmo     = interp("none"),
      hd       = interp("none"),
      crrt     = interp("none"),
      cvvh     = interp("none"),
      cvvhd    = interp("none"),
      cvvhdf   = interp("none"),
      flow     = interp("none"),
      qb       = interp()
    ),
    sec = function() {
      CLT = CL1 * (crcl/120)**pwr * (1-crrt) * (1-hd) + CL2*hd + CL3*crrt*flow/1000
      Ke = CLT / V
    },
    eqn = eqn,
    out = out_fn,
    err = list(
      proportional(
        initial = unname(err_initial[["1"]]),
        coeff = c(1, 0.15, 0, 0),
        fixed = err_fixed,
        outeq = 1
      ),
      proportional(
        initial = unname(err_initial[["2"]]),
        coeff = c(1, 0.15, 0, 0),
        fixed = err_fixed,
        outeq = 2
      )
    )
  )
}

check_analysis <- function() {
  dat <- load_model_data()
  build_model()
  cat("MEM MMopt analysis check passed\n")
  cat("  R:        ", paste(R.version$major, R.version$minor, sep = "."), "\n", sep = "")
  cat("  Pmetrics: ", as.character(utils::packageVersion("Pmetrics")), "\n", sep = "")
  cat("  subjects: ", length(unique(dat$standard_data$id)), "\n", sep = "")
  cat("  run:      ", FIT_RUN, "\n", sep = "")
  cat("  algorithm:", FIT_ALGORITHM, "\n", sep = "")
  cat("  seed:     ", FIT_SEED, "\n", sep = "")
  cat("  cycles:   ", FIT_CYCLES, "\n", sep = "")
  cat("  points:   ", FIT_POINTS, "\n", sep = "")
  cat("  idelta:   ", FIT_IDELTA, "\n", sep = "")
  invisible(TRUE)
}

fit_model <- function(overwrite = FALSE) {
  dat <- load_model_data()
  mod <- build_model()
  dir.create(PATHS$runs, recursive = TRUE, showWarnings = FALSE)
  cat("\nACTUAL FIT CONTROLS\n");
  cat("cycles:   2000\n");
  cat("points:   5000\n");
  cat("seed:     1234\n");
  cat("algorithm: NPAG\n\n");

  mod$fit(
    data = dat,
    path = PATHS$runs,
    run = 21,
    cycles = 2000,
    points = 5000,
    seed = 1234,
    algorithm = "NPAG",
    idelta = 0.5,
    overwrite = overwrite
  )
}

load_run <- function() {
  load_packages()
  PM_load(FIT_RUN, path = PATHS$runs)
}


# -----------------------------------------------------------------------------
# Run 25: 3cmt extension of Run 21 (Decisions 10b, 11; 2026-10-27)
#   Initial support = Run 21 final support points (8 shared parameters)
#   crossed with a 2-D Sobol set (randtoolbox, unscrambled) for K13, K31 on
#   [0, 10]^2. Passed to the native fit as a theta.csv-format FILENAME (in
#   Pmetrics 3.2.6 a data-frame prior silently reverts to Sobol). Any prob
#   column is ignored by Pmetrics. NPAG then adapts all 10 parameters.
#   Gamma starts at Run 21 final values and is estimated. Data, cycles, seed
#   and idelta identical to Run 21.
# -----------------------------------------------------------------------------
RUN25 <- 25L
RUN25_PARENT <- 21L
RUN25_SOBOL_N <- 128L
RUN25_NEW_PARAMS <- c("k13", "k31")
RUN25_NEW_BOUNDS <- c(0, 10)
RUN25_PRIOR_FILE <- file.path(PATHS$generated, "run25_prior", "run25_initial_support.csv")

build_run25_prior <- function(write = TRUE) {
  load_packages()
  if (!requireNamespace("randtoolbox", quietly = TRUE)) {
    stop("Package randtoolbox is required: install.packages('randtoolbox')", call. = FALSE)
  }
  parent <- PM_load(RUN25_PARENT, path = PATHS$runs)
  pp <- as.data.frame(parent$final$popPoints)
  names(pp) <- tolower(names(pp))
  shared <- c("cl1", "cl2", "cl3", "v", "v2", "k12", "k21", "pwr")
  if (!all(shared %in% names(pp))) {
    stop("Run ", RUN25_PARENT, " popPoints lack: ",
         paste(setdiff(shared, names(pp)), collapse = ", "), call. = FALSE)
  }
  pp <- pp[, shared, drop = FALSE]

  u <- randtoolbox::sobol(n = RUN25_SOBOL_N, dim = 2, scrambling = 0)
  u <- matrix(u, ncol = 2)
  new <- as.data.frame(RUN25_NEW_BOUNDS[1] + u * diff(RUN25_NEW_BOUNDS))
  names(new) <- RUN25_NEW_PARAMS
  if (nrow(unique(new)) != RUN25_SOBOL_N ||
      any(new < RUN25_NEW_BOUNDS[1]) || any(new > RUN25_NEW_BOUNDS[2])) {
    stop("Sobol set for K13/K31 invalid.", call. = FALSE)
  }

  grid <- merge(pp, new, by = NULL)   # Cartesian product
  if (nrow(grid) != nrow(pp) * RUN25_SOBOL_N) stop("Prior cross product size wrong.", call. = FALSE)
  if (write) {
    dir.create(dirname(RUN25_PRIOR_FILE), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(grid, RUN25_PRIOR_FILE, row.names = FALSE)
  }
  cat("Run 25 initial support: ", nrow(pp), " Run ", RUN25_PARENT, " points x ",
      RUN25_SOBOL_N, " Sobol (K13, K31) = ", nrow(grid), " points\n", sep = "")
  invisible(grid)
}

check_run25 <- function() {
  grid <- build_run25_prior(write = TRUE)
  gamma <- read_final_gamma(RUN25_PARENT)
  build_model("3cmt", gamma = gamma, fix_gamma = FALSE)
  rng <- vapply(grid, function(z) sprintf("[%.4g, %.4g]", min(z), max(z)), character(1))
  print(data.frame(parameter = names(rng), range = unname(rng)), row.names = FALSE)
  cat("  gamma start (estimated): ", paste(names(gamma), gamma, sep = "=", collapse = ", "), "\n", sep = "")
  cat("  prior file: ", RUN25_PRIOR_FILE, "\n", sep = "")
  cat("  run 25 exists: ", dir.exists(file.path(PATHS$runs, RUN25)), "\n", sep = "")
  invisible(TRUE)
}

fit_run25 <- function(overwrite = FALSE) {
  dat <- load_model_data()
  build_run25_prior(write = TRUE)
  gamma <- read_final_gamma(RUN25_PARENT)
  mod <- build_model("3cmt", gamma = gamma, fix_gamma = FALSE)
  prior_abs <- normalizePath(RUN25_PRIOR_FILE, winslash = "/", mustWork = TRUE)
  cat("\nRUN 25 FIT (3cmt; parent Run ", RUN25_PARENT, ")\n", sep = "")
  cat("  prior file: ", prior_abs, "\n", sep = "")
  cat("  gamma start (estimated): ", paste(names(gamma), gamma, sep = "=", collapse = ", "), "\n", sep = "")
  cat("  cycles ", FIT_CYCLES, ", seed ", FIT_SEED, ", idelta ", FIT_IDELTA, ", ", FIT_ALGORITHM, "\n\n", sep = "")
  mod$fit(
    data = dat,
    path = PATHS$runs,
    run = RUN25,
    cycles = FIT_CYCLES,
    prior = prior_abs,
    seed = FIT_SEED,
    algorithm = FIT_ALGORITHM,
    idelta = FIT_IDELTA,
    overwrite = overwrite
  )
}

# -----------------------------------------------------------------------------
# Run 15 (legacy Pmetrics 2.x fit; R1-M3; Decision 14b, 2026-10-29)
# Same structure, parameters and ranges as Run 21: build_model("2cmt"), with
# Run 21's covariate handling (D14b). Run 15 had ONE gamma for both outputs;
# its final value is fixed for both. From the legacy PMout.Rdata only the
# support-point coordinates and the final gamma are read; nothing is simulated
# or predicted with legacy code.
#   export15 : write the 23-point prior CSV and gamma to generated/run15/
#   repro15  : cycles = 0 fit of that prior on Run 15's own data (Run 1500),
#              then posterior predictions vs the stored Run 15 predictions
# -----------------------------------------------------------------------------
RUN15_DIR <- file.path(PATHS$generated, "run15")
RUN15_PRIOR_FILE <- file.path(RUN15_DIR, "run15_theta.csv")
RUN15_GAMMA_FILE <- file.path(RUN15_DIR, "run15_gamma.csv")
RUN15_REPRO_RUN <- 1500L
RUN15_REPRO_FILE <- file.path(RUN15_DIR, "run15_reproduction.csv")
MODEL_PARAMS_2CMT <- c("CL1", "CL2", "CL3", "V", "V2", "K12", "K21", "pwr")

load_run15_legacy <- function() {
  f <- file.path(PATHS$runs, "15", "outputs", "PMout.Rdata")
  if (!file.exists(f)) stop("Missing legacy Run 15 output: ", f, call. = FALSE)
  e <- new.env()
  load(f, envir = e)
  if (!exists("NPAGout", envir = e, inherits = FALSE)) {
    stop("PMout.Rdata does not contain NPAGout; found: ", paste(ls(e), collapse = ", "), call. = FALSE)
  }
  get("NPAGout", envir = e)
}

export_run15_prior <- function() {
  load_packages()
  o <- load_run15_legacy()
  pp <- as.data.frame(o$final$popPoints)
  if (!setequal(setdiff(names(pp), "prob"), MODEL_PARAMS_2CMT)) {
    stop("Run 15 parameters (", paste(names(pp), collapse = ", "), ") do not match the 2cmt model.", call. = FALSE)
  }
  ab <- as.data.frame(o$final$ab); ab$par <- setdiff(names(pp), "prob")
  for (k in seq_len(nrow(ab))) {
    v <- pp[[ab$par[k]]]
    if (any(v < ab[k, 1] - 1e-12 | v > ab[k, 2] + 1e-12)) stop("Run 15 ", ab$par[k], " outside its range.", call. = FALSE)
  }
  if (abs(sum(pp$prob) - 1) > 1e-6) stop("Run 15 prob sums to ", sum(pp$prob), call. = FALSE)
  g <- as.numeric(utils::tail(unlist(o$cycle$gamlam), 1))
  if (length(g) != 1L || !is.finite(g) || g <= 0) stop("Run 15 final gamma not found.", call. = FALSE)
  dir.create(RUN15_DIR, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(pp[, c(MODEL_PARAMS_2CMT, "prob")], RUN15_PRIOR_FILE, row.names = FALSE)
  utils::write.csv(data.frame(outeq = c(1, 2), gamma = g), RUN15_GAMMA_FILE, row.names = FALSE)
  cat("Run 15 export: ", nrow(pp), " support points; gamma ", signif(g, 6), " (both outputs)\n",
      "  ", RUN15_PRIOR_FILE, "\n  ", RUN15_GAMMA_FILE, "\n", sep = "")
  invisible(list(theta = pp, gamma = g))
}

read_run15_gamma <- function() {
  if (!file.exists(RUN15_GAMMA_FILE)) stop("Run `analysis export15` first.", call. = FALSE)
  g <- utils::read.csv(RUN15_GAMMA_FILE)
  stats::setNames(g$gamma[match(c(1, 2), g$outeq)], c("1", "2"))
}

reproduce_run15 <- function(overwrite = FALSE) {
  load_packages()
  o <- load_run15_legacy()
  export_run15_prior()
  gamma <- read_run15_gamma()
  if (dir.exists(file.path(PATHS$runs, RUN15_REPRO_RUN)) && !overwrite) {
    stop("Run ", RUN15_REPRO_RUN, " exists; use --overwrite.", call. = FALSE)
  }
  # Same subjects as the original Run 15 fit (Pmetrics 2.1 excluded 10 subjects
  # at run time; gendata.csv still holds all of them). The analysed subjects are
  # taken from the Run 15 output itself, so no IDs are written here.
  gd <- PM_data$new(file.path(PATHS$runs, "15", "inputs", "gendata.csv"), quiet = TRUE)$standard_data
  keep_ids <- unique(as.character(o$op$id))
  n_all <- length(unique(gd$id))
  gd <- gd[as.character(gd$id) %in% keep_ids, , drop = FALSE]
  if (length(unique(gd$id)) != length(keep_ids)) {
    stop("Run 15 output subjects (", length(keep_ids), ") not all found in gendata.csv (", length(unique(gd$id)), ").", call. = FALSE)
  }
  dat <- PM_data$new(gd, quiet = TRUE)
  cat("Run 15 data: ", n_all, " subjects in gendata.csv; ", length(keep_ids), " analysed in Run 15 and used here\n", sep = "")
  mod <- build_model("2cmt", gamma = gamma, fix_gamma = TRUE)
  cat("\nRUN 15 REPRODUCTION (cycles = 0, Run 15 support, Run 15 subjects) -> Run ", RUN15_REPRO_RUN, "\n", sep = "")
  mod$fit(data = dat, path = PATHS$runs, run = RUN15_REPRO_RUN, cycles = 0,
          prior = normalizePath(RUN15_PRIOR_FILE, winslash = "/", mustWork = TRUE),
          idelta = FIT_IDELTA, algorithm = FIT_ALGORITHM, overwrite = overwrite, report = "plotly")
  g_out <- read_final_gamma(RUN15_REPRO_RUN)
  if (any(abs(g_out - gamma) > 1e-5)) stop("Run 1500 gamma differs from Run 15's.", call. = FALSE)

  pick <- function(d) as.data.frame(d) %>%
    dplyr::filter(tolower(as.character(pred.type)) == "post", tolower(as.character(icen)) == "median",
                  is.finite(obs), obs != -99) %>%
    dplyr::transmute(id = as.character(id), time = as.numeric(time), outeq = as.numeric(outeq),
                     obs = as.numeric(obs), pred = as.numeric(pred))
  old <- pick(o$op)
  new <- pick(PM_load(RUN15_REPRO_RUN, path = PATHS$runs)$op$data)
  m <- dplyr::inner_join(old, new, by = c("id", "outeq"), suffix = c("_old", "_new"),
                         relationship = "many-to-many") %>%
    dplyr::filter(abs(time_old - time_new) < 1e-4) %>%
    dplyr::mutate(obs_match = abs(obs_old - obs_new) <= 1e-6 * pmax(1, abs(obs_old)),
                  rel_diff = (pred_new - pred_old) / pred_old)
  readr::write_csv(m, RUN15_REPRO_FILE, na = "")
  w_old <- o$final$popPoints[, "prob"]
  w_new <- as.data.frame(PM_load(RUN15_REPRO_RUN, path = PATHS$runs)$final$popPoints)$prob
  cat("\nReproduction: posterior median predictions, Run 1500 (3.2.6) vs Run 15 (2.x)\n")
  cat("  legacy observations: ", nrow(old), "; matched: ", nrow(m), "; observed values differing: ",
      sum(!m$obs_match), "\n", sep = "")
  print(as.data.frame(m %>% dplyr::group_by(outeq) %>% dplyr::summarise(
    n = dplyr::n(),
    median_abs_rel_diff_pct = 100 * stats::median(abs(rel_diff), na.rm = TRUE),
    p95_abs_rel_diff_pct = 100 * stats::quantile(abs(rel_diff), 0.95, na.rm = TRUE),
    max_abs_rel_diff_pct = 100 * max(abs(rel_diff), na.rm = TRUE),
    correlation = stats::cor(pred_old, pred_new), .groups = "drop")), row.names = FALSE, digits = 4)
  if (length(w_new) == length(w_old)) {
    cat("  support-point weights: max |new - old| = ", signif(max(abs(w_new - w_old)), 4), "\n", sep = "")
  } else {
    cat("  support points: legacy ", length(w_old), ", Run 1500 ", length(w_new), "\n", sep = "")
  }
  cat("\nLargest prediction differences (top 10):\n")
  top <- m[order(-abs(m$rel_diff)), c("id", "outeq", "time_old", "obs_old", "pred_old", "pred_new", "rel_diff")]
  print(utils::head(top, 10), row.names = FALSE, digits = 4)
  cat("  written: ", RUN15_REPRO_FILE, "\n", sep = "")
  invisible(m)
}

doctor <- function() {
  cat("MEM_mmopt_public Analysis.R ", VERSION, "\n", sep = "")
  cat("required R:        ", REQUIRED_R_VERSION, "\n", sep = "")
  cat("running R:         ", paste(R.version$major, R.version$minor, sep = "."), "\n", sep = "")
  cat("required Pmetrics: ", REQUIRED_PMETRICS_VERSION, "\n", sep = "")
  cat("model data:        ", if (file.exists(DATA_FILE)) "FOUND" else "MISSING", "\n", sep = "")
  invisible(TRUE)
}

run_cli <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  command <- if (length(args)) tolower(args[[1L]]) else "doctor"
  overwrite <- "--overwrite" %in% args
  if (command == "doctor") doctor()
  else if (command == "check") check_analysis()
  else if (command == "fit") fit_model(overwrite = overwrite)
  else if (command == "check25") check_run25()
  else if (command == "fit25") fit_run25(overwrite = overwrite)
  else if (command == "export15") export_run15_prior()
  else if (command == "repro15") reproduce_run15(overwrite = overwrite)
  else stop("Usage: Analysis.R [doctor | check | fit --overwrite | check25 | fit25 [--overwrite] | export15 | repro15 [--overwrite]]", call. = FALSE)
}

if (sys.nframe() == 0L) run_cli()
