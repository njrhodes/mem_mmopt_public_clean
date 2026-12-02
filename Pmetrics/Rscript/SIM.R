# =============================================================================
# MEM_mmopt_public :: SIM (sole owner of Monte Carlo simulation)
# R 4.6.1 / Pmetrics 3.2.6
# VERSION 2.0.0
#
# Population predictive check (stingray) by occasion (D12, D15; 2026-10-30)
#   Targets: every uncensored holdout sample (Valid.R select_validation_samples,
#   V2/V3) in occasions 1-3 (V4). Each target subject is simulated once from
#   its own recorded doses and covariates (all its samples present), natively:
#     run$sim(data = <one subject>, nsim, limits = c(0, 3), seed, predInt = 0)
#   = PM_sim with poppar = run$final (NPAG mixture, split = TRUE default).
#   limits = c(0, 3) as in the FEP MMopt script (D15): native multiplicative
#     limits on the model ranges; sets outside are discarded and redrawn.
#   Assay error: native PM_sim `noise` on `out` with the run's final gamma,
#     SD = gamma * (1 + 0.15 * C) -> coeff = gamma * c(1, 0.15, 0, 0).
#   Intervals per observation: 2.5-97.5 % of draws, without and with assay
#   error (with = primary coverage).
#   Posterior (figure overlay only): median posterior prediction of the
#   occasion-k fit (V5, runs x0k) at that occasion's own samples.
#
# Models (population run simulated -> occasion fits for the posterior overlay)
#   21 -> 2201-2203 | 23 -> 2401-2403 | 25 -> 2601-2603
#   15 -> simulated from Run 1500 (Run 15's support and weights in 3.2.6,
#         D14b reproduction) -> 1501-1503. Run 15 itself is never loaded here.
#
# CLI (from repo root):
#   Rscript --vanilla Pmetrics/Rscript/SIM.R check --run=21          (1 subject, nsim 50, writes nothing)
#   Rscript --vanilla Pmetrics/Rscript/SIM.R run   --run=21|23|25|15 [--overwrite]
# Sourcing this file performs no computation.
# =============================================================================

source("Pmetrics/Rscript/Valid_opt.R")   # post_median(), attach_pred(), validation selection, packages

SIM_VERSION <- "2.0.0"
SIM_MODELS <- list(
  `21` = list(sim_run = 21L,   post_base = 22L, label = "Run 21"),
  `23` = list(sim_run = 23L,   post_base = 24L, label = "Run 23"),
  `25` = list(sim_run = 25L,   post_base = 26L, label = "Run 25"),
  `15` = list(sim_run = 1500L, post_base = 15L, label = "Run 15 (legacy)")
)
SIM_OCCASIONS <- 1:3
SIM_NSIM <- 1000L
SIM_SEED <- 1234L
SIM_LIMITS <- c(0, 3)                 # D15: as FEP script (min x 0, max x 3 of model ranges)
SIM_ERR_POLY <- c(1, 0.15, 0, 0)       # model error polynomial (Analysis.R)
SIM_PI <- c(0.025, 0.975)
SIM_TIME_TOL <- 1e-6
SIM_MIN_FRACTION <- 0.9   # PM_sim may return fewer than nsim sets after limit truncation;
                          # require at least 90 % of nsim profiles per observation

sim_dir <- function(model) file.path(PATHS$generated, "simulation", paste0("run", model))

sim_model <- function(model) {
  m <- SIM_MODELS[[as.character(model)]]
  if (is.null(m)) stop("SIM --run must be one of: ", paste(names(SIM_MODELS), collapse = ", "), call. = FALSE)
  m
}

# Population run as a native PM_result, with its NPAG weights checked.
load_sim_run <- function(run_no) {
  if (!dir.exists(file.path(PATHS$runs, as.character(run_no)))) {
    stop("Run ", run_no, " does not exist under ", PATHS$runs, call. = FALSE)
  }
  run <- PM_load(run_no, path = PATHS$runs)
  pp <- as.data.frame(run$final$popPoints)
  if (!"prob" %in% names(pp) || abs(sum(pp$prob) - 1) > 1e-6 || any(pp$prob < 0)) {
    stop("Run ", run_no, " popPoints prob does not form a distribution.", call. = FALSE)
  }
  cat("Run ", run_no, ": ", nrow(pp), " support points; prob sum = ", format(sum(pp$prob), digits = 10), "\n", sep = "")
  run
}

# Targets: uncensored holdout observations in occasions 1-3, with occasion.
sim_targets <- function(x) {
  occ <- assign_occasions(x$samples) %>%
    dplyr::transmute(id = as.numeric(id), obs_time = as.numeric(sample_time), occasion)
  t <- x$data_frame %>%
    dplyr::filter(evid == 0, is.finite(out), out != -99, outeq %in% c(1, 2),
                  tolower(as.character(cens)) == "none") %>%
    dplyr::transmute(id = as.numeric(id), obs_time = as.numeric(time), outeq = as.numeric(outeq),
                     compartment = dplyr::if_else(outeq == 1, "plasma", "ELF"), out = as.numeric(out)) %>%
    dplyr::inner_join(occ, by = c("id", "obs_time")) %>%
    dplyr::filter(occasion %in% SIM_OCCASIONS) %>%
    dplyr::arrange(id, obs_time, outeq)
  as.data.frame(t)
}

# Posterior overlay: occasion-k fit at occasion k's own samples.
sim_posterior <- function(targets, post_base) {
  out <- lapply(SIM_OCCASIONS, function(k) {
    d <- targets[targets$occasion == k, c("id", "outeq", "obs_time"), drop = FALSE]
    if (!nrow(d)) return(NULL)
    attach_pred(d, occasion_run(post_base, k)) %>%
      dplyr::transmute(id, outeq, obs_time, post_pred = pred, post_run = occasion_run(post_base, k))
  })
  as.data.frame(dplyr::bind_rows(out))
}

# Native simulation for ONE subject; long draws at its observation times.
sim_subject <- function(run_obj, dat_df, nsim, seed, noise = NULL) {
  dat <- PM_data$new(dat_df, quiet = TRUE)
  args <- list(data = dat, nsim = nsim, limits = SIM_LIMITS, seed = seed, predInt = 0, quiet = TRUE)
  if (!is.null(noise)) args$noise <- noise
  s <- do.call(run_obj$sim, args)
  o <- as.data.frame(s$data$obs)
  need <- c("id", "time", "outeq", "nsim", "out")
  if (length(setdiff(need, names(o)))) {
    stop("PM_sim output lacks columns: ", paste(setdiff(need, names(o)), collapse = ", "), call. = FALSE)
  }
  o[, need]
}

noise_for <- function(gamma, outeq) {
  list(out = list(coeff = unname(gamma[[as.character(outeq)]]) * SIM_ERR_POLY,
                  filter = paste0("outeq == ", outeq), mode = "add"))
}

run_simulation <- function(model, nsim = SIM_NSIM, overwrite = FALSE, max_subjects = Inf, write = TRUE) {
  m <- sim_model(model)
  out_dir <- sim_dir(model)
  if (write && dir.exists(out_dir) && !overwrite) stop("Exists; use --overwrite: ", out_dir, call. = FALSE)

  x <- select_validation_samples(write_outputs = FALSE)
  assert_validation_anchors(x)
  targets <- sim_targets(x)
  post <- sim_posterior(targets, m$post_base)
  if (nrow(post) != nrow(targets)) stop("Posterior matched ", nrow(post), " of ", nrow(targets), " targets.", call. = FALSE)
  run_obj <- load_sim_run(m$sim_run)
  gamma <- read_final_gamma(m$sim_run)
  vdat <- as.data.frame(x$data$standard_data)
  ids <- unique(targets$id)
  if (is.finite(max_subjects)) ids <- head(ids, max_subjects)
  cat("SIM ", m$label, " (simulated from Run ", m$sim_run, "): ", length(ids), " subjects, ",
      sum(targets$id %in% ids), " targets, nsim ", nsim, ", gamma ",
      paste(names(gamma), signif(gamma, 4), sep = "=", collapse = ", "), "\n", sep = "")

  draws <- vector("list", length(ids))
  for (k in seq_along(ids)) {
    id <- ids[[k]]
    d <- vdat[as.numeric(vdat$id) == id, , drop = FALSE]
    tg <- targets[targets$id == id, , drop = FALSE]
    seed <- SIM_SEED + k
    cat(sprintf("  [%2d/%d] ID %s: %d target(s)\n", k, length(ids), id, nrow(tg)))
    base <- sim_subject(run_obj, d, nsim, seed)
    err <- do.call(rbind, lapply(sort(unique(tg$outeq)), function(eq) {
      z <- sim_subject(run_obj, d, nsim, seed, noise = noise_for(gamma, eq))
      z[z$outeq == eq, , drop = FALSE]
    }))
    pick <- function(z, t, type) {
      z <- z[z$outeq == t$outeq & abs(z$time - t$obs_time) < SIM_TIME_TOL & is.finite(z$out),
             c("nsim", "out"), drop = FALSE]
      if (anyDuplicated(z$nsim) || nrow(z) < ceiling(SIM_MIN_FRACTION * nsim)) {
        stop("ID ", id, " outeq ", t$outeq, " t=", t$obs_time, ": ", nrow(z),
             " simulated values (need >= ", ceiling(SIM_MIN_FRACTION * nsim),
             ", unique per profile).", call. = FALSE)
      }
      data.frame(model = model, id = id, obs_time = t$obs_time, outeq = t$outeq,
                 type = type, sim_rep = z$nsim, conc = z$out)
    }
    draws[[k]] <- do.call(rbind, lapply(seq_len(nrow(tg)), function(i) {
      t <- tg[i, , drop = FALSE]
      rbind(pick(base, t, "no_error"), pick(err, t, "assay_error"))
    }))
  }
  draws <- do.call(rbind, draws)

  q <- function(x, p) as.numeric(stats::quantile(x, p, names = FALSE, type = 7))
  key <- paste(draws$id, draws$obs_time, draws$outeq)
  iv <- do.call(rbind, lapply(split(draws, key), function(z) {
    a <- z$conc[z$type == "no_error"]; b <- z$conc[z$type == "assay_error"]
    data.frame(id = z$id[1], obs_time = z$obs_time[1], outeq = z$outeq[1],
               n_draws = length(a), n_draws_err = length(b),
               pi_lo = q(a, SIM_PI[1]), pi_hi = q(a, SIM_PI[2]),
               pi_err_lo = q(b, SIM_PI[1]), pi_err_hi = q(b, SIM_PI[2]), median = q(a, 0.5))
  }))
  iv <- merge(targets[targets$id %in% ids, ], iv, by = c("id", "obs_time", "outeq"))
  iv <- merge(iv, post, by = c("id", "obs_time", "outeq"))
  iv$covered <- iv$out >= iv$pi_lo & iv$out <= iv$pi_hi
  iv$covered_err <- iv$out >= iv$pi_err_lo & iv$out <= iv$pi_err_hi
  iv$model <- model
  iv <- iv[order(iv$compartment, iv$occasion, iv$id, iv$obs_time), ]

  coverage <- as.data.frame(iv %>%
    dplyr::group_by(model, compartment, occasion) %>%
    dplyr::summarise(n = dplyr::n(), n_subjects = dplyr::n_distinct(id),
                     covered = sum(covered), pct = 100 * covered / n,
                     covered_err = sum(covered_err), pct_err = 100 * covered_err / n,
                     .groups = "drop"))

  if (any(!is.finite(coverage$pct) | !is.finite(coverage$pct_err) |
          coverage$pct < 0 | coverage$pct > 100 | coverage$pct_err < 0 | coverage$pct_err > 100)) {
    stop("Invalid stingray coverage outside 0-100%.", call. = FALSE)
  }

  if (write) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(draws, file.path(out_dir, "stingray_draws.csv"), row.names = FALSE)
    utils::write.csv(iv, file.path(out_dir, "stingray_intervals.csv"), row.names = FALSE)
    utils::write.csv(coverage, file.path(out_dir, "stingray_coverage.csv"), row.names = FALSE)
    utils::write.csv(data.frame(model = model, label = m$label, sim_run = m$sim_run,
                                posterior_runs = paste(occasion_run(m$post_base, SIM_OCCASIONS), collapse = ","),
                                nsim = nsim, seed_base = SIM_SEED,
                                limits = paste0("c(", paste(SIM_LIMITS, collapse = ", "), ") x model ranges"),
                                split = "default (TRUE for NPAG)", gamma_plasma = gamma[["1"]],
                                gamma_elf = gamma[["2"]], noise_poly = paste(SIM_ERR_POLY, collapse = ","),
                                pi = paste(SIM_PI, collapse = "-"), pmetrics = as.character(utils::packageVersion("Pmetrics")),
                                sim_version = SIM_VERSION),
                     file.path(out_dir, "stingray_settings.csv"), row.names = FALSE)
    cat("Written to ", out_dir, "\n", sep = "")
  }
  cat("Profiles per observation: min ", min(iv$n_draws, iv$n_draws_err),
      ", median ", stats::median(iv$n_draws), " of ", nsim, "\n", sep = "")
  cat("\n95% predictive interval coverage by occasion, ", m$label,
      " (pct_err = with assay error; primary)\n", sep = "")
  print(coverage[, c("compartment", "occasion", "n", "n_subjects", "pct", "pct_err")], row.names = FALSE, digits = 4)
  invisible(list(draws = draws, intervals = iv, coverage = coverage))
}

sim_cli <- function(args = commandArgs(trailingOnly = TRUE)) {
  cmd <- if (length(args)) tolower(args[[1L]]) else "check"
  run_arg <- grep("^--run=", args, value = TRUE)
  if (length(run_arg) != 1L) stop("Specify --run=21|23|25|15", call. = FALSE)
  model <- sub("^--run=", "", run_arg)
  sim_model(model)
  assert_mmopt_packages()
  if (cmd == "check") run_simulation(model, nsim = 50L, max_subjects = 1, write = FALSE)
  else if (cmd == "run") run_simulation(model, overwrite = "--overwrite" %in% args)
  else stop("Usage: SIM.R check --run=N | run --run=N [--overwrite]", call. = FALSE)
}

if (sys.nframe() == 0L) sim_cli()
