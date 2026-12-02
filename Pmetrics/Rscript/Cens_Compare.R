# MEM_mmopt_public :: formal Run 21 vs Run 23 source-censoring comparison
# Read-only: never fits, changes, or deletes either run.
source("Pmetrics/Rscript/Analysis.R")

COMPARE_RUNS <- c(21L, 23L)
COMPARE_DIR <- file.path(PATHS$generated, "cens_analysis", "run21_vs_run23")
PARAMETERS <- c("CL1", "CL2", "CL3", "V", "V2", "K12", "K21", "pwr")

as_support <- function(run, label) {
  if (is.null(run$final$popPoints)) stop(label, ": missing final$popPoints.", call. = FALSE)
  d <- as.data.frame(run$final$popPoints)
  names(d) <- tolower(names(d))
  pars <- tolower(PARAMETERS)
  missing <- setdiff(pars, names(d))
  if (length(missing)) stop(label, ": missing support parameters: ", paste(missing, collapse = ", "), call. = FALSE)
  pcol <- intersect(c("prob", "probability", "p"), names(d))
  if (length(pcol) != 1L) stop(label, ": expected one support-point probability column; found: ", paste(pcol, collapse = ", "), call. = FALSE)
  w <- suppressWarnings(as.numeric(d[[pcol]]))
  if (any(!is.finite(w)) || any(w < 0) || sum(w) <= 0) stop(label, ": invalid probabilities.", call. = FALSE)
  if (abs(sum(w) - 1) > 0.02) stop(label, ": probability sum substantially differs from 1: ", sum(w), call. = FALSE)
  out <- d[, pars, drop = FALSE]
  out[] <- lapply(out, function(x) suppressWarnings(as.numeric(x)))
  if (any(!is.finite(as.matrix(out)))) stop(label, ": invalid parameter values.", call. = FALSE)
  out$prob <- w / sum(w)
  out
}

weighted_quantile <- function(x, w, probs = c(0.05, 0.5, 0.95)) {
  ord <- order(x)
  x <- x[ord]; w <- w[ord]
  x[vapply(probs, function(p) which(cumsum(w) >= p)[1L], integer(1))]
}

summarize_support <- function(d, run_no) {
  do.call(rbind, lapply(tolower(PARAMETERS), function(param) {
    x <- d[[param]]; w <- d$prob
    mu <- sum(w * x)
    qs <- weighted_quantile(x, w)
    data.frame(run = run_no, parameter = param, n_support = nrow(d),
               weighted_mean = mu, weighted_sd = sqrt(sum(w * (x - mu)^2)),
               p05 = qs[1], median = qs[2], p95 = qs[3],
               stringsAsFactors = FALSE)
  }))
}

extract_post <- function(run, label) {
  if (is.null(run$op$data)) return(NULL)
  d <- as.data.frame(run$op$data)
  needed <- c("id", "time", "outeq", "obs", "pred", "icen", "pred.type", "cens")
  if (!all(needed %in% names(d))) return(NULL)
  d <- d[tolower(as.character(d$icen)) == "median" &
           tolower(as.character(d$pred.type)) == "post" &
           d$outeq %in% c(1, 2), , drop = FALSE]
  d <- data.frame(id = as.numeric(d$id), time = as.numeric(d$time),
                  outeq = as.numeric(d$outeq), obs = as.numeric(d$obs),
                  pred = as.numeric(d$pred), cens = tolower(as.character(d$cens)))
  if (anyDuplicated(d[c("id", "time", "outeq")])) stop(label, ": nonunique posterior observation keys.", call. = FALSE)
  d
}


# Pmetrics NPAG's objective is -2 times the marginal (mixture) log likelihood.
# The two fits use DIFFERENT censoring/observation specifications, so their
# native objectives are reported but not interpreted as an LR test or Bayes factor.
extract_marginal_objective <- function(run, run_number) {
  obj <- tryCatch(run$cycle$objective, error = function(e) NULL)
  if (is.null(obj)) obj <- tryCatch(run$cycle$data$objective, error = function(e) NULL)
  if (is.null(obj)) stop("Run ", run_number, ": no cycle objective in PM_load result.", call. = FALSE)
  obj <- as.data.frame(obj)
  if (!nrow(obj)) stop("Run ", run_number, ": empty cycle objective.", call. = FALSE)

  # Match names by meaning, not by their position in the table.
  nms <- tolower(gsub("[^a-z0-9]", "", names(obj)))
  candidates <- which(nms %in% c("objective", "obj", "minus2loglikelihood",
                                    "minus2loglik", "neg2loglikelihood", "neg2loglik",
                                    "m2ll", "minus2ll", "neg2ll", "2ll", "2loglikelihood"))
  if (length(candidates) != 1L) {
    stop("Run ", run_number, ": cannot unambiguously identify the -2 log-likelihood column. ",
         "Objective columns: ", paste(names(obj), collapse = ", "),
         ". Inspect run$cycle$objective and update the name mapping; do not guess.",
         call. = FALSE)
  }
  v <- suppressWarnings(as.numeric(as.character(obj[[candidates]])))
  valid <- which(is.finite(v))
  if (!length(valid)) stop("Run ", run_number, ": objective has no finite values.", call. = FALSE)
  idx <- tail(valid, 1L)
  cyc <- which(nms %in% c("cycle", "iteration", "iter"))
  cycle_value <- if (length(cyc) == 1L) suppressWarnings(as.numeric(as.character(obj[[cyc]][idx]))) else idx
  data.frame(run = run_number, last_objective_row = idx, cycle = cycle_value,
             objective_column = names(obj)[candidates],
             minus2_log_marginal_likelihood = v[idx],
             log_marginal_likelihood = -v[idx] / 2,
             likelihood_basis = "native_run_data_and_censoring", stringsAsFactors = FALSE)
}

write_marginal_likelihood_comparison <- function(a, b) {
  x <- rbind(extract_marginal_objective(a, 21L),
             extract_marginal_objective(b, 23L))
  x$delta_log_likelihood_23_minus_21 <- c(NA_real_,
    x$log_marginal_likelihood[2] - x$log_marginal_likelihood[1])
  utils::write.csv(x, file.path(COMPARE_DIR, "native_marginal_likelihoods.csv"), row.names = FALSE, na = "")
  cat("\nNPAG marginal likelihoods (native run specifications):\n")
  print(x[, c("run", "cycle", "minus2_log_marginal_likelihood", "log_marginal_likelihood")],
        row.names = FALSE)
  cat("  Delta logL (23 - 21): ", format(x$delta_log_likelihood_23_minus_21[2], digits = 9), "\n", sep = "")
  cat("  CAUTION: Run 23 modifies 17 ELF rows' values/censoring relative to Run 21.\n")
  cat("  These native log-likelihoods are on DIFFERENT observation specifications.\n")
  cat("  Their difference is not a valid LR statistic, Bayes factor or formal preference test.\n")
  cat("  Formal comparison requires both fitted distributions evaluated on the SAME\n")
  cat("  data under ONE explicitly fixed observation/censoring likelihood.\n\n")
  invisible(x)
}

# Inspect the sparsity of the final NPAG mixing distribution; diagnostics do
# not assume that a small positive probability implies a likelihood bug.
support_probability_diagnostics <- function(d, run_no) {
  w <- d$prob
  sorted <- sort(w, decreasing = TRUE)
  n_for_mass <- function(target) which(cumsum(sorted) >= target)[1L]
  data.frame(
    run = run_no,
    n_support = length(w),
    n_prob_gt_0_01 = sum(w > 0.01),
    n_prob_le_0_01 = sum(w <= 0.01),
    mass_prob_le_0_01 = sum(w[w <= 0.01]),
    n_prob_lt_0_001 = sum(w < 0.001),
    mass_prob_lt_0_001 = sum(w[w < 0.001]),
    n_prob_lt_0_0001 = sum(w < 0.0001),
    mass_prob_lt_0_0001 = sum(w[w < 0.0001]),
    n_exact_zero = sum(w == 0),
    min_positive_prob = if (any(w > 0)) min(w[w > 0]) else NA_real_,
    max_prob = max(w),
    effective_points_inverse_simpson = 1 / sum(w^2),
    effective_points_entropy = exp(-sum(w[w > 0] * log(w[w > 0]))),
    n_points_for_95pct_mass = n_for_mass(0.95),
    n_points_for_99pct_mass = n_for_mass(0.99),
    n_points_for_99_9pct_mass = n_for_mass(0.999),
    stringsAsFactors = FALSE
  )
}

write_support_diagnostics <- function(a, b) {
  z <- rbind(support_probability_diagnostics(a, 21L),
             support_probability_diagnostics(b, 23L))
  utils::write.csv(z, file.path(COMPARE_DIR, "support_probability_diagnostics.csv"),
                   row.names = FALSE, na = "")
  make_ranks <- function(d, run_no) {
    d <- d[order(-d$prob), , drop = FALSE]
    d$run <- run_no
    d$prob_rank <- seq_len(nrow(d))
    d$cumulative_probability <- cumsum(d$prob)
    d
  }
  utils::write.csv(rbind(make_ranks(a, 21L), make_ranks(b, 23L)),
                   file.path(COMPARE_DIR, "support_points_ranked_by_probability.csv"),
                   row.names = FALSE, na = "")
  cat("\nFinal NPAG support-point probabilities:\n")
  print(z, row.names = FALSE)
  cat("Small mixing weights are not, by themselves, evidence of a censoring likelihood defect.\n")
  invisible(z)
}

compare_cens_runs <- function() {
  load_packages()
  a <- PM_load(21, path = PATHS$runs)
  b <- PM_load(23, path = PATHS$runs)
  da <- as_support(a, "Run 21")
  db <- as_support(b, "Run 23")
  s21 <- summarize_support(da, 21L)
  s23 <- summarize_support(db, 23L)
  summary <- merge(s21, s23, by = "parameter", suffixes = c("_21", "_23"), sort = FALSE)
  summary$delta_mean_23_minus_21 <- summary$weighted_mean_23 - summary$weighted_mean_21
  summary$pct_change_mean <- ifelse(summary$weighted_mean_21 != 0,
                                    100 * summary$delta_mean_23_minus_21 / summary$weighted_mean_21,
                                    NA_real_)
  dir.create(COMPARE_DIR, recursive = TRUE, showWarnings = FALSE)
  likelihoods <- write_marginal_likelihood_comparison(a, b)
  probability_diagnostics <- write_support_diagnostics(da, db)
  utils::write.csv(summary, file.path(COMPARE_DIR, "population_parameter_comparison.csv"), row.names = FALSE)
  utils::write.csv(da, file.path(COMPARE_DIR, "run21_support_points.csv"), row.names = FALSE)
  utils::write.csv(db, file.path(COMPARE_DIR, "run23_support_points.csv"), row.names = FALSE)
  pa <- extract_post(a, "Run 21"); pb <- extract_post(b, "Run 23")
  if (!is.null(pa) && !is.null(pb)) {
    pairs <- merge(pa, pb, by = c("id", "time", "outeq"), suffixes = c("_21", "_23"))
    pairs <- pairs[!duplicated(pairs[c("id", "time", "outeq")]), , drop = FALSE]
    # The training datasets differ by design. Compare ONLY quantitatively observed
    # rows with matching observed values and censor states in both runs.
    matched <- is.finite(pairs$obs_21) & is.finite(pairs$obs_23) &
      abs(pairs$obs_21 - pairs$obs_23) <= 1e-8 &
      pairs$cens_21 == "none" & pairs$cens_23 == "none" &
      is.finite(pairs$pred_21) & is.finite(pairs$pred_23)
    pairs$eligible_metric <- !is.na(matched) & matched
    utils::write.csv(pairs, file.path(COMPARE_DIR, "posterior_matched_rows.csv"), row.names = FALSE)
    z <- pairs[pairs$eligible_metric, , drop = FALSE]
    if (nrow(z)) {
      bycomp <- split(z, z$outeq)
      metrics <- do.call(rbind, lapply(bycomp, function(t) {
        e21 <- t$pred_21 - t$obs_21
        e23 <- t$pred_23 - t$obs_23
        data.frame(outeq = t$outeq[1], compartment = ifelse(t$outeq[1] == 1, "Plasma", "ELF"),
                   n = nrow(t), n_subjects = length(unique(t$id)),
                   bias_21 = mean(e21), bias_23 = mean(e23),
                   rmse_21 = sqrt(mean(e21^2)), rmse_23 = sqrt(mean(e23^2)),
                   delta_rmse_23_minus_21 = sqrt(mean(e23^2)) - sqrt(mean(e21^2)))
      }))
      utils::write.csv(metrics, file.path(COMPARE_DIR, "posterior_matched_metrics.csv"), row.names = FALSE)
      print(metrics, row.names = FALSE)
    } else message("No directly comparable uncensored posterior rows; parameter comparison still saved.")
  } else message("Posterior outputs unavailable; population comparison saved.")
  cat("Run 21 vs 23 comparison written to: ", COMPARE_DIR, "\n", sep = "")
  print(summary[, c("parameter", "weighted_mean_21", "weighted_mean_23", "delta_mean_23_minus_21")], row.names = FALSE)
  invisible(summary)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) && !identical(args[[1]], "compare")) stop("Usage: Cens_Compare.R [compare]", call. = FALSE)
  compare_cens_runs()
}
