# =============================================================================
# MEM_mmopt_public :: sensitivity to WHICH concentration is used (Table S3)
# VERSION 2.2.0
#
# Question (investigator, 2026-11-11): does forecast error depend on which
# occasion-1 plasma concentration the individual prediction is conditioned FROM,
# or which concentration it predicts TO?
#   occ1_to_occ2  : one occasion-1 plasma -> occasion-2 plasma
#   plasma_to_elf : one occasion-1 plasma -> occasion-1 ELF
# Eligibility as Table 3 (fit x31 = Run 1531): any occasion-1 plasma may condition
# (censored included, before or after the ELF sample); targets are uncensored.
#
# Design: every eligible (conditioning, target) pair is evaluated, so the result
# is the exact expectation over a random choice, with no Monte Carlo error.
#   - Patient i has n_i occasion-1 plasma concentrations, in time order 1..n_i.
#     Fit j (j = 1..J, J = max n_i) conditions each patient with n_i >= j on that
#     patient's j-th concentration ONLY; everything else is masked (OUT = -99).
#     cycles = 0, Run 15 support, gamma fixed (Valid.R fit_cycles0, pair 15),
#     run 16000 + j. Every conditioning concentration is used exactly once.
#   - Each fit's posterior median is scored at all of that patient's targets.
#   - Patients weighted equally: a patient's error = mean over all of its pairs;
#     rMPE = mean over patients of the patient-mean e; rMAPE = mean over patients
#     of the patient-mean |e|. 95% CI: subject-cluster bootstrap, 2000, seed 1234
#     (as the paper). Population prediction: occasion fits 1502 / 1501 (Table 3).
#   - Table S3 reports occ1_to_occ2 only (investigator, 2026-11-11): every ELF
#     patient has a single occasion-1 plasma concentration and a single ELF
#     target, so plasma_to_elf cannot show sensitivity to the choice; it is still
#     evaluated and kept in PRIVATE_all_pairs.csv.
#   - Dependence on the choice (descriptive): within-patient SD of e across
#     conditioning concentrations (same target) = FROM; across targets (same
#     conditioning concentration) = TO; next to the between-patient SD.
#
# CLI (repo root):
#   bash mem.sh random-forecast check                 # counts, eligibility, no fit
#   bash mem.sh random-forecast fit [--overwrite]     (C; J fits; resumes)
#   bash mem.sh random-forecast summarize             # read-only -> Table S3
# Files with study IDs are named PRIVATE_* and stay in git-ignored generated/.
# =============================================================================

source("Pmetrics/Rscript/Tables.R")   # Valid.R (selection, fit_cycles0), ms_pop_pred, ms_sr, ms_boot; computes nothing

RF_VERSION <- "2.2.0"
RF_PAIR <- "15"
RF_RUN0 <- 16000L                 # fit j -> Run 16000 + j
RF_OUT <- file.path(PATHS$generated, "random_forecast")
RF_TABLE <- file.path(TABLES_DIR, "Table_S3_random_forecast.csv")
RF_TABLE_ENDPOINTS <- "occ1_to_occ2"   # see header: plasma_to_elf has no alternative conditioning sample
rf_run <- function(j) RF_RUN0 + as.integer(j)
rf_done <- function(run) file.exists(file.path(PATHS$runs, as.character(run), "outputs", "cycles.csv"))
kk <- function(id, t) paste(as.numeric(id), sprintf("%.4f", as.numeric(t)))
# Is an existing run's input identical to the data this selection would be fitted on now?
# Compares the run's stored standardized data with freshly regenerated data, row by row, on
# every shared column (doses, observations, censoring, covariates), so a change in the source
# data -- not only in the selected sample times -- is caught. Gamma/prior are checked at fit time.
RF_IGNORE_COLS <- c("c0", "c1", "c2", "c3")          # assay-error columns, unused (gamma fixed)
rf_norm <- function(d) {
  d <- as.data.frame(d, stringsAsFactors = FALSE); names(d) <- tolower(names(d))
  if ("cens" %in% names(d)) { cc <- tolower(trimws(as.character(d$cens)))
    cc[cc %in% c("0", "", NA)] <- "none"; cc[cc == "1"] <- "bloq"; cc[cc == "-1"] <- "aloq"; d$cens <- cc }
  d[order(as.numeric(d$id), as.numeric(d$time), -as.numeric(d$evid), dplyr::coalesce(as.numeric(d$outeq), -1)), , drop = FALSE]
}
rf_same_data <- function(a, b) {
  a <- rf_norm(a); b <- rf_norm(b)
  if (nrow(a) != nrow(b)) return(sprintf("row count %d vs %d", nrow(a), nrow(b)))
  bad <- character()
  for (v in setdiff(intersect(names(a), names(b)), RF_IGNORE_COLS)) {
    x <- a[[v]]; y <- b[[v]]; xn <- suppressWarnings(as.numeric(x)); yn <- suppressWarnings(as.numeric(y))
    num <- !any(is.na(xn) & !is.na(x)) && !any(is.na(yn) & !is.na(y))   # both columns fully numeric
    eq <- if (num) (is.na(xn) & is.na(yn)) | (!is.na(xn) & !is.na(yn) & abs(xn - yn) <= 1e-8 * pmax(1, abs(xn)))
          else (is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & as.character(x) == as.character(y))
    if (!all(eq)) bad <- c(bad, v)
  }
  if (length(bad)) paste("differs in", paste(bad, collapse = ", ")) else ""
}
rf_matches <- function(run, x, cond, why = FALSE) {
  sd <- tryCatch(as.data.frame(PM_load(run, path = PATHS$runs)$data$standard_data), error = function(e) NULL)
  if (is.null(sd)) return(if (why) "run data not readable" else FALSE)
  r <- rf_same_data(sd, PM_data$new(rf_data(x, cond), quiet = TRUE)$standard_data)
  if (why) r else identical(r, "")
}

rf_design <- function(x) {
  p1 <- as.data.frame(occasion1_plasma(x))                 # id, t, k (time order), n_plasma
  occ <- assign_occasions(x$samples) %>% dplyr::transmute(id, obs_time = sample_time, occasion)
  obs <- x$data_frame %>%
    dplyr::filter(evid == 0, is.finite(out), out != -99, outeq %in% c(1, 2), tolower(as.character(cens)) == "none") %>%
    dplyr::transmute(id, outeq = as.numeric(outeq), obs_time = as.numeric(time), out = as.numeric(out)) %>%
    dplyr::inner_join(occ, by = c("id", "obs_time")) %>% as.data.frame()
  ids <- unique(p1$id)
  list(cond = p1, J = max(p1$k),
       targets = list(occ1_to_occ2 = obs[obs$occasion == 2 & obs$outeq == 1 & obs$id %in% ids, ],
                      plasma_to_elf = obs[obs$occasion == 1 & obs$outeq == 2 & obs$id %in% ids, ]))
}

rf_data <- function(x, cond) {
  real <- cond %>% dplyr::transmute(id, .time = as.numeric(t), .real = TRUE)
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
  got <- d %>% dplyr::filter(evid == 0, is.finite(out), out != -99)
  if (any(as.numeric(got$outeq) != 1) || nrow(got) != nrow(cond) || !setequal(kk(got$id, got$time), kk(cond$id, cond$t))) {
    stop("Real observations are not exactly the selected plasma concentrations (one per patient).", call. = FALSE)
  }
  d
}

rf_check <- function() {
  assert_valid_packages()
  x <- select_validation_samples(write_outputs = FALSE); assert_validation_anchors(x)
  ds <- rf_design(x)
  pall_ids <- unique(as.numeric(plasma_conditioning_data(x, "pall")$id))
  n_i <- table(ds$cond$id)
  cat("Conditioning-choice sensitivity check (no fit)\n")
  cat("  patients (any occasion-1 plasma) = Run 1531 cohort: ", length(n_i), " = ", setequal(as.numeric(names(n_i)), pall_ids), "\n", sep = "")
  cat("  occasion-1 plasma per patient (conditioning choices; n patients): ", paste(names(table(n_i)), table(n_i), sep = ": ", collapse = "  "), "\n", sep = "")
  cat("  fits needed J = ", ds$J, " (Runs ", rf_run(1), "-", rf_run(ds$J), "); patients in fit j: ",
      paste(vapply(seq_len(ds$J), function(j) sum(ds$cond$k == j), 1L), collapse = " / "), "\n", sep = "")
  for (ep in names(ds$targets)) {
    tg <- ds$targets[[ep]]; m_i <- table(tg$id)
    pairs <- sum(n_i[names(m_i)] * m_i)
    cat(sprintf("  %-13s: %d targets in %d patients (targets per patient: %s); %d (conditioning, target) pairs\n", ep, nrow(tg), length(m_i),
                paste(names(table(m_i)), table(m_i), sep = ": ", collapse = "  "), pairs))
  }
  tg <- ds$targets$plasma_to_elf
  after <- merge(ds$cond, data.frame(id = tg$id, elf_time = tg$obs_time), by = "id")
  cat(sprintf("  plasma_to_elf pairs whose conditioning plasma is AFTER the ELF sample: %d of %d (patients: %d); kept, as in Table 3\n",
              sum(after$t > after$elf_time + 1e-6), nrow(after), length(unique(after$id[after$t > after$elf_time + 1e-6]))))
  for (j in seq_len(ds$J)) invisible(rf_data(x, ds$cond[ds$cond$k == j, c("id", "t")]))
  cat("  masking: each fit's real observations = one selected plasma per patient: TRUE (checked for all J fits)\n")
  cat("  weighting: every patient counts once (mean over its pairs)\n")
  cat("  complete fits: ", sum(vapply(seq_len(ds$J), function(j) rf_done(rf_run(j)), logical(1))), " of ", ds$J, "\n", sep = "")
  invisible(ds)
}

rf_fit <- function(overwrite = FALSE) {
  assert_valid_packages()
  x <- select_validation_samples(write_outputs = FALSE); assert_validation_anchors(x)
  ds <- rf_design(x); pair <- VALID_PAIRS[[RF_PAIR]]
  dir.create(file.path(RF_OUT, "data"), recursive = TRUE, showWarnings = FALSE)
  for (j in seq_len(ds$J)) {
    run <- rf_run(j); cond <- ds$cond[ds$cond$k == j, c("id", "t")]
    if (rf_done(run) && !overwrite) {
      w <- rf_matches(run, x, cond, why = TRUE)
      if (identical(w, "")) { cat(sprintf("Fit %d: Run %d complete and identical to current data; skipped\n", j, run)); next }
      cat(sprintf("Fit %d: Run %d input %s; refitting\n", j, run, w))
    }
    d <- rf_data(x, cond)
    readr::write_csv(d, file.path(RF_OUT, "data", sprintf("PRIVATE_fit%d.csv", j)), na = "")
    fit_cycles0(pair, PM_data$new(d, quiet = TRUE), run, overwrite = dir.exists(file.path(PATHS$runs, as.character(run))),
                label = sprintf("conditioning on each patient's occasion-1 plasma #%d, %d patients", j, nrow(cond)))
  }
  invisible(TRUE)
}

rf_summarize <- function() {
  assert_valid_packages()
  x <- select_validation_samples(write_outputs = FALSE); assert_validation_anchors(x)
  ds <- rf_design(x)
  miss <- which(!vapply(seq_len(ds$J), function(j) rf_done(rf_run(j)), logical(1)))
  if (length(miss)) stop("Fit(s) ", paste(miss, collapse = ", "), " missing; run `bash mem.sh random-forecast fit`.", call. = FALSE)
  rows <- list()
  for (j in seq_len(ds$J)) {
    run <- rf_run(j); cond <- ds$cond[ds$cond$k == j, ]
    res <- PM_load(run, path = PATHS$runs)
    w <- rf_matches(run, x, cond, why = TRUE)
    if (!identical(w, "")) stop("Run ", run, " input ", w, " vs current data; rerun `bash mem.sh random-forecast fit`.", call. = FALSE)
    p <- as.data.frame(res$post$data); p <- p[tolower(as.character(p$icen)) == "median", ]
    p <- data.frame(id = as.numeric(p$id), outeq = as.numeric(p$outeq), ptime = as.numeric(p$time), pred = as.numeric(p$pred))
    for (ep in names(ds$targets)) {
      tg <- ds$targets[[ep]]; tg <- tg[tg$id %in% cond$id, ]
      if (!nrow(tg)) next
      tg <- data.frame(id = as.numeric(tg$id), outeq = tg$outeq, obs_time = tg$obs_time, out = tg$out)
      m <- merge(tg, p, by = c("id", "outeq")); m <- m[abs(m$ptime - m$obs_time) < 1e-6, ]
      m <- m[!duplicated(m[c("id", "outeq", "obs_time")]), ]
      if (nrow(m) != nrow(tg)) stop("Run ", run, " ", ep, ": ", nrow(tg) - nrow(m), " target(s) without a prediction.", call. = FALSE)
      m$cond_time <- cond$t[match(m$id, as.numeric(cond$id))]
      rows[[length(rows) + 1L]] <- data.frame(endpoint = ep, fit = j, run = run, m[c("id", "cond_time", "obs_time", "out", "pred")])
    }
  }
  pr <- do.call(rbind, rows)
  pr$e <- ms_sr(pr$pred, pr$out)
  pops <- do.call(rbind, lapply(names(ds$targets), function(ep) {
    tg <- ds$targets[[ep]]
    tg <- data.frame(id = as.numeric(tg$id), outeq = tg$outeq, obs_time = tg$obs_time, out = tg$out, cond_time = NA_real_)
    z <- ms_pop_pred(tg, occasion_run(15L, if (ep == "occ1_to_occ2") 2L else 1L))
    data.frame(endpoint = ep, id = z$id, obs_time = z$obs_time, out = z$out, e = ms_sr(z$pop_pred, z$out))
  }))
  dir.create(RF_OUT, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(pr, file.path(RF_OUT, "PRIVATE_all_pairs.csv"), row.names = FALSE)

  pw <- function(id, e) { m <- tapply(e, id, mean); a <- tapply(abs(e), id, mean)   # patient means
    list(rMPE = mean(m), rMAPE = mean(a), ci_mpe = ms_boot(names(m), as.numeric(m), mean), ci_mape = ms_boot(names(a), as.numeric(a), mean)) }
  wsd <- function(z, by, over) {    # within-patient SD of e across `over`, holding `by` fixed (groups with >= 2)
    g <- split(z$e, paste(z$id, z[[by]]))
    s <- vapply(g, function(v) if (length(v) >= 2) stats::sd(v) else NA_real_, 0)
    ids <- sub(" .*", "", names(g)); s <- tapply(s, ids, function(v) mean(v, na.rm = TRUE)); s <- s[is.finite(s)]
    c(n = length(s), median = if (length(s)) stats::median(s) else NA, q1 = if (length(s)) stats::quantile(s, 0.25, names = FALSE) else NA,
      q3 = if (length(s)) stats::quantile(s, 0.75, names = FALSE) else NA)
  }
  t3 <- utils::read.csv(file.path(TABLES_DIR, "Table_R5_sequential_forecast.csv"), stringsAsFactors = FALSE)
  lab <- c(occ1_to_occ2 = "Occasion 1 plasma -> occasion 2 plasma", plasma_to_elf = "Occasion 1: plasma -> ELF")
  tab <- list()
  for (ep in RF_TABLE_ENDPOINTS) {
    z <- pr[pr$endpoint == ep, ]; zp <- pops[pops$endpoint == ep, ]
    fr <- wsd(z, "obs_time", "cond_time"); to <- wsd(z, "cond_time", "obs_time")
    between <- stats::sd(tapply(z$e, z$id, mean))
    for (pd in c("Population (prior)", "Individual (posterior)")) {
      w <- if (pd == "Individual (posterior)") pw(z$id, z$e) else pw(zp$id, zp$e)
      r <- t3[t3$forecast == lab[[ep]] & t3$prediction == pd, ]
      ind <- pd == "Individual (posterior)"
      tab[[length(tab) + 1L]] <- data.frame(
        endpoint = lab[[ep]], prediction = pd, patients = length(unique(if (ind) z$id else zp$id)),
        conditioning_choices = if (ind) length(unique(paste(z$id, z$cond_time))) else NA, targets = nrow(zp),
        pairs = if (ind) nrow(z) else NA,
        rMPE = w$rMPE, rMPE_lo = w$ci_mpe[1], rMPE_hi = w$ci_mpe[2], rMAPE = w$rMAPE, rMAPE_lo = w$ci_mape[1], rMAPE_hi = w$ci_mape[2],
        sd_e_within_from = if (ind) fr[["median"]] else NA, sd_e_within_from_patients = if (ind) fr[["n"]] else NA,
        sd_e_within_to = if (ind) to[["median"]] else NA, sd_e_within_to_patients = if (ind) to[["n"]] else NA,
        sd_e_between_patients = if (ind) between else NA,
        table3_n = if (nrow(r)) r$n else NA, table3_rMPE = if (nrow(r)) r$rMPE else NA, table3_rMAPE = if (nrow(r)) r$rMAPE else NA,
        stringsAsFactors = FALSE)
    }
  }
  tab <- do.call(rbind, tab)
  tab$note <- ""
  tab$note[1] <- paste0("Occasion-1 plasma -> occasion-2 plasma only (no ELF patient had more than one eligible conditioning concentration). ",
                        "Individual = posterior median from cycles = 0 fits (Run 15 support, gamma fixed), each conditioned on ONE occasion-1 plasma ",
                        "concentration per patient; every eligible (conditioning, target) pair evaluated (", ds$J, " fits). Patients weighted equally ",
                        "(mean over each patient's pairs) = expected error for a randomly chosen conditioning and target concentration. 95% CI ",
                        "subject-cluster bootstrap (2000, seed 1234). sd_e_within_from / _to: median over patients of the SD of e across ",
                        "conditioning concentrations (same target) / across targets (same conditioning concentration), patients with >= 2; ",
                        "sd_e_between_patients: SD of patient-mean e. table3_*: all occasion-1 plasma conditioning, observation-weighted (Table 3).")
  ms_write(tab, basename(RF_TABLE))
  invisible(tab)
}

rf_cli <- function(args = commandArgs(trailingOnly = TRUE)) {
  cmd <- if (length(args)) tolower(args[[1L]]) else "check"
  if (cmd == "check") rf_check()
  else if (cmd == "fit") rf_fit(overwrite = "--overwrite" %in% args)
  else if (cmd == "summarize") rf_summarize()
  else stop("Usage: RandomForecast.R check | fit [--overwrite] | summarize", call. = FALSE)
}

if (sys.nframe() == 0L) rf_cli()
