# =============================================================================
# MEM_mmopt_public :: long-range plasma forecasting (Figure S2)
# VERSION 1.4.0  (supplementary; read-only)
#
# Question: how well do individual predictions conditioned on ALL occasion-1
# plasma concentrations (existing Run 1531, cycles = 0, published prior)
# predict plasma concentrations in occasions 2-7, compared with the population
# prediction?
#
# Read-only. No fitting, no MMopt, no simulation. Reads the analysis data
# (Valid.R), the Run 1531 data file and outputs, Runs 1500/1502 outputs, and
# the existing Table 3 / valid_occasion_errors.csv for regression checks.
# Writes only Pmetrics/generated/long_forecast/ (cleared on --overwrite).
# Files named PRIVATE_* hold study IDs and stay in the git-ignored generated/
# folder; every other output uses anonymised labels (P01, P02, ...).
#
# Error: sr_e = 200 (pred - obs) / (|pred| + |obs|), positive = over-prediction;
# rMPE = mean sr_e, rMAPE = mean |sr_e|; 95% CI subject-cluster bootstrap
# (2000, seed 1234) -- Tables.R ms_sr / ms_metrics, unchanged.
#
# CLI (repo root):
#   bash mem.sh long-forecast run [--overwrite]
#   (= Rscript --vanilla Pmetrics/Rscript/LongForecast.R run [--overwrite])
# =============================================================================

source("Pmetrics/Rscript/Tables.R")   # sources Valid.R -> Analysis.R; computes nothing

TLF_VERSION <- "1.4.0"
TLF_TOL_T <- 1e-6
TLF_TOL_PRED <- 1e-6          # relative agreement between two Pmetrics output tables
TLF_TOL_TABLE <- 1e-6         # regression vs the existing Table 3 CSV
TLF_COND_RUN <- plasma_run(15L, "pall")   # 1531
TLF_OCC2_POP_RUN <- occasion_run(15L, 2L) # 1502 (Table 3 occasion-2 population comparator)
TLF_PRIOR_RUN <- 1500L

# Occasion audit supplied by the investigator (2026-11-09).
TLF_EXPECTED <- data.frame(occasion = 1:7,
                           patients = c(66L, 20L, 9L, 6L, 4L, 2L, 2L),
                           plasma   = c(84L, 40L, 17L, 12L, 7L, 3L, 3L))

TLF_OUT <- file.path(PATHS$generated, "long_forecast")

tlf_args <- function(args = commandArgs(trailingOnly = TRUE)) {
  cmd <- if (length(args)) tolower(args[[1L]]) else ""
  if (cmd != "run") stop("Usage: LongForecast.R run [--overwrite]", call. = FALSE)
  if (dir.exists(TLF_OUT) && length(list.files(TLF_OUT))) {
    if (!"--overwrite" %in% args) stop("Output exists; use --overwrite: ", TLF_OUT, call. = FALSE)
    unlink(file.path(TLF_OUT, "*"), recursive = TRUE)
  }
  dir.create(TLF_OUT, recursive = TRUE, showWarnings = FALSE)
  TLF_OUT
}

say <- function(...) cat(..., "\n", sep = "")
fail <- function(...) stop(paste0(...), call. = FALSE)
is_uncens <- function(c) tolower(trimws(as.character(c))) %in% c("none", "0", "")

# One prediction per (id, outeq, time). Exact duplicate values are collapsed and
# counted; differing duplicates are a hard stop.
tlf_pred_table <- function(df, label, type = NULL) {
  d <- as.data.frame(df)
  if (!is.null(type)) d <- d[tolower(as.character(d$pred.type)) == type, , drop = FALSE]
  d <- d[tolower(as.character(d$icen)) == "median", , drop = FALSE]
  d <- data.frame(id = as.numeric(d$id), outeq = as.numeric(d$outeq),
                  ptime = as.numeric(d$time), pred = as.numeric(d$pred))
  key <- paste(d$id, d$outeq, sprintf("%.6f", d$ptime))
  dup <- duplicated(key) | duplicated(key, fromLast = TRUE)
  if (any(dup)) {
    spread <- tapply(d$pred[dup], key[dup], function(v) diff(range(v)))
    if (any(spread > TLF_TOL_PRED * pmax(1, tapply(abs(d$pred[dup]), key[dup], max)))) {
      fail(label, ": ", sum(spread > 0), " (id, outeq, time) key(s) carry different predictions.")
    }
  }
  attr_n <- sum(duplicated(key))
  d <- d[!duplicated(key), , drop = FALSE]
  attr(d, "n_dup_collapsed") <- attr_n
  d
}

# Data-frame comparison (item 4): same rows (sorted id, time, evid, outeq) and
# every key column equal -- IDs, event types, dosing, output equations,
# observations, censoring and covariates. Numeric tolerance 1e-9 (relative).
TLF_KEY_COLS <- c("id", "evid", "time", "dur", "dose", "addl", "ii", "input", "out", "outeq", "cens",
                  "c0", "c1", "c2", "c3", "age", "male", "ht", "wt", "scr", "crcl", "bsa", "crcl_bsa",
                  "ecmo", "hd", "crrt", "cvvh", "cvvhd", "cvvhdf", "flow", "qb")
TLF_CENS_MAP <- c(`0` = "none", `1` = "bloq", `-1` = "aloq")
tlf_norm_data <- function(d) {
  d <- as.data.frame(d, stringsAsFactors = FALSE); names(d) <- tolower(names(d))
  if ("cens" %in% names(d)) {
    cc <- tolower(trimws(as.character(d$cens)))
    hit <- cc %in% names(TLF_CENS_MAP); cc[hit] <- TLF_CENS_MAP[cc[hit]]
    cc[is.na(cc) | cc == ""] <- "none"; d$cens <- cc
  }
  for (v in setdiff(names(d), "cens")) {
    n <- suppressWarnings(as.numeric(as.character(d[[v]])))
    if (!any(is.na(n) & !is.na(d[[v]]) & nzchar(as.character(d[[v]])))) d[[v]] <- n else d[[v]] <- as.character(d[[v]])
  }
  ord <- order(d$id, d$time, -d$evid, dplyr::coalesce(d$outeq, -1), dplyr::coalesce(d$dose, -1))
  d[ord, , drop = FALSE]
}
tlf_compare_data <- function(a, b, la, lb, skip = character()) {
  a <- tlf_norm_data(a); b <- tlf_norm_data(b)
  key <- setdiff(intersect(TLF_KEY_COLS, union(names(a), names(b))), skip)
  miss_a <- setdiff(key, names(a)); miss_b <- setdiff(key, names(b))
  cols <- setdiff(key, c(miss_a, miss_b))
  if (nrow(a) != nrow(b)) {
    return(list(ok = FALSE, table = NULL,
                detail = paste0(la, " has ", nrow(a), " rows, ", lb, " ", nrow(b), " (IDs only in ", la, ": ",
                                length(setdiff(unique(a$id), unique(b$id))), "; only in ", lb, ": ",
                                length(setdiff(unique(b$id), unique(a$id))), ")")))
  }
  tab <- do.call(rbind, lapply(cols, function(v) {
    x <- a[[v]]; y <- b[[v]]
    eq <- if (is.numeric(x) && is.numeric(y)) (is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & abs(x - y) <= 1e-9 * pmax(1, abs(x)))
          else (is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & as.character(x) == as.character(y))
    data.frame(column = v, rows_differ = sum(!eq), ids_affected = length(unique(a$id[!eq])))
  }))
  miss_lab <- c(if (length(miss_a)) paste0("[missing in ", la, "] ", miss_a), if (length(miss_b)) paste0("[missing in ", lb, "] ", miss_b))
  if (length(miss_lab)) tab <- rbind(tab, data.frame(column = miss_lab, rows_differ = NA_integer_, ids_affected = NA_integer_))
  ok <- !length(miss_a) && !length(miss_b) && all(tab$rows_differ == 0, na.rm = TRUE)
  list(ok = ok, table = cbind(comparison = paste(la, "vs", lb), tab),
       detail = paste0(nrow(a), " rows; ", length(cols), " columns compared (", paste(cols, collapse = ","), "); ",
                       if (ok) "all identical" else paste0("differing: ", paste(tab$column[is.na(tab$rows_differ) | tab$rows_differ > 0], collapse = ", "))))
}

# Attach predictions; every target row must match exactly one prediction row.
tlf_attach <- function(target, pt, name) {
  m <- merge(target, pt, by = c("id", "outeq"), all.x = FALSE)
  m <- m[abs(m$ptime - m$obs_time) < TLF_TOL_T, , drop = FALSE]
  k_t <- paste(target$id, target$outeq, sprintf("%.6f", target$obs_time))
  k_m <- paste(m$id, m$outeq, sprintf("%.6f", m$obs_time))
  if (any(duplicated(k_m))) fail(name, ": duplicated prediction matches for ", sum(duplicated(k_m)), " row(s).")
  miss <- setdiff(k_t, k_m)
  m$ptime <- NULL
  names(m)[names(m) == "pred"] <- name
  list(data = m, missing = miss)
}

tlf_metric_row <- function(z, group, prediction, col, ci = TRUE) {
  sr <- ms_sr(z[[col]], z$out)
  if (nrow(z) < MS_MIN_N) {
    return(data.frame(group = group, prediction = prediction, n = nrow(z), patients = length(unique(z$id)),
                      rMPE = NA, rMPE_lo = NA, rMPE_hi = NA, rMAPE = NA, rMAPE_lo = NA, rMAPE_hi = NA,
                      note = paste0("omitted (n < ", MS_MIN_N, ")")))
  }
  if (ci) {
    cbind(data.frame(group = group, prediction = prediction), ms_metrics(z$id, sr) |>
            stats::setNames(c("n", "patients", "rMPE", "rMPE_lo", "rMPE_hi", "rMAPE", "rMAPE_lo", "rMAPE_hi")),
          note = "")
  } else {
    data.frame(group = group, prediction = prediction, n = nrow(z), patients = length(unique(z$id)),
               rMPE = mean(sr), rMPE_lo = NA, rMPE_hi = NA, rMAPE = mean(abs(sr)), rMAPE_lo = NA, rMAPE_hi = NA,
               note = "descriptive (no CI)")
  }
}

run_long_forecast <- function(out) {
  assert_valid_packages()
  audit <- list()
  chk <- function(check, pass, detail, hard = TRUE) {
    pass <- isTRUE(pass)
    audit[[length(audit) + 1L]] <<- data.frame(check = check, pass = pass, detail = detail)
    say(sprintf("  [%s] %s: %s", if (pass) "PASS" else if (hard) "FAIL" else "WARN", check, detail))
    if (!pass && hard) {
      utils::write.csv(do.call(rbind, audit), file.path(out, "tlf_audit_checks.csv"), row.names = FALSE)
      fail("Audit check failed: ", check, " -- ", detail)
    }
  }
  say("== Long-range plasma forecasting, Figure S2 (v", TLF_VERSION, ")")

  # ---- A. Eligible plasma observations by occasion (current analysis data)
  x <- select_validation_samples(write_outputs = FALSE)
  assert_validation_anchors(x)
  occ <- assign_occasions(x$samples) %>% dplyr::transmute(id = as.numeric(id), obs_time = sample_time, occasion)
  obs <- x$data_frame %>%
    dplyr::filter(evid == 0, as.numeric(outeq) == 1, is.finite(out), out != -99) %>%
    dplyr::transmute(id = as.numeric(id), outeq = 1, obs_time = as.numeric(time), out = as.numeric(out), cens)
  obs <- dplyr::left_join(obs, occ, by = c("id", "obs_time"))
  chk("A1 every plasma observation has an occasion", all(!is.na(obs$occasion)),
      paste0(sum(is.na(obs$occasion)), " without occasion"))
  pat_any <- occ %>% dplyr::distinct(id, occasion) %>% dplyr::count(occasion, name = "patients_any")
  pat_pla <- obs %>% dplyr::distinct(id, occasion) %>% dplyr::count(occasion, name = "patients_plasma")
  n_pla <- obs %>% dplyr::count(occasion, name = "plasma")
  cnt <- TLF_EXPECTED %>% dplyr::rename(exp_patients = patients, exp_plasma = plasma) %>%
    dplyr::full_join(pat_any, by = "occasion") %>% dplyr::full_join(pat_pla, by = "occasion") %>%
    dplyr::full_join(n_pla, by = "occasion") %>% dplyr::arrange(occasion)
  cnt[is.na(cnt)] <- 0L
  utils::write.csv(cnt, file.path(out, "tlf_occasion_counts.csv"), row.names = FALSE)
  print(cnt, row.names = FALSE)
  chk("A2 plasma concentrations per occasion = audit", identical(as.integer(cnt$plasma), as.integer(cnt$exp_plasma)),
      paste(cnt$occasion, cnt$plasma, sep = ":", collapse = " "))
  pat_ok_any <- identical(as.integer(cnt$patients_any), as.integer(cnt$exp_patients))
  pat_ok_pla <- identical(as.integer(cnt$patients_plasma), as.integer(cnt$exp_patients))
  chk("A3 patients per occasion = audit (any matrix or plasma)", pat_ok_any || pat_ok_pla,
      paste0("matched on ", if (pat_ok_any) "any-matrix" else if (pat_ok_pla) "plasma" else "neither", " patient counts"))
  late <- obs %>% dplyr::filter(occasion >= 4)
  chk("A4 occasions 4-7: 25 plasma concentrations from 6 patients",
      nrow(late) == 25L && dplyr::n_distinct(late$id) == 6L,
      paste0(nrow(late), " concentrations, ", dplyr::n_distinct(late$id), " patients"))
  n_cens <- sum(!is_uncens(obs$cens[obs$occasion >= 2]))
  chk("A5 censored plasma in occasions 2-7 recorded (not scored)", TRUE, paste0(n_cens, " censored"))

  # ---- B. Run 1531 data file: what the fit saw
  f <- plasma_design_file("pall")
  chk("B1 Run 1531 data file present", file.exists(f), f)
  fd <- readr::read_csv(f, show_col_types = FALSE); names(fd) <- tolower(names(fd))
  fd <- fd %>% dplyr::mutate(id = as.numeric(id), time = as.numeric(time), out = as.numeric(out),
                             outeq = as.numeric(outeq), evid = as.numeric(evid))
  regen <- plasma_conditioning_data(x, "pall")
  res <- PM_load(TLF_COND_RUN, path = PATHS$runs)
  c_file <- tlf_compare_data(regen, fd, "regenerated", "Run 1531 data file")
  in_tabs <- list(c_file$table)
  chk("B2 Run 1531 data file = regenerated data (IDs, dosing, outeq, OUT, CENS, covariates)", c_file$ok, c_file$detail)
  stored <- tryCatch(res$data$standard_data, error = function(e) NULL)
  if (is.null(stored)) {
    chk("B2b Run 1531 stored input ($data) = regenerated data", FALSE, "Run 1531 result has no $data$standard_data", hard = FALSE)
  } else {
    c_run <- tlf_compare_data(regen, stored, "regenerated", "Run 1531 stored input")
    in_tabs[[length(in_tabs) + 1L]] <- c_run$table
    chk("B2b Run 1531 stored input ($data) = regenerated data", c_run$ok, c_run$detail)
  }
  real <- fd %>% dplyr::filter(evid == 0, is.finite(out), out != -99)
  real_occ <- dplyr::left_join(real %>% dplyr::transmute(id, obs_time = time, outeq), occ, by = c("id", "obs_time"))
  chk("B3 Run 1531 real observations are occasion-1 plasma only",
      all(real_occ$outeq == 1) && !anyNA(real_occ$occasion) && all(real_occ$occasion == 1),
      paste0(nrow(real), " real observations; outeq ", paste(unique(real_occ$outeq), collapse = "/"),
             "; occasions ", paste(unique(real_occ$occasion), collapse = "/")))
  cohort <- unique(real$id)
  cond_last <- real %>% dplyr::group_by(id) %>%
    dplyr::summarise(n_cond = dplyr::n(), cond_first = min(time), cond_last = max(time), .groups = "drop")

  # Targets: uncensored plasma, occasions 2-7
  tgt_all <- obs %>% dplyr::filter(occasion >= 2, is_uncens(cens))
  not_in <- tgt_all %>% dplyr::filter(!id %in% cohort)
  occ1_pla_ids <- unique(obs$id[obs$occasion == 1])
  chk("B4 later-occasion patients absent from Run 1531 have no occasion-1 plasma",
      !any(not_in$id %in% occ1_pla_ids),
      paste0(nrow(not_in), " concentration(s) from ", dplyr::n_distinct(not_in$id),
             " patient(s) not in Run 1531 (no occasion-1 plasma; not forecastable)"))
  tgt <- tgt_all %>% dplyr::filter(id %in% cohort)
  masked <- dplyr::inner_join(tgt %>% dplyr::select(id, obs_time),
                              fd %>% dplyr::filter(evid == 0, outeq == 1) %>% dplyr::transmute(id, obs_time = time, fout = out),
                              by = c("id", "obs_time"))
  chk("B5 every target row is present in the Run 1531 data and masked (OUT = -99)",
      nrow(masked) == nrow(tgt) && all(masked$fout == -99),
      paste0(nrow(masked), "/", nrow(tgt), " present; ", sum(masked$fout != -99), " not masked"))

  key_tab <- data.frame(id = sort(cohort), patient = sprintf("P%02d", seq_along(cohort)))

  # ---- C. Predictions from Run 1531 (posterior and population)
  post_g <- tlf_pred_table(res$post$data, "1531 $post")
  op_post <- tlf_pred_table(res$op$data, "1531 $op post", "post")
  op_pop <- tlf_pred_table(res$op$data, "1531 $op pop", "pop")
  pop_g <- if (!is.null(res$pop) && !is.null(res$pop$data)) tlf_pred_table(res$pop$data, "1531 $pop") else NULL

  ai <- tlf_attach(tgt, post_g, "ind_pred")
  if (length(ai$missing)) {
    utils::write.csv(data.frame(missing_key = ai$missing), file.path(out, "PRIVATE_missing_individual_predictions.csv"), row.names = FALSE)
  }
  chk("C1 individual (posterior median, $post) prediction for every target row", !length(ai$missing),
      paste0(length(ai$missing), " missing of ", nrow(tgt),
             if (length(ai$missing)) ". Remedy: Run 1531 lacks later prediction times; smallest remedy is a refit of design 'pall' with the same data file (not launched)." else ""))
  # Population: $op if it covers every row, else $pop grid validated against $op on shared rows.
  a_op <- tlf_attach(tgt, op_pop, "pop_pred")
  if (!length(a_op$missing)) {
    pop_src <- "$op (pred.type pop, icen median)"; ap <- a_op
  } else {
    chk("C2a $pop table available for rows absent from $op", !is.null(pop_g),
        paste0(length(a_op$missing), " target rows absent from $op pop and no $pop table"))
    sh <- merge(op_pop, pop_g, by = c("id", "outeq"))
    sh <- sh[abs(sh$ptime.x - sh$ptime.y) < TLF_TOL_T, , drop = FALSE]
    rel <- abs(sh$pred.x - sh$pred.y) / pmax(abs(sh$pred.x), 1e-9)
    chk("C2b $pop agrees with $op pop on shared rows", nrow(sh) > 0 && max(rel) < TLF_TOL_PRED,
        paste0(nrow(sh), " shared rows; max relative difference ", signif(max(c(rel, 0)), 3)))
    ap <- tlf_attach(tgt, pop_g, "pop_pred"); pop_src <- "$pop (icen median), validated against $op pop"
  }
  chk("C3 population prediction for every target row", !length(ap$missing),
      paste0(length(ap$missing), " missing; source ", pop_src))
  sh2 <- merge(op_post, post_g, by = c("id", "outeq"))
  sh2 <- sh2[abs(sh2$ptime.x - sh2$ptime.y) < TLF_TOL_T, , drop = FALSE]
  rel2 <- abs(sh2$pred.x - sh2$pred.y) / pmax(abs(sh2$pred.x), 1e-9)
  chk("C4 $post agrees with $op post on shared rows", nrow(sh2) > 0 && max(rel2) < TLF_TOL_PRED,
      paste0(nrow(sh2), " shared rows; max relative difference ", signif(max(c(rel2, 0)), 3)))
  e <- merge(ai$data, ap$data[c("id", "outeq", "obs_time", "pop_pred")], by = c("id", "outeq", "obs_time"))
  chk("C5 one scored row per target concentration", nrow(e) == nrow(tgt), paste0(nrow(e), " rows"))

  # Denominators (item 3): eligible -> censored -> no occasion-1 plasma -> scored
  den_one <- function(lab, ks) {
    a0 <- obs[obs$occasion %in% ks, , drop = FALSE]
    a1 <- a0[!is_uncens(a0$cens), , drop = FALSE]
    a2 <- a0[is_uncens(a0$cens) & !a0$id %in% cohort, , drop = FALSE]
    sc <- e[e$occasion %in% ks, , drop = FALSE]
    data.frame(occasion = lab, eligible_n = nrow(a0), eligible_patients = dplyr::n_distinct(a0$id),
               excluded_censored_n = nrow(a1), excluded_no_occ1_plasma_n = nrow(a2),
               excluded_no_occ1_plasma_patients = dplyr::n_distinct(a2$id),
               scored_n = nrow(sc), scored_patients = dplyr::n_distinct(sc$id))
  }
  den <- rbind(do.call(rbind, lapply(2:7, function(k) den_one(as.character(k), k))),
               den_one("4-7 pooled", 4:7), den_one("2-7 pooled", 2:7))
  utils::write.csv(den, file.path(out, "tlf_denominators.csv"), row.names = FALSE)
  print(den, row.names = FALSE)
  d47 <- den[den$occasion == "4-7 pooled", ]
  chk("C6 scored denominators reconcile (eligible = censored + no occasion-1 plasma + scored)",
      all(den$eligible_n == den$excluded_censored_n + den$excluded_no_occ1_plasma_n + den$scored_n),
      paste0("occasions 4-7: eligible ", d47$eligible_n, " (", d47$eligible_patients, " patients); excluded censored ",
             d47$excluded_censored_n, ", no occasion-1 plasma ", d47$excluded_no_occ1_plasma_n, " (",
             d47$excluded_no_occ1_plasma_patients, " patients); scored ", d47$scored_n, " (", d47$scored_patients, " patients)"))

  # ---- D. Population prediction: Run 1531 vs Run 1502, compared directly
  # Tables.R (ms_pop_pred) treats pred.type "pop" as prior-only and identical
  # across fits that share the prior. Tested here, not assumed.
  res2 <- PM_load(TLF_OCC2_POP_RUN, path = PATHS$runs)
  pp_prior <- as.data.frame(PM_load(TLF_PRIOR_RUN, path = PATHS$runs)$final$popPoints)
  pp_1531 <- as.data.frame(res$final$popPoints)
  pp_1502 <- as.data.frame(res2$final$popPoints)
  pcols <- setdiff(names(pp_prior), "prob")
  same_coord <- function(p) nrow(p) == nrow(pp_prior) &&
    isTRUE(all.equal(as.matrix(p[pcols]), as.matrix(pp_prior[pcols]), tolerance = 1e-6, check.attributes = FALSE))
  coord_ok <- same_coord(pp_1531) && same_coord(pp_1502)
  chk("D1 support-point coordinates: Runs 1531 and 1502 = Run 1500", coord_ok,
      paste0(nrow(pp_1531), " / ", nrow(pp_1502), " / ", nrow(pp_prior), " support points"))
  w <- data.frame(support_point = seq_len(nrow(pp_prior)), prob_1500 = pp_prior$prob,
                  prob_1502 = pp_1502$prob, prob_1531 = pp_1531$prob)
  utils::write.csv(w, file.path(out, "tlf_support_point_probabilities.csv"), row.names = FALSE)
  dprob <- max(abs(w$prob_1531 - w$prob_1502))
  chk("D2 support-point probabilities, Run 1531 vs Run 1502 (recorded)", TRUE,
      sprintf("max |difference| %.3g (1531 vs 1500: %.3g; 1502 vs 1500: %.3g)", dprob,
              max(abs(w$prob_1531 - w$prob_1500)), max(abs(w$prob_1502 - w$prob_1500))))
  # Inputs for shared patients: dosing, outeq, covariates (OUT/CENS differ by design)
  d1502 <- occasion_data(x, 2L)
  shared <- intersect(unique(as.numeric(d1502$id)), cohort)
  c_sh <- tlf_compare_data(regen[as.numeric(regen$id) %in% shared, ], d1502[as.numeric(d1502$id) %in% shared, ],
                           "Run 1531 data", "Run 1502 data", skip = c("out", "cens"))
  in_tabs[[length(in_tabs) + 1L]] <- c_sh$table
  chk("D3 shared patients: dosing, outeq and covariates identical in Runs 1531 and 1502 inputs", c_sh$ok,
      paste0(length(shared), " shared patients; ", c_sh$detail), hard = FALSE)
  st2 <- tryCatch(res2$data$standard_data, error = function(e) NULL)
  if (!is.null(st2)) {
    c_2 <- tlf_compare_data(d1502, st2, "regenerated occasion 2", "Run 1502 stored input")
    in_tabs[[length(in_tabs) + 1L]] <- c_2$table
    chk("D3b Run 1502 stored input = regenerated occasion-2 data", c_2$ok, c_2$detail, hard = FALSE)
  }
  # D4/D5 compare the two runs' population predictions at the SAME concentrations:
  # the occasion-2 targets (Run 1531: validated source, C2-C3; Run 1502: $op pop,
  # as Table 3). A verdict is given only when matched rows exist.
  e2 <- e %>% dplyr::filter(occasion == 2) %>% dplyr::mutate(cond_time = NA_real_)
  t3pop <- ms_pop_pred(e2 %>% dplyr::select(id, outeq, obs_time, out, cond_time), TLF_OCC2_POP_RUN)
  cmp <- merge(e2, t3pop[c("id", "outeq", "obs_time", "pop_pred")], by = c("id", "outeq", "obs_time"),
               suffixes = c("_1531", "_1502"))
  cmp$rel_diff_pct <- 100 * (cmp$pop_pred_1531 - cmp$pop_pred_1502) / cmp$pop_pred_1502
  n_cmp <- nrow(cmp)
  n_eq <- sum(abs(cmp$rel_diff_pct) < 100 * TLF_TOL_PRED)
  chk("D4 population predictions, Runs 1531 vs 1502, at the matched occasion-2 concentrations",
      n_cmp > 0 && n_eq == n_cmp,
      if (n_cmp) sprintf("%d matched rows; %d identical; median relative difference %.2f%% (range %.2f to %.2f%%)",
                         n_cmp, n_eq, stats::median(cmp$rel_diff_pct), min(cmp$rel_diff_pct), max(cmp$rel_diff_pct))
      else "0 matched rows", hard = FALSE)
  verdict <- if (!n_cmp) {
    "NO VERDICT: no matched rows between Runs 1531 and 1502."
  } else if (n_eq == n_cmp) {
    sprintf("Population predictions identical across Runs 1531 and 1502 at all %d matched rows.", n_cmp)
  } else if (!coord_ok) {
    "Population predictions differ and support-point coordinates differ between runs; see D1."
  } else if (!c_sh$ok) {
    "Population predictions differ and dosing/covariate inputs differ for shared patients; see tlf_input_comparison.csv."
  } else if (dprob > 1e-9) {
    sprintf(paste0("Population predictions differ at %d of %d matched rows. Coordinates identical (D1); dosing/covariates ",
                   "identical for shared patients (D3); support-point probabilities differ (max |difference| %.3g). This is ",
                   "consistent with Pmetrics' definition of pred.type 'pop' as the prediction from each run's own prior ",
                   "distribution. Not an error in either run; Table 3 is unchanged (F2-F4)."), n_cmp - n_eq, n_cmp, dprob)
  } else {
    "UNEXPLAINED: population predictions differ although coordinates, probabilities and inputs are identical."
  }
  chk("D5 verdict on the population comparator (evidence only)", n_cmp > 0 && !grepl("^UNEXPLAINED", verdict), verdict, hard = FALSE)
  pd <- e$pop_pred != e$ind_pred
  chk("D6 population and individual predictions differ (distinct quantities)", mean(pd) > 0.5,
      paste0(sum(pd), "/", nrow(e), " target rows differ"))
  utils::write.csv(do.call(rbind, in_tabs), file.path(out, "tlf_input_comparison.csv"), row.names = FALSE)

  # ---- E. Occasion-2 population comparator file (rows used in D4)
  utils::write.csv(merge(key_tab, cmp)[c("patient", "obs_time", "out", "ind_pred", "pop_pred_1531", "pop_pred_1502", "rel_diff_pct")],
                   file.path(out, "tlf_occ2_population_comparator.csv"), row.names = FALSE)
  chk("E1 occasion-2 comparator rows matched (Run 1502)", nrow(cmp) == nrow(e2), paste0(nrow(cmp), " rows"))

  # ---- F. Regression: Table 3 (occasion 1 -> 2) unchanged
  t3f <- file.path(TABLES_DIR, "Table_R5_sequential_forecast.csv")
  chk("F1 existing Table 3 CSV present", file.exists(t3f), t3f)
  t3 <- utils::read.csv(t3f, stringsAsFactors = FALSE)
  r_ind <- t3[grepl("occasion-2 plasma", t3$predicted, ignore.case = TRUE) & grepl("Individual", t3$prediction), ]
  r_pop <- t3[grepl("occasion-2 plasma", t3$predicted, ignore.case = TRUE) & grepl("Population", t3$prediction), ]
  m_ind <- ms_metrics(e2$id, ms_sr(e2$ind_pred, e2$out))
  m_pop <- ms_metrics(cmp$id, ms_sr(cmp$pop_pred_1502, cmp$out))
  near <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = TLF_TOL_TABLE))
  cols <- c("n", "subjects", "rMPE", "rMPE_lo", "rMPE_hi", "rMAPE", "rMAPE_lo", "rMAPE_hi")
  chk("F2 Table 3 occasion 1->2, individual row reproduced", nrow(r_ind) == 1 && near(unlist(r_ind[cols]), unlist(m_ind[cols])),
      sprintf("table rMPE %.2f rMAPE %.2f n %s; recomputed rMPE %.2f rMAPE %.2f n %d",
              r_ind$rMPE[1], r_ind$rMAPE[1], r_ind$n[1], m_ind$rMPE, m_ind$rMAPE, m_ind$n))
  chk("F3 Table 3 occasion 1->2, population row reproduced (Run 1502)", nrow(r_pop) == 1 && near(unlist(r_pop[cols]), unlist(m_pop[cols])),
      sprintf("table rMPE %.2f rMAPE %.2f; recomputed rMPE %.2f rMAPE %.2f", r_pop$rMPE[1], r_pop$rMAPE[1], m_pop$rMPE, m_pop$rMAPE))
  ve <- ms_errors("1500"); ve <- ve[ve$endpoint == "occ1_to_occ2", , drop = FALSE]
  vm <- merge(ve[c("id", "outeq", "obs_time", "pred")], e2[c("id", "outeq", "obs_time", "ind_pred")], by = c("id", "outeq", "obs_time"))
  chk("F4 individual predictions = valid_occasion_errors.csv (occ1_to_occ2)",
      nrow(vm) == nrow(ve) && nrow(vm) == nrow(e2) && max(abs(vm$pred - vm$ind_pred) / pmax(abs(vm$pred), 1e-9)) < TLF_TOL_PRED,
      paste0(nrow(vm), " rows matched of ", nrow(ve), " / ", nrow(e2)))

  # ---- G/H. Elapsed time and error summaries
  e <- e %>% dplyr::left_join(cond_last, by = "id") %>%
    dplyr::mutate(elapsed_h = obs_time - cond_last,
                  occ_group = dplyr::case_when(occasion == 2 ~ "Occasion 2", occasion == 3 ~ "Occasion 3", TRUE ~ "Occasions 4-7"),
                  sr_ind = ms_sr(ind_pred, out), sr_pop = ms_sr(pop_pred, out))
  chk("G1 elapsed time positive for every target", all(e$elapsed_h > 0), paste0("min ", signif(min(e$elapsed_h), 3), " h"))
  e <- merge(e, key_tab, by = "id")
  if (anyNA(e$patient)) fail("Patient label missing for a scored row.")
  rows <- list()
  for (g in c("Occasion 2", "Occasion 3", "Occasions 4-7")) {
    z <- e[e$occ_group == g, , drop = FALSE]
    rows[[length(rows) + 1L]] <- tlf_metric_row(z, g, "Population (Run 1531)", "pop_pred")
    rows[[length(rows) + 1L]] <- tlf_metric_row(z, g, "Individual (Run 1531)", "ind_pred")
  }
  z <- e[e$occasion == 2, , drop = FALSE]
  z$pop_1502 <- cmp$pop_pred_1502[match(paste(z$id, z$obs_time), paste(cmp$id, cmp$obs_time))]
  rows[[length(rows) + 1L]] <- tlf_metric_row(z, "Occasion 2", "Population (Run 1502; Table 3 comparator)", "pop_1502")
  for (k in 4:7) {
    z <- e[e$occasion == k, , drop = FALSE]
    if (!nrow(z)) next
    rows[[length(rows) + 1L]] <- tlf_metric_row(z, paste("Occasion", k), "Population (Run 1531)", "pop_pred", ci = FALSE)
    rows[[length(rows) + 1L]] <- tlf_metric_row(z, paste("Occasion", k), "Individual (Run 1531)", "ind_pred", ci = FALSE)
  }
  summ <- do.call(rbind, rows)
  el <- e %>% dplyr::group_by(group = occ_group) %>%
    dplyr::summarise(elapsed_h_median = stats::median(elapsed_h), elapsed_h_min = min(elapsed_h),
                     elapsed_h_max = max(elapsed_h), .groups = "drop")
  summ <- merge(summ, el, by = "group", all.x = TRUE)
  summ <- summ[order(match(sub("Occasions? ", "", summ$group), c("2", "3", "4-7", "4", "5", "6", "7")), summ$prediction), ]
  utils::write.csv(summ, file.path(out, "tlf_summary.csv"), row.names = FALSE, na = "")
  say("\nSummary (sr_e %; CI subject-cluster bootstrap):"); print(summ, row.names = FALSE, digits = 3)

  diag <- e[order(e$patient, e$obs_time), c("patient", "occasion", "occ_group", "n_cond", "cond_last", "obs_time",
                                             "elapsed_h", "out", "pop_pred", "ind_pred", "sr_pop", "sr_ind")]
  utils::write.csv(diag, file.path(out, "tlf_diagnostic_rows.csv"), row.names = FALSE)
  utils::write.csv(key_tab, file.path(out, "PRIVATE_patient_key.csv"), row.names = FALSE)

  # ---- I. Figure: error vs elapsed time (points only; no trajectories)
  long <- rbind(data.frame(diag[c("patient", "occ_group", "elapsed_h")], prediction = "Population", sr = diag$sr_pop),
                data.frame(diag[c("patient", "occ_group", "elapsed_h")], prediction = "Individual", sr = diag$sr_ind))
  long$prediction <- factor(long$prediction, c("Population", "Individual"))
  p <- ggplot2::ggplot(long, ggplot2::aes(elapsed_h / 24, sr)) +
    ggplot2::annotate("rect", xmin = -Inf, xmax = Inf, ymin = -30, ymax = 30, alpha = 0.08) +
    ggplot2::annotate("rect", xmin = -Inf, xmax = Inf, ymin = -20, ymax = 20, alpha = 0.12) +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.3) +
    ggplot2::geom_point(ggplot2::aes(colour = patient, shape = occ_group), size = 2.2, alpha = 0.85) +
    ggplot2::facet_wrap(~prediction, nrow = 1) +
    ggplot2::scale_shape_manual(values = c(16, 17, 15), name = "Predicted occasion") +
    ggplot2::labs(x = "Days since last occasion-1 plasma concentration used for conditioning",
                  y = "Relative prediction error (%)", colour = "Patient") +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::guides(colour = ggplot2::guide_legend(ncol = 2, override.aes = list(size = 2)))
  stem <- file.path(out, "Figure_S_long_forecast_elapsed")
  ggplot2::ggsave(paste0(stem, ".svg"), p, width = 11, height = 4.8, bg = "white")
  ggplot2::ggsave(paste0(stem, ".tiff"), p, width = 11, height = 4.8, units = "in", dpi = 600, compression = "lzw", bg = "white")

  utils::write.csv(do.call(rbind, audit), file.path(out, "tlf_audit_checks.csv"), row.names = FALSE)
  writeLines(c(paste("LongForecast.R", TLF_VERSION), paste("R", getRversion()),
               paste("Pmetrics", as.character(utils::packageVersion("Pmetrics"))),
               paste("Population source:", pop_src), paste("Run:", format(Sys.time()))),
             file.path(out, "tlf_provenance.txt"))
  say("\nWritten to ", out)
  invisible(e)
}

if (sys.nframe() == 0L) run_long_forecast(tlf_args())
