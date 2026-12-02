# =============================================================================
# MEM_mmopt_public :: Manuscript outputs (promotion + provenance)
# R 4.6.1 / Pmetrics 3.2.6
# VERSION 1.1.0
#
# Rebuilds every table and figure used in the paper from existing results
# (read-only: no fitting, MMopt or simulation; the noise-floor table draws
# random noise in R only), then copies them under fixed paper names into
# Pmetrics/generated/manuscript/ and writes MANIFEST.csv: paper item, file,
# the source files it was built from (with their dates), builder, versions,
# build time. Only Pmetrics/generated/manuscript/ is cleared and rewritten.
#
# CLI (from repo root):
#   Rscript --vanilla Pmetrics/Rscript/Manuscript.R build   # rebuild + promote
#   Rscript --vanilla Pmetrics/Rscript/Manuscript.R list    # show MANIFEST.csv
#   Rscript --vanilla Pmetrics/Rscript/Manuscript.R audit   # read-only provenance/freshness audit
# =============================================================================

source("Pmetrics/Rscript/Figures.R")   # sources Tables.R, Valid.R, Analysis.R; computes nothing

MANUSCRIPT_VERSION <- "1.1.0"
MS_DIR <- file.path(PATHS$generated, "manuscript")
G <- PATHS$generated
R <- PATHS$runs
V15 <- file.path(G, "validation_opt_run1500_15")
# Figure S2 is built by LongForecast.R (`bash mem.sh long-forecast run --overwrite`).
# Numbering (investigator, 2026-11-10): Figure 1 = error vs time, Figure 2 =
# inside/outside residuals, Figure 3 = global MMopt (3-h EI), Figure 4 = stingray;
# Figure S1 = global MMopt severe dosing; Figures S2/S3 = former S3/S4.
LONG <- file.path(G, "long_forecast")

# item, paper name, built file(s) (without extension for figures), builder, sources
MS_ITEMS <- list(
  list(item = "Table 1", name = "Table_1_cohort.csv", built = file.path(G, "tables", "Table_R1_cohort.csv"),
       builder = "Tables.R build_cohort_table", sources = c(file.path(R, "1500"), file.path(R, "1501"), file.path(V15, "valid_occasion_errors.csv"))),
  list(item = "Table 2", name = "Table_2_occasions.csv", built = file.path(G, "tables", "Table_R4_occasion_errors.csv"),
       builder = "Tables.R build_occasion_table", sources = c(file.path(R, c("1501", "1502", "1503")), file.path(V15, "valid_occasion_errors.csv"))),
  list(item = "Table 3", name = "Table_3_forecast.csv", built = file.path(G, "tables", "Table_R5_sequential_forecast.csv"),
       builder = "Tables.R build_forecast_table", sources = c(file.path(R, c("1501", "1502", "1521", "1522", "1531")), file.path(V15, "valid_occasion_errors.csv"))),
  list(item = "Table 4", name = "Table_4_inside_outside.csv", built = file.path(G, "tables", "Table_R6_inside_outside.csv"),
       builder = "Tables.R build_inside_table", sources = file.path(V15, c("valid_occasion_error_tests.csv", "valid_occasion_error_summary.csv", "valid_observed_timing.csv", "valid_subject_mmopt.csv"))),
  list(item = "Figure 1", name = "Figure_1_error_bands", built = file.path(G, "figures", "Figure_R6_error_bands_run1500"),
       builder = "Figures.R build_error_band_figure", sources = file.path(V15, c("valid_occasion_errors.csv", "valid_observed_timing.csv", "valid_subject_mmopt.csv"))),
  list(item = "Figure 2", name = "Figure_2_inside_outside_residuals", built = file.path(G, "figures", "Figure_R6_residual_violin_run1500"),
       builder = "Figures.R build_residual_violin_figure", sources = file.path(V15, c("valid_occasion_errors.csv", "valid_observed_timing.csv", "valid_subject_mmopt.csv"))),
  list(item = "Figure 2 tests", name = "Figure_2_residual_tests.csv", built = file.path(G, "tables", "Table_R6_residual_tests.csv"),
       builder = "Figures.R build_residual_violin_figure", sources = file.path(V15, c("valid_occasion_errors.csv", "valid_observed_timing.csv", "valid_subject_mmopt.csv"))),
  list(item = "Figure 3", name = "Figure_3_mmopt", built = file.path(G, "figures", "Figure_mmopt_scan_run1500"),
       builder = "Figures.R build_mmopt_scan_figure", sources = file.path(G, "mmopt", "mmopt_scan_run1500.csv")),
  list(item = "Figure 4", name = "Figure_4_stingray", built = file.path(G, "figures", "Figure_stingray_run15"),
       builder = "Figures.R build_stingray_figures", sources = c(file.path(G, "simulation", "run15"), file.path(R, c("1500", "1501", "1502", "1503")))),
  # Supplementary table order as in the manuscript (investigator, 2026-11-11): S1 noise floor, S2 models.
  list(item = "Table S1", name = "Table_S1_noise_floor.csv", built = file.path(G, "tables", "Table_S_noise_floor.csv"),
       builder = "Tables.R build_noise_table", sources = c(file.path(V15, "valid_occasion_errors.csv"), file.path(R, "1500", "outputs", "cycles.csv"))),
  list(item = "Table S2", name = "Table_S2_sensitivity.csv", built = file.path(G, "tables", "Table_S_sensitivity_models.csv"),
       builder = "Tables.R build_sensitivity_model_table",
       sources = c(file.path(R, c("1500", "21", "23", "25")), file.path(G, c("validation_opt_run1500_15", "validation_opt_run21_22", "validation_opt_run23_24", "validation_opt_run25_26"), "valid_occasion_errors.csv"))),
  # Table S3 sources: every conditioning fit (Runs 16001-16006; J = 6 from `random-forecast check`), the
  # population comparators, the scored pairs and the validation data. Its table3_* reference columns are
  # copied from Table 3, which every build regenerates, so Table 3 is not listed (it would always look newer).
  list(item = "Table S3", name = "Table_S3_random_forecast.csv", built = file.path(G, "tables", "Table_S3_random_forecast.csv"),
       builder = "RandomForecast.R rf_summarize",
       sources = c(file.path(R, as.character(16001:16006)), file.path(R, c("1501", "1502")),
                   file.path(G, "random_forecast", "PRIVATE_all_pairs.csv"), file.path(PATHS$src, "MEM_VALID.csv"))),
  list(item = "Figure S1", name = "Figure_S1_mmopt_severe", built = file.path(G, "figures", "Figure_S_mmopt_scan_run1500_severe"),
       builder = "Figures.R build_mmopt_scan_figure", sources = file.path(G, "mmopt", "mmopt_scan_run1500.csv")),
  list(item = "Figure S2", name = "Figure_S2_longitudinal_forecast", built = file.path(LONG, "Figure_S_long_forecast_elapsed"),
       builder = "LongForecast.R run_long_forecast",
       sources = c(file.path(R, c("1531", "1502", "1500")), file.path(G, "validation_analysis", "occasions", "MEM_VALID_occasion1_plasma_pall.csv"),
                   file.path(PATHS$src, "MEM_VALID.csv"), file.path(V15, "valid_occasion_errors.csv"))),
  list(item = "Figure S3", name = "Figure_S3_stingray_sensitivity", built = file.path(G, "figures", "Figure_S_stingray_sensitivity"),
       builder = "Figures.R build_stingray_figures",
       sources = c(file.path(G, "simulation", c("run21", "run23", "run25")), file.path(R, c("21", "23", "25", "2201", "2202", "2203", "2401", "2402", "2403", "2601", "2602", "2603"))))
)

ms_source_stamp <- function(p) {
  if (!file.exists(p)) return(paste0(p, " [MISSING]"))
  if (dir.exists(p)) {
    f <- list.files(p, recursive = TRUE, full.names = TRUE)
    t <- if (length(f)) max(file.mtime(f)) else file.mtime(p)
  } else t <- file.mtime(p)
  paste0(p, " [", format(t, "%Y-%m-%d %H:%M"), "]")
}

# ---- Provenance audit (read-only). Per item: built file present; built time vs the newest
# source (a source newer than the built file = stale); missing sources; promoted copy vs the
# checksum recorded in MANIFEST.csv at the last build (differs = edited after promotion).
ms_paths <- function(it) list(src = if (grepl("\\.csv$", it$built)) it$built else paste0(it$built, c(".tiff", ".svg")),
                              dst = if (grepl("\\.csv$", it$name)) it$name else paste0(it$name, c(".tiff", ".svg")))
ms_newest <- function(p) {
  if (!file.exists(p)) return(NA_real_)
  if (dir.exists(p)) { f <- list.files(p, recursive = TRUE, full.names = TRUE); if (length(f)) return(as.numeric(max(file.mtime(f)))) }
  as.numeric(file.mtime(p))
}
ms_md5 <- function(f) paste(unname(tools::md5sum(f)), collapse = ";")
ms_fmt <- function(t) format(as.POSIXct(t, origin = "1970-01-01"), "%Y-%m-%d %H:%M")
ms_audit <- function() {
  old <- file.path(MS_DIR, "MANIFEST.csv")
  old <- if (file.exists(old)) utils::read.csv(old, stringsAsFactors = FALSE) else NULL
  do.call(rbind, lapply(MS_ITEMS, function(it) {
    p <- ms_paths(it); have <- all(file.exists(p$src))
    bt <- if (have) min(as.numeric(file.mtime(p$src))) else NA_real_
    nt <- vapply(it$sources, ms_newest, 0)
    stale <- have && any(!is.na(nt)) && max(nt, na.rm = TRUE) > bt + 60
    prom <- file.path(MS_DIR, p$dst)
    rec <- if (!is.null(old) && "md5" %in% names(old)) old$md5[old$item == it$item] else character()
    edited <- if (length(rec) == 1L && all(file.exists(prom))) ms_md5(prom) != rec else NA
    data.frame(item = it$item, file = paste(p$dst, collapse = "; "), builder = it$builder, built_file = have,
               built_at = if (have) ms_fmt(bt) else NA_character_,
               newest_source = if (any(!is.na(nt))) paste0(it$sources[which.max(nt)], " [", ms_fmt(max(nt, na.rm = TRUE)), "]") else NA_character_,
               missing_sources = paste(it$sources[is.na(nt)], collapse = "; "),
               current = if (!have) "NO: built file missing" else if (stale) "NO: a source is newer than the built file" else "yes",
               promoted_copy_edited = edited, stringsAsFactors = FALSE)
  }))
}
audit_manuscript <- function() {
  a <- ms_audit()
  print(a[c("item", "built_at", "current", "promoted_copy_edited")], row.names = FALSE)
  for (i in which(a$current != "yes")) cat("  ", a$item[i], ": ", a$current[i], " (newest source ", a$newest_source[i], ")\n", sep = "")
  for (i in which(nzchar(a$missing_sources))) cat("  ", a$item[i], ": missing sources ", a$missing_sources[i], "\n", sep = "")
  for (i in which(a$promoted_copy_edited %in% TRUE)) cat("  ", a$item[i], ": promoted copy differs from the last build (edited?)\n", sep = "")
  if (all(is.na(a$promoted_copy_edited))) cat("  (MANIFEST.csv has no checksums yet; edit detection starts after the next build)\n")
  invisible(a)
}

build_manuscript <- function(force = FALSE) {
  t0 <- Sys.time() - 1
  # Never clear the folder over files edited after promotion (checksums from the last MANIFEST).
  pre <- ms_audit(); ed <- pre$item[pre$promoted_copy_edited %in% TRUE]
  if (length(ed) && !force) stop("Promoted file(s) edited since the last build: ", paste(ed, collapse = ", "),
                                 ". Copy them elsewhere, then rerun with `manuscript build --force`.", call. = FALSE)

  assert_valid_packages()     # loads Pmetrics etc., as the Tables.R CLI does
  assert_figure_packages()
  cat("== Tables\n")
  build_cohort_table(); build_occasion_table(); build_forecast_table(); build_inside_table()
  build_sensitivity_model_table(); build_noise_table()
  cat("\n== Figures\n")
  build_mmopt_scan_figure(); build_stingray_figures(); build_optima_figures()   # optima: Figures 1 and 2

  # Check every item before clearing the output folder, so a missing input
  # never leaves a half-built manuscript folder.
  for (it in MS_ITEMS) {
    src <- if (grepl("\\.csv$", it$built)) it$built else paste0(it$built, c(".tiff", ".svg"))
    ok <- file.exists(src)
    if (!all(ok)) {
      hint <- if (it$item == "Figure S2") " Build it with `bash mem.sh long-forecast run --overwrite`." else
        if (it$item == "Table S3") " Build it with `bash mem.sh random-forecast fit` (C) then `bash mem.sh random-forecast summarize`." else
        if (it$item == "Figure S3") " Needs SIM outputs: `bash mem.sh sim run --run=N --overwrite` for N = 21, 23, 25." else ""
      stop(it$item, ": built file missing: ", paste(src[!ok], collapse = ", "), ".", hint, call. = FALSE)
    }
    # Figure S3 is rebuilt above only when the Run 21/23/25 SIM outputs are current;
    # an older file left in figures/ must not be promoted.
    if (it$item == "Figure S3" && any(file.mtime(src) < t0)) {
      stop("Figure S3: ", paste(src, collapse = ", "), " was not rebuilt in this build (SIM outputs for Runs 21/23/25 ",
           "missing or outdated). Refresh with `bash mem.sh sim run --run=N --overwrite`.", call. = FALSE)
    }
  }
  au <- ms_audit()                                   # freshness of every item, before promotion
  if (dir.exists(MS_DIR)) unlink(file.path(MS_DIR, "*"))
  dir.create(MS_DIR, recursive = TRUE, showWarnings = FALSE)
  rows <- list()
  for (it in MS_ITEMS) {
    src <- if (grepl("\\.csv$", it$built)) it$built else paste0(it$built, c(".tiff", ".svg"))
    dst <- if (grepl("\\.csv$", it$name)) it$name else paste0(it$name, c(".tiff", ".svg"))
    file.copy(src, file.path(MS_DIR, dst), overwrite = TRUE)
    rows[[length(rows) + 1L]] <- data.frame(
      item = it$item, file = paste(dst, collapse = "; "), built_from = paste(src, collapse = "; "),
      sources = paste(vapply(it$sources, ms_source_stamp, ""), collapse = "; "),
      builder = it$builder, built_at = format(Sys.time(), "%Y-%m-%d %H:%M"),
      built_file_time = au$built_at[au$item == it$item], newest_source = au$newest_source[au$item == it$item],
      current = au$current[au$item == it$item], md5 = ms_md5(file.path(MS_DIR, dst)),
      versions = sprintf("Tables %s; Figures %s; Manuscript %s; R %s; Pmetrics %s", TABLES_VERSION, FIGURES_VERSION,
                         MANUSCRIPT_VERSION, getRversion(), as.character(utils::packageVersion("Pmetrics"))),
      stringsAsFactors = FALSE)
  }
  man <- do.call(rbind, rows)
  utils::write.csv(man, file.path(MS_DIR, "MANIFEST.csv"), row.names = FALSE)
  cat("\n== Promoted to ", MS_DIR, "\n", sep = "")
  print(man[c("item", "file")], row.names = FALSE)
  miss <- grepl("\\[MISSING\\]", man$sources)
  if (any(miss)) cat("\nWARNING: missing source paths in MANIFEST for: ", paste(man$item[miss], collapse = ", "), "\n", sep = "")
  st <- man$current != "yes"
  if (any(st)) cat("WARNING: not current (a source is newer than the built file): ", paste(man$item[st], collapse = ", "),
                   "\n  rebuild those items with their builder (MANIFEST.csv: builder, newest_source)\n", sep = "")
  invisible(man)
}

manuscript_cli <- function(args = commandArgs(trailingOnly = TRUE)) {
  cmd <- if (length(args)) tolower(args[[1L]]) else "build"
  if (cmd == "build") build_manuscript(force = "--force" %in% args)
  else if (cmd == "audit") audit_manuscript()
  else if (cmd == "list") {
    f <- file.path(MS_DIR, "MANIFEST.csv")
    if (!file.exists(f)) stop("No MANIFEST.csv; run `manuscript build`.", call. = FALSE)
    print(utils::read.csv(f, stringsAsFactors = FALSE)[c("item", "file", "built_at")], row.names = FALSE)
  }
  else stop("Usage: Manuscript.R [build [--force] | audit | list]", call. = FALSE)
}

if (sys.nframe() == 0L) manuscript_cli()
