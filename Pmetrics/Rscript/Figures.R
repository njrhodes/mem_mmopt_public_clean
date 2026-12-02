# =============================================================================
# MEM_mmopt_public :: Figures (single entry point for figures)
# VERSION 1.0.0
#
# Reads generated results only; never fits, optimizes or simulates.
#   mmopt      : optimal sampling times by CrCl, per population run (1500/21/23/25)
#   optima     : Run 1500 holdout: error vs time after dose with +/-20/30% bands (Figure 1);
#                in-sample residuals inside vs outside an individual optimal time (Figure 2)
#   mmopt-scan : Run 1500 optimal times across each CrCl band (MMopt.R scan),
#                standard (Figure 3) and severe (Figure S1); rows = CrCl band; 3-h extended
#                infusion only (continuous-infusion designs stay in the scan file, reported in text)
#   sensitivity: sample times, Run 1500 vs Runs 21 / 23 / 25
#   validation : Run 22 Bayesian fit diagnostics (built by Valid.R)
# Output: Pmetrics/generated/figures/*.svg + *.tiff (600 dpi, LZW)
#   stingray   : population predictive check by occasion (SIM.R outputs), FEP-script
#                style; Run 15 main (1 x 4), Runs 21/23/25 supplement (3 x 4)
#
# CLI: Rscript --vanilla Pmetrics/Rscript/Figures.R [all | mmopt | mmopt-scan | optima | sensitivity | validation | stingray]
# =============================================================================

source("Pmetrics/Rscript/Tables.R")  # stingray_panel_data(); sources Valid.R; computes nothing

FIGURES_VERSION <- "1.5.1"
FIGURES_DIR <- file.path(PATHS$generated, "figures")
FIG_MMOPT_PATTERN <- file.path(PATHS$generated, "mmopt", "mmopt_global_run%d.csv")
FIG_POP_RUNS <- c(1500L, 21L, 23L, 25L)   # 1500 = published Run 15 model (primary)
FIG_MMOPT_MAIN <- 1500L
FIG_WINDOW <- c(8, 24)

assert_figure_packages <- function() {
  load_packages()
  needed <- c("ggplot2", "scales")
  missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing packages: ", paste(missing, collapse = ", "), call. = FALSE)
  invisible(TRUE)
}

save_fig <- function(p, stem, width, height) {
  dir.create(FIGURES_DIR, recursive = TRUE, showWarnings = FALSE)
  svg <- file.path(FIGURES_DIR, paste0(stem, ".svg"))
  tif <- file.path(FIGURES_DIR, paste0(stem, ".tiff"))
  ggplot2::ggsave(svg, p, width = width, height = height, bg = "white")
  ggplot2::ggsave(tif, p, width = width, height = height, units = "in", dpi = 600,
                  compression = "lzw", bg = "white")
  cat("  saved ", svg, "\n  saved ", tif, "\n", sep = "")
}

mmopt_long <- function(x) {
  s1 <- data.frame(x[, c("crcl", "intensity", "strategy", "compartment", "nsamp")],
                   sample = 1L, time = x$sample1)
  two <- x[x$nsamp == 2, ]
  s2 <- data.frame(two[, c("crcl", "intensity", "strategy", "compartment", "nsamp")],
                   sample = 2L, time = two$sample2)
  d <- rbind(s1, s2)
  d$design <- factor(paste0(d$nsamp, "-sample"), levels = c("1-sample", "2-sample"))
  d$compartment <- factor(d$compartment, levels = c("plasma", "ELF"), labels = c("Plasma", "ELF"))
  d$crcl_f <- factor(d$crcl, levels = sort(unique(d$crcl)))
  d$intensity <- factor(d$intensity, levels = c("standard", "severe"))
  d$strategy <- factor(d$strategy, levels = c("EI", "CI"),
                       labels = c("3-h extended infusion", "Continuous infusion"))
  d
}

mmopt_plot <- function(x, title) {
  d <- mmopt_long(x)
  dodge <- ggplot2::position_dodge(width = 0.6)
  ggplot2::ggplot(d, ggplot2::aes(x = crcl_f, y = time, colour = strategy, shape = intensity,
                                  group = interaction(strategy, intensity))) +
    ggplot2::geom_hline(yintercept = FIG_WINDOW, linetype = "dotted", colour = "grey55") +
    ggplot2::geom_point(position = dodge, size = 2.8, stroke = 1) +
    ggplot2::facet_grid(compartment ~ design) +
    ggplot2::scale_y_continuous(limits = c(FIG_WINDOW[1] - 1, FIG_WINDOW[2] + 1),
                                breaks = seq(FIG_WINDOW[1], FIG_WINDOW[2], by = 4)) +
    ggplot2::scale_shape_manual(values = c(standard = 16, severe = 17), name = "NMH intensity") +
    ggplot2::scale_colour_manual(values = c("3-h extended infusion" = "indianred3",
                                            "Continuous infusion" = "dodgerblue3"), name = NULL) +
    ggplot2::labs(title = title, x = "CrCl (mL/min)",
                  y = "Optimal sample time (h after start of therapy)",
                  subtitle = "Sampling window 8-24 h (dotted)") +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold"))
}

build_mmopt_figures <- function() {
  assert_figure_packages()
  any_done <- FALSE
  for (run in FIG_POP_RUNS) {
    f <- sprintf(FIG_MMOPT_PATTERN, run)
    if (!file.exists(f)) { cat("  Run ", run, " MMopt results absent; skipped.\n", sep = ""); next }
    x <- utils::read.csv(f, stringsAsFactors = FALSE)
    save_fig(mmopt_plot(x, paste0("Run ", run, ": MM-optimal sampling times (NPAG prior-weighted)")),
             sprintf("Figure_mmopt_run%d", run), width = 9, height = 7)
    any_done <- TRUE
  }
  if (!any_done) stop("No MMopt results; run MMopt.R global first.", call. = FALSE)
  invisible(TRUE)
}

build_sensitivity_figure <- function() {
  assert_figure_packages()
  runs <- FIG_POP_RUNS[file.exists(sprintf(FIG_MMOPT_PATTERN, FIG_POP_RUNS))]
  if (!FIG_MMOPT_MAIN %in% runs || length(runs) < 2L) {
    stop("Need Run ", FIG_MMOPT_MAIN, " and at least one sensitivity run's MMopt results.", call. = FALSE)
  }
  d <- do.call(rbind, lapply(runs, function(r) {
    z <- mmopt_long(utils::read.csv(sprintf(FIG_MMOPT_PATTERN, r), stringsAsFactors = FALSE))
    z$model <- paste0("Run ", r)
    z
  }))
  d$panel <- interaction(d$design, paste0("sample ", d$sample), sep = ", ")
  p <- ggplot2::ggplot(d, ggplot2::aes(x = crcl_f, y = time, colour = model, shape = model)) +
    ggplot2::geom_hline(yintercept = FIG_WINDOW, linetype = "dotted", colour = "grey55") +
    ggplot2::geom_point(position = ggplot2::position_dodge(width = 0.6), size = 2.4) +
    ggplot2::facet_grid(compartment ~ panel + strategy + intensity) +
    ggplot2::scale_y_continuous(limits = c(FIG_WINDOW[1] - 1, FIG_WINDOW[2] + 1)) +
    ggplot2::labs(title = "Model sensitivity of MM-optimal sampling times",
                  x = "CrCl (mL/min)", y = "Optimal sample time (h)", colour = NULL, shape = NULL) +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank())
  save_fig(p, "Figure_mmopt_sensitivity", width = 16, height = 6)
  invisible(p)
}

# Global MMopt across CrCl bands (investigator, 2026-11-05), in the style of the
# Valadez cefepime MMopt figure (density-scaled histogram + density overlay).
# Source: MMopt.R scan (one single-subject PM_opt per integer CrCl). One figure
# per dosing intensity: standard (main) and severe (supplement).
# Rows: CrCl band; columns: plasma / ELF, 3-h extended infusion only
# (investigator, 2026-11-10: CI designs reported in the Results, not drawn); colour:
# 1- vs 2-sample design (both times of a 2-sample design counted). Histogram:
# 0.25 h bins on the density scale, translucent with thin black outline.
# Overlay: kernel density of the same times (fixed 0.5 h bandwidth, drawn only
# inside the 8-24 h search window), scaled so its peak sits 5% above the
# tallest bar of that design in that panel. x: h since the start of the
# loading dose (window 8-24 h; 0-8 h shaded, not searched). Dotted: EI
# maintenance dose starts.
FIG_SCAN_FILE <- file.path(PATHS$generated, "mmopt", "mmopt_scan_run1500.csv")
FIG_SCAN_N <- 1776L
FIG_SCAN_BIN_H <- 0.25
FIG_SCAN_BW_H <- 0.5      # fixed kernel bandwidth; the default collapses to a huge bandwidth when all times are equal
FIG_SCAN_BANDS <- c(">50" = "CrCl >50 mL/min (51-120)", "31-50" = "CrCl 31-50 mL/min",
                    "10-30" = "CrCl 10-30 mL/min")
FIG_SCAN_COLS <- c("1-sample" = "indianred3", "2-sample" = "dodgerblue")

mmopt_scan_plot <- function(x, intensity) {
  x <- x[x$intensity == intensity & x$strategy == "EI", , drop = FALSE]   # continuous infusion not drawn
  keep <- c("nmh_band", "strategy", "compartment", "nsamp")
  long <- rbind(data.frame(x[, keep], time = x$sample1),
                data.frame(x[x$nsamp == 2, keep], time = x$sample2[x$nsamp == 2]))
  if (any(!is.finite(long$time))) stop("Non-finite optimal time in scan file.", call. = FALSE)
  panel_levels <- c("Plasma", "ELF")
  cmt_lab <- function(cm) factor(ifelse(cm == "plasma", "Plasma", "ELF"), levels = panel_levels)
  tag <- function(d) {
    d$band <- factor(FIG_SCAN_BANDS[d$nmh_band], levels = FIG_SCAN_BANDS)
    d$panel <- cmt_lab(d$compartment)
    d$design <- factor(paste0(d$nsamp, "-sample"), levels = names(FIG_SCAN_COLS))
    d
  }
  breaks <- seq(0, 24.5, by = FIG_SCAN_BIN_H)
  grp <- split(long, interaction(long[keep], drop = TRUE))
  hist <- do.call(rbind, lapply(grp, function(d) {
    h <- graphics::hist(d$time, breaks = breaks, right = FALSE, include.lowest = TRUE, plot = FALSE)
    data.frame(d[1, keep], mid = h$mids, dens = h$density, row.names = NULL)
  }))
  dens <- do.call(rbind, lapply(grp, function(d) {
    h <- graphics::hist(d$time, breaks = breaks, right = FALSE, include.lowest = TRUE, plot = FALSE)
    k <- stats::density(d$time, bw = FIG_SCAN_BW_H, from = FIG_WINDOW[1], to = FIG_WINDOW[2], n = 512)
    data.frame(d[1, keep], time = k$x, y = k$y / max(k$y) * max(h$density) * 1.05, row.names = NULL)
  }))
  hist <- tag(hist[hist$dens > 0, , drop = FALSE]); dens <- tag(dens)
  taus <- unique(x[x$strategy == "EI", c("nmh_band", "regimen")])
  taus$tau <- as.numeric(sub(".*q([0-9.]+)h.*", "\\1", taus$regimen))
  taus <- unique(taus[c("nmh_band", "tau")])
  vl <- do.call(rbind, lapply(seq_len(nrow(taus)), function(i) {
    st <- 0.5 + taus$tau[i] * (0:10); st <- st[st > 0 & st < 24]
    expand.grid(nmh_band = taus$nmh_band[i], t = st, compartment = c("plasma", "ELF"), stringsAsFactors = FALSE)
  }))
  vl$band <- factor(FIG_SCAN_BANDS[vl$nmh_band], levels = FIG_SCAN_BANDS)
  vl$panel <- cmt_lab(vl$compartment)
  ggplot2::ggplot() +
    ggplot2::annotate("rect", xmin = 0, xmax = FIG_WINDOW[1], ymin = -Inf, ymax = Inf, fill = "grey90") +
    ggplot2::geom_vline(data = vl, ggplot2::aes(xintercept = t), linetype = "dotted", colour = "grey40") +
    ggplot2::geom_col(data = hist, ggplot2::aes(x = mid, y = dens, fill = design), width = FIG_SCAN_BIN_H,
                      position = "identity", alpha = 0.5, colour = "black", linewidth = 0.25) +
    ggplot2::geom_area(data = dens, ggplot2::aes(x = time, y = y, fill = design, colour = design),
                       position = "identity", alpha = 0.2, linewidth = 0.3) +
    ggplot2::facet_grid(band ~ panel, scales = "free_y") +
    ggplot2::scale_fill_manual(values = FIG_SCAN_COLS, name = NULL) +
    ggplot2::scale_colour_manual(values = FIG_SCAN_COLS, name = NULL) +
    ggplot2::scale_x_continuous(limits = c(0, 24.5), breaks = seq(0, 24, by = 4), expand = c(0, 0)) +
    ggplot2::labs(x = "Time since start of the loading dose (h)", y = "Density",
                  caption = wrap_caption(paste0("Run 1500, ", intensity, " dosing, 3-h extended infusion; one MMopt design per integer CrCl in each band. ",
                                   "Histogram 0.25 h bins (density scale); overlay: kernel density (bandwidth 0.5 h). ",
                                   "Grey: not searched (window 8-24 h). Dotted: EI maintenance dose starts."), 110)) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold"))
}

build_mmopt_scan_figure <- function() {
  assert_figure_packages()
  if (!file.exists(FIG_SCAN_FILE)) stop("Missing ", FIG_SCAN_FILE, "; run `bash mem.sh mmopt scan --run=1500`.", call. = FALSE)
  x <- utils::read.csv(FIG_SCAN_FILE, stringsAsFactors = FALSE)
  if (nrow(x) != FIG_SCAN_N) stop(FIG_SCAN_FILE, ": ", nrow(x), " designs; expected ", FIG_SCAN_N, call. = FALSE)
  save_fig(mmopt_scan_plot(x, "standard"), "Figure_mmopt_scan_run1500", width = 9, height = 8)
  save_fig(mmopt_scan_plot(x, "severe"), "Figure_S_mmopt_scan_run1500_severe", width = 9, height = 8)
  invisible(TRUE)
}

# Results 6 figures (Run 1500, pair 1500-15; investigator, 2026-11-05).
# Sources (validation_opt_run1500_15): valid_observed_timing.csv, valid_subject_mmopt.csv,
# valid_occasion_errors.csv. x = actual hours since the start of the preceding
# administered dose (timing TAD = obs_time - cycle_dose_start; optima opt_tad =
# opt_time - cycle_dose_start, the same dose). Not wrapped onto the dosing
# interval (investigator, 2026-11-10): late or held next doses keep their real
# elapsed time.
#   Figure 1 (main)  : in-sample individual error sr_e vs time after dose, plasma | ELF;
#                      colour = timing group (Valid_opt.R): inside (plasma <= 0.5 h,
#                      ELF <= 2 h of the cycle's nearest optimum) / between (plasma
#                      0.5-2 h) / outside (> 2 h from every optimum);
#                      shaded +/-20% and +/-30% bands (sr_e scale). Per-panel label:
#                      n and % of samples within +/-20% / +/-30%, inside vs outside.
#                      Band shares also written to tables/Table_R6_error_bands.csv.
#   Figure 2 (main)  : in-sample Bayesian residuals (observed - predicted, mg/L),
#                      inside vs outside, violin + box as in the cefepime MMopt TDM
#                      Figure 5: A plasma (within +/-0.5 h vs > 2 h), B ELF (within
#                      +/-2 h vs > 2 h); Welch t and F tests -> Table_R6_residual_tests.csv.
#                      Plasma between samples not shown. Forecast errors: Table 4.
#   build_optima_time_figure (observed vs all optimal times) is kept for
#   reference but is no longer a manuscript item or part of `optima`.
FIG_R6_DIR <- file.path(PATHS$generated, "validation_opt_run1500_15")
FIG_R6_BANDS <- c(20, 30)
FIG_R6_GROUP_COLS <- c("Inside (plasma ±0.5 h; ELF ±2 h of an optimal time)" = "dodgerblue",
                       "Between (plasma 0.5-2 h)" = "grey65", "Outside (>2 h from every optimal time)" = "indianred3")
# grp_timing written by Valid_opt.R (GROUP_OPT / GROUP_MID / GROUP_NONOPT) -> legend label
FIG_R6_GROUP_MAP <- stats::setNames(names(FIG_R6_GROUP_COLS), c("Inside", "Between", "Outside"))
r6_group <- function(g) {
  bad <- setdiff(unique(g), names(FIG_R6_GROUP_MAP))
  if (length(bad)) stop("Unknown timing group(s) ", paste(bad, collapse = ", "),
                        ": rerun `bash mem.sh valid-opt timing --pair=1500-15` and `valid-opt errors --pair=1500-15`.", call. = FALSE)
  factor(unname(FIG_R6_GROUP_MAP[g]), levels = names(FIG_R6_GROUP_COLS))
}
FIG_R6_TIME_COLS <- c("Observed samples" = "indianred3", "Individual optimal times" = "dodgerblue")
FIG_R6_CMT <- c(plasma = "Plasma", ELF = "ELF")
FIG_R6_XPAD <- ggplot2::expansion(add = c(0.6, 0.6))   # keep points off the panel edges
wrap_caption <- function(x, width = 150) paste(strwrap(x, width = width), collapse = "\n")
FIG_R6_XLAB <- "Hours since preceding dose began"

read_r6_inputs <- function() {
  f <- file.path(FIG_R6_DIR, c("valid_observed_timing.csv", "valid_subject_mmopt.csv", "valid_occasion_errors.csv"))
  miss <- f[!file.exists(f)]
  if (length(miss)) stop("Missing: ", paste(miss, collapse = ", "), "; run `valid-opt all/errors --pair=1500-15`.", call. = FALSE)
  lapply(stats::setNames(f, c("timing", "optima", "errors")), utils::read.csv, stringsAsFactors = FALSE)
}

build_error_band_figure <- function() {
  assert_figure_packages()
  x <- read_r6_inputs()
  e <- x$errors[x$errors$endpoint == "in_sample", c("id", "outeq", "obs_time", "compartment", "sr_e", "grp_timing")]
  m <- merge(e, x$timing[c("id", "outeq", "obs_time", "TAD", "occasion", "interval_classified_h")], by = c("id", "outeq", "obs_time"))
  if (nrow(m) != nrow(e)) stop("In-sample errors without timing rows: ", nrow(e) - nrow(m), call. = FALSE)
  m$group <- r6_group(m$grp_timing)
  m$panel <- factor(FIG_R6_CMT[m$compartment], levels = FIG_R6_CMT)
  bands <- do.call(rbind, lapply(split(m, list(m$panel, m$group), drop = TRUE), function(z) {
    data.frame(compartment = as.character(z$panel[1]), group = as.character(z$group[1]), n = nrow(z),
               pct_within_20 = 100 * mean(abs(z$sr_e) <= FIG_R6_BANDS[1]),
               pct_within_30 = 100 * mean(abs(z$sr_e) <= FIG_R6_BANDS[2]))
  }))
  bands <- bands[order(match(bands$compartment, FIG_R6_CMT), match(bands$group, names(FIG_R6_GROUP_COLS))), ]
  rownames(bands) <- NULL
  lab <- do.call(rbind, lapply(split(bands, bands$compartment), function(b) {
    data.frame(panel = factor(b$compartment[1], levels = FIG_R6_CMT),
               txt = paste(sprintf("%s (n = %d): %.0f%% within ±20%%, %.0f%% within ±30%%",
                                   sub(" \\(.*", "", b$group), b$n, b$pct_within_20, b$pct_within_30), collapse = "\n"))
  }))
  xmax <- ceiling(max(m$TAD, na.rm = TRUE) / 4) * 4
  # bands as annotations (repeated in every facet): +/-30% light, then +/-20% dark on top
  p <- ggplot2::ggplot(m, ggplot2::aes(x = TAD, y = sr_e)) +
    ggplot2::annotate("rect", xmin = -Inf, xmax = Inf, ymin = -FIG_R6_BANDS[2], ymax = FIG_R6_BANDS[2], fill = "grey92") +
    ggplot2::annotate("rect", xmin = -Inf, xmax = Inf, ymin = -FIG_R6_BANDS[1], ymax = FIG_R6_BANDS[1], fill = "grey80") +
    ggplot2::geom_hline(yintercept = 0, colour = "grey40") +
    ggplot2::geom_point(ggplot2::aes(fill = group), shape = 21, colour = "black", stroke = 0.4, size = 2.2, alpha = 0.7) +
    ggplot2::geom_text(data = lab, ggplot2::aes(x = 0.2, y = Inf, label = txt), inherit.aes = FALSE,
                       hjust = 0, vjust = 1.3, size = 2.8, lineheight = 0.95) +
    ggplot2::facet_grid(. ~ panel) +
    ggplot2::scale_fill_manual(values = FIG_R6_GROUP_COLS, name = NULL) +
    ggplot2::scale_x_continuous(limits = c(0, xmax), breaks = seq(0, xmax, by = 4), expand = FIG_R6_XPAD) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.06, 0.28))) +
    ggplot2::labs(x = FIG_R6_XLAB, y = "Individual prediction error, e (%)") +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold"), plot.caption = ggplot2::element_text(hjust = 0),
                   panel.spacing.x = grid::unit(1.2, "lines"), plot.margin = ggplot2::margin(8, 12, 8, 8))
  save_fig(p, "Figure_R6_error_bands_run1500", width = 10, height = 5.8)
  dir.create(file.path(PATHS$generated, "tables"), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(bands, file.path(PATHS$generated, "tables", "Table_R6_error_bands.csv"), row.names = FALSE)
  print(bands, row.names = FALSE, digits = 3)
  invisible(p)
}

r6_density <- function(v, group, compartment, xmax) {
  breaks <- seq(0, xmax, by = FIG_SCAN_BIN_H)
  h <- graphics::hist(v, breaks = breaks, right = FALSE, include.lowest = TRUE, plot = FALSE)
  k <- stats::density(v, bw = FIG_SCAN_BW_H, from = 0, to = xmax, n = 512)
  list(hist = data.frame(compartment = compartment, group = group, x = h$mids, y = h$density),
       dens = data.frame(compartment = compartment, group = group, x = k$x,
                         y = k$y / max(k$y) * max(h$density) * 1.05))
}

build_optima_time_figure <- function() {
  assert_figure_packages()
  x <- read_r6_inputs()
  opt <- x$optima[!duplicated(x$optima[c("id", "outeq", "cycle_dose_start", "opt_rank")]), ]  # one row per design optimum
  xmax <- ceiling(max(c(x$timing$TAD, opt$opt_tad), na.rm = TRUE) / 4) * 4
  parts <- c(lapply(names(FIG_R6_CMT), function(cm) r6_density(x$timing$TAD[x$timing$compartment == cm], names(FIG_R6_TIME_COLS)[1], cm, xmax)),
             lapply(names(FIG_R6_CMT), function(cm) r6_density(opt$opt_tad[opt$compartment == cm], names(FIG_R6_TIME_COLS)[2], cm, xmax)))
  tag <- function(d) { d$panel <- factor(FIG_R6_CMT[d$compartment], levels = FIG_R6_CMT)
                       d$group <- factor(d$group, levels = names(FIG_R6_TIME_COLS)); d }
  hist <- tag(do.call(rbind, lapply(parts, `[[`, "hist"))); hist <- hist[hist$y > 0, ]
  dens <- tag(do.call(rbind, lapply(parts, `[[`, "dens")))
  n <- c(table(factor(x$timing$compartment, levels = names(FIG_R6_CMT))), table(factor(opt$compartment, levels = names(FIG_R6_CMT))))
  p <- ggplot2::ggplot() +
    ggplot2::geom_col(data = hist, ggplot2::aes(x = x, y = y, fill = group), width = FIG_SCAN_BIN_H,
                      position = "identity", alpha = 0.5, colour = "black", linewidth = 0.25) +
    ggplot2::geom_area(data = dens, ggplot2::aes(x = x, y = y, fill = group, colour = group),
                       position = "identity", alpha = 0.2, linewidth = 0.3) +
    ggplot2::facet_grid(. ~ panel, scales = "free_y") +
    ggplot2::scale_fill_manual(values = FIG_R6_TIME_COLS, name = NULL) +
    ggplot2::scale_colour_manual(values = FIG_R6_TIME_COLS, name = NULL) +
    ggplot2::scale_x_continuous(limits = c(0, xmax), breaks = seq(0, xmax, by = 4), expand = FIG_R6_XPAD) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.06))) +
    ggplot2::labs(x = FIG_R6_XLAB, y = "Density") +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold"), plot.caption = ggplot2::element_text(hjust = 0),
                   panel.spacing.x = grid::unit(1.2, "lines"), plot.margin = ggplot2::margin(8, 12, 8, 8))
  save_fig(p, "Figure_S_optima_times_run1500", width = 10, height = 5.2)
  invisible(p)
}

# Figure 2: in-sample Bayesian residuals, Inside vs Outside, as in the cefepime
# MMopt TDM paper (Figure 5): residual = observed - posterior median predicted
# concentration (mg/L); violin + box; shared y axis; Welch t test (means) and
# F test (variances, inside / outside) per panel, as there. Between samples
# (plasma 0.5-2 h) are not shown or tested. Forecast errors are not used.
FIG_R6_RESID_TESTS <- file.path(PATHS$generated, "tables", "Table_R6_residual_tests.csv")
build_residual_violin_figure <- function() {
  assert_figure_packages()
  x <- read_r6_inputs()
  e <- x$errors[x$errors$endpoint == "in_sample", c("id", "outeq", "obs_time", "compartment", "out", "pred", "grp_timing")]
  e$g <- as.character(e$grp_timing)
  r6_group(e$g)                                              # stops on unknown labels
  e <- e[e$g %in% c("Inside", "Outside"), , drop = FALSE]    # between samples: not compared
  e$resid <- e$out - e$pred                                  # observed - predicted (mg/L)
  e$panel <- factor(ifelse(e$compartment == "plasma", "A. Plasma", "B. ELF"), levels = c("A. Plasma", "B. ELF"))
  win <- c(plasma = "\u00b10.5 h", ELF = "\u00b12 h")
  e$xlab <- factor(ifelse(e$g == "Outside", ">2 h outside", paste("Inside", win[e$compartment])),
                   levels = c(paste("Inside", win), ">2 h outside"))
  st <- do.call(rbind, lapply(split(e, e$panel), function(z) {
    a <- z$resid[z$g == "Inside"]; b <- z$resid[z$g == "Outside"]
    ok <- length(a) >= 2 && length(b) >= 2
    tw <- if (ok) tryCatch(stats::t.test(a, b), error = function(err) NULL) else NULL      # Welch (unequal variances)
    fv <- if (ok) tryCatch(stats::var.test(a, b), error = function(err) NULL) else NULL    # F = var(inside) / var(outside)
    f1 <- function(v, f) if (length(v)) f(v) else NA_real_
    data.frame(panel = as.character(z$panel[1]), inside_window = paste0("within ", win[z$compartment[1]]),
               n_inside = length(a), patients_inside = length(unique(z$id[z$g == "Inside"])),
               mean_inside = f1(a, mean), sd_inside = f1(a, stats::sd), rmse_inside = f1(a, function(v) sqrt(mean(v^2))),
               median_inside = f1(a, stats::median),
               n_outside = length(b), patients_outside = length(unique(z$id[z$g == "Outside"])),
               mean_outside = f1(b, mean), sd_outside = f1(b, stats::sd), rmse_outside = f1(b, function(v) sqrt(mean(v^2))),
               median_outside = f1(b, stats::median),
               welch_t = if (is.null(tw)) NA_real_ else unname(tw$statistic), welch_df = if (is.null(tw)) NA_real_ else unname(tw$parameter),
               welch_p = if (is.null(tw)) NA_real_ else tw$p.value,
               F_var_inside_over_outside = if (is.null(fv)) NA_real_ else unname(fv$statistic),
               F_p = if (is.null(fv)) NA_real_ else fv$p.value, stringsAsFactors = FALSE)
  }))
  st$note <- ""
  st$note[1] <- paste0("Residual = observed - Bayesian (posterior median, in-sample) predicted concentration, mg/L. Inside: plasma within +/-0.5 h, ",
                       "ELF within +/-2 h of the nearest of the dosing cycle's individual MMopt times; outside: > 2 h from every one. ",
                       "Welch two-sample t test (means); F test (variances, inside / outside). Plasma samples 0.5-2 h away excluded.")
  dir.create(dirname(FIG_R6_RESID_TESTS), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(st, FIG_R6_RESID_TESTS, row.names = FALSE, na = "")
  print(st[setdiff(names(st), "note")], row.names = FALSE, digits = 3)
  n <- stats::aggregate(resid ~ panel + xlab + g, e, length); names(n)[4] <- "n"
  n$lab <- paste0("n = ", n$n)
  p <- ggplot2::ggplot(e, ggplot2::aes(x = xlab, y = resid, fill = g)) +
    ggplot2::geom_violin(alpha = 0.45, trim = FALSE, width = 0.9, colour = NA) +
    ggplot2::geom_boxplot(width = 0.18, outlier.shape = NA, fill = NA, colour = "black") +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
    ggplot2::geom_text(data = n, ggplot2::aes(x = xlab, y = -Inf, label = lab), inherit.aes = FALSE, vjust = -0.6, size = 3.4) +
    ggplot2::facet_wrap(~ panel, nrow = 1, scales = "free_x") +
    ggplot2::scale_fill_manual(values = c(Inside = "seagreen3", Outside = "indianred3")) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.12, 0.05))) +
    ggplot2::labs(x = NULL, y = "Residual (observed \u2212 predicted concentration, mg/L)") +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(legend.position = "none", panel.grid.minor = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold", hjust = 0),
                   axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 10)))
  save_fig(p, "Figure_R6_residual_violin_run1500", width = 8, height = 5)
  invisible(p)
}

build_optima_figures <- function() { build_error_band_figure(); build_residual_violin_figure() }

# Stingray by occasion (FEP-script style, D12/D15): per panel, native PM_sim
# draws (no assay error) pooled over the panel's observations as a violin with
# the draws as faint black dots; observed (red circle) and posterior median of
# the occasion-k fit (green diamond). Panels a-c plasma occasions 1-3, d ELF
# occasion 1 only. Each panel prints n and per-observation 95% PI coverage
# (with assay error). Within a compartment all panels share one y range so
# occasions can be compared by eye.
#   Main:       Run 15 (published; simulated from 1500), 1 x 4 -> Figure_stingray_run15
#   Supplement: Runs 21, 23, 25, 3 x 4                        -> Figure_S_stingray_sensitivity
FIG_STINGRAY_MAIN <- "15"
FIG_STINGRAY_SUPP <- c("21", "23", "25")

stingray_plot <- function(models) {
  z <- lapply(models, function(m) {
    s <- stingray_panel_data(m)
    if (is.null(s)) stop("Run ", m, " SIM outputs absent; run `bash mem.sh sim run --run=", m, "` first.", call. = FALSE)
    lab <- STINGRAY_LABELS[[m]]
    s$draws$label <- lab; s$intervals$label <- lab; s$panels$label <- lab
    s
  })
  nsim <- unique(unlist(lapply(models, function(m) utils::read.csv(sub("stingray_draws.csv$", "stingray_settings.csv",
    stingray_files(m)[["draws"]]))$nsim)))
  if (length(nsim) != 1L) stop("Models were simulated with different nsim: ", paste(nsim, collapse = ", "), call. = FALSE)
  nsim <- format(nsim, big.mark = ",")
  draws <- do.call(rbind, lapply(z, `[[`, "draws"))
  iv <- do.call(rbind, lapply(z, `[[`, "intervals"))
  pan <- do.call(rbind, lapply(z, `[[`, "panels"))
  # Display-only trimming: independently within each model x panel,
  # retain native draws between the empirical 1st and 99th percentiles.
  # The input CSVs, per-observation intervals and coverage are untouched.
  display_groups <- split(seq_len(nrow(draws)), interaction(draws$label, draws$panel, drop = TRUE))
  display_keep <- rep(FALSE, nrow(draws))
  trim_stats <- do.call(rbind, lapply(display_groups, function(ii) {
    v <- draws$conc[ii]
    if (any(!is.finite(v))) stop("Non-finite native simulation draws in stingray input.", call. = FALSE)
    lim <- as.numeric(stats::quantile(v, probs = c(0.01, 0.99), names = FALSE, type = 7))
    keep <- v >= lim[1] & v <= lim[2] & v > 0
    display_keep[ii] <<- keep
    data.frame(model = as.character(draws$label[ii[1]]),
               panel = as.character(draws$panel[ii[1]]),
               total = length(ii), shown = sum(keep), omitted = sum(!keep),
               nonpositive = sum(v <= 0), p01 = lim[1], p99 = lim[2])
  }))
  cat("Stingray display-only trim (1st-99th percentile of native draws, by model and panel):\n")
  print(trim_stats, row.names = FALSE, digits = 5)
  # Printed omission counts refer to all native draws per model-panel,
  # including nonpositive draws. Coverage calculations remain unchanged.
  pan$trim_omitted <- trim_stats$omitted[match(
    paste(as.character(pan$label), as.character(pan$panel)),
    paste(trim_stats$model, trim_stats$panel))]
  pan$trim_total <- trim_stats$total[match(
    paste(as.character(pan$label), as.character(pan$panel)),
    paste(trim_stats$model, trim_stats$panel))]
  if (anyNA(pan$trim_omitted) || anyNA(pan$trim_total))
    stop("No native simulation draw group for one or more displayed panels.", call. = FALSE)
  pan$trim_pct <- 100 * pan$trim_omitted / pan$trim_total
  draws <- draws[display_keep, , drop = FALSE]
  if (!nrow(draws)) stop("No positive native draws remain after display-only trim.", call. = FALSE)
  lv_lab <- STINGRAY_LABELS[models]; lv_tit <- STINGRAY_PANELS$title
  fac <- function(d) {
    d$label <- factor(d$label, levels = lv_lab); d$title <- factor(d$title, levels = lv_tit); d$x <- "x"; d
  }
  draws <- fac(draws); iv <- fac(iv); pan <- fac(pan)
  pan$txt <- sprintf("n = %d (%d pts)\ncoverage %.0f%%",
                     pan$n_obs, pan$n_subjects, pan$pct_err)
  # Every observed level and posterior median is drawn (none hidden). The y
  # range is shared within a compartment so panels can be compared by eye.
  iv_obs <- iv[is.finite(iv$out) & iv$out > 0, , drop = FALSE]
  iv_post <- iv[is.finite(iv$post_pred) & iv$post_pred > 0, , drop = FALSE]
  iv_obs$out_plot <- iv_obs$out
  iv_post$post_plot <- iv_post$post_pred
  cmt_of <- function(title) STINGRAY_PANELS$compartment[match(as.character(title), STINGRAY_PANELS$title)]
  rng <- lapply(split(c(draws$conc, iv_obs$out, iv_post$post_pred),
                      c(cmt_of(draws$title), cmt_of(iv_obs$title), cmt_of(iv_post$title))), range)
  ax <- pan[rep(seq_len(nrow(pan)), each = 2L), , drop = FALSE]
  ax$y <- unlist(lapply(cmt_of(pan$title), function(cm) rng[[cm]]))
  panel_keys <- if (length(models) == 1L) lv_tit else
    unlist(lapply(lv_lab, function(lab) paste(lab, lv_tit, sep = " | ")), use.names = FALSE)
  key <- function(d) {
    nm <- if (length(models) == 1L) as.character(d$title) else paste(d$label, d$title, sep = " | ")
    d$facet_key <- factor(nm, levels = panel_keys); d
  }
  draws <- key(draws); iv_obs <- key(iv_obs); iv_post <- key(iv_post); pan <- key(pan); ax <- key(ax)
  jit_pt <- ggplot2::position_jitter(width = 0.06, height = 0, seed = 1)

  p <- ggplot2::ggplot(draws, ggplot2::aes(x = x, y = conc)) +
    ggplot2::geom_blank(data = ax, ggplot2::aes(y = y)) +
    ggplot2::geom_violin(fill = "dodgerblue", alpha = 0.45, color = NA, width = 0.8, trim = TRUE) +
    ggplot2::geom_jitter(width = 0.11, height = 0, alpha = 0.12, color = "black", size = 0.35) +
    ggplot2::geom_point(data = iv_obs, ggplot2::aes(y = out_plot), position = jit_pt,
                        shape = 21, fill = "indianred", color = "black", size = 3.6, stroke = 0.7) +
    ggplot2::geom_point(data = iv_post, ggplot2::aes(y = post_plot), position = jit_pt,
                        shape = 23, fill = "seagreen3", color = "black", size = 2.4, stroke = 0.7) +
    ggplot2::geom_text(data = pan, ggplot2::aes(x = x, y = Inf, label = txt), inherit.aes = FALSE,
                       vjust = 1.2, size = 3.5, fontface = "bold") +
    ggplot2::scale_y_log10(labels = function(x) vapply(x, function(v) if (is.na(v)) NA_character_ else
                             format(v, scientific = FALSE, trim = TRUE, big.mark = ",", drop0trailing = TRUE), ""),
                           breaks = scales::breaks_log(n = 7),
                           expand = ggplot2::expansion(mult = c(0.03, 0.25))) +
    ggplot2::labs(x = NULL, y = "Concentration (mg/L; log scale)",
                  caption = paste0(
                    "Blue/black: population simulations pooled across samples (", nsim,
                    " per sample); red: observed; green: posterior median.\n",
                    "Coverage: observed samples within their own 95% predictive interval (with assay error). ",
                    "n = samples (patients); ELF shown for occasion 1 only.\n",
                    "Display only: simulation draws below the 1st or above the 99th percentile within each panel ",
                    "are not drawn; all draws are used for the 95% intervals and coverage.\n",
                    "Every observed level and posterior median is shown.")) +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold", hjust = 0, size = 11),
                   strip.background = ggplot2::element_rect(fill = "grey95"),
                   plot.caption = ggplot2::element_text(hjust = 0, size = 8),
                   panel.grid.minor = ggplot2::element_blank(), panel.grid.major.x = ggplot2::element_blank())
  p <- p + ggplot2::facet_wrap(~ facet_key, ncol = 4, scales = "free_y")
  print(as.data.frame(pan[, c("label", "panel", "n_obs", "n_subjects", "pct_err", "pct", "n_draws_le0")]),
        row.names = FALSE, digits = 3)
  p
}

build_stingray_figures <- function() {
  assert_figure_packages()
  p <- stingray_plot(FIG_STINGRAY_MAIN)
  save_fig(p, "Figure_stingray_run15", width = 14, height = 5.5)
  # A partial supplementary figure would misrepresent the prespecified 3 x 4 layout.
  # Keep the valid main figure even when older sensitivity simulation files remain.
  ready <- vapply(FIG_STINGRAY_SUPP, function(m) {
    f <- stingray_files(m)
    settings <- file.path(dirname(f[["draws"]]), "stingray_settings.csv")
    if (!all(file.exists(c(f, settings)))) return(FALSE)
    tryCatch({
      iv <- utils::read.csv(f[["intervals"]], nrows = 1L)
      all(c("occasion", "post_pred") %in% names(iv))
    }, error = function(e) FALSE)
  }, logical(1))
  if (all(ready)) {
    p2 <- stingray_plot(FIG_STINGRAY_SUPP)
    save_fig(p2, "Figure_S_stingray_sensitivity", width = 14, height = 14)
  } else {
    missing <- FIG_STINGRAY_SUPP[!ready]
    message("Supplementary stingray skipped: Run(s) ", paste(missing, collapse = ", "),
            " missing or outdated. Refresh with `bash mem.sh sim run --run=N --overwrite`.")
  }
  invisible(TRUE)
}

figures_cli <- function(args = commandArgs(trailingOnly = TRUE)) {
  cmd <- if (length(args)) tolower(args[[1L]]) else "all"
  if (cmd == "mmopt") build_mmopt_figures()
  else if (cmd == "mmopt-scan") build_mmopt_scan_figure()
  else if (cmd == "optima") build_optima_figures()
  else if (cmd == "sensitivity") build_sensitivity_figure()
  else if (cmd == "validation") build_validation_fit_figure()
  else if (cmd == "stingray") build_stingray_figures()
  else if (cmd == "all") {
    build_mmopt_figures()
    tryCatch(build_mmopt_scan_figure(), error = function(e) message("MMopt scan figure skipped: ", conditionMessage(e)))
    tryCatch(build_optima_figures(), error = function(e) message("Optima figures skipped: ", conditionMessage(e)))
    tryCatch(build_sensitivity_figure(), error = function(e) message("Sensitivity figure skipped: ", conditionMessage(e)))
    build_validation_fit_figure()
    tryCatch(build_stingray_figures(), error = function(e) message("Stingray figures skipped: ", conditionMessage(e)))
  }
  else stop("Usage: Figures.R [all | mmopt | mmopt-scan | optima | sensitivity | validation | stingray]", call. = FALSE)
}

if (sys.nframe() == 0L) figures_cli()
