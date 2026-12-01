# ═══════════════════════════════════════════════════════════════════════════════
# MASTHING – revision figures (v2): shared settings, paths and metric functions
# Sourced by all the other scripts in this folder. Original scripts are in
# model_revision/Figures and are not modified.
# ═══════════════════════════════════════════════════════════════════════════════
suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(patchwork)
})

# working directory = folder of this script (RStudio) or current directory
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  p <- tryCatch(rstudioapi::getActiveDocumentContext()$path, error = function(e) "")
  if (nzchar(p)) setwd(dirname(p))
}

# ── Paths ──────────────────────────────────────────────────────────────────────
NET6     <- "../runner/bin/Release/net8.0"                # folder of the runner executable (runner outputs)
RUN_NAME <- if (exists("RUN_NAME_OVERRIDE", envir = globalenv())) get("RUN_NAME_OVERRIDE", envir = globalenv()) else "calib_v3"
RUN_ROOT <- file.path(NET6, RUN_NAME)                   # runRoot of the tree-level runs (configs/paper: calib_v3)
# step 1 (site phenology on MODIS NDVI) is written under the same runRoot
PHENO_ROOT <- RUN_ROOT
REF_FILE <- file.path(NET6, "files/referenceData/pixelsCalibrationSeeds_BAI.csv")
PAR_FILE <- file.path(NET6, "files/parametersData/parameters_step2_seeds.csv")
PHE_FILE <- file.path(NET6, "files/parametersData/parameters_step1_phenology.csv")
DATA_DIR <- "data"                                      # compact data written by 01_build_data_v2.R
FIG_DIR  <- "figures"                                   # PNG (updated at every run)
TAB_DIR  <- "tables"                                    # CSV tables
EXTRACT_DIR <- "extract"                                # optional: compact extract of the runner outputs
for (d in c(DATA_DIR, FIG_DIR, TAB_DIR)) dir.create(d, showWarnings = FALSE)
# the figure scripts use only data built from RUN_NAME: data/run_name.txt is written by 01_build_data_v2.R
# after reading the runner outputs; a mismatch (e.g. data of another run, or a failed build) stops the script
if (!isTRUE(getOption("masthing.building"))) {
  stamp <- file.path(DATA_DIR, "run_name.txt")
  data_run <- if (file.exists(stamp)) trimws(readLines(stamp, warn = FALSE)[1]) else "(unknown)"
  if (data_run != RUN_NAME)
    stop(sprintf("the data in %s/ come from %s, not from %s: run 01_build_data_v2.R first (or set RUN_NAME_OVERRIDE)",
                 DATA_DIR, data_run, RUN_NAME), call. = FALSE)
}

# ── Labels and palettes (as in the original figures) ──────────────────────────
MODEL_LEVELS <- c("RB", "RB + WC", "RB x WC")
COL <- c("RB" = "#56B4E9", "RB + WC" = "#D55E00", "RB x WC" = "#009E73")
recode_model <- function(x) factor(dplyr::recode(x, "RB+WC" = "RB + WC", "RBxWC" = "RB x WC"),
                                   levels = MODEL_LEVELS)
EVAL_LEVELS <- c("Calibration", "Cross-validation")      # full-period fit vs block CV (out-of-sample)

# ── Classes (Failure / Low / High / Mast) ─────────────────────────────────────
BREAKS <- c(-Inf, 0.25, 0.50, 0.75, Inf)
LABELS <- c("Failure", "Low", "High", "Mast")
FAIL_THR <- 0.25

# ── Helpers ───────────────────────────────────────────────────────────────────
# dates are written by the runner as "M/D/YYYY h:mm:ss AM" (Windows) or "MM/DD/YYYY HH:MM:SS"
parse_runner_date <- function(x) as.IDate(sub(" .*", "", x), format = "%m/%d/%Y")
minmax <- function(x) {
  mn <- min(x, na.rm = TRUE); mx <- max(x, na.rm = TRUE)
  if (!is.finite(mn) || mx == mn) rep(0, length(x)) else (x - mn) / (mx - mn)
}
r2 <- function(obs, sim) {
  ok <- is.finite(obs) & is.finite(sim)
  if (sum(ok) < 3 || sd(obs[ok]) == 0 || sd(sim[ok]) == 0) return(NA_real_)
  cor(obs[ok], sim[ok])^2
}

# Multiclass Matthews correlation coefficient
mcc_multi <- function(cm) {
  s <- sum(cm); cc <- sum(diag(cm)); pk <- colSums(cm); tk <- rowSums(cm)
  den <- sqrt(s^2 - sum(pk^2)) * sqrt(s^2 - sum(tk^2))
  if (den == 0) NA_real_ else (cc * s - sum(pk * tk)) / den
}
# Quadratic-weighted kappa
wt_kappa <- function(cm) {
  k <- nrow(cm); w <- outer(seq_len(k), seq_len(k), function(i, j) (i - j)^2) / (k - 1)^2
  po <- cm / sum(cm); pe <- outer(rowSums(po), colSums(po))
  1 - sum(w * po) / sum(w * pe)
}
classify <- function(v) factor(cut(v, BREAKS, labels = LABELS), levels = LABELS)

# Site-year means are used for the per-site and annual R². MIN_TREES_SITEYEAR = minimum number of
# observed trees for a site-year to enter these R² (1 = all years, as in the paper; 3 = sensitivity:
# site means based on at least three trees). Classification metrics use tree-years and are unaffected.
MIN_TREES_SITEYEAR <- if (exists("MIN_TREES_OVERRIDE", envir = globalenv())) get("MIN_TREES_OVERRIDE", envir = globalenv()) else 1
# (run_all_v2.R sets MIN_TREES_OVERRIDE = 3 to produce the "_min3trees" versions as well)
FIG_SUFFIX <- if (MIN_TREES_SITEYEAR > 1) paste0("_min", MIN_TREES_SITEYEAR, "trees") else ""

# Paper metrics on tree-year rows with columns site, year, obs, sim (normalised):
#  R2 per site on site-year means (median across sites), R2 of annual means,
#  classification on tree-year values (OA, quadratic-weighted kappa, MCC), RMSE.
paper_metrics <- function(d, min_trees = MIN_TREES_SITEYEAR) {
  d  <- d |> filter(is.finite(obs), is.finite(sim))
  sy <- d |> group_by(site, year) |> summarise(obs = mean(obs), sim = mean(sim), nt = n(), .groups = "drop") |>
    filter(nt >= min_trees)
  persite <- sy |> group_by(site) |> summarise(R2 = r2(obs, sim), .groups = "drop")
  yr <- sy |> group_by(year) |> summarise(obs = mean(obs), sim = mean(sim), .groups = "drop")
  cm <- table(obs = classify(d$obs), sim = classify(d$sim))
  tibble(n = nrow(d), n_trees = n_distinct(paste(d$site, d$treeID)),
         R2_site_median = median(persite$R2, na.rm = TRUE),
         R2_annual = r2(yr$obs, yr$sim),
         RMSE_tree = sqrt(mean((d$sim - d$obs)^2)),
         OA = sum(diag(cm)) / sum(cm), kappa = wt_kappa(cm), MCC = mcc_multi(cm))
}
per_site_r2 <- function(d, min_trees = MIN_TREES_SITEYEAR) {
  d |> filter(is.finite(obs), is.finite(sim)) |>
    group_by(site, year) |> summarise(obs = mean(obs), sim = mean(sim), nt = n(), .groups = "drop") |>
    filter(nt >= min_trees) |>
    group_by(site) |> summarise(R2 = r2(obs, sim), .groups = "drop")
}

# CVp and failure proportion on 10-year windows (yr_hi - 10, yr_hi], as in Figure 7
cvp_windows <- function(d, ends = seq(1990, 2025, 5)) {
  map_dfr(ends, function(hi) {
    w <- d |> filter(year > hi - 10, year <= hi)
    if (nrow(w) == 0) return(NULL)
    w |> group_by(site) |>
      summarise(cvSim = sd(sim) / mean(sim), cvRef = sd(obs) / mean(obs),
                failSim = mean(sim < FAIL_THR), failRef = mean(obs < FAIL_THR), .groups = "drop") |>
      summarise(across(c(cvSim, cvRef, failSim, failRef), \(x) mean(x, na.rm = TRUE))) |>
      mutate(Period = hi)
  })
}

# empty CV table with the expected columns (used while the CV runs are not available)
empty_cv <- function() tibble(run = character(), site = character(), treeID = character(), modelVersion = factor(levels = MODEL_LEVELS),
                              year = integer(), dataPartition = character(), refSeed = double(), simSeed = double(),
                              obs = double(), sim = double(), scheme = character())
read_cv <- function() { x <- readRDS(file.path(DATA_DIR, "seeds_cv.rds")); if (nrow(x) == 0) empty_cv() else x }

theme_v2 <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(strip.background = element_blank(),
          strip.text = element_text(face = "bold"),
          plot.margin = margin(3, 5, 3, 5))
}

# ── Display label of the interactive formulation: "RB × WC" ─────────
# Data and filters keep "RB x WC"; ggsave() below replaces the label in every text of the finished figure
# (axis labels, strips, legends, geom_text), so that the figures use the same symbol as the text.
LAB_FROM <- "RB x WC"; LAB_TO <- "RB × WC"
fix_labels_grob <- function(g) {
  if (!is.null(g$label) && is.character(g$label)) g$label <- gsub(LAB_FROM, LAB_TO, g$label, fixed = TRUE)
  if (inherits(g, "gtable")) g$grobs <- lapply(g$grobs, fix_labels_grob)
  if (!is.null(g$children) && length(g$children)) for (i in seq_along(g$children)) g$children[[i]] <- fix_labels_grob(g$children[[i]])
  if (!inherits(g, "gtable") && is.list(g$grobs)) g$grobs <- lapply(g$grobs, fix_labels_grob)
  g
}
ggsave <- function(filename, plot = ggplot2::last_plot(), ...) {
  g <- if (inherits(plot, "patchwork")) patchwork::patchworkGrob(plot) else if (inherits(plot, "ggplot")) ggplot2::ggplotGrob(plot) else plot
  ggplot2::ggsave(filename, fix_labels_grob(g), ...)
}
