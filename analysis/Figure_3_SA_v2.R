# Remove objects from the Global Environment ----
rm(list = ls())
# Libraries
## library(sensitivity) not needed: elementary effects computed below as in sensitivity::tell.morris (OAT, scale = TRUE)
library(tidyverse)
library(data.table)
library(patchwork)
library(cowplot)
library(ggrepel)
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  p <- tryCatch(rstudioapi::getActiveDocumentContext()$path, error = function(e) "")
  if (nzchar(p)) setwd(dirname(p))
}
thisDir <- getwd()
options(scipen = 999)

param_map <- data.table(
  namePar = c(
    "parEcodormancy_photoThermalThreshold",
    "parGrowth_thermalThreshold",
    "parGreendown_thermalThreshold",
    "parSenescence_photoThermalThreshold",
    "parResources_lightUseEfficiency",
    "parResources_criticalHeatTemperature",
    "parResources_criticalColdTemperature",
    "parResources_resourceBudgetFraction",
    "parResources_waterStressThreshold",
    "parResources_waterStressDays",
    "parResources_relativeRespirationWood",
    "parResources_relativeRespirationLeaves",
    "parResources_Q10",
    "parResources_specificLeafArea",
    "parResources_woodAllocation",
    "parResources_ringWidthConversionFactor",
    "parReproduction_floweringTime",
    "parReproduction_floweringDuration",
    "parReproduction_limitingPollinationPrecipitation",
    "parReproduction_flowersToFruitCost",
    "parReproduction_temperatureCueSensitivity",
    "parReproduction_cueWeight",
    "parReproduction_reproductionThreshold",
    "parDimension_dbh"
  ),
  symbol = c(
    "ECO", "GRO", "GRD", "SEN",
    "LUE", "Theat", "Tcold", "RBF",
    "WSthr", "WSdays", "RESw", "RESl",
    "Q10", "SLA", "ALLw", "RNGw",
    "FLOt", "FLOd", "POLp", "FFC",
    "CUEs", "CUEw", "REPthr",
    "DBH"
  ),
  module = c(
    "Phenology",    "Phenology",    "Phenology",    "Phenology",
    "Resources",    "Resources",    "Resources",    "Resources",
    "Resources",    "Resources",    "Resources",    "Resources",
    "Resources",    "Resources",    "Resources",    "Resources",
    "Reproduction", "Reproduction", "Reproduction", "Reproduction",
    "Reproduction", "Reproduction", "Reproduction",
    "Allometry"
  )
)

LABEL_EXPR <- c(
  "ECO"    = "ECO",  "GRO"    = "GRO",  "GRD"    = "GRD",  "SEN"    = "SEN",
  "LUE"    = "LUE",  "Theat"  = "T[heat]", "Tcold"  = "T[cold]", "RBF" = "RBF",
  "WSthr"  = "WS[thr]", "WSdays" = "WS[days]", "RESw" = "RES[w]", "RESl" = "RES[l]",
  "Q10"    = "Q[10]", "SLA"   = "SLA",  "ALLw"   = "ALL[w]", "RNGw"  = "RNG[w]",
  "FLOt"   = "FLO[t]", "FLOd" = "FLO[d]", "POLp" = "POL[p]", "FFC"  = "FFC",
  "CUEs"   = "CUE[s]", "CUEw" = "CUE[w]", "REPthr" = "REP[thr]", "DBH" = "DBH"
)

module_colours <- c(
  "Phenology"      = "gold1",
  "Carbon balance" = "red",
  "Reproduction"   = "blue",
  "Structure"      = "black"
)

MODULE_SHAPES <- c(
  "Phenology"    = 16,
  "Resources"    = 17,
  "Reproduction" = 15,
  "Allometry"    = 18,
  "Other"        = 4
)

MV_LABS <- c(
  "RB"    = "RB",
  "RB+WC" = "RB + WC",
  "RBxWC" = "RB \u00d7 WC"
)

MODEL_COLS_DISPLAY <- c(
  "RB"           = "#56B4E9",
  "RB + WC"      = "#D55E00",
  "RB \u00d7 WC" = "#009E73"
)

##----------------------------------------------------------------
## 2. LOAD SIMULATION OUTPUTS
##----------------------------------------------------------------
## v2: same Morris design (copied from model_revision/parametersDesign.rds), simulations rerun
## with the corrected carbon balance (runner, carbonFixes = true; configs/paper/sensitivity_*.json).
## Metrics computed over the calibration period 1980-2022.
morris_df <- readRDS("data/parametersDesign.rds")
## per-run metrics (mean and CV of annual seed production over 1980-2022), one row per site x parset x formulation,
## computed from sa_v3/full/outputsSensitivitySynth (79,200 files) with extract_sensitivity.py
df_metrics <- fread("data/sensitivity_metrics_v3.csv")

## elementary effects of a OAT Morris design, identical to sensitivity:::ee.oat with scale = TRUE
tell <- function(x, y) {
  X <- x$X
  if (isTRUE(x$scale)) {
    X <- sweep(sweep(X, 2, x$binf, "-"), 2, x$bsup - x$binf, "/")
  }
  p <- ncol(X); r <- nrow(X) / (p + 1)
  ee <- matrix(NA_real_, nrow = r, ncol = p, dimnames = list(NULL, colnames(X)))
  for (i in seq_len(r)) {
    j  <- ((i - 1) * (p + 1) + 1):(i * (p + 1))
    j1 <- j[1:p]; j2 <- j[2:(p + 1)]
    ee[i, ] <- solve(X[j2, ] - X[j1, ], y[j2] - y[j1])
  }
  x$y <- y; x$ee <- ee
  x
}
df_out <- df_metrics[, .(pixel, parset, modelVersion, meanSeed, cvSeed)]
setkey(df_out, pixel, parset, modelVersion)

sites          <- sort(unique(df_out$pixel))
model_versions <- sort(unique(df_out$modelVersion))
cat("Sites found      :", paste(sites, collapse = ", "), "\n")
cat("Model versions   :", paste(model_versions, collapse = ", "), "\n")
cat("Expected rows/run:", nrow(morris_df$X), "\n")

ALL_VARS <- c("meanSeed", "cvSeed")

##----------------------------------------------------------------
## 4. COMPUTE MORRIS SENSITIVITY INDICES
##----------------------------------------------------------------
extract_indices <- function(res, variable, site, mv) {
  ee_mat <- res$ee
  data.frame(
    parameter    = colnames(res$X),
    mu           = apply(ee_mat, 2, mean),
    muStar       = apply(ee_mat, 2, function(x) mean(abs(x))),
    sigma        = apply(ee_mat, 2, sd),
    variable     = variable,
    pixel        = site,
    modelVersion = mv,
    row.names    = NULL
  )
}

results_list <- list()
for (site in sites) {
  for (mv in model_versions) {
    df_sub <- df_out[pixel == site & modelVersion == mv][order(parset)]
    if (nrow(df_sub) != nrow(morris_df$X)) {
      warning(sprintf(
        "Skipping site=%s, modelVersion=%s - expected %d rows, got %d",
        site, mv, nrow(morris_df$X), nrow(df_sub)
      ))
      next
    }
    for (var in ALL_VARS) {
      y_vec <- as.numeric(df_sub[[var]])
      if (all(is.na(y_vec))) next
      y_vec[is.na(y_vec)] <- median(y_vec, na.rm = TRUE)
      res <- tell(morris_df, y_vec)
      results_list[[paste(site, mv, var, sep = "_")]] <-
        extract_indices(res, var, site, mv)
    }
  }
}

allResults <- rbindlist(results_list)

##----------------------------------------------------------------
## FIGURE: 4-panel layout
##----------------------------------------------------------------
ar_named <- merge(allResults, param_map,
                  by.x = "parameter", by.y = "namePar", all.x = TRUE)
ar_named[is.na(symbol), symbol := parameter]
ar_named[is.na(module), module := "Other"]
ar_named[, label_expr := LABEL_EXPR[symbol]]
ar_named[is.na(label_expr), label_expr := symbol]
ar_named[, mv_label := factor(
  fcoalesce(MV_LABS[as.character(modelVersion)], as.character(modelVersion)),
  levels = MV_LABS
)]

TOP_N_FIG <- 8

df_bar <- ar_named[, .(
  muStar_mean = mean(muStar, na.rm = TRUE),
  muStar_sd   = sd(muStar,   na.rm = TRUE)
), by = .(symbol, module, variable, mv_label)]

df_glob <- ar_named[, .(
  muStar     = mean(muStar, na.rm = TRUE),
  muStarSD   = sd(muStar,   na.rm = TRUE),
  sigma      = mean(sigma,  na.rm = TRUE),
  sigmaSD    = sd(sigma,    na.rm = TRUE),
  label_expr = label_expr[1]
), by = .(symbol, module, variable)]
df_glob[, module := factor(module, levels = names(MODULE_SHAPES))]

sym_order <- lapply(setNames(ALL_VARS, ALL_VARS), function(v)
  df_glob[variable == v][order(-muStar), symbol[seq_len(min(.N, TOP_N_FIG))]]
)

## ── Bar panel ──────────────────────────────────────────────────────────────────
make_bar_panel <- function(var, ytitle) {
  top_s     <- sym_order[[var]]
  d         <- df_bar[variable == var & symbol %in% top_s]
  d[, symbol := factor(symbol, levels = top_s)]
  top_exprs <- LABEL_EXPR[top_s]
  top_exprs[is.na(top_exprs)] <- top_s[is.na(top_exprs)]
  
  ggplot(d, aes(x = symbol, y = muStar_mean, fill = mv_label)) +
    geom_col(position = position_dodge(width = 0.82), width = 0.78,
             linewidth = 0.15, colour = "black") +
    geom_errorbar(
      aes(ymin = pmax(muStar_mean - muStar_sd, 0), ymax = muStar_mean + muStar_sd),
      position = position_dodge(width = 0.82), width = 0.20,
      linewidth = 0.35, colour = "grey30"
    ) +
    scale_fill_manual(values = MODEL_COLS_DISPLAY, name = NULL) +
    scale_x_discrete(labels = parse(text = top_exprs)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.09)),
                       labels = scales::label_number()) +
    theme_classic(base_size = 10) +
    theme(
      legend.position  = "top",
      legend.key.size  = unit(0.55, "lines"),
      legend.text      = element_text(size = 10),
      legend.margin    = margin(0, 0, 0, 0),
      axis.text.x      = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 10),
      axis.title.x     = element_blank(),
      axis.title.y     = element_text(size = 11),
      axis.line        = element_line(linewidth = 0.4, colour = "grey40"),
      axis.ticks       = element_line(linewidth = 0.4, colour = "grey40"),
      plot.title       = element_blank()
    ) +
    labs(y = ytitle)
}

## ── Scatter panel ──────────────────────────────────────────────────────────────
make_scatter_panel <- function(var, xlabel, ylabel) {
  top_s <- sym_order[[var]]
  d     <- df_glob[variable == var & symbol %in% top_s]
  d[, muStar_n := muStar / max(muStar, na.rm = TRUE)]
  
  ggplot(d, aes(x = muStar, y = sigma, shape = module)) +
    geom_errorbar(
      aes(ymin = sigma - sigmaSD, ymax = sigma + sigmaSD),
      width = 0, linewidth = 0.35, alpha = 0.38, colour = "grey55"
    ) +
    geom_point(alpha = 1, colour = "grey15", fill = NA, stroke = 0.05, size = 2.3) +
    geom_text_repel(
      aes(label = label_expr),
      parse = TRUE, colour = "black", size = 4,
      max.overlaps = 10, box.padding = 0.5, point.padding = 0.28,
      min.segment.length = 0.18, segment.linewidth = 0.32,
      segment.colour = "grey60", show.legend = FALSE, seed = 1
    ) +
    scale_shape_manual(values = MODULE_SHAPES, name = "", drop = FALSE,
                       limits = c("Phenology", "Resources", "Reproduction", "Allometry")) +  # v2: no empty "Other" key
    scale_size_continuous(range = c(2.5, 6.5), guide = "none") +
    scale_x_continuous(expand = expansion(mult = c(0.06, 0.20))) +
    scale_y_continuous(expand = expansion(mult = c(0.07, 0.12))) +
    theme_classic(base_size = 10) +
    theme(
      legend.position  = "top",
      legend.justification = "right",          # v2: keep the legend away from the panel letter
      legend.key.size  = unit(0.65, "lines"),
      legend.text      = element_text(size = 10),
      legend.margin    = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 22),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_blank(),
      panel.border     = element_rect(linewidth = 0.4, colour = "grey60", fill = NA),
      plot.title       = element_blank(),
      axis.text.x      = element_text(size = 10, vjust = 1, hjust = 0.5),
      axis.text.y      = element_text(size = 10, vjust = 0.5, hjust = 1),
      axis.title.x     = element_text(size = 11, margin = margin(t = 3)),
      axis.title.y     = element_text(size = 11, margin = margin(r = 3))
    ) +
    labs(x = xlabel, y = ylabel)
}

## ── Axis labels ────────────────────────────────────────────────────────────────
xlab_mean <- expression(paste(mu^"*", "  (gC m"^{-2}, ")"))
ylab_mean <- expression(paste(sigma, "  (gC m"^{-2}, ")"))
xlab_cv   <- expression(paste(mu^"*"))
ylab_cv   <- expression(paste(sigma))

## ── Build panels ───────────────────────────────────────────────────────────────
p1 <- make_bar_panel("meanSeed", ytitle = expression(paste(mu^"*", "  (gC m"^{-2}, ")")))
p2 <- make_scatter_panel("meanSeed", xlab_mean, ylab_mean)
p3 <- make_bar_panel("cvSeed",   ytitle = expression(paste(mu^"*")))
p4 <- make_scatter_panel("cvSeed",   xlab_cv,   ylab_cv)

## ── Assemble with cowplot ───────────────────────────────────────────────────────
## cowplot places each grob in its own viewport without changing the inner rows of the
## gtable, so the axis-title margins are kept and the space is not inflated by the
## alignment with the bar panels.
top_row <- plot_grid(
  p1, p2,
  ncol       = 2,
  rel_widths = c(1, 1),
  labels     = c("A", "B"),
  label_size = 14.5,
  label_fontface = "plain",
  hjust      = 0,
  vjust      = 1
)

bot_row <- plot_grid(
  p3, p4,
  ncol       = 2,
  rel_widths = c(1, 1),
  labels     = c("C", "D"),
  label_size = 14.5,
  hjust      = 0,
  label_fontface = "plain",
  vjust      = 1
)

fig_sa <- plot_grid(top_row, bot_row, nrow = 2)
fig_sa

ggsave("figures/Figure_3_SA_morris_v2.png",
       plot  = fig_sa,
       width = 8, height = 6, dpi = 300)
cat("Figure saved: figures/Figure_3_SA_morris_v2.png\n")

## ── Export Table Sx ────────────────────────────────────────────────────────────
df_export <- df_glob[, .(
  namePar = symbol,
  symbol, module, variable,
  muStar, muStarSD,
  sigma,  sigmaSD
)]
fwrite(df_export, "tables/SA_morris_summary_v2.csv")
cat("Summary table saved: tables/SA_morris_summary_v2.csv\n")


## ── v2: comparison with the v1.0.0 analysis (optional: needs data/SA_morris_summary_original.csv) ──
if (file.exists("data/SA_morris_summary_original.csv")) {
old <- fread("data/SA_morris_summary_original.csv")
cmp <- merge(old[, .(symbol, variable, muStar_old = muStar, sigma_old = sigma)],
             df_export[, .(symbol, variable, muStar_new = muStar, sigma_new = sigma)],
             by = c("symbol", "variable"))
cmp[, rank_old := frank(-muStar_old), by = variable]
cmp[, rank_new := frank(-muStar_new), by = variable]
setorder(cmp, variable, rank_new)
fwrite(cmp, "tables/SA_morris_comparison_v2.csv")
print(cmp)
cat("\nSpearman correlation of mu* (old vs new):\n")
print(cmp[, .(rho = cor(muStar_old, muStar_new, method = "spearman"),
              top8_shared = length(intersect(symbol[rank_old <= 8], symbol[rank_new <= 8]))), by = variable])
}
## per formulation (bars of panels A and C), for the text
fwrite(df_bar, "tables/SA_morris_byFormulation_v2.csv")
