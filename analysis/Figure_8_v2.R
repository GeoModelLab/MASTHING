# ═══════════════════════════════════════════════════════════════════════════════
# Figure 8 (v2) — Forecast 2023–2026 with the full-period tree-level parameters
# Input: calib_v2/full/outputsValidationSynth (passo 3). One panel per site (median and
# IQR across trees) plus a panel with RMSE and r per model on site-year medians.
# FORECAST_MODE (below) selects the procedure: "original" = as Figures/Figure_8.R of the first
# submission (simulations normalised per tree over the three model versions together, RB×WC outlier
# trees removed, NSE with the median); "v2" = normalisation per tree and model, no outlier removal.
# Tree level only (no calibration-level heatmap).
# Normalisation window 1980–2026 per tree, as in the original; 2026 is shown without
# observations and excluded from the metrics.
# ═══════════════════════════════════════════════════════════════════════════════
source("00_settings_v2.R")
# FORECAST_MODE = "original": same procedure as Figures/Figure_8.R of the first submission
#   - simulations normalised (min–max, 1980–2026) per tree over the three model versions together
#   - RB×WC outlier trees identified (tree RMSE > Q75 + 1.5 IQR) and listed, but kept in the main analysis
#   - NSE with the median of the observations in the denominator
# FORECAST_MODE = "v2": normalisation per tree AND model version, no outlier removal, NSE with the mean
FORECAST_MODE <- "original"
NORM_FORECAST    <- if (FORECAST_MODE == "original") "pooled" else "per_model"
EXCLUDE_OUTLIERS <- FALSE
# figure: level shown in the site panels and in the performance panel ("Tree" = main text; "All levels" = mean of
# the three calibration levels); PERF_METRICS = metrics of the performance panel; SHOW_CLIM = climatological reference
FIG_LEVEL    <- "Tree"
PERF_METRICS <- c("RMSE")          # e.g. c("RMSE", "OA", "SD_ratio")
PERF_BY_YEAR <- TRUE               # RMSE of each evaluation year and of 2023–2025 (only with PERF_METRICS = "RMSE")
SHOW_CLIM    <- FALSE   # all trees in the main analysis (Reviewer 2, point c); exclusion = sensitivity (TableS10)
VAL_YEARS <- 2023:2026

if (!file.exists(file.path(DATA_DIR, "seeds_forecast.rds"))) stop("no forecast yet: run passo3_previsione.bat, then 01_build_data_v2.R")
fc <- readRDS(file.path(DATA_DIR, "seeds_forecast.rds")) |> filter(year >= 1980)
if (!"level" %in% names(fc)) fc$level <- factor("Tree", levels = c("Country", "Site", "Tree"))
fc <- fc |> mutate(level = droplevels(level))
LEVELS <- levels(fc$level)
# same trees at every calibration level: the trees calibrated at the tree level (Benwell 13 has observations only
# in 2023–2025, so it was not calibrated individually and is forecast only with site- and country-level parameters)
if ("Tree" %in% LEVELS) fc <- fc |> semi_join(fc |> filter(level == "Tree") |> distinct(site, treeID), by = c("site", "treeID"))
# as in the original: normalisation per tree and calibration level (pooled over the model versions)
if (NORM_FORECAST == "pooled") fc <- fc |> group_by(level, site, treeID) |> mutate(sim = minmax(simSeed)) |> ungroup()
message("forecast mode: ", FORECAST_MODE, " (normalisation ", NORM_FORECAST, ", outliers removed: ", EXCLUDE_OUTLIERS,
        ") | calibration levels: ", paste(LEVELS, collapse = ", "))
valid <- fc |> filter(year %in% VAL_YEARS)
vm <- valid |> filter(year != 2026, !is.na(obs))
# sample size of the evaluation period (Reviewer 2, point b): trees with observations per site and year
n_eval <- valid |> filter(modelVersion == "RB x WC", level == "Tree", !is.na(obs)) |> count(site, year) |>
  pivot_wider(names_from = year, values_from = n, values_fill = 0)
print(n_eval)
write.csv(n_eval, file.path(TAB_DIR, "TableS3_evaluation_sample_size_v2.csv"), row.names = FALSE)

# outlier trees: RB×WC tree RMSE, all calibration levels together (as in the original)
tree_err <- vm |> filter(modelVersion == "RB x WC") |> group_by(site, treeID) |>
  summarise(n = n(), RMSE = sqrt(mean((sim - obs)^2)), Bias = mean(sim - obs), .groups = "drop") |>
  arrange(desc(RMSE))
fence <- quantile(tree_err$RMSE, .75) + 1.5 * IQR(tree_err$RMSE)
outl <- tree_err |> filter(RMSE > fence)
message(sprintf("trees above the outlier fence (RMSE > %.3f): %d of %d", fence, nrow(outl), nrow(tree_err)))
print(outl)
write.csv(outl, file.path(TAB_DIR, "TableS10_forecast_outlier_trees_v2.csv"), row.names = FALSE)
if (EXCLUDE_OUTLIERS) {
  valid <- anti_join(valid, outl, by = c("site", "treeID"))
  vm    <- anti_join(vm,    outl, by = c("site", "treeID"))
}

nse <- function(sim, obs) 1 - sum((obs - sim)^2) / sum((obs - if (FORECAST_MODE == "original") median(obs) else mean(obs))^2)
# with three evaluation years, r and NSE are reported in the tables only; the figure shows the RMSE and the
# share of site-years assigned to the correct class (OA, same four classes as in Figure 5)
met <- function(d) summarise(d, n = n(), RMSE = sqrt(mean((sim - obs)^2)), MAE = mean(abs(sim - obs)),
                             Bias = mean(sim - obs), OA = mean(classify(sim) == classify(obs)),
                             within1 = mean(abs(as.integer(classify(sim)) - as.integer(classify(obs))) <= 1),
                             SD_ratio = sd(sim) / sd(obs), r = cor(sim, obs), NSE = nse(sim, obs))
# site-year medians for each calibration level; "All levels" = mean of the three calibration levels
# (country, site, tree) for each site-year, the value shown in the figure
sy_lv  <- vm |> group_by(level, site, year, modelVersion) |>
  summarise(sim = median(sim), obs = median(obs), .groups = "drop")
sy_all <- sy_lv |> group_by(site, year, modelVersion) |>
  summarise(sim = mean(sim), obs = mean(obs), .groups = "drop") |> mutate(level = "All levels")
# reference forecast without a model: the mean observed (normalised) seed production of each site in the
# calibration period 1980–2022 (site-year medians), repeated for every evaluation year
clim <- fc |> filter(level == LEVELS[length(LEVELS)], modelVersion == "RB x WC", year <= 2022, !is.na(obs)) |>
  anti_join(if (EXCLUDE_OUTLIERS) outl else tibble(site = character(), treeID = character()), by = c("site", "treeID")) |>
  group_by(site, year) |> summarise(o = median(obs), .groups = "drop") |>
  group_by(site) |> summarise(clim = mean(o), .groups = "drop")
sy_clim <- sy_all |> filter(modelVersion == "RB x WC") |> inner_join(clim, by = "site") |>
  mutate(sim = clim, modelVersion = "Climatology (1980–2022 site mean)") |> select(-clim)
MV_LEVELS <- c(MODEL_LEVELS, "Climatology (1980–2022 site mean)")
sy <- bind_rows(sy_lv |> mutate(level = as.character(level), modelVersion = as.character(modelVersion)),
                sy_all |> mutate(modelVersion = as.character(modelVersion)), sy_clim) |>
  mutate(level = factor(level, levels = c(LEVELS, "All levels")), modelVersion = factor(modelVersion, levels = MV_LEVELS))
m_all  <- sy |> group_by(level, modelVersion) |> met() |> ungroup()
m_year <- sy |> group_by(level, year, modelVersion) |> met() |> ungroup()
m_site <- sy |> group_by(level, site, modelVersion) |> met() |> ungroup()
print(m_all, n = Inf); print(m_year, n = Inf)
write.csv(m_all,  file.path(TAB_DIR, "metrics_forecast_overall_v2.csv"), row.names = FALSE)
write.csv(m_year, file.path(TAB_DIR, "metrics_forecast_perYear_v2.csv"), row.names = FALSE)
write.csv(m_site, file.path(TAB_DIR, "metrics_forecast_perSite_v2.csv"), row.names = FALSE)

# ── Site panels ───────────────────────────────────────────────────────────────
COL_ALL <- c(COL, "Observed" = "grey35")
valid_fig <- if (FIG_LEVEL == "All levels") valid else valid |> filter(level == FIG_LEVEL)
sim_s <- valid_fig |> group_by(site, year, modelVersion) |>
  summarise(med = median(sim), q25 = quantile(sim, .25), q75 = quantile(sim, .75), .groups = "drop")
obs_s <- valid_fig |> filter(year != 2026, !is.na(obs), modelVersion == "RB x WC") |> group_by(site, year) |>
  summarise(med = median(obs), q25 = quantile(obs, .25), q75 = quantile(obs, .75), .groups = "drop")
site_plot <- function(s) {
  o <- obs_s |> filter(site == s); m <- sim_s |> filter(site == s)
  miss <- tibble(year = setdiff(VAL_YEARS, o$year))
  ggplot() +
    geom_pointrange(data = o, aes(factor(year, levels = VAL_YEARS), med, ymin = q25, ymax = q75, colour = "Observed"),
                    shape = 21, fill = "grey80", size = 0.35, position = position_nudge(x = -0.3)) +
    geom_point(data = miss, aes(factor(year, levels = VAL_YEARS), 0), shape = 4, colour = "grey50", size = 2.2) +
    geom_errorbar(data = m, aes(factor(year, levels = VAL_YEARS), ymin = q25, ymax = q75, colour = modelVersion),
                  width = 0.1, linewidth = 0.45, position = position_dodge(width = 0.38), show.legend = FALSE) +
    geom_point(data = m, aes(factor(year, levels = VAL_YEARS), med, colour = modelVersion),
               shape = 18, size = 1.8, position = position_dodge(width = 0.38)) +
    scale_colour_manual(values = COL_ALL, breaks = c(MODEL_LEVELS, "Observed"), name = NULL) +
    scale_x_discrete(drop = FALSE, labels = \(x) sub("^20(2[0-9])$", "'\\1", x)) +
    scale_y_continuous(breaks = c(0, 0.5, 1)) +
    coord_cartesian(ylim = c(-0.05, 1.05)) +
    labs(title = s, x = NULL, y = NULL) +
    theme_classic(base_size = 9.5) +
    theme(plot.title = element_text(face = "bold", size = 9.5, hjust = 0.5), legend.position = "top",
          plot.margin = margin(2, 4, 2, 4))
}
# performance panel: mean of the three calibration levels, with the climatological reference forecast.
# Neutral tiles: with 31 site-years the differences are within the bootstrap uncertainty.
perf <- m_all |> filter(level == FIG_LEVEL, SHOW_CLIM | !grepl("^Climatology", modelVersion)) |>
  mutate(modelVersion = fct_recode(droplevels(modelVersion), "Climatology" = "Climatology (1980–2022 site mean)")) |>
  select(modelVersion, all_of(PERF_METRICS)) |> rename_with(\(x) sub("SD_ratio", "SD\nratio", x)) |>
  pivot_longer(-modelVersion) |> mutate(name = factor(name, levels = sub("SD_ratio", "SD\nratio", PERF_METRICS)))
if (PERF_BY_YEAR && identical(PERF_METRICS, "RMSE")) {
  perf <- bind_rows(m_year |> filter(level == FIG_LEVEL) |> transmute(modelVersion, name = as.character(year), value = RMSE),
                    m_all  |> filter(level == FIG_LEVEL) |> transmute(modelVersion, name = "All", value = RMSE)) |>
    filter(SHOW_CLIM | !grepl("^Climatology", modelVersion)) |>
    mutate(modelVersion = fct_recode(droplevels(factor(modelVersion, levels = MV_LEVELS)), "Climatology" = "Climatology (1980–2022 site mean)"),
           name = factor(name, levels = c("2023", "2024", "2025", "All")))
}
p_perf <- perf |>
  ggplot(aes(name, fct_rev(modelVersion))) +
  geom_tile(fill = "grey95", colour = "white", linewidth = 1.2) +
  geom_text(aes(label = sprintf("%.2f", value), fontface = if_else(modelVersion == "Climatology", "italic", "bold")),
            size = 2.7, colour = "grey20") +
  scale_x_discrete(labels = \(x) sub("^20(2[0-9])$", "'\\1", x)) +
  labs(x = NULL, y = NULL, title = if (FIG_LEVEL == "All levels") "Mean of levels" else "RMSE 2023–2025") +
  theme_classic(base_size = 9.5) +
  theme(plot.title = element_text(face = "bold", size = 9.5, hjust = 0.5), axis.text.x = element_text(size = 8.5),
        axis.line = element_blank(), axis.ticks = element_blank())
sites <- sort(unique(sim_s$site))
panels <- wrap_plots(c(map(sites, site_plot), list(p_perf)), ncol = 4) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
fig8 <- wrap_elements(grid::textGrob("Normalised seed production", rot = 90, gp = grid::gpar(fontsize = 10.5))) + panels +
  plot_layout(widths = c(0.03, 1))
ggsave(file.path(FIG_DIR, "Figure_8_v2.png"), fig8, width = 6.7, height = 6.2, dpi = 500)
   # saved at printed size (fonts at their true size)