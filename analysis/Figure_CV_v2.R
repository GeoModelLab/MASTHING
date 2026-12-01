# ═══════════════════════════════════════════════════════════════════════════════
# Figure CV (v2, new) — Out-of-sample performance of the tree-level calibration
#   A: paper metrics for calibration (1980–2022), block cross-validation (out-of-sample,
#      10 blocks of contiguous years) and split-period test (calibration 1980–2001,
#      validation 2002–2022); points = per-fold values for the block CV
#   B: annual mean normalised seed production (mean of site means): observed,
#      calibration and block-CV predictions; shading = CV blocks
# ═══════════════════════════════════════════════════════════════════════════════
source("00_settings_v2.R")

full <- readRDS(file.path(DATA_DIR, "seeds_full.rds"))
cv   <- read_cv()
oos  <- cv |> filter(scheme == "block", dataPartition == "valid")
per  <- cv |> filter(scheme == "period", dataPartition == "valid")

SET_LEVELS <- c("Calibration", "Block CV", "Block CV (within blocks)", "Split-period test")
mm <- bind_rows(
  full |> group_by(modelVersion) |> group_modify(~paper_metrics(.x)) |> mutate(set = "Calibration"),
  oos  |> group_by(modelVersion) |> group_modify(~paper_metrics(.x)) |> mutate(set = "Block CV"),
  per  |> group_by(modelVersion) |> group_modify(~paper_metrics(.x)) |> mutate(set = "Split-period test")) |>
  ungroup()
MIN_TREES_FOLD <- 10   # per-fold points shown only for folds with at least this many trees (partial runs)
fold <- oos |> group_by(run, modelVersion) |> group_modify(~paper_metrics(.x)) |> ungroup() |>
  filter(n_trees >= MIN_TREES_FOLD, !is.na(modelVersion)) |> mutate(set = "Block CV")
# mean of the per-fold metrics (no stitching across blocks)
mm <- bind_rows(mm, fold |> group_by(modelVersion) |>
                  summarise(across(c(R2_site_median, R2_annual, kappa, MCC), \(x) mean(x, na.rm = TRUE)), .groups = "drop") |>
                  mutate(set = "Block CV (within blocks)"))
METRICS <- c(R2_site_median = "Median per-site R²", R2_annual = "R² of annual means", kappa = "Weighted κ", MCC = "MCC")
long <- function(d) d |> select(any_of(c("run", "set", "modelVersion", names(METRICS)))) |>
  pivot_longer(all_of(names(METRICS)), names_to = "metric") |>
  mutate(metric = factor(METRICS[metric], levels = METRICS), set = factor(set, levels = SET_LEVELS))

pA <- ggplot(long(mm), aes(set, value, colour = modelVersion)) +
  geom_hline(yintercept = 0, colour = "grey80") +
  geom_point(data = long(fold), position = position_dodge(0.6), size = 1, alpha = 0.45, shape = 16) +
  geom_point(position = position_dodge(0.6), size = 3, shape = 18) +
  scale_colour_manual(values = COL, name = NULL, na.translate = FALSE) +
  scale_x_discrete(limits = SET_LEVELS, labels = c("Calibration" = "Calibration", "Block CV" = "Block CV",
                   "Block CV (within blocks)" = "Block CV, within", "Split-period test" = "Split-period")) +
  facet_wrap(~metric, nrow = 1) +
  labs(x = NULL, y = NULL) +
  theme_v2(9.5) + theme(legend.position = "top", axis.text.x = element_text(angle = 45, hjust = 1),
                         legend.margin = margin(0, 0, 0, 0))

blocks <- oos |> group_by(run) |> summarise(x0 = min(year) - 0.5, x1 = max(year) + 0.5, .groups = "drop") |>
  arrange(x0) |>   # chronological order (fold names sort as 1, 10, 2, ...)
  mutate(shade = row_number() %% 2 == 1)
annual <- function(d, lab) d |> group_by(site, year, modelVersion) |> summarise(obs = mean(obs), sim = mean(sim), .groups = "drop") |>
  group_by(year, modelVersion) |> summarise(obs = mean(obs), sim = mean(sim), .groups = "drop") |> mutate(series = lab)
ts <- bind_rows(annual(full, "Calibration"), annual(oos, "Block CV"))
pB <- ggplot(ts) +
  geom_rect(data = blocks |> filter(shade), aes(xmin = x0, xmax = x1, ymin = -Inf, ymax = Inf), fill = "grey93", inherit.aes = FALSE) +
  geom_line(data = ts |> filter(series == "Calibration"), aes(year, obs), colour = "black", linewidth = 0.5) +
  geom_point(data = ts |> filter(series == "Calibration"), aes(year, obs), colour = "black", size = 1) +
  geom_line(aes(year, sim, colour = modelVersion, linetype = series, alpha = series), linewidth = 0.6) +
  scale_colour_manual(values = COL, guide = "none") +
  scale_linetype_manual(values = c("Calibration" = "solid", "Block CV" = "dashed"), name = NULL) +
  scale_alpha_manual(values = c("Calibration" = 0.5, "Block CV" = 1), name = NULL) +
  facet_wrap(~modelVersion, ncol = 1) +
  scale_x_continuous(breaks = seq(1980, 2020, 5), expand = c(0.01, 0)) +
  labs(x = NULL, y = "Annual mean normalised seed\n(black: observed)") +
  theme_v2(9.5) + theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.1, "cm"))

figcv <- (pA / pB) + plot_layout(heights = c(0.8, 1.6)) + plot_annotation(tag_levels = "A")
ggsave(file.path(FIG_DIR, paste0("Figure_CV_v2", FIG_SUFFIX, ".png")), figcv, width = 6.7, height = 7.09, dpi = 500)
   # saved at printed size (fonts at their true size)