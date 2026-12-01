# ═══════════════════════════════════════════════════════════════════════════════
# Figure S5 / Table S7.2 (v2) — calibration levels: tree, site, country (calibration 1980–2022)
# Same metrics as Figure 4 for the three formulations calibrated with one parameter set per tree, per site
# (calib_v3_site) and for all trees (calib_v3_all; 10 simplex runs).
#   A: per-site R² (site-year means) by level and formulation, sites ordered as in Figure 4
#   B: R² of the annual values and weighted κ by level and formulation
# Output: figures/Figure_S5_levels_v2.png, tables/TableS7_2_levels_v2.csv
# ═══════════════════════════════════════════════════════════════════════════════
source("00_settings_v2.R")
read_level <- function(root, level) {
  f <- list.files(file.path(root, "full/outputsCalibrationSynth"), "\\.csv$", full.names = TRUE)
  if (!length(f)) return(NULL)
  rbindlist(lapply(f, fread, colClasses = list(character = "treeID")), fill = TRUE)[, level := level]
}
raw <- rbindlist(list(read_level(paste0(RUN_ROOT, "_site"), "Site"), read_level(paste0(RUN_ROOT, "_all"), "Country")), fill = TRUE)
if (!nrow(raw) && file.exists("extract_cf/synth_levels.csv"))
  raw <- fread("extract_cf/synth_levels.csv", colClasses = list(character = "treeID"))
if (!nrow(raw)) stop("no site- or country-level calibration outputs")
raw[, date := parse_runner_date(date)]
raw[, `:=`(year = year(date), pixel = trimws(pixel), treeID = trimws(treeID))]
setorder(raw, level, pixel, treeID, modelVersion, year, date)
raw <- raw[, .SD[.N], by = .(level, pixel, treeID, modelVersion, year)]
raw[referenceSeed >= 9999, referenceSeed := NA]
lv <- as_tibble(raw) |> filter(!is.na(referenceSeed), year <= 2022) |>
  transmute(level, site = pixel, treeID, modelVersion = recode_model(modelVersion), year, refSeed = referenceSeed, simSeed = simulatedSeed) |>
  group_by(level, site, treeID, modelVersion) |> mutate(obs = minmax(refSeed), sim = minmax(simSeed)) |> ungroup()
# same trees as the tree-level calibration
full <- readRDS(file.path(DATA_DIR, "seeds_full.rds")) |> mutate(level = "Tree")
lv <- lv |> semi_join(full, by = c("site", "treeID", "year"))
all <- bind_rows(full |> select(level, site, treeID, modelVersion, year, obs, sim), lv |> select(level, site, treeID, modelVersion, year, obs, sim)) |>
  mutate(level = factor(level, levels = c("Tree", "Site", "Country")))

tab <- all |> group_by(level, modelVersion) |> group_modify(~paper_metrics(.x)) |> ungroup()
print(tab |> mutate(across(where(is.double), \(x) round(x, 3))), width = Inf)
write.csv(tab, file.path(TAB_DIR, "TableS7_2_levels_v2.csv"), row.names = FALSE)

r2s <- all |> group_by(level, modelVersion) |> group_modify(~per_site_r2(.x)) |> ungroup() |> filter(is.finite(R2)) |>
  mutate(code = toupper(substr(site, 1, 3)))
ord <- r2s |> filter(level == "Tree", modelVersion == "RB x WC") |> arrange(desc(R2)) |> pull(code)
r2s <- r2s |> mutate(code = factor(code, levels = unique(c(ord, sort(unique(code))))))
pA <- ggplot(r2s, aes(code, R2, fill = modelVersion, alpha = level)) +
  geom_col(position = position_dodge(width = 0.85), width = 0.8) +
  scale_fill_manual(values = COL, guide = "none") +
  scale_alpha_manual(values = c(Tree = 1, Site = 0.6, Country = 0.3), name = "Calibration level") +
  facet_wrap(~modelVersion, ncol = 1) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), expand = c(0, 0)) +
  labs(x = NULL, y = expression("Per-site " * R^2)) +
  theme_v2(10) + theme(legend.position = "top")
pB <- tab |> select(level, modelVersion, `Median per-site R²` = R2_site_median, `Annual R²` = R2_annual, `Weighted κ` = kappa) |>
  pivot_longer(-c(level, modelVersion)) |>
  mutate(name = factor(name, levels = c("Median per-site R²", "Annual R²", "Weighted κ"))) |>
  ggplot(aes(level, value, colour = modelVersion, group = modelVersion)) +
  geom_line(linewidth = 0.8, position = position_dodge(width = 0.5)) + geom_point(size = 2.2, position = position_dodge(width = 0.5)) +
  # values not printed (overlapping): they are in Table S7.2 (Supplementary Data)

  scale_colour_manual(values = COL, name = NULL) +
  scale_y_continuous(limits = c(0, 1.02)) +
  facet_wrap(~name, nrow = 1) +
  labs(x = "Calibration level", y = NULL) +
  theme_v2(10) + theme(legend.position = "top", panel.spacing.x = unit(0.5, "cm"))
fig <- (pA / pB) + plot_layout(heights = c(2.2, 1)) + plot_annotation(tag_levels = "A")
ggsave(file.path(FIG_DIR, "Figure_S5_levels_v2.png"), fig, width = 6.7, height = 7.54, dpi = 500)
   # saved at printed size (fonts at their true size)