# ═══════════════════════════════════════════════════════════════════════════════
# Supplementary tables (v2, final): S6.2 (parameters by site and level), S7.1 (per class by level),
# S7.2 (overall by level), S9.1 (windows by level), S10.1–S10.3 (forecast), S11.1–S11.3 (out-of-sample)
# Output: tables/supp/*.csv (cells already formatted as in the Supplementary Material)
# Needs: data/*.rds of calib_v3 (seeds_forecast.rds with the three levels), extract_cf/synth_levels.csv
#        and extract_cf/params_levels.csv (site- and country-level calibrations), tables written by
#        Figure_5/7/8, Table_benchmark_statistical and Table_bootstrap.
# ═══════════════════════════════════════════════════════════════════════════════
source("00_settings_v2.R")
OUT <- file.path(TAB_DIR, "supp"); dir.create(OUT, showWarnings = FALSE)
f3 <- function(x) formatC(x, digits = 3, format = "f")
MV <- c("RB" = "RB", "RB + WC" = "RB + WC", "RB x WC" = "RB × WC")

# ── levels (calibration 1980–2022), same trees as the tree level ─────────────
full <- readRDS(file.path(DATA_DIR, "seeds_full.rds")) |> mutate(level = "Tree")
raw <- fread("extract_cf/synth_levels.csv", colClasses = list(character = "treeID"))
raw[, date := parse_runner_date(date)]
raw[, `:=`(year = year(date), pixel = trimws(pixel), treeID = trimws(treeID))]
setorder(raw, level, pixel, treeID, modelVersion, year, date)
raw <- raw[, .SD[.N], by = .(level, pixel, treeID, modelVersion, year)]
raw[referenceSeed >= 9999, referenceSeed := NA]
lv <- as_tibble(raw) |> filter(!is.na(referenceSeed), year <= 2022) |>
  transmute(level, site = pixel, treeID, modelVersion = recode_model(modelVersion), year, refSeed = referenceSeed, simSeed = simulatedSeed) |>
  group_by(level, site, treeID, modelVersion) |> mutate(obs = minmax(refSeed), sim = minmax(simSeed)) |> ungroup() |>
  semi_join(full, by = c("site", "treeID", "year"))
all <- bind_rows(full |> select(level, site, treeID, modelVersion, year, obs, sim), lv |> select(level, site, treeID, modelVersion, year, obs, sim)) |>
  mutate(level = factor(level, levels = c("Tree", "Site", "Country")))
stopifnot(all(table(all$level) > 0))

# per class and overall classification by level
src5 <- readLines("Figure_5_v2.R"); i1 <- grep("^per_class_metrics", src5); i2 <- grep("^sets <- list", src5)
eval(parse(text = src5[i1:(i2 - 1)]))
res <- all |> group_by(level, modelVersion) |> group_map(\(d, k) { r <- class_metrics(d); list(k = k, r = r) })
s71 <- map_dfr(res, \(x) x$r$per_class |> mutate(level = x$k$level, modelVersion = x$k$modelVersion, .before = 1)) |>
  arrange(level, modelVersion) |>
  transmute(`Calibration` = as.character(level), `Model version` = MV[as.character(modelVersion)], Class = class, n_obs,
            POD = f3(POD), Specificity = f3(Specificity), Precision = f3(Precision), F1 = f3(F1), CSI = f3(CSI))
s72 <- map_dfr(res, \(x) x$r$overall |> mutate(level = x$k$level, modelVersion = x$k$modelVersion, .before = 1)) |>
  arrange(level, modelVersion) |>
  transmute(Calibration = as.character(level), Model = MV[as.character(modelVersion)], OA = f3(OA), `κ` = f3(kappa_wt), MCC = f3(MCC),
            POD = f3(macro_POD), Specificity = f3(macro_Spec), Precision = f3(macro_Precision), F1 = f3(macro_F1), CSI = f3(macro_CSI))
write.csv(s71, file.path(OUT, "S7_1.csv"), row.names = FALSE); write.csv(s72, file.path(OUT, "S7_2.csv"), row.names = FALSE)
# Table S7.2 extended (Reviewer 2, point d: single comparative table): R² and classification metrics by level
s72b <- all |> group_by(level, modelVersion) |> group_modify(~paper_metrics(.x)) |> ungroup() |> arrange(level, modelVersion) |>
  left_join(s91r2_pre <- all |> group_by(level, modelVersion) |> group_modify(~cvp_windows(.x)) |>
              summarise(R2_CVp = r2(cvRef, cvSim), .groups = "drop"), by = c("level", "modelVersion")) |>
  transmute(Calibration = as.character(level), Model = MV[as.character(modelVersion)],
            `Median per-site R²` = f3(R2_site_median), `Annual R²` = f3(R2_annual), RMSE = f3(RMSE_tree),
            OA = f3(OA), `κ` = f3(kappa), MCC = f3(MCC), `R² CVp` = formatC(R2_CVp, 2, format = "f"))
write.csv(s72b, file.path(OUT, "S7_2b.csv"), row.names = FALSE)

# windows by level
s91 <- all |> group_by(level, modelVersion) |> group_modify(~cvp_windows(.x)) |> ungroup() |>
  arrange(level, modelVersion, Period) |>
  transmute(`Calib. level` = as.character(level), `Model version` = MV[as.character(modelVersion)],
            Period = paste0(Period - 9, "–", pmin(Period, 2022)),
            CVp_sim = formatC(cvSim, 2, format = "f"), CVp_obs = formatC(cvRef, 2, format = "f"),
            Fail_sim = formatC(failSim, 2, format = "f"), Fail_obs = formatC(failRef, 2, format = "f"))
s91r2 <- all |> group_by(level, modelVersion) |> group_modify(~cvp_windows(.x)) |>
  summarise(R2_CVp = r2(cvRef, cvSim), R2_fail = r2(failRef, failSim), mean_CVp = mean(cvSim), mean_fail = mean(failSim), .groups = "drop")
print(s91r2)
write.csv(s91, file.path(OUT, "S9_1.csv"), row.names = FALSE); write.csv(s91r2, file.path(OUT, "S9_1_R2.csv"), row.names = FALSE)

# ── S6.2 parameters ──────────────────────────────────────────────────────────
srcP <- readLines("Figure_parameters_v2.R"); j1 <- grep("^read_bounds", srcP); j2 <- grep("^seed <- params", srcP)
eval(parse(text = srcP[j1:(j2 - 1)]))
params <- readRDS(file.path(DATA_DIR, "params.rds"))
tree_p <- params |> filter(run == "full", param %in% b_seed$param) |> mutate(acronym = acr(param), level = "Tree")
pl <- fread("extract_cf/params_levels.csv") |> as_tibble() |>
  filter(param %in% b_seed$param) |>
  mutate(level = if_else(level == "calib_v3_site", "Site", "Country"),
         site = if_else(level == "Site", sub("^calibParam_([^_]+)_single_.*", "\\1", file), "All sites"),
         modelVersion = recode_model(sub(".*_(RB|RB\\+WC|RBxWC)\\.csv$", "\\1", file)), acronym = acr(param), value = as.numeric(value))
fmtp <- function(m, s, v) { d <- if (v == "RNG") 4 else if (v %in% c("LUE", "RBF", "REPthr")) 2 else 1
  ifelse(is.na(s), formatC(m, digits = d, format = "f"), paste0(formatC(m, digits = d, format = "f"), " ± ", formatC(s, digits = d, format = "f"))) }
s62 <- bind_rows(tree_p |> group_by(site, level, modelVersion, acronym) |> summarise(m = mean(value), s = sd(value), .groups = "drop"),
                 pl |> group_by(site, level, modelVersion, acronym) |> summarise(m = mean(value), s = NA_real_, .groups = "drop")) |>
  mutate(cell = pmap_chr(list(m, s, acronym), fmtp), acronym = factor(acronym, levels = SEED_ORDER),
         level = factor(level, levels = c("Tree", "Site", "Country")), site = factor(site, levels = c(sort(unique(tree_p$site)), "All sites"))) |>
  select(site, level, modelVersion, acronym, cell) |> pivot_wider(names_from = acronym, values_from = cell) |>
  arrange(site, level, modelVersion) |>
  mutate(modelVersion = MV[as.character(modelVersion)], site = as.character(site), level = as.character(level))
s62 <- s62 |> group_by(site) |> mutate(site = if_else(row_number() == 1, site, "")) |> ungroup() |>
  mutate(level = if_else(level == lag(level, default = ""), "", level))
s62 <- s62 |> select(Site = site, `Calib. level` = level, `Model version` = modelVersion, all_of(SEED_ORDER))
write.csv(s62, file.path(OUT, "S6_2.csv"), row.names = FALSE)

# ── S10: forecast ────────────────────────────────────────────────────────────
ss <- read.csv(file.path(TAB_DIR, "TableS3_evaluation_sample_size_v2.csv"), check.names = FALSE)
write.csv(ss, file.path(OUT, "S10_1.csv"), row.names = FALSE)
fo <- read.csv(file.path(TAB_DIR, "metrics_forecast_overall_v2.csv")) |>
  filter(level %in% c("Tree", "Site", "Country"), !grepl("^Climatology", modelVersion)) |>
  mutate(level = factor(level, levels = c("Tree", "Site", "Country")), modelVersion = recode(modelVersion, "RB x WC" = "RB × WC")) |>
  arrange(level) |>
  transmute(`Calibration` = as.character(level), Model = modelVersion, RMSE = f3(RMSE), Bias = f3(Bias))
write.csv(fo, file.path(OUT, "S10_2.csv"), row.names = FALSE)
fy <- read.csv(file.path(TAB_DIR, "metrics_forecast_perYear_v2.csv")) |> filter(level == "Tree", !grepl("^Climatology", modelVersion)) |>
  mutate(modelVersion = recode(modelVersion, "RB x WC" = "RB × WC")) |>
  transmute(Year = year, Model = modelVersion, `Site-years` = n, RMSE = f3(RMSE), Bias = f3(Bias))
write.csv(fy, file.path(OUT, "S10_3.csv"), row.names = FALSE)

# ── S11: out-of-sample, bootstrap ────────────────────────────────────────────
bm <- read.csv(file.path(TAB_DIR, "TableS_bootstrap_metrics_v2.csv"), check.names = FALSE)
ci <- function(e, l, h, d = 2) sprintf(paste0("%.", d, "f [%.", d, "f, %.", d, "f]"), e, l, h)
SET_ORDER <- c("Calibration 1980–2022", "Block CV – withheld years", "Split-period – validation 2002–2022")
s111 <- bm |> filter(set %in% SET_ORDER, metric %in% c("R2_site_median", "R2_annual", "RMSE_tree", "kappa", "MCC")) |>
  mutate(cell = ci(estimate, lo, hi), metric = factor(metric, levels = c("R2_site_median", "R2_annual", "RMSE_tree", "kappa", "MCC")),
         set = factor(set, levels = SET_ORDER)) |>
  select(set, modelVersion, metric, cell) |> pivot_wider(names_from = metric, values_from = cell) |> arrange(set, modelVersion) |>
  transmute(Set = as.character(set), Model = MV[modelVersion], `Median per-site R²` = R2_site_median, `Annual R²` = R2_annual,
            `RMSE` = RMSE_tree, `κ` = kappa, MCC)
write.csv(s111, file.path(OUT, "S11_1.csv"), row.names = FALSE)
bd <- read.csv(file.path(TAB_DIR, "TableS_bootstrap_differences_v2.csv"), check.names = FALSE)
s112 <- bd |> filter(metric %in% c("R2_site_median", "R2_annual", "RMSE_tree", "kappa", "MCC", "RMSE_siteyear")) |>
  mutate(cell = paste0(ci(difference, lo, hi), if_else(supported, "*", "")),
         set = factor(set, levels = c(SET_ORDER, "Forecast 2023–2025 (tree level)")),
         metric = factor(metric, levels = c("R2_site_median", "R2_annual", "RMSE_tree", "kappa", "MCC", "RMSE_siteyear"),
                         labels = c("Median per-site R²", "Annual R²", "RMSE", "κ", "MCC", "RMSE (site-year medians)"))) |>
  select(set, metric, comparison, cell) |> pivot_wider(names_from = comparison, values_from = cell) |> arrange(set, metric) |>
  mutate(set = as.character(set), metric = as.character(metric)) |>
  rename(Set = set, Metric = metric) |> rename_with(\(x) gsub(" x ", " × ", x))
write.csv(s112, file.path(OUT, "S11_2.csv"), row.names = FALSE)
bs <- read.csv(file.path(TAB_DIR, "Table_benchmark_statistical_v2.csv"), check.names = FALSE) |>
  mutate(model = gsub(" x ", " × ", model)) |>
  transmute(Set = set, Model = model, `Median per-site R²` = f3(R2_site_median), `Annual R²` = f3(R2_annual), RMSE = f3(RMSE_tree),
            `κ` = f3(kappa), MCC = f3(MCC))
write.csv(bs, file.path(OUT, "S11_3.csv"), row.names = FALSE)
message("done")

# ── S6.3 bounds and share at bounds, S6.4 stability, S8.1 DBH by class, S9.2 R² by level ──
ab <- read.csv(file.path(TAB_DIR, "TableS6_share_at_bounds_v2.csv")) |>
  mutate(cell = sprintf("%.0f%%", 100 * share_at_bounds)) |> select(modelVersion, acronym, cell) |>
  pivot_wider(names_from = modelVersion, values_from = cell)
s63 <- b_seed |> mutate(acronym = acr(param)) |> left_join(ab, by = "acronym") |>
  mutate(acronym = factor(acronym, levels = SEED_ORDER)) |> arrange(acronym) |>
  transmute(Parameter = as.character(acronym), `Lower bound` = format(min, drop0trailing = TRUE), `Upper bound` = format(max, drop0trailing = TRUE),
            `At bounds, RB` = RB, `At bounds, RB + WC` = `RB + WC`, `At bounds, RB × WC` = `RB x WC`)
write.csv(s63, file.path(OUT, "S6_3.csv"), row.names = FALSE)
st <- read.csv(file.path(TAB_DIR, "TableS6_4_parameter_stability_folds_v2.csv")) |>
  mutate(cell = sprintf("%.2f", ratio_within_between)) |> select(modelVersion, acronym, cell) |>
  pivot_wider(names_from = modelVersion, values_from = cell) |>
  mutate(acronym = factor(acronym, levels = SEED_ORDER)) |> arrange(acronym) |>
  rename(Parameter = acronym, `RB × WC` = `RB x WC`) |> mutate(Parameter = as.character(Parameter))
write.csv(st, file.path(OUT, "S6_4.csv"), row.names = FALSE)
dc <- read.csv(file.path(TAB_DIR, "TableS8_DBH_fit_byClass_v2.csv")) |>
  transmute(`Initial DBH class` = cls, Trees = trees, `Tree-years` = n, `RMSE (cm)` = sprintf("%.2f", RMSE), `Bias (cm)` = sprintf("%.2f", bias))
write.csv(dc, file.path(OUT, "S8_1.csv"), row.names = FALSE)
s92 <- s91r2 |> arrange(level, modelVersion) |>
  transmute(`Calib. level` = as.character(level), `Model version` = MV[as.character(modelVersion)],
            `R² CVp` = sprintf("%.2f", R2_CVp), `R² failures` = sprintf("%.2f", R2_fail),
            `Mean CVp (sim.)` = sprintf("%.2f", mean_CVp), `Mean failures (sim.)` = sprintf("%.2f", mean_fail))
write.csv(s92, file.path(OUT, "S9_2.csv"), row.names = FALSE)
message("done 2")
