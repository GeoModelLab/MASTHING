# ═══════════════════════════════════════════════════════════════════════════════
# Calibrated parameters (v2) — Figure S6.1, Tables S6.2 / S6.3 and stability across CV folds
#   Figure S6.1: tree-level values (full-period calibration) of the parameters calibrated
#                on seeds, by model; horizontal lines = calibration bounds
#   Table S6.2 : site mean ± SD over trees, by model (seed step)
#   Table S6.3 : site values of the phenological parameters (step 1, NDVI)
#   Table S6.4 : stability: SD across the 5 CV folds within trees vs SD between trees
# Replaces Figures/Figure_parameters.R (calibration levels → full calibration + CV folds).
# ═══════════════════════════════════════════════════════════════════════════════
source("00_settings_v2.R")

params <- readRDS(file.path(DATA_DIR, "params.rds"))
read_bounds <- function(f) read.csv(f, strip.white = TRUE) |>
  filter(trimws(calibration) == "x") |>
  transmute(param = paste0(class, "_", parameter), min, max)
b_seed <- read_bounds(PAR_FILE); b_phen <- read_bounds(PHE_FILE)
ACR <- c(parEcodormancy_photoThermalThreshold = "ECO", parEndodormancy_chillingThreshold = "CHL",
         parGrowth_thermalThreshold = "GRO", parGreendown_thermalThreshold = "GRD",
         parSenescence_photoThermalThreshold = "SEN", parResources_lightUseEfficiency = "LUE",
         parResources_resourceBudgetFraction = "RBF", parResources_ringWidthConversionFactor = "RNG",
         parReproduction_floweringTime = "FLOt", parReproduction_floweringDuration = "FLOd",
         parReproduction_limitingPollinationPrecipitation = "POLp", parReproduction_reproductionThreshold = "REPthr")
acr <- function(x) coalesce(unname(ACR[x]), sub(".*_", "", x))
SEED_ORDER <- acr(b_seed$param)

seed <- params |> filter(run != "phenology", param %in% b_seed$param) |>
  mutate(acronym = factor(acr(param), levels = SEED_ORDER))
full <- seed |> filter(run == "full")

# ── Figure S6.1 ───────────────────────────────────────────────────────────────
bnd <- b_seed |> mutate(acronym = factor(acr(param), levels = SEED_ORDER))
pS6 <- ggplot(full, aes(modelVersion, value, colour = modelVersion)) +
  geom_hline(data = bnd, aes(yintercept = min), colour = "grey40", linewidth = 0.35) +
  geom_hline(data = bnd, aes(yintercept = max), colour = "grey40", linewidth = 0.35) +
  geom_jitter(width = 0.15, size = 0.6, alpha = 0.4) +
  stat_summary(fun.data = mean_sdl, fun.args = list(mult = 1), geom = "pointrange", colour = "black",
               size = 0.35, position = position_nudge(x = 0.3)) +
  scale_colour_manual(values = COL, guide = "none") +
  facet_wrap(~acronym, scales = "free_y", nrow = 2) +
  labs(x = NULL, y = "Calibrated value (trees)") +
  theme_v2(10) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(FIG_DIR, "Figure_S6_1_parameters_v2.png"), pS6, width = 6.7, height = 3.72, dpi = 500)
   # saved at printed size (fonts at their true size)
# share of trees at the calibration bounds (within 2% of the range)
at_bounds <- full |> left_join(b_seed, by = "param") |>
  mutate(edge = pmin(abs(value - min), abs(value - max)) < 0.02 * (max - min)) |>
  group_by(modelVersion, acronym) |> summarise(share_at_bounds = mean(edge), .groups = "drop")
write.csv(at_bounds, file.path(TAB_DIR, "TableS6_share_at_bounds_v2.csv"), row.names = FALSE)

# ── Table S6.2: site mean ± SD ────────────────────────────────────────────────
fmt <- function(m, s, v) { d <- if (v %in% c("RNG")) 4 else if (v %in% c("LUE", "RBF", "REPthr")) 2 else 1
  ifelse(is.na(s), formatC(m, digits = d, format = "f"), paste0(formatC(m, digits = d, format = "f"), " ± ", formatC(s, digits = d, format = "f"))) }
t62 <- full |> group_by(site, modelVersion, acronym) |>
  summarise(n = n(), m = mean(value), s = sd(value), .groups = "drop") |>
  mutate(cell = pmap_chr(list(m, s, as.character(acronym)), fmt)) |>
  select(site, modelVersion, n, acronym, cell) |>
  pivot_wider(names_from = acronym, values_from = cell) |> arrange(site, modelVersion)
write.csv(t62, file.path(TAB_DIR, "TableS6_2_seed_parameters_v2.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# ── Table S6.3: phenology (step 1) ────────────────────────────────────────────
t63 <- params |> filter(run == "phenology", param %in% b_phen$param) |>
  mutate(acronym = acr(param)) |> select(site, acronym, value) |>
  pivot_wider(names_from = acronym, values_from = value) |> arrange(site)
write.csv(t63, file.path(TAB_DIR, "TableS6_3_phenology_parameters_v2.csv"), row.names = FALSE)

# ── Table S6.4: stability across CV folds ─────────────────────────────────────
folds <- seed |> filter(grepl("^block", run))
if (nrow(folds)) {
  stab <- folds |> group_by(modelVersion, acronym, site, treeID) |>
    summarise(sd_within = sd(value), .groups = "drop") |>
    group_by(modelVersion, acronym) |>
    summarise(sd_within_folds = mean(sd_within, na.rm = TRUE), .groups = "drop") |>
    left_join(full |> group_by(modelVersion, acronym) |> summarise(sd_between_trees = sd(value), .groups = "drop"),
              by = c("modelVersion", "acronym")) |>
    left_join(b_seed |> mutate(acronym = factor(acr(param), levels = SEED_ORDER), range = max - min) |> select(acronym, range),
              by = "acronym") |>
    mutate(ratio_within_between = sd_within_folds / sd_between_trees,
           sd_within_rel_range = sd_within_folds / range)
  print(stab |> mutate(across(where(is.double), \(x) signif(x, 3))), n = Inf)
  write.csv(stab, file.path(TAB_DIR, "TableS6_4_parameter_stability_folds_v2.csv"), row.names = FALSE)
}
