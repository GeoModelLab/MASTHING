# ═══════════════════════════════════════════════════════════════════════════════
# Figure 6 (v2) — Weather cue × budget level, tree-level calibration only
# The original Figure_6.R read all files in outputsCalibration, i.e. it pooled the
# tree, site and country calibrations; here only the tree-level runs are used.
#   A: normalised simulated seed production vs weather cue, with y = a·b^WC fits
#      (RB×WC fitted separately for budget level below and above its median, BL_SPLIT; with the v3 code
#      the budget level of RB×WC rarely exceeds 0.5: 51 of 3958 tree-years)
#   B: GAM surface of normalised seed production over weather cue and budget level
# Weather cue and budget level are those of the end of year Y−1 (they set the
# investment of year Y). For RB (no cue) the cue of RB+WC of the same tree is shown,
# as in the original script. Normalisation: min–max per site and model (original).
# ═══════════════════════════════════════════════════════════════════════════════
source("00_settings_v2.R")
library(minpack.lm)
library(mgcv)
# Weather cue on the x axis of panel B for RB×WC:
#  "potential" = cue of the same tree-year without the budget cap (the RB+WC cue, 0–1), as in panel A;
#  "own"       = cue of RB×WC (capped by the budget level, so WC ≤ BL and the region WC > BL is empty:
#                the GAM surface is then extrapolated there and the pattern looks inverted).
HEAT_CUE <- "potential"  # cue without the budget cap (with "own" WC ≤ BL and the region WC > BL is empty, i.e. extrapolated)
MASK_DIST <- 0        # 0 = whole plane coloured, as in the first submission; 0.08 = blank far from data
BL_SPLIT <- "median"      # with the corrected carbon balance only 51 tree-years of RB×WC have BL ≥ 0.5

# POOL_LEVELS: tree-years of the three calibration levels together, as in the figure of the first submission
# (Figures/Figure_6.R read all the files in outputsCalibration); normalisation per site, model and level.
POOL_LEVELS <- FALSE   # FALSE: tree-level calibration only, as all the other results of the main text
ad <- readRDS(file.path(DATA_DIR, "annual_daily.rds")) |> mutate(level = "Tree")
if (POOL_LEVELS) {
  lv <- data.table::fread(file.path(DATA_DIR, "levels_annual_site_country.csv"), colClasses = list(character = "treeID"))
  lv <- lv[grepl("/calib_", file)]   # calibration runs only (the valid_ files repeat the same simulations)
  lv <- lv[, .(site, treeID, modelVersion, level, year, ripening)][
    lv[, .(site, treeID, modelVersion, level, year = year + 1L, wCue = wCue_year, budgetLevel = budgetLevel_end)],
    on = .(site, treeID, modelVersion, level, year)] |> as_tibble() |> mutate(modelVersion = recode_model(modelVersion))
  ad <- bind_rows(ad, lv)
}
ad <- ad |> filter(year >= 1980, year <= 2022)

wc_ref <- ad |> filter(modelVersion == "RB + WC") |> select(site, treeID, level, year, wCue_ref = wCue)
dd <- ad |>
  left_join(wc_ref, by = c("site", "treeID", "level", "year")) |>
  mutate(wCue_scatter = if_else(modelVersion %in% c("RB", "RB x WC"), wCue_ref, wCue),
         wCue_heat    = if_else(modelVersion == "RB" | (HEAT_CUE == "potential" & modelVersion == "RB x WC"), wCue_ref, wCue)) |>
  group_by(site, modelVersion, level) |>
  mutate(simSeed = minmax(ripening)) |>
  ungroup()
# upper limit of the budget-level axis in panel B: 99th percentile of the simulated budget level (RB, RB×WC)
BL_MAX <- 0.8   # budget-level axis 0–0.8
message(sprintf("panel B budget-level axis: 0–%.1f", BL_MAX))
bl_thr <- if (identical(BL_SPLIT, "median")) median(dd$budgetLevel[dd$modelVersion == "RB x WC"], na.rm = TRUE) else BL_SPLIT
message(sprintf("RB×WC budget-level split: %.3f", bl_thr))
dd <- dd |> mutate(bLevel = case_when(modelVersion == "RB x WC" & budgetLevel <  bl_thr ~ "Low BL",
                                      modelVersion == "RB x WC" & budgetLevel >= bl_thr ~ "High BL"))

# ── Fits y = a · b^WC ─────────────────────────────────────────────────────────
fit_one <- function(d) {
  f <- tryCatch(nlsLM(simSeed ~ a * b^wCue_scatter, data = d, start = list(a = 0.05, b = 10),
                      lower = c(a = -Inf, b = 1.001), control = nls.lm.control(maxiter = 200)),
                error = function(e) NULL)
  if (is.null(f)) return(tibble(a = NA_real_, b = NA_real_, n = nrow(d)))
  tibble(a = coef(f)[["a"]], b = coef(f)[["b"]], n = nrow(d))
}
fits <- dd |> filter(wCue_scatter > 0) |>
  mutate(fit_grp = coalesce(bLevel, as.character(modelVersion))) |>
  group_by(modelVersion, fit_grp) |> group_modify(~fit_one(.x)) |> ungroup()
print(fits)
write.csv(fits, file.path(TAB_DIR, "Table_Figure6_fits.csv"), row.names = FALSE)

rng <- dd |> filter(wCue_scatter > 0) |> group_by(modelVersion) |>
  summarise(x_lo = min(wCue_scatter), x_hi = max(wCue_scatter), .groups = "drop")
curves <- fits |> filter(!is.na(a)) |> left_join(rng, by = "modelVersion") |>
  mutate(curve = pmap(list(a, b, x_lo, x_hi), \(a, b, lo, hi) tibble(x = seq(lo, hi, length.out = 300), y = a * b^x))) |>
  select(modelVersion, fit_grp, curve) |> unnest(curve)
eq <- fits |> filter(!is.na(a)) |> left_join(rng, by = "modelVersion") |>
  mutate(lab = paste0("italic(y)==", round(a, 2), "%.%", round(b, 2), "^WC",
                      if_else(fit_grp %in% c("High BL", "Low BL"), paste0("~~(", sub(" ", "~", fit_grp), ")"), "")),
         x = x_lo + (x_hi - x_lo) * if_else(fit_grp %in% c("High BL", "Low BL"), 0.16, 0.18),
         y = if_else(fit_grp == "Low BL", 0.85, 0.97),
         x0 = x_lo + (x_hi - x_lo) * 0.01, x1 = x_lo + (x_hi - x_lo) * 0.14)

pA <- ggplot(dd |> filter(wCue_scatter > 0), aes(wCue_scatter, simSeed)) +
  geom_point(aes(colour = modelVersion), alpha = if (POOL_LEVELS) 0.1 else 0.18, size = if (POOL_LEVELS) 0.2 else 0.3, shape = 16) +
  geom_line(data = curves |> filter(!fit_grp %in% c("High BL", "Low BL")), aes(x, y, colour = modelVersion), linewidth = 0.75) +
  geom_line(data = curves |> filter(fit_grp %in% c("High BL", "Low BL")), aes(x, y, linetype = fit_grp),
            colour = COL["RB x WC"], linewidth = 0.75) +
  geom_segment(data = eq |> filter(fit_grp %in% c("High BL", "Low BL")),
               aes(x = x0, xend = x1, y = y, yend = y, linetype = fit_grp), colour = COL["RB x WC"], linewidth = 0.75) +
  geom_text(data = eq, aes(x, y, label = lab), parse = TRUE, hjust = 0, size = 2.8) +
  facet_wrap(~modelVersion, scales = "free_x") +
  scale_colour_manual(values = COL, guide = "none") +
  scale_linetype_manual(values = c("High BL" = "solid", "Low BL" = "dashed"), guide = "none") +
  coord_cartesian(ylim = c(0, 1), clip = "off") +
  scale_x_continuous(breaks = c(0, 0.5, 1)) +
  labs(x = "Weather cue", y = "Normalised seed production") +
  theme_v2(10) + theme(panel.spacing.x = unit(0.5, "cm"))

# ── GAM surface (skipped for a model whose budget level does not vary) ─────────

surface <- function(d, n = 150) {
  d <- d |> filter(!is.na(simSeed), !is.na(budgetLevel), !is.na(wCue_heat), wCue_heat >= 0)
  if (sd(d$budgetLevel) < 1e-6 || sd(d$wCue_heat) < 1e-6) {
    message("GAM skipped for ", unique(d$modelVersion), ": budget level or cue constant"); return(NULL)
  }
  fit <- gam(simSeed ~ s(wCue_heat, budgetLevel, k = 60), data = d, method = "REML")
  g <- expand.grid(wCue_heat = seq(min(d$wCue_heat), max(d$wCue_heat), length.out = n),
                   budgetLevel = seq(0, BL_MAX, length.out = n))
  g$simSeed <- pmax(0, pmin(1, predict(fit, newdata = g)))
  # no extrapolation: grid cells farther than MASK_DIST (unit square) from any simulated tree-year are left
  # blank (with the v3 code the budget level of RB+WC is 0 in 92% of the tree-years and that of RB×WC
  # rarely exceeds 0.5, so most of the upper part of the plane is not visited by the model)
  if (MASK_DIST > 0) g$simSeed[exclude.too.far(g$wCue_heat, g$budgetLevel, d$wCue_heat, d$budgetLevel, MASK_DIST)] <- NA
  g$modelVersion <- unique(d$modelVersion)
  g
}
sm <- dd |> group_split(modelVersion) |> map(surface) |> compact() |> bind_rows() |>
  mutate(modelVersion = factor(modelVersion, levels = MODEL_LEVELS))
# one colour scale per model (FILL_SCALE = "per_model"): the GAM surfaces of the three versions span
# different ranges, so a common 0–1 scale flattens RB+WC and RB×WC. Seeds are normalised per site and
# model (min–max), never across model versions.
FILL_SCALE <- "common"   # "common": same scale in the three panels (range of the pooled surfaces); or "per_model"
heat_panel <- function(m) {
  d <- sm |> filter(modelVersion == m)
  lim <- if (FILL_SCALE == "common") range(sm$simSeed, na.rm = TRUE) else range(d$simSeed, na.rm = TRUE)   # common scale over the range of the three surfaces
  ggplot(d, aes(wCue_heat, budgetLevel, fill = simSeed)) +
    geom_raster(interpolate = TRUE) +
    geom_contour(aes(z = simSeed), colour = "white", alpha = 0.45, linewidth = 0.2,
                 binwidth = diff(lim) / 20) +
    scale_fill_viridis_c(option = "inferno", limits = lim, name = NULL, na.value = "grey94",
                         breaks = scales::breaks_pretty(4),
                         guide = guide_colourbar(barwidth = unit(6, "cm"), barheight = unit(0.25, "cm"),
                                                 title = "Normalised seed production", title.position = "top",
                                                 title.hjust = 0.5)) +
    scale_x_continuous(expand = c(0, 0), breaks = c(0, 0.5, 1)) + scale_y_continuous(expand = c(0, 0), breaks = seq(0, 1, 0.2)) +
    labs(title = m, x = "Weather cue", y = if (m == MODEL_LEVELS[1]) "Budget level" else NULL) +
    theme_v2(10) +
    theme(legend.position = "top", plot.title = element_text(face = "bold", hjust = 0.5, size = 10),
          legend.margin = margin(0, 0, 0, 0))
}
pB <- wrap_plots(map(intersect(MODEL_LEVELS, as.character(unique(sm$modelVersion))), heat_panel), nrow = 1) +
  plot_layout(guides = if (FILL_SCALE == "common") "collect" else "keep") &
  theme(legend.position = "top")

fig6 <- (pA / wrap_elements(full = pB)) + plot_layout(heights = c(.8, 1)) + plot_annotation(tag_levels = "A")
ggsave(file.path(FIG_DIR, "Figure_6_v2.png"), fig6, width = 6.7, height = 5.9, dpi = 500)   # printed size: fonts at their true size

# share of tree-years with the budget below the reproduction threshold (BL = 0), per model
print(ad |> group_by(modelVersion) |> summarise(share_BL0 = mean(budgetLevel == 0, na.rm = TRUE)))
