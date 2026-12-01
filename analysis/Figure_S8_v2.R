# ═══════════════════════════════════════════════════════════════════════════════
# Figure S8.1 (v2) — DBH by initial size class (A), NDVI seasonal profile (B) and
# NDVI time series (C); final tree-level parameters of RB×WC (ECO recalibrated on seeds).
# Also reports the NDVI fit after the phenology step (step 1, site level) and the
# effect of recalibrating ECO in step 2. Adapted from figure_Sx_dbhclass_4.R.
# ═══════════════════════════════════════════════════════════════════════════════
source("00_settings_v2.R")
MODEL_VER  <- "RB x WC"
USE_RECON  <- FALSE          # TRUE = reconstructed DBH (dbh_recon)
PERSIST_THR <- 0.80
CLASS_LEVELS <- c("< 60 cm", "60-80 cm", "80-100 cm", "100-120 cm", "> 120 cm")
CLASS_COLS <- setNames(c("#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00"), CLASS_LEVELS)
COL_SIM <- "#2a78d6"; COL_OBS <- "#52514e"

ad   <- readRDS(file.path(DATA_DIR, "annual_daily.rds")) |> filter(modelVersion == MODEL_VER)
ndvi <- readRDS(file.path(DATA_DIR, "ndvi_tree.rds"))    |> filter(modelVersion == MODEL_VER)
ref  <- fread(REF_FILE, colClasses = list(character = "treeid")) |> as_tibble() |>
  mutate(treeID = trimws(treeid), dbh_use = as.numeric(if (USE_RECON) dbh_recon else dbh)) |>
  filter(!is.na(dbh_use))

# ── A: DBH ────────────────────────────────────────────────────────────────────
var_trees <- ref |> arrange(site, treeID, year) |> group_by(site, treeID) |>
  summarise(sdd = if (n() > 1) sd(diff(dbh_use)) else 0, init = first(dbh_use), .groups = "drop") |>
  filter(sdd > 0.001) |>
  mutate(cls = factor(as.character(cut(init, c(0, 60, 80, 100, 120, Inf), labels = CLASS_LEVELS, right = FALSE)), levels = CLASS_LEVELS))
pairs <- inner_join(ad |> select(site, treeID, year, dbh_sim), ref |> select(site, treeID, year, dbh_use),
                    by = c("site", "treeID", "year")) |>
  inner_join(var_trees |> select(site, treeID, cls), by = c("site", "treeID"))
cov <- pairs |> count(site, treeID)
pairs <- pairs |> semi_join(cov |> filter(n >= PERSIST_THR * n_distinct(pairs$year)), by = c("site", "treeID"))
sim_c <- pairs |> group_by(year, cls) |> summarise(q25 = quantile(dbh_sim, .25), q50 = median(dbh_sim), q75 = quantile(dbh_sim, .75), .groups = "drop")
obs_c <- pairs |> group_by(year, cls) |> summarise(m = mean(dbh_use), s = sd(dbh_use), .groups = "drop")
last_year <- obs_c |> group_by(year) |> summarise(k = n_distinct(cls)) |> filter(k == max(k)) |> pull(year) |> max()
dbh_met <- pairs |> summarise(RMSE = sqrt(mean((dbh_sim - dbh_use)^2)), r = cor(dbh_sim, dbh_use), bias = mean(dbh_sim - dbh_use))
print(dbh_met)
dbh_cls <- pairs |> group_by(cls) |> summarise(trees = n_distinct(paste(site, treeID)), n = n(),
  RMSE = sqrt(mean((dbh_sim - dbh_use)^2)), bias = mean(dbh_sim - dbh_use), rel_bias = mean(dbh_sim - dbh_use) / mean(dbh_use))
print(dbh_cls)
write.csv(dbh_cls, file.path(TAB_DIR, "TableS8_DBH_fit_byClass_v2.csv"), row.names = FALSE)   # Table S8.1
pA <- ggplot() +
  geom_ribbon(data = sim_c |> filter(year <= last_year), aes(year, ymin = q25, ymax = q75, fill = cls), alpha = 0.2) +
  geom_line(data = sim_c |> filter(year <= last_year), aes(year, q50, colour = cls), linewidth = 0.5) +
  geom_errorbar(data = obs_c |> filter(year <= last_year), aes(year, ymin = m - s, ymax = m + s, colour = cls), width = 0.2, linewidth = 0.15) +
  geom_point(data = obs_c |> filter(year <= last_year), aes(year, m, colour = cls), shape = 23, size = 1.4) +
  scale_colour_manual(values = CLASS_COLS, name = "DBH class") + scale_fill_manual(values = CLASS_COLS, guide = "none") +
  guides(colour = guide_legend(nrow = 3)) +
  labs(x = NULL, y = if (USE_RECON) "DBH reconstructed (cm)" else "DBH (cm)") +
  theme_v2(10) + theme(legend.position = "top", legend.key.size = unit(0.3, "cm"), legend.text = element_text(size = 8))

# ── B, C: NDVI (mean across sites of the tree means) ──────────────────────────
nd <- ndvi |> group_by(site, date) |> summarise(sim = mean(ndvi_sim), obs = mean(ndvi_obs), .groups = "drop") |>
  mutate(doy = yday(date), year = year(date)) |> filter(year > 2003)
fit_txt <- function(x, y) sprintf("RMSE = %.3f  r = %.2f", sqrt(mean((x - y)^2)), cor(x, y))
doy <- nd |> group_by(doy) |> summarise(sm = mean(sim), ss = sd(sim), om = mean(obs), os = sd(obs), .groups = "drop")
pB <- ggplot(doy) +
  geom_ribbon(aes(doy, ymin = sm - ss, ymax = sm + ss), fill = COL_SIM, alpha = 0.2) +
  geom_line(aes(doy, sm, colour = "Simulated"), linewidth = 0.9) +
  geom_errorbar(aes(doy, ymin = om - os, ymax = om + os), colour = COL_OBS, width = 2.5, linewidth = 0.35, alpha = 0.5) +
  geom_point(aes(doy, om, colour = "Observed"), size = 1) +
  annotate("text", x = 363, y = Inf, hjust = 1, vjust = 1.3, size = 2.8, label = fit_txt(doy$sm, doy$om)) +
  scale_colour_manual(values = c(Simulated = COL_SIM, Observed = COL_OBS), name = NULL) +
  scale_x_continuous(breaks = c(1, 91, 182, 274), labels = c("Jan", "Apr", "Jul", "Oct")) +
  labs(x = "Day of year", y = "NDVI") + theme_v2(10) + theme(legend.position = "top")
ts <- nd |> group_by(date) |> summarise(sm = mean(sim), ss = sd(sim), om = mean(obs), .groups = "drop")
pC <- ggplot(ts) +
  geom_ribbon(aes(date, ymin = sm - ss, ymax = sm + ss), fill = COL_SIM, alpha = 0.18) +
  geom_line(aes(date, sm, colour = "Simulated"), linewidth = 0.35) +
  geom_point(aes(date, om, colour = "Observed"), size = 0.55, alpha = 0.65) +
  annotate("text", x = max(ts$date), y = Inf, hjust = 1, vjust = 1.3, size = 2.8, label = fit_txt(ts$sm, ts$om)) +
  scale_colour_manual(values = c(Simulated = COL_SIM, Observed = COL_OBS), name = NULL) +
  scale_x_date(date_breaks = "2 years", date_labels = "%Y") +
  labs(x = NULL, y = "NDVI") + theme_v2(10) + theme(legend.position = "top")
figS8 <- (pA | pB) / pC + plot_layout(heights = c(1.1, 1)) + plot_annotation(tag_levels = "A")
ggsave(file.path(FIG_DIR, "Figure_S8_1_v2.png"), figS8, width = 6.7, height = 4.47, dpi = 500)
   # saved at printed size (fonts at their true size)
# ── NDVI fit per site: after step 1 (site phenology) and with the final tree parameters ──
site_fit <- function(d) d |> group_by(site) |>
  summarise(r = cor(ndvi_sim, ndvi_obs), RMSE = sqrt(mean((ndvi_sim - ndvi_obs)^2)), .groups = "drop")
ph <- readRDS(file.path(DATA_DIR, "ndvi_pheno.rds")) |> filter(year(date) > 2003)
tab <- full_join(site_fit(ph) |> rename(r_step1 = r, RMSE_step1 = RMSE),
                 site_fit(ndvi |> filter(year(date) > 2003)) |> rename(r_final = r, RMSE_final = RMSE), by = "site")
print(tab)
write.csv(tab, file.path(TAB_DIR, "TableS8_NDVI_fit_perSite_v2.csv"), row.names = FALSE)
write.csv(dbh_met, file.path(TAB_DIR, "TableS8_DBH_fit_v2.csv"), row.names = FALSE)
