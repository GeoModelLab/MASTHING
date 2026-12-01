# ═══════════════════════════════════════════════════════════════════════════════
# Figure 4 (v2) — Model performance, tree-level calibration
#   A: per-site R² (site-year means), calibration 1980–2022
#   B: site-year means, calibration
#   C: annual means across sites, calibration
#   (out-of-sample evaluation: Figure_skill_v2.R)
#   Table: paper metrics for calibration, block CV (out-of-sample), CV in-sample,
#          split-period test (validation 2002–2022) and its calibration 1980–2001
# Replaces Figures/Figure_4.R (calibration levels → evaluation type).
# ═══════════════════════════════════════════════════════════════════════════════
source("00_settings_v2.R")
# out-of-sample points in panel A: "joined" = per-site R² on the joined withheld blocks (blocked CV);
# "within" = per-site R² within each block, averaged over blocks (4–5 years per block: inflated, see text)
A_CV   <- if (exists("A_CV_OVERRIDE")) A_CV_OVERRIDE else "joined"
SHOW_D <- if (exists("SHOW_D_OVERRIDE")) SHOW_D_OVERRIDE else TRUE   # panel D: budget level on 31 December

full <- readRDS(file.path(DATA_DIR, "seeds_full.rds"))
cv   <- read_cv()
oos  <- cv |> filter(scheme == "block", dataPartition == "valid")   # each tree-year from the fold where it was left out

eval_df <- bind_rows(full |> mutate(eval = "Calibration"),
                     oos  |> mutate(eval = "Cross-validation")) |>
  mutate(eval = factor(eval, levels = EVAL_LEVELS))

# ── Metrics table ──────────────────────────────────────────────────────────────
sets <- list(
  "Calibration 1980–2022"              = full,
  "Block CV – out-of-sample"           = oos,
  "Block CV – in-sample"               = cv |> filter(scheme == "block", dataPartition == "calib"),
  "Split-period – calibration 1980–2001" = cv |> filter(scheme == "period", dataPartition == "calib"),
  "Split-period – validation 2002–2022"  = cv |> filter(scheme == "period", dataPartition == "valid"))
metrics <- imap_dfr(sets, \(d, nm) if (nrow(d)) d |> group_by(modelVersion) |>
                      group_modify(~paper_metrics(.x)) |> ungroup() |> mutate(set = nm, .before = 1))
print(metrics |> mutate(across(where(is.double), \(x) round(x, 3))), n = Inf, width = Inf)
write.csv(metrics, file.path(TAB_DIR, paste0("Table_metrics_calibration_cv", FIG_SUFFIX, ".csv")), row.names = FALSE)

# sensitivity: site-year means only for years with at least 3 observed trees
metrics_min3 <- imap_dfr(sets, \(d, nm) if (nrow(d)) d |> group_by(modelVersion) |>
                           group_modify(~paper_metrics(.x, min_trees = 3)) |> ungroup() |> mutate(set = nm, .before = 1))
write.csv(metrics_min3, file.path(TAB_DIR, "Table_metrics_calibration_cv_min3trees.csv"), row.names = FALSE)
r2_min3 <- full |> group_by(modelVersion) |> group_modify(~left_join(per_site_r2(.x), per_site_r2(.x, min_trees = 3),
                                                                     by = "site", suffix = c("_all", "_min3trees"))) |> ungroup()
write.csv(r2_min3, file.path(TAB_DIR, "Table_R2_perSite_min3trees.csv"), row.names = FALSE)

# per-fold out-of-sample metrics (supplementary) and their mean across folds: within a fold all
# predictions come from one parameter set per tree, so this summary is free of the level shifts
# introduced by stitching five differently calibrated (and normalised) blocks into one series
per_fold <- oos |> group_by(run, modelVersion) |> group_modify(~paper_metrics(.x)) |> ungroup()
write.csv(per_fold, file.path(TAB_DIR, "Table_metrics_perFold.csv"), row.names = FALSE)
MIN_TREES_FOLD <- 10
fold_mean <- per_fold |> filter(n_trees >= MIN_TREES_FOLD) |> group_by(modelVersion) |>
  summarise(n_folds = n(), across(c(n, R2_site_median, R2_annual, RMSE_tree, OA, kappa, MCC), \(x) mean(x, na.rm = TRUE)),
            .groups = "drop") |>
  mutate(set = "Block CV – mean within blocks", .before = 1)
metrics <- bind_rows(metrics, fold_mean)
print(fold_mean |> mutate(across(where(is.double), \(x) round(x, 3))), width = Inf)
write.csv(metrics, file.path(TAB_DIR, paste0("Table_metrics_calibration_cv", FIG_SUFFIX, ".csv")), row.names = FALSE)

# ── A: per-site R² (calibration) ───────────────────────────────────────────────
# The figure shows the goodness of fit over the calibration period only; the out-of-sample evaluation
# (split-period test, blocked cross-validation, statistical benchmarks) is shown in Figure_skill_v2.R.
# Sites (three-letter codes) ordered from the highest to the lowest R² of RB×WC; dashed lines = medians (in the legend);
# error bars = 95% bootstrap interval over the trees of the site.
r2_site <- full |> group_by(modelVersion) |> group_modify(~per_site_r2(.x)) |> ungroup() |> filter(is.finite(R2)) |>
  mutate(code = toupper(substr(site, 1, 3)))
# 95% interval of each per-site R²: bootstrap of the trees of the site (each tree with all its years), 500 resamples
set.seed(20261115)
B_SITE <- 500
dt_full <- as.data.table(full)[is.finite(obs) & is.finite(sim)]
boot_site <- dt_full[, {
  trees <- unique(treeID)
  r <- vapply(seq_len(B_SITE), function(b) {
    tb <- data.table(treeID = sample(trees, length(trees), replace = TRUE))[, k := .I]
    x <- .SD[tb, on = "treeID", allow.cartesian = TRUE]
    y <- x[, .(o = mean(obs), s = mean(sim), nt = .N), by = year][nt >= MIN_TREES_SITEYEAR]
    r2(y$o, y$s)
  }, numeric(1))
  .(lo = quantile(r, 0.025, na.rm = TRUE), hi = quantile(r, 0.975, na.rm = TRUE))
}, by = .(site, modelVersion), .SDcols = c("treeID", "year", "obs", "sim")]
r2_site <- r2_site |> left_join(as_tibble(boot_site), by = c("site", "modelVersion"))
# out-of-sample per-site R² of the same site (blocked cross-validation)
r2_oos <- if (A_CV == "within") {
  oos |> group_by(run, modelVersion) |> group_modify(~per_site_r2(.x)) |> ungroup() |>
    group_by(modelVersion, site) |> summarise(R2_cv = mean(R2, na.rm = TRUE), .groups = "drop")
} else oos |> group_by(modelVersion) |> group_modify(~per_site_r2(.x)) |> ungroup() |> rename(R2_cv = R2)
r2_site <- r2_site |> left_join(r2_oos, by = c("site", "modelVersion")) |> mutate(R2_cv = pmax(R2_cv, 0))
write.csv(r2_site, file.path(TAB_DIR, paste0("Table_R2_perSite_calibration", FIG_SUFFIX, ".csv")), row.names = FALSE)
ord <- r2_site |> filter(modelVersion == "RB x WC") |> arrange(desc(R2)) |> pull(code)
r2_site <- r2_site |> mutate(code = factor(code, levels = unique(c(ord, sort(unique(code))))))
med_A <- r2_site |> group_by(modelVersion) |> summarise(med = median(R2), .groups = "drop") |>
  mutate(lbl = sprintf("median %.2f", med))
pA <- ggplot(r2_site, aes(code, R2, fill = modelVersion)) +
  geom_hline(data = med_A, aes(yintercept = med, colour = modelVersion), linetype = "dashed", linewidth = 0.5,
             show.legend = FALSE) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_errorbar(aes(ymin = lo, ymax = hi, group = modelVersion), position = position_dodge(width = 0.8),
                width = 0.25, linewidth = 0.35, colour = "grey25") +
  geom_point(aes(y = R2_cv, group = modelVersion, shape = "cv"), position = position_dodge(width = 0.8),
             size = 2, fill = "white", colour = "black", stroke = 0.6) +
  scale_shape_manual(values = c(cv = 21), name = NULL,
                     labels = c(cv = if (A_CV == "within") "Withheld years (mean within CV blocks)" else "Withheld years (blocked CV)")) +
  scale_fill_manual(values = COL, name = NULL,
                    labels = setNames(sprintf("%s (median %.2f)", med_A$modelVersion, med_A$med), med_A$modelVersion)) +
  scale_colour_manual(values = COL, guide = "none") +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1), expand = c(0, 0)) +
  labs(x = NULL, y = expression("Per-site " * R^2)) +
  guides(fill = guide_legend(order = 1), shape = guide_legend(order = 2)) +
  theme_v2(9.5) + theme(legend.position = "top", legend.key.size = unit(0.35, "cm"), legend.box = "vertical",
                         legend.spacing.y = unit(0.05, "cm"), legend.margin = margin(0, 0, 0, 0))

# ── B: site-year means (calibration) ──────────────────────────────────────────
sy <- full |> group_by(site, year, modelVersion) |>
  summarise(obs = mean(obs), sim = mean(sim), nt = n(), .groups = "drop") |> filter(nt >= MIN_TREES_SITEYEAR)
pB <- ggplot(sy, aes(obs, sim, colour = modelVersion)) +
  geom_abline(linetype = "longdash", colour = "grey60", linewidth = 0.4) +
  geom_point(size = 0.8, alpha = 0.35) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 1.1) +
  scale_colour_manual(values = COL, guide = "none") +
  scale_x_continuous(breaks = c(0, 0.5, 1)) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  facet_wrap(~modelVersion) +
  labs(x = "Observed seed (normalised)", y = "Simulated seed (normalised)") +
  theme_v2(9.5) + theme(panel.spacing.x = unit(0.6, "cm"))

# ── C: annual means across sites (calibration) ────────────────────────────────
yr <- full |> group_by(site, year, modelVersion) |>
  summarise(obs = mean(obs), sim = mean(sim), nt = n(), .groups = "drop") |> filter(nt >= MIN_TREES_SITEYEAR) |>
  group_by(year, modelVersion) |> summarise(obs = mean(obs), sim = mean(sim), .groups = "drop")
yr_cv <- oos |> group_by(site, year, modelVersion) |>
  summarise(obs = mean(obs), sim = mean(sim), nt = n(), .groups = "drop") |> filter(nt >= MIN_TREES_SITEYEAR) |>
  group_by(year, modelVersion) |> summarise(obs = mean(obs), sim = mean(sim), .groups = "drop")
lab_C <- yr |> group_by(modelVersion) |> summarise(cal = r2(obs, sim), .groups = "drop") |>
  left_join(yr_cv |> group_by(modelVersion) |> summarise(cv = r2(obs, sim), .groups = "drop"), by = "modelVersion") |>
  mutate(lbl = sprintf("Cal. R² = %.2f\nCV R² = %.2f", cal, cv))
pC <- ggplot(yr, aes(obs, sim, colour = modelVersion)) +
  geom_abline(linetype = "longdash", colour = "grey60", linewidth = 0.4) +
  geom_point(size = 1.6) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 1) +
  geom_text(data = lab_C, aes(x = 0.02, y = 1, label = lbl), hjust = 0, vjust = 1, size = 2.8, lineheight = 0.95,
            colour = "grey20", inherit.aes = FALSE) +
  scale_colour_manual(values = COL, guide = "none") +
  scale_x_continuous(breaks = c(0, 0.5, 1)) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  facet_wrap(~modelVersion) +
  labs(x = "Observed seed (normalised, annual mean)", y = "Simulated seed (normalised)") +
  theme_v2(9.5) + theme(panel.spacing.x = unit(0.6, "cm"))

# ── D: budget level on 31 December (all tree-years, calibration) ──────────────
pD <- NULL
if (SHOW_D && file.exists(file.path(DATA_DIR, "annual_daily.rds"))) {
  bl <- readRDS(file.path(DATA_DIR, "annual_daily.rds")) |> filter(is.finite(budgetLevel)) |>
    mutate(cl = cut(budgetLevel, c(-Inf, 0.001, 0.25, 0.5, Inf), labels = c("0", "< 0.25", "0.25–0.5", "> 0.5"))) |>
    count(modelVersion, cl) |> group_by(modelVersion) |> mutate(p = n / sum(n)) |> ungroup()
  pD <- ggplot(bl, aes(p, fct_rev(modelVersion), fill = fct_rev(cl))) +
    geom_col(width = 0.65, colour = "white", linewidth = 0.3) +
    geom_text(data = bl |> filter(cl == "0", p > 0.08), aes(x = p / 2, label = scales::percent(p, 1)),
              colour = "white", size = 3, fontface = "bold") +
    scale_fill_manual(values = c("0" = "grey20", "< 0.25" = "grey50", "0.25–0.5" = "grey72", "> 0.5" = "grey88"),
                      name = "Budget level, 31 Dec\n(0 = exhausted)", guide = guide_legend(reverse = TRUE, nrow = 2, title.position = "top")) +
    scale_x_continuous(labels = scales::percent, breaks = c(0, 0.5, 1), expand = c(0, 0)) +
    labs(x = "Share of tree-years", y = NULL) +
    theme_v2(9.5) + theme(legend.position = "top", legend.key.size = unit(0.3, "cm"), legend.text = element_text(size = 8),
                       legend.title = element_text(size = 8), legend.margin = margin(0, 0, 0, 0),
                       legend.justification = "right", plot.margin = margin(3, 12, 3, 5))
}
pD2 <- if (!is.null(pD) && exists("free", asNamespace("patchwork"))) patchwork::free(pD) else pD   # legend above D without pushing C down
bottom <- if (is.null(pD)) pC else (pC | pD2) + plot_layout(widths = c(3, 1.25))
fig4 <- (pA / pB / bottom) + plot_layout(heights = c(0.8, 0.8, 0.8)) + plot_annotation(tag_levels = "A")
ggsave(file.path(FIG_DIR, paste0("Figure_4_v2", FIG_SUFFIX, ".png")), fig4, width = 6.7, height = 8.3, dpi = 500)
   # saved at printed size (fonts at their true size)