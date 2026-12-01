# ═══════════════════════════════════════════════════════════════════════════════
# Figure 5 (v2) — Classification (A) and time series (B–D), tree-level calibration
# Tables: overall and per-class classification metrics for calibration,
#         block CV (out-of-sample) and split-period test.
# Classes are assigned to tree-year values (n = tree-years), as in the original script.
# Replaces Figures/Figure_5.R (only the data source and the evaluation sets change).
# ═══════════════════════════════════════════════════════════════════════════════
source("00_settings_v2.R")
library(ggtext)

full <- readRDS(file.path(DATA_DIR, "seeds_full.rds"))
cv   <- read_cv()

per_class_metrics <- function(cm) {
  s <- sum(cm)
  map_dfr(seq_len(nrow(cm)), function(i) {
    TP <- cm[i, i]; FN <- sum(cm[i, ]) - TP; FP <- sum(cm[, i]) - TP; TN <- s - TP - FN - FP
    tibble(class = LABELS[i], n_obs = TP + FN,
           POD = if_else(TP + FN > 0, TP / (TP + FN), NA_real_),
           Specificity = if_else(TN + FP > 0, TN / (TN + FP), NA_real_),
           Precision = if_else(TP + FP > 0, TP / (TP + FP), NA_real_),
           F1 = if_else(TP + FP + FN > 0, 2 * TP / (2 * TP + FP + FN), NA_real_),
           CSI = if_else(TP + FN + FP > 0, TP / (TP + FN + FP), NA_real_))
  })
}
class_metrics <- function(d) {
  cm <- table(obs = classify(d$obs), sim = classify(d$sim))
  pc <- per_class_metrics(cm)
  list(overall = tibble(n = sum(cm), OA = sum(diag(cm)) / sum(cm), kappa_wt = wt_kappa(cm), MCC = mcc_multi(cm),
                        macro_POD = mean(pc$POD, na.rm = TRUE), macro_Spec = mean(pc$Specificity, na.rm = TRUE),
                        macro_Precision = mean(pc$Precision, na.rm = TRUE), macro_F1 = mean(pc$F1, na.rm = TRUE),
                        macro_CSI = mean(pc$CSI, na.rm = TRUE)),
       per_class = pc)
}
sets <- list("Calibration 1980–2022" = full,
             "Block CV – out-of-sample" = cv |> filter(scheme == "block", dataPartition == "valid"),
             "Split-period – validation 2002–2022" = cv |> filter(scheme == "period", dataPartition == "valid"))
res <- imap(sets, \(d, nm) if (nrow(d)) map(set_names(MODEL_LEVELS), \(m) class_metrics(filter(d, modelVersion == m))))
res <- compact(res)
supp_overall   <- imap_dfr(res, \(r, nm) imap_dfr(r, \(x, m) x$overall |> mutate(set = nm, modelVersion = m, .before = 1)))
supp_per_class <- imap_dfr(res, \(r, nm) imap_dfr(r, \(x, m) x$per_class |> mutate(set = nm, modelVersion = m, .before = 1)))
print(supp_overall |> mutate(across(where(is.double), \(x) round(x, 3))), width = Inf)
write.csv(supp_overall,   file.path(TAB_DIR, "TableS_classification_overall_v2.csv"),  row.names = FALSE)
write.csv(supp_per_class, file.path(TAB_DIR, "TableS_classification_perclass_v2.csv"), row.names = FALSE)

# ── A: confusion matrices (calibration) ───────────────────────────────────────
tree_yr <- full |> mutate(obs_cl = classify(obs), sim_cl = classify(sim))
cm_stats <- tree_yr |>
  count(modelVersion, obs_cl, sim_cl, .drop = FALSE) |>
  group_by(modelVersion, obs_cl) |>
  mutate(row_pct = if (sum(n) > 0) n / sum(n) * 100 else 0) |>
  ungroup() |>
  rowwise() |>
  mutate(fill_col = colorRampPalette(c("#f5f5f3", COL[as.character(modelVersion)]))(101)[round(row_pct) + 1]) |>
  ungroup()
lab_A <- supp_overall |> filter(set == "Calibration 1980–2022") |>
  mutate(lbl = sprintf("**%s**<br>κ = %.2f  OA = %.2f  MCC = %.2f", gsub(LAB_FROM, LAB_TO, modelVersion, fixed = TRUE), kappa_wt, OA, MCC)) |>
  select(modelVersion, lbl) |> deframe()
pA <- ggplot(cm_stats, aes(sim_cl, fct_rev(obs_cl))) +
  geom_tile(aes(fill = fill_col), colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.0f%%", row_pct), colour = row_pct > 55), size = 3) +
  facet_wrap(~modelVersion, labeller = labeller(modelVersion = lab_A)) +
  scale_fill_identity() +
  scale_colour_manual(values = c("FALSE" = "black", "TRUE" = "white"), guide = "none") +
  labs(x = "Simulated class", y = "Observed class") +
  theme_v2(10) + theme(strip.text = element_markdown(size = 8.5, face = "plain", lineheight = 1.3))

# ── B–D: time series (calibration) ────────────────────────────────────────────
sim_ts <- full |> group_by(site, treeID, modelVersion) |> complete(year = full_seq(year, 1)) |> ungroup()
obs_sy <- full |> filter(modelVersion == "RB x WC") |>              # observations are the same for all models
  group_by(site, year) |> summarise(obs = mean(obs), .groups = "drop")
ts_lbl <- map_chr(set_names(MODEL_LEVELS), function(m) {
  s <- full |> filter(modelVersion == m) |> group_by(year) |> summarise(v = median(sim), .groups = "drop")
  o <- obs_sy |> group_by(year) |> summarise(v = median(obs), .groups = "drop")
  x <- inner_join(s, o, by = "year", suffix = c("_s", "_o"))
  sprintf("**%s**   —   ME = %.2f  r = %.2f  RMSE = %.2f  Bias = %+.2f", gsub(LAB_FROM, LAB_TO, m, fixed = TRUE),
          1 - sum((x$v_s - x$v_o)^2) / sum((x$v_o - mean(x$v_o))^2), cor(x$v_s, x$v_o),
          sqrt(mean((x$v_s - x$v_o)^2)), mean(x$v_s - x$v_o))
})
q25_75 <- function(x) { x <- x[!is.na(x)]; data.frame(y = median(x), ymin = quantile(x, .25), ymax = quantile(x, .75)) }
pBCD <- ggplot() +
  geom_line(data = sim_ts, aes(year, sim, group = interaction(site, treeID), colour = modelVersion),
            alpha = 0.15, linewidth = 0.25) +
  stat_summary(data = sim_ts, aes(year, sim, fill = modelVersion), geom = "ribbon", fun.data = q25_75,
               alpha = 0.2, colour = NA) +
  stat_summary(data = sim_ts, aes(year, sim, colour = modelVersion), geom = "line", fun = median, linewidth = 0.4) +
  stat_summary(data = obs_sy |> crossing(modelVersion = factor(MODEL_LEVELS, levels = MODEL_LEVELS)),
               aes(year, obs), fun.data = median_hilow, geom = "pointrange",
               colour = "black", fill = NA, shape = 21, size = 0.4, linewidth = 0.25, stroke = 0.5) +
  geom_hline(yintercept = c(.25, .5, .75), linetype = "dotted", colour = "grey55", linewidth = 0.35) +
  scale_colour_manual(values = COL, guide = "none") + scale_fill_manual(values = COL, guide = "none") +
  scale_x_continuous(breaks = seq(1980, 2020, 5), limits = c(1979.5, 2022.5), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, .25, .5, .75, 1)) +
  facet_wrap(~modelVersion, ncol = 1, labeller = labeller(modelVersion = ts_lbl)) +
  labs(x = NULL, y = "Normalised seed production") +
  theme_v2(10) +
  theme(strip.text = element_markdown(size = 9, face = "plain"))

fig5 <- (pA / pBCD) + plot_layout(heights = c(1, 2.2)) + plot_annotation(tag_levels = "A")
ggsave(file.path(FIG_DIR, "Figure_5_v2.png"), fig5, width = 6.7, height = 7, dpi = 500)
   # saved at printed size (fonts at their true size)