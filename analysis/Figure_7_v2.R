# ═══════════════════════════════════════════════════════════════════════════════
# Figure 7 (v2) — CVp and reproductive failures over 10-year windows, tree level
#   A: CVp over time  B: proportion of failures over time (calibration run)
#   C: simulated vs observed CVp  D: simulated vs observed failures (one panel per model)
#   Table S9 (v2): window values and R² for calibration, block CV (out-of-sample)
#                  and split-period test.
# Windows (yr_hi − 10, yr_hi], yr_hi = 1990, 1995, …, 2025, as in Figures/Figure_7.R.
# ═══════════════════════════════════════════════════════════════════════════════
source("00_settings_v2.R")
library(ggrepel)
library(colorspace)

full <- readRDS(file.path(DATA_DIR, "seeds_full.rds"))
cv   <- read_cv()
sets <- list("Calibration" = full,
             "Block CV – out-of-sample" = cv |> filter(scheme == "block", dataPartition == "valid"),
             "Split-period – full series" = cv |> filter(scheme == "period"))

win <- imap_dfr(sets, \(d, nm) if (nrow(d)) d |> group_by(modelVersion) |>
                  group_modify(~cvp_windows(.x)) |> ungroup() |> mutate(set = nm, .before = 1))
win_r2 <- win |> group_by(set, modelVersion) |>
  summarise(R2_CVp = r2(cvRef, cvSim), R2_fail = r2(failRef, failSim),
            mean_CVp_sim = mean(cvSim), mean_CVp_obs = mean(cvRef), .groups = "drop")
print(win_r2 |> mutate(across(where(is.double), \(x) round(x, 2))))
write.csv(win,    file.path(TAB_DIR, "TableS9_CVp_failures_v2.csv"), row.names = FALSE)
write.csv(win_r2, file.path(TAB_DIR, "TableS9_CVp_failures_R2_v2.csv"), row.names = FALSE)

w <- win |> filter(set == "Calibration")
obs <- w |> filter(modelVersion == "RB")
theme_line <- theme_v2(10) + theme(legend.position = "top", legend.key.width = unit(0.9, "cm"))
line_panel <- function(ys, yo, ylab) {
  ggplot() +
    geom_line(data = w, aes(Period, .data[[ys]], colour = modelVersion), linewidth = 0.8) +
    geom_point(data = w, aes(Period, .data[[ys]], colour = modelVersion), size = 1.8) +
    geom_line(data = obs, aes(Period, .data[[yo]], linetype = "Observed"), colour = "black", linewidth = 0.8) +
    geom_point(data = obs, aes(Period, .data[[yo]]), colour = "black", size = 1.8) +
    scale_colour_manual(values = COL, name = NULL) +
    scale_linetype_manual(values = c("Observed" = "dashed"), name = NULL) +
    scale_x_continuous(breaks = seq(1990, 2020, 10)) +
    labs(x = NULL, y = ylab) + theme_line
}
pA <- line_panel("cvSim", "cvRef", expression(CV[p]))
pB <- line_panel("failSim", "failRef", "Prop. failures") + scale_y_continuous(labels = scales::percent_format(accuracy = 1))

scatter_row <- function(xv, yv, xl, yl, legend) {
  map(intersect(MODEL_LEVELS, as.character(unique(w$modelVersion))), function(m) {
    d <- w |> filter(modelVersion == m)
    ggplot(d, aes(.data[[xv]], .data[[yv]], colour = Period)) +
      geom_smooth(method = "lm", formula = y ~ x, colour = "black", linewidth = 0.5, se = FALSE) +
      geom_point(size = 2) +
      geom_text_repel(aes(label = Period), size = 2.5, colour = "grey30", show.legend = FALSE, seed = 1, min.segment.length = 0.2) +
      annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.3, size = 3.2,
               label = sprintf("R² = %.2f", r2(d[[xv]], d[[yv]]))) +
      scale_colour_gradient(low = lighten(COL[m], 0.5), high = darken(COL[m], 0.4), limits = range(w$Period), breaks = c(1990, 2005, 2020)) +
      facet_wrap(~modelVersion) + labs(x = xl, y = if (m == MODEL_LEVELS[1]) yl else NULL) +
      scale_x_continuous(breaks = scales::breaks_pretty(3)) +
      # same axis ranges for the three formulations (Reviewer 1, comment 18)
      coord_cartesian(xlim = range(w[[xv]]) + c(-1, 1) * 0.03 * diff(range(w[[xv]])),
                      ylim = range(w[[yv]]) + c(-1, 1) * 0.05 * diff(range(w[[yv]]))) +
      theme_v2(9.5) + theme(legend.position = "none")   # window labelled on the points
  }) |> wrap_plots(nrow = 1)
}
pC <- scatter_row("cvRef", "cvSim", expression("Observed " * CV[p]), expression("Simulated " * CV[p]), TRUE)
pD <- scatter_row("failRef", "failSim", "Observed prop. failures", "Simulated prop. failures", FALSE)
pC <- pC + plot_layout(axis_titles = "collect"); pD <- pD + plot_layout(axis_titles = "collect")

fig7 <- ((pA | pB) + plot_layout(guides = "collect") & theme(legend.position = "top")) /
  wrap_elements(full = pC) / wrap_elements(full = pD) +
  plot_layout(heights = c(1, 1, 1)) + plot_annotation(tag_levels = "A")
ggsave(file.path(FIG_DIR, "Figure_7_v2.png"), fig7, width = 6.7, height = 7.6, dpi = 500)
   # saved at printed size (fonts at their true size)