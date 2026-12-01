# ═══════════════════════════════════════════════════════════════════════════════
# Figure "predictive skill" (v2, draft) — out-of-sample evaluation shown on its own, against a reference
#   A: annual mean normalised seed production 1980–2022 (mean of site-year means): observed (grey bars) and
#      simulated (line), one row per formulation; left: split-period test (parameters calibrated on
#      1980–2001, validation 2002–2022 shaded); right: blocked cross-validation (every year predicted with
#      parameters calibrated without it). R² of the annual values on the predicted years.
#   B: out-of-sample metrics of the three formulations and of statistical models fitted to the same trees
#      and years (Table_benchmark_statistical_v2.R; run it first)
# Figure 4 then shows the goodness of fit over the calibration period only.
# ═══════════════════════════════════════════════════════════════════════════════
source("00_settings_v2.R")
cv <- read_cv()
if (!nrow(cv)) stop("no cross-validation outputs yet")

annual <- function(d) d |> group_by(site, year, modelVersion) |>
  summarise(obs = mean(obs), sim = mean(sim), nt = n(), .groups = "drop") |> filter(nt >= MIN_TREES_SITEYEAR) |>
  group_by(year, modelVersion) |> summarise(obs = mean(obs), sim = mean(sim), .groups = "drop")
SCH <- c("Split-period test (calibration 1980–2001)", "Blocked cross-validation (10 blocks)")
ts <- bind_rows(cv |> filter(scheme == "period") |> annual() |> mutate(scheme = SCH[1]),
                cv |> filter(scheme == "block", dataPartition == "valid") |> annual() |> mutate(scheme = SCH[2])) |>
  mutate(scheme = factor(scheme, levels = SCH))
r2s <- bind_rows(cv |> filter(scheme == "period", dataPartition == "valid") |> annual() |> mutate(scheme = SCH[1]),
                 cv |> filter(scheme == "block", dataPartition == "valid") |> annual() |> mutate(scheme = SCH[2])) |>
  group_by(scheme, modelVersion) |> summarise(lbl = sprintf("R² = %.2f", r2(obs, sim)), .groups = "drop") |>
  mutate(scheme = factor(scheme, levels = SCH))
shade <- tibble(scheme = factor(SCH[1], levels = SCH), xmin = 2001.5, xmax = 2022.5)

pA <- ggplot(ts, aes(year)) +
  geom_rect(data = shade, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf), inherit.aes = FALSE,
            fill = "#fff4d6") +
  geom_col(aes(y = obs), fill = "grey78", width = 0.8) +
  geom_line(aes(y = sim, colour = modelVersion), linewidth = 0.7) +
  geom_point(aes(y = sim, colour = modelVersion), size = 1.1) +
  geom_text(data = r2s, aes(x = 2022.3, y = 0.97, label = lbl), hjust = 1, vjust = 1, size = 3.1, inherit.aes = FALSE) +
  scale_colour_manual(values = COL, guide = "none") +
  scale_x_continuous(breaks = seq(1980, 2020, 10), expand = c(0.01, 0)) +
  scale_y_continuous(breaks = c(0, 0.5, 1), limits = c(0, 1), expand = c(0, 0)) +
  facet_grid(modelVersion ~ scheme) +
  labs(x = NULL, y = "Normalised seed production (annual mean)",
       caption = "Grey bars: observed; lines: simulated; shaded: validation years of the split-period test") +
  theme_v2(10) +
  theme(strip.text.y = element_text(angle = 0, face = "bold"), panel.spacing = unit(0.6, "lines"),
        plot.caption = element_text(size = 8.5, colour = "grey35", hjust = 0))

# ── B: out-of-sample metrics vs statistical benchmarks ───────────────────────
bf <- file.path(TAB_DIR, "Table_benchmark_statistical_v2.csv")
if (!file.exists(bf)) stop("run Table_benchmark_statistical_v2.R first")
MOD <- c("RB x WC", "RB + WC", "RB", "Stat. ΔT")   # ΔT + observed seed Y−1: in the table only
b <- read.csv(bf, check.names = FALSE) |>
  filter(!grepl("T\\(Y|observed seed", model)) |>
  mutate(set = if_else(grepl("^Block", set), "Blocked CV", "Split-period"),
         model = recode(model, "MASTHING RB" = "RB", "MASTHING RB + WC" = "RB + WC", "MASTHING RB x WC" = "RB x WC",
                        "Statistical: ΔT" = "Stat. ΔT", "Statistical: ΔT + observed seed Y−1" = "Stat. ΔT + seed Y−1")) |>
  select(set, model, `Per-site R²` = R2_site_median, `Annual R²` = R2_annual, `Weighted κ` = kappa) |>
  pivot_longer(-c(set, model)) |>
  mutate(model = factor(model, levels = rev(MOD)), name = factor(name, levels = c("Per-site R²", "Annual R²", "Weighted κ")),
         set = factor(set, levels = c("Split-period", "Blocked CV")))
FILL <- c(COL, "Stat. ΔT" = "grey45")
pB <- ggplot(b, aes(value, model, fill = model, alpha = set)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_text(aes(label = sprintf("%.2f", value), x = pmax(value, 0) + 0.02, group = set), position = position_dodge(width = 0.8),
            hjust = 0, size = 2.8, alpha = 1, colour = "grey20") +
  geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.3) +
  scale_fill_manual(values = FILL, guide = "none") +
  scale_alpha_manual(values = c("Split-period" = 0.5, "Blocked CV" = 1), name = NULL,
                     guide = guide_legend(reverse = TRUE, override.aes = list(fill = "grey30"))) +
  scale_x_continuous(limits = c(min(0, min(b$value)) - 0.02, 0.98), breaks = c(0, 0.25, 0.5, 0.75)) +
  facet_wrap(~name, nrow = 1) +
  labs(x = "Value on the withheld years", y = NULL) +
  theme_v2(10) + theme(legend.position = "top", panel.spacing = unit(1, "lines"), legend.key.size = unit(0.35, "cm"),
                       legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.1, "cm"))

pB2 <- if (exists("free", asNamespace("patchwork"))) patchwork::free(pB) else pB   # free: no alignment of the y axes
fig <- (pA / pB2) + plot_layout(heights = c(2.1, 1.25)) + plot_annotation(tag_levels = "A")
ggsave(file.path(FIG_DIR, paste0("Figure_skill_v2", FIG_SUFFIX, ".png")), fig, width = 6.7, height = 7.6, dpi = 500)
   # saved at printed size (fonts at their true size)