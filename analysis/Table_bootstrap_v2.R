# ═══════════════════════════════════════════════════════════════════════════════
# Bootstrap confidence intervals of the main metrics (Reviewer 2, point e)
# Two-stage cluster bootstrap: sites resampled with replacement, then trees resampled with
# replacement within each resampled site; each tree keeps its complete series of years, so the
# temporal structure and the nesting of trees within sites are preserved. Duplicated sites/trees
# are relabelled so that they count as distinct units. The same resamples are used for the three
# formulations, so the differences between formulations are paired.
# Sets: calibration 1980–2022, block CV (withheld years, joined series), split-period validation
# 2002–2022, forecast 2023–2025 (tree level).
# Output: tables/TableS_bootstrap_metrics_v2.csv      (estimate, 2.5% and 97.5% per set, model, metric)
#         tables/TableS_bootstrap_differences_v2.csv  (paired differences between formulations)
# ═══════════════════════════════════════════════════════════════════════════════
source("00_settings_v2.R")
B    <- if (exists("BOOT_B_OVERRIDE")) BOOT_B_OVERRIDE else 1000
SEED <- 20261115
set.seed(SEED)

full <- readRDS(file.path(DATA_DIR, "seeds_full.rds"))
cv   <- read_cv()
sets <- list("Calibration 1980–2022" = full,
             "Block CV – withheld years" = cv |> filter(scheme == "block", dataPartition == "valid"),
             "Split-period – validation 2002–2022" = cv |> filter(scheme == "period", dataPartition == "valid"))
sets <- sets[map_int(sets, nrow) > 0]

# forecast (tree level), same normalisation as Figure 8 ("original" = per tree over the three models, 1980–2026)
fc_file <- file.path(DATA_DIR, "seeds_forecast.rds")
fc <- NULL
if (file.exists(fc_file)) {
  fc <- readRDS(fc_file)
  if ("level" %in% names(fc)) fc <- fc |> filter(level == "Tree")
  fc <- fc |> group_by(site, treeID) |> mutate(sim = minmax(simSeed)) |> ungroup() |>
    filter(year %in% 2023:2025, !is.na(obs))
}
forecast_metrics <- function(d) {
  sy <- d |> group_by(site, year) |> summarise(sim = median(sim), obs = median(obs), .groups = "drop")
  tibble(RMSE_siteyear = sqrt(mean((sy$sim - sy$obs)^2)), r_siteyear = cor(sy$sim, sy$obs),
         Bias_siteyear = mean(sy$sim - sy$obs))
}
calib_metrics <- function(d) paper_metrics(d) |> select(R2_site_median, R2_annual, RMSE_tree, kappa, MCC)

# one resample of the (site, tree) structure, shared by all sets and models
units <- bind_rows(map(c(sets, if (!is.null(fc)) list(fc)), \(d) distinct(d, site, treeID))) |> distinct()
draw <- function() {
  s <- sample(unique(units$site), replace = TRUE)
  imap_dfr(s, function(site_k, k) {
    tr <- units$treeID[units$site == site_k]
    tibble(site = site_k, treeID = sample(tr, length(tr), replace = TRUE),
           site_b = paste0("s", k)) |> mutate(tree_b = paste0(site_b, "_t", row_number()))
  })
}
apply_draw <- function(d, dr) {
  d |> inner_join(dr, by = c("site", "treeID"), relationship = "many-to-many") |>
    mutate(site = site_b, treeID = tree_b) |> select(-site_b, -tree_b)
}
by_model <- function(d, f) map_dfr(set_names(MODEL_LEVELS), \(m) f(filter(d, modelVersion == m)), .id = "modelVersion")

estimate <- function(dr = NULL) {
  out <- imap_dfr(sets, function(d, nm) {
    if (!is.null(dr)) d <- apply_draw(d, dr)
    by_model(d, calib_metrics) |> mutate(set = nm)
  })
  if (!is.null(fc)) {
    d <- if (is.null(dr)) fc else apply_draw(fc, dr)
    out <- bind_rows(out, by_model(d, forecast_metrics) |> mutate(set = "Forecast 2023–2025 (tree level)"))
  }
  out |> pivot_longer(-c(set, modelVersion), names_to = "metric", values_drop_na = TRUE)
}

message("point estimates ...")
est <- estimate()
message(sprintf("bootstrap: %d resamples ...", B))
t0 <- Sys.time()
boot <- map_dfr(seq_len(B), function(b) {
  if (b %% 100 == 0) message("  ", b, " / ", B, "  (", round(difftime(Sys.time(), t0, units = "mins"), 1), " min)")
  estimate(draw()) |> mutate(b = b)
})

ci <- boot |> group_by(set, modelVersion, metric) |>
  summarise(lo = quantile(value, .025, na.rm = TRUE), hi = quantile(value, .975, na.rm = TRUE),
            n_boot = sum(is.finite(value)), .groups = "drop")
tab <- est |> rename(estimate = value) |> left_join(ci, by = c("set", "modelVersion", "metric")) |>
  mutate(modelVersion = factor(modelVersion, levels = MODEL_LEVELS)) |> arrange(set, metric, modelVersion)

pairs <- list(c("RB x WC", "RB"), c("RB x WC", "RB + WC"), c("RB + WC", "RB"))
diffs <- function(x) map_dfr(pairs, function(p) {
  x |> filter(modelVersion %in% p) |> select(-any_of("b_dummy")) |>
    pivot_wider(names_from = modelVersion, values_from = value) |>
    transmute(across(-all_of(p)), comparison = paste(p[1], "-", p[2]), value = .data[[p[1]]] - .data[[p[2]]])
})
d_est  <- diffs(est)
d_boot <- diffs(boot)
d_tab <- d_est |> rename(difference = value) |>
  left_join(d_boot |> group_by(set, metric, comparison) |>
              summarise(lo = quantile(value, .025, na.rm = TRUE), hi = quantile(value, .975, na.rm = TRUE), .groups = "drop"),
            by = c("set", "metric", "comparison")) |>
  mutate(supported = lo > 0 | hi < 0) |> arrange(set, metric, comparison)

print(tab |> mutate(across(where(is.double), \(x) round(x, 3))), n = Inf, width = Inf)
print(d_tab |> mutate(across(where(is.double), \(x) round(x, 3))), n = Inf, width = Inf)
write.csv(tab,   file.path(TAB_DIR, "TableS_bootstrap_metrics_v2.csv"), row.names = FALSE)
write.csv(d_tab, file.path(TAB_DIR, "TableS_bootstrap_differences_v2.csv"), row.names = FALSE)
message(sprintf("done: %d resamples, seed %d, %.1f min", B, SEED, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
