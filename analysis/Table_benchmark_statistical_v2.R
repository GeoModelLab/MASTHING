# ═══════════════════════════════════════════════════════════════════════════════
# Statistical benchmark for the out-of-sample evaluation (Reviewer 2, point a) — exploratory
# Same trees, same withheld years (blocked CV and split-period test) and same metrics as MASTHING.
# For each tree and calibration subset, linear models of normalised seed production fitted on the
# calibration years and used to predict the withheld years (predictions clipped to [0, 1]):
#   dT        : obs_t ~ ΔT_t                       (weather cue only: ΔT = Tmax(DOY 172–212, Y−1) − Tmax(Y−2))
#   dT+T1     : obs_t ~ T_{t−1}                    (absolute post-solstice temperature of Y−1, as in "T1" models)
#   dT+lag    : obs_t ~ ΔT_t + obs_{t−1}           (one-step-ahead: uses the OBSERVED seed of the previous year,
#                                                   information that MASTHING does not use)
# The metrics are computed exactly as for MASTHING (paper_metrics, joined withheld blocks).
# Output: tables/Table_benchmark_statistical_v2.csv
# ═══════════════════════════════════════════════════════════════════════════════
source("00_settings_v2.R")
WEATHER_DIR <- file.path(NET6, "../../../../../era5")      # same ERA5 files used by the runner

cv <- read_cv()
if (!nrow(cv)) stop("no cross-validation outputs yet")
# post-solstice maximum temperature per site and year
wf <- list.files(WEATHER_DIR, "\\.csv$", full.names = TRUE)
tsol <- rbindlist(lapply(wf, function(f) {
  w <- fread(f, select = c("date", "tmax", "site"))
  w[, `:=`(year = year(as.IDate(date)), doy = yday(as.IDate(date)))]
  w[doy >= 172 & doy <= 212, .(T = mean(tmax)), by = .(site, year)]
}))
tsol <- as_tibble(tsol) |> mutate(site = trimws(site)) |> distinct(site, year, .keep_all = TRUE) |>
  group_by(site) |> arrange(year, .by_group = TRUE) |>
  mutate(T1 = lag(T), dT = lag(T) - lag(T, 2)) |> ungroup() |> select(site, year, T1, dT)
miss <- setdiff(unique(cv$site), unique(tsol$site))
if (length(miss)) stop("no weather for sites: ", paste(miss, collapse = ", "))

# observations (same for the three formulations): one row per run, tree, year
obs <- cv |> filter(modelVersion == "RB x WC") |> select(run, scheme, site, treeID, year, dataPartition, obs) |>
  left_join(tsol, by = c("site", "year")) |>
  group_by(run, site, treeID) |> arrange(year, .by_group = TRUE) |>
  mutate(lagobs = if_else(lag(year) == year - 1, lag(obs), NA_real_)) |> ungroup()

fit_predict <- function(d, f) {
  tr <- d |> filter(dataPartition == "calib") |> drop_na(all.vars(f))
  te <- d |> filter(dataPartition == "valid")
  if (nrow(tr) < 5) return(te |> mutate(sim = NA_real_))
  m <- lm(f, data = tr)
  te |> mutate(sim = pmin(pmax(suppressWarnings(predict(m, newdata = te)), 0), 1))
}
forms <- list("Statistical: ΔT" = obs ~ dT, "Statistical: T(Y−1)" = obs ~ T1,
              "Statistical: ΔT + observed seed Y−1" = obs ~ dT + lagobs)
pred <- imap_dfr(forms, function(f, nm)
  obs |> group_by(run, site, treeID) |> group_modify(~fit_predict(.x, f)) |> ungroup() |> mutate(model = nm))

sets <- c(block = "Block CV – withheld years", period = "Split-period – validation 2002–2022")
res <- bind_rows(
  pred |> filter(is.finite(sim)) |> group_by(scheme, model) |> group_modify(~paper_metrics(.x)) |> ungroup(),
  cv |> filter(dataPartition == "valid") |> group_by(scheme, modelVersion) |> group_modify(~paper_metrics(.x)) |>
    ungroup() |> mutate(model = paste("MASTHING", modelVersion)) |> select(-modelVersion)) |>
  mutate(set = sets[scheme], .before = 1) |> select(-scheme) |> arrange(set, model)
print(res |> mutate(across(where(is.double), \(x) round(x, 3))), n = Inf, width = Inf)
write.csv(res, file.path(TAB_DIR, "Table_benchmark_statistical_v2.csv"), row.names = FALSE)
