# ═══════════════════════════════════════════════════════════════════════════════
# 01 – Build the compact datasets used by the v2 figures (tree-level calibration)
# Reads the runner outputs (RUN_ROOT in 00_settings_v2.R) and writes data/*.rds:
#   seeds_full.rds     tree-year seeds, full-period calibration 1980–2022
#   seeds_cv.rds       tree-year seeds, blocked CV (10 folds) and split-period test
#   seeds_forecast.rds tree-year seeds 1980–2026 with the full-period parameters
#   annual_daily.rds   tree-year weather cue, budget level, ripening and DBH (daily outputs)
#   ndvi_tree.rds      simulated vs MODIS NDVI on observation dates (final tree parameters)
#   ndvi_pheno.rds     simulated vs MODIS NDVI after step 1 (site-level phenology)
#   params.rds         calibrated parameters (full, CV runs, phenology step)
# Works with partial results (calibration still running): whatever exists is used.
# With MASTHING_USE_EXTRACT=1 the compact extract in extract/ (extract_outputs.py) is read
# instead of the runner folders; the computations are the same.
# Normalisation (as in the paper): min–max per tree over the observed years,
# separately for observations and simulations; in CV each run is normalised on
# its own simulations (no observation of the test years is used).
# ═══════════════════════════════════════════════════════════════════════════════
options(masthing.building = TRUE)    # skip the data check of 00_settings_v2.R only while sourcing it here
tryCatch(source("00_settings_v2.R"), finally = options(masthing.building = FALSE))
# the extract is used only when explicitly requested (environment variable MASTHING_USE_EXTRACT=1);
# by default the runner outputs in calib_v2/ are always read, so the figures follow the calibration
use_extract <- Sys.getenv("MASTHING_USE_EXTRACT") == "1" && file.exists(file.path(EXTRACT_DIR, "synth_all.csv"))
message(if (use_extract) "reading the extract in extract/" else paste("reading the runner outputs in", RUN_ROOT))
if (use_extract) {
  ex_run <- if (file.exists(file.path(EXTRACT_DIR, "run_name.txt"))) trimws(readLines(file.path(EXTRACT_DIR, "run_name.txt"))[1]) else "(unknown)"
  if (ex_run != RUN_NAME) stop(sprintf("the extract comes from %s, not from %s: rerun extract_outputs.py", ex_run, RUN_NAME), call. = FALSE)
}
# the previous data are invalidated until this build completes
writeLines("(build incomplete)", file.path(DATA_DIR, "run_name.txt"))
# remove the data of the previous build, so that no file of another run can survive this one
unlink(list.files(DATA_DIR, "\\.rds$", full.names = TRUE))

# ── raw synth rows (one row per day near the end of ripening) ─────────────────
synth_raw <- if (use_extract) {
  fread(file.path(EXTRACT_DIR, "synth_all.csv"), colClasses = list(character = "treeID"))
} else {
  dirs <- c(full = file.path(RUN_ROOT, "full/outputsCalibrationSynth"),
            forecast = file.path(RUN_ROOT, "full/outputsValidationSynth"),
            # forecast with the site-level and country-level (all trees) parameters, if run
            forecast_site = file.path(paste0(RUN_ROOT, "_site"), "full/outputsValidationSynth"),
            forecast_all  = file.path(paste0(RUN_ROOT, "_all"),  "full/outputsValidationSynth"))
  cvd <- list.dirs(file.path(RUN_ROOT, "cv"), recursive = FALSE)
  dirs <- c(dirs, setNames(file.path(cvd, "outputsCalibrationSynth"), basename(cvd)))
  rbindlist(imap(as.list(dirs), function(dd, run) {
    f <- list.files(dd, "\\.csv$", full.names = TRUE)
    if (length(f) == 0) return(NULL)
    d <- rbindlist(lapply(f, fread, colClasses = list(character = "treeID")), fill = TRUE)
    d[, run := run]
  }), fill = TRUE)
}
if (nrow(synth_raw) == 0 || !"date" %in% names(synth_raw))
  stop(sprintf("no calibrated trees yet in %s (outputsCalibrationSynth is empty): retry when some trees are finished", RUN_ROOT), call. = FALSE)
synth_raw[, date := parse_runner_date(date)]
synth_raw[, `:=`(year = year(date), pixel = trimws(pixel), treeID = trimws(treeID))]
setorder(synth_raw, run, pixel, treeID, modelVersion, year, date)
# one row per tree-year: last recorded day (accumulated seed at the end of ripening)
ty <- synth_raw[, .SD[.N], by = .(run, pixel, treeID, modelVersion, year)]
ty[referenceSeed >= 9999, referenceSeed := NA]
ty <- as_tibble(ty) |>
  transmute(run, site = pixel, treeID, modelVersion, year, dataPartition,
            refSeed = referenceSeed, simSeed = simulatedSeed)
norm_by <- function(d, ...) d |> group_by(...) |> mutate(obs = minmax(refSeed), sim = minmax(simSeed)) |> ungroup()

seeds_full <- ty |> filter(run == "full", !is.na(refSeed)) |>
  norm_by(site, treeID, modelVersion) |> mutate(modelVersion = recode_model(modelVersion))
message(sprintf("full: %d tree-years, %d trees; by model: %s", nrow(seeds_full),
                n_distinct(paste(seeds_full$site, seeds_full$treeID)),
                paste(names(table(seeds_full$modelVersion)), table(seeds_full$modelVersion), collapse = ", ")))
saveRDS(seeds_full, file.path(DATA_DIR, "seeds_full.rds"))

seeds_cv <- ty |> filter(run != "full", !grepl("^forecast", run), !is.na(refSeed))
seeds_cv <- if (nrow(seeds_cv)) {
  seeds_cv |> norm_by(run, site, treeID, modelVersion) |>
    mutate(scheme = if_else(grepl("^block", run), "block", "period"), modelVersion = recode_model(modelVersion))
} else empty_cv()
message("CV runs: ", if (nrow(seeds_cv)) paste(sort(unique(seeds_cv$run)), collapse = ", ") else "none yet")
saveRDS(seeds_cv, file.path(DATA_DIR, "seeds_cv.rds"))

seeds_fc <- ty |> filter(grepl("^forecast", run)) |>
  mutate(level = factor(recode(run, forecast = "Tree", forecast_site = "Site", forecast_all = "Country"),
                        levels = c("Country", "Site", "Tree")))
if (nrow(seeds_fc)) {
  message("forecast levels: ", paste(sort(unique(as.character(seeds_fc$level))), collapse = ", "))
  seeds_fc <- seeds_fc |> norm_by(level, site, treeID, modelVersion) |> mutate(modelVersion = recode_model(modelVersion))  # 1980–2026, per level, tree and model
  saveRDS(seeds_fc, file.path(DATA_DIR, "seeds_forecast.rds"))
} else message("no forecast outputs yet (passo 3)")

# ── daily outputs → annual tree variables and NDVI on observation dates ───────
ndvi_pheno <- if (use_extract) {
  x <- fread(file.path(EXTRACT_DIR, "ndvi_pheno.csv")); x[, date := as.IDate(date)]; x
} else {
  f_phe <- list.files(file.path(PHENO_ROOT, "full/outputsCalibration"), "_pheno\\.csv$", full.names = TRUE)
  message("phenology step (MODIS NDVI) read from ", PHENO_ROOT, ": ", length(f_phe), " files")
  rbindlist(lapply(f_phe, function(f) {
    d <- fread(f, select = c("pixel", "date", "NDVI_swell", "reference"))
    d[, date := parse_runner_date(date)]
    d[!is.na(reference) & reference >= 0, .(site = trimws(pixel), date, ndvi_sim = NDVI_swell, ndvi_obs = reference)]
  }))
}
if (nrow(ndvi_pheno) == 0) stop("no phenology outputs (*_pheno.csv) in ", PHENO_ROOT, "/full/outputsCalibration", call. = FALSE)
if (nrow(ndvi_pheno)) saveRDS(as_tibble(ndvi_pheno), file.path(DATA_DIR, "ndvi_pheno.rds"))

COLS <- c("pixel", "date", "treeID", "modelVersion", "NDVI_swell", "reference", "budgetLevel",
          "weatherCues", "ripeningActual", "dbhState")
one_daily <- function(f) {
  d <- fread(f, select = COLS, colClasses = list(character = "treeID"))
  d[, date := parse_runner_date(date)]
  d[, `:=`(year = year(date), doy = yday(date))]
  list(ann = d[, .(wCue_year = max(weatherCues, na.rm = TRUE), budgetLevel_end = budgetLevel[doy == 363][1],
                   ripening = max(ripeningActual, na.rm = TRUE), dbh_sim = max(dbhState, na.rm = TRUE)),
               by = .(site = trimws(pixel), treeID = trimws(treeID), modelVersion, year)],
       # MODIS NDVI is not loaded in the seed runs: observations are taken from the phenology step
       ndvi = d[, .(site = trimws(pixel), treeID = trimws(treeID), modelVersion, date, ndvi_sim = NDVI_swell)][
         ndvi_pheno[, .(site, date, ndvi_obs)], on = .(site, date), nomatch = NULL])
}
if (use_extract) {
  ann  <- fread(file.path(EXTRACT_DIR, "daily_annual.csv"), colClasses = list(character = "treeID"))
  ndvi <- fread(file.path(EXTRACT_DIR, "ndvi_tree.csv"), colClasses = list(character = "treeID"))
  ndvi[, date := as.IDate(date)]
} else {
  f_day <- list.files(file.path(RUN_ROOT, "full/outputsCalibration"), "^calib_singleTree_.*\\.csv$", full.names = TRUE)
  message("reading ", length(f_day), " daily files ...")
  res  <- lapply(f_day, one_daily)
  ann  <- rbindlist(lapply(res, `[[`, "ann"))
  ndvi <- rbindlist(lapply(res, `[[`, "ndvi"))
}
if (nrow(ann)) {
  # the cue at the end of year Y-1 and the budget level on DOY 363 of Y-1 set the investment of year Y
  annual_daily <- ann[, .(site, treeID, modelVersion, year, ripening, dbh_sim)][
    ann[, .(site, treeID, modelVersion, year = year + 1L, wCue = wCue_year, budgetLevel = budgetLevel_end)],
    on = .(site, treeID, modelVersion, year)] |>
    as_tibble() |> mutate(modelVersion = recode_model(modelVersion))
  saveRDS(annual_daily, file.path(DATA_DIR, "annual_daily.rds"))
  saveRDS(as_tibble(ndvi) |> mutate(modelVersion = recode_model(modelVersion)), file.path(DATA_DIR, "ndvi_tree.rds"))
}


# ── calibrated parameters ─────────────────────────────────────────────────────
parse_param_name <- function(b) {
  m  <- regmatches(b, regexec("^calibParam_([^_]+)_(.+)_singleTree_(RB|RB\\+WC|RBxWC)\\.csv$", b))[[1]]
  m2 <- regmatches(b, regexec("^calibParam_([^_]+)_single_(RB|RB\\+WC|RBxWC)\\.csv$", b))[[1]]
  if (length(m2)) c(site = m2[2], treeID = NA, modelVersion = m2[3]) else c(site = m[2], treeID = m[3], modelVersion = m[4])
}
params <- if (use_extract) {
  fread(file.path(EXTRACT_DIR, "params.csv"), colClasses = list(character = "treeID")) |> as_tibble()
} else {
  pdirs <- c(full = file.path(RUN_ROOT, "full/calibratedPixels/seeds"),
             phenology = file.path(RUN_ROOT, "full/calibratedPixels/phenology"))
  cvd <- list.dirs(file.path(RUN_ROOT, "cv"), recursive = FALSE)
  pdirs <- c(pdirs, setNames(file.path(cvd, "calibratedPixels/seeds"), basename(cvd)))
  imap_dfr(as.list(pdirs), function(dd, run) {
    f <- list.files(dd, "^calibParam_.*\\.csv$", full.names = TRUE)
    map_dfr(f, function(x) {
      id <- parse_param_name(basename(x)); p <- read.csv(x, strip.white = TRUE); names(p) <- c("param", "value")
      tibble(run = run, site = id[["site"]], treeID = id[["treeID"]], modelVersion = id[["modelVersion"]], p)
    })
  })
}
saveRDS(params |> mutate(modelVersion = recode_model(modelVersion)), file.path(DATA_DIR, "params.rds"))
message("done: ", paste(list.files(DATA_DIR), collapse = ", "))

# build completed: the figure scripts can use these data
writeLines(RUN_NAME, file.path(DATA_DIR, "run_name.txt"))
message("data built from ", RUN_NAME)
