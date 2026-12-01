# MASTHING — User Guide

This guide explains how to build MASTHING, prepare the input files, configure and run the model, and read the outputs. It assumes no experience with C# or .NET. For a short overview, see the [README](./README.md).

---

## Contents

1. [What MASTHING does](#1-what-masthing-does)
2. [Install and build](#2-install-and-build)
3. [Input files](#3-input-files)
4. [Configuration](#4-configuration)
5. [Running the model](#5-running-the-model)
6. [Output files](#6-output-files)
7. [Model formulations](#7-model-formulations)
8. [Troubleshooting](#8-troubleshooting)

---

## 1. What MASTHING does

MASTHING simulates, day by day and tree by tree, the annual cycle of a beech tree and the seed production at the end of each year. It couples:

- a **phenology** module (SWELL) driven by daily temperature and photoperiod, calibrated on MODIS NDVI;
- a **carbon balance** module: gross primary production (light-use efficiency) minus maintenance respiration, reduced by heat, cold and water stress, feeding a resource budget and wood growth (ring width and DBH);
- a **reproduction** module: each year the tree decides its reproductive investment from the budget level and, in two formulations, from a post-solstice temperature cue; precipitation during flowering and drought during seed ripening can reduce seed production.

## 2. Install and build

1. Install the **.NET 8 SDK** from <https://dotnet.microsoft.com/download/dotnet/8.0> and check it with `dotnet --version`.
2. Get the code: `git clone https://github.com/GeoModelLab/MASTHING.git` (or download the ZIP from GitHub or Zenodo).
3. Build from the repository folder:

```bash
dotnet build -c Release
```

The executable and a copy of `runner/files/` and `runner/configs/` are written to `runner/bin/Release/net8.0/`. All paths in the configuration files are relative to this folder, so run the model from there. If you build from Visual Studio in Debug, the folder is `runner/bin/Debug/net8.0/`.

## 3. Input files

All inputs are comma-separated CSV files with `.` as decimal separator and a header row.

### 3.1 Weather (`files/weatherData/`)

One file per grid cell, named `<lat>_<long>.csv`. Each site uses the file with the closest coordinates. Columns:

```
lat,long,date,tmin,tmax,prec,ws,rhmin,rhmax,site
```

`date` is `yyyy-MM-dd`; `tmin` and `tmax` are daily air temperatures (°C); `prec` is daily precipitation (mm). The other columns are not used. Global solar radiation is estimated from temperature and latitude (Hargreaves–Samani). The first year of data is repeated backwards as a spin-up of the state variables.

### 3.2 Sites (`files/referenceData/UK_beech_pixels.csv`)

One row per site; the first column is the site identifier used in all other files and in `pixelsRun`:

```
id,COUNTRY,X,Y,DEM,Field8,ECO_NAME,BIOME_NAME,REALM,ECO_BIOME_
```

`X` and `Y` are longitude and latitude (decimal degrees).

### 3.3 NDVI (`files/referenceData/pixelsCalibration_pheno.csv`)

MODIS NDVI per site and date, used in step 1:

```
site,year,doy,country,lat,long,evi_sg
```

`evi_sg` is the smoothed vegetation index (0–1).

### 3.4 Seed production and DBH (`files/referenceData/pixelsCalibrationSeeds_BAI.csv`)

One row per tree and year, used in step 2:

```
site,year,treeid,lat,long,seeds,dbh,ringWidth,dbh_recon,bai
```

- `seeds`: seed production (any unit: it is normalised per tree);
- `dbh`: measured DBH (cm); the first available value, minus 2.7 cm (about nine years of growth before the first observation), initialises the tree;
- `dbh_recon`: DBH reconstructed from tree rings (cm), compared with the simulated DBH in the objective function;
- `ringWidth`, `bai`: not used by the model (kept for reference).

Missing values are `NA`. Years after 2022 are used only in forecast runs (`calibration: false`).

### 3.5 Parameter tables (`files/parametersData/`)

```
species,class,parameter,min,max,value,calibration,sensitivity
```

- `class` and `parameter` identify the model parameter (e.g. `parReproduction,cueWeight`);
- `min`, `max`: bounds used in calibration and in the sensitivity analysis;
- `value`: value used when the parameter is not calibrated;
- `calibration`: `x` if the parameter is calibrated in this step;
- `sensitivity`: `x` if the parameter is included in the sensitivity analysis.

Three tables are provided: `parameters_step1_phenology.csv` (step 1), `parameters_step2_seeds.csv` (step 2) and `parameters_sensitivity.csv` (sensitivity analysis). `testMorris.csv` contains the Morris design of the paper (parameter sets for the sensitivity runs).

## 4. Configuration

Each run is defined by a JSON file passed as argument to the runner. Example (`configs/step2_tree_full.json`):

```json
{
  "settings": {
    "calibration": "true",
    "calibrationVariable": "seeds",
    "calibrationType": "singleTree",
    "modelVersion": "RBxWC",
    "species": "beech",
    "pixelsRun": ["SampleSite"],
    "georeferencingFile": "files//referenceData//UK_beech_pixels.csv",
    "weatherDirectory": "files//weatherData",
    "parametersFile": "files//parametersData//parameters_step2_seeds.csv",
    "phenologyParamDir": "sample//full//calibratedPixels//phenology",
    "runRoot": "sample",
    "numberSimplexes": "20",
    "numberIterations": "132432432",
    "objective": "v2",
    "carbonFixes": "true",
    "fixedSeed": "true",
    "cvScheme": "none"
  }
}
```

| Setting | Values | Meaning |
|---------|--------|---------|
| `calibration` | `true` / `false` | calibrate, or simulate with parameters already calibrated (forecast) |
| `calibrationVariable` | `phenology`, `seeds`, `pheno+seeds` | target of the calibration: NDVI (step 1), seed production and DBH (step 2), both (sensitivity) |
| `calibrationType` | `singleTree`, `single`, `all`, `sensitivity` | one parameter set per tree, per site, for all sites; Morris sensitivity analysis |
| `modelVersion` | `RB`, `RB+WC`, `RBxWC` | model formulation (section 7) |
| `pixelsRun` | list of site ids | sites to run |
| `parametersFile` | path | parameter table of this step |
| `phenologyParamDir` | path | folder with the step-1 phenology parameters (step 2 and later) |
| `runRoot` | folder name | all outputs of the run are written under this folder |
| `numberSimplexes`, `numberIterations` | integers | number of simplex restarts and maximum iterations (the simplex stops at convergence) |
| `objective` | `v2` | objective function of the paper (Section 2.2.3) |
| `carbonFixes`, `fixedSeed` | `true` | carbon-balance corrections and reproducible starting points (always `true` in the paper) |
| `cvScheme` | `none`, `block`, `period` | cross-validation scheme (tree level only) |
| `cvNumberFolds`, `cvFold` | e.g. `10`, `all` or `1`…`10` | number of blocks of years and block(s) to withhold |
| `cvFirstYear`, `cvLastYear` | e.g. `1980`, `2022` | period divided into blocks |
| `cvCalibStart`, `cvCalibEnd` | e.g. `1980`, `2001` | calibration period of the split-period test |

`species`, `georeferencingFile`, `weatherDirectory`, `startPixel`, `numberPixels`, `numberReplicates` and `calibrationFraction` can be left as in the examples.

## 5. Running the model

From `runner/bin/Release/net8.0/`:

```bash
dotnet runner.dll configs/step1_phenology.json      # step 1: phenology per site
dotnet runner.dll configs/step2_tree_full.json      # step 2: tree-level calibration
dotnet runner.dll configs/step2_tree_cv_block.json  # blocked cross-validation (10 folds)
dotnet runner.dll configs/step2_tree_cv_period.json # split-period test
dotnet runner.dll configs/step2_site.json           # site-level calibration
dotnet runner.dll configs/step2_country.json        # one parameter set for all sites
dotnet runner.dll configs/step3_forecast.json       # simulation with the tree-level parameters
dotnet runner.dll configs/sensitivity.json          # Morris sensitivity analysis
```

Step 1 must be run first, because step 2 reads its parameters from `phenologyParamDir`. The console prints the settings (check the line `CARBON FIXES: True | FIXED SEED: True`) and the objective function of each simplex. Trees or sites already calibrated under the same `runRoot` are skipped, so an interrupted run can be restarted with the same command; delete the `runRoot` folder to start again.

Calibration with the settings of the paper takes from minutes (one tree) to hours (all trees, cross-validation). Independent configurations, for example the three formulations, can be run at the same time in separate terminals.

## 6. Output files

All outputs are written under `<runRoot>/full/` (or `<runRoot>/cv/<fold>/` for cross-validation):

| Folder | Content |
|--------|---------|
| `calibratedPixels/<variable>/calibParam_*.csv` | calibrated parameters (`param,value`) |
| `calibratedPixels/<variable>/evalLog_*.csv` | objective function of each evaluation |
| `outputsCalibration/calib_*.csv` | daily outputs of the calibration period |
| `outputsCalibration/valid_*.csv` | daily outputs of forecast runs |
| `outputsCalibrationSynth/`, `outputsValidationSynth/` | annual simulated and observed seed production per tree, with the data partition (calibration or withheld years) |
| `outputsSensitivitySynth/` | annual outputs of each parameter set of the sensitivity analysis |
| `cvYears/` | calibration and withheld years of each tree (cross-validation) |

The daily files include weather, simulated and observed NDVI, LAI, phenological phase, stress factors, carbon fluxes, resource budget and budget level, weather cue, reproductive investment, seed ripening, ring width and DBH. The scripts in `analysis/` read these files to produce the figures and tables of the paper.

## 7. Model formulations

| `modelVersion` | Reproductive potential RP | Weather cue WC |
|----------------|---------------------------|----------------|
| `RB`    | BL | none |
| `RB+WC` | (1 − w)·BL + w·WC | Gompertz function of ΔT with asymptote 1 |
| `RBxWC` | (1 − w)·BL + w·WC | Gompertz function of ΔT with asymptote BL |

BL is the budget level, (B − B_min)/(B_max − B_min) clipped to [0, 1], with B_min = `reproductionThreshold` × B_max; w is `cueWeight`; ΔT is the difference in mean post-solstice maximum temperature between the current and the previous year. Reproductive investment is min(B, RP × B_max). Because `RB+WC` adds the cue independently of the budget, it can invest even when BL = 0, whereas in `RBxWC` the cue is capped by BL. The output file names include the formulation, so the three can be run in the same `runRoot`.

## 8. Troubleshooting

- **`dotnet: command not found`**: the .NET SDK is not installed or not on the PATH; restart the terminal after installing it.
- **`FileNotFoundException`**: run the model from `runner/bin/Release/net8.0/` (or `Debug`), where the `files/` and `configs/` folders are copied at build time; rebuild after adding input files.
- **`phenology parameters for <site> not found`**: run step 1 first, with the same `runRoot` used in `phenologyParamDir`.
- **`FormatException` when reading CSV files**: use `.` as decimal separator and `NA` for missing values.
- **A tree is skipped**: trees with fewer than three calibration years are not calibrated.

For anything else, please open an issue at <https://github.com/GeoModelLab/MASTHING/issues> with the configuration file and the console output.
