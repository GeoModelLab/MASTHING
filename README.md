<p align="center">
  <img src="assets/logo.png" alt="MASTHING logo" width="420">
</p>

**MAS**ting **TH**eory modell**ING** — a process-based model of mast seeding in European beech (*Fagus sylvatica* L.)

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](./LICENSE)
[![.NET 8.0](https://img.shields.io/badge/.NET-8.0-blueviolet)](https://dotnet.microsoft.com/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19660460.svg)](https://doi.org/10.5281/zenodo.19660460)

---

## Overview

MASTHING is an individual-tree, process-based model of **mast seeding** that couples phenology, carbon gain, a resource budget, temperature cues and environmental vetoes on reproduction, within the *General Model of Masting* framework (Bogdziewicz et al., 2024). It runs at a daily time step and was calibrated on 96 European beech trees at 11 sites in England (seed production 1980–2022), with evaluation on years withheld from calibration and on the observations of 2023–2025.

The model can be used to:

- **test hypotheses** on the mechanisms of masting, by comparing formulations of reproductive allocation;
- **reproduce long-term changes** in masting intensity under recent warming;
- **forecast** seed production at tree level.

A full description of the model, parameters, calibration and results is given in the companion paper:

> Bregaglio, S., Bajocco, S., Ferrara, C., Bogdziewicz, M., Hacket-Pain, A., Chianucci, F. (2026). *MASTHING: a process-based model of mast seeding in European beech.* Agricultural and Forest Meteorology (under review).

**Version 2.0.0** is the code used in the revised version of the paper. See [`CHANGELOG.md`](./CHANGELOG.md) for the changes from v1.0.0.

## Model formulations

Three hypotheses on how the weather cue is coupled to the resource budget are selected with the `modelVersion` setting:

| Version | Description |
|---------|-------------|
| `RB`    | Resource budget only: reproductive investment depends on the budget level (BL). |
| `RB+WC` | Resource budget with an **additive** weather cue (WC), independent of resource status. |
| `RBxWC` | Resource budget with an **interactive** weather cue, whose asymptote is the budget level (the cue is gated by resource status). |

In the two cue formulations the reproductive potential is RP = (1 − w)·BL + w·WC, where w is the cue weight (`cueWeight`). The weather cue is a Gompertz function of ΔT, the difference between the mean post-solstice maximum temperature (DOY 172–212) of the current and of the previous year.

In the paper, `RBxWC` had the best fit to the calibration series (median per-site R² = 0.70), the highest performance on years withheld from calibration (R² of annual values = 0.61 in a blocked cross-validation and 0.64 in a split-period test) and reproduced the observed decline in masting intensity over 1980–2022.

## Repository structure

```
MASTHING/
├── MASTHING.sln                  # Visual Studio solution
├── source/                       # model library
│   ├── data/                     # input, output and parameter classes
│   ├── functions/
│   │   ├── masting/              # allometry, carbon balance and wood growth (resources), reproduction
│   │   ├── phenology/            # SWELL phenology (dormancy and growing season)
│   │   └── NDVIdynamics.cs       # NDVI dynamics
│   └── utils.cs                  # shared functions (astronomy, stress, weather cue)
├── optimizer/                    # multi-start downhill simplex (UNIMI)
├── runner/                       # console application: calibration, cross-validation, forecast, sensitivity
│   ├── Program.cs                # entry point (reads the JSON configuration)
│   ├── optimizer.cs              # objective function, cross-validation, output writing
│   ├── readers/                  # parameter, reference, weather and sensitivity readers
│   ├── data/                     # runner data classes
│   ├── configs/                  # configurations for the SampleSite example
│   │   └── paper/                # configurations used for the paper (11 sites, 3 formulations)
│   ├── files/
│   │   ├── parametersData/       # parameter tables (ranges, values, calibration flags) and Morris design
│   │   ├── referenceData/        # site coordinates, MODIS NDVI and seed/DBH observations (SampleSite only)
│   │   └── weatherData/          # daily weather, one CSV per grid cell (one example file)
│   └── MasThingConfig.json       # default configuration (step 1 of the SampleSite example)
├── analysis/                     # R/Python scripts for the figures and tables of the paper
├── CHANGELOG.md
├── CITATION.cff
├── LICENSE
├── USER_GUIDE.md                 # file formats and settings, step by step
└── README.md
```

## Requirements

- **.NET 8.0 SDK** — <https://dotnet.microsoft.com/download/dotnet/8.0>
- Optional: Visual Studio 2022, JetBrains Rider or VS Code with C# Dev Kit.
- For the analysis scripts: R (≥ 4.3) with `tidyverse`, `data.table`, `patchwork`, `cowplot`, `ggtext`, `minpack.lm`, `mgcv`, `ggrepel`, `colorspace`; Python 3 with `pandas`.

The NuGet package `MathNet.Numerics` is restored automatically.

## Quick start (SampleSite example)

```bash
git clone https://github.com/GeoModelLab/MASTHING.git
cd MASTHING
dotnet build -c Release
cd runner/bin/Release/net8.0

# step 1: site-level phenology calibrated on MODIS NDVI
dotnet runner.dll configs/step1_phenology.json
# step 2: tree-level calibration of the reproductive and carbon parameters (RBxWC)
dotnet runner.dll configs/step2_tree_full.json
# step 3: simulation with the calibrated parameters, including the years after calibration
dotnet runner.dll configs/step3_forecast.json
```

On Windows you can also run `runner.exe configs\step1_phenology.json`. The configurations use the settings of the paper (20 simplexes, run to convergence); for a quick test, lower `numberSimplexes`. The SampleSite example has one tree with synthetic observations and real ERA5 weather.

Outputs are written under the `runRoot` folder of each configuration (here `sample/`):

- `full/calibratedPixels/<variable>/calibParam_*.csv`: calibrated parameters;
- `full/outputsCalibration/*.csv`: daily outputs (weather, NDVI, LAI, phenology, carbon balance, resource budget, reproduction, DBH);
- `full/outputsCalibrationSynth/*.csv` and `full/outputsValidationSynth/*.csv`: annual outputs per tree;
- `cv/<fold>/...`: the same for each cross-validation fold.

## Calibration and evaluation protocol

The protocol of the paper is set through the JSON configuration:

| Step | Settings | What it does |
|------|----------|--------------|
| 1. Phenology | `calibrationVariable: phenology`, `calibrationType: single` | site-level phenological parameters calibrated on MODIS NDVI |
| 2. Reproduction and carbon | `calibrationVariable: seeds`, `phenologyParamDir` = output of step 1 | parameters calibrated on normalised seed production and reconstructed DBH |
| Calibration level | `calibrationType: singleTree`, `single` or `all` | one parameter set per tree, per site, or for all sites |
| Cross-validation | `cvScheme: block`, `cvNumberFolds: 10`, `cvFold: all` | each block of years is withheld from calibration in turn |
| Split-period test | `cvScheme: period`, `cvCalibStart: 1980`, `cvCalibEnd: 2001` | calibration on 1980–2001, evaluation on 2002–2022 |
| Forecast | `calibration: false` | simulation with the calibrated parameters, including 2023–2025 |
| Sensitivity | `calibrationType: sensitivity` | Morris elementary effects (design in `files/parametersData/testMorris.csv`) |
| Corrections | `carbonFixes: true`, `fixedSeed: true` | carbon-balance corrections and reproducible simplex starting points (see CHANGELOG) |

Parameters are flagged for calibration in the `calibration` column of the parameter tables (`x` = calibrated) and for the sensitivity analysis in the `sensitivity` column. All configurations used in the paper are in `runner/configs/paper/`.

## Reproducing the paper results

The observational data (seed production and DBH of the UK beech survey) are not included in this repository; they are available on request from Andrew Hacket-Pain (andrew.hacket-pain@liverpool.ac.uk). MODIS NDVI can be downloaded with the `MODISTools` R package and ERA5 weather from the Copernicus Climate Data Store or Google Earth Engine.

1. Place the data in `runner/files/` with the formats of the SampleSite files (see [`USER_GUIDE.md`](./USER_GUIDE.md)).
2. Build in Release and, from `runner/bin/Release/net8.0`, run the configurations in `configs/paper/`: `step1_phenology` first; then `step2_tree_full_*`, `step2_tree_cv_block10_*` and `step2_tree_cv_period_*`; then `step3_tree_forecast_*`. The `site_*` and `country_*` configurations give the other calibration levels and `sensitivity_*` the Morris analysis. Runs of different formulations are independent and can be launched in parallel; for more parallelism, split `pixelsRun` into one site per configuration.
3. In `analysis/`, run `extract_sensitivity.py` (after the sensitivity runs) and then `run_all_v2.R` (see [`analysis/README.md`](./analysis/README.md)).

## Using MASTHING on other sites or species

The model is driven by CSV and JSON files, so most applications do not require changes to the C# code:

1. add one daily weather CSV per grid cell to `files/weatherData/` (`<lat>_<long>.csv`);
2. add the site coordinates and the observations to the three files in `files/referenceData/`;
3. adapt the parameter tables in `files/parametersData/` (ranges, values and calibration flags);
4. copy a configuration from `configs/`, list your sites in `pixelsRun` and run it.

See [`USER_GUIDE.md`](./USER_GUIDE.md) for the file formats and all settings.

## Citing MASTHING

Please cite both the software and the companion paper. The [`CITATION.cff`](./CITATION.cff) file is read by GitHub ("Cite this repository") and Zenodo.

```bibtex
@software{bregaglio_masthing_2026,
  author    = {Bregaglio, Simone and Bajocco, Sofia and Ferrara, Carlotta and
               Bogdziewicz, Michał and Hacket-Pain, Andrew and Chianucci, Francesco},
  title     = {MASTHING: a process-based model of mast seeding in European beech},
  version   = {2.0.0},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.19660460},
  url       = {https://github.com/GeoModelLab/MASTHING}
}
```

The DOI above is the Zenodo concept DOI, which always resolves to the latest release; each release also has its own version DOI on Zenodo.

## Contributing

Bug reports, feature requests and pull requests are welcome. Please open an issue before starting major work.

## Authors

- **Simone Bregaglio** (corresponding) — CREA, GeoModel Lab — [simoneugomaria.bregaglio@crea.gov.it](mailto:simoneugomaria.bregaglio@crea.gov.it)
- Sofia Bajocco — CREA, GeoModel Lab
- Carlotta Ferrara — CREA, Research Centre for Forestry and Wood
- Michał Bogdziewicz — Adam Mickiewicz University, Poznań
- Andrew Hacket-Pain — University of Liverpool
- Francesco Chianucci — CREA, Research Centre for Forestry and Wood

## Funding

This work was funded by:

- Italian Ministry of Agriculture, Food Sovereignty and Forestry (MASAF) — SOFIA project (DM 0656382);
- Ferrero Trading Lux — HAZIMUT project;
- European Research Council — ForestFuture (101039066).

Views and opinions expressed are those of the authors only
