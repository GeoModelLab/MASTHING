# Analysis scripts

Scripts that produce the figures and tables of the paper from the runner outputs.

## Requirements

R (≥ 4.3) with `tidyverse`, `data.table`, `patchwork`, `cowplot`, `ggtext`, `minpack.lm`, `mgcv`, `ggrepel` and `colorspace`; Python 3 with `pandas` (only for the two extraction scripts).

## Paths

`00_settings_v2.R` sets the folder of the runner outputs: `NET6` (the folder of the runner executable, default `../runner/bin/Release/net8.0`) and `RUN_NAME` (the `runRoot` of the tree-level runs, default `calib_v3`, as in `runner/configs/paper/`). The site- and country-level runs are read from `<RUN_NAME>_site` and `<RUN_NAME>_all`, and the sensitivity runs from `sa_v3`.

## Order

1. Run the configurations in `runner/configs/paper/` (see the main README).
2. `python extract_sensitivity.py` writes `data/sensitivity_metrics_v3.csv` from the sensitivity runs; then run `Figure_3_SA_v2.R`.
3. `run_all_v2.R` runs `01_build_data_v2.R` (compact datasets in `data/`) and all the other scripts. Figures are written to `figures/` and tables to `tables/`.

`extract_outputs.py` is optional: it writes a compact extract of the outputs (a few MB) to `extract/`, which `01_build_data_v2.R` reads instead of the daily files when the environment variable `MASTHING_USE_EXTRACT=1` is set.

## Scripts and paper items

| Script | Output |
|--------|--------|
| `Figure_3_SA_v2.R` | Figure 3 (Morris sensitivity analysis) |
| `Figure_4_v2.R` | Figure 4 (goodness of fit) and Table 3 |
| `Figure_5_v2.R` | Figure 5 (classification and time series), Tables S7 |
| `Figure_6_v2.R` | Figure 6 (weather cue × budget level) |
| `Figure_7_v2.R` | Figure 7 (masting intensity and failure frequency), Tables S9 |
| `Figure_skill_v2.R` | Figure 8 (performance on years not used for calibration) |
| `Figure_8_v2.R` | Figure 9 (forecast 2023–2025) |
| `Figure_S1_response_functions_v2.R` | Figure S1.1 (response functions) |
| `Figure_S5_levels_v2.R` | Figure S5.1 (calibration levels) |
| `Figure_parameters_v2.R` | Figure S6.1 and Tables S6 (calibrated parameters) |
| `Figure_S8_v2.R` | Figure S8.1 (DBH and NDVI) |
| `Figure_CV_v2.R` | Figure S11.1 (out-of-sample evaluation) |
| `Table_bootstrap_v2.R` | bootstrap confidence intervals of the metrics |
| `Table_benchmark_statistical_v2.R` | statistical benchmark based on the temperature cue |
| `Tables_supplementary_v2.R` | other supplementary tables |

`data/parametersDesign.rds` is the Morris design used in the paper (the same parameter sets as `runner/files/parametersData/testMorris.csv`).
