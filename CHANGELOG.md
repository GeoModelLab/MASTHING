# Changelog

## 2.0.0 — revision of the companion paper (December 2026)

This is the code used in the revised version of Bregaglio et al. (2026, *Agricultural and Forest Meteorology*). The calibration and evaluation were redone with this version.

### Model (`source/`)

- **Weather cue.** The cue is now a Gompertz function of ΔT, the difference between the mean post-solstice maximum temperature (DOY 172–212) of the current and of the previous year (Eq. 2 of the paper). It replaces the weighted average of two logistic responses to the temperatures of the two years (`temperatureYearTweight` removed). In `RB` the cue is zero.
- **Reproductive potential.** RP = (1 − w)·BL + w·WC, with `cueWeight` (w) in the parameter table, replacing the fixed mean (BL + WC)/2.
- **Minimum budget for reproduction.** B_min = `reproductionThreshold` × B_max is computed in the same way in the carbon-balance and reproduction modules.
- **Wood growth.** New annual wood allocation fraction, (1 − RP)·`woodAllocation`, daily ring-width increment (`ringWidthConversionFactor`) and simulated DBH, which updates the tree allometry. The carbon allocated to wood is subtracted from the resource budget.
- **Carbon-balance corrections** (setting `carbonFixes: true`, used in the paper): no wood is formed when the daily carbon balance is negative, so the whole deficit is debited from the budget; B_max and B_min are recomputed every 1 January from the current tree size, rescaling the budget so that the total carbon is conserved.
- **Respiration.** Leaf maintenance respiration includes the carbon fraction of foliage (0.45).
- **Seed ripening.** Only the actual ripening rate is debited from the budget; the resources not used because of drought are no longer added back a second time.
- **Solar radiation.** Hargreaves–Samani corrected to Rs = kRs · Ra · √(Tmax − Tmin).
- **Water stress.** The seasonal water-stress state is accumulated from the previous-day state.

### Optimizer (`optimizer/`)

- Reproducible starting points of the simplexes (`Seed`, set by the runner when `fixedSeed: true`).
- Integer overflow fixed in the random-number generator (`RndUnif`).
- `Sort2dArray` no longer depends on `Microsoft.VisualBasic`.

### Runner (`runner/`)

- New configuration settings: `calibration`, `calibrationType` (`singleTree`, `single`, `all`, `sensitivity`), `parametersFile`, `phenologyParamDir`, `runRoot`, `objective`, `carbonFixes`, `fixedSeed`, `cvScheme`, `cvNumberFolds`, `cvFold`, `cvFirstYear`, `cvLastYear`, `cvCalibStart`, `cvCalibEnd`, `pixelsRun`.
- Two-step calibration: site-level phenology on MODIS NDVI (step 1), then the reproductive and carbon parameters with the step-1 phenology fixed (step 2), at tree, site or country level.
- Objective function of the paper (`objective: v2`): 0.30 × RMSE of normalised seed production + 0.50 × (1 − r) of seed production + 0.10 × (1 − r) of DBH + 0.10 × RMSE of DBH relative to the mean observed DBH.
- Blocked cross-validation and split-period test (`cvScheme`); the simulation is continuous over the whole period, and only the withheld years are excluded from the objective function.
- Morris sensitivity analysis (`calibrationType: sensitivity`).
- Annual outputs per tree and outputs organised under `runRoot`; trees already calibrated are skipped, so interrupted runs can be resumed.
- The optimizer is built from source (the precompiled DLL reference was removed).
- New input formats (`files/referenceData`) and parameter tables (`files/parametersData`); configurations for the SampleSite example (`configs/`) and for the paper (`configs/paper/`).

### Analysis (`analysis/`)

- R and Python scripts that produce the figures and tables of the paper from the runner outputs.

## 1.0.0 — first public release (April 2026)

Code of the first submission of the companion paper.
