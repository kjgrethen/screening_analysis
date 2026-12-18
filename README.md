# screening_analysis

R code for the statistical analysis in:

> Smeele SQ, Grethen KJ, Brinkløv SMM, Fjederholt ET, Elmeros M. 2026. *Modelling offshore bat activity over Danish waters.* Aarhus University, DCE – Danish Centre for Environment and Energy, 48 pp. Scientific Report No. 691. ISBN 978-87-7648-019-6.

The report is part of the Danish Energy Agency project *Environmental mapping and screening of areas for offshore wind in Denmark* (Task 1, sensitivity mapping). It is funded by the Danish Energy Agency. The report updates the expert-based sensitivity map for bats (Brinkløv et al. 2025a) using passive acoustic monitoring (PAM) data from offshore surveys in the Danish EEZ.

This repository covers the **statistical modelling** (report Section 2.5 and Chapter 3). It models nightly bat presence/absence in six marine areas as a function of area, season, day of year, distance to coast, year, recording height and weather. It does this for all bats and for three species groups.

## Repository contents

| File | Purpose |
|---|---|
| `analysis.R` | The full analysis: data preparation, descriptive summaries, all models, diagnostics and figures |
| `screening_analysis.Rproj` | RStudio project file. Open it so relative paths resolve to the repository root |
| `LICENSE` | MIT licence |
| `.gitignore` | Keeps data, R session files and all generated outputs out of version control |
| `.gitattributes` | Normalises line endings so Windows (CRLF) and Unix (LF) checkouts do not show false changes |

## Input data

The script expects **`dat_model 12.RData`** in the repository root. It must contain a data frame `dat_model` with one row per **station × night**.

**The data file is private and is not included in this repository.** `dat_model` is the output of the data pipeline by Simeon Quirinius Smeele (report Sections 2.1–2.4). That pipeline curated recordings from the participating surveys, detected bat calls with a retrained Animal Spot model on LUMI, verified detections manually, and added ERA5 weather (extracted at sunset) and distance to coast (`sf` / `rnaturalearth`). Some of the underlying data are covered by non-disclosure agreements with wind farm developers, and exact sampling locations are not published. Contact Simeon Q. Smeele or the authors about data access.

Columns used by the script:

| Column | Description |
|---|---|
| `night` | Date of the recording night |
| `area` | Marine area, in Danish (`Nordsø`, `Nordlig Kattegat`, `Sydlig Kattegat`, `Østlig Østersø`, `Vestlig Østersø`, `Ferner Bælt`), relabelled in English by the script |
| `location` | Survey location code, e.g. `NSI` (North Sea I), `NSEI` (North Sea Energy Island), `KFI` (Kriegers Flak I), `AHO` (Aflandshage). Any suffix after `_` (season/year) is stripped |
| `station` | Recording station (detector site) within a location |
| `unique_deployment` | Identifier of a detector deployment |
| `station_type` | Recorder position (buoy, transition piece `TP`, nacelle `N`, island, bank, mast or lighthouse) |
| `distance_to_coast` | Euclidean distance from station to the nearest coast (km) |
| `lat`, `long` | Station coordinates |
| `bats_present` | 1 if any bat was detected that night, otherwise 0 |
| `ENV`, `Pnat`, `Ppyg`, `Ppip` | 1/0 presence per species group (see below) |
| `mean_temp`, `wind_speed`, `wind_direction`, `precip` | ERA5 weather at sunset: 2 m air temperature (°C), 10 m wind speed (m/s), wind direction (degrees), precipitation (mm) |

Species groups:

- **ENV**: species complex of *Eptesicus*, *Nyctalus* and *Vespertilio* (serotine, northern bat, common noctule, Leisler's bat, parti-coloured bat), which cannot reliably be separated acoustically
- **Pnat**: Nathusius' pipistrelle (*Pipistrellus nathusii*)
- **Ppyg**: soprano pipistrelle (*Pipistrellus pygmaeus*)
- **Ppip**: common pipistrelle (*Pipistrellus pipistrellus*). Modelled in the script but too few observations to be reported

### Derived variables

- `julian_day`: day of year (1–366)
- `season`: spring = 1 Mar to 15 May, summer = 16 May to 15 Aug, fall = 16 Aug to 31 Oct. **Winter nights are excluded** from all models.
- `station_full` and `deployment_full`: nested identifiers (location / station / deployment), used as random effects

## Analyses

All models are binomial GAMMs (logit link) fitted with `mgcv::bam()` (fREML, `discrete = TRUE`). Unless stated otherwise, each model has random intercepts for calendar date, station type within area, and deployment nested in station nested in location. Diagnostics: DHARMa simulated residuals (dispersion and zero-inflation tests), `gratia::appraise()`, observed vs. predicted plots and `k.check()`. Unless noted, predictions are made at 10 km from the coast, with random effects excluded and the results trimmed to the range observed in each area.

| Script section | Report | What it does |
|---|---|---|
| Descriptives | 3.1 | Bat-positive nights and detections per area, season and species group |
| Spatial analysis: across days | 2.5.1, 3.3 | Area + distance to coast × area + a cyclic smooth of Julian day per area, with knots at 1 and 366. k = 12 for all bats and Pnat, k = 20 for Ppyg. Repeated for ENV, Pnat, Ppyg and Ppip |
| Spatial analysis: across seasons | 2.5.2, 3.4 | Area × season + distance to coast × area. Repeated per species group |
| Extra extractions | none | Station-level fall predictions for KFI and NO, written to CSV |
| Across years | 2.5.5, 3.7 | Locations NSI, KFII, KGO and HOO, 2023 vs. 2024: location × year + distance to coast × location + a smooth of Julian day per location. Pairwise year contrasts via `emmeans` |
| Weather analysis | 2.5.3, 3.5 | North Sea in fall (excluding NSEI); Southern Kattegat and Western Baltic Sea in spring and fall. Model terms: distance to coast, station type, wind speed and precipitation (linear), temperature (smooth), wind direction (cyclic smooth). Predictions use wind speed 3 m/s, precipitation 0, and 18 °C in fall or 10 °C in spring |
| Station type | 2.5.4, 3.6 | ENV at KFI in fall, nacelle vs. transition piece, restricted to turbines and nights with an active nacelle recorder. Reported as an odds ratio |
| Map estimates | 2.5.2, 3.4, Fig. 3.8 | Buoy-only model for AHO (Aflandshage) and NSI (North Sea I) in fall. The Aflandshage prediction is the high-sensitivity baseline. `uniroot()` then finds the North Sea I distances where predicted activity falls to 10 % (medium) and 1 % (low) of that baseline, for the estimate and its 95 % CI limits. A lat/long tensor-smooth model is included as an exploratory alternative |

## Outputs

Outputs are not tracked in git; running the script regenerates them. Figures are written to `plots/`. **Create this folder before running the script**; `ggsave()` does not create it.

| Output | Report figure |
|---|---|
| `All_days.png` | Fig. 3.2: seasonal pattern, all bats |
| `ENV_days.png` | Fig. 3.3: seasonal pattern, ENV |
| `Pnat_days.pdf` | Fig. 3.4: seasonal pattern, Nathusius' pipistrelle |
| `Ppyg_days.png` | Fig. 3.5: seasonal pattern, soprano pipistrelle |
| `Plots_season.png` | Fig. 3.6: seasonal area estimates (all bats, ENV, Pnat, Ppyg) |
| `All_season_distance.png` | Fig. 3.7: effect of distance to coast |
| `Fall_weather_update.png` | Fig. 3.9: weather effects in fall |
| `Spring_weather_update.png` | Fig. 3.10: weather effects in spring |
| `KFI_type.png` | Fig. 3.11: effect of recording height |
| `map_estimates` (R object) | Section 3.4 / Fig. 3.8 distance thresholds (the map itself was produced outside this repository) |
| `emmeans` contrasts (console) | Section 3.7: yearly variation |

The script also writes intermediate or supplementary figures: per-species season and distance plots, `All_season_test.pdf`, `All_years.png`, `NS_fall_weather_test.pdf`, `SK_spring_weather.pdf`, and `Ppip_*`. It also writes `KFI_fall_per_station.csv` and `NO_fall_per_station.csv`. Fig. 3.1 (Kaleidoscope vs. Animal Spot confusion matrix) was not produced by this script.

## How to run

1. Clone the repository and open `screening_analysis.Rproj` in RStudio.
2. Put `dat_model 12.RData` in the repository root and create an empty `plots/` folder.
3. Install the required packages:

   ```r
   install.packages(c("data.table", "mgcv", "ggplot2", "tidyverse", "gratia",
                      "DHARMa", "mgcViz", "viridis", "ggpubr", "emmeans"))
   ```

   The script also loads `corrgram`, `glmmTMB`, `suncalc`, `ranger`, `nlme`, `patchwork` and `effects`, which are not used in the current analysis.
4. Run `analysis.R` section by section. The script is meant for interactive use. Several models are large, and fitting all of them takes considerable time and memory.

Software versions reported in the report: R 4.1.2, gratia 0.10.0, DHARMa 0.4.7 and emmeans 1.11.2-8.

## Licence

MIT. See `LICENSE`.
