# Simulating the production, transport, and observation of cetacean eDNA over large spatial scales

Code and data to reproduce the analyses in:

> Jacobson, E. K., Xiong, J., Brandão-Dias, P. F. P., Guri, G., Liu, O. R., Semmens, B. X.,
> Thomas, L., Wisely, E., & Shelton, A. O. (2026). Simulating the production, transport, and
> observation of cetacean eDNA over large spatial scales. *Methods in Ecology and Evolution*.

Archived version: https://doi.org/10.5281/zenodo.24948801

The study simulates fin whale (*Balaenoptera physalus*) movement off Oregon and Washington, USA.
It releases numerical eDNA particles at the whales' positions, transports them with the LiveOcean
ocean model, and weights them for shedding and decay. It then simulates discrete and continuous
eDNA surveys, and reports the precision (CV) of the resulting abundance estimates.

## Repository structure

```
.
├── MovementModel/            Stage 0: fin whale movement model
│   ├── Scripts/                adapted from code provided by Ruth Joy (Joy et al. 2022)
│   ├── Data/                   bathymetry grids (third-party inputs not included; see below)
│   └── Results/                model output is written here (not tracked)
├── Scripts/                  Stage 2 data prep and Stage 4 figures/results
├── R/                        Functions used by the targets pipeline (Stage 3)
├── _targets.R                Minimal pipeline: the single scenario shown in Figs 2–3
├── _targets_full.R           Full parameter sweep (~10^6 branches; multi-core workstation)
├── ProcessedData/            Simulation inputs small enough to distribute here
├── Results/                  Pipeline outputs used by the figure scripts
│   └── manuscript_values/      numbers reported in the paper, as LaTeX macros
└── Figures/                  Figures are written here (not tracked)
```

Run everything from the repository root (open `JacobsonEtAl_FinWhaleSimulation.Rproj`). The one
exception is the movement model, which runs from `MovementModel/`.

## Data

### Included

| File | Contents |
|---|---|
| `ProcessedData/FinWhaleLocsPerHr_*.csv` | Hourly positions and depths of the 750 simulated whale groups. These were the particle release locations given to LiveOcean. |
| `ProcessedData/PacNWBpTracks_1-750.RData` | Dive-by-dive output of the movement model |
| `ProcessedData/BpLocs_*.RData`, `BpGS.RData` | Groups that completed 96 h; observed group sizes (2018 CCES survey) |
| `ProcessedData/study_area.RData`, `box.RData`, `coastline.RData` | Study-area geometry |
| `MovementModel/Data/bathy_*.RData` | NOAA bathymetry regridded for the movement model |
| `Results/summary_discrete.rds`, `summary_continuous.rds` | Per-design CV summaries from the full sweep (`_targets_full.R`) |
| `Results/visualSurvey_results.*` | Simulated visual line-transect survey results |
| `Results/*.csv`, `Results/manuscript_values/*.tex` | Tables and values reported in the paper |

### Not included

| Data | Why | Where to get it |
|---|---|---|
| `ProcessedData/particle_locs_97hrs.RData` (347 MB): unweighted particle positions at hour 97, the main input to the pipeline | Exceeds GitHub's file-size limit | Dryad: https://doi.org/10.5061/dryad.7h44j10br. Place the file in `ProcessedData/`. |
| `ProcessedData/*_Combined_whale_eDNA.rds` (~340 MB): intermediate particle tables | Large; not needed to run the pipeline | Not archived. Regenerate from the raw particle-tracking output with `Scripts/01_processParticles.R` |
| `Data/W*/…/release.nc` (~47 GB): raw LiveOcean/Tracker2 particle-tracking output | Too large | Regenerate with LiveOcean + Tracker2 (https://github.com/parkermac/LO/tree/main/tracker2) using the whale positions in `ProcessedData/FinWhaleLocsPerHr_*.csv` |
| `Bp_CCE_SDM_2018_AveDens_CVs_forErinJ.csv` and the grids derived from it (`bp_*.RData`, `grid_stars.R`): fin whale density predictions | Third-party data | Becker et al. (2020), NOAA Technical Memorandum NMFS-SWFSC-638, https://doi.org/10.25923/3ZNQ-YX13. Place the file in `MovementModel/Data/` and `ProcessedData/`. |
| `Bp_Dive_Stats.RData`, `Bp_Time_Depth.RData`, `Bp_Dive_Files.RData`: fin whale dive profiles from 26 tags | Third-party data | Joy et al. (2022), https://doi.org/10.1016/j.ecolmodel.2021.109798; contact the authors. Place the files in `MovementModel/Data/`. |
| LiveOcean model grid (`grid.nc`) | Too large; third-party | LiveOcean (MacCready et al. 2021) |

## Reproducing the analysis

Requirements: R ≥ 4.3 with `targets`, `tarchetypes`, `crew`, `clustermq`, `sf` (with GDAL/PROJ/GEOS),
`stars`, `tidyverse` (`dplyr`, `tidyr`, `purrr`, `tibble`, `ggplot2`, `stringr`, `readr`), `patchwork`,
`ggh4x`, `cowplot`, `rnaturalearth`, `here`, `tidync`, `ncdf4`, `data.table`, `tictoc`, `dsims`,
`mgcv`, `pracma`, `statmod`, `oce`, `raster`, `marmap`, `starsExtra`, `sfheaders`.

Each stage can start from the outputs of the stage before it, which are included where possible.
To reproduce only the figures and reported values, start at Stage 3 (needs
`particle_locs_97hrs.RData` from the archive) or Stage 4 (uses `Results/` as distributed).

### Stage 0: fin whale movement model (from `MovementModel/`; needs the third-party inputs)

1. `Scripts/wrangleBpData.R`: density CSV → regular UTM grid
2. `Scripts/wrangleBathyData_V2.R`: NOAA bathymetry on the same grid (downloads via `marmap`)
3. `Scripts/FinWhaleMovement_V2.R`: simulates 750 groups (sources `rw_movement_model.R`)
4. `Scripts/processFinWhaleMovement.R`: combines runs into `PacNWBpTracks_1-750`
5. `Scripts/checkFinWhaleMovement.R` (optional): diagnostic plots
6. `Scripts/formatFinWhaleMovement.R`: interpolates tracks to positions and depths through time
7. `Scripts/calcDiveStats.R`: dive-profile summaries

Note: the hourly-position files used downstream (`ProcessedData/FinWhaleLocsPerHr_*.csv`) are
included. `formatFinWhaleMovement.R` as distributed writes per-second positions for a subset of
whales; change its time step and number of whales to regenerate the hourly files.

### Stage 1: particle tracking (external)

Particles were released hourly at each group's position and depth (`FinWhaleLocsPerHr_*.csv`).
They were tracked for up to 96 h with LiveOcean and Tracker2 (see the paper's Methods), which
produced `Data/W*/W*_R*/release.nc`.

### Stage 2: data preparation (`Scripts/`)

| Script | Output |
|---|---|
| `getCoastline.R`, `spatialSetup.R` | `ProcessedData/coastline.RData`, `study_area.RData`, `box.RData` |
| `00.5_correctWhaleTracks.R` | `ProcessedData/BpLocs_1-729.RData`, `BpGS.RData` |
| `01_processParticles.R` | `ProcessedData/*_Combined_whale_eDNA.rds` (reads `Data/`) |
| `01.5_combineParticles.R` | `ProcessedData/particle_locs_97hrs.RData` |

### Stage 3: simulation pipeline (`targets`)

```r
targets::tar_make()                                   # minimal scenario (laptop)
targets::tar_make(script = "_targets_full.R")         # full sweep (multi-core workstation)
```

The full sweep writes `Results/summary_discrete.rds` and `Results/summary_continuous.rds`.

### Stage 4: figures, tables and reported values

Script names follow an earlier figure numbering. In the published paper the schematic is Fig. 1,
so the paper's numbers are one higher for the main-text figures from `plotFigure1.R` and `plotFigure2.R`.

| Paper item | Script | Needs |
|---|---|---|
| Fig. 1 (schematic) | Illustration; not generated by code | – |
| Fig. 2 | `plotFigure1.R` | targets store, `PacNWBpTracks_1-750.RData` |
| Fig. 3; Fig. S3 | `plotFigure2.R` | `particle_locs_97hrs.RData`, targets store |
| Fig. 4 | `plotFigure4.R` | `Results/summary_*.rds` |
| Fig. S1 | `plotFigureSI_ContinuousSurvey.R` | – |
| Fig. S2; dispersal distances | `particleDispersalDistance.R` | `particle_locs_97hrs.RData` |
| Fig. S4 | `sheddingRateThoughtExperiment.R` | `Results/summary_*.rds` |
| Fig. S5 | `simVisualSurveys.R` (`RERUN_SIMS <- FALSE` reuses cached results) | density CSV, `Results/` |
| Table 1 and values in the text | `regenerateResults.R` → `Results/manuscript_values/results_values.tex` | `Results/` |
| Table S1 | `coverageFig2b.R` | targets store |
| Simulated vs input density (Results) | `checkTrackDensityVsSDM.R` | density CSV |
| Dive durations and swim speeds (SI) | `calcSwimSpeeds.R` | dive-tag data |

Figs S6–S8 (qPCR observation variability) come from a separate analysis of hake eDNA survey
data (Shelton et al. 2022) and are not reproduced here.

## License

Code: MIT (see `LICENSE`). Data and results: CC BY 4.0 (see `LICENSE-data.md`). The movement
model is adapted from code provided by Ruth Joy (Joy et al. 2022); please cite that paper if you
use it.

## Citation

Please cite the paper and the archived version of this repository (see `CITATION.cff`).
