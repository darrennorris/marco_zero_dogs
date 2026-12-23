# Reproducible Modular Analysis Pipeline (v21)
**UNIFAP Campus Marco Zero Free-Roaming Dogs (PeerJ)**

## Folder Layout
Place this folder's contents in the same RStudio Project directory as your five raw input files (`Monitoramento_23a26_20261214.xlsx`, `individuos_20261214.xlsx`, `zonas_bruno.gpkg`, `marco_zero_2026_31982.gpkg`, `marco_zero_dedup_routes_by_zone_31982.gpkg`):

- `R/00_helpers.R` — Packages, global options, and lean `.rds` / `.csv` persistence helpers (with automatic `terra::wrap()` / `terra::unwrap()` for `SpatRaster` layers).
- `R/01_data_and_spatial.R` — Data loading, juvenile/ad-hoc filtering, effort-bias checks, and spatial surfaces → `out_rds/01_data_and_spatial.rds` + `out_csv/01_*.csv`.
- `R/02_point_process.R` — 2D and linear-network (`linnet`/`lppm`) point-process models & DCLF tests → `out_rds/02_point_process.rds` + `out_csv/02_*.csv`.
- `R/03_quadrat_models.R` — Primary cat-free survey strip (`n = 52`) & full-domain (`n = 56–57`) quadrat models and sensitivity checks → `out_rds/03_quadrat_models.rds` + `out_csv/03_*.csv`.
- `R/04_individual_rsf.R` — Individual 95%/50% MCP space use, unique quadrats used, and survey-strip conditional logistic space-use models → `out_rds/04_individual_rsf.rds` + `out_csv/04_*.csv`.
- `R/05_building_models.R` — Route- and area-matched building comparisons, 10,000-rep bootstraps, community-feeder-only stratification, and NB GLM / offset sensitivity → `out_rds/05_building_models.rds` + `out_csv/05_*.csv`.
- `R/run_all.R` — Master driver script to reproduce all 5 stages (or any chosen subset of stages) cleanly from raw inputs.
- `peerj_supplemental_analysis_v21.qmd` — Thin, fast-rendering Quarto report that loads `out_rds/*.rds` to compile Supplemental Material S1 and export 300-DPI figures (`figures/`).

## Quick Start

### 1. Full Cold Reproduction (All 5 Stages)
In a fresh R session inside the RStudio Project, either source `R/run_all.R` directly:
```r
source("R/run_all.R")
```
or load `run_pipeline()` without auto-running and call all 5 stages explicitly:
```r
options(run_all_auto = FALSE)
source("R/run_all.R")
run_pipeline(1:5)
```

### 2. Re-Running Selected Stages Only
To skip unchanged slow stages (for example, skipping Stage 2 point-process simulations while re-running Stages 1, 3, 4, and 5):
```r
options(run_all_auto = FALSE)
source("R/run_all.R")
run_pipeline(stages = c(1, 3, 4, 5))
```
*(Note: `options(run_all_auto = FALSE)` persists for the rest of the current R session; call `run_pipeline(1:5)` directly to run all stages, or reset with `options(run_all_auto = TRUE)` before sourcing `R/run_all.R` again.)*

You can also run a single standalone stage directly:
```r
source("R/05_building_models.R")
```

### 3. Rendering Supplemental Material S1
Once `out_rds/01`–`05.rds` are generated, render the HTML report and 300-DPI figures in seconds:
```bash
quarto render peerj_supplemental_analysis_v21.qmd
```
