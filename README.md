# Scale-Dependent Space Use of Free-Roaming Dogs on an Amazonian University Campus

**Reproducible Multi-Scale Spatial & Statistical Analysis Pipeline — UNIFAP Campus Marco Zero (Macapá, Amapá, Brazil)**

**Live Interactive Supplemental Material S1 (HTML):**  
https://darrennorris.github.io/marco_zero_dogs/

*(Automatically rebuilt and published via GitHub Actions whenever the Quarto report or analysis outputs on `main` are updated.)*

---

## Overview

This repository provides the modular R analysis scripts, analysis-ready datasets (`out_rds/` and `out_csv/`), Quarto reporting workflow, and publication figures supporting our manuscript on scale-dependent associations between anthropogenic food provisioning, built structures, and free-roaming dog (*Canis familiaris*) space use at Campus Marco Zero, Universidade Federal do Amapá (UNIFAP).

### Data Availability Scope
* **Included in this repository:** All processed, analysis-ready inputs and model outputs (`out_rds/01–05.rds` and `out_csv/*.csv`) required to reproduce **every statistical analysis (Stages 2–5), sensitivity check, table, and figure** in the manuscript and Supplemental Material S1.
* **Not distributed publicly:** Raw field monitoring spreadsheets and unharmonized institutional GIS files (containing ongoing post-cutoff monitoring records and non-focal records) are archived internally and are not hosted in this repository. Script `R/01_data_and_spatial.R` is included for full methodological transparency of data filtering, effort-bias diagnostics, and spatial-surface preparation.

---

## Repository Structure

```text
marco_zero_dogs/
├── R/
│   ├── 00_helpers.R                   # Packages, options, and .rds/.csv I/O helpers (terra::wrap/unwrap)
│   ├── 01_data_and_spatial.R          # Preprocessing script (transparency reference; requires local raw inputs)
│   ├── 02_point_process.R             # Stage 2: 2D & linear-network (linnet/lppm) point-process models & DCLF tests
│   ├── 03_quadrat_models.R            # Stage 3: 80 × 80 m survey-strip (n = 52) & full-domain (n = 56–57) NB/Tweedie models
│   ├── 04_individual_rsf.R            # Stage 4: Individual 95%/50% MCP ranging, unique quadrats, & ≤20 m corridor RSFs
│   ├── 05_building_models.R           # Stage 5: Footprint-area & strip-exposure matched building (<5 m) bootstraps & Tweedie rate models
│   └── run_all.R                      # Master driver script (`run_pipeline()`)
├── out_rds/                           # Analysis-ready stage bundles (01_data_and_spatial.rds – 05_building_models.rds)
├── out_csv/                           # Machine-readable tabular model outputs and diagnostics (243 CSV files)
├── figures/                           # Exported 300-DPI publication and supplemental PNG figures
├── peerj_supplemental_analysis_v21.qmd# Quarto source for Supplemental Material S1 (HTML & PDF)
├── _quarto.yml                        # Quarto HTML output configuration for GitHub Pages
├── .github/workflows/publish.yml      # GitHub Actions workflow auto-rendering index.html to gh-pages
└── marco_zero_dogs.Rproj              # RStudio Project file