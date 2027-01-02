# Free-Roaming Dogs Aggregate Near Anthropogenic Resources While Observed Daytime Space-Use Extent Remains Unexplained in a Human-Subsidized Landscape

[![DOI](https://zenodo.org/badge/github/1509323556.svg)](https://doi.org/10.5281/zenodo.25610948)

**Reproducible Multi-Scale Spatial & Statistical Analysis Pipeline — UNIFAP Campus Marco Zero (Macapá, Amapá, Brazil)**

**Live Interactive Supplemental Information S2 (HTML):**  
https://darrennorris.github.io/marco_zero_dogs/

*("Live": Automatically rebuilt and published via GitHub Actions whenever the Quarto report or analysis outputs on `main` are updated.)*

---

## Overview

This repository provides the modular R analysis scripts, analysis-ready datasets (`out_rds/` and `out_csv/`), Quarto reporting workflow, and publication figures supporting our manuscript on scale-dependent associations between anthropogenic food provisioning, built structures, and free-roaming dog (*Canis familiaris*) space use at Campus Marco Zero, Universidade Federal do Amapá (UNIFAP).

### Data Availability Scope
* **Included in this repository:** All processed, analysis-ready inputs and model outputs (`out_rds/01–06.rds` and `out_csv/*.csv`) required to reproduce **every statistical analysis (Stages 2–6), sensitivity check, table, and figure** in the manuscript and Supplemental Information S1.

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
│   ├── 06_individual_buildings.R      # Stage 6: Non-parametric individual food-building selection (P1a), fidelity, generalism & 2-panel Figure 2
│   ├── 07_cross_scale_cv_synthesis.R  # Stage 7: Cross-scale out-of-sample CV, invariance audits, Fig. S15 & verification tables
│   └── run_all.R                      # Master driver script (`run_pipeline()`)
├── out_rds/                           # Analysis-ready stage bundles (01_data_and_spatial.rds – 06_individual_buildings.rds)
├── out_csv/                           # Machine-readable tabular model outputs and diagnostics (243 CSV files)
├── figures/                           # Exported 300-DPI publication and supplemental PNG figures
├── peerj_supplemental_analysis_v61.qmd # Curated Supplemental Information S1 PDF (PeerJ submission)
├── peerj_supplemental_analysis_git.qmd # Full Supplemental Information S2 HTML (GitHub Pages)
├── _quarto.yml                        # Quarto HTML output configuration for GitHub Pages
├── .github/workflows/publish.yml      # GitHub Actions workflow auto-rendering index.html to gh-pages
└── marco_zero_dogs.Rproj              # RStudio Project file
```

--- 

# Quick Start
Open marco_zero_dogs.Rproj in RStudio (tested under R 4.6.2 and Quarto; see Section 7 of the rendered HTML report for full sessionInfo() package versions).
1. Render Supplemental Information S1 & Publication Figures (Fastest)    
Because pre-computed analysis bundles (out_rds/01–06.rds) and tabular exports (out_csv/*.csv) are included, you can compile the complete HTML report (including interactive mapview QA maps) and 300-DPI figures directly:

```Bash
quarto render peerj_supplemental_analysis_git.qmd --to html
```
To compile the PDF version locally (requires LaTeX / tinytex with xelatex):

```Bash
quarto render peerj_supplemental_analysis_v61.qmd --to pdf
```

2. Reproduce Statistical Analyses Directly From Analysis-Ready Inputs (Stages 2–6)    
Using out_rds/01_data_and_spatial.rds, you can re-fit all downstream models (point processes, quadrat models, individual ranging/RSFs, and building-perimeter rate models) without the raw input spreadsheets:

```R

options(run_all_auto = FALSE)
source("R/run_all.R")
run_pipeline(stages = 2:6)

```

To skip slower Monte Carlo point-process simulations (Stage 2) and re-run only Stages 3–6, or run a single stage standalone:

```R
# Selected stages only
run_pipeline(stages = c(3, 4, 5, 6))

# Or a single standalone stage
source("R/06_individual_buildings.R")
source("R/07_cross_scale_cv_synthesis.R")
```

(Stage 1, R/01_data_and_spatial.R, requires the unshared raw monitoring files and is skipped during public reproduction.)

### Zero-Drift Metrics Export & Full QA Gate
Running `R/run_all.R` (or rendering `peerj_supplemental_analysis_v61.qmd`) automatically writes `out_rds/manuscript_metrics.json`. After rendering S1 HTML and PDF, run:
```bash
python3 check_sync.py --version v61 --docx PeerJ_Manuscript_UNIFAP_Free_Roaming_Dogs_v138_TitleSync.docx --html peerj_supplemental_analysis_v61.html --pdf peerj_supplemental_analysis_v61.pdf --metrics out_rds/manuscript_metrics.json
```
