# ==============================================================================
# R/run_all.R — Master Reproducible Pipeline Driver (v24)
# ==============================================================================
# Usage:
#   source("R/run_all.R")                  # Run all 6 stages from scratch
#   run_pipeline(stages = c(4, 5, 6))      # Re-run only specific stages
# ==============================================================================

run_pipeline <- function(stages = 1:6) {
  stage_scripts <- c(
    "1" = "R/01_data_and_spatial.R",
    "2" = "R/02_point_process.R",
    "3" = "R/03_quadrat_models.R",
    "4" = "R/04_individual_rsf.R",
    "5" = "R/05_building_models.R",
    "6" = "R/06_individual_buildings.R"
  )

  t_total_start <- proc.time()[["elapsed"]]
  for (s in as.character(stages)) {
    if (!s %in% names(stage_scripts)) stop("Unknown stage: ", s)
    script <- stage_scripts[[s]]
    message(sprintf("\n>>> Running Stage %s: %s ...", s, script))
    t0 <- proc.time()[["elapsed"]]
    source(script, local = new.env(parent = globalenv()))
    dt <- proc.time()[["elapsed"]] - t0
    message(sprintf("<<< Completed Stage %s in %.1f s", s, dt))
  }
  dt_total <- proc.time()[["elapsed"]] - t_total_start
  message(sprintf("\n=== Pipeline complete (%.1f s total). RDS in out_rds/, CSV in out_csv/. ===", dt_total))
}

# Run all stages automatically when sourced directly
if (sys.nframe() == 0L || identical(getOption("run_all_auto", TRUE), TRUE)) {
  run_pipeline(stages = 1:6)
}

# Render curated Supplemental Information S1 PDF (PeerJ submission):
#   quarto render peerj_supplemental_analysis_v24.qmd --to pdf
# Render full Supplemental Information S2 HTML (GitHub Pages):
#   quarto render peerj_supplemental_analysis_git.qmd --to html
