# ==============================================================================
# R/run_all.R — Master Reproducible Pipeline Driver (v27)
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
  stage_labels <- c(
    "1" = "1. Data, Effort & Spatial Context",
    "2" = "2. Point-Process & Linear-Network CSR",
    "3" = "3. Local Quadrat Models (80 x 80 m)",
    "4" = "4. Individual MCP & Fine-Scale Space Use",
    "5" = "5. Building-Level Tweedie & Bootstraps",
    "6" = "6. Individual Building Use & Fidelity"
  )

  dir.create("out_rds", showWarnings = FALSE, recursive = TRUE)
  dir.create("out_csv", showWarnings = FALSE, recursive = TRUE)

  bench_rows <- list()
  t_total_start <- proc.time()[["elapsed"]]
  for (s in as.character(stages)) {
    if (!s %in% names(stage_scripts)) stop("Unknown stage: ", s)
    script <- stage_scripts[[s]]
    slug   <- sub("\\.R$", "", basename(script))
    message(sprintf("\n>>> Running Stage %s: %s ...", s, script))

    # Reset R heap high-water mark so Peak_RAM_MB reflects this stage
    invisible(gc(verbose = FALSE, reset = TRUE))
    t0 <- proc.time()[["elapsed"]]
    source(script, local = new.env(parent = globalenv()))
    dt <- as.numeric(proc.time()[["elapsed"]] - t0)
    gc_after <- gc(verbose = FALSE)

    post_ram_mb <- round(sum(gc_after[, 2], na.rm = TRUE), 1)
    peak_ram_mb <- round(sum(gc_after[, 6], na.rm = TRUE), 1)
    rds_path    <- file.path("out_rds", paste0(slug, ".rds"))
    rds_mb      <- if (file.exists(rds_path)) round(file.info(rds_path)$size / (1024^2), 2) else NA_real_

    bench_rows[[s]] <- data.frame(
      Stage       = unname(stage_labels[[s]]),
      Script      = script,
      Elapsed_s   = round(dt, 1),
      Elapsed_min = round(dt / 60, 2),
      Post_RAM_MB = post_ram_mb,
      Peak_RAM_MB = peak_ram_mb,
      RDS_MB      = rds_mb,
      stringsAsFactors = FALSE
    )
    message(sprintf(
      "<<< Completed Stage %s in %.1f s (Peak RAM: %.1f MB, Post-GC RAM: %.1f MB, RDS: %.2f MB)",
      s, dt, peak_ram_mb, post_ram_mb, ifelse(is.na(rds_mb), 0, rds_mb)
    ))
  }

  # Merge with any previously recorded stages when running a subset
  bench_csv <- file.path("out_csv", "pipeline_benchmark.csv")
  bench_rds <- file.path("out_rds", "pipeline_benchmark.rds")
  new_df    <- do.call(rbind, bench_rows)
  rownames(new_df) <- NULL

  if (file.exists(bench_csv) && length(stages) < length(stage_scripts)) {
    old_df <- tryCatch(utils::read.csv(bench_csv, stringsAsFactors = FALSE), error = function(e) NULL)
    if (!is.null(old_df) && "Script" %in% names(old_df)) {
      old_df <- old_df[old_df$Script != "All stages" & !(old_df$Script %in% new_df$Script), , drop = FALSE]
      new_df <- rbind(old_df, new_df)
    }
  }
  # Order stages 1..6 cleanly
  stage_order <- match(new_df$Script, unname(stage_scripts))
  new_df <- new_df[order(stage_order), , drop = FALSE]
  rownames(new_df) <- NULL

  total_row <- data.frame(
    Stage       = "Total / Peak",
    Script      = "All stages",
    Elapsed_s   = round(sum(new_df$Elapsed_s, na.rm = TRUE), 1),
    Elapsed_min = round(sum(new_df$Elapsed_s, na.rm = TRUE) / 60, 2),
    Post_RAM_MB = round(max(new_df$Post_RAM_MB, na.rm = TRUE), 1),
    Peak_RAM_MB = round(max(new_df$Peak_RAM_MB, na.rm = TRUE), 1),
    RDS_MB      = round(sum(new_df$RDS_MB, na.rm = TRUE), 2),
    stringsAsFactors = FALSE
  )
  bench_full <- rbind(new_df, total_row)
  rownames(bench_full) <- NULL

  utils::write.csv(bench_full, bench_csv, row.names = FALSE)
  saveRDS(bench_full, bench_rds)

  # Export canonical manuscript metrics JSON for zero-drift QA (check_sync.py --metrics)
  if (all(c("1", "2", "3", "4", "6") %in% as.character(stages)) || "6" %in% as.character(stages)) {
    tryCatch({
      .m_env <- new.env(parent = globalenv())
      source("R/00_helpers.R", local = .m_env)
      for (.st in c("01_data_and_spatial", "02_point_process", "03_quadrat_models",
                    "04_individual_rsf", "05_building_models", "06_individual_buildings")) {
        .rds <- file.path("out_rds", paste0(.st, ".rds"))
        if (file.exists(.rds)) .m_env$load_stage_rds(.st, envir = .m_env)
      }
      .m_env$export_manuscript_metrics(envir = .m_env, path = "out_rds/manuscript_metrics.json")
      message(">>> Exported out_rds/manuscript_metrics.json for check_sync.py --metrics")
    }, error = function(e) message("Note: manuscript_metrics.json export skipped: ", conditionMessage(e)))
  }

  dt_total <- proc.time()[["elapsed"]] - t_total_start
  message(sprintf("\n=== Pipeline complete (%.1f s total). RDS in out_rds/, CSV in out_csv/. ===", dt_total))
  message("Per-stage runtime & memory summary (saved to out_csv/pipeline_benchmark.csv):")
  print(bench_full, row.names = FALSE)
  invisible(bench_full)
}

# Run all stages automatically when sourced directly
if (sys.nframe() == 0L || identical(getOption("run_all_auto", TRUE), TRUE)) {
  run_pipeline(stages = 1:6)
}

# Render curated Supplemental Information S1 PDF (PeerJ submission):
#   quarto render peerj_supplemental_analysis_v27.qmd --to pdf
# Render full Supplemental Information S2 HTML (GitHub Pages):
#   quarto render peerj_supplemental_analysis_git.qmd --to html
