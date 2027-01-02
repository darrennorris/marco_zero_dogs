# Canonical manuscript title (single source of truth across code, QMDs, and manuscript_metrics.json)
MANUSCRIPT_TITLE <- "Free-Roaming Dogs Aggregate Near Anthropogenic Resources While Observed Daytime Space-Use Extent Remains Unexplained in a Human-Subsidized Landscape"

# ==============================================================================
# 00_helpers.R — Packages, Global Options, and RDS/CSV Persistence Helpers
# UNIFAP Campus Marco Zero Free-Roaming Dogs Reproducible Pipeline (v21)
# ==============================================================================

set.seed(123)

is_html <- knitr::is_html_output()
is_pdf  <- knitr::is_latex_output()

required_pkgs <- c(
  "tidyverse", "readxl", "sf", "terra", "spatstat", "spatstat.geom",
  "spatstat.explore", "glmmTMB", "survival", "DHARMa", "performance",
  "broom", "broom.mixed", "modelsummary", "scales", "patchwork",
  "rnaturalearth", "rnaturalearthdata", "ggspatial"
)

invisible(lapply(required_pkgs, library, character.only = TRUE))
if (is_html) library(mapview)
has_geobr <- requireNamespace("geobr", quietly = TRUE)

# Smooth, margin-safe defaults for ~120-page PDF rendering (keeps standalone ggsave() PNGs at 300 DPI)
if (is_pdf) {
  knitr::opts_chunk$set(
    dev       = "png",
    dpi       = 200,
    out.width = "100%",
    fig.align = "center"
  )
  options(
    width                                = 82,
    knitr.kable.NA                       = "",
    modelsummary_format_numeric_latex    = "plain",
    tinytable_latex_resize_width         = 1.0,
    tinytable_latex_resize_direction     = "down"
  )
}

file_monit  <- "Monitoramento_23a26_20261214.xlsx"
file_indiv  <- "individuos_20261214.xlsx"
fmz         <- "marco_zero_2026_31982.gpkg"
file_routes <- "marco_zero_dedup_routes_by_zone_31982.gpkg"
target_crs  <- 31982 # SIRGAS 2000 / UTM zone 22S

fig_dir <- "figures"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

theme_peerj <- function(base_size = 12) {
  theme_bw(base_size = base_size) +
    theme(
      panel.background  = element_rect(fill = "white", color = NA),
      plot.background   = element_rect(fill = "white", color = NA),
      panel.grid.minor  = element_blank(),
      panel.grid.major  = element_line(color = "grey90", linewidth = 0.35),
      panel.border      = element_rect(color = "grey30", fill = NA, linewidth = 0.6),
      axis.title        = element_text(face = "bold", color = "black", size = base_size),
      axis.text         = element_text(color = "black", size = base_size - 1),
      legend.title      = element_text(face = "bold", color = "black", size = base_size - 0.5),
      legend.text       = element_text(color = "black", size = base_size - 1),
      legend.background = element_rect(fill = "white", color = NA),
      legend.key        = element_rect(fill = "white", color = NA),
      plot.margin       = margin(6, 8, 6, 6)
    )
}

pal_sex <- c("Female" = "#D55E00", "Male" = "#0072B2")

# Ensure modular output directories exist
dir.create("out_rds", showWarnings = FALSE, recursive = TRUE)
dir.create("out_csv", showWarnings = FALSE, recursive = TRUE)
dir.create("figures", showWarnings = FALSE, recursive = TRUE)

# Stage-local collector for temporary/loop glmmTMB models (reset each time a stage sources 00_helpers.R)
.stage_conv_env <- new.env(parent = emptyenv())
.stage_conv_env$rows <- list()

extract_glmmtmb_conv_row <- function(mod, model_name, stage_prefix = NA_character_) {
  if (is.null(mod) || !inherits(mod, "glmmTMB")) return(NULL)
  fam_str <- tryCatch(stats::family(mod)$family, error = function(e) NA_character_)
  n_obs_val <- tryCatch(as.integer(stats::nobs(mod)), error = function(e) NA_integer_)
  conv_code <- if (!is.null(mod$fit$convergence)) as.integer(mod$fit$convergence) else NA_integer_
  pd_hess   <- isTRUE(mod$sdr$pdHess)
  opt_msg   <- if (!is.null(mod$fit$message) && length(mod$fit$message) > 0) {
    as.character(mod$fit$message)[1]
  } else {
    NA_character_
  }
  status_str <- if (!pd_hess) {
    "Non-PD Hessian"
  } else if (!is.na(conv_code) && conv_code != 0L) {
    "False convergence / warning"
  } else {
    "OK"
  }
  tibble::tibble(
    Stage             = as.character(stage_prefix),
    Model             = as.character(model_name),
    Family            = as.character(fam_str),
    n_obs             = n_obs_val,
    Convergence_Code  = conv_code,
    pdHess            = pd_hess,
    Status            = status_str,
    Optimizer_Message = opt_msg
  )
}


# Safe glmmTMB fitter with automatic BFGS fallback when default nlminb triggers
# false convergence (8) or non-positive-definite Hessian
fit_glmmtmb_safe <- function(formula, data, family, control = glmmTMB::glmmTMBControl(), ...) {
  m1_warns <- character()
  m1 <- withCallingHandlers(
    tryCatch(
      glmmTMB::glmmTMB(formula = formula, data = data, family = family, control = control, ...),
      error = function(e) NULL
    ),
    warning = function(w) {
      m1_warns <<- c(m1_warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  needs_retry <- is.null(m1) ||
    !isTRUE(m1$sdr$pdHess) ||
    (!is.null(m1$fit$convergence) && !is.na(m1$fit$convergence) && m1$fit$convergence != 0L)
  if (needs_retry) {
    m2 <- tryCatch(
      glmmTMB::glmmTMB(
        formula = formula, data = data, family = family,
        control = glmmTMB::glmmTMBControl(
          optimizer = stats::optim,
          optArgs   = list(method = "BFGS")
        ),
        ...
      ),
      error = function(e) NULL
    )
    if (!is.null(m2) && isTRUE(m2$sdr$pdHess) &&
        (is.null(m2$fit$convergence) || is.na(m2$fit$convergence) || m2$fit$convergence == 0L)) {
      return(m2)
    }
  }
  for (w in m1_warns) warning(w, call. = FALSE)
  m1
}

record_glmmtmb_conv <- function(mod, label, stage_prefix = NA_character_) {
  row <- extract_glmmtmb_conv_row(mod, model_name = label, stage_prefix = stage_prefix)
  if (!is.null(row)) {
    .stage_conv_env$rows[[length(.stage_conv_env$rows) + 1L]] <- row
  }
  invisible(row)
}


# Save all newly created/updated objects in a stage to .rds and export all
# tabular objects (data.frame / tibble / sf) to .csv.
# IMPORTANT: Drops functions, ggplot/plot objects, DHARMa simulations, and heavy
# spatstat/glmmTMB model closures that otherwise duplicate the entire R environment
# on saveRDS() and inflate RAM / load time.
save_stage_outputs <- function(stage_prefix, obj_names, envir = parent.frame(),
                               rds_dir = "out_rds", csv_dir = "out_csv") {
  dir.create(rds_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(csv_dir, showWarnings = FALSE, recursive = TRUE)

  obj_names <- unique(obj_names[vapply(obj_names, exists, logical(1), envir = envir, inherits = FALSE)])

  # Classes that carry giant hidden environments or simulation matrices and are
  # never needed by downstream stages or the thin Quarto report:
  drop_classes <- c(
    "ggplot", "gg", "patchwork", "gtable", "grob", "recordedplot",
    "mapview", "leaflet", "htmlwidget",
    "DHARMa", "glmmTMB", "lppm", "ppm", "envelope", "fv", "quadscheme"
  )

  # Automatically capture convergence status of every glmmTMB model before dropping closures
  conv_rows <- list()
  if (exists(".stage_conv_env", inherits = TRUE) && length(.stage_conv_env$rows) > 0L) {
    for (r in .stage_conv_env$rows) {
      if (is.na(r$Stage)) r$Stage <- stage_prefix
      conv_rows[[length(conv_rows) + 1L]] <- r
    }
  }
  for (nm in obj_names) {
    obj <- get(nm, envir = envir, inherits = FALSE)
    if (inherits(obj, "glmmTMB")) {
      conv_rows[[length(conv_rows) + 1L]] <- extract_glmmtmb_conv_row(obj, nm, stage_prefix)
    }
  }

  keep_list <- list()
  if (length(conv_rows) > 0L) {
    conv_tbl <- dplyr::bind_rows(conv_rows) |>
      dplyr::distinct(Stage, Model, .keep_all = TRUE)
    conv_obj_name <- paste0(stage_prefix, "_glmmtmb_convergence")
    keep_list[[conv_obj_name]] <- conv_tbl
    n_flagged <- sum(conv_tbl$Status != "OK", na.rm = TRUE)
    message(sprintf("[%s] Logged glmmTMB convergence status for %d models (%d OK, %d flagged)",
                    stage_prefix, nrow(conv_tbl), nrow(conv_tbl) - n_flagged, n_flagged))
  }

  for (nm in obj_names) {
    obj <- get(nm, envir = envir, inherits = FALSE)
    if (is.function(obj) || is.environment(obj)) next
    if (inherits(obj, drop_classes)) next

    # Strip hidden enclosing environments from lm/glm/coxph objects (e.g., rsf_clogit_*)
    if (inherits(obj, c("coxph", "lm", "glm"))) {
      if (!is.null(obj$terms))   attr(obj$terms, ".Environment") <- baseenv()
      if (!is.null(obj$formula)) environment(obj$formula) <- baseenv()
      obj$model <- NULL
      obj$y     <- NULL
      obj$x     <- NULL
    }

    # Wrap top-level terra SpatRaster / SpatVector for safe RDS serialization
    # Skip empty/valueless template SpatRasters (terra::hasValues() == FALSE)
    if (inherits(obj, "SpatRaster")) {
      if (!terra::hasValues(obj)) next
      obj <- terra::wrap(obj)
    } else if (inherits(obj, "SpatVector")) {
      obj <- terra::wrap(obj)
    }

    keep_list[[nm]] <- obj
  }

  rds_path <- file.path(rds_dir, paste0(stage_prefix, ".rds"))
  saveRDS(keep_list, rds_path, compress = "gzip")
  rds_mb <- file.info(rds_path)$size / (1024^2)
  message(sprintf("[%s] Saved %d lean R objects to %s (%.2f MB)",
                  stage_prefix, length(keep_list), rds_path, rds_mb))

  # Export all tabular objects (data.frame / tibble / sf) to .csv
  n_csv <- 0L
  for (nm in names(keep_list)) {
    obj <- keep_list[[nm]]
    if (inherits(obj, "sf")) {
      df_out <- sf::st_drop_geometry(obj)
      list_cols <- vapply(df_out, is.list, logical(1))
      if (any(list_cols)) df_out <- df_out[, !list_cols, drop = FALSE]
      csv_path <- file.path(csv_dir, paste0(stage_prefix, "_", nm, ".csv"))
      tryCatch({
        readr::write_csv(df_out, csv_path)
        n_csv <- n_csv + 1L
      }, error = function(e) NULL)
    } else if (is.data.frame(obj)) {
      df_out <- as.data.frame(obj)
      list_cols <- vapply(df_out, is.list, logical(1))
      if (any(list_cols)) df_out <- df_out[, !list_cols, drop = FALSE]
      csv_path <- file.path(csv_dir, paste0(stage_prefix, "_", nm, ".csv"))
      tryCatch({
        readr::write_csv(df_out, csv_path)
        n_csv <- n_csv + 1L
      }, error = function(e) NULL)
    }
  }
  message(sprintf("[%s] Exported %d tabular .csv files to %s/", stage_prefix, n_csv, csv_dir))
  invisible(rds_path)
}

# Load all objects from a stage .rds into the target environment (fast, no deep recursion)
load_stage_rds <- function(stage_prefix, envir = parent.frame(), rds_dir = "out_rds") {
  rds_path <- file.path(rds_dir, paste0(stage_prefix, ".rds"))
  if (!file.exists(rds_path)) {
    stop(sprintf(
      "Required stage file '%s' not found. Run source('R/run_all.R') first.",
      rds_path
    ))
  }
  stage_list <- readRDS(rds_path)
  for (nm in names(stage_list)) {
    obj <- stage_list[[nm]]
    if (inherits(obj, c("PackedSpatRaster", "PackedSpatVector"))) {
      obj <- terra::unwrap(obj)
    }
    assign(nm, obj, envir = envir)
  }
  invisible(names(stage_list))
}

# Export nested data.frames inside a named result list (e.g., res_bldg_survey) to .csv
export_nested_list_csvs <- function(res_list, prefix, csv_dir = "out_csv") {
  if (is.null(res_list) || !is.list(res_list)) return(invisible(0L))
  dir.create(csv_dir, showWarnings = FALSE, recursive = TRUE)
  n_csv <- 0L
  for (nm in names(res_list)) {
    obj <- res_list[[nm]]
    if (is.data.frame(obj)) {
      df_out <- if (inherits(obj, "sf")) sf::st_drop_geometry(obj) else as.data.frame(obj)
      list_cols <- vapply(df_out, is.list, logical(1))
      if (any(list_cols)) df_out <- df_out[, !list_cols, drop = FALSE]
      csv_path <- file.path(csv_dir, paste0(prefix, "_", nm, ".csv"))
      tryCatch({
        readr::write_csv(df_out, csv_path)
        n_csv <- n_csv + 1L
      }, error = function(e) NULL)
    }
  }
  invisible(n_csv)
}

# ==============================================================================
# Shared Cross-Stage Spatial Utility Functions
# (Defined here so Stages 02-05 never depend on serialized function closures)
# ==============================================================================

to_utm_sf <- function(df) {
  df |>
    st_as_sf(coords = c("longitude_x", "latitude_y"), crs = 4326, remove = FALSE) |>
    st_transform(crs = target_crs)
}

extract_im_vals <- function(im_obj, pts_sf) {
  xy <- st_coordinates(pts_sf)
  vals <- spatstat.geom::interp.im(im_obj, xy[, 1], xy[, 2])
  ifelse(is.na(vals), 0, vals)
}

compute_medoid_xy <- function(x, y) {
  if (length(x) <= 1L) return(c(x = x[1], y = y[1]))
  dmat <- as.matrix(dist(cbind(x, y)))
  idx <- which.min(rowSums(dmat))
  c(x = x[idx], y = y[idx])
}

# ==============================================================================
# Zero-Drift Manuscript Metrics Builder & JSON Exporter (v27)
# ==============================================================================
# Computes canonical prose counts directly from loaded stage RDS objects so
# S1/S2 Quarto prose uses live inline R expressions (`r M$...`) and
# check_sync.py --metrics can cross-check the Word manuscript against pipeline
# outputs without manual transcription.

fmt_int_comma <- function(x) {
  if (is.null(x) || length(x) == 0L || is.na(x)) return("NA")
  formatC(as.integer(round(as.numeric(x))), format = "d", big.mark = ",")
}

build_manuscript_metrics <- function(envir = parent.frame()) {
  get_obj <- function(nm) {
    if (exists(nm, envir = envir, inherits = TRUE)) get(nm, envir = envir, inherits = TRUE) else NULL
  }

  M <- list()
  M$manuscript_title <- MANUSCRIPT_TITLE

  # Study area & route geometry
  sa_ha <- get_obj("study_area_ha")
  M$study_area_ha <- if (!is.null(sa_ha) && is.finite(sa_ha)) sprintf("%.2f", as.numeric(sa_ha)) else "NA"

  # Sample accounting (Canis familiaris)
  acc <- get_obj("accounting_tbl")
  if (!is.null(acc) && is.data.frame(acc) && "Species" %in% names(acc)) {
    dog_row <- acc[acc$Species == "Canis familiaris", , drop = FALSE]
    if (nrow(dog_row) == 1L) {
      n_cat   <- as.integer(dog_row$Cataloged_NonJuvenile[1])
      n_in    <- as.integer(dog_row$Indiv_In_Window[1])
      n_out_i <- as.integer(dog_row$Indiv_Outside_Only[1])
      n_s_tot <- as.integer(dog_row$Sightings_Total[1])
      n_s_in  <- as.integer(dog_row$Sightings_In_Window[1])
      n_s_f   <- as.integer(dog_row$Female_Sightings_In_Win[1])
      n_s_m   <- as.integer(dog_row$Male_Sightings_In_Win[1])

      M$n_dogs_cataloged        <- n_cat
      M$n_dogs_in_window        <- n_in
      M$n_dogs_outside_only     <- n_out_i
      M$n_sightings_total       <- fmt_int_comma(n_s_tot)
      M$n_sightings_in_window   <- fmt_int_comma(n_s_in)
      M$n_sightings_in_window_n <- n_s_in
      M$n_sightings_female      <- fmt_int_comma(n_s_f)
      M$n_sightings_male        <- fmt_int_comma(n_s_m)
    }
  }

  # Resighted dogs & consecutive pairs
  dogs_multi <- get_obj("dogs_multi")
  if (!is.null(dogs_multi) && is.data.frame(dogs_multi) && "Nome_clean" %in% names(dogs_multi)) {
    M$n_dogs_resighted <- length(unique(dogs_multi$Nome_clean))
  }
  consec_steps <- get_obj("consec_steps")
  if (!is.null(consec_steps) && is.data.frame(consec_steps)) {
    M$n_consec_pairs <- fmt_int_comma(nrow(consec_steps))
  }

  # Point-process medoid counts (Stage 2)
  m_full <- get_obj("medoids_full_lpp")
  if (is.null(m_full)) m_full <- get_obj("dog_cent_ppp")
  if (!is.null(m_full) && requireNamespace("spatstat.geom", quietly = TRUE)) {
    M$n_medoids_full <- as.integer(spatstat.geom::npoints(m_full))
  } else if (!is.null(M$n_dogs_in_window)) {
    M$n_medoids_full <- M$n_dogs_in_window
  }
  m_surv <- get_obj("medoids_survey_lpp")
  if (is.null(m_surv)) m_surv <- get_obj("dog_survey_cent_ppp")
  if (!is.null(m_surv) && requireNamespace("spatstat.geom", quietly = TRUE)) {
    M$n_medoids_survey <- as.integer(spatstat.geom::npoints(m_surv))
  }

  # Quadrat & food-station counts (Stage 1 / Stage 3)
  q_corr <- get_obj("model_data_survey_corridor")
  if (!is.null(q_corr) && is.data.frame(q_corr)) {
    M$n_survey_quadrats <- nrow(q_corr)
  }
  h_sf <- get_obj("human_sf")
  if (!is.null(h_sf)) M$n_perm_outlets <- nrow(h_sf)
  fd_sf <- get_obj("feeders_daily_sf")
  if (!is.null(fd_sf)) M$n_daily_comm_stations <- nrow(fd_sf)

  # Individual MCP / fine-scale space-use funnel (Stage 4)
  rsf_full <- get_obj("rsf_full_df")
  if (!is.null(rsf_full) && is.data.frame(rsf_full)) {
    n_dogs_full <- length(unique(rsf_full$Nome_clean))
    n_obs_full  <- as.integer(sum(rsf_full$used == 1L, na.rm = TRUE))
    M$n_dogs_rsf_full           <- n_dogs_full
    M$n_sightings_rsf_full_area <- fmt_int_comma(n_obs_full)
    if (!is.null(M$n_dogs_in_window)) {
      M$n_dogs_excluded_rsf <- as.integer(M$n_dogs_in_window - n_dogs_full)
    }
    if (!is.null(M$n_sightings_in_window_n) && M$n_sightings_in_window_n > 0L) {
      n_excl_obs <- as.integer(M$n_sightings_in_window_n - n_obs_full)
      M$n_sightings_excluded_rsf <- fmt_int_comma(n_excl_obs)
      M$pct_sightings_excluded   <- sprintf("%.1f%%", 100 * n_excl_obs / M$n_sightings_in_window_n)
      M$pct_sightings_retained   <- sprintf("%.1f%%", 100 * n_obs_full / M$n_sightings_in_window_n)
    }
  }

  rsf_corr_full <- get_obj("rsf_corr_full_df")
  if (!is.null(rsf_corr_full) && is.data.frame(rsf_corr_full)) {
    n_dogs_cf <- length(unique(rsf_corr_full$Nome_clean))
    n_obs_cf  <- as.integer(sum(rsf_corr_full$used == 1L, na.rm = TRUE))
    M$n_dogs_rsf_full_strip      <- n_dogs_cf
    M$n_sightings_rsf_full_strip <- fmt_int_comma(n_obs_cf)
    if (!is.null(rsf_full)) {
      n_obs_full <- as.integer(sum(rsf_full$used == 1L, na.rm = TRUE))
      M$n_sightings_off_strip <- as.integer(n_obs_full - n_obs_cf)
    }
  }

  rsf_corr_surv <- get_obj("rsf_corr_survey_df")
  if (!is.null(rsf_corr_surv) && is.data.frame(rsf_corr_surv)) {
    M$n_dogs_rsf_aligned           <- length(unique(rsf_corr_surv$Nome_clean))
    M$n_sightings_rsf_aligned_strip <- fmt_int_comma(sum(rsf_corr_surv$used == 1L, na.rm = TRUE))
  }

  rsf_corr_ge3 <- get_obj("rsf_corr_survey_ge3_df")
  if (!is.null(rsf_corr_ge3) && is.data.frame(rsf_corr_ge3)) {
    M$n_dogs_rsf_aligned_ge3      <- length(unique(rsf_corr_ge3$Nome_clean))
    M$n_sightings_rsf_aligned_ge3 <- fmt_int_comma(sum(rsf_corr_ge3$used == 1L, na.rm = TRUE))
  }

  # Matched buildings (Stage 6)
  n_mb <- get_obj("n_matched_bldgs")
  if (!is.null(n_mb)) M$n_matched_buildings <- as.integer(n_mb)

  # Variance-explained, dispersion, and concordance metrics across scales (v30)
  fmt3 <- function(x) if (is.null(x) || length(x) == 0L || !is.finite(as.numeric(x)[1])) "NA" else sprintf("%.3f", as.numeric(x)[1])

  icc_t <- get_obj("icc_sens_tbl")
  if (!is.null(icc_t) && is.data.frame(icc_t) && nrow(icc_t) >= 1L) {
    M$icc_easting  <- fmt3(icc_t$Easting_ICC[1])
    M$icc_northing <- fmt3(icc_t$Northing_ICC[1])
  }

  ppm_f <- get_obj("ppm_fit_tbl")
  if (!is.null(ppm_f) && is.data.frame(ppm_f)) {
    v_2d <- ppm_f$Value[grepl("2D medoid ppm \\(daily food \\+", ppm_f$Model)]
    v_ln <- ppm_f$Value[grepl("Linear-network medoid lppm \\(daily food distance", ppm_f$Model)]
    if (length(v_2d) >= 1L) M$ppm_multi_mcfadden  <- fmt3(v_2d[1])
    if (length(v_ln) >= 1L) M$lppm_daily_mcfadden <- fmt3(v_ln[1])
  }

  q_fit <- get_obj("quadrat_fit_tbl")
  if (!is.null(q_fit) && is.data.frame(q_fit)) {
    r_q1 <- q_fit[grepl("combined daily food, n=52", q_fit$Model), , drop = FALSE]
    r_q2 <- q_fit[grepl("permanent vs\\. daily community, n=52", q_fit$Model), , drop = FALSE]
    if (nrow(r_q1) >= 1L) {
      M$quadrat_nb_mcfadden   <- fmt3(r_q1$McFadden_R2[1])
      M$quadrat_nb_nagelkerke <- fmt3(r_q1$Nagelkerke_R2[1])
      M$quadrat_nb_resp_r2    <- fmt3(r_q1$Resp_R2[1])
    }
    if (nrow(r_q2) >= 1L) {
      M$quadrat_split_nagelkerke <- fmt3(r_q2$Nagelkerke_R2[1])
      M$quadrat_split_resp_r2    <- fmt3(r_q2$Resp_R2[1])
    }
  }

  rsf_f <- get_obj("rsf_mcp_fit_tbl")
  if (!is.null(rsf_f) && is.data.frame(rsf_f)) {
    r_m1 <- rsf_f[grepl("95% MCP trait OLS", rsf_f$Model), , drop = FALSE]
    r_m2 <- rsf_f[grepl("95% MCP full RDH OLS", rsf_f$Model), , drop = FALSE]
    r_c1 <- rsf_f[grepl("Aligned conditional logistic", rsf_f$Model), , drop = FALSE]
    r_c2 <- rsf_f[grepl("Full-period 5-predictor", rsf_f$Model), , drop = FALSE]
    if (nrow(r_m1) >= 1L) {
      M$r2_mcp_n10     <- fmt3(r_m1$R2_or_PseudoR2[1])
      M$adj_r2_mcp_n10 <- fmt3(r_m1$AdjR2_or_Cindex[1])
    }
    if (nrow(r_m2) >= 1L) {
      M$r2_rdh_n10     <- fmt3(r_m2$R2_or_PseudoR2[1])
      M$adj_r2_rdh_n10 <- fmt3(r_m2$AdjR2_or_Cindex[1])
    }
    if (nrow(r_c1) >= 1L) {
      M$clogit_aligned_mcfadden <- fmt3(r_c1$R2_or_PseudoR2[1])
      M$clogit_aligned_cindex   <- fmt3(r_c1$AdjR2_or_Cindex[1])
    }
    if (nrow(r_c2) >= 1L) {
      M$clogit_full_mcfadden <- fmt3(r_c2$R2_or_PseudoR2[1])
      M$clogit_full_cindex   <- fmt3(r_c2$AdjR2_or_Cindex[1])
    }
  }

  b_diag <- get_obj("bldg_tweedie_diag_tbl")
  if (!is.null(b_diag) && is.data.frame(b_diag)) {
    r_bs <- b_diag[b_diag$Period == "Food-Mapping Window" & grepl("Overall", b_diag$Model), , drop = FALSE]
    r_bf <- b_diag[b_diag$Period == "Full Period" & grepl("Overall", b_diag$Model), , drop = FALSE]
    if (nrow(r_bs) >= 1L) {
      if ("CoxSnell_R2" %in% names(r_bs)) M$bldg_tw_survey_cox_snell <- fmt3(r_bs$CoxSnell_R2[1])
      M$bldg_tw_survey_resp_r2 <- fmt3(r_bs$Resp_R2[1])
      M$bldg_tw_survey_phi     <- fmt3(r_bs$Phi[1])
    }
    if (nrow(r_bf) >= 1L) {
      if ("CoxSnell_R2" %in% names(r_bf)) M$bldg_tw_full_cox_snell <- fmt3(r_bf$CoxSnell_R2[1])
      M$bldg_tw_full_resp_r2 <- fmt3(r_bf$Resp_R2[1])
      M$bldg_tw_full_phi     <- fmt3(r_bf$Phi[1])
    }
  }

  # Stage 7 cross-scale CV & unit-invariant metrics (v38)
  if (exists("cv_summary_metrics", envir = envir, inherits = FALSE)) {
    cvm <- get("cv_summary_metrics", envir = envir, inherits = FALSE)
    if (is.list(cvm)) {
      for (nm in names(cvm)) {
        val <- cvm[[nm]]
        if (is.numeric(val) && length(val) == 1L && is.finite(val)) {
          M[[nm]] <- sprintf("%.3f", val)
        }
      }
    }
  }

  M
}

export_manuscript_metrics <- function(envir = parent.frame(), path = "out_rds/manuscript_metrics.json") {
  M <- build_manuscript_metrics(envir = envir)
  # Keep canonical scalar keys expected to appear verbatim in the PeerJ manuscript
  export_keys <- c(
    "manuscript_title",
    "study_area_ha", "n_dogs_cataloged", "n_dogs_in_window",
    "n_sightings_total", "n_sightings_in_window", "n_sightings_female", "n_sightings_male",
    "n_dogs_resighted", "n_consec_pairs",
    "n_survey_quadrats", "n_perm_outlets", "n_daily_comm_stations",
    "n_dogs_rsf_full", "n_sightings_rsf_full_area", "n_sightings_rsf_full_strip",
    "n_dogs_rsf_aligned", "n_sightings_rsf_aligned_strip", "n_matched_buildings"
  )
  out <- M[intersect(export_keys, names(M))]
  out <- out[!vapply(out, function(x) is.null(x) || length(x) == 0L || identical(x, "NA"), logical(1))]
  if (length(out) == 0L) return(invisible(M))

  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    jsonlite::write_json(out, path = path, auto_unbox = TRUE, pretty = TRUE)
  } else {
    # Base-R JSON fallback
    kv <- vapply(names(out), function(k) {
      v <- out[[k]]
      val_str <- if (is.numeric(v)) as.character(v) else paste0('"', gsub('"', '\\"', as.character(v), fixed = TRUE), '"')
      paste0('  "', k, '": ', val_str)
    }, character(1))
    writeLines(c("{", paste(kv, collapse = ",\n"), "}"), con = path)
  }

  var_keys <- c(
    "icc_easting", "icc_northing",
    "ppm_multi_mcfadden", "lppm_daily_mcfadden",
    "r2_mcp_n10", "adj_r2_mcp_n10", "r2_rdh_n10", "adj_r2_rdh_n10",
    "quadrat_nb_mcfadden", "quadrat_nb_nagelkerke", "quadrat_nb_resp_r2",
    "quadrat_split_nagelkerke", "quadrat_split_resp_r2",
    "bldg_tw_survey_cox_snell", "bldg_tw_survey_resp_r2", "bldg_tw_survey_phi",
    "bldg_tw_full_cox_snell", "bldg_tw_full_resp_r2", "bldg_tw_full_phi",
    "clogit_aligned_mcfadden", "clogit_aligned_cindex",
    "clogit_full_mcfadden", "clogit_full_cindex",
    "lppm_daily_r2_lik", "lppm_daily_kl_cv", "lppm_daily_boyce_rho",
    "quad_nb_food_rho_cv", "quad_nb_food_r2_lik",
    "quad_nb_full_rho_cv", "quad_nb_full_kl_cv", "quad_nb_full_r2_lik", "quad_nb_full_d2",
    "quad_tw_food_rho_cv", "quad_tw_food_r2_lik",
    "quad_tw_full_rho_cv", "quad_tw_full_r2_lik",
    "bldg_surv_any_rho_cv", "bldg_surv_any_kl_cv", "bldg_surv_any_r2_lik", "bldg_surv_any_d2",
    "clogit_surv_full_rho_cv", "clogit_surv_full_kl_cv", "clogit_surv_full_c_cv", "clogit_surv_full_r2_lik",
    "clogit_full_5_rho_cv", "clogit_full_5_kl_cv", "clogit_full_5_c_cv", "clogit_full_5_r2_lik",
    "mcp_rdh_rho_cv", "mcp_rdh_r2_cv", "mcp_pfb_full_rho_cv", "mcp_pfb_full_r2_cv"
  )
  var_out <- M[intersect(var_keys, names(M))]
  var_out <- var_out[!vapply(var_out, function(x) is.null(x) || length(x) == 0L || identical(x, "NA"), logical(1))]
  if (length(var_out) > 0L && requireNamespace("jsonlite", quietly = TRUE)) {
    jsonlite::write_json(var_out, path = file.path(dirname(path), "variance_metrics.json"), auto_unbox = TRUE, pretty = TRUE)
  }
  invisible(M)
}


# ==============================================================================
# Variance-Explained / Explanatory-Power Helpers (v35)
# ==============================================================================
# Scale-invariant Cox-Snell R2 and response-scale R2 are computed for all
# glmmTMB models. McFadden and Nagelkerke pseudo-R2 require discrete probability
# mass functions bounded above by L <= 1 (logLik <= 0) and are suppressed (NA)
# for continuous or semi-continuous densities (e.g., Tweedie rates) where logLik
# depends on response scaling/units.
calc_glmmtmb_r2 <- function(mod, null_mod, y_obs = NULL) {
  out <- list(
    mcfadden_r2   = NA_real_,
    cox_snell_r2  = NA_real_,
    nagelkerke_r2 = NA_real_,
    resp_r2       = NA_real_
  )
  if (is.null(mod) || is.null(null_mod)) return(out)
  fam_nm <- tryCatch(tolower(as.character(stats::family(mod)$family[1])), error = function(e) "")
  is_discrete <- fam_nm %in% c(
    "poisson", "nbinom1", "nbinom2", "binomial", "genpois", "compois",
    "truncated_poisson", "truncated_nbinom1", "truncated_nbinom2"
  )
  ll_f <- tryCatch(as.numeric(stats::logLik(mod)), error = function(e) NA_real_)
  ll_0 <- tryCatch(as.numeric(stats::logLik(null_mod)), error = function(e) NA_real_)
  n_ob <- tryCatch(as.numeric(stats::nobs(mod)), error = function(e) NA_real_)
  if (is.finite(ll_f) && is.finite(ll_0) && is.finite(n_ob) && n_ob > 0) {
    lr_diff <- max(0, 2 * (ll_f - ll_0))
    r2_cs   <- 1 - exp(-lr_diff / n_ob)
    out$cox_snell_r2 <- min(1, max(0, r2_cs))
    if (is_discrete && ll_0 < 0) {
      out$mcfadden_r2 <- max(0, 1 - (ll_f / ll_0))
      max_cs <- 1 - exp(2 * ll_0 / n_ob)
      out$nagelkerke_r2 <- if (is.finite(max_cs) && max_cs > 1e-8) {
        min(1, max(0, r2_cs / max_cs))
      } else {
        min(1, max(0, r2_cs))
      }
    }
  }
  if (!is.null(y_obs)) {
    yhat <- tryCatch(as.numeric(stats::fitted(mod)), error = function(e) NULL)
    if (!is.null(yhat) && length(yhat) == length(y_obs)) {
      ok <- is.finite(y_obs) & is.finite(yhat)
      if (sum(ok) >= 3 && stats::sd(y_obs[ok]) > 0 && stats::sd(yhat[ok]) > 0) {
        out$resp_r2 <- as.numeric(stats::cor(y_obs[ok], yhat[ok])^2)
      }
    }
  }
  out
}

calc_clogit_fit <- function(mod) {
  out <- list(concordance = NA_real_, mcfadden_r2 = NA_real_)
  if (is.null(mod)) return(out)
  out$concordance <- tryCatch(as.numeric(summary(mod)$concordance[1]), error = function(e) NA_real_)
  out$mcfadden_r2 <- tryCatch({
    ll <- mod$loglik
    if (length(ll) >= 2 && is.finite(ll[1]) && ll[1] < 0) max(0, 1 - ll[2] / ll[1]) else NA_real_
  }, error = function(e) NA_real_)
  out
}
