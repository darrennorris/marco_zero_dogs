# ==============================================================================
# 05_building_models.R — Building-Level Area & Corridor-Exposure Matching,
#                        Effort-Standardized Bootstrap, Community-Only Check,
#                        & Figure 3-Mirrored Tweedie Rate Models
# ==============================================================================

source("R/00_helpers.R")
load_stage_rds("01_data_and_spatial")
load_stage_rds("03_quadrat_models")

# Always enforce figures/ output directory after loading prior stage RDS files
fig_dir <- "figures"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

.stage_pre_objs <- ls(all.names = FALSE)

.stage_log <- capture.output({
# --- Chunk: bldg-food-area-matching ---
if (!is.null(buildings_utm) && nrow(buildings_utm) > 0) {
  # 1. Assign unique ID and footprint area (m^2) to every building in predios layer, restricted to surveyed campus window
  predios_all <- buildings_utm |>
    mutate(
      building_id  = sprintf("BLDG_%03d", row_number()),
      bldg_area_m2 = as.numeric(sf::st_area(sf::st_geometry(buildings_utm)))
    )

  in_survey_idx <- lengths(sf::st_intersects(predios_all, study_poly)) > 0
  predios_survey <- predios_all[in_survey_idx, ]

  cat(sprintf(
    "Predios layer: %d total campus building polygons; %d intersect the %.2f ha surveyed campus area.\n",
    nrow(predios_all), nrow(predios_survey), study_area_ha
  ))

  # 2. Join community feeding stations (Daily or Weekly) AND permanent campus food outlets to closest building
  comm_feeders_dw <- feeders_stations |>
    filter(status_class %in% c("Daily", "Weekly")) |>
    sf::st_as_sf(coords = c("longitude_x", "latitude_y"), crs = 4326, remove = FALSE) |>
    sf::st_transform(crs = target_crs)

  nearest_bldg_f_idx <- sf::st_nearest_feature(comm_feeders_dw, predios_survey)
  comm_feeders_dw <- comm_feeders_dw |>
    mutate(
      building_id    = predios_survey$building_id[nearest_bldg_f_idx],
      dist_to_bldg_m = as.numeric(sf::st_distance(sf::st_geometry(comm_feeders_dw), predios_survey[nearest_bldg_f_idx, ], by_element = TRUE))
    )

  feeder_bldg_summary <- comm_feeders_dw |>
    sf::st_drop_geometry() |>
    group_by(building_id) |>
    summarise(
      n_dw_comm_feeders = n(),
      n_daily_feeders   = sum(status_class == "Daily"),
      n_weekly_feeders  = sum(status_class == "Weekly"),
      max_feeder_dist_m = max(dist_to_bldg_m, na.rm = TRUE),
      .groups = "drop"
    )

  nearest_bldg_h_idx <- sf::st_nearest_feature(human_sf, predios_survey)
  human_bldg_joined <- human_sf |>
    mutate(
      building_id    = predios_survey$building_id[nearest_bldg_h_idx],
      dist_to_bldg_m = as.numeric(sf::st_distance(sf::st_geometry(human_sf), predios_survey[nearest_bldg_h_idx, ], by_element = TRUE))
    )

  perm_bldg_summary <- human_bldg_joined |>
    sf::st_drop_geometry() |>
    group_by(building_id) |>
    summarise(
      n_perm_outlets  = n(),
      max_perm_dist_m = max(dist_to_bldg_m, na.rm = TRUE),
      .groups = "drop"
    )

  predios_classified_raw <- predios_survey |>
    left_join(feeder_bldg_summary, by = "building_id") |>
    left_join(perm_bldg_summary, by = "building_id") |>
    mutate(
      n_dw_comm_feeders  = replace_na(n_dw_comm_feeders, 0L),
      n_daily_feeders    = replace_na(n_daily_feeders, 0L),
      n_weekly_feeders   = replace_na(n_weekly_feeders, 0L),
      n_perm_outlets     = replace_na(n_perm_outlets, 0L),
      n_food_sources     = n_dw_comm_feeders + n_perm_outlets,
      has_dw_comm_feeder = n_dw_comm_feeders > 0L,
      has_perm_outlet    = n_perm_outlets > 0L,
      has_food           = has_dw_comm_feeder | has_perm_outlet,
      feeder_group       = factor(
        ifelse(has_food, "With food source", "Without food source"),
        levels = c("Without food source", "With food source")
      )
    )

  # 3. Route-distance filter + local strip-equivalent exposure inside bldg_buf20
  #    Mirrors Figure 3: walkway_area_ha / 4.0 (40 m corridor width = 4.0 ha per corridor-equivalent km)
  if (exists("footways_lines") && !is.null(footways_lines) && nrow(footways_lines) > 0) {
    routes_union_75 <- sf::st_union(footways_lines)
    predios_classified_raw <- predios_classified_raw |>
      mutate(dist_to_route_m = as.numeric(sf::st_distance(sf::st_geometry(predios_classified_raw), routes_union_75)))
    n_excl_route_75 <- sum(!predios_classified_raw$has_food & predios_classified_raw$dist_to_route_m > 20.0)
    predios_all_survey_75 <- predios_classified_raw
    predios_route_matched <- predios_classified_raw |>
      filter(has_food | dist_to_route_m <= 20.0)
  } else {
    predios_classified_raw <- predios_classified_raw |>
      mutate(dist_to_route_m = NA_real_)
    n_excl_route_75 <- 0L
    predios_all_survey_75 <- predios_classified_raw
    predios_route_matched <- predios_classified_raw
  }

  # Compute walkway_buf20 area (ha) inside each building's 20 m buffer (bldg_buf20)
  if (exists("walkway_buf20") && !is.null(walkway_buf20)) {
    bldg_buf20_all <- sf::st_buffer(predios_route_matched[, "building_id"], dist = 20)
    bldg_corr_inter <- suppressWarnings(
      sf::st_intersection(
        bldg_buf20_all,
        sf::st_sf(geometry = sf::st_geometry(walkway_buf20))
      )
    )
    bldg_corr_tbl <- bldg_corr_inter |>
      mutate(area_ha = as.numeric(sf::st_area(sf::st_geometry(bldg_corr_inter))) / 10000) |>
      sf::st_drop_geometry() |>
      group_by(building_id) |>
      summarise(walkway_area_ha = sum(area_ha, na.rm = TRUE), .groups = "drop")

    predios_route_matched <- predios_route_matched |>
      left_join(bldg_corr_tbl, by = "building_id") |>
      mutate(
        walkway_area_ha   = replace_na(walkway_area_ha, 0),
        corridor_equiv_km = walkway_area_ha / 4.0
      )
  } else {
    stop("walkway_buf20 is required to compute strip-equivalent exposure (walkway_area_ha / 4.0) inside bldg_buf20.")
  }

  # 4. Joint common-support matching on BOTH footprint area AND local strip-equivalent exposure
  area_with <- predios_route_matched$bldg_area_m2[predios_route_matched$has_food]
  area_min_with  <- min(area_with, na.rm = TRUE)
  area_max_with  <- max(area_with, na.rm = TRUE)
  area_med_with  <- median(area_with, na.rm = TRUE)
  area_mean_with <- mean(area_with, na.rm = TRUE)

  effort_with <- predios_route_matched$corridor_equiv_km[predios_route_matched$has_food]
  effort_min_with  <- min(effort_with, na.rm = TRUE)
  effort_max_with  <- max(effort_with, na.rm = TRUE)
  effort_med_with  <- median(effort_with, na.rm = TRUE)
  effort_mean_with <- mean(effort_with, na.rm = TRUE)

  area_without_pre   <- predios_route_matched$bldg_area_m2[!predios_route_matched$has_food]
  effort_without_pre <- predios_route_matched$corridor_equiv_km[!predios_route_matched$has_food]

  # Step 4a: footprint-area filter count
  predios_area_matched <- predios_route_matched |>
    filter(has_food | (bldg_area_m2 >= area_min_with & bldg_area_m2 <= area_max_with))
  n_excl_area_small <- sum(area_without_pre < area_min_with, na.rm = TRUE)
  n_excl_area_large <- sum(area_without_pre > area_max_with, na.rm = TRUE)
  n_excl_area_75    <- n_excl_area_small + n_excl_area_large

  # Step 4b: strip-equivalent exposure filter on area-matched pool
  effort_without_after_area <- predios_area_matched$corridor_equiv_km[!predios_area_matched$has_food]
  n_excl_effort_low  <- sum(effort_without_after_area < effort_min_with, na.rm = TRUE)
  n_excl_effort_high <- sum(effort_without_after_area > effort_max_with, na.rm = TRUE)
  n_excl_effort_75   <- n_excl_effort_low + n_excl_effort_high

  predios_classified <- predios_area_matched |>
    filter(has_food | (corridor_equiv_km >= effort_min_with & corridor_equiv_km <= effort_max_with)) |>
    mutate(
      w_norm = walkway_area_ha / mean(walkway_area_ha, na.rm = TRUE)
    )

  area_without_matched   <- predios_classified$bldg_area_m2[!predios_classified$has_food]
  effort_without_matched <- predios_classified$corridor_equiv_km[!predios_classified$has_food]

  n_with      <- sum(predios_classified$has_food)
  n_without   <- sum(!predios_classified$has_food)
  n_comm_only <- sum(predios_classified$has_dw_comm_feeder & !predios_classified$has_perm_outlet)
  n_perm_only <- sum(!predios_classified$has_dw_comm_feeder & predios_classified$has_perm_outlet)
  n_both_food <- sum(predios_classified$has_dw_comm_feeder & predios_classified$has_perm_outlet)

  cat(sprintf(
    "Combined food sources (%d daily/weekly community feeding stations [%d daily, %d weekly, max dist = %.2f m] + %d permanent outlets [max dist = %.2f m]) joined to %d unique buildings (%d community-only, %d permanent-only, %d both).\n",
    nrow(comm_feeders_dw),
    sum(comm_feeders_dw$status_class == "Daily"),
    sum(comm_feeders_dw$status_class == "Weekly"),
    max(comm_feeders_dw$dist_to_bldg_m, na.rm = TRUE),
    nrow(human_bldg_joined),
    max(human_bldg_joined$dist_to_bldg_m, na.rm = TRUE),
    n_with, n_comm_only, n_perm_only, n_both_food
  ))
  cat(sprintf(
    "With-food building area (n = %d): mean = %.1f m^2, median = %.1f m^2, range = [%.1f, %.1f] m^2.\n",
    n_with, area_mean_with, area_med_with, area_min_with, area_max_with
  ))
  cat(sprintf(
    "With-food local strip-equivalent exposure inside bldg_buf20 (walkway_area_ha / 4.0; n = %d): mean = %.4f km, median = %.4f km, range = [%.4f, %.4f] km.\n",
    n_with, effort_mean_with, effort_med_with, effort_min_with, effort_max_with
  ))
  cat(sprintf(
    "Without-food building filtering: excluded %d buildings > 20 m from survey routes; from %d route-adjacent without-food buildings, excluded %d outside the with-food area range (%d smaller than %.1f m^2, %d larger than %.1f m^2); from the remaining %d area-matched buildings, excluded %d outside the with-food corridor-exposure range (%d below %.4f km, %d above %.4f km), retaining %d jointly area- and effort-matched without-food buildings.\n",
    n_excl_route_75, length(area_without_pre), n_excl_area_75,
    n_excl_area_small, area_min_with, n_excl_area_large, area_max_with,
    length(effort_without_after_area), n_excl_effort_75,
    n_excl_effort_low, effort_min_with, n_excl_effort_high, effort_max_with,
    n_without
  ))

  # Building footprint-area summary table (Supplemental Information)
  area_summary_tbl <- bind_rows(
    tibble(
      Group = "With food source (Permanent + Daily/Weekly)",
      n = length(area_with),
      Mean_m2 = round(mean(area_with), 1),
      SD_m2 = round(sd(area_with), 1),
      Median_m2 = round(median(area_with), 1),
      IQR_m2 = sprintf("%.1f-%.1f", quantile(area_with, 0.25), quantile(area_with, 0.75)),
      Min_m2 = round(min(area_with), 1),
      Max_m2 = round(max(area_with), 1)
    ),
    tibble(
      Group = "Without food source (<= 20 m route, before area/effort filters)",
      n = length(area_without_pre),
      Mean_m2 = round(mean(area_without_pre), 1),
      SD_m2 = round(sd(area_without_pre), 1),
      Median_m2 = round(median(area_without_pre), 1),
      IQR_m2 = sprintf("%.1f-%.1f", quantile(area_without_pre, 0.25), quantile(area_without_pre, 0.75)),
      Min_m2 = round(min(area_without_pre), 1),
      Max_m2 = round(max(area_without_pre), 1)
    ),
    tibble(
      Group = "Without food source (jointly area- and effort-matched)",
      n = length(area_without_matched),
      Mean_m2 = round(mean(area_without_matched), 1),
      SD_m2 = round(sd(area_without_matched), 1),
      Median_m2 = round(median(area_without_matched), 1),
      IQR_m2 = sprintf("%.1f-%.1f", quantile(area_without_matched, 0.25), quantile(area_without_matched, 0.75)),
      Min_m2 = round(min(area_without_matched), 1),
      Max_m2 = round(max(area_without_matched), 1)
    )
  )
  bldg_area_summary <- area_summary_tbl

  # Strip-equivalent exposure summary table (Supplemental Information)
  bldg_effort_summary <- bind_rows(
    tibble(
      Group = "With food source (Permanent + Daily/Weekly)",
      n = length(effort_with),
      Mean_km = round(mean(effort_with), 4),
      SD_km = round(sd(effort_with), 4),
      Median_km = round(median(effort_with), 4),
      IQR_km = sprintf("%.4f-%.4f", quantile(effort_with, 0.25), quantile(effort_with, 0.75)),
      Min_km = round(min(effort_with), 4),
      Max_km = round(max(effort_with), 4)
    ),
    tibble(
      Group = "Without food source (<= 20 m route, before area/effort filters)",
      n = length(effort_without_pre),
      Mean_km = round(mean(effort_without_pre), 4),
      SD_km = round(sd(effort_without_pre), 4),
      Median_km = round(median(effort_without_pre), 4),
      IQR_km = sprintf("%.4f-%.4f", quantile(effort_without_pre, 0.25), quantile(effort_without_pre, 0.75)),
      Min_km = round(min(effort_without_pre), 4),
      Max_km = round(max(effort_without_pre), 4)
    ),
    tibble(
      Group = "Without food source (jointly area- and effort-matched)",
      n = length(effort_without_matched),
      Mean_km = round(mean(effort_without_matched), 4),
      SD_km = round(sd(effort_without_matched), 4),
      Median_km = round(median(effort_without_matched), 4),
      IQR_km = sprintf("%.4f-%.4f", quantile(effort_without_matched, 0.25), quantile(effort_without_matched, 0.75)),
      Min_km = round(min(effort_without_matched), 4),
      Max_km = round(max(effort_without_matched), 4)
    )
  )

  print(knitr::kable(
    area_summary_tbl,
    caption = "Table S9A. Building polygon footprint area (m^2) summary for with-food buildings (permanent outlets + daily/weekly community feeding stations) and without-food buildings before and after joint area- and effort-range matching (Supplemental Information)"
  ))
  print(knitr::kable(
    bldg_effort_summary,
    caption = "Local strip-equivalent exposure inside 20 m building buffers (walkway_area_ha / 4.0, km) before and after joint area- and effort-range matching (Supplemental Information)"
  ))

  # 5. Back-to-back histograms (Hmisc::histbackback) + Kolmogorov-Smirnov distribution tests
  area_brks   <- pretty(range(c(area_with, area_without_matched), na.rm = TRUE), n = 10)
  effort_brks <- pretty(range(c(effort_with, effort_without_matched), na.rm = TRUE), n = 10)
  has_hmisc   <- requireNamespace("Hmisc", quietly = TRUE)

  plot_bldg_histbackback <- function(val_wo, val_w, brks, ks_prop_res, ks_raw_res,
                                     ylab_txt = "Building footprint area (m^2)",
                                     main_txt = "Building Area Matching: Density Back-to-Back Histogram (Joint Area & Effort Filtered)") {
    op <- par(mar = c(5.2, 5.2, 4.2, 2.0))
    on.exit(par(op), add = TRUE)
    if (has_hmisc) {
      hb <- Hmisc::histbackback(
        x = val_wo,
        y = val_w,
        brks = brks,
        xlab = c(
          sprintf("Without food (n = %d; density)", length(val_wo)),
          sprintf("With food (n = %d; density)", length(val_w))
        ),
        probability = TRUE
      )
      barplot(-hb$left, col = "#BDBDBD", horiz = TRUE, space = 0, add = TRUE, axes = FALSE)
      barplot(hb$right, col = "#0072B2", horiz = TRUE, space = 0, add = TRUE, axes = FALSE)
    } else {
      h_wo <- hist(val_wo, breaks = brks, plot = FALSE)
      h_w  <- hist(val_w,  breaks = brks, plot = FALSE)
      hb <- list(
        left   = h_wo$counts / sum(h_wo$counts),
        right  = h_w$counts  / sum(h_w$counts),
        breaks = brks
      )
      max_p <- max(c(hb$left, hb$right), 0.05)
      barplot(
        -hb$left, col = "#BDBDBD", horiz = TRUE, space = 0,
        xlim = c(-max_p * 1.1, max_p * 1.1),
        names.arg = sprintf("%.2f-%.2f", brks[-length(brks)], brks[-1]),
        las = 1,
        xlab = sprintf("Without food (n = %d)  <-- Relative frequency (density) -->  With food (n = %d)", length(val_wo), length(val_w))
      )
      barplot(hb$right, col = "#0072B2", horiz = TRUE, space = 0, add = TRUE, axes = FALSE)
      abline(v = 0, lwd = 1.2)
    }
    mtext(ylab_txt, side = 2, line = 3.8, cex = 1.0)
    title(main = main_txt, cex.main = 1.05)
    if (!is.null(ks_prop_res) && !is.null(ks_raw_res)) {
      mtext(
        sprintf(
          "KS test (bin proportions): D = %.3f, p = %.3f  |  KS test (continuous): D = %.3f, p = %.3f",
          unname(ks_prop_res$statistic), ks_prop_res$p.value,
          unname(ks_raw_res$statistic), ks_raw_res$p.value
        ),
        side = 3, line = 0.4, cex = 0.88, col = "grey25"
      )
    }
    invisible(hb)
  }

  # Footprint-area KS tests
  h_wo_counts <- hist(area_without_matched, breaks = area_brks, plot = FALSE)$counts
  h_w_counts  <- hist(area_with,            breaks = area_brks, plot = FALSE)$counts
  h_wo_props  <- h_wo_counts / sum(h_wo_counts)
  h_w_props   <- h_w_counts  / sum(h_w_counts)

  ks_hist_counts <- suppressWarnings(ks.test(h_wo_counts, h_w_counts))
  ks_hist_props  <- suppressWarnings(ks.test(h_wo_props,  h_w_props))
  ks_continuous  <- suppressWarnings(ks.test(area_without_matched, area_with))

  # Strip-equivalent exposure KS tests
  he_wo_counts <- hist(effort_without_matched, breaks = effort_brks, plot = FALSE)$counts
  he_w_counts  <- hist(effort_with,            breaks = effort_brks, plot = FALSE)$counts
  he_wo_props  <- he_wo_counts / sum(he_wo_counts)
  he_w_props   <- he_w_counts  / sum(he_w_counts)

  ks_effort_hist_counts <- suppressWarnings(ks.test(he_wo_counts, he_w_counts))
  ks_effort_hist_props  <- suppressWarnings(ks.test(he_wo_props,  he_w_props))
  ks_effort_continuous  <- suppressWarnings(ks.test(effort_without_matched, effort_with))

  # Save standalone PNGs (Supplemental Information)
  fig_dir <- "figures"
  dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

  png(file.path(fig_dir, "fig_bldg_area_matching_histbackback_v20.png"), width = 8.5, height = 5.8, units = "in", res = 300, bg = "white")
  plot_bldg_histbackback(area_without_matched, area_with, area_brks, ks_hist_props, ks_continuous)
  dev.off()

  png(file.path(fig_dir, "fig_bldg_effort_matching_histbackback_v21.png"), width = 8.5, height = 5.8, units = "in", res = 300, bg = "white")
  plot_bldg_histbackback(
    effort_without_matched, effort_with, effort_brks,
    ks_effort_hist_props, ks_effort_continuous,
    ylab_txt = "Strip-equivalent exposure inside 20 m buffer (km)",
    main_txt = "Building Effort Matching: Density Back-to-Back Histogram (Joint Area & Effort Filtered)"
  )
  dev.off()

  ks_tbl <- tibble(
    KS_Test = c(
      "Footprint area: back-to-back histogram bin counts",
      "Footprint area: back-to-back histogram bin proportions",
      "Footprint area: continuous distributions (m^2; without-food vs. with-food)",
      "Survey-strip exposure: back-to-back histogram bin counts",
      "Survey-strip exposure: back-to-back histogram bin proportions",
      "Survey-strip exposure: continuous distributions (km; without-food vs. with-food)"
    ),
    n_or_bins = c(
      sprintf("%d bins", length(h_wo_counts)),
      sprintf("%d bins", length(h_wo_props)),
      sprintf("n = %d vs. n = %d", length(area_without_matched), length(area_with)),
      sprintf("%d bins", length(he_wo_counts)),
      sprintf("%d bins", length(he_wo_props)),
      sprintf("n = %d vs. n = %d", length(effort_without_matched), length(effort_with))
    ),
    D_statistic = round(c(
      unname(ks_hist_counts$statistic),
      unname(ks_hist_props$statistic),
      unname(ks_continuous$statistic),
      unname(ks_effort_hist_counts$statistic),
      unname(ks_effort_hist_props$statistic),
      unname(ks_effort_continuous$statistic)
    ), 4),
    p_value = signif(c(
      ks_hist_counts$p.value,
      ks_hist_props$p.value,
      ks_continuous$p.value,
      ks_effort_hist_counts$p.value,
      ks_effort_hist_props$p.value,
      ks_effort_continuous$p.value
    ), 4)
  )
  ks_summary_tbl <- ks_tbl

  print(knitr::kable(
    ks_tbl,
    caption = "Two-sample Kolmogorov-Smirnov (KS) tests verifying building footprint area and strip-equivalent exposure equivalence between jointly matched without-food and with-food building groups (Supplemental Information)"
  ))
} else {
  cat("Skipping Section 5: buildings_utm (predios layer from marco_zero_2026_31982.gpkg) not loaded.\n")
}

# --- Chunk: bldg-community-feeder-analysis ---
if (exists("predios_classified") && !is.null(predios_classified) && nrow(predios_classified) > 0) {
  # Helper to join dog sightings strictly < 5 m to nearest building & run effort-standardized rate summary + bootstrap
  run_bldg_feeder_test <- function(dog_sf, period_label, n_survey_days, B = 10000L, seed = 2026L) {
    dogs_only <- dog_sf |> filter(espécie == "Canis familiaris")
    near_idx  <- sf::st_nearest_feature(dogs_only, predios_all_survey_75)
    near_dist <- as.numeric(sf::st_distance(dogs_only, predios_all_survey_75[near_idx, ], by_element = TRUE))

    dogs_joined <- dogs_only |>
      mutate(
        building_id    = predios_all_survey_75$building_id[near_idx],
        dist_to_bldg_m = near_dist
      )

    dogs_lt5 <- dogs_joined |>
      filter(dist_to_bldg_m < 5.0, building_id %in% predios_classified$building_id)
    cat(sprintf(
      "\n[%s] Dog sightings strictly < 5 m from nearest jointly matched building: %d / %d (%.1f%%; %d unique dogs; %d standardized survey days).\n",
      period_label, nrow(dogs_lt5), nrow(dogs_only),
      100 * nrow(dogs_lt5) / nrow(dogs_only),
      n_distinct(dogs_lt5$Nome_clean), n_survey_days
    ))

    # Count unique individuals per building (All, Female, Male)
    dogs_df <- dogs_lt5 |> sf::st_drop_geometry()
    bldg_all <- dogs_df |>
      group_by(building_id) |>
      summarise(All = n_distinct(Nome_clean), .groups = "drop")
    bldg_fem <- dogs_df |>
      filter(sex == "Female") |>
      group_by(building_id) |>
      summarise(Female = n_distinct(Nome_clean), .groups = "drop")
    bldg_mal <- dogs_df |>
      filter(sex == "Male") |>
      group_by(building_id) |>
      summarise(Male = n_distinct(Nome_clean), .groups = "drop")

    bldg_counts <- predios_classified |>
      sf::st_drop_geometry() |>
      dplyr::select(
        building_id, bldg_area_m2, dist_to_route_m,
        walkway_area_ha, corridor_equiv_km, w_norm,
        feeder_group, has_food, has_dw_comm_feeder, has_perm_outlet,
        n_dw_comm_feeders, n_perm_outlets, n_food_sources
      ) |>
      left_join(bldg_all, by = "building_id") |>
      left_join(bldg_fem, by = "building_id") |>
      left_join(bldg_mal, by = "building_id") |>
      mutate(
        All         = replace_na(All, 0L),
        Female      = replace_na(Female, 0L),
        Male        = replace_na(Male, 0L),
        All_rate    = All    / (corridor_equiv_km * n_survey_days),
        Female_rate = Female / (corridor_equiv_km * n_survey_days),
        Male_rate   = Male   / (corridor_equiv_km * n_survey_days)
      )

    # Long format carrying BOTH raw counts (n_dogs) and effort-standardized rates (y_rate: dogs / km / survey day)
    bldg_long <- bldg_counts |>
      pivot_longer(cols = c(All, Female, Male), names_to = "Group", values_to = "n_dogs") |>
      mutate(
        Group  = factor(Group, levels = c("All", "Female", "Male")),
        y_rate = n_dogs / (corridor_equiv_km * n_survey_days)
      )

    desc_tbl <- bldg_long |>
      group_by(Group, feeder_group) |>
      summarise(
        n_buildings   = n(),
        mean_rate     = round(mean(y_rate), 3),
        sd_rate       = round(sd(y_rate), 3),
        median_rate   = round(median(y_rate), 3),
        iqr_rate      = sprintf("%.3f-%.3f", quantile(y_rate, 0.25), quantile(y_rate, 0.75)),
        mean_dogs     = round(mean(n_dogs), 2),
        median_dogs   = median(n_dogs),
        sum_bldg_dogs = sum(n_dogs),
        .groups = "drop"
      )

    wilcox_tbl <- bldg_long |>
      group_by(Group) |>
      summarise(
        W            = as.numeric(suppressWarnings(wilcox.test(y_rate ~ feeder_group)$statistic)),
        p_wilcox     = suppressWarnings(wilcox.test(y_rate ~ feeder_group)$p.value),
        W_raw        = as.numeric(suppressWarnings(wilcox.test(n_dogs ~ feeder_group)$statistic)),
        p_wilcox_raw = suppressWarnings(wilcox.test(n_dogs ~ feeder_group)$p.value),
        .groups = "drop"
      )

    # Matched-sample bootstrap: sample n_with buildings from "Without food source" (with replacement)
    set.seed(seed)
    with_ids    <- bldg_counts$building_id[bldg_counts$has_food]
    without_ids <- bldg_counts$building_id[!bldg_counts$has_food]
    n_f <- length(with_ids)

    dog_lists_by_group <- list(
      All    = split(dogs_df$Nome_clean, dogs_df$building_id),
      Female = split(dogs_df$Nome_clean[dogs_df$sex == "Female"], dogs_df$building_id[dogs_df$sex == "Female"]),
      Male   = split(dogs_df$Nome_clean[dogs_df$sex == "Male"],   dogs_df$building_id[dogs_df$sex == "Male"])
    )

    boot_rows       <- list()
    boot_draws_list <- list()

    for (grp in c("All", "Female", "Male")) {
      rate_col      <- paste0(grp, "_rate")
      rates_with    <- bldg_counts[[rate_col]][bldg_counts$has_food]
      rates_without <- bldg_counts[[rate_col]][!bldg_counts$has_food]
      vals_with     <- bldg_counts[[grp]][bldg_counts$has_food]
      vals_without  <- bldg_counts[[grp]][!bldg_counts$has_food]

      obs_mean_rate <- mean(rates_with)
      obs_sum       <- sum(vals_with)
      obs_pool      <- length(unique(unlist(dog_lists_by_group[[grp]][with_ids], use.names = FALSE)))

      # Draw B resamples of size n_f from jointly matched buildings without food sources (with replacement)
      idx_mat        <- matrix(sample.int(length(without_ids), size = n_f * B, replace = TRUE), nrow = n_f, ncol = B)
      boot_mean_rate <- colMeans(matrix(rates_without[idx_mat], nrow = n_f, ncol = B))
      boot_sum       <- colSums(matrix(vals_without[idx_mat],  nrow = n_f, ncol = B))

      id_lookup <- dog_lists_by_group[[grp]][without_ids]
      boot_pool <- vapply(seq_len(B), function(b) {
        length(unique(unlist(id_lookup[idx_mat[, b]], use.names = FALSE)))
      }, integer(1))

      # Without-replacement subsampling check (when n_without >= n_f)
      if (length(without_ids) >= n_f) {
        sub_rate <- vapply(seq_len(B), function(b) mean(sample(rates_without, size = n_f, replace = FALSE)), numeric(1))
        sub_rate_ci <- quantile(sub_rate, c(0.025, 0.975))
      } else {
        sub_rate_ci <- c(NA_real_, NA_real_)
      }

      p_two_rate <- (sum(abs(boot_mean_rate - mean(boot_mean_rate)) >= abs(obs_mean_rate - mean(boot_mean_rate))) + 1) / (B + 1)
      p_two_sum  <- (sum(abs(boot_sum       - mean(boot_sum))       >= abs(obs_sum       - mean(boot_sum)))       + 1) / (B + 1)
      p_two_pool <- (sum(abs(boot_pool      - mean(boot_pool))      >= abs(obs_pool      - mean(boot_pool)))      + 1) / (B + 1)

      boot_rows[[grp]] <- tibble(
        Period                 = period_label,
        Group                  = grp,
        n_buildings_sampled    = n_f,
        Pct_Increase_Mean_Rate = round(100 * (obs_mean_rate - mean(rates_without)) / mean(rates_without), 1),
        Obs_Mean_Rate          = round(obs_mean_rate, 3),
        Boot_Mean_Rate         = round(mean(boot_mean_rate), 3),
        Boot_Rate_CI95         = sprintf("[%.3f, %.3f]", quantile(boot_mean_rate, 0.025), quantile(boot_mean_rate, 0.975)),
        Subsample_Rate_CI95    = sprintf("[%.3f, %.3f]", sub_rate_ci[1], sub_rate_ci[2]),
        p_Rate_TwoSided        = signif(p_two_rate, 3),
        Obs_Pooled_Unique_With = obs_pool,
        Boot_Pooled_Mean       = round(mean(boot_pool), 1),
        Boot_Pooled_CI95       = sprintf("[%.1f, %.1f]", quantile(boot_pool, 0.025), quantile(boot_pool, 0.975)),
        p_Pooled_TwoSided      = signif(p_two_pool, 3)
      )

      boot_draws_list[[grp]] <- tibble(
        Group          = factor(grp, levels = c("All", "Female", "Male")),
        boot_mean_rate = boot_mean_rate,
        obs_mean_rate  = obs_mean_rate,
        ci_rate_lo     = unname(quantile(boot_mean_rate, 0.025)),
        ci_rate_hi     = unname(quantile(boot_mean_rate, 0.975)),
        boot_sum       = boot_sum,
        obs_sum        = obs_sum,
        ci_sum_lo      = unname(quantile(boot_sum, 0.025)),
        ci_sum_hi      = unname(quantile(boot_sum, 0.975)),
        boot_pool      = boot_pool,
        obs_pool       = obs_pool,
        ci_pool_lo     = unname(quantile(boot_pool, 0.025)),
        ci_pool_hi     = unname(quantile(boot_pool, 0.975))
      )
    }

    list(
      period        = period_label,
      n_survey_days = n_survey_days,
      bldg_counts   = bldg_counts,
      bldg_long     = bldg_long,
      desc_tbl      = desc_tbl,
      summary_tbl   = desc_tbl,
      wilcox_tbl    = wilcox_tbl,
      boot_tbl      = bind_rows(boot_rows),
      boot_draws    = bind_rows(boot_draws_list)
    )
  }

  res_bldg_full   <- run_bldg_feeder_test(sightings_campus,     "Full Period (2023-2026)",                 n_survey_days = n_std_dates_full)
  res_bldg_survey <- run_bldg_feeder_test(sightings_survey_win, "Food-Mapping Window (Oct 2024-Jan 2026)", n_survey_days = n_std_dates_survey)

  print(knitr::kable(
    res_bldg_full$desc_tbl,
    caption = "Table S10A. Effort-standardized unique dogs (< 5 m; dogs / km / survey day) per jointly area- and effort-matched building — Full Period (2023-2026)"
  ))
  print(knitr::kable(
    res_bldg_survey$desc_tbl,
    caption = "Table S10B. Effort-standardized unique dogs (< 5 m; dogs / km / survey day) per jointly area- and effort-matched building — Food-Mapping Window (Oct 2024-Jan 2026)"
  ))
  print(knitr::kable(
    bind_rows(res_bldg_full$boot_tbl, res_bldg_survey$boot_tbl),
    caption = "Table S11. Matched-sample bootstrap (B = 10,000) comparing observed mean rate (dogs / km / survey day) across n with-food buildings against resampled sets of n jointly area- and effort-matched without-food buildings"
  ))

  # 4. Three-part Figure: (A) All dogs, (B) Female dogs, (C) Male dogs — Violin + Boxplot (dogs / km / survey day)
  make_bldg_3panel_plot <- function(res_obj, out_png, title_suffix) {
    panel_specs <- list(
      list(grp = "All",    tag = "(A) All dogs",    col_with = "#0072B2"),
      list(grp = "Female", tag = "(B) Female dogs", col_with = "#D55E00"),
      list(grp = "Male",   tag = "(C) Male dogs",   col_with = "#009E73")
    )

    plots <- lapply(panel_specs, function(sp) {
      df_p  <- res_obj$bldg_long |> filter(Group == sp$grp)
      p_val <- res_obj$wilcox_tbl$p_wilcox[res_obj$wilcox_tbl$Group == sp$grp]
      p_lbl <- ifelse(p_val < 0.001, "Wilcoxon p < 0.001", sprintf("Wilcoxon p = %.3f", p_val))
      n_lbl <- df_p |>
        group_by(feeder_group) |>
        summarise(n = n(), .groups = "drop") |>
        mutate(x_lbl = sprintf("%s\n(n = %d)", ifelse(feeder_group == "With food source", "With\nfood", "Without\nfood"), n))
      df_p <- df_p |> left_join(n_lbl, by = "feeder_group")
      df_p$x_lbl <- factor(df_p$x_lbl, levels = n_lbl$x_lbl[order(n_lbl$feeder_group)])

      ggplot(df_p, aes(x = x_lbl, y = y_rate, fill = feeder_group)) +
        geom_violin(alpha = 0.35, color = "grey30", trim = TRUE, scale = "width", width = 0.75) +
        geom_boxplot(width = 0.22, outlier.shape = NA, alpha = 0.85, color = "grey15") +
        geom_jitter(width = 0.12, height = 0.0, size = 1.6, alpha = 0.65, color = "grey20") +
        stat_summary(fun = mean, geom = "point", shape = 23, size = 3.0, fill = "white", color = "black", stroke = 0.9) +
        scale_fill_manual(values = c("Without food source" = "#BDBDBD", "With food source" = sp$col_with)) +
        labs(
          title = sp$tag,
          subtitle = p_lbl,
          x = NULL,
          y = if (sp$grp == "All") "Unique dogs / km / survey day (< 5 m)" else NULL
        ) +
        theme_bw(base_size = 11) +
        theme(
          legend.position = "none",
          plot.title = element_text(face = "bold", size = 11.5),
          plot.subtitle = element_text(size = 9.5, color = "grey30"),
          panel.grid.minor = element_blank()
        )
    })

    fig_3p <- (plots[[1]] | plots[[2]] | plots[[3]]) +
      plot_annotation(
        title = sprintf("Unique dogs / km / survey day (< 5 m) per building: with vs. without food (%s)", title_suffix),
        caption = sprintf("Jointly area- and strip-exposure-matched surveyed buildings (%.2f ha study area; exposure = walkway_area_ha / 4.0 inside 20 m buffer). White diamonds = group means.", study_area_ha),
        theme = theme(
          plot.title = element_text(face = "bold", size = 11.5),
          plot.caption = element_text(size = 8.8, color = "grey30")
        )
      )
    ggsave(out_png, fig_3p, width = 11.5, height = 4.8, dpi = 300, bg = "white")
    fig_3p
  }

  fig_bldg_full   <- make_bldg_3panel_plot(res_bldg_full,   file.path(fig_dir, "fig_bldg_food_matched_full_v20.png"),   "Full Period, 2023-2026")
  fig_bldg_survey <- make_bldg_3panel_plot(res_bldg_survey, file.path(fig_dir, "fig_bldg_food_matched_survey_v20.png"), "Food-Mapping Window, Oct 2024-Jan 2026")

  # 5. Companion 3-part Bootstrap Figure (A: All, B: Female, C: Male — mean rate across n buildings)
  make_boot_3panel_plot <- function(res_obj, out_png, title_suffix) {
    panel_specs <- list(
      list(grp = "All",    tag = "(A) All dogs",    col_obs = "#0072B2"),
      list(grp = "Female", tag = "(B) Female dogs", col_obs = "#D55E00"),
      list(grp = "Male",   tag = "(C) Male dogs",   col_obs = "#009E73")
    )

    plots <- lapply(panel_specs, function(sp) {
      dd    <- res_obj$boot_draws |> filter(Group == sp$grp)
      bt    <- res_obj$boot_tbl   |> filter(Group == sp$grp)
      obs_v <- dd$obs_mean_rate[1]
      ci_lo <- dd$ci_rate_lo[1]
      ci_hi <- dd$ci_rate_hi[1]

      ggplot(dd, aes(x = boot_mean_rate)) +
        annotate("rect", xmin = ci_lo, xmax = ci_hi, ymin = -Inf, ymax = Inf, fill = "#DEEBF7", alpha = 0.7) +
        geom_histogram(bins = 30, fill = "grey65", color = "white", alpha = 0.9) +
        geom_vline(xintercept = obs_v, color = sp$col_obs, linewidth = 1.1, linetype = "dashed") +
        labs(
          title = sp$tag,
          subtitle = sprintf("Obs = %.3f | Boot 95%% CI %s\n(n = %d bldgs; p = %s)", obs_v, bt$Boot_Rate_CI95, bt$n_buildings_sampled, bt$p_Rate_TwoSided),
          x = "Mean rate (dogs / km / survey day)",
          y = if (sp$grp == "All") "Bootstrap replicates (B = 10,000)" else NULL
        ) +
        theme_bw(base_size = 10.5) +
        theme(
          plot.title = element_text(face = "bold", size = 11.5),
          plot.subtitle = element_text(size = 8.8, color = "grey25"),
          panel.grid.minor = element_blank()
        )
    })

    fig_boot <- (plots[[1]] | plots[[2]] | plots[[3]]) +
      plot_annotation(
        title = sprintf("Matched-sample bootstrap: mean building rate with vs. without food (%s)", title_suffix),
        caption = "Shaded blue band = 95% bootstrap CI from resampling n jointly area- and effort-matched without-food buildings (B = 10,000); dashed line = observed mean rate across n with-food buildings.",
        theme = theme(
          plot.title = element_text(face = "bold", size = 11.5),
          plot.caption = element_text(size = 8.8, color = "grey30")
        )
      )
    ggsave(out_png, fig_boot, width = 11.5, height = 4.5, dpi = 300, bg = "white")
    fig_boot
  }

  fig_boot_full   <- make_boot_3panel_plot(res_bldg_full,   file.path(fig_dir, "fig_bldg_food_matched_boot_full_v20.png"),   "Full Period, 2023-2026")
  fig_boot_survey <- make_boot_3panel_plot(res_bldg_survey, file.path(fig_dir, "fig_bldg_food_matched_boot_survey_v20.png"), "Food-Mapping Window, Oct 2024-Jan 2026")

  # 6. Community-Feeder-Only Stratification (excluding permanent-outlet buildings; effort-standardized rate)
  predios_comm_only_check <- predios_classified |> filter(!has_perm_outlet)
  cat(sprintf(
    "\n--- Daily/Weekly Community-Station-Only Stratification (excluding %d permanent-outlet buildings: n = %d daily/weekly community-station-only vs. n = %d jointly matched without-food) ---\n",
    sum(predios_classified$has_perm_outlet),
    sum(predios_comm_only_check$has_food),
    sum(!predios_comm_only_check$has_food)
  ))
  comm_only_mw_rows <- list()
  for (lbl_p in c("Food-Mapping Window (Oct 2024-Jan 2026)", "Full Period (2023-2026)")) {
    bc_sub <- (if (grepl("Food-Mapping", lbl_p)) res_bldg_survey$bldg_counts else res_bldg_full$bldg_counts) |>
      filter(!has_perm_outlet)
    w_rate  <- bc_sub$All_rate[bc_sub$has_food]
    wo_rate <- bc_sub$All_rate[!bc_sub$has_food]
    wt <- suppressWarnings(wilcox.test(w_rate, wo_rate, exact = FALSE))
    pct_diff <- 100 * (mean(w_rate) - mean(wo_rate)) / mean(wo_rate)
    cat(sprintf(
      "  %s — Daily/weekly comm.-station-only (n=%d): mean = %.3f dogs/km/day (median = %.3f; raw mean = %.2f) vs. Without-food (n=%d): mean = %.3f dogs/km/day (median = %.3f; raw mean = %.2f) | +%.1f%% rate | Mann-Whitney U = %.1f, p = %s\n",
      lbl_p,
      length(w_rate), mean(w_rate), median(w_rate), mean(bc_sub$All[bc_sub$has_food]),
      length(wo_rate), mean(wo_rate), median(wo_rate), mean(bc_sub$All[!bc_sub$has_food]),
      pct_diff,
      as.numeric(wt$statistic), signif(wt$p.value, 3)
    ))
    comm_only_mw_rows[[length(comm_only_mw_rows) + 1L]] <- tibble::tibble(
      Period             = lbl_p,
      n_comm_only        = length(w_rate),
      Comm_mean_rate     = round(mean(w_rate), 3),
      Comm_median_rate   = round(median(w_rate), 3),
      n_without_food     = length(wo_rate),
      Without_mean_rate  = round(mean(wo_rate), 3),
      Without_median_rate = round(median(wo_rate), 3),
      Pct_diff           = round(pct_diff, 1),
      Mann_Whitney_U     = round(as.numeric(wt$statistic), 1),
      p_value            = signif(wt$p.value, 3)
    )
  }
  bldg_comm_only_mw_tbl <- dplyr::bind_rows(comm_only_mw_rows)

  # 7. Lean Primary Tweedie Rate Models (Mirroring Figure 3: log link, mean-1 normalized corridor-area weights)
  bldg_cent_xy <- sf::st_coordinates(sf::st_centroid(sf::st_geometry(predios_classified)))
  cent_lookup  <- tibble(
    building_id = predios_classified$building_id,
    cent_x      = bldg_cent_xy[, 1],
    cent_y      = bldg_cent_xy[, 2]
  )

  fit_bldg_tweedie <- function(bc_df, period_lbl, formula_obj, model_lbl) {
    df_m <- bc_df |> left_join(cent_lookup, by = "building_id")
    m_tw <- glmmTMB(
      formula_obj,
      family  = tweedie(link = "log"),
      weights = w_norm,
      data    = df_m
    )
    conv_tag <- paste0("bldg_tw_", tolower(gsub("[^A-Za-z0-9]+", "_", paste(period_lbl, model_lbl))))
    record_glmmtmb_conv(m_tw, conv_tag, "05_building_models")

    td <- broom.mixed::tidy(m_tw, effects = "fixed", conf.int = TRUE, exponentiate = TRUE) |>
      filter(term != "(Intercept)") |>
      transmute(
        Period = period_lbl,
        Model  = model_lbl,
        Term   = recode(
          term,
          "has_foodTRUE"           = "Any mapped food (Permanent + Daily/Weekly)",
          "has_perm_outletTRUE"    = "Permanent campus outlet",
          "has_dw_comm_feederTRUE" = "Daily/weekly community feeding station"
        ),
        RR     = round(estimate, 3),
        CI_95  = sprintf("[%.3f, %.3f]", conf.low, conf.high),
        z      = round(statistic, 2),
        p      = signif(p.value, 3)
      )

    tw_p <- tryCatch(
      as.numeric(glmmTMB::family_params(m_tw))[1],
      error = function(e) {
        if ("thetaf" %in% names(m_tw$fit$par)) 1 + plogis(unname(m_tw$fit$par["thetaf"])) else NA_real_
      }
    )
    phi_disp <- tryCatch(as.numeric(sigma(m_tw)), error = function(e) NA_real_)
    pd_hess  <- isTRUE(m_tw$sdr$pdHess)
    aic_val  <- tryCatch(as.numeric(AIC(m_tw)), error = function(e) NA_real_)
    m_tw_null <- tryCatch(
      glmmTMB(stats::update(formula_obj, . ~ 1), family = tweedie(link = "log"), weights = w_norm, data = df_m),
      error = function(e) NULL
    )
    y_resp_nm <- as.character(formula_obj[[2]])
    y_obs_vec <- if (y_resp_nm %in% names(df_m)) df_m[[y_resp_nm]] else NULL
    r2_tw     <- calc_glmmtmb_r2(m_tw, m_tw_null, y_obs = y_obs_vec)

    set.seed(2026)
    sim_tw <- tryCatch(DHARMa::simulateResiduals(m_tw, n = 1000, plot = FALSE), error = function(e) NULL)
    ks_p   <- if (!is.null(sim_tw)) tryCatch(DHARMa::testUniformity(sim_tw, plot = FALSE)$p.value, error = function(e) NA_real_) else NA_real_
    disp_p <- if (!is.null(sim_tw)) tryCatch(DHARMa::testDispersion(sim_tw, plot = FALSE)$p.value, error = function(e) NA_real_) else NA_real_
    mi_res <- if (!is.null(sim_tw)) {
      tryCatch(DHARMa::testSpatialAutocorrelation(sim_tw, x = df_m$cent_x, y = df_m$cent_y, plot = FALSE), error = function(e) NULL)
    } else NULL
    mi_obs <- if (!is.null(mi_res)) unname(mi_res$statistic["observed"]) else NA_real_
    mi_p   <- if (!is.null(mi_res)) mi_res$p.value else NA_real_

    diag_row <- tibble(
      Period    = period_lbl,
      Model     = model_lbl,
      n_bldgs   = nrow(df_m),
      Tweedie_p = round(tw_p, 3),
      Phi       = round(phi_disp, 3),
      pdHess    = pd_hess,
      AIC           = round(aic_val, 1),
      CoxSnell_R2   = round(r2_tw$cox_snell_r2, 3),
      Resp_R2       = round(r2_tw$resp_r2, 3),
      DHARMa_KS_p   = round(ks_p, 3),
      DHARMa_Disp_p = round(disp_p, 3),
      Morans_I      = round(mi_obs, 4),
      Morans_I_p    = round(mi_p, 3)
    )

    list(model = m_tw, coef_tbl = td, diag_tbl = diag_row)
  }

  tw_bldg_survey_any  <- fit_bldg_tweedie(res_bldg_survey$bldg_counts, "Food-Mapping Window", All_rate ~ has_food,                          "Overall food presence")
  tw_bldg_survey_type <- fit_bldg_tweedie(res_bldg_survey$bldg_counts, "Food-Mapping Window", All_rate ~ has_perm_outlet + has_dw_comm_feeder, "Additive source type")
  tw_bldg_full_any    <- fit_bldg_tweedie(res_bldg_full$bldg_counts,   "Full Period",         All_rate ~ has_food,                          "Overall food presence")
  tw_bldg_full_type   <- fit_bldg_tweedie(res_bldg_full$bldg_counts,   "Full Period",         All_rate ~ has_perm_outlet + has_dw_comm_feeder, "Additive source type")

  bldg_tweedie_tbl <- bind_rows(
    tw_bldg_survey_any$coef_tbl,
    tw_bldg_survey_type$coef_tbl,
    tw_bldg_full_any$coef_tbl,
    tw_bldg_full_type$coef_tbl
  )
  bldg_tweedie_diag_tbl <- bind_rows(
    tw_bldg_survey_any$diag_tbl,
    tw_bldg_survey_type$diag_tbl,
    tw_bldg_full_any$diag_tbl,
    tw_bldg_full_type$diag_tbl
  )

  cat("\n--- Building-Level Tweedie Rate Models (dogs / km / survey day; log link, walkway_area_ha / mean normalized weights) ---\n")
  print(knitr::kable(
    bldg_tweedie_tbl,
    caption = "Building-level Tweedie log-link rate ratios (unique dogs / km / survey day; strip-equivalent exposure = walkway_area_ha / 4.0 inside 20 m building buffer)"
  ))
  print(knitr::kable(
    bldg_tweedie_diag_tbl,
    caption = "Building-level Tweedie model fit and DHARMa residual diagnostics (uniformity, dispersion, and Moran's I spatial autocorrelation)"
  ))

  # --- Expanded Building-Scale Sensitivity Checks ---
  prep_bldg_sens_df <- function(bc_df) {
    bc_df |>
      mutate(
        log_bldg_area_z = as.numeric(scale(log(pmax(bldg_area_m2, 1)))),
        log_walkway_ha  = log(pmax(walkway_area_ha, 1e-4)),
        has_daily_comm  = if ("n_daily_comm" %in% names(bc_df)) n_daily_comm > 0L else FALSE,
        has_weekly_only = if (all(c("n_weekly_comm", "n_daily_comm") %in% names(bc_df))) (n_weekly_comm > 0L & n_daily_comm == 0L) else FALSE
      )
  }

  if (exists("feeders_daily_sf") && exists("feeders_interm_sf")) {
    d_idx <- st_nearest_feature(feeders_daily_sf,  predios_classified)
    w_idx <- st_nearest_feature(feeders_interm_sf, predios_classified)
    d_cnt <- tibble(building_id = predios_classified$building_id[d_idx]) |> count(building_id, name = "n_daily_comm")
    w_cnt <- tibble(building_id = predios_classified$building_id[w_idx]) |> count(building_id, name = "n_weekly_comm")
    rep_feeders <- NULL
    if (exists("feeders_sf") && "n_surveys" %in% names(feeders_sf)) {
      rep_sf <- feeders_sf |> filter(status_class %in% c("Daily", "Weekly"), n_surveys >= 2L)
      if (nrow(rep_sf) > 0) {
        r_idx <- st_nearest_feature(rep_sf, predios_classified)
        rep_feeders <- tibble(building_id = predios_classified$building_id[r_idx]) |> count(building_id, name = "n_rep_comm")
      }
    }
    add_sub_counts <- function(df) {
      out <- df |>
        left_join(d_cnt, by = "building_id") |>
        left_join(w_cnt, by = "building_id") |>
        mutate(
          n_daily_comm  = replace_na(n_daily_comm, 0L),
          n_weekly_comm = replace_na(n_weekly_comm, 0L)
        )
      if (!is.null(rep_feeders)) {
        out <- out |>
          left_join(rep_feeders, by = "building_id") |>
          mutate(n_rep_comm = replace_na(n_rep_comm, 0L), has_rep_comm = n_rep_comm > 0L)
      }
      out
    }
    bldg_surv_sens_df <- prep_bldg_sens_df(add_sub_counts(res_bldg_survey$bldg_counts))
    bldg_full_sens_df <- prep_bldg_sens_df(add_sub_counts(res_bldg_full$bldg_counts))
  } else {
    bldg_surv_sens_df <- prep_bldg_sens_df(res_bldg_survey$bldg_counts)
    bldg_full_sens_df <- prep_bldg_sens_df(res_bldg_full$bldg_counts)
  }

  # Distance-based spatial eigenvectors (MEM1-2) from matched building centroids
  dmat_b <- as.matrix(dist(bldg_cent_xy))
  w_inv_b <- ifelse(dmat_b > 0, 1 / dmat_b, 0)
  rs <- rowSums(w_inv_b); rs[rs == 0] <- 1
  w_std <- w_inv_b / rs
  w_sym <- 0.5 * (w_std + t(w_std))
  n_b <- nrow(w_sym)
  H_c <- diag(n_b) - matrix(1 / n_b, n_b, n_b)
  eig_b <- eigen(H_c %*% w_sym %*% H_c, symmetric = TRUE)
  mem_df <- tibble(
    building_id = predios_classified$building_id,
    MEM1 = as.numeric(scale(eig_b$vectors[, 1])),
    MEM2 = as.numeric(scale(eig_b$vectors[, 2]))
  )
  bldg_surv_sens_df <- left_join(bldg_surv_sens_df, mem_df, by = "building_id")
  bldg_full_sens_df <- left_join(bldg_full_sens_df, mem_df, by = "building_id")

  tw_s_area   <- fit_bldg_tweedie(bldg_surv_sens_df, "Food-Mapping Window", All_rate ~ has_food + log_bldg_area_z, "Overall + log(bldg area)")
  tw_s_add_ar <- fit_bldg_tweedie(bldg_surv_sens_df, "Food-Mapping Window", All_rate ~ has_perm_outlet + has_dw_comm_feeder + log_bldg_area_z, "Additive + log(bldg area)")
  tw_s_uncon      <- fit_bldg_tweedie(bldg_surv_sens_df, "Food-Mapping Window", All      ~ has_food + log_bldg_area_z + log_walkway_ha, "Un-offset exposure (counts)")
  tw_s_add_uncon  <- fit_bldg_tweedie(bldg_surv_sens_df, "Food-Mapping Window", All      ~ has_perm_outlet + has_dw_comm_feeder + log_bldg_area_z + log_walkway_ha, "Additive un-offset exposure (counts)")
  tw_s_freq_uncon <- fit_bldg_tweedie(bldg_surv_sens_df, "Food-Mapping Window", All      ~ has_perm_outlet + has_daily_comm + has_weekly_only + log_bldg_area_z + log_walkway_ha, "Daily vs weekly-only un-offset exposure (counts)")
  tw_s_freq       <- fit_bldg_tweedie(bldg_surv_sens_df, "Food-Mapping Window", All_rate ~ has_perm_outlet + has_daily_comm + has_weekly_only + log_bldg_area_z, "Daily vs weekly-only + area")
  tw_s_mem      <- fit_bldg_tweedie(bldg_surv_sens_df, "Food-Mapping Window", All_rate ~ has_food + log_bldg_area_z + MEM1 + MEM2, "Overall + area + MEM1-2")
  tw_s_add_mem  <- fit_bldg_tweedie(bldg_surv_sens_df, "Food-Mapping Window", All_rate ~ has_perm_outlet + has_dw_comm_feeder + log_bldg_area_z + MEM1 + MEM2, "Additive + area + MEM1-2")
  tw_s_freq_mem <- fit_bldg_tweedie(bldg_surv_sens_df, "Food-Mapping Window", All_rate ~ has_perm_outlet + has_daily_comm + has_weekly_only + log_bldg_area_z + MEM1 + MEM2, "Daily vs weekly-only + area + MEM1-2")
  tw_f_area     <- fit_bldg_tweedie(bldg_full_sens_df, "Full Period",         All_rate ~ has_food + log_bldg_area_z, "Overall + log(bldg area)")
  tw_f_add_ar   <- fit_bldg_tweedie(bldg_full_sens_df, "Full Period",         All_rate ~ has_perm_outlet + has_dw_comm_feeder + log_bldg_area_z, "Additive + log(bldg area)")

  sens_list <- list(
    tw_s_area$coef_tbl, tw_s_add_ar$coef_tbl, tw_s_uncon$coef_tbl,
    tw_s_add_uncon$coef_tbl, tw_s_freq_uncon$coef_tbl,
    tw_s_freq$coef_tbl, tw_s_mem$coef_tbl, tw_s_add_mem$coef_tbl,
    tw_s_freq_mem$coef_tbl, tw_f_area$coef_tbl, tw_f_add_ar$coef_tbl
  )
  sens_diag_list <- list(
    tw_s_area$diag_tbl, tw_s_add_ar$diag_tbl, tw_s_uncon$diag_tbl,
    tw_s_add_uncon$diag_tbl, tw_s_freq_uncon$diag_tbl,
    tw_s_freq$diag_tbl, tw_s_mem$diag_tbl, tw_s_add_mem$diag_tbl,
    tw_s_freq_mem$diag_tbl, tw_f_area$diag_tbl, tw_f_add_ar$diag_tbl
  )
  if ("has_rep_comm" %in% names(bldg_surv_sens_df)) {
    cat(sprintf(
      "\nRepeated-survey (>=2) community-station buildings among matched buildings (n = %d): %d buildings (n_rep_comm > 0).\n",
      nrow(bldg_surv_sens_df), sum(bldg_surv_sens_df$has_rep_comm, na.rm = TRUE)
    ))
    tw_s_rep <- fit_bldg_tweedie(bldg_surv_sens_df, "Food-Mapping Window", All_rate ~ has_perm_outlet + has_rep_comm + log_bldg_area_z, "Repeated-survey feeders (>=2) + area")
    sens_list[[length(sens_list) + 1]]      <- tw_s_rep$coef_tbl
    sens_diag_list[[length(sens_diag_list) + 1]] <- tw_s_rep$diag_tbl
  }
  bldg_sens_tweedie_tbl <- bind_rows(sens_list)
  bldg_sens_diag_tbl    <- bind_rows(sens_diag_list)
  # Rendered as formatted LaTeX/HTML tables (coefficients + DHARMa/Moran's I diagnostics) in stage05-tables
} else {
  cat("Skipping Section 5 comparison: predios_classified not available.\n")
}
}, split = TRUE)

assign("05_building_models_console_log", .stage_log)

if (exists("res_bldg_full"))   export_nested_list_csvs(res_bldg_full,   "05_building_models_full")
if (exists("res_bldg_survey")) export_nested_list_csvs(res_bldg_survey, "05_building_models_survey")

.stage_new_objs <- setdiff(ls(all.names = FALSE), c(.stage_pre_objs, ".stage_pre_objs", ".stage_log"))
save_stage_outputs("05_building_models", .stage_new_objs)
