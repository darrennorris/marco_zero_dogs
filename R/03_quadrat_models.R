# ==============================================================================
# 03_quadrat_models.R — Quadrat-Level Primary (Corridor n=52) & Full-Domain Sensitivity Models
# ==============================================================================

source("R/00_helpers.R")
load_stage_rds("01_data_and_spatial")

.stage_pre_objs <- ls(all.names = FALSE)

.stage_log <- capture.output({
# --- Chunk: quadrat-data-prep ---
quad_grid <- st_make_grid(study_poly, cellsize = c(80, 80)) |>
  st_as_sf() |>
  st_set_geometry("geometry") |>
  rowid_to_column("quad_id") |>
  mutate(quad_id = as.character(quad_id))
st_agr(quad_grid) <- "constant"
quadrats <- quad_grid |>
  st_intersection(st_geometry(study_poly)) |>
  mutate(
    quad_area_ha = as.numeric(st_area(geometry)) / 10000,
    centroid_x = st_coordinates(st_centroid(geometry))[, 1],
    centroid_y = st_coordinates(st_centroid(geometry))[, 2]
  ) |>
  filter(quad_area_ha > 0.05)
st_agr(quadrats) <- "constant"

# Compute exact footway length (m), 20 m survey-strip area (ha), corridor coverage proportion [0, 1], and footway density (m/ha)
if (has_footways) {
  fw_q_sf <- suppressWarnings(st_intersection(st_sf(geometry = st_geometry(footways_lines)), quadrats[, "quad_id"]))
  fw_q <- fw_q_sf |>
    mutate(seg_m = as.numeric(st_length(st_geometry(fw_q_sf)))) |>
    st_drop_geometry() |>
    group_by(quad_id) |>
    summarise(walkway_len_m = sum(seg_m, na.rm = TRUE), .groups = "drop")

  fw_buf_q_sf <- suppressWarnings(st_intersection(st_sf(geometry = st_geometry(walkway_buf20)), quadrats[, "quad_id"]))
  fw_buf_q <- fw_buf_q_sf |>
    mutate(buf_ha = as.numeric(st_area(st_geometry(fw_buf_q_sf))) / 10000) |>
    st_drop_geometry() |>
    group_by(quad_id) |>
    summarise(walkway_area_ha = sum(buf_ha, na.rm = TRUE), .groups = "drop")

  quadrats <- quadrats |>
    left_join(fw_q, by = "quad_id") |>
    left_join(fw_buf_q, by = "quad_id") |>
    mutate(
      walkway_len_m     = replace_na(walkway_len_m, 0),
      walkway_area_ha   = replace_na(walkway_area_ha, 0),
      walkway_cov_prop  = pmin(walkway_area_ha / quad_area_ha, 1.0),
      walkway_dens_m_ha = walkway_len_m / quad_area_ha
    )

  cat(sprintf(
    "Quadrat footway coverage (ALL n = %d quadrats retained): %d with footway length > 0 m (median %.1f m, IQR %.1f-%.1f m); %d with 20 m survey-strip area > 0 ha (median prop = %.2f, IQR %.2f-%.2f)\n",
    nrow(quadrats),
    sum(quadrats$walkway_len_m > 0), median(quadrats$walkway_len_m),
    quantile(quadrats$walkway_len_m, 0.25), quantile(quadrats$walkway_len_m, 0.75),
    sum(quadrats$walkway_area_ha > 0), median(quadrats$walkway_cov_prop),
    quantile(quadrats$walkway_cov_prop, 0.25), quantile(quadrats$walkway_cov_prop, 0.75)
  ))
} else {
  quadrats <- quadrats |>
    mutate(walkway_len_m = NA_real_, walkway_area_ha = quad_area_ha, walkway_cov_prop = 1.0, walkway_dens_m_ha = NA_real_)
}

build_quadrat_dataset <- function(sightings_input, corridor_only = FALSE) {
  # If corridor_only = TRUE, restrict BOTH sightings (numerator) and quadrats (denominator) to walkway_buf20 (>0.05 ha)
  if (corridor_only && has_footways) {
    sightings_use <- st_filter(sightings_input, walkway_buf20)
    quads_use     <- quadrats |> filter(walkway_area_ha > 0.05)
  } else {
    sightings_use <- sightings_input
    quads_use     <- quadrats
  }

  sq <- st_join(sightings_use, quads_use[, "quad_id"], left = FALSE) |>
    st_drop_geometry() |>
    mutate(species_short = ifelse(espécie == "Canis familiaris", "dog", "cat"))

  c_sp <- sq |>
    group_by(quad_id, species_short) |>
    summarise(ind = n_distinct(Nome_clean), detect = n(), .groups = "drop") |>
    pivot_wider(names_from = species_short, values_from = c(ind, detect), values_fill = 0)

  # Individual-weighted relative use per dog (1/n_i; computed strictly over retained quadrats so every modeled dog sums to exactly 1.0)
  c_dog_res <- sq |>
    filter(species_short == "dog") |>
    count(Nome_clean, quad_id, name = "n_iq") |>
    group_by(Nome_clean) |>
    mutate(w_iq = n_iq / sum(n_iq)) |>
    ungroup() |>
    group_by(quad_id) |>
    summarise(residency_dog = sum(w_iq), .groups = "drop")

  c_sex <- sq |>
    filter(!is.na(sex)) |>
    mutate(sp_sex = paste0(species_short, "_", tolower(sex))) |>
    group_by(quad_id, sp_sex) |>
    summarise(ind = n_distinct(Nome_clean), detect = n(), .groups = "drop") |>
    pivot_wider(names_from = sp_sex, values_from = c(ind, detect), values_fill = 0)

  qdf <- quads_use |>
    left_join(c_sp, by = "quad_id") |>
    left_join(c_dog_res, by = "quad_id") |>
    left_join(c_sex, by = "quad_id") |>
    mutate(across(where(is.numeric), ~ replace_na(.x, 0)))

  cent_sf <- st_centroid(st_set_agr(qdf, "constant"))
  qdf$prov_intensity_kde      <- extract_im_vals(prov_intensity_im, cent_sf)
  qdf$water_intensity_kde     <- extract_im_vals(water_intensity_im, cent_sf)
  qdf$comm_prov_intensity_kde <- extract_im_vals(comm_prov_intensity_im, cent_sf)
  qdf$active_station_dens_kde <- extract_im_vals(active_station_dens_im, cent_sf)
  qdf$comm_station_dens_kde   <- extract_im_vals(comm_station_dens_im, cent_sf)
  qdf$dist_daily_food_m   <- apply(st_distance(cent_sf, daily_food_sf), 1, min) |> as.numeric()
  qdf$dist_human_food_m   <- apply(st_distance(cent_sf, human_sf), 1, min) |> as.numeric()
  qdf$dist_daily_feeder_m <- apply(st_distance(cent_sf, feeders_daily_sf), 1, min) |> as.numeric()
  qdf$dist_interm_m      <- apply(st_distance(cent_sf, feeders_interm_sf), 1, min) |> as.numeric()
  qdf$dist_deact_m       <- apply(st_distance(cent_sf, feeders_deact_sf), 1, min) |> as.numeric()

  if (use_local_gis) {
    qdf$dist_buildings_m <- terra::extract(pred_dist_r, qdf, fun = mean, na.rm = TRUE, exact = TRUE)[, 2]
  } else {
    qdf$dist_buildings_m <- NA_real_
  }
  qdf$dist_hfood_m <- qdf$dist_human_food_m

  qdf |>
    st_drop_geometry() |>
    mutate(
      prov_intensity_z      = as.numeric(scale(prov_intensity_kde)),
      water_intensity_z     = as.numeric(scale(water_intensity_kde)),
      comm_prov_intensity_z = as.numeric(scale(comm_prov_intensity_kde)),
      active_station_dens_z = as.numeric(scale(active_station_dens_kde)),
      comm_station_dens_z   = as.numeric(scale(comm_station_dens_kde)),
      dist_daily_z        = as.numeric(scale(dist_daily_food_m)),
      dist_human_food_z   = as.numeric(scale(dist_human_food_m)),
      dist_daily_feeder_z = as.numeric(scale(dist_daily_feeder_m)),
      dist_interm_z      = as.numeric(scale(dist_interm_m)),
      dist_deact_z       = as.numeric(scale(dist_deact_m)),
      ind_cats_z         = as.numeric(scale(ind_cat)),
      walkway_cov_prop_z = if (has_footways) as.numeric(scale(walkway_cov_prop)) else 0,
      walkway_dens_z     = if (has_footways) as.numeric(scale(walkway_dens_m_ha)) else 0,
      dist_buildings_z   = if (all(!is.na(dist_buildings_m))) as.numeric(scale(dist_buildings_m)) else NA_real_,
      quad_id_fac        = factor(quad_id),
      pos                = glmmTMB::numFactor(centroid_x / 100, centroid_y / 100),
      sp_group           = factor(1)
    )
}

model_data <- build_quadrat_dataset(sightings_campus, corridor_only = FALSE)

# Cross-quadrat spread (using harmonized inside-window sightings across all 56 quadrats)
dog_quad_spread <- st_join(sightings_campus |> filter(espécie == "Canis familiaris"), quadrats[, "quad_id"], left = FALSE) |>
  st_drop_geometry() |>
  group_by(Nome_clean) |>
  summarise(n_quadrats = n_distinct(quad_id), .groups = "drop")

cat(sprintf(
  "Campus dogs observed in >1 quadrat: %d/%d (median quadrats per dog = %.1f, max = %d)\n",
  sum(dog_quad_spread$n_quadrats > 1), nrow(dog_quad_spread),
  median(dog_quad_spread$n_quadrats), max(dog_quad_spread$n_quadrats)
))

cat(sprintf(
  "Pearson correlation between prov_intensity_z and water_intensity_z across ALL %d modeled quadrats: r = %.3f\n",
  nrow(model_data), cor(model_data$prov_intensity_z, model_data$water_intensity_z)
))

sightings_survey_win <- sightings_campus |>
  filter(date_clean >= food_win_start, date_clean <= food_win_end)
model_data_survey <- build_quadrat_dataset(sightings_survey_win, corridor_only = FALSE)

# Verify exact individual-weighted relative use sum across all 56 quadrats
n_survey_dogs_in_q <- st_join(sightings_survey_win |> filter(espécie == "Canis familiaris"), quadrats[, "quad_id"], left = FALSE) |>
  pull(Nome_clean) |> n_distinct()
cat(sprintf(
  "Individual-weighted relative use verification (Survey Window, n = %d quadrats): sum(residency_dog) = %.4f vs. unique survey dogs in quadrats = %d\n",
  nrow(model_data_survey), sum(model_data_survey$residency_dog), n_survey_dogs_in_q
))

# Strictly domain-matched corridor-only dataset (corridor quadrats; BOTH sightings and area inside walkway_buf20)
model_data_survey_corridor <- if (has_footways) build_quadrat_dataset(sightings_survey_win, corridor_only = TRUE) else NULL
if (!is.null(model_data_survey_corridor)) {
  cat(sprintf(
    "Domain-matched survey-strip sensitivity (n = %d quadrats): sum of per-quadrat unique dogs inside walkway_buf20 = %d\n",
    nrow(model_data_survey_corridor), sum(model_data_survey_corridor$ind_dog)
  ))
}

# --- Chunk: quadrat-zero-route-diagnostic ---
if (has_footways) {
  q_diag <- quadrats |>
    left_join(
      model_data |> dplyr::select(quad_id, ind_dog),
      by = "quad_id"
    ) |>
    mutate(
      route_status = case_when(
        walkway_len_m == 0 & walkway_area_ha == 0 ~ "Zero route & zero 20 m buffer",
        walkway_len_m == 0 & walkway_area_ha > 0  ~ "Zero route centerline (20 m buffer only)",
        TRUE                                      ~ "Surveyed route present"
      ),
      route_status = factor(
        route_status,
        levels = c(
          "Surveyed route present",
          "Zero route centerline (20 m buffer only)",
          "Zero route & zero 20 m buffer"
        )
      )
    )

  zero_q <- q_diag |> filter(walkway_len_m == 0 | walkway_area_ha == 0)
  cat(sprintf(
    "Zero-route quadrat diagnostic (n = %d total quadrats): %d with walkway_len_m == 0 | %d with walkway_area_ha == 0\n",
    nrow(q_diag),
    sum(q_diag$walkway_len_m == 0),
    sum(q_diag$walkway_area_ha == 0)
  ))

  if (nrow(zero_q) > 0) {
    zero_tbl <- zero_q |>
      st_drop_geometry() |>
      transmute(
        quad_id,
        quad_area_ha    = round(quad_area_ha, 3),
        walkway_len_m   = round(walkway_len_m, 1),
        walkway_area_ha = round(walkway_area_ha, 4),
        ind_dog_full    = ind_dog,
        Status          = as.character(route_status)
      )
    knitr::kable(
      zero_tbl,
      col.names = c("Quadrat ID", "Area (ha)", "Route Length (m)", "20 m Buffer Area (ha)", "Dogs (Full Period)", "Status"),
      caption = "Diagnostic listing of quadrats with zero surveyed route length or zero 20 m survey-strip area"
    ) |> print()

    zero_pts <- st_centroid(st_set_agr(zero_q, "constant"))
    zero_coords <- cbind(
      st_drop_geometry(zero_pts)[, "quad_id", drop = FALSE],
      as.data.frame(st_coordinates(zero_pts))
    )

    p_zero_route <- ggplot() +
      geom_sf(data = q_diag, aes(fill = route_status), color = "grey45", linewidth = 0.25, alpha = 0.85) +
      geom_sf(data = footways_lines, color = "#1f4e79", linewidth = 0.55) +
      geom_sf(data = study_poly, fill = NA, color = "black", linewidth = 0.6) +
      geom_text(
        data = zero_coords,
        aes(x = X, y = Y, label = quad_id),
        size = 3.0, fontface = "bold", color = "black"
      ) +
      scale_fill_manual(
        values = c(
          "Surveyed route present"                   = "#e8f0f2",
          "Zero route centerline (20 m buffer only)" = "#ffd166",
          "Zero route & zero 20 m buffer"            = "#e63946"
        ),
        drop = FALSE
      ) +
      labs(
        title = "Diagnostic Map: Quadrats Without Intersecting Survey Routes",
        subtitle = "Labeled cells have zero intersected route centerline (yellow) or zero 20 m survey-strip area (red)",
        fill = "Route coverage",
        x = NULL, y = NULL
      ) +
      theme_minimal(base_size = 10) +
      theme(legend.position = "bottom", panel.grid = element_blank())
    print(p_zero_route)
  } else {
    cat("Diagnostic check passed: all modeled quadrats intersect surveyed routes and have non-zero 20 m survey-strip area.\n")
  }
}

# --- Chunk: quadrat-tweedie-eda-slivers ---
min_route_m <- 20  # 1/4 of 80 m quadrat width (~small campus building length)

if (has_footways) {
  eda_survey <- model_data_survey |>
    filter(!is.na(walkway_len_m), walkway_len_m > 0) |>
    mutate(
      walkway_len_km = walkway_len_m / 1000,
      rate_all_km    = ind_dog / walkway_len_km,
      rate_female_km = ind_dog_female / walkway_len_km,
      rate_male_km   = ind_dog_male / walkway_len_km,
      sliver_flag    = walkway_len_m < min_route_m
    )

  outlier_idx <- which.max(eda_survey$rate_all_km)
  outlier_id  <- eda_survey$quad_id[outlier_idx]
  outlier_len <- eda_survey$walkway_len_m[outlier_idx]
  outlier_val <- eda_survey$rate_all_km[outlier_idx]

  cat(sprintf(
    "Survey-window route-rate EDA (n = %d quadrats with >0 m route): %d zeros (%.1f%%) | Max all = %.1f dogs/km (quad_id = %s, route = %.2f m) | Retained (>= %d m, n = %d): %d zeros (%.1f%%), max = %.1f dogs/km\n",
    nrow(eda_survey),
    sum(eda_survey$rate_all_km == 0),
    100 * mean(eda_survey$rate_all_km == 0),
    outlier_val, outlier_id, outlier_len,
    min_route_m,
    sum(!eda_survey$sliver_flag),
    sum(eda_survey$rate_all_km[!eda_survey$sliver_flag] == 0),
    100 * mean(eda_survey$rate_all_km[!eda_survey$sliver_flag] == 0),
    max(eda_survey$rate_all_km[!eda_survey$sliver_flag])
  ))

  sliver_tbl <- eda_survey |>
    filter(sliver_flag) |>
    arrange(walkway_len_m) |>
    transmute(
      quad_id,
      quad_area_ha    = round(quad_area_ha, 3),
      walkway_len_m   = round(walkway_len_m, 2),
      walkway_area_ha = round(walkway_area_ha, 4),
      ind_dog,
      ind_dog_female,
      ind_dog_male,
      rate_all_km     = round(rate_all_km, 1)
    )

  knitr::kable(
    sliver_tbl,
    col.names = c("Quadrat ID", "Area (ha)", "Route Length (m)", "20 m Buffer (ha)",
                  "Dogs (Survey)", "Females", "Males", "Dogs / km Route"),
    caption = "Excluded short-route edge slivers (< 20 m intersected centerline; 1/4 quadrat width)."
  ) |> print()

  p_hist_full <- ggplot(eda_survey, aes(x = rate_all_km)) +
    geom_histogram(bins = 30, fill = "#4E79A7", color = "white", alpha = 0.9) +
    geom_vline(
      xintercept = outlier_val,
      linetype = "dashed", color = "#D55E00", linewidth = 0.8
    ) +
    annotate(
      "text",
      x = outlier_val * 0.95,
      y = Inf, vjust = 1.6, hjust = 1,
      label = sprintf("Outlier: quad_id %s\n(route = %.2f m)", outlier_id, outlier_len),
      color = "#D55E00", size = 3.2, fontface = "bold"
    ) +
    labs(
      title = sprintf("(A) All >0 m route quadrats (n = %d)", nrow(eda_survey)),
      x = "Total dog relative abundance (dogs / km route)",
      y = "Number of quadrats"
    ) +
    theme_minimal(base_size = 10)

  p_hist_clean <- eda_survey |>
    filter(!sliver_flag) |>
    ggplot(aes(x = rate_all_km)) +
    geom_histogram(binwidth = 10, boundary = 0, fill = "#009E73", color = "white", alpha = 0.9) +
    labs(
      title = sprintf("(B) Route >= %d m only (n = %d): Zero-mass + right skew",
                      min_route_m, sum(!eda_survey$sliver_flag)),
      x = "Total dog relative abundance (dogs / km route)",
      y = "Number of quadrats"
    ) +
    theme_minimal(base_size = 10)

  p_eda_hist <- (p_hist_full | p_hist_clean) +
    plot_annotation(
      caption = "Point mass at zero plus a continuous right-skewed positive tail justifies a Tweedie (1 < p < 2) log-link model, while flagging the small-denominator artifact in quad_id 1."
    )
  print(p_eda_hist)
}

# --- Chunk: quadrat-nb-primary ---
# Primary model (all quadrats): physical area offset + continuous walkway coverage proportion covariate
nb_formula <- if (use_local_gis && has_footways) {
  ind_dog ~ prov_intensity_z + dist_daily_z + dist_interm_z + dist_deact_z + dist_buildings_z + ind_cats_z + walkway_cov_prop_z + offset(log(quad_area_ha))
} else if (use_local_gis) {
  ind_dog ~ prov_intensity_z + dist_daily_z + dist_interm_z + dist_deact_z + dist_buildings_z + ind_cats_z + offset(log(quad_area_ha))
} else if (has_footways) {
  ind_dog ~ prov_intensity_z + dist_daily_z + dist_interm_z + dist_deact_z + ind_cats_z + walkway_cov_prop_z + offset(log(quad_area_ha))
} else {
  ind_dog ~ prov_intensity_z + dist_daily_z + dist_interm_z + dist_deact_z + ind_cats_z + offset(log(quad_area_ha))
}

nb_formula_nocat  <- update(nb_formula, . ~ . - ind_cats_z)
nb_formula_fwdens <- if (has_footways) update(nb_formula, . ~ . - walkway_cov_prop_z + walkway_dens_z) else nb_formula

nb_full         <- glmmTMB(nb_formula, family = nbinom2, data = model_data)
nb_survey        <- glmmTMB(nb_formula, family = nbinom2, data = model_data_survey)
nb_survey_nocat  <- glmmTMB(nb_formula_nocat, family = nbinom2, data = model_data_survey)
nb_survey_fwdens <- if (has_footways) glmmTMB(nb_formula_fwdens, family = nbinom2, data = model_data_survey) else NULL

# Individual-weighted relative use Tweedie sensitivity checks (exact 1.0 sum per dog across all 56 quadrats)
# Cat-free primary environmental check + cat-adjusted co-occurrence sensitivity
tw_survey_res_nocat <- tryCatch(
  glmmTMB(update(nb_formula_nocat, residency_dog ~ .), family = tweedie(link = "log"), data = model_data_survey),
  error = function(e) { message("Cat-free Tweedie residency model failed: ", e$message); NULL }
)
tw_survey_res <- tryCatch(
  glmmTMB(update(nb_formula, residency_dog ~ .), family = tweedie(link = "log"), data = model_data_survey),
  error = function(e) { message("Tweedie residency model failed: ", e$message); NULL }
)
if (!is.null(tw_survey_res_nocat)) {
  cat(sprintf("\n--- Primary Survey Individual-Weighted Relative Use Tweedie (dog-only) (n = %d) ---\n", nrow(model_data_survey)))
  print(broom.mixed::tidy(tw_survey_res_nocat, effects = "fixed", exponentiate = TRUE, conf.int = TRUE) |>
    filter(term != "(Intercept)") |>
    transmute(Term = term, IRR = round(estimate, 3), CI_95 = sprintf("[%.3f, %.3f]", conf.low, conf.high), p = signif(p.value, 3)))
}

# Strictly domain-matched corridor-only sensitivity check ( <= 20 m sightings with log(walkway_area_ha) offset)
nb_survey_corridor <- NULL
if (!is.null(model_data_survey_corridor)) {
  nb_corridor_formula <- if (use_local_gis) {
    ind_dog ~ prov_intensity_z + dist_daily_z + dist_interm_z + dist_deact_z + dist_buildings_z + ind_cats_z + offset(log(walkway_area_ha))
  } else {
    ind_dog ~ prov_intensity_z + dist_daily_z + dist_interm_z + dist_deact_z + ind_cats_z + offset(log(walkway_area_ha))
  }
  nb_survey_corridor <- glmmTMB(nb_corridor_formula, family = nbinom2, data = model_data_survey_corridor)
}

cat(sprintf("\nCollinearity check (Full-Period NB GLM, n = %d, walkway_cov_prop_z):\n", nrow(model_data)))
print(performance::check_collinearity(nb_full))
cat(sprintf("\nCollinearity check (Survey-Window NB GLM, n = %d, walkway_cov_prop_z):\n", nrow(model_data_survey)))
print(performance::check_collinearity(nb_survey))
cat(sprintf("\nCollinearity check (Survey-Window NB GLM without ind_cats_z, n = %d):\n", nrow(model_data_survey)))
print(performance::check_collinearity(nb_survey_nocat))

pred_cols <- c("prov_intensity_z", "dist_daily_z", "dist_interm_z", "dist_deact_z", "ind_cats_z")
if (use_local_gis) pred_cols <- c(pred_cols, "dist_buildings_z")
if (has_footways)  pred_cols <- c(pred_cols, "walkway_cov_prop_z", "walkway_dens_z")
cat(sprintf("\nPairwise Pearson correlations — Full Period (model_data, n = %d):\n", nrow(model_data)))
print(round(cor(model_data[, pred_cols], use = "complete.obs"), 3))
cat(sprintf("\nPairwise Pearson correlations — Survey Window (model_data_survey, n = %d):\n", nrow(model_data_survey)))
print(round(cor(model_data_survey[, pred_cols], use = "complete.obs"), 3))

# Single-predictor collinearity check: prov_intensity_z alone (with area offset + walkway_cov_prop_z)
prov_only_formula <- if (has_footways) {
  ind_dog ~ prov_intensity_z + walkway_cov_prop_z + offset(log(quad_area_ha))
} else {
  ind_dog ~ prov_intensity_z + offset(log(quad_area_ha))
}
nb_full_prov_only  <- glmmTMB(prov_only_formula, family = nbinom2, data = model_data)
nb_survey_prov_only <- glmmTMB(prov_only_formula, family = nbinom2, data = model_data_survey)

# --- Chunk: quadrat-nb-spatial ---
# Pure glmmTMB exponential spatial covariance checks with profile = TRUE + warm-started fixed effects
nb_sp_formula <- update(nb_formula, . ~ . + exp(pos + 0 | sp_group))

nb_full_spatial <- tryCatch(
  glmmTMB(
    nb_sp_formula, family = nbinom2, data = model_data,
    start = list(beta = fixef(nb_full)$cond),
    control = glmmTMBControl(profile = TRUE, optCtrl = list(iter.max = 100, eval.max = 100))
  ),
  error = function(e) { message("Full-period spatial covariance model did not converge: ", e$message); NULL }
)
if (!is.null(nb_full_spatial)) {
  cat(sprintf("Full-period Spatial Exp NB GLMM (n = %d) pdHess = %s\n", nrow(model_data), isTRUE(nb_full_spatial$sdr$pdHess)))
}

nb_survey_spatial <- tryCatch(
  glmmTMB(
    nb_sp_formula, family = nbinom2, data = model_data_survey,
    start = list(beta = fixef(nb_survey)$cond),
    control = glmmTMBControl(profile = TRUE, optCtrl = list(iter.max = 100, eval.max = 100))
  ),
  error = function(e) { message("Survey-window spatial covariance model did not converge: ", e$message); NULL }
)
if (!is.null(nb_survey_spatial)) {
  cat(sprintf("Survey-window Spatial Exp NB GLMM (n = %d) pdHess = %s\n", nrow(model_data_survey), isTRUE(nb_survey_spatial$sdr$pdHess)))
}

# Moran's Eigenvector Maps (MEM) spatial filtering (base R eigen-decomposition of doubly-centered inverse-distance matrix)
# Addresses residual spatial autocorrelation in Full-Period models without Gaussian-process boundary singularity (pdHess = FALSE)
coords_q <- cbind(model_data$centroid_x, model_data$centroid_y)
D_q <- as.matrix(dist(coords_q))
W_q <- ifelse(D_q > 0, 1 / D_q, 0)
W_q <- W_q / rowSums(W_q)
W_sym <- 0.5 * (W_q + t(W_q))
n_q <- nrow(W_sym)
H_q <- diag(n_q) - matrix(1 / n_q, n_q, n_q)
eig_q <- eigen(H_q %*% W_sym %*% H_q, symmetric = TRUE)
# Retain top 3 positive spatial eigenvectors (standardized)
mem_mat <- scale(eig_q$vectors[, 1:3])
colnames(mem_mat) <- c("MEM1", "MEM2", "MEM3")
model_data$MEM1 <- as.numeric(mem_mat[, 1])
model_data$MEM2 <- as.numeric(mem_mat[, 2])
model_data$MEM3 <- as.numeric(mem_mat[, 3])

nb_full_mem <- glmmTMB(update(nb_formula, . ~ . + MEM1 + MEM2 + MEM3), family = nbinom2, data = model_data)
cat(sprintf("Full-period NB GLM + Spatial MEM (n = %d) pdHess = %s | AIC = %.1f\n",
            nrow(model_data), isTRUE(nb_full_mem$sdr$pdHess), AIC(nb_full_mem)))

# Split into two 4-column tables so NO columns are clipped off the right margin in PDF/HTML rendering
nb_primary_list <- setNames(
  list(nb_full, nb_full_mem, nb_survey, nb_survey_nocat),
  c(sprintf("Full Period (n=%d)", nrow(model_data)),
    sprintf("Full + Spatial MEM (n=%d)", nrow(model_data)),
    sprintf("Survey Window (n=%d)", nrow(model_data_survey)),
    sprintf("Survey (No Cats, n=%d)", nrow(model_data_survey)))
)

modelsummary(
  nb_primary_list,
  effects = "fixed",
  exponentiate = TRUE,
  estimate = "{estimate} [{conf.low}, {conf.high}]",
  statistic = "p.value",
  stars = TRUE,
  title = sprintf("Table 5.3A: Primary Total-Count Negative Binomial Quadrat Models (All n = %d Quadrats, Area Offset + Walkway Coverage Covariate, & Full-Period Spatial MEM Filter)", nrow(model_data))
)

nb_sens_list <- list()
if (!is.null(nb_survey_fwdens))   nb_sens_list[[sprintf("Survey (Footway Dens., n=%d)", nrow(model_data_survey))]] <- nb_survey_fwdens
if (!is.null(tw_survey_res))      nb_sens_list[[sprintf("Survey (Indiv.-Weighted Tweedie, n=%d)", nrow(model_data_survey))]] <- tw_survey_res
if (!is.null(nb_survey_corridor)) nb_sens_list[[sprintf("Survey (Survey strip <=20m, n=%d)", nrow(model_data_survey_corridor))]] <- nb_survey_corridor
if (!is.null(nb_survey_spatial))  nb_sens_list[["Survey + Spatial Exp (pdHess=F)"]] <- nb_survey_spatial

modelsummary(
  nb_sens_list,
  effects = "fixed",
  exponentiate = TRUE,
  estimate = "{estimate} [{conf.low}, {conf.high}]",
  statistic = "p.value",
  stars = TRUE,
  title = sprintf("Table 5.3B: Survey-Window Sensitivity Checks (Footway Density, Individual-Weighted Relative Use Tweedie, Domain-Matched <=20 m Corridor n = %d, & Boundary Spatial Exp)", nrow(model_data_survey_corridor))
)

modelsummary(
  list("Full Period (Provisioning Intensity + Walkway Cov.)" = nb_full_prov_only,
       "Survey Window (Provisioning Intensity + Walkway Cov.)" = nb_survey_prov_only),
  effects = "fixed",
  exponentiate = TRUE,
  estimate = "{estimate} [{conf.low}, {conf.high}]",
  statistic = "p.value",
  stars = TRUE,
  title = sprintf("Collinearity Check: Provisioning Intensity (KDE) Only (n = %d, Area Offset + Walkway Coverage Covariate, without distance or cat terms)", nrow(model_data))
)

# --- Chunk: quadrat-nb-diagnostics ---
run_dharma_diag <- function(mod, df, label) {
  if (is.null(mod)) return(invisible(NULL))
  cat(sprintf("\n--- Diagnostics: %s (n = %d, pdHess = %s) ---\n", label, nrow(df), isTRUE(mod$sdr$pdHess)))
  sim <- tryCatch(DHARMa::simulateResiduals(mod, n = 1000), error = function(e) { message("DHARMa failed: ", e$message); NULL })
  if (!is.null(sim)) {
    print(DHARMa::testDispersion(sim, plot = FALSE))
    print(DHARMa::testSpatialAutocorrelation(sim, x = df$centroid_x, y = df$centroid_y, plot = FALSE))
  }
}

run_dharma_diag(nb_full,            model_data,                "Full-Period NB GLM")
run_dharma_diag(nb_full_mem,        model_data,                "Full-Period NB GLM + Spatial MEM")
run_dharma_diag(nb_full_spatial,    model_data,                "Full-Period Spatial Exp NB GLMM (diagnostic failure)")
run_dharma_diag(nb_survey,           model_data_survey,          "Survey-Window NB GLM")
run_dharma_diag(nb_survey_nocat,     model_data_survey,          "Survey-Window NB GLM (dog-only)")
run_dharma_diag(nb_survey_fwdens,    model_data_survey,          "Survey-Window NB GLM (Walkway Density Cov.)")
run_dharma_diag(nb_survey_spatial,   model_data_survey,          "Survey-Window Spatial Exp NB GLMM")
run_dharma_diag(tw_survey_res,       model_data_survey,          "Survey-Window Individual-Weighted Relative Use Tweedie")
run_dharma_diag(tw_survey_res_nocat, model_data_survey,          "Survey-Window Individual-Weighted Relative Use Tweedie (dog-only)")
run_dharma_diag(nb_survey_corridor,  model_data_survey_corridor, "Survey-Window Domain-Matched Survey-Strip <=20m NB GLM")
run_dharma_diag(nb_full_prov_only,  model_data,                "Full-Period Univariate Provisioning Intensity NB GLM")
run_dharma_diag(nb_survey_prov_only, model_data_survey,          "Survey-Window Univariate Provisioning Intensity NB GLM")

# --- Chunk: quadrat-disaggregated-food ---
# Test whether observed dog associations are driven by permanent continuous human food outlets (n = 6)
# vs. daily community feeders (n = 15) across both quadrat models and centroid ppm.

cat(sprintf(
  "Pearson r between dist_human_food_z and dist_daily_feeder_z across n = %d quadrats: r = %.3f\n",
  nrow(model_data_survey), cor(model_data_survey$dist_human_food_z, model_data_survey$dist_daily_feeder_z)
))

# (A) Survey-window dog centroid point-process (ppm) AIC comparison separating permanent campus outlets vs. daily community feeders
human_in_win  <- st_filter(human_sf, study_poly)
dfeeder_in_win <- st_filter(feeders_daily_sf, study_poly)
if (nrow(human_in_win) > 0 && nrow(dfeeder_in_win) > 0 && exists("dog_survey_cent_ppp")) {
  dist_human_im   <- spatstat.geom::distmap(suppressWarnings(as.ppp(st_coordinates(human_in_win), W = window_owin)), dimyx = c(128, 128))[window_owin, drop = FALSE]
  dist_dfeeder_im <- spatstat.geom::distmap(suppressWarnings(as.ppp(st_coordinates(dfeeder_in_win), W = window_owin)), dimyx = c(128, 128))[window_owin, drop = FALSE]

  ppm_survey_human   <- spatstat.model::ppm(dog_survey_cent_ppp ~ dist_human_im,   covariates = list(dist_human_im = dist_human_im))
  ppm_survey_dfeeder <- spatstat.model::ppm(dog_survey_cent_ppp ~ dist_dfeeder_im, covariates = list(dist_dfeeder_im = dist_dfeeder_im))
  ppm_survey_split   <- spatstat.model::ppm(dog_survey_cent_ppp ~ dist_human_im + dist_dfeeder_im,
                                           covariates = list(dist_human_im = dist_human_im, dist_dfeeder_im = dist_dfeeder_im))

  cat(sprintf("\n--- Spatial-Medoid ppm AIC Comparison (Survey Window, n = %d): Permanent Campus Outlets vs. Daily Community Feeding Stations ---\n", dog_survey_cent_ppp$n))
  print(tibble(
    Model = c("Null (homogeneous)", "Permanent campus outlets only (n=6)", "Daily community feeding stations only (n=15)",
              "Joint disaggregated (human + daily feeders)", "Pooled daily food hubs (n=21)"),
    AIC   = round(c(AIC(ppm_survey_null), AIC(ppm_survey_human), AIC(ppm_survey_dfeeder),
                    AIC(ppm_survey_split), AIC(ppm_survey_daily)), 2)
  ))
  cat("\n--- Summary of Joint Disaggregated Centroid ppm (dist_human_im + dist_dfeeder_im) ---\n")
  print(coef(summary(ppm_survey_split)))
}

# (B1) PRIMARY Domain-Matched Survey-Strip (n = 52) Disaggregated Quadrat Models (Permanent Outlets vs. Daily Community Feeding Stations)
split_corr_rhs <- "prov_intensity_z + dist_human_food_z + dist_daily_feeder_z + dist_interm_z + dist_deact_z"
if (use_local_gis) split_corr_rhs <- paste(split_corr_rhs, "+ dist_buildings_z")

nb_survey_corridor_split_nocat <- NULL
tw_survey_corridor_split_nocat <- NULL
if (!is.null(model_data_survey_corridor)) {
  cat(sprintf(
    "\nPearson r between dist_human_food_z and dist_daily_feeder_z across n = %d surveyed quadrats: r = %.3f\n",
    nrow(model_data_survey_corridor),
    cor(model_data_survey_corridor$dist_human_food_z, model_data_survey_corridor$dist_daily_feeder_z)
  ))
  f_split_corr_nb <- as.formula(paste("ind_dog ~", split_corr_rhs, "+ offset(log(walkway_area_ha))"))
  f_split_corr_tw <- as.formula(paste("residency_dog ~", split_corr_rhs, "+ offset(log(walkway_area_ha))"))
  nb_survey_corridor_split_nocat <- glmmTMB(f_split_corr_nb, family = nbinom2, data = model_data_survey_corridor)
  tw_survey_corridor_split_nocat <- tryCatch(
    glmmTMB(f_split_corr_tw, family = tweedie(link = "log"), data = model_data_survey_corridor),
    error = function(e) NULL
  )
  cat("\nVIF Check — PRIMARY Disaggregated Survey-Strip <=20 m NB GLM (No Cats, n = 52):\n")
  print(performance::check_collinearity(nb_survey_corridor_split_nocat))
  run_dharma_diag(nb_survey_corridor_split_nocat, model_data_survey_corridor, "PRIMARY Disaggregated Survey-Strip <=20 m NB GLM (dog-only)")
  if (!is.null(tw_survey_corridor_split_nocat)) {
    run_dharma_diag(tw_survey_corridor_split_nocat, model_data_survey_corridor, "PRIMARY Disaggregated Survey-Strip <=20 m Tweedie (dog-only)")
  }
}

# (B2) Full-Domain Sensitivity (n = 57) Disaggregated Quadrat Models: Survey Window (Full, No-Cats, Tweedie) & Full-Period MEM
split_base_rhs <- "prov_intensity_z + dist_human_food_z + dist_daily_feeder_z + dist_interm_z + dist_deact_z"
if (use_local_gis) split_base_rhs <- paste(split_base_rhs, "+ dist_buildings_z")
if (has_footways)  split_base_rhs <- paste(split_base_rhs, "+ walkway_cov_prop_z")

f_split_cats   <- as.formula(paste("ind_dog ~", split_base_rhs, "+ ind_cats_z + offset(log(quad_area_ha))"))
f_split_nocat  <- as.formula(paste("ind_dog ~", split_base_rhs, "+ offset(log(quad_area_ha))"))
f_split_tw_nocat <- as.formula(paste("residency_dog ~", split_base_rhs, "+ offset(log(quad_area_ha))"))
f_split_tw       <- as.formula(paste("residency_dog ~", split_base_rhs, "+ ind_cats_z + offset(log(quad_area_ha))"))
f_split_mem      <- as.formula(paste("ind_dog ~", split_base_rhs, "+ ind_cats_z + MEM1 + MEM2 + MEM3 + offset(log(quad_area_ha))"))

nb_survey_split         <- glmmTMB(f_split_cats,     family = nbinom2, data = model_data_survey)
nb_survey_split_nocat   <- glmmTMB(f_split_nocat,    family = nbinom2, data = model_data_survey)
tw_survey_split_nocat   <- glmmTMB(f_split_tw_nocat, family = tweedie(link = "log"), data = model_data_survey)
tw_survey_split_res     <- glmmTMB(f_split_tw,       family = tweedie(link = "log"), data = model_data_survey)
nb_full_mem_split      <- glmmTMB(f_split_mem,      family = nbinom2, data = model_data)

cat("\nVIF Check — Full Surveyed-Area Disaggregated Survey-Window NB GLM (with cat-count covariate):\n")
print(performance::check_collinearity(nb_survey_split))
cat("\nVIF Check — Full Surveyed-Area Disaggregated Survey-Window NB GLM (dog-only):\n")
print(performance::check_collinearity(nb_survey_split_nocat))

cat(sprintf(
  "\nAIC Comparison (Quadrat Models): Full Surveyed-Area Pooled Survey NB = %.1f vs. Disaggregated = %.1f | Pooled Full MEM = %.1f vs. Disaggregated Full MEM = %.1f\n",
  AIC(nb_survey), AIC(nb_survey_split), AIC(nb_full_mem), AIC(nb_full_mem_split)
))

run_dharma_diag(nb_survey_split,       model_data_survey, "Full Surveyed-Area Disaggregated Survey NB GLM")
run_dharma_diag(nb_survey_split_nocat, model_data_survey, "Full Surveyed-Area Disaggregated Survey NB GLM — dog-only")
run_dharma_diag(tw_survey_split_res,   model_data_survey, "Full Surveyed-Area Disaggregated Survey Tweedie")
run_dharma_diag(nb_full_mem_split,    model_data,       "Full Surveyed-Area Disaggregated Full-Period MEM NB GLM")

fmt_split_quad <- function(mod, label) {
  if (is.null(mod)) return(NULL)
  broom.mixed::tidy(mod, effects = "fixed", exponentiate = TRUE, conf.int = TRUE) |>
    filter(term != "(Intercept)") |>
    transmute(
      Model = label,
      Term  = term,
      IRR   = round(estimate, 3),
      CI_95 = sprintf("[%.3f, %.3f]", conf.low, conf.high),
      p     = signif(p.value, 3),
      AIC   = round(AIC(mod), 1)
    )
}

split_quad_corridor_tbl <- bind_rows(
  fmt_split_quad(nb_survey_corridor_split_nocat, sprintf("Survey-strip <=20 m NB [PRIMARY] (n=%d)", nrow(model_data_survey_corridor))),
  fmt_split_quad(tw_survey_corridor_split_nocat, sprintf("Survey-strip <=20 m Tweedie [PRIMARY] (n=%d)", nrow(model_data_survey_corridor)))
)
knitr::kable(split_quad_corridor_tbl, caption = "PRIMARY Domain-Matched Survey-Strip (n = 52) Disaggregated Quadrat Models: Permanent Campus Outlets (n = 6) vs. Daily Community Feeding Stations (n = 15)") |> print()

split_quad_tbl <- bind_rows(
  split_quad_corridor_tbl,
  fmt_split_quad(nb_survey_split_nocat, sprintf("Full Surveyed-Area NB [Sensitivity] (n=%d)", nrow(model_data_survey))),
  fmt_split_quad(tw_survey_split_nocat, sprintf("Full Surveyed-Area Tweedie [Sensitivity] (n=%d)", nrow(model_data_survey))),
  fmt_split_quad(nb_survey_split,       sprintf("Full Surveyed-Area NB + Cat Covariate [Sensitivity] (n=%d)", nrow(model_data_survey))),
  fmt_split_quad(tw_survey_split_res,   sprintf("Full Surveyed-Area Tweedie + Cat Covariate [Sensitivity] (n=%d)", nrow(model_data_survey))),
  fmt_split_quad(nb_full_mem_split,    sprintf("Full-Period MEM1-3 NB [Sensitivity] (n=%d)", nrow(model_data)))
)
knitr::kable(split_quad_tbl, caption = "Disaggregated Quadrat Models (Primary Survey Strip n = 52 and Full Surveyed-Area Sensitivity n = 57): Permanent Campus Outlets (n = 6) vs. Daily Community Feeding Stations (n = 15)")

# --- Chunk: peer-review-v15-sensitivities ---
# ---------------------------------------------------------------------------
# (A) Standardized Cumulative Route-Effort Offset Sensitivity Check
# ---------------------------------------------------------------------------
# Compare the primary food-mapping quadrat NB GLM (log quadrat-area offset) against
# a cumulative standardized route-effort offset (walkway_len_m / 1000 * n_std_dates_survey).
fmt_v14_mod <- function(mod, label) {
  broom.mixed::tidy(mod, effects = "fixed", conf.int = TRUE, exponentiate = TRUE) |>
    filter(term %in% c("dist_daily_z", "prov_intensity_z", "dist_buildings_z", "ind_cats_z")) |>
    transmute(
      Model = label, Term = term,
      IRR = round(estimate, 3),
      CI_95 = sprintf("[%.3f, %.3f]", conf.low, conf.high),
      p = signif(p.value, 3)
    )
}

route_len_total_km <- walkway_total_km
cat(sprintf(
  "Standardized cumulative team route effort (route length %.2f km/session): Full period = %.1f km (%d dates) | Food-mapping window = %.1f km (%d dates)\n",
  route_len_total_km, route_len_total_km * n_std_dates_full, n_std_dates_full,
  route_len_total_km * n_std_dates_survey, n_std_dates_survey
))
model_data_survey_route_eff <- model_data_survey |>
  filter(walkway_len_m > 0) |>
  mutate(cum_route_km = (walkway_len_m / 1000) * n_std_dates_survey)
nb_surv_nocat_routeoff <- glmmTMB(
  ind_dog ~ prov_intensity_z + dist_daily_z + dist_interm_z + dist_deact_z + dist_buildings_z +
    offset(log(cum_route_km)),
  family = nbinom2, data = model_data_survey_route_eff
)

zeff_tbl <- bind_rows(
  fmt_v14_mod(nb_survey_nocat,        sprintf("Full Surveyed-Area NB (area offset, n=%d)", nrow(model_data_survey))),
  fmt_v14_mod(nb_surv_nocat_routeoff, sprintf("NB (cum. route-km offset, n=%d)", nrow(model_data_survey_route_eff)))
)
if (exists("nb_surv_nocat_routeoff") && !is.null(nb_surv_nocat_routeoff)) {
  run_dharma_diag(nb_surv_nocat_routeoff, model_data_survey_route_eff, "Sec 5.4.2 Cumulative Route-Effort Offset (dog-only)")
}
knitr::kable(zeff_tbl, caption = "Standardized cumulative route-effort offset sensitivity check (Food-Mapping Window)")

# ---------------------------------------------------------------------------
# (B) Temporal Reliability Sensitivity (Excluding Single-Survey Daily Stations)
# ---------------------------------------------------------------------------
# Compare primary all-daily hubs (n = 21: 6 permanent + 15 daily community) against:
#   (i)  Repeated-survey daily hubs (n = 13: 6 permanent + 7 community stations with >=2 surveys)
#   (ii) Strictly persistent daily hubs (n = 10: 6 permanent + 4 community stations daily on ALL surveys)

feeders_daily_multi  <- feeders_stations |> filter(status_class == "Daily", n_surveys >= 2)
feeders_daily_strict <- feeders_stations |> filter(status_class == "Daily", n_surveys >= 2, min_days_per_month >= 30)

daily_multi_sf  <- bind_rows(human_sf, to_utm_sf(feeders_daily_multi))
daily_strict_sf <- bind_rows(human_sf, to_utm_sf(feeders_daily_strict))

cat(sprintf(
  "\n--- Daily Food Station Reliability Subsets ---\nAll daily hubs: n = %d | Repeated-survey daily (>=2 surveys + permanent): n = %d | Strictly persistent daily (all surveys daily + permanent): n = %d\n",
  nrow(daily_food_sf), nrow(daily_multi_sf), nrow(daily_strict_sf)
))

q_cent_sf <- st_as_sf(model_data_survey |> dplyr::select(quad_id, centroid_x, centroid_y),
                      coords = c("centroid_x", "centroid_y"), crs = 31982)

model_data_survey_rel <- model_data_survey |>
  mutate(
    dist_daily_multi_m  = apply(st_distance(q_cent_sf, daily_multi_sf), 1, min),
    dist_daily_strict_m = apply(st_distance(q_cent_sf, daily_strict_sf), 1, min),
    dist_daily_multi_z  = as.numeric(scale(dist_daily_multi_m)),
    dist_daily_strict_z = as.numeric(scale(dist_daily_strict_m))
  )

nb_rel_multi_nocat <- glmmTMB(
  ind_dog ~ prov_intensity_z + dist_daily_multi_z + dist_interm_z + dist_deact_z + dist_buildings_z +
    walkway_cov_prop_z + offset(log(quad_area_ha)),
  family = nbinom2, data = model_data_survey_rel
)
nb_rel_strict_nocat <- glmmTMB(
  ind_dog ~ prov_intensity_z + dist_daily_strict_z + dist_interm_z + dist_deact_z + dist_buildings_z +
    walkway_cov_prop_z + offset(log(quad_area_ha)),
  family = nbinom2, data = model_data_survey_rel
)
nb_rel_multi_cats <- glmmTMB(
  ind_dog ~ prov_intensity_z + dist_daily_multi_z + dist_interm_z + dist_deact_z + dist_buildings_z +
    ind_cats_z + walkway_cov_prop_z + offset(log(quad_area_ha)),
  family = nbinom2, data = model_data_survey_rel
)
nb_rel_strict_cats <- glmmTMB(
  ind_dog ~ prov_intensity_z + dist_daily_strict_z + dist_interm_z + dist_deact_z + dist_buildings_z +
    ind_cats_z + walkway_cov_prop_z + offset(log(quad_area_ha)),
  family = nbinom2, data = model_data_survey_rel
)

fmt_rel <- function(mod, term_name, label) {
  broom.mixed::tidy(mod, effects = "fixed", conf.int = TRUE, exponentiate = TRUE) |>
    filter(term == term_name) |>
    transmute(
      Model = label, Term = term,
      IRR = round(estimate, 3),
      CI_95 = sprintf("[%.3f, %.3f]", conf.low, conf.high),
      p = signif(p.value, 3),
      AIC = round(AIC(mod), 1)
    )
}

rel_tbl <- bind_rows(
  fmt_rel(nb_survey_nocat,      "dist_daily_z",        "Full Surveyed-Area NB (all daily, n=21)"),
  fmt_rel(nb_rel_multi_nocat,  "dist_daily_multi_z",  "NB (repeated-survey daily, n=13)"),
  fmt_rel(nb_rel_strict_nocat, "dist_daily_strict_z", "NB (strictly persistent daily, n=10)"),
  fmt_rel(nb_survey,            "dist_daily_z",        "NB + Cat Covariate (all daily, n=21)"),
  fmt_rel(nb_rel_multi_cats,   "dist_daily_multi_z",  "NB + Cat Covariate (repeated-survey daily, n=13)"),
  fmt_rel(nb_rel_strict_cats,  "dist_daily_strict_z", "NB + Cat Covariate (strictly persistent daily, n=10)")
)
run_dharma_diag(nb_rel_multi_nocat,  model_data_survey_rel, "Sec 5.4.2 Repeated-Survey Daily Hubs (dog-only)")
run_dharma_diag(nb_rel_strict_nocat, model_data_survey_rel, "Sec 5.4.2 Strictly Persistent Daily Hubs (dog-only)")
run_dharma_diag(nb_rel_multi_cats,   model_data_survey_rel, "Sec 5.4.2 Repeated-Survey Daily Hubs (with cat-count covariate)")
run_dharma_diag(nb_rel_strict_cats,  model_data_survey_rel, "Sec 5.4.2 Strictly Persistent Daily Hubs (with cat-count covariate)")
knitr::kable(rel_tbl, caption = "Table S4. Temporal reliability sensitivity: excluding single-survey daily community stations (Food-Mapping Window, all quadrats)")

# ---------------------------------------------------------------------------
# (C) Building-Adjacency Diagnostic for Mapped Food Stations
# ---------------------------------------------------------------------------
if (!is.null(buildings_utm) && nrow(buildings_utm) > 0) {
  check_bldg_adj <- function(sf_obj, label) {
    d <- apply(st_distance(sf_obj, buildings_utm), 1, min)
    tibble(
      Layer = label,
      n_stations = nrow(sf_obj),
      n_at_0m = sum(d <= 0.01),
      n_gt_0m = sum(d > 0.01),
      n_gt_5m = sum(d > 5.0),
      median_m = round(median(d), 2),
      max_m = round(max(d), 2)
    )
  }
  bldg_adj_tbl <- bind_rows(
    check_bldg_adj(human_sf,          "Permanent campus outlets (n=6)"),
    check_bldg_adj(feeders_daily_sf,  "Daily community feeding stations (n=15)"),
    check_bldg_adj(daily_food_sf,     "All daily food combined (n=21)"),
    check_bldg_adj(feeders_interm_sf, "Weekly community feeding stations (n=24)"),
    check_bldg_adj(feeders_deact_sf,  "Inactive stations (n=9)"),
    if (exists("water_active_sf") && !is.null(water_active_sf) && nrow(water_active_sf) > 0) check_bldg_adj(water_active_sf, sprintf("Active water stations (n=%d)", nrow(water_active_sf))) else NULL
  )
  knitr::kable(bldg_adj_tbl, caption = "Table S5. Exact vector Euclidean distance (sf::st_distance()) of mapped food and water stations to campus building polygons (building-adjacency diagnostic)")
}

if (!is.null(buildings_utm) && nrow(buildings_utm) > 0) {
  d_daily_bldg <- apply(st_distance(daily_food_sf, buildings_utm), 1, min)
  if (sum(d_daily_bldg > 5.0) >= 3) {
    daily_offbldg_sf <- daily_food_sf[d_daily_bldg > 5.0, ]
    model_data_survey_rel$dist_daily_offbldg_z <- as.numeric(scale(apply(st_distance(q_cent_sf, daily_offbldg_sf), 1, min)))
    nb_offbldg <- glmmTMB(
      ind_dog ~ prov_intensity_z + dist_daily_offbldg_z + dist_interm_z + dist_deact_z + dist_buildings_z +
        walkway_cov_prop_z + offset(log(quad_area_ha)),
      family = nbinom2, data = model_data_survey_rel
    )
    cat("\nOff-building (>5 m) daily food sensitivity model (n =", nrow(daily_offbldg_sf), "stations):\n")
    print(broom.mixed::tidy(nb_offbldg, effects = "fixed", conf.int = TRUE, exponentiate = TRUE))
  } else {
    cat(sprintf(
      "\nBuilding-adjacency diagnostic: Only %d of %d daily food stations sit >5 m from campus building polygons (%d at 0 m), confirming structural co-location that precludes a standalone off-building food-only sensitivity model without experimental manipulation.\n",
      sum(d_daily_bldg > 5.0), nrow(daily_food_sf), sum(d_daily_bldg <= 0.01)
    ))
  }
}

# --- Chunk: quadrat-prov-intensity-sensitivity ---
# Pairwise correlations among alternative 50 m KDE metrics across all modeled quadrats
kde_cor_mat <- round(cor(model_data_survey[, c(
  "prov_intensity_z", "comm_prov_intensity_z", "active_station_dens_z", "comm_station_dens_z"
)]), 3)
knitr::kable(
  as.data.frame(kde_cor_mat),
  caption = "Pearson correlations among alternative 50 m provisioning-intensity and station-density KDE metrics across all 57 quadrats"
)

kde_specs <- c(
  "Combined provisioning intensity (KDE; baseline)"       = "prov_intensity_z",
  "Community-station provisioning intensity (KDE only)"    = "comm_prov_intensity_z",
  "Unweighted active-station density (all active, w = 1)" = "active_station_dens_z",
  "Unweighted community-station density (community, w = 1)" = "comm_station_dens_z"
)

extract_quad_kde_row <- function(mod, label, model_type, kde_var, anchor_var = "dist_daily_z") {
  if (is.null(mod)) return(NULL)
  td <- broom.mixed::tidy(mod, effects = "fixed", exponentiate = TRUE, conf.int = TRUE)
  rk <- td |> filter(term == kde_var)
  ra <- td |> filter(term == anchor_var)
  tibble(
    Model_Family = model_type,
    KDE_Specification = label,
    KDE_IRR = sprintf("%.3f [%.3f, %.3f]", rk$estimate, rk$conf.low, rk$conf.high),
    KDE_p = signif(rk$p.value, 3),
    Anchor_Term = anchor_var,
    Anchor_IRR = sprintf("%.3f [%.3f, %.3f]", ra$estimate, ra$conf.low, ra$conf.high),
    Anchor_p = signif(ra$p.value, 3),
    AIC = round(AIC(mod), 1)
  )
}

quad_kde_sens_rows <- list()
for (nm in names(kde_specs)) {
  kv <- kde_specs[[nm]]
  f_nb_nocat <- update(nb_formula_nocat, as.formula(paste0(". ~ . - prov_intensity_z + ", kv)))
  m_nb_nocat <- glmmTMB(f_nb_nocat, family = nbinom2, data = model_data_survey)
  record_glmmtmb_conv(m_nb_nocat, sprintf("kde_sens_nb_%s", kv), "03_quadrat_models")
  quad_kde_sens_rows[[length(quad_kde_sens_rows) + 1]] <- extract_quad_kde_row(
    m_nb_nocat, nm, "Full Surveyed-Area NB (n = 57)", kv, "dist_daily_z"
  )

  m_tw_nocat <- tryCatch(
    glmmTMB(update(f_nb_nocat, residency_dog ~ .), family = tweedie(link = "log"), data = model_data_survey),
    error = function(e) NULL
  )
  record_glmmtmb_conv(m_tw_nocat, sprintf("kde_sens_tw_%s", kv), "03_quadrat_models")
  quad_kde_sens_rows[[length(quad_kde_sens_rows) + 1]] <- extract_quad_kde_row(
    m_tw_nocat, nm, "Full Surveyed-Area Tweedie (n = 57)", kv, "dist_daily_z"
  )

  # Disaggregated permanent-outlet vs. daily-feeder cat-free NB check
  f_split_nocat <- update(f_nb_nocat, . ~ . - dist_daily_z + dist_human_food_z + dist_daily_feeder_z)
  m_split_nocat <- glmmTMB(f_split_nocat, family = nbinom2, data = model_data_survey)
  record_glmmtmb_conv(m_split_nocat, sprintf("kde_sens_split_nb_%s", kv), "03_quadrat_models")
  quad_kde_sens_rows[[length(quad_kde_sens_rows) + 1]] <- extract_quad_kde_row(
    m_split_nocat, nm, "Disaggregated Full Surveyed-Area NB (Perm. Outlets)", kv, "dist_human_food_z"
  )
}

quad_kde_sens_tbl <- bind_rows(quad_kde_sens_rows)
knitr::kable(
  quad_kde_sens_tbl,
  caption = "Table S6. Quadrat-scale provisioning-intensity KDE sensitivity (Oct 2024-Jan 2026, n = 57): combined bowl-days/month KDE vs. community-feeder-only KDE and unweighted active-station density"
)

# --- Chunk: quadrat-peer-review-v21-checks ---
# (1) Raw Mean & SD of standardized quadrat predictors
quad_raw_cols <- c(
  "prov_intensity_kde"  = "Provisioning intensity KDE (bowl-days/mo/m^2)",
  "dist_daily_food_m"   = "Distance to combined daily food (m)",
  "dist_human_food_m"   = "Distance to permanent campus outlets (m)",
  "dist_daily_feeder_m" = "Distance to daily community feeding stations (m)",
  "dist_interm_m"       = "Distance to weekly community feeding stations (m)",
  "dist_deact_m"        = "Distance to inactive stations (m)",
  "dist_buildings_m"    = "Distance to campus buildings (m)",
  "walkway_cov_prop"    = "20 m footway coverage proportion [0-1]",
  "ind_cat"             = "Sympatric cat count (unique individuals/quadrat)"
)
quad_scale_tbl <- purrr::imap_dfr(quad_raw_cols, function(lbl, col) {
  if (!(col %in% names(model_data_survey))) return(NULL)
  v <- model_data_survey[[col]]
  tibble(
    Predictor = lbl,
    Mean = signif(mean(v, na.rm = TRUE), 4),
    SD   = signif(sd(v, na.rm = TRUE), 4),
    Median = signif(median(v, na.rm = TRUE), 4),
    Range = sprintf("%s to %s", signif(min(v, na.rm = TRUE), 3), signif(max(v, na.rm = TRUE), 3))
  )
})
knitr::kable(quad_scale_tbl, caption = "Table S12A. Raw mean, SD (1-SD standardization unit), median, and range of quadrat-level predictors (Food-Mapping Window, n = 57)") |> print()

# (2) Cat-free n = 52 corridor-restricted NB & Tweedie + cat-free n = 56 (excluding unsurveyed quad_id = 18) + dog-only Full-Period MEM
nb_survey_corridor_nocat <- NULL
tw_survey_corridor_nocat <- NULL
if (!is.null(model_data_survey_corridor)) {
  f_corr_nocat <- ind_dog ~ prov_intensity_z + dist_daily_z + dist_interm_z + dist_deact_z + dist_buildings_z + offset(log(walkway_area_ha))
  nb_survey_corridor_nocat <- glmmTMB(f_corr_nocat, family = nbinom2, data = model_data_survey_corridor)
  tw_survey_corridor_nocat <- tryCatch(
    glmmTMB(update(f_corr_nocat, residency_dog ~ .), family = tweedie(link = "log"), data = model_data_survey_corridor),
    error = function(e) NULL
  )
}
md_surv_n56 <- model_data_survey |> filter(walkway_area_ha > 0)
nb_survey_n56_nocat <- glmmTMB(nb_formula_nocat, family = nbinom2, data = md_surv_n56)
tw_survey_n56_nocat <- tryCatch(
  glmmTMB(update(nb_formula_nocat, residency_dog ~ .), family = tweedie(link = "log"), data = md_surv_n56),
  error = function(e) NULL
)
nb_full_mem_nocat <- tryCatch(
  glmmTMB(update(nb_formula_nocat, . ~ . + MEM1 + MEM2 + MEM3), family = nbinom2, data = model_data),
  error = function(e) NULL
)

fmt_q_sens <- function(mod, lbl) {
  if (is.null(mod)) return(NULL)
  broom.mixed::tidy(mod, effects = "fixed", conf.int = TRUE, exponentiate = TRUE) |>
    filter(term %in% c("dist_daily_z", "prov_intensity_z", "dist_interm_z", "dist_deact_z", "dist_buildings_z")) |>
    transmute(
      Model = lbl,
      Term = term,
      IRR = round(estimate, 3),
      CI_95 = sprintf("[%.3f, %.3f]", conf.low, conf.high),
      p = signif(p.value, 3),
      AIC = round(AIC(mod), 1)
    )
}

domain_sens_tbl <- bind_rows(
  fmt_q_sens(nb_survey_corridor_nocat, sprintf("Primary Survey-strip NB (walkway_area_ha > 0.05 ha, n = %d)", nrow(model_data_survey_corridor))),
  fmt_q_sens(tw_survey_corridor_nocat, sprintf("Primary Survey-strip Tweedie (walkway_area_ha > 0.05 ha, n = %d)", nrow(model_data_survey_corridor))),
  fmt_q_sens(nb_survey_n56_nocat,      sprintf("Full Surveyed-Area NB excl. unsurveyed quad_id=18 (n = %d)", nrow(md_surv_n56))),
  fmt_q_sens(tw_survey_n56_nocat,      sprintf("Full Surveyed-Area Tweedie excl. unsurveyed quad_id=18 (n = %d)", nrow(md_surv_n56))),
  fmt_q_sens(nb_full,                  sprintf("Full-Period NB (unfiltered, n = %d)", nrow(model_data))),
  fmt_q_sens(nb_full_mem_nocat,        sprintf("Full-Period NB + MEM1-3 (dog-only) (n = %d)", nrow(model_data)))
)
knitr::kable(domain_sens_tbl, caption = "Table S12B. Domain-harmonization sensitivity checks: survey-strip (n = 52), full surveyed-area excluding unsurveyed quad_id = 18 (n = 56), and dog-only Full-Period + MEM (n = 57)") |> print()

# (3) Sympatric cat correlations with disaggregated food sources (Claim Audit 10)
cat(sprintf(
  "Sympatric cat quadrat correlations (n = %d): r(cats, dist_human_food_z) = %.3f | r(cats, dist_daily_feeder_z) = %.3f | r(cats, prov_intensity_z) = %.3f | r(cats, walkway_cov_prop_z) = %.3f\n",
  nrow(model_data_survey),
  cor(model_data_survey$ind_cats_z, model_data_survey$dist_human_food_z),
  cor(model_data_survey$ind_cats_z, model_data_survey$dist_daily_feeder_z),
  cor(model_data_survey$ind_cats_z, model_data_survey$prov_intensity_z),
  cor(model_data_survey$ind_cats_z, model_data_survey$walkway_cov_prop_z)
))
cat("Note on cum_route_km offset (Section 5.4.2): because all 51 route-intersecting quadrats are multiplied by the same constant (67 standardized survey dates), log(cum_route_km) shifts only the intercept relative to static log(walkway_len_km) and tests route-length offset scaling rather than variable quadrat revisit intensity.\n")

# --- Chunk: quadrat-sex-full ---
model_long <- model_data |>
  dplyr::select(quad_id, quad_area_ha, walkway_cov_prop_z, centroid_x, centroid_y,
                prov_intensity_z, dist_daily_z, dist_interm_z, dist_deact_z,
                dist_buildings_z, ind_cats_z, MEM1, MEM2, MEM3, ind_dog_female, ind_dog_male) |>
  pivot_longer(cols = c(ind_dog_female, ind_dog_male), names_to = "sex", values_to = "ind_dog_sex") |>
  mutate(sex_num = ifelse(sex == "ind_dog_male", 0.5, -0.5))

# Add MEM1-MEM3 spatial filtering to Full-Period Sex-Stratified GLMM
glmm_sex_formula <- if (use_local_gis && has_footways) {
  ind_dog_sex ~ sex_num * (prov_intensity_z + dist_daily_z + dist_buildings_z) +
    dist_interm_z + dist_deact_z + ind_cats_z + walkway_cov_prop_z +
    MEM1 + MEM2 + MEM3 + (1 | quad_id) + offset(log(quad_area_ha))
} else if (use_local_gis) {
  ind_dog_sex ~ sex_num * (prov_intensity_z + dist_daily_z + dist_buildings_z) +
    dist_interm_z + dist_deact_z + ind_cats_z +
    MEM1 + MEM2 + MEM3 + (1 | quad_id) + offset(log(quad_area_ha))
} else {
  ind_dog_sex ~ sex_num * (prov_intensity_z + dist_daily_z) +
    dist_interm_z + dist_deact_z + ind_cats_z +
    MEM1 + MEM2 + MEM3 + (1 | quad_id) + offset(log(quad_area_ha))
}

glmm_sex_fam <- "nbinom1"
glmm_sex <- tryCatch(
  fit_glmmtmb_safe(
    glmm_sex_formula, family = nbinom1, data = model_long,
    control = glmmTMBControl(optCtrl = list(iter.max = 200, eval.max = 200))
  ),
  error = function(e) NULL
)
if (is.null(glmm_sex) || !isTRUE(glmm_sex$sdr$pdHess)) {
  glmm_sex_fam <- "poisson"
  glmm_sex <- glmmTMB(
    glmm_sex_formula, family = poisson, data = model_long,
    control = glmmTMBControl(optCtrl = list(iter.max = 200, eval.max = 200))
  )
}
cat(sprintf("Full-period sex GLMM (n = %d across %d quadrats) converged with family = %s (pdHess = %s)\n", nrow(model_long), nrow(model_data), glmm_sex_fam, isTRUE(glmm_sex$sdr$pdHess)))
print(performance::check_collinearity(glmm_sex))

glmm_irr_tbl <- broom.mixed::tidy(glmm_sex, effects = "fixed", conf.int = TRUE) |>
  mutate(
    IRR = round(exp(estimate), 3),
    IRR_low = round(exp(conf.low), 3),
    IRR_high = round(exp(conf.high), 3),
    Estimate = round(estimate, 3),
    SE = round(std.error, 3),
    p_value = signif(p.value, 3)
  ) |>
  dplyr::select(term, Estimate, SE, IRR, IRR_low, IRR_high, p_value)
knitr::kable(glmm_irr_tbl, caption = sprintf("Full-Period Sex-Stratified Quadrat GLMM (%s; n = %d across %d quadrats; sum-coded sex: -0.5 Female, +0.5 Male)", glmm_sex_fam, nrow(model_long), nrow(model_data)))

sim_glmm_sex <- DHARMa::simulateResiduals(glmm_sex, n = 1000)
print(DHARMa::testDispersion(sim_glmm_sex, plot = FALSE))
sim_glmm_sex_q <- DHARMa::recalculateResiduals(sim_glmm_sex, group = model_long$quad_id)
print(DHARMa::testSpatialAutocorrelation(sim_glmm_sex_q, x = model_data$centroid_x, y = model_data$centroid_y, plot = FALSE))

# Quasibinomial Male-Proportion GLM across all occupied quadrats (retaining dist_deact_z; exposure cancels in M/F ratio)
sex_prop_data <- model_data |> filter((ind_dog_male + ind_dog_female) > 0)
prop_formula <- if (use_local_gis) {
  cbind(ind_dog_male, ind_dog_female) ~ prov_intensity_z + dist_daily_z + dist_interm_z + dist_deact_z + dist_buildings_z + ind_cats_z
} else {
  cbind(ind_dog_male, ind_dog_female) ~ prov_intensity_z + dist_daily_z + dist_interm_z + dist_deact_z + ind_cats_z
}
glm_sex_prop <- glm(prop_formula, family = quasibinomial, data = sex_prop_data, control = glm.control(maxit = 100))
cat("\nCollinearity check (Full-Period Male-Proportion Quasibinomial GLM):\n")
print(performance::check_collinearity(glm_sex_prop))

modelsummary(
  list("Male Proportion — Full Period (Quasibinomial)" = glm_sex_prop),
  exponentiate = TRUE,
  estimate = "{estimate} [{conf.low}, {conf.high}]",
  statistic = "p.value",
  stars = TRUE,
  title = "Full-Period Quasibinomial GLM predicting male dog proportion per occupied quadrat (ORs & 95% CIs)"
)

# --- Chunk: quadrat-sex-survey ---
model_long_survey <- model_data_survey |>
  dplyr::select(quad_id, quad_area_ha, walkway_cov_prop_z, centroid_x, centroid_y,
                prov_intensity_z, dist_daily_z, dist_interm_z, dist_deact_z,
                dist_buildings_z, ind_cats_z, ind_dog_female, ind_dog_male) |>
  pivot_longer(cols = c(ind_dog_female, ind_dog_male), names_to = "sex", values_to = "ind_dog_sex") |>
  mutate(sex_num = ifelse(sex == "ind_dog_male", 0.5, -0.5))

glmm_sex_survey_formula <- ind_dog_sex ~ sex_num * (prov_intensity_z + dist_daily_z + dist_buildings_z) +
  dist_interm_z + dist_deact_z + ind_cats_z + walkway_cov_prop_z +
  (1 | quad_id) + offset(log(quad_area_ha))

glmm_sex_survey_fam <- "nbinom1"
glmm_sex_survey <- tryCatch(
  glmmTMB(
    glmm_sex_survey_formula, family = nbinom1, data = model_long_survey,
    control = glmmTMBControl(optCtrl = list(iter.max = 200, eval.max = 200))
  ),
  error = function(e) NULL
)
if (is.null(glmm_sex_survey) || !isTRUE(glmm_sex_survey$sdr$pdHess)) {
  glmm_sex_survey_fam <- "poisson"
  glmm_sex_survey <- tryCatch(
    glmmTMB(
      glmm_sex_survey_formula, family = poisson, data = model_long_survey,
      control = glmmTMBControl(optCtrl = list(iter.max = 200, eval.max = 200))
    ),
    error = function(e) { message("Survey-window sex GLMM did not converge: ", e$message); NULL }
  )
}

glmm_sex_survey_tbl <- NULL
if (!is.null(glmm_sex_survey)) {
  cat(sprintf("Survey-window sex GLMM (n = %d across %d quadrats) converged with family = %s (pdHess = %s)\n", nrow(model_long_survey), nrow(model_data_survey), glmm_sex_survey_fam, isTRUE(glmm_sex_survey$sdr$pdHess)))
  print(performance::check_collinearity(glmm_sex_survey))
  glmm_sex_survey_tbl <- broom.mixed::tidy(glmm_sex_survey, effects = "fixed", conf.int = TRUE) |>
    mutate(
      IRR = round(exp(estimate), 3),
      IRR_low = round(exp(conf.low), 3),
      IRR_high = round(exp(conf.high), 3),
      Estimate = round(estimate, 3),
      SE = round(std.error, 3),
      p_value = signif(p.value, 3)
    ) |>
    dplyr::select(term, Estimate, SE, IRR, IRR_low, IRR_high, p_value)
  print(knitr::kable(glmm_sex_survey_tbl, caption = sprintf("Survey-Window Sex-Stratified Quadrat GLMM (%s; n = %d across %d quadrats; Oct 2024 - Jan 2026; sum-coded sex)", glmm_sex_survey_fam, nrow(model_long_survey), nrow(model_data_survey))))
  cat("\n")
  sim_glmm_sex_surv <- DHARMa::simulateResiduals(glmm_sex_survey, n = 1000)
  print(DHARMa::testDispersion(sim_glmm_sex_surv, plot = FALSE))
  sim_glmm_sex_surv_q <- DHARMa::recalculateResiduals(sim_glmm_sex_surv, group = model_long_survey$quad_id)
  print(DHARMa::testSpatialAutocorrelation(sim_glmm_sex_surv_q, x = model_data_survey$centroid_x, y = model_data_survey$centroid_y, plot = FALSE))
}

sex_prop_survey <- model_data_survey |> filter((ind_dog_male + ind_dog_female) > 0)
glm_sex_prop_survey <- glm(prop_formula, family = quasibinomial, data = sex_prop_survey, control = glm.control(maxit = 100))
cat("\nCollinearity check (Survey-Window Male-Proportion Quasibinomial GLM):\n")
print(performance::check_collinearity(glm_sex_prop_survey))

modelsummary(
  list("Male Proportion — Survey Window (Quasibinomial)" = glm_sex_prop_survey),
  exponentiate = TRUE, estimate = "{estimate} [{conf.low}, {conf.high}]",
  statistic = "p.value", stars = TRUE,
  title = "Survey-Window Quasibinomial GLM predicting male dog proportion per occupied quadrat"
)
}, split = TRUE)

assign("03_quadrat_models_console_log", .stage_log)


.stage_new_objs <- setdiff(ls(all.names = FALSE), c(.stage_pre_objs, ".stage_pre_objs", ".stage_log"))

# Variance-explained summary for primary local-sector (80 x 80 m quadrat) models (v34)
# Uses fast, bounded null fits; for Tweedie null models, fixes power parameter psi at the
# full-model MLE so dtweedie cannot wander toward p -> 1 and stall CppAD/Bessel evaluation.
fit_quadrat_null_r2 <- function(mod, df_m, y_col, fam_obj, offset_col = NULL, label_txt = "") {
  if (is.null(mod) || !is.data.frame(df_m) || !(y_col %in% names(df_m))) return(NULL)
  f0 <- if (!is.null(offset_col) && offset_col %in% names(df_m)) {
    stats::as.formula(paste0(y_col, " ~ 1 + offset(log(", offset_col, "))"))
  } else {
    stats::as.formula(paste0(y_col, " ~ 1"))
  }
  ctrl <- glmmTMB::glmmTMBControl(optCtrl = list(iter.max = 60L, eval.max = 100L))
  is_tw <- is.list(fam_obj) && identical(fam_obj$family, "tweedie")
  m0 <- tryCatch({
    if (is_tw && !is.null(mod$fit$par) && "psi" %in% names(mod$fit$par)) {
      psi_hat <- unname(mod$fit$par["psi"])
      glmmTMB::glmmTMB(
        f0, family = fam_obj, data = df_m,
        start = list(psi = psi_hat),
        map   = list(psi = factor(NA)),
        control = ctrl
      )
    } else {
      glmmTMB::glmmTMB(f0, family = fam_obj, data = df_m, control = ctrl)
    }
  }, error = function(e) NULL)
  r2 <- calc_glmmtmb_r2(mod, m0, y_obs = df_m[[y_col]])
  rm(m0)
  tibble::tibble(
    Scale = "Local sector scale (80 x 80 m)",
    Model = label_txt,
    n_units = nrow(df_m),
    McFadden_R2 = round(r2$mcfadden_r2, 3),
    CoxSnell_R2 = round(r2$cox_snell_r2, 3),
    Nagelkerke_R2 = round(r2$nagelkerke_r2, 3),
    Resp_R2 = round(r2$resp_r2, 3)
  )
}
message("  [Stage 3] Computing quadrat null-model pseudo-R2 summary ...")
quadrat_fit_tbl <- dplyr::bind_rows(
  if (exists("nb_survey_corridor_nocat") && !is.null(nb_survey_corridor_nocat)) fit_quadrat_null_r2(nb_survey_corridor_nocat, model_data_survey_corridor, "ind_dog", glmmTMB::nbinom2, "walkway_area_ha", "Aligned surveyed quadrats NB (combined daily food, n=52)") else NULL,
  if (exists("tw_survey_corridor_nocat") && !is.null(tw_survey_corridor_nocat)) fit_quadrat_null_r2(tw_survey_corridor_nocat, model_data_survey_corridor, "residency_dog", glmmTMB::tweedie(link = "log"), "walkway_area_ha", "Aligned surveyed quadrats Tweedie (combined daily food, n=52)") else NULL,
  if (exists("nb_survey_corridor_split_nocat") && !is.null(nb_survey_corridor_split_nocat)) fit_quadrat_null_r2(nb_survey_corridor_split_nocat, model_data_survey_corridor, "ind_dog", glmmTMB::nbinom2, "walkway_area_ha", "Aligned surveyed quadrats NB (permanent vs. daily community, n=52)") else NULL,
  if (exists("tw_survey_corridor_split_nocat") && !is.null(tw_survey_corridor_split_nocat)) fit_quadrat_null_r2(tw_survey_corridor_split_nocat, model_data_survey_corridor, "residency_dog", glmmTMB::tweedie(link = "log"), "walkway_area_ha", "Aligned surveyed quadrats Tweedie (permanent vs. daily community, n=52)") else NULL,
  if (exists("tw_survey_split_nocat") && !is.null(tw_survey_split_nocat)) fit_quadrat_null_r2(tw_survey_split_nocat, model_data_survey, "residency_dog", glmmTMB::tweedie(link = "log"), NULL, "Aligned full-area individual-weighted Tweedie (permanent vs. community, n=57)") else NULL,
  if (exists("nb_full") && !is.null(nb_full)) fit_quadrat_null_r2(nb_full, model_data, "ind_dog", glmmTMB::nbinom2, "quad_area_ha", "Full-period quadrats NB (unfiltered, n=57)") else NULL,
  if (exists("nb_full_mem") && !is.null(nb_full_mem)) fit_quadrat_null_r2(nb_full_mem, model_data, "ind_dog", glmmTMB::nbinom2, "quad_area_ha", "Full-period quadrats NB (+ spatial MEM1-3, n=57)") else NULL
)

# Formal S1/S2 diagnostic summary table (VIF, DHARMa uniformity/dispersion/outliers, Moran's I) for primary & sensitivity quadrat models
extract_quadrat_diag <- function(mod, df, label) {
  if (is.null(mod)) return(NULL)
  max_vif <- tryCatch({
    cc <- performance::check_collinearity(mod)
    round(max(cc$VIF, na.rm = TRUE), 2)
  }, error = function(e) NA_real_)
  sim <- tryCatch(DHARMa::simulateResiduals(mod, n = 1000), error = function(e) NULL)
  ks_p   <- if (!is.null(sim)) tryCatch(round(DHARMa::testUniformity(sim, plot = FALSE)$p.value, 3), error = function(e) NA_real_) else NA_real_
  disp_p <- if (!is.null(sim)) tryCatch(round(DHARMa::testDispersion(sim, plot = FALSE)$p.value, 3), error = function(e) NA_real_) else NA_real_
  out_p  <- if (!is.null(sim)) tryCatch(round(DHARMa::testOutliers(sim, plot = FALSE)$p.value, 3), error = function(e) NA_real_) else NA_real_
  mor <- if (!is.null(sim)) tryCatch(DHARMa::testSpatialAutocorrelation(sim, x = df$centroid_x, y = df$centroid_y, plot = FALSE), error = function(e) NULL) else NULL
  mor_i <- if (!is.null(mor)) round(unname(as.numeric(mor$statistic["observed"])), 3) else NA_real_
  mor_p <- if (!is.null(mor)) round(as.numeric(mor$p.value), 3) else NA_real_
  tibble::tibble(
    Model            = label,
    n                = nrow(df),
    pdHess           = isTRUE(mod$sdr$pdHess),
    Max_VIF          = max_vif,
    DHARMa_KS_p      = ks_p,
    DHARMa_Disp_p    = disp_p,
    DHARMa_Outlier_p = out_p,
    Moran_I          = mor_i,
    Moran_p          = mor_p
  )
}
quadrat_diag_tbl <- dplyr::bind_rows(
  if (exists("nb_survey_corridor_nocat"))       extract_quadrat_diag(nb_survey_corridor_nocat,       model_data_survey_corridor, "Aligned Surveyed Quadrats NB (pooled daily food, n=52)") else NULL,
  if (exists("tw_survey_corridor_nocat"))       extract_quadrat_diag(tw_survey_corridor_nocat,       model_data_survey_corridor, "Aligned Surveyed Quadrats Tweedie (pooled daily food, n=52)") else NULL,
  if (exists("nb_survey_corridor_split_nocat")) extract_quadrat_diag(nb_survey_corridor_split_nocat, model_data_survey_corridor, "Aligned Surveyed Quadrats NB (disaggregated food, n=52)") else NULL,
  if (exists("tw_survey_corridor_split_nocat")) extract_quadrat_diag(tw_survey_corridor_split_nocat, model_data_survey_corridor, "Aligned Surveyed Quadrats Tweedie (disaggregated food, n=52)") else NULL,
  if (exists("nb_survey_corridor"))             extract_quadrat_diag(nb_survey_corridor,             model_data_survey_corridor, "Aligned Surveyed Quadrats NB (+ cat covariate, n=52)") else NULL,
  if (exists("nb_survey_nocat"))                extract_quadrat_diag(nb_survey_nocat,                model_data_survey,          "Aligned Full Surveyed-Area NB (dog-only, n=57)") else NULL,
  if (exists("nb_survey"))                      extract_quadrat_diag(nb_survey,                      model_data_survey,          "Aligned Full Surveyed-Area NB (+ cat covariate, n=57)") else NULL,
  if (exists("nb_full"))                        extract_quadrat_diag(nb_full,                        model_data,                 "Full-Period NB (unfiltered, n=57)") else NULL,
  if (exists("nb_full_mem"))                    extract_quadrat_diag(nb_full_mem,                    model_data,                 "Full-Period NB (+ spatial MEM1-3, n=57)") else NULL
)


# P2a Formal Wald slope contrasts (daily food vs. weekly, inactive, buildings) (v52)
compute_wald_slope_contrasts <- function(mod, model_label) {
  if (is.null(mod)) return(NULL)
  tryCatch({
    b <- glmmTMB::fixef(mod)$cond
    V <- stats::vcov(mod)$cond
    pairs <- list(
      c("dist_daily_z", "dist_interm_z", "Daily food vs. Weekly stations"),
      c("dist_daily_z", "dist_deact_z",  "Daily food vs. Inactive stations"),
      c("dist_daily_z", "dist_buildings_z", "Daily food vs. Buildings")
    )
    dplyr::bind_rows(lapply(pairs, function(pr) {
      t1 <- pr[1]; t2 <- pr[2]; lbl <- pr[3]
      if (!(t1 %in% names(b)) || !(t2 %in% names(b))) return(NULL)
      diff_b <- unname(b[t1] - b[t2])
      se_d   <- sqrt(max(0, V[t1, t1] + V[t2, t2] - 2 * V[t1, t2]))
      z_val  <- diff_b / se_d
      p_val  <- 2 * stats::pnorm(-abs(z_val))
      tibble::tibble(
        Model = model_label,
        Contrast = lbl,
        Delta_Beta = round(diff_b, 3),
        SE = round(se_d, 3),
        IRR_Ratio = round(exp(diff_b), 3),
        CI_95 = sprintf("[%.3f, %.3f]", exp(diff_b - 1.96 * se_d), exp(diff_b + 1.96 * se_d)),
        z = round(z_val, 2),
        p_value = ifelse(p_val < 0.001, "<0.001", sprintf("%.3f", p_val))
      )
    }))
  }, error = function(e) NULL)
}

quadrat_slope_contrasts_tbl <- dplyr::bind_rows(
  if (exists("nb_survey_corridor_nocat")) compute_wald_slope_contrasts(nb_survey_corridor_nocat, "Aligned Surveyed Quadrats NB (n = 52)") else NULL,
  if (exists("tw_survey_corridor_nocat")) compute_wald_slope_contrasts(tw_survey_corridor_nocat, "Aligned Surveyed Quadrats Tweedie (n = 52)") else NULL
)

# Window-by-date split sensitivity: mapped window vs. unmapped combined vs. pre-mapping (2023-2024) vs. post-mapping (2026) vs. full period,
# contrasting combined daily food against permanent outlets alone (v61)
quadrat_date_split_tbl <- NULL
if (exists("sightings_campus") && exists("food_win_start") && exists("food_win_end") &&
    exists("build_quadrat_dataset") && isTRUE(has_footways)) {
  quadrat_date_split_tbl <- tryCatch({
    s_in   <- sightings_campus |> dplyr::filter(date_clean >= food_win_start, date_clean <= food_win_end)
    s_out  <- sightings_campus |> dplyr::filter(date_clean < food_win_start | date_clean > food_win_end)
    s_pre  <- sightings_campus |> dplyr::filter(date_clean < food_win_start)
    s_post <- sightings_campus |> dplyr::filter(date_clean > food_win_end)

    fit_split <- function(s_df, lbl) {
      if (is.null(s_df) || nrow(s_df) == 0L) return(NULL)
      qd <- build_quadrat_dataset(s_df, corridor_only = TRUE)
      if (is.null(qd) || nrow(qd) < 10L) return(NULL)

      n_dates_sub <- dplyr::n_distinct(s_df$date_clean)
      dog_rows <- s_df |> dplyr::filter(espécie == "Canis familiaris")
      n_dog_sight <- nrow(dog_rows)
      n_dog_uniq  <- dplyr::n_distinct(dog_rows$Nome_clean)

      fit_nb_term <- function(fml, term_name) {
        tryCatch({
          m1 <- glmmTMB::glmmTMB(fml, family = glmmTMB::nbinom2, data = qd)
          m0 <- glmmTMB::glmmTMB(ind_dog ~ 1 + offset(log(walkway_area_ha)), family = glmmTMB::nbinom2, data = qd)
          cf <- summary(m1)$coefficients$cond
          est <- cf[term_name, "Estimate"]
          se  <- cf[term_name, "Std. Error"]
          pv  <- cf[term_name, "Pr(>|z|)"]
          r2l <- max(0, round(1 - exp(-2 * (as.numeric(stats::logLik(m1)) - as.numeric(stats::logLik(m0))) / nrow(qd)), 3))
          list(
            irr_ci = sprintf("%.3f [%.3f, %.3f]", exp(est), exp(est - 1.96 * se), exp(est + 1.96 * se)),
            p_str  = ifelse(is.na(pv), "NA", ifelse(pv < 0.001, "<0.001", sprintf("%.3f", pv))),
            r2l    = r2l
          )
        }, error = function(e) list(irr_ci = "NA", p_str = "NA", r2l = NA_real_))
      }

      f_daily <- ind_dog ~ prov_intensity_z + dist_daily_z + dist_interm_z + dist_deact_z + dist_buildings_z + offset(log(walkway_area_ha))
      f_perm  <- ind_dog ~ dist_human_food_z + dist_buildings_z + offset(log(walkway_area_ha))
      res_d <- fit_nb_term(f_daily, "dist_daily_z")
      res_p <- fit_nb_term(f_perm,  "dist_human_food_z")

      tibble::tibble(
        Subset = lbl,
        Dates = n_dates_sub,
        `Dog sightings` = n_dog_sight,
        `Unique dogs` = n_dog_uniq,
        Quadrats = nrow(qd),
        `Combined daily food IRR [95% CI]` = res_d$irr_ci,
        `p (daily)` = res_d$p_str,
        `R2_lik (daily)` = res_d$r2l,
        `Permanent outlets alone IRR [95% CI]` = res_p$irr_ci,
        `p (perm.)` = res_p$p_str,
        `R2_lik (perm.)` = res_p$r2l
      )
    }

    dplyr::bind_rows(
      fit_split(s_in,   "Mapped food-survey window (Oct 2024–Jan 2026)"),
      fit_split(s_out,  "Unmapped dates combined (pre + post)"),
      fit_split(s_pre,  "Unmapped pre-mapping dates (Aug 2023–Oct 2024)"),
      fit_split(s_post, "Unmapped post-mapping dates (Jan–Nov 2026)"),
      fit_split(sightings_campus, "Full monitoring period (all dates combined)")
    )
  }, error = function(e) {
    message("  [Stage 3] Quadrat date-split sensitivity failed: ", conditionMessage(e))
    NULL
  })
}

# ==============================================================================
# Analytic Scale Dependence (40–160 m Grains x 4 Shifted Origins), Common per-50 m
# Permanent-minus-Community Tweedie Contrast (dog_days_km), & 9-Cluster LOCO (v61)
# ==============================================================================
quadrat_scale_raw_df      <- NULL
quadrat_scale_summary_tbl <- NULL
quadrat_loco_tbl          <- NULL
fig_s16_path              <- NULL
fig_s17_path              <- NULL

if (exists("sightings_campus") && exists("food_win_start") && exists("food_win_end") &&
    isTRUE(has_footways) && exists("human_sf") && exists("feeders_daily_sf") &&
    exists("feeders_deact_sf") && isTRUE(use_local_gis)) {

  message("  [Stage 3] Running multi-grain (40–160 m) x 5x5 (25) shifted-origin Tweedie (dog_days_km) scaling & 9-cluster LOCO ...")

  s_aligned_dogs <- sightings_campus |>
    dplyr::filter(date_clean >= food_win_start, date_clean <= food_win_end, espécie == "Canis familiaris") |>
    sf::st_filter(walkway_buf20)

  bb_study <- sf::st_bbox(study_poly)
  xmin_bb  <- as.numeric(bb_study["xmin"])
  ymin_bb  <- as.numeric(bb_study["ymin"])

  study_geom_u <- sf::st_geometry(study_poly)
  wb20_geom_u  <- sf::st_geometry(walkway_buf20)

  build_scaled_quadrat_cells <- function(grain_m, shift_frac = c(0, 0),
                                         human_pts = human_sf,
                                         comm_pts  = feeders_daily_sf,
                                         return_cent = FALSE) {
    # Subtract shift_frac * grain_m from bbox origin so the shifted grid always covers study_poly completely
    g_off <- c(xmin_bb - shift_frac[1] * grain_m, ymin_bb - shift_frac[2] * grain_m)
    qg <- sf::st_make_grid(study_poly, cellsize = c(grain_m, grain_m), offset = g_off) |>
      sf::st_as_sf() |>
      sf::st_set_geometry("geometry") |>
      tibble::rowid_to_column("quad_id") |>
      dplyr::mutate(quad_id = as.character(quad_id))

    # Fast spatial pre-filter: keep only cells intersecting the 20 m survey strip before polygon clipping
    hit_wb <- lengths(sf::st_intersects(qg, wb20_geom_u)) > 0L
    qg <- qg[hit_wb, , drop = FALSE]
    if (nrow(qg) < 8L) return(NULL)
    sf::st_agr(qg) <- "constant"

    qs <- suppressWarnings(sf::st_intersection(qg, study_geom_u)) |>
      dplyr::mutate(quad_area_ha = as.numeric(sf::st_area(geometry)) / 10000) |>
      dplyr::filter(quad_area_ha > 0.05)
    if (nrow(qs) < 8L) return(NULL)
    sf::st_agr(qs) <- "constant"

    fw_buf_sf <- suppressWarnings(sf::st_intersection(sf::st_sf(geometry = wb20_geom_u), qs[, "quad_id"]))
    fw_buf_df <- fw_buf_sf |>
      dplyr::mutate(buf_ha = as.numeric(sf::st_area(sf::st_geometry(fw_buf_sf))) / 10000) |>
      sf::st_drop_geometry() |>
      dplyr::group_by(quad_id) |>
      dplyr::summarise(walkway_area_ha = sum(buf_ha, na.rm = TRUE), .groups = "drop")

    qs <- qs |>
      dplyr::left_join(fw_buf_df, by = "quad_id") |>
      dplyr::mutate(
        walkway_area_ha   = tidyr::replace_na(walkway_area_ha, 0),
        corridor_equiv_km = walkway_area_ha / 4.0
      ) |>
      dplyr::filter(walkway_area_ha > 0.05)

    if (nrow(qs) < 8L) return(NULL)

    sq_dogs <- sf::st_join(s_aligned_dogs, qs[, "quad_id"], left = FALSE) |>
      sf::st_drop_geometry() |>
      dplyr::group_by(quad_id) |>
      dplyr::summarise(
        dog_days = dplyr::n_distinct(paste(Nome_clean, date_clean)),
        .groups = "drop"
      )

    qdf <- qs |>
      dplyr::left_join(sq_dogs, by = "quad_id") |>
      dplyr::mutate(
        dog_days    = tidyr::replace_na(dog_days, 0L),
        dog_days_km = dog_days / corridor_equiv_km
      )

    cent_sf <- sf::st_centroid(sf::st_set_agr(qdf, "constant"))
    qdf$d_perm     <- as.numeric(apply(sf::st_distance(cent_sf, human_pts), 1, min)) / 50.0
    qdf$d_comm     <- as.numeric(apply(sf::st_distance(cent_sf, comm_pts),  1, min)) / 50.0
    qdf$d_inactive <- as.numeric(apply(sf::st_distance(cent_sf, feeders_deact_sf), 1, min)) / 50.0
    qdf$d_bldg     <- as.numeric(terra::extract(pred_dist_r, terra::vect(qdf), fun = mean, na.rm = TRUE, exact = FALSE)[, 2]) / 50.0
    qdf$prov_intensity_z <- as.numeric(scale(extract_im_vals(prov_intensity_im, cent_sf)))

    out_df <- sf::st_drop_geometry(qdf)
    if (isTRUE(return_cent)) return(list(df = out_df, cent = cent_sf))
    out_df
  }

  fit_perm_comm_tweedie <- function(cells_df, include_prov = FALSE) {
    empty_res <- list(
      converged = FALSE, n_cells = if (is.null(cells_df)) 0L else nrow(cells_df),
      epv = NA_real_, r2_lik_pct = NA_real_,
      perm_rr = NA_real_, perm_lo = NA_real_, perm_hi = NA_real_, perm_p = NA_real_,
      comm_rr = NA_real_, comm_lo = NA_real_, comm_hi = NA_real_, comm_p = NA_real_,
      diff_rr = NA_real_, diff_lo = NA_real_, diff_hi = NA_real_, diff_p = NA_real_
    )
    if (is.null(cells_df) || nrow(cells_df) < 10L) return(empty_res)

    fml <- if (isTRUE(include_prov)) {
      dog_days_km ~ d_perm + d_comm + d_bldg + prov_intensity_z
    } else {
      dog_days_km ~ d_perm + d_comm + d_bldg
    }

    tryCatch({
      ctrl_tw <- glmmTMB::glmmTMBControl(optCtrl = list(iter.max = 100, eval.max = 150))
      m  <- glmmTMB::glmmTMB(fml, family = glmmTMB::tweedie(link = "log"), data = cells_df, control = ctrl_tw)
      m0 <- glmmTMB::glmmTMB(dog_days_km ~ 1, family = glmmTMB::tweedie(link = "log"), data = cells_df, control = ctrl_tw)

      conv_ok <- isTRUE(m$sdr$pdHess) && isTRUE(as.integer(m$fit$convergence) == 0L)
      cf <- summary(m)$coefficients$cond
      terms <- c("d_perm", "d_comm")
      b_vec <- glmmTMB::fixef(m)$cond[terms]
      V_mat <- stats::vcov(m)$cond[terms, terms]

      if (!conv_ok || any(!is.finite(b_vec)) || any(!is.finite(V_mat))) {
        empty_res$n_cells <- nrow(cells_df)
        empty_res$epv <- nrow(cells_df) / length(glmmTMB::fixef(m)$cond)
        return(empty_res)
      }

      L <- c(1, -1)
      est_diff <- sum(L * b_vec)
      se_diff  <- sqrt(drop(t(L) %*% V_mat %*% L))
      p_diff   <- 2 * stats::pnorm(-abs(est_diff / se_diff))

      ll1 <- as.numeric(stats::logLik(m))
      ll0 <- as.numeric(stats::logLik(m0))
      r2l <- max(0, 1 - exp(-2 * (ll1 - ll0) / nrow(cells_df)))

      list(
        converged  = TRUE,
        n_cells    = nrow(cells_df),
        epv        = nrow(cells_df) / length(glmmTMB::fixef(m)$cond),
        r2_lik_pct = 100 * r2l,
        perm_rr    = exp(cf["d_perm", "Estimate"]),
        perm_lo    = exp(cf["d_perm", "Estimate"] - 1.96 * cf["d_perm", "Std. Error"]),
        perm_hi    = exp(cf["d_perm", "Estimate"] + 1.96 * cf["d_perm", "Std. Error"]),
        perm_p     = cf["d_perm", "Pr(>|z|)"],
        comm_rr    = exp(cf["d_comm", "Estimate"]),
        comm_lo    = exp(cf["d_comm", "Estimate"] - 1.96 * cf["d_comm", "Std. Error"]),
        comm_hi    = exp(cf["d_comm", "Estimate"] + 1.96 * cf["d_comm", "Std. Error"]),
        comm_p     = cf["d_comm", "Pr(>|z|)"],
        diff_rr    = exp(est_diff),
        diff_lo    = exp(est_diff - 1.96 * se_diff),
        diff_hi    = exp(est_diff + 1.96 * se_diff),
        diff_p     = p_diff
      )
    }, error = function(e) { message("    [Stage 3 Tweedie fit error] ", conditionMessage(e)); empty_res })
  }

  grains_m <- c(40, 60, 80, 100, 120, 140, 160)
  shift_steps <- c(0.0, 0.2, 0.4, 0.6, 0.8)
  origin_shifts <- list()
  for (sx in shift_steps) {
    for (sy in shift_steps) {
      lbl <- if (sx == 0 && sy == 0) "Origin (0, 0)" else sprintf("Shift (+%.1fg, +%.1fg)", sx, sy)
      origin_shifts[[lbl]] <- c(sx, sy)
    }
  }
  n_origins_total <- length(origin_shifts)

  scale_rows <- list()
  cache_80_base <- NULL
  for (g in grains_m) {
    t_g0 <- proc.time()[["elapsed"]]
    g_conv <- 0L
    g_ncells <- NA_integer_
    for (sh_nm in names(origin_shifts)) {
      sh_vec <- origin_shifts[[sh_nm]]
      if (g == 80 && sh_nm == "Origin (0, 0)") {
        res_80 <- build_scaled_quadrat_cells(grain_m = g, shift_frac = sh_vec, return_cent = TRUE)
        cache_80_base <- res_80
        cdf <- if (is.null(res_80)) NULL else res_80$df
      } else {
        cdf <- build_scaled_quadrat_cells(grain_m = g, shift_frac = sh_vec)
      }
      fit <- fit_perm_comm_tweedie(cdf, include_prov = FALSE)
      if (isTRUE(fit$converged)) g_conv <- g_conv + 1L
      if (sh_nm == "Origin (0, 0)") g_ncells <- fit$n_cells
      scale_rows[[length(scale_rows) + 1L]] <- tibble::tibble(
        grain_m    = g,
        origin_lbl = sh_nm,
        shift_x    = sh_vec[1],
        shift_y    = sh_vec[2],
        is_base    = (sh_nm == "Origin (0, 0)"),
        model_spec = "Main (no prov. KDE)",
        converged  = fit$converged,
        n_cells    = fit$n_cells,
        epv        = round(fit$epv, 2),
        epv_low    = !is.na(fit$epv) & fit$epv < 5.0,
        r2_lik_pct = fit$r2_lik_pct,
        perm_rr    = fit$perm_rr, perm_lo = fit$perm_lo, perm_hi = fit$perm_hi, perm_p = fit$perm_p,
        comm_rr    = fit$comm_rr, comm_lo = fit$comm_lo, comm_hi = fit$comm_hi, comm_p = fit$comm_p,
        diff_rr    = fit$diff_rr, diff_lo = fit$diff_lo, diff_hi = fit$diff_hi, diff_p = fit$diff_p
      )
    }
    message(sprintf("    Grain %3d m: base n = %d cells | %d/%d origins converged (%.1fs)", g, g_ncells, g_conv, n_origins_total, proc.time()[["elapsed"]] - t_g0))
  }

  # Sensitivity check at primary 80 m (0, 0) adding prov_intensity_z (reusing cached 80 m grid)
  cdf_80_base <- if (!is.null(cache_80_base)) cache_80_base$df else build_scaled_quadrat_cells(grain_m = 80, shift_frac = c(0, 0))
  fit_80_prov <- fit_perm_comm_tweedie(cdf_80_base, include_prov = TRUE)
  scale_rows[[length(scale_rows) + 1L]] <- tibble::tibble(
    grain_m    = 80,
    origin_lbl = "Origin (0, 0)",
    shift_x    = 0.0,
    shift_y    = 0.0,
    is_base    = TRUE,
    model_spec = "Sensitivity (+ prov. KDE)",
    converged  = fit_80_prov$converged,
    n_cells    = fit_80_prov$n_cells,
    epv        = round(fit_80_prov$epv, 2),
    epv_low    = !is.na(fit_80_prov$epv) & fit_80_prov$epv < 5.0,
    r2_lik_pct = fit_80_prov$r2_lik_pct,
    perm_rr    = fit_80_prov$perm_rr, perm_lo = fit_80_prov$perm_lo, perm_hi = fit_80_prov$perm_hi, perm_p = fit_80_prov$perm_p,
    comm_rr    = fit_80_prov$comm_rr, comm_lo = fit_80_prov$comm_lo, comm_hi = fit_80_prov$comm_hi, comm_p = fit_80_prov$comm_p,
    diff_rr    = fit_80_prov$diff_rr, diff_lo = fit_80_prov$diff_lo, diff_hi = fit_80_prov$diff_hi, diff_p = fit_80_prov$diff_p
  )

  quadrat_scale_raw_df <- dplyr::bind_rows(scale_rows)

  # Grain-level low-EPV flag: TRUE if any of the 25 origins at a grain has EPV < 5
  grain_epv_tbl <- quadrat_scale_raw_df |>
    dplyr::filter(model_spec == "Main (no prov. KDE)") |>
    dplyr::group_by(grain_m) |>
    dplyr::summarise(grain_epv_low = any(epv_low, na.rm = TRUE), .groups = "drop")

  quadrat_scale_raw_df <- quadrat_scale_raw_df |>
    dplyr::left_join(grain_epv_tbl, by = "grain_m") |>
    dplyr::mutate(grain_epv_low = ifelse(model_spec == "Main (no prov. KDE)", grain_epv_low, epv_low))

  tryCatch(
    readr::write_csv(quadrat_scale_raw_df, file.path("out_csv", "quadrat_scale_dependence_v61.csv")),
    error = function(e) NULL
  )

  fmt_rr_ci <- function(est, lo, hi) {
    ifelse(is.na(est), "Failed", sprintf("%.3f [%.3f, %.3f]", est, lo, hi))
  }
  fmt_p_vec <- function(pv) {
    ifelse(is.na(pv), "NA", ifelse(pv < 0.001, "<0.001", sprintf("%.3f", pv)))
  }

  # Compact summary table: base (0,0) estimate + Valid (of 25) + 25-origin range across grains + 80 m prov_intensity_z sensitivity
  base_rows <- quadrat_scale_raw_df |> dplyr::filter(is_base, model_spec == "Main (no prov. KDE)")
  conv_main <- quadrat_scale_raw_df |>
    dplyr::filter(model_spec == "Main (no prov. KDE)", converged == TRUE, is.finite(diff_rr))
  shift_rng <- if (nrow(conv_main) > 0L) {
    conv_main |>
      dplyr::group_by(grain_m) |>
      dplyr::summarise(
        n_conv = dplyr::n(),
        diff_rng = sprintf("%.3f–%.3f", min(diff_rr), max(diff_rr)),
        r2_rng   = if (any(is.finite(r2_lik_pct))) sprintf("%.1f–%.1f%%", min(r2_lik_pct, na.rm = TRUE), max(r2_lik_pct, na.rm = TRUE)) else NA_character_,
        .groups = "drop"
      )
  } else {
    tibble::tibble(grain_m = numeric(0), n_conv = integer(0), diff_rng = character(0), r2_rng = character(0))
  }

  main_summary <- base_rows |>
    dplyr::left_join(shift_rng, by = "grain_m") |>
    dplyr::mutate(n_conv = ifelse(is.na(n_conv), 0L, n_conv)) |>
    dplyr::transmute(
      `Grain (m)` = paste0(grain_m, ifelse(grain_epv_low, " m*", " m")),
      `Cells (EPV)` = sprintf("%d (%.1f)", n_cells, epv),
      `Valid (of 25)` = sprintf("%d / %d", n_conv, n_origins_total),
      `Permanent RR / 50 m [95% CI]` = fmt_rr_ci(perm_rr, perm_lo, perm_hi),
      `Community RR / 50 m [95% CI]` = fmt_rr_ci(comm_rr, comm_lo, comm_hi),
      `Perm / Comm Ratio [95% CI]`   = fmt_rr_ci(diff_rr, diff_lo, diff_hi),
      `p (diff)` = fmt_p_vec(diff_p),
      `25-origin Ratio range` = ifelse(is.na(diff_rng), "NA", diff_rng),
      `R2_lik (%) [25-origin range]` = ifelse(is.na(r2_lik_pct), "NA", sprintf("%.1f%% [%s]", r2_lik_pct, r2_rng))
    )

  prov_row <- quadrat_scale_raw_df |>
    dplyr::filter(model_spec == "Sensitivity (+ prov. KDE)") |>
    dplyr::transmute(
      `Grain (m)` = "80 m (+ prov. KDE)",
      `Cells (EPV)` = sprintf("%d (%.1f)", n_cells, epv),
      `Valid (of 25)` = "—",
      `Permanent RR / 50 m [95% CI]` = fmt_rr_ci(perm_rr, perm_lo, perm_hi),
      `Community RR / 50 m [95% CI]` = fmt_rr_ci(comm_rr, comm_lo, comm_hi),
      `Perm / Comm Ratio [95% CI]`   = fmt_rr_ci(diff_rr, diff_lo, diff_hi),
      `p (diff)` = fmt_p_vec(diff_p),
      `25-origin Ratio range` = "—",
      `R2_lik (%) [25-origin range]` = ifelse(is.na(r2_lik_pct), "NA", sprintf("%.1f%%", r2_lik_pct))
    )

  quadrat_scale_summary_tbl <- dplyr::bind_rows(main_summary, prov_row)

  # ----------------------------------------------------------------------------
  # Leave-One-Cluster-Out (LOCO) over the 9 daily-source clusters at 10 m (Table S9)
  # ----------------------------------------------------------------------------
  daily_tagged_sf <- dplyr::bind_rows(
    sf::st_sf(src_type = "permanent", geometry = sf::st_geometry(human_sf)),
    sf::st_sf(src_type = "community", geometry = sf::st_geometry(feeders_daily_sf))
  )
  dmat_daily <- as.matrix(sf::st_distance(daily_tagged_sf))
  storage.mode(dmat_daily) <- "numeric"
  hc_daily <- stats::hclust(stats::as.dist(dmat_daily), method = "single")
  daily_tagged_sf$cluster_10m <- stats::cutree(hc_daily, h = 10)

  loco_rows <- list()
  for (cid in sort(unique(daily_tagged_sf$cluster_10m))) {
    dropped <- daily_tagged_sf |> dplyr::filter(cluster_10m == cid)
    kept    <- daily_tagged_sf |> dplyr::filter(cluster_10m != cid)
    h_keep  <- kept |> dplyr::filter(src_type == "permanent")
    c_keep  <- kept |> dplyr::filter(src_type == "community")
    if (nrow(h_keep) < 1L || nrow(c_keep) < 1L) next

    if (!is.null(cache_80_base)) {
      cdf_loco <- cache_80_base$df
      cdf_loco$d_perm <- as.numeric(apply(sf::st_distance(cache_80_base$cent, h_keep), 1, min)) / 50.0
      cdf_loco$d_comm <- as.numeric(apply(sf::st_distance(cache_80_base$cent, c_keep), 1, min)) / 50.0
    } else {
      cdf_loco <- build_scaled_quadrat_cells(grain_m = 80, shift_frac = c(0, 0),
                                             human_pts = h_keep, comm_pts = c_keep)
    }
    fit_loco <- fit_perm_comm_tweedie(cdf_loco, include_prov = FALSE)
    loco_rows[[length(loco_rows) + 1L]] <- tibble::tibble(
      `Dropped cluster (10 m)` = sprintf("Cluster %d", cid),
      `Dropped sources` = sprintf("%d perm., %d comm.", sum(dropped$src_type == "permanent"), sum(dropped$src_type == "community")),
      `Permanent RR / 50 m [95% CI]` = fmt_rr_ci(fit_loco$perm_rr, fit_loco$perm_lo, fit_loco$perm_hi),
      `Community RR / 50 m [95% CI]` = fmt_rr_ci(fit_loco$comm_rr, fit_loco$comm_lo, fit_loco$comm_hi),
      `Perm / Comm Ratio [95% CI]`   = fmt_rr_ci(fit_loco$diff_rr, fit_loco$diff_lo, fit_loco$diff_hi),
      `p (diff)` = fmt_p_vec(fit_loco$diff_p),
      `R2_lik (%)` = ifelse(is.na(fit_loco$r2_lik_pct), NA_real_, round(fit_loco$r2_lik_pct, 1))
    )
  }
  quadrat_loco_tbl <- dplyr::bind_rows(loco_rows)
  tryCatch(
    readr::write_csv(quadrat_loco_tbl, file.path("out_csv", "quadrat_loco_9clusters_v61.csv")),
    error = function(e) NULL
  )

  # ----------------------------------------------------------------------------
  # Figure S16: Multi-Grain & 5x5 Shifted-Origin Forest Plot (Permanent, Community, Ratio)
  # ----------------------------------------------------------------------------
  tryCatch({
    plot_df <- quadrat_scale_raw_df |>
      dplyr::filter(model_spec == "Main (no prov. KDE)", converged)

    if (nrow(plot_df) > 0L) {
      forest_long <- dplyr::bind_rows(
        plot_df |> dplyr::transmute(grain_m, origin_lbl, is_base, grain_epv_low, Term = "Permanent outlets (per 50 m)", est = perm_rr, lo = perm_lo, hi = perm_hi),
        plot_df |> dplyr::transmute(grain_m, origin_lbl, is_base, grain_epv_low, Term = "Daily community stations (per 50 m)", est = comm_rr, lo = comm_lo, hi = comm_hi),
        plot_df |> dplyr::transmute(grain_m, origin_lbl, is_base, grain_epv_low, Term = "Permanent / Community ratio", est = diff_rr, lo = diff_lo, hi = diff_hi)
      ) |>
        dplyr::mutate(
          Term = factor(Term, levels = c(
            "Permanent outlets (per 50 m)",
            "Daily community stations (per 50 m)",
            "Permanent / Community ratio"
          )),
          grain_fac = factor(paste0(grain_m, " m"), levels = rev(paste0(grains_m, " m"))),
          y_num = as.numeric(grain_fac)
        )

      forest_rng <- forest_long |>
        dplyr::group_by(Term, grain_m, y_num) |>
        dplyr::summarise(
          est_min = min(est, na.rm = TRUE),
          est_max = max(est, na.rm = TRUE),
          .groups = "drop"
        )

      term_cols <- c(
        "Permanent outlets (per 50 m)"        = "#0072B2",
        "Daily community stations (per 50 m)" = "#D55E00",
        "Permanent / Community ratio"         = "#1B4332"
      )

      p_s16 <- ggplot2::ggplot(forest_long, ggplot2::aes(x = est, y = y_num, color = Term)) +
        ggplot2::geom_vline(xintercept = 1.0, linetype = "dashed", color = "grey45", linewidth = 0.5) +
        ggplot2::geom_segment(
          data = forest_rng,
          ggplot2::aes(x = est_min, xend = est_max, y = y_num, yend = y_num, color = Term),
          linewidth = 3.2, alpha = 0.18, lineend = "round", inherit.aes = FALSE
        ) +
        ggplot2::geom_point(
          data = dplyr::filter(forest_long, !is_base),
          position = ggplot2::position_jitter(width = 0, height = 0.22, seed = 42),
          shape = 21, fill = "white", size = 1.45, stroke = 0.55, alpha = 0.72
        ) +
        ggplot2::geom_errorbar(
          data = dplyr::filter(forest_long, is_base),
          ggplot2::aes(xmin = lo, xmax = hi),
          width = 0, orientation = "y", linewidth = 0.85
        ) +
        ggplot2::geom_point(
          data = dplyr::filter(forest_long, is_base),
          size = 2.6
        ) +
        ggplot2::facet_wrap(~ Term, scales = "free_x", ncol = 3) +
        ggplot2::scale_x_log10() +
        ggplot2::scale_y_continuous(
          breaks = seq_along(grains_m),
          labels = rev(paste0(grains_m, " m"))
        ) +
        ggplot2::scale_color_manual(values = term_cols, guide = "none") +
        ggplot2::labs(
          x = "Rate ratio per 50 m farther / ratio of rate ratios (log scale; 95% CI)",
          y = "Quadrat grid grain",
          title = "Analytic scale dependence: permanent vs. community food slopes across grains and 5 x 5 shifted origins",
          subtitle = "Filled points with 95% CI = base origin (0, 0); open points = 24 systematic shifted origins (0, 0.2g, 0.4g, 0.6g, 0.8g lattice); shaded bar = 25-origin range."
        ) +
        ggplot2::theme_bw(base_size = 10) +
        ggplot2::theme(
          strip.background = ggplot2::element_rect(fill = "#F0F4F3", color = "grey75"),
          strip.text = ggplot2::element_text(face = "bold", size = 9.5),
          panel.grid.minor = ggplot2::element_blank(),
          plot.title = ggplot2::element_text(face = "bold", size = 11),
          plot.subtitle = ggplot2::element_text(size = 8.4, color = "grey30")
        )

      fig_s16_path <- file.path(fig_dir, "Figure_S16_quadrat_scale_forest.png")
      ggplot2::ggsave(fig_s16_path, p_s16, width = 11.4, height = 5.4, dpi = 300, bg = "white")

      # ------------------------------------------------------------------------
      # Figure S17: Scale (x) vs. Effect Size & Variation Explained (y)
      #             Scatter (5x5 = 25 shifted origins) + Smoothed Line with Variation Interval
      # ------------------------------------------------------------------------
      eff_long <- dplyr::bind_rows(
        plot_df |> dplyr::transmute(grain_m, origin_lbl, grain_epv_low, Series = "Permanent outlets (per 50 m)", val = perm_rr),
        plot_df |> dplyr::transmute(grain_m, origin_lbl, grain_epv_low, Series = "Daily community stations (per 50 m)", val = comm_rr),
        plot_df |> dplyr::transmute(grain_m, origin_lbl, grain_epv_low, Series = "Permanent / Community ratio", val = diff_rr)
      ) |>
        dplyr::mutate(Series = factor(Series, levels = c(
          "Permanent outlets (per 50 m)",
          "Daily community stations (per 50 m)",
          "Permanent / Community ratio"
        )))

      eff_well  <- dplyr::filter(eff_long, !grain_epv_low)
      eff_low   <- dplyr::filter(eff_long,  grain_epv_low)
      r2_well   <- dplyr::filter(plot_df,  !grain_epv_low)
      r2_low    <- dplyr::filter(plot_df,   grain_epv_low)

      low_epv_grains <- plot_df |> dplyr::filter(grain_epv_low) |> dplyr::pull(grain_m)
      xmin_shade <- if (length(low_epv_grains) > 0L) min(low_epv_grains) - 10 else NA_real_

      p_s17a <- ggplot2::ggplot(eff_long, ggplot2::aes(x = grain_m, y = val, color = Series, fill = Series)) +
        { if (!is.na(xmin_shade)) ggplot2::annotate("rect", xmin = xmin_shade, xmax = max(grains_m) + 6, ymin = -Inf, ymax = Inf, fill = "grey90", alpha = 0.55) } +
        ggplot2::geom_hline(yintercept = 1.0, linetype = "dashed", color = "grey45", linewidth = 0.5) +
        ggplot2::geom_vline(xintercept = 80, linetype = "dotted", color = "grey40", linewidth = 0.5) +
        { if (nrow(eff_well) >= 4L) ggplot2::geom_smooth(data = eff_well, method = "loess", span = 0.9, se = TRUE, alpha = 0.16, linewidth = 0.95) } +
        { if (nrow(eff_well) > 0L) ggplot2::geom_point(data = eff_well, position = ggplot2::position_jitter(width = 2.2, height = 0, seed = 42), shape = 16, size = 1.5, alpha = 0.55) } +
        { if (nrow(eff_low) > 0L) ggplot2::geom_point(data = eff_low, position = ggplot2::position_jitter(width = 2.2, height = 0, seed = 42), shape = 21, fill = "white", stroke = 0.65, size = 1.5, alpha = 0.72, show.legend = FALSE) } +
        ggplot2::scale_x_continuous(breaks = grains_m) +
        ggplot2::scale_color_manual(values = term_cols) +
        ggplot2::scale_fill_manual(values = term_cols) +
        ggplot2::labs(
          x = "Spatial grain (m)",
          y = "Effect size (rate ratio per 50 m / contrast ratio)",
          title = "(A) Effect size across spatial grains",
          color = NULL, fill = NULL
        ) +
        ggplot2::theme_bw(base_size = 10) +
        ggplot2::theme(
          legend.position = "bottom",
          legend.text = ggplot2::element_text(size = 8.2),
          panel.grid.minor = ggplot2::element_blank(),
          plot.title = ggplot2::element_text(face = "bold", size = 10.5)
        )

      p_s17b <- ggplot2::ggplot(plot_df, ggplot2::aes(x = grain_m, y = r2_lik_pct)) +
        { if (!is.na(xmin_shade)) ggplot2::annotate("rect", xmin = xmin_shade, xmax = max(grains_m) + 6, ymin = -Inf, ymax = Inf, fill = "grey90", alpha = 0.55) } +
        ggplot2::geom_vline(xintercept = 80, linetype = "dotted", color = "grey40", linewidth = 0.5) +
        { if (nrow(r2_well) >= 4L) ggplot2::geom_smooth(data = r2_well, method = "loess", span = 0.9, se = TRUE, color = "#1B4332", fill = "#1B4332", alpha = 0.18, linewidth = 0.95) } +
        { if (nrow(r2_well) > 0L) ggplot2::geom_point(data = r2_well, position = ggplot2::position_jitter(width = 2.2, height = 0, seed = 42), shape = 16, color = "#1B4332", size = 1.6, alpha = 0.55) } +
        { if (nrow(r2_low) > 0L) ggplot2::geom_point(data = r2_low, position = ggplot2::position_jitter(width = 2.2, height = 0, seed = 42), shape = 21, color = "#1B4332", fill = "white", stroke = 0.65, size = 1.6, alpha = 0.72) } +
        ggplot2::scale_x_continuous(breaks = grains_m) +
        ggplot2::labs(
          x = "Spatial grain (m)",
          y = expression("Variation explained (" * R[lik]^2 * ", %)"),
          title = "(B) Variation explained across spatial grains"
        ) +
        ggplot2::theme_bw(base_size = 10) +
        ggplot2::theme(
          panel.grid.minor = ggplot2::element_blank(),
          plot.title = ggplot2::element_text(face = "bold", size = 10.5)
        )

      p_s17 <- patchwork::wrap_plots(p_s17a, p_s17b, ncol = 2) +
        patchwork::plot_annotation(
          title = "Quadrat-scale effect size and variation explained as a function of spatial grain",
          subtitle = "Filled points = well-powered grains (all 25 origins EPV >= 5); open points in shaded region = low-EPV coarse grains (min EPV < 5).\nLOESS smooths and 95% variation intervals are fit strictly to EPV >= 5 grains; dotted vertical line = primary 80 m grain.",
          theme = ggplot2::theme(
            plot.title = ggplot2::element_text(face = "bold", size = 11.5),
            plot.subtitle = ggplot2::element_text(size = 8.4, color = "grey30")
          )
        )

      fig_s17_path <- file.path(fig_dir, "Figure_S17_quadrat_scale_curves.png")
      ggplot2::ggsave(fig_s17_path, p_s17, width = 11.4, height = 5.3, dpi = 300, bg = "white")
    }
  }, error = function(e) {
    message("  [Stage 3] Scale-dependence plots (Fig. S16/S17) failed: ", conditionMessage(e))
  })
}

.stage_new_objs <- unique(c(
  .stage_new_objs,
  "quadrat_fit_tbl", "quadrat_diag_tbl", "quadrat_slope_contrasts_tbl", "quadrat_date_split_tbl",
  "quadrat_scale_raw_df", "quadrat_scale_summary_tbl", "quadrat_loco_tbl",
  "fig_s16_path", "fig_s17_path"
))
save_stage_outputs("03_quadrat_models", .stage_new_objs)
