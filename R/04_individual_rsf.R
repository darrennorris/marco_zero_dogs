# ==============================================================================
# 04_individual_rsf.R — Individual 95%/50% MCP Space Use, Quadrat Mobility & Corridor RSFs
# ==============================================================================

source("R/00_helpers.R")
load_stage_rds("01_data_and_spatial")
load_stage_rds("03_quadrat_models")

.stage_pre_objs <- ls(all.names = FALSE)

.stage_log <- capture.output({
# --- Chunk: individual-space-use ---
dogs_sf <- sightings_campus |> filter(espécie == "Canis familiaris")
dogs_sf$dist_daily_food_m   <- apply(st_distance(dogs_sf, daily_food_sf), 1, min) |> as.numeric()
dogs_sf$dist_human_food_m   <- apply(st_distance(dogs_sf, human_sf), 1, min) |> as.numeric()
dogs_sf$dist_daily_feeder_m <- apply(st_distance(dogs_sf, feeders_daily_sf), 1, min) |> as.numeric()
dogs_sf$dist_interm_m     <- apply(st_distance(dogs_sf, feeders_interm_sf), 1, min) |> as.numeric()
dogs_sf$dist_deact_m      <- apply(st_distance(dogs_sf, feeders_deact_sf), 1, min) |> as.numeric()
dogs_sf$prov_intensity_kde      <- extract_im_vals(prov_intensity_im, dogs_sf)
dogs_sf$comm_prov_intensity_kde <- extract_im_vals(comm_prov_intensity_im, dogs_sf)
dogs_sf$active_station_dens_kde <- extract_im_vals(active_station_dens_im, dogs_sf)
dogs_sf$comm_station_dens_kde   <- extract_im_vals(comm_station_dens_im, dogs_sf)
dogs_sf$dist_buildings_m  <- if (use_local_gis) terra::extract(pred_dist_r, terra::vect(dogs_sf))[, 2] else NA_real_
dogs_sf$dist_footway_m    <- if (has_footways) apply(st_distance(dogs_sf, footways_lines), 1, min) |> as.numeric() else NA_real_

dogs_coords <- dogs_sf |>
  mutate(utm_x = st_coordinates(geometry)[, 1], utm_y = st_coordinates(geometry)[, 2]) |>
  st_drop_geometry()

build_mcp_dataset <- function(coords_df, min_obs = 5) {
  elig <- coords_df |>
    group_by(Nome_clean) |>
    summarise(
      n_obs = n(),
      n_uniq = n_distinct(paste(y_latitude, x_longitude)),
      first_seen = min(date_clean, na.rm = TRUE),
      last_seen  = max(date_clean, na.rm = TRUE),
      tenure_days = as.numeric(difftime(last_seen, first_seen, units = "days")),
      sex_reg = { tb <- table(sex, useNA = "no"); if (length(tb) == 0) NA_character_ else names(which.max(tb)) },
      .groups = "drop"
    ) |>
    filter(n_obs >= min_obs, n_uniq >= min_obs)

  mcp_rows <- lapply(elig$Nome_clean, function(id_name) {
    d <- coords_df |> filter(Nome_clean == id_name)
    cx0 <- mean(d$utm_x); cy0 <- mean(d$utm_y)
    ord <- order(sqrt((d$utm_x - cx0)^2 + (d$utm_y - cy0)^2))
    k95 <- max(3L, ceiling(nrow(d) * 0.95))
    k50 <- max(3L, ceiling(nrow(d) * 0.50))
    poly95 <- st_convex_hull(st_multipoint(as.matrix(d[ord[seq_len(k95)], c("utm_x", "utm_y")]))) |> st_sfc(crs = target_crs)
    poly50 <- st_convex_hull(st_multipoint(as.matrix(d[ord[seq_len(k50)], c("utm_x", "utm_y")]))) |> st_sfc(crs = target_crs)
    cent_pt <- st_sfc(st_point(c(cx0, cy0)), crs = target_crs)
    cent_in_win <- length(st_intersects(cent_pt, study_poly)[[1]]) > 0
    # Use inside-window spatial medoid for RDH extraction
    med_xy <- compute_medoid_xy(d$utm_x, d$utm_y)
    med_pt <- st_sfc(st_point(c(med_xy["x"], med_xy["y"])), crs = target_crs)

    poly95_clip <- suppressWarnings(st_intersection(poly95, st_geometry(study_poly)))
    if (length(poly95_clip) == 0 || as.numeric(st_area(poly95_clip)) <= 0) poly95_clip <- poly95
    poly50_clip <- suppressWarnings(st_intersection(poly50, st_geometry(study_poly)))
    if (length(poly50_clip) == 0 || as.numeric(st_area(poly50_clip)) <= 0) poly50_clip <- poly50
    cent_prov_intensity <- extract_im_vals(prov_intensity_im, st_as_sf(med_pt))

    d_cent_food <- as.numeric(st_distance(med_pt, all_active_food_sf))
    k3_idx <- order(d_cent_food)[seq_len(min(3L, length(d_cent_food)))]
    dmat_k3 <- as.matrix(st_distance(all_active_food_sf[k3_idx, ]))
    diag(dmat_k3) <- NA
    food_disp_k3_m <- mean(apply(dmat_k3, 1, min, na.rm = TRUE))

    mcp95_unclipped_ha_val <- as.numeric(st_area(poly95)) / 10000
    mcp95_clipped_ha_val   <- as.numeric(st_area(poly95_clip)) / 10000
    tibble(
      Nome_clean = id_name,
      mcp95_ha = mcp95_clipped_ha_val,
      mcp95_unclipped_ha = mcp95_unclipped_ha_val,
      is_boundary_clipped = mcp95_clipped_ha_val < (mcp95_unclipped_ha_val * 0.9999),
      mcp50_ha = as.numeric(st_area(poly50_clip)) / 10000,
      is_full_mcp = nrow(d) <= 19,
      cent_in_win = cent_in_win,
      medoid_x = as.numeric(med_xy["x"]),
      medoid_y = as.numeric(med_xy["y"]),
      cent_prov_intensity = as.numeric(cent_prov_intensity),
      food_disp_k3_m = as.numeric(food_disp_k3_m),
      geom95 = poly95
    )
  })
  list(elig = elig, mcp = bind_rows(mcp_rows))
}

mcp_full_obj <- build_mcp_dataset(dogs_coords, min_obs = 5)
mcp_tbl <- mcp_full_obj$mcp

hr_n5 <- mcp_full_obj$elig |>
  left_join(mcp_tbl |> dplyr::select(-geom95), by = "Nome_clean") |>
  left_join(dog_quad_spread, by = "Nome_clean") |>
  left_join(animais |> filter(espécie == "Canis familiaris") |> dplyr::select(Nome_clean, sex_cat, peso_kg, age_class, sterilized_known), by = "Nome_clean") |>
  filter(mcp95_ha > 0) |>
  mutate(
    sex_final = factor(coalesce(sex_cat, sex_reg), levels = c("Female", "Male")),
    log_mcp95 = log(mcp95_ha),
    log_mcp50 = log(pmax(mcp50_ha, 1e-4)),
    log_nobs  = log(n_obs),
    peso_z    = as.numeric(scale(peso_kg)),
    cent_prov_intensity_z = as.numeric(scale(cent_prov_intensity)),
    food_disp_k3_z  = as.numeric(scale(food_disp_k3_m)),
    age_class = droplevels(age_class)
  )

hr_n10 <- hr_n5 |> filter(n_obs >= 10) |>
  mutate(
    age_class = droplevels(age_class),
    peso_z = as.numeric(scale(peso_kg)),
    cent_prov_intensity_z = as.numeric(scale(cent_prov_intensity)),
    food_disp_k3_z  = as.numeric(scale(food_disp_k3_m))
  )

if (length(uncat_dogs) > 0) {
  cat("Uncataloged dog ID(s) inside-window & >=5-sighting eligibility check:\n")
  print(tibble(
    Nome_clean = uncat_dogs,
    in_window_n = vapply(uncat_dogs, function(nm) sum(dogs_sf$Nome_clean == nm), integer(1)),
    in_hr_n5    = uncat_dogs %in% hr_n5$Nome_clean
  ))
}
cat(sprintf(
  "Campus non-juvenile >=5 sightings subset (n = %d: %d M, %d F; %d/%d centroids inside non-convex window; mass %.1f-%.1f kg, median %.1f kg; age classes: %s)\n",
  nrow(hr_n5), sum(hr_n5$sex_final == "Male", na.rm = TRUE), sum(hr_n5$sex_final == "Female", na.rm = TRUE),
  sum(hr_n5$cent_in_win), nrow(hr_n5),
  min(hr_n5$peso_kg, na.rm = TRUE), max(hr_n5$peso_kg, na.rm = TRUE), median(hr_n5$peso_kg, na.rm = TRUE),
  paste(names(table(hr_n5$age_class)), as.integer(table(hr_n5$age_class)), sep = "=", collapse = ", ")
))
cat(sprintf(
  "Campus non-juvenile >=10 sightings subset (n = %d: %d M, %d F; %d/%d centroids inside non-convex window; mass %.1f-%.1f kg, median %.1f kg; age classes: %s)\n",
  nrow(hr_n10), sum(hr_n10$sex_final == "Male", na.rm = TRUE), sum(hr_n10$sex_final == "Female", na.rm = TRUE),
  sum(hr_n10$cent_in_win), nrow(hr_n10),
  min(hr_n10$peso_kg, na.rm = TRUE), max(hr_n10$peso_kg, na.rm = TRUE), median(hr_n10$peso_kg, na.rm = TRUE),
  paste(names(table(hr_n10$age_class)), as.integer(table(hr_n10$age_class)), sep = "=", collapse = ", ")
))

# 6.1 Exogenous Joint RDH (medoid provisioning intensity & k=3 patch dispersion) + Survey-Window Space-Use Sensitivity
lm_rdh_n10 <- lm(log_mcp95 ~ sex_final + peso_z + log_nobs + cent_prov_intensity_z + food_disp_k3_z, data = hr_n10)
lm_rdh_n5  <- lm(log_mcp95 ~ sex_final + peso_z + log_nobs + cent_prov_intensity_z + food_disp_k3_z, data = hr_n5)
cat('RDH n>=10 Shapiro-Wilk p =', signif(shapiro.test(residuals(lm_rdh_n10))$p.value, 3), '| max Cook D =', round(max(cooks.distance(lm_rdh_n10)), 3), '\n')
cat('RDH n>=5  Shapiro-Wilk p =', signif(shapiro.test(residuals(lm_rdh_n5))$p.value, 3), '| max Cook D =', round(max(cooks.distance(lm_rdh_n5)), 3), '\n')

# Temporally matched Survey-Window individual space-use sensitivity (dogs with >=5 sightings inside Oct 2024 - Jan 2026)
dogs_coords_survey <- dogs_coords |> filter(date_clean >= food_win_start, date_clean <= food_win_end)
mcp_surv_obj <- build_mcp_dataset(dogs_coords_survey, min_obs = 5)
hr_survey_n5 <- mcp_surv_obj$elig |>
  left_join(mcp_surv_obj$mcp |> dplyr::select(-geom95), by = "Nome_clean") |>
  left_join(animais |> filter(espécie == "Canis familiaris") |> dplyr::select(Nome_clean, sex_cat, peso_kg, age_class), by = "Nome_clean") |>
  filter(mcp95_ha > 0) |>
  mutate(
    sex_final = factor(coalesce(sex_cat, sex_reg), levels = c("Female", "Male")),
    log_mcp95 = log(mcp95_ha),
    log_nobs  = log(n_obs),
    peso_z    = as.numeric(scale(peso_kg)),
    cent_prov_intensity_z = as.numeric(scale(cent_prov_intensity)),
    food_disp_k3_z  = as.numeric(scale(food_disp_k3_m))
  )
lm_rdh_survey_n5 <- lm(log_mcp95 ~ sex_final + peso_z + log_nobs + cent_prov_intensity_z + food_disp_k3_z, data = hr_survey_n5)
cat(sprintf(
  "Survey-window >=5 sightings subset (n = %d: %d M, %d F) | Shapiro-Wilk p = %s | max Cook D = %.3f\n",
  nrow(hr_survey_n5), sum(hr_survey_n5$sex_final == "Male", na.rm = TRUE), sum(hr_survey_n5$sex_final == "Female", na.rm = TRUE),
  signif(shapiro.test(residuals(lm_rdh_survey_n5))$p.value, 3), max(cooks.distance(lm_rdh_survey_n5))
))
# Leave-one-out check for highest Cook's D dog in lm_rdh_survey_n5 & Gamma-log GLM check for primary >=10 MCP
cd_surv <- cooks.distance(lm_rdh_survey_n5)
idx_max_cd <- which.max(cd_surv)
lm_rdh_survey_n5_loo <- lm(log_mcp95 ~ sex_final + peso_z + log_nobs + cent_prov_intensity_z + food_disp_k3_z, data = hr_survey_n5[-idx_max_cd, ])
cat(sprintf(
  "LOO check excluding max Cook's D dog (%s, D = %.3f; n = %d): Shapiro-Wilk p = %s | max Cook D = %.3f\n",
  hr_survey_n5$Nome_clean[idx_max_cd], cd_surv[idx_max_cd], nrow(hr_survey_n5) - 1L,
  signif(shapiro.test(residuals(lm_rdh_survey_n5_loo))$p.value, 3), max(cooks.distance(lm_rdh_survey_n5_loo))
))
print(broom::tidy(lm_rdh_survey_n5_loo, conf.int = TRUE))
glm_gamma_n10 <- tryCatch(glm(mcp95_ha ~ sex_final + peso_z + log_nobs, family = Gamma(link = "log"), data = hr_n10), error = function(e) NULL)
glm_gamma_rdh_n10 <- tryCatch(glm(mcp95_ha ~ sex_final + peso_z + log_nobs + cent_prov_intensity_z + food_disp_k3_z, family = Gamma(link = "log"), data = hr_n10), error = function(e) NULL)
gamma_mcp_tbl <- NULL
if (!is.null(glm_gamma_n10) && !is.null(glm_gamma_rdh_n10)) {
  gamma_mcp_tbl <- bind_rows(
    broom::tidy(glm_gamma_n10, conf.int = TRUE) |> mutate(Model = "Gamma(log) Base >=10 (n = 24)"),
    broom::tidy(glm_gamma_rdh_n10, conf.int = TRUE) |> mutate(Model = "Gamma(log) + Exploratory RDH >=10 (n = 24)")
  ) |>
    filter(term != "(Intercept)") |>
    transmute(
      Model,
      Term = term,
      Estimate = round(estimate, 3),
      CI_95 = sprintf("[%.3f, %.3f]", conf.low, conf.high),
      p = round(p.value, 3)
    )
  cat("Gamma(log) GLM robustness check on primary >=10 MCP (addresses Shapiro-Wilk p = 0.031 in base OLS):\n")
  print(gamma_mcp_tbl)
}

modelsummary(
  list(
    "Objective 1 + RDH (Full, n >= 10)" = lm_rdh_n10,
    "Objective 1 + RDH (Full, n >= 5)"  = lm_rdh_n5,
    "Objective 1 + RDH (Survey, n >= 5)" = lm_rdh_survey_n5
  ),
  estimate = "{estimate} [{conf.low}, {conf.high}]",
  statistic = "p.value",
  stars = TRUE,
  title = "Exogenous Joint RDH (medoid provisioning intensity & k=3 nearest-patch dispersion) and Objective 1 OLS regressions on clipped 95% MCP"
)

# 6.2 Threshold sweep for Objective 2 (clipped 95% MCP) across >=5, >=10, >=15, >=20
sweep_tbl <- map_dfr(c(5, 10, 15, 20), function(th) {
  sub <- hr_n5 |> filter(n_obs >= th) |> mutate(peso_z = as.numeric(scale(peso_kg)))
  m <- lm(log_mcp95 ~ sex_final + peso_z + log_nobs, data = sub)
  s <- summary(m)$coefficients
  ci <- confint(m)
  q_clip <- stats::quantile(sub$mcp95_ha, probs = c(0.25, 0.50, 0.75), na.rm = TRUE)
  q_uncl <- stats::quantile(sub$mcp95_unclipped_ha, probs = c(0.25, 0.50, 0.75), na.rm = TRUE)
  tibble(
    Threshold = paste0(">=", th),
    n_dogs = nrow(sub),
    Pct_Full_MCP = round(100 * mean(sub$is_full_mcp), 1),
    Pct_Clipped = round(100 * mean(sub$is_boundary_clipped), 1),
    Clipped_Med_IQR_ha = sprintf("%.2f (%.2f–%.2f)", q_clip[2], q_clip[1], q_clip[3]),
    Unclipped_Med_IQR_ha = sprintf("%.2f (%.2f–%.2f)", q_uncl[2], q_uncl[1], q_uncl[3]),
    Median_Tenure_Days = round(median(sub$tenure_days, na.rm = TRUE), 0),
    Male_Beta = round(s["sex_finalMale", "Estimate"], 3),
    Male_CI = sprintf("[%.3f, %.3f]", ci["sex_finalMale", 1], ci["sex_finalMale", 2]),
    Male_p = signif(s["sex_finalMale", "Pr(>|t|)"], 3),
    Mass_Beta = round(s["peso_z", "Estimate"], 3),
    Mass_CI = sprintf("[%.3f, %.3f]", ci["peso_z", 1], ci["peso_z", 2]),
    Mass_p = signif(s["peso_z", "Pr(>|t|)"], 3),
    R2 = round(summary(m)$r.squared, 3)
  )
})
knitr::kable(sweep_tbl, caption = "Objective 1 sensitivity sweep of window-clipped 95% MCP OLS regressions across sighting thresholds")

lm_95_n10 <- lm(log_mcp95 ~ sex_final + peso_z + log_nobs, data = hr_n10)
lm_95_n5  <- lm(log_mcp95 ~ sex_final + peso_z + log_nobs, data = hr_n5)
cat("Objective 1 n>=10 Shapiro-Wilk p =", signif(shapiro.test(residuals(lm_95_n10))$p.value, 3),
    "| max Cook's D =", round(max(cooks.distance(lm_95_n10)), 3), "\n")
cat("Objective 1 n>=5  Shapiro-Wilk p =", signif(shapiro.test(residuals(lm_95_n5))$p.value, 3),
    "| max Cook's D =", round(max(cooks.distance(lm_95_n5)), 3), "\n")

# Expanded non-parametric case bootstrap (1,000 resamples) across >=5, >=10, >=15, >=20, Joint RDH, Survey RDH, & 50% MCP
boot_lm_ci <- function(formula_obj, df, label, B = 1000) {
  set.seed(123)
  coefs <- replicate(B, {
    idx <- sample.int(nrow(df), nrow(df), replace = TRUE)
    m <- tryCatch(lm(formula_obj, data = df[idx, ]), error = function(e) NULL)
    if (is.null(m)) rep(NA_real_, length(coef(lm(formula_obj, data = df)))) else coef(m)
  })
  terms <- rownames(coefs)
  map_dfr(seq_along(terms), function(i) {
    v <- coefs[i, ]
    qs <- quantile(v, c(0.025, 0.975), na.rm = TRUE)
    tibble(
      Model = label,
      Term = terms[i],
      Boot_CI_low = round(qs[1], 3),
      Boot_CI_high = round(qs[2], 3),
      Excludes_Zero = (qs[1] > 0 || qs[2] < 0)
    )
  })
}

hr_n15 <- hr_n5 |> filter(n_obs >= 15) |> mutate(peso_z = as.numeric(scale(peso_kg)))
hr_n20 <- hr_n5 |> filter(n_obs >= 20) |> mutate(peso_z = as.numeric(scale(peso_kg)))

boot_tbl <- bind_rows(
  boot_lm_ci(log_mcp95 ~ sex_final + peso_z + log_nobs, hr_n5,  "Clipped 95% MCP (>=5)"),
  boot_lm_ci(log_mcp95 ~ sex_final + peso_z + log_nobs, hr_n10, "Clipped 95% MCP (>=10)"),
  boot_lm_ci(log_mcp95 ~ sex_final + peso_z + log_nobs, hr_n15, "Clipped 95% MCP (>=15)"),
  boot_lm_ci(log_mcp95 ~ sex_final + peso_z + log_nobs, hr_n20, "Clipped 95% MCP (>=20)"),
  boot_lm_ci(log_mcp95 ~ sex_final + peso_z + log_nobs + cent_prov_intensity_z + food_disp_k3_z, hr_n5,       "Joint RDH (>=5)"),
  boot_lm_ci(log_mcp95 ~ sex_final + peso_z + log_nobs + cent_prov_intensity_z + food_disp_k3_z, hr_n10,      "Joint RDH (>=10)"),
  boot_lm_ci(log_mcp95 ~ sex_final + peso_z + log_nobs + cent_prov_intensity_z + food_disp_k3_z, hr_survey_n5, "Survey RDH (>=5)"),
  boot_lm_ci(log_mcp50 ~ sex_final + peso_z + log_nobs, hr_n5,  "Clipped 50% MCP (>=5)"),
  boot_lm_ci(log_mcp50 ~ sex_final + peso_z + log_nobs, hr_n10, "Clipped 50% MCP (>=10)")
) |> filter(Term != "(Intercept)")
knitr::kable(boot_tbl, caption = "Non-parametric 1,000-resample case bootstrap 95% CIs across all clipped 95% and 50% MCP OLS models")

# Polygon-free mobility metric: unique quadrats visited per dog (including RDH covariates + DHARMa dispersion checks)
nb_quads_n5      <- glmmTMB(n_quadrats ~ sex_final + peso_z + log_nobs, family = nbinom2, data = hr_n5)
nb_quads_n10     <- glmmTMB(n_quadrats ~ sex_final + peso_z + log_nobs, family = nbinom2, data = hr_n10)
nb_quads_rdh_n5  <- glmmTMB(n_quadrats ~ sex_final + peso_z + log_nobs + cent_prov_intensity_z + food_disp_k3_z, family = nbinom2, data = hr_n5)
nb_quads_rdh_n10 <- glmmTMB(n_quadrats ~ sex_final + peso_z + log_nobs + cent_prov_intensity_z + food_disp_k3_z, family = nbinom2, data = hr_n10)
if (!is.finite(AIC(nb_quads_rdh_n10))) {
  cat("Note: nb_quads_rdh_n10 hit nbinom2 boundary dispersion (equidispersed); refitting with Poisson family for finite AIC/BIC/Log.Lik.\n")
  nb_quads_rdh_n10 <- glmmTMB(n_quadrats ~ sex_final + peso_z + log_nobs + cent_prov_intensity_z + food_disp_k3_z, family = poisson, data = hr_n10)
}

# Save plain-tibble summary of quadrat-mobility glmmTMB models before save_stage_outputs() strips glmmTMB objects
nb_quads_s1_tbl <- purrr::imap_dfr(
  list(
    "Unique Quadrats (n >= 10)"       = nb_quads_n10,
    "Unique Quadrats (n >= 5)"        = nb_quads_n5,
    "Unique Quadrats + RDH (n >= 10)" = nb_quads_rdh_n10,
    "Unique Quadrats + RDH (n >= 5)"  = nb_quads_rdh_n5
  ),
  function(m, nm) {
    broom.mixed::tidy(m, effects = "fixed", exponentiate = TRUE, conf.int = TRUE) |>
      dplyr::filter(term != "(Intercept)") |>
      dplyr::transmute(
        Model   = nm,
        Term    = term,
        IRR     = round(estimate, 3),
        CI_95   = sprintf("[%.3f, %.3f]", conf.low, conf.high),
        p_value = round(p.value, 4),
        AIC     = round(AIC(m), 1)
      )
  }
)

modelsummary(
  list(
    "Unique Quadrats (n >= 10)"       = nb_quads_n10,
    "Unique Quadrats (n >= 5)"        = nb_quads_n5,
    "Unique Quadrats + RDH (n >= 10)" = nb_quads_rdh_n10,
    "Unique Quadrats + RDH (n >= 5)"  = nb_quads_rdh_n5
  ),
  effects = "fixed",
  exponentiate = TRUE,
  estimate = "{estimate} [{conf.low}, {conf.high}]",
  statistic = "p.value",
  gof_map = c("nobs", "aic", "bic", "logLik"),
  stars = TRUE,
  title = "Polygon-free space-use breadth: Negative Binomial GLM of unique quadrats visited per dog (IRRs & 95% CIs)"
)

cat("\n--- DHARMa Dispersion Checks: Unique Quadrats Visited (NB GLMs) ---\n")
for (nm in c("nb_quads_n10", "nb_quads_n5", "nb_quads_rdh_n10", "nb_quads_rdh_n5")) {
  cat(nm, ":\n")
  print(DHARMa::testDispersion(DHARMa::simulateResiduals(get(nm), n = 1000), plot = FALSE))
}

# Window-clipped 50% Core MCP & Age-class sensitivity
lm_95_n5_age <- lm(log_mcp95 ~ sex_final + peso_z + log_nobs + age_class, data = hr_n5)
lm_50_n10    <- lm(log_mcp50 ~ sex_final + peso_z + log_nobs, data = hr_n10)
lm_50_n5     <- lm(log_mcp50 ~ sex_final + peso_z + log_nobs, data = hr_n5)
modelsummary(
  list("Clipped 50% MCP (n >= 10)" = lm_50_n10, "Clipped 50% MCP (n >= 5)" = lm_50_n5, "Clipped 95% MCP + Age (n >= 5)" = lm_95_n5_age),
  estimate = "{estimate} [{conf.low}, {conf.high}]",
  statistic = "p.value",
  stars = TRUE,
  title = "Window-clipped 50% core MCP and non-juvenile age-class sensitivity OLS regressions (Objective 1)"
)

# 6.3 Domain-Matched Individual-Clustered Conditional-Logistic RSFs
# (A) Primary RSF: Full (MCP + 50 m) ∩ study_poly domain for BOTH used & available + prox_footway_z covariate
# (B) Corridor-Only Sensitivity RSF: Strictly within walkway_buf20 (<= 20 m) for BOTH used & available
set.seed(123)

build_rsf_df <- function(used_df_all, dog_ids, use_period_poly = FALSE, corridor_only = FALSE) {
  if (corridor_only && has_footways) {
    used_pool    <- st_filter(used_df_all, walkway_buf20)
    avail_domain <- st_geometry(walkway_buf20)
  } else {
    used_pool    <- used_df_all
    avail_domain <- st_geometry(study_poly)
  }
  n_fallback <- 0L
  n_period_poly_fallback <- 0L

  rsf_list <- lapply(dog_ids, function(id_name) {
    used_sub <- used_pool |> filter(Nome_clean == id_name)
    if (nrow(used_sub) == 0) return(NULL)
    if (use_period_poly && nrow(used_sub) >= 3) {
      xy <- st_coordinates(used_sub)
      cx0 <- mean(xy[, 1]); cy0 <- mean(xy[, 2])
      ord <- order(sqrt((xy[, 1] - cx0)^2 + (xy[, 2] - cy0)^2))
      k95 <- max(3L, ceiling(nrow(used_sub) * 0.95))
      base_poly <- st_convex_hull(st_multipoint(xy[ord[seq_len(k95)], , drop = FALSE])) |> st_sfc(crs = target_crs)
    } else {
      if (use_period_poly) n_period_poly_fallback <<- n_period_poly_fallback + 1L
      base_poly <- mcp_tbl |> filter(Nome_clean == id_name) |> pull(geom95)
    }
    poly_acc <- suppressWarnings(st_intersection(st_buffer(base_poly, 50), avail_domain))
    if (length(poly_acc) == 0 || as.numeric(st_area(poly_acc)) <= 0) {
      n_fallback <<- n_fallback + 1L
      poly_acc <- suppressWarnings(st_intersection(st_buffer(base_poly, 50), st_geometry(study_poly)))
    }
    if (length(poly_acc) == 0 || as.numeric(st_area(poly_acc)) <= 0) return(NULL)
    avail_sub <- st_sample(poly_acc, size = 20 * nrow(used_sub), type = "random") |> st_as_sf()
    if (nrow(avail_sub) == 0) return(NULL)

    avail_bldg <- if (use_local_gis) terra::extract(pred_dist_r, terra::vect(avail_sub))[, 2] else NA_real_
    avail_fw   <- if (has_footways) apply(st_distance(avail_sub, footways_lines), 1, min) |> as.numeric() else NA_real_

    bind_rows(
      tibble(
        Nome_clean = id_name,
        used = 1L,
        date_clean = used_sub$date_clean,
        dist_daily_food_m   = used_sub$dist_daily_food_m,
        dist_human_food_m   = used_sub$dist_human_food_m,
        dist_daily_feeder_m = used_sub$dist_daily_feeder_m,
        dist_interm_m     = used_sub$dist_interm_m,
        dist_deact_m      = used_sub$dist_deact_m,
        dist_buildings_m  = used_sub$dist_buildings_m,
        dist_footway_m    = used_sub$dist_footway_m,
        prov_intensity_kde      = used_sub$prov_intensity_kde,
        comm_prov_intensity_kde = used_sub$comm_prov_intensity_kde,
        active_station_dens_kde = used_sub$active_station_dens_kde,
        comm_station_dens_kde   = used_sub$comm_station_dens_kde
      ),
      tibble(
        Nome_clean = id_name,
        used = 0L,
        date_clean = as.Date(NA),
        dist_daily_food_m   = apply(st_distance(avail_sub, daily_food_sf), 1, min) |> as.numeric(),
        dist_human_food_m   = apply(st_distance(avail_sub, human_sf), 1, min) |> as.numeric(),
        dist_daily_feeder_m = apply(st_distance(avail_sub, feeders_daily_sf), 1, min) |> as.numeric(),
        dist_interm_m     = apply(st_distance(avail_sub, feeders_interm_sf), 1, min) |> as.numeric(),
        dist_deact_m      = apply(st_distance(avail_sub, feeders_deact_sf), 1, min) |> as.numeric(),
        dist_buildings_m  = avail_bldg,
        dist_footway_m    = avail_fw,
        prov_intensity_kde      = extract_im_vals(prov_intensity_im, avail_sub),
        comm_prov_intensity_kde = extract_im_vals(comm_prov_intensity_im, avail_sub),
        active_station_dens_kde = extract_im_vals(active_station_dens_im, avail_sub),
        comm_station_dens_kde   = extract_im_vals(comm_station_dens_im, avail_sub)
      )
    )
  })

  out_df <- bind_rows(rsf_list) |>
    mutate(
      prox_daily_z        = -as.numeric(scale(dist_daily_food_m)),
      prox_human_food_z   = -as.numeric(scale(dist_human_food_m)),
      prox_daily_feeder_z = -as.numeric(scale(dist_daily_feeder_m)),
      prox_interm_z    = -as.numeric(scale(dist_interm_m)),
      prox_deact_z     = -as.numeric(scale(dist_deact_m)),
      prox_buildings_z = if (use_local_gis) -as.numeric(scale(dist_buildings_m)) else NA_real_,
      prox_footway_z   = if (has_footways)  -as.numeric(scale(dist_footway_m))   else NA_real_,
      prov_intensity_z      =  as.numeric(scale(prov_intensity_kde)),
      comm_prov_intensity_z =  as.numeric(scale(comm_prov_intensity_kde)),
      active_station_dens_z =  as.numeric(scale(active_station_dens_kde)),
      comm_station_dens_z   =  as.numeric(scale(comm_station_dens_kde))
    )
  attr(out_df, "n_fallback") <- n_fallback
  attr(out_df, "n_period_poly_fallback") <- n_period_poly_fallback
  out_df
}

dogs_sf_survey <- dogs_sf |> filter(date_clean >= food_win_start, date_clean <= food_win_end)
rsf_survey_counts <- dogs_sf_survey |>
  st_drop_geometry() |>
  filter(Nome_clean %in% hr_n5$Nome_clean) |>
  count(Nome_clean, name = "n_survey_obs")

# (A) Primary Full Surveyed-Area Space-Use Model (100% of inside-window sightings; available sampled across full (MCP+50m) ∩ study_poly; + prox_footway_z)
rsf_full_df  <- build_rsf_df(dogs_sf,       hr_n5$Nome_clean,            use_period_poly = FALSE, corridor_only = FALSE)
rsf_survey_df <- build_rsf_df(dogs_sf_survey, rsf_survey_counts$Nome_clean, use_period_poly = TRUE,  corridor_only = FALSE)

cat(sprintf(
  "Survey RSF polygon fallback count (dogs with <3 survey sightings reverting to full-period MCP): %d of %d dogs.
",
  attr(rsf_survey_df, "n_period_poly_fallback"), n_distinct(rsf_survey_df$Nome_clean)
))

# Sensitivity check: ALL survey-window dogs with >=3 survey sightings regardless of full-period count
survey_ge3_ids <- dogs_sf_survey |>
  st_drop_geometry() |>
  count(Nome_clean, name = "n_surv") |>
  filter(n_surv >= 3) |>
  pull(Nome_clean)
rsf_survey_ge3_df <- build_rsf_df(dogs_sf_survey, survey_ge3_ids, use_period_poly = TRUE, corridor_only = FALSE)
cat(sprintf(
  "Survey RSF sensitivity (>=3 survey sightings regardless of full-period cutoff): %d dogs, %d used sightings.
",
  n_distinct(rsf_survey_ge3_df$Nome_clean), sum(rsf_survey_ge3_df$used == 1)
))

cat(sprintf(
  "Primary Full Surveyed-Area Space-Use Model — Full Period: %d dogs, %d used sightings (study-area fallback = %d)\n",
  n_distinct(rsf_full_df$Nome_clean), sum(rsf_full_df$used == 1L), attr(rsf_full_df, "n_fallback")
))
cat(sprintf(
  "Primary Full Surveyed-Area Space-Use Model — Survey Window: %d dogs, %d used sightings (min = %d, median = %.1f, max = %d; period-MCP fallback = %d; study-area fallback = %d)\n",
  n_distinct(rsf_survey_df$Nome_clean), sum(rsf_survey_df$used == 1L),
  min(rsf_survey_counts$n_survey_obs), median(rsf_survey_counts$n_survey_obs), max(rsf_survey_counts$n_survey_obs),
  attr(rsf_survey_df, "n_period_poly_fallback"), attr(rsf_survey_df, "n_fallback")
))

rsf_cor_cols <- c("prov_intensity_z", "prox_daily_z", "prox_interm_z", "prox_deact_z")
if (use_local_gis) rsf_cor_cols <- c(rsf_cor_cols, "prox_buildings_z")
if (has_footways)  rsf_cor_cols <- c(rsf_cor_cols, "prox_footway_z")
cat("\nPairwise correlations among Primary Full Surveyed-Area Space-Use Model predictors (Full Period):\n")
print(round(cor(rsf_full_df[, rsf_cor_cols], use = "complete.obs"), 3))
cat("\nPairwise correlations among Primary Full Surveyed-Area Space-Use Model predictors (Survey Window):\n")
print(round(cor(rsf_survey_df[, rsf_cor_cols], use = "complete.obs"), 3))

rsf_rhs <- paste(rsf_cor_cols, collapse = " + ")
rsf_formula_primary <- as.formula(paste0("used ~ ", rsf_rhs, " + strata(Nome_clean) + cluster(Nome_clean)"))

# Collinearity (VIF) diagnostic via unstratified logistic check on identical predictors
cat("\nSpace-Use Predictor VIF check (Full Period, Full Surveyed-Area):\n")
print(performance::check_collinearity(glm(as.formula(paste0("used ~ ", rsf_rhs)), family = binomial, data = rsf_full_df)))
cat("\nSpace-Use Predictor VIF check (Survey Window, Full Surveyed-Area):\n")
print(performance::check_collinearity(glm(as.formula(paste0("used ~ ", rsf_rhs)), family = binomial, data = rsf_survey_df)))

rsf_clogit_full       <- survival::clogit(rsf_formula_primary, data = rsf_full_df, method = "efron")
rsf_clogit_survey      <- survival::clogit(rsf_formula_primary, data = rsf_survey_df, method = "efron")
rsf_clogit_survey_ge3  <- survival::clogit(rsf_formula_primary, data = rsf_survey_ge3_df, method = "efron")
cat("\n--- Sensitivity RSF: ALL Survey-Window Dogs with >=3 Survey Sightings ---\n")
print(broom::tidy(rsf_clogit_survey_ge3, exponentiate = TRUE, conf.int = TRUE) |>
  transmute(Term = term, RSS = round(estimate, 3), CI_95 = sprintf("[%.3f, %.3f]", conf.low, conf.high), p = signif(p.value, 3)))
rsf_clogit_full_prov  <- survival::clogit(used ~ prov_intensity_z + strata(Nome_clean) + cluster(Nome_clean), data = rsf_full_df, method = "efron")
rsf_clogit_survey_prov <- survival::clogit(used ~ prov_intensity_z + strata(Nome_clean) + cluster(Nome_clean), data = rsf_survey_df, method = "efron")

format_rsf <- function(mod) {
  broom::tidy(mod, exponentiate = TRUE, conf.int = TRUE) |>
    mutate(
      RSS = round(estimate, 3),
      CI_low = round(conf.low, 3),
      CI_high = round(conf.high, 3),
      p_value = signif(p.value, 3)
    ) |>
    dplyr::select(term, RSS, CI_low, CI_high, p_value)
}

# (A) PRIMARY: Strictly Domain-Matched Corridor-Restricted (<=20 m) Conditional-Logistic RSF
# Matches available points to the effectively surveyed walkway corridor (Phillips et al., 2009; Northrup et al., 2013)
# and omits prox_footway_z to avoid biological/observation non-identifiability (Fithian & Hastie, 2013; Dorazio, 2014).
if (has_footways) {
  rsf_corr_full_df       <- build_rsf_df(dogs_sf,        hr_n5$Nome_clean,             use_period_poly = FALSE, corridor_only = TRUE)
  rsf_corr_survey_df     <- build_rsf_df(dogs_sf_survey, rsf_survey_counts$Nome_clean, use_period_poly = TRUE,  corridor_only = TRUE)
  rsf_corr_survey_ge3_df <- build_rsf_df(dogs_sf_survey, survey_ge3_ids,           use_period_poly = TRUE,  corridor_only = TRUE)
    cat(sprintf(
    "Note on >=3 survey-sighting RSF sensitivity: full-domain admits dogs with >=3 survey sightings who missed the full-period >=5 cutoff while dropping dogs with <3 survey sightings (yielding %d dogs, %d sightings); restricting to the <=20 m corridor retains %d dogs and %d sightings (dogs without <=20 m survey sightings are omitted).\n",
    n_distinct(rsf_survey_ge3_df$Nome_clean), sum(rsf_survey_ge3_df$used == 1L),
    n_distinct(rsf_corr_survey_ge3_df$Nome_clean), sum(rsf_corr_survey_ge3_df$used == 1L)
  ))
  cat(sprintf(
    "\nPRIMARY Survey-Strip (<=20 m) Space-Use Model — Full Period: %d dogs, %d used sightings | Survey Window: %d dogs, %d used sightings | >=3-sighting sensitivity: %d dogs, %d used sightings\n",
    n_distinct(rsf_corr_full_df$Nome_clean), sum(rsf_corr_full_df$used == 1L),
    n_distinct(rsf_corr_survey_df$Nome_clean), sum(rsf_corr_survey_df$used == 1L),
    n_distinct(rsf_corr_survey_ge3_df$Nome_clean), sum(rsf_corr_survey_ge3_df$used == 1L)
  ))
  rsf_corr_cols <- c("prov_intensity_z", "prox_daily_z", "prox_interm_z", "prox_deact_z")
  if (use_local_gis) rsf_corr_cols <- c(rsf_corr_cols, "prox_buildings_z")
  rsf_corr_rhs <- paste(rsf_corr_cols, collapse = " + ")
  rsf_formula_corr <- as.formula(paste0("used ~ ", rsf_corr_rhs, " + strata(Nome_clean) + cluster(Nome_clean)"))

  cat("\nPRIMARY Survey-Strip (<=20 m) Space-Use Model VIF check (Full Period):\n")
  print(performance::check_collinearity(glm(as.formula(paste0("used ~ ", rsf_corr_rhs)), family = binomial, data = rsf_corr_full_df)))
  cat("\nPRIMARY Survey-Strip (<=20 m) Space-Use Model VIF check (Survey Window):\n")
  print(performance::check_collinearity(glm(as.formula(paste0("used ~ ", rsf_corr_rhs)), family = binomial, data = rsf_corr_survey_df)))

  rsf_clogit_corr_full       <- survival::clogit(rsf_formula_corr, data = rsf_corr_full_df, method = "efron")
  rsf_clogit_corr_survey     <- survival::clogit(rsf_formula_corr, data = rsf_corr_survey_df, method = "efron")
  rsf_clogit_corr_survey_ge3 <- survival::clogit(rsf_formula_corr, data = rsf_corr_survey_ge3_df, method = "efron")
  rsf_clogit_corr_full_prov   <- survival::clogit(used ~ prov_intensity_z + strata(Nome_clean) + cluster(Nome_clean), data = rsf_corr_full_df, method = "efron")
  rsf_clogit_corr_survey_prov <- survival::clogit(used ~ prov_intensity_z + strata(Nome_clean) + cluster(Nome_clean), data = rsf_corr_survey_df, method = "efron")

  corr_rsf_combined <- bind_rows(
    format_rsf(rsf_clogit_corr_full)   |> mutate(Period = sprintf("Full Period (%d dogs, %d obs)", n_distinct(rsf_corr_full_df$Nome_clean), sum(rsf_corr_full_df$used == 1L))),
    format_rsf(rsf_clogit_corr_survey) |> mutate(Period = sprintf("Survey Window (%d dogs, %d obs)", n_distinct(rsf_corr_survey_df$Nome_clean), sum(rsf_corr_survey_df$used == 1L))),
    format_rsf(rsf_clogit_corr_survey_ge3) |> mutate(Period = sprintf("Survey >=3 Sensitivity (%d dogs, %d obs)", n_distinct(rsf_corr_survey_ge3_df$Nome_clean), sum(rsf_corr_survey_ge3_df$used == 1L)))
  ) |> dplyr::select(Period, everything())
  print(knitr::kable(corr_rsf_combined, caption = "PRIMARY Survey-Strip (<=20 m) Domain-Matched Conditional Logistic Space-Use Model: Full Period, Survey Window, and >=3 Sensitivity (omitting prox_footway_z)"))

  print(knitr::kable(
    bind_rows(
      format_rsf(rsf_clogit_corr_full_prov)   |> mutate(Period = "Full Period (Survey strip <=20 m)"),
      format_rsf(rsf_clogit_corr_survey_prov) |> mutate(Period = "Survey Window (Survey strip <=20 m)")
    ) |> dplyr::select(Period, everything()),
    caption = "Survey-Strip (<=20 m) Space-Use Collinearity Check: Univariate Provisioning Intensity (KDE) Only"
  ))
}

# (B) SENSITIVITY CHECK: Full-Domain Conditional-Logistic RSF (prox_footway_z included strictly as uninterpreted nuisance/bias control)
knitr::kable(format_rsf(rsf_clogit_full), caption = "Sensitivity Full Surveyed-Area Conditional Logistic Space-Use Model (prox_footway_z = uninterpreted nuisance bias control): Full Period (2023-2026; RSS & 95% clustered robust CI)")
knitr::kable(format_rsf(rsf_clogit_survey), caption = "Sensitivity Full Surveyed-Area Conditional Logistic Space-Use Model (prox_footway_z = uninterpreted nuisance bias control): Survey Window (Oct 2024 - Jan 2026; RSS & 95% clustered robust CI)")
knitr::kable(
  bind_rows(
    format_rsf(rsf_clogit_full_prov)   |> mutate(Period = "Full Period (Full Surveyed-Area Sensitivity)"),
    format_rsf(rsf_clogit_survey_prov) |> mutate(Period = "Survey Window (Full Surveyed-Area Sensitivity)")
  ) |> dplyr::select(Period, everything()),
  caption = "Full Surveyed-Area Space-Use Collinearity Check: Univariate Provisioning Intensity (KDE) Only"
)

# --- Chunk: rsf-disaggregated-food ---
# Split prox_daily_z into prox_human_food_z (6 permanent human outlets) and prox_daily_feeder_z (15 daily community feeders)
cat(sprintf(
  "RSF Pearson r (prox_human_food_z vs. prox_daily_feeder_z) — Full Period: r = %.3f | Survey Window: r = %.3f\n",
  cor(rsf_full_df$prox_human_food_z,  rsf_full_df$prox_daily_feeder_z,  use = "complete.obs"),
  cor(rsf_survey_df$prox_human_food_z, rsf_survey_df$prox_daily_feeder_z, use = "complete.obs")
))

rsf_split_cols <- c("prov_intensity_z", "prox_human_food_z", "prox_daily_feeder_z", "prox_interm_z", "prox_deact_z")
if (use_local_gis) rsf_split_cols <- c(rsf_split_cols, "prox_buildings_z")
if (has_footways)  rsf_split_cols <- c(rsf_split_cols, "prox_footway_z")

rsf_split_rhs     <- paste(rsf_split_cols, collapse = " + ")
rsf_formula_split <- as.formula(paste0("used ~ ", rsf_split_rhs, " + strata(Nome_clean) + cluster(Nome_clean)"))

cat("\nDisaggregated Space-Use Predictor VIF check (Full Period, Full Surveyed-Area):\n")
print(performance::check_collinearity(glm(as.formula(paste0("used ~ ", rsf_split_rhs)), family = binomial, data = rsf_full_df)))
cat("\nDisaggregated Space-Use Predictor VIF check (Survey Window, Full Surveyed-Area):\n")
print(performance::check_collinearity(glm(as.formula(paste0("used ~ ", rsf_split_rhs)), family = binomial, data = rsf_survey_df)))

rsf_clogit_full_split  <- survival::clogit(rsf_formula_split, data = rsf_full_df,  method = "efron")
rsf_clogit_survey_split <- survival::clogit(rsf_formula_split, data = rsf_survey_df, method = "efron")

cat(sprintf(
  "\nRSF AIC Comparison — Full Period: Pooled = %.1f vs. Disaggregated = %.1f | Survey Window: Pooled = %.1f vs. Disaggregated = %.1f\n",
  AIC(rsf_clogit_full), AIC(rsf_clogit_full_split), AIC(rsf_clogit_survey), AIC(rsf_clogit_survey_split)
))

rsf_split_tbl <- bind_rows(
  format_rsf(rsf_clogit_full_split)  |> mutate(Model = "Full Surveyed-Area Space-Use: Full Period"),
  format_rsf(rsf_clogit_survey_split) |> mutate(Model = "Full Surveyed-Area Space-Use: Survey Window")
)

if (has_footways && exists("rsf_corr_full_df") && exists("rsf_corr_survey_df")) {
  rsf_corr_split_cols <- c("prov_intensity_z", "prox_human_food_z", "prox_daily_feeder_z", "prox_interm_z", "prox_deact_z")
  if (use_local_gis) rsf_corr_split_cols <- c(rsf_corr_split_cols, "prox_buildings_z")
  rsf_formula_corr_split <- as.formula(paste0("used ~ ", paste(rsf_corr_split_cols, collapse = " + "), " + strata(Nome_clean) + cluster(Nome_clean)"))

  rsf_clogit_corr_full_split  <- survival::clogit(rsf_formula_corr_split, data = rsf_corr_full_df,  method = "efron")
  rsf_clogit_corr_survey_split <- survival::clogit(rsf_formula_corr_split, data = rsf_corr_survey_df, method = "efron")

  rsf_split_tbl <- bind_rows(
    rsf_split_tbl,
    format_rsf(rsf_clogit_corr_full_split)  |> mutate(Model = "Survey-strip <=20m Space-Use: Full Period"),
    format_rsf(rsf_clogit_corr_survey_split) |> mutate(Model = "Survey-strip <=20m Space-Use: Survey Window")
  )
}

knitr::kable(
  rsf_split_tbl |> dplyr::select(Model, everything()),
  caption = "Disaggregated Diurnal Conditional Logistic Space-Use Model: Permanent Campus Outlets (n = 6) vs. Daily Community Feeding Stations (n = 15)"
)

# --- Chunk: rsf-prov-intensity-sensitivity ---
if (has_footways && exists("rsf_corr_full_df") && exists("rsf_corr_survey_df")) {
  rsf_kde_specs <- c(
    "Combined provisioning intensity (KDE; baseline)"        = "prov_intensity_z",
    "Community-station provisioning intensity (KDE only)"     = "comm_prov_intensity_z",
    "Unweighted active-station density (all active, w = 1)"  = "active_station_dens_z",
    "Unweighted community-station density (community, w = 1)" = "comm_station_dens_z"
  )

  extract_rsf_kde_row <- function(mod, period_lbl, spec_lbl, kv) {
    td <- format_rsf(mod)
    rk <- td |> filter(term == kv)
    rd <- td |> filter(term == "prox_daily_z")
    rb <- td |> filter(term == "prox_buildings_z")
    tibble(
      Period = period_lbl,
      KDE_Specification = spec_lbl,
      KDE_RSS = sprintf("%.3f [%.3f, %.3f]", rk$RSS, rk$CI_low, rk$CI_high),
      KDE_p = rk$p_value,
      Daily_Food_RSS = sprintf("%.3f [%.3f, %.3f]", rd$RSS, rd$CI_low, rd$CI_high),
      Daily_Food_p = rd$p_value,
      Buildings_RSS = if (nrow(rb) > 0) sprintf("%.3f [%.3f, %.3f]", rb$RSS, rb$CI_low, rb$CI_high) else NA_character_,
      Buildings_p = if (nrow(rb) > 0) rb$p_value else NA_real_
    )
  }

  rsf_kde_rows <- list()
  for (nm in names(rsf_kde_specs)) {
    kv <- rsf_kde_specs[[nm]]
    cols_k <- c(kv, "prox_daily_z", "prox_interm_z", "prox_deact_z")
    if (use_local_gis) cols_k <- c(cols_k, "prox_buildings_z")
    f_k <- as.formula(paste0("used ~ ", paste(cols_k, collapse = " + "), " + strata(Nome_clean) + cluster(Nome_clean)"))

    m_full_k   <- survival::clogit(f_k, data = rsf_corr_full_df,   method = "efron")
    m_survey_k <- survival::clogit(f_k, data = rsf_corr_survey_df, method = "efron")

    rsf_kde_rows[[length(rsf_kde_rows) + 1]] <- extract_rsf_kde_row(m_full_k,   "Full Period (<=20 m)",   nm, kv)
    rsf_kde_rows[[length(rsf_kde_rows) + 1]] <- extract_rsf_kde_row(m_survey_k, "Food-Mapping (<=20 m)", nm, kv)
  }

  rsf_alt_kde_tbl <- bind_rows(rsf_kde_rows)
}

# --- Chunk: rsf-peer-review-v21-checks ---
if (has_footways && exists("rsf_corr_full_df") && exists("rsf_corr_survey_df")) {
  # (1) Raw Mean & SD of standardized RSF predictors across primary corridor domains
  rsf_raw_cols <- c(
    "dist_buildings_m"   = "Distance to campus buildings (m)",
    "dist_daily_food_m"  = "Distance to daily food sources (m)",
    "dist_interm_m"      = "Distance to weekly community feeding stations (m)",
    "dist_deact_m"       = "Distance to inactive stations (m)",
    "prov_intensity_kde" = "Provisioning intensity KDE (bowl-days/mo/m^2)"
  )
  rsf_scale_tbl <- bind_rows(
    purrr::imap_dfr(rsf_raw_cols, function(lbl, col) {
      v <- rsf_corr_full_df[[col]]
      tibble(Domain = "Survey strip <=20 m (Full Period)", Predictor = lbl, Mean = signif(mean(v, na.rm = TRUE), 4), SD = signif(sd(v, na.rm = TRUE), 4))
    }),
    purrr::imap_dfr(rsf_raw_cols, function(lbl, col) {
      v <- rsf_corr_survey_df[[col]]
      tibble(Domain = "Survey strip <=20 m (Food-Mapping)", Predictor = lbl, Mean = signif(mean(v, na.rm = TRUE), 4), SD = signif(sd(v, na.rm = TRUE), 4))
    })
  )
  knitr::kable(rsf_scale_tbl, caption = "Table S12C. Raw mean and SD (1-SD standardization unit) of primary survey-strip space-use predictors") |> print()

  # (2) Omit prov_intensity_z check
  f_no_kde <- used ~ prox_daily_z + prox_interm_z + prox_deact_z + prox_buildings_z + strata(Nome_clean) + cluster(Nome_clean)
  m_nokde_full <- survival::clogit(f_no_kde, data = rsf_corr_full_df, method = "efron")
  m_nokde_surv <- survival::clogit(f_no_kde, data = rsf_corr_survey_df, method = "efron")

  # (3) Inverse-observation-weighted clogit
  add_inv_w <- function(df) {
    n_by_dog <- df |> filter(used == 1L) |> count(Nome_clean, name = "n_dog_obs")
    df |> left_join(n_by_dog, by = "Nome_clean") |> mutate(w_inv = 1 / n_dog_obs)
  }
  df_w_full <- add_inv_w(rsf_corr_full_df)
  df_w_surv <- add_inv_w(rsf_corr_survey_df)
  f_corr_base <- used ~ prov_intensity_z + prox_daily_z + prox_interm_z + prox_deact_z + prox_buildings_z + strata(Nome_clean) + cluster(Nome_clean)
  m_w_full <- survival::clogit(f_corr_base, data = df_w_full, weights = w_inv, method = "efron")
  m_w_surv <- survival::clogit(f_corr_base, data = df_w_surv, weights = w_inv, method = "efron")

  rsf_v21_tbl <- bind_rows(
    format_rsf(m_nokde_full) |> mutate(Check = "Omit prov_intensity_z (Full Period, <=20 m)"),
    format_rsf(m_nokde_surv) |> mutate(Check = "Omit prov_intensity_z (Food-Mapping, <=20 m)"),
    format_rsf(m_w_full)     |> mutate(Check = "Inverse-obs weighted 1/n_dog_obs (Full Period, <=20 m)"),
    format_rsf(m_w_surv)     |> mutate(Check = "Inverse-obs weighted 1/n_dog_obs (Food-Mapping, <=20 m)")
  ) |> dplyr::select(Check, everything())
  # Rendered as formatted LaTeX/HTML table in stage04-tables

  # (4) Exact vector sf::st_distance() building-distance diagnostic on inside-window dog sightings
  if (!is.null(buildings_utm) && nrow(buildings_utm) > 0 && exists("sightings_campus")) {
    dogs_in_win_vec <- sightings_campus |> filter(espécie == "Canis familiaris")
    d_vec_bldg <- as.numeric(apply(st_distance(dogs_in_win_vec, buildings_utm), 1, min))
    cat(sprintf(
      "Exact vector sf::st_distance() of inside-window dog sightings (n = %d) to campus buildings: 0 m (interior/flush) = %.1f%% | <=5 m = %.1f%% | median = %.2f m | IQR = %.2f-%.2f m\n",
      length(d_vec_bldg), 100 * mean(d_vec_bldg <= 0.01), 100 * mean(d_vec_bldg <= 5.0),
      median(d_vec_bldg), quantile(d_vec_bldg, 0.25), quantile(d_vec_bldg, 0.75)
    ))
  }

  # (5) Static-only Full-Period RSF
  rsf_corr_full_static_m <- survival::clogit(
    used ~ prox_human_food_z + prox_buildings_z + strata(Nome_clean) + cluster(Nome_clean),
    data = rsf_corr_full_df, method = "efron"
  )
  rsf_full_static_m <- survival::clogit(
    used ~ prox_human_food_z + prox_buildings_z + prox_footway_z + strata(Nome_clean) + cluster(Nome_clean),
    data = rsf_full_df, method = "efron"
  )
  rsf_static_full_tbl <- bind_rows(
    format_rsf(rsf_corr_full_static_m) |> mutate(Model = "Static-Only Full Period (<=20 m survey strip; n = 39)"),
    format_rsf(rsf_full_static_m)      |> mutate(Model = "Static-Only Full Period (Full domain + route; n = 39)")
  ) |> dplyr::select(Model, everything())
  # Rendered as formatted LaTeX/HTML table in stage04-tables

  # (6) Strictly 2024-2026 availability-polygon corridor RSF (>=3 survey sightings, 0 full-period MCP fallbacks)
  rsf_corr_survey_strict_df <- build_rsf_df(dogs_sf_survey, survey_ge3_ids, use_period_poly = TRUE, corridor_only = TRUE)
  rsf_clogit_corr_survey_strict <- survival::clogit(f_corr_base, data = rsf_corr_survey_strict_df, method = "efron")
  rsf_survey_strict_tbl <- format_rsf(rsf_clogit_corr_survey_strict) |>
    mutate(
      Model = sprintf("Strict 2024-2026 Survey-Only Polygons (<=20 m survey strip; n = %d dogs, 0 fallbacks)",
                      n_distinct(rsf_corr_survey_strict_df$Nome_clean))
    ) |> dplyr::select(Model, everything())
  # Rendered as formatted LaTeX/HTML table in stage04-tables

  # (7) Static-only Full-Period Individual Ranging & Quadrat Mobility (permanent outlets + buildings only)
  if (exists("hr_n10") && exists("human_sf") && nrow(human_sf) >= 3) {
    hr_n10_static <- hr_n10 |>
      rowwise() |>
      mutate(
        dist_perm_outlet_m = min(as.numeric(st_distance(st_sfc(st_point(c(medoid_x, medoid_y)), crs = target_crs), human_sf))),
        perm_disp_k3_m = {
          d_all <- sort(as.numeric(st_distance(st_sfc(st_point(c(medoid_x, medoid_y)), crs = target_crs), human_sf)))
          mean(d_all[seq_len(min(3L, length(d_all)))])
        }
      ) |>
      ungroup() |>
      mutate(
        dist_perm_outlet_z = as.numeric(scale(dist_perm_outlet_m)),
        perm_disp_k3_z     = as.numeric(scale(perm_disp_k3_m))
      )
    lm_95_n10_static <- lm(log_mcp95 ~ sex_final + peso_z + log_nobs + dist_perm_outlet_z + perm_disp_k3_z, data = hr_n10_static)
    cat("\nStatic permanent-outlet RDH collinearity check (cor & VIF):\n")
    cat("  cor(dist_perm_outlet_z, perm_disp_k3_z) =", round(cor(hr_n10_static$dist_perm_outlet_z, hr_n10_static$perm_disp_k3_z), 3), "\n")
    print(performance::check_collinearity(lm_95_n10_static))
    nb_quads_n10_static <- glmmTMB(n_quadrats ~ sex_final + peso_z + log_nobs + dist_perm_outlet_z + perm_disp_k3_z, family = poisson, data = hr_n10_static)
    record_glmmtmb_conv(nb_quads_n10_static, "nb_quads_n10_static", "04_individual_rsf")
    rdh_static_tbl <- bind_rows(
      broom::tidy(lm_95_n10_static, conf.int = TRUE) |>
        filter(term != "(Intercept)") |>
        transmute(Model = "95% MCP OLS (Static permanent outlets; n = 24)", Term = term, Estimate = round(estimate, 3), CI_95 = sprintf("[%.3f, %.3f]", conf.low, conf.high), p_value = round(p.value, 4)),
      broom.mixed::tidy(nb_quads_n10_static, effects = "fixed", exponentiate = TRUE, conf.int = TRUE) |>
        filter(term != "(Intercept)") |>
        transmute(Model = "Unique Quadrats GLM (Static permanent outlets; n = 24)", Term = term, Estimate = round(estimate, 3), CI_95 = sprintf("[%.3f, %.3f]", conf.low, conf.high), p_value = round(p.value, 4))
    )
  # Rendered as formatted LaTeX/HTML table in stage04-tables
  }
}
}, split = TRUE)

assign("04_individual_rsf_console_log", .stage_log)


.stage_new_objs <- setdiff(ls(all.names = FALSE), c(.stage_pre_objs, ".stage_pre_objs", ".stage_log"))

# Variance-explained & discrimination summary for Stage 4 (95% MCP & <=20 m strip clogit) (v30)
lm_nobs_only_n10 <- tryCatch(stats::lm(log_mcp95 ~ log_nobs, data = hr_n10), error = function(e) NULL)
r2_nobs_only     <- if (!is.null(lm_nobs_only_n10)) summary(lm_nobs_only_n10)$r.squared else NA_real_
mcp_fit_rows <- dplyr::bind_rows(
  tibble::tibble(
    Scale = "Campus scale",
    Model = "95% MCP trait OLS (Fig. 2B; sex + mass + log n_obs, n=24)",
    n_units = nrow(hr_n10),
    R2_or_PseudoR2 = round(summary(lm_95_n10)$r.squared, 3),
    AdjR2_or_Cindex = round(summary(lm_95_n10)$adj.r.squared, 3),
    Note = sprintf("log(n_obs) alone R2 = %.3f; incremental R2 = %.3f", r2_nobs_only, max(0, summary(lm_95_n10)$r.squared - r2_nobs_only))
  ),
  tibble::tibble(
    Scale = "Campus scale",
    Model = "95% MCP full RDH OLS (sex + mass + log n_obs + intensity + dispersion, n=24)",
    n_units = nrow(hr_n10),
    R2_or_PseudoR2 = round(summary(lm_rdh_n10)$r.squared, 3),
    AdjR2_or_Cindex = round(summary(lm_rdh_n10)$adj.r.squared, 3),
    Note = sprintf("log(n_obs) alone R2 = %.3f; incremental R2 = %.3f", r2_nobs_only, max(0, summary(lm_rdh_n10)$r.squared - r2_nobs_only))
  )
)
clogit_fit_rows <- dplyr::bind_rows(
  if (exists("rsf_clogit_corr_survey")) {
    cf <- calc_clogit_fit(rsf_clogit_corr_survey)
    tibble::tibble(
      Scale = "Building / fine strip scale (<=20 m)",
      Model = "Aligned conditional logistic strip model (n=21 dogs)",
      n_units = dplyr::n_distinct(rsf_corr_survey_df$Nome_clean),
      R2_or_PseudoR2 = round(cf$mcfadden_r2, 3),
      AdjR2_or_Cindex = round(cf$concordance, 3),
      Note = "McFadden pseudo-R2; C-index (0.50 = random)"
    )
  } else NULL,
  if (exists("rsf_clogit_corr_full")) {
    cf <- calc_clogit_fit(rsf_clogit_corr_full)
    tibble::tibble(
      Scale = "Building / fine strip scale (<=20 m)",
      Model = "Full-period 5-predictor conditional logistic strip model (n=39 dogs)",
      n_units = dplyr::n_distinct(rsf_corr_full_df$Nome_clean),
      R2_or_PseudoR2 = round(cf$mcfadden_r2, 3),
      AdjR2_or_Cindex = round(cf$concordance, 3),
      Note = "McFadden pseudo-R2; C-index (0.50 = random)"
    )
  } else NULL,
  if (exists("rsf_corr_full_static_m")) {
    cf <- calc_clogit_fit(rsf_corr_full_static_m)
    tibble::tibble(
      Scale = "Building / fine strip scale (<=20 m)",
      Model = "Full-period static-landmark strip model (buildings + outlets, n=39 dogs)",
      n_units = dplyr::n_distinct(rsf_corr_full_df$Nome_clean),
      R2_or_PseudoR2 = round(cf$mcfadden_r2, 3),
      AdjR2_or_Cindex = round(cf$concordance, 3),
      Note = "McFadden pseudo-R2; C-index (0.50 = random)"
    )
  } else NULL
)
rsf_mcp_fit_tbl <- dplyr::bind_rows(mcp_fit_rows, clogit_fit_rows)

# Formal S1/S2 verification tables: full Base & Joint RDH (>=10) OLS parameters + univariate KDE conditional logistic RSS
fmt_ols_tbl <- function(mod, lbl) {
  if (is.null(mod)) return(NULL)
  sm <- summary(mod)
  broom::tidy(mod, conf.int = TRUE) |>
    dplyr::transmute(
      Model    = lbl,
      Term     = term,
      Estimate = round(estimate, 3),
      SE       = round(std.error, 3),
      CI_95    = sprintf("[%.3f, %.3f]", conf.low, conf.high),
      t_value  = round(statistic, 2),
      p_value  = signif(p.value, 3),
      R2       = round(sm$r.squared, 3),
      Adj_R2   = round(sm$adj.r.squared, 3)
    )
}
rdh_n10_ols_tbl <- dplyr::bind_rows(
  if (exists("lm_95_n10"))  fmt_ols_tbl(lm_95_n10,  "Base Trait 95% MCP OLS (>=10, n = 24)") else NULL,
  if (exists("lm_rdh_n10")) fmt_ols_tbl(lm_rdh_n10, "Joint RDH 95% MCP OLS (>=10, n = 24)") else NULL
)

rsf_univ_kde_tbl <- dplyr::bind_rows(
  if (exists("rsf_clogit_corr_full_prov"))   format_rsf(rsf_clogit_corr_full_prov)   |> dplyr::mutate(Model = "Survey Strip (<=20 m) — Full Period (n = 39 dogs)") else NULL,
  if (exists("rsf_clogit_corr_survey_prov")) format_rsf(rsf_clogit_corr_survey_prov) |> dplyr::mutate(Model = "Survey Strip (<=20 m) — Food-Mapping Window (n = 21 dogs)") else NULL,
  if (exists("rsf_clogit_full_prov"))        format_rsf(rsf_clogit_full_prov)        |> dplyr::mutate(Model = "Full Surveyed-Area — Full Period (n = 39 dogs)") else NULL,
  if (exists("rsf_clogit_survey_prov"))      format_rsf(rsf_clogit_survey_prov)      |> dplyr::mutate(Model = "Full Surveyed-Area — Food-Mapping Window (n = 21 dogs)") else NULL
)
if (!is.null(rsf_univ_kde_tbl) && nrow(rsf_univ_kde_tbl) > 0) {
  rsf_univ_kde_tbl <- rsf_univ_kde_tbl |> dplyr::select(Model, dplyr::everything())
}


# Non-overfitting fine-scale (<=20 m survey strip) sex contrast tests (v44)
fine_sex_rows <- list()
sex_lkp_s4 <- if (exists("hr_n5") && is.data.frame(hr_n5) && all(c("Nome_clean", "sex_final") %in% names(hr_n5))) {
  hr_n5 |>
    dplyr::select(Nome_clean, sex_final) |>
    dplyr::distinct(Nome_clean, .keep_all = TRUE) |>
    dplyr::filter(sex_final %in% c("Female", "Male"))
} else NULL

run_fine_sex_tests_s4 <- function(df_rsf, window_label) {
  if (is.null(sex_lkp_s4) || is.null(df_rsf) || !is.data.frame(df_rsf)) return(invisible(NULL))
  df_s <- as.data.frame(df_rsf) |>
    dplyr::inner_join(sex_lkp_s4, by = "Nome_clean") |>
    dplyr::mutate(is_male = as.integer(sex_final == "Male"))
  dogs_s <- df_s |> dplyr::distinct(Nome_clean, sex_final)
  n_f <- sum(dogs_s$sex_final == "Female")
  n_m <- sum(dogs_s$sex_final == "Male")
  if (n_f < 3L || n_m < 3L) return(invisible(NULL))

  # Approach 1: Two-stage individual used-minus-available selection score (0 extra df)
  for (cov_pair in list(
    list(col = "prox_daily_z",     lbl = "Daily food proximity (-z)"),
    list(col = "prox_buildings_z", lbl = "Building proximity (-z)")
  )) {
    if (!cov_pair$col %in% names(df_s)) next
    dog_scores <- df_s |>
      dplyr::group_by(Nome_clean, sex_final) |>
      dplyr::summarise(
        delta = mean(.data[[cov_pair$col]][used == 1L], na.rm = TRUE) -
                mean(.data[[cov_pair$col]][used == 0L], na.rm = TRUE),
        .groups = "drop"
      ) |>
      dplyr::filter(is.finite(delta))
    vf <- dog_scores$delta[dog_scores$sex_final == "Female"]
    vm <- dog_scores$delta[dog_scores$sex_final == "Male"]
    wt <- suppressWarnings(stats::wilcox.test(vm, vf, exact = FALSE))
    fine_sex_rows[[length(fine_sex_rows) + 1L]] <<- tibble::tibble(
      Window     = window_label,
      Approach   = "1. Two-stage dog score (0 extra df)",
      Term       = cov_pair$lbl,
      n_dogs     = sprintf("%d (%d F, %d M)", length(vf) + length(vm), length(vf), length(vm)),
      Estimate   = sprintf("F med=%.3f vs M med=%.3f", stats::median(vf), stats::median(vm)),
      Statistic  = sprintf("U=%.1f", as.numeric(wt$statistic)),
      p_value    = round(as.numeric(wt$p.value), 4),
      Delta_AIC  = NA_real_,
      Delta_C_CV = NA_real_
    )
  }

  # Approach 2: Targeted 1-2 df clogit interaction tests on parsimonious (daily food + buildings) base
  if (all(c("prox_daily_z", "prox_buildings_z") %in% names(df_s))) {
    eval_loo_c <- function(rhs_str) {
      f_obj <- stats::as.formula(paste0("used ~ ", rhs_str, " + strata(Nome_clean) + cluster(Nome_clean)"))
      u_dogs <- sort(unique(df_s$Nome_clean))
      cs <- rep(NA_real_, length(u_dogs))
      for (k in seq_along(u_dogs)) {
        tr <- df_s[df_s$Nome_clean != u_dogs[k], , drop = FALSE]
        te <- df_s[df_s$Nome_clean == u_dogs[k], , drop = FALSE]
        mk <- tryCatch(survival::clogit(f_obj, data = tr, method = "efron"), error = function(e) NULL)
        if (is.null(mk)) next
        b <- stats::coef(mk)
        if (any(!is.finite(b))) next
        mm <- tryCatch(stats::model.matrix(stats::as.formula(paste0("~ ", rhs_str)), data = te), error = function(e) NULL)
        if (is.null(mm)) next
        mm <- mm[, names(b), drop = FALSE]
        lp <- as.numeric(mm %*% b)
        w_u <- exp(pmin(pmax(lp[te$used == 1L], -20), 20))
        w_a <- exp(pmin(pmax(lp[te$used == 0L], -20), 20))
        if (length(w_u) > 0L && length(w_a) > 0L) {
          cs[k] <- mean(vapply(w_u, function(wu) mean(wu > w_a) + 0.5 * mean(wu == w_a), numeric(1)))
        }
      }
      mean(cs, na.rm = TRUE)
    }

    base_rhs <- "prox_daily_z + prox_buildings_z"
    m_base <- tryCatch(
      survival::clogit(stats::as.formula(paste0("used ~ ", base_rhs, " + strata(Nome_clean) + cluster(Nome_clean)")),
                       data = df_s, method = "efron"),
      error = function(e) NULL
    )
    if (!is.null(m_base)) {
      aic_base <- stats::AIC(m_base)
      c_base   <- eval_loo_c(base_rhs)
      for (spec in list(
        list(rhs = paste0(base_rhs, " + prox_daily_z:is_male"),
             coef_nm = "prox_daily_z:is_male", lbl = "Daily food x Male (+1 df)"),
        list(rhs = paste0(base_rhs, " + prox_buildings_z:is_male"),
             coef_nm = "prox_buildings_z:is_male", lbl = "Buildings x Male (+1 df)"),
        list(rhs = paste0(base_rhs, " + prox_daily_z:is_male + prox_buildings_z:is_male"),
             coef_nm = NA_character_, lbl = "Daily food + Buildings x Male (+2 df)")
      )) {
        mi <- tryCatch(
          survival::clogit(stats::as.formula(paste0("used ~ ", spec$rhs, " + strata(Nome_clean) + cluster(Nome_clean)")),
                           data = df_s, method = "efron"),
          error = function(e) NULL
        )
        if (is.null(mi)) next
        daic <- round(stats::AIC(mi) - aic_base, 2)
        dc   <- round(eval_loo_c(spec$rhs) - c_base, 3)
        sm   <- summary(mi)$coefficients
        if (!is.na(spec$coef_nm) && spec$coef_nm %in% rownames(sm)) {
          est <- sm[spec$coef_nm, "coef"]
          se  <- sm[spec$coef_nm, "robust se"]
          pv  <- sm[spec$coef_nm, "Pr(>|z|)"]
          est_str <- sprintf("RSS ratio=%.2f [%.2f, %.2f]", exp(est), exp(est - 1.96 * se), exp(est + 1.96 * se))
          stat_str <- sprintf("z=%.2f", sm[spec$coef_nm, "z"])
        } else {
          lrt <- max(0, 2 * (mi$loglik[2] - m_base$loglik[2]))
          pv  <- stats::pchisq(lrt, df = 2L, lower.tail = FALSE)
          est_str <- sprintf("Joint +2 df vs base (C_CV=%.3f)", c_base + dc)
          stat_str <- sprintf("LRT=%.2f", lrt)
        }
        fine_sex_rows[[length(fine_sex_rows) + 1L]] <<- tibble::tibble(
          Window     = window_label,
          Approach   = "2. Targeted clogit interaction",
          Term       = spec$lbl,
          n_dogs     = sprintf("%d (%d F, %d M)", n_f + n_m, n_f, n_m),
          Estimate   = est_str,
          Statistic  = stat_str,
          p_value    = round(as.numeric(pv), 4),
          Delta_AIC  = daic,
          Delta_C_CV = dc
        )
      }
    }
  }
}

if (exists("rsf_corr_survey_df")) run_fine_sex_tests_s4(rsf_corr_survey_df, "Aligned (2024-2026)")
if (exists("rsf_corr_full_df"))   run_fine_sex_tests_s4(rsf_corr_full_df,   "Full period (2023-2026)")

fine_scale_sex_tbl <- if (length(fine_sex_rows) > 0L) dplyr::bind_rows(fine_sex_rows) else tibble::tibble()
if (nrow(fine_scale_sex_tbl) > 0L) {
  dir.create("out_csv", showWarnings = FALSE, recursive = TRUE)
  utils::write.csv(fine_scale_sex_tbl, "out_csv/table_fine_scale_sex.csv", row.names = FALSE)
}

.stage_new_objs <- unique(c(.stage_new_objs, "rsf_mcp_fit_tbl", "rdh_n10_ols_tbl", "rsf_univ_kde_tbl", "fine_scale_sex_tbl"))
save_stage_outputs("04_individual_rsf", .stage_new_objs)
