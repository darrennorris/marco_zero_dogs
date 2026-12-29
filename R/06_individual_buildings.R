# ==============================================================================
# 06_individual_buildings.R — Stage 6: Individual-Level Building Use & Fidelity
# UNIFAP Campus Marco Zero Free-Roaming Dogs Reproducible Pipeline (v24)
#
# Reads saved RDS bundles from Stages 01, 03, 04, and 05.
#
# Implements:
#   1. Option 1 (P1a): Non-parametric individual food-building use vs. matched
#      availability (campus-wide 18/67 and within-range 95% MCP + 50 m), with
#      overall, within-sex, and Male vs. Female Mann-Whitney U + 10,000-rep
#      bootstrap 95% CI comparisons, plus parsimonious 2-predictor P1b MCP check.
#   2. Option 2 (P2b mechanism): Primary-building fidelity, Shannon effective
#      number of buildings exp(H'), and cross-building overlap (food vs. no-food
#      primary building and Male vs. Female comparisons).
#   3. Option 3: Permanent-outlet vs. community-station specialization among
#      food-building users (2-row summary + non-parametric trait comparisons).
#   4. 2-panel Manuscript Figure 2 (A: P1a food-building use by sex vs. matched
#      availability, full period n = 37; B: P1b effort-adjusted 95% MCP vs.
#      body mass, n = 24) + aligned-window companion Figure_S9_P1a_aligned.png.
# ==============================================================================

source("R/00_helpers.R")
load_stage_rds("01_data_and_spatial")
load_stage_rds("03_quadrat_models")
load_stage_rds("04_individual_rsf")
load_stage_rds("05_building_models")

set.seed(20261225)

# Guard against sf attribute-constant warnings during spatial intersections
sf::st_agr(predios_classified)    <- "constant"
sf::st_agr(predios_all_survey_75) <- "constant"

# ==============================================================================
# 0. Non-Parametric Bootstrap & Hypothesis-Test Helpers (B = 10,000)
# ==============================================================================

fmt_p <- function(p) {
  dplyr::case_when(
    is.na(p)  ~ "NA",
    p < 0.001 ~ "< 0.001",
    TRUE      ~ sprintf("%.3f", p)
  )
}

# One-sample Wilcoxon signed-rank + 10,000-rep bootstrap CI for mean & median
one_sample_nonparam <- function(x, mu = 0, B = 10000L) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 2L) {
    return(tibble::tibble(
      n = n, mean = if (n == 1L) x else NA_real_,
      mean_ci_lo = NA_real_, mean_ci_hi = NA_real_,
      median = if (n == 1L) x else NA_real_,
      med_ci_lo = NA_real_, med_ci_hi = NA_real_,
      iqr_lo = NA_real_, iqr_hi = NA_real_,
      n_above_mu = sum(x > mu), pct_above_mu = if (n > 0L) 100 * mean(x > mu) else NA_real_,
      wilcox_V = NA_real_, wilcox_p = NA_real_, sign_p = NA_real_
    ))
  }

  idx <- matrix(sample.int(n, size = n * B, replace = TRUE), nrow = n, ncol = B)
  mat <- matrix(x[idx], nrow = n, ncol = B)
  b_means <- colMeans(mat)
  b_meds  <- apply(mat, 2L, stats::median)

  wt <- suppressWarnings(
    tryCatch(stats::wilcox.test(x, mu = mu, exact = FALSE), error = function(e) NULL)
  )
  nz <- x[x != mu]
  sp <- if (length(nz) >= 1L) {
    stats::binom.test(sum(nz > mu), length(nz), p = 0.5)$p.value
  } else {
    NA_real_
  }

  tibble::tibble(
    n            = n,
    mean         = mean(x),
    mean_ci_lo   = unname(stats::quantile(b_means, 0.025)),
    mean_ci_hi   = unname(stats::quantile(b_means, 0.975)),
    median       = stats::median(x),
    med_ci_lo    = unname(stats::quantile(b_meds, 0.025)),
    med_ci_hi    = unname(stats::quantile(b_meds, 0.975)),
    iqr_lo       = unname(stats::quantile(x, 0.25)),
    iqr_hi       = unname(stats::quantile(x, 0.75)),
    n_above_mu   = sum(x > mu),
    pct_above_mu = 100 * mean(x > mu),
    wilcox_V     = if (!is.null(wt)) unname(as.numeric(wt$statistic)) else NA_real_,
    wilcox_p     = if (!is.null(wt)) as.numeric(wt$p.value) else NA_real_,
    sign_p       = sp
  )
}

# Two-sample Mann-Whitney U + 10,000-rep stratified bootstrap CI on (grp1 - grp2)
two_sample_nonparam <- function(x1, x2, grp1_lbl = "Male", grp2_lbl = "Female", B = 10000L) {
  x1 <- x1[is.finite(x1)]
  x2 <- x2[is.finite(x2)]
  n1 <- length(x1); n2 <- length(x2)
  if (n1 < 2L || n2 < 2L) {
    return(tibble::tibble(
      group_1 = grp1_lbl, n_1 = n1, mean_1 = if (n1 > 0L) mean(x1) else NA_real_, med_1 = if (n1 > 0L) stats::median(x1) else NA_real_,
      group_2 = grp2_lbl, n_2 = n2, mean_2 = if (n2 > 0L) mean(x2) else NA_real_, med_2 = if (n2 > 0L) stats::median(x2) else NA_real_,
      diff_mean = NA_real_, diff_mean_lo = NA_real_, diff_mean_hi = NA_real_,
      diff_med  = NA_real_, diff_med_lo  = NA_real_, diff_med_hi  = NA_real_,
      mw_W = NA_real_, mw_p = NA_real_
    ))
  }

  idx1 <- matrix(sample.int(n1, size = n1 * B, replace = TRUE), nrow = n1, ncol = B)
  idx2 <- matrix(sample.int(n2, size = n2 * B, replace = TRUE), nrow = n2, ncol = B)
  m1   <- matrix(x1[idx1], nrow = n1, ncol = B)
  m2   <- matrix(x2[idx2], nrow = n2, ncol = B)

  d_mean <- colMeans(m1) - colMeans(m2)
  d_med  <- apply(m1, 2L, stats::median) - apply(m2, 2L, stats::median)

  wt <- suppressWarnings(
    tryCatch(stats::wilcox.test(x1, x2, exact = FALSE), error = function(e) NULL)
  )

  tibble::tibble(
    group_1      = grp1_lbl,
    n_1          = n1,
    mean_1       = mean(x1),
    med_1        = stats::median(x1),
    group_2      = grp2_lbl,
    n_2          = n2,
    mean_2       = mean(x2),
    med_2        = stats::median(x2),
    diff_mean    = mean(x1) - mean(x2),
    diff_mean_lo = unname(stats::quantile(d_mean, 0.025)),
    diff_mean_hi = unname(stats::quantile(d_mean, 0.975)),
    diff_med     = stats::median(x1) - stats::median(x2),
    diff_med_lo  = unname(stats::quantile(d_med, 0.025)),
    diff_med_hi  = unname(stats::quantile(d_med, 0.975)),
    mw_W         = if (!is.null(wt)) unname(as.numeric(wt$statistic)) else NA_real_,
    mw_p         = if (!is.null(wt)) as.numeric(wt$p.value) else NA_real_
  )
}

# ==============================================================================
# 1. Campus-Wide & Within-Range (95% MCP + 50 m) Matched Building Availability
# ==============================================================================

bldg_meta <- predios_classified |>
  sf::st_drop_geometry() |>
  dplyr::select(
    building_id, bldg_area_m2, corridor_equiv_km,
    has_food, has_dw_comm_feeder, has_perm_outlet,
    n_dw_comm_feeders, n_perm_outlets, n_food_sources
  ) |>
  dplyr::mutate(
    food_class = dplyr::case_when(
      has_dw_comm_feeder & has_perm_outlet  ~ "Both",
      has_perm_outlet & !has_dw_comm_feeder ~ "Permanent only",
      has_dw_comm_feeder & !has_perm_outlet ~ "Community only",
      TRUE                                  ~ "No food"
    )
  )

n_matched_bldgs   <- nrow(bldg_meta)
pi_campus_any     <- mean(bldg_meta$has_food)
pi_campus_any_exp <- sum(bldg_meta$has_food * bldg_meta$corridor_equiv_km, na.rm = TRUE) /
  sum(bldg_meta$corridor_equiv_km, na.rm = TRUE)
pi_campus_comm    <- mean(bldg_meta$has_dw_comm_feeder)
pi_campus_perm    <- mean(bldg_meta$has_perm_outlet)

mcp_geoms <- mcp_full_obj$mcp
mcp_avail_tbl <- purrr::map_dfr(seq_len(nrow(mcp_geoms)), function(i) {
  buf50 <- sf::st_buffer(mcp_geoms$geom95[i], dist = 50)
  hits  <- sf::st_intersects(buf50, sf::st_geometry(predios_classified))[[1]]
  n_av  <- length(hits)
  tibble::tibble(
    Nome_clean    = mcp_geoms$Nome_clean[i],
    n_avail_mcp50 = n_av,
    pi_mcp50_any  = if (n_av > 0L) mean(predios_classified$has_food[hits]) else NA_real_,
    pi_mcp50_comm = if (n_av > 0L) mean(predios_classified$has_dw_comm_feeder[hits]) else NA_real_,
    pi_mcp50_perm = if (n_av > 0L) mean(predios_classified$has_perm_outlet[hits]) else NA_real_
  )
})

dog_catalog <- animais |>
  dplyr::filter(espécie == "Canis familiaris") |>
  dplyr::select(Nome_clean, sex_cat, peso_kg, age_class) |>
  dplyr::distinct(Nome_clean, .keep_all = TRUE)

compute_reloc_metrics <- function(dog_sf) {
  df <- dog_sf |>
    dplyr::filter(espécie == "Canis familiaris") |>
    dplyr::mutate(
      utm_x = sf::st_coordinates(geometry)[, 1],
      utm_y = sf::st_coordinates(geometry)[, 2]
    ) |>
    sf::st_drop_geometry() |>
    dplyr::arrange(Nome_clean, date_clean)

  df |>
    dplyr::group_by(Nome_clean) |>
    dplyr::summarise(
      n_total_sightings = dplyr::n(),
      sex_reg = {
        tb <- table(sex, useNA = "no")
        if (length(tb) == 0L) NA_character_ else names(which.max(tb))
      },
      med_reloc_m = {
        if (dplyr::n() < 2L) {
          NA_real_
        } else {
          dx <- diff(utm_x); dy <- diff(utm_y)
          stats::median(sqrt(dx^2 + dy^2), na.rm = TRUE)
        }
      },
      .groups = "drop"
    )
}

# ==============================================================================
# 2. Core Per-Dog Building-Use Table Builder (< 5 m of 67 Matched Buildings)
# ==============================================================================

build_dog_building_table <- function(dog_sf, period_label) {
  dogs_only <- dog_sf |> dplyr::filter(espécie == "Canis familiaris")
  reloc_tbl <- compute_reloc_metrics(dogs_only)

  near_idx  <- sf::st_nearest_feature(dogs_only, predios_all_survey_75)
  near_dist <- as.numeric(
    sf::st_distance(dogs_only, predios_all_survey_75[near_idx, ], by_element = TRUE)
  )

  dogs_lt5 <- dogs_only |>
    dplyr::mutate(
      building_id    = predios_all_survey_75$building_id[near_idx],
      dist_to_bldg_m = near_dist
    ) |>
    sf::st_drop_geometry() |>
    dplyr::filter(dist_to_bldg_m < 5.0, building_id %in% bldg_meta$building_id) |>
    dplyr::left_join(bldg_meta, by = "building_id")

  dog_bldg_counts <- dogs_lt5 |>
    dplyr::count(Nome_clean, building_id, has_food, has_dw_comm_feeder, has_perm_outlet, name = "n_obs_bldg") |>
    dplyr::arrange(Nome_clean, dplyr::desc(n_obs_bldg), building_id)

  fidelity_tbl <- dog_bldg_counts |>
    dplyr::group_by(Nome_clean) |>
    dplyr::summarise(
      n_bldg_obs         = sum(n_obs_bldg),
      n_bldg_total       = dplyr::n(),
      n_bldg_food        = sum(has_food),
      n_bldg_nofood      = sum(!has_food),
      primary_bldg_id    = building_id[1],
      primary_bldg_obs   = n_obs_bldg[1],
      primary_fidelity   = n_obs_bldg[1] / sum(n_obs_bldg),
      primary_has_food   = has_food[1],
      primary_has_comm   = has_dw_comm_feeder[1],
      primary_has_perm   = has_perm_outlet[1],
      shannon_H          = {
        p <- n_obs_bldg / sum(n_obs_bldg)
        -sum(p * log(p))
      },
      eff_n_bldg         = exp(shannon_H),
      visited_both_types = (n_bldg_food > 0L) & (n_bldg_nofood > 0L),
      .groups = "drop"
    )

  comp_tbl <- dogs_lt5 |>
    dplyr::group_by(Nome_clean) |>
    dplyr::summarise(
      n_food_obs      = sum(has_food),
      n_nofood_obs    = sum(!has_food),
      n_comm_obs      = sum(has_dw_comm_feeder),
      n_perm_obs      = sum(has_perm_outlet),
      n_comm_only_obs = sum(has_dw_comm_feeder & !has_perm_outlet),
      n_perm_only_obs = sum(has_perm_outlet & !has_dw_comm_feeder),
      n_both_food_obs = sum(has_dw_comm_feeder & has_perm_outlet),
      .groups = "drop"
    )

  per_dog <- fidelity_tbl |>
    dplyr::left_join(comp_tbl, by = "Nome_clean") |>
    dplyr::left_join(reloc_tbl, by = "Nome_clean") |>
    dplyr::left_join(dog_catalog, by = "Nome_clean") |>
    dplyr::left_join(mcp_avail_tbl, by = "Nome_clean") |>
    dplyr::left_join(
      hr_n5 |> dplyr::select(Nome_clean, mcp95_ha, mcp50_ha, log_mcp95, n_quadrats),
      by = "Nome_clean"
    ) |>
    dplyr::mutate(
      period    = period_label,
      sex_final = factor(dplyr::coalesce(sex_cat, sex_reg), levels = c("Female", "Male")),
      o_any  = n_food_obs / n_bldg_obs,
      o_comm = n_comm_obs / n_bldg_obs,
      o_perm = n_perm_obs / n_bldg_obs,
      pi_campus_any     = pi_campus_any,
      pi_campus_any_exp = pi_campus_any_exp,
      pi_campus_comm    = pi_campus_comm,
      pi_campus_perm    = pi_campus_perm,
      d_campus_any      = o_any  - pi_campus_any,
      d_campus_any_exp  = o_any  - pi_campus_any_exp,
      d_campus_comm     = o_comm - pi_campus_comm,
      d_campus_perm     = o_perm - pi_campus_perm,
      w_campus_any      = o_any  / pi_campus_any,
      w_campus_any_exp  = o_any  / pi_campus_any_exp,
      w_campus_comm     = o_comm / pi_campus_comm,
      w_campus_perm     = o_perm / pi_campus_perm,
      d_mcp50_any  = dplyr::if_else(n_avail_mcp50 >= 2L, o_any  - pi_mcp50_any,  NA_real_),
      d_mcp50_comm = dplyr::if_else(n_avail_mcp50 >= 2L, o_comm - pi_mcp50_comm, NA_real_),
      d_mcp50_perm = dplyr::if_else(n_avail_mcp50 >= 2L, o_perm - pi_mcp50_perm, NA_real_),
      w_mcp50_any  = dplyr::if_else(n_avail_mcp50 >= 2L & pi_mcp50_any  > 0, o_any  / pi_mcp50_any,  NA_real_),
      w_mcp50_comm = dplyr::if_else(n_avail_mcp50 >= 2L & pi_mcp50_comm > 0, o_comm / pi_mcp50_comm, NA_real_),
      w_mcp50_perm = dplyr::if_else(n_avail_mcp50 >= 2L & pi_mcp50_perm > 0, o_perm / pi_mcp50_perm, NA_real_),
      prop_perm_of_food = dplyr::if_else(n_food_obs > 0L, n_perm_obs / n_food_obs, NA_real_),
      prop_comm_of_food = dplyr::if_else(n_food_obs > 0L, n_comm_obs / n_food_obs, NA_real_),
      food_specialist_group = dplyr::case_when(
        n_food_obs == 0L         ~ "No food-building sightings",
        prop_perm_of_food >= 0.5 ~ "Permanent-outlet focused",
        TRUE                     ~ "Community-station focused"
      ),
      pure_specialist_class = dplyr::case_when(
        n_food_obs == 0L                                                    ~ "No food-building sightings",
        n_perm_obs > 0L & n_comm_only_obs == 0L & n_both_food_obs == 0L     ~ "Permanent-only (100%)",
        n_comm_obs > 0L & n_perm_obs == 0L                                  ~ "Community-only (100%)",
        n_both_food_obs > 0L & n_comm_only_obs == 0L & n_perm_only_obs == 0L ~ "Dual-source buildings only",
        TRUE                                                                ~ "Mixed across distinct buildings (permanent + community)"
      )
    )

  list(
    period_label    = period_label,
    n_total_obs     = nrow(dogs_only),
    n_lt5_obs       = nrow(dogs_lt5),
    pct_lt5_obs     = 100 * nrow(dogs_lt5) / nrow(dogs_only),
    dogs_lt5        = dogs_lt5,
    dog_bldg_counts = dog_bldg_counts,
    per_dog         = per_dog
  )
}

ind_bldg_survey <- build_dog_building_table(sightings_survey_win, "Food-Mapping Window (Oct 2024-Jan 2026)")
ind_bldg_full   <- build_dog_building_table(sightings_campus,     "Full Period (Aug 2023-Nov 2026)")

# ==============================================================================
# 3. OPTION 1 (P1a): Non-Parametric Food-Building Selection (Overall + By Sex)
# ==============================================================================

run_p1a_suite <- function(per_dog_df, period_lbl, min_obs_vec = c(2L, 5L, 10L), B = 10000L) {
  overall_rows  <- list()
  sex_comp_rows <- list()

  metric_specs <- list(
    list(lbl = "Any food (campus 26.9%)", d_col = "d_campus_any", w_col = "w_campus_any", o_col = "o_any"),
    list(lbl = sprintf("Any food (campus exposure-weighted %.1f%%)", 100 * pi_campus_any_exp), d_col = "d_campus_any_exp", w_col = "w_campus_any_exp", o_col = "o_any"),
    list(lbl = "Community station (campus 23.9%)", d_col = "d_campus_comm", w_col = "w_campus_comm", o_col = "o_comm"),
    list(lbl = "Permanent outlet (campus 7.5%)", d_col = "d_campus_perm", w_col = "w_campus_perm", o_col = "o_perm"),
    list(lbl = "Any food (within 95% MCP+50 m)", d_col = "d_mcp50_any", w_col = "w_mcp50_any", o_col = "o_any")
  )

  for (m_th in min_obs_vec) {
    sub   <- per_dog_df |> dplyr::filter(n_bldg_obs >= m_th)
    sub_f <- sub |> dplyr::filter(sex_final == "Female")
    sub_m <- sub |> dplyr::filter(sex_final == "Male")

    for (ms in metric_specs) {
      for (g_lbl in c("All dogs", "Female", "Male")) {
        df_g <- switch(g_lbl,
          "All dogs" = sub,
          "Female"   = sub_f,
          "Male"     = sub_m
        )
        res_d <- one_sample_nonparam(df_g[[ms$d_col]], mu = 0, B = B)
        res_w <- one_sample_nonparam(df_g[[ms$w_col]], mu = 1, B = B)
        res_o <- one_sample_nonparam(df_g[[ms$o_col]], mu = 0, B = B)

        overall_rows[[length(overall_rows) + 1L]] <- tibble::tibble(
          Period       = period_lbl,
          Min_Obs      = sprintf(">=%d", m_th),
          Benchmark    = ms$lbl,
          Group        = g_lbl,
          n_dogs       = res_d$n,
          Obs_Mean     = round(res_o$mean, 3),
          Obs_Med      = round(res_o$median, 3),
          Excess_Mean  = round(res_d$mean, 3),
          Excess_CI95  = sprintf("[%.3f, %.3f]", res_d$mean_ci_lo, res_d$mean_ci_hi),
          Excess_Med   = round(res_d$median, 3),
          Manly_w_Mean = round(res_w$mean, 2),
          Manly_w_CI95 = sprintf("[%.2f, %.2f]", res_w$mean_ci_lo, res_w$mean_ci_hi),
          Manly_w_Med  = round(res_w$median, 2),
          Pct_Above_Pi = round(res_d$pct_above_mu, 1),
          Wilcox_V     = round(res_d$wilcox_V, 1),
          Wilcox_p     = fmt_p(res_d$wilcox_p),
          Sign_p       = fmt_p(res_d$sign_p)
        )
      }

      comp_d <- two_sample_nonparam(sub_m[[ms$d_col]], sub_f[[ms$d_col]], "Male", "Female", B = B)
      comp_w <- two_sample_nonparam(sub_m[[ms$w_col]], sub_f[[ms$w_col]], "Male", "Female", B = B)

      sex_comp_rows[[length(sex_comp_rows) + 1L]] <- tibble::tibble(
        Period          = period_lbl,
        Min_Obs         = sprintf(">=%d", m_th),
        Benchmark       = ms$lbl,
        n_Male          = comp_d$n_1,
        n_Female        = comp_d$n_2,
        Male_Excess     = round(comp_d$mean_1, 3),
        Female_Excess   = round(comp_d$mean_2, 3),
        Diff_Mean_M_F   = round(comp_d$diff_mean, 3),
        Diff_Mean_CI95  = sprintf("[%.3f, %.3f]", comp_d$diff_mean_lo, comp_d$diff_mean_hi),
        Diff_Med_M_F    = round(comp_d$diff_med, 3),
        Diff_Med_CI95   = sprintf("[%.3f, %.3f]", comp_d$diff_med_lo, comp_d$diff_med_hi),
        MW_W            = round(comp_d$mw_W, 1),
        MW_p            = fmt_p(comp_d$mw_p),
        Manly_Diff_M_F  = round(comp_w$diff_mean, 2),
        Manly_Diff_CI95 = sprintf("[%.2f, %.2f]", comp_w$diff_mean_lo, comp_w$diff_mean_hi)
      )
    }
  }

  list(
    overall_tbl  = dplyr::bind_rows(overall_rows),
    sex_comp_tbl = dplyr::bind_rows(sex_comp_rows)
  )
}

# Sub-stage profiling split: after RDS load & spatial prep, before 10,000-rep bootstrap suites
if (exists(".mark_stage_split", mode = "function")) {
  .mark_stage_split(
    "6a. RDS Load & Per-Dog Building Prep",
    "6b. 10,000-Rep Bootstraps, Fidelity & Specialization"
  )
}

p1a_survey <- run_p1a_suite(ind_bldg_survey$per_dog, "Food-Mapping Window", c(2L, 5L, 10L))
p1a_full   <- run_p1a_suite(ind_bldg_full$per_dog,   "Full Period",         c(2L, 5L, 10L))

p1a_overall_tbl  <- dplyr::bind_rows(p1a_survey$overall_tbl,  p1a_full$overall_tbl)
p1a_sex_comp_tbl <- dplyr::bind_rows(p1a_survey$sex_comp_tbl, p1a_full$sex_comp_tbl)

# ==============================================================================
# 4. OPTION 1b (P1b): Parsimonious 2-Predictor MCP Models (n = 24 & >=5)
# ==============================================================================

run_p1b_parsimonious <- function(hr_df, per_dog_df, subset_lbl) {
  df <- hr_df |>
    dplyr::left_join(
      per_dog_df |> dplyr::select(Nome_clean, n_bldg_obs, o_any, n_bldg_total, primary_fidelity),
      by = "Nome_clean"
    ) |>
    dplyr::filter(!is.na(o_any), n_bldg_obs >= 2L)

  if (nrow(df) < 8L) return(NULL)

  m_food  <- stats::lm(log_mcp95 ~ o_any + log_nobs, data = df)
  m_nbld  <- stats::lm(log_mcp95 ~ n_bldg_total + log_nobs, data = df)
  m_eff   <- stats::lm(log_mcp95 ~ log_nobs, data = df)
  sp_food <- suppressWarnings(stats::cor.test(df$o_any, stats::residuals(m_eff), method = "spearman"))
  sp_nbld <- suppressWarnings(stats::cor.test(df$n_bldg_total, stats::residuals(m_eff), method = "spearman"))

  tidy_one <- function(mod, pred_term, model_lbl, sp_obj) {
    s  <- summary(mod)
    tb <- broom::tidy(mod, conf.int = TRUE) |> dplyr::filter(term == pred_term)
    tibble::tibble(
      Subset       = subset_lbl,
      Model        = model_lbl,
      n_dogs       = nrow(df),
      Term         = pred_term,
      Beta         = round(tb$estimate, 3),
      CI_95        = sprintf("[%.3f, %.3f]", tb$conf.low, tb$conf.high),
      p_OLS        = fmt_p(tb$p.value),
      Adj_R2       = round(s$adj.r.squared, 3),
      Spearman_rho = round(unname(as.numeric(sp_obj$estimate)), 3),
      Spearman_p   = fmt_p(sp_obj$p.value)
    )
  }

  dplyr::bind_rows(
    tidy_one(m_food, "o_any",        "log(95% MCP) ~ prop_food_bldg + log(n_obs)", sp_food),
    tidy_one(m_nbld, "n_bldg_total", "log(95% MCP) ~ n_bldg_total + log(n_obs)",   sp_nbld)
  )
}

p1b_parsimonious_tbl <- dplyr::bind_rows(
  run_p1b_parsimonious(hr_n10, ind_bldg_full$per_dog,   "Primary >=10 sightings (Full-period bldg use)"),
  run_p1b_parsimonious(hr_n10, ind_bldg_survey$per_dog, "Primary >=10 sightings (Food-mapping bldg use)"),
  run_p1b_parsimonious(hr_n5,  ind_bldg_full$per_dog,   "Sensitivity >=5 sightings (Full-period bldg use)"),
  run_p1b_parsimonious(hr_n5,  ind_bldg_survey$per_dog, "Sensitivity >=5 sightings (Food-mapping bldg use)")
)

# ==============================================================================
# 5. OPTION 2 (P2b Mechanism): Primary-Building Fidelity & Cross-Building Overlap
# ==============================================================================

run_option2_fidelity <- function(per_dog_df, period_lbl, min_obs = 5L, B = 10000L) {
  sub <- per_dog_df |> dplyr::filter(n_bldg_obs >= min_obs)
  if (nrow(sub) < 4L) return(NULL)

  overlap_dist <- tibble::tibble(
    Period           = period_lbl,
    Min_Obs          = sprintf(">=%d", min_obs),
    n_dogs           = nrow(sub),
    n_1_bldg         = sum(sub$n_bldg_total == 1L),
    pct_1_bldg       = round(100 * mean(sub$n_bldg_total == 1L), 1),
    n_2_bldgs        = sum(sub$n_bldg_total == 2L),
    pct_2_bldgs      = round(100 * mean(sub$n_bldg_total == 2L), 1),
    n_3plus_bldgs    = sum(sub$n_bldg_total >= 3L),
    pct_3plus_bldgs  = round(100 * mean(sub$n_bldg_total >= 3L), 1),
    pct_both_food_no = round(100 * mean(sub$visited_both_types), 1),
    med_fidelity     = round(stats::median(sub$primary_fidelity), 3),
    iqr_fidelity     = sprintf("%.3f-%.3f", stats::quantile(sub$primary_fidelity, 0.25), stats::quantile(sub$primary_fidelity, 0.75)),
    med_eff_n_bldg   = round(stats::median(sub$eff_n_bldg), 2),
    med_unique_bldgs = stats::median(sub$n_bldg_total),
    pct_primary_food = round(100 * mean(sub$primary_has_food), 1)
  )

  compare_pair <- function(df_a, df_b, lbl_a, lbl_b, contrast_lbl) {
    purrr::map_dfr(
      list(
        list(col = "primary_fidelity", name = "Primary-building fidelity (prop)"),
        list(col = "eff_n_bldg",       name = "Effective buildings exp(H')"),
        list(col = "n_bldg_total",     name = "Unique matched buildings visited")
      ),
      function(m) {
        r <- two_sample_nonparam(df_a[[m$col]], df_b[[m$col]], lbl_a, lbl_b, B = B)
        tibble::tibble(
          Period    = period_lbl,
          Min_Obs   = sprintf(">=%d", min_obs),
          Contrast  = contrast_lbl,
          Metric    = m$name,
          n_A       = r$n_1,
          Med_A     = round(r$med_1, 3),
          Mean_A    = round(r$mean_1, 3),
          n_B       = r$n_2,
          Med_B     = round(r$med_2, 3),
          Mean_B    = round(r$mean_2, 3),
          Diff_Mean = round(r$diff_mean, 3),
          Diff_CI95 = sprintf("[%.3f, %.3f]", r$diff_mean_lo, r$diff_mean_hi),
          MW_W      = round(r$mw_W, 1),
          MW_p      = fmt_p(r$mw_p)
        )
      }
    )
  }

  comp_tbl <- dplyr::bind_rows(
    compare_pair(
      sub |> dplyr::filter(primary_has_food),
      sub |> dplyr::filter(!primary_has_food),
      "Primary = Food", "Primary = No food",
      "Primary building: Food vs. No food"
    ),
    compare_pair(
      sub |> dplyr::filter(sex_final == "Male"),
      sub |> dplyr::filter(sex_final == "Female"),
      "Male", "Female",
      "Sex: Male vs. Female"
    )
  )

  list(overlap_dist = overlap_dist, comp_tbl = comp_tbl)
}

opt2_surv_5 <- run_option2_fidelity(ind_bldg_survey$per_dog, "Food-Mapping Window", min_obs = 5L)
opt2_surv_2 <- run_option2_fidelity(ind_bldg_survey$per_dog, "Food-Mapping Window", min_obs = 2L)
opt2_full_5 <- run_option2_fidelity(ind_bldg_full$per_dog,   "Full Period",         min_obs = 5L)
opt2_full_2 <- run_option2_fidelity(ind_bldg_full$per_dog,   "Full Period",         min_obs = 2L)

opt2_overlap_tbl <- dplyr::bind_rows(
  opt2_surv_5$overlap_dist, opt2_surv_2$overlap_dist,
  opt2_full_5$overlap_dist, opt2_full_2$overlap_dist
)
opt2_comp_tbl <- dplyr::bind_rows(
  opt2_surv_5$comp_tbl, opt2_surv_2$comp_tbl,
  opt2_full_5$comp_tbl, opt2_full_2$comp_tbl
)

# ==============================================================================
# 6. OPTION 3: Permanent-Outlet vs. Community-Station Specialization
# ==============================================================================

run_option3_specialization <- function(per_dog_df, period_lbl, min_food_obs = 2L, B = 10000L) {
  sub <- per_dog_df |> dplyr::filter(n_food_obs >= min_food_obs)
  if (nrow(sub) < 4L) return(NULL)

  grp_summary <- sub |>
    dplyr::group_by(food_specialist_group) |>
    dplyr::summarise(
      Period        = period_lbl,
      Min_Food_Obs  = sprintf(">=%d", min_food_obs),
      n_dogs        = dplyr::n(),
      n_Male        = sum(sex_final == "Male", na.rm = TRUE),
      n_Female      = sum(sex_final == "Female", na.rm = TRUE),
      med_mcp95_ha  = round(stats::median(mcp95_ha, na.rm = TRUE), 2),
      med_reloc_m   = round(stats::median(med_reloc_m, na.rm = TRUE), 1),
      med_peso_kg   = round(stats::median(peso_kg, na.rm = TRUE), 1),
      med_fidelity  = round(stats::median(primary_fidelity, na.rm = TRUE), 3),
      med_prop_perm = round(stats::median(prop_perm_of_food, na.rm = TRUE), 3),
      .groups = "drop"
    ) |>
    dplyr::relocate(Period, Min_Food_Obs)

  pure_counts <- sub |>
    dplyr::count(pure_specialist_class, name = "n_dogs") |>
    dplyr::mutate(
      Period       = period_lbl,
      Min_Food_Obs = sprintf(">=%d", min_food_obs),
      Pct          = round(100 * n_dogs / sum(n_dogs), 1)
    ) |>
    dplyr::relocate(Period, Min_Food_Obs)

  df_perm <- sub |> dplyr::filter(food_specialist_group == "Permanent-outlet focused")
  df_comm <- sub |> dplyr::filter(food_specialist_group == "Community-station focused")

  trait_comp <- purrr::map_dfr(
    list(
      list(col = "mcp95_ha",         name = "95% MCP area (ha)"),
      list(col = "med_reloc_m",      name = "Median consecutive relocation (m)"),
      list(col = "peso_kg",          name = "Body mass (kg)"),
      list(col = "primary_fidelity", name = "Primary-building fidelity")
    ),
    function(tr) {
      r <- two_sample_nonparam(df_perm[[tr$col]], df_comm[[tr$col]], "Permanent", "Community", B = B)
      tibble::tibble(
        Period    = period_lbl,
        Min_Food  = sprintf(">=%d", min_food_obs),
        Trait     = tr$name,
        n_Perm    = r$n_1,
        Med_Perm  = round(r$med_1, 2),
        n_Comm    = r$n_2,
        Med_Comm  = round(r$med_2, 2),
        Diff_Mean = round(r$diff_mean, 2),
        Diff_CI95 = sprintf("[%.2f, %.2f]", r$diff_mean_lo, r$diff_mean_hi),
        MW_W      = round(r$mw_W, 1),
        MW_p      = fmt_p(r$mw_p)
      )
    }
  )

  sex_tab <- table(
    factor(sub$food_specialist_group, levels = c("Permanent-outlet focused", "Community-station focused")),
    sub$sex_final
  )
  fisher_p <- tryCatch(stats::fisher.test(sex_tab)$p.value, error = function(e) NA_real_)
  sex_fisher <- tibble::tibble(
    Period    = period_lbl,
    Min_Food  = sprintf(">=%d", min_food_obs),
    Trait     = "Sex ratio (Male:Female, Fisher exact)",
    n_Perm    = sum(sex_tab[1, ]),
    Med_Perm  = NA_real_,
    n_Comm    = sum(sex_tab[2, ]),
    Med_Comm  = NA_real_,
    Diff_Mean = NA_real_,
    Diff_CI95 = sprintf("Perm %dM:%dF vs Comm %dM:%dF", sex_tab[1, "Male"], sex_tab[1, "Female"], sex_tab[2, "Male"], sex_tab[2, "Female"]),
    MW_W      = NA_real_,
    MW_p      = fmt_p(fisher_p)
  )

  list(
    grp_summary = grp_summary,
    pure_counts = pure_counts,
    trait_comp  = dplyr::bind_rows(trait_comp, sex_fisher)
  )
}

opt3_surv_2 <- run_option3_specialization(ind_bldg_survey$per_dog, "Food-Mapping Window", min_food_obs = 2L)
opt3_full_2 <- run_option3_specialization(ind_bldg_full$per_dog,   "Full Period",         min_food_obs = 2L)

opt3_summary_tbl <- dplyr::bind_rows(opt3_surv_2$grp_summary, opt3_full_2$grp_summary)
opt3_pure_tbl    <- dplyr::bind_rows(opt3_surv_2$pure_counts, opt3_full_2$pure_counts)
opt3_comp_tbl    <- dplyr::bind_rows(opt3_surv_2$trait_comp,  opt3_full_2$trait_comp)

# ==============================================================================
# 7. MANUSCRIPT FIGURE 2 (2-Panel A|B, Single Merged Sex Legend) & Fig. S9
# ==============================================================================

build_fig2_two_panel <- function(per_dog_df, out_png, min_obs = 5L, period_subtitle = "Full period (2023-2026)") {
  df_a <- per_dog_df |>
    dplyr::filter(n_bldg_obs >= min_obs, !is.na(sex_final))

  sum_a <- df_a |>
    dplyr::group_by(sex_final) |>
    dplyr::group_modify(~ {
      r <- one_sample_nonparam(.x$o_any, mu = pi_campus_any, B = 10000L)
      tibble::tibble(
        n        = r$n,
        mean_o   = r$mean,
        ci_lo    = r$mean_ci_lo,
        ci_hi    = r$mean_ci_hi,
        wilcox_p = fmt_p(r$wilcox_p)
      )
    }) |>
    dplyr::ungroup() |>
    dplyr::mutate(
      x_lbl = sprintf("%s\n(n = %d)", as.character(sex_final), n)
    )

  x_map <- stats::setNames(sum_a$x_lbl, as.character(sum_a$sex_final))
  df_a  <- df_a |> dplyr::mutate(x_lbl = factor(x_map[as.character(sex_final)], levels = sum_a$x_lbl))
  sum_a <- sum_a |> dplyr::mutate(x_lbl = factor(x_lbl, levels = sum_a$x_lbl))

  mw_ab <- two_sample_nonparam(
    df_a$o_any[df_a$sex_final == "Male"],
    df_a$o_any[df_a$sex_final == "Female"],
    "Male", "Female", B = 10000L
  )

  # Suppress legend on Panel A so Panel B supplies one unified bottom Sex legend
  p_a <- ggplot(df_a, aes(x = x_lbl, y = o_any, color = sex_final, shape = sex_final)) +
    geom_jitter(width = 0.14, height = 0, size = 2.6, alpha = 0.72, show.legend = FALSE) +
    geom_hline(yintercept = pi_campus_any, linetype = "dashed", color = "grey30", linewidth = 0.75) +
    geom_pointrange(
      data = sum_a,
      aes(x = x_lbl, y = mean_o, ymin = ci_lo, ymax = ci_hi, color = sex_final),
      inherit.aes = FALSE,
      position = position_nudge(x = 0.24),
      linewidth = 0.9, size = 0.75, show.legend = FALSE
    ) +
    annotate(
      "text",
      x = Inf, y = pi_campus_any + 0.035,
      hjust = 1.03,
      label = sprintf("Matched availability: %.1f%% (18/67 buildings)", 100 * pi_campus_any),
      size = 3.1, color = "grey25", fontface = "italic"
    ) +
    scale_x_discrete() +
    scale_y_continuous(
      labels = scales::percent_format(accuracy = 1),
      limits = c(0, 1.05),
      breaks = seq(0, 1, by = 0.2)
    ) +
    scale_color_manual(values = pal_sex, name = "Sex") +
    scale_shape_manual(values = c("Female" = 16, "Male" = 17), name = "Sex") +
    labs(
      x = "Dog sex",
      y = "Sightings < 5 m at food-associated buildings (%)",
      subtitle = sprintf("%s (>=%d bldg sightings; M vs. F p = %s)", period_subtitle, min_obs, fmt_p(mw_ab$mw_p))
    ) +
    theme_peerj(base_size = 11.5) +
    theme(plot.subtitle = element_text(size = 9.5, color = "grey30"))

  # Panel B: Retained effort-adjusted 95% MCP vs. body mass by sex (n = 24)
  lm_fig2b <- stats::lm(log_mcp95 ~ sex_final + peso_kg + log_nobs, data = hr_n10)
  mean_log_nobs <- mean(hr_n10$log_nobs, na.rm = TRUE)
  hr_n10_adj <- hr_n10 |>
    dplyr::mutate(
      log_mcp95_adj = stats::predict(lm_fig2b, newdata = dplyr::mutate(hr_n10, log_nobs = mean_log_nobs)) +
        stats::residuals(lm_fig2b)
    )

  p_b <- ggplot(hr_n10_adj, aes(x = peso_kg, y = log_mcp95_adj, color = sex_final, fill = sex_final, shape = sex_final)) +
    geom_smooth(method = "lm", se = TRUE, alpha = 0.16, linetype = "dashed", linewidth = 0.9) +
    geom_point(size = 2.6, alpha = 0.9) +
    scale_x_continuous(breaks = scales::pretty_breaks(n = 6), expand = expansion(mult = c(0.06, 0.06))) +
    scale_color_manual(values = pal_sex, name = "Sex") +
    scale_fill_manual(values = pal_sex, name = "Sex") +
    scale_shape_manual(values = c("Female" = 16, "Male" = 17), name = "Sex") +
    labs(
      x = "Visually estimated body mass (kg)",
      y = "Effort-adjusted log 95% MCP area\n(log ha; centered at mean log sightings)",
      subtitle = sprintf("Space-use extent (>=10 sightings, n = %d)", nrow(hr_n10_adj))
    ) +
    theme_peerj(base_size = 11.5) +
    theme(plot.subtitle = element_text(size = 9.5, color = "grey30"))

  fig_comb <- (p_a | p_b) +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(tag_levels = "A") &
    theme(legend.position = "bottom")

  ggsave(
    filename = out_png,
    plot     = fig_comb,
    width    = 11.5,
    height   = 5.4,
    units    = "in",
    dpi      = 300,
    bg       = "white"
  )
  fig_comb
}

# Supplemental S1 companion: Single-panel aligned food-mapping window P1a (n = 15; avoids duplicating Manuscript Fig. 2B)
build_fig_s9_single <- function(per_dog_df, out_png, min_obs = 5L) {
  sub_a <- per_dog_df |>
    dplyr::filter(n_bldg_obs >= min_obs, !is.na(sex_final)) |>
    dplyr::mutate(sex_lbl = factor(as.character(sex_final), levels = c("Female", "Male")))
  sex_stats <- sub_a |>
    dplyr::group_by(sex_lbl) |>
    dplyr::group_modify(~ {
      r <- one_sample_nonparam(.x$o_any, mu = pi_campus_any, B = 10000L)
      tibble::tibble(
        n      = r$n,
        mean_o = r$mean,
        ci_lo  = r$mean_ci_lo,
        ci_hi  = r$mean_ci_hi
      )
    }) |>
    dplyr::ungroup()
  p_s9 <- ggplot(sub_a, aes(x = sex_lbl, y = o_any, fill = sex_lbl, color = sex_lbl)) +
    geom_hline(yintercept = pi_campus_any, linetype = "dashed", color = "grey30", linewidth = 0.75) +
    geom_violin(alpha = 0.25, width = 0.65, trim = TRUE, color = NA) +
    geom_jitter(width = 0.12, size = 2.4, alpha = 0.78) +
    geom_errorbar(data = sex_stats, aes(x = sex_lbl, y = mean_o, ymin = ci_lo, ymax = ci_hi),
                  width = 0.14, linewidth = 0.9, color = "black", inherit.aes = FALSE) +
    geom_point(data = sex_stats, aes(x = sex_lbl, y = mean_o),
               shape = 23, size = 3.4, fill = "white", color = "black", stroke = 1.0, inherit.aes = FALSE) +
    annotate("text", x = Inf, y = pi_campus_any + 0.035, hjust = 1.05, size = 3.2, color = "grey25",
             label = sprintf("Matched availability: %.1f%% (18/67 buildings)", 100 * pi_campus_any)) +
    scale_fill_manual(values = c("Female" = "#D55E00", "Male" = "#0072B2"), name = "Sex") +
    scale_color_manual(values = c("Female" = "#D55E00", "Male" = "#0072B2"), name = "Sex") +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1.05)) +
    labs(
      title = sprintf("Aligned Window: Individual Food-Building Selection (n = %d dogs)", nrow(sub_a)),
      subtitle = "October 2024 to January 2026 (>=5 matched-building sightings)",
      x = NULL, y = "Proportion of sightings at food-associated buildings"
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom", plot.title = element_text(size = 11, face = "bold"))
  ggsave(filename = out_png, plot = p_s9, width = 6.8, height = 5.0, units = "in", dpi = 300, bg = "white")
  p_s9
}
fig_s9_aligned <- build_fig_s9_single(
  ind_bldg_survey$per_dog,
  file.path(fig_dir, "Figure_S9_P1a_aligned_window.png"),
  min_obs = 5L
)

# ==============================================================================
# 8. Capture Concise Stage 6 Log & Save All Stage 6 Objects Explicitly
# ==============================================================================

per_dog_bldg_survey <- ind_bldg_survey$per_dog
per_dog_bldg_full   <- ind_bldg_full$per_dog

stage6_meta <- tibble::tibble(
  Period        = c("Food-Mapping Window (Oct 2024-Jan 2026)", "Full Period (Aug 2023-Nov 2026)"),
  n_total_obs   = c(ind_bldg_survey$n_total_obs, ind_bldg_full$n_total_obs),
  n_lt5_obs     = c(ind_bldg_survey$n_lt5_obs,   ind_bldg_full$n_lt5_obs),
  pct_lt5_obs   = round(c(ind_bldg_survey$pct_lt5_obs, ind_bldg_full$pct_lt5_obs), 1),
  n_unique_dogs = c(nrow(per_dog_bldg_survey), nrow(per_dog_bldg_full)),
  n_matched_bldgs = n_matched_bldgs,
  pi_campus_any     = round(pi_campus_any, 4),
  pi_campus_any_exp = round(pi_campus_any_exp, 4),
  pi_campus_comm  = round(pi_campus_comm, 4),
  pi_campus_perm  = round(pi_campus_perm, 4)
)

stage06_log <- capture.output({
  cat("==============================================================================\n")
  cat("STAGE 06: INDIVIDUAL-LEVEL BUILDING USE, FIDELITY & SPECIALIZATION (v25)\n")
  cat("==============================================================================\n")
  cat(sprintf("Matched building pool: n = %d (%d any food [%.1f%%], %d community [%.1f%%], %d permanent [%.1f%%])\n",
              n_matched_bldgs,
              sum(bldg_meta$has_food), 100 * pi_campus_any,
              sum(bldg_meta$has_dw_comm_feeder), 100 * pi_campus_comm,
              sum(bldg_meta$has_perm_outlet), 100 * pi_campus_perm))
  cat(sprintf("Aligned window < 5 m matched sightings: %d / %d (%.1f%%) across %d unique dogs\n",
              ind_bldg_survey$n_lt5_obs, ind_bldg_survey$n_total_obs, ind_bldg_survey$pct_lt5_obs,
              nrow(per_dog_bldg_survey)))
  cat(sprintf("Full period   < 5 m matched sightings: %d / %d (%.1f%%) across %d unique dogs\n",
              ind_bldg_full$n_lt5_obs, ind_bldg_full$n_total_obs, ind_bldg_full$pct_lt5_obs,
              nrow(per_dog_bldg_full)))
  cat("\nSaved figures/Figure_S9_P1a_aligned_window.png (main-text Figure_2.png exported in Section 6)\n")
})
cat(paste(stage06_log, collapse = "\n"), "\n")


# Unified Cross-Scale Variance-Explained / Explanatory-Power Summary Table (v30)
s02_fit <- tryCatch(readRDS(file.path("out_rds", "02_point_process.rds"))$ppm_fit_tbl, error = function(e) NULL)
s03_fit <- tryCatch(readRDS(file.path("out_rds", "03_quadrat_models.rds"))$quadrat_fit_tbl, error = function(e) NULL)
s04_fit <- tryCatch(readRDS(file.path("out_rds", "04_individual_rsf.rds"))$rsf_mcp_fit_tbl, error = function(e) NULL)
bldg_fit_rows <- if (exists("bldg_tweedie_diag_tbl") && is.data.frame(bldg_tweedie_diag_tbl)) {
  bldg_tweedie_diag_tbl |>
    dplyr::transmute(
      Scale = "Building scale (<5 m)",
      Model = paste0("Matched building Tweedie: ", Period, " — ", Model),
      n_units = n_bldgs,
      Primary_Fit = if ("CoxSnell_R2" %in% names(bldg_tweedie_diag_tbl)) {
        sprintf("Cox-Snell R2 = %.3f; Resp R2 = %.3f", CoxSnell_R2, Resp_R2)
      } else {
        sprintf("Resp R2 = %.3f", Resp_R2)
      },
      Notes = "Scale-invariant building-rate explanatory power (continuous Tweedie)"
    )
} else NULL

cross_scale_variance_tbl <- dplyr::bind_rows(
  if (exists("icc_tbl") && is.data.frame(icc_tbl) && nrow(icc_tbl) >= 1) {
    tibble::tibble(
      Scale = "Campus scale",
      Model = "Daytime site fidelity (coordinate repeatability, n=57 resighted dogs)",
      n_units = icc_tbl$n_dogs[1],
      Primary_Fit = sprintf("Easting ICC = %.3f; Northing ICC = %.3f", icc_tbl$Easting_ICC[1], icc_tbl$Northing_ICC[1]),
      Notes = "61-64% of coordinate variance explained by individual identity"
    )
  } else NULL,
  if (!is.null(s02_fit)) {
    s02_fit |> dplyr::transmute(
      Scale = Scale, Model = Model, n_units = n_units,
      Primary_Fit = sprintf("%s = %.3f", Metric, Value),
      Notes = "Residual 1-30 m clustering persists (DCLF p <= 0.008)"
    )
  } else NULL,
  if (!is.null(s04_fit)) {
    s04_fit |> dplyr::transmute(
      Scale = Scale, Model = Model, n_units = n_units,
      Primary_Fit = ifelse(grepl("clogit|strip", Model, ignore.case = TRUE),
                           sprintf("McFadden R2 = %.3f; C-index = %.3f", R2_or_PseudoR2, AdjR2_or_Cindex),
                           sprintf("R2 = %.3f; Adj R2 = %.3f", R2_or_PseudoR2, AdjR2_or_Cindex)),
      Notes = Note
    )
  } else NULL,
  if (exists("p1b_parsimonious_tbl") && is.data.frame(p1b_parsimonious_tbl)) {
    p1b_parsimonious_tbl |>
      dplyr::filter(grepl("prop_food_bldg", Model)) |>
      dplyr::transmute(
        Scale = "Campus scale",
        Model = paste0("Two-predictor 95% MCP ~ prop_food_bldg (", Subset, ")"),
        n_units = n_dogs,
        Primary_Fit = sprintf("Adj R2 = %.3f (Spearman rho = %.3f, p = %s)", Adj_R2, Spearman_rho, as.character(Spearman_p)),
        Notes = "Full-period 95% MCP regressed on food-building sighting proportion"
      )
  } else NULL,
  if (!is.null(s03_fit)) {
    s03_fit |> dplyr::transmute(
      Scale = Scale, Model = Model, n_units = n_units,
      Primary_Fit = ifelse(
        is.finite(Nagelkerke_R2),
        sprintf("McFadden R2 = %.3f; Nagelkerke R2 = %.3f; Resp R2 = %.3f", McFadden_R2, Nagelkerke_R2, Resp_R2),
        if ("CoxSnell_R2" %in% names(s03_fit)) {
          sprintf("Cox-Snell R2 = %.3f; Resp R2 = %.3f", CoxSnell_R2, Resp_R2)
        } else {
          sprintf("Resp R2 = %.3f", Resp_R2)
        }
      ),
      Notes = ifelse(is.finite(Nagelkerke_R2), "Discrete count NB vs. intercept + offset null model", "Scale-invariant continuous Tweedie vs. intercept + offset null model")
    )
  } else NULL,
  bldg_fit_rows
)

stage6_objs <- c(
  "bldg_meta", "n_matched_bldgs", "pi_campus_any", "pi_campus_any_exp", "pi_campus_comm", "pi_campus_perm", "cross_scale_variance_tbl",
  "mcp_avail_tbl", "stage6_meta", "stage06_log",
  "per_dog_bldg_survey", "per_dog_bldg_full",
  "p1a_overall_tbl", "p1a_sex_comp_tbl", "p1b_parsimonious_tbl",
  "opt2_overlap_tbl", "opt2_comp_tbl",
  "opt3_summary_tbl", "opt3_pure_tbl", "opt3_comp_tbl"
)
save_stage_outputs("06_individual_buildings", stage6_objs)
