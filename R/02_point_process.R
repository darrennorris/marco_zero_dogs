# ==============================================================================
# 02_point_process.R — 2D & Linear-Network Spatial Point-Process Models and DCLF Tests
# ==============================================================================

source("R/00_helpers.R")
load_stage_rds("01_data_and_spatial")

.stage_pre_objs <- ls(all.names = FALSE)

.stage_log <- capture.output({
# --- Chunk: point-patterns ---
sightings_by_sp <- split(sightings_campus_jit, sightings_campus_jit$espécie)

# Descriptive Clark-Evans at sighting level
ce_results <- imap_dfr(sightings_by_sp, function(sp_df, sp_name) {
  sp_ppp <- suppressWarnings(as.ppp(st_coordinates(sp_df), W = window_owin))
  ce <- clarkevans.test(sp_ppp, correction = "cdf")
  tibble(
    Species = sp_name,
    Points_in_Window = npoints(sp_ppp),
    Mean_NN_m = round(mean(nndist(sp_ppp)), 2),
    Expected_CSR_m = round(0.5 / sqrt(npoints(sp_ppp) / area.owin(window_owin)), 2),
    Clark_Evans_R = round(as.numeric(ce$statistic), 3)
  )
})
knitr::kable(ce_results, caption = sprintf("Descriptive sighting-level nearest-neighbor metrics inside the %.2f ha window (non-juveniles)", study_area_ha))

# Helper: spatial medoid (observed inside-window sighting minimizing total Euclidean distance to all sightings
# of that individual; guaranteed to lie inside the non-convex study_poly so 100% of dogs are retained!)
compute_medoid_xy <- function(x, y) {
  if (length(x) <= 1L) return(c(x = x[1], y = y[1]))
  dmat <- as.matrix(dist(cbind(x, y)))
  idx <- which.min(rowSums(dmat))
  c(x = x[idx], y = y[idx])
}

# Individual spatial-medoid Clark-Evans test
centroids_by_sp <- sightings_campus |>
  mutate(utm_x = st_coordinates(geometry)[, 1], utm_y = st_coordinates(geometry)[, 2]) |>
  st_drop_geometry() |>
  group_by(espécie, Nome_clean) |>
  summarise(
    med_x = compute_medoid_xy(utm_x, utm_y)["x"],
    med_y = compute_medoid_xy(utm_x, utm_y)["y"],
    .groups = "drop"
  ) |>
  st_as_sf(coords = c("med_x", "med_y"), crs = target_crs) |>
  st_filter(study_poly)

ce_centroids <- imap_dfr(split(centroids_by_sp, centroids_by_sp$espécie), function(sp_df, sp_name) {
  sp_ppp <- suppressWarnings(as.ppp(st_coordinates(sp_df), W = window_owin))
  ce <- clarkevans.test(sp_ppp, correction = "cdf")
  tibble(
    Species = sp_name,
    Medoids_In_Window = npoints(sp_ppp),
    Mean_NN_m = round(mean(nndist(sp_ppp)), 2),
    Clark_Evans_R = round(as.numeric(ce$statistic), 3),
    p_value = ifelse(ce$p.value < 0.001, "< 0.001", as.character(signif(ce$p.value, 3)))
  )
})
knitr::kable(ce_centroids, caption = sprintf("Individual observed-centroid Clark-Evans test (centroids falling inside the non-convex %.2f ha window)", study_area_ha))

# Border/Translation-corrected Ripley's L(r) - r (0-90 m):
r_seq <- seq(0, 90, by = 1)
dog_ppp <- suppressWarnings(as.ppp(st_coordinates(sightings_by_sp[["Canis familiaris"]]), W = window_owin))
dog_cent_sf <- centroids_by_sp |> filter(espécie == "Canis familiaris")
dog_cent_ppp <- suppressWarnings(as.ppp(st_coordinates(dog_cent_sf), W = window_owin))

dog_survey_cent_sf <- sightings_campus |>
  filter(espécie == "Canis familiaris", date_clean >= food_win_start, date_clean <= food_win_end) |>
  mutate(utm_x = st_coordinates(geometry)[, 1], utm_y = st_coordinates(geometry)[, 2]) |>
  st_drop_geometry() |>
  group_by(Nome_clean) |>
  summarise(
    med_x = compute_medoid_xy(utm_x, utm_y)["x"],
    med_y = compute_medoid_xy(utm_x, utm_y)["y"],
    .groups = "drop"
  ) |>
  st_as_sf(coords = c("med_x", "med_y"), crs = target_crs) |>
  st_filter(study_poly)

dog_survey_cent_ppp <- suppressWarnings(as.ppp(st_coordinates(dog_survey_cent_sf), W = window_owin))
cat(sprintf("Survey-window dog centroids inside window for inhomogeneous L_inhom(r) - r: n = %d\n", npoints(dog_survey_cent_ppp)))

L_env_dogs_sight <- envelope(dog_ppp, Lest, r = r_seq, nsim = 199, correction = "border", verbose = FALSE)
L_env_dogs_cent  <- envelope(dog_cent_ppp, Lest, r = r_seq, nsim = 199, correction = "trans", verbose = FALSE)

# Empirical inhomogeneous Poisson point-process models: Null, Provisioning Intensity (KDE), Daily-Food Distance, and Multivariable
ppm_survey_null  <- spatstat.model::ppm(dog_survey_cent_ppp ~ 1)
ppm_survey_food  <- spatstat.model::ppm(dog_survey_cent_ppp ~ food_im, covariates = list(food_im = prov_intensity_im))
ppm_survey_daily <- spatstat.model::ppm(dog_survey_cent_ppp ~ dist_daily_im, covariates = list(dist_daily_im = dist_daily_im))

ppm_survey_multi <- NULL
if (!is.null(dist_bldg_im) && !is.null(dist_fw_im)) {
  ppm_survey_multi <- spatstat.model::ppm(
    dog_survey_cent_ppp ~ dist_daily_im + dist_bldg_im + dist_fw_im,
    covariates = list(dist_daily_im = dist_daily_im, dist_bldg_im = dist_bldg_im, dist_fw_im = dist_fw_im)
  )
} else if (!is.null(dist_bldg_im)) {
  ppm_survey_multi <- spatstat.model::ppm(
    dog_survey_cent_ppp ~ dist_daily_im + dist_bldg_im,
    covariates = list(dist_daily_im = dist_daily_im, dist_bldg_im = dist_bldg_im)
  )
}

cat("\n--- Summary of ppm(dog_survey_cent_ppp ~ prov_intensity_im) ---\n")
print(summary(ppm_survey_food)$coefs.SE.CI)
cat("\n--- Summary of ppm(dog_survey_cent_ppp ~ dist_daily_im) ---\n")
print(summary(ppm_survey_daily)$coefs.SE.CI)
if (!is.null(ppm_survey_multi)) {
  cat("\n--- Summary of multivariable ppm(dog_survey_cent_ppp ~ dist_daily + dist_buildings + dist_footway) ---\n")
  print(summary(ppm_survey_multi)$coefs.SE.CI)
}
cat(sprintf(
  "\nPPM AIC comparison (n = %d survey-window dog centroids): Null = %.2f | Provisioning intensity (KDE) = %.2f | Daily-food distance = %.2f | Multivariable = %s\n",
  npoints(dog_survey_cent_ppp), AIC(ppm_survey_null), AIC(ppm_survey_food), AIC(ppm_survey_daily),
  if (!is.null(ppm_survey_multi)) sprintf("%.2f", AIC(ppm_survey_multi)) else "NA"
))

# Select best-fitting ppm by AIC for Figure S1(C) (at nsim = 399 matching DCLF tests)
best_ppm <- ppm_survey_daily
best_ppm_label <- "daily-food distance ppm"
if (!is.null(ppm_survey_multi) && AIC(ppm_survey_multi) < AIC(ppm_survey_daily)) {
  best_ppm <- ppm_survey_multi
  best_ppm_label <- "multivariable (daily-food + buildings + footways) ppm"
}
cat(sprintf("Best-fitting ppm for Figure S1(C) envelope (nsim = 399): %s (AIC = %.2f)\n", best_ppm_label, AIC(best_ppm)))

L_inhom_dogs_survey <- envelope(
  best_ppm,
  Linhom,
  r = r_seq,
  nsim = 399,
  correction = "trans",
  savefuns = TRUE,
  verbose = FALSE
)

# Reuse the 399 saved functions from L_inhom_dogs_survey for best_ppm to avoid 399 duplicate simulations
if (!is.null(ppm_survey_multi) && identical(best_ppm_label, "multivariable (daily-food + buildings + footways) ppm")) {
  cat("\n--- Composite DCLF test (nsim = 399) conditioned on multivariable ppm (reusing saved envelope) ---\n")
  dclf_survey_multi <- spatstat.explore::dclf.test(
    L_inhom_dogs_survey, rinterval = c(0, 90), verbose = FALSE
  )
  print(dclf_survey_multi)
  cat("\n--- Composite DCLF test (nsim = 399) conditioned on daily-food distance ppm ---\n")
  dclf_survey_daily <- spatstat.explore::dclf.test(
    ppm_survey_daily, Linhom, rinterval = c(0, 90), nsim = 399,
    correction = "trans", verbose = FALSE
  )
  print(dclf_survey_daily)
} else {
  cat("\n--- Composite DCLF test (nsim = 399) conditioned on daily-food distance ppm (reusing saved envelope) ---\n")
  dclf_survey_daily <- spatstat.explore::dclf.test(
    L_inhom_dogs_survey, rinterval = c(0, 90), verbose = FALSE
  )
  print(dclf_survey_daily)
  if (!is.null(ppm_survey_multi)) {
    cat("\n--- Composite DCLF test (nsim = 399) conditioned on multivariable ppm (daily food + buildings + footways) ---\n")
    dclf_survey_multi <- spatstat.explore::dclf.test(
      ppm_survey_multi, Linhom, rinterval = c(0, 90), nsim = 399,
      correction = "trans", verbose = FALSE
    )
    print(dclf_survey_multi)
  }
}
invisible(gc(FALSE))

# Formal S1/S2 verification tables for 2D ppm AIC, slopes, and 2D composite DCLF tests
ppm_2d_models <- list(
  "2D Homogeneous Null"                                   = ppm_survey_null,
  "2D Provisioning Intensity (KDE)"                       = ppm_survey_food,
  "2D Daily-Food Distance"                                = ppm_survey_daily,
  "2D Multivariable (Daily Food + Buildings + Footways)"  = ppm_survey_multi
)
ppm_2d_models <- ppm_2d_models[!vapply(ppm_2d_models, is.null, logical(1))]
ppm_2d_aic_tbl <- tibble::tibble(
  Model = names(ppm_2d_models),
  k     = vapply(ppm_2d_models, function(m) length(stats::coef(m)), integer(1)),
  AIC   = round(vapply(ppm_2d_models, AIC, numeric(1)), 2)
) |>
  dplyr::mutate(Delta_AIC = round(AIC - min(AIC), 2)) |>
  dplyr::arrange(Delta_AIC)

extract_ppm_2d_coefs <- function(mod, model_name) {
  tab <- as.data.frame(summary(mod)$coefs.SE.CI)
  tab$Term <- rownames(tab)
  z_vals <- as.numeric(tab$Zval)
  p_vals <- 2 * stats::pnorm(abs(z_vals), lower.tail = FALSE)
  tibble::tibble(
    Model    = model_name,
    Term     = tab$Term,
    Estimate = round(as.numeric(tab$Estimate), 4),
    SE       = round(as.numeric(tab$S.E.), 4),
    CI95_lo  = round(as.numeric(tab$CI95.lo), 4),
    CI95_hi  = round(as.numeric(tab$CI95.hi), 4),
    Z        = round(z_vals, 2),
    p_value  = ifelse(p_vals < 0.001, "<0.001", sprintf("%.3f", p_vals))
  )
}
ppm_2d_cov_models <- ppm_2d_models[names(ppm_2d_models) != "2D Homogeneous Null"]
ppm_2d_coef_tbl <- dplyr::bind_rows(
  Map(extract_ppm_2d_coefs, ppm_2d_cov_models, names(ppm_2d_cov_models))
)

fmt_dclf_2d_row <- function(res, lbl) {
  if (is.null(res)) return(NULL)
  st <- res$statistic
  u_val <- if ("u" %in% names(st)) unname(as.numeric(st["u"])) else as.numeric(st)[1]
  r_val <- if ("rank" %in% names(st)) as.integer(unname(st["rank"])) else NA_integer_
  tibble::tibble(
    Model       = lbl,
    Summary_Fn  = "Linhom (trans)",
    r_Interval  = "0-90 m",
    nsim        = 399L,
    Statistic_u = round(u_val, 1),
    Rank        = r_val,
    p_value     = sprintf("%.4f", res$p.value)
  )
}
dclf_2d_tbl <- dplyr::bind_rows(
  if (exists("dclf_survey_daily")) fmt_dclf_2d_row(dclf_survey_daily, "2D Daily-Food Distance ppm") else NULL,
  if (exists("dclf_survey_multi")) fmt_dclf_2d_row(dclf_survey_multi, "2D Multivariable (Daily Food + Buildings + Footways) ppm") else NULL
)

draw_fig_s1 <- function() {
  op <- par(mfrow = c(1, 3), mar = c(4.2, 4.4, 2.8, 1.0), oma = c(0, 0, 0, 0), bg = "white")
  on.exit(par(op), add = TRUE)
  plot(L_env_dogs_sight, . - r ~ r, main = "(A) 2D Sightings: CSR", xlab = "Distance r (m)", ylab = expression(L(r) - r), legend = TRUE)
  plot(L_env_dogs_cent, . - r ~ r, main = "(B) 2D Medoids: CSR", xlab = "Distance r (m)", ylab = expression(L(r) - r), legend = TRUE)
  plot(L_inhom_dogs_survey, . - r ~ r, main = "(C) 2D Medoids: Inhom. Residual", xlab = "Distance r (m)", ylab = expression(L[inhom](r) - r), legend = TRUE)
}

draw_fig_s1()

png(file.path(fig_dir, "Figure_S1.png"), width = 10, height = 4.2, units = "in", res = 300, bg = "white")
draw_fig_s1()
dev.off()

# --- Chunk: point-pattern-linear-csr ---
linnet_ready <- FALSE
if (has_footways && !is.null(footways_lines) && nrow(footways_lines) > 0) {
  tryCatch({
    # Data preparation for survey-route linear network:
    # 1) Simplify (1.0 m), snap vertices (1.0 m), and drop <1.0 m linestrings and psp segments.
    # 2) Build linnet (which internally splits crossing/touching segments), then iteratively strip
    #    any <1.0 m (including 0.00 m) micro-segments created during noding BEFORE entering lpp/lppm/DCLF.
    fw_simp <- sf::st_simplify(footways_lines, dTolerance = 1.0, preserveTopology = TRUE)
    fw_simp <- sf::st_snap(fw_simp, fw_simp, tolerance = 1.0)
    fw_simp <- suppressWarnings(sf::st_cast(fw_simp, "LINESTRING"))
    fw_simp <- fw_simp[as.numeric(sf::st_length(fw_simp)) >= 1.0, ]
    fw_psp  <- spatstat.geom::as.psp(sf::st_geometry(fw_simp), window = window_owin)
    fw_psp  <- fw_psp[spatstat.geom::lengths_psp(fw_psp) >= 1.0]
    route_linnet <- spatstat.linnet::as.linnet(fw_psp, sparse = FALSE)

    n_dropped_sub1m <- 0L
    for (iter_clean in seq_len(5L)) {
      ln_psp   <- spatstat.geom::as.psp(route_linnet)
      ln_len   <- spatstat.geom::lengths_psp(ln_psp)
      keep_seg <- !is.na(ln_len) & ln_len >= 1.0
      if (all(keep_seg)) break
      n_dropped_sub1m <- n_dropped_sub1m + sum(!keep_seg)
      ln_psp <- ln_psp[keep_seg]
      route_linnet <- spatstat.linnet::as.linnet(ln_psp, sparse = FALSE)
    }

    seg_lens_m <- spatstat.geom::lengths_psp(spatstat.geom::as.psp(route_linnet))
    stopifnot(length(seg_lens_m) > 0L, min(seg_lens_m) >= 1.0)

    # Project Full-Period and Food-Mapping Window spatial medoids onto the cleaned linear network
    medoids_full_lpp   <- spatstat.linnet::lpp(dog_cent_ppp,        L = route_linnet)
    medoids_survey_lpp <- spatstat.linnet::lpp(dog_survey_cent_ppp, L = route_linnet)
    linnet_ready <- TRUE

    snap_full_m   <- apply(sf::st_distance(dog_cent_sf,        fw_simp), 1, min) |> as.numeric()
    snap_survey_m <- apply(sf::st_distance(dog_survey_cent_sf, fw_simp), 1, min) |> as.numeric()
    cat(sprintf(
      "Survey-route linear network (1.0 m simplified/snapped; %d post-noding <1 m segments removed): %d vertices, %d segments, total length = %.2f km, min segment = %.2f m\n",
      n_dropped_sub1m,
      spatstat.geom::npoints(spatstat.geom::vertices(route_linnet)),
      spatstat.geom::nsegments(route_linnet),
      sum(seg_lens_m) / 1000,
      min(seg_lens_m)
    ))
    cat(sprintf(
      "Projected spatial medoids — Full period: n = %d (snap median %.1f m, IQR %.1f–%.1f m, max %.1f m) | Food-mapping window: n = %d (snap median %.1f m, IQR %.1f–%.1f m, max %.1f m)\n",
      spatstat.geom::npoints(medoids_full_lpp),
      median(snap_full_m, na.rm = TRUE), quantile(snap_full_m, 0.25, na.rm = TRUE), quantile(snap_full_m, 0.75, na.rm = TRUE), max(snap_full_m, na.rm = TRUE),
      spatstat.geom::npoints(medoids_survey_lpp),
      median(snap_survey_m, na.rm = TRUE), quantile(snap_survey_m, 0.25, na.rm = TRUE), quantile(snap_survey_m, 0.75, na.rm = TRUE), max(snap_survey_m, na.rm = TRUE)
    ))

    # Sub-stage profiling split: before linear-network CSR / lppm / DCLF Monte Carlo envelopes
    if (exists(".mark_stage_split", mode = "function")) {
      .mark_stage_split(
        "2a. 2D Point-Process & Network Setup",
        "2b. Linear-Network CSR, lppm & DCLF Envelopes"
      )
    }

    # Cross-platform parallel envelope helper using spatstat::pool.envelope()
    # Caps at 4 workers to keep peak RAM low (<2 GB) while cutting Stage 2b runtime ~4-8x
    run_parallel_linnet_env <- function(obj, fun, nsim_total, r_vec, funargs = NULL, seed = 2026L) {
      n_phys <- tryCatch(parallel::detectCores(logical = FALSE), error = function(e) 1L)
      if (is.na(n_phys) || n_phys < 2L) n_phys <- 1L
      n_workers <- max(1L, min(n_phys - 1L, 4L, nsim_total))
      run_serial <- function() {
        if (is.null(funargs)) {
          spatstat.explore::envelope(obj, fun = fun, r = r_vec, nsim = nsim_total, savefuns = TRUE, verbose = FALSE)
        } else {
          spatstat.explore::envelope(obj, fun = fun, funargs = funargs, r = r_vec, nsim = nsim_total, savefuns = TRUE, verbose = FALSE)
        }
      }
      if (n_workers <= 1L) return(run_serial())
      chunks <- as.integer(table(cut(seq_len(nsim_total), breaks = n_workers, labels = FALSE)))
      tryCatch({
        cl <- parallel::makeCluster(n_workers)
        on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
        parallel::clusterSetRNGStream(cl, iseed = seed)
        invisible(parallel::clusterEvalQ(cl, {
          suppressPackageStartupMessages({
            library(spatstat.geom)
            library(spatstat.explore)
            library(spatstat.linnet)
          })
          NULL
        }))
        env_parts <- parallel::parLapply(cl, chunks, function(k_sim, .obj, .fun, .r, .fa) {
          if (is.null(.fa)) {
            spatstat.explore::envelope(.obj, fun = .fun, r = .r, nsim = k_sim, savefuns = TRUE, verbose = FALSE)
          } else {
            spatstat.explore::envelope(.obj, fun = .fun, funargs = .fa, r = .r, nsim = k_sim, savefuns = TRUE, verbose = FALSE)
          }
        }, .obj = obj, .fun = fun, .r = r_vec, .fa = funargs)
        out <- do.call(spatstat.explore::pool, env_parts)
        rm(env_parts); invisible(gc(FALSE))
        out
      }, error = function(e) {
        cat("NOTE: Parallel linnet envelope fell back to serial (", conditionMessage(e), ").\n")
        run_serial()
      })
    }

    # Explicit homogeneous CSR tests along the survey-route network (linearK DCLF, nsim = 199, r = 0-90 m)
    env_linnet_csr_full <- run_parallel_linnet_env(
      medoids_full_lpp,
      fun = spatstat.linnet::linearK,
      nsim_total = 199L,
      r_vec = seq(0, 90, by = 2),
      seed = 20261L
    )
    dclf_linnet_csr_full <- spatstat.explore::dclf.test(
      env_linnet_csr_full,
      rinterval = c(0, 90),
      verbose = FALSE
    )
    invisible(gc(FALSE))

    env_linnet_csr_survey <- run_parallel_linnet_env(
      medoids_survey_lpp,
      fun = spatstat.linnet::linearK,
      nsim_total = 199L,
      r_vec = seq(0, 90, by = 2),
      seed = 20262L
    )
    dclf_linnet_csr_survey <- spatstat.explore::dclf.test(
      env_linnet_csr_survey,
      rinterval = c(0, 90),
      verbose = FALSE
    )

    get_dclf_u <- function(res) {
      st <- res$statistic
      if ("u" %in% names(st)) unname(as.numeric(st["u"])) else as.numeric(st)[1]
    }
    get_dclf_rank <- function(res) {
      st <- res$statistic
      if ("rank" %in% names(st)) as.integer(unname(st["rank"])) else NA_integer_
    }

    linnet_csr_tbl <- tibble(
      Dataset     = c("Full-period dog spatial medoids", "Food-mapping window dog spatial medoids"),
      n_dogs      = c(spatstat.geom::npoints(medoids_full_lpp), spatstat.geom::npoints(medoids_survey_lpp)),
      Null_Model  = "Homogeneous CSR on survey-route network",
      Statistic_u = round(c(get_dclf_u(dclf_linnet_csr_full), get_dclf_u(dclf_linnet_csr_survey)), 1),
      Rank        = c(get_dclf_rank(dclf_linnet_csr_full), get_dclf_rank(dclf_linnet_csr_survey)),
      p_value     = sprintf("%.3f", c(dclf_linnet_csr_full$p.value, dclf_linnet_csr_survey$p.value)),
      Result      = ifelse(
        c(dclf_linnet_csr_full$p.value, dclf_linnet_csr_survey$p.value) < 0.05,
        "Reject CSR (clustered along routes)",
        "Consistent with CSR on routes"
      )
    )
    knitr::kable(
      linnet_csr_tbl,
      col.names = c("Dataset", "n (dogs)", "Null Hypothesis", "DCLF u", "Rank", "p-value", "Interpretation"),
      caption = "Explicit linear-network Complete Spatial Randomness (CSR) DCLF tests (linearK, nsim = 199, r = 0–90 m)"
    ) |> print()

    op <- par(mfrow = c(1, 2), mar = c(4.2, 4.5, 2.5, 1.0), bg = "white")
    on.exit(par(op), add = TRUE)
    plot(env_linnet_csr_full, . - r ~ r, main = "Full-Period Medoids (CSR on Routes)",
         xlab = "Network distance r (m)", ylab = expression(K[L](r) - r), legend = TRUE)
    plot(env_linnet_csr_survey, . - r ~ r, main = "Food-Mapping Medoids (CSR on Routes)",
         xlab = "Network distance r (m)", ylab = expression(K[L](r) - r), legend = TRUE)
    png(file.path(fig_dir, "Figure_S2_linnet_CSR.png"), width = 9.5, height = 4.2, units = "in", res = 300, bg = "white")
    op_csr <- par(mfrow = c(1, 2), mar = c(4.2, 4.5, 2.8, 1.0), bg = "white")
    plot(env_linnet_csr_full, . - r ~ r,
         main = sprintf("(A) Full-Period Medoids: Route CSR (p = %.3f)", dclf_linnet_csr_full$p.value),
         xlab = "Network distance r (m)", ylab = expression(K[L](r) - r), legend = TRUE)
    plot(env_linnet_csr_survey, . - r ~ r,
         main = sprintf("(B) Food-Mapping Medoids: Route CSR (p = %.3f)", dclf_linnet_csr_survey$p.value),
         xlab = "Network distance r (m)", ylab = expression(K[L](r) - r), legend = TRUE)
    par(op_csr)
    dev.off()
  }, error = function(e) {
    cat("Linear-network CSR analysis encountered an error:", conditionMessage(e), "\n")
  })
}

# --- Chunk: point-pattern-linear-lppm ---
best_lppm <- NULL
best_lppm_name <- NULL
if (linnet_ready) {
  tryCatch({
    # Fit balanced 5-model linear-network point-process candidate set
    # Use eps = 2 m linear-network quadrature spacing (2.5x finer than 5 m covariate rasters)
    # to prevent excessive dummy-point allocation during 399 composite update=TRUE refits
    lppm_eps_m <- 2
    lppm_null  <- spatstat.linnet::lppm(medoids_survey_lpp ~ 1, eps = lppm_eps_m)
    lppm_food  <- spatstat.linnet::lppm(medoids_survey_lpp ~ food_im,
                                        covariates = list(food_im = prov_intensity_im), eps = lppm_eps_m)
    lppm_daily <- spatstat.linnet::lppm(medoids_survey_lpp ~ dist_daily_im,
                                        covariates = list(dist_daily_im = dist_daily_im), eps = lppm_eps_m)
    lppm_bldg_only <- NULL
    lppm_multi     <- NULL
    if (exists("dist_bldg_im") && !is.null(dist_bldg_im)) {
      lppm_bldg_only <- spatstat.linnet::lppm(medoids_survey_lpp ~ dist_bldg_im,
                                              covariates = list(dist_bldg_im = dist_bldg_im), eps = lppm_eps_m)
      lppm_multi     <- spatstat.linnet::lppm(medoids_survey_lpp ~ dist_daily_im + dist_bldg_im,
                                              covariates = list(dist_daily_im = dist_daily_im, dist_bldg_im = dist_bldg_im), eps = lppm_eps_m)
    }

    lppm_models <- list(
      "Linear-network Null (CSR on routes)"   = lppm_null,
      "Linear-network Provisioning intensity" = lppm_food,
      "Linear-network Buildings only"         = lppm_bldg_only,
      "Linear-network Daily-food only"        = lppm_daily,
      "Linear-network Daily food + Buildings" = lppm_multi
    )
    lppm_models <- lppm_models[!vapply(lppm_models, is.null, logical(1))]

    # 1. Model comparison table (AIC and Delta AIC)
    lppm_aic_tbl <- tibble(
      Model = names(lppm_models),
      k     = vapply(lppm_models, function(m) length(stats::coef(m)), integer(1)),
      AIC   = round(vapply(lppm_models, AIC, numeric(1)), 2)
    ) |>
      mutate(Delta_AIC = round(AIC - min(AIC), 2)) |>
      arrange(Delta_AIC)
    knitr::kable(
      lppm_aic_tbl,
      col.names = c("Model", "Parameters (k)", "AIC", "Delta AIC"),
      caption = "Linear-network point-process (lppm) AIC comparison for food-mapping dog spatial medoids on the survey-route network"
    ) |> print()

    # 2. Compact parameter table via coef() / vcov() (avoids printing full lppm call and raster covariate structures)
    extract_lppm_coefs <- function(mod, model_name) {
      b  <- stats::coef(mod)
      se <- sqrt(diag(stats::vcov(mod)))
      z  <- b / se
      p  <- 2 * stats::pnorm(abs(z), lower.tail = FALSE)
      tibble(
        Model    = model_name,
        Term     = names(b),
        Estimate = round(as.numeric(b), 4),
        SE       = round(as.numeric(se), 4),
        CI95_lo  = round(as.numeric(b - 1.96 * se), 4),
        CI95_hi  = round(as.numeric(b + 1.96 * se), 4),
        Exp_Est  = round(exp(as.numeric(b)), 4),
        Z        = round(as.numeric(z), 2),
        p_value  = ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
      )
    }

    cov_models <- lppm_models[names(lppm_models) != "Linear-network Null (CSR on routes)"]
    lppm_coef_tbl <- dplyr::bind_rows(
      Map(extract_lppm_coefs, cov_models, names(cov_models))
    )
    knitr::kable(
      lppm_coef_tbl,
      col.names = c("Model", "Term", "Estimate (log)", "SE", "95% CI Low", "95% CI High", "exp(Estimate)", "Z", "p-value"),
      caption = "Fitted log-intensity coefficients and multiplicative intensity ratios from linear-network point-process (lppm) models"
    ) |> print()

    best_idx       <- which.min(vapply(lppm_models, AIC, numeric(1)))
    best_lppm      <- lppm_models[[best_idx]]
    best_lppm_name <- names(lppm_models)[best_idx]
  }, error = function(e) {
    cat("Linear-network lppm model fitting encountered an error:", conditionMessage(e), "\n")
  })
}

# --- Chunk: point-pattern-linear-gof ---
if (linnet_ready && !is.null(best_lppm)) {
  tryCatch({
    # Explicit logging of whether composite refitted test (update = TRUE) executed cleanly (nsim = 399)
    linnet_update_used <- TRUE
    env_linnet_inhom <- tryCatch(
      run_parallel_linnet_env(
        best_lppm,
        fun = spatstat.linnet::linearKinhom,
        nsim_total = 399L,
        r_vec = seq(0, 90, by = 2),
        funargs = list(lambda = best_lppm, update = TRUE),
        seed = 20263L
      ),
      error = function(e) {
        linnet_update_used <<- FALSE
        cat("NOTE: linearKinhom update = TRUE failed (", conditionMessage(e), "); fell back to update = FALSE.\n")
        run_parallel_linnet_env(
          best_lppm,
          fun = spatstat.linnet::linearKinhom,
          nsim_total = 399L,
          r_vec = seq(0, 90, by = 2),
          funargs = list(lambda = best_lppm, update = FALSE),
          seed = 20263L
        )
      }
    )
    invisible(gc(FALSE))
    cat(sprintf("linearKinhom DCLF execution log: update = %s | nsim = 399\n", linnet_update_used))

    dclf_linnet <- spatstat.explore::dclf.test(
      env_linnet_inhom,
      rinterval = c(0, 90),
      verbose = FALSE
    )

    dclf_st   <- dclf_linnet$statistic
    gof_u     <- if ("u" %in% names(dclf_st)) unname(as.numeric(dclf_st["u"])) else as.numeric(dclf_st)[1]
    gof_rank  <- if ("rank" %in% names(dclf_st)) as.integer(unname(dclf_st["rank"])) else NA_integer_

    linnet_gof_tbl <- tibble(
      Model       = best_lppm_name,
      Summary_Fun = "linearKinhom (parametric lppm intensity)",
      r_interval  = "0–90 m",
      Simulations = 399L,
      Update_Refit = linnet_update_used,
      Statistic_u = round(gof_u, 1),
      Rank        = gof_rank,
      p_value     = sprintf("%.3f", dclf_linnet$p.value),
      Result      = ifelse(
        dclf_linnet$p.value < 0.05,
        "Residual clustering beyond covariate intensity",
        "No significant residual clustering (adequate fit)"
      )
    )
    knitr::kable(
      linnet_gof_tbl,
      col.names = c("Lowest-AIC Model", "Summary Function", "r Interval", "nsim", "update=TRUE", "DCLF u", "Rank", "p-value", "Interpretation"),
      caption = "Composite linear-network inhomogeneous K-function DCLF goodness-of-fit test on the lowest-AIC lppm model"
    ) |> print()

    draw_fig_s2_linnet <- function() {
      op2 <- par(mfrow = c(1, 3), mar = c(4.2, 4.5, 2.8, 1.0), oma = c(0, 0, 0, 0), bg = "white")
      on.exit(par(op2), add = TRUE)
      if (exists("env_linnet_csr_full")) {
        plot(env_linnet_csr_full, . - r ~ r,
             main = sprintf("(A) Full Medoids: Route CSR (p = %.3f)", dclf_linnet_csr_full$p.value),
             cex.main = 0.95, xlab = "Network distance r (m)", ylab = expression(K[L](r) - r), legend = TRUE)
      }
      if (exists("env_linnet_csr_survey")) {
        plot(env_linnet_csr_survey, . - r ~ r,
             main = sprintf("(B) Food-Map Medoids: Route CSR (p = %.3f)", dclf_linnet_csr_survey$p.value),
             cex.main = 0.95, xlab = "Network distance r (m)", ylab = expression(K[L](r) - r), legend = TRUE)
      }
      short_lppm_lbl <- sub("^Linear-network\\s+", "", best_lppm_name)
      plot(
        env_linnet_inhom, . - r ~ r,
        main = sprintf("(C) Residual linearKinhom: %s (p = %.3f)", short_lppm_lbl, dclf_linnet$p.value),
        cex.main = 0.95,
        xlab = "Network distance r (m)",
        ylab = expression(K[L*","*inhom](r) - r),
        legend = TRUE
      )
    }
    draw_fig_s2_linnet()
    png(file.path(fig_dir, "Figure_S2_linnet_envelopes.png"), width = 11.5, height = 4.2, units = "in", res = 300, bg = "white")
    draw_fig_s2_linnet()
    dev.off()
  }, error = function(e) {
    cat("Linear-network composite DCLF check encountered an error:", conditionMessage(e), "\n")
  })
}
}, split = TRUE)

assign("02_point_process_console_log", .stage_log)


.stage_new_objs <- setdiff(ls(all.names = FALSE), c(.stage_pre_objs, ".stage_pre_objs", ".stage_log"))

# Variance-explained / likelihood-based fit summary for 2D ppm & linear-network lppm (v30)
ppm_ll_r2 <- function(m, m0) {
  if (is.null(m) || is.null(m0)) return(NA_real_)
  tryCatch({
    ll1 <- as.numeric(stats::logLik(m))
    ll0 <- as.numeric(stats::logLik(m0))
    if (is.finite(ll1) && is.finite(ll0) && ll0 < 0) round(max(0, 1 - ll1 / ll0), 3) else NA_real_
  }, error = function(e) NA_real_)
}
ppm_fit_tbl <- dplyr::bind_rows(
  tibble::tibble(
    Scale = "Campus scale",
    Model = c("2D medoid ppm (daily food distance)", "2D medoid ppm (daily food + buildings + footways)"),
    n_units = c(spatstat.geom::npoints(dog_survey_cent_ppp), spatstat.geom::npoints(dog_survey_cent_ppp)),
    Metric = "McFadden pseudo-R2",
    Value = c(ppm_ll_r2(ppm_survey_daily, ppm_survey_null), ppm_ll_r2(ppm_survey_multi, ppm_survey_null))
  ),
  if (exists("lppm_null") && exists("lppm_daily")) {
    tibble::tibble(
      Scale = "Campus scale",
      Model = c("Linear-network medoid lppm (daily food distance)",
                if (exists("lppm_multi")) "Linear-network medoid lppm (daily food + buildings)" else NULL),
      n_units = spatstat.geom::npoints(medoids_survey_lpp),
      Metric = "McFadden pseudo-R2",
      Value = c(ppm_ll_r2(lppm_daily, lppm_null),
                if (exists("lppm_multi")) ppm_ll_r2(lppm_multi, lppm_null) else NULL)
    )
  } else NULL
)


# Full-period linear-network lppm sensitivity (n = 78 medoids) for window-by-scale completeness (v52)
lppm_full_period_tbl <- NULL
if (exists("medoids_full_lpp") && exists("dist_daily_im") && !is.null(medoids_full_lpp)) {
  lppm_full_period_tbl <- tryCatch({
    m0 <- spatstat.linnet::lppm(medoids_full_lpp ~ 1, eps = 2)
    m1 <- spatstat.linnet::lppm(medoids_full_lpp ~ dist_daily_im, covariates = list(dist_daily_im = dist_daily_im), eps = 2)
    m2 <- if (exists("dist_bldg_im") && !is.null(dist_bldg_im)) {
      spatstat.linnet::lppm(medoids_full_lpp ~ dist_daily_im + dist_bldg_im,
                            covariates = list(dist_daily_im = dist_daily_im, dist_bldg_im = dist_bldg_im), eps = 2)
    } else NULL
    n_pts <- spatstat.geom::npoints(medoids_full_lpp)
    ll0 <- as.numeric(stats::logLik(m0))
    extract_row <- function(mod, lbl) {
      if (is.null(mod)) return(NULL)
      ll1 <- as.numeric(stats::logLik(mod))
      r2_lik <- round(1 - exp(-2 * (ll1 - ll0) / n_pts), 3)
      b_vec  <- stats::coef(mod)
      se_vec <- tryCatch(sqrt(diag(stats::vcov(mod))), error = function(e) rep(NA_real_, length(b_vec)))
      idx <- which(names(b_vec) == "dist_daily_im")
      if (length(idx) == 1L && is.finite(b_vec[idx]) && is.finite(se_vec[idx]) && se_vec[idx] > 0) {
        est <- as.numeric(b_vec[idx])
        se  <- as.numeric(se_vec[idx])
        ci_txt <- sprintf("[%.4f, %.4f]", est - 1.96 * se, est + 1.96 * se)
        z_val  <- est / se
        p_val  <- 2 * stats::pnorm(-abs(z_val))
        est_txt <- sprintf("%.4f", est)
        p_txt   <- ifelse(p_val < 0.001, "<0.001", sprintf("%.3f", p_val))
      } else {
        est_txt <- "—"; ci_txt <- "—"; p_txt <- "—"
      }
      tibble::tibble(
        Model = lbl,
        n_medoids = n_pts,
        k = length(stats::coef(mod)),
        AIC = round(stats::AIC(mod), 1),
        Daily_Food_Slope_per_m = est_txt,
        CI_95 = ci_txt,
        p_value = p_txt,
        R2_lik = r2_lik
      )
    }
    out <- dplyr::bind_rows(
      extract_row(m0, "Full-period route Null (CSR)"),
      extract_row(m1, "Full-period route Daily-food only"),
      extract_row(m2, "Full-period route Daily food + Buildings")
    )
    out$Delta_AIC <- round(out$AIC - min(out$AIC, na.rm = TRUE), 1)
    out
  }, error = function(e) {
    message("  [Stage 2] Full-period lppm sensitivity failed: ", conditionMessage(e))
    NULL
  })
}

.stage_new_objs <- unique(c(.stage_new_objs, "ppm_fit_tbl", "ppm_2d_aic_tbl", "ppm_2d_coef_tbl", "dclf_2d_tbl", "lppm_full_period_tbl"))
save_stage_outputs("02_point_process", .stage_new_objs)
