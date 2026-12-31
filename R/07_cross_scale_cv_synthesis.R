# ==============================================================================
# R/07_cross_scale_cv_synthesis.R — Stage 7: Cross-Scale Out-of-Sample CV,
# Unit-Invariant Information Gain, Invariance Audits & Supplemental Figure S15
# ==============================================================================
# Reads only required objects from Stage 1-6 RDS files (out_rds/01..06.rds)
# section-by-section, releasing large spatial objects with gc(FALSE) between
# blocks to keep peak RAM low (<500 MB) and runtime fast (~1-2 min).
#
# Key v42 optimization:
#   - Linear-network lppm LOO-dog CV uses exact Berman-Turner fixed-quadrature
#     warm-started glm.fit() (converting each held-out medoid into a dummy
#     quadrature point while preserving total network length L_eff), replacing
#     82 full lppm() refits and 82 dense linim rasterizations with <0.5 s of
#     exact quadrature algebra.
#   - Null-fold glmmTMB fits are cached once per family/dataset in Sections 2-3.
#   - Populates R2_lik_CV and Metric_Group across all Domain A/B and Figure S15
#     rows so faceted plots render without NA panels.
#
# Separates:
#   Domain A: Spatial distribution / intensity scales (lppm, 80x80 m quadrats,
#             <5 m matched buildings, <=20 m survey-strip clogit)
#   Domain B: Individual space-use extent & site fidelity (95% MCP, coordinate ICC)
# Exports out_rds/07_cross_scale_cv_synthesis.rds, CSVs, and
# figures/Figure_S15_cross_scale_cv.png (300 DPI).
# ==============================================================================

source("R/00_helpers.R")

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
  library(glmmTMB)
  library(survival)
  library(spatstat.geom)
  library(spatstat.model)
  library(spatstat.linnet)
  library(spatstat.explore)
})

.stage_pre_objs <- ls(all.names = FALSE)

# Load only named objects from a saved stage RDS to avoid holding unused
# rasters, mapview widgets, or large upstream structures in RAM simultaneously.
load_stage_subset <- function(stage_prefix, keep_names, envir = parent.frame(), rds_dir = "out_rds") {
  rds_path <- file.path(rds_dir, paste0(stage_prefix, ".rds"))
  if (!file.exists(rds_path)) {
    stop(sprintf(
      "Required stage file '%s' not found. Run source('R/run_all.R') first.",
      rds_path
    ))
  }
  stage_list <- readRDS(rds_path)
  found <- intersect(keep_names, names(stage_list))
  for (nm in found) {
    obj <- stage_list[[nm]]
    if (inherits(obj, c("PackedSpatRaster", "PackedSpatVector"))) {
      obj <- terra::unwrap(obj)
    }
    assign(nm, obj, envir = envir)
  }
  rm(stage_list)
  invisible(gc(FALSE))
  invisible(found)
}

if (!exists("fig_dir")) fig_dir <- "figures"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create("out_csv", showWarnings = FALSE, recursive = TRUE)

.stage_log <- capture.output({
  t_stage7_start <- proc.time()[["elapsed"]]
  cat("\n====================================================================\n")
  cat("STAGE 7: CROSS-SCALE OUT-OF-SAMPLE CV & INVARIANCE AUDIT (v49)\n")
  cat("====================================================================\n")

  set.seed(202607)

  # --------------------------------------------------------------------------
  # Helper functions: unit-invariant R2_lik, GLM deviance, bootstrap rho_CV,
  # and Equal-Availability 10-bin Boyce index
  # --------------------------------------------------------------------------
  calc_r2_lik <- function(ll1, ll0, n) {
    if (!is.finite(ll1) || !is.finite(ll0) || !is.finite(n) || n <= 0) return(NA_real_)
    d <- max(0, 2 * (ll1 - ll0))
    min(1, max(0, 1 - exp(-d / n)))
  }

  # Out-of-sample unit-invariant likelihood-ratio R^2 from CV KL gain per observation
  calc_r2_lik_cv <- function(kl_cv) {
    if (!is.finite(kl_cv)) return(NA_real_)
    min(1, max(0, 1 - exp(-2 * max(0, kl_cv))))
  }

  boot_spearman_ci <- function(x, y, B = 1000L, seed = 42L) {
    ok <- is.finite(x) & is.finite(y)
    x <- x[ok]; y <- y[ok]
    n <- length(x)
    if (n < 4 || stats::sd(x) == 0 || stats::sd(y) == 0) {
      return(list(rho = NA_real_, lo = NA_real_, hi = NA_real_, r = NA_real_))
    }
    rho_hat <- suppressWarnings(as.numeric(stats::cor(x, y, method = "spearman")))
    r_hat   <- suppressWarnings(as.numeric(stats::cor(x, y, method = "pearson")))
    set.seed(seed)
    boots <- replicate(B, {
      idx <- sample.int(n, n, replace = TRUE)
      if (stats::sd(x[idx]) == 0 || stats::sd(y[idx]) == 0) return(NA_real_)
      suppressWarnings(as.numeric(stats::cor(x[idx], y[idx], method = "spearman")))
    })
    boots <- boots[is.finite(boots)]
    qs <- if (length(boots) >= 20) stats::quantile(boots, c(0.025, 0.975), names = FALSE) else c(NA_real_, NA_real_)
    list(rho = rho_hat, lo = qs[1], hi = qs[2], r = r_hat)
  }

  # Equal-availability 10-bin Boyce rank correlation with bootstrap 95% CI
  calc_boyce_cv <- function(used_scores, avail_scores, used_groups = NULL, n_bins = 10L, B = 1000L, seed = 42L) {
    used_ok  <- is.finite(used_scores)
    avail_ok <- is.finite(avail_scores)
    u <- used_scores[used_ok]
    a <- avail_scores[avail_ok]
    g <- if (!is.null(used_groups)) used_groups[used_ok] else NULL
    if (length(u) < 5 || length(a) < 20 || stats::sd(a) == 0) {
      return(list(rho = NA_real_, lo = NA_real_, hi = NA_real_))
    }

    # Precompute bin breaks and expected proportions once outside the bootstrap loop
    probs <- seq(0, 1, length.out = n_bins + 1L)
    brks  <- unique(stats::quantile(a, probs = probs, names = FALSE))
    if (length(brks) < 4L) return(list(rho = NA_real_, lo = NA_real_, hi = NA_real_))
    brks[1] <- -Inf
    brks[length(brks)] <- Inf
    n_k   <- length(brks) - 1L
    b_a   <- findInterval(a, brks, rightmost.closed = TRUE)
    e_k   <- tabulate(b_a, nbins = n_k) / length(a)
    keep  <- e_k > 0
    if (sum(keep) < 3L) return(list(rho = NA_real_, lo = NA_real_, hi = NA_real_))
    e_keep <- e_k[keep]
    mids   <- seq_len(sum(keep))
    b_u_all <- findInterval(u, brks, rightmost.closed = TRUE)

    compute_from_bins <- function(b_vec) {
      p_k <- tabulate(b_vec, nbins = n_k)[keep] / length(b_vec)
      pe  <- p_k / e_keep
      if (stats::sd(pe) == 0) return(NA_real_)
      suppressWarnings(as.numeric(stats::cor(mids, pe, method = "spearman")))
    }

    rho_hat <- compute_from_bins(b_u_all)
    set.seed(seed)
    if (!is.null(g)) {
      b_by_g <- split(b_u_all, g)
      n_g    <- length(b_by_g)
      boots  <- replicate(B, {
        samp_idx <- sample.int(n_g, n_g, replace = TRUE)
        compute_from_bins(unlist(b_by_g[samp_idx], use.names = FALSE))
      })
    } else {
      n_u   <- length(b_u_all)
      boots <- replicate(B, {
        compute_from_bins(b_u_all[sample.int(n_u, n_u, replace = TRUE)])
      })
    }
    boots <- boots[is.finite(boots)]
    qs <- if (length(boots) >= 20) stats::quantile(boots, c(0.025, 0.975), names = FALSE) else c(NA_real_, NA_real_)
    list(rho = rho_hat, lo = qs[1], hi = qs[2])
  }

  # Exact unit deviance for NB2 (fixed theta) and Tweedie (fixed power p in (1,2))
  nb2_deviance <- function(y, mu, theta) {
    mu <- pmax(mu, 1e-12)
    t1 <- ifelse(y > 0, y * log(y / mu), 0)
    t2 <- (y + theta) * log((y + theta) / (mu + theta))
    2 * sum(t1 - t2, na.rm = TRUE)
  }

  tweedie_deviance <- function(y, mu, p, w = NULL) {
    mu <- pmax(mu, 1e-12)
    if (is.null(w)) w <- rep(1, length(y))
    term1 <- ifelse(y > 0, (y^(2 - p)) / ((1 - p) * (2 - p)), 0)
    term2 <- (y * (mu^(1 - p))) / (1 - p)
    term3 <- (mu^(2 - p)) / (2 - p)
    2 * sum(w * (term1 - term2 + term3), na.rm = TRUE)
  }

  # Exact Tweedie log-density matching glmmTMB prior weights: w_i * log f(y_i; mu_i, phi, p)
  # Uses tweedie::dtweedie() with scalar phi/power when available, else exact Dunn & Smyth (2005)
  # compound Poisson-Gamma series expansion (including the normalizing constant a(y, phi, p)).
  tweedie_loglik_exact_series <- function(y, mu, phi, p) {
    n <- length(y)
    out <- numeric(n)
    alpha <- (2 - p) / (1 - p)  # negative for 1 < p < 2
    for (i in seq_len(n)) {
      yi <- y[i]
      mui <- mu[i]
      if (!is.finite(yi) || !is.finite(mui) || mui <= 0 || !is.finite(phi) || phi <= 0) {
        out[i] <- NA_real_
        next
      }
      if (yi <= 0) {
        out[i] <- -(mui^(2 - p)) / (phi * (2 - p))
      } else {
        log_z <- (-alpha) * log(yi) + alpha * log(p - 1) - (1 - alpha) * log(phi) - log(2 - p)
        j_max <- max(1L, as.integer(round((yi^(2 - p)) / (phi * (2 - p)))))
        log_wj <- function(j) j * log_z - lgamma(j + 1) - lgamma(-j * alpha)
        lmax <- log_wj(j_max)
        # Expand upward and downward from j_max until terms < exp(-37) of peak
        j_hi <- j_max
        while (j_hi < j_max + 2000L) {
          val <- log_wj(j_hi + 1L)
          if (val > lmax) lmax <- val
          j_hi <- j_hi + 1L
          if (val < lmax - 37) break
        }
        j_lo <- j_max
        while (j_lo > 1L) {
          val <- log_wj(j_lo - 1L)
          if (val > lmax) lmax <- val
          j_lo <- j_lo - 1L
          if (val < lmax - 37) break
        }
        js <- seq.int(j_lo, j_hi)
        lvals <- log_wj(js)
        lmax <- max(lvals)
        log_W <- lmax + log(sum(exp(lvals - lmax)))
        base_ll <- (yi * (mui^(1 - p)) / (1 - p) - (mui^(2 - p)) / (2 - p)) / phi
        out[i] <- base_ll + log_W - log(yi)
      }
    }
    out
  }

  tweedie_loglik_vec <- function(y, mu, phi, p, w = NULL) {
    mu <- pmax(mu, 1e-12)
    if (is.null(w)) w <- rep(1, length(y))
    if (requireNamespace("tweedie", quietly = TRUE)) {
      ll <- tryCatch({
        d_val <- tweedie::dtweedie(y = y, mu = mu, phi = phi, power = p)
        w * log(pmax(d_val, 1e-300))
      }, error = function(e) NULL)
      if (!is.null(ll) && all(is.finite(ll))) return(ll)
    }
    w * tweedie_loglik_exact_series(y = y, mu = mu, phi = phi, p = p)
  }

  get_tweedie_power <- function(m) {
    tryCatch(
      as.numeric(glmmTMB::family_params(m))[1],
      error = function(e) {
        if ("thetaf" %in% names(m$fit$par)) 1 + stats::plogis(unname(m$fit$par["thetaf"])) else 1.5
      }
    )
  }

  fmt_rho_ci <- function(rho, lo, hi) {
    if (!is.finite(rho)) return("—")
    if (is.finite(lo) && is.finite(hi)) {
      sprintf("%.3f [%.3f, %.3f]", rho, lo, hi)
    } else {
      sprintf("%.3f", rho)
    }
  }

  # Deterministic spatial-block 10-fold assignment via Ward hierarchical clustering
  # (avoids Hartigan-Wong k-means tie-cycling on regular 80 x 80 m quadrat grids)
  make_spatial_blocks <- function(coords, k = 10L, seed = 42L) {
    coords <- as.matrix(coords)
    n <- nrow(coords)
    k_eff <- min(k, max(2L, floor(n / 3L)))
    ok_cols <- apply(coords, 2, function(v) all(is.finite(v)) && stats::sd(v) > 0)
    if (!any(ok_cols)) {
      return(((seq_len(n) - 1L) %% k_eff) + 1L)
    }
    coords_sc <- scale(coords[, ok_cols, drop = FALSE])
    hc <- stats::hclust(stats::dist(coords_sc), method = "ward.D2")
    as.integer(stats::cutree(hc, k = k_eff))
  }

  domain_a_rows <- list()
  domain_b_rows <- list()
  plot_rows     <- list()
  inv_rows      <- list()

  # ==========================================================================
  # 1. CAMPUS MEDOID POINT PROCESSES (lppm & 2D ppm; n = 41 dogs)
  # ==========================================================================
  t_sec1 <- proc.time()[["elapsed"]]
  cat("\n--- 1. Campus Medoid Point Processes (lppm & 2D ppm, exact Berman-Turner LOO CV) ---\n")

  # Load spatial covariate rasters from Stage 1 (they are not re-saved inside 02_point_process.rds)
  load_stage_subset("01_data_and_spatial", c(
    "dist_daily_im", "dist_bldg_im", "dist_fw_im"
  ))
  load_stage_subset("02_point_process", c(
    "medoids_survey_lpp", "route_linnet", "dog_survey_cent_ppp",
    "lppm_null", "lppm_daily", "lppm_multi",
    "ppm_survey_null", "ppm_survey_daily", "ppm_survey_multi"
  ))

  # Refit lightweight lppm objects locally if dropped by Stage 2 save_stage_outputs()
  if (exists("medoids_survey_lpp") && exists("dist_daily_im")) {
    if (!exists("lppm_null") || is.null(get0("lppm_null"))) {
      lppm_null <- tryCatch(spatstat.linnet::lppm(medoids_survey_lpp ~ 1, eps = 2), error = function(e) NULL)
    }
    if (!exists("lppm_daily") || is.null(get0("lppm_daily"))) {
      lppm_daily <- tryCatch(
        spatstat.linnet::lppm(medoids_survey_lpp ~ dist_daily_im, covariates = list(dist_daily_im = dist_daily_im), eps = 2),
        error = function(e) NULL
      )
    }
    if ((!exists("lppm_multi") || is.null(get0("lppm_multi"))) && exists("dist_bldg_im")) {
      lppm_multi <- tryCatch(
        spatstat.linnet::lppm(
          medoids_survey_lpp ~ dist_daily_im + dist_bldg_im,
          covariates = list(dist_daily_im = dist_daily_im, dist_bldg_im = dist_bldg_im), eps = 2
        ),
        error = function(e) NULL
      )
    }
  }

  if (exists("medoids_survey_lpp") && !is.null(get0("lppm_null")) && !is.null(get0("lppm_daily"))) {
    n_med <- spatstat.geom::npoints(medoids_survey_lpp)
    ll0_lppm <- as.numeric(stats::logLik(lppm_null))

    # Exact Berman-Turner fixed-quadrature LOO-dog CV:
    # A Poisson lppm is fitted by spatstat as a weighted quasi-Poisson GLM on
    # the fixed network quadrature scheme. Converting held-out medoid k from
    # y_k = 1/w_k to y_k = 0 (keeping its quadrature weight w_k) preserves the
    # exact total network length L_eff = sum(w_ok) and evaluates the exact
    # network integral Lambda_k = sum(w_ok * exp(X_ok %*% beta_k)) without
    # rebuilding the 6.07 km network quadrature or rasterizing linim grids.
    run_lppm_loo <- function(mod_full, formula_obj, model_label, spec_type) {
      ll1    <- as.numeric(stats::logLik(mod_full))
      r2_lik <- calc_r2_lik(ll1, ll0_lppm, n_med)
      kl_in  <- (ll1 - ll0_lppm) / n_med

      ppm_fit <- if (!is.null(mod_full$fit)) mod_full$fit else mod_full
      gd <- tryCatch(
        spatstat.model::getglmdata(ppm_fit),
        error = function(e) spatstat.model::getglmdata(mod_full)
      )
      is_dat <- tryCatch(
        spatstat.geom::is.data(spatstat.model::quad.ppm(ppm_fit)),
        error = function(e) gd$.mpl.Y > 0
      )

      cov_vars <- all.vars(formula_obj)
      ok <- is.finite(gd$.mpl.W) & gd$.mpl.W > 0 & is.finite(gd$.mpl.Y)
      if (".mpl.SUBSET" %in% names(gd)) ok <- ok & isTRUE_vec(gd$.mpl.SUBSET)
      if (length(cov_vars) > 0L) {
        ok <- ok & stats::complete.cases(gd[, cov_vars, drop = FALSE])
      }

      gd_ok    <- gd[ok, , drop = FALSE]
      is_dat_ok <- as.logical(is_dat[ok])
      X_ok     <- stats::model.matrix(formula_obj, data = gd_ok)
      y_ok     <- as.numeric(gd_ok$.mpl.Y)
      w_ok     <- as.numeric(gd_ok$.mpl.W)
      L_eff    <- sum(w_ok)
      data_idx <- which(is_dat_ok)
      dum_idx  <- which(!is_dat_ok)

      # Verify exact equivalence between Berman-Turner glm.fit and full lppm()
      beta_full <- as.numeric(stats::coef(mod_full))
      fit_check <- suppressWarnings(stats::glm.fit(
        x = X_ok, y = y_ok, weights = w_ok,
        family = stats::quasi(link = "log", variance = "mu"),
        start = beta_full
      ))
      bt_diff <- max(abs(fit_check$coefficients - beta_full), na.rm = TRUE)

      n_fold   <- length(data_idx)
      kl_loo   <- rep(NA_real_, n_fold)
      pred_loo <- rep(NA_real_, n_fold)
      for (k in seq_len(n_fold)) {
        idx_k <- data_idx[k]
        y_tr  <- y_ok
        y_tr[idx_k] <- 0
        fit_k <- tryCatch(
          suppressWarnings(stats::glm.fit(
            x = X_ok, y = y_tr, weights = w_ok,
            family = stats::quasi(link = "log", variance = "mu"),
            start = beta_full
          )),
          error = function(e) NULL
        )
        if (is.null(fit_k) || any(!is.finite(fit_k$coefficients))) next
        eta_all  <- as.numeric(X_ok %*% fit_k$coefficients)
        lam_all  <- exp(pmin(pmax(eta_all, -30), 30))
        Lambda_k <- sum(w_ok * lam_all)
        lam_pt   <- lam_all[idx_k]
        if (is.finite(lam_pt) && lam_pt > 0 && is.finite(Lambda_k) && Lambda_k > 0) {
          rel_k <- lam_pt / (Lambda_k / L_eff)
          pred_loo[k] <- rel_k
          kl_loo[k]   <- log(rel_k)
        }
      }

      # Background suitability along network dummy quadrature points (normalized to mean 1)
      eta_full <- as.numeric(X_ok %*% beta_full)
      lam_full <- exp(pmin(pmax(eta_full, -30), 30))
      bg_lam   <- lam_full[dum_idx]
      bg_w     <- w_ok[dum_idx]
      bg_ok    <- is.finite(bg_lam) & bg_lam > 0 & is.finite(bg_w) & bg_w > 0
      bg_vals  <- if (any(bg_ok)) {
        bg_mean <- sum(bg_w[bg_ok] * bg_lam[bg_ok]) / sum(bg_w[bg_ok])
        bg_lam[bg_ok] / bg_mean
      } else numeric(0)

      boyce_res  <- calc_boyce_cv(pred_loo, bg_vals, n_bins = 10L, B = 1000L, seed = 101L)
      kl_cv_mean <- mean(kl_loo, na.rm = TRUE)

      cat(sprintf("  %s: R2_lik=%.3f | KL_in=%.3f | KL_CV=%.3f nats | Boyce rho_CV=%s [BT max|dbeta|=%.1e, n_quad=%d]\n",
                  model_label, r2_lik, kl_in, kl_cv_mean,
                  fmt_rho_ci(boyce_res$rho, boyce_res$lo, boyce_res$hi), bt_diff, nrow(X_ok)))

      rm(gd, gd_ok, X_ok, y_ok, w_ok, fit_check)

      list(
        row = tibble::tibble(
          Domain        = "A. Spatial Distribution / Intensity",
          Scale         = "Individual / Campus route",
          Model         = model_label,
          Spec          = spec_type,
          n_units       = sprintf("%d medoids", n_med),
          CV_Scheme     = sprintf("LOO-dog (%d folds)", n_med),
          Rho_CV_CI     = fmt_rho_ci(boyce_res$rho, boyce_res$lo, boyce_res$hi),
          KL_CV_nats    = round(kl_cv_mean, 3),
          R2_lik_CV     = round(calc_r2_lik_cv(kl_cv_mean), 3),
          R2_lik        = round(r2_lik, 3),
          GLM_D2        = "—",
          Notes         = "10-bin Boyce on network (exact Berman-Turner quadrature LOO)"
        ),
        plot = tibble::tibble(
          Domain = "A. Spatial Distribution",
          Metric_Group = "Binned suitability (10-bin Boyce)",
          Label  = "Campus route\n(lppm, n = 41)",
          Spec   = spec_type,
          rho_cv = boyce_res$rho, rho_lo = boyce_res$lo, rho_hi = boyce_res$hi,
          kl_cv  = kl_cv_mean, r2_lik = r2_lik, r2_lik_cv = calc_r2_lik_cv(kl_cv_mean)
        ),
        kl_cv = kl_cv_mean, r2_lik = r2_lik, r2_lik_cv = calc_r2_lik_cv(kl_cv_mean), rho_cv = boyce_res$rho
      )
    }

    isTRUE_vec <- function(x) !is.na(x) & as.logical(x)

    res_lppm_daily <- run_lppm_loo(
      lppm_daily, ~ dist_daily_im,
      "Linear-network lppm (daily food only)", "Food-only"
    )
    domain_a_rows[["lppm_daily"]] <- res_lppm_daily$row
    plot_rows[["lppm_daily"]]     <- res_lppm_daily$plot

    row_100m_lppm <- tryCatch({
      b_vec  <- stats::coef(lppm_daily)
      se_vec <- sqrt(diag(stats::vcov(lppm_daily)))
      if ("dist_daily_im" %in% names(b_vec)) {
        b  <- as.numeric(b_vec["dist_daily_im"])
        se <- as.numeric(se_vec["dist_daily_im"])
        tibble::tibble(
          Model = "Campus route medoids (lppm, aligned, n = 41)",
          Ratio_per_100m = sprintf("%.2f [%.2f, %.2f]", exp(100 * b), exp(100 * (b - 1.96 * se)), exp(100 * (b + 1.96 * se))),
          Response_Quantity = "Medoid intensity on route network"
        )
      } else NULL
    }, error = function(e) NULL)

    if (exists("lppm_multi") && !is.null(lppm_multi)) {
      res_lppm_multi <- run_lppm_loo(
        lppm_multi, ~ dist_daily_im + dist_bldg_im,
        "Linear-network lppm (daily food + buildings)", "Full primary"
      )
      domain_a_rows[["lppm_multi"]] <- res_lppm_multi$row
      plot_rows[["lppm_multi"]]     <- res_lppm_multi$plot
    }

    # --- Automated Unit-Invariance Audit (m -> km on lppm_daily) ---
    tryCatch({
      med_km  <- spatstat.geom::rescale(medoids_survey_lpp, 1000, "km")
      cov_km  <- spatstat.geom::rescale(dist_daily_im, 1000, "km")
      m0_km   <- spatstat.linnet::lppm(med_km ~ 1, eps = 0.002)
      m1_km   <- spatstat.linnet::lppm(med_km ~ dist_daily_im, covariates = list(dist_daily_im = cov_km), eps = 0.002)
      ll0_m   <- as.numeric(stats::logLik(lppm_null))
      ll1_m   <- as.numeric(stats::logLik(lppm_daily))
      ll0_km  <- as.numeric(stats::logLik(m0_km))
      ll1_km  <- as.numeric(stats::logLik(m1_km))
      mcf_m   <- 1 - ll1_m / ll0_m
      mcf_km  <- 1 - ll1_km / ll0_km
      r2_m    <- calc_r2_lik(ll1_m, ll0_m, n_med)
      r2_km   <- calc_r2_lik(ll1_km, ll0_km, n_med)
      kl_m    <- (ll1_m - ll0_m) / n_med
      kl_km   <- (ll1_km - ll0_km) / n_med
      diff_r2 <- abs(r2_m - r2_km)
      diff_kl <- abs(kl_m - kl_km)
      cat(sprintf("  [INVARIANCE CHECK lppm m vs km] McFadden: %.4f (m) vs %.4f (km) [INVALID] | R2_lik diff=%.2e | KL diff=%.2e [PASS=%s]\n",
                  mcf_m, mcf_km, diff_r2, diff_kl, diff_r2 < 1e-6 && diff_kl < 1e-6))
      inv_rows[["lppm_unit"]] <- tibble::tibble(
        Check          = "Coordinate-unit invariance (lppm daily food: m vs. km)",
        Metric_Tested  = "Unit-invariant R2_lik & KL gain (vs. legacy McFadden R2)",
        Baseline_Value = sprintf("R2_lik=%.4f, KL=%.4f (McFadden=%.4f)", r2_m, kl_m, mcf_m),
        Perturbed_Value = sprintf("R2_lik=%.4f, KL=%.4f (McFadden=%.4f)", r2_km, kl_km, mcf_km),
        Max_Abs_Diff   = sprintf("R2_lik: %.1e; KL: %.1e", diff_r2, diff_kl),
        Status         = ifelse(diff_r2 < 1e-6 && diff_kl < 1e-6, "PASS", "CHECK")
      )
      rm(med_km, cov_km, m0_km, m1_km)
    }, error = function(e) cat("  Unit-invariance check warning:", conditionMessage(e), "\n"))
  }

  # 2D ppm in-sample unit-invariant benchmark (for Table S73 completeness)
  if (exists("dog_survey_cent_ppp") && exists("dist_daily_im")) {
    if (!exists("ppm_survey_null") || is.null(get0("ppm_survey_null"))) {
      ppm_survey_null <- tryCatch(spatstat.model::ppm(dog_survey_cent_ppp ~ 1), error = function(e) NULL)
    }
    if (!exists("ppm_survey_daily") || is.null(get0("ppm_survey_daily"))) {
      ppm_survey_daily <- tryCatch(
        spatstat.model::ppm(dog_survey_cent_ppp ~ dist_daily_im, covariates = list(dist_daily_im = dist_daily_im)),
        error = function(e) NULL
      )
    }
    if ((!exists("ppm_survey_multi") || is.null(get0("ppm_survey_multi"))) && exists("dist_bldg_im") && exists("dist_fw_im")) {
      ppm_survey_multi <- tryCatch(
        spatstat.model::ppm(
          dog_survey_cent_ppp ~ dist_daily_im + dist_bldg_im + dist_fw_im,
          covariates = list(dist_daily_im = dist_daily_im, dist_bldg_im = dist_bldg_im, dist_fw_im = dist_fw_im)
        ),
        error = function(e) NULL
      )
    }
  }

  if (exists("dog_survey_cent_ppp") && !is.null(get0("ppm_survey_null")) && !is.null(get0("ppm_survey_daily"))) {
    n_2d     <- spatstat.geom::npoints(dog_survey_cent_ppp)
    ll0_2d   <- as.numeric(stats::logLik(ppm_survey_null))
    ll1_2d_d <- as.numeric(stats::logLik(ppm_survey_daily))
    r2_2d_d  <- calc_r2_lik(ll1_2d_d, ll0_2d, n_2d)
    kl_2d_d  <- (ll1_2d_d - ll0_2d) / n_2d
    domain_a_rows[["ppm_2d_daily"]] <- tibble::tibble(
      Domain = "A. Spatial Distribution / Intensity", Scale = "Individual / Campus 2D",
      Model = "2D medoid ppm (daily food only)", Spec = "Food-only",
      n_units = sprintf("%d medoids", n_2d), CV_Scheme = "In-sample (2D benchmark)",
      Rho_CV_CI = "—", KL_CV_nats = NA_real_, R2_lik_CV = NA_real_, R2_lik = round(r2_2d_d, 3),
      GLM_D2 = "—", Notes = sprintf("In-sample benchmark only (KL/n=%.3f nats; route-confounded 2D)", kl_2d_d)
    )
    if (exists("ppm_survey_multi") && !is.null(ppm_survey_multi)) {
      ll1_2d_m <- as.numeric(stats::logLik(ppm_survey_multi))
      r2_2d_m  <- calc_r2_lik(ll1_2d_m, ll0_2d, n_2d)
      kl_2d_m  <- (ll1_2d_m - ll0_2d) / n_2d
      domain_a_rows[["ppm_2d_multi"]] <- tibble::tibble(
        Domain = "A. Spatial Distribution / Intensity", Scale = "Individual / Campus 2D",
        Model = "2D medoid ppm (daily food + buildings + footways)", Spec = "Full primary",
        n_units = sprintf("%d medoids", n_2d), CV_Scheme = "In-sample (2D benchmark)",
        Rho_CV_CI = "—", KL_CV_nats = NA_real_, R2_lik_CV = NA_real_, R2_lik = round(r2_2d_m, 3),
        GLM_D2 = "—", Notes = sprintf("In-sample benchmark only (KL/n=%.3f nats; route-confounded 2D)", kl_2d_m)
      )
    }
  }

  # Release all spatstat objects before entering Section 2
  rm(list = intersect(ls(), c(
    "medoids_survey_lpp", "route_linnet", "dist_daily_im", "dist_bldg_im",
    "dist_fw_im", "dog_survey_cent_ppp",
    "lppm_null", "lppm_daily", "lppm_multi",
    "ppm_survey_null", "ppm_survey_daily", "ppm_survey_multi"
  )))
  invisible(gc(FALSE))
  cat(sprintf("  [Section 1 completed in %.1fs]\n", proc.time()[["elapsed"]] - t_sec1))

  # ==========================================================================
  # 2. LOCAL QUADRAT SCALE (80 x 80 m NB & Tweedie; n = 52 surveyed quadrats)
  # ==========================================================================
  t_sec2 <- proc.time()[["elapsed"]]
  cat("\n--- 2. Local Quadrat Scale (80 x 80 m NB & Tweedie, 10-fold spatial-block CV) ---\n")

  load_stage_subset("01_data_and_spatial", c("quadrats"))
  load_stage_subset("03_quadrat_models",   c("model_data_survey_corridor"))

  if (exists("model_data_survey_corridor") && !is.null(model_data_survey_corridor)) {
    qdf <- as.data.frame(model_data_survey_corridor)
    n_q <- nrow(qdf)

    # Extract quadrat centroid coordinates for spatial-block CV
    q_coords <- NULL
    if (exists("quadrats") && inherits(quadrats, "sf") && "quad_id" %in% names(qdf)) {
      q_sf <- quadrats |> dplyr::filter(quad_id %in% qdf$quad_id)
      q_sf <- q_sf[match(qdf$quad_id, q_sf$quad_id), ]
      q_coords <- sf::st_coordinates(sf::st_centroid(sf::st_geometry(q_sf)))
      rm(q_sf)
    } else if (all(c("X", "Y") %in% names(qdf))) {
      q_coords <- as.matrix(qdf[, c("X", "Y")])
    } else {
      q_coords <- cbind(seq_len(n_q), rep(0, n_q))
    }
    q_folds <- make_spatial_blocks(q_coords, k = 10L, seed = 42L)
    k_q     <- length(unique(q_folds))
    q_fold_ids <- sort(unique(q_folds))

    # Cache intercept-only null glmmTMB fits once per family/response across folds
    fit_quadrat_null_cache <- function(formula_null, fam_obj, fam_type, y_col) {
      m_null   <- glmmTMB::glmmTMB(formula_null, family = fam_obj, data = qdf)
      ll0      <- as.numeric(stats::logLik(m_null))
      mu_null  <- as.numeric(stats::fitted(m_null))
      phi_null <- as.numeric(stats::sigma(m_null))
      pw_null  <- if (fam_type == "tweedie") get_tweedie_power(m_null) else NA_real_
      rm(m_null)
      ll0_folds  <- vector("list", length(q_fold_ids))
      mu0_folds  <- vector("list", length(q_fold_ids))
      names(ll0_folds) <- as.character(q_fold_ids)
      names(mu0_folds) <- as.character(q_fold_ids)
      for (fl in q_fold_ids) {
        tr <- qdf[q_folds != fl, , drop = FALSE]
        te <- qdf[q_folds == fl, , drop = FALSE]
        m0_k <- tryCatch(glmmTMB::glmmTMB(formula_null, family = fam_obj, data = tr), error = function(e) NULL)
        if (is.null(m0_k)) next
        mu_0 <- tryCatch(as.numeric(stats::predict(m0_k, newdata = te, type = "response")), error = function(e) rep(NA_real_, nrow(te)))
        mu0_folds[[as.character(fl)]] <- mu_0
        if (fam_type == "nb2") {
          th_0 <- as.numeric(stats::sigma(m0_k))
          ll0_folds[[as.character(fl)]] <- stats::dnbinom(te[[y_col]], mu = pmax(mu_0, 1e-12), size = th_0, log = TRUE)
        } else {
          pw_0  <- get_tweedie_power(m0_k)
          phi_0 <- as.numeric(stats::sigma(m0_k))
          ll0_folds[[as.character(fl)]] <- tweedie_loglik_vec(te[[y_col]], mu_0, phi_0, pw_0)
        }
        rm(m0_k)
      }
      invisible(gc(FALSE))
      list(ll0 = ll0, mu_null = mu_null, phi_null = phi_null, pw_null = pw_null,
           ll0_folds = ll0_folds, mu0_folds = mu0_folds)
    }

    run_quadrat_cv <- function(formula_full, null_cache, fam_obj, fam_type, y_col, model_label, spec_type, plot_label = NULL) {
      m_full  <- glmmTMB::glmmTMB(formula_full, family = fam_obj, data = qdf)
      ll1     <- as.numeric(stats::logLik(m_full))
      ll0     <- null_cache$ll0
      r2_lik  <- calc_r2_lik(ll1, ll0, n_q)

      # Exact GLM D2 / D2_adj at fixed dispersion/power of full model
      y_all   <- qdf[[y_col]]
      mu_full <- as.numeric(stats::fitted(m_full))
      mu_null <- null_cache$mu_null
      k_par   <- length(glmmTMB::fixef(m_full)$cond)
      ll_check_diff <- NA_real_
      if (fam_type == "nb2") {
        th <- as.numeric(stats::sigma(m_full))
        d_full <- nb2_deviance(y_all, mu_full, th)
        d_null <- nb2_deviance(y_all, mu_null, th)
      } else {
        pw <- get_tweedie_power(m_full)
        phi_full <- as.numeric(stats::sigma(m_full))
        d_full <- tweedie_deviance(y_all, mu_full, pw)
        d_null <- tweedie_deviance(y_all, mu_null, pw)
        # Verify exact in-sample Tweedie log-likelihood parity against glmmTMB::logLik()
        ll1_chk <- sum(tweedie_loglik_vec(y_all, mu_full, phi_full, pw))
        ll0_chk <- sum(tweedie_loglik_vec(y_all, mu_null, null_cache$phi_null, null_cache$pw_null))
        ll_check_diff <- abs((ll1_chk - ll0_chk) - (ll1 - ll0))
      }
      rm(m_full)
      d2     <- if (is.finite(d_null) && d_null > 0) max(0, 1 - d_full / d_null) else NA_real_
      d2_adj <- if (is.finite(d2) && n_q > k_par) 1 - ((n_q - 1) / (n_q - k_par)) * (1 - d2) else NA_real_

      # 10-fold spatial-block CV on effort-standardized rates (y / walkway_area_ha)
      obs_rate_cv  <- rep(NA_real_, n_q)
      pred_rate_cv <- rep(NA_real_, n_q)
      mu_full_cv   <- rep(NA_real_, n_q)
      mu_null_cv   <- rep(NA_real_, n_q)
      kl_cv_vec    <- rep(NA_real_, n_q)

      for (fl in q_fold_ids) {
        tr <- qdf[q_folds != fl, , drop = FALSE]
        te <- qdf[q_folds == fl, , drop = FALSE]
        idx_te <- which(q_folds == fl)
        ll_0_te <- null_cache$ll0_folds[[as.character(fl)]]
        mu_0_te <- null_cache$mu0_folds[[as.character(fl)]]
        if (is.null(ll_0_te)) next

        mf_k <- tryCatch(glmmTMB::glmmTMB(formula_full, family = fam_obj, data = tr), error = function(e) NULL)
        if (is.null(mf_k)) next

        mu_f <- tryCatch(as.numeric(stats::predict(mf_k, newdata = te, type = "response")), error = function(e) rep(NA_real_, nrow(te)))
        obs_rate_cv[idx_te]  <- te[[y_col]] / te$walkway_area_ha
        pred_rate_cv[idx_te] <- mu_f / te$walkway_area_ha
        mu_full_cv[idx_te]   <- mu_f
        mu_null_cv[idx_te]   <- mu_0_te

        if (fam_type == "nb2") {
          th_f <- as.numeric(stats::sigma(mf_k))
          ll_f_te <- stats::dnbinom(te[[y_col]], mu = pmax(mu_f, 1e-12), size = th_f, log = TRUE)
          kl_cv_vec[idx_te] <- ll_f_te - ll_0_te
        } else {
          pw_f  <- get_tweedie_power(mf_k)
          phi_f <- as.numeric(stats::sigma(mf_k))
          ll_f_te <- tweedie_loglik_vec(te[[y_col]], mu_f, phi_f, pw_f)
          kl_cv_vec[idx_te] <- ll_f_te - ll_0_te
        }
        rm(mf_k)
      }
      invisible(gc(FALSE))

      d2_cv <- NA_real_
      ok_cv <- is.finite(mu_full_cv) & is.finite(mu_null_cv)
      if (any(ok_cv)) {
        if (fam_type == "nb2") {
          d_cv_f <- nb2_deviance(y_all[ok_cv], mu_full_cv[ok_cv], th)
          d_cv_0 <- nb2_deviance(y_all[ok_cv], mu_null_cv[ok_cv], th)
        } else {
          d_cv_f <- tweedie_deviance(y_all[ok_cv], mu_full_cv[ok_cv], pw)
          d_cv_0 <- tweedie_deviance(y_all[ok_cv], mu_null_cv[ok_cv], pw)
        }
        if (is.finite(d_cv_0) && d_cv_0 > 0) d2_cv <- 1 - d_cv_f / d_cv_0
      }

      cor_res   <- boot_spearman_ci(obs_rate_cv, pred_rate_cv, B = 1000L, seed = 202L)
      kl_cv     <- mean(kl_cv_vec, na.rm = TRUE)
      r2_lik_cv <- calc_r2_lik_cv(kl_cv)

      chk_str <- if (is.finite(ll_check_diff)) sprintf(" [ll_chk=%.1e]", ll_check_diff) else ""
      cat(sprintf("  %s: rho_CV=%s | r_CV=%.3f | KL_CV=%.3f nats | R2_lik_CV=%.3f | R2_lik=%.3f | D2=%.3f (adj=%.3f; D2_CV=%.3f)%s\n",
                  model_label, fmt_rho_ci(cor_res$rho, cor_res$lo, cor_res$hi),
                  ifelse(is.finite(cor_res$r), cor_res$r, NA_real_), kl_cv, r2_lik_cv, r2_lik, d2, d2_adj, d2_cv, chk_str))

      out_row <- tibble::tibble(
        Domain     = "A. Spatial Distribution / Intensity",
        Scale      = "Local (80 x 80 m quadrats)",
        Model      = model_label,
        Spec       = spec_type,
        n_units    = sprintf("%d quadrats", n_q),
        CV_Scheme  = sprintf("%d-fold spatial-block", k_q),
        Rho_CV_CI  = fmt_rho_ci(cor_res$rho, cor_res$lo, cor_res$hi),
        KL_CV_nats = round(kl_cv, 3),
        R2_lik_CV  = round(r2_lik_cv, 3),
        R2_lik     = round(r2_lik, 3),
        GLM_D2     = sprintf("%.3f (adj %.3f)", d2, d2_adj),
        Notes      = sprintf("Effort-standardized rates (y/E vs mu_hat/E); D2_CV=%.3f", d2_cv)
      )
      out_plot <- if (!is.null(plot_label)) {
        tibble::tibble(
          Domain       = "A. Spatial Distribution",
          Metric_Group = "Unbinned units (Spearman rho_CV)",
          Label        = plot_label,
          Spec         = spec_type,
          rho_cv       = cor_res$rho, rho_lo = cor_res$lo, rho_hi = cor_res$hi,
          kl_cv        = kl_cv, r2_lik = r2_lik, r2_lik_cv = r2_lik_cv
        )
      } else NULL
      list(row = out_row, plot = out_plot, rho_cv = cor_res$rho, r_cv = cor_res$r,
           kl_cv = kl_cv, r2_lik = r2_lik, r2_lik_cv = r2_lik_cv, d2 = d2, d2_adj = d2_adj)
    }

    f_nb_null <- ind_dog ~ 1 + offset(log(walkway_area_ha))
    f_nb_food <- ind_dog ~ dist_daily_z + offset(log(walkway_area_ha))
    f_nb_full <- ind_dog ~ prov_intensity_z + dist_daily_z + dist_interm_z + dist_deact_z + dist_buildings_z + offset(log(walkway_area_ha))
    nc_nb     <- fit_quadrat_null_cache(f_nb_null, glmmTMB::nbinom2, "nb2", "ind_dog")

    res_q_nb_food <- run_quadrat_cv(f_nb_food, nc_nb, glmmTMB::nbinom2, "nb2", "ind_dog",
                                    "Quadrat NB (daily food only)", "Food-only", "Local quadrats\n(NB, n = 52)")
    res_q_nb_full <- run_quadrat_cv(f_nb_full, nc_nb, glmmTMB::nbinom2, "nb2", "ind_dog",
                                    "Quadrat NB (5-predictor primary)", "Full primary", "Local quadrats\n(NB, n = 52)")
    rm(nc_nb)

    f_tw_null <- residency_dog ~ 1 + offset(log(walkway_area_ha))
    f_tw_food <- residency_dog ~ dist_daily_z + offset(log(walkway_area_ha))
    f_tw_full <- residency_dog ~ prov_intensity_z + dist_daily_z + dist_interm_z + dist_deact_z + dist_buildings_z + offset(log(walkway_area_ha))
    nc_tw     <- fit_quadrat_null_cache(f_tw_null, glmmTMB::tweedie(link = "log"), "tweedie", "residency_dog")

    res_q_tw_food <- run_quadrat_cv(f_tw_food, nc_tw, glmmTMB::tweedie(link = "log"), "tweedie", "residency_dog",
                                    "Quadrat Tweedie (daily food only)", "Food-only", "Local quadrats\n(Tweedie, n = 52)")
    res_q_tw_full <- run_quadrat_cv(f_tw_full, nc_tw, glmmTMB::tweedie(link = "log"), "tweedie", "residency_dog",
                                    "Quadrat Tweedie (5-predictor primary)", "Full primary", "Local quadrats\n(Tweedie, n = 52)")
    rm(nc_tw)

    row_100m_quad_nb <- tryCatch({
      m_nb_100m <- glmmTMB::glmmTMB(f_nb_full, family = glmmTMB::nbinom2, data = model_data_survey_corridor)
      cf <- summary(m_nb_100m)$coefficients$cond
      sd_d <- stats::sd(model_data_survey_corridor$dist_daily_food_m, na.rm = TRUE)
      if ("dist_daily_z" %in% rownames(cf) && is.finite(sd_d) && sd_d > 0) {
        b  <- cf["dist_daily_z", "Estimate"] * (100 / sd_d)
        se <- cf["dist_daily_z", "Std. Error"] * (100 / sd_d)
        tibble::tibble(
          Model = "Local quadrats (NB GLM, aligned, n = 52)",
          Ratio_per_100m = sprintf("%.2f [%.2f, %.2f]", exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se)),
          Response_Quantity = "Unique dogs per survey-strip area"
        )
      } else NULL
    }, error = function(e) NULL)

    row_100m_quad_tw <- tryCatch({
      m_tw_100m <- glmmTMB::glmmTMB(f_tw_full, family = glmmTMB::tweedie(link = "log"), data = model_data_survey_corridor)
      cf <- summary(m_tw_100m)$coefficients$cond
      sd_d <- stats::sd(model_data_survey_corridor$dist_daily_food_m, na.rm = TRUE)
      if ("dist_daily_z" %in% rownames(cf) && is.finite(sd_d) && sd_d > 0) {
        b  <- cf["dist_daily_z", "Estimate"] * (100 / sd_d)
        se <- cf["dist_daily_z", "Std. Error"] * (100 / sd_d)
        tibble::tibble(
          Model = "Local quadrats (Tweedie GLM, aligned, n = 52)",
          Ratio_per_100m = sprintf("%.2f [%.2f, %.2f]", exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se)),
          Response_Quantity = "Individual-weighted relative use"
        )
      } else NULL
    }, error = function(e) NULL)

    row_s0_pole_r <- tryCatch({
      if (all(c("dist_human_food_m", "dist_daily_feeder_m") %in% names(model_data_survey_corridor))) {
        tibble::tibble(
          Metric = "Quadrat distance correlation: permanent outlets vs. daily community stations",
          Value  = sprintf("r = %.3f", stats::cor(model_data_survey_corridor$dist_human_food_m, model_data_survey_corridor$dist_daily_feeder_m, use = "complete.obs")),
          Scope  = sprintf("Surveyed quadrats (n = %d)", nrow(model_data_survey_corridor))
        )
      } else NULL
    }, error = function(e) NULL)

    domain_a_rows[["q_nb_food"]] <- res_q_nb_food$row
    domain_a_rows[["q_nb_full"]] <- res_q_nb_full$row
    domain_a_rows[["q_tw_food"]] <- res_q_tw_food$row
    domain_a_rows[["q_tw_full"]] <- res_q_tw_full$row
    plot_rows[["q_nb_food"]]     <- res_q_nb_food$plot
    plot_rows[["q_nb_full"]]     <- res_q_nb_full$plot
    plot_rows[["q_tw_food"]]     <- res_q_tw_food$plot
    plot_rows[["q_tw_full"]]     <- res_q_tw_full$plot
  }

  rm(list = intersect(ls(), c("quadrats", "model_data_survey_corridor", "qdf", "q_coords", "q_folds", "q_fold_ids")))
  invisible(gc(FALSE))
  cat(sprintf("  [Section 2 completed in %.1fs]\n", proc.time()[["elapsed"]] - t_sec2))

  # ==========================================================================
  # 3. MATCHED BUILDING PERIMETERS (<5 m Tweedie; n = 67 buildings)
  # ==========================================================================
  t_sec3 <- proc.time()[["elapsed"]]
  cat("\n--- 3. Matched Building Perimeters (<5 m Tweedie, 10-fold spatial-block CV) ---\n")

  load_stage_subset("01_data_and_spatial", c("predios_classified"))
  load_stage_subset("05_building_models",  c("res_bldg_survey", "res_bldg_full", "cent_lookup"))

  if (exists("res_bldg_survey") && !is.null(res_bldg_survey$bldg_counts)) {
    prep_bldg_df <- function(bc_df) {
      df <- as.data.frame(bc_df)
      if (!"w_norm" %in% names(df) && "corridor_equiv_km" %in% names(df)) {
        df$w_norm <- df$corridor_equiv_km / mean(df$corridor_equiv_km, na.rm = TRUE)
      }
      if (!"w_norm" %in% names(df)) df$w_norm <- 1
      if (exists("cent_lookup") && is.data.frame(cent_lookup) && !"cent_x" %in% names(df) && "building_id" %in% names(df)) {
        df <- dplyr::left_join(df, cent_lookup, by = "building_id")
      }
      if (!all(c("cent_x", "cent_y") %in% names(df)) && exists("predios_classified") && inherits(predios_classified, "sf") && "building_id" %in% names(df)) {
        xy <- sf::st_coordinates(sf::st_centroid(sf::st_geometry(predios_classified)))
        lk <- tibble::tibble(building_id = predios_classified$building_id, cent_x = xy[, 1], cent_y = xy[, 2])
        df <- dplyr::left_join(df, lk, by = "building_id")
      }
      df
    }

    build_bldg_folds <- function(bdf) {
      n_b <- nrow(bdf)
      if (all(c("cent_x", "cent_y") %in% names(bdf))) {
        b_coords <- as.matrix(bdf[, c("cent_x", "cent_y")])
      } else if (all(c("X", "Y") %in% names(bdf))) {
        b_coords <- as.matrix(bdf[, c("X", "Y")])
      } else if (all(c("cx", "cy") %in% names(bdf))) {
        b_coords <- as.matrix(bdf[, c("cx", "cy")])
      } else {
        b_coords <- matrix(seq_len(n_b), ncol = 1)
      }
      make_spatial_blocks(b_coords, k = 10L, seed = 42L)
    }

    # Cache intercept-only Tweedie null fits once per building dataset across folds
    fit_bldg_null_cache <- function(bdf, b_folds, f_null = All_rate ~ 1) {
      b_fold_ids <- sort(unique(b_folds))
      m_null   <- glmmTMB::glmmTMB(f_null, family = glmmTMB::tweedie(link = "log"), weights = w_norm, data = bdf)
      ll0      <- as.numeric(stats::logLik(m_null))
      mu_null  <- as.numeric(stats::fitted(m_null))
      phi_null <- as.numeric(stats::sigma(m_null))
      pw_null  <- get_tweedie_power(m_null)
      rm(m_null)
      ll0_folds <- vector("list", length(b_fold_ids))
      mu0_folds <- vector("list", length(b_fold_ids))
      names(ll0_folds) <- as.character(b_fold_ids)
      names(mu0_folds) <- as.character(b_fold_ids)
      for (fl in b_fold_ids) {
        tr <- bdf[b_folds != fl, , drop = FALSE]
        te <- bdf[b_folds == fl, , drop = FALSE]
        m0_k <- tryCatch(glmmTMB::glmmTMB(f_null, family = glmmTMB::tweedie(link = "log"), weights = w_norm, data = tr), error = function(e) NULL)
        if (is.null(m0_k)) next
        mu_0 <- tryCatch(as.numeric(stats::predict(m0_k, newdata = te, type = "response")), error = function(e) rep(NA_real_, nrow(te)))
        mu0_folds[[as.character(fl)]] <- mu_0
        ll0_folds[[as.character(fl)]] <- tweedie_loglik_vec(te$All_rate, mu_0, as.numeric(stats::sigma(m0_k)), get_tweedie_power(m0_k), w = te$w_norm)
        rm(m0_k)
      }
      invisible(gc(FALSE))
      list(ll0 = ll0, mu_null = mu_null, phi_null = phi_null, pw_null = pw_null,
           ll0_folds = ll0_folds, mu0_folds = mu0_folds)
    }

    run_bldg_cv <- function(bdf, b_folds, null_cache, formula_full, model_label, spec_type, plot_label = NULL) {
      n_b        <- nrow(bdf)
      b_fold_ids <- sort(unique(b_folds))
      k_b        <- length(b_fold_ids)

      m_full <- glmmTMB::glmmTMB(formula_full, family = glmmTMB::tweedie(link = "log"), weights = w_norm, data = bdf)
      ll1    <- as.numeric(stats::logLik(m_full))
      ll0    <- null_cache$ll0
      r2_lik <- calc_r2_lik(ll1, ll0, n_b)

      pw       <- get_tweedie_power(m_full)
      phi_full <- as.numeric(stats::sigma(m_full))
      mu_full  <- as.numeric(stats::fitted(m_full))
      d_full   <- tweedie_deviance(bdf$All_rate, mu_full, pw, w = bdf$w_norm)
      d_null   <- tweedie_deviance(bdf$All_rate, null_cache$mu_null, pw, w = bdf$w_norm)
      k_par    <- length(glmmTMB::fixef(m_full)$cond)
      # Verify exact in-sample weighted Tweedie log-likelihood parity against glmmTMB::logLik()
      ll1_chk  <- sum(tweedie_loglik_vec(bdf$All_rate, mu_full, phi_full, pw, w = bdf$w_norm))
      ll0_chk  <- sum(tweedie_loglik_vec(bdf$All_rate, null_cache$mu_null, null_cache$phi_null, null_cache$pw_null, w = bdf$w_norm))
      ll_check_diff <- abs((ll1_chk - ll0_chk) - (ll1 - ll0))
      rm(m_full)
      d2     <- if (is.finite(d_null) && d_null > 0) max(0, 1 - d_full / d_null) else NA_real_
      d2_adj <- if (is.finite(d2) && n_b > k_par) 1 - ((n_b - 1) / (n_b - k_par)) * (1 - d2) else NA_real_

      obs_cv        <- rep(NA_real_, n_b)
      pred_cv       <- rep(NA_real_, n_b)
      score_tie_cv  <- rep(NA_real_, n_b)
      mu_null_cv    <- rep(NA_real_, n_b)
      kl_vec        <- rep(NA_real_, n_b)
      fold_rhos     <- numeric(0)
      fold_aucs     <- numeric(0)
      is_binary_mod <- (k_par == 2L && "has_food" %in% all.vars(formula_full))

      for (fl in b_fold_ids) {
        tr <- bdf[b_folds != fl, , drop = FALSE]
        te <- bdf[b_folds == fl, , drop = FALSE]
        idx_te  <- which(b_folds == fl)
        ll_0_te <- null_cache$ll0_folds[[as.character(fl)]]
        mu_0_te <- null_cache$mu0_folds[[as.character(fl)]]
        if (is.null(ll_0_te)) next

        mf_k <- tryCatch(glmmTMB::glmmTMB(formula_full, family = glmmTMB::tweedie(link = "log"), weights = w_norm, data = tr), error = function(e) NULL)
        if (is.null(mf_k)) next
        mu_f <- tryCatch(as.numeric(stats::predict(mf_k, newdata = te, type = "response")), error = function(e) rep(NA_real_, nrow(te)))
        fe_k <- glmmTMB::fixef(mf_k)$cond

        # Tie-preserving out-of-sample discrimination score (avoids leave-block-out
        # intercept-shift anti-ranking of within-class ties across pooled folds):
        #   - Binary food model: sign(beta_food_k) * I(has_food)
        #   - Multi-class discrete model: reference-anchored linear predictor (log(mu_f) - beta_0_k)
        if (is_binary_mod && length(fe_k) >= 2L) {
          score_k <- sign(unname(fe_k[2L])) * as.numeric(te$has_food)
        } else {
          score_k <- round(log(pmax(mu_f, 1e-12)) - unname(fe_k[1L]), 6)
        }

        obs_cv[idx_te]       <- te$All_rate
        pred_cv[idx_te]      <- mu_f
        score_tie_cv[idx_te] <- score_k
        mu_null_cv[idx_te]   <- mu_0_te

        # Within-fold rank correlation & Mann-Whitney AUC for folds with >=2 predicted classes
        if (length(unique(score_k[is.finite(score_k)])) >= 2L && stats::sd(te$All_rate, na.rm = TRUE) > 0) {
          fold_rhos <- c(fold_rhos, suppressWarnings(stats::cor(te$All_rate, score_k, method = "spearman")))
          if ("has_food" %in% names(te) && length(unique(te$has_food)) == 2L) {
            y1 <- te$All_rate[as.logical(te$has_food)]
            y0 <- te$All_rate[!as.logical(te$has_food)]
            if (length(y1) > 0L && length(y0) > 0L) {
              auc_k <- mean(vapply(y1, function(v) mean(v > y0) + 0.5 * mean(v == y0), numeric(1)))
              fold_aucs <- c(fold_aucs, auc_k)
            }
          }
        }

        ll_f_te <- tweedie_loglik_vec(te$All_rate, mu_f, as.numeric(stats::sigma(mf_k)), get_tweedie_power(mf_k), w = te$w_norm)
        kl_vec[idx_te] <- ll_f_te - ll_0_te
        rm(mf_k)
      }
      invisible(gc(FALSE))

      d2_cv <- NA_real_
      ok_cv <- is.finite(pred_cv) & is.finite(mu_null_cv)
      if (any(ok_cv)) {
        d_cv_f <- tweedie_deviance(bdf$All_rate[ok_cv], pred_cv[ok_cv], pw, w = bdf$w_norm[ok_cv])
        d_cv_0 <- tweedie_deviance(bdf$All_rate[ok_cv], mu_null_cv[ok_cv], pw, w = bdf$w_norm[ok_cv])
        if (is.finite(d_cv_0) && d_cv_0 > 0) d2_cv <- 1 - d_cv_f / d_cv_0
      }

      cor_res   <- boot_spearman_ci(obs_cv, score_tie_cv, B = 1000L, seed = 303L)
      kl_cv     <- mean(kl_vec, na.rm = TRUE)
      r2_lik_cv <- calc_r2_lik_cv(kl_cv)
      wfold_rho <- if (length(fold_rhos) > 0L) mean(fold_rhos, na.rm = TRUE) else NA_real_
      wfold_auc <- if (length(fold_aucs) > 0L) mean(fold_aucs, na.rm = TRUE) else NA_real_

      cat(sprintf("  %s: tie-preserved rho_CV=%s (within-fold rho=%.3f, AUC=%.3f) | KL_CV=%.3f nats | R2_lik_CV=%.3f | R2_lik=%.3f | D2=%.3f (adj=%.3f; D2_CV=%.3f) [ll_chk=%.1e]\n",
                  model_label, fmt_rho_ci(cor_res$rho, cor_res$lo, cor_res$hi),
                  ifelse(is.finite(wfold_rho), wfold_rho, NA_real_),
                  ifelse(is.finite(wfold_auc), wfold_auc, NA_real_),
                  kl_cv, r2_lik_cv, r2_lik, d2, d2_adj, d2_cv, ll_check_diff))

      out_row <- tibble::tibble(
        Domain     = "A. Spatial Distribution / Intensity",
        Scale      = "Local (<5 m buildings)",
        Model      = model_label,
        Spec       = spec_type,
        n_units    = sprintf("%d buildings", n_b),
        CV_Scheme  = sprintf("%d-fold spatial-block", k_b),
        Rho_CV_CI  = fmt_rho_ci(cor_res$rho, cor_res$lo, cor_res$hi),
        KL_CV_nats = round(kl_cv, 3),
        R2_lik_CV  = round(r2_lik_cv, 3),
        R2_lik     = round(r2_lik, 3),
        GLM_D2     = sprintf("%.3f (adj %.3f)", d2, d2_adj),
        Notes      = sprintf("Tie-preserving %s CV (within-fold rho=%.3f, AUC=%.3f; D2_CV=%.3f)",
                             ifelse(is_binary_mod, "signed-class", "ref-anchored"),
                             ifelse(is.finite(wfold_rho), wfold_rho, NA_real_),
                             ifelse(is.finite(wfold_auc), wfold_auc, NA_real_), d2_cv)
      )
      out_plot <- if (!is.null(plot_label)) {
        tibble::tibble(
          Domain       = "A. Spatial Distribution",
          Metric_Group = "Unbinned units (Spearman rho_CV)",
          Label        = plot_label,
          Spec         = spec_type,
          rho_cv       = cor_res$rho, rho_lo = cor_res$lo, rho_hi = cor_res$hi,
          kl_cv        = kl_cv, r2_lik = r2_lik, r2_lik_cv = r2_lik_cv
        )
      } else NULL
      list(row = out_row, plot = out_plot, rho_cv = cor_res$rho, r_cv = cor_res$r,
           kl_cv = kl_cv, r2_lik = r2_lik, r2_lik_cv = r2_lik_cv, d2 = d2, d2_adj = d2_adj)
    }

    bdf_surv   <- prep_bldg_df(res_bldg_survey$bldg_counts)
    folds_surv <- build_bldg_folds(bdf_surv)
    nc_b_surv  <- fit_bldg_null_cache(bdf_surv, folds_surv, All_rate ~ 1)

    res_b_surv_any  <- run_bldg_cv(bdf_surv, folds_surv, nc_b_surv, All_rate ~ has_food,
                                   "Matched buildings Tweedie (aligned, food presence)", "Food-only", "Matched buildings\n(<5 m, n = 67)")
    res_b_surv_type <- run_bldg_cv(bdf_surv, folds_surv, nc_b_surv, All_rate ~ has_perm_outlet + has_dw_comm_feeder,
                                   "Matched buildings Tweedie (aligned, additive source)", "Full primary", "Matched buildings\n(<5 m, n = 67)")
    domain_a_rows[["b_surv_any"]]  <- res_b_surv_any$row
    domain_a_rows[["b_surv_type"]] <- res_b_surv_type$row
    plot_rows[["b_surv_any"]]      <- res_b_surv_any$plot
    plot_rows[["b_surv_type"]]     <- res_b_surv_type$plot
    rm(bdf_surv, folds_surv, nc_b_surv)

    if (exists("res_bldg_full") && !is.null(res_bldg_full$bldg_counts)) {
      bdf_full   <- prep_bldg_df(res_bldg_full$bldg_counts)
      folds_full <- build_bldg_folds(bdf_full)
      nc_b_full  <- fit_bldg_null_cache(bdf_full, folds_full, All_rate ~ 1)
      res_b_full_any <- run_bldg_cv(bdf_full, folds_full, nc_b_full, All_rate ~ has_food,
                                    "Matched buildings Tweedie (full period, food presence)", "Food-only", NULL)
      domain_a_rows[["b_full_any"]] <- res_b_full_any$row
      rm(bdf_full, folds_full, nc_b_full)
    }
  }

  food_buildings_18_tbl <- tryCatch({
    if (exists("res_bldg_survey") && !is.null(res_bldg_survey$bldg_counts)) {
      bc <- res_bldg_survey$bldg_counts
      out <- bc |>
        dplyr::filter(has_food) |>
        dplyr::mutate(
          Source_Type = dplyr::case_when(
            has_perm_outlet & has_dw_comm_feeder ~ "Both (Permanent + Community)",
            has_perm_outlet                      ~ "Permanent food outlet",
            TRUE                                 ~ "Community feeding station"
          ),
          Footprint_m2 = round(bldg_area_m2, 0),
          Overall_Rate = round(All_rate, 3),
          Female_Rate  = if ("Female_rate" %in% names(bc)) round(Female_rate, 3) else NA_real_,
          Male_Rate    = if ("Male_rate"   %in% names(bc)) round(Male_rate, 3)   else NA_real_
        ) |>
        dplyr::arrange(dplyr::desc(Overall_Rate)) |>
        dplyr::select(building_id, Source_Type, Footprint_m2, Overall_Rate, Female_Rate, Male_Rate)
      cat(sprintf("  [Stage 7] food_buildings_18_tbl rows: %d\n", nrow(out)))
      out
    } else NULL
  }, error = function(e) NULL)
  rm(list = intersect(ls(), c("predios_classified", "res_bldg_survey", "res_bldg_full", "cent_lookup")))
  invisible(gc(FALSE))
  cat(sprintf("  [Section 3 completed in %.1fs]\n", proc.time()[["elapsed"]] - t_sec3))

  # ==========================================================================
  # 4. FINE-SCALE SURVEY STRIP (clogit; n = 21 aligned / n = 39 full; LOO-dog)
  # ==========================================================================
  t_sec4 <- proc.time()[["elapsed"]]
  cat("\n--- 4. Fine-Scale Survey Strip (clogit, leave-one-dog-out CV) ---\n")

  load_stage_subset("04_individual_rsf", c("rsf_corr_survey_df", "rsf_corr_full_df", "hr_n10"))

  # Unified within-dog stratified concordance helper applied identically to
  # in-sample and LOO-dog linear predictors (both observation-weighted & dog-weighted).
  calc_stratified_concordance <- function(df_c, lp_vec) {
    dogs_u <- sort(unique(df_c$Nome_clean))
    c_dog  <- rep(NA_real_, length(dogs_u))
    n_u    <- rep(0L, length(dogs_u))
    for (i in seq_along(dogs_u)) {
      idx <- which(df_c$Nome_clean == dogs_u[i])
      u_lp <- lp_vec[idx[df_c$used[idx] == 1L]]
      a_lp <- lp_vec[idx[df_c$used[idx] == 0L]]
      u_lp <- u_lp[is.finite(u_lp)]
      a_lp <- a_lp[is.finite(a_lp)]
      if (length(u_lp) == 0L || length(a_lp) == 0L) next
      n_u[i]   <- length(u_lp)
      c_dog[i] <- mean(vapply(u_lp, function(u) mean(u > a_lp) + 0.5 * mean(u == a_lp), numeric(1)))
    }
    ok <- is.finite(c_dog) & n_u > 0L
    list(
      c_obs = if (any(ok)) stats::weighted.mean(c_dog[ok], w = n_u[ok]) else NA_real_,
      c_dog = if (any(ok)) mean(c_dog[ok]) else NA_real_
    )
  }

  run_clogit_loo <- function(df_rsf, rhs_terms, model_label, spec_type, plot_label = NULL, keep_lp = FALSE) {
    df_c <- as.data.frame(df_rsf)
    dogs <- sort(unique(df_c$Nome_clean))
    n_dogs <- length(dogs)
    n_used <- sum(df_c$used == 1L)

    f_cl <- stats::as.formula(paste0("used ~ ", paste(rhs_terms, collapse = " + "), " + strata(Nome_clean) + cluster(Nome_clean)"))
    m_full <- survival::clogit(f_cl, data = df_c, method = "efron")
    ll0_in <- m_full$loglik[1]
    ll1_in <- m_full$loglik[2]
    r2_lik <- calc_r2_lik(ll1_in, ll0_in, n_used)
    beta_in <- stats::coef(m_full)
    lp_in   <- as.numeric(as.matrix(df_c[, names(beta_in), drop = FALSE]) %*% beta_in)
    c_in_res <- calc_stratified_concordance(df_c, lp_in)
    c_in     <- c_in_res$c_obs
    c_in_dog <- c_in_res$c_dog
    rm(m_full)

    used_rel_all  <- numeric(0)
    avail_rel_all <- numeric(0)
    used_dog_all  <- character(0)
    kl_obs_all    <- numeric(0)
    kl_dog_means  <- rep(NA_real_, n_dogs)
    lp_cv_all     <- rep(NA_real_, nrow(df_c))

    dog_lp_list <- if (keep_lp) list() else NULL

    for (di in seq_along(dogs)) {
      d_id <- dogs[di]
      te_idx <- which(df_c$Nome_clean == d_id)
      tr <- df_c[-te_idx, , drop = FALSE]
      te <- df_c[te_idx, , drop = FALSE]
      m_d <- tryCatch(survival::clogit(f_cl, data = tr, method = "efron"), error = function(e) NULL)
      if (is.null(m_d)) next
      beta_d <- stats::coef(m_d)
      rm(m_d)
      if (any(!is.finite(beta_d))) next

      X_te <- as.matrix(te[, names(beta_d), drop = FALSE])
      lp   <- as.numeric(X_te %*% beta_d)
      lp_cv_all[te_idx] <- lp
      lp_c <- lp - mean(lp[te$used == 0L], na.rm = TRUE)  # numerical stability (cancels in ratio)
      w_te <- exp(pmin(pmax(lp_c, -20), 20))

      w_u <- w_te[te$used == 1L]
      w_a <- w_te[te$used == 0L]
      if (length(w_u) == 0L || length(w_a) == 0L) next

      mean_a <- mean(w_a)
      rel_u  <- w_u / mean_a
      rel_a  <- w_a / mean_a

      kl_d <- log(pmax(rel_u, 1e-12))
      kl_obs_all       <- c(kl_obs_all, kl_d)
      kl_dog_means[di] <- mean(kl_d)

      used_rel_all  <- c(used_rel_all, rel_u)
      avail_rel_all <- c(avail_rel_all, rel_a)
      used_dog_all  <- c(used_dog_all, rep(d_id, length(rel_u)))
      if (keep_lp) dog_lp_list[[d_id]] <- list(w_u = w_u, w_a = w_a)
    }

    boyce_res <- calc_boyce_cv(used_rel_all, avail_rel_all, used_groups = used_dog_all, n_bins = 10L, B = 1000L, seed = 404L)
    kl_cv_obs <- mean(kl_obs_all, na.rm = TRUE)
    kl_cv_dog <- mean(kl_dog_means, na.rm = TRUE)
    c_cv_res  <- calc_stratified_concordance(df_c, lp_cv_all)
    c_cv      <- c_cv_res$c_obs
    c_cv_dog  <- c_cv_res$c_dog

    cat(sprintf("  %s: Boyce rho_CV=%s | obs-wt C_CV=%.3f (in=%.3f) | dog-wt C_CV=%.3f (in=%.3f) | KL_CV=%.3f (dog-wt=%.3f) | R2_lik=%.3f\n",
                model_label, fmt_rho_ci(boyce_res$rho, boyce_res$lo, boyce_res$hi),
                c_cv, c_in, c_cv_dog, c_in_dog, kl_cv_obs, kl_cv_dog, r2_lik))

    out_row <- tibble::tibble(
      Domain     = "A. Spatial Distribution / Intensity",
      Scale      = "Fine (<=20 m survey strip)",
      Model      = model_label,
      Spec       = spec_type,
      n_units    = sprintf("%d obs (%d dogs)", n_used, n_dogs),
      CV_Scheme  = sprintf("LOO-dog (%d folds)", n_dogs),
      Rho_CV_CI  = sprintf("C_CV=%.3f (Boyce %s)", c_cv, fmt_rho_ci(boyce_res$rho, boyce_res$lo, boyce_res$hi)),
      KL_CV_nats = round(kl_cv_obs, 3),
      R2_lik_CV  = round(calc_r2_lik_cv(kl_cv_obs), 3),
      R2_lik     = round(r2_lik, 3),
      GLM_D2     = "—",
      Notes      = sprintf("Obs-wt C_in=%.3f; dog-wt C_CV=%.3f (in=%.3f), KL=%.3f (R2_CV=%.1f%%)",
                           c_in, c_cv_dog, c_in_dog, kl_cv_dog, 100 * calc_r2_lik_cv(kl_cv_dog))
    )
    out_plot <- if (!is.null(plot_label)) {
      tibble::tibble(
        Domain       = "A. Spatial Distribution",
        Metric_Group = "Binned suitability (10-bin Boyce)",
        Label        = plot_label,
        Spec         = spec_type,
        rho_cv       = boyce_res$rho, rho_lo = boyce_res$lo, rho_hi = boyce_res$hi,
        kl_cv        = kl_cv_obs, r2_lik = r2_lik, r2_lik_cv = calc_r2_lik_cv(kl_cv_obs)
      )
    } else NULL
    list(row = out_row, plot = out_plot, boyce = boyce_res, kl_cv = kl_cv_obs, kl_cv_dog = kl_cv_dog,
         c_cv = c_cv, c_in = c_in, r2_lik = r2_lik, r2_lik_cv = calc_r2_lik_cv(kl_cv_obs), dog_lp_list = dog_lp_list)
  }

  cl_5_terms <- c("prov_intensity_z", "prox_daily_z", "prox_interm_z", "prox_deact_z", "prox_buildings_z")

  if (exists("rsf_corr_survey_df") && is.data.frame(rsf_corr_survey_df)) {
    res_cl_surv_food <- run_clogit_loo(rsf_corr_survey_df, c("prox_daily_z"),
                                       "Strip clogit (aligned, daily food only)", "Food-only",
                                       "Fine strip (aligned)\n(clogit, n = 21 dogs)")
    res_cl_surv_full <- run_clogit_loo(rsf_corr_survey_df, cl_5_terms,
                                       "Strip clogit (aligned, 5-predictor primary)", "Full primary",
                                       "Fine strip (aligned)\n(clogit, n = 21 dogs)")
    domain_a_rows[["cl_surv_food"]] <- res_cl_surv_food$row
    domain_a_rows[["cl_surv_full"]] <- res_cl_surv_full$row
    plot_rows[["cl_surv_food"]]     <- res_cl_surv_food$plot
    plot_rows[["cl_surv_full"]]     <- res_cl_surv_full$plot
  }

  if (exists("rsf_corr_full_df") && is.data.frame(rsf_corr_full_df)) {
    res_cl_full_food <- run_clogit_loo(rsf_corr_full_df, c("prox_daily_z"),
                                       "Strip clogit (full period, daily food only)", "Food-only",
                                       "Fine strip (full)\n(clogit, n = 39 dogs)")
    res_cl_full_5    <- run_clogit_loo(rsf_corr_full_df, cl_5_terms,
                                       "Strip clogit (full period, 5-predictor)", "Full primary",
                                       "Fine strip (full)\n(clogit, n = 39 dogs)", keep_lp = TRUE)
    domain_a_rows[["cl_full_food"]] <- res_cl_full_food$row
    domain_a_rows[["cl_full_5"]]    <- res_cl_full_5$row
    plot_rows[["cl_full_food"]]     <- res_cl_full_food$plot
    plot_rows[["cl_full_5"]]        <- res_cl_full_5$plot

    if ("prox_human_food_z" %in% names(rsf_corr_full_df)) {
      res_cl_full_stat <- run_clogit_loo(rsf_corr_full_df, c("prox_human_food_z", "prox_buildings_z"),
                                         "Strip clogit (full period, static permanent + buildings)", "Static-only", NULL)
      domain_a_rows[["cl_full_stat"]] <- res_cl_full_stat$row
    }

    # --- Automated Choice-Set (m) Invariance Audit on full-period clogit ---
    tryCatch({
      set.seed(505L)
      eval_m <- function(dog_list, m_target) {
        u_all <- numeric(0); a_all <- numeric(0); g_all <- character(0); kl_all <- numeric(0)
        for (nm in names(dog_list)) {
          wu <- dog_list[[nm]]$w_u
          wa <- dog_list[[nm]]$w_a
          n_a_targ <- max(length(wu) * m_target, 20L)
          wa_sub <- sample(wa, size = n_a_targ, replace = (n_a_targ > length(wa)))
          ma <- mean(wa_sub)
          u_all  <- c(u_all, wu / ma)
          a_all  <- c(a_all, wa_sub / ma)
          g_all  <- c(g_all, rep(nm, length(wu)))
          kl_all <- c(kl_all, log(pmax(wu / ma, 1e-12)))
        }
        b <- calc_boyce_cv(u_all, a_all, used_groups = g_all, n_bins = 10L, B = 200L, seed = 505L)
        list(rho = b$rho, kl = mean(kl_all, na.rm = TRUE))
      }
      em20 <- list(rho = res_cl_full_5$boyce$rho, kl = res_cl_full_5$kl_cv)
      em50 <- eval_m(res_cl_full_5$dog_lp_list, 50L)
      d_rho <- abs(em20$rho - em50$rho)
      d_kl  <- abs(em20$kl  - em50$kl)
      cat(sprintf("  [INVARIANCE CHECK clogit m=20 vs m=50] Boyce rho_CV: %.3f vs %.3f (diff=%.3f) | KL_CV: %.4f vs %.4f (diff=%.4f)\n",
                  em20$rho, em50$rho, d_rho, em20$kl, em50$kl, d_kl))
      inv_rows[["clogit_m"]] <- tibble::tibble(
        Check           = "Choice-set (m) invariance (full-period strip clogit: m=20 vs. m=50 validation)",
        Metric_Tested   = "Boyce rho_CV & out-of-sample KL gain (nats)",
        Baseline_Value  = sprintf("rho_CV=%.3f, KL_CV=%.4f", em20$rho, em20$kl),
        Perturbed_Value = sprintf("rho_CV=%.3f, KL_CV=%.4f", em50$rho, em50$kl),
        Max_Abs_Diff    = sprintf("rho: %.3f; KL: %.4f", d_rho, d_kl),
        Status          = ifelse(d_rho < 0.05 && d_kl < 0.01, "PASS", "CHECK")
      )
      res_cl_full_5$dog_lp_list <- NULL
    }, error = function(e) cat("  Choice-set invariance check warning:", conditionMessage(e), "\n"))
  }

  row_100m_cl_full <- tryCatch({
    if (exists("rsf_corr_full_df") && !is.null(rsf_corr_full_df)) {
      m_cf <- survival::clogit(used ~ prov_intensity_z + prox_daily_z + prox_interm_z + prox_deact_z + prox_buildings_z + strata(Nome_clean) + cluster(Nome_clean), data = rsf_corr_full_df, method = "efron")
      cf <- summary(m_cf)$coefficients
      sd_d <- stats::sd(rsf_corr_full_df$dist_daily_food_m, na.rm = TRUE)
      se_col <- if ("robust se" %in% colnames(cf)) "robust se" else "se(coef)"
      if ("prox_daily_z" %in% rownames(cf) && is.finite(sd_d) && sd_d > 0) {
        b  <- -cf["prox_daily_z", "coef"] * (100 / sd_d)
        se <- cf["prox_daily_z", se_col] * (100 / sd_d)
        tibble::tibble(
          Model = "Fine survey strip (clogit, full period, n = 39 dogs)",
          Ratio_per_100m = sprintf("%.2f [%.2f, %.2f]", exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se)),
          Response_Quantity = "Relative selection strength (RSS)"
        )
      } else NULL
    } else NULL
  }, error = function(e) NULL)

  row_100m_cl_surv <- tryCatch({
    if (exists("rsf_corr_survey_df") && !is.null(rsf_corr_survey_df)) {
      m_cs <- survival::clogit(used ~ prov_intensity_z + prox_daily_z + prox_interm_z + prox_deact_z + prox_buildings_z + strata(Nome_clean) + cluster(Nome_clean), data = rsf_corr_survey_df, method = "efron")
      cf <- summary(m_cs)$coefficients
      sd_d <- stats::sd(rsf_corr_survey_df$dist_daily_food_m, na.rm = TRUE)
      se_col <- if ("robust se" %in% colnames(cf)) "robust se" else "se(coef)"
      if ("prox_daily_z" %in% rownames(cf) && is.finite(sd_d) && sd_d > 0) {
        b  <- -cf["prox_daily_z", "coef"] * (100 / sd_d)
        se <- cf["prox_daily_z", se_col] * (100 / sd_d)
        tibble::tibble(
          Model = "Fine survey strip (clogit, aligned, n = 21 dogs)",
          Ratio_per_100m = sprintf("%.2f [%.2f, %.2f]", exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se)),
          Response_Quantity = "Relative selection strength (RSS)"
        )
      } else NULL
    } else NULL
  }, error = function(e) NULL)
  rm(list = intersect(ls(), c("rsf_corr_survey_df", "rsf_corr_full_df")))
  invisible(gc(FALSE))
  cat(sprintf("  [Section 4 completed in %.1fs]\n", proc.time()[["elapsed"]] - t_sec4))

  # ==========================================================================
  # 5. DOMAIN B: INDIVIDUAL SPACE-USE EXTENT & SITE FIDELITY (LOO-dog CV)
  # ==========================================================================
  t_sec5 <- proc.time()[["elapsed"]]
  cat("\n--- 5. Domain B: Individual Space-Use Extent & Site Fidelity (LOO-dog CV) ---\n")

  load_stage_subset("06_individual_buildings", c("per_dog_bldg_full", "per_dog_bldg_survey", "icc_sens_tbl"))

  run_ols_loo <- function(df_in, formula_obj, y_col, model_label, spec_type, plot_label = NULL) {
    df_m <- stats::model.frame(formula_obj, data = df_in)
    n_m  <- nrow(df_m)
    m_f  <- stats::lm(formula_obj, data = df_m)
    s_f  <- summary(m_f)
    r2_in  <- s_f$r.squared
    adj_in <- s_f$adj.r.squared

    y_obs  <- df_m[[y_col]]
    y_pred <- rep(NA_real_, n_m)
    for (i in seq_len(n_m)) {
      mi <- stats::lm(formula_obj, data = df_m[-i, , drop = FALSE])
      y_pred[i] <- as.numeric(stats::predict(mi, newdata = df_m[i, , drop = FALSE]))
    }
    sse_cv <- sum((y_obs - y_pred)^2, na.rm = TRUE)
    sst    <- sum((y_obs - mean(y_obs))^2, na.rm = TRUE)
    r2_cv  <- if (sst > 0) 1 - sse_cv / sst else NA_real_
    cor_res <- boot_spearman_ci(y_obs, y_pred, B = 1000L, seed = 606L)

    cat(sprintf("  %s (n=%d): rho_CV=%s | r_CV=%.3f | R2_CV=%.3f | in-sample R2=%.3f (adj=%.3f)\n",
                model_label, n_m, fmt_rho_ci(cor_res$rho, cor_res$lo, cor_res$hi),
                ifelse(is.finite(cor_res$r), cor_res$r, NA_real_), r2_cv, r2_in, adj_in))

    out_row <- tibble::tibble(
      Domain     = "B. Individual Extent & Fidelity",
      Scale      = "Individual (95% MCP area)",
      Model      = model_label,
      Spec       = spec_type,
      n_units    = sprintf("%d dogs", n_m),
      CV_Scheme  = sprintf("LOO-dog (%d folds)", n_m),
      Rho_CV_CI  = fmt_rho_ci(cor_res$rho, cor_res$lo, cor_res$hi),
      KL_CV_nats = NA_real_,
      R2_lik_CV  = round(max(0, r2_cv), 3),
      R2_lik     = round(r2_in, 3),
      GLM_D2     = sprintf("%.3f (adj %.3f; CV %.3f)", r2_in, adj_in, r2_cv),
      Notes      = "Gaussian OLS on log(95% MCP area); R2_lik equals unadjusted OLS R2"
    )
    out_plot <- if (!is.null(plot_label)) {
      tibble::tibble(
        Domain       = "B. Individual Extent",
        Metric_Group = "Unbinned units (Spearman rho_CV)",
        Label        = plot_label,
        Spec         = spec_type,
        rho_cv       = cor_res$rho, rho_lo = cor_res$lo, rho_hi = cor_res$hi,
        kl_cv        = NA_real_, r2_lik = r2_in, r2_lik_cv = max(0, r2_cv)
      )
    } else NULL
    list(row = out_row, plot = out_plot, rho_cv = cor_res$rho, r_cv = cor_res$r, r2_cv = r2_cv, r2_in = r2_in, adj_in = adj_in)
  }

  if (exists("hr_n10") && is.data.frame(hr_n10)) {
    res_mcp_trait <- run_ols_loo(hr_n10, log_mcp95 ~ sex_final + peso_z + log_nobs, "log_mcp95",
                                 "95% MCP OLS (base trait model)", "Trait-only", NULL)
    res_mcp_rdh   <- run_ols_loo(hr_n10, log_mcp95 ~ sex_final + peso_z + log_nobs + cent_prov_intensity_z + food_disp_k3_z, "log_mcp95",
                                 "95% MCP OLS (full 5-predictor RDH)", "Full primary", "95% MCP area\n(OLS, n = 24 dogs)")
    domain_b_rows[["mcp_trait"]] <- res_mcp_trait$row
    domain_b_rows[["mcp_rdh"]]   <- res_mcp_rdh$row
    plot_rows[["mcp_rdh"]]       <- res_mcp_rdh$plot

    # Parsimonious food-building proportion model (join with Stage 6 per-dog tables,
    # applying the identical n_bldg_obs >= 2L filter used in Stage 6 Table S68 / Table 2D)
    if (exists("per_dog_bldg_full") && is.data.frame(per_dog_bldg_full) && "o_any" %in% names(per_dog_bldg_full)) {
      pbf_cols <- intersect(c("Nome_clean", "o_any", "n_bldg_obs"), names(per_dog_bldg_full))
      j_full <- dplyr::inner_join(
        hr_n10 |> dplyr::select(Nome_clean, log_mcp95, log_nobs),
        per_dog_bldg_full |> dplyr::select(dplyr::all_of(pbf_cols)),
        by = "Nome_clean"
      ) |>
        dplyr::filter(!is.na(o_any))
      if ("n_bldg_obs" %in% names(j_full)) j_full <- dplyr::filter(j_full, n_bldg_obs >= 2L)
      if (nrow(j_full) >= 8) {
        res_mcp_pfb_full <- run_ols_loo(j_full, log_mcp95 ~ o_any + log_nobs, "log_mcp95",
                                        "95% MCP OLS (food-building proportion, full period)", "Food-only", "95% MCP area\n(OLS, n = 24 dogs)")
        domain_b_rows[["mcp_pfb_full"]] <- res_mcp_pfb_full$row
        plot_rows[["mcp_pfb_full"]]     <- res_mcp_pfb_full$plot
      }
    }
    if (exists("per_dog_bldg_survey") && is.data.frame(per_dog_bldg_survey) && "o_any" %in% names(per_dog_bldg_survey)) {
      pbs_cols <- intersect(c("Nome_clean", "o_any", "n_bldg_obs"), names(per_dog_bldg_survey))
      j_surv <- dplyr::inner_join(
        hr_n10 |> dplyr::select(Nome_clean, log_mcp95, log_nobs),
        per_dog_bldg_survey |> dplyr::select(dplyr::all_of(pbs_cols)),
        by = "Nome_clean"
      ) |>
        dplyr::filter(!is.na(o_any))
      if ("n_bldg_obs" %in% names(j_surv)) j_surv <- dplyr::filter(j_surv, n_bldg_obs >= 2L)
      if (nrow(j_surv) >= 8) {
        res_mcp_pfb_surv <- run_ols_loo(j_surv, log_mcp95 ~ o_any + log_nobs, "log_mcp95",
                                        "95% MCP OLS (food-building proportion, aligned window)", "Food-only", NULL)
        domain_b_rows[["mcp_pfb_surv"]] <- res_mcp_pfb_surv$row
      }
    }
  }

  # Add coordinate repeatability (ICC) row in Domain B
  if (exists("icc_sens_tbl") && is.data.frame(icc_sens_tbl) && nrow(icc_sens_tbl) >= 1L) {
    domain_b_rows[["icc_coords"]] <- tibble::tibble(
      Domain     = "B. Individual Extent & Fidelity",
      Scale      = "Individual (site fidelity)",
      Model      = "Coordinate repeatability (random dog intercept)",
      Spec       = "Identity-only",
      n_units    = sprintf("%d dogs (%d obs)", icc_sens_tbl$n_dogs[1], icc_sens_tbl$n_obs[1]),
      CV_Scheme  = "Variance partitioning",
      Rho_CV_CI  = "—",
      KL_CV_nats = NA_real_,
      R2_lik_CV  = NA_real_,
      R2_lik     = NA_real_,
      GLM_D2     = sprintf("Easting ICC=%.3f; Northing ICC=%.3f", icc_sens_tbl$Easting_ICC[1], icc_sens_tbl$Northing_ICC[1]),
      Notes      = "Share of coordinate variance attributable to individual identity"
    )
  }

  rm(list = intersect(ls(), c("hr_n10", "per_dog_bldg_full", "per_dog_bldg_survey", "icc_sens_tbl", "j_full", "j_surv")))
  invisible(gc(FALSE))
  cat(sprintf("  [Section 5 completed in %.1fs]\n", proc.time()[["elapsed"]] - t_sec5))

  # ==========================================================================
  # 6. ASSEMBLE REBUILT TABLE S73 & TABLE S76 (INVARIANCE VERIFICATION)
  # ==========================================================================
  cross_scale_cv_tbl   <- dplyr::bind_rows(c(domain_a_rows, domain_b_rows)) |>
    dplyr::mutate(
      Spec = dplyr::case_when(
        grepl("^Matched buildings", Model) & Spec == "Food-only"    ~ "Primary (food presence)",
        grepl("^Matched buildings", Model) & Spec == "Full primary" ~ "Additive source-type",
        TRUE ~ Spec
      )
    )

  # Tables S81-S83: Assemble pre-captured cross-scale ratios & load only tiny 01_data_and_spatial.rds (1.75 MB)
  common_100m_ratio_tbl <- dplyr::bind_rows(Filter(Negate(is.null), list(
    if (exists("row_100m_lppm"))    row_100m_lppm    else NULL,
    if (exists("row_100m_quad_nb")) row_100m_quad_nb else NULL,
    if (exists("row_100m_quad_tw")) row_100m_quad_tw else NULL,
    if (exists("row_100m_cl_full")) row_100m_cl_full else NULL,
    if (exists("row_100m_cl_surv")) row_100m_cl_surv else NULL
  )))
  cat(sprintf("  [Stage 7] common_100m_ratio_tbl rows: %d\n", nrow(common_100m_ratio_tbl)))

  if (!exists("food_buildings_18_tbl")) food_buildings_18_tbl <- NULL

  load_stage_subset("01_data_and_spatial", c("sightings_campus", "buildings_utm",
                                             "food_win_start", "food_win_end", "consec_steps"))
  manuscript_summary_metrics_tbl <- tryCatch({
    rows_s0 <- list()
    if (exists("sightings_campus") && exists("buildings_utm") && !is.null(buildings_utm)) {
      dogs_sf <- sightings_campus |> dplyr::filter(`espécie` == "Canis familiaris")
      d_bldg <- as.numeric(sf::st_distance(dogs_sf, sf::st_union(buildings_utm)))
      rows_s0[["bldg_5m"]] <- tibble::tibble(
        Metric = "Dog sightings within 5 m of a campus building",
        Value  = sprintf("%.1f%% (%d / %d)", 100 * mean(d_bldg <= 5), sum(d_bldg <= 5), length(d_bldg)),
        Scope  = "All focal non-juvenile dog sightings (2023–2026)"
      )
      rows_s0[["bldg_med"]] <- tibble::tibble(
        Metric = "Median sighting distance to nearest building",
        Value  = sprintf("%.1f m (IQR %.1f–%.1f m)", stats::median(d_bldg), stats::quantile(d_bldg, 0.25), stats::quantile(d_bldg, 0.75)),
        Scope  = "All focal non-juvenile dog sightings (2023–2026)"
      )
    }
    if (exists("sightings_campus") && exists("food_win_start") && exists("food_win_end")) {
      dogs_all <- sightings_campus |> dplyr::filter(`espécie` == "Canis familiaris")
      n_tot <- dplyr::n_distinct(dogs_all$Nome_clean)
      n_in  <- dplyr::n_distinct((dogs_all |> dplyr::filter(date_clean >= food_win_start, date_clean <= food_win_end))$Nome_clean)
      n_not <- n_tot - n_in
      rows_s0[["not_resighted"]] <- tibble::tibble(
        Metric = "Cataloged dogs with no sighting during food-mapping window",
        Value  = sprintf("%d of %d (%.1f%%)", n_not, n_tot, 100 * n_not / n_tot),
        Scope  = sprintf("Focal cataloged cohort (n = %d)", n_tot)
      )
    }
    if (exists("consec_steps") && !is.null(consec_steps) && "step_m" %in% names(consec_steps)) {
      d_r <- consec_steps$step_m
      rows_s0[["reloc_med"]] <- tibble::tibble(
        Metric = "Median consecutive relocation distance",
        Value  = sprintf("%.1f m (IQR %.1f–%.1f m; %.1f%% <= 50 m)", stats::median(d_r, na.rm = TRUE), stats::quantile(d_r, 0.25, na.rm = TRUE), stats::quantile(d_r, 0.75, na.rm = TRUE), 100 * mean(d_r <= 50, na.rm = TRUE)),
        Scope  = sprintf("Resighted dogs (%d consecutive pairs)", nrow(consec_steps))
      )
    }
    if (exists("row_s0_pole_r") && !is.null(row_s0_pole_r)) {
      rows_s0[["pole_r"]] <- row_s0_pole_r
    }
    out <- dplyr::bind_rows(rows_s0)
    cat(sprintf("  [Stage 7] manuscript_summary_metrics_tbl rows: %d\n", nrow(out)))
    out
  }, error = function(e) {
    message("  [Stage 7] manuscript_summary_metrics_tbl failed: ", conditionMessage(e))
    NULL
  })
  rm(list = intersect(c("sightings_campus", "buildings_utm", "consec_steps"), ls()))
  invisible(gc(FALSE))

  invariance_check_tbl <- dplyr::bind_rows(inv_rows)

  utils::write.csv(cross_scale_cv_tbl,   "out_csv/table_s73_cross_scale_cv.csv",   row.names = FALSE)
  utils::write.csv(invariance_check_tbl, "out_csv/table_s76_invariance_checks.csv", row.names = FALSE)

  cat("\n--- Rebuilt Table S73 Summary (Domain A & Domain B) ---\n")
  print(as.data.frame(cross_scale_cv_tbl[, c("Domain", "Model", "Rho_CV_CI", "KL_CV_nats", "R2_lik_CV", "R2_lik", "GLM_D2")]), row.names = FALSE)

  # ==========================================================================
  # 7. SUPPLEMENTAL FIGURE S15 (Two-panel R2_lik_CV and faceted rho_CV, 300 DPI)
  # ==========================================================================
  fig_s15_df <- dplyr::bind_rows(plot_rows)
  if (nrow(fig_s15_df) > 0L) {
    lbl_levels <- rev(c(
      "Campus route\n(lppm, n = 41)",
      "Local quadrats\n(NB, n = 52)",
      "Local quadrats\n(Tweedie, n = 52)",
      "Matched buildings\n(<5 m, n = 67)",
      "Fine strip (full)\n(clogit, n = 39 dogs)",
      "Fine strip (aligned)\n(clogit, n = 21 dogs)",
      "95% MCP area\n(OLS, n = 24 dogs)"
    ))
    fig_s15_df <- fig_s15_df |>
      dplyr::filter(Label %in% lbl_levels) |>
      dplyr::mutate(
        Label = factor(Label, levels = intersect(lbl_levels, unique(Label))),
        Spec  = factor(Spec, levels = c("Food-only", "Full primary"))
      )

    pal_spec <- c("Food-only" = "#D95F02", "Full primary" = "#1B7837")
    shp_spec <- c("Food-only" = 15, "Full primary" = 16)
    pd <- ggplot2::position_dodge(width = 0.45)

    df_r2 <- fig_s15_df |> dplyr::filter(is.finite(r2_lik_cv))
    p_a <- ggplot2::ggplot(df_r2, ggplot2::aes(x = 100 * r2_lik_cv, y = Label, color = Spec, shape = Spec)) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.6) +
      ggplot2::geom_hline(yintercept = 1.5, linetype = "dotted", color = "grey55", linewidth = 0.5) +
      ggplot2::geom_point(size = 3.0, position = pd) +
      ggplot2::geom_text(
        ggplot2::aes(label = sprintf("in=%.0f%%", 100 * r2_lik)),
        position = pd, hjust = -0.22, size = 2.6, show.legend = FALSE
      ) +
      ggplot2::scale_color_manual(values = pal_spec, name = "Model specification") +
      ggplot2::scale_shape_manual(values = shp_spec, name = "Model specification") +
      ggplot2::scale_x_continuous(limits = c(0, 75), breaks = seq(0, 70, 10)) +
      ggplot2::labs(
        title = "(A) Out-of-sample variation explained",
        x = expression(paste("Cross-validated ", R[lik*",CV"]^2, " (%; annotated with in-sample ", R[lik]^2, ")")),
        y = NULL
      ) +
      ggplot2::theme_bw(base_size = 10) +
      ggplot2::theme(
        panel.grid.minor = ggplot2::element_blank(),
        plot.title = ggplot2::element_text(face = "bold", size = 10.5),
        axis.text.y = ggplot2::element_text(size = 8.8),
        legend.position = "bottom"
      )

    p_b <- ggplot2::ggplot(fig_s15_df, ggplot2::aes(x = rho_cv, y = Label, color = Spec, shape = Spec)) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.6) +
      ggplot2::geom_errorbar(ggplot2::aes(xmin = rho_lo, xmax = rho_hi), width = 0.18, position = pd, linewidth = 0.65, orientation = "y", show.legend = FALSE) +
      ggplot2::geom_point(size = 3.0, position = pd) +
      ggplot2::facet_grid(Metric_Group ~ ., scales = "free_y", space = "free_y") +
      ggplot2::scale_color_manual(values = pal_spec, name = "Model specification") +
      ggplot2::scale_shape_manual(values = shp_spec, name = "Model specification") +
      ggplot2::guides(color = "none", shape = "none") +
      ggplot2::scale_x_continuous(limits = c(-0.75, 1.05), breaks = seq(-0.5, 1.0, 0.25)) +
      ggplot2::labs(
        title = "(B) Out-of-sample rank correlation (unbinned vs. 10-bin Boyce)",
        x = expression(paste("Rank correlation (", rho[CV], "; 95% bootstrap CI)")),
        y = NULL
      ) +
      ggplot2::theme_bw(base_size = 10) +
      ggplot2::theme(
        panel.grid.minor = ggplot2::element_blank(),
        plot.title = ggplot2::element_text(face = "bold", size = 10.5),
        strip.background = ggplot2::element_rect(fill = "#EAF0F6"),
        strip.text = ggplot2::element_text(face = "bold", size = 8.3),
        axis.text.y = ggplot2::element_text(size = 8.5),
        legend.position = "bottom"
      )

    fig_s15_combined <- (p_a + p_b) +
      patchwork::plot_layout(widths = c(1.0, 1.25), guides = "collect") &
      ggplot2::theme(legend.position = "bottom")

    fig_s15_path <- file.path(fig_dir, "Figure_S15_cross_scale_cv.png")
    ggplot2::ggsave(fig_s15_path, fig_s15_combined, width = 11.4, height = 5.6, dpi = 300, bg = "white")
    cat("Saved Supplemental Figure S15:", fig_s15_path, "\n")
  }

  # Compact scalar summary list for dynamic S1/S2 inline prose & JSON export
  cv_summary_metrics <- list(
    lppm_daily_r2_lik         = if (exists("res_lppm_daily")) round(res_lppm_daily$r2_lik, 3) else NA_real_,
    lppm_daily_r2_lik_cv      = if (exists("res_lppm_daily")) round(res_lppm_daily$r2_lik_cv, 3) else NA_real_,
    lppm_daily_kl_cv          = if (exists("res_lppm_daily")) round(res_lppm_daily$kl_cv, 3) else NA_real_,
    lppm_daily_boyce_rho      = if (exists("res_lppm_daily")) round(res_lppm_daily$rho_cv, 3) else NA_real_,
    quad_nb_food_rho_cv       = if (exists("res_q_nb_food"))  round(res_q_nb_food$rho_cv, 3) else NA_real_,
    quad_nb_food_r2_lik       = if (exists("res_q_nb_food"))  round(res_q_nb_food$r2_lik, 3) else NA_real_,
    quad_nb_food_r2_lik_cv    = if (exists("res_q_nb_food"))  round(res_q_nb_food$r2_lik_cv, 3) else NA_real_,
    quad_nb_full_rho_cv       = if (exists("res_q_nb_full"))  round(res_q_nb_full$rho_cv, 3) else NA_real_,
    quad_nb_full_kl_cv        = if (exists("res_q_nb_full"))  round(res_q_nb_full$kl_cv, 3) else NA_real_,
    quad_nb_full_r2_lik       = if (exists("res_q_nb_full"))  round(res_q_nb_full$r2_lik, 3) else NA_real_,
    quad_nb_full_r2_lik_cv    = if (exists("res_q_nb_full"))  round(res_q_nb_full$r2_lik_cv, 3) else NA_real_,
    quad_nb_full_d2           = if (exists("res_q_nb_full"))  round(res_q_nb_full$d2, 3) else NA_real_,
    quad_tw_food_rho_cv       = if (exists("res_q_tw_food"))  round(res_q_tw_food$rho_cv, 3) else NA_real_,
    quad_tw_food_r2_lik       = if (exists("res_q_tw_food"))  round(res_q_tw_food$r2_lik, 3) else NA_real_,
    quad_tw_food_r2_lik_cv    = if (exists("res_q_tw_food"))  round(res_q_tw_food$r2_lik_cv, 3) else NA_real_,
    quad_tw_full_rho_cv       = if (exists("res_q_tw_full"))  round(res_q_tw_full$rho_cv, 3) else NA_real_,
    quad_tw_full_r2_lik       = if (exists("res_q_tw_full"))  round(res_q_tw_full$r2_lik, 3) else NA_real_,
    quad_tw_full_r2_lik_cv    = if (exists("res_q_tw_full"))  round(res_q_tw_full$r2_lik_cv, 3) else NA_real_,
    bldg_surv_any_rho_cv      = if (exists("res_b_surv_any")) round(res_b_surv_any$rho_cv, 3) else NA_real_,
    bldg_surv_any_kl_cv       = if (exists("res_b_surv_any")) round(res_b_surv_any$kl_cv, 3) else NA_real_,
    bldg_surv_any_r2_lik      = if (exists("res_b_surv_any")) round(res_b_surv_any$r2_lik, 3) else NA_real_,
    bldg_surv_any_r2_lik_cv   = if (exists("res_b_surv_any")) round(res_b_surv_any$r2_lik_cv, 3) else NA_real_,
    bldg_surv_any_d2          = if (exists("res_b_surv_any")) round(res_b_surv_any$d2, 3) else NA_real_,
    clogit_surv_full_rho_cv   = if (exists("res_cl_surv_full")) round(res_cl_surv_full$boyce$rho, 3) else NA_real_,
    clogit_surv_full_kl_cv    = if (exists("res_cl_surv_full")) round(res_cl_surv_full$kl_cv, 3) else NA_real_,
    clogit_surv_full_c_cv     = if (exists("res_cl_surv_full")) round(res_cl_surv_full$c_cv, 3) else NA_real_,
    clogit_surv_full_r2_lik   = if (exists("res_cl_surv_full")) round(res_cl_surv_full$r2_lik, 3) else NA_real_,
    clogit_surv_full_r2_lik_cv = if (exists("res_cl_surv_full")) round(res_cl_surv_full$r2_lik_cv, 3) else NA_real_,
    clogit_full_5_rho_cv      = if (exists("res_cl_full_5"))  round(res_cl_full_5$boyce$rho, 3) else NA_real_,
    clogit_full_5_kl_cv       = if (exists("res_cl_full_5"))  round(res_cl_full_5$kl_cv, 3) else NA_real_,
    clogit_full_5_c_cv        = if (exists("res_cl_full_5"))  round(res_cl_full_5$c_cv, 3) else NA_real_,
    clogit_full_5_r2_lik      = if (exists("res_cl_full_5"))  round(res_cl_full_5$r2_lik, 3) else NA_real_,
    clogit_full_5_r2_lik_cv   = if (exists("res_cl_full_5"))  round(res_cl_full_5$r2_lik_cv, 3) else NA_real_,
    mcp_rdh_rho_cv            = if (exists("res_mcp_rdh"))    round(res_mcp_rdh$rho_cv, 3) else NA_real_,
    mcp_rdh_r2_cv             = if (exists("res_mcp_rdh"))    round(res_mcp_rdh$r2_cv, 3) else NA_real_,
    mcp_pfb_full_rho_cv       = if (exists("res_mcp_pfb_full")) round(res_mcp_pfb_full$rho_cv, 3) else NA_real_,
    mcp_pfb_full_r2_cv        = if (exists("res_mcp_pfb_full")) round(res_mcp_pfb_full$r2_cv, 3) else NA_real_
  )

  cat(sprintf("\nSTAGE 7 TOTAL ELAPSED: %.1fs\n", proc.time()[["elapsed"]] - t_stage7_start))
}, split = TRUE)

assign("07_cross_scale_cv_synthesis_console_log", .stage_log)

stage7_objs <- c(
  "cross_scale_cv_tbl",
  "invariance_check_tbl",
  "fig_s15_df",
  "cv_summary_metrics",
  "common_100m_ratio_tbl",
  "food_buildings_18_tbl",
  "manuscript_summary_metrics_tbl",
  "07_cross_scale_cv_synthesis_console_log"
)
save_stage_outputs("07_cross_scale_cv_synthesis", stage7_objs)
