# =============================================================================
# pipeline_helper_v3.R -- REFIT v3 (branch refit-covariates-v3, 2026-11-26).
# Fork of ~/isdm/v2_prep/pipeline_helper.R, which is NOT edited. Changes:
#   * predict_no_futures() (the iNaturalist INTENSITY map, exp(theta0 + theta1 *
#     log sum lambda) with total_var_beta) is kept, but its layers and file are
#     now labelled "expected iNaturalist records", never abundance. It describes
#     the opportunistic reporting stream, which carries year_var and theta.
#   * NEW predict_abundance_v3(): relative ABUNDANCE per 5 km cell,
#     lambda = exp(eta + year_beta * year), from a v3 bundle: camera-anchored
#     year_beta only -- no theta0/theta1, no year_var -- with the v3 static
#     covariates and the shared year scale. Use it for ALL trend and change maps.
#   * NEW predict_expected_inat_records_v3(): the intensity map for a v3 bundle,
#     same labelling rule.
# =============================================================================

make_formula <- function(df_row, occ_covars, occ_only = FALSE,
                         det_formula_char = "~ yday_scaled + yday_scaled_sq + canopy_height_scaled + log_roaddist_scaled") {
  temp_type <- df_row[, "temp_type"] %>% as.numeric()
  
  df_row <- df_row[, occ_covars]
  
  elements <- character(ncol(df_row))
  
  temp_main <- rep(c("MWMT", "MCMT", "(MWMT + MCMT)"), 2)[temp_type]
  temp_quad <- c("", "", "", "+ MWMT_sq", "+ MCMT_sq", "+ MWMT_sq + MCMT_sq")[temp_type]
  
  for (i in 1:ncol(df_row)) {
    eff <- colnames(df_row)[i]
    if (df_row[,i] == 0) {
      elements[i] <- ""
    } else if (df_row[,i] == 1) {
      elements[i] <- paste0(eff, "+")
    } else if (df_row[,i] == 2) {
      elements[i] <- paste0(eff, "*", temp_main, "+")
    }
  }
  
  if (occ_only) det_formula_char <- ""
  
  formula_char <- paste0(det_formula_char,
                         "~ ", paste0(elements, collapse = ""), temp_main, temp_quad)
  
  as.formula(formula_char)
}



get_legend <- function(myggplot) {
  tmp <- ggplot_gtable(ggplot_build(myggplot))
  leg <- which(sapply(tmp$grobs, function(x) x$name) == "guide-box")
  legend <- tmp$grobs[[leg]]
  return(legend)
}


# LABEL RULE (REFIT v3): this map is EXPECTED iNATURALIST RECORDS (per unit effort), not abundance.
# For abundance, trend and change maps use predict_abundance_v3().
predict_no_futures <- function(reslist, species, case, range_file, thin = 10) {
  
  cells<-readRDS(paste0("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/integrated_code/Temporal_trend_final/cell_maps/cell_map_50_100_",species,".RDS"))
  
  #Set the spatial covariate names
  annual_covars <- c("CWD","Human_pop","NDVI_mean","NDVI_sd","Ag","Deciduous",
                     "Evergreen","Impervious","Mixed","PDSI","PPT","Temp")
  
  static_covars <- c("terrain_ruggedness",
                     "soil_clay",
                     "soil_silt",
                     "soil_sand",
                     "elevation")
  
  #Set the time-varying spatial covariates
  temp_covars <- c("MWMT", "MCMT")
  
  # Read in the data
  real_data <- prep_spoccupancy_data(species)
  inat_df <- prep_inat_data_grid(taxon_key, species)
  inat_df <- inat_df[!is.na(inat_df[[species]]), ]
  
  inat_xdat_list <- make_inat_xdat(inat_df, real_data)
  
  #Add the years
  year_in <- seq(2008,2025,by=1)
  years <- scale(seq(2008,2025,by=1))[,1]
  nyear <- length(years)
  
  # Construct the model matrix
  row <- as.data.frame(t(rep(1, length(c(annual_covars, static_covars, temp_covars)))))
  colnames(row) <- c(annual_covars, static_covars, temp_covars)
  row$temp_type <- 6
  na_covars <- colSums(is.nan(as.matrix(real_data$occ.covs[, c(annual_covars, static_covars)])))
  occ_covars <- c(annual_covars, static_covars)[na_covars == 0]

  occ_formula <- make_formula(row, c(occ_covars, temp_covars), occ_only = TRUE)
  
  raster_brick <- rast("/rsstu/users/j/jkpacifi/NSFiSDMs/context_dependence_everything/data/covar_raster_brick.tif")
  #raster_brick[["latitude_cov"]] <- add_latitude_layer(raster_brick)
  
  # Which 100kmcell is each cell in raster_brick in?
  raster_brick[["cell100"]] <- extract_at_centroids(real_data$grid100, raster_brick[[1]])
  
  range <- vect(range_file) %>% simplifyGeom(tolerance = 0.05) %>% terra::project(crs(raster_brick))
  
  # Convert cells to 50km grid
  grid50<-rast("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/grid50.tif")
  raster_brick2 <- resample(raster_brick, grid50, method = "bilinear")
  raster_brick2[["cell50"]] <- grid50
  
  # Filter just to the 50km cells in the model
  active_mask <- raster_brick2$cell50
  #active_mask[] <- ifelse(terra::values(raster_brick2$cell50) %in% active_mask, 1, NA)
  raster_brick2_active <- mask(raster_brick2, active_mask)
  
  # use terra::mask on the brick to just get cells in the species' range
  masked <- mask(raster_brick2_active, range)
  
  # Just get the layers needed
  selected_layers <- c(static_covars, temp_covars,"cell100","cell50")
  masked <- masked[[selected_layers]]
  
  ##################### Bring in the grid cells ################################
  grid100 <- rast("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/grid100.tif")
  grid50  <- rast("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/grid50.tif")
  
  # Which cells is each cell in masked in?
  masked[["cell100"]] <- extract_at_centroids(grid100, masked[[1]])
  masked[["cell50"]] <- extract_at_centroids(grid50, masked[[1]])
  
  summary(masked)
  
  ######################### Prediction #########################################
  samples <- reslist$samples
  samples <- samples[(1:(nrow(samples) / thin)) * thin,]
  
  intercept_name <- "link_occ_intercept["
  
  occ_covs <- occ_covars
  
  # Using the same prediction grid used in the model
  covs <- inat_xdat_list$xdat_inat_df

    mu_year_array <- array(NA, dim = c(nrow(cells), 3, length(years)))
    # For each year, make a prediction raster based on yearly inputs
    for(i in 1:length(year_in)){
      # This is the species-specific cell-map, mapping 50km to 100km cells - same as was used in the model
      for (g in 1:nrow(cells)) { 
      
      # Index in the same way as the model over the 100km CAR components
      # Now, this index is actually from 1:ncell(raster), so matching back to the raster needs
      # to join on the actual cell50 value
      # Since the raster is 5km res, there are up to 100 cells for each cell50 value
      idx <- inat_xdat_list$inat_cell50_start[g]:inat_xdat_list$inat_cell50_end[g]
      
      # Get the associated scaled cov values for those grid cells (most have multiple in idx)
      if(length(idx) == 1){
        covs_sel1 <- as.data.frame(t(covs[idx, c(occ_covs, temp_covars),i]))
        covs_sel2 <- as.data.frame(t(covs[idx, c(occ_covs),i]))
      }
      
      else{
        covs_sel1 <- as.data.frame(covs[idx, c(occ_covs, temp_covars),i])
        covs_sel2 <- as.data.frame(covs[idx, c(occ_covs),i])
      }

      n_units <- nrow(covs_sel1)
      n_draws <- nrow(samples)
      
      # Build the prediction component matrices
      intercept_mat <- matrix(
        samples[, paste0(intercept_name, cells$cell100[g], "]")],
        nrow = n_draws, ncol = n_units)
      
      mwmt_mat <- outer(
        samples[, paste0("MWMT_effect[", cells$cell100[g], "]")],
        covs_sel1$MWMT)
      
      mcmt_mat <- outer(
        samples[, paste0("MCMT_effect[", cells$cell100[g], "]")],
        covs_sel1$MCMT)
      
      beta <- samples[, paste0("occ_beta[", 1:length(occ_covs), "]")] 
      
      beta_mat <- t(tcrossprod(as.matrix(covs_sel2), beta))
      colnames(beta_mat) <- NULL
      
      year_mat <- outer(samples[, "total_var_beta"], years[i])
      year_mat_expanded <- matrix(year_mat, nrow = nrow(intercept_mat), ncol = ncol(intercept_mat))
      
      # Build the full linear predictor which becomes an iters x sub-cell matrix
      log_lambda <- intercept_mat +
        mwmt_mat +
        mcmt_mat +
        beta_mat +
        year_mat_expanded
      
      # theta parameters
      theta0_vec <- samples[, "theta0"]
      theta1_vec <- samples[, "theta1"]
      
      # log-sum-exp over the subcells, mimicking the model
      max_log <- apply(log_lambda, 1, max)
      
      sum_exp <- max_log + log(rowSums(exp(log_lambda - max_log)))
      
      # compute the intensity
      prediction_vec <- exp(theta0_vec + theta1_vec * sum_exp)
      
      # store posterior summary
      mu_year_array[g, , i] <- quantile(
        prediction_vec,
        probs = c(0.025, 0.5, 0.975),
        na.rm = TRUE)
    }
  }
  
  ###############
  # Make the maps
  ###############
  
  #Initialize an empty raster across the range
  prediction_ras <- masked["cell50"]
  terra::values(prediction_ras) <- NA
  
  prediction_brick <- rast()
  
  cov_mtx <- as.matrix(grid50) %>% 
    as.data.frame() %>% 
    mutate(fine_cell_ind = row_number()) %>% 
    na.omit()
  
  fine_cell_ind_pred <- cells %>%
    left_join(cov_mtx %>% dplyr::select(cell50, fine_cell_ind), 
              by = "cell50") %>%
    filter(!is.na(fine_cell_ind))
  
  # full raster length
  n_ras <- ncell(prediction_ras)
  
  # initialize full raster vectors
  ras_lb_full  <- rep(NA, n_ras)
  ras_med_full <- rep(NA, n_ras)
  ras_ub_full  <- rep(NA, n_ras)
  
  # map model cells to cov_mtx rows
  map_idx <- match(cells$cell50, cov_mtx$cell50)
  
  valid <- !is.na(map_idx)
  
  # corresponding raster indices (only valid ones)
  ras_idx <- cov_mtx$fine_cell_ind[map_idx[valid]]
  
  # Now, build the predicted rasters
  for (t in 1:nyear) {
    
    # reset full rasters
    ras_lb  <- ras_lb_full
    ras_med <- ras_med_full
    ras_ub  <- ras_ub_full
    
    # assign only valid overlapping cells
    ras_lb[ras_idx]  <- mu_year_array[valid, 1, t]
    ras_med[ras_idx] <- mu_year_array[valid, 2, t]
    ras_ub[ras_idx]  <- mu_year_array[valid, 3, t]
    
    # write into raster objects
    r_lb <- prediction_ras
    r_med <- prediction_ras
    r_ub <- prediction_ras
    
    terra::values(r_lb)  <- ras_lb
    terra::values(r_med) <- ras_med
    terra::values(r_ub)  <- ras_ub
    
    # naming
    names(r_lb)  <- paste0("expected_inat_records_", year_in[t], "_LB")
    names(r_med) <- paste0("expected_inat_records_", year_in[t], "_median")
    names(r_ub)  <- paste0("expected_inat_records_", year_in[t], "_UB")
    
    # append
    prediction_brick <- c(prediction_brick, r_lb, r_med, r_ub)
  }
  
  writeRaster(
    prediction_brick,
    paste0("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/integrated_code/Temporal_trend_final/output/maps/rasters/", species, "_", case, "_expected_inat_records_yearly.tif"),
    overwrite = TRUE)
}

extract_at_centroids <- function(raster1, raster2) {
  terra::values(raster2) <- 1
  
  # Get the centroid points of raster2
  centroids <- as.points(raster2)
  
  # Extract raster1 values at these points
  extracted_values <- terra::extract(raster1, centroids)[,2]  # [,2] because extract returns ID and value
  
  # Make a copy of raster2 to hold the new values
  result <- raster2
  terra::values(result) <- extracted_values
  
  return(result)
}


crop_to_nonNA_extent <- function(r) {
  # Create a mask indicating where any layer is non-NA
  nonNA_mask <- app(r, fun = function(x) any(!is.na(x)))
  
  # Get cell numbers of non-NA values
  nonNA_cells <- which(values(nonNA_mask) == 1)
  
  if (length(nonNA_cells) == 0) {
    stop("All values are NA in the raster.")
  }
  
  # Get the coordinates of non-NA cells
  coords <- xyFromCell(nonNA_mask, nonNA_cells)
  
  # Define bounding box from min/max coordinates
  bbox <- ext(min(coords[,1]), max(coords[,1]), min(coords[,2]), max(coords[,2]))
  
  # Crop the raster to the bounding box
  cropped <- crop(r, bbox)
  return(cropped)
}



# =============================================================================
# REFIT v3 map functions (v3 bundles from run_fleet_prep_v3.R, COVSET = v3)
# =============================================================================

#' @name v3_linear_predictor
#' @description eta per 5 km cell for one cell50 block of sub-cells: CAR
#'   intercept + v3 static covariates + climate SVC fields, draws x sub-cells.
#'   No year term, no theta, no iNat-only term.
v3_linear_predictor <- function(cl, samples, g) {
  rr <- cl$inat_cell50_start[g]:cl$inat_cell50_end[g]; c100 <- cl$inat_cell100[g]
  X <- matrix(cl$xdat_inat[rr, , 1], nrow = length(rr))   # static: every year layer is identical
  beta <- samples[, paste0("occ_beta[", seq_len(cl$numOccCovars), "]"), drop = FALSE]
  eta <- matrix(samples[, paste0("link_occ_intercept[", c100, "]")], nrow(samples), length(rr)) + beta %*% t(X)
  if (isTRUE(cl$has_SVC))
    eta <- eta + outer(samples[, paste0("MWMT_effect[", c100, "]")], cl$MWMT_inat[rr, 1]) +
                 outer(samples[, paste0("MCMT_effect[", c100, "]")], cl$MCMT_inat[rr, 1])
  eta
}

#' @name predict_abundance_v3
#' @description Relative ABUNDANCE map per 5 km cell, lambda = exp(eta +
#'   year_beta * year), with year on the bundle's shared scale
#'   ((calendar year - centre) / SD, input_data$scales$year). year_beta is the
#'   camera-anchored trend; theta0, theta1 and year_var are not used. This is the
#'   map for every trend and change figure. Layers: abundance_<year>_{LB,median,UB}
#'   for each requested year, then change_<y0>_<y1>_{LB,median,UB} (absolute
#'   change in lambda) and pct_change_<y0>_<y1>_{LB,median,UB}. Under the
#'   national-scalar model the percent change is the same in every cell
#'   (100 * (exp(year_beta * (y1 - y0) / SD) - 1)); the absolute change varies
#'   with eta. Cells: the iNat sub-cells of the bundle (the species' range),
#'   on the v3 5 km lattice.
#' @param input_data v3 bundle (needs $v3$inat_cell and $scales$year).
#' @param samples Posterior draws matrix (columns occ_beta[], link_occ_intercept[],
#'   MWMT_effect[], MCMT_effect[], year_beta).
#' @param years Calendar years to map (default: the bundle's first and last year).
#' @param thin Keep every thin-th draw.
#' @param template v3 raster (or path) defining the output lattice.
#' @return SpatRaster.
predict_abundance_v3 <- function(input_data, samples, years = NULL, thin = 10,
                                 template = "/share/rwkays/rwkays/covariates_v3/covariates_5km_epsg5070.tif") {
  cl <- input_data$constants_list; v3 <- input_data$v3; ys <- input_data$scales$year$cam
  if (is.null(v3) || is.null(ys)) stop("predict_abundance_v3 needs a v3 bundle (input_data$v3, input_data$scales)")
  stopifnot(identical(unname(ys), unname(input_data$scales$year$inat)))
  if (is.null(years)) years <- range(round(cl$year_vals * ys[2] + ys[1]))
  samples <- samples[seq(thin, nrow(samples), by = thin), , drop = FALSE]
  yb <- samples[, "year_beta"]; ysc <- (years - ys[1]) / ys[2]
  y0 <- years[1]; y1 <- years[length(years)]
  nrow_all <- length(v3$inat_cell)
  out <- matrix(NA_real_, nrow_all, 3 * (length(years) + 2))
  q <- function(m) t(apply(m, 2, stats::quantile, c(0.025, 0.5, 0.975), na.rm = TRUE))
  for (g in seq_len(cl$ncell50)) {
    rr <- cl$inat_cell50_start[g]:cl$inat_cell50_end[g]
    eta <- v3_linear_predictor(cl, samples, g)
    lam <- lapply(ysc, function(y) exp(eta + yb * y))
    for (k in seq_along(years)) out[rr, (3 * k - 2):(3 * k)] <- q(lam[[k]])
    k <- length(years) + 1; out[rr, (3 * k - 2):(3 * k)] <- q(lam[[length(years)]] - lam[[1]])
    k <- k + 1; out[rr, (3 * k - 2):(3 * k)] <- q(100 * (lam[[length(years)]] / lam[[1]] - 1))
  }
  tmpl <- if (inherits(template, "SpatRaster")) template[[1]] else terra::rast(template)[[1]]
  nm <- c(as.vector(t(outer(paste0("abundance_", years), c("_LB", "_median", "_UB"), paste0))),
          paste0("change_", y0, "_", y1, c("_LB", "_median", "_UB")),
          paste0("pct_change_", y0, "_", y1, c("_LB", "_median", "_UB")))
  layers <- lapply(seq_along(nm), function(j) { r <- terra::rast(tmpl); v <- rep(NA_real_, terra::ncell(r))
    v[v3$inat_cell] <- out[, j]; terra::values(r) <- v; names(r) <- nm[j]; r })
  terra::rast(layers)
}

#' @name predict_expected_inat_records_v3
#' @description The iNaturalist INTENSITY per cell50 and year for a v3 bundle:
#'   exp(theta0 + theta1 * log sum_s exp(eta_s + total_var_beta * year_vals[t]) +
#'   pop term), the model's mu. Labelled EXPECTED iNATURALIST RECORDS (per unit
#'   effort); it carries year_var and theta, so it is never an abundance or trend map.
#' @return data.frame: cell50, year, expected_inat_records_{LB,median,UB}.
predict_expected_inat_records_v3 <- function(input_data, samples, thin = 10) {
  cl <- input_data$constants_list; ys <- input_data$scales$year$inat
  samples <- samples[seq(thin, nrow(samples), by = thin), , drop = FALSE]
  tvb <- samples[, "total_var_beta"]; th0 <- samples[, "theta0"]; th1 <- samples[, "theta1"]
  pb <- isTRUE(as.logical(cl$use_inat_pop_bias))
  res <- vector("list", cl$ncell50)
  for (g in seq_len(cl$ncell50)) {
    eta <- v3_linear_predictor(cl, samples, g)
    pop <- if (pb) samples[, "inat_b1"] * cl$pop50[g] + samples[, "inat_b2"] * cl$pop50_sq[g] else 0
    res[[g]] <- do.call(rbind, lapply(seq_len(cl$nyear), function(t) {
      ll <- eta + tvb * cl$year_vals[t]; m <- apply(ll, 1, max)
      mu <- exp(th0 + th1 * (m + log(rowSums(exp(ll - m)))) + pop)
      qq <- stats::quantile(mu, c(0.025, 0.5, 0.975))
      data.frame(cell50 = input_data$v3$cell50_model[g], year = round(cl$year_vals[t] * ys[2] + ys[1]),
                 expected_inat_records_LB = qq[1], expected_inat_records_median = qq[2], expected_inat_records_UB = qq[3])
    }))
  }
  out <- do.call(rbind, res); rownames(out) <- NULL; out
}
