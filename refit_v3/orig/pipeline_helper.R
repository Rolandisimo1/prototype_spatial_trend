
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
    names(r_lb)  <- paste0("mu", year_in[t], "_LB")
    names(r_med) <- paste0("mu", year_in[t], "_median")
    names(r_ub)  <- paste0("mu", year_in[t], "_UB")
    
    # append
    prediction_brick <- c(prediction_brick, r_lb, r_med, r_ub)
  }
  
  writeRaster(
    prediction_brick,
    paste0("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/integrated_code/Temporal_trend_final/output/maps/rasters/", species, "_", case, "_yearly.tif"),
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

