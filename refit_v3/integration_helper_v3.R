# =============================================================================
# integration_helper_v3.R -- REFIT v3 (branch refit-covariates-v3, 2026-11-26).
# Fork of integration_helper_v2.R + the centring additions build_ctr_dirs.py
# appends (integration_helper_v2_ctr). integration_helper_v2.R is NOT edited, so
# every earlier bundle and fit stays reproducible. Changes, all logged in
# REFIT_LOG.md:
#   STEP 0  soil_clay / soil_silt / soil_sand removed everywhere: from the
#           covariate name vectors, from the scaling exclusion in make_inat_xdat
#           (old ~line 207) and as the land-mask layer (elevation is used; same
#           brick, static). The old exclusion left soil UNSCALED on the iNat side
#           while the camera side was z-scored -- a shared-coefficient scale bug.
#           make_inat_xdat now also returns the centring/scaling constants it applied.
#           assert_shared_scales(): stops a bundle build unless the year term and
#           every occ_covars / xdat_inat column used ONE centre and ONE scale in
#           both submodels.
#   STEP 5  every calcIntensity_* takes pop_term (added to log mu outside the theta1
#           coupling). With use_inat_pop_bias = FALSE the model passes 0, which
#           reproduces the old intensity exactly.
#   STEP 2-3 make_inat_xdat_v3() / camera_covars_v3(): static v3 covariates from
#           covariates_5km_epsg5070.tif (added in a later commit).
# =============================================================================
if (requireNamespace("nimble", quietly=TRUE)) suppressMessages(library(nimble))
#Set the spatial covariate names
annual_covars <- c("CWD","Human_pop","NDVI_mean","NDVI_sd","Ag","Deciduous",
                   "Evergreen","Impervious","Mixed","PDSI","PPT","Temp")

static_covars <- c("terrain_ruggedness",
                   "elevation")   # STEP 0: soil_clay/silt/sand dropped

#Set the time-varying spatial covariates
temp_covars <- c("MWMT", "MCMT")

calcIntensity_SVC <- nimbleFunction(run = function(
    intensity_intercept = double(0),
    theta0 = double(0),
    theta1 = double(0),
    MWMT_effect = double(0),
    MCMT_effect = double(0),
    beta   = double(1),
    xdat   = double(2),
    MWMT_dat = double(1),
    MCMT_dat = double(1),
    year_dat = double(0),
    total_var_beta = double(0),
    pop_term = double(0)) {   # STEP 5: iNat-only reporting term, 0 when use_inat_pop_bias = FALSE
  
  log_lambda <- intensity_intercept + 
    (xdat %*% matrix(beta, ncol = 1)) + 
    (MWMT_dat * MWMT_effect) + 
    (MCMT_dat * MCMT_effect) +
    (total_var_beta * year_dat)
  
  mu <- exp(theta0 + theta1 * log(sum(exp(log_lambda))) + pop_term)
  
  return(mu)
  returnType(double(0))
})

calcIntensity_noSVC <- nimbleFunction(run = function(
    intensity_intercept = double(0),
    theta0 = double(0),
    theta1 = double(0),
    beta   = double(1),
    xdat   = double(2),
    year_dat = double(0),
    total_var_beta = double(0),
    pop_term = double(0)) {   # STEP 5: iNat-only reporting term, 0 when use_inat_pop_bias = FALSE
  
  log_lambda <- intensity_intercept + 
    (xdat %*% matrix(beta, ncol = 1)) +
    (total_var_beta * year_dat)
  
  mu <- exp(theta0 + theta1 * log(sum(exp(log_lambda))) + pop_term)
  
  return(mu)
  returnType(double(0))
})

make_inat_cell_year_matrix <- function(df, species) {
  
  mat_df <- df %>%
    select(cell50, Year, all_of(species)) %>%
    pivot_wider(
      names_from = Year,
      values_from = all_of(species),
      values_fill = NA,
      names_sort = TRUE   # FIX 1: enforce chronological column order explicitly.
                          # See inat_effort_matrix_fix.diff -- without this,
                          # column order silently followed order-of-first-
                          # appearance rather than calendar year.
    ) %>%
    arrange(cell50)
  
  mat <- as.matrix(mat_df[,-1])
  rownames(mat) <- mat_df$cell50
  
  return(mat)
}

make_inat_effort_matrix <- function(df) {
  # df must have columns: cell50, Year, effort
  
  effort_df <- df %>%
    group_by(cell50, Year) %>%
    summarise(effort_sum = sum(effort, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(
      names_from = Year,
      values_from = effort_sum,
      values_fill = 0,  # fill zeros where no effort
      names_sort = TRUE  # FIX 1: this is the actual bug fix -- see
                         # inat_effort_matrix_fix.diff. Without this, column
                         # order followed first-appearance-by-cell50 (this
                         # function groups by cell50 BEFORE Year), silently
                         # displacing any Year missing from the lowest-ID
                         # cell50 to the end of the matrix. Confirmed to have
                         # corrupted moose (2008/2010/2011 shifted to the
                         # tail) and WTD (2010 shifted to the tail) in the
                         # original converged bundles.
    ) %>%
    arrange(cell50)
  
  # convert to matrix
  mat <- as.matrix(effort_df[,-1])
  rownames(mat) <- effort_df$cell50
  
  return(mat)
}

make_inat_xdat <- function(inat_df, real_data, species) {
  
  # Using Ben's orig raster brick for grid scaling and static covs
  raster_brick <- rast("/rsstu/users/j/jkpacifi/NSFiSDMs/context_dependence_everything/data/covar_raster_brick.tif")
  raster_brick[["latitude_cov"]] <- add_latitude_layer(raster_brick)
  
  # Just get the layers needed
  selected_layers <- c(static_covars, temp_covars)
  raster_brick <- raster_brick[[selected_layers]]
  
  grid100 <- rast("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/grid100.tif")
  grid50  <- rast("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/grid50.tif")
  
  # Get array dims
  rast1<-rast("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/Raster_bricks/raster_brick_2008.tif")
  rast1 <- resample(rast1, raster_brick, method = "bilinear")
  
  #Make a raster mask 
  mask <- mask(raster_brick["elevation"], rast1["NDVI_mean"])   # STEP 0: was soil_clay
  
  #Apply the mask across the bricks
  masked_brick <- mask(raster_brick, mask)
  masked_rast1 <- mask(rast1, mask)
  
  # Combine the rasters
  combo_brick <- c(masked_brick, masked_rast1)
  
  # Figure out which cell100 each raster_brick cell is in. 
  grid50_downscaled <- resample(grid50, combo_brick, method = "mode")
  terra::values(grid50_downscaled)[is.na(terra::values(grid50_downscaled))] <- 0
  terra::values(grid50_downscaled) <- ifelse(
    terra::values(grid50_downscaled) %in% inat_df$cell50,
    terra::values(grid50_downscaled),
    NA)
  
  combo_brick[["cell50"]] <- grid50_downscaled
  x <- as.data.frame(combo_brick)
  dim(x)
  
  # Build out the xdat matrix for inat data. Need one row per
  # 5 km brick cell contained inside a 50 km inat cell
  # for each year
  years <- 2008:2025

  xdat_inat_df_yr <- array(NA,
                           dim = c(dim(x)[1], dim(x)[2]+2, length(years)),
                           dimnames = list(1:dim(x)[1],
                                           c(colnames(x),"MCMT_sq","MWMT_sq"),
                                           years))
  
  for(i in 1:length(years)){
    
    year_i <- years[i]
    
    rast_i <- rast(paste0("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/Raster_bricks/raster_brick_", year_i, ".tif"))
    
    # Align with raster_brick
    rast_i2 <- resample(rast_i, raster_brick, method = "bilinear")
    
    #Apply the mask across the brick
    masked_rasti2 <- mask(rast_i2, mask)
    
    # Combine the two raster bricks
    combined_brick <- c(masked_brick, masked_rasti2)
    
    # Figure out which cell100 each raster_brick cell is in. 
    grid50_downscaled <- resample(grid50, combined_brick, method = "mode")
    terra::values(grid50_downscaled)[is.na(terra::values(grid50_downscaled))] <- 0
    terra::values(grid50_downscaled) <- ifelse(
      terra::values(grid50_downscaled) %in% inat_df$cell50,
      terra::values(grid50_downscaled),
      NA)
    
    #stopifnot(all(table(as.numeric(terra::values(grid50_downscaled))) == 100))
    
    combined_brick[["cell50"]] <- grid50_downscaled
    
    xdat_inat_df <- as.data.frame(combined_brick)
    
    xdat_mat <- as.matrix(xdat_inat_df)
    
    xdat_inat_df_yr[,1:ncol(xdat_mat),i] <- xdat_mat

  }  

  # Filter across the array to remove cells with NAs in cell50 or NDVI_mean in any year
  cell50_col <- which(colnames(xdat_inat_df_yr) == "cell50")
  ndvi_col   <- which(colnames(xdat_inat_df_yr) == "NDVI_mean")
  
  # Create a logical vector for rows to keep:
  keep_rows <- apply(xdat_inat_df_yr[, c(cell50_col, ndvi_col), ], 1, function(x) all(!is.na(x)))
  
  # Subset the array
  xdat_inat_df_yr_filtered <- xdat_inat_df_yr[keep_rows, , ]
  dim(xdat_inat_df_yr_filtered)
  
  # Scale the covariates
  covars_toscale <- c(static_covars, temp_covars, annual_covars)
  # STEP 0: soil exclusion removed (soil is no longer a covariate)
  applied_scaling <- list()
  xdat_inat_df_yr_scaled <- xdat_inat_df_yr_filtered
  for (ii in seq_along(covars_toscale)) {

    covar_name <- covars_toscale[ii]
    col_idx <- which(colnames(xdat_inat_df_yr_filtered)==covar_name)
    
    # Loop over years
    for (yr in 1:dim(xdat_inat_df_yr_filtered)[3]) {
      
      # Extract the column for this year
      covar_values <- xdat_inat_df_yr_filtered[, col_idx, yr]
      
      # Interpolate NAs within each cell50 group
      cells_wNA <- unique(xdat_inat_df_yr_filtered[, which(colnames(xdat_inat_df_yr_filtered) == "cell50"), yr][is.na(covar_values)])
      
      for (g in cells_wNA) {
        inds <- which(xdat_inat_df_yr_filtered[, which(colnames(xdat_inat_df_yr_filtered) == "cell50"), yr] == g)
        covar_values[inds] <- ifelse(
          is.na(covar_values[inds]),
          mean(covar_values[inds], na.rm = TRUE),
          covar_values[inds])
      }
      
      # Set any final NAs to the mean
      covar_values[which(is.na(covar_values))] <- mean(covar_values, na.rm = TRUE)
      
      # Apply scaling
      scaling <- real_data$scaling_factors[which(real_data$scaling_factors$covar == covar_name),]
      stopifnot("no camera scaling constant for an iNat covariate" = nrow(scaling) == 1)
      applied_scaling[[covar_name]] <- c(center = scaling$mean, scale = scaling$sd)
      covar_values2 <- (covar_values - scaling$mean) / scaling$sd
      
      # Put back into array
      xdat_inat_df_yr_scaled[, col_idx, yr] <- covar_values2
      
    }
  }
  
  # ===========================================================================
  # From here Claude has fixed the broken indexing
  # ===========================================================================
  
  # (2) NA GUARD -------------------------------------------------------------
  # Fill any residual NAs in covariate columns (e.g. the unscaled soil layers,
  # which are not handled by the scaling loop above). This prevents the
  # downstream model.matrix() calls in prep from dropping rows and thereby
  # breaking the correspondence with inat_cell50_start/end.
  all_cols  <- dimnames(xdat_inat_df_yr_scaled)[[2]]
  fill_cols <- setdiff(all_cols, "cell50")  # never overwrite the cell ID column
  for (yr in 1:dim(xdat_inat_df_yr_scaled)[3]) {
    for (cc in fill_cols) {
      v <- xdat_inat_df_yr_scaled[, cc, yr]
      if (any(is.na(v))) {
        v[is.na(v)] <- mean(v, na.rm = TRUE)
        xdat_inat_df_yr_scaled[, cc, yr] <- v
      }
    }
  }
  
  # (1) ROW ORDER FIX --------------------------------------------------------
  # Reorder the array rows by cell50 so that inat_cell50_start[g]:inat_cell50_end[g]
  # is a contiguous block containing exactly the fine cells of model cell g.
  # cell50 is identical across year slices, so slice 1 defines the ordering.
  ord <- order(xdat_inat_df_yr_scaled[, "cell50", 1])
  xdat_inat_df_yr_scaled <- xdat_inat_df_yr_scaled[ord, , , drop = FALSE]
  
  # Compute the index ranges ON THE REORDERED ARRAY (now contiguous by cell50)
  cell50_sorted   <- xdat_inat_df_yr_scaled[, "cell50", 1]
  cell50_forModel <- as.integer(as.factor(cell50_sorted))  # 1..G, contiguous
  n_groups        <- max(cell50_forModel)
  
  inat_cell50_start <- inat_cell50_end <- integer(n_groups)
  for (i in seq_len(n_groups)) {
    w <- which(cell50_forModel == i)
    inat_cell50_start[i] <- min(w)
    inat_cell50_end[i]   <- max(w)
  }
  
  # Sanity checks: ranges are contiguous and each maps to a single cell50
  stopifnot(all(inat_cell50_end >= inat_cell50_start))
  stopifnot(all(vapply(seq_len(n_groups),
                       function(i) length(unique(cell50_sorted[inat_cell50_start[i]:inat_cell50_end[i]])) == 1L,
                       logical(1))))
  
  cell50_model <- sort(unique(cell50_sorted))  # cell50 for group i is cell50_model[i]
  
  return(list(
    xdat_inat_df      = xdat_inat_df_yr_scaled,
    inat_cell50_start = inat_cell50_start,
    inat_cell50_end   = inat_cell50_end,
    cell50_model      = cell50_model,
    applied_scaling   = applied_scaling))
}

# STEP 0: prep_inat_data_grid() and prep_inat_data_grid_unmasked() removed from the v3 helper -- they
# built grid50 from a soil_clay product and are never called by the fleet prep, which reads the
# existing union iNat grid CSVs (and grid50.tif) directly. They remain in integration_helper_v2.R.

# ---- CENTRING TEST 2026-11-03 (only addition) ----
calcIntensity_SVC_ctr <- nimbleFunction(run = function(
    intensity_intercept = double(0),
    theta0c = double(0),
    C_ctr = double(0),
    theta1 = double(0),
    MWMT_effect = double(0),
    MCMT_effect = double(0),
    beta   = double(1),
    xdat   = double(2),
    MWMT_dat = double(1),
    MCMT_dat = double(1),
    year_dat = double(0),
    total_var_beta = double(0),
    pop_term = double(0)) {   # STEP 5: iNat-only reporting term, 0 when use_inat_pop_bias = FALSE
  
  log_lambda <- intensity_intercept + 
    (xdat %*% matrix(beta, ncol = 1)) + 
    (MWMT_dat * MWMT_effect) + 
    (MCMT_dat * MCMT_effect) +
    (total_var_beta * year_dat)
  
  mu <- exp(theta0c + theta1 * (log(sum(exp(log_lambda))) - C_ctr) + pop_term)
  
  return(mu)
  returnType(double(0))
})

calcIntensity_noSVC_ctr <- nimbleFunction(run = function(
    intensity_intercept = double(0),
    theta0c = double(0),
    C_ctr = double(0),
    theta1 = double(0),
    beta   = double(1),
    xdat   = double(2),
    year_dat = double(0),
    total_var_beta = double(0),
    pop_term = double(0)) {   # STEP 5: iNat-only reporting term, 0 when use_inat_pop_bias = FALSE
  
  log_lambda <- intensity_intercept + 
    (xdat %*% matrix(beta, ncol = 1)) +
    (total_var_beta * year_dat)
  
  mu <- exp(theta0c + theta1 * (log(sum(exp(log_lambda))) - C_ctr) + pop_term)
  
  return(mu)
  returnType(double(0))
})


# ---- STEP 0: shared-scale assertion ------------------------------------------
#' @name assert_shared_scales
#' @description Stop a bundle build unless the camera and iNaturalist submodels
#'   used ONE centring and ONE scaling constant for the year term and for every
#'   covariate column they share. Reads input_data$scales, a named list with one
#'   entry per term: list(cam = c(center, scale), inat = c(center, scale),
#'   derived = TRUE/FALSE). Derived columns (squares, products of z-scores) carry
#'   no constants of their own and are checked to be built from registered terms.
#'   Also back-checks the year term numerically against the calendar years.
#' @param input_data A bundle as written by run_fleet_prep_v3.R.
#' @return invisible(TRUE); stops on any failure.
assert_shared_scales <- function(input_data) {
  sc <- input_data$scales; cl <- input_data$constants_list
  if (is.null(sc)) stop("assert_shared_scales: bundle carries no $scales record")
  need <- unique(c("year", colnames(cl$occ_covars), dimnames(cl$xdat_inat)[[2]]))
  if (isTRUE(cl$has_SVC)) need <- unique(c(need, "MWMT", "MCMT"))   # climate SVC fields multiply both streams
  miss <- setdiff(need, names(sc))
  if (length(miss)) stop("assert_shared_scales: no scale record for ", paste(miss, collapse = ", "))
  if (!identical(colnames(cl$occ_covars), dimnames(cl$xdat_inat)[[2]]))
    stop("assert_shared_scales: occ_covars and xdat_inat columns differ in name or order")
  for (nm in need) {
    e <- sc[[nm]]
    if (isTRUE(e$derived)) {
      if (is.null(e$from) || !all(e$from %in% names(sc))) stop("assert_shared_scales: derived ", nm, " built from unregistered terms")
      next
    }
    if (length(e$cam) != 2 || length(e$inat) != 2 || any(!is.finite(c(e$cam, e$inat))))
      stop("assert_shared_scales: incomplete constants for ", nm)
    if (!identical(unname(e$cam), unname(e$inat)))
      stop(sprintf("assert_shared_scales: %s scaled differently -- camera centre %.6g sd %.6g, iNat centre %.6g sd %.6g",
                   nm, e$cam[1], e$cam[2], e$inat[1], e$inat[2]))
    if (e$cam[2] <= 0) stop("assert_shared_scales: non-positive scale for ", nm)
  }
  # numeric back-check of the year term on both streams
  y <- sc$year$cam
  cam_back  <- cl$year_occ * y[2] + y[1]
  inat_back <- cl$year_vals * y[2] + y[1]
  if (max(abs(cam_back - round(cam_back))) > 1e-6 || max(abs(inat_back - round(inat_back))) > 1e-6)
    stop("assert_shared_scales: year_occ / year_vals do not map back to whole calendar years with the registered constants")
  if (!all(round(cam_back) %in% round(inat_back)))
    stop("assert_shared_scales: a camera year falls outside the iNat calendar years")
  cat("assert_shared_scales PASSED:", length(need), "terms (year +", length(need) - 1, "covariate columns),",
      sum(vapply(sc[need], function(e) isTRUE(e$derived), logical(1))), "derived\n")
  invisible(TRUE)
}

# =============================================================================
# STEPS 2-3: static v3 covariate set from covariates_5km_epsg5070.tif
# =============================================================================
V3_RASTER <- "/share/rwkays/rwkays/covariates_v3/covariates_5km_epsg5070.tif"
V3_BANDS  <- c("ag", "deciduous", "evergreen", "mixed", "wetland", "forest_total", "pop_density",
               "MWMT", "MCMT", "CWD_mm", "elev_sd", "dist_water_km", "pa_strict", "in_l48")
# occ_covars columns in model order (13); MWMT and MCMT stay in their SVC fields.
V3_MAIN    <- c("log_pop", "ag", "deciduous", "evergreen", "mixed", "rugged", "CWD",
                "log_dist_water", "wetland", "pa_strict")
V3_DERIVED <- c("log_pop_sq", "water_x_cwd", "forest_x_mwmt")
V3_OCC     <- c("log_pop", "log_pop_sq", "ag", "deciduous", "evergreen", "mixed", "rugged", "CWD",
                "log_dist_water", "wetland", "pa_strict", "water_x_cwd", "forest_x_mwmt")
V3_TIGHT   <- c("log_pop_sq", "water_x_cwd", "forest_x_mwmt")   # STEP 6: prior sd = 1

#' @name v3_read_raster
#' @description Open the v3 raster and check its band names and order.
v3_read_raster <- function(path = V3_RASTER) {
  r <- terra::rast(path)
  if (!identical(names(r), V3_BANDS))
    stop("v3 raster bands are not ", paste(V3_BANDS, collapse = ","), " -- got ", paste(names(r), collapse = ","))
  r
}

#' @name v3_transform
#' @description Step 2 transforms of the raw v3 bands (data.frame with V3_BANDS
#'   columns) into the untransformed-to-model scale; forest_total is kept only to
#'   build forest_x_mwmt.
v3_transform <- function(b) {
  data.frame(log_pop = log1p(b$pop_density), ag = b$ag, deciduous = b$deciduous,
             evergreen = b$evergreen, mixed = b$mixed, rugged = log1p(b$elev_sd),
             CWD = b$CWD_mm / 100, log_dist_water = log(b$dist_water_km + 0.3),
             wetland = sqrt(b$wetland), pa_strict = b$pa_strict,
             MWMT = b$MWMT, MCMT = b$MCMT, forest_total = b$forest_total)
}

#' @name v3_camera_raw
#' @description Raw v3 band values at each camera deployment: the 5 km cell
#'   containing the deployment (longitude/latitude in occ.covs, WGS84). Stops if
#'   any deployment falls outside the raster or on in_l48 = 0.
v3_camera_raw <- function(occ_covs, r) {
  stopifnot(all(c("longitude", "latitude") %in% names(occ_covs)))
  pts <- terra::project(terra::vect(as.data.frame(occ_covs[, c("longitude", "latitude")]),
                                    geom = c("longitude", "latitude"), crs = "EPSG:4326"), terra::crs(r))
  cid <- terra::cellFromXY(r, terra::crds(pts))
  if (anyNA(cid)) stop("STOP (in_l48 rule): ", sum(is.na(cid)), " camera deployments fall outside the v3 raster")
  b <- as.data.frame(r[cid])
  bad <- which(b$in_l48 != 1)
  if (length(bad)) stop("STOP (in_l48 rule): ", length(bad), " camera deployments fall on in_l48 = 0 (",
                        length(unique(cid[bad])), " distinct 5 km cells), e.g. lon/lat ",
                        paste(sprintf("%.3f/%.3f", occ_covs$longitude[head(bad, 5)], occ_covs$latitude[head(bad, 5)]), collapse = "; "))
  list(raw = b, cell = cid)
}

#' @name v3_inat_subcells
#' @description iNat sub-cell geometry: the 5 km cells of Ben's brick that carry
#'   land data (elevation layer non-NA -- the same land mask make_inat_xdat uses,
#'   without the annual NDVI requirement, since NDVI is no longer a covariate)
#'   whose cell50 is an active cell50 of this species. Requires the brick and the
#'   v3 raster to share a lattice (Step 1). Returns rows ordered by cell50 with
#'   contiguous start/end, the raw v3 values, and stops if any sub-cell falls on
#'   in_l48 = 0 or any active cell50 has no sub-cell.
v3_inat_subcells <- function(inat_df, r,
    brick_path = "/rsstu/users/j/jkpacifi/NSFiSDMs/context_dependence_everything/data/covar_raster_brick.tif",
    grid50_path = "/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/grid50.tif") {
  brick <- terra::rast(brick_path)[["elevation"]]
  grid50 <- terra::rast(grid50_path)
  g50 <- terra::resample(grid50, brick, method = "mode")   # as in make_inat_xdat
  active <- sort(unique(inat_df$cell50))
  land <- !is.na(terra::values(brick)[, 1]); gv <- terra::values(g50)[, 1]
  keep <- which(land & !is.na(gv) & gv %in% active)
  xy <- terra::xyFromCell(brick, keep)
  cid <- terra::cellFromXY(r, xy)
  if (anyNA(cid)) stop("STOP: ", sum(is.na(cid)), " iNat sub-cells fall outside the v3 raster")
  off <- max(abs(terra::xyFromCell(r, cid) - xy))
  if (off > 1e-6) stop("STOP: brick and v3 cell centres differ by ", off, " m -- lattices do not coincide")
  b <- as.data.frame(r[cid]); c50 <- gv[keep]
  bad <- which(b$in_l48 != 1)
  if (length(bad)) {
    tb <- table(c50[bad])
    stop("STOP (in_l48 rule): ", length(bad), " of ", length(keep), " iNat sub-cells in this species' range fall on in_l48 = 0, in ",
         length(tb), " cell50s (", paste(head(names(tb), 10), collapse = ","), if (length(tb) > 10) ",..." else "", ")")
  }
  miss <- setdiff(active, unique(c50))
  if (length(miss)) stop("STOP: ", length(miss), " active cell50s have no land sub-cell: ", paste(head(miss, 10), collapse = ","))
  ord <- order(c50, keep)
  b <- b[ord, , drop = FALSE]; c50 <- c50[ord]; cid <- cid[ord]
  g <- as.integer(factor(c50, levels = active))
  start <- vapply(seq_along(active), function(i) min(which(g == i)), integer(1))
  end   <- vapply(seq_along(active), function(i) max(which(g == i)), integer(1))
  stopifnot(all(end - start + 1 == tabulate(g, length(active))))
  list(raw = b, cell50 = c50, cell = cid, start = start, end = end, cell50_model = active)
}

#' @name v3_design
#' @description Step 3, in order: transform; clamp the iNat values of each
#'   covariate to the 1st-99th percentile over camera sites; standardise every
#'   covariate with ONE mean and SD computed over camera sites, applied to both
#'   streams; build the derived columns from the z-scores (not re-standardised).
#' @return list(cam (data.frame, z), inat (data.frame, z), scales (for
#'   assert_shared_scales), clamp (table), pop_center).
v3_design <- function(cam_raw, inat_raw) {
  ct <- v3_transform(cam_raw); it <- v3_transform(inat_raw)
  base <- c(V3_MAIN, "MWMT", "MCMT", "forest_total")
  clamp <- data.frame(covar = base, q01 = NA_real_, q99 = NA_real_, inat_below = NA_integer_, inat_above = NA_integer_,
                      center = NA_real_, scale = NA_real_)
  cz <- ct; iz <- it; scales <- list()
  for (k in seq_along(base)) {
    v <- base[k]
    q <- stats::quantile(ct[[v]], c(0.01, 0.99), names = FALSE, type = 7)
    clamp$q01[k] <- q[1]; clamp$q99[k] <- q[2]
    clamp$inat_below[k] <- sum(it[[v]] < q[1]); clamp$inat_above[k] <- sum(it[[v]] > q[2])
    iv <- pmin(pmax(it[[v]], q[1]), q[2])
    m <- mean(ct[[v]]); s <- stats::sd(ct[[v]])
    if (!is.finite(s) || s <= 0) stop("covariate ", v, " has zero variance over camera sites")
    clamp$center[k] <- m; clamp$scale[k] <- s
    cz[[v]] <- (ct[[v]] - m) / s; iz[[v]] <- (iv - m) / s
    scales[[v]] <- list(cam = c(m, s), inat = c(m, s), derived = FALSE)
  }
  pop_center <- mean(cz$log_pop)   # camera-site mean of z_log_pop (0 up to rounding)
  cz$log_pop_sq <- (cz$log_pop - pop_center)^2; iz$log_pop_sq <- (iz$log_pop - pop_center)^2
  cz$water_x_cwd <- cz$log_dist_water * cz$CWD;  iz$water_x_cwd <- iz$log_dist_water * iz$CWD
  cz$forest_x_mwmt <- cz$forest_total * cz$MWMT; iz$forest_x_mwmt <- iz$forest_total * iz$MWMT
  scales$log_pop_sq    <- list(derived = TRUE, from = "log_pop", center_before_square = pop_center)
  scales$water_x_cwd   <- list(derived = TRUE, from = c("log_dist_water", "CWD"))
  scales$forest_x_mwmt <- list(derived = TRUE, from = c("forest_total", "MWMT"))
  list(cam = cz, inat = iz, scales = scales, clamp = clamp, pop_center = pop_center)
}

#' @name v3_vif
#' @description Pearson correlation matrix and VIF of a design matrix.
v3_vif <- function(X) {
  R <- stats::cor(X)
  vif <- tryCatch(diag(solve(R)), error = function(e) rep(Inf, ncol(X)))
  list(cor = R, vif = stats::setNames(vif, colnames(X)))
}
