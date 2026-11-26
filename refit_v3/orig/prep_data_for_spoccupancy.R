if (!requireNamespace("spOccupancy", quietly=TRUE)) message("NOTE: spOccupancy not installed - skipping (unused in prep)") else suppressMessages(library(spOccupancy))
library(tidyverse)
library(terra)
if (!requireNamespace("unmarked", quietly=TRUE)) message("NOTE: unmarked skipped (unused in prep)") else suppressMessages(library(unmarked))
library(sf)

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

taxon_key <- read_csv("/rsstu/users/j/jkpacifi/NSFiSDMs/context_dependence_everything/data/target_species.csv") %>% 
  mutate(species = tolower(common_name)) %>% 
  dplyr::select(-common_name) %>% 
  mutate(sci_name_clean = paste0(taxon_genus, "_", taxon_spec),
         common_name_clean = gsub("[ -']", "_", species))

# Gather species range filenames
species_range_files <- character(length(taxon_key$sci_name))
for (i in 1:length(species_range_files)) {
  sciname <- gsub(" ", "_", taxon_key$sci_name[i])
  if (sciname == "Pekania_pennanti") sciname <- "Martes_pennanti"
  
  match_res <- list.files("/rsstu/users/j/jkpacifi/NSFiSDMs/context_dependence_everything/data/iucn_ranges_extantonly/", 
                          pattern = paste0(sciname, ".*.shp"),
                          full.names = TRUE)
  
  species_range_files[i] <- match_res
}
taxon_key$rangefile <- species_range_files

add_latitude_layer <- function(raster_brick) {
  temp_ras <- raster_brick[[1]]
  terra::values(temp_ras) <- 0
  pts <- vect(crds(temp_ras, df = TRUE), geom = c("x", "y"), crs = crs(temp_ras))
  pts_ll <- project(pts, "EPSG:4326")
  lat <- as.data.frame(pts_ll, geom = "XY")$y
  terra::values(temp_ras) <- lat
  names(temp_ras) <- "latitude"
  temp_ras
}

prep_spoccupancy_data_withBrick <- function(species, redo = FALSE) {
  
  #umflist <- readRDS("/rsstu/users/j/jkpacifi/NSFiSDMs/context_dependence_everything/data/umflist.RDS")
  umflist <- readRDS("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/umflist.RDS")
  
  data_outfile <- paste0("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/forSPO/", species, "_4SPO.RDS")
  
  if (!file.exists(data_outfile) || redo) {
    
    t_ind <- which(taxon_key$common_name_clean == species)
    sciname <- taxon_key$sci_name[t_ind]
    
    dat <- umflist[[sciname]]
    
    reshape_to_3d_array <- function(x, y) {
      # Get the dimensions of y
      nrow_y <- nrow(y)
      ncol_y <- ncol(y)
      
      # Initialize a 3D array to hold the reshaped matrices
      result_array <- array(NA, dim = c(nrow_y, ncol_y, ncol(x)))
      
      # Loop through each column of x and reshape it to the dimensions of y
      for (i in seq_len(ncol(x))) {
        result_array[, , i] <- matrix(x[, i], nrow = nrow_y, ncol = ncol_y, byrow = TRUE)
      }
      
      dimnames(result_array)[[3]] <- colnames(x)
      
      return(result_array)
    }
    
    obs_dat <- reshape_to_3d_array(dat@obsCovs, dat@y)
    
    site_pts <- vect(dat@siteCovs, geom = c("longitude", "latitude"), 
                     crs = "+proj=longlat")
    
    #Brick for the static and temp_covars - Ben's original brick
    raster_brick <- rast("/rsstu/users/j/jkpacifi/NSFiSDMs/context_dependence_everything/data/covar_raster_brick.tif")
    raster_brick[["latitude_cov"]] <- add_latitude_layer(raster_brick)
    
    covar_mtx <- extract(raster_brick, site_pts) %>% select(-ID)
    covar_mtx <- covar_mtx %>% select(all_of(c(static_covars, temp_covars)))
    
    # inds_to_keep <- sample(which(rowSums(is.na(dat@siteCovs)) == 0 & obs_dat[,1,"year"] %in% -1:3), 
    #                        5000, replace = F)
    inds_to_keep <- which(rowSums(is.na(dat@siteCovs)) == 0 & 
                            rowSums(is.na(covar_mtx)) == 0)
    
    coords_as_unique <- dat@siteCovs[inds_to_keep, ] %>% 
      ungroup() %>% 
      distinct(longitude, latitude) %>% 
      mutate(loc_ID = row_number())
    
    # Joining the static occ covs to dat@siteCovs
    occ.covs.static <- dat@siteCovs %>% 
      bind_cols(covar_mtx) %>% 
      .[inds_to_keep, ] %>% 
      ungroup() %>% 
      left_join(coords_as_unique) %>%
      mutate(order=seq(1,n()))
    
    # Split occ.covs.static by year
    occ.covs.split <- split(occ.covs.static, occ.covs.static$year)
    
    # For each year, append the annual covs
    occ_covs_df2<-list()
    for(i in 1:length(names(occ.covs.split))){
      
      occ_covs_df<-occ.covs.split[[i]]
      year_i<-names(occ.covs.split)[i]
      
      site_pts_year <- vect(occ_covs_df, geom = c("longitude", "latitude"), 
                            crs = "+proj=longlat")
      
      rast_i<-rast(paste0("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/Raster_bricks/raster_brick_", year_i, ".tif"))
      
      covar_mtx2 <- extract(rast_i, site_pts_year) %>% select(-ID)
      
      occ_covs_df2[[i]]<-occ_covs_df%>%bind_cols(covar_mtx2)
    }
    
    # Now, combine the split df back together
    occ.covs <- do.call("rbind",occ_covs_df2)
    
    # Some NAs - filling with means and put back in starting order
    occ.covs <- occ.covs %>%
      mutate(across(everything(), ~ ifelse(is.na(.), mean(., na.rm = TRUE), .)))%>%
      arrange(order)

    # Scale covariates
    covars_toscale <- c(static_covars, temp_covars, annual_covars)
    covars_toscale <- covars_toscale[!grepl("_sq$", covars_toscale)]
    
    scaling_factors <- data.frame(
      covar = covars_toscale,
      mean = colMeans(occ.covs[, covars_toscale]),
      sd = apply(occ.covs[, covars_toscale], 2, sd),
      type = "site")
    
    for (i in 1:length(covars_toscale)) {
      occ.covs[, scaling_factors$covar[i]] <- 
        (occ.covs[, scaling_factors$covar[i]] - scaling_factors$mean[i]) /
        scaling_factors$sd[i]
    }
    
    occ.covs$MCMT_sq <- occ.covs$MCMT^2
    occ.covs$MWMT_sq <- occ.covs$MWMT^2
    
    # Scale detection covars
    det.covs <- list(
      yday_scaled = obs_dat[inds_to_keep, , "yday_scaled"],
      canopy_height_scaled = obs_dat[inds_to_keep, 1, "canopy_height_scaled"],
      log_roaddist_scaled = obs_dat[inds_to_keep, 1, "log_roaddist_scaled"]
    )
    det.covs$yday_scaled_sq <- det.covs$yday_scaled^2
    
    spocc_dat <- list(
      y = dat@y[inds_to_keep, ],
      occ.covs = occ.covs,
      det.covs = det.covs,
      coords = as.matrix(coords_as_unique[, 1:2]),
      grid.index = occ.covs$loc_ID,
      species = species,
      scaling_factors = scaling_factors
    )
    
    spocc_dat$y[spocc_dat$y > 0] <- 1
    
    if (!file.exists("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/grid100.tif")) {
      # Make a 100km grid
      grid100 <- terra::aggregate(raster_brick[[1]], fact = 20, na.rm = T)
      terra::values(grid100)[!is.na(terra::values(grid100))] <- 1:sum(!is.na(terra::values(grid100)))
      terra::writeRaster(grid100, "/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/grid100.tif")
    } else {
      grid100 <- rast("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/grid100.tif")
    }
    adj <- numeric()
    num <- numeric(max(terra::values(grid100), na.rm = T))
    
    for (i in 1:max(terra::values(grid100), na.rm = T)) {
      cell_id <- which(terra::values(grid100) == i)
      
      neighbors <- as.numeric(adjacent(grid100, cell_id))
      neighbor_cell_IDs <- terra::values(grid100)[neighbors]
      neighbor_cell_IDs <- neighbor_cell_IDs[!is.na(neighbor_cell_IDs)]
      
      num[i] <- length(neighbor_cell_IDs)
      adj <- c(adj, neighbor_cell_IDs)
    }
    spocc_dat$continent_adj_info <- list(adj = adj, num = num)
    
    spocc_dat$occ.covs$spatcell <- extract(grid100, vect(spocc_dat$occ.covs[, c("longitude", "latitude")],
                                                         geom = c("longitude", "latitude"), crs = "+proj=longlat"))[,2]
    spocc_dat$grid100 <- grid100
    
    saveRDS(spocc_dat, data_outfile)
    
  } else {
    grid100 <- rast("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/grid100.tif")
    spocc_dat <- readRDS(data_outfile)
    spocc_dat$grid100 <- grid100
  }
  
  return(spocc_dat)
}

prep_spoccupancy_data <- function(species, redo = FALSE) {
  
  #umflist <- readRDS("/rsstu/users/j/jkpacifi/NSFiSDMs/context_dependence_everything/data/umflist.RDS")
  umflist <- readRDS("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/umflist.RDS")
  
  data_outfile <- paste0("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/integrated_code/Temporal_trend_final/data/forSPO/", species, "_4SPO.RDS")
  
  if (!file.exists(data_outfile) || redo) {
    
    t_ind <- which(taxon_key$common_name_clean == species)
    sciname <- taxon_key$sci_name[t_ind]
    
    dat <- umflist[[sciname]]
    
    reshape_to_3d_array <- function(x, y) {
      # Get the dimensions of y
      nrow_y <- nrow(y)
      ncol_y <- ncol(y)
      
      # Initialize a 3D array to hold the reshaped matrices
      result_array <- array(NA, dim = c(nrow_y, ncol_y, ncol(x)))
      
      # Loop through each column of x and reshape it to the dimensions of y
      for (i in seq_len(ncol(x))) {
        result_array[, , i] <- matrix(x[, i], nrow = nrow_y, ncol = ncol_y, byrow = TRUE)
      }
      
      dimnames(result_array)[[3]] <- colnames(x)
      
      return(result_array)
    }
    
    obs_dat2 <- reshape_to_3d_array(dat@obsCovs, dat@y)
    
    site_pts2 <- vect(dat@siteCovs, geom = c("longitude", "latitude"), 
                     crs = "+proj=longlat")
    
    #Match to the species range
    rangefile <- taxon_key$rangefile[t_ind]
    #range<-st_read(paste0("species_range_files",species,".shp"))
    range<-st_read(rangefile)
    range_poly <- terra::vect(range)
    site_pts <- site_pts2[range_poly, ]
    
    deps_in_range<-as.character(site_pts$deployment_id)
    ind<-which(site_pts2$deployment_id%in%deps_in_range)
    
    #Update obs dat, y dat and site dat
    obs_dat<-obs_dat2[ind,,]
    dat@siteCovs<-dat@siteCovs[ind,]
    dat@y<-dat@y[ind,]
    site_pts <- site_pts2[ind, ]
    
    #Brick for the static and temp_covars - Ben's original brick
    raster_brick <- rast("/rsstu/users/j/jkpacifi/NSFiSDMs/context_dependence_everything/data/covar_raster_brick.tif")
    raster_brick[["latitude_cov"]] <- add_latitude_layer(raster_brick)
    
    covar_mtx <- extract(raster_brick, site_pts) %>% select(-ID)
    covar_mtx <- covar_mtx %>% select(all_of(c(static_covars, temp_covars)))
    
    # Filter by site covs
    inds1 <- which(rowSums(is.na(dat@siteCovs)) == 0 &
                     rowSums(is.na(covar_mtx)) == 0)
    
    # Remove those with only a single occasion
    y_sub <- dat@y[inds1, ]
    na_count <- rowSums(is.na(y_sub))
    remove_sub <- as.numeric(which(na_count >= (ncol(dat@y) - 1)))
    
    # Map back to original indices
    inds_to_remove <- inds1[remove_sub]
    
    # Final set
    inds_to_keep <- setdiff(inds1, inds_to_remove)
    
    coords_as_unique <- dat@siteCovs[inds_to_keep, ] %>% 
      ungroup() %>% 
      distinct(longitude, latitude) %>% 
      mutate(loc_ID = row_number())
    
    occ.covs <- dat@siteCovs %>% 
      bind_cols(covar_mtx) %>% 
      .[inds_to_keep, ] %>% 
      ungroup() %>% 
      left_join(coords_as_unique)
    
    # Joining the static occ covs to dat@siteCovs
    occ.covs.static <- dat@siteCovs %>% 
      bind_cols(covar_mtx) %>% 
      .[inds_to_keep, ] %>% 
      ungroup() %>% 
      left_join(coords_as_unique) %>%
      mutate(order=seq(1,n()))
    
    # Split occ.covs.static by year
    occ.covs.split <- split(occ.covs.static, occ.covs.static$year)
    
    # For each year, append the annual covs
    occ_covs_df2<-list()
    for(i in 1:length(names(occ.covs.split))){
      
      occ_covs_df<-occ.covs.split[[i]]
      year_i<-names(occ.covs.split)[i]
      
      site_pts_year <- vect(occ_covs_df, geom = c("longitude", "latitude"), 
                            crs = "+proj=longlat")
      
      rast_i<-rast(paste0("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/Raster_bricks/raster_brick_", year_i, ".tif"))
      
      covar_mtx2 <- extract(rast_i, site_pts_year) %>% select(-ID)
      
      occ_covs_df2[[i]]<-occ_covs_df%>%bind_cols(covar_mtx2)
    }
    
    # Now, combine the split df back together
    occ.covs <- do.call("rbind",occ_covs_df2)
    
    # Some NAs - filling with means and put back in starting order
    occ.covs <- occ.covs %>%
      mutate(across(everything(), ~ ifelse(is.na(.), mean(., na.rm = TRUE), .)))%>%
      arrange(order)
    
    # Scale covariates
    covars_toscale <- c(static_covars, temp_covars, annual_covars)
    covars_toscale <- covars_toscale[!grepl("_sq$", covars_toscale)]
    
    # Scale covariates
    scaling_factors <- data.frame(
      covar = covars_toscale,
      mean = colMeans(occ.covs[, covars_toscale]),
      sd = apply(occ.covs[, covars_toscale], 2, sd),
      type = "site")
    
    for (i in 1:length(covars_toscale)) {
      occ.covs[, scaling_factors$covar[i]] <- 
        (occ.covs[, scaling_factors$covar[i]] - scaling_factors$mean[i]) /
        scaling_factors$sd[i]
    }
    
    occ.covs$MCMT_sq <- occ.covs$MCMT^2
    occ.covs$MWMT_sq <- occ.covs$MWMT^2
  
    # Scale detection covars
    det.covs <- list(
      yday_scaled = obs_dat[inds_to_keep, , "yday_scaled"],
      canopy_height_scaled = obs_dat[inds_to_keep, 1, "canopy_height_scaled"],
      log_roaddist_scaled = obs_dat[inds_to_keep, 1, "log_roaddist_scaled"]
    )
    det.covs$yday_scaled_sq <- det.covs$yday_scaled^2
    
    spocc_dat <- list(
      y = dat@y[inds_to_keep, ],
      occ.covs = occ.covs,
      det.covs = det.covs,
      coords = as.matrix(coords_as_unique[, 1:2]),
      grid.index = occ.covs$loc_ID,
      species = species,
      scaling_factors = scaling_factors
    )
    
    spocc_dat$y[spocc_dat$y > 0] <- 1
    
    if (!file.exists("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/grid100.tif")) {
      # Make a 100km grid
      grid100 <- terra::aggregate(raster_brick[[1]], fact = 20, na.rm = T)
      terra::values(grid100)[!is.na(terra::values(grid100))] <- 1:sum(!is.na(terra::values(grid100)))
      terra::writeRaster(grid100, "/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/grid100.tif")
    } else {
      grid100 <- rast("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/grid100.tif")
    }
    adj <- numeric()
    num <- numeric(max(terra::values(grid100), na.rm = T))
    
    for (i in 1:max(terra::values(grid100), na.rm = T)) {
      cell_id <- which(terra::values(grid100) == i)
      
      neighbors <- as.numeric(adjacent(grid100, cell_id))
      neighbor_cell_IDs <- terra::values(grid100)[neighbors]
      neighbor_cell_IDs <- neighbor_cell_IDs[!is.na(neighbor_cell_IDs)]
      
      num[i] <- length(neighbor_cell_IDs)
      adj <- c(adj, neighbor_cell_IDs)
    }
    spocc_dat$continent_adj_info <- list(adj = adj, num = num)
    
    spocc_dat$occ.covs$spatcell <- extract(grid100, vect(spocc_dat$occ.covs[, c("longitude", "latitude")],
                                                         geom = c("longitude", "latitude"), crs = "+proj=longlat"))[,2]
    spocc_dat$grid100 <- grid100
    
    saveRDS(spocc_dat, data_outfile)
    
  } else {
    grid100 <- rast("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/grid100.tif")
    spocc_dat <- readRDS(data_outfile)
    spocc_dat$grid100 <- grid100
  }
  
  return(spocc_dat)
}
