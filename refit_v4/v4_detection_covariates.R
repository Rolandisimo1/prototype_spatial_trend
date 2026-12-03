#!/usr/bin/env Rscript
# =============================================================================
# v4_detection_covariates.R -- camera detection covariates for the v4 dataset (Roland 2026-12-03; replaces the Hazel
# re-extraction of 01_Prep_UMFs.R). Input raw_cam_data_v4/detection_covariates_v4.csv (Roland): canopy_m = ETH 2020
# 10 m canopy height, mean within 50 m; log_roaddist = log(distance in m to nearest GRIP4 road, capped at 20 km).
# Joined to combined_deployments_v4.csv on project_id + deployment_id + coordinates (the pair alone repeats for 109
# keys; with coordinates the join is 1:1).
# Missing canopy (75): median of the deployment's 5 km cell (v3 grid, EPSG:5070, origin -2925000 / 3260000), else the
# overall median. Both covariates standardised over all v4 deployments (as 01_Prep_UMFs.R did over its deployments).
# Writes raw_cam_data_v4/detection_covariates_v4_std.csv and _std_scaling.csv (refused if they exist).
# =============================================================================
suppressMessages(library(data.table))
D <- "/Users/rwkays/claude_code/data_integration_arielle/raw_cam_data_v4"
# 2026-12-03 v2 (Roland): canopy = canopy_glad2019_m (GLAD 2019 forest height, Potapov et al. 2021, GEDI_NAM_v27, pixel
# value at the camera -- the product and method of 01_Prep_UMFs.R), NOT canopy_m (ETH). v1 output (ETH) is superseded.
CANOPY <- Sys.getenv("CANOPY", "canopy_glad2019_m"); TAG <- Sys.getenv("TAG", "std_v2")
OUT <- file.path(D, paste0("detection_covariates_v4_", TAG, ".csv")); OSC <- file.path(D, paste0("detection_covariates_v4_", TAG, "_scaling.csv"))
if (file.exists(OUT) || file.exists(OSC)) stop("exists, refusing to overwrite")
cv <- fread(file.path(D, "detection_covariates_v4.csv"), colClasses = list(character = c("project_id", "deployment_id")))
cv[, canopy_eth_m := canopy_m]; cv[, canopy_m := get(CANOPY)]; cat("canopy column:", CANOPY, "\n")
dp <- fread(file.path(D, "combined_deployments_v4.csv"), colClasses = list(character = c("project_id", "deployment_id")))
gc <- fread(file.path(D, "covariates_v4_deployments.csv"), select = c("project_id", "deployment_id", "latitude", "longitude", "x_5070", "y_5070"),
            colClasses = list(character = c("project_id", "deployment_id")))
k <- function(x) paste(x$project_id, x$deployment_id, sprintf("%.6f", x$latitude), sprintf("%.6f", x$longitude))
stopifnot(nrow(cv) == nrow(dp), identical(k(cv), k(dp)))
# covariates_v4_deployments.csv also holds the 127 deployments dropped outside the lower 48: match by key, not row
gc[, key := k(gc)]; gc <- unique(gc, by = "key"); m <- match(k(cv), gc$key); stopifnot(!anyNA(m))
cv[, cell5 := paste(floor((gc$x_5070[m] + 2925000) / 5000), floor((3260000 - gc$y_5070[m]) / 5000))]
cv[, canopy_imputed := ifelse(is.na(canopy_m), "", NA_character_)]
na0 <- cv[is.na(canopy_m), .N]
cm <- cv[!is.na(canopy_m), .(cell_med = median(canopy_m)), by = cell5]
cv <- merge(cv[, row := .I], cm, by = "cell5", all.x = TRUE)[order(row)]
overall <- median(cv$canopy_m, na.rm = TRUE)
cv[is.na(canopy_m) & !is.na(cell_med), `:=`(canopy_imputed = "cell median", canopy_m = cell_med)]
cv[is.na(canopy_m), `:=`(canopy_imputed = "overall median", canopy_m = overall)]
cv[is.na(canopy_imputed), canopy_imputed := "observed"]
stopifnot(!anyNA(cv$canopy_m), !anyNA(cv$log_roaddist))
sc <- data.table(covariate = c("canopy_m", "log_roaddist"), mean = c(mean(cv$canopy_m), mean(cv$log_roaddist)),
                 sd = c(sd(cv$canopy_m), sd(cv$log_roaddist)), n = nrow(cv))
cv[, canopy_height_scaled := (canopy_m - sc$mean[1]) / sc$sd[1]]
cv[, log_roaddist_scaled := (log_roaddist - sc$mean[2]) / sc$sd[2]]
cat("canopy missing:", na0, "; imputed by cell median:", cv[canopy_imputed == "cell median", .N],
    "; by overall median (", round(overall, 2), "m):", cv[canopy_imputed == "overall median", .N], "\n")
cat("road at the 20 km cap:", cv[road_m >= 20000, .N], "\n"); print(sc)
fwrite(cv[, .(project_id, deployment_id, latitude, longitude, source, canopy_m, canopy_source = CANOPY, canopy_imputed, road_m, log_roaddist,
              canopy_height_scaled, log_roaddist_scaled)], OUT)
fwrite(sc, OSC)
