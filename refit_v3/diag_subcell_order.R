# Test: are the old bobcat sim-input xdat rows in RASTER order (original helper, unsorted) rather than sorted by cell50?
suppressPackageStartupMessages({ library(terra) })
D <- "/rsstu/users/j/jkpacifi/NSFiSDMs"; PROJ <- file.path(D, "Arielle_iSDM_temporal/integrated_code/Temporal_trend_final")
inputs <- readRDS(file.path(PROJ, "prototype_spatial_trend/prepped_sim_inputs_with_array.RDS"))
cl <- inputs$constants_list
bun <- readRDS(file.path(PROJ, "HPC/bobcat/input_data_bobcat.RDS"))
cat("sim inputs MWMT_inat identical to bobcat bundle MWMT_inat:", identical(cl$MWMT_inat, bun$constants_list$MWMT_inat), "\n")
brick <- rast(file.path(D, "context_dependence_everything/data/covar_raster_brick.tif"))
grid50 <- rast(file.path(D, "Arielle_iSDM_temporal/data/grid50.tif"))
rb <- function(y) rast(file.path(D, sprintf("Arielle_iSDM_temporal/data/Raster_bricks/raster_brick_%d.tif", y)))
r08 <- resample(rb(2008), brick, method = "bilinear")
mk <- mask(brick[["soil_clay"]], r08[["NDVI_mean"]])
g50 <- resample(grid50, brick, method = "mode")
active <- sort(unique(readRDS(file.path(PROJ, "cell_maps/cell_map_50_100_bobcat.RDS"))$cell50))
gv <- values(g50)[, 1]; mv <- !is.na(values(mk)[, 1])
cand <- which(mv & !is.na(gv) & gv %in% active)
ok <- rep(TRUE, length(cand))
for (y in 2008:2025) ok <- ok & !is.na(values(mask(resample(rb(y), brick, method = "bilinear"), mk)[["NDVI_mean"]])[cand, 1])
keep <- cand[ok]; c50 <- gv[keep]
sf <- bun$real_data$scaling_factors; m <- sf[sf$covar == "MWMT", ]
mw <- values(mask(brick[["MWMT"]], mk))[keep, 1]
cat("rows", length(keep), " MWMT NA before fill", sum(is.na(mw)), "\n")
for (g in unique(c50[is.na(mw)])) { i <- which(c50 == g); mw[i][is.na(mw[i])] <- mean(mw[i], na.rm = TRUE) }
mw[is.na(mw)] <- mean(mw, na.rm = TRUE)
z <- (mw - m$mean) / m$sd
ref <- cl$MWMT_inat[, 1]
d_raster <- abs(z - ref); d_sorted <- abs(z[order(c50)] - ref)
q <- function(d) sprintf("median %.3g  99%% %.3g  max %.3g  exact(<1e-6) %.4f", median(d), quantile(d, .99), max(d), mean(d < 1e-6))
cat("RASTER order vs stored:", q(d_raster), "\nSORTED order vs stored:", q(d_sorted), "\n")
# how scrambled is the old mapping: share of rows whose block (by start/end) is the row's own cell50
blk <- rep(seq_along(cl$inat_cell50_start), cl$inat_cell50_end - cl$inat_cell50_start + 1)
own <- match(c50, active)            # raster-order row -> its true model cell50
cat("old bundle: share of sub-cell rows summed into their OWN cell50:", round(mean(own == blk), 4), "\n")
cat("rows whose true cell50 lies in the same cell100 as the block they feed:",
    { cm <- readRDS(file.path(PROJ, "cell_maps/cell_map_50_100_bobcat.RDS")); c100 <- cm$cell100[match(active, cm$cell50)]; round(mean(c100[own] == c100[blk]), 4) }, "\n")
