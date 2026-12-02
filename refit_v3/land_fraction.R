#!/usr/bin/env Rscript
# =============================================================================
# land_fraction.R -- land fraction of each 5 km sub-cell (Roland 2026-12-02, spec rewrite of the iNat pixel sum; NO
# model change). The brick's land mask is elevation non-NA at 5 km; its source, elevation.tif, is 1 km
# (NA_Lambert_Azimuthal_Equal_Area). Land fraction = share of 1 km land pixels (elevation non-NA) inside each 5 km
# sub-cell: the 1 km non-NA indicator is projected (nearest neighbour) onto the 1 km lattice nested in the v3 5 km grid
# (EPSG:5070, origin -2925000 / 3260000) and averaged over each 5 x 5 block, so fractions come in steps of 1/25.
# Elevation exists over inland lakes and outside the US, so fractions below 1 mark coasts only (and DEM edges).
# Writes /share/rwkays/rwkays/refit_v3/land_fraction/ (refused if it exists): land_fraction_5km.tif and the coyote
# sub-cell summary (the coyote v3 pilot bundle's iNat sub-cells).
# =============================================================================
suppressPackageStartupMessages(library(terra))
OD <- "/share/rwkays/rwkays/refit_v3/land_fraction"; if (file.exists(OD)) stop("exists: ", OD); dir.create(OD)
e <- rast("/rsstu/users/j/jkpacifi/NSFiSDMs/context_dependence_everything/data/elevation.tif")
v3 <- rast("/share/rwkays/rwkays/covariates_v3/covariates_5km_epsg5070.tif")
if (!file.exists(sources(v3))) stop("v3 raster missing")
fine <- rast(ext(v3), resolution = 1000, crs = crs(v3))
landi <- project(!is.na(e), fine, method = "near")
landi[is.na(landi)] <- 0
lf <- aggregate(landi, fact = 5, fun = "mean"); names(lf) <- "land_fraction"
stopifnot(all.equal(as.vector(ext(lf)), as.vector(ext(v3))), all(res(lf) == res(v3)))
writeRaster(lf, file.path(OD, "land_fraction_5km.tif"))
b <- readRDS("/share/rwkays/rwkays/refit_v3/HPC_r2/coyote_v2u_v3_win5_c/input_data_coyote_v2u_v3_win5_c.RDS")
cid <- b$v3$inat_cell; stopifnot(length(cid) == dim(b$constants_list$xdat_inat)[1])
f <- values(lf)[cid, 1]
cl <- b$constants_list; g <- rep(seq_along(cl$inat_cell50_start), cl$inat_cell50_end - cl$inat_cell50_start + 1)
per50 <- tapply(f, g, sum); n50 <- tapply(f, g, length)
s <- c(subcells = length(f), lt_half = sum(f < 0.5), lt_1 = sum(f < 1), zero = sum(f == 0),
       cell50 = length(per50), cell50_any_partial = sum(tapply(f < 1, g, any)),
       cell50_area_lt_90pct_of_count = sum(per50 / n50 < 0.9))
print(s); print(quantile(f[f < 1], c(0, .25, .5, .75, 1)))
write.csv(data.frame(t(s)), file.path(OD, "coyote_subcell_land_fraction_summary.csv"), row.names = FALSE)
write.csv(data.frame(row = seq_along(f), cell = cid, cell50_index = g, land_fraction = f), file.path(OD, "coyote_subcell_land_fraction.csv"), row.names = FALSE)
