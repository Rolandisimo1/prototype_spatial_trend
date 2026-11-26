#!/usr/bin/env Rscript
# =============================================================================
# 00v3_prep_sim_inputs.R -- REFIT v3, follow-up 2 Part A (2026-11-26).
# Builds prepped_sim_inputs_v3.RDS from prepped_sim_inputs_with_array.RDS
# (read only, never overwritten) for Tier 1 and the camera-anchored grid.
# Roland's ruling (2026-11-26):
#   * KEEP the bobcat camera sites, cells, iNat sub-cells and effort, and the old
#     bobcat spatial fields and intercepts (link_occ_intercept, MWMT_effect,
#     MCMT_effect, tau, detection, theta, overdisp: real_post_means unchanged).
#   * REPLACE the occupancy covariates with the v3 static set from
#     covariates_5km_epsg5070.tif, built with the v3 Step 3 rules (clamp iNat to
#     the camera 1-99% range, one camera-site mean/SD for both streams, derived
#     columns from z-scores), via the same v3_design() the fleet prep uses.
#   * TRUE occ_beta from bobcat_v3_camera_glm_coefficients.csv (single-stream
#     camera GLM, per SD of a lower-48 pooled standardisation), converted to the
#     bundle's camera-site scale: main effect x (camera-site SD / pooled SD).
#     log_pop_sq and the two interactions are APPROXIMATE: scaled by the product
#     of the SD ratios of their parents, ignoring the cross terms that the
#     different centring introduces.
#   * Climate keeps entering through the old SVC fields, so the GLM's MWMT and
#     MCMT main effects are not used (recorded in the conversion table).
# Sub-cells: the old bundle's xdat_inat rows are rebuilt exactly as
# integration_helper.R::make_inat_xdat made them (soil_clay & NDVI-2008 mask,
# grid50 mode resample, NDVI_mean non-NA in every year, stable order by cell50)
# and checked row-for-row against the bundle (block sizes and the scaled MWMT
# values, in the old RASTER order) before any v3 value is attached, then put in
# cell50 order. Cameras on in_l48 = 0 are kept on land values (ocean stops);
# iNat sub-cells on in_l48 = 0 are kept and counted.
# Run with plotting_env (terra; no nimble). Env: SIM_BASE (dir holding the old
# inputs), GLM_CSV, OUT (refused if it exists).
# =============================================================================
suppressPackageStartupMessages({ library(terra); library(dplyr) })
BASE <- Sys.getenv("SIM_BASE", "."); OUT <- Sys.getenv("OUT", file.path(BASE, "prepped_sim_inputs_v3.RDS"))
GLM  <- Sys.getenv("GLM_CSV", "/home/rwkays/isdm/refit_v3/bobcat_v3_camera_glm_coefficients.csv")
if (file.exists(OUT)) stop("refusing to overwrite ", OUT)
source("/home/rwkays/isdm/v2_prep/v3_covariate_functions.R")   # v3_* functions (no nimble)
D <- "/rsstu/users/j/jkpacifi/NSFiSDMs"; PROJ <- file.path(D, "Arielle_iSDM_temporal/integrated_code/Temporal_trend_final")

inputs <- readRDS(file.path(BASE, "prepped_sim_inputs_with_array.RDS"))
cl <- inputs$constants_list
bun <- readRDS(file.path(PROJ, "HPC/bobcat/input_data_bobcat.RDS"))
stopifnot(nrow(bun$real_data$y) == cl$nsite, identical(bun$constants_list$inat_cell50_start, cl$inat_cell50_start))
occ <- bun$real_data$occ.covs
v3r <- v3_read_raster()

# ---- camera: v3 values at each real bobcat deployment (stops on in_l48 = 0) ----
camr <- v3_camera_raw(occ, v3r)
cat("camera deployments:", nrow(camr$raw), " distinct 5 km cells:", length(unique(camr$cell)), "\n")

# ---- iNat: rebuild the old sub-cell rows exactly, then attach v3 values ------
brick <- rast(file.path(D, "context_dependence_everything/data/covar_raster_brick.tif"))
grid50 <- rast(file.path(D, "Arielle_iSDM_temporal/data/grid50.tif"))
rb <- function(y) rast(file.path(D, sprintf("Arielle_iSDM_temporal/data/Raster_bricks/raster_brick_%d.tif", y)))
r08 <- resample(rb(2008), brick, method = "bilinear")
mk <- mask(brick[["soil_clay"]], r08[["NDVI_mean"]])           # the ORIGINAL bundle's land mask
g50 <- resample(grid50, brick, method = "mode")
active <- sort(unique(readRDS(file.path(PROJ, "cell_maps/cell_map_50_100_bobcat.RDS"))$cell50))   # the cell map 00_prep_sim_inputs.R checks against
stopifnot(length(active) == cl$ncell50)
gv <- values(g50)[, 1]; mv <- !is.na(values(mk)[, 1])
cand <- which(mv & !is.na(gv) & gv %in% active)
ndvi_ok <- rep(TRUE, length(cand))
for (y in 2008:2025) {
  ry <- mask(resample(rb(y), brick, method = "bilinear"), mk)[["NDVI_mean"]]
  ndvi_ok <- ndvi_ok & !is.na(values(ry)[cand, 1])
}
keep <- cand[ndvi_ok]; c50 <- gv[keep]                              # RASTER order, as the original helper left it
# 2026-11-26 finding (diag_subcell_order.R, job 2111328): the ORIGINAL bobcat helper (HPC/bobcat/integration_helper.R)
# sorted only its index table by cell50 and left the covariate array in raster order, so inat_cell50_start/end
# picked the wrong rows: only 1.9% of sub-cell rows fed their own cell50 (3.7% their own cell100). The old sim
# inputs inherit this. Step 1 proves the row set by matching the stored MWMT in RASTER order exactly; step 2
# puts the rows in cell50 order, which is what start/end assume, so every v3 value lands in its own cell50.
blk <- cl$inat_cell50_end - cl$inat_cell50_start + 1
stopifnot("rebuilt sub-cell count differs from the bundle" = length(keep) == nrow(cl$xdat_inat),
          "rebuilt per-cell50 block sizes differ from the bundle" = all(as.vector(table(factor(c50, levels = active))) == blk))
sf <- bun$real_data$scaling_factors; m <- sf[sf$covar == "MWMT", ]
mw <- values(mask(brick[["MWMT"]], mk))[keep, 1]
for (g in unique(c50[is.na(mw)])) { i <- which(c50 == g); mw[i][is.na(mw[i])] <- mean(mw[i], na.rm = TRUE) }  # old NA fill
mw[is.na(mw)] <- mean(mw, na.rm = TRUE)
dz <- abs((mw - m$mean) / m$sd - cl$MWMT_inat[, 1])
cat("row check (raster order) vs bundle MWMT_inat[,1]: max |diff|", signif(max(dz), 3), "\n")
stopifnot("rebuilt sub-cell rows do not match the bundle's MWMT_inat in raster order" = max(dz) < 1e-6)
own <- match(c50, active); blkid <- rep(seq_along(blk), blk)
cat("old inputs: share of sub-cell rows summed into their own cell50:", round(mean(own == blkid), 4), "\n")
ord <- order(c50); keep <- keep[ord]; c50 <- c50[ord]                 # cell50 order (stable), matching start/end
stopifnot(all(match(c50, active) == blkid))
cat("v3 inputs: sub-cell rows re-ordered by cell50; every row now feeds its own cell50\n")
xy <- xyFromCell(brick, keep); cid <- cellFromXY(v3r, xy)
stopifnot(!anyNA(cid), max(abs(xyFromCell(v3r, cid) - xy)) < 1e-6)
inat_raw <- as.data.frame(v3r[cid])
bad <- which(inat_raw$in_l48 != 1)
cat("iNat sub-cells:", length(keep), " on in_l48 = 0 (kept):", length(bad), "in", length(unique(c50[bad])), "cell50s\n")

# ---- v3 design (Step 3 rules), static in every year ----------------------------
des <- v3_design(camr$raw, inat_raw)
print(des$clamp, digits = 4)
X  <- as.matrix(des$cam[, V3_OCC]); XI <- as.matrix(des$inat[, V3_OCC])
cl3 <- cl
cl3$numOccCovars <- length(V3_OCC)
cl3$occ_covars <- X
cl3$xdat_inat <- array(rep(XI, cl$nyear), dim = c(nrow(XI), ncol(XI), cl$nyear), dimnames = list(NULL, V3_OCC, NULL))
cl3$MWMT <- des$cam$MWMT; cl3$MCMT <- des$cam$MCMT
cl3$MWMT_inat <- matrix(des$inat$MWMT, nrow(XI), cl$nyear); cl3$MCMT_inat <- matrix(des$inat$MCMT, nrow(XI), cl$nyear)
cl3$interaction_group <- rep(1, length(V3_OCC))

# ---- true occ_beta: GLM coefficients converted to the camera-site scale --------
g <- read.csv(GLM, stringsAsFactors = FALSE)
gmap <- c(log_pop = "log_pop", log_pop_sq = "log_pop_sq", ag = "ag", deciduous = "deciduous", evergreen = "evergreen",
          mixed = "mixed", rugged = "rugged", CWD = "CWD", log_dist_water = "log_dist_water", wetland = "wetland",
          pa_strict = "pa_strict", water_x_cwd = "log_dist_water:CWD", forest_x_mwmt = "forest_total:MWMT")
cs <- setNames(des$clamp$scale, des$clamp$covar)                       # camera-site SDs (transformed scale)
ps <- setNames(g$pooled_sd, g$term)
ratio <- function(v) cs[[v]] / ps[[v]]
conv <- data.frame(term = V3_OCC, glm_term = gmap[V3_OCC], glm_coef = g$coef[match(gmap[V3_OCC], g$term)],
                   camera_sd = NA_real_, pooled_sd = NA_real_, factor = NA_real_, approximate = FALSE)
for (k in seq_len(nrow(conv))) {
  v <- conv$term[k]
  if (v == "log_pop_sq")      { f <- ratio("log_pop")^2; conv$approximate[k] <- TRUE }
  else if (v == "water_x_cwd")  { f <- ratio("log_dist_water") * ratio("CWD"); conv$approximate[k] <- TRUE }
  else if (v == "forest_x_mwmt") { f <- ratio("forest_total") * ratio("MWMT"); conv$approximate[k] <- TRUE }
  else { f <- ratio(v); conv$camera_sd[k] <- cs[[v]]; conv$pooled_sd[k] <- ps[[v]] }
  conv$factor[k] <- f
}
conv$true_occ_beta <- conv$glm_coef * conv$factor
stopifnot(!anyNA(conv$true_occ_beta))
unused <- g[g$term %in% c("MWMT", "MCMT"), c("term", "coef")]
cat("\nTRUE occ_beta (camera-site scale):\n"); print(conv, digits = 4, row.names = FALSE)
cat("GLM main effects NOT used (climate stays in the kept SVC fields):\n"); print(unused, row.names = FALSE)
rp <- inputs$real_post_means; rp$occ_beta <- setNames(conv$true_occ_beta, V3_OCC)

out <- inputs
out$constants_list <- cl3
# guard: nothing else may be indexed by sub-cell row (it would stay in the old raster order)
nr <- nrow(cl$xdat_inat); replaced <- c("xdat_inat", "MWMT_inat", "MCMT_inat")
rowobj <- function(lst, pre) unlist(lapply(names(lst), function(n) { x <- lst[[n]]
  d <- if (is.null(dim(x))) length(x) else dim(x)[1]; if (is.numeric(x) && d == nr) paste0(pre, n) }))
hits <- setdiff(c(rowobj(cl, ""), rowobj(inputs[setdiff(names(inputs), "constants_list")], "inputs$")), replaced)
cat("objects with", nr, "rows besides the replaced three:", if (length(hits)) paste(hits, collapse = ", ") else "none", "\n")
if (length(hits)) stop("sub-cell-row objects not re-ordered: ", paste(hits, collapse = ", "))
# Part B: the 50 km cell of each camera deployment (realized 'camera cells' for the laptop calibration)
cpts <- project(vect(as.data.frame(occ[, c("longitude", "latitude")]), geom = c("longitude", "latitude"), crs = "EPSG:4326"), crs(grid50))
out$cam_cell50 <- terra::extract(grid50, cpts)[, 2]
if (!is.null(out$base_inits$occ_beta)) out$base_inits$occ_beta <- rep(0, length(V3_OCC))   # inits sized to the v3 design
out$real_post_means <- rp
out$v3 <- list(conversion = conv, glm_unused = unused, clamp = des$clamp, pop_center = des$pop_center,
               scales = des$scales, cam_cell = camr$cell, inat_cell = cid, subcell_order = "cell50 (fixed; old inputs were raster order, 1.9% own-cell)", inat_in_l48 = inat_raw$in_l48,
               built = format(Sys.time()), source = "prepped_sim_inputs_with_array.RDS + covariates_5km_epsg5070.tif")
# real_post_means keeps the OLD spatial fields and intercepts by construction (only occ_beta replaced)
saveRDS(out, OUT); cat("wrote", OUT, "\n")
write.csv(conv, sub("\\.RDS$", "_occ_beta_conversion.csv", OUT), row.names = FALSE)
