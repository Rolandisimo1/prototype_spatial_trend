#!/usr/bin/env Rscript
# =============================================================================
# build_inputs_l48.R -- per-species simulation inputs for the lower 48 (stream_sims).
# Writes inputs/<sp>_l48.rds (local; gitignored) with:
#   cells  : one row per range cell50: cell50, cell100, col, row, x, y, l2code, z-scored covariates, log_pop
#   adj    : queen adjacency among range cells (list of neighbour indices, 1..I)
#   cam    : camera site-years (cell index, year index, nights, public flag); deployments at the same site in the
#            same year are pooled (nights summed, capped at 365), so one RN abundance per site-year
#   inat_E : I x T matrix of total mammal records (effort) per cell-year; inat_obs : the species' real records
# Covariates: v3 5 km bands transformed as in v3_covariate_functions.R (log1p pop, log1p elev_sd, CWD/100,
# log(dist+0.3)), averaged to 50 km over land 5 km cells, then z-scored with the pooled mean/SD of the v3 bobcat
# camera GLM so its coefficients apply. MWMT/MCMT are z-scored the same way.
# Usage: Rscript R/build_inputs_l48.R [species ...]
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(terra) })
HOME <- "/Users/rwkays/claude_code"; DA <- file.path(HOME, "data_integration_arielle")
SS <- file.path(DA, "stream_sims_wt/stream_sims"); FP <- file.path(SS, "footprints/l48")
# 2026-12-03 footprint scenarios: CAM_FILE (default l48_cam_site_years.csv = "all WI data incl. embargoed") and IN_DIR
# (default inputs). The "public + released by end 2026" scenario: CAM_FILE=l48_cam_site_years_v4.csv IN_DIR=inputs_v4.
CAM_FILE <- Sys.getenv("CAM_FILE", "l48_cam_site_years.csv"); IN_DIR <- Sys.getenv("IN_DIR", "inputs")
dir.create(file.path(SS, IN_DIR), showWarnings = FALSE)
YRS <- 2016:2025; X0 <- -2925000; Y0 <- 3260000; RES <- 50000
spp <- commandArgs(TRUE); if (!length(spp)) spp <- c("coyote", "white-tailed_deer", "eastern_gray_squirrel", "bobcat", "fisher")

## 50 km covariates (all L48 cells, once)
r <- rast(file.path(DA, "covariates_v3/covariates_5km_epsg5070.tif"))
stopifnot(xmin(r) == X0, ymax(r) == Y0, res(r)[1] == 5000)
land <- r[["in_l48"]] > 0
tr <- rast(list(log_pop = log1p(r[["pop_density"]]), ag = r[["ag"]], deciduous = r[["deciduous"]], evergreen = r[["evergreen"]],
        mixed = r[["mixed"]], rugged = log1p(r[["elev_sd"]]), CWD = r[["CWD_mm"]] / 100,
        log_dist_water = log(r[["dist_water_km"]] + 0.3), wetland = r[["wetland"]], pa_strict = r[["pa_strict"]],
        MWMT = r[["MWMT"]], MCMT = r[["MCMT"]], forest_total = r[["forest_total"]]))
names(tr) <- c("log_pop", "ag", "deciduous", "evergreen", "mixed", "rugged", "CWD", "log_dist_water", "wetland",
               "pa_strict", "MWMT", "MCMT", "forest_total")
tr <- mask(tr, land, maskvalues = c(0, NA))
a50 <- aggregate(tr, fact = 10, fun = "mean", na.rm = TRUE)
xy <- xyFromCell(a50, seq_len(ncell(a50)))
cov50 <- data.table(col = colFromCell(a50, seq_len(ncell(a50))) - 1L, row = rowFromCell(a50, seq_len(ncell(a50))) - 1L,
                    as.data.frame(a50, na.rm = FALSE))
glm <- fread(file.path(DA, "covariates_v3/bobcat_v3_camera_glm_coefficients.csv"))
zs <- glm[!is.na(pooled_mean), .(term, pooled_mean, pooled_sd)]
for (k in seq_len(nrow(zs))) { v <- zs$term[k]; set(cov50, j = paste0("z_", v), value = (cov50[[v]] - zs$pooled_mean[k]) / zs$pooled_sd[k]) }

ig <- fread(file.path(FP, "inat_grids/fleet34_inat_grid_union_fisherbuild_20261005.csv"))
grid <- unique(ig[, .(cell50, cell100, x50, y50)])
grid[, `:=`(col = round((x50 - X0) / RES - 0.5), row = round((Y0 - y50) / RES - 0.5))]
units <- fread(file.path(FP, "l48_cell50_units.csv"))[, .(cell50, l2code, l2name)]
cam_all <- fread(file.path(FP, CAM_FILE))

for (sp in spp) {
  u <- fread(file.path(FP, "union_cells", paste0(sp, "_union_cells.csv")))
  cells <- merge(grid[cell50 %in% u$cell50[u$in_union]], units, by = "cell50")
  cells <- merge(cells, cov50, by = c("col", "row"), all.x = TRUE)
  zc <- c(grep("^z_", names(cells), value = TRUE), names(tr))   # z-scores AND the raw transformed covariates
  nna <- cells[, sum(!complete.cases(.SD)), .SDcols = zc]
  if (nna) {                                     # coastal cells with no land 5 km cell centre: fill with the range mean
    cat(sp, ": filling", nna, "cells with missing covariates by the range mean\n")
    for (v in zc) set(cells, which(is.na(cells[[v]])), v, mean(cells[[v]], na.rm = TRUE))
  }
  setorder(cells, cell50); cells[, i := .I]
  key <- paste(cells$col, cells$row)
  adj <- lapply(seq_len(nrow(cells)), function(k) {
    nb <- paste(cells$col[k] + c(-1, 0, 1, -1, 1, -1, 0, 1), cells$row[k] + c(-1, -1, -1, 0, 0, 1, 1, 1))
    m <- match(nb, key); sort(m[!is.na(m)])
  })
  cam <- cam_all[cell50 %in% cells$cell50 & year %in% YRS]
  cam <- cam[, .(nights = pmin(sum(nights), 365), public = all(public)), by = .(site, year, cell50)]
  cam[, `:=`(i = cells$i[match(cell50, cells$cell50)], t = year - min(YRS) + 1L)]
  E <- matrix(0, nrow(cells), length(YRS)); O <- E
  g <- ig[cell50 %in% cells$cell50 & Year %in% YRS]
  E[cbind(match(g$cell50, cells$cell50), g$Year - min(YRS) + 1L)] <- g$effort
  O[cbind(match(g$cell50, cells$cell50), g$Year - min(YRS) + 1L)] <- fifelse(is.na(g[[sp]]), 0, g[[sp]])
  E[is.na(E)] <- 0; O[is.na(O)] <- 0
  out <- list(species = sp, region = "L48", years = YRS, cells = cells, adj = adj, cam = cam, inat_E = E, inat_obs = O,
              glm = glm, built = format(Sys.time()))
  out$cam_file <- CAM_FILE; fo <- file.path(SS, IN_DIR, paste0(sp, "_l48.rds")); if (IN_DIR != "inputs" && file.exists(fo)) stop("exists: ", fo)
  saveRDS(out, fo)
  cat(sprintf("%s: I=%d cells, %d islands-free? %s, cam site-years %d (public %d), iNat records %d, effort %d\n", sp,
              nrow(cells), 0, all(lengths(adj) > 0), nrow(cam), sum(cam$public), sum(O), sum(E)))
}
