#!/usr/bin/env Rscript
# =============================================================================
# s1_footprint_l48.R -- Stage 1 footprints for the lower 48 (stream_sims, Tier A/B/C project)
# Runs on the laptop. Reads (never writes) the source files below; writes only to footprints/l48/.
#   grid50     : fleet grid50 (EPSG:5070, 50 km, top-left -2925000, 3260000) as carried in the fleet34 iNat grid
#   ranges     : fleet34 union masks (<sp>_union_cells.csv, in_union)
#   cameras    : fleet camera deployments (raw_cam_data/combined_deployments_all.csv, 2025-08-23 build)
#                + WI deployments (dog_global_CT/wi_deployments_reconstructed.csv.gz), embargoed ones INCLUDED (Roland
#                  2026-11-28: same rule in both regions; column `public` marks the public-only sensitivity footprint), and
#                  from projects that are not already in the fleet file
#   iNat       : fleet34 iNat grid (records per species and total mammal records = effort, per cell50-year)
#   Snapshot   : Snapshot USA sites per year (2019-2024 file + "Snapshot USA 2025" in the WI export)
# Window for the 10-yr series: 2016-2025.
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(sf) })
HOME <- "/Users/rwkays/claude_code"
SS   <- file.path(HOME, "data_integration_arielle/stream_sims_wt/stream_sims")
OUT  <- file.path(SS, "footprints/l48"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
YRS  <- 2016:2025
SPP  <- c("coyote", "white-tailed_deer", "eastern_gray_squirrel", "bobcat", "fisher")
X0 <- -2925000; Y0 <- 3260000; RES <- 50000

ig <- fread(file.path(OUT, "inat_grids/fleet34_inat_grid_union_fisherbuild_20261005.csv"))
grid <- unique(ig[, .(cell50, cell100, x50, y50)])
grid[, `:=`(col = round((x50 - X0) / RES - 0.5), row = round((Y0 - y50) / RES - 0.5))]
stopifnot(!anyDuplicated(grid$cell50), !anyDuplicated(grid[, .(col, row)]))
cat("grid50 cells (fleet L48):", nrow(grid), "\n")

to_cell <- function(lon, lat) {
  ok <- is.finite(lon) & is.finite(lat)
  p <- st_coordinates(st_transform(st_as_sf(data.frame(lon = lon[ok], lat = lat[ok]), coords = c("lon", "lat"), crs = 4326), 5070))
  col <- floor((p[, 1] - X0) / RES); row <- floor((Y0 - p[, 2]) / RES)
  out <- rep(NA_integer_, length(lon))
  out[ok] <- grid$cell50[match(paste(col, row), paste(grid$col, grid$row))]
  out
}

## ranges
rng <- rbindlist(lapply(SPP, function(s) {
  u <- fread(file.path(OUT, "union_cells", paste0(s, "_union_cells.csv")))
  data.table(species = s, cell50 = u$cell50[u$in_union])
}))
stopifnot(all(rng$cell50 %in% grid$cell50))

## cameras: fleet
fd <- fread(file.path(HOME, "data_integration_arielle/raw_cam_data/combined_deployments_all.csv"))
fd[, cell50 := to_cell(longitude, latitude)]
fd[, src := "fleet"]
fleet_proj <- unique(sub("^NS_", "", as.character(fd$project_id)))   # fleet carries some WI projects as NS_<wi id>

## cameras: open WI, lower 48, not in the fleet
wi <- fread(cmd = paste("gzcat", shQuote(file.path(HOME, "dog_global_CT/wi_deployments_reconstructed.csv.gz"))))
emb <- fread(file.path(HOME, "dog_global_CT/embargoed_deployments.csv"), select = c("project_id", "deployment_id", "deployment_name"))
wi[, year := as.integer(substr(fifelse(nzchar(sensor_start), sensor_start, first_img), 1, 4))]
bad <- c("flag_coord", "flag_window_invalid", "flag_window_zero", "flag_window_gt2yr", "flag_future_date", "flag_no_images")
wi[, any_flag := Reduce(`|`, lapply(bad, function(b) as.logical(get(b))))]
wi[, cell50 := to_cell(longitude, latitude)]
wi_l48 <- wi[!is.na(cell50)]
n_l48_all <- nrow(wi_l48)
wi_l48[, embargoed := paste(project_id, deployment_name) %in% paste(emb$project_id, emb$deployment_name) |
                       paste(project_id, deployment_id) %in% paste(emb$project_id, emb$deployment_id)]
wi_l48[, in_fleet_project := as.character(project_id) %in% fleet_proj |
                              grepl("^Snapshot USA 20(19|2[0-4])$", project_name)]
wi_open <- wi_l48[!in_fleet_project & !any_flag]
cat(sprintf("WI deployments in L48 grid: %d; in fleet project %d; flagged %d; kept %d, of which embargoed %d\n",
            n_l48_all, sum(wi_l48$in_fleet_project), sum(wi_l48$any_flag), nrow(wi_open), sum(wi_open$embargoed)))

cam <- rbind(
  fd[!is.na(cell50), .(src, public = TRUE, project = as.character(project_id), site = paste(project_id, site_name), year, nights = as.numeric(survey_nights), cell50)],
  wi_open[, .(src = "wi_open", public = !embargoed, project = as.character(project_id), site = paste(project_id, location_id), year, nights = as.numeric(sensor_days), cell50)])
cam <- cam[year %in% YRS & is.finite(nights) & nights > 0]
cam_cy <- cam[, .(deployments = .N, sites = uniqueN(site), nights = sum(nights)), by = .(src, public, year, cell50)]
fwrite(cam_cy, file.path(OUT, "l48_cam_by_cell_year.csv"))
fwrite(cam, file.path(OUT, "l48_cam_site_years.csv"))   # one row per deployment (site, year, nights, cell50, public); local only
cam_y <- cam[, .(deployments = .N, sites = uniqueN(site), nights = sum(nights), cells = uniqueN(cell50)), by = .(src, year)][order(src, year)]
cam_yall <- cam[, .(src = "fleet+wi_open", deployments = .N, sites = uniqueN(site), nights = sum(nights), cells = uniqueN(cell50)), by = year][order(year)]
cam_ypub <- cam[(public), .(src = "fleet+wi_open_public", deployments = .N, sites = uniqueN(site), nights = sum(nights), cells = uniqueN(cell50)), by = year][order(year)]
fwrite(rbind(cam_y, cam_yall, cam_ypub), file.path(OUT, "l48_cam_by_year.csv"))

## per-species camera footprint (cells in range with >=1 camera, per year)
sp_cam <- rbindlist(lapply(SPP, function(s) {
  r <- rng[species == s, cell50]
  cam[cell50 %in% r, .(species = s, cam_cells = uniqueN(cell50), sites = uniqueN(site), nights = sum(nights)), by = year]
}))

## iNat
ig10 <- ig[Year %in% YRS]
inat_eff <- ig10[, .(year = Year, cell50, effort)]
fwrite(inat_eff, file.path(OUT, "l48_inat_effort_cell_year.csv"))
sp_inat <- rbindlist(lapply(SPP, function(s) {
  r <- rng[species == s, cell50]
  ig10[cell50 %in% r, .(species = s, inat_records = sum(get(s), na.rm = TRUE), inat_cells_with_record = sum(get(s) > 0, na.rm = TRUE),
                        effort_in_range = sum(effort, na.rm = TRUE), cells_with_effort = sum(effort > 0, na.rm = TRUE)), by = .(year = Year)]
}))
sp_fp <- merge(sp_inat, sp_cam, by = c("species", "year"), all = TRUE)
sp_fp <- merge(sp_fp, rng[, .(range_cells = .N), by = species], by = "species")
fwrite(sp_fp[order(species, year)], file.path(OUT, "l48_species_footprint_by_year.csv"))

## Snapshot USA sites per year: WI export projects "Snapshot USA <yr>" (the 2019-24 csv actually stops at 2023;
## it is used only as a cross-check)
snap <- wi_l48[grepl("^Snapshot USA 20[0-9][0-9]$", project_name) & !any_flag]
snap[, syear := as.integer(sub("Snapshot USA ", "", project_name))]
ss_y <- snap[syear %in% 2019:2025, .(sites = uniqueN(location_id), deployments = .N, cells = uniqueN(cell50)), by = .(year = syear)][order(year)]
ss <- fread(file.path(HOME, "data_in/SNAPSHOT USA 2019-2023 Data/2019-24ssusa_alldeployments.csv"))
ss[, latitude := as.numeric(latitude)]; ss[, cell50 := to_cell(longitude, latitude)]
ss_chk <- ss[!is.na(cell50) & year <= 2023, .(sites_csv = uniqueN(paste(project_id, placename))), by = year]
ss_y <- merge(ss_y, ss_chk, by = "year", all.x = TRUE)
# WI holds only part of 2019-2020 (1,024 / 1,172 sites vs 1,464 / 1,441 in the data release), so the anchor uses
# the release csv for 2019-2023 and WI for 2024-2025.
ss_y[, sites_anchor := fifelse(is.na(sites_csv), sites, sites_csv)]
fwrite(ss_y, file.path(OUT, "l48_snapshot_sites_by_year.csv"))
cat("\nSnapshot USA sites/yr:\n"); print(ss_y)
cat(sprintf("Snapshot USA mean annual sites %d-%d (anchor): %.0f; WI-only cells/yr %.0f\n", min(ss_y$year), max(ss_y$year), mean(ss_y$sites_anchor), mean(ss_y$cells)))

cat("\ncameras by year (all):\n"); print(cam_yall); cat("\ncameras by year (public only):\n"); print(cam_ypub)
cat("\nspecies footprint, 10-yr means (2016-2025):\n")
print(sp_fp[, .(range_cells = range_cells[1], cam_cells_yr = round(mean(cam_cells, na.rm = TRUE)), cam_sites_yr = round(mean(sites, na.rm = TRUE)),
                inat_records_yr = round(mean(inat_records)), inat_cells_yr = round(mean(inat_cells_with_record)),
                effort_yr = round(mean(effort_in_range))), by = species])
cat("\nall-mammal iNat records (effort) by year, L48:\n"); print(ig10[, .(effort = sum(effort, na.rm = TRUE), cells = sum(effort > 0, na.rm = TRUE)), by = Year])
