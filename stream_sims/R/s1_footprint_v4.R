#!/usr/bin/env Rscript
# =============================================================================
# s1_footprint_v4.R -- camera footprints switched to public data + data released by 31 Dec 2026 (Roland 2026-12-03).
#   Lower 48: the v4 deployments (raw_cam_data_v4/combined_deployments_v4.csv; embargo, bait, targeted-feature,
#     >2-yr-window and outside-L48 filters already applied). Site = project + site_name; nights = survey_nights;
#     year = the deployment's year column; cell50 on the fleet grid (EPSG:5070, origin -2925000 / 3260000).
#     Compared with the old footprint footprints/l48/l48_cam_site_years.csv (fleet + open WI, embargoed included).
#   Atlantic Forest: WI deployments in the kept 50 km AF grid cells (footprints/af/af_grid50.gpkg), same exclusion
#     flags and mid-window year as footprints/af/scripts/s2_cam_deps.R. Embargoed = on embargoed_deployments.csv with an
#     end date after 2026-12-31 or no end date; matched on project_id + deployment_name, then on project_id + the name
#     with punctuation removed and leading zeros stripped from each digit run. Old = all; new = not embargoed.
# Writes (refused if they exist): footprints/l48/l48_cam_site_years_v4.csv, footprints/l48/l48_cam_by_year_v4.csv,
#   footprints/af/af_cam_by_cell_year_v4.csv, footprints/af/af_cam_by_year_v4.csv, design/footprint_v4_volume_by_year.csv
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(sf) }); sf_use_s2(FALSE)
HOME <- "/Users/rwkays/claude_code"; SS <- file.path(HOME, "data_integration_arielle/stream_sims_wt/stream_sims")
FL <- file.path(SS, "footprints/l48"); FA <- file.path(SS, "footprints/af"); YRS <- 2016:2025
outs <- c(file.path(FL, c("l48_cam_site_years_v4.csv", "l48_cam_by_year_v4.csv")), file.path(FA, c("af_cam_by_cell_year_v4.csv", "af_cam_by_year_v4.csv")),
          file.path(SS, "design/footprint_v4_volume_by_year.csv"))
if (any(file.exists(outs))) stop("exists, refusing to overwrite: ", paste(outs[file.exists(outs)], collapse = " "))
X0 <- -2925000; Y0 <- 3260000; RES <- 50000

## ---- lower 48
ig <- fread(file.path(FL, "inat_grids/fleet34_inat_grid_union_fisherbuild_20261005.csv"))
grid <- unique(ig[, .(cell50, x50, y50)]); grid[, `:=`(col = round((x50 - X0) / RES - 0.5), row = round((Y0 - y50) / RES - 0.5))]
v4 <- fread(file.path(HOME, "data_integration_arielle/raw_cam_data_v4/combined_deployments_v4.csv"), colClasses = list(character = c("project_id", "deployment_id", "site_name")))
bad <- v4[access %in% c("embargoed_after_2026", "embargo_undated") & !grepl("Snapshot USA 2025", access_note)]
if (nrow(bad)) stop(nrow(bad), " embargoed v4 rows not marked Snapshot USA 2025")
p <- st_coordinates(st_transform(st_as_sf(v4, coords = c("longitude", "latitude"), crs = 4326), 5070))
v4[, cell50 := grid$cell50[match(paste(floor((p[, 1] - X0) / RES), floor((Y0 - p[, 2]) / RES)), paste(grid$col, grid$row))]]
cat("v4 deployments:", nrow(v4), "; on the fleet L48 grid:", v4[!is.na(cell50), .N], "\n")
new <- v4[!is.na(cell50), .(src = source, public = TRUE, project = project_id, site = paste(project_id, site_name), year = as.integer(year),
                             nights = as.numeric(survey_nights), cell50)][year %in% YRS & is.finite(nights) & nights > 0]
old <- fread(file.path(FL, "l48_cam_site_years.csv"))[year %in% YRS]
fwrite(new, outs[1])
yl <- function(x, lab) x[, .(region = "L48", footprint = lab, deployments = .N, sites = uniqueN(site), nights = round(sum(nights)), cells = uniqueN(cell50)), by = year]
L <- rbind(yl(old, "old: fleet + open WI incl. embargoed"), yl(old[(public)], "old: public only"), yl(new, "v4"))
fwrite(L, outs[2])

## ---- Atlantic Forest
D <- file.path(HOME, "dog_global_CT")
dep <- fread(cmd = paste("gzcat", file.path(D, "wi_deployments_reconstructed.csv.gz")), colClasses = list(character = c("country_code", "deployment_id", "project_id", "deployment_name")))
ok <- is.finite(dep$latitude) & is.finite(dep$longitude) & abs(dep$latitude) <= 90 & abs(dep$longitude) <= 180
dep <- dep[ok & latitude < 0 & longitude > -70 & longitude < -30]
g <- st_read(file.path(FA, "af_grid50.gpkg"), quiet = TRUE)
pp <- st_transform(st_as_sf(dep, coords = c("longitude", "latitude"), crs = 4326), st_crs(g))
dep[, cell_id := vapply(st_intersects(pp, g), function(i) if (length(i)) g$cell_id[i[1]] else NA_integer_, 1L)]
af <- dep[!is.na(cell_id)]
for (f in c("flag_coord", "flag_window_invalid", "flag_window_zero", "flag_window_gt2yr", "flag_future_date")) af <- af[!as.logical(get(f))]
s0 <- as.POSIXct(af$sensor_start, tz = "UTC"); s1 <- as.POSIXct(af$sensor_end, tz = "UTC")
af[, year := as.integer(format(s0 + (s1 - s0) / 2, "%Y"))]
em <- fread(file.path(D, "embargoed_deployments.csv"), colClasses = "character")
em[, end := as.Date(substr(embargo_end_date, 1, 10), format = "%d/%m/%Y")]
em_late <- em[is.na(end) | end > as.Date("2026-12-31")]
norm <- function(z) gsub("(^|[^0-9])0+([0-9])", "\\1\\2", gsub("[[:punct:][:space:]]", "", tolower(z)))
k_ex <- paste(em_late$project_id, em_late$deployment_name); k_nm <- paste(em_late$project_id, norm(em_late$deployment_name))
af[, emb_how := fifelse(paste(project_id, deployment_name) %in% k_ex, "exact",
                fifelse(paste(project_id, norm(deployment_name)) %in% k_nm, "normalised", "none"))]
# released by end 2026 (on the list but end date <= 2026-12-31) -- reported, kept
em_rel <- em[!is.na(end) & end <= as.Date("2026-12-31")]
af[, released_2026 := emb_how == "none" & (paste(project_id, deployment_name) %in% paste(em_rel$project_id, em_rel$deployment_name) |
                                           paste(project_id, norm(deployment_name)) %in% paste(em_rel$project_id, norm(em_rel$deployment_name)))]
cat("AF deployments in kept grid, valid:", nrow(af), "; embargoed past 2026 or undated: exact", af[emb_how == "exact", .N],
    ", normalised only", af[emb_how == "normalised", .N], "; released by end 2026 (kept):", af[(released_2026), .N], "\n")
af[, keep_v4 := emb_how == "none"]
fwrite(af[(keep_v4), .(deployments = .N, locations = uniqueN(paste(round(latitude, 4), round(longitude, 4))), camera_nights = sum(sensor_days)), by = .(cell_id, year)][order(year, cell_id)], outs[3])
ya <- function(x, lab) x[year %in% YRS, .(region = "AF", footprint = lab, deployments = .N, sites = uniqueN(paste(round(latitude, 4), round(longitude, 4))),
                                         nights = round(sum(sensor_days)), cells = uniqueN(cell_id)), by = year]
A <- rbind(ya(af, "old: all WI incl. embargoed"), ya(af[(keep_v4)], "v4: public + released by end 2026"))
fwrite(A, outs[4])
V <- rbind(L, A)[order(region, footprint, year)]; fwrite(V, outs[5])
w <- dcast(V, region + year ~ footprint, value.var = "nights"); print(w)
w2 <- dcast(V, region + year ~ footprint, value.var = "cells"); print(w2)
