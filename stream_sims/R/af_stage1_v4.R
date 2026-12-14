#!/usr/bin/env Rscript
# =============================================================================
# af_stage1_v4.R -- Atlantic Forest Stage 1 design numbers per species, both footprint scenarios (Roland 2026-12-03:
# report before any AF simulation). Deployments = WI deployments in the kept 50 km AF cells, same flags and mid-window
# year as footprints/af/scripts/s2_cam_deps.R; v4 drops those embargoed past 2026-12-31 or undated (s1_footprint_v4.R
# matching: project + deployment name, then normalised name). Range = IUCN mammalranges/data_0.shp, PRESENCE 1-2,
# ORIGIN 1-2, any overlap with the cell (as af_species_range_cells.csv). Site = camera location (lat/lon 4 dp), as in
# the AF footprint. Detecting site-year = >= 1 event of the species (events_all.parquet; wild mammal; inside the sensor
# window +-1 day, as s3_cam_species.py) at the site in that year. Detection days from <scratch>/af_pick_det_days.csv.
# Writes design/af_stage1_v4_by_species_year.csv and design/af_stage1_v4_summary.csv (refused if they exist).
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(sf) }); sf_use_s2(FALSE)
HOME <- "/Users/rwkays/claude_code"; SS <- file.path(HOME, "data_integration_arielle/stream_sims_wt/stream_sims"); FA <- file.path(SS, "footprints/af")
DET <- commandArgs(TRUE)[1]; YRS <- 2016:2025
O1 <- file.path(SS, "design/af_stage1_v4_by_species_year.csv"); O2 <- file.path(SS, "design/af_stage1_v4_summary.csv")
if (file.exists(O1) || file.exists(O2)) stop("exists, refusing to overwrite")
D <- file.path(HOME, "dog_global_CT")
dep <- fread(cmd = paste("gzcat", shQuote(file.path(D, "wi_deployments_reconstructed.csv.gz"))), colClasses = list(character = c("country_code", "deployment_id", "project_id", "deployment_name")))
ok <- is.finite(dep$latitude) & is.finite(dep$longitude) & abs(dep$latitude) <= 90 & abs(dep$longitude) <= 180
dep <- dep[ok & latitude < 0 & longitude > -70 & longitude < -30]
g <- st_read(file.path(FA, "af_grid50.gpkg"), quiet = TRUE)
dep[, cell_id := vapply(st_intersects(st_transform(st_as_sf(dep, coords = c("longitude", "latitude"), crs = 4326, remove = FALSE), st_crs(g)), g),
                        function(i) if (length(i)) g$cell_id[i[1]] else NA_integer_, 1L)]
af <- dep[!is.na(cell_id)]
for (f in c("flag_coord", "flag_window_invalid", "flag_window_zero", "flag_window_gt2yr", "flag_future_date")) af <- af[!as.logical(get(f))]
af[, s0 := as.POSIXct(sensor_start, tz = "UTC")][, s1 := as.POSIXct(sensor_end, tz = "UTC")]
af[, year := as.integer(format(s0 + (s1 - s0) / 2, "%Y"))]
em <- fread(file.path(D, "embargoed_deployments.csv"), colClasses = "character")
em[, end := as.Date(substr(embargo_end_date, 1, 10), format = "%d/%m/%Y")]; el <- em[is.na(end) | end > as.Date("2026-12-31")]
norm <- function(z) gsub("(^|[^0-9])0+([0-9])", "\\1\\2", gsub("[[:punct:][:space:]]", "", tolower(z)))
af[, keep_v4 := !(paste(project_id, deployment_name) %in% paste(el$project_id, el$deployment_name) |
                  paste(project_id, norm(deployment_name)) %in% paste(el$project_id, norm(el$deployment_name)))]
af[, site := paste(round(latitude, 4), round(longitude, 4))]
af <- af[year %in% YRS]
cat("AF deployments 2016-2025:", nrow(af), "; kept in v4:", af[(keep_v4), .N], "\n")
# detections inside the sensor window +-1 day
dd <- fread(DET, colClasses = list(character = "deployment_id"))
dd <- merge(dd, af[, .(deployment_id, s0, s1)], by = "deployment_id")
dd <- dd[as.POSIXct(event_start, tz = "UTC") >= s0 - 86400 & as.POSIXct(event_start, tz = "UTC") <= s1 + 86400]
detdep <- unique(dd[, .(deployment_id, sp)])
# ranges
SPP <- list("Cerdocyon thous" = "Cerdocyon thous", "Dicotyles tajacu" = c("Dicotyles tajacu", "Pecari tajacu"),
            "Guerlinguetus brasiliensis" = c("Guerlinguetus brasiliensis", "Sciurus aestuans", "Sciurus brasiliensis", "Guerlinguetus ingrami", "Sciurus ingrami"),
            "Puma concolor" = "Puma concolor", "Panthera onca" = "Panthera onca")
q <- paste0("SELECT * FROM data_0 WHERE SCI_NAME IN (", paste0("'", unlist(SPP), "'", collapse = ","), ")")
iu <- st_read(file.path(HOME, "geospatialdata/mammalranges/data_0.shp"), query = q, quiet = TRUE)
iu <- st_transform(st_make_valid(iu[iu$PRESENCE %in% c(1, 2) & iu$ORIGIN %in% c(1, 2), ]), st_crs(g))
res <- list(); summ <- list()
for (sp in names(SPP)) {
  r <- iu[iu$SCI_NAME %in% SPP[[sp]], ]
  rc <- if (nrow(r)) g$cell_id[lengths(st_intersects(g, st_union(st_buffer(r, 0)))) > 0] else g$cell_id
  rsrc <- if (nrow(r)) paste("IUCN", paste(unique(r$SCI_NAME), collapse = ";")) else "NO IUCN polygon: whole AF grid"
  a <- af[cell_id %in% rc]; a[, det := deployment_id %in% detdep[sp == ..sp, deployment_id]]
  for (sc in c("old", "v4")) {
    x <- if (sc == "v4") a[(keep_v4)] else a
    sy <- x[, .(det = any(det)), by = .(site, year, cell_id)]
    res[[paste(sp, sc)]] <- sy[, .(species = sp, scenario = sc, range_cells = length(rc), cam_cells = uniqueN(cell_id), cam_sites = .N,
                                   detecting_site_years = sum(det), detecting_cells = uniqueN(cell_id[det])), by = year][order(year)]
    summ[[paste(sp, sc)]] <- data.table(species = sp, scenario = sc, range_source = rsrc, range_cells = length(rc),
      site_years_2016_2025 = nrow(sy), detecting_site_years_2016_2025 = sum(sy$det), detecting_site_years_2021_2025 = sum(sy$det & sy$year >= 2021),
      years_with_detection = uniqueN(sy$year[sy$det]), detecting_cells_any_year = uniqueN(sy$cell_id[sy$det]),
      cells_detecting_in_ge3_years = sy[(det), uniqueN(year), by = cell_id][V1 >= 3, .N])
  }
}
R <- rbindlist(res); S <- rbindlist(summ); fwrite(R, O1); fwrite(S, O2)
print(S[, -"range_source"]); print(dcast(R, species + year ~ scenario, value.var = "detecting_site_years"))
