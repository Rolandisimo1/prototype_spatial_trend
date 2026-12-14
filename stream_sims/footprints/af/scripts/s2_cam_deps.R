suppressMessages({library(sf); library(data.table)})
sf_use_s2(FALSE)
S  <- "/private/tmp/claude-503/-Users-rwkays/0a93123a-2bd4-48d1-9b94-198bb64077cb/scratchpad/af"
O  <- "/Users/rwkays/claude_code/data_integration_arielle/stream_sims_wt/stream_sims/footprints/af"
D  <- "/Users/rwkays/claude_code/dog_global_CT"
crs <- st_crs("ESRI:102033")
dep <- fread(cmd = paste("gzcat", file.path(D, "wi_deployments_reconstructed.csv.gz")), colClasses = list(character = c("country_code", "deployment_id")))
dep[is.na(country_code), country_code := ""]
cat("rows", nrow(dep), "\n")
ok <- is.finite(dep$latitude) & is.finite(dep$longitude) & abs(dep$latitude) <= 90 & abs(dep$longitude) <= 180
pts <- st_as_sf(dep[ok], coords = c("longitude", "latitude"), crs = 4326, remove = FALSE)

# country by coordinates: Natural Earth 10m admin-0; points missing a polygon (coast/offshore) -> nearest country within 5 km
ne <- st_read(file.path(S, "dl_ne/ne_10m_admin_0_countries.shp"), quiet = TRUE)[, c("ADM0_A3")] |> st_make_valid()
j <- st_intersects(pts, ne)
cc <- vapply(j, function(i) if (length(i)) ne$ADM0_A3[i[1]] else NA_character_, "")
miss <- which(is.na(cc))
if (length(miss)) {
  nn <- st_nearest_feature(pts[miss, ], ne)
  dd <- as.numeric(st_distance(st_transform(pts[miss, ], 3857), st_transform(ne[nn, ], 3857), by_element = TRUE)) # web-mercator m, approx
  dd <- dd * cos(pts$latitude[miss] * pi / 180)   # rescale mercator metres to ground metres
  cat("points outside any country polygon:", length(miss), " assigned within 5 km:", sum(dd < 5000), "\n")
  cc[miss] <- ifelse(dd < 5000, ne$ADM0_A3[nn], NA_character_)
}
dep[, country_coord := NA_character_]; dep[ok, country_coord := cc]

# Brazil reconciliation
rec <- list(
  total = nrow(dep),
  country_code_BRA = dep[country_code == "BRA", .N],
  country_code_blank = dep[country_code == "", .N],
  coord_BRA = dep[country_coord == "BRA", .N],
  coord_BRA_and_code_BRA = dep[country_coord == "BRA" & country_code == "BRA", .N],
  coord_BRA_code_blank = dep[country_coord == "BRA" & country_code == "", .N],
  coord_BRA_code_other = dep[country_coord == "BRA" & !country_code %in% c("", "BRA"), .N],
  code_BRA_coord_notBRA = dep[country_code == "BRA" & (is.na(country_coord) | country_coord != "BRA"), .N],
  coord_BRA_or_code_BRA = dep[country_coord == "BRA" | country_code == "BRA", .N])
print(rec)
cat("code values for coord-BRA:\n"); print(dep[country_coord == "BRA", .N, by = country_code][order(-N)])
cat("sources for coord-BRA:\n"); print(dep[country_coord == "BRA", .N, by = source_file])
# cross-check with the cleaned table's country_from_coordinates
cl <- fread(cmd = paste("gzcat", file.path(D, "cleaning_outputs/wi_deployments_cleaned.csv.gz")),
            select = c("deployment_id", "country_from_coordinates", "exclude_all_analyses", "paired_camera_redundant", "analysis_effort_days"),
            colClasses = list(character = "deployment_id"))
cat("cleaned table rows:", nrow(cl), " country_from_coordinates==BRA:", cl[country_from_coordinates == "BRA", .N], "\n")
fwrite(as.data.table(rec), file.path(O, "wi_brazil_count_reconciliation.csv"))

# AF membership and cell
af <- st_read(file.path(S, "af_ibge_102033.gpkg"), quiet = TRUE)
grid <- st_read(file.path(O, "af_grid50.gpkg"), quiet = TRUE)
gall <- st_read(file.path(S, "af_grid50_alltouch.gpkg"), quiet = TRUE)
pp <- st_transform(pts, crs)
v_inaf <- lengths(st_intersects(pp, af)) > 0
v_cell <- vapply(st_intersects(pp, grid), function(i) if (length(i)) grid$cell_id[i[1]] else NA_integer_, 1L)
dep[, `:=`(in_af = FALSE, cell_id = NA_integer_)]
dep[ok, `:=`(in_af = v_inaf, cell_id = v_cell)]
cat("in AF (IBGE):", dep[in_af == TRUE, .N], "  in AF and in kept grid cell:", dep[in_af == TRUE & !is.na(cell_id), .N],
    "  in kept grid cell (any):", dep[!is.na(cell_id), .N], "\n")
cat("AF deps by coord country:\n"); print(dep[in_af == TRUE, .N, by = country_coord])
# wider AF: Olson AF moist-forest ecoregions in PRY / ARG
eco <- st_read(file.path(S, "dl_olson/official/wwf_terr_ecos.shp"), quiet = TRUE)
eco <- eco[eco$ECO_ID %in% c(60150, 60101, 60104, 60103, 60160, 60152, 60151, 60102), ] |> st_make_valid()
pts$country_coord <- cc
pw <- pts[pts$latitude < -3 & pts$longitude > -62 & pts$longitude < -33, ]
inw <- lengths(st_intersects(pw, eco)) > 0
wid <- as.data.table(st_drop_geometry(pw))[inw]
cat("deployments in Olson AF ecoregions by coord country:\n"); print(wid[, .N, by = country_coord][order(-N)])
fwrite(wid[, .N, by = country_coord][order(-N)], file.path(O, "wi_deps_in_olson_af_ecoregions_by_country.csv"))

# flags
flagcols <- grep("^flag_", names(dep), value = TRUE)
for (f in flagcols) dep[, (f) := as.logical(get(f))]
excl <- c("flag_coord", "flag_window_invalid", "flag_window_zero", "flag_window_gt2yr", "flag_future_date")
dep[, excluded := Reduce(`|`, .SD), .SDcols = excl]
afd <- dep[in_af == TRUE]
cat("AF flags:\n"); print(sapply(afd[, ..flagcols], sum))
cat("AF excluded:", afd[excluded == TRUE, .N], "\n")
afd <- merge(afd, cl, by = "deployment_id", all.x = TRUE)
afd[, eff_start := pmax(as.POSIXct(sensor_start, tz = "UTC"), as.POSIXct(first_img, tz = "UTC"), na.rm = TRUE)]
afd[, eff_end := pmin(as.POSIXct(sensor_end, tz = "UTC"), as.POSIXct(last_img, tz = "UTC"), na.rm = TRUE)]
afd[, year := as.integer(format(as.POSIXct(sensor_start, tz = "UTC") + (as.POSIXct(sensor_end, tz = "UTC") - as.POSIXct(sensor_start, tz = "UTC")) / 2, "%Y"))]
afd[, loc_key := paste(round(latitude, 4), round(longitude, 4))]
fwrite(afd, file.path(S, "af_deployments.csv"))
fwrite(dep[, .(deployment_id, source_file, project_id, country_code, country_coord, in_af, cell_id, excluded)], file.path(S, "all_dep_country.csv"))
v <- afd[excluded == FALSE]
by_year <- v[, .(deployments = .N, locations = uniqueN(loc_key), projects = uniqueN(project_id), cells_occupied = uniqueN(cell_id[!is.na(cell_id)]),
                 camera_nights = sum(sensor_days), camera_nights_analysis_effort = sum(analysis_effort_days, na.rm = TRUE)), by = year][order(year)]
print(by_year)
fwrite(by_year, file.path(O, "af_cam_by_year.csv"))
by_cy <- v[!is.na(cell_id), .(deployments = .N, locations = uniqueN(loc_key), camera_nights = sum(sensor_days)), by = .(cell_id, year)][order(year, cell_id)]
fwrite(by_cy, file.path(O, "af_cam_by_cell_year.csv"))
w <- by_year[year >= 2016 & year <= 2025]
cat("2016-2025: mean deps/yr", mean(w$deployments), " mean cells/yr", mean(w$cells_occupied), " mean camera-nights/yr", mean(w$camera_nights),
    " distinct cells over window", v[year >= 2016 & year <= 2025 & !is.na(cell_id), uniqueN(cell_id)], "\n")
cat("cells with >=1 camera, any year:", v[!is.na(cell_id), uniqueN(cell_id)], "\n")
cat("cells occupied in >=5 of 10 yrs:", by_cy[year %in% 2016:2025, uniqueN(year), by = cell_id][V1 >= 5, .N], "\n")
# reconcile with cleaned table's country_from_coordinates
x <- merge(dep[, .(deployment_id, source_file, country_code, country_coord, excluded, latitude, longitude)], cl, by = "deployment_id")
cat("my coord BRA vs cleaned country_from_coordinates:\n"); print(x[country_coord == "BRA" | country_from_coordinates == "BRA", .N, by = .(mine = country_coord, cleaned = country_from_coordinates)][order(-N)])
cat("cleaned BRA by source:\n"); print(x[country_from_coordinates == "BRA", .N, by = source_file])
fwrite(x[country_coord == "BRA" & (is.na(country_from_coordinates) | country_from_coordinates != "BRA")][1:20], file.path(S, "bra_mismatch_sample.csv"))
