suppressMessages({library(sf); library(dplyr)})
sf_use_s2(FALSE)
S  <- "/private/tmp/claude-503/-Users-rwkays/0a93123a-2bd4-48d1-9b94-198bb64077cb/scratchpad/af"
O  <- "/Users/rwkays/claude_code/data_integration_arielle/stream_sims_wt/stream_sims/footprints/af"
crs <- st_crs("ESRI:102033")
cat("CRS ok:", !is.na(crs), "\n")

b  <- st_read(file.path(S, "dl_ibge/lm_bioma_250.shp"), quiet = TRUE)
af <- b[b$CD_Bioma == 4, ] |> st_make_valid() |> st_transform(crs) |> st_union() |> st_make_valid()
af_sf <- st_sf(name = "Mata Atlantica (IBGE 2019, 1:250k)", geometry = af)
cat("AF area km2:", as.numeric(st_area(af)) / 1e6, "\n")
st_write(af_sf, file.path(S, "af_ibge_102033.gpkg"), delete_dsn = TRUE, quiet = TRUE)
af_s <- st_simplify(af, dTolerance = 500)          # 500 m simplification for grid overlay speed
st_write(st_sf(geometry = af_s), file.path(S, "af_ibge_simpl500.gpkg"), delete_dsn = TRUE, quiet = TRUE)

# ---- Olson 2001 TEOW ecoregions intersecting the AF
eco <- st_read(file.path(S, "dl_olson/official/wwf_terr_ecos.shp"), quiet = TRUE)
bb  <- st_bbox(st_transform(af_s, 4326)) + c(-1, -1, 1, 1)
eco <- st_crop(st_make_valid(eco), bb) |> st_make_valid() |> st_transform(crs)
eco$eco_area_total_km2_inbox <- as.numeric(st_area(eco)) / 1e6
ix <- st_intersection(eco[, c("ECO_ID", "ECO_NAME", "BIOME", "REALM")], af_s)
ix$area_km2 <- as.numeric(st_area(ix)) / 1e6
etab <- ix |> st_drop_geometry() |> group_by(ECO_ID, ECO_NAME, BIOME) |>
  summarise(area_in_af_km2 = sum(area_km2), .groups = "drop") |>
  mutate(pct_of_af = 100 * area_in_af_km2 / sum(area_in_af_km2)) |> arrange(desc(area_in_af_km2))
# full ecoregion area (global, from full file) for share of each ecoregion that is inside the AF
eco_full <- st_read(file.path(S, "dl_olson/official/wwf_terr_ecos.shp"), quiet = TRUE) |> st_drop_geometry() |>
  group_by(ECO_ID) |> summarise(eco_area_total_km2 = sum(AREA))
etab <- left_join(etab, eco_full, by = "ECO_ID") |> mutate(pct_of_ecoregion_in_af = 100 * area_in_af_km2 / eco_area_total_km2)
write.csv(etab, file.path(O, "af_ecoregions_olson2001.csv"), row.names = FALSE)
print(etab, n = 50, width = 200)

# ---- Wider AF: Olson ecoregions forming the Atlantic Forest outside Brazil (PRY/ARG)
ne <- st_read(file.path(S, "dl_ne/ne_10m_admin_0_countries.shp"), quiet = TRUE)
ne <- ne[, c("ADM0_A3", "NAME")] |> st_make_valid()
afeco_ids <- etab$ECO_ID[etab$pct_of_af >= 1 & etab$BIOME == 1]   # moist broadleaf AF ecoregions
afeco <- st_read(file.path(S, "dl_olson/official/wwf_terr_ecos.shp"), quiet = TRUE) |> filter(ECO_ID %in% afeco_ids) |>
  st_make_valid() |> st_transform(crs)
ne_p <- st_transform(st_crop(ne, bb), crs)
nx <- st_intersection(afeco[, c("ECO_ID", "ECO_NAME")], ne_p) ; nx$a <- as.numeric(st_area(nx)) / 1e6
wtab <- nx |> st_drop_geometry() |> group_by(ECO_NAME, ADM0_A3) |> summarise(area_km2 = sum(a), .groups = "drop") |> arrange(ECO_NAME, desc(area_km2))
write.csv(wtab, file.path(O, "af_wider_ecoregions_by_country.csv"), row.names = FALSE)
print(wtab, n = 60)

# ---- 50 km grid, ESRI:102033, origin at multiples of 50 km
bbp <- st_bbox(af_s); org <- floor(bbp[c("xmin", "ymin")] / 50000) * 50000
g <- st_make_grid(af_s, cellsize = 50000, offset = org, what = "polygons")
g <- st_sf(geometry = g)
cand <- lengths(st_intersects(g, af_s)) > 0
g <- g[cand, ]
gi <- st_intersection(g |> mutate(tmp = seq_len(n())), af_s)
frac <- tapply(as.numeric(st_area(gi)), gi$tmp, sum) / 2.5e9
g$frac_af <- 0; g$frac_af[as.integer(names(frac))] <- as.numeric(frac)
g$centroid_in <- lengths(st_intersects(st_centroid(g), af_s)) > 0
cat("cells touching AF:", nrow(g), " centroid-in:", sum(g$centroid_in), " frac>=0.5:", sum(g$frac_af >= 0.5),
    " either:", sum(g$centroid_in | g$frac_af >= 0.5), "\n")
keep <- g$frac_af >= 0.5
g$keep_rule50 <- keep
gk <- g[keep, ]
cc <- st_coordinates(st_centroid(gk))
gk$cell_id <- seq_len(nrow(gk)); gk$x_c <- cc[, 1]; gk$y_c <- cc[, 2]
gk$col <- round((gk$x_c - 25000 - org[1]) / 50000); gk$row <- round((gk$y_c - 25000 - org[2]) / 50000)
gk <- gk[, c("cell_id", "row", "col", "x_c", "y_c", "frac_af", "centroid_in", "geometry")]
st_write(gk, file.path(O, "af_grid50.gpkg"), delete_dsn = TRUE, quiet = TRUE)
# also full touching grid (for alternate rule) to scratch
g$tmp <- NULL
st_write(g, file.path(S, "af_grid50_alltouch.gpkg"), delete_dsn = TRUE, quiet = TRUE)
cat("kept:", nrow(gk), " AF area covered by kept cells (km2):", sum(gk$frac_af) * 2500,
    " AF area total by touching cells:", sum(g$frac_af) * 2500, "\n")
cat("grid origin:", org, "\n")
