suppressMessages({library(sf); library(data.table)})
sf_use_s2(FALSE)
S <- "/private/tmp/claude-503/-Users-rwkays/0a93123a-2bd4-48d1-9b94-198bb64077cb/scratchpad/af"
O <- "/Users/rwkays/claude_code/data_integration_arielle/stream_sims_wt/stream_sims/footprints/af"
R <- "/Users/rwkays/claude_code/geospatialdata"
crs <- st_crs("ESRI:102033")
grid <- st_read(file.path(O, "af_grid50.gpkg"), quiet = TRUE)
# species to check: picks + runners-up; IUCN names (IUCN may still use older names)
sp <- list(
  "Cerdocyon thous" = c("Cerdocyon thous"), "Nasua nasua" = c("Nasua nasua"),
  "Dicotyles tajacu" = c("Dicotyles tajacu", "Pecari tajacu"), "Subulo gouazoubira" = c("Subulo gouazoubira", "Mazama gouazoubira"),
  "Alouatta guariba" = c("Alouatta guariba", "Alouatta clamitans"), "Callithrix penicillata" = c("Callithrix penicillata"),
  "Puma concolor" = c("Puma concolor"), "Leopardus pardalis" = c("Leopardus pardalis"),
  "Panthera onca" = c("Panthera onca"), "Speothos venaticus" = c("Speothos venaticus"), "Sapajus nigritus" = c("Sapajus nigritus"))
nm <- unique(unlist(sp))
q <- paste0("SELECT * FROM data_0 WHERE SCI_NAME IN (", paste0("'", nm, "'", collapse = ","), ")")
iu <- st_read(file.path(R, "mammalranges/data_0.shp"), query = q, quiet = TRUE)
cat("IUCN polygons found:\n"); print(as.data.table(st_drop_geometry(iu))[, .N, by = .(SCI_NAME, PRESENCE, ORIGIN, YRCOMPILED)])
iu <- iu[iu$PRESENCE %in% c(1, 2) & iu$ORIGIN %in% c(1, 2), ]   # extant / probably extant; native / reintroduced
iu <- st_transform(st_make_valid(iu), crs)
cen <- st_centroid(st_geometry(grid))
out <- list()
for (k in names(sp)) {
  g <- iu[iu$SCI_NAME %in% sp[[k]], ]
  if (!nrow(g)) { out[[k]] <- data.table(species = k, source = "IUCN data_0.shp", iucn_name = NA, n_cells_centroid_in_range = NA, n_cells_any_overlap = NA); next }
  u <- st_union(st_buffer(g, 0))
  out[[k]] <- data.table(species = k, source = "IUCN mammalranges/data_0.shp (field SCI_NAME; PRESENCE 1-2, ORIGIN 1-2)",
                         iucn_name = paste(unique(g$SCI_NAME), collapse = ";"), iucn_year = paste(unique(g$YRCOMPILED), collapse = ";"),
                         n_cells_centroid_in_range = sum(lengths(st_intersects(cen, u)) > 0),
                         n_cells_any_overlap = sum(lengths(st_intersects(grid, u)) > 0))
}
res <- rbindlist(out, fill = TRUE)
# Brazilian ranges folder: only Agoutis, Armadillos, Deer, Didelphis -> gray brocket is the only pick/runner-up covered
bz <- st_read(file.path(R, "brazilian_mammal_ranges/Deer/Mazama_gouazoubira.shp"), quiet = TRUE)
cat("Brazilian Mazama_gouazoubira fields:", names(bz), " n features:", nrow(bz), " crs:", st_crs(bz)$Name, "\n"); print(head(st_drop_geometry(bz)))
bu <- st_union(st_make_valid(st_transform(bz, crs)))
res <- rbind(res, data.table(species = "Subulo gouazoubira", source = "brazilian_mammal_ranges/Deer/Mazama_gouazoubira.shp (whole layer)",
                             iucn_name = NA, iucn_year = NA,
                             n_cells_centroid_in_range = sum(lengths(st_intersects(cen, bu)) > 0),
                             n_cells_any_overlap = sum(lengths(st_intersects(grid, bu)) > 0)), fill = TRUE)
res[, n_af_cells := nrow(grid)]
print(res)
fwrite(res, file.path(O, "af_species_range_cells.csv"))
