suppressMessages({library(sf); library(data.table)})
sf_use_s2(FALSE)
S <- "/private/tmp/claude-503/-Users-rwkays/0a93123a-2bd4-48d1-9b94-198bb64077cb/scratchpad/af"
crs <- st_crs("ESRI:102033")
g <- st_read(file.path(S, "af_grid50_alltouch.gpkg"), quiet = TRUE); g$tid <- seq_len(nrow(g))
ne <- st_read(file.path(S, "dl_ne/ne_10m_admin_0_countries.shp"), quiet = TRUE)
ne <- st_crop(st_make_valid(ne), c(xmin=-65,ymin=-36,xmax=-30,ymax=0)) |> st_transform(crs) |> st_union() |> st_make_valid()
li <- st_intersection(g, ne); la <- tapply(as.numeric(st_area(li)), li$tid, sum) / 2.5e9
g$frac_land <- 0; g$frac_land[as.integer(names(la))] <- la
g$frac_af_of_land <- ifelse(g$frac_land > 0, pmin(1, g$frac_af / g$frac_land), 0)
r1 <- g$frac_af >= 0.5
r2 <- r1 | (g$frac_land >= 0.25 & g$frac_af_of_land >= 0.5)
cat("rule frac_af>=0.5:", sum(r1), "  + coastal (land>=25% & AF>=50% of land):", sum(r2), "  centroid:", sum(g$centroid_in), "\n")
saveRDS(st_drop_geometry(g), file.path(S, "grid_land.rds"))
st_write(g, file.path(S, "af_grid50_alltouch_land.gpkg"), delete_dsn = TRUE, quiet = TRUE)
