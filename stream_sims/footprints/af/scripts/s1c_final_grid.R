suppressMessages({library(sf); library(data.table)})
sf_use_s2(FALSE)
S <- "/private/tmp/claude-503/-Users-rwkays/0a93123a-2bd4-48d1-9b94-198bb64077cb/scratchpad/af"
O <- "/Users/rwkays/claude_code/data_integration_arielle/stream_sims_wt/stream_sims/footprints/af"
crs <- st_crs("ESRI:102033")
g <- st_read(file.path(S, "af_grid50_alltouch_land.gpkg"), quiet = TRUE)
# Brazil land = union of the six IBGE biomes (same source and generalisation as the AF polygon)
bra <- st_read(file.path(S, "dl_ibge/lm_bioma_250.shp"), quiet = TRUE) |> st_make_valid() |> st_transform(crs) |> st_simplify(dTolerance = 500) |> st_make_valid() |> st_buffer(1) |> st_union() |> st_make_valid()
bi <- st_intersection(g, bra); ba <- tapply(as.numeric(st_area(bi)), bi$tid, sum) / 2.5e9
g$frac_bra <- 0; g$frac_bra[as.integer(names(ba))] <- ba
g$frac_af_of_bra <- ifelse(g$frac_bra > 0, pmin(1, g$frac_af / g$frac_bra), 0)
rA <- g$frac_af >= 0.5
rB <- g$frac_bra >= 0.25 & g$frac_af_of_bra >= 0.5
rC <- rA | rB
cat("A frac_af>=0.5 of whole cell:", sum(rA), "\nB AF>=50% of the cell's Brazilian land, Brazil land>=25% of cell:", sum(rB),
    "\nA or B:", sum(rC), "\n")
keep <- rC
gk <- g[keep, ]
gk$cell_id <- seq_len(nrow(gk))
cc <- st_coordinates(st_centroid(st_geometry(gk)))
gk$x_c <- cc[, 1]; gk$y_c <- cc[, 2]
gk$col <- round((gk$x_c - 25000 - 4e5) / 5e4); gk$row <- round((gk$y_c - 25000 - 2e5) / 5e4)
gk$rule <- ifelse(rA[keep], "AF>=50% of cell", "AF>=50% of Brazilian land in cell (coast/border)")
gk <- gk[, c("cell_id", "row", "col", "x_c", "y_c", "frac_af", "frac_land", "frac_bra", "frac_af_of_bra", "centroid_in", "rule")]
st_write(gk, file.path(O, "af_grid50.gpkg"), delete_dsn = TRUE, quiet = TRUE)
cat("final cells:", nrow(gk), " AF area inside kept cells km2:", sum(gk$frac_af) * 2500, " of ", sum(g$frac_af) * 2500, "\n")
print(table(gk$rule))
