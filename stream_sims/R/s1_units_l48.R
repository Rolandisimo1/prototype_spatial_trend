#!/usr/bin/env Rscript
# s1_units_l48.R -- Tier B (cell100 = 2x2 cell50) and Tier C (EPA Level II ecoregion) units per species range.
# Each cell50 gets the Level II ecoregion under its centroid (nearest polygon if the centroid falls in water).
# Water (NA_L2CODE 0.0) is never assigned. Writes footprints/l48/l48_cell50_units.csv and l48_units_by_species.csv.
suppressPackageStartupMessages({ library(data.table); library(sf) })
SS  <- "/Users/rwkays/claude_code/data_integration_arielle/stream_sims_wt/stream_sims"
OUT <- file.path(SS, "footprints/l48")
SPP <- c("coyote", "white-tailed_deer", "eastern_gray_squirrel", "bobcat", "fisher")
ig  <- fread(file.path(OUT, "inat_grids/fleet34_inat_grid_union_fisherbuild_20261005.csv"), select = c("cell50", "cell100", "x50", "y50"))
g   <- unique(ig)
eco <- st_read("/Users/rwkays/claude_code/geospatialdata/epa_na_ecoregions_level2/NA_CEC_Eco_Level2.shp", quiet = TRUE)
eco <- st_make_valid(eco[eco$NA_L2CODE != "0.0", c("NA_L2CODE", "NA_L2NAME")])
pts <- st_transform(st_as_sf(g, coords = c("x50", "y50"), crs = 5070), st_crs(eco))
hit <- st_intersects(pts, eco)
idx <- vapply(hit, function(h) if (length(h)) h[1] else NA_integer_, 1L)
miss <- which(is.na(idx)); if (length(miss)) idx[miss] <- st_nearest_feature(pts[miss, ], eco)
g[, `:=`(l2code = eco$NA_L2CODE[idx], l2name = eco$NA_L2NAME[idx], l2_by_nearest = seq_len(.N) %in% miss)]
fwrite(g, file.path(OUT, "l48_cell50_units.csv"))
cat("cell50:", nrow(g), " Level II units in L48 grid:", uniqueN(g$l2code), " assigned by nearest:", length(miss), "\n")
res <- rbindlist(lapply(SPP, function(s) {
  u <- fread(file.path(OUT, "union_cells", paste0(s, "_union_cells.csv")))
  r <- g[cell50 %in% u$cell50[u$in_union]]
  e <- r[, .N, by = l2code]
  data.table(species = s, tierA_cells = nrow(r), tierB_cell100 = uniqueN(r$cell100), tierC_l2_units = nrow(e),
             tierC_units_ge10cells = sum(e$N >= 10), median_cells_per_l2 = median(e$N))
}))
fwrite(res, file.path(OUT, "l48_units_by_species.csv")); print(res)
