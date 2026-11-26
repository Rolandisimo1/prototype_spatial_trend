# Exact sub-cell order audit (supersedes the MWMT-homogeneity ratio, which did not separate the bobcat control).
# For each bundle: rebuild the sub-cell rows as the original make_inat_xdat did (soil_clay & NDVI-2008 mask,
# grid50 mode resample, NDVI non-NA in all 18 years), check count and per-cell50 block sizes, then compare the
# stored MWMT_inat[,1] with the rebuild in RASTER order and in cell50-SORTED order. Read-only.
suppressPackageStartupMessages({ library(terra) })
D <- "/rsstu/users/j/jkpacifi/NSFiSDMs"; PROJ <- file.path(D, "Arielle_iSDM_temporal/integrated_code/Temporal_trend_final")
out <- "/share/rwkays/rwkays/refit_v3/diagnostics/subcell_order_audit_exact.csv"; if (file.exists(out)) stop("exists")
L <- readLines("/home/rwkays/isdm/refit_v3/bundle_list.txt")
L <- L[grepl(paste0("^", PROJ, "/HPC/"), L) & !grepl("_v2|camcount", L)]
cat(length(L), "Arielle-era bundles\n")
brick <- rast(file.path(D, "context_dependence_everything/data/covar_raster_brick.tif"))
grid50 <- rast(file.path(D, "Arielle_iSDM_temporal/data/grid50.tif"))
rb <- function(y) rast(file.path(D, sprintf("Arielle_iSDM_temporal/data/Raster_bricks/raster_brick_%d.tif", y)))
mk <- mask(brick[["soil_clay"]], resample(rb(2008), brick, method = "bilinear")[["NDVI_mean"]])
mv <- !is.na(values(mk)[, 1])
ok <- mv; for (y in 2008:2025) ok <- ok & !is.na(values(mask(resample(rb(y), brick, method = "bilinear"), mk)[["NDVI_mean"]])[, 1])
gv <- values(resample(grid50, brick, method = "mode"))[, 1]
mwr <- values(mask(brick[["MWMT"]], mk))[, 1]
maps <- list.files(file.path(PROJ, "cell_maps"), pattern = "^cell_map_50_100_.*\\.RDS$", full.names = TRUE)
res <- lapply(L, function(f) tryCatch({
  b <- readRDS(f); cl <- b$constants_list; ref <- if (is.null(dim(cl$MWMT_inat))) cl$MWMT_inat else cl$MWMT_inat[, 1]
  blk <- cl$inat_cell50_end - cl$inat_cell50_start + 1
  sf <- b$real_data$scaling_factors; m <- sf[sf$covar == "MWMT", ]
  # candidate active cell50 sets: every cell map whose cell50 count equals the bundle's
  cands <- Filter(function(a) length(a) == length(blk), lapply(maps, function(p) sort(unique(readRDS(p)$cell50))))
  verdict <- "unverified (no cell map with a matching row set)"; own <- NA
  for (active in cands) {
    keep <- which(ok & !is.na(gv) & gv %in% active); c50 <- gv[keep]
    if (length(keep) != length(ref) || !all(as.vector(table(factor(c50, levels = active))) == blk)) next
    mw <- mwr[keep]
    for (g in unique(c50[is.na(mw)])) { i <- which(c50 == g); mw[i][is.na(mw[i])] <- mean(mw[i], na.rm = TRUE) }
    mw[is.na(mw)] <- mean(mw, na.rm = TRUE); z <- (mw - m$mean) / m$sd
    if (max(abs(z - ref)) < 1e-6) { verdict <- "SCRAMBLED (raster order)"; own <- mean(match(c50, active) == rep(seq_along(blk), blk)); break }
    if (max(abs(z[order(c50)] - ref)) < 1e-6) { verdict <- "sorted"; own <- 1; break }
  }
  data.frame(file = sub(PROJ, "P", f), mtime = format(file.mtime(f), "%F"), verdict = verdict, share_own_cell50 = own)
}, error = function(e) data.frame(file = sub(PROJ, "P", f), mtime = NA, verdict = paste("error:", conditionMessage(e)), share_own_cell50 = NA)))
d <- do.call(rbind, res); write.csv(d, out, row.names = FALSE); print(d, row.names = FALSE)
