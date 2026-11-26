#!/usr/bin/env Rscript
# step1_grid_check.R -- REFIT v3 Step 1: does the new 5 km covariate raster sit on the
# same cells as Ben's covar_raster_brick.tif, and does grid50 = aggregate(brick, 10)
# line up with them? Reports only; never resamples. Exit status 3 if any check fails.
suppressMessages(library(terra))
D <- "/rsstu/users/j/jkpacifi/NSFiSDMs"
f <- c(brick  = file.path(D, "context_dependence_everything/data/covar_raster_brick.tif"),
       grid50 = file.path(D, "Arielle_iSDM_temporal/data/grid50.tif"),
       grid100= file.path(D, "Arielle_iSDM_temporal/data/grid100.tif"),
       v3     = "/share/rwkays/rwkays/covariates_v3/covariates_5km_epsg5070.tif")
R <- lapply(f, rast)
desc <- function(nm, r) {
  e <- as.vector(ext(r))
  data.frame(raster = nm, epsg = paste(crs(r, describe = TRUE)$code), crs_name = crs(r, describe = TRUE)$name,
             res_x = res(r)[1], res_y = res(r)[2], xmin = e[1], xmax = e[2], ymin = e[3], ymax = e[4],
             ncol = ncol(r), nrow = nrow(r), nlyr = nlyr(r), origin_x = origin(r)[1], origin_y = origin(r)[2])
}
tab <- do.call(rbind, Map(desc, names(R), R)); options(width = 220); print(tab)
cat("\nv3 band names:", names(R$v3), "\n")
cat("brick layer names:", paste(names(R$brick), collapse = ", "), "\n")
same_crs <- function(a, b) isTRUE(same.crs(a, b))
on_lattice <- function(a, b, step) {   # is a's grid on b's lattice with this step?
  ea <- as.vector(ext(a)); eb <- as.vector(ext(b))
  dx <- (ea[1] - eb[1]) / step; dy <- (ea[4] - eb[4]) / step
  c(dx = dx, dy = dy, ok = abs(dx - round(dx)) < 1e-6 && abs(dy - round(dy)) < 1e-6)
}
ok <- TRUE
cat("\n--- brick vs v3 (5 km) ---\n")
c1 <- same_crs(R$brick, R$v3); r1 <- all(abs(res(R$brick) - 5000) < 1e-6) && all(abs(res(R$v3) - 5000) < 1e-6)
l1 <- on_lattice(R$brick, R$v3, 5000)
cat("same CRS:", c1, " both res 5000:", r1, " brick offset from v3 in cells: dx", l1["dx"], "dy", l1["dy"], " on lattice:", as.logical(l1["ok"]), "\n")
ok <- ok && c1 && r1 && as.logical(l1["ok"])
if (c1 && r1 && as.logical(l1["ok"])) {
  # cell-by-cell: centres of brick cells hit v3 cells whose centre is identical
  xy <- xyFromCell(R$brick, cells(R$brick[[1]]))  # non-NA brick cells
  vc <- cellFromXY(R$v3, xy); inside <- !is.na(vc)
  d <- xyFromCell(R$v3, vc[inside]) - xy[inside, , drop = FALSE]
  cat("non-NA brick cells:", nrow(xy), " inside v3 extent:", sum(inside), " max centre offset (m):", max(abs(d)), "\n")
  l48 <- R$v3[["in_l48"]][vc[inside]][, 1]
  cat("of those, v3 in_l48 = 1:", sum(l48 == 1), "  = 0:", sum(l48 == 0), "\n")
  ok <- ok && max(abs(d)) < 1e-6
}
for (g in c("grid50", "grid100")) {
  fac <- if (g == "grid50") 10 else 20
  cat("\n---", g, "vs brick lattice (factor", fac, ") ---\n")
  cg <- same_crs(R[[g]], R$brick); rg <- all(abs(res(R[[g]]) - 5000 * fac) < 1e-6)
  lg <- on_lattice(R[[g]], R$brick, 5000); lv <- on_lattice(R[[g]], R$v3, 5000)
  cat("same CRS:", cg, " res", res(R[[g]])[1], "==", 5000 * fac, ":", rg,
      " origin on brick 5 km lattice:", as.logical(lg["ok"]), " on v3 5 km lattice:", as.logical(lv["ok"]), "\n")
  agg <- aggregate(R$brick[[1]], fact = fac)
  la <- on_lattice(R[[g]], agg, 5000 * fac)
  cat("aggregate(brick,", fac, ") extent:", as.vector(ext(agg)), "\n", g, "extent:", as.vector(ext(R[[g]])),
      "\n offset from aggregate in", g, "cells: dx", la["dx"], "dy", la["dy"], " same lattice:", as.logical(la["ok"]),
      " same geometry:", isTRUE(compareGeom(R[[g]], agg, stopOnError = FALSE)), "\n")
  ok <- ok && cg && rg && as.logical(la["ok"])
}
# grid50 cell IDs vs the aggregate recipe in prep_inat_data_grid (MAP*agriculture_pct*soil_clay)
if (all(c("MAP", "agriculture_pct", "soil_clay") %in% names(R$brick))) {
  a50 <- aggregate(R$brick[["MAP"]] * R$brick[["agriculture_pct"]] * R$brick[["soil_clay"]], fact = 10, na.rm = TRUE)
  values(a50)[!is.na(values(a50))] <- seq_len(sum(!is.na(values(a50))))
  if (isTRUE(compareGeom(a50, R$grid50, stopOnError = FALSE))) {
    v1 <- values(a50)[, 1]; v2 <- values(R$grid50)[, 1]
    cat("\ngrid50 IDs reproduced by the aggregate recipe:", identical(is.na(v1), is.na(v2)) && all(v1 == v2, na.rm = TRUE),
        " (non-NA cells", sum(!is.na(v1)), "vs", sum(!is.na(v2)), ")\n")
  } else cat("\naggregate recipe geometry differs from grid50 -- ID comparison skipped\n")
}
cat("\nSTEP 1 RESULT:", if (ok) "PASS" else "FAIL", "\n")
quit(status = if (ok) 0 else 3)
