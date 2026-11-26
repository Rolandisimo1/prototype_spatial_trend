# v3_covariate_functions.R -- REFIT v3 Steps 2-3 (split out of integration_helper_v3.R, 2026-11-26; no nimble needed).
`%||%` <- function(a, b) if (is.null(a)) b else a
# =============================================================================
# STEPS 2-3: static v3 covariate set from covariates_5km_epsg5070.tif
# =============================================================================
V3_RASTER <- "/share/rwkays/rwkays/covariates_v3/covariates_5km_epsg5070.tif"
V3_BANDS  <- c("ag", "deciduous", "evergreen", "mixed", "wetland", "forest_total", "pop_density",
               "MWMT", "MCMT", "CWD_mm", "elev_sd", "dist_water_km", "pa_strict", "in_l48")
# occ_covars columns in model order (13); MWMT and MCMT stay in their SVC fields.
V3_MAIN    <- c("log_pop", "ag", "deciduous", "evergreen", "mixed", "rugged", "CWD",
                "log_dist_water", "wetland", "pa_strict")
V3_DERIVED <- c("log_pop_sq", "water_x_cwd", "forest_x_mwmt")
V3_OCC     <- c("log_pop", "log_pop_sq", "ag", "deciduous", "evergreen", "mixed", "rugged", "CWD",
                "log_dist_water", "wetland", "pa_strict", "water_x_cwd", "forest_x_mwmt")
V3_TIGHT   <- c("log_pop_sq", "water_x_cwd", "forest_x_mwmt")   # STEP 6: prior sd = 1
# V3_DIAG_ONLY=1: in_l48 stops become reported counts (diagnosis runs only; the prep then stops before writing)
v3_stop <- function(...) { if (Sys.getenv("V3_DIAG_ONLY") == "1") { msg <- paste0(...); cat("V3 DIAG:", msg, "\n"); V3_DIAG_LOG <<- c(V3_DIAG_LOG, msg) } else stop(...) }
V3_DIAG_LOG <- character(0)

#' @name v3_read_raster
#' @description Open the v3 raster and check its band names and order.
v3_read_raster <- function(path = V3_RASTER) {
  r <- terra::rast(path)
  if (!identical(names(r), V3_BANDS))
    stop("v3 raster bands are not ", paste(V3_BANDS, collapse = ","), " -- got ", paste(names(r), collapse = ","))
  r
}

#' @name v3_transform
#' @description Step 2 transforms of the raw v3 bands (data.frame with V3_BANDS
#'   columns) into the untransformed-to-model scale; forest_total is kept only to
#'   build forest_x_mwmt.
v3_transform <- function(b) {
  data.frame(log_pop = log1p(b$pop_density), ag = b$ag, deciduous = b$deciduous,
             evergreen = b$evergreen, mixed = b$mixed, rugged = log1p(b$elev_sd),
             CWD = b$CWD_mm / 100, log_dist_water = log(b$dist_water_km + 0.3),
             wetland = sqrt(b$wetland), pa_strict = b$pa_strict,
             MWMT = b$MWMT, MCMT = b$MCMT, forest_total = b$forest_total)
}

#' @name v3_camera_raw
#' @description Raw v3 band values at each camera deployment: the 5 km cell
#'   containing the deployment (longitude/latitude in occ.covs, WGS84). Stops if
#'   any deployment falls outside the raster or on in_l48 = 0.
v3_camera_raw <- function(occ_covs, r) {
  stopifnot(all(c("longitude", "latitude") %in% names(occ_covs)))
  pts <- terra::project(terra::vect(as.data.frame(occ_covs[, c("longitude", "latitude")]),
                                    geom = c("longitude", "latitude"), crs = "EPSG:4326"), terra::crs(r))
  cid <- terra::cellFromXY(r, terra::crds(pts))
  if (anyNA(cid)) stop("STOP (in_l48 rule): ", sum(is.na(cid)), " camera deployments fall outside the v3 raster")
  b <- as.data.frame(r[cid])
  # Roland 2026-11-26: a camera on in_l48 = 0 is KEPT when its cell carries land values (any non-zero band other
  # than in_l48 / pa_strict); only an all-zero ocean pixel stops the build. Counted and reported per species.
  bad <- which(b$in_l48 != 1)
  cov_bands <- setdiff(V3_BANDS, c("in_l48", "pa_strict"))
  ocean <- bad[rowSums(abs(as.matrix(b[bad, cov_bands, drop = FALSE]))) == 0]
  cam_in_l48_report <- data.frame(deployments = nrow(b), deployments_in_l48_0 = length(bad),
    cells_in_l48_0 = length(unique(cid[bad])), deployments_ocean_pixel = length(ocean))
  if (length(bad)) {
    cat("camera deployments on in_l48 = 0 (kept, land values):\n")
    print(data.frame(cell = cid[bad], lon = occ_covs$longitude[bad], lat = occ_covs$latitude[bad])[!duplicated(cid[bad]), ], row.names = FALSE)
  }
  if (length(ocean)) stop("STOP (in_l48 rule): ", length(ocean), " camera deployments fall on all-zero ocean pixels, e.g. lon/lat ",
                          paste(sprintf("%.3f/%.3f", occ_covs$longitude[head(ocean, 5)], occ_covs$latitude[head(ocean, 5)]), collapse = "; "))
  list(raw = b, cell = cid, in_l48_report = cam_in_l48_report)
}

#' @name v3_inat_subcells
#' @description iNat sub-cell geometry: the 5 km cells of Ben's brick that carry
#'   land data (elevation layer non-NA -- the same land mask make_inat_xdat uses,
#'   without the annual NDVI requirement, since NDVI is no longer a covariate)
#'   whose cell50 is an active cell50 of this species. Requires the brick and the
#'   v3 raster to share a lattice (Step 1). Returns rows ordered by cell50 with
#'   contiguous start/end, the raw v3 values, and stops if any sub-cell falls on
#'   in_l48 = 0 or any active cell50 has no sub-cell.
v3_inat_subcells <- function(inat_df, r, species_col,
    brick_path = "/rsstu/users/j/jkpacifi/NSFiSDMs/context_dependence_everything/data/covar_raster_brick.tif",
    grid50_path = "/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/grid50.tif") {
  brick <- terra::rast(brick_path)[["elevation"]]
  grid50 <- terra::rast(grid50_path)
  g50 <- terra::resample(grid50, brick, method = "mode")   # as in make_inat_xdat
  active <- sort(unique(inat_df$cell50))
  land <- !is.na(terra::values(brick)[, 1]); gv <- terra::values(g50)[, 1]
  keep <- which(land & !is.na(gv) & gv %in% active)
  xy <- terra::xyFromCell(brick, keep)
  cid <- terra::cellFromXY(r, xy)
  if (anyNA(cid)) stop("STOP: ", sum(is.na(cid)), " iNat sub-cells fall outside the v3 raster")
  off <- max(abs(terra::xyFromCell(r, cid) - xy))
  if (off > 1e-6) stop("STOP: brick and v3 cell centres differ by ", off, " m -- lattices do not coincide")
  b <- as.data.frame(r[cid]); c50 <- gv[keep]
  # Roland 2026-11-26: iNat sub-cells that are land in Ben's brick but have in_l48 = 0 (Canada/Mexico border,
  # coast) are KEPT -- land cells there carry real values in every band except pa_strict (US-only, 0 there);
  # only ocean pixels hold 0. Counted and reported per species, never a stop. (Cameras on in_l48 = 0 still stop.)
  bad <- which(b$in_l48 != 1)
  cov_bands <- setdiff(V3_BANDS, c("in_l48", "pa_strict"))
  allzero <- which(rowSums(abs(as.matrix(b[, cov_bands]))) == 0)
  rec50 <- tapply(inat_df[[species_col]], inat_df$cell50, sum, na.rm = TRUE)
  aff50 <- sort(unique(c50[bad]))
  n_sub50 <- table(c50); n_bad50 <- table(factor(c50[bad], levels = names(n_sub50)))
  share <- as.numeric(n_bad50[as.character(aff50)]) / as.numeric(n_sub50[as.character(aff50)])
  in_l48_report <- data.frame(subcells = length(keep), subcells_in_l48_0 = length(bad),
    pct_subcells_in_l48_0 = round(100 * length(bad) / length(keep), 2), cell50_touched = length(aff50),
    records_in_touched_cell50 = sum(rec50[as.character(aff50)], na.rm = TRUE),
    records_share_weighted = round(sum(rec50[as.character(aff50)] * share, na.rm = TRUE), 1),
    records_total = sum(rec50, na.rm = TRUE), subcells_all_zero_bands = length(allzero),
    subcells_all_zero_and_in_l48_0 = length(intersect(allzero, bad)))
  cat("in_l48 = 0 iNat sub-cells (kept):\n"); print(in_l48_report)
  miss <- setdiff(active, unique(c50))
  if (length(miss)) stop("STOP: ", length(miss), " active cell50s have no land sub-cell: ", paste(head(miss, 10), collapse = ","))
  ord <- order(c50, keep)
  b <- b[ord, , drop = FALSE]; c50 <- c50[ord]; cid <- cid[ord]
  g <- as.integer(factor(c50, levels = active))
  start <- vapply(seq_along(active), function(i) min(which(g == i)), integer(1))
  end   <- vapply(seq_along(active), function(i) max(which(g == i)), integer(1))
  stopifnot(all(end - start + 1 == tabulate(g, length(active))))
  in_l48_flag <- b$in_l48
  list(raw = b, cell50 = c50, cell = cid, start = start, end = end, cell50_model = active,
       in_l48_report = in_l48_report, in_l48 = in_l48_flag)
}

#' @name v3_design
#' @description Step 3, in order: transform; clamp the iNat values of each
#'   covariate to the 1st-99th percentile over camera sites; standardise every
#'   covariate with ONE mean and SD computed over camera sites, applied to both
#'   streams; build the derived columns from the z-scores (not re-standardised).
#' @return list(cam (data.frame, z), inat (data.frame, z), scales (for
#'   assert_shared_scales), clamp (table), pop_center).
v3_design <- function(cam_raw, inat_raw) {
  ct <- v3_transform(cam_raw); it <- v3_transform(inat_raw)
  base <- c(V3_MAIN, "MWMT", "MCMT", "forest_total")
  clamp <- data.frame(covar = base, q01 = NA_real_, q99 = NA_real_, inat_below = NA_integer_, inat_above = NA_integer_,
                      center = NA_real_, scale = NA_real_)
  cz <- ct; iz <- it; scales <- list()
  for (k in seq_along(base)) {
    v <- base[k]
    q <- stats::quantile(ct[[v]], c(0.01, 0.99), names = FALSE, type = 7)
    clamp$q01[k] <- q[1]; clamp$q99[k] <- q[2]
    clamp$inat_below[k] <- sum(it[[v]] < q[1]); clamp$inat_above[k] <- sum(it[[v]] > q[2])
    iv <- pmin(pmax(it[[v]], q[1]), q[2])
    m <- mean(ct[[v]]); s <- stats::sd(ct[[v]])
    if (!is.finite(s) || s <= 0) stop("covariate ", v, " has zero variance over camera sites")
    clamp$center[k] <- m; clamp$scale[k] <- s
    cz[[v]] <- (ct[[v]] - m) / s; iz[[v]] <- (iv - m) / s
    scales[[v]] <- list(cam = c(m, s), inat = c(m, s), derived = FALSE)
  }
  pop_center <- mean(cz$log_pop)   # camera-site mean of z_log_pop (0 up to rounding)
  cz$log_pop_sq <- (cz$log_pop - pop_center)^2; iz$log_pop_sq <- (iz$log_pop - pop_center)^2
  cz$water_x_cwd <- cz$log_dist_water * cz$CWD;  iz$water_x_cwd <- iz$log_dist_water * iz$CWD
  cz$forest_x_mwmt <- cz$forest_total * cz$MWMT; iz$forest_x_mwmt <- iz$forest_total * iz$MWMT
  scales$log_pop_sq    <- list(derived = TRUE, from = "log_pop", center_before_square = pop_center)
  scales$water_x_cwd   <- list(derived = TRUE, from = c("log_dist_water", "CWD"))
  scales$forest_x_mwmt <- list(derived = TRUE, from = c("forest_total", "MWMT"))
  list(cam = cz, inat = iz, scales = scales, clamp = clamp, pop_center = pop_center)
}

#' @name v3_vif
#' @description Pearson correlation matrix and VIF of a design matrix.
v3_vif <- function(X) {
  R <- stats::cor(X)
  vif <- tryCatch(diag(solve(R)), error = function(e) rep(Inf, ncol(X)))
  list(cor = R, vif = stats::setNames(vif, colnames(X)))
}

# ---- STEP 0: shared-scale assertion ------------------------------------------
#' @name assert_shared_scales
#' @description Stop a bundle build unless the camera and iNaturalist submodels
#'   used ONE centring and ONE scaling constant for the year term and for every
#'   covariate column they share. Reads input_data$scales, a named list with one
#'   entry per term: list(cam = c(center, scale), inat = c(center, scale),
#'   derived = TRUE/FALSE). Derived columns (squares, products of z-scores) carry
#'   no constants of their own and are checked to be built from registered terms.
#'   Also back-checks the year term numerically against the calendar years.
#' @param input_data A bundle as written by run_fleet_prep_v3.R.
#' @return invisible(TRUE); stops on any failure.
assert_shared_scales <- function(input_data) {
  sc <- input_data$scales; cl <- input_data$constants_list
  if (is.null(sc)) stop("assert_shared_scales: bundle carries no $scales record")
  need <- unique(c("year", colnames(cl$occ_covars), dimnames(cl$xdat_inat)[[2]]))
  if (isTRUE(cl$has_SVC)) need <- unique(c(need, "MWMT", "MCMT"))   # climate SVC fields multiply both streams
  miss <- setdiff(need, names(sc))
  if (length(miss)) stop("assert_shared_scales: no scale record for ", paste(miss, collapse = ", "))
  if (!identical(colnames(cl$occ_covars), dimnames(cl$xdat_inat)[[2]]))
    stop("assert_shared_scales: occ_covars and xdat_inat columns differ in name or order")
  for (nm in need) {
    e <- sc[[nm]]
    if (isTRUE(e$derived)) {
      if (is.null(e$from) || !all(e$from %in% names(sc))) stop("assert_shared_scales: derived ", nm, " built from unregistered terms")
      next
    }
    if (length(e$cam) != 2 || length(e$inat) != 2 || any(!is.finite(c(e$cam, e$inat))))
      stop("assert_shared_scales: incomplete constants for ", nm)
    if (!identical(unname(e$cam), unname(e$inat)))
      stop(sprintf("assert_shared_scales: %s scaled differently -- camera centre %.6g sd %.6g, iNat centre %.6g sd %.6g",
                   nm, e$cam[1], e$cam[2], e$inat[1], e$inat[2]))
    if (e$cam[2] <= 0) stop("assert_shared_scales: non-positive scale for ", nm)
  }
  # numeric back-check of the year term on both streams
  y <- sc$year$cam
  cam_back  <- cl$year_occ * y[2] + y[1]
  inat_back <- cl$year_vals * y[2] + y[1]
  if (max(abs(cam_back - round(cam_back))) > 1e-6 || max(abs(inat_back - round(inat_back))) > 1e-6)
    stop("assert_shared_scales: year_occ / year_vals do not map back to whole calendar years with the registered constants")
  if (!all(round(cam_back) %in% round(inat_back)))
    stop("assert_shared_scales: a camera year falls outside the iNat calendar years")
  cat("assert_shared_scales PASSED:", length(need), "terms (year +", length(need) - 1, "covariate columns),",
      sum(vapply(sc[need], function(e) isTRUE(e$derived), logical(1))), "derived\n")
  invisible(TRUE)
}

