#!/usr/bin/env Rscript
# =============================================================================
# run_fleet_prep_v3.R -- REFIT v3 fork of ~/isdm/fleet_v2u/run_fleet_prep.R (2026-11-26,
# branch refit-covariates-v3). run_fleet_prep.R is NOT edited. Changes (REFIT_LOG.md):
#   STEP 0  * ONE pair of year constants for both streams: centre and SD of the
#             calendar years of the analysis window. year_vals = (years - m)/s and
#             year_occ = (deployment year - m)/s. The old code z-scored year_occ over
#             DEPLOYMENT ROWS and year_vals over CALENDAR YEARS, so the shared
#             year_beta multiplied two different units.
#           * soil_clay / soil_silt / soil_sand dropped (KEEP list 10 -> 7 under the
#             legacy covariate set; the 9-cov make_reduced_input_v2.R step is not used).
#           * one SVC flag: has_SVC (hasSVC removed from the constants).
#           * every centring/scaling constant recorded in input_data$scales and
#             checked by assert_shared_scales() before the bundle is written.
#           * OUT_DIR is mandatory and must not exist (never an earlier output dir).
#   STEP 2-3 COVSET=v3 (static covariates from covariates_5km_epsg5070.tif): later commit.
# =============================================================================
# =============================================================================
# run_fleet_prep.R -- GENERALISED fork of ~/isdm/v2_prep/run_v2b_prep.R
# (2026-09-16) so any fleet species can be built on any mask grid.
# With every env var at its default this script reproduces run_v2b_prep.R's
# bundle byte-for-byte (validated by rebuilding moose_v2b). Parameters:
#   SPECIES          taxon token (common_name_clean); must exist in target_species.csv
#   MASK_TAG         "v2b" (presence mask, default) or e.g. "v2u" (union mask);
#                    out dir HPC/<species>_<MASK_TAG>, cell map suffix _<MASK_TAG>
#   INAT_GRID        iNat grid CSV path; {species} template allowed.
#                    default output/inat_grids_v2/<species>_inat_grid_v2.csv
#   PINS_CSV         optional pins table (species, cell50_<kind>, records_<kind>);
#   PIN_KIND         "presence" or "union" -- which pinned columns apply
#   OUT_DIR          override output dir (validation rebuilds)
#   CELLMAP_DIR      override cell map dir (validation rebuilds)
#   YEAR_START, YEAR_END, WINDOW_TAG  (2026-10-17) optional year window, BOTH streams cut to the
#                    same years. Logic ported verbatim from ~/isdm/v2_prep/run_v1fix_windowed_prep.R
#                    (2026-08-08): camera site-years outside the window dropped from real_data, iNat rows
#                    outside it dropped BEFORE make_inat_xdat (so ncell50 is the window's), xdat year layers
#                    subset by dimname, year_vals / year_occ FRESH z-scores over the window. The mask pin
#                    is checked on the full record BEFORE the cut (pins are full-record numbers). All
#                    three unset = 2008-2025, no subsetting: output byte-identical to the unwindowed builder.
#                    Windowed cell map gets a _<WINDOW_TAG> suffix so the 18-yr map is never overwritten.
# PIN LOGIC: pinned species that deviates -> stop. Unpinned species -> the
# bundle is built so it can be reviewed, but BUNDLE_REVIEW_REQUIRED is written
# into its directory and every fit runner refuses to start while it exists.
# If the grid itself carries <species>_REVIEW_REQUIRED next to it, the bundle
# inherits the flag regardless of pins.
# =============================================================================
#
# ---- original header (run_v2b_prep.R) ----
# v2b data prep driver -- FIX 1 + FIX 2b (data-driven PRESENCE MASK).
#
# Forked from run_v1fix_prep.R (2026-08-11). EXACTLY ONE thing differs from
# that driver: where the iNat grid comes from. v1fix used the original
# IUCN range-polygon mask via prep_inat_data_grid(); this uses the
# presence-mask grid (a cell is "in range" if it has >= PRESENCE_MIN_RECORDS
# total records, currently 1) produced by run_data_prep_v2.R. For moose that
# moves ncell50 from 382 to 422 and recovers +4,290 iNat records, including
# all of Colorado, which the IUCN polygon excluded entirely.
#
# Everything downstream of the iNat pull -- the 10-name KEEP covariate list,
# make_inat_xdat(), the Fix 1 matrix builders and their alignment guardrail,
# constants_list, inits_list -- is byte-identical to run_v1fix_prep.R, so the
# only intended difference between a v1fix fit and a v2b fit is the mask.
#
# Writes to NEW directories, HPC/<species>_v2b/, and never touches the
# v1fix bundles or the (unmasked, ncell50=3322, unfittable) _v2 bundles from
# 2026-07-27. NOTE the token is "_v2b", deliberately distinct from "_v2".
#
# Species is passed via the SPECIES env var (one of: bobcat, moose,
# white-tailed_deer).

if (!requireNamespace("nimbleEcology", quietly=TRUE)) message("NOTE: nimbleEcology skipped (unused in prep)") else suppressMessages(library(nimbleEcology))
library(tidyverse)
library(sf)
if (!requireNamespace("MCMCvis", quietly=TRUE)) message("NOTE: MCMCvis not installed - skipping (unused in prep)") else suppressMessages(library(MCMCvis))
library(parallel)
if (!requireNamespace("coda", quietly=TRUE)) message("NOTE: coda skipped (unused in prep)") else suppressMessages(library(coda))

setwd("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/integrated_code/Temporal_trend_final")
project_dir <- "/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/integrated_code/Temporal_trend_final"

source('/home/rwkays/isdm/v2_prep/prep_data_for_spoccupancy.R')
source('/home/rwkays/isdm/v2_prep/pipeline_helper.R')
source('/home/rwkays/isdm/v2_prep/integration_helper_v3.R')   # REFIT v3
# CAMERA_CACHE_DIR (optional): read the camera-side prep from this directory
# instead of data/forSPO/. Used for the union-mask camera filter built by
# prep_camera_sites.R. Unset = original behaviour (regression-validated).
CAMERA_CACHE_DIR <- Sys.getenv("CAMERA_CACHE_DIR", "")
if (nzchar(CAMERA_CACHE_DIR)) {
  prep_spoccupancy_data <- function(species, redo = FALSE) {
    f <- file.path(CAMERA_CACHE_DIR, paste0(species, "_4SPO.RDS"))
    if (!file.exists(f)) stop("camera cache not found: ", f)
    spocc_dat <- readRDS(f)
    spocc_dat$grid100 <- rast("/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/data/grid100.tif")
    cat("camera cache:", f, " range_mode:", spocc_dat$camera_prep$range_mode, " nsite:", nrow(spocc_dat$y), "\n")
    spocc_dat
  }
}  # FIX 1 lives here; prep_inat_data_grid() (masked) is untouched in this same file

species <- Sys.getenv("SPECIES", unset = "")
if (species == "") stop("SPECIES env var must be set")
if (!species %in% taxon_key$common_name_clean) stop("SPECIES '", species, "' not in target_species.csv")
MASK_TAG <- Sys.getenv("MASK_TAG", "v2b")
INAT_GRID_T <- Sys.getenv("INAT_GRID", file.path(project_dir, "output", "inat_grids_v2", "{species}_inat_grid_v2.csv"))
PINS_CSV <- Sys.getenv("PINS_CSV", ""); PIN_KIND <- Sys.getenv("PIN_KIND", "presence")
review_reasons <- character(0)
YEAR_START <- Sys.getenv("YEAR_START", ""); YEAR_END <- Sys.getenv("YEAR_END", ""); WINDOW_TAG <- Sys.getenv("WINDOW_TAG", "")
WINDOWED <- nzchar(YEAR_START) || nzchar(YEAR_END) || nzchar(WINDOW_TAG)
COVSET <- Sys.getenv("COVSET", "v3")   # REFIT v3: "v3" = static covariates from covariates_5km_epsg5070.tif; "legacy" = old set minus soil (Step 0 only)
stopifnot(COVSET %in% c("v3", "legacy"))
if (WINDOWED) {
  if (!(nzchar(YEAR_START) && nzchar(YEAR_END) && nzchar(WINDOW_TAG))) stop("set all of YEAR_START, YEAR_END, WINDOW_TAG or none")
  YEAR_START <- as.integer(YEAR_START); YEAR_END <- as.integer(YEAR_END)
  if (is.na(YEAR_START) || is.na(YEAR_END) || YEAR_START > YEAR_END) stop("bad YEAR_START/YEAR_END")
  if (YEAR_START < 2008 || YEAR_END > 2025) stop("window must lie inside 2008-2025 (raster bricks only exist for those years)")
}
cat("=== fleet prep for species:", species, " MASK_TAG:", MASK_TAG, " grid:", INAT_GRID_T,
    if (WINDOWED) paste0(" WINDOW ", YEAR_START, "-", YEAR_END, " (", WINDOW_TAG, ")") else "", "===\n")

# --- subset the camera (spOccupancy) side to the window (verbatim from run_v1fix_windowed_prep.R,
#     plus a stop if real_data carries a site-indexed element this function does not subset) ---
subset_real_data_years <- function(real_data, years_keep) {
  yr <- real_data$occ.covs$year
  keep <- which(yr %in% years_keep)
  if (length(keep) == 0)
    stop("no camera site-years fall inside the requested window -- refusing to build an empty bundle")
  ns <- nrow(real_data$y)
  handled <- c("y", "occ.covs", "grid.index", "det.covs", "coords")
  for (nm in setdiff(names(real_data), handled)) {
    x <- real_data[[nm]]
    if (!is.null(dim(x)) && dim(x)[1] == ns || is.null(dim(x)) && is.atomic(x) && length(x) == ns)
      stop("real_data$", nm, " looks site-indexed (length ", ns, ") but subset_real_data_years() does not subset it")
  }
  rd <- real_data
  rd$y         <- real_data$y[keep, , drop = FALSE]
  rd$occ.covs  <- real_data$occ.covs[keep, , drop = FALSE]
  rd$grid.index <- real_data$grid.index[keep]
  # det.covs mixes per-site vectors with site x replicate matrices -- subset
  # rows either way.
  rd$det.covs  <- lapply(real_data$det.covs, function(v) {
    if (is.matrix(v) || is.array(v)) v[keep, , drop = FALSE] else v[keep]
  })
  # coords is a table of UNIQUE locations addressed via grid.index, NOT a
  # per-site table. Leave it whole so grid.index stays valid.
  stopifnot(
    "row counts diverged across real_data after windowing" =
      nrow(rd$y) == nrow(rd$occ.covs) && nrow(rd$y) == length(rd$grid.index),
    "a site-year outside the window survived subsetting" =
      all(rd$occ.covs$year %in% years_keep),
    "grid.index points past the end of coords after windowing" =
      max(rd$grid.index) <= nrow(rd$coords),
    "det.covs rows diverged from y after windowing" =
      all(vapply(rd$det.covs, function(v) NROW(v) == nrow(rd$y), logical(1)))
  )
  cat("camera subset:", nrow(real_data$y), "->", nrow(rd$y), "site-years",
      "(", length(unique(rd$occ.covs$year)), "distinct years )\n")
  rd
}
cat("start:", format(Sys.time()), "\n")

data_prep_v2b <- function(species) {

  annual_covars <- c("CWD","Human_pop","NDVI_mean","NDVI_sd","Ag","Deciduous",
                     "Evergreen","Impervious","Mixed","PDSI","PPT","Temp")
  static_covars <- c("terrain_ruggedness","elevation")   # STEP 0: soil dropped
  temp_covars <- c("MWMT", "MCMT")

  cases <- case <- "SVC"
  years_in <- if (WINDOWED) seq(YEAR_START, YEAR_END, by = 1) else seq(2008, 2025, by = 1)

  real_data <- prep_spoccupancy_data(species)
  if (WINDOWED) real_data <- subset_real_data_years(real_data, years_in)

  if (COVSET == "legacy") {
  row <- as.data.frame(t(rep(1, length(c(annual_covars, static_covars, temp_covars)))))
  colnames(row) <- c(annual_covars, static_covars, temp_covars)
  row$temp_type <- 6

  # EXPLICIT covariate list, per make_reduced_input.R's documented final
  # decision (2026-07-28 review) -- NOT the is.nan() auto-selection filter.
  # That filter silently changes the design matrix (10 -> 17 covariates seen
  # today, 7 extra ones that pass only because the underlying covariate
  # raster source has drifted since the original bundles were built) and
  # was the proximate trigger for moose's NA initial logProb. MWMT/MCMT are
  # deliberately absent here -- they enter via their own SVC/CAR field, not
  # occ_covars.
  KEEP_COVARS <- c("Human_pop", "NDVI_mean", "Ag", "Deciduous", "Evergreen", "Mixed",
                     "terrain_ruggedness")   # STEP 0: soil_clay, soil_silt, soil_sand dropped
  DROP_COVARS <- c("CWD", "NDVI_sd", "Impervious", "PDSI", "PPT", "elevation", "Temp")  # documented collinear set, for reference only

  candidate_covars <- c(annual_covars, static_covars, temp_covars)
  na_covars <- colSums(is.nan(as.matrix(real_data$occ.covs[, candidate_covars])))
  names(na_covars) <- candidate_covars

  missing_keep <- setdiff(KEEP_COVARS, candidate_covars)
  if (length(missing_keep) > 0) {
    stop("KEEP_COVARS names not found among candidate covariates for species '", species,
         "': ", paste(missing_keep, collapse = ", "))
  }
  nan_in_keep <- KEEP_COVARS[na_covars[KEEP_COVARS] > 0]
  if (length(nan_in_keep) > 0) {
    stop("Explicit KEEP_COVARS have NaN values in this fresh pull for species '", species,
         "' -- stopping rather than silently substituting: ", paste(nan_in_keep, collapse = ", "))
  }

  occ_covars <- KEEP_COVARS
  cat("\n--- occ_covars: EXPLICIT 10-name KEEP list (make_reduced_input.R decision) ---\n")
  cat(" ", paste(occ_covars, collapse = ", "), "\n")
  auto_would_have_picked <- candidate_covars[na_covars == 0]
  extra_available <- setdiff(auto_would_have_picked, occ_covars)
  if (length(extra_available) > 0) {
    cat("(", length(extra_available), "additional covariate(s) are NaN-free in this fresh pull",
        "but excluded per the documented collinearity decision:", paste(extra_available, collapse = ", "), ")\n")
  }
  stopifnot(
    "occ_covars does not exactly match the KEEP list" =
      identical(sort(occ_covars), sort(KEEP_COVARS))
  )
  occ_formula <- make_formula(row, occ_covars, occ_only = TRUE)

  occ_cov_mtx <- model.matrix(occ_formula, real_data$occ.covs)[, -1]
  occ_cov_mtx <- occ_cov_mtx[, !colnames(occ_cov_mtx) %in% c("MCMT", "MWMT", "MCMT_sq", "MWMT_sq")]

  occ_cov_terms <- colnames(occ_cov_mtx)
  occ_cov_names_df <- data.frame(name = occ_cov_terms) %>%
    mutate(param = paste0("occ_beta[", row_number(), "]"))
  occ_cov_names_df$cat <- "Main"
  occ_cov_names_df$cat[grepl(":", occ_cov_names_df$name)] <- "interaction"
  occ_cov_names_df$temp_cat <- "None"
  occ_cov_names_df$temp_cat[grepl("MWMT", occ_cov_names_df$name)] <- "MWMT"
  occ_cov_names_df$temp_cat[grepl("MCMT", occ_cov_names_df$name)] <- "MCMT"
  occ_cov_names_df$plot_cat <- ifelse(occ_cov_names_df$cat == "Main", "Main",
                                      paste0(occ_cov_names_df$temp_cat, " interaction"))
  } else {
    # STEPS 2-3: the occupancy design is built further down, after the iNat sub-cells are known
    # (clamping needs both streams). Only the names are fixed here.
    occ_cov_names_df <- data.frame(name = V3_OCC, param = paste0("occ_beta[", seq_along(V3_OCC), "]"),
                                   cat = ifelse(V3_OCC %in% V3_DERIVED, "derived", "Main"), temp_cat = "None",
                                   plot_cat = "Main")
    cat("\n--- occ_covars: v3 static set (", length(V3_OCC), "):", paste(V3_OCC, collapse = ", "), "---\n")
  }

  # ---- iNat: FIX 2b path -- data-driven PRESENCE MASK, not the IUCN polygon ----
  # Reads the grid written by run_data_prep_v2.R (job 526880, 2026-08-10
  # 23:25) rather than re-invoking prep_inat_data_grid_v2(). That artifact is
  # the one that was traced end-to-end and signed off on 2026-08-11
  # (PRESENCE_MIN_RECORDS = 1); reading it directly pins this bundle to
  # exactly those numbers instead of re-deriving them, and avoids repeating
  # the ~2h15m prep for a result that should be identical.
  inat_grid_path <- gsub("{species}", species, INAT_GRID_T, fixed = TRUE)
  grid_flag <- file.path(dirname(inat_grid_path), paste0(species, "_REVIEW_REQUIRED"))
  if (file.exists(grid_flag)) review_reasons <<- c(review_reasons, paste("grid carries", grid_flag))
  cat("\n--- FIX2b (presence-mask) iNat grid for", species, "---\n")
  cat("reading:", inat_grid_path, "\n")
  stopifnot("presence-mask iNat grid not found" = file.exists(inat_grid_path))
  inat_df <- readr::read_csv(inat_grid_path, show_col_types = FALSE)

  # Same NA-filter the v1fix driver applies. The presence mask marks
  # out-of-range cells by NA-ing the species column WITHOUT dropping the rows,
  # so skipping this would silently build matrices over the full 3,322-cell
  # national grid and make the mask a no-op.
  inat_df <- inat_df[!is.na(inat_df[[species]]), ]
  cat(species, "in-range rows after presence mask:", nrow(inat_df),
      " distinct cell50:", length(unique(inat_df$cell50)),
      " total records:", sum(inat_df[[species]], na.rm = TRUE), "\n")

  # Pin to the traced numbers. If the grid is ever regenerated at a different
  # threshold, this stops the build rather than silently fitting different
  # data -- which is exactly the failure mode behind the >=3 / >=1 artifact
  # mixup found on 2026-08-11.
  EXPECTED <- if (MASK_TAG == "v2b") list(moose = list(ncell50 = 422L, records = 11582)) else list()
  if (nzchar(PINS_CSV) && file.exists(PINS_CSV)) {
    pt <- read.csv(PINS_CSV, stringsAsFactors = FALSE)
    pr <- pt[pt$species == species, ]
    if (nrow(pr) == 1) EXPECTED[[species]] <- list(ncell50 = as.integer(pr[[paste0("cell50_", PIN_KIND)]]),
                                                   records = as.numeric(pr[[paste0("records_", PIN_KIND)]]))
  }
  if (!is.null(EXPECTED[[species]])) {
    e <- EXPECTED[[species]]
    got_cells <- length(unique(inat_df$cell50))
    got_recs  <- sum(inat_df[[species]], na.rm = TRUE)
    if (got_cells != e$ncell50 || got_recs != e$records) {
      stop("PRESENCE-MASK GUARDRAIL FAILED for ", species,
           ": expected ncell50 = ", e$ncell50, " and records = ", e$records,
           ", got ncell50 = ", got_cells, " and records = ", got_recs,
           ". The iNat grid at ", inat_grid_path,
           " is not the traced 2026-08-10 presence-mask artifact -- refusing",
           " to build a bundle from an unverified grid.")
    }
    cat("PRESENCE-MASK GUARDRAIL PASSED: ncell50 =", e$ncell50,
        "  records =", e$records, "\n")
  } else {
    cat("NOTE: no pinned expectation for", species, "-- bundle will carry BUNDLE_REVIEW_REQUIRED\n")
    review_reasons <<- c(review_reasons, paste0("no pinned ", PIN_KIND, " expectation (ncell50 = ",
      length(unique(inat_df$cell50)), ", records = ", sum(inat_df[[species]], na.rm = TRUE), ")"))
  }

  yr_chr <- as.character(years_in)
  if (WINDOWED) {
    # Window BEFORE make_inat_xdat: that function derives the active cell50 set
    # from inat_df, so filtering first makes ncell50 (and inat_cell50_start/end)
    # the window's own.
    n_rows_before <- nrow(inat_df); n_cells_before <- length(unique(inat_df$cell50))
    inat_df <- inat_df[inat_df$Year %in% years_in, ]
    if (nrow(inat_df) == 0) stop("no iNat rows fall inside the requested window")
    cat("iNat subset:", n_rows_before, "->", nrow(inat_df), "rows;  cell50:",
        n_cells_before, "->", length(unique(inat_df$cell50)), "; records in window:",
        sum(inat_df[[species]], na.rm = TRUE), "\n")
  }

  if (COVSET == "legacy") {
  inat_xdat_list <- make_inat_xdat(inat_df, real_data, species)
  if (WINDOWED) {
    # make_inat_xdat hardcodes years <- 2008:2025 and always returns 18 layers.
    # Subset the third dimension BY DIMNAME (never by position).
    stopifnot("window years missing from xdat_inat_df year dimnames" =
                all(yr_chr %in% dimnames(inat_xdat_list$xdat_inat_df)[[3]]))
    inat_xdat_list$xdat_inat_df <- inat_xdat_list$xdat_inat_df[, , yr_chr, drop = FALSE]
    cat("xdat year-dim windowed to", dim(inat_xdat_list$xdat_inat_df)[3], "layers:",
        paste(dimnames(inat_xdat_list$xdat_inat_df)[[3]], collapse = ", "), "\n")
  }

  for (i in 1:dim(inat_xdat_list$xdat_inat_df)[3]) {
    inat_xdat_list$xdat_inat_df[,'MCMT_sq',i] <- inat_xdat_list$xdat_inat_df[,'MCMT',i]^2
    inat_xdat_list$xdat_inat_df[,'MWMT_sq',i] <- inat_xdat_list$xdat_inat_df[,'MWMT',i]^2
  }

  mm <- model.matrix(occ_formula, as.data.frame(inat_xdat_list$xdat_inat_df[,,1]))[, -1]
  xdat_array <- array(NA, dim = c(dim(mm)[1], dim(mm)[2], length(years_in)),
                      dimnames = list(rownames(mm), colnames(mm), years_in))
  for (i in 1:dim(inat_xdat_list$xdat_inat_df)[3]) {
    xdat_array[,,i] <- model.matrix(occ_formula, as.data.frame(inat_xdat_list$xdat_inat_df[,,i]))[, -1]
  }
  cam_MWMT <- real_data$occ.covs$MWMT; cam_MCMT <- real_data$occ.covs$MCMT
  inat_MWMT <- xdat_array[, "MWMT", ]; inat_MCMT <- xdat_array[, "MCMT", ]
  inat_start <- inat_xdat_list$inat_cell50_start; inat_end <- inat_xdat_list$inat_cell50_end
  xdat_inat_out <- xdat_array[, colnames(occ_cov_mtx), ]
  } else {
    # ---- STEPS 2-3: static v3 covariates, identical in every year, both streams from one raster ----
    v3r  <- v3_read_raster()
    camr <- v3_camera_raw(real_data$occ.covs, v3r)
    sub  <- v3_inat_subcells(inat_df, v3r, species)
    if (Sys.getenv("V3_DIAG_ONLY") == "1") { cat("V3 DIAG SUMMARY", species, ":", paste(V3_DIAG_LOG, collapse = " | "), "\n"); quit(status = 0) }
    des  <- v3_design(camr$raw, sub$raw)
    cat("v3: camera deployments", nrow(camr$raw), " distinct camera 5 km cells", length(unique(camr$cell)),
        "; iNat sub-cells", nrow(sub$raw), " cell50", length(sub$cell50_model), "\n")
    cat("v3 clamp (iNat values outside the camera 1-99% range, set to the bound):\n"); print(des$clamp, digits = 4)
    occ_cov_mtx <- as.matrix(des$cam[, V3_OCC]); colnames(occ_cov_mtx) <- V3_OCC
    xi <- as.matrix(des$inat[, V3_OCC]); colnames(xi) <- V3_OCC
    xdat_inat_out <- array(rep(xi, length(years_in)), dim = c(nrow(xi), ncol(xi), length(years_in)),
                           dimnames = list(NULL, V3_OCC, years_in))
    cam_MWMT <- des$cam$MWMT; cam_MCMT <- des$cam$MCMT
    inat_MWMT <- matrix(des$inat$MWMT, nrow(xi), length(years_in), dimnames = list(NULL, years_in))
    inat_MCMT <- matrix(des$inat$MCMT, nrow(xi), length(years_in), dimnames = list(NULL, years_in))
    inat_start <- sub$start; inat_end <- sub$end
    # STEP 5 inputs: pop50 = mean of clamped, standardised log_pop over the cell50's sub-cells, centred at the
    # camera-site mean (the log_pop_sq constant) before squaring
    pop50 <- vapply(seq_along(sub$cell50_model), function(g) mean(des$inat$log_pop[sub$start[g]:sub$end[g]]), numeric(1)) - des$pop_center
    v3_extra <- list(pop50 = pop50, pop50_sq = pop50^2, clamp = des$clamp, pop_center = des$pop_center,
                     cam_raw = camr$raw, cam_cell = camr$cell, inat_raw = sub$raw, inat_cell = sub$cell,
                     inat_cell50 = sub$cell50, cell50_model = sub$cell50_model,
                     in_l48_report = sub$in_l48_report, inat_in_l48 = sub$in_l48,
                     cam_in_l48_report = camr$in_l48_report)
  }

  inat_y <- make_inat_cell_year_matrix(inat_df, species)
  inat_effort <- make_inat_effort_matrix(inat_df)

  # FIX 1 GUARDRAIL -- must hold or we stop here rather than bake a silent
  # misalignment into a converged bundle again.
  stopifnot(
    "inat_y and inat_effort column (year) order diverged" =
      identical(colnames(inat_y), colnames(inat_effort)),
    "inat_y and inat_effort row (cell50) order diverged" =
      identical(rownames(inat_y), rownames(inat_effort))
  )
  cat("FIX1 GUARDRAIL PASSED: inat_y/inat_effort row+column alignment confirmed for", species, "\n")
  # Load-bearing for a window: a window year with no iNat rows would be silently
  # omitted by pivot_wider and shift every year index against year_vals.
  stopifnot("inat_y year columns do not exactly match years_in" = identical(colnames(inat_y), yr_chr))

  inat_year_index <- vector("list", dim(inat_y)[2])
  for (t in 1:dim(inat_y)[2]) inat_year_index[[t]] <- which(inat_effort[, t] > 0)

  max_cells <- max(sapply(inat_year_index, length))
  inat_cells_by_year <- matrix(NA, max_cells, dim(inat_y)[2])
  n_cells_year <- integer(dim(inat_y)[2])
  for (t in 1:dim(inat_y)[2]) {
    idx <- inat_year_index[[t]]
    n_cells_year[t] <- length(idx)
    inat_cells_by_year[1:n_cells_year[t], t] <- idx
  }
  cat("n_cells_year range:", paste(range(n_cells_year), collapse=" to "), "\n")

  cells <- inat_df %>% group_by(cell50) %>% select(cell50, cell100) %>% slice(1) %>% arrange(cell50)
  cellmap_dir <- Sys.getenv("CELLMAP_DIR", file.path(project_dir, "cell_maps"))
  dir.create(cellmap_dir, showWarnings = FALSE)
  saveRDS(cells, file = paste0(cellmap_dir, "/cell_map_50_100_", species, "_", MASK_TAG,
                               if (WINDOWED) paste0("_", WINDOW_TAG) else "", ".RDS"))
  stopifnot("ncell50 disagrees between the cell map and inat_y rows" = nrow(cells) == nrow(inat_y))

  prior_type <- "Normal"

  # STEP 0 year scale: ONE centre and ONE SD, from the calendar years of the window, for both streams.
  yr_center <- mean(years_in); yr_scale <- stats::sd(years_in)
  year_vals_v3 <- (years_in - yr_center) / yr_scale
  year_occ_v3  <- (real_data$occ.covs$year - yr_center) / yr_scale
  stopifnot("a camera deployment year lies outside the analysis years" = all(real_data$occ.covs$year %in% years_in))
  cat(sprintf("STEP 0 year scale: centre %.4f, SD %.4f (calendar years %d-%d); one calendar year = %.4f units in BOTH streams\n",
              yr_center, yr_scale, min(years_in), max(years_in), 1 / yr_scale))

  constants_list <- list(
    has_SVC = case %in% c("SVC", "Both"),
    prior_type = prior_type,
    nyear = length(years_in),
    year_vals = year_vals_v3,   # STEP 0
    nsite = nrow(real_data$y),
    J = as.numeric(rowSums(!is.na(real_data$y))),
    numOccCovars = ncol(occ_cov_mtx),
    occ_covars = occ_cov_mtx,
    year_occ = year_occ_v3,     # STEP 0
    yday = real_data$det.covs$yday_scaled,
    canopy_height = real_data$det.covs$canopy_height_scaled,
    log_roaddist = real_data$det.covs$log_roaddist_scaled,
    MWMT = cam_MWMT,
    MCMT = cam_MCMT,
    interaction_group = as.numeric(as.factor(occ_cov_names_df$plot_cat)),
    adj = real_data$continent_adj_info$adj,
    num = real_data$continent_adj_info$num,
    nadj = length(real_data$continent_adj_info$adj),
    nnum = length(real_data$continent_adj_info$num),
    ncell100 = length(real_data$continent_adj_info$num),
    cell = real_data$occ.covs$spatcell,
    ncell50 = nrow(cells),
    inat_cell100 = cells$cell100,
    xdat_inat = xdat_inat_out,
    inat_cell50_start = inat_start,
    inat_cell50_end = inat_end,
    MCMT_inat = inat_MCMT,
    MWMT_inat = inat_MWMT,
    n_cells_year = n_cells_year,
    inat_cells_by_year = inat_cells_by_year
  )   # STEP 0: hasSVC removed, has_SVC is the only flag

  inits_list <- list(
    occ_beta = rep(0, ncol(occ_cov_mtx)),
    p_beta = rep(0, 4),
    det_intercept = 0.5,
    link_occ_intercept = rep(-1, length(real_data$continent_adj_info$num)),
    intercept_tau = 0.3,
    overdisp_inat = 0.1,
    theta0 = -5,
    theta1 = 1,
    year_beta = 0,
    year_var = 0
  )
  if (case %in% c("SVC", "Both")) {
    inits_list$MWMT_effect <- rep(0, length(real_data$continent_adj_info$num))
    inits_list$MCMT_effect <- rep(0, length(real_data$continent_adj_info$num))
    inits_list$MWMT_tau <- 0.3
    inits_list$MCMT_tau <- 0.3
  }

  input_data <- list(real_data = real_data, inat_y = inat_y, inat_effort = inat_effort,
                     constants_list = constants_list, inits_list = inits_list,
                     occ_cov_mtx = occ_cov_mtx, annual_covars = annual_covars,
                     static_covars = static_covars, temp_covars = temp_covars,
                     species = species, prior_type = prior_type,
                     v2_notes = if (MASK_TAG != "v2b") paste0("Fleet build via run_fleet_prep.R, MASK_TAG=", MASK_TAG, ", iNat grid ", inat_grid_path, ", built ", format(Sys.time()), ". Downstream of the iNat grid identical to run_v2b_prep.R (10-name KEEP list; reduce to 9 cov with make_reduced_input_v2.R). Camera sites come from data/forSPO/<species>_4SPO.RDS, which prep_spoccupancy_data() restricts to the IUCN extant-range polygon.") else "Fix1 (names_sort pivot fix + alignment guardrail) + Fix2b (data-driven PRESENCE MASK, PRESENCE_MIN_RECORDS = 1) -- the IUCN range-polygon mask is REPLACED, not applied. iNat grid read from output/inat_grids_v2/<species>_inat_grid_v2.csv as written by run_data_prep_v2.R job 526880 on 2026-08-10 23:25, traced and signed off 2026-08-11 (moose: ncell50 422, 11,582 records, +4,290 vs IUCN, all of Colorado recovered). NOT the unmasked Fix2 v1 bundle (ncell50 3322, 2026-07-27, never fittable). Everything downstream of the iNat pull is byte-identical to run_v1fix_prep.R. Occupancy covariates use the EXPLICIT 10-name KEEP list from make_reduced_input.R's documented collinearity decision (2026-07-28), not the is.nan() auto-selection filter that produced a drifted 17-covariate design matrix and triggered moose's NA initial logProb.")

  # list(window = NULL) would add an element, so the window record is attached only when windowed
  # STEP 0: register every centring/scaling constant, then assert before writing.
  scales <- list(year = list(cam = c(yr_center, yr_scale), inat = c(yr_center, yr_scale), derived = FALSE))
  if (COVSET == "legacy") {
    sf <- real_data$scaling_factors
    for (nm in c(colnames(occ_cov_mtx), "MWMT", "MCMT")) {   # MWMT/MCMT: shared SVC fields
      r <- sf[sf$covar == nm, ]; a <- inat_xdat_list$applied_scaling[[nm]]
      scales[[nm]] <- list(cam = if (nrow(r) == 1) c(r$mean, r$sd) else NULL,
                           inat = if (!is.null(a)) unname(a) else NULL, derived = FALSE)
    }
  } else {
    scales <- c(scales, des$scales)
    input_data$v3 <- v3_extra
    # STEP 5/6 defaults; the pilot run-dir builder sets the version (a/b/c) and re-asserts
    input_data$constants_list$pop50 <- v3_extra$pop50
    input_data$constants_list$pop50_sq <- v3_extra$pop50_sq
    input_data$constants_list$use_inat_pop_bias <- FALSE
    input_data$constants_list$inat_on <- 1
    input_data$constants_list$occ_beta_sd <- ifelse(colnames(occ_cov_mtx) %in% V3_TIGHT, 1, 5)
    stopifnot("cell50 order of the v3 sub-cells differs from inat_y rows" =
                identical(as.numeric(v3_extra$cell50_model), as.numeric(rownames(inat_y))))
  }
  input_data$covset <- COVSET
  input_data$scales <- scales
  assert_shared_scales(input_data)

  if (WINDOWED) input_data$window <- list(tag = WINDOW_TAG, year_start = YEAR_START, year_end = YEAR_END, years = years_in)
  if (WINDOWED) input_data$v2_notes <- paste0(input_data$v2_notes, " WINDOWED ", YEAR_START, "-", YEAR_END,
    " (", WINDOW_TAG, ", 2026-10-17): both streams cut to the same years; camera site-years and iNat rows outside",
    " the window dropped, xdat year layers subset by dimname, year_vals and year_occ are FRESH z-scores over the",
    " window (convert slopes to %/yr with the window's own step). Mask pin checked on the full record before the cut.")
  if (WINDOWED && !nzchar(Sys.getenv("OUT_DIR"))) stop("windowed build must set OUT_DIR (never the 18-yr HPC/<species>_<MASK_TAG>)")
  out_dir <- Sys.getenv("OUT_DIR")
  if (!nzchar(out_dir)) stop("REFIT v3: OUT_DIR must be set")
  if (dir.exists(out_dir) && length(list.files(out_dir))) stop("REFIT v3: OUT_DIR exists and is not empty -- never reuse an output directory: ", out_dir)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out_file <- paste0(out_dir, "/input_data_", species, "_", MASK_TAG, ".RDS")
  if (file.exists(out_file)) stop("refusing to overwrite ", out_file)
  saveRDS(input_data, file = out_file)
  cat("wrote", out_file, "\n")
  flag <- file.path(out_dir, "BUNDLE_REVIEW_REQUIRED")
  if (length(review_reasons)) { writeLines(c(format(Sys.time()), review_reasons), flag); cat("WROTE", flag, ":", review_reasons, sep = "\n  ") }
  cat("BUNDLE SUMMARY:", species, MASK_TAG, " nsite", constants_list$nsite,
      " detecting_sites", sum(rowSums(real_data$y, na.rm = TRUE) > 0),
      " ncell50", constants_list$ncell50, " inat_ncell100", length(unique(cells$cell100)),
      " cam_ncell100", length(unique(constants_list$cell)), " CAR_ncell100", constants_list$ncell100,
      " iNat_records", sum(inat_y, na.rm = TRUE), " nyear", constants_list$nyear,
      " detecting_years", length(unique(real_data$occ.covs$year[rowSums(real_data$y, na.rm = TRUE) > 0])),
      " J_last", tail(constants_list$J, 1), "\n")
  invisible(input_data)
}

data_prep_v2b(species)
cat("=== DONE v2b prep for", species, "at", format(Sys.time()), "===\n")
