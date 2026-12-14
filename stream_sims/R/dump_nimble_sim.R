#!/usr/bin/env Rscript
# =============================================================================
# dump_nimble_sim.R -- regenerate the simulated data of one NIMBLE simulation row, so the TMB mirror and the stream
# model can be fitted to the IDENTICAL data set (Stage 2, comparisons 2 and 3). Read-only on prototype_spatial_trend.
#   DRIVER=tier1   (01k_run_tier1_volume.R, TIER1_BLOCK) or DRIVER=camanch (01l_run_camanch_regional.R)
#   Rscript dump_nimble_sim.R <row_id>     run from the prototype_spatial_trend folder (as the drivers are)
# How: the driver's own set-up code (everything before its `row_id <-` / `BLOCK <-` line: constants, seeds, sources,
# design builders) is parsed and evaluated unchanged; then the replicate function's lines up to the simulate step
# are run verbatim (copied below, marked). The dump records the realised counts the NIMBLE row also recorded, and
# a check script compares them (a mismatch means the regeneration is not identical).
# Output: $DUMP_DIR/<driver>[_<block>]_row_%05d.rds
# =============================================================================
DRIVER <- Sys.getenv("DRIVER"); stopifnot(DRIVER %in% c("tier1", "camanch"))
rid <- as.integer(commandArgs(TRUE)[1]); stopifnot(is.finite(rid))
DUMP_DIR <- Sys.getenv("DUMP_DIR"); dir.create(DUMP_DIR, showWarnings = FALSE, recursive = TRUE)
drv <- if (DRIVER == "tier1") "01k_run_tier1_volume.R" else "01l_run_camanch_regional.R"
stop_at <- if (DRIVER == "tier1") "^BLOCK *<-" else "^row_id *<-"
ex <- parse(drv, keep.source = TRUE)
txt <- vapply(attr(ex, "srcref"), function(s) paste(as.character(s), collapse = "\n"), "")
k_stop <- which(grepl(stop_at, txt))[1]; stopifnot(is.finite(k_stop))
args <- as.character(rid)                    # the drivers read args[1]
for (k in seq_len(k_stop - 1)) if (!grepl("^args *<-", txt[k])) eval(ex[[k]], envir = globalenv())
row_id <- rid
# function definitions that sit after the stop line (01l defines cut_inat_window there): evaluate every top-level
# `name <- function(...)` of the driver, which runs nothing
for (k in seq_along(ex)) { e <- ex[[k]]
  if (is.call(e) && identical(e[[1]], as.name("<-")) && is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))) eval(e, envir = globalenv()) }

if (DRIVER == "tier1") {
  BLOCK <- Sys.getenv("TIER1_BLOCK", "RW")
  design <- build_tier1_design(BLOCK); cfg <- design[row_id, ]
  ## ---- verbatim from run_tier1_replicate() (01k_run_tier1_volume.R), up to simulate_replicate_data ----
  inputs <- readRDS(file.path(BASE, SIM_INPUTS))
  cl <- inputs$constants_list
  seed_cell <- choose_range_seed(cl, min(RANGE_LEVELS), max(RANGE_LEVELS))
  des <- build_tier1_constants(inputs, cfg$range_cells, cfg$window_frac, cfg$n_site,
                               seed_cell, design_seed = DESIGN_SEED,
                               shared_year_scale = Sys.getenv("SIM_YEAR_SCALE", "shared") == "shared")
  constants <- des$constants
  if (V3_INPUTS) sim_assert_shared_scales(constants, des, inputs)
  truth0 <- true_param_list(inputs$real_post_means, rep(0, cl$ncell100))
  truth0$year_effect <- NULL; truth0$tau_year <- NULL
  truth0 <- tier1_trend_truth(truth0, 0, des$s_occ, des$s_vals)
  cal <- calibrate_inat_effort(des, truth0, cfg$inat_records)
  set.seed(RUN_SEED + row_id)
  truth <- tier1_trend_truth(truth0, cfg$effect, des$s_occ, des$s_vals)
  des$inat_effort <- cal$effort
  sim <- simulate_replicate_data(model_code_national_scalar, constants, des$inat_effort, y_ncol = des$y_ncol, truth)
  ## ---- end verbatim ----
  out_name <- sprintf("tier1_%s_row_%05d.rds", BLOCK, row_id)
} else {
  design <- build_camanch_design(); cfg <- design[row_id, ]
  ## ---- verbatim from run_camanch_replicate() (01l_run_camanch_regional.R), up to simulate_replicate_data ----
  inputs <- readRDS(file.path(BASE, SIM_INPUTS))
  cl <- inputs$constants_list
  er <- as.integer(inputs$ecoregion_of_cell100); nregion <- as.integer(inputs$nregion)
  seed_cell <- choose_range_seed(cl, 25L, 900L)
  des <- build_tier1_constants(inputs, RANGE_CELLS, WINDOW_FRAC, cfg$n_site, seed_cell,
                               design_seed = DESIGN_SEED, shared_year_scale = SHARED_YEAR_SCALE)
  cam_years <- sort(unique(des$site_cal_year))
  des <- cut_inat_window(des, cam_years)
  constants <- des$constants
  constants$ecoregion_of_cell100 <- er
  constants$nregion <- nregion
  constants$region_of_site <- er[constants$cell]
  constants$inat_on <- 1L
  if (V3_INPUTS) sim_assert_shared_scales(constants, des, inputs)
  regions_in <- sort(unique(c(er[des$range_keep])))
  regions_in <- regions_in[toupper(as.character(inputs$ecoregion_levels[regions_in])) != "WATER"]
  truth0 <- true_param_list(inputs$real_post_means, rep(0, cl$ncell100))
  truth0$year_effect <- NULL; truth0$tau_year <- NULL
  truth0 <- tier1_trend_truth(truth0, 0, des$s_occ, des$s_vals)
  cal <- calibrate_inat_effort(des, truth0, cfg$inat_records)
  des$inat_effort <- cal$effort
  set.seed(RUN_SEED + row_id)
  yr <- rep(0, nregion); yrv <- rep(0, nregion)
  if (cfg$scenario %in% c("REAL", "REAL_SPURIOUS"))     yr[regions_in]  <- stats::rnorm(length(regions_in), 0, REGION_SD)
  if (cfg$scenario %in% c("SPURIOUS", "REAL_SPURIOUS")) yrv[regions_in] <- stats::rnorm(length(regions_in), 0, REGION_SD)
  truth <- truth0
  truth$year_region <- yr; truth$year_region_var <- yrv
  truth$sigma_region <- max(stats::sd(yr[regions_in]), 0.05)
  truth$sigma_region_var <- max(stats::sd(yrv[regions_in]), 0.05)
  sim <- simulate_replicate_data(model_code_ecoregion_camanchored, constants, des$inat_effort, y_ncol = des$y_ncol, truth)
  ## ---- end verbatim ----
  out_name <- sprintf("camanch_row_%05d.rds", row_id)
}
realized <- c(r_cam_det_sites = sum(rowSums(sim$y, na.rm = TRUE) > 0), r_inat_records = sum(sim$y_inat, na.rm = TRUE),
              r_cam_det_total = sum(sim$y, na.rm = TRUE))
keep_c <- c("nsite", "J", "yday", "canopy_height", "log_roaddist", "occ_covars", "MWMT", "MCMT", "cell", "year_occ",
            "region_of_site", "ncell50", "nyear", "ncell100", "adj", "num", "inat_cell100", "inat_cell50_start", "inat_cell50_end",
            "xdat_inat", "MWMT_inat", "MCMT_inat", "year_vals", "n_cells_year", "inat_cells_by_year", "ecoregion_of_cell100",
            "nregion", "numOccCovars", "prior_type", "lambda", "interaction_group", "has_SVC", "hasSVC", "inat_on")
consts <- constants[intersect(keep_c, names(constants))]
saveRDS(list(driver = DRIVER, cfg = cfg, constants = consts, inat_effort = des$inat_effort, y = sim$y, y_inat = sim$y_inat,
             truth = truth[intersect(c("year_beta", "year_var", "year_region", "year_region_var", "sigma_region"), names(truth))],
             s_occ = des$s_occ, s_vals = des$s_vals, regions_in = if (DRIVER == "camanch") regions_in else NULL,
             ecoregion_levels = if (DRIVER == "camanch") as.character(inputs$ecoregion_levels) else NULL,
             realized = realized, site_keep = des$site_keep, site_cal_year = des$site_cal_year, range_keep = des$range_keep,
             cam_cell50 = if (!is.null(inputs$cam_cell50)) inputs$cam_cell50[des$site_keep] else NULL,
             inat_cell50_ids = des$inat_cell50_keep, input_names = names(inputs), des_names = names(des),
             geo = inputs[intersect(names(inputs), c("cell100_geo", "cell50_geo", "cell50_xy", "inat_cell50_xy"))],
             made = format(Sys.time())), file.path(DUMP_DIR, out_name))
cat("wrote", file.path(DUMP_DIR, out_name), "\n"); print(realized)
