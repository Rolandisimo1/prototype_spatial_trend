#!/usr/bin/env Rscript
# =============================================================================
# HPC_run_model_single_v3.R -- REFIT v3 pilot runner. Fork of the centring-fleet
# single-shot runner (ctr_fleet/HPC_run_model_single_ctr.R): same single
# Cmcmc$run(niter = NBURNIN + NITER, nburnin = NBURNIN) call, enableWAIC, per-
# chain seed set.seed(1000 + chain_id), refuses to overwrite. Differences:
#   * model = model_code_v3_national_scalar_ctr (model_code_v3_national_scalar_ctr.R
#     in the run dir), helpers = integration_helper_v3.R;
#   * the monitor list is built here: inat_b1/inat_b2 added when
#     use_inat_pop_bias, and y_inat/inat_effort passed only when inat_on;
#   * assert_shared_scales() on the bundle before building.
# ENV: SPECIES (run dir token), CHAIN_ID, NITER, NBURNIN, OUT_DIR (= run dir).
# =============================================================================
library(nimbleEcology)
library(tidyverse)
library(coda)
PROJ <- "/share/rwkays/rwkays/refit_v3"
species <- Sys.getenv("SPECIES"); chain_id <- as.integer(Sys.getenv("CHAIN_ID"))
NITER <- as.integer(Sys.getenv("NITER", "150000")); NBURNIN <- as.integer(Sys.getenv("NBURNIN", "10000"))
stopifnot(nzchar(species), !is.na(chain_id), chain_id %in% 1:12)
RUN_ROOT <- Sys.getenv("RUN_ROOT", file.path(PROJ, "HPC_r2")); setwd(file.path(RUN_ROOT, species)); project_dir <- getwd()
if (file.exists("BUNDLE_REVIEW_REQUIRED")) stop("BUNDLE_REVIEW_REQUIRED present")
source("integration_helper_v3.R")
source("model_code_v3_national_scalar_ctr.R")
input_data <- readRDS(paste0("input_data_", species, ".RDS"))
assert_shared_scales(input_data)
cl <- input_data$constants_list
inat_on <- isTRUE(cl$inat_on == 1); pop <- isTRUE(as.logical(cl$use_inat_pop_bias))
cat("=== REFIT v3 SINGLE-SHOT ===\nrun:", species, " chain:", chain_id, " nburnin:", NBURNIN, " niter:", NITER,
    " inat_on:", inat_on, " use_inat_pop_bias:", pop, " numOccCovars:", cl$numOccCovars, "\nstart:", format(Sys.time()), "\n")
mons <- c("theta0", "theta0c", "theta1", "occ_beta", "link_occ_intercept", "year_beta", "year_var", "total_var_beta",
          "MWMT_effect", "MCMT_effect", "trend_robust_indicator", if (pop) c("inat_b1", "inat_b2"),
          "p_beta", "det_intercept", if (isTRUE(as.logical(cl$use_feature))) "feat_beta")
cat("monitors:", paste(mons, collapse = ", "), "\n")
OUT_DIR <- Sys.getenv("OUT_DIR"); stopifnot(nzchar(OUT_DIR), dir.exists(OUT_DIR))
out_file <- file.path(OUT_DIR, paste0("chain_", species, "_", chain_id, "_single.RDS"))
if (file.exists(out_file)) stop("output already exists, refusing to overwrite: ", out_file)
dat <- list(y = input_data$real_data$y)
if (inat_on) { dat$y_inat <- input_data$inat_y; dat$inat_effort <- input_data$inat_effort }
t0 <- Sys.time()
model <- nimbleModel(model_code_v3_national_scalar_ctr, constants = cl, data = dat,
                     inits = input_data$inits_list, calculate = FALSE)
Cmodel <- compileNimble(model)
lp0 <- Cmodel$calculate(); cat("initial logProb:", lp0, "\n")
if (!is.finite(lp0)) {
  for (v in model$getVarNames()) { nd <- model$expandNodeNames(v); if (!length(nd)) next
    l <- Cmodel$calculate(nd); if (!is.finite(l)) cat("  non-finite logProb in", v, "\n") }
  stop("non-finite initial logProb")
}
conf <- configureMCMC(model, enableWAIC = TRUE)
do.call(conf$addMonitors, as.list(mons))
Cmcmc <- compileNimble(buildMCMC(conf), project = model)
t_build <- as.numeric(difftime(Sys.time(), t0, units = "secs")); cat("build+compile seconds:", round(t_build, 1), "\n")
set.seed(1000 + chain_id)
t1 <- Sys.time()
Cmcmc$run(niter = NBURNIN + NITER, nburnin = NBURNIN)
t_mcmc <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
samples <- as.matrix(Cmcmc$mvSamples); stopifnot(nrow(samples) == NITER)
waic <- tryCatch(Cmcmc$getWAIC(), error = function(e) { cat("WAIC failed:", conditionMessage(e), "\n"); NULL })
saveRDS(list(samples = samples, iter_total = NITER, nburnin = NBURNIN, waic = waic, chain_id = chain_id,
             species = species, single_shot = TRUE, build_sec = t_build, mcmc_sec = t_mcmc,
             v3_version = input_data$v3_version, finished_at = format(Sys.time())), file = out_file)
cat("mcmc seconds:", round(t_mcmc, 1), "\nwrote", out_file, "\nend:", format(Sys.time()), "\nDONE\n")
