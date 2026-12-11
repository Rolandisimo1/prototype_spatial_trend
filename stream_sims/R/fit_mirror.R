#!/usr/bin/env Rscript
# =============================================================================
# fit_mirror.R -- fit the TMB mirror of the NIMBLE v3 model (tmb/mirror_v3.cpp) to one dump from dump_nimble_sim.R.
# Usage: Rscript R/fit_mirror.R <dump.rds> <out.rds>
# Output: list(est = year_beta / total_var_beta / regional estimates with SEs, conv, pdHess, time).
# The NIMBLE posterior for the same row is read later by R/compare_mirror.R (the grid rows may still be running).
# =============================================================================
suppressPackageStartupMessages({ library(TMB); library(Matrix) })
a <- commandArgs(TRUE); dmp <- readRDS(a[1]); out <- a[2]
SS_DIR <- Sys.getenv("SS_DIR", file.path(Sys.getenv("HOME"), "isdm/stream_sims"))
lib <- TMB::dynlib(file.path(SS_DIR, "tmb", "mirror_v3")); stopifnot(file.exists(lib)); dyn.load(lib)
k <- dmp$constants
if (!is.null(k$prior_type) && k$prior_type != "Normal") stop("prior_type ", k$prior_type, " is not mirrored (Normal only)")
hasSVC <- as.integer(isTRUE(as.logical(if (!is.null(k$hasSVC)) k$hasSVC else k$has_SVC)))
regional <- as.integer(dmp$driver == "camanch")
n100 <- k$ncell100
## CAR graph -> ICAR structure and number of connected components
nb <- split(k$adj, rep(seq_len(n100), k$num))
nbl <- vector("list", n100); nbl[as.integer(names(nb))] <- nb
W <- sparseMatrix(i = rep(seq_len(n100), lengths(nbl)), j = unlist(nbl), x = 1, dims = c(n100, n100))
Q <- as(as(Diagonal(x = rowSums(W)) - W, "generalMatrix"), "TsparseMatrix")
comp <- rep(0L, n100); cc <- 0L
for (v in seq_len(n100)) if (!comp[v]) { cc <- cc + 1L; st <- v; comp[v] <- cc
  while (length(st)) { u <- st[1]; st <- st[-1]; nn <- nbl[[u]]; nn <- nn[!comp[nn]]; comp[nn] <- cc; st <- c(st, nn) } }
iso <- sum(lengths(nbl) == 0)
if (iso) stop(iso, " isolated CAR nodes: the ICAR density is undefined for them")
y <- dmp$y; Jv <- as.integer(k$J); y[is.na(y)] <- 0
yd <- k$yday; yd[is.na(yd)] <- 0
ncol_y <- ncol(y); if (ncol(yd) < ncol_y) yd <- cbind(yd, matrix(0, nrow(yd), ncol_y - ncol(yd)))
yi <- dmp$y_inat; use <- matrix(0, nrow(yi), ncol(yi))
for (t in seq_len(k$nyear)) { g <- k$inat_cells_by_year[seq_len(k$n_cells_year[t]), t]; use[g, t] <- 1 }
use[is.na(yi)] <- 0; yi[is.na(yi)] <- 0
# zero-effort cell-years have mean 0 (a certain zero in NIMBLE, contributing log 1); the NB with mean 0 is NaN in TMB
z0 <- use == 1 & dmp$inat_effort == 0
if (any(yi[z0] > 0)) stop(sum(yi[z0] > 0), " zero-effort cell-years have records")
use[z0] <- 0
er <- if (regional) as.integer(k$ecoregion_of_cell100) else rep(1L, n100)
nreg <- if (regional) as.integer(k$nregion) else 1L
P <- as.integer(k$numOccCovars)
dat <- list(regional = regional, hasSVC = hasSVC, inat_on = 1L, Q = Q, n_comp = cc,
            J = Jv, y = y, yday = yd[, seq_len(ncol_y), drop = FALSE], canopy = as.numeric(k$canopy_height), roaddist = as.numeric(k$log_roaddist),
            occX = matrix(k$occ_covars, ncol = P), MWMT = as.numeric(if (hasSVC) k$MWMT else rep(0, k$nsite)),
            MCMT = as.numeric(if (hasSVC) k$MCMT else rep(0, k$nsite)), cell = as.integer(k$cell) - 1L,
            year_occ = as.numeric(k$year_occ), region_site = if (regional) as.integer(k$region_of_site) - 1L else rep(0L, k$nsite),
            y_inat = yi, inat_use = use, effort = dmp$inat_effort, xdat = k$xdat_inat,
            MWMT_inat = if (hasSVC) k$MWMT_inat else matrix(0, 1, k$nyear), MCMT_inat = if (hasSVC) k$MCMT_inat else matrix(0, 1, k$nyear),
            sub_start = as.integer(k$inat_cell50_start) - 1L, sub_end = as.integer(k$inat_cell50_end) - 1L,
            inat_cell100 = as.integer(k$inat_cell100) - 1L, year_vals = as.numeric(k$year_vals),
            region_c100 = er - 1L, nregion = nreg)
stopifnot(dim(dat$xdat)[2] == P, dim(dat$xdat)[3] == k$nyear, nrow(dat$y_inat) == k$ncell50)
par <- list(a = rep(0, n100), Wf = rep(0, n100), Cf = rep(0, n100), log_tau_a = 0, log_tau_W = 0, log_tau_C = 0,
            beta = rep(0, P), p_beta = rep(0, 4), logit_det = qlogis(0.3), theta0 = 0, theta1 = 1, log_k = 0,
            year_beta = 0, year_var = 0, year_region = rep(0, nreg), year_region_var = rep(0, nreg), log_sig_r = log(0.2), log_sig_rv = log(0.2))
rnd <- c("a", if (hasSVC) c("Wf", "Cf"), if (regional) c("year_region", "year_region_var"))
map <- list()
if (!hasSVC) map <- c(map, list(Wf = factor(rep(NA, n100)), Cf = factor(rep(NA, n100)), log_tau_W = factor(NA), log_tau_C = factor(NA)))
if (!regional) map <- c(map, list(year_region = factor(NA), year_region_var = factor(NA), log_sig_r = factor(NA), log_sig_rv = factor(NA)))
t0 <- Sys.time()
obj <- MakeADFun(dat, par, random = rnd, map = map, DLL = "mirror_v3", silent = TRUE)
opt <- nlminb(obj$par, obj$fn, obj$gr, control = list(eval.max = 3000, iter.max = 2000))
sdr <- sdreport(obj)
el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
rep <- summary(sdr, "report")
res <- list(driver = dmp$driver, cfg = dmp$cfg, conv = opt$convergence, msg = opt$message, pdHess = sdr$pdHess, elapsed = el,
            n_comp = cc, report = rep, fixed = summary(sdr, "fixed"), truth = dmp$truth, s_occ = dmp$s_occ,
            regions_in = dmp$regions_in, realized = dmp$realized)
saveRDS(res, out)
cat(sprintf("%s row %d: conv %d (%s) pdHess %s  %.0f s\n", dmp$driver, dmp$cfg$row_id, opt$convergence, opt$message, sdr$pdHess, el))
print(rep[rownames(rep) %in% c("year_beta", "total_var_beta"), ])
