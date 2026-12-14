#!/usr/bin/env Rscript
# =============================================================================
# inat_report_exponent.R -- iNat REPORTING exponent for the simulated truth (Roland 2026-12-02; replaces both the
# literal x population and the empirical b_pop of inat_bpop_l48.R). The true abundance already carries the camera
# population effect, so the iNat observation model carries only the reporting part:
#   reporting exponent = iNat population slope - camera population slope,
# both from single-stream GLMs with the SAME v3 covariates (design_X: 12 main effects, log_pop_sq, two interactions,
# on the cell50 z-scores of inputs/<sp>_l48.rds) plus a year factor, so the slopes are spatial:
#   camera: detected (any sequence of the species in the site-year) ~ X + factor(year) + offset(log(nights)), binomial
#           cloglog -- with the nights offset the cloglog linear predictor is the log nightly detection rate, i.e.
#           log abundance up to detection; site-years from inputs$cam (deployments pooled per site-year).
#   iNat  : records ~ X + factor(year) + offset(log(effort)), quasi-Poisson, cell-years with effort > 0.
# The population term has two v3 coefficients (z_log_pop and log_pop_sq), so the reporting term is
#   d1 * z_log_pop + d2 * log_pop_sq,   d1 = b_inat[log_pop] - b_cam[log_pop],  d2 likewise for log_pop_sq.
# CHECK: simulate the truth (scenario "zero", 20 reps, the current truth GLM) with this reporting term and compare the
# share of records in the 10 busiest cells with the real share and the real 18-47% range.
# Writes design/inat_report_exponent_l48.csv (refused if it exists). Usage: Rscript R/inat_report_exponent.R [species...]
# =============================================================================
suppressPackageStartupMessages(library(data.table))
SS_DIR <- "/Users/rwkays/claude_code/data_integration_arielle/stream_sims_wt/stream_sims"; source(file.path(SS_DIR, "R/sim_core.R"))
OUT <- file.path(SS_DIR, Sys.getenv("OUT_CSV", "design/inat_report_exponent_l48.csv")); if (file.exists(OUT)) stop("exists, refusing to overwrite: ", OUT)
SEQ <- "/Users/rwkays/claude_code/data_integration_arielle/raw_cam_data/combined_sequences_all.csv"
NAMES <- list(coyote = "Canis latrans", `white-tailed_deer` = "Odocoileus virginianus", eastern_gray_squirrel = "Sciurus carolinensis",
              bobcat = "Lynx rufus", fisher = c("Pekania pennanti", "Martes pennanti"))
spp <- commandArgs(TRUE); if (!length(spp)) spp <- names(NAMES)
seqs <- fread(SEQ, select = c("project_id", "deployment_id", "genus", "species", "year"))
seqs[, sci := paste(genus, species)]
top10 <- function(w) sum(sort(w, decreasing = TRUE)[1:10]) / sum(w)
mom_all <- fread(file.path(SS_DIR, "design/cam_moments_l48.csv"))
res <- list()
for (sp in spp) {
  inp <- readRDS(file.path(SS_DIR, "inputs", paste0(sp, "_l48.rds"))); X <- design_X(inp$cells)
  colnames(X) <- make.names(colnames(X))
  det <- seqs[sci %in% NAMES[[sp]], .(n_seq = .N), by = .(site = paste(project_id, deployment_id), year)]
  cam <- merge(inp$cam, det, by = c("site", "year"), all.x = TRUE); cam[is.na(n_seq), n_seq := 0]
  dc <- data.table(detected = as.integer(cam$n_seq > 0), nights = cam$nights, year = factor(cam$year), X[cam$i, , drop = FALSE])
  fx <- as.formula(paste("~", paste(colnames(X), collapse = " + "), "+ year"))
  gc_ <- glm(update(fx, detected ~ . + offset(log(nights))), data = dc, family = binomial(link = "cloglog"))
  E <- inp$inat_E; O <- inp$inat_obs; k <- which(E > 0, arr.ind = TRUE)
  di <- data.table(y = O[k], logE = log(E[k]), year = factor(k[, 2]), X[k[, 1], , drop = FALSE])
  gi <- glm(update(fx, y ~ . + offset(logE)), data = di, family = quasipoisson)
  pick <- function(g, v) c(coef(g)[[v]], sqrt(vcov(g)[v, v]))
  c1 <- pick(gc_, "log_pop"); c2 <- pick(gc_, "log_pop_sq"); i1 <- pick(gi, "log_pop"); i2 <- pick(gi, "log_pop_sq")
  d1 <- i1[1] - c1[1]; d2 <- i2[1] - c2[1]
  zp <- inp$cells$z_log_pop; rep_term <- d1 * zp + d2 * (zp - mean(zp))^2
  # check: simulated share of records in the 10 busiest cells (current truth, scenario zero)
  mom <- mom_all[species == sp]; sh <- numeric(0); set.seed(20261202)
  for (r in 1:20) { tr <- make_truth(inp, "zero", mom)
    keep <- which(E > 0, arr.ind = TRUE); rel <- exp(tr$loglam[keep] + log(E[keep]) + rep_term[keep[, 1]])
    y <- rpois(length(rel), rel * sum(O) / sum(rel)); w <- tapply(y, keep[, 1], sum); sh <- c(sh, top10(w)) }
  res[[sp]] <- data.table(species = sp, cam_site_years = nrow(dc), cam_detecting = sum(dc$detected),
    cam_b_logpop = c1[1], cam_se_logpop = c1[2], cam_b_logpop_sq = c2[1], cam_se_logpop_sq = c2[2],
    inat_cell_years = nrow(di), inat_records = sum(di$y),
    inat_b_logpop = i1[1], inat_se_logpop = i1[2], inat_b_logpop_sq = i2[1], inat_se_logpop_sq = i2[2],
    report_d1_logpop = d1, report_d2_logpop_sq = d2,
    top10_real = top10(rowSums(O)), top10_sim_median = median(sh), top10_sim_lo = min(sh), top10_sim_hi = max(sh),
    top10_in_18_47 = median(sh) >= 0.18 && median(sh) <= 0.47)
  print(res[[sp]])
}
out <- rbindlist(res); fwrite(out, OUT); print(out[, .(species, cam_detecting, report_d1_logpop, report_d2_logpop_sq, top10_real, top10_sim_median, top10_sim_lo, top10_sim_hi, top10_in_18_47)])
