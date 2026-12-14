#!/usr/bin/env Rscript
# =============================================================================
# compare_mirror.R -- Stage 2 comparison 2 (and the mirror half of comparison 3): posterior SD of the trend from the
# TMB mirror (Laplace) against the NIMBLE posterior SD on the IDENTICAL simulated data set.
#   tier1   : year_beta (the national camera-anchored trend) and total_var_beta, rows of tier1_out_v3_RW
#   camanch : year_beta + year_region[r] per scored region, rows of camanch_out_v3_900w5 (only rows NIMBLE has written)
# Also checks that each dump reproduced the NIMBLE row's realised data (detecting sites, iNat records).
# STOP rule (Roland): stop if TMB is more than 30% more confident than NIMBLE, read strictly as
#   SD_NIMBLE / SD_TMB > 1.3  <=>  ratio SD_TMB / SD_NIMBLE < 1 / 1.3 = 0.769.
# Usage: Rscript R/compare_mirror.R <mirror out dir> <out csv>     (runs on Hazel: reads the NIMBLE rows on rsstu)
# =============================================================================
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); MD <- a[1]
P <- Sys.getenv("NIMBLE_DIR", "/rsstu/users/j/jkpacifi/NSFiSDMs/Arielle_iSDM_temporal/integrated_code/Temporal_trend_final/prototype_spatial_trend")
STOP_RATIO <- 1 / 1.3
out <- list()
for (f in list.files(MD, pattern = "\\.rds$", full.names = TRUE)) {
  m <- readRDS(f); rid <- m$cfg$row_id
  if (m$driver == "tier1") {
    nf <- file.path(P, "tier1_out_v3_RW", sprintf("row_%05d.rds", rid)); if (!file.exists(nf)) next
    n <- readRDS(nf)
    rr <- m$report
    for (q in c("yb", "tvb")) {
      nm <- if (q == "yb") "year_beta" else "total_var_beta"
      out[[length(out) + 1]] <- data.table(driver = "tier1", row = rid, quantity = nm, region = NA_character_,
        true = if (q == "yb") m$truth$year_beta else m$truth$year_beta + m$truth$year_var,
        tmb_est = rr[nm, "Estimate"], tmb_sd = rr[nm, "Std. Error"], nimble_mean = n[[paste0(q, "_pmean")]], nimble_sd = n[[paste0(q, "_psd")]],
        nimble_rhat = n[[paste0(q, "_rhat")]], nimble_ess = n[[paste0(q, "_ess")]],
        data_match = n$r_cam_det_sites == m$realized[["r_cam_det_sites"]] && n$r_inat_records == m$realized[["r_inat_records"]],
        tmb_conv = m$conv, tmb_pdHess = m$pdHess, tmb_sec = m$elapsed, n_site = m$cfg$n_site)
    }
  } else {
    nf <- file.path(P, "camanch_out_v3_900w5", sprintf("row_%05d.rds", rid)); if (!file.exists(nf)) next
    n <- readRDS(nf); if (is.null(n$region)) next
    rr <- m$report[rownames(m$report) == "rep_region", , drop = FALSE]
    # NIMBLE's region table lists the scored regions in the order of regions_in (region = 1..n); check the truth agrees
    stopifnot(nrow(n$region) == length(m$regions_in),
              isTRUE(all.equal(n$region$rep_true, unname(m$truth$year_beta + m$truth$year_region[m$regions_in]), tolerance = 1e-8)))
    for (q in seq_along(m$regions_in)) {
      r <- m$regions_in[q]; nr <- n$region[q, ]
      out[[length(out) + 1]] <- data.table(driver = "camanch", row = rid, quantity = "year_beta+year_region", region = nr$region_label,
        true = m$truth$year_beta + m$truth$year_region[r], tmb_est = rr[r, "Estimate"], tmb_sd = rr[r, "Std. Error"],
        nimble_mean = nr$rep_mean, nimble_sd = nr$rep_sd, nimble_rhat = nr$rep_rhat, nimble_ess = nr$rep_ess,
        data_match = n$rep$r_cam_det_sites == m$realized[["r_cam_det_sites"]] && n$rep$r_inat_records == m$realized[["r_inat_records"]],
        tmb_conv = m$conv, tmb_pdHess = m$pdHess, tmb_sec = m$elapsed, n_site = m$cfg$n_site)
    }
  }
}
d <- rbindlist(out, fill = TRUE)
d[, ratio := tmb_sd / nimble_sd]
d[, stop_flag := ratio < STOP_RATIO]
fwrite(d, a[2])
print(d[, .(n = .N, median_ratio = median(ratio), min_ratio = min(ratio), max_ratio = max(ratio), all_data_match = all(data_match),
            n_stop = sum(stop_flag)), by = .(driver, quantity, n_site)])
